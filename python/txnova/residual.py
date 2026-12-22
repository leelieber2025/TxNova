"""Residual splice loci: cluster cohort-recurrent leak junctions into exon models.

Borrows LeafCutter's connected-component idea (shared splice sites) and
adds constitutive chaining (plausible exon between adjacent introns).
This is the novel-model half of the assembler. Does not call
LeafCutter/Portcullis binaries.
"""

from __future__ import annotations

import json
import tempfile
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any

import pandas as pd

from txnova.assemble import is_model_gtf_line
from txnova.errors import TxNovaError
from txnova.logging import get_logger
from txnova.naming import chrom_key, load_gene_bodies
from txnova.orphan import parse_exons

log = get_logger("txnova.residual")

# Gene body: (start, end, strand, name, type, id).
GeneBodies = dict[str, list[tuple[int, int, str, str, str, str]]]

RESIDUAL_FILENAME = "residual.tsv"
RESIDUAL_GTF = "residual.gtf"
RESIDUAL_STATS = "residual.stats.json"
UNIVERSE_GTF = "universe.gtf"
RESIDUAL_COLUMNS = [
    "residual_id",
    "locus_coord",
    "chrom",
    "start",
    "end",
    "strand",
    "n_junctions",
    "n_exons",
    "length_nt",
    "exon_structure",
    "intron_structure",
    "nearest_gene_name",
    "nearest_distance_bp",
    "control_max",
    "control_n_detected",
    "cohort",
    "treat_sum",
    "treat_n_detected",
    "n_shared_site",
    "status",
]

# Internal exon between two residual introns.
MIN_EXON_NT = 30
MAX_EXON_NT = 2_000
# Minimum terminal exon used when pooled coverage does not extend the splice.
MIN_TERMINAL_NT = 30
TERMINAL_FLANK_NT = MIN_TERMINAL_NT
# Cohort-coverage walk from each splice site.
MAX_TERMINAL_NT = 2_000
MIN_TERMINAL_DEPTH = 1
MAX_TERMINAL_GAP_NT = 20
# Same-strand annotation interval used to remove extensions attached to genes.
CLOSE_SAME_STRAND_NT = 200
# Minimum intron length retained by the residual model.
MIN_INTRON_NT = 50
# RNA feature types excluded when checking nearby small-RNA annotations.
SMALL_RNA_TYPES = frozenset(
    {
        "snRNA",
        "snoRNA",
        "rRNA",
        "tRNA",
        "scRNA",
        "sRNA",
        "Mt_rRNA",
        "Mt_tRNA",
        "vault_RNA",
        "ribozyme",
    }
)


def _true(v: Any) -> bool:
    return str(v).strip().lower() in {"true", "1", "yes"}


def _num(v: Any) -> float | None:
    if v is None or v == "" or (isinstance(v, float) and pd.isna(v)):
        return None
    try:
        return float(v)
    except (TypeError, ValueError):
        return None


def merge_gene_bodies(gtfs: list[Path] | None) -> GeneBodies:
    if not gtfs:
        return {}
    out: GeneBodies = defaultdict(list)
    for raw in gtfs:
        p = Path(raw)
        if not p.is_file():
            raise TxNovaError(f"annotation GTF not found: {p}")
        bodies = load_gene_bodies(p)
        if not bodies:
            raise TxNovaError(
                f"{p} has no gene or transcript rows; residual harvest would skip every gene filter"
            )
        for chrom, recs in bodies.items():
            out[chrom].extend(recs)
    return dict(out)


def load_contig_lengths(fasta: Path | None) -> dict[str, int]:
    if fasta is None:
        return {}
    fai = Path(str(fasta) + ".fai")
    if not fai.is_file():
        raise TxNovaError(f"missing FASTA index {fai}")
    out: dict[str, int] = {}
    with fai.open(encoding="utf-8", errors="replace") as fh:
        for line in fh:
            p = line.split("\t")
            if len(p) < 2:
                continue
            n = int(p[1])
            out[p[0]] = n
            out[chrom_key(p[0])] = n
    return out


def clip_to_contig(chrom: str, pos: int, lengths: dict[str, int] | None) -> int:
    pos = max(1, int(pos))
    if not lengths:
        return pos
    cap = lengths.get(str(chrom)) or lengths.get(chrom_key(chrom))
    if cap is None:
        return pos
    return min(pos, int(cap))


def overlaps_gene_body(
    chrom: str,
    start: int,
    end: int,
    genes: GeneBodies,
    *,
    strand: str | None = None,
) -> bool:
    """Either-strand overlap unless `strand` is set (then same-strand only)."""
    for gs, ge, gstrand, *_ in genes.get(chrom_key(chrom), []):
        if strand is not None and gstrand != strand:
            continue
        if start <= ge and gs <= end:
            return True
    return False


def nearest_same_strand(
    chrom: str,
    start: int,
    end: int,
    strand: str,
    genes: GeneBodies,
) -> tuple[str, int | None]:
    best_name = ""
    best_d: int | None = None
    for gs, ge, gstrand, name, *_ in genes.get(chrom_key(chrom), []):
        if gstrand != strand:
            continue
        if start <= ge and gs <= end:
            return name, 0
        if end < gs:
            d = gs - end - 1
        else:
            d = start - ge - 1
        if best_d is None or d < best_d:
            best_d = d
            best_name = name
    return best_name, best_d


def nearest_any_strand(
    chrom: str,
    start: int,
    end: int,
    genes: GeneBodies,
) -> tuple[str, int | None]:
    """Either-strand nearest. Used when the residual locus has no strand."""
    best_name = ""
    best_d: int | None = None
    for gs, ge, _gstrand, name, *_ in genes.get(chrom_key(chrom), []):
        if start <= ge and gs <= end:
            return name, 0
        if end < gs:
            d = gs - end - 1
        else:
            d = start - ge - 1
        if best_d is None or d < best_d:
            best_d = d
            best_name = name
    return best_name, best_d


def _intron_nt(start: object, end: object) -> int:
    return int(str(end)) - int(str(start)) + 1


def close_to_small_rna(
    chrom: str,
    start: int,
    end: int,
    genes: GeneBodies,
    max_d: int = CLOSE_SAME_STRAND_NT,
) -> bool:
    """Either-strand distance to sn/sno/r/tRNA. Opposite strand counts."""
    for gs, ge, _strand, _name, typ, _gid in genes.get(chrom_key(chrom), []):
        if typ not in SMALL_RNA_TYPES:
            continue
        if start <= ge and gs <= end:
            return True
        if end < gs:
            d = gs - end - 1
        else:
            d = start - ge - 1
        if d < max_d:
            return True
    return False


def select_junctions(leak: pd.DataFrame, genes: GeneBodies | None = None) -> pd.DataFrame:
    """Unassembled, not overlapping a gene body on either strand.

    The same-strand distance filter is applied after clustering.
    """
    if leak.empty:
        return leak
    if "status" not in leak.columns:
        raise TxNovaError("leak.tsv missing column status; delete stamps/leak.json and rerun")
    keep = leak["status"].astype(str).eq("unassembled")
    if "overlaps_gene" in leak.columns:
        keep = keep & ~leak["overlaps_gene"].map(_true)
    src = leak.loc[keep].copy()
    if src.empty:
        return src
    src = src.loc[
        (
            pd.to_numeric(src["end"], errors="coerce")
            - pd.to_numeric(src["start"], errors="coerce")
            + 1
        )
        >= MIN_INTRON_NT
    ].copy()
    if src.empty or not genes:
        return src
    keep_rows = []
    for rec in src.to_dict(orient="records"):
        chrom, start, end = str(rec["chrom"]), int(rec["start"]), int(rec["end"])
        keep_rows.append(not overlaps_gene_body(chrom, start, end, genes))
    return src.iloc[[i for i, ok in enumerate(keep_rows) if ok]].copy()


def same_locus(
    a: dict,
    b: dict,
    *,
    min_exon: int = MIN_EXON_NT,
    max_exon: int = MAX_EXON_NT,
    genes: GeneBodies | None = None,
    covered_exons: set[tuple[str, str, int, int]] | None = None,
) -> bool:
    if a["chrom"] != b["chrom"] or a["strand"] != b["strand"]:
        return False
    if a["start"] == b["start"] or a["end"] == b["end"]:
        return True
    if a["start"] <= b["end"] and b["start"] <= a["end"]:
        return True
    if a["end"] < b["start"]:
        gap_s, gap_e = int(a["end"]) + 1, int(b["start"]) - 1
    else:
        gap_s, gap_e = int(b["end"]) + 1, int(a["start"]) - 1
    gap = gap_e - gap_s + 1
    if not (min_exon <= gap <= max_exon):
        return False
    # Do not join two intron groups across an annotated gene body.
    if genes is not None and gap_s <= gap_e:
        if overlaps_gene_body(str(a["chrom"]), gap_s, gap_e, genes):
            return False
    # When cohort BAM coverage is available, require continuous coverage across
    # the putative internal exon before merging two independent splice sites.
    if covered_exons is not None:
        if (str(a["chrom"]), str(a["strand"]), gap_s, gap_e) not in covered_exons:
            return False
    return True


class _UF:
    def __init__(self, n: int) -> None:
        self.p = list(range(n))

    def find(self, i: int) -> int:
        while self.p[i] != i:
            self.p[i] = self.p[self.p[i]]
            i = self.p[i]
        return i

    def union(self, i: int, j: int) -> None:
        ri, rj = self.find(i), self.find(j)
        if ri != rj:
            self.p[rj] = ri


def _candidate_internal_exons(
    rows: list[dict],
    *,
    min_exon: int = MIN_EXON_NT,
    max_exon: int = MAX_EXON_NT,
    genes: GeneBodies | None = None,
) -> list[tuple[str, str, int, int]]:
    """Collect unique putative internal exons between non-overlapping introns."""
    buckets: dict[tuple[str, str], list[int]] = defaultdict(list)
    for i, r in enumerate(rows):
        buckets[(str(r["chrom"]), str(r["strand"]))].append(i)
    seen: set[tuple[str, str, int, int]] = set()
    for (chrom, strand), idxs in buckets.items():
        ordered = sorted(idxs, key=lambda i: (int(rows[i]["start"]), int(rows[i]["end"])))
        for a_pos, ia in enumerate(ordered):
            a_end = int(rows[ia]["end"])
            limit = a_end + max_exon + 1
            for ib in ordered[a_pos + 1 :]:
                b_start = int(rows[ib]["start"])
                if b_start > limit:
                    break
                if b_start <= a_end:
                    continue
                gap_s, gap_e = a_end + 1, b_start - 1
                gap = gap_e - gap_s + 1
                if not (min_exon <= gap <= max_exon):
                    continue
                if genes is not None and overlaps_gene_body(chrom, gap_s, gap_e, genes):
                    continue
                seen.add((chrom, strand, gap_s, gap_e))
    return sorted(seen)


def _check_covered_internal_exons(
    cands: list[tuple[str, str, int, int]],
    samples_json: str,
    *,
    min_mapq: int,
    skip_duplicate: str,
    require_unique_nh: bool = False,
) -> set[tuple[str, str, int, int]]:
    if not cands:
        return set()
    from txnova import _core  # type: ignore[attr-defined]

    with tempfile.TemporaryDirectory(prefix="txnova_iexon_") as td:
        tmp = Path(td)
        in_tsv = tmp / "internal_exons.tsv"
        out_tsv = tmp / "internal_exons.out.tsv"
        lines = ["interval_id\tchrom\tstrand\tstart\tend"]
        by_id: dict[str, tuple[str, str, int, int]] = {}
        for i, (chrom, strand, s, e) in enumerate(cands):
            iid = f"E{i}"
            by_id[iid] = (chrom, strand, s, e)
            lines.append(f"{iid}\t{chrom}\t{strand}\t{s}\t{e}")
        in_tsv.write_text("\n".join(lines) + "\n", encoding="utf-8")
        cfg = {
            "min_mapq": min_mapq,
            "skip_duplicate": skip_duplicate,
            "require_unique_nh": require_unique_nh,
            "min_depth": MIN_TERMINAL_DEPTH,
            "max_gap_nt": MAX_TERMINAL_GAP_NT,
        }
        _core.check_internal_exons(str(in_tsv), str(out_tsv), samples_json, json.dumps(cfg))
        if not out_tsv.is_file() or out_tsv.stat().st_size == 0:
            return set()
        res = pd.read_csv(out_tsv, sep="\t")
        covered: set[tuple[str, str, int, int]] = set()
        for rec in res.to_dict(orient="records"):
            if _true(rec.get("covered")):
                key = by_id.get(str(rec.get("interval_id")))
                if key is not None:
                    covered.add(key)
        return covered


def cluster_junctions(
    rows: list[dict],
    *,
    min_exon: int = MIN_EXON_NT,
    max_exon: int = MAX_EXON_NT,
    genes: GeneBodies | None = None,
    covered_exons: set[tuple[str, str, int, int]] | None = None,
) -> list[list[dict]]:
    if not rows:
        return []
    buckets: dict[tuple[str, str], list[int]] = defaultdict(list)
    for i, r in enumerate(rows):
        buckets[(str(r["chrom"]), str(r["strand"]))].append(i)
    uf = _UF(len(rows))
    for idxs in buckets.values():
        by_start: dict[int, list[int]] = defaultdict(list)
        by_end: dict[int, list[int]] = defaultdict(list)
        for i in idxs:
            by_start[int(rows[i]["start"])].append(i)
            by_end[int(rows[i]["end"])].append(i)
        for group in (*by_start.values(), *by_end.values()):
            head = group[0]
            for j in group[1:]:
                uf.union(head, j)
        ordered = sorted(idxs, key=lambda i: (int(rows[i]["start"]), int(rows[i]["end"])))
        for a_pos, ia in enumerate(ordered):
            a_end = int(rows[ia]["end"])
            limit = a_end + max_exon + 1
            for ib in ordered[a_pos + 1 :]:
                if int(rows[ib]["start"]) > limit:
                    break
                if same_locus(
                    rows[ia],
                    rows[ib],
                    min_exon=min_exon,
                    max_exon=max_exon,
                    genes=genes,
                    covered_exons=covered_exons,
                ):
                    uf.union(ia, ib)
    groups: dict[int, list[dict]] = defaultdict(list)
    for i, r in enumerate(rows):
        groups[uf.find(i)].append(r)
    return list(groups.values())


def representative_introns(members: list[dict]) -> list[dict]:
    """Non-overlapping chain; prefer higher support_sum/treat_sum, then genomic order."""
    ordered = sorted(
        members,
        key=lambda r: (
            -float(_member_int(r, "support_sum") or _member_int(r, "treat_sum")),
            int(r["start"]),
            int(r["end"]),
        ),
    )
    chain: list[dict] = []
    for r in ordered:
        s, e = int(r["start"]), int(r["end"])
        # Require at least 1 bp between consecutive introns so internal exons are non-empty.
        if any(s <= int(c["end"]) + 1 and int(c["start"]) <= e + 1 for c in chain):
            continue
        chain.append(r)
    chain.sort(key=lambda r: int(r["start"]))
    return chain


def exon_structure(
    chain: list[dict],
    *,
    flank: int = TERMINAL_FLANK_NT,
    contig_end: int | None = None,
) -> tuple[str, int, int, int]:
    """Return exon_structure, n_exons, locus_start, locus_end (1-based inclusive)."""
    if not chain:
        return "", 0, 0, 0
    first = int(chain[0]["start"])
    last = int(chain[-1]["end"])
    start = max(1, first - flank)
    right = last + flank
    if contig_end is not None:
        right = min(right, contig_end)
    exons: list[tuple[int, int]] = [(start, first - 1)]
    for a, b in zip(chain, chain[1:]):
        exons.append((int(a["end"]) + 1, int(b["start"]) - 1))
    exons.append((last + 1, right))
    exons = [(s, e) for s, e in exons if e >= s]
    if not exons:
        return "", 0, 0, 0
    struct = ",".join(f"{s}-{e}" for s, e in exons)
    return struct, len(exons), exons[0][0], exons[-1][1]


def _rebuild_exons(
    intron_structure: str, left: int, right: int
) -> tuple[str, int, int, int, int, str]:
    """Spliced model from intron chain + terminal bounds. Returns (exons, n_exons, s, e, len, introns)."""
    introns = parse_exons(intron_structure)
    if not introns:
        return "", 0, 0, 0, 0, ""
    first, last = introns[0][0], introns[-1][1]
    exons: list[tuple[int, int]] = []
    if left < first:
        exons.append((max(1, left), first - 1))
    for a, b in zip(introns, introns[1:]):
        exons.append((a[1] + 1, b[0] - 1))
    if right > last:
        exons.append((last + 1, right))
    exons = [(s, e) for s, e in exons if e >= s]
    if not exons:
        return "", 0, first, last, 0, ""
    loc_s, loc_e = exons[0][0], exons[-1][1]
    struct = ",".join(f"{s}-{e}" for s, e in exons)
    kept_introns = [(a[1] + 1, b[0] - 1) for a, b in zip(exons, exons[1:]) if b[0] - 1 >= a[1] + 1]
    intron_str = ",".join(f"{s}-{e}" for s, e in kept_introns)
    length = sum(e - s + 1 for s, e in exons)
    return struct, len(exons), loc_s, loc_e, length, intron_str


def clip_terminals_from_genes(
    chrom: str,
    left: int,
    right: int,
    intron_s: int,
    intron_e: int,
    genes: GeneBodies | None,
) -> tuple[int, int]:
    """Do not let a terminal walk into any gene body (either strand)."""
    if not genes:
        return left, right
    left_end = intron_s - 1
    right_start = intron_e + 1
    for gs, ge, *_ in genes.get(chrom_key(chrom), []):
        if left <= ge and gs <= left_end:
            left = max(left, ge + 1)
        if right_start <= ge and gs <= right:
            right = min(right, gs - 1)
    return left, right


def apply_terminal_extents(
    df: pd.DataFrame,
    extents: pd.DataFrame,
    genes: GeneBodies | None = None,
    *,
    min_terminal: int = MIN_TERMINAL_NT,
    contig_len: dict[str, int] | None = None,
) -> tuple[pd.DataFrame, int]:
    """Extend terminal exons with coverage, without crossing gene bodies."""
    if df.empty or extents is None or extents.empty:
        return df, 0
    by_id = extents.set_index("residual_id")
    rows: list[dict] = []
    n_degenerate = 0
    for rec in df.to_dict(orient="records"):
        rid = str(rec["residual_id"])
        introns = parse_exons(rec.get("intron_structure"))
        if not introns:
            rows.append(rec)
            continue
        intron_s, intron_e = introns[0][0], introns[-1][1]
        stub_left = max(1, intron_s - min_terminal)
        stub_right = clip_to_contig(str(rec["chrom"]), intron_e + min_terminal, contig_len)
        if rid in by_id.index:
            hit = by_id.loc[rid]
            raw_l = pd.to_numeric(hit["left_start"], errors="coerce")
            raw_r = pd.to_numeric(hit["right_end"], errors="coerce")
            left = stub_left if pd.isna(raw_l) else int(raw_l)
            right = (
                stub_right
                if pd.isna(raw_r)
                else clip_to_contig(str(rec["chrom"]), int(raw_r), contig_len)
            )
        else:
            left, right = stub_left, stub_right
        left = min(left, stub_left)
        right = max(right, stub_right)
        left, right = clip_terminals_from_genes(
            str(rec["chrom"]), left, right, intron_s, intron_e, genes
        )
        # If clipping leaves no room, retain the intron boundary.
        if left > intron_s - 1:
            left = intron_s
        if right < intron_e + 1:
            right = intron_e
        struct, n_exons, loc_s, loc_e, length, intron_str = _rebuild_exons(
            str(rec["intron_structure"]), left, right
        )
        # Keep an intact intron chain even when a terminal has only its minimum length.
        if n_exons < 2:
            n_degenerate += 1
            continue
        rec["start"] = loc_s
        rec["end"] = loc_e
        rec["n_exons"] = n_exons
        rec["length_nt"] = length
        rec["exon_structure"] = struct
        rec["intron_structure"] = intron_str
        rec["locus_coord"] = f"{rec['chrom']}:{loc_s}-{loc_e}:{rec['strand']}"
        _assign_locus_nearest(rec, genes)
        rows.append(rec)
    if not rows:
        return pd.DataFrame(columns=RESIDUAL_COLUMNS), n_degenerate
    return _with_residual_columns(pd.DataFrame(rows)), n_degenerate


def _with_residual_columns(df: pd.DataFrame) -> pd.DataFrame:
    out = df.copy()
    if "control_max" in out.columns:
        ctrl = pd.to_numeric(out["control_max"], errors="coerce").fillna(0)
    else:
        ctrl = pd.Series([0] * len(out), index=out.index)
    if "control_n_detected" not in out.columns:
        out["control_n_detected"] = [1 if float(v) > 0 else 0 for v in ctrl]
    if "cohort" not in out.columns:
        out["cohort"] = ["shared" if float(v) > 0 else "silent" for v in ctrl]
    for col in RESIDUAL_COLUMNS:
        if col not in out.columns:
            out[col] = ""
    return out[RESIDUAL_COLUMNS]


def _member_int(m: dict, *keys: str, default: int = 0) -> int:
    """First present numeric field. Unlike `or`, a written 0 is kept."""
    for k in keys:
        if k not in m:
            continue
        v = m[k]
        if v is None or v == "" or (isinstance(v, float) and pd.isna(v)):
            continue
        try:
            return int(v)
        except (TypeError, ValueError):
            continue
    return default


def _members_have_labeled_groups(members: list[dict]) -> bool:
    """True when leak rows carry a control/treat contrast (not catalog-only)."""
    for m in members:
        if _member_int(m, "treat_n_detected", "treat_sum"):
            return True
        if _member_int(m, "control_max", "control_n_detected"):
            return True
        if str(m.get("cohort") or "") in {"shared", "silent"}:
            return True
    return False


# Minimum fraction of representative-chain junction support that must be
# `cohort=shared` to classify the clustered locus as shared.
SHARED_MIN_WEIGHT = 0.25


def _cluster_cohort(
    chain: list[dict],
    *,
    control_max: int,
    control_n: int,
    shared_min_weight: float = SHARED_MIN_WEIGHT,
) -> str:
    """Classify a clustered locus using its representative intron chain,
    weighted by junction support so a weak minor junction cannot veto strong
    treat-specific main junctions.
    """
    labels = [str(m.get("cohort") or "") for m in chain if str(m.get("cohort") or "")]
    if labels:
        total_w = 0
        shared_w = 0
        for m in chain:
            w = max(1, _member_int(m, "support_sum", "treat_sum"))
            total_w += w
            if str(m.get("cohort") or "") == "shared":
                shared_w += w
        if shared_w > 0 and (len(chain) == 1 or shared_w / max(1, total_w) >= shared_min_weight):
            return "shared"
        if any(c == "silent" for c in labels):
            return "silent"
        if any(c == "cohort" for c in labels):
            return "cohort"
    if control_max > 0 or control_n > 0:
        return "shared"
    return "cohort"


def _cluster_record(
    members: list[dict],
    residual_id: str,
    contig_len: dict[str, int] | None = None,
    *,
    shared_min_weight: float = SHARED_MIN_WEIGHT,
) -> dict:
    chain = representative_introns(members)
    chrom = str(members[0]["chrom"])
    cap = None
    if contig_len:
        cap = contig_len.get(chrom) or contig_len.get(chrom_key(chrom))
    struct, n_exons, loc_s, loc_e = exon_structure(chain, contig_end=cap)
    nearest_name, nearest_d = _nearest_from_members(members)
    chain_src = chain or members
    control_max = max(_member_int(m, "control_max") for m in chain_src)
    control_n = max(_member_int(m, "control_n_detected") for m in chain_src)
    if control_n == 0 and control_max > 0:
        control_n = 1
    labeled = _members_have_labeled_groups(members)
    if labeled:
        treat_n = max(_member_int(m, "treat_n_detected") for m in members)
        treat_sum = int(sum(_member_int(m, "treat_sum") for m in members))
    else:
        treat_n = max(_member_int(m, "n_detected", "treat_n_detected") for m in members)
        treat_sum = int(sum(_member_int(m, "support_sum", "treat_sum") for m in members))
    cohort = _cluster_cohort(
        chain_src,
        control_max=control_max,
        control_n=control_n,
        shared_min_weight=shared_min_weight,
    )
    return {
        "residual_id": residual_id,
        "chrom": chrom,
        "start": loc_s,
        "end": loc_e,
        "strand": members[0]["strand"],
        "n_junctions": len(members),
        "n_exons": n_exons,
        "length_nt": sum(e - s + 1 for s, e in (map(int, p.split("-")) for p in struct.split(",")))
        if struct
        else 0,
        "exon_structure": struct,
        "intron_structure": ",".join(f"{int(c['start'])}-{int(c['end'])}" for c in chain),
        "nearest_gene_name": nearest_name,
        "nearest_distance_bp": nearest_d,
        "control_max": control_max,
        "control_n_detected": control_n,
        "cohort": cohort,
        "treat_sum": treat_sum,
        "treat_n_detected": treat_n,
        "n_shared_site": _n_shared_site(members),
        "status": "unassembled",
    }


def _nearest_from_members(members: list[dict]) -> tuple[str, object]:
    """Name and distance from the same intron (argmin of nearest_distance_bp)."""
    best_d: float | None = None
    best_name = ""
    for m in members:
        d = _num(m.get("nearest_distance_bp"))
        if d is None:
            continue
        name = str(m.get("nearest_gene_name") or "")
        if name in {"", "nan", "NA"}:
            name = ""
        if best_d is None or d < best_d:
            best_d = d
            best_name = name
    return best_name, (best_d if best_d is not None else "")


def _assign_locus_nearest(rec: dict, genes: GeneBodies | None) -> None:
    """Write nearest of the residual locus (the 1 kb gate interval).

    Stranded loci use same-strand distance. Unstranded loci (strand '.') use
    either-strand distance, matching the unstranded 1 kb gate.
    """
    if not genes:
        return
    chrom = str(rec["chrom"])
    start, end = int(rec["start"]), int(rec["end"])
    strand = str(rec["strand"])
    if strand in {".", "", "*", "nan", "NA"}:
        name, d = nearest_any_strand(chrom, start, end, genes)
    else:
        name, d = nearest_same_strand(chrom, start, end, strand, genes)
    rec["nearest_gene_name"] = name
    rec["nearest_distance_bp"] = "" if d is None else d


def _n_shared_site(members: list[dict]) -> int:
    """Count splice sites used by more than one intron (not pairwise)."""
    donors = Counter(int(m["start"]) for m in members)
    accs = Counter(int(m["end"]) for m in members)
    return sum(1 for c in donors.values() if c > 1) + sum(1 for c in accs.values() if c > 1)


def _intron_span(members: list[dict]) -> tuple[int, int]:
    chain = representative_introns(members)
    if not chain:
        return 0, 0
    return min(int(c["start"]) for c in chain), max(int(c["end"]) for c in chain)


def cluster_leak(
    leak: pd.DataFrame,
    *,
    min_exon: int = MIN_EXON_NT,
    max_exon: int = MAX_EXON_NT,
    genes: GeneBodies | None = None,
    contig_len: dict[str, int] | None = None,
    covered_exons: set[tuple[str, str, int, int]] | None = None,
    shared_min_weight: float = SHARED_MIN_WEIGHT,
) -> tuple[pd.DataFrame, int]:
    src = select_junctions(leak, genes)
    if src.empty:
        return pd.DataFrame(columns=RESIDUAL_COLUMNS), 0
    rows = src.to_dict(orient="records")
    clusters = cluster_junctions(
        rows,
        min_exon=min_exon,
        max_exon=max_exon,
        genes=genes,
        covered_exons=covered_exons,
    )
    out_rows: list[dict] = []
    n_degenerate = 0
    for members in clusters:
        rec = _cluster_record(
            members, "", contig_len=contig_len, shared_min_weight=shared_min_weight
        )
        # Use the intron span; terminal flanks do not define proximity.
        if genes:
            span_s, span_e = _intron_span(members)
            chrom, strand = str(rec["chrom"]), str(rec["strand"])
            if overlaps_gene_body(chrom, span_s, span_e, genes):
                continue
            if strand in {".", "", "*", "nan", "NA"}:
                _name, close_d = nearest_any_strand(chrom, span_s, span_e, genes)
            else:
                _name, close_d = nearest_same_strand(chrom, span_s, span_e, strand, genes)
            if close_d is not None and close_d < CLOSE_SAME_STRAND_NT:
                continue
            if close_to_small_rna(chrom, span_s, span_e, genes):
                continue
            clipped = _clip_record_terminals(rec, genes, contig_len=contig_len)
            if clipped is None:
                n_degenerate += 1
                continue
            rec = clipped
        _assign_locus_nearest(rec, genes)
        rec["locus_coord"] = f"{rec['chrom']}:{rec['start']}-{rec['end']}:{rec['strand']}"
        out_rows.append(rec)
    if not out_rows:
        return pd.DataFrame(columns=RESIDUAL_COLUMNS), n_degenerate
    out = pd.DataFrame(out_rows)
    out = out.sort_values(
        ["n_junctions", "treat_sum", "treat_n_detected", "chrom", "start"],
        ascending=[False, False, False, True, True],
        kind="mergesort",
    )
    out["residual_id"] = [f"RSDL.{i}" for i in range(1, len(out) + 1)]
    return out[RESIDUAL_COLUMNS], n_degenerate


def _clip_record_terminals(
    rec: dict, genes: GeneBodies, contig_len: dict[str, int] | None = None
) -> dict | None:
    """Crop stub/coverage terminals off gene bodies. Degenerate if no room."""
    introns = parse_exons(rec.get("intron_structure"))
    exons = parse_exons(rec.get("exon_structure"))
    if not introns or not exons:
        return rec
    intron_s, intron_e = introns[0][0], introns[-1][1]
    left = exons[0][0] if exons[0][1] == intron_s - 1 else intron_s
    right = exons[-1][1] if exons[-1][0] == intron_e + 1 else intron_e
    left, right = clip_terminals_from_genes(
        str(rec["chrom"]), left, right, intron_s, intron_e, genes
    )
    right = clip_to_contig(str(rec["chrom"]), right, contig_len)
    if left > intron_s - 1:
        left = intron_s
    if right < intron_e + 1:
        right = intron_e
    struct, n_exons, loc_s, loc_e, length, intron_str = _rebuild_exons(
        str(rec["intron_structure"]), left, right
    )
    if n_exons < 2:
        return None
    rec["start"] = loc_s
    rec["end"] = loc_e
    rec["n_exons"] = n_exons
    rec["length_nt"] = length
    rec["exon_structure"] = struct
    rec["intron_structure"] = intron_str
    rec["locus_coord"] = f"{rec['chrom']}:{loc_s}-{loc_e}:{rec['strand']}"
    return rec


def _write_empty(dest: Path) -> pd.DataFrame:
    dest.parent.mkdir(parents=True, exist_ok=True)
    dest.write_text("\t".join(RESIDUAL_COLUMNS) + "\n", encoding="utf-8")
    gtf = dest.with_name(RESIDUAL_GTF)
    gtf.write_text("", encoding="utf-8")
    _write_residual_stats(dest, 0, 0)
    return pd.DataFrame(columns=RESIDUAL_COLUMNS)


def write_residual_gtf(df: pd.DataFrame, dest: Path) -> None:
    """StringTie-shaped GTF: gene_id=RSDL.n, transcript_id=RSDL.n.1."""
    dest.parent.mkdir(parents=True, exist_ok=True)
    if df is None or df.empty:
        dest.write_text("", encoding="utf-8")
        return
    lines: list[str] = []
    for rec in df.to_dict(orient="records"):
        rid = str(rec["residual_id"])
        chrom = str(rec["chrom"])
        strand = str(rec["strand"])
        exons = parse_exons(rec.get("exon_structure"))
        if not exons:
            continue
        exons = sorted(exons)
        gs, ge = exons[0][0], exons[-1][1]
        tid = f"{rid}.1"
        gattr = f'gene_id "{rid}";'
        tattr = f'gene_id "{rid}"; transcript_id "{tid}";'
        lines.append(f"{chrom}\ttxnova\tgene\t{gs}\t{ge}\t.\t{strand}\t.\t{gattr}")
        lines.append(f"{chrom}\ttxnova\ttranscript\t{gs}\t{ge}\t.\t{strand}\t.\t{tattr}")
        for s, e in exons:
            lines.append(f"{chrom}\ttxnova\texon\t{s}\t{e}\t.\t{strand}\t.\t{tattr}")
    dest.write_text("\n".join(lines) + ("\n" if lines else ""), encoding="utf-8")


def write_universe_gtf(merged: Path, residual_gtf: Path, dest: Path) -> None:
    dest.parent.mkdir(parents=True, exist_ok=True)
    with dest.open("w", encoding="utf-8") as out:
        if merged.is_file() and merged.stat().st_size:
            last = ""
            with merged.open(encoding="utf-8", errors="replace") as fh:
                for line in fh:
                    if not is_model_gtf_line(line):
                        continue
                    if 'gene_id "RSDL.' in line or "gene_id 'RSDL." in line:
                        raise TxNovaError(
                            f"{merged} already contains RSDL. gene_id; refuse to concatenate"
                        )
                    out.write(line)
                    last = line
            if last and not last.endswith("\n"):
                out.write("\n")
        if residual_gtf.is_file() and residual_gtf.stat().st_size:
            with residual_gtf.open(encoding="utf-8", errors="replace") as fh:
                for line in fh:
                    out.write(line)


def write_residuals(
    leak_tsv: Path,
    dest: Path,
    *,
    gene_gtfs: list[Path] | None = None,
    samples_json: str | None = None,
    min_mapq: int = 10,
    skip_duplicate: str = "auto",
    require_unique_nh: bool = False,
    fasta: Path | None = None,
    max_exon: int = MAX_EXON_NT,
    shared_min_weight: float = SHARED_MIN_WEIGHT,
) -> pd.DataFrame:
    if not leak_tsv.is_file() or leak_tsv.stat().st_size == 0:
        return _write_empty(dest)
    leak = pd.read_csv(leak_tsv, sep="\t")
    if leak.empty:
        return _write_empty(dest)
    genes = merge_gene_bodies(gene_gtfs)
    contig_len = load_contig_lengths(fasta)
    covered_exons: set[tuple[str, str, int, int]] | None = None
    if samples_json:
        has_samples = False
        try:
            parsed_samples = json.loads(samples_json)
            has_samples = bool(isinstance(parsed_samples, dict) and parsed_samples.get("samples"))
        except json.JSONDecodeError:
            has_samples = False
        if has_samples:
            src = select_junctions(leak, genes or None)
            if not src.empty:
                cands = _candidate_internal_exons(
                    src.to_dict(orient="records"),
                    max_exon=max_exon,
                    genes=genes or None,
                )
                covered_exons = _check_covered_internal_exons(
                    cands,
                    samples_json,
                    min_mapq=min_mapq,
                    skip_duplicate=skip_duplicate,
                    require_unique_nh=require_unique_nh,
                )
    out, n_deg = cluster_leak(
        leak,
        max_exon=max_exon,
        genes=genes or None,
        contig_len=contig_len or None,
        covered_exons=covered_exons,
        shared_min_weight=shared_min_weight,
    )
    dest.parent.mkdir(parents=True, exist_ok=True)
    if out.empty:
        _write_empty(dest)
        _write_residual_stats(dest, 0, n_deg)
        return out
    if samples_json:
        out, n_cov = _extend_with_coverage(
            out,
            samples_json,
            genes=genes or None,
            min_mapq=min_mapq,
            skip_duplicate=skip_duplicate,
            require_unique_nh=require_unique_nh,
            fasta=fasta,
            contig_len=contig_len or None,
        )
        n_deg += n_cov
    if out.empty:
        _write_empty(dest)
        _write_residual_stats(dest, 0, n_deg)
        return out
    out.to_csv(dest, sep="\t", index=False)
    write_residual_gtf(out, dest.with_name(RESIDUAL_GTF))
    n_multi = int((out["n_junctions"] >= 2).sum())
    _write_residual_stats(dest, len(out), n_deg)
    log.info(
        "residual loci: %s (%s with ≥2 junctions, %s degenerate dropped)",
        len(out),
        n_multi,
        n_deg,
    )
    return out


def _write_residual_stats(dest: Path, n_loci: int, n_degenerate: int) -> None:
    dest.parent.mkdir(parents=True, exist_ok=True)
    (dest.parent / RESIDUAL_STATS).write_text(
        json.dumps({"n_loci": int(n_loci), "n_degenerate": int(n_degenerate)}) + "\n",
        encoding="utf-8",
    )


def _extend_with_coverage(
    out: pd.DataFrame,
    samples_json: str,
    *,
    genes: GeneBodies | None,
    min_mapq: int,
    skip_duplicate: str,
    require_unique_nh: bool = False,
    fasta: Path | None = None,
    contig_len: dict[str, int] | None = None,
) -> tuple[pd.DataFrame, int]:
    from txnova import _core  # type: ignore[attr-defined]

    with tempfile.TemporaryDirectory(prefix="txnova_term_") as td:
        tmp = Path(td)
        loci = tmp / "residual.introns.tsv"
        extents_path = tmp / "residual.terminals.tsv"
        rows: list[str] = ["residual_id\tchrom\tstrand\tintron_start\tintron_end"]
        for rec in out.to_dict(orient="records"):
            introns = parse_exons(rec.get("intron_structure"))
            if not introns:
                continue
            rows.append(
                f"{rec['residual_id']}\t{rec['chrom']}\t{rec['strand']}\t"
                f"{introns[0][0]}\t{introns[-1][1]}"
            )
        loci.write_text("\n".join(rows) + "\n", encoding="utf-8")
        cfg = {
            "min_mapq": min_mapq,
            "skip_duplicate": skip_duplicate,
            "require_unique_nh": require_unique_nh,
            "max_terminal_nt": MAX_TERMINAL_NT,
            "min_depth": MIN_TERMINAL_DEPTH,
            "max_gap_nt": MAX_TERMINAL_GAP_NT,
        }
        if fasta is not None:
            cfg["fasta"] = str(fasta)
        _core.extend_terminals(str(loci), str(extents_path), samples_json, json.dumps(cfg))
        if not extents_path.is_file() or extents_path.stat().st_size == 0:
            return out, 0
        extents = pd.read_csv(extents_path, sep="\t")
        if extents.empty:
            return out, 0
        return apply_terminal_extents(out, extents, genes, contig_len=contig_len)
