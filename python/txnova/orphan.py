"""Evidence for loci with no gene name: conservation + Pfam.

Only `named_overlap=none`. UCSC phyloP / phastCons on exons (mm39 or hg38).
HMMER hmmscan against Pfam for the longest ORF, if any. Network failures
are recorded; they do not fail the run.
"""

from __future__ import annotations

import json
import re
import time
import urllib.error
import urllib.request
from collections.abc import Callable, Iterable
from pathlib import Path
from typing import Any

import pandas as pd

from txnova import USER_AGENT
from txnova.fold import parse_peptides_fa
from txnova.logging import get_logger
from txnova.net_cache import NET_CACHE_DIRNAME, NetCache, conservation_key, pfam_key

log = get_logger("txnova.orphan")

UCSC_TRACK = "https://api.genome.ucsc.edu/getData/track"
HMMER_SEARCH = "https://www.ebi.ac.uk/Tools/hmmer/api/v1/search/hmmscan"
HMMER_RESULT = "https://www.ebi.ac.uk/Tools/hmmer/api/v1/result/{tid}"

# HMMER inclusion threshold
MAX_EVALUE = 0.01
TOP_N = 5

NONE_VALUES = {"", "none", "nan", "na"}
_PFAM_VER = re.compile(r"^(PF\d+)\.\d+$", re.IGNORECASE)

TRACKS = {
    "mm39": {"phylop": "phyloP35way", "phastcons": "phastCons35way"},
    "mm10": {"phylop": "phyloP60wayAll", "phastcons": "phastCons60way"},
    "hg38": {"phylop": "phyloP100way", "phastcons": "phastCons100way"},
    "hg19": {"phylop": "phyloP100wayAll", "phastcons": "phastCons100way"},
}

_PERMANENT_ERROR_FRAGMENTS = (
    "no ucsc conservation track",
    "no exons",
    "empty for ",
    "exceeds esmfold public limit",
    "no alphafold db model",
    "http error 404",
    "404: not found",
)


def is_transient_error(err: Any) -> bool:
    """True when an error string looks like a retryable network/service failure
    rather than a permanent data absence (e.g. unplaced contig, 404, length cap).
    """
    if err is None or (isinstance(err, float) and pd.isna(err)):
        return False
    text = str(err).strip()
    if not text or text.lower() == "nan":
        return False
    parts = [p.strip() for p in text.split(";") if p.strip()]
    for part in parts:
        low = part.lower()
        if not any(frag in low for frag in _PERMANENT_ERROR_FRAGMENTS):
            return True
    return False


ORPHAN_COLUMNS = [
    "locus_id",
    "chrom",
    "start",
    "end",
    "strand",
    "n_exons",
    "length_nt",
    "named_overlap",
    "longest_orf_aa",
    "coding_label",
    "phylop_n",
    "phylop_mean",
    "phylop_max",
    "phylop_frac_pos",
    "phastcons_n",
    "phastcons_mean",
    "pfam_name",
    "pfam_acc",
    "pfam_evalue",
    "pfam_score",
    "pfam_desc",
    "n_pfam",
    "error",
]

FetchFn = Callable[[str, str, str, int, int], list[dict]]
ScanFn = Callable[..., list[dict]]


def ucsc_genome(assembly: str) -> str | None:
    a = (assembly or "").strip().split(".", 1)[0]
    if a in {"GRCm39", "mm39"}:
        return "mm39"
    if a in {"GRCm38", "mm10"}:
        return "mm10"
    if a in {"GRCh38", "hg38"}:
        return "hg38"
    if a in {"GRCh37", "hg19"}:
        return "hg19"
    return None


def is_naming_none(value: Any) -> bool:
    if value is None:
        return True
    if isinstance(value, float) and pd.isna(value):
        return True
    return str(value).strip().lower() in NONE_VALUES


def parse_exons(exon_structure: Any) -> list[tuple[int, int]]:
    out: list[tuple[int, int]] = []
    for part in str(exon_structure or "").split(","):
        part = part.strip()
        if not part or part.lower() in NONE_VALUES or part == ".":
            continue
        if "-" not in part:
            continue
        a, b = part.split("-", 1)
        try:
            start, end = int(a), int(b)
        except ValueError:
            continue
        if end < start:
            start, end = end, start
        out.append((start, end))
    return out


def _num(value: Any) -> float | None:
    if value is None or value == "":
        return None
    try:
        return float(value)
    except (TypeError, ValueError):
        return None


def summarize_wig(
    items: Iterable[dict],
    *,
    clip_start: int | None = None,
    clip_end: int | None = None,
) -> dict[str, Any]:
    total_n = 0
    total_sum = 0.0
    pos_n = 0
    max_val: float | None = None
    for it in items:
        try:
            start = int(it["start"])
            end = int(it["end"])
            value = float(it["value"])
        except (KeyError, TypeError, ValueError):
            continue
        if clip_start is not None:
            start = max(start, clip_start)
        if clip_end is not None:
            end = min(end, clip_end)
        n = end - start
        if n <= 0:
            continue
        total_n += n
        total_sum += value * n
        if value > 0:
            pos_n += n
        if max_val is None or value > max_val:
            max_val = value
    if total_n == 0:
        return {"n": 0, "mean": None, "max": None, "frac_pos": None}
    return {
        "n": total_n,
        "mean": total_sum / total_n,
        "max": max_val,
        "frac_pos": pos_n / total_n,
    }


def _ucsc_chrom(chrom: str) -> str:
    c = str(chrom).strip()
    if not c:
        return c
    if c.lower().startswith("chr"):
        if c[3:].upper() == "MT":
            return "chrM"
        return c
    if c.upper() in {"M", "MT"}:
        return "chrM"
    if c.isdigit() or c.upper() in {"X", "Y"}:
        return f"chr{c.upper()}"
    return c


def _http_json(url: str, *, data: bytes | None = None, timeout: int = 60) -> dict:
    headers = {"User-Agent": USER_AGENT, "Accept": "application/json"}
    if data is not None:
        headers["Content-Type"] = "application/json"
    req = urllib.request.Request(url, data=data, method="POST" if data else "GET", headers=headers)
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        return json.loads(resp.read().decode())


def fetch_track(genome: str, track: str, chrom: str, start_0: int, end_0: int) -> list[dict]:
    uchrom = _ucsc_chrom(chrom)
    url = (
        f"{UCSC_TRACK}?genome={genome};track={track};chrom={uchrom}"
        f";start={start_0};end={end_0};maxItemsOutput=1000000"
    )
    payload = _http_json(url, timeout=90)
    raw = payload.get(track)
    if isinstance(raw, dict):
        raw = raw.get(uchrom) or raw.get(chrom) or next(iter(raw.values()), [])
    if not isinstance(raw, list):
        raise RuntimeError(f"UCSC {track} empty for {uchrom}:{start_0}-{end_0}")
    return raw


def _clip_wig_items(items: Iterable[dict], start_0: int, end_0: int) -> list[dict]:
    clipped: list[dict] = []
    for it in items:
        try:
            s = max(int(it["start"]), start_0)
            e = min(int(it["end"]), end_0)
            val = float(it["value"])
        except (KeyError, TypeError, ValueError):
            continue
        if e > s:
            clipped.append({"start": s, "end": e, "value": val})
    return clipped


def score_conservation(
    chrom: str,
    exons: list[tuple[int, int]],
    *,
    genome: str | None,
    fetch: FetchFn = fetch_track,
) -> dict[str, Any]:
    empty = {
        "phylop_n": 0,
        "phylop_mean": None,
        "phylop_max": None,
        "phylop_frac_pos": None,
        "phastcons_n": 0,
        "phastcons_mean": None,
        "error": "",
    }
    tracks = TRACKS.get(genome or "")
    if not tracks or genome is None:
        empty["error"] = f"no UCSC conservation track for {genome or 'unknown'}"
        return empty
    if not exons:
        empty["error"] = "no exons"
        return empty
    phy_items: list[dict] = []
    ph_items: list[dict] = []
    errors: list[str] = []
    for start, end in exons:
        start_0, end_0 = start - 1, end
        try:
            raw_phy = fetch(genome, tracks["phylop"], chrom, start_0, end_0)
            phy_items.extend(_clip_wig_items(raw_phy, start_0, end_0))
        except (
            urllib.error.URLError,
            TimeoutError,
            OSError,
            RuntimeError,
            json.JSONDecodeError,
            KeyError,
        ) as e:
            errors.append(f"phyloP {chrom}:{start}-{end}: {e}")
        try:
            raw_ph = fetch(genome, tracks["phastcons"], chrom, start_0, end_0)
            ph_items.extend(_clip_wig_items(raw_ph, start_0, end_0))
        except (
            urllib.error.URLError,
            TimeoutError,
            OSError,
            RuntimeError,
            json.JSONDecodeError,
            KeyError,
        ) as e:
            errors.append(f"phastCons {chrom}:{start}-{end}: {e}")
    phy = summarize_wig(phy_items)
    ph = summarize_wig(ph_items)
    return {
        "phylop_n": phy["n"],
        "phylop_mean": phy["mean"],
        "phylop_max": phy["max"],
        "phylop_frac_pos": phy["frac_pos"],
        "phastcons_n": ph["n"],
        "phastcons_mean": ph["mean"],
        "error": "; ".join(errors),
    }


def parse_hmmscan_hits(payload: dict) -> list[dict]:
    result = payload.get("result") if isinstance(payload.get("result"), dict) else payload
    hits = (result or {}).get("hits") or payload.get("hits") or []
    out: list[dict] = []
    for h in hits:
        if not isinstance(h, dict):
            continue
        ev = _num(h.get("evalue") if h.get("evalue") is not None else h.get("E"))
        if ev is None or ev > MAX_EVALUE:
            continue
        raw_meta = h.get("metadata")
        meta: dict[str, Any] = raw_meta if isinstance(raw_meta, dict) else {}
        acc = str(meta.get("accession") or h.get("acc") or h.get("accession") or "")
        m = _PFAM_VER.match(acc)
        if m:
            acc = m.group(1)
        out.append(
            {
                "name": str(meta.get("identifier") or h.get("name") or h.get("hmmname") or ""),
                "acc": acc,
                "evalue": ev,
                "score": _num(h.get("score") if h.get("score") is not None else h.get("bits")),
                "desc": str(meta.get("description") or h.get("desc") or h.get("description") or ""),
            }
        )
    out.sort(key=lambda r: r["evalue"])
    return out


def hmmscan(seq: str, *, name: str = "query", timeout_s: int = 180) -> list[dict]:
    seq = "".join(str(seq).split())
    if not seq:
        return []
    ticket = _http_json(
        HMMER_SEARCH,
        data=json.dumps({"input": f">{name}\n{seq}", "database": "pfam"}).encode(),
        timeout=60,
    )
    tid = ticket.get("id")
    if not tid:
        raise RuntimeError(f"no HMMER ticket: {ticket}")
    deadline = time.time() + timeout_s
    while time.time() < deadline:
        payload = _http_json(HMMER_RESULT.format(tid=tid), timeout=45)
        status = str(payload.get("status") or "").upper()
        if status in {"SUCCESS", "COMPLETE", "COMPLETED", "DONE"}:
            return parse_hmmscan_hits(payload)
        if status in {"ERROR", "FAILED", "FAILURE"}:
            raise RuntimeError(f"HMMER failed: {status}")
        time.sleep(3)
    raise TimeoutError(f"HMMER timed out for {name}")


def collect_orphan_rows(frames: Iterable[pd.DataFrame]) -> pd.DataFrame:
    keep: list[pd.DataFrame] = []
    for df in frames:
        if df is None or df.empty:
            continue
        if "named_overlap" in df.columns:
            keep.append(df.loc[df["named_overlap"].map(is_naming_none)].copy())
        else:
            keep.append(df.copy())
    if not keep:
        return pd.DataFrame()
    out = pd.concat(keep, ignore_index=True)
    if "locus_id" in out.columns:
        out = out.drop_duplicates("locus_id")
    return out


def _empty_table() -> pd.DataFrame:
    return pd.DataFrame(columns=ORPHAN_COLUMNS)


def annotate_orphans(
    tables: list[Path],
    peptides_fa: Path | None,
    dest: Path,
    *,
    assembly: str = "GRCm39",
    min_orf_aa: int = 50,
    fetch: FetchFn | None = None,
    scan: ScanFn | None = None,
    only: Iterable[str] | None = None,
    cache_dir: Path | None = None,
) -> pd.DataFrame:
    frames: list[pd.DataFrame] = []
    for p in tables:
        if not p.is_file() or p.stat().st_size == 0:
            continue
        try:
            frames.append(pd.read_csv(p, sep="\t"))
        except pd.errors.EmptyDataError:
            continue
    src = collect_orphan_rows(frames)
    if only is not None and not src.empty and "locus_id" in src.columns:
        wanted = {str(x) for x in only}
        src = src.loc[src["locus_id"].astype(str).isin(wanted)].copy()
    if not src.empty and "longest_orf_aa" in src.columns:
        aa = pd.to_numeric(src["longest_orf_aa"], errors="coerce").fillna(0)
        src = src.loc[aa >= min_orf_aa].copy()
    dest.parent.mkdir(parents=True, exist_ok=True)
    if src.empty:
        out = _empty_table()
        out.to_csv(dest, sep="\t", index=False)
        return out
    peptides = parse_peptides_fa(peptides_fa) if peptides_fa is not None else {}
    genome = ucsc_genome(assembly)
    fetch_fn = fetch or fetch_track
    scan_fn = scan or hmmscan
    cache = NetCache(cache_dir or (dest.parent / NET_CACHE_DIRNAME))
    rows: list[dict] = []
    for rec in src.to_dict(orient="records"):
        locus = str(rec.get("locus_id") or "")
        chrom = str(rec.get("chrom") or "")
        exons = parse_exons(rec.get("exon_structure"))
        ckey = conservation_key(genome, chrom, exons)
        cached_cons = cache.get("conservation", ckey)
        if cached_cons is not None:
            cons = cached_cons
        else:
            cons = score_conservation(
                chrom,
                exons,
                genome=genome,
                fetch=fetch_fn,
            )
            if not is_transient_error(cons.get("error", "")):
                cache.put("conservation", ckey, cons)
        pep = peptides.get(locus, "")
        hits: list[dict] = []
        hmm_err = ""
        if pep:
            pkey = pfam_key(pep)
            cached_pfam = cache.get("pfam", pkey)
            if cached_pfam is not None:
                hits = list(cached_pfam.get("hits") or [])[:TOP_N]
                hmm_err = str(cached_pfam.get("error") or "")
            else:
                try:
                    hits = list(scan_fn(pep, name=locus)[:TOP_N])
                    log.info("%s hmmscan %s hits", locus, len(hits))
                except Exception as e:
                    hmm_err = str(e)
                    log.warning("hmmscan failed for %s: %s", locus, e)
                if not is_transient_error(hmm_err):
                    cache.put("pfam", pkey, {"hits": hits, "error": hmm_err})
        top = hits[0] if hits else {}
        err = "; ".join(x for x in (cons.get("error") or "", hmm_err) if x)
        rows.append(
            {
                "locus_id": locus,
                "chrom": chrom,
                "start": rec.get("start"),
                "end": rec.get("end"),
                "strand": rec.get("strand"),
                "n_exons": rec.get("n_exons"),
                "length_nt": rec.get("length_nt"),
                "named_overlap": rec.get("named_overlap")
                if not is_naming_none(rec.get("named_overlap"))
                else "none",
                "longest_orf_aa": rec.get("longest_orf_aa"),
                "coding_label": rec.get("coding_label"),
                "phylop_n": cons["phylop_n"],
                "phylop_mean": cons["phylop_mean"],
                "phylop_max": cons["phylop_max"],
                "phylop_frac_pos": cons["phylop_frac_pos"],
                "phastcons_n": cons["phastcons_n"],
                "phastcons_mean": cons["phastcons_mean"],
                "pfam_name": top.get("name") or "",
                "pfam_acc": top.get("acc") or "",
                "pfam_evalue": top.get("evalue") if top else "",
                "pfam_score": top.get("score") if top else "",
                "pfam_desc": top.get("desc") or "",
                "n_pfam": len(hits),
                "error": err,
            }
        )
        log.info(
            "%s phyloP_mean=%s pfam=%s",
            locus,
            cons["phylop_mean"],
            top.get("name") or "",
        )
    out = pd.DataFrame(rows)
    for col in ORPHAN_COLUMNS:
        if col not in out.columns:
            out[col] = ""
    out = out[ORPHAN_COLUMNS]
    out.to_csv(dest, sep="\t", index=False)
    return out
