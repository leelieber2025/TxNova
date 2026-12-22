"""Function hints from structure: Foldseek against PDB / AlphaFold DB.

This is fold similarity, not docking. A hit is a homolog with a similar
3D fold; the target description is the function guess. Named proteins
also get the Swiss-Prot FUNCTION comment when a UniProt accession exists.
"""

from __future__ import annotations

import json
import time
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path

import pandas as pd

from txnova import USER_AGENT
from txnova.logging import get_logger

log = get_logger("txnova.function")

FS_TICKET = "https://search.foldseek.com/api/ticket"
FS_STATUS = "https://search.foldseek.com/api/ticket/{tid}"
FS_RESULT = "https://search.foldseek.com/api/result/{tid}/0"
UNIPROT = "https://rest.uniprot.org/uniprotkb/{acc}.json"

# Keep only confident structural matches
MIN_PROB = 0.5
MAX_EVALUE = 1e-3
TOP_N = 5


_RETRYABLE_STATUS = {429, 500, 502, 503, 504}
FUNCTION_COLUMNS = [
    "locus_id",
    "gene",
    "uniprot",
    "source",
    "mean_plddt",
    "curated_function",
    "fold_description",
    "fold_target",
    "fold_db",
    "fold_evalue",
    "fold_prob",
    "fold_seq_id",
    "n_hits",
    "error",
]


def _clean_val(v: object) -> object:
    if v is None:
        return ""
    if isinstance(v, float) and pd.isna(v):
        return ""
    return v


def _http_json(url: str, timeout: int = 60) -> dict:
    req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    last: Exception | None = None
    for attempt in range(3):
        try:
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                return json.loads(resp.read().decode())
        except urllib.error.HTTPError as e:
            last = e
            if e.code not in _RETRYABLE_STATUS or attempt == 2:
                raise
            time.sleep(min(8, 2**attempt))
        except (urllib.error.URLError, TimeoutError, OSError) as e:
            last = e
            if attempt == 2:
                raise
            time.sleep(min(8, 2**attempt))
    assert last is not None
    raise last  # pragma: no cover


def uniprot_function(acc: str) -> str:
    """Fetch Swiss-Prot FUNCTION text for `acc`.

    Returns `""` when the entry has no FUNCTION comment or returns HTTP 404.
    Transient network / timeout / 5xx errors propagate so callers record the
    error instead of caching an empty string.
    """
    if not acc:
        return ""
    q_acc = urllib.parse.quote(acc, safe="")
    try:
        data = _http_json(UNIPROT.format(acc=q_acc), timeout=45)
    except urllib.error.HTTPError as e:
        if e.code == 404:
            return ""
        raise
    bits = []
    for c in data.get("comments") or []:
        if c.get("commentType") != "FUNCTION":
            continue
        for t in c.get("texts") or []:
            v = (t.get("value") or "").strip()
            if v:
                bits.append(v)
    return " ".join(bits)


def _parse_hits(payload: dict) -> list[dict]:
    out: list[dict] = []
    for block in payload.get("results") or []:
        if not isinstance(block, dict):
            continue
        db = str(block.get("db") or "")
        raw_aln = block.get("alignments") or []
        entries: list[dict] = []
        for item in raw_aln:
            if isinstance(item, list):
                entries.extend(x for x in item if isinstance(x, dict))
            elif isinstance(item, dict):
                entries.append(item)
        for h in entries:
            try:
                ev = float(h.get("eval"))  # type: ignore[arg-type]
                prob = float(h.get("prob"))  # type: ignore[arg-type]
            except (TypeError, ValueError):
                continue
            if prob < MIN_PROB or ev > MAX_EVALUE:
                continue
            target = str(h.get("target") or "")
            desc = target
            # "AF-... ModelName" or "pdbid ... description"
            parts = target.split(None, 1)
            if len(parts) == 2:
                desc = parts[1]
            out.append(
                {
                    "db": db,
                    "target": target.split()[0] if target else "",
                    "description": desc,
                    "prob": prob,
                    "evalue": ev,
                    "seq_id": h.get("seqId"),
                    "taxon": h.get("taxName") or "",
                }
            )
    out.sort(key=lambda r: (r["evalue"], -r["prob"]))
    return out


def _multipart(fields: list[tuple[str, str]], files: list[tuple[str, Path]]) -> tuple[bytes, str]:
    import uuid

    boundary = "----TxNova" + uuid.uuid4().hex
    chunks: list[bytes] = []
    for name, value in fields:
        chunks.append(
            f'--{boundary}\r\nContent-Disposition: form-data; name="{name}"\r\n\r\n{value}\r\n'.encode()
        )
    for name, path in files:
        safe_name = path.name.replace('"', "_").replace("\r", "_").replace("\n", "_")
        header = (
            f'--{boundary}\r\nContent-Disposition: form-data; name="{name}"; '
            f'filename="{safe_name}"\r\nContent-Type: application/octet-stream\r\n\r\n'
        )
        chunks.append(header.encode())
        chunks.append(path.read_bytes())
        chunks.append(b"\r\n")
    chunks.append(f"--{boundary}--\r\n".encode())
    return b"".join(chunks), boundary


def foldseek_search(pdb: Path, *, timeout_s: int = 180) -> list[dict]:
    body, boundary = _multipart(
        [
            ("mode", "3diaa"),
            ("database[]", "pdb100"),
            ("database[]", "afdb50"),
        ],
        [("q", pdb)],
    )
    req = urllib.request.Request(
        FS_TICKET,
        data=body,
        method="POST",
        headers={
            "User-Agent": USER_AGENT,
            "Content-Type": f"multipart/form-data; boundary={boundary}",
        },
    )
    with urllib.request.urlopen(req, timeout=60) as resp:
        ticket = json.loads(resp.read().decode())
    tid = ticket.get("id")
    if not tid:
        raise RuntimeError(f"no Foldseek ticket: {ticket}")
    q_tid = urllib.parse.quote(str(tid), safe="")
    deadline = time.time() + timeout_s
    while time.time() < deadline:
        st = _http_json(FS_STATUS.format(tid=q_tid), timeout=30)
        status = str(st.get("status") or "").upper()
        if status in {"COMPLETE", "COMPLETED"}:
            break
        if status in {"ERROR", "FAILED"}:
            raise RuntimeError(f"Foldseek failed: {st}")
        time.sleep(3)
    else:
        raise TimeoutError(f"Foldseek timed out for {pdb.name}")
    payload = _http_json(FS_RESULT.format(tid=q_tid), timeout=90)
    return _parse_hits(payload)


def annotate_structures(fold_dir: Path, *, cache_dir: Path | None = None) -> pd.DataFrame:
    from txnova.net_cache import NET_CACHE_DIRNAME, NetCache, function_key
    from txnova.orphan import is_transient_error

    table = fold_dir / "structures.tsv"
    if not table.is_file() or table.stat().st_size == 0:
        out = pd.DataFrame(columns=FUNCTION_COLUMNS)
        out.to_csv(fold_dir / "function.tsv", sep="\t", index=False)
        return out
    try:
        src = pd.read_csv(table, sep="\t")
    except pd.errors.EmptyDataError:
        out = pd.DataFrame(columns=FUNCTION_COLUMNS)
        out.to_csv(fold_dir / "function.tsv", sep="\t", index=False)
        return out
    if src.empty:
        out = pd.DataFrame(columns=FUNCTION_COLUMNS)
        out.to_csv(fold_dir / "function.tsv", sep="\t", index=False)
        return out
    cache = NetCache(cache_dir or (fold_dir / NET_CACHE_DIRNAME))
    rows: list[dict] = []
    for rec in src.to_dict(orient="records"):
        pdb_raw = str(_clean_val(rec.get("pdb")))
        pdb = Path(pdb_raw) if pdb_raw else Path()
        locus = str(_clean_val(rec.get("locus_id")))
        acc = str(_clean_val(rec.get("uniprot")))
        if acc in {"", "nan", "NA"}:
            acc = ""
        pdb_bytes = pdb.read_bytes() if (pdb_raw and pdb.is_file()) else b""
        fn_key = function_key(acc, pdb_bytes)
        cached_entry = cache.get("function", fn_key)
        if cached_entry is not None:
            curated = str(cached_entry.get("curated_function") or "")
            hits = list(cached_entry.get("hits") or [])[:TOP_N]
            err = str(cached_entry.get("error") or "")
        else:
            curated = ""
            uniprot_err = ""
            if acc:
                try:
                    curated = uniprot_function(acc)
                except Exception as e:
                    uniprot_err = f"UniProt {acc}: {e}"
                    log.warning("UniProt function failed for %s: %s", acc, e)
            hits = []
            fs_err = ""
            if pdb_bytes:
                try:
                    hits = foldseek_search(pdb)[:TOP_N]
                    log.info("%s Foldseek %s hits", locus, len(hits))
                except Exception as e:
                    fs_err = str(e)
                    log.warning("Foldseek failed for %s: %s", locus, e)
            err = "; ".join(x for x in (uniprot_err, fs_err) if x)
            if not is_transient_error(err):
                cache.put(
                    "function",
                    fn_key,
                    {"curated_function": curated, "hits": hits, "error": err},
                )
        top = hits[0] if hits else {}
        rows.append(
            {
                "locus_id": locus,
                "gene": _clean_val(rec.get("gene")),
                "uniprot": acc,
                "source": _clean_val(rec.get("source")),
                "mean_plddt": _clean_val(rec.get("mean_plddt")),
                "curated_function": curated,
                "fold_description": top.get("description") or "",
                "fold_target": top.get("target") or "",
                "fold_db": top.get("db") or "",
                "fold_evalue": top.get("evalue") if top else "",
                "fold_prob": top.get("prob") if top else "",
                "fold_seq_id": top.get("seq_id") if top else "",
                "n_hits": len(hits),
                "error": err,
            }
        )
        if hits and locus and "/" not in locus and "\\" not in locus and ".." not in locus:
            hit_path = fold_dir / f"{locus}.foldseek.tsv"
            pd.DataFrame(hits).to_csv(hit_path, sep="\t", index=False)
    out = pd.DataFrame(rows, columns=FUNCTION_COLUMNS)
    out.to_csv(fold_dir / "function.tsv", sep="\t", index=False)
    return out
