"""RepeatMasker overlap on residual exons. Used as an optional detection gate."""

from __future__ import annotations

import bisect
from pathlib import Path

from txnova.errors import TxNovaError


def _chrom_key(name: str) -> str:
    n = str(name)
    if n.lower().startswith("chr"):
        n = n[3:]
    if n.upper() in {"M", "MT"}:
        return "MT"
    return n


def parse_exons(exon_structure: str) -> list[tuple[int, int]]:
    out: list[tuple[int, int]] = []
    for part in str(exon_structure or "").split(","):
        part = part.strip()
        if not part or "-" not in part:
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


def _merge_intervals(ivs: list[tuple[int, int]]) -> list[tuple[int, int]]:
    if not ivs:
        return []
    ivs.sort()
    merged: list[tuple[int, int]] = [ivs[0]]
    for s, e in ivs[1:]:
        ps, pe = merged[-1]
        if s <= pe:
            if e > pe:
                merged[-1] = (ps, e)
        else:
            merged.append((s, e))
    return merged


def load_rmsk(path: Path) -> dict[str, list[tuple[int, int]]]:
    path = Path(path)
    if not path.is_file():
        raise TxNovaError(f"RepeatMasker BED not found: {path}")
    raw: dict[str, list[tuple[int, int]]] = {}
    try:
        fh = path.open(encoding="utf-8", errors="replace")
    except OSError as e:
        raise TxNovaError(f"RepeatMasker BED not found: {path}") from e
    with fh:
        for i, line in enumerate(fh, start=1):
            stripped = line.strip()
            if (
                not stripped
                or stripped.startswith("#")
                or stripped.startswith(("track ", "browser "))
            ):
                continue
            p = line.rstrip("\r\n").split("\t")
            if len(p) < 3:
                continue
            try:
                start, end = int(p[1]), int(p[2])
            except ValueError as e:
                if i == 1:
                    continue
                raise TxNovaError(f"RepeatMasker BED {path} line {i}: invalid coordinates") from e
            if end <= start:
                continue
            ck = _chrom_key(p[0])
            raw.setdefault(ck, []).append((start, end))
    return {ck: _merge_intervals(ivs) for ck, ivs in raw.items()}


def _overlap(a0: int, a1: int, b0: int, b1: int) -> int:
    return max(0, min(a1, b1) - max(a0, b0))


def rmsk_frac(
    chrom: str,
    exon_structure: str,
    length_nt: int,
    idx: dict[str, list[tuple[int, int]]],
) -> float:
    if length_nt <= 0:
        return 0.0
    intervals = idx.get(_chrom_key(chrom), []) or idx.get(chrom, [])
    if not intervals:
        return 0.0
    starts = [iv[0] for iv in intervals]
    total = 0
    for es, ee in parse_exons(exon_structure):
        e0, e1 = es - 1, ee
        # Merged intervals are disjoint and sorted by start (and therefore end).
        pos = bisect.bisect_right(starts, e0)
        j = max(0, pos - 1)
        while j < len(intervals):
            rs, re = intervals[j]
            if rs >= e1:
                break
            if re > e0:
                total += _overlap(e0, e1, rs, re)
            j += 1
    return min(1.0, total / length_nt)
