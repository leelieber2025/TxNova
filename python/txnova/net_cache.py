"""Content-addressed cache for outbound annotation APIs.

Keys are derived strictly from biological content (assembly + chrom + exons for
conservation, peptide sequence SHA-256 for Pfam/folding, UniProt accession +
PDB SHA-256 for Foldseek/function) — never from mutable run-local `locus_id`s
such as `RSDL.1`.

Only completed or permanently-absent results are cached; transient network
errors are never cached so subsequent runs retry only those items.
`clear_net_cache` removes the entire cache directory (called by `--force`).
"""

from __future__ import annotations

import hashlib
import json
import os
import shutil
from pathlib import Path
from typing import Any

NET_CACHE_DIRNAME = ".net_cache"


def _sha256_str(text: str) -> str:
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def _sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def conservation_key(genome: str | None, chrom: str, exons: list[tuple[int, int]]) -> str:
    norm_exons = ",".join(f"{int(s)}-{int(e)}" for s, e in sorted(exons))
    return _sha256_str(f"cons|{genome or ''}|{chrom}|{norm_exons}")


def pfam_key(peptide: str) -> str:
    seq = "".join(str(peptide).split()).upper()
    return _sha256_str(f"pfam|{seq}")


def fold_key(source: str, target_id: str, peptide: str) -> str:
    seq = "".join(str(peptide).split()).upper()
    return _sha256_str(f"fold|{source}|{target_id}|{seq}")


def function_key(uniprot: str, pdb_bytes: bytes) -> str:
    pdb_hash = _sha256_bytes(pdb_bytes) if pdb_bytes else ""
    return _sha256_str(f"fn|{uniprot}|{pdb_hash}")


class NetCache:
    """Simple JSON-backed content-addressed cache per namespace."""

    def __init__(self, cache_dir: Path) -> None:
        self.cache_dir = cache_dir
        self._mem: dict[str, dict[str, Any]] = {}

    def _path(self, namespace: str) -> Path:
        return self.cache_dir / f"{namespace}.json"

    def _load(self, namespace: str) -> dict[str, Any]:
        if namespace in self._mem:
            return self._mem[namespace]
        p = self._path(namespace)
        data: dict[str, Any] = {}
        if p.is_file():
            try:
                raw = json.loads(p.read_text(encoding="utf-8"))
                if isinstance(raw, dict):
                    data = raw
            except (OSError, json.JSONDecodeError):
                data = {}
        self._mem[namespace] = data
        return data

    def get(self, namespace: str, key: str) -> dict[str, Any] | None:
        val = self._load(namespace).get(key)
        return val if isinstance(val, dict) else None

    def put(self, namespace: str, key: str, value: dict[str, Any]) -> None:
        bucket = self._load(namespace)
        bucket[key] = value
        self.cache_dir.mkdir(parents=True, exist_ok=True)
        p = self._path(namespace)
        tmp = p.with_name(f".{p.name}.{os.getpid()}.tmp")
        tmp.write_text(json.dumps(bucket, sort_keys=True) + "\n", encoding="utf-8")
        os.replace(tmp, p)

    def pdb_path(self, key: str) -> Path:
        return self.cache_dir / "pdb" / f"{key}.pdb"

    def get_pdb(self, key: str) -> str | None:
        p = self.pdb_path(key)
        if p.is_file():
            try:
                return p.read_text(encoding="utf-8", errors="replace")
            except OSError:
                return None
        return None

    def put_pdb(self, key: str, pdb_text: str) -> None:
        p = self.pdb_path(key)
        p.parent.mkdir(parents=True, exist_ok=True)
        tmp = p.with_name(f".{p.name}.{os.getpid()}.tmp")
        tmp.write_text(pdb_text, encoding="utf-8")
        os.replace(tmp, p)


def clear_net_cache(outdir: Path) -> None:
    for rel in (
        NET_CACHE_DIRNAME,
        f"candidates/{NET_CACHE_DIRNAME}",
        f"fold/{NET_CACHE_DIRNAME}",
    ):
        d = outdir / rel
        if d.is_dir():
            shutil.rmtree(d, ignore_errors=True)
