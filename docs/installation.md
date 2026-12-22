# Installation

## Requirements

- **Python 3.10+**
- A coordinate-sorted, indexed BAM (STAR or HISAT2). TxNova does not align.
- Mouse (GRCm39 / GENCODE M39) or human (GRCh38 / GENCODE). `species: auto`
  infers which; only those two are supported.

`pip install txnova` installs a prebuilt wheel on Linux and macOS. On Windows
use WSL2. Rust is only needed for a source build.

## Install

```bash
pip install txnova
# or
conda install -c conda-forge -c bioconda txnova
```

Then:

```bash
txnova --version
python -c "import txnova._core as core; print(core.core_version())"
```

If `import txnova._core` raises `ImportError`, there is no wheel for your
platform yet — see [Development install](#development-install) (that path
needs a Rust toolchain) or file an issue.

Core Python dependencies come with the wheel: `typer`, `pydantic`, `pyyaml`,
`pandas`, `rich`, `jinja2`, `pydeseq2`, `numpy`, `scipy`.

## Optional: network access for structure and conservation

Two optional steps make outbound HTTPS calls. Both default **off** (`false`) so
unpublished peptide sequences and coordinates are not uploaded unless you opt in:

| Config flag | Calls | What it adds |
|---|---|---|
| `coding.fold: true` | AlphaFold DB, ESMFold, UniProt, Foldseek | 3D models and structural-homolog search for the top 30 gene-like loci |
| `coding.orphan: true` | UCSC, EBI HMMER/Pfam | Conservation and Pfam on those same top 30 (and Stage 2 ranking) |

Transient network failures are recorded as warnings and retried on the next run
without failing the pipeline (see [Configuration](configuration.md#coding)).

## Next steps

| Step | Page |
|------|------|
| Align FASTQ if you still have it | [Preparing input BAMs](tutorials/t_prepare_bams.ipynb) |
| Run your first analysis | [Quickstart](quickstart.md) |
| Every config field | [Configuration reference](configuration.md) |
| What the pipeline writes | [Output reference](outputs.md) |

## Development install

Only for changing the code or running the test suite. This compiles the
Rust engine; you need `rustc` / `cargo` (`rustup`) and the C/clang headers
that `rust-htslib` links against:

- `clang` and `libclang` (set `LIBCLANG_PATH` if the toolchain cannot find it)
- development packages for `zlib`, `bzip2`, and `xz` (`liblzma`)

On Debian/Ubuntu: `sudo apt install clang libclang-dev zlib1g-dev libbz2-dev liblzma-dev`.
On macOS: `brew install llvm zlib bzip2 xz`.

```bash
curl --proto '=https' --tlsv1.2 -sSf https://sh.rustup.rs | sh
git clone https://github.com/leelieber2025/TxNova.git
cd TxNova
pip install -e ".[dev]"
pytest -q
```

`[dev]` adds `pytest`, `ruff`, `mypy`, and `maturin`. After editing Rust:
`maturin develop`.

Docs are on [txnova.readthedocs.io/en/latest/](https://txnova.readthedocs.io/en/latest/).
Local preview:

```bash
pip install -r docs/requirements.txt
sphinx-build -b dirhtml docs docs/_build/html
```

Open `docs/_build/html/index.html`. If the published site 404s while the
build log is green, use `/en/latest/`, not `/en/stable/` — `stable` exists
only after a Git tag.

## Releasing wheels

Push a tag `v*` (for example `v0.1.0`). GitHub Actions builds manylinux and
macOS wheels plus an sdist and publishes them to PyPI. Users then get those
wheels from `pip install txnova`. Configure a PyPI **trusted publisher**
for this repo, workflow `release.yml`, environment `pypi`.
