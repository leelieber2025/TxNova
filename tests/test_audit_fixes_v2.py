"""Regression tests for the 12 audit findings (bridge, gap mask, TPM, chaining,
control ratio, Fickett, TE regex/Pfam, network stamp retry, .fai assembly,
streaming terminal memory, cgroup/Slurm memory, privacy defaults).
"""

from __future__ import annotations

import json
from pathlib import Path

import pandas as pd
import pytest
from txnova import _core
from txnova.config import (
    TxNovaConfig,
    infer_assembly_from_fai,
    load_config,
)
from txnova.errors import TxNovaError
from txnova.gene_score import _te_hit, rank_loci, stage2_adjust, write_gene_rank
from txnova.leak import write_shared
from txnova.orchestrator import _table_error_count
from txnova.orphan import ucsc_genome
from txnova.residual import MAX_EXON_NT, cluster_junctions, write_residuals

FIXTURES = Path(__file__).resolve().parent / "fixtures"


def test_bridge_not_defeated_by_terminal_extension(tmp_path: Path) -> None:
    """Issue 1: A terminal exon extended past the splice site still catches bridges."""
    # junc_bridge.bam has a spliced read with CIGAR N = 451..499 (donor base 450, acceptor 500).
    # Even if locus terminal exon was extended from 450 to 470, bridge must still be caught.
    ref = tmp_path / "ref.gtf"
    ref.write_text(
        'chr1\tX\ttranscript\t500\t700\t.\t+\t.\tgene_id "G_REF"; transcript_id "T_REF";\n'
        'chr1\tX\texon\t500\t700\t.\t+\t.\tgene_id "G_REF"; transcript_id "T_REF";\n',
        encoding="utf-8",
    )
    univ = tmp_path / "univ.gtf"
    univ.write_text(
        ref.read_text()
        + 'chr1\tX\ttranscript\t350\t470\t.\t+\t.\tgene_id "RSDL.1"; transcript_id "RSDL.1.1";\n'
        'chr1\tX\texon\t350\t400\t.\t+\t.\tgene_id "RSDL.1"; transcript_id "RSDL.1.1";\n'
        'chr1\tX\texon\t420\t470\t.\t+\t.\tgene_id "RSDL.1"; transcript_id "RSDL.1.1";\n',
        encoding="utf-8",
    )
    reps = tmp_path / "reps.tsv"
    reps.write_text("locus_id\ttranscript_id\nRSDL.1\tRSDL.1.1\n", encoding="utf-8")
    samples = json.dumps(
        {
            "samples": [
                {
                    "sample_id": "t1",
                    "bam": str(FIXTURES / "junc_bridge.bam"),
                    "dup_flag_seen": False,
                }
            ]
        }
    )
    out = tmp_path / "struct.tsv"
    _core.structure_scan(
        str(univ),
        str(ref),
        "",
        str(reps),
        str(FIXTURES / "genome.fa"),
        samples,
        str(out),
        json.dumps({"strandedness": "unstranded", "min_mapq": 0, "skip_duplicate": "never"}),
    )
    df = pd.read_csv(out, sep="\t")
    assert int(df.iloc[0]["bridge_read_count"]) >= 1


def test_neighbor_residual_masked_in_gap_mean(tmp_path: Path) -> None:
    """Issue 2: Another novel locus in the gap does not inflate gap_mean_depth."""
    # quant_exon_hit.bam has a read at 100..150 (in the gap between RSDL.1 at 10..50 and G_REF at 500..700).
    ref = tmp_path / "ref.gtf"
    ref.write_text(
        'chr1\tX\ttranscript\t500\t700\t.\t+\t.\tgene_id "G_REF"; transcript_id "T_REF";\n'
        'chr1\tX\texon\t500\t700\t.\t+\t.\tgene_id "G_REF"; transcript_id "T_REF";\n',
        encoding="utf-8",
    )
    base_locus = (
        'chr1\tX\ttranscript\t10\t50\t.\t+\t.\tgene_id "RSDL.1"; transcript_id "RSDL.1.1";\n'
        'chr1\tX\texon\t10\t50\t.\t+\t.\tgene_id "RSDL.1"; transcript_id "RSDL.1.1";\n'
    )
    neighbor = (
        'chr1\tX\ttranscript\t100\t200\t.\t+\t.\tgene_id "RSDL.2"; transcript_id "RSDL.2.1";\n'
        'chr1\tX\texon\t100\t200\t.\t+\t.\tgene_id "RSDL.2"; transcript_id "RSDL.2.1";\n'
    )
    reps = tmp_path / "reps.tsv"
    reps.write_text("locus_id\ttranscript_id\nRSDL.1\tRSDL.1.1\n", encoding="utf-8")
    samples = json.dumps(
        {
            "samples": [
                {
                    "sample_id": "t1",
                    "bam": str(FIXTURES / "quant_exon_hit.bam"),
                    "dup_flag_seen": False,
                }
            ]
        }
    )
    cfg = json.dumps({"strandedness": "unstranded", "min_mapq": 0, "skip_duplicate": "never"})

    # Without neighbor in universe, the read at 100..200 raises gap_mean > 0.
    univ_no_nb = tmp_path / "u1.gtf"
    univ_no_nb.write_text(ref.read_text() + base_locus, encoding="utf-8")
    out1 = tmp_path / "s1.tsv"
    _core.structure_scan(
        str(univ_no_nb),
        str(ref),
        "",
        str(reps),
        str(FIXTURES / "genome.fa"),
        samples,
        str(out1),
        cfg,
    )
    gm_unmasked = float(pd.read_csv(out1, sep="\t").iloc[0]["gap_mean_depth"])
    assert gm_unmasked > 0.0

    # With neighbor RSDL.2 covering 100..200 in universe, gap_mean drops to 0.0.
    univ_with_nb = tmp_path / "u2.gtf"
    univ_with_nb.write_text(ref.read_text() + base_locus + neighbor, encoding="utf-8")
    out2 = tmp_path / "s2.tsv"
    _core.structure_scan(
        str(univ_with_nb),
        str(ref),
        "",
        str(reps),
        str(FIXTURES / "genome.fa"),
        samples,
        str(out2),
        cfg,
    )
    gm_masked = float(pd.read_csv(out2, sep="\t").iloc[0]["gap_mean_depth"])
    assert gm_masked == 0.0


def test_residual_does_not_merge_distant_uncovered_loci(tmp_path: Path) -> None:
    """Issue 4: Default MAX_EXON_NT is 2000 and uncovered gaps do not chain."""
    assert MAX_EXON_NT == 2_000
    # 12.5 kb apart -> never merged
    rows = [
        {"chrom": "chr1", "start": 1000, "end": 1200, "strand": "+"},
        {"chrom": "chr1", "start": 13_700, "end": 13_900, "strand": "+"},
    ]
    assert len(cluster_junctions(rows)) == 2

    # 300 bp apart, but zero coverage between them in BAM -> not merged when samples_json given
    leak = tmp_path / "leak.tsv"
    pd.DataFrame(
        [
            {
                "chrom": "chr1",
                "start": 100,
                "end": 160,
                "strand": "+",
                "status": "unassembled",
                "overlaps_gene": False,
                "treat_sum": 10,
                "treat_n_detected": 2,
                "control_max": 0,
                "cohort": "silent",
                "nearest_distance_bp": 5000,
                "nearest_gene_name": "Far",
            },
            {
                "chrom": "chr1",
                "start": 500,
                "end": 560,
                "strand": "+",
                "status": "unassembled",
                "overlaps_gene": False,
                "treat_sum": 10,
                "treat_n_detected": 2,
                "control_max": 0,
                "cohort": "silent",
                "nearest_distance_bp": 5000,
                "nearest_gene_name": "Far",
            },
        ]
    ).to_csv(leak, sep="\t", index=False)
    samples = json.dumps(
        {
            "samples": [
                {
                    "sample_id": "t1",
                    "bam": str(FIXTURES / "ctrl_1.bam"),
                    "strandedness": "unstranded",
                    "dup_flag_seen": False,
                }
            ]
        }
    )
    dest = tmp_path / "residual.tsv"
    res = write_residuals(leak, dest, samples_json=samples, min_mapq=0, skip_duplicate="never")
    assert len(res) == 2


def test_control_ratio_allows_single_stray_control_read(tmp_path: Path) -> None:
    """Issue 5: A locus with cohort=silent (passed ratio/CPM) is not moved to shared."""
    residual = tmp_path / "residual.tsv"
    residual.write_text(
        "residual_id\tcontrol_max\tcontrol_n_detected\tcohort\n"
        "RSDL.1\t1\t1\tsilent\n"
        "RSDL.2\t20\t2\tshared\n",
        encoding="utf-8",
    )
    unnamed = tmp_path / "unnamed.tsv"
    unnamed.write_text(
        "locus_id\tlocus_coord\tn_exons\nRSDL.1\tchr1:1-10:+\t2\nRSDL.2\tchr1:20-40:+\t2\n",
        encoding="utf-8",
    )
    dest = tmp_path / "shared.tsv"
    out = write_shared(residual=residual, structure_tables=[unnamed], dest=dest)
    assert list(out["locus_id"]) == ["RSDL.2"]


def test_te_regex_word_boundaries_and_pfam_acc() -> None:
    """Issue 7: No false positives on Nerve/Conserved/Ultra; Pfam acc catches TEs."""
    assert not _te_hit("NGF", "Nerve growth factor")
    assert not _te_hit("DUF123", "Conserved domain of unknown function")
    assert not _te_hit("Ultra_1", "Ultra-high sulfur protein")
    assert _te_hit("Gag_p30", "Gag P30")
    assert _te_hit("rve", "Integrase core domain")
    assert _te_hit("UnknownName", "Unknown desc", acc="PF00665.29")
    adj, fl = stage2_adjust(
        {"n_exons": 2},
        pfam_name="NGF",
        pfam_desc="Nerve growth factor",
        phylop_mean=1.0,
        pfam_acc="PF00243",
    )
    assert adj == 0.0
    assert "te" not in fl


def test_fickett_used_in_stage1_ranking() -> None:
    """Issue 6: Fickett score contributes to stage1 ranking."""
    base = {
        "chrom": "chr1",
        "start": 1000,
        "end": 2000,
        "n_exons": 2,
        "length_nt": 500,
        "junction_support": "10",
        "longest_orf_aa": 100,
        "orf_complete": True,
        "coding_score": 0.2,
        "coding_label": "coding",
        "nearest_distance_bp": 10000,
        "treat_n_detected": 3,
    }
    hi = {**base, "locus_id": "HI", "fickett_score": 1.1}
    lo = {**base, "locus_id": "LO", "fickett_score": 0.5}
    ranked = rank_loci(pd.DataFrame([lo, hi]))
    assert list(ranked["locus_id"]) == ["HI", "LO"]


def test_network_error_recorded_and_detected_for_retry(tmp_path: Path) -> None:
    """Issue 8: function_error is written to gene_rank.tsv and detected by _table_error_count."""
    src = tmp_path / "u.tsv"
    pd.DataFrame(
        [
            {
                "locus_id": "L1",
                "locus_coord": "chr1:1-400:+",
                "chrom": "chr1",
                "start": 1,
                "end": 400,
                "n_exons": 2,
                "length_nt": 400,
                "exon_structure": "1-200,300-400",
                "nearest_gene_name": "X",
                "nearest_distance_bp": 20000,
                "treat_median_tpm": 5,
                "control_max_tpm": 0,
                "treat_n_detected": 3,
                "junction_support": "10",
                "longest_orf_aa": 90,
                "orf_complete": True,
                "coding_score": 0.5,
                "coding_label": "coding",
            }
        ]
    ).to_csv(src, sep="\t", index=False)

    def fail_fetch(*_a, **_k):
        raise OSError("network unreachable")

    def fail_scan(*_a, **_k):
        raise OSError("network unreachable")

    peps = tmp_path / "pep.fa"
    peps.write_text(">L1|t|90\nM" + "A" * 89 + "\n", encoding="utf-8")
    dest = tmp_path / "gene_rank.tsv"
    out = write_gene_rank(
        [src],
        dest,
        peptides_fa=peps,
        assembly="GRCm39",
        scan=fail_scan,
        fetch=fail_fetch,
    )
    assert "function_error" in out.columns
    assert _table_error_count(dest, "function_error") == 1


def test_assembly_inferred_and_validated_from_fai(tmp_path: Path) -> None:
    """Issue 9: GRCh37 / GRCm38 inferred from .fai chr1 length; mismatch rejected."""
    fa37 = tmp_path / "hg19.fa"
    fa37.write_text(">chr1\nACGT\n", encoding="utf-8")
    Path(str(fa37) + ".fai").write_text("chr1\t249250621\t6\t4\t5\n", encoding="utf-8")
    assert infer_assembly_from_fai(fa37) == "GRCh37"
    assert ucsc_genome("GRCh37") == "hg19"
    assert ucsc_genome("GRCm38") == "mm10"

    gtf = tmp_path / "h.gtf"
    gtf.write_text(
        'chr1\tHAVANA\tgene\t1\t10\t.\t+\t.\tgene_id "ENSG00000139618";\n',
        encoding="utf-8",
    )
    sheet = tmp_path / "s.tsv"
    sheet.write_text("sample_id\tbam\tgroup\tstrandedness\n", encoding="utf-8")
    cfg_p = tmp_path / "c.yaml"
    cfg_p.write_text(
        f"genome:\n  fasta: {fa37}\n  annotation: {gtf}\nsamples: s.tsv\n",
        encoding="utf-8",
    )
    cfg = load_config(cfg_p)
    assert cfg.species == "human"
    assert cfg.genome.assembly == "GRCh37"

    # Explicit wrong assembly raises error
    cfg_bad = tmp_path / "bad.yaml"
    cfg_bad.write_text(
        f"genome:\n  fasta: {fa37}\n  annotation: {gtf}\n  assembly: GRCh38\nsamples: s.tsv\n",
        encoding="utf-8",
    )
    with pytest.raises(TxNovaError, match="GRCh37"):
        load_config(cfg_bad)


def test_privacy_defaults_disable_network_uploads(tmp_path: Path) -> None:
    """Issue 12: fold and orphan default to False in config and txnova init template."""
    from txnova.init_files import write_init_files

    cfg = TxNovaConfig.model_validate(
        {
            "genome": {"fasta": "/a.fa", "annotation": "/a.gtf"},
            "samples": "/s.tsv",
        }
    )
    assert cfg.coding.fold is False
    assert cfg.coding.orphan is False

    init_cfg = tmp_path / "config.yaml"
    init_samples = tmp_path / "samples.tsv"
    write_init_files(init_cfg, init_samples)
    loaded = load_config(init_cfg)
    assert loaded.coding.fold is False
    assert loaded.coding.orphan is False
    assert loaded.filters.residual_max_exon_nt == 2000
    assert loaded.filters.leak_max_control_ratio == 0.05


def test_bridge_catches_splice_past_intervening_gene(tmp_path: Path) -> None:
    """Bridge check inspects all same-strand annotated exons, not just the nearest gene."""
    # RSDL.1 at 350..450; intervening gene G_MID at 460..480; true target G_FAR at 500..700.
    # junc_bridge.bam splices 451..499 (450 -> 500), skipping G_MID.
    ref = tmp_path / "ref.gtf"
    ref.write_text(
        'chr1\tX\ttranscript\t460\t480\t.\t+\t.\tgene_id "G_MID"; transcript_id "T_MID";\n'
        'chr1\tX\texon\t460\t480\t.\t+\t.\tgene_id "G_MID"; transcript_id "T_MID";\n'
        'chr1\tX\ttranscript\t500\t700\t.\t+\t.\tgene_id "G_FAR"; transcript_id "T_FAR";\n'
        'chr1\tX\texon\t500\t700\t.\t+\t.\tgene_id "G_FAR"; transcript_id "T_FAR";\n',
        encoding="utf-8",
    )
    univ = tmp_path / "univ.gtf"
    univ.write_text(
        ref.read_text()
        + 'chr1\tX\ttranscript\t350\t450\t.\t+\t.\tgene_id "RSDL.1"; transcript_id "RSDL.1.1";\n'
        'chr1\tX\texon\t350\t400\t.\t+\t.\tgene_id "RSDL.1"; transcript_id "RSDL.1.1";\n'
        'chr1\tX\texon\t420\t450\t.\t+\t.\tgene_id "RSDL.1"; transcript_id "RSDL.1.1";\n',
        encoding="utf-8",
    )
    reps = tmp_path / "reps.tsv"
    reps.write_text("locus_id\ttranscript_id\nRSDL.1\tRSDL.1.1\n", encoding="utf-8")
    samples = json.dumps(
        {
            "samples": [
                {
                    "sample_id": "t1",
                    "bam": str(FIXTURES / "junc_bridge.bam"),
                    "dup_flag_seen": False,
                }
            ]
        }
    )
    out = tmp_path / "struct.tsv"
    _core.structure_scan(
        str(univ),
        str(ref),
        "",
        str(reps),
        str(FIXTURES / "genome.fa"),
        samples,
        str(out),
        json.dumps({"strandedness": "unstranded", "min_mapq": 0, "skip_duplicate": "never"}),
    )
    df = pd.read_csv(out, sep="\t")
    assert df.iloc[0]["nearest_gene_id"] == "G_MID"
    assert int(df.iloc[0]["bridge_read_count"]) >= 1


def test_minor_shared_junction_does_not_veto_main_silent_locus() -> None:
    """Support-weighted representative chain prevents a weak junction from vetoing strong ones."""
    from txnova.residual import cluster_leak

    leak = pd.DataFrame(
        [
            {
                "chrom": "chr1",
                "start": 1000,
                "end": 1200,
                "strand": "+",
                "status": "unassembled",
                "overlaps_gene": False,
                "support_sum": 285,
                "treat_sum": 285,
                "treat_n_detected": 3,
                "control_max": 0,
                "control_n_detected": 0,
                "cohort": "silent",
                "nearest_distance_bp": 10000,
                "nearest_gene_name": "Far",
            },
            {
                "chrom": "chr1",
                "start": 1350,
                "end": 1550,
                "strand": "+",
                "status": "unassembled",
                "overlaps_gene": False,
                "support_sum": 284,
                "treat_sum": 284,
                "treat_n_detected": 3,
                "control_max": 0,
                "control_n_detected": 0,
                "cohort": "silent",
                "nearest_distance_bp": 10000,
                "nearest_gene_name": "Far",
            },
            {
                "chrom": "chr1",
                "start": 1700,
                "end": 1850,
                "strand": "+",
                "status": "unassembled",
                "overlaps_gene": False,
                "support_sum": 4,
                "treat_sum": 3,
                "treat_n_detected": 2,
                "control_max": 1,
                "control_n_detected": 1,
                "cohort": "shared",
                "nearest_distance_bp": 10000,
                "nearest_gene_name": "Far",
            },
        ]
    )
    out, _ = cluster_leak(leak)
    assert len(out) == 1
    assert out.iloc[0]["cohort"] == "silent"


def test_quantify_rejects_intronic_read_touching_exon_edge(tmp_path: Path) -> None:
    """Unspliced read mostly outside an exon (>5 bp overhang) must not be counted."""
    # quant_exon_hit.bam has a 50 bp read at 110..159. Exon only covers 100..115 (44 bp overhang).
    mer = tmp_path / "m.gtf"
    mer.write_text(
        'chr1\tX\ttranscript\t100\t400\t.\t+\t.\tgene_id "G1"; transcript_id "T1";\n'
        'chr1\tX\texon\t100\t115\t.\t+\t.\tgene_id "G1"; transcript_id "T1";\n'
        'chr1\tX\texon\t350\t400\t.\t+\t.\tgene_id "G1"; transcript_id "T1";\n',
        encoding="utf-8",
    )
    samples = json.dumps(
        {
            "samples": [
                {
                    "sample_id": "s1",
                    "bam": str(FIXTURES / "quant_exon_hit.bam"),
                    "dup_flag_seen": False,
                }
            ]
        }
    )
    out = tmp_path / "q"
    _core.quantify_gtf(str(mer), samples, str(out), '{"strandedness":"unstranded","min_mapq":0}')
    loc = pd.read_csv(out / "locus_counts.tsv", sep="\t")
    assert float(loc.iloc[0]["s1"]) == 0.0


def test_cellular_pfam_not_penalized_and_ucsc_tracks_and_retry(tmp_path: Path) -> None:
    """PF00098/PF00692 are not TE; mm10/hg19 tracks use *All; permanent errors don't retry."""
    from txnova.orphan import TRACKS, is_transient_error

    assert not _te_hit("zf-CCHC", "Zinc knuckle", acc="PF00098")
    assert not _te_hit("dUTPase", "dUTPase", acc="PF00692")
    assert TRACKS["mm10"]["phylop"] == "phyloP60wayAll"
    assert TRACKS["hg19"]["phylop"] == "phyloP100wayAll"

    assert not is_transient_error("")
    assert not is_transient_error("phyloP chrUn:1-10: UCSC phyloP35way empty for chrUn:0-10")
    assert not is_transient_error("no AlphaFold DB model for P12345")
    assert is_transient_error("phyloP chr1:1-10: <urlopen error timed out>")

    # Row-level retry in write_gene_rank: L_OK succeeds on run 1, L_FAIL fails transiently;
    # on run 2 only L_FAIL is re-queried.
    src = tmp_path / "u.tsv"
    pd.DataFrame(
        [
            {
                "locus_id": "L_OK",
                "locus_coord": "chr1:1-400:+",
                "chrom": "chr1",
                "start": 1,
                "end": 400,
                "n_exons": 2,
                "length_nt": 400,
                "exon_structure": "1-200,300-400",
                "nearest_gene_name": "X",
                "nearest_distance_bp": 20000,
                "treat_median_tpm": 5,
                "control_max_tpm": 0,
                "treat_n_detected": 3,
                "junction_support": "10",
                "longest_orf_aa": 90,
                "orf_complete": True,
                "coding_score": 0.5,
                "coding_label": "coding",
            },
            {
                "locus_id": "L_FAIL",
                "locus_coord": "chr2:1-400:+",
                "chrom": "chr2",
                "start": 1,
                "end": 400,
                "n_exons": 2,
                "length_nt": 400,
                "exon_structure": "1-200,300-400",
                "nearest_gene_name": "Y",
                "nearest_distance_bp": 20000,
                "treat_median_tpm": 5,
                "control_max_tpm": 0,
                "treat_n_detected": 3,
                "junction_support": "10",
                "longest_orf_aa": 90,
                "orf_complete": True,
                "coding_score": 0.5,
                "coding_label": "coding",
            },
        ]
    ).to_csv(src, sep="\t", index=False)
    peps = tmp_path / "pep.fa"
    peps.write_text(">L_OK|t|90\nM" + "A" * 89 + "\n>L_FAIL|t|90\nM" + "G" * 89 + "\n")
    dest = tmp_path / "gene_rank.tsv"

    called: list[str] = []
    fail_second = [True]

    def scan_fn(_seq: str, name: str = "q") -> list[dict]:
        called.append(name)
        if name == "L_FAIL" and fail_second[0]:
            raise TimeoutError("timed out")
        return []

    def fetch_fn(*_a, **_k) -> list[dict]:
        return [{"start": 0, "end": 1, "value": 0.2}]

    write_gene_rank([src], dest, peptides_fa=peps, assembly="GRCm39", scan=scan_fn, fetch=fetch_fn)
    assert set(called) == {"L_OK", "L_FAIL"}
    assert _table_error_count(dest, "function_error") == 1

    called.clear()
    fail_second[0] = False
    write_gene_rank([src], dest, peptides_fa=peps, assembly="GRCm39", scan=scan_fn, fetch=fetch_fn)
    assert called == ["L_FAIL"]
    assert _table_error_count(dest, "function_error") == 0


def test_content_cache_survives_locus_id_renumbering_and_clears_on_force(
    tmp_path: Path, monkeypatch
) -> None:
    """Renumbering RSDL.1/RSDL.2 across runs in the same output_dir must never mismatch
    conservation, Pfam, or PDB results; clear_stamps (--force) wipes .net_cache.
    """
    from txnova import fold as fold_mod
    from txnova.orphan import annotate_orphans
    from txnova.stamps import clear_stamps

    cache_dir = tmp_path / ".net_cache"
    pep_a = "M" + "A" * 89
    pep_b = "M" + "G" * 89

    def _row(lid: str, start: int, end: int, exons: str) -> dict:
        return {
            "locus_id": lid,
            "locus_coord": f"chr1:{start}-{end}:+",
            "chrom": "chr1",
            "start": start,
            "end": end,
            "strand": "+",
            "n_exons": 2,
            "length_nt": 300,
            "exon_structure": exons,
            "named_overlap": "none",
            "nearest_gene_name": "X",
            "nearest_distance_bp": 20000,
            "treat_median_tpm": 5,
            "control_max_tpm": 0,
            "treat_n_detected": 3,
            "junction_support": "10",
            "longest_orf_aa": 90,
            "orf_complete": True,
            "coding_score": 0.5,
            "coding_label": "coding",
        }

    def fetch_by_coord(_genome, _track, _chrom, start_0, end_0):
        # Distinct phyloP per genomic coordinate: 100000 -> 1.0, 260000 -> 2.6
        val = 1.0 if start_0 < 150000 else 2.6
        return [{"start": start_0, "end": end_0, "value": val}]

    def scan_by_seq(seq: str, name: str = "q"):
        if seq == pep_a:
            return [{"name": "DomA", "acc": "PF11111", "evalue": 1e-10, "score": 50, "desc": "A"}]
        return [{"name": "DomB", "acc": "PF22222", "evalue": 1e-10, "score": 50, "desc": "B"}]

    def fake_esmfold(seq: str, dest: Path) -> str:
        tag = "PDB_A" if seq == pep_a else "PDB_B"
        txt = f"REMARK {tag}\nATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00 85.00\n"
        dest.write_text(txt, encoding="utf-8")
        return txt

    monkeypatch.setattr(fold_mod, "predict_esmfold", fake_esmfold)

    # Run 1: RSDL.1 is at 100000 (pep_a), RSDL.2 is at 260000 (pep_b)
    cand = tmp_path / "candidates.tsv"
    peps = tmp_path / "peptides.fa"
    pd.DataFrame(
        [
            _row("RSDL.1", 100000, 100400, "100000-100150,100251-100400"),
            _row("RSDL.2", 260000, 260400, "260000-260150,260251-260400"),
        ]
    ).to_csv(cand, sep="\t", index=False)
    peps.write_text(f">RSDL.1|t|90\n{pep_a}\n>RSDL.2|t|90\n{pep_b}\n", encoding="utf-8")

    rank1 = write_gene_rank(
        [cand],
        tmp_path / "gene_rank.tsv",
        peptides_fa=peps,
        assembly="GRCm39",
        scan=scan_by_seq,
        fetch=fetch_by_coord,
        cache_dir=cache_dir,
    )
    orph1 = annotate_orphans(
        [cand],
        peps,
        tmp_path / "orphan.tsv",
        assembly="GRCm39",
        fetch=fetch_by_coord,
        scan=scan_by_seq,
        cache_dir=cache_dir,
    )
    fold_mod.fold_peptides(
        peps, [cand], tmp_path / "fold", species="mouse", min_aa=50, cache_dir=cache_dir
    )
    assert rank1.set_index("locus_id").loc["RSDL.1", "pfam_name"] == "DomA"
    assert orph1.set_index("locus_id").loc["RSDL.1", "phylop_mean"] == pytest.approx(1.0)
    assert "PDB_A" in (tmp_path / "fold" / "RSDL.1.pdb").read_text(encoding="utf-8")

    # Run 2 (same output_dir, annotation updated -> IDs swapped!):
    # Now RSDL.1 is at 260000 (pep_b) and RSDL.2 is at 100000 (pep_a).
    # Even if fetch/scan/esmfold would fail if called, cache hits must match by content!
    pd.DataFrame(
        [
            _row("RSDL.1", 260000, 260400, "260000-260150,260251-260400"),
            _row("RSDL.2", 100000, 100400, "100000-100150,100251-100400"),
        ]
    ).to_csv(cand, sep="\t", index=False)
    peps.write_text(f">RSDL.1|t|90\n{pep_b}\n>RSDL.2|t|90\n{pep_a}\n", encoding="utf-8")

    def must_not_call(*_a, **_k):
        raise AssertionError("should have hit content cache")

    monkeypatch.setattr(fold_mod, "predict_esmfold", must_not_call)
    rank2 = write_gene_rank(
        [cand],
        tmp_path / "gene_rank.tsv",
        peptides_fa=peps,
        assembly="GRCm39",
        scan=must_not_call,
        fetch=must_not_call,
        cache_dir=cache_dir,
    )
    orph2 = annotate_orphans(
        [cand],
        peps,
        tmp_path / "orphan.tsv",
        assembly="GRCm39",
        fetch=must_not_call,
        scan=must_not_call,
        cache_dir=cache_dir,
    )
    fold_mod.fold_peptides(
        peps, [cand], tmp_path / "fold", species="mouse", min_aa=50, cache_dir=cache_dir
    )
    r2 = rank2.set_index("locus_id")
    o2 = orph2.set_index("locus_id")
    assert r2.loc["RSDL.1", "pfam_name"] == "DomB"
    assert r2.loc["RSDL.2", "pfam_name"] == "DomA"
    assert o2.loc["RSDL.1", "phylop_mean"] == pytest.approx(2.6)
    assert o2.loc["RSDL.2", "phylop_mean"] == pytest.approx(1.0)
    assert "PDB_B" in (tmp_path / "fold" / "RSDL.1.pdb").read_text(encoding="utf-8")
    assert "PDB_A" in (tmp_path / "fold" / "RSDL.2.pdb").read_text(encoding="utf-8")

    # --force calls clear_stamps, which must remove .net_cache
    assert cache_dir.is_dir()
    clear_stamps(tmp_path)
    assert not cache_dir.exists()


def test_leak_shared_min_weight_configurable() -> None:
    """filters.leak_shared_min_weight controls the shared classification cutoff."""
    from txnova.residual import cluster_leak

    leak = pd.DataFrame(
        [
            {
                "chrom": "chr1",
                "start": 1000,
                "end": 1200,
                "strand": "+",
                "status": "unassembled",
                "overlaps_gene": False,
                "support_sum": 80,
                "treat_sum": 80,
                "treat_n_detected": 3,
                "control_max": 0,
                "control_n_detected": 0,
                "cohort": "silent",
                "nearest_distance_bp": 10000,
                "nearest_gene_name": "Far",
            },
            {
                "chrom": "chr1",
                "start": 1350,
                "end": 1550,
                "strand": "+",
                "status": "unassembled",
                "overlaps_gene": False,
                "support_sum": 20,
                "treat_sum": 15,
                "treat_n_detected": 2,
                "control_max": 5,
                "control_n_detected": 2,
                "cohort": "shared",
                "nearest_distance_bp": 10000,
                "nearest_gene_name": "Far",
            },
        ]
    )
    # 20% shared weight: silent at 0.25, shared at 0.15
    out_default, _ = cluster_leak(leak, shared_min_weight=0.25)
    assert out_default.iloc[0]["cohort"] == "silent"
    out_strict, _ = cluster_leak(leak, shared_min_weight=0.15)
    assert out_strict.iloc[0]["cohort"] == "shared"


def test_uniprot_transient_failure_not_cached_and_no_esmfold_fallback(
    tmp_path: Path, monkeypatch
) -> None:
    """UniProt network outage must record error, skip cache, not fall back to ESMFold,
    and recover to AlphaFold / UniProt description on rerun.
    """
    from txnova import fold as fold_mod
    from txnova import function as fn_mod

    cache_dir = tmp_path / ".net_cache"
    fold_dir = tmp_path / "fold"
    peps = tmp_path / "peptides.fa"
    peps.write_text(">L1|t|60\nM" + "A" * 59 + "\n", encoding="utf-8")
    table = tmp_path / "loci.tsv"
    table.write_text(
        "locus_id\tnamed_overlap\tnamed_gene_name\nL1\tprotein_coding\tActb\n",
        encoding="utf-8",
    )

    offline = [True]
    esmfold_called = [False]

    def fake_get(url: str, timeout: int = 60) -> bytes:
        if offline[0]:
            raise OSError("network unreachable")
        return json.dumps({"results": [{"primaryAccession": "P60710"}]}).encode()

    def fake_af(uniprot: str, dest: Path) -> str:
        txt = f"REMARK AF_{uniprot}\nATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00 92.00\n"
        dest.write_text(txt, encoding="utf-8")
        return txt

    def fake_esm(seq: str, dest: Path) -> str:
        esmfold_called[0] = True
        raise AssertionError("named protein must not fall back to ESMFold on UniProt outage")

    monkeypatch.setattr(fold_mod, "_http_get", fake_get)
    monkeypatch.setattr(fold_mod, "fetch_alphafold", fake_af)
    monkeypatch.setattr(fold_mod, "predict_esmfold", fake_esm)

    # Run 1 (offline): error recorded, no ESMFold call, not cached
    rows1 = fold_mod.fold_peptides(
        peps, [table], fold_dir, species="mouse", min_aa=50, cache_dir=cache_dir
    )
    assert not esmfold_called[0]
    assert rows1[0]["error"]
    assert _table_error_count(fold_dir / "structures.tsv", "error") == 1

    # Run 2 (back online): retries and gets AlphaFold
    offline[0] = False
    rows2 = fold_mod.fold_peptides(
        peps, [table], fold_dir, species="mouse", min_aa=50, cache_dir=cache_dir
    )
    assert rows2[0]["source"] == "alphafold"
    assert rows2[0]["uniprot"] == "P60710"
    assert rows2[0]["error"] == ""
    assert _table_error_count(fold_dir / "structures.tsv", "error") == 0

    # Now test uniprot_function transient outage -> recovery
    fn_offline = [True]

    def fake_http_json(url: str, timeout: int = 60) -> dict:
        if fn_offline[0]:
            raise OSError("network unreachable")
        return {
            "comments": [{"commentType": "FUNCTION", "texts": [{"value": "Actin cytoskeleton"}]}]
        }

    monkeypatch.setattr(fn_mod, "_http_json", fake_http_json)
    monkeypatch.setattr(fn_mod, "foldseek_search", lambda _p: [])

    out1 = fn_mod.annotate_structures(fold_dir, cache_dir=cache_dir)
    assert out1.iloc[0]["curated_function"] == ""
    assert out1.iloc[0]["error"]
    assert _table_error_count(fold_dir / "function.tsv", "error") == 1

    fn_offline[0] = False
    out2 = fn_mod.annotate_structures(fold_dir, cache_dir=cache_dir)
    assert out2.iloc[0]["curated_function"] == "Actin cytoskeleton"
    assert out2.iloc[0]["error"] == ""
    assert _table_error_count(fold_dir / "function.tsv", "error") == 0
