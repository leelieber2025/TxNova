from __future__ import annotations

import os
from pathlib import Path

import pandas as pd
import pytest
from txnova import _core
from txnova.config import load_config
from txnova.errors import TxNovaError
from txnova.fold import (
    ESMFOLD_MAX_AA,
    HUMAN_TAXON,
    fold_peptides,
    render_structure_embed,
    taxon_for_species,
)
from txnova.function import _parse_hits, annotate_structures
from txnova.gates import apply_gates
from txnova.gene_score import junction_min, stage1_score
from txnova.leak import write_shared
from txnova.naming import load_gene_bodies
from txnova.orphan import _ucsc_chrom, annotate_orphans, score_conservation, summarize_wig
from txnova.residual import _clip_record_terminals, cluster_leak
from txnova.rmsk import load_rmsk, rmsk_frac
from txnova.samples import SampleRow, load_samples
from txnova.staging import STAGING_PREFIX, remove_orphan_staging
from txnova.stamps import stamp_matches, stamp_outputs


def test_fold_embed_escapes_script_breakout_and_css() -> None:
    html = render_structure_embed(
        title="L1",
        pdb_text="ATOM </script><script>alert(1)</script>",
        source="esmfold",
        mean_plddt=80.0,
        width='100%";background:url(x)',
        height="400px",
    )
    assert "</script><script>alert(1)" not in html
    assert "\\u003c/script\\u003e" in html
    assert "&quot;" in html


def test_fold_zero_structures_and_function_empty_ok(tmp_path: Path) -> None:
    peps = tmp_path / "peptides.fa"
    peps.write_text(">L1|T1|10\nMAAAAAAAAA\n", encoding="utf-8")
    cand = tmp_path / "cand.tsv"
    pd.DataFrame([{"locus_id": "L1", "named_overlap": "none", "named_gene_name": ""}]).to_csv(
        cand, sep="\t", index=False
    )
    fold_dir = tmp_path / "fold"
    rows = fold_peptides(peps, [cand], fold_dir, species="mouse", min_aa=50)
    assert rows == []
    df = annotate_structures(fold_dir)
    assert df.empty
    assert (fold_dir / "function.tsv").is_file()


def test_fold_esmf_fallback_respects_max_aa_and_blocks_traversal(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    peps = tmp_path / "peptides.fa"
    long_seq = "M" + "A" * ESMFOLD_MAX_AA
    peps.write_text(f">L1|T1|{len(long_seq)}\n{long_seq}\n", encoding="utf-8")
    cand = tmp_path / "cand.tsv"
    pd.DataFrame(
        [{"locus_id": "L1", "named_overlap": "protein_coding", "named_gene_name": "NoSuchGene"}]
    ).to_csv(cand, sep="\t", index=False)
    monkeypatch.setattr("txnova.fold.resolve_uniprot", lambda _g, _t: None)
    rows = fold_peptides(peps, [cand], tmp_path / "fold", species="mouse", min_aa=50)
    assert len(rows) == 1
    assert rows[0]["source"] == "skipped"
    assert taxon_for_species("hsa") == HUMAN_TAXON

    peps_bad = tmp_path / "bad.fa"
    peps_bad.write_text(">../evil|T1|60\n" + "M" + "A" * 59 + "\n", encoding="utf-8")
    cand_bad = tmp_path / "cand_bad.tsv"
    pd.DataFrame([{"locus_id": "../evil", "named_overlap": "none", "named_gene_name": ""}]).to_csv(
        cand_bad, sep="\t", index=False
    )
    with pytest.raises(TxNovaError, match="unsafe locus_id"):
        fold_peptides(peps_bad, [cand_bad], tmp_path / "fold2", species="mouse", min_aa=50)


def test_foldseek_parse_hits_handles_null_and_zero_plddt(tmp_path: Path) -> None:
    payload = {
        "results": [
            {"db": "pdb100", "alignments": [None]},
            {
                "db": "afdb50",
                "alignments": [
                    [{"target": "AF-P12345 kinase", "eval": 1e-10, "prob": 0.99, "seqId": 40.0}]
                ],
            },
        ]
    }
    hits = _parse_hits(payload)
    assert len(hits) == 1
    assert hits[0]["target"] == "AF-P12345"

    fold_dir = tmp_path / "fold"
    fold_dir.mkdir()
    pd.DataFrame(
        [
            {
                "locus_id": "L1",
                "source": "esmfold",
                "gene": float("nan"),
                "uniprot": float("nan"),
                "n_aa": 60,
                "mean_plddt": 0.0,
                "pdb": float("nan"),
                "html": "",
                "error": "",
            }
        ]
    ).to_csv(fold_dir / "structures.tsv", sep="\t", index=False)
    out = annotate_structures(fold_dir)
    assert out.iloc[0]["gene"] == ""
    assert float(out.iloc[0]["mean_plddt"]) == 0.0


def test_rmsk_merges_overlapping_intervals_and_skips_track_headers(tmp_path: Path) -> None:
    bed = tmp_path / "rmsk.bed"
    bed.write_text(
        "track name=rmsk\nbrowser position chr1:1-1000\nChr1\t1000\t1060\tAlu\tSINE\nCHR1\t1000\t1060\tL1\tLINE\n",
        encoding="utf-8",
    )
    idx = load_rmsk(bed)
    # 60 bp repeat on a 1000 bp exon => 0.06 (not 0.12)
    assert abs(rmsk_frac("chr1", "1001-2000", 1000, idx) - 0.06) < 1e-9


def test_gates_float_coerced_junction_support_and_dot_strand(tmp_path: Path) -> None:
    from txnova.config import TxNovaConfig

    cfg = TxNovaConfig.model_validate(
        {
            "species": "mouse",
            "genome": {"fasta": "/a.fa", "annotation": "/a.gtf"},
            "samples": "/s.tsv",
            "filters": {
                "require_canonical_splice": False,
                "require_coverage_discontinuity": False,
                "treat_min_detected_replicates": 1,
                "treat_median_tpm": 0.0,
                "control_max_tpm": 100.0,
                "transcript_min_nt": 1,
                "min_exons": 1,
            },
        }
    )
    rows = [
        SampleRow(
            sample_id="t1", bam=Path("/t1.bam"), group="treat", strandedness="rf", replicate=1
        )
    ]
    cls = tmp_path / "class.tsv"
    reps = tmp_path / "reps.tsv"
    struct = tmp_path / "struct.tsv"
    tpm = tmp_path / "tpm.tsv"
    cnt = tmp_path / "cnt.tsv"
    pd.DataFrame(
        [
            {
                "transcript_id": "T1",
                "locus_id": "L1",
                "chrom": "chr1",
                "start": 100,
                "end": 400,
                "strand": "+",
                "n_exons": 2,
                "length_nt": 200,
                "exon_structure": "100-199,301-400",
                "class": "u",
            },
            {
                "transcript_id": "T2",
                "locus_id": "L2",
                "chrom": "chr1",
                "start": 1000,
                "end": 1200,
                "strand": ".",
                "n_exons": 1,
                "length_nt": 201,
                "exon_structure": "1000-1200",
                "class": "u",
            },
        ]
    ).to_csv(cls, sep="\t", index=False)
    pd.DataFrame(
        [
            {"locus_id": "L1", "transcript_id": "T1"},
            {"locus_id": "L2", "transcript_id": "T2"},
        ]
    ).to_csv(reps, sep="\t", index=False)
    # L1 has 1 intron ("5") and L2 has 0 introns ("") -> pandas without dtype=str makes 5.0!
    # L2 has strand "." in an rf run -> nearest_distance_bp is empty, nearest_any_distance_bp is 5000.
    pd.DataFrame(
        [
            {
                "locus_id": "L1",
                "transcript_id": "T1",
                "chrom": "chr1",
                "start": 100,
                "end": 400,
                "strand": "+",
                "n_exons": 2,
                "length_nt": 200,
                "sample_id": "t1",
                "n_introns": 1,
                "donors": "GT",
                "acceptors": "AG",
                "canonical_splice_fraction": 1.0,
                "has_nearest": "true",
                "nearest_gene_id": "G1",
                "nearest_gene_name": "G1",
                "nearest_distance_bp": 5000,
                "nearest_strand": "+",
                "nearest_any_gene_id": "G1",
                "nearest_any_gene_name": "G1",
                "nearest_any_distance_bp": 5000,
                "nearest_any_strand": "+",
                "locus_mean_depth": 10.0,
                "valley_mean": 0.0,
                "valley_possible": "true",
                "gap_mean_depth": 0.0,
                "n_dup_flag_seen": 0,
                "junction_support": "5",
                "bridge_read_count": 0,
                "structure_error": "",
            },
            {
                "locus_id": "L2",
                "transcript_id": "T2",
                "chrom": "chr1",
                "start": 1000,
                "end": 1200,
                "strand": ".",
                "n_exons": 1,
                "length_nt": 201,
                "sample_id": "t1",
                "n_introns": 0,
                "donors": "",
                "acceptors": "",
                "canonical_splice_fraction": 0.0,
                "has_nearest": "true",
                "nearest_gene_id": "G1",
                "nearest_gene_name": "G1",
                "nearest_distance_bp": "",
                "nearest_strand": "+",
                "nearest_any_gene_id": "G1",
                "nearest_any_gene_name": "G1",
                "nearest_any_distance_bp": 5000,
                "nearest_any_strand": "+",
                "locus_mean_depth": 10.0,
                "valley_mean": 0.0,
                "valley_possible": "true",
                "gap_mean_depth": 0.0,
                "n_dup_flag_seen": 0,
                "junction_support": "",
                "bridge_read_count": 0,
                "structure_error": "",
            },
        ]
    ).to_csv(struct, sep="\t", index=False)
    pd.DataFrame([{"locus_id": "L1", "t1": 10.0}, {"locus_id": "L2", "t1": 10.0}]).to_csv(
        tpm, sep="\t", index=False
    )
    pd.DataFrame([{"locus_id": "L1", "t1": 10}, {"locus_id": "L2", "t1": 10}]).to_csv(
        cnt, sep="\t", index=False
    )
    out = apply_gates(
        cfg,
        rows,
        class_tsv=cls,
        reps_tsv=reps,
        structure_tsv=struct,
        locus_tpm=tpm,
        locus_counts=cnt,
        out_dir=tmp_path / "out",
    )
    assert set(out["locus_id"]) == {"L1", "L2"}
    assert junction_min("5.0") == 5
    _, flags = stage1_score({"chrom": "chr1", "n_exons": 2, "nearest_any_distance_bp": 0})
    assert "close_any" in flags


def test_config_auto_species_fails_closed_without_explicit_assembly(tmp_path: Path) -> None:
    gtf = tmp_path / "plain.gtf"
    gtf.write_text('chr1\tX\texon\t1\t10\t.\t+\t.\tgene_id "G1"; transcript_id "T1";\n')
    sheet = tmp_path / "s.tsv"
    sheet.write_text("sample_id\tbam\tgroup\tstrandedness\n")
    cfg_path = tmp_path / "c.yaml"
    cfg_path.write_text(
        f"species: auto\ngenome:\n  fasta: /a.fa\n  annotation: {gtf}\nsamples: s.tsv\n"
    )
    with pytest.raises(TxNovaError, match="could not be inferred"):
        load_config(cfg_path)

    bad_yaml = tmp_path / "bad.yaml"
    bad_yaml.write_text("genome: [unclosed\n")
    with pytest.raises(TxNovaError, match="invalid YAML"):
        load_config(bad_yaml)


def test_samples_validation_wraps_errors(tmp_path: Path) -> None:
    empty = tmp_path / "empty.tsv"
    empty.write_text("")
    with pytest.raises(TxNovaError):
        load_samples(empty)
    bad_rep = tmp_path / "bad_rep.tsv"
    bad_rep.write_text("sample_id\tbam\tgroup\tstrandedness\treplicate\ns1\ta.bam\ttreat\trf\t0\n")
    with pytest.raises(TxNovaError, match="replicate must be >= 1"):
        load_samples(bad_rep)


def test_naming_hybrid_gtf_and_par_genes(tmp_path: Path) -> None:
    gtf = tmp_path / "hybrid.gtf"
    gtf.write_text(
        'chr1\tX\tgene\t10\t100\t.\t+\t.\tgene_id "G1"; gene_name "A";\n'
        'chrX\tX\texon\t200\t300\t.\t+\t.\tgene_id "PAR1"; gene_name "P";\n'
        'chrY\tX\texon\t400\t500\t.\t+\t.\tgene_id "PAR1"; gene_name "P";\n'
    )
    bodies = load_gene_bodies(gtf)
    assert len(bodies["1"]) == 1
    assert len(bodies["X"]) == 1 and bodies["X"][0][:2] == (200, 300)
    assert len(bodies["Y"]) == 1 and bodies["Y"][0][:2] == (400, 500)


def test_orphan_wig_clipping_ucsc_chrom_and_empty_tsv(tmp_path: Path) -> None:
    assert _ucsc_chrom("1") == "chr1"
    assert _ucsc_chrom("MT") == "chrM"
    assert summarize_wig([{"start": 10, "end": 10, "value": 5.0}])["n"] == 0
    res = score_conservation(
        "1",
        [(101, 110)],
        genome="mm39",
        fetch=lambda *_a: [{"start": 50, "end": 150, "value": 2.0}],
    )
    assert res["phylop_n"] == 10
    assert res["phylop_mean"] == 2.0
    zero = tmp_path / "zero.tsv"
    zero.write_text("")
    out = annotate_orphans([zero], None, tmp_path / "orphan.tsv")
    assert out.empty


def test_residual_clip_syncs_introns_and_unstranded_close_filter() -> None:
    rec = {
        "chrom": "chr1",
        "strand": "+",
        "intron_structure": "100-200,300-400",
        "exon_structure": "70-99,201-299,401-430",
        "start": 70,
        "end": 430,
        "n_exons": 3,
        "length_nt": 159,
    }
    # Gene covers [1, 99], completely clipping left terminal exon.
    genes = {"1": [(1, 99, "+", "G1", "protein_coding", "G1")]}
    clipped = _clip_record_terminals(rec, genes)
    assert clipped is not None
    assert clipped["exon_structure"] == "201-299,401-430"
    assert clipped["intron_structure"] == "300-400"

    # Unstranded locus within 200 bp of a '+' gene should be filtered out.
    leak_df = pd.DataFrame(
        [
            {
                "chrom": "chr1",
                "start": 500,
                "end": 600,
                "strand": ".",
                "status": "unassembled",
                "overlaps_gene": "false",
                "treat_sum": 10,
                "treat_n_detected": 2,
                "support_sum": 10,
                "n_detected": 2,
                "control_max": 0,
                "control_n_detected": 0,
                "cohort": "cohort",
            }
        ]
    )
    genes_close = {"1": [(650, 800, "+", "Near", "protein_coding", "Near")]}
    out_df, _ = cluster_leak(leak_df, genes=genes_close)
    assert out_df.empty


def test_staging_remote_host_kept_and_corrupt_stamp_safe(tmp_path: Path) -> None:
    remote = tmp_path / f"{STAGING_PREFIX}other-hpc-node_999999999_abcd1234"
    remote.mkdir()
    remove_orphan_staging(tmp_path)
    assert remote.exists()

    bad_stamp = tmp_path / "bad.json"
    bad_stamp.write_bytes(b"\xff\xfe\x00\x01")
    assert stamp_matches(bad_stamp, {"a": 1}) is False
    assert stamp_outputs(bad_stamp) == {}


def test_write_shared_missing_control_max_and_idempotent(tmp_path: Path) -> None:
    res = tmp_path / "res.tsv"
    pd.DataFrame([{"residual_id": "R1"}]).to_csv(res, sep="\t", index=False)
    st = tmp_path / "st.tsv"
    pd.DataFrame([{"locus_id": "R1"}]).to_csv(st, sep="\t", index=False)
    dest = tmp_path / "shared.tsv"
    out = write_shared(residual=res, structure_tables=[st], dest=dest)
    assert out.empty
    mtime = dest.stat().st_mtime_ns
    write_shared(residual=res, structure_tables=[st], dest=dest)
    assert dest.stat().st_mtime_ns == mtime


def test_rust_bare_filename_and_zero_start_gtf(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.chdir(tmp_path)
    m = tmp_path / "m.gtf"
    r = tmp_path / "r.gtf"
    m.write_text('chr1\tX\texon\t100\t200\t.\t+\t.\tgene_id "G1"; transcript_id "T1";\n')
    r.write_text('chr1\tX\texon\t500\t600\t.\t+\t.\tgene_id "R1"; transcript_id "RT1";\n')
    res = _core.classify_gtfs(str(m), str(r), "bare_out.tsv", '{"strandedness":"unstranded"}')
    assert res["n_u"] == 1
    assert (tmp_path / "bare_out.tsv").is_file()

    bad = tmp_path / "zero.gtf"
    bad.write_text('chr1\tX\texon\t0\t10\t.\t+\t.\tgene_id "G1"; transcript_id "T1";\n')
    with pytest.raises(Exception, match="start must be >= 1"):
        _core.classify_gtfs(str(bad), str(r), "out2.tsv", '{"strandedness":"unstranded"}')
    assert os.path.exists("bare_out.tsv")
