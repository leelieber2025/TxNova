# Changelog

Format: [Keep a Changelog](https://keepachangelog.com/en/1.0.0/).

## [0.2.1] - 2026-12-21

- Bridge junction filtering now checks every splice with one side inside the locus span `[start, end]` and the other at any same-strand annotated exon boundary on the chromosome (not only the single nearest gene), so terminal extension drift, internal-exon bridges, and bridges across intervening genes are all caught.
- `gap_mean_depth` masks exon intervals of other novel/residual loci in the gap, preventing neighboring novel loci from causing false-negative rejections.
- Quantification counts compatible exonic fragments (requiring aligned blocks of both mates in paired-end mode to fall within exons up to a 5 bp overhang tolerance, plus matching introns for spliced reads) for both single- and multi-exon transcripts, making TPM comparable across exon structures while rejecting intronic/pre-mRNA reads. **Note:** `0.2.1` TPM values are not directly comparable with `0.2.0` (which previously underestimated 2-exon and few-exon loci by ~5–8×); recalibrate custom `control_max_tpm`, `treat_detect_tpm`, and `treat_median_tpm` thresholds if upgrading from `0.2.0`.
- Residual intron chaining lowers default `MAX_EXON_NT` from `20_000` to `2_000` (configurable via `filters.residual_max_exon_nt`) and requires continuous cohort read coverage across putative internal exons before merging.
- Control-silent junction classification is now configurable via `filters.leak_max_control_support`, `filters.leak_max_control_ratio` (default `0.05`), and `filters.leak_max_control_cpm`, and locus-level `cohort` is weighted by representative-chain junction support (configurable via `filters.leak_shared_min_weight`, default `0.25`) so weak minor junctions cannot veto strong treat-specific loci.
- Fixed the Fickett TESTCODE C-content probability row in `coding.rs` to match CPAT 3.0.5 and incorporated `fickett_score` into Stage 1 gene ranking.
- Tightened the transposon regex in `gene_score.py` with word boundaries and added a Pfam accession set (`_TE_PFAM_ACC`, excluding cellularly shared families such as `PF00098` and `PF00692`) to eliminate false penalties on non-TE domains.
- Network/annotation errors in `gene_rank`, `fold`, `function`, and `orphan` now distinguish transient failures from permanent data-absence errors, store completed results in a content-addressed `.net_cache` (keyed by assembly+chrom+exons or peptide/PDB SHA-256 rather than mutable `locus_id`s, and cleared by `--force`) so reruns only retry failed items without cross-run ID mismatch, surface warnings in `run.json`, and include `function_error` in `gene_rank.tsv`. Transient UniProt lookup failures are recorded as errors rather than cached as empty strings or falling back to ESMFold.
- Genome assembly is inferred and validated against `<fasta>.fai` `chr1` length (`GRCh38`, `GRCh37`, `GRCm39`, `GRCm38`), with verified UCSC conservation track names added for `hg19` (`phyloP100wayAll`) and `mm10` (`phyloP60wayAll`).
- Terminal exon extension accumulates pooled cohort depth in streaming fashion (`O(loci)` memory instead of `O(loci × samples)`).
- Available memory probing parses `/proc/self/cgroup` and walks every ancestor directory from the process cgroup up to root (cgroup v2/v1), subtracts reclaimable file cache (`inactive_file`/`cache`), and subtracts process RSS from Slurm memory limits.
- `coding.fold` and `coding.orphan` now default to `false` (including in `txnova init` templates) to avoid uploading unpublished peptide sequences and coordinates to external public web services by default.

## [0.2.0] - 2026-12-01

- RepeatMasker intervals on the same chromosome are merged before overlap, so stacked repeats are counted once. `track` and `browser` header lines are skipped.
- Clipping a residual terminal exon rewrites `intron_structure` with the exons. Consecutive introns must leave a non-empty internal exon.
- An unstranded leak locus uses the nearest gene on either strand for the close-gene filter.
- The same transcript or gene id on different chromosomes is kept as separate records. A GTF `start` of 0 is rejected.
- Spliced counts match the transcript's own introns. Class-code overlap ties break on transcript id.
- Coverage scans cap the intergenic gap window. `require_unique_nh` applies inside that scan.
- `species: auto` does not treat the default mouse assembly as evidence when the GTF file exists and is uninformative. Invalid config YAML raises `TxNovaError`. Config paths expand `~`. `hexamer_noncoding_max` must be at most `hexamer_coding_min`.
- Junction support is read as text, so a count of `5` is not parsed as `5.0`. A `.` strand in a stranded library uses the nearest gene on either strand for distance.
- ESMFold skips peptides longer than the public limit. Locus ids that are not safe filenames are rejected. Structure HTML escapes captions and CSS sizes. Fold and UniProt requests stay on HTTPS.
- Foldseek ignores null alignment blocks and keeps a mean pLDDT of 0. An empty structure table still writes `function.tsv`.
- phyloP and phastCons scores are clipped to the queried interval. Mitochondrial `MT` is sent to UCSC as `chrM`.
- Staging directories include the hostname, so another machine's directory is left in place. Stamps are replaced atomically. A corrupt stamp does not crash resume.
- Shared-locus output is left untouched when the table did not change, and is skipped when `control_max` is absent. Resume keeps the gate table from before shared loci are removed.
- A sample sheet that is empty, has a blank BAM path, or has `replicate` below 1 raises `TxNovaError`. DESeq reports that it needs at least two control and two treat samples.
- The in-repo Bioconda recipe records the published 0.1.13 sdist sha256.

## [0.1.13] - 2026-11-11

- Residual terminal extension honors `quantify.require_unique_nh`. Residual stamps also include `min_mapq`, `skip_duplicate`, and `require_unique_nh`.
- With a contrast, clustered `treat_n_detected` and `treat_sum` use the treat fields only. Catalog-only runs keep `cohort="cohort"` instead of rewriting it to `silent`.
- `species: auto` scans gene, transcript, and exon rows. If the GTF and the assembly name are both uninformative, configuration raises instead of defaulting to mouse.
- Structure-only runs no longer append `detect` to `gates_passed`.
- `chrom_key` treats a `chr` prefix as case-insensitive.
- Fold viewer HTML escapes the caption, title, source, and note.
- CI tests Python 3.10, 3.11, and 3.13. mypy runs as a non-blocking job.
- Installation docs list the clang, zlib, bzip2, and xz packages needed for a source build.
- The in-repo Bioconda recipe records the published 0.1.12 sdist sha256.
- The daily downloads badge skips a commit when the total is unchanged. Test CI ignores the `badges` branch.

## [0.1.12] - 2026-09-19

- Added the TxNova bioRxiv preprint citation to the README, documentation, and `CITATION.cff`.
- Updated the package and Rust extension version to 0.1.12.
- Clarified internal comments and removed development-only wording from the implementation.
- Added Ruff and Clippy checks to continuous integration.
- Included `CITATION.cff` in source and wheel distributions.

## [0.1.11]

- Fix stale resume results after annotation, FASTA, hexamer-table, package-version,
  or `coding.require_orf` changes. Rebuild missing peptide output and track
  per-sample assembly inputs before merging.
- Use nanosecond file timestamps; avoid rewriting unchanged candidate/harvest
  tables and stamp inputs after in-place enrichment to preserve resume behavior.
- Pass `de.padj` to PyDESeq2 independent filtering and honor explicit `threads`
  in both fitting and statistical testing.
- Require PyDESeq2 >=0.5, matching the formula-based `design` API in use.
- Reject MAPQ thresholds outside 0–255 during configuration validation.
- Document Bioconda install (badges in README/docs, `conda install -c conda-forge -c bioconda txnova`).

## [0.1.10] - 2026-08-29

- Default `treat_min_detected_replicates` is 2 so a first 2-vs-2 contrast run
  can fill `candidates.tsv`. Preflight fails closed if the threshold exceeds
  `n_treat`, if the sheet mixes blank `group` with labeled groups, or if a
  configured `genome.rmsk_bed` is missing.
- Unstranded leak junctions take strand from the intron motif (GT-AG / GC-AG /
  AT-AC), then XS/ts; `+` and `-` are not clustered together. Canonical splice
  also scores AT-AC.
- `require_unique_nh` is honored in structure, leak, and quantify. Missing `NH`
  is unique (STAR/HISAT2), never treated as 0.
- RepeatMasker uses `chrom_key` (`chr1` ≡ `1`); rmsk is applied before the
  contrast split so high-rmsk control-expressed loci leave both unnamed and
  shared. `gates` stamps fingerprint the BED (including null); residual stamps
  fingerprint FASTA `.fai`.
- Quantify requires a matching CIGAR `N` for spliced loci. Leak harvest omits
  annotation introns (no `assembled_u` class-hardcode). `annotate_leak` joins
  harvest junctions to residual `intron_structure`.
- DESeq uses only labeled control/treat columns. Paired-end BAM EOF flushes
  remaining pending mates as dropped fragments (leak and quantify).
- `coding_label` is `coding` / `noncoding` / `ambiguous` / `no_orf`.
  `min_orf_aa` is the reporting floor. `chrom_class("1")` and `("Y")` are
  primary. Shared-harvest IDs are excluded from finals.
- Shared `USER_AGENT = txnova/{version}`; Foldseek uses urllib. One shared
  FASTA `.fai` parser; a bad contig skips that locus instead of aborting the
  run. Preflight always sample-checks BAM coordinate order.

## [0.1.9] - 2026-08-23

- Fixed: the Folding request User-Agent now reports the installed package
  version instead of a stale hard-coded value.
- Removed unused Rust fields and redundant conversions; normal Rust builds are
  warning-free.
- Added repository, homepage, and documentation metadata to the Rust crate.
- Updated Python package license metadata to the current SPDX form.
- Docs: corrected user-facing wording and standardized American English.

## [0.1.8] - 2026-08-22

- Fixed: unstranded (`strandedness: unstranded`) loci had their canonical-splice check and their ORF/coding-score scan silently read on the plus strand only, so a true minus-strand GT-AG/GC-AG intron scored as non-canonical and some loci were translated on the wrong strand. `splice::infer_unstranded_plus` now scores each intron's donor/acceptor motif in both directions and picks the better-supported strand once per transcript; both `splice_features` (the canonical-splice gate) and `orf::splice_seq` (ORF finding / coding score) use that call instead of each defaulting to plus independently. Only unstranded samples are affected.

## [0.1.7] - 2026-08-19

- `residual.tsv` `nearest_gene_name` / `nearest_distance_bp` are the distance of the residual locus (the interval the 1 kb structure gate uses), not of the nearest member intron. Stranded loci use same-strand distance; unstranded loci use either-strand. The column is rewritten after terminal clip and after the coverage walk.

## [0.1.6] - 2026-08-18

- Residual harvest is cohort-recurrent (any ≥2 samples), not treat-recurrent. Sample `group` is optional. Control-versus-treat TPM gates and DE run only when both groups are present; DE is skipped unless each side has ≥2 samples.
- Docs: main-task tutorial `docs/tutorials/t_residual_catalog.ipynb` (catalog first; contrast optional). User-facing pages no longer require control and treat.
- Default `treat_min_detected_replicates` is 3 (locus detection gate). Junction harvest stays at r_min = 2.
- Default `control_max_tpm` is 0.5. Optional `genome.rmsk_bed` + `filters.max_rmsk_frac` (0.1) drops repeat-heavy residual models.
- Residual harvest keeps a locus when the intron chain is intact (`n_exons ≥ 2`), even if a terminal stays a 30 nt stub after the coverage walk. Dropping the whole chain was discarding leak-supported genes (mask-100: Disp2, Kprp, Krt2, Slc12a8).
- Do not chain residual junctions across a remaining gene body. The old merge-then-drop-span killed both sides (mask-1000: Dpf2 / Cdc42ep2 across Gm42067).
- GTF with no `gene` rows: build gene bodies from transcript/exon; missing or empty annotation raises instead of silently skipping every harvest knife.
- `chrom_key` maps chrM/M/MT to `MT`.
- Residual terminals clip to FASTA `.fai` length (no exon past contig end).
- Quantify indexes exons by contig name per BAM (not the first sample's tid).
- FASTA fetch reads a block instead of one seek per base.
- Unknown class codes and junction_support length mismatches raise `TxNovaError`.
- Terminal walk window includes the last `max_terminal_nt` step. Duplicate flag counts only mapped primary reads.

## [0.1.5] - 2026-08-17

- Version bump (0.1.3 already used)
- `min_nearest_same_strand_bp` default 1000 (lincRNA ≥1 kb cutoff)
- `species: auto` (default) infers mouse/human from the GTF; `mouse` / `human` override. Only those two are supported.

## [0.1.3] - 2026-08-16

### Added

- `candidates.shared.tsv` — structure-pass splices in both groups
- `gene_rank.tsv`; fold / Foldseek / orphan on top 30 only
- Tutorials (BAM prep, GSE221720 rank, 3Dmol viewer)
- `LICENSE` in the sdist

### Changed

- `min_nearest_same_strand_bp` default 500 (was 1000)
- Docs: three tables; Sphinx book theme

### Fixed

- 0.1.0 sdist rejected by PyPI (missing `LICENSE`)

## [0.1.0] - 2026-08-16

First release.

- CLI: `init`, `preflight`, `run`, `report`
- Residual harvest (treat-recurrent CIGAR `N` → RSDL loci)
- Class `u`; 200 nt same-strand knife
- Quantify, TPM, optional DE (`wald` / `low_count`)
- Structure gates; ORF + hexamer LLR + Fickett; optional fold
- Linux / macOS wheels. Windows: WSL2
