//! Cohort-coverage terminal exons for residual splice loci.
//!
//! Junctions fix the intron. Terminal exons walk outward from each splice
//! site while depth pooled across every supplied sample stays above a floor
//! (Cufflinks / StringTie style). Group labels are deliberately not parsed.
//! Gene-body clipping stays in Python.

use crate::bam;
use crate::coverage::{aligned_blocks, nh_is_unique, pass_read, strand_ok};
use crate::error::{CoreError, Result};
use crate::fasta;
use crate::gtf::write_tsv;
use crate::sys_mem;
use rust_htslib::bam::Read;
use serde::Deserialize;
use std::fs::File;
use std::io::{BufRead, BufReader};
use std::path::Path;
use std::sync::Mutex;

#[derive(Debug, Deserialize)]
struct SampleIn {
    bam: String,
    strandedness: String,
    #[serde(default)]
    dup_flag_seen: bool,
}

#[derive(Debug, Deserialize)]
struct SamplesJson {
    samples: Vec<SampleIn>,
}

#[derive(Debug, Deserialize)]
struct Cfg {
    #[serde(default = "d_mapq")]
    min_mapq: u8,
    #[serde(default = "d_skip")]
    skip_duplicate: String,
    #[serde(default = "d_max")]
    max_terminal_nt: u64,
    #[serde(default = "d_depth")]
    min_depth: u32,
    #[serde(default = "d_gap")]
    max_gap_nt: u64,
    #[serde(default)]
    fasta: Option<String>,
    #[serde(default = "d_unique")]
    require_unique_nh: bool,
    #[serde(default)]
    threads: usize,
}

fn d_mapq() -> u8 {
    10
}
fn d_skip() -> String {
    "auto".into()
}
fn d_max() -> u64 {
    2000
}
fn d_depth() -> u32 {
    1
}
fn d_gap() -> u64 {
    20
}
fn d_unique() -> bool {
    false
}

fn skip_dup(mode: &str, seen: bool) -> bool {
    match mode {
        "always" => true,
        "never" => false,
        _ => seen,
    }
}

/// Walk from `origin` along `dir` (±1). `depth[i]` is position `window_start + i`.
pub fn walk_terminal(
    depth: &[u32],
    window_start: u64,
    origin: u64,
    dir: i64,
    max_nt: u64,
    min_depth: u32,
    max_gap: u64,
) -> u64 {
    let mut last = origin;
    let mut gap = 0u64;
    for step in 1..=max_nt {
        let p = if dir > 0 {
            origin.saturating_add(step)
        } else {
            match origin.checked_sub(step) {
                Some(x) if x >= 1 => x,
                _ => break,
            }
        };
        if p < window_start {
            break;
        }
        let idx = (p - window_start) as usize;
        if idx >= depth.len() {
            break;
        }
        if depth[idx] >= min_depth {
            last = p;
            gap = 0;
        } else {
            gap += 1;
            if gap > max_gap {
                break;
            }
        }
    }
    last
}

#[allow(clippy::too_many_arguments)]
fn add_depth(
    reader: &mut rust_htslib::bam::IndexedReader,
    bam_path: &Path,
    chrom: &str,
    window_start: u64,
    window_end: u64,
    depth: &mut [u32],
    strandedness: &str,
    locus_strand: char,
    min_mapq: u8,
    skip: bool,
    require_unique_nh: bool,
) -> Result<()> {
    let tid = match reader.header().tid(chrom.as_bytes()) {
        Some(t) => t,
        None => return Ok(()),
    };
    reader
        .fetch((tid, window_start.saturating_sub(1), window_end))
        .map_err(|e| CoreError::fail(format!("fetch {}: {e}", bam_path.display())))?;
    for rec in reader.records() {
        let rec =
            rec.map_err(|e| CoreError::fail(format!("BAM read {}: {e}", bam_path.display())))?;
        if !pass_read(&rec, min_mapq, skip) {
            continue;
        }
        if !nh_is_unique(&rec, require_unique_nh) {
            continue;
        }
        if !strand_ok(&rec, strandedness, locus_strand) {
            continue;
        }
        for (s, e) in aligned_blocks(&rec) {
            let lo = s.max(window_start);
            let hi = e.min(window_end);
            if hi < lo {
                continue;
            }
            let a = (lo - window_start) as usize;
            let b = (hi - window_start) as usize;
            for d in depth.iter_mut().take(b + 1).skip(a) {
                *d = d.saturating_add(1);
            }
        }
    }
    Ok(())
}

struct Locus {
    id: String,
    chrom: String,
    strand: char,
    intron_start: u64,
    intron_end: u64,
}

fn load_loci(path: &Path) -> Result<Vec<Locus>> {
    let f =
        File::open(path).map_err(|e| CoreError::fail(format!("open {}: {e}", path.display())))?;
    let mut out = Vec::new();
    for (i, line) in BufReader::new(f).lines().enumerate() {
        let line = line?;
        if i == 0 && line.contains("residual_id") {
            continue;
        }
        if line.trim().is_empty() {
            continue;
        }
        let mut p = line.split('\t');
        let id = p.next().unwrap_or("").to_string();
        let chrom = p.next().unwrap_or("").to_string();
        let strand = p.next().unwrap_or(".").chars().next().unwrap_or('.');
        let intron_start: u64 = p
            .next()
            .unwrap_or("0")
            .parse()
            .map_err(|_| CoreError::fail(format!("bad intron_start on {id}")))?;
        let intron_end: u64 = p
            .next()
            .unwrap_or("0")
            .parse()
            .map_err(|_| CoreError::fail(format!("bad intron_end on {id}")))?;
        if id.is_empty() || chrom.is_empty() || intron_start == 0 || intron_end < intron_start {
            continue;
        }
        out.push(Locus {
            id,
            chrom,
            strand,
            intron_start,
            intron_end,
        });
    }
    Ok(out)
}

pub fn extend_terminals(
    loci_tsv: &str,
    out_tsv: &str,
    samples_json: &str,
    cfg_json: &str,
) -> Result<usize> {
    let cfg: Cfg = serde_json::from_str(cfg_json)?;
    let samples: SamplesJson = serde_json::from_str(samples_json)?;
    if samples.samples.is_empty() {
        return Err(CoreError::fail("extend_terminals: no samples"));
    }
    let loci = load_loci(Path::new(loci_tsv))?;
    let mut lefts = vec![0u64; loci.len()];
    let mut rights = vec![0u64; loci.len()];

    let contig_len = match &cfg.fasta {
        Some(p) => fasta::fai_map(&fasta::load_fai(Path::new(p))?),
        None => std::collections::HashMap::new(),
    };

    let reach = cfg.max_terminal_nt.saturating_add(1);
    type FlankWindows = (Option<(u64, u64)>, Option<(u64, u64)>);
    // Precompute small left/right flanking windows per locus (never allocate the intron).
    let windows: Vec<FlankWindows> = loci
        .iter()
        .map(|loc| {
            let max_pos = contig_len.get(&loc.chrom).copied();
            let left_win = if loc.intron_start <= 1 {
                None
            } else {
                let le = loc.intron_start - 1;
                let ls = loc.intron_start.saturating_sub(reach).max(1);
                let le = match max_pos {
                    Some(ln) => le.min(ln),
                    None => le,
                };
                if ls <= le {
                    Some((ls, le))
                } else {
                    None
                }
            };
            let right_win = {
                let rs = loc.intron_end.saturating_add(1);
                let re = loc.intron_end.saturating_add(reach);
                let re = match max_pos {
                    Some(ln) => re.min(ln),
                    None => re,
                };
                if rs <= re {
                    Some((rs, re))
                } else {
                    None
                }
            };
            (left_win, right_win)
        })
        .collect();

    // Pre-allocate one pooled depth buffer per locus (O(loci) memory instead of
    // O(loci * samples)), and accumulate each sample in streaming fashion.
    let pooled: Vec<Mutex<(Vec<u32>, Vec<u32>)>> = windows
        .iter()
        .map(|&(lwin, rwin)| {
            let l = lwin
                .map(|(ls, le)| vec![0u32; (le - ls + 1) as usize])
                .unwrap_or_default();
            let r = rwin
                .map(|(rs, re)| vec![0u32; (re - rs + 1) as usize])
                .unwrap_or_default();
            Mutex::new((l, r))
        })
        .collect();

    // Scan each sample in parallel via run_bam_jobs (avoids opening all BAMs at once).
    sys_mem::run_bam_jobs(cfg.threads, samples.samples.len(), |si| {
        let sample = &samples.samples[si];
        let skip = skip_dup(&cfg.skip_duplicate, sample.dup_flag_seen);
        let mut reader = bam::open_indexed(Path::new(&sample.bam))?;
        let mut ldepth: Vec<u32> = Vec::new();
        let mut rdepth: Vec<u32> = Vec::new();
        for (i, loc) in loci.iter().enumerate() {
            let (lwin, rwin) = windows[i];
            if let Some((ls, le)) = lwin {
                let len = (le - ls + 1) as usize;
                ldepth.clear();
                ldepth.resize(len, 0);
                add_depth(
                    &mut reader,
                    Path::new(&sample.bam),
                    &loc.chrom,
                    ls,
                    le,
                    &mut ldepth,
                    &sample.strandedness,
                    loc.strand,
                    cfg.min_mapq,
                    skip,
                    cfg.require_unique_nh,
                )?;
            } else {
                ldepth.clear();
            }
            if let Some((rs, re)) = rwin {
                let len = (re - rs + 1) as usize;
                rdepth.clear();
                rdepth.resize(len, 0);
                add_depth(
                    &mut reader,
                    Path::new(&sample.bam),
                    &loc.chrom,
                    rs,
                    re,
                    &mut rdepth,
                    &sample.strandedness,
                    loc.strand,
                    cfg.min_mapq,
                    skip,
                    cfg.require_unique_nh,
                )?;
            } else {
                rdepth.clear();
            }
            let mut guard = pooled[i].lock().unwrap();
            for (acc, &v) in guard.0.iter_mut().zip(ldepth.iter()) {
                *acc = acc.saturating_add(v);
            }
            for (acc, &v) in guard.1.iter_mut().zip(rdepth.iter()) {
                *acc = acc.saturating_add(v);
            }
        }
        Ok(())
    })?;

    for (i, loc) in loci.iter().enumerate() {
        let (lwin, rwin) = windows[i];
        let guard = pooled[i].lock().unwrap();
        lefts[i] = match lwin {
            Some((ls, le)) => walk_terminal(
                &guard.0,
                ls,
                le,
                -1,
                cfg.max_terminal_nt,
                cfg.min_depth,
                cfg.max_gap_nt,
            ),
            None => loc.intron_start,
        };
        rights[i] = match rwin {
            Some((rs, _re)) => walk_terminal(
                &guard.1,
                rs,
                rs,
                1,
                cfg.max_terminal_nt,
                cfg.min_depth,
                cfg.max_gap_nt,
            ),
            None => loc.intron_end,
        };
    }

    let mut rows = Vec::with_capacity(loci.len());
    for (i, loc) in loci.iter().enumerate() {
        rows.push(vec![
            loc.id.clone(),
            loc.chrom.clone(),
            loc.strand.to_string(),
            loc.intron_start.to_string(),
            loc.intron_end.to_string(),
            lefts[i].to_string(),
            rights[i].to_string(),
        ]);
    }
    write_tsv(
        Path::new(out_tsv),
        &[
            "residual_id",
            "chrom",
            "strand",
            "intron_start",
            "intron_end",
            "left_start",
            "right_end",
        ],
        &rows,
    )?;
    Ok(loci.len())
}

/// True iff `depth` has at least one covered base (`>= min_depth`) and no
/// contiguous uncovered run longer than `max_gap`.
pub fn is_continuously_covered(depth: &[u32], min_depth: u32, max_gap: u64) -> bool {
    if depth.is_empty() {
        return false;
    }
    let mut run = 0u64;
    let mut any_covered = false;
    for &d in depth {
        if d >= min_depth {
            any_covered = true;
            run = 0;
        } else {
            run += 1;
            if run > max_gap {
                return false;
            }
        }
    }
    any_covered
}

struct ExonCand {
    id: String,
    chrom: String,
    strand: char,
    start: u64,
    end: u64,
}

fn load_exon_cands(path: &Path) -> Result<Vec<ExonCand>> {
    let f =
        File::open(path).map_err(|e| CoreError::fail(format!("open {}: {e}", path.display())))?;
    let mut out = Vec::new();
    for (i, line) in BufReader::new(f).lines().enumerate() {
        let line = line?;
        if i == 0 && line.contains("interval_id") {
            continue;
        }
        if line.trim().is_empty() {
            continue;
        }
        let mut p = line.split('\t');
        let id = p.next().unwrap_or("").to_string();
        let chrom = p.next().unwrap_or("").to_string();
        let strand = p.next().unwrap_or(".").chars().next().unwrap_or('.');
        let start: u64 = p
            .next()
            .unwrap_or("0")
            .parse()
            .map_err(|_| CoreError::fail(format!("bad start on {id}")))?;
        let end: u64 = p
            .next()
            .unwrap_or("0")
            .parse()
            .map_err(|_| CoreError::fail(format!("bad end on {id}")))?;
        if id.is_empty() || chrom.is_empty() || start == 0 || end < start {
            continue;
        }
        out.push(ExonCand {
            id,
            chrom,
            strand,
            start,
            end,
        });
    }
    Ok(out)
}

/// Check whether candidate internal exons between adjacent residual introns
/// have continuous cohort read coverage.
pub fn check_internal_exons(
    intervals_tsv: &str,
    out_tsv: &str,
    samples_json: &str,
    cfg_json: &str,
) -> Result<usize> {
    let cfg: Cfg = serde_json::from_str(cfg_json)?;
    let samples: SamplesJson = serde_json::from_str(samples_json)?;
    if samples.samples.is_empty() {
        return Err(CoreError::fail("check_internal_exons: no samples"));
    }
    let cands = load_exon_cands(Path::new(intervals_tsv))?;
    if cands.is_empty() {
        write_tsv(Path::new(out_tsv), &["interval_id", "covered"], &[])?;
        return Ok(0);
    }

    let pooled: Vec<Mutex<Vec<u32>>> = cands
        .iter()
        .map(|c| Mutex::new(vec![0u32; (c.end - c.start + 1) as usize]))
        .collect();

    sys_mem::run_bam_jobs(cfg.threads, samples.samples.len(), |si| {
        let sample = &samples.samples[si];
        let skip = skip_dup(&cfg.skip_duplicate, sample.dup_flag_seen);
        let mut reader = bam::open_indexed(Path::new(&sample.bam))?;
        let mut scratch: Vec<u32> = Vec::new();
        for (i, cand) in cands.iter().enumerate() {
            let len = (cand.end - cand.start + 1) as usize;
            scratch.clear();
            scratch.resize(len, 0);
            add_depth(
                &mut reader,
                Path::new(&sample.bam),
                &cand.chrom,
                cand.start,
                cand.end,
                &mut scratch,
                &sample.strandedness,
                cand.strand,
                cfg.min_mapq,
                skip,
                cfg.require_unique_nh,
            )?;
            let mut guard = pooled[i].lock().unwrap();
            for (acc, &v) in guard.iter_mut().zip(scratch.iter()) {
                *acc = acc.saturating_add(v);
            }
        }
        Ok(())
    })?;

    let mut rows = Vec::with_capacity(cands.len());
    for (i, cand) in cands.iter().enumerate() {
        let guard = pooled[i].lock().unwrap();
        let ok = is_continuously_covered(&guard, cfg.min_depth, cfg.max_gap_nt);
        rows.push(vec![
            cand.id.clone(),
            if ok { "true" } else { "false" }.into(),
        ]);
    }
    write_tsv(Path::new(out_tsv), &["interval_id", "covered"], &rows)?;
    Ok(cands.len())
}

#[cfg(test)]
mod tests {
    use super::{is_continuously_covered, walk_terminal, Cfg, SamplesJson};

    #[test]
    fn terminal_samples_ignore_group_labels_and_keep_the_full_cohort() {
        let payload = r#"{"samples":[{"bam":"control.bam","strandedness":"rf","group":"control"},{"bam":"treat.bam","strandedness":"rf","group":"treat"}]}"#;
        let parsed: SamplesJson = serde_json::from_str(payload).unwrap();
        assert_eq!(parsed.samples.len(), 2);
        assert_eq!(parsed.samples[0].bam, "control.bam");
        assert_eq!(parsed.samples[1].bam, "treat.bam");
    }

    #[test]
    fn require_unique_nh_defaults_false_and_deserializes() {
        let cfg: Cfg = serde_json::from_str(r#"{"min_mapq":10,"skip_duplicate":"auto"}"#).unwrap();
        assert!(!cfg.require_unique_nh);
        let cfg: Cfg = serde_json::from_str(
            r#"{"min_mapq":10,"skip_duplicate":"auto","require_unique_nh":true}"#,
        )
        .unwrap();
        assert!(cfg.require_unique_nh);
    }

    #[test]
    fn walk_stops_after_gap() {
        // positions 10..20, origin 15, depth high at 15-13 then a 3-gap then a blip
        let start = 10u64;
        let depth = vec![0, 0, 3, 3, 3, 2, 0, 0, 0, 1, 0]; // 10..20
        let last = walk_terminal(&depth, start, 15, -1, 20, 1, 2);
        assert_eq!(last, 12);
        let last_r = walk_terminal(&depth, start, 15, 1, 20, 1, 2);
        assert_eq!(last_r, 15);
    }

    #[test]
    fn walk_extends_while_covered() {
        let start = 1u64;
        let depth = vec![0, 1, 1, 1, 1, 1, 0, 0]; // pos 1..8
        let last = walk_terminal(&depth, start, 2, 1, 20, 1, 0);
        assert_eq!(last, 6);
    }

    #[test]
    fn internal_exon_continuous_coverage() {
        assert!(is_continuously_covered(&[2, 2, 0, 0, 1, 1], 1, 2));
        assert!(!is_continuously_covered(&[2, 2, 0, 0, 0, 1, 1], 1, 2));
        assert!(!is_continuously_covered(&[0, 0, 0], 1, 5));
    }
}
