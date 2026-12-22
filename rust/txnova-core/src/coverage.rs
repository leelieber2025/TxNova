use crate::error::{CoreError, Result};
use crate::gtf::Transcript;
use rust_htslib::bam::record::Record;
use rust_htslib::bam::Read;
use std::collections::HashSet;
use std::path::Path;

pub fn inferred_strand(rec: &Record, strandedness: &str) -> Option<char> {
    let plus = !rec.is_reverse();
    match strandedness {
        "unstranded" => None,
        "rf" => {
            if rec.is_paired() {
                if rec.is_last_in_template() {
                    Some(if plus { '+' } else { '-' })
                } else {
                    Some(if plus { '-' } else { '+' })
                }
            } else {
                Some(if plus { '-' } else { '+' })
            }
        }
        "fr" => {
            if rec.is_paired() {
                if rec.is_first_in_template() {
                    Some(if plus { '+' } else { '-' })
                } else {
                    Some(if plus { '-' } else { '+' })
                }
            } else {
                Some(if plus { '+' } else { '-' })
            }
        }
        _ => None,
    }
}

pub fn strand_ok(rec: &Record, strandedness: &str, locus_strand: char) -> bool {
    match inferred_strand(rec, strandedness) {
        None => true,
        Some(s) => s == locus_strand || locus_strand == '.',
    }
}

/// 1-based inclusive aligned blocks (M/=/X only).
pub fn aligned_blocks(rec: &Record) -> Vec<(u64, u64)> {
    use rust_htslib::bam::record::Cigar;
    let mut pos = rec.pos() + 1; // 1-based
    if pos < 1 {
        return Vec::new();
    }
    let mut out = Vec::new();
    for c in rec.cigar().iter() {
        match c {
            Cigar::Match(n) | Cigar::Equal(n) | Cigar::Diff(n) => {
                let n = *n as i64;
                if n >= 1 {
                    out.push((pos as u64, (pos + n - 1) as u64));
                    pos += n;
                }
            }
            Cigar::Del(n) | Cigar::RefSkip(n) => pos += *n as i64,
            Cigar::Ins(_) | Cigar::SoftClip(_) | Cigar::HardClip(_) | Cigar::Pad(_) => {}
        }
    }
    out
}

pub fn pass_read(rec: &Record, min_mapq: u8, skip_dup: bool) -> bool {
    if rec.is_unmapped()
        || rec.is_secondary()
        || rec.is_supplementary()
        || rec.is_quality_check_failed()
    {
        return false;
    }
    if skip_dup && rec.is_duplicate() {
        return false;
    }
    rec.mapq() >= min_mapq
}

pub struct ValleyFeat {
    pub locus_mean_depth: f64,
    pub valley_mean: Option<f64>,
    pub valley_possible: Option<bool>,
    pub gap_mean: Option<f64>,
    pub n_dup_flag_seen: u64,
    pub junction_support: Vec<u64>,
    pub bridge_read_count: u64,
}

/// 1-based inclusive introns from CIGAR `N` (not `D`).
pub fn cigar_introns(rec: &Record) -> Vec<(u64, u64)> {
    use rust_htslib::bam::record::Cigar;
    let mut pos = rec.pos() + 1;
    if pos < 1 {
        return Vec::new();
    }
    let mut out = Vec::new();
    for c in rec.cigar().iter() {
        match c {
            Cigar::Match(n) | Cigar::Equal(n) | Cigar::Diff(n) => pos += *n as i64,
            Cigar::Del(n) => pos += *n as i64,
            Cigar::RefSkip(n) => {
                let n = *n as i64;
                let start = pos as u64;
                let end = (pos + n - 1) as u64;
                if n >= 1 {
                    out.push((start, end));
                }
                pos += n;
            }
            Cigar::Ins(_) | Cigar::SoftClip(_) | Cigar::HardClip(_) | Cigar::Pad(_) => {}
        }
    }
    out
}

/// 1-based inclusive genomic intron spans. Shared with `splice_features`
/// so `donors` and `junction_support` stay aligned.
///
/// Length-1 introns (`e == s`) are kept. Overlapping or abutting exons
/// produce no intron for that pair (`n_introns != n_exons - 1`).
pub fn transcript_introns(t: &Transcript) -> Vec<(u64, u64)> {
    let mut exons = t.exons.clone();
    exons.sort_by_key(|e| e.start);
    let mut out = Vec::new();
    for w in exons.windows(2) {
        let s = w[0].end + 1;
        let e = w[1].start.saturating_sub(1);
        if e >= s {
            out.push((s, e));
        }
    }
    out
}

/// True if a CIGAR `N` has one splice boundary inside the locus span
/// `[t.start(), t.end()]` and the other boundary at any annotated exon boundary
/// on the chromosome (same strand when stranded, any strand when unstranded).
/// Does not depend on terminal exon coordinates or only the single nearest gene.
pub fn is_bridge(
    ns: &[(u64, u64)],
    t: &Transcript,
    ref_exon_starts: &HashSet<u64>,
    ref_exon_ends: &HashSet<u64>,
) -> bool {
    if (ref_exon_starts.is_empty() && ref_exon_ends.is_empty()) || ns.is_empty() {
        return false;
    }
    let t_start = t.start();
    let t_end = t.end();
    for &(s, e) in ns {
        // Left-to-right: donor exon ends at s - 1 inside locus; acceptor exon starts at e + 1.
        let don_base = s.saturating_sub(1);
        if don_base >= t_start && don_base <= t_end {
            let acc_exon_start = e.saturating_add(1);
            if ref_exon_starts.contains(&acc_exon_start) {
                return true;
            }
        }
        // Right-to-left: acceptor exon starts at e + 1 inside locus; donor exon ends at s - 1.
        let acc_base = e.saturating_add(1);
        if acc_base >= t_start && acc_base <= t_end {
            let don_exon_end = s.saturating_sub(1);
            if ref_exon_ends.contains(&don_exon_end) {
                return true;
            }
        }
    }
    false
}

pub fn nh(rec: &Record) -> Option<i32> {
    rec.aux(b"NH").ok().and_then(|a| match a {
        rust_htslib::bam::record::Aux::U8(v) => Some(v as i32),
        rust_htslib::bam::record::Aux::I8(v) => Some(v as i32),
        rust_htslib::bam::record::Aux::U16(v) => Some(v as i32),
        rust_htslib::bam::record::Aux::I16(v) => Some(v as i32),
        rust_htslib::bam::record::Aux::U32(v) => Some(v as i32),
        rust_htslib::bam::record::Aux::I32(v) => Some(v),
        _ => None,
    })
}

/// Missing NH is unique (STAR/HISAT2 primary). Never treat missing as 0.
pub fn nh_is_unique(rec: &Record, require_unique_nh: bool) -> bool {
    if !require_unique_nh {
        return true;
    }
    match nh(rec) {
        None | Some(1) => true,
        Some(_) => false,
    }
}

fn unique_key(rec: &Record, require_unique_nh: bool) -> Option<Vec<u8>> {
    if !nh_is_unique(rec, require_unique_nh) {
        return None;
    }
    // Secondary and supplementary alignments are already excluded by pass_read,
    // so qname uniquely identifies a fragment and deduplicates overlapping PE mates.
    Some(rec.qname().to_vec())
}

/// Cap gap depth scan window so gene deserts (e.g. 50 Mb) cannot cause OOM.
const MAX_GAP_SCAN_BP: u64 = 250_000;

#[allow(clippy::too_many_arguments)]
pub fn scan_locus_sample(
    reader: &mut rust_htslib::bam::IndexedReader,
    bam_path: &Path,
    chrom: &str,
    t: &Transcript,
    gap: Option<(u64, u64)>,
    ref_exon_starts: &HashSet<u64>,
    ref_exon_ends: &HashSet<u64>,
    mask_intervals: &[(u64, u64)],
    valley_bp: u64,
    window_bp: u64,
    strandedness: &str,
    min_mapq: u8,
    skip_dup: bool,
    require_unique_nh: bool,
) -> Result<ValleyFeat> {
    let tid = reader
        .header()
        .tid(chrom.as_bytes())
        .ok_or_else(|| CoreError::fail(format!("BAM has no contig {chrom}")))?;

    // Clamp the scanned gap portion to MAX_GAP_SCAN_BP adjacent to the locus.
    let scanned_gap = gap.map(|(g0, g1)| {
        if g1 < g0 || g1 - g0 < MAX_GAP_SCAN_BP {
            (g0, g1)
        } else if g1 <= t.start() {
            (g1.saturating_sub(MAX_GAP_SCAN_BP - 1).max(g0), g1)
        } else {
            (g0, g0.saturating_add(MAX_GAP_SCAN_BP - 1).min(g1))
        }
    });

    let fetch_start = match scanned_gap {
        Some((g0, _)) => g0.min(t.start()),
        None => t.start(),
    };
    let fetch_end = match scanned_gap {
        Some((_, g1)) => g1.max(t.end()),
        None => t.end(),
    };
    // rust-htslib fetch is 0-based half-open
    reader
        .fetch((tid, fetch_start.saturating_sub(1), fetch_end))
        .map_err(|e| CoreError::fail(format!("fetch {}: {e}", bam_path.display())))?;

    let origin = fetch_start;
    let len = (fetch_end - fetch_start + 1) as usize;
    let mut depth = vec![0u32; len];
    let mut n_dup = 0u64;
    let introns = transcript_introns(t);
    let mut junc_seen: Vec<std::collections::HashSet<Vec<u8>>> = (0..introns.len())
        .map(|_| std::collections::HashSet::new())
        .collect();
    let mut bridge_seen: std::collections::HashSet<Vec<u8>> = std::collections::HashSet::new();

    for rec in reader.records() {
        let rec = rec.map_err(|e| CoreError::fail(format!("BAM read: {e}")))?;
        if rec.is_unmapped()
            || rec.is_secondary()
            || rec.is_supplementary()
            || rec.is_quality_check_failed()
        {
            continue;
        }
        if rec.mapq() < min_mapq {
            continue;
        }
        if rec.is_duplicate() {
            n_dup += 1;
        }
        if !pass_read(&rec, min_mapq, skip_dup) {
            continue;
        }
        if !strand_ok(&rec, strandedness, t.strand) {
            continue;
        }
        if !nh_is_unique(&rec, require_unique_nh) {
            continue;
        }
        if let Some(key) = unique_key(&rec, require_unique_nh) {
            let ns = cigar_introns(&rec);
            for (i, iv) in introns.iter().enumerate() {
                if ns.iter().any(|j| j == iv) {
                    junc_seen[i].insert(key.clone());
                }
            }
            if is_bridge(&ns, t, ref_exon_starts, ref_exon_ends) {
                bridge_seen.insert(key);
            }
        }
        for (s, e) in aligned_blocks(&rec) {
            let a = s.max(fetch_start);
            let b = e.min(fetch_end);
            if a > b {
                continue;
            }
            for p in a..=b {
                let i = (p - origin) as usize;
                depth[i] = depth[i].saturating_add(1);
            }
        }
    }

    let mut exon_sum = 0f64;
    let mut exon_n = 0usize;
    for e in &t.exons {
        let a = e.start.max(fetch_start);
        let b = e.end.min(fetch_end);
        if a > b {
            continue;
        }
        for p in a..=b {
            let i = (p - origin) as usize;
            exon_sum += depth[i] as f64;
            exon_n += 1;
        }
    }
    let locus_mean = if exon_n == 0 {
        0.0
    } else {
        exon_sum / exon_n as f64
    };

    // Prefix sums for O(1) valley & gap window means.
    let mut pref = vec![0u64; len + 1];
    for (i, &d) in depth.iter().enumerate() {
        pref[i + 1] = pref[i] + d as u64;
    }

    let (valley_possible, valley_mean) = match scanned_gap {
        None => (None, None),
        Some((g0, g1)) if valley_bp == 0 || g1 < g0 || (g1 - g0 + 1) < valley_bp => {
            (Some(false), None)
        }
        Some((g0, g1)) => {
            let mut best = f64::MAX;
            let mut start = g0;
            while start.saturating_add(valley_bp - 1) <= g1 {
                let end = start + valley_bp - 1;
                let a = start.max(fetch_start);
                let b = end.min(fetch_end);
                if a <= b {
                    let s = (pref[(b - origin + 1) as usize] - pref[(a - origin) as usize]) as f64;
                    let n = (b - a + 1) as f64;
                    best = best.min(s / n);
                }
                start = start.saturating_add(window_bp.max(1));
            }
            if best == f64::MAX {
                (Some(false), None)
            } else {
                (Some(true), Some(best))
            }
        }
    };

    // Whole-gap mean: a 200 bp empty window next to a transcribed 3′
    // extension is not an intergenic gap. Exons of other novel/residual loci
    // in the gap are masked so neighbors do not cause false-negative rejection.
    let gap_mean = match scanned_gap {
        Some((g0, g1)) if g1 >= g0 => {
            let a = g0.max(fetch_start);
            let b = g1.min(fetch_end);
            if a > b {
                None
            } else if mask_intervals.is_empty() {
                let s = (pref[(b - origin + 1) as usize] - pref[(a - origin) as usize]) as f64;
                let n = (b - a + 1) as f64;
                Some(s / n)
            } else {
                let gap_len = (b - a + 1) as usize;
                let mut masked = vec![false; gap_len];
                for &(ms, me) in mask_intervals {
                    let lo = ms.max(a);
                    let hi = me.min(b);
                    if lo <= hi {
                        for p in lo..=hi {
                            masked[(p - a) as usize] = true;
                        }
                    }
                }
                let mut sum = 0u64;
                let mut unmasked_n = 0u64;
                for p in a..=b {
                    if !masked[(p - a) as usize] {
                        sum += depth[(p - origin) as usize] as u64;
                        unmasked_n += 1;
                    }
                }
                if unmasked_n == 0 {
                    Some(0.0)
                } else {
                    Some(sum as f64 / unmasked_n as f64)
                }
            }
        }
        _ => None,
    };

    Ok(ValleyFeat {
        locus_mean_depth: locus_mean,
        valley_mean,
        valley_possible,
        gap_mean,
        n_dup_flag_seen: n_dup,
        junction_support: junc_seen.iter().map(|s| s.len() as u64).collect(),
        bridge_read_count: bridge_seen.len() as u64,
    })
}

#[cfg(test)]
mod tests {
    use super::transcript_introns;
    use crate::gtf::{Exon, Transcript};

    #[test]
    fn transcript_introns_genomic() {
        let t = Transcript {
            chrom: "chr1".into(),
            strand: '+',
            gene_id: "g".into(),
            transcript_id: "t".into(),
            gene_name: "g".into(),
            exons: vec![
                Exon { start: 10, end: 20 },
                Exon { start: 40, end: 50 },
                Exon { start: 80, end: 90 },
            ],
        };
        assert_eq!(transcript_introns(&t), vec![(21, 39), (51, 79)]);
    }

    #[test]
    fn one_base_intron_is_kept() {
        let t = Transcript {
            chrom: "chr1".into(),
            strand: '+',
            gene_id: "g".into(),
            transcript_id: "t".into(),
            gene_name: "g".into(),
            exons: vec![Exon { start: 10, end: 20 }, Exon { start: 22, end: 30 }],
        };
        assert_eq!(transcript_introns(&t), vec![(21, 21)]);
    }

    #[test]
    fn abutting_exons_have_no_intron() {
        let t = Transcript {
            chrom: "chr1".into(),
            strand: '+',
            gene_id: "g".into(),
            transcript_id: "t".into(),
            gene_name: "g".into(),
            exons: vec![Exon { start: 10, end: 20 }, Exon { start: 21, end: 30 }],
        };
        assert!(transcript_introns(&t).is_empty());
    }

    #[test]
    fn is_bridge_catches_extended_terminal_and_internal_exon() {
        use super::is_bridge;
        use std::collections::HashSet;
        let t = Transcript {
            chrom: "chr1".into(),
            strand: '+',
            gene_id: "RSDL.1".into(),
            transcript_id: "RSDL.1.1".into(),
            gene_name: "RSDL.1".into(),
            // Terminal exon extended from 200 to 250 by a stray read.
            exons: vec![
                Exon { start: 100, end: 140 },
                Exon { start: 180, end: 250 },
            ],
        };
        let starts: HashSet<u64> = [500, 1000].into_iter().collect();
        let ends: HashSet<u64> = [50, 700, 1200].into_iter().collect();
        // Original splice from 200 to 1000 (skipping intervening gene at 500..700).
        assert!(is_bridge(&[(201, 999)], &t, &starts, &ends));
        // Internal exon splice from 140 to 1000 (N = 141..999).
        assert!(is_bridge(&[(141, 999)], &t, &starts, &ends));
        // Unrelated internal junction does not bridge.
        assert!(!is_bridge(&[(141, 179)], &t, &starts, &ends));
        // Mirror: novel right of gene.
        assert!(is_bridge(&[(51, 99)], &t, &starts, &ends));
        assert!(is_bridge(&[(51, 179)], &t, &starts, &ends));
    }
}
