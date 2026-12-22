//! Host probe and live BAM-worker scheduling.
//!
//! `threads: 0` sets a CPU ceiling; live concurrency follows `MemAvailable`
//! and can rise after startup. Explicit `N` is a ceiling, not a promise to
//! ignore RAM.

use std::fs;
use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};
use std::sync::Mutex;
use std::thread;
use std::time::Duration;

use crate::error::{CoreError, Result};

/// RAM held by one concurrent BAM sample worker (reader + PE pending).
pub const BAM_WORKER_BYTES: u64 = 2 * 1024 * 1024 * 1024;
/// Headroom for the operating system and the Python process.
pub const RESERVE_BYTES: u64 = 4 * 1024 * 1024 * 1024;
/// Do not grow while free RAM is below this.
const CRITICAL_BYTES: u64 = 4 * 1024 * 1024 * 1024;
/// Extra BAM readers past this are disk-bound.
const BAM_WORKERS_CEILING: usize = 32;

const ACQUIRE_POLL: Duration = Duration::from_millis(50);

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct WorkPlan {
    pub requested: usize,
    pub cpus: usize,
    pub usable: usize,
    pub available_bytes: Option<u64>,
    /// Concurrency *ceiling*. Live workers follow MemAvailable.
    pub bam_workers: usize,
    pub auto: bool,
}

pub fn available_memory_bytes() -> Option<u64> {
    #[cfg(target_os = "linux")]
    {
        let host = fs::read_to_string("/proc/meminfo")
            .ok()
            .and_then(|s| parse_meminfo_available(&s));
        let cgroup = cgroup_available_bytes();
        let slurm = slurm_mem_bytes_from_env();
        [host, cgroup, slurm].into_iter().flatten().min()
    }
    #[cfg(not(target_os = "linux"))]
    {
        None
    }
}

/// Parse `/proc/self/cgroup` to find the process's cgroup v2 relative path
/// (`0::/path`) and cgroup v1 memory controller path (`N:memory:/path`).
pub fn parse_proc_cgroup(text: &str) -> (Option<String>, Option<String>) {
    let mut v2: Option<String> = None;
    let mut v1_mem: Option<String> = None;
    for line in text.lines() {
        let mut parts = line.splitn(3, ':');
        let Some(hier) = parts.next() else { continue };
        let Some(ctrl) = parts.next() else { continue };
        let Some(path) = parts.next() else { continue };
        let path = path.trim();
        if hier == "0" && ctrl.is_empty() {
            v2 = Some(path.to_string());
        } else if ctrl.split(',').any(|c| c == "memory") {
            v1_mem = Some(path.to_string());
        }
    }
    (v2, v1_mem)
}

/// Build the list of cgroup directories from `root/rel` up through every
/// intermediate parent directory to `root` inclusive.
pub fn cgroup_ancestor_dirs(root: &std::path::Path, rel: Option<&str>) -> Vec<std::path::PathBuf> {
    let mut dirs: Vec<std::path::PathBuf> = Vec::new();
    if let Some(r) = rel {
        let clean = r.trim_start_matches('/');
        if !clean.is_empty() {
            let mut cur = root.join(clean);
            while cur != root {
                dirs.push(cur.clone());
                match cur.parent() {
                    Some(parent) => cur = parent.to_path_buf(),
                    None => break,
                }
            }
        }
    }
    dirs.push(root.to_path_buf());
    dirs
}

/// Read cgroup v2 (`memory.max` - effective `memory.current` excluding
/// reclaimable page cache) or cgroup v1 (`memory.limit_in_bytes` - effective
/// `memory.usage_in_bytes` excluding page cache) walking every ancestor from
/// the process's cgroup up to the root cgroup and taking the tightest limit.
#[cfg(target_os = "linux")]
fn cgroup_available_bytes() -> Option<u64> {
    let (v2_rel, v1_rel) = fs::read_to_string("/proc/self/cgroup")
        .ok()
        .map(|s| parse_proc_cgroup(&s))
        .unwrap_or((None, None));

    let v2_dirs = cgroup_ancestor_dirs(std::path::Path::new("/sys/fs/cgroup"), v2_rel.as_deref());
    let mut best: Option<u64> = None;
    for dir in v2_dirs {
        if let (Ok(max_s), Ok(cur_s)) = (
            fs::read_to_string(dir.join("memory.max")),
            fs::read_to_string(dir.join("memory.current")),
        ) {
            let stat_s = fs::read_to_string(dir.join("memory.stat")).ok();
            if let Some(avail) = parse_cgroup_v2_available(&max_s, &cur_s, stat_s.as_deref()) {
                best = Some(best.map_or(avail, |b| b.min(avail)));
            }
        }
    }
    if best.is_some() {
        return best;
    }

    let v1_dirs = cgroup_ancestor_dirs(
        std::path::Path::new("/sys/fs/cgroup/memory"),
        v1_rel.as_deref(),
    );
    for dir in v1_dirs {
        if let (Ok(lim_s), Ok(use_s)) = (
            fs::read_to_string(dir.join("memory.limit_in_bytes")),
            fs::read_to_string(dir.join("memory.usage_in_bytes")),
        ) {
            let stat_s = fs::read_to_string(dir.join("memory.stat")).ok();
            if let Some(avail) = parse_cgroup_v1_available(&lim_s, &use_s, stat_s.as_deref()) {
                best = Some(best.map_or(avail, |b| b.min(avail)));
            }
        }
    }
    best
}

fn stat_field(stat_text: &str, key: &str) -> Option<u64> {
    for line in stat_text.lines() {
        let mut parts = line.split_whitespace();
        if parts.next() == Some(key) {
            return parts.next().and_then(|v| v.parse::<u64>().ok());
        }
    }
    None
}

pub fn parse_cgroup_v2_available(
    max_text: &str,
    current_text: &str,
    stat_text: Option<&str>,
) -> Option<u64> {
    let max_s = max_text.trim();
    if max_s.is_empty() || max_s == "max" {
        return None;
    }
    let max_b: u64 = max_s.parse().ok()?;
    let cur_b: u64 = current_text.trim().parse().ok()?;
    // Subtract reclaimable file page cache so scanning large BAMs does not
    // falsely appear as OOM pressure.
    let cache_b = stat_text
        .and_then(|s| stat_field(s, "inactive_file").or_else(|| stat_field(s, "file")))
        .unwrap_or(0);
    let effective_used = cur_b.saturating_sub(cache_b);
    Some(max_b.saturating_sub(effective_used))
}

pub fn parse_cgroup_v1_available(
    limit_text: &str,
    usage_text: &str,
    stat_text: Option<&str>,
) -> Option<u64> {
    let lim_b: u64 = limit_text.trim().parse().ok()?;
    // cgroup v1 uses a huge sentinel (~PAGE_ALIGN(LONG_MAX), > 1 EiB) for unlimited.
    if lim_b >= (1u64 << 60) {
        return None;
    }
    let use_b: u64 = usage_text.trim().parse().ok()?;
    let cache_b = stat_text
        .and_then(|s| stat_field(s, "total_inactive_file").or_else(|| stat_field(s, "total_cache")).or_else(|| stat_field(s, "cache")))
        .unwrap_or(0);
    let effective_used = use_b.saturating_sub(cache_b);
    Some(lim_b.saturating_sub(effective_used))
}

#[cfg(target_os = "linux")]
fn self_rss_bytes() -> u64 {
    fs::read_to_string("/proc/self/status")
        .ok()
        .and_then(|s| parse_proc_status_rss(&s))
        .unwrap_or(0)
}

pub fn parse_proc_status_rss(text: &str) -> Option<u64> {
    for line in text.lines() {
        if let Some(rest) = line.strip_prefix("VmRSS:") {
            let kb: u64 = rest.split_whitespace().next()?.parse().ok()?;
            return Some(kb.saturating_mul(1024));
        }
    }
    None
}

#[cfg(target_os = "linux")]
fn slurm_mem_bytes_from_env() -> Option<u64> {
    let limit = parse_slurm_mem_bytes(
        std::env::var("SLURM_MEM_PER_NODE").ok().as_deref(),
        std::env::var("SLURM_MEM_PER_CPU").ok().as_deref(),
        std::env::var("SLURM_CPUS_PER_TASK").ok().as_deref(),
    )?;
    Some(limit.saturating_sub(self_rss_bytes()))
}

pub fn parse_slurm_mem_bytes(
    mem_per_node_mb: Option<&str>,
    mem_per_cpu_mb: Option<&str>,
    cpus_per_task: Option<&str>,
) -> Option<u64> {
    const MIB: u64 = 1024 * 1024;
    if let Some(s) = mem_per_node_mb {
        if let Ok(mb) = s.trim().parse::<u64>() {
            if mb > 0 {
                return Some(mb.saturating_mul(MIB));
            }
        }
    }
    if let Some(s) = mem_per_cpu_mb {
        if let Ok(mb) = s.trim().parse::<u64>() {
            if mb > 0 {
                let cpus = cpus_per_task
                    .and_then(|c| c.trim().parse::<u64>().ok())
                    .filter(|&c| c > 0)
                    .unwrap_or(1);
                return Some(mb.saturating_mul(cpus).saturating_mul(MIB));
            }
        }
    }
    None
}

pub fn parse_meminfo_available(text: &str) -> Option<u64> {
    let mut mem_available_kb: Option<u64> = None;
    let mut mem_free_kb: Option<u64> = None;
    let mut buffers_kb: u64 = 0;
    let mut cached_kb: u64 = 0;

    for line in text.lines() {
        let mut parts = line.split_whitespace();
        let Some(key) = parts.next() else {
            continue;
        };
        let Some(val) = parts.next().and_then(|s| s.parse::<u64>().ok()) else {
            continue;
        };
        match key {
            "MemAvailable:" => mem_available_kb = Some(val),
            "MemFree:" => mem_free_kb = Some(val),
            "Buffers:" => buffers_kb = val,
            "Cached:" => cached_kb = val,
            _ => {}
        }
    }

    let kb = mem_available_kb.or_else(|| {
        mem_free_kb.map(|free| free.saturating_add(buffers_kb).saturating_add(cached_kb))
    })?;
    Some(kb.saturating_mul(1024))
}

pub fn cpu_count() -> Option<usize> {
    thread::available_parallelism().ok().map(|n| n.get())
}

/// Leave one core for OS / the shell on anything that is not a tiny box.
pub fn usable_cpus(cpus: usize) -> usize {
    if cpus >= 4 {
        cpus - 1
    } else {
        cpus.max(1)
    }
}

/// Sample-parallel BAM workers from usable cores. Half the box: each worker
/// is one full BAM scan, not a CPU-bound inner loop.
pub fn auto_bam_from_cpu(usable: usize) -> usize {
    let n = match usable {
        0 | 1 => 1,
        2 | 3 => usable,
        _ => (usable / 2).max(2),
    };
    n.clamp(1, BAM_WORKERS_CEILING)
}

/// Ceiling only. `0` = CPU auto. Memory does not shrink the ceiling.
pub fn resolve_work_plan(
    requested: usize,
    cpu_limit: Option<usize>,
    available_bytes: Option<u64>,
    n_samples: usize,
) -> WorkPlan {
    let cpus = cpu_limit.filter(|n| *n > 0).unwrap_or(1);
    let usable = usable_cpus(cpus);
    let sample_cap = n_samples.max(1);
    let auto = requested == 0;
    let bam_workers = if auto {
        auto_bam_from_cpu(usable).min(sample_cap).max(1)
    } else {
        requested.max(1).min(sample_cap)
    };
    WorkPlan {
        requested,
        cpus,
        usable,
        available_bytes,
        bam_workers,
        auto,
    }
}

/// How many BAM workers are safe *right now*.
pub fn target_nproc_now(max_cap: usize, inflight: usize, available: Option<u64>) -> usize {
    let max_cap = max_cap.max(1);
    let Some(avail) = available else {
        return max_cap;
    };
    if avail < CRITICAL_BYTES {
        return inflight.max(1).min(max_cap);
    }
    let our_est = (inflight as u64).saturating_mul(BAM_WORKER_BYTES);
    let effective = avail.saturating_add(our_est);
    let usable = effective.saturating_sub(RESERVE_BYTES);
    let budget = (usable / BAM_WORKER_BYTES) as usize;
    budget.max(1).min(max_cap)
}

/// Runtime gate: at most `max_cap` BAM workers, shrinking under memory pressure.
pub struct AdaptiveLimiter {
    max_cap: usize,
    inflight: AtomicUsize,
}

/// RAII slot: release concurrency on drop.
pub struct AdaptiveSlot<'a> {
    lim: &'a AdaptiveLimiter,
}

impl Drop for AdaptiveSlot<'_> {
    fn drop(&mut self) {
        self.lim.release();
    }
}

impl AdaptiveLimiter {
    pub fn new(max_cap: usize) -> Self {
        Self {
            max_cap: max_cap.max(1),
            inflight: AtomicUsize::new(0),
        }
    }

    pub fn acquire(&self) -> AdaptiveSlot<'_> {
        loop {
            let avail = available_memory_bytes();
            let cur = self.inflight.load(Ordering::Acquire);
            let target = target_nproc_now(self.max_cap, cur, avail);
            if cur < target {
                if self
                    .inflight
                    .compare_exchange(cur, cur + 1, Ordering::AcqRel, Ordering::Acquire)
                    .is_ok()
                {
                    return AdaptiveSlot { lim: self };
                }
                continue;
            }
            thread::sleep(ACQUIRE_POLL);
        }
    }

    fn release(&self) {
        let prev = self.inflight.fetch_sub(1, Ordering::AcqRel);
        debug_assert!(prev > 0, "AdaptiveLimiter release without acquire");
    }
}

/// Ceiling for this call, then live limiter. Re-probes CPU each time.
pub fn bam_worker_cap(requested: usize, n_samples: usize) -> usize {
    resolve_work_plan(requested, cpu_count(), available_memory_bytes(), n_samples).bam_workers
}

/// Run `n` sample jobs under the live limiter. `work(i)` runs on sample index `i`.
pub fn run_bam_jobs<T, F>(requested: usize, n: usize, work: F) -> Result<Vec<T>>
where
    T: Send,
    F: Fn(usize) -> Result<T> + Sync,
{
    if n == 0 {
        return Ok(Vec::new());
    }
    let cap = bam_worker_cap(requested, n);
    let limiter = AdaptiveLimiter::new(cap);
    let next_idx = AtomicUsize::new(0);
    let aborted = AtomicBool::new(false);
    let out: Mutex<Vec<Option<T>>> = Mutex::new((0..n).map(|_| None).collect());
    let first_err: Mutex<Option<CoreError>> = Mutex::new(None);

    let n_threads = cap.min(n).max(1);
    std::thread::scope(|scope| {
        let handles: Vec<_> = (0..n_threads)
            .map(|_| {
                let work = &work;
                let limiter = &limiter;
                let next_idx = &next_idx;
                let aborted = &aborted;
                let out = &out;
                let first_err = &first_err;
                scope.spawn(move || {
                    loop {
                        if aborted.load(Ordering::Acquire) {
                            break;
                        }
                        let i = next_idx.fetch_add(1, Ordering::AcqRel);
                        if i >= n {
                            break;
                        }
                        let _slot = limiter.acquire();
                        if aborted.load(Ordering::Acquire) {
                            break;
                        }
                        match work(i) {
                            Ok(v) => {
                                let mut guard = out.lock().unwrap();
                                guard[i] = Some(v);
                            }
                            Err(e) => {
                                aborted.store(true, Ordering::Release);
                                let mut err_guard = first_err.lock().unwrap();
                                if err_guard.is_none() {
                                    *err_guard = Some(e);
                                }
                                break;
                            }
                        }
                    }
                })
            })
            .collect();
        for h in handles {
            if h.join().is_err() {
                aborted.store(true, Ordering::Release);
                let mut err_guard = first_err.lock().unwrap();
                if err_guard.is_none() {
                    *err_guard = Some(CoreError::fail("BAM worker panicked"));
                }
            }
        }
    });

    if let Some(e) = first_err.into_inner().unwrap() {
        return Err(e);
    }
    Ok(out
        .into_inner()
        .unwrap()
        .into_iter()
        .map(|x| x.expect("worker slot filled"))
        .collect())
}

#[cfg(test)]
mod tests {
    use super::*;

    const GIB: u64 = 1024 * 1024 * 1024;

    #[test]
    fn parse_memavailable() {
        let sample = "\
MemTotal:       32768000 kB
MemFree:         1000000 kB
MemAvailable:   20000000 kB
Buffers:          500000 kB
Cached:          4000000 kB
";
        assert_eq!(parse_meminfo_available(sample), Some(20_000_000 * 1024));
    }

    #[test]
    fn parse_fallback_without_memavailable() {
        let sample = "\
MemTotal:       32768000 kB
MemFree:         2000000 kB
Buffers:          500000 kB
Cached:          1500000 kB
";
        assert_eq!(parse_meminfo_available(sample), Some(4_000_000 * 1024));
    }

    #[test]
    fn usable_leaves_one_core_from_four() {
        assert_eq!(usable_cpus(1), 1);
        assert_eq!(usable_cpus(2), 2);
        assert_eq!(usable_cpus(3), 3);
        assert_eq!(usable_cpus(4), 3);
        assert_eq!(usable_cpus(8), 7);
        assert_eq!(usable_cpus(64), 63);
    }

    #[test]
    fn bam_workers_scale_with_machine() {
        assert_eq!(auto_bam_from_cpu(1), 1);
        assert_eq!(auto_bam_from_cpu(2), 2);
        assert_eq!(auto_bam_from_cpu(3), 3);
        assert_eq!(auto_bam_from_cpu(7), 3);
        assert_eq!(auto_bam_from_cpu(15), 7);
        assert_eq!(auto_bam_from_cpu(31), 15);
        assert_eq!(auto_bam_from_cpu(63), 31);
        assert_eq!(auto_bam_from_cpu(127), 32);
    }

    #[test]
    fn auto_ceiling_is_cpu_not_memory() {
        let tight = resolve_work_plan(0, Some(16), Some(6 * GIB), 8);
        assert!(tight.auto);
        assert_eq!(tight.usable, 15);
        assert_eq!(tight.bam_workers, 7);
        let fat = resolve_work_plan(0, Some(64), Some(256 * GIB), 24);
        assert_eq!(fat.bam_workers, 24);
        let io_cap = resolve_work_plan(0, Some(128), Some(512 * GIB), 48);
        assert_eq!(io_cap.bam_workers, 32);
    }

    #[test]
    fn explicit_n_is_ceiling() {
        let p = resolve_work_plan(6, Some(4), Some(4 * GIB), 8);
        assert!(!p.auto);
        assert_eq!(p.bam_workers, 6);
    }

    #[test]
    fn workers_never_exceed_sample_count() {
        let p = resolve_work_plan(0, Some(32), Some(128 * GIB), 2);
        assert_eq!(p.bam_workers, 2);
    }

    #[test]
    fn live_target_shrinks_when_ram_is_tight() {
        assert_eq!(target_nproc_now(8, 0, Some(6 * GIB)), 1);
        assert_eq!(target_nproc_now(8, 0, Some(20 * GIB)), 8);
        assert_eq!(target_nproc_now(8, 3, Some(3 * GIB)), 3);
        assert_eq!(target_nproc_now(8, 0, None), 8);
    }

    #[test]
    fn limiter_runs_all_jobs() {
        let out = run_bam_jobs(2, 5, |i| Ok(i * 10)).unwrap();
        assert_eq!(out, vec![0, 10, 20, 30, 40]);
    }

    #[test]
    fn cgroup_and_slurm_parsers() {
        assert_eq!(parse_cgroup_v2_available("max\n", "100\n", None), None);
        assert_eq!(
            parse_cgroup_v2_available("8589934592\n", "2147483648\n", None),
            Some(6 * GIB)
        );
        // File cache (inactive_file) is subtracted from memory.current.
        assert_eq!(
            parse_cgroup_v2_available(
                "8589934592\n",
                "6442450944\n",
                Some("anon 2147483648\ninactive_file 4294967296\n"),
            ),
            Some(6 * GIB)
        );
        assert_eq!(
            parse_cgroup_v1_available("9223372036854771712\n", "1000\n", None),
            None
        );
        assert_eq!(
            parse_cgroup_v1_available(
                "4294967296\n",
                "3221225472\n",
                Some("total_inactive_file 2147483648\n"),
            ),
            Some(3 * GIB)
        );
        let (v2, v1) = parse_proc_cgroup("0::/system.slice/slurmstepd.scope/job_123/step_0\n");
        assert_eq!(
            v2.as_deref(),
            Some("/system.slice/slurmstepd.scope/job_123/step_0")
        );
        assert_eq!(v1, None);
        let dirs = cgroup_ancestor_dirs(std::path::Path::new("/sys/fs/cgroup"), v2.as_deref());
        assert_eq!(
            dirs,
            vec![
                std::path::PathBuf::from("/sys/fs/cgroup/system.slice/slurmstepd.scope/job_123/step_0"),
                std::path::PathBuf::from("/sys/fs/cgroup/system.slice/slurmstepd.scope/job_123"),
                std::path::PathBuf::from("/sys/fs/cgroup/system.slice/slurmstepd.scope"),
                std::path::PathBuf::from("/sys/fs/cgroup/system.slice"),
                std::path::PathBuf::from("/sys/fs/cgroup"),
            ]
        );
        assert_eq!(
            parse_proc_status_rss("Name:\tpython\nVmRSS:\t   1048576 kB\n"),
            Some(GIB)
        );
        assert_eq!(
            parse_slurm_mem_bytes(Some("8192"), None, None),
            Some(8 * GIB)
        );
        assert_eq!(
            parse_slurm_mem_bytes(None, Some("2048"), Some("4")),
            Some(8 * GIB)
        );
        assert_eq!(parse_slurm_mem_bytes(None, None, None), None);
    }
}
