//! Logging, timing, memory use, regions and small helpers.

use anyhow::{bail, Context, Result};
use std::io::BufRead;
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::OnceLock;
use std::time::Instant;

static START: OnceLock<Instant> = OnceLock::new();
static JSON_LOG: AtomicBool = AtomicBool::new(false);
static QUIET: AtomicBool = AtomicBool::new(false);

pub fn init_log(json: bool, quiet: bool) {
    START.get_or_init(Instant::now);
    JSON_LOG.store(json, Ordering::Relaxed);
    QUIET.store(quiet, Ordering::Relaxed);
}

pub fn elapsed() -> f64 {
    START.get_or_init(Instant::now).elapsed().as_secs_f64()
}

/// Structured progress line on stderr: `[rimpute  12.3s] stage key=value ...`,
/// or one JSON object per line with `--log-json`.
pub fn log_event(stage: &str, fields: &[(&str, String)]) {
    if QUIET.load(Ordering::Relaxed) {
        return;
    }
    let t = elapsed();
    if JSON_LOG.load(Ordering::Relaxed) {
        let mut m = serde_json::Map::new();
        m.insert("t".into(), serde_json::json!((t * 1000.0).round() / 1000.0));
        m.insert("stage".into(), serde_json::json!(stage));
        for (k, v) in fields {
            let val = v
                .parse::<f64>()
                .ok()
                .filter(|x| x.is_finite())
                .map(|x| serde_json::json!(x))
                .unwrap_or_else(|| serde_json::json!(v));
            m.insert((*k).into(), val);
        }
        eprintln!("{}", serde_json::Value::Object(m));
    } else {
        let mut s = format!("[rimpute {:>8.2}s] {:<10}", t, stage);
        for (k, v) in fields {
            s.push(' ');
            s.push_str(k);
            s.push('=');
            s.push_str(v);
        }
        eprintln!("{s}");
    }
}

#[macro_export]
macro_rules! log {
    ($stage:expr $(, $k:ident = $v:expr)* $(,)?) => {
        $crate::util::log_event($stage, &[$((stringify!($k), format!("{}", $v))),*])
    };
}

/// Peak resident set size of this process in bytes.
pub fn peak_rss_bytes() -> u64 {
    unsafe {
        let mut ru: libc::rusage = std::mem::zeroed();
        if libc::getrusage(libc::RUSAGE_SELF, &mut ru) != 0 {
            return 0;
        }
        let v = ru.ru_maxrss as u64;
        if cfg!(target_os = "macos") {
            v
        } else {
            v * 1024
        }
    }
}

pub fn fmt_bytes(b: u64) -> String {
    let b = b as f64;
    if b >= 1e9 {
        format!("{:.2}GB", b / 1e9)
    } else {
        format!("{:.1}MB", b / 1e6)
    }
}

/// Strip a leading `chr` so `chr22` and `22` compare equal.
pub fn norm_chrom(c: &str) -> &str {
    c.strip_prefix("chr").unwrap_or(c)
}

#[derive(Clone, Debug, PartialEq)]
pub struct Region {
    pub chrom: String,
    pub start: u32,
    pub end: u32,
}

impl Region {
    /// Parse `chr`, `chr:start-end`, `chr:start-` or `chr:pos` (1-based, inclusive).
    pub fn parse(s: &str) -> Result<Region> {
        let s = s.trim();
        let (chrom, rest) = match s.rsplit_once(':') {
            Some((c, r)) => (c, Some(r)),
            None => (s, None),
        };
        if chrom.is_empty() {
            bail!("bad region '{s}': empty chromosome");
        }
        let num = |x: &str| -> Result<u32> {
            x.replace(',', "")
                .parse::<u32>()
                .with_context(|| format!("bad region '{s}'"))
        };
        let (start, end) = match rest {
            None => (1, u32::MAX),
            Some(r) => match r.split_once('-') {
                Some((a, b)) => (
                    if a.is_empty() { 1 } else { num(a)? },
                    if b.is_empty() { u32::MAX } else { num(b)? },
                ),
                None => {
                    let p = num(r)?;
                    (p, p)
                }
            },
        };
        if start > end {
            bail!("bad region '{s}': start after end");
        }
        Ok(Region { chrom: chrom.to_string(), start, end })
    }

    pub fn contains(&self, chrom: &str, pos: u32) -> bool {
        norm_chrom(chrom) == norm_chrom(&self.chrom) && pos >= self.start && pos <= self.end
    }
}

/// Read a sample list: one ID per line (first whitespace-separated token), `#` comments skipped.
pub fn read_id_list(path: &str) -> Result<Vec<String>> {
    let f = std::fs::File::open(path).with_context(|| format!("opening sample list {path}"))?;
    let mut out = Vec::new();
    for line in std::io::BufReader::new(f).lines() {
        let line = line?;
        let t = line.trim();
        if t.is_empty() || t.starts_with('#') {
            continue;
        }
        out.push(t.split_whitespace().next().unwrap().to_string());
    }
    Ok(out)
}

/// Sample filter built from `--include-samples` / `--exclude-samples`.
#[derive(Clone, Debug, Default)]
pub struct SampleFilter {
    pub include: Option<std::collections::HashSet<String>>,
    pub exclude: std::collections::HashSet<String>,
}

impl SampleFilter {
    pub fn from_files(include: Option<&str>, exclude: Option<&str>) -> Result<Self> {
        Ok(SampleFilter {
            include: match include {
                Some(p) => Some(read_id_list(p)?.into_iter().collect()),
                None => None,
            },
            exclude: match exclude {
                Some(p) => read_id_list(p)?.into_iter().collect(),
                None => Default::default(),
            },
        })
    }
    pub fn keeps(&self, id: &str) -> bool {
        if self.exclude.contains(id) {
            return false;
        }
        match &self.include {
            Some(s) => s.contains(id),
            None => true,
        }
    }
    pub fn is_noop(&self) -> bool {
        self.include.is_none() && self.exclude.is_empty()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn regions() {
        assert_eq!(Region::parse("22").unwrap(), Region { chrom: "22".into(), start: 1, end: u32::MAX });
        assert_eq!(
            Region::parse("chr22:1,000-2000").unwrap(),
            Region { chrom: "chr22".into(), start: 1000, end: 2000 }
        );
        assert_eq!(Region::parse("22:5-").unwrap().end, u32::MAX);
        assert!(Region::parse("22:9-5").is_err());
        assert!(Region::parse("chr22:100-200").unwrap().contains("22", 150));
        assert!(!Region::parse("chr22:100-200").unwrap().contains("21", 150));
    }
}

/// Small deterministic RNG (SplitMix64); enough for phase initialisation and masking.
#[derive(Clone, Debug)]
pub struct Rng64(u64);

impl Rng64 {
    pub fn new(seed: u64) -> Rng64 {
        Rng64(seed ^ 0x9E37_79B9_7F4A_7C15)
    }
    #[inline]
    pub fn next_u64(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }
    #[inline]
    pub fn next_f64(&mut self) -> f64 {
        (self.next_u64() >> 11) as f64 / (1u64 << 53) as f64
    }
    #[inline]
    pub fn next_bool(&mut self) -> bool {
        self.next_u64() >> 63 == 1
    }
}
