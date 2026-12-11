//! Accuracy evaluation: leave-fold-out of reference samples, masking of typed sites, and
//! scoring of any imputed VCF (rimpute's or Beagle's) against true genotypes.

use crate::log;
use crate::panel::RefPanel;
use crate::target::Target;
use crate::vcf::{VcfReader, MISSING};
use anyhow::{bail, Result};
use std::collections::HashMap;
use std::io::Write;

pub const DEFAULT_BINS: &[f64] = &[0.0, 0.001, 0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.5];

/// Per-marker sums of dosage `d` against true allele count `t`.
#[derive(Clone, Copy, Default, Debug)]
pub struct MarkerStats {
    pub n: f64,
    pub sd: f64,
    pub st: f64,
    pub sdd: f64,
    pub stt: f64,
    pub sdt: f64,
    pub concordant: f64,
}

impl MarkerStats {
    #[inline]
    pub fn add(&mut self, d: f64, t: f64, called: u8) {
        self.n += 1.0;
        self.sd += d;
        self.st += t;
        self.sdd += d * d;
        self.stt += t * t;
        self.sdt += d * t;
        if called as f64 == t {
            self.concordant += 1.0;
        }
    }
    pub fn merge(&mut self, o: &MarkerStats) {
        self.n += o.n;
        self.sd += o.sd;
        self.st += o.st;
        self.sdd += o.sdd;
        self.stt += o.stt;
        self.sdt += o.sdt;
        self.concordant += o.concordant;
    }
    /// Squared Pearson correlation of dosage and truth; `None` if truth is constant.
    pub fn r2(&self) -> Option<f64> {
        if self.n < 2.0 {
            return None;
        }
        let vt = self.stt - self.st * self.st / self.n;
        if vt <= 1e-12 {
            return None;
        }
        let vd = self.sdd - self.sd * self.sd / self.n;
        if vd <= 1e-12 {
            return Some(0.0);
        }
        let c = self.sdt - self.sd * self.st / self.n;
        Some((c * c / (vd * vt)).clamp(0.0, 1.0))
    }
}

/// Accumulates statistics for a set of evaluated markers.
pub struct Scorer {
    pub stats: Vec<MarkerStats>,
    /// Truth ALT frequency per marker over the evaluated samples (for MAF bins).
    pub truth_af: Vec<f64>,
    pub include: Vec<bool>,
}

#[derive(Clone, Debug, serde::Serialize)]
pub struct BinRow {
    pub maf_lo: f64,
    pub maf_hi: f64,
    pub markers: usize,
    pub mean_r2: f64,
    pub aggregate_r2: f64,
    pub concordance: f64,
    pub genotypes: f64,
}

impl Scorer {
    pub fn new(n_markers: usize) -> Scorer {
        Scorer { stats: vec![MarkerStats::default(); n_markers], truth_af: vec![0.0; n_markers], include: vec![false; n_markers] }
    }

    pub fn bins(&self, edges: &[f64]) -> Vec<BinRow> {
        let nb = edges.len() - 1;
        let mut rows: Vec<BinRow> = (0..nb)
            .map(|i| BinRow { maf_lo: edges[i], maf_hi: edges[i + 1], markers: 0, mean_r2: 0.0, aggregate_r2: 0.0, concordance: 0.0, genotypes: 0.0 })
            .collect();
        let mut pooled = vec![MarkerStats::default(); nb];
        for (j, s) in self.stats.iter().enumerate() {
            if !self.include[j] || s.n == 0.0 {
                continue;
            }
            let af = self.truth_af[j];
            let maf = af.min(1.0 - af);
            if maf <= 0.0 {
                continue;
            }
            let Some(r2) = s.r2() else { continue };
            let b = match edges.windows(2).position(|w| maf > w[0] && maf <= w[1]) {
                Some(b) => b,
                None => continue,
            };
            rows[b].markers += 1;
            rows[b].mean_r2 += r2;
            rows[b].concordance += s.concordant;
            rows[b].genotypes += s.n;
            pooled[b].merge(s);
        }
        for (b, row) in rows.iter_mut().enumerate() {
            if row.markers > 0 {
                row.mean_r2 /= row.markers as f64;
                row.concordance /= row.genotypes;
                row.aggregate_r2 = pooled[b].r2().unwrap_or(f64::NAN);
            } else {
                row.mean_r2 = f64::NAN;
                row.concordance = f64::NAN;
                row.aggregate_r2 = f64::NAN;
            }
        }
        rows
    }
}

pub fn write_bins(path: &str, rows: &[BinRow], label: &str) -> Result<()> {
    let mut w = std::io::BufWriter::new(std::fs::File::create(path)?);
    writeln!(w, "tool\tmaf_lo\tmaf_hi\tmarkers\tmean_r2\taggregate_r2\tconcordance\tgenotypes")?;
    for r in rows {
        writeln!(
            w,
            "{label}\t{}\t{}\t{}\t{:.4}\t{:.4}\t{:.4}\t{}",
            r.maf_lo, r.maf_hi, r.markers, r.mean_r2, r.aggregate_r2, r.concordance, r.genotypes
        )?;
    }
    Ok(())
}

pub fn print_bins(rows: &[BinRow], label: &str) {
    eprintln!("{label}: dosage r² by minor allele frequency (truth MAF over evaluated samples)");
    eprintln!("  {:>15} {:>9} {:>8} {:>8} {:>8}", "MAF", "markers", "mean_r2", "agg_r2", "concord");
    for r in rows {
        eprintln!(
            "  {:>15} {:>9} {:>8.4} {:>8.4} {:>8.4}",
            format!("({},{}]", r.maf_lo, r.maf_hi),
            r.markers,
            r.mean_r2,
            r.aggregate_r2,
            r.concordance
        );
    }
}

/// Truth ALT frequencies over `haps` of the panel.
pub fn truth_af(panel: &RefPanel, haps: &[usize]) -> Vec<f64> {
    let mut out = vec![0.0; panel.n_markers()];
    let mut seq_cnt = Vec::new();
    for b in &panel.blocks {
        seq_cnt.clear();
        seq_cnt.resize(b.n_seqs, 0u32);
        for &h in haps {
            seq_cnt[b.hap2seq[h] as usize] += 1;
        }
        for j in 0..b.n_markers {
            let (c, is_ref) = b.carriers(j);
            let x: u32 = c.iter().map(|&s| seq_cnt[s as usize]).sum();
            let alt = if is_ref { haps.len() as u32 - x } else { x };
            out[b.start + j] = alt as f64 / haps.len().max(1) as f64;
        }
    }
    out
}

/// Fold assignment as in the original pipeline: sorted names, fold `k` is every K-th from `k`.
pub fn make_folds(samples: &[String], k: usize) -> Vec<Vec<String>> {
    let mut s = samples.to_vec();
    s.sort();
    (0..k).map(|i| s.iter().skip(i).step_by(k).cloned().collect()).collect()
}

/// Samples of a population from a 1000 Genomes style panel file (`sample pop super_pop ...`).
pub fn samples_from_panel(path: &str, pop: &str) -> Result<Vec<String>> {
    let text = std::fs::read_to_string(path)?;
    let mut out = Vec::new();
    for line in text.lines().skip(1) {
        let t: Vec<&str> = line.split_whitespace().collect();
        if t.len() >= 3 && (t[1] == pop || t[2] == pop) {
            out.push(t[0].to_string());
        }
    }
    if out.is_empty() {
        bail!("no samples with population {pop} in {path}");
    }
    Ok(out)
}

/// Target made from reference samples' genotypes at typed markers, unphased.
pub fn target_from_panel(panel: &RefPanel, samples: &[usize], typed: &[usize], prefix: &str, seed: u64, true_phase: bool) -> Target {
        let mut rng = crate::util::Rng64::new(seed);
    let ns = samples.len();
    let mut gt = Vec::with_capacity(typed.len() * 2 * ns);
    for &m in typed {
        for &s in samples {
            let h = panel.hap_start[s] as usize;
            if panel.ploidy[s] == 1 {
                gt.push(panel.allele(h, m));
                gt.push(crate::vcf::ABSENT);
            } else {
                let (a, b) = (panel.allele(h, m), panel.allele(h + 1, m));
                // hide the true phase
                if true_phase || rng.next_bool() {
                    gt.extend([a, b]);
                } else {
                    gt.extend([b, a]);
                }
            }
        }
    }
    Target {
        samples: samples.iter().map(|&s| format!("{prefix}{}", panel.samples[s])).collect(),
        ploidy: samples.iter().map(|&s| panel.ploidy[s]).collect(),
        markers: typed.to_vec(),
        gt,
        all_phased: true_phase,
        chrom: panel.chrom.clone(),
    }
}

/// Switch error rate of phased haplotypes (`haps[t * 2n + h]`) against the panel's truth:
/// (phase changes between consecutive heterozygotes, heterozygote pairs).
fn switch_min_maf() -> f64 {
    std::env::var("RIMPUTE_SWITCH_MIN_MAF").ok().and_then(|v| v.parse().ok()).unwrap_or(0.0)
}

pub fn switch_errors(panel: &RefPanel, samples: &[usize], typed: &[usize], haps: &[u8]) -> (usize, usize) {
    let nh = 2 * samples.len();
    let (mut sw, mut pairs) = (0, 0);
    let min_maf = switch_min_maf();
    let counts = if min_maf > 0.0 { panel.alt_counts() } else { Vec::new() };
    let common = |m: usize| min_maf <= 0.0 || {
        let f = counts[m] as f64 / panel.n_haps as f64;
        f.min(1.0 - f) >= min_maf
    };
    for (si, &s) in samples.iter().enumerate() {
        if panel.ploidy[s] != 2 {
            continue;
        }
        let h = panel.hap_start[s] as usize;
        let mut last: Option<bool> = None;
        for (t, &m) in typed.iter().enumerate() {
            let (a, b) = (panel.allele(h, m), panel.allele(h + 1, m));
            if a == b || !common(m) {
                continue;
            }
            let same = haps[t * nh + 2 * si] == a;
            if let Some(l) = last {
                pairs += 1;
                if l != same {
                    sw += 1;
                }
            }
            last = Some(same);
        }
    }
    (sw, pairs)
}

/// Typed reference markers for a sites file (VCF; matched by POS, REF and ALT).
pub fn sites_to_markers(panel: &RefPanel, path: &str, threads: usize) -> Result<Vec<usize>> {
    let mut rd = VcfReader::open(path, threads, None, &|_| false)?;
    let mut want: HashMap<(u32, String, String), ()> = HashMap::new();
    while let Some(batch) = rd.next_batch()? {
        for r in batch {
            if crate::util::norm_chrom(&r.chrom) != crate::util::norm_chrom(&panel.chrom) {
                continue;
            }
            for a in &r.alts {
                want.insert((r.pos, r.ref_allele.clone(), a.clone()), ());
            }
        }
    }
    let mut out: Vec<usize> = Vec::new();
    let mut seen = std::collections::HashSet::new();
    for (i, m) in panel.markers.iter().enumerate() {
        let key = (m.pos, m.ref_allele.clone(), m.alt.clone());
        if want.contains_key(&key) && seen.insert(key) {
            out.push(i);
        }
    }
    log!("sites", requested = want.len(), in_reference = out.len());
    Ok(out)
}

/// Score imputed VCFs against the panel's genotypes for the named samples.
/// Sample names in the VCF may carry `strip_prefix`.
pub fn score_vcfs(
    panel: &RefPanel,
    files: &[String],
    exclude_markers: &[bool],
    strip_prefix: &str,
    threads: usize,
    scorer: &mut Scorer,
    typed: &[bool],
    switches: &mut (usize, usize),
) -> Result<Vec<usize>> {
    let mut by_key: HashMap<(u32, &str, &str), usize> = HashMap::new();
    for (i, m) in panel.markers.iter().enumerate() {
        by_key.insert((m.pos, &m.ref_allele, &m.alt), i);
    }
    let name_idx: HashMap<&str, usize> = panel.samples.iter().enumerate().map(|(i, s)| (s.as_str(), i)).collect();
    let mut all_samples = Vec::new();
    for f in files {
        let rd = VcfReader::open(f, threads, None, &|_| true)?;
        let map: Vec<Option<usize>> = rd
            .kept
            .iter()
            .map(|s| name_idx.get(s.strip_prefix(strip_prefix).unwrap_or(s)).copied())
            .collect();
        let missing = map.iter().filter(|x| x.is_none()).count();
        if missing > 0 {
            bail!("{f}: {missing} samples not found in the truth panel (prefix '{strip_prefix}' stripped)");
        }
        all_samples.extend(map.iter().map(|x| x.unwrap()));
        // the fast reader decodes GT only; DS is read from the text
        drop(rd);
        score_one_file(panel, f, &map, &by_key, exclude_markers, scorer, typed, switches)?;
        log!("score", file = f, samples = map.len());
    }
    Ok(all_samples)
}

fn score_one_file(
    panel: &RefPanel,
    path: &str,
    map: &[Option<usize>],
    by_key: &HashMap<(u32, &str, &str), usize>,
    exclude: &[bool],
    scorer: &mut Scorer,
    typed: &[bool],
    switches: &mut (usize, usize),
) -> Result<()> {
    let mut last: Vec<Option<bool>> = vec![None; map.len()];
    let min_maf = switch_min_maf();
    let counts = if min_maf > 0.0 { panel.alt_counts() } else { Vec::new() };
    use std::io::BufRead;
    let f = std::fs::File::open(path)?;
    let rd: Box<dyn BufRead> = if path.ends_with(".gz") {
        Box::new(std::io::BufReader::with_capacity(1 << 22, flate2::read::MultiGzDecoder::new(f)))
    } else {
        Box::new(std::io::BufReader::with_capacity(1 << 22, f))
    };
    for line in rd.lines() {
        let line = line?;
        if line.starts_with('#') {
            continue;
        }
        let mut it = line.split('\t');
        let _chrom = it.next();
        let pos: u32 = it.next().unwrap_or("0").parse()?;
        let _id = it.next();
        let r = it.next().unwrap_or("");
        let alts: Vec<&str> = it.next().unwrap_or("").split(',').collect();
        let _q = it.next();
        let _f = it.next();
        let _info = it.next();
        let format = it.next().unwrap_or("");
        let fk: Vec<&str> = format.split(':').collect();
        let (Some(gi), Some(di)) = (fk.iter().position(|&k| k == "GT"), fk.iter().position(|&k| k == "DS")) else {
            bail!("{path}: records need GT and DS");
        };
        let markers: Vec<Option<usize>> = alts.iter().map(|a| by_key.get(&(pos, r, a)).copied()).collect();
        if alts.len() == 1 {
            let common = |m: usize| min_maf <= 0.0 || {
                let f = counts[m] as f64 / panel.n_haps as f64;
                f.min(1.0 - f) >= min_maf
            };
            if let Some(m) = markers[0].filter(|&m| typed[m] && common(m)) {
                // switch errors at typed heterozygotes
                for (s, field) in line.split('\t').skip(9).enumerate() {
                    let ps = map[s].unwrap();
                    if panel.ploidy[ps] != 2 {
                        continue;
                    }
                    let h = panel.hap_start[ps] as usize;
                    let (ta, tb) = (panel.allele(h, m), panel.allele(h + 1, m));
                    if ta == tb {
                        continue;
                    }
                    let gt = field.split(':').nth(gi).unwrap_or(".");
                    let (a, b, _) = crate::vcf::parse_gt(gt.as_bytes())?;
                    if a == b || a > 1 || b > 1 {
                        continue;
                    }
                    let same = a == ta;
                    if let Some(l) = last[s] {
                        switches.1 += 1;
                        if l != same {
                            switches.0 += 1;
                        }
                    }
                    last[s] = Some(same);
                }
            }
        }
        if markers.iter().all(|m| m.is_none_or(|m| exclude[m])) {
            continue;
        }
        for (s, field) in it.enumerate() {
            let sub: Vec<&str> = field.split(':').collect();
            let ds: Vec<f64> = sub.get(di).unwrap_or(&"0").split(',').map(|x| x.parse().unwrap_or(0.0)).collect();
            let (a, b, _) = crate::vcf::parse_gt(sub.get(gi).unwrap_or(&".").as_bytes())?;
            let ps = map[s].unwrap();
            let h = panel.hap_start[ps] as usize;
            for (ai, m) in markers.iter().enumerate() {
                let Some(m) = *m else { continue };
                if exclude[m] {
                    continue;
                }
                let code = (ai + 1) as u8;
                let t = if panel.ploidy[ps] == 1 {
                    panel.allele(h, m) as f64
                } else {
                    (panel.allele(h, m) + panel.allele(h + 1, m)) as f64
                };
                let called = (a == code) as u8 + (b == code && b != MISSING) as u8;
                scorer.stats[m].add(ds.get(ai).copied().unwrap_or(0.0), t, called);
            }
        }
    }
    Ok(())
}
