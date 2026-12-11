//! Target genotypes and their alignment to the reference: allele swaps, strand flips,
//! A/T and C/G ambiguity, REF mismatches and sites missing from the reference.

use crate::panel::RefPanel;
use crate::vcf::{RawRecord, ABSENT, MISSING};
use anyhow::{bail, Result};
use std::collections::HashMap;
use std::io::Write;

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum SiteStatus {
    /// REF/ALT as in the reference.
    Match,
    /// REF and ALT exchanged.
    Swapped,
    /// Alleles on the opposite strand.
    StrandFlip,
    /// Opposite strand and exchanged.
    StrandFlipSwapped,
    /// A/T or C/G SNP: strand cannot be told from the alleles; used as given.
    Ambiguous,
    /// Monomorphic target record (ALT `.`), REF matches.
    MonomorphicMatch,
    /// A/T or C/G SNP written the other way round from the reference: a swap and a strand
    /// flip fit equally well, so the site is not used.
    AmbiguousUnresolved,
    /// Position is in the reference but no allele pairing fits.
    AlleleMismatch,
    /// Position not in the reference.
    NotInReference,
    /// A second target record for an already-matched reference marker.
    Duplicate,
}

impl SiteStatus {
    pub fn name(self) -> &'static str {
        match self {
            SiteStatus::Match => "match",
            SiteStatus::Swapped => "swapped",
            SiteStatus::StrandFlip => "strand_flip",
            SiteStatus::StrandFlipSwapped => "strand_flip_swapped",
            SiteStatus::Ambiguous => "ambiguous_AT_CG",
            SiteStatus::MonomorphicMatch => "monomorphic_match",
            SiteStatus::AmbiguousUnresolved => "ambiguous_unresolved",
            SiteStatus::AlleleMismatch => "allele_mismatch",
            SiteStatus::NotInReference => "not_in_reference",
            SiteStatus::Duplicate => "duplicate",
        }
    }
}

#[derive(Clone, Debug)]
pub struct AlignPolicy {
    pub fix_swaps: bool,
    pub fix_strand: bool,
    pub drop_ambiguous: bool,
}

impl Default for AlignPolicy {
    fn default() -> Self {
        AlignPolicy { fix_swaps: true, fix_strand: true, drop_ambiguous: false }
    }
}

#[derive(Clone, Debug)]
pub struct SiteReport {
    pub chrom: String,
    pub pos: u32,
    pub id: String,
    pub ref_allele: String,
    pub alt: String,
    pub status: SiteStatus,
    pub used: bool,
    pub ref_marker: Option<usize>,
    pub target_af: f64,
    pub ref_af: f64,
}

/// Target genotypes at reference markers.
#[derive(Clone, Debug)]
pub struct Target {
    pub samples: Vec<String>,
    pub ploidy: Vec<u8>,
    /// Reference marker index of each typed marker, increasing.
    pub markers: Vec<usize>,
    /// `gt[t * 2 * n_samples + 2 * s + k]`: allele 0/1, [`MISSING`], or [`ABSENT`].
    pub gt: Vec<u8>,
    /// Whether every non-missing diploid genotype was given phased.
    pub all_phased: bool,
    pub chrom: String,
}

impl Target {
    pub fn n_samples(&self) -> usize {
        self.samples.len()
    }
    pub fn n_markers(&self) -> usize {
        self.markers.len()
    }
    pub fn n_haps(&self) -> usize {
        2 * self.samples.len()
    }
    #[inline]
    pub fn allele(&self, t: usize, h: usize) -> u8 {
        self.gt[t * 2 * self.samples.len() + h]
    }
}

fn complement(a: &str) -> Option<String> {
    a.chars()
        .map(|c| match c.to_ascii_uppercase() {
            'A' => Some('T'),
            'T' => Some('A'),
            'C' => Some('G'),
            'G' => Some('C'),
            _ => None,
        })
        .collect()
}

fn is_ambiguous(r: &str, a: &str) -> bool {
    matches!((r, a), ("A", "T") | ("T", "A") | ("C", "G") | ("G", "C"))
}

/// Classify one biallelic target site against one reference marker's alleles.
pub fn classify(tr: &str, ta: &str, rr: &str, ra: &str) -> Option<SiteStatus> {
    let snp = tr.len() == 1 && ta.len() == 1;
    if snp && is_ambiguous(tr, ta) {
        if tr == rr && ta == ra {
            return Some(SiteStatus::Ambiguous);
        }
        if tr == ra && ta == rr {
            return Some(SiteStatus::AmbiguousUnresolved);
        }
        return None;
    }
    if tr == rr && ta == ra {
        return Some(SiteStatus::Match);
    }
    if tr == ra && ta == rr {
        return Some(SiteStatus::Swapped);
    }
    if snp {
        let (ct, ca) = (complement(tr)?, complement(ta)?);
        if ct == rr && ca == ra {
            return Some(SiteStatus::StrandFlip);
        }
        if ct == ra && ca == rr {
            return Some(SiteStatus::StrandFlipSwapped);
        }
    }
    None
}

pub struct AlignResult {
    pub target: Target,
    pub reports: Vec<SiteReport>,
    pub counts: HashMap<SiteStatus, usize>,
}

/// Match target records to the reference and build the typed genotype matrix.
pub fn align(records: &[RawRecord], samples: Vec<String>, panel: &RefPanel, policy: &AlignPolicy) -> Result<AlignResult> {
    let ns = samples.len();
    let mut by_pos: HashMap<u32, Vec<usize>> = HashMap::new();
    for (i, m) in panel.markers.iter().enumerate() {
        by_pos.entry(m.pos).or_default().push(i);
    }
    let alt_counts = panel.alt_counts();
    let ref_af = |m: usize| alt_counts[m] as f64 / panel.n_haps.max(1) as f64;
    let mut ploidy: Vec<u8> = vec![0; ns];
    let mut used: HashMap<usize, Vec<u8>> = HashMap::new();
    let mut reports = Vec::new();
    let mut all_phased = true;
    for r in records {
        for s in 0..ns {
            if ploidy[s] == 0 && r.gt[2 * s] != MISSING {
                ploidy[s] = if r.gt[2 * s + 1] == ABSENT { 1 } else { 2 };
            }
        }
        let alts: Vec<String> = if r.alts.is_empty() { vec![".".to_string()] } else { r.alts.clone() };
        for (ai, alt) in alts.iter().enumerate() {
            let code = (ai + 1) as u8;
            // split to biallelic codes 0/1/missing
            let mut g: Vec<u8> = r
                .gt
                .iter()
                .map(|&a| match a {
                    MISSING => MISSING,
                    ABSENT => ABSENT,
                    x if x == code => 1,
                    _ => 0,
                })
                .collect();
            let (mut n_alt, mut n_obs) = (0usize, 0usize);
            for &a in &g {
                if a <= 1 {
                    n_obs += 1;
                    n_alt += a as usize;
                }
            }
            let target_af = if n_obs > 0 { n_alt as f64 / n_obs as f64 } else { f64::NAN };
            let cands = by_pos.get(&r.pos);
            let mut best: Option<(usize, SiteStatus)> = None;
            if let Some(cs) = cands {
                for &m in cs {
                    let mk = &panel.markers[m];
                    let st = if alt == "." {
                        if r.ref_allele == mk.ref_allele {
                            Some(SiteStatus::MonomorphicMatch)
                        } else if r.ref_allele == mk.alt {
                            Some(SiteStatus::Swapped)
                        } else {
                            None
                        }
                    } else {
                        classify(&r.ref_allele, alt, &mk.ref_allele, &mk.alt)
                    };
                    if let Some(st) = st {
                        // prefer exact matches over fixes
                        if best.is_none_or(|(_, b)| st < b) {
                            best = Some((m, st));
                        }
                    }
                }
            }
            let (status, m) = match (best, cands) {
                (Some((m, st)), _) => (st, Some(m)),
                (None, Some(_)) => (SiteStatus::AlleleMismatch, None),
                (None, None) => (SiteStatus::NotInReference, None),
            };
            let mut status = status;
            let usable = match status {
                SiteStatus::Match | SiteStatus::MonomorphicMatch | SiteStatus::StrandFlip => {
                    status != SiteStatus::StrandFlip || policy.fix_strand
                }
                SiteStatus::Swapped => policy.fix_swaps,
                SiteStatus::StrandFlipSwapped => policy.fix_swaps && policy.fix_strand,
                SiteStatus::Ambiguous => !policy.drop_ambiguous,
                _ => false,
            };
            let mut use_it = usable;
            if use_it {
                let m = m.unwrap();
                if used.contains_key(&m) {
                    status = SiteStatus::Duplicate;
                    use_it = false;
                } else {
                    if matches!(status, SiteStatus::Swapped | SiteStatus::StrandFlipSwapped) {
                        for a in g.iter_mut() {
                            if *a <= 1 {
                                *a ^= 1;
                            }
                        }
                    }
                    for s in 0..ns {
                        if g[2 * s + 1] != ABSENT && g[2 * s] != MISSING && g[2 * s] != g[2 * s + 1] && !r.phased[s] {
                            all_phased = false;
                        }
                    }
                    used.insert(m, std::mem::take(&mut g));
                }
            }
            let taf = if matches!(status, SiteStatus::Swapped | SiteStatus::StrandFlipSwapped) {
                1.0 - target_af
            } else {
                target_af
            };
            reports.push(SiteReport {
                chrom: r.chrom.clone(),
                pos: r.pos,
                id: r.id.clone(),
                ref_allele: r.ref_allele.clone(),
                alt: alt.clone(),
                status,
                used: use_it,
                ref_marker: m,
                target_af: taf,
                ref_af: m.map(ref_af).unwrap_or(f64::NAN),
            });
        }
    }
    let mut markers: Vec<usize> = used.keys().copied().collect();
    markers.sort_unstable();
    let mut gt = Vec::with_capacity(markers.len() * 2 * ns);
    for s in 0..ns {
        if ploidy[s] == 0 {
            ploidy[s] = 2;
        }
    }
    for &m in &markers {
        let g = &used[&m];
        for s in 0..ns {
            let (a, mut b) = (g[2 * s], g[2 * s + 1]);
            if ploidy[s] == 1 {
                b = ABSENT;
            } else if b == ABSENT {
                bail!("sample {} is haploid at {}:{} but diploid elsewhere", samples[s], panel.chrom, panel.markers[m].pos);
            }
            gt.push(a);
            gt.push(b);
        }
    }
    let mut counts = HashMap::new();
    for r in &reports {
        *counts.entry(r.status).or_insert(0) += 1;
    }
    let chrom = panel.chrom.clone();
    Ok(AlignResult { target: Target { samples, ploidy, markers, gt, all_phased, chrom }, reports, counts })
}

pub fn write_report(path: &str, reports: &[SiteReport]) -> Result<()> {
    let mut w = std::io::BufWriter::new(std::fs::File::create(path)?);
    writeln!(w, "chrom\tpos\tid\tref\talt\tstatus\tused\ttarget_alt_af\tref_alt_af")?;
    for r in reports {
        writeln!(
            w,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            r.chrom,
            r.pos,
            r.id,
            r.ref_allele,
            r.alt,
            r.status.name(),
            if r.used { "yes" } else { "no" },
            if r.target_af.is_nan() { ".".into() } else { format!("{:.4}", r.target_af) },
            if r.ref_af.is_nan() { ".".into() } else { format!("{:.4}", r.ref_af) },
        )?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn classification() {
        assert_eq!(classify("A", "G", "A", "G"), Some(SiteStatus::Match));
        assert_eq!(classify("G", "A", "A", "G"), Some(SiteStatus::Swapped));
        assert_eq!(classify("T", "C", "A", "G"), Some(SiteStatus::StrandFlip));
        assert_eq!(classify("C", "T", "A", "G"), Some(SiteStatus::StrandFlipSwapped));
        assert_eq!(classify("A", "T", "A", "T"), Some(SiteStatus::Ambiguous));
        assert_eq!(classify("T", "A", "A", "T"), Some(SiteStatus::AmbiguousUnresolved));
        assert_eq!(classify("A", "C", "A", "G"), None);
        assert_eq!(classify("AT", "A", "AT", "A"), Some(SiteStatus::Match));
        assert_eq!(classify("A", "AT", "AT", "A"), Some(SiteStatus::Swapped));
        assert_eq!(classify("TA", "T", "AT", "A"), None);
    }
}
