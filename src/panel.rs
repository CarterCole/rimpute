//! In-memory reference panel, compressed in blocks of markers.
//!
//! Within a block of consecutive markers each reference haplotype is reduced to the index
//! of its distinct allele sequence over the block (`hap2seq`), and each marker stores the
//! sequences that carry its minority allele. This is the same idea as Beagle's bref3:
//! a 1000 Genomes chromosome shrinks by one to two orders of magnitude, an allele lookup
//! is one index plus a short search, and imputation can sum state probabilities per
//! distinct sequence rather than per haplotype.

use crate::vcf::{RawRecord, ABSENT, MISSING};
use anyhow::{bail, Result};

#[derive(Clone, Debug, PartialEq)]
pub struct Marker {
    pub pos: u32,
    pub id: String,
    pub ref_allele: String,
    pub alt: String,
}

#[derive(Clone, Debug)]
pub struct Block {
    /// First marker (index into `RefPanel::markers`).
    pub start: usize,
    pub n_markers: usize,
    pub n_seqs: usize,
    pub hap2seq: Vec<u16>,
    /// Per marker `j`, `car[car_off[j]..car_off[j+1]]` are the sorted sequence ids that
    /// carry the ALT allele, or the REF allele when `car_ref[j]` is set.
    pub car_off: Vec<u32>,
    pub car: Vec<u16>,
    pub car_ref: Vec<bool>,
}

impl Block {
    #[inline]
    pub fn carriers(&self, j: usize) -> (&[u16], bool) {
        (&self.car[self.car_off[j] as usize..self.car_off[j + 1] as usize], self.car_ref[j])
    }

    /// ALT allele (0/1) of sequence `s` at local marker `j`.
    #[inline]
    pub fn seq_allele(&self, s: u16, j: usize) -> u8 {
        let (c, is_ref) = self.carriers(j);
        let hit = c.binary_search(&s).is_ok();
        (hit ^ is_ref) as u8
    }

    /// ALT allele of every sequence at local marker `j`.
    pub fn seq_alleles(&self, j: usize, out: &mut Vec<u8>) {
        let (c, is_ref) = self.carriers(j);
        out.clear();
        out.resize(self.n_seqs, is_ref as u8);
        for &s in c {
            out[s as usize] = (!is_ref) as u8;
        }
    }
}

#[derive(Clone, Debug)]
pub struct RefPanel {
    pub chrom: String,
    pub samples: Vec<String>,
    pub ploidy: Vec<u8>,
    /// Index of the first haplotype of each sample.
    pub hap_start: Vec<u32>,
    pub n_haps: usize,
    pub markers: Vec<Marker>,
    pub blocks: Vec<Block>,
    pub marker_block: Vec<u32>,
    /// Header lines describing the source (contigs, reference), for build checks.
    pub meta: Vec<String>,
}

impl RefPanel {
    pub fn n_markers(&self) -> usize {
        self.markers.len()
    }

    #[inline]
    pub fn allele(&self, h: usize, m: usize) -> u8 {
        let b = &self.blocks[self.marker_block[m] as usize];
        b.seq_allele(b.hap2seq[h], m - b.start)
    }

    /// ALT allele counts per marker.
    pub fn alt_counts(&self) -> Vec<u32> {
        let mut out = vec![0u32; self.markers.len()];
        for b in &self.blocks {
            let mut cnt = vec![0u32; b.n_seqs];
            for &s in &b.hap2seq {
                cnt[s as usize] += 1;
            }
            for j in 0..b.n_markers {
                let (c, is_ref) = b.carriers(j);
                let x: u32 = c.iter().map(|&s| cnt[s as usize]).sum();
                out[b.start + j] = if is_ref { self.n_haps as u32 - x } else { x };
            }
        }
        out
    }

    /// Keep only the samples where `keep[i]` is true.
    pub fn subset_samples(&self, keep: &[bool]) -> RefPanel {
        let mut haps = Vec::new();
        let mut samples = Vec::new();
        let mut ploidy = Vec::new();
        let mut hap_start = Vec::new();
        for (i, &k) in keep.iter().enumerate() {
            if !k {
                continue;
            }
            hap_start.push(haps.len() as u32);
            samples.push(self.samples[i].clone());
            ploidy.push(self.ploidy[i]);
            for j in 0..self.ploidy[i] as u32 {
                haps.push((self.hap_start[i] + j) as usize);
            }
        }
        let blocks = self
            .blocks
            .iter()
            .map(|b| Block { hap2seq: haps.iter().map(|&h| b.hap2seq[h]).collect(), ..b.clone() })
            .collect();
        RefPanel {
            chrom: self.chrom.clone(),
            samples,
            ploidy,
            hap_start,
            n_haps: haps.len(),
            markers: self.markers.clone(),
            blocks,
            marker_block: self.marker_block.clone(),
            meta: self.meta.clone(),
        }
    }

    /// Approximate in-memory size in bytes.
    pub fn heap_bytes(&self) -> usize {
        let m: usize = self.markers.iter().map(|m| 24 + m.id.len() + m.ref_allele.len() + m.alt.len() + 3 * 24).sum();
        let b: usize = self.blocks.iter().map(|b| b.hap2seq.len() * 2 + b.car.len() * 2 + b.car_off.len() * 4 + b.car_ref.len()).sum();
        m + b + self.marker_block.len() * 4
    }
}

/// Incrementally builds a [`RefPanel`] from biallelic markers.
pub struct PanelBuilder {
    n_haps: usize,
    max_seqs: usize,
    markers: Vec<Marker>,
    blocks: Vec<Block>,
    // current block
    cur_start: usize,
    hap2seq: Vec<u32>,
    n_seqs: usize,
    rows: Vec<Vec<u64>>, // bit-packed alleles of the current block's markers
    remap: Vec<u32>,
    pub n_missing_set_ref: u64,
}

impl PanelBuilder {
    pub fn new(n_haps: usize, max_seqs: usize) -> PanelBuilder {
        PanelBuilder {
            n_haps,
            max_seqs: max_seqs.clamp(2, 65535),
            markers: Vec::new(),
            blocks: Vec::new(),
            cur_start: 0,
            hap2seq: vec![0; n_haps],
            n_seqs: 1,
            rows: Vec::new(),
            remap: Vec::new(),
            n_missing_set_ref: 0,
        }
    }

    /// Add a marker; `alleles[h]` is 0 or 1 for each haplotype.
    pub fn push(&mut self, marker: Marker, alleles: &[u8]) {
        debug_assert_eq!(alleles.len(), self.n_haps);
        self.remap.clear();
        self.remap.resize(2 * self.n_seqs, u32::MAX);
        let mut next = 0u32;
        for h in 0..self.n_haps {
            let k = (self.hap2seq[h] as usize) * 2 + alleles[h] as usize;
            if self.remap[k] == u32::MAX {
                self.remap[k] = next;
                next += 1;
            }
        }
        if next as usize > self.max_seqs && !self.rows.is_empty() {
            self.finish_block();
            self.remap.clear();
            self.remap.resize(2, u32::MAX);
            next = 0;
            for h in 0..self.n_haps {
                let k = alleles[h] as usize;
                if self.remap[k] == u32::MAX {
                    self.remap[k] = next;
                    next += 1;
                }
            }
        }
        for h in 0..self.n_haps {
            let k = (self.hap2seq[h] as usize) * 2 + alleles[h] as usize;
            self.hap2seq[h] = self.remap[k];
        }
        self.n_seqs = next as usize;
        let mut row = vec![0u64; self.n_haps.div_ceil(64)];
        for (h, &a) in alleles.iter().enumerate() {
            if a != 0 {
                row[h >> 6] |= 1 << (h & 63);
            }
        }
        self.rows.push(row);
        self.markers.push(marker);
    }

    fn finish_block(&mut self) {
        if self.rows.is_empty() {
            return;
        }
        let n_seqs = self.n_seqs;
        let mut rep = vec![usize::MAX; n_seqs];
        for (h, &s) in self.hap2seq.iter().enumerate() {
            if rep[s as usize] == usize::MAX {
                rep[s as usize] = h;
            }
        }
        let mut car_off = vec![0u32];
        let mut car = Vec::new();
        let mut car_ref = Vec::new();
        let mut alt = Vec::with_capacity(n_seqs);
        for row in &self.rows {
            alt.clear();
            for (s, &h) in rep.iter().enumerate() {
                if row[h >> 6] >> (h & 63) & 1 == 1 {
                    alt.push(s as u16);
                }
            }
            if alt.len() * 2 > n_seqs {
                // store the complement
                let mut j = 0;
                for s in 0..n_seqs as u16 {
                    if j < alt.len() && alt[j] == s {
                        j += 1;
                    } else {
                        car.push(s);
                    }
                }
                car_ref.push(true);
            } else {
                car.extend_from_slice(&alt);
                car_ref.push(false);
            }
            car_off.push(car.len() as u32);
        }
        self.blocks.push(Block {
            start: self.cur_start,
            n_markers: self.rows.len(),
            n_seqs,
            hap2seq: self.hap2seq.iter().map(|&s| s as u16).collect(),
            car_off,
            car,
            car_ref,
        });
        self.cur_start += self.rows.len();
        self.rows.clear();
        self.hap2seq.iter_mut().for_each(|s| *s = 0);
        self.n_seqs = 1;
    }

    pub fn finish(mut self, chrom: String, samples: Vec<String>, ploidy: Vec<u8>, meta: Vec<String>) -> RefPanel {
        self.finish_block();
        let mut marker_block = vec![0u32; self.markers.len()];
        for (bi, b) in self.blocks.iter().enumerate() {
            for j in 0..b.n_markers {
                marker_block[b.start + j] = bi as u32;
            }
        }
        let mut hap_start = Vec::with_capacity(ploidy.len());
        let mut acc = 0u32;
        for &p in &ploidy {
            hap_start.push(acc);
            acc += p as u32;
        }
        RefPanel {
            chrom,
            samples,
            ploidy,
            hap_start,
            n_haps: self.n_haps,
            markers: self.markers,
            blocks: self.blocks,
            marker_block,
            meta,
        }
    }
}

/// Feeds VCF records into a [`PanelBuilder`], splitting multi-allelic records.
pub struct PanelIngest {
    pub builder: Option<PanelBuilder>,
    pub ploidy: Vec<u8>,
    pub chrom: Option<String>,
    pub n_records: u64,
    pub n_split: u64,
    pub n_skipped_no_alt: u64,
    max_seqs: usize,
    last_pos: u32,
    alleles: Vec<u8>,
}

impl PanelIngest {
    pub fn new(max_seqs: usize) -> PanelIngest {
        PanelIngest {
            builder: None,
            ploidy: Vec::new(),
            chrom: None,
            n_records: 0,
            n_split: 0,
            n_skipped_no_alt: 0,
            max_seqs,
            last_pos: 0,
            alleles: Vec::new(),
        }
    }

    pub fn add(&mut self, r: &RawRecord) -> Result<()> {
        let n_samples = r.phased.len();
        match &self.chrom {
            None => {
                self.chrom = Some(r.chrom.clone());
                self.ploidy = (0..n_samples).map(|s| if r.is_ploidy1(s) { 1 } else { 2 }).collect();
                let n_haps = self.ploidy.iter().map(|&p| p as usize).sum();
                self.builder = Some(PanelBuilder::new(n_haps, self.max_seqs));
            }
            Some(c) if *c != r.chrom => bail!(
                "reference has more than one chromosome ({} and {}); select one with --region",
                c,
                r.chrom
            ),
            _ => {}
        }
        if r.pos < self.last_pos {
            bail!("reference is not sorted: {}:{} after position {}", r.chrom, r.pos, self.last_pos);
        }
        self.last_pos = r.pos;
        self.n_records += 1;
        if r.alts.is_empty() || r.alts.iter().all(|a| a == "*" || a == ".") {
            self.n_skipped_no_alt += 1;
            return Ok(());
        }
        let b = self.builder.as_mut().unwrap();
        // collect haplotype allele codes once
        let mut codes: Vec<u8> = Vec::with_capacity(b.n_haps);
        for s in 0..n_samples {
            let p = if r.is_ploidy1(s) { 1 } else { 2 };
            if p != self.ploidy[s] {
                bail!(
                    "reference sample #{} changes ploidy at {}:{} (chrX PAR boundary?); impute the PAR and non-PAR regions separately with --region",
                    s + 1,
                    r.chrom,
                    r.pos
                );
            }
            if p == 2 && !r.phased[s] && r.gt[2 * s] != r.gt[2 * s + 1] {
                bail!("reference genotype is unphased at {}:{}; the reference must be phased", r.chrom, r.pos);
            }
            for k in 0..p as usize {
                let mut a = r.gt[2 * s + k];
                if a == MISSING || a == ABSENT {
                    b.n_missing_set_ref += 1;
                    a = 0;
                }
                codes.push(a);
            }
        }
        if r.alts.len() > 1 {
            self.n_split += 1;
        }
        for (ai, alt) in r.alts.iter().enumerate() {
            if alt == "*" {
                continue;
            }
            let code = (ai + 1) as u8;
            self.alleles.clear();
            self.alleles.extend(codes.iter().map(|&c| (c == code) as u8));
            b.push(
                Marker { pos: r.pos, id: r.id.clone(), ref_allele: r.ref_allele.clone(), alt: alt.clone() },
                &self.alleles,
            );
        }
        Ok(())
    }

    pub fn finish(self, samples: Vec<String>, meta: Vec<String>) -> Result<RefPanel> {
        let chrom = match self.chrom {
            Some(c) => c,
            None => bail!("reference has no records in the selected region"),
        };
        Ok(self.builder.unwrap().finish(chrom, samples, self.ploidy, meta))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    pub fn random_panel(n_haps: usize, n_markers: usize, max_seqs: usize, seed: u64) -> (RefPanel, Vec<Vec<u8>>) {
                let mut rng = crate::util::Rng64::new(seed);
        let mut b = PanelBuilder::new(n_haps, max_seqs);
        let mut truth = Vec::new();
        for m in 0..n_markers {
            let f: f64 = rng.next_f64() * 0.6;
            let a: Vec<u8> = (0..n_haps).map(|_| (rng.next_f64() < f) as u8).collect();
            b.push(Marker { pos: m as u32 + 1, id: ".".into(), ref_allele: "A".into(), alt: "G".into() }, &a);
            truth.push(a);
        }
        let p = b.finish("22".into(), (0..n_haps / 2).map(|i| format!("S{i}")).collect(), vec![2; n_haps / 2], vec![]);
        (p, truth)
    }

    #[test]
    fn roundtrip_alleles() {
        for &ms in &[2usize, 7, 64, 4096] {
            let (p, truth) = random_panel(40, 300, ms, ms as u64);
            for m in 0..300 {
                for h in 0..40 {
                    assert_eq!(p.allele(h, m), truth[m][h], "max_seqs={ms} m={m} h={h}");
                }
            }
            let counts = p.alt_counts();
            for m in 0..300 {
                assert_eq!(counts[m] as usize, truth[m].iter().filter(|&&a| a == 1).count());
            }
            let keep: Vec<bool> = (0..20).map(|i| i % 3 != 0).collect();
            let sub = p.subset_samples(&keep);
            let kept_haps: Vec<usize> = (0..20).filter(|i| i % 3 != 0).flat_map(|i| [2 * i, 2 * i + 1]).collect();
            for m in 0..300 {
                for (nh, &h) in kept_haps.iter().enumerate() {
                    assert_eq!(sub.allele(nh, m), truth[m][h]);
                }
            }
        }
    }
}

#[cfg(test)]
pub use tests::random_panel;
