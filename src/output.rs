//! Output VCF with Beagle's fields (GT phased, DS, GP; INFO DR2, AF, IMP), bgzipped
//! with blocks compressed in parallel.

use crate::panel::RefPanel;
use anyhow::Result;
use rayon::prelude::*;
use std::fs::File;
use std::io::{BufWriter, Write};

const BGZF_MAX: usize = 65280;
const BGZF_EOF: [u8; 28] = [
    0x1f, 0x8b, 0x08, 0x04, 0, 0, 0, 0, 0, 0xff, 0x06, 0, 0x42, 0x43, 0x02, 0, 0x1b, 0, 0x03, 0, 0, 0, 0, 0, 0, 0, 0, 0,
];

fn bgzf_block(data: &[u8], level: i32) -> Vec<u8> {
    let mut c = libdeflater::Compressor::new(libdeflater::CompressionLvl::new(level).unwrap_or_default());
    let mut buf = vec![0u8; c.deflate_compress_bound(data.len()) + 26];
    let n = c.deflate_compress(data, &mut buf[18..]).expect("deflate");
    let total = 18 + n + 8;
    let mut crc = libdeflater::Crc::new();
    crc.update(data);
    let hdr = [0x1f, 0x8b, 0x08, 0x04, 0, 0, 0, 0, 0, 0xff, 0x06, 0, 0x42, 0x43, 0x02, 0];
    buf[..16].copy_from_slice(&hdr);
    buf[16..18].copy_from_slice(&((total - 1) as u16).to_le_bytes());
    buf[18 + n..18 + n + 4].copy_from_slice(&crc.sum().to_le_bytes());
    buf[18 + n + 4..total].copy_from_slice(&(data.len() as u32).to_le_bytes());
    buf.truncate(total);
    buf
}

/// Plain or bgzipped text output; bgzip blocks are compressed in parallel per call.
pub struct OutFile {
    w: BufWriter<File>,
    bgzf: bool,
    level: i32,
    pending: Vec<u8>,
    pub bytes_in: u64,
}

impl OutFile {
    pub fn create(path: &str, level: i32) -> Result<OutFile> {
        let bgzf = path.ends_with(".gz") || path.ends_with(".bgz");
        Ok(OutFile { w: BufWriter::with_capacity(1 << 22, File::create(path)?), bgzf, level, pending: Vec::new(), bytes_in: 0 })
    }

    pub fn write(&mut self, data: &[u8]) -> Result<()> {
        self.bytes_in += data.len() as u64;
        if !self.bgzf {
            self.w.write_all(data)?;
            return Ok(());
        }
        self.pending.extend_from_slice(data);
        if self.pending.len() >= 64 * BGZF_MAX {
            self.flush_blocks(false)?;
        }
        Ok(())
    }

    fn flush_blocks(&mut self, all: bool) -> Result<()> {
        let n_full = self.pending.len() / BGZF_MAX;
        let take = if all { self.pending.len() } else { n_full * BGZF_MAX };
        if take == 0 {
            return Ok(());
        }
        let level = self.level;
        let blocks: Vec<Vec<u8>> = self.pending[..take].par_chunks(BGZF_MAX).map(|c| bgzf_block(c, level)).collect();
        for b in blocks {
            self.w.write_all(&b)?;
        }
        self.pending.drain(..take);
        Ok(())
    }

    pub fn finish(mut self) -> Result<()> {
        if self.bgzf {
            self.flush_blocks(true)?;
            self.w.write_all(&BGZF_EOF)?;
        }
        self.w.flush()?;
        Ok(())
    }
}

/// Number with at most two decimals, trailing zeros dropped (as Beagle prints DS and GP).
pub fn fmt2(hundredths: u32, out: &mut Vec<u8>) {
    let i = hundredths / 100;
    let f = hundredths % 100;
    out.extend_from_slice(i.to_string().as_bytes());
    if f != 0 {
        out.push(b'.');
        out.push(b'0' + (f / 10) as u8);
        if f % 10 != 0 {
            out.push(b'0' + (f % 10) as u8);
        }
    }
}

/// Precomputed strings for 0.00 ..= 2.00.
pub struct NumTable {
    s: Vec<Vec<u8>>,
}

impl NumTable {
    pub fn new() -> NumTable {
        NumTable {
            s: (0..=200)
                .map(|h| {
                    let mut v = Vec::new();
                    fmt2(h, &mut v);
                    v
                })
                .collect(),
        }
    }
    #[inline]
    pub fn get(&self, x: f32) -> &[u8] {
        let h = (x * 100.0 + 0.5).clamp(0.0, 200.0) as usize;
        &self.s[h]
    }
}

impl Default for NumTable {
    fn default() -> Self {
        Self::new()
    }
}

pub fn header(samples: &[String], chrom: &str, contig_len: Option<u64>, gp: bool, cmdline: &str, extra: &[String]) -> String {
    let mut h = String::new();
    h.push_str("##fileformat=VCFv4.2\n");
    h.push_str(&format!("##filedate={}\n", today()));
    h.push_str(&format!("##source=\"rimpute {}\"\n", env!("CARGO_PKG_VERSION")));
    h.push_str(&format!("##rimpute_command=\"{}\"\n", cmdline.replace('"', "'")));
    for e in extra {
        h.push_str(e);
        h.push('\n');
    }
    match contig_len {
        Some(l) => h.push_str(&format!("##contig=<ID={chrom},length={l}>\n")),
        None => h.push_str(&format!("##contig=<ID={chrom}>\n")),
    }
    h.push_str("##INFO=<ID=AF,Number=A,Type=Float,Description=\"Estimated ALT Allele Frequencies\">\n");
    h.push_str("##INFO=<ID=DR2,Number=A,Type=Float,Description=\"Dosage R-Squared: estimated squared correlation between estimated REF dose [P(RA) + 2*P(RR)] and true REF dose\">\n");
    h.push_str("##INFO=<ID=IMP,Number=0,Type=Flag,Description=\"Imputed marker\">\n");
    h.push_str("##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n");
    h.push_str("##FORMAT=<ID=DS,Number=A,Type=Float,Description=\"estimated ALT dose [P(RA) + 2*P(AA)]\">\n");
    if gp {
        h.push_str("##FORMAT=<ID=GP,Number=G,Type=Float,Description=\"Estimated Genotype Probability\">\n");
    }
    h.push_str("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT");
    for s in samples {
        h.push('\t');
        h.push_str(s);
    }
    h.push('\n');
    h
}

fn today() -> String {
    // days since epoch -> civil date (Howard Hinnant's algorithm)
    let secs = std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH).map(|d| d.as_secs()).unwrap_or(0);
    let z = (secs / 86400) as i64 + 719468;
    let era = z.div_euclid(146097);
    let doe = z - era * 146097;
    let yoe = (doe - doe / 1460 + doe / 36524 - doe / 146096) / 365;
    let y = yoe + era * 400;
    let doy = doe - (365 * yoe + yoe / 4 - yoe / 100);
    let mp = (5 * doy + 2) / 153;
    let d = doy - (153 * mp + 2) / 5 + 1;
    let m = if mp < 10 { mp + 3 } else { mp - 9 };
    let y = if m <= 2 { y + 1 } else { y };
    format!("{y:04}{m:02}{d:02}")
}

/// Beagle's dosage R²: variance of the dosages over the variance of the genotypes the
/// genotype probabilities imply, `(ΣD² − (ΣD)²/n) / (ΣE[X²] − (ΣD)²/n)`.
#[derive(Default, Clone, Copy)]
pub struct Dr2 {
    n: f64,
    sum: f64,
    sum_sq: f64,
    sum_ex2: f64,
}

impl Dr2 {
    #[inline]
    pub fn add_diploid(&mut self, p1: f64, p2: f64) {
        let d = p1 + p2;
        let het = p1 * (1.0 - p2) + p2 * (1.0 - p1);
        let hom = p1 * p2;
        self.n += 1.0;
        self.sum += d;
        self.sum_sq += d * d;
        self.sum_ex2 += het + 4.0 * hom;
    }
    #[inline]
    pub fn add_haploid(&mut self, p: f64) {
        self.n += 1.0;
        self.sum += p;
        self.sum_sq += p * p;
        self.sum_ex2 += p;
    }
    pub fn r2(&self) -> f64 {
        if self.n == 0.0 {
            return 0.0;
        }
        let mean_term = self.sum * self.sum / self.n;
        let num = self.sum_sq - mean_term;
        let den = self.sum_ex2 - mean_term;
        if den <= 1e-12 {
            0.0
        } else {
            (num / den).clamp(0.0, 1.0)
        }
    }
    pub fn alt_freq(&self, n_alleles: f64) -> f64 {
        if n_alleles == 0.0 {
            0.0
        } else {
            self.sum / n_alleles
        }
    }
}

/// Format the lines for reference markers `[a, b)` given per-haplotype ALT probabilities
/// `probs[h][j - base]` (u16 scale) for the window whose core starts at `base`.
#[allow(clippy::too_many_arguments)]
pub fn format_lines(
    panel: &RefPanel,
    chrom: &str,
    a: usize,
    b: usize,
    base: usize,
    probs: &[Vec<u16>],
    ploidy: &[u8],
    typed: &[bool],
    gp: bool,
    nums: &NumTable,
    keep_marker: &dyn Fn(usize) -> bool,
) -> Vec<u8> {
    let ns = ploidy.len();
    let mut out = Vec::with_capacity((b - a) * (ns * if gp { 20 } else { 9 } + 60));
    let mut ps: Vec<(f32, f32)> = vec![(0.0, 0.0); ns];
    for j in a..b {
        if !keep_marker(j) {
            continue;
        }
        let mk = &panel.markers[j];
        let mut dr2 = Dr2::default();
        let mut n_alleles = 0.0;
        for s in 0..ns {
            let p1 = probs[2 * s][j - base] as f32 / 65535.0;
            if ploidy[s] == 1 {
                ps[s] = (p1, 0.0);
                dr2.add_haploid(p1 as f64);
                n_alleles += 1.0;
            } else {
                let p2 = probs[2 * s + 1][j - base] as f32 / 65535.0;
                ps[s] = (p1, p2);
                dr2.add_diploid(p1 as f64, p2 as f64);
                n_alleles += 2.0;
            }
        }
        out.extend_from_slice(chrom.as_bytes());
        out.push(b'\t');
        out.extend_from_slice(mk.pos.to_string().as_bytes());
        out.push(b'\t');
        out.extend_from_slice(mk.id.as_bytes());
        out.push(b'\t');
        out.extend_from_slice(mk.ref_allele.as_bytes());
        out.push(b'\t');
        out.extend_from_slice(mk.alt.as_bytes());
        out.extend_from_slice(b"\t.\tPASS\t");
        out.extend_from_slice(format!("DR2={:.2};AF={:.4}", dr2.r2(), dr2.alt_freq(n_alleles)).as_bytes());
        if !typed[j] {
            out.extend_from_slice(b";IMP");
        }
        out.extend_from_slice(if gp { b"\tGT:DS:GP" } else { b"\tGT:DS" });
        for s in 0..ns {
            let (p1, p2) = ps[s];
            out.push(b'\t');
            if ploidy[s] == 1 {
                out.push(if p1 >= 0.5 { b'1' } else { b'0' });
                out.push(b':');
                out.extend_from_slice(nums.get(p1));
                if gp {
                    out.push(b':');
                    out.extend_from_slice(nums.get(1.0 - p1));
                    out.push(b',');
                    out.extend_from_slice(nums.get(p1));
                }
                continue;
            }
            out.push(if p1 >= 0.5 { b'1' } else { b'0' });
            out.push(b'|');
            out.push(if p2 >= 0.5 { b'1' } else { b'0' });
            out.push(b':');
            out.extend_from_slice(nums.get(p1 + p2));
            if gp {
                let g0 = (1.0 - p1) * (1.0 - p2);
                let g2 = p1 * p2;
                let g1 = (1.0 - g0 - g2).max(0.0);
                out.push(b':');
                out.extend_from_slice(nums.get(g0));
                out.push(b',');
                out.extend_from_slice(nums.get(g1));
                out.push(b',');
                out.extend_from_slice(nums.get(g2));
            }
        }
        out.push(b'\n');
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn numbers_like_beagle() {
        let t = NumTable::new();
        assert_eq!(t.get(1.12), b"1.12");
        assert_eq!(t.get(1.1), b"1.1");
        assert_eq!(t.get(1.0), b"1");
        assert_eq!(t.get(0.0), b"0");
        assert_eq!(t.get(0.004), b"0");
        assert_eq!(t.get(0.05), b"0.05");
        assert_eq!(t.get(2.0), b"2");
    }
    #[test]
    fn dr2_formula() {
        // hard calls: DR2 = 1 if polymorphic, 0 if not
        let mut d = Dr2::default();
        for (a, b) in [(0.0, 1.0), (1.0, 1.0), (0.0, 0.0)] {
            d.add_diploid(a, b);
        }
        assert!((d.r2() - 1.0).abs() < 1e-12);
        let mut d = Dr2::default();
        d.add_diploid(0.0, 0.0);
        assert_eq!(d.r2(), 0.0);
        // pure uncertainty: all p = 0.5 gives DR2 = 0
        let mut d = Dr2::default();
        for _ in 0..10 {
            d.add_diploid(0.5, 0.5);
        }
        assert!(d.r2() < 1e-12);
    }
    #[test]
    fn bgzf_roundtrip() {
        use std::io::Read;
        let dir = std::env::temp_dir().join(format!("rimpute-out-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let p = dir.join("x.vcf.gz");
        let mut f = OutFile::create(p.to_str().unwrap(), 6).unwrap();
        let data: Vec<u8> = (0..300_000).map(|i| b"ACGT\n"[i % 5]).collect();
        f.write(&data).unwrap();
        f.finish().unwrap();
        let mut back = Vec::new();
        flate2::read::MultiGzDecoder::new(File::open(&p).unwrap()).read_to_end(&mut back).unwrap();
        assert_eq!(back, data);
        std::fs::remove_dir_all(&dir).ok();
    }
}
