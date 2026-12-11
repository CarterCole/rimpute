//! VCF/BCF input.
//!
//! Decompression, BCF decoding and index lookups use `noodles` (pure Rust, so the
//! tool builds anywhere `cargo` does, with multithreaded BGZF and tabix/CSI support).
//! Text records are parsed by a small hand-written parser that only decodes what
//! imputation needs (CHROM, POS, ID, REF, ALT and GT), in parallel batches; that is
//! several times faster than building full record objects for a 2,504-sample panel.

use crate::util::{norm_chrom, Region};
use anyhow::{anyhow, bail, Context, Result};
use noodles::bgzf;
use rayon::prelude::*;
use std::fs::File;
use std::io::{BufRead, BufReader, Read, Seek, SeekFrom};
use std::num::NonZero;
use std::sync::mpsc;

/// Allele code for a missing allele (`.`).
pub const MISSING: u8 = 255;
/// Allele code for the absent second allele of a haploid call.
pub const ABSENT: u8 = 254;

#[derive(Clone, Debug, Default)]
pub struct Contig {
    pub id: String,
    pub length: Option<u64>,
    pub assembly: Option<String>,
}

#[derive(Clone, Debug, Default)]
pub struct VcfHeader {
    pub meta: Vec<String>,
    pub samples: Vec<String>,
    pub contigs: Vec<Contig>,
}

impl VcfHeader {
    pub fn parse(text: &str) -> Result<VcfHeader> {
        let mut h = VcfHeader::default();
        let mut saw_chrom = false;
        for line in text.lines() {
            if let Some(rest) = line.strip_prefix("##") {
                if let Some(c) = rest.strip_prefix("contig=<") {
                    let body = c.trim_end_matches('>');
                    let mut ct = Contig::default();
                    for kv in split_meta(body) {
                        if let Some((k, v)) = kv.split_once('=') {
                            match k {
                                "ID" => ct.id = v.to_string(),
                                "length" => ct.length = v.parse().ok(),
                                "assembly" => ct.assembly = Some(v.trim_matches('"').to_string()),
                                _ => {}
                            }
                        }
                    }
                    h.contigs.push(ct);
                }
                h.meta.push(line.to_string());
            } else if line.starts_with("#CHROM") {
                let cols: Vec<&str> = line.split('\t').collect();
                if cols.len() > 9 {
                    h.samples = cols[9..].iter().map(|s| s.to_string()).collect();
                }
                saw_chrom = true;
            }
        }
        if !saw_chrom {
            bail!("VCF header has no #CHROM line");
        }
        Ok(h)
    }

    pub fn reference_line(&self) -> Option<&str> {
        self.meta.iter().find(|l| l.starts_with("##reference=")).map(|s| s.as_str())
    }
}

fn split_meta(body: &str) -> Vec<&str> {
    // split on commas that are not inside quotes
    let mut out = Vec::new();
    let mut start = 0;
    let mut inq = false;
    for (i, c) in body.char_indices() {
        match c {
            '"' => inq = !inq,
            ',' if !inq => {
                out.push(&body[start..i]);
                start = i + 1;
            }
            _ => {}
        }
    }
    out.push(&body[start..]);
    out
}

/// One VCF record (possibly multi-allelic) with GT decoded for the kept samples.
#[derive(Clone, Debug)]
pub struct RawRecord {
    pub chrom: String,
    pub pos: u32,
    pub id: String,
    pub ref_allele: String,
    pub alts: Vec<String>,
    /// Two codes per kept sample: allele index, [`MISSING`], or [`ABSENT`] (haploid).
    pub gt: Vec<u8>,
    /// Per kept sample: genotype written with `|` (or haploid).
    pub phased: Vec<bool>,
}

impl RawRecord {
    pub fn is_ploidy1(&self, s: usize) -> bool {
        self.gt[2 * s + 1] == ABSENT
    }
}

/// Parse one record line. `keep[i]` is the output slot for input sample column `i`.
pub fn parse_line(line: &[u8], keep: &[Option<u32>], n_out: usize) -> Result<RawRecord> {
    let mut fields = line.splitn(10, |&b| b == b'\t');
    let mut next = |name: &str| -> Result<&[u8]> {
        fields.next().ok_or_else(|| anyhow!("VCF record missing {name} column"))
    };
    let chrom = std::str::from_utf8(next("CHROM")?)?.to_string();
    let pos: u32 = std::str::from_utf8(next("POS")?)?.parse().context("bad POS")?;
    let id = std::str::from_utf8(next("ID")?)?.to_string();
    let ref_allele = std::str::from_utf8(next("REF")?)?.to_string();
    let alt_f = std::str::from_utf8(next("ALT")?)?;
    let alts: Vec<String> = if alt_f == "." { vec![] } else { alt_f.split(',').map(|s| s.to_string()).collect() };
    next("QUAL")?;
    next("FILTER")?;
    next("INFO")?;
    let mut gt = vec![MISSING; 2 * n_out];
    let mut phased = vec![false; n_out];
    let format = match fields.next() {
        Some(f) => f,
        None => {
            return Ok(RawRecord { chrom, pos, id, ref_allele, alts, gt, phased });
        }
    };
    let gt_idx = format.split(|&b| b == b':').position(|k| k == b"GT");
    let samples = fields.next().unwrap_or(b"");
    let gt_idx = match gt_idx {
        Some(i) => i,
        None => return Ok(RawRecord { chrom, pos, id, ref_allele, alts, gt, phased }),
    };
    let mut col = 0usize;
    for field in samples.split(|&b| b == b'\t') {
        if col >= keep.len() {
            break;
        }
        if let Some(o) = keep[col] {
            let o = o as usize;
            let sub = if gt_idx == 0 {
                match memchr::memchr(b':', field) {
                    Some(e) => &field[..e],
                    None => field,
                }
            } else {
                field.split(|&b| b == b':').nth(gt_idx).unwrap_or(b".")
            };
            let (a, b, ph) = parse_gt(sub)?;
            gt[2 * o] = a;
            gt[2 * o + 1] = b;
            phased[o] = ph;
        }
        col += 1;
    }
    if col < keep.len() {
        bail!("{}:{} has {} sample columns, header has {}", chrom, pos, col, keep.len());
    }
    Ok(RawRecord { chrom, pos, id, ref_allele, alts, gt, phased })
}

/// Parse a GT string: `0|1`, `1/0`, `.`, `./.`, `1` (haploid), multi-digit alleles.
#[inline]
pub fn parse_gt(s: &[u8]) -> Result<(u8, u8, bool)> {
    // fast path for the overwhelmingly common one-digit diploid case
    if s.len() == 3 && s[0].is_ascii_digit() && s[2].is_ascii_digit() {
        return Ok((s[0] - b'0', s[2] - b'0', s[1] == b'|'));
    }
    let mut alleles = [MISSING, ABSENT];
    let mut n = 0;
    let mut phased = true;
    let mut i = 0;
    while i < s.len() {
        if n == 2 {
            bail!("polyploid GT '{}' not supported", String::from_utf8_lossy(s));
        }
        if s[i] == b'.' {
            alleles[n] = MISSING;
            i += 1;
        } else {
            let mut v: u32 = 0;
            let st = i;
            while i < s.len() && s[i].is_ascii_digit() {
                v = v * 10 + (s[i] - b'0') as u32;
                i += 1;
            }
            if i == st {
                bail!("bad GT '{}'", String::from_utf8_lossy(s));
            }
            if v >= 254 {
                bail!("allele index {v} too large");
            }
            alleles[n] = v as u8;
        }
        n += 1;
        if i < s.len() {
            match s[i] {
                b'|' => {}
                b'/' => phased = false,
                _ => bail!("bad GT '{}'", String::from_utf8_lossy(s)),
            }
            i += 1;
        }
    }
    if n == 0 {
        alleles[0] = MISSING;
    }
    if n <= 1 {
        // haploid; a lone '.' stays haploid-missing
        return Ok((alleles[0], ABSENT, true));
    }
    Ok((alleles[0], alleles[1], phased))
}

/// Streaming reader of VCF/BCF records in batches, parsed in parallel.
pub struct VcfReader {
    pub header: VcfHeader,
    /// Kept sample names in output order.
    pub kept: Vec<String>,
    keep: Vec<Option<u32>>,
    src: Box<dyn BufRead + Send>,
    region: Option<Region>,
    done: bool,
    pending: Vec<u8>,
    pub n_lines: u64,
}

enum Kind {
    Plain,
    Gzip,
    Bgzf,
    Bcf,
}

fn sniff(path: &str) -> Result<Kind> {
    let mut f = File::open(path).with_context(|| format!("opening {path}"))?;
    let mut buf = [0u8; 18];
    let n = f.read(&mut buf)?;
    if n >= 2 && buf[0] == 0x1f && buf[1] == 0x8b {
        let bgzf = n >= 16 && buf[3] & 4 != 0 && buf[12] == b'B' && buf[13] == b'C';
        if bgzf {
            // peek at the decompressed magic to tell BCF from VCF
            let mut r = bgzf::io::Reader::new(File::open(path)?);
            let mut m = [0u8; 3];
            r.read_exact(&mut m).ok();
            if &m == b"BCF" {
                return Ok(Kind::Bcf);
            }
            return Ok(Kind::Bgzf);
        }
        return Ok(Kind::Gzip);
    }
    if n >= 3 && &buf[..3] == b"BCF" {
        bail!("{path}: uncompressed BCF is not supported; use bgzipped BCF");
    }
    Ok(Kind::Plain)
}

fn read_header_text<R: BufRead>(r: &mut R) -> Result<String> {
    let mut text = String::new();
    loop {
        let mut line = String::new();
        let n = r.read_line(&mut line)?;
        if n == 0 {
            break;
        }
        let is_chrom = line.starts_with("#CHROM");
        if !line.starts_with('#') {
            bail!("VCF header ended without a #CHROM line");
        }
        text.push_str(&line);
        if is_chrom {
            break;
        }
    }
    Ok(text)
}

/// Find the compressed start offset for `region` using a `.tbi` or `.csi` index.
fn index_seek(path: &str, region: &Region) -> Option<bgzf::VirtualPosition> {
    use noodles::csi::binning_index::BinningIndex;
    let idx: Box<dyn BinningIndex> = if let Ok(i) = noodles::tabix::fs::read(format!("{path}.tbi")) {
        Box::new(i)
    } else if let Ok(i) = noodles::csi::fs::read(format!("{path}.csi")) {
        Box::new(i)
    } else {
        return None;
    };
    let names = idx.header()?.reference_sequence_names();
    let rid = names.iter().position(|n| norm_chrom(&String::from_utf8_lossy(n)) == norm_chrom(&region.chrom))?;
    let start = noodles::core::Position::try_from(region.start.max(1) as usize).ok()?;
    let end = noodles::core::Position::try_from(region.end.min(1 << 29) as usize).ok()?;
    let chunks = idx.query(rid, noodles::core::region::Interval::from(start..=end)).ok()?;
    chunks.iter().map(|c| c.start()).min()
}

impl VcfReader {
    /// Open a VCF (plain, gzip or bgzip) or bgzipped BCF.
    /// `filter(name)` decides which samples to keep.
    pub fn open(
        path: &str,
        threads: usize,
        region: Option<Region>,
        filter: &dyn Fn(&str) -> bool,
    ) -> Result<VcfReader> {
        let threads = NonZero::new(threads.max(1)).unwrap();
        let (header, src): (VcfHeader, Box<dyn BufRead + Send>) = match sniff(path)? {
            Kind::Plain => {
                let mut r = BufReader::with_capacity(1 << 20, File::open(path)?);
                let h = VcfHeader::parse(&read_header_text(&mut r)?)?;
                (h, Box::new(r))
            }
            Kind::Gzip => {
                let mut r = BufReader::with_capacity(1 << 20, flate2::read::MultiGzDecoder::new(File::open(path)?));
                let h = VcfHeader::parse(&read_header_text(&mut r)?)?;
                (h, Box::new(r))
            }
            Kind::Bgzf => {
                let mut r0 = BufReader::new(bgzf::io::Reader::new(File::open(path)?));
                let text = read_header_text(&mut r0)?;
                let h = VcfHeader::parse(&text)?;
                let seek = region.as_ref().and_then(|rg| index_seek(path, rg));
                let src: Box<dyn BufRead + Send> = match seek {
                    Some(vp) => {
                        let mut f = File::open(path)?;
                        f.seek(SeekFrom::Start(vp.compressed()))?;
                        let mut r = BufReader::with_capacity(
                            1 << 22,
                            bgzf::io::MultithreadedReader::with_worker_count(threads, f),
                        );
                        let mut skip = vec![0u8; vp.uncompressed() as usize];
                        r.read_exact(&mut skip)?;
                        Box::new(r)
                    }
                    None => {
                        let mut r = BufReader::with_capacity(
                            1 << 22,
                            bgzf::io::MultithreadedReader::with_worker_count(threads, File::open(path)?),
                        );
                        read_header_text(&mut r)?;
                        Box::new(r)
                    }
                };
                (h, src)
            }
            Kind::Bcf => open_bcf(path)?,
        };
        let mut keep = Vec::with_capacity(header.samples.len());
        let mut kept = Vec::new();
        for s in &header.samples {
            if filter(s) {
                keep.push(Some(kept.len() as u32));
                kept.push(s.clone());
            } else {
                keep.push(None);
            }
        }
        Ok(VcfReader { header, kept, keep, src, region, done: false, pending: Vec::new(), n_lines: 0 })
    }

    /// Next batch of records (in file order), or `None` at the end.
    pub fn next_batch(&mut self) -> Result<Option<Vec<RawRecord>>> {
        const CHUNK: usize = 24 << 20;
        loop {
            if self.done && self.pending.is_empty() {
                return Ok(None);
            }
            let mut buf = std::mem::take(&mut self.pending);
            while buf.len() < CHUNK && !self.done {
                let avail = self.src.fill_buf()?;
                if avail.is_empty() {
                    self.done = true;
                    break;
                }
                let n = avail.len();
                buf.extend_from_slice(avail);
                self.src.consume(n);
            }
            let cut = if self.done {
                buf.len()
            } else {
                match memchr::memrchr(b'\n', &buf) {
                    Some(i) => i + 1,
                    None => continue,
                }
            };
            self.pending = buf.split_off(cut);
            let mut lines: Vec<&[u8]> = Vec::with_capacity(4096);
            let mut st = 0;
            for e in memchr::memchr_iter(b'\n', &buf).chain(std::iter::once(buf.len())) {
                if e > st {
                    let l = &buf[st..e];
                    let l = l.strip_suffix(b"\r").unwrap_or(l);
                    if !l.is_empty() && l[0] != b'#' {
                        lines.push(l);
                    }
                }
                st = e + 1;
            }
            self.n_lines += lines.len() as u64;
            let n_out = self.kept.len();
            let keep = &self.keep;
            let region = &self.region;
            let mut past_end = false;
            let recs: Vec<Result<Option<RawRecord>>> = lines
                .par_iter()
                .with_min_len(64)
                .map(|l| {
                    if let Some(rg) = region {
                        // cheap pre-filter on CHROM/POS before decoding genotypes
                        let mut it = l.splitn(3, |&b| b == b'\t');
                        let c = std::str::from_utf8(it.next().unwrap_or(b"")).unwrap_or("");
                        let p: u32 = std::str::from_utf8(it.next().unwrap_or(b"0"))
                            .ok()
                            .and_then(|x| x.parse().ok())
                            .unwrap_or(0);
                        if !rg.contains(c, p) {
                            return Ok(None);
                        }
                    }
                    parse_line(l, keep, n_out).map(Some)
                })
                .collect();
            let mut out = Vec::with_capacity(recs.len());
            for r in recs {
                if let Some(rec) = r? {
                    out.push(rec);
                }
            }
            if let Some(rg) = region {
                // records are sorted: stop once we are past the region on its chromosome
                if let Some(last) = lines.last() {
                    let mut it = last.splitn(3, |&b| b == b'\t');
                    let c = String::from_utf8_lossy(it.next().unwrap_or(b"")).to_string();
                    let p: u32 = std::str::from_utf8(it.next().unwrap_or(b"0"))
                        .ok()
                        .and_then(|x| x.parse().ok())
                        .unwrap_or(0);
                    if norm_chrom(&c) == norm_chrom(&rg.chrom) && p > rg.end {
                        past_end = true;
                    }
                }
            }
            if past_end {
                self.done = true;
                self.pending.clear();
            }
            if !out.is_empty() || self.done {
                return Ok(Some(out));
            }
        }
    }

    /// Read batches on a background thread, `depth` batches ahead.
    pub fn spawn_batches(mut self, depth: usize) -> mpsc::Receiver<Result<Vec<RawRecord>>> {
        let (tx, rx) = mpsc::sync_channel(depth);
        std::thread::spawn(move || loop {
            match self.next_batch() {
                Ok(Some(b)) => {
                    if tx.send(Ok(b)).is_err() {
                        return;
                    }
                }
                Ok(None) => return,
                Err(e) => {
                    let _ = tx.send(Err(e));
                    return;
                }
            }
        });
        rx
    }

    /// Read everything that is left.
    pub fn read_all(&mut self) -> Result<Vec<RawRecord>> {
        let mut all = Vec::new();
        while let Some(b) = self.next_batch()? {
            all.extend(b);
        }
        Ok(all)
    }
}

/// Channel-backed reader so a background thread can turn BCF records into VCF text.
struct ChanReader {
    rx: mpsc::Receiver<std::io::Result<Vec<u8>>>,
    cur: Vec<u8>,
    off: usize,
}

impl Read for ChanReader {
    fn read(&mut self, out: &mut [u8]) -> std::io::Result<usize> {
        let n = {
            let b = self.fill_buf()?;
            let n = b.len().min(out.len());
            out[..n].copy_from_slice(&b[..n]);
            n
        };
        self.consume(n);
        Ok(n)
    }
}

impl BufRead for ChanReader {
    fn fill_buf(&mut self) -> std::io::Result<&[u8]> {
        while self.off >= self.cur.len() {
            match self.rx.recv() {
                Ok(Ok(v)) => {
                    self.cur = v;
                    self.off = 0;
                }
                Ok(Err(e)) => return Err(e),
                Err(_) => return Ok(&[]),
            }
        }
        Ok(&self.cur[self.off..])
    }
    fn consume(&mut self, n: usize) {
        self.off += n;
    }
}

fn open_bcf(path: &str) -> Result<(VcfHeader, Box<dyn BufRead + Send>)> {
    use noodles::vcf::variant::io::Write as _;
    let mut reader = noodles::bcf::io::Reader::new(File::open(path)?);
    let vh = reader.read_header().with_context(|| format!("reading BCF header of {path}"))?;
    let mut htext = Vec::new();
    {
        let mut w = noodles::vcf::io::Writer::new(&mut htext);
        w.write_header(&vh)?;
    }
    let header = VcfHeader::parse(&String::from_utf8(htext)?)?;
    let (tx, rx) = mpsc::sync_channel::<std::io::Result<Vec<u8>>>(16);
    std::thread::spawn(move || {
        let mut buf = Vec::with_capacity(1 << 20);
        let mut rec = noodles::bcf::Record::default();
        loop {
            match reader.read_record(&mut rec) {
                Ok(0) => break,
                Ok(_) => {
                    let mut w = noodles::vcf::io::Writer::new(&mut buf);
                    if let Err(e) = w.write_variant_record(&vh, &rec) {
                        let _ = tx.send(Err(e));
                        return;
                    }
                    if buf.len() > (1 << 20) {
                        if tx.send(Ok(std::mem::take(&mut buf))).is_err() {
                            return;
                        }
                    }
                }
                Err(e) => {
                    let _ = tx.send(Err(e));
                    return;
                }
            }
        }
        let _ = tx.send(Ok(buf));
    });
    Ok((header, Box::new(ChanReader { rx, cur: Vec::new(), off: 0 })))
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn gt_parsing() {
        assert_eq!(parse_gt(b"0|1").unwrap(), (0, 1, true));
        assert_eq!(parse_gt(b"1/0").unwrap(), (1, 0, false));
        assert_eq!(parse_gt(b"./.").unwrap(), (MISSING, MISSING, false));
        assert_eq!(parse_gt(b".").unwrap(), (MISSING, ABSENT, true));
        assert_eq!(parse_gt(b"1").unwrap(), (1, ABSENT, true));
        assert_eq!(parse_gt(b"10|2").unwrap(), (10, 2, true));
        assert!(parse_gt(b"0/1/2").is_err());
    }
    #[test]
    fn line_parsing() {
        let keep = vec![Some(0), None, Some(1)];
        let r = parse_line(b"22\t100\trs1\tA\tG,T\t.\tPASS\t.\tGT:DS\t0|1:1\t1|1:2\t2/0:1", &keep, 2).unwrap();
        assert_eq!(r.pos, 100);
        assert_eq!(r.alts, vec!["G", "T"]);
        assert_eq!(r.gt, vec![0, 1, 2, 0]);
        assert_eq!(r.phased, vec![true, false]);
        let r = parse_line(b"X\t5\t.\tC\tT\t.\t.\t.\tDS:GT\t0.1:1\t0:0|0\t2:1/1", &keep, 2).unwrap();
        assert_eq!(r.gt, vec![1, ABSENT, 1, 1]);
    }
    #[test]
    fn header_parsing() {
        let h = VcfHeader::parse(
            "##fileformat=VCFv4.2\n##contig=<ID=22,assembly=b37,length=51304566>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\n",
        )
        .unwrap();
        assert_eq!(h.samples, vec!["A", "B"]);
        assert_eq!(h.contigs[0].length, Some(51304566));
        assert_eq!(h.contigs[0].assembly.as_deref(), Some("b37"));
    }
}
