//! `.rref`: rimpute's binary reference format, built once per chromosome by `rimpute ref build`.
//!
//! Layout (little endian):
//! ```text
//! "RIMPREF1"                                   magic
//! u64 len, JSON header                         chrom, samples, ploidy, counts, build meta
//! u64 len, zstd(marker table)                  delta positions, ID, REF, ALT
//! per block: u64 len, zstd(block)              hap2seq (u8 or u16) + minority-allele carriers
//! block index: per block (offset, len, start marker, n markers, first pos, last pos)
//! u64 index offset, "RIMPEND1"
//! ```
//! Blocks are compressed independently, so a region loads only the blocks it touches and
//! blocks decompress in parallel.

use crate::panel::{Block, Marker, RefPanel};
use crate::util::Region;
use anyhow::{bail, Context, Result};
use rayon::prelude::*;
use serde::{Deserialize, Serialize};
use std::fs::File;
use std::io::{BufWriter, Read, Seek, SeekFrom, Write};

const MAGIC: &[u8; 8] = b"RIMPREF1";
const END: &[u8; 8] = b"RIMPEND1";

#[derive(Serialize, Deserialize, Debug, Clone)]
pub struct RrefHeader {
    pub format_version: u32,
    pub chrom: String,
    pub samples: Vec<String>,
    pub ploidy: Vec<u8>,
    pub n_haps: usize,
    pub n_markers: usize,
    pub n_blocks: usize,
    pub meta: Vec<String>,
    pub source: String,
    pub created_by: String,
}

fn put_varint(out: &mut Vec<u8>, mut v: u64) {
    while v >= 0x80 {
        out.push((v as u8) | 0x80);
        v >>= 7;
    }
    out.push(v as u8);
}

fn get_varint(b: &[u8], i: &mut usize) -> Result<u64> {
    let mut v = 0u64;
    let mut shift = 0;
    loop {
        let Some(&x) = b.get(*i) else { bail!("truncated .rref data") };
        *i += 1;
        v |= ((x & 0x7f) as u64) << shift;
        if x & 0x80 == 0 {
            return Ok(v);
        }
        shift += 7;
        if shift > 63 {
            bail!("bad varint in .rref");
        }
    }
}

fn put_str(out: &mut Vec<u8>, s: &str) {
    put_varint(out, s.len() as u64);
    out.extend_from_slice(s.as_bytes());
}

fn get_str(b: &[u8], i: &mut usize) -> Result<String> {
    let n = get_varint(b, i)? as usize;
    if *i + n > b.len() {
        bail!("truncated .rref string");
    }
    let s = String::from_utf8(b[*i..*i + n].to_vec())?;
    *i += n;
    Ok(s)
}

fn encode_block(b: &Block) -> Vec<u8> {
    let mut out = Vec::with_capacity(b.hap2seq.len() * 2 + b.car.len() * 2);
    put_varint(&mut out, b.n_markers as u64);
    put_varint(&mut out, b.n_seqs as u64);
    if b.n_seqs <= 256 {
        out.extend(b.hap2seq.iter().map(|&s| s as u8));
    } else {
        for &s in &b.hap2seq {
            out.extend_from_slice(&s.to_le_bytes());
        }
    }
    for j in 0..b.n_markers {
        let (c, is_ref) = b.carriers(j);
        put_varint(&mut out, ((c.len() as u64) << 1) | is_ref as u64);
        let mut last = 0u16;
        for &s in c {
            put_varint(&mut out, (s - last) as u64);
            last = s;
        }
    }
    out
}

fn decode_block(bytes: &[u8], start: usize, n_haps: usize) -> Result<Block> {
    let mut i = 0;
    let n_markers = get_varint(bytes, &mut i)? as usize;
    let n_seqs = get_varint(bytes, &mut i)? as usize;
    let hap2seq: Vec<u16> = if n_seqs <= 256 {
        let v = bytes.get(i..i + n_haps).context("truncated block")?.iter().map(|&x| x as u16).collect();
        i += n_haps;
        v
    } else {
        let v = bytes
            .get(i..i + 2 * n_haps)
            .context("truncated block")?
            .chunks_exact(2)
            .map(|c| u16::from_le_bytes([c[0], c[1]]))
            .collect();
        i += 2 * n_haps;
        v
    };
    let mut car_off = Vec::with_capacity(n_markers + 1);
    car_off.push(0u32);
    let mut car = Vec::new();
    let mut car_ref = Vec::with_capacity(n_markers);
    for _ in 0..n_markers {
        let x = get_varint(bytes, &mut i)?;
        let n = (x >> 1) as usize;
        car_ref.push(x & 1 == 1);
        let mut last = 0u16;
        for _ in 0..n {
            last += get_varint(bytes, &mut i)? as u16;
            car.push(last);
        }
        car_off.push(car.len() as u32);
    }
    Ok(Block { start, n_markers, n_seqs, hap2seq, car_off, car, car_ref })
}

/// Write a panel; returns bytes written.
pub fn write(panel: &RefPanel, path: &str, source: &str, level: i32) -> Result<u64> {
    let f = File::create(path).with_context(|| format!("creating {path}"))?;
    let mut w = BufWriter::with_capacity(1 << 20, f);
    let header = RrefHeader {
        format_version: 1,
        chrom: panel.chrom.clone(),
        samples: panel.samples.clone(),
        ploidy: panel.ploidy.clone(),
        n_haps: panel.n_haps,
        n_markers: panel.markers.len(),
        n_blocks: panel.blocks.len(),
        meta: panel.meta.clone(),
        source: source.to_string(),
        created_by: format!("rimpute {}", env!("CARGO_PKG_VERSION")),
    };
    let hj = serde_json::to_vec(&header)?;
    let mut off: u64 = 0;
    w.write_all(MAGIC)?;
    w.write_all(&(hj.len() as u64).to_le_bytes())?;
    w.write_all(&hj)?;
    off += 16 + hj.len() as u64;

    let mut mt = Vec::new();
    let mut last = 0u32;
    for m in &panel.markers {
        put_varint(&mut mt, (m.pos - last) as u64);
        last = m.pos;
        put_str(&mut mt, &m.id);
        put_str(&mut mt, &m.ref_allele);
        put_str(&mut mt, &m.alt);
    }
    let mz = zstd::bulk::compress(&mt, level)?;
    w.write_all(&(mz.len() as u64).to_le_bytes())?;
    w.write_all(&mz)?;
    off += 8 + mz.len() as u64;

    let enc: Vec<Vec<u8>> = panel
        .blocks
        .par_iter()
        .map(|b| zstd::bulk::compress(&encode_block(b), level))
        .collect::<std::io::Result<_>>()?;
    let mut index = Vec::with_capacity(panel.blocks.len() * 32);
    for (b, z) in panel.blocks.iter().zip(&enc) {
        index.extend_from_slice(&(off + 8).to_le_bytes());
        index.extend_from_slice(&(z.len() as u64).to_le_bytes());
        index.extend_from_slice(&(b.start as u32).to_le_bytes());
        index.extend_from_slice(&(b.n_markers as u32).to_le_bytes());
        index.extend_from_slice(&panel.markers[b.start].pos.to_le_bytes());
        index.extend_from_slice(&panel.markers[b.start + b.n_markers - 1].pos.to_le_bytes());
        w.write_all(&(z.len() as u64).to_le_bytes())?;
        w.write_all(z)?;
        off += 8 + z.len() as u64;
    }
    let index_off = off;
    w.write_all(&index)?;
    w.write_all(&index_off.to_le_bytes())?;
    w.write_all(END)?;
    off += index.len() as u64 + 16;
    w.flush()?;
    Ok(off)
}

pub fn is_rref(path: &str) -> bool {
    let mut m = [0u8; 8];
    File::open(path).and_then(|mut f| f.read_exact(&mut m)).is_ok() && &m == MAGIC
}

pub fn read_header(path: &str) -> Result<RrefHeader> {
    let mut f = File::open(path).with_context(|| format!("opening {path}"))?;
    read_header_from(&mut f, path)
}

fn read_header_from(f: &mut File, path: &str) -> Result<RrefHeader> {
    let mut m = [0u8; 8];
    f.read_exact(&mut m)?;
    if &m != MAGIC {
        bail!("{path} is not a .rref file");
    }
    let mut l = [0u8; 8];
    f.read_exact(&mut l)?;
    let mut hj = vec![0u8; u64::from_le_bytes(l) as usize];
    f.read_exact(&mut hj)?;
    let h: RrefHeader = serde_json::from_slice(&hj)?;
    if h.format_version != 1 {
        bail!("{path}: unsupported .rref version {}", h.format_version);
    }
    Ok(h)
}

/// Load a panel, optionally only the blocks overlapping `region`, keeping the samples
/// for which `keep_sample` is true.
pub fn read(path: &str, region: Option<&Region>, keep_sample: &dyn Fn(&str) -> bool) -> Result<RefPanel> {
    let mut f = File::open(path).with_context(|| format!("opening {path}"))?;
    let h = read_header_from(&mut f, path)?;
    if let Some(rg) = region {
        if crate::util::norm_chrom(&rg.chrom) != crate::util::norm_chrom(&h.chrom) {
            bail!("{path} holds chromosome {}, region asks for {}", h.chrom, rg.chrom);
        }
    }
    let mut l = [0u8; 8];
    f.read_exact(&mut l)?;
    let mut mz = vec![0u8; u64::from_le_bytes(l) as usize];
    f.read_exact(&mut mz)?;
    let mt = zstd::stream::decode_all(&mz[..])?;
    let mut markers = Vec::with_capacity(h.n_markers);
    let mut i = 0;
    let mut pos = 0u32;
    for _ in 0..h.n_markers {
        pos += get_varint(&mt, &mut i)? as u32;
        let id = get_str(&mt, &mut i)?;
        let ref_allele = get_str(&mt, &mut i)?;
        let alt = get_str(&mt, &mut i)?;
        markers.push(Marker { pos, id, ref_allele, alt });
    }
    // block index from the footer
    let end = f.seek(SeekFrom::End(-16))?;
    let mut foot = [0u8; 16];
    f.read_exact(&mut foot)?;
    if &foot[8..] != END {
        bail!("{path}: missing end marker (truncated file?)");
    }
    let index_off = u64::from_le_bytes(foot[..8].try_into().unwrap());
    f.seek(SeekFrom::Start(index_off))?;
    let mut index = vec![0u8; (end - index_off) as usize];
    f.read_exact(&mut index)?;
    struct Ent {
        off: u64,
        len: u64,
        start: usize,
        first: u32,
        last: u32,
    }
    let ents: Vec<Ent> = index
        .chunks_exact(32)
        .map(|c| Ent {
            off: u64::from_le_bytes(c[0..8].try_into().unwrap()),
            len: u64::from_le_bytes(c[8..16].try_into().unwrap()),
            start: u32::from_le_bytes(c[16..20].try_into().unwrap()) as usize,
            first: u32::from_le_bytes(c[24..28].try_into().unwrap()),
            last: u32::from_le_bytes(c[28..32].try_into().unwrap()),
        })
        .filter(|e| region.is_none_or(|r| e.last >= r.start && e.first <= r.end))
        .collect();
    if ents.len() != h.n_blocks && region.is_none() {
        bail!("{path}: block index has {} entries, header says {}", ents.len(), h.n_blocks);
    }
    let mut raw = Vec::with_capacity(ents.len());
    for e in &ents {
        f.seek(SeekFrom::Start(e.off))?;
        let mut z = vec![0u8; e.len as usize];
        f.read_exact(&mut z)?;
        raw.push(z);
    }
    let first_marker = ents.first().map(|e| e.start).unwrap_or(0);
    let mut blocks: Vec<Block> = raw
        .par_iter()
        .zip(ents.par_iter())
        .map(|(z, e)| decode_block(&zstd::stream::decode_all(&z[..])?, e.start - first_marker, h.n_haps))
        .collect::<Result<_>>()?;
    let n_loaded: usize = blocks.iter().map(|b| b.n_markers).sum();
    let markers: Vec<Marker> = markers.drain(first_marker..first_marker + n_loaded).collect();
    let mut marker_block = vec![0u32; markers.len()];
    for (bi, b) in blocks.iter().enumerate() {
        for j in 0..b.n_markers {
            marker_block[b.start + j] = bi as u32;
        }
    }
    let mut hap_start = Vec::new();
    let mut acc = 0;
    for &p in &h.ploidy {
        hap_start.push(acc);
        acc += p as u32;
    }
    blocks.shrink_to_fit();
    let panel = RefPanel {
        chrom: h.chrom.clone(),
        samples: h.samples.clone(),
        ploidy: h.ploidy.clone(),
        hap_start,
        n_haps: h.n_haps,
        markers,
        blocks,
        marker_block,
        meta: h.meta.clone(),
    };
    let keep: Vec<bool> = h.samples.iter().map(|s| keep_sample(s)).collect();
    if keep.iter().all(|&k| k) {
        Ok(panel)
    } else {
        Ok(panel.subset_samples(&keep))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn roundtrip() {
        let (p, truth) = crate::panel::random_panel(60, 500, 300, 7);
        let dir = std::env::temp_dir().join(format!("rimpute-rref-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join("t.rref");
        let path = path.to_str().unwrap();
        write(&p, path, "test", 3).unwrap();
        assert!(is_rref(path));
        let q = read(path, None, &|_| true).unwrap();
        assert_eq!(q.markers, p.markers);
        for m in 0..500 {
            for h in 0..60 {
                assert_eq!(q.allele(h, m), truth[m][h]);
            }
        }
        // region load returns whole blocks covering it
        let r = Region { chrom: "22".into(), start: 200, end: 250 };
        let q = read(path, Some(&r), &|s| s != "S3").unwrap();
        assert_eq!(q.n_haps, 58);
        assert!(q.markers.first().unwrap().pos <= 200 && q.markers.last().unwrap().pos >= 250);
        let off = q.markers[0].pos as usize - 1;
        for m in 0..q.n_markers() {
            for h in 0..58 {
                let oh = if h < 6 { h } else { h + 2 };
                assert_eq!(q.allele(h, m), truth[m + off][oh]);
            }
        }
        std::fs::remove_dir_all(&dir).ok();
    }
}
