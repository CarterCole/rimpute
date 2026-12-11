//! PLINK `.map` genetic maps (`chrom id cM bp`), linear interpolation.

use crate::util::norm_chrom;
use anyhow::{bail, Context, Result};
use std::io::BufRead;

#[derive(Clone, Debug)]
pub struct GeneticMap {
    bp: Vec<f64>,
    cm: Vec<f64>,
}

impl GeneticMap {
    /// Read the rows for `chrom` from a PLINK map (whitespace separated; 4 columns).
    pub fn read_plink(path: &str, chrom: &str) -> Result<GeneticMap> {
        let f = std::fs::File::open(path).with_context(|| format!("opening map {path}"))?;
        let mut pts: Vec<(f64, f64)> = Vec::new();
        let mut chroms_seen = std::collections::BTreeSet::new();
        for (i, line) in std::io::BufReader::new(f).lines().enumerate() {
            let line = line?;
            let t: Vec<&str> = line.split_whitespace().collect();
            if t.is_empty() || t[0].starts_with('#') {
                continue;
            }
            if t.len() < 4 {
                bail!("{path}:{}: expected 4 columns (chrom id cM bp)", i + 1);
            }
            chroms_seen.insert(t[0].to_string());
            if norm_chrom(t[0]) != norm_chrom(chrom) {
                continue;
            }
            let cm: f64 = t[2].parse().with_context(|| format!("{path}:{}: bad cM", i + 1))?;
            let bp: f64 = t[3].parse().with_context(|| format!("{path}:{}: bad bp", i + 1))?;
            pts.push((bp, cm));
        }
        if pts.is_empty() {
            bail!("{path}: no rows for chromosome {chrom} (found {:?})", chroms_seen);
        }
        Self::from_points(pts)
    }

    pub fn from_points(mut pts: Vec<(f64, f64)>) -> Result<GeneticMap> {
        pts.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap());
        pts.dedup_by(|a, b| a.0 == b.0);
        // enforce non-decreasing cM
        let mut bp = Vec::with_capacity(pts.len());
        let mut cm = Vec::with_capacity(pts.len());
        let mut last = f64::NEG_INFINITY;
        for (b, c) in pts {
            let c = c.max(last);
            last = c;
            bp.push(b);
            cm.push(c);
        }
        if bp.len() == 1 {
            // a single point: assume 1 cM/Mb around it
            bp.push(bp[0] + 1e6);
            cm.push(cm[0] + 1.0);
        }
        Ok(GeneticMap { bp, cm })
    }

    /// Uniform 1 cM/Mb map, used when no map is given.
    pub fn uniform() -> GeneticMap {
        GeneticMap { bp: vec![0.0, 1e9], cm: vec![0.0, 1000.0] }
    }

    /// Genetic position (cM) of a base-pair position. Outside the map, extrapolate with
    /// the mean rate of the whole map.
    pub fn cm_at(&self, pos: u32) -> f64 {
        let p = pos as f64;
        let n = self.bp.len();
        let rate = ((self.cm[n - 1] - self.cm[0]) / (self.bp[n - 1] - self.bp[0])).max(1e-9);
        if p <= self.bp[0] {
            return self.cm[0] - (self.bp[0] - p) * rate;
        }
        if p >= self.bp[n - 1] {
            return self.cm[n - 1] + (p - self.bp[n - 1]) * rate;
        }
        let i = self.bp.partition_point(|&b| b <= p); // bp[i-1] <= p < bp[i]
        let (b0, b1, c0, c1) = (self.bp[i - 1], self.bp[i], self.cm[i - 1], self.cm[i]);
        c0 + (c1 - c0) * (p - b0) / (b1 - b0)
    }

    pub fn n_points(&self) -> usize {
        self.bp.len()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn interpolation() {
        let m = GeneticMap::from_points(vec![(1000.0, 0.0), (2000.0, 1.0), (3000.0, 1.5)]).unwrap();
        assert!((m.cm_at(1500) - 0.5).abs() < 1e-12);
        assert!((m.cm_at(2500) - 1.25).abs() < 1e-12);
        assert!((m.cm_at(2000) - 1.0).abs() < 1e-12);
        // extrapolation uses the mean rate 1.5 cM / 2000 bp
        assert!((m.cm_at(4000) - (1.5 + 0.75)).abs() < 1e-9);
        assert!(m.cm_at(500) < 0.0);
    }
}
