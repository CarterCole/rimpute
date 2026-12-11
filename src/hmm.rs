//! Haploid Li–Stephens HMM over composite reference haplotypes (forward–backward on the
//! typed markers), with expectation statistics for estimating the switch rate and the
//! allele mismatch (error) rate.

use crate::pbwt::{Composite, Cursor, HapMatrix};
use crate::vcf::MISSING;

#[derive(Clone, Copy, Debug)]
pub struct HmmParams {
    /// Allele mismatch probability.
    pub err: f64,
    /// Switch intensity per cM: P(switch between markers d cM apart) = 1 - exp(-rho d).
    pub rho: f64,
}

/// Switch probabilities between consecutive typed markers.
pub fn switch_probs(cm: &[f64], rho: f64) -> Vec<f32> {
    let mut r = Vec::with_capacity(cm.len());
    for w in cm.windows(2) {
        let d = (w[1] - w[0]).max(1e-6);
        r.push((-(-rho * d).exp_m1()).clamp(1e-7, 0.999) as f32);
    }
    r.push(0.0);
    r
}

/// Posterior state probabilities above a threshold at each typed marker, as
/// (reference haplotype, probability) pairs.
#[derive(Clone, Debug, Default)]
pub struct SparsePosterior {
    pub off: Vec<u32>,
    pub hap: Vec<u32>,
    pub p: Vec<f32>,
}

impl SparsePosterior {
    #[inline]
    pub fn at(&self, m: usize) -> (&[u32], &[f32]) {
        let (a, b) = (self.off[m] as usize, self.off[m + 1] as usize);
        (&self.hap[a..b], &self.p[a..b])
    }
}

#[derive(Clone, Copy, Debug, Default)]
pub struct EmStats {
    pub switch_expected: f64,
    pub switch_prior: f64,
    pub mismatch: f64,
    pub observed: f64,
}

impl EmStats {
    pub fn add(&mut self, o: &EmStats) {
        self.switch_expected += o.switch_expected;
        self.switch_prior += o.switch_prior;
        self.mismatch += o.mismatch;
        self.observed += o.observed;
    }
}

#[derive(Default)]
pub struct Scratch {
    b: Vec<f32>,
    f: Vec<f32>,
    x: Vec<u8>,
}

#[inline]
fn gather(mat: &HapMatrix, m: usize, haps: &[u32], out: &mut Vec<u8>) {
    out.clear();
    let row = mat.row(m);
    out.extend(haps.iter().map(|&h| ((row[(h >> 6) as usize] >> (h & 63)) & 1) as u8));
}

/// Forward–backward for one haplotype `y` (0/1/[`MISSING`] at each typed marker of the
/// window). `r[m]` is the switch probability between markers `m` and `m+1`.
pub fn posterior(
    y: &[u8],
    comp: &Composite,
    mat: &HapMatrix,
    r: &[f32],
    err: f32,
    thresh: f32,
    sc: &mut Scratch,
    stats: Option<&mut EmStats>,
) -> SparsePosterior {
    let n = y.len();
    let k = comp.n_slots();
    let mut out = SparsePosterior { off: Vec::with_capacity(n + 1), hap: Vec::new(), p: Vec::new() };
    out.off.push(0);
    if k == 0 || n == 0 {
        out.off.resize(n + 1, 0);
        return out;
    }
    let kf = k as f32;
    let lut = [1.0 - err, err];
    sc.b.clear();
    sc.b.resize(n * k, 0.0);
    // backward
    {
        let (head, _) = sc.b.split_at_mut(n * k);
        head[(n - 1) * k..].fill(1.0 / kf);
        let mut cur = Cursor::at_end(comp);
        for m in (0..n - 1).rev() {
            cur.retreat_to(m + 1);
            gather(mat, m + 1, &cur.haps, &mut sc.x);
            let (lo, hi) = head.split_at_mut((m + 1) * k);
            let bn = &hi[..k];
            let bm = &mut lo[m * k..];
            let yy = y[m + 1];
            let mut sum = 0.0f32;
            if yy == MISSING {
                for j in 0..k {
                    bm[j] = bn[j];
                    sum += bn[j];
                }
            } else {
                for j in 0..k {
                    let t = bn[j] * lut[(sc.x[j] ^ yy) as usize];
                    bm[j] = t;
                    sum += t;
                }
            }
            let rm = r[m];
            let stay = 1.0 - rm;
            let jump = rm / kf * sum;
            let mut tot = 0.0f32;
            for v in bm.iter_mut() {
                *v = stay * *v + jump;
                tot += *v;
            }
            let inv = 1.0 / tot;
            for v in bm.iter_mut() {
                *v *= inv;
            }
        }
    }
    // forward
    let mut st = EmStats::default();
    let want_stats = stats.is_some();
    sc.f.clear();
    sc.f.resize(k, 1.0 / kf);
    let mut cur = Cursor::forward(comp);
    let mut post = vec![0f32; k];
    for m in 0..n {
        cur.advance_to(m);
        gather(mat, m, &cur.haps, &mut sc.x);
        let yy = y[m];
        let bm = &sc.b[m * k..(m + 1) * k];
        if m > 0 {
            let rm = r[m - 1];
            let stay = 1.0 - rm;
            let jump = rm / kf; // f is normalised
            if want_stats {
                // E[switch]: P(switch | data) = (r/K * sum(e*b)) / sum(((1-r) f + r/K) e b)
                let (mut s_eb, mut s_feb) = (0.0f64, 0.0f64);
                for j in 0..k {
                    let e = if yy == MISSING { 1.0 } else { lut[(sc.x[j] ^ yy) as usize] };
                    let eb = (e * bm[j]) as f64;
                    s_eb += eb;
                    s_feb += sc.f[j] as f64 * eb;
                }
                let z = stay as f64 * s_feb + jump as f64 * s_eb;
                if z > 0.0 {
                    st.switch_expected += jump as f64 * s_eb / z;
                }
                st.switch_prior += rm as f64;
            }
            for v in sc.f.iter_mut() {
                *v = stay * *v + jump;
            }
        }
        if yy != MISSING {
            for j in 0..k {
                sc.f[j] *= lut[(sc.x[j] ^ yy) as usize];
            }
        }
        let s: f32 = sc.f.iter().sum();
        let inv = 1.0 / s;
        sc.f.iter_mut().for_each(|v| *v *= inv);
        let mut tot = 0.0f32;
        for j in 0..k {
            post[j] = sc.f[j] * bm[j];
            tot += post[j];
        }
        let inv = 1.0 / tot;
        let cut = thresh * tot;
        for j in 0..k {
            if post[j] >= cut {
                out.hap.push(cur.haps[j]);
                out.p.push(post[j] * inv);
            }
        }
        if want_stats && yy != MISSING {
            let mut mm = 0.0f64;
            for j in 0..k {
                if sc.x[j] != yy {
                    mm += (post[j] * inv) as f64;
                }
            }
            st.mismatch += mm;
            st.observed += 1.0;
        }
        out.off.push(out.hap.len() as u32);
    }
    if let Some(s) = stats {
        s.add(&st);
    }
    out
}

/// Update parameters from expectation statistics (one EM-style step).
pub fn update_params(p: HmmParams, s: &EmStats) -> HmmParams {
    let mut q = p;
    if s.switch_prior > 0.0 && s.switch_expected > 0.0 {
        q.rho = (p.rho * s.switch_expected / s.switch_prior).clamp(1e-3, 1e4);
    }
    if s.observed > 0.0 {
        q.err = (s.mismatch / s.observed).clamp(1e-5, 0.05);
    }
    q
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::pbwt::Composite;

    #[test]
    fn posterior_prefers_matching_state() {
        // 3 reference haplotypes over 6 markers; query copies hap 0 then hap 2
        let refs = ["000111", "010101", "111000"];
        let mut mat = HapMatrix::new(6, 3);
        for (h, p) in refs.iter().enumerate() {
            for (i, c) in p.bytes().enumerate() {
                mat.set(i, h, c - b'0');
            }
        }
        let comp = Composite { init: vec![0, 1, 2], events: vec![] };
        let y = [0u8, 0, 0, 0, 0, 0];
        let r = switch_probs(&[0.0, 1.0, 2.0, 3.0, 4.0, 5.0], 0.5);
        let mut sc = Scratch::default();
        let mut st = EmStats::default();
        let post = posterior(&y, &comp, &mat, &r, 0.01, 0.0, &mut sc, Some(&mut st));
        for m in 0..6 {
            let (h, p) = post.at(m);
            let total: f32 = p.iter().sum();
            assert!((total - 1.0).abs() < 1e-4);
            let best = h[p.iter().enumerate().max_by(|a, b| a.1.partial_cmp(b.1).unwrap()).unwrap().0];
            let want = if m < 3 { 0 } else { 2 };
            assert_eq!(best, want, "marker {m}");
        }
        assert!(st.switch_expected > 0.5 && st.switch_expected < 5.0, "{}", st.switch_expected);
        // missing data everywhere gives the prior
        let post = posterior(&[MISSING; 6], &comp, &mat, &r, 0.01, 0.0, &mut sc, None);
        for m in 0..6 {
            for &p in post.at(m).1 {
                assert!((p - 1.0 / 3.0).abs() < 1e-4);
            }
        }
    }
}
