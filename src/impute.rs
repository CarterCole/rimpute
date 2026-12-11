//! Imputation in overlapping windows.
//!
//! For each window the target haplotypes' HMM states are chosen by PBWT among the
//! reference haplotypes, the HMM runs on the typed markers only, and allele probabilities
//! at the reference markers between two typed markers come from the state probabilities at
//! the flanking typed markers, interpolated linearly in genetic distance (as Beagle does).
//! The sums run over distinct reference sequences of each panel block rather than over
//! haplotypes, and only over states whose posterior is above a small threshold.

use crate::hmm::{posterior, switch_probs, EmStats, HmmParams, Scratch, SparsePosterior};
use crate::panel::RefPanel;
use crate::pbwt::{find_neighbours, make_steps, Composite, HapMatrix};
use rayon::prelude::*;

#[derive(Clone, Debug)]
pub struct ImputeParams {
    pub states: usize,
    pub neighbours: usize,
    pub step_cm: f64,
    pub window_cm: f64,
    pub overlap_cm: f64,
    pub thresh: f32,
}

impl Default for ImputeParams {
    fn default() -> Self {
        ImputeParams { states: 1600, neighbours: 8, step_cm: 0.1, window_cm: 40.0, overlap_cm: 4.0, thresh: 1e-4 }
    }
}

#[derive(Clone, Debug, PartialEq)]
pub struct Window {
    /// Typed markers `[t0, t1)` used by the HMM.
    pub t0: usize,
    pub t1: usize,
    /// Reference markers `[core_start, core_end)` written from this window.
    pub core_start: usize,
    pub core_end: usize,
}

/// Split typed markers into overlapping windows of about `window_cm`.
pub fn plan_windows(typed_cm: &[f64], typed_ref: &[usize], n_ref: usize, window_cm: f64, overlap_cm: f64) -> Vec<Window> {
    let n = typed_cm.len();
    let mut out = Vec::new();
    if n == 0 {
        return out;
    }
    let mut t0 = 0;
    let mut core_start = 0;
    loop {
        let mut t1 = typed_cm.partition_point(|&c| c <= typed_cm[t0] + window_cm).max(t0 + 2).min(n);
        if t1 >= n || typed_cm[n - 1] - typed_cm[t0] <= window_cm * 1.25 {
            t1 = n;
        }
        if t1 == n {
            out.push(Window { t0, t1, core_start, core_end: n_ref });
            break;
        }
        let next = typed_cm.partition_point(|&c| c < typed_cm[t1 - 1] - overlap_cm).clamp(t0 + 1, t1 - 1);
        let boundary = ((next + t1) / 2).clamp(next, t1 - 1);
        let core_end = typed_ref[boundary];
        out.push(Window { t0, t1, core_start, core_end });
        core_start = core_end;
        t0 = next;
    }
    out
}

/// Per-thread buffers for interpolation.
struct Interp {
    /// Per distinct sequence of the current block: summed posterior of the left and
    /// right typed marker (normalised once both are in).
    w: Vec<[f32; 2]>,
    touched: Vec<u16>,
}

impl Interp {
    fn new() -> Interp {
        Interp { w: vec![[0.0; 2]; 65536], touched: Vec::new() }
    }
}

#[inline]
fn accumulate(hap2seq: &[u16], haps: &[u32], p: &[f32], lane: usize, ip: &mut Interp) -> f32 {
    let mut tot = 0.0;
    for (&h, &x) in haps.iter().zip(p) {
        let s = hap2seq[h as usize];
        let e = &mut ip.w[s as usize];
        if e[0] == 0.0 && e[1] == 0.0 {
            ip.touched.push(s);
        }
        e[lane] += x;
        tot += x;
    }
    tot
}

/// Summed (left, right) weight of the sequences carrying ALT at a marker with
/// minority-allele carriers `c`.
#[inline]
fn carrier_sum(c: &[u16], is_ref: bool, ip: &Interp) -> (f32, f32) {
    let (mut l, mut r) = (0.0f32, 0.0f32);
    if c.len() <= ip.touched.len() {
        for &s in c {
            let e = ip.w[s as usize];
            l += e[0];
            r += e[1];
        }
    } else {
        for &s in &ip.touched {
            if c.binary_search(&s).is_ok() {
                let e = ip.w[s as usize];
                l += e[0];
                r += e[1];
            }
        }
    }
    if is_ref { (1.0 - l, 1.0 - r) } else { (l, r) }
}

/// ALT probabilities of one haplotype at reference markers `[a, b)`, all strictly between
/// typed markers with posteriors `left` and `right` at genetic positions `cl`, `cr`.
#[allow(clippy::too_many_arguments)]
fn interpolate(
    panel: &RefPanel,
    cm: &[f64],
    a: usize,
    b: usize,
    left: (&[u32], &[f32]),
    right: (&[u32], &[f32]),
    cl: f64,
    cr: f64,
    out: &mut [u16],
    ip: &mut Interp,
) {
    let mut j = a;
    let span = cr - cl;
    while j < b {
        let blk = &panel.blocks[panel.marker_block[j] as usize];
        let end = b.min(blk.start + blk.n_markers);
        let totl = accumulate(&blk.hap2seq, left.0, left.1, 0, ip);
        let totr = accumulate(&blk.hap2seq, right.0, right.1, 1, ip);
        let (il, ir) = (if totl > 0.0 { 1.0 / totl } else { 0.0 }, if totr > 0.0 { 1.0 / totr } else { 0.0 });
        for &s in &ip.touched {
            let e = &mut ip.w[s as usize];
            e[0] *= il;
            e[1] *= ir;
        }
        for jj in j..end {
            let (c, is_ref) = blk.carriers(jj - blk.start);
            let (al, ar) = carrier_sum(c, is_ref, ip);
            let wl = if span > 1e-12 { ((cr - cm[jj]) / span).clamp(0.0, 1.0) as f32 } else { 0.5 };
            let p = (wl * al + (1.0 - wl) * ar).clamp(0.0, 1.0);
            out[jj - a] = (p * 65535.0 + 0.5) as u16;
        }
        for &s in &ip.touched {
            ip.w[s as usize] = [0.0; 2];
        }
        ip.touched.clear();
        j = end;
    }
}

pub struct WindowInput<'a> {
    pub panel: &'a RefPanel,
    /// Reference marker of each typed marker.
    pub typed_ref: &'a [usize],
    pub typed_cm: &'a [f64],
    /// cM of every reference marker.
    pub cm: &'a [f64],
    /// Typed markers × reference haplotypes.
    pub refmat: &'a HapMatrix,
    /// Phased target haplotypes: `haps[t * n_haps + h]`.
    pub haps: &'a [u8],
    pub n_target_haps: usize,
    /// Haplotypes to skip (second haplotype of haploid samples).
    pub skip: &'a [bool],
}

/// Build the HMM inputs for one window: matrix with target columns, steps, neighbours.
fn prepare(inp: &WindowInput, w: &Window, ip: &ImputeParams) -> (HapMatrix, Vec<usize>, crate::pbwt::Neighbours) {
    let n_ref = inp.refmat.n_haps;
    let nh = inp.n_target_haps;
    let mut mat = inp.refmat.slice_with_extra(w.t0, w.t1, nh);
    for t in w.t0..w.t1 {
        for h in 0..nh {
            mat.set(t - w.t0, n_ref + h, inp.haps[t * nh + h]);
        }
    }
    let steps = make_steps(&inp.typed_cm[w.t0..w.t1], ip.step_cm);
    let mut group: Vec<u32> = (0..n_ref as u32).collect();
    group.extend((0..nh).map(|h| (n_ref + h / 2) as u32));
    let mut eligible = vec![true; n_ref];
    eligible.extend(std::iter::repeat_n(false, nh));
    let queries: Vec<u32> = (n_ref as u32..(n_ref + nh) as u32).collect();
    let nb = find_neighbours(&mat, &steps, &queries, &eligible, &group, ip.neighbours);
    (mat, steps, nb)
}

fn hap_posterior(
    inp: &WindowInput,
    w: &Window,
    mat: &HapMatrix,
    steps: &[usize],
    nb: &crate::pbwt::Neighbours,
    r: &[f32],
    h: usize,
    hp: HmmParams,
    ip: &ImputeParams,
    sc: &mut Scratch,
    stats: Option<&mut EmStats>,
) -> SparsePosterior {
    let nh = inp.n_target_haps;
    let comp = Composite::build(steps, ip.states, |s| nb.get(s, h).to_vec().into_iter());
    let y: Vec<u8> = (w.t0..w.t1).map(|t| inp.haps[t * nh + h]).collect();
    posterior(&y, &comp, mat, r, hp.err as f32, ip.thresh, sc, stats)
}

/// Estimate switch rate and error rate with a few EM rounds on a subset of haplotypes in
/// the given window.
pub fn estimate_params(inp: &WindowInput, w: &Window, ip: &ImputeParams, mut hp: HmmParams, rounds: usize, max_haps: usize) -> (HmmParams, Vec<HmmParams>) {
    let (mat, steps, nb) = prepare(inp, w, ip);
    let haps: Vec<usize> = (0..inp.n_target_haps).filter(|&h| !inp.skip[h]).take(max_haps).collect();
    let mut trace = Vec::new();
    for _ in 0..rounds {
        let r = switch_probs(&inp.typed_cm[w.t0..w.t1], hp.rho);
        let st = haps
            .par_iter()
            .map_init(Scratch::default, |sc, &h| {
                let mut s = EmStats::default();
                hap_posterior(inp, w, &mat, &steps, &nb, &r, h, hp, ip, sc, Some(&mut s));
                s
            })
            .reduce(EmStats::default, |mut a, b| {
                a.add(&b);
                a
            });
        hp = crate::hmm::update_params(hp, &st);
        trace.push(hp);
    }
    (hp, trace)
}

/// Impute one window. Returns, per target haplotype, ALT probabilities (scaled to u16) for
/// the reference markers `[core_start, core_end)`; skipped haplotypes get an empty vector.
pub fn impute_window(inp: &WindowInput, w: &Window, ip: &ImputeParams, hp: HmmParams) -> Vec<Vec<u16>> {
    let (mat, steps, nb) = prepare(inp, w, ip);
    let r = switch_probs(&inp.typed_cm[w.t0..w.t1], hp.rho);
    let nh = inp.n_target_haps;
    let nt = w.t1 - w.t0;
    let (cs, ce) = (w.core_start, w.core_end);
    (0..nh)
        .into_par_iter()
        .map_init(
            || (Scratch::default(), Interp::new()),
            |(sc, ipb), h| {
                if inp.skip[h] {
                    return Vec::new();
                }
                let post = hap_posterior(inp, w, &mat, &steps, &nb, &r, h, hp, ip, sc, None);
                let mut out = vec![0u16; ce - cs];
                let tr = &inp.typed_ref[w.t0..w.t1];
                let tcm = &inp.typed_cm[w.t0..w.t1];
                // markers before the first typed marker of the window
                if cs < tr[0] {
                    let e = tr[0].min(ce);
                    let p0 = post.at(0);
                    interpolate(inp.panel, inp.cm, cs, e, p0, p0, tcm[0], tcm[0], &mut out[..e - cs], ipb);
                }
                for i in 0..nt {
                    let lo = tr[i];
                    if lo >= ce {
                        break;
                    }
                    if lo >= cs {
                        out[lo - cs] = inp.haps[(w.t0 + i) * nh + h] as u16 * 65535;
                    }
                    let hi = if i + 1 < nt { tr[i + 1] } else { ce.max(lo + 1) };
                    let (a, b) = ((lo + 1).max(cs), hi.min(ce));
                    if a >= b {
                        continue;
                    }
                    let (pl, pr, cl, cr) = if i + 1 < nt {
                        (post.at(i), post.at(i + 1), tcm[i], tcm[i + 1])
                    } else {
                        (post.at(i), post.at(i), tcm[i], tcm[i])
                    };
                    interpolate(inp.panel, inp.cm, a, b, pl, pr, cl, cr, &mut out[a - cs..b - cs], ipb);
                }
                out
            },
        )
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn windows_cover_everything_once() {
        let cm: Vec<f64> = (0..1000).map(|i| i as f64 * 0.1).collect(); // 100 cM
        let tr: Vec<usize> = (0..1000).map(|i| i * 10 + 5).collect();
        let ws = plan_windows(&cm, &tr, 10_010, 30.0, 3.0);
        assert!(ws.len() >= 3);
        assert_eq!(ws[0].core_start, 0);
        assert_eq!(ws.last().unwrap().core_end, 10_010);
        for p in ws.windows(2) {
            assert_eq!(p[0].core_end, p[1].core_start);
            assert!(p[1].t0 < p[0].t1, "windows overlap");
            // the core boundary lies inside both windows' typed ranges
            assert!(p[0].core_end > tr[p[1].t0] && p[0].core_end <= tr[p[0].t1 - 1]);
        }
        let one = plan_windows(&cm[..10], &tr[..10], 200, 30.0, 3.0);
        assert_eq!(one, vec![Window { t0: 0, t1: 10, core_start: 0, core_end: 200 }]);
    }
}
