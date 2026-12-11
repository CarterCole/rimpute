//! Phasing of the target genotypes at typed markers.
//!
//! Each iteration picks HMM states for each sample from PBWT neighbours of its two current
//! haplotypes (reference haplotypes and the other targets' current estimates), then
//! revisits every heterozygote in one forward sweep. With forward vectors `F1`, `F2` of
//! the two haplotypes up to a heterozygote and backward vectors `B1`, `B2` from it to the
//! end, keeping the phase has likelihood `(F1·B1)(F2·B2)` and switching it (exchanging
//! everything downstream) `(F1·B2)(F2·B1)`; the larger wins. This is the haplotype-HMM
//! update used by Beagle 5, which fixes switch errors as whole blocks. Missing genotypes
//! are filled from the posterior allele probabilities.

use crate::hmm::{switch_probs, HmmParams};
use crate::pbwt::{find_neighbours, make_steps, Composite, Cursor, HapMatrix};
use crate::target::Target;
use crate::vcf::{ABSENT, MISSING};
use rayon::prelude::*;

#[derive(Clone, Debug)]
pub struct PhaseParams {
    pub iterations: usize,
    pub states: usize,
    pub neighbours: usize,
    pub step_cm: f64,
    pub seed: u64,
    /// Genotype-compatible reference haplotypes per step and direction.
    pub compat: usize,
    /// Alternate the sweep direction between iterations.
    pub alternate: bool,
}

impl Default for PhaseParams {
    fn default() -> Self {
        PhaseParams { iterations: 10, states: 280, neighbours: 4, step_cm: 0.1, seed: 1, compat: 8, alternate: true }
    }
}

const HET: u8 = 1;

/// Genotype class per typed marker and sample.
fn genotype_classes(t: &Target) -> Vec<u8> {
    let ns = t.n_samples();
    let mut g = vec![MISSING; t.n_markers() * ns];
    for m in 0..t.n_markers() {
        for s in 0..ns {
            let a = t.allele(m, 2 * s);
            let b = t.allele(m, 2 * s + 1);
            g[m * ns + s] = if a == MISSING || b == MISSING {
                MISSING
            } else if b == ABSENT {
                2 * a // haploid: treat as homozygous
            } else {
                a + b
            };
        }
    }
    g
}

/// How to start and whether to change the input phase.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PhaseMode {
    /// Random initial phase at heterozygotes.
    Random,
    /// Start from the phase given in the input (where phased), then iterate.
    StartFromInput,
    /// Keep the input phase; only fill missing genotypes.
    Fixed,
}

pub struct PhaseResult {
    /// `haps[m * 2n + h]`, alleles 0/1 at every typed marker (missing ones filled).
    pub haps: Vec<u8>,
    pub switches_per_iteration: Vec<usize>,
}

/// Phase `target` against `refmat` (typed markers × reference haplotypes).
pub fn phase(
    target: &Target,
    refmat: &HapMatrix,
    cm: &[f64],
    hmm: HmmParams,
    pp: &PhaseParams,
    mode: PhaseMode,
    mut on_iter: impl FnMut(usize, usize),
) -> PhaseResult {
    let ns = target.n_samples();
    let nm = target.n_markers();
    let nh = 2 * ns;
    let n_ref = refmat.n_haps;
    let g = genotype_classes(target);
    // initial haplotypes
    let mut haps = vec![0u8; nm * nh];
    let mut rng = crate::util::Rng64::new(pp.seed);
    for m in 0..nm {
        let row = refmat.row(m);
        let ones: u32 = row.iter().map(|w| w.count_ones()).sum();
        let common_alt = (ones as usize) * 2 > n_ref;
        for s in 0..ns {
            let (a, b) = (target.allele(m, 2 * s), target.allele(m, 2 * s + 1));
            let (x, y) = match g[m * ns + s] {
                MISSING => (common_alt as u8, common_alt as u8),
                HET => {
                    if mode != PhaseMode::Random || rng.next_bool() {
                        (a, b)
                    } else {
                        (b, a)
                    }
                }
                c => (c / 2, c / 2),
            };
            haps[m * nh + 2 * s] = x;
            haps[m * nh + 2 * s + 1] = y;
        }
    }
    // Marker order for each sweep direction: forward and reversed. Alternating the sweep
    // direction lets each half of the chromosome be decided with fresh information.
    struct Dir {
        order: Vec<usize>,
        r: Vec<f32>,
        steps: Vec<usize>,
        refmat: HapMatrix,
        compat: Vec<Vec<u32>>,
    }
    let make_dir = |rev: bool| -> Dir {
        let order: Vec<usize> = if rev { (0..nm).rev().collect() } else { (0..nm).collect() };
        let dcm: Vec<f64> = order.iter().map(|&m| if rev { cm[nm - 1] - cm[m] } else { cm[m] }).collect();
        let rm = if rev { refmat.reorder(&order) } else { refmat.clone() };
        let steps = make_steps(&dcm, pp.step_cm);
        let compat = (0..ns)
            .into_par_iter()
            .map(|s| {
                let gs: Vec<u8> = order.iter().map(|&m| g[m * ns + s]).collect();
                compatible_candidates(&rm, n_ref, &gs, &steps, pp.compat)
            })
            .collect();
        Dir { r: switch_probs(&dcm, hmm.rho), steps, refmat: rm, compat, order }
    };
    let alternate = pp.alternate && mode != PhaseMode::Fixed;
    let dirs: Vec<Dir> = if alternate { vec![make_dir(false), make_dir(true)] } else { vec![make_dir(false)] };
    let mut group: Vec<u32> = (0..n_ref as u32).collect();
    group.extend((0..nh).map(|h| (n_ref + h / 2) as u32));
    let targets_as_states = std::env::var("RIMPUTE_NO_TARGET_STATES").is_err();
    let mut eligible = vec![true; n_ref];
    eligible.extend(std::iter::repeat_n(targets_as_states, nh));
    let queries: Vec<u32> = (n_ref as u32..(n_ref + nh) as u32).collect();
    let iterations = if mode == PhaseMode::Fixed { 1 } else { pp.iterations.max(1) };
    let cper = 2 * pp.compat;
    let mut switches_per_iteration = Vec::new();
    for it in 0..iterations {
        let d = &dirs[it % dirs.len()];
        let mut mat = d.refmat.slice_with_extra(0, nm, nh);
        for (i, &m) in d.order.iter().enumerate() {
            for h in 0..nh {
                mat.set(i, n_ref + h, haps[m * nh + h]);
            }
        }
        let nb = find_neighbours(&mat, &d.steps, &queries, &eligible, &group, pp.neighbours);
        let allow_switch = mode != PhaseMode::Fixed;
        let results: Vec<(Vec<u8>, Vec<u8>, usize)> = (0..ns)
            .into_par_iter()
            .map(|s| {
                let comp = Composite::build(&d.steps, pp.states, |st| {
                    let a = nb.get(st, 2 * s);
                    let b = nb.get(st, 2 * s + 1);
                    let c = &d.compat[s][st * cper..(st + 1) * cper];
                    // genotype-compatible set first, then both haplotypes' neighbours interleaved
                    let mut v: Vec<u32> = Vec::with_capacity(a.len() * 2 + c.len());
                    v.extend_from_slice(c);
                    v.extend(a.iter().zip(b.iter()).flat_map(|(x, y)| [*x, *y]));
                    v.into_iter()
                });
                let mut ha: Vec<u8> = d.order.iter().map(|&m| haps[m * nh + 2 * s]).collect();
                let mut hb: Vec<u8> = d.order.iter().map(|&m| haps[m * nh + 2 * s + 1]).collect();
                let gs: Vec<u8> = d.order.iter().map(|&m| g[m * ns + s]).collect();
                let sw = phase_sample(&mut ha, &mut hb, &gs, &comp, &mat, &d.r, hmm.err as f32, allow_switch);
                (ha, hb, sw)
            })
            .collect();
        let mut switches = 0;
        for (s, (ha, hb, sw)) in results.into_iter().enumerate() {
            switches += sw;
            for (i, &m) in d.order.iter().enumerate() {
                haps[m * nh + 2 * s] = ha[i];
                haps[m * nh + 2 * s + 1] = hb[i];
            }
        }
        switches_per_iteration.push(switches);
        on_iter(it + 1, switches);
    }
    // haploid samples: second haplotype mirrors the first
    for s in 0..ns {
        if target.ploidy[s] == 1 {
            for m in 0..nm {
                haps[m * nh + 2 * s + 1] = haps[m * nh + 2 * s];
            }
        }
    }
    PhaseResult { haps, switches_per_iteration }
}

/// Reference haplotypes with the longest runs free of opposite homozygotes, ending at
/// each step end (forward) and starting at each step start (backward). These do not
/// depend on the current phase estimate, so they keep the state space honest while the
/// phase is still wrong. Returns `2 * l` haplotypes per step (`u32::MAX` padding).
pub fn compatible_candidates(refmat: &HapMatrix, n_ref: usize, g: &[u8], steps: &[usize], l: usize) -> Vec<u32> {
    // A reference haplotype's run of compatibility restarts at every opposite
    // homozygote. Ranking by run start (forward) or run end (backward) is the
    // same as ordering by "last conflict seen", so the haplotypes are kept in a
    // linked list in that order: a conflict moves a haplotype to the tail and the
    // longest runs are read off the head. Ties keep index order, as a sort on
    // (start, index) would.
    let n = g.len();
    let n_steps = steps.len() - 1;
    let per = 2 * l;
    let mut out = vec![u32::MAX; n_steps * per];
    if n_ref == 0 {
        return out;
    }
    let words = n_ref.div_ceil(64);
    let last_mask = if n_ref % 64 == 0 { u64::MAX } else { (1u64 << (n_ref % 64)) - 1 };
    let k = l.min(n_ref);
    let mut list = Lru::new(n_ref);
    let mut step = 0;
    for m in 0..n {
        if g[m] == 0 || g[m] == 2 {
            touch_conflicts(&mut list, refmat.row(m), g[m] == 2, words, last_mask);
        }
        if m + 1 == steps[step + 1] {
            list.head_into(&mut out[step * per..step * per + k]);
            step += 1;
        }
    }
    let mut list = Lru::new(n_ref);
    let mut step = n_steps;
    for m in (0..n).rev() {
        if g[m] == 0 || g[m] == 2 {
            touch_conflicts(&mut list, refmat.row(m), g[m] == 2, words, last_mask);
        }
        if m == steps[step - 1] {
            step -= 1;
            list.head_into(&mut out[step * per + l..step * per + l + k]);
        }
    }
    out
}

fn touch_conflicts(list: &mut Lru, row: &[u64], hom_alt: bool, words: usize, last_mask: u64) {
    for wi in 0..words {
        let mut c = if hom_alt { !row[wi] } else { row[wi] };
        if wi == words - 1 {
            c &= last_mask;
        }
        while c != 0 {
            let b = c.trailing_zeros() as usize;
            list.to_tail((wi * 64 + b) as u32);
            c &= c - 1;
        }
    }
}

/// Doubly linked list over 0..n in least-recently-touched order.
struct Lru {
    prev: Vec<u32>,
    next: Vec<u32>,
    head: u32,
    tail: u32,
}

impl Lru {
    const NIL: u32 = u32::MAX;
    fn new(n: usize) -> Self {
        let prev = (0..n as u32).map(|i| if i == 0 { Self::NIL } else { i - 1 }).collect();
        let next = (0..n as u32).map(|i| if i + 1 == n as u32 { Self::NIL } else { i + 1 }).collect();
        Lru { prev, next, head: 0, tail: n as u32 - 1 }
    }
    #[inline]
    fn to_tail(&mut self, h: u32) {
        if h == self.tail {
            return;
        }
        let (p, nx) = (self.prev[h as usize], self.next[h as usize]);
        if p == Self::NIL {
            self.head = nx;
        } else {
            self.next[p as usize] = nx;
        }
        self.prev[nx as usize] = p;
        self.prev[h as usize] = self.tail;
        self.next[h as usize] = Self::NIL;
        self.next[self.tail as usize] = h;
        self.tail = h;
    }
    fn head_into(&self, out: &mut [u32]) {
        let mut h = self.head;
        for o in out.iter_mut() {
            *o = h;
            h = self.next[h as usize];
        }
    }
}


/// One forward sweep of phase decisions for one sample. Returns the number of switches.
#[allow(clippy::too_many_arguments)]
pub fn phase_sample(
    ha: &mut [u8],
    hb: &mut [u8],
    g: &[u8],
    comp: &Composite,
    mat: &HapMatrix,
    r: &[f32],
    err: f32,
    allow_switch: bool,
) -> usize {
    let n = g.len();
    let k = comp.n_slots();
    if k == 0 || n == 0 {
        return 0;
    }
    let kf = k as f32;
    // Vectors are kept unnormalised between steps: every comparison below uses
    // each forward and each backward vector once per option, so scale cancels.
    let stored: Vec<u32> = {
        let mut idx = vec![u32::MAX; n];
        let mut c = 0;
        for m in 0..n {
            if g[m] == HET || g[m] == MISSING {
                idx[m] = c;
                c += 1;
            }
        }
        idx
    };
    let n_store = stored.iter().filter(|&&x| x != u32::MAX).count();
    let mut sa = vec![0f32; n_store * k];
    let mut sb = vec![0f32; n_store * k];
    let mut x = vec![0f32; k];
    let gather = |m: usize, haps: &[u32], out: &mut [f32]| {
        let row = mat.row(m);
        for (o, &h) in out.iter_mut().zip(haps) {
            *o = ((row[(h >> 6) as usize] >> (h & 63)) & 1) as f32;
        }
    };
    // backward: B_m(k) = P(alleles m..end | state k at m), for both haplotypes
    {
        let mut ba = vec![1f32; k];
        let mut bb = vec![1f32; k];
        let (mut sum_a, mut sum_b) = (kf, kf);
        let mut cur = Cursor::at_end(comp);
        for m in (0..n).rev() {
            cur.retreat_to(m);
            gather(m, &cur.haps, &mut x);
            if m + 1 < n {
                let rm = r[m];
                transition(&mut ba, (1.0 - rm) / sum_a, rm / kf);
                transition(&mut bb, (1.0 - rm) / sum_b, rm / kf);
                (sum_a, sum_b) = (1.0, 1.0);
            }
            // stored *before* the emission at m, so a decision can weigh either
            // allele at m against either suffix
            if stored[m] != u32::MAX {
                let o = stored[m] as usize * k;
                sa[o..o + k].copy_from_slice(&ba);
                sb[o..o + k].copy_from_slice(&bb);
            }
            if g[m] != MISSING {
                sum_a = emit(&mut ba, &x, ha[m], err);
                sum_b = emit(&mut bb, &x, hb[m], err);
            }
        }
    }
    // forward with decisions
    let mut fa = vec![1.0 / kf; k];
    let mut fb = vec![1.0 / kf; k];
    let mut swapped = false;
    let mut switches = 0;
    let mut cur = Cursor::forward(comp);
    let (oa, ob) = (ha.to_vec(), hb.to_vec());
    let (e0, e1) = (1.0 - err, err);
    for m in 0..n {
        cur.advance_to(m);
        gather(m, &cur.haps, &mut x);
        let (mut a, mut b) = if swapped { (ob[m], oa[m]) } else { (oa[m], ob[m]) };
        let (mut sum_a, mut sum_b) = (1.0, 1.0);
        let mut emitted = false;
        if stored[m] != u32::MAX {
            let o = stored[m] as usize * k;
            let (b_a, b_b) = (&sa[o..o + k], &sb[o..o + k]);
            let (b1, b2) = if swapped { (b_b, b_a) } else { (b_a, b_b) };
            if g[m] == HET && allow_switch {
                // four choices: alleles at m (as is / exchanged) x suffix (as is / exchanged)
                let s = cross_sums(&fa, &fb, b1, b2, &x);
                // s[i] = (total, carriers of allele 1) for (fa,b1), (fa,b2), (fb,b1), (fb,b2)
                let d = |i: usize, al: u8| -> f32 {
                    let (tot, one) = s[i];
                    if al == 0 { e0 * (tot - one) + e1 * one } else { e1 * (tot - one) + e0 * one }
                };
                let keep = d(0, a) * d(3, b);
                let swap_all = d(1, b) * d(2, a);
                let flip_one = d(0, b) * d(3, a);
                let swap_after = d(1, a) * d(2, b);
                let best = keep.max(swap_all).max(flip_one).max(swap_after);
                if best > keep {
                    switches += 1;
                    if best == swap_all {
                        swapped = !swapped;
                        std::mem::swap(&mut a, &mut b);
                    } else if best == flip_one {
                        std::mem::swap(&mut a, &mut b);
                    } else {
                        swapped = !swapped;
                    }
                }
            } else if g[m] == MISSING {
                ha[m] = (allele_prob(&fa, b1, &x) > 0.5) as u8;
                hb[m] = (allele_prob(&fb, b2, &x) > 0.5) as u8;
                emitted = true;
            }
        }
        if !emitted {
            ha[m] = a;
            hb[m] = b;
            sum_a = emit(&mut fa, &x, a, err);
            sum_b = emit(&mut fb, &x, b, err);
        }
        if m + 1 < n {
            let rm = r[m];
            transition(&mut fa, (1.0 - rm) / sum_a, rm / kf);
            transition(&mut fb, (1.0 - rm) / sum_b, rm / kf);
        }
    }
    switches
}

const LANES: usize = 8;

/// Multiplies in the emission for `allele` against slot alleles `x` (0.0/1.0);
/// returns the new sum.
#[inline]
fn emit(f: &mut [f32], x: &[f32], allele: u8, err: f32) -> f32 {
    let (c0, c1) = if allele == 0 { (1.0 - err, 2.0 * err - 1.0) } else { (err, 1.0 - 2.0 * err) };
    let mut acc = [0f32; LANES];
    let mut fc = f.chunks_exact_mut(LANES);
    let mut xc = x.chunks_exact(LANES);
    for (fv, xv) in (&mut fc).zip(&mut xc) {
        for l in 0..LANES {
            fv[l] *= c0 + c1 * xv[l];
            acc[l] += fv[l];
        }
    }
    let mut t: f32 = acc.iter().sum();
    for (fv, &xv) in fc.into_remainder().iter_mut().zip(xc.remainder()) {
        *fv *= c0 + c1 * xv;
        t += *fv;
    }
    t
}

/// f <- f * scale + add (normalise and spread the switch mass in one pass).
#[inline]
fn transition(f: &mut [f32], scale: f32, add: f32) {
    for v in f.iter_mut() {
        *v = *v * scale + add;
    }
}

/// (sum f*b, sum f*b*x) for the four forward/backward pairings at a het.
#[inline]
fn cross_sums(fa: &[f32], fb: &[f32], b1: &[f32], b2: &[f32], x: &[f32]) -> [(f32, f32); 4] {
    let mut t = [[0f32; LANES]; 4];
    let mut o = [[0f32; LANES]; 4];
    let k = fa.len();
    let full = k - k % LANES;
    for c in (0..full).step_by(LANES) {
        for l in 0..LANES {
            let j = c + l;
            let p = [fa[j] * b1[j], fa[j] * b2[j], fb[j] * b1[j], fb[j] * b2[j]];
            for i in 0..4 {
                t[i][l] += p[i];
                o[i][l] += p[i] * x[j];
            }
        }
    }
    let mut out = [(0f32, 0f32); 4];
    for i in 0..4 {
        out[i] = (t[i].iter().sum(), o[i].iter().sum());
    }
    for j in full..k {
        let p = [fa[j] * b1[j], fa[j] * b2[j], fb[j] * b1[j], fb[j] * b2[j]];
        for i in 0..4 {
            out[i].0 += p[i];
            out[i].1 += p[i] * x[j];
        }
    }
    out
}

#[inline]
fn allele_prob(f: &[f32], b: &[f32], x: &[f32]) -> f32 {
    let (mut one, mut tot) = (0f32, 0f32);
    for j in 0..f.len() {
        let p = f[j] * b[j];
        tot += p;
        one += p * x[j];
    }
    if tot > 0.0 { one / tot } else { 0.0 }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn fixes_a_switch() {
        // reference: two haplotypes; the sample is their pair, given with a switch error
        let r1 = "0110100110110";
        let r2 = "1011011001011";
        let mut mat = HapMatrix::new(13, 2);
        for (i, (a, b)) in r1.bytes().zip(r2.bytes()).enumerate() {
            mat.set(i, 0, a - b'0');
            mat.set(i, 1, b - b'0');
        }
        let comp = Composite { init: vec![0, 1], events: vec![] };
        let mut ha: Vec<u8> = r1.bytes().map(|c| c - b'0').collect();
        let mut hb: Vec<u8> = r2.bytes().map(|c| c - b'0').collect();
        let g: Vec<u8> = ha.iter().zip(&hb).map(|(a, b)| a + b).collect();
        // introduce a switch from marker 6 on
        for m in 6..13 {
            std::mem::swap(&mut ha[m], &mut hb[m]);
        }
        let r = vec![0.01f32; 13];
        let sw = phase_sample(&mut ha, &mut hb, &g, &comp, &mat, &r, 0.001, true);
        assert!(sw >= 1);
        let ta: Vec<u8> = r1.bytes().map(|c| c - b'0').collect();
        let tb: Vec<u8> = r2.bytes().map(|c| c - b'0').collect();
        assert!((ha == ta && hb == tb) || (ha == tb && hb == ta), "{ha:?} {hb:?}");
    }
}

#[cfg(test)]
mod toy {
    use super::*;
    #[test]
    fn random_start_recovers() {
        let mut rng = crate::util::Rng64::new(5);
        let n = 400;
        let nref = 20;
        let mut mat = HapMatrix::new(n, nref);
        for m in 0..n {
            for h in 0..nref {
                mat.set(m, h, (rng.next_f64() < 0.3) as u8);
            }
        }
        // sample = haps 0 and 1
        let t1: Vec<u8> = (0..n).map(|m| mat.get(m, 0)).collect();
        let t2: Vec<u8> = (0..n).map(|m| mat.get(m, 1)).collect();
        let g: Vec<u8> = t1.iter().zip(&t2).map(|(a, b)| a + b).collect();
        let mut ha = Vec::new();
        let mut hb = Vec::new();
        for m in 0..n {
            if g[m] == 1 && rng.next_bool() {
                ha.push(t2[m]);
                hb.push(t1[m]);
            } else {
                ha.push(t1[m]);
                hb.push(t2[m]);
            }
        }
        let comp = Composite { init: (0..nref as u32).collect(), events: vec![] };
        let r = vec![0.01f32; n];
        for it in 0..5 {
            let sw = phase_sample(&mut ha, &mut hb, &g, &comp, &mat, &r, 0.001, true);
            let mut errs = 0;
            let mut last = None;
            for m in 0..n {
                if g[m] == 1 {
                    let same = ha[m] == t1[m];
                    if let Some(l) = last { if l != same { errs += 1; } }
                    last = Some(same);
                }
            }
            eprintln!("iter {it}: switches made {sw}, switch errors {errs}");
        }
    }
}
