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
}

impl Default for PhaseParams {
    fn default() -> Self {
        PhaseParams { iterations: 10, states: 280, neighbours: 4, step_cm: 0.1, seed: 1 }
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
    let r = switch_probs(cm, hmm.rho);
    let steps = make_steps(cm, pp.step_cm);
    let mut group: Vec<u32> = (0..n_ref as u32).collect();
    group.extend((0..nh).map(|h| (n_ref + h / 2) as u32));
    let eligible = vec![true; n_ref + nh];
    let queries: Vec<u32> = (n_ref as u32..(n_ref + nh) as u32).collect();
    let iterations = if mode == PhaseMode::Fixed { 1 } else { pp.iterations.max(1) };
    let mut switches_per_iteration = Vec::new();
    for it in 0..iterations {
        let mut mat = refmat.slice_with_extra(0, nm, nh);
        for m in 0..nm {
            for h in 0..nh {
                mat.set(m, n_ref + h, haps[m * nh + h]);
            }
        }
        let nb = find_neighbours(&mat, &steps, &queries, &eligible, &group, pp.neighbours);
        let allow_switch = mode != PhaseMode::Fixed;
        let results: Vec<(Vec<u8>, Vec<u8>, usize)> = (0..ns)
            .into_par_iter()
            .map(|s| {
                let comp = Composite::build(&steps, pp.states, |st| {
                    let a = nb.get(st, 2 * s);
                    let b = nb.get(st, 2 * s + 1);
                    // interleave so both haplotypes get slots
                    a.iter().zip(b.iter()).flat_map(|(x, y)| [*x, *y]).collect::<Vec<u32>>().into_iter()
                });
                let mut ha: Vec<u8> = (0..nm).map(|m| haps[m * nh + 2 * s]).collect();
                let mut hb: Vec<u8> = (0..nm).map(|m| haps[m * nh + 2 * s + 1]).collect();
                let gs: Vec<u8> = (0..nm).map(|m| g[m * ns + s]).collect();
                let sw = phase_sample(&mut ha, &mut hb, &gs, &comp, &mat, &r, hmm.err as f32, allow_switch);
                (ha, hb, sw)
            })
            .collect();
        let mut switches = 0;
        for (s, (ha, hb, sw)) in results.into_iter().enumerate() {
            switches += sw;
            for m in 0..nm {
                haps[m * nh + 2 * s] = ha[m];
                haps[m * nh + 2 * s + 1] = hb[m];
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

#[inline]
fn dot(a: &[f32], b: &[f32]) -> f32 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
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
    let lut = [1.0 - err, err];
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
    let mut x: Vec<u8> = Vec::with_capacity(k);
    let gather = |m: usize, haps: &[u32], out: &mut Vec<u8>| {
        out.clear();
        let row = mat.row(m);
        out.extend(haps.iter().map(|&h| ((row[(h >> 6) as usize] >> (h & 63)) & 1) as u8));
    };
    // backward: B_m(k) = P(alleles m..end | state k at m), for both haplotypes
    {
        let mut ba = vec![1f32; k];
        let mut bb = vec![1f32; k];
        let mut cur = Cursor::at_end(comp);
        for m in (0..n).rev() {
            cur.retreat_to(m);
            gather(m, &cur.haps, &mut x);
            if m + 1 < n {
                let rm = r[m];
                let (stay, jump_a, jump_b) = (1.0 - rm, rm / kf * ba.iter().sum::<f32>(), rm / kf * bb.iter().sum::<f32>());
                for j in 0..k {
                    ba[j] = stay * ba[j] + jump_a;
                    bb[j] = stay * bb[j] + jump_b;
                }
            }
            if g[m] != MISSING {
                for j in 0..k {
                    ba[j] *= lut[(x[j] ^ ha[m]) as usize];
                    bb[j] *= lut[(x[j] ^ hb[m]) as usize];
                }
            }
            let (ia, ib) = (1.0 / ba.iter().sum::<f32>(), 1.0 / bb.iter().sum::<f32>());
            ba.iter_mut().for_each(|v| *v *= ia);
            bb.iter_mut().for_each(|v| *v *= ib);
            if stored[m] != u32::MAX {
                let o = stored[m] as usize * k;
                sa[o..o + k].copy_from_slice(&ba);
                sb[o..o + k].copy_from_slice(&bb);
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
    for m in 0..n {
        cur.advance_to(m);
        gather(m, &cur.haps, &mut x);
        if stored[m] != u32::MAX {
            let o = stored[m] as usize * k;
            let (b_a, b_b) = (&sa[o..o + k], &sb[o..o + k]);
            let (b1, b2) = if swapped { (b_b, b_a) } else { (b_a, b_b) };
            if g[m] == HET && allow_switch {
                let keep = dot(&fa, b1) * dot(&fb, b2);
                let swap = dot(&fa, b2) * dot(&fb, b1);
                if swap > keep {
                    swapped = !swapped;
                    switches += 1;
                }
            } else if g[m] == MISSING {
                let p1 = allele_prob(&fa, b1, &x);
                let p2 = allele_prob(&fb, b2, &x);
                ha[m] = (p1 > 0.5) as u8;
                hb[m] = (p2 > 0.5) as u8;
                continue_transition(&mut fa, &mut fb, r, m, n, kf);
                continue;
            }
        }
        let (a, b) = if swapped { (ob[m], oa[m]) } else { (oa[m], ob[m]) };
        ha[m] = a;
        hb[m] = b;
        for j in 0..k {
            fa[j] *= lut[(x[j] ^ a) as usize];
            fb[j] *= lut[(x[j] ^ b) as usize];
        }
        let (ia, ib) = (1.0 / fa.iter().sum::<f32>(), 1.0 / fb.iter().sum::<f32>());
        fa.iter_mut().for_each(|v| *v *= ia);
        fb.iter_mut().for_each(|v| *v *= ib);
        continue_transition(&mut fa, &mut fb, r, m, n, kf);
    }
    switches
}

#[inline]
fn continue_transition(fa: &mut [f32], fb: &mut [f32], r: &[f32], m: usize, n: usize, kf: f32) {
    if m + 1 >= n {
        return;
    }
    let rm = r[m];
    let stay = 1.0 - rm;
    let (ja, jb) = (rm / kf * fa.iter().sum::<f32>(), rm / kf * fb.iter().sum::<f32>());
    for v in fa.iter_mut() {
        *v = stay * *v + ja;
    }
    for v in fb.iter_mut() {
        *v = stay * *v + jb;
    }
}

#[inline]
fn allele_prob(f: &[f32], b: &[f32], x: &[u8]) -> f32 {
    let (mut one, mut tot) = (0f32, 0f32);
    for j in 0..f.len() {
        let p = f[j] * b[j];
        tot += p;
        if x[j] == 1 {
            one += p;
        }
    }
    if tot > 0.0 {
        one / tot
    } else {
        0.0
    }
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
