//! Positional Burrows–Wheeler transform (Durbin 2014) for choosing HMM states, and the
//! composite reference haplotypes built from the chosen neighbours (as in Beagle 5).
//!
//! At the end of each step (a run of typed markers spanning `step_cm`) every query
//! haplotype takes the nearest eligible haplotypes above and below it in the PBWT order,
//! from a forward pass (longest matches ending here) and a backward pass (longest matches
//! starting here). A query's HMM states are a fixed number of *slots*; a neighbour that is
//! not already in a slot replaces the least recently matched slot, switching at the
//! midpoint between that slot's last match and the current step. Each slot is therefore
//! a mosaic of reference haplotypes that each match the query nearby, so a few hundred
//! slots cover what thousands of raw haplotypes would.

use std::collections::{HashMap, VecDeque};

/// Bit matrix of alleles at typed markers: one row of `n_haps` bits per marker.
#[derive(Clone, Debug)]
pub struct HapMatrix {
    pub n_haps: usize,
    pub n_markers: usize,
    words: usize,
    bits: Vec<u64>,
}

impl HapMatrix {
    pub fn new(n_markers: usize, n_haps: usize) -> HapMatrix {
        let words = n_haps.div_ceil(64);
        HapMatrix { n_haps, n_markers, words, bits: vec![0; words * n_markers] }
    }
    /// Assemble from bit rows (each `n_haps.div_ceil(64)` words).
    pub fn from_rows(rows: Vec<Vec<u64>>, n_haps: usize) -> HapMatrix {
        let words = n_haps.div_ceil(64);
        let n_markers = rows.len();
        let mut bits = Vec::with_capacity(words * n_markers);
        for r in rows {
            debug_assert_eq!(r.len(), words);
            bits.extend_from_slice(&r);
        }
        HapMatrix { n_haps, n_markers, words, bits }
    }
    #[inline]
    pub fn get(&self, m: usize, h: usize) -> u8 {
        ((self.bits[m * self.words + (h >> 6)] >> (h & 63)) & 1) as u8
    }
    #[inline]
    pub fn set(&mut self, m: usize, h: usize, a: u8) {
        let w = &mut self.bits[m * self.words + (h >> 6)];
        if a != 0 {
            *w |= 1 << (h & 63);
        } else {
            *w &= !(1 << (h & 63));
        }
    }
    #[inline]
    pub fn row(&self, m: usize) -> &[u64] {
        &self.bits[m * self.words..(m + 1) * self.words]
    }
    /// Rows in the given order.
    pub fn reorder(&self, order: &[usize]) -> HapMatrix {
        let mut bits = Vec::with_capacity(self.words * order.len());
        for &m in order {
            bits.extend_from_slice(self.row(m));
        }
        HapMatrix { n_haps: self.n_haps, n_markers: order.len(), words: self.words, bits }
    }
    /// Copy of rows `[a, b)` with extra haplotype columns appended (initially 0).
    pub fn slice_with_extra(&self, a: usize, b: usize, extra: usize) -> HapMatrix {
        let mut out = HapMatrix::new(b - a, self.n_haps + extra);
        for m in a..b {
            let src = self.row(m);
            let dst = &mut out.bits[(m - a) * out.words..(m - a + 1) * out.words];
            dst[..self.words].copy_from_slice(src);
            if self.n_haps % 64 != 0 {
                // clear bits past n_haps in the last copied word
                let last = self.words - 1;
                dst[last] &= (1u64 << (self.n_haps % 64)) - 1;
            }
        }
        out
    }
}

/// Group typed markers into steps of at least `step_cm`. Returns step start indices
/// followed by `n` (so step `s` is `starts[s]..starts[s+1]`).
pub fn make_steps(cm: &[f64], step_cm: f64) -> Vec<usize> {
    let mut starts = vec![0];
    if cm.is_empty() {
        return starts;
    }
    let mut s0 = cm[0];
    for (i, &c) in cm.iter().enumerate().skip(1) {
        if c - s0 >= step_cm {
            starts.push(i);
            s0 = c;
        }
    }
    starts.push(cm.len());
    starts
}

/// Neighbours found by PBWT: for each step and query, up to `per` haplotype indices
/// (`u32::MAX` padding).
pub struct Neighbours {
    pub per: usize,
    pub n_queries: usize,
    pub data: Vec<u32>,
}

impl Neighbours {
    #[inline]
    pub fn get(&self, step: usize, q: usize) -> &[u32] {
        let o = (step * self.n_queries + q) * self.per;
        &self.data[o..o + self.per]
    }
}

/// Run forward and backward PBWT over `mat` and collect, for each query haplotype, `l`
/// eligible neighbours above and `l` below at the end (forward) and start (backward) of
/// each step. `eligible(h)` says whether `h` may be a state; `group[h]` identifies the
/// sample, and haplotypes of a query's own sample are skipped.
pub fn find_neighbours(
    mat: &HapMatrix,
    steps: &[usize],
    queries: &[u32],
    eligible: &[bool],
    group: &[u32],
    l: usize,
) -> Neighbours {
    let n_steps = steps.len() - 1;
    let per = 4 * l;
    let nq = queries.len();
    let mut data = vec![u32::MAX; n_steps * nq * per];
    let h = mat.n_haps;
    let fill = |order: &[u32], inv: &mut Vec<u32>, slot: &mut [u32], half: usize| {
        for (i, &x) in order.iter().enumerate() {
            inv[x as usize] = i as u32;
        }
        for (qi, &q) in queries.iter().enumerate() {
            let out = &mut slot[qi * per + half * 2 * l..qi * per + (half + 1) * 2 * l];
            let p = inv[q as usize] as usize;
            let g = group[q as usize];
            let mut n = 0;
            let mut i = p;
            while i > 0 && n < l {
                i -= 1;
                let c = order[i];
                if eligible[c as usize] && group[c as usize] != g {
                    out[n] = c;
                    n += 1;
                }
            }
            let mut n2 = 0;
            let mut i = p + 1;
            while i < order.len() && n2 < l {
                let c = order[i];
                if eligible[c as usize] && group[c as usize] != g {
                    out[l + n2] = c;
                    n2 += 1;
                }
                i += 1;
            }
        }
    };
    let mut inv = vec![0u32; h];
    // forward
    let mut order: Vec<u32> = (0..h as u32).collect();
    let mut zeros = Vec::with_capacity(h);
    let mut ones = Vec::with_capacity(h);
    let mut step = 0;
    for m in 0..mat.n_markers {
        let row = mat.row(m);
        zeros.clear();
        ones.clear();
        for &x in &order {
            if (row[(x >> 6) as usize] >> (x & 63)) & 1 == 1 {
                ones.push(x);
            } else {
                zeros.push(x);
            }
        }
        order.clear();
        order.extend_from_slice(&zeros);
        order.extend_from_slice(&ones);
        if m + 1 == steps[step + 1] {
            let o = step * nq * per;
            fill(&order, &mut inv, &mut data[o..o + nq * per], 0);
            step += 1;
        }
    }
    // backward
    let mut order: Vec<u32> = (0..h as u32).collect();
    let mut step = n_steps;
    for m in (0..mat.n_markers).rev() {
        let row = mat.row(m);
        zeros.clear();
        ones.clear();
        for &x in &order {
            if (row[(x >> 6) as usize] >> (x & 63)) & 1 == 1 {
                ones.push(x);
            } else {
                zeros.push(x);
            }
        }
        order.clear();
        order.extend_from_slice(&zeros);
        order.extend_from_slice(&ones);
        if m == steps[step - 1] {
            step -= 1;
            let o = step * nq * per;
            fill(&order, &mut inv, &mut data[o..o + nq * per], 1);
        }
    }
    Neighbours { per, n_queries: nq, data }
}

/// Slot assignment for one query: `init[k]` is slot `k`'s haplotype at marker 0, and
/// `events` (sorted by marker) switch slot `k` from `old` to `new` from marker `m` on.
#[derive(Clone, Debug, Default)]
pub struct Composite {
    pub init: Vec<u32>,
    pub events: Vec<Event>,
}

#[derive(Clone, Copy, Debug)]
pub struct Event {
    pub marker: u32,
    pub slot: u32,
    pub old: u32,
    pub new: u32,
}

impl Composite {
    pub fn n_slots(&self) -> usize {
        self.init.len()
    }

    /// Build slots from candidate lists per step. `cands(s)` yields haplotypes matched at step `s`.
    pub fn build<'a, F, I>(steps: &[usize], k_max: usize, mut cands: F) -> Composite
    where
        F: FnMut(usize) -> I,
        I: Iterator<Item = u32> + 'a,
    {
        let n_steps = steps.len() - 1;
        let mut slot_of: HashMap<u32, u32> = HashMap::with_capacity(k_max * 2);
        let mut hap: Vec<u32> = Vec::with_capacity(k_max);
        let mut last: Vec<u32> = Vec::with_capacity(k_max);
        let mut lru: VecDeque<(u32, u32)> = VecDeque::new();
        let mut init = Vec::new();
        let mut events = Vec::new();
        for s in 0..n_steps {
            for c in cands(s) {
                if c == u32::MAX {
                    continue;
                }
                if let Some(&k) = slot_of.get(&c) {
                    if last[k as usize] != s as u32 {
                        last[k as usize] = s as u32;
                        lru.push_back((s as u32, k));
                    }
                    continue;
                }
                if hap.len() < k_max {
                    let k = hap.len() as u32;
                    hap.push(c);
                    last.push(s as u32);
                    init.push(c);
                    slot_of.insert(c, k);
                    lru.push_back((s as u32, k));
                    continue;
                }
                // evict the least recently matched slot, unless all were matched at this step
                let mut victim = None;
                while let Some(&(st, k)) = lru.front() {
                    if last[k as usize] != st {
                        lru.pop_front();
                        continue;
                    }
                    if st == s as u32 {
                        break;
                    }
                    lru.pop_front();
                    victim = Some(k);
                    break;
                }
                let Some(k) = victim else { continue };
                let old = hap[k as usize];
                let old_end = steps[last[k as usize] as usize + 1]; // first marker after old's last step
                let mid = ((old_end + steps[s]) / 2).max(old_end.min(steps[s]));
                events.push(Event { marker: mid as u32, slot: k, old, new: c });
                slot_of.remove(&old);
                slot_of.insert(c, k);
                hap[k as usize] = c;
                last[k as usize] = s as u32;
                lru.push_back((s as u32, k));
            }
        }
        events.sort_by_key(|e| e.marker); // stable: keeps per-slot order
        Composite { init, events }
    }
}

/// Walks a composite forward or backward, keeping the current haplotype of each slot.
pub struct Cursor<'a> {
    c: &'a Composite,
    pub haps: Vec<u32>,
    next: usize, // forward: next event to apply; backward: number of events applied
}

impl<'a> Cursor<'a> {
    pub fn forward(c: &'a Composite) -> Cursor<'a> {
        Cursor { c, haps: c.init.clone(), next: 0 }
    }
    /// Position at marker `m` going forward (apply events with marker <= m).
    #[inline]
    pub fn advance_to(&mut self, m: usize) -> bool {
        let mut changed = false;
        while self.next < self.c.events.len() && self.c.events[self.next].marker as usize <= m {
            let e = self.c.events[self.next];
            self.haps[e.slot as usize] = e.new;
            self.next += 1;
            changed = true;
        }
        changed
    }
    /// A cursor at the last marker, for walking backward.
    pub fn at_end(c: &'a Composite) -> Cursor<'a> {
        let mut cur = Cursor::forward(c);
        cur.advance_to(usize::MAX);
        cur
    }
    /// Move back to marker `m` (undo events with marker > m).
    #[inline]
    pub fn retreat_to(&mut self, m: usize) -> bool {
        let mut changed = false;
        while self.next > 0 && self.c.events[self.next - 1].marker as usize > m {
            self.next -= 1;
            let e = self.c.events[self.next];
            self.haps[e.slot as usize] = e.old;
            changed = true;
        }
        changed
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn neighbours_find_identical_haplotype() {
        // 6 haplotypes, query 5 equals haplotype 2 everywhere
        let pats = ["0101100110", "1100110011", "0011010110", "1111000011", "0000111100", "0011010110"];
        let mut m = HapMatrix::new(10, 6);
        for (h, p) in pats.iter().enumerate() {
            for (i, c) in p.bytes().enumerate() {
                m.set(i, h, c - b'0');
            }
        }
        let steps = make_steps(&(0..10).map(|x| x as f64).collect::<Vec<_>>(), 5.0);
        assert_eq!(steps, vec![0, 5, 10]);
        let elig = vec![true, true, true, true, true, false];
        let group: Vec<u32> = (0..6).collect();
        let nb = find_neighbours(&m, &steps, &[5], &elig, &group, 1);
        for s in 0..2 {
            assert!(nb.get(s, 0).contains(&2), "step {s}: {:?}", nb.get(s, 0));
        }
    }

    #[test]
    fn composite_slots_and_cursor() {
        let steps = vec![0, 2, 4, 6, 8, 10];
        // two slots; steps match {1,2}, {1,3}, {3,4}, {4,5}, {5,6}
        let sets: Vec<Vec<u32>> = vec![vec![1, 2], vec![1, 3], vec![3, 4], vec![4, 5], vec![5, 6]];
        let c = Composite::build(&steps, 2, |s| sets[s].clone().into_iter());
        assert_eq!(c.init, vec![1, 2]);
        let mut cur = Cursor::forward(&c);
        let mut at = Vec::new();
        for m in 0..10 {
            cur.advance_to(m);
            at.push(cur.haps.clone());
        }
        // every matched haplotype is in some slot during its step
        for (s, set) in sets.iter().enumerate() {
            for &h in set {
                for m in steps[s]..steps[s + 1] {
                    assert!(at[m].contains(&h), "hap {h} missing at marker {m}: {:?}", at[m]);
                }
            }
        }
        let mut back = Cursor::at_end(&c);
        for m in (0..10).rev() {
            back.retreat_to(m);
            assert_eq!(back.haps, at[m]);
        }
    }
}
