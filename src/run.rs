//! The imputation pipeline shared by `impute` and `eval`.

use crate::build::{self, Build};
use crate::hmm::HmmParams;
use crate::impute::{estimate_params, impute_window, plan_windows, ImputeParams, Window, WindowInput};
use crate::log;
use crate::map::GeneticMap;
use crate::panel::{PanelIngest, RefPanel};
use crate::pbwt::HapMatrix;
use crate::phase::{phase, PhaseMode, PhaseParams};
use crate::target::Target;
use crate::util::{fmt_bytes, peak_rss_bytes, Region};
use crate::vcf::{VcfHeader, VcfReader};
use anyhow::{bail, Result};
use rayon::prelude::*;

#[derive(Clone, Debug)]
pub struct RunOptions {
    pub phase: PhaseParams,
    pub imp: ImputeParams,
    pub hmm: HmmParams,
    pub estimate: bool,
    /// Multiplier on the EM switch-rate estimate. The composite states already absorb part
    /// of the haplotype switching, so the EM estimate is low for interpolation; 3x was
    /// best on 1000 Genomes EUR at chip density (see README).
    pub rho_scale: f64,
    pub use_input_phase: bool,
}

impl Default for RunOptions {
    fn default() -> Self {
        RunOptions {
            phase: PhaseParams::default(),
            imp: ImputeParams::default(),
            hmm: HmmParams { err: 1e-3, rho: 3.0 },
            estimate: true,
            rho_scale: 3.0,
            use_input_phase: false,
        }
    }
}

/// Load a reference panel from `.rref` or VCF/BCF.
pub fn load_reference(
    path: &str,
    region: Option<&Region>,
    keep: &dyn Fn(&str) -> bool,
    threads: usize,
    max_seqs: usize,
) -> Result<(RefPanel, Option<VcfHeader>)> {
    if crate::rref::is_rref(path) {
        let p = crate::rref::read(path, region, keep)?;
        log!("ref", source = "rref", markers = p.n_markers(), haps = p.n_haps, blocks = p.blocks.len());
        return Ok((p, None));
    }
    let rd = VcfReader::open(path, threads, region.cloned(), keep)?;
    let header = rd.header.clone();
    let samples = rd.kept.clone();
    let mut ing = PanelIngest::new(max_seqs);
    let mut last_log = 0u64;
    let mut n_lines = 0u64;
    // read and parse on a background thread while building blocks here
    for batch in rd.spawn_batches(2) {
        let batch = batch?;
        n_lines += batch.len() as u64;
        ing.add_batch(&batch)?;
        if ing.n_records - last_log >= 200_000 {
            last_log = ing.n_records;
            log!("ref", records = ing.n_records, pos = batch.last().map(|r| r.pos).unwrap_or(0));
        }
    }
    let n_split = ing.n_split;
    let meta: Vec<String> = header
        .meta
        .iter()
        .filter(|l| l.starts_with("##contig") || l.starts_with("##reference") || l.starts_with("##assembly"))
        .cloned()
        .collect();
    let p = ing.finish(samples, meta)?;
    log!(
        "ref",
        source = "vcf",
        records = n_lines,
        markers = p.n_markers(),
        multiallelic_split = n_split,
        haps = p.n_haps,
        blocks = p.blocks.len(),
        mem = fmt_bytes(p.heap_bytes() as u64)
    );
    Ok((p, Some(header)))
}

/// Header lines of a panel as a header, for build detection.
pub fn panel_header(p: &RefPanel) -> VcfHeader {
    let mut text = p.meta.join("\n");
    text.push_str("\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n");
    VcfHeader::parse(&text).unwrap_or_default()
}

/// Decide the genome build and check target and reference agree. Returns the build if known.
pub fn check_build(target_h: &VcfHeader, panel: &RefPanel, max_pos: u32, stated: Option<Build>, strict: bool) -> Result<Option<Build>> {
    let t = build::from_header(target_h);
    let r = build::from_header(&panel_header(panel));
    let excluded = build::excluded_by_position(&panel.chrom, max_pos);
    let mut problems = Vec::new();
    if let (Some((tb, tw)), Some((rb, rw))) = (&t, &r) {
        if tb != rb {
            problems.push(format!("target looks {tb} ({tw}) but reference looks {rb} ({rw})"));
        }
    }
    if let Some(s) = stated {
        for (who, x) in [("target", &t), ("reference", &r)] {
            if let Some((b, why)) = x {
                if *b != s {
                    problems.push(format!("--build {s} but {who} looks {b} ({why})"));
                }
            }
        }
        if excluded == Some(s) {
            problems.push(format!("--build {s} but position {max_pos} is past the end of chromosome {} in {s}", panel.chrom));
        }
    }
    let decided = stated.or(r.as_ref().map(|x| x.0)).or(t.as_ref().map(|x| x.0));
    if let Some(d) = decided {
        if excluded == Some(d) {
            problems.push(format!("position {max_pos} is past the end of chromosome {} in {d}", panel.chrom));
        }
    }
    for p in &problems {
        log!("build", problem = format!("\"{p}\""));
    }
    if !problems.is_empty() && strict {
        bail!("genome build check failed: {} (use --ignore-build to proceed anyway)", problems.join("; "));
    }
    log!(
        "build",
        target = t.map(|x| x.0.to_string()).unwrap_or("unknown".into()),
        reference = r.map(|x| x.0.to_string()).unwrap_or("unknown".into()),
        stated = stated.map(|x| x.to_string()).unwrap_or("none".into()),
        using = decided.map(|x| x.to_string()).unwrap_or("unknown".into())
    );
    Ok(decided)
}

/// Typed markers × reference haplotypes.
pub fn typed_matrix(panel: &RefPanel, typed: &[usize]) -> HapMatrix {
    let nh = panel.n_haps;
    let words = nh.div_ceil(64);
    let rows: Vec<Vec<u64>> = typed
        .par_iter()
        .map_init(Vec::new, |sa, &m| {
            let b = &panel.blocks[panel.marker_block[m] as usize];
            b.seq_alleles(m - b.start, sa);
            let mut row = vec![0u64; words];
            for (h, &s) in b.hap2seq.iter().enumerate() {
                if sa[s as usize] == 1 {
                    row[h >> 6] |= 1 << (h & 63);
                }
            }
            row
        })
        .collect();
    HapMatrix::from_rows(rows, nh)
}

pub struct Context {
    pub cm: Vec<f64>,
    pub typed: Vec<bool>,
    pub haps: Vec<u8>,
    pub hmm: HmmParams,
}

/// Phase and impute; each window's probabilities go to `sink` in order.
pub fn run(
    panel: &RefPanel,
    target: &Target,
    map: &GeneticMap,
    opts: &RunOptions,
    mut sink: impl FnMut(&Window, &[Vec<u16>], &Context) -> Result<()>,
) -> Result<Context> {
    if target.n_markers() < 2 {
        bail!("only {} target markers match the reference; need at least 2", target.n_markers());
    }
    let cm: Vec<f64> = panel.markers.iter().map(|m| map.cm_at(m.pos)).collect();
    let typed_cm: Vec<f64> = target.markers.iter().map(|&m| cm[m]).collect();
    let refmat = typed_matrix(panel, &target.markers);
    let mut typed = vec![false; panel.n_markers()];
    for &m in &target.markers {
        typed[m] = true;
    }
    let mut hp = opts.hmm;
    let skip: Vec<bool> = (0..target.n_haps()).map(|h| h % 2 == 1 && target.ploidy[h / 2] == 1).collect();
    let windows = plan_windows(&typed_cm, &target.markers, panel.n_markers(), opts.imp.window_cm, opts.imp.overlap_cm);
    log!(
        "setup",
        ref_markers = panel.n_markers(),
        typed_markers = target.n_markers(),
        samples = target.n_samples(),
        ref_haps = panel.n_haps,
        windows = windows.len(),
        cm = format!("{:.1}", typed_cm.last().unwrap() - typed_cm[0])
    );
    // Phase (one pass of parameter estimation after the first iterations, on the
    // partially phased haplotypes, then the rest of the iterations).
    let t_phase = crate::util::elapsed();
    let mut pp = opts.phase.clone();
    let mode = match (target.all_phased, opts.use_input_phase) {
        (true, true) => PhaseMode::Fixed,
        (true, false) => PhaseMode::StartFromInput,
        _ => PhaseMode::Random,
    };
    let mut haps;
    if opts.estimate && mode != PhaseMode::Fixed && pp.iterations > 3 {
        let mut p1 = pp.clone();
        p1.iterations = 3;
        let r = phase(target, &refmat, &typed_cm, hp, &p1, mode, |it, sw| {
            log!("phase", iter = it, switches = sw);
        });
        haps = r.haps;
        hp = estimate(panel, target, &typed_cm, &refmat, &haps, &skip, &windows, &opts.imp, hp);
        hp.rho *= opts.rho_scale;
        log!("estimate", using_rho = format!("{:.3}", hp.rho), scale = opts.rho_scale);
        pp.iterations -= 3;
        pp.seed += 1;
        let r = phase_from(target, &refmat, &typed_cm, hp, &pp, &haps);
        haps = r;
    } else {
        let r = phase(target, &refmat, &typed_cm, hp, &pp, mode, |it, sw| {
            log!("phase", iter = it, switches = sw);
        });
        haps = r.haps;
        if opts.estimate {
            hp = estimate(panel, target, &typed_cm, &refmat, &haps, &skip, &windows, &opts.imp, hp);
            hp.rho *= opts.rho_scale;
            log!("estimate", using_rho = format!("{:.3}", hp.rho), scale = opts.rho_scale);
        }
    }
    log!("phase", done = format!("{:.2}s", crate::util::elapsed() - t_phase), peak_mem = fmt_bytes(peak_rss_bytes()));
    let ctx = Context { cm, typed, haps, hmm: hp };
    let inp = WindowInput {
        panel,
        typed_ref: &target.markers,
        typed_cm: &typed_cm,
        cm: &ctx.cm,
        refmat: &refmat,
        haps: &ctx.haps,
        n_target_haps: target.n_haps(),
        skip: &skip,
    };
    // Windows run two at a time (their haplotypes in parallel within each), so the serial
    // parts of one window overlap the other; results go to the sink in order.
    for (ci, pair) in windows.chunks(2).enumerate() {
        let t0 = crate::util::elapsed();
        let results: Vec<Vec<Vec<u16>>> = pair.par_iter().map(|w| impute_window(&inp, w, &opts.imp, hp)).collect();
        let secs = crate::util::elapsed() - t0;
        for (k, (w, probs)) in pair.iter().zip(results).enumerate() {
            log!(
                "impute",
                window = format!("{}/{}", 2 * ci + k + 1, windows.len()),
                typed = w.t1 - w.t0,
                markers = w.core_end - w.core_start,
                secs = format!("{:.2}", secs)
            );
            sink(w, &probs, &ctx)?;
        }
    }
    Ok(ctx)
}

/// Continue phasing from given haplotypes (used after parameter estimation).
fn phase_from(target: &Target, refmat: &HapMatrix, typed_cm: &[f64], hp: HmmParams, pp: &PhaseParams, haps: &[u8]) -> Vec<u8> {
    // Rewrite the target as phased with the current haplotypes and keep that phase as the start.
    let mut t = target.clone();
    let nh = t.n_haps();
    for m in 0..t.n_markers() {
        for s in 0..t.n_samples() {
            let (a, b) = (t.gt[m * nh + 2 * s], t.gt[m * nh + 2 * s + 1]);
            if a != crate::vcf::MISSING && b != crate::vcf::MISSING && b != crate::vcf::ABSENT && a != b {
                t.gt[m * nh + 2 * s] = haps[m * nh + 2 * s];
                t.gt[m * nh + 2 * s + 1] = haps[m * nh + 2 * s + 1];
            }
        }
    }
    let r = phase(&t, refmat, typed_cm, hp, pp, PhaseMode::StartFromInput, |it, sw| {
        log!("phase", iter = it + 3, switches = sw);
    });
    r.haps
}

#[allow(clippy::too_many_arguments)]
fn estimate(
    panel: &RefPanel,
    target: &Target,
    typed_cm: &[f64],
    refmat: &HapMatrix,
    haps: &[u8],
    skip: &[bool],
    windows: &[Window],
    imp: &ImputeParams,
    hp: HmmParams,
) -> HmmParams {
    let cm_dummy: Vec<f64> = Vec::new();
    let inp = WindowInput {
        panel,
        typed_ref: &target.markers,
        typed_cm,
        cm: &cm_dummy,
        refmat,
        haps,
        n_target_haps: target.n_haps(),
        skip,
    };
    // the largest window
    let w = windows.iter().max_by_key(|w| w.t1 - w.t0).unwrap();
    let (est, trace) = estimate_params(&inp, w, imp, hp, 3, 40);
    for (i, p) in trace.iter().enumerate() {
        log!("estimate", round = i + 1, err = format!("{:.2e}", p.err), rho_per_cm = format!("{:.3}", p.rho));
    }
    est
}
