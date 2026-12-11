use anyhow::{bail, Context as _, Result};
use clap::{Args, Parser, Subcommand};
use rayon::prelude::*;
use rimpute::build::Build;
use rimpute::eval::{self, Scorer};
use rimpute::hmm::HmmParams;
use rimpute::impute::ImputeParams;
use rimpute::log;
use rimpute::map::GeneticMap;
use rimpute::output::{self, NumTable, OutFile};
use rimpute::phase::PhaseParams;
use rimpute::run::{self, RunOptions};
use rimpute::target::{self, AlignPolicy};
use rimpute::util::{self, fmt_bytes, peak_rss_bytes, Region, SampleFilter};
use rimpute::vcf::VcfReader;

#[derive(Parser)]
#[command(name = "rimpute", version, about = "Genotype phasing and imputation (Li–Stephens HMM, PBWT state selection)")]
struct Cli {
    /// Worker threads (default: all cores).
    #[arg(long, global = true)]
    threads: Option<usize>,
    /// Progress lines as JSON objects.
    #[arg(long, global = true)]
    log_json: bool,
    /// No progress output.
    #[arg(long, short, global = true)]
    quiet: bool,
    #[command(subcommand)]
    cmd: Cmd,
}

#[derive(Subcommand)]
enum Cmd {
    /// Phase and impute target genotypes against a reference panel.
    Impute(ImputeArgs),
    /// Reference panel tools.
    #[command(subcommand)]
    Ref(RefCmd),
    /// Check target sites against the reference (allele swaps, strand, REF mismatches, ...).
    Check(CheckArgs),
    /// Accuracy evaluation.
    #[command(subcommand)]
    Eval(EvalCmd),
}

#[derive(Subcommand)]
enum RefCmd {
    /// Build a binary .rref reference from a phased VCF/BCF (one chromosome).
    Build(RefBuildArgs),
    /// Print a .rref header.
    Info { path: String },
}

#[derive(Subcommand)]
enum EvalCmd {
    /// Leave-fold-out: impute reference samples, masked to a set of sites, from the rest.
    Folds(FoldsArgs),
    /// Mask a fraction of a target's typed sites, impute them back and score them.
    Mask(MaskArgs),
    /// Score imputed VCFs (rimpute or Beagle) against true genotypes in a reference.
    Score(ScoreArgs),
}

#[derive(Args, Clone)]
struct Common {
    /// Reference panel: .rref, or phased VCF/BCF (bgzipped, indexed or not).
    #[arg(long = "ref")]
    reference: String,
    /// PLINK .map genetic map (chrom id cM bp). Without one, 1 cM/Mb is assumed.
    #[arg(long)]
    map: Option<String>,
    /// Region chr, chr:start-end (1-based, inclusive).
    #[arg(long)]
    region: Option<String>,
    /// Keep only these samples (file of IDs), in target and reference.
    #[arg(long)]
    include_samples: Option<String>,
    /// Drop these samples (file of IDs) from target and reference.
    #[arg(long)]
    exclude_samples: Option<String>,
    /// Drop these samples from the reference only.
    #[arg(long)]
    exclude_ref_samples: Option<String>,
    /// Genome build of the inputs (GRCh37 or GRCh38); checked against the headers.
    #[arg(long)]
    build: Option<Build>,
    /// Warn instead of failing when the build checks disagree.
    #[arg(long)]
    ignore_build: bool,
    /// Max distinct sequences per reference block when reading VCF.
    #[arg(long, default_value_t = 1024, hide = true)]
    max_seqs: usize,
}

#[derive(Args, Clone)]
struct ModelArgs {
    /// HMM states (composite reference haplotypes) for imputation.
    #[arg(long, default_value_t = 1600)]
    states: usize,
    /// HMM states for phasing.
    #[arg(long, default_value_t = 600)]
    phase_states: usize,
    /// Phasing iterations.
    #[arg(long, default_value_t = 10)]
    phase_iterations: usize,
    /// Genotype-compatible reference haplotypes per step and direction for phasing.
    #[arg(long, default_value_t = 8)]
    compat: usize,
    /// Sweep phasing in one direction only.
    #[arg(long)]
    no_alternate: bool,
    /// PBWT neighbours taken above and below per step and direction.
    #[arg(long, default_value_t = 8)]
    neighbours: usize,
    /// Step length (cM) between PBWT neighbour selections.
    #[arg(long, default_value_t = 0.1)]
    step: f64,
    /// Window length (cM).
    #[arg(long, default_value_t = 40.0)]
    window: f64,
    /// Window overlap (cM).
    #[arg(long, default_value_t = 4.0)]
    overlap: f64,
    /// Initial allele mismatch probability.
    #[arg(long, default_value_t = 1e-3)]
    err: f64,
    /// Initial switch intensity per cM.
    #[arg(long, default_value_t = 6.0)]
    rho: f64,
    /// Multiplier applied to the estimated switch intensity.
    #[arg(long, default_value_t = 3.0)]
    rho_scale: f64,
    /// Keep err and rho fixed instead of estimating them.
    #[arg(long)]
    no_estimate: bool,
    /// Posterior state probability below which a state is ignored when interpolating.
    #[arg(long, default_value_t = 1e-4)]
    threshold: f32,
    /// Keep the input phase where the target is fully phased (only fill missing).
    #[arg(long)]
    use_input_phase: bool,
    #[arg(long, default_value_t = 1)]
    seed: u64,
}

impl ModelArgs {
    fn options(&self) -> RunOptions {
        RunOptions {
            phase: PhaseParams { iterations: self.phase_iterations, states: self.phase_states, neighbours: self.neighbours.div_ceil(2).max(1), step_cm: self.step, seed: self.seed, compat: self.compat, alternate: !self.no_alternate },
            imp: ImputeParams { states: self.states, neighbours: self.neighbours, step_cm: self.step, window_cm: self.window, overlap_cm: self.overlap, thresh: self.threshold },
            hmm: HmmParams { err: self.err, rho: self.rho },
            estimate: !self.no_estimate,
            rho_scale: self.rho_scale,
            use_input_phase: self.use_input_phase,
        }
    }
}

#[derive(Args, Clone)]
struct AlignArgs {
    /// Do not fix REF/ALT swaps (drop those sites instead).
    #[arg(long)]
    no_fix_swaps: bool,
    /// Do not fix strand flips (drop those sites instead).
    #[arg(long)]
    no_fix_strand: bool,
    /// Drop A/T and C/G SNPs.
    #[arg(long)]
    drop_ambiguous: bool,
}

impl AlignArgs {
    fn policy(&self) -> AlignPolicy {
        AlignPolicy { fix_swaps: !self.no_fix_swaps, fix_strand: !self.no_fix_strand, drop_ambiguous: self.drop_ambiguous }
    }
}

#[derive(Args)]
struct ImputeArgs {
    #[command(flatten)]
    common: Common,
    /// Target VCF/BCF (unphased or phased).
    #[arg(long)]
    target: String,
    /// Output prefix: writes PREFIX.vcf.gz and PREFIX.sites.tsv.
    #[arg(long)]
    out: String,
    /// Leave out GP.
    #[arg(long)]
    no_gp: bool,
    #[command(flatten)]
    model: ModelArgs,
    #[command(flatten)]
    align: AlignArgs,
}

#[derive(Args)]
struct RefBuildArgs {
    /// Phased reference VCF/BCF.
    #[arg(long = "ref")]
    reference: String,
    /// Output .rref file.
    #[arg(long)]
    out: String,
    #[arg(long)]
    region: Option<String>,
    #[arg(long)]
    include_samples: Option<String>,
    #[arg(long)]
    exclude_samples: Option<String>,
    /// Max distinct sequences per block.
    #[arg(long, default_value_t = 1024)]
    max_seqs: usize,
    /// zstd level.
    #[arg(long, default_value_t = 9)]
    level: i32,
}

#[derive(Args)]
struct CheckArgs {
    #[command(flatten)]
    common: Common,
    #[arg(long)]
    target: String,
    /// Report (TSV), one row per target site and ALT.
    #[arg(long)]
    out: String,
    /// Write a fixed target VCF (usable sites in reference orientation).
    #[arg(long)]
    fix: Option<String>,
    #[command(flatten)]
    align: AlignArgs,
}

#[derive(Args)]
struct FoldsArgs {
    #[command(flatten)]
    common: Common,
    /// Sites to keep in the masked targets (VCF; POS, REF and ALT are used).
    #[arg(long)]
    sites: String,
    /// Samples to evaluate (file of IDs) ...
    #[arg(long)]
    eval_samples: Option<String>,
    /// ... or a 1000 Genomes panel file plus --pop.
    #[arg(long)]
    panel: Option<String>,
    #[arg(long)]
    pop: Option<String>,
    #[arg(long, default_value_t = 5)]
    folds: usize,
    /// Run only these folds (comma separated), e.g. for a quick check.
    #[arg(long)]
    only_folds: Option<String>,
    /// Output prefix: PREFIX.bins.tsv, PREFIX.json, and PREFIX.foldK.vcf.gz with --write-vcf.
    #[arg(long)]
    out: String,
    #[arg(long)]
    write_vcf: bool,
    /// Diagnostic: give the targets their true phase and keep it.
    #[arg(long)]
    true_phase: bool,
    #[command(flatten)]
    model: ModelArgs,
}

#[derive(Args)]
struct MaskArgs {
    #[command(flatten)]
    common: Common,
    #[arg(long)]
    target: String,
    /// Fraction of typed sites to mask.
    #[arg(long, default_value_t = 0.1)]
    fraction: f64,
    #[arg(long)]
    out: String,
    #[command(flatten)]
    model: ModelArgs,
    #[command(flatten)]
    align: AlignArgs,
}

#[derive(Args)]
struct ScoreArgs {
    /// Reference holding the true genotypes (.rref or VCF).
    #[arg(long = "truth")]
    truth: String,
    /// Imputed VCFs.
    #[arg(long, num_args = 1.., required = true)]
    imputed: Vec<String>,
    /// Typed sites to leave out of the scores (VCF).
    #[arg(long)]
    sites: Option<String>,
    /// Prefix on imputed sample names to strip before matching (e.g. T_).
    #[arg(long, default_value = "")]
    strip_prefix: String,
    #[arg(long)]
    region: Option<String>,
    #[arg(long)]
    out: String,
    /// Label for the tool column.
    #[arg(long, default_value = "imputed")]
    label: String,
}

fn main() {
    let cli = Cli::parse();
    util::init_log(cli.log_json, cli.quiet);
    if let Some(t) = cli.threads {
        rayon::ThreadPoolBuilder::new().num_threads(t.max(1)).build_global().ok();
    }
    let threads = rayon::current_num_threads();
    let res = match cli.cmd {
        Cmd::Impute(a) => cmd_impute(a, threads),
        Cmd::Ref(RefCmd::Build(a)) => cmd_ref_build(a, threads),
        Cmd::Ref(RefCmd::Info { path }) => cmd_ref_info(&path),
        Cmd::Check(a) => cmd_check(a, threads),
        Cmd::Eval(EvalCmd::Folds(a)) => cmd_folds(a, threads),
        Cmd::Eval(EvalCmd::Mask(a)) => cmd_mask(a, threads),
        Cmd::Eval(EvalCmd::Score(a)) => cmd_score(a, threads),
    };
    match res {
        Ok(()) => log!("done", wall = format!("{:.2}s", util::elapsed()), peak_mem = fmt_bytes(peak_rss_bytes())),
        Err(e) => {
            eprintln!("error: {e:#}");
            std::process::exit(1);
        }
    }
}

struct Loaded {
    panel: rimpute::panel::RefPanel,
    target: rimpute::target::Target,
    reports: Vec<rimpute::target::SiteReport>,
    region: Region,
    target_header: rimpute::vcf::VcfHeader,
    map: GeneticMap,
}

fn load_inputs(c: &Common, target_path: &str, policy: &AlignPolicy, threads: usize) -> Result<Loaded> {
    let filt = SampleFilter::from_files(c.include_samples.as_deref(), c.exclude_samples.as_deref())?;
    let ref_excl: std::collections::HashSet<String> = match &c.exclude_ref_samples {
        Some(p) => util::read_id_list(p)?.into_iter().collect(),
        None => Default::default(),
    };
    let region = c.region.as_deref().map(Region::parse).transpose()?;
    let mut trd = VcfReader::open(target_path, threads, region.clone(), &|s| filt.keeps(s))?;
    let recs = trd.read_all()?;
    if recs.is_empty() {
        bail!("target {target_path} has no records{}", if region.is_some() { " in the region" } else { "" });
    }
    let chrom = recs[0].chrom.clone();
    if let Some(r) = recs.iter().find(|r| r.chrom != chrom) {
        bail!("target has more than one chromosome ({chrom}, {}); choose one with --region", r.chrom);
    }
    log!("target", samples = trd.kept.len(), records = recs.len(), chrom = chrom);
    let region = region.unwrap_or(Region { chrom: chrom.clone(), start: 1, end: u32::MAX });
    let (panel, _) = run::load_reference(&c.reference, Some(&region), &|s| filt.keeps(s) && !ref_excl.contains(s), threads, c.max_seqs)?;
    let ar = target::align(&recs, trd.kept.clone(), &panel, policy)?;
    let mut counts: Vec<_> = ar.counts.iter().collect();
    counts.sort();
    log!(
        "check",
        target_sites = ar.reports.len(),
        used = ar.target.n_markers(),
        counts = counts.iter().map(|(k, v)| format!("{}:{}", k.name(), v)).collect::<Vec<_>>().join(",")
    );
    let max_pos = recs.iter().map(|r| r.pos).max().unwrap_or(0).max(panel.markers.last().map(|m| m.pos).unwrap_or(0));
    run::check_build(&trd.header, &panel, max_pos, c.build, !c.ignore_build)?;
    let map = match &c.map {
        Some(p) => {
            let m = GeneticMap::read_plink(p, &panel.chrom)?;
            log!("map", file = p, points = m.n_points());
            m
        }
        None => {
            log!("map", warning = "\"no --map given; assuming 1 cM/Mb\"");
            GeneticMap::uniform()
        }
    };
    Ok(Loaded { panel, target: ar.target, reports: ar.reports, region, target_header: trd.header, map })
}

fn cmd_impute(a: ImputeArgs, threads: usize) -> Result<()> {
    let l = load_inputs(&a.common, &a.target, &a.align.policy(), threads)?;
    let _ = &l.target_header;
    target::write_report(&format!("{}.sites.tsv", a.out), &l.reports)?;
    let gp = !a.no_gp;
    let cmdline: Vec<String> = std::env::args().collect();
    let contig_len = l.panel.meta.iter().find_map(|m| {
        let h = rimpute::vcf::VcfHeader::parse(&format!("{m}\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")).ok()?;
        h.contigs.into_iter().find(|c| util::norm_chrom(&c.id) == util::norm_chrom(&l.panel.chrom)).and_then(|c| c.length)
    });
    let mut out = OutFile::create(&format!("{}.vcf.gz", a.out), 5)?;
    out.write(output::header(&l.target.samples, &l.panel.chrom, contig_len, gp, &cmdline.join(" "), &[]).as_bytes())?;
    let nums = NumTable::new();
    let region = l.region.clone();
    let panel = &l.panel;
    let ploidy = l.target.ploidy.clone();
    let mut n_written = 0usize;
    run::run(panel, &l.target, &l.map, &a.model.options(), |w, probs, ctx| {
        let keep = |j: usize| region.contains(&panel.chrom, panel.markers[j].pos);
        let chunks: Vec<(usize, usize)> = (w.core_start..w.core_end).step_by(1024).map(|s| (s, (s + 1024).min(w.core_end))).collect();
        // format a bounded number of chunks at a time so the text never holds a whole window
        for group in chunks.chunks(4 * rayon::current_num_threads()) {
            let texts: Vec<Vec<u8>> = group
                .par_iter()
                .map(|&(s, e)| output::format_lines(panel, &panel.chrom, s, e, w.core_start, probs, &ploidy, &ctx.typed, gp, &nums, &keep))
                .collect();
            for t in texts {
                out.write(&t)?;
            }
        }
        n_written += w.core_end - w.core_start;
        Ok(())
    })?;
    out.finish()?;
    log!("output", file = format!("{}.vcf.gz", a.out), markers = n_written);
    Ok(())
}

fn cmd_ref_build(a: RefBuildArgs, threads: usize) -> Result<()> {
    let filt = SampleFilter::from_files(a.include_samples.as_deref(), a.exclude_samples.as_deref())?;
    let region = a.region.as_deref().map(Region::parse).transpose()?;
    let t0 = util::elapsed();
    let (panel, _) = run::load_reference(&a.reference, region.as_ref(), &|s| filt.keeps(s), threads, a.max_seqs)?;
    let t1 = util::elapsed();
    let bytes = rimpute::rref::write(&panel, &a.out, &a.reference, a.level)?;
    let t2 = util::elapsed();
    let in_bytes = std::fs::metadata(&a.reference).map(|m| m.len()).unwrap_or(0);
    log!(
        "ref-build",
        read_secs = format!("{:.2}", t1 - t0),
        write_secs = format!("{:.2}", t2 - t1),
        input = fmt_bytes(in_bytes),
        output = fmt_bytes(bytes),
        ratio = format!("{:.2}", in_bytes as f64 / bytes.max(1) as f64)
    );
    // time a reload, to report what the format saves against reading the VCF
    let t3 = util::elapsed();
    let q = rimpute::rref::read(&a.out, None, &|_| true)?;
    let t4 = util::elapsed();
    log!("ref-build", reload_secs = format!("{:.2}", t4 - t3), markers = q.n_markers(), haps = q.n_haps);
    Ok(())
}

fn cmd_ref_info(path: &str) -> Result<()> {
    let h = rimpute::rref::read_header(path)?;
    println!("chrom\t{}", h.chrom);
    println!("samples\t{}", h.samples.len());
    println!("haplotypes\t{}", h.n_haps);
    println!("markers\t{}", h.n_markers);
    println!("blocks\t{}", h.n_blocks);
    println!("source\t{}", h.source);
    println!("created_by\t{}", h.created_by);
    for m in &h.meta {
        println!("meta\t{m}");
    }
    Ok(())
}

fn cmd_check(a: CheckArgs, threads: usize) -> Result<()> {
    let l = load_inputs(&a.common, &a.target, &a.align.policy(), threads)?;
    target::write_report(&a.out, &l.reports)?;
    let mut counts = std::collections::BTreeMap::new();
    for r in &l.reports {
        *counts.entry(r.status.name()).or_insert(0usize) += 1;
    }
    println!("status\tsites");
    for (k, v) in &counts {
        println!("{k}\t{v}");
    }
    // ambiguous sites whose frequencies suggest the other strand
    let suspicious = l
        .reports
        .iter()
        .filter(|r| r.status == target::SiteStatus::Ambiguous && (r.target_af - r.ref_af).abs() > 0.2 && (r.target_af - (1.0 - r.ref_af)).abs() < 0.1)
        .count();
    println!("ambiguous_af_suggests_flip\t{suspicious}");
    if let Some(f) = &a.fix {
        let t = &l.target;
        let mut out = OutFile::create(f, 6)?;
        let mut h = String::from("##fileformat=VCFv4.2\n##source=\"rimpute check --fix\"\n##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT");
        for s in &t.samples {
            h.push('\t');
            h.push_str(s);
        }
        h.push('\n');
        out.write(h.as_bytes())?;
        let nh = t.n_haps();
        for (ti, &m) in t.markers.iter().enumerate() {
            let mk = &l.panel.markers[m];
            let mut line = format!("{}\t{}\t{}\t{}\t{}\t.\tPASS\t.\tGT", l.panel.chrom, mk.pos, mk.id, mk.ref_allele, mk.alt);
            for s in 0..t.n_samples() {
                let (x, y) = (t.gt[ti * nh + 2 * s], t.gt[ti * nh + 2 * s + 1]);
                let f = |v: u8| if v == rimpute::vcf::MISSING { ".".to_string() } else { v.to_string() };
                line.push('\t');
                if y == rimpute::vcf::ABSENT {
                    line.push_str(&f(x));
                } else {
                    line.push_str(&format!("{}/{}", f(x), f(y)));
                }
            }
            line.push('\n');
            out.write(line.as_bytes())?;
        }
        out.finish()?;
        log!("check", fixed_vcf = f, sites = t.n_markers());
    }
    Ok(())
}

fn cmd_folds(a: FoldsArgs, threads: usize) -> Result<()> {
    let c = &a.common;
    let region = c.region.as_deref().map(Region::parse).transpose()?;
    let (panel, _) = run::load_reference(&c.reference, region.as_ref(), &|_| true, threads, c.max_seqs)?;
    let region = match region {
        Some(r) => r,
        None => Region::parse(&panel.chrom)?,
    };
    let eval_samples: Vec<String> = match (&a.eval_samples, &a.panel, &a.pop) {
        (Some(f), _, _) => util::read_id_list(f)?,
        (None, Some(p), Some(pop)) => eval::samples_from_panel(p, pop)?,
        _ => bail!("give --eval-samples, or --panel and --pop"),
    };
    let idx: std::collections::HashMap<&str, usize> = panel.samples.iter().enumerate().map(|(i, s)| (s.as_str(), i)).collect();
    let eval_samples: Vec<String> = eval_samples.into_iter().filter(|s| idx.contains_key(s.as_str())).collect();
    let folds = eval::make_folds(&eval_samples, a.folds);
    let typed = eval::sites_to_markers(&panel, &a.sites, threads)?;
    let map = match &c.map {
        Some(p) => GeneticMap::read_plink(p, &panel.chrom)?,
        None => GeneticMap::uniform(),
    };
    let only: Option<Vec<usize>> = a.only_folds.as_deref().map(|s| s.split(',').filter_map(|x| x.trim().parse().ok()).collect());
    let mut scorer = Scorer::new(panel.n_markers());
    let mut typed_flag = vec![false; panel.n_markers()];
    for &m in &typed {
        typed_flag[m] = true;
    }
    let mut eval_haps = Vec::new();
    let opts = a.model.options();
    let nums = NumTable::new();
    let mut timings = Vec::new();
    let mut switch_total = (0usize, 0usize);
    for (k, fold) in folds.iter().enumerate() {
        if only.as_ref().is_some_and(|o| !o.contains(&k)) {
            continue;
        }
        let t0 = util::elapsed();
        let in_fold: std::collections::HashSet<&str> = fold.iter().map(|s| s.as_str()).collect();
        let keep: Vec<bool> = panel.samples.iter().map(|s| !in_fold.contains(s.as_str())).collect();
        let refk = panel.subset_samples(&keep);
        let fold_idx: Vec<usize> = fold.iter().map(|s| idx[s.as_str()]).collect();
        for &s in &fold_idx {
            for j in 0..panel.ploidy[s] as usize {
                eval_haps.push(panel.hap_start[s] as usize + j);
            }
        }
        // typed markers: same indices in refk (markers are unchanged by sample subsetting)
        let tgt = eval::target_from_panel(&panel, &fold_idx, &typed, "T_", 1000 + k as u64, a.true_phase);
        let mut opts = opts.clone();
        if a.true_phase {
            opts.use_input_phase = std::env::var("RIMPUTE_TRUE_PHASE_ITERATE").is_err();
        }
        log!("fold", fold = k, samples = fold.len(), ref_haps = refk.n_haps, typed = typed.len());
        let mut out = if a.write_vcf {
            let mut o = OutFile::create(&format!("{}.fold{k}.vcf.gz", a.out), 5)?;
            o.write(output::header(&tgt.samples, &panel.chrom, None, true, "rimpute eval folds", &[]).as_bytes())?;
            Some(o)
        } else {
            None
        };
        let ploidy = tgt.ploidy.clone();
        let ctx = run::run(&refk, &tgt, &map, &opts, |w, probs, ctx| {
            // accumulate stats at untyped markers, with dosages rounded as in VCF output
            let stats: Vec<(usize, eval::MarkerStats)> = (w.core_start..w.core_end)
                .into_par_iter()
                .filter(|&j| !typed_flag[j] && region.contains(&panel.chrom, panel.markers[j].pos))
                .map(|j| {
                    let mut st = eval::MarkerStats::default();
                    for (si, &s) in fold_idx.iter().enumerate() {
                        let h = panel.hap_start[s] as usize;
                        let p1 = probs[2 * si][j - w.core_start] as f64 / 65535.0;
                        let (d, t, called) = if panel.ploidy[s] == 1 {
                            (p1, panel.allele(h, j) as f64, (p1 >= 0.5) as u8)
                        } else {
                            let p2 = probs[2 * si + 1][j - w.core_start] as f64 / 65535.0;
                            (p1 + p2, (panel.allele(h, j) + panel.allele(h + 1, j)) as f64, (p1 >= 0.5) as u8 + (p2 >= 0.5) as u8)
                        };
                        st.add((d * 100.0).round() / 100.0, t, called);
                    }
                    (j, st)
                })
                .collect();
            for (j, st) in stats {
                scorer.stats[j].merge(&st);
            }
            if let Some(o) = out.as_mut() {
                let keep = |j: usize| region.contains(&panel.chrom, panel.markers[j].pos);
                let txt = output::format_lines(&refk, &panel.chrom, w.core_start, w.core_end, w.core_start, probs, &ploidy, &ctx.typed, true, &nums, &keep);
                o.write(&txt)?;
            }
            Ok(())
        })?;
        if let Some(o) = out {
            o.finish()?;
        }
        let (sw, pairs) = eval::switch_errors(&panel, &fold_idx, &typed, &ctx.haps);
        switch_total.0 += sw;
        switch_total.1 += pairs;
        log!("fold", fold = k, switch_error = format!("{:.4}", sw as f64 / pairs.max(1) as f64), err = format!("{:.2e}", ctx.hmm.err), rho = format!("{:.3}", ctx.hmm.rho));
        let secs = util::elapsed() - t0;
        timings.push((k, secs));
        log!("fold", fold = k, secs = format!("{secs:.2}"), peak_mem = fmt_bytes(peak_rss_bytes()));
    }
    scorer.truth_af = eval::truth_af(&panel, &eval_haps);
    for j in 0..panel.n_markers() {
        scorer.include[j] = !typed_flag[j] && region.contains(&panel.chrom, panel.markers[j].pos);
    }
    let rows = scorer.bins(eval::DEFAULT_BINS);
    eval::print_bins(&rows, "rimpute");
    eval::write_bins(&format!("{}.bins.tsv", a.out), &rows, "rimpute")?;
    let j = serde_json::json!({
        "chrom": panel.chrom, "folds": a.folds, "eval_samples": eval_samples.len(),
        "typed_markers": typed.len(), "fold_seconds": timings,
        "switch_error_rate": switch_total.0 as f64 / switch_total.1.max(1) as f64, "peak_rss_bytes": peak_rss_bytes(), "bins": rows,
    });
    std::fs::write(format!("{}.json", a.out), serde_json::to_string_pretty(&j)?)?;
    Ok(())
}

fn cmd_mask(a: MaskArgs, threads: usize) -> Result<()> {
        let l = load_inputs(&a.common, &a.target, &a.align.policy(), threads)?;
    let mut rng = rimpute::util::Rng64::new(a.model.seed);
    let t = &l.target;
    let masked: Vec<bool> = (0..t.n_markers()).map(|_| rng.next_f64() < a.fraction).collect();
    let keep_idx: Vec<usize> = (0..t.n_markers()).filter(|&i| !masked[i]).collect();
    let nh = t.n_haps();
    let mut kept = t.clone();
    kept.markers = keep_idx.iter().map(|&i| t.markers[i]).collect();
    kept.gt = keep_idx.iter().flat_map(|&i| t.gt[i * nh..(i + 1) * nh].iter().copied()).collect();
    let mut is_masked = vec![false; l.panel.n_markers()];
    for (i, &m) in t.markers.iter().enumerate() {
        if masked[i] {
            is_masked[m] = true;
        }
    }
    let truth: std::collections::HashMap<usize, usize> = t.markers.iter().enumerate().filter(|(i, _)| masked[*i]).map(|(i, &m)| (m, i)).collect();
    log!("mask", masked = truth.len(), kept = kept.n_markers());
    let mut scorer = Scorer::new(l.panel.n_markers());
    run::run(&l.panel, &kept, &l.map, &a.model.options(), |w, probs, _ctx| {
        for j in w.core_start..w.core_end {
            let Some(&ti) = truth.get(&j) else { continue };
            for s in 0..t.n_samples() {
                let (x, y) = (t.gt[ti * nh + 2 * s], t.gt[ti * nh + 2 * s + 1]);
                if x == rimpute::vcf::MISSING || y == rimpute::vcf::MISSING {
                    continue;
                }
                let p1 = probs[2 * s][j - w.core_start] as f64 / 65535.0;
                if y == rimpute::vcf::ABSENT {
                    scorer.stats[j].add(p1, x as f64, (p1 >= 0.5) as u8);
                } else {
                    let p2 = probs[2 * s + 1][j - w.core_start] as f64 / 65535.0;
                    scorer.stats[j].add(((p1 + p2) * 100.0).round() / 100.0, (x + y) as f64, (p1 >= 0.5) as u8 + (p2 >= 0.5) as u8);
                }
            }
        }
        Ok(())
    })?;
    // bins by reference-panel allele frequency (the target may be small)
    let counts = l.panel.alt_counts();
    scorer.truth_af = counts.iter().map(|&c| c as f64 / l.panel.n_haps as f64).collect();
    scorer.include = is_masked;
    let rows = scorer.bins(eval::DEFAULT_BINS);
    eval::print_bins(&rows, "rimpute (masked sites, MAF from reference)");
    eval::write_bins(&format!("{}.bins.tsv", a.out), &rows, "rimpute")?;
    Ok(())
}

fn cmd_score(a: ScoreArgs, threads: usize) -> Result<()> {
    let region = a.region.as_deref().map(Region::parse).transpose()?;
    let (panel, _) = run::load_reference(&a.truth, region.as_ref(), &|_| true, threads, 1024).context("loading truth")?;
    let mut exclude = vec![false; panel.n_markers()];
    let mut typed = vec![false; panel.n_markers()];
    if let Some(s) = &a.sites {
        for m in eval::sites_to_markers(&panel, s, threads)? {
            exclude[m] = true;
            typed[m] = true;
        }
    }
    if let Some(r) = &region {
        for (j, m) in panel.markers.iter().enumerate() {
            if !r.contains(&panel.chrom, m.pos) {
                exclude[j] = true;
            }
        }
    }
    let mut scorer = Scorer::new(panel.n_markers());
    let mut sw = (0usize, 0usize);
    let samples = eval::score_vcfs(&panel, &a.imputed, &exclude, &a.strip_prefix, threads, &mut scorer, &typed, &mut sw)?;
    if sw.1 > 0 {
        log!("score", switch_error = format!("{:.4}", sw.0 as f64 / sw.1 as f64), het_pairs = sw.1);
    }
    let (hs, pl) = (&panel.hap_start, &panel.ploidy);
    let haps: Vec<usize> = samples.iter().flat_map(|&s| (0..pl[s] as usize).map(move |j| hs[s] as usize + j)).collect();
    scorer.truth_af = eval::truth_af(&panel, &haps);
    scorer.include = exclude.iter().map(|&e| !e).collect();
    let rows = scorer.bins(eval::DEFAULT_BINS);
    eval::print_bins(&rows, &a.label);
    eval::write_bins(&format!("{}.bins.tsv", a.out), &rows, &a.label)?;
    Ok(())
}
