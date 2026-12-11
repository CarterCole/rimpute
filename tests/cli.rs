//! End-to-end tests of the CLI on a small slice of 1000 Genomes chr22
//! (tests/data, built by scripts/make_chr22_fixture.py).

use std::io::Read;
use std::path::{Path, PathBuf};
use std::process::Command;

fn bin() -> Command {
    let mut c = Command::new(env!("CARGO_BIN_EXE_rimpute"));
    c.args(["-q", "--threads", "2"]);
    c
}

fn data(f: &str) -> String {
    format!("{}/tests/data/{f}", env!("CARGO_MANIFEST_DIR"))
}

fn tmp(name: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("rimpute-test-{}-{name}", std::process::id()));
    std::fs::create_dir_all(&d).unwrap();
    d
}

fn run(c: &mut Command) {
    let out = c.output().expect("run rimpute");
    assert!(out.status.success(), "rimpute failed: {}", String::from_utf8_lossy(&out.stderr));
}

fn gunzip(p: &Path) -> String {
    let mut s = String::new();
    flate2::read::MultiGzDecoder::new(std::fs::File::open(p).unwrap()).read_to_string(&mut s).unwrap();
    s
}

/// Aggregate r² of the MAF bin starting at `maf_lo`, from a bins.tsv written by `eval`.
fn agg_r2(bins: &Path, maf_lo: &str) -> f64 {
    let t = std::fs::read_to_string(bins).unwrap();
    let mut lines = t.lines();
    let head: Vec<&str> = lines.next().unwrap().split('\t').collect();
    let col = |name: &str| head.iter().position(|&h| h == name).unwrap_or_else(|| panic!("no {name} column"));
    let (lo, agg) = (col("maf_lo"), col("aggregate_r2"));
    let row = lines.find(|l| l.split('\t').nth(lo) == Some(maf_lo)).unwrap_or_else(|| panic!("no bin {maf_lo} in {t}"));
    row.split('\t').nth(agg).unwrap().parse().unwrap()
}

#[test]
fn check_finds_and_fixes_the_planted_sites() {
    let d = tmp("check");
    run(bin().args(["check", "--ref", &data("ref.vcf.gz"), "--target", &data("target.vcf.gz")]).arg("--out").arg(d.join("r.tsv")).arg("--fix").arg(d.join("fixed.vcf.gz")));
    let report = std::fs::read_to_string(d.join("r.tsv")).unwrap();
    for status in ["swapped", "strand_flip", "not_in_reference"] {
        assert_eq!(report.lines().filter(|l| l.split('\t').any(|f| f == status)).count(), 1, "{status} in\n{report}");
    }
    let fixed = gunzip(&d.join("fixed.vcf.gz"));
    let body: Vec<&str> = fixed.lines().filter(|l| !l.starts_with('#')).collect();
    assert_eq!(body.len(), 126, "the site absent from the reference is dropped");
}

#[test]
fn impute_from_vcf_and_rref_agree_and_are_accurate() {
    let d = tmp("impute");
    let rref = d.join("ref.rref");
    run(bin().args(["ref", "build", "--ref", &data("ref.vcf.gz")]).arg("--out").arg(&rref));
    let common = ["--target", &data("target.vcf.gz"), "--exclude-ref-samples", &data("targets.txt"), "--map", &data("chr22.map")];
    run(bin().args(["impute", "--ref", &data("ref.vcf.gz")]).args(common).arg("--out").arg(d.join("a")));
    run(bin().arg("impute").arg("--ref").arg(&rref).args(common).arg("--out").arg(d.join("b")));
    let (a, b) = (gunzip(&d.join("a.vcf.gz")), gunzip(&d.join("b.vcf.gz")));
    let body = |s: &str| s.lines().filter(|l| !l.starts_with("##")).map(str::to_owned).collect::<Vec<_>>();
    assert_eq!(body(&a), body(&b), "same result from the VCF and the .rref reference");

    for tag in ["ID=DR2", "ID=AF", "ID=IMP", "ID=GT", "ID=DS", "ID=GP"] {
        assert!(a.contains(tag), "header has {tag}");
    }
    let recs: Vec<&str> = a.lines().filter(|l| !l.starts_with('#')).collect();
    assert_eq!(recs.len(), 9664, "every reference marker is written");
    let samples = a.lines().find(|l| l.starts_with("#CHROM")).unwrap().split('\t').count() - 9;
    assert_eq!(samples, 20);
    for r in &recs {
        let f: Vec<&str> = r.split('\t').collect();
        assert_eq!(f[8], "GT:DS:GP");
        assert!(f[7].starts_with("DR2=") && f[7].contains(";AF="), "{}", f[7]);
        assert!(f[9..].iter().all(|g| g.as_bytes()[1] == b'|'), "phased output");
    }
    assert!(recs.iter().filter(|r| r.contains(";IMP")).count() > 9000, "untyped markers are flagged IMP");

    run(bin().args(["eval", "score", "--truth", &data("ref.vcf.gz")]).arg("--imputed").arg(d.join("a.vcf.gz")).args(["--sites", &data("target.vcf.gz"), "--label", "fixture"]).arg("--out").arg(d.join("score")));
    let r2 = agg_r2(&d.join("score.bins.tsv"), "0.2");
    assert!(r2 > 0.85, "common-variant r² {r2}");
}

#[test]
fn eval_folds_runs_leave_fold_out() {
    let d = tmp("folds");
    let out = d.join("f");
    run(bin()
        .args(["eval", "folds", "--ref", &data("ref.vcf.gz"), "--sites", &data("target.vcf.gz"), "--eval-samples", &data("targets.txt"), "--folds", "2", "--map", &data("chr22.map")])
        .arg("--out")
        .arg(&out));
    let r2 = agg_r2(&d.join("f.bins.tsv"), "0.2");
    assert!(r2 > 0.8, "common-variant r² {r2}");
    let j: serde_json::Value = serde_json::from_str(&std::fs::read_to_string(d.join("f.json")).unwrap()).unwrap();
    assert!(j.to_string().contains("switch_error"), "{j}");
}

#[test]
fn region_and_sample_selection() {
    let d = tmp("region");
    run(bin()
        .args(["impute", "--ref", &data("ref.vcf.gz"), "--target", &data("target.vcf.gz"), "--exclude-ref-samples", &data("targets.txt"), "--region", "22:20100000-20200000"])
        .arg("--exclude-samples")
        .arg({
            let p = d.join("drop.txt");
            std::fs::write(&p, std::fs::read_to_string(data("targets.txt")).unwrap().lines().take(5).collect::<Vec<_>>().join("\n")).unwrap();
            p
        })
        .arg("--out")
        .arg(d.join("r")));
    let v = gunzip(&d.join("r.vcf.gz"));
    let samples = v.lines().find(|l| l.starts_with("#CHROM")).unwrap().split('\t').count() - 9;
    assert_eq!(samples, 15);
    for r in v.lines().filter(|l| !l.starts_with('#')) {
        let pos: u32 = r.split('\t').nth(1).unwrap().parse().unwrap();
        assert!((20_100_000..=20_200_000).contains(&pos), "{pos} outside the region");
    }
}

#[test]
fn wrong_build_is_refused() {
    let out = bin()
        .args(["impute", "--ref", &data("ref.vcf.gz"), "--target", &data("target.vcf.gz"), "--build", "GRCh38", "--out"])
        .arg(tmp("build").join("x"))
        .output()
        .unwrap();
    assert!(!out.status.success(), "GRCh38 stated for GRCh37 inputs must fail");
}

/// Synthetic chrX: haplotypes are mosaics of a few founders; males are haploid in both
/// the reference and the target (non-PAR positions, GRCh37 length in the header).
#[test]
fn chrx_haploid_males() {
    let d = tmp("chrx");
    let mut seed = 0x9e3779b97f4a7c15u64;
    let mut rnd = move || {
        seed ^= seed << 13;
        seed ^= seed >> 7;
        seed ^= seed << 17;
        (seed >> 11) as f64 / (1u64 << 53) as f64
    };
    let (n_mark, n_found) = (600usize, 8usize);
    let founders: Vec<Vec<u8>> = (0..n_found).map(|_| (0..n_mark).map(|_| (rnd() < 0.3) as u8).collect()).collect();
    let mut mosaic = || -> Vec<u8> {
        let mut f = (rnd() * n_found as f64) as usize;
        (0..n_mark)
            .map(|m| {
                if rnd() < 0.01 {
                    f = (rnd() * n_found as f64) as usize;
                }
                founders[f][m]
            })
            .collect()
    };
    // 80 reference samples (odd ones male), 12 targets (first 6 male)
    let sample = |male: bool, h: &mut dyn FnMut() -> Vec<u8>| if male { vec![h()] } else { vec![h(), h()] };
    let refs: Vec<Vec<Vec<u8>>> = (0..80).map(|i| sample(i % 2 == 1, &mut mosaic)).collect();
    let targets: Vec<Vec<Vec<u8>>> = (0..12).map(|i| sample(i < 6, &mut mosaic)).collect();
    let pos = |m: usize| 3_000_000 + 500 * m;
    let header = |names: &[String]| {
        format!(
            "##fileformat=VCFv4.2\n##contig=<ID=X,length=155270560>\n##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{}\n",
            names.join("\t")
        )
    };
    let gt = |haps: &Vec<Vec<u8>>, m: usize, sep: char| haps.iter().map(|h| h[m].to_string()).collect::<Vec<_>>().join(&sep.to_string());
    let mut r = header(&(0..80).map(|i| format!("R{i}")).collect::<Vec<_>>());
    for m in 0..n_mark {
        let g: Vec<String> = refs.iter().map(|s| gt(s, m, '|')).collect();
        r += &format!("X\t{}\t.\tA\tG\t.\tPASS\t.\tGT\t{}\n", pos(m), g.join("\t"));
    }
    let mut t = header(&(0..12).map(|i| format!("T{i}")).collect::<Vec<_>>());
    for m in (0..n_mark).step_by(6) {
        let g: Vec<String> = targets.iter().map(|s| gt(s, m, '/').replace("1/0", "0/1")).collect();
        t += &format!("X\t{}\t.\tA\tG\t.\tPASS\t.\tGT\t{}\n", pos(m), g.join("\t"));
    }
    std::fs::write(d.join("ref.vcf"), r).unwrap();
    std::fs::write(d.join("target.vcf"), t).unwrap();
    run(bin().arg("impute").arg("--ref").arg(d.join("ref.vcf")).arg("--target").arg(d.join("target.vcf")).arg("--out").arg(d.join("x")));
    let v = gunzip(&d.join("x.vcf.gz"));
    let (mut right, mut total) = (0usize, 0usize);
    for (m, rec) in v.lines().filter(|l| !l.starts_with('#')).enumerate() {
        let f: Vec<&str> = rec.split('\t').collect();
        assert_eq!(f[0], "X");
        for (s, field) in f[9..].iter().enumerate() {
            let g = field.split(':').next().unwrap();
            if s < 6 {
                assert!(g == "0" || g == "1", "male genotype {g} should be haploid");
                let ds: f64 = field.split(':').nth(1).unwrap().parse().unwrap();
                assert!(ds <= 1.0);
            } else {
                assert_eq!(g.len(), 3, "female genotype {g} should be diploid");
            }
            if m % 6 != 0 {
                let alt: usize = g.split('|').map(|a| a.parse::<usize>().unwrap()).sum();
                let truth: usize = targets[s].iter().map(|h| h[m] as usize).sum();
                right += (alt == truth) as usize;
                total += 1;
            }
        }
    }
    let conc = right as f64 / total as f64;
    assert!(conc > 0.95, "genotype concordance at masked sites {conc}");
}
