# rimpute

Genotype phasing and imputation in Rust, along the lines of Beagle 5. It reads a target
VCF/BCF and a phased reference panel, phases the target, imputes every reference marker and
writes a Beagle-style VCF (`GT` phased, `DS`, `GP`; INFO `DR2`, `AF`, `IMP`).

```
rimpute ref build --ref ALL.chr22.phase3.vcf.gz --out chr22.rref
rimpute check     --ref chr22.rref --target chip.vcf.gz --out chip.check.tsv --fix chip.fixed.vcf.gz
rimpute impute    --ref chr22.rref --target chip.vcf.gz --map plink.chr22.GRCh37.map --out chip.imputed
rimpute eval folds --ref chr22.rref --sites chip.vcf.gz --panel integrated_call_samples_v3.20130502.ALL.panel \
                   --pop EUR --folds 5 --map plink.chr22.GRCh37.map --out eur.chr22
```

`impute` writes `PREFIX.vcf.gz` (BGZF) and `PREFIX.sites.tsv`, the per-site alignment report.

## Benchmark against Beagle 5.5

**Setup.**

- Data: 1000 Genomes phase 3 (GRCh37), chr20 and chr22.
- Targets: the 503 EUR samples, split into 5 folds of about 101 (every 5th by sorted ID). Each
  fold is masked to the sites of a consumer genotyping array (8,528 sites on chr22, 14,218 on
  chr20), with genotypes unphased.
- Reference: the other 2,403 samples. Both tools get the full panel and drop the fold's
  samples themselves (`excludesamples=` / `--exclude-ref-samples`).
- Map: Beagle's PLINK GRCh37 map for both tools.
- Scoring: every imputed VCF, Beagle's included, is scored by `rimpute eval score` against the
  1000G genotypes. Typed sites are left out and the 5 folds are pooled.

**Commands.**

- Beagle 5.5 (`beagle.27Feb25.75f.jar`, OpenJDK 21):
  `java -Xmx16g -jar beagle.27Feb25.75f.jar gt=… ref=ALL.chrN.phase3.vcf.gz excludesamples=… map=… chrom=N gp=true nthreads=8`.
- rimpute: `rimpute --threads 8 impute --ref {chrN.rref | ALL.chrN.phase3.vcf.gz} --target … --exclude-ref-samples … --map …`.
  Defaults otherwise: 10 phasing iterations, 600/1600 states.

**Machine and conditions.**

- Apple M4 Max (16 cores), 64 GB.
- Every run was under `nice -n 10`, with 8 threads, and one job at a time.
- Other jobs were running on the machine, so the 1-minute load average was 8–14 before each
  run (column below). The Beagle runs were interleaved with a first round of rimpute runs
  (same accuracy, within 5% of these times). The rimpute rows here are from a second round
  after a final change that runs two windows at once.
- Wall time, CPU time and peak RSS come from `/usr/bin/time -l`. Raw timings and per-fold
  logs are not in the repo.

| chr | tool | wall s (mean of 5) | CPU s (user+sys) | peak RSS GB | load avg (1 min) before |
|---|---|---|---|---|---|
| 22 | Beagle 5.5 (VCF.gz ref) | 15.7 (14.9–16.4) | 139 | 3.71 | 12–14 |
| 22 | rimpute (.rref ref) | 7.7 (7.7–7.8) | 51 | 1.72 | 10–13 |
| 22 | rimpute (VCF.gz ref) | 13.7 (13.6–13.7) | 82 | 2.01 | 10–12 |
| 20 | Beagle 5.5 (VCF.gz ref) | 23.3 (22.2–25.2) | 220 | 4.10 | 11–12 |
| 20 | rimpute (.rref ref) | 12.4 (12.3–12.4) | 80 | 2.26 | 8–9 |
| 20 | rimpute (VCF.gz ref) | 22.0 (21.9–22.1) | 131 | 2.18 | 8–10 |

Accuracy: mean r² is the mean of per-marker dosage r²; aggregate r² is r² over all genotypes
in the bin. MAF is from the 503 EUR samples. The VCF.gz and `.rref` references give identical
output, so one rimpute column covers both.

chr22

| MAF bin | markers | Beagle mean r² | rimpute mean r² | Beagle agg r² | rimpute agg r² |
|---|---|---|---|---|---|
| (0, 0.001] | 124041 | 0.1318 | 0.1322 | 0.5725 | 0.5984 |
| (0.001, 0.005] | 54510 | 0.4079 | 0.4126 | 0.8059 | 0.8174 |
| (0.005, 0.01] | 18486 | 0.5679 | 0.5735 | 0.8696 | 0.8762 |
| (0.01, 0.02] | 15877 | 0.6909 | 0.6958 | 0.9001 | 0.9054 |
| (0.02, 0.05] | 21152 | 0.7941 | 0.7984 | 0.9236 | 0.9274 |
| (0.05, 0.1] | 19272 | 0.8047 | 0.8100 | 0.9230 | 0.9270 |
| (0.1, 0.2] | 24203 | 0.8381 | 0.8419 | 0.9121 | 0.9160 |
| (0.2, 0.5] | 52046 | 0.8493 | 0.8543 | 0.8704 | 0.8787 |

chr20

| MAF bin | markers | Beagle mean r² | rimpute mean r² | Beagle agg r² | rimpute agg r² |
|---|---|---|---|---|---|
| (0, 0.001] | 198355 | 0.1273 | 0.1262 | 0.7835 | 0.7963 |
| (0.001, 0.005] | 86642 | 0.4490 | 0.4549 | 0.8732 | 0.8805 |
| (0.005, 0.01] | 29007 | 0.6170 | 0.6245 | 0.8933 | 0.8989 |
| (0.01, 0.02] | 23653 | 0.7313 | 0.7372 | 0.9312 | 0.9346 |
| (0.02, 0.05] | 31495 | 0.8428 | 0.8484 | 0.9540 | 0.9564 |
| (0.05, 0.1] | 30059 | 0.8712 | 0.8747 | 0.9479 | 0.9499 |
| (0.1, 0.2] | 38008 | 0.8975 | 0.9015 | 0.9478 | 0.9505 |
| (0.2, 0.5] | 79279 | 0.9193 | 0.9228 | 0.9359 | 0.9398 |

Switch error at heterozygous typed sites, pooled over folds: chr22 Beagle 5.06%, rimpute 5.33%;
chr20 Beagle 4.40%, rimpute 4.62%.

**Summary.** rimpute's imputation r² is equal to or higher than Beagle's in every bin on both
chromosomes, except mean r² for MAF ≤ 0.1% on chr20 (0.1262 vs 0.1273). Most gains are
0.003–0.007 in mean r²; I have not tested whether they are significant. Phasing switch error is
about 5% (relative) worse than Beagle's. With a `.rref` reference rimpute takes about half
Beagle's wall time, a third of its CPU time and half its memory. Reading the 1000G VCF.gz
directly costs 6 s (chr22) to 10 s (chr20). That puts it level with Beagle on wall time, while using
40–45% less CPU and memory.

**The `.rref` format** (`rimpute ref build`, 8 threads, load average 3):

| chr | VCF.gz | .rref | build time | peak RSS | loading the reference inside `impute` |
|---|---|---|---|---|---|
| 22 | 205.6 MB | 28.1 MB (7.3× smaller) | 6.6 s | 2.0 GB | 0.08 s vs 6.2 s from VCF.gz |
| 20 | 327.1 MB | 40.7 MB (8.0× smaller) | 10.6 s | 2.2 GB | 0.12 s vs 10.1 s from VCF.gz |

**Not tried or not shown.**

- chrX on real data: there is no chrX reference VCF on this machine. Haploid handling is
  tested only on synthetic data.
- Beagle with a bref3 reference: `bref3.jar` is not installed. A bref3 reference would cut
  Beagle's read time the same way `.rref` cuts rimpute's.
- BCF input: supported and unit-tested, but not timed.
- Other chromosomes and populations.
- Ultra-low-frequency calibration beyond these bins.
- An idle machine: the load average was 8–14.
- Peak memory of `ref build` (2 GB): set by read-ahead buffers, not the panel (206 MB). Not
  yet reduced.
- Statistical significance of the per-bin differences.


## Commands

| command | what it does |
|---|---|
| `impute` | phase + impute. `--region chr:start-end`, `--include-samples` / `--exclude-samples` (target and reference), `--exclude-ref-samples`, `--build GRCh37\|GRCh38`, `--use-input-phase`, `--no-gp`, model options (`--states`, `--phase-states`, `--phase-iterations`, `--window`, `--overlap`, `--err`, `--rho`, `--no-estimate`, `--seed`) |
| `ref build` | VCF/BCF reference → `.rref` (one chromosome per file); `ref info` prints its header |
| `check` | target vs reference: REF/ALT swaps, strand flips, A/T and C/G sites, REF mismatches, duplicates, sites missing from the reference. TSV report; `--fix` writes a corrected target VCF |
| `eval folds` | leave-fold-out: reference samples of one population are split into k folds; each fold is masked to the chip sites, removed from the reference, imputed, and scored. r², aggregate r² and concordance by MAF bin, plus switch error |
| `eval mask` | hide a fraction of a target's own typed sites and score their imputation |
| `eval score` | score any imputed VCF (rimpute's or Beagle's) against a truth panel |

Global options: `--threads N`, `--log-json`, `-q`.

### Progress and resources

Every stage prints one line, `[rimpute  12.3s] stage key=value ...` (or a JSON object with
`--log-json`): reference load, alignment counts, build check, each phasing iteration, parameter
estimates, each window, output. The last line gives wall time and peak resident memory.

### Target checks

Each target site is matched to the reference by position and alleles:

- `match`: same REF/ALT.
- `swapped`: REF and ALT exchanged. Fixed by recoding genotypes unless `--no-fix-swaps`.
- `strand_flip`, `strand_flip_swapped`: alleles given on the other strand. Fixed unless
  `--no-fix-strand`.
- `ambiguous_AT_CG`: an A/T or C/G site whose alleles match the reference as written. Kept
  unless `--drop-ambiguous`. `check` also counts the ones whose target allele frequency points
  to a flip.
- `ambiguous_unresolved`: an A/T or C/G site given with REF and ALT exchanged. A swap and a strand
  flip cannot be told apart, so it is dropped.
- `monomorphic_match`: the target has only REF, which matches. Kept.
- `allele_mismatch` (REF/ALT differ from the reference at that position), `not_in_reference`,
  `duplicate`: dropped.

`impute` applies the same rules and writes the per-site report next to its output.

### Builds, chrX, multi-allelic sites

- **Genome build.** GRCh37 vs GRCh38 is read from contig lengths, `assembly=` or `##reference`
  in each header. A disagreement between target and reference, or with `--build`, is an error
  unless `--ignore-build`. A reference with positions past the end of the stated build's
  chromosome is also an error.
- **chrX.** Samples written haploid (`GT=0`/`1`) are haploid. Males are haploid in the target
  and the reference outside the PARs. Haploid targets get haploid `GT`, `DS` in [0,1] and a
  two-value `GP`. A sample that changes ploidy within the region is an error, so impute the
  PARs separately (as with Beagle).
- **Multi-allelic records** are split into biallelic markers on reading the reference. Target
  records are matched to them by allele.

## How it works

**Input.** VCF/BCF reading uses [noodles](https://github.com/zaeleus/noodles) for BGZF, BCF,
and tabix/CSI index seeking, with a hand-written parallel text parser for the genotype columns
(the hot path). noodles was chosen over rust-htslib because it is pure Rust, so no C toolchain
or htslib build is needed. It has multithreaded BGZF decoding, and it is easy to drop down
to raw bytes where speed matters. Region queries use the index when there is one, and fall back
to a filtered scan when there is not.

**Reference panel.** Markers are grouped into blocks. Each block stores the distinct haplotype
sequences seen in it (at most 1024), a haplotype → sequence map, and per-marker carrier lists
of the minority allele. This is the layout of Beagle's bref3. The `.rref` file is that structure
with a JSON header, a zstd marker table, independently zstd-compressed blocks and a block index.
A region loads only the blocks it touches, and blocks decode in parallel.

**Model.** Li–Stephens haploid HMM over the typed markers. Switch probability between
consecutive markers is `1 − exp(−ρ·Δcm)`, with Δcm taken from the PLINK `.map` (linear
interpolation; 1 cM/Mb without a map). Emissions are `1−ε` / `ε`. The state space for each target
haplotype is a set of K composite reference haplotypes, as in Beagle 5. Every 0.1 cM a
positional BWT, run over reference and target haplotypes at the typed markers, gives the
nearest neighbours above and below the target. Those neighbours fill the K slots, and the
least recently matched slot is replaced at the midpoint of the gap.

**Phasing first.** The target is phased before imputation:

1. Genotypes start in random phase. If the target is already phased, that phase is the
   starting point; `--use-input-phase` keeps it and skips phasing.
2. Each iteration runs, for every sample, a two-haplotype forward sweep that decides each
   heterozygote. The options are keep, swap the rest of the haplotype, flip this het only, or
   flip only what follows. They are scored from stored backward vectors.
3. States are drawn from the reference, from the other targets' current haplotypes, and from
   reference haplotypes with the longest runs free of opposite homozygotes. The sweep direction
   alternates between iterations.
4. Missing genotypes are filled from posteriors.
5. After three iterations, ρ and ε are estimated by EM on up to 40 haplotypes. Phasing
   continues with those values (10 iterations in all, 600 states).

**Imputation.** The chromosome is cut into overlapping windows (40 cM, 4 cM overlap). Windows
run two at a time in parallel with rayon, and the target haplotypes within each window run in
parallel too (1600 states). Each window keeps only its central part, split at the middle of
the overlap. The forward–backward
posterior at each typed marker is kept sparse (states above 1e-4 of the maximum). Between typed
markers it is interpolated linearly in cM. Reference markers are evaluated by summing posterior
weight over each block's distinct sequences, using whichever of the touched sequences or the
allele carriers is shorter. For imputation ρ is the EM estimate × `--rho-scale` (3). The EM
estimate fits the switching between composite haplotypes, which already absorb part of the
recombination, so it is too low for interpolation; the factor was set by a scan on chr22.

**Output.** `DS` = p₁ + p₂, `GP` = product of the haplotype probabilities, `DR2` as Beagle
computes it, `AF` = mean dosage / ploidy, `IMP` on untyped markers. BGZF is compressed in
parallel with libdeflate.

## Testing

`cargo test` runs:

- unit tests: VCF parsing, panel round trip, `.rref` round trip, PBWT, HMM, phasing, windows,
  output formatting;
- CLI tests (`tests/cli.rs`) on a 300 kb slice of 1000 Genomes chr22 (`tests/data`, built by
  `scripts/make_chr22_fixture.py`: 150 reference + 20 EUR target samples, 126 chip-like sites
  with a planted swap, strand flip and missing site). They cover `check --fix`, `ref build`,
  `impute` from VCF and `.rref` (identical output, accuracy), `eval folds`, region and sample
  selection, the build check, and a synthetic chrX with haploid males.

Diagnostics used during development (environment variables, not part of the interface):
`RIMPUTE_NO_TARGET_STATES` (phase without other targets as states),
`RIMPUTE_TRUE_PHASE_ITERATE` (with `eval folds --true-phase`), and `RIMPUTE_SWITCH_MIN_MAF`.

## Licence

Licensed under either of [Apache License, Version 2.0](LICENSE-APACHE) or
[MIT license](LICENSE-MIT) at your option.
