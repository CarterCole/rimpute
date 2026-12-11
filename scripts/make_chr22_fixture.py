#!/usr/bin/env python3
"""Build the small chr22 test fixture in tests/data from public 1000 Genomes phase 3 data.

usage: make_chr22_fixture.py ALL.chr22.phase3.vcf.gz integrated_call_samples_v3.20130502.ALL.panel \
           plink.chr22.GRCh37.map OUTDIR

Writes:
  ref.vcf.gz      150 reference + 20 target samples, phased, biallelic SNVs in 20.00-20.30 Mb
  target.vcf.gz   the 20 target samples at every 6th common site, unphased, with three
                  deliberately broken sites (REF/ALT swapped, strand flipped, absent from ref)
  targets.txt     the 20 target sample ids
  chr22.map       PLINK map lines covering the region
"""
import gzip, random, sys

START, END = 20_000_000, 20_300_000
vcf, panel, plink_map, out = sys.argv[1:5]
rng = random.Random(22)

pops = {}
for line in open(panel):
    f = line.split()
    if f[0] != "sample":
        pops.setdefault(f[2], []).append(f[0])
eur = sorted(pops["EUR"])
targets = sorted(rng.sample(eur, 20))
others = sorted(s for g in pops.values() for s in g if s not in targets)
refs = sorted(rng.sample(others, 150))
keep = sorted(targets + refs)

rows = []
with gzip.open(vcf, "rt") as fh:
    for line in fh:
        if line.startswith("##"):
            continue
        if line.startswith("#CHROM"):
            header = line.rstrip("\n").split("\t")
            col = {s: i for i, s in enumerate(header)}
            idx = [col[s] for s in keep]
            continue
        f = line.split("\t", 2)
        pos = int(f[1])
        if pos < START:
            continue
        if pos > END:
            break
        f = line.rstrip("\n").split("\t")
        if len(f[3]) != 1 or len(f[4]) != 1 or f[4] not in "ACGT":
            continue
        gts = [f[i].split(":")[0] for i in idx]
        rows.append((pos, f[2], f[3], f[4], gts))

comp = {"A": "T", "C": "G", "G": "C", "T": "A"}
head = ["##fileformat=VCFv4.2", "##contig=<ID=22,length=51304566,assembly=GRCh37>",
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">']
with gzip.open(f"{out}/ref.vcf.gz", "wt") as o:
    o.write("\n".join(head) + "\n")
    o.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(keep) + "\n")
    for pos, id_, r, a, gts in rows:
        o.write(f"22\t{pos}\t{id_}\t{r}\t{a}\t.\tPASS\t.\tGT\t" + "\t".join(gts) + "\n")

ti = [keep.index(s) for s in targets]
common = []
for row in rows:
    alt = sum(g.count("1") for g in row[4])
    af = alt / (2 * len(keep))
    if 0.05 <= af <= 0.95 and {row[2], row[3]} not in ({"A", "T"}, {"C", "G"}):
        common.append(row)
chip = common[::6]
with gzip.open(f"{out}/target.vcf.gz", "wt") as o:
    o.write("\n".join(head) + "\n")
    o.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(targets) + "\n")
    for n, (pos, id_, r, a, gts) in enumerate(chip):
        g = [gts[i].replace("|", "/") for i in ti]
        g = ["0/1" if x == "1/0" else x for x in g]
        if n == 5:  # REF/ALT swapped
            r, a = a, r
            g = ["/".join(str(1 - int(c)) for c in x.split("/")) for x in g]
            g = ["0/1" if x == "1/0" else x for x in g]
        elif n == 9:  # reported on the other strand
            r, a = comp[r], comp[a]
        o.write(f"22\t{pos}\t{id_}\t{r}\t{a}\t.\tPASS\t.\tGT\t" + "\t".join(g) + "\n")
        if n == 13:  # a site the reference does not have
            o.write(f"22\t{pos + 1}\t.\tA\tG\t.\tPASS\t.\tGT\t" + "\t".join(["0/1"] * len(targets)) + "\n")

open(f"{out}/targets.txt", "w").write("\n".join(targets) + "\n")
with open(f"{out}/chr22.map", "w") as o:
    for line in open(plink_map):
        p = int(line.split()[3])
        if START - 200_000 <= p <= END + 200_000:
            o.write(line)
print(f"{len(rows)} ref sites, {len(chip)} target sites, {len(keep)} samples")
