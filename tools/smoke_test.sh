#!/usr/bin/env bash
# smoke_test.sh: end-to-end check of an installation (conda env, container or source install): the extractor's CLI
# answers, a tiny BAM written here goes through the extractor (the pysam / htslib path of `scphasedcn run`), a
# simulated extraction directory goes through the caller's command line, and the outputs exist.
# Usage: tools/smoke_test.sh [workdir]                  everything
#        tools/smoke_test.sh --extract-only [workdir]   the extractor part only (no R needed)
#   container: apptainer exec scphasedcn.sif bash tools/smoke_test.sh
# Needs on the PATH: the extractor (default `scphasedcn`; SCPHASEDCN_BIN overrides it, e.g.
# SCPHASEDCN_BIN="python -m scphasedcn.cli" for a source tree on PYTHONPATH), python with pysam, samtools, bgzip,
# tabix; and, unless --extract-only, Rscript with the scphasedcn R package.
set -euo pipefail
EXTRACT_ONLY=0
if [ "${1:-}" = "--extract-only" ]; then EXTRACT_ONLY=1; shift; fi
W=${1:-$(mktemp -d)}
mkdir -p "$W"
read -r -a SCP <<< "${SCPHASEDCN_BIN:-scphasedcn}"

# ---- extractor: a tiny sample written from scratch (the layout of python/tests/conftest.py), then `scphasedcn run`.
# Two contigs (chr1 300 kb, chr2 200 kb; random sequence), two whitelisted cells and one unlisted barcode, reads named
# <CB>_#<uuid>_+1of1 with the CB tag, and three phased heterozygous SNPs on chr1 covered by reads of both haplotypes.
smoke_extract() {
  local d="$1/extract_input" o="$1/extract"
  mkdir -p "$d"
  "${SCP[@]}" --version
  "${SCP[@]}" run --help > /dev/null
  python - "$d" <<'EOF'
import random, sys
d = sys.argv[1]
rng = random.Random(1)
contigs = [("chr1", 300_000), ("chr2", 200_000)]
seqs = {c: "".join(rng.choice("ACGT") for _ in range(n)) for c, n in contigs}
with open(f"{d}/genome.fa", "w") as fh:
    for c, _ in contigs:
        fh.write(f">{c}\n" + "".join(seqs[c][i:i + 60] + "\n" for i in range(0, len(seqs[c]), 60)))
cells = ["AAAACCCCGGGGTTTT", "CCCCGGGGTTTTAAAA"]
with open(f"{d}/barcodes.tsv", "w") as fh:
    fh.write(cells[0] + "\n" + cells[1] + "-1\n")
# phased het SNPs on chr1 (1-based VCF positions); alt = the base after the reference base in ACGT
snps = [5_001, 5_301, 150_001]
alt = {p: "ACGT"[("ACGT".index(seqs["chr1"][p - 1]) + 1) % 4] for p in snps}
with open(f"{d}/snps.vcf", "w") as fh:
    fh.write("##fileformat=VCFv4.2\n"
             '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
             '##FORMAT=<ID=PS,Number=1,Type=Integer,Description="Phase set">\n'
             + "".join(f"##contig=<ID={c},length={n}>\n" for c, n in contigs)
             + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE\n")
    for p in snps:
        fh.write(f"chr1\t{p}\t.\t{seqs['chr1'][p - 1]}\t{alt[p]}\t50\tPASS\t.\tGT:PS\t0|1:5001\n")
recs = []
def read(cb, chrom, start, length, hap=0, flag=0, mapq=60):
    # hap 1: reference bases at the SNPs (haplotype A of GT 0|1); hap 2: alternative bases (haplotype B)
    n = len(recs)
    s = list(seqs[chrom][start:start + length])
    if chrom == "chr1" and hap == 2:
        for p in snps:
            if start <= p - 1 < start + length:
                s[p - 1 - start] = alt[p]
    name = f"{cb}_#{n:08x}-0000-4000-8000-{n:012x}_+1of1"
    recs.append((chrom, start, f"{name}\t{flag}\t{chrom}\t{start + 1}\t{mapq}\t{length}M\t*\t0\t0\t{''.join(s)}\t"
                 f"{'I' * length}\tCB:Z:{cb}"))
for i, cb in enumerate(cells):
    for k in range(40):
        c, n = contigs[k % 2]
        read(cb, c, rng.randrange(0, n - 3000), 2000 + rng.randrange(0, 1000))
    for k in range(6):                              # SNP reads: the first cell on haplotype A, the second on B
        read(cb, "chr1", 4_500 + 50 * k, 1_500, hap=i + 1)
    read(cb, "chr1", 150_000 - 400, 800, hap=i + 1)
    read(cb, "chr1", 200_000, 1_000, flag=1024)     # duplicate: skipped
    read(cb, "chr1", 210_000, 1_000, flag=512)      # QC-fail: skipped
    read(cb, "chr1", 220_000, 1_000, mapq=5)        # below --min-mapq: skipped
read("GGGGTTTTAAAACCCC", "chr2", 1_000, 1_000)      # unlisted barcode
recs.sort(key=lambda r: ([c for c, _ in contigs].index(r[0]), r[1]))
with open(f"{d}/reads.sam", "w") as fh:
    fh.write("@HD\tVN:1.6\tSO:unsorted\n" + "".join(f"@SQ\tSN:{c}\tLN:{n}\n" for c, n in contigs))
    fh.write("".join(r[2] + "\n" for r in recs))
with open(f"{d}/blacklist.bed", "w") as fh:
    fh.write("chr1\t250000\t260000\n")
with open(f"{d}/centromeres.tsv", "w") as fh:
    fh.write("chr\tstart\tcen.left.base\tcen.right.base\tend\nchr1\t1\t100001\t110000\t300000\n"
             "chr2\t1\t80001\t90000\t200000\n")
EOF
  samtools faidx "$d/genome.fa"
  cut -f 1,2 "$d/genome.fa.fai" > "$d/chrom.sizes"
  samtools sort -o "$d/sample.bam" "$d/reads.sam"
  samtools index "$d/sample.bam"
  bgzip -f "$d/snps.vcf"
  tabix -f -p vcf "$d/snps.vcf.gz"
  "${SCP[@]}" run --bam "$d/sample.bam" --barcodes "$d/barcodes.tsv" --fasta "$d/genome.fa" \
    --chrom-sizes "$d/chrom.sizes" --blacklist "$d/blacklist.bed" --centromeres "$d/centromeres.tsv" \
    --snps "$d/snps.vcf.gz" --phased --out "$o" --jobs 1
  for f in bins_100kb.h5ad fragments.tsv.gz fragments.tsv.gz.tbi cells_qc.tsv alleles_dna.h5ad summary.json; do
    test -s "$o/$f" || { echo "missing extractor output: $f" >&2; exit 1; }
  done
  python - "$o" <<'EOF'
import json, sys
s = json.load(open(f"{sys.argv[1]}/summary.json"))
assert s["n_cells"] == 2, s["n_cells"]
assert s["chroms"] == ["chr1", "chr2"], s["chroms"]
assert s["bins"]["n_bins"] == 5 and s["bins"]["total_counts"] > 0, s["bins"]
assert s["alleles_dna"]["n_snps"] == 3 and s["alleles_dna"]["total_dp"] > 0, s["alleles_dna"]
print(f"extraction: {s['bins']['total_counts']} counts in {s['bins']['n_bins']} bins, "
      f"{s['alleles_dna']['total_dp']} SNP observations")
EOF
  echo "extractor smoke test passed: $o"
}

smoke_extract "$W"
if [ "$EXTRACT_ONLY" = 1 ]; then exit 0; fi

# ---- caller: a simulated extraction directory through call_scn.R
CALL=$(command -v call_scn.R || Rscript -e 'cat(system.file("scripts", "call_scn.R", package = "scphasedcn"))')
Rscript - "$W" <<'EOF'
suppressPackageStartupMessages({ library(scphasedcn); library(data.table) })
w = commandArgs(trailingOnly = TRUE)[1]
ev = data.table(chrom = "chr1", start = 0, end = 24e6, cnA = 1L, cnB = 0L, type = "private")
s = simulate_scn(n_cells = 80, sex = "female", cell_types = c(a = 0.5, b = 0.5), events = ev, private_frac = 0.1,
                 multiplet_rate = 0, depth = c(meanlog = log(12000), sdlog = 0.3), phase_block_mean = 1e9,
                 switch_rate = 2e-6, seed = 1)
invisible(write_sim_dataset(s, file.path(w, "sim")))
cen = s$scn$bins[, .(cstart = 1, len = max(end)), by = chrom]
fwrite(cen[, .(chrom, cstart, cen_left = 0.4 * len, cen_right = 0.4 * len, cend = len)], file.path(w, "cen.tsv"), sep = "\t")
EOF
Rscript "$CALL" --dir "$W/sim" --out "$W/caller" --sex female --centromeres "$W/cen.tsv" --null-cells select --cores 2
for f in cells.tsv calls.tsv events.tsv thresholds.tsv params.yaml NOTES.md result.rds; do
  test -s "$W/caller/$f" || { echo "missing output: $f" >&2; exit 1; }
done
echo "smoke test passed: $W/caller"
