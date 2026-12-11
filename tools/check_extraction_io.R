#!/usr/bin/env Rscript
# check_extraction_io.R
# What: reads a real extraction directory written by the Python extractor with the R package's readers and checks shapes,
#       columns and a few known values.
# Why: the two halves of lasco meet at the extraction directory (bins h5ad, fragment table + tabix index, cells QC);
#      the R tests use simulated data written by R, so only this check reads what the Python side writes.
# Usage: Rscript tools/check_extraction_io.R <extraction dir>   (or the directory in LASCO_EXTRACT_DIR)
#        The directory is the Python test suite's synthetic sample (python/tests/conftest.py, fixture `extracted`),
#        written by tools/tiny_extraction.py with the same sample at 50 kb bins in <extraction dir>_50kb and `lasco
#        combine` of the sample with a copy of itself (labels A and B, B normal) in <extraction dir>_combined; the
#        expected values below are documented there.
# Inputs: <dir>/bins_100kb.h5ad (found with bins_file()), fragments.tsv.gz (+ .tbi), cells_qc.tsv, summary.json;
#         <dir>_50kb/bins_50kb.h5ad; <dir>_combined/ (bins, fragments, cells_qc.tsv, cell_meta.tsv, summary.json,
#         alleles_dna.h5ad)
# Outputs: none (stops at the first failed check; prints "extraction io ok" at the end)

suppressPackageStartupMessages({
  if (!"lasco" %in% loadedNamespaces()) library(lasco)
  library(data.table)
})
args = commandArgs(trailingOnly = TRUE)
dir = if (length(args)) args[1] else Sys.getenv("LASCO_EXTRACT_DIR")
if (!nzchar(dir) || !dir.exists(dir)) stop("usage: Rscript check_extraction_io.R <extraction dir>")
ns = asNamespace("lasco")
check = function(ok, what) {
  if (!isTRUE(ok)) stop("check failed: ", what, call. = FALSE)
  cat("ok  ", what, "\n")
}
CELL_A = "AAAACCCCGGGGTTTT"
CELL_B = "CCCCGGGGTTTTAAAA"

# ---- bins h5ad --------------------------------------------------------------------------------------------------
check(identical(bins_file(dir), file.path(dir, "bins_100kb.h5ad")), "bins_file: bins_100kb.h5ad")
scn = read_bins_h5ad(bins_file(dir))
check(inherits(scn, "scn"), "read_bins_h5ad returns an scn object")
check(identical(colnames(scn$counts), sort(c(CELL_A, CELL_B))), "two cells, in the file's order")
check(identical(scn$cells$cell, colnames(scn$counts)), "cells table matches the matrix columns")
check(nrow(scn$bins) == 19 && nrow(scn$counts) == 19, "19 bins (chr1 10, chr2 5, chrM 1, chrX 3)")
check(all(c("bin", "chrom", "start", "end", "bin_id", "gc", "frac_blacklist", "is_centromere") %in% names(scn$bins)),
      "bins columns")
check(is.numeric(scn$bins$start) && is.numeric(scn$bins$end) && is.logical(scn$bins$is_centromere), "bins column types")
check(identical(as.integer(table(scn$bins$chrom)[c("chr1", "chr2", "chrM", "chrX")]), c(10L, 5L, 1L, 3L)),
      "bins per chromosome")
b0 = which(scn$bins$chrom == "chr1" & scn$bins$start == 0)
check(scn$counts[b0, CELL_A] == 12, "depth: 12 fragments of cell A in chr1:0-100000")
check(all(c("span", "frag_long", "frag_short", "hapA", "hapB") %in% names(scn$layers)), "depth layers present")
check(all(vapply(scn$layers, function(m) identical(dim(m), dim(scn$counts)), logical(1))), "layer shapes")
check(sum(scn$layers$hapA) == 1 && sum(scn$layers$hapB) == 1, "one haplotype-A and one haplotype-B fragment")
check(all(c("n_pass", "n_records") %in% names(scn$cells)), "per-cell QC in obs")
check(scn$cells[cell == CELL_A, n_pass] == 20 && scn$cells[cell == CELL_B, n_pass] == 7, "n_pass per cell")

# ---- cells_qc.tsv and the caller's sample reader ----------------------------------------------------------------
qc = read_cells_qc(file.path(dir, "cells_qc.tsv"))
check(names(qc)[1] == "cell" && setequal(qc$cell, c(CELL_A, CELL_B)), "read_cells_qc: cell column first, two cells")
# summary.json (written last by the merge) reads as YAML; its format_version, when stamped, is one this package reads
sj = file.path(dir, "summary.json")
check(file.exists(sj), "summary.json present (a finished merge)")
sm = yaml::read_yaml(sj, readLines.warn = FALSE)                  # json.dump() writes no final newline
check(is.list(sm) && is.numeric(sm$n_cells) && sm$n_cells == 2, "summary.json reads with yaml::read_yaml (n_cells 2)")
fv = withCallingHandlers(ns$check_extraction(dir), warning = function(w) stop("check_extraction warned: ", conditionMessage(w)))
check(is.na(fv) == is.null(sm$format_version) && (is.na(fv) || fv <= ns$EXTRACTION_FORMAT_VERSION),
      sprintf("check_extraction: format_version %s", if (is.na(fv)) "absent" else format(fv)))
sd = ns$read_sample_depth(dir, layers = "span")
check(identical(sd$fragments, file.path(dir, "fragments.tsv.gz")), "read_sample_depth: fragment table found")
check(identical(sd$cells$cell, colnames(sd$counts)) && all(names(qc) %in% names(sd$cells)),
      "read_sample_depth: QC columns merged in matrix order")
check(identical(names(sd$layers), "span"), "read_sample_depth: requested layer only")
meta = make_cell_meta(cells_qc = dir)
check(setequal(meta$cell, c(CELL_A, CELL_B)) && "qc_pass" %in% names(meta), "make_cell_meta on the directory")

# ---- fragment table ---------------------------------------------------------------------------------------------
ff = file.path(dir, "fragments.tsv.gz")
fr = read_fragments(ff)
cols = c("chrom", "start", "end", "cell", "strand", "mapq", "flags", "len", "piece", "npieces", "hap", "nsnp", "ps", "read_id")
check(identical(names(fr), cols), "read_fragments: the extractor's columns, in order")
check(identical(ns$fragment_columns(ff), cols) && identical(ns$FRAG_COLUMNS, cols),
      "fragment table header: the columns the tabix path of read_votes assumes for a table without a header")
check(setequal(fr$cell, c(CELL_A, CELL_B)) && sum(fr$cell == CELL_A) == 20, "read_fragments: 20 fragments of cell A")
check(is.character(fr$hap) && all(fr$hap %in% c("U", "A", "B", "N")), "read_fragments: haplotype labels")
r1 = fr[chrom == "chr2" & start == 900]
check(nrow(r1) == 1 && r1$cell == CELL_A && r1$hap == "A" && r1$nsnp == 3 && r1$ps == 1000, "read_fragments: read R1")
reg = data.table(chrom = "chr2", start = 0, end = NA_real_)
fr2 = read_fragments(ff, regions = reg)
check(nrow(fr2) == 5 && all(fr2$chrom == "chr2"), "read_fragments with a region (tabix index): 5 chr2 fragments")
check(nrow(read_fragments(ff, regions = data.table(chrom = "chr1", start = 10000, end = 10001))) == 2,
      "read_fragments: 2 fragments overlap chr1:10000-10001")

# ---- allele votes: tabix command line and the R fallback agree --------------------------------------------------
cells = colnames(scn$counts)
atoms = atoms_from_regions(scn$bins, data.table(chrom = "chr2", start = 0, end = NA_real_))
check_atoms(atoms)
want = data.table(cell = match(c(CELL_A, CELL_B), cells), nA = c(1L, 0L), nB = c(0L, 1L))
v_r = read_votes(ff, cells, atoms, chroms = "chr2", tabix = NULL)
check_votes(v_r)
check(identical(v_r[order(cell), .(cell, nA, nB)], want[order(cell)]) && all(v_r$ps == 1000),
      "read_votes (R fallback): one A vote (cell A) and one B vote (cell B) in phase set 1000")
tbx = unname(Sys.which("tabix"))
if (nzchar(tbx)) {
  v_t = read_votes(ff, cells, atoms, chroms = "chr2", tabix = tbx)
  check(identical(v_t, v_r), "read_votes (tabix command line) equals the R fallback")
  hf = ns$read_hap_fragments(ff, "chr2", tabix = tbx)
  check(identical(names(hf), c("start", "end", "cell", "hap", "ps")) && nrow(hf) == 2, "read_hap_fragments (tabix)")
} else {
  cat("skip tabix not on the PATH: the tabix path of read_votes was not checked\n")
}
# ---- the same sample at 50 kb bins: bins_50kb.h5ad, found by the sample reader -------------------------------------
dir50 = paste0(sub("/+$", "", dir), "_50kb")
if (!dir.exists(dir50)) stop("no ", dir50, " (tools/tiny_extraction.py writes it next to the extraction directory)")
check(identical(bins_file(dir50), file.path(dir50, "bins_50kb.h5ad")), "bins_file: the one bins_50kb.h5ad")
sd50 = ns$read_sample_depth(dir50)
check(identical(as.integer(table(sd50$bins$chrom)[c("chr1", "chr2", "chrM", "chrX")]), c(20L, 10L, 1L, 6L)),
      "50 kb: 37 bins (chr1 20, chr2 10, chrM 1, chrX 6)")
check(all(sd50$bins[chrom != "chrM", end - start] == 50000), "50 kb: bin width")
check(sum(sd50$counts) == sum(scn$counts) && identical(sd50$fragments, file.path(dir50, "fragments.tsv.gz")),
      "50 kb: the same fragments as at 100 kb")
b50 = which(sd50$bins$chrom == "chr1" & sd50$bins$start %in% c(0, 50000))
check(identical(as.numeric(sd50$counts[b50, CELL_A]), c(8, 4)),
      "50 kb: cell A's 12 fragments of chr1:0-100000 split 8 + 4 at 50 kb")
# ---- a combined directory (lasco combine): the sample and a copy of itself as libraries A and B -------------------
dirc = paste0(sub("/+$", "", dir), "_combined")
if (!dir.exists(dirc)) stop("no ", dirc, " (tools/tiny_extraction.py writes it next to the extraction directory)")
lab = function(x, l) paste0(x, "-", l)
cc = c(lab(cells, "A"), lab(cells, "B"))
fvc = withCallingHandlers(ns$check_extraction(dirc), warning = function(w) stop("check_extraction warned: ", conditionMessage(w)))
check(identical(fvc, fv), "combined: check_extraction, the format_version of the libraries")
sdc = ns$read_sample_depth(dirc)
check(identical(sdc$cells$cell, cc) && identical(colnames(sdc$counts), cc), "combined: cells <barcode>-<label>, A then B")
check(identical(unname(as.matrix(sdc$counts[, lab(cells, "B")])), unname(as.matrix(scn$counts))) &&
      sum(sdc$counts) == 2 * sum(scn$counts), "combined: each library's counts unchanged (bins not summed)")
check(identical(sdc$bins$bin_id, scn$bins$bin_id), "combined: the libraries' bins")
qcc = read_cells_qc(file.path(dirc, "cells_qc.tsv"))
check("library" %in% names(qcc) && identical(qcc[match(cc, cell), library], rep(c("A", "B"), each = 2)),
      "combined: cells_qc.tsv library column")
check(identical(qcc[cell == lab(CELL_A, "B"), n_pass], qc[cell == CELL_A, n_pass]), "combined: per-cell QC unchanged")
cmc = fread(file.path(dirc, "cell_meta.tsv"))
check(identical(names(cmc), c("cell", "library", "flat")) && identical(cmc[match(cc, cell), flat], rep(c(FALSE, TRUE), each = 2)),
      "combined: cell_meta.tsv flat TRUE for the normal library B")
mc = make_cell_meta(cells_qc = dirc)
check(setequal(mc$cell, cc), "combined: make_cell_meta on the directory")
ffc = file.path(dirc, "fragments.tsv.gz")
frc = read_fragments(ffc)
check(sum(frc$cell == lab(CELL_A, "B")) == 20 && nrow(frc) == 2 * nrow(fr), "combined: read_fragments, each library's fragments")
vc = read_votes(ffc, cc, atoms, chroms = "chr2", tabix = NULL)
check_votes(vc)
wantc = data.table(cell = match(c(lab(CELL_A, "A"), lab(CELL_B, "A"), lab(CELL_A, "B"), lab(CELL_B, "B")), cc),
                   nA = c(1L, 0L, 1L, 0L), nB = c(0L, 1L, 0L, 1L))
check(identical(vc[order(cell), .(cell, nA, nB)], wantc[order(cell)]), "combined: read_votes, each library's votes")
if (nzchar(tbx)) check(identical(read_votes(ffc, cc, atoms, chroms = "chr2", tabix = tbx), vc),
                       "combined: read_votes (tabix command line) equals the R fallback")
# the combined allele layer as cdna_support() reads it (allele_h5_meta(): obs cells, var SNP table)
ad1 = ns$allele_h5_meta(file.path(dir, "alleles_dna.h5ad"))
adc = ns$allele_h5_meta(file.path(dirc, "alleles_dna.h5ad"))
snp_key = c("chrom", "pos", "ref", "alt", "hap_of_alt", "ps")
check(identical(adc$cells, c(lab(ad1$cells, "A"), lab(ad1$cells, "B"))) && nrow(adc$var) == nrow(ad1$var) &&
      all(vapply(snp_key, function(k) identical(as.character(adc$var[[k]]), as.character(ad1$var[[k]])), TRUE)),
      "combined: alleles_dna.h5ad cells <barcode>-<label> and the libraries' SNP table (allele_h5_meta)")
check(identical(as.numeric(adc$var$n_other), 2 * as.numeric(ad1$var$n_other)), "combined: n_other summed over the libraries")
cat("extraction io ok\n")
