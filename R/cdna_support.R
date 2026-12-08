# cdna_support.R
# What: cDNA allelic support of the clone-level events of a tumour-mode result: the carriers' cDNA haplotype fraction on
#       the event's orientation units (phase set capped at `span`, oriented to the carriers' DNA major haplotype),
#       minus the comparison cells' fraction on the same oriented units, against a null of the same statistic on
#       fixed-size tiles of genome where the event's carriers and comparison cells are allele-balanced
#       (leave-one-chromosome-out).
# Why: SPLONGGET gives long-read cDNA of the same nuclei; allele-specific expression tracks the DNA haplotype fraction,
#      so the cDNA alleles are a second, molecule-independent check of the allelic clone events.
# Inputs: a tumour-mode call_scn() result, the DNA extraction directory (alleles_dna.h5ad) and the cDNA allele layer
#         (alleles_cdna.h5ad with cdna_votes.tsv.gz of `scphasedcn alleles-cdna` / `merge-cdna`).
# Outputs: a `cdna_support` list (events, null rates per size class, null tiles, notes).

#' cDNA allelic support of tumour-mode clone events
#'
#' Tests every clone-level allelic event of a tumour-mode [call_scn()] result in the cDNA alleles of the same nuclei
#' (the cDNA allele layer of `scphasedcn alleles-cdna` + `scphasedcn merge-cdna`, built on the SNP set of the DNA
#' extraction).
#'
#' **Events.** Every non-neutral clone segment with an allelic expectation (state `nA:nB` with `nA != nB`: losses,
#' CN-LOH, allele-specific gains) on the autosomes, at least `min_size` long. Segments with the same coordinates and
#' state in several clones form one event. Carriers: the confident, non-doublet, non-multiplet cells of the clone(s)
#' carrying the segment. Comparison: the result's reference pool; without one, the cells of the normal clone(s); without
#' those, the cells of the other clones. In every branch only cells of clones balanced over the event are taken (the
#' clone has a segment overlapping the event and all its overlapping segments have `nA == nB`), so a reference-pool cell
#' of a clone that carries an imbalance on the event is not a comparison cell.
#'
#' **Statistic.** Units are phase sets capped at `span` bp (the phase set and the `span` bin of the SNP; long-range
#' phase is never used). Each unit is oriented to the carriers' DNA major haplotype (their pseudobulk of
#' `alleles_dna.h5ad`; ties are not oriented); with `orient_exclude_carriers = TRUE` the carriers are split in two
#' fixed halves (by cell barcode) and the cDNA of each half is oriented by the DNA of the other, so no cell's own DNA
#' orients its cDNA (cDNA molecules are not the DNA fragments, so including it is allowed and is the default). The
#' statistic is the carriers' cDNA fraction of the major haplotype on the event's oriented units (`f_cdna_carriers`)
#' minus the comparison cells' fraction on the same oriented units (`f_cdna_comparison`), with one vote per UMI per unit
#' (the vote table). Without the vote table next to `cdna` the SNP-level UMI counts of the h5ad are used: a UMI covering
#' k phased SNPs of a unit then counts k times (a run note says so). Both fractions are returned: a strongly
#' monoallelic locus expressed in the comparison cells (e.g. an immunoglobulin locus in B cells) can shift the
#' comparison fraction of one segment.
#'
#' **Null.** The same statistic, same carriers, comparison and orientation rule, on non-overlapping tiles of fixed size
#' classes (`null_sizes`, default 5, 10, 20 and 50 Mb) laid on the event's null territory: the autosomal genome where
#' every clone of the event's carriers and every clone of its comparison cells is allele-balanced (all of that clone's
#' segments there have `nA == nB`, whatever the copy number: 1:1, 2:2, 3:3 ...; genome a clone's segments do not cover
#' is not territory; other clones of the result do not matter), off the event's chromosome (leave-one-chromosome-out).
#' Tiles start at the start of each stretch of territory. An event is tested against the largest class not longer than
#' the event that has at least `min_null` usable tiles (a carrier and a comparison UMI in the tile), else the next
#' smaller class. A null of tiles shorter than the event is wider than the event's own sampling spread, so this is
#' conservative; it avoids the trap of same-length tiles, too few for a long event for its empirical p to reach `alpha`.
#' Empirical p = (1 + tiles at or above the event) / (1 + tiles); `p_min` is the smallest attainable. Label permutation
#' is not used (it is anti-conservative here: carriers and comparison cells differ in expression state genome-wide).
#'
#' **Inputs refused.** The SNP tables of the two layers differ (the message says whether chromosomes are missing, in
#' another order, or the SNPs differ); no cell id of `alleles_dna.h5ad` is in the cDNA layer, or no usable cell of the
#' result is; the usable cells have no cDNA count at all (as after a wrong barcode map or tag at extraction).
#'
#' **Expected shift.** cDNA tracks the DNA haplotype fraction, so the shift expected from the DNA is the carriers' DNA
#' fraction of the major haplotype minus 0.5, cross-fitted: the carriers are split in the two fixed halves (by cell
#' barcode); over the event's units, each half's DNA counts of the haplotype that the *other* half's DNA calls major are
#' pooled over the two halves and divided by the pooled DNA counts (units where the other half is tied are left out):
#' `f_dna_crossfit` (`NA` when a half has no carrier or no count), `expected_shift = f_dna_crossfit - 0.5` (it can be
#' negative). `f_dna_carriers` is the same fraction on units oriented by the same DNA: inflated for small clones and thin
#' DNA (with one read per unit it is 1), so it is reported but not used.
#'
#' **Outcomes** (`outcome`, with `reason`): `"no power"` when the event has no comparison cells ("no comparison cells"),
#' no class has `min_null` usable tiles ("null too small"), the carriers have fewer than `min_umi` informative UMIs on
#' the event, or the comparison cells none there; else `"supported"` when `p <= alpha`; else `"no power"` when `expected_shift`
#' is not finite or smaller than the smallest shift the event's null detects with probability `power` (`min_shift`);
#' else `"not supported"`. `min_shift` is an upper bound of the power: real cDNA shifts are attenuated (more for gains
#' than for losses); the cross-fit orients with half the carriers, so `expected_shift` errs low, towards `"no power"`.
#' The reason "expected shift below the detectable shift" covers two cases that `f_dna_crossfit` and `n_carriers` tell
#' apart: a small clone or thin DNA (the DNA cannot orient the event), and many carriers whose cross-fitted DNA fraction
#' is itself near 0.5 (the DNA does not show the allelic state of the call; the cDNA then cannot test it, and the call
#' deserves a look).
#'
#' **Realised null rate.** Per size class, each usable tile of each event's null is scored against the tiles of the
#' other chromosomes; `null_rates` gives the share with p <= alpha (mean over the events tested with the class, and over
#' all events long enough for it). A tile with fewer than 1 / `alpha` - 1 tiles on the other chromosomes is not scored
#' (its p could not reach `alpha`); `n_tile_tests` counts the scored ones. `n_tiles` is the largest number of usable
#' tiles any single event has in the class (events have their own tile grids, which overlap, so their union is not a
#' count of independent tiles); a class with `n_tiles` below 100 is flagged `established = FALSE`.
#'
#' What it does not do: no expression dosage, no normal mode (per-cell support is not validated), clone level only.
#' CN-LOH events are flagged `provisional`. The realised null rate was near `alpha` on two samples with a cDNA allele
#' layer (a tumour with a largely 1:1 genome, and a near-triploid tumour line with its normal line as comparison). On a
#' genome with little balanced territory only the 5 Mb class reaches `min_null`: its null is wide, so allele-specific
#' gains pass by a small margin there and losses / CN-LOH by a large one.
#' @param result tumour-mode result of [call_scn()] (object, or its output directory / `result.rds`)
#' @param dir the DNA extraction directory of the run (`alleles_dna.h5ad`)
#' @param cdna path of `alleles_cdna.h5ad` (same SNP table as `alleles_dna.h5ad`; its vote table `cdna_votes.tsv.gz`
#'   is read from the same directory when present)
#' @param min_size smallest event length (bp)
#' @param alpha support level of the empirical p
#' @param min_umi fewest carrier UMIs on the event's oriented units for a test
#' @param min_null fewest usable null tiles off the event's chromosome for a size class
#' @param null_sizes tile size classes of the null (bp; default 5, 10, 20 and 50 Mb)
#' @param power power of `min_shift`
#' @param span unit cap (bp); must equal the bin size of the vote table
#' @param orient_exclude_carriers orient each carrier half's cDNA by the other half's DNA
#' @param verbose log progress
#' @return list of class `cdna_support`: `events` (one row per event: `event`, `chrom`, `start`, `end`, `size_mb`,
#'   `state`, `label`, `clones`, `confident`, `comparison`, `provisional`, `n_carriers`, `n_carriers_cdna`,
#'   `n_comparison`, `n_comparison_cdna`, `n_units`, `n_umi`, `n_umi_comparison`, `f_cdna_carriers`,
#'   `f_cdna_comparison`, `stat`, `f_dna_carriers`, `f_dna_crossfit`, `expected_shift`, `null_size`, `null_n`, `p_min`,
#'   `null_q95`, `min_shift`, `p`, `support`, `outcome`, `reason`, `null_false`; a result without events gives the same
#'   columns and types with no row), `null_rates` (per size class: `n_events_tested`, `rate_tested`, `n_events`,
#'   `rate_all`, `n_tiles`, `n_tile_tests`, `established`), `tiles` (the null tiles of every event), `notes`, `params`
#' @export
cdna_support = function(result, dir, cdna, min_size = 10e6, alpha = 0.05, min_umi = 50, min_null = 100,
                        null_sizes = c(5e6, 10e6, 20e6, 50e6), power = 0.8, span = 1e5, orient_exclude_carriers = FALSE,
                        verbose = TRUE) {
  ctx = cdna_context(result, dir, cdna, span = span, orient_exclude_carriers = orient_exclude_carriers, verbose = verbose)
  ev = cdna_events(ctx, min_size = min_size)
  cdna_test(ctx, ev, alpha = alpha, min_umi = min_umi, min_null = min_null, null_sizes = null_sizes, power = power,
            verbose = verbose)
}

#' @export
print.cdna_support = function(x, ...) {
  e = x$events
  cat(sprintf("cdna_support: %d events (%s)\n", nrow(e),
              paste(sprintf("%s %d", names(table(e$outcome)), as.integer(table(e$outcome))), collapse = ", ")))
  if (nrow(x$null_rates)) {
    cat("realised null rate per size class:\n")
    print(x$null_rates)
  }
  invisible(x)
}

# ---- inputs ------------------------------------------------------------------------------------------------------

cdna_say = function(verbose, ...) if (isTRUE(verbose)) message(format(Sys.time(), "[%H:%M:%S] "), "cdna_support: ", ...)

# the first id of a cell list, for messages
cdna_first = function(x) if (length(x)) as.character(x[1]) else "none"

# the SNP table (var) and cells (obs) of an allele h5ad
allele_h5_meta = function(file) {
  var = h5_read_df(file, "var")
  obs = h5_read_df(file, "obs")
  rhdf5::h5closeAll()
  list(var = var, cells = as.character(obs[[1]]))
}

# a uns/params value of an h5ad (NULL when absent)
h5_uns_param = function(file, key) {
  v = tryCatch(rhdf5::h5read(file, paste0("uns/params/", key)), error = function(e) NULL)
  rhdf5::h5closeAll()
  if (is.null(v)) NULL else as.vector(v)
}

# Per-unit haplotype counts of an allele h5ad (cells x SNPs CSR, X = DP, layers/AD), read in chunks of cells. `unit`:
# unit index (1..n_units) per SNP, NA for SNPs that are not used; `hoa`: hap_of_alt per SNP (1 alt on A, 2 alt on B).
# `row_group`: per file row an integer group (NA = row not used). by = "group": dense groups x units matrices A, B;
# by = "cell": sparse (used rows) x units matrices A, B with the rows in file order and `rows` (file row indices).
h5_allele_units = function(file, unit, hoa, n_units, row_group, n_groups = NULL, by = c("group", "cell"), chunk = 500L) {
  by = match.arg(by)
  ip = as.numeric(rhdf5::h5read(file, "X/indptr", bit64conversion = "double"))
  ipa = as.numeric(rhdf5::h5read(file, "layers/AD/indptr", bit64conversion = "double"))
  n_rows = length(ip) - 1L
  n_snp = length(unit)
  ok = !is.na(unit) & hoa %in% c(1L, 2L)
  UA = sparseMatrix(i = which(ok & hoa == 1L), j = unit[ok & hoa == 1L], x = 1, dims = c(n_snp, n_units))
  UB = sparseMatrix(i = which(ok & hoa == 2L), j = unit[ok & hoa == 2L], x = 1, dims = c(n_snp, n_units))
  if (by == "group") { A = matrix(0, n_groups, n_units); B = A } else { LA = list(); LB = list() }
  rows_used = which(!is.na(row_group))
  read_part = function(name, ptr, r0, r1) {
    s = ptr[r0]; n = ptr[r1 + 1L] - s
    if (n <= 0) return(list(x = numeric(), j = integer(), i = integer()))
    x = as.numeric(rhdf5::h5read(file, paste0(name, "/data"), start = s + 1, count = n, bit64conversion = "double"))
    j = as.integer(rhdf5::h5read(file, paste0(name, "/indices"), start = s + 1, count = n, bit64conversion = "double")) + 1L
    i = rep.int(seq_len(r1 - r0 + 1L), diff(ptr[r0:(r1 + 1L)]))
    list(x = x, j = j, i = i)
  }
  starts = seq(1L, n_rows, by = chunk)
  for (r0 in starts) {
    r1 = min(n_rows, r0 + chunk - 1L)
    if (!any(!is.na(row_group[r0:r1]))) next
    nr = r1 - r0 + 1L
    d = read_part("X", ip, r0, r1)
    a = read_part("layers/AD", ipa, r0, r1)
    DP = sparseMatrix(i = d$i, j = d$j, x = d$x, dims = c(nr, n_snp))
    AD = sparseMatrix(i = a$i, j = a$j, x = a$x, dims = c(nr, n_snp))
    REF = DP - AD
    hA = AD %*% UA + REF %*% UB          # rows x units
    hB = AD %*% UB + REF %*% UA
    g = row_group[r0:r1]
    if (by == "group") {
      keep = which(!is.na(g))
      G = sparseMatrix(i = g[keep], j = keep, x = 1, dims = c(n_groups, nr))
      A = A + as.matrix(G %*% hA); B = B + as.matrix(G %*% hB)
    } else {
      keep = which(!is.na(g))
      LA[[length(LA) + 1L]] = as(hA[keep, , drop = FALSE], "CsparseMatrix")
      LB[[length(LB) + 1L]] = as(hB[keep, , drop = FALSE], "CsparseMatrix")
    }
    rm(d, a, DP, AD, REF, hA, hB)
  }
  rhdf5::h5closeAll()
  if (by == "group") return(list(A = A, B = B))
  empty = sparseMatrix(i = integer(), j = integer(), x = numeric(), dims = c(0L, n_units))
  list(A = if (length(LA)) do.call(rbind, LA) else empty, B = if (length(LB)) do.call(rbind, LB) else empty, rows = rows_used)
}

# deterministic half (1 / 2) of a cell barcode, independent of the cell order
cell_half = function(cells) {
  vapply(as.character(cells), function(s) { v = utf8ToInt(s); as.integer(sum(v * seq_along(v)) %% 2L) + 1L }, 1L,
         USE.NAMES = FALSE)
}

# The SNP tables of the DNA and cDNA allele layers, checked to be the same (cheap: no matrices are read). Used by
# cdna_context() and by call_scn.R --cdna before the caller runs.
cdna_check_inputs = function(dir, cdna) {
  dna_file = file.path(dir, "alleles_dna.h5ad")
  if (!file.exists(dna_file)) stop("cdna_support: no alleles_dna.h5ad in ", dir, call. = FALSE)
  if (length(cdna) != 1L || !file.exists(cdna)) stop("cdna_support: no cDNA allele layer at ", cdna, call. = FALSE)
  dm = allele_h5_meta(dna_file)
  cm = allele_h5_meta(cdna)
  key = c("chrom", "pos", "ref", "alt", "hap_of_alt", "ps")
  miss = setdiff(key, intersect(names(dm$var), names(cm$var)))
  if (length(miss)) stop("cdna_support: the allele tables lack column(s) ", paste(miss, collapse = ", "), call. = FALSE)
  same = nrow(dm$var) == nrow(cm$var) && all(vapply(key, function(k) identical(as.character(dm$var[[k]]), as.character(cm$var[[k]])), TRUE))
  if (!same) {
    # the common causes first: merge-cdna covered other chromosomes (an unfinished one) or merged them in another order
    dch = unique(as.character(dm$var$chrom)); cch = unique(as.character(cm$var$chrom))
    lst = function(x, n = 12L) paste(c(utils::head(x, n), if (length(x) > n) sprintf("... (%d in all)", length(x))), collapse = ", ")
    why = if (length(setdiff(dch, cch)) || length(setdiff(cch, dch))) {
      paste(c(if (length(setdiff(dch, cch))) sprintf("chromosome(s) of the DNA layer missing from the cDNA layer: %s", lst(setdiff(dch, cch))),
              if (length(setdiff(cch, dch))) sprintf("chromosome(s) of the cDNA layer not in the DNA layer: %s", lst(setdiff(cch, dch)))),
            collapse = "; ")
    } else if (!identical(dch, cch)) {
      k = which(dch != cch)[1]   # listed from the first position that differs
      sprintf("the same chromosomes in another order (%sDNA: %s; cDNA: %s)", if (k > 1) sprintf("from position %d, ", k) else "",
              lst(dch[k:length(dch)]), lst(cch[k:length(cch)]))
    } else {
      paste("the same chromosomes in the same order but different SNPs: build the cDNA layer with the same `--snps`,",
            "`--phased` and `--vcf-sample` as the DNA extraction (`scphasedcn alleles-cdna`)")
    }
    stop(sprintf("cdna_support: the SNP tables of %s (%d SNPs) and %s (%d SNPs) differ (chrom, pos, ref, alt, hap_of_alt, ps): %s",
                 dna_file, nrow(dm$var), cdna, nrow(cm$var), why), call. = FALSE)
  }
  # the same nuclei: at least one cell id in common (the cDNA layer may hold fewer cells)
  if (!any(dm$cells %in% cm$cells))
    stop(sprintf(paste("cdna_support: no cell of %s (%d cells, e.g. %s) is among the cells of the cDNA allele layer %s",
                       "(%d cells, e.g. %s): the cell ids of the two files differ (e.g. the suffixes of a combined extraction)"),
                 dna_file, length(dm$cells), cdna_first(dm$cells), cdna, length(cm$cells), cdna_first(cm$cells)), call. = FALSE)
  list(dna_file = dna_file, dna = dm, cdna = cm, key = key)
}

# Everything the tests need, read once: cells and groups of the result, units, DNA pseudobulks per group, cDNA per cell.
cdna_context = function(result, dir, cdna, span = 1e5, orient_exclude_carriers = FALSE, verbose = TRUE) {
  if (is.character(result)) result = read_scphasedcn(result)
  if (!inherits(result, "scphasedcn")) stop("cdna_support: `result` must be a call_scn() result (object or output directory)", call. = FALSE)
  if (!identical(result$mode, "tumour"))
    stop(sprintf(paste("cdna_support: `result` is a %s-mode result; cDNA support is computed for the clone-level events of",
                       "tumour mode only (per-cell support in normal mode is not validated)"), result$mode %||% "unknown"),
         call. = FALSE)
  if (is.null(result$segments) || is.null(result$assignments))
    stop("cdna_support: the result has no clone segments or assignments", call. = FALSE)
  if (!is.numeric(span) || length(span) != 1L || !is.finite(span) || span <= 0)
    stop("cdna_support: `span` must be one positive number (bp)", call. = FALSE)
  notes = character()
  cdna_say(verbose, "reading the SNP tables")
  chk = cdna_check_inputs(dir, cdna)
  dna_file = chk$dna_file; dm = chk$dna; cm = chk$cdna; key = chk$key
  rm(chk)
  snp = dm$var[, ..key]
  cdna_file_cells = cm$cells
  rm(cm)
  # hap_of_alt: 1 / 2 (extractor; 0 unphased), or A / B (the package's simulator)
  hoa = as.character(snp$hap_of_alt)
  snp[, `:=`(pos = as.numeric(pos), ps = as.numeric(ps),
             hap_of_alt = fifelse(hoa %in% c("1", "A"), 1L, fifelse(hoa %in% c("2", "B"), 2L, 0L)))]
  auto = grepl("^(chr)?[0-9]+$", snp$chrom)
  use_snp = auto & snp$hap_of_alt %in% c(1L, 2L) & (snp$ps >= 0) %in% TRUE
  snp[, bin := floor((pos - 1) / span)]
  u = unique(snp[use_snp, .(chrom, ps, bin)])
  u[, rank := chrom_rank(chrom)]
  setorderv(u, c("rank", "bin", "ps"))
  u[, unit := seq_len(.N)][, start := bin * span]
  snp_unit = u$unit[match(paste(snp$chrom, snp$ps, snp$bin), paste(u$chrom, u$ps, u$bin))]
  snp_unit[!use_snp] = NA_integer_
  # cells: the result's assignments
  asg = as.data.table(result$assignments)
  asg[, cell := as.character(cell)]
  cl = as.data.table(result$clones %||% data.table(clone = character()))
  dbl_clones = if ("doublet" %in% names(cl)) cl[doublet %in% TRUE, as.character(clone)] else character()
  flag = function(col) if (col %in% names(asg)) asg[[col]] %in% TRUE else rep(FALSE, nrow(asg))
  asg[, usable := (if ("confident" %in% names(asg)) confident %in% TRUE else TRUE) & !flag("doublet_like") &
        !flag("multiplet") & !is.na(clone) & !(clone %in% dbl_clones) & (if ("assigned" %in% names(asg)) assigned %in% TRUE else TRUE)]
  asg[, ref := flag("ref_pool")]
  cells = asg[usable == TRUE]
  if (!nrow(cells)) stop("cdna_support: the result has no confident, non-doublet assigned cells", call. = FALSE)
  # the two fixed halves of the cells (by barcode): the cross-fitted expected shift, and the orientation with
  # orient_exclude_carriers = TRUE
  cells[, half := cell_half(cell)]
  cells[, gkey := paste(clone, ref, half, sep = "|")]
  gk = c_sort(cells$gkey)
  cells[, group := match(gkey, gk)]
  groups = unique(cells[, .(group, clone, ref, half)])[order(group)]
  # DNA pseudobulks per group
  cdna_say(verbose, sprintf("DNA haplotype counts per group (%d groups, %d units) from %s", length(gk), nrow(u), dna_file))
  rg = cells$group[match(dm$cells, cells$cell)]
  if (!any(!is.na(rg))) stop("cdna_support: no cell of the result is in ", dna_file, call. = FALSE)
  if (!any(cells$cell %in% cdna_file_cells))
    stop(sprintf(paste("cdna_support: no usable cell of the result (%d confident, non-doublet assigned cells, e.g. %s) is",
                       "among the cells of the cDNA allele layer %s (%d cells, e.g. %s): the cell ids differ (e.g. the",
                       "suffixes of a combined extraction)"),
                 nrow(cells), cdna_first(cells$cell), cdna, length(cdna_file_cells), cdna_first(cdna_file_cells)), call. = FALSE)
  dna = h5_allele_units(dna_file, snp_unit, snp$hap_of_alt, nrow(u), rg, n_groups = length(gk), by = "group")
  # cDNA per cell
  votes_file = file.path(dirname(cdna), "cdna_votes.tsv.gz")
  ccells = cells$cell
  if (file.exists(votes_file)) {
    bs = h5_uns_param(cdna, "binsize")
    if (!is.null(bs) && !isTRUE(all.equal(as.numeric(bs), span)))
      stop(sprintf(paste("cdna_support: the vote table %s has %s bp bins but `span` is %s: one vote per UMI per unit needs",
                         "them equal (re-extract with --binsize %s, or set span)"), votes_file, format(bs), format(span), format(span)), call. = FALSE)
    cdna_say(verbose, "cDNA votes from ", votes_file)
    unreadable = function(why) stop(sprintf(paste("cdna_support: the vote table %s cannot be read (%s); if it is truncated,",
                                                  "write it again with `scphasedcn merge-cdna`"), votes_file, why), call. = FALSE)
    # decompressed here and not by fread(cmd = ): what fread does when the command fails differs between data.table versions
    # (some read a truncated file up to the break and only warn), and a part of the votes must not pass for all of them
    tf = tempfile("cdna_votes_", fileext = ".tsv")
    st = system2("gzip", c("-dc", shQuote(votes_file)), stdout = tf, stderr = FALSE)
    v = if (identical(st, 0L)) tryCatch(fread(tf, colClasses = list(character = c("cell", "chrom"))), error = function(e) NULL)
    unlink(tf)
    if (is.null(v) || !ncol(v)) unreadable(if (identical(st, 0L)) "no table in it" else sprintf("gzip -dc: exit status %s", st))
    need = c("cell", "chrom", "ps", "bin_start", "nA", "nB")
    if (!all(need %in% names(v))) stop("cdna_support: ", votes_file, " lacks column(s) ", paste(setdiff(need, names(v)), collapse = ", "), call. = FALSE)
    v[, bin := floor(as.numeric(bin_start) / span)]
    v[, unit := u$unit[match(paste(chrom, as.numeric(ps), bin), paste(u$chrom, u$ps, u$bin))]]
    v[, ci := match(cell, ccells)]
    n_v = nrow(v)
    n_off = v[is.na(unit) & grepl("^(chr)?[0-9]+$", chrom), .N]
    n_nonauto = v[!grepl("^(chr)?[0-9]+$", chrom), .N]
    n_nocell = v[!is.na(unit) & is.na(ci), .N]
    v = v[!is.na(unit) & !is.na(ci)]
    notes = c(notes, sprintf(paste("cDNA vote rows: %d; used %d; not autosomal %d; autosomal without a unit of the SNP table %d;",
                                   "cells not usable in the result %d"), n_v, nrow(v), n_nonauto, n_off, n_nocell))
    if (n_off > 0) warning(sprintf(paste("cdna_support: %d autosomal vote rows of %s match no unit (phase set x bin) of the SNP",
                                          "table: the vote table and the h5ad do not belong together, or `span` differs"),
                                    n_off, votes_file), call. = FALSE)
    CA = sparseMatrix(i = v$ci, j = v$unit, x = as.numeric(v$nA), dims = c(length(ccells), nrow(u)))
    CB = sparseMatrix(i = v$ci, j = v$unit, x = as.numeric(v$nB), dims = c(length(ccells), nrow(u)))
    cdna_how = "votes"
    notes = c(notes, sprintf("cDNA: one vote per UMI per unit (%s)", basename(votes_file)))
    rm(v)
  } else {
    cdna_say(verbose, "no ", basename(votes_file), " next to ", cdna, ": SNP-level UMI counts of the h5ad")
    rgc = match(cdna_file_cells, ccells)
    x = h5_allele_units(cdna, snp_unit, snp$hap_of_alt, nrow(u), rgc, by = "cell")
    ord = rgc[x$rows]
    CA = sparseMatrix(i = integer(), j = integer(), x = numeric(), dims = c(length(ccells), nrow(u)))
    CB = CA
    if (length(ord)) {
      P = sparseMatrix(i = ord, j = seq_along(ord), x = 1, dims = c(length(ccells), length(ord)))
      CA = P %*% x$A; CB = P %*% x$B
    }
    cdna_how = "snp"
    notes = c(notes, sprintf(paste("cDNA: no vote table (%s) next to the h5ad: SNP-level UMI counts were used, so a UMI",
                                   "covering k phased SNPs of a unit counts k times"), basename(votes_file)))
    rm(x)
  }
  rm(dm)
  CA = as(CA, "CsparseMatrix"); CB = as(CB, "CsparseMatrix")
  # the cells are in the layer but carry no cDNA at all: no read's barcode matched them at extraction
  if (sum(CA) + sum(CB) == 0)
    stop(sprintf(paste("cdna_support: the cDNA allele layer %s holds no cDNA count of the %d usable cells of the result (%s):",
                       "no read's barcode matched these cells at extraction; the likely cause is the barcode map",
                       "(--barcode-map) or the barcode / UMI tag given to `scphasedcn alleles-cdna`"),
                 cdna, length(ccells), if (cdna_how == "votes") basename(votes_file) else "SNP-level UMI counts of the h5ad"),
         call. = FALSE)
  segs = as.data.table(result$segments)
  segs[, `:=`(start = as.numeric(start), end = as.numeric(end), chrom = as.character(chrom), clone = as.character(clone))]
  ab = tstrsplit(as.character(segs$state), ":", fixed = TRUE)
  segs[, `:=`(sA = suppressWarnings(as.integer(ab[[1]])), sB = suppressWarnings(as.integer(ab[[2]])))]
  normal_clones = if ("normal" %in% names(cl)) cl[normal %in% TRUE, as.character(clone)] else character()
  list(units = u, dna = dna, CA = CA, CB = CB, cells = cells, groups = groups, segs = segs, span = span,
       orient_exclude_carriers = isTRUE(orient_exclude_carriers), dbl_clones = dbl_clones, normal_clones = normal_clones,
       cdna_how = cdna_how, notes = notes, files = list(dna = dna_file, cdna = cdna))
}

# the default events: allelic, non-neutral autosomal clone segments >= min_size; equal segments of several clones merged
cdna_events = function(ctx, min_size = 10e6) {
  s = ctx$segs[!is.na(sA) & !is.na(sB) & sA != sB & label != "neutral" & grepl("^(chr)?[0-9]+$", chrom) &
                 (end - start) >= min_size & !(clone %in% ctx$dbl_clones)]
  if (!nrow(s)) return(data.table(event = character(), chrom = character(), start = numeric(), end = numeric(),
                                  state = character(), label = character(), clones = list(), confident = logical()))
  conf = if ("confident" %in% names(s)) s$confident %in% TRUE else rep(TRUE, nrow(s))
  s[, conf_ := conf]
  ev = s[, .(clones = list(c_sort(clone)), confident = all(conf_)), by = .(chrom, start, end, state, label)]
  ev[, rank := chrom_rank(chrom)]
  setorderv(ev, c("rank", "start", "end", "state"))
  ev[, rank := NULL]
  ev[, event := sprintf("%s:%.0f-%.0f %s %s", chrom, start, end, state, vapply(clones, paste, "", collapse = "+"))]
  setcolorder(ev, "event")
  ev[]
}

# the null territory of a set of clones: autosomal genome where every clone of the set is allele-balanced (all of its
# segments there have sA == sB, non-NA; genome a clone's segments do not cover is not territory). Doublet clones are
# ignored; a clone of the set without segments leaves no territory.
cdna_territory = function(ctx, clones) {
  none = data.table(chrom = character(), start = numeric(), end = numeric())
  clones = c_sort(setdiff(unique(as.character(clones)), ctx$dbl_clones))
  if (!length(clones)) return(none)
  s = ctx$segs[grepl("^(chr)?[0-9]+$", chrom) & clone %in% clones]
  out = list()
  for (ch in unique(s$chrom)) {
    cur = NULL
    for (k in clones) {
      t = s[clone == k & chrom == ch & !is.na(sA) & !is.na(sB) & sA == sB][order(start)]
      iv = if (nrow(t)) as.matrix(t[, .(start, end)]) else matrix(numeric(), 0, 2)
      if (is.null(cur)) { cur = iv; next }
      res = list()
      for (a in seq_len(nrow(cur))) for (b in seq_len(nrow(iv))) {
        lo = max(cur[a, 1], iv[b, 1]); hi = min(cur[a, 2], iv[b, 2])
        if (hi > lo) res[[length(res) + 1L]] = c(lo, hi)
      }
      cur = if (length(res)) do.call(rbind, res) else matrix(numeric(), 0, 2)
      if (!nrow(cur)) break
    }
    if (!is.null(cur) && nrow(cur)) out[[ch]] = data.table(chrom = ch, start = cur[, 1], end = cur[, 2])
  }
  t = rbindlist(out)
  if (!nrow(t)) return(none)
  t = t[order(chrom_rank(chrom), start)]
  # adjacent balanced pieces of one chromosome join (e.g. 1:1 next to 2:2)
  t[, grp := cumsum(c(TRUE, chrom[-1] != chrom[-.N] | start[-1] > end[-.N]))]
  t[, .(chrom = chrom[1], start = min(start), end = max(end)), by = grp][, grp := NULL][]
}

# non-overlapping tiles of length L on the territory
cdna_tiles = function(terr, L) {
  none = data.table(chrom = character(), start = numeric(), end = numeric())
  if (!nrow(terr)) return(none)
  out = rbindlist(lapply(seq_len(nrow(terr)), function(i) {
    n = floor((terr$end[i] - terr$start[i]) / L)
    if (n < 1) return(NULL)
    s = terr$start[i] + (seq_len(n) - 1) * L
    data.table(chrom = terr$chrom[i], start = s, end = s + L)
  }))
  if (!nrow(out)) none else out   # no stretch as long as L: the typed empty table, not a table without columns
}

# unit index range [a, b) of windows (chrom, start, end) in the genome-ordered units
# (units are sorted by chromosome then start; a window on a chromosome without units is empty)
cdna_unit_range = function(u, chrom, start, end) {
  ch = unique(u$chrom)
  key_u = match(u$chrom, ch) * 1e10 + u$start
  r = match(chrom, ch)
  a = findInterval(r * 1e10 + start - 0.5, key_u) + 1L
  b = findInterval(r * 1e10 + end - 0.5, key_u) + 1L
  a[is.na(r)] = 1L; b[is.na(r)] = 1L
  list(a = a, b = b)
}

# per orientation group j: prefix sums over units of (carriers major, carriers total, comparison major, comparison total)
cdna_prefix = function(ctx, car_cells, cmp_cells) {
  cells = ctx$cells
  u = ctx$units
  car = cells[cell %in% car_cells]
  # DNA of the carriers: all halves (for the DNA fraction) and per half (orientation of the other half)
  gsum = function(gr) { if (!length(gr)) return(list(A = numeric(nrow(u)), B = numeric(nrow(u))))
    list(A = colSums(ctx$dna$A[gr, , drop = FALSE]), B = colSums(ctx$dna$B[gr, , drop = FALSE])) }
  g_all = unique(car$group)
  dall = gsum(g_all)
  halves = sort(unique(car$half))
  ci_n = match(cmp_cells, cells$cell)
  nA = colSums(ctx$CA[ci_n, , drop = FALSE]); nB = colSums(ctx$CB[ci_n, , drop = FALSE])
  # orientation parts: all carriers oriented by all carriers' DNA (default), or each half by the other half's DNA
  pdef = if (ctx$orient_exclude_carriers && length(halves) > 1) {
    lapply(halves, function(h) { d = gsum(unique(car[half != h, group])); list(cells = car[half == h, cell], o = sign(d$A - d$B)) })
  } else list(list(cells = car$cell, o = sign(dall$A - dall$B)))
  parts = lapply(pdef, function(pd) {
    o = pd$o
    ci = match(pd$cells, cells$cell)
    cA = colSums(ctx$CA[ci, , drop = FALSE]); cB = colSums(ctx$CB[ci, , drop = FALSE])
    ori = o != 0
    list(mC = ifelse(o > 0, cA, cB) * ori, tC = (cA + cB) * ori, mN = ifelse(o > 0, nA, nB) * ori, tN = (nA + nB) * ori,
         o = o)
  })
  pre = function(x) c(0, cumsum(x))
  od = sign(dall$A - dall$B)
  # cross-fitted DNA fraction: each half's DNA counts of the haplotype the other half's DNA calls major (ties of the
  # other half left out), pooled over the two halves; NULL when a half has no carrier
  cf = NULL
  if (identical(as.integer(halves), 1:2)) {
    d1 = gsum(unique(car[half == 1L, group])); d2 = gsum(unique(car[half == 2L, group]))
    o1 = sign(d1$A - d1$B); o2 = sign(d2$A - d2$B)
    cf = list(maj = pre((o2 > 0) * d1$A + (o2 < 0) * d1$B + (o1 > 0) * d2$A + (o1 < 0) * d2$B),
              tot = pre((o2 != 0) * (d1$A + d1$B) + (o1 != 0) * (d2$A + d2$B)))
  }
  list(P = lapply(parts, function(p) lapply(p[c("mC", "tC", "mN", "tN")], pre)),
       dmaj = pre(pmax(dall$A, dall$B) * (od != 0)), dtot = pre((dall$A + dall$B) * (od != 0)), cf = cf, parts = parts)
}

# the statistic on windows [a, b) (unit index ranges): fC - fN combined over orientation groups
cdna_stat = function(pp, a, b) {
  w = function(p) p[b] - p[a]
  S = lapply(pp$P, function(p) lapply(p, w))
  mC = Reduce(`+`, lapply(S, `[[`, "mC")); tC = Reduce(`+`, lapply(S, `[[`, "tC"))
  tN = Reduce(`+`, lapply(S, `[[`, "tN"))
  fN_num = Reduce(`+`, lapply(S, function(s) ifelse(s$tN > 0, s$tC * s$mN / pmax(s$tN, 1), 0)))
  fN_den = Reduce(`+`, lapply(S, function(s) ifelse(s$tN > 0, s$tC, 0)))
  fC = ifelse(tC > 0, mC / tC, NA_real_)
  fN = ifelse(fN_den > 0, fN_num / fN_den, NA_real_)
  list(stat = fC - fN, fC = fC, fN = fN, tC = tC, tN = tN)
}

cdna_empirical_p = function(x, null) (1 + sum(null >= x)) / (1 + length(null))

# realised false support of a null: each tile against the tiles of the other chromosomes. A tile with too few tiles on
# the other chromosomes for its empirical p to reach alpha (fewer than 1 / alpha - 1) is not a test: NA, not "not
# false" (on a genome whose balanced territory sits on few chromosomes it would pull the rate down mechanically)
cdna_loco = function(v, chrom, alpha) {
  n_min = ceiling(1 / alpha) - 1
  vapply(seq_along(v), function(i) {
    o = v[chrom != chrom[i]]
    if (length(o) < n_min) return(NA)
    cdna_empirical_p(v[i], o) <= alpha
  }, NA)
}

# the comparison cells of an event: the reference pool, else the normal clone(s), else the other clones; in every
# branch only cells of clones balanced over the event (a segment overlapping the event, all overlapping ones sA == sB).
# `clones`: the clones of the comparison cells (they define the null territory with the carriers)
cdna_comparison = function(ctx, ev_chrom, ev_start, ev_end, carriers) {
  cells = ctx$cells
  s = ctx$segs[chrom == ev_chrom & end > ev_start & start < ev_end & !(clone %in% c(carriers, ctx$dbl_clones))]
  bal = s[, .(ok = all(!is.na(sA) & !is.na(sB) & sA == sB)), by = clone][ok == TRUE, clone]
  bal = c_sort(bal)
  res = function(x, how) list(cells = x, how = how, clones = c_sort(unique(cells[cell %in% x, clone])))
  pool = cells[ref == TRUE & clone %in% bal, cell]
  if (length(pool)) return(res(pool, "reference pool"))
  nc = intersect(setdiff(ctx$normal_clones, carriers), bal)
  if (length(nc) && nrow(cells[clone %in% nc])) return(res(cells[clone %in% nc, cell], paste("normal clone", paste(nc, collapse = "+"))))
  # only clones with usable cells are named; none of them: "none" (the event is then "no comparison cells")
  bal = bal[bal %in% cells$clone]
  res(cells[clone %in% bal, cell], if (length(bal)) paste("balanced clones", paste(bal, collapse = "+")) else "none")
}

# the events table of cdna_test(): n rows of typed NA (the row of each event is filled in; n = 0 is the table of a
# result without events, with the same columns and types)
cdna_event_template = function(n = 0L) {
  chr = rep(NA_character_, n); num = rep(NA_real_, n); int = rep(NA_integer_, n); lgl = rep(NA, n)
  data.table(event = chr, chrom = chr, start = num, end = num, size_mb = num, state = chr, label = chr, clones = chr,
             confident = lgl, comparison = chr, provisional = lgl, n_carriers = int, n_carriers_cdna = int,
             n_comparison = int, n_comparison_cdna = int, n_units = int, n_umi = num, n_umi_comparison = num,
             f_cdna_carriers = num, f_cdna_comparison = num, stat = num, f_dna_carriers = num, f_dna_crossfit = num,
             expected_shift = num, null_size = num, null_n = int, p_min = num, null_q95 = num, min_shift = num, p = num,
             support = lgl, outcome = chr, reason = chr, null_false = num)
}

cdna_test = function(ctx, ev, alpha = 0.05, min_umi = 50, min_null = 100, null_sizes = c(5e6, 10e6, 20e6, 50e6), power = 0.8,
                     verbose = TRUE) {
  null_sizes = sort(unique(as.numeric(null_sizes)))
  if (!length(null_sizes) || any(!is.finite(null_sizes) | null_sizes <= 0)) stop("cdna_support: `null_sizes` must be positive numbers (bp)", call. = FALSE)
  if (!(alpha > 0 && alpha < 1)) stop("cdna_support: `alpha` must be in (0, 1)", call. = FALSE)
  if (!(power > 0 && power < 1)) stop("cdna_support: `power` must be in (0, 1)", call. = FALSE)
  u = ctx$units
  rows = list(); tl_rows = list()
  cdna_say(verbose, sprintf("%d events; tile classes %s", nrow(ev), paste(sprintf("%g Mb", null_sizes / 1e6), collapse = ", ")))
  # the null territory and its tiles per distinct clone set (carriers + comparison clones), computed once per set;
  # tiles[[i]] belongs to null_sizes[i]
  terr_cache = list()
  for (k in seq_len(nrow(ev))) {
    e = ev[k]
    carriers = e$clones[[1]]
    car_cells = ctx$cells[clone %in% carriers, cell]
    cmp = cdna_comparison(ctx, e$chrom, e$start, e$end, carriers)
    no_cmp = !length(cmp$cells)
    tiles = NULL
    if (!no_cmp) {
      set = c_sort(c(carriers, cmp$clones))
      key = paste(set, collapse = "\t")
      if (is.null(terr_cache[[key]])) {
        terr = cdna_territory(ctx, set)
        tt_all = lapply(null_sizes, function(L) cdna_tiles(terr, L))
        cdna_say(verbose, sprintf("null territory of clones %s (carriers and comparison balanced): %.0f Mb; tiles %s",
                                  paste(set, collapse = "+"), if (nrow(terr)) sum(terr$end - terr$start) / 1e6 else 0,
                                  paste(sprintf("%g Mb: %d", null_sizes / 1e6, vapply(tt_all, nrow, 1L)), collapse = ", ")))
        terr_cache[[key]] = tt_all
      }
      tiles = terr_cache[[key]]
    }
    pp = cdna_prefix(ctx, car_cells, cmp$cells)
    r = cdna_unit_range(u, e$chrom, e$start, e$end)
    st = cdna_stat(pp, r$a, r$b)
    ev_units = if (r$b > r$a) seq.int(r$a, r$b - 1L) else integer()
    ori_units = ev_units[Reduce(`|`, lapply(pp$parts, function(p) p$o[ev_units] != 0))]
    n_car_cdna = if (length(ori_units) && length(car_cells))
      sum(rowSums(ctx$CA[match(car_cells, ctx$cells$cell), ori_units, drop = FALSE] + ctx$CB[match(car_cells, ctx$cells$cell), ori_units, drop = FALSE]) > 0) else 0L
    n_cmp_cdna = if (length(ori_units) && length(cmp$cells))
      sum(rowSums(ctx$CA[match(cmp$cells, ctx$cells$cell), ori_units, drop = FALSE] + ctx$CB[match(cmp$cells, ctx$cells$cell), ori_units, drop = FALSE]) > 0) else 0L
    dmaj = pp$dmaj[r$b] - pp$dmaj[r$a]; dtot = pp$dtot[r$b] - pp$dtot[r$a]
    f_dna = if (dtot > 0) dmaj / dtot else NA_real_
    # cross-fitted DNA fraction (NA when a half has no carrier or no count)
    f_cf = NA_real_
    if (!is.null(pp$cf)) {
      cmaj = pp$cf$maj[r$b] - pp$cf$maj[r$a]; ctot = pp$cf$tot[r$b] - pp$cf$tot[r$a]
      if (ctot > 0) f_cf = cmaj / ctot
    }
    size = e$end - e$start
    # null: the largest size class <= the event with >= min_null usable tiles off the event's chromosome
    used = NULL
    for (L in rev(null_sizes[null_sizes <= size])) {
      if (no_cmp) break
      tt = tiles[[match(L, null_sizes)]][chrom != e$chrom]
      if (!nrow(tt)) next
      rt = cdna_unit_range(u, tt$chrom, tt$start, tt$end)
      sv = cdna_stat(pp, rt$a, rt$b)
      ok = is.finite(sv$stat)
      if (sum(ok) >= min_null) { used = list(L = L, tiles = tt[ok], v = sv$stat[ok]); break }
    }
    out = cdna_event_template(1L)
    out[, `:=`(event = e$event, chrom = e$chrom, start = as.numeric(e$start), end = as.numeric(e$end), size_mb = size / 1e6,
               state = as.character(e$state), label = as.character(e$label), clones = paste(carriers, collapse = "+"),
               confident = e$confident, comparison = cmp$how, provisional = identical(e$label, "cnloh"),
               n_carriers = length(car_cells), n_carriers_cdna = as.integer(n_car_cdna),
               n_comparison = length(cmp$cells), n_comparison_cdna = as.integer(n_cmp_cdna),
               n_units = length(ori_units), n_umi = as.numeric(st$tC[1]), n_umi_comparison = as.numeric(st$tN[1]),
               f_cdna_carriers = st$fC[1], f_cdna_comparison = st$fN[1], stat = st$stat[1], f_dna_carriers = f_dna,
               f_dna_crossfit = f_cf, expected_shift = f_cf - 0.5, null_n = 0L)]
    if (!is.null(used)) {
      v = used$v; n = length(v)
      kk = floor(alpha * (n + 1)) - 1          # at most kk null values may be >= a supported statistic
      crit = if (kk >= 0) sort(v, decreasing = TRUE)[kk + 1L] else Inf
      lf = cdna_loco(v, used$tiles$chrom, alpha)
      out[, `:=`(null_size = used$L, null_n = n, p_min = 1 / (n + 1), null_q95 = unname(stats::quantile(v, 0.95)),
                 min_shift = crit - unname(stats::quantile(v, 1 - power)), null_false = mean(lf, na.rm = TRUE))]
      if (is.finite(st$stat[1])) out[, p := cdna_empirical_p(st$stat[1], v)]
      tl_rows[[length(tl_rows) + 1L]] = data.table(event = e$event, null_size = used$L, used$tiles, stat = v, false = lf)
    }
    # every size class long enough for the event: tiles for the realised rates (also those not used)
    for (L in null_sizes[null_sizes <= size]) {
      if (no_cmp) break
      if (!is.null(used) && L == used$L) next
      tt = tiles[[match(L, null_sizes)]][chrom != e$chrom]
      if (!nrow(tt)) next
      rt = cdna_unit_range(u, tt$chrom, tt$start, tt$end)
      sv = cdna_stat(pp, rt$a, rt$b)
      ok = is.finite(sv$stat)
      if (!any(ok)) next
      tl_rows[[length(tl_rows) + 1L]] = data.table(event = e$event, null_size = L, tt[ok], stat = sv$stat[ok],
                                                   false = cdna_loco(sv$stat[ok], tt$chrom[ok], alpha))
    }
    # outcome (without comparison cells no tile is usable: that is the reason, not the null)
    if (no_cmp) out[, `:=`(outcome = "no power", reason = "no comparison cells")]
    else if (is.null(used)) out[, `:=`(outcome = "no power", reason = "null too small")]
    else if (!is.finite(st$tC[1]) || st$tC[1] < min_umi) out[, `:=`(outcome = "no power", reason = "too few carrier UMIs")]
    else if (!is.finite(st$stat[1])) out[, `:=`(outcome = "no power", reason = "no comparison UMIs")]
    else if (out$p <= alpha) out[, `:=`(outcome = "supported", reason = "p <= alpha", support = TRUE)]
    else if (!is.finite(out$min_shift) || !is.finite(out$expected_shift) || out$expected_shift < out$min_shift)
      out[, `:=`(outcome = "no power", reason = "expected shift below the detectable shift", support = FALSE)]
    else out[, `:=`(outcome = "not supported", reason = "p > alpha", support = FALSE)]
    rows[[k]] = out
    cdna_say(verbose, sprintf("%s: %s (stat %.3f, p %s, null %s)", e$event, out$outcome, out$stat, format(signif(out$p, 3)),
                              if (is.null(used)) "none" else sprintf("%g Mb x %d", used$L / 1e6, length(used$v))))
  }
  events = if (length(rows)) rbindlist(rows) else cdna_event_template(0L)
  tl = rbindlist(tl_rows)
  used_class = if (nrow(events)) events[, .(event, used = null_size)] else data.table(event = character(), used = numeric())
  null_rates = if (nrow(tl)) {
    tl[, used := (used_class$used[match(event, used_class$event)] == null_size) %in% TRUE]
    tl[, by = null_size, {
      # n_tiles: the largest number of usable tiles of one event (the grids of different events overlap)
      # rates: over the events with a scored tile (an event whose tiles are all on one chromosome has none)
      per_ev = .SD[, .(r = mean(false, na.rm = TRUE), n = sum(!is.na(false)), nt = .N, used = used[1]), by = event]
      sc = per_ev$n > 0
      .(n_events_tested = sum(per_ev$used),
        rate_tested = if (any(per_ev$used & sc)) mean(per_ev$r[per_ev$used & sc]) else NA_real_,
        n_events = nrow(per_ev), rate_all = if (any(sc)) mean(per_ev$r[sc]) else NA_real_, n_tiles = max(per_ev$nt),
        n_tile_tests = sum(per_ev$n))
    }][order(null_size)][, established := n_tiles >= 100][]
  } else data.table(null_size = numeric(), n_events_tested = integer(), rate_tested = numeric(), n_events = integer(),
                    rate_all = numeric(), n_tiles = integer(), n_tile_tests = integer(), established = logical())
  if (nrow(tl)) tl[, used := NULL]
  notes = c(ctx$notes, sprintf("comparison cells: %s", paste(unique(events$comparison), collapse = "; ")),
            if (nrow(null_rates)) sprintf("realised null rate at alpha %g (leave-one-chromosome-out, events tested with the class): %s",
                                          alpha, paste(sprintf("%g Mb %s (%d tiles%s)", null_rates$null_size / 1e6,
                                                               ifelse(is.na(null_rates$rate_tested), "NA", sprintf("%.3f", null_rates$rate_tested)),
                                                               null_rates$n_tiles, ifelse(null_rates$established, "", ", not established")),
                                                       collapse = "; ")))
  structure(list(events = events, null_rates = null_rates, tiles = tl, notes = notes,
                 params = list(alpha = alpha, min_umi = min_umi, min_null = min_null, null_sizes = null_sizes, power = power,
                               span = ctx$span, orient_exclude_carriers = ctx$orient_exclude_carriers, cdna = ctx$cdna_how,
                               files = ctx$files)),
            class = "cdna_support")
}
utils::globalVariables(c("..key", "bin", "unit", "usable", "ref", "half", "gkey", "group", "ci", "bin_start", "sA", "sB",
                         "conf_", "grp", "ok", "established", "null_size", "used", "n_tiles", "rate_tested", "chrom_", "doublet",
                         "normal", "confident", "assigned", "clone", "cell", "label", "state", "nA", "nB", "ps", "pos",
                         "hap_of_alt", "start", "end", "chrom", "event", "false", "p", "outcome", "reason", "support",
                         "null_n", "p_min", "null_q95", "min_shift", "null_false", "expected_shift", "hoa"))
