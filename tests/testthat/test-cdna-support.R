# cdna_support(): cDNA allelic support of tumour-mode clone events on a simulated genome. 13 autosomes of 150 Mb, one
# phased SNP per 100 kb unit; clone C1 (30 cells) carries a 100 Mb loss on chr13 (0-100 Mb), clone C0 (30 cells) is
# the normal clone and the reference pool, clone C2 (10 cells) is neutral. DNA: the C1 cells' reads on the loss are
# all of haplotype A; everywhere else either haplotype. cDNA votes: one vote per UMI per unit, of the DNA major
# haplotype with probability `f_event` for the C1 cells on the loss, 0.5 everywhere else. Write-time options (the
# random stream of a seed does not depend on them): `cdna_cells` (indices of the cells kept in the cDNA layer),
# `cdna_suffix` (appended to the cDNA cell ids), `cdna_count_cells` (indices of the cells whose cDNA counts and votes are
# kept; the others stay in the layer with no count), `cdna_snp_rows` (function of the SNP table giving the rows of the
# cDNA layer's SNP table, in order).

sim_cdna_case = function(dir, f_event = 0.8, seed = 1, vote_rate = 0.06, dna_rate = 0.3, shuffle = FALSE,
                         drop_snp = FALSE, cdna_votes = TRUE, f_dna_event = 1, cdna_cells = NULL, cdna_suffix = "",
                         cdna_count_cells = NULL, cdna_snp_rows = NULL) {
  set.seed(seed)
  chroms = paste0("chr", 1:13)
  L = 150e6; span = 1e5
  snps = rbindlist(lapply(chroms, function(ch) data.table(chrom = ch, pos = seq(50001, L, by = span))))
  n = nrow(snps)
  snps[, `:=`(ref = "A", alt = "C", hap_of_alt = sample(1:2, n, replace = TRUE), ps = 1e6 * (match(chrom, chroms)) + 1)]
  cells = data.table(cell = sprintf("cell%03d", 1:70), clone = rep(c("C1", "C0", "C2"), c(30, 30, 10)))
  on_event = snps$chrom == "chr13" & snps$pos <= 100e6
  # DNA: per cell and SNP a read with probability dna_rate; haplotype A on the loss for C1 (probability
  # f_dna_event), else either
  nd = rbinom(1, nrow(cells) * n, dna_rate)
  di = sample.int(nrow(cells), nd, replace = TRUE); dj = sample.int(n, nd, replace = TRUE)
  key = unique(data.table(i = di, j = dj))
  hapA = runif(nrow(key)) < ifelse(cells$clone[key$i] == "C1" & on_event[key$j], f_dna_event, 0.5)
  alt = ifelse(snps$hap_of_alt[key$j] == 1L, hapA, !hapA)
  dna = list(DP = sparseMatrix(i = key$j, j = key$i, x = 1, dims = c(n, nrow(cells))),
             AD = sparseMatrix(i = key$j, j = key$i, x = as.numeric(alt), dims = c(n, nrow(cells))))
  # cDNA votes per cell x unit
  nv = rbinom(1, nrow(cells) * n, vote_rate)
  vi = sample.int(nrow(cells), nv, replace = TRUE); vj = sample.int(n, nv, replace = TRUE)
  vk = unique(data.table(i = vi, j = vj))
  pA = ifelse(cells$clone[vk$i] == "C1" & on_event[vk$j], f_event, 0.5)
  vA = runif(nrow(vk)) < pA
  votes = data.table(cell = cells$cell[vk$i], chrom = snps$chrom[vk$j], ps = snps$ps[vk$j],
                     bin_start = floor((snps$pos[vk$j] - 1) / span) * span, nA = as.integer(vA), nB = as.integer(!vA))
  altc = ifelse(snps$hap_of_alt[vk$j] == 1L, vA, !vA)
  cd = list(DP = sparseMatrix(i = vk$j, j = vk$i, x = 1, dims = c(n, nrow(cells))),
            AD = sparseMatrix(i = vk$j, j = vk$i, x = as.numeric(altc), dims = c(n, nrow(cells))))
  ord = if (shuffle) sample.int(nrow(cells)) else seq_len(nrow(cells))
  ddir = file.path(dir, "extract"); cdir = file.path(dir, "cdna")
  dir.create(ddir, recursive = TRUE, showWarnings = FALSE); dir.create(cdir, recursive = TRUE, showWarnings = FALSE)
  write_alleles_h5ad(list(DP = dna$DP[, ord], AD = dna$AD[, ord], snps = snps), cells[ord, .(cell)], file.path(ddir, "alleles_dna.h5ad"))
  ksnp = if (drop_snp) seq_len(n)[-5] else seq_len(n)
  if (!is.null(cdna_snp_rows)) ksnp = cdna_snp_rows(snps)
  cord = if (is.null(cdna_cells)) ord else ord[ord %in% cdna_cells]
  if (!is.null(cdna_count_cells)) {
    z = setdiff(seq_len(nrow(cells)), cdna_count_cells)
    cd$DP[, z] = 0; cd$AD[, z] = 0
    cd = lapply(cd, Matrix::drop0)
  }
  write_alleles_h5ad(list(DP = cd$DP[ksnp, cord], AD = cd$AD[ksnp, cord], snps = snps[ksnp]),
                     data.table(cell = paste0(cells$cell[cord], cdna_suffix)), file.path(cdir, "alleles_cdna.h5ad"))
  votes = votes[sample.int(nrow(votes))]
  if (!is.null(cdna_cells)) votes = votes[cell %in% cells$cell[cdna_cells]]
  if (!is.null(cdna_count_cells)) votes = votes[cell %in% cells$cell[cdna_count_cells]]
  votes[, cell := paste0(cell, cdna_suffix)]
  if (cdna_votes) {
    # a table without rows goes through a gzfile connection (a complete gzip file of the header, as the extractor writes):
    # fwrite() of zero rows to a .gz path leaves a gzip stream without its end in some data.table versions
    vf = file.path(cdir, "cdna_votes.tsv.gz")
    if (nrow(votes)) fwrite(votes, vf, sep = "\t") else { con = gzfile(vf, "wt"); writeLines(paste(names(votes), collapse = "\t"), con); close(con) }
  }
  segs = rbindlist(lapply(c("C0", "C1", "C2"), function(k) {
    s = data.table(clone = k, chrom = chroms, start = 0, end = L, state = "1:1", label = "neutral", confident = TRUE)
    if (k == "C1") s = rbind(s[chrom != "chr13"],
                             data.table(clone = k, chrom = "chr13", start = c(0, 100e6), end = c(100e6, L),
                                        state = c("1:0", "1:1"), label = c("loss", "neutral"), confident = TRUE))
    s
  }))
  asg = cells[ord][, `:=`(posterior = 0.99, assigned = TRUE, confident = TRUE, multiplet = FALSE, doublet_like = FALSE,
                          ref_pool = clone == "C0")]
  res = structure(list(mode = "tumour", segments = segs, assignments = asg,
                       clones = data.table(clone = c("C0", "C1", "C2"), normal = c(TRUE, FALSE, FALSE), doublet = FALSE)),
                  class = "scphasedcn")
  list(result = res, dir = ddir, cdna = file.path(cdir, "alleles_cdna.h5ad"))
}

test_that("cdna_support: a planted cDNA shift on a long loss is supported via the 10 Mb class", {
  d = file.path(tempfile("cdna"), "a"); on.exit(unlink(dirname(d), recursive = TRUE))
  s = sim_cdna_case(d, f_event = 0.8)
  r = cdna_support(s$result, s$dir, s$cdna, verbose = FALSE)
  expect_s3_class(r, "cdna_support")
  expect_equal(nrow(r$events), 1L)
  e = r$events
  expect_equal(e$clones, "C1")
  expect_equal(e$comparison, "reference pool")
  # 50 and 20 Mb tiles off chr13: 36 and 84 (< min_null 100); 10 Mb: 180
  expect_equal(e$null_size, 10e6)
  expect_equal(e$null_n, 180L)
  expect_equal(e$p_min, 1 / 181)
  expect_equal(e$outcome, "supported")
  expect_true(e$support)
  expect_equal(e$p, e$p_min)
  expect_gt(e$f_cdna_carriers, 0.7)
  expect_lt(abs(e$f_cdna_comparison - 0.5), 0.05)
  expect_equal(e$f_dna_carriers, 1)
  expect_false(e$provisional)
  # realised false-support rate per size class, with its tile count; classes under 100 tiles not established
  nr = r$null_rates
  expect_equal(nr$null_size, c(5e6, 10e6, 20e6, 50e6))
  expect_equal(nr$n_tiles, c(360L, 180L, 84L, 36L))
  expect_equal(nr$established, c(TRUE, TRUE, FALSE, FALSE))
  expect_true(all(nr$rate_all <= 0.15))
  # with min_null 30 the 50 Mb class (36 tiles off chr13) is used
  r2 = cdna_support(s$result, s$dir, s$cdna, min_null = 30, verbose = FALSE)
  expect_equal(r2$events$null_size, 50e6)
  expect_equal(r2$events$null_n, 36L)
})

test_that("cdna_support: no cDNA shift is not supported; the tile p-values are near uniform", {
  d = file.path(tempfile("cdna"), "b"); on.exit(unlink(dirname(d), recursive = TRUE))
  s = sim_cdna_case(d, f_event = 0.5, seed = 2)
  r = cdna_support(s$result, s$dir, s$cdna, verbose = FALSE)
  e = r$events
  expect_equal(e$outcome, "not supported")
  expect_false(e$support)
  expect_gt(e$p, 0.05)
  expect_gt(e$expected_shift, e$min_shift)
  # leave-one-chromosome-out p of every 10 Mb null tile
  t = r$tiles[null_size == 10e6]
  p = vapply(seq_len(nrow(t)), function(i) (1 + sum(t$stat[t$chrom != t$chrom[i]] >= t$stat[i])) / (1 + sum(t$chrom != t$chrom[i])), 0)
  expect_gt(mean(p), 0.4); expect_lt(mean(p), 0.6)
  expect_lt(mean(p <= 0.05), 0.12)
  expect_lt(abs(mean(p <= 0.5) - 0.5), 0.12)
})

test_that("cdna_support: too few carrier UMIs or too small a null is no power, never not supported", {
  d = file.path(tempfile("cdna"), "c"); on.exit(unlink(dirname(d), recursive = TRUE))
  s = sim_cdna_case(d, f_event = 0.5, seed = 3, vote_rate = 0.001)
  r = cdna_support(s$result, s$dir, s$cdna, min_umi = 50, min_null = 50, verbose = FALSE)
  expect_lt(r$events$n_umi, 50)
  expect_equal(r$events$outcome, "no power")
  expect_equal(r$events$reason, "too few carrier UMIs")
  r2 = cdna_support(s$result, s$dir, s$cdna, min_null = 500, verbose = FALSE)
  expect_equal(r2$events$outcome, "no power")
  expect_equal(r2$events$reason, "null too small")
  expect_true(is.na(r2$events$p))
})

test_that("cdna_support: an expected shift below the detectable shift is no power, not 'not supported'", {
  d = file.path(tempfile("cdna"), "c2"); on.exit(unlink(dirname(d), recursive = TRUE))
  # a weak DNA imbalance, sparse cDNA, no cDNA shift
  s = sim_cdna_case(d, f_event = 0.5, seed = 6, vote_rate = 0.002, f_dna_event = 0.55)
  r = cdna_support(s$result, s$dir, s$cdna, min_umi = 20, verbose = FALSE)
  e = r$events
  expect_gt(e$p, 0.05)
  expect_lt(e$expected_shift, e$min_shift)
  expect_equal(e$outcome, "no power")
  expect_equal(e$reason, "expected shift below the detectable shift")
  expect_false(e$support)
})

test_that("cdna_support: a tile class longer than every neutral stretch has no tiles (typed, empty)", {
  terr = data.table(chrom = c("chr1", "chr2"), start = c(0, 5e6), end = c(15e6, 12e6))
  t = cdna_tiles(terr, 20e6)
  expect_equal(nrow(t), 0L)
  expect_equal(names(t), c("chrom", "start", "end"))
  expect_equal(nrow(t[chrom != "chr1"]), 0L)
  expect_equal(nrow(cdna_tiles(terr, 5e6)), 4L)
})

test_that("cdna_support: refuses a mismatched SNP table and a normal-mode result", {
  d = file.path(tempfile("cdna"), "d"); on.exit(unlink(dirname(d), recursive = TRUE))
  s = sim_cdna_case(d, drop_snp = TRUE, vote_rate = 0.01)
  expect_error(cdna_support(s$result, s$dir, s$cdna, verbose = FALSE), "SNP tables")
  nm = s$result; nm$mode = "normal"
  expect_error(cdna_support(nm, s$dir, s$cdna, verbose = FALSE), "normal-mode")
})

test_that("cdna_support: results do not depend on the cell order; the h5ad fallback matches the votes", {
  d1 = file.path(tempfile("cdna"), "e1"); d2 = file.path(tempfile("cdna"), "e2")
  on.exit(unlink(c(dirname(d1), dirname(d2)), recursive = TRUE))
  s1 = sim_cdna_case(d1, f_event = 0.7, seed = 4)
  s2 = sim_cdna_case(d2, f_event = 0.7, seed = 4, shuffle = TRUE)
  for (oe in c(FALSE, TRUE)) {
    r1 = cdna_support(s1$result, s1$dir, s1$cdna, orient_exclude_carriers = oe, verbose = FALSE)
    r2 = cdna_support(s2$result, s2$dir, s2$cdna, orient_exclude_carriers = oe, verbose = FALSE)
    expect_equal(r1$events, r2$events)
    expect_equal(r1$null_rates, r2$null_rates)
    expect_equal(r1$tiles, r2$tiles)
  }
  # the cross-fitted orientation still sees the planted shift
  expect_equal(r1$events$outcome, "supported")
  # without the vote table the SNP-level counts of the h5ad are used (one SNP per unit here: the same numbers)
  unlink(file.path(dirname(s1$cdna), "cdna_votes.tsv.gz"))
  r3 = cdna_support(s1$result, s1$dir, s1$cdna, verbose = FALSE)
  r1 = cdna_support(s2$result, s2$dir, s2$cdna, verbose = FALSE)
  expect_equal(r3$events, r1$events)
  expect_true(any(grepl("SNP-level", r3$notes)))
})

test_that("cdna_support: a CN-LOH event is provisional", {
  d = file.path(tempfile("cdna"), "f"); on.exit(unlink(dirname(d), recursive = TRUE))
  s = sim_cdna_case(d, f_event = 0.8, seed = 5)
  s$result$segments[clone == "C1" & chrom == "chr13" & start == 0, `:=`(state = "2:0", label = "cnloh")]
  r = cdna_support(s$result, s$dir, s$cdna, verbose = FALSE)
  expect_true(r$events$provisional)
  expect_equal(r$events$outcome, "supported")
})

test_that("cdna_support: the null territory needs only the event's carriers and comparison balanced", {
  d = file.path(tempfile("cdna"), "t"); on.exit(unlink(dirname(d), recursive = TRUE))
  s = sim_cdna_case(d, f_event = 0.8)
  # no stretch is neutral in every clone: C2 carries a 2:1 gain on chr1-12, the comparison clone C0 is 2:2 (balanced,
  # labelled gain) on chr1-6 and chr13. The old territory (every clone neutral) is empty; the C1 event's territory (C1
  # and C0 balanced) is chr1-12 and chr13 100-150 Mb
  sg = copy(s$result$segments)
  sg[clone == "C2" & chrom != "chr13", `:=`(state = "2:1", label = "gain")]
  sg[clone == "C0" & chrom %in% paste0("chr", c(1:6, 13)), `:=`(state = "2:2", label = "gain")]
  s$result$segments = sg
  # on every chromosome some clone has no neutral segment
  nn = sg[, .(n_neutral = sum(label == "neutral")), by = .(chrom, clone)]
  expect_true(all(nn[, .(some_clone_without = any(n_neutral == 0)), by = chrom]$some_clone_without))
  r = cdna_support(s$result, s$dir, s$cdna, verbose = FALSE)
  e = r$events[clones == "C1"]
  expect_equal(nrow(e), 1L)
  expect_equal(e$comparison, "reference pool")
  expect_equal(e$null_size, 10e6)
  expect_equal(e$null_n, 180L)
  expect_equal(e$outcome, "supported")
  # the C2 gains: territory of C2 and C0 is chr13 only (15 tiles of 10 Mb, 30 of 5 Mb off the event): no power
  e2 = r$events[clones == "C2"]
  expect_equal(nrow(e2), 12L)
  expect_true(all(e2$reason == "null too small"))
  # n_tiles: the largest tile count of one event; rates only over events with a tile scored off its chromosome
  expect_equal(r$null_rates[null_size == 10e6]$n_tiles, 180L)
  expect_true(all(is.finite(r$null_rates$rate_all)))
})

test_that("cdna_support: the 5 Mb class is used when the larger classes have fewer than min_null tiles", {
  d = file.path(tempfile("cdna"), "t5"); on.exit(unlink(dirname(d), recursive = TRUE))
  s = sim_cdna_case(d, f_event = 0.8)
  # C0 has no segments on chr7-12: genome a clone's segments do not cover is not territory. Off chr13: chr1-6, so
  # 50 / 20 / 10 Mb tiles 18 / 42 / 90 (< 100), 5 Mb 180
  s$result$segments = s$result$segments[!(clone == "C0" & chrom %in% paste0("chr", 7:12))]
  r = cdna_support(s$result, s$dir, s$cdna, verbose = FALSE)
  e = r$events
  expect_equal(e$null_size, 5e6)
  expect_equal(e$null_n, 180L)
  expect_equal(e$outcome, "supported")
  expect_equal(r$null_rates$n_tiles, c(180L, 90L, 42L, 18L))
})

test_that("cdna_support: a reference-pool cell of a clone imbalanced over the event is not a comparison cell", {
  d = file.path(tempfile("cdna"), "rp"); on.exit(unlink(dirname(d), recursive = TRUE))
  s = sim_cdna_case(d, f_event = 0.8)
  s$result$assignments = copy(s$result$assignments)[clone == "C2", ref_pool := TRUE]
  # C2 balanced over the event: its 10 reference-pool cells join the 30 of C0
  r = cdna_support(s$result, s$dir, s$cdna, verbose = FALSE)
  expect_equal(r$events$n_comparison, 40L)
  # C2 with a 5 Mb loss inside the event (too short to be an event itself): imbalanced over the event, left out
  s$result$segments = rbind(s$result$segments[!(clone == "C2" & chrom == "chr13")],
                            data.table(clone = "C2", chrom = "chr13", start = c(0, 5e6), end = c(5e6, 150e6),
                                       state = c("1:0", "1:1"), label = c("loss", "neutral"), confident = TRUE))
  r = cdna_support(s$result, s$dir, s$cdna, verbose = FALSE)
  expect_equal(nrow(r$events), 1L)
  expect_equal(r$events$comparison, "reference pool")
  expect_equal(r$events$n_comparison, 30L)
})

test_that("cdna_support: an event without comparison cells is no power, 'no comparison cells'", {
  d = file.path(tempfile("cdna"), "nc"); on.exit(unlink(dirname(d), recursive = TRUE))
  s = sim_cdna_case(d, f_event = 0.8)
  # only the carriers are usable cells
  s$result$assignments = copy(s$result$assignments)[clone != "C1", confident := FALSE]
  r = cdna_support(s$result, s$dir, s$cdna, verbose = FALSE)
  e = r$events
  expect_equal(e$n_comparison, 0L)
  expect_equal(e$outcome, "no power")
  expect_equal(e$reason, "no comparison cells")
  expect_true(is.na(e$p))
  # balanced clones without a usable cell are not named as the comparison
  expect_equal(e$comparison, "none")
})

test_that("cdna_loco: a tile with too few tiles on the other chromosomes is not scored", {
  # alpha 0.05: p can reach alpha only against at least 19 other tiles. 20 tiles on chr1, 5 on chr2:
  # a chr1 tile has 5 others (not a test: NA), a chr2 tile has 20 (scored)
  v = c(seq(0.01, 0.20, by = 0.01), 0.50, 0.15, 0.05, 0.00, -0.10)
  chrom = rep(c("chr1", "chr2"), c(20, 5))
  lf = cdna_loco(v, chrom, 0.05)
  expect_true(all(is.na(lf[1:20])))
  # 0.50 exceeds all 20 chr1 tiles: p = 1 / 21 <= 0.05; the other four have several chr1 tiles at or above them
  expect_identical(lf[21:25], c(TRUE, FALSE, FALSE, FALSE, FALSE))
  # one tile fewer on the other chromosomes (18 < 19) and nothing is scored
  keep = c(1:18, 21:25)
  expect_true(all(is.na(cdna_loco(v[keep], chrom[keep], 0.05))))
  # a looser alpha needs fewer: at alpha 0.2 four other tiles are enough, so the chr1 tiles (5 others) are scored
  expect_false(anyNA(cdna_loco(v, chrom, 0.2)))
})

test_that("cdna_support: thin DNA of a small clone without allelic signal is no power, not 'not supported'", {
  d = file.path(tempfile("cdna"), "thin"); on.exit(unlink(dirname(d), recursive = TRUE))
  # no DNA or cDNA imbalance; 8 carriers (4 per half) with ~0.14 DNA reads per cell and unit
  s = sim_cdna_case(d, f_event = 0.5, seed = 7, vote_rate = 0.3, dna_rate = 0.15, f_dna_event = 0.5)
  s$result$assignments = copy(s$result$assignments)[clone == "C1" & !(cell %in% sprintf("cell%03d", 1:8)), confident := FALSE]
  expect_equal(sort(unique(cell_half(sprintf("cell%03d", 1:8)))), 1:2)
  r = cdna_support(s$result, s$dir, s$cdna, verbose = FALSE)
  e = r$events
  expect_equal(e$n_carriers, 8L)
  expect_gte(e$n_umi, 50)
  expect_gt(e$p, 0.05)
  # the DNA fraction on units its own DNA oriented is inflated (sized: 0.93); the cross-fitted one is not (0.50)
  expect_gt(e$f_dna_carriers, 0.8)
  expect_true(is.finite(e$f_dna_crossfit))
  expect_lt(abs(e$f_dna_crossfit - 0.5), 0.06)
  # the old rule (f_dna_carriers - 0.5 = 0.43 against min_shift 0.12) would have said "not supported"
  expect_gt(e$f_dna_carriers - 0.5, e$min_shift)
  expect_lt(e$expected_shift, e$min_shift)
  expect_equal(e$outcome, "no power")
  expect_equal(e$reason, "expected shift below the detectable shift")
})

test_that("cdna_support: the cross-fitted DNA fraction tracks a planted DNA fraction; the planted shift is supported", {
  d = file.path(tempfile("cdna"), "pl"); on.exit(unlink(dirname(d), recursive = TRUE))
  # DNA of the carriers 0.8 of haplotype A on the loss, deep enough (~9.5 reads per half and unit) for each half to
  # orient the other almost always; cDNA 0.8
  s = sim_cdna_case(d, f_event = 0.8, seed = 9, dna_rate = 1, f_dna_event = 0.8)
  r = cdna_support(s$result, s$dir, s$cdna, verbose = FALSE)
  e = r$events
  expect_lt(abs(e$f_dna_crossfit - 0.8), 0.03)
  expect_equal(e$expected_shift, e$f_dna_crossfit - 0.5)
  expect_gt(e$expected_shift, e$min_shift)
  expect_equal(e$outcome, "supported")
  # f_dna_carriers stays the fraction on units oriented by all carriers' DNA
  expect_lt(abs(e$f_dna_carriers - 0.8), 0.03)
})

test_that("cdna_support: cell ids that differ between the layers, and a layer without counts, stop clearly", {
  base = tempfile("cdna"); on.exit(unlink(base, recursive = TRUE))
  # cDNA cell ids with a suffix: no cell of the DNA layer is in the cDNA layer (checked before the caller runs too)
  s = sim_cdna_case(file.path(base, "g1"), vote_rate = 0.01, cdna_suffix = "-1")
  expect_error(cdna_check_inputs(s$dir, s$cdna), "no cell of .*alleles_dna.h5ad.* is among the cells of the cDNA allele layer")
  expect_error(cdna_support(s$result, s$dir, s$cdna, verbose = FALSE), "cell ids of the two files differ")
  # the layers share cells, but no usable cell of the result is in the cDNA layer
  s = sim_cdna_case(file.path(base, "g2"), vote_rate = 0.01, cdna_cells = 1:30)
  s$result$assignments = copy(s$result$assignments)[clone == "C1", confident := FALSE]
  expect_error(cdna_check_inputs(s$dir, s$cdna), NA)
  expect_error(cdna_support(s$result, s$dir, s$cdna, verbose = FALSE), "no usable cell of the result .* is among the cells of the cDNA")
  # every cell in the layer, no count at all (as after a wrong barcode map): votes (header only) and h5ad fallback
  s = sim_cdna_case(file.path(base, "g3"), vote_rate = 0.01, cdna_count_cells = integer(0))
  expect_error(cdna_check_inputs(s$dir, s$cdna), NA)
  expect_error(cdna_support(s$result, s$dir, s$cdna, verbose = FALSE), "holds no cDNA count of the 70 usable cells.*barcode map")
  # a truncated vote table stops with the file's name (not read up to the break)
  vf = file.path(dirname(s$cdna), "cdna_votes.tsv.gz")
  b = readBin(vf, "raw", file.size(vf)); writeBin(b[seq_len(length(b) %/% 2)], vf)
  expect_error(cdna_support(s$result, s$dir, s$cdna, verbose = FALSE), "vote table .*cdna_votes.tsv.gz cannot be read .*exit status")
  unlink(vf)
  expect_error(cdna_support(s$result, s$dir, s$cdna, verbose = FALSE), "holds no cDNA count.*SNP-level.*barcode map")
})

test_that("cdna_support: a SNP-table mismatch names the chromosomes missing or the order that differs", {
  base = tempfile("cdna"); on.exit(unlink(base, recursive = TRUE))
  s = sim_cdna_case(file.path(base, "m1"), vote_rate = 0.001, cdna_snp_rows = function(x) which(x$chrom != "chr13"))
  expect_error(cdna_check_inputs(s$dir, s$cdna), "SNP tables .* differ .*missing from the cDNA layer: chr13$")
  swap = function(x) { i = seq_len(nrow(x)); c(i[x$chrom == "chr2"], i[x$chrom == "chr1"], i[!(x$chrom %in% c("chr1", "chr2"))]) }
  s = sim_cdna_case(file.path(base, "m2"), vote_rate = 0.001, cdna_snp_rows = swap)
  expect_error(cdna_check_inputs(s$dir, s$cdna), "same chromosomes in another order \\(DNA: chr1, chr2, chr3, .*cDNA: chr2, chr1, chr3")
  s = sim_cdna_case(file.path(base, "m3"), vote_rate = 0.001, drop_snp = TRUE)
  expect_error(cdna_check_inputs(s$dir, s$cdna), "same order but different SNPs.*--vcf-sample")
})

test_that("cdna_support: a result without events has the full events schema", {
  d = file.path(tempfile("cdna"), "z"); on.exit(unlink(dirname(d), recursive = TRUE))
  s = sim_cdna_case(d, f_event = 0.8)
  r1 = cdna_support(s$result, s$dir, s$cdna, verbose = FALSE)
  r0 = cdna_support(s$result, s$dir, s$cdna, min_size = 1e9, verbose = FALSE)
  expect_equal(nrow(r0$events), 0L)
  expect_identical(names(r0$events), names(r1$events))
  expect_identical(lapply(r0$events, class), lapply(r1$events, class))
  expect_equal(nrow(r0$null_rates), 0L)
  # what call_scn.R --cdna writes: a header-only table
  f = file.path(dirname(d), "cdna_support.tsv")
  fwrite(r0$events, f, sep = "\t")
  expect_identical(readLines(f), paste(names(r1$events), collapse = "\t"))
  expect_output(print(r0), "0 events")
})

test_that("write_scphasedcn: a rewrite of the result clears cdna_support.tsv of the earlier one", {
  expect_true("cdna_support.tsv" %in% scphasedcn_output_files())
  rg = fake_regions(tiles = c("20Mb" = 2e7))
  ff = fake_features(100, rg, seed = 10)
  fe = list(long = ff, regions = rg, cells = unique(ff[, .(cell, stratum, n_frag)]))
  res = call_scn(tempdir(), "normal", features = fe, embedding = FALSE, verbose = FALSE, caller_args = list(n_draws = 500))
  out = tempfile("cdna_write"); on.exit(unlink(out, recursive = TRUE))
  write_scphasedcn(res, out)
  writeLines("old", file.path(out, "cdna_support.tsv"))
  files = write_scphasedcn(res, out)
  expect_false(file.exists(file.path(out, "cdna_support.tsv")))
  expect_false("cdna_support.tsv" %in% basename(files))
})

test_that("call_scn.R --cdna: needs tumour mode and an existing file, and fails before any work", {
  # the script loads the installed package: run it under R CMD check (or SCPHASEDCN_TEST_CLI=true after an install)
  skip_if_not(testthat::is_checking() || isTRUE(as.logical(Sys.getenv("SCPHASEDCN_TEST_CLI", "FALSE"))))
  run = function(...) suppressWarnings(system2(file.path(R.home("bin"), "Rscript"),
                                               c(system.file("scripts", "call_scn.R", package = "scphasedcn"), ...),
                                               stdout = TRUE, stderr = TRUE))
  d = tempfile("cdnacli"); on.exit(unlink(d, recursive = TRUE))
  write_sim_dataset(simulate_scn(n_cells = 12, seed = 1), d)
  out = file.path(d, "never")
  f = file.path(d, "alleles_cdna.h5ad"); writeLines("x", f)
  log = run("--dir", d, "--out", out, "--sex", "female", "--mode", "normal", "--cdna", f)
  expect_false(is.null(attr(log, "status")))
  expect_true(any(grepl("--cdna needs tumour mode", log, fixed = TRUE)), info = paste(log, collapse = "\n"))
  log = run("--dir", d, "--out", out, "--sex", "female", "--mode", "tumour", "--cdna", file.path(d, "missing.h5ad"))
  expect_false(is.null(attr(log, "status")))
  expect_true(any(grepl("--cdna: no cDNA allele layer", log, fixed = TRUE)), info = paste(log, collapse = "\n"))
  expect_false(dir.exists(out))
})

test_that("call_scn.R --cdna: tumour mode end to end writes cdna_support.tsv and a NOTES line", {
  skip_if_not(testthat::is_checking() || isTRUE(as.logical(Sys.getenv("SCPHASEDCN_TEST_CLI", "FALSE"))))
  run = function(...) suppressWarnings(system2(file.path(R.home("bin"), "Rscript"),
                                               c(system.file("scripts", "call_scn.R", package = "scphasedcn"), ...),
                                               stdout = TRUE, stderr = TRUE))
  s = sim_tum2
  d = tempfile("cdnacli_tum"); on.exit(unlink(d, recursive = TRUE))
  invisible(capture.output(suppressMessages(write_sim_dataset(s, d))))
  cs = s$scn$bins[, .(len = max(end)), by = chrom]
  cen = file.path(d, "centromeres.tsv")
  fwrite(cs[, .(chrom, cstart = 1, cen_left = 0.4 * len, cen_right = 0.4 * len, cend = len)], cen, sep = "\t")
  # the DNA allele counts stand in for a cDNA layer (same SNP table; no vote table: the SNP-level fallback)
  cdir = file.path(d, "cdna"); dir.create(cdir)
  file.copy(file.path(d, "alleles_dna.h5ad"), file.path(cdir, "alleles_cdna.h5ad"))
  out = file.path(d, "out")
  log = run("--dir", d, "--out", out, "--sex", "male", "--mode", "tumour", "--centromeres", cen, "--cores", "1",
            "--seed=3", "--cdna", file.path(cdir, "alleles_cdna.h5ad"))
  expect_null(attr(log, "status"), info = paste(tail(log, 30), collapse = "\n"))
  expect_true(file.exists(file.path(out, "cdna_support.tsv")))
  expect_true(file.exists(file.path(out, "clone_segments.tsv")))
  notes = readLines(file.path(out, "NOTES.md"))
  expect_true(any(grepl("cDNA support (cdna_support.tsv)", notes, fixed = TRUE)), info = paste(notes, collapse = "\n"))
})
