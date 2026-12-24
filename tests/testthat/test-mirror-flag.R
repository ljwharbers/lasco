# test-mirror-flag.R: the flag on balanced clone segments that hide two cell groups with opposite haplotype fractions
# (R/clones_mirror.R). One simulated tumour with unoriented short phase blocks: on chr2 cell types A and B carry the same
# 2:1 gain on opposite haplotypes and type D a true 2:2; on chr8 all three carry a true 2:2, on chr1 all are 1:1. The
# types are pooled as one clone, as the caller pools them when it does not separate them, with the states it then gives.

mir_cache = new.env()
mir_input = function() {
  if (is.null(mir_cache$inp)) {
    ev = data.table(chrom = rep(c("chr2", "chr8"), each = 3), start = 0, end = NA, cnA = c(2L, 1L, 2L, 2L, 2L, 2L),
                    cnB = c(1L, 2L, 2L, 2L, 2L, 2L), type = c("A", "B", "D", "A", "B", "D"))
    sim = simulate_scn(n_cells = 260, sex = "male", cell_types = c(normal = 0.15, A = 0.25, B = 0.2, D = 0.4), events = ev,
                       depth = c(meanlog = log(12000), sdlog = 0.3), multiplet_rate = 0, phase_block_mean = 2e5, block_flip_prob = 0.5, seed = 3)
    mir_cache$inp = clone_input(suppressWarnings(suppressMessages(clone_sim_input(sim))))
    mir_cache$type = setNames(sim$scn$cells$cell_type, sim$scn$cells$cell)
  }
  mir_cache$inp
}
# segments of one clone at baseline 2 with contrast 0.9: chr1 1:1, chr2 `chr2_state` at the depth of `chr2_cn` copies, chr8 2:2
mir_segments = function(clone = "C1", chr2_state = "2:2", chr2_cn = 3, c_ = 0.9) data.table(
  clone = clone, chrom = c("chr1", "chr2", "chr8"), start = 0, end = c(60e6, 40e6, 30e6), n_win = 30L, cn = c(2L, sum(as.integer(strsplit(chr2_state, ":")[[1]])), 4L),
  state = c("1:1", chr2_state, "2:2"), log2 = c_ * log2(c(2, chr2_cn, 4) / 2), label = c("neutral", "amp", "amp"), ploidy = 2L)
mir_par = function(k = "C1") data.table(clone = k, c = 0.9, a = 1, base = 2)
mir_members = function(types) data.table(cell = names(mir_cache$type)[mir_cache$type %in% types], clone = "C1")
at_chr = function(s, ch) s[chrom == ch]

test_that("mirror_flags: a clone of two groups with mirror-image 2:1 gains is flagged, a true 2:2 is not", {
  inp = mir_input()
  sg = mir_segments()
  s = lasco:::mirror_flags(inp, sg, mir_members(c("A", "B")), mir_par(), clone_defaults())
  expect_identical(names(s), c(names(sg), "mirror_share", "mirror_cn", "mirror"))     # appended, nothing else changes
  expect_identical(as.data.frame(s)[names(sg)], as.data.frame(sg))
  expect_equal(at_chr(s, "chr2")$mirror_cn, 3, tolerance = 0.1)
  expect_identical(s$mirror, c(FALSE, TRUE, FALSE))
  types = mir_cache$type[mir_members(c("A", "B"))$cell]
  expect_lt(abs(at_chr(s, "chr2")$mirror_share - min(prop.table(table(types)))), 0.1)
  expect_true(all(s[chrom != "chr2", mirror_share] < 0.1))
  expect_match(lasco:::mirror_note(s), "C1 chr2:0-40 Mb 2:2 (smaller group", fixed = TRUE)
  expect_length(lasco:::mirror_note(s[chrom != "chr2"]), 0)
  # reproducible, and the global RNG state does not matter
  set.seed(99)
  expect_identical(lasco:::mirror_flags(inp, sg, mir_members(c("A", "B")), mir_par(), clone_defaults()), s)
})

test_that("mirror_flags: two mirror groups mixed with a balanced 2:2 group are flagged by the groups' own depth", {
  inp = mir_input(); types = mir_cache$type
  mem = mir_members(c("A", "B", "D"))
  # most cells of the clone are true 2:2, so its pooled depth is nearer to four copies than to three
  mem = mem[!(cell %in% cell[types[cell] == "A"][-(1:30)]) & !(cell %in% cell[types[cell] == "B"][-(1:25)])]
  n = table(types[mem$cell])
  pooled = sum(n * c(A = 3, B = 3, D = 4)[names(n)]) / sum(n)
  expect_gt(pooled, sqrt(12))
  s = lasco:::mirror_flags(inp, mir_segments(chr2_cn = pooled), mem, mir_par(), clone_defaults())
  x = at_chr(s, "chr2")
  expect_true(x$mirror)
  expect_lt(abs(x$mirror_share - min(n[c("A", "B")]) / sum(n)), 0.07)
  expect_lt(abs(log2(x$mirror_cn / 3)), 0.2)                                          # the groups, not the pool
  tt = attr(s, "tests")[chrom == "chr2"]
  expect_lt(abs(log2(tt$cn_mid / 4)), 0.2)
  expect_identical(s[chrom != "chr2", mirror], c(FALSE, FALSE))                       # chr1 1:1 and chr8 2:2 of the same cells
  # the same clone without the mirror groups: a true 2:2
  d = lasco:::mirror_flags(inp, mir_segments(chr2_cn = 4), mir_members("D"), mir_par(), clone_defaults())
  expect_identical(d$mirror, c(FALSE, FALSE, FALSE))
})

test_that("mirror_flags: one group alone, an imbalanced state or a depth that fits no such state are not flagged", {
  inp = mir_input(); o = clone_defaults(); both = mir_members(c("A", "B"))
  # all cells imbalanced the same way: no second group on the other side
  one = at_chr(lasco:::mirror_flags(inp, mir_segments(), mir_members("A"), mir_par(), o), "chr2")
  expect_false(one$mirror); expect_lt(one$mirror_share, 0.1)
  # called 2:1: not balanced, so nothing is hidden and nothing is tested
  imb = at_chr(lasco:::mirror_flags(inp, mir_segments(chr2_state = "2:1"), both, mir_par(), o), "chr2")
  expect_false(imb$mirror); expect_true(is.na(imb$mirror_share))
  # fractions of 1/3 and 2/3 at two copies: no state has both; the share shows the groups, the flag does not
  two = at_chr(lasco:::mirror_flags(inp, mir_segments(chr2_state = "1:1", chr2_cn = 2), both, mir_par(), o), "chr2")
  expect_false(two$mirror); expect_gt(two$mirror_share, 0.3); expect_equal(two$mirror_cn, 2, tolerance = 0.1)
  # the depth is read on the clone's own baseline: log2 0 at baseline 3 is three copies
  p3 = mir_par()[, base := 3]
  b3 = at_chr(lasco:::mirror_flags(inp, mir_segments(chr2_cn = 2), both, p3, o), "chr2")
  expect_equal(b3$mirror_cn, 3, tolerance = 0.1); expect_true(b3$mirror)
  fits = lasco:::mirror_fits
  expect_true(fits(0.16, c(2.9, 3.1)))      # 2:1
  expect_true(fits(0.24, c(4, 4)))          # 3:1
  expect_true(fits(0.45, c(2, 2)))          # 2:0
  expect_false(fits(0.16, c(2, 2)))         # too small for 2:0
  expect_false(fits(0.06, c(3, 3)))         # less than half of the imbalance of 2:1
  expect_false(fits(0.16, c(1.5, 4.5)))     # the two groups do not share a copy number
  expect_false(fits(0.1, c(2.2, 4.2)))      # ... nor here, although both are within the tolerance of three copies
  expect_true(fits(0.16, c(2.5, 2.9))); expect_false(fits(0.16, c(2.5, 3.1)))
  expect_true(fits(0.1, c(2.2, 4.2), agree = 1))
  expect_false(fits(0.16, c(NA, 3)))
})

test_that("mirror_flags: a clone too small to test gives NA, not FALSE", {
  inp = mir_input(); o = clone_defaults()
  few = mir_members(c("A", "B"))[1:19]
  s = lasco:::mirror_flags(inp, mir_segments(), few, mir_par(), o)
  expect_identical(s$mirror, c(NA, NA, NA))
  expect_true(all(is.na(s$mirror_share)))
  # cells with too few votes do not count; Inf = no test
  o1 = modifyList(o, list(mirror_min_votes = 1e6)); o2 = modifyList(o, list(mirror_min_cells = Inf))
  for (x in list(o1, o2)) expect_identical(at_chr(lasco:::mirror_flags(inp, mir_segments(), mir_members(c("A", "B")), mir_par(), x), "chr2")$mirror, NA)
  # a clone without members
  expect_identical(at_chr(lasco:::mirror_flags(inp, mir_segments(), few[0], mir_par(), o), "chr2")$mirror, NA)
})

test_that("mirror_flags: phase blocks too few to see two groups give NA, not FALSE", {
  inp = mir_input(); o = clone_defaults(); both = mir_members(c("A", "B")); types = mir_cache$type
  # the same votes on longer phase sets of known orientation: 40 Mb of chr2 in one block, and in blocks of 5 Mb
  long_blocks = function(size) {
    x = inp; at = x$atoms[match(x$votes$atom, x$atoms$atom)]
    x$votes = copy(x$votes)[, ps := as.integer(at$start %/% size)]
    x
  }
  for (size in c(5e6, 1e9)) {
    s = lasco:::mirror_flags(long_blocks(size), mir_segments(), both, mir_par(), o)
    x = at_chr(s, "chr2")
    expect_identical(x$mirror, NA, info = format(size))
    expect_true(is.na(x$mirror_share) && is.na(x$mirror_cn))
    tt = attr(s, "tests")[chrom == "chr2"]
    expect_lt(tt$blocks, 10); expect_identical(tt$mirror, NA)
  }
  # the simulated blocks (0.2 Mb) are enough; the limit is an option
  tt = attr(lasco:::mirror_flags(inp, mir_segments(), both, mir_par(), o), "tests")
  expect_true(all(tt$blocks > 10))
  s = lasco:::mirror_flags(inp, mir_segments(), both, mir_par(), modifyList(o, list(mirror_min_blocks = 1e6)))
  expect_identical(s$mirror, c(NA, NA, NA))
  # effective blocks: equal votes count fully, one dominating block as about one
  u = data.table(ci = rep(1:4, each = 12), bi = rep(1:12, 4), nA = 6, nB = 5)
  u[ci == 4 & bi == 1, `:=`(nA = 5001, nB = 5000)]
  f = lasco:::mirror_fractions(u)
  expect_equal(f[ci == 1, blocks], 12, tolerance = 0.05); expect_lt(f[ci == 4, blocks], 1.1)
})

test_that("mirror_flags: balanced segments of a female chrX are not tested: NA", {
  sx = rbind(mir_segments(), data.table(clone = "C1", chrom = "chrX", start = 0, end = 40e6, n_win = 40L, cn = c(2L, 3L), state = c("1:1", "2:1"),
                                        log2 = 0, label = "neutral", ploidy = 2L))
  s = lasco:::mirror_flags(mir_input(), sx, mir_members(c("A", "B")), mir_par(), clone_defaults())
  expect_identical(s[chrom == "chrX", mirror], c(NA, FALSE))
  expect_true(all(is.na(s[chrom == "chrX", mirror_share])))
})

test_that("mirror_flags: haploid chromosomes and empty segment tables", {
  inp = mir_input()
  sx = rbind(mir_segments(), data.table(clone = "C1", chrom = "chrX", start = 0, end = 40e6, n_win = 40L, cn = 1L, state = "1:0", log2 = 0, label = "neutral", ploidy = 1L))
  s = lasco:::mirror_flags(inp, sx, mir_members(c("A", "B")), mir_par(), clone_defaults())
  expect_true(is.na(s[chrom == "chrX", mirror_cn])); expect_false(s[chrom == "chrX", mirror])
  e = lasco:::mirror_flags(inp, mir_segments()[0], mir_members("A"), mir_par(), clone_defaults())
  expect_identical(nrow(e), 0L); expect_true(all(c("mirror_share", "mirror_cn", "mirror") %in% names(e)))
})

test_that("the flag's options are checked", {
  for (x in list(list(mirror_min_cells = 3), list(mirror_min_votes = 0), list(mirror_min_share = 0.6), list(mirror_min_llr = -1), list(mirror_depth_tol = -1),
                 list(mirror_group_tol = -1), list(mirror_min_blocks = -1)))
    expect_error(lasco:::check_clone_opts(x), names(x))
  expect_silent(lasco:::check_clone_opts(list(mirror_min_cells = Inf)))
})
