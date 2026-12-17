# test-clones-disagree.R: tumour mode's disagreement split (split_pass = "disagree") on sim_tum4. Fixtures:
# helper-clones.R.

# ---- sim_tum4: the disagreement split (split_pass = "disagree") ------------------------------------------------------
# sim_tum2's clones plus cloneC (cloneB with chr21 1:0 instead of 2:0, same haplotype: a depth-only difference: a loss
# subclone inside a CN-LOH clone) and cloneD (cloneA with chr21 3:0 instead of 2:1: an LOH gain). At the defaults the
# allele-driven discovery separates cloneD from cloneA but keeps cloneB and cloneC together.

tum4_input = function() clone_cached("clones_tum4_input", function() clone_sim_input(sim_tum4))
tum4_run = function(name, opts = list()) clone_cached(paste0("clones_tum4_", name), function()
  caller_tumour(tum4_input(), opts = opts, verbose = FALSE))
tum4_sing = function(res) merge(res$assignments, sim_truth(sim_tum4), by = "cell")[mult == FALSE]
tum4_chr21 = function(res) {
  a = tum4_sing(res)
  map = a[, .N, by = .(type, clone)][order(-N)][!duplicated(type)]
  map[, state := vapply(clone, function(k) res$segments[clone == k & chrom == "chr21" & start <= 15e6 & end > 15e6, state][1], "")]
  stats::setNames(map$state, map$type)
}

test_that("split_alt_states: one copy apart; depth-only alternatives only next to <= 2 copies", {
  expect_setequal(split_alt_states("2:0")$state, c("1:0", "3:0", "1:1", "2:1"))
  expect_true(all(c("3:0", "4:0") %in% split_alt_states("3:1")$state))
  expect_false("2:1" %in% split_alt_states("3:1")$state)             # same depth step between amplified states, f 0.67 vs 0.75
  expect_false("3:0" %in% split_alt_states("4:0")$state)             # amplicon depth: 4:0 vs 3:0 is not a subclone
  expect_true("2:0" %in% split_alt_states("1:0")$state)
  expect_equal(nrow(split_alt_states("9:9")), 0)
  expect_identical(clone_defaults()$split_pass, FALSE)
})

test_that("split_disagree splits merged clones on the chr21 state they disagree on, not on the shared amplicon", {
  inp = tum4_input()
  cells = inp$cells$cell
  tr = sim_truth(sim_tum4)[mult == FALSE]
  # truth-merged clones: K1 = cloneB + cloneC (chr21 2:0 / 1:0), K2 = cloneA + cloneD (chr21 2:1 / 3:0), N = normal
  grp = c(cloneB = "K1", cloneC = "K1", cloneA = "K2", cloneD = "K2", normal = "N")
  members = tr[, .(cell, clone = grp[type])]
  ref = members[clone == "N", cell]
  vs = split_votes(inp$votes, 0.5, seed = 1); ws = split_win(inp$win, 0.5, seed = 1)
  cd = contrast_data(half_depth_features(clone_input(inp), ws$test, c("arm", "20Mb")), vs$test, inp$atoms, inp$regions, cells)
  prof = clone_profiles(inp$win, inp$votes, inp$atoms, members, ref_cells = ref, cells = cells, rho = inp$null_fit$rho,
                        allelic_chroms = setdiff(unique(inp$regions$chrom), c("chrX", "chrY")), haploid = c("chrX", "chrY"))
  fit = fit_clone_states(prof)
  sg = segment_clone(fit)
  sp = split_disagree(members[clone != "N"], sg[clone != "N"], fit$par, inp, ws$disc, vs$disc, cd, win_test = ws$test,
                      votes_test = vs$test, ref_cells = ref, seed = 1)
  tt = sp$tests
  expect_true(all(c("clone", "region", "state", "alt", "contra", "sep", "p", "differ", "state_a", "state_b", "split", "outcome") %in% names(tt)))
  expect_equal(sort(tt[split == TRUE, clone]), c("K1", "K2"))
  expect_true(all(tt[split == TRUE, chrom] == "chr21"))
  expect_false(any(tt[chrom == "chr8", split]))                     # the shared 3:1 amplicon is never split
  # each split separates the two truth clones (the proposal is made on the discovery halves: part purity >= 0.8, the
  # caller's EM round after the pass reassigns on all molecules) and the re-fitted parts differ on chr21
  m = merge(sp$members, tr[, .(cell, type)], by = "cell")
  pur = m[clone != "N", .(purity = max(table(type)) / .N, type = names(which.max(table(type)))), by = clone]
  expect_equal(nrow(pur), 4)
  expect_true(all(pur$purity >= 0.8))
  expect_setequal(pur$type, c("cloneA", "cloneB", "cloneC", "cloneD"))
  expect_true(all(tt[split == TRUE, state_a != state_b]))
  expect_setequal(c(tt[clone == "K1" & split == TRUE, c(state_a, state_b)]), c("2:0", "1:0"))
  # ranked by contradiction: the applied candidates are the clones' most contradicted segments
  expect_true(all(tt[split == TRUE, rank] <= 2))
})

test_that("caller_tumour(split_pass = \"disagree\") separates the chr21 subclones of sim_tum4; the default is unchanged", {
  r0 = tum4_run("default")
  r1 = tum4_run("disagree", list(split_pass = "disagree"))
  # the default: cloneB and cloneC (depth-only chr21 difference) share a clone, no split pass ran
  s0 = tum4_sing(r0)
  expect_lt(clone_ari(s0$clone, s0$type), 0.9)
  expect_null(r0$null_fit$clones$split_tests)
  r0f = tum4_run("false", list(split_pass = FALSE))
  for (nm in c("assignments", "segments", "calls", "clones", "thresholds", "null_fit")) expect_identical(r0f[[nm]], r0[[nm]])
  # disagreement split: both pairs separate, with their chr21 states
  s1 = tum4_sing(r1)
  expect_gte(clone_ari(s1$clone, s1$type), 0.9)
  st = tum4_chr21(r1)
  expect_equal(unname(st[c("cloneA", "cloneB", "cloneC", "cloneD")]), c("2:1", "2:0", "1:0", "3:0"))
  expect_equal(length(unique(s1[, .N, by = .(type, clone)][order(-N)][!duplicated(type), clone])), 5)
  tt = r1$null_fit$clones$split_tests
  expect_true(any(tt$split))
  expect_true(all(tt[split == TRUE, chrom] == "chr21"))
  expect_true(all(tt[split == TRUE, separate] %in% TRUE))
  # the doublet-like rate does not rise
  expect_lte(mean(r1$assignments$doublet_like), mean(r0$assignments$doublet_like) + 0.02)
  check_segments(r1$segments)
  check_calls(r1$calls)
  check_thresholds(r1$thresholds)
})
