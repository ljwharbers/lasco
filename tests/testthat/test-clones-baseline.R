# test-clones-baseline.R: the clone baseline (ploidy) fit and sim_tri (near-triploid), cell state scores, the RNG
# state, input validation and doublet bookkeeping of tumour mode. Fixtures: helper-clones.R.

# ---- clone baseline (ploidy) fit: fit_clone_states(baseline = "fit"), the baseline grid, sim_tri ------------------

# fake clone profile with a clone baseline B: windows of 1 Mb on chr1-chr4 (40 each), log2 = c log2(cn / B) + noise
# (the profile is centred on its median window, whose copy number is B), votes Binomial(n_hap, 0.5 + a (f - 0.5))
fake_profile_b = function(states, B, clone = "K1", c_ = 0.8, a_ = 0.9, sd = 0.05, n_hap = 400, seed = 1) {
  set.seed(seed)
  n = length(states)
  w = data.table(chrom = rep(paste0("chr", 1:4), each = 40)[seq_len(n)], start = rep((0:39) * 1e6, 4)[seq_len(n)])
  w[, end := start + 1e6]
  w[, window := paste0(chrom, ":", format(start, scientific = FALSE, trim = TRUE))]
  nA_ = as.integer(sub(":.*", "", states)); nB_ = as.integer(sub(".*:", "", states))
  cn = nA_ + nB_; fs = ifelse(cn > 0, nA_ / cn, 0.5)
  w[, `:=`(clone = clone, ploidy = 2L, base = 2L, n_cells = 100L, log2 = c_ * log2(pmax(cn, 0.2) / B) + rnorm(.N, 0, sd),
           log2_se = sd)]
  x = rbinom(n, n_hap, 0.5 + a_ * (fs - 0.5))
  w[, `:=`(nA = x, n_hap = n_hap)]
  w[, `:=`(nB = n_hap - nA, f = nA / n_hap, f_se = sqrt(0.25 / n_hap), n_blocks = 20, ref = "median", size = 1e6)]
  w[]
}
# near-triploid genome: baseline 2:1, with 2:2, 1:1, 2:0, 3:0 and 4:0 stretches (median window: 3 copies)
tri_states = function() {
  s = rep("2:1", 160)
  s[11:30] = "2:2"          # chr1 10-30 Mb
  s[40 + 1:15] = "1:1"      # chr2 0-15 Mb
  s[40 + 26:40] = "2:0"     # chr2 25-40 Mb
  s[80 + 1:20] = "3:0"      # chr3 0-20 Mb
  s[120 + 31:40] = "4:0"    # chr4 30-40 Mb
  s
}
seg_at = function(seg, ch, pos) seg[chrom == ch & start <= pos & end > pos]

test_that("cn_grid(baseline): every allelic state up to max_cn, prior centred on the baseline and normalised; diploid labels", {
  g = cn_grid(7, baseline = 3)
  expect_true(all(c("1:1", "2:1", "2:2", "3:0", "3:3", "4:2", "5:0") %in% g$state))
  expect_true(all(g$nA >= g$nB & g$cn <= 7))
  expect_equal(sum(exp(g$prior)), 1, tolerance = 1e-9)
  expect_equal(g$state[1], "1:1")
  expect_equal(g[state == "2:1", prior], max(g$prior))
  # labels stay relative to the diploid normal
  expect_equal(g[state == "1:1", label], "neutral")
  expect_equal(g[state == "2:1", label], "gain")
  expect_equal(g[state == "3:0", label], "gain_as")
  expect_equal(g[state == "2:0", label], "cnloh")
  expect_equal(g[state == "3:3", label], "amp")
  # the diploid grid is unchanged, and state_label() gives its labels
  g2 = cn_grid()
  expect_equal(g2$label, state_label(g2$nA, g2$nB, 2L))
  # baseline_grid() drops the near-balanced imbalanced states
  bg = lasco:::baseline_grid(4)
  expect_false(any(c("4:3", "5:4") %in% bg$state))
  expect_true(all(c("3:2", "2:2", "3:1") %in% bg$state))
})

test_that("fit_clone_states(baseline = \"fit\") finds the baseline of a near-triploid clone and its absolute states", {
  p = fake_profile_b(tri_states(), B = 3)
  fit = fit_clone_states(p, baseline = "fit")
  expect_equal(fit$par$base, 3)
  expect_equal(fit$baseline_sample, 3)
  expect_lte(abs(fit$par$c - 0.8), 0.15)
  seg = segment_clone(fit)
  check_segments(seg)
  expect_equal(seg_at(seg, "chr1", 5e6)$state, "2:1")
  expect_equal(seg_at(seg, "chr1", 20e6)$state, "2:2")
  expect_equal(seg_at(seg, "chr2", 7e6)$state, "1:1")
  expect_equal(seg_at(seg, "chr2", 32e6)$state, "2:0")
  expect_equal(seg_at(seg, "chr3", 10e6)$state, "3:0")
  expect_equal(seg_at(seg, "chr4", 35e6)$state, "4:0")
  # labels relative to the diploid normal: the 2:1 baseline is a gain, the 1:1 stretch is neutral
  expect_equal(seg_at(seg, "chr1", 5e6)$label, "gain")
  expect_equal(seg_at(seg, "chr2", 7e6)$label, "neutral")
  # the diploid fit of the same profile compresses the scale (the 0.1.x behaviour this replaces)
  seg2 = segment_clone(fit_clone_states(p, baseline = 2))
  expect_false(identical(seg_at(seg2, "chr1", 20e6)$state, "2:2") && identical(seg_at(seg2, "chr3", 10e6)$state, "3:0"))
})

test_that("fit_clone_states(baseline = \"fit\") keeps a diploid clone at 2, identical to the diploid fit", {
  p = fake_clone_profile(fake_states(), c_ = 0.8, a_ = 0.85)
  f2 = fit_clone_states(p)
  ff = fit_clone_states(p, baseline = "fit")
  expect_equal(ff$par$base, 2)
  expect_equal(ff$par[, .(c, a, rho, loglik)], f2$par[, .(c, a, rho, loglik)])
  expect_equal(ff$ll, f2$ll)
  expect_equal(segment_clone(ff), segment_clone(f2))
})

test_that("a whole-genome doubling of a diploid profile resolves to the smaller baseline", {
  # every state doubled (1:1 -> 2:2, 2:1 -> 4:2, ...) with log2 = c log2(cn / 4): the same data as the diploid profile
  s = fake_states()
  d = function(x) paste0(2L * as.integer(sub(":.*", "", x)), ":", 2L * as.integer(sub(".*:", "", x)))
  p4 = fake_profile_b(d(s)[seq_len(120)], B = 4, a_ = 0.85)
  fit = fit_clone_states(p4, baseline = "fit")
  expect_equal(fit$par$base, 2)
})

test_that("fit_clone_states(baseline = <number>) fixes the baseline; bad values stop", {
  p = fake_profile_b(tri_states(), B = 3)
  fit = fit_clone_states(p, baseline = 3)
  expect_equal(fit$par$base, 3)
  expect_null(fit$baseline_scan)
  expect_equal(seg_at(segment_clone(fit), "chr3", 10e6)$state, "3:0")
  expect_error(fit_clone_states(p, baseline = "auto"), "baseline")
  expect_error(fit_clone_states(p, baseline = -1), "baseline")
})

test_that("check_clone_opts: ploidy is \"fit\" (default) or a number in [1, 8]; ploidy_tol finite >= 0", {
  expect_identical(check_clone_opts(list())$ploidy, "fit")
  expect_equal(check_clone_opts(list(ploidy = 2))$ploidy, 2)
  expect_identical(check_clone_opts(list(ploidy = 3L))$ploidy, 3)
  for (bad in list("auto", "Fit", "fitted", "", 0, 0.5, 9, -2, NA, NA_real_, Inf, c(2, 3), TRUE, list(2)))
    expect_error(check_clone_opts(list(ploidy = bad)), "ploidy", info = paste(format(bad), collapse = " "))
  expect_error(check_clone_opts(list(ploidy_tol = -1)), "ploidy_tol")
  expect_error(check_clone_opts(list(ploidy_tol = NA_real_)), "ploidy_tol")
  expect_error(check_clone_opts(list(ploidy_tol = Inf)), "ploidy_tol")
  expect_error(check_clone_opts(list(ploidy_tol = c(0.01, 0.02))), "ploidy_tol")
  expect_equal(check_clone_opts(list(ploidy_tol = 0))$ploidy_tol, 0)
})

test_that("a config file's tumour: ploidy number reaches caller_tumour as that number", {
  # block_params() coerces a value to the type of its default ("fit", a string): `ploidy: 2` arrives as "2"
  o = lasco:::block_params(list(ploidy = 2L), clone_defaults(), "tumour")
  expect_identical(o$ploidy, "2")
  expect_identical(check_clone_opts(o)$ploidy, 2)
  expect_identical(check_clone_opts(lasco:::block_params(list(ploidy = 3.5), clone_defaults(), "tumour"))$ploidy, 3.5)
  expect_identical(check_clone_opts(lasco:::block_params(list(ploidy = "fit"), clone_defaults(), "tumour"))$ploidy, "fit")
  tf = tempfile(fileext = ".yaml")
  writeLines(c("tumour:", "  ploidy: 2", "  ploidy_tol: 0.02"), tf)
  pf = caller_params(tf)
  expect_identical(check_clone_opts(pf$tumour)$ploidy, 2)
  expect_equal(check_clone_opts(pf$tumour)$ploidy_tol, 0.02)
  unlink(tf)
})

test_that("contrast_floor_note names the clones whose depth contrast is at the lower bound of its grid", {
  note = lasco:::contrast_floor_note
  # a near-triploid profile fitted at the diploid baseline: compressed scale, c at its floor 0.6
  p = fake_profile_b(tri_states(), B = 3)
  f2 = fit_clone_states(p, baseline = 2)
  expect_equal(f2$contrast_floor, 0.6)
  expect_equal(f2$par$c, 0.6)
  n2 = note(f2$par, f2$contrast_floor)
  expect_length(n2, 1)
  expect_match(n2, "lower bound of its grid \\(c = 0.6\\): K1 \\(baseline 2\\)")
  expect_match(n2, "off by one copy")
  # the same profile with the baseline fitted: c away from the floor, no note
  ff = fit_clone_states(p, baseline = "fit")
  expect_gt(ff$par$c, ff$contrast_floor)
  expect_length(note(ff$par, ff$contrast_floor), 0)
  # several clones, the normal clone N0 (c = a median, not fitted) is never named, the floor of a custom grid is used
  par = data.table(clone = c("C1", "C2", "C3", "N0"), c = c(0.6, 0.75, 0.6, 0.6), base = c(3, 2, 2, 2))
  expect_match(note(par, 0.6), "C1 \\(baseline 3\\), C3 \\(baseline 2\\);")
  expect_false(grepl("N0", note(par, 0.6)))
  expect_length(note(par, 0.5), 0)
  expect_match(note(par[, .(clone, c)], 0.75), "C2 \\(baseline 2\\)")   # no base column: diploid
  expect_length(note(par, NULL), 0)
  # the caller adds the note: none on sim_tum2 (every clone's c above 0.6)
  expect_true(all(tum2_result()$clones[clone != "N0", c] > 0.6))
  expect_false(any(grepl("lower bound of its grid", tum2_result()$notes)))
})

test_that("caller_tumour on normal tissue (only the normal clone N0): no empty baseline note", {
  rn = clone_cached("clones_norm_result_fit", function() caller_tumour(norm_input(), verbose = FALSE))
  expect_true(all(rn$clones$baseline == 2))
  expect_false(any(grepl("^clone baselines", rn$notes)))
  expect_false(any(grepl("lower bound of its grid", rn$notes)))
})

test_that("fit_clone_states(baseline = \"fit\"): without allele votes a clone keeps the diploid baseline; a chromosome without votes", {
  # no votes at all: no allelic information on the scale, the attenuation stays at its floor, baseline 2
  p = fake_profile_b(tri_states(), B = 3)
  pn = copy(p)[, `:=`(nA = 0L, nB = 0L, n_hap = 0L, f = NA_real_, f_se = NA_real_)]
  fn = fit_clone_states(pn, baseline = "fit")
  expect_equal(fn$par$base, 2)
  expect_equal(fn$par$a, 0.6)
  expect_equal(fn$baseline_sample, 2)
  # votes on chr1-chr3 only: the baseline comes from them (3); chr4 (no votes) is fitted on depth alone
  pv = copy(p)[chrom == "chr4", `:=`(nA = 0L, nB = 0L, n_hap = 0L, f = NA_real_, f_se = NA_real_)]
  fv = fit_clone_states(pv, baseline = "fit")
  expect_equal(fv$par$base, 3)
  sv = segment_clone(fv)
  check_segments(sv)
  expect_equal(seg_at(sv, "chr3", 10e6)$state, "3:0")
})

test_that("caller_tumour on a diploid tumour: ploidy \"fit\" and ploidy = 2 give identical results", {
  # every clone of sim_tum2 fits baseline 2, so the default run must be the ploidy = 2 run (the diploid code path of
  # 0.1.x): clone states, assignments and calls bit for bit
  r0 = tum2_result()
  expect_true(all(r0$clones$baseline == 2))
  r2 = clone_cached("clones_tum2_ploidy2", function() caller_tumour(tum2_input(), opts = list(ploidy = 2), verbose = FALSE))
  for (nm in c("clones", "segments", "assignments", "calls", "events", "profiles", "thresholds"))
    expect_identical(r2[[nm]], r0[[nm]], info = nm)
  expect_identical(setdiff(r0$notes, r2$notes), grep("^clone baselines", r0$notes, value = TRUE))
  expect_identical(setdiff(r2$notes, r0$notes), character())
})

# ---- sim_tri: a near-triploid tumour with normal cells --------------------------------------------------------------
# One tumour clone whose genome is near-triploid (median 3 copies: 2:1 on chr1, chr2, chr22 and chr8 0-15 Mb), with
# 2:2 (chr3), 1:1 (chr4), 2:0 (chr5), 4:0 (chr8 15 Mb-end) and 3:0 (chr21) stretches; 30 % normal cells. Male.
sim_tri_events = function() {
  data.table(chrom = c("chr1", "chr2", "chr3", "chr5", "chr8", "chr8", "chr21", "chr22"),
             start = c(0, 0, 0, 0, 0, 15e6, 0, 0), end = c(NA, NA, NA, NA, 15e6, NA, NA, NA),
             cnA = c(2L, 2L, 2L, 2L, 2L, 4L, 3L, 2L), cnB = c(1L, 1L, 2L, 0L, 1L, 0L, 0L, 1L), type = "tri")
}
lazy_cached("sim_tri", function() simulate_scn(
  n_cells = 240, sex = "male",
  genome = sim_genome(c(chr1 = 60e6, chr2 = 40e6, chr3 = 40e6, chr4 = 40e6, chr5 = 40e6, chr8 = 30e6, chr21 = 20e6,
                        chr22 = 20e6, chrX = 40e6)),
  cell_types = c(normal = 0.3, tri = 0.7), depth = c(meanlog = log(8000), sdlog = 0.35), events = sim_tri_events(),
  multiplet_rate = 0.03, phase_block_mean = 2e5, block_flip_prob = 0.5, seed = 1))

test_that("caller_tumour on a near-triploid tumour: baseline 3, absolute states, diploid labels, the normal clone at 2", {
  inp = clone_cached("clones_tri_input", function() clone_sim_input(sim_tri))
  res = clone_cached("clones_tri_result", function() caller_tumour(inp, verbose = FALSE))
  tr = sim_truth(sim_tri)
  a = merge(res$assignments, tr, by = "cell")[mult == FALSE]
  map = a[, .N, by = .(clone, type)][order(-N)][!duplicated(clone)]
  kt = map[type == "tri", clone][1]
  expect_false(is.na(kt))
  expect_equal(res$clones[clone == kt, baseline], 3)
  expect_lte(abs(res$clones[clone == kt, ploidy] - 2.9), 0.3)
  sg = res$segments
  expect_equal(seg_at(sg[clone == kt], "chr1", 30e6)$state, "2:1")
  expect_equal(seg_at(sg[clone == kt], "chr3", 20e6)$state, "2:2")
  expect_equal(seg_at(sg[clone == kt], "chr4", 20e6)$state, "1:1")
  expect_equal(seg_at(sg[clone == kt], "chr5", 20e6)$state, "2:0")
  expect_equal(seg_at(sg[clone == kt], "chr21", 10e6)$state, "3:0")
  expect_equal(seg_at(sg[clone == kt], "chr8", 25e6)$state, "4:0")
  expect_equal(seg_at(sg[clone == kt], "chr4", 20e6)$label, "neutral")
  expect_equal(seg_at(sg[clone == kt], "chr1", 30e6)$label, "gain")
  # the normal cells: a clone at the diploid baseline with only neutral segments
  kn = map[type == "normal", clone][1]
  expect_equal(res$clones[clone == kn, baseline], 2)
  expect_true(all(sg[clone == kn, label] == "neutral"))
  expect_gte(a[, mean(map$type[match(clone, map$clone)] == type)], 0.9)
  # per-cell calls: the clone's diploid events are confirmed in its cells (chr21 3:0, chr5 2:0)
  cc = res$calls[level == "cell" & cell %in% a[type == "tri", cell]]
  expect_gt(cc[chrom == "chr21", mean(called)], 0.7)
  # ... and so are the depth-led events: the null rows of the confirmation are centred on the baseline of their own
  # cell's clone (2 for the reference pool), not on that of the hypothesis clone (with the clone's baseline 3 a diploid
  # null cell looks like a one-copy gain, and 2:2 on chr3 was confirmed in < 1 % of the cells)
  expect_gt(cc[chrom == "chr3", mean(called)], 0.9)
  expect_gt(cc[chrom == "chr8" & state == "gain", mean(called)], 0.8)
  expect_gt(cc[chrom == "chr22", mean(called)], 0.8)
  # male chrX: one copy in both clones, neutral (relative to one copy) at either baseline
  expect_equal(seg_at(sg[clone == kt], "chrX", 20e6)$state, "1:0")
  expect_equal(seg_at(sg[clone == kt], "chrX", 20e6)$label, "neutral")
  expect_equal(seg_at(sg[clone == kn], "chrX", 20e6)$state, "1:0")
  expect_true(any(grepl("clone baselines", res$notes)))
  expect_false(any(grepl("lower bound of its grid", res$notes)))
  check_segments(sg)
  check_calls(res$calls)
})

test_that("caller_tumour names a clone whose depth contrast is at the grid floor: sim_tri at the diploid baseline", {
  # the near-triploid clone fitted at baseline 2 (compressed scale): c at 0.6, named in the run notes; N0 never
  inp = clone_cached("clones_tri_input", function() clone_sim_input(sim_tri))
  r2 = clone_cached("clones_tri_ploidy2", function() caller_tumour(inp, opts = list(ploidy = 2), verbose = FALSE))
  expect_true(all(r2$clones$baseline == 2))
  kt = r2$clones[clone != "N0"][which.max(n_cells), clone]
  expect_equal(r2$clones[clone == kt, c], 0.6)
  nt = grep("lower bound of its grid", r2$notes, value = TRUE)
  expect_length(nt, 1)
  expect_match(nt, paste0(kt, " \\(baseline 2\\)"))
  expect_false(grepl("N0", nt))
  # no list of baselines with ploidy = 2
  expect_false(any(grepl("^clone baselines", r2$notes)))
})

test_that("caller_tumour resumed from a checkpoint continues with the baseline candidates of the run that wrote it", {
  # sim_tri: the global round narrows the candidate baselines of ploidy "fit"; the later fits of a resumed run must
  # start from the narrowed set, as those of the run that wrote the checkpoint did (the candidates passed to every
  # fit are recorded)
  inp = clone_cached("clones_tri_input", function() clone_sim_input(sim_tri))
  ck = tempfile(fileext = ".rds")
  on.exit(unlink(ck), add = TRUE)
  seen = list()
  real_fit = fit_states_opts
  run = function() {
    seen <<- list()
    local_mocked_bindings(fit_states_opts = function(profile, grid, opts, baselines = eval(formals(fit_clone_states)$baselines)) {
      seen[[length(seen) + 1L]] <<- baselines
      real_fit(profile, grid, opts, baselines)
    })
    list(res = caller_tumour(inp, opts = list(checkpoint = ck), verbose = FALSE), seen = seen)
  }
  fresh = run()
  expect_true(file.exists(ck))
  resumed = run()
  n = length(resumed$seen)
  expect_gt(length(fresh$seen), n)                                   # the global round's fits are not re-run
  expect_identical(resumed$seen, utils::tail(fresh$seen, n))
  expect_lt(length(resumed$seen[[1]]), length(fresh$seen[[1]]))     # the narrowed set
  expect_identical(resumed$res, fresh$res)
  # a checkpoint written without the candidates (and notes): rebuilt from the global round's fit, the same fits
  x = readRDS(ck); x$b_cand = NULL; x$notes = NULL; saveRDS(x, ck)
  old = run()
  expect_identical(old$seen, resumed$seen)
  expect_identical(old$res[setdiff(names(old$res), "notes")], fresh$res[setdiff(names(fresh$res), "notes")])
})

test_that("confirmation null rows carry their own clone's baseline and contrast; cell_state_scores centres on them", {
  # two tumour clones at baseline 3 with different c, and the normal clone
  par = data.table(clone = c("C1", "C2", "N0"), c = c(0.9, 0.7, 0.8), a = c(0.95, 0.9, 1), base = c(3, 3, 2))
  asg = data.table(cell = c("a1", "a2", "b1", "n1", "u1"), clone = c("C1", "C1", "C2", "N0", "C9"))
  members = asg[clone != "C9"]
  regs = data.table(region = c("r1", "rx"), chrom = c("chr1", "chrX"))
  rows = lasco:::confirm_null_rows(asg$cell, regs, asg, members, par, c("C1", "C2"), matched = TRUE, haploid = "chrX")
  expect_setequal(unique(rows$region), "r1")              # haploid chromosomes left out
  expect_false("u1" %in% rows$cell)                       # a cell whose clone has no members
  expect_equal(nrow(rows), 4 * 2)                         # 4 cells x 2 event clones
  b1 = rows[cell == "b1" & oclone == "C1"]                # a C2 cell under C1's hypothesis
  expect_equal(b1[, .(c, a, base_b, c_own, cn)], data.table(c = 0.9, a = 0.95, base_b = 3, c_own = 0.7, cn = 3L))
  n1 = rows[cell == "n1" & oclone == "C2"]
  expect_equal(n1[, .(c, base_b, c_own)], data.table(c = 0.7, base_b = 2, c_own = 0.8))
  g = lasco:::confirm_null_rows(asg$cell, regs, asg, members, par, c("C1", "C2"), matched = FALSE, haploid = "chrX")
  expect_equal(nrow(g), 4 * 4)                            # 4 cells x 4 generic states
  expect_true(all(g$c == 0.8))                            # the median c
  expect_equal(unique(g[cell == "a1", .(base_b, c_own, oclone)]), data.table(base_b = 3, c_own = 0.9, oclone = "C1"))
  # cell_state_scores: the neutral of a null row sits at c_own log2(2 / B), its hypothesis uses the row's c
  inp = clone_input(tum2_input()); r0 = tum2_result()
  m = r0$assignments[confident == TRUE, .(cell, clone)]
  k = m[, .N, by = clone][order(-N), clone][1]
  reg = inp$regions[class == "chrom" & chrom == "chr1"][1]
  cc = m[clone == k, cell][1:5]
  rr = data.table(cell = cc, region = reg$region, cn = 3L, ploidy = 2L, f_state = 2 / 3, c = 0.75, a = 0.9, oclone = k,
                  base_b = 3, c_own = c(0.9, 0.9, 0.6, NA, 0.75))
  sc = lasco:::cell_state_scores(inp, reg, rr, m, inp$tpar, inp$rho, caller_defaults())
  sc = sc[match(cc, cell)]
  expect_equal(sc$shift0_, c(0.9, 0.9, 0.6, 0.75, 0.75) * log2(2 / 3))
  # without c_own the row's own c is the cell's (the cells of the hypothesis clone)
  sc2 = lasco:::cell_state_scores(inp, reg, rr[, !"c_own"], m, inp$tpar, inp$rho, caller_defaults())
  expect_equal(sc2$shift0_, rep(0.75 * log2(2 / 3), 5))
})

test_that("cell_state_scores: the neutral of a haploid row is one copy (male chrX without a reference pool)", {
  inp = clone_input(tum2_input()); r0 = tum2_result()
  m = r0$assignments[confident == TRUE, .(cell, clone)]
  reg = inp$regions[class == "chrom" & chrom == "chrX"][1]
  n0 = m[clone == "N0", cell]
  # the premise: without a reference pool a male cell's chrX depth is relative to its autosomal median (one copy of
  # two, log2 ~ -1), so the neutral 1:0 of a haploid row sits at c log2(1 / B)
  rf = region_features(inp, reg, cells = n0)
  expect_lt(stats::median(rf$log2ratio), -0.7)
  k = m[clone != "N0", .N, by = clone][order(-N), clone][1]
  cc = m[clone == k, cell][1:4]
  rr = data.table(cell = cc, region = reg$region, cn = 2L, ploidy = 1L, f_state = 1, c = 0.8, a = 0.9, oclone = k,
                  base_b = c(2, 2, 3, 3))
  sc = lasco:::cell_state_scores(inp, reg, rr, m, inp$tpar, inp$rho, caller_defaults())[match(cc, cell)]
  expect_equal(sc$shift0_, 0.8 * log2(1 / c(2, 2, 3, 3)))
  # a haploid 2:0 sits one copy above the neutral (it scored 0 when the neutral was taken at 2 copies)
  expect_equal(unique(sc[, signif(c * log2(pmax(cn, 0.2) / base_) - shift0_, 6)]), signif(0.8, 6))
  # relative to a reference pool the neutral is c log2(2 / B) on haploid rows too
  sr = lasco:::cell_state_scores(inp, reg, rr, m, inp$tpar, inp$rho, caller_defaults(), ref_cells = n0)[match(cc, cell)]
  expect_equal(sr$shift0_, 0.8 * log2(2 / c(2, 2, 3, 3)))
  # diploid rows are unchanged: c log2(2 / B) with or without the pool
  ra = copy(rr)[, `:=`(region = inp$regions[class == "chrom" & chrom == "chr1"][1]$region, ploidy = 2L, cn = 3L, f_state = 2 / 3)]
  sa = lasco:::cell_state_scores(inp, inp$regions[class == "chrom" & chrom == "chr1"][1], ra, m, inp$tpar, inp$rho,
                                      caller_defaults())[match(cc, cell)]
  expect_equal(sa$shift0_, 0.8 * log2(2 / c(2, 2, 3, 3)))
})

test_that("a reference pool of any size is a pool: cell_state_scores and assign_cells with fewer than 10 pool cells", {
  # the caller's pool (st$ref) has at least min_ref cells or none, and its clone profiles are pool-relative exactly
  # then: with a user min_ref below 10 the scores and the assignment are pool-relative as well
  inp = clone_input(tum2_input()); r0 = tum2_result()
  m = r0$assignments[confident == TRUE, .(cell, clone)]
  reg = inp$regions[class == "chrom" & chrom == "chrX"][1]
  n6 = m[clone == "N0", cell][1:6]
  k = m[clone != "N0", .N, by = clone][order(-N), clone][1]
  cc = m[clone == k, cell][1:4]
  rr = data.table(cell = cc, region = reg$region, cn = 2L, ploidy = 1L, f_state = 1, c = 0.8, a = 0.9, oclone = k,
                  base_b = c(2, 2, 3, 3))
  s6 = lasco:::cell_state_scores(inp, reg, rr, m, inp$tpar, inp$rho, caller_defaults(), ref_cells = n6)[match(cc, cell)]
  expect_equal(s6$shift0_, 0.8 * log2(2 / c(2, 2, 3, 3)))
  # the depth is relative to the 6 cells' mean
  rf = region_features(inp, reg, cells = c(cc, n6))
  expect_equal(s6$log2ratio, rf[match(cc, cell), log2ratio] - mean(rf[cell %in% n6, log2ratio], na.rm = TRUE))
  # assign_cells: the 6-cell pool centres the depth (it was ignored below 10 cells)
  sg = r0$segments
  pieces = segment_pieces(sg, inp$regions)
  fp = list(features = region_features(inp, pieces), pieces = pieces, votes = inp$votes, atoms = inp$atoms, cells = inp$cells$cell)
  par = r0$null_fit$clones$par
  a0 = assign_cells(fp, m, sg, inp$tpar, inp$rho, par = par)
  a6 = assign_cells(fp, m, sg, inp$tpar, inp$rho, par = par, ref_cells = n6)
  expect_false(isTRUE(all.equal(attr(a6, "ll"), attr(a0, "ll"))))
  # ... as a pool-centred feature table without the pool argument would at baseline 2 on diploid pieces
  fc = copy(fp$features)
  fc[fc[cell %in% n6, .(rmean = mean(log2ratio, na.rm = TRUE)), by = region], log2ratio := log2ratio - i.rmean, on = "region"]
  auto = !pieces$chrom %in% c("chrX", "chrY")
  fpa = fp; fpa$pieces = pieces[auto]; fpa$features = fp$features[region %in% pieces$region[auto]]
  fca = fpa; fca$features = fc[region %in% pieces$region[auto]]
  par2 = copy(as.data.table(par))[, base := 2]
  expect_equal(attr(assign_cells(fpa, m, sg, inp$tpar, inp$rho, par = par2, ref_cells = n6), "ll"),
               attr(assign_cells(fca, m, sg, inp$tpar, inp$rho, par = par2), "ll"))
})

test_that("assign_cells: a piece without a state of a clone is taken at the clone's baseline", {
  inp = clone_input(tum2_input()); r0 = tum2_result()
  sg = copy(r0$segments); par = copy(r0$null_fit$clones$par)
  k = r0$clones[normal == FALSE & doublet == FALSE][order(-n_members), clone][1]
  par[clone == k, base := 4]
  # clone k without its chr2 segment(s) vs the same with a balanced 4-copy state (2:2, f 0.5) there
  sg_full = rbind(sg[!(clone == k & chrom == "chr2")],
                  sg[clone == k & chrom == "chr2"][, `:=`(state = "2:2", cn = 4L, label = "amp")])
  sg_miss = sg[!(clone == k & chrom == "chr2")]
  pieces = segment_pieces(sg_full, inp$regions)
  fp = list(features = region_features(inp, pieces), pieces = pieces, votes = inp$votes, atoms = inp$atoms, cells = inp$cells$cell)
  m = r0$assignments[confident == TRUE, .(cell, clone)]
  a_full = assign_cells(fp, m, sg_full, inp$tpar, inp$rho, par = par, params = caller_defaults())
  a_miss = assign_cells(fp, m, sg_miss, inp$tpar, inp$rho, par = par, params = caller_defaults())
  expect_true(any(grepl(k, colnames(attr(a_full, "ll")), fixed = TRUE)))
  expect_equal(attr(a_miss, "ll"), attr(a_full, "ll"))
  # at the diploid baseline a missing piece is 1:1, as before
  par[clone == k, base := 2]
  sg_11 = rbind(sg[!(clone == k & chrom == "chr2")], sg[clone == k & chrom == "chr2"][, `:=`(state = "1:1", cn = 2L, label = "neutral")])
  expect_equal(attr(assign_cells(fp, m, sg_miss, inp$tpar, inp$rho, par = par, params = caller_defaults()), "ll"),
               attr(assign_cells(fp, m, sg_11, inp$tpar, inp$rho, par = par, params = caller_defaults()), "ll"))
})

test_that("baseline candidates are narrowed only after a fit with an informative clone, never after the provisional fit", {
  full = c(1.5, 2, 2.5, 3, 3.25, 3.5, 4, 4.5, 5)
  nxt = lasco:::next_baselines
  # a near-triploid profile: informative, sample baseline 3
  p = fake_profile_b(tri_states(), B = 3)
  ff = fit_clone_states(p, baseline = "fit", baselines = full)
  expect_true(ff$baseline_informative)
  expect_equal(nxt(full, ff), c(2, 2.75, 3, 3.25))
  expect_equal(nxt(full, ff, provisional = TRUE), full)
  expect_equal(nxt(c(2, 2.75, 3, 3.25), ff), c(2, 2.75, 3, 3.25))      # once narrowed, kept
  # no votes: no clone informative, the sample baseline is the default 2 and must not narrow the candidates to 1.75-2.25
  pn = copy(p)[, `:=`(nA = 0L, nB = 0L, n_hap = 0L, f = NA_real_, f_se = NA_real_)]
  fn = fit_clone_states(pn, baseline = "fit", baselines = full)
  expect_false(fn$baseline_informative)
  expect_equal(fn$baseline_sample, 2)
  expect_equal(nxt(full, fn), full)
  # a fixed baseline: no scan, nothing to narrow
  f3 = fit_clone_states(p, baseline = 3)
  expect_null(f3$baseline_informative)
  expect_equal(nxt(full, f3), full)
  # an informative fit at baseline 2: narrowed around 2
  fd = fit_clone_states(fake_clone_profile(fake_states(), c_ = 0.8, a_ = 0.85), baseline = "fit", baselines = full)
  expect_true(fd$baseline_informative)
  expect_equal(nxt(full, fd), c(1.75, 2, 2.25))
})


# ---- RNG state, input validation, doublet bookkeeping ------------------------------------------------------------

test_that("the seeded clone functions leave the caller's RNG state as they found it", {
  inp = tum2_input()
  cells = inp$cells$cell
  same_rng = function(expr, what) {
    set.seed(42)
    s0 = .Random.seed
    force(expr)
    expect_identical(.Random.seed, s0, info = what)
  }
  same_rng(split_votes(inp$votes, 0.5, seed = 3), "split_votes")
  same_rng(split_win(inp$win, 0.5, seed = 3), "split_win")
  set.seed(1)
  X = matrix(stats::rnorm(120 * 6), 120, dimnames = list(paste0("c", 1:120), NULL))
  X[1:60, 1] = X[1:60, 1] + 4
  same_rng(dc <- discover_clones(X, n_pc = 3, k = 5, max_leaves = 4, min_size = 10, seed = 3), "discover_clones")
  fv = fake_block_votes(rep(c(0.5, 0.8), each = 60), n = 20)
  cd = fake_cdata(fv$nA, fv$nB, rep(1L, 6), "r1")
  same_rng(merge_clones(NULL, NULL, NULL, NULL, dc$leaves, dc$smooth, n_perm = 5, cdata = cd, cells = cd$cells), "merge_clones")
  m = data.table(cell = cells[1:40], clone = rep(c("K1", "K2"), each = 20))
  same_rng(clone_profiles(inp$win, inp$votes, inp$atoms, m, seed = 3, cells = cells), "clone_profiles")
  lf = inp$features[cell %in% cells[1:80]]
  same_rng(tumour_null_fit(lf, select = TRUE, n_iter = 2), "tumour_null_fit")
  cdt = contrast_data(inp$features, inp$votes, inp$atoms, inp$regions, cells)
  nfr = stats::setNames(inp$cells$n_frag, cells)
  same_rng(discover_within(clone_input(inp), cells[1:100], inp$votes, inp$features, cdt, nfr,
                           opts = modifyList(clone_defaults(), list(min_size = 10, n_perm = 5)), seed = 3), "discover_within")
})

test_that("the caller and split_disagree() fit and segment clone states through one helper that honours the options", {
  p = fake_profile_b(tri_states(), B = 3)
  o = modifyList(clone_defaults(), list(ploidy = 3, p_switch = 1e-4, min_win = 2, gain_support = 0, max_contra = Inf))
  f = lasco:::fit_states_opts(p, cn_grid(), o)
  expect_identical(f, fit_clone_states(p, cn_grid(), p_switch = 1e-4, min_win = 2, baseline = 3, ploidy_tol = o$ploidy_tol))
  expect_equal(unique(f$par$base), 3)
  expect_identical(lasco:::segment_states_opts(f, cn_grid(), o),
                   segment_clone(f, 1e-4, 2, cn_grid(), o$min_llr, o$min_excess, o$bal_frac, o$min_bal_len, Inf, 0))
})

test_that("split_disagree tests the segments of a clone at baseline 3 on its own state grid (3:2 is not in the diploid grid)", {
  inp = tum2_input()
  tr = sim_truth(sim_tum2)[mult == FALSE]
  mk = tr[type == "cloneA", cell]
  members = data.table(cell = mk, clone = "K3")
  ch = inp$regions[class == "chrom" & chrom == "chr2"]
  sg = data.table(clone = "K3", chrom = "chr2", start = ch$start, end = ch$end, n_win = 10L, nA = NA_integer_, nB = NA_integer_,
                  cn = 5L, state = "3:2", log2 = 0, f = NA_real_, llr = 50, confident = TRUE, label = "amp", ploidy = 2L)
  par = data.table(clone = "K3", c = 0.8, a = 0.9, rho = 0.01, base = 3)
  expect_equal(nrow(split_alt_states("3:2", cn_grid())), 0)
  expect_gt(nrow(split_alt_states("3:2", baseline_grid(3))), 0)
  set.seed(42); s0 = .Random.seed
  sp = split_disagree(members, sg, par, inp, inp$win, inp$votes, cdata = NULL, opts = list(min_size = 10), seed = 1)
  expect_identical(.Random.seed, s0)                                  # T6: the caller's RNG state is restored
  expect_false(is.null(sp$tests))
  expect_equal(sp$tests$state, "3:2")
  expect_true(sp$tests$alt %in% baseline_grid(3)$state)
  # the same clone at the diploid baseline: no alternative of 3:2 on the diploid grid, nothing tested
  sp2 = split_disagree(members, sg, copy(par)[, base := 2], inp, inp$win, inp$votes, cdata = NULL, opts = list(min_size = 10), seed = 1)
  expect_null(sp2$tests)
})

test_that("clone_state_distance / clone_trunks take numeric clone ids (columns by name, not by position)", {
  seg = function(clone, states) data.table(clone = clone, chrom = "chr1", start = c(0, 30e6), end = c(30e6, 60e6), state = states,
                                           ploidy = 2L)
  sg = rbind(seg("K2", c("1:1", "1:0")), seg("K5", c("1:1", "2:1")), seg("K9", c("1:1", "1:0")))
  sg[, `:=`(cn = nA_of(state) + nB_of(state), label = state_label(nA_of(state), nB_of(state), 2L))]
  sn = copy(sg)[, clone := as.numeric(sub("K", "", clone))]
  sn_in = copy(sn)
  dc = clone_state_distance(sg)
  dn = clone_state_distance(sn)
  expect_identical(sn, sn_in)
  expect_equal(unname(dn), unname(dc))
  expect_identical(rownames(dn), c("2", "5", "9"))
  expect_equal(dn["2", "9"], 0)
  expect_equal(dn["2", "5"], 30e6)
  expect_identical(unname(clone_trunks(sn, max_dist = 1e7)), unname(clone_trunks(sg, max_dist = 1e7)))
})

test_that("contrast_data maps blocks to regions by block id and has no allelic part without votes", {
  regions = data.table(region = c("r1", "r2"), class = "arm", chrom = c("chr1", "chr2"), start = 0, end = 10e6, eligible = TRUE,
                       allelic_ok = TRUE)
  atoms = data.table(atom = 1:2, chrom = c("chr1", "chr2"), start = 1e6, end = 1e6 + 100)
  feat = data.table(cell = rep(c("a", "b"), each = 2), region = rep(c("r1", "r2"), 2), class = "arm", eligible = TRUE, log2ratio = 0)
  # block 2 (r1, phase set 2) has votes of cell 3 only, which is not one of the cells: block ids 1 and 3 remain
  votes = data.table(cell = c(1L, 3L, 2L), atom = c(1L, 1L, 2L), ps = c(1, 2, 3), nA = c(3L, 2L, 1L), nB = c(1L, 2L, 4L))
  cd = contrast_data(feat, votes, atoms, regions, c("a", "b"))
  expect_equal(ncol(cd$MA), 3L)
  expect_equal(cd$blk_region[c(1, 3)], c(1L, 2L))
  expect_true(is.na(cd$blk_region[2]))
  agg = lasco:::contrast_agg(cd)
  expect_equal(sum(agg$XN), 9)
  # votes only on chr1, allelic channel only on chr2: no votes on the allelic regions, the depth part only
  cd1 = contrast_data(feat, votes[atom == 1L], atoms, regions, c("a", "b"), allelic_chroms = "chr2")
  expect_null(cd1$trip)
  expect_null(cd1$blk_region)
  expect_equal(dim(cd1$L), c(2L, 2L))
  expect_equal(lasco:::contrast_stat(cd1, 1, 2, rho = 0.01)$stat, 0)
})

test_that("caller_tumour stops with a clear error when allelic_exclude removes every vote", {
  inp = tum2_input()
  ex = unique(c(inp$regions$chrom, "chrX", "chrY"))
  expect_error(caller_tumour(inp, opts = list(allelic_exclude = ex), verbose = FALSE),
               "caller_tumour: no allele votes outside opts\\$allelic_exclude")
})

test_that("caller_tumour reads every multiplet_table() form and, without an input null, fits it with its params and multiplets", {
  inp = tum2_input()
  cells = inp$cells$cell
  mc = cells[1:3]
  # clone_input(): the input null of features without one follows the caller's params and excludes the given cells
  f0 = inp; f0$null_fit = NULL
  f0$features = copy(f0$features)[, null_cell := FALSE]               # no flagged cells: the selection runs
  p = modifyList(caller_defaults(), list(seed = 7))
  ci = clone_input(f0, params = p, exclude = mc)
  nf = tumour_null_fit(f0$features, params = p, exclude = mc)
  expect_identical(ci$rho, nf$rho)
  expect_identical(ci$tpar, nf$tpar)
  expect_identical(ci$null_note, nf$note)
  expect_false(any(mc %in% nf$null_cells))
  expect_null(clone_input(inp)$null_note)                               # an input null: nothing fitted
  expect_true(is.na(clone_input(f0, null_fit = FALSE)$rho))
  # a vector of cells is a multiplet table (prob 1): flagged and left out of discovery; the input null's note is a run note
  res = caller_tumour(f0, params = p, multiplets = mc, verbose = FALSE)
  a = res$assignments
  expect_true(all(a[cell %in% mc, multiplet]))
  expect_false(any(a[!cell %in% mc, multiplet]))
  expect_identical(res$notes[1], nf$note)
  expect_identical(res$null_fit$rho, nf$rho)
})

test_that("caller_tumour: a doublet clone flagged before the split pass renumbers does not name or remove another clone", {
  # round 1 flags its first tumour clone as a doublet (mock); the split pass (mock: splits the largest clone in two,
  # tumour clones first) renumbers the clones, so the flagged id is reused by a tumour clone afterwards
  real_flag = flag_doublet_clones
  n_flag = 0L; flagged = NA_character_
  local_mocked_bindings(
    flag_doublet_clones = function(clones, segments, profiles, fit = NULL, ...) {
      n_flag <<- n_flag + 1L
      dc = real_flag(clones, segments, profiles, fit, ...)
      if (n_flag == 2L) {
        flagged <<- sort(setdiff(dc$clone, "N0"))[1]
        dc[clone == flagged, `:=`(doublet = TRUE, best_pair = "X+Y")]
      }
      dc
    },
    split_disagree = function(members, ...) {
      m = copy(members)
      k = m[clone != "N0", .N, by = clone][order(-N)]$clone[1]
      cc = m[clone == k, cell]
      b = cc[seq(2, length(cc), by = 2)]
      m[clone == k & cell %in% b, clone := paste0(k, "b")]
      m[clone == k, clone := paste0(k, "a")]
      m = m[order(clone == "N0")]
      tt = data.table(clone = k, region = "r", chrom = "chr1", start = 0, end = 1, state = "2:1", alt = "3:0", contra = 0.5,
                      n_a = length(cc) - length(b), n_b = length(b), state_a = "2:1", state_b = "3:0", differ = TRUE, split = TRUE)
      list(members = m, tests = tt, cells_b = stats::setNames(list(b), paste0(k, "b")), sets = list())
    })
  res = caller_tumour(tum2_input(), opts = list(split_pass = "disagree"), verbose = FALSE)
  ct = res$clones
  # the collision this test is about: the id flagged in round 1 names a real clone at the end
  expect_true(flagged %in% ct[doublet == FALSE, clone])
  expect_true(flagged %in% res$segments$clone)
  # the defect: that id has one row (no doublet row for it), and no doublet row names a clone of the other tables
  expect_equal(anyDuplicated(ct$clone), 0L)
  expect_false(any(ct[doublet == TRUE, clone] %in% c(res$segments$clone, res$assignments$clone)))
  expect_true(all(ct[doublet == FALSE, clone] %in% res$segments$clone))
  # the log keeps the flag with the id it had then
  lg = res$null_fit$clones$doublet_log
  expect_equal(lg[round == "round 1", .(clone, best_pair, ids)], data.table(clone = flagged, best_pair = "X+Y", ids = "trunk"))
  expect_identical(res$null_fit$clones$doublet_clones, ct[doublet == TRUE, clone])
})

test_that("gain_support_pass at a half-integer baseline: a gain is above the integer baseline, never replaced by itself", {
  g = baseline_grid(2.5)
  st = g$state
  W = 10L
  item = function(state, nA, E_best) {
    wn = data.table(window = paste0("w", seq_len(W)), start = (seq_len(W) - 1) * 1e6, end = seq_len(W) * 1e6, ploidy = 2L)
    E = matrix(-10, W, length(st)); E[, match(state, st)] = -2; E[, match(E_best, st)] = -1
    list(k = "K", ch = "chr1", wn = wn, E = E, path = rep(match(state, st), W),
         wk = data.table(window = wn$window, log2 = 0, n_cells = 100, base = 2.5, n_hap = 100, nA = nA),
         pk = data.table(clone = "K", c = 1, a = 1, base = 2.5), nodepth = logical(W), st = st, g = g, nb = 3L)
  }
  gsp = lasco:::gain_support_pass
  # B = 2.5, nb = 3: a 2:1 run without depth support is copy-neutral (3 copies), not swapped for 3:0 (same depth)
  o1 = gsp(list(item("2:1", 90, "3:0")), 0.3, 0.5)[[1]]
  expect_true(all(st[o1$path] == "2:1"))
  expect_false(any(o1$nodepth))
  # a 3:1 run (4 copies) without depth support: replaced by a supported copy-neutral imbalanced state ...
  o2 = gsp(list(item("3:1", 90, "3:0")), 0.3, 0.5)[[1]]
  expect_true(all(st[o2$path] == "3:0"))
  # ... or, without allelic support for one, flagged (label "imbalance", depth_ok FALSE)
  o3 = gsp(list(item("3:1", 50, "3:0")), 0.3, 0.5)[[1]]
  expect_true(all(st[o3$path] == "3:1"))
  expect_true(all(o3$nodepth))
})

test_that("clean_reference: a negative threshold does not remove cells without positive evidence (score <= 0)", {
  r = tum2_result()
  inp = tum2_input()
  m = r$assignments[assigned == TRUE, .(cell, clone)]
  cr = clean_reference(inp, r$assignments, r$segments, thr = -1, par = r$null_fit$clones$par, members = m)
  tb = cr$table
  expect_gt(nrow(tb[score <= 0 & score > -1]), 0)
  expect_false(any(tb[score <= 0, flag]))
  expect_identical(tb$flag, tb$score > 0)
  # a positive threshold: unchanged rule
  c2 = clean_reference(inp, r$assignments, r$segments, thr = 2, par = r$null_fit$clones$par, members = m)
  expect_identical(c2$table$flag, c2$table$score > 2)
  expect_setequal(c2$pool, c2$table[score <= 2, cell])
})

test_that("clean_reference: without votes on any clone's regions the whole candidate pool is kept (threshold Inf)", {
  r = tum2_result()
  inp = clone_input(tum2_input())
  inp$votes = inp$votes[0, ]
  m = r$assignments[assigned == TRUE, .(cell, clone)]
  cr = clean_reference(inp, r$assignments, r$segments, par = r$null_fit$clones$par, members = m)
  expect_identical(cr$thr, Inf)
  expect_gt(nrow(cr$table), 0)
  expect_true(all(cr$table$score == 0 & cr$table$n_ev == 0L & cr$table$n_ctl == 0L))
  expect_false(any(cr$table$flag))
  expect_setequal(cr$pool, cr$table$cell)
})

test_that("assign_cells: a piece without a state of a clone on a haploid chromosome is scored as the neutral 1:0", {
  # sim_tum2 (male): a tumour clone without its chrX segment scores every hypothesis (single clones and mixtures) as
  # with an explicit neutral 1:0 there, without and with a reference pool, at baseline 2 and 3; no votes (depth only)
  r = tum2_result()
  inp = clone_input(tum2_input())
  sg = as.data.table(r$segments)
  k = setdiff(sort(unique(sg$clone)), "N0")[1]
  x1 = copy(sg)[clone == k & chrom == "chrX", `:=`(state = "1:0", cn = 1L, nA = 1L, nB = 0L, label = "neutral", ploidy = 1L)]
  x0 = sg[!(clone == k & chrom == "chrX")]
  expect_true(all(sg[chrom == "chrX", ploidy] == 1L))
  pieces = segment_pieces(sg, inp$regions)
  fp = list(features = region_features(inp, pieces), pieces = pieces, votes = inp$votes[0, ], atoms = inp$atoms,
            cells = inp$cells$cell)
  members = r$assignments[confident == TRUE, .(cell, clone)]
  pool = r$assignments[ref_pool == TRUE, cell]
  expect_gte(length(pool), 30)
  par2 = as.data.table(r$null_fit$clones$par)
  par3 = copy(par2)[clone == k, base := 3]
  ll = function(seg, ref, par) attr(assign_cells(fp, members, seg, inp$tpar, inp$rho, par = par, ref_cells = ref), "ll")
  for (ref in list(NULL, pool)) for (par in list(par2, par3)) {
    l1 = ll(x1, ref, par)
    expect_gt(ncol(l1), length(unique(members$clone)))                # mixture hypotheses included
    expect_equal(ll(x0, ref, par), l1, info = sprintf("pool %s, baseline %s", length(ref) > 0, par[clone == k, base]))
  }
})

test_that("split_disagree (direct call): checks its options, fits a missing input null with its params, re-fits the parts at the parent's baseline", {
  inp = tum2_input()
  tr = sim_truth(sim_tum2)[mult == FALSE]
  members = data.table(cell = tr[type %in% c("cloneA", "cloneB"), cell], clone = "K3")
  ch = inp$regions[class == "chrom" & chrom == "chr22"]
  sg = data.table(clone = "K3", chrom = "chr22", start = ch$start, end = ch$end, n_win = 10L, nA = NA_integer_, nB = NA_integer_,
                  cn = 1L, state = "1:0", log2 = 0, f = NA_real_, llr = 50, confident = TRUE, label = "loss", ploidy = 2L)
  par = data.table(clone = "K3", c = 0.8, a = 0.9, rho = 0.01, base = 2)
  # a config-style ploidy ("3") is checked and converted as by caller_tumour(); mocks: every other member prefers the
  # alternative (a clear candidate) and the split test says "different", so the default re-fit of the two parts runs
  o = list(min_size = 10, small_clone = 0, ploidy = "3")
  real_fit = fit_states_opts; real_nf = tumour_null_fit
  seen = numeric(); nf_seed = NULL
  local_mocked_bindings(
    disagree_ll = function(l, sdh, oA, oN, st, ...) {
      n = length(l); L = matrix(0, n, nrow(st)); L[, 2] = rep_len(c(5, -5), n)
      list(L = L, alt = 2L, contra = 0.5, contra_null = 0, by_state = rep(0.5, nrow(st)), by_state_null = rep(0, nrow(st)),
           a_eff = 1, infl = 1)
    },
    split_test = function(...) data.table(stat = 10, thr = 1, n_perm = 1L, p = 0.001, differ = TRUE),
    fit_states_opts = function(profile, grid, opts, ...) { seen <<- c(seen, opts$ploidy); real_fit(profile, grid, opts, ...) },
    tumour_null_fit = function(long, params = caller_defaults(), ...) { nf_seed <<- params$seed; real_nf(long, params = params, ...) })
  f0 = inp; f0$null_fit = NULL
  cd = list(regions = inp$regions[chrom == "chr22", region], cells = inp$cells$cell)
  sp = split_disagree(members, sg, par, f0, inp$win, inp$votes, cd, opts = o, params = modifyList(caller_defaults(), list(seed = 11)),
                      seed = 1)
  expect_equal(nf_seed, 11)                                           # the input null of `inp` with the given params
  expect_equal(sp$tests$outcome[1] != "candidate", TRUE)              # the candidate was tested (outcome replaced)
  expect_gt(length(seen), 0)                                          # the default re-fit ran (fit_states_opts) ...
  expect_true(all(seen == 2))                                         # ... at the parent clone's baseline, not opts$ploidy (3)
  expect_error(split_disagree(members, sg, par, inp, inp$win, inp$votes, cd, opts = list(bogus = 1)), "unknown option")
})

test_that("matched_null_confirm (one hypothesis at a time) equals the whole-table matched null", {
  # the confirmation inputs of caller_tumour() rebuilt on sim_tri (near-triploid clone, several hypotheses)
  inp = clone_input(clone_cached("clones_tri_input", function() clone_sim_input(sim_tri)))
  r0 = clone_cached("clones_tri_result", function() caller_tumour(clone_cached("clones_tri_input", function() clone_sim_input(sim_tri)),
                                                                verbose = FALSE))
  params = caller_defaults()
  sg = copy(r0$segments); asg = copy(r0$assignments); par = as.data.table(r0$null_fit$clones$par)
  members = asg[confident == TRUE, .(cell, clone)]
  ev = sg[label != "neutral"]
  ev_reg = lasco:::seg_regions(ev[, .(clone, chrom, start, end)], inp$regions)
  ev[, region := ev_reg$region]
  rows = asg[, .(cell, clone)][ev[, .(clone, region, cn, ploidy, f_state = fifelse(cn > 0, lasco:::nA_of(state) / cn, 0.5), label)],
                               on = "clone", allow.cartesian = TRUE, nomatch = NULL]
  rows[par, `:=`(c = i.c, a = i.a), on = "clone"]
  rows[, `:=`(base_b = lasco:::clone_baseline(par, clone), oclone = clone)]
  pieces = segment_pieces(sg, inp$regions)
  ref = asg[ref_pool == TRUE, cell]
  nr = lasco:::confirm_null_rows(ref, pieces, asg, members, par, intersect(unique(ev$clone), members$clone), TRUE,
                                      inp$haploid)
  nr[, kind := "pool"]
  nx = lasco:::cell_state_scores(inp, pieces, nr, members, inp$tpar, inp$rho, params, ref)
  nsc = unique(nx[, intersect(c("cell", "region", "stratum", "kind", "oclone", "sd_class", "z", "sd_null", "shift0_", "nA_o", "n_o"),
                              names(nx)), with = FALSE], by = c("cell", "region", "oclone"))
  sc0 = lasco:::cell_state_scores(inp, ev_reg, rows, members, inp$tpar, inp$rho, params, ref)
  bs = lasco:::b_score(sc0, inp$tpar, inp$rho, params)
  sc0[bs, score := i.s_comb, on = .(cell, region)]
  # the whole table (the code up to this version)
  sc1 = copy(sc0)
  mn = lasco:::b_matched_null(sc1, copy(nsc), inp$tpar, inp$rho, params)
  nb = mn$nb
  nb[, class := hyp]
  bt1 = budget_thresholds(nb, scores = "s_comb", by = c("class", "stratum"), cv = FALSE, params = params, null = rep(TRUE, nrow(nb)))
  bw1 = budget_thresholds(nb, scores = "s_comb", by = "class", cv = FALSE, params = params, null = rep(TRUE, nrow(nb)))
  nb[, fold := assign_folds(cell, seed = params$seed)]
  btc = budget_thresholds(nb, scores = "s_comb", by = c("class", "stratum"), cv = TRUE, params = params, null = rep(TRUE, nrow(nb)))
  nbc = apply_thresholds(nb, btc, "s_comb")
  rt = function(x) x[, .(n_null = sum(!is.na(call_s_comb)), n_called = sum(call_s_comb, na.rm = TRUE))]
  nc1 = rbind(nbc[, rt(.SD), by = .(hyp, kind)], nbc[, rt(.SD), by = kind][, hyp := "all"],
              rt(nbc)[, `:=`(hyp = "all", kind = "all")], use.names = TRUE)
  # one hypothesis at a time
  sc2 = copy(sc0)
  mc = lasco:::matched_null_confirm(sc2, copy(nsc), inp$tpar, inp$rho, params)
  expect_gt(uniqueN(nb$hyp), 2)
  expect_identical(mc$sc, mn$sc)
  expect_identical(mc$bt, bt1)
  expect_identical(mc$bw, bw1)
  expect_identical(mc$null_confirm, nc1)
  tb = table(factor(nb$hyp, levels = unique(nb$hyp)))
  expect_identical(mc$n_null, stats::setNames(as.integer(tb), names(tb)))
  # no hypothesis with null rows: NULL (the caller then takes the whole-table path)
  expect_null(lasco:::matched_null_confirm(copy(sc0), copy(nsc)[0], inp$tpar, inp$rho, params))
})

test_that("cell_state_scores: clones scored on their own regions (a vote table per clone) as each clone alone", {
  inp = clone_input(tum2_input()); r0 = tum2_result()
  sg = copy(r0$segments); asg = copy(r0$assignments); par = as.data.table(r0$null_fit$clones$par)
  members = asg[confident == TRUE, .(cell, clone)]
  ev = sg[label != "neutral" & clone != "N0"]
  expect_gte(uniqueN(ev$clone), 2)
  ev_reg = lasco:::seg_regions(ev[, .(clone, chrom, start, end)], inp$regions)
  ev[, region := ev_reg$region]
  rows = asg[, .(cell, clone)][ev[, .(clone, region, cn, ploidy, f_state = fifelse(cn > 0, lasco:::nA_of(state) / cn, 0.5), label)],
                               on = "clone", allow.cartesian = TRUE, nomatch = NULL]
  rows[par, `:=`(c = i.c, a = i.a), on = "clone"]
  rows[, `:=`(base_b = lasco:::clone_baseline(par, clone), oclone = clone)]
  ref = asg[ref_pool == TRUE, cell]
  both = lasco:::cell_state_scores(inp, ev_reg, rows, members, inp$tpar, inp$rho, caller_defaults(), ref)
  one = rbindlist(lapply(unique(rows$clone), function(k)
    lasco:::cell_state_scores(inp, ev_reg[region %in% ev[clone == k, region]], rows[clone == k], members, inp$tpar, inp$rho,
                                   caller_defaults(), ref)))
  setkey(both, cell, region); setkey(one, cell, region)
  expect_true(any(both$n_o > 0))
  expect_identical(both[, .(cell, region, nA_o, n_o, s_allele, s_depth, score)], one[, .(cell, region, nA_o, n_o, s_allele, s_depth, score)])
})


test_that("clone_allelic_distance: arm length x (|f_k - f_l| - floor) summed over arms; thin arms and single clones give 0", {
  arms = data.table(region = c("chr1p", "chr1q", "chr2p"), start = c(0, 4e6, 0), end = c(4e6, 1e7, 5e6))
  # K1 (c1, c2): chr1p all-A (f 1); K2 (c3, c4): balanced everywhere; K3 (c5): chr1p f 0.75, chr2p f 0.6
  oc = data.table(cell = rep(paste0("c", 1:5), each = 3), region = rep(arms$region, 5),
                  nA = c(500, 250, 300, 500, 250, 300, 250, 250, 150, 250, 250, 150, 750, 500, 600),
                  nB = c(0, 250, 300, 0, 250, 300, 250, 250, 150, 250, 250, 150, 250, 500, 400))
  mem = data.table(cell = paste0("c", 1:5), clone = c("K1", "K1", "K2", "K2", "K3"))
  D = clone_allelic_distance(oc, mem, arms)
  expect_identical(dimnames(D), list(c("K1", "K2", "K3"), c("K1", "K2", "K3")))
  expect_equal(D, t(D))
  expect_equal(unname(diag(D)), c(0, 0, 0))
  expect_equal(D["K1", "K2"], 4e6 * (0.5 - 0.03))
  expect_equal(D["K2", "K3"], 4e6 * (0.25 - 0.03) + 5e6 * (0.1 - 0.03))
  expect_equal(D["K1", "K3"], 4e6 * (0.25 - 0.03) + 5e6 * (0.1 - 0.03))
  # differences under the floor count nothing
  expect_equal(clone_allelic_distance(oc, mem, arms, floor = 0.11)["K2", "K3"], 4e6 * (0.25 - 0.11))
  # an arm with fewer pooled molecules than min_mol in a clone is left out of that clone's pairs
  D2 = clone_allelic_distance(oc, mem, arms, min_mol = 1100)   # K1 / K2 chr1p hold 1000, K3 chr2p 1000
  expect_equal(D2["K1", "K2"], 0)
  expect_equal(D2["K2", "K3"], 0)
  # members without votes and arms outside `arms` do not matter; one clone gives a 1 x 1 zero matrix
  oc2 = rbind(oc, data.table(cell = "c1", region = "chr9p", nA = 1000, nB = 0))
  expect_equal(clone_allelic_distance(oc2, rbind(mem, data.table(cell = "c9", clone = "K2")), arms), D)
  expect_equal(clone_allelic_distance(oc, mem[clone == "K1"], arms), matrix(0, 1, 1, dimnames = list("K1", "K1")))
})
