# test-window-gain.R: the opt-in per-cell gain rule of normal mode (caller_normal(gain_rule = "window"),
# resolve_window_gain() in R/caller.R) and its gain window columns (params$win_f_gain, window_allelic_features()): the
# rule on hand-made calls, the fraction grid, a simulation with switch errors and private gains, CN-LOH and losses
# (helper-window-gain.R), null behaviour, the default left unchanged, the downstream tables and the yaml round trip.

# a data.table without its secondary indices (auto-indexing of subsets adds them; they are not data)
noidx = function(x) { x = copy(x); setattr(x, "index", NULL); x }

# ---- hand-made calls and scores (N(0, 1) depth null: sd_null 0.2, bound max(0.57 / 0.4, qnorm(0.99)) = 2.326) ----

wgh = function() {
  sc = data.table(cell = "c1",
                  region = c("chr1", "chr2", "chr3", "chr4", "chr5p", "chr6", "chrX", "chr7", "20Mb|chr8:0", "chr9", "ev1",
                             "chr11", "chr12", "chr13"),
                  class = c("chrom", "chrom", "chrom", "chrom", "arm", "chrom", "chrom", "chrom", "20Mb", "chrom", "event",
                            "chrom", "chrom", "chrom"),
                  chrom = c("chr1", "chr2", "chr3", "chr4", "chr5", "chr6", "chrX", "chr7", "chr8", "chr9", "chr10", "chr11",
                            "chr12", "chr13"),
                  stratum = "s", sd_null = 0.2,
                  z = c(5, 5, 1, NA, 5, 6, 5, 5, 4, 4, 5, 4, 5, 2),
                  wag_f667 = c(10, 10, 40, 40, 20, 30, NA, 40, 25, 60, 40, 5, 40, 40),
                  wag_f750 = c(30, 12, 40, 40, 18, 40, NA, 40, 25, 60, 40, 10, 40, 40),
                  wag_f800 = c(20, 8, 40, 40, 10, 50, NA, 40, 25, 60, 40, 30, 40, 40),
                  wal_f980 = c(-50, -50, -50, -50, -50, 80, NA, -50, -50, 2, -50, 5, -50, -50),
                  s_comb = c(12, 9, 8, 7, -3, 30, 9, 9, 2, 25, 9, -1, 9, 1), thr_s_comb = 4,
                  eligible = c(rep(TRUE, 12), FALSE, TRUE), allelic_ok = c(rep(TRUE, 7), FALSE, rep(TRUE, 6)),
                  n_hap = 100, fold = 1L, f = 0.5)
  keep = c("chr1", "chr2", "chr3", "chr4", "chr6", "chrX", "chr7", "20Mb|chr8:0", "chr9", "ev1", "chr13")
  x = sc[region %in% keep, .(cell, region, class, chrom, start = NA_real_, end = NA_real_,
                             state = c("gain", "gain", "gain", "gain", "cnloh", "gain", "gain", "gain", "loss", "gain", "gain"),
                             score = s_comb, thr = thr_s_comb,
                             called = c(TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, FALSE, TRUE, TRUE, FALSE),
                             level = "cell", source = "cell",
                             reportable = c(TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, FALSE, TRUE, TRUE, FALSE),
                             resolved = c(NA, NA, NA, NA, NA, NA, NA, NA, "replaces chr9p gain", NA, NA),
                             stratum, fold, z, f, n_hap)]
  pool = copy(x[region == "chr1"])[, `:=`(cell = "pool1", level = "pool")]
  list(calls = rbind(x, pool), scores = sc)
}

test_that("resolve_window_gain: each condition, added rows, previous states, resolved texts", {
  h = wgh()
  r = resolve_window_gain(h$calls, h$scores, q = 0.99, w = 15)
  by = function(reg, col) r[level == "cell" & region == reg][[col]]
  bound = max(0.57 / 0.2 / 2, qnorm(0.99))
  # passes both: a called, reportable gain; Wg is the largest gain column, wg_f its fraction
  expect_identical(by("chr1", "resolved"), "window gain")
  expect_true(by("chr1", "called") && by("chr1", "reportable"))
  expect_equal(c(by("chr1", "wg"), by("chr1", "wg_f")), c(30, 0.75))
  expect_equal(c(by("chr1", "gate_z"), by("chr1", "gate_thr")), c(5, bound))
  expect_identical(by("chr1", "config"), "3:1")
  # allele condition fails (Wg 12), depth condition fails (z 1), NA z: called gains switched off, still called
  for (reg in c("chr2", "chr3", "chr4")) {
    expect_identical(by(reg, "resolved"), "no window gain")
    expect_true(by(reg, "called")); expect_false(by(reg, "reportable"))
    expect_true(is.na(by(reg, "config")))
  }
  expect_true(is.na(by("chr4", "gate_z")) && !is.na(by("chr4", "gate_thr")))
  # a passing row absent from the calls (best state neutral) is added from the scores, with the combined score
  a = r[region == "chr5p"]
  expect_identical(nrow(a), 1L)
  expect_true(a$called && a$reportable && a$state == "gain")
  expect_equal(c(a$score, a$thr), c(-3, 4))
  expect_identical(c(a$resolved, a$config, a$level, a$source, a$stratum), c("window gain", "2:1", "cell", "cell", "s"))
  expect_identical(by("chr11", "config"), "4:1")                        # Wg at 0.8, no LOH window term
  # previously called CN-LOH with an LOH window term: 3:0; a called loss: 3:0, appended to the existing text
  expect_identical(c(by("chr6", "state"), by("chr6", "resolved"), by("chr6", "config")), c("gain", "window gain (was cnloh)", "3:0"))
  expect_identical(c(by("chr9", "state"), by("chr9", "resolved"), by("chr9", "config")),
                   c("gain", "replaces chr9p gain; window gain (was loss)", "3:0"))
  # an uncalled gain row that passes is called (it was not called as anything: no "was")
  expect_true(by("20Mb|chr8:0", "called") && by("20Mb|chr8:0", "reportable"))
  expect_identical(by("20Mb|chr8:0", "resolved"), "window gain")
  # out of scope: chrX, depth-only, named event, ineligible (not added), and an uncalled failing gain keep everything
  for (reg in c("chrX", "chr7", "ev1")) {
    expect_true(by(reg, "reportable")); expect_true(is.na(by(reg, "resolved"))); expect_true(is.na(by(reg, "wg")))
  }
  expect_false("chr12" %in% r$region)
  expect_true(is.na(by("chr13", "resolved"))); expect_false(by("chr13", "called")); expect_equal(by("chr13", "wg"), 40)
  # the pool row is untouched, cell rows follow the scores' order, the pool after them
  expect_identical(r[level == "pool", names(h$calls), with = FALSE], h$calls[level == "pool"])
  expect_identical(r$region[r$level == "cell"], h$scores$region[h$scores$region %in% r$region])
  expect_identical(r$level[nrow(r)], "pool")
  # stricter conditions: q (a bound above z 4) and w
  r2 = resolve_window_gain(h$calls, h$scores, q = 0.99999, w = 15)
  expect_identical(r2[region == "20Mb|chr8:0", resolved], NA_character_)          # z 4 < qnorm(0.99999)
  r3 = resolve_window_gain(h$calls, h$scores, q = 0.99, w = 35)
  expect_identical(r3[level == "cell" & region == "chr1", resolved], "no window gain")              # Wg 30 < 35
  # no gain columns: nothing in scope, calls only get the empty columns
  r4 = resolve_window_gain(h$calls, h$scores[, !c("wag_f667", "wag_f750", "wag_f800")])
  expect_identical(r4[, names(h$calls), with = FALSE], h$calls)
  expect_error(resolve_window_gain(h$calls, h$scores, q = 1), "q must be")
  expect_error(resolve_window_gain(h$calls, h$scores, w = -1), "w must be")
  # label_config keeps the configurations of the window gains and fills the others
  st = caller_states("normal")
  lc = label_config(r, h$scores, st)
  w_ = !is.na(r$config)
  expect_identical(lc$config[w_], r$config[w_])
  expect_identical(lc[level == "cell" & region == "chr2", config], "2:1")           # a called gain without per-row terms
})

test_that("gain fractions: the grid snaps to a:b fractions, column names, configurations, checks", {
  g = win_gain_grid(modifyList(caller_defaults(), list(win_f_gain = c(0.8, 0.667, 0.75))))
  expect_identical(g, c(2 / 3, 0.75, 0.8))
  expect_identical(win_gain_grid(), c(2 / 3, 0.75, 0.8))
  expect_identical(win_gain_grid(list(win_f_gain = c(0.7, 0.66666))), c(2 / 3, 0.7))
  expect_identical(win_gain_col(g), c("wag_f667", "wag_f750", "wag_f800"))
  expect_identical(gain_config(c(2 / 3, 0.75, 0.8, 0.98, NA)), c("2:1", "3:1", "4:1", "7:1", NA))
  expect_equal(gain_col_fraction(c("wag_f667", "wag_f800")), c(2 / 3, 0.8))
  expect_error(win_gain_grid(list(win_f_gain = 0.5)), "win_f_gain")
  expect_error(win_gain_grid(list(win_f_gain = c(0.7001, 0.7004))), "share a column name")
  expect_error(check_params(modifyList(caller_defaults(), list(win_f_gain = 1.2))), "win_f_gain")
  expect_silent(check_params(modifyList(caller_defaults(), list(win_f_gain = c(0.667, 0.75)))))
  # the policy of the rule: the same rows and flags plus a `rule` column
  p0 = call_policy("normal"); pw = call_policy("normal", "male", "window")
  expect_false("rule" %in% names(p0))
  expect_identical(pw[, names(p0), with = FALSE], call_policy("normal", "male"))
  expect_setequal(pw[rule == "window", paste(class, state, level)], paste(c("chrom", "arm", "50Mb", "20Mb"), "gain cell"))
  expect_identical(call_policy("tumour", gain_rule = "window"), call_policy("tumour"))
  expect_error(call_policy("normal", gain_rule = "z"), "gain_rule")
})

test_that("window_allelic_features: gain columns from the same units, rho and mask; the wal columns unchanged", {
  atoms = data.table(atom = 1:40, chrom = "chr1", start = (0:39) * 1e5, end = (1:40) * 1e5, bin = 1:40)
  regions = data.table(region = c("chr1p", "chr1q", "chr1"), class = c("arm", "arm", "chrom"), sd_class = c("arm", "arm", "chrom"),
                       chrom = "chr1", start = c(0, 2e6, 0), end = c(2e6, 4e6, 4e6), n_bins = c(20, 20, 40), n_use = c(20, 20, 40),
                       eligible = TRUE, null_region = TRUE, allelic_ok = TRUE)
  set.seed(4)
  votes = rbindlist(lapply(1:15, function(i) {
    f = if (i == 1) 0.8 else 0.5
    n = rpois(40, 10); a = rbinom(40, n, f)
    data.table(cell = i, atom = 1:40, ps = 1, nA = a, nB = n - a)
  }))[nA + nB > 0]
  p = modifyList(caller_defaults(), list(win_f_gain = numeric()))
  w0 = window_allelic_features(votes, atoms, regions, params = p, rho = 0.01)
  wg = window_allelic_features(votes, atoms, regions, params = modifyList(p, list(win_f_gain = c(0.667, 0.75, 0.8))), rho = 0.01)
  wf = window_allelic_features(votes, atoms, regions, params = modifyList(p, list(win_f = c(2 / 3, 0.75, 0.8, 0.98))), rho = 0.01)
  expect_identical(names(wg), c("cell", "region", "n_win", "wal_f980", "wag_f667", "wag_f750", "wag_f800"))
  for (k in names(w0)) expect_identical(wg[[k]], w0[[k]])
  expect_identical(attr(wg, "f_gain"), c(2 / 3, 0.75, 0.8)); expect_null(attr(w0, "f_gain"))
  expect_identical(attr(wg, "f_grid"), attr(w0, "f_grid"))
  # the same LLR as the wal grid at these fractions would give
  expect_equal(wg$wag_f750, wf$wal_f750); expect_equal(wg$wag_f667, wf$wal_f667, tolerance = 1e-4)   # wal: f rounded to 6 digits
  expect_gt(wg[cell == 1 & region == "chr1", wag_f800], 15)
  expect_lt(max(wg[cell != 1, wag_f800]), 5)
  # the long table and its drop
  long = CJ(cell = as.character(1:15), region = regions$region)
  add_window_columns(long, wg, as.character(1:15))
  expect_true(all(c("n_win", "wal_f980", "wag_f667", "wag_f750", "wag_f800") %in% names(long)))
  drop_window_columns(long)
  expect_identical(names(long), c("cell", "region"))
  expect_match(win_allelic_note(wg, p), "gain fractions 0.667/0.75/0.8 \\(columns wag_f667, wag_f750, wag_f800")
  expect_false(grepl("gain fractions", win_allelic_note(w0, p)))
})

# ---- simulation: switch errors, private gains, CN-LOH and losses -----------------------------------------------

test_that("simulation: switch-error gains are reported with gain_rule 'window', not by default; LOH / loss carriers are not gains", {
  skip_on_cran()
  sim = wg_sim(); fe = wg_features()
  expect_true(all(c("wag_f667", "wag_f750", "wag_f800") %in% names(fe$long)))
  expect_identical(fe$win_allelic$f_gain, c(2 / 3, 0.75, 0.8))
  r0 = wg_default(); rw = wg_window()
  rep_gain = function(r, cells, regs) r$calls[level == "cell" & called & reportable & state == "gain" & cell %in% cells & region %in% regs]
  arm = wg_carriers(sim, "arm31"); sub = wg_carriers(sim, "sub21"); c30 = wg_carriers(sim, "chr30")
  sub_regs = c("chr1q", "chr1", "20Mb|chr1:60000000", "20Mb|chr1:80000000", "50Mb|chr1:50000000")
  # default: no sub-chromosomal gain is reportable, the 3:0 chromosome is CN-LOH
  expect_identical(nrow(r0$calls[level == "cell" & reportable & state == "gain" & class != "chrom"]), 0L)
  expect_identical(nrow(rep_gain(r0, arm, "chr2q")), 0L)
  expect_identical(nrow(rep_gain(r0, sub, sub_regs)), 0L)
  expect_true(all(r0$calls[level == "cell" & called & cell %in% c30 & region == "chr3", state] == "cnloh"))
  # the oriented allele fraction of the arm gain is pulled towards 0.5 by the switch errors
  expect_lt(max(abs(fe$long[cell %in% arm & region == "chr2q", f] - 0.5)), 0.2)
  # window rule: arm 3:1 (8 of 8 at seed 1, 40 of 40 over seeds 1-5), 3:0 chromosome (8 of 8; 40 of 40), sub-arm 2:1 of
  # 40 Mb (2 of 8; 10 of 40: its windowed LLR is weak at this depth)
  ga = rep_gain(rw, arm, "chr2q")
  expect_gte(uniqueN(ga$cell), 6L)
  expect_true(all(ga$config %in% c("2:1", "3:1", "4:1")))
  expect_true(all(ga$config == gain_config(ga$wg_f)))
  expect_gte(uniqueN(rep_gain(rw, sub, sub_regs)$cell), 1L)
  g3 = rep_gain(rw, c30, "chr3")
  expect_gte(nrow(g3), 6L)
  expect_true(all(g3$config == "3:0" & g3$resolved == "window gain (was cnloh)"))
  expect_true(all(g3$gate_z > g3$gate_thr & g3$wg > 15))
  # CN-LOH (null depth) and loss carriers: no gain on their event chromosome
  expect_identical(nrow(rw$calls[level == "cell" & reportable & state == "gain" & cell %in% wg_carriers(sim, "cnloh") & chrom == "chr8"]), 0L)
  expect_identical(nrow(rw$calls[level == "cell" & reportable & state == "gain" & cell %in% wg_carriers(sim, "loss") & chrom == "chr22"]), 0L)
  expect_true(all(rw$calls[level == "cell" & called & cell %in% wg_carriers(sim, "cnloh") & region == "chr8", state] == "cnloh"))
  # cells without a planted event: at most one window gain
  clean = setdiff(sim$scn$cells$cell, unlist(lapply(wg_events$label, function(l) wg_carriers(sim, l))))
  expect_lte(nrow(rw$calls[level == "cell" & cell %in% clean & grepl("(^|; )window gain", resolved)]), 1L)
  # the null rows that pass are real gains the score-based null-cell selection kept (2:1 / 3:1 carriers)
  expect_true(all(rw$scores[is_null %in% TRUE & window_gain %in% TRUE, cell] %in% c(arm, sub)))
  # every window gain passes both conditions; every reportable gain in scope is a window gain
  wgr = rw$calls[level == "cell" & grepl("(^|; )window gain", resolved)]
  expect_true(all(wgr$called & (wgr$reportable | grepl("; extent ", wgr$resolved)) & wgr$state == "gain" & wgr$gate_z > wgr$gate_thr &
                    wgr$wg > 15))
  ins = rw$calls[level == "cell" & called & reportable & state == "gain" & !is.na(wg)]
  expect_true(all(grepl("(^|; )window gain", ins$resolved)))
  expect_true(all(rw$scores[window_gain %in% TRUE, paste(cell, region)] %in% paste(wgr$cell, wgr$region)))
  # scores, thresholds and null cells are those of the default run (the rule adds three score columns)
  expect_identical(noidx(rw$scores)[, c("wg", "wg_f", "window_gain") := NULL][], noidx(r0$scores))
  expect_identical(rw$thresholds, r0$thresholds); expect_identical(rw$cells, r0$cells)
  # events: nested window gains merge; the record and the run note
  ev = rw$events[level == "cell" & state == "gain" & cell %in% arm & chrom == "chr2"]
  expect_gte(uniqueN(ev$cell), 6L)
  expect_true(all(!is.na(ev$config)))
  expect_identical(rw$events, consolidate_calls(rw$calls, rw$regions))
  expect_identical(rw$null_fit$gain_rule, list(rule = "window", q = 0.99, w = 15, f = c(2 / 3, 0.75, 0.8), gain_gate = "dl", w2 = 5))
  nt = grep("^per-cell gains by the window rule", rw$notes, value = TRUE)
  expect_length(nt, 1L)
  expect_match(nt, sprintf("%d window gains", nrow(wgr)), fixed = TRUE)
  expect_match(nt, "reportable score-based gains switched off", fixed = TRUE)
  expect_error(wg_run(fe, gain_rule = "windows"), "gain_rule")
  expect_error(wg_run(fe, gain_rule = "window", gain_window_q = 1), "gain_window_q")
  expect_error(wg_run(fe, gain_rule = "window", gain_window_min = NA), "gain_window_min")
})

test_that("the window run is the default run with the step applied; with loh_label 'z' the LOH labels come after it", {
  skip_on_cran()
  fe = wg_features(); r0 = wg_default(); rw = wg_window()
  st = caller_states("normal")
  c1 = resolve_window_gain(r0$calls, rw$scores, q = 0.99, w = 15, tpar = r0$null_fit$tpar, params = r0$params, regions = r0$regions)
  expect_identical(rw$calls, label_config(window_gain_extent(c1, rw$scores, tpar = r0$null_fit$tpar, params = r0$params,
                                                             regions = r0$regions), rw$scores, st,
                                          "max", r0$params))
  rb = wg_run(fe, gain_rule = "window", loh_label = "z")
  expect_identical(rb$scores, rw$scores)
  ref = inherit_loh_label(label_config(window_gain_extent(resolve_loh_label(c1, rw$scores, tpar = r0$null_fit$tpar, params = r0$params),
                                                          rw$scores, tpar = r0$null_fit$tpar, params = r0$params, regions = r0$regions),
                                       rw$scores, st, "max",
                                       r0$params), rw$scores, tpar = r0$null_fit$tpar, params = r0$params, regions = r0$regions)
  expect_identical(rb$calls, ref)
  expect_identical(rb$events, consolidate_calls(ref, r0$regions))
  # the window gains are the same in both runs; the LOH labels act on the remaining loss / CN-LOH rows only
  w_ = grepl("(^|; )window gain", rw$calls$resolved)
  expect_identical(rb$calls[grepl("(^|; )window gain", resolved), .(cell, region, state, config)],
                   rw$calls[w_, .(cell, region, state, config)])
  # with the gain gate "z": the same window gains; gate_z / gate_thr hold the rule's bound on the rows in its scope
  rz = wg_run(fe, gain_rule = "window", gain_gate = "z")
  expect_identical(rz$calls[grepl("(^|; )window gain", resolved), .(cell, region, config)], rw$calls[w_, .(cell, region, config)])
  wz = rz$calls[!is.na(wg)]
  expect_equal(wz$gate_thr, depth_null_bounds(wz, rz$scores, 0.99, rz$null_fit$tpar, rz$params)$up)
  expect_identical(rz$null_fit$gain_rule$gain_gate, "z")
  expect_identical(event_fdr(rz)$info$gain_gate, "z")
})

test_that("update_allelic_features recomputes the gain columns without the masked atoms", {
  skip_on_cran()
  fe = wg_features(); sim = wg_sim()
  ex = fe$atoms[chrom == "chr2" & start >= 40e6, atom]
  fm = update_allelic_features(fe, ex)                     # win_f_gain unset: the features' own gain fractions
  expect_true(all(c("wag_f667", "wag_f750", "wag_f800") %in% names(fm$long)))
  expect_identical(fm$win_allelic$f_gain, fe$win_allelic$f_gain)
  expect_match(fm$win_allelic$note, "gain fractions 0.667/0.75/0.8")
  arm = wg_carriers(sim, "arm31")
  expect_lt(mean(fm$long[cell %in% arm & region == "chr2q", wag_f750]), mean(fe$long[cell %in% arm & region == "chr2q", wag_f750]))
  expect_gt(stats::cor(fm$long[region == "chr3", wag_f800], fe$long[region == "chr3", wag_f800]), 0.999)
  expect_identical(fm$long[region == "chr3", n_win], fe$long[region == "chr3", n_win])
  fx = update_allelic_features(wg_features(gain = FALSE), ex)
  expect_false(any(grepl("^wag_f", names(fx$long))))
})

# ---- null behaviour ------------------------------------------------------------------------------------------------

test_that("null: no event, the window rule passes far below 1 per 1,000 null rows; planted null-depth Wg passes at ~1 - q", {
  skip_on_cran()
  # a pure-null simulation with the same phasing and switch errors
  sim = simulate_scn(n_cells = 120, sex = "female", cell_types = c(epi = 0.5, fib = 0.5), depth = c(meanlog = log(20000), sdlog = 0.35),
                     events = NULL, multiplet_rate = 0, phase_block_mean = 1e9, switch_rate = 2e-4, block_flip_prob = 0, seed = 3)
  d = file.path(tempdir(), "wingain_null")
  unlink(d, recursive = TRUE)
  invisible(capture.output(suppressMessages(write_sim_dataset(sim, d))))
  fe = suppressWarnings(cell_features(d, cells = sim$scn$cells$cell, centromeres = wg_centromeres(sim$scn$bins), sex = "female",
                                      method = "celltype", classes = c("arm", "chrom", "20Mb", "50Mb"), params = wg_params()))
  r = wg_run(fe, gain_rule = "window")
  s = r$scores[!is.na(window_gain)]
  expect_gt(nrow(s), 2500L)
  rate = 1000 * sum(s$window_gain) / nrow(s)
  expect_lt(rate, 1)
  fc = null_false_calls(r$scores, r$calls)$rates
  expect_identical(sum(fc[stratum != "all", n_window_gain]), sum(r$scores[is_null %in% TRUE, window_gain %in% TRUE]))
  # fake features: null depth and null gain window columns (the null model of the windowed LLR)
  rg = fake_regions(tiles = c("20Mb" = 2e7, "50Mb" = 5e7))
  ff = wg_null_columns(fake_features(600, rg, seed = 11, hap_frac = 0.1), rg)
  p = modifyList(caller_defaults(), list(min_null_rows = 1000))
  rf = suppressWarnings(caller_normal(ff, params = p, regions = rg, n_draws = 500, pool_classes = character(), gain_rule = "window"))
  sf = rf$scores[!is.na(window_gain)]
  expect_gt(nrow(sf), 12000L)
  expect_lt(1000 * sum(sf$window_gain) / nrow(sf), 1)
  expect_lt(max(sf$wg), 15)
  # planted: every row's Wg at 30 with null depth; the depth condition alone passes about 1 - q of the rows
  s2 = copy(rf$scores)[, wag_f750 := 30]
  w2 = window_gain_rows(s2, 0.99, 15, rf$null_fit$tpar, rf$params)
  lvl = mean(w2$pass[w2$scope])
  expect_gt(lvl, 0.002); expect_lt(lvl, 0.02)
})

# ---- default off -----------------------------------------------------------------------------------------------

test_that("default off: gain_rule 'score' and win_f_gain unset or set leave features, scores and calls as they are", {
  skip_on_cran()
  fg = wg_features(gain = TRUE); fn = wg_features(gain = FALSE)
  gc = c("wag_f667", "wag_f750", "wag_f800")
  # features: the same table plus the gain columns, the same window record (plus f_gain)
  expect_identical(noidx(fg$long)[, (gc) := NULL][], noidx(fn$long))
  expect_identical(fg$win_allelic[c("rho", "f_grid", "windows")], fn$win_allelic[c("rho", "f_grid", "windows")])
  expect_null(fn$win_allelic$f_gain)
  expect_false(any(grepl("^wag_f", names(fn$long))))
  # caller_normal: explicit default arguments, other window arguments, with or without gain columns: the same result
  r0 = wg_default()
  rs = wg_run(fg, gain_rule = "score", gain_window_q = 0.5, gain_window_min = 0)
  expect_identical(rs, r0)
  rn = wg_run(fn)
  expect_identical(noidx(r0$scores)[, (gc) := NULL][], noidx(rn$scores))
  for (k in c("calls", "events", "thresholds", "cells", "null_fit", "notes")) expect_identical(r0[[k]], rn[[k]])
  expect_identical(r0$params[setdiff(names(r0$params), "win_f_gain")], rn$params[setdiff(names(rn$params), "win_f_gain")])
  new = c("wg", "wg_f", "window_gain", "gate_z", "gate_thr", "config")
  expect_false(any(new %in% names(r0$calls))); expect_false(any(c("wg", "wg_f", "window_gain") %in% names(r0$scores)))
  expect_null(r0$null_fit$gain_rule)
  # downstream accounting at the default: identical with or without the gain columns
  expect_identical(event_fdr(r0), event_fdr(rn))
  expect_identical(null_false_calls(r0$scores), null_false_calls(rn$scores))
  expect_false("window_gain_per_1000" %in% names(null_false_calls(r0$scores)$rates))
  expect_identical(null_false_calls(r0$scores, r0$calls), null_false_calls(r0$scores))
})

test_that("fallback: gain_rule 'window' without gain window columns keeps the score rule with a note and a warning", {
  skip_on_cran()
  fn = wg_features(gain = FALSE)
  rn = wg_run(fn)
  expect_warning(rf <- caller_normal(fn$long, regions = fn$regions, n_draws = 500, pool_classes = character(), gain_rule = "window",
                                     loh_label = "score"),
                 "gain_rule \"window\" not applied")
  for (k in c("calls", "events", "thresholds", "cells", "null_fit", "scores")) expect_identical(rf[[k]], rn[[k]])
  expect_true(any(grepl("^gain_rule \"window\" not applied", rf$notes)))
})

# ---- downstream: event_fdr, false calls, call_scn, writers, plot tracks ------------------------------------------

test_that("downstream of the window rule: event_fdr model p-values, false calls, call_scn, writers and cell tracks", {
  skip_on_cran()
  sim = wg_sim(); fe = wg_features()
  r0 = wg_default(); rw = wg_window()
  f0 = event_fdr(r0); fw = event_fdr(rw)
  expect_identical(fw$info$gain_rule, rw$null_fit$gain_rule)
  expect_null(f0$info$gain_rule)
  wr = fw$calls[level == "cell" & grepl("(^|; )window gain", resolved) & reportable]
  expect_equal(wr$p, 0.01 * pmin(1, 3 * exp(-wr$wg)))
  expect_true(all(!is.na(wr$q)))
  # the tested rows now include the 20 Mb tiles (m grows)
  expect_true("20Mb" %in% fw$calls[level == "cell" & !is.na(p), class])
  expect_gt(fw$info$m, f0$info$m)
  # an uncalled gain in the rule's scope is tested as not reportable (p = 1)
  ug = fw$calls[level == "cell" & !called & state == "gain" & !is.na(wg) & !is.na(p)]
  if (nrow(ug)) expect_true(all(ug$p == 1))
  # expected false: window gains of the null cells count as reportable gain calls of their class
  ef = fw$expected_false
  for (cl in c("arm", "20Mb", "chrom")) {
    n_cl = rw$calls[level == "cell" & called & reportable & state == "gain" & class == cl & chrom != "chrX", .N]
    expect_identical(ef[class == cl & state == "gain" & chrom_group == "A", n_called], n_cl)
  }
  # sub-chromosomal gains are reportable only through the rule (autosomes): no chrX rows for them
  expect_identical(nrow(ef[class %in% c("arm", "50Mb", "20Mb") & state == "gain" & chrom_group != "A"]), 0L)
  expect_identical(nrow(f0$expected_false[class %in% c("arm", "50Mb", "20Mb") & state == "gain"]), 0L)
  # null false calls: the rule's realised rate per class x stratum
  fc = null_false_calls(rw$scores, rw$calls)
  expect_true(all(c("n_window_gain", "window_gain_per_1000") %in% names(fc$rates)))
  nn = rw$scores[is_null %in% TRUE & window_gain %in% TRUE]
  expect_identical(fc$rates[stratum == "all", sum(n_window_gain)], nrow(nn))
  expect_identical(fc$rates[, .(class, stratum, n_null, n_called, per_1000)], null_false_calls(r0$scores)$rates)
  # call_scn on the extraction directory: the one switch sets the gain fractions, the features carry their columns
  p = caller_defaults(); p$win_f_gain = numeric()
  p$normal = utils::modifyList(normal_arg_defaults(), list(gain_rule = "window", loh_label = "score", n_draws = 500, pool_classes = character()))
  res = suppressWarnings(call_scn(wg_dir(), "normal", cells = sim$scn$cells$cell, sex = "female", params = p, embedding = FALSE,
                                  verbose = FALSE, centromeres = wg_centromeres(sim$scn$bins), classes = c("arm", "chrom", "20Mb", "50Mb")))
  expect_true(any(grepl("win_f_gain set to 2/3, 3/4, 0.8", res$notes)))
  expect_identical(res$params$win_f_gain, c(2 / 3, 0.75, 0.8))
  expect_identical(res$params$normal$gain_rule, "window")
  expect_identical(res$calls[level == "cell", .(cell, region, state, called, reportable, wg, config)],
                   rw$calls[, .(cell, region, state, called, reportable, wg, config)])
  expect_true(all(c("n_window_gain", "window_gain_per_1000") %in% names(res$false_calls)))
  nc = res$calls[level == "cell" & called & reportable, .N, by = cell]
  expect_identical(res$cells$n_calls[match(nc$cell, res$cells$cell)], nc$N)
  out = file.path(tempdir(), "window_gain_out")
  unlink(out, recursive = TRUE)
  write_scphasedcn(res, out)
  cl = fread(file.path(out, "calls.tsv")); evt = fread(file.path(out, "events.tsv"))
  expect_true(all(c("wg", "wg_f", "gate_z", "gate_thr", "config") %in% names(cl)))
  expect_gte(nrow(cl[grepl("window gain", resolved) & !grepl("no window gain", resolved)]), 20L)
  expect_true(all(c("2:1", "3:0") %in% evt[state == "gain", config]))
  sm = fread(file.path(out, "summary.tsv"))
  expect_true(all(paste0(c("chrom", "arm", "50Mb", "20Mb"), "|window_gain_per_1000") %in% sm$item))
  rp = caller_params(file.path(out, "params.yaml"))
  expect_equal(rp$win_f_gain, c(2 / 3, 0.75, 0.8))
  expect_identical(win_gain_grid(rp), c(2 / 3, 0.75, 0.8))
  expect_identical(rp$normal$gain_rule, "window")
  # precomputed features without gain columns: the switch cannot add them; the rule falls back with a warning
  fn = wg_features(gain = FALSE)
  expect_warning(call_scn(wg_dir(), "normal", features = fn, params = p, embedding = FALSE, verbose = FALSE),
                 "gain_rule \"window\" not applied")
  # cell tracks: a 3:0 window gain is drawn as an allele-specific gain, a 3:1 one as an ordinary gain
  e30 = rw$events[level == "cell" & config %in% "3:0" & chrom == "chr3"][1]
  tr = cell_tracks(list(win = fe$win, votes = fe$votes, atoms = fe$atoms), rw, cells = e30$cell)
  fit = tr$fit[chrom == "chr3" & label != "neutral"]
  expect_true(any(fit$label == "gain_as" & fit$state == "3:0") && !any(fit$label == "gain"))
  e31 = rw$events[level == "cell" & state == "gain" & config %in% "3:1"][1]
  tr = cell_tracks(list(win = fe$win, votes = fe$votes, atoms = fe$atoms), rw, cells = e31$cell)
  expect_true(all(tr$fit[chrom == e31$chrom & label != "neutral", label] == "gain"))
})

test_that("the window gain keys round-trip through caller.yaml and params.yaml", {
  pf = caller_params()
  expect_identical(pf$win_f_gain, c(0.667, 0.75, 0.8))
  expect_identical(pf$normal$gain_rule, "auto")
  expect_identical(pf$normal$gain_window_q, 0.99)
  expect_identical(pf$normal$gain_window_min, 15)
  expect_identical(normal_arg_defaults()[c("gain_rule", "gain_window_q", "gain_window_min")],
                   list(gain_rule = "auto", gain_window_q = 0.99, gain_window_min = 15))
  tf = tempfile(fileext = ".yaml")
  writeLines(c("win_f_gain: [0.667, 0.75, 0.8]", "normal:", "  gain_rule: \"window\"", "  gain_window_q: 0.95", "  gain_window_min: 10"), tf)
  p = caller_params(tf)
  expect_equal(p$win_f_gain, c(0.667, 0.75, 0.8))
  expect_identical(win_gain_grid(p), c(2 / 3, 0.75, 0.8))              # 0.667 means 2/3
  expect_identical(p$normal$gain_rule, "window")
  expect_identical(c(p$normal$gain_window_q, p$normal$gain_window_min), c(0.95, 10))
  expect_identical(p$normal$loh_label, "z")
  y = parse_simple_yaml(readLines(tf))                          # the fallback parser reads them the same way
  expect_equal(block_params(y$normal, normal_arg_defaults(), "normal"), p$normal)
  expect_equal(coerce_param(y$win_f_gain, numeric()), p$win_f_gain)
  expect_identical(coerce_param(parse_simple_yaml("win_f_gain: []")$win_f_gain, numeric()), numeric())
  tf2 = tempfile(fileext = ".yaml")                             # params.yaml of a run reads back
  writeLines(yaml_lines(p), tf2)
  expect_equal(caller_params(tf2)[c("win_f_gain", "normal")], p[c("win_f_gain", "normal")])
  writeLines(yaml_lines(caller_defaults()), tf2)
  expect_identical(caller_params(tf2)$win_f_gain, c(0.667, 0.75, 0.8))
})
