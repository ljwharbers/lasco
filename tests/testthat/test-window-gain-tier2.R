# test-window-gain-tier2.R: the second tier of the per-cell window gain rule (caller_normal(gain_window_min2 = 3):
# chromosome gains called by the combined score, with the depth condition and a weak windowed gain LLR;
# resolve_window_gain(), window_gain_extent(), window_gain_note(), event_fdr(), null_false_calls()) and the condition of
# gain_rule "auto" (the window rule only when the windowed term is the chromosome-scale one).
# Fixtures: hand-made scores and calls (N(0, 1) depth null), fake_features() of helper-caller.R with the null gain
# window columns of helper-window-gain.R (wg_null_columns()).

# a data.table without its secondary indices (auto-indexing of subsets adds them; they are not data)
t2_noidx = function(x) { x = copy(x); setattr(x, "index", NULL); x }

# ---- hand-made scores and calls (sd_null 0.2: depth bound max(0.57 / 0.4, qnorm(0.99)) = 2.326) -----------------

t2h = function() {
  reg = c("chr1", "chr2", "chr3", "chr4", "chr5", "chr6", "chr7", "chr9", "chr10", "chr11p", "chr12")
  wg = c(10, 4, 10, 10, 10, 20, 10, 10, 10, 10, 12)
  sc = data.table(cell = "c1", region = reg, class = c(rep("chrom", 9), "arm", "chrom"),
                  chrom = sub("p$", "", reg), stratum = "s", sd_null = 0.2,
                  z = c(5, 5, 1, 5, 5, 5, 5, 5, 5, 5, 5),
                  wag_f667 = wg, wag_f750 = wg - 1, wag_f800 = wg - 2,
                  wal_f980 = c(-50, -50, -50, -50, -50, -50, -50, 80, -50, -50, -50),
                  state_comb = c("gain", "gain", "gain", "gain", "loss", "gain", "gain", "gain", "gain", "gain", "gain"),
                  s_comb = c(20, 20, 20, 3, 20, 20, 20, 20, -1, 20, 1),
                  thr_s_comb = c(4, 4, 4, 4, 4, 4, 4, 4, -2, 4, -2),
                  eligible = TRUE, allelic_ok = TRUE, n_hap = 100, fold = 1L, f = 0.5)
  # call rows: every row but chr4 (its score is below the threshold and its best state is gain: an uncalled row the
  # calls table would hold too; left out to show that tier 2 adds no row)
  x = sc[region != "chr4", .(cell, region, class, chrom, start = NA_real_, end = NA_real_, state = state_comb, score = s_comb,
                             thr = thr_s_comb, called = above_thr(s_comb, thr_s_comb), level = "cell", source = "cell",
                             reportable = class == "chrom", resolved = NA_character_, stratum, fold, z, f, n_hap)]
  # chr7: a chromosome gain resolve_nested() switched off for a stronger nested CN-LOH
  x[region == "chr7", `:=`(reportable = FALSE, resolved = "nested chr7p cnloh")]
  list(calls = x, scores = sc)
}

test_that("tier 2: score-called chromosome gains with the depth condition and wg above w2; texts, flags, config", {
  h = t2h()
  wr = window_gain_rows(h$scores, 0.99, 15, NULL, caller_defaults(), 5)
  expect_identical(setNames(wr$tier, h$scores$region),
                   c(chr1 = 2L, chr2 = NA, chr3 = NA, chr4 = NA, chr5 = NA, chr6 = 1L, chr7 = 2L, chr9 = 2L, chr10 = NA, chr11p = NA,
                     chr12 = 2L))
  expect_identical(wr$pass, !is.na(wr$tier))
  r = resolve_window_gain(h$calls, h$scores, q = 0.99, w = 15, w2 = 5)
  by = function(reg, col) r[region == reg][[col]]
  # passing tier 2: reportable gains with the tier's text, the window columns and the configuration of wg_f
  for (reg in c("chr1", "chr12")) {
    expect_identical(c(by(reg, "state"), by(reg, "resolved"), by(reg, "config")), c("gain", "score gain, window support", "2:1"))
    expect_true(by(reg, "called") && by(reg, "reportable"))
  }
  expect_equal(c(by("chr1", "wg"), by("chr1", "wg_f"), by("chr1", "gate_z"), by("chr1", "gate_thr")),
               c(10, 2 / 3, 5, qnorm(0.99)))
  expect_identical(c(by("chr9", "resolved"), by("chr9", "config")), c("score gain, window support", "3:0"))   # LOH window term
  # a gain switched off by the nesting rule: the tier reports it, the text is appended
  expect_identical(by("chr7", "resolved"), "nested chr7p cnloh; score gain, window support")
  expect_true(by("chr7", "reportable"))
  # tier 1 as before
  expect_identical(by("chr6", "resolved"), "window gain")
  # failing: wg 4 <= 5, depth z 1, an arm (no tier 2), a loss call (not a gain of the score): as without the tier
  for (reg in c("chr2", "chr3", "chr11p")) {
    expect_identical(by(reg, "resolved"), "no window gain"); expect_false(by(reg, "reportable")); expect_true(by(reg, "called"))
  }
  expect_identical(c(by("chr5", "state"), by("chr5", "resolved")), c("loss", NA))
  expect_true(by("chr5", "reportable"))
  # not called by the score (chr4: below its threshold, not in the calls; chr10: score -1 against thr -2, i.e. not above
  # max(thr, 0)): no tier 2, nothing added
  expect_false("chr4" %in% r$region)
  expect_false(by("chr10", "called")); expect_true(is.na(by("chr10", "resolved")))
  # the threshold: wg 10 is not above 10, wg 12 is
  r10 = resolve_window_gain(h$calls, h$scores, q = 0.99, w = 15, w2 = 10)
  expect_identical(r10[region %in% c("chr1", "chr12"), resolved], c("no window gain", "score gain, window support"))
  # off: Inf (the default of the helper) or w2 = w give the rule without the tier
  r0 = resolve_window_gain(h$calls, h$scores, q = 0.99, w = 15)
  expect_identical(resolve_window_gain(h$calls, h$scores, q = 0.99, w = 15, w2 = Inf), r0)
  expect_identical(resolve_window_gain(h$calls, h$scores, q = 0.99, w = 15, w2 = 15), r0)
  expect_identical(r0[region %in% c("chr1", "chr9", "chr12"), resolved], rep("no window gain", 3))
  expect_identical(r0[region == "chr7", resolved], "nested chr7p cnloh; no window gain")
  expect_false(any(grepl("score gain", r0$resolved)))
  # scores without state_comb (no score call to confirm): no tier 2
  expect_identical(window_gain_rows(h$scores[, !"state_comb"], 0.99, 15, NULL, caller_defaults(), 5)$tier,
                   ifelse(h$scores$region == "chr6", 1L, NA_integer_))
  expect_error(resolve_window_gain(h$calls, h$scores, w2 = -1), "w2 must be")
  expect_error(resolve_window_gain(h$calls, h$scores, w2 = NA_real_), "w2 must be")
})

test_that("tier 2: the extent rule treats a second-tier chromosome gain like a first-tier one; the run note counts it", {
  h = t2h()
  sc = rbind(h$scores[region == "chr1"],
             data.table(cell = "c1", region = c("chr1p", "chr1q"), class = "arm", chrom = "chr1", stratum = "s", sd_null = 0.2,
                        z = c(5, 0.5), wag_f667 = c(20, 2), wag_f750 = c(19, 1), wag_f800 = c(18, 0), wal_f980 = -50,
                        state_comb = "neutral", s_comb = -5, thr_s_comb = 4, eligible = TRUE, allelic_ok = TRUE, n_hap = 100,
                        fold = 1L, f = 0.5))
  x = h$calls[region == "chr1"]
  r = resolve_window_gain(x, sc, q = 0.99, w = 15, w2 = 5)
  expect_identical(r[, .(region, resolved, reportable)],
                   data.table(region = c("chr1", "chr1p"), resolved = c("score gain, window support", "window gain"), reportable = TRUE))
  # one passing arm, the other without a depth gain: reported at the arm's extent (w2 given, or the scores' verdicts)
  e = window_gain_extent(r, sc, w2 = 5)
  expect_identical(e[region == "chr1", .(resolved, reportable, called)],
                   data.table(resolved = "score gain, window support; extent chr1p", reportable = FALSE, called = TRUE))
  expect_true(e[region == "chr1p", reportable])
  sw = copy(sc)[, window_gain := window_gain_rows(sc, 0.99, 15, NULL, caller_defaults(), 5)$pass]
  expect_identical(window_gain_extent(r, sw), e)
  # without the tier the chromosome row is not a window gain: the extent rule leaves it alone
  expect_identical(window_gain_extent(r, sc), r)
  # run note: one window gain (the arm), one second-tier gain; the chromosome reported at arm level is not switched off
  nt = window_gain_note(x, e, 0.99, 15, c(2 / 3, 0.75, 0.8), 5)
  expect_match(nt, "1 window gains (arm 1); 1 chromosome gains of the second tier", fixed = TRUE)
  expect_match(nt, "above gain_window_min2 5); 0 reportable score-based gains switched off; 1 chromosome window gains reported at arm level",
               fixed = TRUE)
  expect_match(window_gain_note(x, e, 0.99, 15, c(2 / 3, 0.75, 0.8)), "second tier off", fixed = TRUE)
})

# a second-tier chromosome gain whose q arm carries the depth (z 8.4, windowed gain LLR 9.7: fails tier 1, w 15)
# while p shows none (z -0.3); sd_null 0.2: depth bound 2.326 at q 0.99
t2arm = function(zp = -0.3, wq = 9.7, q_called = TRUE) {
  rg = data.table(region = c("chr16", "chr16p", "chr16q", "50Mb|chr16:50000000", "20Mb|chr16:20000000"),
                  class = c("chrom", "arm", "arm", "50Mb", "20Mb"), chrom = "chr16",
                  start = c(0, 0, 38.3e6, 50e6, 20e6), end = c(90.3e6, 36.3e6, 90.3e6, 90.3e6, 40e6))
  sc = data.table(cell = "c1", region = rg$region, class = rg$class, chrom = "chr16", stratum = "s", sd_null = 0.2,
                  z = c(6.5, zp, 8.4, 8, 0), wag_f667 = c(3.1, 1, wq, 9, 1), wag_f750 = c(2, 0, wq - 1, 8, 0),
                  wag_f800 = c(1, 0, wq - 2, 7, 0), wal_f980 = -50,
                  state_comb = c("gain", "neutral", "gain", "gain", "neutral"), s_comb = c(3.18, -4, 6.2, 5, -3),
                  thr_s_comb = c(-1.8, 2, 2, 4.7, 9), eligible = TRUE, allelic_ok = TRUE, n_hap = 300, fold = 1L, f = 0.6)
  x = sc[state_comb == "gain" & (q_called | region != "chr16q"),
         .(cell, region, class, chrom, state = state_comb, score = s_comb, thr = thr_s_comb, called = above_thr(s_comb, thr_s_comb),
           level = "cell", source = "cell", reportable = class == "chrom", resolved = NA_character_, stratum, fold, z, f, n_hap)]
  x = add_coords(x, rg)
  list(calls = x, scores = sc, regions = rg)
}

test_that("tier 2: a one-arm gain that passes only as a chromosome is reported at the arm's extent with the arm's scores", {
  h = t2arm()
  wr = window_gain_rows(h$scores, 0.99, 15, NULL, caller_defaults(), 3)
  expect_identical(setNames(wr$tier, h$scores$region),
                   c(chr16 = 2L, chr16p = NA, chr16q = NA, `50Mb|chr16:50000000` = NA, `20Mb|chr16:20000000` = NA))
  r = resolve_window_gain(h$calls, h$scores, q = 0.99, w = 15, w2 = 3, regions = h$regions)
  expect_identical(r[region == "chr16", resolved], "score gain, window support")
  expect_identical(r[region == "chr16q", .(resolved, reportable)], data.table(resolved = "no window gain", reportable = FALSE))
  e = window_gain_extent(r, h$scores, w2 = 3, regions = h$regions)
  # the chromosome stays called, is not reportable and points at the arm
  expect_identical(e[region == "chr16", .(resolved, reportable, called)],
                   data.table(resolved = "score gain, window support; extent chr16q", reportable = FALSE, called = TRUE))
  # the arm reports the gain with its own score and threshold, window columns and configuration
  q = e[region == "chr16q"]
  expect_identical(q[, .(state, called, reportable, resolved, config)],
                   data.table(state = "gain", called = TRUE, reportable = TRUE,
                              resolved = "no window gain; second-tier gain of chr16 at this arm", config = "2:1"))
  expect_equal(c(q$score, q$thr, q$wg, q$wg_f, q$gate_z, q$gate_thr), c(6.2, 2, 9.7, 2 / 3, 8.4, qnorm(0.99)))
  # one event, with the arm's extent and score
  ev = consolidate_calls(e, h$regions, min_overlap = 0.5)
  expect_identical(ev[, .(chrom, start, end, state, top_region, score)],
                   data.table(chrom = "chr16", start = 38.3e6, end = 90.3e6, state = "gain", top_region = "chr16q", score = 6.2))
  # nothing else changes
  expect_identical(t2_noidx(e[!region %in% c("chr16", "chr16q")]), t2_noidx(r[!region %in% c("chr16", "chr16q")]))
  # the scores' verdicts and window columns (caller_normal()) give the same
  sw = copy(h$scores)[, `:=`(window_gain = fifelse(wr$scope, wr$pass, NA), wg = wr$wg, wg_f = wr$wg_f)]
  expect_identical(t2_noidx(window_gain_extent(r, sw, w2 = 3, regions = h$regions)), t2_noidx(e))
  # without w2 (Inf, the default here) the second-tier gain stays a chromosome event
  expect_identical(t2_noidx(window_gain_extent(r, h$scores, regions = h$regions)), t2_noidx(r))
  # the run note counts it
  nt = window_gain_note(h$calls, e, 0.99, 15, c(2 / 3, 0.75, 0.8), 3)
  expect_match(nt, "1 chromosome window gains reported at arm level (one arm passes, or for a second-tier gain one arm carries it (1)",
               fixed = TRUE)
})

test_that("tier 2 extent: an arm the calls lack is added; a real whole-chromosome gain stays a chromosome event", {
  # the q arm's best state neutral (not in the calls): added from the scores, with its coordinates
  h = t2arm(q_called = FALSE)
  r = resolve_window_gain(h$calls, h$scores, q = 0.99, w = 15, w2 = 3, regions = h$regions)
  expect_false("chr16q" %in% r$region)
  e = window_gain_extent(r, h$scores, w2 = 3, regions = h$regions)
  q = e[region == "chr16q"]
  expect_identical(q[, .(state, called, reportable, resolved, start, end, score, thr)],
                   data.table(state = "gain", called = TRUE, reportable = TRUE, resolved = "second-tier gain of chr16 at this arm",
                              start = 38.3e6, end = 90.3e6, score = 6.2, thr = 2))
  expect_identical(e$region, h$scores$region[h$scores$region %in% e$region])   # rows in the order of the scores
  expect_false(e[region == "chr16", reportable])
  # both arms with a depth gain (p: z 5): a whole-chromosome gain, reported as the chromosome
  b = t2arm(zp = 5)
  rb = resolve_window_gain(b$calls, b$scores, q = 0.99, w = 15, w2 = 3, regions = b$regions)
  expect_identical(t2_noidx(window_gain_extent(rb, b$scores, w2 = 3, regions = b$regions)), t2_noidx(rb))
  # the arm's windowed support not above w2: it does not carry the gain, the chromosome stays
  w = t2arm(wq = 2.5)
  rw = resolve_window_gain(w$calls, w$scores, q = 0.99, w = 15, w2 = 3, regions = w$regions)
  expect_identical(t2_noidx(window_gain_extent(rw, w$scores, w2 = 3, regions = w$regions)), t2_noidx(rw))
  # a first-tier chromosome gain without a passing arm is left alone (only second-tier gains are narrowed this way)
  f = t2arm()
  f$scores[region == "chr16", `:=`(wag_f667 = 20)]
  rf = resolve_window_gain(f$calls, f$scores, q = 0.99, w = 15, w2 = 3, regions = f$regions)
  expect_identical(rf[region == "chr16", resolved], "window gain")
  expect_identical(t2_noidx(window_gain_extent(rf, f$scores, w2 = 3, regions = f$regions)), t2_noidx(rf))
})

# the calls of t2arm() with the q arm and its 50 Mb tile called CN-LOH (tile z `zt`), through the label steps of
# caller_normal() in its order
t2loh = function(loh_label = "z", w2_extent = 3, zt = 0, state = "cnloh") {
  h = t2arm()
  loh = c("chr16q", "50Mb|chr16:50000000")
  h$scores[region %in% loh, state_comb := state][region == loh[2], z := zt]
  h$calls[region %in% loh, `:=`(state = ..state, reportable = TRUE)]
  r = resolve_window_gain(h$calls, h$scores, q = 0.99, w = 15, w2 = 3, regions = h$regions)
  if (loh_label == "z") r = resolve_loh_label(r, h$scores, q = 0.8)
  r = window_gain_extent(r, h$scores, w2 = w2_extent, regions = h$regions)
  r = label_config(r, h$scores, caller_states("normal"))
  if (loh_label == "z") r = inherit_loh_label(r, h$scores, regions = h$regions)
  list(calls = r, scores = h$scores, events = consolidate_calls(r, h$regions, min_overlap = 0.5))
}

test_that("tier 2 extent: an arm called LOH and relabelled gain by its depth stays an LOH row (3:0), one event with its tiles", {
  for (s in c("cnloh", "loss")) {
    x = t2loh(state = s)
    q = x$calls[region == "chr16q"]
    expect_identical(q[, .(state, called, reportable, config, resolved)],
                     data.table(state = "gain", called = TRUE, reportable = TRUE, config = "3:0",
                                resolved = sprintf("label %s > gain; second-tier gain of chr16 at this arm", s)), info = s)
    # its tile, CN-LOH by its own z, takes the arm's label: one event, the arm's
    tl = x$calls[region == "50Mb|chr16:50000000"]
    expect_identical(tl[, .(state, config)], data.table(state = "gain", config = "3:0"), info = s)
    expect_match(tl$resolved, "(nested in chr16q)", fixed = TRUE)
    expect_identical(x$events[, .(start, end, state, top_region, config, n_regions)],
                     data.table(start = 38.3e6, end = 90.3e6, state = "gain", top_region = "chr16q", config = "3:0", n_regions = 2L))
  }
  # as many events as when the gain stays on the chromosome (no second tier in the extent rule)
  expect_identical(nrow(t2loh(w2_extent = Inf)$events), 1L)
  # an arm that is not an LOH row keeps the configuration of its gain fraction, also with the label columns there
  h = t2arm()
  r = resolve_loh_label(resolve_window_gain(h$calls, h$scores, w2 = 3, regions = h$regions), h$scores, q = 0.8)
  expect_identical(window_gain_extent(r, h$scores, w2 = 3, regions = h$regions)[region == "chr16q", config], "2:1")
})

test_that("tier 2 extent with loh_label 'score': the CN-LOH arm reports the gain as 3:0, its tile keeps its own label", {
  x = t2loh("score")
  expect_identical(x$calls[region == "chr16q", .(state, config, resolved)],
                   data.table(state = "gain", config = "3:0", resolved = "second-tier gain of chr16 at this arm (was cnloh)"))
  # no label inheritance with "score": two events, as many as with the gain on the chromosome
  expect_identical(x$events[order(start), .(state, top_region, config)],
                   data.table(state = c("gain", "cnloh"), top_region = c("chr16q", "50Mb|chr16:50000000"), config = c("3:0", "2:0")))
  y = t2loh("score", w2_extent = Inf)
  expect_identical(y$events[order(start), .(state, top_region)],
                   data.table(state = c("gain", "cnloh"), top_region = c("chr16", "chr16q")))
  # an arm that passes the first tier gives the same
  h = t2arm(wq = 20)
  loh = c("chr16q", "50Mb|chr16:50000000")
  h$scores[region %in% loh, state_comb := "cnloh"][region == loh[2], z := 0]
  h$calls[region %in% loh, `:=`(state = "cnloh", reportable = TRUE)]
  r = resolve_window_gain(h$calls, h$scores, w2 = 3, regions = h$regions)
  r = label_config(window_gain_extent(r, h$scores, w2 = 3, regions = h$regions), h$scores, caller_states("normal"))
  expect_identical(consolidate_calls(r, h$regions, min_overlap = 0.5)[order(start), .(state, top_region, config)],
                   x$events[order(start), .(state, top_region, config)])
})

test_that("null_false_calls counts a second-tier gain reported at an arm once, on the arm", {
  h = t2arm()
  wr = window_gain_rows(h$scores, 0.99, 15, NULL, caller_defaults(), 3)
  sc = copy(h$scores)[, `:=`(is_null = TRUE, call_s_comb = region == "chr16", window_gain = fifelse(wr$scope, wr$pass, NA),
                             wg = wr$wg, wg_f = wr$wg_f)]
  r = resolve_window_gain(h$calls, sc, w2 = 3, regions = h$regions)
  e = window_gain_extent(r, sc, w2 = 3, regions = h$regions)
  cnt = function(fc) fc$rates[stratum == "all", .(class, n_called, n_window_gain, n_window_gain2)]
  # on the chromosome while it is reported there
  f0 = null_false_calls(sc, r)
  expect_identical(cnt(f0)[class == "chrom", c(n_window_gain, n_window_gain2)], c(1L, 1L))
  expect_identical(cnt(f0)[class == "arm", c(n_window_gain, n_window_gain2)], c(0L, 0L))
  expect_identical(f0$events[state == "gain", arm_calls_per_cell], 0)
  # reported at the arm: there, and in the arm calls per cell; the combined score's count stays on its row
  f1 = null_false_calls(sc, e)
  expect_identical(cnt(f1)[class == "chrom", c(n_called, n_window_gain, n_window_gain2)], c(1L, 0L, 0L))
  expect_identical(cnt(f1)[class == "arm", c(n_called, n_window_gain, n_window_gain2)], c(0L, 1L, 1L))
  expect_identical(sum(cnt(f1)$n_window_gain), 1L)
  expect_identical(f1$rates[class == "arm" & stratum == "all", window_gain_per_1000], 500)
  expect_identical(f1$events[state %in% c("any", "gain"), arm_calls_per_cell], c(1, 1))
  expect_identical(f1$events[state %in% c("loss", "cnloh"), arm_calls_per_cell], c(0, 0))
  # the arm is no null row: the gain stays counted on the chromosome
  f2 = null_false_calls(copy(sc)[region == "chr16q", is_null := FALSE], e)
  expect_identical(cnt(f2)[, sum(n_window_gain)], 1L)
  expect_identical(cnt(f2)[class == "chrom", n_window_gain], 1L)
})

test_that("null_false_calls counts both tiers as window gains and the second tier apart", {
  sc = data.table(cell = c("n1", "n2", "n3", "n4"), region = "chr1", class = "chrom", chrom = "chr1", stratum = "s",
                  state_comb = c("gain", "neutral", "gain", "neutral"), call_s_comb = c(TRUE, FALSE, TRUE, FALSE),
                  is_null = TRUE, window_gain = c(TRUE, TRUE, FALSE, FALSE))
  cl = data.table(cell = c("n1", "n2", "n3"), region = "chr1", class = "chrom", state = "gain", called = TRUE, level = "cell",
                  resolved = c("score gain, window support", "window gain", "no window gain"))
  fc = null_false_calls(sc, cl)$rates[stratum == "all"]
  expect_identical(c(fc$n_null, fc$n_called, fc$n_window_gain, fc$n_window_gain2), c(4L, 2L, 2L, 1L))
  expect_equal(fc$window_gain_per_1000, 500)
  expect_identical(null_false_calls(sc)$rates[stratum == "all", n_window_gain2], NA_integer_)   # tier unknown without calls
  expect_identical(names(null_false_calls(sc, cl)$rates),
                   c("class", "stratum", "n_null", "n_called", "per_1000", "n_window_gain", "n_window_gain2", "window_gain_per_1000"))
})

# ---- caller_normal on fake features: planted chromosome gains with weak windowed support ----------------------

t2_cache = new.env()
# 300 cells, null gain window columns; cells 1-12 carry a chr8 gain (depth and oriented votes at 2/3) whose windowed
# gain LLR is set to 8 (between gain_window_min2 and gain_window_min)
t2_fake = function() {
  if (is.null(t2_cache$ff)) {
    rg = fake_regions(tiles = c("20Mb" = 2e7))
    ff = wg_null_columns(fake_features(300, rg, events = data.table(cell = 1:12, region = "chr8", state = "gain"), seed = 3,
                                       hap_frac = 0.1), rg)
    ff[cell %in% sprintf("cell_%04d", 1:12) & region == "chr8", wag_f667 := 8]
    t2_cache$ff = ff; t2_cache$rg = rg
  }
  list(ff = t2_cache$ff, rg = t2_cache$rg)
}
t2_run = function(...) {
  f = t2_fake()
  suppressWarnings(caller_normal(f$ff, regions = f$rg, n_draws = 500, pool_classes = character(), ...))
}

test_that("caller_normal: the default tier 2 reports the planted gains; Inf or gain_window_min switch it off", {
  skip_on_cran()
  rd = t2_run(gain_rule = "window")
  rI = t2_run(gain_rule = "window", gain_window_min2 = Inf)
  r15 = t2_run(gain_rule = "window", gain_window_min2 = 15)
  car = sprintf("cell_%04d", 1:12)
  t2 = rd$calls[level == "cell" & grepl("(^|; )score gain, window support", resolved)]
  expect_gte(nrow(t2[cell %in% car & region == "chr8" & called & reportable & state == "gain"]), 8L)     # 9 of 12 at this seed
  expect_true(all(t2$class == "chrom" & t2$wg > 3 & t2$wg <= 15 & t2$gate_z > t2$gate_thr & t2$score > pmax(t2$thr, 0)))
  expect_true(all(t2$config %in% c("2:1", "3:1", "4:1", "3:0")))
  # off: the planted gains are not reportable; Inf and gain_window_min give the same result
  expect_identical(nrow(rI$calls[level == "cell" & cell %in% car & region == "chr8" & reportable & state == "gain"]), 0L)
  for (k in c("calls", "events", "scores", "thresholds", "cells", "notes")) expect_identical(r15[[k]], rI[[k]])
  expect_identical(rI$null_fit$gain_rule$w2, Inf); expect_identical(rd$null_fit$gain_rule$w2, 3)
  # the tier changes the calls of the cell x chromosome pairs of its rows only; scores (verdicts aside), thresholds
  # and null cells are those of the run without it
  kk = function(x) paste(x$cell, x$chrom)
  oth = function(r) { cc = r$calls[level == "cell"]; cc[!kk(cc) %in% kk(t2)] }
  expect_identical(oth(rd), oth(rI))
  expect_identical(t2_noidx(rd$scores)[, window_gain := NULL][], t2_noidx(rI$scores)[, window_gain := NULL][])
  expect_identical(rd$thresholds, rI$thresholds); expect_identical(rd$cells, rI$cells)
  expect_setequal(rd$scores[window_gain %in% TRUE & wg <= 15, paste(cell, region)], paste(t2$cell, t2$region))
  # the run note
  nt = grep("^per-cell gains by the window rule", rd$notes, value = TRUE)
  expect_match(nt, sprintf("%d chromosome gains of the second tier", nrow(t2)), fixed = TRUE)
  expect_match(grep("^per-cell gains by the window rule", rI$notes, value = TRUE), "second tier off", fixed = TRUE)
  # argument checks
  expect_error(t2_run(gain_rule = "window", gain_window_min2 = -1), "gain_window_min2")
  expect_error(t2_run(gain_rule = "window", gain_window_min2 = c(1, 2)), "gain_window_min2")
})

test_that("caller_normal(gain_at_arm = FALSE): second-tier gains stay chromosome gains, the calls and events of 0.2.2", {
  skip_on_cran()
  # the planted chr8 gain on the q arm too (windowed gain LLR 8 on both rows, p balanced)
  rg = t2_fake()$rg
  car = sprintf("cell_%04d", 1:12)
  ff = wg_null_columns(fake_features(300, rg, events = CJ(cell = 1:12, region = c("chr8", "chr8q"))[, state := "gain"], seed = 3,
                                     hap_frac = 0.1), rg)
  ff[cell %in% car & region %in% c("chr8", "chr8q"), wag_f667 := 8]
  run = function(...) suppressWarnings(caller_normal(ff, regions = rg, n_draws = 500, pool_classes = character(), gain_rule = "window", ...))
  r1 = run(gain_at_arm = TRUE); r0 = run(gain_at_arm = FALSE)
  at_arm = r1$calls[grepl("second-tier gain of chr8 at this arm", resolved), cell]
  expect_length(at_arm, 6L)
  # the reference: the same run without any extent step (no gain here has a passing arm, so 0.2.2 narrows nothing)
  rn = local({
    local_mocked_bindings(window_gain_extent = function(calls, ...) calls)
    run()
  })
  for (k in c("calls", "events", "scores", "thresholds", "cells")) expect_identical(t2_noidx(r0[[k]]), t2_noidx(rn[[k]]), info = k)
  # and values of lasco 0.2.2 on this input: the nine second-tier gains, reported as the chromosome
  g = r0$calls[called & reportable]
  expect_identical(g[, .(cell, region, state)], data.table(cell = car[c(1, 2, 4:10)], region = "chr8", state = "gain"))
  expect_equal(sum(g$score), 181.5764454595, tolerance = 1e-6)      # the sum differs by ~1e-9 (relative) between platforms
  expect_identical(r0$events[, .(cell, state, top_region)], g[, .(cell, state, top_region = region)])
})

test_that("event_fdr: a second-tier gain is tested as a score call, a first-tier gain by the model p-value", {
  skip_on_cran()
  rd = t2_run(gain_rule = "window")
  f = event_fdr(rd)
  expect_identical(f$info$gain_rule$w2, 3)
  # an object of the earlier class (a result.rds of scphasedcn read with readRDS()) is relabelled, same result
  old = rd; class(old)[class(old) == "lasco"] = "scphasedcn"
  expect_identical(event_fdr(old)$calls, f$calls)
  t2 = f$calls[level == "cell" & grepl("(^|; )score gain, window support", resolved) & reportable]
  expect_gt(nrow(t2), 0L)
  expect_false(anyNA(t2$p))
  # the same p-values as when these rows are not window gains at all (plain reportable score calls)
  o = rd
  o$scores = copy(rd$scores)[window_gain %in% TRUE & wg <= 15, window_gain := FALSE]
  expect_identical(event_fdr(o)$calls$p, f$calls$p)
  # a first-tier gain keeps the model p-value (planted: wg 30 on one row with a depth gain)
  t1 = rd$calls[level == "cell" & grepl("(^|; )score gain, window support", resolved) & reportable][1]
  o1 = rd
  o1$scores = copy(rd$scores)[cell == t1$cell & region == t1$region, wg := 30]
  f1 = event_fdr(o1)
  expect_equal(f1$calls[level == "cell" & cell == t1$cell & region == t1$region, p], 0.01 * min(1, 3 * exp(-30)))
})

# ---- gain_rule "auto": the window rule only on the chromosome-scale windowed term ------------------------------

test_that("gain_rule 'auto': window rule on chromosome orientation, score rule on block / loo / mirrored, a note and no warning", {
  skip_on_cran()
  w = character()
  keepw = function(expr) withCallingHandlers(expr, warning = function(cnd) { w <<- c(w, conditionMessage(cnd)); invokeRestart("muffleWarning") })
  f = t2_fake()
  run = function(ff, ...) keepw(caller_normal(ff, regions = f$rg, n_draws = 500, pool_classes = character(), ...))
  cols = "wag_f667, wag_f750, wag_f800"
  # phasing record: orientation chromosome -> window (the note of the earlier version)
  rc = run(f$ff, phasing = c(detected = "chromosome", orientation = "chromosome"))
  expect_identical(rc$null_fit$resolved_gain_rule$rule, "window")
  expect_identical(grep("^per-cell gain rule", rc$notes, value = TRUE),
                   sprintf("per-cell gain rule \"window\" (gain_rule \"auto\": the features carry the gain window columns %s)", cols))
  # no phasing record: the features' orient labels ("anchored" = chromosome orientation) decide, the same run
  rn = run(f$ff)
  for (k in c("calls", "events", "scores", "notes")) expect_identical(rn[[k]], rc[[k]])
  # block phasing (loo orientation, e.g. win_allelic forced on): the score rule, with the reason; as gain_rule "score"
  rs = run(f$ff, gain_rule = "score")
  rl = run(f$ff, phasing = c(detected = "block", orientation = "loo"))
  rr = rl$null_fit$resolved_gain_rule
  expect_identical(rr[c("requested", "rule")], list(requested = "auto", rule = "score"))
  expect_match(rr$reason, sprintf("the features carry the gain window columns %s, but the windowed allele term is not the chromosome-scale one (orientation loo",
                                  cols), fixed = TRUE)
  expect_identical(grep("^per-cell gain rule", rl$notes, value = TRUE), sprintf("per-cell gain rule \"score\" (gain_rule \"auto\": %s)", rr$reason))
  expect_null(rl$null_fit$gain_rule)
  for (k in c("calls", "events", "scores", "thresholds", "cells")) expect_identical(rl[[k]], rs[[k]])
  expect_false(any(c("wg", "window_gain") %in% names(rl$scores)))
  # the orient labels without a phasing record: pseudobulk (loo) and none (mirrored)
  fl = copy(f$ff)[, orient := "pseudobulk"]
  expect_identical(run(fl)$null_fit$resolved_gain_rule$rule, "score")
  fm = copy(f$ff)[, orient := "none"]
  rm_ = run(fm)
  expect_identical(rm_$null_fit$resolved_gain_rule$rule, "score")
  expect_match(rm_$null_fit$resolved_gain_rule$reason, "orientation mirrored", fixed = TRUE)
  # no record at all (no phasing, no orient column): the columns suffice, and the reason says so
  fx = copy(f$ff)[, orient := NULL]
  rx = run(fx)
  expect_identical(rx$null_fit$resolved_gain_rule$rule, "window")
  expect_match(rx$null_fit$resolved_gain_rule$reason, sprintf("the features carry the gain window columns %s (no phasing record)", cols),
               fixed = TRUE)
  expect_false(any(grepl("gain_rule", w)))
  # an explicit "window" is applied on any orientation
  rw = run(f$ff, gain_rule = "window", phasing = c(detected = "block", orientation = "loo"))
  expect_identical(rw$null_fit$gain_rule$rule, "window")
  expect_null(rw$null_fit$resolved_gain_rule)
  expect_identical(rw$calls, run(f$ff, gain_rule = "window")$calls)
  expect_false(any(grepl("gain_rule", w)))
})

# ---- parameters ----------------------------------------------------------------------------------------------------

test_that("gain_window_min2: default 3 in the code and caller.yaml; Inf round-trips through the yaml readers and params.yaml", {
  expect_identical(formals(caller_normal)$gain_window_min2, 3)
  # later arguments come after the earlier ones (0.3.0: gain_at_arm; then loh_label_centre)
  expect_identical(utils::tail(names(formals(caller_normal)), 2), c("gain_at_arm", "loh_label_centre"))
  expect_identical(caller_params()$normal$gain_window_min2, 3)
  expect_identical(normal_arg_defaults()$gain_window_min2, 3)
  tf = tempfile(fileext = ".yaml")
  writeLines(c("normal:", "  gain_window_min2: Inf"), tf)
  p = caller_params(tf)
  expect_identical(p$normal$gain_window_min2, Inf)
  y = parse_simple_yaml(readLines(tf))                          # the fallback parser reads it the same way
  expect_identical(block_params(y$normal, normal_arg_defaults(), "normal")$gain_window_min2, Inf)
  tf2 = tempfile(fileext = ".yaml")                             # params.yaml of a run reads back
  writeLines(yaml_lines(p), tf2)
  expect_identical(caller_params(tf2)$normal$gain_window_min2, Inf)
  writeLines(c("normal:", "  gain_window_min2: 8"), tf)
  expect_identical(caller_params(tf)$normal$gain_window_min2, 8)
  expect_error(caller_normal(data.table(), gain_window_min2 = -1), "gain_window_min2")
  expect_error(caller_normal(data.table(), gain_window_min2 = NA_real_), "gain_window_min2")
})

test_that("gain_at_arm: default TRUE in the code and caller.yaml, read from a yaml, anything but TRUE / FALSE stops", {
  expect_identical(formals(caller_normal)$gain_at_arm, TRUE)
  expect_identical(caller_params()$normal$gain_at_arm, TRUE)
  tf = tempfile(fileext = ".yaml")
  writeLines(c("normal:", "  gain_at_arm: false"), tf)
  p = caller_params(tf)
  expect_identical(p$normal$gain_at_arm, FALSE)
  tf2 = tempfile(fileext = ".yaml")                             # params.yaml of a run reads back
  writeLines(yaml_lines(p), tf2)
  expect_identical(caller_params(tf2)$normal$gain_at_arm, FALSE)
  for (v in list(NA, "no", 1, c(TRUE, FALSE), NULL))
    expect_error(caller_normal(data.table(), gain_at_arm = v), "gain_at_arm must be TRUE or FALSE")
})

# ---- allelic mask: the gain columns keep the unmasked window rho ---------------------------------------------------

test_that("update_allelic_features: wag columns of unmasked chromosomes are unchanged by a mask, masked rows change", {
  skip_on_cran()
  fe = wg_features()
  ex = fe$atoms[chrom == "chr2" & start >= 40e6, atom]
  fm = update_allelic_features(fe, ex)
  gc = c("wag_f667", "wag_f750", "wag_f800")
  expect_identical(fm$long[chrom != "chr2", gc, with = FALSE], fe$long[chrom != "chr2", gc, with = FALSE])
  ch = fm$long[region == "chr2q", gc, with = FALSE] != fe$long[region == "chr2q", gc, with = FALSE]
  expect_gt(mean(ch), 0.5)
  # the gain columns use the first fit, the LOH columns the refitted rho (as before)
  expect_identical(fm$win_allelic$rho_gain, fe$win_allelic$rho)
  expect_false(identical(fm$win_allelic$rho, fe$win_allelic$rho))
  expect_true(any(grepl("gain window columns at the unmasked window rho", fm$notes, fixed = TRUE)))
  # a second re-aggregation keeps the first fit
  fm2 = update_allelic_features(fm, ex)
  expect_identical(fm2$win_allelic$rho_gain, fe$win_allelic$rho)
  expect_identical(fm2$long[, gc, with = FALSE], fm$long[, gc, with = FALSE])
  # features without a window rho record: the refitted rho, noted
  fo = fe; fo$win_allelic = NULL
  fx = update_allelic_features(fo, ex)
  expect_null(fx$win_allelic$rho_gain)
  expect_true(any(grepl("gain window columns at the refitted window rho", fx$notes, fixed = TRUE)))
  expect_identical(fx$long$wal_f980, fm$long$wal_f980)
  expect_error(window_allelic_features(fe$votes, fe$atoms, fe$regions, rho_gain = -1), "rho_gain")
})
