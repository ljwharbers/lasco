# test-defaults-round5.R: the normal-mode defaults of the LOH labels and the per-cell gain rule (caller_normal()
# loh_label = "z", loh_label_q = 0.80, gain_rule = "auto"; caller_defaults() win_f_gain = 2/3, 3/4, 0.8): the values,
# the resolution of gain_rule "auto" (window rule with the gain window columns, score rule without, a note either way and
# no warning), its record (null_fit, notes, params.yaml), features of earlier versions, tumour mode, and that the three
# options of earlier versions reproduce an earlier version's results.
# Fixtures: the window gain simulation of helper-window-gain.R (wg_sim(), wg_features(): chromosome-scale phasing with
# switch errors, private gains, CN-LOH and losses), fake_features() of helper-caller.R.

no_index = function(x) { x = copy(x); setattr(x, "index", NULL); x }

test_that("the defaults: depth LOH labels at 0.80, gain rule auto, gain fractions 2/3 / 3/4 / 0.8 (code and caller.yaml)", {
  f = formals(caller_normal)
  expect_identical(f$loh_label, "z")
  expect_identical(f$loh_label_q, 0.8)
  expect_identical(f$gain_rule, "auto")
  expect_identical(f$gain_window_q, 0.99)
  expect_identical(f$gain_window_min, 15)
  expect_identical(f$gain_window_min2, 3)
  expect_identical(f$gain_gate, "dl")
  expect_identical(caller_defaults()$win_f_gain, c(0.667, 0.75, 0.8))
  expect_identical(win_gain_grid(caller_defaults()), c(2 / 3, 0.75, 0.8))
  pf = caller_params()
  expect_identical(pf$win_f_gain, caller_defaults()$win_f_gain)
  expect_identical(pf$normal[c("loh_label", "loh_label_q", "gain_rule")], list(loh_label = "z", loh_label_q = 0.8, gain_rule = "auto"))
  # the policy takes the rule as applied, never "auto"
  expect_error(call_policy("normal", gain_rule = "auto"), "as applied")
  expect_error(caller_normal(data.table(), gain_rule = "windows"), "'auto', 'score' or 'window'")
})

test_that("old options (loh_label 'score', gain_rule 'score', win_f_gain []) reproduce the results of the earlier version", {
  skip_on_cran()
  # reference: the same features and caller_normal() call on the version before these defaults (n_draws 500, no pools)
  fe = wg_features(gain = FALSE)                               # params$win_f_gain = numeric(): no gain window columns
  expect_false(any(grepl("^wag_f", names(fe$long))))
  r = suppressWarnings(caller_normal(fe$long, params = fe$params, regions = fe$regions, n_draws = 500, pool_classes = character(),
                                     loh_label = "score", gain_rule = "score"))
  # no trace of the new steps: columns, null_fit elements, notes
  expect_identical(names(r$calls), c("cell", "region", "class", "chrom", "start", "end", "state", "score", "thr", "called", "level",
                                     "source", "reportable", "stratum", "fold", "z", "f", "n_hap", "resolved"))
  expect_identical(names(r$events), c("cell", "chrom", "start", "end", "state", "top_region", "score", "level", "top_class", "n_regions"))
  expect_identical(names(r$null_fit), c("tpar", "rho", "null_cells", "selection", "state_set", "pool_scale", "sex", "vote_bins",
                                        "rho_chrom"))
  expect_identical(ncol(r$scores), 53L)
  expect_false(any(c("wg", "wg_f", "window_gain") %in% names(r$scores)))
  expect_false(any(grepl("per-cell gain rule|window rule|LOH labels", r$notes)))
  expect_length(r$notes, 7L)
  # the reference values
  cc = r$calls[level == "cell"]
  expect_identical(nrow(cc), 7400L)
  expect_identical(sum(cc$called), 124L)
  expect_identical(sum(cc$called & cc$reportable), 67L)
  expect_identical(as.vector(table(cc[called == TRUE, state])[c("cnloh", "gain", "loss")]), c(72L, 30L, 22L))
  rs = cc[called & reportable, .N, keyby = .(class, state)]
  expect_identical(paste(rs$class, rs$state, rs$N), c("arm cnloh 32", "arm loss 8", "chrom cnloh 16", "chrom gain 4", "chrom loss 7"))
  expect_equal(sum(cc[called == TRUE, score]), 11767.36173038, tolerance = 1e-9)
  expect_equal(sum(r$scores$s_comb, na.rm = TRUE), -167364.45760708, tolerance = 1e-9)
  expect_identical(nrow(r$thresholds), 120L)
  expect_equal(sum(r$thresholds$thr, na.rm = TRUE), 43.48895538, tolerance = 1e-8)
  nonnull = c(13L, 18L, 23L, 28L, 38L, 43L, 48L, 53L, 63L, 68L, 73L, 78L, 88L, 93L, 98L, 103L, 113L, 118L, 123L, 128L, 135L,
              138L, 143L, 148L, 153L, 163L, 168L, 173L, 178L, 188L, 193L, 198L)
  expect_identical(sort(r$null_fit$null_cells), setdiff(sprintf("cell_%04d", 1:200), sprintf("cell_%04d", nonnull)))
  ce = r$events[level == "cell"][order(cell, chrom, start)]
  expect_identical(paste(ce$cell, ce$top_region, ce$state), c(
    "cell_0013 chr3 cnloh", "cell_0018 chr8 cnloh", "cell_0023 chr22 loss", "cell_0028 chr2 gain", "cell_0038 chr3 cnloh",
    "cell_0043 chr8 cnloh", "cell_0048 chr22 loss", "cell_0063 chr3 cnloh", "cell_0068 chr8 cnloh", "cell_0073 chr22 loss",
    "cell_0078 chr2 gain", "cell_0088 chr3 cnloh", "cell_0093 chr8 cnloh", "cell_0098 chr22 loss", "cell_0103 chr2 gain",
    "cell_0113 chr3 cnloh", "cell_0118 chr8 cnloh", "cell_0123 chr22q loss", "cell_0138 chr3 cnloh", "cell_0143 chr8 cnloh",
    "cell_0148 chr22 loss", "cell_0163 chr3 cnloh", "cell_0168 chr8 cnloh", "cell_0173 chr22 loss", "cell_0178 chr2 gain",
    "cell_0188 chr3 cnloh", "cell_0193 chr8 cnloh", "cell_0198 chr22 loss"))
  # downstream accounting of the earlier version
  fdr = event_fdr(r)
  expect_identical(fdr$info$m, 4400L)
  expect_equal(sum(fdr$calls$p, na.rm = TRUE), 4329.00080845, tolerance = 1e-9)
  expect_identical(sum(fdr$expected_false$n_called), 67L)
  expect_null(fdr$info$gain_rule); expect_null(fdr$info$resolved_gain_rule)
  expect_equal(sum(null_false_calls(r$scores)$rates$per_1000), 5.90339893, tolerance = 1e-8)
  # with gain window columns in the features, gain_rule "score" does not use them: the same calls
  rg = suppressWarnings(caller_normal(wg_features()$long, params = wg_features()$params, regions = fe$regions, n_draws = 500,
                                      pool_classes = character(), loh_label = "score", gain_rule = "score"))
  for (k in c("calls", "events", "thresholds", "cells", "null_fit", "notes")) expect_identical(rg[[k]], r[[k]])
})

test_that("gain_rule 'auto': the window rule with gain window columns, the score rule without; a note and no warning", {
  skip_on_cran()
  w = character()
  keepw = function(expr) withCallingHandlers(expr, warning = function(cnd) { w <<- c(w, conditionMessage(cnd)); invokeRestart("muffleWarning") })
  # with the columns: exactly the window run, plus the record of the resolution
  ra = keepw(wg_run(wg_features(), gain_rule = "auto"))
  rw = wg_window()
  for (k in c("calls", "events", "scores", "thresholds", "cells")) expect_identical(ra[[k]], rw[[k]])
  expect_identical(ra$null_fit[names(rw$null_fit)], rw$null_fit)
  expect_identical(ra$null_fit$gain_rule$rule, "window")
  rr = ra$null_fit$resolved_gain_rule
  expect_identical(rr[c("requested", "rule")], list(requested = "auto", rule = "window"))
  expect_match(rr$reason, "carry the gain window columns wag_f667, wag_f750, wag_f800", fixed = TRUE)
  expect_identical(grep("^per-cell gain rule", ra$notes, value = TRUE),
                   "per-cell gain rule \"window\" (gain_rule \"auto\": the features carry the gain window columns wag_f667, wag_f750, wag_f800)")
  expect_identical(setdiff(ra$notes, rw$notes), grep("^per-cell gain rule", ra$notes, value = TRUE))
  expect_identical(event_fdr(ra)$info$gain_rule, rw$null_fit$gain_rule)
  expect_identical(event_fdr(ra)$info$resolved_gain_rule, rr)
  # without them (features of an earlier version: windowed term, no gain fractions): the score run, no warning about it
  r0 = wg_default()
  rs = keepw(wg_run(wg_features(gain = FALSE), gain_rule = "auto"))
  for (k in c("calls", "events", "thresholds", "cells")) expect_identical(rs[[k]], r0[[k]])
  expect_identical(no_index(r0$scores)[, c("wag_f667", "wag_f750", "wag_f800") := NULL][], no_index(rs$scores))
  expect_null(rs$null_fit$gain_rule)
  expect_identical(rs$null_fit$resolved_gain_rule$rule, "score")
  expect_match(rs$null_fit$resolved_gain_rule$reason, "earlier version", fixed = TRUE)
  expect_match(grep("^per-cell gain rule", rs$notes, value = TRUE), "^per-cell gain rule \"score\" \\(gain_rule \"auto\": the features have no gain window columns")
  expect_false(any(grepl("gain_rule", w)))
  expect_null(event_fdr(rs)$info$gain_rule)
  expect_identical(event_fdr(rs)$info[c("m", "n_cell_events")], event_fdr(r0)$info[c("m", "n_cell_events")])
  # no windowed term at all (e.g. block phasing): the reason says so
  rg = fake_regions(tiles = c("20Mb" = 2e7))
  rf = keepw(caller_normal(fake_features(300, rg, seed = 3, hap_frac = 0.1), regions = rg, n_draws = 500, pool_classes = character()))
  expect_identical(rf$null_fit$resolved_gain_rule$rule, "score")
  expect_match(rf$null_fit$resolved_gain_rule$reason, "no windowed allele term", fixed = TRUE)
  expect_false(any(grepl("gain_rule", w)))
  # gain_rule "window" asked for explicitly still warns
  fn = wg_features(gain = FALSE)
  w = character()
  invisible(keepw(caller_normal(fn$long, params = fn$params, regions = fn$regions, n_draws = 500, pool_classes = character(),
                                gain_rule = "window")))
  expect_true(any(grepl("gain_rule \"window\" not applied", w, fixed = TRUE)))
})

test_that("the defaults together on chromosome-scale phasing: window gains and depth labels, gain carriers recalled", {
  skip_on_cran()
  sim = wg_sim(); fe = wg_features()
  rd = suppressWarnings(caller_normal(fe$long, params = fe$params, regions = fe$regions, n_draws = 500, pool_classes = character()))
  expect_identical(rd$null_fit$loh_label, list(rule = "z", q = 0.8))
  expect_identical(rd$null_fit$gain_rule$rule, "window")
  rep_gain = function(r, cells, regs) r$calls[level == "cell" & called & reportable & state == "gain" & cell %in% cells & region %in% regs]
  # arm 3:1 and chromosome 3:0 carriers are gains (8 + 8 at seed 1; score rule: none of either)
  expect_gte(uniqueN(rep_gain(rd, wg_carriers(sim, "arm31"), "chr2q")$cell), 6L)
  expect_gte(uniqueN(rep_gain(rd, wg_carriers(sim, "chr30"), "chr3")$cell), 6L)
  r0 = wg_default()
  expect_identical(nrow(rep_gain(r0, wg_carriers(sim, "arm31"), "chr2q")), 0L)
  # CN-LOH and loss carriers: no gain on their chromosome, events of their own state
  for (lab in c("cnloh", "loss")) {
    ch = wg_events[label == lab, chrom]
    ev = rd$events[level == "cell" & cell %in% wg_carriers(sim, lab) & chrom == ch]
    expect_false(any(ev$state == "gain"))
    expect_gte(uniqueN(ev[state == lab, cell]), 6L)
  }
})

test_that("call_scn: requested and resolved gain rule in the result and params.yaml; features of an earlier version", {
  skip_on_cran()
  p = caller_defaults()
  p$normal = utils::modifyList(normal_arg_defaults(), list(n_draws = 500, pool_classes = character()))
  res = suppressWarnings(call_scn(tempdir(), "normal", features = wg_features(), params = p, embedding = FALSE, verbose = FALSE))
  expect_identical(res$params$normal$gain_rule, "auto")
  expect_identical(res$null_fit$resolved_gain_rule$rule, "window")
  expect_identical(res$fdr_info$resolved_gain_rule$rule, "window")
  expect_true(all(c("n_window_gain", "window_gain_per_1000") %in% names(res$false_calls)))
  expect_true(any(grepl("^per-cell gain rule \"window\"", res$notes)))
  out = file.path(tempdir(), "defaults_round5_out")
  unlink(out, recursive = TRUE)
  write_lasco(res, out)
  y = readLines(file.path(out, "params.yaml"))
  expect_identical(grep("^  gain_rule:", y, value = TRUE),
                   "  gain_rule: \"auto\"  # resolved: \"window\" (the features carry the gain window columns wag_f667, wag_f750, wag_f800)")
  rp = caller_params(file.path(out, "params.yaml"))
  expect_identical(rp$normal$gain_rule, "auto")
  expect_identical(rp$normal$loh_label, "z")
  expect_equal(rp$win_f_gain, c(0.667, 0.75, 0.8))
  y2 = parse_simple_yaml(y)                                     # the fallback parser reads the line the same way
  expect_identical(y2$normal$gain_rule, "auto")
  # features saved by an earlier version (no gain window columns, no f_gain record): no error, the score rule, a note
  fo = wg_features(gain = FALSE)
  fo$params$win_f_gain = NULL
  rds = tempfile(fileext = ".rds"); saveRDS(fo, rds)
  w = character()
  ro = withCallingHandlers(call_scn(tempdir(), "normal", features = rds, params = p, embedding = FALSE, verbose = FALSE),
                           warning = function(cnd) { w <<- c(w, conditionMessage(cnd)); invokeRestart("muffleWarning") })
  expect_false(any(grepl("gain_rule", w)))
  expect_null(ro$null_fit$gain_rule)
  expect_identical(ro$null_fit$resolved_gain_rule$rule, "score")
  expect_true(any(grepl("^per-cell gain rule \"score\" \\(gain_rule \"auto\": .*earlier version", ro$notes)))
  expect_false(any(c("wg", "wg_f") %in% names(ro$calls)))
  expect_true("config" %in% names(ro$calls))                    # the LOH labels apply all the same
  # the allelic mask never adds gain columns to such features (so it cannot change the rule "auto" resolves to)
  ex = fo$atoms[chrom == "chr2" & start >= 40e6, atom]
  fm = update_allelic_features(fo, ex, params = caller_defaults())
  expect_false(any(grepl("^wag_f", names(fm$long))))
  expect_true("wal_f980" %in% names(fm$long))
})

test_that("tumour mode builds its features without the gain window columns; normal mode with them", {
  got = list()
  local_mocked_bindings(cell_features = function(...) { got[[length(got) + 1]] <<- list(...)$params; stop("features captured") })
  expect_error(suppressWarnings(call_scn(tempdir(), "tumour", sex = "male", embedding = FALSE, verbose = FALSE)), "features captured")
  expect_error(suppressWarnings(call_scn(tempdir(), "normal", sex = "male", embedding = FALSE, verbose = FALSE)), "features captured")
  expect_identical(got[[1]]$win_f_gain, numeric())
  expect_identical(got[[2]]$win_f_gain, c(0.667, 0.75, 0.8))
  # haploid_model "auto" is off in tumour mode; in normal mode cell_features() resolves it from the sex
  expect_identical(got[[1]]$haploid_model, FALSE)
  expect_identical(got[[2]]$haploid_model, "auto")
  own = c("win_f_gain", "haploid_model")
  expect_identical(got[[1]][setdiff(names(got[[1]]), own)], got[[2]][setdiff(names(got[[2]]), own)])
})
