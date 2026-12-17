# test-clones-confirm.R: tumour mode's per-cell confirmation: the confirmation null refitted on the reference pool
# (sim_tum3) and one-sided confirmation. Fixtures: helper-clones.R.

# ---- sim_tum3: the confirmation null refitted on the reference pool, matched null --------------------------------
# sim_tum2's clones at half the depth with an attenuated allele signal (clone a ~ 0.7). The input rho is inflated 10x,
# as in tumour samples, where call_scn fits it on copy-number-flat cells that partly carry tumour haplotypes.
# 5 Mb control pieces: sim_tum3 has two (chr2 0-10 Mb, chr8 0-15 Mb), none at the default 20 Mb.

tum3_input = function() clone_cached("clones_tum3_input", function() clone_sim_input(sim_tum3))
tum3_inflated = function() clone_cached("clones_tum3_inflated", function() {
  x = tum3_input()
  x$null_fit$rho = 10 * x$null_fit$rho
  x
})
tum3_run = function(name, opts = list()) clone_cached(paste0("clones_tum3_", name), function()
  caller_tumour(tum3_inflated(), opts = c(list(control_min_len = 5e6), opts), verbose = FALSE))
tum3_map = function(res) {
  a = merge(res$assignments, sim_truth(sim_tum3), by = "cell")[mult == FALSE]
  a[, .N, by = .(clone, type)][order(-N)][!duplicated(clone)]
}
tum3_conf = function(res, type_, ch) {
  x = merge(res$calls[level == "cell" & chrom == ch], sim_truth(sim_tum3), by = "cell")[type == type_ & mult == FALSE]
  mean(x$source == "confirmed")
}

test_that("sim_tum3: attenuated clone allele signal; ref_null = \"none\" keeps the input fits; the generic null has no hyp rows", {
  inp = tum3_inflated()
  res = tum3_run("generic", list(confirm_null = "generic"))                        # default is now matched
  map = tum3_map(res)
  kA = map[type == "cloneA", clone]
  expect_length(kA, 1)
  expect_gte(res$clones[clone == kA, a], 0.55)
  expect_lte(res$clones[clone == kA, a], 0.85)
  expect_equal(res$segments[clone == kA & chrom == "chr21" & start <= 10e6 & end > 10e6, state], "2:1")
  expect_equal(res$null_fit$rho_confirm, inp$null_fit$rho)
  expect_identical(res$null_fit$tpar_confirm, inp$null_fit$tpar)
  expect_null(res$null_fit$confirm_null)
  expect_false("hyp" %in% names(res$thresholds))
})

test_that("ref_null refits rho on the reference pool; the matched null confirms more clone gains within budget", {
  inp = tum3_input()
  res0 = tum3_run("generic", list(confirm_null = "generic"))
  res = tum3_run("rho_matched", list(ref_null = "rho", confirm_null = "matched"))
  # the refit is after assignment: clones and assignments are those of the default run
  expect_equal(res$assignments[, .(cell, clone, posterior)], res0$assignments[, .(cell, clone, posterior)])
  expect_equal(res$segments, res0$segments)
  # rho refitted on the pool's clone-oriented piece votes: the 10x inflation is gone (the simulator has no allelic
  # overdispersion beyond the binomial, so the clean fit, ~5e-4, and the refit are both ~0 and their ratio is noise)
  rc = res$null_fit$rho_confirm
  expect_true(is.finite(rc))
  expect_lt(rc, 2 * inp$null_fit$rho)
  expect_true(is.finite(res$null_fit$rho_pool_features))
  expect_lt(res$null_fit$rho_pool_features, 2 * inp$null_fit$rho)
  expect_true(any(grepl("confirmation rho refitted", res$notes)))
  # matched thresholds: one per clone hypothesis (x stratum), every cell call has a finite threshold
  check_thresholds(res$thresholds)
  expect_true("hyp" %in% names(res$thresholds))
  cc = res$calls[level == "cell"]
  expect_true(all(is.finite(cc$thr)))
  expect_equal(cc$called, cc$score > pmax(cc$thr, 0))              # the calling rule: above the threshold and 0
  hy = res$thresholds$hyp
  expect_setequal(sub("\\|.*", "", hy), unique(res$segments[label != "neutral", clone]))
  # chr21 2:1 (f ~ 0.61) in cloneA: more confirmed than with the generic null on the inflated rho; other events kept
  expect_gte(tum3_conf(res, "cloneA", "chr21") - tum3_conf(res0, "cloneA", "chr21"), 0.05)
  for (ch in c("chr22", "chr2", "chr1")) expect_gte(tum3_conf(res, "cloneB", ch), 0.95)
  expect_gte(tum3_conf(res, "cloneA", "chr8"), 0.95)
  # held-out (fold-CV) false confirmations of the matched null
  cn = res$null_fit$confirm_null
  expect_true(all(c("hyp", "kind", "n_null", "n_called", "per_1000") %in% names(cn)))
  expect_setequal(cn[hyp != "all", unique(hyp)], hy)
  expect_gt(cn[hyp == "all" & kind == "control", n_null], 1000)
  expect_lte(cn[hyp == "all" & kind == "all", per_1000], 3)
  expect_lte(cn[hyp == "all" & kind == "control", per_1000], 5)
  # null_fit.tsv carries the confirmation fits
  nf = null_fit_table(res$null_fit)
  expect_equal(nf[kind == "allelic_rho_confirm", rho], rc)
  expect_gt(nrow(nf[kind == "depth_t_confirm"]), 0)
})

# ---- confirm_sided: one-sided per-cell confirmation (clone-oriented votes) ---------------------------------------------

test_that("b_score_hyp: two-sided confirms a cell whose opposite homologue is imbalanced; confirm_sided \"one\" does not", {
  # votes oriented by the clone (haplotype A = the clone's major haplotype): 40 / 40 vs 0 / 40, depth at the loss shift
  x = data.table(cell = c("same", "opposite"), region = "r", class = "arm", stratum = "x", z = -5, sd_null = 0.2,
                 nA = c(40, 0), n_hap = 40)
  p = caller_defaults()
  s2 = lasco:::b_score_hyp(x, "loss", -1, 0.95, NULL, 0.01, p, cn = 1L)
  s1 = lasco:::b_score_hyp(x, "loss", -1, 0.95, NULL, 0.01, p, cn = 1L, sided = "one")
  expect_identical(lasco:::b_score_hyp(x, "loss", -1, 0.95, NULL, 0.01, p, cn = 1L, sided = "two"), s2)
  expect_equal(s2$s_comb[1], s2$s_comb[2])
  expect_gt(s2$s_comb[2], 15)
  expect_equal(s1$s_comb[1], s2$s_comb[1])
  expect_lt(s1$s_comb[2], -20)
  # b_score (cell_state_scores rows) passes it through
  rows = data.table(cell = c("same", "opposite"), region = "r", sd_class = "arm", stratum = "x", z = -5, sd_null = 0.2,
                    nA_o = c(40, 0), n_o = 40, label = "loss", cn = 1L, c = 1, a = 1, f_state = 0.95, base_ = 2L)
  b1 = lasco:::b_score(rows, NULL, 0.01, p, sided = "one")
  expect_equal(b1$s_comb, s1$s_comb)
  expect_equal(lasco:::b_score(rows, NULL, 0.01, p)$s_comb, s2$s_comb)
  expect_identical(lasco:::check_clone_opts(list())$confirm_sided, "two")
  expect_error(lasco:::check_clone_opts(list(confirm_sided = "both")), "should be one of")
})

# per-event confirmed rate of the tumour cells (singlets of the truth type) and false confirmations: confirmed calls on
# singlets whose truth type does not carry the event (normal cells, the other clone)
tum_conf_table = function(res, sim) {
  tr = sim_truth(sim)
  x = merge(res$calls[level == "cell"], tr, by = "cell")[mult == FALSE]
  ev = data.table(chrom = c("chr8", "chr21", "chr22", "chr2", "chr1"), carrier = c("cloneA|cloneB", "cloneA", "cloneB", "cloneB", "cloneB"))
  x = merge(x, ev, by = "chrom")
  x[, carries := mapply(grepl, carrier, type)]
  x[, .(n_true = sum(carries), conf_true = mean(source[carries] == "confirmed"), n_false = sum(!carries),
        conf_false = sum(source[!carries] == "confirmed")), by = chrom][order(chrom)]
}

test_that("confirm_sided \"one\": assignments and segments unchanged, events still confirmed, control false confirmations at the null rate", {
  for (nm in c("tum2", "tum3")) {
    r0 = if (nm == "tum2") tum2_result() else tum3_run("matched")
    r1 = if (nm == "tum2") clone_cached("clones_tum2_one", function() caller_tumour(tum2_input(), opts = list(confirm_sided = "one"), verbose = FALSE)) else
      tum3_run("one", list(confirm_sided = "one"))
    sim = if (nm == "tum2") sim_tum2 else sim_tum3
    # confirmation is after assignment: clones, assignments and segments are those of the default run
    expect_identical(r1$assignments, r0$assignments)
    expect_identical(r1$segments, r0$segments)
    expect_identical(r1$clones, r0$clones)
    expect_identical(r1$params$tumour$confirm_sided, "one")
    expect_true(any(grepl("one-sided", r1$notes)))
    c0 = tum_conf_table(r0, sim); c1 = tum_conf_table(r1, sim)
    message(nm, " confirmed rate per event (two-sided / one-sided):\n",
            paste(capture.output(print(merge(c0, c1, by = c("chrom", "n_true", "n_false"), suffixes = c(".two", ".one")))), collapse = "\n"))
    # true events stay confirmed (within 10 points of the two-sided rate) ...
    m = merge(c0, c1, by = "chrom", suffixes = c(".two", ".one"))
    expect_true(all(m$conf_true.one >= m$conf_true.two - 0.1))
    # ... and the held-out false confirmations of the matched null stay at the budget
    cn = r1$null_fit$confirm_null
    if (!is.null(cn) && nrow(cn[hyp == "all" & kind == "control"])) {
      message(nm, " held-out false confirmations per 1,000 (two / one): control ",
              signif(r0$null_fit$confirm_null[hyp == "all" & kind == "control", per_1000], 3), " / ",
              signif(cn[hyp == "all" & kind == "control", per_1000], 3), ", pool ",
              signif(r0$null_fit$confirm_null[hyp == "all" & kind == "pool", per_1000], 3), " / ",
              signif(cn[hyp == "all" & kind == "pool", per_1000], 3))
      expect_lte(cn[hyp == "all" & kind == "control", per_1000], 5)
      expect_lte(cn[hyp == "all" & kind == "all", per_1000], 3)
    }
    cc = r1$calls[level == "cell"]
    expect_equal(cc$called, cc$score > pmax(cc$thr, 0))            # the calling rule: above the threshold and 0
    check_calls(r1$calls)
  }
})
