# test-contradicted.R
# What: the best other state of a cell on its clone's segment and the flag `contradicted` (R/clones_contradict.R; the
#       columns alt_state, alt_llr, contradicted of the tumour calls and contradicted_share of the segments).
# Why: "confirmed" compares the clone's state with neutral only; these columns must say when another state fits better,
#      without changing any column that was there, at the null rate they claim, and leave it NA where they cannot say.
# Inputs: hand-made scored rows; sim_tum2 (helper-caller.R; every cell has its clone's states); contra_dev_sim() below,
#         a clone with ten cells of another state on one segment.
# Outputs: none.

contra_rows = function(nA, nB, log2, f, n = 200, sd = 0.15, c = 0.9, base = 2, ploidy = 2L) {
  data.table(nA_k = as.integer(nA), nB_k = as.integer(nB), ploidy = ploidy, z = log2 / sd, sd_null = sd, sd_class = "arm", stratum = "<20k",
             c = c, a = 1, base_ = base, nA_o = round(f * n), n_o = n)
}
contra_tp = data.table(class = "arm", stratum = "<20k", t_m = 0, t_s = 1, t_df = 8)
contra_best = function(d) as.data.table(lasco:::contra_llr(d, contra_tp, 0.01, caller_defaults()))

test_that("contra_states: the plausible states, the clone's neighbours and the swapped haplotypes, not the clone's own", {
  s = lasco:::contra_states(2L, 1L)
  expect_setequal(s$state, c("1:0", "0:1", "1:1", "2:0", "0:2", "1:2", "2:2", "3:0", "0:3", "3:1", "1:3"))
  expect_equal(s[state == "1:2", c(cn, f)], c(3, 1 / 3))
  hi = lasco:::contra_states(4L, 1L)$state
  expect_true(all(c("5:1", "3:1", "4:2", "4:0", "1:4", "1:1", "2:1") %in% hi)); expect_false("4:1" %in% hi)
  # a balanced clone has no orientation: both signs are scored under one name
  b = lasco:::contra_states(1L, 1L)
  expect_setequal(b$state, c("1:0", "2:0", "2:1", "2:2", "3:0")); expect_equal(sort(b[state == "2:1", f]), c(1, 2) / 3)
  # depth only: total copies other than the clone's
  expect_identical(lasco:::contra_states(2L, 1L, votes = FALSE)$state, c("1:0", "1:1", "2:2"))
  expect_identical(lasco:::contra_states(1L, 0L, ploidy = 1L)$state, c("2:0", "3:0"))
  expect_identical(lasco:::contra_states(0L, 0L, ploidy = 1L)$state, c("1:0", "2:0", "3:0"))
})

test_that("contra_llr: a depth one copy off, the opposite homolog and too little evidence", {
  l = function(cn, base = 2) 0.9 * log2(cn / base)
  # a 2:1 clone: a cell at its state, one at 1:1, one with the other homolog in excess, one without evidence
  x = contra_best(rbind(contra_rows(2, 1, l(3), 2 / 3), contra_rows(2, 1, l(2), 1 / 2), contra_rows(2, 1, l(3), 1 / 3),
                        contra_rows(2, 1, l(2.5), 7 / 12, n = 6, sd = 0.6)))
  expect_lt(x$alt_llr[1], 0)
  expect_identical(x$alt_state[2:3], c("1:1", "1:2")); expect_gt(min(x$alt_llr[2:3]), 7)
  expect_lt(abs(x$alt_llr[4]), 3)
  # a 2:0 clone at a baseline of 3 whose cell lies one copy lower: "confirmed" against neutral, but 1:0
  y = contra_best(contra_rows(2, 0, l(1, 3), 0.98, base = 3))
  expect_identical(y$alt_state, "1:0"); expect_gt(y$alt_llr, 7)
  # the shift of every depth by the same baseline change gives the same comparison
  expect_equal(contra_best(contra_rows(2, 1, l(2, 3), 1 / 2, base = 3)), x[2], tolerance = 0.2)
})

test_that("contra_llr: depth only without votes and on haploid chromosomes, NA without depth and votes", {
  d = rbind(contra_rows(2, 1, 0, 0, n = 0), contra_rows(2, 0, 0.9, 0.5, ploidy = 1L, base = 1), contra_rows(1, 0, 0.9, 0.5, ploidy = 1L, base = 1),
            contra_rows(2, 1, NA, 0, n = 0))
  x = contra_best(d)
  expect_identical(x$alt_state, c("1:1", "3:0", "2:0", NA)); expect_gt(x$alt_llr[1], 0); expect_lt(x$alt_llr[2], 0)
  expect_gt(x$alt_llr[3], 7); expect_identical(x$alt_llr[4], NA_real_)
})

test_that("contra_cuts: per state, at least the floor, and none below 1 / (1 - q) null rows", {
  set.seed(1)
  p = modifyList(caller_defaults(), list(null_q = 0.99, min_null_rows = 100))
  nl = data.table(cell = rep(sprintf("c%03d", 1:200), 3), state = rep(c("2:0", "2:1", "4:2"), each = 200), stratum = "<20k",
                  alt_llr = c(rnorm(200, 5), rnorm(200, -5), rnorm(200, 9)))
  cu = lasco:::contra_cuts(rbind(nl, data.table(cell = "c001", state = "3:0", stratum = "<20k", alt_llr = -9)), p)
  th = stats::setNames(cu$thr$thr, cu$thr$state)
  expect_equal(th[["2:0"]], unname(stats::quantile(nl[state == "2:0", alt_llr], 0.99)))
  expect_equal(th[["2:1"]], 5)                                                        # the floor
  expect_gt(th[["4:2"]], 10)
  expect_gt(th[["3:0"]], 9)                                                           # one row: the cut-off of all states
  expect_true(cu$thr[state == "3:0", pooled]); expect_false(cu$thr[state == "2:0", pooled])
  expect_lt(cu$rate[state == "2:0", n_over / n_null], 0.04)
  expect_equal(lasco:::contra_cuts(nl, p, min_llr = 0)$thr[state == "2:1", thr], 0)
  expect_null(lasco:::contra_cuts(nl[1:50], p))
  expect_error(lasco:::check_clone_opts(list(contra_min_llr = -1)), "contra_min_llr")
})

# sim_tum2 with q 0.99 (its 6 segments x 43 pool cells give too few null rows for 0.999)
contra_input = function() clone_cached("contra_input", function() clone_sim_input(sim_tum2))
contra_run = function() clone_cached("contra_run", function()
  caller_tumour(contra_input(), params = modifyList(caller_defaults(), list(null_q = 0.99)), opts = list(control_min_len = 5e6), verbose = FALSE))

# 60 normal cells and a clone of 100 (chr2 and chr8 2:1, chr21 1:0, chr22 2:0), of which on chr2 cells 61-65 are 1:1 and
# cells 66-70 1:2 (the other homolog in excess). One nucleus per cell, so the events name the cells ("nucleus:")
contra_dev = data.table(cell = sprintf("cell_%04d", 61:70), chrom = "chr2", alt = rep(c("1:1", "1:2"), each = 5))
contra_dev_input = function() clone_cached("contra_dev_input", function() {
  nu = function(i) paste0("nucleus:", paste(i, collapse = ","))
  sim = simulate_scn(
    n_cells = 160, sex = "male", cell_types = c(tissue = 1), depth = c(meanlog = log(8000), sdlog = 0.35),
    genome = sim_genome(c(chr1 = 60e6, chr2 = 40e6, chr3 = 40e6, chr8 = 30e6, chr21 = 20e6, chr22 = 20e6, chrX = 40e6)),
    events = data.table(chrom = c("chr2", "chr8", "chr21", "chr22", "chr2", "chr2"), start = 0, end = NA,
                        cnA = c(2L, 2L, 1L, 2L, 1L, 1L), cnB = c(1L, 1L, 0L, 0L, 1L, 2L),
                        type = c(rep(nu(61:160), 4), nu(61:65), nu(66:70))),
    multiplet_rate = 0, phase_block_mean = 2e5, block_flip_prob = 0.5, seed = 1)
  sim$scn$cells[, cell_type := rep(c("normal", "tumour"), c(60, 100))]               # the null cells of clone_sim_input()
  clone_sim_input(sim)
})
contra_dev_call = function() caller_tumour(contra_dev_input(), params = modifyList(caller_defaults(), list(null_q = 0.99)),
                                           opts = list(control_min_len = 5e6), verbose = FALSE)
contra_dev_run = function() clone_cached("contra_dev_run", contra_dev_call)

test_that("caller_tumour flags the cells that differ from their clone, on that segment only", {
  r = contra_dev_run()
  # one clone holds all 100 cells, the ten included, and has the simulated states
  expect_identical(r$assignments[cell %in% sprintf("cell_%04d", 61:160), unique(clone)], "C1"); expect_true(all(r$assignments$assigned))
  expect_identical(r$segments[label != "neutral"][order(chrom), paste(chrom, state)], c("chr2 2:1", "chr21 1:0", "chr22 2:0", "chr8 2:1"))
  x = r$calls[level == "cell"]; expect_equal(nrow(x), 400)
  # exactly these ten (cell, segment) rows, with the state the cells have; the other 390 rows, 30 of them of the same
  # cells, are not flagged
  fl = x[contradicted == TRUE][order(cell), .(cell, chrom, alt = alt_state)]
  expect_equal(fl, contra_dev)
  expect_equal(x[cell %in% contra_dev$cell & chrom != "chr2", .N], 30)
  expect_false(anyNA(x$contradicted)); expect_identical(x$contradicted, x$alt_llr > 5)    # every cut-off is the floor here
  expect_true(all(lasco:::null_fit_table(r$null_fit)[kind == "contradiction_thr", thr] == 5))
  expect_equal(r$segments[label != "neutral"][order(chrom), contradicted_share], c(0.1, 0, 0, 0))
})

test_that("caller_tumour attaches the comparison by cell and segment, not by row order", {
  own = lasco:::contra_calls
  local_mocked_bindings(contra_calls = function(...) { o = own(...); o$calls = o$calls[rev(seq_len(.N))]; o }, .package = "lasco")
  r = contra_dev_call()
  expect_identical(r$calls, contra_dev_run()$calls)
  expect_identical(r$segments, contra_dev_run()$segments)
})

test_that("caller_tumour: the columns come last, NA on clone rows, and change nothing else", {
  r = contra_run()
  expect_identical(tail(names(r$calls), 3), c("alt_state", "alt_llr", "contradicted"))
  expect_true(r$calls[level == "clone", all(is.na(alt_state) & is.na(alt_llr) & is.na(contradicted))])
  x = r$calls[level == "cell"]
  expect_false(anyNA(x$alt_llr)); expect_false(anyNA(x$contradicted))
  # singlets of a clone rarely contradict it (that cells of another state do: contra_dev_run() above)
  tr = sim_truth(sim_tum2); ok = r$assignments[assigned == TRUE & cell %in% tr[mult == FALSE, cell], cell]
  expect_lt(x[cell %in% ok, mean(contradicted)], 0.03)
  # the same run without the comparison: every other column and table is the same
  local_mocked_bindings(contra_calls = function(inp, ev, ev_reg, sc, ...)
    list(calls = sc[, .(cell, region, alt_state = NA_character_, alt_llr = NA_real_, contradicted = NA)], note = NULL), .package = "lasco")
  r0 = caller_tumour(contra_input(), params = modifyList(caller_defaults(), list(null_q = 0.99)), opts = list(control_min_len = 5e6), verbose = FALSE)
  old = setdiff(names(r$calls), c("alt_state", "alt_llr", "contradicted"))
  expect_identical(r$calls[, old, with = FALSE], r0$calls[, old, with = FALSE])
  expect_identical(r$events, r0$events); expect_identical(r$thresholds, r0$thresholds); expect_identical(r$assignments, r0$assignments)
  expect_equal(r$segments[, !"contradicted_share"], r0$segments[, !"contradicted_share"])
  expect_true(all(is.na(r0$segments$contradicted_share)))
  expect_false(any(grepl("contradict", r0$notes))); expect_length(grep("contradict their clone's state", r$notes), 1)
})

test_that("the share per segment, the null table and the files", {
  r = contra_dev_run()
  a = r$assignments[assigned == TRUE]
  sg = r$segments[label != "neutral"]
  for (i in seq_len(nrow(sg))) {
    y = r$calls[level == "cell" & cell %in% a[clone == sg$clone[i], cell] & chrom == sg$chrom[i] & start == sg$start[i]]
    expect_equal(sg$contradicted_share[i], mean(y$contradicted))
  }
  expect_gt(max(sg$contradicted_share), 0)
  expect_true(all(is.na(r$segments[label == "neutral", contradicted_share])))
  nt = lasco:::null_fit_table(r$null_fit)[kind == "contradiction_thr"]
  expect_setequal(nt$class, unique(sg$state)); expect_true(all(nt$thr >= 5))
  out = tempfile("contra"); on.exit(unlink(out, recursive = TRUE))
  write_lasco(r, out)
  cl = fread(file.path(out, "calls.tsv"))
  expect_identical(tail(names(cl), 3), c("alt_state", "alt_llr", "contradicted"))
  expect_equal(cl$alt_llr, r$calls$alt_llr); expect_equal(cl$contradicted, r$calls$contradicted)
  expect_equal(read_lasco(out)$calls, r$calls)
  # a result of an earlier version has none of the columns
  old = r; old$calls = r$calls[, !c("alt_state", "alt_llr", "contradicted")]; old$segments = r$segments[, !"contradicted_share"]
  old$null_fit$clones$contradiction = NULL
  expect_silent(check_calls(old$calls)); expect_silent(check_segments(old$segments))
  write_lasco(old, out); b = read_lasco(out)
  expect_false("contradicted" %in% names(b$calls)); expect_equal(cn_heatmap_data(b, "cell")$segments, cn_heatmap_data(r, "cell")$segments)
})

test_that("without a reference pool the flag is NA, with a note, and the other columns are given", {
  r = caller_tumour(contra_input(), opts = list(control_min_len = 5e6, min_ref = 100), verbose = FALSE)
  x = r$calls[level == "cell"]
  expect_true(all(is.na(x$contradicted))); expect_false(anyNA(x$alt_llr))
  expect_length(grep("not set (NA): its cut-off needs a reference pool of at least 100 cells", r$notes, fixed = TRUE), 1)
})

test_that("contra_null: pool cells moved to a clone's state have its depth and haplotype fraction", {
  r = contra_run(); inp = lasco:::clone_input(contra_input(), params = caller_defaults())
  ev = r$segments[label != "neutral"]
  reg = lasco:::seg_regions(ev[, .(clone, chrom, start, end)], inp$regions); par = as.data.table(r$null_fit$clones$par)
  hyp = ev[, .(region = reg$region, clone, state, cn, ploidy, f_state = nA_of(state) / cn, nA_k = nA_of(state), nB_k = nB_of(state))]
  hyp[par, `:=`(c = i.c, a = i.a), on = "clone"]; hyp[, base_b := lasco:::clone_baseline(par, clone)]
  mem = r$assignments[assigned == TRUE, .(cell, clone)]; pool = r$assignments[ref_pool == TRUE, cell]
  f = function() lasco:::contra_null(inp, reg, hyp, pool, r$assignments, mem, par, inp$tpar, inp$rho, caller_defaults(), pool)
  n = f(); expect_equal(nrow(n), length(pool) * nrow(ev))
  m = n[, .(z = median(z * pmax(sd_null, 0.05)), f = sum(nA_o) / sum(n_o), z0 = c[1] * log2(cn[1] / base_[1]), f0 = 0.5 + a[1] * (f_state[1] - 0.5)), by = region]
  expect_lt(max(abs(m$z - m$z0)), 0.15); expect_lt(max(abs(m$f - m$f0)), 0.05)
  set.seed(5); a = runif(1); set.seed(5); g = f(); expect_identical(runif(1), a); expect_equal(g, n)   # seeded, stream kept
})
