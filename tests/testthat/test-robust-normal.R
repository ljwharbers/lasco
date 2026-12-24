# test-robust-normal.R: input robustness of normal mode (R/caller.R, R/caller_core.R, R/call_scn.R, R/features.R,
# R/event_fdr.R): runs without any null cell stop with the cause, embeddings with 10x barcodes or too few cells, events
# of a features-only run (no coordinates), partial and invalid parameter lists, factor columns, warnings repeated by
# the passes of one call_scn() run, and bin sizes other than 100 kb.
# Fixtures: fake features (helper-caller.R) and a small simulation written in the extraction layout (60 cells, three
# autosomes and chrX), built lazily and cached.

rn_rg = fake_regions()[class %in% c("arm", "chrom", "5Mb")]
rn_ff = fake_features(120, rn_rg, seed = 3)
rn_fe = function(long = rn_ff) list(long = long, regions = rn_rg, cells = unique(long[, .(cell, stratum, n_frag)]))
# warnings of an expression collected: list(v = value, w = messages)
rn_collect = function(expr) {
  w = character()
  v = withCallingHandlers(expr, warning = function(cnd) { w <<- c(w, conditionMessage(cnd)); invokeRestart("muffleWarning") })
  list(v = v, w = w)
}
# centromere table of sim_genome(): p = [0, 0.4 x length)
rn_centromeres = function(bins) {
  cs = bins[, .(len = max(end)), by = chrom]
  cs[, .(chrom, cstart = 1, cen_left = 0.4 * len, cen_right = 0.4 * len, cend = len)]
}
rn_cache = new.env()
rn_sim = function(key = "s100k", bin_size = 1e5, n_cells = 60) {
  if (is.null(rn_cache[[key]])) {
    s = simulate_scn(n_cells = n_cells, genome = sim_genome(c(chr1 = 30e6, chr2 = 20e6, chr3 = 20e6, chrX = 20e6), bin_size = bin_size),
                     sex = "female", cell_types = c(epi = 1), depth = c(meanlog = log(15000), sdlog = 0.3), events = NULL,
                     multiplet_rate = 0.05, phase_block_mean = 1e9, switch_rate = 2e-6, seed = 1)
    d = file.path(tempdir(), paste0("robust_normal_", key))
    unlink(d, recursive = TRUE)
    invisible(capture.output(suppressMessages(write_sim_dataset(s, d))))
    rn_cache[[key]] = list(dir = d, bins = s$scn$bins, cells = s$scn$cells$cell)
  }
  rn_cache[[key]]
}
rn_call = function(s, ...) call_scn(s$dir, "normal", sex = "female", centromeres = rn_centromeres(s$bins), embedding = FALSE,
                                    verbose = FALSE, caller_args = list(n_draws = 500), ...)

# ---- 1. no null cell; thresholds on few null rows -------------------------------------------------------------

test_that("caller_normal: no null cell stops early with the cause and points to null_cells = \"select\"", {
  f1 = copy(rn_ff)[, null_cell := FALSE]
  expect_error(caller_normal(f1, regions = rn_rg), "no null rows to fit the null on: 0 of 120 cells are null cells")
  expect_error(caller_normal(f1, regions = rn_rg), "null_cells = \"select\"", fixed = TRUE)
  # flagged cells that are all multiplets
  f2 = copy(rn_ff)
  nc = unique(f2$cell)[1:5]
  f2[, null_cell := cell %in% nc]
  expect_error(caller_normal(f2, regions = rn_rg, multiplets = nc), "0 of 120 cells are null cells.*5 flagged cells are multiplets")
  # null cells whose rows are all off the null chromosomes
  expect_error(caller_normal(rn_ff, regions = rn_rg, null_cells = "features", null_chroms = "chr3"), "120 of 120 cells are null cells.*with 0 null rows")
  # without allele votes too (before: no threshold for any region, no call)
  f3 = copy(f1)[, `:=`(nA = 0, nB = 0, n_hap = 0, f = NA_real_)]
  expect_error(suppressWarnings(caller_normal(f3, regions = rn_rg)), "no null rows to fit the null on")
})

test_that("call_scn: flat cells of cell_meta are matched against the data in the notes; none flat stops early", {
  s = rn_sim()
  # every cell flat FALSE: no null cell, the early stop of caller_normal
  cm0 = data.table(cell = s$cells, flat = FALSE)
  expect_error(suppressWarnings(rn_call(s, cell_meta = cm0)), "no null rows to fit the null on: 0 of [0-9]+ cells are null cells")
  # flat cells that are not cells of the run: a warning and a note (the run selects its null cells)
  x = rn_collect(rn_call(s, cells = s$cells[1:40], cell_meta = data.table(cell = s$cells[41:60], flat = TRUE)))
  expect_length(grep("none of the 20 cell_meta flat barcodes", x$w, fixed = TRUE), 1)
  expect_true(any(grepl("cell_meta flat: 20 given, 0 matched in the data", x$v$notes, fixed = TRUE)))
  # flat cells given with the 10x suffix: matched
  cm = data.table(cell = paste0(s$cells, "-1"), flat = seq_along(s$cells) <= 30)
  r = suppressWarnings(rn_call(s, cell_meta = cm))                  # 30 null cells: few null rows (a warning)
  expect_true(any(grepl("cell_meta flat: 30 given, [0-9]+ matched in the data", r$notes)))
  expect_true(any(grepl("^null cells: features", r$notes)))
})

test_that("caller_normal: per-cell thresholds on few null rows give one note, and a warning when very few", {
  r = caller_normal(rn_ff, regions = rn_rg, null_cells = "features", n_draws = 500)       # 120 cells x 5 autosomes: 600 chromosome null rows
  nt = grep("^per-cell thresholds from fewer than 1000 null rows", r$notes, value = TRUE)
  expect_length(nt, 1)
  expect_match(nt, "chrom (fallback over strata): 600", fixed = TRUE)
  # 15 cells: 75 chromosome null rows, a warning with the same text; thresholds and calls unchanged by the note
  f15 = fake_features(15, rn_rg, seed = 4)
  x = rn_collect(caller_normal(f15, regions = rn_rg, null_cells = "features", pool_classes = character()))
  w = grep("per-cell thresholds from fewer than 1000 null rows", x$w, value = TRUE)
  expect_length(w, 1)
  expect_match(w, "chrom (fallback over strata): 75", fixed = TRUE)
  expect_true(any(grepl("^per-cell thresholds from fewer than 1000 null rows", x$v$notes)))
})

# ---- 2. embedding ---------------------------------------------------------------------------------------------

test_that("call_scn: a given embedding loses the 10x suffix of its row names, and a data.frame needs row names", {
  set.seed(1)
  cells = unique(rn_ff$cell)
  emb = matrix(rnorm(length(cells) * 5), length(cells), 5, dimnames = list(paste0(cells, "-1"), NULL))
  r = call_scn(tempdir(), "normal", features = rn_fe(), embedding = emb, verbose = FALSE, caller_args = list(n_draws = 500))
  expect_true("knn" %in% r$pools$kind)
  expect_true(any(r$thresholds$level == "pool_knn"))
  expect_true(any(grepl("embedding: 120 given, 120 matched in the data", r$notes, fixed = TRUE)))
  expect_identical(rownames(r$embedding), cells)
  # a data.frame with the cells as row names is the same embedding
  rd = call_scn(tempdir(), "normal", features = rn_fe(), embedding = as.data.frame(emb), verbose = FALSE,
                caller_args = list(n_draws = 500))
  expect_identical(rd$calls, r$calls)
  # without row names (a data.frame's automatic ones, a data.table) it stops
  expect_error(call_scn(tempdir(), "normal", features = rn_fe(), embedding = as.data.frame(unname(emb)), verbose = FALSE),
               "needs the cell ids as row names")
  expect_error(call_scn(tempdir(), "normal", features = rn_fe(), embedding = as.data.table(emb, keep.rownames = "cell"),
                        verbose = FALSE), "needs the cell ids as row names")
})

test_that("caller_normal: kNN pools are skipped with a warning when the embedding holds fewer than 2 pooled cells", {
  set.seed(2)
  cells = unique(rn_ff$cell)
  bad = matrix(rnorm(length(cells) * 5), length(cells), 5, dimnames = list(paste0("x", seq_along(cells)), NULL))
  x = rn_collect(caller_normal(rn_ff, regions = rn_rg, embedding = bad, n_draws = 500))
  expect_length(grep("kNN pools skipped: 0 of the 120 pooled cells are in the embedding", x$w, fixed = TRUE), 1)
  expect_true(any(grepl("^kNN pools skipped", x$v$notes)))
  expect_false("knn" %in% x$v$pools$kind)
  # without row names: the same
  x2 = rn_collect(caller_normal(rn_ff, regions = rn_rg, embedding = unname(bad), n_draws = 500))
  expect_length(grep("kNN pools skipped", x2$w, fixed = TRUE), 1)
  # 15 cells in the embedding: pools built but not thresholded (too few null cells for null kNN pools): a note
  few = matrix(rnorm(15 * 5), 15, 5, dimnames = list(cells[1:15], NULL))
  r = caller_normal(rn_ff, regions = rn_rg, embedding = few, null_cells = "features", n_draws = 500)
  expect_true("knn" %in% r$pools$kind)
  expect_false(any(r$thresholds$level == "pool_knn"))
  expect_true(any(grepl("kNN pools: 15 pools built but not called: 15 null cells are in the embedding", r$notes, fixed = TRUE)))
})

test_that("caller_normal: too few null cells for random null pools skips the pooled calls with a warning", {
  f10 = copy(rn_ff)
  nc = unique(f10$cell)[1:10]
  f10[, null_cell := cell %in% nc]
  x = rn_collect(caller_normal(f10, regions = rn_rg, n_draws = 500))
  expect_length(grep("pooled calls of random pools skipped", x$w, fixed = TRUE), 1)
  expect_true(any(grepl("^pooled calls of random pools skipped: no null pools from the 10 null cells", x$v$notes)))
  expect_false(any(x$v$thresholds$level == "pool_type"))
  expect_false(any(x$v$calls$level == "pool"))
  # pooled_thresholds itself returns an empty thresholds table
  sc = x$v$scores
  pt = pooled_thresholds(sc[is_null == TRUE], function(cells, seed) make_pools(cells, NULL, 20, seed), n_draws = 100, cv = FALSE,
                         standardize = TRUE)
  expect_equal(nrow(pt), 0)
  expect_silent(check_thresholds(pt))
})

# ---- 3. events without coordinates ----------------------------------------------------------------------------

# consolidate_calls() as of 0.1.1 (the nesting rule on coordinates is unchanged)
consolidate_calls_011 = function(calls, regions = NULL, reportable_only = TRUE) {
  x = as.data.table(calls)[called == TRUE]
  if (reportable_only) x = x[reportable == TRUE]
  if (nrow(x) == 0) return(NULL)
  if (!is.null(regions)) {
    rg = as.data.table(regions); k = match(x$region, rg$region)
    fs = which(is.na(x$start) & !is.na(k)); fe = which(is.na(x$end) & !is.na(k))
    set(x, i = fs, j = "start", value = as.numeric(rg$start[k[fs]]))
    set(x, i = fe, j = "end", value = as.numeric(rg$end[k[fe]]))
  }
  x[, `:=`(start_ = fifelse(is.na(start), 0, start), end_ = fifelse(is.na(end), fifelse(class == "chrom", Inf, 1e12), end))]
  x[, size_ := end_ - start_]
  setorder(x, level, cell, chrom, state, -size_, -score)
  nest = function(s, e) {
    id = integer(length(s)); es = numeric(); ee = numeric()
    for (i in seq_along(s)) {
      h = which(s[i] >= es & e[i] <= ee)
      if (length(h)) id[i] = h[1] else { es = c(es, s[i]); ee = c(ee, e[i]); id[i] = length(es) }
    }
    id
  }
  x[, ev := nest(start_, end_), by = .(level, cell, chrom, state)]
  out = x[, .(start = start[1], end = end[1], top_region = region[1], score = score[1], top_class = class[1], n_regions = .N),
          by = .(level, cell, chrom, state, ev)]
  out[, ev := NULL]
  setcolorder(out, c("cell", "chrom", "start", "end", "state", "top_region", "score", "level", "top_class", "n_regions"))
  out[]
}

test_that("consolidate_calls: without coordinates the arms of a chromosome stay separate events and tiles do not nest under them", {
  cl = data.table(cell = "c1", region = c("chr1", "chr1p", "chr1q", "5Mb|chr1:0", "5Mb|chr1:30000000", "10Mb|chr1:0"),
                  class = c("chrom", "arm", "arm", "5Mb", "5Mb", "10Mb"), chrom = "chr1",
                  start = c(NA, NA, NA, 0, 3e7, 0), end = c(NA, NA, NA, 5e6, 3.5e7, 1e7), state = "loss",
                  score = c(10, 9, 8, 7, 6, 5), called = TRUE, level = "cell", reportable = TRUE)
  # the chromosome holds everything of its chromosome
  e1 = consolidate_calls(cl)
  expect_equal(nrow(e1), 1)
  expect_equal(e1$n_regions, 6)
  # without it: p and q apart; the 5 Mb tile at 0 nests in the 10 Mb tile, the other tile is its own event
  e2 = consolidate_calls(cl[class != "chrom"])
  expect_setequal(e2$top_region, c("chr1p", "chr1q", "10Mb|chr1:0", "5Mb|chr1:30000000"))
  expect_equal(e2[top_region == "10Mb|chr1:0", n_regions], 2L)
  # a features-only caller_normal run: a 1p and a 1q loss of one cell are two events
  f3 = fake_features(120, rn_rg, events = data.table(cell = 5, region = c("chr1p", "chr1q"), state = "loss"), seed = 3)
  r = caller_normal(f3, regions = NULL, n_draws = 500)
  expect_true(all(c("chr1p", "chr1q") %in% r$calls[cell == "cell_0005" & called == TRUE, region]))
  e5 = r$events[cell == "cell_0005" & level == "cell" & chrom == "chr1"]
  expect_setequal(e5$top_region, c("chr1p", "chr1q"))
  # with regions (coordinates) the events are those of the 0.1.1 rule
  rr = caller_normal(f3, regions = rn_rg, n_draws = 500, loh_label = "score", gain_rule = "score")
  expect_identical(rr$events, consolidate_calls_011(rr$calls, rn_rg))
})

test_that("consolidate_calls: with coordinates the events are unchanged", {
  set.seed(9)
  n = 400
  cls = sample(c("chrom", "arm", "5Mb", "10Mb", "20Mb"), n, replace = TRUE)
  st = round(runif(n, 0, 50e6))
  len = c(chrom = 60e6, arm = 30e6, `5Mb` = 5e6, `10Mb` = 1e7, `20Mb` = 2e7)[cls]
  st[cls == "chrom"] = 0
  cl = data.table(cell = sample(sprintf("c%d", 1:6), n, replace = TRUE), region = sprintf("r%d", seq_len(n)), class = cls,
                  chrom = sample(c("chr1", "chr2"), n, replace = TRUE), start = st, end = st + len,
                  state = sample(c("loss", "gain"), n, replace = TRUE), score = round(runif(n, 1, 50), 1),
                  called = runif(n) < 0.8, level = sample(c("cell", "pool"), n, replace = TRUE), reportable = runif(n) < 0.9)
  expect_identical(consolidate_calls(cl), consolidate_calls_011(cl))
})

# ---- 4. partial parameter lists -------------------------------------------------------------------------------

test_that("partial params are completed with the defaults in cell_features() and call_scn()", {
  s = rn_sim()
  cen = rn_centromeres(s$bins)
  f0 = cell_features(s$dir, sex = "female", centromeres = cen)
  fp = cell_features(s$dir, sex = "female", centromeres = cen, params = list(seed = 1))
  expect_identical(fp$long, f0$long)
  p = caller_defaults()
  p$null_q = 0.995
  r1 = rn_call(s, params = list(null_q = 0.995))
  r2 = rn_call(s, params = p)
  for (k in c("calls", "events", "thresholds")) expect_identical(r1[[k]], r2[[k]], info = k)
  # haploid_model "auto" is recorded as the value used (FALSE: a female sample)
  expect_identical(r1$params[names(p)], modifyList(p, list(haploid_model = FALSE)))
  # the normal: block of a parameter list still reaches caller_normal
  r3 = rn_call(s, params = list(null_q = 0.995, normal = list(pool_loo = FALSE)))
  expect_false(r3$params$normal$pool_loo)
  expect_true(any(grepl("called on s_comb", r3$notes, fixed = TRUE)))
})

# ---- 5. parameter validation ----------------------------------------------------------------------------------

test_that("check_params accepts the defaults and caller.yaml and names the parameter of a bad value", {
  def = caller_defaults()
  expect_silent(check_params(def))
  expect_silent(check_params(caller_params()))
  expect_silent(check_params(modifyList(def, list(win_min = 0, strata_breaks = numeric(), strata_labels = "all"))))
  expect_silent(check_params(modifyList(def, list(strata_labels = NULL))))
  expect_silent(check_params(modifyList(def, list(n_folds = 5, tile_sizes = c("20Mb" = 2e7)))))
  bad = list(null_q = 0.001, null_q = 1, null_q = c(0.99, 0.999), null_q = "0.999", eps = 0, eps = 0.5, sd_floor = 0,
             n_folds = 1, n_folds = 2.5, n_pool = 1, min_null_rows = 0, shifts = c(loss = 0.5, gain = 0.57),
             shifts = c(-1, 1), shifts = c(loss = -1), k_amp = 0, seed = NA, seed = c(1, 2), strata_breaks = c(5e4, 2e4),
             strata_breaks = c(2e4, NA), win_min = -1, win_size = 0, tile_sizes = c("7Mb" = 7e6), tile_sizes = c("5Mb" = -1),
             tile_sizes = c(5e6, 1e7))
  for (i in seq_along(bad)) {
    k = names(bad)[i]
    p = def
    p[k] = list(bad[[i]])
    expect_error(check_params(p, "f"), paste0("^f: params\\$", k, " must be"), info = paste(k, format(bad[[i]])))
  }
  # a budget written as a quantile: the message says what null_q means
  expect_error(check_params(modifyList(def, list(null_q = 0.001))), "quantile of the null scores.*0\\.999")
  p = def
  p$strata_breaks = c(1e4, 2e4, 5e4)
  expect_error(check_params(p), "params\\$strata_labels must have one label more than params\\$strata_breaks \\(3 breaks, 3 labels\\)")
  # the entry points check after filling a partial list
  expect_error(caller_normal(rn_ff, params = list(null_q = 0.001)), "caller_normal: params\\$null_q")
  expect_error(select_null_cells(rn_ff, params = list(eps = 0.6)), "select_null_cells: params\\$eps")
  expect_error(null_selection_check(rn_ff, params = list(n_pool = 1)), "null_selection_check: params\\$n_pool")
  expect_error(call_scn(tempdir(), "normal", features = rn_fe(), params = list(n_folds = 1), embedding = FALSE, verbose = FALSE),
               "call_scn: params\\$n_folds")
  expect_error(cell_features(file.path(tempdir(), "no_such_dir"), params = list(null_q = 2)), "cell_features: params\\$null_q")
  expect_error(pooled_thresholds(rn_ff, function(cells, seed) NULL, params = list(k_amp = -1)), "pooled_thresholds: params\\$k_amp")
})

# ---- 6. factor columns ----------------------------------------------------------------------------------------

test_that("caller_normal: factor columns of the features are read as character", {
  r0 = caller_normal(rn_ff, regions = rn_rg, n_draws = 500)
  f6 = copy(rn_ff)[, `:=`(class = factor(class), region = factor(region), chrom = factor(chrom), sd_class = factor(sd_class),
                         stratum = factor(stratum))]
  r6 = caller_normal(f6, regions = rn_rg, n_draws = 500)
  for (k in c("calls", "events", "thresholds", "cells")) expect_identical(r6[[k]], r0[[k]], info = k)
  expect_true(is.factor(f6$class))                                   # the input is not modified
})

# ---- 7. repeated warnings -------------------------------------------------------------------------------------

test_that("call_scn: each distinct warning appears once per run (main run, mask pass and null check)", {
  f7 = copy(rn_ff)[, `:=`(nA = 0, nB = 0, n_hap = 0, f = NA_real_)]
  x = rn_collect(call_scn(tempdir(), "normal", features = rn_fe(f7), embedding = FALSE, verbose = FALSE, null_check = TRUE,
                          caller_args = list(n_draws = 500)))
  expect_length(grep("no allele votes", x$w, fixed = TRUE), 1)
  expect_equal(anyDuplicated(x$w), 0L)
  # window columns that match no fraction: the warnings of select_null_cells() and caller_normal(), once each
  f8 = copy(rn_ff)[, wal_f500 := 1]
  x = rn_collect(call_scn(tempdir(), "normal", features = rn_fe(f8), embedding = FALSE, verbose = FALSE, null_check = TRUE,
                          null_cells = "select", caller_args = list(n_draws = 500)))
  expect_length(grep("select_null_cells: the window columns", x$w, fixed = TRUE), 1)
  expect_length(grep("window columns wal_f500 match no allelic row fraction", x$w, fixed = TRUE), 1)
  expect_equal(anyDuplicated(x$w), 0L)
  # null_selection_check() on its own: once per check
  y = rn_collect(null_selection_check(f7))
  expect_length(grep("no allele votes", y$w, fixed = TRUE), 1)
})

# ---- 8. bin sizes ---------------------------------------------------------------------------------------------

test_that("scn_embedding: the default high-pass window is 2.1 Mb in bins (21 at 100 kb); an explicit one is in bins", {
  b = function(w) data.table(chrom = "chr1", start = c(0, w, 2 * w), end = c(w, 2 * w, 3 * w))
  expect_identical(hp_window_bins(b(1e5)), 21)
  expect_identical(hp_window_bins(b(5e4)), 43)
  expect_identical(hp_window_bins(b(1e6)), 3)
  expect_identical(hp_window_bins(b(2e5)), 11)
  s = rn_sim()
  expect_identical(scn_embedding(s$dir), scn_embedding(s$dir, hp_window = 21))
  s50 = rn_sim("s50k", bin_size = 5e4, n_cells = 30)
  e50 = scn_embedding(s50$dir, n_pc = 5)
  expect_identical(e50, scn_embedding(s50$dir, n_pc = 5, hp_window = 43))
  expect_false(isTRUE(all.equal(e50, scn_embedding(s50$dir, n_pc = 5, hp_window = 21))))
})

test_that("cell_features stops on bins wider than the 1 Mb windows", {
  s2 = rn_sim("s2Mb", bin_size = 2e6, n_cells = 20)
  expect_error(cell_features(s2$dir, sex = "female", centromeres = rn_centromeres(s2$bins)), "bins are 2 Mb wide")
})
