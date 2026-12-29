# test-cell-order.R: a run does not depend on the order of its input (R/features.R, "cell order"): the cells of the
# extraction or of precomputed features and the rows of their long, votes and window tables, in both modes. The tables
# of a result list the cells in the order given. Shared definitions: helper-call-scn.R, helper-caller.R.

# features with the cells, the rows of the long and votes tables and the windows of the window depth in a random order
permute_features = function(f, seed = 5) {
  set.seed(seed)
  n = nrow(f$cells)
  o = sample(n)
  f$cells = f$cells[o]
  v = copy(f$votes)
  v[, cell := match(cell, o)]
  f$votes = v[sample(.N)]
  for (nm in intersect(c("long", "features"), names(f))) {               # the long table (clone_sim_input(): `features`)
    f[[nm]] = copy(f[[nm]])[sample(.N)]
    setattr(f[[nm]], "sorted", NULL)
  }
  if (!is.null(f$win)) {
    i = sample(nrow(f$win$x)); j = sample(n)
    f$win$windows = f$win$windows[i]; f$win$x = f$win$x[i, j]; f$win$e = f$win$e[i, j]
  }
  f
}
# rows of `d` in the order of the cells of `like`
in_order_of = function(d, like) d[match(like$cell, cell)]
plain = function(d) { d = as.data.table(d)[]; setattr(d, "sorted", NULL); setattr(d, "index", NULL); setattr(d, "ll", NULL); d }
expect_same = function(a, b, info) expect_equal(plain(a), plain(b), tolerance = 0, info = info)

test_that("cell_order / row_order / order_cells: C-locale order, sorted input untouched, a round trip", {
  expect_identical(c("b", "A", "a", "B-1", "B")[cell_order(c("b", "A", "a", "B-1", "B"))], c("A", "B", "B-1", "a", "b"))
  d = data.table(cell = c("a", "a", "b"), region = c("x", "y", "a"))
  expect_null(row_order(d, c("cell", "region")))
  expect_identical(row_order(d[3:1], c("cell", "region")), 3:1)
  expect_identical(row_order(data.table(cell = factor(c("b", "a"), levels = c("b", "a"))), "cell"), 2:1)
  expect_identical(sort_long(d), d)
  f = list(cells = data.table(cell = c("c", "a", "b"), n = 1:3),
           votes = data.table(cell = c(1L, 2L, 3L), atom = 1L, ps = 1L, nA = 4:6, nB = 0L),
           win = list(windows = data.table(chrom = c("chr2", "chr1"), start = 0), x = matrix(1:6, 2), e = matrix(6:1, 2)),
           long = data.table(cell = c("c", "a", "b"), region = "r", z = 1:3))
  s = sort_features(f)
  expect_identical(s$cells, data.table(cell = c("a", "b", "c"), n = c(2L, 3L, 1L)))
  expect_identical(s$votes[, .(cell, nA)], data.table(cell = 1:3, nA = c(5L, 6L, 4L)))
  expect_identical(s$win$x, matrix(c(4L, 3L, 6L, 5L, 2L, 1L), 2))
  expect_identical(s$win$windows$chrom, c("chr1", "chr2"))
  expect_identical(s$long$z, c(2L, 3L, 1L))
  expect_identical(sort_features(s), s)
  expect_identical(order_cells(s, f$cells$cell)[c("cells", "votes")], f[c("cells", "votes")])
})

test_that("cell_features: the order of the cells in the extraction does not change the features", {
  d = sim_dir("sim_tum2")
  s = sim_tum2
  ce = s$scn$cells$cell
  set.seed(11); o = sample(length(ce))
  p = s; p$scn = subset_scn(s$scn, cells = ce[o])
  p$fragments = copy(s$fragments)[, cell := match(cell, o)]              # the fragments' cell is a row of the cells table
  dp = file.path(tempdir(), "callscn_sim_tum2_permuted")
  unlink(dp, recursive = TRUE)
  invisible(capture.output(suppressMessages(write_sim_dataset(p, dp))))
  expect_identical(as.character(read_sample_depth(dp)$cells$cell), ce[o])
  # one unnamed group label per cell, in the order of the extraction
  run = function(dir, g, method = "model", ...) cell_features(dir, cells = ce, method = method, sex = "male", groups = g, verbose = FALSE,
                                            centromeres = cs_centromeres(s$scn$bins), ...)
  set.seed(3); s0 = .Random.seed
  a = run(d, s$scn$cells$cell_type)
  b = run(dp, s$scn$cells$cell_type[o])
  expect_identical(.Random.seed, s0)
  expect_identical(as.character(b$cells$cell), ce[o])                    # the order of the extraction
  expect_same(a$long, b$long, "long")
  expect_same(a$cells, in_order_of(b$cells, a$cells), "cells")
  va = copy(a$votes)[, cell := a$cells$cell[cell]]; vb = copy(b$votes)[, cell := b$cells$cell[cell]]
  setorder(va, cell, atom, ps); setorder(vb, cell, atom, ps)
  expect_same(va, vb, "votes")
  k = match(a$cells$cell, b$cells$cell)
  expect_identical(unname(a$win$x), unname(b$win$x[, k])); expect_identical(unname(a$win$e), unname(b$win$e[, k]))
  # reference cells by position (integer, logical) are those of the extraction's order, not of the sorted cells: the same
  # features as with their names, in either extraction, and not those with other cells as reference (cell-type depth: the
  # model depth uses no reference cells)
  i = which(s$scn$cells$cell_type[o] == "normal")[1:40]
  ref = ce[o][i]
  expect_false(setequal(ref, ce[i]))
  g = s$scn$cells$cell_type
  n0 = run(d, g, "celltype", ref_cells = ref)
  expect_false(isTRUE(all.equal(n0$long$z, run(d, g, "celltype", ref_cells = ce[i])$long$z)))
  for (sel in list(name = ref, integer = i, logical = seq_along(ce) %in% i)) {
    x = run(dp, g[o], "celltype", ref_cells = sel)
    expect_same(n0$long, x$long, paste("ref_cells", class(sel)))
    expect_identical(unname(n0$win$e), unname(x$win$e[, k]), info = class(sel))
  }
})

test_that("tumour mode: permuted input gives the same clones, assignments, segments and calls, in the order given", {
  s = sim_tum2
  cm = data.table(cell = s$scn$cells$cell, group = s$scn$cells$cell_type)
  f = suppressMessages(cell_features(sim_dir("sim_tum2"), cells = cm$cell, method = "model", sex = "male", phasing = "auto",
                                     groups = setNames(cm$group, cm$cell), centromeres = cs_centromeres(s$scn$bins), verbose = FALSE))
  f$null_fit = NULL                                                      # the input null is selected and fitted here too
  p = permute_features(f)
  same = function(a, b, info) {
    expect_identical(as.character(b$cells$cell), as.character(p$cells$cell), info = info)
    expect_identical(as.character(b$assignments$cell), as.character(p$cells$cell), info = info)
    for (nm in c("cells", "assignments")) expect_same(a[[nm]], in_order_of(b[[nm]], a[[nm]]), paste(info, nm))
    for (nm in c("clones", "segments", "profiles", "calls", "events", "thresholds")) expect_same(a[[nm]], b[[nm]], paste(info, nm))
    for (nm in c("tpar", "rho")) expect_identical(a$null_fit[[nm]], b$null_fit[[nm]], info = paste(info, nm))
    expect_identical(a$notes, b$notes, info = info)
  }
  set.seed(3); s0 = .Random.seed
  a = caller_tumour(f, verbose = FALSE)
  b = caller_tumour(p, verbose = FALSE)
  expect_identical(.Random.seed, s0)
  expect_gt(uniqueN(a$assignments[confident == TRUE, clone]), 1)
  same(a, b, "caller_tumour")
  # call_scn() on precomputed features: the same, and its long table keeps the rows as given
  r = suppressWarnings(call_scn(sim_dir("sim_tum2"), "tumour", features = p, verbose = FALSE))
  expect_same(a$assignments, in_order_of(r$assignments, a$assignments), "call_scn assignments")
  for (nm in c("clones", "segments", "calls")) expect_same(a[[nm]], r[[nm]], paste("call_scn", nm))
  expect_identical(as.character(r$cells$cell), as.character(p$cells$cell))
  expect_identical(as.character(r$features$cell), p$long$cell)
  expect_identical(as.character(r$features$region), p$long$region)
})

test_that("tumour mode: permuted input gives the same alternative states and contradicted cells", {
  # sim_tum2 above has too few null rows for the cut-offs and no cell that differs from its clone. Without the floor
  # (contra_min_llr 0) the cut-offs are the quantiles of the null rows, whose votes are drawn at random
  p = permute_features(contra_dev_input())
  expect_false(identical(p$cells$cell, contra_dev_input()$cells$cell))
  a = contra_dev_call(contra_min_llr = 0)
  b = contra_dev_call(p, contra_min_llr = 0)
  x = a$calls[level == "cell"]
  expect_false(anyNA(x$contradicted)); expect_true(all(contra_dev$cell %in% x[contradicted == TRUE & chrom == "chr2", cell]))
  y = b$calls[level == "cell"][x[, .(cell, region)], on = c("cell", "region")]
  for (nm in c("alt_state", "alt_llr", "contradicted")) expect_identical(y[[nm]], x[[nm]], info = nm)
  expect_identical(b$segments$contradicted_share, a$segments$contradicted_share); expect_gt(max(a$segments$contradicted_share, na.rm = TRUE), 0)
  cu = a$null_fit$clones$contradiction
  expect_gt(max(cu$thr$thr), 0)
  expect_equal(b$null_fit$clones$contradiction, cu, tolerance = 0)
  expect_same(a$calls, b$calls, "calls"); expect_same(a$segments, b$segments, "segments")
  expect_identical(b$notes, a$notes)
})

test_that("normal mode: permuted input gives the same null cells, thresholds, calls and events, in the order given", {
  a = norm_result()
  p = permute_features(norm_features())
  x = call_w(sim_dir("sim_norm_f"), "normal", features = p, verbose = FALSE)
  b = x$r
  by_row = function(d, like) d[like[, .(cell, region)], on = c("cell", "region")]
  expect_same(a$cells, in_order_of(b$cells, a$cells), "cells")
  expect_same(a$scores, by_row(b$scores, a$scores), "scores")
  cl = function(r, lv) r$calls[(level == "cell") == lv]
  expect_same(cl(a, TRUE), by_row(cl(b, TRUE), cl(a, TRUE)), "cell calls")
  expect_same(cl(a, FALSE), cl(b, FALSE), "pool calls")
  for (nm in c("thresholds", "events", "regions", "pools")) expect_same(a[[nm]], b[[nm]], nm)
  expect_setequal(a$null_fit$null_cells, b$null_fit$null_cells)
  for (nm in c("tpar", "rho")) expect_identical(a$null_fit[[nm]], b$null_fit[[nm]], info = nm)
  # the cells in the order of the rows given, the scores and the per-cell calls in that of the rows
  expect_identical(as.character(b$cells$cell), unique(p$long$cell))
  pos = function(d) p$long[d[, .(cell, region)], on = c("cell", "region"), which = TRUE]
  expect_false(is.unsorted(pos(b$scores)))
  expect_false(is.unsorted(pos(cl(b, TRUE))))
  expect_identical(as.character(b$features$region), p$long$region)
  # caller_normal() on its own, without an embedding
  d = norm_features()$long
  set.seed(8); q = copy(d)[sample(.N)]
  keep = unique(d$cell)[1:60]
  r1 = suppressWarnings(caller_normal(d[cell %in% keep], n_draws = 0)); r2 = suppressWarnings(caller_normal(q[cell %in% keep], n_draws = 0))
  expect_same(r1$scores, by_row(r2$scores, r1$scores), "caller_normal scores")
  expect_same(r1$thresholds, r2$thresholds, "caller_normal thresholds")
  expect_same(r1$cells, in_order_of(r2$cells, r1$cells), "caller_normal cells")
  expect_identical(as.character(r2$cells$cell), unique(q[cell %in% keep, cell]))
})

test_that("scn_embedding: the order of the cells changes the order of the rows only", {
  d = sim_dir("sim_flat")
  ce = sim_flat$scn$cells$cell
  a = scn_embedding(d)
  b = scn_embedding(d, cells = rev(ce))
  expect_identical(rownames(b), rev(rownames(a)))
  expect_identical(b[rownames(a), ], a)
})
