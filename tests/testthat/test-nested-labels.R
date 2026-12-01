# test-nested-labels.R: consistency of the nested per-cell rows of one cell and chromosome in normal mode: the label
# inheritance of the LOH family (inherit_loh_label(), part of caller_normal(loh_label = "z")) and the extent rule of
# chromosome window gains (window_gain_extent(), part of gain_rule = "window"), on hand-made
# nests (every branch, row order), on the window-gain simulation (helper-window-gain.R: one event per planted event),
# their order and interplay, the downstream tables and the defaults left unchanged.

# ---- hand-made nests: label inheritance --------------------------------------------------------------------------

# One cell. N(0, 1) depth null (no tpar) at sd_null 0.2: at q 0.99 up = max(0.57 / 0.4, qnorm(0.99)) = 2.326,
# dn = min(-0.98 / 0.4, -qnorm(0.99)) = -2.45 (at q 0.95 up = 1.645). Regions with coordinates (Mb):
#   chr1 0-100 (arms 0-40 / 40-100), chr2 0-60 (24-60), chr3 0-100, chr4 0-60 (0-24), chr21 0-20 (tiles of the same extent),
#   chr5 without coordinates (chromosome and arm; a 20 Mb tile with coordinates).
nl_calls = function() {
  r = data.table(
    region = c("chr1", "chr1p", "chr1q", "50Mb|chr1:0", "50Mb|chr1:50000000", "20Mb|chr1:0", "20Mb|chr1:20000000",
               "20Mb|chr1:60000000", "20Mb|chr1:80000000", "20Mb|chr1:40000000",
               "chr2", "chr2p", "chr2q",
               "chr3", "chr3p", "50Mb|chr3:0", "20Mb|chr3:60000000",
               "chr4", "chr4p", "20Mb|chr4:0",
               "chr21", "50Mb|chr21:0", "20Mb|chr21:0",
               "chr5", "chr5q", "20Mb|chr5:0",
               "chr6", "chr6q"),
    class = c("chrom", "arm", "arm", "50Mb", "50Mb", "20Mb", "20Mb", "20Mb", "20Mb", "20Mb",
              "chrom", "arm", "arm",
              "chrom", "arm", "50Mb", "20Mb",
              "chrom", "arm", "20Mb",
              "chrom", "50Mb", "20Mb",
              "chrom", "arm", "20Mb",
              "chrom", "arm"),
    start = c(0, 0, 40, 0, 50, 0, 20, 60, 80, 40,  0, 0, 24,  0, 0, 0, 60,  0, 0, 0,  0, 0, 0,  NA, NA, 0,  0, 40) * 1e6,
    end = c(100, 40, 100, 50, 100, 20, 40, 80, 100, 60,  60, 24, 60,  100, 40, 50, 80,  60, 24, 20,  20, 20, 20,  NA, NA, 20,
            100, 100) * 1e6,
    state = c("cnloh", "loss", "gain", "loss", "loss", "gain", "cnloh", "gain", "gain", "loss",
              "loss", "cnloh", "gain",
              "cnloh", "cnloh", "loss", "gain",
              "gain", "cnloh", "cnloh",
              "cnloh", "gain", "loss",
              "cnloh", "gain", "loss",
              "loss", "gain"),
    config = c("2:0", "1:0", "3:0", "1:0", "1:0", "3:0", "2:0", "3:0", "2:1", NA,
               "1:0", "2:0", "3:0",
               "2:0", "2:0", "1:0", "3:0",
               "3:0", "2:0", "2:0",
               "2:0", "3:0", "1:0",
               "2:0", "3:0", "1:0",
               "1:0", "3:0"),
    z = c(0.5, -3, 2, -1, -1, 5, 0, 5, 3, -3,
          -3, 3, 4,
          0, 6, -3, 4,
          4, 0, 0,
          0, 1, -1,
          0, 1, -1,
          -3, 2),
    called = c(rep(TRUE, 9), TRUE, rep(TRUE, 18)),
    reportable = c(TRUE, TRUE, TRUE, TRUE, TRUE, FALSE, FALSE, TRUE, TRUE, FALSE,
                   TRUE, TRUE, TRUE,
                   TRUE, TRUE, TRUE, TRUE,
                   FALSE, TRUE, FALSE,
                   TRUE, TRUE, FALSE,
                   TRUE, TRUE, FALSE,
                   TRUE, TRUE),
    resolved = NA_character_)
  r[region == "chr1q", resolved := "label cnloh > gain"]
  r[region == "chr4", resolved := "window gain (was cnloh); extent chr4q"]
  r[, `:=`(cell = "c1", chrom = fifelse(class %in% c("chrom"), region, fifelse(class == "arm", sub("[pq]$", "", region),
                                                                                sub(":.*$", "", sub("^[^|]*\\|", "", region)))),
           score = 20, thr = 5, level = "cell", source = "cell", sd_null = 0.2)]
  # a depth-only loss (no config) and an uncalled CN-LOH under chr1: not in the family
  r[region == "20Mb|chr1:40000000", config := NA_character_]
  r = rbind(r, data.table(region = "chr6p", class = "arm", start = 0, end = 40e6, state = "cnloh", config = NA_character_, z = 0,
                          called = FALSE, reportable = FALSE, resolved = NA_character_, cell = "c1", chrom = "chr6", score = 1,
                          thr = 5, level = "cell", source = "cell", sd_null = 0.2))
  pool = copy(r[region == "chr1q"])[, `:=`(cell = "pool1", level = "pool")]
  setcolorder(r, c("cell", "region", "class", "chrom", "start", "end", "state", "score", "thr", "called", "level", "source",
                   "reportable", "resolved", "config", "z", "sd_null"))
  rbind(r, pool)
}

test_that("inherit_loh_label: nested LOH rows take the label of their smallest reportable parent", {
  h = nl_calls()
  r = inherit_loh_label(h, NULL, q = 0.99)
  by = function(reg, col = "state") r[level == "cell" & region == reg][[col]]
  # chr1 CN-LOH: chr1q (gain, z 2 below the 0.99 bound 2.326) and the 50 Mb loss (z -1) take CN-LOH; chr1p (loss,
  # z -3 below -2.45) is a decisive sub-event and keeps its label
  expect_identical(c(by("chr1q"), by("50Mb|chr1:50000000"), by("chr1p")), c("cnloh", "cnloh", "loss"))
  expect_identical(c(by("chr1q", "config"), by("chr1p", "config")), c("2:0", "1:0"))
  # the whole story: the row's own z relabel, then the inherited label
  expect_identical(by("chr1q", "resolved"), "label cnloh > gain; label gain > cnloh (nested in chr1)")
  expect_identical(by("50Mb|chr1:50000000", "resolved"), "label loss > cnloh (nested in chr1q)")
  # 20 Mb rows always inherit, from the smallest containing parent: within the decisive arm its loss (z 5 does not help),
  # within chr1q the 50 Mb tile (50-100 Mb, smaller than the arm)
  expect_identical(c(by("20Mb|chr1:0"), by("20Mb|chr1:20000000"), by("20Mb|chr1:60000000")), c("loss", "loss", "cnloh"))
  expect_identical(by("20Mb|chr1:0", "resolved"), "label gain > loss (nested in chr1p)")
  expect_identical(by("20Mb|chr1:60000000", "resolved"), "label gain > cnloh (nested in 50Mb|chr1:50000000)")
  expect_identical(by("20Mb|chr1:0", "config"), "1:0")
  # the 50 Mb tile across the centromere (0-50 Mb) lies only in the chromosome: CN-LOH (its z -1 is not decisive)
  expect_identical(by("50Mb|chr1:0"), "cnloh")
  # not in the family: a 2:1 gain, a depth-only loss (no config), an uncalled row; and the pool row
  expect_identical(c(by("20Mb|chr1:80000000"), by("20Mb|chr1:40000000"), by("chr6p")), c("gain", "loss", "cnloh"))
  expect_true(all(is.na(c(by("20Mb|chr1:80000000", "resolved"), by("20Mb|chr1:40000000", "resolved"), by("chr6p", "resolved")))))
  expect_identical(r[level == "pool"], h[level == "pool"])
  # chr2 loss: the q-arm 3:0 gain with z 4 (above 2.326) is decisive; the p-arm CN-LOH (z 3) takes the loss (CN-LOH is
  # never decisive)
  expect_identical(c(by("chr2q"), by("chr2p")), c("gain", "loss"))
  # chr3 CN-LOH: a 50 Mb loss (0-50 Mb) with z -3 is decisive, and the p arm (0-40 Mb) within it takes its loss; a
  # 20 Mb gain with z 4 is not decisive (20 Mb always inherits)
  expect_identical(c(by("50Mb|chr3:0"), by("chr3p"), by("20Mb|chr3:60000000")), c("loss", "loss", "cnloh"))
  expect_identical(by("chr3p", "resolved"), "label cnloh > loss (nested in 50Mb|chr3:0)")
  # chr4: a chromosome gain that is not reportable (reported at an arm's extent) passes no label on
  expect_identical(c(by("chr4p"), by("20Mb|chr4:0")), c("cnloh", "cnloh"))
  expect_true(is.na(by("chr4p", "resolved")))
  # chr21: tiles of the chromosome's extent nest in the chromosome (class order breaks the tie), never the reverse
  expect_identical(c(by("chr21"), by("50Mb|chr21:0"), by("20Mb|chr21:0")), c("cnloh", "cnloh", "cnloh"))
  expect_identical(by("20Mb|chr21:0", "resolved"), "label loss > cnloh (nested in 50Mb|chr21:0)")
  # chr5 without coordinates: the arm and the tile nest in the chromosome only (as in consolidate_calls())
  expect_identical(c(by("chr5q"), by("20Mb|chr5:0")), c("cnloh", "cnloh"))
  # chr6 loss: the q-arm gain with z 2 passes the 0.95 bound (1.645) but not the 0.99 one: it inherits; at q 0.95 it
  # is decisive
  expect_identical(by("chr6q"), "loss")
  expect_identical(inherit_loh_label(h, NULL, q = 0.95)[level == "cell" & region == "chr6q", state], "gain")
  # the decisive rows kept: chr1p, chr2q, 50Mb|chr3:0
  expect_identical(inherit_loh_rows(h, NULL)$n_kept, 3L)
  # only state, config and resolved change; every changed row's config is that of its label
  keep = setdiff(names(h), c("state", "config", "resolved"))
  expect_identical(r[, keep, with = FALSE], h[, keep, with = FALSE])
  fam = r[level == "cell" & called & !is.na(config) & config != "2:1"]
  expect_identical(fam$config, unname(LOH_FAMILY[fam$state]))
  # events: one per chromosome, except the decisive sub-events (chr1p with its tiles, chr2q, the chr3 50 Mb loss) and
  # the 2:1 gain
  ev = consolidate_calls(r)[level == "cell"]
  expect_identical(ev[chrom == "chr1", sort(paste(state, top_region))], sort(c("cnloh chr1", "loss chr1p", "gain 20Mb|chr1:80000000")))
  expect_identical(ev[chrom == "chr21", .N], 1L)
  expect_identical(ev[chrom == "chr5", paste(state, top_region)], "cnloh chr5")
  # errors and no-ops: q, no config column, no family rows
  expect_error(inherit_loh_label(h, NULL, q = 1), "q must be")
  expect_identical(inherit_loh_label(h[, !"config"]), h[, !"config"])
  expect_identical(nrow(inherit_loh_label(h[0])), 0L)
})

test_that("inherit_loh_label: the result does not depend on the row order", {
  h = nl_calls()
  r = inherit_loh_label(h, NULL)
  ord = function(x) x[order(level, cell, region)]
  for (s in 1:5) {
    set.seed(s)
    hs = h[sample(.N)]
    rs = inherit_loh_label(hs, NULL)
    expect_identical(ord(rs), ord(r))
    expect_identical(inherit_loh_rows(hs, NULL)$n_kept, 3L)
  }
  # scores looked up from a separate table give the same result (the depth bounds of the decisive exception)
  sc = h[level == "cell", .(cell, region, z, sd_null)][sample(.N)]
  expect_identical(ord(inherit_loh_label(h[, !c("z", "sd_null")], sc)), ord(r[, !c("z", "sd_null")]))
  # with a Student-t null the decisive bound is that of depth_null_bounds() at q
  sc2 = copy(sc)[, `:=`(class = h$class[match(region, h$region)], stratum = "s1")]
  tpar = data.table(class = c("chrom", "arm", "50Mb", "20Mb"), stratum = "s1", t_m = 0, t_s = 2, t_df = 5)
  rt = inherit_loh_label(h[, !c("z", "sd_null")], sc2, q = 0.99, tpar = tpar)
  expect_identical(rt[level == "cell" & region == "chr1p", state], "cnloh")   # z -3 is not beyond -2 x qt(0.99, 5) = -6.7
})

test_that("fake features: CN-LOH and loss carriers with noisy nested rows get one event of their state", {
  skip_on_cran()
  # every row of chr2 (CN-LOH, null depth) in 150 cells and of chr1 (loss) in 150 others: under the default labels some
  # nested rows of a carrier are labelled apart by their own z; the inheritance gives one event per carrier, except
  # decisive arm / 50 Mb rows (about 1 % per row under the null depth of CN-LOH). Over seeds 31-33: CN-LOH carriers
  # with one event 377 of 450 without the inheritance, 431 with it (default labels 436); loss carriers 436 / 448
  rg = fake_regions(tiles = c("20Mb" = 2e7, "50Mb" = 5e7))
  pl = rbind(CJ(cell = 1:150, region = rg[chrom == "chr2", region])[, state := "cnloh"],
             CJ(cell = 151:300, region = rg[chrom == "chr1", region])[, state := "loss"])
  ff = fake_features(1500, rg, events = pl, seed = 31, hap_frac = 0.1)
  r0 = suppressWarnings(caller_normal(ff, regions = rg, n_draws = 500, pool_classes = character(), loh_label = "score",
                                      gain_rule = "score"))
  rz = suppressWarnings(caller_normal(ff, regions = rg, n_draws = 500, pool_classes = character(), loh_label = "z",
                                      loh_label_q = 0.95, gain_rule = "score"))
  nz = label_config(resolve_loh_label(r0$calls, r0$scores, tpar = r0$null_fit$tpar, params = r0$params), r0$scores,
                    caller_states("normal"), "none", r0$params)
  per = function(calls, cells, ch) consolidate_calls(calls, rg)[level == "cell" & cell %in% cells & chrom == ch]
  c2 = sprintf("cell_%04d", 1:150); c1 = sprintf("cell_%04d", 151:300)
  for (k in list(list(c2, "chr2", "cnloh", 140L), list(c1, "chr1", "loss", 145L))) {
    e = per(rz$calls, k[[1]], k[[2]])
    n = e[, .(n = .N, st = state[1]), by = cell]
    expect_identical(nrow(n), 150L)
    expect_gte(nrow(n[n == 1 & st == k[[3]]]), k[[4]])
    # fewer split carriers than with the labels of each row on its own
    expect_lt(sum(n$n > 1), sum(per(nz, k[[1]], k[[2]])[, .N, by = cell]$N > 1))
    # what is left split: decisive arm / 50 Mb sub-events within the cell's largest event (e.g. a loss carrier whose
    # chromosome z labels it CN-LOH while both arms are decisive losses)
    sp = e[cell %in% n[n > 1, cell]][, top_ := (end - start) == max(end - start), by = cell]
    expect_true(all(sp[top_ == FALSE, top_class] %in% LABEL_DECISIVE_CLASSES))
  }
  nt = grep("^nested LOH labels", rz$notes, value = TRUE)
  expect_match(nt, sprintf("%d called rows nested", nrow(rz$calls[grepl("\\(nested in ", resolved)])), fixed = TRUE)
  expect_gt(nrow(rz$calls[grepl("\\(nested in ", resolved)]), 20L)
  # the inheritance is the last step: the "z" calls are the per-row labels with it applied
  expect_identical(rz$calls, inherit_loh_label(nz, r0$scores, tpar = r0$null_fit$tpar, params = r0$params, regions = rg))
})

# ---- hand-made nests: the extent of chromosome window gains -------------------------------------------------------

# Cells c1-c6, one 100 Mb chromosome each (chr1: arms 0-40 / 40-100 Mb; tiles 50Mb 0-50 / 50-100, 20Mb 0-20 ... 80-100),
# N(0, 1) depth null at sd_null 0.2 (bound at q 0.99: 2.326); a row passes the window rule when z > 2.326 and Wg > 15.
nl_regions = function() {
  data.table(region = c("chr1", "chr1p", "chr1q", "50Mb|chr1:0", "50Mb|chr1:50000000", sprintf("20Mb|chr1:%.0f", seq(0, 80, 20) * 1e6)),
             class = c("chrom", "arm", "arm", "50Mb", "50Mb", rep("20Mb", 5)), chrom = "chr1",
             start = c(0, 0, 40, 0, 50, seq(0, 80, 20)) * 1e6, end = c(100, 40, 100, 50, 100, seq(20, 100, 20)) * 1e6)
}
nl_window = function() {
  rg = nl_regions()
  # z and Wg per cell (columns: chr1, chr1p, chr1q, 50Mb 0, 50Mb 50, 20Mb 0, 20, 40, 60, 80)
  zz = list(c1 = c(5, 1, 6, 4, 5, 1, 1, 4, 5, 5),          # q passes, p fails depth; the 0-50 tile across the centromere passes
            c2 = c(5, 4, 6, 4, 5, 1, 1, 4, 5, 5),          # both arms pass
            c3 = c(5, 4, 6, 1, 5, 1, 1, 1, 5, 5),          # p passes depth only (Wg below)
            c4 = c(5, NA, 6, 1, 5, 1, 1, 1, 5, 5),         # p arm without a usable row (NA z)
            c5 = c(5, 1, 6, 1, 5, 1, 1, 1, 5, 5),          # as c1, the p arm absent from the scores (acrocentric)
            c6 = c(5, 1, 2, 1, 5, 1, 1, 1, 5, 5),          # no arm passes
            c7 = c(5, 1, 6, 1, 5, 4, 1, 4, 5, 5))          # as c1, with a passing tile within the p arm (0-20 Mb)
  ww = list(c1 = c(30, 2, 30, 20, 30, 2, 2, 20, 20, 20),
            c2 = c(30, 20, 30, 20, 30, 2, 2, 20, 20, 20),
            c3 = c(30, 5, 30, 5, 30, 2, 2, 5, 20, 20),
            c4 = c(30, 2, 30, 5, 30, 2, 2, 5, 20, 20),
            c5 = c(30, 2, 30, 5, 30, 2, 2, 5, 20, 20),
            c6 = c(30, 2, 30, 5, 30, 2, 2, 5, 20, 20),
            c7 = c(30, 2, 30, 5, 30, 20, 2, 20, 20, 20))
  sc = rbindlist(lapply(names(zz), function(cl) data.table(cell = cl, rg[, .(region, class, chrom)], z = zz[[cl]],
                                                           wag_f667 = ww[[cl]], wag_f750 = 0, wag_f800 = 0)))
  sc = sc[!(cell == "c5" & region == "chr1p")]
  sc[, `:=`(stratum = "s", sd_null = 0.2, wal_f980 = -50, s_comb = 3, thr_s_comb = 4, eligible = TRUE, allelic_ok = TRUE,
            n_hap = 100, fold = 1L, f = 0.6)]
  # calls: the chromosome rows as called score gains, the rest absent (best state neutral; passing rows are added)
  x = sc[class == "chrom", .(cell, region, class, chrom, state = "gain", score = 9, thr = 4, called = TRUE, level = "cell",
                             source = "cell", reportable = TRUE, resolved = NA_character_, stratum, fold, z, f, n_hap)]
  x = add_coords(x, rg)
  setcolorder(x, c("cell", "region", "class", "chrom", "start", "end"))
  list(calls = x, scores = sc, regions = rg)
}

nl_extent = function(h, q = 0.99, calls = NULL) {
  r = resolve_window_gain(h$calls, h$scores, q = q, w = 15, regions = h$regions)
  window_gain_extent(if (is.null(calls)) r else calls(r), h$scores, q = q, w = 15, regions = h$regions)
}

test_that("window_gain_extent: a chromosome gain with one passing arm is reported at the arm's extent", {
  h = nl_window()
  w0 = resolve_window_gain(h$calls, h$scores, q = 0.99, w = 15, regions = h$regions)
  r = nl_extent(h)
  rep_ = function(cl) r[cell == cl & reportable == TRUE, sort(region)]
  by = function(cl, reg, col) r[cell == cl & region == reg][[col]]
  # c1: q passes, p fails the depth condition: the chromosome and the tile across the centromere are switched off, the
  # arm and the tiles within it stay
  expect_false(by("c1", "chr1", "reportable")); expect_true(by("c1", "chr1", "called"))
  expect_identical(by("c1", "chr1", "resolved"), "window gain; extent chr1q")
  expect_identical(by("c1", "50Mb|chr1:0", "resolved"), "window gain; extent chr1q")
  expect_false(by("c1", "50Mb|chr1:0", "reportable"))
  expect_identical(rep_("c1"), sort(c("chr1q", "50Mb|chr1:50000000", "20Mb|chr1:40000000", "20Mb|chr1:60000000", "20Mb|chr1:80000000")))
  ev = consolidate_calls(r[cell == "c1"])
  expect_identical(ev[, paste(state, top_region)], "gain chr1q")
  # c7: a passing tile wholly inside the other arm shows that the gain extends into it: the chromosome stays
  # reportable, one event (without the arm's coordinates in the calls they come from `regions`)
  expect_true(by("c7", "chr1", "reportable"))
  expect_identical(consolidate_calls(r[cell == "c7"])$top_region, "chr1")
  expect_false("chr1p" %in% w0[cell == "c7", region])
  expect_false(window_gain_extent(w0, h$scores, q = 0.99, w = 15)[cell == "c7" & region == "chr1", reportable])
  # c2 (both arms pass), c3 (p passes depth, fails Wg), c4 (p with NA z), c5 (no p row), c6 (no arm passes): the
  # chromosome stays reportable, one event
  for (cl in c("c2", "c3", "c4", "c5", "c6")) {
    expect_true(by(cl, "chr1", "reportable"))
    expect_identical(by(cl, "chr1", "resolved"), "window gain")
    expect_identical(consolidate_calls(r[cell == cl])[, paste(state, top_region)], "gain chr1")
  }
  # only reportable and resolved of those rows change
  ch = which(r$reportable != w0$reportable)
  expect_identical(r[-ch], w0[-ch])
  expect_identical(sort(r[ch, paste(cell, region)]), c("c1 50Mb|chr1:0", "c1 chr1"))
  # the scores' window_gain column (as caller_normal() sets it) gives the same as evaluating the rule
  wr = window_gain_rows(h$scores, 0.99, 15, NULL, caller_defaults())
  sw = copy(h$scores)[, window_gain := fifelse(wr$scope, wr$pass, NA)]
  expect_identical(window_gain_extent(w0, sw, q = 0.99, w = 15, regions = h$regions), r)
  # row order: shuffled calls and scores give the same rows
  ord = function(x) x[order(cell, region)]
  for (s in 1:3) {
    set.seed(s)
    rs = window_gain_extent(w0[sample(.N)], h$scores[sample(.N)], q = 0.99, w = 15, regions = h$regions)
    expect_identical(ord(rs), ord(r))
  }
  # a stricter depth quantile moves the bound above the p arm's z of c3 (4 < qnorm(0.99999) = 4.26): c3's chromosome
  # gain is then reported at arm level (and its chromosome still passes with z 5)
  r2 = nl_extent(h, q = 0.99999)
  expect_identical(r2[cell == "c3" & region == "chr1", resolved], "window gain; extent chr1q")
  # the other arm labelled gain by its z (resolve_loh_label(): a called LOH row with label_z_up) carries a depth gain:
  # c1's chromosome stays reportable
  r3 = nl_extent(h, calls = function(x) rbind(x, data.table(cell = "c1", region = "chr1p", class = "arm", chrom = "chr1", start = 0,
                                                            end = 40e6, state = "gain", called = TRUE, level = "cell",
                                                            reportable = TRUE, label_z_up = 1.6), fill = TRUE))
  expect_true(r3[cell == "c1" & region == "chr1", reportable])
  # a called arm gain of the score rule (no label_z_up) does not count
  r4 = nl_extent(h, calls = function(x) rbind(x, data.table(cell = "c1", region = "chr1p", class = "arm", chrom = "chr1", start = 0,
                                                            end = 40e6, state = "gain", called = TRUE, level = "cell",
                                                            reportable = FALSE), fill = TRUE))
  expect_false(r4[cell == "c1" & region == "chr1", reportable])
  expect_identical(nrow(window_gain_extent(w0[0], h$scores)), 0L)
  # the run note counts the chromosome gains reported at arm level and the tiles with them
  nt = window_gain_note(h$calls, r, 0.99, 15, c(2 / 3, 0.75, 0.8))
  expect_match(nt, "0 reportable score-based gains switched off; 1 chromosome window gains reported at arm level", fixed = TRUE)
  expect_match(nt, "with them 1 tiles across the arm boundary", fixed = TRUE)
})

test_that("order of the steps: the extent rule comes first and inheritance never undoes it", {
  h = nl_window()
  r = nl_extent(h)[cell == "c1"]
  # the chromosome gain is 3:0 (complete LOH, e.g. a 3:0 q arm), and the p arm was called CN-LOH, with a tile in it
  r[class == "chrom", config := "3:0"]
  r = rbind(r, data.table(cell = "c1", region = c("chr1p", "20Mb|chr1:0"), class = c("arm", "20Mb"), chrom = "chr1", start = c(0, 0),
                          end = c(40e6, 20e6), state = c("cnloh", "gain"), score = 9, thr = 4, called = TRUE, level = "cell",
                          source = "cell", reportable = c(TRUE, FALSE), resolved = NA_character_, config = c("2:0", "3:0"),
                          z = c(1, 3), sd_null = 0.2), fill = TRUE)
  r[region %in% c("chr1q", "20Mb|chr1:60000000"), config := "3:0"]
  ri = inherit_loh_label(r, NULL)
  # the reduced chromosome (not reportable) passes no label on: the p arm stays CN-LOH and its tile takes CN-LOH from it
  expect_identical(ri[region %in% c("chr1p", "20Mb|chr1:0"), state], c("cnloh", "cnloh"))
  expect_identical(ri[region == "20Mb|chr1:0", resolved], "label gain > cnloh (nested in chr1p)")
  # inheritance changes no reportable flag: the extent stays the arm's, the gain one event at the q arm
  expect_identical(ri$reportable, r$reportable)
  ev = consolidate_calls(ri)
  expect_identical(ev[state == "gain", top_region], "chr1q")
  expect_identical(ev[state == "cnloh", top_region], "chr1p")
})

# ---- simulation: one event per planted event --------------------------------------------------------------------------

nl_both = function() { if (is.null(wg_cache$nl_rb)) wg_cache$nl_rb = wg_run(wg_features(), gain_rule = "window", loh_label = "z"); wg_cache$nl_rb }
nl_loh = function() { if (is.null(wg_cache$nl_rz)) wg_cache$nl_rz = wg_run(wg_features(), loh_label = "z"); wg_cache$nl_rz }

test_that("simulation, both options on: one event per planted event, with its state and extent", {
  skip_on_cran()
  sim = wg_sim(); rb = nl_both()
  ev = rb$events[level == "cell"]
  per = function(lab) {
    e = wg_events[label == lab]
    ev[cell %in% wg_carriers(sim, lab) & chrom == e$chrom][, .(n = .N, state = state[1], top = top_region[1], cls = top_class[1]), by = cell]
  }
  # carriers with one event of the planted state and extent, seeds 1-5 (measured, 8 carriers per event and seed): arm
  # 3:1 at chr2q 40 of 40 (default labels and window rule without the extent step: 0, the event was the chromosome);
  # 3:0 at chr3 40 of 40; CN-LOH at chr8 40 of 40; loss 40 of 40 one loss event, 38 with top region chr22 (2 at the q
  # arm, as with the default options)
  # arm 3:1 (chr2q): one gain event with the arm's extent, not the chromosome
  a = per("arm31")
  expect_gte(nrow(a[n == 1 & state == "gain" & top == "chr2q"]), 7L)
  expect_identical(nrow(a[top == "chr2"]), 0L)
  # whole-chromosome 3:0 (chr3): one gain event covering the chromosome, no CN-LOH row left over as an event
  g = per("chr30")
  expect_gte(nrow(g[n == 1 & state == "gain" & top == "chr3"]), 7L)
  expect_identical(nrow(ev[cell %in% wg_carriers(sim, "chr30") & chrom == "chr3" & state != "gain"]), 0L)
  # CN-LOH (chr8) and loss (chr22): one event of their state
  for (lab in c("cnloh", "loss")) {
    x = per(lab)
    expect_gte(nrow(x[n == 1 & state == c(cnloh = "cnloh", loss = "loss")[[lab]]]), 7L)
  }
  cl = rb$calls[level == "cell" & called]
  # state and config agree on every called per-cell row with a nominal configuration of the LOH family
  fam = cl[config %in% LOH_FAMILY]
  expect_identical(fam$config, unname(LOH_FAMILY[fam$state]))
  expect_identical(rb$events, consolidate_calls(rb$calls, rb$regions))
  # run notes: inherited labels and the chromosome gains reported at arm level
  nt = grep("^nested LOH labels", rb$notes, value = TRUE)
  expect_length(nt, 1L)
  expect_match(nt, sprintf("%d called rows nested", nrow(cl[grepl("\\(nested in ", resolved)])), fixed = TRUE)
  ng = grep("^per-cell gains by the window rule", rb$notes, value = TRUE)
  expect_match(ng, sprintf("%d chromosome window gains reported at arm level", nrow(cl[class == "chrom" & grepl("; extent ", resolved)])),
               fixed = TRUE)
  expect_gte(nrow(cl[class == "chrom" & grepl("; extent chr2q", resolved) & cell %in% wg_carriers(sim, "arm31")]), 7L)
})

test_that("the steps run only with their option: defaults unchanged, one option on runs its part only", {
  skip_on_cran()
  fe = wg_features(); r0 = wg_default(); rw = wg_window(); rz = nl_loh(); rb = nl_both()
  st = caller_states("normal")
  tp = r0$null_fit$tpar
  # default: no new column, no text of either step; the steps are no-ops on the default calls
  expect_false(any(c("config", "wg") %in% names(r0$calls)))
  expect_false(any(grepl("nested in|extent", r0$calls$resolved)))
  expect_identical(inherit_loh_label(r0$calls, r0$scores), r0$calls)
  expect_false(any(grepl("nested LOH labels", r0$notes)))
  # window rule only: the extent rule ran, the inheritance did not
  w1 = resolve_window_gain(r0$calls, rw$scores, tpar = tp, params = r0$params, regions = r0$regions)
  expect_identical(rw$calls, label_config(window_gain_extent(w1, rw$scores, tpar = tp, params = r0$params, regions = r0$regions), rw$scores, st, "max",
                                          r0$params))
  expect_true(any(grepl("; extent ", rw$calls$resolved)))
  expect_false(any(grepl("nested in", rw$calls$resolved)))
  expect_false(any(grepl("nested LOH labels", rw$notes)))
  # LOH labels only: the inheritance ran on the default calls, the window rule (and its extent rule) did not
  ref = inherit_loh_label(label_config(resolve_loh_label(r0$calls, r0$scores, tpar = tp, params = r0$params), r0$scores, st, "max", r0$params),
                          r0$scores, tpar = tp, params = r0$params, regions = r0$regions)
  expect_identical(rz$calls, ref)
  expect_false(any(grepl("extent", rz$calls$resolved)))
  expect_identical(rz$scores, r0$scores)
  # both: the window run's calls with the LOH labels, configurations and inheritance applied
  l1 = resolve_loh_label(w1, rw$scores, tpar = tp, params = r0$params)
  ref = inherit_loh_label(label_config(window_gain_extent(l1, rw$scores, tpar = tp, params = r0$params, regions = r0$regions), rw$scores, st, "max",
                                       r0$params), rw$scores, tpar = tp, params = r0$params, regions = r0$regions)
  expect_identical(rb$calls, ref)
  # the inheritance changes no reportable flag: the flags are those of the steps before it
  expect_identical(rb$calls$reportable, label_config(window_gain_extent(l1, rw$scores, tpar = tp, params = r0$params, regions = r0$regions), rw$scores, st,
                                                     "max", r0$params)$reportable)
})

test_that("downstream with both options: event_fdr, null false calls, call_scn counts and cell tracks agree", {
  skip_on_cran()
  sim = wg_sim(); fe = wg_features(); rb = nl_both(); rw = wg_window()
  fb = event_fdr(rb)
  x = fb$calls[level == "cell"]
  # a window gain keeps the rule's model p-value whatever label it took; one reported at an arm's extent has p = 1
  w_ = x[called & rb$scores$window_gain[match(paste(cell, region), paste(rb$scores$cell, rb$scores$region))] %in% TRUE & !is.na(p)]
  expect_equal(w_[reportable == TRUE, p], 0.01 * pmin(1, 3 * exp(-w_[reportable == TRUE, wg])))
  expect_true(all(w_[reportable == FALSE, p] == 1))
  expect_gt(nrow(w_[reportable == FALSE]), 0L)
  # the same tested rows as the window-only run, and the same p-values where the reportable flag is the same (labels
  # do not change them)
  fw = event_fdr(rw)
  expect_identical(fb$info$m, fw$info$m)
  same = rb$calls$reportable == rw$calls$reportable & rb$calls$level == "cell"
  expect_identical(fb$calls$p[same], fw$calls$p[same])
  # expected false: the reportable calls per state follow the final labels
  ef = fb$expected_false
  for (s in c("loss", "cnloh", "gain")) for (cl in c("chrom", "arm")) {
    n_ = rb$calls[level == "cell" & called & reportable & state == s & class == cl & chrom != "chrX", .N]
    if (nrow(ef[class == cl & state == s & chrom_group == "A"])) expect_identical(ef[class == cl & state == s & chrom_group == "A", n_called], n_)
  }
  # null false calls: a passing null row counts under the label of its call row
  fc = null_false_calls(rb$scores, rb$calls)
  expect_identical(fc$rates, null_false_calls(rw$scores, rw$calls)$rates)
  # cell tracks: the arm gain of a 3:1 carrier is drawn over the arm, not the chromosome
  e = rb$events[level == "cell" & cell %in% wg_carriers(sim, "arm31") & chrom == "chr2" & state == "gain"][1]
  tr = cell_tracks(list(win = fe$win, votes = fe$votes, atoms = fe$atoms), rb, cells = e$cell)
  fit = tr$fit[chrom == "chr2" & label != "neutral"]
  expect_true(nrow(fit) > 0 && all(fit$start >= 24e6 - 1))
})
