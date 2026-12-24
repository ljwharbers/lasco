# test-event-merge.R: overlapping calls of one cell, chromosome and state are one event in normal mode
# (consolidate_calls(min_overlap), caller_defaults()$event_min_overlap, caller_normal()).
# Fixtures: hand-made calls tables; fake_features() of helper-caller.R for caller_normal().

# one cell's calls on chr7 (arm q from 60.8 Mb) and chr2 / chr6, as in a normal run with 50 Mb and 20 Mb tiles
em_calls = function() {
  data.table(cell = "c1",
             region = c("chr7q", "50Mb|chr7:50000000", "chr6p", "50Mb|chr6:50000000", "50Mb|chr2:50000000", "20Mb|chr2:40000000"),
             class = c("arm", "50Mb", "arm", "50Mb", "50Mb", "20Mb"),
             chrom = c("chr7", "chr7", "chr6", "chr6", "chr2", "chr2"),
             start = c(60.8e6, 50e6, 0, 50e6, 50e6, 40e6), end = c(159.3e6, 100e6, 58.6e6, 100e6, 100e6, 60e6),
             state = c("cnloh", "cnloh", "cnloh", "cnloh", "gain", "gain"), score = c(30, 50, 51.7, 67, -9.9, 9.7),
             called = TRUE, level = "cell", reportable = TRUE)
}

test_that("an arm and an overlapping, not nested tile of one state are one event with the arm's extent and scores", {
  cl = em_calls()[chrom == "chr7"]
  # nested only (the default of consolidate_calls(), and the rule of earlier versions): two events
  e1 = consolidate_calls(cl)
  expect_equal(nrow(e1), 2L)
  # min_overlap 0.5: the tile lies 78 % in the arm, so it joins the arm's event; extent, score and class are the arm's
  # (the larger region), not the union (the tile reaches into 7p) and not the tile's higher score
  e = consolidate_calls(cl, min_overlap = 0.5)
  expect_equal(nrow(e), 1L)
  expect_identical(e[, .(cell, chrom, start, end, state, top_region, score, top_class, n_regions)],
                   data.table(cell = "c1", chrom = "chr7", start = 60.8e6, end = 159.3e6, state = "cnloh", top_region = "chr7q",
                              score = 30, top_class = "arm", n_regions = 2L))
  # two calls of different states stay two events
  d = copy(cl)[class == "50Mb", state := "loss"]
  expect_equal(nrow(consolidate_calls(d, min_overlap = 0.5)), 2L)
  expect_setequal(consolidate_calls(d, min_overlap = 0.5)$state, c("cnloh", "loss"))
  # a call that is not reportable does not take part (as before)
  expect_equal(nrow(consolidate_calls(copy(cl)[class == "arm", reportable := FALSE], min_overlap = 0.5)), 1L)
})

test_that("min_overlap: a tile mostly outside the arm stays its own event; half of a 20 Mb tile in a 50 Mb tile joins it", {
  cl = em_calls()
  e = consolidate_calls(cl, min_overlap = 0.5)
  # chr6: the 50-100 Mb tile overlaps 6p (0-58.6 Mb) by 8.6 Mb, 17 % of its length: two events
  expect_setequal(e[chrom == "chr6", top_region], c("chr6p", "50Mb|chr6:50000000"))
  # chr2: the 20 Mb tile lies half in the 50 Mb tile (exactly min_overlap): one event, the 50 Mb tile's extent and score
  expect_identical(e[chrom == "chr2", .(start, end, top_region, score, n_regions)],
                   data.table(start = 50e6, end = 100e6, top_region = "50Mb|chr2:50000000", score = -9.9, n_regions = 2L))
  # just above half: two events
  e2 = consolidate_calls(cl, min_overlap = 0.51)
  expect_equal(nrow(e2[chrom == "chr2"]), 2L)
  # 0: any overlap (also the 6p tile); 1: nested only
  expect_equal(nrow(consolidate_calls(cl, min_overlap = 0)), 3L)
  expect_equal(nrow(consolidate_calls(cl, min_overlap = 1)), nrow(consolidate_calls(cl)))
  expect_equal(nrow(consolidate_calls(cl)), 6L)
  expect_error(consolidate_calls(cl, min_overlap = 1.5), "min_overlap")
  expect_error(consolidate_calls(cl, min_overlap = NA_real_), "min_overlap")
})

test_that("chains do not join, touching regions do not overlap, ties go to the higher score", {
  # A (0-50) and C (50-100) only touch: two events; B (40-60) overlaps both by half and joins the first kept of the two
  # (same size: the higher score, C), which keeps its extent; A stays apart
  cl = data.table(cell = "c1", region = c("A", "B", "C"), class = c("50Mb", "20Mb", "50Mb"), chrom = "chr1",
                  start = c(0, 40e6, 50e6), end = c(50e6, 60e6, 100e6), state = "loss", score = c(5, 20, 8),
                  called = TRUE, level = "cell", reportable = TRUE)
  e = consolidate_calls(cl, min_overlap = 0.5)
  expect_identical(e[order(start), .(top_region, start, end, n_regions)],
                   data.table(top_region = c("A", "C"), start = c(0, 50e6), end = c(50e6, 100e6), n_regions = c(1L, 2L)))
  # the result does not depend on the row order
  expect_identical(consolidate_calls(cl[3:1], min_overlap = 0.5), e)
  # the chromosome (no coordinates) takes every call of its chromosome; arms without coordinates overlap nothing
  open = data.table(cell = "c1", region = c("chr1p", "chr1q", "chr1"), class = c("arm", "arm", "chrom"), chrom = "chr1",
                    start = NA_real_, end = NA_real_, state = "loss", score = c(3, 4, 5), called = TRUE, level = "cell",
                    reportable = TRUE)
  expect_equal(nrow(consolidate_calls(open[1:2], min_overlap = 0)), 2L)
  expect_equal(nrow(consolidate_calls(open, min_overlap = 0.5)), 1L)
  # pools are consolidated the same way, per pool
  pl = copy(em_calls())[, `:=`(level = "pool", cell = "pool1")]
  expect_identical(consolidate_calls(pl, min_overlap = 0.5)[, !"level"], consolidate_calls(em_calls(), min_overlap = 0.5)[, !"level"][, cell := "pool1"][])
})

test_that("caller_normal: events merge overlapping calls by params$event_min_overlap (0.5); 1 gives the nested rule", {
  skip_on_cran()
  expect_identical(caller_defaults()$event_min_overlap, 0.5)
  expect_error(check_params(list(event_min_overlap = 2)), "event_min_overlap")
  # CN-LOH on 1q (60-150 Mb) and on the 50-100 Mb tile across the centromere, 80 % of it in 1q; the tile is planted too, as
  # fake_features() changes only the listed rows. 50 Mb: per-cell CN-LOH of 20 Mb tiles is not reportable (call_policy())
  rg = fake_regions(sim_genome(c(chr1 = 150e6, chr2 = 40e6, chr8 = 30e6, chr21 = 20e6, chr22 = 20e6, chrX = 40e6)),
                    tiles = c("50Mb" = 5e7))
  car = sprintf("cell_%04d", 1:6); tile = "50Mb|chr1:50000000"
  ff = fake_features(150, rg, events = CJ(cell = car, region = c("chr1q", tile))[, state := "cnloh"], seed = 4)
  ff[truth == "cnloh", `:=`(z = 0, log2ratio = 0, x = e)]      # exactly neutral depth: no planted row is relabelled a gain
  r = suppressWarnings(caller_normal(ff, regions = rg, n_draws = 500, pool_classes = character()))
  expect_identical(r$events, consolidate_calls(r$calls, rg, min_overlap = 0.5))
  r1 = suppressWarnings(caller_normal(ff, regions = rg, n_draws = 500, pool_classes = character(),
                                      params = list(event_min_overlap = 1)))
  expect_identical(r1$events, consolidate_calls(r1$calls, rg))
  expect_identical(r1$calls, r$calls)
  # the two runs differ: every carrier has both calls, one event with 0.5 (the arm's) and two with 1
  pl = function(x) x[cell %in% car & chrom == "chr1" & state == "cnloh"]
  expect_setequal(pl(r$calls)[called & reportable, paste(cell, region)], c(paste(car, "chr1q"), paste(car, tile)))
  expect_lt(nrow(r$events), nrow(r1$events))
  expect_identical(pl(r$events)[order(cell), .(cell, start, end, top_region, n_regions)],
                   data.table(cell = car, start = 60e6, end = 150e6, top_region = "chr1q", n_regions = 2L))
  expect_identical(pl(r1$events)[order(cell, -(end - start)), .(cell, top_region, n_regions)],
                   data.table(cell = rep(car, each = 2), top_region = rep(c("chr1q", tile), 6), n_regions = 1L))
})
