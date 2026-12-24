# test-depth-noise.R: the per-cell depth noise of normal mode (cell_depth_noise(); cells table columns depth_noise and
# noisy_depth of call_scn()): the measure, the flag relative to the depth stratum, the guards of small runs and strata,
# and on a simulation written in the extraction layout that a clean cell and a cell with one clean arm loss are not
# flagged while a cell with inflated arm-level depth noise is.

# a features long table with one arm row per cell x arm and the given per-cell arm sd_null (and a 10 Mb tile row whose
# sd_null must not be read)
dn_long = function(sd_arm, arms = c("chr1p", "chr1q", "chr2p", "chr2q")) {
  cells = sprintf("c%03d", seq_along(sd_arm))
  rbind(data.table(cell = rep(cells, each = length(arms)), region = rep(arms, length(cells)), class = "arm", sd_class = "arm",
                   sd_null = rep(sd_arm, each = length(arms))),
        data.table(cell = cells, region = "10Mb|chr1:0", class = "10Mb", sd_class = "10Mb", sd_null = 9))
}

test_that("cell_depth_noise: the arm sd_null per cell; flagged above the stratum median + k MADs of its log", {
  set.seed(3)
  v = exp(rnorm(100, log(0.12), 0.15))
  v[7] = 0.6                                            # five times the typical noise
  d = dn_long(v)
  r = cell_depth_noise(d)
  expect_identical(names(r), c("cell", "depth_noise", "noisy_depth"))
  expect_identical(r$cell, sprintf("c%03d", 1:100))
  expect_equal(r$depth_noise, v)
  lv = log(v)
  expect_identical(r$noisy_depth, lv > median(lv) + 3 * mad(lv))
  expect_identical(which(r$noisy_depth), 7L)
  # the multiplier (params$depth_noise_k)
  r2 = cell_depth_noise(d, params = list(depth_noise_k = 1))
  expect_identical(r2$noisy_depth, lv > median(lv) + mad(lv))
  expect_gt(sum(r2$noisy_depth), 1)
  # without sd_class the class names the arm rows; the cells given are the table, in their order (a cell without arm
  # rows has no measure), and its reference: three cells are too few to assess
  r3 = cell_depth_noise(d[, !"sd_class"], cells = c("c010", "nope", "c007"))
  expect_identical(r3$cell, c("c010", "nope", "c007"))
  expect_equal(r3$depth_noise, c(v[10], NA, v[7]))
  expect_identical(r3$noisy_depth, c(NA, NA, NA))
  r4 = cell_depth_noise(d[, !"sd_class"], cells = c(sprintf("c%03d", 100:1), "nope"))
  expect_identical(r4$noisy_depth, c(rev(r$noisy_depth), NA))
  expect_error(cell_depth_noise(d[, !"sd_null"]), "sd_null")
  expect_error(cell_depth_noise(d, params = list(depth_noise_k = -1)), "depth_noise_k")
  expect_error(cell_depth_noise(d, params = list(depth_noise_min_cells = 2.5)), "depth_noise_min_cells")
})

test_that("cell_depth_noise: per depth stratum; a small stratum against the run; a small run is not assessed (NA)", {
  set.seed(4)
  # two strata with different noise levels: the shallow cells are noisier as a group, and only the outliers of
  # each stratum are flagged
  v = c(exp(rnorm(60, log(0.10), 0.1)), exp(rnorm(60, log(0.30), 0.1)))
  v[5] = 0.5; v[65] = 1.5
  st = rep(c(">=50k", "<20k"), each = 60)
  r = cell_depth_noise(dn_long(v), strata = st)
  expect_identical(which(r$noisy_depth), c(5L, 65L))
  # one stratum for all: the shallow group's ordinary cells are not flagged as a whole, but cell 5 is no outlier there
  r1 = cell_depth_noise(dn_long(v))
  expect_false(r1$noisy_depth[5])
  # a stratum below depth_noise_min_cells is compared with the whole run
  st2 = st; st2[1:10] = "20-50k"
  r2 = cell_depth_noise(dn_long(v), strata = st2, params = list(depth_noise_min_cells = 30))
  lv = log(v)
  expect_identical(r2$noisy_depth[1:10], lv[1:10] > median(lv) + 3 * mad(lv))
  expect_identical(r2$noisy_depth[11:60], lv[11:60] > median(lv[11:60]) + 3 * mad(lv[11:60]))
  # fewer cells with a measure than depth_noise_min_cells: not assessed
  r3 = cell_depth_noise(dn_long(v[1:20]))
  expect_true(all(is.na(r3$noisy_depth)))
  expect_false(anyNA(r3$depth_noise))
  expect_identical(cell_depth_noise(dn_long(v[1:20]), params = list(depth_noise_min_cells = 20))$noisy_depth[5], TRUE)
  expect_error(cell_depth_noise(dn_long(v), strata = st[1:3]), "one value per cell")
})

test_that("cell_depth_noise on simulated cells: clean cells and a clean one-arm loss are not flagged, inflated arm noise is", {
  # ten 30 Mb autosomes (20 arms), one cell type, no multiplets; nucleus 7 carries a loss of chr3p (1:0)
  g = sim_genome(setNames(rep(30e6, 10), paste0("chr", 1:10)))
  ev = data.table(chrom = "chr3", start = 0, end = 12e6, cnA = 1L, cnB = 0L, type = "nucleus:7")
  s = simulate_scn(n_cells = 120, genome = g, sex = "female", cell_types = c(normal = 1), depth = c(meanlog = log(20000), sdlog = 0.3),
                   events = ev, multiplet_rate = 0, phase_block_mean = 1e9, switch_rate = 2e-6, seed = 2)
  cells = s$scn$cells$cell
  loss_cell = unique(cells[s$truth$nuclei$cell[7]])
  expect_length(loss_cell, 1L)
  # one other cell with arm-level depth noise: each arm's counts scaled by 2^N(0, 0.6)
  noisy = setdiff(cells, loss_cell)[20]
  j = match(noisy, cells)
  b = s$scn$bins
  arm_id = paste(b$chrom, b$start < 0.4 * 30e6)
  set.seed(9)
  f = 2^rnorm(length(unique(arm_id)), 0, 0.6)
  cnt = s$scn$counts
  cnt[, j] = round(cnt[, j] * f[match(arm_id, unique(arm_id))])
  s$scn$counts = cnt
  d = file.path(tempdir(), "depth_noise_sim")
  unlink(d, recursive = TRUE)
  invisible(capture.output(suppressMessages(write_sim_dataset(s, d))))
  fe = cell_features(d, cells = cells, sex = "female", centromeres = cs_centromeres(b), classes = c("arm", "chrom"))
  r = cell_depth_noise(fe$long, fe$cells$cell, fe$cells$stratum)
  expect_identical(r$cell, fe$cells$cell)
  expect_false(anyNA(r$noisy_depth))
  expect_true(r[cell == noisy, noisy_depth])
  expect_false(r[cell == loss_cell, noisy_depth])
  expect_false(any(r[!cell %in% c(noisy, loss_cell), noisy_depth]))
  # the arm loss is real depth signal on one of 20 arms: the cell's noise stays near the typical cell's
  expect_lt(r[cell == loss_cell, depth_noise], 1.5 * median(r$depth_noise))
  expect_gt(r[cell == noisy, depth_noise], 3 * median(r$depth_noise))
  # the loss is there: its chr3p log2 ratio is about -1
  expect_lt(fe$long[cell == loss_cell & region == "chr3p", log2ratio], -0.7)
})

test_that("call_scn: normal mode appends depth_noise and noisy_depth to the cells table", {
  r = norm_result()
  ct = r$cells
  n = ncol(ct)
  expect_identical(names(ct)[(n - 1):n], c("depth_noise", "noisy_depth"))
  expect_true(is.numeric(ct$depth_noise) && is.logical(ct$noisy_depth))
  expect_false(anyNA(ct$noisy_depth))
  ref = cell_depth_noise(r$features, ct$cell, ct$stratum, r$params)
  expect_identical(ct$depth_noise, ref$depth_noise)
  expect_identical(ct$noisy_depth, ref$noisy_depth)
  expect_true(any(grepl("^depth noise: [0-9]+ of [0-9]+ cells flagged noisy_depth", r$notes)))
  # written and read back
  out = file.path(tempdir(), "callscn_depth_noise")
  write_lasco(r, out)
  rb = fread(file.path(out, "cells.tsv"))
  expect_equal(rb$depth_noise, ct$depth_noise, tolerance = 1e-9)
  expect_identical(rb$noisy_depth, ct$noisy_depth)
})
