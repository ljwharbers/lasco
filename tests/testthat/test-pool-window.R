# test-pool-window.R: pooled calls of normal mode on chromosome-scale phase sets (pool_window_rows(), caller_normal()):
# the windowed allele term of the pooled loss / CN-LOH rows, the leave-one-out score and the null pools under the same
# rule, and block-phased runs left unchanged.

pw_cache = new.env()
PW_DRAWS = 200
# drop the cached objects and data sets of one phasing (TRUE: blocks), to keep the test process small
pw_free = function(blocks) {
  rm(list = grep(paste0("^(sim|fe|run)", blocks), ls(pw_cache), value = TRUE), envir = pw_cache)
  unlink(file.path(tempdir(), paste0("poolwin_", blocks)), recursive = TRUE)
  invisible(gc())
}

# Kept small (CI runs every test file in one R process): 100 cells on a 90 Mb genome, one phase set per chromosome
# with switch errors at 1e-3 per SNP (one SNP per 2 kb: about one switch per 2 Mb, so the oriented haplotype fraction
# of a one-homolog region is flattened towards 0.5), anchored. Events on 10 nuclei each (no multiplets, so nucleus
# i = cell i): whole-chromosome CN-LOH of chr3 (cells 1-10) and a loss of chr8 (cells 11-20). `blocks = TRUE`: the
# same cells and events with unoriented 200 kb blocks (block-phased).
pw_sim = function(blocks = FALSE) {
  key = paste0("sim", blocks)
  if (is.null(pw_cache[[key]])) {
    ev = data.table(chrom = c("chr3", "chr8"), start = 0, end = NA_real_, cnA = c(2L, 1L), cnB = 0L,
                    type = c(paste0("nucleus:", paste(1:10, collapse = ",")), paste0("nucleus:", paste(11:20, collapse = ","))))
    pw_cache[[key]] = simulate_scn(n_cells = 100, genome = sim_genome(c(chr1 = 30e6, chr3 = 20e6, chr8 = 20e6, chrX = 20e6)),
                                   sex = "female", cell_types = c(epi = 0.5, fib = 0.5), depth = c(meanlog = log(7000), sdlog = 0.35),
                                   events = ev, multiplet_rate = 0, phase_block_mean = if (blocks) 2e5 else 1e9,
                                   switch_rate = if (blocks) 1e-4 else 1e-3, block_flip_prob = if (blocks) 0.5 else 0, seed = 1)
  }
  pw_cache[[key]]
}
pw_cnloh = function(sim) sim$scn$cells$cell[1:10]
pw_loss = function(sim) sim$scn$cells$cell[11:20]
pw_features = function(blocks = FALSE, win_allelic = "auto") {
  key = paste0("fe", blocks, win_allelic)
  if (is.null(pw_cache[[key]])) {
    sim = pw_sim(blocks)
    d = file.path(tempdir(), paste0("poolwin_", blocks))
    if (!dir.exists(d)) invisible(capture.output(suppressMessages(write_sim_dataset(sim, d))))
    cs = sim$scn$bins[, .(len = max(end)), by = chrom][, .(chrom, cstart = 1, cen_left = 0.4 * len, cen_right = 0.4 * len, cend = len)]
    pw_cache[[key]] = suppressWarnings(cell_features(d, cells = sim$scn$cells$cell, centromeres = cs, sex = "female", method = "celltype",
                                                     classes = c("arm", "chrom", "20Mb"),
                                                     params = modifyList(caller_defaults(), list(win_allelic = win_allelic))))
  }
  pw_cache[[key]]
}
pw_run = function(blocks = FALSE, win_allelic = "auto") {
  key = paste0("run", blocks, win_allelic)
  if (is.null(pw_cache[[key]])) {
    fe = pw_features(blocks, win_allelic)
    pw_cache[[key]] = suppressWarnings(caller_normal(fe$long, regions = fe$regions, n_draws = PW_DRAWS, sex = "female", phasing = fe$phasing))
  }
  pw_cache[[key]]
}
# the type pools' calls of a run recomputed with call_pools() from its stored scores, thresholds and scale
pw_recall = function(r, window) {
  sp = r$scores[class %in% c("chrom", "arm", "50Mb", "20Mb", "10Mb", "5Mb", "event")]
  if (window) sp = pool_window_rows(sp, caller_states("normal"))
  sca = r$null_fit$pool_scale[kind == "type"][, kind := NULL][]
  call_pools(sp, r$pools[kind == "type"], r$thresholds[level == "pool_type"], call_policy("normal", "female", "window"),
             caller_states("normal"), r$regions, score = "s_rob", scale = sca)
}
pw_key = function(x) x[, .(cell, region, state, score, called)][order(cell, region)]

test_that("pool_window_rows: the loss / CN-LOH rows take the windowed term (NA -> 0), the gain rows stay", {
  st = caller_states("normal")
  d = data.table(cell = c("a", "b", "c"), ar_loss_1 = c(-5, -6, -7), ar_cnloh_1 = c(-5, -6, -7), ar_gain_1 = c(1, 2, 3),
                 ar_gain_2 = c(0, 0, 0), wal_f980 = c(12, NA, -3))
  x = pool_window_rows(d, st)
  expect_identical(x$ar_loss_1, c(12, 0, -3)); expect_identical(x$ar_cnloh_1, c(12, 0, -3))
  expect_identical(x$ar_gain_1, d$ar_gain_1); expect_identical(x$ar_gain_2, d$ar_gain_2)
  expect_identical(attr(x, "rows"), c("loss_1", "cnloh_1"))
  expect_identical(d$ar_loss_1, c(-5, -6, -7))                      # the input is not modified
  # no window column: nothing replaced
  y = pool_window_rows(d[, !"wal_f980"], st)
  expect_identical(y$ar_loss_1, d$ar_loss_1); expect_length(attr(y, "rows"), 0L)
})

test_that("chromosome-scale phase sets with switch errors: a pooled loss and a pooled CN-LOH get a one-homolog state", {
  skip_on_cran()
  sim = pw_sim(); r = pw_run(); st = caller_states("normal")
  expect_true("wal_f980" %in% names(r$scores))
  pl = rbind(data.table(pool = "cnloh", cell = pw_cnloh(sim)), data.table(pool = "loss", cell = pw_loss(sim)))
  sc = r$scores[class == "chrom"]
  p0 = pool_scores(sc, pl, st, loo = TRUE)                          # oriented term (v0.2.0)
  p1 = pool_scores(pool_window_rows(sc, st), pl, st, loo = TRUE)
  # the switch errors flatten the oriented fraction: the oriented one-homolog rows are far below the windowed ones
  expect_lt(p0[pool == "loss" & region == "chr8", cl_loss], p1[pool == "loss" & region == "chr8", cl_loss] - 50)
  expect_lt(p0[pool == "cnloh" & region == "chr3", cl_cnloh], p1[pool == "cnloh" & region == "chr3", cl_cnloh] - 50)
  expect_identical(p1[pool == "loss" & region == "chr8", state_comb], "loss")
  expect_identical(p1[pool == "cnloh" & region == "chr3", state_comb], "cnloh")
  expect_gt(p1[pool == "loss" & region == "chr8", s_comb], 0); expect_gt(p1[pool == "cnloh" & region == "chr3", s_comb], 0)
  # gain rows are not touched
  expect_identical(p1$cl_gain, p0$cl_gain)
  # leave-one-out under the new rule: the pooled row minus its largest single-cell contribution (depth + windowed term)
  m = sc[cell %in% pw_loss(sim) & region == "chr8"]
  rc = m$dl_loss + fifelse(is.na(m$wal_f980), 0, m$wal_f980)
  expect_equal(p1[pool == "loss" & region == "chr8", lo_loss], sum(rc) - max(rc))
  expect_equal(p1[pool == "loss" & region == "chr8", cl_loss], sum(rc))
  m3 = sc[cell %in% pw_cnloh(sim) & region == "chr3"]
  w3 = fifelse(is.na(m3$wal_f980), 0, m3$wal_f980)
  expect_equal(p1[pool == "cnloh" & region == "chr3", lo_cnloh], sum(w3) - max(w3))
})

test_that("caller_normal on chromosome-scale phase sets: windowed pooled LOH rows for test and null pools", {
  skip_on_cran()
  r = pw_run(); st = caller_states("normal")
  expect_identical(sum(startsWith(r$notes, "pooled calls on chromosome-scale phase sets: the allele term of the loss / CN-LOH rows (loss_1, cnloh_1)")), 1L)
  # the type pools' calls are those of call_pools() on the windowed rows
  pc = r$calls[level == "pool" & !startsWith(cell, "knn|")]
  expect_identical(pw_key(pc), pw_key(pw_recall(r, window = TRUE)))
  # the null pools follow the same rule: the pooled thresholds and the region scale recomputed from the windowed null rows
  sp = pool_window_rows(r$scores[class %in% c("chrom", "arm", "50Mb", "20Mb", "10Mb", "5Mb", "event")], st)
  ct = setNames(r$cells$cell_type, r$cells$cell)
  fun = function(cells, seed) make_pools(cells, ct[cells], 20, seed)
  th = pooled_thresholds(sp[is_null == TRUE], fun, n_draws = PW_DRAWS, by = "class", q = r$params$null_q, cv = FALSE, states = st,
                         params = r$params, loo = TRUE, standardize = TRUE)
  ref = r$thresholds[level == "pool_type"]
  expect_equal(th[order(score, class), thr], ref[order(score, class), thr])
  expect_equal(attr(th, "pool_scale")[order(region), med], r$null_fit$pool_scale[kind == "type"][order(region), med])
  # the carriers' pools under the run's thresholds and scale: called with a one-homolog state
  sim = pw_sim()
  pl = data.table(pool = c(rep("cnloh", 10), rep("loss", 10)), cell = c(pw_cnloh(sim), pw_loss(sim)))
  cp = call_pools(sp, pl, ref, call_policy("normal", "female", "window"), st, r$regions, score = "s_rob",
                  scale = r$null_fit$pool_scale[kind == "type"][, kind := NULL][])
  expect_true(cp[cell == "loss" & region == "chr8", called & state == "loss"])
  expect_true(cp[cell == "cnloh" & region == "chr3", called & state == "cnloh"])
  pw_free(FALSE)
})

test_that("block-phased runs keep the oriented pooled term, also with the windowed term forced on", {
  skip_on_cran()
  for (wa in list("auto", TRUE)) {
    r = pw_run(blocks = TRUE, win_allelic = wa)
    expect_identical(any(grepl("^wal_f", names(r$scores))), isTRUE(wa))
    expect_length(grep("^pooled calls on chromosome-scale", r$notes), 0L)
    pc = r$calls[level == "pool" & !startsWith(cell, "knn|")]
    expect_identical(pw_key(pc), pw_key(pw_recall(r, window = FALSE)))
  }
  pw_free(TRUE)
})
