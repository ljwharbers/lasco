# helper-window-gain.R
# What: fixtures of the opt-in per-cell window gain rule (caller_normal(gain_rule = "window"), test-window-gain.R): a
#       simulation on chromosome-scale phasing WITH switch errors carrying private gains, CN-LOH and losses on separate
#       nuclei, its features (cell_features(), with and without the gain window columns), and null window columns for
#       fake_features().
# Why: on merged chromosome-scale phase sets the switch errors pull the oriented fraction of a private gain towards
#      0.5; the window rule is meant to recover such gains without turning CN-LOH or loss carriers into gains.
# Inputs: none. Outputs: functions (built lazily, cached in wg_cache).

wg_cache = new.env()

# Genome: chr1 100 Mb (arms 0-40 / 40-100 Mb), chr2 60 Mb (q arm 24-60 Mb), chr3 40, chr8 30, chr21 20, chr22 20,
# chrX 40 Mb. One phase set per chromosome (phase_block_mean 1e9) with switch errors at 2e-4 per SNP (one SNP per 2 kb:
# about one switch per 10 Mb, so a few per chromosome and about one window in ten), anchored (no block flips).
# Events, each on 8 nuclei (every 25th from `first`; no multiplets, so nucleus i = cell i): an arm-scale 3:1 gain (chr2q),
# a sub-arm 2:1 gain of 40 Mb (chr1 60-100 Mb: two 20 Mb tiles, 80 % of a 50 Mb tile, 2/3 of chr1q), a whole-chromosome
# 3:0 (chr3), CN-LOH (chr8, 2:0) and a loss (chr22, 1:0).
wg_events = data.table(label = c("arm31", "sub21", "chr30", "cnloh", "loss"), chrom = c("chr2", "chr1", "chr3", "chr8", "chr22"),
                       start = c(24e6, 60e6, 0, 0, 0), end = NA_real_, cnA = c(3L, 2L, 3L, 2L, 1L), cnB = c(1L, 1L, 0L, 0L, 0L),
                       first = c(3L, 8L, 13L, 18L, 23L))
wg_sim = function(seed = 1) {
  key = paste0("sim", seed)
  if (is.null(wg_cache[[key]])) {
    ev = wg_events[, .(chrom, start, end, cnA, cnB, type = vapply(first, function(f) paste0("nucleus:", paste(seq(f, 200, 25), collapse = ",")),
                                                                  character(1)))]
    wg_cache[[key]] = simulate_scn(n_cells = 200, genome = sim_genome(c(chr1 = 100e6, chr2 = 60e6, chr3 = 40e6, chr8 = 30e6, chr21 = 20e6,
                                                                       chr22 = 20e6, chrX = 40e6)),
                                   sex = "female", cell_types = c(epi = 0.5, fib = 0.5), depth = c(meanlog = log(20000), sdlog = 0.35),
                                   events = ev, multiplet_rate = 0, phase_block_mean = 1e9, switch_rate = 2e-4, block_flip_prob = 0,
                                   seed = seed)
  }
  wg_cache[[key]]
}
wg_carriers = function(sim, label) sim$scn$cells$cell[seq(wg_events$first[wg_events$label == label], 200, 25)]
wg_centromeres = function(bins) {
  cs = bins[, .(len = max(end)), by = chrom]
  cs[, .(chrom, cstart = 1, cen_left = 0.4 * len, cen_right = 0.4 * len, cend = len)]
}
wg_dir = function(seed = 1) {
  key = paste0("dir", seed)
  if (is.null(wg_cache[[key]])) {
    d = file.path(tempdir(), paste0("wingain_", seed))
    unlink(d, recursive = TRUE)
    invisible(capture.output(suppressMessages(write_sim_dataset(wg_sim(seed), d))))
    wg_cache[[key]] = d
  }
  wg_cache[[key]]
}
wg_params = function(gain = TRUE) modifyList(caller_defaults(), list(win_f_gain = if (gain) c(0.667, 0.75, 0.8) else numeric()))
# cell_features() of the simulation (arms, chromosomes, 20 Mb and 50 Mb tiles), with or without the gain columns
wg_features = function(seed = 1, gain = TRUE) {
  key = paste0("fe", seed, gain)
  if (is.null(wg_cache[[key]])) {
    sim = wg_sim(seed)
    wg_cache[[key]] = suppressWarnings(cell_features(wg_dir(seed), cells = sim$scn$cells$cell, centromeres = wg_centromeres(sim$scn$bins),
                                                     sex = "female", method = "celltype", classes = c("arm", "chrom", "20Mb", "50Mb"),
                                                     params = wg_params(gain)))
  }
  wg_cache[[key]]
}
# caller_normal() on the features; the options these tests compare against are those of earlier versions (loh_label
# "score", gain_rule "score"; loh_label_q 0.95 with loh_label "z") unless an argument gives another value
wg_old_args = function(...) {
  a = list(...)
  old = list(loh_label = "score", loh_label_q = 0.95, gain_rule = "score")
  c(a, old[setdiff(names(old), names(a))])
}
wg_run = function(fe, ...) suppressWarnings(do.call(caller_normal, c(list(fe$long, params = fe$params, regions = fe$regions, n_draws = 500,
                                                                          pool_classes = character()), wg_old_args(...))))
# the score-rule run (wg_default(), the default of earlier versions) and the window run on the features with gain
# columns, built once
wg_default = function() { if (is.null(wg_cache$r0)) wg_cache$r0 = wg_run(wg_features()); wg_cache$r0 }
wg_window = function() { if (is.null(wg_cache$rw)) wg_cache$rw = wg_run(wg_features(), gain_rule = "window"); wg_cache$rw }

# Null gain window columns for fake_features(): per row, one unit per 1 Mb of the region (n_bins / 10 at 100 kb bins),
# the row's votes spread over them (Poisson), hap-A votes beta-binomial at 0.5 with overdispersion `rho`, and the mirrored
# LLR summed per row at each gain fraction (the null model of window_allelic_features())
wg_null_columns = function(ff, regions, f = c(2 / 3, 0.75, 0.8), rho = 0.01, seed = 5) {
  set.seed(seed)
  nb = as.data.table(regions)$n_bins[match(ff$region, regions$region)]
  nw = pmax(1L, as.integer(round(nb / 10)))
  u = data.table(row = rep(seq_len(nrow(ff)), nw))
  u[, n := rpois(.N, (ff$n_hap / nw)[row])]
  u = u[n >= 2]
  p = rbeta(nrow(u), 0.5 * (1 - rho) / rho, 0.5 * (1 - rho) / rho)
  u[, a := rbinom(.N, n, p)]
  out = copy(ff)
  for (x in f) {
    s = u[, .(w = sum(mirrored_llr(a, n, x, rho, 0.02))), by = row]
    v = numeric(nrow(ff)); v[s$row] = s$w
    set(out, j = win_gain_col(x), value = v)
  }
  out[]
}
