# test-loh-label.R: the opt-in depth-consistent labels of called per-cell LOH rows in normal mode
# (caller_normal(loh_label = "z"), resolve_loh_label(), label_config() in R/caller.R): the three-way rule on a hand-made
# calls table, a simulation with private 3:0 / 2:0 / 1:0 nuclei, the default left unchanged, the downstream tables
# (events, event_fdr, false events, cells, writers, plot tracks) and the caller.yaml / params.yaml round trip.

# hand-made per-cell calls with their scores (N(0, 1) depth null without tpar). sd_null 0.2: z_up = max(0.57 / 0.4,
# qnorm(0.95)) = 1.645, z_dn = min(-0.98 / 0.4, -1.645) = -2.45; sd_null 1: z_up = 1.645, z_dn = -1.645
ll_calls = function() {
  x = data.table(cell = "c1",
                 region = c("chr1", "chr2", "chr3", "chr4", "chr5", "chrX", "chr6", "chr1p", "chr7p", "chr8", "chr9", "chr10", "chr11", "chr12"),
                 class = c("chrom", "chrom", "chrom", "chrom", "chrom", "chrom", "chrom", "arm", "arm", "chrom", "chrom", "chrom", "chrom", "chrom"),
                 state = c("cnloh", "loss", "cnloh", "loss", "cnloh", "loss", "loss", "cnloh", "loss", "cnloh", "gain", "loss", "loss", "cnloh"),
                 score = c(30, 20, 25, 40, 18, 22, 15, 12, 14, 9, 16, 21, 17, 19), thr = 5,
                 called = c(rep(TRUE, 9), FALSE, TRUE, TRUE, TRUE, TRUE),
                 level = "cell", source = "cell", reportable = TRUE,
                 resolved = c(rep(NA, 8), "replaces chr7 gain", rep(NA, 5)))
  x[, chrom := fifelse(class == "arm", sub("[pq]$", "", region), region)]
  x[, `:=`(start = NA_real_, end = NA_real_)]
  sc = data.table(cell = "c1", region = x$region, class = x$class,
                  z = c(3, -1, -3, -3, NA, 3, -1, 3, 2, 3, 4, -2, -2, 1.7),
                  sd_null = c(0.2, 0.2, 0.2, 0.2, 0.2, 0.2, 0.2, 0.2, 0.2, 0.2, 0.2, 0.2, 1, NA),
                  n_hap = c(50, 50, 50, 50, 50, 0, 0, 30, 30, 50, 50, 50, 50, 50),
                  allelic_ok = c(TRUE, TRUE, TRUE, TRUE, TRUE, FALSE, TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, TRUE))
  list(calls = x[], scores = sc[])
}

test_that("resolve_loh_label: the three-way depth rule on hand-made calls", {
  h = ll_calls()
  r = resolve_loh_label(h$calls, h$scores, q = 0.95)
  st = setNames(r$state, r$region); rs = setNames(r$resolved, r$region)
  expect_identical(unname(st[c("chr1", "chr2", "chr3", "chr4")]), c("gain", "cnloh", "loss", "loss"))
  expect_identical(unname(rs[c("chr1", "chr2", "chr3")]), c("label cnloh > gain", "label loss > cnloh", "label cnloh > loss"))
  expect_true(is.na(rs[["chr4"]]))                                          # a loss below z_dn stays a loss
  # bounds: N(0, 1) null without tpar, midpoints at sd_null 0.2; at sd_null 1 the null quantile bounds both sides
  expect_equal(r[region == "chr1", label_z_up], max(0.57 / 0.2 / 2, qnorm(0.95)))
  expect_equal(r[region == "chr1", label_z_dn], min(-0.98 / 0.2 / 2, -qnorm(0.95)))
  expect_equal(r[region == "chr11", c(label_z_dn, label_z_up)], c(-qnorm(0.95), qnorm(0.95)))
  # the same z (-2) is a loss in the noisy cell (sd_null 1) and CN-LOH in the clean one (sd_null 0.2)
  expect_identical(st[["chr10"]], "cnloh"); expect_identical(st[["chr11"]], "loss")
  # sd_null NA counts as 1 (score_cells): z 1.7 above qnorm(0.95)
  expect_identical(st[["chr12"]], "gain")
  # NA z: label kept, bounds set
  expect_identical(st[["chr5"]], "cnloh"); expect_true(is.na(rs[["chr5"]])); expect_false(is.na(r[region == "chr5", label_z_up]))
  # depth-only row (allelic_ok FALSE) and a row without votes: not looked at
  expect_identical(st[c("chrX", "chr6")], c(chrX = "loss", chr6 = "loss"))
  expect_true(all(is.na(r[region %in% c("chrX", "chr6"), c(label_z_dn, label_z_up)])))
  # a relabelled arm keeps its reportable flag; an existing resolved text is appended to
  expect_identical(st[["chr1p"]], "gain"); expect_true(r[region == "chr1p", reportable])
  expect_identical(st[["chr7p"]], "gain"); expect_identical(rs[["chr7p"]], "replaces chr7 gain; label loss > gain")
  # uncalled rows and other states: untouched, no bounds
  expect_identical(st[["chr8"]], "cnloh"); expect_identical(st[["chr9"]], "gain")
  expect_true(all(is.na(r[region %in% c("chr8", "chr9"), label_z_up])))
  # score, thr, called, reportable never change
  expect_identical(r[, .(cell, region, score, thr, called, reportable)], h$calls[, .(cell, region, score, thr, called, reportable)])
  # pool rows keep their labels; the scores can come from the calls themselves
  hp = copy(h$calls)[, level := "pool"]
  expect_identical(resolve_loh_label(hp, h$scores)$state, hp$state)
  cz = merge(h$calls, h$scores[, .(region, z, sd_null, n_hap, allelic_ok)], by = "region", sort = FALSE)
  expect_identical(resolve_loh_label(cz)$state, r$state[match(cz$region, r$region)])
  # q: a stricter quantile relabels less (z 1.7 < qnorm(0.99))
  expect_identical(resolve_loh_label(h$calls, h$scores, q = 0.99)[region == "chr12", state], "cnloh")
  expect_error(resolve_loh_label(h$calls, h$scores, q = 1), "q must be")
  expect_identical(nrow(resolve_loh_label(h$calls[0], h$scores)), 0L)
  # without a resolved column the step creates it
  expect_identical(resolve_loh_label(h$calls[, !"resolved"], h$scores)[region == "chr1", resolved], "label cnloh > gain")
})

test_that("resolve_loh_label: with a Student-t null the upper bound is the z gain gate's threshold", {
  h = ll_calls()
  sc = copy(h$scores)[, stratum := "s1"]
  tpar = data.table(class = c("chrom", "arm"), stratum = "s1", t_m = c(0.1, -0.1), t_s = c(1.2, 0.9), t_df = c(5, 8))
  r = resolve_loh_label(h$calls, sc, q = 0.95, tpar = tpar)
  i = which(!is.na(r$label_z_up))
  zg = gain_gate_z(r[i, .(cell, region)], sc, 0.95, tpar, caller_defaults())
  expect_equal(r$label_z_up[i], zg$thr)
  tp = tpar[match(r$class[i], tpar$class)]
  sdp = pmax(fifelse(is.na(sc$sd_null[i]), 1, sc$sd_null[i]), 0.05)
  expect_equal(r$label_z_dn[i], pmin(tp$t_m - 0.98 / sdp / 2, tp$t_m - tp$t_s * qt(0.95, tp$t_df)))
})

test_that("label_config: nominal configurations of the called per-cell rows", {
  st = caller_states("normal")
  x = data.table(cell = "c1", region = c("r1", "r2", "r3", "r4", "r5", "r6", "r7"), class = "chrom",
                 state = c("loss", "cnloh", "gain", "gain", "gain", "gain", "loss"), called = c(rep(TRUE, 6), FALSE),
                 level = "cell", label_z_up = c(1, 1, 1, NA, NA, NA, NA))
  sc = data.table(cell = "c1", region = x$region, n_hap = c(10, 10, 10, 10, 10, 0, 10),
                  ar_gain_1 = c(0, 0, 0, 5, 8, 0, 0), ar_gain_2 = c(0, 0, 0, 8, 5, 0, 0),
                  allelic_ok = TRUE)
  r = label_config(x, sc, st)
  expect_identical(r$config, c("1:0", "2:0", "3:0", "3:1", "2:1", "2:1", NA))
  sc2 = copy(sc)[region == "r1", allelic_ok := FALSE]                    # depth-only: no nominal configuration
  expect_true(is.na(label_config(x, sc2, st)[region == "r1", config]))
  expect_identical(label_config(copy(x)[, level := "pool"], sc, st)$config, rep(NA_character_, 7))
})

# ---- simulation: private 3:0, 2:0 and 1:0 nuclei --------------------------------------------------------------

ll_cache = new.env()
# 160 singlet cells, female, chromosome-wide phasing; five nuclei each with a whole-chromosome 3:0 gain (chr1),
# CN-LOH (chr2, 2:0) or loss (chr8, 1:0)
ll_events = data.table(chrom = c("chr1", "chr2", "chr8"), start = 0, end = NA_real_, cnA = c(3L, 2L, 1L), cnB = 0L,
                       type = c("nucleus:11,31,51,71,91", "nucleus:21,41,61,81,101", "nucleus:15,35,55,75,95"))
ll_sim = function() {
  if (is.null(ll_cache$sim)) {
    sim = simulate_scn(n_cells = 160, sex = "female", cell_types = c(epi = 0.5, fib = 0.5),
                       depth = c(meanlog = log(15000), sdlog = 0.35), events = ll_events, multiplet_rate = 0,
                       phase_block_mean = 1e9, switch_rate = 2e-6, block_flip_prob = 0, seed = 1)
    ll_cache$sim = sim
    ll_cache$sf = sim_features(sim)
    ll_cache$rg = fake_regions(sim$scn$bins, tiles = c("20Mb" = 2e7))
  }
  list(sim = ll_cache$sim, sf = copy(ll_cache$sf), rg = ll_cache$rg)
}
ll_carriers = function(sim, e) {
  nuc = as.integer(strsplit(sub("^nucleus:", "", ll_events$type[e]), ",", fixed = TRUE)[[1]])
  sim$scn$cells$cell[nuc]
}
# (the options of earlier versions unless given: loh_label "score", gain_rule "score", loh_label_q 0.95; wg_old_args())
ll_run = function(...) {
  s = ll_sim()
  suppressWarnings(do.call(caller_normal, c(list(s$sf, regions = s$rg, n_draws = 500, pool_classes = character()), wg_old_args(...))))
}
# the score-label run (the default of earlier versions) and the "z" run, built once (handed out as they are: the tests
# do not modify them)
ll_default = function() { if (is.null(ll_cache$r0)) ll_cache$r0 = ll_run(); ll_cache$r0 }
ll_z = function() { if (is.null(ll_cache$rz)) ll_cache$rz = ll_run(loh_label = "z"); ll_cache$rz }

test_that("simulation: 3:0 carriers are labelled gain with config 3:0, CN-LOH and loss carriers keep their labels", {
  skip_on_cran()
  s = ll_sim()
  r0 = ll_default()
  rz = ll_z()
  chr_call = function(r, e) r$calls[level == "cell" & class == "chrom" & called == TRUE & cell %in% ll_carriers(s$sim, e) &
                                      chrom == ll_events$chrom[e]]
  # default: the 3:0 chromosome is called as CN-LOH (no allele-specific gain state): today's behaviour
  g0 = chr_call(r0, 1)
  expect_gte(nrow(g0), 4L)
  expect_true(all(g0$state == "cnloh"))
  expect_false("config" %in% names(r0$calls))
  # with the depth rule: gain, config 3:0, reportable, the resolved text names the change
  gz = chr_call(rz, 1)
  expect_identical(gz$cell, g0$cell)
  expect_true(all(gz$state == "gain" & gz$config == "3:0" & gz$reportable))
  expect_true(all(gz$resolved == "label cnloh > gain"))
  expect_true(all(gz$z > gz$label_z_up))
  cz = chr_call(rz, 2)
  expect_gte(nrow(cz), 4L)
  expect_true(all(cz$state == "cnloh" & cz$config == "2:0"))
  lz = chr_call(rz, 3)
  expect_gte(nrow(lz), 4L)
  expect_true(all(lz$state == "loss" & lz$config == "1:0"))
  # events: the carriers' chromosome events carry the label and the config of the top region
  for (e in 1:3) {
    ev = rz$events[level == "cell" & cell %in% ll_carriers(s$sim, e) & chrom == ll_events$chrom[e] & top_class == "chrom"]
    expect_setequal(ev$cell, chr_call(rz, e)[reportable == TRUE, cell])
    expect_true(all(ev$state == c("gain", "cnloh", "loss")[e]))
    expect_true(all(ev$config == c("3:0", "2:0", "1:0")[e]))
  }
  # every event carries the state and config of its top region, which is a called reportable row of the cell
  ce = rz$events[level == "cell"]
  k = match(paste(ce$cell, ce$top_region), paste(rz$calls$cell, rz$calls$region))
  expect_identical(ce$state, rz$calls$state[k]); expect_identical(ce$config, rz$calls$config[k])
  expect_true(all(rz$calls$called[k] & rz$calls$reportable[k]))
  # the run note counts the relabelled rows by direction
  nt = grep("^LOH labels by depth", rz$notes, value = TRUE)
  expect_length(nt, 1L)
  nrel = rz$calls[grepl("label [a-z]+ > [a-z]+($|;)", resolved), .N]
  expect_match(nt, sprintf("%d rows relabelled", nrel), fixed = TRUE)
  expect_match(nt, "cnloh > gain: ", fixed = TRUE)
  expect_identical(rz$null_fit$loh_label, list(rule = "z", q = 0.95))
  expect_error(ll_run(loh_label = "zz"), "loh_label")
  expect_error(ll_run(loh_label = "z", loh_label_q = 1.5), "loh_label_q")
})

test_that("loh_label: the default adds nothing; 'z' changes only labels and what derives from them", {
  skip_on_cran()
  r0 = ll_default()
  rs = ll_run(loh_label = "score")
  expect_identical(rs, r0)
  new = c("label_z_dn", "label_z_up", "config")
  expect_false(any(new %in% names(r0$calls))); expect_false(any(new %in% names(r0$events)))
  expect_null(r0$null_fit$loh_label)
  expect_false(any(grepl("LOH labels", r0$notes)))
  rz = ll_z()
  # scores, thresholds, null cells and every call row (scores, thresholds, called, reportable) are the same
  expect_identical(rz$scores, r0$scores)
  expect_identical(rz$thresholds, r0$thresholds)
  expect_identical(rz$cells, r0$cells)
  expect_identical(rz$null_fit[names(r0$null_fit)], r0$null_fit)
  keep = c("cell", "region", "class", "chrom", "start", "end", "score", "thr", "called", "level", "source", "reportable")
  expect_identical(rz$calls[, keep, with = FALSE], r0$calls[, keep, with = FALSE])
  expect_true(any(rz$calls$state != r0$calls$state))
  # the cell calls of "z" are the default calls with the step applied (the step is all that differs)
  s = ll_sim()
  st = caller_states("normal")
  ref = inherit_loh_label(label_config(resolve_loh_label(r0$calls, r0$scores, q = 0.95, tpar = r0$null_fit$tpar, params = r0$params),
                                       r0$scores, st, "none", r0$params), r0$scores, tpar = r0$null_fit$tpar, params = r0$params,
                          regions = s$rg)
  expect_identical(rz$calls, ref)
  expect_identical(rz$events, consolidate_calls(ref, s$rg))
  # with the gain gate "z" as well (its gate columns and resolved texts come first)
  rg0 = ll_run(gain_gate = "z")
  rgz = ll_run(gain_gate = "z", loh_label = "z")
  expect_identical(rgz$calls, inherit_loh_label(label_config(resolve_loh_label(rg0$calls, rg0$scores, tpar = rg0$null_fit$tpar,
                                                                                   params = rg0$params), rg0$scores, st, "none", rg0$params),
                                                 rg0$scores, tpar = rg0$null_fit$tpar, params = rg0$params, regions = s$rg))
})

test_that("loh_label 'z' downstream: event_fdr, false events, call_scn cells counts, writers and plot tracks", {
  skip_on_cran()
  s = ll_sim()
  r0 = ll_default()
  rz = ll_z()
  f0 = event_fdr(r0); fz = event_fdr(rz)
  # p / q belong to the score and the reportable flag: unchanged
  expect_identical(fz$calls$p, f0$calls$p); expect_identical(fz$calls$q, f0$calls$q)
  expect_identical(fz$info$m, f0$info$m)
  # expected false calls / events per state follow the labels: a relabelled gain counts as a gain
  ef = fz$expected_false
  n_gain = rz$calls[level == "cell" & called & reportable & state == "gain" & class == "chrom" & chrom != "chrX", .N]
  expect_identical(ef[class == "chrom" & state == "gain" & chrom_group == "A", n_called], n_gain)
  expect_identical(sum(ef$n_called), sum(f0$expected_false$n_called))
  expect_true("config" %in% names(fz$events))
  # false events per state from the calls' labels; any-state counts unchanged
  fc0 = null_false_calls(r0$scores); fcz = null_false_calls(rz$scores, rz$calls)
  expect_identical(fcz$rates, fc0$rates)
  expect_identical(fcz$events[state == "any"], fc0$events[state == "any"])
  expect_identical(null_false_calls(r0$scores, r0$calls), fc0)     # default labels: the same table
  # call_scn: the normal: block passes the option; cells counts agree with the calls and events
  fe = list(long = s$sf, regions = s$rg, cells = unique(s$sf[, .(cell, stratum, n_frag)]))
  p = caller_defaults(); p$normal = utils::modifyList(normal_arg_defaults(), list(loh_label = "z", n_draws = 500, pool_classes = character()))
  res = suppressWarnings(call_scn(tempdir(), "normal", features = fe, params = p, embedding = FALSE, verbose = FALSE))
  expect_identical(res$params$normal$loh_label, "z")
  expect_true(any(grepl("^LOH labels by depth", res$notes)))
  g = res$calls[level == "cell" & called & reportable & config %in% "3:0"]
  expect_gte(nrow(g), 4L)
  expect_true(all(g$state == "gain"))
  nc = res$calls[level == "cell" & called & reportable, .N, by = cell]
  expect_identical(res$cells$n_calls[match(nc$cell, res$cells$cell)], nc$N)
  ne = res$events[level == "cell", .N, by = cell]
  expect_identical(res$cells$n_events[match(ne$cell, res$cells$cell)], ne$N)
  out = file.path(tempdir(), "loh_label_out")
  unlink(out, recursive = TRUE)
  write_scphasedcn(res, out)
  cl = fread(file.path(out, "calls.tsv")); evt = fread(file.path(out, "events.tsv"))
  expect_true(all(c("config", "label_z_dn", "label_z_up") %in% names(cl)))
  expect_true("config" %in% names(evt))
  expect_gte(nrow(evt[state == "gain" & config == "3:0"]), 4L)
  expect_identical(caller_params(file.path(out, "params.yaml"))$normal$loh_label, "z")
  sm = fread(file.path(out, "summary.tsv"))
  expect_gte(sm[item == "cell|chrom|gain", value], nrow(g[class == "chrom"]))
  # the plot tracks draw a 3:0 gain event as an allele-specific gain (3:0)
  ev = res$events[level == "cell" & config %in% "3:0" & top_class == "chrom"][1]
  ci = clone_sim_input(s$sim, tiles = c("20Mb" = 2e7))
  tr = cell_tracks(list(win = ci$win, votes = ci$votes, atoms = ci$atoms), res, cells = ev$cell)
  fit = tr$fit[chrom == ev$chrom & label != "neutral"]
  expect_true(all(fit$label == "gain_as" & fit$state == "3:0"))
})

test_that("event_fdr with loh_label 'z' and named events: borrowed null rows labelled by the same rule, p / q unchanged", {
  skip_on_cran()
  # a named event that borrows the arm thresholds; LOH planted on chr2 in 150 cells (chromosome, arms and the event
  # region carry the votes of complete LOH, null depth or a raised one)
  bins = sim_genome()
  rg = fake_regions(bins, tiles = c("20Mb" = 2e7))
  ev = data.table(region = "ev_1q", class = "event", sd_class = "arm", chrom = "chr1", start = 24e6, end = 6e7)
  ev[, n_bins := sum(bins$chrom == chrom & bins$start >= start & bins$end <= end)]
  ev[, `:=`(n_use = n_bins, eligible = TRUE, null_region = FALSE, allelic_ok = TRUE)]
  rg = rbind(rg, ev, use.names = TRUE)
  pl = CJ(cell = 1:150, region = c("chr2", "chr2p", "chr2q", "ev_1q"))[, state := "cnloh"]
  ff = fake_features(1500, rg, events = pl, seed = 23, hap_frac = 0.1)
  ff[cell %in% sprintf("cell_%04d", 1:50) & region %in% c("chr2", "chr2p", "chr2q", "ev_1q"), z := z + 4]   # 3:0-like depth
  r0 = suppressWarnings(caller_normal(ff, regions = rg, n_draws = 500, pool_classes = character(), loh_label = "score",
                                      gain_rule = "score"))
  rz = suppressWarnings(caller_normal(ff, regions = rg, n_draws = 500, pool_classes = character(), loh_label = "z",
                                      loh_label_q = 0.95, gain_rule = "score"))
  expect_true(any(rz$calls[class == "event" & called == TRUE, state] == "gain"))
  f0 = event_fdr(r0); fz = event_fdr(rz)
  expect_identical(fz$calls$p, f0$calls$p); expect_identical(fz$calls$q, f0$calls$q)
  e0 = f0$expected_false[class == "event"]; ez = fz$expected_false[class == "event"]
  expect_gt(nrow(ez), 0L)
  expect_true(all(ez$null_borrowed))
  expect_identical(sum(ez$n_null_called), sum(e0[state %in% ez$state, n_null_called]))
  # the borrowed null rows (arm null rows called as event rows) take the label the rule gives them
  sc = rz$scores
  idx = which(sc$is_null %in% TRUE & sc$class == "arm")
  s = borrowed_stat(sc, idx, "event", call_policy("normal", rz$null_fit$sex), list(resolve = TRUE, type = "dl", min_dl = 0))
  cl = is.finite(s) & above_thr(s, sc$thr_s_comb[idx])
  st = as.character(sc$state_comb[idx][cl])
  j = which(st %in% c("loss", "cnloh"))
  if (length(j)) {
    lb = loh_label_rows(sc[idx[cl][j], .(cell, region, state = state_comb)], sc, 0.95, rz$null_fit$tpar, rz$params)
    st[j[lb$use]] = lb$state
  }
  for (x in unique(ez$state)) expect_identical(ez[state == x, sum(n_null_called)], sum(st == x))
})

test_that("the loh_label arguments of caller_normal() round-trip through caller.yaml and params.yaml", {
  pf = caller_params()
  expect_identical(pf$normal$loh_label, "z")
  expect_identical(pf$normal$loh_label_q, 0.8)
  expect_identical(normal_arg_defaults()$loh_label, "z")
  tf = tempfile(fileext = ".yaml")
  writeLines(c("normal:", "  loh_label: \"z\"", "  loh_label_q: 0.99"), tf)
  p = caller_params(tf)
  expect_identical(p$normal$loh_label, "z")
  expect_identical(p$normal$loh_label_q, 0.99)
  expect_identical(p$normal$gain_gate, "dl")
  y = parse_simple_yaml(readLines(tf))                          # the fallback parser reads the block the same way
  expect_equal(block_params(y$normal, normal_arg_defaults(), "normal"), p$normal)
  tf2 = tempfile(fileext = ".yaml")                             # params.yaml of a run reads back
  writeLines(yaml_lines(p), tf2)
  expect_equal(caller_params(tf2)$normal, p$normal)
})
