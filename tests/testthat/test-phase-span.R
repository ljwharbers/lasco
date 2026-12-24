# test-phase-span.R: the tumour-mode cap on the phase-set length (caller parameter `phase_span`): cap_phase_span(),
# the capped features of call_scn() (the same as features built from votes whose phase sets were capped when they
# were read), the tumour result with the cap (equal to the result on such features; it recovers a clonal CN-LOH that
# chromosome-wide phase sets with switch errors hide), the option off, normal mode, the parameter plumbing and
# cell_tracks().
# Data: a male tumour simulation with sim_tum2's clones and events (helper-caller.R) on one phase set per chromosome
# (a hybrid phase) whose population phase has a switch error every ~2 Mb, written in the extraction layout and cached
# in this file.

ps_cache = new.env()
ps_cached = function(name, build) {
  if (is.null(ps_cache[[name]])) ps_cache[[name]] = build()
  ps_cache[[name]]
}
ps_span = 2e5
ps_centromeres = function(bins) {
  cs = bins[, .(len = max(end)), by = chrom]
  cs[, .(chrom, cstart = 1, cen_left = 0.4 * len, cen_right = 0.4 * len, cend = len)]
}
# one phase set per chromosome (phase_block_mean 1e9, no block flips) with switch errors at 1e-3 per SNP (one SNP per
# 2 kb: a switch every ~2 Mb); cloneB carries a whole-chr1 CN-LOH (2:0), which has no depth signal
ps_sim = function() ps_cached("sim", function() simulate_scn(
  n_cells = 150, sex = "male", cell_types = c(normal = 0.3, cloneA = 0.35, cloneB = 0.35),
  depth = c(meanlog = log(8000), sdlog = 0.35), events = sim_tum2_events(),
  multiplet_rate = 0.05, phase_block_mean = 1e9, switch_rate = 1e-3, block_flip_prob = 0, seed = 1))
ps_dir = function() ps_cached("dir", function() {
  d = file.path(tempdir(), "capsim")
  unlink(d, recursive = TRUE)
  invisible(capture.output(suppressMessages(write_sim_dataset(ps_sim(), d))))
  d
})
ps_cen = function() ps_centromeres(ps_sim()$scn$bins)
# the features of call_scn()'s tumour feature step on this sample; with `capped`, read_votes() is replaced by a wrapper
# that caps the phase sets of the votes it returns (the votes as if the phase sets had been capped when they were read)
ps_build = function(capped = FALSE, span = ps_span, ...) {
  orig = read_votes
  build = function() suppressWarnings(suppressMessages(cell_features(ps_dir(), method = "model", sex = "male",
                                                                       centromeres = ps_cen(), verbose = FALSE, ...)))
  if (!capped) return(build())
  with_mocked_bindings(build(), read_votes = function(frag_file, cells, atoms, ...)
    cap_phase_span(orig(frag_file, cells, atoms, ...), atoms, span))
}
ps_features = function() ps_cached("feat", function() ps_build())
ps_features_capped = function() ps_cached("feat_capped", function() ps_build(capped = TRUE))
# without a cap the switch errors hide the events, and the selection of null cells keeps 119 of the 125 cells, 70 % of them
# tumour (no cell is flagged): these runs need the opt-in to get to the caller
ps_params = function(span = ps_span) {
  p = caller_defaults()
  p["phase_span"] = list(span)
  if (is.null(span) || identical(span, Inf) || identical(span, "off")) p$allow_null_share = TRUE
  p
}
# call_scn in tumour mode on precomputed features, warnings collected: list(r, w)
ps_call = function(features, params = caller_defaults(), mode = "tumour", ...) {
  w = character()
  r = withCallingHandlers(suppressMessages(call_scn(ps_dir(), mode, features = features, params = params, verbose = FALSE, ...)),
                          warning = function(cnd) { w <<- c(w, conditionMessage(cnd)); invokeRestart("muffleWarning") })
  list(r = r, w = w)
}
ps_run_cap = function() ps_cached("run_cap", function() ps_call(ps_features(), ps_params()))
ps_run_pre = function() ps_cached("run_pre", function() ps_call(ps_features_capped()))
# the uncapped run: phase_span NULL pinned (the default "auto" caps these chromosome-scale phase sets)
ps_run_off = function() ps_cached("run_off", function() ps_call(ps_features(), ps_params(NULL)))
# the features call_scn() hands to the tumour caller (caught there, before any clone work)
ps_caught = function(...) {
  got = NULL
  with_mocked_bindings(
    expect_error(suppressWarnings(suppressMessages(call_scn(ps_dir(), "tumour", verbose = FALSE, ...))), "caught here"),
    caller_tumour = function(feat, ...) { got <<- feat; stop("caught here") })
  got
}
# data.tables without their secondary indices (which runs add to the tables they subset), also inside plain lists
ps_plain = function(x) {
  if (is.data.table(x)) { x = copy(x); setattr(x, "index", NULL); return(x) }
  if (is.list(x) && !is.data.frame(x)) { at = attributes(x); x = lapply(x, ps_plain); attributes(x) = at }
  x
}
# the run notes without the lines of the run time, host and package path
ps_notes = function(r) grep("^(call_scn |lasco [0-9])", r$notes, value = TRUE, invert = TRUE)
# votes and atoms on two chromosomes with known phase sets: chr1 0-1 Mb in 100 kb atoms, chr2 0-500 kb; phase set 1 on
# both chromosomes, phase set 7 on chr1 next to 1 in the same atoms
ps_toy = function() {
  atoms = data.table(atom = 1:15, chrom = rep(c("chr1", "chr2"), c(10, 5)), start = c(seq(0, 9e5, 1e5), seq(0, 4e5, 1e5)),
                     end = c(seq(1e5, 1e6, 1e5), seq(1e5, 5e5, 1e5)), bin = 1:15)
  v = CJ(cell = 1:4, atom = 1:15, ps = c(1, 7))
  v = v[!(atom > 10 & ps == 7)]
  v[, `:=`(nA = as.integer((cell + atom) %% 3 + 1), nB = as.integer((cell * atom) %% 2))]
  setorderv(v, c("cell", "atom", "ps"))
  list(votes = v[], atoms = atoms)
}

# ---- cap_phase_span() ----------------------------------------------------------------------------------------------

test_that("cap_phase_span: one id per chromosome x phase set x chunk, from those values alone", {
  t = ps_toy()
  v2 = cap_phase_span(t$votes, t$atoms, 2e5)
  expect_silent(check_votes(v2))
  expect_type(v2$ps, "double")
  expect_true(all(v2$ps == floor(v2$ps)))
  expect_true(all(v2$ps < 2^53))
  # rows and their order as given (cell, atom, ps), counts unchanged
  expect_identical(v2[, .(cell, atom, nA, nB)], t$votes[, .(cell, atom, nA, nB)])
  expect_identical(v2, v2[order(cell, atom, ps)])
  # one id per (chromosome, phase set, 200 kb chunk), and every id names one of them
  at = t$atoms[match(t$votes$atom, atom)]
  key = paste(at$chrom, t$votes$ps, floor(at$start / 2e5))
  expect_identical(uniqueN(v2$ps), uniqueN(key))
  expect_identical(uniqueN(paste(key, v2$ps)), uniqueN(key))
  expect_identical(uniqueN(key), 2L * 5L + 3L)        # chr1: 2 phase sets x 5 chunks, chr2: 1 x 3
  # the same original phase set on two chromosomes stays apart, as do two phase sets in one chunk
  expect_false(any(v2$ps[at$chrom == "chr1"] %in% v2$ps[at$chrom == "chr2"]))
  expect_false(any(v2[atom == 1 & t$votes$ps == 1, ps] %in% v2[atom == 1 & t$votes$ps == 7, ps]))
  # a deterministic function of the three values: the same ids for two different sets of cells and rows (the rows keep
  # their order, so they line up with the full table's)
  ia = which(t$votes$cell %in% 1:2)
  ib = which(t$votes$cell %in% 2:4 & t$votes$atom > 3)
  expect_identical(cap_phase_span(t$votes[ia], t$atoms, 2e5)$ps, v2$ps[ia])
  expect_identical(cap_phase_span(t$votes[ib], t$atoms, 2e5)$ps, v2$ps[ib])
  expect_identical(v2$ps[v2$cell == 1], v2$ps[v2$cell == 4])
  # chunks follow the atom start: two atoms of one chunk share the phase set, the next chunk does not
  p1 = function(a) v2$ps[v2$cell == 1 & v2$atom == a & t$votes$ps == 1]
  expect_identical(p1(1), p1(2))
  expect_false(p1(1) == p1(3))
  # the input is not changed
  expect_identical(t$votes, ps_toy()$votes)
})

test_that("cap_phase_span: NULL / Inf leave the votes unchanged; bad spans and inputs stop", {
  t = ps_toy()
  expect_identical(cap_phase_span(t$votes, t$atoms, NULL), t$votes)
  expect_identical(cap_phase_span(t$votes, t$atoms, Inf), t$votes)
  for (bad in list(0, -1e5, NA_real_, "1e5", c(1e5, 2e5), numeric()))
    expect_error(cap_phase_span(t$votes, t$atoms, bad), "`span` must be one positive number", info = format(bad))
  # too small for the encoding: chunks of 15 bits per chromosome
  expect_error(cap_phase_span(t$votes, t$atoms, 10), "too small for the phase-set encoding.*at least 28 bp")
  expect_silent(cap_phase_span(t$votes, t$atoms, 28))
  a2 = copy(t$atoms)[, chrom := ifelse(chrom == "chr2", "chrUn_x", chrom)]
  expect_error(cap_phase_span(t$votes, a2, 2e5), "chrUn_x have no phase-set code")
  v3 = copy(t$votes)[1, ps := 2^31]
  expect_error(cap_phase_span(v3, t$atoms, 2e5), "whole numbers in \\[0, 2\\^31\\)")
  v4 = copy(t$votes)[1, atom := 99L]
  expect_error(cap_phase_span(v4, t$atoms, 2e5), "not in `atoms`")
  # names without the chr prefix, chrX / chrY
  a5 = copy(t$atoms)[, chrom := ifelse(chrom == "chr1", "X", "chrY")]
  expect_identical(nrow(cap_phase_span(t$votes, a5, 2e5)), nrow(t$votes))
})

test_that("cap_phase_span: chroms caps the votes of these chromosomes only", {
  t = ps_toy()
  all = cap_phase_span(t$votes, t$atoms, 2e5)
  on1 = t$atoms$chrom[match(t$votes$atom, t$atoms$atom)] == "chr1"
  v1 = cap_phase_span(t$votes, t$atoms, 2e5, chroms = "chr1")
  expect_silent(check_votes(v1))
  expect_identical(v1[, .(cell, atom, nA, nB)], t$votes[, .(cell, atom, nA, nB)])
  expect_identical(v1$ps[on1], all$ps[on1])
  expect_identical(v1$ps[!on1], t$votes$ps[!on1])
  expect_true(all(v1$ps[on1] >= 2^46))                       # above every VCF phase set (< 2^31)
  # all chromosomes named (unknown names ignored) = NULL; none = unchanged
  expect_identical(cap_phase_span(t$votes, t$atoms, 2e5, chroms = c("chr2", "chr1", "chr7")), all)
  expect_identical(cap_phase_span(t$votes, t$atoms, 2e5, chroms = character()), t$votes)
  expect_identical(cap_phase_span(t$votes, t$atoms, Inf, chroms = "chr1"), t$votes)
  # the uncapped chromosomes are not checked: a name without a code, phase sets outside the VCF range
  a2 = copy(t$atoms)[, chrom := ifelse(chrom == "chr2", "chrUn_x", chrom)]
  expect_identical(cap_phase_span(t$votes, a2, 2e5, chroms = "chr1")$ps, v1$ps)
  expect_error(cap_phase_span(t$votes, a2, 2e5, chroms = "chrUn_x"), "chrUn_x have no phase-set code")
  v3 = copy(t$votes)[atom > 10, ps := 2^40]
  expect_identical(cap_phase_span(v3, t$atoms, 2e5, chroms = "chr1")$ps[on1], all$ps[on1])
  expect_error(cap_phase_span(v3, t$atoms, 2e5, chroms = "chr2"), "whole numbers in \\[0, 2\\^31\\)")
  # the encoding check looks at the capped chromosomes: chr2 (atoms up to 400 kb) takes a span chr1 (900 kb) does not
  expect_error(cap_phase_span(t$votes, t$atoms, 20, chroms = "chr1"), "too small for the phase-set encoding")
  expect_silent(cap_phase_span(t$votes, t$atoms, 20, chroms = "chr2"))
  for (bad in list(1, NA_character_, factor("chr1")))
    expect_error(cap_phase_span(t$votes, t$atoms, 2e5, chroms = bad), "`chroms` must be NULL or chromosome names", info = format(bad))
})

# ---- the capped features -------------------------------------------------------------------------------------------

test_that("the capped features equal the features of votes capped when they were read", {
  f = ps_features()
  fc = ps_features_capped()
  expect_identical(unname(f$phasing), c("chromosome", "chromosome"))
  expect_identical(unname(fc$phasing), c("block", "loo"))
  v0 = copy(f$votes); l0 = copy(f$long)
  x = cap_features(f, ps_span)
  # the features given are not changed
  expect_identical(ps_plain(f$votes), ps_plain(v0))
  expect_identical(ps_plain(f$long), ps_plain(l0))
  expect_true(any(grepl("^wal_f", names(f$long))))
  expect_identical(ps_plain(x$votes), ps_plain(fc$votes))
  expect_identical(x$phasing, fc$phasing)
  expect_identical(x$phasing_chrom, fc$phasing_chrom)
  expect_identical(ps_plain(x$long), ps_plain(fc$long))                # no window columns: the windowed term is off for loo orientation
  expect_null(x$win_allelic)
  expect_null(fc$win_allelic)
  expect_identical(ps_plain(x[c("regions", "cells", "atoms", "win", "use")]), ps_plain(fc[c("regions", "cells", "atoms", "win", "use")]))
  # with pseudobulk groups (clone orientation), and with the windowed term forced on
  g = setNames(ps_sim()$scn$cells$cell_type, ps_sim()$scn$cells$cell)
  fg = ps_cached("feat_capped_groups", function() ps_build(capped = TRUE, groups = g))
  xg = cap_features(f, ps_span, groups = feature_groups(g, f$cells$cell))
  expect_identical(ps_plain(xg$long), ps_plain(fg$long))
  expect_identical(unique(xg$long[orient != "none", orient]), "clone")
  pw = caller_defaults(); pw$win_allelic = TRUE
  fw = ps_cached("feat_capped_win", function() ps_build(capped = TRUE, params = pw))
  xw = cap_features(f, ps_span, params = pw)
  expect_true(any(grepl("^wal_f", names(xw$long))))
  expect_identical(ps_plain(xw$long), ps_plain(fw$long))
  expect_equal(xw$win_allelic, fw$win_allelic)
})

test_that("call_scn caps computed and precomputed features before the tumour caller; off leaves them as they are", {
  f = ps_features()
  fc = ps_features_capped()
  # the features handed to the tumour caller (caught there)
  caught = function(...) {
    got = NULL
    with_mocked_bindings(
      expect_error(suppressWarnings(suppressMessages(call_scn(ps_dir(), "tumour", verbose = FALSE, ...))), "caught here"),
      caller_tumour = function(feat, ...) { got <<- feat; stop("caught here") })
    got
  }
  # computed in the run (the feature step of call_scn) and precomputed: the capped features
  gc = caught(sex = "male", centromeres = ps_cen(), params = ps_params())
  gp = caught(features = f, params = ps_params())
  for (g in list(gc, gp)) {
    expect_identical(ps_plain(g$votes), ps_plain(fc$votes))
    expect_identical(ps_plain(g$long), ps_plain(fc$long))
    expect_identical(g$phasing, fc$phasing)
  }
  # off (NULL, Inf): the features as they are
  for (s in list(NULL, Inf)) {
    g0 = caught(features = f, params = ps_params(s))
    expect_identical(ps_plain(g0$votes), ps_plain(f$votes))
    expect_identical(ps_plain(g0$long), ps_plain(f$long))
    expect_identical(g0$phasing, f$phasing)
  }
})

# ---- the tumour result ---------------------------------------------------------------------------------------------

test_that("tumour mode with phase_span equals tumour mode on features of votes capped when they were read", {
  f = ps_features()
  v0 = copy(f$votes); l0 = copy(f$long)
  a = ps_run_cap()
  b = ps_run_pre()
  for (k in c("clones", "assignments", "segments", "calls", "events", "profiles", "null_fit"))
    expect_identical(ps_plain(a$r[[k]]), ps_plain(b$r[[k]]), info = k)
  expect_identical(ps_plain(a$r$cells), ps_plain(b$r$cells))
  # the features given are not changed, the capped votes are not stored in the result
  expect_identical(ps_plain(f$votes), ps_plain(v0))
  expect_identical(ps_plain(f$long), ps_plain(l0))
  expect_null(a$r$votes)
  expect_false("votes" %in% names(a$r$feature_info))
  # the span and the regime before and after the cap: run notes, params, feature_info
  expect_identical(a$r$params$phase_span, ps_span)
  expect_identical(a$r$feature_info$phase_span[c("span", "detected_before", "orientation_before", "detected", "orientation", "orient")],
                   list(span = ps_span, detected_before = "chromosome", orientation_before = "chromosome", detected = "block",
                        orientation = "loo", orient = "pseudobulk"))
  expect_identical(a$r$feature_info$phasing, b$r$feature_info$phasing)
  sn = grep("phase_span", a$r$notes, value = TRUE)
  expect_length(sn, 1L)
  expect_match(sn, "phase sets capped at 200000 bp \\(tumour mode\\); phasing detected chromosome before the cap, block after")
  expect_false(any(grepl("phase_span", b$r$notes)))
  # no "tumour mode on chromosome-scale phasing" warning with the cap: the regime is block
  expect_false(any(grepl("chromosome-scale phasing", c(a$w, a$r$notes))))
  expect_identical(setdiff(ps_notes(a$r), sn), ps_notes(b$r))
  # written and read back: params.yaml keeps the span
  out = file.path(tempdir(), "capsim_out")
  write_lasco(a$r, out)
  expect_identical(caller_params(file.path(out, "params.yaml"))$phase_span, ps_span)
  expect_identical(read_lasco(out)$feature_info$phase_span$span, ps_span)
})

test_that("tumour mode with phase_span recovers a clonal CN-LOH that chromosome-wide phase sets with switch errors hide", {
  a = ps_run_cap()$r
  o = ps_run_off()
  truth = data.table(cell = ps_sim()$scn$cells$cell, type = ps_sim()$scn$cells$cell_type)
  loh = function(r) as.data.table(r$segments)[chrom == "chr1" & state == "2:0" & end - start >= 5e7, unique(clone)]
  # without the cap: chromosome-wide phasing (with its warning), no chr1 CN-LOH clone
  expect_true(any(grepl("tumour mode on chromosome-scale phasing", o$w)))
  expect_length(loh(o$r), 0L)
  # with the cap: one clone carries it, and it is the cloneB cells
  k = loh(a)
  expect_length(k, 1L)
  asg = as.data.table(a$assignments)[truth, on = "cell", nomatch = NULL]
  expect_gt(asg[type == "cloneB", mean(clone == k)], 0.9)
  expect_lt(asg[type != "cloneB", mean(clone == k)], 0.05)
})

test_that("phase_span off: the tumour result is the one without the parameter", {
  o = ps_run_off()$r
  f = ps_features()
  # Inf gives the same result as NULL; a parameter list without the key gets the default, "auto"
  p0 = caller_defaults(); p0$phase_span = NULL
  expect_false("phase_span" %in% names(p0))
  x = ps_call(f, ps_params(Inf))$r
  for (k in c("clones", "assignments", "segments", "calls"))
    expect_identical(ps_plain(x[[k]]), ps_plain(o[[k]]), info = k)
  expect_identical(ps_notes(x), ps_notes(o))
  expect_false(any(grepl("phase_span", o$notes)))
  expect_null(o$feature_info$phase_span)
  expect_null(o$params$phase_span)
  expect_true("phase_span" %in% names(o$params))
  expect_identical(o$feature_info$phasing, f$phasing)
  # the key absent: the caller fills in the default
  expect_true("phase_span" %in% names(fill_params(p0)))
  expect_identical(fill_params(p0)$phase_span, "auto")
})

test_that("normal mode ignores phase_span with one run note", {
  f = ps_features()
  args = list(n_draws = 2000)
  a = ps_call(f, ps_params(), mode = "normal", embedding = FALSE, caller_args = args)$r
  b = ps_call(f, caller_defaults(), mode = "normal", embedding = FALSE, caller_args = args)$r
  for (k in c("calls", "events", "thresholds", "cells"))
    expect_identical(ps_plain(a[[k]]), ps_plain(b[[k]]), info = k)
  sn = grep("phase_span", a$notes, value = TRUE)
  expect_identical(sn, "phase_span 200000: used in tumour mode only; ignored in normal mode")
  expect_identical(setdiff(ps_notes(a), sn), ps_notes(b))
  expect_false(any(grepl("phase_span|phase sets capped", b$notes)))           # the default ("auto") is silent in normal mode
  expect_null(b$feature_info$phase_span)
  expect_null(a$feature_info$phase_span)
  expect_identical(a$feature_info$phasing, f$phasing)
})

# ---- parameters ----------------------------------------------------------------------------------------------------

test_that("phase_span: caller_defaults / caller.yaml, validation, yaml and override coercion", {
  expect_true("phase_span" %in% names(caller_defaults()))
  expect_identical(caller_defaults()$phase_span, "auto")
  pf = caller_params(system.file("config", "caller.yaml", package = "lasco"))
  expect_true("phase_span" %in% names(pf))
  expect_identical(pf$phase_span, "auto")
  # a number from the yaml (plain or as a string) and from overrides; null keeps the default
  tf = tempfile(fileext = ".yaml")
  writeLines("phase_span: 100000", tf)
  expect_identical(caller_params(tf)$phase_span, 1e5)
  writeLines("phase_span: \"1e5\"", tf)
  expect_identical(caller_params(tf)$phase_span, 1e5)
  writeLines("phase_span: null", tf)
  expect_true("phase_span" %in% names(caller_params(tf)))
  expect_identical(caller_params(tf)$phase_span, "auto")
  expect_identical(caller_params(tf, overrides = list(phase_span = "2e5"))$phase_span, 2e5)
  p = caller_params(tf, overrides = list(phase_span = NULL))
  expect_true("phase_span" %in% names(p))
  expect_identical(p$phase_span, "auto")
  # the parameter file of a run reads back
  writeLines(yaml_lines(ps_params(1e5)), tf)
  expect_identical(caller_params(tf)$phase_span, 1e5)
  writeLines(yaml_lines(caller_defaults()), tf)
  expect_identical(caller_params(tf)[names(caller_defaults())], caller_defaults())
  # validation
  expect_silent(check_params(ps_params(NULL)))
  expect_silent(check_params(ps_params(1e5)))
  expect_silent(check_params(ps_params(Inf)))
  for (bad in list(0, -1, NA_real_, "1e5", c(1e5, 2e5)))
    expect_error(check_params(ps_params(bad), "call_scn"), "params\\$phase_span must be NULL \\(off\\) or one number > 0",
                 info = format(bad))
})

test_that("call_scn.R lists --phase-span and checks its value", {
  script = system.file("scripts", "call_scn.R", package = "lasco")
  rs = file.path(R.home("bin"), "Rscript")
  out = suppressWarnings(system2(rs, c(script, "--help"), stdout = TRUE, stderr = TRUE))
  expect_true(any(grepl("--phase-span <bp>", out, fixed = TRUE)))
  # the value check runs after the package is loaded: under R CMD check (or LASCO_TEST_CLI=true after an install)
  skip_if_not(testthat::is_checking() || isTRUE(as.logical(Sys.getenv("LASCO_TEST_CLI", "FALSE"))))
  log = suppressWarnings(system2(rs, c(script, "--dir", tempdir(), "--out", tempdir(), "--phase-span", "abc"),
                                 stdout = TRUE, stderr = TRUE))
  expect_false(is.null(attr(log, "status")))
  expect_true(any(grepl("--phase-span must be a number > 0", log, fixed = TRUE)))
})

# ---- cell_tracks() -------------------------------------------------------------------------------------------------

test_that("cell_tracks: the oriented BAF follows the result's span; Inf reproduces the uncapped BAF", {
  f = ps_features()
  a = ps_run_cap()$r
  old = a
  old$feature_info$phase_span = NULL                # a result without a recorded span (e.g. written before the parameter)
  cc = a$cells$cell[1:12]
  t_def = cell_tracks(f, a, cells = cc)
  t_set = cell_tracks(f, a, cells = cc, phase_span = ps_span)
  t_inf = cell_tracks(f, a, cells = cc, phase_span = Inf)
  t_old = cell_tracks(f, old, cells = cc)
  expect_identical(attr(t_def, "orient"), "clone")
  expect_identical(attr(t_def, "phase_span"), ps_span)
  expect_identical(t_def$baf, t_set$baf)
  expect_null(attr(t_inf, "phase_span"))
  expect_null(attr(t_old, "phase_span"))
  expect_identical(t_inf$baf, t_old$baf)
  expect_false(isTRUE(all.equal(t_def$baf, t_inf$baf)))
  # a number on a result without a span caps too; the depth and fit tables do not depend on it
  expect_identical(cell_tracks(f, old, cells = cc, phase_span = ps_span)$baf, t_def$baf)
  expect_identical(t_def[c("depth", "fit", "meta")], t_inf[c("depth", "fit", "meta")])
  # orient "none" is not capped
  n_def = cell_tracks(f, a, cells = cc, orient = "none")
  expect_null(attr(n_def, "phase_span"))
  expect_identical(n_def$baf, cell_tracks(f, old, cells = cc, orient = "none")$baf)
  expect_error(cell_tracks(f, a, cells = cc, phase_span = 0), "`phase_span` must be NULL or one number > 0")
})

# ---- phase_span "auto" (the default) -------------------------------------------------------------------------------

ps_run_auto = function() ps_cached("run_auto", function() ps_call(ps_features(), ps_params("auto")))
ps_run_1e5 = function() ps_cached("run_1e5", function() ps_call(ps_features(), ps_params(1e5)))

test_that("phase_span auto on chromosome-scale phasing: the run with phase_span = 1e5, the resolved cap recorded", {
  expect_identical(phase_span_auto(), 1e5)
  expect_identical(caller_defaults()$phase_span, "auto")
  f = ps_features()
  expect_true(all(f$phasing_chrom$regime == "chromosome"))
  a = ps_run_auto()
  b = ps_run_1e5()
  for (k in c("clones", "assignments", "segments", "calls", "events", "profiles", "null_fit"))
    expect_identical(ps_plain(a$r[[k]]), ps_plain(b$r[[k]]), info = k)
  expect_identical(ps_plain(a$r$cells), ps_plain(b$r$cells))
  expect_identical(a$r$feature_info$phasing, b$r$feature_info$phasing)
  # the record: the span and the chromosomes it resolved to (all chromosomes with votes here)
  pa = a$r$feature_info$phase_span
  expect_identical(pa[c("span", "requested", "chroms", "detected_before", "detected", "orientation")],
                   list(span = 1e5, requested = "auto", chroms = f$phasing_chrom$chrom, detected_before = "chromosome",
                        detected = "block", orientation = "loo"))
  pb = b$r$feature_info$phase_span
  expect_identical(pb$requested, 1e5)
  expect_true("chroms" %in% names(pb))
  expect_null(pb$chroms)
  expect_identical(a$r$params$phase_span, "auto")
  sn = grep("phase_span", a$r$notes, value = TRUE)
  expect_length(sn, 1L)
  expect_match(sn, paste0("^phase_span \"auto\" \\(automatic\\): phase sets capped at 100000 bp \\(tumour mode\\) on all chromosomes",
                          " with votes \\(chromosome-scale phasing\\); phasing detected chromosome before the cap, block after"))
  expect_match(grep("phase_span", b$r$notes, value = TRUE), "^phase_span: phase sets capped at 100000 bp \\(tumour mode\\); phasing")
  expect_identical(setdiff(ps_notes(a$r), sn), setdiff(ps_notes(b$r), grep("phase_span", b$r$notes, value = TRUE)))
  expect_false(any(grepl("chromosome-scale phasing", a$w)))
  # written and read back: params.yaml keeps "auto", feature_info the chromosomes; cell_tracks() follows the cap
  out = file.path(tempdir(), "capsim_auto_out")
  unlink(out, recursive = TRUE)
  write_lasco(a$r, out)
  expect_identical(caller_params(file.path(out, "params.yaml"))$phase_span, "auto")
  expect_identical(read_lasco(out)$feature_info$phase_span$chroms, pa$chroms)
  cc = a$r$cells$cell[1:12]
  ta = cell_tracks(f, a$r, cells = cc)
  expect_identical(attr(ta, "phase_span"), 1e5)
  expect_identical(ta$baf, cell_tracks(f, a$r, cells = cc, phase_span = 1e5)$baf)
})

test_that("phase_span auto on block phasing: exactly the run without a cap", {
  fc = ps_features_capped()
  expect_true(all(fc$phasing_chrom$regime == "block"))
  expect_null(resolve_phase_span("auto", "tumour", fc))
  a = ps_run_pre()                                            # the default parameters: "auto"
  p = ps_params(NULL); p$allow_null_share = FALSE             # the capped features select normal cells: no opt-in needed
  b = ps_cached("run_pre_null", function() ps_call(fc, p))
  expect_identical(a$r$params$phase_span, "auto")
  skip_keys = c("run", "notes", "params")
  expect_identical(setdiff(names(a$r), skip_keys), setdiff(names(b$r), skip_keys))
  for (k in setdiff(names(a$r), skip_keys)) expect_identical(ps_plain(a$r[[k]]), ps_plain(b$r[[k]]), info = k)
  expect_identical(ps_notes(a$r), ps_notes(b$r))
  expect_identical(a$r$params[names(a$r$params) != "phase_span"], b$r$params[names(b$r$params) != "phase_span"])
  expect_identical(a$w, b$w)
  expect_false(any(grepl("phase_span|phase sets capped", a$r$notes)))
  expect_false("phase_span" %in% names(a$r$feature_info))
})

test_that("phase_span auto on mixed phasing caps the chromosome-scale chromosomes only; features without phasing_chrom", {
  f = ps_features()
  at = f$atoms
  # chr2 rewritten into 200 kb read-backed blocks, the other chromosomes keep their one phase set
  v = copy(f$votes)[, ps := as.numeric(ps)]
  st = at$start[match(v$atom, at$atom)]
  on2 = at$chrom[match(v$atom, at$atom)] == "chr2"
  v[on2, ps := floor(st[on2] / 2e5) * 2e5 + 1]
  setorderv(v, c("cell", "atom", "ps"))
  on2 = at$chrom[match(v$atom, at$atom)] == "chr2"
  fm = f
  fm$votes = v
  fm$phasing_chrom = phasing_by_chrom(v, at)
  expect_identical(fm$phasing_chrom[chrom == "chr2", regime], "block")
  expect_true(all(fm$phasing_chrom[chrom != "chr2", regime] == "chromosome"))
  cap = resolve_phase_span("auto", "tumour", fm)
  expect_identical(cap[c("span", "chroms", "requested", "all")],
                   list(span = 1e5, chroms = setdiff(fm$phasing_chrom$chrom, "chr2"), requested = "auto", all = FALSE))
  g = ps_caught(features = fm, params = ps_params("auto"))
  expect_identical(ps_plain(g$votes), ps_plain(cap_phase_span(v, at, 1e5, chroms = cap$chroms)))
  g2 = at$chrom[match(g$votes$atom, at$atom)] == "chr2"
  expect_identical(ps_plain(g$votes[g2]), ps_plain(v[on2]))                    # chr2: its blocks as they were
  expect_true(all(g$votes$ps[!g2] >= 2^46))                                     # the others: capped
  # features of an earlier version without phasing_chrom: computed from the votes, the same cap
  fo = fm
  fo$phasing_chrom = NULL
  expect_identical(resolve_phase_span("auto", "tumour", fo), cap)
  go = ps_caught(features = fo, params = ps_params("auto"))
  expect_identical(ps_plain(go$votes), ps_plain(g$votes))
  expect_identical(ps_plain(go$long), ps_plain(g$long))
})

test_that("phase_span off, NULL and Inf: no cap; normal mode, missing or empty votes: no cap either", {
  f = ps_features()
  for (s in list("off", NULL, Inf)) {
    g = ps_caught(features = f, params = ps_params(s))
    expect_identical(ps_plain(g$votes), ps_plain(f$votes))
    expect_identical(ps_plain(g$long), ps_plain(f$long))
    expect_identical(g$phasing, f$phasing)
    expect_null(resolve_phase_span(s, "tumour", f))
  }
  for (s in list("auto", "off", NULL, Inf, 1e5)) expect_null(resolve_phase_span(s, "normal", f))
  expect_identical(resolve_phase_span(2e5, "tumour", f), list(span = 2e5, chroms = NULL, requested = 2e5, all = TRUE))
  fv = f
  fv$votes = NULL
  expect_null(resolve_phase_span("auto", "tumour", fv))
  expect_null(resolve_phase_span(1e5, "tumour", fv))
  fe = f
  fe$votes = f$votes[0]
  fe$phasing_chrom = NULL
  expect_null(resolve_phase_span("auto", "tumour", fe))
})

test_that("phase_span: auto / off from yaml, overrides and command-line strings; invalid values stop; params.yaml reads back", {
  tf = tempfile(fileext = ".yaml")
  yv = list("auto" = "auto", "\"auto\"" = "auto", "off" = "off", "\"off\"" = "off", "false" = "off", "\"Off\"" = "off",
            "100000" = 1e5, "\"100000\"" = 1e5, "\"1e5\"" = 1e5, ".inf" = Inf, "null" = "auto", "\"\"" = "auto")
  for (k in names(yv)) {
    writeLines(paste("phase_span:", k), tf)
    expect_identical(caller_params(tf)$phase_span, yv[[k]], info = k)
    if (k != ".inf")                                            # the fallback parser (without the yaml package)
      expect_identical(coerce_phase_span(parse_simple_yaml(readLines(tf))$phase_span) %||% "auto", yv[[k]], info = k)
  }
  ov = list(list("auto", "auto"), list(" Auto ", "auto"), list("off", "off"), list("OFF", "off"), list(FALSE, "off"),
            list("100000", 1e5), list("1e5", 1e5), list(1e5, 1e5), list(100000L, 1e5), list("Inf", Inf), list(Inf, Inf))
  for (o in ov) expect_identical(caller_params(overrides = list(phase_span = o[[1]]))$phase_span, o[[2]], info = format(o[[1]]))
  # other keys keep their coercion: win_f_gain [] stays an empty vector
  writeLines(c("win_f_gain: []", "phase_span: off"), tf)
  p = caller_params(tf)
  expect_identical(p$win_f_gain, numeric())
  expect_identical(p$phase_span, "off")
  # invalid values reach check_params(), which stops naming them
  for (bad in list("abc", "on", TRUE, "", "-1", "0")) {
    v = caller_params(overrides = list(phase_span = bad))$phase_span
    if (identical(bad, "")) { expect_identical(v, "auto"); next }             # an empty string keeps the default
    expect_error(check_params(ps_params(v), "call_scn"), "params\\$phase_span must be NULL \\(off\\) or one number > 0, \"auto\"",
                 info = format(bad))
  }
  writeLines("phase_span: []", tf)
  expect_error(check_params(caller_params(tf), "call_scn"), "params\\$phase_span must be")
  expect_error(call_scn(tempdir(), "tumour", params = ps_params("Auto"), verbose = FALSE), "params\\$phase_span must be")
  for (ok in list("auto", "off", NULL, Inf, 1e5)) expect_silent(check_params(ps_params(ok)))
  # params.yaml of a run reads back as the run's value; NULL (no cap) as "off", not as the default
  rt = list(list("auto", "auto"), list("off", "off"), list(NULL, "off"), list(Inf, Inf), list(1e5, 1e5))
  for (o in rt) {
    writeLines(params_yaml_lines(list(params = ps_params(o[[1]]))), tf)
    expect_identical(caller_params(tf)$phase_span, o[[2]], info = format(o[[1]]))
  }
})

test_that("call_scn.R takes --phase-span auto / off", {
  script = system.file("scripts", "call_scn.R", package = "lasco")
  rs = file.path(R.home("bin"), "Rscript")
  out = suppressWarnings(system2(rs, c(script, "--help"), stdout = TRUE, stderr = TRUE))
  expect_true(any(grepl("--phase-span <bp>|auto|off", out, fixed = TRUE)))
  skip_if_not(testthat::is_checking() || isTRUE(as.logical(Sys.getenv("LASCO_TEST_CLI", "FALSE"))))
  log = suppressWarnings(system2(rs, c(script, "--dir", tempdir(), "--out", tempdir(), "--phase-span", "maybe"),
                                 stdout = TRUE, stderr = TRUE))
  expect_false(is.null(attr(log, "status")))
  expect_true(any(grepl("--phase-span must be a number > 0 (bp; Inf = no cap), auto or off, got 'maybe'", log, fixed = TRUE)))
})

test_that("cell_tracks follows the chromosomes of an automatic cap; a number given caps every chromosome", {
  f = ps_features()
  a = ps_run_cap()$r
  r1 = a
  r1$feature_info$phase_span$chroms = "chr1"
  cc = a$cells$cell[1:12]
  t1 = cell_tracks(f, r1, cells = cc)
  ta = cell_tracks(f, a, cells = cc)
  t0 = cell_tracks(f, a, cells = cc, phase_span = Inf)
  expect_identical(ps_plain(t1$baf[chrom == "chr1"]), ps_plain(ta$baf[chrom == "chr1"]))
  expect_identical(ps_plain(t1$baf[chrom != "chr1"]), ps_plain(t0$baf[chrom != "chr1"]))
  expect_false(isTRUE(all.equal(t1$baf, ta$baf)))
  expect_identical(cell_tracks(f, r1, cells = cc, phase_span = ps_span)$baf, ta$baf)
})
