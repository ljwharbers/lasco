# helper-phase-span.R: fixtures of test-phase-span*.R: a male tumour simulation with sim_tum2's clones and events
# (helper-caller.R) on one phase set per chromosome (a hybrid phase) whose population phase has a switch error every
# ~2 Mb, written in the extraction layout, its features and tumour-mode runs, cached in ps_cache, which each of these
# test files empties at its end (as when they were one file).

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
ps_params = function(span = ps_span) { p = caller_defaults(); p["phase_span"] = list(span); p }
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
