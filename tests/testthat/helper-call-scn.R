# helper-call-scn.R: fixtures of the call_scn() test files (test-call-scn*.R): simulations written in the extraction
# layout, call_scn() with its warnings collected, and call_scn() on sim_norm_f in normal mode and its features. Built
# on first use and cached in call_cache, which each of these test files empties at its end, as the one file did.

# centromere table of sim_genome(): p = [0, 0.4 x length)
cs_centromeres = function(bins) {
  cs = bins[, .(len = max(end)), by = chrom]
  cs[, .(chrom, cstart = 1, cen_left = 0.4 * len, cen_right = 0.4 * len, cend = len)]
}

call_cache = new.env()
sim_dir = function(name) {
  key = paste0(name, "_dir")
  if (is.null(call_cache[[key]])) {
    d = file.path(tempdir(), paste0("callscn_", name))
    unlink(d, recursive = TRUE)
    invisible(capture.output(suppressMessages(write_sim_dataset(get(name), d))))
    call_cache[[key]] = d
  }
  call_cache[[key]]
}

# call_scn with its warnings collected: list(r, w)
call_w = function(...) {
  w = character()
  r = withCallingHandlers(call_scn(...), warning = function(cnd) { w <<- c(w, conditionMessage(cnd)); invokeRestart("muffleWarning") })
  list(r = r, w = w)
}
norm_result = function() {
  if (is.null(call_cache$norm)) {
    t0 = Sys.time()
    d = sim_dir("sim_norm_f")
    w = character()
    call_cache$norm = withCallingHandlers(
      call_scn(d, "normal", sex = "female", centromeres = cs_centromeres(sim_norm_f$scn$bins), verbose = FALSE),
      warning = function(cnd) { w <<- c(w, conditionMessage(cnd)); invokeRestart("muffleWarning") })
    call_cache$norm_warnings = w
    call_cache$norm_min = as.numeric(difftime(Sys.time(), t0, units = "mins"))
  }
  call_cache$norm
}
# cell_features() of sim_norm_f as call_scn() computes it in norm_result() (normal mode: cell-type depth, the default
# parameters, molecule votes, atoms, windows), for the blocks whose subject is not the feature step; built once and
# handed out as a copy (a run adds data.table indices to the features it is given)
norm_features = function() {
  if (is.null(call_cache$norm_feat))
    call_cache$norm_feat = cell_features(sim_dir("sim_norm_f"), method = "celltype", sex = "female", params = caller_defaults(),
                                         centromeres = cs_centromeres(sim_norm_f$scn$bins), verbose = FALSE)
  copy(call_cache$norm_feat)
}
