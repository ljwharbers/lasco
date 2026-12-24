# test-robust-tumour.R: the tumour mode (R/clones_*.R) and the simulator on degenerate inputs: a sample too small for
# any clone to keep min_size confident members, no cell confidently in a trunk, run notes on clone fits at a bound of
# their grid, a cell without a fragment count in the within-trunk discovery, a clone without fit parameters in
# assign_cells(), a one-bin simulation, the checkpoint written through a temporary file, and the confirmation's
# matched-null invariant. Small simulations of sim_tum2's clones and events (helper-caller.R), cached in this file.

robust_cache = new.env()
robust_cached = function(name, build) {
  if (is.null(robust_cache[[name]])) robust_cache[[name]] = build()
  robust_cache[[name]]
}
# sim_tum2's cell types and events on `n` cells
robust_sim = function(n) robust_cached(paste0("sim_", n), function() simulate_scn(
  n_cells = n, sex = "male", cell_types = c(normal = 0.3, cloneA = 0.35, cloneB = 0.35),
  depth = c(meanlog = log(8000), sdlog = 0.35), events = sim_tum2_events(),
  multiplet_rate = 0.05, phase_block_mean = 2e5, block_flip_prob = 0.5, seed = 1))
robust_input = function(n) robust_cached(paste0("input_", n), function() suppressWarnings(suppressMessages(clone_sim_input(robust_sim(n)))))

# ---- no clone keeps min_size confident members ------------------------------------------------------------------------

test_that("caller_tumour stops with a clear message when no clone keeps min_size confident members for the next round", {
  # 30 cells: one tumour clone and the normal clone, each with fewer than min_size (20) confident members after round 1
  inp = robust_input(30)
  expect_error(caller_tumour(inp, verbose = FALSE),
               "no clone has opts\\$min_size \\(20\\) confident members to start round 2.*of 30 cells.*member_post")
  # the message follows the options
  expect_error(caller_tumour(inp, opts = list(min_size = 25, member_post = 0.8), verbose = FALSE),
               "opts\\$min_size \\(25\\).*opts\\$member_post 0\\.8")
})

test_that("caller_tumour without members after its last round completes as before, with a run note", {
  # one EM round: the empty member set is not used for another round; the run ends as it did, and says why the clones
  # have no members
  r = caller_tumour(robust_input(30), opts = list(em_rounds = 1), verbose = FALSE)
  expect_true(all(is.na(r$clones$n_members)))
  expect_true(any(grepl("dropped small clone", r$notes)))
  expect_true(any(grepl("no clone keeps opts\\$min_size \\(20\\) confident members after the last round", r$notes)))
})

test_that("clone_profiles stops with a clear message on an empty member set", {
  inp = robust_input(30)
  ci = clone_input(inp)
  empty = data.table(cell = character(), clone = character())
  expect_error(clone_profiles(ci$win, ci$votes, ci$atoms, empty, cells = ci$cells$cell, rho = ci$rho),
               "clone_profiles: no clone has a cell")
  # cells that are not columns of the window depth: the same
  expect_error(clone_profiles(ci$win, ci$votes, ci$atoms, data.table(cell = c("x1", "x2"), clone = "K1"), cells = ci$cells$cell,
                              rho = ci$rho), "clone_profiles: no clone has a cell")
  # one clone: a profile
  p = clone_profiles(ci$win, ci$votes, ci$atoms, data.table(cell = ci$cells$cell[1:5], clone = "K1"), cells = ci$cells$cell, rho = ci$rho)
  expect_identical(unique(p$clone), "K1")
})

# ---- no cell confidently in a trunk ----------------------------------------------------------------------------------

test_that("caller_tumour stops with a clear message when no cell reaches trunk_post after the global round", {
  real = assign_cells
  local_mocked_bindings(assign_cells = function(...) {
    a = real(...)
    if ("p_trunk" %in% names(a)) a[, p_trunk := 0.5]
    a
  })
  expect_error(caller_tumour(robust_input(30), verbose = FALSE),
               "no cell reaches opts\\$trunk_post \\(0\\.9\\) after the global round.*30 cells.*highest trunk posterior 0\\.5")
})

# ---- run notes on fits at a bound of their grid ----------------------------------------------------------------------

test_that("rho_ceiling_note and baseline_bound_note name the clones at a bound of their grid, never N0", {
  rn = lasco:::rho_ceiling_note
  par = data.table(clone = c("C1", "C2", "N0"), c = 0.9, a = 0.9, rho = c(0.03, 0.01, 0.03), base = c(2, 5, 2))
  expect_match(rn(par, 0.03), "^clone allelic overdispersion at the top of its grid \\(rho = 0\\.03\\): C1;")
  expect_false(grepl("N0|C2", rn(par, 0.03)))
  expect_length(rn(par, 0.1), 0)
  expect_length(rn(par, NULL), 0)
  expect_length(rn(par[, .(clone, c)], 0.03), 0)
  bn = lasco:::baseline_bound_note
  expect_match(bn(par, c(1.5, 5)), "^clone baseline at the edge of the candidate baselines \\(1\\.5 to 5\\): C2 \\(baseline 5\\);")
  expect_match(bn(data.table(clone = c("C1", "C3"), base = c(1.5, 5.25)), c(1.5, 5)), "C1 \\(baseline 1\\.5\\), C3 \\(baseline 5\\.25\\)")
  expect_length(bn(par[clone != "C2"], c(1.5, 5)), 0)
  expect_length(bn(par[, .(clone, c)], c(1.5, 5)), 0)                  # no base column (a fixed ploidy)
  # neither wording matches the notes the clone tests count
  for (x in c(rn(par, 0.03), bn(par, c(1.5, 5)))) {
    expect_false(grepl("lower bound of its grid", x))
    expect_false(grepl("^clone baselines", x))
  }
})

# a run on 80 cells with every fitted clone's rho at the top of the grid (a mocked fit), cached. The same run takes the
# whole-table matched-null fallback of the per-cell confirmation (matched_null_confirm() mocked to return NULL, as it
# does when no hypothesis has null rows; believed unreachable otherwise): `fallback_calls` counts the mocked calls
robust_rho_run = function() robust_cached("rho_run", function() {
  real = fit_states_opts
  n_mnc = 0L
  local_mocked_bindings(fit_states_opts = function(...) {
    f = real(...)
    f$par[, rho := max(eval(formals(fit_clone_states)$rho))]
    f
  }, matched_null_confirm = function(...) { n_mnc <<- n_mnc + 1L; NULL })
  r = caller_tumour(robust_input(80), verbose = FALSE)
  attr(r, "fallback_calls") = n_mnc
  r
})

test_that("caller_tumour notes clones whose rho is at the top of its grid; clean data has no grid-bound note", {
  r = robust_rho_run()
  nt = grep("^clone allelic overdispersion at the top of its grid", r$notes, value = TRUE)
  expect_length(nt, 1)
  k = r$clones[clone != "N0" & doublet == FALSE, clone]
  expect_gt(length(k), 0)
  for (k_ in k) expect_match(nt, paste0(k_, "[,;]"))
  expect_false(grepl("N0", nt))
  # the same clones fitted at the diploid baseline: no baseline note
  expect_false(any(grepl("edge of the candidate baselines", r$notes)))
})

# ---- smaller degenerate cases ----------------------------------------------------------------------------------------

test_that("discover_within: a trunk cell without a fragment count is not a discovery cell (no NA cell name)", {
  inp = robust_input(80)
  ci = clone_input(inp)
  vs = split_votes(ci$votes, 0.5, 1)
  cd = contrast_data(ci$features, vs$test, ci$atoms, ci$regions, ci$cells$cell, clone_defaults()$classes, ci$allelic_chroms)
  o = clone_defaults(); o$min_size = 5
  tc = ci$cells$cell
  nf = stats::setNames(as.numeric(ci$cells$n_frag), tc)
  nf_na = nf; nf_na[tc[3]] = NA
  d1 = discover_within(ci, tc, vs$disc, ci$features, cd, nf_na, o, 1)
  expect_false(anyNA(names(d1$clones)))
  expect_false(tc[3] %in% names(d1$clones))
  # a trunk cell missing from n_frag altogether: the same
  d2 = discover_within(ci, tc, vs$disc, ci$features, cd, nf[-3], o, 1)
  expect_false(anyNA(names(d2$clones)))
  expect_false(tc[3] %in% names(d2$clones))
  expect_identical(d2, d1)
})

test_that("assign_cells stops with a clear message when a clone has no row in par", {
  r = robust_rho_run()
  ci = clone_input(robust_input(80))
  pieces = segment_pieces(r$segments, ci$regions)
  fp = list(features = region_features(ci, pieces), pieces = pieces, votes = ci$votes, atoms = ci$atoms, cells = ci$cells$cell)
  mem = r$assignments[confident == TRUE, .(cell, clone)]
  par = r$null_fit$clones$par
  k = setdiff(unique(mem$clone), "N0")[1]
  expect_error(assign_cells(fp, mem, r$segments, ci$tpar, ci$rho, par = par[clone != k]),
               paste0("assign_cells: `par` has no row for clone\\(s\\) ", k))
  # N0 needs no row (its parameters are filled in)
  expect_no_error(assign_cells(fp, mem, r$segments, ci$tpar, ci$rho, par = par[clone != "N0"]))
})

test_that("simulate_scn with a one-bin genome", {
  s = simulate_scn(n_cells = 12, genome = sim_genome(c(chr1 = 1e5)), events = NULL, cell_types = c(normal = 1),
                   multiplet_rate = 0.2)
  expect_identical(dim(s$truth$cn), c(1L, 12L))
  expect_identical(dim(s$truth$cnA), c(1L, 12L))
  expect_identical(colnames(s$truth$cn), s$scn$cells$cell)
  expect_equal(nrow(s$scn$bins), 1)
  expect_true(all(s$truth$cn == 2 * s$truth$cells$n_nuclei))
})

# ---- file safety and the confirmation invariant ----------------------------------------------------------------------

test_that("save_rds_atomic writes through a temporary file: an interrupted write leaves no file and no temporary file", {
  sa = lasco:::save_rds_atomic
  d = tempfile("ck_"); dir.create(d); on.exit(unlink(d, recursive = TRUE), add = TRUE)
  ck = file.path(d, "ck.rds")
  sa(list(a = 1), ck)
  expect_identical(readRDS(ck), list(a = 1))
  expect_identical(list.files(d, all.files = TRUE, no.. = TRUE), "ck.rds")
  # a write that fails half-way: the previous file is untouched, no partial file is left
  bad = function(object, file) { writeBin(as.raw(1:10), file); stop("interrupted") }
  expect_error(sa(list(a = 2), ck, write = bad), "interrupted")
  expect_identical(readRDS(ck), list(a = 1))
  expect_identical(list.files(d, all.files = TRUE, no.. = TRUE), "ck.rds")
  # ... and with no previous file, none
  ck2 = file.path(d, "ck2.rds")
  expect_error(sa(list(a = 2), ck2, write = bad), "interrupted")
  expect_false(file.exists(ck2))
  expect_identical(list.files(d, all.files = TRUE, no.. = TRUE), "ck.rds")
})

test_that("caller_tumour: the whole-table matched-null fallback (no hypothesis with null rows) completes the confirmation", {
  # the run of robust_rho_run() with matched_null_confirm() returning NULL: b_matched_null() thresholds every
  # hypothesis, the held-out rates and the null-row notes are filled
  r = robust_rho_run()
  expect_equal(attr(r, "fallback_calls"), 1L)
  cc = r$calls[level == "cell"]
  expect_gt(nrow(cc), 0)
  expect_false(anyNA(cc$thr))
  expect_true(all(c("hyp", "pooled_fallback") %in% names(r$thresholds)))
  nc = r$null_fit$confirm_null
  expect_true(all(c("pool", "control", "all") %in% nc$kind))
  expect_true(any(grepl("per-cell confirmation: the scorer .*matched null", r$notes)))
  expect_true(any(grepl("^per-cell confirmation: .* hypotheses have fewer than", r$notes)))
})

# ---- guard of the depth re-pass ---------------------------------------------------------------------------------------

test_that("repass_check: share of a clone's confident cells turned doublet-like, clones without a confident cell, the guard off", {
  rc = lasco:::repass_check
  b = data.table(cell = paste0("c", 1:100), clone = rep(c("C1", "C2", "N0"), c(50, 25, 25)), confident = TRUE)
  after = function(dbl, clone = b$clone, pair = paste0(clone, "+N0")) data.table(cell = b$cell, clone = clone, doublet_like = b$cell %in% dbl,
    pair = ifelse(b$cell %in% dbl, pair, NA), confident = !b$cell %in% dbl)
  all_k = c("C1", "C2", "N0"); ev = c("C1", "C2")
  expect_false(any(rc(b, after(character()), all_k, ev, ev)$failed))      # no doublet-like cell: every `pair` is NA
  t0 = rc(b, after(paste0("c", 1:25)), all_k, ev, ev)                     # exactly half: not more than half
  expect_identical(t0$clone, all_k)
  expect_equal(t0$share, c(0.5, 0, 0))
  expect_false(any(t0$failed))
  t1 = rc(b, after(paste0("c", 1:26)), all_k, ev, ev)
  expect_identical(t1[failed == TRUE, clone], "C1")
  expect_false(any(rc(b, after(paste0("c", 1:50)), all_k, ev, ev, max_doublet = 1)$failed))       # guard off
  expect_false(any(rc(b, after(paste0("c", 1:50)), all_k, ev, ev, min_size = 60)$failed))         # small clones do not count
  # a clone dissolved by the re-pass while another one with events stays is no failure; one still fitted without cells is
  moved = after(character(), clone = ifelse(b$clone == "C2", "C1", b$clone))
  expect_false(any(rc(b, moved, c("C1", "N0"), "C1", ev)$failed))
  expect_identical(rc(b, moved, all_k, ev, ev)[failed == TRUE, clone], "C2")
  # a clone of doublets: its cells are explained by two other clones, not by itself and another one. No failure, whether
  # the clone is still fitted or not; the same cells explained with their own clone are one
  d2 = b[clone == "C2", cell]
  t2 = rc(b, after(d2, pair = "C1+N0"), all_k, ev, ev)
  expect_equal(t2[clone == "C2", c(n_doublet, n_other, share, n_after)], c(0, 25, 0, 0))
  expect_false(any(t2$failed))
  expect_false(any(rc(b, after(d2, pair = "C1+N0"), c("C1", "N0"), "C1", ev)$failed))
  expect_false(any(rc(b, after(d2[1:20], pair = "C1+N0"), all_k, ev, ev)$failed))
  expect_identical(rc(b, after(d2, pair = "C1+C2"), all_k, ev, ev)[failed == TRUE, clone], "C2")
  # ids that contain each other are different clones
  b10 = copy(b)[clone == "C2", clone := "C10"]
  expect_false(any(rc(b10, after(d2, clone = b10$clone, pair = "C1+N0"), c("C1", "C10", "N0"), c("C1", "C10"), c("C1", "C10"))$failed))
  # no clone with events left: every one of them failed
  expect_identical(rc(b, after(character(), clone = rep("N0", 100)), "N0", character(), ev)[failed == TRUE, clone], c("C1", "C2"))
})

test_that("caller_tumour rejects a re-pass that turns a clone doublet-like: warning, run note, the state of the round before", {
  inp = robust_input(80)
  o = list(min_ref = 10)
  real = assign_cells
  n_calls = 0L; at = Inf
  local_mocked_bindings(assign_cells = function(...) {
    n_calls <<- n_calls + 1L
    a = real(...)
    if (n_calls >= at) {
      k = a[clone != "N0", .N, by = clone][order(-N, clone)]$clone[1]
      a[clone == k, `:=`(doublet_like = TRUE, pair = paste0(k, "+N0"), assigned = FALSE, confident = FALSE)]
    }
    a
  })
  off = caller_tumour(inp, opts = c(o, repass = FALSE), verbose = FALSE)
  at = n_calls + 1L                                                      # the re-pass is the next assignment of the same run
  n_calls = 0L
  w = character()
  run = function(...) withCallingHandlers(caller_tumour(inp, opts = c(o, list(...)), verbose = FALSE),
                                          warning = function(cnd) { w <<- c(w, conditionMessage(cnd)); invokeRestart("muffleWarning") })
  r = run()
  expect_identical(n_calls, at)                                          # the re-pass ran
  expect_length(grep("REJECTED", w), 1)
  nt = grep("^depth re-pass relative to the clean pool REJECTED", r$notes, value = TRUE)
  expect_length(nt, 1)
  tab = r$null_fit$clones$repass$table
  bad = tab[failed == TRUE]
  expect_identical(nrow(bad), 1L)
  expect_match(nt, sprintf("%d of %d confident cells of %s", bad$n_doublet, bad$n_confident, bad$clone), fixed = TRUE)
  expect_false(r$null_fit$clones$repass$kept)
  for (nm in c("clones", "assignments", "segments", "profiles", "calls", "events", "thresholds")) expect_identical(r[[nm]], off[[nm]], info = nm)
  expect_gt(r$clones[clone == bad$clone, n_members], 0)
  # guard off: the re-pass stays, the clone has events but no members, and the run says so
  n_calls = 0L; w = character()
  r1 = run(repass_max_doublet = 1)
  expect_true(r1$null_fit$clones$repass$kept)
  expect_false(any(grepl("REJECTED", r1$notes)))
  expect_true(is.na(r1$clones[clone == bad$clone, n_members]))
  expect_true(any(r1$segments[clone == bad$clone, label] != "neutral"))
  expect_length(grep(paste0("^clone\\(s\\) without members but with events: ", bad$clone, " \\(0 confident cells\\)"), r1$notes), 1)
  expect_length(grep("without members but with events", w), 1)
})

test_that("caller_tumour keeps a re-pass that explains the cells of one clone as doublets of two others", {
  inp = robust_input(80)
  o = list(min_ref = 10)
  real = assign_cells
  n_calls = 0L; at = Inf; dc = NULL; left = 0L
  local_mocked_bindings(assign_cells = function(...) {
    n_calls <<- n_calls + 1L
    a = real(...)
    if (n_calls >= at) {
      k = a[clone != "N0", .N, by = clone][order(-N, clone)]$clone
      dc <<- k[2]
      i = a[, which(clone == k[2] & confident)]
      if (left > 0) i = i[-seq_len(left)]                                # a few cells stay confident: fewer than min_size
      a[i, `:=`(doublet_like = TRUE, pair = paste0(k[1], "+N0"), assigned = FALSE, confident = FALSE)]
    }
    a
  })
  caller_tumour(inp, opts = c(o, repass = FALSE), verbose = FALSE)
  at = n_calls + 1L
  for (left in c(0L, 3L)) {
    n_calls = 0L; w = character()
    r = withCallingHandlers(caller_tumour(inp, opts = o, verbose = FALSE),
                            warning = function(cnd) { w <<- c(w, conditionMessage(cnd)); invokeRestart("muffleWarning") })
    rp = r$null_fit$clones$repass
    expect_true(rp$kept)
    expect_gt(rp$table[clone == dc, n_other], rp$table[clone == dc, n_confident] / 2)
    expect_false(any(grepl("REJECTED", c(w, r$notes))))
    # the note on such a clone gives its confident cells: too few of them is not none
    expect_length(grep(sprintf("^clone\\(s\\) without members but with events: %s \\(%d confident cells\\)", dc, left), r$notes), 1)
  }
})

test_that("caller_tumour: an ordinary re-pass is kept, with its counts and without a warning", {
  r = expect_no_warning(caller_tumour(robust_input(80), opts = list(min_ref = 10), verbose = FALSE))
  rp = r$null_fit$clones$repass
  expect_true(rp$kept)
  expect_true(all(rp$table$share <= 0.25))
  expect_false(any(grepl("REJECTED|without members but with events|^the global round leaves", r$notes)))
  expect_error(caller_tumour(robust_input(80), opts = list(repass_max_doublet = -1), verbose = FALSE), "repass_max_doublet")
})

test_that("caller_tumour names a trunk that the global round turned doublet-like", {
  real = assign_cells
  n_calls = 0L; lost = NULL
  local_mocked_bindings(assign_cells = function(...) {
    n_calls <<- n_calls + 1L
    a = real(...)
    if (n_calls == 1L) {
      lost <<- a[trunk != "TN", .N, by = trunk][order(-N, trunk)]$trunk[1]
      a[trunk == lost, `:=`(doublet_like = TRUE, assigned = FALSE, confident = FALSE)]
    }
    a
  })
  w = character()
  r = withCallingHandlers(caller_tumour(robust_input(80), verbose = FALSE),
                          warning = function(cnd) { w <<- c(w, conditionMessage(cnd)); invokeRestart("muffleWarning") })
  expect_length(grep(sprintf("^the global round leaves trunk %s with 0 of", lost), r$notes), 1)
  expect_length(grep("the global round leaves trunk", w), 1)
})
