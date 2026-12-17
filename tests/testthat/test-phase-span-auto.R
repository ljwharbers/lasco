# test-phase-span-auto.R: phase_span "auto" (the default): the cap on chromosome-scale, block and mixed phasing,
# off / NULL / Inf, yaml and command-line values, cell_tracks(). Fixtures: helper-phase-span.R.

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
  b = ps_cached("run_pre_null", function() ps_call(fc, ps_params(NULL)))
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

# the cached simulation and runs serve this file only: free them for the next test file of this process
rm(list = ls(ps_cache), envir = ps_cache)
