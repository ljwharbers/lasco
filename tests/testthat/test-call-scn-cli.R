# test-call-scn-cli.R: the command lines inst/scripts/call_scn.R and plot_cells.R, cell selection and metadata,
# malformed event strings, barcodes, params.yaml and write_lasco() / precomputed-feature edge cases. Fixtures:
# helper-call-scn.R.

test_that("inst/scripts/call_scn.R --help exits 0 without data", {
  script = system.file("scripts", "call_scn.R", package = "lasco")
  expect_true(file.exists(script))
  rs = file.path(R.home("bin"), "Rscript")
  out = suppressWarnings(system2(rs, c(script, "--help"), stdout = TRUE, stderr = TRUE))
  expect_null(attr(out, "status"))
  expect_true(any(grepl("--sample", out)))
  expect_true(any(grepl("--null-cells", out)))
  expect_true(any(grepl("--null-check", out)))
  expect_true(any(grepl("--phasing", out)))
})

test_that("call_scn.R runs on --dir / --out alone, without a sample yaml", {
  # the script loads the installed package: run it under R CMD check (or LASCO_TEST_CLI=true after an install)
  skip_if_not(testthat::is_checking() || isTRUE(as.logical(Sys.getenv("LASCO_TEST_CLI", "FALSE"))))
  script = system.file("scripts", "call_scn.R", package = "lasco")
  rs = file.path(R.home("bin"), "Rscript")
  d = sim_dir("sim_norm_f")
  cen = file.path(tempdir(), "cli_centromeres.tsv")
  fwrite(cs_centromeres(sim_norm_f$scn$bins), cen, sep = "\t")
  out = file.path(tempdir(), "callscn_cli")
  unlink(out, recursive = TRUE)
  log = suppressWarnings(system2(rs, c(script, "--dir", d, "--out", out, "--sex", "female", "--centromeres", cen,
                                       "--cores", "1"), stdout = TRUE, stderr = TRUE))
  expect_null(attr(log, "status"))
  expect_true(all(file.exists(file.path(out, c("cells.tsv", "calls.tsv", "params.yaml", "NOTES.md")))))
  expect_false(any(grepl("^\\[1\\] \".*\\.h5ad\"", log)), info = paste(log, collapse = "\n"))   # no autoprinted bins file
  expect_true(paste0("- centromeres: ", normalizePath(cen)) %in% readLines(file.path(out, "NOTES.md")))
  # the same calls as the R API
  api = file.path(tempdir(), "callscn_cli_api")
  write_lasco(norm_result(), api)
  for (f in c("calls.tsv", "cells.tsv", "thresholds.tsv"))
    expect_identical(readLines(file.path(out, f)), readLines(file.path(api, f)), info = f)
  # no --out and no sample yaml: a clear error
  log2 = suppressWarnings(system2(rs, c(script, "--dir", d, "--sex", "female"), stdout = TRUE, stderr = TRUE))
  expect_false(is.null(attr(log2, "status")))
  expect_true(any(grepl("give --out", log2)))
  # without --config the sample yaml comes from LASCO_SAMPLE_CONFIG
  missing_yaml = file.path(tempdir(), "no_such_sample.yaml")
  log3 = suppressWarnings(system2(rs, c(script, "--sample", "s1"), stdout = TRUE, stderr = TRUE,
                                  env = paste0("LASCO_SAMPLE_CONFIG=", missing_yaml)))
  expect_false(is.null(attr(log3, "status")))
  expect_true(any(grepl("sample yaml not found: .*no_such_sample.yaml", log3)))
})

test_that("call_scn: a malformed event string stops before the feature step reads the extraction directory", {
  nodir = file.path(tempdir(), "no_such_extraction")
  for (m in c("normal", "tumour")) {
    expect_error(call_scn(nodir, m, sex = "female", events = c(g20 = "chr20:28e6x-", "chr2"), embedding = FALSE, verbose = FALSE),
                 "call_scn: `events`: parse_region: cannot read region 'chr20:28e6x-'", fixed = TRUE, info = m)
    expect_error(call_scn(nodir, m, sex = "female", events = list(a = "chr2", b = "chr1:-5000"), embedding = FALSE, verbose = FALSE),
                 "cannot read region 'chr1:-5000'", fixed = TRUE, info = m)
  }
  # well-formed strings (scientific notation too) and a table pass the check: the run stops later, on the directory
  for (ev in list(c(g20 = "chr20:28e6-"), data.table(region = "x", chrom = "chr1", start = 5, end = 1))) {
    err = tryCatch(suppressWarnings({call_scn(nodir, "normal", sex = "female", events = ev, embedding = FALSE, verbose = FALSE)
                                     "no error"}), error = conditionMessage)
    expect_match(err, "no bins file", fixed = TRUE)
    expect_match(err, "no_such_extraction", fixed = TRUE)
  }
})

test_that("call_scn.R: a malformed --events region fails before the depth is read and writes nothing", {
  skip_if_not(testthat::is_checking() || isTRUE(as.logical(Sys.getenv("LASCO_TEST_CLI", "FALSE"))))
  script = system.file("scripts", "call_scn.R", package = "lasco")
  rs = file.path(R.home("bin"), "Rscript")
  out = file.path(tempdir(), "callscn_cli_bad_events")
  unlink(out, recursive = TRUE)
  log = suppressWarnings(system2(rs, c(script, "--dir", sim_dir("sim_norm_f"), "--out", out, "--sex", "female",
                                       "--events", shQuote("g20=chr20:28e6-;chr2:5Mb-")), stdout = TRUE, stderr = TRUE))
  expect_false(is.null(attr(log, "status")))
  expect_true(any(grepl("call_scn.R: parse_region: cannot read region 'chr2:5Mb-'", log, fixed = TRUE)), info = paste(log, collapse = "\n"))
  expect_false(any(grepl("cell_features", log, fixed = TRUE)))
  expect_false(dir.exists(out))
})

test_that("make_cell_meta builds the cell metadata from cells_qc and user labels", {
  qc = data.table(cell = c("AAAC-1", "AAAG", "AAAT"), n_clean = c(40000, 25000, 900))
  types = data.table(cell = c("AAAC", "AAAG", "CCCC"), cell_type = c("epi", "immune", "epi"))
  expect_message(m <- make_cell_meta(qc, cell_types = types, flat = c("AAAG"), groups = c(AAAC = "g1")), "not in cells_qc")
  expect_equal(m$cell, c("AAAC", "AAAG", "AAAT"))
  expect_equal(m$qc_pass, c(TRUE, TRUE, FALSE))
  expect_equal(m$cell_type, c("epi", "immune", NA))
  expect_equal(m$flat, c(FALSE, TRUE, FALSE))
  expect_equal(m$group, c("g1", NA, NA))
  # no labels: NA columns; an extraction directory as input
  d = sim_dir("sim_norm_f")
  m2 = make_cell_meta(d)
  expect_equal(nrow(m2), nrow(fread(file.path(d, "cells_qc.tsv"))))
  expect_true(all(is.na(m2$cell_type)) && all(is.na(m2$flat)))
  expect_error(make_cell_meta(), "no cells")
})

test_that("cell selection: the cell QC applies, a cell_meta qc_pass column restricts it further; `cells` bypasses QC", {
  all = paste0("c", 1:6)
  qct = data.table(cell = all, qc_pass = c(TRUE, TRUE, TRUE, FALSE, FALSE, TRUE))
  expect_identical(feature_cells(all, qct)$keep, c("c1", "c2", "c3", "c6"))
  # a cell_meta without qc_pass: its cells that pass the QC (the CLI no longer passes them as `cells`)
  m = data.table(cell = c("c6", "c4", "c2", "x9"))
  s = feature_cells(all, qct, cell_meta = m)
  expect_identical(s$keep, c("c2", "c6"))
  expect_identical(s$how, "QC pass")
  # with qc_pass: a cell must pass both the QC and the table's qc_pass (c4 fails the QC, c2 / c1 the table)
  m2 = data.table(cell = c("c6", "c4", "c2", "c1"), qc_pass = c(TRUE, TRUE, FALSE, NA))
  s2 = feature_cells(all, qct, cell_meta = m2)
  expect_identical(s2$keep, "c6")
  expect_identical(s2$how, "QC pass and cell_meta qc_pass")
  # explicit cells: no QC, in the sample's order
  expect_identical(feature_cells(all, qct, cells = c("c5", "c4", "zz"), cell_meta = m2)$keep, c("c4", "c5"))
})

test_that("cell_features: a cell_meta qc_pass column does not override the `qc` argument", {
  # make_cell_meta() writes qc_pass with its own QC arguments; a stricter `qc` of the run still applies
  d = sim_dir("sim_norm_f")
  m = make_cell_meta(d)
  expect_true("qc_pass" %in% names(m))
  qc = list(min_frag = 20000)
  qct = do.call(cell_qc, c(list(read_sample_depth(d)), qc))
  want = intersect(qct[qc_pass == TRUE, cell], m[qc_pass %in% TRUE, cell])
  expect_lt(length(want), sum(m$qc_pass))                            # the stricter QC removes cells
  f = suppressWarnings(cell_features(d, cell_meta = m, sex = "female", centromeres = cs_centromeres(sim_norm_f$scn$bins),
                                     qc = qc, classes = c("arm", "chrom")))
  expect_setequal(f$cells$cell, want)
})

test_that("cell_features: the sample's sex from a cells table must be one sex", {
  s = sim_norm_f
  s$scn$cells = copy(s$scn$cells)[, sex := rep(c("F", "male"), length.out = .N)]
  d = file.path(tempdir(), "mixed_sex")
  unlink(d, recursive = TRUE)
  invisible(capture.output(suppressMessages(write_sim_dataset(s, d))))
  expect_error(cell_features(d, centromeres = cs_centromeres(s$scn$bins), classes = c("arm", "chrom")),
               "cell_features: the cells' `sex` column mixes both sexes")
  # spellings normalised, missing / empty values ignored
  expect_identical(cells_sex(c("F", NA, "female", " ")), "female")
  expect_identical(cells_sex(c(NA, "M")), "male")
  expect_identical(cells_sex(c(NA, NA)), NA_character_)
  expect_error(cells_sex(c("m", "Female")), "mixes both sexes")
  expect_error(cells_sex(c("m", "x")), "`sex` must be")
})

test_that("call_scn.R --cell-meta without qc_pass applies the cell QC (as the R API does)", {
  skip_if_not(testthat::is_checking() || isTRUE(as.logical(Sys.getenv("LASCO_TEST_CLI", "FALSE"))))
  script = system.file("scripts", "call_scn.R", package = "lasco")
  rs = file.path(R.home("bin"), "Rscript")
  d = sim_dir("sim_norm_f")
  all_cells = fread(file.path(d, "cells_qc.tsv"))$cell
  api = norm_result()$cells$cell                                     # QC-pass cells
  expect_gt(length(setdiff(all_cells, api)), 0)                     # some cells of the simulation fail the QC
  cm = file.path(tempdir(), "cli_meta_noqc.tsv")
  fwrite(data.table(cell = all_cells), cm, sep = "\t")
  cen = file.path(tempdir(), "cli_centromeres.tsv")
  fwrite(cs_centromeres(sim_norm_f$scn$bins), cen, sep = "\t")
  out = file.path(tempdir(), "callscn_cli_qc_out")
  unlink(out, recursive = TRUE)
  log = suppressWarnings(system2(rs, c(script, "--dir", d, "--out", out, "--sex", "female", "--centromeres", cen,
                                       "--cell-meta", cm, "--no-embedding", "--cores", "1"), stdout = TRUE, stderr = TRUE))
  expect_null(attr(log, "status"))
  expect_setequal(fread(file.path(out, "cells.tsv"))$cell, api)
})

test_that("params.yaml round-trips empty vectors and strings with backslashes / quotes", {
  p = caller_defaults()
  p$tabix = "C:\\tools\\tabix \"v2\""
  p$tumour = clone_defaults()
  p$tumour$allelic_exclude = character()
  p$tumour$checkpoint = "ck\\run\t1.rds"
  p$normal = normal_arg_defaults()
  tf = tempfile(fileext = ".yaml")
  writeLines(c("# lasco caller parameters", yaml_lines(p)), tf)
  r = caller_params(tf)
  expect_identical(r$tumour$allelic_exclude, character())             # not the default chrX, chrY
  expect_identical(r$tabix, p$tabix)
  expect_identical(r$tumour$checkpoint, p$tumour$checkpoint)
  expect_equal(r, p)
  # a null keeps the default, an empty list is empty
  writeLines(c("tumour:", "  allelic_exclude: null", "  mix_w: []"), tf)
  r2 = caller_params(tf)
  expect_identical(r2$tumour$allelic_exclude, c("chrX", "chrY"))
  expect_identical(r2$tumour$mix_w, numeric())
})

test_that("headerless one-column barcode files keep their first barcode (make_cell_meta, cli_cells, call_scn)", {
  f = tempfile(); writeLines(c("AAAC-1", "AAAG", "AAAT"), f)
  fh = tempfile(); writeLines(c("cell", "AAAC", "AAAT"), fh)
  expect_identical(cli_cells(f, c("AAAC-1", "AAAG", "AAAT", "CCCC")), c("AAAC-1", "AAAG", "AAAT"))
  expect_identical(cli_cells(fh, c("AAAC", "AAAG", "AAAT")), c("AAAC", "AAAT"))
  m = make_cell_meta(data.table(cell = c("AAAC", "AAAG", "AAAT"), n_clean = 1e4), flat = f)
  expect_identical(m$flat, c(TRUE, TRUE, TRUE))
  expect_identical(make_cell_meta(data.table(cell = c("AAAC", "AAAG", "AAAT"), n_clean = 1e4), flat = fh)$flat, c(TRUE, FALSE, TRUE))
  expect_identical(as_cell_vector(f), c("AAAC-1", "AAAG", "AAAT"))
  expect_identical(multiplet_table(f)$cell, c("AAAC-1", "AAAG", "AAAT"))
})

test_that("barcodes of every input lose a trailing -1; matched counts in the notes; a warning when none match", {
  rg = fake_regions(tiles = c("20Mb" = 2e7))
  ff = fake_features(120, rg, seed = 9)
  ids = unique(ff$cell)
  fe = list(long = ff, regions = rg, cells = unique(ff[, .(cell, stratum, n_frag)]))
  run = function(...) call_scn(tempdir(), "normal", features = fe, embedding = FALSE, verbose = FALSE, keep_scores = FALSE,
                               caller_args = list(n_draws = 500), ...)
  r = run(null_cells = paste0(ids[1:100], "-1"), multiplets = c("cell_0101-1", "nope"))
  expect_setequal(r$cells[null_cell == TRUE, cell], ids[1:100])
  expect_true(r$cells[cell == "cell_0101", multiplet])
  expect_true(any(grepl("null_cells: 100 given, 100 matched", r$notes)))
  expect_true(any(grepl("multiplets: 2 given, 1 matched", r$notes)))
  expect_warning(run(multiplets = "AAAC-1"), "none of the 1 multiplets barcodes")
  expect_identical(cli_cells({ f = tempfile(); writeLines(c("cell_0002-1", "cell_0003"), f); f }, ids[1:4]), ids[2:3])
})

test_that("write_lasco clears the files of a previous result and nothing else", {
  rg = fake_regions(tiles = c("20Mb" = 2e7))
  ff = fake_features(100, rg, seed = 10)
  fe = list(long = ff, regions = rg, cells = unique(ff[, .(cell, stratum, n_frag)]))
  res = call_scn(tempdir(), "normal", features = fe, embedding = FALSE, verbose = FALSE, caller_args = list(n_draws = 500))
  out = file.path(tempdir(), "write_clear")
  unlink(out, recursive = TRUE); dir.create(out)
  # null_selection_check.tsv: of an earlier run with null_check = TRUE; this result has no null check
  stale = c("clones.tsv", "assignments.tsv", "scores.tsv.gz", "reference_pool.txt", "null_selection_check.tsv")
  for (f in c(stale, "my_notes.txt")) writeLines("old", file.path(out, f))
  dir.create(file.path(out, "plots"))
  expect_null(res$null_check)
  files = write_lasco(res, out)
  expect_false(any(file.exists(file.path(out, stale))))
  expect_true("expected_false.tsv" %in% basename(files))
  expect_true(file.exists(file.path(out, "my_notes.txt")))                 # not ours: kept
  expect_true(dir.exists(file.path(out, "plots")))
  expect_setequal(list.files(out), c(basename(files), "my_notes.txt", "plots"))
  expect_true(all(basename(files) %in% lasco_output_files()))
})

test_that("write_lasco: rewriting a read-back result into its own directory keeps its scores and features", {
  # result.rds is stored without scores / features, so they cannot be written again from a read-back object
  rg = fake_regions(tiles = c("20Mb" = 2e7))
  ff = fake_features(100, rg, seed = 10)
  fe = list(long = ff, regions = rg, cells = unique(ff[, .(cell, stratum, n_frag)]))
  res = call_scn(tempdir(), "normal", features = fe, embedding = FALSE, verbose = FALSE, caller_args = list(n_draws = 500))
  out = file.path(tempdir(), "write_roundtrip")
  unlink(out, recursive = TRUE)
  write_lasco(res, out, write_scores = TRUE, write_features = TRUE)
  big = file.path(out, c("scores.tsv.gz", "features.tsv.gz"))
  expect_true(all(file.exists(big)))
  md5 = unname(tools::md5sum(big))
  back = read_lasco(out)
  expect_null(back$scores)
  expect_null(back$features)
  write_lasco(back, out, write_scores = TRUE, write_features = TRUE)
  expect_true(all(file.exists(big)))
  expect_identical(unname(tools::md5sum(big)), md5)
  # an object that carries them: written again when asked, cleared as stale when not
  write_lasco(res, out, write_scores = TRUE)
  expect_true(file.exists(big[1]))
  expect_false(file.exists(big[2]))
  write_lasco(res, out)
  expect_false(file.exists(big[1]))
})

test_that("precomputed features: unused feature-step inputs warn", {
  rg = fake_regions(tiles = c("20Mb" = 2e7))
  ff = fake_features(100, rg, seed = 12)
  fe = list(long = ff, regions = rg, cells = unique(ff[, .(cell, stratum, n_frag)]))
  cm = data.table(cell = unique(ff$cell), cell_type = "a", flat = TRUE)
  expect_warning(call_scn(tempdir(), "normal", features = fe, sex = "female", events = c(x = "chr8"), cell_meta = cm,
                          centromeres = "cen.tsv", embedding = FALSE, verbose = FALSE, caller_args = list(n_draws = 500)),
                 "not used: sex; events; centromeres \\(\\.\\.\\.\\); cell_meta column\\(s\\) flat")
  expect_silent(call_scn(tempdir(), "normal", features = fe, cell_meta = cm[, .(cell, cell_type)], centromeres = NULL,
                         embedding = FALSE, verbose = FALSE, caller_args = list(n_draws = 500)))
})

test_that("the header of call_scn.R lists every file write_lasco() can write", {
  hdr = readLines(system.file("scripts", "call_scn.R", package = "lasco"), warn = FALSE)
  i = grep("^# Outputs:", hdr)
  expect_length(i, 1)
  j = i
  while (j < length(hdr) && grepl("^#\\s{2,}\\S", hdr[j + 1])) j = j + 1
  txt = paste(hdr[i:j], collapse = " ")
  listed = vapply(lasco_output_files(), function(f)
    grepl(paste0("(^|[\\s/(])", gsub(".", "\\.", f, fixed = TRUE), "([\\s,).]|$)"), txt, perl = TRUE), logical(1))
  expect_identical(names(listed)[!listed], character())
})

test_that("precomputed features: tumour mode warns when params$gc_method differs from the features'; unknown values stop", {
  rg = fake_regions(tiles = c("20Mb" = 2e7))
  ff = fake_features(100, rg, seed = 12)
  fe = list(long = ff, regions = rg, cells = unique(ff[, .(cell, stratum, n_frag)]))   # no params: built with "lowess"
  p = caller_defaults(); p$gc_method = "ratio"
  expect_warning(try(call_scn(tempdir(), "tumour", features = fe, params = p, verbose = FALSE), silent = TRUE),
                 "built with gc_method \"lowess\"; gc_method \"ratio\" needs features recomputed")
  p$gc_method = "spline"
  expect_error(call_scn(tempdir(), "normal", features = fe, params = p, embedding = FALSE, verbose = FALSE),
               "gc_method must be \"lowess\" or \"ratio\"")
  fe$params = p
  expect_error(call_scn(tempdir(), "tumour", features = fe, params = caller_defaults(), verbose = FALSE), "gc_method must be")
})

test_that("call_scn: states_normal 'auto' picks the state set from the features' phasing regime; the yaml keys switch it on", {
  res = norm_result()
  fe = list(long = copy(res$features), regions = res$regions, cells = res$feature_info$cells, use = res$feature_info$use,
            phasing = res$feature_info$phasing, phasing_chrom = res$feature_info$phasing_chrom, notes = character())
  expect_equal(unname(fe$phasing[["detected"]]), "chromosome")
  # the run's default: the normal set, named in the run notes
  expect_equal(res$null_fit$state_set, "normal")
  expect_true(any(grepl("state set normal (states_normal = \"normal\")", res$notes, fixed = TRUE)))
  # the yaml keys: states_normal and f_att_normal
  f = tempfile(fileext = ".yaml")
  writeLines(c("states_normal: \"auto\"", "f_att_normal: [0.75, 0.9, 0.98]"), f)
  prm = caller_params(f)
  expect_identical(prm$states_normal, "auto")
  expect_identical(prm$f_att_normal, c(0.75, 0.9, 0.98))
  run = function(fe, prm) call_scn(sim_dir("sim_norm_f"), "normal", features = fe, embedding = FALSE, verbose = FALSE,
                                   keep_scores = TRUE, params = prm, caller_args = list(n_draws = 1000))
  r1 = run(fe, prm)                                                      # chromosome-scale phase sets -> normal_att
  expect_equal(r1$null_fit$state_set, "normal_att")
  expect_true(any(grepl("state set normal_att (states_normal = \"auto\": phasing regime chromosome); loss and CN-LOH rows over f 0.75, 0.9, 0.98",
                        r1$notes, fixed = TRUE)))
  expect_true(all(paste0("ar_loss_", 1:3) %in% names(r1$scores)))
  expect_true("f_state" %in% names(r1$calls))
  expect_identical(r1$params$states_normal, "auto")
  expect_false("phasing" %in% names(r1$params$normal))
  fb = fe; fb$phasing = c(detected = "block", orientation = "loo"); fb$phasing_chrom = NULL
  r2 = suppressWarnings(run(fb, prm))                                    # block phasing -> normal (and the block warning)
  expect_equal(r2$null_fit$state_set, "normal")
  expect_true(any(grepl("state set normal (states_normal = \"auto\": phasing regime block)", r2$notes, fixed = TRUE)))
  expect_false("f_state" %in% names(r2$calls))
})

test_that("scn_embedding leaves the caller's RNG state as it found it", {
  d = sim_dir("sim_norm_f")
  set.seed(42)
  s0 = .Random.seed
  e = scn_embedding(d)
  expect_identical(.Random.seed, s0)
  expect_gt(nrow(e), 0)
})

# ---- command-line error paths and plot_cells.R on a call_scn.R output -------------------------------------------

test_that("call_scn.R: missing --dir, bad --mode / --phasing / --sex / --cdna, missing inputs and invalid caller config values stop before any output", {
  skip_if_not(testthat::is_checking() || isTRUE(as.logical(Sys.getenv("LASCO_TEST_CLI", "FALSE"))))
  skip_on_cran()                                       # ~20 s of Rscript runs
  rs = file.path(R.home("bin"), "Rscript")
  run = function(...) suppressWarnings(system2(rs, c(system.file("scripts", "call_scn.R", package = "lasco"), ...),
                                               stdout = TRUE, stderr = TRUE))
  # bins_file() only looks for the name: every case below stops before the bins file is read
  d = file.path(tempdir(), "callscn_cli_bad")
  dir.create(d, showWarnings = FALSE)
  file.create(file.path(d, "bins_100kb.h5ad"))
  out = file.path(tempdir(), "callscn_cli_bad_out")
  unlink(out, recursive = TRUE)
  cm = file.path(tempdir(), "callscn_cli_bad_meta.tsv")
  fwrite(data.table(barcode = "c1", cell_type = "epi"), cm, sep = "\t")
  cc = tempfile(fileext = ".yaml")
  writeLines(c("null_q: 2", "not_a_key: 1"), cc)
  base = c("--dir", d, "--out", out)
  bad = list(list(args = character(), msg = "call_scn.R: give --dir <extraction dir> (or --config + --sample)"),
             list(args = c("--out", out, "--sex", "female"), msg = "give --dir <extraction dir>"),
             list(args = c(base, "--mode", "cancer"), msg = "call_scn.R: --mode must be normal or tumour"),
             list(args = c(base, "--phasing", "random"), msg = "--phasing must be auto, chromosome, block, loo or mirrored"),
             list(args = c(base, "--sex", "unknown"), msg = "--sex: `sex` must be \"female\" or \"male\" (or \"F\" / \"M\"), not \"unknown\""),
             list(args = c(base, "--sex", "female", "--centromeres", file.path(tempdir(), "no_such_cen.tsv")),
                  msg = "centromere table not found: "),
             list(args = c(base, "--sex", "female", "--cell-meta", cm), msg = "--cell-meta needs a `cell` column"),
             list(args = c(base, "--sex", "female", "--cdna", file.path(tempdir(), "no_such.h5ad")), msg = "--cdna needs tumour mode"),
             list(args = c(base, "--sex", "female", "--mode", "tumour", "--cdna", file.path(tempdir(), "no_such.h5ad")),
                  msg = "--cdna: no cDNA allele layer at "),
             list(args = c(base, "--sex", "female", "--caller-config", file.path(tempdir(), "no_such_caller.yaml")),
                  msg = "call_scn.R: caller config not found: "),
             list(args = c(base, "--sex", "female", "--caller-config", cc), msg = "call_scn: params$null_q must be one number in (0.5, 1)"))
  for (b in bad) {
    log = run(b$args)
    expect_false(is.null(attr(log, "status")), info = b$msg)
    expect_true(any(grepl(b$msg, log, fixed = TRUE)), info = paste(b$msg, paste(log, collapse = "\n")))
  }
  # the last case, the invalid caller config, also names its unknown key (a warning; the bad value is the error)
  expect_true(any(grepl("unknown key\\(s\\) in .*: not_a_key", log)), info = paste(log, collapse = "\n"))
  expect_false(dir.exists(out))
})

test_that("plot_cells.R plots a call_scn.R output end to end and re-plots its saved tracks; bad inputs fail with usage", {
  skip_if_not(testthat::is_checking() || isTRUE(as.logical(Sys.getenv("LASCO_TEST_CLI", "FALSE"))))
  skip_on_cran()                                       # ~20 s of Rscript runs
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("patchwork")
  rs = file.path(R.home("bin"), "Rscript")
  run = function(script, ...) suppressWarnings(system2(rs, c(system.file("scripts", script, package = "lasco"), ...),
                                                       stdout = TRUE, stderr = TRUE))
  # the call_scn.R run of "call_scn.R runs on --dir / --out alone" when this file ran it, else the same run
  ro = file.path(tempdir(), "callscn_cli")
  cen = file.path(tempdir(), "cli_centromeres.tsv")
  if (!file.exists(file.path(ro, "result.rds"))) {
    fwrite(cs_centromeres(sim_norm_f$scn$bins), cen, sep = "\t")
    log = run("call_scn.R", "--dir", sim_dir("sim_norm_f"), "--out", ro, "--sex", "female", "--centromeres", cen, "--cores", "1")
    expect_null(attr(log, "status"))
  }
  cells = fread(file.path(ro, "cells.tsv"))$cell[c(1, 50, 100)]
  # no --features: the feature step is recomputed on the run's extraction directory and sex (NOTES.md)
  po = file.path(tempdir(), "callscn_cli_plots")
  unlink(po, recursive = TRUE)
  log = run("plot_cells.R", "--run", ro, "--out", po, "--cells", shQuote(paste(cells, collapse = ";")), "--cores", "1",
            "--per-page", "2", "--save-tracks")
  expect_null(attr(log, "status"), info = paste(log, collapse = "\n"))
  expect_true(any(grepl("cell_features (celltype depth) on ", log, fixed = TRUE)))
  # the centromere table of the run (its NOTES.md line), not the hg38 default
  expect_true(paste0("- centromeres: ", normalizePath(cen)) %in% readLines(file.path(ro, "NOTES.md")))
  expect_true(any(grepl(paste0("centromeres ", normalizePath(cen)), log, fixed = TRUE)), info = paste(log, collapse = "\n"))
  idx = fread(file.path(po, "cells.tsv"))
  expect_setequal(idx$cell, cells)
  expect_identical(names(idx), c("cell", "clone", "stratum", "n_frag", "n_confirmed", "n_inherited", "file", "page"))
  expect_true(all(idx$page %in% 1:2))
  pdfs = file.path(po, unique(idx$file))
  expect_true(all(file.exists(pdfs)))
  expect_true(all(file.size(pdfs) > 0))
  expect_true(all(vapply(pdfs, function(f) readChar(f, 4L, useBytes = TRUE), "") == "%PDF"))
  tr = readRDS(file.path(po, "tracks.rds"))
  expect_s3_class(tr, "cell_tracks")
  expect_setequal(tr$meta$cell, cells)
  # --tracks: the same plots from the saved tracks, without the feature step
  po2 = file.path(tempdir(), "callscn_cli_plots2")
  unlink(po2, recursive = TRUE)
  log2 = run("plot_cells.R", "--run", ro, "--tracks", file.path(po, "tracks.rds"), "--out", po2, "--cores", "1", "--per-page", "2")
  expect_null(attr(log2, "status"), info = paste(log2, collapse = "\n"))
  expect_false(any(grepl("cell_features", log2, fixed = TRUE)))
  expect_setequal(list.files(po2), setdiff(list.files(po), "tracks.rds"))
  expect_equal(fread(file.path(po2, "cells.tsv")), idx)
  # bad inputs: non-zero exit, the reason and the usage line
  txt = file.path(tempdir(), "callscn_cli_not_rds.txt")
  writeLines("not an rds", txt)
  not_feat = file.path(tempdir(), "callscn_cli_not_features.rds")
  saveRDS(list(a = 1), not_feat)
  # copies of the run whose NOTES.md records a centromere table that cannot be read back (a table given in R, a path gone)
  ro_cen = function(name, val) {
    d = file.path(tempdir(), name)
    unlink(d, recursive = TRUE); dir.create(d)
    file.copy(list.files(ro, full.names = TRUE), d)
    writeLines(sub("^- centromeres: .*$", paste0("- centromeres: ", val), readLines(file.path(ro, "NOTES.md"))), file.path(d, "NOTES.md"))
    d
  }
  ro_tab = ro_cen("callscn_cli_cen_table", "table")
  gone = file.path(tempdir(), "no_such_recorded_cen.tsv")
  ro_gone = ro_cen("callscn_cli_cen_gone", gone)
  # --centromeres wins over the NOTES.md line: the run that recorded "table" with the table given plots the same tracks
  # as the run that took it from NOTES.md (the centromeric bins leave the depth windows, so another table changes them)
  po3 = file.path(tempdir(), "callscn_cli_plots3")
  unlink(po3, recursive = TRUE)
  log3 = run("plot_cells.R", "--run", ro_tab, "--centromeres", cen, "--out", po3, "--cells", shQuote(paste(cells, collapse = ";")),
             "--cores", "1", "--per-page", "2", "--save-tracks")
  expect_null(attr(log3, "status"), info = paste(log3, collapse = "\n"))
  expect_true(any(grepl(paste0("centromeres ", cen), log3, fixed = TRUE)), info = paste(log3, collapse = "\n"))
  expect_equal(readRDS(file.path(po3, "tracks.rds")), tr)
  bad = list(list(args = c("--run", ro, "--features", file.path(tempdir(), "no_such_features.rds")), msg = "--features file not found: "),
             list(args = c("--run", ro, "--features", txt, "--out", po2), msg = "--features is not an .rds file: "),
             list(args = c("--run", ro, "--features", not_feat, "--out", po2), msg = "--features is not an scn_features .rds: "),
             list(args = c("--run", ro, "--tracks", txt, "--out", po2), msg = "--tracks is not an .rds file: "),
             list(args = c("--run", ro, "--centromeres", file.path(tempdir(), "no_such_cen.tsv"), "--out", po2),
                  msg = "--centromeres file not found: "),
             list(args = c("--run", ro_tab, "--out", po2), msg = "was given a centromere table in R (NOTES.md: `centromeres: table`): give --centromeres"),
             list(args = c("--run", ro_gone, "--out", po2), msg = paste0("centromere table is gone (NOTES.md: `centromeres: ", gone, "`): give --centromeres")),
             list(args = c("--run", ro, "--tracks", file.path(tempdir(), "no_such_tracks.rds")), msg = "--tracks file not found: "),
             list(args = c("--run", ro, "--dir", file.path(tempdir(), "no_such_extraction"), "--out", po2),
                  msg = "no extraction directory: give --dir"),
             list(args = c("--run", ro, "--tracks", file.path(po, "tracks.rds"), "--out", po2, "--cells", shQuote("nope_1;nope_2")),
                  msg = "no cells to plot"))
  for (b in bad) {
    log = run("plot_cells.R", b$args)
    expect_false(is.null(attr(log, "status")), info = b$msg)
    expect_true(any(grepl(b$msg, log, fixed = TRUE)), info = paste(b$msg, paste(log, collapse = "\n")))
    expect_true(any(grepl("Usage: plot_cells.R --run", log, fixed = TRUE)), info = b$msg)
  }
})

test_that("plot_cells.R on a call_scn.R --features run reads the recorded features when unchanged; else it recomputes with the recorded table", {
  skip_if_not(testthat::is_checking() || isTRUE(as.logical(Sys.getenv("LASCO_TEST_CLI", "FALSE"))))
  skip_on_cran()                                       # ~2 min of Rscript runs
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("patchwork")
  rs = file.path(R.home("bin"), "Rscript")
  run = function(script, ...) suppressWarnings(system2(rs, c(system.file("scripts", script, package = "lasco"), ...),
                                                       stdout = TRUE, stderr = TRUE))
  stamp_of = function(f) { fi = file.info(f); sprintf("%.0f bytes, modified %s", fi$size, format(fi$mtime, "%F %T", tz = "UTC")) }
  d = sim_dir("sim_norm_f")
  cen = file.path(tempdir(), "cli_centromeres.tsv")
  fwrite(cs_centromeres(sim_norm_f$scn$bins), cen, sep = "\t")
  # features built on the simulation's table given as a path (norm_features() was built on the same table, given in R)
  fe = norm_features()
  fe$centromeres = normalizePath(cen)
  frds = file.path(tempdir(), "callscn_cli_pre_features.rds")
  saveRDS(fe, frds)
  rp = file.path(tempdir(), "callscn_cli_pre")
  unlink(rp, recursive = TRUE)
  owd = setwd(tempdir())
  log = tryCatch(run("call_scn.R", "--dir", d, "--out", rp, "--features", basename(frds), "--no-embedding", "--cores", "1"),
                 finally = setwd(owd))
  expect_null(attr(log, "status"), info = paste(log, collapse = "\n"))
  nt = readLines(file.path(rp, "NOTES.md"))
  expect_true(paste0("- features: ", normalizePath(frds)) %in% nt, info = paste(nt, collapse = "\n"))   # absolute, given relative
  expect_true(paste0("- centromeres: ", normalizePath(cen)) %in% nt, info = paste(nt, collapse = "\n"))
  expect_identical(nt[grep("^- features: ", nt) + 1L], paste0("- features_file: ", stamp_of(frds)))   # the file's stamp
  cells = fread(file.path(rp, "cells.tsv"))$cell[c(1, 50, 100)]
  cl = shQuote(paste(cells, collapse = ";"))
  # no flags: the features the run used, not a recompute
  po = file.path(tempdir(), "callscn_cli_pre_plots")
  unlink(po, recursive = TRUE)
  log = run("plot_cells.R", "--run", rp, "--out", po, "--cells", cl, "--cores", "1", "--per-page", "2", "--save-tracks")
  expect_null(attr(log, "status"), info = paste(log, collapse = "\n"))
  expect_true(any(grepl(paste0("reading the run's features ", normalizePath(frds), " (the `features:` line of NOTES.md)"), log, fixed = TRUE)),
              info = paste(log, collapse = "\n"))
  expect_false(any(grepl("cell_features", log, fixed = TRUE)))
  expect_equal(readRDS(file.path(po, "tracks.rds")), cell_tracks(fe, read_lasco(rp), cells = cells))
  # copies of the run with another features file and stamp (NULL: no `features_file:` line, as in runs written before
  # it was recorded), with or without the centromeres line
  ro_pre = function(name, features, stamp, drop_cen = FALSE) {
    dd = file.path(tempdir(), name)
    unlink(dd, recursive = TRUE); dir.create(dd)
    file.copy(list.files(rp, full.names = TRUE), dd)
    x = sub("^- features: .*$", paste0("- features: ", features), nt)
    x = if (is.null(stamp)) grep("^- features_file: ", x, value = TRUE, invert = TRUE) else sub("^- features_file: .*$", paste0("- features_file: ", stamp), x)
    if (drop_cen) x = grep("^- centromeres: ", x, value = TRUE, invert = TRUE)
    writeLines(x, file.path(dd, "NOTES.md"))
    dd
  }
  # the file changed since the run (here only its modification time): recomputed, not read
  f2 = file.path(tempdir(), "callscn_cli_pre_features2.rds")
  file.copy(frds, f2, overwrite = TRUE)
  s2 = stamp_of(f2)
  rc = ro_pre("callscn_cli_pre_changed", f2, s2)
  Sys.setFileTime(f2, file.info(f2)$mtime - 3600)
  log = run("plot_cells.R", "--run", rc, "--out", file.path(tempdir(), "callscn_cli_pre_plots_changed"), "--cells", cl, "--cores", "1")
  expect_null(attr(log, "status"), info = paste(log, collapse = "\n"))
  expect_true(any(grepl(sprintf("the run's features %s changed since the run (recorded: %s; found: %s): recomputing", f2, s2, stamp_of(f2)),
                        log, fixed = TRUE)), info = paste(log, collapse = "\n"))
  expect_false(any(grepl("reading the run's features", log, fixed = TRUE)))
  expect_true(any(grepl("cell_features (celltype depth) on ", log, fixed = TRUE)))
  # no `features_file:` line and a relative `features:` path (runs written before this change): recomputed, not read,
  # even where the relative path names a features file
  rn = ro_pre("callscn_cli_pre_nostamp", basename(frds), NULL)
  owd = setwd(tempdir())
  log = tryCatch(run("plot_cells.R", "--run", rn, "--out", file.path(tempdir(), "callscn_cli_pre_plots_nostamp"), "--cells", cl, "--cores", "1"),
                 finally = setwd(owd))
  expect_null(attr(log, "status"), info = paste(log, collapse = "\n"))
  expect_true(any(grepl(paste0("NOTES.md has no `features_file:` line (a run written before lasco recorded it) to check the run's features ",
                               basename(frds), " against: recomputing"), log, fixed = TRUE)), info = paste(log, collapse = "\n"))
  expect_false(any(grepl("reading the run's features", log, fixed = TRUE)))
  expect_true(any(grepl("cell_features (celltype depth) on ", log, fixed = TRUE)))
  gone = file.path(tempdir(), "no_such_recorded_features.rds")
  rg = ro_pre("callscn_cli_pre_gone", gone, stamp_of(frds))
  log = run("plot_cells.R", "--run", rg, "--out", file.path(tempdir(), "callscn_cli_pre_plots_gone"), "--cells", cl, "--cores", "1")
  expect_null(attr(log, "status"), info = paste(log, collapse = "\n"))
  expect_true(any(grepl(paste0("the run's features ", gone, " (the `features:` line of NOTES.md) are gone: recomputing"), log, fixed = TRUE)),
              info = paste(log, collapse = "\n"))
  expect_true(any(grepl("cell_features (celltype depth) on ", log, fixed = TRUE)))
  expect_true(any(grepl(paste0("centromeres ", normalizePath(cen)), log, fixed = TRUE)), info = paste(log, collapse = "\n"))
  # not an scn_features object, and no centromeres line (features built before lasco recorded their table): hg38, said so
  not_feat = file.path(tempdir(), "callscn_cli_pre_not_features.rds")
  saveRDS(list(a = 1), not_feat)
  ru = ro_pre("callscn_cli_pre_unusable", not_feat, stamp_of(not_feat), drop_cen = TRUE)
  log = run("plot_cells.R", "--run", ru, "--out", file.path(tempdir(), "callscn_cli_pre_plots_unusable"), "--cells", cl, "--cores", "1")
  expect_null(attr(log, "status"), info = paste(log, collapse = "\n"))
  expect_true(any(grepl(paste0("the run's features ", not_feat, " are not usable (not an scn_features object): recomputing"), log, fixed = TRUE)),
              info = paste(log, collapse = "\n"))
  expect_true(any(grepl("the centromere table of the run's precomputed features is not recorded", log, fixed = TRUE)),
              info = paste(log, collapse = "\n"))
  expect_true(any(grepl("centromeres hg38 (package)", log, fixed = TRUE)), info = paste(log, collapse = "\n"))
  # other unusable files, each with a matching stamp so the usability check is reached
  not_rds = file.path(tempdir(), "callscn_cli_pre_not_rds.rds")
  writeLines("not an rds", not_rds)
  fv = fe
  fv$votes = NULL
  no_votes = file.path(tempdir(), "callscn_cli_pre_no_votes.rds")
  saveRDS(fv, no_votes)
  fo = fe
  colnames(fo$win$x) = paste0("other_", colnames(fo$win$x))
  other_cells = file.path(tempdir(), "callscn_cli_pre_other_cells.rds")
  saveRDS(fo, other_cells)
  rm(fv, fo)
  for (k in list(list(not_rds, "not an .rds file"), list(no_votes, "no `win`, `votes` or `atoms`, which cell_tracks() needs"),
                 list(other_cells, "none of the run's cells"))) {
    rk = ro_pre(paste0("callscn_cli_pre_", basename(tools::file_path_sans_ext(k[[1]]))), k[[1]], stamp_of(k[[1]]))
    log = run("plot_cells.R", "--run", rk, "--out", paste0(rk, "_plots"), "--cells", cl, "--cores", "1")
    expect_null(attr(log, "status"), info = paste(log, collapse = "\n"))
    expect_true(any(grepl(sprintf("the run's features %s are not usable (%s): recomputing", k[[1]], k[[2]]), log, fixed = TRUE)),
                info = paste(log, collapse = "\n"))
    expect_true(any(grepl("cell_features (celltype depth) on ", log, fixed = TRUE)), info = k[[2]])
  }
  # --sex or --centromeres alone on the run with its usable features: recomputed, not read, with the given sex or table
  cen2 = file.path(tempdir(), "cli_centromeres_given.tsv")
  file.copy(cen, cen2, overwrite = TRUE)
  for (k in list(c("--sex", "female", "sex female, "), c("--centromeres", cen2, paste0("centromeres ", cen2)))) {
    log = run("plot_cells.R", "--run", rp, k[1], k[2], "--out", file.path(tempdir(), paste0("callscn_cli_pre_plots", sub("^-+", "_", k[1]))),
              "--cells", cl, "--cores", "1")
    expect_null(attr(log, "status"), info = paste(log, collapse = "\n"))
    expect_true(any(grepl(paste0("--dir, --sex or --centromeres given: recomputing the feature step, not reading the run's features ",
                                 normalizePath(frds)), log, fixed = TRUE)), info = paste(log, collapse = "\n"))
    expect_false(any(grepl(paste0("reading the run's features ", normalizePath(frds), " (the"), log, fixed = TRUE)), info = k[1])
    expect_true(any(grepl("cell_features (celltype depth) on ", log, fixed = TRUE) & grepl(k[3], log, fixed = TRUE)),
                info = paste(log, collapse = "\n"))
  }
  # --dir (also --sex, --centromeres) asks for the recompute: the recorded features are not read
  log = run("plot_cells.R", "--run", rp, "--dir", file.path(tempdir(), "no_such_extraction"), "--out", file.path(tempdir(), "callscn_cli_pre_plots_dir"))
  expect_false(is.null(attr(log, "status")))
  expect_true(any(grepl("--dir, --sex or --centromeres given: recomputing the feature step", log, fixed = TRUE)), info = paste(log, collapse = "\n"))
  expect_true(any(grepl("no extraction directory: give --dir", log, fixed = TRUE)))
})

# the cached simulations and runs serve this file only: free them for the next test file of this process
rm(list = ls(call_cache), envir = call_cache)
