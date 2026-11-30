# test-robust-cli-io.R: the command-line parser (cli_args(), lenient and strict), the package scripts' argument checks,
# safe replacement of written results (write_scphasedcn(), write_bins_h5ad()), write_fragments() paths, the fragment
# table read by header name (read_hap_fragments()), the extraction format stamp (check_extraction(), summary.json),
# the missing fragment table, the run record (session_info.txt, the command note) and the h5ad reader's CSC / dense X.

# ---- cli_args -----------------------------------------------------------------------------------------------------
test_that("cli_args: the default (lenient) parser keeps its behaviour", {
  d = list(dir = "", cores = 8, flag = FALSE)
  expect_identical(cli_args(c("--dir", "x", "--cores", "4", "--flag"), d), list(dir = "x", cores = 4, flag = TRUE))
  expect_identical(cli_args(character(), d), d)
  # a flag without a value is TRUE whatever its default
  expect_identical(cli_args("--cores", d)$cores, TRUE)
  expect_identical(cli_args(c("--dir", "--flag"), d)$dir, TRUE)
  # a non-number for a numeric default: NA with a warning
  expect_warning(r <- cli_args(c("--cores", "abc"), d), "NAs introduced")
  expect_true(is.na(r$cores))
  # --key=value is a key; unknown keys are returned; a repeated key keeps the last value; negative numbers are values
  expect_identical(cli_args("--dir=x", d)[["dir=x"]], TRUE)
  expect_identical(cli_args(c("--zz", "1"), d)$zz, "1")
  expect_identical(cli_args(c("--dir", "a", "--dir", "b"), d)$dir, "b")
  expect_identical(cli_args(c("--cores", "-1"), d)$cores, -1)
  expect_identical(cli_args(c("--flag", "FALSE"), d)$flag, FALSE)
  expect_identical(cli_args(c("--no-embedding"), list(no_embedding = FALSE))$no_embedding, TRUE)
  expect_error(cli_args("x", d), "unexpected argument: x")
})

test_that("cli_args(strict = TRUE) checks values, types, repeats and unknown keys", {
  d = list(dir = "", cores = 8, flag = FALSE, no_embedding = FALSE)
  s = function(...) cli_args(c(...), defaults = d, strict = TRUE)
  expect_identical(s("--dir", "x", "--cores", "4", "--flag"), list(dir = "x", cores = 4, flag = TRUE, no_embedding = FALSE))
  expect_identical(s(), d)
  expect_identical(s("--dir=x", "--cores=-1"), list(dir = "x", cores = -1, flag = FALSE, no_embedding = FALSE))
  expect_identical(s("--cores", "-1")$cores, -1)
  expect_identical(s("--cores", "1e3")$cores, 1000)
  expect_identical(s("--dir", "")$dir, "")
  expect_identical(s("--no-embedding")$no_embedding, TRUE)
  expect_identical(s("--flag", "FALSE")$flag, FALSE)
  expect_identical(s("--flag=true", "--dir", "a")$flag, TRUE)
  expect_identical(s("--flag", "--dir", "a")$flag, TRUE)
  expect_error(s("--dir"), "--dir needs a value")
  expect_error(s("--dir", "--flag"), "--dir needs a value")
  expect_error(s("--cores"), "--cores needs a number")
  expect_error(s("--cores", "abc"), "--cores needs a number, got 'abc'")
  expect_error(s("--cores="), "--cores needs a number")
  expect_error(s("--flag", "maybe"), "--flag takes no value \\(or TRUE / FALSE\\), got 'maybe'")
  expect_error(s("--flag=maybe"), "--flag takes no value")
  expect_error(s("--dir", "a", "--dir", "b"), "--dir given more than once")
  expect_error(s("--dir", "a", "--dir=b"), "--dir given more than once")
  expect_error(s("--zz", "1", "--yy", "--dir", "a"), "unknown option\\(s\\) --zz, --yy$")
  expect_error(s("x"), "unexpected argument: x")
  # errors are conditions without a call (a script prints its own message)
  e = tryCatch(s("--cores", "x"), error = identity)
  expect_null(conditionCall(e))
  expect_silent(s("--cores", "2"))
})

# ---- write_fragments ----------------------------------------------------------------------------------------------
test_that("write_fragments: a path that does not end in .gz stops before writing", {
  fr = data.table(chrom = "chr1", start = c(0, 100), end = c(50, 150), cell = "c1", strand = "+", mapq = 60L, flags = 0L)
  f = tempfile(fileext = ".tsv")
  expect_error(write_fragments(fr, f), "must end in \\.gz")
  expect_false(file.exists(f))
})

# ---- write_bins_h5ad: safe replacement ----------------------------------------------------------------------------
tiny_scn = function() {
  bins = data.table(chrom = "chr1", start = c(0, 100000, 200000), end = c(100000, 200000, 300000), gc = 0.4)
  cnt = Matrix::sparseMatrix(i = c(1, 2, 3, 1), j = c(1, 1, 2, 3), x = c(5, 2, 7, 1), dims = c(3, 3))
  new_scn(counts = cnt, bins = bins, cells = data.table(cell = c("a", "b", "c"), n_frag = c(8, 7, 1)),
          layers = list(span = cnt * 2))
}

test_that("write_bins_h5ad: a failure part-way keeps the previous file, leaves no temporary file and no open handle", {
  d = tempfile("h5safe"); dir.create(d)
  f = file.path(d, "bins_100kb.h5ad")
  scn = tiny_scn()
  write_bins_h5ad(scn, f)
  md5 = unname(tools::md5sum(f))
  local_mocked_bindings(h5_write_df = function(...) stop("disk full"))
  expect_error(write_bins_h5ad(scn, f), "disk full")
  expect_identical(list.files(d, all.files = TRUE, no.. = TRUE), "bins_100kb.h5ad")
  expect_identical(unname(tools::md5sum(f)), md5)
  expect_length(rhdf5::h5validObjects(), 0L)
})

test_that("write_bins_h5ad replaces an existing file and round-trips", {
  d = tempfile("h5repl"); dir.create(d)
  f = file.path(d, "bins_100kb.h5ad")
  writeLines("not an h5 file", f)
  scn = tiny_scn()
  expect_identical(write_bins_h5ad(scn, f), f)
  expect_identical(list.files(d, all.files = TRUE, no.. = TRUE), "bins_100kb.h5ad")
  back = read_bins_h5ad(f)
  expect_equal(as.matrix(back$counts), as.matrix(scn$counts), ignore_attr = TRUE)
  expect_equal(as.matrix(back$layers$span), as.matrix(scn$layers$span), ignore_attr = TRUE)
})

# ---- the h5ad reader: X as CSC and as a dense array (as anndata may write it) -------------------------------------
test_that("read_bins_h5ad reads X written as a CSC group and as a dense array", {
  scn = tiny_scn()
  m = scn$counts                                    # bins x cells
  ref = as.matrix(m)
  for (kind in c("csc", "dense")) {
    f = tempfile(fileext = ".h5ad")
    write_bins_h5ad(scn, f)
    rhdf5::h5delete(f, "X")
    if (kind == "csc") {
      # CSC of the cells x bins matrix: columns = bins; shape (n_obs, n_var)
      oc = as(Matrix::t(m), "CsparseMatrix")
      rhdf5::h5createGroup(f, "X")
      rhdf5::h5write(as.numeric(oc@x), f, "X/data")
      rhdf5::h5write(as.integer(oc@i), f, "X/indices")
      rhdf5::h5write(as.integer(oc@p), f, "X/indptr")
      h5_write_encoding(f, "X", "csc_matrix")
      h5_attr_scalar(as.integer(c(ncol(m), nrow(m))), f, "X", "shape")
    } else {
      # an R bins x cells array is stored as (cells, bins): h5py's (n_obs, n_var) in C order
      rhdf5::h5write(ref, f, "X")
    }
    rhdf5::h5closeAll()
    back = read_bins_h5ad(f)
    expect_equal(dim(back$counts), dim(ref), info = kind)
    expect_equal(unname(as.matrix(back$counts)), unname(ref), info = kind)
    expect_identical(colnames(back$counts), scn$cells$cell, info = kind)
    expect_equal(as.matrix(back$layers$span), as.matrix(scn$layers$span), ignore_attr = TRUE, info = kind)
  }
})

# ---- write_scphasedcn: safe replacement and the session record ----------------------------------------------------
robust_result = function() {
  rg = fake_regions(tiles = c("20Mb" = 2e7))
  ff = fake_features(100, rg, seed = 10)
  fe = list(long = ff, regions = rg, cells = unique(ff[, .(cell, stratum, n_frag)]))
  call_scn(tempdir(), "normal", features = fe, embedding = FALSE, verbose = FALSE, caller_args = list(n_draws = 500))
}

test_that("write_scphasedcn: a failure part-way leaves the previous result in place and no temporary directory", {
  res = robust_result()
  out = file.path(tempdir(), "robust_write_fail")
  unlink(out, recursive = TRUE)
  files = write_scphasedcn(res, out, write_scores = TRUE)
  before = list.files(out, all.files = TRUE, no.. = TRUE)
  md5 = tools::md5sum(file.path(out, before))
  local_mocked_bindings(scphasedcn_summary = function(obj) stop("disk full"))
  expect_error(write_scphasedcn(res, out), "disk full")
  expect_identical(list.files(out, all.files = TRUE, no.. = TRUE), before)
  expect_identical(tools::md5sum(file.path(out, before)), md5)
})

test_that("write_scphasedcn: paths are those of the output directory; session_info.txt on request", {
  res = robust_result()
  out = file.path(tempdir(), "robust_write_paths")
  unlink(out, recursive = TRUE)
  files = write_scphasedcn(res, out)
  expect_identical(unname(files), file.path(out, names(files)))
  expect_false("session_info.txt" %in% names(files))
  expect_identical(readRDS(file.path(out, "result.rds"))$files[names(files)], files)
  expect_setequal(list.files(out, all.files = TRUE, no.. = TRUE), names(files))
  expect_true("session_info.txt" %in% scphasedcn_output_files())
  f2 = write_scphasedcn(res, out, session_info = TRUE)
  expect_identical(setdiff(names(f2), names(files)), "session_info.txt")
  si = readLines(file.path(out, "session_info.txt"))
  expect_true(any(grepl("^scphasedcn [0-9]", si)))
  expect_true(any(grepl("^R version", si)))
  expect_true(any(grepl("data.table", si)))
  expect_true(any(grepl("`session_info.txt`", readLines(file.path(out, "NOTES.md")), fixed = TRUE)))
  expect_true("session_info.txt" %in% names(readRDS(file.path(out, "result.rds"))$files))
  # a later run without it removes the stale copy (it is one of the writer's files)
  write_scphasedcn(res, out)
  expect_false(file.exists(file.path(out, "session_info.txt")))
})

# ---- the fragment table read by column name ----------------------------------------------------------------------
# a fake tabix that prints the records of a plain-text table (gzfile() reads plain text too) on one contig
fake_tabix = function(td) {
  p = file.path(td, "tabix_cat")
  writeLines(c("#!/bin/sh", "grep -v '^#' \"$1\" | awk -F'\\t' -v c=\"$2\" '$1 == c'"), p)
  Sys.chmod(p, "0755")
  p
}

test_that("read_hap_fragments: the tabix path finds the columns by the header's names", {
  skip_on_os("windows")
  td = tempfile("hdrcols"); dir.create(td)
  tb = fake_tabix(td)
  std = c("chrom", "start", "end", "cell", "strand", "mapq", "flags", "len", "piece", "npieces", "hap", "nsnp", "ps", "read_id")
  recs = data.table(chrom = "chr1", start = c(100, 400, 700, 900), end = c(300, 600, 900, 1000), cell = c("AAAC", "AAAG", "AAAG", "AAAT"),
                    strand = "+", mapq = 60L, flags = c(0L, 8L, 0L, 0L), len = 200L, piece = 1L, npieces = 1L, hap = c(1L, 2L, 0L, 1L),
                    nsnp = 1L, ps = c(5, 5, 5, -1), read_id = 1:4)
  write_tab = function(d, f, header = TRUE) {
    lines = do.call(paste, c(as.list(d), sep = "\t"))
    writeLines(c(if (header) paste0("#", paste(names(d), collapse = "\t")), lines), f)
    writeLines("x", paste0(f, ".tbi"))
    f
  }
  want = data.table(start = c(100, 400), end = c(300, 600), cell = c("AAAC", "AAAG"), hap = 1:2, ps = c(5, 5))
  f_std = write_tab(recs, file.path(td, "std.tsv.gz"))
  f_none = write_tab(recs, file.path(td, "noheader.tsv.gz"), header = FALSE)
  expect_equal(read_hap_fragments(f_std, "chr1", tb), want, ignore_attr = TRUE)
  expect_equal(read_hap_fragments(f_none, "chr1", tb), want, ignore_attr = TRUE)
  # moved columns: hap and ps swapped and a new column in front of them
  mv = copy(recs)[, extra := "z"]
  setcolorder(mv, c("chrom", "start", "end", "cell", "strand", "mapq", "flags", "extra", "ps", "len", "piece", "npieces", "nsnp", "hap", "read_id"))
  f_mv = write_tab(mv, file.path(td, "moved.tsv.gz"))
  expect_equal(read_hap_fragments(f_mv, "chr1", tb), want, ignore_attr = TRUE)
  expect_equal(read_hap_fragments(f_mv, "chr1", tb, clean = TRUE), want[1], ignore_attr = TRUE)
  # the cell column after hap: the output is put back in order
  mv2 = copy(recs); setcolorder(mv2, c("chrom", "start", "end", "hap", "ps", "flags", "cell"))
  expect_equal(read_hap_fragments(write_tab(mv2, file.path(td, "moved2.tsv.gz")), "chr1", tb), want, ignore_attr = TRUE)
  # no haplotype columns: no votes (as the R fallback); a missing core column stops with the header named
  f_nohap = write_tab(recs[, 1:7], file.path(td, "nohap.tsv.gz"))
  expect_equal(nrow(read_hap_fragments(f_nohap, "chr1", tb)), 0L)
  bad = copy(recs); setnames(bad, "cell", "barcode")
  expect_error(read_hap_fragments(write_tab(bad, file.path(td, "bad.tsv.gz")), "chr1", tb), "no `cell` column")
})

test_that("read_votes: tabix and the R fallback agree on a fragment table with moved columns", {
  skip_on_os("windows")
  skip_if_not(nzchar(Sys.which("tabix")))
  fr = data.table(chrom = "chr1", start = c(100, 5000, 9000, 1.2e6, 1.3e6), cell = c("c1", "c1", "c2", "c1", "c2"),
                  strand = "+", mapq = 60L, flags = 0L)
  fr[, end := start + 500]
  fr[, `:=`(ps = 50, hap = c(1L, 2L, 1L, 2L, 2L), nsnp = 1L, len = 500L)]
  f = file.path(tempfile("moved_votes"), "fragments.tsv.gz"); dir.create(dirname(f))
  write_fragments(fr, f, extra = c("ps", "nsnp", "hap", "len"))      # hap at 10, ps at 8
  expect_true(startsWith(readLines(gzfile(f), n = 1), "#chrom\tstart\tend\tcell\tstrand\tmapq\tflags\tps\tnsnp\thap"))
  atoms = data.table(atom = 1:2, chrom = "chr1", start = c(0, 1e6), end = c(1e6, 2e6), bin = 1:2)
  v_r = read_votes(f, c("c1", "c2"), atoms, tabix = NULL)
  v_t = read_votes(f, c("c1", "c2"), atoms, tabix = "")
  expect_equal(sum(v_r$nA + v_r$nB), 5L)
  expect_identical(v_t, v_r)
})

# ---- missing fragment table ---------------------------------------------------------------------------------------
test_that("read_votes: no fragment table is a clear error when votes are needed, and fine without atoms", {
  atoms = data.table(atom = 1L, chrom = "chr1", start = 0, end = 1e6, bin = 1L)
  expect_error(read_votes(NULL, "c1", atoms, tabix = NULL), "no fragment table")
  expect_error(read_votes(file.path(tempdir(), "none", "fragments.tsv.gz"), "c1", atoms, tabix = NULL), "no fragment table")
  v = read_votes(NULL, "c1", atoms[0], tabix = NULL)
  expect_equal(nrow(v), 0L)
})

# ---- extraction format stamp --------------------------------------------------------------------------------------
# summary.json as the extractor's merge writes it (json.dump(indent = 1)), with the format stamp
summary_json = function(version = 1) {
  x = c('{', ' "chroms": [', '  "chr1",', '  "chr2"', ' ],', ' "missing": [],', ' "n_cells": 2,', ' "params": {',
        '  "bam": "/data/x.bam",', '  "min_mapq": 1,', '  "peaks": null,', '  "binsize": 100000,',
        r'(  "tag": "a\tb \u00e9",)', '  "ratio": 0.5,', '  "flag": true', ' },', ' "n_no_cigar": 0,', ' "bins": {',
        '  "n_bins": 19,', '  "total_counts": 27,', '  "layers": [', '   "span",', '   "hapA"', '  ]', ' },',
        ' "median_n_pass": 13.5,', ' "fragments": "out/fragments.tsv.gz",')
  end = if (is.null(version)) ' "merge_seconds": 0.1' else c(' "merge_seconds": 0.1,', sprintf(' "format_version": %s', version))
  c(x, end, '}')
}
write_json_like = function(lines, f) cat(paste(lines, collapse = "\n"), file = f)     # no final newline, as json.dump()

test_that("check_extraction: format_version of summary.json, unfinished merges, unreadable files", {
  d = tempfile("extr"); dir.create(d)
  expect_silent(check_extraction(d))                               # no summary.json, no partials: simulated / old
  dir.create(file.path(d, "partials"))
  expect_warning(check_extraction(d), "no summary.json.*unfinished.*scphasedcn merge")
  write_json_like(summary_json(NULL), file.path(d, "summary.json"))      # before the stamp: silent
  expect_silent(check_extraction(d))
  y = yaml::read_yaml(file.path(d, "summary.json"), readLines.warn = FALSE)
  expect_identical(y$params$tag, "a\tb \u00e9")
  expect_identical(y$bins$layers, c("span", "hapA"))
  write_json_like(summary_json(1), file.path(d, "summary.json"))
  expect_silent(check_extraction(d))
  write_json_like(summary_json(2), file.path(d, "summary.json"))
  expect_error(check_extraction(d), "newer extractor \\(summary.json format_version 2;.*update the scphasedcn R package")
  writeLines("{\"chroms\": [\"chr1\", ", file.path(d, "summary.json"))
  expect_warning(check_extraction(d), "could not read")
})

test_that("write_sim_dataset stamps summary.json; read_sample_depth stops on a newer extraction format", {
  d = tempfile("simstamp")
  p = write_sim_dataset(simulate_scn(n_cells = 12, seed = 1), d)
  expect_identical(p$summary, file.path(d, "summary.json"))
  y = yaml::read_yaml(p$summary)
  expect_identical(y$format_version, 1L)
  expect_identical(y$source, "simulate_scn")
  expect_silent(read_sample_depth(d))
  write_json_like(summary_json(2), p$summary)
  expect_error(read_sample_depth(d), "newer extractor")
})

# ---- the package scripts ------------------------------------------------------------------------------------------
cli_run = function(script, ..., env = character()) {
  rs = file.path(R.home("bin"), "Rscript")
  suppressWarnings(system2(rs, c(system.file("scripts", script, package = "scphasedcn"), ...), stdout = TRUE,
                           stderr = TRUE, env = env))
}

test_that("call_scn.R and plot_cells.R: --version, and bad arguments fail cleanly before any work", {
  # the script loads the installed package: run it under R CMD check (or SCPHASEDCN_TEST_CLI=true after an install)
  skip_if_not(testthat::is_checking() || isTRUE(as.logical(Sys.getenv("SCPHASEDCN_TEST_CLI", "FALSE"))))
  ver = as.character(utils::packageVersion("scphasedcn"))
  for (sc in c("call_scn.R", "plot_cells.R")) {
    v = cli_run(sc, "--version")
    expect_null(attr(v, "status"), info = sc)
    expect_true(any(grepl(paste0("scphasedcn ", ver), v, fixed = TRUE)), info = sc)
  }
  out = file.path(tempdir(), "robust_cli_never")
  unlink(out, recursive = TRUE)
  bad = list(list(args = c("--dir", tempdir(), "--out", out, "--seed"), msg = "--seed needs a value"),
             list(args = c("--dir", tempdir(), "--out", out, "--seed", "abc"), msg = "--seed must be a number"),
             list(args = c("--dir", tempdir(), "--out", out, "--n-draws", "many"), msg = "--n-draws must be a number"),
             list(args = c("--dir", tempdir(), "--out", out, "--cores", "abc"), msg = "--cores needs a number, got 'abc'"),
             list(args = c("--dir", tempdir(), "--out"), msg = "--out needs a value"),
             list(args = c("--config"), msg = "--config needs a value"),
             list(args = c("--dir", tempdir(), "--cores", "2", "--cores", "3"), msg = "--cores given more than once"),
             list(args = c("--dir", tempdir(), "--bogus", "1"), msg = "unknown option(s) --bogus; see --help"))
  for (b in bad) {
    log = cli_run("call_scn.R", b$args)
    expect_false(is.null(attr(log, "status")), info = b$msg)
    expect_true(any(grepl(b$msg, log, fixed = TRUE)), info = paste(b$msg, paste(log, collapse = "\n")))
  }
  expect_false(dir.exists(out))
  # plot_cells.R: the same parser; its accepted inputs and messages stay
  for (b in list(list(args = c("--run", tempdir(), "--per-page"), msg = "--per-page needs a number"),
                 list(args = c("--run", tempdir(), "--save-tracks", "maybe"), msg = "--save-tracks takes no value"),
                 list(args = c("--run", tempdir(), "--bogus", "1"), msg = "unknown option(s) --bogus"))) {
    log = cli_run("plot_cells.R", b$args)
    expect_false(is.null(attr(log, "status")), info = b$msg)
    expect_true(any(grepl(b$msg, log, fixed = TRUE)), info = paste(b$msg, paste(log, collapse = "\n")))
    expect_true(any(grepl("--help", log, fixed = TRUE)), info = b$msg)
  }
})

test_that("call_scn.R: the sample's type sets the mode (trimmed, any case); a misspelt type fails naming it", {
  skip_if_not(testthat::is_checking() || isTRUE(as.logical(Sys.getenv("SCPHASEDCN_TEST_CLI", "FALSE"))))
  s = sim_tum2
  d = file.path(tempdir(), "robust_cli_tum")
  unlink(d, recursive = TRUE)
  invisible(capture.output(suppressMessages(write_sim_dataset(s, d))))
  cs = s$scn$bins[, .(len = max(end)), by = chrom]
  cen = file.path(tempdir(), "robust_cli_centromeres.tsv")
  fwrite(cs[, .(chrom, cstart = 1, cen_left = 0.4 * len, cen_right = 0.4 * len, cend = len)], cen, sep = "\t")
  cm = file.path(tempdir(), "robust_cli_cellmeta.tsv")
  fwrite(data.table(cell = s$scn$cells$cell, group = s$scn$cells$cell_type), cm, sep = "\t")
  cfg = function(type) {
    f = tempfile(fileext = ".yaml")
    writeLines(c("samples:", "  s1:", sprintf("    extract_dir: \"%s\"", d), "    sex: male",
                 if (!is.null(type)) sprintf("    type: \"%s\"", type)), f)
    f
  }
  out = file.path(tempdir(), "robust_cli_tum_out")
  unlink(out, recursive = TRUE)
  # a typo: a clear error naming the value and --mode, before the run
  log = cli_run("call_scn.R", "--config", cfg("cancer"), "--sample", "s1", "--out", out, "--centromeres", cen)
  expect_false(is.null(attr(log, "status")))
  expect_true(any(grepl("type 'cancer'", log, fixed = TRUE)), info = paste(log, collapse = "\n"))
  expect_true(any(grepl("--mode", log, fixed = TRUE)))
  expect_false(dir.exists(out))
  # " Tumour " (spaces, capital): tumour mode, end to end
  log = cli_run("call_scn.R", "--config", cfg(" Tumour "), "--sample", "s1", "--out", out, "--centromeres", cen,
                "--cell-meta", cm, "--groups", "group", "--cores", "1", "--seed=3")
  expect_null(attr(log, "status"))
  expect_true(any(grepl("mode tumour", log, fixed = TRUE)), info = paste(log, collapse = "\n"))
  expect_true(all(file.exists(file.path(out, c("clones.tsv", "assignments.tsv", "session_info.txt", "NOTES.md")))))
  res = read_scphasedcn(out)
  expect_identical(res$mode, "tumour")
  expect_identical(res$params$seed, 3)
  notes = readLines(file.path(out, "NOTES.md"))
  cmd = grep("^- command: ", notes, value = TRUE)
  expect_length(cmd, 1L)
  expect_true(grepl("call_scn.R --config ", cmd, fixed = TRUE) && grepl("--seed=3", cmd, fixed = TRUE))
  expect_true(any(grepl("^R version", readLines(file.path(out, "session_info.txt")))))
})
