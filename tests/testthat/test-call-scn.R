# test-call-scn.R: the pipeline (R/call_scn.R): caller parameters from caller.yaml, input normalisation, call_scn()
# end to end on the sim_norm_f simulation written in the extraction layout (features -> embedding ->
# caller_normal), the output writer / reader and the summary, precomputed features and the allelic masks.
# Shared fixtures: helper-call-scn.R. Phasing checks, tumour mode, the command line and the one-copy model:
# test-call-scn-phasing.R, -tumour.R, -cli.R, -haploid.R.

test_that("caller_params reads caller.yaml (= caller_defaults) and applies overrides", {
  f = system.file("config", "caller.yaml", package = "lasco")
  expect_true(file.exists(f))
  pf = caller_params(f)
  expect_identical(pf[names(caller_defaults())], caller_defaults())
  expect_setequal(names(pf), c(names(caller_defaults()), "normal", "tumour"))
  expect_identical(caller_params(), pf)
  # a file that is given and missing is an error, not the defaults
  expect_error(caller_params(file.path(tempdir(), "no_such_caller.yaml")), "not found")
  expect_error(caller_params(""), "not found")
  for (bad in list(character(), c("a.yaml", "b.yaml"), NA_character_, 1))
    expect_error(caller_params(bad), "`file` must be one path", info = format(bad))
  # the normal: / tumour: blocks are the full caller_normal() argument defaults / clone_defaults()
  expect_identical(pf$tumour, clone_defaults())
  expect_identical(pf$normal, normal_arg_defaults())
  expect_equal(pf$normal$n_draws, 20000)
  # the fallback parser (no yaml package) gives the same parameters
  y = parse_simple_yaml(readLines(f))
  p = caller_defaults()
  for (k in intersect(names(y), names(p))) { v = coerce_param(y[[k]], p[[k]]); if (!is.null(v)) p[[k]] = v }
  expect_equal(p, caller_defaults())
  expect_equal(block_params(y$tumour, clone_defaults(), "tumour"), clone_defaults())
  expect_setequal(names(y), c(names(caller_defaults()), "normal", "tumour"))
  p2 = caller_params(f, overrides = list(null_q = 0.99, shifts = c(loss = -1, gain = 0.6), extra_key = "x"))
  expect_equal(p2$null_q, 0.99)
  expect_equal(p2$shifts, c(loss = -1, gain = 0.6))
  expect_equal(p2$extra_key, "x")
  tf = tempfile(fileext = ".yaml")
  writeLines(c("null_q: 0.995", "n_pool: 10", "shifts:", "  loss: -0.9", "  gain: 0.5", "tabix: \"\"", "bogus: 1"), tf)
  expect_warning(p3 <- caller_params(tf), "bogus")
  expect_equal(p3$null_q, 0.995); expect_equal(p3$n_pool, 10); expect_equal(p3$shifts, c(loss = -0.9, gain = 0.5))
  expect_equal(p3$tabix, caller_defaults()$tabix)
  expect_null(p3$tumour); expect_null(p3$normal)
  # blocks: coerced to the defaults' types, a logical option takes a string (split_pass "disagree"), unknown keys warn
  tf3 = tempfile(fileext = ".yaml")
  writeLines(c("seed: 3", "tumour:", "  split_pass: \"disagree\"", "  em_rounds: 3", "  confirm_null: generic",
               "normal:", "  n_draws: 500", "  pool_loo: false"), tf3)
  p4 = caller_params(tf3)
  expect_equal(p4$seed, 3)
  expect_identical(p4$tumour$split_pass, "disagree")
  expect_identical(p4$tumour$em_rounds, 3)
  expect_identical(p4$tumour$confirm_null, "generic")
  expect_identical(p4$tumour$ref_null, clone_defaults()$ref_null)
  expect_equal(p4$normal$n_draws, 500); expect_false(p4$normal$pool_loo); expect_true(p4$normal$pool_standardize)
  writeLines(c("tumour:", "  nope: 1"), tf3)
  expect_warning(caller_params(tf3), "nope")
  # params.yaml written by write_lasco reads back to the same parameters
  tf2 = tempfile(fileext = ".yaml")
  writeLines(yaml_lines(caller_defaults()), tf2)
  expect_equal(caller_params(tf2), caller_defaults())
})

test_that("the gain gate arguments of caller_normal() round-trip through caller.yaml and params.yaml", {
  pf = caller_params()
  expect_identical(pf$normal$gain_gate, "dl")
  expect_identical(pf$normal$gain_gate_q, 0.95)
  tf = tempfile(fileext = ".yaml")
  writeLines(c("normal:", "  gain_gate: \"z\"", "  gain_gate_q: 0.99"), tf)
  p = caller_params(tf)
  expect_identical(p$normal$gain_gate, "z")
  expect_identical(p$normal$gain_gate_q, 0.99)
  expect_identical(p$normal$gain_min_dl, 0)
  y = parse_simple_yaml(readLines(tf))                          # the fallback parser reads the block the same way
  expect_equal(block_params(y$normal, normal_arg_defaults(), "normal"), p$normal)
  tf2 = tempfile(fileext = ".yaml")                             # params.yaml of a run reads back
  writeLines(yaml_lines(p), tf2)
  expect_equal(caller_params(tf2)$normal, p$normal)
})

test_that("multiplet_table normalises vectors, files and multiplet score tables", {
  expect_equal(multiplet_table(c("a", "b")), data.table(cell = c("a", "b"), prob = 1))
  expect_null(multiplet_table(NULL))
  e0 = data.table(cell = c("a", "b", "c"), clean_singlet = c(TRUE, FALSE, NA))
  expect_equal(multiplet_table(e0)$prob, c(0, 1, 0))
  expect_equal(multiplet_table(data.table(cell = "a", prob = 0.3))$prob, 0.3)
  tf = tempfile(); writeLines(c("x", "y"), tf)
  expect_equal(multiplet_table(tf)$cell, c("x", "y"))
})

test_that("call_scn runs end to end on sim_norm_f (normal mode) in under 2 minutes", {
  res = norm_result()
  expect_s3_class(res, "lasco")
  expect_equal(res$mode, "normal")
  expect_lt(call_cache$norm_min, 2)
  expect_equal(nrow(res$cells), nrow(res$feature_info$cells))
  expect_true(all(c("cell", "qc", "stratum", "fold", "null_cell", "n_calls") %in% names(res$cells)))
  check_calls(res$calls); check_thresholds(res$thresholds)
  expect_true(all(c("cell", "pool") %in% res$calls$level))
  expect_true(any(res$pools$kind == "knn"))                         # chromatin embedding -> kNN pools
  expect_equal(nrow(res$embedding), nrow(res$cells))
  # truth: every reportable chr8 gain / chr1p loss / chr21 gain call is on a carrier, and most carriers are found
  tr = sim_norm_f$truth
  cells = sim_norm_f$scn$cells$cell
  car = lapply(tr$carriers, function(n) unique(cells[tr$nuclei$cell[n]]))
  mult = tr$cells[multiplet == TRUE, cell]
  cl = res$calls[level == "cell" & called & reportable]
  for (k in list(list("chr1p", "loss", 1), list("chr8", "gain", 2), list("chr21", "gain", 4))) {
    got = unique(cl[region == k[[1]] & state == k[[2]], cell])
    expect_true(all(got %in% car[[k[[3]]]]), info = k[[1]])
    # chr21: recall over the singlet carriers (in a multiplet barcode one of two or three nuclei carries the event)
    rc = if (k[[1]] == "chr21") setdiff(car[[k[[3]]]], mult) else car[[k[[3]]]]
    expect_gte(length(intersect(got, rc)) / length(rc), 0.7)
  }
  # null false calls: rates per class x stratum + "all", per-cell false events
  expect_true(all(c("class", "stratum", "n_null", "n_called", "per_1000") %in% names(res$false_calls)))
  expect_true("all" %in% res$false_calls$stratum)
  expect_equal(res$false_events$state, c("any", "loss", "gain", "cnloh"))
  expect_true(any(grepl("^call_scn normal", res$notes)))
  expect_true("centromeres: table" %in% res$notes)                       # a centromere table was given to the feature step
  # false-event accounting (event_fdr): p / q on the tested cell rows, null_cell / q on the events, expected false
  expect_true(all(c("p", "q", "null_borrowed") %in% names(res$calls)))
  expect_true(all(is.na(res$calls[level == "pool", q])))
  expect_true(all(c("null_cell", "p", "q", "null_borrowed") %in% names(res$events)))
  ce = res$events[level == "cell"]
  expect_false(anyNA(ce$q))
  expect_equal(ce$null_cell, ce$cell %in% res$cells[null_cell == TRUE, cell])
  expect_true(all(ce[chrom == "chrX", null_borrowed]))
  expect_true(all(c("class", "state", "chrom_group", "expected_false_calls", "expected_false_events") %in% names(res$expected_false)))
  expect_equal(sum(res$expected_false$n_events), nrow(ce))
  expect_null(res$null_check)
})

test_that("write_lasco writes every file, read_lasco round-trips, lasco_summary has the headline rows", {
  res = norm_result()
  out = file.path(tempdir(), "callscn_out")
  unlink(out, recursive = TRUE)
  files = write_lasco(res, out, write_scores = TRUE)
  want = c("cells.tsv", "calls.tsv", "pooled_calls.tsv", "events.tsv", "thresholds.tsv", "null_fit.tsv", "false_calls.tsv",
           "false_events.tsv", "expected_false.tsv", "regions.tsv", "summary.tsv", "result.rds", "params.yaml", "NOTES.md", "scores.tsv.gz")
  expect_true(all(file.exists(file.path(out, want))))
  expect_setequal(names(files), want)
  ct = fread(file.path(out, "cells.tsv"))
  expect_equal(names(ct)[1:6], c("cell", "qc", "stratum", "fold", "null_cell", "n_calls"))
  expect_equal(nrow(ct), nrow(res$cells))
  calls = fread(file.path(out, "calls.tsv"))
  expect_true(all(calls$called) && all(calls$level == "cell"))
  expect_equal(nrow(calls), res$calls[level == "cell" & called == TRUE, .N])
  expect_equal(nrow(fread(file.path(out, "pooled_calls.tsv"))), res$calls[level == "pool" & called == TRUE, .N])
  nf = fread(file.path(out, "null_fit.tsv"))
  expect_true(all(c("depth_t", "allelic_rho") %in% nf$kind))
  expect_equal(nf[kind == "allelic_rho", rho], res$null_fit$rho)
  expect_equal(caller_params(file.path(out, "params.yaml")), res$params)
  # params records the caller_normal() arguments of the run (defaults filled in)
  expect_equal(res$params$normal$n_draws, 20000)
  expect_true(res$params$normal$pool_loo)
  expect_setequal(names(res$params$normal), names(normal_arg_defaults()))
  expect_true(any(grepl("## Summary", readLines(file.path(out, "NOTES.md")))))
  back = read_lasco(out)
  expect_s3_class(back, "lasco")
  expect_equal(back$calls, res$calls)
  expect_equal(back$cells, res$cells)
  expect_equal(back$thresholds, res$thresholds)
  expect_equal(back$events, res$events)
  expect_null(back$scores); expect_null(back$features)
  expect_equal(read_lasco(file.path(out, "result.rds"))$mode, "normal")
  expect_error(read_lasco(tempfile()), "no result.rds")
  # a result.rds written under an earlier package name (class "scphasedcn": releases 0.1.0 and 0.1.1; "scncall": the
  # builds before 0.1.0) reads back as lasco, prints and writes
  f_old = tempfile(fileext = ".rds")
  for (cls in c("scphasedcn", "scncall")) {
    old = readRDS(file.path(out, "result.rds")); class(old) = cls
    saveRDS(old, f_old)
    back_old = read_lasco(f_old)
    expect_s3_class(back_old, "lasco")
    expect_false(inherits(back_old, cls))
    expect_equal(back_old$calls, res$calls)
    expect_output(print(back_old), "<lasco> mode: normal")
    out_old = file.path(tempdir(), paste0("callscn_out_legacy_", cls))
    unlink(out_old, recursive = TRUE)
    write_lasco(old, out_old)                         # write_lasco() relabels an old object too
    expect_s3_class(readRDS(file.path(out_old, "result.rds")), "lasco")
    expect_equal(read_lasco(out_old)$calls, res$calls)
  }
  saveRDS(list(a = 1), f_old)
  expect_error(read_lasco(f_old), "not a lasco object")

  sm = lasco_summary(res)
  expect_equal(names(sm), c("section", "item", "value", "n", "note"))
  expect_true(all(c("cells", "calls", "false_calls", "false_events", "events") %in% sm$section))
  expect_equal(sm[item == "cells", value], nrow(res$cells))
  expect_equal(sm[item == "null_cells", value], sum(res$cells$null_cell))
  expect_equal(sm[item == "pooled_calls", value], res$calls[level == "pool", sum(called)])
  expect_equal(sm[section == "calls", sum(value)], res$calls[called == TRUE, .N])
  expect_equal(sm[item == "arm_calls_per_null_cell|any", value], res$false_events[state == "any", arm_calls_per_cell])
  expect_true(all(c("pooled_calls|type", "pooled_calls|knn") %in% sm$item))
  # the false-event headline rows
  expect_true(all(c("cell_events_in_null_cells", "expected_false_cell_events", "expected_false_cell_event_fraction",
                    "cell_events_q_below_0.05", "empirical_p_floor") %in% sm[section == "events", item]))
  expect_equal(sm[item == "expected_false_cell_events", value], sum(res$expected_false$expected_false_events))
  expect_equal(sm[item == "cell_events_in_null_cells", value], res$events[level == "cell", sum(null_cell)])
  # the q count is of events at a row-level q, and its note says so
  expect_equal(sm[item == "cell_events_q_below_0.05", value], res$events[level == "cell", sum(q < 0.05, na.rm = TRUE)])
  expect_match(sm[item == "cell_events_q_below_0.05", note], "descriptive only: not a false discovery rate and not a filter", fixed = TRUE)
  expect_equal(sm[item == "expected_false_reportable_cell_calls", section], "calls")
  ef = fread(file.path(out, "expected_false.tsv"))
  expect_equal(nrow(ef), nrow(res$expected_false))
  expect_true(all(c("null_cell", "q") %in% names(fread(file.path(out, "events.tsv")))))
  expect_false(file.exists(file.path(out, "null_selection_check.tsv")))
})

test_that("read_lasco: data.tables kept as attributes are restored too", {
  inner = data.table(z = 1:2)
  obj = structure(list(null_check = data.table(y = 1:3), notes = structure(list(n = 1), tab = data.table(w = 1))),
                  class = "lasco")
  setattr(obj$null_check, "halves", inner)
  out = file.path(tempdir(), "callscn_out_selfref_attr")
  dir.create(out, showWarnings = FALSE)
  saveRDS(obj, file.path(out, "result.rds"))
  back = read_lasco(out)
  expect_s3_class(back, "lasco")
  expect_identical(names(back), names(obj))
  add_col = function(d) d[, tmp_selfref := 1L]
  for (d in list(back$null_check, attr(back$null_check, "halves"), attr(back$notes, "tab"))) {
    expect_gt(truelength(d), 0)
    add_col(d)
    expect_true("tmp_selfref" %in% names(d))
  }
  expect_true(identical(attr(read_lasco(out)$null_check, "halves"), inner))
})

test_that("read_lasco: the data.tables read back are identical to the written ones and take := by reference", {
  res = norm_result()
  out = file.path(tempdir(), "callscn_out_selfref")
  unlink(out, recursive = TRUE)
  write_lasco(res, out)
  back = read_lasco(out)
  # identical(), not expect_identical(): waldo does not compare the .internal.selfref attribute
  expect_true(identical(back$calls, res$calls))
  add_col = function(d) d[, tmp_selfref := 1L]
  dt_paths = function(x, path = character()) {
    if (is.data.table(x)) return(list(path))
    if (!is.list(x) || is.data.frame(x)) return(list())
    do.call(c, lapply(names(x), function(n) dt_paths(x[[n]], c(path, n))))
  }
  paths = dt_paths(unclass(back))
  expect_true(all(c("cells", "calls", "events", "thresholds", "regions") %in% vapply(paths, `[`, "", 1)))
  expect_true(any(lengths(paths) > 1))
  for (p in paths) {
    lab = paste(p, collapse = "$")
    d = back[[p]]
    expect_true(identical(d, res[[p]]), label = lab)
    expect_true(truelength(d) > 0, label = lab)
    expect_no_warning(add_col(d))
    expect_true("tmp_selfref" %in% names(d), label = lab)
  }
})

test_that("call_scn takes precomputed features, explicit null cells and multiplets", {
  res = norm_result()
  fe = list(long = copy(res$features), regions = res$regions, cells = res$feature_info$cells, use = res$feature_info$use,
            phasing = res$feature_info$phasing, notes = character())
  nulls = res$cells[null_cell == TRUE, cell][1:120]
  mult = res$cells$cell[1:5]
  r2 = call_scn(sim_dir("sim_norm_f"), "normal", features = fe, null_cells = nulls, multiplets = mult, embedding = FALSE,
                verbose = FALSE, keep_scores = FALSE)
  expect_setequal(r2$cells[null_cell == TRUE, cell], setdiff(nulls, mult))
  expect_true(all(r2$cells[cell %in% mult, multiplet]))
  expect_null(r2$scores)
  expect_false(any(r2$pools$kind == "knn"))
  expect_false(any(r2$pools$cell %in% mult))
  # normal mode: `groups` is ignored with a warning; caller_args override the params' normal: block and are recorded
  prm = caller_defaults(); prm$normal = utils::modifyList(normal_arg_defaults(), list(n_draws = 3000, pool_loo = FALSE))
  expect_warning(r3 <- call_scn(sim_dir("sim_norm_f"), "normal", features = fe, null_cells = nulls, embedding = FALSE, groups = "x",
                                params = prm, caller_args = list(n_draws = 2000), verbose = FALSE, keep_scores = FALSE),
                 "tumour mode only")
  expect_equal(r3$params$normal$n_draws, 2000)
  expect_false(r3$params$normal$pool_loo)
  expect_true(any(grepl("called on s_comb", r3$notes)))
  expect_null(r3$params$tumour)
})

test_that("call_scn records the centromere table of its feature step as an absolute path, also under an abbreviated name", {
  # the feature step (with the arguments of cell_features()) returns the features of the default run, recording the
  # table it was given as cell_features() does: only the run note is under test
  fe = norm_features()
  mock = cell_features
  body(mock) = quote({ f = copy(fe); f$centromeres = normalizePath(centromeres, mustWork = FALSE); f })
  environment(mock) = environment()
  local_mocked_bindings(cell_features = mock)
  cen = file.path(tempdir(), "callscn_cen_abbrev.tsv")
  fwrite(cs_centromeres(sim_norm_f$scn$bins), cen, sep = "\t")
  owd = setwd(tempdir())
  r = tryCatch(call_scn(sim_dir("sim_norm_f"), "normal", sex = "female", embedding = FALSE, keep_scores = FALSE, verbose = FALSE,
                        cen = basename(cen)), finally = setwd(owd))
  expect_true(paste0("centromeres: ", normalizePath(cen)) %in% r$notes, info = paste(r$notes, collapse = "\n"))
})

test_that("call_scn records the centromere table of precomputed features and the absolute path of their .rds", {
  # features built on a table given as a path, read from an .rds given as a relative path
  cen = file.path(tempdir(), "callscn_cen_pre.tsv")
  fe = norm_features()
  fe$centromeres = normalizePath(cen, mustWork = FALSE)
  frds = file.path(tempdir(), "callscn_pre_features.rds")
  saveRDS(fe, frds)
  owd = setwd(tempdir())
  r = tryCatch(call_scn(sim_dir("sim_norm_f"), "normal", features = basename(frds), embedding = FALSE, keep_scores = FALSE, verbose = FALSE),
               finally = setwd(owd))
  expect_true(paste0("features: ", normalizePath(frds)) %in% r$notes, info = paste(r$notes, collapse = "\n"))
  expect_identical(r$feature_info$path, normalizePath(frds))
  # the stamp of the file read (size, modification time in UTC to the second), the note after the `features:` one
  fi = file.info(frds)
  stamp = sprintf("%.0f bytes, modified %s", fi$size, format(fi$mtime, "%F %T", tz = "UTC"))
  expect_identical(r$notes[grep("^features: ", r$notes) + 1L], paste0("features_file: ", stamp))
  expect_identical(r$feature_info$file, stamp)
  # the note of the features' table, in the place of the note of a computed feature step (after the multiplets)
  k = grep("^centromeres: ", r$notes)
  expect_identical(r$notes[k], paste0("centromeres: ", fe$centromeres))
  expect_identical(k, grep("^multiplets: ", r$notes) + 1L)
  expect_true(paste0("centromeres: ", fe$centromeres) %in% r$run$inputs)
  # features built on a table given in R
  r2 = call_scn(sim_dir("sim_norm_f"), "normal", features = norm_features(), embedding = FALSE, keep_scores = FALSE, verbose = FALSE)
  expect_true("centromeres: table" %in% r2$notes, info = paste(r2$notes, collapse = "\n"))
  # a features object: no file, so no stamp
  expect_true("features: computed" %in% r2$notes)
  expect_false(any(grepl("^features_file:", r2$notes)))
  expect_null(r2$feature_info$file)
})

test_that("call_scn with mask_f0 runs the bias mask pass and records it; depth is untouched", {
  res = norm_result()
  expect_null(res$null_fit$allelic_mask)                                  # default: no mask pass
  # the features of the default run (the mask pass starts from them; their parameters do not depend on the mask keys)
  # (features that do not record their centromere table, as those built before cell_features() recorded it, and a
  # centromere table given with them, which is not used: a warning, and no centromeres run note)
  fe0 = norm_features()
  fe0$centromeres = NULL
  expect_warning(r <- call_scn(sim_dir("sim_norm_f"), "normal", features = fe0, verbose = FALSE,
                               params = modifyList(caller_defaults(), list(mask_f0 = TRUE)),
                               centromeres = cs_centromeres(sim_norm_f$scn$bins)),
                 "these inputs of the feature step are not used: centromeres (...)", fixed = TRUE)
  expect_false(any(grepl("^centromeres:", r$notes)))
  am = r$null_fit$allelic_mask
  expect_true(all(c("f0", "d0", "z_f0", "masked_rho", "masked_f0") %in% names(am)))
  expect_identical(am$masked, am$masked_f0)                               # mask_allelic off: the bias rule alone
  expect_true(all(am$chrom %in% AUTOSOMES_CALLER))
  expect_true(any(grepl("allelic mask: .*bias rule .*: \\d+", r$notes)))
  # sim_norm_f has no shared allelic bias: nothing is masked at the default thresholds and the calls are those of
  # the default run
  expect_equal(sum(am$masked), 0)
  expect_identical(r$features$z, res$features$z)
  expect_identical(r$calls, res$calls)
  # both rules on, the bias rule forced to fire (thresholds below the simulation's noise): the union is masked,
  # the run notes give the count per rule, the allele votes of the masked tiles are gone, depth is untouched and
  # the truth checks of the default run still hold
  prm = modifyList(caller_defaults(), list(mask_allelic = TRUE, mask_f0 = TRUE, mask_f0_mad = 1.5, mask_f0_min = 0.005))
  r2 = call_scn(sim_dir("sim_norm_f"), "normal", features = norm_features(), verbose = FALSE, params = prm)
  am2 = r2$null_fit$allelic_mask
  expect_gt(sum(am2$masked_f0), 0)
  expect_identical(am2$masked, am2$masked_rho | am2$masked_f0)
  nt = regmatches(r2$notes, regexpr("overdispersion rule [^;]*: \\d+; bias rule [^;]*: \\d+", r2$notes))
  expect_length(nt, 1)
  expect_equal(as.integer(regmatches(nt, gregexpr("\\d+(?=$|;)", nt, perl = TRUE))[[1]]), c(sum(am2$masked_rho), sum(am2$masked_f0)))
  mt = am2[masked == TRUE, tile]
  expect_true(all(r2$features[region %in% mt, n_hap] == 0))
  expect_gt(res$features[region %in% mt, sum(n_hap)], 0)
  expect_identical(r2$features$z, res$features$z)
  tr = sim_norm_f$truth
  cells = sim_norm_f$scn$cells$cell
  car = lapply(tr$carriers, function(n) unique(cells[tr$nuclei$cell[n]]))
  mult = tr$cells[multiplet == TRUE, cell]
  cl = r2$calls[level == "cell" & called & reportable]
  for (k in list(list("chr1p", "loss", 1), list("chr8", "gain", 2), list("chr21", "gain", 4))) {
    got = unique(cl[region == k[[1]] & state == k[[2]], cell])
    expect_true(all(got %in% car[[k[[3]]]]), info = k[[1]])
    rc = if (k[[1]] == "chr21") setdiff(car[[k[[3]]]], mult) else car[[k[[3]]]]     # chr21: singlet carriers, as above
    expect_gte(length(intersect(got, rc)) / length(rc), 0.7)
  }
  # the reportable cell calls on chromosomes without a masked tile are those of the default run (here 5 tiles of
  # chr1, chr2 and chr22 are masked; the 56 calls elsewhere are unchanged)
  key = function(x) x[level == "cell" & called & reportable & !chrom %in% am2[masked == TRUE, chrom], paste(cell, region, state)]
  expect_gt(length(key(res$calls)), 0)
  expect_setequal(key(r2$calls), key(res$calls))
})

test_that("call_scn does not apply the bias rule (mask_f0) under mirrored orientation: noted, warned, results unchanged", {
  cen = cs_centromeres(sim_norm_f$scn$bins)
  f = suppressWarnings(cell_features(sim_dir("sim_norm_f"), sex = "female", centromeres = cen, phasing = "mirrored"))
  expect_identical(features_orientation(f), "mirrored")
  # thresholds at zero: under mirrored orientation about half the tiles would be bias outliers if the rule ran
  prm = modifyList(caller_defaults(), list(mask_f0 = TRUE, mask_f0_mad = 0, mask_f0_min = 0))
  # every normal-mode run on mirrored features also warns that this orientation is a diagnostic; collect the warnings
  run = function(p) call_w(sim_dir("sim_norm_f"), "normal", features = f, params = p, embedding = FALSE, verbose = FALSE)
  x1 = run(prm); r1 = x1$r
  expect_length(grep("mask_f0.*mirrored", x1$w), 1L)
  x0 = run(caller_defaults()); r0 = x0$r
  expect_false(any(grepl("mask_f0", x0$w)))
  expect_null(r1$null_fit$allelic_mask)                                   # no tile masked, no mask pass
  expect_equal(sum(grepl("bias rule \\(mask_f0\\) not applied: under mirrored orientation", r1$notes)), 1)
  expect_false(any(grepl("mask_f0", r0$notes)))
  for (k in c("features", "scores", "thresholds", "calls", "events", "pools", "null_fit", "false_calls", "false_events"))
    expect_identical(r1[[k]], r0[[k]], info = k)
  # the overdispersion rule still runs under mirrored orientation; the bias rule is not part of it
  x2 = run(modifyList(prm, list(mask_allelic = TRUE))); r2 = x2$r
  expect_equal(sum(grepl("mask_f0", x2$w)), 1)                             # warned once
  expect_identical(r2$null_fit$allelic_mask$masked, r2$null_fit$allelic_mask$masked_rho)
  # the orientation of a features object without `phasing`: from its long table
  expect_identical(features_orientation(list(long = f$long)), "mirrored")
  l2 = copy(f$long)[allelic_ok %in% TRUE, orient := "pseudobulk"]
  expect_true(is.na(features_orientation(list(long = l2))))
})

test_that("call_scn with both allelic masks on a run without any allele votes: nothing masked, depth-only with one warning", {
  # an unphased extraction: no molecule vote and nA = nB = n_hap = 0 on every row; caller_normal warns and runs
  # depth-only, and the mask pass (mask_allelic, mask_f0) has no tile to assess
  f = norm_features()
  f$long[, `:=`(nA = 0, nB = 0, n_hap = 0)]
  if ("f" %in% names(f$long)) f$long[, f := NA_real_]
  f$votes = f$votes[0]
  run = function(p) {
    ws = character()
    r = withCallingHandlers(call_scn(sim_dir("sim_norm_f"), "normal", features = f, params = p, embedding = FALSE, verbose = FALSE),
                            warning = function(w) { ws <<- c(ws, conditionMessage(w)); invokeRestart("muffleWarning") })
    list(r = r, ws = ws)
  }
  x = run(modifyList(caller_defaults(), list(mask_allelic = TRUE, mask_f0 = TRUE)))
  x0 = run(caller_defaults())
  expect_length(grep("no allele votes", x$ws), 1)
  expect_false(any(grepl("mask", x$ws)))
  am = x$r$null_fit$allelic_mask
  expect_gt(nrow(am), 0)
  expect_false(any(am$assessed))
  expect_false(any(am$masked))
  expect_true(any(grepl("allelic mask: 0 of 0 assessed 5 Mb tiles masked", x$r$notes)))
  expect_true(any(grepl("no allele votes", x$r$notes)))
  expect_gt(nrow(x$r$calls), 0)
  expect_identical(x$r$calls, x0$r$calls)
})

test_that("call_scn(null_check = TRUE) adds the selection check and changes no call, event, threshold or cell", {
  res = norm_result()
  fe = list(long = copy(res$features), regions = res$regions, cells = res$feature_info$cells, use = res$feature_info$use,
            phasing = res$feature_info$phasing, notes = character())
  nulls = res$cells[null_cell == TRUE, cell]
  ra = call_scn(sim_dir("sim_norm_f"), "normal", features = fe, null_cells = nulls, embedding = FALSE, verbose = FALSE)
  # no warning: a class without null rows on one half has no threshold in that half's pass by design
  expect_no_warning({
    rb = call_scn(sim_dir("sim_norm_f"), "normal", features = fe, null_cells = nulls, embedding = FALSE, verbose = FALSE,
                  null_check = TRUE)
  })
  for (k in c("calls", "events", "thresholds", "cells", "expected_false", "false_calls")) expect_equal(rb[[k]], ra[[k]], info = k)
  nc = rb$null_check
  expect_true(all(c("class", "stratum", "per_1000", "lo_per_1000", "hi_per_1000", "insample_per_1000", "cv_per_1000") %in% names(nc)))
  expect_equal(nrow(attr(nc, "halves")), 2)
  expect_equal(nc[class == "arm" & stratum == "all", cv_per_1000], rb$false_calls[class == "arm" & stratum == "all", per_1000])
  expect_true(any(grepl("^null selection check", rb$notes)))
  # the pre-existing columns equal a plain caller_normal() run on the same inputs (event_fdr only adds columns)
  long = copy(fe$long)[, null_cell := cell %in% nulls]
  direct = caller_normal(long, params = caller_defaults(), regions = fe$regions, null_cells = "features")
  expect_equal(rb$calls[, names(direct$calls), with = FALSE], direct$calls)
  expect_equal(rb$events[, names(direct$events), with = FALSE], direct$events)
  expect_equal(rb$thresholds, direct$thresholds)
  expect_equal(rb$cells[, names(direct$cells), with = FALSE], direct$cells)
  out = file.path(tempdir(), "callscn_nullcheck")
  unlink(out, recursive = TRUE)
  write_lasco(rb, out)
  expect_equal(nrow(fread(file.path(out, "null_selection_check.tsv"))), nrow(nc))
  sm = lasco_summary(rb)
  expect_true(all(paste0(nc[stratum == "all", class], "|per_1000") %in% sm[section == "null_check", item]))
})

test_that("scn_embedding is reproducible (seeded truncated SVD) and named by cell", {
  res = norm_result()
  d = sim_dir("sim_norm_f")
  e1 = scn_embedding(d, res$cells$cell, res$feature_info$use)
  expect_equal(rownames(e1), res$cells$cell)
  expect_identical(e1, scn_embedding(d, res$cells$cell, res$feature_info$use))
  expect_identical(e1, res$embedding)
})

# the cached simulations and runs serve this file only: free them for the next test file of this process
rm(list = ls(call_cache), envir = call_cache)
