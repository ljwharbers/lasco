# test-call-scn-phasing.R: call_scn()'s phasing checks: block-only, mixed and chromosome-scale phasing, forced and
# mirrored orientation, and runs without allele votes (normal and tumour mode). Fixtures: helper-call-scn.R.

# a simulation written with the phase sets of `chroms` replaced: `block` bp read-backed blocks (orientation kept), or
# one phase set per chromosome (block = NULL), e.g. a hybrid phase with one chromosome left in blocks
rephased_dir = function(name, chroms, block = NULL) {
  key = paste0(name, "_", paste(chroms, collapse = "_"), "_", if (is.null(block)) "chrom" else format(block), "_dir")
  if (is.null(call_cache[[key]])) {
    s = get(name)
    s$fragments = copy(s$fragments)
    if (is.null(block)) s$fragments[chrom %in% chroms & ps > 0, ps := min(ps), by = chrom]
    else s$fragments[chrom %in% chroms & ps > 0, ps := as.integer(floor(start / block) * block + 1)]
    d = file.path(tempdir(), paste0("callscn_", sub("_dir$", "", key)))
    unlink(d, recursive = TRUE)
    invisible(capture.output(suppressMessages(write_sim_dataset(s, d))))
    call_cache[[key]] = d
  }
  call_cache[[key]]
}

# sim_norm_blk (block-only phasing) called in normal mode without embedding, with its warnings: list(r, w); the same run
# in two blocks
blk_auto = function() {
  if (is.null(call_cache$blk_auto))
    call_cache$blk_auto = call_w(sim_dir("sim_norm_blk"), "normal", sex = "female", centromeres = cs_centromeres(sim_norm_blk$scn$bins),
                                 embedding = FALSE, verbose = FALSE, keep_scores = FALSE)
  call_cache$blk_auto
}

test_that("normal mode warns on block-only phasing (loo orientation), not on chromosome-wide phasing", {
  # sim_norm_f: one phase set per chromosome -> chromosome orientation, no warning, no run note
  res = norm_result()
  expect_equal(unname(res$feature_info$phasing), c("chromosome", "chromosome"))
  expect_false(any(grepl("block phasing", call_cache$norm_warnings)))
  expect_false(any(grepl("block phasing", res$notes)))
  pc0 = res$feature_info$phasing_chrom
  expect_s3_class(pc0, "data.table")
  expect_setequal(pc0$chrom, unique(sim_norm_f$scn$bins$chrom))
  expect_equal(unique(pc0$regime), "chromosome")
  expect_false(any(grepl("while the run's regime", res$notes, fixed = TRUE)))
  # sim_norm_blk: unoriented 200 kb blocks -> loo orientation -> one warning and a run note that reaches NOTES.md
  s = sim_norm_blk
  d = sim_dir("sim_norm_blk")
  x = blk_auto()
  r = x$r
  w = x$w
  hit = grepl("normal mode on block phasing", w)
  expect_equal(sum(hit), 1L)
  expect_match(w[hit], "lasco-inputs", fixed = TRUE)
  expect_match(w[hit], "lasco hybrid-phase", fixed = TRUE)
  expect_equal(unname(r$feature_info$phasing), c("block", "loo"))
  pc = r$feature_info$phasing_chrom
  expect_s3_class(pc, "data.table")
  expect_equal(anyDuplicated(pc$chrom), 0L)
  expect_setequal(pc$chrom, unique(s$scn$bins$chrom))
  expect_true(all(pc$n_votes > 0))
  expect_equal(unique(pc$regime), "block")
  expect_true(any(grepl("phasing per chromosome", r$feature_info$notes)))
  expect_equal(sum(grepl("normal mode on block phasing", r$notes)), 1L)
  out = file.path(tempdir(), "callscn_blk")
  unlink(out, recursive = TRUE)
  write_lasco(r, out)
  expect_true(any(grepl("normal mode on block phasing", readLines(file.path(out, "NOTES.md")))))
  expect_equal(read_lasco(out)$feature_info$phasing_chrom, pc)
  # the note follows the features' phasing record: precomputed block features warn too, tumour mode never
  expect_null(phasing_run_note(c(detected = "block", orientation = "loo"), "tumour"))
  expect_null(phasing_run_note(c(detected = "chromosome", orientation = "chromosome"), "normal"))
  expect_null(phasing_run_note(c(detected = "block", orientation = "mirrored"), "normal"))
  expect_null(phasing_run_note(NULL, "normal"))
  expect_type(phasing_run_note(c(detected = "block", orientation = "block"), "normal"), "character")
  # `phasing` is checked up front
  expect_error(call_scn(d, "normal", phasing = "bogus"), "should be one of")
})

test_that("chromosomes left in blocks under chromosome-scale phasing reach the run notes and NOTES.md", {
  s = sim_norm_f
  x = call_w(rephased_dir("sim_norm_f", "chr22", block = 2e5), "normal", sex = "female", centromeres = cs_centromeres(s$scn$bins),
             embedding = FALSE, verbose = FALSE, keep_scores = FALSE)
  call_cache$mixed = x
  r = x$r
  expect_equal(unname(r$feature_info$phasing), c("chromosome", "chromosome"))
  pc = r$feature_info$phasing_chrom
  expect_equal(pc[regime == "block", chrom], "chr22")
  expect_setequal(pc[regime == "chromosome", chrom], setdiff(unique(s$scn$bins$chrom), "chr22"))
  msg = "chr22 phased in blocks while the run's regime is chromosome"
  expect_equal(sum(grepl(msg, r$notes, fixed = TRUE)), 1L)
  # the note says what chromosome orientation does to the blocks (summed unoriented); not under loo
  expect_match(r$notes[grepl(msg, r$notes, fixed = TRUE)], "attenuates or cancels their allele signal", fixed = TRUE)
  pcb = data.table(chrom = c("chr1", "chr2"), n_votes = c(100, 80), n_ps = c(1L, 40L), k = c(1L, 30L),
                   regime = c("chromosome", "block"))
  expect_false(grepl("attenuates", phasing_mixed_note(pcb, "block", "loo"), fixed = TRUE))
  expect_match(phasing_mixed_note(pcb, "block", "loo"), "chr1 phased chromosome-wide", fixed = TRUE)
  out = file.path(tempdir(), "callscn_mixed")
  unlink(out, recursive = TRUE)
  write_lasco(r, out)
  expect_equal(sum(grepl(msg, readLines(file.path(out, "NOTES.md")), fixed = TRUE)), 1L)
})

test_that("chromosome orientation on block phasing and mirrored orientation in normal mode warn", {
  s = sim_norm_blk
  d = sim_dir("sim_norm_blk")
  run = function(ph) call_w(d, "normal", sex = "female", centromeres = cs_centromeres(s$scn$bins), embedding = FALSE,
                            verbose = FALSE, keep_scores = FALSE, phasing = ph)
  forced = 'phasing = "chromosome" on block phasing'
  mirr = 'normal mode with phasing = "mirrored"'
  # `chromosome` forced on unoriented blocks: one warning, one run note in NOTES.md
  x = run("chromosome")
  expect_equal(unname(x$r$feature_info$phasing), c("block", "chromosome"))
  hit = grepl(forced, x$w, fixed = TRUE)
  expect_equal(sum(hit), 1L)
  expect_match(x$w[hit], "carries no signal", fixed = TRUE)
  expect_false(any(grepl(mirr, x$w, fixed = TRUE)))
  out = file.path(tempdir(), "callscn_forced")
  unlink(out, recursive = TRUE)
  write_lasco(x$r, out)
  expect_equal(sum(grepl(forced, readLines(file.path(out, "NOTES.md")), fixed = TRUE)), 1L)
  # `mirrored`: one warning, one run note
  y = run("mirrored")
  hit = grepl(mirr, y$w, fixed = TRUE)
  expect_equal(sum(hit), 1L)
  expect_match(y$w[hit], "not calibrated for calling", fixed = TRUE)
  expect_false(any(grepl(forced, y$w, fixed = TRUE)))
  expect_equal(sum(grepl(mirr, y$r$notes, fixed = TRUE)), 1L)
  # valid cases are silent: auto on chromosome-wide phasing (sim_norm_f) and on blocks (loo note only), chromosome
  # requested on chromosome-wide phasing
  res = norm_result()
  expect_false(any(grepl(paste0(forced, "|", mirr), call_cache$norm_warnings)))
  z = blk_auto()                                                        # = run("auto")
  expect_false(any(grepl(forced, z$w, fixed = TRUE) | grepl(mirr, z$w, fixed = TRUE)))
  expect_length(phasing_orientation_notes(res$feature_info$phasing, res$feature_info$phasing_chrom, "normal", "chromosome"), 0L)
  # one chromosome in blocks: `chromosome` requested names it, `auto` does not warn
  pc = data.table(chrom = c("chr1", "chr2", "chrX"), n_votes = c(100, 80, 40), n_ps = c(1L, 2L, 30L), k = c(1L, 1L, 20L),
                  regime = c("chromosome", "chromosome", "block"))
  ph = c(detected = "chromosome", orientation = "chromosome")
  n1 = phasing_orientation_notes(ph, pc, "normal", "chromosome")
  expect_length(n1, 1L)
  expect_match(n1, paste0(forced, " (chrX)"), fixed = TRUE)
  expect_length(phasing_orientation_notes(ph, pc, "normal", "auto"), 0L)
  expect_length(phasing_orientation_notes(ph, pc[regime == "chromosome"], "normal", "chromosome"), 0L)
  # tumour mode: the forced warning applies, mirrored is not flagged
  expect_length(phasing_orientation_notes(c(detected = "block", orientation = "chromosome"), NULL, "tumour", "chromosome"), 1L)
  expect_length(phasing_orientation_notes(c(detected = "block", orientation = "mirrored"), NULL, "tumour", "mirrored"), 0L)
})

test_that("tumour mode on chromosome-scale phasing warns once and notes it", {
  s = sim_tum2
  d = rephased_dir("sim_tum2", unique(s$scn$bins$chrom))
  cm = data.table(cell = s$scn$cells$cell, group = s$scn$cells$cell_type)
  # phase_span "off" pinned: the default "auto" caps these chromosome-scale phase sets (then block: no warning)
  x = call_w(d, "tumour", cell_meta = cm, cells = cm$cell, sex = "male", groups = "group", verbose = FALSE,
             centromeres = cs_centromeres(s$scn$bins), params = utils::modifyList(caller_defaults(), list(phase_span = "off")))
  expect_equal(x$r$feature_info$phasing[["detected"]], "chromosome")
  msg = "tumour mode on chromosome-scale phasing"
  hit = grepl(msg, x$w, fixed = TRUE)
  expect_equal(sum(hit), 1L)
  expect_match(x$w[hit], "cannot be re-oriented per clone", fixed = TRUE)
  out = file.path(tempdir(), "callscn_tum_chrom")
  unlink(out, recursive = TRUE)
  write_lasco(x$r, out)
  expect_equal(sum(grepl(msg, readLines(file.path(out, "NOTES.md")), fixed = TRUE)), 1L)
  expect_type(phasing_run_note(c(detected = "chromosome", orientation = "chromosome"), "tumour"), "character")
  expect_null(phasing_run_note(c(detected = "chromosome", orientation = "chromosome"), "tumour", phasing_chrom = data.table(chrom = character(), regime = character())))
})

# a simulation written without phase sets (ps = 0: an unphased extraction), so the run has no allele votes at all
unphased_dir = function(name) {
  key = paste0(name, "_unphased_dir")
  if (is.null(call_cache[[key]])) {
    s = get(name)
    s$fragments = copy(s$fragments)[, ps := 0L]
    d = file.path(tempdir(), paste0("callscn_", name, "_unphased"))
    unlink(d, recursive = TRUE)
    invisible(capture.output(suppressMessages(write_sim_dataset(s, d))))
    call_cache[[key]] = d
  }
  call_cache[[key]]
}

test_that("a run without allele votes: the phasing checks stay quiet (normal: depth-only calls; tumour: the caller's stop)", {
  s = sim_norm_f
  # phasing = "chromosome" requested: the check of block-phased chromosomes sees an empty per-chromosome table
  x = call_w(unphased_dir("sim_norm_f"), "normal", sex = "female", centromeres = cs_centromeres(s$scn$bins),
             phasing = "chromosome", verbose = FALSE)
  expect_s3_class(x$r, "lasco")
  expect_equal(nrow(x$r$feature_info$phasing_chrom), 0L)
  expect_equal(unname(x$r$feature_info$phasing[["orientation"]]), "chromosome")
  expect_length(grep("no allele votes", x$w), 1L)
  expect_false(any(grepl("block phasing|chromosome-scale phasing|phased in blocks|chromosome-wide", x$w)))
  expect_false(any(grepl("block phasing|chromosome-scale phasing|phased in blocks|chromosome-wide", x$r$notes)))
  out = file.path(tempdir(), "callscn_norm_unphased")
  unlink(out, recursive = TRUE)
  expect_no_error(write_lasco(x$r, out))
  # the other requested regimes on the same (empty) phasing record give no phasing note either
  pc = x$r$feature_info$phasing_chrom
  for (ori in c("loo", "chromosome")) {
    ph = c(detected = "chromosome", orientation = ori)
    expect_null(phasing_run_note(ph, "normal", pc))
    expect_length(phasing_orientation_notes(ph, pc, "normal", if (ori == "loo") "block" else "chromosome"), 0L)
    expect_null(phasing_mixed_note(pc, "chromosome", ori))
  }
  # tumour mode stops in the caller with its own message, not in the phasing code
  t2 = sim_tum2
  cm = data.table(cell = t2$scn$cells$cell, group = t2$scn$cells$cell_type)
  expect_error(suppressWarnings(call_scn(unphased_dir("sim_tum2"), "tumour", cell_meta = cm, cells = cm$cell, sex = "male",
                                         groups = "group", verbose = FALSE, centromeres = cs_centromeres(t2$scn$bins))),
               "caller_tumour: no allele votes")
})

# the cached simulations and runs serve this file only: free them for the next test file of this process
rm(list = ls(call_cache), envir = call_cache)
