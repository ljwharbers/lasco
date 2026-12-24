# test-retained-hap.R: the retained homolog of the per-cell loss and CN-LOH events of normal mode (retained_homolog(),
# events.tsv columns retained_hap, retained_frac, retained_votes; call_scn()).
# Fixtures: hand-made events, long table, votes and atoms; a small simulation on chromosome-scale phasing without
# switch errors (one phase set per chromosome) with a planted loss of haplotype A and a CN-LOH that keeps haplotype A.

# atoms of 1 Mb on chr1-chr3, chr8; votes of the cells (index into `cells`) per atom and phase set
rh_atoms = function() {
  ch = c(chr1 = 100, chr2 = 60, chr3 = 40, chr8 = 30)
  a = rbindlist(lapply(names(ch), function(c) data.table(chrom = c, start = (seq_len(ch[[c]]) - 1) * 1e6)))
  a[, `:=`(atom = seq_len(.N), end = start + 1e6, bin = seq_len(.N))]
  a[]
}
rh_case = function() {
  at = rh_atoms()
  cells = c("c1", "c2", "c3")
  ev = data.table(cell = c("c1", "c1", "c2", "c2", "c3", "pool1", "c3"),
                  chrom = c("chr8", "chr3", "chr8", "chr1", "chr2", "chr8", "chr3"),
                  start = c(0, 0, 0, 0, 0, 0, 0), end = c(30e6, 40e6, 30e6, 100e6, 60e6, 30e6, 40e6),
                  state = c("loss", "cnloh", "loss", "gain", "loss", "loss", "cnloh"),
                  top_region = c("chr8", "chr3", "chr8", "chr1", "chr2", "chr8", "chr3"),
                  score = 10, level = c(rep("cell", 5), "pool", "cell"), top_class = "chrom", n_regions = 1L)
  long = data.table(cell = c("c1", "c1", "c2", "c2", "c3", "c3"), region = c("chr8", "chr3", "chr8", "chr1", "chr2", "chr3"),
                    nA = c(20, 180, 98, 150, 20, 30), n_hap = 200, orient = c(rep("anchored", 5), "anchored"))
  # votes: one phase set per chromosome (ps = chromosome number), except chr2 of c3: two phase sets (blocks) of half
  # the votes each; c3 chr3: all but 2 of its votes in one set
  vv = function(ci, chr, n, ps) {
    a = at[chrom == chr]
    data.table(cell = ci, atom = a$atom, ps = ps, nA = n %/% nrow(a), nB = 0L)
  }
  votes = rbind(vv(1L, "chr8", 200, 8), vv(1L, "chr3", 200, 3), vv(2L, "chr8", 200, 8), vv(2L, "chr1", 200, 1),
                vv(3L, "chr2", 120, 2)[at$start[atom] < 30e6], vv(3L, "chr2", 120, 22)[at$start[atom] >= 30e6],
                vv(3L, "chr3", 400, 3), vv(3L, "chr3", 40, 33)[1:2])
  list(ev = ev, long = long, votes = votes, atoms = at, cells = cells)
}

test_that("retained_homolog: a planted loss of haplotype A reports B; A, not decisive, gains, pools and blocks", {
  h = rh_case()
  r = retained_homolog(h$ev, h$long, h$votes, h$atoms, h$cells, rho = 0)
  # appended at the end, after the existing columns
  expect_identical(names(r), c(names(h$ev), "retained_hap", "retained_frac", "retained_votes"))
  expect_identical(setattr(r[, !c("retained_hap", "retained_frac", "retained_votes")], "note", NULL)[], h$ev)
  # c1 chr8 loss: 20 of 200 votes on A, the cell kept B; c1 chr3 CN-LOH: 180 of 200 on A, A kept
  expect_identical(r$retained_hap, c("B", "A", NA, NA, NA, NA, "B"))
  expect_equal(r$retained_frac, c(0.9, 0.9, 0.51, NA, NA, NA, 0.85))
  expect_equal(r$retained_votes, c(200, 200, 200, NA, NA, NA, 200))
  # c2 chr8: 98 of 200, not decisive (frac and votes shown, no haplotype); c2 chr1 gain: NA; c3 chr2: two phase sets of
  # half the votes each (block phasing), NA; pool: NA; c3 chr3: all but 2 of 402 votes in one phase set, decisive (B)
  note = attr(r, "note")
  expect_match(note, "the 5 per-cell loss / CN-LOH events", fixed = TRUE)
  expect_match(note, "A 1, B 2, not decisive 1, not one phase set 1, no anchored votes (block-phased or depth-only) 0", fixed = TRUE)
  # the overdispersion widens the null: 120 of 200 (0.6) is decisive under the binomial, not with rho 0.05
  h2 = copy(h$long)[cell == "c2" & region == "chr8", nA := 120]
  expect_identical(retained_homolog(h$ev, h2, h$votes, h$atoms, h$cells, rho = 0)$retained_hap[3], "A")
  expect_identical(retained_homolog(h$ev, h2, h$votes, h$atoms, h$cells, rho = 0.05)$retained_hap[3], NA_character_)
  expect_equal(bb_balanced_p(120, 200, 0), stats::binom.test(120, 200)$p.value)
  # p: a stricter level leaves the 0.6 fraction undecided
  expect_identical(retained_homolog(h$ev, h2, h$votes, h$atoms, h$cells, p = 0.001)$retained_hap[3], NA_character_)
  # block-phased features (oriented by a pseudobulk): NA throughout
  hb = copy(h$long)[, orient := "pseudobulk"]
  expect_true(all(is.na(retained_homolog(h$ev, hb, h$votes, h$atoms, h$cells)$retained_hap)))
  # no votes table: the phase sets cannot be checked, NA, and the note says so
  r0 = retained_homolog(h$ev, h$long)
  expect_true(all(is.na(r0$retained_frac)))
  expect_match(attr(r0, "note"), "no votes table", fixed = TRUE)
  # empty events: the three columns
  e0 = retained_homolog(h$ev[0], h$long)
  expect_identical(names(e0), names(r))
  expect_error(retained_homolog(h$ev, h$long, p = 2), "p must be")
})

# ---- call_scn on a simulation: chromosome-scale phase without switch errors ----------------------------------------

rh_cache = new.env()
rh_run = function() {
  if (is.null(rh_cache$r)) {
    ev = data.table(chrom = c("chr8", "chr3"), start = 0, end = NA_real_, cnA = c(0L, 2L), cnB = c(1L, 0L),
                    type = c(paste0("nucleus:", paste(seq(3, 200, 25), collapse = ",")),
                             paste0("nucleus:", paste(seq(13, 200, 25), collapse = ","))))
    sim = simulate_scn(n_cells = 200, genome = sim_genome(c(chr1 = 100e6, chr2 = 60e6, chr3 = 40e6, chr8 = 30e6, chr21 = 20e6,
                                                           chr22 = 20e6, chrX = 40e6)),
                       sex = "female", cell_types = c(epi = 0.5, fib = 0.5), depth = c(meanlog = log(20000), sdlog = 0.35),
                       events = ev, multiplet_rate = 0, phase_block_mean = 1e9, switch_rate = 0, block_flip_prob = 0, seed = 2)
    # one phase set per chromosome (the simulated blocks are anchored, so their labels agree; a 40 Mb chromosome can
    # hold two blocks, whose events retained_homolog() leaves NA as block-phased)
    sim$fragments[ps > 0, ps := min(ps), by = chrom]
    d = file.path(tempdir(), "retained_hap_sim")
    unlink(d, recursive = TRUE)
    invisible(capture.output(suppressMessages(write_sim_dataset(sim, d))))
    rh_cache$sim = sim
    rh_cache$r = suppressWarnings(call_scn(d, "normal", sex = "female", centromeres = wg_centromeres(sim$scn$bins),
                                           embedding = FALSE, verbose = FALSE))
  }
  list(r = rh_cache$r, sim = rh_cache$sim)
}

test_that("call_scn: the cells with a planted loss of haplotype A retain B, the CN-LOH cells A; gains and others NA", {
  skip_on_cran()
  x = rh_run()
  ev = x$r$events
  expect_identical(utils::tail(names(ev), 3), c("retained_hap", "retained_frac", "retained_votes"))
  cells = x$sim$scn$cells$cell
  loss = ev[level == "cell" & chrom == "chr8" & state %in% c("loss", "cnloh") & cell %in% cells[seq(3, 200, 25)]]
  expect_gte(nrow(loss), 6L)
  expect_true(all(loss$retained_hap == "B"))
  expect_true(all(loss$retained_frac > 0.9))
  cn = ev[level == "cell" & chrom == "chr3" & state %in% c("loss", "cnloh") & cell %in% cells[seq(13, 200, 25)]]
  expect_gte(nrow(cn), 6L)
  expect_true(all(cn$retained_hap == "A"))
  # gains and pool events carry no retained homolog
  expect_true(all(is.na(ev[state == "gain" | level != "cell", retained_hap])))
  expect_true(any(grepl("^retained homolog of the", x$r$notes)))
})
