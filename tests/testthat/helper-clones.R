# helper-clones.R: fixtures of the tumour-mode test files (test-clones*.R): hand-made clone profiles and contrast
# data, and the caller inputs and results of sim_tum2 and sim_norm_f (clone_sim_input(), helper-caller.R), cached in
# caller_test_cache.

clone_cached = function(name, build) {
  if (is.null(caller_test_cache[[name]])) caller_test_cache[[name]] = build()
  caller_test_cache[[name]]
}

# fake clone profile: windows of 1 Mb on chr1-chr3 (40 windows each) with given states; depth c * log2(cn / 2) +
# N(0, sd); votes Binomial(n_hap, 0.5 + a (f - 0.5)) on the major haplotype (clone_profiles' split-half orientation is
# one-sided: a block's major haplotype in one half is its major haplotype in the other; `flip = TRUE` flips windows at
# random). `mix`: a list of two state vectors averaged 50:50 (a doublet profile).
fake_clone_profile = function(states, clone = "K1", c_ = 0.8, a_ = 0.85, sd = 0.05, n_hap = 400, seed = 1, mix = NULL, flip = FALSE) {
  set.seed(seed)
  w = data.table(chrom = rep(c("chr1", "chr2", "chr3"), each = 40), start = rep((0:39) * 1e6, 3))
  w[, end := start + 1e6]
  w[, window := paste0(chrom, ":", format(start, scientific = FALSE, trim = TRUE))]
  if (is.null(mix)) {
    nA_ = as.integer(sub(":.*", "", states)); nB_ = as.integer(sub(".*:", "", states))
    cn = nA_ + nB_; fs = ifelse(cn > 0, nA_ / cn, 0.5)
  } else {
    a1 = as.integer(sub(":.*", "", mix[[1]])); b1 = as.integer(sub(".*:", "", mix[[1]]))
    a2 = as.integer(sub(":.*", "", mix[[2]])); b2 = as.integer(sub(".*:", "", mix[[2]]))
    cn = (a1 + b1 + a2 + b2) / 2; fs = (a1 + a2) / (a1 + b1 + a2 + b2)
  }
  w[, `:=`(clone = clone, ploidy = 2L, base = 2L, n_cells = 100L, log2 = c_ * log2(pmax(cn, 0.2) / 2) + rnorm(.N, 0, sd), log2_se = sd)]
  fe = 0.5 + a_ * (fs - 0.5)
  x = rbinom(nrow(w), n_hap, fe)
  fl = runif(nrow(w)) < 0.5 & flip
  w[, `:=`(nA = ifelse(fl, n_hap - x, x), n_hap = n_hap)]
  w[, `:=`(nB = n_hap - nA, f = nA / n_hap, f_se = sqrt(0.25 / n_hap), n_blocks = 20, ref = "pool", size = 1e6)]
  w[]
}
fake_states = function() {
  s = rep("1:1", 120)
  s[11:25] = "1:0"          # chr1 10-25 Mb loss
  s[40 + 21:40] = "2:1"     # chr2 20-40 Mb gain
  s[80 + 1:15] = "3:0"      # chr3 0-15 Mb allele-specific gain
  s[80 + 31:40] = "2:0"     # chr3 30-40 Mb CN-LOH
  s
}

tum2_input = function() clone_cached("clones_tum2_input", function() clone_sim_input(sim_tum2))
tum2_result = function() clone_cached("clones_tum2_result", function() caller_tumour(tum2_input(), verbose = FALSE))

norm_input = function() clone_cached("clones_norm_input", function() clone_sim_input(sim_norm_f, null_types = c("epi", "fib", "imm")))

# contrast data by hand: per cell x phase block counts nA / nB (cells x blocks matrices), blocks -> regions; depth L = 0
fake_cdata = function(nA, nB, blk_region, regions) {
  nc = nrow(nA)
  ii = which(nA + nB > 0, arr.ind = TRUE)
  trip = data.table(ci = ii[, 1], blk = ii[, 2], nA = as.numeric(nA[ii]), nB = as.numeric(nB[ii]))
  cells = paste0("c", seq_len(nc))
  structure(list(L = matrix(0, nc, length(regions), dimnames = list(cells, regions)), regions = regions, cells = cells,
                 MA = Matrix::sparseMatrix(i = trip$ci, j = trip$blk, x = trip$nA, dims = dim(nA)),
                 MB = Matrix::sparseMatrix(i = trip$ci, j = trip$blk, x = trip$nB, dims = dim(nA)),
                 blk_region = blk_region, trip = trip), class = "contrast_data")
}

# votes of cells with latent haplotype-A shares p (one per cell) and depth n per block, in blocks of random orientation
fake_block_votes = function(p, n, n_blk = 6, seed = 1) {
  set.seed(seed)
  flip = stats::runif(n_blk) < 0.5
  nn = matrix(stats::rpois(length(p) * n_blk, rep(n, n_blk)), length(p))
  a = matrix(stats::rbinom(length(nn), as.vector(nn), rep(p, n_blk)), length(p))
  nA = a; nA[, flip] = (nn - a)[, flip]
  list(nA = nA, nB = nn - nA)
}
