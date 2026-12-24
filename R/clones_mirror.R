# clones_mirror.R
# What: tumour mode of the copy-number caller: a flag on clone segments called balanced (nA = nB) that hide two groups
#       of cells with opposite haplotype fractions, e.g. the same 2:1 gain on either haplotype, with or without truly
#       balanced cells next to them. Flag only: no state, segment, assignment or call changes.
# Why: the clone's pseudobulk pools the groups, so its haplotype fraction is about 1/2 and its depth a mean of theirs:
#      the segment can only be called balanced (2:2 or 1:1 at a baseline of 3).
# Inputs: the caller's input view (clone_input(): votes, atoms, windows, cells), the clone segments, the clones'
#         parameters (depth contrast, allelic attenuation, baseline) and their members.
# Outputs: the segments with the columns `mirror_share`, `mirror_cn`, `mirror` appended. The normal clone is the control:
#          when it shows such groups on most of its segments, they are noise of the cells and `mirror` is NA throughout.

# leading +-1 split of the cells of D (cells x blocks, votes A - B): the sign of the leading eigenvector of D D' without
# its diagonal (a cell's similarity with itself says nothing about the split), rows scaled by 1 / sqrt(votes `nv`), by
# shifted power iteration, then alternating sign steps (blocks by the cells, cells by the blocks)
mirror_split = function(D, nv) {
  n = nrow(D)
  S = D / sqrt(nv)
  dg = Matrix::rowSums(S^2)
  v = stats::runif(n) - 0.5
  for (it in seq_len(300)) {
    w = as.numeric(S %*% Matrix::crossprod(S, v)) + (max(dg) - dg) * v
    nw = sqrt(sum(w^2))
    if (nw == 0) break
    w = w / nw
    done = sum(abs(w - v)) < 1e-9 * n
    v = w
    if (done) break
  }
  s = ifelse(v < 0, -1, 1)
  for (it in seq_len(20)) {
    s2 = ifelse(as.numeric(S %*% sign(as.numeric(Matrix::crossprod(S, s)))) < 0, -1, 1)
    if (all(s2 == s)) break
    s = s2
  }
  s
}

# per-cell oriented fractions with held-out orientations. u: data.table ci (1..C), bi (1..K), nA, nB, one row per cell x
# phase block. The cells are cut at random into two folds; each fold's split orients the blocks for the cells of the
# other fold, so no cell is scored under an orientation its own votes helped to make (which would push its fraction
# away from 1/2). Returns ci, f, its SE when the haplotype labels of the cell's blocks are exchangeable (balanced cell) and
# the effective number of blocks (sum n)^2 / sum(n^2)
mirror_fractions = function(u) {
  C = max(u$ci); K = max(u$bi)
  D = Matrix::sparseMatrix(i = u$ci, j = u$bi, x = as.numeric(u$nA - u$nB), dims = c(C, K))
  nv = as.numeric(rowsum(u$nA + u$nB, factor(u$ci, levels = seq_len(C))))
  fold = sample(rep(1:2, length.out = C))
  O = lapply(1:2, function(k) {
    tr = which(fold != k)
    as.numeric(Matrix::crossprod(D[tr, , drop = FALSE], mirror_split(D[tr, , drop = FALSE], nv[tr])))
  })
  # the global sign of each fold's orientation is arbitrary: aligned, else one uniform imbalance looks like two groups
  if (sum(O[[1]] * O[[2]]) < 0) O[[2]] = -O[[2]]
  o = ifelse(fold[u$ci] == 1, sign(O[[1]])[u$bi], sign(O[[2]])[u$bi])
  x = data.table(ci = u$ci, a = ifelse(o > 0, u$nA, u$nB), n = u$nA + u$nB, d2 = as.numeric(u$nA - u$nB)^2)[o != 0]
  x[, .(f = sum(a) / sum(n), se = sqrt(max(sum(d2), sum(n))) / (2 * sum(n)), blocks = sum(n)^2 / sum(n^2)), by = ci]
}

# log-likelihood of a normal mixture with known SEs at 1/2 - delta, 1/2 and 1/2 + delta (free weights and delta; the
# components not in `use` have weight 0), by EM from several deltas
mirror_mix = function(f, se, use = c(TRUE, TRUE, TRUE), starts = c(0.04, 0.08, 0.15, 0.25, 0.4)) {
  x = f - 0.5
  best = NULL
  for (d in starts) {
    w = use / sum(use); last = -Inf
    for (it in seq_len(1000)) {
      A = cbind(stats::dnorm(x, -d, se, log = TRUE), stats::dnorm(x, 0, se, log = TRUE), stats::dnorm(x, d, se, log = TRUE))
      A = sweep(A, 2, log(pmax(w, 1e-300)), "+")
      m = pmax(A[, 1], A[, 2], A[, 3])
      R = exp(A - m); s = rowSums(R); R = R / s
      ll = sum(m + log(s))
      w = colMeans(R) * use; w = w / sum(w)
      den = sum((R[, 1] + R[, 3]) / se^2)
      if (den > 0) d = min(0.49, max(0.01, sum((R[, 3] - R[, 1]) * x / se^2) / den))
      if (ll - last < 1e-7) break
      last = ll
    }
    if (is.null(best) || ll > best$ll) best = list(ll = ll, w = w, delta = d, R = R)
  }
  best
}

# one clone x segment: u as in mirror_fractions() for the cells to test, `copies` = the copies that each cell's depth
# fits (by ci). A cell is in the lower, the balanced or the upper group with posterior >= 0.9. `share` = the weight of
# the smaller of the two opposite groups, `llr` = the log-likelihood gain of both groups over the best model with at
# most one of them, `delta` = their distance from 1/2, `n_small` = the cells in the smaller group, `cn_lo`, `cn_mid`,
# `cn_hi` = the median copies of the cells of each group (NA without cells), `blocks` = the cells' median effective number
# of phase blocks
mirror_test = function(u, copies) {
  x = mirror_fractions(u)
  m3 = mirror_mix(x$f, x$se)
  mu = sum(x$f / x$se^2) / sum(1 / x$se^2)
  one = max(mirror_mix(x$f, x$se, c(FALSE, TRUE, TRUE))$ll, mirror_mix(x$f, x$se, c(TRUE, TRUE, FALSE))$ll,
            sum(stats::dnorm(x$f, mu, x$se, log = TRUE)))
  cn = apply(m3$R >= 0.9, 2, function(g) stats::median(copies[x$ci[g]], na.rm = TRUE))
  list(share = min(m3$w[c(1, 3)]), llr = max(0, m3$ll - one), delta = m3$delta,
       n_small = min(colSums(m3$R[, c(1, 3), drop = FALSE] >= 0.9)), blocks = stats::median(x$blocks), cn_lo = cn[1], cn_mid = cn[2], cn_hi = cn[3])
}

# do the haplotype fraction and the depth of two opposite groups fit one unbalanced state together? TRUE when some copy
# number n is within `tol` (log2) of the copies of both groups and the groups' distance from 1/2 is at least half of the
# smallest one that an unbalanced state of n copies has (1/6 for 3 copies, 1/4 for 4, 1/2 for 1 and 2), attenuated by
# `a`, and the copies of the two groups agree within `agree` (log2). The half allows for blocks oriented wrongly by few
# cells; `tol` for a clone whose baseline or contrast is off (0.5 still keeps two copies apart from three, 0.585). That
# error is the same for both groups, so they can be compared more closely (`agree` 0.25: less than half of the step from
# two copies to three). From about 3.6 copies on every fraction that the test accepts fits some state (3:2 at five
# copies), so there only the agreement of the groups counts
mirror_fits = function(delta, cn, a = 1, tol = 0.5, agree = 0.25, max_cn = 20) {
  if (!isTRUE(abs(log2(cn[1] / cn[2])) <= agree)) return(FALSE)
  n = seq_len(max_cn)
  dev = (floor(n / 2) + 1) / n - 0.5
  ok = vapply(n, function(k) all(abs(log2(cn / k)) <= tol), NA)
  any(ok & delta >= 0.5 * a * dev, na.rm = TRUE)
}

# the normal clone as the control of the flag. `tests` = the test table of mirror_flags(). The normal clone (`N0`) is 1:1
# everywhere, so opposite groups there (column `groups`: every condition of the flag but the depth) are cells with too
# variable haplotype fractions (e.g. uneven DNA loss of damaged nuclei). `failed`: groups on more than half of its
# testable segments, given at least `min_tested` of them (with fewer, or without a normal clone, there is no control)
mirror_control = function(tests, min_tested = 5) {
  x = if (nrow(tests)) tests[clone == "N0" & !is.na(mirror)] else tests
  list(groups = sum(x$groups), tested = nrow(x), failed = nrow(x) >= min_tested && sum(x$groups) > nrow(x) / 2)
}

# The segments with three columns appended (tumour mode, last step; nothing else reads them):
#   mirror_share  balanced segments: the share of the clone's cells in the smaller of two groups with opposite haplotype
#                 fractions (mirror_test(); a balanced group next to them is allowed), 0 when the log-likelihood gain of
#                 the two groups is at most opts$mirror_min_llr. NA: not balanced, or not testable (see `mirror`)
#   mirror_cn     the median copies that the depth of the cells in these two groups fits, base * 2^(log2 / c) with the
#                 clone's baseline and contrast; NA without such groups
#   mirror        TRUE: balanced, two opposite groups (share >= opts$mirror_min_share, log-likelihood gain >
#                 opts$mirror_min_llr, at least 5 cells in each, fractions >= 0.05 off 1/2), and their fraction and depth
#                 fit one unbalanced state together (mirror_fits(), opts$mirror_depth_tol, opts$mirror_group_tol). The
#                 depth is that of the groups' own cells: with balanced cells at another copy number in the clone, the
#                 pooled depth fits none. FALSE: tested without that result, or not balanced. NA: balanced, but not
#                 testable: fewer than opts$mirror_min_cells members with opts$mirror_min_votes votes on the segment, a
#                 median effective number of phase blocks per cell below opts$mirror_min_blocks, or chrX of a female.
#                 Why the blocks: they are not oriented against each other, so a cell with votes in B blocks and the same
#                 imbalance in all of them is only sqrt(B) SEs away from a balanced one, however many votes it has.
#                 NA on every segment of every clone when the normal clone fails as the control (mirror_control()); the
#                 two numeric columns keep their values
# The whole test table is the attribute "tests" (its `mirror` is the result before the control), the control's result the
# attribute "control".
mirror_flags = function(inp, segments, members, par, opts, seed = 1) {
  sg = copy(as.data.table(segments))
  if (!nrow(sg)) return(sg[, `:=`(mirror_share = numeric(), mirror_cn = numeric(), mirror = logical())])
  rng = rng_save(); on.exit(rng_restore(rng), add = TRUE)
  par = as.data.table(par)
  k = match(sg$clone, par$clone)
  num = function(v, none) { v = if (is.null(v)) rep(NA_real_, nrow(sg)) else as.numeric(v)[k]; ifelse(is.finite(v), v, none) }
  base = num(par$base, 2); c_ = num(par$c, 1); a_ = num(par$a, 1)
  bal = sg$ploidy == 2L & sg$cn > 0 & nA_of(sg$state) == nB_of(sg$state)
  sg[, `:=`(mirror_share = NA_real_, mirror_cn = NA_real_, mirror = fifelse(bal, NA, FALSE))]
  bal = bal & !sg$chrom %in% c("chrX", "chrY")               # not tested there: stays NA
  cells = inp$cells$cell
  mem = as.data.table(members)[, .(ci = match(cell, cells), clone)][!is.na(ci)]
  w = inp$win; mid = (w$windows$start + w$windows$end) / 2
  tests = list()
  for (kk in unique(sg$clone[bal])) {
    ci = mem$ci[mem$clone == kk]
    ii = which(bal & sg$clone == kk)
    if (length(ci) < opts$mirror_min_cells) next
    rg = data.table(region = as.character(ii), chrom = sg$chrom[ii], start = sg$start[ii], end = sg$end[ii])
    v = region_block_votes(inp$votes[inp$votes$cell %in% ci, ], inp$atoms, rg)
    for (i in ii) {
      u = v[region == as.character(i) & nA + nB > 0]
      n_c = sort(u[, .(n = sum(nA + nB)), by = cell][n >= opts$mirror_min_votes, cell])
      if (length(n_c) < opts$mirror_min_cells) next
      u = u[cell %in% n_c]
      # the cells' depth on the segment, relative to the clone's pooled depth there (= the segment's log2)
      j = which(w$windows$chrom == sg$chrom[i] & mid >= sg$start[i] & mid <= sg$end[i])
      kc = match(cells[n_c], colnames(w$x))
      x = colSums(w$x[j, kc, drop = FALSE]); e = colSums(w$e[j, kc, drop = FALSE])
      l = log2((x + 0.5) / (e + 0.5)) - log2((sum(x, na.rm = TRUE) + 0.5) / (sum(e, na.rm = TRUE) + 0.5)) + sg$log2[i]
      set.seed(seed + i)
      t_ = mirror_test(u[, .(ci = match(cell, n_c), bi = match(blk, unique(blk)), nA = as.numeric(nA), nB = as.numeric(nB))],
                       base[i] * 2^(l / c_[i]))
      testable = t_$blocks >= opts$mirror_min_blocks
      groups = testable && t_$share >= opts$mirror_min_share && t_$llr > opts$mirror_min_llr && t_$n_small >= 5 && t_$delta >= 0.05
      hit = groups && mirror_fits(t_$delta, c(t_$cn_lo, t_$cn_hi), a_[i], opts$mirror_depth_tol, opts$mirror_group_tol)
      cn_m = c(t_$cn_lo, t_$cn_hi); cn_m = if (any(is.finite(cn_m))) mean(cn_m, na.rm = TRUE) else NA_real_
      two = t_$llr > opts$mirror_min_llr
      if (testable) {
        set(sg, i, "mirror_share", if (two) t_$share else 0)
        set(sg, i, "mirror_cn", if (two) cn_m else NA_real_)
        set(sg, i, "mirror", hit)
      }
      tests[[length(tests) + 1]] = data.table(clone = kk, chrom = sg$chrom[i], start = sg$start[i], end = sg$end[i],
        state = sg$state[i], n_cells = length(n_c), as.data.table(t_), groups = groups, mirror = if (testable) hit else NA)
    }
  }
  tests = rbindlist(tests)
  control = mirror_control(tests)
  if (control$failed) sg[, mirror := NA]
  setattr(sg, "tests", tests)
  setattr(sg, "control", control)
  sg[]
}

# run note: the failed control, else the flagged segments
mirror_note = function(segments) {
  ct = attr(segments, "control")
  if (isTRUE(ct$failed))
    return(sprintf(paste("the column `mirror` of clone_segments.tsv is NA for all clones: the normal clone N0, which is 1:1",
                         "everywhere, shows two cell groups with opposite haplotype fractions on %d of its %d testable",
                         "autosomal segments (limit: half), so the cells' haplotype fractions are too variable in this sample",
                         "to tell such groups in a tumour clone from noise. NA means not assessed, not that no segment hides",
                         "two groups; `mirror_share` and `mirror_cn` are kept, but the noise is in them too"), ct$groups, ct$tested))
  x = segments[mirror %in% TRUE]
  if (!nrow(x)) return(character())
  sprintf(paste("balanced segments that hide two cell groups with opposite haplotype fractions (column `mirror` of",
                "clone_segments.tsv; both groups have the same depth, and it does not contradict an imbalance of that size; the",
                "copies are read on the clone's fitted baseline, and the state of the segment is not changed): %s"),
          paste(sprintf("%s %s:%.0f-%.0f Mb %s (smaller group %.0f %% of the cells, both groups at %.1f copies)", x$clone, x$chrom,
                        x$start / 1e6, x$end / 1e6, x$state, 100 * x$mirror_share, x$mirror_cn), collapse = ", "))
}

utils::globalVariables(c("d2", "mirror_share", "mirror_cn", "mirror", "bi"))
