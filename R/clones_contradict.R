# clones_contradict.R
# What: tumour mode of the copy-number caller: the other state that fits a cell best on each segment of its clone
#       (`alt_state`, `alt_llr` of the per-cell calls) and a calibrated flag where the cell's data contradict the clone's
#       state (`contradicted`). Columns only: no score, threshold, source, assignment or state changes.
# Why: the confirmation compares the clone's state with neutral only. "Confirmed" then says that the cell is non-neutral
#      in the direction of the clone's state, also when its depth lies a copy off, and "inherited" covers a cell without
#      enough evidence as well as one whose data speak against the state.
# Inputs: the per-cell rows of cell_state_scores() (depth z, clone-oriented votes, the clone's c, a and baseline), the
#         clones' members and parameters, and the reference pool.
# Outputs: per row alt_state / alt_llr / contradicted; the cut-offs, their held-out null rates and a run note.

# the states that a cell of a clone in state `A`:`B` (copies of the clone's major and minor haplotype) is compared with:
# data.table(state, cn, f), f = the fraction of the votes on the clone's major haplotype.
# With allele votes: 1:0, 1:1, 2:0, 2:1, 2:2, 3:0 and the states one copy away from the clone's (new ones from three
# copies on), each unbalanced one also with the haplotypes swapped, and so is the clone's own state: the votes are oriented
# by the clone, so an excess of the other homolog is evidence against its state. A swapped state is written with the
# clone's major haplotype first (1:2), except in a balanced clone, whose orientation means nothing.
# Without votes the depth tells total copies apart only: one state per copy number other than the clone's (1 to 4, 1 to 3
# on a haploid chromosome, and one more or fewer than the clone's), n:0 on a haploid chromosome, else the most balanced
contra_states = function(A, B, ploidy = 2L, votes = TRUE) {
  k = A + B
  if (ploidy == 1L || !votes) {
    n = setdiff(sort(unique(c(seq_len(if (ploidy == 1L) 3L else 4L), k - 1L, k + 1L))), c(k, 0L, -1L))
    a = if (ploidy == 1L) n else n - n %/% 2L
    return(data.table(state = paste0(a, ":", n - a), cn = as.integer(n), f = a / n))
  }
  a = c(1L, 1L, 2L, 2L, 2L, 3L, A + 1L, A - 1L, A, A); b = c(0L, 1L, 0L, 1L, 2L, 0L, B, B, B + 1L, B - 1L)
  ok = a >= 0 & b >= 0 & a + b >= 1
  a = c(a[ok], A); b = c(b[ok], B)
  s = unique(data.table(a = c(pmax(a, b), pmin(a, b)), b = c(pmin(a, b), pmax(a, b))))
  s = s[!(a == A & b == B) & a + b >= 1]
  nm = if (A == B) s[, paste0(pmax(a, b), ":", pmin(a, b))] else s[, paste0(a, ":", b)]
  data.table(state = nm, cn = as.integer(s$a + s$b), f = s$a / (s$a + s$b))
}

# best other state per row of `d` (cell_state_scores() columns z, sd_null, sd_class, stratum, nA_o, n_o, c, a, base_,
# ploidy, and the clone's copies nA_k, nB_k): list(alt_state, alt_llr). alt_llr = the log-likelihood of the best state of
# contra_states() minus that of the clone's state, both under the clone's contrast c, attenuation a and baseline: depth t
# shifted by c log2(cn / base_), beta-binomial votes at 0.5 + a (f - 0.5). NA without depth and votes
contra_llr = function(d, tpar, rho, params) {
  n = nrow(d)
  best = rep(-Inf, n); state = rep(NA_character_, n)
  if (!n) return(list(alt_state = state, alt_llr = numeric()))
  sdn = pmax(d$sd_null, params$sd_floor)
  tp = cl_match_tpar(d, tpar)
  votes = d$n_o > 0 & d$ploidy != 1L
  for (i in split(seq_len(n), list(d$nA_k, d$nB_k, d$ploidy, votes), drop = TRUE)) {
    A = d$nA_k[i[1]]; B = d$nB_k[i[1]]; v = votes[i[1]]
    st = contra_states(A, B, d$ploidy[i[1]], v)
    tpi = if (is.null(tp)) NULL else tp[i]
    ll = function(cn, f) {
      l = ll_depth_shift(d$z[i], d$c[i] * log2(max(cn, 0.2) / d$base_[i]) / sdn[i], tpi)
      if (v) l = l + ll_allelic(d$nA_o[i], d$n_o[i], 0.5 + d$a[i] * (f - 0.5), rho, params$eps, two_sided = FALSE, per_row = TRUE)
      l
    }
    l0 = ll(A + B, if (A + B > 0) A / (A + B) else 0.5)
    for (j in seq_len(nrow(st))) {
      l = ll(st$cn[j], st$f[j]) - l0
      up = which(l > best[i])
      best[i[up]] = l[up]; state[i[up]] = st$state[j]
    }
  }
  none = !is.finite(best) | (is.na(d$z) & !votes)
  best[none] = NA_real_; state[none] = NA_character_
  list(alt_state = state, alt_llr = best)
}

# Null rows of `contradicted`: the reference-pool cells `pool` (true state 1:1) on every clone segment, moved to the
# clone's state, so that they are cells which truly carry it with the noise of real cells: the depth residual around the
# cell's own neutral level (shift0_) is put on the depth of the clone's state, and each vote on the clone's minor
# haplotype turns to the major one with the probability that takes a fraction of 0.5 to that of the state. `hyp` = the
# rows of the clone segments (region, clone, cn, ploidy, f_state, c, a, base_b, nA_k, nB_k)
contra_null = function(inp, ev_reg, hyp, pool, asg, members, par, tpar, rho, params, ref) {
  nr = CJ(cell = sort(pool, method = "radix"), region = hyp$region, sorted = FALSE)
  nr = hyp[nr, on = "region"]
  own = asg$clone[match(nr$cell, asg$cell)]
  own_c = as.numeric(par$c)[match(own, par$clone)]
  own_b = clone_baseline(par, own)
  # scored at the baseline of the cell's own clone, for its neutral level; the clone's baseline is put back below
  nr[, `:=`(oclone = clone, c_own = own_c, base_k = base_b, base_b = own_b)]
  d = cell_state_scores(inp, ev_reg, nr, members, tpar, rho, params, ref)
  setorder(d, cell, region)
  sdn = pmax(d$sd_null, params$sd_floor)
  d[, base_ := base_k * base_ / base_b]
  d[, z := z + (c * log2(pmax(cn, 0.2) / base_) - shift0_) / sdn]
  f = pmin(0.5 + d$a * (d$f_state - 0.5), 1 - params$eps)
  rng = rng_save(); on.exit(rng_restore(rng), add = TRUE)
  set.seed(params$seed)
  d[, nA_o := nA_o + stats::rbinom(.N, as.integer(round(n_o - nA_o)), 2 * f - 1)]
  d[]
}
utils::globalVariables(c("base_k", "nA_k", "nB_k", "alt_llr", "alt_state", "contradicted"))

# cut-offs of `contradicted` from the null rows `nl` (columns cell, state, stratum, alt_llr): the larger one of
# (1) the type-7 `null_q` quantile of alt_llr per state x stratum (state-wide below `min_null_rows`, as for the
#     confirmation: budget_thresholds()). The states around a state lie at different distances in depth and fraction, and
#     so the null tail differs between states. A state with fewer null rows than 1 / (1 - null_q) has no such quantile: the
#     larger one of its own and that of all states;
# (2) `min_llr` (opts$contra_min_llr, 5). The null cells do not have the depth bias of a clone's segments nor an error of
#     its fitted contrast, so (1) alone is too low: in simulated clones (16 runs, 92,374 rows of cells with the clone's
#     state) it flagged 13 per 1,000, with a floor of 3 / 4 / 5 / 6.9 it was 3.3 / 1.7 / 0.6 / 0.1. A higher floor costs the
#     cells that differ in depth only, whose LLR is bounded by the tails of the depth t: a cell at 1:0 in a 2:0 clone was
#     flagged in 79 % with 5, in 41 % with 6.9 = log(1000).
# Fewer than 1 / (1 - null_q) null rows in total: NULL. Returns list(thr = state, stratum, thr, n_null, pooled; rate =
# null rows per state (n_null) and those above the cut-offs of the other folds (n_over), cell-wise)
contra_cuts = function(nl, params, min_llr = clone_defaults()$contra_min_llr) {
  nl = nl[is.finite(alt_llr), .(cell, class = state, stratum, alt_llr)]
  need = 1 / (1 - params$null_q)
  if (nrow(nl) < need) return(NULL)
  nl[, fold := assign_folds(cell, seed = params$seed)]
  bt = budget_thresholds(nl, scores = "alt_llr", by = c("class", "stratum"), cv = TRUE, params = params, null = rep(TRUE, nrow(nl)))
  al = budget_thresholds(nl[, .(cell, class = "all", alt_llr, fold)], scores = "alt_llr", by = "class", cv = TRUE, params = params,
                         null = rep(TRUE, nrow(nl)))
  few = bt$n_null < need
  bt[few, thr := pmax(thr, al$thr[match(fold, al$fold)], na.rm = TRUE)]
  bt[, thr := pmax(thr, min_llr)]
  r = apply_thresholds(nl, bt, "alt_llr")
  list(thr = bt[fold == 0L, .(state = class, stratum, thr, n_null, pooled = pooled_fallback | few[bt$fold == 0L])],
       rate = r[, .(n_null = .N, n_over = sum(call_alt_llr %in% TRUE)), by = .(state = class)])
}

# alt_state, alt_llr and contradicted of the per-cell rows `sc` (cell_state_scores() output of caller_tumour()):
# list(calls = data.table(cell, region, alt_state, alt_llr, contradicted), thr, rate (contra_cuts()), note). The flag needs
# a reference pool of at least `opts$min_ref` cells for its null; it is NA without one
contra_calls = function(inp, ev, ev_reg, sc, asg, members, par, pool, ref, tpar, rho, params, opts) {
  min_ref = opts$min_ref
  par = as.data.table(par)
  hyp = ev[, .(region, clone, state, cn, ploidy, f_state = fifelse(cn > 0, nA_of(state) / cn, 0.5), nA_k = nA_of(state), nB_k = nB_of(state))]
  hyp[par, `:=`(c = i.c, a = i.a), on = "clone"]
  hyp[, base_b := clone_baseline(par, clone)]
  k = match(sc$region, hyp$region)
  d = sc[, .(cell, region, stratum, sd_class, z, sd_null, c, a, base_, ploidy, nA_o, n_o)]
  d[, `:=`(state = hyp$state[k], nA_k = hyp$nA_k[k], nB_k = hyp$nB_k[k])]
  best = contra_llr(d, tpar, rho, params)
  set(d, j = "alt_state", value = best$alt_state); set(d, j = "alt_llr", value = best$alt_llr)
  cu = NULL
  if (length(pool) >= min_ref) {
    nl = contra_null(inp, ev_reg, hyp, pool, asg, members, par, tpar, rho, params, ref)
    set(nl, j = "alt_llr", value = contra_llr(nl, tpar, rho, params)$alt_llr)
    cu = contra_cuts(nl, params, opts$contra_min_llr)
    rm(nl)
  }
  out = d[, .(cell, region, alt_state, alt_llr, contradicted = NA)]
  if (is.null(cu)) return(list(calls = out, note = sprintf(paste(
    "column `contradicted` of the per-cell calls not set (NA): its cut-off needs a reference pool of at least %d cells and %d",
    "null rows (pool: %d cells); `alt_state` and `alt_llr` are given"), as.integer(min_ref), as.integer(ceiling(1 / (1 - params$null_q))), length(pool))))
  # a stratum without null rows: the largest cut-off of the state
  thr = cu$thr$thr[match(paste(d$state, d$stratum), paste(cu$thr$state, cu$thr$stratum))]
  top = cu$thr[, .(thr = max(thr)), by = state]
  thr = fifelse(is.na(thr), top$thr[match(d$state, top$state)], thr)
  out[, contradicted := above_thr(alt_llr, thr)]
  list(calls = out, thr = cu$thr, rate = cu$rate, note = NULL)
}

# The segments with the column `contradicted_share` appended: the share of the clone's assigned cells whose data
# contradict the segment's state (`contradicted` of the per-cell calls). About 1 in 1,000 (1 - null_q) is expected when
# the state is right and the clone uniform; a high share says something about the segment (a state one copy off, a clone
# of several cell groups), not about single cells. NA for neutral segments (no per-cell rows) and without the flag
contra_share = function(segments, calls, asg) {
  sg = copy(as.data.table(segments))
  sg[, contradicted_share := rep(NA_real_, .N)]
  if (is.null(calls) || !nrow(sg)) return(sg[])
  x = calls[level == "cell" & !is.na(contradicted)]
  x[, `:=`(clone = asg$clone[match(cell, asg$cell)], ok = asg$assigned[match(cell, asg$cell)])]
  x = x[ok %in% TRUE, .(share = mean(contradicted)), by = .(clone, chrom, start, end)]
  sg[x, contradicted_share := i.share, on = .(clone, chrom, start, end)]
  sg[]
}

# run note on `contradicted`: the rows flagged among the confirmed and inherited rows of assigned cells, the held-out rate
# on the null rows and the segments that at least `min_share` of the clone's cells contradict
contra_note = function(segments, calls, contra, q, asg, min_share = 0.05) {
  if (is.null(contra) || is.null(contra$thr)) return(character())
  x = calls[level == "cell" & !is.na(contradicted) & cell %in% asg[assigned == TRUE, cell]]
  pc = function(s) { v = x[source == s, contradicted]; sprintf("%d of %d %s rows", sum(v), length(v), s) }
  hi = segments[contradicted_share >= min_share]
  sprintf(paste("cells that contradict their clone's state (column `contradicted` of the per-cell calls, assigned cells): %s, %s;",
                "held-out rate on reference-pool cells moved to the clones' states %.2f / 1,000 (nominal %.3g); %d of %d non-neutral",
                "segments are contradicted by at least %g %% of the clone's cells (column `contradicted_share` of",
                "clone_segments.tsv: check the state of such a segment)"),
          pc("confirmed"), pc("inherited"), 1000 * sum(contra$rate$n_over) / sum(contra$rate$n_null), 1000 * (1 - q),
          nrow(hi), segments[label != "neutral", .N], 100 * min_share)
}
utils::globalVariables(c("contradicted_share", "i.share", "ok", "call_alt_llr", "pooled_fallback"))
