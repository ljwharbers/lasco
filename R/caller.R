# caller.R
# What: the scorer of the copy-number caller. Per cell x region state
#       log-likelihood ratios (depth location shift under a Student-t / Gaussian null + oriented
#       beta-binomial allele term, max over each state's allelic rows), null thresholds at the
#       false-call budget per class x depth stratum (fold-cross-validated, type-7 quantile, strict
#       `>`, floored at 0), per-cell calls under a calling policy, consolidation of nested calls into events,
#       pooled scores and pooled thresholds (random pools within a cell type, or chromatin kNN
#       pools), self-calibration of the null cell set in normal tissue, and the normal-tissue
#       wrapper caller_normal().
# Why: one scorer for normal tissue and tumours. With the `normal` state set its scores, cross-validated
#      thresholds, calls and pooled scores are tested against an independent reference implementation
#      (tests/testthat/helper-refscorer.R); the tumour state set adds attenuated 1:0 / 2:0, allele-specific gains
#      and amplifications.
# Inputs: features long table (vignette("lasco-outputs", package = "lasco")) or equivalent cell x region
#         tables.
# Outputs: scored tables, thresholds / calls tables (check_thresholds, check_calls), events,
#          pools, `lasco` objects (mode normal).

utils::globalVariables(c("row_id", "shift", "fold", "is_null", "null_cell", "null_region", "sd_class",
                         "stratum", "n_hap", "z", "sd_null", "origin", "call_s_comb", "n_calls", "ev",
                         "top_region", "reportable", "thr", "q", "n_null", "pooled_fallback", "center",
                         "level", "source", "s_comb", "state_comb", "n_called", "per_1000", "rate", "key_",
                         "fold_", "lab_", "n_regions", "chrom_", "start_", "end_", "cls_", "state_",
                         "region_", "score_", "thr_", "called_", "rep_", "cell_type"))

# ---- state sets ----------------------------------------------------------------------------------

#' Copy-number state sets of the scorer
#'
#' One row per (state, allelic configuration). A state may have several rows
#' (e.g. gain = 2:1 at f 2/3 and 3:1 at f 3/4); its allelic LLR is the best
#' row (two-sided), its depth LLR the row's log2 shift.
#'   * `normal`: neutral 1:1; loss 1:0 at f = 1 - eps (shift loss);
#'     gain 2:1 (2/3) and 3:1 (3/4), both at the gain shift; cnloh 2:0 at
#'     1 - eps (shift 0). The normal-tissue state set.
#'   * `normal_att`: as `normal` with the loss and cnloh rows over `f_att_normal` (the attenuation-aware opt-in of
#'     normal mode, `params$states_normal`; `f_att` when the parameters have no `f_att_normal`), always together with
#'     `1 - eps`, the fraction of the `normal` rows (so the set contains the `normal` loss / cnloh rows, and the
#'     windowed allele term of [score_cells()] always finds its row). Loss and cnloh keep one shared row set, so their
#'     allelic class stays `loss_or_cnloh`.
#'   * `tumour` (per-cell detection and assignment): loss 1:0 at f in
#'     c(0.80, f_att); cnloh 2:0 over f_att; gain 2:1 (2/3); gain_as 3:0 over
#'     f_att (gain shift); amp 3:1 (0.75), 2:2 (0.5), 4:1 (0.80) with shift
#'     `k_amp * log2(cn / 2)`.
#'
#' `ploidy = 1` (normal sets only) is the state table of a one-copy region (male chrX / chrY with
#' `params$haploid_model`): neutral 1:0 (shift 0), loss 0:0 (a complete loss, `params$haploid_shifts["loss"]`), gain
#' 2:0 (`params$haploid_shifts["gain"]`); `f` is NA (no allele test: one-copy regions are depth-only) and purely allelic
#' states (CN-LOH) have no row. [score_cells()] uses its shifts on the rows with `ploidy` 1.
#' @param set "normal", "normal_att" or "tumour"
#' @param params [caller_defaults()]
#' @param ploidy copies of the region in a normal cell: 2 (default) or 1 (the one-copy table)
#' @return data.table state, row_id, nA, nB, cn, shift (log2), f (major-haplotype fraction);
#'   the first row is `neutral`
#' @export
caller_states = function(set = c("normal", "normal_att", "tumour"), params = caller_defaults(), ploidy = 2) {
  if (length(set) == 1 && set %in% c("e4", "e4_att")) set = sub("e4", "normal", set, fixed = TRUE)   # older names
  set = match.arg(set)
  if (!ploidy %in% c(1, 2)) stop("caller_states: ploidy must be 1 or 2")
  eps = params$eps; sh = params$shifts
  fa = params[["f_att"]] %||% caller_defaults()$f_att                  # [[ ]]: `$` would partially match f_att_normal
  if (set == "normal_att") fa = normal_att_grid(params)
  mk = function(state, a, b, shift, f) data.table(state = state, nA = as.integer(a), nB = as.integer(b),
                                                  cn = as.integer(a + b), shift = shift, f = f)
  if (ploidy == 1) {
    if (set == "tumour") stop("caller_states: ploidy 1 is defined for the normal state sets only")
    hs = params$haploid_shifts %||% caller_defaults()$haploid_shifts
    st = rbind(mk("neutral", 1, 0, 0, NA_real_), mk("loss", 0, 0, hs[["loss"]], NA_real_), mk("gain", 2, 0, hs[["gain"]], NA_real_))
    st[, row_id := paste0(state, "_", seq_len(.N)), by = state]
    setcolorder(st, c("state", "row_id", "nA", "nB", "cn", "shift", "f"))
    return(st[])
  }
  amp = function(a, b, f) mk("amp", a, b, params$k_amp * log2((a + b) / 2), f)
  st = if (set %in% c("normal", "normal_att")) {
    fl = if (set == "normal_att") fa else 1 - eps
    rbind(mk("neutral", 1, 1, 0, 0.5), mk("loss", 1, 0, sh[["loss"]], fl), mk("gain", 2, 1, sh[["gain"]], 2 / 3),
          mk("gain", 3, 1, sh[["gain"]], 3 / 4), mk("cnloh", 2, 0, 0, fl))
  } else {
    rbind(mk("neutral", 1, 1, 0, 0.5), mk("loss", 1, 0, sh[["loss"]], c(0.80, fa)), mk("cnloh", 2, 0, 0, fa),
          mk("gain", 2, 1, sh[["gain"]], 2 / 3), mk("gain_as", 3, 0, sh[["gain"]], fa),
          amp(3, 1, 0.75), amp(2, 2, 0.5), amp(4, 1, 0.80))
  }
  st[, row_id := paste0(state, "_", seq_len(.N)), by = state]
  setcolorder(st, c("state", "row_id", "nA", "nB", "cn", "shift", "f"))
  st[]
}

# a grid of major-haplotype fractions: numeric, finite, in (0.5, 1), sorted and unique
check_f_grid = function(f, what = "f_att_normal") {
  if (!is.numeric(f) || !length(f) || anyNA(f) || any(f <= 0.5 | f >= 1))
    stop("params$", what, " must be major-haplotype fractions in (0.5, 1), not '",
         paste(format(f), collapse = ", "), "'", call. = FALSE)
  sort(unique(f))
}

# loss / CN-LOH fractions of the normal_att set: f_att_normal (f_att without that key) plus 1 - eps, the fraction of
# the normal set's rows and of the windowed term's column (win_f_grid() rounds alike)
normal_att_grid = function(params = caller_defaults()) {
  sort(unique(round(c(check_f_grid(params$f_att_normal %||% params[["f_att"]], "f_att_normal"), 1 - params$eps), 6)))
}

#' State set of normal mode
#'
#' Resolves `params$states_normal` ([caller_defaults()]) to a [caller_states()] set: `"normal"`, `"normal_att"`
#' (opt-in: loss and CN-LOH over `f_att_normal`) or `"auto"`: `normal_att` when the features' phasing regime
#' (`phasing["detected"]`, the run-level rule of [detect_phasing()] that [cell_features()] records in
#' `features$phasing`) is `chromosome`, i.e. merged chromosome-scale phase sets, whose switch errors attenuate the
#' oriented fraction of a real event under any orientation; `normal` on block phasing, without a phasing record
#' and without allele votes (the allelic terms are 0, so both sets score alike). Mixed regimes (some chromosomes in
#' blocks, [phasing_by_chrom()]) follow the run-level regime: the state set is one per run, not per chromosome.
#' @param params [caller_defaults()] (`states_normal`, `f_att_normal`)
#' @param phasing the features' phasing record (`features$phasing`: named `detected`, `orientation`) or NULL
#' @param votes FALSE when the run has no allele votes
#' @return list(set = "normal" or "normal_att", requested, reason): `reason` is the text of the run note
#' @export
normal_state_set = function(params = caller_defaults(), phasing = NULL, votes = TRUE) {
  req = params$states_normal %||% "normal"
  if (!is.character(req) || length(req) != 1L || is.na(req) || !req %in% c("normal", "normal_att", "auto"))
    stop("caller_normal: params$states_normal must be 'normal', 'normal_att' or 'auto', not '",
         paste(format(req), collapse = ", "), "'", call. = FALSE)
  if (!is.null(params$f_att_normal)) check_f_grid(params$f_att_normal, "f_att_normal")
  if (req != "auto") return(list(set = req, requested = req, reason = sprintf("states_normal = \"%s\"", req)))
  det = if (!is.null(phasing) && "detected" %in% names(phasing)) unname(as.character(phasing[["detected"]])) else NA_character_
  set = if (isTRUE(votes) && identical(det, "chromosome")) "normal_att" else "normal"
  why = if (!isTRUE(votes)) "no allele votes" else if (is.na(det)) "no phasing record" else sprintf("phasing regime %s", det)
  list(set = set, requested = req, reason = sprintf("states_normal = \"auto\": %s", why))
}

# run note of the normal-mode state set
normal_states_note = function(ss, params) {
  sprintf("state set %s (%s)%s", ss$set, ss$reason,
          if (ss$set == "normal_att") sprintf("; loss and CN-LOH rows over f %s",
                                              paste(sprintf("%g", normal_att_grid(params)), collapse = ", ")) else "")
}

# best-fitting major-haplotype fraction of the called state (state_comb) of each scored row: the f of the best
# allelic row of that state as scored, i.e. the oriented per-row LLR (ar_<row_id>, score_cells(keep_rows = TRUE))
# with the windowed term substituted as score_cells(window = ) does (a loss carried by the windowed LLR at 0.98 has
# f_state 0.98, not the attenuated grid point its oriented votes fit best); NA for neutral / depth-only rows
state_f = function(sc, states, window = "none", params = caller_defaults()) {
  ns = as.data.table(states)[state != "neutral"]
  out = rep(NA_real_, nrow(sc))
  wmin = params$win_min %||% caller_defaults()$win_min
  arow = function(x, f, i) {
    a = sc[[paste0("ar_", x)]][i]
    wc = win_col(f)
    if (window == "none" || !wc %in% names(sc)) a else win_substitute(a, as.numeric(sc[[wc]][i]), window, wmin)
  }
  for (s in unique(ns$state)) {
    r = which(ns$state == s)
    i = which(sc$state_comb == s)
    if (!length(i)) next
    A = do.call(cbind, lapply(r, function(k) arow(ns$row_id[k], ns$f[k], i)))
    b = max.col(A, ties.method = "first")
    out[i] = ns$f[r][b]
  }
  noal = if ("n_hap" %in% names(sc)) which(is.na(sc$n_hap) | sc$n_hap <= 0) else integer()
  out[noal] = NA_real_
  out
}

# states without any depth shift (CN-LOH): purely allelic, undefined on depth-only (allelic_ok FALSE) rows
pure_allelic_states = function(ns) {
  sn = unique(ns$state)
  sn[vapply(sn, function(s) all(ns$shift[ns$state == s] == 0), logical(1))]
}

# states that share an identical allelic row set are indistinguishable by alleles: one label
# ("loss_or_cnloh" in the normal set), in table order
allelic_classes = function(ns) {
  sn = unique(ns$state)
  fkey = vapply(sn, function(s) paste(sprintf("%.15g", sort(unique(ns$f[ns$state == s]))), collapse = ","), character(1))
  u = unique(fkey)
  list(label = vapply(u, function(k) paste(sn[fkey == k], collapse = "_or_"), character(1)),
       states = lapply(u, function(k) sn[fkey == k]))
}

# ---- scoring ---------------------------------------------------------------------------------------

#' Per-state log-likelihood ratios and scores per cell x region
#'
#' Per state (vs neutral): depth term = [ll_depth_shift()] with
#' `mu = shift / pmax(ifelse(is.na(sd_null), 1, sd_null), sd_floor)` under the
#' Student-t null of the row's class x stratum ([match_depth_null()]) or
#' N(0, 1); allelic term = best of the state's rows of [ll_allelic()]
#' (two-sided, or one-sided with `sided = "one"`); combined = sum (missing channels contribute 0). A state whose
#' rows have different shifts (tumour `amp`) takes the best row of depth +
#' alleles and reports that row's two terms.
#' @param d table with `z`, `sd_null`, `nA`, `n_hap` (or `nB`), and `class`,
#'   `stratum` for the t model
#' @param states [caller_states()] table
#' @param tpar [fit_depth_null()] output (t model)
#' @param rho beta-binomial overdispersion of the null allele votes ([fit_allelic_null()]): one value, or one
#'   per row (e.g. per chromosome, [rho_by_chrom()]); rows are then scored in groups of equal rho
#' @param eps allele error floor
#' @param depth_model "t" or "gauss"
#' @param params [caller_defaults()] (`sd_floor`, `eps`)
#'
#' With `params$haploid_model` and a `ploidy` column, the rows with `ploidy` 1 (male chrX / chrY) take the depth term
#' of the one-copy states ([caller_states()] `ploidy = 1`): shift `h` per row `log2((2^h e + 0.5) / (e + 0.5))` (the
#' row's expected count `e`; `h` when `d` has no `e`), [ll_depth_shift()] with `one_sided = TRUE`; states without a
#' one-copy row (CN-LOH) are excluded on those rows (`cl_<state>` = -Inf). A column `z_scale` (one-copy rows,
#' [haploid_z_scale()]) widens their null: the depth term uses `z / z_scale` and `sd_null x z_scale`.
#' @param keep_rows also return per-row allelic LLRs `ar_<row_id>` (and
#'   per-row depth LLRs `dr_<row_id>` of multi-shift states); needed by [pool_scores()]
#' @param sided allelic term: `"two"` (default) = the better of `f` and `1 - f` per allelic row (votes in an arbitrary
#'   orientation); `"one"` = `f` on haplotype A only (votes already oriented to the state's major haplotype, e.g. by a
#'   clone pseudobulk in the tumour-mode confirmation), so imbalance of the opposite homologue scores negative. Applies to
#'   every allelic row, including the per-row columns of `keep_rows`
#' @param window windowed allele term ([window_allelic_features()], columns `wal_f<fff>` of `d`): `"none"` (default)
#'   = the oriented term only; `"max"` = per allelic row the better of the oriented LLR and the windowed LLR `W(f)` at
#'   the row's f, where `W(f)` exceeds `params$win_min` (below it the row keeps the oriented term, so that null-level
#'   window values do not enter the scores and thresholds); `"only"` = `W(f)` alone. Rows whose window column is NA, and rows of fractions without a column,
#'   keep the oriented term. The per-row columns of `keep_rows` (`ar_<row_id>`, used by the pooled scores) stay
#'   oriented ([caller_normal()] puts the windowed term into those of the loss and CN-LOH rows before pooling,
#'   [pool_window_rows()]). Ignored with `sided = "one"`
#' @return copy of `d` with `dl_<state>`, `al_<state>`, `cl_<state>` per
#'   non-neutral state, `s_comb` (best combined LLR), `state_comb` (argmax,
#'   ties to the first state in table order), `s_depth` (|z|), `state_depth`
#'   (sign), `s_allelic` (best allelic LLR), `state_allelic` (best allelic
#'   class, e.g. `loss_or_cnloh`)
#' @export
score_cells = function(d, states = caller_states("normal"), tpar = NULL, rho, eps = params$eps,
                       depth_model = c("t", "gauss"), params = caller_defaults(), keep_rows = FALSE, sided = c("two", "one"),
                       window = c("none", "max", "only")) {
  depth_model = match.arg(depth_model)
  two = match.arg(sided) == "two"
  window = match.arg(window)
  if (!two) window = "none"                                  # one-sided (clone-oriented) votes: no windowed term
  d = copy(as.data.table(d))
  n = nrow(d)
  if (!"z" %in% names(d)) d[, z := NA_real_]
  if (!"sd_null" %in% names(d)) d[, sd_null := NA_real_]
  nA = if ("nA" %in% names(d)) as.numeric(d$nA) else rep(0, n)
  nh = if ("n_hap" %in% names(d)) as.numeric(d$n_hap) else if ("nB" %in% names(d)) nA + d$nB else rep(0, n)
  ns = as.data.table(states)[state != "neutral"]
  if (nrow(ns) == 0) stop("score_cells: no non-neutral state")
  sn = unique(ns$state)
  sdp = pmax(fifelse(is.na(d$sd_null), 1, d$sd_null), params$sd_floor)
  tp = NULL
  if (depth_model == "t") {
    if (is.null(tpar)) stop("score_cells: depth_model 't' needs `tpar` (fit_depth_null)")
    tp = match_depth_null(d, tpar)
  }
  fk = function(x) sprintf("%.17g", x)
  dcache = list()
  for (s in unique(ns$shift)) dcache[[fk(s)]] = if (s == 0) rep(0, n) else ll_depth_shift(d$z, s / sdp, tp)
  acache = list()
  if (length(rho) != 1 && length(rho) != n) stop("score_cells: `rho` must be one value or one per row")
  rgrp = if (length(rho) > 1 && length(unique(rho)) > 1) split(seq_len(n), rho) else NULL   # per-row rho: score by group
  if (length(rho) > 1 && is.null(rgrp)) rho = rho[1]
  for (f in unique(ns$f)) {
    if (is.null(rgrp)) a = ll_allelic(nA, nh, f, rho, eps, two_sided = two) else {
      a = numeric(n)
      for (g in rgrp) a[g] = ll_allelic(nA[g], nh[g], f, rho[g[1]], eps, two_sided = two)
    }
    acache[[fk(f)]] = fifelse(is.na(a), 0, a)
  }
  ar = lapply(seq_len(nrow(ns)), function(i) acache[[fk(ns$f[i])]])
  names(ar) = ns$row_id
  ar_out = ar                                                # per-row columns (pools): always the oriented term
  # windowed allele term (window_allelic_features()): per allelic row with a `wal_<f>` column, the better of the
  # oriented and the windowed LLR where the windowed LLR exceeds `win_min` ("max"), or the windowed LLR alone ("only");
  # rows where the column is NA keep the oriented term
  if (window != "none") {
    wmin = params$win_min %||% caller_defaults()$win_min
    wcache = list()
    for (f in unique(ns$f)) {
      wc = win_col(f)
      if (!wc %in% names(d)) next
      wcache[[fk(f)]] = win_substitute(acache[[fk(f)]], as.numeric(d[[wc]]), window, wmin)
    }
    if (length(wcache)) for (i in seq_len(nrow(ns))) if (!is.null(wcache[[fk(ns$f[i])]])) ar[[i]] = wcache[[fk(ns$f[i])]]
  }
  cl = list()
  for (s in sn) {
    r = which(ns$state == s)
    if (length(unique(ns$shift[r])) == 1) {
      dl = dcache[[fk(ns$shift[r[1]])]]
      al = if (length(r) == 1) ar[[r]] else do.call(pmax, unname(ar[r]))
      cs = dl + al
    } else {
      comb = lapply(r, function(i) dcache[[fk(ns$shift[i])]] + ar[[i]])
      best = max.col(do.call(cbind, comb), ties.method = "first")
      D = do.call(cbind, lapply(r, function(i) dcache[[fk(ns$shift[i])]]))
      A = do.call(cbind, ar[r])
      idx = cbind(seq_len(n), best)
      dl = D[idx]; al = A[idx]; cs = do.call(pmax, comb)
    }
    set(d, j = paste0("dl_", s), value = dl)
    set(d, j = paste0("al_", s), value = al)
    set(d, j = paste0("cl_", s), value = cs)
    cl[[s]] = cs
  }
  # one-copy rows (params$haploid_model, `ploidy` 1: male chrX / chrY): depth term at the one-copy shifts of
  # caller_states(ploidy = 1), per row at the expected count `e` with the features' pseudocount, under the one-sided
  # alternative; states without a one-copy row are excluded there
  hp = one_copy_rows(d, params)
  if (length(hp)) {
    hs = caller_states("normal", params, ploidy = 1)[state != "neutral"]
    ee = if ("e" %in% names(d)) as.numeric(d$e[hp]) else rep(NA_real_, length(hp))
    tph = if (is.null(tp)) NULL else tp[hp]
    zk = if ("z_scale" %in% names(d)) as.numeric(d$z_scale[hp]) else rep(1, length(hp))
    zk[!is.finite(zk) | zk <= 0] = 1
    for (s in sn) {
      k = match(s, hs$state)
      if (is.na(k)) {
        cl[[s]][hp] = -Inf
        set(d, i = hp, j = paste0("cl_", s), value = -Inf)
        next
      }
      h = hs$shift[k]
      shr = one_copy_shift(h, ee)
      dl = ll_depth_shift(d$z[hp] / zk, shr / (sdp[hp] * zk), tph, one_sided = TRUE)
      cs = dl + d[[paste0("al_", s)]][hp]
      set(d, i = hp, j = paste0("dl_", s), value = dl)
      set(d, i = hp, j = paste0("cl_", s), value = cs)
      cl[[s]][hp] = cs
    }
  }
  # depth-only rows (allelic_ok FALSE: male chrX / chrY): a purely allelic state (no depth shift, e.g. CN-LOH) has
  # no evidence there; its LLR would be 0 and could win the argmax over negative depth states, so it is excluded
  noal = if ("allelic_ok" %in% names(d)) which(d$allelic_ok %in% FALSE) else integer()
  if (length(noal)) for (s in pure_allelic_states(ns)) {
    cl[[s]][noal] = -Inf
    set(d, i = noal, j = paste0("cl_", s), value = -Inf)
  }
  M = do.call(cbind, cl)
  set(d, j = "s_comb", value = if (length(cl) == 1) cl[[1]] else do.call(pmax, unname(cl)))
  set(d, j = "state_comb", value = sn[max.col(M, ties.method = "first")])
  zz = fifelse(is.na(d$z), 0, d$z)
  set(d, j = "s_depth", value = abs(zz))
  set(d, j = "state_depth", value = fifelse(zz < 0, "loss", "gain"))
  set(d, j = "s_allelic", value = if (length(ar) == 1) ar[[1]] else do.call(pmax, unname(ar)))
  ac = allelic_classes(ns)
  A = do.call(cbind, lapply(ac$states, function(ss) {
    r = which(ns$state %in% ss)
    if (length(r) == 1) ar[[r]] else do.call(pmax, unname(ar[r]))
  }))
  set(d, j = "state_allelic", value = unname(ac$label)[max.col(A, ties.method = "first")])
  if (keep_rows) {
    for (i in seq_len(nrow(ns))) set(d, j = paste0("ar_", ns$row_id[i]), value = ar_out[[i]])
    for (s in sn) {
      r = which(ns$state == s)
      if (length(unique(ns$shift[r])) > 1) for (i in r) set(d, j = paste0("dr_", ns$row_id[i]), value = dcache[[fk(ns$shift[i])]])
    }
  }
  d[]
}

# Per-row log2 shift of a one-copy state of log2 shift `h` (caller_states(ploidy = 1)) at the row's expected count `e`
# with the pseudocount of the features (log2((x + 0.5) / (e + 0.5))): a complete loss (x = 0) of a region with few
# expected fragments reaches it. `h` itself where e is NA or negative.
one_copy_shift = function(h, e) fifelse(is.finite(e) & e >= 0, log2((2^h * e + 0.5) / (e + 0.5)), h)

# ---- folds and thresholds -------------------------------------------------------------------------

#' Cross-validation folds of cells
#'
#' Random, balanced folds over cells (or over their origins: spiked copies
#' inherit the fold of the cell they were made from, so a copy and its
#' original are never in different folds).
#' @param cells cell ids (may repeat, e.g. one per row)
#' @param n_folds number of folds
#' @param seed RNG seed
#' @param origin optional origin id per entry of `cells`
#' @return integer fold (1..n_folds) per entry of `cells`
#' @export
assign_folds = function(cells, n_folds = 4, seed = 1, origin = NULL) {
  rng = rng_save(); on.exit(rng_restore(rng), add = TRUE)
  base = if (is.null(origin)) as.character(cells) else fifelse(is.na(origin), as.character(cells), as.character(origin))
  u = unique(base)
  set.seed(seed)
  fu = sample(rep_len(seq_len(n_folds), length(u)))
  as.integer(fu[match(base, u)])
}

# null rows: `null` if given, else `is_null`, else null_cell & null_region & eligible
null_flag = function(d, null = NULL) {
  if (!is.null(null)) {
    if (length(null) != nrow(d)) stop("null flag must have one value per row")
    return(!is.na(null) & as.logical(null))
  }
  if ("is_null" %in% names(d)) return(!is.na(d$is_null) & d$is_null)
  if (!"null_cell" %in% names(d)) stop("no null definition: need `is_null` or `null_cell` (+ null_region, eligible)")
  v = d$null_cell
  if ("null_region" %in% names(d)) v = v & d$null_region
  if ("eligible" %in% names(d)) v = v & d$eligible
  !is.na(v) & v
}

q7 = function(x, q) {
  x = x[is.finite(x)]
  if (length(x) == 0) NA_real_ else unname(quantile(x, q, type = 7))
}

# The calling rule, used by every comparison of a score with its null threshold (per-cell, pooled and tumour
# confirmation calls, and the false-call accounting on the null rows): called when the score exceeds the threshold
# and 0, `score > max(thr, 0)`. A score is a log-likelihood ratio against neutral; in a vote-rich class the null
# quantile can be negative (the allele terms are negative under the null in proportion to the votes), and without
# the floor a row would be called while every state is less likely than neutral (or, scoring exactly 0 without
# votes, as CN-LOH). The thresholds tables keep the null quantile itself. NA score or threshold: NA.
above_thr = function(score, thr) score > pmax(thr, 0)

group_key = function(d, by) {
  if (length(by) == 0) return(rep("all", nrow(d)))
  do.call(paste, c(lapply(by, function(b) as.character(d[[b]])), sep = "\r"))
}

# The null rows a group's threshold is trained on ([budget_thresholds()]; also the calibration rows of [event_fdr()]).
# Levels: 1 = the `by` group, then `by` without the vote stratum (`hstratum`), then without the depth stratum
# (`stratum`). A group with fewer than `min_null` null rows at level 1 takes the first coarser level with `min_null`
# rows, else the coarsest (by = class x stratum: the class). `isn` = null flag per row of `d`. A class without null
# rows whose rows have an `sd_class` with null rows (named events; when `d` has `sd_class`) borrows the null rows
# (and the fallback levels) of that sd_class: its groups carry `borrowed_from`.
# Returns list(levels = the `by` columns per level, groups = unique `by` rows of d (+ `borrowed_from` when a class
#              borrows) with key_ (their level-1 key; that of the sd_class for borrowed groups), level = the level
#              used per group, use = per group the indices (rows of d) of its null rows, borrowed = a class borrows)
threshold_null_rows = function(d, by, isn, min_null) {
  levs = list(by); cur = by
  for (drop in c("hstratum", "stratum")) if (drop %in% cur) { cur = setdiff(cur, drop); levs[[length(levs) + 1]] = cur }
  # classes without null rows (named events) borrow the null rows of their sd_class
  src = NULL
  if ("class" %in% by && "sd_class" %in% names(d)) {
    cls = as.character(d$class); sdc = as.character(d$sd_class)
    has = unique(cls[isn])
    b = !cls %in% has & !is.na(sdc) & sdc != cls & sdc %in% has
    if (any(b)) src = fifelse(b, sdc, NA_character_)
  }
  groups = if (is.null(src)) unique(d[, by, with = FALSE]) else unique(cbind(d[, by, with = FALSE], borrowed_from = src))
  gsrc = groups
  if (!is.null(src)) gsrc = copy(groups)[!is.na(borrowed_from), class := borrowed_from]
  groups[, key_ := group_key(gsrc, by)]
  ni = which(isn)
  idx_l = lapply(levs, function(l) split(ni, group_key(d, l)[ni]))
  key_l = lapply(levs, function(l) group_key(gsrc, l))
  level = integer(nrow(groups)); use = vector("list", nrow(groups))
  for (g in seq_len(nrow(groups))) {
    l = 1L
    u = idx_l[[1]][[key_l[[1]][g]]] %||% integer()
    while (length(u) < min_null && l < length(levs)) {
      l = l + 1L
      u = idx_l[[l]][[key_l[[l]][g]]] %||% integer()
    }
    level[g] = l; use[[g]] = u
  }
  list(levels = levs, groups = groups, level = level, use = use, borrowed = !is.null(src))
}

#' Null thresholds at the false-call budget
#'
#' Type-7 quantile `q` of each score on the null rows ([budget_threshold()]
#' compatible), per `by` group (class x stratum). With `cv = TRUE` one
#' threshold per fold k, trained on the null rows of all other folds (applied
#' to fold k), plus fold 0 trained on all null rows. A group with fewer than
#' `min_null` null rows uses the group pooled over strata (the class-wide
#' threshold), flagged `pooled_fallback`.
#'
#' With a vote stratum (`hstratum` column, [assign_hstratum()]; `calib = "votes"`) the groups are class x
#' stratum x hstratum, and a group short of `min_null` null rows falls back to its class x stratum, then to
#' its class (the first with `min_null` rows, else the class).
#'
#' A class without any null row whose rows have an `sd_class` with null rows (named `event` regions: never null
#' rows) takes the thresholds of that `sd_class`: its groups are keyed by class x sd_class x the other `by`
#' columns and use the null rows (and the fallback levels) of the `sd_class`, so every fold / stratum gets the
#' same threshold as the `sd_class` rows of that group. Those threshold rows carry `borrowed_from` (the
#' sd_class; the column is only added when a class borrows) and [apply_thresholds()] matches them on the rows'
#' `sd_class`.
#' @param d scored rows with the `by` columns, `fold` (cv) and a null definition
#' @param scores score columns
#' @param by grouping columns (default class x stratum, plus `hstratum` when `d` has that column)
#' @param q null quantile
#' @param cv per-fold thresholds
#' @param min_null minimal null rows of a group before falling back
#' @param params [caller_defaults()]
#' @param null optional logical null flag per row (default `is_null`, else
#'   `null_cell & null_region & eligible`)
#' @return thresholds table (check_thresholds schema; `stratum` = "all" when not in `by`; `borrowed_from` when a
#'   class borrows its sd_class's thresholds)
#' @export
budget_thresholds = function(d, scores = c("s_depth", "s_allelic", "s_comb"), by = c("class", "stratum", if ("hstratum" %in% names(d)) "hstratum"),
                             q = params$null_q, cv = TRUE, min_null = params$min_null_rows,
                             params = caller_defaults(), null = NULL) {
  d = as.data.table(d)
  isn = null_flag(d, null)
  fold = if (cv && "fold" %in% names(d)) as.integer(d$fold) else rep(0L, nrow(d))
  folds = setdiff(sort(unique(fold[!is.na(fold)])), 0L)
  tg = threshold_null_rows(d, by, isn, min_null)
  groups = tg$groups
  out = list()
  for (g in seq_len(nrow(groups))) {
    use = tg$use[[g]]
    fb = tg$level[g] > 1L
    fu = fold[use]
    for (fo in c(0L, folds)) {
      tr = if (fo == 0L) rep(TRUE, length(use)) else !is.na(fu) & fu != fo
      for (s in scores) {
        out[[length(out) + 1]] = list(g = g, score = s, fold = fo, thr = q7(d[[s]][use[tr]], q), n_null = sum(tr), pooled_fallback = fb)
      }
    }
  }
  res = rbindlist(out)
  res = cbind(groups[res$g, c(by, if (tg$borrowed) "borrowed_from"), with = FALSE], res[, !"g"])
  if (!"stratum" %in% by) res[, stratum := "all"]
  if (!"class" %in% by) res[, class := "all"]
  res[, `:=`(q = q, n_null = as.integer(n_null), fold = as.integer(fold))]
  for (b in intersect(c("class", "stratum", "hstratum"), names(res))) set(res, j = b, value = as.character(res[[b]]))
  setcolorder(res, c("score", "class", "stratum", "fold", "q", "thr", "n_null", "pooled_fallback"))
  res[]
}

#' Apply null thresholds to scored rows
#'
#' Adds `thr_<score>` and `call_<score>` (`score > max(thr, 0)`, strict: a call also needs a positive
#' log-likelihood ratio; `thr_<score>` is the threshold itself, which can be negative). A row
#' whose `fold` has a threshold in the table gets that fold's (cross-validated)
#' threshold; other rows (no `fold` column, fold 0, a fold the table does not have, or a fold whose threshold is NA
#' because its training rows were empty) get fold 0. A thresholds table whose `stratum` is all "all"
#' (class-level, e.g. pooled) is matched on class only. A table with a non-NA `hstratum` column (vote
#' calibration) is also matched on the rows' `hstratum`. Threshold rows with a `borrowed_from` sd_class (a class
#' without null rows, [budget_thresholds()]) apply to the rows of that class whose `sd_class` is `borrowed_from`.
#' @param d scored rows
#' @param thr [budget_thresholds()] / [pooled_thresholds()] output
#' @param scores score columns to threshold
#' @return copy of `d` with the threshold and call columns
#' @export
apply_thresholds = function(d, thr, scores = unique(thr$score)) {
  d = copy(as.data.table(d))
  thr = as.data.table(thr)
  fold = if ("fold" %in% names(d)) as.integer(d$fold) else rep(0L, nrow(d))
  fold[is.na(fold)] = 0L
  for (s in scores) {
    tt = thr[score == s]
    if (nrow(tt) == 0) stop("apply_thresholds: no thresholds for score ", s)
    by = c(if (!all(tt$class == "all")) "class", if (!all(tt$stratum == "all")) "stratum",
           if ("hstratum" %in% names(tt) && !all(is.na(tt$hstratum))) "hstratum",
           if ("sexgrp" %in% names(tt) && !all(is.na(tt$sexgrp))) "sexgrp")
    if ("sexgrp" %in% by && !"sexgrp" %in% names(d)) stop("apply_thresholds: thresholds are keyed on sexgrp but the rows have no sexgrp column")
    if ("hstratum" %in% by && !"hstratum" %in% names(d)) stop("apply_thresholds: thresholds are keyed on hstratum but the rows have no hstratum column")
    kd = group_key(d, by); kt = group_key(tt, by)
    if ("class" %in% by && "borrowed_from" %in% names(tt) && any(!is.na(tt$borrowed_from))) {
      # borrowed thresholds: keyed on class x sd_class (rows of other classes keep an empty prefix)
      bp = unique(paste(tt$class, tt$borrowed_from, sep = "\r")[!is.na(tt$borrowed_from)])
      sdc = if ("sd_class" %in% names(d)) as.character(d$sd_class) else rep(NA_character_, nrow(d))
      kd = paste(fifelse(paste(d$class, sdc, sep = "\r") %in% bp, sdc, ""), kd, sep = "\n")
      kt = paste(fifelse(is.na(tt$borrowed_from), "", as.character(tt$borrowed_from)), kt, sep = "\n")
    }
    k1 = match(paste(kd, fold, sep = "\t"), paste(kt, tt$fold, sep = "\t"))
    k0 = match(paste(kd, 0L, sep = "\t"), paste(kt, tt$fold, sep = "\t"))
    k = fifelse(fold != 0L & !is.na(k1) & !is.na(tt$thr[k1]), k1, k0)      # an NA fold threshold (empty training set): fold 0
    th = tt$thr[k]
    set(d, j = paste0("thr_", s), value = th)
    set(d, j = paste0("call_", s), value = above_thr(d[[s]], th))
  }
  d[]
}

#' Realised false-call rates on the null rows
#'
#' @param d rows with `call_<score>` columns ([apply_thresholds()]) and a null definition
#' @param scores scores (without the `call_` prefix)
#' @param by grouping of the per-1,000 rates
#' @param null optional null flag per row
#' @return list: `rates` (by, score, n_null, n_called, per_1000) and
#'   `per_cell` (score, n_cells, events_per_cell = called autosomal arm null
#'   rows per null cell averaged over null cells (the D1' analogue),
#'   frac_cells = fraction of null cells with at least one)
#' @export
realised_false_calls = function(d, scores = "s_comb", by = c("class", "stratum"), null = NULL) {
  d = as.data.table(d)
  isn = null_flag(d, null)
  x = d[isn]
  chrom = if ("chrom" %in% names(x)) x$chrom else sub("[pq]$", "", sub(":.*$", "", sub("^[^|]*\\|", "", x$region)))
  arm_rows = x$class == "arm" & chrom %in% paste0("chr", 1:22)
  rates = list(); pc = list()
  for (s in scores) {
    cc = x[[paste0("call_", s)]]
    r = cbind(x[, by, with = FALSE], cc_ = cc)[, .(n_null = sum(!is.na(cc_)), n_called = sum(cc_, na.rm = TRUE)), by = by]
    r[, `:=`(score = s, per_1000 = 1000 * n_called / n_null)]
    rates[[s]] = r
    a = data.table(cell = x$cell[arm_rows], k = cc[arm_rows])[, .(k = sum(k, na.rm = TRUE)), by = cell]
    pc[[s]] = data.table(score = s, n_cells = nrow(a), events_per_cell = if (nrow(a)) mean(a$k) else NA_real_,
                         frac_cells = if (nrow(a)) mean(a$k > 0) else NA_real_)
  }
  rates = rbindlist(rates)
  setcolorder(rates, c(by, "score"))
  list(rates = rates[], per_cell = rbindlist(pc))
}

# ---- vote strata and per-chromosome allelic rho ---------------------------------------------------

#' Vote strata: bins of the allele votes per class x depth stratum
#'
#' Under the null the allelic LLR of a fixed gain fraction f is linear in nA: its mean is about
#' `n_hap x 0.5 log(4 f (1 - f))` and its spread grows with sqrt(n_hap), so one null quantile per class is set
#' by the vote-rich regions (large chromosomes) and is too loose for vote-poor ones (small chromosomes such as
#' chr21 carry several times fewer votes than chr1). Thresholds keyed on class x stratum x `hstratum` (bins of n_hap) pool regions with similar
#' vote counts instead of estimating one threshold per region.
#'
#' Per class x stratum, the null rows with votes (`n_hap > 0`) are cut at their type-7 quantiles into
#' `k = max(1, min(n_bins, floor(n / min_null)))` bins of (nearly) equal size, so a bin keeps `min_null`
#' null rows. Bin i covers `lo < n_hap <= hi`. [assign_hstratum()] labels rows `h1`..`hk`, `none` (no votes)
#' or `all` (a class x stratum without bins).
#' @param d rows with `class`, `stratum`, `n_hap` and a null definition ([budget_thresholds()])
#' @param n_bins maximal bins per class x stratum (`params$vote_bins`)
#' @param min_null minimal null rows per bin (`params$min_null_rows`)
#' @param null optional logical null flag per row
#' @param params [caller_defaults()]
#' @return data.table class, stratum, hstratum, lo, hi, n_null (null rows with votes in the class x stratum)
#' @export
vote_bins = function(d, n_bins = params$vote_bins, min_null = params$min_null_rows, null = NULL, params = caller_defaults()) {
  d = as.data.table(d)
  miss = setdiff(c("class", "stratum", "n_hap"), names(d))
  if (length(miss)) stop("vote_bins: d lacks ", paste(miss, collapse = ", "))
  isn = null_flag(d, null)
  x = data.table(class = as.character(d$class[isn]), stratum = as.character(d$stratum[isn]), n = as.numeric(d$n_hap[isn]))[is.finite(n) & n > 0]
  if (!nrow(x)) return(data.table(class = character(), stratum = character(), hstratum = character(), lo = numeric(), hi = numeric(), n_null = integer()))
  out = x[, {
    k = max(1L, min(as.integer(n_bins), as.integer(floor(.N / max(min_null, 1)))))
    br = if (k > 1) unique(stats::quantile(n, seq_len(k - 1) / k, type = 7, names = FALSE)) else numeric()
    .(hstratum = paste0("h", seq_len(length(br) + 1L)), lo = c(0, br), hi = c(br, Inf), n_null = .N)
  }, by = .(class, stratum)]
  out[, n_null := as.integer(n_null)]
  out[]
}

#' Vote stratum of each row
#'
#' @param d rows with `class`, `stratum`, `n_hap`
#' @param bins [vote_bins()] output
#' @return character vector: `h<i>` (bin of the row's class x stratum), `none` (n_hap 0 or NA) or `all`
#'   (class x stratum without bins). Rows of a class without bins (named `event` regions) use the bins of their
#'   `sd_class` when `d` has that column (they borrow its thresholds, [budget_thresholds()]).
#' @export
assign_hstratum = function(d, bins) {
  bins = as.data.table(bins)
  n = as.numeric(d$n_hap)
  none = is.na(n) | n <= 0
  h = rep("all", length(n))
  cls = as.character(d$class)
  if ("sd_class" %in% names(d)) {
    b = !cls %in% bins$class & as.character(d$sd_class) %in% bins$class
    cls[b] = as.character(d$sd_class)[b]
  }
  key = paste(cls, d$stratum, sep = "\r")
  bk = paste(bins$class, bins$stratum, sep = "\r")
  for (k in unique(bk)) {
    i = which(key == k & !none)
    if (!length(i)) next
    hi = bins$hi[bk == k]
    br = hi[is.finite(hi)]
    h[i] = paste0("h", findInterval(n[i], br, left.open = TRUE) + 1L)
  }
  h[none] = "none"
  h
}
utils::globalVariables(c("hstratum", "lo", "hi"))

#' Per-chromosome allelic overdispersion, shrunk to the global
#'
#' The beta-binomial rho of the null allele votes can differ between chromosomes (small chromosomes up to
#' about twice the genome-wide value), so one global rho under-penalises the allelic tails of the more overdispersed ones.
#' Per chromosome, rho is fitted ([fit_allelic_null()]) on the null rows of `classes` (default the arms, as the
#' global rho) and shrunk to the global: `rho_c = (n x rho_raw + k x rho_global) / (n + k)`, n = null rows with
#' votes. Chromosomes without null rows (chrX in normal mode) keep the global rho ([rho_rows()]).
#' @param d rows with `nA`, `n_hap`, `class`, `chrom` (or a parsable `region`) and a null definition
#' @param rho global rho (NULL: fitted on the same rows)
#' @param k shrinkage pseudo-count (null rows; `params$rho_chrom_k`)
#' @param null optional logical null flag per row
#' @param classes region classes of the fit
#' @param params [caller_defaults()]
#' @return data.table chrom, n_rows, rho_raw, rho_global, w (= n / (n + k)), rho
#' @export
rho_by_chrom = function(d, rho = NULL, k = params$rho_chrom_k, null = NULL, classes = "arm", params = caller_defaults()) {
  d = as.data.table(d)
  isn = null_flag(d, null)
  ch = if ("chrom" %in% names(d)) d$chrom else region_chrom(d$region, d$class)
  ok = isn & d$class %in% classes & !is.na(d$n_hap) & d$n_hap > 0
  if (!any(ok)) ok = isn & !is.na(d$n_hap) & d$n_hap > 0
  if (!any(ok)) stop("rho_by_chrom: no null rows with votes")
  if (is.null(rho)) rho = fit_allelic_null(d$nA[ok], d$n_hap[ok])
  f = fit_allelic_null(d$nA[ok], d$n_hap[ok], by = ch[ok])
  setnames(f, c("group", "rho"), c("chrom", "rho_raw"))
  f[, `:=`(rho_global = rho, w = n_rows / (n_rows + k), rho = (n_rows * rho_raw + k * rho) / (n_rows + k))]
  setcolorder(f, c("chrom", "n_rows", "rho_raw", "rho_global", "w", "rho"))
  f[order(match(chrom, paste0("chr", c(1:22, "X", "Y"))))]
}
utils::globalVariables(c("rho_raw", "rho_global"))

#' Per-row rho from a [rho_by_chrom()] table (the global rho where the chromosome has none)
#' @param d rows with `chrom` (or a parsable `region`)
#' @param tab [rho_by_chrom()] output
#' @param rho global rho
#' @return numeric vector, one per row
#' @export
rho_rows = function(d, tab, rho) {
  ch = if ("chrom" %in% names(d)) d$chrom else region_chrom(d$region, d$class)
  r = tab$rho[match(ch, tab$chrom)]
  r[is.na(r)] = rho
  r
}

# pooled threshold group of a chromosome: X, Y or A (autosome)
sex_group = function(chrom) fifelse(chrom %in% "chrX", "X", fifelse(chrom %in% "chrY", "Y", "A"))
utils::globalVariables("sexgrp")

#' Null spread of the one-copy rows relative to the autosomes (haploid model)
#'
#' The per-cell depth z of a region is its log2 ratio over the cell's null SD of its `sd_class`, a MAD over the
#' autosomal null regions of that class. A one-copy region carries half the fragments of a two-copy region of the
#' same size (and chrY is short and partly hard to map), so its z is wider than the autosomal null z: scored and
#' thresholded on the autosomal null scale it over-calls. Per sex chromosome (`sexgrp` X / Y) and `sd_class`, the
#' scale is `max(1, MAD(z of the one-copy rows of the null cells) / MAD(z of the autosomal null rows))` (arm,
#' chromosome and tile rows, eligible); the MAD is robust to a minority of cells with a sex-chromosome event among
#' the null cells (e.g. mosaic loss of Y in a few % of them). A group with fewer than `min_rows` rows keeps 1.
#' [caller_normal()] stores it as column `z_scale` of the one-copy rows; [score_cells()] then scores them with
#' `z / z_scale` (their null on the autosomal scale, so the thresholds of [haploid_thresholds()] apply).
#' @param d rows with `class`, `sd_class`, `chrom`, `z`, `ploidy`, `null_cell`, `eligible` and a null definition
#'   (`is_null`)
#' @param params [caller_defaults()] (tile sizes)
#' @param min_rows minimal one-copy null rows of a group
#' @return data.table sexgrp, sd_class, n (one-copy null rows), mad_h (their MAD of z), mad_a (autosomal null MAD of
#'   z of the class), scale
#' @export
haploid_z_scale = function(d, params = caller_defaults(), min_rows = 50) {
  d = as.data.table(d)
  if (!"sd_class" %in% names(d)) d = copy(d)[, sd_class := class]
  isn = null_flag(d)
  ref = data.table(sd_class = d$sd_class[isn], z = d$z[isn])[is.finite(z), .(mad_a = stats::mad(z)), by = sd_class]
  hr = d$ploidy %in% 1 & d$null_cell %in% TRUE & d$eligible %in% TRUE & d$class %in% c("arm", "chrom", names(params$tile_sizes))
  h = data.table(sexgrp = sex_group(d$chrom[hr]), sd_class = d$sd_class[hr], z = d$z[hr])[is.finite(z),
        .(n = .N, mad_h = stats::mad(z)), by = .(sexgrp, sd_class)]
  h[ref, mad_a := i.mad_a, on = "sd_class"]
  h[, scale := pmax(1, mad_h / mad_a)]
  h[n < min_rows | !is.finite(scale), scale := 1]
  h[order(sexgrp, match(sd_class, region_classes()))]
}
utils::globalVariables(c("mad_a", "mad_h", "i.mad_a", "z_scale"))

#' Per-cell thresholds of the one-copy rows (haploid model)
#'
#' With `params$haploid_model` the rows with `ploidy` 1 (male chrX / chrY) are depth-only and scored with the
#' one-copy states and a one-sided depth term ([score_cells()]). The autosomal class x stratum thresholds of `s_comb`
#' do not fit them: on autosomal null rows the allele term pulls every non-neutral state far below 0 (a chromosome
#' row carries hundreds of balanced votes), so the 0.999 quantile is negative for the large classes and a depth-only
#' row exceeds it far more often than 1 in 1,000.
#'
#' With `params$haploid_thr` (default) the thresholds of the one-copy rows come from the autosomal null rows (`is_null`)
#' scored as one-copy rows: depth only (no allele term), the one-copy states ([caller_states()] `ploidy = 1`) at each null
#' row's own expected count `e`, the one-sided depth term and the same Student-t null fit `tpar` of the row's class x
#' stratum (z is already standardised per cell by `sd_null`; the one-copy rows themselves are brought to this scale by
#' their `z_scale`, [haploid_z_scale()]); then [budget_thresholds()] (type-7 `null_q` quantile per
#' class x stratum, fold-cross-validated, class fallback below `min_null_rows`). This null is as large as the autosomal
#' one and is not selected on the sex chromosomes, so mosaic sex-chromosome events of the null cells (e.g. loss of Y)
#' cannot enter it. The same thresholds serve chrX and chrY (`sexgrp` X / Y). With `haploid_thr = FALSE` the one-copy
#' rows keep the autosomal `s_comb` thresholds of their class x stratum. Column `null_source` says which:
#' `autosomal_depth_only` or `autosomal`.
#' @param sc scored rows ([score_cells()]) with `ploidy`, `chrom`, `is_null`, `fold`, `z`, `sd_null`, `e` and the `by`
#'   columns
#' @param thr_auto the autosomal per-cell thresholds ([budget_thresholds()])
#' @param scores score columns
#' @param params [caller_defaults()]
#' @param states state set of the two-copy rows ([caller_states()]; its one-copy table is used)
#' @param tpar [fit_depth_null()] output (t model; NULL = Gaussian)
#' @param depth_model "t" or "gauss"
#' @param z_scale NULL or the [haploid_z_scale()] table: the null rows of group X / Y are scored with that group's
#'   spread `k` of their `sd_class` (z x k with `z_scale` k, i.e. shift / (sd_null k) on the autosomal z), as the
#'   one-copy rows are
#' @return thresholds table (check_thresholds schema) of the one-copy groups, with columns `sexgrp` and `null_source`
#' @export
haploid_thresholds = function(sc, thr_auto, scores = c("s_depth", "s_allelic", "s_comb"), params = caller_defaults(),
                              states = caller_states("normal", params), tpar = NULL, depth_model = c("t", "gauss"), z_scale = NULL) {
  depth_model = match.arg(depth_model)
  sc = as.data.table(sc); thr_auto = as.data.table(thr_auto)
  if (!"sd_class" %in% names(sc)) sc = copy(sc)[, sd_class := class]
  hcol = "hstratum" %in% names(sc)
  by = c("class", "stratum")
  hrow = sc$ploidy %in% 1
  grp = sex_group(sc$chrom)
  own = isTRUE(params$haploid_thr %||% TRUE)
  if (own) {
    nr = which(null_flag(sc))
    x0 = sc[nr, intersect(c("cell", "region", "class", "sd_class", "stratum", "fold", "chrom", "z", "sd_null", "e"), names(sc)), with = FALSE]
    x0[, `:=`(ploidy = 1L, nA = 0, n_hap = 0, allelic_ok = FALSE)]
    ph = utils::modifyList(params, list(haploid_model = TRUE))
    keep = unique(c(by, "fold", scores))
  }
  out = list()
  for (g in sort(unique(grp[hrow]))) {
    i = which(hrow & grp == g)
    gk = unique(sc[i, c(by, if (hcol) "hstratum"), with = FALSE])
    if (own) {
      # the autosomal null rows scored as one-copy rows of this sex chromosome: depth only, one-copy states at their own
      # e, one-sided term, and the group's null spread (z_scale k: shift / (sd_null k) as for the one-copy rows, whose
      # z / k is on the autosomal null scale)
      x = copy(x0)
      k = if (is.null(z_scale)) rep(1, nrow(x)) else as.data.table(z_scale)[sexgrp == g]$scale[match(x$sd_class, as.data.table(z_scale)[sexgrp == g]$sd_class)]
      k[is.na(k)] = 1
      x[, `:=`(z = z * k, z_scale = k)]
      x = score_cells(x, states, tpar, rho = 0.01, depth_model = depth_model, params = ph)
      tab = rbind(x[, keep, with = FALSE][, null_ := TRUE], sc[i, keep, with = FALSE][, null_ := FALSE])
      t = budget_thresholds(tab, scores, by = by, q = params$null_q, cv = TRUE, min_null = params$min_null_rows, params = params,
                            null = tab$null_)
      t = t[paste(class, stratum) %in% paste(gk$class, gk$stratum)]
      if (hcol) t = merge(t, unique(gk[, .(class, stratum, hstratum)]), by = c("class", "stratum"), allow.cartesian = TRUE, sort = FALSE)
      t[, null_source := "autosomal_depth_only"]
    } else {
      kb = c(by, if (hcol) "hstratum")
      t = thr_auto[group_key(thr_auto, kb) %in% group_key(gk, kb)]
      t[, `:=`(pooled_fallback = TRUE, null_source = "autosomal")]
    }
    t[, sexgrp := g]
    out[[g]] = t
  }
  res = rbindlist(out, fill = TRUE)
  if (nrow(res)) {
    res[, n_null := as.integer(n_null)]
    setcolorder(res, intersect(c("score", "class", "stratum", "fold", "q", "thr", "n_null", "pooled_fallback"), names(res)))
  }
  res[]
}
utils::globalVariables(c("null_", "null_source"))

#' Allelically overdispersed tiles (data-driven allelic mask)
#'
#' Per tile of class `size`, the method-of-moments beta-binomial overdispersion of the null rows' allele votes,
#' `rho = (sum (nA - n/2)^2 - sum n/4) / sum n (n - 1) / 4`, then `z_rho` = (log rho - median) / MAD of log rho
#' over the tiles with at least `min_votes` votes per null row. Tiles with `z_rho > k_mad` are masked: a local
#' stretch whose votes are far more overdispersed than the genome (e.g. a 5 Mb tile with rho 0.040 vs a
#' genome median of 0.011 over 5 Mb tiles) and that inflates the chromosome-level allelic LLRs of the cells. The votes of the
#' atoms in masked tiles ([atoms_in_tiles()]) are then left out of the allele features
#' ([update_allelic_features()], `call_scn(params$mask_allelic = TRUE)`).
#'
#' Shared allelic bias (`params$mask_f0`): per tile also the vote-weighted haplotype fraction of the null rows
#' `f0 = sum nA / sum n_hap`, its deviation `d0 = |f0 - 0.5|` and `z_f0` = (d0 - median) / MAD of d0 over the
#' assessed tiles. A tile is a bias outlier (`masked_f0`) when it is assessed, `z_f0 > f0_mad` and
#' `d0 > f0_min`: a stretch whose allele fraction is off 1:1 in the null cells for reasons that are not somatic
#' copy number (germline CNV or segmental duplication, imprinted or allele-specific accessible regions, mapping
#' bias, false heterozygous SNPs), against which the 1:1 allele null of every cell is wrong. The rule sees only
#' the null rows, but it cannot tell such a shared bias from a real clonal event whose carriers remain among the
#' null cells: an event frequent enough for that looks the same and can be masked (in a simulation with a focal
#' event in 35 % of cells, 60 of 96 carriers stayed in the null set and all four event tiles were masked). The
#' mask is a diagnostic to be read with the list of masked tiles, not a filter to apply blindly to samples that
#' may carry clonal events.
#' `|f0 - 0.5|` covers two orientations of the allele features: under `loo` (block) orientation the fraction is
#' major-oriented (a biased tile sits above 0.5), under chromosome-anchored orientation it sits at f0 or 1 - f0.
#' Under `mirrored` orientation each block counts its major allele, so f0 is above 0.5 in every tile by an amount
#' set by the votes per block: the statistic measures coverage, not shared bias, and `call_scn()` does not apply
#' the bias rule (it says so in the run notes and warns).
#' [allelic_bias_tiles()] gives the same table over all cells before calling.
#'
#' `rules` selects which flags make up `masked` (the tiles whose atoms are dropped): `"rho"` (the default and
#' the behaviour of earlier versions: `masked` = `masked_rho`), `"f0"`, or both (union).
#' @param feat_long features long table (class, region, chrom, nA, n_hap) with a null definition
#' @param null optional logical null flag per row
#' @param size tile class
#' @param k_mad threshold in MADs of log rho (`params$mask_rho_mad`)
#' @param min_votes minimal mean votes per null row of a tile for it to be assessed (`params$mask_min_votes`)
#' @param params [caller_defaults()]
#' @param f0_mad bias threshold in MADs of d0 (`params$mask_f0_mad`)
#' @param f0_min minimal deviation d0 of a bias outlier (`params$mask_f0_min`)
#' @param rules the rules that define `masked`: any of `"rho"`, `"f0"`
#' @return data.table tile, chrom, start, end, n_rows, votes, rho, z_rho, assessed, masked, f0, d0, z_f0,
#'   masked_rho, masked_f0 (one row per tile)
#' @export
allelic_noisy_tiles = function(feat_long, null = NULL, size = "5Mb", k_mad = params$mask_rho_mad, min_votes = params$mask_min_votes,
                               params = caller_defaults(), f0_mad = params$mask_f0_mad, f0_min = params$mask_f0_min,
                               rules = "rho") {
  rules = unique(as.character(rules))
  if (!length(rules) || !all(rules %in% c("rho", "f0"))) stop("allelic_noisy_tiles: `rules` must be \"rho\", \"f0\" or both")
  if ("f0" %in% rules && (is.null(f0_mad) || is.null(f0_min))) stop("allelic_noisy_tiles: the f0 rule needs f0_mad and f0_min (params$mask_f0_mad, mask_f0_min)")
  if (is.null(f0_mad)) f0_mad = 3
  if (is.null(f0_min)) f0_min = 0.03
  d = as.data.table(feat_long)
  isn = null_flag(d, null)
  ch = if ("chrom" %in% names(d)) d$chrom else region_chrom(d$region, d$class)
  i = which(isn & d$class == size)
  x = data.table(tile = d$region[i], chrom = ch[i], a = as.numeric(d$nA[i]), n = as.numeric(d$n_hap[i]))
  x[is.na(n), `:=`(n = 0, a = 0)]
  t = x[, .(n_rows = .N, votes = sum(n), S = sum((a - n / 2)^2), N4 = sum(n / 4), P = sum(n * (n - 1) / 4), A = sum(a)), by = .(tile, chrom)]
  t[, rho := fifelse(P > 0, pmax((S - N4) / P, 1e-6), NA_real_)]
  t[, assessed := !is.na(rho) & votes / n_rows >= min_votes]
  lr = log(t$rho[t$assessed])
  m = if (length(lr)) stats::median(lr) else NA_real_
  s = if (length(lr) > 1) stats::mad(lr) else NA_real_
  t[, z_rho := (log(rho) - m) / s]
  t[, masked_rho := assessed & is.finite(z_rho) & z_rho > k_mad]
  # shared allelic bias: vote-weighted null fraction, robust z of its deviation from 1:1 over the assessed tiles
  t[, f0 := fifelse(votes > 0, A / votes, NA_real_)]
  t[, d0 := abs(f0 - 0.5)]
  dv = t$d0[t$assessed]
  m0 = if (length(dv)) stats::median(dv) else NA_real_
  s0 = if (length(dv) > 1) stats::mad(dv) else NA_real_
  t[, z_f0 := (d0 - m0) / s0]
  t[, masked_f0 := assessed & !is.na(z_f0) & z_f0 > f0_mad & d0 > f0_min]
  t[, masked := ("rho" %in% rules & masked_rho) | ("f0" %in% rules & masked_f0)]
  t[, start := suppressWarnings(as.numeric(sub("^.*:", "", tile)))]
  t[, end := start + unname(params$tile_sizes[size])]
  t = t[, .(tile, chrom, start, end, n_rows, votes, rho, z_rho, assessed, masked, f0, d0, z_f0, masked_rho, masked_f0)]
  t[order(match(chrom, paste0("chr", c(1:22, "X", "Y"))), start)]
}
utils::globalVariables(c("assessed", "masked", "z_rho", "N4", "P", "tile", "votes", "A", "f0", "d0", "z_f0", "masked_rho", "masked_f0"))

#' Shared allelic bias per tile over all cells (diagnostic)
#'
#' The per-tile table of [allelic_noisy_tiles()] computed over every cell (not only null cells) and every
#' eligible row of a features object, before any caller run: the vote-weighted haplotype fraction `f0`, its
#' deviation `d0 = |f0 - 0.5|`, the robust z `z_f0` and the bias flag `masked_f0` (here also `masked`), next to
#' the overdispersion columns (`rho`, `z_rho`, `masked_rho`). Over all cells a frequent clonal event also shows up
#' as a bias; the caller's mask (`params$mask_f0`, `call_scn()`) uses the null cells only, which does not keep
#' an event out of the mask when its carriers remain among the null cells ([allelic_noisy_tiles()]).
#' @param features `scn_features` ([cell_features()]) or its features long table
#' @param size tile class
#' @param params [caller_defaults()] (`mask_min_votes`, `mask_rho_mad`, `mask_f0_mad`, `mask_f0_min`)
#' @return data.table as [allelic_noisy_tiles()], one row per tile, `masked` = `masked_f0`
#' @export
allelic_bias_tiles = function(features, size = "5Mb", params = caller_defaults()) {
  d = if (is.data.frame(features)) as.data.table(features) else as.data.table(features$long)
  if (is.null(d) || !nrow(d)) stop("allelic_bias_tiles: `features` must be an scn_features object or a features long table")
  use = if ("eligible" %in% names(d)) d$eligible %in% TRUE else rep(TRUE, nrow(d))
  allelic_noisy_tiles(d, null = use, size = size, params = params, rules = "f0")
}

#' Atoms whose start lies in the masked tiles
#' @param atoms atoms table (atom, chrom, start, end)
#' @param tiles [allelic_noisy_tiles()] output (rows with `masked`), or any table with chrom, start, end
#' @return integer atom ids
#' @export
atoms_in_tiles = function(atoms, tiles) {
  atoms = as.data.table(atoms); tiles = as.data.table(tiles)
  if ("masked" %in% names(tiles)) tiles = tiles[masked %in% TRUE]
  if (!nrow(tiles) || !nrow(atoms)) return(integer())
  hit = rep(FALSE, nrow(atoms))
  for (i in seq_len(nrow(tiles))) hit = hit | (atoms$chrom == tiles$chrom[i] & atoms$start >= tiles$start[i] & atoms$start < tiles$end[i])
  as.integer(atoms$atom[hit])
}

# t fits for every class x stratum (x sd_class) of d: a missing group takes, in this order, the fit of the row's sd_class in
# that stratum, the class pooled over strata (fit on the pooled null rows is not available here, so the medians
# over the class's strata), the sd_class pooled over strata (a named event in a stratum without a fit of its
# sd_class). With none of these (a class and sd_class without any null row, e.g. an event whose sd_class is not
# among the region classes) its parameters stay NA: such rows have no depth null, score NA and are never called
# (caller_normal() notes them)
complete_tpar = function(d, tpar) {
  tpar = as.data.table(tpar)
  need = unique(d[, intersect(c("class", "sd_class", "stratum"), names(d)), with = FALSE])
  if (!"sd_class" %in% names(need)) need[, sd_class := class]
  miss = need[!paste(class, stratum) %in% paste(tpar$class, tpar$stratum)]
  if (nrow(miss) == 0) return(tpar)
  # medians over strata, taken only when the class has fits (an aggregation without `by` on no rows gives a row of NA)
  pooled = function(x) x[, .(t_m = median(t_m), t_s = median(t_s), t_df = median(t_df))]
  add = list()
  for (i in seq_len(nrow(miss))) {
    m = miss[i]
    src = tpar[class == m$sd_class & stratum == m$stratum]
    if (nrow(src) == 0 && any(tpar$class == m$class, na.rm = TRUE)) src = pooled(tpar[class == m$class])
    if (nrow(src) == 0 && any(tpar$class == m$sd_class, na.rm = TRUE)) src = pooled(tpar[class == m$sd_class])
    if (nrow(src) == 0) src = data.table(t_m = NA_real_, t_s = NA_real_, t_df = NA_real_)
    add[[i]] = data.table(class = m$class, stratum = m$stratum, t_m = src$t_m[1], t_s = src$t_s[1], t_df = src$t_df[1], n = 0L,
                          sd_class = m$sd_class)
  }
  add = rbindlist(add)
  # one class x stratum completed for several sd_classes (named events of different sizes in one stratum): the added
  # rows keep their sd_class, on which match_depth_null() matches rows that have one; otherwise the table keeps its
  # class x stratum layout
  if (anyDuplicated(add[, .(class, stratum)])) {
    if (!"sd_class" %in% names(tpar)) tpar = copy(tpar)[, sd_class := NA_character_]
  } else add[, sd_class := NULL]
  rbind(tpar, add, fill = TRUE)
}

#' Robust overdispersion of null allele votes
#'
#' Median-based estimate of the beta-binomial rho that tolerates a minority of
#' imbalanced rows (events in a not yet cleaned null set): with
#' `zj = (nA + U - 1/2 - n/2) / sqrt(n/4)` (U uniform jitter, seeded) the
#' variance is `1 + (n - 1) rho + 1/(3n)`, and rho solves
#' `median(|zj| / sqrt(1 + (n - 1) rho + 1/(3n))) = qnorm(0.75)`. The MLE
#' ([fit_allelic_null()]) is used for the final null; this one only seeds the
#' null-cell selection.
#' @param nA votes for haplotype A
#' @param n total votes
#' @param min_n rows with fewer votes are ignored (normal approximation)
#' @param seed jitter seed
#' @return rho in `[1e-4, 0.5]`; the MLE when fewer than 50 rows have `n >= min_n`
#' @export
robust_rho = function(nA, n, min_n = 30, seed = 1) {
  ok = !is.na(n) & !is.na(nA) & n >= min_n
  if (!any(!is.na(n) & n > 0)) return(1e-4)
  if (sum(ok) < 50) return(fit_allelic_null(nA, n))
  rng = rng_save(); on.exit(rng_restore(rng), add = TRUE)
  set.seed(seed)
  a = nA[ok]; m = n[ok]
  zj = abs(a + runif(length(a)) - 0.5 - m / 2) / sqrt(m / 4)
  f = function(r) median(zj / sqrt(1 + (m - 1) * r + 1 / (3 * m))) - qnorm(0.75)
  if (f(1e-4) <= 0) return(1e-4)
  if (f(0.5) >= 0) return(0.5)
  stats::uniroot(f, c(1e-4, 0.5), tol = 1e-9)$root
}

# Parametric null thresholds: every template row (the current null rows: class, stratum, sd_null, n_hap) is
# re-drawn under the fitted null (z ~ location-scale t of its class x stratum, or N(0, 1); nA ~ BB(n_hap, 1/2,
# rho)), scored with the same states, and the type-7 q quantile of s_comb is taken per class x stratum. Rows are
# replicated until each group has at least n_sim draws. `groups` (optional: the `by` groups the thresholds must
# cover, e.g. every class x stratum of the scored rows): a group without template rows (every cell of a stratum
# dropped from the null set) takes the quantile of its class's simulated rows over strata (`pooled_fallback`), so
# that its rows are tested, not left without a threshold; a class without template rows gets none.
param_thresholds = function(tmpl, states, tpar, rho, q, params, depth_model = "t", n_sim = NULL, seed = 1,
                            by = c("class", "stratum"), groups = NULL) {
  rng = rng_save(); on.exit(rng_restore(rng), add = TRUE)
  n_sim = n_sim %||% max(2e4, ceiling(20 / (1 - q)))
  tm = as.data.table(tmpl)[, c(by, "sd_null", "n_hap"), with = FALSE]
  tm[, n_hap := fifelse(is.na(n_hap), 0, n_hap)]
  gk = group_key(tm, by)
  reps = ceiling(n_sim / table(gk)[gk])
  sim = tm[rep(seq_len(nrow(tm)), as.integer(reps))]
  set.seed(seed)
  n = nrow(sim)
  if (depth_model == "t") {
    tp = match_depth_null(sim, tpar, by)
    sim[, z := tp$t_m + tp$t_s * stats::rt(n, tp$t_df)]
  } else sim[, z := rnorm(n)]
  p = if (rho > 0) stats::rbeta(n, 0.5 * (1 - rho) / rho, 0.5 * (1 - rho) / rho) else rep(0.5, n)
  sim[, nA := as.numeric(rbinom(n, n_hap, p))]
  sc = score_cells(sim, states, tpar, rho, depth_model = depth_model, params = params)
  res = sc[, .(thr = q7(s_comb, q), n_null = .N), by = by]
  res[, pooled_fallback := FALSE]
  coarse = setdiff(by, "stratum")
  if (!is.null(groups) && length(coarse) && length(coarse) < length(by)) {
    g = unique(as.data.table(groups)[, by, with = FALSE])
    miss = g[!group_key(g, by) %in% group_key(res, by)]
    if (nrow(miss)) {
      rc = sc[, .(thr = q7(s_comb, q), n_null = .N), by = coarse]
      k = match(group_key(miss, coarse), group_key(rc, coarse))
      fb = miss[!is.na(k)][, `:=`(thr = rc$thr[k[!is.na(k)]], n_null = rc$n_null[k[!is.na(k)]], pooled_fallback = TRUE)]
      if (nrow(fb)) res = rbind(res, fb, use.names = TRUE)
    }
  }
  res[, `:=`(score = "s_comb", fold = 0L, q = q)]
  if (!"stratum" %in% by) res[, stratum := "all"]
  res[, n_null := as.integer(n_null)]
  setcolorder(res, c("score", "class", "stratum", "fold", "q", "thr", "n_null", "pooled_fallback"))
  res[]
}

#' Self-calibrated null cell set (normal tissue)
#'
#' Starts from all cells of `feat_long` minus `exclude` (e.g. multiplet-flagged
#' barcodes) and minus the cells of the windowed guard (see Details). Each iteration fits the depth t null per class x stratum and the
#' allelic rho on the null rows of the current set, scores every candidate
#' cell on the `classes` regions (chromosomes and arms) with `s_comb`,
#' thresholds at the selection quantile `q` and keeps the cells with at most
#' `max_calls` calls (it stops early, with no null cell, when no candidate is
#' left: every candidate guarded, or with more calls). Every iteration re-evaluates all candidates (a cell
#' dropped earlier can come back), so the set does not ratchet.
#'
#' Thresholds (`threshold`): "parametric" (default) re-draws the null rows
#' under the fitted model (t depth, beta-binomial alleles with [robust_rho()])
#' and takes the quantile of the simulated scores; it is not inflated by the
#' events it is meant to find (an empirical 99.9 % quantile of a set in which
#' more than 0.1 % of the rows carry events sits inside the events).
#' "empirical" uses fold-cross-validated quantiles of the current null rows
#' ([budget_thresholds()]), which is only safe when the starting set is nearly
#' clean. The default `q` (1e-4 tail per row) keeps the selection from
#' discarding null cells for their expected 1 / 1,000 false calls (~6 % of
#' cells at 63 chromosome + arm rows); the calling thresholds of
#' [caller_normal()] are empirical at `null_q` on the selected set.
#'
#' Only rows on `chroms` (default the autosomes) are scored: chrX in females
#' carries X-inactivation driven allelic imbalance and male chrX / chrY are
#' depth-only, so a chrX call says little about whether a cell's autosomes are
#' a clean null.
#' @param feat_long features long table (cell, region, class, stratum, z, sd_null, nA, n_hap; fold,
#'   null_region, eligible optional; chrom optional, else parsed from the region name)
#' @param states state set ([caller_states()])
#' @param params [caller_defaults()]; a partial list is completed with the defaults
#' @param n_iter iterations
#' @param max_calls cells with more calls than this are not null cells
#' @param exclude cells never in the null set
#' @param classes region classes used for the selection
#' @param depth_model "t" or "gauss"
#' @param threshold "parametric" or "empirical"
#' @param q selection quantile per row
#' @param n_sim simulated rows per class x stratum (parametric; default max(2e4, 20 / (1 - q)))
#' @param chroms chromosomes whose rows are scored (default autosomes chr1-chr22); NULL = all
#' @details Guard (cells never in the set, whatever their calls): with window columns in `feat_long`
#' ([window_allelic_features()]) and `params$null_win_guard` (default TRUE), cells with a scored row (`classes`, i.e.
#' chromosome and arm rows on `chroms`) whose largest windowed allele LLR over the fraction grid exceeds
#' `log(1 / (1 - q)) + log(#fractions)` (about 9.2 at the default `q`; under the null model `P(W > t) <= exp(-t)`,
#' Bonferroni over the fractions): an allelic imbalance private to the cell, which the oriented scores can miss.
#' The bound is per row, without a correction over the about 60 scored rows of a cell: the guard errs towards leaving a
#' cell out of the null set, which costs little (6 of 4,105 cells of a normal thyroid sample). It sees only chromosome
#' and arm rows, so a null cell can still carry a windowed call on a smaller tile. The selection's scores themselves
#' stay oriented, so that they match what the parametric thresholds simulate.
#' A class x stratum left without null rows in an iteration (every cell of a stratum dropped) is thresholded with
#' its class over strata (parametric: the class's simulated rows; empirical: the class fallback of
#' [budget_thresholds()]); a cell with an eligible row that still has no threshold is not assessed (`n_calls` NA)
#' and is never a null cell. Rows of classes without any null row (named events in `classes`) are ignored.
#' @return list(null_cells, previous (the set the last iteration started from), log (per iteration), calls (per
#'   candidate cell: n_calls (NA: a row without a threshold), win_guard, null), tpar, rho, thresholds)
#' @export
select_null_cells = function(feat_long, states = caller_states("normal", params), params = caller_defaults(), n_iter = 2,
                             max_calls = 0, exclude = NULL, classes = c("chrom", "arm"), depth_model = "t",
                             threshold = c("parametric", "empirical"), q = 0.9999, n_sim = NULL, chroms = paste0("chr", 1:22)) {
  rng = rng_save(); on.exit(rng_restore(rng), add = TRUE)
  params = fill_params(params)                                 # a partial list means the defaults for the rest
  check_params(params, "select_null_cells")
  threshold = match.arg(threshold)
  d = as.data.table(feat_long)[class %in% classes & !cell %in% exclude]
  if (!is.null(chroms)) {
    ch = if ("chrom" %in% names(d)) d$chrom else region_chrom(d$region, d$class)
    d = d[ch %in% chroms]
  }
  if (nrow(d) == 0) stop("select_null_cells: no rows of classes ", paste(classes, collapse = ", "), if (!is.null(chroms)) " on the given chromosomes")
  given = unique(d$cell)
  d = sort_long(d)                                             # the seeded steps draw by position
  if (!"null_region" %in% names(d)) d[, null_region := TRUE]
  if (!"eligible" %in% names(d)) d[, eligible := TRUE]
  if (!"fold" %in% names(d) || anyNA(d$fold)) d[, fold := assign_folds(cell, params$n_folds, params$seed, if ("origin" %in% names(d)) origin else NULL)]
  cand = unique(d$cell)
  ok_row = !is.na(d$null_region) & d$null_region & !is.na(d$eligible) & d$eligible
  # guard that does not depend on the iteration (windowed allele term, window_allelic_features()): a row whose largest
  # windowed LLR over the fraction grid exceeds log(1 / (1 - q)) + log(#fractions), the exp(-t) bound of the null model
  # with a Bonferroni factor over the fractions
  guard_win = character()
  if (isTRUE(params$null_win_guard %||% TRUE)) {
    gs = win_guard_stat(d, params)
    if (!is.null(gs)) {
      t_w = log(1 / (1 - q)) + log(gs$n_f)
      guard_win = unique(d$cell[gs$stat > t_w & d$eligible %in% TRUE])
    } else if (any(grepl("^wal_f[0-9]+$", names(d))))
      warning("select_null_cells: the window columns (", paste(grep("^wal_f[0-9]+$", names(d), value = TRUE), collapse = ", "),
              ") match no fraction of win_f_grid() (", paste(win_f_grid(params), collapse = ", "), "): no windowed null-cell guard",
              call. = FALSE)
  }
  cur = setdiff(cand, guard_win)                       # guarded cells are out from the first fit on (also with n_iter = 1)
  log = list(); nc = NULL; tpar = NULL; rho = NA_real_; thr = NULL; prev = cur
  for (it in seq_len(n_iter)) {
    if (!length(cur)) break   # no cell left (every candidate guarded, or called in the last iteration): nothing to fit on
    isn = ok_row & d$cell %in% cur
    tpar = if (depth_model == "t") complete_tpar(d, fit_depth_null(d[isn])) else NULL
    arm = isn & d$class == "arm"
    if (!any(arm & d$n_hap > 0, na.rm = TRUE)) arm = isn
    rho = if (threshold == "parametric") robust_rho(d$nA[arm], d$n_hap[arm], seed = params$seed) else fit_allelic_null(d$nA[arm], d$n_hap[arm])
    sc = score_cells(d, states, tpar, rho, depth_model = depth_model, params = params)
    thr = if (threshold == "parametric") {
      param_thresholds(d[isn], states, tpar, rho, q, params, depth_model, n_sim, seed = params$seed + it,
                       groups = unique(d[, .(class, stratum)]))
    } else budget_thresholds(sc, "s_comb", q = q, cv = TRUE, min_null = params$min_null_rows, params = params, null = isn)
    sc = apply_thresholds(sc, thr, "s_comb")
    # a cell with an eligible row of a class that has null rows in the current set but no threshold for that row is
    # not assessed: n_calls NA, never a null cell (its untested rows must not count as clean). Rows of classes without
    # any null row (named events: null_region FALSE) can never be thresholded here and are ignored, as they always were
    ncls = unique(d$class[isn])
    nc = sc[, .(n_calls = sum(call_s_comb & eligible, na.rm = TRUE),
                nothr_ = any(eligible %in% TRUE & is.na(thr_s_comb) & class %in% ncls)), by = cell]
    nc[nothr_ == TRUE, n_calls := NA_integer_]
    nc[, nothr_ := NULL]
    new = nc[!is.na(n_calls) & n_calls <= max_calls & !cell %in% guard_win, cell]
    fr = 1000 * mean(sc$call_s_comb[isn], na.rm = TRUE)
    log[[it]] = data.table(iter = it, n_in = length(cur), n_out = length(new), n_dropped = length(setdiff(cur, new)),
                           n_added = length(setdiff(new, cur)), rho = rho, call_rate_per_1000 = fr,
                           n_win_guard = length(guard_win))
    prev = cur
    cur = new
  }
  if (is.null(nc)) nc = data.table(cell = cand, n_calls = NA_integer_)   # no iteration ran: every candidate guarded
  nc[, win_guard := cell %in% guard_win]
  nc[, null := cell %in% cur]
  order_selection(list(null_cells = cur, previous = prev, log = rbindlist(log), calls = nc[], tpar = tpar, rho = rho, thresholds = thr),
                  given)
}

# ---- calling policy, calls, events -------------------------------------------------------------------

#' Calling policy: which class x state is called at which level
#'
#' Normal tissue (the score rule, `gain_rule = "score"`): per cell, chromosomes in every state and
#' arm / 50 Mb losses and CN-LOH are reportable; 20 Mb losses / CN-LOH and
#' sub-chromosome gains are computed per cell but not reportable
#' (`reportable = FALSE`, recall 0.24-0.74 per cell); 5 / 10 Mb tiles and
#' sub-chromosome gains are pooled (`level = "pool"`, every class x state
#' reportable). Named `event` regions are reportable per cell. Tumour:
#' per-cell rows (detection / clone assignment) are not reportable; the state
#' is reported at clone level. A called per-cell loss / CN-LOH row that
#' `caller_normal(loh_label = "z")` (the default) relabels (e.g. to an allele-specific gain, [resolve_loh_label()])
#' keeps its reportable flag.
#'
#' Column `chrx` says whether rows on chrX are reportable at that level. In
#' normal tissue of a female (or unknown sex) chrX pools are not reportable:
#' X-inactivation makes neighbouring cells share the active X, so allelic
#' imbalance of chrX at neighbourhood (pool) scale is expected biology, not a
#' copy-number event; per-cell chrX calls stay reportable. Male chrX is
#' depth-only and its pools are reportable. Pass a policy with `chrx = TRUE`
#' to override.
#'
#' Per-cell gains under the window rule (`gain_rule = "window"`: the rule [caller_normal()] applies by default,
#' `gain_rule = "auto"`, when the features carry the gain window columns of chromosome-scale phasing;
#' [resolve_window_gain()]): the policy gets a column `rule`, `"window"` on the cell-level gain rows of chromosomes,
#' arms, 50 Mb and 20 Mb tiles (`"score"` elsewhere). On the rows that rule covers (autosomal, allele channel, with
#' gain window columns) a gain is reportable exactly when it passes the rule, whatever `reportable` says, so with the
#' window rule sub-chromosome gains (arms, 50 Mb and 20 Mb tiles) are reportable per cell through the rule;
#' `reportable` keeps the score rule's value for the rows outside its scope (chrX, depth-only rows). Under the score
#' rule (`"score"`, this function's default: the rule a run without gain window columns falls back to) the policy has
#' no `rule` column. The policy takes the rule a run resolved to, never `"auto"`.
#' @param mode "normal" or "tumour"
#' @param sex "female", "male" or NULL (unknown, treated as female)
#' @param gain_rule normal mode: `"score"` (default) or `"window"` (adds the `rule` column, see Details): the rule as
#'   applied ([caller_normal()] records it in `null_fit$gain_rule`)
#' @return data.table class, state, level (cell | pool | clone), reportable, chrx (+ rule with `gain_rule = "window"`)
#' @export
call_policy = function(mode = c("normal", "tumour"), sex = NULL, gain_rule = "score") {
  mode = match.arg(mode)
  if (!identical(length(gain_rule), 1L) || !gain_rule %in% c("score", "window"))
    stop("call_policy: gain_rule must be 'score' or 'window' (the rule as applied; 'auto' is resolved by caller_normal()), not '",
         paste(gain_rule, collapse = ", "), "'", call. = FALSE)
  if (mode == "normal") {
    st = c("loss", "gain", "cnloh")
    cellp = rbind(
      CJ(class = "chrom", state = st, reportable = TRUE),
      CJ(class = c("arm", "50Mb"), state = c("loss", "cnloh"), reportable = TRUE),
      CJ(class = c("arm", "50Mb"), state = "gain", reportable = FALSE),
      CJ(class = "20Mb", state = st, reportable = FALSE),
      CJ(class = "event", state = st, reportable = TRUE))
    cellp[, level := "cell"]
    poolp = CJ(class = c("chrom", "arm", "50Mb", "20Mb", "10Mb", "5Mb", "event"), state = st, reportable = TRUE)
    poolp[, level := "pool"]
    out = rbind(cellp, poolp)
    out[, chrx := level == "cell" | identical(sex, "male")]
  } else {
    st = c("loss", "cnloh", "gain", "gain_as", "amp")
    cl = c("chrom", "arm", "50Mb", "20Mb", "10Mb", "5Mb", "event", "segment")
    out = rbind(CJ(class = cl, state = st, reportable = FALSE)[, level := "cell"],
                CJ(class = cl, state = st, reportable = TRUE)[, level := "clone"])
    out[, chrx := TRUE]
  }
  setcolorder(out, c("class", "state", "level", "reportable", "chrx"))
  if (mode == "normal" && gain_rule == "window")
    out[, rule := fifelse(level == "cell" & state == "gain" & class %in% WINDOW_GAIN_CLASSES, "window", "score")]
  out[]
}
utils::globalVariables("rule")

# region classes of the per-cell window gain rule (resolve_window_gain())
WINDOW_GAIN_CLASSES = c("chrom", "arm", "50Mb", "20Mb")

# reportable flag of call rows under a policy: the class x state entry, and FALSE on chrX when the policy's `chrx`
# column (if any) says chrX is not reportable at that level
policy_reportable = function(x, pol) {
  k = match(paste(x$class, x$state), paste(pol$class, pol$state))
  r = pol$reportable[k]
  if ("chrx" %in% names(pol)) r = r & (pol$chrx[k] %in% TRUE | is.na(x$chrom) | x$chrom != "chrX")
  r
}

# chromosome of a region name (tiles "5Mb|chr1:0", arms "chr1p", chromosomes "chr1"); NA otherwise
region_chrom = function(region, class) {
  ch = fifelse(grepl("\\|", region), sub(":.*$", "", sub("^[^|]*\\|", "", region)), NA_character_)
  ch = fifelse(class == "arm", sub("[pq]$", "", region), ch)
  fifelse(class == "chrom", region, ch)
}

#' Minimal regions table from a features table
#'
#' For callers given only features: `region`, `class`, `sd_class`, `chrom`
#' and tile coordinates parsed from tile names (`5Mb|chr1:0` -> 0, 5e6);
#' arms / chromosomes / events get NA coordinates.
#' @param feat features long table
#' @param params [caller_defaults()] (tile sizes)
#' @return regions table (check_regions schema)
#' @export
regions_from_features = function(feat, params = caller_defaults()) {
  f = as.data.table(feat)
  if (!"sd_class" %in% names(f)) f = copy(f)[, sd_class := class]
  if (!"chrom" %in% names(f)) f = copy(f)[, chrom := region_chrom(region, class)]
  el = if ("eligible" %in% names(f)) f$eligible else rep(TRUE, nrow(f))
  nr = if ("null_region" %in% names(f)) f$null_region else rep(TRUE, nrow(f))
  r = data.table(region = f$region, class = f$class, sd_class = f$sd_class, chrom = f$chrom, el = el, nr = nr)[
    , .(class = class[1], sd_class = sd_class[1], chrom = chrom[1], eligible = any(el, na.rm = TRUE),
        null_region = all(nr, na.rm = TRUE)), by = region]
  tile = grepl("\\|", r$region) & r$class %in% names(params$tile_sizes)
  r[, start := fifelse(tile, suppressWarnings(as.numeric(sub("^.*:", "", region))), NA_real_)]
  r[, end := fifelse(tile, start + unname(params$tile_sizes[class]), NA_real_)]
  r[, `:=`(n_bins = NA_integer_, n_use = NA_integer_, allelic_ok = TRUE)]
  setcolorder(r, c("region", "class", "sd_class", "chrom", "start", "end", "n_bins", "n_use", "eligible", "null_region", "allelic_ok"))
  r[]
}

add_coords = function(x, regions) {
  if (is.null(regions)) {
    if (!"chrom" %in% names(x)) x[, chrom := region_chrom(region, class)]
    if (!"start" %in% names(x)) x[, start := NA_real_]
    if (!"end" %in% names(x)) x[, end := NA_real_]
    return(x)
  }
  rg = as.data.table(regions)
  k = match(x$region, rg$region)
  x[, `:=`(chrom = fifelse(is.na(k), if ("chrom" %in% names(x)) chrom else NA_character_, rg$chrom[k]),
           start = as.numeric(rg$start[k]), end = as.numeric(rg$end[k]))]
  x
}

#' Per-cell calls table
#'
#' One row per scored cell x region whose class and best state (`state_comb`)
#' the policy lists at `level`; `called = score > max(thr, 0)` (the threshold, and a positive log-likelihood
#' ratio: a negative null threshold never lets a row be called while neutral is at least as likely). Rows with
#' `eligible = FALSE` (regions that are not scored) are left out.
#' @param d_scored scored rows ([score_cells()]); with `thr_<score>` columns
#'   when `thr_applied` is NULL
#' @param thr_applied a thresholds table to apply ([budget_thresholds()]), or
#'   NULL when `d_scored` already went through [apply_thresholds()]
#' @param regions regions table (coordinates); NULL leaves them NA
#' @param policy [call_policy()]
#' @param score score column
#' @param level policy level
#' @param keep_cols further columns of `d_scored` copied to the calls when present
#' @return calls table (check_calls schema) plus `stratum`, `fold` and `keep_cols` when present
#' @export
call_table = function(d_scored, thr_applied = NULL, regions = NULL, policy = call_policy("normal"), score = "s_comb", level = "cell",
                      keep_cols = c("z", "f", "n_hap")) {
  d = as.data.table(d_scored)
  if (!is.null(thr_applied)) d = apply_thresholds(d, thr_applied, score)
  tc = paste0("thr_", score); sc = sub("^s_", "state_", score)
  if (!tc %in% names(d)) stop("call_table: no ", tc, " column; pass a thresholds table")
  lv = level
  pol = as.data.table(policy)
  pol = pol[pol$level == lv]
  keep = paste(d$class, d[[sc]]) %in% paste(pol$class, pol$state)
  if ("eligible" %in% names(d)) keep = keep & d$eligible %in% TRUE
  extra = intersect(c("chrom", "stratum", "fold", keep_cols), names(d))
  x = data.table(cell = as.character(d$cell[keep]), region = d$region[keep], class = d$class[keep],
                 state = d[[sc]][keep], score = d[[score]][keep], thr = d[[tc]][keep])
  for (e in extra) set(x, j = e, value = d[[e]][keep])
  x = add_coords(x, regions)
  x[, called := !is.na(score) & !is.na(thr) & above_thr(score, thr)]
  x[, `:=`(level = level, source = "cell")]
  x[, reportable := policy_reportable(x, pol)]
  setcolorder(x, c("cell", "region", "class", "chrom", "start", "end", "state", "score", "thr", "called", "level", "source", "reportable"))
  check_calls(x)
  x[]
}

#' Consolidate nested (and overlapping) calls into events
#'
#' Per cell (or pool / clone) x chromosome x state, the called regions are taken from the largest down (ties to the
#' higher score). A region that lies within a region already kept (nested), or, with `min_overlap` below 1, overlaps
#' one by at least `min_overlap` of its own length, is merged into the first such kept region (the largest, ties to
#' the higher score); otherwise it is kept as an event of its own. An event keeps the coordinates, class, score and
#' configuration of its kept region (the top region), never the union of the merged regions, so a tile that reaches
#' past an arm boundary does not extend the arm's event. A region merged into an event does not extend it either, so
#' chains do not join: when B overlaps A and C but A and C do not overlap each other, B joins the first of A and C
#' that was kept and the other stays an event of its own. Same-class tiles do not overlap (the tiles of one size
#' tile the chromosome) and regions that only touch (one ends where the other starts) do not overlap.
#'
#' `min_overlap = 1` (the default here, and tumour mode) merges nested regions only. Normal mode ([caller_normal()])
#' passes `params$event_min_overlap` ([caller_defaults()], 0.5): a 50 Mb tile across a centromere that lies mostly in
#' an arm called with the same state joins the arm's event, while a tile that lies mostly outside the arm (its
#' signal can be elsewhere) stays an event of its own; a 20 Mb tile across a 50 Mb tile boundary overlaps each of the
#' two 50 Mb tiles by exactly half and joins a called one. Calls without coordinates nest by name only (a call
#' nests in its chromosome's call) and overlap nothing.
#' @param calls calls table ([call_table()], [call_pools()])
#' @param regions optional regions table to fill missing coordinates
#' @param reportable_only only reportable calls
#' @param min_overlap a region joins a larger kept region of the same cell, chromosome and state that it overlaps by
#'   at least this fraction of its own length (one number in 0 to 1; 0 = any overlap); 1 (default) = nested only, the
#'   rule of earlier versions
#' @return data.table cell, chrom, start, end, state, top_region, score, level, top_class, n_regions (the called
#'   regions in the event); plus `config` (that of the top region) when the calls have a `config` column
#'   ([caller_normal()] with `loh_label = "z"` or `gain_rule = "window"`)
#' @export
consolidate_calls = function(calls, regions = NULL, reportable_only = TRUE, min_overlap = 1) {
  if (!is.numeric(min_overlap) || length(min_overlap) != 1 || is.na(min_overlap) || min_overlap < 0 || min_overlap > 1)
    stop("consolidate_calls: min_overlap must be one number in [0, 1] (1 = nested only)", call. = FALSE)
  x = as.data.table(calls)[called == TRUE]
  if (reportable_only) x = x[reportable == TRUE]
  empty = data.table(cell = character(), chrom = character(), start = numeric(), end = numeric(), state = character(),
                     top_region = character(), score = numeric(), level = character(), top_class = character(), n_regions = integer())
  has_cf = "config" %in% names(x)
  if (has_cf) empty[, config := character()]
  if (nrow(x) == 0) return(empty)
  if (!is.null(regions)) {
    rg = as.data.table(regions); k = match(x$region, rg$region)
    fs = which(is.na(x$start) & !is.na(k)); fe = which(is.na(x$end) & !is.na(k))
    set(x, i = fs, j = "start", value = as.numeric(rg$start[k[fs]]))
    set(x, i = fe, j = "end", value = as.numeric(rg$end[k[fe]]))
  }
  # regions without coordinates (arms / chromosomes / events of a features-only run) nest by name: a call nests in a
  # chromosome call of the same chromosome; a call without coordinates nests in no other call, and no call nests in an
  # arm or event without coordinates (the other arm, or a tile that may lie elsewhere on the chromosome). Calls with
  # coordinates on both sides nest by containment. The sort (largest first) puts such regions after the chromosome.
  # With min_overlap < 1 a call with coordinates also joins a kept call with coordinates that it overlaps by at least
  # min_overlap of its own length (merges_in()); it is compared with the kept calls only, so chains do not join
  x[, `:=`(start_ = fifelse(is.na(start), 0, start), end_ = fifelse(is.na(end), fifelse(class == "chrom", Inf, 1e12), end))]
  x[, `:=`(size_ = end_ - start_, open_ = is.na(start) | is.na(end), chr_ = class == "chrom")]
  setorder(x, level, cell, chrom, state, -size_, -score)
  nest = function(s, e, open, chr) {
    id = integer(length(s)); es = numeric(); ee = numeric(); eo = logical(); ec = logical()
    for (i in seq_along(s)) {
      h = which(merges_in(s[i], e[i], open[i], es, ee, eo, ec, min_overlap))
      if (length(h)) id[i] = h[1] else {
        es = c(es, s[i]); ee = c(ee, e[i]); eo = c(eo, open[i]); ec = c(ec, chr[i]); id[i] = length(es)
      }
    }
    id
  }
  x[, ev := nest(start_, end_, open_, chr_), by = .(level, cell, chrom, state)]
  out = x[, .(start = start[1], end = end[1], top_region = region[1], score = score[1], top_class = class[1], n_regions = .N),
          by = .(level, cell, chrom, state, ev)]
  if (has_cf) out[, config := x[, config[1], by = .(level, cell, chrom, state, ev)]$V1]   # of the top region
  out[, ev := NULL]
  setcolorder(out, c("cell", "chrom", "start", "end", "state", "top_region", "score", "level", "top_class", "n_regions"))
  out[]
}
utils::globalVariables(c("size_", "open_", "chr_"))

# The nesting rule of consolidate_calls() (rows of one cell x chromosome): a row (start s, end e, `open` = without
# coordinates) nests in a larger row (ps, pe, popen, pchr = it is a chromosome row) when both have coordinates and the
# row's lie within the larger one's; when either has none, only when the larger row is the chromosome. Coordinates of
# open rows as consolidate_calls() sets them (start 0, end Inf for a chromosome, 1e12 otherwise)
nests_in = function(s, e, open, ps, pe, popen, pchr) fifelse(popen | open, pchr, s >= ps & e <= pe)
# The merge rule of consolidate_calls(): nested (nests_in()), or, with min_overlap < 1 and coordinates on both sides,
# an overlap (> 0 bp) of at least min_overlap of the row's own length e - s. min_overlap = 1 is nests_in()
merges_in = function(s, e, open, ps, pe, popen, pchr, min_overlap = 1) {
  m = nests_in(s, e, open, ps, pe, popen, pchr)
  if (min_overlap < 1 && length(ps)) {
    ov = pmin(e, pe) - pmax(s, ps)
    m = m | (!open & !popen & ov > 0 & ov >= min_overlap * (e - s))
  }
  m
}
nest_coords = function(start, end, class) {
  open = is.na(start) | is.na(end)
  s = fifelse(is.na(start), 0, as.numeric(start))
  e = fifelse(is.na(end), fifelse(class == "chrom", Inf, 1e12), as.numeric(end))
  list(s = s, e = e, open = open, chr = class == "chrom", size = e - s)
}

#' Resolve chromosome-level gains against depth and nested calls
#'
#' A diluted sub-chromosomal imbalance (a 1p loss, a distal CN-LOH) makes the
#' whole chromosome look like a 2:1 gain: at chromosome scale the allelic term
#' of the nested event dominates while its depth contrast is diluted, and the
#' gain state (f 2/3) fits a diluted haplotype fraction better than 1:0 / 2:0.
#' Per cell, a reportable `gain` call of a `classes` region therefore needs
#'   1. depth support, so that the allelic term alone cannot carry a gain label:
#'      * `gate = "dl"` (default): the gain depth LLR of the row itself is
#'        positive (`dl_gain > min_dl_gain`; for the Student-t null, z above
#'        the midpoint between neutral and the gain shift, `t_m + mu / 2` with
#'        `mu = shifts["gain"] / pmax(sd_null, sd_floor)`). For a noisy cell
#'        (large `sd_null`) `mu` is small and the gate is weak;
#'      * `gate = "z"` (opt-in): the row's z exceeds
#'        `max(t_m + mu / 2, t_m + t_s * qt(gate_q, t_df))` with the Student-t
#'        null of the row's class x stratum (`tpar`, [match_depth_null()]; with
#'        `tpar = NULL` the Gaussian null, `max(mu / 2, qnorm(gate_q))`): the
#'        midpoint stays as a floor and the null quantile is added on top.
#'        Over all null-depth rows the gate passes about `1 - gate_q` of them
#'        whatever their `sd_null`; this level is unconditional. Among rows
#'        already called as gains (weak allelic support), and on female chrX
#'        (no null rows of its own), the pass rate of null-depth rows is
#'        higher: up to about two to three times `1 - gate_q` in simulation.
#'        The gate is opt-in and has not been benchmarked on real data as a
#'        default. A row with NA z has no depth support.
#'        `min_dl_gain` is not used. The gate is on z, not on `dl_gain`: the
#'        Student-t LLR falls back towards 0 for very large z
#'        ([ll_depth_shift()]), so a quantile on `dl_gain` would reject the
#'        strongest gains; and
#'   2. (class `chrom`) no nested explanation: no called loss / CN-LOH row of
#'      the same cell and chromosome in `nested` classes (arm, 50 Mb, 20 Mb)
#'      with a higher score.
#' A gain failing either rule stays in the table with `called = TRUE` but
#' `reportable = FALSE` and `resolved` naming the reason (`no_depth`,
#' `nested <region> <state>`). With `promote`, the best (highest-score) nested
#' loss / CN-LOH call that explains a dropped chromosome gain is made
#' reportable (`resolved = "replaces <region> gain"`; arm and 50 Mb losses are
#' reportable anyway, a 20 Mb one is promoted). Losses are not gated: the
#' loss vs CN-LOH label is decided by the scores ([score_cells()]).
#' @param calls cell-level calls table ([call_table()])
#' @param scores scored rows (`cell`, `region`, `dl_gain`; with `gate = "z"` also `z`, `sd_null` and, with
#'   `tpar`, `class`, `stratum`); NULL when `calls` has these columns
#' @param min_dl_gain minimal gain depth LLR of a reportable gain (`gate = "dl"`)
#' @param classes classes whose reportable gains need depth support
#' @param nested classes of the nested calls that can explain a chromosome gain
#' @param promote make the explaining nested call reportable
#' @param gate depth gate of a gain: `"dl"` (gain depth LLR above `min_dl_gain`) or `"z"` (z above the
#'   midpoint and above the `gate_q` quantile of the row's depth null)
#' @param gate_q null quantile of the `"z"` gate (0.95: about 5 % of all null-depth rows pass; more among rows
#'   already called as gains and on female chrX, see Details)
#' @param tpar `"z"` gate: the Student-t fits per class x stratum ([fit_depth_null()], completed as in
#'   [caller_normal()]); NULL = the Gaussian depth null N(0, 1). A gated row whose class x stratum has no fit (a named
#'   `event`: no null rows) takes the fit of its `sd_class` (a `scores` column) in that stratum; without one it is an
#'   error ([match_depth_null()]); a row with NA class or stratum has no depth support
#' @param params [caller_defaults()] (`shifts`, `sd_floor`; the `"z"` gate)
#' @return `calls` with column `resolved` (NA = unchanged) and updated `reportable`; with `gate = "z"` also
#'   `gate_z` (the z the gate used) and `gate_thr` (its z threshold), set on the gated gain rows and NA elsewhere
#' @export
resolve_nested = function(calls, scores = NULL, min_dl_gain = 0, classes = c("chrom", "event"), nested = c("arm", "50Mb", "20Mb"),
                          promote = TRUE, gate = c("dl", "z"), gate_q = 0.95, tpar = NULL, params = caller_defaults()) {
  gate = match.arg(gate)
  if (gate == "z" && (!is.numeric(gate_q) || length(gate_q) != 1 || is.na(gate_q) || gate_q <= 0 || gate_q >= 1))
    stop("resolve_nested: gate_q must be one number in (0, 1)")
  x = copy(as.data.table(calls))
  if (!"resolved" %in% names(x)) x[, resolved := NA_character_]
  if (gate == "z") x[, `:=`(gate_z = NA_real_, gate_thr = NA_real_)]
  lv = if ("level" %in% names(x)) x$level else rep("cell", nrow(x))
  g = which(lv == "cell" & x$class %in% classes & x$state == "gain" & x$called %in% TRUE & x$reportable %in% TRUE)
  if (!length(g)) return(x[])
  key2 = function(a, b) paste(a, b, sep = "|")
  if (gate == "dl") {
    dl = if (!is.null(scores)) {
      sc = as.data.table(scores)
      if (!"dl_gain" %in% names(sc)) stop("resolve_nested: `scores` has no dl_gain column (score_cells)")
      sc$dl_gain[match(key2(x$cell[g], x$region[g]), key2(sc$cell, sc$region))]
    } else if ("dl_gain" %in% names(x)) x$dl_gain[g] else stop("resolve_nested: need `scores` or a dl_gain column")
    no_depth = !is.na(dl) & dl <= min_dl_gain
  } else {
    zg = gain_gate_z(x[g], scores, gate_q, tpar, params)
    no_depth = !(zg$z > zg$thr) %in% TRUE                       # NA z (or no null fit): no depth support
    set(x, i = g, j = "gate_z", value = zg$z)
    set(x, i = g, j = "gate_thr", value = zg$thr)
  }
  # best nested loss / CN-LOH call of the same cell x chromosome
  ni = which(lv == "cell" & x$class %in% nested & x$state %in% c("loss", "cnloh") & x$called %in% TRUE)
  nst = x[ni, .(cell, chrom, region, state, score)][, row_ := ni]
  setorder(nst, cell, chrom, -score)
  best = nst[!duplicated(nst[, .(cell, chrom)])]
  kb = match(key2(x$cell[g], x$chrom[g]), key2(best$cell, best$chrom))
  is_chr = x$class[g] == "chrom"
  nested_win = is_chr & !is.na(kb) & best$score[kb] > x$score[g]
  nested_win[is.na(nested_win)] = FALSE
  drop = no_depth | nested_win
  why = ifelse(nested_win, paste("nested", best$region[kb], best$state[kb]), "no_depth")
  why = ifelse(no_depth & nested_win, paste("no_depth;", why), why)
  if (any(drop)) {
    set(x, i = g[drop], j = "reportable", value = FALSE)
    set(x, i = g[drop], j = "resolved", value = why[drop])
    pr = which(drop & is_chr & !is.na(kb))
    if (promote && length(pr)) {
      rows = best$row_[kb[pr]]
      set(x, i = rows, j = "resolved", value = paste("replaces", x$region[g[pr]], "gain"))
      set(x, i = rows, j = "reportable", value = TRUE)
    }
  }
  x[]
}
utils::globalVariables(c("resolved", "row_", "gate_z", "gate_thr"))

# the "z" gain gate of resolve_nested(): per gain row its z and the z threshold `up` of depth_null_bounds()
gain_gate_z = function(rows, scores, gate_q, tpar, params) {
  b = depth_null_bounds(rows, scores, gate_q, tpar, params)
  list(z = b$z, thr = b$up)
}

# Per row (cell x region, looked up in `scores`, else the rows' own columns) its depth z and two z bounds at the null
# quantile q: up = max(t_m + mu_g / 2, t_m + t_s * qt(q, t_df)) and dn = min(t_m + mu_l / 2, t_m - t_s * qt(q, t_df)),
# mu_<s> = shifts[s] / pmax(sd_null, sd_floor) (sd_null NA -> 1, as in score_cells; mu_l is negative), with the Student-t
# null of the row's class x stratum (or N(0, 1) without tpar). `up` is the "z" gain gate of resolve_nested(); `up` and
# `dn` together the depth rule of resolve_loh_label(). NA z, or NA class / stratum with tpar, gives NA. A class x
# stratum that tpar has no fit for (a named event: no null rows) takes the fit of the row's sd_class in that stratum,
# as complete_tpar() does for score_cells; without one it stops (match_depth_null). One-copy rows of the one-copy model
# (`ploidy` 1 with params$haploid_model) are on the scale score_cells() scores them on: z / z_scale and the per-row
# one-copy shifts of params$haploid_shifts (one_copy_shift()) over pmax(sd_null, sd_floor) x z_scale.
# `centre` (balanced_centre(); the LOH label steps only): on the rows of its cells the bounds are those of the depth
# relative to the cell's balanced arms, (log2ratio - offset) / pmax(sd, sd_floor) with the offset and the spread `sd`
# of the row's sd_class in `centre`, written back on the scale of the row's own z, so that z > up / z < dn is the
# re-centred test. One-copy rows are never re-centred
depth_null_bounds = function(rows, scores, gate_q, tpar, params, what = "resolve_nested: gate 'z'", centre = NULL) {
  rows = as.data.table(rows)
  need = c("z", "sd_null", if (!is.null(tpar)) c("class", "stratum"))
  src = if (!is.null(scores)) {
    sc = as.data.table(scores)
    miss = setdiff(need, names(sc))
    if (length(miss)) stop(what, " needs `scores` column(s) ", paste(miss, collapse = ", "))
    k = match(paste(rows$cell, rows$region, sep = "|"), paste(sc$cell, sc$region, sep = "|"))
    sc[k, intersect(c(need, "sd_class", "ploidy", "e", "z_scale"), names(sc)), with = FALSE]
  } else {
    miss = setdiff(need, names(rows))
    if (length(miss)) stop(what, " needs `scores` or calls column(s) ", paste(miss, collapse = ", "))
    rows[, intersect(c(need, "sd_class", "ploidy", "e", "z_scale"), names(rows)), with = FALSE]
  }
  z = as.numeric(src$z)
  sdp = pmax(fifelse(is.na(src$sd_null), 1, as.numeric(src$sd_null)), params$sd_floor)
  sd0 = sdp; off = rep(0, length(z)); rc = integer()
  if (NROW(centre)) {
    cl = as.character(src[["sd_class"]] %||% src[["class"]] %||% rows$class)
    kc = match(paste(rows$cell, cl, sep = "\r"), paste(centre$cell, centre$sd_class, sep = "\r"))
    rc = setdiff(which(!is.na(kc)), one_copy_rows(src, params))
    sdp[rc] = pmax(centre$sd[kc[rc]], params$sd_floor)
    off[rc] = centre$offset[kc[rc]]
  }
  mu = params$shifts[["gain"]] / sdp
  mu_l = params$shifts[["loss"]] / sdp
  # one-copy rows of the one-copy model (`ploidy` 1 with params$haploid_model): their gain / loss are the one-copy
  # states, scored by score_cells() on z / z_scale with the per-row one-copy shifts, so the bounds use the same scale
  h1 = one_copy_rows(src, params)
  if (length(h1)) {
    hs = params$haploid_shifts %||% caller_defaults()$haploid_shifts
    ee = if ("e" %in% names(src)) as.numeric(src$e[h1]) else rep(NA_real_, length(h1))
    zk = if ("z_scale" %in% names(src)) as.numeric(src$z_scale[h1]) else rep(1, length(h1))
    zk[!is.finite(zk) | zk <= 0] = 1
    z[h1] = z[h1] / zk
    mu[h1] = one_copy_shift(hs[["gain"]], ee) / (sdp[h1] * zk)
    mu_l[h1] = one_copy_shift(hs[["loss"]], ee) / (sdp[h1] * zk)
  }
  m = rep(0, nrow(rows)); s = rep(1, nrow(rows)); q = rep(stats::qnorm(gate_q), nrow(rows))
  if (!is.null(tpar)) {
    m[] = NA_real_; s[] = NA_real_; q[] = NA_real_
    ok = which(!is.na(src$class) & !is.na(src$stratum))
    if (length(ok)) {
      key = src[ok, .(class = as.character(class), stratum)]
      if ("sd_class" %in% names(src)) {                          # no fit of the class: the fit of its sd_class
        tk = paste(tpar$class, tpar$stratum, sep = "\r")
        b = !paste(key$class, key$stratum, sep = "\r") %in% tk & !is.na(src$sd_class[ok]) &
          paste(src$sd_class[ok], key$stratum, sep = "\r") %in% tk
        set(key, i = which(b), j = "class", value = as.character(src$sd_class[ok][b]))
        key[, sd_class := as.character(src$sd_class[ok])]      # fits completed per sd_class (complete_tpar())
      }
      tp = match_depth_null(key, tpar)
      m[ok] = tp$t_m; s[ok] = tp$t_s; q[ok] = stats::qt(gate_q, tp$t_df)
    }
  }
  up = pmax(m + mu / 2, m + s * q); dn = pmin(m + mu_l / 2, m - s * q)
  if (length(rc)) {                                              # back to the scale of the row's z
    up[rc] = (up[rc] * sdp[rc] + off[rc]) / sd0[rc]
    dn[rc] = (dn[rc] * sdp[rc] + off[rc]) / sd0[rc]
  }
  list(z = z, up = up, dn = dn)
}

# balanced_centre(): fewest votes of a balanced region, the number of LOH arms a cell must exceed, its fewest balanced
# arms and the largest plausible |offset| (log2)
LABEL_CENTRE_VOTES = 15
LABEL_CENTRE_LOH = 5
LABEL_CENTRE_BALANCED = 10
LABEL_CENTRE_MAX_OFFSET = 1.5

#' The depth of a cell's balanced arms, the centre of the LOH labels (normal mode)
#'
#' The expected depth of a cell is scaled to the cell's own total, so its log2 depth ratios are relative to its mean copy
#' number. In a cell that lost one copy of many chromosomes that mean is near one copy: the losses lie only a little
#' below 0 and [resolve_loh_label()] labels them CN-LOH, while the arms that kept both homologs lie well above 0
#' (`-log2(1 - s / 2)` when a share `s` of the genome lost one copy: 0.1 at 1/8, 0.7 at 3/4).
#' `caller_normal(loh_label_centre = "balanced")` (the default) labels the LOH rows of such a cell relative to its
#' balanced arms instead. This function finds these cells and their centre from the scored rows.
#'
#' Per cell, over its eligible autosomal arms with the allele channel, with W the windowed LOH LLR at `1 - eps`
#' (`wal_f980`, [window_allelic_features()]): an **LOH arm** has W above `win_min` (the bound above which the per-cell
#' scores use the windowed term); a **balanced arm** has W below 0 (the votes favour two homologs) and at least 15
#' votes. The offset is the median log2 depth ratio of the balanced arms. The labels of a cell are re-centred when
#'   * it has more than 5 LOH arms: up to 5 lost arms of about 39 move the centre by only about 0.1;
#'   * it has at least 10 balanced arms (else there is no offset);
#'   * the offset is plausible, at most 1.5 in size: losses of one copy, however many, shift the centre by less than 1
#'     (two copies against one), and 1.5 (halfway to a second doubling) leaves room for noise and for chromosomes without
#'     any copy. A larger one is no copy-number shift of the centre (e.g. "balanced" arms that are nearly without reads);
#'   * the balanced arms agree: their spread (`mad()`) is at most the loss shift (0.98). Otherwise arms with the same
#'     number of copies differ by more than one copy and give no centre.
#' Other cells keep their total as the centre.
#'
#' For the null cells the two centres agree (nearly all their arms are balanced) and `sd_null` is the spread of balanced
#' regions, so the re-centred depth in units of the spread of the cell's balanced regions is on the scale of the depth
#' null (`tpar`), and `depth_null_bounds()` applies unchanged. That spread is the `mad()` over the balanced regions of
#' the row's `sd_class`; for chromosomes (few balanced ones in such a cell) and for classes with fewer than 10 balanced
#' regions it is that of the arms. "Balanced" is an allelic statement: balanced arms are taken to have two copies, so
#' in a genome-doubled nucleus (2:2) the labels are relative to four copies.
#' @param scores scored rows ([score_cells()]): `cell`, `class`, `chrom`, `z`, `sd_null`, `n_hap` and the window column
#'   of `1 - eps`; `sd_class`, `eligible` and `allelic_ok` when present
#' @param params [caller_defaults()] (`eps`, `win_min`, `sd_floor`, `shifts`)
#' @return NULL when the scores have no window column of `1 - eps` (e.g. block-phased input: no re-centring), else a
#'   list: `cells` (one row per cell: `cell`, `n_loh_arms`, `n_balanced_arms`, `offset` (NA with fewer than 10 balanced
#'   arms), `spread`, `status`: `"recentred"`, or why not: `"few LOH arms"`, `"few balanced arms"`, `"offset"`,
#'   `"spread"`) and `centre` (`cell`, `sd_class`, `offset`, `sd` of the re-centred cells)
#' @keywords internal
balanced_centre = function(scores, params = caller_defaults()) {
  sc = as.data.table(scores)
  wl = win_col(1 - params$eps)
  if (!wl %in% names(sc)) return(NULL)
  ok = sc$chrom %in% AUTOSOMES_CALLER & sc$class != "event"
  if ("eligible" %in% names(sc)) ok = ok & sc$eligible %in% TRUE
  if ("allelic_ok" %in% names(sc)) ok = ok & !(sc$allelic_ok %in% FALSE)
  d = data.table(cell = as.character(sc$cell), class = as.character(sc$class),
                 sd_class = as.character(sc[["sd_class"]] %||% sc$class), w = as.numeric(sc[[wl]]), n_hap = sc$n_hap,
                 lr = sc$z * pmax(fifelse(is.na(sc$sd_null), 1, as.numeric(sc$sd_null)), params$sd_floor))[ok]
  d[, bal := (is.finite(lr) & w < 0 & n_hap >= LABEL_CENTRE_VOTES) %in% TRUE]
  wmin = params$win_min %||% caller_defaults()$win_min
  a = d[class == "arm", .(n_loh_arms = sum(w > wmin, na.rm = TRUE), n_balanced_arms = sum(bal), offset = median(lr[bal]),
                          spread = stats::mad(lr[bal])), by = cell]
  cells = a[match(unique(as.character(sc$cell)), cell)]
  cells[, cell := unique(as.character(sc$cell))]
  cells[is.na(n_loh_arms), `:=`(n_loh_arms = 0L, n_balanced_arms = 0L)]
  cells[n_balanced_arms < LABEL_CENTRE_BALANCED, `:=`(offset = NA_real_, spread = NA_real_)]
  cells[, status := fcase(n_loh_arms <= LABEL_CENTRE_LOH, "few LOH arms",
                          n_balanced_arms < LABEL_CENTRE_BALANCED, "few balanced arms",
                          abs(offset) > LABEL_CENTRE_MAX_OFFSET, "offset",
                          spread > abs(params$shifts[["loss"]]), "spread",
                          default = "recentred")]
  u = cells[status == "recentred"]
  centre = CJ(cell = u$cell, sd_class = unique(as.character(sc[["sd_class"]] %||% sc$class)), sorted = FALSE)
  s = d[cell %in% u$cell & bal == TRUE & sd_class != "chrom", .(n = .N, sd = stats::mad(lr)), by = .(cell, sd_class)]
  s = s[n >= LABEL_CENTRE_BALANCED]
  centre[, `:=`(offset = u$offset[match(cell, u$cell)],
                sd = s$sd[match(paste(cell, sd_class, sep = "\r"), paste(s$cell, s$sd_class, sep = "\r"))])]
  centre[is.na(sd), sd := u$spread[match(cell, u$cell)]]
  list(cells = cells[], centre = centre[])
}
utils::globalVariables(c("bal", "lr", "w", "n_loh_arms", "n_balanced_arms", "offset", "spread", "status"))

#' Depth-consistent labels of called LOH rows (normal mode)
#'
#' The normal state set ([caller_states()]) scores loss (1:0) and CN-LOH (2:0) on the same near-complete-LOH
#' allelic row, so the label of an LOH row is decided by the depth term alone (`dl_loss > 0`: loss; else CN-LOH,
#' whose depth term is 0), and the set has no allele-specific gain: a region with complete LOH and clearly raised
#' depth (three or more copies of one haplotype) fits the gain rows (f 2/3, 3/4) badly and is labelled CN-LOH.
#' This step relabels each called per-cell `loss` / `cnloh` row by its depth z against the depth null of its class x
#' stratum (the Student-t of [fit_depth_null()], [match_depth_null()]; `tpar = NULL`: N(0, 1)), with the bounds of
#' the `"z"` gain gate of [resolve_nested()] on both sides:
#'   * `z_up = max(t_m + mu_g / 2, t_m + t_s * qt(q, t_df))`, `mu_g = shifts["gain"] / pmax(sd_null, sd_floor)`;
#'   * `z_dn = min(t_m + mu_l / 2, t_m - t_s * qt(q, t_df))`, `mu_l = shifts["loss"] / pmax(sd_null, sd_floor)`;
#'   * `z > z_up`: `gain` (nominal 3:0, complete LOH with raised depth); `z < z_dn`: `loss`; otherwise `cnloh`.
#'
#' Under the depth null about `1 - q` of true CN-LOH rows pass `z_up` (the null quantile is the floor of the bound,
#' the midpoint to the gain shift can only raise it). On the other side, a true loss whose z is not below `z_dn` is
#' labelled CN-LOH: where the depth cannot tell the two apart (a cell with a large `sd_null`, e.g. a highly aneuploid
#' cell whose null spread is inflated by its own events, or a depth contrast weaker than the loss shift), the label
#' is CN-LOH, not loss. Only the label changes: the row keeps its `score`, `thr`,
#' `called` and `reportable` flag (a relabelled arm / 50 Mb gain stays reportable: it was called and reportable as an
#' LOH event, whereas the calling policy lists sub-chromosome gains as not reportable per cell). The step adds no
#' call and removes none. Rows it does not look at: other levels (pools keep their labels: the step is per cell),
#' uncalled rows, other states, depth-only rows (`allelic_ok` FALSE: male chrX / chrY) and rows without allele votes
#' (`n_hap` 0 or NA: no allelic evidence of LOH). A row with NA z, or NA class / stratum with `tpar`, keeps its label.
#' A class x stratum without a fit takes the fit of its `sd_class` ([resolve_nested()]); without one it stops.
#' [caller_normal()] applies it by default (`loh_label = "z"`, at `loh_label_q = 0.80`); this function's own default
#' `q` stays 0.95.
#'
#' With `centre` the rows of its cells are labelled by their depth relative to the cell's balanced arms
#' ([balanced_centre()]) with the same rule; the bounds are given on the scale of the row's z, so `z > label_z_up` and
#' `z < label_z_dn` hold for these rows too.
#' @param calls cell-level calls table ([call_table()], after [resolve_nested()])
#' @param scores scored rows (`cell`, `region`, `z`, `sd_null`; with `tpar` also `class`, `stratum`; `n_hap` and
#'   `allelic_ok` when present); NULL when `calls` has these columns
#' @param q null quantile of the depth bounds (0.95)
#' @param tpar Student-t fits per class x stratum ([fit_depth_null()], completed as in [caller_normal()]); NULL = N(0, 1)
#' @param params [caller_defaults()] (`shifts`, `sd_floor`)
#' @param centre NULL (depth relative to the cell's total) or the `centre` table of [balanced_centre()]
#' @return `calls` with the new label in `state`, `resolved` (`"label <old> > <new>"` on a changed row, appended with
#'   `"; "` to an existing text; NA = unchanged) and the bounds used, `label_z_dn` and `label_z_up` (NA on rows the
#'   step did not look at)
#' @keywords internal
resolve_loh_label = function(calls, scores = NULL, q = 0.95, tpar = NULL, params = caller_defaults(), centre = NULL) {
  if (!is.numeric(q) || length(q) != 1 || is.na(q) || q <= 0 || q >= 1) stop("resolve_loh_label: q must be one number in (0, 1)")
  x = copy(as.data.table(calls))
  if (!"resolved" %in% names(x)) x[, resolved := NA_character_]
  x[, `:=`(label_z_dn = NA_real_, label_z_up = NA_real_)]
  lv = if ("level" %in% names(x)) x$level else rep("cell", nrow(x))
  i = which(lv == "cell" & x$called %in% TRUE & x$state %in% c("loss", "cnloh"))
  if (!length(i)) return(x[])
  lb = loh_label_rows(x[i], scores, q, tpar, params, centre)
  i = i[lb$use]
  if (!length(i)) return(x[])
  set(x, i = i, j = "label_z_dn", value = lb$dn)
  set(x, i = i, j = "label_z_up", value = lb$up)
  old = x$state[i]
  ch = which(lb$state != old)
  if (length(ch)) {
    r = i[ch]
    lab = paste("label", old[ch], ">", lb$state[ch])
    set(x, i = r, j = "resolved", value = fifelse(is.na(x$resolved[r]), lab, paste(x$resolved[r], lab, sep = "; ")))
    set(x, i = r, j = "state", value = lb$state[ch])
  }
  x[]
}

# The label rule of resolve_loh_label() on rows (cell, region, state loss / cnloh) that are called: `use` = the rows it
# looks at (allele channel: allelic_ok not FALSE and n_hap > 0, from `scores` when given, else the rows' own columns;
# without these columns a row counts as allelic), and for the rows in use the bounds `dn`, `up` (depth_null_bounds())
# and the label `state` (`gain` above up, `loss` below dn, else `cnloh`; NA z or bounds: the row's own state)
loh_label_rows = function(rows, scores, q, tpar, params, centre = NULL) {
  rows = as.data.table(rows)
  src = if (is.null(scores)) rows else {
    sc = as.data.table(scores)
    sc[match(paste(rows$cell, rows$region, sep = "|"), paste(sc$cell, sc$region, sep = "|")),
       intersect(c("allelic_ok", "n_hap"), names(sc)), with = FALSE]
  }
  use = rep(TRUE, nrow(rows))
  if ("allelic_ok" %in% names(src)) use = use & !(src$allelic_ok %in% FALSE)
  if ("n_hap" %in% names(src)) use = use & !is.na(src$n_hap) & src$n_hap > 0
  b = depth_null_bounds(rows[use], scores, q, tpar, params, "resolve_loh_label", centre)
  st = fifelse(b$z > b$up, "gain", fifelse(b$z < b$dn, "loss", "cnloh"))
  old = as.character(rows$state[use])
  list(use = use, dn = b$dn, up = b$up, state = fifelse(is.na(st), old, st))
}

# Nominal copy-number configuration (`config`) of the called cell-level rows after resolve_loh_label(): `1:0` loss,
# `2:0` cnloh, `3:0` a gain relabelled from an LOH row (label_z_up set), and for any other gain the allelic row of the
# gain state with the best fit (`2:1` or `3:1`: the per-row allelic LLRs `ar_<row_id>` of score_cells(keep_rows = TRUE),
# with the windowed term as scored, state_f(); `2:1` without votes or without those columns). NA on uncalled rows,
# other levels (pools) and depth-only rows (allelic_ok FALSE: a haploid chromosome has other nominal states). A
# `config` the calls already carry (the window gains of resolve_window_gain()) is kept
label_config = function(calls, scores, states, window = "none", params = caller_defaults()) {
  x = copy(as.data.table(calls))
  if (!"config" %in% names(x)) x[, config := NA_character_]
  lv = if ("level" %in% names(x)) x$level else rep("cell", nrow(x))
  sc = as.data.table(scores)
  k = match(paste(x$cell, x$region, sep = "|"), paste(sc$cell, sc$region, sep = "|"))
  ao = if ("allelic_ok" %in% names(sc)) !(sc$allelic_ok[k] %in% FALSE) else rep(TRUE, nrow(x))
  i = which(lv == "cell" & x$called %in% TRUE & ao & !is.na(k) & is.na(x$config))
  if (!length(i)) return(x[])
  st = x$state[i]
  lz = if ("label_z_up" %in% names(x)) !is.na(x$label_z_up[i]) else rep(FALSE, length(i))
  cf = fifelse(st == "loss", "1:0", fifelse(st == "cnloh", "2:0", fifelse(st == "gain" & lz, "3:0", NA_character_)))
  g = which(st == "gain" & !lz)
  if (length(g)) {
    ns = as.data.table(states)[state == "gain"]
    cg = rep("2:1", length(g))
    if (nrow(ns) && all(paste0("ar_", ns$row_id) %in% names(sc))) {
      s2 = sc[k[i[g]]]
      s2[, state_comb := "gain"]
      kk = match(state_f(s2, states, window, params), ns$f)
      cg = fifelse(is.na(kk), "2:1", paste0(ns$nA[kk], ":", ns$nB[kk]))
    }
    cf[g] = cg
  }
  set(x, i = i, j = "config", value = cf)
  x[]
}
utils::globalVariables(c("label_z_dn", "label_z_up", "config"))

# labels of the LOH family and their nominal configuration (label_config()): a row is in the family when its state and
# config are one of these pairs
LOH_FAMILY = c(loss = "1:0", cnloh = "2:0", gain = "3:0")
# region classes whose nested per-cell rows inherit labels, largest first; the classes that can keep a decisive label
LABEL_NEST_CLASSES = c("chrom", "arm", "50Mb", "20Mb")
LABEL_DECISIVE_CLASSES = c("arm", "50Mb")
# null quantile of the decisive exception of inherit_loh_label() in caller_normal() (stricter than loh_label_q)
LABEL_DECISIVE_Q = 0.99

#' Nested LOH rows take the label of the larger LOH row they lie in (normal mode, `loh_label = "z"`)
#'
#' [resolve_loh_label()] and the window gain rule ([resolve_window_gain()]) decide each row on its own z, so the nested
#' rows of one cell and chromosome (chromosome, arms, 50 Mb and 20 Mb tiles) can disagree: under a called chromosome-wide
#' CN-LOH some nested tiles are labelled gain or loss, and one event is reported as several. The z of a small region is
#' noisier, and for regions picked for their allelic signal biased upwards (votes and depth correlate within a cell), so
#' the larger region's label is the more reliable one. This step, the last of the per-cell label steps of
#' [caller_normal()] with `loh_label = "z"` (after `label_config()`), makes nested rows of the LOH family take the
#' label of the larger row they lie in.
#'
#' **LOH family**: called cell-level rows of class `chrom`, `arm`, `50Mb` or `20Mb` whose `state` and `config`
#' (`label_config()`) are `loss` 1:0, `cnloh` 2:0 or `gain` 3:0 (complete LOH with raised depth: a loss / CN-LOH row
#' relabelled by [resolve_loh_label()], or a window gain whose LOH window term is above `win_min`). Depth-only rows
#' (no `config`), gains of other configurations (2:1, 3:1, 4:1) and named events are not in it.
#'
#' **Rule**: per cell x chromosome the family rows are taken from the largest down (size, then class: chromosome, arm,
#' 50 Mb, 20 Mb, then region name; independent of the row order). A row nested in a larger family row that is called
#' and reportable (nesting as in [consolidate_calls()] with `min_overlap = 1`: coordinates contained, and a row without
#' coordinates only in the chromosome; the smallest such row is its parent, which has been decided before it; a row
#' that only overlaps a larger row inherits nothing, since part of it lies where the larger row says nothing, even
#' where the events merge overlapping rows of one label) takes the parent's label and
#' its configuration, unless the row is of class `arm` or `50Mb` and its own label is `loss` or `gain` (not the
#' parent's) and its z passes the bound of that label at the null quantile `q` (0.99; `gain`: z above `up`, `loss`: z
#' below `dn` of `depth_null_bounds()`): a decisive sub-event, e.g. an arm loss within a chromosome-wide CN-LOH, keeps
#' its label (and is the parent of the tiles within it). A 20 Mb row always inherits. A parent must be reportable, so a
#' chromosome window gain reported at arm level ([resolve_window_gain()]) does not pass its label on.
#'
#' Only the label changes: `state` and `config`, and `resolved` gets `"label <old> > <new> (nested in <parent>)"`
#' appended with `"; "` to an existing text (a row relabelled by its own z and changed back by inheritance carries both
#' texts, the whole story). `score`, `thr`, `called`, `reportable` and the bounds stay as they are.
#' @param calls cell-level calls table after [resolve_loh_label()] and `label_config()` (with `config`)
#' @param scores scored rows for the depth bounds of the decisive exception (`cell`, `region`, `z`, `sd_null`; with
#'   `tpar` also `class`, `stratum`); NULL when `calls` has these columns
#' @param q null quantile of the decisive exception (0.99)
#' @param tpar Student-t fits per class x stratum ([fit_depth_null()], completed as in [caller_normal()]); NULL = N(0, 1)
#' @param params [caller_defaults()] (`shifts`, `sd_floor`)
#' @param regions optional regions table to fill missing coordinates
#' @param centre the `centre` table given to [resolve_loh_label()] (the decisive exception uses the same depth), or NULL
#' @return `calls` with the inherited labels
#' @keywords internal
inherit_loh_label = function(calls, scores = NULL, q = 0.99, tpar = NULL, params = caller_defaults(), regions = NULL,
                             centre = NULL) {
  inherit_loh_rows(calls, scores, q, tpar, params, regions, centre)$calls
}

# The work of inherit_loh_label(): list(calls, n_kept = the arm / 50 Mb rows that kept a decisive label against their
# parent, for the run note)
inherit_loh_rows = function(calls, scores = NULL, q = 0.99, tpar = NULL, params = caller_defaults(), regions = NULL,
                            centre = NULL) {
  if (!is.numeric(q) || length(q) != 1 || is.na(q) || q <= 0 || q >= 1) stop("inherit_loh_label: q must be one number in (0, 1)")
  x = copy(as.data.table(calls))
  out = function(n_kept = 0L) list(calls = x[], n_kept = as.integer(n_kept))
  if (!"config" %in% names(x) || !nrow(x)) return(out())
  if (!"resolved" %in% names(x)) x[, resolved := NA_character_]
  lv = if ("level" %in% names(x)) x$level else rep("cell", nrow(x))
  fam = which(lv == "cell" & x$called %in% TRUE & x$class %in% LABEL_NEST_CLASSES &
                paste(x$state, x$config) %in% paste(names(LOH_FAMILY), LOH_FAMILY))
  if (length(fam) < 2) return(out())
  fr = data.table(row_ = fam, cell = x$cell[fam], chrom = x$chrom[fam], region = x$region[fam], class = x$class[fam],
                  state = x$state[fam], rep_ = x$reportable[fam] %in% TRUE, start = as.numeric(x$start[fam]),
                  end = as.numeric(x$end[fam]))
  if (!is.null(regions)) {                                       # missing coordinates from the regions table
    rg = as.data.table(regions); kr = match(fr$region, rg$region)
    i1 = which(is.na(fr$start) & !is.na(kr)); i2 = which(is.na(fr$end) & !is.na(kr))
    set(fr, i = i1, j = "start", value = as.numeric(rg$start[kr[i1]]))
    set(fr, i = i2, j = "end", value = as.numeric(rg$end[kr[i2]]))
  }
  nc = nest_coords(fr$start, fr$end, fr$class)
  fr[, `:=`(s_ = nc$s, e_ = nc$e, open_ = nc$open, chr_ = nc$chr, size_ = nc$size, rank_ = match(class, LABEL_NEST_CLASSES))]
  # only groups (cell x chromosome) with a reportable family row and another row can change
  fr[, grp_ := paste(cell, chrom, sep = "\r")]
  gk = fr[, .(ok = .N > 1 & any(rep_)), by = grp_][ok == TRUE, grp_]
  fr = fr[grp_ %in% gk]
  if (!nrow(fr)) return(out())
  setorder(fr, grp_, -size_, rank_, region)
  # the decisive exception: z beyond the bound of the row's own loss / gain label at q
  fr[, dec_ := FALSE]
  dc = which(fr$class %in% LABEL_DECISIVE_CLASSES & fr$state %in% c("loss", "gain"))
  if (length(dc)) {
    rows = x[fr$row_[dc]]
    b = depth_null_bounds(rows, scores, q, tpar, params, "inherit_loh_label", centre)
    set(fr, i = dc, j = "dec_", value = fifelse(fr$state[dc] == "gain", b$z > b$up, b$z < b$dn) %in% TRUE)
  }
  # per group, from the largest row down: the smallest containing reportable row (decided before) is the parent
  # (containment only, not the overlap rule of the events: a label says nothing about the part of a row outside it)
  inherit = function(s, e, open, chr, rp, st, dec, cls) {
    lab = st; par = rep(NA_integer_, length(s)); kept = 0L
    for (i in seq_along(s)[-1]) {
      j = seq_len(i - 1)
      h = j[rp[j] & nests_in(s[i], e[i], open[i], s[j], e[j], open[j], chr[j])]
      if (!length(h)) next
      pa = h[length(h)]
      if (lab[pa] == lab[i]) next
      if (cls[i] %in% LABEL_DECISIVE_CLASSES && dec[i]) { kept = kept + 1L; next }
      lab[i] = lab[pa]; par[i] = pa
    }
    list(lab = lab, par = par, kept = rep(kept, length(s)))
  }
  fr[, c("lab_", "par_", "kept_") := inherit(s_, e_, open_, chr_, rep_, state, dec_, class), by = grp_]
  n_kept = sum(fr[, .(k = kept_[1]), by = grp_]$k)
  ch = which(!is.na(fr$par_))
  if (length(ch)) {
    g0 = fr[, .(f0 = .I[1]), by = grp_]                         # par_ indexes the rows of its group
    pr = fr$region[g0$f0[match(fr$grp_[ch], g0$grp_)] + fr$par_[ch] - 1L]
    r = fr$row_[ch]
    lab = sprintf("label %s > %s (nested in %s)", fr$state[ch], fr$lab_[ch], pr)
    set(x, i = r, j = "resolved", value = fifelse(is.na(x$resolved[r]), lab, paste(x$resolved[r], lab, sep = "; ")))
    set(x, i = r, j = "state", value = fr$lab_[ch])
    set(x, i = r, j = "config", value = unname(LOH_FAMILY[fr$lab_[ch]]))
  }
  out(n_kept)
}
utils::globalVariables(c("s_", "e_", "rank_", "grp_", "dec_", "lab_", "par_", "kept_", "ok", "k"))

# run note of inherit_loh_label() in caller_normal(): the inherited labels by direction and the decisive rows kept
inherit_label_note = function(calls, q, n_kept) {
  r = as.data.table(calls)$resolved
  m = regmatches(r, regexpr("label [a-z]+ > [a-z]+ \\(nested in", r))
  tab = table(sub(" \\(nested in$", "", sub("^label ", "", m)))
  sprintf(paste("nested LOH labels (loh_label \"z\", per cell): %d called rows nested in a larger called LOH row (loss,",
                "CN-LOH, 3:0 gain) of the cell took its label%s; %d arm / 50 Mb rows kept their own loss / gain label",
                "(z beyond the %g null quantile)"),
          length(m), if (length(tab)) paste0(" (", paste(sprintf("%s: %d", names(tab), as.integer(tab)), collapse = ", "), ")") else "",
          as.integer(n_kept), q)
}

#' Per-cell gains confirmed by depth and the windowed allele term (normal mode)
#'
#' A per-cell gain row of the score rule scores the bounded Student-t depth LLR plus the oriented allele term at
#' f 2/3 or 3/4. On chromosome-scale phasing, switch errors of the population phase pull the oriented fraction of a
#' large region towards 0.5, so a gain with clear depth support scores far below its threshold; and only whole
#' chromosome gains are reportable per cell ([call_policy()]). With the window gain rule of [caller_normal()]
#' (`gain_rule = "auto"`, the default, when the features carry the gain window columns, or `"window"`) this step
#' decides the per-cell gains instead. A row is in its scope when it is eligible, of class `chrom`, `arm`, `50Mb` or
#' `20Mb`, on an autosome, uses the allele channel (`allelic_ok` not FALSE) and has the gain window columns
#' (`wag_f<fff>`, [window_allelic_features()] with `params$win_f_gain`). It is a window gain when both
#'   1. depth: `z > max(t_m + mu_g / 2, t_m + t_s * qt(q, t_df))`, `mu_g = shifts["gain"] / pmax(sd_null, sd_floor)`,
#'      the `"z"` gain gate of [resolve_nested()] at the null quantile `q` (the Student-t null of the row's
#'      class x stratum; `tpar = NULL`: N(0, 1)); and
#'   2. alleles: `Wg > w`, `Wg` the largest windowed mirrored LLR over the gain fractions (the `wag_f<fff>` columns:
#'      one LLR per 1 Mb window x phase set, summed over the region; orientation-free, so phase switches between
#'      windows do not cancel it).
#'
#' Second tier (chromosome rows, `w2` finite: [caller_normal()] `gain_window_min2`, default 3): a row of class `chrom`
#' in the scope that fails the conditions above is also a gain when
#'   (a) the combined score calls it a gain (best state `gain`, `s_comb > max(thr_s_comb, 0)`: the oriented allele
#'       term with the population phase; scores without `state_comb` have no tier 2),
#'   (b) its z passes condition 1, and
#'   (c) `Wg > w2`.
#' On a small chromosome with a correct population phase the oriented term calls a 2:1 gain clearly while the windowed
#' LLR at f 2/3, one mirrored LLR per window, stays below `w`; an artefact of the oriented term (a score-called gain
#' without orientation-free allelic support) rarely has even this weak windowed support. The tier needs both allelic
#' witnesses and the depth condition, and only whole chromosomes take part (on arms and tiles the same tier would let
#' many unsupported score calls through). `w2 >= w` or `Inf` switches it off.
#'
#' No empirical threshold is involved. Under the null model `P(W(f) > t) <= exp(-t)` per fraction, so with
#' independent channels a null row passes with probability at most `(1 - q) x n_f x exp(-w)` (n_f fractions). The
#' bound assumes independent votes inside a window, which mild allelic skews of normal cells at gain fractions can
#' break ([win_f_grid()]); the realised rate on the null rows is reported by [null_false_calls()] and [event_fdr()].
#' A second-tier gain is a call of the combined score at its empirical threshold, kept only with the two further
#' conditions; [event_fdr()] tests it by the p-value of its score.
#' Recall is limited by the per-cell depth noise (condition 1) and, for 2:1 gains of a few tens of Mb, by the votes
#' per window (condition 2).
#'
#' What the step does to the per-cell calls (other levels, out-of-scope rows and named `event` regions are left as
#' they are):
#'   * a passing row is a called, reportable gain: `state = "gain"`, `called = TRUE`, `reportable = TRUE`, `resolved`
#'     gets `"window gain"` (`"window gain (was <state>)"` when it was called as another state, e.g. complete LOH
#'     with raised depth called CN-LOH; `"score gain, window support"` for a second-tier gain), appended with `"; "` to
#'     an existing text (e.g. `"no_depth"` of [resolve_nested()], which the rule replaces). A passing row that is not in the
#'     calls table (its best state was neutral) is added with the row's columns from `scores`. `score` and `thr` stay
#'     the combined score and its threshold (`s_comb`, `thr_s_comb`), so for these rows `called` means "passed the
#'     window rule", not `score > max(thr, 0)` (and an event whose top region is such a row carries its score, which
#'     can be negative);
#'   * a called gain in scope that passes neither tier is not reportable (`reportable = FALSE`, `resolved` gets
#'     `"no window gain"`); it stays called, so the tables show it. This replaces the reportable chromosome gains of
#'     the score rule and the depth gate of [resolve_nested()] for them;
#'   * (in [caller_normal()], a later step) a chromosome window gain with exactly one passing arm whose other arm
#'     shows no gain is reported at the arm's extent ([window_gain_extent()]);
#'   * every row in scope gets `wg` (Wg), `wg_f` (the fraction that gives it), `gate_z` and `gate_thr` (the z and the
#'     bound of condition 1); a window gain (either tier) gets `config`: `"3:0"` when the row's LOH window term at `1 - eps`
#'     (`wal_f980`) is above `params$win_min` or it was called loss / CN-LOH, else the configuration of `wg_f`
#'     (2/3 `"2:1"`, 3/4 `"3:1"`, 0.8 `"4:1"`).
#' @param calls cell-level calls table ([call_table()], after [resolve_nested()])
#' @param scores scored rows ([score_cells()] after [apply_thresholds()]: `cell`, `region`, `class`, `chrom`, `z`,
#'   `sd_null`, `stratum`, `s_comb`, `thr_s_comb`, the `wag_f<fff>` columns; `eligible`, `allelic_ok`, `sd_class` and
#'   the window column at `1 - eps` when present)
#' @param q null quantile of the depth condition (0.99)
#' @param w threshold of the windowed gain LLR (15)
#' @param tpar Student-t fits per class x stratum ([fit_depth_null()], completed as in [caller_normal()]); NULL = N(0, 1)
#' @param params [caller_defaults()] (`shifts`, `sd_floor`, `eps`, `win_min`)
#' @param regions regions table for the coordinates of added rows (NULL: NA coordinates)
#' @param w2 threshold of the windowed gain LLR of the second tier (chromosome gains called by the combined score);
#'   `Inf` (default here; [caller_normal()] passes `gain_window_min2`) = no second tier
#' @return `calls` with the window gains, `resolved`, `wg`, `wg_f`, `gate_z`, `gate_thr` (NA outside the scope) and
#'   `config` (set on the window gains only); cell-level rows in the order of `scores`
#' @keywords internal
resolve_window_gain = function(calls, scores, q = 0.99, w = 15, tpar = NULL, params = caller_defaults(), regions = NULL,
                               w2 = Inf) {
  if (!is.numeric(q) || length(q) != 1 || is.na(q) || q <= 0 || q >= 1) stop("resolve_window_gain: q must be one number in (0, 1)")
  if (!is.numeric(w) || length(w) != 1 || !is.finite(w) || w < 0) stop("resolve_window_gain: w must be one number >= 0")
  if (!is.numeric(w2) || length(w2) != 1 || is.na(w2) || w2 < 0) stop("resolve_window_gain: w2 must be one number >= 0 (Inf: no tier 2)")
  sc = as.data.table(scores)
  wr = window_gain_rows(sc, q, w, tpar, params, w2)
  x = copy(as.data.table(calls))
  if (!"resolved" %in% names(x)) x[, resolved := NA_character_]
  for (cn in c("wg", "wg_f", "gate_z", "gate_thr")) if (!cn %in% names(x)) set(x, j = cn, value = NA_real_)
  if (!"config" %in% names(x)) x[, config := NA_character_]
  key = function(a, b) paste(a, b, sep = "\r")
  lv = if ("level" %in% names(x)) x$level else rep("cell", nrow(x))
  skey = key(sc$cell, sc$region)
  # passing rows that are not in the calls table (best state neutral): added from the scores
  add = which(wr$pass & !skey %in% key(x$cell, x$region)[lv == "cell"])
  if (length(add)) {
    a = sc[add, .(cell = as.character(cell), region, class, state = "gain", score = s_comb, thr = thr_s_comb)]
    for (e in intersect(c("chrom", "stratum", "fold", "z", "f", "n_hap", "f_state"), intersect(names(x), names(sc))))
      set(a, j = e, value = sc[[e]][add])
    a = add_coords(a, regions)
    a[, `:=`(called = FALSE, level = "cell", source = "cell", reportable = FALSE)]
    if (!"level" %in% names(x)) x[, level := lv]
    x = rbind(x, a, fill = TRUE)
    # cell-level rows in the order of the scores, as call_table() writes them; other levels after them
    x = x[order(x$level != "cell", match(key(x$cell, x$region), skey))]
    lv = x$level
  }
  k = match(key(x$cell, x$region), skey)
  k[lv != "cell"] = NA_integer_
  i = which(!is.na(k))
  i = i[wr$scope[k[i]]]
  if (!length(i)) return(x[])
  ki = k[i]
  set(x, i = i, j = "wg", value = wr$wg[ki])
  set(x, i = i, j = "wg_f", value = wr$wg_f[ki])
  set(x, i = i, j = "gate_z", value = wr$z[ki])
  set(x, i = i, j = "gate_thr", value = wr$thr[ki])
  app = function(old, txt) fifelse(is.na(old), txt, paste(old, txt, sep = "; "))
  pass = wr$pass[ki]
  # in scope, called as a gain, not passing: not reportable (stays called)
  off = i[!pass & x$called[i] %in% TRUE & x$state[i] == "gain"]
  if (length(off)) {
    set(x, i = off, j = "reportable", value = FALSE)
    set(x, i = off, j = "resolved", value = app(x$resolved[off], "no window gain"))
  }
  p = i[pass]
  if (length(p)) {
    was = x$called[p] %in% TRUE & x$state[p] != "gain"
    old = x$state[p]
    # tier 2: a score gain (called gain row) with window support
    txt = fifelse(wr$tier[k[p]] %in% 2L, "score gain, window support",
                  fifelse(was, sprintf("window gain (was %s)", old), "window gain"))
    wl = win_col(1 - params$eps)
    loh = was & old %in% c("loss", "cnloh")
    if (wl %in% names(sc)) loh = loh | (as.numeric(sc[[wl]][k[p]]) > (params$win_min %||% caller_defaults()$win_min)) %in% TRUE
    set(x, i = p, j = "config", value = fifelse(loh, "3:0", gain_config(wr$wg_f[k[p]])))
    set(x, i = p, j = "resolved", value = app(x$resolved[p], txt))
    set(x, i = p, j = "state", value = "gain")
    set(x, i = p, j = "called", value = TRUE)
    set(x, i = p, j = "reportable", value = TRUE)
  }
  x[]
}

#' The extent of per-cell chromosome window gains (normal mode, `gain_rule = "window"`)
#'
#' An arm-scale gain also passes the window rule ([resolve_window_gain()]) on its chromosome row, and the event is then
#' reported as the whole chromosome. This step of [caller_normal()] with `gain_rule = "window"` (after
#' [resolve_window_gain()] and, with `loh_label = "z"`, after [resolve_loh_label()]) reports such a gain at arm level.
#' Per cell-level chromosome row that passes the window rule (called, reportable; a second-tier gain of
#' [resolve_window_gain()] alike), its two arm rows in `scores`:
#' when exactly one arm passes the rule and the other arm's row (eligible, with a z and a bound) does not carry a
#' depth gain, the chromosome row is not reportable (it stays called; `resolved` gets `"extent <arm>"` appended with
#' `"; "`, e.g. `"window gain; extent chr2q"`) and the passing arm row reports the gain. The other arm carries a depth
#' gain when its z is above its own bound of the depth condition at `q` (`up` of `depth_null_bounds()`, as the window
#' rule) or when its called LOH row was labelled gain by its z ([resolve_loh_label()], `label_z_up` set: complete LOH
#' with raised depth, e.g. both arms of a 3:0 chromosome). When the other arm carries a depth gain (it fails only the
#' allele condition, e.g. few votes), has no usable row (an acrocentric or ineligible p arm, NA z) or holds a passing
#' 50 Mb / 20 Mb window gain within it (the gain extends into it; rows with coordinates), the chromosome row stays
#' reportable.
#'
#' **Second-tier gains.** Arms have no second tier, so the arm that carries a second-tier chromosome gain
#' ([resolve_window_gain()], `resolved` `"score gain, window support"`) usually passes neither tier, and the rule above
#' never applies to it. For such a chromosome row with no passing arm, an arm **carries** the gain when it meets the
#' tier-2 conditions that are measured per region, the depth condition (z above `up` at `q`) and a windowed gain LLR
#' above `w2`, and the other arm **does not** when it shows no depth gain in the sense above (usable, z not above its
#' bound, not labelled gain by its z). When exactly one arm carries the gain and the other does not (and no passing
#' tile lies within the other arm), the gain is reported at that arm: the chromosome row is not reportable
#' (`"extent <arm>"`, as above) and the arm row becomes a called, reportable gain with its own `score` and `thr` (its
#' combined score and threshold; a row the calls lack, best state neutral, is added from `scores`), `resolved` gets
#' `"second-tier gain of <chromosome> at this arm"` (`"... (was <state>)"` when it was called as another state), and
#' `wg`, `wg_f`, `gate_z`, `gate_thr` and `config` (as for a window gain: `"3:0"` when the LOH window term is above
#' `win_min` or it was called loss / CN-LOH, also when [resolve_loh_label()] has relabelled it gain since, else the
#' configuration of `wg_f`) are the arm's. A whole-chromosome gain whose arms both pass the depth condition stays a
#' chromosome event.
#'
#' The gain stays one event, but the number of events of the chromosome can change with its extent, as for a
#' first-tier gain reported at an arm: a reportable gain row that lay in the chromosome's event and does not join the
#' arm's (e.g. an LOH tile labelled gain by its z in the other arm) becomes an event of its own. With
#' `loh_label = "z"` the LOH rows nested in a `"3:0"` arm take its label ([inherit_loh_label()]) and are part of its
#' event. With `loh_label = "score"` no row takes the label of another: an arm called CN-LOH that carries the gain is
#' a `"3:0"` gain (`"(was cnloh)"`, as an arm that passes the first tier) and a reportable CN-LOH tile within it, until
#' then part of the arm's CN-LOH event, is an event of its own.
#'
#' With the chromosome row, the passing window gains of the chromosome that overlap the passing (or carrying) arm
#' without lying within it (50 Mb / 20 Mb tiles across the arm boundary; rows with coordinates) are switched off the
#' same way, so that the gain is one event at the arm. The rule is not applied one level down (arm vs its 50 Mb tiles):
#' the tiles are not aligned with the arms. Nothing else changes (`state`, `score`, `called`, other rows).
#' @param calls cell-level calls table after [resolve_window_gain()] (and [resolve_loh_label()])
#' @param scores scored rows as for [resolve_window_gain()]; their `window_gain` column (the rule's verdict, set by
#'   [caller_normal()]) when present, else the rule is evaluated on them
#' @param q,w the window rule's null quantile and windowed LLR threshold ([resolve_window_gain()])
#' @param tpar Student-t fits per class x stratum ([fit_depth_null()], completed as in [caller_normal()]); NULL = N(0, 1)
#' @param params [caller_defaults()] (`shifts`, `sd_floor`, `eps`, `win_min`)
#' @param regions optional regions table for the coordinates of an arm that is not in the calls
#' @param w2 the second-tier threshold of [resolve_window_gain()]: the rule's verdicts when `scores` has no
#'   `window_gain` column, and the windowed gain LLR an arm needs to carry a second-tier chromosome gain (`Inf`, the
#'   default here: second-tier gains are not narrowed; [caller_normal()] passes `gain_window_min2`, or `Inf` with
#'   `gain_at_arm = FALSE`)
#' @param labels NULL (the labels of `calls`) or `calls` as [resolve_loh_label()] labels it without a `centre` (same
#'   rows): gains are called by the depth relative to the cell's total, so whether an arm labelled gain by its z carries
#'   a depth gain is read from the labels relative to the total too ([caller_normal()] with re-centred cells)
#' @return `calls` with `reportable` and `resolved` updated on the rows reported at an arm's extent, and the arm rows
#'   that report a second-tier gain
#' @keywords internal
window_gain_extent = function(calls, scores, q = 0.99, w = 15, tpar = NULL, params = caller_defaults(), regions = NULL,
                              w2 = Inf, labels = NULL) {
  x = copy(as.data.table(calls))
  if (!nrow(x)) return(x[])
  if (!"resolved" %in% names(x)) x[, resolved := NA_character_]
  sc = as.data.table(scores)
  # the rule's verdicts (either tier): the scores' `window_gain` column of caller_normal(), else computed
  wpass = if ("window_gain" %in% names(sc)) sc$window_gain %in% TRUE else window_gain_rows(sc, q, w, tpar, params, w2)$pass
  key = function(a, b) paste(a, b, sep = "\r")
  lv = if ("level" %in% names(x)) x$level else rep("cell", nrow(x))
  xk = fifelse(lv == "cell", key(x$cell, x$region), NA_character_)
  k = match(xk, key(sc$cell, sc$region))
  pass = !is.na(k) & wpass[k] & x$called %in% TRUE
  cp = which(pass & x$class == "chrom" & x$reportable %in% TRUE)
  if (!length(cp)) return(x[])
  sch = if ("chrom" %in% names(sc)) sc$chrom else region_chrom(sc$region, sc$class)
  ar = which(sc$class == "arm" & key(sc$cell, sch) %in% key(x$cell[cp], x$chrom[cp]))
  if ("eligible" %in% names(sc)) ar = ar[sc$eligible[ar] %in% TRUE]
  if (!length(ar)) return(x[])
  b = depth_null_bounds(sc[ar], NULL, q, tpar, params, "window_gain_extent")
  # an arm's called LOH row relabelled gain by its z (resolve_loh_label()) carries a depth gain as well
  ka = match(key(sc$cell[ar], sc$region[ar]), xk)
  lx = if (is.null(labels)) x else as.data.table(labels)
  zlab = rep(FALSE, length(ar))
  if ("label_z_up" %in% names(lx))
    zlab = !is.na(ka) & lx$called[ka] %in% TRUE & lx$state[ka] %in% "gain" & !is.na(lx$label_z_up[ka])
  # second-tier chromosome gains: an arm carries one with the per-region tier-2 conditions (depth, windowed gain LLR
  # above w2); the arms' windowed gain LLR and its fraction from the scores (window_gain_rows() when they lack them)
  t2 = rep(FALSE, nrow(x))
  t2[cp] = !is.na(x$resolved[cp]) & grepl(WINDOW_TIER2_RE, x$resolved[cp])
  wa = if (any(t2) && is.finite(w2)) {
    if (all(c("wg", "wg_f") %in% names(sc))) list(wg = as.numeric(sc$wg[ar]), wg_f = as.numeric(sc$wg_f[ar])) else
      window_gain_rows(sc[ar], q, w, tpar, params, w2)[c("wg", "wg_f")]
  } else list(wg = rep(NA_real_, length(ar)), wg_f = rep(NA_real_, length(ar)))
  a = data.table(g = key(sc$cell[ar], sch[ar]), region = sc$region[ar], pass = wpass[ar],
                 depth = (b$z > b$up) %in% TRUE | zlab, usable = !is.na(b$z) & !is.na(b$up))
  a[, carry := (b$z > b$up) %in% TRUE & (wa$wg > w2) %in% TRUE]
  # one passing arm, and the other arm usable and without a depth gain (tier 1 or 2); or, for a second-tier
  # chromosome gain without a passing arm, one carrying arm and the other usable and without a depth gain
  s = a[, .(n = .N, n_pass = sum(pass), n_carry = sum(carry), arm = region[pass][1], other = region[!pass][1],
            other_ok = all(usable[!pass]) & !any(depth[!pass]), arm2 = region[carry][1], other2 = region[!carry][1],
            other2_ok = all(usable[!carry]) & !any(depth[!carry])), by = g]
  s[, tier2 := g %in% key(x$cell[t2], x$chrom[t2]) & n == 2L & n_pass == 0L & n_carry == 1L & other2_ok %in% TRUE]
  s[tier2 == TRUE, `:=`(arm = arm2, other = other2)]
  s = s[(n == 2L & n_pass == 1L & other_ok == TRUE) | tier2]
  if (!nrow(s)) return(x[])
  # coordinates of an arm: from its call row, else from `regions`
  arm_coords = function(cell, arm) {
    ko = match(key(cell, arm), xk)
    os = as.numeric(x$start[ko]); oe = as.numeric(x$end[ko])
    if (!is.null(regions)) {
      rg = as.data.table(regions); kr = match(arm, rg$region)
      os = fifelse(is.na(os), as.numeric(rg$start[kr]), os); oe = fifelse(is.na(oe), as.numeric(rg$end[kr]), oe)
    }
    list(s = os, e = oe)
  }
  # a passing window gain (50 Mb / 20 Mb tile) lying within the other arm is evidence that the gain extends into it:
  # the chromosome stays reportable (rows with coordinates; the arm's from the calls, else from `regions`)
  pt = which(pass & x$class %in% c("50Mb", "20Mb") & key(x$cell, x$chrom) %in% s$g & !is.na(x$start) & !is.na(x$end))
  if (length(pt)) {
    oc = arm_coords(x$cell[pt], s$other[match(key(x$cell[pt], x$chrom[pt]), s$g)])
    inside = !is.na(oc$s) & !is.na(oc$e) & x$start[pt] >= oc$s & x$end[pt] <= oc$e
    s = s[!g %in% key(x$cell[pt], x$chrom[pt])[inside]]
    if (!nrow(s)) return(x[])
  }
  red = cp[key(x$cell[cp], x$chrom[cp]) %in% s$g]
  arm = s$arm[match(key(x$cell[red], x$chrom[red]), s$g)]
  # passing tiles of the chromosome across the passing arm's boundary (overlapping it, not within it)
  ti = which(pass & x$reportable %in% TRUE & x$class %in% c("50Mb", "20Mb") & key(x$cell, x$chrom) %in% s$g &
               !is.na(x$start) & !is.na(x$end))
  if (length(ti)) {
    ta = s$arm[match(key(x$cell[ti], x$chrom[ti]), s$g)]
    tc = arm_coords(x$cell[ti], ta)
    as_ = tc$s; ae = tc$e
    across = !is.na(as_) & !is.na(ae) & x$start[ti] < ae & x$end[ti] > as_ & !(x$start[ti] >= as_ & x$end[ti] <= ae)
    red = c(red, ti[across]); arm = c(arm, ta[across])
  }
  txt = paste("extent", arm)
  set(x, i = red, j = "reportable", value = FALSE)
  set(x, i = red, j = "resolved", value = fifelse(is.na(x$resolved[red]), txt, paste(x$resolved[red], txt, sep = "; ")))
  # second tier: the carrying arm reports the gain with its own scores
  s2 = s[tier2 == TRUE]
  if (nrow(s2)) x = report_arm_gain(x, sc, s2, a, ar, b, wa, xk, key, params, regions)
  x[]
}
utils::globalVariables(c("g", "n_pass", "other_ok", "usable", "depth", "other", "carry", "n_carry", "arm2", "other2",
                         "other2_ok", "tier2"))

# The arm rows of window_gain_extent() that report a second-tier chromosome gain (`s2`: groups g = cell x chromosome
# with the carrying `arm`): called, reportable gains with their own score / thr (a row the calls lack is added from the
# scores, with the coordinates of `regions`), `resolved` "second-tier gain of <chromosome> at this arm", and the window
# columns and configuration of a window gain (resolve_window_gain()). `a`, `ar`, `b`, `wa`: the arm rows of the
# scores, their depth bounds and windowed gain LLR; `xk` the cell x region keys of the calls
report_arm_gain = function(x, sc, s2, a, ar, b, wa, xk, key, params, regions) {
  j = match(key(s2$g, s2$arm), key(a$g, a$region))                  # rows of `a` / `ar`
  r = ar[j]                                                          # rows of `sc`
  chr = sub("\r.*$", "", sub("^[^\r]*\r", "", s2$g))
  add = which(!key(sc$cell[r], sc$region[r]) %in% xk)
  if (length(add)) {
    ra = r[add]
    nw = sc[ra, .(cell = as.character(cell), region, class, state = "gain", score = s_comb, thr = thr_s_comb)]
    for (e in intersect(c("chrom", "stratum", "fold", "z", "f", "n_hap", "f_state"), intersect(names(x), names(sc))))
      set(nw, j = e, value = sc[[e]][ra])
    nw = add_coords(nw, regions)
    nw[, `:=`(called = FALSE, level = "cell", source = "cell", reportable = FALSE)]
    if (!"level" %in% names(x)) x[, level := "cell"]
    x = rbind(x, nw, fill = TRUE)
    # cell-level rows in the order of the scores, as call_table() writes them; other levels after them
    skey = key(sc$cell, sc$region)
    x = x[order(x$level != "cell", match(key(x$cell, x$region), skey))]
  }
  lv = if ("level" %in% names(x)) x$level else rep("cell", nrow(x))
  xi = match(key(sc$cell[r], sc$region[r]), fifelse(lv == "cell", key(x$cell, x$region), NA_character_))
  for (cn in c("wg", "wg_f", "gate_z", "gate_thr")) if (!cn %in% names(x)) set(x, j = cn, value = NA_real_)
  if (!"config" %in% names(x)) x[, config := NA_character_]
  was = x$called[xi] %in% TRUE & x$state[xi] != "gain"
  old = x$state[xi]
  wl = win_col(1 - params$eps)
  # an LOH row: called loss / CN-LOH, also when its z has already relabelled it gain (resolve_loh_label() sets
  # label_z_up on the called LOH rows only)
  loh = was & old %in% c("loss", "cnloh")
  if ("label_z_up" %in% names(x)) loh = loh | (x$called[xi] %in% TRUE & old %in% "gain" & !is.na(x$label_z_up[xi]))
  if (wl %in% names(sc)) loh = loh | (as.numeric(sc[[wl]][r]) > (params$win_min %||% caller_defaults()$win_min)) %in% TRUE
  txt = sprintf("second-tier gain of %s at this arm%s", chr, fifelse(was, sprintf(" (was %s)", old), ""))
  set(x, i = xi, j = "wg", value = wa$wg[j])
  set(x, i = xi, j = "wg_f", value = wa$wg_f[j])
  set(x, i = xi, j = "gate_z", value = b$z[j])
  set(x, i = xi, j = "gate_thr", value = b$up[j])
  set(x, i = xi, j = "config", value = fifelse(loh, "3:0", gain_config(wa$wg_f[j])))
  set(x, i = xi, j = "score", value = as.numeric(sc$s_comb[r]))
  set(x, i = xi, j = "thr", value = as.numeric(sc$thr_s_comb[r]))
  set(x, i = xi, j = "resolved", value = fifelse(is.na(x$resolved[xi]), txt, paste(x$resolved[xi], txt, sep = "; ")))
  set(x, i = xi, j = "state", value = "gain")
  set(x, i = xi, j = "called", value = TRUE)
  set(x, i = xi, j = "reportable", value = TRUE)
  x
}
utils::globalVariables(c("wg", "wg_f", "window_gain", "s_comb", "thr_s_comb"))

# The conditions of resolve_window_gain() per row of the scored table `sc`: scope (eligible, class chrom / arm /
# 50Mb / 20Mb, autosome, allelic_ok not FALSE, a non-NA gain window value), wg (the largest wag_f<fff> value; NA
# outside the scope), wg_f (its fraction), z and thr (depth_null_bounds() `up` at q; on the rows in scope), tier (1:
# z > thr and wg > w; 2: not tier 1, class chrom, called as a gain by the combined score (state_comb gain and
# s_comb > max(thr_s_comb, 0); never without these columns), z > thr and wg > w2; NA otherwise) and pass (tier 1 or
# 2; FALSE elsewhere); n_f = the number of gain window columns. w2 = Inf: no tier 2
window_gain_rows = function(sc, q, w, tpar, params, w2 = Inf) {
  sc = as.data.table(sc)
  n = nrow(sc)
  gcols = grep("^wag_f[0-9]+$", names(sc), value = TRUE)
  out = list(scope = rep(FALSE, n), wg = rep(NA_real_, n), wg_f = rep(NA_real_, n), z = rep(NA_real_, n),
             thr = rep(NA_real_, n), pass = rep(FALSE, n), tier = rep(NA_integer_, n), n_f = length(gcols))
  if (!length(gcols) || !n) return(out)
  fr = gain_col_fraction(gcols)
  W = do.call(cbind, lapply(gcols, function(k) as.numeric(sc[[k]])))
  any_ = rowSums(!is.na(W)) > 0
  W[is.na(W)] = -Inf
  b = max.col(W, ties.method = "first")
  wg = W[cbind(seq_len(n), b)]
  ch = if ("chrom" %in% names(sc)) sc$chrom else region_chrom(sc$region, sc$class)
  scope = any_ & sc$class %in% WINDOW_GAIN_CLASSES & ch %in% AUTOSOMES_CALLER
  if ("eligible" %in% names(sc)) scope = scope & sc$eligible %in% TRUE
  if ("allelic_ok" %in% names(sc)) scope = scope & !(sc$allelic_ok %in% FALSE)
  out$scope = scope
  s = which(scope)
  if (length(s)) {
    out$wg[s] = wg[s]
    out$wg_f[s] = fr[b[s]]
    bd = depth_null_bounds(sc[s], NULL, q, tpar, params, "resolve_window_gain")
    out$z[s] = bd$z
    out$thr[s] = bd$up
    dep = (bd$z > bd$up) %in% TRUE
    p1 = dep & (wg[s] > w) %in% TRUE
    # tier 2 (chromosome rows): a gain call of the combined score (the oriented allele term) with the same depth
    # condition and a weaker, orientation-free windowed support
    sg = if (all(c("state_comb", "s_comb", "thr_s_comb") %in% names(sc)))
      sc$state_comb[s] %in% "gain" & above_thr(sc$s_comb[s], sc$thr_s_comb[s]) %in% TRUE else rep(FALSE, length(s))
    p2 = !p1 & sc$class[s] == "chrom" & sg & dep & (wg[s] > w2) %in% TRUE
    out$pass[s] = p1 | p2
    out$tier[s] = fifelse(p1, 1L, fifelse(p2, 2L, NA_integer_))
  }
  out
}

# run note of the window gain rule in caller_normal(): the rule, the window gains by class, the second-tier chromosome
# gains and the score-based reportable gains it switched off (cell-level calls before and after resolve_window_gain());
# at_arm: gain_at_arm of caller_normal()
window_gain_note = function(before, after, q, w, fr, w2 = Inf, at_arm = TRUE) {
  b = as.data.table(before); a = as.data.table(after)
  wgain = a[level == "cell" & called %in% TRUE & !is.na(resolved) & grepl("(^|; )window gain", resolved)]
  bys = wgain[, .N, by = class][order(match(class, region_classes()))]
  n2 = a[level == "cell" & called %in% TRUE & !is.na(resolved) & grepl(WINDOW_TIER2_RE, resolved), .N]
  kk = function(d) paste(d$cell, d$region, sep = "\r")
  rb = b[level == "cell" & called %in% TRUE & reportable %in% TRUE & state == "gain"]
  # window gains reported at an arm's extent (window_gain_extent()) are not switched off: their arm carries them
  ext = !is.na(a$resolved) & grepl("(^|; )(window gain|score gain, window support)[^;]*; extent ", a$resolved)
  ra = a[level == "cell" & (reportable %in% TRUE | ext)]
  ne = a[level == "cell" & ext, .N, by = class]
  nt = function(cl) if (cl %in% ne$class) ne$N[ne$class == cl] else 0L
  # second-tier chromosome gains reported at the arm that carries them (window_gain_extent())
  n2a = a[level == "cell" & called %in% TRUE & !is.na(resolved) & grepl(ARM_TIER2_RE, resolved), .N]
  sprintf(paste("per-cell gains by the window rule (gain_rule \"window\": z above the larger of the gain midpoint and the %g",
                "null quantile, and the windowed gain LLR over f %s above %g): %d window gains%s; %s; %d reportable",
                "score-based gains switched off; %d chromosome window gains reported at arm level (one arm passes,%s the",
                "other arm shows no gain; with them %d tiles across the arm boundary)"),
          q, paste(round(fr, 3), collapse = "/"), w, nrow(wgain),
          if (nrow(bys)) paste0(" (", paste(sprintf("%s %d", bys$class, bys$N), collapse = ", "), ")") else "",
          if (is.finite(w2) && w2 < w) sprintf(paste("%d chromosome gains of the second tier (called by the combined score,",
                                                    "the same depth condition, windowed gain LLR above gain_window_min2 %g)"), n2, w2) else
            "second tier off (gain_window_min2 not below gain_window_min)",
          sum(!kk(rb) %in% kk(ra)), nt("chrom"),
          if (at_arm) sprintf(" or for a second-tier gain one arm carries it (%d),", n2a) else "", sum(ne$N) - nt("chrom"))
}
# `resolved` text of an arm row that reports a second-tier chromosome gain (window_gain_extent())
ARM_TIER2_RE = "(^|; )second-tier gain of [^;]* at this arm"

# orientation of the allele features for gain_rule "auto" of caller_normal(): the phasing record's `orientation`
# (cell_features(); call_scn() passes it), else from the long table's `orient` labels of the allelic rows ("anchored"
# = chromosome, "pseudobulk" / "clone" = loo, only "none" = mirrored), else NA (no record)
features_orientation_record = function(phasing, d) {
  if (!is.null(phasing) && "orientation" %in% names(phasing)) return(unname(as.character(phasing[["orientation"]])))
  if (!"orient" %in% names(d)) return(NA_character_)
  o = unique(as.character(d$orient[if ("allelic_ok" %in% names(d)) !(d$allelic_ok %in% FALSE) else TRUE]))
  o = o[!is.na(o)]
  if ("anchored" %in% o) "chromosome" else if (any(c("pseudobulk", "clone") %in% o)) "loo" else
    if (identical(o, "none")) "mirrored" else NA_character_
}

# `resolved` text of a second-tier gain of resolve_window_gain() (a chromosome gain of the combined score with window
# support)
WINDOW_TIER2_RE = "(^|; )score gain, window support"

# ---- pools -----------------------------------------------------------------------------------------

#' Pooled state scores
#'
#' Per pool (x `by` group, e.g. region): the per-state depth LLRs and the
#' per-row allelic LLRs are summed over the pool's rows, then each state takes
#' its best row (depth + alleles); scores as in [score_cells()] (`s_depth` =
#' best pooled depth LLR over the states with a depth shift).
#'
#' Leave-one-out (`loo = TRUE`): for every state row (depth + one allelic
#' row) the largest single-cell contribution is removed from the pooled sum;
#' `s_loo` is the best such row of the called state (`state_comb`) and
#' `s_rob = pmin(s_comb, s_loo)`: a pool passes on `s_rob` only if it still
#' passes after dropping its most influential cell, so one strong carrier
#' cannot make ~20 overlapping kNN pools call. `state_rob` = `state_comb`;
#' `lo_<state>` holds every state's leave-one-out score.
#'
#' Region scale (`scale`, a [pool_scale()] table of null pools of the same
#' construction): the best state is chosen on the LLRs, then `s_comb` and
#' `s_loo` are standardised per region, `(s - med) / mad` of the region's null
#' pools; `s_comb_llr` keeps the raw best LLR.
#'
#' The allelic columns are summed as given. On chromosome-scale phase sets [caller_normal()] first replaces those of
#' the loss and CN-LOH rows by the cells' windowed allele term ([pool_window_rows()]).
#' @param d rows scored with `keep_rows = TRUE` ([score_cells()]); with a
#'   `pool` column when `pools` is NULL
#' @param pools NULL or a table `pool`, `cell` (a cell may be in several pools)
#' @param states the state set used for scoring
#' @param by grouping within a pool (default region and class when present)
#' @param loo add the leave-one-out scores `s_loo`, `s_rob`, `state_rob`, `lo_<state>`
#' @param scale NULL or a [pool_scale()] table (per-region null median / MAD of the pooled best LLR)
#' @return data.table pool, by, n, cl_<state>, s_depth, state_depth, s_allelic, state_allelic, s_comb, state_comb
#'   (+ s_loo, s_rob, state_rob, lo_<state>; + s_comb_llr with `scale`)
#' @export
pool_scores = function(d, pools = NULL, states = caller_states("normal"), by = intersect(c("region", "class"), names(d)),
                       loo = FALSE, scale = NULL) {
  if (!is.null(scale) && !all(c("region", "class") %in% by)) stop("pool_scores: `scale` needs `by` to contain region and class")
  d = as.data.table(d)
  ns = as.data.table(states)[state != "neutral"]
  sn = unique(ns$state)
  rt = pool_row_terms(ns)
  multi = rt$multi
  dcols = rt$dcols; acols = rt$acols
  cols = c(dcols, acols)
  miss = setdiff(cols, names(d))
  if (length(miss)) stop("pool_scores: missing ", paste(miss, collapse = ", "), " (score_cells(keep_rows = TRUE) with the same states)")
  rcols = character()
  if (loo) {
    d = d[, unique(c(intersect(c("cell", "pool", "allelic_ok"), names(d)), by, cols)), with = FALSE]
    rcols = paste0("rc_", rt$rows$row_id)
    for (i in seq_len(nrow(rt$rows))) {
      dc = rt$rows$dcol[i]
      set(d, j = rcols[i], value = (if (is.na(dc)) 0 else d[[dc]]) + d[[rt$rows$acol[i]]])
    }
  }
  if (!is.null(pools)) {
    p = unique(as.data.table(pools)[, .(pool, cell)])
    d = d[, c("cell", intersect("allelic_ok", names(d)), by, cols, rcols), with = FALSE][p, on = "cell", allow.cartesian = TRUE, nomatch = NULL]
  } else if (!"pool" %in% names(d)) stop("pool_scores: need a `pool` column or `pools`")
  P = d[, c(lapply(.SD, sum), list(n = .N)), by = c("pool", by), .SDcols = cols]
  # pools of depth-only rows (allelic_ok FALSE everywhere, male chrX / chrY): no purely allelic state
  noal = if ("allelic_ok" %in% names(d) && !"allelic_ok" %in% by) which(!d[, .(a = any(allelic_ok %in% TRUE)), by = c("pool", by)]$a) else integer()
  if (loo) {
    M = d[, lapply(.SD, max), by = c("pool", by), .SDcols = rcols]
    for (r in rcols) set(P, j = r, value = M[[r]])
    rm(M)
  }
  cl = list(); dep = list(); lo = list()
  for (s in sn) {
    r = which(ns$state == s)
    A = lapply(r, function(i) P[[paste0("ar_", ns$row_id[i])]])
    if (!multi[[s]]) {
      sh = ns$shift[r[1]]
      al = if (length(A) == 1) A[[1]] else do.call(pmax, A)
      if (sh == 0) cl[[s]] = al else {
        D = P[[paste0("dl_", s)]]
        cl[[s]] = D + al
        dep[[s]] = D
      }
      if (loo) {
        D0 = if (sh == 0) 0 else P[[paste0("dl_", s)]]
        L = lapply(seq_along(r), function(j) D0 + A[[j]] - P[[paste0("rc_", ns$row_id[r[j]])]])
        lo[[s]] = if (length(L) == 1) L[[1]] else do.call(pmax, L)
      }
    } else {
      Dr = lapply(r, function(i) P[[paste0("dr_", ns$row_id[i])]])
      cl[[s]] = do.call(pmax, Map(`+`, Dr, A))
      dep[[s]] = do.call(pmax, Dr)
      if (loo) lo[[s]] = do.call(pmax, lapply(seq_along(r), function(j) Dr[[j]] + A[[j]] - P[[paste0("rc_", ns$row_id[r[j]])]]))
    }
    if (length(noal) && s %in% pure_allelic_states(ns)) {
      cl[[s]][noal] = -Inf
      if (loo) lo[[s]][noal] = -Inf
    }
    set(P, j = paste0("cl_", s), value = cl[[s]])
  }
  if (length(dep)) {
    set(P, j = "s_depth", value = if (length(dep) == 1) dep[[1]] else do.call(pmax, unname(dep)))
    set(P, j = "state_depth", value = names(dep)[max.col(do.call(cbind, dep), ties.method = "first")])
  } else P[, `:=`(s_depth = 0, state_depth = NA_character_)]
  allA = lapply(ns$row_id, function(r) P[[paste0("ar_", r)]])
  set(P, j = "s_allelic", value = if (length(allA) == 1) allA[[1]] else do.call(pmax, allA))
  ac = allelic_classes(ns)
  AC = do.call(cbind, lapply(ac$states, function(ss) {
    r = which(ns$state %in% ss)
    if (length(r) == 1) allA[[r]] else do.call(pmax, allA[r])
  }))
  set(P, j = "state_allelic", value = unname(ac$label)[max.col(AC, ties.method = "first")])
  if (loo) {
    for (s in sn) set(P, j = paste0("lo_", s), value = lo[[s]])
    P[, (rcols) := NULL]
  }
  pool_combine(P, sn, loo, scale)
}

# best state of pooled state scores (cl_<state>, and lo_<state> with loo): s_comb / state_comb, s_loo (leave-one-out
# score of the called state), s_rob = pmin(s_comb, s_loo), state_rob. The state is always the likelihood argmax. With
# `scale` ([pool_scale()]) s_comb and s_loo are then standardised per region, (score - med) / mad of the region's null
# pools' best LLR (mad x tail when the scale has a `tail` column), and s_comb_llr keeps the unstandardised best LLR.
# A region without null pools takes the class medians of med / mad (tail 1), those of its `sd_class` (when `P` has
# that column) if its class has no null pools at all.
pool_combine = function(P, sn, loo, scale = NULL) {
  cl = lapply(sn, function(s) P[[paste0("cl_", s)]]); names(cl) = sn
  set(P, j = "s_comb", value = if (length(cl) == 1) cl[[1]] else do.call(pmax, unname(cl)))
  set(P, j = "state_comb", value = sn[max.col(do.call(cbind, cl), ties.method = "first")])
  if (loo) {
    LM = do.call(cbind, lapply(sn, function(s) P[[paste0("lo_", s)]]))
    set(P, j = "s_loo", value = LM[cbind(seq_len(nrow(P)), match(P$state_comb, sn))])
  }
  if (!is.null(scale)) {
    sca = as.data.table(scale)
    set(P, j = "s_comb_llr", value = P$s_comb)
    k = match(P$region, sca$region)
    med = sca$med[k]; mad_ = sca$mad[k]
    if ("tail" %in% names(sca)) {                               # per-region tail factor (pool_scale tail_q > 0)
      tl = sca$tail[k]
      tl[is.na(tl) | !is.finite(tl) | tl <= 0] = 1
      mad_ = mad_ * tl
    }
    fb = which(is.na(k))
    if (length(fb)) {                                           # regions without null pools: class medians (tail 1)
      cm = sca[, .(m = median(med), d = median(mad)), by = class]
      kc = match(P$class[fb], cm$class)
      if ("sd_class" %in% names(P)) {                           # a class without null pools (events): its sd_class
        ks = match(P$sd_class[fb], cm$class)
        kc = fifelse(is.na(kc), ks, kc)
      }
      med[fb] = cm$m[kc]; mad_[fb] = cm$d[kc]
      med[is.na(med)] = 0; mad_[is.na(mad_)] = 1
    }
    set(P, j = "s_comb", value = (P$s_comb - med) / mad_)
    if (loo) set(P, j = "s_loo", value = (P$s_loo - med) / mad_)
  }
  if (loo) {
    set(P, j = "s_rob", value = pmin(P$s_comb, P$s_loo))
    set(P, j = "state_rob", value = P$state_comb)
  }
  P[]
}

#' Per-region scale of pooled null scores
#'
#' Median and MAD (`mad()`, normal-consistent) of the pooled best LLR (the max
#' over the states' `cl_<state>` of [pool_scores()], i.e. the raw `s_comb`)
#' over the null pools of each region. Pooled scores standardised with it,
#' `(s - med) / mad`, put every region of a class on one scale, so a per-class
#' pooled threshold neither over-calls regions whose null pools are shifted or
#' wide (molecule-poor regions where the non-carriers of a pool add little
#' negative LLR, shared depth / phasing artefacts, cell-type specific depth in
#' kNN neighbourhoods) nor ignores quiet ones. The state stays the likelihood
#' argmax. A region with fewer than `min_pools` null pools takes the class
#' medians; MADs are floored at `mad_floor` x the class median MAD.
#'
#' Tail factor (`tail_q > 0`, off by default): the median / MAD standardise the body of a region's null pools,
#' but a heavy-tailed region keeps collecting calls at a per-class threshold. Each region's null pools are
#' standardised by its `med` / `mad`, `u_r` = their type-7 `tail_q` quantile and `u_c` = the median of `u_r`
#' over the class's regions with at least `min_pools` pools. With `ne = min(n_pools, n_eff)` (overlapping kNN
#' pools: one per cell, so the effective number of independent pools is ~ cells / pool size) and
#' `w = ne / (ne + tail_k)`, `tail = exp(w log(u_r / u_c))`; `tail = 1` when `u_r` or `u_c` is not positive
#' or the region has fewer than `min_pools` pools. [pool_scores()] / `pool_combine()` then divide by
#' `mad x tail`.
#' @param ps pooled null scores ([pool_scores()] output with `region`, `class`, `cl_<state>`)
#' @param states state set
#' @param min_pools minimal null pools of a region
#' @param mad_floor floor of a region's MAD relative to its class median
#' @param tail_q quantile of the per-region tail factor (0 = no tail factor)
#' @param tail_k shrinkage pseudo-count of the tail factor (effective pools; 30, `caller_defaults()$pool_tail_k`)
#' @param n_eff effective number of independent null pools per region (caps `n_pools` in the shrinkage weight)
#' @return data.table region, class, n_pools, med, mad (+ `tail`, `u_tail` when `tail_q > 0`)
#' @export
pool_scale = function(ps, states = caller_states("normal"), min_pools = 30, mad_floor = 0.1, tail_q = 0, tail_k = 30, n_eff = Inf) {
  ps = as.data.table(ps)
  sn = unique(as.data.table(states)[state != "neutral"]$state)
  s = do.call(pmax, unname(lapply(sn, function(x) ps[[paste0("cl_", x)]])))
  out = data.table(region = ps$region, class = ps$class, s_ = s)[, .(n_pools = .N, med = median(s_), mad = stats::mad(s_)), by = .(region, class)]
  cm = out[n_pools >= min_pools, .(m = median(med), d = median(mad)), by = class]
  k = match(out$class, cm$class)
  few = which(out$n_pools < min_pools & !is.na(k))
  set(out, i = few, j = "med", value = cm$m[k[few]])
  set(out, i = few, j = "mad", value = cm$d[k[few]])
  fl = mad_floor * cm$d[k]
  v = pmax(out$mad, fifelse(is.na(fl), 0, fl))
  v[!is.finite(v) | v <= 0] = 1
  set(out, j = "mad", value = v)
  if (!is.null(tail_q) && is.finite(tail_q) && tail_q > 0) {
    if (tail_q >= 1) stop("pool_scale: tail_q must be in [0, 1)")
    kr = match(ps$region, out$region)
    u = data.table(region = ps$region, u_ = (s - out$med[kr]) / out$mad[kr])[, .(u_tail = q7(u_, tail_q)), by = region]
    set(out, j = "u_tail", value = u$u_tail[match(out$region, u$region)])
    uc = out[n_pools >= min_pools & is.finite(u_tail), .(u_c = median(u_tail)), by = class]
    u_c = uc$u_c[match(out$class, uc$class)]
    ne = pmin(out$n_pools, n_eff)
    w = ne / (ne + tail_k)
    ok = out$n_pools >= min_pools & is.finite(out$u_tail) & is.finite(u_c) & out$u_tail > 0 & u_c > 0
    tl = rep(1, nrow(out))
    tl[ok] = exp(w[ok] * log(out$u_tail[ok] / u_c[ok]))
    set(out, j = "tail", value = tl)
  }
  out[]
}
utils::globalVariables(c("n_pools", "s_comb_llr", "s_", "med", "u_", "u_tail", "u_c"))

# summed columns of the pooled scores and the depth / allelic column of every state row: dl_<state> for a
# single-shift state with a depth shift (NA for shift 0), dr_<row> for multi-shift states, ar_<row>
pool_row_terms = function(ns) {
  sn = unique(ns$state)
  multi = vapply(sn, function(s) length(unique(ns$shift[ns$state == s])) > 1, logical(1))
  pre = function(p, x) if (length(x)) paste0(p, x) else character()
  dcols = c(pre("dl_", sn[!multi & vapply(sn, function(s) ns$shift[ns$state == s][1] != 0, logical(1))]),
            pre("dr_", ns$row_id[ns$state %in% sn[multi]]))
  rows = data.table(state = ns$state, row_id = ns$row_id, acol = paste0("ar_", ns$row_id))
  rows[, dcol := fifelse(multi[state], paste0("dr_", row_id), fifelse(ns$shift == 0, NA_character_, paste0("dl_", state)))]
  list(multi = multi, dcols = dcols, acols = rows$acol, rows = rows[])
}
utils::globalVariables(c("dcol", "acol"))

#' Windowed allele term of the pooled one-homolog rows
#'
#' On chromosome-scale phase sets, switch errors of the phase flatten the oriented haplotype fraction of a region with
#' one homolog, so the summed oriented allele term of a pool penalises the loss and CN-LOH rows (tested at
#' `1 - eps`) hardest on a true loss or CN-LOH. [caller_normal()] therefore replaces, before the pools are scored, the
#' per-row allelic LLR `ar_<row_id>` of every loss and CN-LOH row whose fraction has a window column ([win_col()],
#' e.g. `wal_f980`) by the cell's windowed, orientation-free LLR ([window_allelic_features()]). Where the window
#' column is NA (outside the window scope: chrX unless `win_chrx`, depth-only regions) the row keeps the oriented
#' term, as in the per-cell scores ([score_cells()] `window`); a cell without a unit inside the scope has the value 0
#' (no evidence). The gain rows keep the oriented term, and so do the loss and CN-LOH rows at fractions without a
#' window column (the attenuated fractions of the `normal_att` state set: the pool takes the better row). [pool_scores()]
#' then sums these columns over the members, so the pooled score, the leave-one-out score and the null pools
#' ([pooled_thresholds()]) all use the same rule. [caller_normal()] applies it when the features carry the window
#' columns of these fractions, `win_score` is not `"none"` and the phasing orientation is `chromosome` (or there is no
#' phasing record); block-phased runs keep the oriented term.
#'
#' The windowed term leaves out the subwindows whose votes over all cells share an allelic bias
#' ([window_allelic_features()], `win_bias_max`), which also hides an LOH that more than about 20 % (CN-LOH) to 33 %
#' (loss) of the cells carry on the same population haplotype. Such a high-prevalence shared LOH loses its allele
#' evidence in the pooled loss and CN-LOH rows on those subwindows (a pooled loss keeps its depth term).
#' @param d per-cell rows scored with `keep_rows = TRUE` ([score_cells()]) and the window columns of the features
#' @param states the state set used for scoring
#' @return `d` (a copy) with the replaced `ar_<row_id>` columns; the names of the replaced rows as attribute `rows`
#' @keywords internal
pool_window_rows = function(d, states = caller_states("normal")) {
  d = copy(as.data.table(d))
  ns = as.data.table(states)[state %in% c("loss", "cnloh")]
  ns = ns[win_col(f) %in% names(d) & paste0("ar_", row_id) %in% names(d)]
  for (i in seq_len(nrow(ns))) {
    w = as.numeric(d[[win_col(ns$f[i])]])
    a = paste0("ar_", ns$row_id[i])
    set(d, j = a, value = fifelse(is.na(w), as.numeric(d[[a]]), w))     # NA: outside the window scope, oriented term
  }
  setattr(d, "rows", ns$row_id)
  d[]
}

#' Random pools of cells within groups
#'
#' Shuffles the cells of each group (cell type) and splits them into
#' `round(n / n_pool)` pools of (nearly) equal size; groups with fewer than
#' `ceiling(n_pool / 2)` cells give no pool. Groups are drawn (and listed) in C-locale order of their names, so a
#' seed gives the same pools under any collation.
#' @param cells cell ids
#' @param group group per cell (NULL = one group)
#' @param n_pool target pool size
#' @param seed RNG seed
#' @return data.table pool, cell, group
#' @export
make_pools = function(cells, group = NULL, n_pool = 20, seed = 1) {
  rng = rng_save(); on.exit(rng_restore(rng), add = TRUE)
  set.seed(seed)
  g = if (is.null(group)) rep("all", length(cells)) else as.character(group)
  g[is.na(g)] = "NA"
  out = list()
  for (gg in c_sort(g)) {         # C-locale order: one seeded stream is consumed group by group
    cc = cells[g == gg]
    n = length(cc)
    if (n < ceiling(n_pool / 2)) next
    k = max(1L, round(n / n_pool))
    cc = cc[sample.int(n)]
    out[[gg]] = data.table(pool = paste0(gg, "|pool", rep_len(seq_len(k), n)), cell = cc, group = gg)
  }
  if (!length(out)) return(data.table(pool = character(), cell = character(), group = character()))
  rbindlist(out)
}

#' Chromatin-neighbourhood pools
#'
#' One pool per cell: the cell and its `k - 1` nearest neighbours (Euclidean,
#' [FNN::get.knn()]) in a chromatin embedding ([chromatin_embedding()]). Never
#' build the embedding from copy-number features: pools of cells that share
#' an event would make the pooled null anti-conservative.
#' @param emb cells x components matrix with cell ids as row names
#' @param k pool size (including the centre cell)
#' @return data.table pool, cell, group ("knn"), center
#' @export
knn_pools = function(emb, k = 20) {
  emb = as.matrix(emb)
  if (is.null(rownames(emb))) stop("knn_pools: `emb` needs cell ids as row names")
  n = nrow(emb)
  kk = min(k - 1L, n - 1L)
  if (kk < 1) stop("knn_pools: need at least 2 cells")
  nn = FNN::get.knn(emb, k = kk)$nn.index
  cells = rownames(emb)
  data.table(pool = paste0("knn|", rep(cells, kk + 1L)), cell = c(cells, cells[as.vector(nn)]),
             group = "knn", center = rep(cells, kk + 1L))[order(pool)]
}

# Thresholds of classes without null rows: a class of `d` that has no threshold row with null rows (n_null 0
# everywhere, or no rows: named `event` regions are never null rows) and whose rows' sd_class has thresholds gets a copy
# of every threshold row of that sd_class (folds, strata, sex groups), class set to its own and `borrowed_from` = the
# sd_class; apply_thresholds() matches them on the rows' sd_class. Unchanged (same object) when nothing is borrowed.
borrow_thresholds = function(thr, d) {
  if (!is.data.table(thr)) thr = as.data.table(thr)
  if (is.null(d) || !nrow(thr) || !all(c("class", "sd_class") %in% names(d)) || all(thr$class == "all")) return(thr)
  pairs = unique(data.table(class = as.character(d$class), sd_class = as.character(d$sd_class)))
  has = unique(thr$class[thr$n_null > 0])
  pairs = pairs[!class %in% has & !is.na(sd_class) & sd_class != class & sd_class %in% has]
  if (!nrow(pairs)) return(thr)
  thr = copy(thr)
  if (!"borrowed_from" %in% names(thr)) thr[, borrowed_from := NA_character_]
  add = rbindlist(lapply(seq_len(nrow(pairs)), function(i)
    copy(thr[class == pairs$sd_class[i] & is.na(borrowed_from)])[, `:=`(class = pairs$class[i], borrowed_from = pairs$sd_class[i])]))
  rbind(thr[!class %in% pairs$class], add)
}
utils::globalVariables("borrowed_from")

#' Null thresholds of pooled scores
#'
#' Null pools are built with the same construction as the test pools
#' (`pools_fun`, e.g. random pools within cell type of null cells, or kNN
#' pools of null cells), scored per pool x region, and the type-7 `q`
#' quantile is taken per `by` (class). Random constructions are redrawn
#' (seed + draw) until every class has at least `n_draws` null pool-regions;
#' a deterministic construction (same pools twice, e.g. kNN) is used once.
#' With `cv` one threshold per fold from the null cells of the other folds,
#' plus fold 0 from all null cells; the fold-0 rows and scale do not depend on `cv`. [call_pools()] applies
#' fold 0 only (pools have no fold), so [caller_normal()] computes fold 0 only (`cv = FALSE`). With `loo` the
#' leave-one-out scores (`s_rob`) are computed and can be
#' thresholded, exactly as [call_pools()] scores the test pools.
#' @param d_null null rows scored with `keep_rows = TRUE` (cell, region, class, fold)
#' @param pools_fun function(cells, seed) returning a pools table (pool, cell)
#' @param n_draws minimal null pool-regions per class
#' @param by grouping of the thresholds; with `sexgrp` (autosome / X / Y, [caller_normal()] for males with
#'   `pool_sex_thr`), a group with fewer than `min_region_pools` null pool-regions takes the class threshold
#'   (`pooled_fallback`), and redraws are counted per class
#' @param q null quantile
#' @param cv per-fold thresholds
#' @param states state set used for scoring
#' @param scores pooled scores to threshold
#' @param params [caller_defaults()]; a partial list is completed with the defaults
#' @param max_draws maximal redraws
#' @param loo leave-one-out scores (adds `s_rob` to the default `scores`)
#' @param standardize standardise the pooled best LLR per region ([pool_scale()] of the fold's null pools)
#'   before thresholding; the fold-0 scale is returned as attribute `pool_scale` (pass it to [call_pools()]).
#'   With `params$pool_tail_q > 0` the scale carries the per-region tail factor (`tail_k = params$pool_tail_k`,
#'   `n_eff` = the fold's null cells / `params$n_pool`). With
#'   `params$pool_tail_xfit` (default) the tail is cross-fitted: the fold's null cells are split in two halves
#'   (seeded), pools are built within each half (`n_draws` / 2 and `min_region_pools` / 2 each), each half's
#'   pools are standardised by the other half's scale before the quantile, and the returned scale is the mean of
#'   the two half scales (geometric mean of the tails)
#' @return thresholds table (stratum "all"; `n_null` = null pool-regions); with `standardize`, attribute
#'   `pool_scale`
#' @param min_region_pools with `standardize`, random constructions are redrawn until every region also has
#'   this many null pools (a stable median / MAD per region; fewer pools make the in-sample standardised
#'   threshold anti-conservative)
#' @export
pooled_thresholds = function(d_null, pools_fun, n_draws = 20000, by = "class", q = params$null_q, cv = TRUE,
                             states = caller_states("normal", params), scores = c("s_depth", "s_allelic", "s_comb", if (loo) "s_rob"),
                             params = caller_defaults(), max_draws = 200, loo = FALSE, standardize = FALSE, min_region_pools = 1000) {
  rng = rng_save(); on.exit(rng_restore(rng), add = TRUE)
  params = fill_params(params)                                 # a partial list means the defaults for the rest
  check_params(params, "pooled_thresholds")
  d_null = as.data.table(d_null)
  sn = unique(as.data.table(states)[state != "neutral"]$state)
  keep = unique(c(by, scores, if (standardize) c("region", "class", paste0("cl_", sn), if (loo) paste0("lo_", sn))))
  scale0 = NULL
  folds = if (cv && "fold" %in% names(d_null)) setdiff(sort(unique(d_null$fold[!is.na(d_null$fold)])), 0L) else integer()
  tail_q = params$pool_tail_q %||% caller_defaults()$pool_tail_q
  xfit = standardize && tail_q > 0 && isTRUE(params$pool_tail_xfit %||% TRUE)
  scale_fun = function(A, nc) pool_scale(A, states, tail_q = tail_q, tail_k = params$pool_tail_k %||% 30, n_eff = nc / params$n_pool)
  # running counts of the null pool-regions drawn so far, per class (sex groups fall back) and per region
  cby = setdiff(by, "sexgrp")
  add_n = function(cnt, x, g) {
    n = x[, .N, by = g]
    if (is.null(cnt)) n else rbind(cnt, n)[, .(N = sum(N)), by = g]
  }
  draw = function(tr, cells, seed0, n_draws, min_region_pools) {
    acc = list(); prev = NULL; cnt = NULL; rcnt = NULL
    for (it in seq_len(max_draws)) {
      pl = as.data.table(pools_fun(cells, seed0 + it))
      if (nrow(pl) == 0) break
      sig = paste(pl$pool, pl$cell)
      if (!is.null(prev) && identical(sig, prev)) break
      prev = sig
      ps = pool_scores(tr, pl, states, by = unique(c("region", "class", by)), loo = loo)
      acc[[it]] = ps[, keep, with = FALSE]
      cnt = add_n(cnt, ps, cby)                                   # draws are counted per class (sex groups fall back)
      enough = min(cnt$N) >= n_draws
      if (standardize) {
        rcnt = add_n(rcnt, ps, "region")
        enough = enough && min(rcnt$N) >= min_region_pools
      }
      if (enough) break
    }
    rbindlist(acc)
  }
  out = list()
  for (fo in c(0L, folds)) {
    tr = if (fo == 0L) d_null else d_null[!is.na(fold) & fold != fo]
    cells = unique(tr$cell)
    if (!xfit) {
      A = draw(tr, cells, params$seed + 1000L * fo, n_draws, min_region_pools)
      if (nrow(A) == 0) next
      if (standardize) {
        sca = scale_fun(A, length(cells))
        A = pool_combine(A, sn, loo, sca)
        if (fo == 0L) scale0 = sca
      }
    } else {
      # cross-fitted tail: two disjoint halves of the training null cells, pools built within each half; each
      # half's pools are standardised by the other half's scale (median / MAD / tail), so the tail factor and
      # the threshold quantile never see the same pools. The fold's scale (fold 0: returned for calling) is the
      # average of the two half scales (med, mad: mean; tail: geometric mean).
      set.seed(params$seed + 7919L + fo)
      sh = sample(cells)
      halves = split(sh, rep(1:2, length.out = length(sh)))
      Ah = lapply(1:2, function(h) draw(tr[cell %in% halves[[h]]], halves[[h]], params$seed + 1000L * fo + 500L * h,
                                        ceiling(n_draws / 2), ceiling(min_region_pools / 2)))
      if (min(vapply(Ah, nrow, 1L)) == 0) next
      Sh = lapply(1:2, function(h) scale_fun(Ah[[h]], length(halves[[h]])))
      A = rbind(pool_combine(Ah[[1]], sn, loo, Sh[[2]]), pool_combine(Ah[[2]], sn, loo, Sh[[1]]), fill = TRUE)
      sca = rbind(Sh[[1]], Sh[[2]], fill = TRUE)[, .(n_pools = sum(n_pools), med = mean(med), mad = mean(mad),
                                                     u_tail = mean(u_tail), tail = exp(mean(log(tail)))), by = .(region, class)]
      if (fo == 0L) scale0 = sca
    }
    for (s in scores) {
      r = A[, .(thr = q7(get(s), q), n_null = .N), by = by]
      r[, pooled_fallback := FALSE]
      if ("sexgrp" %in% by) {                                   # sex-chromosome groups: class threshold below min_region_pools
        coarse = setdiff(by, "sexgrp")
        rc = A[, .(thr_c = q7(get(s), q)), by = coarse]
        k = match(group_key(r, coarse), group_key(rc, coarse))
        few = r$n_null < min_region_pools
        r[few, `:=`(thr = rc$thr_c[k[few]], pooled_fallback = TRUE)]
      }
      r[, `:=`(score = s, fold = fo)]
      out[[length(out) + 1]] = r
    }
  }
  res = rbindlist(out)
  if (!nrow(res)) {
    # no null pool in any fold (too few null cells for the construction, e.g. random pools need ceiling(n_pool / 2)
    # cells of one cell type, in each half with pool_tail_xfit): an empty thresholds table
    res = data.table(thr = numeric(), n_null = integer(), pooled_fallback = logical(), score = character(), fold = integer())
    for (b in by) set(res, j = b, value = character())
  }
  if (!"class" %in% by) res[, class := "all"]
  if (!"stratum" %in% by) res[, stratum := "all"]
  res[, `:=`(q = q, n_null = as.integer(n_null), fold = as.integer(fold))]
  setcolorder(res, c("score", "class", "stratum", "fold", "q", "thr", "n_null", "pooled_fallback"))
  if (standardize) setattr(res, "pool_scale", scale0)
  res[]
}

#' Pooled calls
#'
#' Scores the pools ([pool_scores()] per pool x region), applies the fold-0
#' pooled thresholds per class and returns the policy's pool-level rows (`called = score > max(thr, 0)`, as
#' [apply_thresholds()]). With
#' `loo` the pools are scored as [pool_scores()] describes; use
#' `score = "s_rob"` (thresholded by [pooled_thresholds()] with `loo = TRUE`) so
#' a call must survive dropping its most influential cell.
#' @param d rows scored with `keep_rows = TRUE`
#' @param pools pools table (pool, cell)
#' @param thr [pooled_thresholds()] output
#' @param policy [call_policy()]
#' @param states state set used for scoring
#' @param regions optional regions table (coordinates)
#' @param score pooled score
#' @param loo leave-one-out scores (needed for `score = "s_rob"`)
#' @param scale NULL or the [pool_scale()] table the thresholds were computed with (attribute `pool_scale` of
#'   [pooled_thresholds()] with `standardize = TRUE`). A region of a class without null pools (named `event`
#'   regions) is standardised with the class medians of its `sd_class` when `thr` has borrowed rows
#' @return calls table (`level = "pool"`, `cell` = pool id) plus `n` (cells in the pool), `s_comb` and,
#'   with `loo`, `s_loo`; with `scale`, `s_comb_llr` (unstandardised best LLR)
#' @export
call_pools = function(d, pools, thr, policy = call_policy("normal"), states = caller_states("normal"), regions = NULL, score = "s_comb",
                      loo = score %in% c("s_rob", "s_loo"), scale = NULL) {
  d = as.data.table(d)
  if ("eligible" %in% names(d)) d = d[eligible %in% TRUE]
  # borrowed thresholds (a class without null pools, borrow_thresholds()) are matched on the rows' sd_class
  brw = "borrowed_from" %in% names(thr) && any(!is.na(thr$borrowed_from)) && "sd_class" %in% names(d)
  ps = pool_scores(d, pools, states, by = c("region", "class", if (brw) "sd_class"), loo = loo, scale = scale)
  if ("sexgrp" %in% names(thr) && !all(is.na(thr$sexgrp))) {
    # the rows' chromosome (a named event has none in its name)
    ch = if ("chrom" %in% names(d)) d$chrom[match(ps$region, d$region)] else region_chrom(ps$region, ps$class)
    ps[, sexgrp := sex_group(ch)]
  }
  ps = apply_thresholds(ps, thr, score)
  pol = as.data.table(policy)[level == "pool"]
  sc = sub("^s_", "state_", score)
  keep = paste(ps$class, ps[[sc]]) %in% paste(pol$class, pol$state)
  x = data.table(cell = as.character(ps$pool[keep]), region = ps$region[keep], class = ps$class[keep], state = ps[[sc]][keep],
                 score = ps[[score]][keep], thr = ps[[paste0("thr_", score)]][keep], n = ps$n[keep], s_comb = ps$s_comb[keep])
  if (loo) x[, s_loo := ps$s_loo[keep]]
  if (!is.null(scale)) x[, s_comb_llr := ps$s_comb_llr[keep]]
  if ("chrom" %in% names(d)) x[, chrom := d$chrom[match(region, d$region)]]
  x = add_coords(x, regions)
  x[, called := !is.na(score) & !is.na(thr) & above_thr(score, thr)]
  x[, `:=`(level = "pool", source = "cell")]
  x[, reportable := policy_reportable(x, pol)]
  setcolorder(x, c("cell", "region", "class", "chrom", "start", "end", "state", "score", "thr", "called", "level", "source", "reportable"))
  check_calls(x)
  x[]
}

# ---- normal-tissue caller ------------------------------------------------------------------------------

#' Normal-tissue copy-number caller
#'
#' 1. null cells: the features' `null_cell` column, or [select_null_cells()]
#'    (`null_cells = "auto"` selects when the column is missing, all NA or all
#'    TRUE), never `multiplets`; 2. Student-t depth null per class x stratum
#'    and allelic rho on the null arm rows; 3. [score_cells()] with the normal-mode
#'    state set (`params$states_normal`, [normal_state_set()]); 4. fold-CV budget thresholds ([budget_thresholds()]); 5.
#'    per-cell calls by [call_policy()]; 6. pools within cell type
#'    ([make_pools()]) and, with an `embedding`, kNN pools ([knn_pools()]),
#'    pooled null thresholds ([pooled_thresholds()]) and pooled calls; 7.
#'    events ([consolidate_calls()] with `min_overlap = params$event_min_overlap`: per cell or pool, chromosome and
#'    state, a called region nested in a larger one, or overlapping it by at least half of its own length by default,
#'    is part of the larger one's event, which keeps the larger call's extent and scores). Rows with
#'    `eligible = FALSE` are dropped first.
#'
#' Calibration policy (defaults): null cells are selected on autosomal rows
#' and null rows are autosomal ([select_null_cells()] `chroms`, `null_chroms`);
#' per-cell chromosome gains need depth support and lose to a stronger nested
#' loss / CN-LOH ([resolve_nested()], `resolve_gains`; opt-in `gain_gate = "z"` gates on a null quantile of z
#' instead of the sign of the gain depth LLR), and on chromosome-scale phasing the per-cell gains of chromosomes,
#' arms, 50 Mb and 20 Mb tiles are then decided by the window gain rule (`gain_rule = "auto"`, below); pooled state
#' scores are
#' standardised per region by the median / MAD of the null pools of the same
#' construction ([pool_scale()], `pool_standardize`), and a pooled call must
#' survive dropping its most influential cell (`pool_loo`: pools are called on
#' `s_rob`, thresholded on null pools of the same statistic); chrX pools are
#' not reportable in females ([call_policy()] `sex`).
#'
#' Pools on chromosome-scale phase sets (the features carry the windowed allele term, `win_score` is not `"none"`,
#' phasing orientation `chromosome` or no phasing record): the allele term of the pooled loss and CN-LOH rows at
#' `1 - eps` is the members' windowed, orientation-free LLR ([pool_window_rows()]; test pools, leave-one-out scores
#' and null pools alike; the oriented term where the window column is NA, e.g. chrX); the gain rows keep the oriented
#' term. The orientation is run-level, so in a mixed run the block-phased chromosomes take the windowed term too.
#' Block-phased runs keep the oriented term. Per-cell scores, thresholds and calls do not depend on it; pooled gain
#' calls can, through the region scales and pooled thresholds, which are fitted on the null pools' best state.
#'
#' Opt-in calibrations: `params$calib = "votes"` keys the per-cell thresholds on class x stratum x vote stratum
#' (`hstratum`, bins of n_hap of the null rows, [vote_bins()]); `params$calib_rho = "chrom"` scores the allele
#' channel with a per-chromosome rho shrunk to the global ([rho_by_chrom()]). `params$pool_tail_q > 0` (the
#' default) adds a per-region tail factor to the pooled region scale ([pool_scale()]), cross-fitted with
#' `params$pool_tail_xfit` ([pooled_thresholds()]). Named `event` regions (no null rows) borrow the per-cell
#' thresholds of their `sd_class` ([budget_thresholds()]); their pools are called only with `params$pool_events`
#' (experimental, off by default: [caller_defaults()]). Removed options stop with
#' an error: `calib` "region" / "region_votes" / "votes_cont", `calib_rho` "cell" / "chrom_cell".
#'
#' State set (`params$states_normal`, [caller_defaults()]): `"normal"` (default), `"normal_att"` (opt-in: loss and
#' CN-LOH rows over `params$f_att_normal`, for merged chromosome-scale phase sets whose switch errors attenuate the
#' allelic imbalance of real events) or `"auto"` (`normal_att` when `phasing` says the regime is `chromosome`). The
#' one set is used everywhere the run scores states: the null-cell selection (unless `select_args` has `states`),
#' the per-cell scores and thresholds, the pooled scores, scales and thresholds, and the named events (which borrow
#' thresholds computed under the same set). With a set other than `normal` the scores and the per-cell calls carry
#' `f_state`, the best-fitting fraction of the called state's allelic rows. The run notes name the set and why.
#' The windowed allele term (`params$win_score`) applies to the allelic rows whose fraction has a window column
#' (`1 - eps`, always in the `normal_att` grid), so under `normal_att` the 0.98 loss / CN-LOH rows take the better of
#' the oriented and the windowed LLR and the attenuated rows stay oriented; `f_state` is taken after that substitution.
#'
#' Labels of LOH rows (`loh_label`): with `"score"` (the rule of earlier versions) a called LOH row takes the label of
#' its best-scoring state. Loss (1:0) and CN-LOH (2:0) share their allelic rows, so loss vs CN-LOH is decided by the
#' sign of the loss depth term, and the normal state set has no allele-specific gain: complete LOH with clearly raised
#' depth (3:0 and more) is labelled CN-LOH. With `"z"` (the default) the called per-cell loss / CN-LOH rows that carry
#' allele votes are relabelled after [resolve_nested()] by their depth z against the depth null of their class x stratum
#' ([resolve_loh_label()]: `gain` above the larger of the gain midpoint and the `loh_label_q` null quantile, `loss`
#' below the smaller of the loss midpoint and the lower null quantile, else `cnloh`). No call is added or removed and
#' scores, thresholds, `called` and `reportable` stay as they are; pools keep their labels (the step is per cell).
#' About `1 - loh_label_q` of true CN-LOH rows with null depth are labelled gain (and as many loss), so the default
#' `loh_label_q = 0.80` trades labels of null-depth CN-LOH rows for the labels of real 3:0 gains and losses with a weak
#' depth contrast (benchmarked on real data); a true loss whose z is not beyond the lower bound (a noisy cell, a weak
#' depth contrast) is labelled CN-LOH. The depth of a cell is relative to its own total, i.e. to its mean copy number,
#' which is near one copy in a cell that lost one copy of many chromosomes; with `loh_label_centre = "balanced"` (the
#' default) the labels of cells with more than 5 LOH arms are relative to the depth of the cell's balanced arms
#' ([balanced_centre()]; cells without a plausible centre keep the total). This needs the windowed allele term
#' (`wal_f<fff>`, chromosome-scale phasing): without it (block-phased input) no cell is re-centred and a run note says
#' so. Only the labels of LOH rows, and what follows from them, use this centre: scores, thresholds and the gain calls
#' stay relative to the total, and a run note counts the reportable gains of the re-centred cells that do not lie above
#' their balanced arms.
#' The calls then carry `label_z_dn`, `label_z_up` (the bounds used) and `config`, the nominal copy-number
#' configuration of the label of each called per-cell row: `1:0` loss, `2:0` cnloh, `3:0` a gain relabelled from an
#' LOH row (complete LOH with raised depth: three or more copies of one haplotype), and for other gains the gain row
#' with the better allelic fit (`2:1` or `3:1`). The events carry the `config` of their top region.
#' Each row is labelled on its own z, so the nested rows of one cell and chromosome can disagree (a 20 Mb tile labelled
#' gain under a chromosome-wide CN-LOH); as the last label step, the called rows of the LOH family (loss 1:0, CN-LOH
#' 2:0, gain 3:0) nested in a larger called, reportable LOH-family row of the cell take its label and configuration
#' ([inherit_loh_label()]), except an arm / 50 Mb row whose own loss / gain label is decisive (z beyond the 0.99 null
#' quantile); a run note counts the inherited labels.
#'
#' Order of the per-cell steps (each step only with its option): [resolve_nested()], the window gain rule
#' ([resolve_window_gain()]), the LOH labels ([resolve_loh_label()]), the extent of the chromosome window gains
#' ([window_gain_extent()]: after the LOH labels, so that an arm labelled gain by its z counts as carrying the gain),
#' the configurations (`label_config()`) and the label inheritance ([inherit_loh_label()]). The inheritance changes
#' no `reportable` flag and its parents must be reportable, so a chromosome gain reported at arm level passes no label
#' on and the inheritance cannot undo the extent rule; the extent rule changes no label. In the cells re-centred by
#' `loh_label_centre` the extent rule reads the labels relative to the total, as the gains are, so the centre changes no
#' `reportable` flag either. The extent rule and the
#' inheritance decide per cell x chromosome on sorted rows, so their result does not depend on the row order.
#'
#' Per-cell gains (`gain_rule`): with the score rule (`"score"`, the rule of earlier versions) a per-cell gain is a row
#' whose best-scoring state is gain and whose combined score passes its threshold; on chromosome-scale phasing the
#' oriented allele term of a large gain is pulled towards 0.5 by switch errors of the population phase and vetoes it,
#' and only chromosome gains are reportable per cell. With the window rule and gain window columns in the features
#' (`wag_f<fff>`: [cell_features()] with `params$win_f_gain`, by default `c(0.667, 0.75, 0.8)`, i.e. 2/3, 3/4, 4/5,
#' computed with the windowed allele term on chromosome-scale phasing) the per-cell gains of chromosomes, arms,
#' 50 Mb and 20 Mb tiles (autosomal, allele channel) are
#' decided after [resolve_nested()] by [resolve_window_gain()]: a gain when z exceeds the larger of the gain midpoint
#' and the `gain_window_q` quantile of the depth null and the windowed gain LLR exceeds `gain_window_min`. A second
#' tier confirms whole-chromosome gains that the combined score calls: a chromosome row called as a gain by the score
#' rule (the oriented allele term) whose z passes the same depth condition and whose windowed gain LLR exceeds
#' `gain_window_min2` (default 3) is also a reportable gain (`resolved` `"score gain, window support"`). On small
#' chromosomes with a correct population phase the windowed LLR of a 2:1 gain stays below `gain_window_min` while the
#' oriented term calls it clearly; score-called chromosome gains that are artefacts of the oriented term rarely have
#' even this weak orientation-free support. Arms and tiles have no second tier. Passing
#' rows are called, reportable gains (also rows whose best state was neutral, loss or CN-LOH); called gains in scope
#' that pass neither tier are no longer reportable. A chromosome window gain with exactly one passing arm, whose other arm
#' shows no gain, is reported at the arm's extent ([window_gain_extent()]: the chromosome row stays called,
#' not reportable; the run note counts them), and so is, with `gain_at_arm = TRUE`, a second-tier gain that one arm
#' carries without passing. Scores, thresholds, null cells and pools are not changed; chrX,
#' depth-only rows and named events keep the score rule. The calls then carry `wg`, `wg_f`, `gate_z`, `gate_thr` and
#' `config` (as with `loh_label = "z"`; a window gain is `3:0` when its LOH window term is above `win_min`, else the
#' configuration of the best gain fraction), the scores `wg`, `wg_f` and `window_gain` (the rule's verdict, NA out of
#' scope), `null_fit$gain_rule` records the rule and a run note counts the window gains by class and the score-based
#' gains it switched off. The rule needs chromosome-scale phasing, and its recall is limited by the per-cell depth
#' noise. `gain_rule = "auto"` (the default) applies the window rule when the features carry gain window columns
#' computed on chromosome-scale orientation (`phasing` `orientation` `"chromosome"`, else the features' `orient`
#' labels `"anchored"`; the condition under which `params$win_allelic = "auto"` computes the windowed term; without
#' either record the columns suffice) and the score rule otherwise (block phasing, also with `win_allelic = TRUE`
#' forced there, where the 1 Mb x phase-set units hold one or two molecules and the windowed term has little power;
#' `win_allelic = FALSE`, features built with `win_f_gain` empty or by an earlier version), without a warning; a run note says which rule ran and why, and `null_fit$resolved_gain_rule`
#' records `requested` ("auto"), the resolved `rule` and the `reason` (`null_fit$gain_rule` is there only when the
#' window rule ran). `"window"` asked for explicitly falls back to the score rule with a run note and a warning.
#'
#' Results of earlier versions: `loh_label = "score"`, `gain_rule = "score"` and features built with
#' `params$win_f_gain = numeric()` (yaml: `loh_label: "score"` and `gain_rule: "score"` in the `normal:` block,
#' `win_f_gain: []`) give the calls, events, thresholds, null cells and scores of the version before these defaults.
#'
#' The rows are sorted by cell and region name (an order that does not depend on the locale) before anything is drawn, so
#' the result does not depend on the order of the cells or rows of `feat`; the cells, scores and per-cell calls are
#' returned in the order of `feat`, the events in that of the cell names. It does depend on the seed (`params$seed`: folds, pools, null simulations).
#' @param feat features long table (`vignette("lasco-outputs", package = "lasco")`)
#' @param params [caller_defaults()]; a partial list is completed with the defaults (keys it lacks take their default);
#'   `haploid_model = "auto"` (the default) uses the one-copy model when the features carry one-copy rows (`ploidy` 1)
#' @param cell_meta optional table `cell` (+ `cell_type`) overriding the features' cell types; cells it gives no type
#'   (absent, or NA there) keep the features' cell type
#' @param multiplets cells flagged as multiplets (never null cells, never pooled)
#' @param regions regions table (default [regions_from_features()])
#' @param embedding optional chromatin embedding (cells x components, row names = cells) for kNN pools
#' @param null_cells "auto", "features" or "select"
#' @param depth_model "t" or "gauss"
#' @param n_draws null pool-regions per class for the pooled thresholds
#' @param pool_classes region classes that are pooled
#' @param select_args extra arguments for [select_null_cells()]
#' @param sex "female", "male" (case-insensitive, or "F" / "M"; any other value stops) or NULL (inferred: female when
#'   chrX rows carry allele votes); sets the chrX rule of [call_policy()]
#' @param resolve_gains apply [resolve_nested()] to the per-cell calls
#' @param gain_min_dl `min_dl_gain` of [resolve_nested()] (`gain_gate = "dl"`)
#' @param gain_gate depth gate of the per-cell gains, `gate` of [resolve_nested()]: `"dl"` (default: gain depth
#'   LLR above `gain_min_dl`, i.e. z above the midpoint of neutral and the gain shift) or `"z"` (opt-in: z also
#'   above the `gain_gate_q` quantile of the depth null of the row's class x stratum. About `1 - gain_gate_q` of
#'   all null-depth rows pass; among rows already called as gains with weak allelic support, and on female chrX,
#'   up to about two to three times that in simulation. Not benchmarked on real data as a default)
#' @param gain_gate_q null quantile of the `"z"` gain gate (0.95)
#' @param pool_loo call pools on the leave-one-out robust score `s_rob` ([pool_scores()])
#' @param pool_standardize standardise the pooled best LLR per region ([pool_scale()] of the null pools of the
#'   same construction) before the per-class pooled thresholds
#' @param null_chroms chromosomes whose rows can be null rows (default the autosomes, the chromosomes
#'   [select_null_cells()] checks); NULL = every `null_region`
#' @param phasing the features' phasing record (`features$phasing` of [cell_features()], named `detected`,
#'   `orientation`; [call_scn()] passes it) or NULL; used by `params$states_normal = "auto"` only
#' @param loh_label labels of the called per-cell LOH rows: `"z"` (default: relabelled by depth z,
#'   [resolve_loh_label()], and nested rows take the label of the larger LOH row they lie in, [inherit_loh_label()];
#'   see Details) or `"score"` (the best-scoring state, the rule of earlier versions)
#' @param loh_label_q null quantile of the depth bounds of `loh_label = "z"` (0.80: about 20 % of true CN-LOH rows
#'   with null depth are labelled gain or loss by depth)
#' @param gain_rule per-cell gains: `"auto"` (default: `"window"` when the features carry the gain window columns,
#'   else `"score"`, with a run note), `"window"` (depth and the windowed gain LLR, [resolve_window_gain()], with the
#'   arm extent of chromosome gains, [window_gain_extent()]; falls back to `"score"` with a warning without the
#'   columns) or `"score"` (the combined score, chromosome gains reportable: the rule of earlier versions); see Details
#' @param gain_window_q null quantile of the depth condition of `gain_rule = "window"` (0.99)
#' @param gain_window_min threshold of the windowed gain LLR of `gain_rule = "window"` (15)
#' @param gain_window_min2 threshold of the windowed gain LLR of the second tier of the window rule (3): chromosome
#'   gains called by the combined score that pass the depth condition need only this weak orientation-free support,
#'   which artefacts of the oriented allele term mostly lack ([resolve_window_gain()]). A lower value recovers more
#'   small 2:1 chromosome gains when the population phase is right and admits more score-called gains without
#'   orientation-free support (the null windowed LLR of such rows exceeds 3 about four times as often as 5); 5 is the
#'   stricter setting. `gain_window_min` or more, or `Inf`, switches the tier off
#' @param gain_at_arm report a second-tier chromosome gain that one arm carries at that arm ([window_gain_extent()];
#'   default `TRUE`). `FALSE` leaves it a gain of the whole chromosome, as in lasco 0.2.2; the second tier itself and
#'   the extent of the gains with a passing arm do not depend on it
#' @param loh_label_centre the depth that `loh_label = "z"` takes as two copies: `"balanced"` (default: in cells with
#'   many LOH arms the median depth of the balanced arms, [balanced_centre()]; needs the windowed allele term) or
#'   `"total"` (the depth relative to the cell's total in every cell, the rule of lasco 0.3.0)
#' @return `lasco` (mode normal) with `scores`, `thresholds` (column `level`:
#'   cell (folds 0 to `n_folds`), pool_type, pool_knn (fold 0 only)), `calls` (cell and pool level; `resolved`
#'   for gains changed by [resolve_nested()]; with `gain_gate = "z"` also its `gate_z`, `gate_thr`; with
#'   `loh_label = "z"` (default) also `label_z_dn`, `label_z_up`, `config`, and `resolved` of the relabelled rows; when
#'   the window gain rule ran also `wg`, `wg_f`, `gate_z`, `gate_thr`, `config`), `events`
#'   (with `loh_label = "z"` or the window gain rule also `config`),
#'   `pools`, `null_fit = list(tpar, rho, null_cells, selection, state_set, pool_scale, sex,
#'   vote_bins, rho_chrom)` (`vote_bins`: the [vote_bins()] table with `params$calib = "votes"`; `rho_chrom`: the
#'   [rho_by_chrom()] table with `params$calib_rho = "chrom"`; with `loh_label = "z"` also
#'   `loh_label = list(rule, q)`, and with `loh_label_centre = "balanced"` and the windowed allele term
#'   `loh_label_centre`, the [balanced_centre()] list, and the cells table `depth_offset` and `label_recentred`; with
#'   the window gain rule applied also `gain_rule = list(rule, q, w, f, gain_gate, w2)`;
#'   with `gain_rule = "auto"` also `resolved_gain_rule = list(requested, rule, reason)`)
#' @export
caller_normal = function(feat, params = caller_defaults(), cell_meta = NULL, multiplets = NULL, regions = NULL, embedding = NULL,
                         null_cells = c("auto", "features", "select"), depth_model = c("t", "gauss"), n_draws = 20000,
                         pool_classes = c("chrom", "arm", "50Mb", "20Mb", "10Mb", "5Mb", "event"), select_args = list(),
                         sex = NULL, resolve_gains = TRUE, gain_min_dl = 0, gain_gate = "dl", gain_gate_q = 0.95,
                         pool_loo = TRUE, pool_standardize = TRUE, null_chroms = paste0("chr", 1:22), phasing = NULL,
                         loh_label = "z", loh_label_q = 0.80, gain_rule = "auto", gain_window_q = 0.99,
                         gain_window_min = 15, gain_window_min2 = 3, gain_at_arm = TRUE, loh_label_centre = "balanced") {
  rng = rng_save(); on.exit(rng_restore(rng), add = TRUE)
  params = fill_params(params)                                 # a partial list means the defaults for the rest
  check_params(params, "caller_normal")
  # haploid_model "auto": the one-copy model when the features carry one-copy rows (`ploidy` 1: cell_features() builds
  # them for a male sample by default); the value used is the run's params$haploid_model
  hap_auto = identical(params$haploid_model, "auto")
  if (hap_auto)
    params$haploid_model = any(feat[["ploidy"]] %in% 1) || (!is.null(regions) && any(regions[["ploidy"]] %in% 1))
  null_cells = match.arg(null_cells); depth_model = match.arg(depth_model)
  sex = check_sex(sex, "caller_normal")
  # as in call_scn() (which resolves "auto" before this call): the default model cannot be used on these features
  if (hap_auto && !params$haploid_model && identical(sex, "male") && any(feat[["chrom"]] %in% "chrX"))
    warning(paste("caller_normal: the features of this male sample have no one-copy rows (built by lasco 0.2.2 or earlier, or",
                  "with haploid_model FALSE), so chrX is scored with the two-copy model, not with the default one-copy model:",
                  "recompute the features (cell_features()) to use it, or set params$haploid_model FALSE"), call. = FALSE)
  if (!identical(length(gain_gate), 1L) || !gain_gate %in% c("dl", "z"))
    stop("caller_normal: gain_gate must be 'dl' or 'z', not '", paste(gain_gate, collapse = ", "), "'", call. = FALSE)
  if (gain_gate == "z" && (!is.numeric(gain_gate_q) || length(gain_gate_q) != 1 || is.na(gain_gate_q) || gain_gate_q <= 0 || gain_gate_q >= 1))
    stop("caller_normal: gain_gate_q must be one number in (0, 1)", call. = FALSE)
  if (!identical(length(loh_label), 1L) || !loh_label %in% c("score", "z"))
    stop("caller_normal: loh_label must be 'score' or 'z', not '", paste(loh_label, collapse = ", "), "'", call. = FALSE)
  if (loh_label == "z" && (!is.numeric(loh_label_q) || length(loh_label_q) != 1 || is.na(loh_label_q) || loh_label_q <= 0 || loh_label_q >= 1))
    stop("caller_normal: loh_label_q must be one number in (0, 1)", call. = FALSE)
  if (!identical(length(gain_rule), 1L) || !gain_rule %in% c("auto", "score", "window"))
    stop("caller_normal: gain_rule must be 'auto', 'score' or 'window', not '", paste(gain_rule, collapse = ", "), "'", call. = FALSE)
  if (gain_rule != "score" && (!is.numeric(gain_window_q) || length(gain_window_q) != 1 || is.na(gain_window_q) ||
                               gain_window_q <= 0 || gain_window_q >= 1))
    stop("caller_normal: gain_window_q must be one number in (0, 1)", call. = FALSE)
  if (gain_rule != "score" && (!is.numeric(gain_window_min) || length(gain_window_min) != 1 || !is.finite(gain_window_min) ||
                               gain_window_min < 0))
    stop("caller_normal: gain_window_min must be one number >= 0", call. = FALSE)
  if (gain_rule != "score" && (!is.numeric(gain_window_min2) || length(gain_window_min2) != 1 || is.na(gain_window_min2) ||
                               gain_window_min2 < 0))
    stop("caller_normal: gain_window_min2 must be one number >= 0 (Inf: no second tier)", call. = FALSE)
  if (gain_rule != "score" && (!is.logical(gain_at_arm) || length(gain_at_arm) != 1 || is.na(gain_at_arm)))
    stop("caller_normal: gain_at_arm must be TRUE or FALSE", call. = FALSE)
  if (loh_label == "z" && (!identical(length(loh_label_centre), 1L) || !loh_label_centre %in% c("balanced", "total")))
    stop("caller_normal: loh_label_centre must be 'balanced' or 'total', not '", paste(loh_label_centre, collapse = ", "), "'",
         call. = FALSE)
  # state set (params$states_normal): validated before any work; "auto" needs to know whether there are votes
  ss = normal_state_set(params, phasing, votes = any(as.data.table(feat)$n_hap > 0, na.rm = TRUE))
  states = caller_states(ss$set, params)
  d = copy(as.data.table(feat))
  need = c("cell", "region", "class", "stratum", "z", "sd_null", "nA", "n_hap")
  miss = setdiff(need, names(d))
  if (length(miss)) stop("caller_normal: features lack ", paste(miss, collapse = ", "))
  d[, cell := as.character(cell)]
  # factor columns (e.g. a features table read with stringsAsFactors) as character, as the schema has them
  for (cn in intersect(c("region", "class", "sd_class", "chrom", "stratum"), names(d)))
    if (is.factor(d[[cn]])) set(d, j = cn, value = as.character(d[[cn]]))
  # rows sorted by cell and region: the seeded steps draw by position (the result's tables are put back in the order given)
  i_ = row_order(d, c("cell", "region"))
  given = if (is.null(i_)) NULL else d[, .(cell, region)]
  if (!is.null(i_)) d = d[i_]
  if (!"sd_class" %in% names(d)) d[, sd_class := class]
  if (!"null_region" %in% names(d)) d[, null_region := TRUE]
  if (!"eligible" %in% names(d)) d[, eligible := TRUE]
  if (!"chrom" %in% names(d)) d[, chrom := region_chrom(region, class)]
  if (!is.null(cell_meta) && "cell_type" %in% names(cell_meta)) {
    # cell_meta overrides the features' cell types; a cell it has no type for (absent or NA there) keeps the features'
    ctm = as.character(cell_meta$cell_type)[match(d$cell, as.character(cell_meta$cell))]
    d[, cell_type := if ("cell_type" %in% names(d)) fcoalesce(ctm, as.character(cell_type)) else ctm]
  }
  if (!"cell_type" %in% names(d)) d[, cell_type := "all"]
  if (!"fold" %in% names(d) || anyNA(d$fold)) d[, fold := assign_folds(cell, params$n_folds, params$seed, if ("origin" %in% names(d)) origin else NULL)]
  d = d[eligible %in% TRUE]                              # ineligible regions are not scored (see the regions table)
  multiplets = intersect(as.character(multiplets), d$cell)
  if (is.null(regions)) regions = regions_from_features(d, params)
  if (!"allelic_ok" %in% names(d) && "allelic_ok" %in% names(regions)) {   # depth-only regions (male chrX / chrY)
    ao = as.logical(regions$allelic_ok)[match(d$region, regions$region)]
    if (any(ao %in% FALSE)) d[, allelic_ok := !(ao %in% FALSE)]
  }
  if (isTRUE(params$haploid_model) && !"ploidy" %in% names(d) && "ploidy" %in% names(regions))   # one-copy regions
    d[, ploidy := as.integer(regions$ploidy)[match(region, regions$region)]]
  hap = isTRUE(params$haploid_model) && "ploidy" %in% names(d) && any(d$ploidy %in% 1)
  if (hap) {
    # one-copy rows have no allele channel: marked depth-only (region_set() already does so for male chrX / chrY; this
    # covers regions or features from elsewhere), so the per-cell label steps of normal mode (resolve_loh_label(),
    # label_config(), inherit_loh_label()) and the window gain rule, which work on the allele channel only, leave their
    # one-copy loss / gain labels and calls as scored
    if (!"allelic_ok" %in% names(d)) d[, allelic_ok := TRUE]
    d[ploidy %in% 1, allelic_ok := FALSE]
  }
  # 1. null cells
  nc_col = if ("null_cell" %in% names(d)) d$null_cell else NULL
  use_sel = null_cells == "select" || (null_cells == "auto" && (is.null(nc_col) || all(is.na(nc_col)) || all(nc_col %in% TRUE)))
  sel = NULL
  if (use_sel) {
    sa = c(list(feat_long = d, params = params, exclude = multiplets, depth_model = depth_model), select_args)
    if (!"states" %in% names(sa)) sa$states = states          # the null cells are selected under the run's state set
    if (!"chroms" %in% names(sa) && !is.null(null_chroms)) sa$chroms = null_chroms
    sel = do.call(select_null_cells, sa)
    d[, null_cell := cell %in% sel$null_cells]
  } else {
    if (is.null(nc_col)) stop("caller_normal: null_cells = 'features' but no null_cell column")
    d[, null_cell := !is.na(null_cell) & null_cell & !cell %in% multiplets]
  }
  d[, is_null := null_cell & !is.na(null_region) & null_region & !is.na(eligible) & eligible]
  if (!is.null(null_chroms)) d[!chrom %in% null_chroms, is_null := FALSE]      # null rows only where the null cells were checked
  if (!any(d$is_null)) {
    # no null row: nothing to fit the null on (the later fits would fail with a misleading message)
    n_cells = uniqueN(d$cell); n_nc = uniqueN(d$cell[d$null_cell])
    nm = if (!use_sel && !is.null(nc_col)) uniqueN(d$cell[nc_col %in% TRUE & d$cell %in% multiplets]) else 0L
    stop(sprintf(paste("caller_normal: no null rows to fit the null on: %d of %d cells are null cells (%s)%s, with %d null rows",
                       "(rows of null regions on null_chroms). %s"),
                 n_nc, n_cells,
                 if (use_sel) "selected by select_null_cells()" else
                   "the features' null_cell column: the `flat` column of cell_meta or the given null cells",
                 if (nm) sprintf("; %d flagged cells are multiplets", nm) else "", sum(d$is_null),
                 if (use_sel) "Check the features of the cells (sd_null, depth strata) and the select_args." else
                   paste("Flag copy-number-normal cells as null cells (cells of the data: barcodes match after a trailing -1",
                         "is removed), or select them from the data with null_cells = \"select\".")), call. = FALSE)
  }
  # 2. null fits
  calib = params[["calib"]] %||% "class"                      # [[ ]]: `$` would partially match calib_rho
  if (!identical(length(calib), 1L) || !calib %in% c("class", "votes"))
    stop("caller_normal: params$calib must be 'class' or 'votes', not '", paste(calib, collapse = ", "), "'",
         call. = FALSE)
  calib_rho = params$calib_rho %||% "global"
  if (!identical(length(calib_rho), 1L) || !calib_rho %in% c("global", "chrom"))
    stop("caller_normal: params$calib_rho must be 'global' or 'chrom', not '", paste(calib_rho, collapse = ", "), "'",
         call. = FALSE)
  pool_events = params$pool_events %||% FALSE
  if (!is.logical(pool_events) || length(pool_events) != 1L || is.na(pool_events))
    stop("caller_normal: params$pool_events must be TRUE or FALSE, not '", paste(format(pool_events), collapse = ", "), "'",
         call. = FALSE)
  vbins = NULL
  if (calib == "votes") {                                      # thresholds per class x stratum x vote stratum
    vbins = vote_bins(d, params$vote_bins %||% 4, params$min_null_rows, null = d$is_null, params = params)
    d[, hstratum := assign_hstratum(d, vbins)]
  }
  tpar = if (depth_model == "t") complete_tpar(d, fit_depth_null(d[is_null == TRUE])) else NULL
  arm = d$is_null & d$class == "arm"
  rho = if (any(arm & d$n_hap > 0, na.rm = TRUE)) fit_allelic_null(d$nA[arm], d$n_hap[arm]) else fit_allelic_null(d$nA[d$is_null], d$n_hap[d$is_null])
  rho_tab = NULL; rho_sc = rho
  novotes_note = NULL
  if (is.na(rho)) {
    # no null row has an allele vote: without any vote at all (an unphased extraction, a VCF without phase sets, no
    # allele layer) every allelic term is 0 and the calls are depth-only; votes elsewhere but not on the null rows
    # cannot be scored without a rho
    if (any(d$n_hap > 0, na.rm = TRUE))
      stop("caller_normal: the null rows have no allele votes, so the allelic overdispersion (rho) cannot be fitted",
           call. = FALSE)
    novotes_note = "no allele votes (unphased extraction or no phase sets?): the calls are depth-only"
    warning("caller_normal: ", novotes_note, call. = FALSE)
  }
  if (calib_rho == "chrom" && is.null(novotes_note)) {                                  # per-chromosome rho, shrunk to the global
    rho_tab = rho_by_chrom(d, rho, params$rho_chrom_k %||% 100, null = d$is_null, params = params)
    rho_sc = rho_rows(d, rho_tab, rho)
  }
  hzs = NULL
  if (hap && isTRUE(params$haploid_scale %||% TRUE)) {        # one-copy rows: null spread relative to the autosomes
    hzs = haploid_z_scale(d, params)
    k = hzs$scale[match(paste(sex_group(d$chrom), d$sd_class), paste(hzs$sexgrp, hzs$sd_class))]
    d[, z_scale := fifelse(ploidy %in% 1, fifelse(is.na(k), 1, k), NA_real_)]
  }
  # 3-5. scores, thresholds, per-cell calls
  scores = c("s_depth", "s_allelic", "s_comb")
  win_score = params$win_score %||% caller_defaults()$win_score
  if (!identical(length(win_score), 1L) || !win_score %in% c("none", "max", "only"))
    stop("caller_normal: params$win_score must be 'none', 'max' or 'only', not '", paste(win_score, collapse = ", "), "'",
         call. = FALSE)
  has_win = any(grepl("^wal_f[0-9]+$", names(d)))
  # the window columns must match the fractions of the allelic rows (e.g. features computed with another eps)
  win_rows = unique(states$f[states$state != "neutral" & win_col(states$f) %in% names(d)])
  win_note = NULL
  if (win_score != "none" && has_win && !length(win_rows)) {
    win_note = sprintf("per-cell allele term: oriented only (window columns %s match no allelic row fraction (%s): features computed with another eps or win_f?)",
                       paste(grep("^wal_f[0-9]+$", names(d), value = TRUE), collapse = ", "),
                       paste(round(unique(states$f[states$state != "neutral"]), 3), collapse = ", "))
    warning("caller_normal: ", win_note, call. = FALSE)
    has_win = FALSE
  } else if (win_score != "none" && has_win) {
    win_note = sprintf("per-cell allele term: %s (rows at f %s)", if (win_score == "max") sprintf("the better of the oriented and the windowed LLR where the windowed LLR is above win_min %g", params$win_min %||% caller_defaults()$win_min) else "the windowed LLR only",
                       paste(round(win_rows, 3), collapse = ", "))
  } else if (win_score != "none") win_note = "per-cell allele term: oriented only (no window columns in the features; they need chromosome-scale phasing)"
  sc = score_cells(d, states, tpar, rho_sc, depth_model = depth_model, params = params, keep_rows = TRUE,
                   window = if (has_win) win_score else "none")
  # normal_att: the best-fitting grid fraction of the called state, kept in the scores and the per-cell calls
  if (ss$set != "normal") sc[, f_state := state_f(sc, states, if (has_win) win_score else "none", params)]
  thr = budget_thresholds(sc, scores, q = params$null_q, cv = TRUE, min_null = params$min_null_rows, params = params)
  few_note = few_null_note(thr, params$null_q)
  sc = apply_thresholds(sc, thr, scores)
  thr_hap = NULL
  if (hap) {                                                   # one-copy rows: depth-only autosomal-null thresholds (haploid_thresholds)
    sc[, sexgrp := sex_group(chrom)]
    thr[, sexgrp := "A"]
    thr_hap = haploid_thresholds(sc, thr, scores, params, states, tpar, depth_model, z_scale = hzs)
    thr = rbind(thr, thr_hap, fill = TRUE)
    sc = apply_thresholds(sc, thr, scores)
  }
  if (is.null(sex)) sex = infer_sex(d)
  # per-cell gain rule (resolve_window_gain()): the window rule needs the gain window columns of the features. "auto"
  # (the default) takes it when they are there and the windowed term is the chromosome-scale one (orientation
  # "chromosome", the condition under which win_allelic "auto" computes it) and the score rule otherwise, without a
  # warning; "window" asked for explicitly warns when it cannot be applied; "score" is the rule of earlier versions
  gcols = grep("^wag_f[0-9]+$", names(sc), value = TRUE)
  gain_win = gain_rule != "score" && length(gcols) > 0
  gain_note = NULL; auto_note = NULL; gain_resolved = NULL
  if (gain_rule == "window" && !gain_win) {
    gain_note = paste("gain_rule \"window\" not applied: the features have no gain window columns (wag_f<fff>: cell_features()",
                      "with params$win_f_gain on chromosome-scale phasing); per-cell gains follow the score rule")
    warning("caller_normal: ", gain_note, call. = FALSE)
  }
  if (gain_rule == "auto") {
    orient = features_orientation_record(phasing, d)
    chrom_scale = is.na(orient) || orient == "chromosome"
    why = if (gain_win && chrom_scale) sprintf("the features carry the gain window columns %s%s", paste(gcols, collapse = ", "),
                                               if (is.na(orient)) " (no phasing record)" else "") else
      if (gain_win) sprintf(paste("the features carry the gain window columns %s, but the windowed allele term is not the",
                                  "chromosome-scale one (orientation %s: its units of 1 Mb x phase set hold few votes",
                                  "on block phasing, e.g. with win_allelic forced on)"), paste(gcols, collapse = ", "), orient) else
      if (any(grepl("^wal_f[0-9]+$", names(d))))
        paste("the features have no gain window columns: they carry the windowed allele term without gain fractions",
              "(params$win_f_gain empty, or features built by an earlier version)") else
        paste("the features have no gain window columns: no windowed allele term (computed on chromosome-scale phasing,",
              "params$win_allelic)")
    gain_win = gain_win && chrom_scale
    gain_resolved = list(requested = "auto", rule = if (gain_win) "window" else "score", reason = why)
    auto_note = sprintf("per-cell gain rule \"%s\" (gain_rule \"auto\": %s)", gain_resolved$rule, why)
  }
  policy = call_policy("normal", sex, if (gain_win) "window" else "score")
  calls = call_table(sc, NULL, regions, policy, keep_cols = c("z", "f", "n_hap", if (ss$set != "normal") "f_state"))
  if (resolve_gains) calls = resolve_nested(calls, sc, min_dl_gain = gain_min_dl, gate = gain_gate, gate_q = gain_gate_q,
                                            tpar = tpar, params = params)
  # window gain rule: per-cell gains by depth and the windowed gain LLR (the rule's flags kept in the scores)
  gain_fit = NULL
  if (gain_win) {
    wr = window_gain_rows(sc, gain_window_q, gain_window_min, tpar, params, gain_window_min2)
    sc[, `:=`(wg = wr$wg, wg_f = wr$wg_f, window_gain = fifelse(wr$scope, wr$pass, NA))]
    pre = calls
    calls = resolve_window_gain(calls, sc, q = gain_window_q, w = gain_window_min, tpar = tpar, params = params, regions = regions,
                                w2 = gain_window_min2)
    gf = gain_col_fraction(gcols)
    gain_fit = list(rule = "window", q = gain_window_q, w = gain_window_min, f = gf,
                    gain_gate = gain_gate, w2 = gain_window_min2)
  }
  # loh_label "z" (default): labels of the called per-cell LOH rows by their depth z (no call added or removed), and the nominal
  # configuration of every called per-cell row (also with the window gain rule)
  label_note = NULL; lcen = NULL; own = NULL; tot = NULL
  if (loh_label == "z") {
    # cells with many LOH arms: the labels relative to the depth of the cell's balanced arms, not to its total
    if (loh_label_centre == "balanced") lcen = balanced_centre(sc, params)
    if (NROW(lcen$centre)) tot = resolve_loh_label(calls, sc, q = loh_label_q, tpar = tpar, params = params)
    calls = own = resolve_loh_label(calls, sc, q = loh_label_q, tpar = tpar, params = params, centre = lcen$centre)
    label_note = loh_label_note(calls, loh_label_q)
  }
  # window gain rule: chromosome gains with one passing arm reported at the arm's extent (after the LOH labels, which
  # can show a depth gain of the other arm)
  if (gain_win) {
    calls = window_gain_extent(calls, sc, q = gain_window_q, w = gain_window_min, tpar = tpar, params = params,
                               regions = regions, w2 = if (gain_at_arm) gain_window_min2 else Inf, labels = tot)
    gain_note = window_gain_note(pre, calls, gain_window_q, gain_window_min, gf, gain_window_min2, gain_at_arm)
  }
  if (loh_label == "z" || gain_win) calls = label_config(calls, sc, states, if (has_win) win_score else "none", params)
  # with loh_label "z": nested rows of the LOH family take the label of the larger called row they lie in
  inherit_note = NULL
  if (loh_label == "z") {
    ih = inherit_loh_rows(calls, sc, q = LABEL_DECISIVE_Q, tpar = tpar, params = params, regions = regions,
                          centre = lcen$centre)
    calls = ih$calls
    inherit_note = inherit_label_note(calls, LABEL_DECISIVE_Q, ih$n_kept)
    if (loh_label_centre == "balanced")
      inherit_note = c(label_centre_note(calls, own, tot, sc, lcen, loh_label_q, tpar, params), inherit_note)
  }
  thr[, level := "cell"]
  # 6. pools
  pc = setdiff(unique(d$cell), multiplets)
  ctype = d[, .(cell_type = cell_type[1]), by = cell]
  ct = setNames(ctype$cell_type, ctype$cell)
  sp = sc[class %in% pool_classes]
  if (hap) {
    # pools keep the model without haploid_model: chrY rows are not pooled and the chrX rows are re-scored with the
    # two-copy states, so the pooled null, region scales and per-class thresholds (shared with the autosomes) are unchanged
    sp = sp[!chrom %in% "chrY"]
    sp[, sexgrp := NULL]
    hx = which(sp$ploidy %in% 1)
    if (length(hx)) {
      p0 = params; p0$haploid_model = FALSE
      r0 = score_cells(sp[hx], states, tpar, if (is.null(rho_tab)) rho else rho_rows(sp[hx], rho_tab, rho), depth_model = depth_model,
                       params = p0, keep_rows = TRUE, window = if (has_win) win_score else "none")
      if (ss$set != "normal") r0[, f_state := state_f(r0, states, if (has_win) win_score else "none", params)]
      for (cn in grep("^(dl|al|cl|ar|dr)_|^(s|state)_(comb|depth|allelic)$|^f_state$", names(r0), value = TRUE))
        set(sp, i = hx, j = cn, value = r0[[cn]])
    }
  }
  # pooled loss / CN-LOH rows on chromosome-scale phase sets: the members' windowed allele term in place of the
  # oriented one (pool_window_rows()), for the test pools, their leave-one-out scores and the null pools alike. Applied
  # when the per-cell scores use the windowed term (window columns of the allelic rows, win_score not "none") and the
  # run's orientation is chromosome-scale or unrecorded (the orientation test of gain_rule "auto"; run-level, so the
  # block-phased chromosomes of a mixed run, whose blocks are summed unoriented, take the windowed term too)
  pool_win_note = NULL
  orient_p = features_orientation_record(phasing, d)
  if (nrow(sp) && has_win && win_score != "none" && (is.na(orient_p) || orient_p == "chromosome")) {
    sp = pool_window_rows(sp, states)
    pw = attr(sp, "rows")
    if (length(pw)) pool_win_note = sprintf(paste("pooled calls on chromosome-scale phase sets: the allele term of the loss / CN-LOH rows",
                                                  "(%s) is the members' windowed LLR (%s; the oriented term where it is NA), the gain rows",
                                                  "keep the oriented term"),
                                            paste(pw, collapse = ", "),
                                            paste(unique(win_col(states$f[match(pw, states$row_id)])), collapse = ", "))
  }
  # pooled null: the null rows, plus for a male the chrX / chrY rows of the null cells (one copy is their null state),
  # so that the sex-chromosome pools get their own region scale instead of the autosomal class fallback. Only classes
  # with null rows take part: a class without any (named events) borrows the thresholds of its sd_class in every sex
  # group (borrow_thresholds()) instead of holding sex-chromosome null pools that would stop it from borrowing
  sexnull = identical(sex, "male") & sp$chrom %in% c("chrX", "chrY") & sp$null_cell %in% TRUE & sp$eligible %in% TRUE &
    sp$class %in% sp$class[sp$is_null %in% TRUE]
  pnull = sp[is_null == TRUE | sexnull]
  # male: the sex chromosomes get their own pooled threshold group (class x {autosome, X, Y}); their depth-only,
  # neighbourhood-sensitive null is heavier-tailed than the autosomal one that sets the class threshold
  pby = "class"
  if (isTRUE(params$pool_sex_thr %||% TRUE) && any(sexnull)) {
    pnull[, sexgrp := sex_group(chrom)]
    pby = c("class", "sexgrp")
  }
  pools = list(); pthr = list(); pcalls = list(); pscale = list()
  # classes without null pools (named events) take the pooled thresholds of their sd_class only with pool_events
  # (experimental: their pools are standardised with the sd_class's median scale, not their own); otherwise they get
  # no pooled threshold and their pools are scored but never called
  pborrow = function(th) if (pool_events) borrow_thresholds(th, sp) else th
  preg = unique(sp[, .(region, class)])
  pscore = if (pool_loo) "s_rob" else "s_comb"
  # pooled thresholds without cross-validation folds (cv = FALSE): pools have no fold, so call_pools() applies the
  # fold-0 thresholds and fold-0 scale only, and per-fold pooled thresholds would never be used
  pools$type = make_pools(pc, ct[pc], params$n_pool, params$seed)
  ptype_note = NULL
  if (nrow(pools$type) && nrow(pnull)) {
    fun = function(cells, seed) make_pools(cells, ct[cells], params$n_pool, seed)
    th_ = pooled_thresholds(pnull, fun, n_draws = n_draws, by = pby, q = params$null_q, cv = FALSE, states = states,
                            params = params, loo = pool_loo, standardize = pool_standardize)
    if (nrow(th_)) {
      pscale$type = attr(th_, "pool_scale")
      pthr$type = pborrow(th_)[, level := "pool_type"]
      pcalls$type = call_pools(sp, pools$type, pthr$type, policy, states, regions, score = pscore, loo = pool_loo,
                               scale = pscale$type)
    } else {
      # too few null cells per cell type for one null pool (in each half of the cross-fitted tail): no pooled threshold
      ptype_note = sprintf(paste("pooled calls of random pools skipped: no null pools from the %d null cells (pools of %d cells",
                                 "within cell type need at least %d null cells of one type%s)"),
                           uniqueN(pnull$cell), as.integer(params$n_pool), as.integer(ceiling(params$n_pool / 2)),
                           if (pool_standardize && (params$pool_tail_q %||% 0) > 0 && isTRUE(params$pool_tail_xfit %||% TRUE))
                             " in each half of the cross-fitted pooled tail" else "")
      warning("caller_normal: ", ptype_note, call. = FALSE)
    }
  }
  knn_note = NULL
  if (!is.null(embedding)) {
    emb = as.matrix(embedding)
    pk = intersect(pc, rownames(emb))
    if (length(pk) < 2) {
      # cells of the embedding that are not cells of the features (e.g. barcodes with another suffix): no kNN pools
      knn_note = sprintf("kNN pools skipped: %d of the %d pooled cells are in the embedding (%s); at least 2 are needed",
                         length(pk), length(pc), if (is.null(rownames(emb))) "it has no row names" else
                           sprintf("row names e.g. %s, cells e.g. %s", rownames(emb)[1], if (length(pc)) pc[1] else "none"))
      warning("caller_normal: ", knn_note, call. = FALSE)
    } else {
      pools$knn = knn_pools(emb[pk, , drop = FALSE], params$n_pool)
      nk = intersect(unique(pnull$cell), rownames(emb))
      if (length(nk) > params$n_pool) {
        fun = function(cells, seed) knn_pools(emb[intersect(cells, rownames(emb)), , drop = FALSE], params$n_pool)
        th_ = pooled_thresholds(pnull[cell %in% nk], fun, n_draws = n_draws, by = pby, q = params$null_q, cv = FALSE,
                                states = states, params = params, loo = pool_loo, standardize = pool_standardize)
        pscale$knn = attr(th_, "pool_scale")
        pthr$knn = pborrow(th_)[, level := "pool_knn"]
        pcalls$knn = call_pools(sp, pools$knn, pthr$knn, policy, states, regions, score = pscore, loo = pool_loo,
                                scale = pscale$knn)
      } else {
        knn_note = sprintf(paste("kNN pools: %d pools built but not called: %d null cells are in the embedding, more than",
                                 "n_pool (%d) are needed for the null kNN pools of their thresholds"),
                           uniqueN(pools$knn$pool), length(nk), as.integer(params$n_pool))
      }
    }
  }
  all_calls = rbindlist(c(list(calls), pcalls), fill = TRUE)
  # 7. events: nested calls, and calls that overlap a larger call of the same state by params$event_min_overlap of
  # their length, are one event with the larger call's extent and scores
  events = consolidate_calls(all_calls, regions, min_overlap = params$event_min_overlap %||% 1)
  # regions left without any threshold after borrowing (a class without null rows whose sd_class has no thresholds
  # either, e.g. an event whose sd_class is not among the region classes): scored but never called. Without
  # pool_events the pools of classes without null pools are left uncalled by design and not listed
  na_thr = function(x, col) if (is.null(x) || !nrow(x)) character() else x[, .(nothr_ = all(is.na(get(col)))), by = region][nothr_ == TRUE, region]
  nt_cell = na_thr(sc, "thr_s_comb")
  pc_ = rbindlist(pcalls, fill = TRUE)
  if (!pool_events && nrow(pc_)) pc_ = pc_[class %in% pnull$class]
  nt_pool = na_thr(pc_, "thr")
  nothr = unique(c(nt_cell, nt_pool))
  nothr_note = NULL
  if (length(nothr)) {
    lab = vapply(nothr, function(r) paste0(r, " (", paste(c(if (r %in% nt_cell) "per cell", if (r %in% nt_pool) "pooled"),
                                                             collapse = ", "), ")"), character(1))
    nothr_note = sprintf("no threshold for %d region(s), never called: %s (no null rows in their class or sd_class)",
                         length(nothr), paste(lab, collapse = ", "))
    warning("caller_normal: ", nothr_note, call. = FALSE)
  }
  cells = d[, .(cell_type = cell_type[1], stratum = stratum[1], fold = fold[1], null_cell = null_cell[1]), by = cell]
  cells[, multiplet := cell %in% multiplets]
  if (!is.null(lcen)) {                                          # the depth of the balanced arms and where the labels use it
    lk = match(cells$cell, lcen$cells$cell)
    cells[, `:=`(depth_offset = lcen$cells$offset[lk], label_recentred = lcen$cells$status[lk] == "recentred")]
  }
  res = new_lasco("normal", cells = cells, regions = regions, scores = sc,
              thresholds = rbindlist(c(list(thr), pthr), fill = TRUE), calls = all_calls, events = events,
              pools = rbindlist(lapply(names(pools), function(k) pools[[k]][, kind := k]), fill = TRUE),
              null_fit = c(list(tpar = tpar, rho = rho, null_cells = cells[null_cell == TRUE, cell], selection = sel, state_set = ss$set,
                                pool_scale = if (length(pscale)) rbindlist(lapply(names(pscale), function(k) copy(pscale[[k]])[, kind := k])) else NULL, sex = sex,
                                vote_bins = vbins, rho_chrom = rho_tab),
                           # the LOH label rule (event_fdr() reads it); no element with loh_label "score"
                           if (loh_label == "z") list(loh_label = list(rule = "z", q = loh_label_q)),
                           # the re-centred cells of the labels (balanced_centre(); event_fdr() reads `centre`)
                           if (!is.null(lcen)) list(loh_label_centre = lcen),
                           # the window gain rule as applied (event_fdr() and null_false_calls() read it)
                           if (!is.null(gain_fit)) list(gain_rule = gain_fit),
                           # gain_rule "auto": the rule it resolved to and why (null_fit$gain_rule is set only when the
                           # window rule ran)
                           if (!is.null(gain_resolved)) list(resolved_gain_rule = gain_resolved),
                           # the one-copy model (haploid_model): null spread of the one-copy rows (haploid_z_scale())
                           if (!is.null(hzs)) list(haploid_z_scale = hzs)),
              params = params,
              notes = c(sprintf("null cells: %s (%d)%s", if (use_sel) "select_null_cells" else "features", sum(cells$null_cell),
                                if (!is.null(sel) && "win_guard" %in% names(sel$calls))
                                  sprintf("; %d cells kept out by the windowed allele term (null_win_guard)", sum(sel$calls$win_guard)) else ""),
                        win_note,
                        sprintf("rho %.5g", rho), novotes_note, normal_states_note(ss, params),
                        if (!is.null(rho_tab)) sprintf("allelic rho per chromosome (rho_chrom_k %g): %.3g-%.3g (global %.3g)", params$rho_chrom_k %||% 100,
                                                       min(rho_tab$rho), max(rho_tab$rho), rho),
                        if (!is.null(vbins)) sprintf("cell thresholds per class x stratum x vote stratum (n_hap bins, up to %d per class x stratum; %d bins)",
                                                     as.integer(params$vote_bins %||% 4), nrow(vbins)),
                        if ((params$pool_tail_q %||% caller_defaults()$pool_tail_q) > 0) sprintf("pooled tail calibration q %g (pool_tail_k %g, cross-fitted %s)", params$pool_tail_q,
                                                                params$pool_tail_k %||% 30, isTRUE(params$pool_tail_xfit %||% TRUE)),
                        if (hap) sprintf("one-copy model (haploid_model) on %d male chrX / chrY regions (shifts loss %g, gain %g; one-sided depth term; null spread x %s); per-cell thresholds from %s; not pooled for chrY, chrX pooled with the two-copy model",
                                         uniqueN(d$region[d$ploidy %in% 1]), params$haploid_shifts[["loss"]], params$haploid_shifts[["gain"]],
                                         if (is.null(hzs)) "1 (haploid_scale FALSE)" else paste(hzs[, sprintf("%s %s %.2f", sexgrp, sd_class, scale)], collapse = ", "),
                                         if (isTRUE(params$haploid_thr %||% TRUE)) "the autosomal null rows scored depth-only as one-copy rows" else
                                           "the autosomal s_comb thresholds (haploid_thr FALSE)"),
                        sprintf("sex %s; gains resolved %s (%s); pools: region-standardised %s, called on %s",
                                sex %||% "unknown", resolve_gains,
                                if (gain_gate == "z") sprintf("depth gate z: above the midpoint and the %g null quantile", gain_gate_q)
                                else sprintf("min dl_gain %g", gain_min_dl), pool_standardize, pscore),
                        pool_win_note, auto_note, gain_note, label_note, inherit_note,
                        if (pool_events && any(vapply(pthr, function(x) any(!is.na(x$borrowed_from %||% NA)), logical(1))))
                          paste("pooled calls of named events (pool_events, experimental): standardised with the class-median",
                                "scale of their sd_class and thresholded with its pooled threshold, not calibrated per event"),
                        nothr_note, few_note, ptype_note, knn_note))
  if (is.null(given)) res else restore_order(res, given$cell, given)
}

# run note of resolve_loh_label() in caller_normal(): the rule and the relabelled called per-cell rows by direction
loh_label_note = function(calls, q) {
  x = as.data.table(calls)
  r = if ("resolved" %in% names(x)) x$resolved else rep(NA_character_, nrow(x))
  m = regmatches(r, regexpr("label [a-z]+ > [a-z]+", r))
  tab = table(sub("^label ", "", m))
  sprintf(paste("LOH labels by depth (loh_label \"z\", per cell): called loss / CN-LOH rows relabelled by z against the %g",
                "null quantile and the midpoints of the depth null: %d rows relabelled%s"), q, length(m),
          if (length(tab)) paste0(" (", paste(sprintf("%s: %d", names(tab), as.integer(tab)), collapse = ", "), ")") else "")
}

# run note of loh_label_centre "balanced" in caller_normal(): the re-centred cells, the labels that differ from those
# relative to the cell's total, the cells left alone, and the reportable gains of the re-centred cells that are not
# above the gain bound relative to the balanced arms (gains are called relative to the total and are not changed).
# `calls`: the final cell-level calls; `own`, `tot`: the calls after resolve_loh_label() with and without the centre
label_centre_note = function(calls, own, tot, scores, lc, q, tpar, params) {
  if (is.null(lc))
    return(sprintf(paste("LOH label centre: the cell's total in every cell (loh_label_centre \"balanced\" needs the windowed",
                         "allele term, column %s, which these features do not have)"), win_col(1 - params$eps)))
  n = function(s) sum(lc$cells$status == s)
  u = lc$cells[status == "recentred"]
  txt = ""
  if (nrow(u)) {
    ch = which(tot$state != own$state)
    tab = table(paste(tot$state[ch], ">", own$state[ch]))
    g = calls[level == "cell" & called %in% TRUE & reportable %in% TRUE & state == "gain" & is.na(label_z_up) &
                cell %in% u$cell & chrom %in% AUTOSOMES_CALLER]
    b = depth_null_bounds(g, scores, q, tpar, params, "resolve_loh_label", lc$centre)
    txt = sprintf(paste("; offsets %.2f to %.2f; %d called rows labelled by their own depth differently than relative to the",
                        "cell's total%s; %d of the %d reportable gain rows of these cells are not above the gain bound",
                        "relative to the balanced arms (gain calls are relative to the total and are not changed)"),
                  min(u$offset), max(u$offset), length(ch),
                  if (length(tab)) paste0(" (", paste(sprintf("%s: %d", names(tab), as.integer(tab)), collapse = ", "), ")") else "",
                  sum(!((b$z > b$up) %in% TRUE)), nrow(g))
  }
  sprintf(paste("LOH label centre (loh_label_centre \"balanced\"): %d of %d cells have more than %d LOH arms; %d are labelled relative",
                "to the median depth of their balanced arms, %d keep the cell's total as the centre (fewer than %d balanced arms %d,",
                "implausible offset %d, balanced arms too scattered %d)%s"),
          sum(lc$cells$n_loh_arms > LABEL_CENTRE_LOH), nrow(lc$cells), LABEL_CENTRE_LOH, nrow(u),
          n("few balanced arms") + n("offset") + n("spread"), LABEL_CENTRE_BALANCED, n("few balanced arms"), n("offset"),
          n("spread"), txt)
}

# The run note (and warning) of per-cell thresholds taken from few null rows: the type-7 `q` quantile of fewer than
# 1 / (1 - q) rows lies between their two largest scores, so the realised null false-call rate is about 1 / (n + 1)
# rather than 1 - q (more null cells give more null rows). One line over the class x stratum (x vote stratum) groups of
# fold 0 with 0 < n_null < 1 / (1 - q) (groups without null rows are in the "no threshold" note); a group that fell
# back to its class is listed once per class. The note is also a warning when a group has fewer than a tenth of
# 1 / (1 - q) null rows (100 at q = 0.999: a false-call rate above 10 times the budget). NULL when no group is short.
few_null_note = function(thr, q) {
  nq = 1 / (1 - q)
  t0 = as.data.table(thr)[fold == 0L & score == "s_comb" & n_null > 0 & n_null < nq - 1e-6]
  if ("borrowed_from" %in% names(t0)) t0 = t0[is.na(borrowed_from)]          # borrowed rows repeat their sd_class
  if (!nrow(t0)) return(NULL)
  votes = "hstratum" %in% names(t0) && any(!is.na(t0$hstratum))
  lab = if (votes) {
    # vote calibration: a group falls back to its class x stratum, then to its class
    unique(sprintf("%s %s %s%s: %d", t0$class, t0$stratum, t0$hstratum, fifelse(t0$pooled_fallback, " (fallback)", ""), t0$n_null))
  } else unique(fifelse(t0$pooled_fallback, sprintf("%s (fallback over strata): %d", t0$class, t0$n_null),
                        sprintf("%s %s: %d", t0$class, t0$stratum, t0$n_null)))
  note = sprintf(paste("per-cell thresholds from fewer than %s null rows (the %s quantile of so few rows lies at their",
                       "largest scores, so the null false-call rate there is about 1 / (null rows + 1), above the budget;",
                       "more null cells give more null rows): %s"), format(round(nq)), format(q), paste(lab, collapse = ", "))
  if (min(t0$n_null) < nq / 10) warning("caller_normal: ", note, call. = FALSE)
  note
}

# sex for the chrX policy: female when chrX rows have allele votes (males are hemizygous: depth-only chrX), NULL without chrX rows
infer_sex = function(d) {
  x = d[chrom == "chrX"]
  if (!nrow(x)) return(NULL)
  if ("allelic_ok" %in% names(x) && !all(is.na(x$allelic_ok))) return(if (any(x$allelic_ok %in% TRUE)) "female" else "male")
  if (mean(x$n_hap > 0, na.rm = TRUE) > 0.5) "female" else "male"
}
utils::globalVariables(c("kind", "multiplet", "cc_", "s_loo", "nothr_", "f_state", "win_guard"))
