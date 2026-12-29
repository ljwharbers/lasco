# event_fdr.R
# What: the false-event accounting of normal mode, next to null_false_calls() (call_scn.R): per-cell empirical
#       (conformal) p-values of the reportable per-cell rows against the cross-validation null rows their threshold
#       was trained on, row-level Benjamini-Hochberg q-values (descriptive, not a false discovery rate), the expected
#       false calls and events per class x state
#       (event_fdr), and a selection-free check of the per-cell null (null_selection_check).
# Why: normal mode calls at a per cell-region budget (1 / 1,000 null rows); a cell has ~100 reportable rows, so a
#      run's per-cell events carry a false-event load that the counts of calls and events do not show. The null cells
#      are selected for having no calls and the budget is verified on the same cells, so a check on rows that the
#      selection did not see is needed as well. Output only: no call, threshold or score changes.
# Inputs: a normal-mode `lasco` with its scores ([caller_normal()], [call_scn()] before the scores are dropped);
#         a features long table for the selection check.
# Outputs: calls / events with p, q, null_cell, null_borrowed; the expected-false table (`expected_false.tsv`); the
#          selection check tables (`null_selection_check.tsv`, by state `null_selection_check_states.tsv`).

utils::globalVariables(c("p", "rep_", "s_", "key_", "grp_", "borrowed_", "n_rows", "n_tested", "n_events", "n_null_called",
                         "n_null_events", "expected_false_calls", "expected_false_events", "chrom_group", "n_exceed",
                         "insample_rows", "insample_exceed", "null_borrowed", "dl_gain", "top_region", "promoted_", "gkey", "key"))

# ---- calibration groups ----------------------------------------------------------------------------------

# The null rows each scored row's threshold was trained on: the group class x stratum (x hstratum) of the row and
# the null rows [budget_thresholds()] trained that group's threshold on ([threshold_null_rows()]: its own null rows,
# or, with fewer than `min_null`, those of the first coarser level (drop hstratum, then stratum) with `min_null`
# rows, else of the coarsest). A row whose group has no null rows at all (a class without null rows, e.g. named
# events) takes the group of its `sd_class` and is flagged `borrowed`.
# Returns list(key = calibration key per row ("<level>\r<group key at that level>"), borrowed = logical per row,
#              rows = per key the indices (rows of sc) of its null rows)
calibration_keys = function(sc, min_null) {
  by = c("class", "stratum", if ("hstratum" %in% names(sc)) "hstratum")
  isn = sc$is_null %in% TRUE
  keys_for = function(cls) {
    x = copy(sc[, by, with = FALSE])
    x[, class := cls]
    tg = threshold_null_rows(x, by, isn, min_null)
    gk = vapply(seq_len(nrow(tg$groups)), function(g)
      paste0(tg$level[g], "\r", group_key(tg$groups[g], tg$levels[[tg$level[g]]])), character(1))
    gi = match(group_key(x, by), tg$groups$key_)
    rows = tg$use[!duplicated(gk)]
    names(rows) = gk[!duplicated(gk)]
    list(key = gk[gi], rows = rows)
  }
  k1 = keys_for(as.character(sc$class))
  key = k1$key
  rows = k1$rows
  has = lengths(rows)[key] > 0
  borrowed = rep(FALSE, nrow(sc))
  if (any(!has) && "sd_class" %in% names(sc)) {
    k2 = keys_for(as.character(sc$sd_class))
    b = !has & lengths(k2$rows)[k2$key] > 0 & sc$sd_class != sc$class
    key[b] = k2$key[b]
    borrowed[b] = TRUE
    add = setdiff(unique(k2$key[b]), names(rows))
    rows[add] = k2$rows[add]
  }
  list(key = key, borrowed = borrowed, rows = rows)
}

# Empirical (conformal) p-value of reportable scores `s` (-Inf = not reportable) against the calibration rows: `cal`
# their reportable scores (-Inf = not reportable), `plain` their scores whatever the state. Up to the tail anchor
# p = (1 + #{cal >= s}) / (n + 1), n = calibration rows; s = -Inf gives 1. With `tail_n` > 0 and more than `tail_n`
# finite plain scores, a score above the anchor u (the (tail_n + 1)-th largest plain score) takes an exponential tail
# fitted to the top `tail_n` plain scores, times the reportable share of that tail:
# p = (a + 1) / (n + 1) x exp(-(s - u) / beta), beta = their mean excess over u (the maximum-likelihood exponential
# fit), a = how many of them are reportable. Continuous at u (both sides (a + 1) / (n + 1)) and decreasing in s.
# Both pieces are relative to the calibration rows, i.e. to the selected null cells (see event_fdr).
conformal_p = function(s, cal, plain, tail_n = 0) {
  n = length(cal)
  p = rep(1, length(s))
  ok = is.finite(s)
  if (!any(ok)) return(p)
  xs = sort(cal[is.finite(cal)])
  ge = length(xs) - findInterval(s[ok], xs, left.open = TRUE)
  p[ok] = (1 + ge) / (n + 1)
  pl = sort(plain[is.finite(plain)], decreasing = TRUE)
  if (tail_n > 0 && length(pl) > tail_n) {
    u = pl[tail_n + 1L]
    beta = mean(pl[seq_len(tail_n)] - u)
    if (is.finite(beta) && beta > 0) {
      a = sum(is.finite(cal) & cal > u)
      t = which(ok)[s[ok] > u]
      if (length(t)) p[t] = (a + 1) / (n + 1) * exp(-(s[t] - u) / beta)
    }
  }
  p
}

# Whether gain rows `idx` of the scores `sc` fail the depth gate of the run's gain resolution ([resolve_nested()]):
# `gate$type` "dl": dl_gain <= gate$min_dl (NA dl_gain passes); "z": not z above the gate_z threshold of the row
# (gain_gate_z(); NA z fails), with the run's depth null `gate$tpar` and `gate$q`. FALSE everywhere without
# `gate$resolve`.
gain_gate_fails = function(sc, idx, gate) {
  if (!length(idx) || !isTRUE(gate$resolve)) return(rep(FALSE, length(idx)))
  if (identical(gate$type, "z")) {
    zg = gain_gate_z(sc[idx, .(cell, region)], sc, gate$q, gate$tpar, gate$params)
    return(!(zg$z > zg$thr) %in% TRUE)
  }
  if (!"dl_gain" %in% names(sc)) return(rep(FALSE, length(idx)))
  dl = sc$dl_gain[idx]
  !is.na(dl) & dl <= gate$min_dl
}

# The reportable score of scored rows `idx` of `sc` (null rows of an sd_class) as if they were rows of class `cls`
# (a class that borrows the sd_class's thresholds): s_comb when the row is eligible and its best state is reportable
# for `cls` under the cell policy `pol` (and a chromosome / event gain passes the run's depth gate, `gate`:
# gain_gate_fails()), else -Inf. The statistic of the borrowing rows' p-values and expected false calls.
borrowed_stat = function(sc, idx, cls, pol, gate) {
  if (!length(idx)) return(numeric())
  if (!"state_comb" %in% names(sc)) stop("event_fdr: scores lack state_comb")
  y = data.table(class = cls, state = as.character(sc$state_comb[idx]), chrom = sc$chrom[idx])
  r = policy_reportable(y, pol[level == "cell"]) %in% TRUE
  if ("eligible" %in% names(sc)) r = r & sc$eligible[idx] %in% TRUE
  if (cls %in% c("chrom", "event")) {
    gi = which(y$state == "gain")
    r[gi] = r[gi] & !gain_gate_fails(sc, idx[gi], gate)
  }
  s = sc$s_comb[idx]
  fifelse(r & !is.na(s), s, -Inf)
}

# ---- false-event accounting ----------------------------------------------------------------------------

#' False-event accounting of a normal-mode result: p- and q-values, expected false calls and events
#'
#' Output only: no call, threshold, score or existing column changes. The `q` column is descriptive: it is not a
#' false discovery rate and must not be used as a filter (see **q-value**).
#'
#' **Tested rows.** The per-cell rows of the classes that are reportable per cell ([call_policy()]: chromosomes, arms,
#' 50 Mb tiles, named events) with a threshold, plus the 20 Mb rows that [resolve_nested()] promoted to reportable.
#' Each row is a hypothesis "this cell-region is null". Its test statistic is the score of a *reportable* call,
#' `s' = s_comb` when the row would be reportable if called (its best state is reportable for its class, and a
#' chromosome / event gain passes the depth gate of the run's [resolve_nested()]: `dl_gain > gain_min_dl` with
#' `gain_gate = "dl"`, z above its null-quantile threshold with the opt-in `gain_gate = "z"`; a called row uses its
#' final `reportable` flag, so a gain that lost to a nested loss or failed the gate counts as not reportable and a
#' promoted row as reportable), else `-Inf`. A gain the gate removes thus stays in the tested family with `p = 1`, and
#' the null rows are scored by the same rule, so the gate is applied to the calls, their p-values and the
#' expected-false accounting alike.
#'
#' **p-value.** Against the null rows (`is_null`) of the row's threshold group (class x depth stratum, x vote stratum
#' with `calib = "votes"`, with the same pooled fallback as [budget_thresholds()]) in the cross-validation folds the
#' row's threshold was trained on (all folds but its own): `p = (1 + #{null s' >= s'}) / (n + 1)` (a conformal
#' p-value; `p = 1` for `s' = -Inf`). With `n` null rows p cannot go below `1 / (n + 1)` (the resolution limit; ~1e-4
#' to 1e-5 per group on real data), and reportable null calls are rare, so the empirical p of every strong call sits
#' at that floor. Under BH with m tests a single event then cannot reach a q below about `m / (n + 1)`, which is
#' several times 1 (m is larger than n: all cells x all tested rows against the null rows of one class x stratum),
#' and the q of a strong event depends only on how many other events are as strong. `tail = "exponential"` (default)
#' therefore extends the p-value beyond the anchor u, the (`tail_n` + 1)-th largest null `s_comb` of the group
#' (whatever the state), with an exponential tail fitted to the top `tail_n` null scores (peaks over threshold; beta
#' = their mean excess over u, the maximum-likelihood fit) times the reportable share of that tail:
#' `p = (a + 1) / (n + 1) exp(-(s' - u) / beta)`, a = reportable rows among the top `tail_n`; the two pieces meet at u.
#' The exponential tail is conservative when the null is correctly specified and light-tailed (near-Gaussian
#' allelic log-likelihood ratios, the bounded Student-t depth term); it is a model, not a guarantee against
#' artefacts the null cells do not carry.
#'
#' **Relative to the selected null.** The p-values, and the tail beyond the largest null scores, are relative to the
#' *selected* null cells ([select_null_cells()]). The selection removes the cells with the heaviest tails (e.g.
#' cells with a higher allelic overdispersion than modelled), so for cells like those the p-values are too small, and
#' the tail model extrapolates a truncated distribution: in such a sample many rows can reach a small q with the
#' exponential tail and none with `tail = "none"`. Compare the two when the null is in doubt.
#' Rows on chromosomes without null rows (chrX, whose rows are never null rows in normal mode) are compared with the
#' autosomal null of their class x stratum, as their thresholds are (`null_borrowed = TRUE`). With the one-copy model
#' (`params$haploid_model`) the rows with `ploidy` 1 (male chrX / chrY) have thresholds of their own
#' ([haploid_thresholds()]) and are not tested: `p`, `q` and `null_borrowed` are NA on them. Since `q` is computed
#' over all tested rows, the `q` of the other rows then differs from a run without the model; their `p` does not.
#'
#' **Named events.** A class without null rows (named `event` regions) takes the thresholds of its `sd_class`
#' ([budget_thresholds()]), and its p-values are calibrated on the same rows: the null rows of the sd_class group
#' (and folds) its threshold was trained on, each scored as an event row would be (`s_comb` when its best state is
#' reportable for an event and a gain passes the depth gate, else `-Inf`; the sd_class's own calling policy differs,
#' e.g. arm gains are not reportable per cell). `null_borrowed = TRUE`; in `groups` such a group has the sd_class as
#' `class` and `borrowed = TRUE`. The p-values are as good as the assumption behind the borrowed thresholds: that the
#' event's scores under the null look like those of its sd_class (similar size and allele votes).
#'
#' **q-value.** Benjamini-Hochberg over all tested rows (m = every tested row, called or not; rows with `s' = -Inf`
#' have p = 1 and count in m). Within a class x stratum and fold, q is monotone in the score. `q` is a descriptive
#' column: it is not a false discovery rate and must not be used as a filter. It is too small in two independent
#' ways. (1) The unit is the row, not the event: one real event typically rejects several nested rows (its
#' chromosome, arms, tiles), which loosens the cut-off for single-row false events, so the false share among events
#' (an event carries the q of its top region) with `q` below a cut can be well above the cut (in a simulation with
#' 300 planted chromosome losses in 3,000 cells, 12 % of the events with q < 0.05 were false). (2) The p-values are
#' relative to the selected null cells and the default tail is fitted to them (see above; on a simulated null in
#' which 10 % of the cells had a higher allelic overdispersion, 28 events reached q < 0.05, all false, and none
#' with `tail = "none"`). No event-level q-value is computed.
#'
#' **Expected false calls and events** (`expected_false`, one row per class x state x chromosome group `A`
#' (autosomes) / `X` / `Y`): per depth stratum, the realised rate of reportable calls of that state among the null
#' rows of the class (fold-cross-validated thresholds, the calling policy and the gain gate applied, as for every
#' cell), times the number of per-cell rows of the class, summed over the strata (`expected_false_calls`); the same
#' with the null cells' events whose top region is a null row of that class (`expected_false_events`, so nested
#' calls count once). Every row of the class counts as a null hypothesis (no estimate of the null fraction), and
#' the null rate is measured on cells *selected* for having no chromosome / arm call at a stricter threshold
#' ([select_null_cells()]), whose own rows are cleaner than those of an unselected normal cell: both estimates are
#' lower bounds of the false load. chrX and chrY rows borrow the autosomal rate (`null_borrowed`), which ignores
#' X-inactivation driven allelic imbalance. **For a male sample do not read the X and Y rows as an estimate of the
#' false calls there**: the borrowed rate is that of autosomal rows called with their alleles (chromosome gains: by the
#' window gain rule), while a male chrX / chrY row is called on depth alone, so the rate is too low. On a normal male
#' cell line (727 cells) the table expects 0.21 chrX chromosome gains; the two-copy model called 40 and the one-copy
#' model (`haploid_model`) calls 3. The one-copy thresholds are set at the `null_q` budget on autosomal null rows
#' scored on depth alone, which called at 1.1 per 1,000 in that sample, or 0.8 chrX chromosome gains. A class without null rows (named events) takes the rate of its
#' sd_class's null rows called as event rows (per sd_class x stratum; that call rate also stands for its events).
#' [null_selection_check()] measures how much the selection lowers the rate.
#'
#' **LOH labels.** With `caller_normal(loh_label = "z")` (the default; recorded as `null_fit$loh_label`) the calls and
#' events carry the depth-consistent labels of [resolve_loh_label()]. A relabelled row keeps its score and reportable
#' flag, so its p- and q-value are those of the row under the score-based labels (`loh_label = "score"`); the expected false calls / events are
#' counted per state of the new labels (a relabelled null row counts under its new state), and the null rows that a
#' named event borrows are labelled by the same rule. The same holds for the labels that nested rows take from a larger
#' LOH row of the cell ([inherit_loh_label()]); a borrowed null row is a single row and inherits nothing.
#'
#' **Window gain rule.** When [caller_normal()] applied the window gain rule (`gain_rule = "auto"`, the default, on
#' features with gain window columns, or `"window"`; recorded as `null_fit$gain_rule`, which a run that resolved
#' `"auto"` to the score rule does not have) the
#' per-cell gains of chromosomes, arms, 50 Mb and 20 Mb tiles in the rule's scope are reportable only as window gains
#' ([resolve_window_gain()], [call_policy()] `gain_rule`): the tested rows then also include the 20 Mb rows (which
#' raises m and so every q of the run), an uncalled gain in scope counts as not reportable, and a window gain is
#' tested by the model p-value of the rule, `p = (1 - q) x min(1, n_f x exp(-Wg))` (q the null quantile of its depth
#' condition, n_f the number of gain fractions, Wg its windowed gain LLR): under the null the depth condition passes
#' with probability about `1 - q` and, independently, `P(max_f W(f) >= Wg) <= n_f exp(-Wg)`. It is a model bound, not
#' a calibration against the null cells (the exp(-t) bound assumes independent votes inside a window); the realised
#' rate of the rule on the null rows is in `expected_false` (window gains of the null cells are reportable gain calls)
#' and in [null_false_calls()]. Window gains leave the conformal statistic of the other rows, also as null rows. A
#' window gain keeps the model p-value when a larger LOH row of the cell gave it its label ([inherit_loh_label()]). A
#' second-tier gain (a chromosome gain called by the combined score, with the depth condition and the weak windowed
#' support of `gain_window_min2`; `resolved` `"score gain, window support"`) is a call of the score rule: it is tested
#' by the conformal p-value of its score, not by the model p-value, and as a null row it is part of the conformal
#' statistic as every reportable call. A
#' chromosome window gain reported at an arm's extent (not reportable, [resolve_window_gain()]) has `p = 1`, as every
#' row that is not reportable, and its arm carries the event.
#' Named events, chrX and depth-only rows keep the score rule and its gate. The chrX row of the chromosome gains in
#' `expected_false` borrows the autosomal null rate of chromosome gains, which is now the window rule's, while chrX
#' gains keep the score rule; arm / 50 Mb / 20 Mb gains have no chrX row. The null cells are selected on the score
#' rule ([select_null_cells()]), so a cell with a real gain that the scores do not call stays a null cell, and its
#' window gains count in this null rate: on data with such cells the rate is an upper bound that includes real gains.
#' @param obj normal-mode `lasco` with `scores` ([caller_normal()]; [call_scn()] with `keep_scores`)
#' @param tail "exponential" (tail model beyond the top `tail_n` null scores) or "none" (the conformal p-value only)
#' @param tail_n null scores above the tail anchor (per calibration group)
#' @param resolve_gains,gain_min_dl the gain gate of the run ([caller_normal()] arguments; default the run's
#'   recorded `params$normal`, else the [caller_normal()] defaults)
#' @param gain_gate,gain_gate_q the gain depth gate of the run (`"dl"` or `"z"`, [caller_normal()]; default the run's
#'   recorded `params$normal`, else `"z"` when the calls carry the gate columns of [resolve_nested()] (`gate_thr`),
#'   else `"dl"`; `gain_gate_q` default 0.95). The `"z"` gate uses the run's depth null (`null_fit$tpar`)
#' @param alpha q-value level of the descriptive summary count (`n_q_below` in `info`; not a false discovery rate)
#' @return list: `calls` (the result's calls with `p`, `q` (descriptive, not a false discovery rate), `null_borrowed`
#'   on the tested per-cell rows, NA
#'   elsewhere), `events` (the result's events with `null_cell`, `p`, `q` (of the top region) and `null_borrowed`;
#'   NA for pool events), `expected_false` (class, state, chrom_group, null_borrowed, n_rows, n_tested, n_called,
#'   n_events, n_null, n_null_called, n_null_events, null_per_1000, expected_false_calls (+ `_lo`, `_hi`),
#'   expected_false_events (+ `_lo`, `_hi`), false_frac_calls, false_frac_events), `groups` (per calibration group:
#'   class, stratum, n_null, p_floor = 1 / (n + 1), borrowed) and `info` (m, tail, tail_n, alpha, the gain gate;
#'   `gain_rule`, the run's `null_fit$gain_rule`, when the window gain rule was applied; `resolved_gain_rule`, the
#'   run's `null_fit$resolved_gain_rule`, when it ran with `gain_rule = "auto"`)
#' @export
event_fdr = function(obj, tail = c("exponential", "none"), tail_n = 50, resolve_gains = NULL, gain_min_dl = NULL,
                     gain_gate = NULL, gain_gate_q = NULL, alpha = 0.05) {
  tail = match.arg(tail)
  obj = relabel_legacy(obj)
  if (!inherits(obj, "lasco") || !identical(obj$mode, "normal")) stop("event_fdr: needs a normal-mode lasco result")
  if (is.null(obj$scores)) stop("event_fdr: the result has no scores (call_scn(keep_scores = TRUE) or caller_normal())")
  if (is.null(obj$calls)) stop("event_fdr: the result has no calls")
  na = obj$params$normal %||% list()
  resolve_gains = resolve_gains %||% na$resolve_gains %||% TRUE
  gain_min_dl = gain_min_dl %||% na$gain_min_dl %||% 0
  # the window gain rule as the run applied it (caller_normal() records it in null_fit only when it ran: gain_rule
  # "window", or "auto" on features with the gain window columns)
  gw = obj$null_fit$gain_rule
  if (!is.null(gw) && !identical(gw$rule, "window")) gw = NULL
  # the gate type: given, else recorded (call_scn; with the window rule also in null_fit), else "z" when
  # resolve_nested() left its gate columns in the calls (the window rule writes gate columns of its own)
  gain_gate = gain_gate %||% na$gain_gate %||% gw$gain_gate %||% (if (is.null(gw) && "gate_thr" %in% names(obj$calls)) "z" else "dl")
  if (!identical(length(gain_gate), 1L) || !gain_gate %in% c("dl", "z")) stop("event_fdr: gain_gate must be 'dl' or 'z'")
  gain_gate_q = gain_gate_q %||% na$gain_gate_q %||% 0.95
  # the LOH labels of the run (caller_normal(loh_label = "z") records its rule in null_fit): the calls carry
  # the new labels; the null rows that named events borrow are labelled alike below
  loh = obj$null_fit$loh_label
  params = obj$params %||% caller_defaults()
  gate = list(resolve = resolve_gains, type = gain_gate, min_dl = gain_min_dl, q = gain_gate_q, tpar = obj$null_fit$tpar,
              params = utils::modifyList(caller_defaults(), params[intersect(names(params), c("shifts", "sd_floor", "haploid_model", "haploid_shifts"))]))
  min_null = params$min_null_rows %||% caller_defaults()$min_null_rows
  sc = as.data.table(obj$scores)
  for (cn in c("cell", "region", "class", "stratum", "s_comb", "is_null"))
    if (!cn %in% names(sc)) stop("event_fdr: scores lack ", cn)
  if (!"chrom" %in% names(sc)) sc[, chrom := region_chrom(region, class)]
  if (!"fold" %in% names(sc)) sc[, fold := 0L]
  calls = as.data.table(obj$calls)
  ci = which(calls$level == "cell")
  x = calls[ci, .(cell, region, class, state, score, thr, called, reportable,
                  resolved = if ("resolved" %in% names(calls)) resolved else NA_character_)]
  k = match(paste(x$cell, x$region, sep = "\r"), paste(sc$cell, sc$region, sep = "\r"))
  if (anyNA(k)) stop("event_fdr: ", sum(is.na(k)), " cell-level calls have no scored row")
  x[, `:=`(is_null = sc$is_null[k] %in% TRUE, fold = as.integer(sc$fold[k]), stratum = as.character(sc$stratum[k]),
           chrom = sc$chrom[k], dl_gain = if ("dl_gain" %in% names(sc)) sc$dl_gain[k] else NA_real_,
           sd_class = if ("sd_class" %in% names(sc)) as.character(sc$sd_class[k]) else class)]
  # reportable if called: the final flag of called rows; policy flag + gain depth gate of uncalled rows
  # (the gate of the run: "dl" or, opt-in, "z"; a called gain the gate removed already has reportable = FALSE)
  x[, rep_ := reportable %in% TRUE]
  gi = which(!(x$called %in% TRUE) & x$class %in% c("chrom", "event") & x$state == "gain")
  # window gain rule: a gain in its scope is reportable only as a window gain, and every passing row is called, so an
  # uncalled gain in scope is not reportable; the window gains are tested by the rule's model p-value (below), not by
  # the conformal p-value of their combined score, and leave the conformal statistic (s_ = -Inf), also as null rows
  wrow = rep(FALSE, nrow(x))
  if (!is.null(gw) && "window_gain" %in% names(sc)) {
    wsc = !is.na(sc$window_gain[k])
    set(x, i = which(!(x$called %in% TRUE) & x$state == "gain" & wsc), j = "rep_", value = FALSE)
    gi = gi[!wsc[gi]]
    # (whatever its final label: a window gain nested in a larger LOH row can take that row's label, inherit_loh_label())
    wrow = sc$window_gain[k] %in% TRUE & x$called %in% TRUE
    # a second-tier gain (a chromosome gain of the combined score with window support: wg not above the rule's w, which
    # every first-tier gain is) is a score call: tested by the conformal p-value of its score, and a null row of the
    # conformal statistic as every reportable call
    if ("wg" %in% names(sc) && is.numeric(gw$w)) wrow = wrow & (as.numeric(sc$wg[k]) > gw$w) %in% TRUE
  }
  if (length(gi)) set(x, i = gi[gain_gate_fails(sc, k[gi], gate)], j = "rep_", value = FALSE)
  x[, s_ := fifelse(rep_ & !is.na(score) & !wrow, score, -Inf)]
  x[, promoted_ := !is.na(resolved) & startsWith(resolved, "replaces")]
  sex = obj$null_fit$sex
  pol = call_policy("normal", sex, if (is.null(gw)) "score" else "window")
  # the window rule's rows (arm / 50 Mb / 20 Mb gains included) can be reportable: tested, and in expected_false
  pol_t = copy(pol)
  if ("rule" %in% names(pol_t)) pol_t[rule == "window", reportable := TRUE]
  rep_classes = unique(pol_t[level == "cell" & reportable == TRUE, class])
  tested = (x$class %in% rep_classes | x$promoted_) & !is.na(x$thr)
  # one-copy rows of the one-copy model (params$haploid_model, `ploidy` 1: male chrX / chrY) are not tested: their
  # thresholds come from the autosomal null rows scored depth-only as one-copy rows (haploid_thresholds()), not from the
  # null rows of their class, so a p-value against those would not describe them
  tested = tested & !(k %in% one_copy_rows(sc, params))
  # calibration groups on the scored rows of the calls (the thresholds' groups, from all null rows of the run)
  cols = intersect(c("class", "sd_class", "stratum", "hstratum"), names(sc))
  ck = calibration_keys(sc[, c(cols, "is_null"), with = FALSE], min_null)
  x[, `:=`(key_ = ck$key[k], borrowed_ = ck$borrowed[k])]
  null_chroms = unique(sc$chrom[sc$is_null %in% TRUE])
  x[, null_borrowed := borrowed_ | !chrom %in% null_chroms]
  # p-values per calibration group x fold: the group's null rows (those its threshold was trained on) of the other
  # folds (all folds for rows without one). Rows of a class that borrows (named events) are calibrated on the null
  # rows of the sd_class group their threshold was borrowed from, scored as rows of the borrowing class
  # (borrowed_stat()): the sd_class's own policy differs (arm gains are not reportable per cell, event gains are)
  # and it may have no per-cell call rows at all (e.g. 10Mb)
  folds = sort(unique(x$fold[!is.na(x$fold) & x$fold != 0L]))
  x[, p := NA_real_]
  tn = if (tail == "exponential") tail_n else 0
  xi = rep(NA_integer_, nrow(sc)); xi[k] = seq_along(k)      # the call row of each scored row
  x[, gkey := fifelse(borrowed_, paste0(key_, "\r\r", class), key_)]
  grp = list()
  for (g in unique(x$gkey[tested])) {
    tg = which(x$gkey == g & tested)
    if (x$borrowed_[tg[1]]) {
      nul = ck$rows[[x$key_[tg[1]]]]                           # rows of sc
      cs = borrowed_stat(sc, nul, x$class[tg[1]], pol, gate)
      cp = sc$s_comb[nul]; cf = as.integer(sc$fold[nul])
    } else {
      nul = xi[ck$rows[[x$key_[tg[1]]]]]                        # rows of x
      nul = nul[!is.na(nul)]
      cs = x$s_[nul]; cp = x$score[nul]; cf = x$fold[nul]
    }
    grp[[length(grp) + 1]] = data.table(gkey = g, n_null = length(nul))
    for (fo in unique(x$fold[tg])) {
      t_ = tg[x$fold[tg] %in% fo]
      cal = if (!is.na(fo) && fo %in% folds) which(!is.na(cf) & cf != fo) else seq_along(nul)
      # no finite null score in the other folds: the fold threshold is NA and apply_thresholds() used fold 0
      if (!any(is.finite(cp[cal]))) cal = seq_along(nul)
      set(x, i = t_, j = "p", value = conformal_p(x$s_[t_], cs[cal], cp[cal], tn))
    }
  }
  # window gains: the model p-value of the rule. A null row passes the depth condition with probability about
  # 1 - q (the null quantile of the gate) and, independently, has n_f exp(-Wg) >= P(max_f W(f) >= Wg) under the null
  # model of the windowed LLR (P(W(f) > t) <= exp(-t) per fraction), so p = (1 - q) min(1, n_f exp(-Wg)) is a valid
  # p-value for the rule (a bound: it relies on the model, see resolve_window_gain()). A window gain that is not
  # reportable (a chromosome reported at an arm's extent) keeps p = 1, as every row that is not reportable
  wt = which(wrow & tested & x$rep_)
  if (length(wt)) {
    wgv = if ("wg" %in% names(sc)) as.numeric(sc$wg[k[wt]]) else as.numeric(obj$calls$wg[ci[wt]])
    set(x, i = wt, j = "p", value = (1 - gw$q) * pmin(1, length(gw$f) * exp(-wgv)))
  }
  m = sum(tested & !is.na(x$p))
  x[, q := NA_real_]
  it = which(tested & !is.na(x$p))
  if (length(it)) set(x, i = it, j = "q", value = stats::p.adjust(x$p[it], "BH", n = m))
  x[!tested, null_borrowed := NA]
  # calls: new columns on the cell rows
  out_calls = copy(calls)
  for (cn in c("p", "q", "null_borrowed")) {
    v = if (cn == "null_borrowed") rep(NA, nrow(calls)) else rep(NA_real_, nrow(calls))
    v[ci] = x[[cn]]
    set(out_calls, j = cn, value = v)
  }
  # events: null_cell, p / q of the top region, null_borrowed
  ev = if (is.null(obj$events)) data.table() else copy(as.data.table(obj$events))
  nullc = as.data.table(obj$cells)[null_cell %in% TRUE, as.character(cell)]
  if (nrow(ev)) {
    isc = ev$level == "cell"
    ke = match(paste(ev$cell, ev$top_region, sep = "\r"), paste(x$cell, x$region, sep = "\r"))
    ke[!isc] = NA_integer_
    ev[, null_cell := fifelse(isc, cell %in% nullc, NA)]
    ev[, `:=`(p = x$p[ke], q = x$q[ke], null_borrowed = x$null_borrowed[ke])]
  } else {
    ev = data.table(cell = character(), chrom = character(), start = numeric(), end = numeric(), state = character(),
                    top_region = character(), score = numeric(), level = character(), top_class = character(),
                    n_regions = integer(), null_cell = logical(), p = numeric(), q = numeric(), null_borrowed = logical())
    if ("config" %in% names(calls)) {                          # as consolidate_calls() orders it
      ev[, config := character()]
      setcolorder(ev, c(setdiff(names(ev), c("config", "null_cell", "p", "q", "null_borrowed")), "config"))
    }
  }
  # expected false calls / events per class x state x chromosome group
  # (a class that borrows: its sd_class's null rows called as rows of the class, at their own (= the borrowed) thresholds)
  bnull = NULL
  bc = unique(x[borrowed_ & tested, .(class, sd_class)])
  if (nrow(bc) && "thr_s_comb" %in% names(sc)) bnull = rbindlist(lapply(seq_len(nrow(bc)), function(i) {
    idx = which(sc$is_null %in% TRUE & sc$class == bc$sd_class[i])
    s = borrowed_stat(sc, idx, bc$class[i], pol, gate)
    b = data.table(class = bc$class[i], sd_class = bc$sd_class[i], stratum = as.character(sc$stratum[idx]),
                   state = as.character(sc$state_comb[idx]), called = is.finite(s) & !is.na(sc$thr_s_comb[idx]) & above_thr(s, sc$thr_s_comb[idx]))
    # the LOH labels of the run (caller_normal(loh_label = "z")): a null row called as an event row takes the
    # label the event row would get (its score and reportable flag, hence s, do not depend on the label)
    if (!is.null(loh)) {
      j = which(b$called & b$state %in% c("loss", "cnloh"))
      if (length(j)) {
        lb = loh_label_rows(sc[idx[j], .(cell, region, state = state_comb)], sc, loh$q, obj$null_fit$tpar, gate$params,
                            obj$null_fit$loh_label_centre$centre)
        set(b, i = j[lb$use], j = "state", value = lb$state)
      }
    }
    b
  }))
  ef = expected_false_table(x, tested, ev, pol_t, bnull)
  # window rule: arm / 50 Mb / 20 Mb gains are reportable only through it, i.e. only on autosomes (its scope); their
  # chrX / chrY groups cannot have reportable calls
  if (!is.null(gw) && nrow(ef)) ef = ef[!(class %in% setdiff(WINDOW_GAIN_CLASSES, "chrom") & state == "gain" & chrom_group != "A")]
  # calibration groups: class / stratum of each key, n_null, resolution
  groups = rbindlist(grp)
  if (nrow(groups)) {
    kk = match(groups$gkey, x$gkey)
    lev = as.integer(sub("\r.*$", "", groups$gkey))
    hs = "hstratum" %in% names(sc)
    bw = x$borrowed_[kk]
    cls = x$class[kk]
    if (any(bw)) cls[bw] = as.character(sc$sd_class[k[kk[bw]]])
    groups[, `:=`(class = cls, stratum = fifelse(lev == 1L | (lev == 2L & hs), x$stratum[kk], "all"),
                  borrowed = bw, p_floor = 1 / (n_null + 1))]
    if (hs) groups[, hstratum := fifelse(lev == 1L, as.character(sc$hstratum[k[kk]]), NA_character_)]
    groups[, gkey := NULL]
    setcolorder(groups, intersect(c("class", "stratum", "hstratum", "n_null", "p_floor", "borrowed"), names(groups)))
    groups = groups[order(match(class, region_classes()), stratum)]
  }
  ce = ev[level == "cell"]
  info = list(m = m, tail = tail, tail_n = tail_n, alpha = alpha, resolve_gains = resolve_gains, gain_min_dl = gain_min_dl,
              gain_gate = gain_gate, gain_gate_q = if (gain_gate == "z") gain_gate_q else NA_real_,
              n_q_below = sum(ce$q < alpha, na.rm = TRUE), n_cell_events = nrow(ce), n_cell_events_null_cells = sum(ce$null_cell %in% TRUE),
              n_null_cells = length(nullc), p_floor_max = if (nrow(groups)) max(groups$p_floor) else NA_real_)
  if (!is.null(gw)) info$gain_rule = gw
  if (!is.null(obj$null_fit$resolved_gain_rule)) info$resolved_gain_rule = obj$null_fit$resolved_gain_rule
  list(calls = out_calls[], events = ev[], expected_false = ef, groups = groups, info = info)
}

# expected false calls / events per class x state x chromosome group (see event_fdr): x = the cell-level calls with
# is_null, stratum, chrom, rep_, key_; ev = the events with null_cell; bnull = NULL or, for the classes that borrow
# (named events), their sd_class's null rows scored as rows of the class (class, sd_class, stratum, state, called:
# borrowed_stat() above the row's threshold)
expected_false_table = function(x, tested, ev, pol, bnull = NULL) {
  x = copy(x)
  x[, grp_ := sex_group(chrom)]
  x[, fin_ := called %in% TRUE & reportable %in% TRUE]
  combos = unique(rbind(pol[level == "cell" & reportable == TRUE & class %in% unique(x$class[tested]), .(class, state)],
                        x[fin_ == TRUE, .(class, state)]))
  ce = ev[level == "cell"]
  ke = match(paste(ce$cell, ce$top_region, sep = "\r"), paste(x$cell, x$region, sep = "\r"))
  ce = ce[, .(class = x$class[ke], state, stratum = x$stratum[ke], grp_ = x$grp_[ke], top_null = x$is_null[ke] %in% TRUE)]
  # rate class: the class itself, or its sd_class when the class has no null rows (borrowed)
  ncls = unique(x$class[x$is_null])
  rows = x[!is.na(thr), .(n_rows = .N), by = .(class, stratum, grp_)]
  nul = x[is_null == TRUE, .(n_null = .N), by = .(class, stratum)]
  bcls = if (is.null(bnull)) character() else unique(bnull$class)
  out = list()
  for (i in seq_len(nrow(combos))) {
    cl = combos$class[i]; st = combos$state[i]
    if (cl %in% bcls) {
      # a borrowing class: per sd_class x stratum, the rate of its sd_class's null rows called as rows of the class;
      # a null row of the sd_class is no event of the class, so its call rate stands for the event rate as well
      bn = bnull[class == cl]
      rc = unique(bn$sd_class)
      nr = x[class == cl & !is.na(thr), .(n_rows = .N), by = .(key = sd_class, stratum, grp_)]
      nn = bn[, .(n_null = .N), by = .(key = sd_class, stratum)]
      kn = bn[called & state == st, .N, by = .(key = sd_class, stratum)]
      ke_ = kn
    } else {
      rc = cl
      if (!cl %in% ncls) {
        sdc = x$sd_class[match(cl, x$class)]
        rc = if (!is.na(sdc) && sdc %in% ncls) sdc else NA_character_
      }
      nr = rows[class == cl, .(key = "", stratum, grp_, n_rows)]
      kn = x[is_null == TRUE & class %in% rc & fin_ & state == st, .N, by = stratum][, key := ""]
      ke_ = ce[top_null & class %in% rc & state == st, .N, by = stratum][, key := ""]
      nn = nul[class %in% rc, .(key = "", stratum, n_null)]
    }
    for (g in sort(unique(nr$grp_))) {
      r = nr[grp_ == g]
      tot_null = sum(nn$n_null); tot_k = sum(kn$N); tot_e = sum(ke_$N)
      # the rate per stratum (key: the sd_class of a borrowing class), else pooled over the key's strata
      rate = function(cnt, kk, s) {
        n0 = nn$n_null[match(paste(kk, s, sep = "\r"), paste(nn$key, nn$stratum, sep = "\r"))]
        c0 = cnt$N[match(paste(kk, s, sep = "\r"), paste(cnt$key, cnt$stratum, sep = "\r"))]; c0[is.na(c0)] = 0
        pooled = vapply(kk, function(k_) {
          n_ = sum(nn$n_null[nn$key == k_])
          if (n_ > 0) sum(cnt$N[cnt$key == k_]) / n_ else NA_real_
        }, numeric(1), USE.NAMES = FALSE)
        fifelse(!is.na(n0) & n0 > 0, c0 / n0, pooled)
      }
      e_calls = sum(r$n_rows * rate(kn, r$key, r$stratum))
      e_events = sum(r$n_rows * rate(ke_, r$key, r$stratum))
      scale0 = if (tot_null > 0) sum(r$n_rows) / tot_null else NA_real_
      ci = function(e, cnt) {
        sc_ = if (cnt > 0) e / cnt else scale0
        c(if (cnt > 0) sc_ * stats::qgamma(0.025, cnt) else 0, sc_ * stats::qgamma(0.975, cnt + 1))
      }
      cc = ci(e_calls, tot_k); cv = ci(e_events, tot_e)
      xg = x[class == cl & grp_ == g]
      n_called = sum(xg$fin_ & xg$state == st)
      n_ev = nrow(ce[class == cl & state == st & grp_ == g])
      out[[length(out) + 1]] = data.table(
        class = cl, state = st, chrom_group = g, null_borrowed = g != "A" | !identical(rc, cl),
        n_rows = sum(r$n_rows), n_tested = sum(xg$rep_ & xg$state == st & !is.na(xg$thr)), n_called = n_called, n_events = n_ev,
        n_null = as.integer(tot_null), n_null_called = as.integer(tot_k), n_null_events = as.integer(tot_e),
        null_per_1000 = if (tot_null > 0) 1000 * tot_k / tot_null else NA_real_,
        expected_false_calls = e_calls, expected_false_calls_lo = cc[1], expected_false_calls_hi = cc[2],
        expected_false_events = e_events, expected_false_events_lo = cv[1], expected_false_events_hi = cv[2],
        false_frac_calls = if (n_called > 0) min(1, e_calls / n_called) else NA_real_,
        false_frac_events = if (n_ev > 0) min(1, e_events / n_ev) else NA_real_)
    }
  }
  res = rbindlist(out)
  if (!nrow(res)) return(res)
  res[order(match(class, region_classes()), match(state, c("loss", "gain", "cnloh")), chrom_group)]
}
utils::globalVariables(c("fin_", "top_null", "N", "score", "called", "thr"))

# ---- selection-free null check ---------------------------------------------------------------------------

#' Selection-free check of the per-cell null
#'
#' The null cells of normal mode are selected for having no chromosome / arm call ([select_null_cells()]), the
#' thresholds are trained on their rows and the budget is verified on the same rows by fold cross-validation, so a
#' selection that truncates the null tail (a too thin parametric null, cells with a noisier than modelled genome)
#' goes unseen. This check splits the autosomes into two halves (odd / even chromosome number), selects the null
#' cells on the rows of one half only, trains the per-cell thresholds as usual on those rows ([caller_normal()] with
#' the selected cells as null cells and the half as `null_chroms`: depth t null, rho, fold-cross-validated budget
#' thresholds, the run's `calib` options), and counts the exceedances (`s_comb` above its threshold) on the null
#' regions of the OTHER half of the same cells: rows that neither the selection nor the thresholds saw. The two halves
#' are swapped and the counts combined.
#'
#' Cells are selected on one half only, so a cell that carries a real event on the measured half stays in and the
#' rows of that event count as exceedances: `per_1000` is the null exceedance rate plus the rate of real events on
#' the measured half, an upper bound of the null rate. A rate clearly above the nominal `1 - null_q` (and above the
#' in-sample cross-validated rate on the selection half, `insample_per_1000`) has two possible causes: a selected
#' null that is cleaner than the cells it is applied to (the per-cell false load is then underestimated), or real
#' events in the cells. Read it next to the share of cells with a called event: in a sample without real events
#' the excess measures the selection, in a sample with them it is an upper bound. The halves carry different
#' chromosomes, so a class whose regions differ in their null spread (e.g. chromosomes of very different size) also
#' shows up.
#' Confidence intervals are exact binomial (Clopper-Pearson) over rows; rows of one cell overlap (a chromosome and its
#' arms), so they are somewhat too narrow. Costs about one more [caller_normal()] scoring pass (two half passes
#' without pools). With `calib_rho = "chrom"` the measured half has no null rows and takes the global rho.
#' The selection and the scoring of both halves use the run's normal-mode state set (`params$states_normal`,
#' [normal_state_set()] with `phasing`), as [caller_normal()] does.
#'
#' **By state and by reportable call** (attribute `states`; `null_selection_check_states.tsv` of [call_scn()]): the
#' same measured rows, one table row per class x state x stratum. `n_exceed` splits the exceedances by the label of
#' their call row (the best-scoring state where a class has no per-cell calls), so the states add up to the table
#' above. `n_reportable` counts the reportable calls of the state, those a run writes as findings: after
#' [resolve_nested()], the LOH labels, the window gain rule with its extent, and [call_policy()], with the settings of
#' `call_args`. A window gain can be reportable without an exceedance, and an exceedance (e.g. of a sub-chromosome
#' gain) need not be reportable. Every measured row is a null hypothesis of each state, so all rates are over
#' `n_rows`, and the rate of losses and CN-LOH can be given apart from that of gains; as above, they are upper bounds.
#' @param feat features long table (as for [caller_normal()])
#' @param params [caller_defaults()]; a partial list is completed with the defaults
#' @param multiplets cells never selected as null cells
#' @param regions regions table (default [regions_from_features()])
#' @param depth_model "t" or "gauss"
#' @param select_args extra arguments for [select_null_cells()] (its `chroms` is set per half; without `states` the
#'   run's state set)
#' @param null_chroms the chromosomes whose rows can be null rows in the run; their numbered autosomes are split
#' @param false_calls optional [null_false_calls()] `rates` of the run, added as `cv_per_1000` (the run's in-sample
#'   cross-validated rate on all null rows)
#' @param conf confidence level of the intervals
#' @param phasing the features' phasing record (`features$phasing`; [call_scn()] passes it) or NULL; used by
#'   `params$states_normal = "auto"` and by `gain_rule = "auto"` (the reportable calls)
#' @param call_args named list of the [caller_normal()] arguments that decide the label and the reportable flag of a
#'   call (`resolve_gains`, `gain_min_dl`, `gain_gate`, `gain_gate_q`, `loh_label`, `loh_label_q`, `gain_rule`,
#'   `gain_window_q`, `gain_window_min`, `gain_window_min2`, `gain_at_arm`, `loh_label_centre`), for the
#'   table by state; default: those of [caller_normal()]. The exceedances do not depend on them ([call_scn()] passes those of the run)
#' @return data.table class, stratum (`all` = over the strata), n_rows (measured rows), n_exceed, per_1000 (null and
#'   real-event exceedances per 1,000 measured rows: an upper bound of the null rate),
#'   lo_per_1000, hi_per_1000, nominal_per_1000, insample_rows, insample_exceed, insample_per_1000 (the
#'   cross-validated rate on the selection half's null rows of the same passes), cv_per_1000 (with `false_calls`);
#'   attribute `halves` (half, select_chroms, measure_chroms, n_cells, n_null_cells); attribute `states`: data.table
#'   class, state (loss, gain, cnloh), stratum, n_rows, n_exceed, per_1000, lo_per_1000, hi_per_1000, n_reportable,
#'   reportable_per_1000, lo_reportable_per_1000, hi_reportable_per_1000 (the last four NA for classes without per-cell
#'   calls)
#' @export
null_selection_check = function(feat, params = caller_defaults(), multiplets = NULL, regions = NULL, depth_model = c("t", "gauss"),
                                select_args = list(), null_chroms = paste0("chr", 1:22), false_calls = NULL, conf = 0.95,
                                phasing = NULL, call_args = list()) {
  rng = rng_save(); on.exit(rng_restore(rng), add = TRUE)
  params = fill_params(params)                                 # a partial list means the defaults for the rest
  check_params(params, "null_selection_check")
  depth_model = match.arg(depth_model)
  bad = if (length(call_args)) setdiff(names(call_args) %||% "", NULL_CHECK_CALL_ARGS)
  if (length(bad)) stop("null_selection_check: call_args takes ", paste(NULL_CHECK_CALL_ARGS, collapse = ", "), ", not ",
                        paste(dQuote(bad, FALSE), collapse = ", "), call. = FALSE)
  d = copy(as.data.table(feat))
  d[, cell := as.character(cell)]
  if (!"chrom" %in% names(d)) d[, chrom := region_chrom(region, class)]
  if (!"null_region" %in% names(d)) d[, null_region := TRUE]
  if (!"eligible" %in% names(d)) d[, eligible := TRUE]
  if (!"fold" %in% names(d) || anyNA(d$fold)) d[, fold := assign_folds(cell, params$n_folds, params$seed, if ("origin" %in% names(d)) origin else NULL)]
  d = d[eligible %in% TRUE]
  multiplets = intersect(as.character(multiplets), d$cell)
  auto = paste0("chr", 1:22)
  auto = auto[auto %in% (null_chroms %||% auto) & auto %in% d$chrom]
  num = as.integer(sub("^chr", "", auto))
  halves = list(odd = auto[num %% 2L == 1L], even = auto[num %% 2L == 0L])
  if (min(lengths(halves)) == 0) stop("null_selection_check: needs autosomes with odd and even numbers")
  sa0 = select_args[setdiff(names(select_args), "chroms")]
  # the run's state set (params$states_normal), for the selection as in caller_normal()
  if (!"states" %in% names(sa0))
    sa0$states = caller_states(normal_state_set(params, phasing, votes = any(d$n_hap > 0, na.rm = TRUE))$set, params)
  meas = list(); ins = list(); hv = list(); bys = list()
  # the two half passes repeat the warnings of the data (e.g. no allele votes, window columns): each text once per check
  once = warn_once()
  for (h in names(halves)) {
    sel_ch = halves[[h]]; oth = setdiff(auto, sel_ch)
    sel = withCallingHandlers(do.call(select_null_cells, c(list(feat_long = d, params = params, exclude = multiplets,
                                                                depth_model = depth_model, chroms = sel_ch), sa0)),
                              warning = once)
    d[, null_cell := cell %in% sel$null_cells]
    # a class whose null rows all lie on the other half (e.g. a tile class on one chromosome) has no threshold in this
    # pass: its rows are not measured here (call_s_comb NA), so caller_normal's "no threshold" warning is expected; a
    # half pass has about half the null rows of the run, so its few-null-rows warning is expected too
    r = withCallingHandlers(
      do.call(caller_normal, c(list(d, params = params, multiplets = multiplets, regions = regions, null_cells = "features",
                                    depth_model = depth_model, pool_classes = character(), null_chroms = sel_ch,
                                    phasing = phasing), call_args)),
      warning = function(w) {
        if (grepl("^caller_normal: (no threshold for|per-cell thresholds from fewer than)", conditionMessage(w)))
          invokeRestart("muffleWarning")
        once(w)
      })
    sc = r$scores
    k = !is.na(sc$call_s_comb)
    mrow = k & sc$null_cell %in% TRUE & sc$null_region %in% TRUE & sc$chrom %in% oth
    irow = k & sc$is_null %in% TRUE
    meas[[h]] = sc[mrow, .(n_rows = .N, n_exceed = sum(call_s_comb)), by = .(class, stratum = as.character(stratum))]
    ins[[h]] = sc[irow, .(insample_rows = .N, insample_exceed = sum(call_s_comb)), by = .(class, stratum = as.character(stratum))]
    # the measured rows by state: the label of the call row (else the best-scoring state) and its reportable flag
    ms = sc[mrow, .(class, stratum = as.character(stratum), state = state_comb, ex_ = call_s_comb, rp_ = FALSE)]
    cc = r$calls[level == "cell"]
    kc = match(paste(sc$cell, sc$region, sep = "\r")[mrow], paste(cc$cell, cc$region, sep = "\r"))
    hc = which(!is.na(kc))
    set(ms, i = hc, j = "state", value = as.character(cc$state[kc[hc]]))
    set(ms, i = hc, j = "rp_", value = (cc$called & cc$reportable)[kc[hc]] %in% TRUE)
    bys[[h]] = ms[, .(n_exceed = sum(ex_), n_reportable = sum(rp_)), by = .(class, stratum, state)]
    hv[[h]] = data.table(half = h, select_chroms = paste(sel_ch, collapse = ","), measure_chroms = paste(oth, collapse = ","),
                         n_cells = uniqueN(d$cell), n_null_cells = length(sel$null_cells))
  }
  agg = function(l, cols) {
    a = rbindlist(l)[, lapply(.SD, sum), by = .(class, stratum), .SDcols = cols]
    rbind(a, a[, c(list(stratum = "all"), lapply(.SD, sum)), by = class, .SDcols = cols])
  }
  m = agg(meas, c("n_rows", "n_exceed"))
  i = agg(ins, c("insample_rows", "insample_exceed"))
  out = merge(m, i, by = c("class", "stratum"), all = TRUE)
  for (cn in c("n_rows", "n_exceed", "insample_rows", "insample_exceed")) set(out, i = which(is.na(out[[cn]])), j = cn, value = 0L)
  # Clopper-Pearson bounds per 1,000
  a = (1 - conf) / 2
  cp_lo = function(k, n) fifelse(k > 0, 1000 * stats::qbeta(a, k, n - k + 1), 0)
  cp_hi = function(k, n) fifelse(n > k, 1000 * stats::qbeta(1 - a, k + 1, n - k), 1000)
  out[, `:=`(per_1000 = fifelse(n_rows > 0, 1000 * n_exceed / n_rows, NA_real_),
             lo_per_1000 = cp_lo(n_exceed, n_rows), hi_per_1000 = cp_hi(n_exceed, n_rows),
             nominal_per_1000 = 1000 * (1 - params$null_q),
             insample_per_1000 = fifelse(insample_rows > 0, 1000 * insample_exceed / insample_rows, NA_real_))]
  out[n_rows == 0, `:=`(lo_per_1000 = NA_real_, hi_per_1000 = NA_real_)]
  if (!is.null(false_calls) && nrow(false_calls)) {
    fc = as.data.table(false_calls)
    out[, cv_per_1000 := fc$per_1000[match(paste(class, stratum), paste(fc$class, fc$stratum))]]
  } else out[, cv_per_1000 := NA_real_]
  setcolorder(out, c("class", "stratum", "n_rows", "n_exceed", "per_1000", "lo_per_1000", "hi_per_1000", "nominal_per_1000",
                     "insample_rows", "insample_exceed", "insample_per_1000", "cv_per_1000"))
  out = out[order(match(class, region_classes()), stratum != "all", stratum)]
  setattr(out, "halves", rbindlist(hv))
  # by state: every state for every class x stratum of the table (0 where it has no exceedance; no rates without rows)
  bs = agg_states(rbindlist(bys))
  st = out[, .(state = c("loss", "gain", "cnloh")), by = .(class, stratum, n_rows)]
  st[bs, on = .(class, stratum, state), `:=`(n_exceed = i.n_exceed, n_reportable = i.n_reportable)]
  for (cn in c("n_exceed", "n_reportable")) set(st, i = which(is.na(st[[cn]])), j = cn, value = 0L)
  st[!class %in% call_policy("normal")[level == "cell", class], n_reportable := NA_integer_]
  st[, `:=`(per_1000 = 1000 * n_exceed / n_rows, lo_per_1000 = cp_lo(n_exceed, n_rows), hi_per_1000 = cp_hi(n_exceed, n_rows),
            reportable_per_1000 = 1000 * n_reportable / n_rows, lo_reportable_per_1000 = cp_lo(n_reportable, n_rows),
            hi_reportable_per_1000 = cp_hi(n_reportable, n_rows))]
  for (cn in grep("per_1000$", names(st), value = TRUE)) set(st, i = which(st$n_rows == 0), j = cn, value = NA_real_)
  setcolorder(st, c("class", "state", "stratum", "n_rows", "n_exceed", "per_1000", "lo_per_1000", "hi_per_1000",
                    "n_reportable", "reportable_per_1000", "lo_reportable_per_1000", "hi_reportable_per_1000"))
  st = st[order(match(class, region_classes()), match(state, c("loss", "gain", "cnloh")), stratum != "all", stratum)]
  setattr(out, "states", st[])
  out[]
}
# the arguments of caller_normal() that null_selection_check(call_args = ) takes: those that decide the label and the
# reportable flag of a call, none that changes a score or threshold
NULL_CHECK_CALL_ARGS = c("resolve_gains", "gain_min_dl", "gain_gate", "gain_gate_q", "loh_label", "loh_label_q", "gain_rule",
                         "gain_window_q", "gain_window_min", "gain_window_min2", "gain_at_arm", "loh_label_centre")
# counts of null_selection_check() by class x state x stratum, summed over the halves, with the rows of all strata
agg_states = function(b) {
  s = b[, .(n_exceed = sum(n_exceed), n_reportable = sum(n_reportable)), by = .(class, stratum, state)]
  rbind(s, b[, .(stratum = "all", n_exceed = sum(n_exceed), n_reportable = sum(n_reportable)), by = .(class, state)],
        use.names = TRUE)
}
utils::globalVariables(c("ex_", "rp_", "i.n_exceed", "i.n_reportable", "n_reportable", "reportable_per_1000",
                         "lo_reportable_per_1000", "hi_reportable_per_1000"))
utils::globalVariables(c("lo_per_1000", "hi_per_1000", "nominal_per_1000", "insample_per_1000", "cv_per_1000", "per_1000"))
