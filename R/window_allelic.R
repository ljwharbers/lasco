# window_allelic.R
# What: the windowed, orientation-free allele term of normal mode. Per cell x unit (one subwindow of at most
#       `win_size` bp x one phase set) the mirrored beta-binomial LLR of an imbalance f vs 1:1, summed per region;
#       the window columns of the long features table (`wal_f<fff>`, `n_win`; gain columns `wag_f<fff>` for the
#       per-cell window gain rule of caller_normal(), gain_rule "auto" / "window") and their note.
# Why: on chromosome-scale (hybrid) phasing the oriented per-cell allele sums cancel an imbalance private to one cell
#      at population-phase switches, so a cell with whole-chromosome LOH can go uncalled and even become a null cell
#      (seen in a COLO829BL lymphoblastoid sample). Inside a window the phase is reliable; across windows it is not
#      needed.
# Inputs: votes / atoms / regions of cell_features(). Outputs: per cell x region window LLRs (cell_features() writes
#         them into `long`; score_cells(window = ) and select_null_cells() use them).

utils::globalVariables(c("sw", "masked", "i.nA", "i.n", "n_win"))

#' Haplotype fractions of the windowed allele term
#'
#' The fractions at which [window_allelic_features()] evaluates its windowed LLR: `1 - eps` (the loss / CN-LOH rows of
#' the normal state set, always included, so that the scorer finds their column whatever `eps`) and `params$win_f`
#' (default 0.98). Only near-complete LOH is specific at window level: cells
#' of normal tissue show a mild chromosome-scale allelic skew (best window fraction 0.67-0.80 on many chromosomes in
#' the deepest cells of a normal thyroid sample), which a window term at gain fractions would call; at 0.98 no cell of
#' that sample has a chromosome with W > 10, while 99 % of the COLO829BL rows with W > 20 lie on ASCAT.sc-HP LOH
#' segments.
#' @param params [caller_defaults()] (`win_f`, `eps`)
#' @return sorted numeric vector
#' @export
win_f_grid = function(params = caller_defaults()) sort(unique(round(c(1 - params$eps, params$win_f), 6)))

#' Column name of the windowed allele LLR at fraction f
#' @param f haplotype fraction(s)
#' @return `wal_f<1000 f>` (e.g. `wal_f980` for 0.98, `wal_f667` for 2/3)
#' @export
win_col = function(f) sprintf("wal_f%03d", as.integer(round(1000 * f)))

#' Gain fractions of the windowed gain term
#'
#' The fractions at which [window_allelic_features()] also evaluates its windowed LLR for the per-cell window gain rule
#' (`caller_normal(gain_rule = "auto")`, the default, or `"window"`; [resolve_window_gain()]): `params$win_f_gain`,
#' `c(0.667, 0.75, 0.8)` by default; empty (`numeric()`) = no gain columns. A value
#' within 0.0005 of the major-haplotype fraction `a / (a + b)` of a copy-number configuration a:b (a > b >= 1,
#' a + b <= 8) is taken as that exact fraction, so `0.667` in a yaml file means 2/3. The gain rule uses
#' `c(2/3, 0.75, 0.8)` (2:1, 3:1, 4:1). These columns (`wag_f<fff>`, [win_gain_col()]) are separate from the `wal_f<fff>`
#' columns of [win_f_grid()]: the scores ([score_cells()] `window`) and the null-cell guard ([select_null_cells()]) never
#' read them.
#' @param params [caller_defaults()] (`win_f_gain`)
#' @return sorted numeric vector (empty when not set)
#' @keywords internal
win_gain_grid = function(params = caller_defaults()) {
  f = params$win_f_gain
  if (!length(f)) return(numeric())
  f = snap_gain_f(check_f_grid(f, "win_f_gain"))
  f = sort(unique(f))
  cn = win_gain_col(f)
  if (anyDuplicated(cn)) stop("params$win_f_gain: fractions ", paste(format(f), collapse = ", "), " share a column name (",
                              paste(cn, collapse = ", "), "); give fractions that differ in the third decimal", call. = FALSE)
  f
}

#' Column name of the windowed gain LLR at fraction f
#' @param f haplotype fraction(s)
#' @return `wag_f<1000 f>` (e.g. `wag_f667` for 2/3)
#' @keywords internal
win_gain_col = function(f) sprintf("wag_f%03d", as.integer(round(1000 * f)))

# the copy-number configurations a:b (a > b >= 1, a + b <= 8) and their exact major-haplotype fractions, one per fraction
gain_configs = function() {
  g = CJ(a = 2:7, b = 1:6)[a > b & a + b <= 8]
  g[, f := a / (a + b)]
  g = g[order(a + b)][!duplicated(round(f, 12))]
  g[order(f)]
}
utils::globalVariables(c("a", "b"))

# fractions within 5e-4 of a configuration's a / (a + b) snap to it (yaml 0.667 -> 2/3); others are kept
snap_gain_f = function(f) {
  g = gain_configs()
  vapply(f, function(x) { d = abs(g$f - x); if (min(d) < 5e-4) g$f[which.min(d)] else x }, numeric(1))
}

# nominal configuration "a:b" of a gain fraction: the configuration whose fraction is nearest
gain_config = function(f) {
  g = gain_configs()
  out = rep(NA_character_, length(f))
  ok = !is.na(f)
  out[ok] = vapply(f[ok], function(x) { k = which.min(abs(g$f - x)); paste0(g$a[k], ":", g$b[k]) }, character(1))
  out
}

# the fractions of gain window columns (`wag_f<fff>`), snapped as win_gain_grid() snaps them
gain_col_fraction = function(cols) snap_gain_f(as.numeric(sub("^wag_f", "", cols)) / 1000)

# the windowed substitution of one allelic row (score_cells(window = ), state_f()): "max" = the better of the oriented
# LLR `a` and the windowed LLR `w` where `w` exceeds `wmin`, "only" = `w`; where `w` is NA the oriented term stays
win_substitute = function(a, w, window = c("max", "only"), wmin = 0) {
  window = match.arg(window)
  ok = if (window == "max") !is.na(w) & w > wmin else !is.na(w)
  a[ok] = if (window == "max") pmax(a[ok], w[ok]) else w[ok]
  a
}

#' Mirrored beta-binomial LLR of one unit
#'
#' `log(0.5 BB(a; n, f) + 0.5 BB(a; n, 1 - f)) - log BB(a; n, 1/2)`: the evidence for an imbalance f in either
#' orientation against 1:1. A unit with n = 1 gives exactly 0.
#' @param a hap-A votes
#' @param n votes
#' @param f imbalance (major-haplotype fraction)
#' @param rho beta-binomial overdispersion
#' @param eps allele error floor
#' @return numeric vector
#' @export
mirrored_llr = function(a, n, f, rho, eps = 0.02) {
  l1 = bb_loglik(a, n, f, rho, eps); l2 = bb_loglik(a, n, 1 - f, rho, eps)
  log(0.5) + pmax(l1, l2) + log1p(exp(-abs(l1 - l2))) - bb_loglik(a, n, 0.5, rho, eps)
}

#' Window units of the votes
#'
#' Groups the atoms into subwindows (the `size` grid of each chromosome cut at every region start / end, so that each
#' region is a union of subwindows) and sums the votes per cell x subwindow x phase set: one unit is a stretch of at
#' most `size` bp in one phase set, inside which the phase is trusted.
#' @param votes votes table ([read_votes()])
#' @param atoms atoms table
#' @param regions regions table (the subwindows are cut at their boundaries; only their chromosomes are used)
#' @param size window size (bp)
#' @return list `units` (cell, sw, nA, n; units with n >= 1) and `windows` (sw, chrom, start, end)
#' @export
window_units = function(votes, atoms, regions, size = 1e6) {
  at = as.data.table(atoms); regions = as.data.table(regions)
  at = at[chrom %in% unique(regions$chrom)]
  sw_of = rep(NA_integer_, max(c(as.data.table(atoms)$atom, 0L)))
  wins = list(); off = 0L
  for (ch in unique(at$chrom)) {
    a = at[chrom == ch]
    hi = max(a$end)
    rr = regions[chrom == ch]
    cut = sort(unique(c(seq(0, hi, by = size), rr$start, rr$end[!is.na(rr$end)])))
    cut = cut[cut < hi]
    k = findInterval(a$start, cut)
    used = sort(unique(k))
    sw_of[a$atom] = off + match(k, used)
    wins[[ch]] = data.table(sw = off + seq_along(used), chrom = ch, start = cut[used], end = c(cut, hi)[used + 1])
    off = off + length(used)
  }
  w = rbindlist(wins)
  if (!nrow(w)) w = data.table(sw = integer(), chrom = character(), start = numeric(), end = numeric())
  v = as.data.table(votes)
  v = v[atom <= length(sw_of)]
  sw = sw_of[v$atom]
  ok = !is.na(sw)
  u = data.table(cell = v$cell[ok], sw = sw[ok], ps = v$ps[ok], nA = v$nA[ok], n = v$nA[ok] + v$nB[ok])
  u = u[, .(nA = sum(nA), n = sum(n)), by = .(cell, sw, ps)][n > 0]
  u[, ps := NULL]
  list(units = u[], windows = w[])
}

#' Windowed, orientation-free allele features per cell and region
#'
#' For each unit u of [window_units()] (one cell x subwindow of at most `params$win_size` bp x phase set) and each
#' fraction f of [win_f_grid()] (default 0.98: near-complete LOH), the mirrored beta-binomial LLR [mirrored_llr()]
#' `L_u(f) = log(0.5 BB(a_u; n_u, f) + 0.5 BB(a_u; n_u, 1 - f)) - log BB(a_u; n_u, 1/2)` (overdispersion `rho`,
#' allele error floor `eps`), summed over the units of each region: `W(f) = sum_u L_u(f)`. The phase is trusted only
#' inside a unit, so neither the orientation of the cell's haplotypes relative to other cells nor phase switches
#' between windows matter: an allelic imbalance private to one cell is visible on chromosome-scale (hybrid) phasing,
#' where the oriented chromosome sums of [allelic_features()] cancel it at population-phase switches. A unit with one
#' vote contributes exactly 0, and under the null model `E[exp W(f)] = 1`, so `P(W(f) > t) <= exp(-t)` (the null-cell
#' guard of [select_null_cells()]; the bound assumes independent votes inside a window, which holds well at f near 1
#' but not at gain fractions, see [win_f_grid()]).
#'
#' Needs phase sets that are reliable over a window: on block-only phasing a window holds many short unoriented
#' blocks and the units are blocks of one or two molecules (the per-block mirrored statistic, which has no power).
#' Subwindows whose votes over all cells have a shared allelic bias (`|f - 0.5| > params$win_bias_max` on at least
#' `params$win_bias_min_n` votes; germline CNV, mapping bias, imprinting) are left out. The same mask hides a clonal
#' LOH that more than about `2 x win_bias_max` (20 %) of the cells carry in one orientation of the population phase:
#' acceptable for the per-cell scores of normal mode, whose window term is for events of single cells. The pooled loss
#' and CN-LOH rows of [caller_normal()] also read this term on chromosome-scale phase sets ([pool_window_rows()]), so
#' such a high-prevalence shared LOH has no allele evidence in them on the masked subwindows. Only autosomes are scored
#' unless `params$win_chrx` (female chrX carries X-inactivation driven imbalance).
#'
#' With `params$win_f_gain` set ([win_gain_grid()]; 2/3, 3/4, 0.8 by default) the same units, rho and mask also give
#' `W(f)` at these gain fractions, in separate columns `wag_f<fff>` ([win_gain_col()]) for the per-cell window gain rule
#' of [caller_normal()] (`gain_rule = "auto"` or `"window"`, [resolve_window_gain()]): one more LLR evaluation per
#' fraction. The
#' `wal_f<fff>` columns are the same with or without them.
#' @param votes votes table
#' @param atoms atoms table
#' @param regions regions table (`allelic_ok` regions are used)
#' @param params [caller_defaults()] (`eps`, `win_f`, `win_size`, `win_bias_max`, `win_bias_min_n`, `win_chrx`, `seed`)
#' @param rho NULL (fitted: [fit_bb_rho()] on the units with n >= 2 of the null regions, at most 2e6 seeded units) or
#'   a value
#' @param exclude_atoms NULL or atom ids whose votes are dropped (allelic mask)
#' @param rho_gain NULL (the gain columns use `rho`, fitted or given) or the overdispersion of the gain columns
#'   `wag_f<fff>` only ([update_allelic_features()] passes the unmasked fit, so that the absolute thresholds of the
#'   window gain rule keep their scale under an allelic mask); the `wal_f<fff>` columns always use `rho`
#' @return data.table `cell` (index), `region`, `n_win` (units with n >= 2), one `wal_f<fff>` column per fraction of
#'   [win_f_grid()] ([win_col()]), then one `wag_f<fff>` column per fraction of [win_gain_grid()] (none with
#'   `win_f_gain` empty);
#'   regions without a unit of the cell are absent. Attributes: `rho`, `windows` (the
#'   subwindows with their pooled `nA`, `n`, `f` and `masked`), `f_grid`, `regions` (the regions in scope), and
#'   `f_gain` (the gain fractions) when they are set (with `rho_gain` given also `rho_gain`)
#' @export
window_allelic_features = function(votes, atoms, regions, params = caller_defaults(), rho = NULL, exclude_atoms = NULL,
                                   rho_gain = NULL) {
  regions = as.data.table(regions)
  if ("allelic_ok" %in% names(regions)) regions = regions[allelic_ok %in% TRUE]
  chroms = c(AUTOSOMES_CALLER, if (isTRUE(params$win_chrx)) "chrX")
  regions = regions[chrom %in% chroms]
  fg = win_f_grid(params)
  cols = win_col(fg)
  gg = win_gain_grid(params)                      # opt-in gain fractions: own columns (wag_f<fff>), same units / rho / mask
  gcols = win_gain_col(gg)
  if (!is.null(rho_gain) && (!is.numeric(rho_gain) || length(rho_gain) != 1 || is.na(rho_gain) || rho_gain < 0))
    stop("window_allelic_features: rho_gain must be NULL or one number >= 0")
  finish = function(o, rho, w = NULL) {
    setattr(o, "rho", rho); setattr(o, "windows", w); setattr(o, "f_grid", fg); setattr(o, "regions", regions$region)
    if (length(gg)) setattr(o, "f_gain", gg)
    if (length(gg) && !is.null(rho_gain)) setattr(o, "rho_gain", rho_gain)
    o[]
  }
  empty = function() {
    o = data.table(cell = integer(), region = character(), n_win = numeric())
    for (k in c(cols, gcols)) set(o, j = k, value = numeric())
    o
  }
  votes = as.data.table(votes)
  if (length(exclude_atoms)) votes = votes[!atom %in% exclude_atoms]
  if (!nrow(regions) || !nrow(votes)) return(finish(empty(), NA_real_))
  wu = window_units(votes, atoms, regions, size = params$win_size %||% 1e6)
  u = wu$units; w = wu$windows
  pw = u[, .(nA = sum(nA), n = sum(n)), by = sw]
  w[pw, `:=`(nA = i.nA, n = i.n), on = "sw"]
  w[is.na(n), `:=`(nA = 0, n = 0)]
  w[, f := fifelse(n > 0, nA / n, NA_real_)]
  w[, masked := !is.na(f) & n >= (params$win_bias_min_n %||% 50) & abs(f - 0.5) > (params$win_bias_max %||% 0.1)]
  u = u[n >= 2 & !sw %in% w$sw[w$masked]]
  # subwindow -> region (start-inside rule) per layer of non-overlapping regions
  map = atom_region_map(w[, .(atom = sw, chrom, start, end)], regions)
  if (is.null(rho)) {
    nullsw = if ("null_region" %in% names(regions)) unique(map$atom[regions$null_region[map$ri] %in% TRUE]) else w$sw
    s = u[sw %in% nullsw]
    if (!nrow(s)) s = u
    rng = rng_save(); on.exit(rng_restore(rng), add = TRUE)
    set.seed(params$seed %||% 1)
    s = s[sample.int(.N, min(.N, 2e6))]
    rho = if (nrow(s)) fit_bb_rho(s$nA, s$n) else NA_real_
    rm(s)
  }
  if (!nrow(u) || is.na(rho)) return(finish(empty(), rho, w))
  eps = params$eps
  # the gain fractions at rho_gain when given (the allelic mask keeps the unmasked rho for them), else at rho
  rg = rho_gain %||% rho
  fr = c(fg, gg); rr = c(rep(rho, length(fg)), rep(rg, length(gg)))
  L = vapply(seq_along(fr), function(i) mirrored_llr(u$nA, u$n, fr[i], rr[i], eps), numeric(nrow(u)))
  if (!is.matrix(L)) L = matrix(L, nrow = nrow(u))
  colnames(L) = c(cols, gcols)
  out = lapply(sort(unique(map$layer)), function(l) {
    ml = map[layer == l]
    ri = ml$ri[match(u$sw, ml$atom)]
    sel = which(!is.na(ri))
    if (!length(sel)) return(NULL)
    agg = data.table(cell = u$cell[sel], ri = ri[sel], L[sel, , drop = FALSE])
    agg[, c(list(n_win = as.numeric(.N)), lapply(.SD, sum)), by = .(cell, ri), .SDcols = c(cols, gcols)]
  })
  o = rbindlist(out)
  if (!nrow(o)) return(finish(empty(), rho, w))
  o[, region := regions$region[ri]][, ri := NULL]
  o[, cell := as.integer(cell)]
  setcolorder(o, c("cell", "region", "n_win", cols, gcols))
  finish(o, rho, w)
}

# `params$win_allelic` checked: TRUE, FALSE (also "true" / "false", any case) or "auto" (any case; unset = "auto");
# any other value stops (it used to behave as "auto" silently)
check_win_allelic = function(params) {
  wa = params$win_allelic %||% "auto"
  if (length(wa) == 1L && !is.na(wa)) {
    if (is.logical(wa)) return(wa)
    if (is.character(wa)) {
      w = tolower(wa)
      if (w %in% c("true", "false")) return(w == "true")
      if (w == "auto") return("auto")
    }
  }
  stop("params$win_allelic must be TRUE, FALSE or \"auto\", not '", paste(format(wa), collapse = ", "), "'", call. = FALSE)
}

# whether the windowed allele term is computed for a features run: `params$win_allelic` "auto" (= chromosome-scale
# orientation), TRUE (always) or FALSE (never)
win_allelic_on = function(params, orientation) {
  wa = check_win_allelic(params)
  if (is.logical(wa)) return(wa)
  identical(unname(orientation), "chromosome")
}

# writes the window columns into the long features table (by reference): regions in the window scope get 0 where the
# cell has no unit (no evidence), regions out of scope NA (the scorer falls back to the oriented term there)
add_window_columns = function(long, wa, cells) {
  cols = c("n_win", win_col(attr(wa, "f_grid")), if (length(attr(wa, "f_gain"))) win_gain_col(attr(wa, "f_gain")))
  scope = long$region %in% attr(wa, "regions")
  k = match(paste(long$cell, long$region), paste(cells[wa$cell], wa$region))
  for (cn in cols) {
    v = as.numeric(wa[[cn]])[k]
    set(long, j = cn, value = fifelse(scope, fifelse(is.na(v), 0, v), NA_real_))
  }
  invisible(long)
}

# drops the window columns of a long features table (by reference)
drop_window_columns = function(long) {
  cols = intersect(c("n_win", grep("^wa[lg]_f[0-9]+$", names(long), value = TRUE)), names(long))
  if (length(cols)) long[, (cols) := NULL]
  invisible(long)
}

# the note of the windowed allele term of a features run
win_allelic_note = function(wa, params) {
  w = attr(wa, "windows")
  fgn = attr(wa, "f_gain")
  sprintf("windowed allele term: %s bp units, rho %.4g, f %s; %d of %d subwindows masked for shared bias (|f - 0.5| > %s on >= %s votes); %s%s",
          format(params$win_size %||% 1e6, scientific = FALSE), attr(wa, "rho"), paste(round(attr(wa, "f_grid"), 3), collapse = "/"),
          if (is.null(w)) 0L else sum(w$masked), if (is.null(w)) 0L else nrow(w), format(params$win_bias_max %||% 0.1),
          format(params$win_bias_min_n %||% 50), if (isTRUE(params$win_chrx)) "autosomes and chrX" else "autosomes only",
          if (length(fgn)) sprintf("; gain fractions %s (columns %s, for the window gain rule)", paste(round(fgn, 3), collapse = "/"),
                                   paste(win_gain_col(fgn), collapse = ", ")) else "")
}

# the guard statistic per row: the largest window LLR over the fraction grid (-Inf where no window column / NA)
win_guard_stat = function(d, params = caller_defaults()) {
  wc = intersect(win_col(win_f_grid(params)), names(d))
  if (!length(wc)) return(NULL)
  W = lapply(wc, function(k) fifelse(is.na(d[[k]]), -Inf, as.numeric(d[[k]])))
  list(stat = if (length(W) == 1) W[[1]] else do.call(pmax, W), n_f = length(wc))
}
