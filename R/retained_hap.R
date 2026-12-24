# retained_hap.R
# What: the retained homolog of the per-cell loss and CN-LOH events of a normal-mode run (events.tsv columns
#       retained_hap, retained_frac, retained_votes): the haplotype of the phasing input (A / B) with more votes in the
#       event's top region, named when the event's votes lie in one phase set and their fraction is decisive.
# Used by: call_scn() (normal mode, after event_fdr()).

#' Retained homolog of the per-cell loss and CN-LOH events (normal mode)
#'
#' A loss (1:0) or CN-LOH (2:0) of a cell keeps one homolog. With chromosome-scale phasing the allele features count
#' the molecule votes of the two haplotypes of the phasing input as they are (orientation `chromosome`, `orient`
#' `"anchored"` in the features): `nA` the votes of haplotype A, the first allele of the phased genotype (`GT` `0|1`:
#' the reference allele; `1|0`: the alternative allele) in the phasing VCF the extractor read, `nB` those of haplotype
#' B, the second allele (fragment `hap` 1 and 2 of the extraction). The retained homolog is the haplotype with more
#' votes in the event's top region (the region that gives the event's extent). Cells that retain the same homolog of a
#' region have fractions on the same side of 0.5, also when switch errors of a population phase pull every cell's
#' fraction towards 0.5 alike; the labels A and B are comparable between cells of one run (one phasing input), not
#' between runs on different phasing inputs.
#'
#' **Limit: phase switches are not corrected.** On a chromosome-scale phase with switch errors "A" stands for different
#' physical homologs in different parts of a chromosome. The switches come from the phasing input, so all cells share
#' them: labels are comparable between cells for the same top region, but not between regions on different sides of a
#' switch, or regions that cover it to a different extent (an arm and a tile of it). A switch inside the top region
#' also pulls the fraction towards 0.5 and can leave the event without a label (e.g. a switch between the arms for a
#' whole-chromosome event). To compare the retained homolog of
#' events of different extent, orient the votes at the switches shared by the cells first; this function does not.
#'
#' Per cell-level event of state `loss` or `cnloh`:
#'   * `retained_votes` the votes of the cell in the top region (`n_hap` of the features) and `retained_frac` the
#'     fraction of them on the haplotype with more votes (0.5 to 1), when the top region's allele features are
#'     anchored (chromosome orientation) and carry votes, and the cell's votes in the event's extent (molecule start
#'     inside `[start, end)`) lie in one phase set: the largest phase set holds at least `frac` of them (0.9, the
#'     vote share of [detect_phasing()] and [phasing_by_chrom()]). NA otherwise: block-phased input (oriented by a
#'     pseudobulk, `orient` `"pseudobulk"` / `"clone"`, or mirrored), an event over several phase sets (e.g. an
#'     unphased centromere gap between two arm phase sets), no votes, or no votes table to check;
#'   * `retained_hap` `"A"` or `"B"`, the haplotype with more votes, when the fraction is decisive: the two-sided
#'     p-value of the vote count of haplotype A under the beta-binomial null of a balanced region (fraction 0.5, the
#'     run's allelic overdispersion `rho`) is below `p` (`params$retained_p`, 0.01); NA otherwise.
#' Gains, events of other levels (pools) and depth-only regions get NA in all three.
#' @param events events table ([consolidate_calls()], [event_fdr()]: `level`, `cell`, `chrom`, `start`, `end`,
#'   `state`, `top_region`)
#' @param long features long table (`cell`, `region`, `nA`, `n_hap`; `orient` when present)
#' @param votes,atoms the features' votes (`cell` = index into `cells`) and atoms; NULL = phase sets not checked, so
#'   every in-scope event is NA (a note says so)
#' @param cells the features' cell barcodes in the order the votes' `cell` indexes
#' @param rho allelic overdispersion of the run (`null_fit$rho`); NA or 0 = binomial
#' @param p p-value below which the haplotype with more votes is named (`params$retained_p`)
#' @param frac vote share the largest phase set must hold in the event's extent
#' @param orientation the features' orientation (`features$phasing["orientation"]`), used when `long` has no `orient`
#' @return `events` with `retained_hap`, `retained_frac`, `retained_votes` appended; attribute `note` (a run note)
#' @keywords internal
retained_homolog = function(events, long, votes = NULL, atoms = NULL, cells = NULL, rho = 0, p = 0.01, frac = 0.9,
                            orientation = NA_character_) {
  ev = copy(as.data.table(events))
  for (cn in c("retained_hap", "retained_frac", "retained_votes")) if (cn %in% names(ev)) set(ev, j = cn, value = NULL)
  ev[, `:=`(retained_hap = NA_character_, retained_frac = NA_real_, retained_votes = NA_real_)]
  note = function(txt) { setattr(ev, "note", txt); ev[] }
  if (!nrow(ev)) return(note(NULL))
  if (!is.numeric(p) || length(p) != 1 || is.na(p) || p <= 0 || p >= 1) stop("retained_homolog: p must be one number in (0, 1)")
  rho = if (is.null(rho) || is.na(rho) || rho < 0) 0 else rho
  i = which(ev$level == "cell" & ev$state %in% c("loss", "cnloh"))
  if (!length(i)) return(note(NULL))
  lg = as.data.table(long)
  k = match(paste(ev$cell[i], ev$top_region[i], sep = "\r"), paste(as.character(lg$cell), lg$region, sep = "\r"))
  nA = as.numeric(lg$nA[k]); n = as.numeric(lg$n_hap[k])
  orient = if ("orient" %in% names(lg)) as.character(lg$orient[k]) else
    rep(if (identical(unname(orientation), "chromosome")) "anchored" else NA_character_, length(i))
  anch = orient %in% "anchored" & !is.na(n) & n > 0
  # the phase-set structure of the event's extent: the largest phase set's share of the cell's votes there
  share = rep(NA_real_, length(i))
  have_votes = !is.null(votes) && !is.null(atoms) && !is.null(cells)
  if (have_votes && any(anch)) share[anch] = event_ps_share(ev[i[anch]], votes, atoms, cells)
  one_ps = anch & (share >= frac) %in% TRUE
  j = i[one_ps]
  if (length(j)) {
    a = nA[one_ps]; m = n[one_ps]
    pv = bb_balanced_p(round(a), round(m), rho)
    set(ev, i = j, j = "retained_votes", value = m)
    set(ev, i = j, j = "retained_frac", value = pmax(a, m - a) / m)
    set(ev, i = j, j = "retained_hap", value = fifelse(pv < p & a != m - a, fifelse(a > m - a, "A", "B"), NA_character_))
  }
  hap = ev$retained_hap[i]
  note(sprintf(paste("retained homolog of the %d per-cell loss / CN-LOH events (haplotype A / B of the phasing input; named",
                     "when the event's votes lie in one phase set (largest set >= %g of them) and the beta-binomial p of a",
                     "balanced fraction is below %g): A %d, B %d, not decisive %d, not one phase set %d, no anchored votes",
                     "(block-phased or depth-only) %d%s"),
               length(i), frac, p, sum(hap %in% "A"), sum(hap %in% "B"), sum(one_ps & is.na(hap)), sum(anch & !one_ps),
               sum(!anch), if (!have_votes && any(anch)) " (no votes table: phase sets not checked)" else ""))
}

# Two-sided p-value of `a` votes of haplotype A among `n` under the beta-binomial with mean 0.5 and overdispersion rho
# (binomial for rho 0): the probability of counts at least as far from n / 2
bb_balanced_p = function(a, n, rho = 0) {
  vapply(seq_along(a), function(t) {
    if (is.na(a[t]) || is.na(n[t]) || n[t] <= 0) return(NA_real_)
    kk = 0:n[t]
    d = exp(bb_loglik(kk, n[t], 0.5, rho, eps = 0))
    min(1, sum(d[abs(kk - n[t] / 2) >= abs(a[t] - n[t] / 2) - 1e-9]) / sum(d))
  }, numeric(1))
}

# Per event (rows of `ev`: cell, chrom, start, end), the share of the cell's votes in [start, end) (molecule start
# inside, as the allele features count them) held by its largest phase set; NA without votes there or coordinates
event_ps_share = function(ev, votes, atoms, cells) {
  out = rep(NA_real_, nrow(ev))
  ci = match(as.character(ev$cell), as.character(cells))
  ok = which(!is.na(ci) & !is.na(ev$start) & !is.na(ev$end))
  if (!length(ok)) return(out)
  at = as.data.table(atoms)
  v = as.data.table(votes)[cell %in% unique(ci[ok])]
  if (!nrow(v)) return(out)
  ka = match(v$atom, at$atom)
  va = data.table(cell = v$cell, chrom = at$chrom[ka], astart = as.numeric(at$start[ka]), ps = v$ps, n = v$nA + v$nB)
  q = data.table(eid = ok, cell = ci[ok], chrom = as.character(ev$chrom[ok]), s = as.numeric(ev$start[ok]), e = as.numeric(ev$end[ok]))
  j = va[q, on = .(cell, chrom, astart >= s, astart < e), nomatch = NULL, .(eid, ps, n)]
  if (!nrow(j)) return(out)
  t = j[, .(n = sum(n)), by = .(eid, ps)][, .(share = max(n) / sum(n), tot = sum(n)), by = eid]
  t = t[tot > 0]
  out[t$eid] = t$share
  out
}
utils::globalVariables(c("retained_hap", "retained_frac", "retained_votes", "astart", "eid", "tot", "share"))
