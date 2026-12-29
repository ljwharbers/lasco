# caller_core.R
# What: the shared foundation of the copy-number caller: default parameters, the depth stratum, the two channel
#       log-likelihood primitives (depth location shift under a Student-t or
#       Gaussian null; oriented beta-binomial allele LLR vs 1:1), the null fits
#       (location-scale t per class x stratum; beta-binomial rho), schema
#       validators for the tables the caller modules exchange, the `lasco`
#       result object and the tile naming rule.
# Why: the feature step (features.R), the scorer (caller.R), the tumour mode (clones_*.R) and the
#      pipeline (call_scn.R) share these definitions so that every part scores, thresholds and names
#      regions the same way. The primitives are tested for exact parity with an independent reference
#      implementation of the scorer in the tests (tests/testthat/helper-refscorer.R).
# Inputs: vectors / data.tables (schemas in vignette("lasco-outputs", package = "lasco")).
# Outputs: vectors, data.tables, `lasco` objects.

utils::globalVariables(c("z", "t_m", "t_s", "t_df", "snp1", "rho", "n_rows", "nA_", "n_", "ok_", "weight", "stat", "stat_min"))

# ---- defaults --------------------------------------------------------------------------------------

#' Default parameters of the copy-number caller
#'
#' One named list shared by all parts of the caller. The calibrated values (`shifts`, `null_q`, the depth
#' strata) were set on SPLONGGET normal-tissue and tumour data; see the notes per entry.
#' @return named list:
#'   * `null_q` threshold quantile of the null score (0.999, type 7: 1 false call per 1,000 null cell-regions);
#'     calls need score `>` threshold (strict, not `>=`);
#'   * `eps` allele error floor of the beta-binomial (0.02);
#'   * `mol_gap` fragments of one cell closer than this (bp) are one molecule (2000; the default of
#'     [cell_features()] `mol_gap`);
#'   * `mol_split_ps` split molecules by phase set (FALSE): a molecule whose fragments lie in different phase sets
#'     (across a phase-block junction) gives one vote per phase set instead of one vote under the phase set of its
#'     first fragment ([collapse_molecules()] `split_ps`);
#'   * `votes_clean` votes from clean fragments only (FALSE): fragments with the blacklist bit in `flags` (the
#'     fragments the extractor leaves out of the depth layers) do not vote ([read_votes()] `clean`);
#'   * `gc_method` estimator of the per-cell GC trend of the `model` depth normalisation (tumour mode;
#'     [normalise_depth()]): `"lowess"` (per-bin log ratios; biased in a depth-dependent way at low depth) or
#'     `"ratio"` (opt-in: ratio of sums over GC quantile groups). Read by [cell_features()], so precomputed
#'     features keep the estimator they were built with;
#'   * `sd_floor` floor of the per-cell null SD of the window log2 ratio (0.05);
#'   * `strata_breaks` / `strata_labels` depth strata on clean fragments per cell
#'     (`<20k`, `20-50k`, `>=50k`);
#'   * `shifts` log2 depth shifts of loss (-0.98) and gain (+0.57) (calibrated on depth-only spike-ins in normal tissue);
#'   * `k_amp` uncalibrated depth shift factor for cn >= 4: shift = `k_amp * log2(cn / 2)`;
#'   * `f_att` attenuated major-haplotype fractions of a 1:0 / 2:0 state (tumour mode, [caller_states()] `tumour`);
#'   * `states_normal` state set of normal mode ([caller_normal()]): `"normal"` (default; loss 1:0 and CN-LOH 2:0 at
#'     a major-haplotype fraction of `1 - eps`), `"normal_att"` (opt-in: loss and CN-LOH over the grid `f_att_normal`)
#'     or `"auto"` (`normal_att` when the features' phasing regime is `chromosome`, i.e. merged chromosome-scale
#'     phase sets, else `normal`; [normal_state_set()]). On merged phase sets switch errors pull the oriented
#'     fraction of a real loss / CN-LOH toward 0.5, where the gain rows (2/3, 3/4) fit better than 1:0 at 0.98 and
#'     the event is labelled a gain (and then dropped as an arm gain or a gain without depth support).
#'     `normal_att` keeps such events as losses / CN-LOH, at the price of more false loss / CN-LOH labels on null
#'     cells and some gain recall (its loss / CN-LOH rows overlap the gain fractions). No attenuation-aware grid
#'     tested so far keeps false arm losses within the benchmark's target, which is why it is not the default.
#'     With the windowed allele term (`win_score`, window columns `wal_f<fff>` in the features) the substitution
#'     stays per allelic row and keyed by fraction: only rows whose fraction has a window column (`1 - eps` and
#'     `win_f`, [win_f_grid()]; by default the 0.98 loss / CN-LOH rows) take the better of the oriented and the
#'     windowed LLR, and the attenuated rows keep the oriented term. The two address the same loss of signal in two
#'     ways: the grid fits the attenuated oriented sum of an event shared by many cells, the windowed term (phase
#'     trusted only inside a window) measures near-complete LOH without orientation and is not attenuated, so it is
#'     not evaluated at the attenuated fractions (it is not specific below 0.98 in normal tissue). A loss / CN-LOH
#'     score is the best of all its rows, and `f_state` names the row that won as scored (0.98 when the windowed
#'     LLR carried it). The null-cell guard (`null_win_guard`) does not depend on the state set;
#'   * `f_att_normal` major-haplotype fractions of the 1:0 / 2:0 rows of `normal_att` (0.70, 0.80, 0.90, 0.98: the
#'     lowest point reaches a loss whose imbalance keeps about 40 % of its excess over 0.5 after switch errors,
#'     0.5 + 0.42 x 0.48; points below the gain fraction 2/3 fit the null and the gains and are left out); `1 - eps`
#'     is always added, so `normal_att` contains the rows of `normal`;
#'   * `tile_sizes` named tile sizes (bp);
#'   * `n_folds` cross-validation folds of the null thresholds (4);
#'   * `n_pool` cells per pool (20);
#'   * `chrx_centromere` chrX centromere (bp, hg38) for female chrX arms;
#'   * `haploid_model` one-copy model of the male sex chromosomes in normal mode: `"auto"` (the default; on for a
#'     male sample in normal mode, off otherwise), TRUE or FALSE (FALSE, the default up to lasco 0.2.2, is the
#'     two-copy model of those versions; TRUE for a female sample or in tumour mode is ignored, with a note or a
#'     warning). [call_scn()] resolves `"auto"` from the sex and the mode and records the value it used (TRUE / FALSE)
#'     in the result's `params` and `params.yaml`; [cell_features()] resolves it from the sex and the normalisation (on
#'     for a male sample with `celltype` or `loo`), [caller_normal()] from the features (on when they carry one-copy
#'     rows, `ploidy` 1), as do the lower-level scorers ([score_cells()], [event_fdr()]). Why it is the default: a male chrX row has no allele term, so with the two-copy states any positive depth
#'     LLR is a call (a call needs a score above both its threshold and 0, and the null thresholds, set on autosomal
#'     rows whose balanced alleles count against every state, are below 0). The gain LLR turns positive at half the
#'     gain shift and the loss LLR at half the larger loss shift, so depth noise on the single chrX is called mostly as
#'     gains. With the model on, the usable chrY bins enter the features (depth only, expected depth from the same-sample
#'     pseudobulk with the cell's size factor of the other bins, so one copy is neutral), regions of male chrX / chrY
#'     get `ploidy` 1 and are scored with `haploid_shifts` and a one-sided depth term ([ll_depth_shift()]
#'     `one_sided`), and their per-cell thresholds come from the autosomal null rows scored the same way (`haploid_thr`). Loss of Y and male X
#'     gains / losses become callable per cell. chrY has chromosome and tile regions only (the bundled centromere
#'     table has no chrY row, and Yp is mostly PAR1 / X-transposed sequence);
#'   * `haploid_shifts` log2 depth shifts of a complete loss (1 -> 0 copies, -6.16) and a gain (1 -> 2 copies, +0.98) on a
#'     one-copy region: the theoretical copy ratios 0 and 2 attenuated as the diploid `shifts` are (a diploid shift
#'     s of theoretical ratio r gives the fraction a = (2^s - 1) / (r - 1); a = 0.986 for loss, 0.969 for gain;
#'     haploid shift = log2(1 + a (r_haploid - 1))). Per row the shift is the log2 ratio of the expected count at that
#'     shift with the pseudocount of the features, `log2((2^h e + 0.5) / (e + 0.5))`, so a complete loss of a region
#'     with few expected fragments still reaches it;
#'   * `haploid_thr` with `haploid_model`: the per-cell thresholds of the one-copy rows come from the autosomal null rows
#'     scored depth-only as one-copy rows (same t null, one-sided term; [haploid_thresholds()]); FALSE: the autosomal
#'     `s_comb` thresholds, which do not fit depth-only rows (TRUE);
#'   * `haploid_scale` with `haploid_model`: the one-copy rows are scored on the autosomal null scale, their z divided
#'     by the robust ratio of their null spread to the autosomal one per sex chromosome x `sd_class`
#'     ([haploid_z_scale()]; half the fragments and chrY mappability widen it) (TRUE);
#'   * `acrocentric_p` arms without unique sequence, never regions;
#'   * `min_null_rows` fewer null rows than this in a class x stratum fall back to the pooled threshold (5000);
#'   * `tabix` path of the tabix binary ("" = the `tabix` on the PATH; none = the R fallback); `seed` RNG seed (1);
#'   * `calib` per-cell calibration of normal mode: `"class"` (one Student-t null and one threshold per
#'     class x stratum, the default design) or `"votes"` (opt-in: thresholds per class x stratum x vote stratum
#'     `hstratum`, bins of the allele votes n_hap; [vote_bins()]);
#'   * `vote_bins` maximal number of n_hap bins per class x stratum of the vote calibration (4; fewer when
#'     the class x stratum has fewer than `vote_bins x min_null_rows` null rows with votes);
#'   * `calib_rho` allelic overdispersion of the normal-mode scores: `"global"` (one rho on the null arm
#'     rows) or `"chrom"` (opt-in: per chromosome, shrunk to the global; [rho_by_chrom()]);
#'   * `rho_chrom_k` shrinkage pseudo-count of the per-chromosome rho (100 null arm rows; a chromosome with ~4,000
#'     null rows keeps ~98 % of its own estimate);
#'   * `mask_allelic` data-driven allelic tile mask in normal mode ([allelic_noisy_tiles()], `call_scn()`): the
#'     votes of 5 Mb tiles whose null overdispersion is an outlier are left out of the allele features (FALSE);
#'   * `mask_rho_mad` mask threshold in MADs of log tile rho (2);
#'   * `mask_min_votes` minimal mean votes per null row for a tile to be assessed (3);
#'   * `mask_f0` shared-bias allelic tile mask in normal mode ([allelic_noisy_tiles()], `call_scn()`): the votes
#'     of 5 Mb tiles whose vote-weighted null-cell haplotype fraction f0 is off 0.5 in an outlying way are left
#'     out of the allele features (FALSE; independent of `mask_allelic`, both on = the union of the two masks;
#'     [allelic_bias_tiles()] shows the per-tile fractions before calling); a real clonal event whose carriers
#'     remain among the null cells can be masked too, so read the masked tiles in the run notes; not applied
#'     under `mirrored` orientation (noted and warned);
#'   * `mask_f0_mad` bias threshold in MADs of `|f0 - 0.5|` over the assessed tiles (3);
#'   * `mask_f0_min` minimal `|f0 - 0.5|` of a masked tile (0.03);
#'   * `pool_sex_thr` males: the sex chromosomes get their own pooled threshold group (class x autosome / X / Y)
#'     with the class threshold as fallback (TRUE; no effect in females);
#'   * `pool_events` normal mode: call named `event` regions (no null rows of their own) also in pools (FALSE). Off,
#'     their pools are scored but get no threshold and are never called; their per-cell calls are not affected.
#'     On (experimental): their pools are standardised with the class-median scale of their `sd_class` and
#'     thresholded with its pooled threshold, which is not calibrated per event (the null pooled score of a region
#'     depends on its own vote count, which the per-region scale of [pool_scale()] corrects for);
#'   * `pool_tail_q` pooled per-region tail calibration ([pool_scale()]): quantile of the region-standardised
#'     null pools compared with the class (0 = off; e.g. 0.99);
#'   * `pool_tail_k` shrinkage pseudo-count of the pooled tail factor (30 effective pools);
#'   * `pool_tail_xfit` cross-fit the pooled tail ([pooled_thresholds()]): the region scale and the
#'     threshold are estimated on pools of two disjoint halves of the null cells (TRUE);
#'   * `depth_noise_k` normal mode, the `noisy_depth` flag of the cells table ([cell_depth_noise()]): a cell is flagged
#'     when the log of its arm-level depth noise (`depth_noise`, the cell's `sd_null` of the arm class) is above the
#'     median plus `depth_noise_k` robust SDs (MAD) of the log over the cells of its depth stratum (3). A flag only: no
#'     cell is dropped and no call changes;
#'   * `depth_noise_min_cells` the fewest cells with a measure that a depth stratum needs to be its own reference (the
#'     cells of a smaller stratum are compared with all cells of the run); a run with fewer gets `noisy_depth` NA (30);
#'   * `win_allelic` windowed, orientation-free allele term of [cell_features()] ([window_allelic_features()]):
#'     `"auto"` (computed with chromosome-scale, i.e. hybrid, phasing), TRUE (always) or FALSE (never); any other value
#'     stops;
#'   * `win_size` window size of that term (1e6 bp): the phase is trusted only inside one window x phase set;
#'   * `win_f` fractions of the windowed term in addition to `1 - eps` (the loss / CN-LOH rows, always included); 0.98
#'     by default (= `1 - eps`); gain fractions are not specific at window level ([win_f_grid()]);
#'   * `win_f_gain` gain fractions of a separate windowed term (columns `wag_f<fff>`, [win_gain_grid()]), used only by
#'     the per-cell window gain rule of normal mode (`caller_normal(gain_rule = "auto")`, the default, or `"window"`;
#'     [resolve_window_gain()]): `c(0.667, 0.75, 0.8)` by default, the fractions of 2:1, 3:1 and 4:1 (a value within
#'     0.0005 of the fraction `a / (a + b)` of a copy-number configuration a:b is taken as that exact fraction, so 0.667
#'     is 2/3), computed whenever the windowed term is (chromosome-scale phasing); empty (`numeric()`, yaml `[]`) = not
#'     computed, as in earlier versions (the gain rule `"auto"` then falls back to the score rule). Tumour mode
#'     ([call_scn()]) never computes them. The `wal_f<fff>` columns, the scores and the null-cell guard do not use it;
#'   * `win_bias_max`, `win_bias_min_n` windows whose haplotype fraction pooled over all cells is off 0.5 by more than
#'     `win_bias_max` (0.1) on at least `win_bias_min_n` (50) votes are left out (shared allelic bias);
#'   * `win_chrx` also score chrX with the windowed term (FALSE: female X-inactivation gives per-cell imbalance);
#'   * `win_score` per-cell allele term of normal mode ([score_cells()] `window`): `"none"` (oriented), `"max"` (the
#'     better of the oriented and the windowed LLR) or `"only"` (windowed); without window columns in the features the
#'     oriented term is used ("max");
#'   * `win_min` with `win_score = "max"`, the windowed LLR replaces the oriented one only above this value (15; under
#'     the null model `P(W > 15) <= 3e-7` per row): weak window values of normal cells (W 5-11 on balanced rows of
#'     shallow cells of a normal thyroid sample) otherwise displace the per-row null budget, while LOH gives W in the tens to hundreds;
#'   * `null_win_guard` null-cell selection ([select_null_cells()]): cells with a windowed allele LLR above the
#'     `exp(-t)` bound at the selection quantile on a chromosome or arm row are never null cells (TRUE);
#'   * `phase_span` tumour mode: cap on the length of the phase sets. [call_scn()] in tumour mode replaces each phase
#'     set of the capped chromosomes by its chunks of that length ([cap_phase_span()]) before the phasing regime is
#'     detected and the allele features are oriented, so that the phase of a chromosome-scale (hybrid) phase set is
#'     trusted over at most that length: its population phase has switch errors, which a chromosome-wide orientation
#'     turns into a loss of allelic signal and clone discovery into one clone. Values: `"auto"` (the default) caps at
#'     1e5 bp (about the size of read-backed blocks) the chromosomes whose own phasing regime is chromosome-scale
#'     ([phasing_by_chrom()]: at most 2 phase sets hold 90 % of the chromosome's votes) and leaves block-phased
#'     chromosomes as they are, so block-phased input is not changed; a chromosome with so few votes that at most 2
#'     phase sets hold 90 % of them counts as chromosome-scale and is capped too. One positive number caps every
#'     chromosome at that span (bp). `"off"`, `NULL` or `Inf`: no cap (the behaviour before the parameter; `"off"` is
#'     the yaml and command-line form, since a yaml `null` keeps the default, and a list without the key, e.g. after
#'     `params$phase_span = NULL`, is filled with the default `"auto"`). Normal mode ignores it (an explicit number
#'     gives a run note);
#'   * `event_min_overlap` normal mode: two called regions of one cell (or pool), chromosome and state are one event
#'     when the smaller lies within the larger or overlaps it by at least this fraction of its own length (0.5); the
#'     event keeps the extent and scores of the larger ([consolidate_calls()] `min_overlap`). 1 = nested regions only
#'     (the rule of earlier versions), 0 = any overlap. At 0.5 a 50 Mb tile across a centromere that lies mostly in
#'     an arm called with the same state is part of the arm's event, and one that lies mostly in the other arm stays
#'     an event of its own; a 20 Mb tile across a 50 Mb tile boundary (half in each) joins a called 50 Mb tile.
#'     Tumour mode merges nested calls only;
#'   * `retained_p` normal mode, the retained homolog of a per-cell loss or CN-LOH event (`retained_hap` of
#'     `events.tsv`, [call_scn()]): the haplotype with more votes in the event's top region is named only when the
#'     two-sided beta-binomial p-value of its vote count against a balanced fraction of 0.5 (with the run's allelic
#'     rho) is below this value (0.01);
#'   * `null_max_rho`, `allow_null_share` tumour mode without flagged null cells ([tumour_null_fit()]): a rho of the
#'     input null above `null_max_rho` (0.1) is not one of normal cells, and the run stops, because the cells the null is
#'     fitted on (the selected ones, or all cells when no selection is stable) most likely include the tumour. 0.1 is a
#'     standard deviation of the haplotype fraction of 0.16, about the shift of one extra copy (1/6) in every cell; in
#'     stored runs the normal cells of seven samples gave rho 0.0003 to 0.09, a cell line called with no or up to 11 %
#'     unflagged normal cells 0.32 to 0.39 (unless the selection found the normal cells: 0.0015). `Inf` = never
#'     stop. `allow_null_share` TRUE (default FALSE) goes on in that case, with a warning and a caution in the run notes.
#'     Normal mode ignores both.
#'
#' The guard bound (about 9.2) is below `win_min` (15), so the windowed term never raises a selected null cell's
#' chromosome or arm row: the per-row null false-call rates are those of the oriented scores, and the windowed calls are
#' controlled by `win_min` and the model bound `P(W > t) <= exp(-t)`, not by the empirical null budget. The
#' selection-free null check ([null_selection_check()], `call_scn(null_check = TRUE)`) does count them.
#' @export
caller_defaults = function() {
  list(
    null_q = 0.999,
    eps = 0.02,
    mol_gap = 2000,
    mol_split_ps = FALSE,
    votes_clean = FALSE,
    gc_method = "lowess",
    sd_floor = 0.05,
    strata_breaks = c(2e4, 5e4),
    strata_labels = c("<20k", "20-50k", ">=50k"),
    shifts = c(loss = -0.98, gain = 0.57),
    k_amp = 0.975,
    f_att = c(0.85, 0.90, 0.95, 0.98),
    states_normal = "normal",
    f_att_normal = c(0.70, 0.80, 0.90, 0.98),
    tile_sizes = c("5Mb" = 5e6, "10Mb" = 1e7, "20Mb" = 2e7, "50Mb" = 5e7),
    n_folds = 4,
    n_pool = 20,
    chrx_centromere = c(58605580, 62412542),
    haploid_model = "auto",
    haploid_shifts = c(loss = -6.16, gain = 0.98),
    haploid_thr = TRUE,
    haploid_scale = TRUE,
    acrocentric_p = paste0("chr", c(13, 14, 15, 21, 22), "p"),
    min_null_rows = 5000,
    tabix = "",
    seed = 1,
    calib = "class",
    vote_bins = 4,
    calib_rho = "global",
    rho_chrom_k = 100,
    mask_allelic = FALSE,
    mask_rho_mad = 2,
    mask_min_votes = 3,
    mask_f0 = FALSE,
    mask_f0_mad = 3,
    mask_f0_min = 0.03,
    pool_sex_thr = TRUE,
    pool_events = FALSE,
    pool_tail_q = 0.99,
    pool_tail_k = 30,
    pool_tail_xfit = TRUE,
    depth_noise_k = 3,
    depth_noise_min_cells = 30,
    win_allelic = "auto",
    win_size = 1e6,
    win_f = 0.98,
    win_f_gain = c(0.667, 0.75, 0.8),
    win_bias_max = 0.1,
    win_bias_min_n = 50,
    win_chrx = FALSE,
    win_score = "max",
    win_min = 15,
    null_win_guard = TRUE,
    phase_span = "auto",
    event_min_overlap = 0.5,
    retained_p = 0.01,
    null_max_rho = 0.1,
    allow_null_share = FALSE
  )
}

# The span of caller parameter phase_span = "auto" (bp): about the size of read-backed (longphase) blocks. On two samples
# with a hybrid phase it recovered the tumour-mode clone discovery of read-backed block phasing, which the uncapped
# chromosome-scale phase loses (2e5 also worked); see caller_defaults().
phase_span_auto = function() 1e5

# The one-copy model of a run (caller parameter haploid_model, caller_defaults()): TRUE or FALSE as given, "auto" (the
# default) resolved to TRUE for a male sample in normal mode and FALSE otherwise (female or unknown sex, tumour mode).
# `normal` is TRUE for normal mode (call_scn()) or a normalisation that keeps a same-sample reference (cell_features():
# celltype / loo). Any other value is returned as given, so that check_params() stops on it
resolve_haploid_model = function(value, sex, normal = TRUE) {
  if (!identical(value, "auto")) return(value)
  identical(sex, "male") && isTRUE(normal)
}

# The rows of `d` that the one-copy model scores: those with `ploidy` 1, unless params$haploid_model is FALSE (or absent).
# "auto" follows the features here as in caller_normal(): cell_features() writes `ploidy` 1 only when the model is on
one_copy_rows = function(d, params) {
  h = params$haploid_model
  if ((isTRUE(h) || identical(h, "auto")) && "ploidy" %in% names(d)) which(d$ploidy %in% 1) else integer()
}

# A parameter list completed with caller_defaults() for the keys it lacks, so that a hand-built partial list means
# "the defaults for the rest" in the user-facing entry points (caller_normal(), select_null_cells(),
# pooled_thresholds(), null_selection_check()). A complete list comes back unchanged (same values, same order);
# missing keys are appended. A list with `f_att` but without `f_att_normal` keeps the documented fallback of the
# normal_att grid to `f_att` ([caller_states()]).
fill_params = function(params) {
  def = caller_defaults()
  if (is.null(params)) return(def)
  miss = setdiff(names(def), names(params))
  if ("f_att_normal" %in% miss && !is.null(params[["f_att"]])) miss = setdiff(miss, "f_att_normal")
  if (length(miss)) params[miss] = def[miss]
  params
}

# A warning handler for withCallingHandlers() that lets each distinct warning text through once and muffles its
# repeats: the passes of one run (the allelic-mask selection, the main run, the halves of the null selection check)
# raise the same warning of the same data again
warn_once = function() {
  seen = character()
  function(w) {
    m = conditionMessage(w)
    if (m %in% seen) invokeRestart("muffleWarning")
    seen <<- c(seen, m)
  }
}

# Validation of the numeric caller parameters (type, length, range), called by the entry points after fill_params()
# (call_scn(), cell_features(), caller_normal(), select_null_cells(), pooled_thresholds(), null_selection_check()).
# Stops naming the parameter, what it means and the value given; returns `params` invisibly. Keys a list lacks are not
# checked, and `strata_labels`, `win_min`, `win_size`, `win_f_gain`, `phase_span` may be NULL (generated labels; the code's
# defaults; no cap). The logical options of the one-copy model (haploid_thr, haploid_scale) must be TRUE or FALSE, and
# haploid_model TRUE, FALSE or "auto". The string options (calib, calib_rho, pool_events, states_normal, win_score, win_allelic, gc_method) keep their
# own checks where they are read.
check_params = function(params, where = "caller") {
  bad = function(key, what, v) stop(sprintf("%s: params$%s must be %s, not %s", where, key, what,
                                            if (is.null(v)) "NULL" else paste(format(v), collapse = ", ")), call. = FALSE)
  num1 = function(v) is.numeric(v) && length(v) == 1L && is.finite(v)
  whole = function(v) num1(v) && v == round(v)
  has = function(k) k %in% names(params)
  rule = function(key, ok, what, null_ok = FALSE) {
    if (!has(key)) return(invisible())
    v = params[[key]]
    if (is.null(v) && null_ok) return(invisible())
    if (is.null(v) || !isTRUE(ok(v))) bad(key, what, v)
  }
  rule("null_q", function(v) num1(v) && v > 0.5 && v < 1,
       paste("one number in (0.5, 1): the quantile of the null scores that sets the thresholds (0.999 = a budget of",
             "1 false call per 1,000 null cell-regions; a budget is given as its quantile, 1 - budget)"))
  rule("eps", function(v) num1(v) && v > 0 && v < 0.5, "one number in (0, 0.5): the allele error floor of the beta-binomial (0.02)")
  rule("sd_floor", function(v) num1(v) && v > 0, "one number > 0: the floor of the per-cell null SD of the log2 ratio (0.05)")
  rule("n_folds", function(v) whole(v) && v >= 2, "one whole number >= 2: the cross-validation folds of the null thresholds (4)")
  rule("n_pool", function(v) whole(v) && v >= 2, "one whole number >= 2: the cells per pool (20)")
  rule("min_null_rows", function(v) num1(v) && v >= 1,
       "one number >= 1: the null rows a class x stratum needs before it falls back to the class (5000)")
  rule("shifts", function(v) is.numeric(v) && all(c("loss", "gain") %in% names(v)) && all(is.finite(v[c("loss", "gain")])) &&
         v[["loss"]] < 0 && v[["gain"]] > 0,
       "a numeric vector named loss and gain with loss < 0 < gain: the log2 depth shifts of one-copy states (loss -0.98, gain 0.57)")
  rule("k_amp", function(v) num1(v) && v > 0, "one number > 0: the depth shift factor of cn >= 4 (0.975)")
  rule("seed", num1, "one finite number: the RNG seed (1)")
  rule("depth_noise_k", function(v) num1(v) && v > 0,
       "one number > 0: the robust SDs above the stratum median of the log depth noise that flag a cell noisy_depth (3)")
  rule("depth_noise_min_cells", function(v) whole(v) && v >= 3,
       "one whole number >= 3: the fewest cells a depth stratum needs as the reference of the noisy_depth flag (30)")
  rule("strata_breaks", function(v) is.numeric(v) && all(is.finite(v)) && !is.unsorted(v, strictly = TRUE),
       "strictly increasing finite numbers: the depth strata breaks on clean fragments per cell (20000, 50000)")
  if (has("strata_breaks") && has("strata_labels") && !is.null(params$strata_labels)) {
    lb = params$strata_labels
    nb = length(params$strata_breaks)
    if (length(lb) != nb + 1L)
      stop(sprintf(paste("%s: params$strata_labels must have one label more than params$strata_breaks (%d breaks, %d labels);",
                         "give both (a list with only strata_breaks keeps the default labels)"), where, nb, length(lb)), call. = FALSE)
    if (anyNA(lb) || anyDuplicated(lb)) bad("strata_labels", "distinct labels without NA", lb)
  } else if (has("strata_breaks") && !length(params$strata_breaks)) {
    stop(sprintf("%s: params$strata_breaks is empty: one depth stratum needs one label in params$strata_labels", where), call. = FALSE)
  }
  rule("win_min", function(v) num1(v) && v >= 0, "one number >= 0: the windowed allele LLR above which it replaces the oriented one (15)",
       null_ok = TRUE)
  rule("win_size", function(v) num1(v) && v > 0, "one number > 0: the window size (bp) of the windowed allele term (1e6)", null_ok = TRUE)
  rule("win_f_gain", function(v) is.numeric(v) && all(is.finite(v)) && all(v > 0.5 & v < 1),
       "empty or major-haplotype fractions in (0.5, 1): the gain fractions of the windowed gain term (e.g. 0.667, 0.75, 0.8)",
       null_ok = TRUE)
  rule("phase_span", function(v) (is.character(v) && length(v) == 1L && v %in% c("auto", "off")) ||
                                    (is.numeric(v) && length(v) == 1L && !is.na(v) && v > 0),
       paste("NULL (off) or one number > 0, \"auto\" (the default: 1e5 on the chromosomes with chromosome-scale phasing) or",
             "\"off\": the tumour-mode cap on the phase-set length (bp; Inf = off)"), null_ok = TRUE)
  rule("event_min_overlap", function(v) num1(v) && v >= 0 && v <= 1,
       paste("one number in [0, 1]: the overlap, as a fraction of the smaller region, at which two called regions of one",
             "cell, chromosome and state are one event in normal mode (0.5; 1 = nested only)"))
  rule("retained_p", function(v) num1(v) && v > 0 && v < 1,
       "one number in (0, 1): the p-value below which the retained homolog of a loss / CN-LOH event is named (0.01)")
  tiles = setdiff(region_classes(), c("arm", "chrom", "event", "segment"))
  rule("tile_sizes", function(v) is.numeric(v) && (!length(v) || (!is.null(names(v)) && all(names(v) %in% tiles) &&
                                                                    !anyDuplicated(names(v)) && all(is.finite(v) & v > 0))),
       sprintf("tile sizes (bp, > 0) named by tile class (%s)", paste(tiles, collapse = ", ")))
  # the one-copy model of the male sex chromosomes (normal mode; "auto" = on for a male sample)
  flag = function(v) is.logical(v) && length(v) == 1L && !is.na(v)
  rule("haploid_model", function(v) flag(v) || identical(v, "auto"),
       "TRUE, FALSE or \"auto\": the one-copy model of male chrX / chrY in normal mode (\"auto\": on for a male sample)")
  rule("allow_null_share", flag, paste("TRUE or FALSE: tumour mode goes on when the input null of a sample without flagged null cells",
                                       "has a rho above null_max_rho (FALSE)"))
  rule("null_max_rho", function(v) is.numeric(v) && length(v) == 1L && !is.na(v) && v > 0,
       "one number > 0: the largest allelic rho that an input null of normal cells can have (0.1; Inf = no limit)")
  rule("haploid_shifts", function(v) is.numeric(v) && all(c("loss", "gain") %in% names(v)) && all(is.finite(v[c("loss", "gain")])) &&
         v[["loss"]] < 0 && v[["gain"]] > 0,
       "a numeric vector named loss and gain with loss < 0 < gain: the log2 depth shifts of a one-copy region (loss -6.16, gain 0.98)")
  rule("haploid_thr", flag, "TRUE or FALSE: one-copy thresholds from the autosomal null rows scored depth-only (TRUE)")
  rule("haploid_scale", flag, "TRUE or FALSE: one-copy rows scored on the autosomal null scale (TRUE)")
  invisible(params)
}

#' Depth stratum of a cell
#'
#' Strata on clean fragments per cell:
#' `cut(n, c(-Inf, breaks, Inf), right = FALSE)`, so a cell with exactly
#' 20,000 fragments is in `20-50k`.
#' @param n clean fragments per cell
#' @param breaks interior breaks (default `caller_defaults()$strata_breaks`)
#' @param labels stratum labels (length(breaks) + 1); generated as `<a`,
#'   `a-b`, `>=b` (in thousands) when NULL
#' @return factor
#' @export
depth_stratum = function(n, breaks = caller_defaults()$strata_breaks, labels = NULL) {
  if (is.null(labels)) {
    k = as.character(breaks / 1e3)
    labels = c(paste0("<", k[1], "k"),
               if (length(k) > 1) paste0(k[-length(k)], "-", k[-1], "k"),
               paste0(">=", k[length(k)], "k"))
  }
  if (length(labels) != length(breaks) + 1) stop("depth_stratum: need length(breaks) + 1 labels")
  cut(n, c(-Inf, breaks, Inf), labels = labels, right = FALSE)
}

# ---- channel log-likelihoods -------------------------------------------------------------------------

#' Depth log-likelihood ratio of a location shift
#'
#' `log f0(z - mu) - log f0(z)`: the evidence that a cell-region's window z
#' (`log2ratio / pmax(sd_null, sd_floor)`) is shifted by `mu` (a state's log2
#' shift divided by the same floored `sd_null`). `f0` is the location-scale
#' Student-t fitted to the null z of the row's class x stratum when `tpar` is
#' given (`dt((x - t_m) / t_s, t_df)`; [fit_depth_null()]), else N(0, 1)
#' (`mu * z - mu^2 / 2`). Missing z contributes 0 (no evidence). This is
#' the depth part (`dl_loss`, `dl_gain`) of the region score of [score_cells()].
#'
#' Under the t null this LLR falls back towards 0 for z far beyond the shift (a robustness to artefact outliers that
#' the default keeps). `one_sided = TRUE` (the one-copy rows of `params$haploid_model`) uses a composite alternative
#' instead: for z beyond the hypothesised shift (`z - t_m` more extreme than `mu` in the direction of `mu`; Gaussian:
#' `z` beyond `mu`) the alternative density is taken at its mode, `log f0(t_m) - log f0(z)` (Gaussian: `z^2 / 2`),
#' which equals the usual expression at `z = t_m + mu` and grows monotonically beyond it; up to the shift it is the
#' default. A complete loss of a one-copy region then scores at least as high as a loss of exactly the shift.
#' @param z window z per row (NA allowed)
#' @param mu shift in z units (scalar or one per row)
#' @param tpar NULL (Gaussian) or the t parameters: a list / 1-row data.table
#'   with `t_m`, `t_s`, `t_df`, or the same columns with one value per row
#' @param one_sided composite one-sided alternative beyond the shift (FALSE: the plain location shift)
#' @return numeric vector (length of z)
#' @export
ll_depth_shift = function(z, mu, tpar = NULL, one_sided = FALSE) {
  zz = fifelse(is.na(z), 0, z)
  if (is.null(tpar)) {
    out = mu * zz - mu^2 / 2
    if (one_sided) {
      beyond = sign(mu) * (zz - mu) > 0
      out = fifelse(beyond, zz^2 / 2, out)
    }
  } else {
    if (!all(c("t_m", "t_s", "t_df") %in% names(tpar))) stop("ll_depth_shift: tpar needs t_m, t_s, t_df")
    m = tpar[["t_m"]]; s = tpar[["t_s"]]; df = tpar[["t_df"]]
    for (v in list(m, s, df)) if (!length(v) %in% c(1L, length(z))) stop("ll_depth_shift: tpar must have 1 row or one row per z")
    if (any(!is.na(s) & s <= 0)) stop("ll_depth_shift: the t scale t_s must be > 0 (a scale of 0 gives NaN depth LLRs)")
    lt = function(x) dt((x - m) / s, df, log = TRUE)
    out = lt(zz - mu) - lt(zz)
    if (one_sided) {
      beyond = sign(mu) * (zz - m - mu) > 0
      out = fifelse(beyond, dt(0, df, log = TRUE) - lt(zz), out)
    }
  }
  fifelse(is.na(z), 0, out)
}

#' Oriented allelic log-likelihood ratio vs balanced
#'
#' `bb_loglik(nA, n, f, rho, eps) - bb_loglik(nA, n, 0.5, rho, eps)` for
#' molecule votes `nA` of `n` (one vote per molecule). Two-sided (default)
#' takes the better of `f` and `1 - f` (the orientation of the counts is
#' unknown or may be wrong). With several `f` the best LLR over the grid is
#' returned (the attenuation-aware 1:0 / 2:0 term over `f_att`). Rows with
#' `n = 0` (or NA) give 0; without any vote `rho` is not used (it may be NA). The scorer uses llr_20 at
#' `f = 1 - eps`, llr_21 at 2/3, llr_31 at 3/4 and the grid form over `f_att`.
#' @param nA votes for haplotype A
#' @param n total votes
#' @param f major-haplotype fraction of the state (scalar or a grid)
#' @param rho beta-binomial overdispersion (null fit, [fit_allelic_null()])
#' @param eps allele error floor
#' @param two_sided max over f and 1 - f
#' @param per_row `f` is one expected fraction per row (length 1 or `length(n)`), not a grid: the LLR of
#'   each row at its own `f` (NA results also give 0). Used by the tumour mode (`0.5 + a * (f_state - 0.5)` per row).
#' @return numeric vector (length of n)
#' @export
ll_allelic = function(nA, n, f, rho, eps = 0.02, two_sided = TRUE, per_row = FALSE) {
  if (!any(!is.na(n) & n > 0)) return(rep(0, length(n)))   # no votes: every term is 0, whatever rho (even NA)
  ll0 = bb_loglik(nA, n, 0.5, rho, eps)
  if (per_row) {
    if (!length(f) %in% c(1L, length(n))) stop("ll_allelic: with per_row = TRUE, f needs length 1 or length(n)")
    l = if (two_sided) pmax(bb_loglik(nA, n, f, rho, eps), bb_loglik(nA, n, 1 - f, rho, eps)) else bb_loglik(nA, n, f, rho, eps)
    out = l - ll0
    out[is.na(n) | n == 0 | is.na(out)] = 0
    return(out)
  }
  best = rep(-Inf, length(n))
  for (fk in f) {
    l = if (two_sided) pmax(bb_loglik(nA, n, fk, rho, eps), bb_loglik(nA, n, 1 - fk, rho, eps)) else bb_loglik(nA, n, fk, rho, eps)
    best = pmax(best, l - ll0)
  }
  best[is.na(n) | n == 0] = 0
  best
}

# ---- null fits -------------------------------------------------------------------------------------------

#' Student-t fit of the null depth z per group
#'
#' Location-scale Student-t (`MASS::fitdistr(x, "t")`) of the finite null z
#' per group, on a seeded subsample of at most `n_max` rows per group;
#' fallback median / mad / df 30 when the fit fails (the scale floored at the sd and at 1e-3).
#' @param d null rows with `z` and the `by` columns
#' @param by grouping columns (region class x depth stratum)
#' @param n_max maximal rows per group used for the fit
#' @param seed RNG seed (re-set per group)
#' @return data.table with the `by` columns, `t_m`, `t_s`, `t_df`, `n` (finite null rows)
#' @export
fit_depth_null = function(d, by = c("class", "stratum"), n_max = 20000, seed = 1) {
  rng = rng_save(); on.exit(rng_restore(rng), add = TRUE)
  d = as.data.table(d)
  d[is.finite(z), {
    set.seed(seed)
    x = if (.N > n_max) z[sample.int(.N, n_max)] else z
    # fallback when the t fit fails: median / MAD / df 30, the scale floored (a MAD of 0, e.g. mostly tied z, would
    # make every depth LLR NaN)
    f = tryCatch(suppressWarnings(MASS::fitdistr(x, "t")$estimate),
                 error = function(e) c(m = median(x), s = max(mad(x), stats::sd(x), 1e-3, na.rm = TRUE), df = 30))
    list(t_m = f[["m"]], t_s = f[["s"]], t_df = f[["df"]], n = .N)
  }, by = by]
}

#' Per-row Student-t null parameters
#'
#' Looks up the [fit_depth_null()] parameters of each row's group (default
#' class x stratum), as the scorer does; stops when a group has no fit. A completed table whose rows carry an
#' `sd_class` (a class x stratum completed for several sd_classes, e.g. named events of different sizes in one
#' stratum) gives a row of `d` with that `sd_class` the fit of its own sd_class.
#' @param d rows to score (with the `by` columns; `sd_class` used when `tpar` has that column)
#' @param tpar output of [fit_depth_null()] (completed for the classes without null rows by the callers)
#' @param by grouping columns
#' @return data.table `t_m`, `t_s`, `t_df` with one row per row of `d` (pass to [ll_depth_shift()])
#' @export
match_depth_null = function(d, tpar, by = c("class", "stratum")) {
  key = function(x) do.call(paste, c(lapply(by, function(b) as.character(x[[b]])), sep = "\r"))
  kt = key(tpar)
  k = match(key(d), kt)
  if ("sd_class" %in% names(tpar) && "sd_class" %in% names(d) && any(!is.na(tpar$sd_class))) {
    ks = match(paste(key(d), as.character(d$sd_class), sep = "\n"),
               fifelse(is.na(tpar$sd_class), NA_character_, paste(kt, as.character(tpar$sd_class), sep = "\n")))
    k = fifelse(is.na(ks), k, ks)
  }
  if (anyNA(k)) stop(sprintf("match_depth_null: no t fit for %s", paste(head(unique(key(d)[is.na(k)]), 5), collapse = ", ")))
  data.table(t_m = tpar$t_m[k], t_s = tpar$t_s[k], t_df = tpar$t_df[k])
}

#' Beta-binomial overdispersion of the null allele votes
#'
#' [fit_bb_rho()] (balanced, f = 0.5) on the rows with `n > 0`.
#' @param nA votes for haplotype A (oriented)
#' @param n total votes
#' @param by NULL (one rho) or grouping: a vector with one label per row, or
#'   a list / data.table of such vectors
#' @return rho (numeric) when `by` is NULL; else data.table with the group
#'   columns (`group` for an unnamed vector), `rho` and `n_rows` (rows with n > 0;
#'   rho NA for a group without any)
#' @export
fit_allelic_null = function(nA, n, by = NULL) {
  ok = !is.na(n) & n > 0
  if (is.null(by)) {
    if (!any(ok)) return(NA_real_)
    return(fit_bb_rho(nA[ok], n[ok]))
  }
  g = if (is.atomic(by)) data.table(group = by) else as.data.table(by)
  if (nrow(g) != length(n)) stop("fit_allelic_null: `by` must have one value per row")
  gcols = copy(names(g))
  g[, `:=`(nA_ = nA, n_ = n, ok_ = ok)]
  out = g[, list(rho = if (any(ok_)) fit_bb_rho(nA_[ok_], n_[ok_]) else NA_real_, n_rows = sum(ok_)), by = gcols]
  out[]
}

# ---- schemas and validators --------------------------------------------------------------------------

#' Region classes of the caller
#' @return character vector: arm, chrom, 5Mb, 10Mb, 20Mb, 50Mb, event, segment
#' @export
region_classes = function() c("arm", "chrom", "5Mb", "10Mb", "20Mb", "50Mb", "event", "segment")

caller_schemas = function() {
  list(
    regions = c(region = "character", class = "character", sd_class = "character", chrom = "character",
                start = "numeric", end = "numeric", n_bins = "integer", n_use = "integer",
                eligible = "logical", null_region = "logical", allelic_ok = "logical"),
    votes = c(cell = "integer", atom = "integer", ps = "numeric", nA = "integer", nB = "integer"),
    atoms = c(atom = "integer", chrom = "character", start = "numeric", end = "numeric", bin = "integer"),
    features = c(cell = "character", region = "character", class = "character", sd_class = "character",
                 chrom = "character", x = "numeric", e = "numeric", log2ratio = "numeric", sd_null = "numeric",
                 z = "numeric", nA = "numeric", nB = "numeric", n_hap = "numeric", n_blocks = "numeric",
                 f = "numeric", orient = "character", stratum = "character", n_frag = "numeric",
                 cell_type = "character", fold = "integer", null_cell = "logical", null_region = "logical",
                 eligible = "logical"),
    thresholds = c(score = "character", class = "character", stratum = "character", fold = "integer",
                   q = "numeric", thr = "numeric", n_null = "integer", pooled_fallback = "logical"),
    calls = c(cell = "character", region = "character", class = "character", chrom = "character",
              start = "numeric", end = "numeric", state = "character", score = "numeric", thr = "numeric",
              called = "logical", level = "character", source = "character", reportable = "logical"),
    segments = c(clone = "character", chrom = "character", start = "numeric", end = "numeric",
                 n_win = "integer", nA = "integer", nB = "integer", cn = "integer", state = "character",
                 log2 = "numeric", f = "numeric", llr = "numeric", confident = "logical")
  )
}

# does a column satisfy a schema type? An all-NA column passes any type; "integer" also accepts whole doubles.
col_has_type = function(v, type) {
  if (all(is.na(v)) && (is.logical(v) || is.numeric(v) || is.character(v))) return(TRUE)
  switch(type,
         character = is.character(v),
         numeric = is.numeric(v),
         integer = is.integer(v) || (is.double(v) && all(is.na(v) | v == round(v))),
         logical = is.logical(v),
         stop("unknown schema type ", type))
}

check_schema = function(x, what, allowed = list()) {
  if (!is.data.frame(x)) stop(sprintf("check_%s: expected a data.frame / data.table, got %s", what, class(x)[1]), call. = FALSE)
  sch = caller_schemas()[[what]]
  miss = setdiff(names(sch), names(x))
  if (length(miss)) stop(sprintf("check_%s: missing column(s): %s", what, paste(miss, collapse = ", ")), call. = FALSE)
  bad = names(sch)[!vapply(names(sch), function(cn) col_has_type(x[[cn]], sch[[cn]]), logical(1))]
  if (length(bad)) {
    stop(sprintf("check_%s: wrong type for %s", what,
                 paste(sprintf("`%s` (expected %s, got %s)", bad, sch[bad],
                               vapply(bad, function(cn) class(x[[cn]])[1], character(1))), collapse = ", ")), call. = FALSE)
  }
  for (cn in names(allowed)) {
    v = x[[cn]]
    v = unique(v[!is.na(v)])
    out = setdiff(v, allowed[[cn]])
    if (length(out)) stop(sprintf("check_%s: `%s` has value(s) %s; allowed: %s", what, cn,
                                  paste(head(out, 5), collapse = ", "), paste(allowed[[cn]], collapse = "|")), call. = FALSE)
  }
  invisible(x)
}

#' Validate the caller's tables against their schemas
#'
#' Each validator stops with a message naming the missing column(s), the
#' column(s) of the wrong type, or values outside the allowed set, and
#' returns its input invisibly. Extra columns are allowed. Types: character
#' (factors are rejected), numeric (integer or double), integer (integer or
#' whole-number double), logical; an all-NA column passes any type. Schemas
#' are listed in `vignette("lasco-outputs", package = "lasco")`.
#' @param x table to check
#' @return `x`, invisibly
#' @name check_tables
NULL

#' @describeIn check_tables regions: `region` unique, `class` in [region_classes()]
#' @export
check_regions = function(x) {
  check_schema(x, "regions", list(class = region_classes()))
  if (anyDuplicated(x$region)) stop(sprintf("check_regions: duplicated region(s): %s",
                                            paste(head(unique(x$region[duplicated(x$region)]), 5), collapse = ", ")), call. = FALSE)
  if (any(x$end <= x$start, na.rm = TRUE)) stop("check_regions: end <= start (coordinates are 0-based half-open)", call. = FALSE)
  invisible(x)
}

#' @describeIn check_tables molecule votes: `cell` (index into the cells), `atom`, `ps`, `nA`, `nB`
#' @export
check_votes = function(x) {
  check_schema(x, "votes")
  if (any(x$nA < 0 | x$nB < 0, na.rm = TRUE)) stop("check_votes: negative vote counts", call. = FALSE)
  invisible(x)
}

#' @describeIn check_tables allele atoms: `atom`, `chrom`, `start`, `end`, `bin`
#' @export
check_atoms = function(x) {
  check_schema(x, "atoms")
  if (anyDuplicated(x$atom)) stop("check_atoms: duplicated atom ids", call. = FALSE)
  invisible(x)
}

#' @describeIn check_tables features long table (one row per cell x region)
#' @export
check_features = function(x) {
  check_schema(x, "features", list(class = region_classes()))
  invisible(x)
}

#' @describeIn check_tables null thresholds per score x class x stratum x fold
#' @export
check_thresholds = function(x) {
  check_schema(x, "thresholds")
  invisible(x)
}

#' @describeIn check_tables calls: `level` cell|pool|clone, `source` cell|inherited|confirmed
#' @export
check_calls = function(x) {
  check_schema(x, "calls", list(level = c("cell", "pool", "clone"), source = c("cell", "inherited", "confirmed")))
  invisible(x)
}

#' @describeIn check_tables clone segments
#' @export
check_segments = function(x) {
  check_schema(x, "segments")
  invisible(x)
}

# ---- result object ------------------------------------------------------------------------------------

#' The caller's result object
#'
#' An S3 list of class `lasco` holding everything one run of the caller
#' produces. Components that are not NULL are validated with the matching
#' `check_*` function.
#' @param mode "normal" (normal tissue: per-cell calls, pooled small events)
#'   or "tumour" (clone discovery, clone states, cell re-assignment)
#' @param cells character vector of cell barcodes or a data.table with a
#'   `cell` column (row order defines the integer `cell` index of the votes)
#' @param regions regions table ([check_regions()])
#' @param features features long table ([check_features()])
#' @param scores per cell x region x state scores
#' @param thresholds thresholds table ([check_thresholds()])
#' @param calls calls table ([check_calls()])
#' @param events called events (the scorer / pipeline)
#' @param pools pool definitions
#' @param clones clone table
#' @param assignments cell-to-clone assignments
#' @param segments clone segments ([check_segments()])
#' @param profiles per-clone or per-cell profiles (the tumour mode / pipeline)
#' @param null_fit null fits (depth t parameters, allelic rho)
#' @param params parameter list ([caller_defaults()])
#' @param notes character vector of run notes
#' @return object of class `lasco`
#' @export
new_lasco = function(mode, cells, regions, features = NULL, scores = NULL, thresholds = NULL, calls = NULL,
                       events = NULL, pools = NULL, clones = NULL, assignments = NULL, segments = NULL,
                       profiles = NULL, null_fit = NULL, params = caller_defaults(), notes = character()) {
  mode = match.arg(mode, c("normal", "tumour"))
  if (is.character(cells)) cells = data.table(cell = cells)
  if (!is.data.frame(cells) || !"cell" %in% names(cells)) stop("new_lasco: `cells` must be a character vector or a table with a `cell` column")
  cells = as.data.table(cells)
  if (anyDuplicated(cells$cell)) stop("new_lasco: duplicated cells")
  check_regions(regions)
  if (!is.null(features)) check_features(features)
  if (!is.null(thresholds)) check_thresholds(thresholds)
  if (!is.null(calls)) check_calls(calls)
  if (!is.null(segments)) check_segments(segments)
  structure(list(mode = mode, cells = cells, regions = as.data.table(regions), features = features, scores = scores,
                 thresholds = thresholds, calls = calls, events = events, pools = pools, clones = clones,
                 assignments = assignments, segments = segments, profiles = profiles, null_fit = null_fit,
                 params = params, notes = as.character(notes)),
            class = "lasco")
}

#' @export
print.lasco = function(x, ...) {
  n_clones = if (is.null(x$clones)) 0L else if (is.data.frame(x$clones)) {
    if ("clone" %in% names(x$clones)) uniqueN(x$clones$clone) else nrow(x$clones)
  } else length(x$clones)
  cat(sprintf("<lasco> mode: %s\n", x$mode))
  cat(sprintf("  cells: %d\n", nrow(x$cells)))
  cat(sprintf("  regions: %d\n", nrow(x$regions)))
  if (is.null(x$calls)) cat("  calls: none\n") else
    cat(sprintf("  calls: %d rows, %d called, %d reportable\n", nrow(x$calls),
                sum(x$calls$called, na.rm = TRUE), sum(x$calls$called & x$calls$reportable, na.rm = TRUE)))
  cat(sprintf("  clones: %d\n", n_clones))
  if (length(x$notes)) cat(sprintf("  notes: %d\n", length(x$notes)))
  invisible(x)
}

# ---- naming --------------------------------------------------------------------------------------------

#' Tile region name
#'
#' `<label>|<window id>` with the window id of [window_ids()]
#' (`chrom:start`, start as a plain integer), e.g. `"5Mb|chr1:0"`.
#' @param label tile size label ("5Mb", "10Mb", "20Mb", "50Mb")
#' @param chrom chromosome
#' @param start tile start (bp, 0-based)
#' @return character vector
#' @export
tile_name = function(label, chrom, start) {
  paste0(label, "|", chrom, ":", formatC(start, format = "d", big.mark = ""))
}
