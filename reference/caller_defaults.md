# Default parameters of the copy-number caller

One named list shared by all parts of the caller. The calibrated values
(`shifts`, `null_q`, the depth strata) were set on SPLONGGET
normal-tissue and tumour data; see the notes per entry.

## Usage

``` r
caller_defaults()
```

## Value

named list:

- `null_q` threshold quantile of the null score (0.999, type 7: 1 false
  call per 1,000 null cell-regions); calls need score `>` threshold
  (strict, not `>=`);

- `eps` allele error floor of the beta-binomial (0.02);

- `mol_gap` fragments of one cell closer than this (bp) are one molecule
  (2000; the default of
  [`cell_features()`](https://ljwharbers.github.io/lasco/reference/cell_features.md)
  `mol_gap`);

- `mol_split_ps` split molecules by phase set (FALSE): a molecule whose
  fragments lie in different phase sets (across a phase-block junction)
  gives one vote per phase set instead of one vote under the phase set
  of its first fragment
  ([`collapse_molecules()`](https://ljwharbers.github.io/lasco/reference/collapse_molecules.md)
  `split_ps`);

- `votes_clean` votes from clean fragments only (FALSE): fragments with
  the blacklist bit in `flags` (the fragments the extractor leaves out
  of the depth layers) do not vote
  ([`read_votes()`](https://ljwharbers.github.io/lasco/reference/read_votes.md)
  `clean`);

- `gc_method` estimator of the per-cell GC trend of the `model` depth
  normalisation (tumour mode;
  [`normalise_depth()`](https://ljwharbers.github.io/lasco/reference/normalise_depth.md)):
  `"lowess"` (per-bin log ratios; biased in a depth-dependent way at low
  depth) or `"ratio"` (opt-in: ratio of sums over GC quantile groups).
  Read by
  [`cell_features()`](https://ljwharbers.github.io/lasco/reference/cell_features.md),
  so precomputed features keep the estimator they were built with;

- `sd_floor` floor of the per-cell null SD of the window log2 ratio
  (0.05);

- `strata_breaks` / `strata_labels` depth strata on clean fragments per
  cell (`<20k`, `20-50k`, `>=50k`);

- `shifts` log2 depth shifts of loss (-0.98) and gain (+0.57)
  (calibrated on depth-only spike-ins in normal tissue);

- `k_amp` uncalibrated depth shift factor for cn \>= 4: shift =
  `k_amp * log2(cn / 2)`;

- `f_att` attenuated major-haplotype fractions of a 1:0 / 2:0 state
  (tumour mode,
  [`caller_states()`](https://ljwharbers.github.io/lasco/reference/caller_states.md)
  `tumour`);

- `states_normal` state set of normal mode
  ([`caller_normal()`](https://ljwharbers.github.io/lasco/reference/caller_normal.md)):
  `"normal"` (default; loss 1:0 and CN-LOH 2:0 at a major-haplotype
  fraction of `1 - eps`), `"normal_att"` (opt-in: loss and CN-LOH over
  the grid `f_att_normal`) or `"auto"` (`normal_att` when the features'
  phasing regime is `chromosome`, i.e. merged chromosome-scale phase
  sets, else `normal`;
  [`normal_state_set()`](https://ljwharbers.github.io/lasco/reference/normal_state_set.md)).
  On merged phase sets switch errors pull the oriented fraction of a
  real loss / CN-LOH toward 0.5, where the gain rows (2/3, 3/4) fit
  better than 1:0 at 0.98 and the event is labelled a gain (and then
  dropped as an arm gain or a gain without depth support). `normal_att`
  keeps such events as losses / CN-LOH, at the price of more false loss
  / CN-LOH labels on null cells and some gain recall (its loss / CN-LOH
  rows overlap the gain fractions). No attenuation-aware grid tested so
  far keeps false arm losses within the benchmark's target, which is why
  it is not the default. With the windowed allele term (`win_score`,
  window columns `wal_f<fff>` in the features) the substitution stays
  per allelic row and keyed by fraction: only rows whose fraction has a
  window column (`1 - eps` and `win_f`,
  [`win_f_grid()`](https://ljwharbers.github.io/lasco/reference/win_f_grid.md);
  by default the 0.98 loss / CN-LOH rows) take the better of the
  oriented and the windowed LLR, and the attenuated rows keep the
  oriented term. The two address the same loss of signal in two ways:
  the grid fits the attenuated oriented sum of an event shared by many
  cells, the windowed term (phase trusted only inside a window) measures
  near-complete LOH without orientation and is not attenuated, so it is
  not evaluated at the attenuated fractions (it is not specific below
  0.98 in normal tissue). A loss / CN-LOH score is the best of all its
  rows, and `f_state` names the row that won as scored (0.98 when the
  windowed LLR carried it). The null-cell guard (`null_win_guard`) does
  not depend on the state set;

- `f_att_normal` major-haplotype fractions of the 1:0 / 2:0 rows of
  `normal_att` (0.70, 0.80, 0.90, 0.98: the lowest point reaches a loss
  whose imbalance keeps about 40 % of its excess over 0.5 after switch
  errors, 0.5 + 0.42 x 0.48; points below the gain fraction 2/3 fit the
  null and the gains and are left out); `1 - eps` is always added, so
  `normal_att` contains the rows of `normal`;

- `tile_sizes` named tile sizes (bp);

- `n_folds` cross-validation folds of the null thresholds (4);

- `n_pool` cells per pool (20);

- `chrx_centromere` chrX centromere (bp, hg38) for female chrX arms;

- `haploid_model` one-copy model of the male sex chromosomes in normal
  mode: `"auto"` (the default; on for a male sample in normal mode, off
  otherwise), TRUE or FALSE (FALSE, the default up to lasco 0.2.2, is
  the two-copy model of those versions; TRUE for a female sample or in
  tumour mode is ignored, with a note or a warning).
  [`call_scn()`](https://ljwharbers.github.io/lasco/reference/call_scn.md)
  resolves `"auto"` from the sex and the mode and records the value it
  used (TRUE / FALSE) in the result's `params` and `params.yaml`;
  [`cell_features()`](https://ljwharbers.github.io/lasco/reference/cell_features.md)
  resolves it from the sex and the normalisation (on for a male sample
  with `celltype` or `loo`),
  [`caller_normal()`](https://ljwharbers.github.io/lasco/reference/caller_normal.md)
  from the features (on when they carry one-copy rows, `ploidy` 1), as
  do the lower-level scorers
  ([`score_cells()`](https://ljwharbers.github.io/lasco/reference/score_cells.md),
  [`event_fdr()`](https://ljwharbers.github.io/lasco/reference/event_fdr.md)).
  Why it is the default: a male chrX row has no allele term, so with the
  two-copy states any positive depth LLR is a call (a call needs a score
  above both its threshold and 0, and the null thresholds, set on
  autosomal rows whose balanced alleles count against every state, are
  below 0). The gain LLR turns positive at half the gain shift and the
  loss LLR at half the larger loss shift, so depth noise on the single
  chrX is called mostly as gains. With the model on, the usable chrY
  bins enter the features (depth only, expected depth from the
  same-sample pseudobulk with the cell's size factor of the other bins,
  so one copy is neutral), regions of male chrX / chrY get `ploidy` 1
  and are scored with `haploid_shifts` and a one-sided depth term
  ([`ll_depth_shift()`](https://ljwharbers.github.io/lasco/reference/ll_depth_shift.md)
  `one_sided`), and their per-cell thresholds come from the autosomal
  null rows scored the same way (`haploid_thr`). Loss of Y and male X
  gains / losses become callable per cell. chrY has chromosome and tile
  regions only (the bundled centromere table has no chrY row, and Yp is
  mostly PAR1 / X-transposed sequence);

- `haploid_shifts` log2 depth shifts of a complete loss (1 -\> 0 copies,
  -6.16) and a gain (1 -\> 2 copies, +0.98) on a one-copy region: the
  theoretical copy ratios 0 and 2 attenuated as the diploid `shifts` are
  (a diploid shift s of theoretical ratio r gives the fraction a =
  (2^s - 1) / (r - 1); a = 0.986 for loss, 0.969 for gain; haploid shift
  = log2(1 + a (r_haploid - 1))). Per row the shift is the log2 ratio of
  the expected count at that shift with the pseudocount of the features,
  `log2((2^h e + 0.5) / (e + 0.5))`, so a complete loss of a region with
  few expected fragments still reaches it;

- `haploid_thr` with `haploid_model`: the per-cell thresholds of the
  one-copy rows come from the autosomal null rows scored depth-only as
  one-copy rows (same t null, one-sided term;
  [`haploid_thresholds()`](https://ljwharbers.github.io/lasco/reference/haploid_thresholds.md));
  FALSE: the autosomal `s_comb` thresholds, which do not fit depth-only
  rows (TRUE);

- `haploid_scale` with `haploid_model`: the one-copy rows are scored on
  the autosomal null scale, their z divided by the robust ratio of their
  null spread to the autosomal one per sex chromosome x `sd_class`
  ([`haploid_z_scale()`](https://ljwharbers.github.io/lasco/reference/haploid_z_scale.md);
  half the fragments and chrY mappability widen it) (TRUE);

- `acrocentric_p` arms without unique sequence, never regions;

- `min_null_rows` fewer null rows than this in a class x stratum fall
  back to the pooled threshold (5000);

- `tabix` path of the tabix binary ("" = the `tabix` on the PATH; none =
  the R fallback); `seed` RNG seed (1);

- `calib` per-cell calibration of normal mode: `"class"` (one Student-t
  null and one threshold per class x stratum, the default design) or
  `"votes"` (opt-in: thresholds per class x stratum x vote stratum
  `hstratum`, bins of the allele votes n_hap;
  [`vote_bins()`](https://ljwharbers.github.io/lasco/reference/vote_bins.md));

- `vote_bins` maximal number of n_hap bins per class x stratum of the
  vote calibration (4; fewer when the class x stratum has fewer than
  `vote_bins x min_null_rows` null rows with votes);

- `calib_rho` allelic overdispersion of the normal-mode scores:
  `"global"` (one rho on the null arm rows) or `"chrom"` (opt-in: per
  chromosome, shrunk to the global;
  [`rho_by_chrom()`](https://ljwharbers.github.io/lasco/reference/rho_by_chrom.md));

- `rho_chrom_k` shrinkage pseudo-count of the per-chromosome rho (100
  null arm rows; a chromosome with ~4,000 null rows keeps ~98 % of its
  own estimate);

- `mask_allelic` data-driven allelic tile mask in normal mode
  ([`allelic_noisy_tiles()`](https://ljwharbers.github.io/lasco/reference/allelic_noisy_tiles.md),
  [`call_scn()`](https://ljwharbers.github.io/lasco/reference/call_scn.md)):
  the votes of 5 Mb tiles whose null overdispersion is an outlier are
  left out of the allele features (FALSE);

- `mask_rho_mad` mask threshold in MADs of log tile rho (2);

- `mask_min_votes` minimal mean votes per null row for a tile to be
  assessed (3);

- `mask_f0` shared-bias allelic tile mask in normal mode
  ([`allelic_noisy_tiles()`](https://ljwharbers.github.io/lasco/reference/allelic_noisy_tiles.md),
  [`call_scn()`](https://ljwharbers.github.io/lasco/reference/call_scn.md)):
  the votes of 5 Mb tiles whose vote-weighted null-cell haplotype
  fraction f0 is off 0.5 in an outlying way are left out of the allele
  features (FALSE; independent of `mask_allelic`, both on = the union of
  the two masks;
  [`allelic_bias_tiles()`](https://ljwharbers.github.io/lasco/reference/allelic_bias_tiles.md)
  shows the per-tile fractions before calling); a real clonal event
  whose carriers remain among the null cells can be masked too, so read
  the masked tiles in the run notes; not applied under `mirrored`
  orientation (noted and warned);

- `mask_f0_mad` bias threshold in MADs of `|f0 - 0.5|` over the assessed
  tiles (3);

- `mask_f0_min` minimal `|f0 - 0.5|` of a masked tile (0.03);

- `pool_sex_thr` males: the sex chromosomes get their own pooled
  threshold group (class x autosome / X / Y) with the class threshold as
  fallback (TRUE; no effect in females);

- `pool_events` normal mode: call named `event` regions (no null rows of
  their own) also in pools (FALSE). Off, their pools are scored but get
  no threshold and are never called; their per-cell calls are not
  affected. On (experimental): their pools are standardised with the
  class-median scale of their `sd_class` and thresholded with its pooled
  threshold, which is not calibrated per event (the null pooled score of
  a region depends on its own vote count, which the per-region scale of
  [`pool_scale()`](https://ljwharbers.github.io/lasco/reference/pool_scale.md)
  corrects for);

- `pool_tail_q` pooled per-region tail calibration
  ([`pool_scale()`](https://ljwharbers.github.io/lasco/reference/pool_scale.md)):
  quantile of the region-standardised null pools compared with the class
  (0 = off; e.g. 0.99);

- `pool_tail_k` shrinkage pseudo-count of the pooled tail factor (30
  effective pools);

- `pool_tail_xfit` cross-fit the pooled tail
  ([`pooled_thresholds()`](https://ljwharbers.github.io/lasco/reference/pooled_thresholds.md)):
  the region scale and the threshold are estimated on pools of two
  disjoint halves of the null cells (TRUE);

- `depth_noise_k` normal mode, the `noisy_depth` flag of the cells table
  ([`cell_depth_noise()`](https://ljwharbers.github.io/lasco/reference/cell_depth_noise.md)):
  a cell is flagged when the log of its arm-level depth noise
  (`depth_noise`, the cell's `sd_null` of the arm class) is above the
  median plus `depth_noise_k` robust SDs (MAD) of the log over the cells
  of its depth stratum (3). A flag only: no cell is dropped and no call
  changes;

- `depth_noise_min_cells` the fewest cells with a measure that a depth
  stratum needs to be its own reference (the cells of a smaller stratum
  are compared with all cells of the run); a run with fewer gets
  `noisy_depth` NA (30);

- `win_allelic` windowed, orientation-free allele term of
  [`cell_features()`](https://ljwharbers.github.io/lasco/reference/cell_features.md)
  ([`window_allelic_features()`](https://ljwharbers.github.io/lasco/reference/window_allelic_features.md)):
  `"auto"` (computed with chromosome-scale, i.e. hybrid, phasing), TRUE
  (always) or FALSE (never); any other value stops;

- `win_size` window size of that term (1e6 bp): the phase is trusted
  only inside one window x phase set;

- `win_f` fractions of the windowed term in addition to `1 - eps` (the
  loss / CN-LOH rows, always included); 0.98 by default (= `1 - eps`);
  gain fractions are not specific at window level
  ([`win_f_grid()`](https://ljwharbers.github.io/lasco/reference/win_f_grid.md));

- `win_f_gain` gain fractions of a separate windowed term (columns
  `wag_f<fff>`,
  [`win_gain_grid()`](https://ljwharbers.github.io/lasco/reference/win_gain_grid.md)),
  used only by the per-cell window gain rule of normal mode
  (`caller_normal(gain_rule = "auto")`, the default, or `"window"`;
  [`resolve_window_gain()`](https://ljwharbers.github.io/lasco/reference/resolve_window_gain.md)):
  `c(0.667, 0.75, 0.8)` by default, the fractions of 2:1, 3:1 and 4:1 (a
  value within 0.0005 of the fraction `a / (a + b)` of a copy-number
  configuration a:b is taken as that exact fraction, so 0.667 is 2/3),
  computed whenever the windowed term is (chromosome-scale phasing);
  empty ([`numeric()`](https://rdrr.io/r/base/numeric.html), yaml `[]`)
  = not computed, as in earlier versions (the gain rule `"auto"` then
  falls back to the score rule). Tumour mode
  ([`call_scn()`](https://ljwharbers.github.io/lasco/reference/call_scn.md))
  never computes them. The `wal_f<fff>` columns, the scores and the
  null-cell guard do not use it;

- `win_bias_max`, `win_bias_min_n` windows whose haplotype fraction
  pooled over all cells is off 0.5 by more than `win_bias_max` (0.1) on
  at least `win_bias_min_n` (50) votes are left out (shared allelic
  bias);

- `win_chrx` also score chrX with the windowed term (FALSE: female
  X-inactivation gives per-cell imbalance);

- `win_score` per-cell allele term of normal mode
  ([`score_cells()`](https://ljwharbers.github.io/lasco/reference/score_cells.md)
  `window`): `"none"` (oriented), `"max"` (the better of the oriented
  and the windowed LLR) or `"only"` (windowed); without window columns
  in the features the oriented term is used ("max");

- `win_min` with `win_score = "max"`, the windowed LLR replaces the
  oriented one only above this value (15; under the null model
  `P(W > 15) <= 3e-7` per row): weak window values of normal cells (W
  5-11 on balanced rows of shallow cells of a normal thyroid sample)
  otherwise displace the per-row null budget, while LOH gives W in the
  tens to hundreds;

- `null_win_guard` null-cell selection
  ([`select_null_cells()`](https://ljwharbers.github.io/lasco/reference/select_null_cells.md)):
  cells with a windowed allele LLR above the `exp(-t)` bound at the
  selection quantile on a chromosome or arm row are never null cells
  (TRUE);

- `phase_span` tumour mode: cap on the length of the phase sets.
  [`call_scn()`](https://ljwharbers.github.io/lasco/reference/call_scn.md)
  in tumour mode replaces each phase set of the capped chromosomes by
  its chunks of that length
  ([`cap_phase_span()`](https://ljwharbers.github.io/lasco/reference/cap_phase_span.md))
  before the phasing regime is detected and the allele features are
  oriented, so that the phase of a chromosome-scale (hybrid) phase set
  is trusted over at most that length: its population phase has switch
  errors, which a chromosome-wide orientation turns into a loss of
  allelic signal and clone discovery into one clone. Values: `"auto"`
  (the default) caps at 1e5 bp (about the size of read-backed blocks)
  the chromosomes whose own phasing regime is chromosome-scale
  ([`phasing_by_chrom()`](https://ljwharbers.github.io/lasco/reference/phasing_by_chrom.md):
  at most 2 phase sets hold 90 % of the chromosome's votes) and leaves
  block-phased chromosomes as they are, so block-phased input is not
  changed; a chromosome with so few votes that at most 2 phase sets hold
  90 % of them counts as chromosome-scale and is capped too. One
  positive number caps every chromosome at that span (bp). `"off"`,
  `NULL` or `Inf`: no cap (the behaviour before the parameter; `"off"`
  is the yaml and command-line form, since a yaml `null` keeps the
  default, and a list without the key, e.g. after
  `params$phase_span = NULL`, is filled with the default `"auto"`).
  Normal mode ignores it (an explicit number gives a run note);

- `event_min_overlap` normal mode: two called regions of one cell (or
  pool), chromosome and state are one event when the smaller lies within
  the larger or overlaps it by at least this fraction of its own length
  (0.5); the event keeps the extent and scores of the larger
  ([`consolidate_calls()`](https://ljwharbers.github.io/lasco/reference/consolidate_calls.md)
  `min_overlap`). 1 = nested regions only (the rule of earlier
  versions), 0 = any overlap. At 0.5 a 50 Mb tile across a centromere
  that lies mostly in an arm called with the same state is part of the
  arm's event, and one that lies mostly in the other arm stays an event
  of its own; a 20 Mb tile across a 50 Mb tile boundary (half in each)
  joins a called 50 Mb tile. Tumour mode merges nested calls only;

- `retained_p` normal mode, the retained homolog of a per-cell loss or
  CN-LOH event (`retained_hap` of `events.tsv`,
  [`call_scn()`](https://ljwharbers.github.io/lasco/reference/call_scn.md)):
  the haplotype with more votes in the event's top region is named only
  when the two-sided beta-binomial p-value of its vote count against a
  balanced fraction of 0.5 (with the run's allelic rho) is below this
  value (0.01);

- `null_max_rho`, `allow_null_share` tumour mode without flagged null
  cells
  ([`tumour_null_fit()`](https://ljwharbers.github.io/lasco/reference/tumour_null_fit.md)):
  a rho of the input null above `null_max_rho` (0.1) is not one of
  normal cells, and the run stops, because the cells the null is fitted
  on (the selected ones, or all cells when no selection is stable) most
  likely include the tumour. 0.1 is a standard deviation of the
  haplotype fraction of 0.16, about the shift of one extra copy (1/6) in
  every cell; in stored runs the normal cells of seven samples gave rho
  0.0003 to 0.09, a cell line called with no or up to 11 % unflagged
  normal cells 0.32 to 0.39 (unless the selection found the normal
  cells: 0.0015). `Inf` = never stop. `allow_null_share` TRUE (default
  FALSE) goes on in that case, with a warning and a caution in the run
  notes. Normal mode ignores both.

The guard bound (about 9.2) is below `win_min` (15), so the windowed
term never raises a selected null cell's chromosome or arm row: the
per-row null false-call rates are those of the oriented scores, and the
windowed calls are controlled by `win_min` and the model bound
`P(W > t) <= exp(-t)`, not by the empirical null budget. The
selection-free null check
([`null_selection_check()`](https://ljwharbers.github.io/lasco/reference/null_selection_check.md),
`call_scn(null_check = TRUE)`) does count them.
