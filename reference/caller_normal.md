# Normal-tissue copy-number caller

1.  null cells: the features' `null_cell` column, or
    [`select_null_cells()`](https://ljwharbers.github.io/lasco/reference/select_null_cells.md)
    (`null_cells = "auto"` selects when the column is missing, all NA or
    all TRUE), never `multiplets`; 2. Student-t depth null per class x
    stratum and allelic rho on the null arm rows; 3.
    [`score_cells()`](https://ljwharbers.github.io/lasco/reference/score_cells.md)
    with the normal-mode state set (`params$states_normal`,
    [`normal_state_set()`](https://ljwharbers.github.io/lasco/reference/normal_state_set.md)); 4.
    fold-CV budget thresholds
    ([`budget_thresholds()`](https://ljwharbers.github.io/lasco/reference/budget_thresholds.md)); 5.
    per-cell calls by
    [`call_policy()`](https://ljwharbers.github.io/lasco/reference/call_policy.md); 6.
    pools within cell type
    ([`make_pools()`](https://ljwharbers.github.io/lasco/reference/make_pools.md))
    and, with an `embedding`, kNN pools
    ([`knn_pools()`](https://ljwharbers.github.io/lasco/reference/knn_pools.md)),
    pooled null thresholds
    ([`pooled_thresholds()`](https://ljwharbers.github.io/lasco/reference/pooled_thresholds.md))
    and pooled calls; 7. events
    ([`consolidate_calls()`](https://ljwharbers.github.io/lasco/reference/consolidate_calls.md)
    with `min_overlap = params$event_min_overlap`: per cell or pool,
    chromosome and state, a called region nested in a larger one, or
    overlapping it by at least half of its own length by default, is
    part of the larger one's event, which keeps the larger call's extent
    and scores). Rows with `eligible = FALSE` are dropped first.

## Usage

``` r
caller_normal(
  feat,
  params = caller_defaults(),
  cell_meta = NULL,
  multiplets = NULL,
  regions = NULL,
  embedding = NULL,
  null_cells = c("auto", "features", "select"),
  depth_model = c("t", "gauss"),
  n_draws = 20000,
  pool_classes = c("chrom", "arm", "50Mb", "20Mb", "10Mb", "5Mb", "event"),
  select_args = list(),
  sex = NULL,
  resolve_gains = TRUE,
  gain_min_dl = 0,
  gain_gate = "dl",
  gain_gate_q = 0.95,
  pool_loo = TRUE,
  pool_standardize = TRUE,
  null_chroms = paste0("chr", 1:22),
  phasing = NULL,
  loh_label = "z",
  loh_label_q = 0.8,
  gain_rule = "auto",
  gain_window_q = 0.99,
  gain_window_min = 15,
  gain_window_min2 = 3,
  gain_at_arm = TRUE,
  loh_label_centre = "balanced"
)
```

## Arguments

- feat:

  features long table
  ([`vignette("lasco-outputs", package = "lasco")`](https://ljwharbers.github.io/lasco/articles/lasco-outputs.md))

- params:

  [`caller_defaults()`](https://ljwharbers.github.io/lasco/reference/caller_defaults.md);
  a partial list is completed with the defaults (keys it lacks take
  their default); `haploid_model = "auto"` (the default) uses the
  one-copy model when the features carry one-copy rows (`ploidy` 1)

- cell_meta:

  optional table `cell` (+ `cell_type`) overriding the features' cell
  types; cells it gives no type (absent, or NA there) keep the features'
  cell type

- multiplets:

  cells flagged as multiplets (never null cells, never pooled)

- regions:

  regions table (default
  [`regions_from_features()`](https://ljwharbers.github.io/lasco/reference/regions_from_features.md))

- embedding:

  optional chromatin embedding (cells x components, row names = cells)
  for kNN pools

- null_cells:

  "auto", "features" or "select"

- depth_model:

  "t" or "gauss"

- n_draws:

  null pool-regions per class for the pooled thresholds

- pool_classes:

  region classes that are pooled

- select_args:

  extra arguments for
  [`select_null_cells()`](https://ljwharbers.github.io/lasco/reference/select_null_cells.md)

- sex:

  "female", "male" (case-insensitive, or "F" / "M"; any other value
  stops) or NULL (inferred: female when chrX rows carry allele votes);
  sets the chrX rule of
  [`call_policy()`](https://ljwharbers.github.io/lasco/reference/call_policy.md)

- resolve_gains:

  apply
  [`resolve_nested()`](https://ljwharbers.github.io/lasco/reference/resolve_nested.md)
  to the per-cell calls

- gain_min_dl:

  `min_dl_gain` of
  [`resolve_nested()`](https://ljwharbers.github.io/lasco/reference/resolve_nested.md)
  (`gain_gate = "dl"`)

- gain_gate:

  depth gate of the per-cell gains, `gate` of
  [`resolve_nested()`](https://ljwharbers.github.io/lasco/reference/resolve_nested.md):
  `"dl"` (default: gain depth LLR above `gain_min_dl`, i.e. z above the
  midpoint of neutral and the gain shift) or `"z"` (opt-in: z also above
  the `gain_gate_q` quantile of the depth null of the row's class x
  stratum. About `1 - gain_gate_q` of all null-depth rows pass; among
  rows already called as gains with weak allelic support, and on female
  chrX, up to about two to three times that in simulation. Not
  benchmarked on real data as a default)

- gain_gate_q:

  null quantile of the `"z"` gain gate (0.95)

- pool_loo:

  call pools on the leave-one-out robust score `s_rob`
  ([`pool_scores()`](https://ljwharbers.github.io/lasco/reference/pool_scores.md))

- pool_standardize:

  standardise the pooled best LLR per region
  ([`pool_scale()`](https://ljwharbers.github.io/lasco/reference/pool_scale.md)
  of the null pools of the same construction) before the per-class
  pooled thresholds

- null_chroms:

  chromosomes whose rows can be null rows (default the autosomes, the
  chromosomes
  [`select_null_cells()`](https://ljwharbers.github.io/lasco/reference/select_null_cells.md)
  checks); NULL = every `null_region`

- phasing:

  the features' phasing record (`features$phasing` of
  [`cell_features()`](https://ljwharbers.github.io/lasco/reference/cell_features.md),
  named `detected`, `orientation`;
  [`call_scn()`](https://ljwharbers.github.io/lasco/reference/call_scn.md)
  passes it) or NULL; used by `params$states_normal = "auto"` only

- loh_label:

  labels of the called per-cell LOH rows: `"z"` (default: relabelled by
  depth z,
  [`resolve_loh_label()`](https://ljwharbers.github.io/lasco/reference/resolve_loh_label.md),
  and nested rows take the label of the larger LOH row they lie in,
  [`inherit_loh_label()`](https://ljwharbers.github.io/lasco/reference/inherit_loh_label.md);
  see Details) or `"score"` (the best-scoring state, the rule of earlier
  versions)

- loh_label_q:

  null quantile of the depth bounds of `loh_label = "z"` (0.80: about 20
  % of true CN-LOH rows with null depth are labelled gain or loss by
  depth)

- gain_rule:

  per-cell gains: `"auto"` (default: `"window"` when the features carry
  the gain window columns, else `"score"`, with a run note), `"window"`
  (depth and the windowed gain LLR,
  [`resolve_window_gain()`](https://ljwharbers.github.io/lasco/reference/resolve_window_gain.md),
  with the arm extent of chromosome gains,
  [`window_gain_extent()`](https://ljwharbers.github.io/lasco/reference/window_gain_extent.md);
  falls back to `"score"` with a warning without the columns) or
  `"score"` (the combined score, chromosome gains reportable: the rule
  of earlier versions); see Details

- gain_window_q:

  null quantile of the depth condition of `gain_rule = "window"` (0.99)

- gain_window_min:

  threshold of the windowed gain LLR of `gain_rule = "window"` (15)

- gain_window_min2:

  threshold of the windowed gain LLR of the second tier of the window
  rule (3): chromosome gains called by the combined score that pass the
  depth condition need only this weak orientation-free support, which
  artefacts of the oriented allele term mostly lack
  ([`resolve_window_gain()`](https://ljwharbers.github.io/lasco/reference/resolve_window_gain.md)).
  A lower value recovers more small 2:1 chromosome gains when the
  population phase is right and admits more score-called gains without
  orientation-free support (the null windowed LLR of such rows exceeds 3
  about four times as often as 5); 5 is the stricter setting.
  `gain_window_min` or more, or `Inf`, switches the tier off

- gain_at_arm:

  report a second-tier chromosome gain that one arm carries at that arm
  ([`window_gain_extent()`](https://ljwharbers.github.io/lasco/reference/window_gain_extent.md);
  default `TRUE`). `FALSE` leaves it a gain of the whole chromosome, as
  in lasco 0.2.2; the second tier itself and the extent of the gains
  with a passing arm do not depend on it

- loh_label_centre:

  the depth that `loh_label = "z"` takes as two copies: `"balanced"`
  (default: in cells with many LOH arms the median depth of the balanced
  arms,
  [`balanced_centre()`](https://ljwharbers.github.io/lasco/reference/balanced_centre.md);
  needs the windowed allele term) or `"total"` (the depth relative to
  the cell's total in every cell, the rule of lasco 0.3.0)

## Value

`lasco` (mode normal) with `scores`, `thresholds` (column `level`: cell
(folds 0 to `n_folds`), pool_type, pool_knn (fold 0 only)), `calls`
(cell and pool level; `resolved` for gains changed by
[`resolve_nested()`](https://ljwharbers.github.io/lasco/reference/resolve_nested.md);
with `gain_gate = "z"` also its `gate_z`, `gate_thr`; with
`loh_label = "z"` (default) also `label_z_dn`, `label_z_up`, `config`,
and `resolved` of the relabelled rows; when the window gain rule ran
also `wg`, `wg_f`, `gate_z`, `gate_thr`, `config`), `events` (with
`loh_label = "z"` or the window gain rule also `config`), `pools`,
`null_fit = list(tpar, rho, null_cells, selection, state_set, pool_scale, sex, vote_bins, rho_chrom)`
(`vote_bins`: the
[`vote_bins()`](https://ljwharbers.github.io/lasco/reference/vote_bins.md)
table with `params$calib = "votes"`; `rho_chrom`: the
[`rho_by_chrom()`](https://ljwharbers.github.io/lasco/reference/rho_by_chrom.md)
table with `params$calib_rho = "chrom"`; with `loh_label = "z"` also
`loh_label = list(rule, q)`, and with `loh_label_centre = "balanced"`
and the windowed allele term `loh_label_centre`, the
[`balanced_centre()`](https://ljwharbers.github.io/lasco/reference/balanced_centre.md)
list, and the cells table `depth_offset` and `label_recentred`; with the
window gain rule applied also
`gain_rule = list(rule, q, w, f, gain_gate, w2)`; with
`gain_rule = "auto"` also
`resolved_gain_rule = list(requested, rule, reason)`)

## Details

Calibration policy (defaults): null cells are selected on autosomal rows
and null rows are autosomal
([`select_null_cells()`](https://ljwharbers.github.io/lasco/reference/select_null_cells.md)
`chroms`, `null_chroms`); per-cell chromosome gains need depth support
and lose to a stronger nested loss / CN-LOH
([`resolve_nested()`](https://ljwharbers.github.io/lasco/reference/resolve_nested.md),
`resolve_gains`; opt-in `gain_gate = "z"` gates on a null quantile of z
instead of the sign of the gain depth LLR), and on chromosome-scale
phasing the per-cell gains of chromosomes, arms, 50 Mb and 20 Mb tiles
are then decided by the window gain rule (`gain_rule = "auto"`, below);
pooled state scores are standardised per region by the median / MAD of
the null pools of the same construction
([`pool_scale()`](https://ljwharbers.github.io/lasco/reference/pool_scale.md),
`pool_standardize`), and a pooled call must survive dropping its most
influential cell (`pool_loo`: pools are called on `s_rob`, thresholded
on null pools of the same statistic); chrX pools are not reportable in
females
([`call_policy()`](https://ljwharbers.github.io/lasco/reference/call_policy.md)
`sex`).

Pools on chromosome-scale phase sets (the features carry the windowed
allele term, `win_score` is not `"none"`, phasing orientation
`chromosome` or no phasing record): the allele term of the pooled loss
and CN-LOH rows at `1 - eps` is the members' windowed, orientation-free
LLR
([`pool_window_rows()`](https://ljwharbers.github.io/lasco/reference/pool_window_rows.md);
test pools, leave-one-out scores and null pools alike; the oriented term
where the window column is NA, e.g. chrX); the gain rows keep the
oriented term. The orientation is run-level, so in a mixed run the
block-phased chromosomes take the windowed term too. Block-phased runs
keep the oriented term. Per-cell scores, thresholds and calls do not
depend on it; pooled gain calls can, through the region scales and
pooled thresholds, which are fitted on the null pools' best state.

Opt-in calibrations: `params$calib = "votes"` keys the per-cell
thresholds on class x stratum x vote stratum (`hstratum`, bins of n_hap
of the null rows,
[`vote_bins()`](https://ljwharbers.github.io/lasco/reference/vote_bins.md));
`params$calib_rho = "chrom"` scores the allele channel with a
per-chromosome rho shrunk to the global
([`rho_by_chrom()`](https://ljwharbers.github.io/lasco/reference/rho_by_chrom.md)).
`params$pool_tail_q > 0` (the default) adds a per-region tail factor to
the pooled region scale
([`pool_scale()`](https://ljwharbers.github.io/lasco/reference/pool_scale.md)),
cross-fitted with `params$pool_tail_xfit`
([`pooled_thresholds()`](https://ljwharbers.github.io/lasco/reference/pooled_thresholds.md)).
Named `event` regions (no null rows) borrow the per-cell thresholds of
their `sd_class`
([`budget_thresholds()`](https://ljwharbers.github.io/lasco/reference/budget_thresholds.md));
their pools are called only with `params$pool_events` (experimental, off
by default:
[`caller_defaults()`](https://ljwharbers.github.io/lasco/reference/caller_defaults.md)).
Removed options stop with an error: `calib` "region" / "region_votes" /
"votes_cont", `calib_rho` "cell" / "chrom_cell".

State set (`params$states_normal`,
[`caller_defaults()`](https://ljwharbers.github.io/lasco/reference/caller_defaults.md)):
`"normal"` (default), `"normal_att"` (opt-in: loss and CN-LOH rows over
`params$f_att_normal`, for merged chromosome-scale phase sets whose
switch errors attenuate the allelic imbalance of real events) or
`"auto"` (`normal_att` when `phasing` says the regime is `chromosome`).
The one set is used everywhere the run scores states: the null-cell
selection (unless `select_args` has `states`), the per-cell scores and
thresholds, the pooled scores, scales and thresholds, and the named
events (which borrow thresholds computed under the same set). With a set
other than `normal` the scores and the per-cell calls carry `f_state`,
the best-fitting fraction of the called state's allelic rows. The run
notes name the set and why. The windowed allele term
(`params$win_score`) applies to the allelic rows whose fraction has a
window column (`1 - eps`, always in the `normal_att` grid), so under
`normal_att` the 0.98 loss / CN-LOH rows take the better of the oriented
and the windowed LLR and the attenuated rows stay oriented; `f_state` is
taken after that substitution.

Labels of LOH rows (`loh_label`): with `"score"` (the rule of earlier
versions) a called LOH row takes the label of its best-scoring state.
Loss (1:0) and CN-LOH (2:0) share their allelic rows, so loss vs CN-LOH
is decided by the sign of the loss depth term, and the normal state set
has no allele-specific gain: complete LOH with clearly raised depth (3:0
and more) is labelled CN-LOH. With `"z"` (the default) the called
per-cell loss / CN-LOH rows that carry allele votes are relabelled after
[`resolve_nested()`](https://ljwharbers.github.io/lasco/reference/resolve_nested.md)
by their depth z against the depth null of their class x stratum
([`resolve_loh_label()`](https://ljwharbers.github.io/lasco/reference/resolve_loh_label.md):
`gain` above the larger of the gain midpoint and the `loh_label_q` null
quantile, `loss` below the smaller of the loss midpoint and the lower
null quantile, else `cnloh`). No call is added or removed and scores,
thresholds, `called` and `reportable` stay as they are; pools keep their
labels (the step is per cell). About `1 - loh_label_q` of true CN-LOH
rows with null depth are labelled gain (and as many loss), so the
default `loh_label_q = 0.80` trades labels of null-depth CN-LOH rows for
the labels of real 3:0 gains and losses with a weak depth contrast
(benchmarked on real data); a true loss whose z is not beyond the lower
bound (a noisy cell, a weak depth contrast) is labelled CN-LOH. The
depth of a cell is relative to its own total, i.e. to its mean copy
number, which is near one copy in a cell that lost one copy of many
chromosomes; with `loh_label_centre = "balanced"` (the default) the
labels of cells with more than 5 LOH arms are relative to the depth of
the cell's balanced arms
([`balanced_centre()`](https://ljwharbers.github.io/lasco/reference/balanced_centre.md);
cells without a plausible centre keep the total). This needs the
windowed allele term (`wal_f<fff>`, chromosome-scale phasing): without
it (block-phased input) no cell is re-centred and a run note says so.
Only the labels of LOH rows, and what follows from them, use this
centre: scores, thresholds and the gain calls stay relative to the
total, and a run note counts the reportable gains of the re-centred
cells that do not lie above their balanced arms. The calls then carry
`label_z_dn`, `label_z_up` (the bounds used) and `config`, the nominal
copy-number configuration of the label of each called per-cell row:
`1:0` loss, `2:0` cnloh, `3:0` a gain relabelled from an LOH row
(complete LOH with raised depth: three or more copies of one haplotype),
and for other gains the gain row with the better allelic fit (`2:1` or
`3:1`). The events carry the `config` of their top region. Each row is
labelled on its own z, so the nested rows of one cell and chromosome can
disagree (a 20 Mb tile labelled gain under a chromosome-wide CN-LOH); as
the last label step, the called rows of the LOH family (loss 1:0, CN-LOH
2:0, gain 3:0) nested in a larger called, reportable LOH-family row of
the cell take its label and configuration
([`inherit_loh_label()`](https://ljwharbers.github.io/lasco/reference/inherit_loh_label.md)),
except an arm / 50 Mb row whose own loss / gain label is decisive (z
beyond the 0.99 null quantile); a run note counts the inherited labels.

Order of the per-cell steps (each step only with its option):
[`resolve_nested()`](https://ljwharbers.github.io/lasco/reference/resolve_nested.md),
the window gain rule
([`resolve_window_gain()`](https://ljwharbers.github.io/lasco/reference/resolve_window_gain.md)),
the LOH labels
([`resolve_loh_label()`](https://ljwharbers.github.io/lasco/reference/resolve_loh_label.md)),
the extent of the chromosome window gains
([`window_gain_extent()`](https://ljwharbers.github.io/lasco/reference/window_gain_extent.md):
after the LOH labels, so that an arm labelled gain by its z counts as
carrying the gain), the configurations (`label_config()`) and the label
inheritance
([`inherit_loh_label()`](https://ljwharbers.github.io/lasco/reference/inherit_loh_label.md)).
The inheritance changes no `reportable` flag and its parents must be
reportable, so a chromosome gain reported at arm level passes no label
on and the inheritance cannot undo the extent rule; the extent rule
changes no label. In the cells re-centred by `loh_label_centre` the
extent rule reads the labels relative to the total, as the gains are, so
the centre changes no `reportable` flag either. The extent rule and the
inheritance decide per cell x chromosome on sorted rows, so their result
does not depend on the row order.

Per-cell gains (`gain_rule`): with the score rule (`"score"`, the rule
of earlier versions) a per-cell gain is a row whose best-scoring state
is gain and whose combined score passes its threshold; on
chromosome-scale phasing the oriented allele term of a large gain is
pulled towards 0.5 by switch errors of the population phase and vetoes
it, and only chromosome gains are reportable per cell. With the window
rule and gain window columns in the features (`wag_f<fff>`:
[`cell_features()`](https://ljwharbers.github.io/lasco/reference/cell_features.md)
with `params$win_f_gain`, by default `c(0.667, 0.75, 0.8)`, i.e. 2/3,
3/4, 4/5, computed with the windowed allele term on chromosome-scale
phasing) the per-cell gains of chromosomes, arms, 50 Mb and 20 Mb tiles
(autosomal, allele channel) are decided after
[`resolve_nested()`](https://ljwharbers.github.io/lasco/reference/resolve_nested.md)
by
[`resolve_window_gain()`](https://ljwharbers.github.io/lasco/reference/resolve_window_gain.md):
a gain when z exceeds the larger of the gain midpoint and the
`gain_window_q` quantile of the depth null and the windowed gain LLR
exceeds `gain_window_min`. A second tier confirms whole-chromosome gains
that the combined score calls: a chromosome row called as a gain by the
score rule (the oriented allele term) whose z passes the same depth
condition and whose windowed gain LLR exceeds `gain_window_min2`
(default 3) is also a reportable gain (`resolved`
`"score gain, window support"`). On small chromosomes with a correct
population phase the windowed LLR of a 2:1 gain stays below
`gain_window_min` while the oriented term calls it clearly; score-called
chromosome gains that are artefacts of the oriented term rarely have
even this weak orientation-free support. Arms and tiles have no second
tier. Passing rows are called, reportable gains (also rows whose best
state was neutral, loss or CN-LOH); called gains in scope that pass
neither tier are no longer reportable. A chromosome window gain with
exactly one passing arm, whose other arm shows no gain, is reported at
the arm's extent
([`window_gain_extent()`](https://ljwharbers.github.io/lasco/reference/window_gain_extent.md):
the chromosome row stays called, not reportable; the run note counts
them), and so is, with `gain_at_arm = TRUE`, a second-tier gain that one
arm carries without passing. Scores, thresholds, null cells and pools
are not changed; chrX, depth-only rows and named events keep the score
rule. The calls then carry `wg`, `wg_f`, `gate_z`, `gate_thr` and
`config` (as with `loh_label = "z"`; a window gain is `3:0` when its LOH
window term is above `win_min`, else the configuration of the best gain
fraction), the scores `wg`, `wg_f` and `window_gain` (the rule's
verdict, NA out of scope), `null_fit$gain_rule` records the rule and a
run note counts the window gains by class and the score-based gains it
switched off. The rule needs chromosome-scale phasing, and its recall is
limited by the per-cell depth noise. `gain_rule = "auto"` (the default)
applies the window rule when the features carry gain window columns
computed on chromosome-scale orientation (`phasing` `orientation`
`"chromosome"`, else the features' `orient` labels `"anchored"`; the
condition under which `params$win_allelic = "auto"` computes the
windowed term; without either record the columns suffice) and the score
rule otherwise (block phasing, also with `win_allelic = TRUE` forced
there, where the 1 Mb x phase-set units hold one or two molecules and
the windowed term has little power; `win_allelic = FALSE`, features
built with `win_f_gain` empty or by an earlier version), without a
warning; a run note says which rule ran and why, and
`null_fit$resolved_gain_rule` records `requested` ("auto"), the resolved
`rule` and the `reason` (`null_fit$gain_rule` is there only when the
window rule ran). `"window"` asked for explicitly falls back to the
score rule with a run note and a warning.

Results of earlier versions: `loh_label = "score"`,
`gain_rule = "score"` and features built with
`params$win_f_gain = numeric()` (yaml: `loh_label: "score"` and
`gain_rule: "score"` in the `normal:` block, `win_f_gain: []`) give the
calls, events, thresholds, null cells and scores of the version before
these defaults.

The rows are sorted by cell and region name (an order that does not
depend on the locale) before anything is drawn, so the result does not
depend on the order of the cells or rows of `feat`; the cells, scores
and per-cell calls are returned in the order of `feat`, the events in
that of the cell names. It does depend on the seed (`params$seed`:
folds, pools, null simulations).
