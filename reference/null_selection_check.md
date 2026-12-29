# Selection-free check of the per-cell null

The null cells of normal mode are selected for having no chromosome /
arm call
([`select_null_cells()`](https://ljwharbers.github.io/lasco/reference/select_null_cells.md)),
the thresholds are trained on their rows and the budget is verified on
the same rows by fold cross-validation, so a selection that truncates
the null tail (a too thin parametric null, cells with a noisier than
modelled genome) goes unseen. This check splits the autosomes into two
halves (odd / even chromosome number), selects the null cells on the
rows of one half only, trains the per-cell thresholds as usual on those
rows
([`caller_normal()`](https://ljwharbers.github.io/lasco/reference/caller_normal.md)
with the selected cells as null cells and the half as `null_chroms`:
depth t null, rho, fold-cross-validated budget thresholds, the run's
`calib` options), and counts the exceedances (`s_comb` above its
threshold) on the null regions of the OTHER half of the same cells: rows
that neither the selection nor the thresholds saw. The two halves are
swapped and the counts combined.

## Usage

``` r
null_selection_check(
  feat,
  params = caller_defaults(),
  multiplets = NULL,
  regions = NULL,
  depth_model = c("t", "gauss"),
  select_args = list(),
  null_chroms = paste0("chr", 1:22),
  false_calls = NULL,
  conf = 0.95,
  phasing = NULL,
  call_args = list()
)
```

## Arguments

- feat:

  features long table (as for
  [`caller_normal()`](https://ljwharbers.github.io/lasco/reference/caller_normal.md))

- params:

  [`caller_defaults()`](https://ljwharbers.github.io/lasco/reference/caller_defaults.md);
  a partial list is completed with the defaults

- multiplets:

  cells never selected as null cells

- regions:

  regions table (default
  [`regions_from_features()`](https://ljwharbers.github.io/lasco/reference/regions_from_features.md))

- depth_model:

  "t" or "gauss"

- select_args:

  extra arguments for
  [`select_null_cells()`](https://ljwharbers.github.io/lasco/reference/select_null_cells.md)
  (its `chroms` is set per half; without `states` the run's state set)

- null_chroms:

  the chromosomes whose rows can be null rows in the run; their numbered
  autosomes are split

- false_calls:

  optional
  [`null_false_calls()`](https://ljwharbers.github.io/lasco/reference/null_false_calls.md)
  `rates` of the run, added as `cv_per_1000` (the run's in-sample
  cross-validated rate on all null rows)

- conf:

  confidence level of the intervals

- phasing:

  the features' phasing record (`features$phasing`;
  [`call_scn()`](https://ljwharbers.github.io/lasco/reference/call_scn.md)
  passes it) or NULL; used by `params$states_normal = "auto"` and by
  `gain_rule = "auto"` (the reportable calls)

- call_args:

  named list of the
  [`caller_normal()`](https://ljwharbers.github.io/lasco/reference/caller_normal.md)
  arguments that decide the label and the reportable flag of a call
  (`resolve_gains`, `gain_min_dl`, `gain_gate`, `gain_gate_q`,
  `loh_label`, `loh_label_q`, `gain_rule`, `gain_window_q`,
  `gain_window_min`, `gain_window_min2`, `gain_at_arm`,
  `loh_label_centre`), for the table by state; default: those of
  [`caller_normal()`](https://ljwharbers.github.io/lasco/reference/caller_normal.md).
  The exceedances do not depend on them
  ([`call_scn()`](https://ljwharbers.github.io/lasco/reference/call_scn.md)
  passes those of the run)

## Value

data.table class, stratum (`all` = over the strata), n_rows (measured
rows), n_exceed, per_1000 (null and real-event exceedances per 1,000
measured rows: an upper bound of the null rate), lo_per_1000,
hi_per_1000, nominal_per_1000, insample_rows, insample_exceed,
insample_per_1000 (the cross-validated rate on the selection half's null
rows of the same passes), cv_per_1000 (with `false_calls`); attribute
`halves` (half, select_chroms, measure_chroms, n_cells, n_null_cells);
attribute `states`: data.table class, state (loss, gain, cnloh),
stratum, n_rows, n_exceed, per_1000, lo_per_1000, hi_per_1000,
n_reportable, reportable_per_1000, lo_reportable_per_1000,
hi_reportable_per_1000 (the last four NA for classes without per-cell
calls)

## Details

Cells are selected on one half only, so a cell that carries a real event
on the measured half stays in and the rows of that event count as
exceedances: `per_1000` is the null exceedance rate plus the rate of
real events on the measured half, an upper bound of the null rate. A
rate clearly above the nominal `1 - null_q` (and above the in-sample
cross-validated rate on the selection half, `insample_per_1000`) has two
possible causes: a selected null that is cleaner than the cells it is
applied to (the per-cell false load is then underestimated), or real
events in the cells. Read it next to the share of cells with a called
event: in a sample without real events the excess measures the
selection, in a sample with them it is an upper bound. The halves carry
different chromosomes, so a class whose regions differ in their null
spread (e.g. chromosomes of very different size) also shows up.
Confidence intervals are exact binomial (Clopper-Pearson) over rows;
rows of one cell overlap (a chromosome and its arms), so they are
somewhat too narrow. Costs about one more
[`caller_normal()`](https://ljwharbers.github.io/lasco/reference/caller_normal.md)
scoring pass (two half passes without pools). With `calib_rho = "chrom"`
the measured half has no null rows and takes the global rho. The
selection and the scoring of both halves use the run's normal-mode state
set (`params$states_normal`,
[`normal_state_set()`](https://ljwharbers.github.io/lasco/reference/normal_state_set.md)
with `phasing`), as
[`caller_normal()`](https://ljwharbers.github.io/lasco/reference/caller_normal.md)
does.

**By state and by reportable call** (attribute `states`;
`null_selection_check_states.tsv` of
[`call_scn()`](https://ljwharbers.github.io/lasco/reference/call_scn.md)):
the same measured rows, one table row per class x state x stratum.
`n_exceed` splits the exceedances by the label of their call row (the
best-scoring state where a class has no per-cell calls), so the states
add up to the table above. `n_reportable` counts the reportable calls of
the state, those a run writes as findings: after
[`resolve_nested()`](https://ljwharbers.github.io/lasco/reference/resolve_nested.md),
the LOH labels, the window gain rule with its extent, and
[`call_policy()`](https://ljwharbers.github.io/lasco/reference/call_policy.md),
with the settings of `call_args`. A window gain can be reportable
without an exceedance, and an exceedance (e.g. of a sub-chromosome gain)
need not be reportable. Every measured row is a null hypothesis of each
state, so all rates are over `n_rows`, and the rate of losses and CN-LOH
can be given apart from that of gains; as above, they are upper bounds.
