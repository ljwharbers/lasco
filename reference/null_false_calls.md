# Realised false calls on the null rows of a scored table

Rates per class x depth stratum (and per class over all strata) of
`call_s_comb` on the null rows (`is_null`, else
`null_cell & null_region & eligible`), and the per-null-cell false arm
events (called autosomal arm null rows per null cell), overall and per
called state.

## Usage

``` r
null_false_calls(scores, calls = NULL)
```

## Arguments

- scores:

  scored table with `call_s_comb`
  ([`caller_normal()`](https://ljwharbers.github.io/lasco/reference/caller_normal.md)'s
  `scores`)

- calls:

  optional calls table: the state of a null row is then the `state` of
  its cell-level call row where it has one (the labels of
  [`caller_normal()`](https://ljwharbers.github.io/lasco/reference/caller_normal.md)
  with `loh_label = "z"`, the default, or the window gain rule), else
  its best-scoring state `state_comb`

## Value

list(rates = data.table class, stratum, n_null, n_called, per_1000 (+
n_window_gain, n_window_gain2, window_gain_per_1000); events =
data.table state, n_cells, arm_calls_per_cell, frac_cells)

## Details

With the window gain rule
([`caller_normal()`](https://ljwharbers.github.io/lasco/reference/caller_normal.md)
`gain_rule = "auto"`, the default, on features with gain window columns,
or `"window"`; the scores' `window_gain` column) the rates also give
`n_window_gain` and `window_gain_per_1000`, the null rows that pass the
rule
([`resolve_window_gain()`](https://ljwharbers.github.io/lasco/reference/resolve_window_gain.md),
either tier): its realised false rate per class x stratum and per 1,000
null rows (`n_called` and `per_1000` stay those of the combined score,
on the row that has it), and `n_window_gain2`, those of them that pass
the second tier (chromosome gains of the combined score with window
support; from the `resolved` text of their call rows, so NA without
`calls`). With `calls`, a second-tier chromosome gain that is reported
at the arm that carries it
([`window_gain_extent()`](https://ljwharbers.github.io/lasco/reference/window_gain_extent.md))
counts once, on the arm's row (both columns, and as a gain in `events`),
not on the chromosome's. A null row passing the rule counts as a call in
`events`, under the label of its call row when `calls` are given (gain,
or the label a larger LOH row of the cell gave it with
`loh_label = "z"`,
[`inherit_loh_label()`](https://ljwharbers.github.io/lasco/reference/inherit_loh_label.md)),
else as a gain. The null cells are selected on the score rule
([`select_null_cells()`](https://ljwharbers.github.io/lasco/reference/select_null_cells.md)),
so a cell with a real gain that the scores do not call can be a null
cell; its window gains then count here, and the rate is an upper bound.
