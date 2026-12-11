# Windowed allele term of the pooled one-homolog rows

On chromosome-scale phase sets, switch errors of the phase flatten the
oriented haplotype fraction of a region with one homolog, so the summed
oriented allele term of a pool penalises the loss and CN-LOH rows
(tested at `1 - eps`) hardest on a true loss or CN-LOH.
[`caller_normal()`](https://ljwharbers.github.io/lasco/reference/caller_normal.md)
therefore replaces, before the pools are scored, the per-row allelic LLR
`ar_<row_id>` of every loss and CN-LOH row whose fraction has a window
column
([`win_col()`](https://ljwharbers.github.io/lasco/reference/win_col.md),
e.g. `wal_f980`) by the cell's windowed, orientation-free LLR
([`window_allelic_features()`](https://ljwharbers.github.io/lasco/reference/window_allelic_features.md)).
Where the window column is NA (outside the window scope: chrX unless
`win_chrx`, depth-only regions) the row keeps the oriented term, as in
the per-cell scores
([`score_cells()`](https://ljwharbers.github.io/lasco/reference/score_cells.md)
`window`); a cell without a unit inside the scope has the value 0 (no
evidence). The gain rows keep the oriented term, and so do the loss and
CN-LOH rows at fractions without a window column (the attenuated
fractions of the `normal_att` state set: the pool takes the better row).
[`pool_scores()`](https://ljwharbers.github.io/lasco/reference/pool_scores.md)
then sums these columns over the members, so the pooled score, the
leave-one-out score and the null pools
([`pooled_thresholds()`](https://ljwharbers.github.io/lasco/reference/pooled_thresholds.md))
all use the same rule.
[`caller_normal()`](https://ljwharbers.github.io/lasco/reference/caller_normal.md)
applies it when the features carry the window columns of these
fractions, `win_score` is not `"none"` and the phasing orientation is
`chromosome` (or there is no phasing record); block-phased runs keep the
oriented term.

## Usage

``` r
pool_window_rows(d, states = caller_states("normal"))
```

## Arguments

- d:

  per-cell rows scored with `keep_rows = TRUE`
  ([`score_cells()`](https://ljwharbers.github.io/lasco/reference/score_cells.md))
  and the window columns of the features

- states:

  the state set used for scoring

## Value

`d` (a copy) with the replaced `ar_<row_id>` columns; the names of the
replaced rows as attribute `rows`

## Details

The windowed term leaves out the subwindows whose votes over all cells
share an allelic bias
([`window_allelic_features()`](https://ljwharbers.github.io/lasco/reference/window_allelic_features.md),
`win_bias_max`), which also hides an LOH that more than about 20 %
(CN-LOH) to 33 % (loss) of the cells carry on the same population
haplotype. Such a high-prevalence shared LOH loses its allele evidence
in the pooled loss and CN-LOH rows on those subwindows (a pooled loss
keeps its depth term).
