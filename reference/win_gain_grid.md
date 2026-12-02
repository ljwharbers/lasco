# Gain fractions of the windowed gain term

The fractions at which
[`window_allelic_features()`](https://ljwharbers.github.io/scphasedcn/reference/window_allelic_features.md)
also evaluates its windowed LLR for the per-cell window gain rule
(`caller_normal(gain_rule = "auto")`, the default, or `"window"`;
[`resolve_window_gain()`](https://ljwharbers.github.io/scphasedcn/reference/resolve_window_gain.md)):
`params$win_f_gain`, `c(0.667, 0.75, 0.8)` by default; empty
([`numeric()`](https://rdrr.io/r/base/numeric.html)) = no gain columns.
A value within 0.0005 of the major-haplotype fraction `a / (a + b)` of a
copy-number configuration a:b (a \> b \>= 1, a + b \<= 8) is taken as
that exact fraction, so `0.667` in a yaml file means 2/3. The gain rule
uses `c(2/3, 0.75, 0.8)` (2:1, 3:1, 4:1). These columns (`wag_f<fff>`,
[`win_gain_col()`](https://ljwharbers.github.io/scphasedcn/reference/win_gain_col.md))
are separate from the `wal_f<fff>` columns of
[`win_f_grid()`](https://ljwharbers.github.io/scphasedcn/reference/win_f_grid.md):
the scores
([`score_cells()`](https://ljwharbers.github.io/scphasedcn/reference/score_cells.md)
`window`) and the null-cell guard
([`select_null_cells()`](https://ljwharbers.github.io/scphasedcn/reference/select_null_cells.md))
never read them.

## Usage

``` r
win_gain_grid(params = caller_defaults())
```

## Arguments

- params:

  [`caller_defaults()`](https://ljwharbers.github.io/scphasedcn/reference/caller_defaults.md)
  (`win_f_gain`)

## Value

sorted numeric vector (empty when not set)
