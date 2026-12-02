# Per-cell thresholds of the one-copy rows (haploid model)

With `params$haploid_model` the rows with `ploidy` 1 (male chrX / chrY)
are depth-only and scored with the one-copy states and a one-sided depth
term
([`score_cells()`](https://ljwharbers.github.io/scphasedcn/reference/score_cells.md)).
The autosomal class x stratum thresholds of `s_comb` do not fit them: on
autosomal null rows the allele term pulls every non-neutral state far
below 0 (a chromosome row carries hundreds of balanced votes), so the
0.999 quantile is negative for the large classes and a depth-only row
exceeds it far more often than 1 in 1,000.

## Usage

``` r
haploid_thresholds(
  sc,
  thr_auto,
  scores = c("s_depth", "s_allelic", "s_comb"),
  params = caller_defaults(),
  states = caller_states("normal", params),
  tpar = NULL,
  depth_model = c("t", "gauss"),
  z_scale = NULL
)
```

## Arguments

- sc:

  scored rows
  ([`score_cells()`](https://ljwharbers.github.io/scphasedcn/reference/score_cells.md))
  with `ploidy`, `chrom`, `is_null`, `fold`, `z`, `sd_null`, `e` and the
  `by` columns

- thr_auto:

  the autosomal per-cell thresholds
  ([`budget_thresholds()`](https://ljwharbers.github.io/scphasedcn/reference/budget_thresholds.md))

- scores:

  score columns

- params:

  [`caller_defaults()`](https://ljwharbers.github.io/scphasedcn/reference/caller_defaults.md)

- states:

  state set of the two-copy rows
  ([`caller_states()`](https://ljwharbers.github.io/scphasedcn/reference/caller_states.md);
  its one-copy table is used)

- tpar:

  [`fit_depth_null()`](https://ljwharbers.github.io/scphasedcn/reference/fit_depth_null.md)
  output (t model; NULL = Gaussian)

- depth_model:

  "t" or "gauss"

- z_scale:

  NULL or the
  [`haploid_z_scale()`](https://ljwharbers.github.io/scphasedcn/reference/haploid_z_scale.md)
  table: the null rows of group X / Y are scored with that group's
  spread `k` of their `sd_class` (z x k with `z_scale` k, i.e. shift /
  (sd_null k) on the autosomal z), as the one-copy rows are

## Value

thresholds table (check_thresholds schema) of the one-copy groups, with
columns `sexgrp` and `null_source`

## Details

With `params$haploid_thr` (default) the thresholds of the one-copy rows
come from the autosomal null rows (`is_null`) scored as one-copy rows:
depth only (no allele term), the one-copy states
([`caller_states()`](https://ljwharbers.github.io/scphasedcn/reference/caller_states.md)
`ploidy = 1`) at each null row's own expected count `e`, the one-sided
depth term and the same Student-t null fit `tpar` of the row's class x
stratum (z is already standardised per cell by `sd_null`; the one-copy
rows themselves are brought to this scale by their `z_scale`,
[`haploid_z_scale()`](https://ljwharbers.github.io/scphasedcn/reference/haploid_z_scale.md));
then
[`budget_thresholds()`](https://ljwharbers.github.io/scphasedcn/reference/budget_thresholds.md)
(type-7 `null_q` quantile per class x stratum, fold-cross-validated,
class fallback below `min_null_rows`). This null is as large as the
autosomal one and is not selected on the sex chromosomes, so mosaic
sex-chromosome events of the null cells (e.g. loss of Y) cannot enter
it. The same thresholds serve chrX and chrY (`sexgrp` X / Y). With
`haploid_thr = FALSE` the one-copy rows keep the autosomal `s_comb`
thresholds of their class x stratum. Column `null_source` says which:
`autosomal_depth_only` or `autosomal`.
