# Null spread of the one-copy rows relative to the autosomes (haploid model)

The per-cell depth z of a region is its log2 ratio over the cell's null
SD of its `sd_class`, a MAD over the autosomal null regions of that
class. A one-copy region carries half the fragments of a two-copy region
of the same size (and chrY is short and partly hard to map), so its z is
wider than the autosomal null z: scored and thresholded on the autosomal
null scale it over-calls. Per sex chromosome (`sexgrp` X / Y) and
`sd_class`, the scale is
`max(1, MAD(z of the one-copy rows of the null cells) / MAD(z of the autosomal null rows))`
(arm, chromosome and tile rows, eligible); the MAD is robust to a
minority of cells with a sex-chromosome event among the null cells (e.g.
mosaic loss of Y in a few % of them). A group with fewer than `min_rows`
rows keeps 1.
[`caller_normal()`](https://ljwharbers.github.io/scphasedcn/reference/caller_normal.md)
stores it as column `z_scale` of the one-copy rows;
[`score_cells()`](https://ljwharbers.github.io/scphasedcn/reference/score_cells.md)
then scores them with `z / z_scale` (their null on the autosomal scale,
so the thresholds of
[`haploid_thresholds()`](https://ljwharbers.github.io/scphasedcn/reference/haploid_thresholds.md)
apply).

## Usage

``` r
haploid_z_scale(d, params = caller_defaults(), min_rows = 50)
```

## Arguments

- d:

  rows with `class`, `sd_class`, `chrom`, `z`, `ploidy`, `null_cell`,
  `eligible` and a null definition (`is_null`)

- params:

  [`caller_defaults()`](https://ljwharbers.github.io/scphasedcn/reference/caller_defaults.md)
  (tile sizes)

- min_rows:

  minimal one-copy null rows of a group

## Value

data.table sexgrp, sd_class, n (one-copy null rows), mad_h (their MAD of
z), mad_a (autosomal null MAD of z of the class), scale
