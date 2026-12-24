# Per-cell depth noise and its flag (normal mode)

The `depth_noise` and `noisy_depth` columns of the normal-mode cells
table
([`call_scn()`](https://ljwharbers.github.io/lasco/reference/call_scn.md),
`cells.tsv`). `depth_noise` is the cell's arm-level depth noise: its
`sd_null` of the arm class in the features, i.e. 1.4826 x the MAD of its
log2 depth ratios over its autosomal null arms
([`depth_features()`](https://ljwharbers.github.io/lasco/reference/depth_features.md)),
the scale its arm z are divided by. The MAD keeps it robust to a few
real events (one arm loss of 39 arms does not move it), so a high value
means depth that varies erratically between arms: a damaged or unevenly
sampled nucleus (or a cell with changes on many arms). In such a cell
real losses get small z and are labelled CN-LOH, and whole-chromosome
calls are less reliable. It reads the depth only: a cell with many
CN-LOH calls and even depth has a low value. It depends only weakly on
the cell's fragment count in the samples checked (Spearman -0.19 and
-0.04), because the arm sums are large; the flag is still taken within
depth strata.

## Usage

``` r
cell_depth_noise(long, cells = NULL, strata = NULL, params = caller_defaults())
```

## Arguments

- long:

  features long table
  ([`cell_features()`](https://ljwharbers.github.io/lasco/reference/cell_features.md)
  `long`, or the `features` of a result) with `cell`, `class`,
  `sd_class` (optional) and `sd_null`

- cells:

  the cells of the table (NULL = the cells of `long`)

- strata:

  depth stratum per cell of `cells` (NULL = one stratum)

- params:

  [`caller_defaults()`](https://ljwharbers.github.io/lasco/reference/caller_defaults.md)
  (`depth_noise_k`, `depth_noise_min_cells`)

## Value

data.table `cell`, `depth_noise`, `noisy_depth` (one row per cell of
`cells`, in its order)

## Details

`noisy_depth`: `log(depth_noise)` above the median plus
`params$depth_noise_k` (3) robust SDs
([`stats::mad()`](https://rdrr.io/r/stats/mad.html)) of the log over the
cells of the same depth stratum (`strata`), relative to the run because
the noise level differs between samples (a run median of 0.12 on a
lymphoblastoid line, 0.25 on a thyroid control). A stratum with fewer
than `params$depth_noise_min_cells` (30) cells with a measure is
compared with all cells of the run; with fewer such cells in the run, or
for a cell without an arm row, the flag is NA. A flag only: no cell is
dropped and no call changes. Tumour mode has no such columns: its cells
carry clonal arm events, which the arm MAD does not separate from noise.
