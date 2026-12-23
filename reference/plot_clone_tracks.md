# Plot the tracks of one clone pseudobulk

The figure of
[`plot_cell_tracks()`](https://ljwharbers.github.io/lasco/reference/plot_cell_tracks.md)
(`style = "cn"`) for a clone of a tumour-mode run: the clone profile's
depth on the copy-number scale (`base * 2^(log2 / c)` with the clone's
contrast `c`; the windows of the profiles, 1 Mb by default), the
split-half oriented B-allele fraction of the windows with at least
`min_hap` molecule votes, a single line at the expected major fraction
of each segment (the pseudobulk BAF is oriented to the major allele, so
it is not mirrored), the called copy number as a thin dark line and the
minor-allele strip. The title names the clone, the cells of its
pseudobulk, its baseline, contrast and window size.

## Usage

``` r
plot_clone_tracks(
  tracks,
  clone,
  min_hap = 50,
  cn_max = NULL,
  raster = TRUE,
  base_size = 11
)
```

## Arguments

- tracks:

  [`clone_tracks()`](https://ljwharbers.github.io/lasco/reference/clone_tracks.md)
  output

- clone:

  clone id

- min_hap:

  minimal number of molecule votes of a BAF point

- cn_max:

  upper end of the copy-number axis (NULL: the tracks' `cn_max`
  attribute)

- raster:

  rasterise the points (ggrastr)

- base_size:

  base font size

## Value

a patchwork object

## See also

[`clone_tracks()`](https://ljwharbers.github.io/lasco/reference/clone_tracks.md),
[`plot_clones_pdf()`](https://ljwharbers.github.io/lasco/reference/plot_clones_pdf.md)
