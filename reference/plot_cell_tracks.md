# Plot the tracks of one cell

`style = "cn"` (the default): three stacked panels on a concatenated
genome axis, the same figure as
[`plot_clone_tracks()`](https://ljwharbers.github.io/lasco/reference/plot_clone_tracks.md)
draws for a clone pseudobulk.

- Depth on the copy-number scale: each window's log2 ratio converted to
  copies, `base * 2^(log2 / c)` with `base` the copy-number baseline of
  the fitted segment under the window and `c` the clone's depth contrast
  (1 in normal mode), with light lines at every whole copy number. The
  axis reaches `cn_max` copies (points above are drawn on its top edge).
  One window size per figure (`bin`, named in the title): with
  `bin = "auto"` 1 Mb for a cell with at least 100,000 fragments, 5 Mb
  from 20,000, else 10 Mb (5 Mb when the fragment count is unknown; the
  nearest size the tracks have when they lack it: tracks of
  [`cell_tracks()`](https://ljwharbers.github.io/lasco/reference/cell_tracks.md)
  with its default `bins` have 1 Mb and `agg` windows only,
  `cell_tracks(bins = c(1e6, 5e6, 1e7))` adds the 10 Mb windows for
  shallow cells). Points are larger the fewer windows there are. Windows
  above the axis are drawn as triangles on its top edge
  (`mark_clamped = TRUE`, the default; `FALSE`: as points on the top
  edge, as before). The fitted copy number is a thin dark line. Segments
  off the baseline or with LOH carry their nA:nB state in a lane above
  the panel, off the data (`labels`: TRUE, the default, for segments of
  at least 15 Mb; a number sets that minimal length in bp; FALSE: no
  labels); of labels that would overlap, the one of the longer segment
  is drawn. On a haploid chromosome (a male chrX or chrY) the label
  gives the copies and the chromosome, e.g. "2 (X)": two copies of the
  single X, not the LOH that "2:0" would suggest.

- The haplotype fraction (y title "haplotype fraction"; earlier versions
  named it BAF): in each window the fraction of the cell's molecule
  votes for haplotype A, nA / (nA + nB), in windows of the same size,
  but not below the tracks' `agg` windows (single cells are too sparse
  at 1 Mb). Which haplotype is A depends on the orientation of the
  tracks
  ([`cell_tracks()`](https://ljwharbers.github.io/lasco/reference/cell_tracks.md)
  `orient`): with `"none"` haplotype A of the phasing input; with
  `"clone"` each phase block is turned to the haplotype that the other
  cells of the cell's clone favour (so A is the clone's major
  haplotype); with `"pseudobulk"` the one that all other cells favour.
  Thin dark lines at the expected major fraction and, with `mirror`, at
  the minor fraction (none on haploid chromosomes, which have no votes),
  and a guide at 0.5. `mirror = "auto"` (the default) leaves the minor
  fraction's line out for a cell oriented to its clone (its points
  follow the major fraction) and draws it otherwise, as earlier versions
  did for every cell.

- A strip of the copies of the minor allele (black none, i.e. LOH; grey
  one; green two or more; nothing on haploid chromosomes), with the
  chromosome labels under it. Where a call and the cell's neutral row
  overlap, the strip shows the call.

## Usage

``` r
plot_cell_tracks(
  tracks,
  cell,
  ylim_log2 = c(-2, 2),
  min_hap = 3,
  raster = TRUE,
  base_size = 11,
  style = c("cn", "classic"),
  bin = "auto",
  cn_max = NULL,
  mirror = "auto",
  labels = TRUE,
  mark_clamped = TRUE
)
```

## Arguments

- tracks:

  [`cell_tracks()`](https://ljwharbers.github.io/lasco/reference/cell_tracks.md)
  output

- cell:

  cell barcode

- ylim_log2:

  limits of the log2 track of the classic style (points outside are
  squished onto the border); the cn style does not use it and says so
  with a message when it is given

- min_hap:

  minimal number of molecule votes of a BAF point

- raster:

  rasterise the points (ggrastr)

- base_size:

  base font size

- style:

  "cn" (depth on the copy-number scale) or "classic" (the figure of
  lasco 0.2.2)

- bin:

  window size of the depth points (bp; one of the tracks' sizes), or
  "auto" (by the cell's fragment count)

- cn_max:

  upper end of the copy-number axis (NULL: the tracks' `cn_max`
  attribute, else the highest copy number of their segments, between 4
  and 8)

- mirror:

  draw the line at the expected minor fraction too: TRUE, FALSE, or
  "auto" (not for a cell whose tracks are oriented to its clone in the
  cn style; always in the classic style)

- labels:

  state labels of the cn style: TRUE (segments of at least 15 Mb), FALSE
  (none) or a minimal segment length (bp)

- mark_clamped:

  cn style: draw windows above the copy-number axis as triangles on its
  top edge

## Value

a patchwork object

## Details

Points are coloured by the total copy number of their segment relative
to the chromosome's baseline (2 copies, 1 on haploid chromosomes), with
the colours of
[`plot_cn_heatmap()`](https://ljwharbers.github.io/lasco/reference/plot_cn_heatmap.md)
(a mid grey at the baseline). Segments not confirmed in the cell
(inherited from the clone, or a clone segment without a reportable call)
are drawn lighter, as the heatmap draws inherited calls. The panels
carry no legend:
[`plot_cells_pdf()`](https://ljwharbers.github.io/lasco/reference/plot_cells_pdf.md)
adds one per page.

`style = "classic"` draws the figure of lasco 0.2.2 and earlier: the
depth log2 ratio (grey: 1 Mb windows; black: `agg` windows) with the
expected log2 of the fitted segments; the oriented B-allele fraction
(`agg` windows, point size by the number of molecule votes; y title
"BAF" as in 0.2.2) with the expected major / minor fractions; a ribbon
of the fitted nA:nB states (labelled when longer than 20 Mb), with
segments confirmed in the cell outlined. Segments are coloured by state
label; inherited segments are dashed. `bin`, `cn_max`, `labels` and
`mark_clamped` do not apply to it, `ylim_log2` only to it;
`mirror = FALSE` leaves out the minor fraction's line (`"auto"` draws
it, as 0.2.2 did).

Tracks of earlier versions (1 Mb and `agg` windows only, no `contrast`)
plot in both styles; the cn style recovers each clone's contrast from
the expected log2 of its segments off the baseline. Needs ggplot2 and
patchwork (ggrastr, when installed, rasterises the points; when it
cannot rasterise here, e.g. without a working Cairo, the points are
drawn unrasterised, with one message per session).
