# Plot the copy-number heatmap

One row per clone or per cell on a concatenated genome axis.

- Fill: the total copy number relative to the chromosome's baseline (2
  copies, 1 on haploid chromosomes): baseline grey, one copy below light
  blue, two or more below dark blue, above the baseline a light-to-dark
  red ramp with one step per copy up to `max_cn` (more copies are drawn
  as `max_cn`). The legend names the copies at the diploid baseline;
  with haploid chromosomes in the data its title says that their copies
  are one fewer than the key (a male chrX with 2 copies has the fill of
  3).

- LOH layer (`loh`): the copies of the minor allele relative to the
  baseline's (1): 0 copies (loss of heterozygosity) black, 1 a darker
  neutral grey than the total's (so that the two neutrals differ), 2 or
  more green. Haploid chromosomes have no minor allele. `"strip"` draws
  it in the lower 30 % of each row, only where the minor allele differs
  from the baseline; with a line colour `strip_line`, the strip becomes
  a band across all diploid chromosomes of every row, whether or not a
  segment covers them (the grey of one minor copy where the minor allele
  has one copy or there is no segment), with the total copy number above
  it and the line in between; on haploid chromosomes (those of the
  data's `haploid`) and under segments with ploidy 1 there is no band
  and no line, and the total fills the row. `"panel"` draws it as a
  second heatmap to the right, with the same rows and genome axis, on
  the grey of one minor copy; haploid chromosomes and segments with
  ploidy 1 are left white there. `"none"` leaves it out; `"auto"` is
  `"strip"` up to 60 rows and `"panel"` above (a strip needs about 3
  pixels per row).

- Calls that are not confirmed (`faded`: the inherited calls at cell
  level) are drawn 30 % toward white (`inherited = "faded"`; a call at
  the baseline of its layer stays grey), like the others (`"full"`), or
  not at all (`"hide"`). When faded calls are drawn, each key gets a
  second row with the faded tones.

## Usage

``` r
plot_cn_heatmap(
  x,
  loh = c("auto", "strip", "panel", "none"),
  inherited = c("faded", "full", "hide"),
  max_cn = 8,
  chroms = NULL,
  annotate = NULL,
  row_labels = NULL,
  base_size = 11,
  raster = TRUE,
  row_gap = 0,
  strip_line = NA,
  group_line_colour = "black",
  group_line_casing = "white",
  ...
)
```

## Arguments

- x:

  a
  [`cn_heatmap_data()`](https://ljwharbers.github.io/lasco/reference/cn_heatmap_data.md)
  object, or anything
  [`cn_heatmap_data()`](https://ljwharbers.github.io/lasco/reference/cn_heatmap_data.md)
  takes (a tumour-mode result, a caller run directory, a table of
  segments)

- loh:

  the minor-allele layer: "auto", "strip", "panel" or "none"

- inherited:

  drawing of calls that are not confirmed: "faded", "full" or "hide"

- max_cn:

  copies at the top of the colour scale (\>= 3)

- chroms:

  chromosomes on the axis, in this order (default: all of the data,
  chr1..chr22, chrX, chrY)

- annotate:

  optional data.frame with a `row` column and further columns, each
  drawn as a bar of discrete colours left of the heatmap

- row_labels:

  label the rows on the y axis (NULL: at clone and table level with up
  to 60 rows)

- base_size:

  base font size

- raster:

  rasterise the cell-level rectangles (ggrastr)

- row_gap:

  white space between neighbouring rows, as a fraction of the row height
  (0 to 0.9; default 0: none); meant for heatmaps with few rows: above
  60 rows the chromosome lines and annotation bars are drawn as without
  a gap

- strip_line:

  colour of a line between the total copy number and the minor-allele
  strip, which then becomes a full band on diploid chromosomes (`NA`,
  the default, or NULL: no line, the strip only where the minor allele
  differs from one copy); ignored without the strip

- group_line_colour:

  colour of the lines between groups of rows (cell level, tables with a
  `group`)

- group_line_casing:

  colour of a wider line under each group line (default white; `NA` or
  NULL: none, the black lines of lasco 0.2.2, which vanish on black LOH)

- ...:

  passed to
  [`cn_heatmap_data()`](https://ljwharbers.github.io/lasco/reference/cn_heatmap_data.md)
  when `x` is not a `cn_heatmap_data` object (e.g. `level = "cell"`,
  `min_frag`, `haploid`)

## Value

a ggplot (a single panel) or a patchwork object

## Details

Rows sit at y = n, n - 1, ..., 1 from the top (n rows; the first row of
`rows` at y = n) on a continuous y axis with limits `c(0.5, n + 0.5)`
and no expansion, so that a panel with the same convention (e.g. a
ggtree tree whose tip order matches) aligns with it when patchwork puts
it to the left. `row_gap` leaves white space between neighbouring rows:
each row is drawn from y - 0.5 + row_gap / 2 to y + 0.5 - row_gap / 2,
in the heatmaps and the annotation bars alike. The defaults
(`row_gap = 0`, `strip_line = NA`) draw the layout of lasco 0.2.2 (with
the colours, keys and group lines described here, which differ from
0.2.2); `row_gap = 0.15, strip_line = "white"` gives rows separated by
white space with a full strip band under a white line. Clone and table
rows are labelled on the y axis (`row_labels`, default up to 60 rows).
Cell rows carry no labels but an annotation bar on the left coloured by
their group (clone), with thin lines at the group boundaries
(`group_line_colour` over a wider casing of `group_line_casing`, by
default black on white, so that they show on black LOH); a table with a
`group` column gets the same bar. Chromosome labels drop the "chr"
prefix and skip labels that would overlap.

A table of segments has columns `row`, `chrom`, `start`, `end` and the
copy numbers: `major` + `minor`, `cn_a` + `cn_b` (either order), or
`state` ("a:b"); optionally `ploidy` (1 or 2; default 2, or `haploid`
passed in `...`), `faded` and `group`. Its rows are drawn in the order
of the factor levels of `row`, else in order of first appearance; levels
without segments are neutral rows.

Needs ggplot2 and patchwork; with `raster = TRUE` and ggrastr installed
and working
([`plot_cell_tracks()`](https://ljwharbers.github.io/lasco/reference/plot_cell_tracks.md)
checks it the same way), the rectangles of the cell level (and of tables
with more than 60 rows) are rasterised.

## See also

[`cn_heatmap_data()`](https://ljwharbers.github.io/lasco/reference/cn_heatmap_data.md)
