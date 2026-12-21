# Data of the copy-number heatmap

Collects the segments and rows that
[`plot_cn_heatmap()`](https://ljwharbers.github.io/lasco/reference/plot_cn_heatmap.md)
draws, from a tumour-mode result.

- `level = "clone"`: one row per clone, its segments from the result's
  clone segments (`state` nA:nB; `major` the larger, `minor` the smaller
  allele count). Rows: the tumour clones by decreasing number of
  assigned cells (rows of `assignments` with `assigned` TRUE and not
  `doublet_like`), then the normal clone (`normal` TRUE in the clones
  table, else the clone named N0). `faded` is FALSE throughout.

- `level = "cell"`: one row per cell, its segments the reportable
  per-cell calls (`calls` with `level` "cell", `reportable` TRUE and
  `source` confirmed or inherited), each with the state of the clone
  segment it carries: the segment of the cell's clone in `assignments`
  with the call's coordinates, as
  [`cell_tracks()`](https://ljwharbers.github.io/lasco/reference/cell_tracks.md)
  links them. `faded` marks the inherited calls (the clone's segment,
  not confirmed in the cell). A region without a call is neutral. Cells:
  those of the result's cells table, without those with `qc` FALSE when
  the table has that column, with at least `min_frag` fragments
  (`n_frag`), and within `cells` when given. Rows are grouped by clone:
  the assigned cells of each clone in the order of the clone level, then
  the cells without an assigned clone ("unassigned"), then the cells
  with `doublet_like` TRUE in `assignments` ("doublet-like", when that
  column exists). Within a group, cells are ordered by their signed call
  profile: per call +1 confirmed or +0.5 inherited, negative for a loss
  or LOH (total copies at or below the baseline). The distinct profiles
  of a group are clustered (Ward.D2 on Euclidean distances, each profile
  weighted by its number of cells, which is close to but not the same
  tree as clustering every cell) and cells with the same profile stay
  together, by decreasing `n_frag`; groups of fewer than 3 cells or
  without calls are ordered by decreasing `n_frag`. Segments are sorted
  by decreasing length, so that finer calls are drawn last, on top.

## Usage

``` r
cn_heatmap_data(
  x,
  level = c("clone", "cell"),
  cells = NULL,
  min_frag = 0,
  haploid = NULL
)
```

## Arguments

- x:

  a `lasco` result of a tumour-mode run, a caller run directory
  ([`read_lasco()`](https://ljwharbers.github.io/lasco/reference/read_lasco.md)),
  or a data.frame of segments

- level:

  "clone" (one row per clone) or "cell" (one row per cell)

- cells:

  cells to keep (cell level; default all)

- min_frag:

  minimal number of fragments of a cell (cell level; the cells table's
  `n_frag`)

- haploid:

  chromosomes with a baseline of one copy (default: from the segments'
  `ploidy`)

## Value

object of class `cn_heatmap_data`: a list with `segments` (data.table
row, chrom, start, end, major, minor, ploidy, faded), `rows` (data.table
row, group, in drawing order from the top; at clone level also
`n_cells`, the assigned cells), `genome` (chrom, len, offset, mid,
shade: a concatenated genome axis), `level` ("clone", "cell" or "table")
and `haploid` (the chromosomes on which all clone or table segments have
ploidy 1)

## Details

The chromosome baseline is 2 copies, or 1 on haploid chromosomes: by
default those with `ploidy` 1 in the clone segments; `haploid`
(chromosome names) overrides that, and is the only source when the
segments have no `ploidy`. `x` can also be a table of segments as
[`plot_cn_heatmap()`](https://ljwharbers.github.io/lasco/reference/plot_cn_heatmap.md)
takes it (see there); `level` and the cell filters do not apply to it.

## See also

[`plot_cn_heatmap()`](https://ljwharbers.github.io/lasco/reference/plot_cn_heatmap.md)
