# Nested LOH rows take the label of the larger LOH row they lie in (normal mode, `loh_label = "z"`)

[`resolve_loh_label()`](https://ljwharbers.github.io/lasco/reference/resolve_loh_label.md)
and the window gain rule
([`resolve_window_gain()`](https://ljwharbers.github.io/lasco/reference/resolve_window_gain.md))
decide each row on its own z, so the nested rows of one cell and
chromosome (chromosome, arms, 50 Mb and 20 Mb tiles) can disagree: under
a called chromosome-wide CN-LOH some nested tiles are labelled gain or
loss, and one event is reported as several. The z of a small region is
noisier, and for regions picked for their allelic signal biased upwards
(votes and depth correlate within a cell), so the larger region's label
is the more reliable one. This step, the last of the per-cell label
steps of
[`caller_normal()`](https://ljwharbers.github.io/lasco/reference/caller_normal.md)
with `loh_label = "z"` (after `label_config()`), makes nested rows of
the LOH family take the label of the larger row they lie in.

## Usage

``` r
inherit_loh_label(
  calls,
  scores = NULL,
  q = 0.99,
  tpar = NULL,
  params = caller_defaults(),
  regions = NULL,
  centre = NULL
)
```

## Arguments

- calls:

  cell-level calls table after
  [`resolve_loh_label()`](https://ljwharbers.github.io/lasco/reference/resolve_loh_label.md)
  and `label_config()` (with `config`)

- scores:

  scored rows for the depth bounds of the decisive exception (`cell`,
  `region`, `z`, `sd_null`; with `tpar` also `class`, `stratum`); NULL
  when `calls` has these columns

- q:

  null quantile of the decisive exception (0.99)

- tpar:

  Student-t fits per class x stratum
  ([`fit_depth_null()`](https://ljwharbers.github.io/lasco/reference/fit_depth_null.md),
  completed as in
  [`caller_normal()`](https://ljwharbers.github.io/lasco/reference/caller_normal.md));
  NULL = N(0, 1)

- params:

  [`caller_defaults()`](https://ljwharbers.github.io/lasco/reference/caller_defaults.md)
  (`shifts`, `sd_floor`)

- regions:

  optional regions table to fill missing coordinates

- centre:

  the `centre` table given to
  [`resolve_loh_label()`](https://ljwharbers.github.io/lasco/reference/resolve_loh_label.md)
  (the decisive exception uses the same depth), or NULL

## Value

`calls` with the inherited labels

## Details

**LOH family**: called cell-level rows of class `chrom`, `arm`, `50Mb`
or `20Mb` whose `state` and `config` (`label_config()`) are `loss` 1:0,
`cnloh` 2:0 or `gain` 3:0 (complete LOH with raised depth: a loss /
CN-LOH row relabelled by
[`resolve_loh_label()`](https://ljwharbers.github.io/lasco/reference/resolve_loh_label.md),
or a window gain whose LOH window term is above `win_min`). Depth-only
rows (no `config`), gains of other configurations (2:1, 3:1, 4:1) and
named events are not in it.

**Rule**: per cell x chromosome the family rows are taken from the
largest down (size, then class: chromosome, arm, 50 Mb, 20 Mb, then
region name; independent of the row order). A row nested in a larger
family row that is called and reportable (nesting as in
[`consolidate_calls()`](https://ljwharbers.github.io/lasco/reference/consolidate_calls.md)
with `min_overlap = 1`: coordinates contained, and a row without
coordinates only in the chromosome; the smallest such row is its parent,
which has been decided before it; a row that only overlaps a larger row
inherits nothing, since part of it lies where the larger row says
nothing, even where the events merge overlapping rows of one label)
takes the parent's label and its configuration, unless the row is of
class `arm` or `50Mb` and its own label is `loss` or `gain` (not the
parent's) and its z passes the bound of that label at the null quantile
`q` (0.99; `gain`: z above `up`, `loss`: z below `dn` of
`depth_null_bounds()`): a decisive sub-event, e.g. an arm loss within a
chromosome-wide CN-LOH, keeps its label (and is the parent of the tiles
within it). A 20 Mb row always inherits. A parent must be reportable, so
a chromosome window gain reported at arm level
([`resolve_window_gain()`](https://ljwharbers.github.io/lasco/reference/resolve_window_gain.md))
does not pass its label on.

Only the label changes: `state` and `config`, and `resolved` gets
`"label <old> > <new> (nested in <parent>)"` appended with `"; "` to an
existing text (a row relabelled by its own z and changed back by
inheritance carries both texts, the whole story). `score`, `thr`,
`called`, `reportable` and the bounds stay as they are.
