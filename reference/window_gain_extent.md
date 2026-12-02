# The extent of per-cell chromosome window gains (normal mode, `gain_rule = "window"`)

An arm-scale gain also passes the window rule
([`resolve_window_gain()`](https://ljwharbers.github.io/scphasedcn/reference/resolve_window_gain.md))
on its chromosome row, and the event is then reported as the whole
chromosome. This step of
[`caller_normal()`](https://ljwharbers.github.io/scphasedcn/reference/caller_normal.md)
with `gain_rule = "window"` (after
[`resolve_window_gain()`](https://ljwharbers.github.io/scphasedcn/reference/resolve_window_gain.md)
and, with `loh_label = "z"`, after
[`resolve_loh_label()`](https://ljwharbers.github.io/scphasedcn/reference/resolve_loh_label.md))
reports such a gain at arm level. Per cell-level chromosome row that
passes the window rule (called, reportable; a second-tier gain of
[`resolve_window_gain()`](https://ljwharbers.github.io/scphasedcn/reference/resolve_window_gain.md)
alike), its two arm rows in `scores`: when exactly one arm passes the
rule and the other arm's row (eligible, with a z and a bound) does not
carry a depth gain, the chromosome row is not reportable (it stays
called; `resolved` gets `"extent <arm>"` appended with `"; "`, e.g.
`"window gain; extent chr2q"`) and the passing arm row reports the gain.
The other arm carries a depth gain when its z is above its own bound of
the depth condition at `q` (`up` of `depth_null_bounds()`, as the window
rule) or when its called LOH row was labelled gain by its z
([`resolve_loh_label()`](https://ljwharbers.github.io/scphasedcn/reference/resolve_loh_label.md),
`label_z_up` set: complete LOH with raised depth, e.g. both arms of a
3:0 chromosome). When the other arm carries a depth gain (it fails only
the allele condition, e.g. few votes), has no usable row (an acrocentric
or ineligible p arm, NA z) or holds a passing 50 Mb / 20 Mb window gain
within it (the gain extends into it; rows with coordinates), the
chromosome row stays reportable.

## Usage

``` r
window_gain_extent(
  calls,
  scores,
  q = 0.99,
  w = 15,
  tpar = NULL,
  params = caller_defaults(),
  regions = NULL,
  w2 = Inf
)
```

## Arguments

- calls:

  cell-level calls table after
  [`resolve_window_gain()`](https://ljwharbers.github.io/scphasedcn/reference/resolve_window_gain.md)
  (and
  [`resolve_loh_label()`](https://ljwharbers.github.io/scphasedcn/reference/resolve_loh_label.md))

- scores:

  scored rows as for
  [`resolve_window_gain()`](https://ljwharbers.github.io/scphasedcn/reference/resolve_window_gain.md);
  their `window_gain` column (the rule's verdict, set by
  [`caller_normal()`](https://ljwharbers.github.io/scphasedcn/reference/caller_normal.md))
  when present, else the rule is evaluated on them

- q, w:

  the window rule's null quantile and windowed LLR threshold
  ([`resolve_window_gain()`](https://ljwharbers.github.io/scphasedcn/reference/resolve_window_gain.md))

- tpar:

  Student-t fits per class x stratum
  ([`fit_depth_null()`](https://ljwharbers.github.io/scphasedcn/reference/fit_depth_null.md),
  completed as in
  [`caller_normal()`](https://ljwharbers.github.io/scphasedcn/reference/caller_normal.md));
  NULL = N(0, 1)

- params:

  [`caller_defaults()`](https://ljwharbers.github.io/scphasedcn/reference/caller_defaults.md)
  (`shifts`, `sd_floor`)

- regions:

  optional regions table for the coordinates of an arm that is not in
  the calls

- w2:

  the second-tier threshold of
  [`resolve_window_gain()`](https://ljwharbers.github.io/scphasedcn/reference/resolve_window_gain.md)
  (used only when `scores` has no `window_gain` column)

## Value

`calls` with `reportable` and `resolved` updated on the rows reported at
an arm's extent

## Details

With the chromosome row, the passing window gains of the chromosome that
overlap the passing arm without lying within it (50 Mb / 20 Mb tiles
across the arm boundary; rows with coordinates) are switched off the
same way, so that the gain is one event at the arm. The rule is not
applied one level down (arm vs its 50 Mb tiles): the tiles are not
aligned with the arms. Nothing else changes (`state`, `score`, `called`,
other rows).
