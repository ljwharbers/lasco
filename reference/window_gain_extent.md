# The extent of per-cell chromosome window gains (normal mode, `gain_rule = "window"`)

An arm-scale gain also passes the window rule
([`resolve_window_gain()`](https://ljwharbers.github.io/lasco/reference/resolve_window_gain.md))
on its chromosome row, and the event is then reported as the whole
chromosome. This step of
[`caller_normal()`](https://ljwharbers.github.io/lasco/reference/caller_normal.md)
with `gain_rule = "window"` (after
[`resolve_window_gain()`](https://ljwharbers.github.io/lasco/reference/resolve_window_gain.md)
and, with `loh_label = "z"`, after
[`resolve_loh_label()`](https://ljwharbers.github.io/lasco/reference/resolve_loh_label.md))
reports such a gain at arm level. Per cell-level chromosome row that
passes the window rule (called, reportable; a second-tier gain of
[`resolve_window_gain()`](https://ljwharbers.github.io/lasco/reference/resolve_window_gain.md)
alike), its two arm rows in `scores`: when exactly one arm passes the
rule and the other arm's row (eligible, with a z and a bound) does not
carry a depth gain, the chromosome row is not reportable (it stays
called; `resolved` gets `"extent <arm>"` appended with `"; "`, e.g.
`"window gain; extent chr2q"`) and the passing arm row reports the gain.
The other arm carries a depth gain when its z is above its own bound of
the depth condition at `q` (`up` of `depth_null_bounds()`, as the window
rule) or when its called LOH row was labelled gain by its z
([`resolve_loh_label()`](https://ljwharbers.github.io/lasco/reference/resolve_loh_label.md),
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
  w2 = Inf,
  labels = NULL
)
```

## Arguments

- calls:

  cell-level calls table after
  [`resolve_window_gain()`](https://ljwharbers.github.io/lasco/reference/resolve_window_gain.md)
  (and
  [`resolve_loh_label()`](https://ljwharbers.github.io/lasco/reference/resolve_loh_label.md))

- scores:

  scored rows as for
  [`resolve_window_gain()`](https://ljwharbers.github.io/lasco/reference/resolve_window_gain.md);
  their `window_gain` column (the rule's verdict, set by
  [`caller_normal()`](https://ljwharbers.github.io/lasco/reference/caller_normal.md))
  when present, else the rule is evaluated on them

- q, w:

  the window rule's null quantile and windowed LLR threshold
  ([`resolve_window_gain()`](https://ljwharbers.github.io/lasco/reference/resolve_window_gain.md))

- tpar:

  Student-t fits per class x stratum
  ([`fit_depth_null()`](https://ljwharbers.github.io/lasco/reference/fit_depth_null.md),
  completed as in
  [`caller_normal()`](https://ljwharbers.github.io/lasco/reference/caller_normal.md));
  NULL = N(0, 1)

- params:

  [`caller_defaults()`](https://ljwharbers.github.io/lasco/reference/caller_defaults.md)
  (`shifts`, `sd_floor`, `eps`, `win_min`)

- regions:

  optional regions table for the coordinates of an arm that is not in
  the calls

- w2:

  the second-tier threshold of
  [`resolve_window_gain()`](https://ljwharbers.github.io/lasco/reference/resolve_window_gain.md):
  the rule's verdicts when `scores` has no `window_gain` column, and the
  windowed gain LLR an arm needs to carry a second-tier chromosome gain
  (`Inf`, the default here: second-tier gains are not narrowed;
  [`caller_normal()`](https://ljwharbers.github.io/lasco/reference/caller_normal.md)
  passes `gain_window_min2`, or `Inf` with `gain_at_arm = FALSE`)

- labels:

  NULL (the labels of `calls`) or `calls` as
  [`resolve_loh_label()`](https://ljwharbers.github.io/lasco/reference/resolve_loh_label.md)
  labels it without a `centre` (same rows): gains are called by the
  depth relative to the cell's total, so whether an arm labelled gain by
  its z carries a depth gain is read from the labels relative to the
  total too
  ([`caller_normal()`](https://ljwharbers.github.io/lasco/reference/caller_normal.md)
  with re-centred cells)

## Value

`calls` with `reportable` and `resolved` updated on the rows reported at
an arm's extent, and the arm rows that report a second-tier gain

## Details

**Second-tier gains.** Arms have no second tier, so the arm that carries
a second-tier chromosome gain
([`resolve_window_gain()`](https://ljwharbers.github.io/lasco/reference/resolve_window_gain.md),
`resolved` `"score gain, window support"`) usually passes neither tier,
and the rule above never applies to it. For such a chromosome row with
no passing arm, an arm **carries** the gain when it meets the tier-2
conditions that are measured per region, the depth condition (z above
`up` at `q`) and a windowed gain LLR above `w2`, and the other arm
**does not** when it shows no depth gain in the sense above (usable, z
not above its bound, not labelled gain by its z). When exactly one arm
carries the gain and the other does not (and no passing tile lies within
the other arm), the gain is reported at that arm: the chromosome row is
not reportable (`"extent <arm>"`, as above) and the arm row becomes a
called, reportable gain with its own `score` and `thr` (its combined
score and threshold; a row the calls lack, best state neutral, is added
from `scores`), `resolved` gets
`"second-tier gain of <chromosome> at this arm"` (`"... (was <state>)"`
when it was called as another state), and `wg`, `wg_f`, `gate_z`,
`gate_thr` and `config` (as for a window gain: `"3:0"` when the LOH
window term is above `win_min` or it was called loss / CN-LOH, also when
[`resolve_loh_label()`](https://ljwharbers.github.io/lasco/reference/resolve_loh_label.md)
has relabelled it gain since, else the configuration of `wg_f`) are the
arm's. A whole-chromosome gain whose arms both pass the depth condition
stays a chromosome event.

The gain stays one event, but the number of events of the chromosome can
change with its extent, as for a first-tier gain reported at an arm: a
reportable gain row that lay in the chromosome's event and does not join
the arm's (e.g. an LOH tile labelled gain by its z in the other arm)
becomes an event of its own. With `loh_label = "z"` the LOH rows nested
in a `"3:0"` arm take its label
([`inherit_loh_label()`](https://ljwharbers.github.io/lasco/reference/inherit_loh_label.md))
and are part of its event. With `loh_label = "score"` no row takes the
label of another: an arm called CN-LOH that carries the gain is a
`"3:0"` gain (`"(was cnloh)"`, as an arm that passes the first tier) and
a reportable CN-LOH tile within it, until then part of the arm's CN-LOH
event, is an event of its own.

With the chromosome row, the passing window gains of the chromosome that
overlap the passing (or carrying) arm without lying within it (50 Mb /
20 Mb tiles across the arm boundary; rows with coordinates) are switched
off the same way, so that the gain is one event at the arm. The rule is
not applied one level down (arm vs its 50 Mb tiles): the tiles are not
aligned with the arms. Nothing else changes (`state`, `score`, `called`,
other rows).
