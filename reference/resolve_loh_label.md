# Depth-consistent labels of called LOH rows (normal mode)

The normal state set
([`caller_states()`](https://ljwharbers.github.io/lasco/reference/caller_states.md))
scores loss (1:0) and CN-LOH (2:0) on the same near-complete-LOH allelic
row, so the label of an LOH row is decided by the depth term alone
(`dl_loss > 0`: loss; else CN-LOH, whose depth term is 0), and the set
has no allele-specific gain: a region with complete LOH and clearly
raised depth (three or more copies of one haplotype) fits the gain rows
(f 2/3, 3/4) badly and is labelled CN-LOH. This step relabels each
called per-cell `loss` / `cnloh` row by its depth z against the depth
null of its class x stratum (the Student-t of
[`fit_depth_null()`](https://ljwharbers.github.io/lasco/reference/fit_depth_null.md),
[`match_depth_null()`](https://ljwharbers.github.io/lasco/reference/match_depth_null.md);
`tpar = NULL`: N(0, 1)), with the bounds of the `"z"` gain gate of
[`resolve_nested()`](https://ljwharbers.github.io/lasco/reference/resolve_nested.md)
on both sides:

- `z_up = max(t_m + mu_g / 2, t_m + t_s * qt(q, t_df))`,
  `mu_g = shifts["gain"] / pmax(sd_null, sd_floor)`;

- `z_dn = min(t_m + mu_l / 2, t_m - t_s * qt(q, t_df))`,
  `mu_l = shifts["loss"] / pmax(sd_null, sd_floor)`;

- `z > z_up`: `gain` (nominal 3:0, complete LOH with raised depth);
  `z < z_dn`: `loss`; otherwise `cnloh`.

## Usage

``` r
resolve_loh_label(
  calls,
  scores = NULL,
  q = 0.95,
  tpar = NULL,
  params = caller_defaults(),
  centre = NULL
)
```

## Arguments

- calls:

  cell-level calls table
  ([`call_table()`](https://ljwharbers.github.io/lasco/reference/call_table.md),
  after
  [`resolve_nested()`](https://ljwharbers.github.io/lasco/reference/resolve_nested.md))

- scores:

  scored rows (`cell`, `region`, `z`, `sd_null`; with `tpar` also
  `class`, `stratum`; `n_hap` and `allelic_ok` when present); NULL when
  `calls` has these columns

- q:

  null quantile of the depth bounds (0.95)

- tpar:

  Student-t fits per class x stratum
  ([`fit_depth_null()`](https://ljwharbers.github.io/lasco/reference/fit_depth_null.md),
  completed as in
  [`caller_normal()`](https://ljwharbers.github.io/lasco/reference/caller_normal.md));
  NULL = N(0, 1)

- params:

  [`caller_defaults()`](https://ljwharbers.github.io/lasco/reference/caller_defaults.md)
  (`shifts`, `sd_floor`)

- centre:

  NULL (depth relative to the cell's total) or the `centre` table of
  [`balanced_centre()`](https://ljwharbers.github.io/lasco/reference/balanced_centre.md)

## Value

`calls` with the new label in `state`, `resolved`
(`"label <old> > <new>"` on a changed row, appended with `"; "` to an
existing text; NA = unchanged) and the bounds used, `label_z_dn` and
`label_z_up` (NA on rows the step did not look at)

## Details

Under the depth null about `1 - q` of true CN-LOH rows pass `z_up` (the
null quantile is the floor of the bound, the midpoint to the gain shift
can only raise it). On the other side, a true loss whose z is not below
`z_dn` is labelled CN-LOH: where the depth cannot tell the two apart (a
cell with a large `sd_null`, e.g. a highly aneuploid cell whose null
spread is inflated by its own events, or a depth contrast weaker than
the loss shift), the label is CN-LOH, not loss. Only the label changes:
the row keeps its `score`, `thr`, `called` and `reportable` flag (a
relabelled arm / 50 Mb gain stays reportable: it was called and
reportable as an LOH event, whereas the calling policy lists
sub-chromosome gains as not reportable per cell). The step adds no call
and removes none. Rows it does not look at: other levels (pools keep
their labels: the step is per cell), uncalled rows, other states,
depth-only rows (`allelic_ok` FALSE: male chrX / chrY) and rows without
allele votes (`n_hap` 0 or NA: no allelic evidence of LOH). A row with
NA z, or NA class / stratum with `tpar`, keeps its label. A class x
stratum without a fit takes the fit of its `sd_class`
([`resolve_nested()`](https://ljwharbers.github.io/lasco/reference/resolve_nested.md));
without one it stops.
[`caller_normal()`](https://ljwharbers.github.io/lasco/reference/caller_normal.md)
applies it by default (`loh_label = "z"`, at `loh_label_q = 0.80`); this
function's own default `q` stays 0.95.

With `centre` the rows of its cells are labelled by their depth relative
to the cell's balanced arms
([`balanced_centre()`](https://ljwharbers.github.io/lasco/reference/balanced_centre.md))
with the same rule; the bounds are given on the scale of the row's z, so
`z > label_z_up` and `z < label_z_dn` hold for these rows too.
