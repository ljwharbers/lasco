# Consolidate nested (and overlapping) calls into events

Per cell (or pool / clone) x chromosome x state, the called regions are
taken from the largest down (ties to the higher score). A region that
lies within a region already kept (nested), or, with `min_overlap` below
1, overlaps one by at least `min_overlap` of its own length, is merged
into the first such kept region (the largest, ties to the higher score);
otherwise it is kept as an event of its own. An event keeps the
coordinates, class, score and configuration of its kept region (the top
region), never the union of the merged regions, so a tile that reaches
past an arm boundary does not extend the arm's event. A region merged
into an event does not extend it either, so chains do not join: when B
overlaps A and C but A and C do not overlap each other, B joins the
first of A and C that was kept and the other stays an event of its own.
Same-class tiles do not overlap (the tiles of one size tile the
chromosome) and regions that only touch (one ends where the other
starts) do not overlap.

## Usage

``` r
consolidate_calls(
  calls,
  regions = NULL,
  reportable_only = TRUE,
  min_overlap = 1
)
```

## Arguments

- calls:

  calls table
  ([`call_table()`](https://ljwharbers.github.io/lasco/reference/call_table.md),
  [`call_pools()`](https://ljwharbers.github.io/lasco/reference/call_pools.md))

- regions:

  optional regions table to fill missing coordinates

- reportable_only:

  only reportable calls

- min_overlap:

  a region joins a larger kept region of the same cell, chromosome and
  state that it overlaps by at least this fraction of its own length
  (one number in 0 to 1; 0 = any overlap); 1 (default) = nested only,
  the rule of earlier versions

## Value

data.table cell, chrom, start, end, state, top_region, score, level,
top_class, n_regions (the called regions in the event); plus `config`
(that of the top region) when the calls have a `config` column
([`caller_normal()`](https://ljwharbers.github.io/lasco/reference/caller_normal.md)
with `loh_label = "z"` or `gain_rule = "window"`)

## Details

`min_overlap = 1` (the default here, and tumour mode) merges nested
regions only. Normal mode
([`caller_normal()`](https://ljwharbers.github.io/lasco/reference/caller_normal.md))
passes `params$event_min_overlap`
([`caller_defaults()`](https://ljwharbers.github.io/lasco/reference/caller_defaults.md),
0.5): a 50 Mb tile across a centromere that lies mostly in an arm called
with the same state joins the arm's event, while a tile that lies mostly
outside the arm (its signal can be elsewhere) stays an event of its own;
a 20 Mb tile across a 50 Mb tile boundary overlaps each of the two 50 Mb
tiles by exactly half and joins a called one. Calls without coordinates
nest by name only (a call nests in its chromosome's call) and overlap
nothing.
