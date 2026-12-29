# The depth of a cell's balanced arms, the centre of the LOH labels (normal mode)

The expected depth of a cell is scaled to the cell's own total, so its
log2 depth ratios are relative to its mean copy number. In a cell that
lost one copy of many chromosomes that mean is near one copy: the losses
lie only a little below 0 and
[`resolve_loh_label()`](https://ljwharbers.github.io/lasco/reference/resolve_loh_label.md)
labels them CN-LOH, while the arms that kept both homologs lie well
above 0 (`-log2(1 - s / 2)` when a share `s` of the genome lost one
copy: 0.1 at 1/8, 0.7 at 3/4).
`caller_normal(loh_label_centre = "balanced")` (the default) labels the
LOH rows of such a cell relative to its balanced arms instead. This
function finds these cells and their centre from the scored rows.

## Usage

``` r
balanced_centre(scores, params = caller_defaults())
```

## Arguments

- scores:

  scored rows
  ([`score_cells()`](https://ljwharbers.github.io/lasco/reference/score_cells.md)):
  `cell`, `class`, `chrom`, `z`, `sd_null`, `n_hap` and the window
  column of `1 - eps`; `sd_class`, `eligible` and `allelic_ok` when
  present

- params:

  [`caller_defaults()`](https://ljwharbers.github.io/lasco/reference/caller_defaults.md)
  (`eps`, `win_min`, `sd_floor`, `shifts`)

## Value

NULL when the scores have no window column of `1 - eps` (e.g.
block-phased input: no re-centring), else a list: `cells` (one row per
cell: `cell`, `n_loh_arms`, `n_balanced_arms`, `offset` (NA with fewer
than 10 balanced arms), `spread`, `status`: `"recentred"`, or why not:
`"few LOH arms"`, `"few balanced arms"`, `"offset"`, `"spread"`) and
`centre` (`cell`, `sd_class`, `offset`, `sd` of the re-centred cells)

## Details

Per cell, over its eligible autosomal arms with the allele channel, with
W the windowed LOH LLR at `1 - eps` (`wal_f980`,
[`window_allelic_features()`](https://ljwharbers.github.io/lasco/reference/window_allelic_features.md)):
an **LOH arm** has W above `win_min` (the bound above which the per-cell
scores use the windowed term); a **balanced arm** has W below 0 (the
votes favour two homologs) and at least 15 votes. The offset is the
median log2 depth ratio of the balanced arms. The labels of a cell are
re-centred when

- it has more than 5 LOH arms: up to 5 lost arms of about 39 move the
  centre by only about 0.1;

- it has at least 10 balanced arms (else there is no offset);

- the offset is plausible, at most 1.5 in size: losses of one copy,
  however many, shift the centre by less than 1 (two copies against
  one), and 1.5 (halfway to a second doubling) leaves room for noise and
  for chromosomes without any copy. A larger one is no copy-number shift
  of the centre (e.g. "balanced" arms that are nearly without reads);

- the balanced arms agree: their spread
  ([`mad()`](https://rdrr.io/r/stats/mad.html)) is at most the loss
  shift (0.98). Otherwise arms with the same number of copies differ by
  more than one copy and give no centre. Other cells keep their total as
  the centre.

For the null cells the two centres agree (nearly all their arms are
balanced) and `sd_null` is the spread of balanced regions, so the
re-centred depth in units of the spread of the cell's balanced regions
is on the scale of the depth null (`tpar`), and `depth_null_bounds()`
applies unchanged. That spread is the
[`mad()`](https://rdrr.io/r/stats/mad.html) over the balanced regions of
the row's `sd_class`; for chromosomes (few balanced ones in such a cell)
and for classes with fewer than 10 balanced regions it is that of the
arms. "Balanced" is an allelic statement: balanced arms are taken to
have two copies, so in a genome-doubled nucleus (2:2) the labels are
relative to four copies.
