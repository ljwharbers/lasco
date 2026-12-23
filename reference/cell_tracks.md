# Single-cell depth and B-allele fraction tracks

Builds, for a set of cells, the data behind
[`plot_cell_tracks()`](https://ljwharbers.github.io/lasco/reference/plot_cell_tracks.md):

- `depth`: per cell and window the log2 ratio
  `log2((x + 0.5) / (e + 0.5))` of the features' 1 Mb windows, of `agg`
  windows and of the further window sizes of `bins`, if any (`size`
  tells them apart; the plots draw one size per figure, see
  [`plot_cell_tracks()`](https://ljwharbers.github.io/lasco/reference/plot_cell_tracks.md)).
  As in
  [`clone_profiles()`](https://ljwharbers.github.io/lasco/reference/clone_profiles.md),
  relative to the reference pool when it has at least `min_ref` cells
  and centred on the cell's autosomal median, so the track is on the
  scale of the clone segments. The copy-number baseline (`base`, the
  copy number at log2 0) follows the caller's expected depth. Tumour
  mode: the chromosome's ploidy with a reference pool, else 2 whatever
  the features' depth method (as
  [`caller_tumour()`](https://ljwharbers.github.io/lasco/reference/caller_tumour.md)
  scores the cells: without a pool a male chrX sits at log2 -1). Normal
  mode: the chromosome's ploidy when the depth is relative to other
  cells of the sample (a reference pool, or the features' `celltype` /
  `loo` depth), else 2 (`model` depth); without a depth method in the
  features' notes, the ploidy. When the result's `clones` has a
  `baseline` column (the clone's ploidy baseline B, with absolute
  copy-number states), `base` is scaled by B / 2 for the cell's clone
  (NA or no column: 2, i.e. unchanged).

- `baf`: per cell and window the oriented haplotype-A fraction
  `nA / (nA + nB)` of the cell's molecule votes, in `agg` windows and in
  the windows of every size of `bins` above `agg`, if any (`size`; each
  size oriented on its own windows). Phase blocks are oriented with
  [`orient_blocks()`](https://ljwharbers.github.io/lasco/reference/orient_blocks.md)
  (ties dropped) by a leave-one-out pseudobulk: of the cell's clone
  (`orient = "clone"`, the confirmation's orientation) or of all cells
  (`"pseudobulk"`); `"none"` keeps the phased haplotypes as they are
  (meaningful with chromosome-wide phasing). `"auto"`: `"clone"` in
  tumour mode, `"none"` in normal mode with chromosome-wide phasing,
  else `"pseudobulk"`. With a phase-set cap (`phase_span`: by default
  the one the tumour-mode run applied, `feature_info$phase_span` of the
  result, on the chromosomes it capped) the phase sets of the votes are
  first cut into chunks of that length
  ([`cap_phase_span()`](https://ljwharbers.github.io/lasco/reference/cap_phase_span.md))
  for the `clone` / `pseudobulk` orientation, as the caller oriented
  them; `"none"` is not affected.

- `fit`: the fitted segments of each cell. Tumour mode: the segments of
  the cell's clone, with `source` `confirmed` (a reportable call with
  `source` confirmed: one of the cell's events in the result's
  `events`), `inherited` (a reportable call with `source` inherited: the
  clone's segment carried to the cell without its own confirmation), or
  `clone` (neutral, or a clone segment without a reportable call in the
  cell). Normal mode: the cell's events (nominal states of their labels:
  loss 1:0, cnloh 2:0, gain 2:1, gain_as 3:0, amp 3:1, del 0:0; on a
  haploid chromosome loss 0:0, gain 2:0, amp 3:0; a gain event with
  `config` 3:0,
  [`caller_normal()`](https://ljwharbers.github.io/lasco/reference/caller_normal.md)
  with `loh_label = "z"` or the window gain rule, as gain_as; other gain
  configurations, e.g. 2:1, 3:1 or 4:1 of a window gain, as an ordinary
  gain) on a neutral baseline; events without coordinates take those of
  their `top_region`, else the whole chromosome. Expected log2
  `c * log2(max(cn, 0.2) / base)` (`c` the clone's depth contrast, 1 in
  normal mode or when the result has none) and expected major fraction
  `0.5 + a * (f - 0.5)` (`a` the clone's orientation attenuation,
  likewise 1); `contrast` is that `c` and `baseline` the clone's ploidy
  baseline B (2 without one). Haploid chromosomes are the chrX / chrY
  rows with `allelic_ok` FALSE in the result's regions; a result without
  that column is treated as diploid throughout.

- `meta`: one row per cell (clone, posterior, assigned, n_frag, number
  of confirmed / inherited segments).

- `genome`: chromosome offsets for a concatenated genome axis.

## Usage

``` r
cell_tracks(
  features,
  result,
  cells = NULL,
  agg = 5e+06,
  orient = c("auto", "clone", "pseudobulk", "none"),
  min_ref = 30,
  phase_span = NULL,
  bins = numeric()
)
```

## Arguments

- features:

  features object
  ([`cell_features()`](https://ljwharbers.github.io/lasco/reference/cell_features.md))
  with `win`, `votes` and `atoms`

- result:

  caller result
  ([`call_scn()`](https://ljwharbers.github.io/lasco/reference/call_scn.md)
  or
  [`read_lasco()`](https://ljwharbers.github.io/lasco/reference/read_lasco.md))

- cells:

  cells to return (default: the result's cells that are in the features)

- agg:

  size of the aggregated windows (bp; depth points and BAF)

- orient:

  phase-block orientation of the BAF (see Details)

- min_ref:

  minimal reference pool size to reference the depth to the pool

- phase_span:

  phase-set cap of the oriented BAF (bp): NULL = the span the result's
  run applied, on the chromosomes it applied it to (none for a result
  without one), a number overrides it on every chromosome, `Inf` = no
  cap

- bins:

  further window sizes of the depth and BAF (bp, each at least 1e6;
  default none): the plots pick one of the sizes per cell (see
  [`plot_cell_tracks()`](https://ljwharbers.github.io/lasco/reference/plot_cell_tracks.md)),
  e.g. `c(1e6, 5e6, 1e7)` for 10 Mb windows of shallow cells

## Value

list of data.tables `depth` (cell, chrom, start, end, size, log2), `baf`
(cell, chrom, start, end, nA, n_hap, baf, se, size), `fit` (cell, clone,
chrom, start, end, state, cn, label, source, ploidy, base, log2_exp,
f_exp, contrast, baseline), `meta` and `genome`; attributes `orient`,
`mode`, `agg`, `bins` and `cn_max`, and `phase_span` when the BAF used a
cap

## Details

Attribute `cn_max`: the upper end of the copy-number axis of
[`plot_cell_tracks()`](https://ljwharbers.github.io/lasco/reference/plot_cell_tracks.md),
the highest called total copy number of the result (its clone segments
in tumour mode, the nominal states of its events in normal mode; all of
them, not only those of `cells`), at least 4 and at most 8.

With the default `bins` the tables are those of earlier versions (depth
at 1 Mb and `agg`, BAF at `agg`), plus the `size` column of `baf` and
the `contrast` and `baseline` columns of `fit`.
`bins = c(1e6, 5e6, 1e7)` (as the command-line script asks for) adds the
10 Mb windows, which
[`plot_cell_tracks()`](https://ljwharbers.github.io/lasco/reference/plot_cell_tracks.md)
draws for shallow cells.
