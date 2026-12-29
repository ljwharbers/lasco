# Single-cell copy-number calls of a sample

Normal tissue (`mode = "normal"`):
[`cell_features()`](https://ljwharbers.github.io/lasco/reference/cell_features.md)
with `celltype` (cell-type matched) depth and the oriented allele
channel -\> optional chromatin embedding
([`scn_embedding()`](https://ljwharbers.github.io/lasco/reference/scn_embedding.md))
for kNN pools -\>
[`caller_normal()`](https://ljwharbers.github.io/lasco/reference/caller_normal.md)
(null cells, Student-t / beta-binomial nulls, fold-cross-validated
budget thresholds, per-cell calls, pooled calls, events). Tumour
(`mode = "tumour"`):
[`cell_features()`](https://ljwharbers.github.io/lasco/reference/cell_features.md)
with `model` depth, automatic phasing and the pseudobulk groups
`groups`, event chromosomes excluded from the null -\> input depth t
null and allelic rho on the null rows of the flagged null cells, else of
the cells without a call on the null rows
([`tumour_null_fit()`](https://ljwharbers.github.io/lasco/reference/tumour_null_fit.md))
-\>
[`caller_tumour()`](https://ljwharbers.github.io/lasco/reference/caller_tumour.md)
(clones, clone segments, cell assignment, per-cell inherited / confirmed
calls).

## Usage

``` r
call_scn(
  dir,
  mode = c("normal", "tumour"),
  cell_meta = NULL,
  cells = NULL,
  sex = NULL,
  events = NULL,
  null_cells = NULL,
  multiplets = NULL,
  control_regions = NULL,
  groups = NULL,
  params = caller_defaults(),
  features = NULL,
  embedding = TRUE,
  verbose = TRUE,
  keep_scores = TRUE,
  null_check = FALSE,
  caller_args = list(),
  phasing = "auto",
  ...
)
```

## Arguments

- dir:

  extraction directory (the bins file `bins_<tag>.h5ad`, by default
  `bins_100kb.h5ad`; fragments.tsv.gz + .tbi, cells_qc.tsv)

- mode:

  "normal" or "tumour"

- cell_meta:

  NULL, a table or a TSV path with `cell` and optional
  `qc_pass, cell_type, flat, fold, group, stratum, n_frag` (passed to
  [`cell_features()`](https://ljwharbers.github.io/lasco/reference/cell_features.md):
  without `cells` only its cells that pass
  [`cell_qc()`](https://ljwharbers.github.io/lasco/reference/cell_qc.md)
  are called, and with a `qc_pass` column only those that also have
  `qc_pass` TRUE; `flat` becomes the features' `null_cell`)

- cells:

  NULL (QC-pass cells) or the cells to call (vector or file; no cell
  QC). The barcodes of `cells`, `cell_meta`, `null_cells`, `multiplets`
  and named `groups` lose a trailing `-1` (as the extractor writes
  them); the run notes give how many of them match the data's cells, and
  a warning says when none does

- sex:

  "female" / "male" (case-insensitive, or "F" / "M"; any other value
  stops; required for real data; NULL uses a `sex` column of
  `cells_qc.tsv` if there is one, as in simulated data; its non-missing
  values must agree)

- events:

  named events: a table `region, chrom, start, end` (0-based half-open),
  [`cli_events()`](https://ljwharbers.github.io/lasco/reference/cli_events.md)
  output or a named vector of region strings
  (`20q_gain = "chr20:28000000-"`; unnamed ones are named after the
  region, see
  [`region_set()`](https://ljwharbers.github.io/lasco/reference/region_set.md));
  scored as `event` regions; in tumour mode their chromosomes are
  excluded from the null rows

- null_cells:

  NULL / "auto" (the features' `null_cell` when informative, else
  selected), "features", "select"
  ([`select_null_cells()`](https://ljwharbers.github.io/lasco/reference/select_null_cells.md)),
  or the null cells themselves (vector or file). Tumour mode: given null
  cells (like `flat` cells of `cell_meta`) are the cells whose null rows
  fit the input depth t null and allelic rho when the features carry no
  `null_fit`; they are not the reference pool (the caller finds and
  cleans the normal clone itself). Without flagged null cells, or with
  "select", the input null is fitted on the cells without a call on the
  null rows that
  [`tumour_null_fit()`](https://ljwharbers.github.io/lasco/reference/tumour_null_fit.md)
  selects (on all cells when no stable set of such cells exists, e.g. a
  sample without normal cells). The run warns when no cell is flagged,
  and says so when the selected cells are more than two thirds of the
  cells: a stable selection does not show that they are copy-number
  neutral (a tumour whose cells share clonal events on the null rows
  passes it too). When none is flagged and the allelic rho of the null,
  of selected or of all cells, is above `params$null_max_rho` (0.1, more
  than normal cells have), the run stops;
  `params$allow_null_share = TRUE` goes on, with the warning. The run
  notes say which null was used. Flagged copy-number-normal cells give
  the better null

- multiplets:

  NULL or multiplet flags
  ([`multiplet_table()`](https://ljwharbers.github.io/lasco/reference/multiplet_table.md)
  forms); normal mode: cells with prob \> 0.5 are never null cells and
  never pooled; tumour mode: cells with prob \> 0.5 are left out of the
  input null fit
  ([`tumour_null_fit()`](https://ljwharbers.github.io/lasco/reference/tumour_null_fit.md)),
  and
  [`caller_tumour()`](https://ljwharbers.github.io/lasco/reference/caller_tumour.md)
  sets aside the cells above its `multiplet_prob` option (default 0.9)
  from clone discovery and the clone pseudobulks (a higher cut: a cell
  set aside there no longer shapes the clone states, while the null fit
  only needs enough clean cells) and uses every cell's prob as its
  doublet prior. The `multiplet` column of the cells table flags the
  cells each mode set aside (tumour mode: above `multiplet_prob`)

- control_regions:

  tumour mode: control regions for the null (regions table)

- groups:

  tumour mode: pseudobulk groups of the block orientation (a column of
  `cell_meta`, a vector named by cell, or one label per cell); ignored
  with a warning in normal mode

- params:

  [`caller_params()`](https://ljwharbers.github.io/lasco/reference/caller_params.md)
  /
  [`caller_defaults()`](https://ljwharbers.github.io/lasco/reference/caller_defaults.md);
  its optional `normal` / `tumour` blocks
  ([`caller_params()`](https://ljwharbers.github.io/lasco/reference/caller_params.md))
  are the default arguments of
  [`caller_normal()`](https://ljwharbers.github.io/lasco/reference/caller_normal.md)
  /
  [`caller_tumour()`](https://ljwharbers.github.io/lasco/reference/caller_tumour.md)
  (`opts`); a partial list is completed with the defaults (keys it lacks
  take their default)

- features:

  NULL (computed) or a precomputed `scn_features` (object or .rds path)
  to skip the feature step; the arguments of the feature step (`sex`,
  `events`, `...`; in tumour mode also `cells`, `groups`, `cell_meta`;
  in normal mode `cell_meta` columns other than `cell_type`) are then
  not used, with a warning

- embedding:

  TRUE (compute
  [`scn_embedding()`](https://ljwharbers.github.io/lasco/reference/scn_embedding.md)
  from `dir`; skipped with a warning when that fails), FALSE, or a cells
  x components matrix with cell row names

- verbose:

  log progress (also of
  [`caller_tumour()`](https://ljwharbers.github.io/lasco/reference/caller_tumour.md))

- keep_scores:

  keep the per cell x region scores in the result (normal mode; large)

- null_check:

  normal mode: also run the selection-free check of the per-cell null
  ([`null_selection_check()`](https://ljwharbers.github.io/lasco/reference/null_selection_check.md);
  about doubles the scoring time), stored as `null_check` and written as
  `null_selection_check.tsv` and, by state and reportable call,
  `null_selection_check_states.tsv`

- caller_args:

  extra arguments for
  [`caller_normal()`](https://ljwharbers.github.io/lasco/reference/caller_normal.md)
  /
  [`caller_tumour()`](https://ljwharbers.github.io/lasco/reference/caller_tumour.md)
  (e.g. `n_draws`, `opts`); they take precedence over `params$normal` /
  `params$tumour` (tumour: `opts` merged key by key). Normal mode: the
  features built here carry the gain window columns of
  `params$win_f_gain` (default 2/3, 3/4, 0.8) whenever the windowed
  allele term is computed (chromosome-scale phasing), and the default
  `gain_rule = "auto"` then applies the window gain rule (with its
  second tier for chromosome gains of the combined score,
  `gain_window_min2`); on block phasing (also with the columns computed
  there by a forced `win_allelic`), or with precomputed features without
  these columns (an earlier version, or `win_f_gain: []`), it falls back
  to the score rule with a run note. With `gain_rule = "window"` and an
  empty `params$win_f_gain` the gain fractions are set to
  `c(2/3, 0.75, 0.8)` (run note). The allelic mask keeps the features'
  own gain columns (none when they have none). Tumour mode does not
  compute the gain columns. The parameters of earlier versions:
  `params$win_f_gain = numeric()` and `loh_label = "score"`,
  `gain_rule = "score"` (yaml: `win_f_gain: []`; `loh_label: "score"`,
  `gain_rule: "score"` in the `normal:` block)

- phasing:

  phasing / block orientation of the allele features
  ([`cell_features()`](https://ljwharbers.github.io/lasco/reference/cell_features.md):
  "auto", "chromosome", "block", "loo" or "mirrored"; both modes;
  ignored with precomputed `features`). Normal mode with `loo` on block
  phasing (read-backed blocks without a population phase) gives a
  warning and a run note: it aligns allelic bias shared by all cells
  (false per-cell events) and cannot show allelic events carried by few
  cells, so chromosome-scale phasing is recommended
  (`lasco hybrid-phase`;
  [`vignette("lasco-phasing")`](https://ljwharbers.github.io/lasco/articles/lasco-phasing.md)
  for its limits). `chromosome` on block phasing (overall, or on a
  chromosome with votes) and, in normal mode, `mirrored` (a diagnostic
  orientation) also give a warning and a run note; so does tumour mode
  on chromosome-scale phasing (read-based blocks, oriented per clone,
  are preferable there)

- ...:

  extra arguments for
  [`cell_features()`](https://ljwharbers.github.io/lasco/reference/cell_features.md)
  (e.g. `centromeres`, `classes`, `qc`)

## Value

`lasco` with `features` (the long table), `feature_info` (path, file
(size and modification time of a features .rds, as in the
`features_file:` run note), cells, phasing, phasing_chrom (the
per-chromosome phasing regimes,
[`phasing_by_chrom()`](https://ljwharbers.github.io/lasco/reference/phasing_by_chrom.md)),
notes; tumour mode with a phase-set cap: `phase_span`, a list of the
span, the value asked for (`requested`: `"auto"` or the number), the
capped chromosomes (`chroms`; NULL = all) and the regime and orientation
before and after the cap, which
[`cell_tracks()`](https://ljwharbers.github.io/lasco/reference/cell_tracks.md)
reads), `scores` (normal, `keep_scores`), `thresholds`, `calls`,
`events`, `pools`, `null_fit`, `false_calls` (normal:
[`null_false_calls()`](https://ljwharbers.github.io/lasco/reference/null_false_calls.md)),
normal mode: `p`, `q`, `null_borrowed` on the per-cell calls and
`null_cell`, `p`, `q`, `null_borrowed` on the events
([`event_fdr()`](https://ljwharbers.github.io/lasco/reference/event_fdr.md);
`q` is descriptive: not a false discovery rate, not a filter) and, after
them, `retained_hap`, `retained_frac`, `retained_votes` (the retained
homolog of the per-cell loss and CN-LOH events on chromosome-scale
phasing,
[`retained_homolog()`](https://ljwharbers.github.io/lasco/reference/retained_homolog.md);
NA elsewhere), `expected_false` (expected false calls / events per class
x state,
[`event_fdr()`](https://ljwharbers.github.io/lasco/reference/event_fdr.md)),
`null_check`
([`null_selection_check()`](https://ljwharbers.github.io/lasco/reference/null_selection_check.md),
with `null_check = TRUE`), `embedding`, clone components (tumour),
`params` (the caller parameters plus the arguments used: `normal` =
every
[`caller_normal()`](https://ljwharbers.github.io/lasco/reference/caller_normal.md)
argument of the run, `tumour` = the full tumour options) and `notes`
(run time, host, inputs, git revision)

## Details

Tumour mode caps the phase sets (`params$phase_span`,
[`caller_defaults()`](https://ljwharbers.github.io/lasco/reference/caller_defaults.md)):
by default (`"auto"`) the phase sets of the chromosomes whose own
phasing regime is chromosome-scale
([`phasing_by_chrom()`](https://ljwharbers.github.io/lasco/reference/phasing_by_chrom.md)
of the features, computed from the votes for features of an earlier
version without it) are cut into 1e5 bp chunks
([`cap_phase_span()`](https://ljwharbers.github.io/lasco/reference/cap_phase_span.md));
block-phased chromosomes keep their phase sets, and a run on
block-phased input is exactly the run without a cap (no run note). A
number caps every chromosome at that span; `"off"`, NULL or `Inf` switch
the cap off. With a cap, the phasing regime, the allele features of the
long table (oriented as
[`cell_features()`](https://ljwharbers.github.io/lasco/reference/cell_features.md)
orients such votes: leave-one-out by the pseudobulk of the run's
`groups` when the capped votes are block-phased, so a hybrid phase is
re-oriented per clone; the windowed allele term only where
[`cell_features()`](https://ljwharbers.github.io/lasco/reference/cell_features.md)
would compute it) and every later step (input null, clone discovery,
merge / split tests, clone profiles and states, assignment, per-cell
confirmation) use the capped phase sets. This applies to computed and
precomputed `features` alike (with precomputed features, `groups` is
used for this re-orientation, and the orientation is the one the
features record, or `auto` when that is what `auto` gives for their
regime); the features object given is not changed and the capped votes
are not stored. The cap is for a chromosome-scale (hybrid) phase in
tumour mode, whose population phase has switch errors that make clone
discovery collapse; see
[`vignette("lasco-phasing")`](https://ljwharbers.github.io/lasco/articles/lasco-phasing.md).
The run notes give the span, the chromosomes (with `"auto"`) and the
regime before and after the cap; normal mode ignores `phase_span` (an
explicit number with a run note).
