# Write a caller result to a directory

Flat tables: `cells.tsv` (cell, qc, stratum, fold, null_cell, n_calls,
n_events, clone / posterior / doublet_like / ref_pool when present;
tumour mode also `input_null`, the cells the input null was fitted on;
normal mode also depth_noise and noisy_depth,
[`cell_depth_noise()`](https://ljwharbers.github.io/lasco/reference/cell_depth_noise.md)),
`calls.tsv` (cell- and clone-level calls: called rows in normal mode,
all inherited / confirmed rows in tumour mode), `pooled_calls.tsv`
(called pool rows), `events.tsv`, `thresholds.tsv`, `null_fit.tsv`
(depth t rows + rho; normal mode with the windowed allele term also
`allelic_rho_window`; tumour mode also `reference_thr`, the threshold of
[`clean_reference()`](https://ljwharbers.github.io/lasco/reference/clean_reference.md),
and the confirmation null: `depth_t_confirm` rows, always the input
depth t, and `allelic_rho_confirm`, refitted on the reference pool with
`ref_null = "rho"` and at least `min_ref` pool cells, else the input
rho), `false_calls.tsv` + `false_events.tsv` + `expected_false.tsv`
(normal mode;
[`event_fdr()`](https://ljwharbers.github.io/lasco/reference/event_fdr.md)),
`null_selection_check.tsv` and `null_selection_check_states.tsv` (normal
mode with `call_scn(null_check = TRUE)`), tumour mode: `clones.tsv`,
`assignments.tsv`, `clone_segments.tsv`, `clone_profiles.tsv.gz`,
`reference_pool.txt`; `regions.tsv`; `result.rds` (the object without
scores and features), `params.yaml` (normal mode with
`gain_rule: "auto"`: a comment on that line names the rule it resolved
to, `null_fit$resolved_gain_rule`), `summary.tsv`
([`lasco_summary()`](https://ljwharbers.github.io/lasco/reference/lasco_summary.md))
and `NOTES.md`. Optional: `scores.tsv.gz`, `features.tsv.gz`,
`session_info.txt`. The new files are first written into a temporary
directory inside `out`; when all of them are written, the files of a
previous result in `out` (the names above) are removed and the new ones
moved in, so a failure part-way leaves the previous result as it was and
a re-run never leaves stale tables behind (e.g. `clones.tsv` of a tumour
run, `scores.tsv.gz` of a run with `write_scores`); other files in `out`
are left alone. An object without scores (or features), e.g. one read
back with
[`read_lasco()`](https://ljwharbers.github.io/lasco/reference/read_lasco.md),
leaves an existing `scores.tsv.gz` (`features.tsv.gz`) in place: it
cannot write them again. With `session_info = TRUE` also
`session_info.txt`: the package version and revision and
[`utils::sessionInfo()`](https://rdrr.io/r/utils/sessionInfo.html) (R
version, platform, attached and loaded package versions); the
command-line script writes it.

## Usage

``` r
write_lasco(
  obj,
  out,
  write_scores = FALSE,
  write_features = FALSE,
  session_info = FALSE
)
```

## Arguments

- obj:

  `lasco` from
  [`call_scn()`](https://ljwharbers.github.io/lasco/reference/call_scn.md)

- out:

  output directory (created)

- write_scores:

  also write the per cell x region scores

- write_features:

  also write the features long table

- session_info:

  also write `session_info.txt`

## Value

named character vector of the written paths, invisibly
