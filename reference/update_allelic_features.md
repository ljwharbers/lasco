# Re-aggregate the allele features of a features object without some atoms

Recomputes `nA`, `nB`, `n_hap`, `n_blocks` and `f` of the `allelic_ok`
regions of `features$long` from `features$votes` after dropping the
votes of `exclude_atoms` (an allelic mask,
[`allelic_noisy_tiles()`](https://ljwharbers.github.io/scphasedcn/reference/allelic_noisy_tiles.md)),
with the features' own orientation (`features$phasing["orientation"]`).
The depth columns are untouched. The windowed allele columns
([`window_allelic_features()`](https://ljwharbers.github.io/scphasedcn/reference/window_allelic_features.md)),
when the features have them, are recomputed without the same atoms, with
the gain columns `wag_f<fff>` the features already carry (none when they
carry none, e.g. features built by an earlier version or with
`win_f_gain` empty: `params$win_f_gain` is not used, so a re-aggregation
never adds or drops columns, and the gain rule `"auto"` of
[`caller_normal()`](https://ljwharbers.github.io/scphasedcn/reference/caller_normal.md)
resolves as it would without it). The `wal_f<fff>` columns use the
window rho refitted without the masked atoms; the gain columns keep the
window rho of the features' own unmasked fit
(`features$win_allelic$rho`, or `rho_gain` of an object re-aggregated
before), because `gain_window_min` / `gain_window_min2` of
[`caller_normal()`](https://ljwharbers.github.io/scphasedcn/reference/caller_normal.md)
are absolute LLR cuts on that scale and the mask must not rescale them:
the gain columns of rows without a masked atom are then those of the
unmasked features. Features without a window rho record fall back to the
refitted rho (noted). The object's `win_allelic` then also holds
`rho_gain`.

## Usage

``` r
update_allelic_features(
  features,
  exclude_atoms,
  groups = NULL,
  params = caller_defaults()
)
```

## Arguments

- features:

  `scn_features`
  ([`cell_features()`](https://ljwharbers.github.io/scphasedcn/reference/cell_features.md))
  with `votes` and `atoms`

- exclude_atoms:

  atom ids to leave out

- groups:

  pseudobulk groups of the block orientation (as in
  [`cell_features()`](https://ljwharbers.github.io/scphasedcn/reference/cell_features.md);
  NULL in normal mode)

- params:

  [`caller_defaults()`](https://ljwharbers.github.io/scphasedcn/reference/caller_defaults.md)

## Value

the features object with updated allele columns and a note
