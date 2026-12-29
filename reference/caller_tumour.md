# Tumour-mode copy-number caller

Full loop:
[`split_votes()`](https://ljwharbers.github.io/lasco/reference/split_votes.md)
(discovery / test halves) -\> clone feature matrix (discovery half,
re-oriented by the all-cell pseudobulk) -\>
[`discover_clones()`](https://ljwharbers.github.io/lasco/reference/discover_clones.md)
-\>
[`merge_clones()`](https://ljwharbers.github.io/lasco/reference/merge_clones.md)
(test half) -\> global EM round -\> within-trunk discovery
([`discover_within()`](https://ljwharbers.github.io/lasco/reference/discover_within.md))
-\>
[`clone_profiles()`](https://ljwharbers.github.io/lasco/reference/clone_profiles.md)
-\>
[`fit_clone_states()`](https://ljwharbers.github.io/lasco/reference/fit_clone_states.md)
-\>
[`segment_clone()`](https://ljwharbers.github.io/lasco/reference/segment_clone.md)
-\> doublet clones -\>
[`assign_cells()`](https://ljwharbers.github.io/lasco/reference/assign_cells.md)
(`em_rounds` hard-EM rounds: the clone states are re-profiled on the
members of the previous round, the singlets with posterior \>=
`member_post`; clones left with fewer than `min_size` members leave the
member set; the assignment's `clone` is every cell's likelihood-best
clone, `confident` = posterior \>= `min_post` and not doublet-like) -\>
[`clean_reference()`](https://ljwharbers.github.io/lasco/reference/clean_reference.md)
-\> optional depth re-pass relative to the clean pool (rejected when it
turns most cells of a clone doublet-like: `opts$repass_max_doublet`,
[`clone_defaults()`](https://ljwharbers.github.io/lasco/reference/clone_defaults.md))
-\> per-cell calls. Each cell inherits its clone's non-neutral segments
(`source = "inherited"`) and is `confirmed` when its own score under the
clone state (depth + allele LLR vs neutral; allele term two-sided, or
one-sided on the clone-oriented votes with `opts$confirm_sided = "one"`)
is above the threshold of the tumour null and above 0
(`score > max(thr, 0)`: a negative null threshold never confirms a row
on which neutral is at least as likely): reference-pool cells x all
pieces + all cells x control pieces, scored as the best of the loss /
gain / CN-LOH / amp states (type-7 `null_q` quantile per stratum, strict
`>`; pooled over strata below `min_null_rows`). `confirmed` means that
the cell is not neutral, in the direction of the clone's state; it does
not mean that this exact state holds in the cell, whose depth can lie a
copy off. `inherited` covers cells without enough evidence and cells
whose data speak against the state.

## Usage

``` r
caller_tumour(
  feat,
  params = caller_defaults(),
  multiplets = NULL,
  control_regions = NULL,
  opts = clone_defaults(),
  verbose = TRUE
)
```

## Arguments

- feat:

  scn_features list

- params:

  [`caller_defaults()`](https://ljwharbers.github.io/lasco/reference/caller_defaults.md)

- multiplets:

  optional multiplet flags in any form of
  [`multiplet_table()`](https://ljwharbers.github.io/lasco/reference/multiplet_table.md)
  (a vector or file of cells, a table with `prob`, or with a logical
  `multiplet` / `clean_singlet` column). Each cell's probability
  (clipped to \[0, 1\]) raises its prior of the mixture (doublet)
  hypotheses of the assignment (capped at `opts$max_mix_prior`); cells
  above `opts$multiplet_prob` (default 0.9) are excluded from discovery
  and the pseudobulks but assigned and flagged (`multiplet` in the
  assignments). When `feat` carries no input null, the cells with prob
  \> 0.5 are also left out of the input null fit
  ([`tumour_null_fit()`](https://ljwharbers.github.io/lasco/reference/tumour_null_fit.md)
  `exclude`), as
  [`call_scn()`](https://ljwharbers.github.io/lasco/reference/call_scn.md)
  does

- control_regions:

  optional user control regions (regions table) replacing the automatic
  ones (of the confirmation null and of the reference cleaning,
  [`clean_reference()`](https://ljwharbers.github.io/lasco/reference/clean_reference.md))

- opts:

  tumour-mode options
  ([`clone_defaults()`](https://ljwharbers.github.io/lasco/reference/clone_defaults.md))

- verbose:

  log progress

## Value

`lasco` (mode tumour) with clones, assignments, segments, profiles,
calls (plus `extra`: intermediate results in `null_fit$clones`). `cells`
is the cells table of `feat` with `input_null`: whether the input null
was fitted on the cell (NA when `feat` carries its own null fit).
`clones` has one row per clone and one row per doublet clone of the
final clone ids (`doublet` TRUE: flagged by an EM round since the clone
ids were last numbered, and dissolved, so it has no segments, profiles
or assigned cells); every clone id in it is unique. Every doublet flag
of the run, with the round, the clone id at that time, the best pair,
its members and its id set (`ids`: `global`, `trunk` or `split`), is in
`null_fit$clones$doublet_log`; `null_fit$clones$doublet_clones` holds
the ids of the `clones` rows. With `ploidy = "fit"`,
`null_fit$clones$baseline_scan` is the baseline scan of the final clone
fit (NULL with a fixed `ploidy`, absent from results of 0.2.2 and
earlier): one row per fitted clone (the ids of `clones`; not N0, which
is not fitted, nor doublet clones) and candidate baseline, with `clone`,
`B`, `ll` (scan log-likelihood), `c` and `a` (depth contrast and
attenuation at the scan's best point), `n_cells`, `n_win` and `c_fit`
(the contrast of the full fit, NA for candidates that were not fitted;
at the clone's `baseline` it is the `c` of `clones`)

## Details

Cells that contradict the clone's state (columns `alt_state`, `alt_llr`
and `contradicted` of the per-cell calls; NA on clone rows): each
per-cell row is also scored under 1:0, 1:1, 2:0, 2:1, 2:2, 3:0 and the
states one copy away from the clone's, with the clone's baseline, depth
contrast and attenuation, each unbalanced state in both orientations
(the votes are oriented by the clone: `1:2` in a 2:1 clone is an excess
of the other homolog). `alt_state` is the best of them other than the
clone's state and `alt_llr` its log-likelihood minus that of the clone's
state (positive: the other state fits better). Without allele votes
(haploid chromosomes, chrX / chrY, regions without votes) the comparison
is by depth only, over states of another total copy number (one per copy
number, the most balanced; `n:0` on a haploid chromosome).
`contradicted` = `alt_llr` above a cut-off: the larger one of the
`null_q` quantile over reference-pool cells moved to the clone's state
(their depth residual on the depth of the state, their minor-haplotype
votes turned at random to its haplotype fraction; per state and depth
stratum) and `opts$contra_min_llr` (5). About 1 in 1,000 cells of the
clone's state or fewer are flagged. NA without a reference pool of
`opts$min_ref` cells. The cut-offs and held-out rates are in
`null_fit$clones$contradiction`; `segments` has the share of the clone's
assigned cells that contradict each segment (`contradicted_share`). No
other column depends on these.

The cells are sorted by name (an order that does not depend on the
locale) before anything is drawn, so the result does not depend on the
order of the cells in `feat` nor on that of the rows of its long, votes
and window tables; the `cells` and `assignments` of the result are in
the order of `feat`, the per-cell rows of `calls` and `events` in that
of the cell names. It does depend on the seed (`params$seed`): the vote
and window halves, the permutations and the folds are random draws, and
small clones and cells between two clones can come out differently with
another one. It also depends on the cells' names, through the sorting.

Input `feat` (the feature step's `scn_features`, or an equivalent list):
`features` (long table), `regions`, `votes`, `atoms`, `cells`
(data.table with `cell`, in vote index order; `n_frag` / `stratum`),
`win` (1 Mb window depth: list(windows, x, e) with windows x cells
matrices, or a long table cell, chrom, start, end, x, e) and `null_fit`
(list with `tpar` =
[`fit_depth_null()`](https://ljwharbers.github.io/lasco/reference/fit_depth_null.md)
table and `rho`; without it, or without its `rho`, the input null is
[`tumour_null_fit()`](https://ljwharbers.github.io/lasco/reference/tumour_null_fit.md)
of the features with `params` and without the cells whose multiplet prob
is above 0.5, as in
[`call_scn()`](https://ljwharbers.github.io/lasco/reference/call_scn.md);
its note, and any caution, is the first run note).
