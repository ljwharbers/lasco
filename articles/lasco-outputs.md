# Output files and columns

[`call_scn()`](https://ljwharbers.github.io/lasco/reference/call_scn.md)
returns a `lasco` object; `write_lasco(res, out)` writes it as flat
tables (the command line does both). `read_lasco(out)` reads a written
run back. The rules behind the columns are in
[`vignette("lasco-calling-details")`](https://ljwharbers.github.io/lasco/articles/lasco-calling-details.md).

## Files

| file | content |
|----|----|
| `cells.tsv` | one row per called cell; see [Cells](#cells) |
| `calls.tsv` | per cell x region calls (normal mode: the called rows; tumour mode: every clone row and every per-cell inherited / confirmed row); see [Calls](#calls) |
| `pooled_calls.tsv` | normal mode: called rows of the cell pools; a screen, see [Reading the results](#reading-the-results). Named `event` regions only with `pool_events` (off by default: experimental, not calibrated per event) |
| `events.tsv` | a cell’s nested (normal mode also overlapping) called regions of one state merged into events; see [Events](#events) |
| `thresholds.tsv` | the null thresholds per score, region class and depth stratum |
| `regions.tsv` | the regions scored (arms, chromosomes, 5-50 Mb tiles, events; tumour mode also clone pieces) |
| `null_fit.tsv` | the depth null and the allelic overdispersion `rho` |
| `false_calls.tsv`, `false_events.tsv` | normal mode: the realised false-call rate on the null cells |
| `expected_false.tsv` | normal mode: expected false calls and events per class x state ([`event_fdr()`](https://ljwharbers.github.io/lasco/reference/event_fdr.md); lower bounds) |
| `null_selection_check.tsv` | normal mode with `call_scn(null_check = TRUE)` / `--null-check`: the selection-free check of the per-cell null ([`null_selection_check()`](https://ljwharbers.github.io/lasco/reference/null_selection_check.md)) |
| `null_selection_check_states.tsv` | with it: the same check by state and by reportable call |
| `clones.tsv`, `assignments.tsv`, `clone_segments.tsv`, `clone_profiles.tsv.gz`, `reference_pool.txt` | tumour mode: clones, per-cell assignment, clone copy-number segments, clone window profiles, the normal reference cells |
| `summary.tsv` | headline numbers ([`lasco_summary()`](https://ljwharbers.github.io/lasco/reference/lasco_summary.md)), one per row: `section` (`cells`, `calls`, `false_calls`, `false_events`, `events`, `null_check`, `clones`), `item`, `value`, `n` (the denominator or count of `value`; for `calls` rows the reportable ones among the called rows) and `note` |
| `params.yaml` | every parameter of the run; reads back with `caller_params("params.yaml")` |
| `session_info.txt` | runs of the command-line script (`write_lasco(session_info = TRUE)`): package version and revision, R version, platform and the versions of the attached and loaded packages ([`sessionInfo()`](https://rdrr.io/r/utils/sessionInfo.html)); the script also records its command line in the run notes |
| `NOTES.md` | the run notes (inputs, steps, run time, package version) |
| `result.rds` | the object without the large `scores` / `features` tables |
| `scores.tsv.gz`, `features.tsv.gz` | optional (`write_scores`, `write_features`; large) |
| `cdna_support.tsv` | tumour mode with `call_scn.R --cdna`: cDNA allelic support of the clone events ([`cdna_support()`](https://ljwharbers.github.io/lasco/reference/cdna_support.md)); see [cDNA support](#cdna-support-tumour-mode-opt-in) |

## Cells

`cells.tsv`, one row per called cell:

| column | meaning |
|----|----|
| `qc` | the cell passes [`cell_qc()`](https://ljwharbers.github.io/lasco/reference/cell_qc.md) (with `cells` given, the cells are called without QC, so `qc` can be FALSE) |
| `n_frag`, `stratum` | clean fragments (`n_clean`, else `n_pass`, else `n_frag` of the cell QC table, or `n_frag` of `cell_meta`) and the depth stratum they give (`<20k`, `20-50k`, `>=50k`) |
| `cell_type` | the cell type (`cell_meta`, or the cell table of the extraction) |
| `fold` | normal mode: the cell’s cross-validation fold: the `fold` column of `cell_meta` when it has one for every cell, else assigned (1 to `n_folds`, 4 by default). Its rows are thresholded with the thresholds of that `fold` in `thresholds.tsv`, trained on the null rows of the other folds. Tumour mode: the `cell_meta` fold (NA without one) |
| `null_cell` | normal mode: a null cell (selected, or given with `null_cells`): its null rows train the thresholds. Tumour mode: one of the given `null_cells`, else flagged `flat` in `cell_meta` |
| `input_null` | tumour mode (last column): the input null (depth t, allelic rho) was fitted on this cell: the flagged null cells, else the selected ones, else every cell with null rows ([how](https://ljwharbers.github.io/lasco/articles/lasco-calling-details.html#depth-reference-and-null-of-tumour-mode)). NA when the features brought their own null fit. Their number is `input_null_cells` in `summary.tsv` |
| `n_calls`, `n_events` | the cell’s reportable called cell-level rows and its cell-level events |
| `multiplet` | normal mode always; tumour mode when `multiplets` are given: the cells above its `multiplet_prob` |
| `depth_noise` | normal mode: the cell’s arm-level depth noise, its `sd_null` of the arm class (1.4826 x the MAD of its log2 depth ratios over its autosomal null arms; robust to a few real events). High values mark damaged or unevenly sampled nuclei, in which losses get small z (and are labelled CN-LOH) and whole-chromosome calls are less reliable; a cell with many allelic calls but even depth has a low value ([`?cell_depth_noise`](https://ljwharbers.github.io/lasco/reference/cell_depth_noise.md)) |
| `noisy_depth` | normal mode: `log(depth_noise)` above the median + 3 MADs of the log over the cells of the same depth stratum (`depth_noise_k`; a stratum with fewer than `depth_noise_min_cells`, 30, cells is compared with the whole run; NA in a run with fewer such cells). A flag only: the cell keeps its calls |
| `depth_offset`, `label_recentred` | normal mode with `loh_label: "z"`, `loh_label_centre: "balanced"` (the defaults) and the windowed allele term: the median log2 depth ratio of the cell’s balanced arms, i.e. their depth relative to the cell’s mean (NA with fewer than 10 balanced arms), and whether the LOH labels of the cell are relative to it ([Cells with many LOH regions](https://ljwharbers.github.io/lasco/articles/lasco-calling-details.html#cells-with-many-loh-regions)) |
| `clone`, `posterior`, `doublet_like`, `ref_pool`, `assigned` | tumour mode: as in `assignments.tsv` ([Clone tables](#clone-tables-tumour-mode)) |
| `group` | tumour mode: the `group` column of `cell_meta` (NA without one) |
| `flat` | tumour mode: the `flat` column of `cell_meta` (with `null_cells` given: whether the cell is one of them); NA without `cell_meta` |

## Calls

| column | meaning |
|----|----|
| `cell` | the cell (normal mode pools: the pool id; tumour mode clone rows: the clone) |
| `region`, `class`, `chrom`, `start`, `end` | the region (0-based, half-open) and its class: `arm`, `chrom`, `5Mb` … `50Mb`, `event` |
| `state` | `loss` (1:0), `gain` (2:1), `cnloh` (2:0, copy-neutral LOH), `gain_as`, `amp`, `del`, `neutral`, or a clone state label |
| `score`, `thr` | the region score (a log-likelihood ratio against neutral; pool rows: by default the leave-one-out robust score `s_rob` standardised per region, [`?call_pools`](https://ljwharbers.github.io/lasco/reference/call_pools.md)) and its null threshold (`thr` is the null quantile itself; tumour clone rows: the segment LLR and `min_llr`) |
| `called` | `score > max(thr, 0)`: a call needs both the threshold and a positive score, so a negative null threshold (possible in classes with many allele votes) never calls a row on which neutral is at least as likely (per-cell rows: a pool row’s `score` is standardised, so its sign does not compare it with neutral; `s_comb_llr` does). A window gain is called by the [window gain rule](https://ljwharbers.github.io/lasco/articles/lasco-calling-details.html#window-gain-rule-normal-mode) and need not exceed `thr` |
| `level` | `cell`, `pool` or `clone` |
| `source` | `cell` (the row’s own evidence: a cell, pool or clone), `inherited` (tumour mode: from its clone; the cell has too little evidence, or evidence against it) or `confirmed` (tumour mode: the cell’s own evidence says that it is not neutral, in the direction of the clone’s state; not that this exact state holds in the cell, see `contradicted`) |
| `reportable` | the call survives the nesting rules (e.g. a chromosome gain is not reported inside a stronger nested arm loss) |
| `alt_state`, `alt_llr` | tumour mode, per-cell rows (NA on clone rows): the state other than the clone’s that fits the cell best on the segment, and its log-likelihood minus that of the clone’s state (positive: it fits better). Written with the clone’s major haplotype first: `1:2` in a clone of `2:1` is an excess of the other homolog; in a balanced clone the order means nothing. By depth only where there are no allele votes, e.g. on a haploid chromosome |
| `contradicted` | tumour mode, per-cell rows: the cell’s data contradict the clone’s state: `alt_llr` is above its cut-off, which about 1 in 1,000 cells of the clone’s state or fewer exceed. Independent of `source`: a `confirmed` row can be contradicted. NA on clone rows and in runs without a reference pool ([Cells that contradict their clone](https://ljwharbers.github.io/lasco/articles/lasco-calling-details.html#cells-that-contradict-their-clone-tumour-mode)) |
| `resolved` | normal mode, per cell: why a rule changed the row (NA = unchanged); values below |
| `gate_z`, `gate_thr` | normal mode with `gain_gate: "z"` or the window gain rule: the depth z of a gated gain and its bound; a gain has depth support when `gate_z > gate_thr` ([rule](https://ljwharbers.github.io/lasco/articles/lasco-calling-details.html#the-score-rule-and-the-gain-depth-gate)) |
| `wg`, `wg_f` | normal mode with the window gain rule: on the rows in its scope, the windowed gain LLR (the largest over the gain fractions) and the fraction that gives it; NA on other rows, absent under the score rule ([rule](https://ljwharbers.github.io/lasco/articles/lasco-calling-details.html#first-tier-depth-and-windowed-gain-llr)) |
| `label_z_dn`, `label_z_up` | normal mode with `loh_label: "z"` (the default): on the called per-cell loss / CN-LOH rows with allele votes, the depth bounds of their label on the scale of `z` ([LOH labels](https://ljwharbers.github.io/lasco/articles/lasco-calling-details.html#loh-labels-normal-mode)); NA on other rows, absent with `loh_label: "score"` |
| `config` | normal mode with `loh_label: "z"` (the default) or the window gain rule: the nominal copy-number configuration of the label of a called per-cell row; values below |
| `z`, `f`, `n_hap` | normal mode, cell rows: depth z, major-haplotype fraction and molecule votes of the cell in the region |
| `stratum`, `fold` | normal mode, cell rows: the cell’s depth stratum (clean fragments; `<20k`, `20-50k`, `>=50k`) and cross-validation fold, which select the row’s threshold ([Cells](#cells)) |
| `f_state` | normal mode with the `normal_att` state set (`states_normal: "normal_att"`, or `"auto"` on chromosome-scale phasing), cell rows: the major-haplotype fraction of the best-fitting allelic row of the called state (the windowed term substituted where the scores use it); NA on neutral and depth-only rows |
| `n` | pool rows: the pool’s cells with an eligible row in the region |
| `s_comb`, `s_loo` | pool rows: the pooled best combined LLR and (with `pool_loo`, the default) the pooled LLR of the called state without the cell that contributes most to it. With `pool_standardize` (the default) both are standardised per region by the median and MAD (times a tail factor with `pool_tail_q`) of the best LLR of the region’s null pools ([`?pool_scale`](https://ljwharbers.github.io/lasco/reference/pool_scale.md)). `score` is `s_rob = min(s_comb, s_loo)` with `pool_loo`, else `s_comb` |
| `s_comb_llr` | pool rows with `pool_standardize`: the unstandardised best combined LLR |
| `p`, `q`, `null_borrowed` | normal mode, tested per-cell rows: the empirical p-value against the null rows, the row-level Benjamini-Hochberg q-value (descriptive: not a false discovery rate, not a filter) and whether the row’s chromosome (chrX) or class has no null rows of its own ([False-event load](https://ljwharbers.github.io/lasco/articles/lasco-calling-details.html#false-event-load-normal-mode)); NA on other rows |
| `confident` | tumour mode: the cell’s clone assignment is confident |

`calls.tsv` and `pooled_calls.tsv` share one set of columns: the
per-cell columns are NA on pool rows and the pool columns (`n`,
`s_comb`, `s_loo`, `s_comb_llr`) NA on cell rows.

Values of `resolved`, appended with `;` when a row gets more than one:

- from the nesting rule
  ([`resolve_nested()`](https://ljwharbers.github.io/lasco/reference/resolve_nested.md)):
  `no_depth` (a chromosome / event gain without depth support),
  `nested <region> <state>` (a gain explained by a stronger nested loss
  / CN-LOH), `replaces <region> gain` (the nested call made reportable
  in its place);
- with `loh_label: "z"` (the default): `label <old> > <new>` (an LOH row
  relabelled by depth) and `label <old> > <new> (nested in <region>)` (a
  label taken from a larger LOH row of the cell; see [LOH
  labels](https://ljwharbers.github.io/lasco/articles/lasco-calling-details.html#loh-labels-normal-mode));
- with the window gain rule: `window gain` (`window gain (was <state>)`
  when the row was called as another state),
  `score gain, window support` (a chromosome gain of the combined score
  confirmed by the rule’s second tier), `no window gain` (a called gain
  that neither tier confirms: not reportable) and `extent <arm>` (a
  chromosome window gain, or a tile across the arm boundary, reported at
  an arm’s extent: not reportable) and
  `second-tier gain of <chromosome> at this arm` (the arm that reports a
  second-tier chromosome gain, `gain_at_arm`); see [Window gain
  rule](https://ljwharbers.github.io/lasco/articles/lasco-calling-details.html#window-gain-rule-normal-mode).

Values of `config`: `1:0` loss, `2:0` cnloh, `3:0` a gain relabelled
from an LOH row or a window gain with complete LOH, `2:1` / `3:1` /
`4:1` a window gain by its best gain fraction (2/3, 3/4, 0.8), `2:1` /
`3:1` (the gain row with the better allelic fit) another gain. NA on
uncalled rows, pools and depth-only regions (male chrX / chrY). Absent
with `loh_label: "score"` under the score gain rule.

## Events

`events.tsv` merges the reportable called regions of a cell (pool,
clone) and one `state` on a chromosome into events: a region nested in a
larger called region joins it; in normal mode so does a region that
overlaps a larger called region by at least half of its own length
(`event_min_overlap`,
[`caller_defaults()`](https://ljwharbers.github.io/lasco/reference/caller_defaults.md);
1 gives the nested-only rule of earlier versions, which tumour mode
keeps), e.g. a 50 Mb tile across the centromere that lies mostly in an
arm called with the same state. The event keeps the extent of its
largest region, never the union, and a region that overlaps a larger one
by less than half stays an event of its own
([`consolidate_calls()`](https://ljwharbers.github.io/lasco/reference/consolidate_calls.md)).
One row per event: `cell`, `chrom`, `start`, `end`, `state`,
`top_region` (the event’s largest called region, ties to the higher
score; it gives `start` and `end`), `score` (the score of the top
region), `level`, `top_class` (the class of the top region) and
`n_regions` (the called regions merged). Normal mode adds:

| column | meaning |
|----|----|
| `config` | the `config` of the event’s top region |
| `p`, `q`, `null_borrowed` | those of the event’s top region; `q` is descriptive, not a false discovery rate ([Two limits of q](https://ljwharbers.github.io/lasco/articles/lasco-calling-details.html#two-limits-of-q)) |
| `null_cell` | the event is in a selected null cell |
| `retained_hap` | per-cell loss and CN-LOH events on chromosome-scale phasing: the retained homolog, `A` or `B` in the haplotype labels of the phasing input (A the first allele of the phased genotype, `GT` `a|b`, of the VCF the extraction read; B the second), i.e. the haplotype with more votes in the top region; NA for gains, pools, block-phased input (orientation by a pseudobulk, or votes of the event in several phase sets: the largest holds less than 90 %) and when the fraction is not decisive (two-sided beta-binomial p of a balanced fraction, with the run’s rho, not below `retained_p`, 0.01). Phase switches of the input are not corrected (see below) |
| `retained_frac`, `retained_votes` | the fraction of the top region’s votes on the haplotype with more votes, and the votes; given for the per-cell loss and CN-LOH events on chromosome-scale phasing also when `retained_hap` is NA for want of a decisive fraction |

`retained_hap` is comparable between cells for one region, not along a
chromosome. A chromosome-scale phase can still have switch errors, at
the same positions in every cell because all cells share the phasing
input; beyond such a position A and B stand for the other homolog. Two
cells that keep the same homolog get the same label when their top
regions are the same, but can get different labels when their regions
lie on different sides of a switch, or cover it to a different extent
(an arm against a tile of it). A switch inside the region also pulls
`retained_frac` towards 0.5 for every cell and can leave the event
without a label (a switch between the arms sets the two arms of a
whole-chromosome event against each other, so its label can be missing
where the arm’s fraction is clear). lasco does not detect or correct
switches: before comparing events of different extent, orient the votes
at the switches the cells share.

## Regions and features

`regions.tsv` holds one row per scored region:

| column | meaning |
|----|----|
| `region`, `class`, `chrom`, `start`, `end` | the region and its class |
| `sd_class` | the class whose null regions give the cell’s null SD |
| `n_bins`, `n_use`, `eligible` | all / usable 100 kb bins inside, and whether the region is eligible ([`?region_set`](https://ljwharbers.github.io/lasco/reference/region_set.md)) |
| `null_region` | autosomal arm, chromosome and tile regions that give null rows |
| `allelic_ok` | FALSE on a male’s chrX / chrY, which are depth-only |
| `ploidy` | only with the one-copy model (normal mode, male samples: the default `params$haploid_model = "auto"`, or `TRUE`): 1 on chrX / chrY, 2 elsewhere ([One-copy model](https://ljwharbers.github.io/lasco/articles/lasco-calling-details.html#one-copy-model-of-male-sex-chromosomes-normal-mode)) |

The features table (`features.tsv.gz`) repeats these per cell, with the
cell’s `stratum`, `n_frag`, `cell_type` and the feature step’s `group`,
`fold` and `null_cell` (the `cell_meta` columns `group`, `fold` and
`flat`; NA without them; the folds the caller assigned and its null
cells are in the scores), and:

| column | meaning |
|----|----|
| `x`, `e` | observed and expected fragments of the region’s usable bins |
| `log2ratio` | `log2((x + 0.5) / (e + 0.5))` |
| `sd_null` | the cell’s null SD: 1.4826 x MAD of its `log2ratio` over the null regions of the row’s `sd_class` |
| `z` | depth z: `log2ratio / max(sd_null, sd_floor)` |
| `nA`, `nB`, `n_hap` | molecule votes of haplotypes A and B after the phase blocks are oriented, and their sum |
| `n_blocks` | phase blocks with votes in the region |
| `f` | `nA / n_hap` (mirrored orientation: the best fraction of a grid, with `nA` / `nB` the block-wise majority / minority votes) |
| `orient` | the block orientation: `anchored` (chromosome-scale phase sets), `pseudobulk` / `clone` (each block oriented by the other cells, without / with `groups`), `none` (mirrored, and depth-only rows) |

With chromosome-scale (hybrid) phasing the table also has the windowed
allele term on the autosomal regions that have allele votes ([Windowed
allele
term](https://ljwharbers.github.io/lasco/articles/lasco-calling-details.html#windowed-allele-term-normal-mode)):

| column | meaning |
|----|----|
| `wal_f980` | windowed LLR of near-complete LOH (f = 0.98) against 1:1, summed over the cell’s 1 Mb window x phase-set units in the region. Large positive values are LOH; a balanced region is strongly negative; 0 = no unit with two or more votes |
| `n_win` | units with at least two votes |
| `wag_f667`, `wag_f750`, `wag_f800` | with `win_f_gain` (the default; none with `win_f_gain: []`), for the window gain rule: the same windowed LLR at the gain fractions 2/3, 3/4 and 0.8, from the same units, overdispersion and masked windows; the scores and the null-cell guard do not use them |

The windowed columns are NA on chrX (female X-inactivation; `win_chrx`)
and on depth-only regions, and absent with block-only phasing.

`scores.tsv.gz` (normal mode; tumour mode has no scores table) holds the
same columns, with the caller’s `fold` and `null_cell`
([Cells](#cells)), plus the scores
([`?score_cells`](https://ljwharbers.github.io/lasco/reference/score_cells.md)):

| column | meaning |
|----|----|
| `is_null` | a null row: a null cell’s eligible null region on the null chromosomes (autosomes) |
| `dl_<state>`, `al_<state>`, `cl_<state>` | per non-neutral state: the depth LLR, the allelic LLR (the best of the state’s allelic rows) and their sum against neutral; `-Inf` for a state excluded on the row (e.g. `cnloh` on depth-only rows) |
| `s_comb`, `state_comb` | the best combined LLR and its state |
| `s_depth`, `state_depth` | the absolute depth z and its sign (`loss`, `gain`) |
| `s_allelic`, `state_allelic` | the best allelic LLR and its allelic class (states with the same allelic rows share one, e.g. `loss_or_cnloh`) |
| `ar_<state>_<i>` | the oriented allelic LLR of each allelic row of the state set (the pooled scores sum them) |
| `thr_<score>`, `call_<score>` | for `s_depth`, `s_allelic` and `s_comb`: the row’s null threshold (that of its `fold`) and `score > max(thr, 0)` |
| `wg`, `wg_f`, `window_gain` | with the window gain rule: `wg`, `wg_f` as in [Calls](#calls) and the rule’s verdict (either tier); NA out of its scope |
| `f_state` | as in [Calls](#calls) |
| `sexgrp`, `z_scale` | with the one-copy model: the row’s chromosome group (`A`, `X`, `Y`) and, on the one-copy rows, the factor that widens their depth null ([`?haploid_z_scale`](https://ljwharbers.github.io/lasco/reference/haploid_z_scale.md); NA on other rows) |
| `hstratum` | with `calib: "votes"`: the row’s vote stratum (below) |

## Thresholds and the null

`thresholds.tsv`: one row per score (`score`), region class, depth
stratum and cross-validation fold (`fold`; 0 = trained on all null
rows), with the quantile level `q` (`null_q`), the threshold `thr`, the
number of null rows `n_null` (pooled thresholds: null pool-regions) and
`pooled_fallback` (a group with too few null rows took the threshold of
a coarser group, e.g. its class pooled over strata). Normal mode:
`level` (`cell`, `pool_type`, `pool_knn`); tumour mode: `hyp` (the clone
hypothesis, with `confirm_null: "matched"`, the default). Named `event`
regions have no null rows of their own and use the thresholds of their
`sd_class` (column `borrowed_from`, present when a run has events; the
pooled ones only with `pool_events`). For a male, `sexgrp` (`A`, `X`,
`Y`) keys the pooled thresholds of the sex chromosomes (`pool_sex_thr`,
the default) and, with the one-copy model, the per-cell ones, whose
source `null_source` gives ([One-copy
model](https://ljwharbers.github.io/lasco/articles/lasco-calling-details.html#one-copy-model-of-male-sex-chromosomes-normal-mode)).
With the opt-in `calib: "votes"`, `hstratum` keys the per-cell
thresholds also on the vote stratum of a row: `h1`, `h2`, … (bins of
`n_hap` at quantiles of the null rows of its class x stratum,
[`?vote_bins`](https://ljwharbers.github.io/lasco/reference/vote_bins.md)),
`none` (no votes) or `all` (a class x stratum without bins); a group
with too few null rows falls back to its class x stratum, then to its
class.

`null_fit.tsv`: the depth null (Student-t per class x stratum, `kind`
`depth_t`: location `t_m`, scale `t_s` and degrees of freedom `t_df` of
the null depth z, fitted on `n` null rows; `n` = 0 for a class x stratum
without null rows, e.g. named events, which takes the fit of its
`sd_class` in the stratum, else the medians over the strata of its class
or of its `sd_class`; a column `sd_class` appears when one class x
stratum takes the fits of several `sd_class`es) and the allelic
overdispersion `rho` (`allelic_rho`). Each row fills the columns of its
`kind` only. Normal mode adds `allelic_rho_window`, the overdispersion
of the windowed allele term, when that term is computed. Tumour mode
adds `reference_thr` (column `thr`: the allelic threshold that cleans
the reference pool,
[`clean_reference()`](https://ljwharbers.github.io/lasco/reference/clean_reference.md))
and the null of the per-cell confirmation: `depth_t_confirm` (always the
input depth t) and `allelic_rho_confirm` (refitted on the reference pool
with `ref_null = "rho"` and at least `min_ref` pool cells, else the
input rho), and `contradiction_thr` (column `thr`: the cut-offs of
`contradicted` per clone state (`class`) and stratum, from `n` null
rows).

`false_calls.tsv` (normal mode), per class x stratum (and `all`):
`n_null` null rows, `n_called` and `per_1000` false calls of the
combined score; with the window gain rule `n_window_gain` (null rows
passing the rule, either tier; of them `n_window_gain2` of the second
tier; a second-tier gain reported at an arm counts there, not on its
chromosome) and `window_gain_per_1000` ([Null rate of window
gains](https://ljwharbers.github.io/lasco/articles/lasco-calling-details.html#null-rate-of-window-gains)).
`false_events.tsv`: per state (`any`, `loss`, `gain`, `cnloh`),
`n_cells` null cells, `arm_calls_per_cell` their mean false autosomal
arm calls and `frac_cells` the fraction of them with at least one.

`expected_false.tsv` (normal mode), one row per class x state x
chromosome group. These are lower bounds
([why](https://ljwharbers.github.io/lasco/articles/lasco-calling-details.html#why-the-expected-false-counts-are-lower-bounds)).

| column | meaning |
|----|----|
| `class`, `state` | the reportable per-cell class x state (e.g. `chrom` `gain`, `arm` `loss`) |
| `chrom_group` | `A` (autosomes), `X`, `Y` |
| `null_borrowed` | the rate comes from the autosomal null rows (chrX and chrY rows are never null rows; too low for a male sample, [why](https://ljwharbers.github.io/lasco/articles/lasco-calling-details.html#why-the-expected-false-counts-are-lower-bounds)), or from the `sd_class` of a class without null rows |
| `n_rows` | per-cell rows of the class (every cell x region; each one a null hypothesis) |
| `n_tested` | of these, the rows whose best state is this state and that would be reportable if called (calling policy, gain depth gate) |
| `n_called`, `n_events` | reportable called rows of this state; events whose top region is of this class and state |
| `n_null`, `n_null_called`, `n_null_events`, `null_per_1000` | null rows of the class, how many of them are reportable calls of this state (fold-cross-validated thresholds, policy and gain gate applied as for every cell), how many null-cell events have such a top region, and the call rate per 1,000 null rows |
| `expected_false_calls`, `expected_false_events` | the null rate per depth stratum x `n_rows` of that stratum, summed over the strata; `_lo` / `_hi`: 95 % Poisson interval of the null count |
| `false_frac_calls`, `false_frac_events` | expected false / called (capped at 1): the implied false proportion (a lower bound) |

`null_selection_check.tsv` (normal mode with
`call_scn(null_check = TRUE)` / `--null-check`;
[method](https://ljwharbers.github.io/lasco/articles/lasco-calling-details.html#selection-free-null-check-normal-mode)),
per class x stratum (and `all`):

| column | meaning |
|----|----|
| `n_rows`, `n_exceed`, `per_1000` | measured rows, exceedances, and exceedances per 1,000 rows (an upper bound of the null rate) |
| `lo_per_1000`, `hi_per_1000` | 95 % Clopper-Pearson interval (rows of one cell overlap, so the interval is somewhat narrow) |
| `nominal_per_1000` | `1000 x (1 - null_q)` |
| `insample_rows`, `insample_exceed`, `insample_per_1000` | the cross-validated rate on the selection half of the same passes |
| `cv_per_1000` | the run’s own in-sample rate (`false_calls.tsv`) |

`null_selection_check_states.tsv`, per class x state (`loss`, `gain`,
`cnloh`) x stratum (and `all`), on the same measured rows:

| column | meaning |
|----|----|
| `n_rows` | measured rows of the class and stratum (the same for the three states: every row is a null hypothesis of each) |
| `n_exceed`, `per_1000` (`lo_`, `hi_`) | the exceedances whose state this is (the label of the call row, else the best-scoring state), per 1,000 rows with the 95 % interval; the three states add up to `n_exceed` of `null_selection_check.tsv` |
| `n_reportable`, `reportable_per_1000` (`lo_`, `hi_`) | the reportable calls of this state, by the calling rules and settings of the run; NA for classes without per-cell calls (5 / 10 Mb tiles) |

## Clone tables (tumour mode)

`clone_segments.tsv`, per clone and segment (the clone `N0` is the fixed
normal clone):

| column | meaning |
|----|----|
| `chrom`, `start`, `end`, `n_win` | the segment and its 1 Mb windows |
| `nA`, `nB` | the pooled oriented votes |
| `cn`, `state` | the total copy number and the allele-specific state (`1:1`, `1:0`, `2:1`, `2:0`, `3:1`, …): absolute copy numbers |
| `log2`, `f` | depth relative to the clone’s median depth; major-haplotype fraction |
| `llr`, `confident` | the segment’s LLR and whether it is confident |
| `label` | neutral, loss, cnloh, gain, gain_as, amp, del, relative to the diploid normal ([Clone baseline](https://ljwharbers.github.io/lasco/articles/lasco-calling-details.html#clone-baseline-and-ploidy-tumour-mode)); `imbalance` with `depth_ok` FALSE |
| `ploidy` | 1 on a male’s chrX / chrY |
| `depth_ok` | with `gain_support` \> 0: the depth of an imbalanced gain shows the extra copy |
| `mirror_share` | balanced segments (`nA` = `nB` copies): the share of the clone’s cells in the smaller of two groups with opposite haplotype fractions, 0 when the cells do not support two groups; NA where it was not tested |
| `mirror_cn` | the median copies that the depth of the cells in these two groups fits, `baseline * 2^(log2 / c)` with the clone’s `baseline` and `c` of `clones.tsv`; NA without such groups |
| `mirror` | TRUE: the balanced call hides two such groups whose fraction and depth can be an unbalanced state, e.g. a 2:1 gain of either haplotype pooled into 2:2 (see [Balanced calls that hide two cell groups](https://ljwharbers.github.io/lasco/articles/lasco-calling-details.html#balanced-calls-that-hide-two-cell-groups-tumour-mode)); NA: a balanced segment that cannot be tested (too few cells or phase blocks, chrX of a female), or every segment when the normal clone shows such groups on most of its own segments (a run note says so); a flag only, the state is not changed |
| `contradicted_share` | the share of the clone’s assigned cells that contradict the segment’s state (`contradicted` in `calls.tsv`); NA for neutral segments, which have no per-cell rows. A high share says something about the segment (a state one copy off, a clone of several cell groups), not about single cells |

`clone_profiles.tsv.gz`, the clone pseudobulks per clone and window
([`clone_profiles()`](https://ljwharbers.github.io/lasco/reference/clone_profiles.md)):

| column | meaning |
|----|----|
| `window`, `chrom`, `start`, `end`, `size` | the window (id `<chrom>:<start>`) and the window size of the clone (1 Mb by default) |
| `n_cells` | the clone’s cells pooled |
| `log2`, `log2_se` | `log2((sum x + 0.5) / (sum e + 0.5))` of the pooled fragments, relative to the reference pool’s pseudobulk when `ref` is `pool`, then centred on the clone’s autosomal median; its SE (SD of the cells’ window log2 ratios / sqrt(cells), combined with the reference SE) |
| `ref` | `pool` (the reference pool has at least `min_ref` (30) cells) or `median` (centred on the median only) |
| `ploidy`, `base` | 1 on a male’s chrX / chrY, else 2; the copy number at `log2` = 0 (`ploidy` relative to the pool, else 2) |
| `nA`, `nB`, `n_hap`, `f`, `n_blocks` | the clone’s cells split into two random halves: the votes of each half on the other half’s major / minor haplotype of each phase block, their sum, `nA / n_hap` and the phase blocks with oriented votes |
| `f_se` | SE of `f`: `sqrt(f (1 - f) / n_hap x (1 + (nbar - 1) rho))` (`f (1 - f)` at least 0.01; `nbar` the vote-weighted mean votes per cell) |

`clones.tsv`, one row per clone:

| column | meaning |
|----|----|
| `n_cells` | cells whose likelihood-best clone it is |
| `n_assigned` | of them with posterior \>= `min_post` and not doublet-like |
| `n_members` | the members its states were fitted on |
| `c` | depth contrast: the log2 depth shift of a state is `c * log2(cn / baseline)` |
| `a` | attenuation of the oriented haplotype fraction |
| `rho`, `s_sys` | window-level overdispersion and systematic depth noise |
| `baseline` | the copy number of the clone’s median depth: fitted with `ploidy = "fit"`, else the given `ploidy`; 2 for `N0` |
| `ploidy` | the mean copy number over the clone’s autosomal segments, weighted by length |
| `normal` | a normal clone of the reference pool |
| `trunk` | the clone’s trunk |
| `doublet` | a doublet clone, dissolved: flagged as a mixture of two other clones by an EM round since the clone ids were last numbered; it has no segments or assigned cells, and its other columns are empty; every doublet flag of the run, also of earlier clone ids, is in the result’s `null_fit$clones$doublet_log` |

`assignments.tsv`, per cell
([`assign_cells()`](https://ljwharbers.github.io/lasco/reference/assign_cells.md);
the hypotheses are the single clones and, as mixtures, pairs of clones
of different trunks whose states differ allelically on at least
`mix_min_dist`):

| column | meaning |
|----|----|
| `clone` | the likelihood-best single clone |
| `posterior`, `post_clone` | its posterior among the single clones; with `same_post: "group"` (the default) `posterior` is summed over the clones of its trunk whose states differ on less than `same_dist`, and `post_clone` is the clone’s own |
| `ll_best` | the cell’s log-likelihood ratio under that clone (depth and allele terms summed over the clone pieces) |
| `ll_margin` | best minus second-best single-clone log-likelihood (NA with one clone) |
| `p_mix` | the posterior of the mixture hypotheses together |
| `ll_mix_gain` | the best mixture’s log-likelihood minus the best single clone’s |
| `mix_prior` | the cell’s total prior of the mixtures: `mix_prior` (0.05), raised to the cell’s multiplet probability when `multiplets` are given, at most `max_mix_prior` (0.5) |
| `doublet_like` | `p_mix` \> 0.5 and `ll_mix_gain` above both `mix_margin` (10) and `mix_rel` (0.1) x `ll_best` |
| `pair` | doublet-like cells: the best-fitting mixture, `<clone>+<clone>`, with `@<w>` the weight of the first clone when it is not 1/2 (`mix_w`: 1/3, 1/2, 2/3; e.g. `C1+C2@0.67`); NA on other cells |
| `assigned`, `confident` | the same flag: `posterior` \>= `min_post` (0.9) and not doublet-like |
| `trunk`, `p_trunk` | the best clone’s trunk and the posterior summed over the clones of that trunk |
| `ref_pool` | the cell is in the clean normal reference pool (`reference_pool.txt`, [`clean_reference()`](https://ljwharbers.github.io/lasco/reference/clean_reference.md)) |
| `multiplet` | the cell’s multiplet probability (`multiplets`) is above `multiplet_prob` (0.9) |

## cDNA support (tumour mode, opt-in)

Switch it on with `call_scn.R --cdna <alleles_cdna.h5ad>` (tumour mode),
or in R with `cdna_support(result, dir, cdna)`. The command line writes
`cdna_support.tsv` next to `clone_segments.tsv` and adds a run-notes
line with the realised null rate. The cDNA alleles of the same nuclei
come from the extractor commands `alleles-cdna` / `merge-cdna`
([`vignette("lasco-inputs")`](https://ljwharbers.github.io/lasco/articles/lasco-inputs.md)).
Without the flag nothing changes. `cdna_support.tsv` belongs to the
segments it was computed on: writing a result into that directory again
([`write_lasco()`](https://ljwharbers.github.io/lasco/reference/write_lasco.md),
or `call_scn.R` without `--cdna`) removes it. A result without events
gives a header-only table.

One row per allelic clone event
([test](https://ljwharbers.github.io/lasco/articles/lasco-calling-details.html#cdna-support-test-tumour-mode)):

| column | meaning |
|----|----|
| `event`, `chrom`, `start`, `end`, `state`, `label`, `clones` | the event and the clone(s) that carry it |
| `size_mb` | its length (Mb) |
| `confident` | every clone segment of the event is confident |
| `comparison` | the comparison cells, of clones balanced over the event: `reference pool`; without such pool cells `normal clone <clone(s)>`; without those `balanced clones <clone(s)>`; `none` when there are none |
| `provisional` | TRUE for CN-LOH events |
| `n_carriers`, `n_comparison` | carrier and comparison cells |
| `n_units` | the event’s units (phase set x `span`) oriented by the carriers’ DNA |
| `n_carriers_cdna`, `n_comparison_cdna` | of them, the cells with cDNA on those units |
| `n_umi`, `n_umi_comparison` | cDNA votes (one per UMI per unit) of the carriers and of the comparison cells on those units |
| `f_cdna_carriers`, `f_cdna_comparison` | cDNA fraction of the carriers’ DNA major haplotype in the carriers and in the comparison cells |
| `stat` | `f_cdna_carriers - f_cdna_comparison` |
| `f_dna_carriers`, `f_dna_crossfit`, `expected_shift` | DNA fraction of the carriers (same-DNA and cross-fitted orientation) and the shift the DNA predicts |
| `null_size`, `null_n`, `p_min` | tile class of the null, its usable tiles, the smallest attainable p |
| `null_q95` | the 95 % quantile of `stat` on the null tiles |
| `min_shift` | the shift the event’s null detects with 80 % power |
| `p` | empirical p against the null tiles |
| `null_false` | the realised false-support rate of the event’s null: the share of its tiles with p \<= `alpha` against the tiles of the other chromosomes (a tile with too few of those is not counted) |
| `outcome`, `reason` | the verdict and why |
| `support` | TRUE when `supported`, FALSE when `not supported` or `expected_shift` is below `min_shift`; NA for the other `no power` reasons |

Outcomes, in this order:

- `no power`: the event has no comparison cells, the null is too small
  (no class not longer than the event has `min_null` (100) usable
  tiles), the carriers have fewer than `min_umi` (50) UMIs on the event,
  or the comparison cells have none there;
- `supported`: p \<= `alpha` (0.05);
- `no power`: `expected_shift` is NA or below `min_shift`;
- `not supported`: otherwise (p \> `alpha` and `expected_shift` at least
  `min_shift`).

## The object

``` r

library(lasco)
library(data.table)
sim = simulate_scn(n_cells = 60, sex = "female", cell_types = c(a = 0.5, b = 0.5), events = NULL,
                   multiplet_rate = 0, depth = c(meanlog = log(12000), sdlog = 0.3), phase_block_mean = 1e9,
                   switch_rate = 2e-6, seed = 1)
d = file.path(tempdir(), "out_extract")
invisible(write_sim_dataset(sim, d))
cen = sim$scn$bins[, .(chrom, cstart = 1, len = max(end)), by = chrom][, .(chrom, cstart, cen_left = 0.4 * len,
                                                                             cen_right = 0.4 * len, cend = len)]
res = call_scn(d, "normal", sex = "female", centromeres = cen, null_cells = "select", verbose = FALSE)
#> Warning: caller_normal: per-cell thresholds from fewer than 1000 null rows (the
#> 0.999 quantile of so few rows lies at their largest scores, so the null
#> false-call rate there is about 1 / (null rows + 1), above the budget; more null
#> cells give more null rows): 10Mb (fallback over strata): 780, 20Mb (fallback
#> over strata): 480, 50Mb (fallback over strata): 60, chrom (fallback over
#> strata): 300, arm (fallback over strata): 480
names(res)
#>  [1] "mode"           "cells"          "regions"        "features"      
#>  [5] "scores"         "thresholds"     "calls"          "events"        
#>  [9] "pools"          "clones"         "assignments"    "segments"      
#> [13] "profiles"       "null_fit"       "params"         "notes"         
#> [17] "false_calls"    "false_events"   "expected_false" "fdr_info"      
#> [21] "embedding"      "feature_info"   "run"
res$thresholds[level == "cell" & fold == 0][1:5, .(score, class, stratum, q, thr, n_null)]
#>        score  class stratum     q        thr n_null
#>       <char> <char>  <char> <num>      <num>  <int>
#> 1:   s_depth   10Mb    <20k 0.999  4.0226146    780
#> 2: s_allelic   10Mb    <20k 0.999  3.1379661    780
#> 3:    s_comb   10Mb    <20k 0.999 -0.8174322    780
#> 4:   s_depth   20Mb    <20k 0.999  3.6923150    480
#> 5: s_allelic   20Mb    <20k 0.999  2.8782689    480
out = file.path(tempdir(), "out_caller")
invisible(write_lasco(res, out))
res2 = read_lasco(out)
identical(res2$calls, res$calls)
#> [1] TRUE
```

The components of the object:

| component | normal mode | tumour mode |
|----|----|----|
| `cells` | cell, cell_type, stratum, fold, null_cell, multiplet | the cells with clone, posterior, … |
| `regions` | the scored regions | the scored regions plus clone pieces |
| `scores` | per cell x region scores (with the null flag) | NULL |
| `thresholds` | per-cell (cross-validated) and pool thresholds (`level`) | per depth stratum and clone hypothesis |
| `calls`, `events` | see [Calls](#calls), [Events](#events) | the same |
| `pools` | pool membership (`kind` = `type` or `knn`) | NULL |
| `clones`, `assignments`, `segments`, `profiles` | NULL | see [Clone tables](#clone-tables-tumour-mode) |
| `null_fit` | depth t parameters, rho, the null cells and how they were selected, the LOH label and gain rules as applied (`loh_label`, `gain_rule`, `resolved_gain_rule`) | depth t parameters, rho, reference pool, clone discovery details; `clones$baseline_scan`: the baseline scan of the final clone fit (per clone and candidate baseline `B`: `ll`, `c`, `a`, `c_fit`) |
| `false_calls`, `false_events`, `expected_false`, `fdr_info`, `null_check` | null false-call rates, expected false calls / events, the q-value settings (tests, tail, calibration groups), the selection check (with `null_check = TRUE`) | NULL |
| `params` | all parameters, including the `normal:` caller arguments | all parameters, including the `tumour:` options |
| `features`, `feature_info`, `embedding`, `notes` | the per-cell region features and the run notes | the same |

## Reading the results

- `q` is descriptive: not a false discovery rate, and not a filter ([Two
  limits of
  q](https://ljwharbers.github.io/lasco/articles/lasco-calling-details.html#two-limits-of-q)).
- `pooled_calls.tsv` is a screen: about 1 in 1,000 pool rows is called
  under the null; rank pooled rows by `score` ([Pooled calls are a
  screen](https://ljwharbers.github.io/lasco/articles/lasco-calling-details.html#pooled-calls-are-a-screen)).
- Expected false calls and events (`expected_false.tsv`, `summary.tsv`)
  are lower bounds
  ([why](https://ljwharbers.github.io/lasco/articles/lasco-calling-details.html#why-the-expected-false-counts-are-lower-bounds)).
- A window gain keeps its combined `score` and `thr`, so its `score` can
  be below `thr`, even negative ([Null rate of window
  gains](https://ljwharbers.github.io/lasco/articles/lasco-calling-details.html#null-rate-of-window-gains)).
- Tumour clone states are absolute copy numbers, while `label` is
  relative to the diploid normal ([Clone baseline and
  ploidy](https://ljwharbers.github.io/lasco/articles/lasco-calling-details.html#clone-baseline-and-ploidy-tumour-mode)).
- `confirmed` in tumour mode means “not neutral, in the direction of the
  clone’s state”. For cells whose data fit another state better, read
  `contradicted` and `alt_state` ([Cells that contradict their
  clone](https://ljwharbers.github.io/lasco/articles/lasco-calling-details.html#cells-that-contradict-their-clone-tumour-mode)).
- A clone whose `c` sits at the lower bound of its grid is named in the
  run notes; its states can be off by one copy ([Clone baseline and
  ploidy](https://ljwharbers.github.io/lasco/articles/lasco-calling-details.html#clone-baseline-and-ploidy-tumour-mode)).
