# False-event accounting of a normal-mode result: p- and q-values, expected false calls and events

Output only: no call, threshold, score or existing column changes. The
`q` column is descriptive: it is not a false discovery rate and must not
be used as a filter (see **q-value**).

## Usage

``` r
event_fdr(
  obj,
  tail = c("exponential", "none"),
  tail_n = 50,
  resolve_gains = NULL,
  gain_min_dl = NULL,
  gain_gate = NULL,
  gain_gate_q = NULL,
  alpha = 0.05
)
```

## Arguments

- obj:

  normal-mode `lasco` with `scores`
  ([`caller_normal()`](https://ljwharbers.github.io/lasco/reference/caller_normal.md);
  [`call_scn()`](https://ljwharbers.github.io/lasco/reference/call_scn.md)
  with `keep_scores`)

- tail:

  "exponential" (tail model beyond the top `tail_n` null scores) or
  "none" (the conformal p-value only)

- tail_n:

  null scores above the tail anchor (per calibration group)

- resolve_gains, gain_min_dl:

  the gain gate of the run
  ([`caller_normal()`](https://ljwharbers.github.io/lasco/reference/caller_normal.md)
  arguments; default the run's recorded `params$normal`, else the
  [`caller_normal()`](https://ljwharbers.github.io/lasco/reference/caller_normal.md)
  defaults)

- gain_gate, gain_gate_q:

  the gain depth gate of the run (`"dl"` or `"z"`,
  [`caller_normal()`](https://ljwharbers.github.io/lasco/reference/caller_normal.md);
  default the run's recorded `params$normal`, else `"z"` when the calls
  carry the gate columns of
  [`resolve_nested()`](https://ljwharbers.github.io/lasco/reference/resolve_nested.md)
  (`gate_thr`), else `"dl"`; `gain_gate_q` default 0.95). The `"z"` gate
  uses the run's depth null (`null_fit$tpar`)

- alpha:

  q-value level of the descriptive summary count (`n_q_below` in `info`;
  not a false discovery rate)

## Value

list: `calls` (the result's calls with `p`, `q` (descriptive, not a
false discovery rate), `null_borrowed` on the tested per-cell rows, NA
elsewhere), `events` (the result's events with `null_cell`, `p`, `q` (of
the top region) and `null_borrowed`; NA for pool events),
`expected_false` (class, state, chrom_group, null_borrowed, n_rows,
n_tested, n_called, n_events, n_null, n_null_called, n_null_events,
null_per_1000, expected_false_calls (+ `_lo`, `_hi`),
expected_false_events (+ `_lo`, `_hi`), false_frac_calls,
false_frac_events), `groups` (per calibration group: class, stratum,
n_null, p_floor = 1 / (n + 1), borrowed) and `info` (m, tail, tail_n,
alpha, the gain gate; `gain_rule`, the run's `null_fit$gain_rule`, when
the window gain rule was applied; `resolved_gain_rule`, the run's
`null_fit$resolved_gain_rule`, when it ran with `gain_rule = "auto"`)

## Details

**Tested rows.** The per-cell rows of the classes that are reportable
per cell
([`call_policy()`](https://ljwharbers.github.io/lasco/reference/call_policy.md):
chromosomes, arms, 50 Mb tiles, named events) with a threshold, plus the
20 Mb rows that
[`resolve_nested()`](https://ljwharbers.github.io/lasco/reference/resolve_nested.md)
promoted to reportable. Each row is a hypothesis "this cell-region is
null". Its test statistic is the score of a *reportable* call,
`s' = s_comb` when the row would be reportable if called (its best state
is reportable for its class, and a chromosome / event gain passes the
depth gate of the run's
[`resolve_nested()`](https://ljwharbers.github.io/lasco/reference/resolve_nested.md):
`dl_gain > gain_min_dl` with `gain_gate = "dl"`, z above its
null-quantile threshold with the opt-in `gain_gate = "z"`; a called row
uses its final `reportable` flag, so a gain that lost to a nested loss
or failed the gate counts as not reportable and a promoted row as
reportable), else `-Inf`. A gain the gate removes thus stays in the
tested family with `p = 1`, and the null rows are scored by the same
rule, so the gate is applied to the calls, their p-values and the
expected-false accounting alike.

**p-value.** Against the null rows (`is_null`) of the row's threshold
group (class x depth stratum, x vote stratum with `calib = "votes"`,
with the same pooled fallback as
[`budget_thresholds()`](https://ljwharbers.github.io/lasco/reference/budget_thresholds.md))
in the cross-validation folds the row's threshold was trained on (all
folds but its own): `p = (1 + #{null s' >= s'}) / (n + 1)` (a conformal
p-value; `p = 1` for `s' = -Inf`). With `n` null rows p cannot go below
`1 / (n + 1)` (the resolution limit; ~1e-4 to 1e-5 per group on real
data), and reportable null calls are rare, so the empirical p of every
strong call sits at that floor. Under BH with m tests a single event
then cannot reach a q below about `m / (n + 1)`, which is several times
1 (m is larger than n: all cells x all tested rows against the null rows
of one class x stratum), and the q of a strong event depends only on how
many other events are as strong. `tail = "exponential"` (default)
therefore extends the p-value beyond the anchor u, the (`tail_n` + 1)-th
largest null `s_comb` of the group (whatever the state), with an
exponential tail fitted to the top `tail_n` null scores (peaks over
threshold; beta = their mean excess over u, the maximum-likelihood fit)
times the reportable share of that tail:
`p = (a + 1) / (n + 1) exp(-(s' - u) / beta)`, a = reportable rows among
the top `tail_n`; the two pieces meet at u. The exponential tail is
conservative when the null is correctly specified and light-tailed
(near-Gaussian allelic log-likelihood ratios, the bounded Student-t
depth term); it is a model, not a guarantee against artefacts the null
cells do not carry.

**Relative to the selected null.** The p-values, and the tail beyond the
largest null scores, are relative to the *selected* null cells
([`select_null_cells()`](https://ljwharbers.github.io/lasco/reference/select_null_cells.md)).
The selection removes the cells with the heaviest tails (e.g. cells with
a higher allelic overdispersion than modelled), so for cells like those
the p-values are too small, and the tail model extrapolates a truncated
distribution: in such a sample many rows can reach a small q with the
exponential tail and none with `tail = "none"`. Compare the two when the
null is in doubt. Rows on chromosomes without null rows (chrX, whose
rows are never null rows in normal mode) are compared with the autosomal
null of their class x stratum, as their thresholds are
(`null_borrowed = TRUE`). With the one-copy model
(`params$haploid_model`) the rows with `ploidy` 1 (male chrX / chrY)
have thresholds of their own
([`haploid_thresholds()`](https://ljwharbers.github.io/lasco/reference/haploid_thresholds.md))
and are not tested: `p`, `q` and `null_borrowed` are NA on them. Since
`q` is computed over all tested rows, the `q` of the other rows then
differs from a run without the model; their `p` does not.

**Named events.** A class without null rows (named `event` regions)
takes the thresholds of its `sd_class`
([`budget_thresholds()`](https://ljwharbers.github.io/lasco/reference/budget_thresholds.md)),
and its p-values are calibrated on the same rows: the null rows of the
sd_class group (and folds) its threshold was trained on, each scored as
an event row would be (`s_comb` when its best state is reportable for an
event and a gain passes the depth gate, else `-Inf`; the sd_class's own
calling policy differs, e.g. arm gains are not reportable per cell).
`null_borrowed = TRUE`; in `groups` such a group has the sd_class as
`class` and `borrowed = TRUE`. The p-values are as good as the
assumption behind the borrowed thresholds: that the event's scores under
the null look like those of its sd_class (similar size and allele
votes).

**q-value.** Benjamini-Hochberg over all tested rows (m = every tested
row, called or not; rows with `s' = -Inf` have p = 1 and count in m).
Within a class x stratum and fold, q is monotone in the score. `q` is a
descriptive column: it is not a false discovery rate and must not be
used as a filter. It is too small in two independent ways. (1) The unit
is the row, not the event: one real event typically rejects several
nested rows (its chromosome, arms, tiles), which loosens the cut-off for
single-row false events, so the false share among events (an event
carries the q of its top region) with `q` below a cut can be well above
the cut (in a simulation with 300 planted chromosome losses in 3,000
cells, 12 % of the events with q \< 0.05 were false). (2) The p-values
are relative to the selected null cells and the default tail is fitted
to them (see above; on a simulated null in which 10 % of the cells had a
higher allelic overdispersion, 28 events reached q \< 0.05, all false,
and none with `tail = "none"`). No event-level q-value is computed.

**Expected false calls and events** (`expected_false`, one row per class
x state x chromosome group `A` (autosomes) / `X` / `Y`): per depth
stratum, the realised rate of reportable calls of that state among the
null rows of the class (fold-cross-validated thresholds, the calling
policy and the gain gate applied, as for every cell), times the number
of per-cell rows of the class, summed over the strata
(`expected_false_calls`); the same with the null cells' events whose top
region is a null row of that class (`expected_false_events`, so nested
calls count once). Every row of the class counts as a null hypothesis
(no estimate of the null fraction), and the null rate is measured on
cells *selected* for having no chromosome / arm call at a stricter
threshold
([`select_null_cells()`](https://ljwharbers.github.io/lasco/reference/select_null_cells.md)),
whose own rows are cleaner than those of an unselected normal cell: both
estimates are lower bounds of the false load. chrX and chrY rows borrow
the autosomal rate (`null_borrowed`), which ignores X-inactivation
driven allelic imbalance. **For a male sample do not read the X and Y
rows as an estimate of the false calls there**: the borrowed rate is
that of autosomal rows called with their alleles (chromosome gains: by
the window gain rule), while a male chrX / chrY row is called on depth
alone, so the rate is too low. On a normal male cell line (727 cells)
the table expects 0.21 chrX chromosome gains; the two-copy model called
40 and the one-copy model (`haploid_model`) calls 3. The one-copy
thresholds are set at the `null_q` budget on autosomal null rows scored
on depth alone, which called at 1.1 per 1,000 in that sample, or 0.8
chrX chromosome gains. A class without null rows (named events) takes
the rate of its sd_class's null rows called as event rows (per sd_class
x stratum; that call rate also stands for its events).
[`null_selection_check()`](https://ljwharbers.github.io/lasco/reference/null_selection_check.md)
measures how much the selection lowers the rate.

**LOH labels.** With `caller_normal(loh_label = "z")` (the default;
recorded as `null_fit$loh_label`) the calls and events carry the
depth-consistent labels of
[`resolve_loh_label()`](https://ljwharbers.github.io/lasco/reference/resolve_loh_label.md).
A relabelled row keeps its score and reportable flag, so its p- and
q-value are those of the row under the score-based labels
(`loh_label = "score"`); the expected false calls / events are counted
per state of the new labels (a relabelled null row counts under its new
state), and the null rows that a named event borrows are labelled by the
same rule. The same holds for the labels that nested rows take from a
larger LOH row of the cell
([`inherit_loh_label()`](https://ljwharbers.github.io/lasco/reference/inherit_loh_label.md));
a borrowed null row is a single row and inherits nothing.

**Window gain rule.** When
[`caller_normal()`](https://ljwharbers.github.io/lasco/reference/caller_normal.md)
applied the window gain rule (`gain_rule = "auto"`, the default, on
features with gain window columns, or `"window"`; recorded as
`null_fit$gain_rule`, which a run that resolved `"auto"` to the score
rule does not have) the per-cell gains of chromosomes, arms, 50 Mb and
20 Mb tiles in the rule's scope are reportable only as window gains
([`resolve_window_gain()`](https://ljwharbers.github.io/lasco/reference/resolve_window_gain.md),
[`call_policy()`](https://ljwharbers.github.io/lasco/reference/call_policy.md)
`gain_rule`): the tested rows then also include the 20 Mb rows (which
raises m and so every q of the run), an uncalled gain in scope counts as
not reportable, and a window gain is tested by the model p-value of the
rule, `p = (1 - q) x min(1, n_f x exp(-Wg))` (q the null quantile of its
depth condition, n_f the number of gain fractions, Wg its windowed gain
LLR): under the null the depth condition passes with probability about
`1 - q` and, independently, `P(max_f W(f) >= Wg) <= n_f exp(-Wg)`. It is
a model bound, not a calibration against the null cells (the exp(-t)
bound assumes independent votes inside a window); the realised rate of
the rule on the null rows is in `expected_false` (window gains of the
null cells are reportable gain calls) and in
[`null_false_calls()`](https://ljwharbers.github.io/lasco/reference/null_false_calls.md).
Window gains leave the conformal statistic of the other rows, also as
null rows. A window gain keeps the model p-value when a larger LOH row
of the cell gave it its label
([`inherit_loh_label()`](https://ljwharbers.github.io/lasco/reference/inherit_loh_label.md)).
A second-tier gain (a chromosome gain called by the combined score, with
the depth condition and the weak windowed support of `gain_window_min2`;
`resolved` `"score gain, window support"`) is a call of the score rule:
it is tested by the conformal p-value of its score, not by the model
p-value, and as a null row it is part of the conformal statistic as
every reportable call. A chromosome window gain reported at an arm's
extent (not reportable,
[`resolve_window_gain()`](https://ljwharbers.github.io/lasco/reference/resolve_window_gain.md))
has `p = 1`, as every row that is not reportable, and its arm carries
the event. Named events, chrX and depth-only rows keep the score rule
and its gate. The chrX row of the chromosome gains in `expected_false`
borrows the autosomal null rate of chromosome gains, which is now the
window rule's, while chrX gains keep the score rule; arm / 50 Mb / 20 Mb
gains have no chrX row. The null cells are selected on the score rule
([`select_null_cells()`](https://ljwharbers.github.io/lasco/reference/select_null_cells.md)),
so a cell with a real gain that the scores do not call stays a null
cell, and its window gains count in this null rate: on data with such
cells the rate is an upper bound that includes real gains.
