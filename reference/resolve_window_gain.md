# Per-cell gains confirmed by depth and the windowed allele term (normal mode)

A per-cell gain row of the score rule scores the bounded Student-t depth
LLR plus the oriented allele term at f 2/3 or 3/4. On chromosome-scale
phasing, switch errors of the population phase pull the oriented
fraction of a large region towards 0.5, so a gain with clear depth
support scores far below its threshold; and only whole chromosome gains
are reportable per cell
([`call_policy()`](https://ljwharbers.github.io/scphasedcn/reference/call_policy.md)).
With the window gain rule of
[`caller_normal()`](https://ljwharbers.github.io/scphasedcn/reference/caller_normal.md)
(`gain_rule = "auto"`, the default, when the features carry the gain
window columns, or `"window"`) this step decides the per-cell gains
instead. A row is in its scope when it is eligible, of class `chrom`,
`arm`, `50Mb` or `20Mb`, on an autosome, uses the allele channel
(`allelic_ok` not FALSE) and has the gain window columns (`wag_f<fff>`,
[`window_allelic_features()`](https://ljwharbers.github.io/scphasedcn/reference/window_allelic_features.md)
with `params$win_f_gain`). It is a window gain when both

1.  depth: `z > max(t_m + mu_g / 2, t_m + t_s * qt(q, t_df))`,
    `mu_g = shifts["gain"] / pmax(sd_null, sd_floor)`, the `"z"` gain
    gate of
    [`resolve_nested()`](https://ljwharbers.github.io/scphasedcn/reference/resolve_nested.md)
    at the null quantile `q` (the Student-t null of the row's class x
    stratum; `tpar = NULL`: N(0, 1)); and

2.  alleles: `Wg > w`, `Wg` the largest windowed mirrored LLR over the
    gain fractions (the `wag_f<fff>` columns: one LLR per 1 Mb window x
    phase set, summed over the region; orientation-free, so phase
    switches between windows do not cancel it).

## Usage

``` r
resolve_window_gain(
  calls,
  scores,
  q = 0.99,
  w = 15,
  tpar = NULL,
  params = caller_defaults(),
  regions = NULL,
  w2 = Inf
)
```

## Arguments

- calls:

  cell-level calls table
  ([`call_table()`](https://ljwharbers.github.io/scphasedcn/reference/call_table.md),
  after
  [`resolve_nested()`](https://ljwharbers.github.io/scphasedcn/reference/resolve_nested.md))

- scores:

  scored rows
  ([`score_cells()`](https://ljwharbers.github.io/scphasedcn/reference/score_cells.md)
  after
  [`apply_thresholds()`](https://ljwharbers.github.io/scphasedcn/reference/apply_thresholds.md):
  `cell`, `region`, `class`, `chrom`, `z`, `sd_null`, `stratum`,
  `s_comb`, `thr_s_comb`, the `wag_f<fff>` columns; `eligible`,
  `allelic_ok`, `sd_class` and the window column at `1 - eps` when
  present)

- q:

  null quantile of the depth condition (0.99)

- w:

  threshold of the windowed gain LLR (15)

- tpar:

  Student-t fits per class x stratum
  ([`fit_depth_null()`](https://ljwharbers.github.io/scphasedcn/reference/fit_depth_null.md),
  completed as in
  [`caller_normal()`](https://ljwharbers.github.io/scphasedcn/reference/caller_normal.md));
  NULL = N(0, 1)

- params:

  [`caller_defaults()`](https://ljwharbers.github.io/scphasedcn/reference/caller_defaults.md)
  (`shifts`, `sd_floor`, `eps`, `win_min`)

- regions:

  regions table for the coordinates of added rows (NULL: NA coordinates)

- w2:

  threshold of the windowed gain LLR of the second tier (chromosome
  gains called by the combined score); `Inf` (default here;
  [`caller_normal()`](https://ljwharbers.github.io/scphasedcn/reference/caller_normal.md)
  passes `gain_window_min2`) = no second tier

## Value

`calls` with the window gains, `resolved`, `wg`, `wg_f`, `gate_z`,
`gate_thr` (NA outside the scope) and `config` (set on the window gains
only); cell-level rows in the order of `scores`

## Details

Second tier (chromosome rows, `w2` finite:
[`caller_normal()`](https://ljwharbers.github.io/scphasedcn/reference/caller_normal.md)
`gain_window_min2`, default 3): a row of class `chrom` in the scope that
fails the conditions above is also a gain when (a) the combined score
calls it a gain (best state `gain`, `s_comb > max(thr_s_comb, 0)`: the
oriented allele term with the population phase; scores without
`state_comb` have no tier 2), (b) its z passes condition 1, and (c)
`Wg > w2`. On a small chromosome with a correct population phase the
oriented term calls a 2:1 gain clearly while the windowed LLR at f 2/3,
one mirrored LLR per window, stays below `w`; an artefact of the
oriented term (a score-called gain without orientation-free allelic
support) rarely has even this weak windowed support. The tier needs both
allelic witnesses and the depth condition, and only whole chromosomes
take part (on arms and tiles the same tier would let many unsupported
score calls through). `w2 >= w` or `Inf` switches it off.

No empirical threshold is involved. Under the null model
`P(W(f) > t) <= exp(-t)` per fraction, so with independent channels a
null row passes with probability at most `(1 - q) x n_f x exp(-w)` (n_f
fractions). The bound assumes independent votes inside a window, which
mild allelic skews of normal cells at gain fractions can break
([`win_f_grid()`](https://ljwharbers.github.io/scphasedcn/reference/win_f_grid.md));
the realised rate on the null rows is reported by
[`null_false_calls()`](https://ljwharbers.github.io/scphasedcn/reference/null_false_calls.md)
and
[`event_fdr()`](https://ljwharbers.github.io/scphasedcn/reference/event_fdr.md).
A second-tier gain is a call of the combined score at its empirical
threshold, kept only with the two further conditions;
[`event_fdr()`](https://ljwharbers.github.io/scphasedcn/reference/event_fdr.md)
tests it by the p-value of its score. Recall is limited by the per-cell
depth noise (condition 1) and, for 2:1 gains of a few tens of Mb, by the
votes per window (condition 2).

What the step does to the per-cell calls (other levels, out-of-scope
rows and named `event` regions are left as they are):

- a passing row is a called, reportable gain: `state = "gain"`,
  `called = TRUE`, `reportable = TRUE`, `resolved` gets `"window gain"`
  (`"window gain (was <state>)"` when it was called as another state,
  e.g. complete LOH with raised depth called CN-LOH;
  `"score gain, window support"` for a second-tier gain), appended with
  `"; "` to an existing text (e.g. `"no_depth"` of
  [`resolve_nested()`](https://ljwharbers.github.io/scphasedcn/reference/resolve_nested.md),
  which the rule replaces). A passing row that is not in the calls table
  (its best state was neutral) is added with the row's columns from
  `scores`. `score` and `thr` stay the combined score and its threshold
  (`s_comb`, `thr_s_comb`), so for these rows `called` means "passed the
  window rule", not `score > max(thr, 0)` (and an event whose top region
  is such a row carries its score, which can be negative);

- a called gain in scope that passes neither tier is not reportable
  (`reportable = FALSE`, `resolved` gets `"no window gain"`); it stays
  called, so the tables show it. This replaces the reportable chromosome
  gains of the score rule and the depth gate of
  [`resolve_nested()`](https://ljwharbers.github.io/scphasedcn/reference/resolve_nested.md)
  for them;

- (in
  [`caller_normal()`](https://ljwharbers.github.io/scphasedcn/reference/caller_normal.md),
  a later step) a chromosome window gain with exactly one passing arm
  whose other arm shows no gain is reported at the arm's extent
  ([`window_gain_extent()`](https://ljwharbers.github.io/scphasedcn/reference/window_gain_extent.md));

- every row in scope gets `wg` (Wg), `wg_f` (the fraction that gives
  it), `gate_z` and `gate_thr` (the z and the bound of condition 1); a
  window gain (either tier) gets `config`: `"3:0"` when the row's LOH
  window term at `1 - eps` (`wal_f980`) is above `params$win_min` or it
  was called loss / CN-LOH, else the configuration of `wg_f` (2/3
  `"2:1"`, 3/4 `"3:1"`, 0.8 `"4:1"`).
