# Fit clone copy-number states

Per clone, a grid search over the depth contrast `c` (state mean
`c * log2(cn / base)`, `base` = the copy number of the clone's median
depth: the clone baseline B, times the reference ploidy / 2 for
pool-relative profiles; haploid windows (male chrX / chrY, `ploidy` 1)
allow only nB = 0 states and their labels are relative to one copy), the
orientation attenuation `a` (expected major fraction
`0.5 + a * (f_state - 0.5)`) and the window-level overdispersion `rho`.
Emissions: Student-t (`df`) on the window log2 with scale = the window
SE combined with the clone's systematic window noise and inflated for
its autocorrelation (see `clone_noise`), and a two-sided robust
beta-binomial on (nA, n_hap) (a 5 % component with 10x the
overdispersion). The objective is the per-window mixture likelihood over
the states with the grid `prior` weights.

## Usage

``` r
fit_clone_states(
  profile,
  grid = cn_grid(),
  contrast = seq(0.6, 1, 0.05),
  atten = seq(0.6, 1, 0.05),
  rho = c(0.001, 0.003, 0.01, 0.03),
  df = 5,
  eps = 0.02,
  refine = TRUE,
  p_switch = 0.001,
  min_win = 3,
  baseline = 2,
  baselines = c(1.5, 2, 2.5, 3, 3.25, 3.5, 4, 4.5, 5),
  lam = 1,
  min_df = 0.1,
  ploidy_tol = 0.01,
  baseline_rule = c("refined", "scan")
)
```

## Arguments

- profile:

  output of
  [`clone_profiles()`](https://ljwharbers.github.io/lasco/reference/clone_profiles.md)

- grid:

  state grid
  ([`cn_grid()`](https://ljwharbers.github.io/lasco/reference/cn_grid.md))

- contrast:

  grid of depth contrasts

- atten:

  grid of orientation attenuations

- rho:

  grid of window-level overdispersions

- df:

  degrees of freedom of the depth t

- eps:

  allele error floor

- refine:

  refine (c, a, rho) on the segment level: segment at the current fit
  (Viterbi, `p_switch`, `min_win`), then maximise the sum over segments
  of the best state's segment likelihood (depth on the
  precision-weighted segment mean, alleles summed over its windows); two
  passes

- p_switch, min_win:

  segmentation parameters of the refinement (as
  [`segment_clone()`](https://ljwharbers.github.io/lasco/reference/segment_clone.md))

- baseline:

  the clone baseline B: one number for every clone (2 = diploid), or
  "fit"

- baselines:

  candidate baselines of `baseline = "fit"`

- lam:

  prior fall-off per copy away from the baseline
  ([`cn_grid()`](https://ljwharbers.github.io/lasco/reference/cn_grid.md))
  of the baseline grids

- min_df:

  imbalanced states of the baseline grids need \|f - 0.5\| \>= this

- ploidy_tol:

  log-likelihood tolerance per window within which half the best
  baseline is preferred, and within which `baseline_rule = "refined"`
  compares the candidates on their full fits

- baseline_rule:

  with `baseline = "fit"`: `"refined"` (default) or `"scan"` (the rule
  up to 0.2.2), see above

## Value

list(ll = data.table clone, window, chrom, start, end, ploidy, state,
label, ll (emission log-likelihood at the chosen parameters), windows =
the profile with `se_eff` and `base`, par = data.table clone, c, a, rho,
s_sys, loglik, n_win, base (the baseline B), grid (the B = 2 grid),
grids (per clone), baseline_scan (with "fit": clone, B, ll, c, a,
n_cells, n_win per candidate, and c_fit, the contrast of the clone's
full fit at the candidate: the chosen baseline and the candidates the
rule compared, NA for the others), baseline_sample, baseline_informative
(with "fit": TRUE when at least one clone had allelic information on the
scale, i.e. the sample baseline was fitted, not the default 2),
contrast_floor (the lower bound of `contrast`: a clone whose `c` sits
there has a poorly determined scale, and its states can be off by one
copy))

## Details

The baseline B is 2 by default (the diploid baseline of 0.1.x: a
near-triploid clone is then fitted on a compressed scale). With
`baseline = "fit"` every clone is fitted at each of `baselines` on the
grid `baseline_grid(B)` (all states up to max(M, 2 B + 1) copies, M the
most copies of `grid`, without the near-balanced imbalanced ones, prior
centred on B and normalised, so the baselines compare on one likelihood
scale; a coarse (c, a) grid, no refinement). A clone whose best
attenuation `a` is above the floor of `atten` has allelic information on
the scale and takes its baseline by `baseline_rule` (below), or half of
it when that is within `ploidy_tol` x windows of the best scan
likelihood (a whole-genome doubling of the same profile fits as well);
the sample baseline is the cell-weighted median of these clones; the
other clones take 2 or the sample baseline, whichever has the better
scan likelihood (with either rule: without allelic information the
fitted contrast does not tell the two apart). Each clone is then fitted
at its baseline (B = 2: `grid`).

`baseline_rule = "refined"` (default): the candidates within
`ploidy_tol` x windows of the best scan likelihood are a tie that the
scan cannot resolve: its contrast `c` sits at the floor of `contrast`
for almost every candidate, and a baseline a quarter step away with
another contrast fits the same depths. The tied candidates within half a
copy of the best one are fitted in full (the fit of the clone, with the
refinement), in the order whole numbers, halves, quarter steps (each by
scan likelihood), and the clone takes the first whose fitted contrast is
above the floor of `contrast` and not below the fitted contrast of the
best scan candidate. When none is, the best candidate and its neighbours
are all at the floor, and the first in this order is taken. A tied
candidate further away (3 for a best of 2 or 2.25) is another scale, not
a neighbouring step, and never replaces the best one. The profile is
centred on its median window, so the baseline is the copy number of that
window, a whole number, or a half when the median falls between two copy
numbers that each cover about half the genome; a quarter step only
absorbs an offset of the median. A contrast at the floor of its grid is
set by the floor, not by the data (the run note of
[`caller_tumour()`](https://ljwharbers.github.io/lasco/reference/caller_tumour.md)
says so), and a tied candidate with a lower contrast than the best one
would buy its place in the order with a compressed scale. Half the
baseline is not taken when its contrast is at the floor and that of the
baseline is not. The fit of the chosen candidate is the clone's fit, so
the rule adds fits only for the other candidates it compares.
`baseline_rule = "scan"`: the best scan likelihood (the rule up to
0.2.2).

The parameters (c, a, rho, and the baseline scan) are fitted at B = 2 on
the ten states of
[`cn_grid()`](https://ljwharbers.github.io/lasco/reference/cn_grid.md)
when `grid` is a `cn_grid(max_cn)` grid (else on the states of `grid` up
to 5 copies), at other baselines on the states up to max(5, 2 B + 1)
copies (prior renormalised, the baseline grids of earlier versions); the
emissions of the returned fit cover the whole grid. With
`grid = cn_grid()` (the default) and `baseline = 2` nothing changes from
earlier versions; the tumour caller passes `cn_grid(max_cn)`. On the
8-copy grid alone a clone could take a low contrast and inflated states
(6:2 for 3:1) whose likelihood is close; fitting the scale on the
smaller grid keeps the parameters of earlier versions and only adds the
high states to the calls. A clone with much of its genome above the
parameter grid can be fitted on a compressed scale, as in earlier
versions.
