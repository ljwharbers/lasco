# Input null of the tumour mode: depth t null and allelic rho

The depth Student-t null
([`fit_depth_null()`](https://ljwharbers.github.io/lasco/reference/fit_depth_null.md),
completed by class) and the beta-binomial rho
([`fit_allelic_null()`](https://ljwharbers.github.io/lasco/reference/fit_allelic_null.md)
on the arm rows with votes) that
[`caller_tumour()`](https://ljwharbers.github.io/lasco/reference/caller_tumour.md)
uses for discovery, assignment and per-cell confirmation, fitted on the
null rows (`null_region` and `eligible`) of a set of cells:

- `"flagged"`: the cells with `null_cell` TRUE (the `flat` column of the
  cell metadata, or given null cells), whenever there is one and
  `select` is FALSE;

- `"selected"`: otherwise, the cells without a call on the null rows, as
  [`select_null_cells()`](https://ljwharbers.github.io/lasco/reference/select_null_cells.md)
  finds them (chromosome and arm rows, the tumour state set, `n_iter`
  iterations from all cells minus `exclude` and minus the cells of its
  windowed allele guard, `params$null_win_guard`): the cells kept by
  both of its last two iterations. They are used when there are at least
  `min_cells` of them and the last iteration is stable (Jaccard index of
  the sets it started from and ended with \>= `min_jaccard`). In a
  tumour sample with normal cells that the null rows separate from the
  tumour, these are mostly the normal cells; tumour cells whose events
  all lie outside the null rows or are too weak to call per cell pass as
  well; without such cells the selection usually does not settle;

- `"all"`: otherwise all cells (no stable selection). The fit then
  absorbs the events of any tumour cells on the null rows (inflated rho,
  heavy depth tails); with a rho above `params$null_max_rho` it stops
  (below).

## Usage

``` r
tumour_null_fit(
  long,
  params = caller_defaults(),
  exclude = NULL,
  select = FALSE,
  n_iter = 5,
  min_cells = 5,
  min_jaccard = 0.7,
  max_share = 2/3
)
```

## Arguments

- long:

  features long table
  ([`cell_features()`](https://ljwharbers.github.io/lasco/reference/cell_features.md)
  `long`: cell, region, class, sd_class, chrom, stratum, z, sd_null, nA,
  n_hap, null_region, eligible, null_cell)

- params:

  [`caller_defaults()`](https://ljwharbers.github.io/lasco/reference/caller_defaults.md);
  `allow_null_share` = TRUE goes on where the null of a sample without
  flagged null cells has a rho above `null_max_rho` (default FALSE: an
  error)

- exclude:

  cells never selected (e.g. multiplets)

- select:

  TRUE: select the cells even when some are flagged

- n_iter:

  iterations of the selection (\>= 2)

- min_cells:

  minimal number of selected cells

- min_jaccard:

  minimal Jaccard index of the selection's last iteration

- max_share:

  share of the candidate cells above which a selected set gets a
  `caution` also with a rho below `params$null_max_rho` (2 / 3); the fit
  is not changed

## Value

NULL without null rows (of the flagged cells); else list(tpar, rho,
source = "flagged" / "selected" / "all", null_cells (the cells fitted),
selection (the
[`select_null_cells()`](https://ljwharbers.github.io/lasco/reference/select_null_cells.md)
log; NULL for flagged cells), share (cells without a call in the last
two iterations / candidate cells; NA for flagged cells), caution (NULL,
or one line when the cells were not flagged and the rho is above
`params$null_max_rho` or a selected set holds more than `max_share` of
the candidates), note (one line for the run notes))

## Details

A fit on all cells is wrong whenever tumour cells carry events on the
null rows: rho and the t tails take up the events, which weakens
assignment and per-cell confirmation. Flagged copy-number-normal cells
(e.g. from a matched assay) remain the better null: a stable selection
does not show that the selected cells are copy-number neutral. In a
tumour in which many cells carry the same clonal events on the null
rows, the selection can fit its null to those events and keep these
cells, alone or with the normal ones; or it does not settle, and all
cells are used. The fitted rho shows it: when it is above
`params$null_max_rho` (0.1), the cells' haplotype fractions on the null
rows spread more than those of normal cells do, rho and the depth tails
hold the tumour's events, and everything built on them (doublet
hypotheses, memberships, confirmation thresholds) is off. In a sample
without a flagged null cell the function then stops, whatever share of
the cells the null is fitted on, unless `params$allow_null_share` is
TRUE; the message says which case it is (a selection of most cells, a
smaller one, or no stable selection). With that opt-in, and with some
cells flagged and the selection asked for (`select = TRUE`), it goes on
and the result carries a `caution`, which the note repeats;
[`call_scn()`](https://ljwharbers.github.io/lasco/reference/call_scn.md)
then warns. A selection of more than `max_share` of the candidate cells
(all cells minus `exclude`, guarded cells included) with a plausible rho
carries a `caution` as well: it is what a sample of mostly normal cells
gives, but a low rho does not prove normal cells, since phase sets with
switch errors that are not cut hide a tumour's imbalances. The note also
gives the rho of all cells next to the fitted one: a selected null whose
rho is close to the all-cell rho is a set of tumour cells that carry the
same events.
