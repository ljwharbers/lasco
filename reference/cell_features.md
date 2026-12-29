# Per-cell per-region features of a sample

Reads an extraction directory, applies the cell QC
([`cell_qc()`](https://ljwharbers.github.io/lasco/reference/cell_qc.md);
with a `qc_pass` column of `cell_meta` a cell must also have `qc_pass`
TRUE; `cells` restricts the run to a set of cells instead, without QC),
annotates arms, filters bins (default:
[`bin_filter()`](https://ljwharbers.github.io/lasco/reference/bin_filter.md)
on the kept cells, chr1-22 and chrX; with the one-copy model
(`params$haploid_model`, by default on for a male sample) also the chrY
bins that pass the filter), normalises depth
([`normalise_depth()`](https://ljwharbers.github.io/lasco/reference/normalise_depth.md):
`celltype` for normal tissue, `model` for tumours), builds the regions
([`region_set()`](https://ljwharbers.github.io/lasco/reference/region_set.md)),
the depth features
([`depth_features()`](https://ljwharbers.github.io/lasco/reference/depth_features.md)),
the molecule votes
([`read_votes()`](https://ljwharbers.github.io/lasco/reference/read_votes.md))
and the oriented allele features
([`allelic_features()`](https://ljwharbers.github.io/lasco/reference/allelic_features.md)),
and joins them into the long features table
([`vignette("lasco-outputs", package = "lasco")`](https://ljwharbers.github.io/lasco/articles/lasco-outputs.md)).

## Usage

``` r
cell_features(
  dir,
  cells = NULL,
  cell_meta = NULL,
  method = c("celltype", "model"),
  ref_cells = NULL,
  min_cells_type = 20,
  use = NULL,
  sex = NULL,
  centromeres = NULL,
  classes = c("arm", "chrom", "5Mb", "10Mb", "20Mb", "50Mb"),
  events = NULL,
  null_exclude = character(),
  phasing = "auto",
  groups = NULL,
  mol_gap = params$mol_gap,
  keep_votes = TRUE,
  layers = character(),
  qc = list(),
  params = caller_defaults(),
  verbose = FALSE,
  exclude_atoms = NULL
)
```

## Arguments

- dir:

  extraction directory (bins file `bins_<tag>.h5ad`, by default
  `bins_100kb.h5ad`:
  [`bins_file()`](https://ljwharbers.github.io/lasco/reference/bins_file.md);
  fragments.tsv.gz + .tbi, cells_qc.tsv)

- cells:

  NULL (QC-pass cells) or the cells to use (no QC)

- cell_meta:

  NULL or a data.table with `cell` and optional
  `qc_pass, cell_type, flat, fold, group, stratum, n_frag` (used as-is;
  NA cell_type = no type-matched reference; NA or missing `stratum` /
  `n_frag` keep the QC values). With `cells` NULL only cells of
  `cell_meta` are used, and with a `qc_pass` column (e.g.
  [`make_cell_meta()`](https://ljwharbers.github.io/lasco/reference/make_cell_meta.md))
  only those with `qc_pass` TRUE that also pass
  [`cell_qc()`](https://ljwharbers.github.io/lasco/reference/cell_qc.md)
  with the `qc` arguments

- method:

  depth normalisation, "celltype" or "model" (any
  [`normalise_depth()`](https://ljwharbers.github.io/lasco/reference/normalise_depth.md)
  method is accepted)

- ref_cells:

  reference cells of the normalisation: names, or positions / a logical
  vector over the cells used, in the order of the extraction (NULL =
  all)

- min_cells_type:

  celltype: minimal reference cells of a type

- use:

  NULL or a logical bin filter

- sex:

  "female" / "male" (case-insensitive, or "F" / "M"; any other value
  stops; NULL: the cells' `sex` column, whose non-missing values must
  all give the same sex)

- centromeres:

  centromere table or path (Battenberg layout, see
  [`arm_table()`](https://ljwharbers.github.io/lasco/reference/arm_table.md);
  NULL: the hg38 table shipped with the package,
  [`hg38_centromeres()`](https://ljwharbers.github.io/lasco/reference/hg38_centromeres.md))

- classes:

  region classes

- events:

  named events (see
  [`region_set()`](https://ljwharbers.github.io/lasco/reference/region_set.md))

- null_exclude:

  chromosomes / regions without null rows (known events)

- phasing:

  "auto", "chromosome", "block" (= "loo"), "loo" or "mirrored". `auto` =
  `chromosome` when
  [`detect_phasing()`](https://ljwharbers.github.io/lasco/reference/detect_phasing.md)
  finds chromosome-wide phase sets, else `loo`. Chromosome-wide phasing
  is recommended for normal tissue (`lasco hybrid-phase`;
  [`vignette("lasco-phasing")`](https://ljwharbers.github.io/lasco/articles/lasco-phasing.md)
  for its limits): `loo` orients each block by the other cells, cannot
  show allelic events carried by few cells and aligns allelic bias
  shared by all cells

- groups:

  NULL, the name of a `cell_meta` column, a vector named by cell, or one
  label per kept cell: the pseudobulk groups of the block orientation
  (NA = all-cell pseudobulk)

- mol_gap:

  molecule gap (bp; default `params$mol_gap`, 2000);
  `params$mol_split_ps` and `params$votes_clean` set the molecule split
  by phase set and the blacklist filter of the votes
  ([`read_votes()`](https://ljwharbers.github.io/lasco/reference/read_votes.md))

- keep_votes:

  keep the votes table in the result

- layers:

  bin layers to read (none are needed by the depth normalisation)

- qc:

  named list of
  [`cell_qc()`](https://ljwharbers.github.io/lasco/reference/cell_qc.md)
  arguments

- params:

  [`caller_defaults()`](https://ljwharbers.github.io/lasco/reference/caller_defaults.md);
  a partial list is completed with the defaults (keys it lacks take
  their default)

- verbose:

  log each step (the run notes) as it happens

- exclude_atoms:

  NULL or atom ids whose votes are left out of the allele features (see
  [`allelic_features()`](https://ljwharbers.github.io/lasco/reference/allelic_features.md))

## Value

`scn_features` list: `long` (features, keyed by cell and region),
`regions`, `cells` (row order = the votes' cell index), `votes`,
`atoms`, `win`
([`window_matrices()`](https://ljwharbers.github.io/lasco/reference/window_matrices.md)),
`params`, `notes`, `use`, `phasing` (`detected`, `orientation`),
`phasing_chrom` (the per-chromosome regimes,
[`phasing_by_chrom()`](https://ljwharbers.github.io/lasco/reference/phasing_by_chrom.md);
the notes name chromosomes whose regime differs from `detected`),
`win_allelic` (the windowed allele term, when computed: `rho`, `f_grid`,
`windows`, `note`, and `f_gain` with `params$win_f_gain` (by default
2/3, 3/4, 0.8), whose columns `wag_f<fff>` are then in `long`), `use_y`
(the chrY bins of the one-copy model; absent without it), `centromeres`
(the centromere table the features were built on: its absolute path when
`centromeres` is a path, `"table"` when it is a table; absent for the
hg38 default, as in features built before this element existed)

## Details

One-copy model (`params$haploid_model`: by default `"auto"`, on for a
male sample with the normalisation `loo` or `celltype`; TRUE / FALSE as
given): the chrY bins of `use` (default: those passing
[`bin_filter()`](https://ljwharbers.github.io/lasco/reference/bin_filter.md);
the ENCODE blacklist removes the chrY centromere and Yq12
heterochromatin / PAR2, and reads in PAR1 / ampliconic sequence map with
MAPQ \< 30 and fail the coverage filter) are normalised after the other
bins, with the same reference cells and each cell's size factor of the
other bins, so the autosomal and chrX features are unchanged; the
regions and the long table get a `ploidy` column (1 on chrX / chrY).
`use_y` in the result marks the added chrY bins. TRUE is ignored with a
note for females and for `model`; the value used (TRUE / FALSE) is
recorded as `params$haploid_model` of the result.

The features are computed on the cells sorted by name (an order that
does not depend on the locale), so they do not depend on the order of
the cells in the extraction or in `cells`; `cells`, the votes' cell
index and the columns of `win` are in the order of the extraction.
