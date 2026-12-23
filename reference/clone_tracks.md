# Clone pseudobulk depth and B-allele fraction tracks

The data behind
[`plot_clone_tracks()`](https://ljwharbers.github.io/lasco/reference/plot_clone_tracks.md),
from a tumour-mode result alone (no features needed): the clone profiles
([`clone_profiles()`](https://ljwharbers.github.io/lasco/reference/clone_profiles.md),
the result's `profiles`, `clone_profiles.tsv.gz` of a run directory) and
clone segments.

- `depth`: per clone and profile window (1 Mb unless the run used
  another size) the pooled log2 ratio `log2`.

- `baf`: per clone and window the split-half oriented haplotype-A
  fraction `baf` (the profiles' `f`) and its number of molecule votes
  `n_hap`.

- `fit`: the clone segments with `cn`, `ploidy` (2 when the segments
  have none), `base` (the copy number at log2 0: the profile's `base`,
  the chromosome's ploidy against a reference pool, else 2, times B / 2
  for a clone with ploidy baseline B), expected log2
  `c * log2(max(cn, 0.2) / base)` and expected major fraction
  `0.5 + a * (nA / (nA + nB) - 0.5)` of the state nA:nB (NA on haploid
  chromosomes), `contrast` (`c`, 1 when the clones table has none),
  `baseline` (B, 2 when it has none) and `source` "clone".

- `meta`: one row per clone (n_cells of its pseudobulk, baseline,
  contrast, attenuation, normal, size).

- `genome`: chromosome offsets for a concatenated genome axis.

## Usage

``` r
clone_tracks(result, clones = NULL)
```

## Arguments

- result:

  a tumour-mode `lasco` result
  ([`call_scn()`](https://ljwharbers.github.io/lasco/reference/call_scn.md),
  [`read_lasco()`](https://ljwharbers.github.io/lasco/reference/read_lasco.md))
  or a caller run directory

- clones:

  clones to keep (default all with segments and profiles)

## Value

list of data.tables `depth` (clone, chrom, start, end, size, log2),
`baf` (clone, chrom, start, end, size, n_hap, baf), `fit` (clone, chrom,
start, end, state, cn, label, source, ploidy, base, log2_exp, f_exp,
contrast, baseline), `meta` and `genome`, of class `clone_tracks`;
attributes `mode` and `cn_max`

## Details

Clones without segments or profiles (doublet clones) are left out.
Attribute `cn_max` as in
[`cell_tracks()`](https://ljwharbers.github.io/lasco/reference/cell_tracks.md).

## See also

[`plot_clone_tracks()`](https://ljwharbers.github.io/lasco/reference/plot_clone_tracks.md),
[`plot_clones_pdf()`](https://ljwharbers.github.io/lasco/reference/plot_clones_pdf.md),
[`cell_tracks()`](https://ljwharbers.github.io/lasco/reference/cell_tracks.md)
