# cDNA allelic support of tumour-mode clone events

Tests every clone-level allelic event of a tumour-mode
[`call_scn()`](https://ljwharbers.github.io/scphasedcn/reference/call_scn.md)
result in the cDNA alleles of the same nuclei (the cDNA allele layer of
`scphasedcn alleles-cdna` + `scphasedcn merge-cdna`, built on the SNP
set of the DNA extraction).

## Usage

``` r
cdna_support(
  result,
  dir,
  cdna,
  min_size = 1e+07,
  alpha = 0.05,
  min_umi = 50,
  min_null = 100,
  null_sizes = c(5e+06, 1e+07, 2e+07, 5e+07),
  power = 0.8,
  span = 1e+05,
  orient_exclude_carriers = FALSE,
  verbose = TRUE
)
```

## Arguments

- result:

  tumour-mode result of
  [`call_scn()`](https://ljwharbers.github.io/scphasedcn/reference/call_scn.md)
  (object, or its output directory / `result.rds`)

- dir:

  the DNA extraction directory of the run (`alleles_dna.h5ad`)

- cdna:

  path of `alleles_cdna.h5ad` (same SNP table as `alleles_dna.h5ad`; its
  vote table `cdna_votes.tsv.gz` is read from the same directory when
  present)

- min_size:

  smallest event length (bp)

- alpha:

  support level of the empirical p

- min_umi:

  fewest carrier UMIs on the event's oriented units for a test

- min_null:

  fewest usable null tiles off the event's chromosome for a size class

- null_sizes:

  tile size classes of the null (bp; default 5, 10, 20 and 50 Mb)

- power:

  power of `min_shift`

- span:

  unit cap (bp); must equal the bin size of the vote table

- orient_exclude_carriers:

  orient each carrier half's cDNA by the other half's DNA

- verbose:

  log progress

## Value

list of class `cdna_support`: `events` (one row per event: `event`,
`chrom`, `start`, `end`, `size_mb`, `state`, `label`, `clones`,
`confident`, `comparison`, `provisional`, `n_carriers`,
`n_carriers_cdna`, `n_comparison`, `n_comparison_cdna`, `n_units`,
`n_umi`, `n_umi_comparison`, `f_cdna_carriers`, `f_cdna_comparison`,
`stat`, `f_dna_carriers`, `f_dna_crossfit`, `expected_shift`,
`null_size`, `null_n`, `p_min`, `null_q95`, `min_shift`, `p`, `support`,
`outcome`, `reason`, `null_false`; a result without events gives the
same columns and types with no row), `null_rates` (per size class:
`n_events_tested`, `rate_tested`, `n_events`, `rate_all`, `n_tiles`,
`n_tile_tests`, `established`), `tiles` (the null tiles of every event),
`notes`, `params`

## Details

**Events.** Every non-neutral clone segment with an allelic expectation
(state `nA:nB` with `nA != nB`: losses, CN-LOH, allele-specific gains)
on the autosomes, at least `min_size` long. Segments with the same
coordinates and state in several clones form one event. Carriers: the
confident, non-doublet, non-multiplet cells of the clone(s) carrying the
segment. Comparison: the result's reference pool; without one, the cells
of the normal clone(s); without those, the cells of the other clones. In
every branch only cells of clones balanced over the event are taken (the
clone has a segment overlapping the event and all its overlapping
segments have `nA == nB`), so a reference-pool cell of a clone that
carries an imbalance on the event is not a comparison cell.

**Statistic.** Units are phase sets capped at `span` bp (the phase set
and the `span` bin of the SNP; long-range phase is never used). Each
unit is oriented to the carriers' DNA major haplotype (their pseudobulk
of `alleles_dna.h5ad`; ties are not oriented); with
`orient_exclude_carriers = TRUE` the carriers are split in two fixed
halves (by cell barcode) and the cDNA of each half is oriented by the
DNA of the other, so no cell's own DNA orients its cDNA (cDNA molecules
are not the DNA fragments, so including it is allowed and is the
default). The statistic is the carriers' cDNA fraction of the major
haplotype on the event's oriented units (`f_cdna_carriers`) minus the
comparison cells' fraction on the same oriented units
(`f_cdna_comparison`), with one vote per UMI per unit (the vote table).
Without the vote table next to `cdna` the SNP-level UMI counts of the
h5ad are used: a UMI covering k phased SNPs of a unit then counts k
times (a run note says so). Both fractions are returned: a strongly
monoallelic locus expressed in the comparison cells (e.g. an
immunoglobulin locus in B cells) can shift the comparison fraction of
one segment.

**Null.** The same statistic, same carriers, comparison and orientation
rule, on non-overlapping tiles of fixed size classes (`null_sizes`,
default 5, 10, 20 and 50 Mb) laid on the event's null territory: the
autosomal genome where every clone of the event's carriers and every
clone of its comparison cells is allele-balanced (all of that clone's
segments there have `nA == nB`, whatever the copy number: 1:1, 2:2, 3:3
...; genome a clone's segments do not cover is not territory; other
clones of the result do not matter), off the event's chromosome
(leave-one-chromosome-out). Tiles start at the start of each stretch of
territory. An event is tested against the largest class not longer than
the event that has at least `min_null` usable tiles (a carrier and a
comparison UMI in the tile), else the next smaller class. A null of
tiles shorter than the event is wider than the event's own sampling
spread, so this is conservative; it avoids the trap of same-length
tiles, too few for a long event for its empirical p to reach `alpha`.
Empirical p = (1 + tiles at or above the event) / (1 + tiles); `p_min`
is the smallest attainable. Label permutation is not used (it is
anti-conservative here: carriers and comparison cells differ in
expression state genome-wide).

**Inputs refused.** The SNP tables of the two layers differ (the message
says whether chromosomes are missing, in another order, or the SNPs
differ); no cell id of `alleles_dna.h5ad` is in the cDNA layer, or no
usable cell of the result is; the usable cells have no cDNA count at all
(as after a wrong barcode map or tag at extraction).

**Expected shift.** cDNA tracks the DNA haplotype fraction, so the shift
expected from the DNA is the carriers' DNA fraction of the major
haplotype minus 0.5, cross-fitted: the carriers are split in the two
fixed halves (by cell barcode); over the event's units, each half's DNA
counts of the haplotype that the *other* half's DNA calls major are
pooled over the two halves and divided by the pooled DNA counts (units
where the other half is tied are left out): `f_dna_crossfit` (`NA` when
a half has no carrier or no count),
`expected_shift = f_dna_crossfit - 0.5` (it can be negative).
`f_dna_carriers` is the same fraction on units oriented by the same DNA:
inflated for small clones and thin DNA (with one read per unit it is 1),
so it is reported but not used.

**Outcomes** (`outcome`, with `reason`): `"no power"` when the event has
no comparison cells ("no comparison cells"), no class has `min_null`
usable tiles ("null too small"), the carriers have fewer than `min_umi`
informative UMIs on the event, or the comparison cells none there; else
`"supported"` when `p <= alpha`; else `"no power"` when `expected_shift`
is not finite or smaller than the smallest shift the event's null
detects with probability `power` (`min_shift`); else `"not supported"`.
`min_shift` is an upper bound of the power: real cDNA shifts are
attenuated (more for gains than for losses); the cross-fit orients with
half the carriers, so `expected_shift` errs low, towards `"no power"`.
The reason "expected shift below the detectable shift" covers two cases
that `f_dna_crossfit` and `n_carriers` tell apart: a small clone or thin
DNA (the DNA cannot orient the event), and many carriers whose
cross-fitted DNA fraction is itself near 0.5 (the DNA does not show the
allelic state of the call; the cDNA then cannot test it, and the call
deserves a look).

**Realised null rate.** Per size class, each usable tile of each event's
null is scored against the tiles of the other chromosomes; `null_rates`
gives the share with p \<= alpha (mean over the events tested with the
class, and over all events long enough for it). A tile with fewer than 1
/ `alpha` - 1 tiles on the other chromosomes is not scored (its p could
not reach `alpha`); `n_tile_tests` counts the scored ones. `n_tiles` is
the largest number of usable tiles any single event has in the class
(events have their own tile grids, which overlap, so their union is not
a count of independent tiles); a class with `n_tiles` below 100 is
flagged `established = FALSE`.

What it does not do: no expression dosage, no normal mode (per-cell
support is not validated), clone level only. CN-LOH events are flagged
`provisional`. The realised null rate was near `alpha` on two samples
with a cDNA allele layer (a tumour with a largely 1:1 genome, and a
near-triploid tumour line with its normal line as comparison). On a
genome with little balanced territory only the 5 Mb class reaches
`min_null`: its null is wide, so allele-specific gains pass by a small
margin there and losses / CN-LOH by a large one.
