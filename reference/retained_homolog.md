# Retained homolog of the per-cell loss and CN-LOH events (normal mode)

A loss (1:0) or CN-LOH (2:0) of a cell keeps one homolog. With
chromosome-scale phasing the allele features count the molecule votes of
the two haplotypes of the phasing input as they are (orientation
`chromosome`, `orient` `"anchored"` in the features): `nA` the votes of
haplotype A, the first allele of the phased genotype (`GT` `0|1`: the
reference allele; `1|0`: the alternative allele) in the phasing VCF the
extractor read, `nB` those of haplotype B, the second allele (fragment
`hap` 1 and 2 of the extraction). The retained homolog is the haplotype
with more votes in the event's top region (the region that gives the
event's extent). Cells that retain the same homolog of a region have
fractions on the same side of 0.5, also when switch errors of a
population phase pull every cell's fraction towards 0.5 alike; the
labels A and B are comparable between cells of one run (one phasing
input), not between runs on different phasing inputs.

## Usage

``` r
retained_homolog(
  events,
  long,
  votes = NULL,
  atoms = NULL,
  cells = NULL,
  rho = 0,
  p = 0.01,
  frac = 0.9,
  orientation = NA_character_
)
```

## Arguments

- events:

  events table
  ([`consolidate_calls()`](https://ljwharbers.github.io/lasco/reference/consolidate_calls.md),
  [`event_fdr()`](https://ljwharbers.github.io/lasco/reference/event_fdr.md):
  `level`, `cell`, `chrom`, `start`, `end`, `state`, `top_region`)

- long:

  features long table (`cell`, `region`, `nA`, `n_hap`; `orient` when
  present)

- votes, atoms:

  the features' votes (`cell` = index into `cells`) and atoms; NULL =
  phase sets not checked, so every in-scope event is NA (a note says so)

- cells:

  the features' cell barcodes in the order the votes' `cell` indexes

- rho:

  allelic overdispersion of the run (`null_fit$rho`); NA or 0 = binomial

- p:

  p-value below which the haplotype with more votes is named
  (`params$retained_p`)

- frac:

  vote share the largest phase set must hold in the event's extent

- orientation:

  the features' orientation (`features$phasing["orientation"]`), used
  when `long` has no `orient`

## Value

`events` with `retained_hap`, `retained_frac`, `retained_votes`
appended; attribute `note` (a run note)

## Details

**Limit: phase switches are not corrected.** On a chromosome-scale phase
with switch errors "A" stands for different physical homologs in
different parts of a chromosome. The switches come from the phasing
input, so all cells share them: labels are comparable between cells for
the same top region, but not between regions on different sides of a
switch, or regions that cover it to a different extent (an arm and a
tile of it). A switch inside the top region also pulls the fraction
towards 0.5 and can leave the event without a label (e.g. a switch
between the arms for a whole-chromosome event). To compare the retained
homolog of events of different extent, orient the votes at the switches
shared by the cells first; this function does not.

Per cell-level event of state `loss` or `cnloh`:

- `retained_votes` the votes of the cell in the top region (`n_hap` of
  the features) and `retained_frac` the fraction of them on the
  haplotype with more votes (0.5 to 1), when the top region's allele
  features are anchored (chromosome orientation) and carry votes, and
  the cell's votes in the event's extent (molecule start inside
  `[start, end)`) lie in one phase set: the largest phase set holds at
  least `frac` of them (0.9, the vote share of
  [`detect_phasing()`](https://ljwharbers.github.io/lasco/reference/detect_phasing.md)
  and
  [`phasing_by_chrom()`](https://ljwharbers.github.io/lasco/reference/phasing_by_chrom.md)).
  NA otherwise: block-phased input (oriented by a pseudobulk, `orient`
  `"pseudobulk"` / `"clone"`, or mirrored), an event over several phase
  sets (e.g. an unphased centromere gap between two arm phase sets), no
  votes, or no votes table to check;

- `retained_hap` `"A"` or `"B"`, the haplotype with more votes, when the
  fraction is decisive: the two-sided p-value of the vote count of
  haplotype A under the beta-binomial null of a balanced region
  (fraction 0.5, the run's allelic overdispersion `rho`) is below `p`
  (`params$retained_p`, 0.01); NA otherwise. Gains, events of other
  levels (pools) and depth-only regions get NA in all three.
