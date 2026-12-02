# Write a simulated data set in the extraction-layer layout

Also writes a minimal `summary.json` (`format_version` of the extraction
layout, `source: "simulate_scn"`).

## Usage

``` r
write_sim_dataset(sim, dir)
```

## Arguments

- sim:

  result of
  [`simulate_scn()`](https://ljwharbers.github.io/scphasedcn/reference/simulate_scn.md)

- dir:

  output directory

## Value

named list of paths (`bins`, `alleles`, `fragments`, `cells_qc`,
`truth`, `summary`)
