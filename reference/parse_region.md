# Parse a region string "chr20:28000000-" or "chr5" into a data.table

A coordinate is a whole non-negative number: plain digits, digits with
thousands commas (`1,000,000`) or scientific notation (`28e6`,
`1.22e+08`); blanks around it are ignored. `chrom:start` without a dash
is open-ended like `chrom:start-`. Anything else (an empty chromosome or
start, a negative, fractional or unreadable coordinate, an `NA` or empty
string, a start not below the end) stops with an error that names the
region string.

## Usage

``` r
parse_region(x, chrom_sizes = NULL)
```

## Arguments

- x:

  character vector of regions (`chrom`, `chrom:start-end`,
  `chrom:start-`)

- chrom_sizes:

  optional named integer vector to fill open ends

## Value

data.table with columns region, chrom, start, end (0-based half-open; NA
end = chromosome end)
