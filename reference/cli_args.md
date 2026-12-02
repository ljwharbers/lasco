# Parse `--key value` and `--flag` arguments

Keys are written with dashes or underscores (`--no-embedding` =
`no_embedding`). By default (`strict = FALSE`) the parser is lenient: a
flag without a value is `TRUE` whatever its default, a value is coerced
to the default's type (a non-number for a numeric default gives NA with
a warning), `--key=value` is not split, a repeated flag keeps its last
value and unknown keys are returned as given. `strict = TRUE` checks the
arguments against `defaults` and stops (an R condition without a call,
for a script's own error exit) on: a key whose default is not logical
given without a value, a non-number for a numeric default, a value other
than TRUE / FALSE for a logical default (which may also be given alone,
= TRUE), a repeated key and unknown keys (all of them named).
`--key=value` is read as `--key value`; a negative number is a value
(`--x -1`).

## Usage

``` r
cli_args(
  args = commandArgs(trailingOnly = TRUE),
  defaults = list(),
  usage = NULL,
  strict = FALSE
)
```

## Arguments

- args:

  character vector (default `commandArgs(trailingOnly = TRUE)`)

- defaults:

  named list of defaults; values are coerced to the default's type

- usage:

  text printed with `--help`

- strict:

  check the arguments against `defaults` (see above); FALSE = the
  lenient parser

## Value

named list. With `--help` the usage is printed and a script (`Rscript`)
quits; an interactive session gets the defaults back with attribute
`help = TRUE`

## Examples

``` r
cli_args(c("--dir", "extract", "--cores", "4", "--no-embedding"),
         defaults = list(dir = "", cores = 8))
#> $dir
#> [1] "extract"
#> 
#> $cores
#> [1] 4
#> 
#> $no_embedding
#> [1] TRUE
#> 
cli_args(c("--dir=extract", "--cores", "4"), defaults = list(dir = "", cores = 8, no_embedding = FALSE), strict = TRUE)
#> $dir
#> [1] "extract"
#> 
#> $cores
#> [1] 4
#> 
#> $no_embedding
#> [1] FALSE
#> 
try(cli_args(c("--cores", "four"), defaults = list(cores = 8), strict = TRUE))
#> Error : --cores needs a number, got 'four'
```
