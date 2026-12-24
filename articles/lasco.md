# Getting started with LASCO

LASCO (Long-read Allele-specific Single-cell Copy number) calls
copy-number alterations in single cells from SPLONGGET data: single-cell
long-read DNA sequencing in which every read carries a 10x Multiome cell
barcode and is sequenced on Oxford Nanopore. Per cell and region it
combines two channels:

- **depth**: fragments per region against an expected count (cells of
  the same type in normal tissue, a GC / mappability model in tumours),
  scored as a z against a Student-t null;
- **read-phased alleles**: every molecule that covers a phased
  heterozygous SNP votes for one haplotype; allelic imbalance is scored
  with beta-binomial likelihood ratios.

Two modes:

- **normal tissue** (`mode = "normal"`): rare, cell-private events, per
  cell and in pools (random pools within a cell type, chromatin-kNN
  pools). Thresholds come from null cells (cells the caller selects as
  copy-number neutral, or that you give), cross-validated at 1 false
  call per 1,000 null cell-regions. Pooled calls of named events
  (`pool_events`) are experimental (not calibrated per event) and off by
  default.
- **tumour** (`mode = "tumour"`): clones, their allele-specific
  copy-number states, the assignment of every cell by likelihood, and
  per-cell calls inherited from the clone or confirmed by the cell.

## The workflow

1.  **Phase** the heterozygous SNPs of the sample (e.g. Clair3 +
    longphase on the pooled BAM) and select them with
    `lasco select-hets`. For normal tissue, one phase set per chromosome
    is recommended, and its switch error rate decides how many per-cell
    losses and copy-neutral LOH normal mode finds; tumour mode can use
    the blocks as they are. The recipe is in
    [`vignette("lasco-inputs")`](https://ljwharbers.github.io/lasco/articles/lasco-inputs.md),
    the measured routes and limits in
    [`vignette("lasco-phasing")`](https://ljwharbers.github.io/lasco/articles/lasco-phasing.md).
2.  **Extract** with `lasco run`: per-cell 100 kb bin counts, a fragment
    table with the haplotype of every fragment, and per-cell QC. Several
    libraries of one sample are extracted one at a time and joined with
    `lasco combine`.
3.  **Call** on the command line (`call_scn.R`) or in R
    ([`call_scn()`](https://ljwharbers.github.io/lasco/reference/call_scn.md));
    both write the same run (see [Two
    routes](#two-routes-command-line-or-r)). The result tables are
    described in
    [`vignette("lasco-outputs")`](https://ljwharbers.github.io/lasco/articles/lasco-outputs.md).

## A run on simulated data

The package simulates SPLONGGET-like data and writes it in the layout
the extractor produces. Here: 120 cells of normal tissue (female) in
three cell types, a few cells carrying private events (a chr1p loss, a
chr8 gain), and one phase block per chromosome (chromosome-scale phasing
without switch errors; real population phasing has them, and none is
correct along a whole chromosome, see
[`vignette("lasco-phasing")`](https://ljwharbers.github.io/lasco/articles/lasco-phasing.md)).

``` r

library(lasco)
library(data.table)
#> 
#> Attaching package: 'data.table'
#> The following object is masked from 'package:base':
#> 
#>     %notin%
ev = data.table(chrom = c("chr1", "chr8"), start = c(0, 0), end = c(24e6, NA),
                cnA = c(1L, 2L), cnB = c(0L, 1L), type = "private")
sim = simulate_scn(n_cells = 120, sex = "female", cell_types = c(epi = 0.4, fib = 0.35, imm = 0.25),
                   depth = c(meanlog = log(15000), sdlog = 0.3), events = ev, private_frac = 0.08,
                   multiplet_rate = 0, phase_block_mean = 1e9, switch_rate = 2e-6, seed = 1)
dir = file.path(tempdir(), "extract")
invisible(write_sim_dataset(sim, dir))
list.files(dir)
#> [1] "alleles_dna.h5ad"     "bins_100kb.h5ad"      "cells_qc.tsv"        
#> [4] "fragments.tsv.gz"     "fragments.tsv.gz.tbi" "summary.json"        
#> [7] "truth_cells.tsv"
```

The simulated genome is small (chr1, chr2, chr8, chr21, chr22, chrX), so
the run gets a centromere table for it; on real hg38 data the default
([`hg38_centromeres()`](https://ljwharbers.github.io/lasco/reference/hg38_centromeres.md))
applies.

``` r

cen = sim$scn$bins[, .(cstart = 1, len = max(end)), by = chrom]
cen = cen[, .(chrom, cstart, cen_left = 0.4 * len, cen_right = 0.4 * len, cend = len)]
```

The cell types are in the simulated `cells_qc.tsv`; on real data they
come from your own annotation through
[`make_cell_meta()`](https://ljwharbers.github.io/lasco/reference/make_cell_meta.md).

``` r

res = call_scn(dir, mode = "normal", sex = "female", centromeres = cen, null_cells = "select", verbose = FALSE)
#> Warning: caller_normal: per-cell thresholds from fewer than 1000 null rows (the
#> 0.999 quantile of so few rows lies at their largest scores, so the null
#> false-call rate there is about 1 / (null rows + 1), above the budget; more null
#> cells give more null rows): 20Mb (fallback over strata): 776, 50Mb (fallback
#> over strata): 97, chrom (fallback over strata): 485, arm (fallback over
#> strata): 776
res
#> <lasco> mode: normal
#>   cells: 120
#>   regions: 97
#>   calls: 13446 rows, 735 called, 653 reportable
#>   clones: 0
#>   notes: 27
```

Calls are per cell and region; `events` merges a cell’s overlapping
calls into events.

``` r

head(res$events[, .(cell, chrom, start, end, state, top_region, score)])
#>         cell  chrom start     end  state top_region     score
#>       <char> <char> <num>   <num> <char>     <char>     <num>
#> 1: cell_0002   chr1     0 2.4e+07   loss      chr1p 144.56874
#> 2: cell_0010   chr1     0 2.4e+07   loss      chr1p 131.50942
#> 3: cell_0018   chr1     0 2.4e+07   loss      chr1p 140.64205
#> 4: cell_0030   chr8     0 3.0e+07   gain       chr8  61.25552
#> 5: cell_0042   chr8     0 3.0e+07   gain       chr8  25.00741
#> 6: cell_0044   chr8     0 3.0e+07   gain       chr8  38.90160
```

Compare with the truth of the simulation (the cells carrying the chr1p
loss):

``` r

carriers = colMeans(sim$truth$cn[sim$scn$bins$chrom == "chr1" & sim$scn$bins$end <= 24e6, ]) < 1.5
called = unique(res$events[chrom == "chr1" & state == "loss", cell])
table(carrier = sim$scn$cells$cell %in% sim$scn$cells$cell[carriers], called = sim$scn$cells$cell %in% called)
#>        called
#> carrier FALSE TRUE
#>   FALSE   104    0
#>   TRUE      0   16
```

Write all tables, the parameters and the run notes:

``` r

out = file.path(tempdir(), "caller")
invisible(write_lasco(res, out))
list.files(out)
#>  [1] "calls.tsv"          "cells.tsv"          "events.tsv"        
#>  [4] "expected_false.tsv" "false_calls.tsv"    "false_events.tsv"  
#>  [7] "NOTES.md"           "null_fit.tsv"       "params.yaml"       
#> [10] "pooled_calls.tsv"   "regions.tsv"        "result.rds"        
#> [13] "summary.tsv"        "thresholds.tsv"
lasco_summary(res)
#>          section                                 item        value     n
#>           <char>                               <char>        <num> <num>
#>  1:        cells                                cells 120.00000000    NA
#>  2:        cells                           null_cells  97.00000000   120
#>  3:        cells                           multiplets   0.00000000   120
#>  4:        cells           cells_with_reportable_call  23.00000000   120
#>  5:        cells                     cells_with_event  23.00000000   120
#>  6:        calls                        cell|arm|gain  21.00000000     1
#>  7:        calls                        cell|arm|loss  16.00000000    16
#>  8:        calls                      cell|chrom|gain  26.00000000     8
#>  9:        calls                       cell|20Mb|gain  10.00000000     2
#> 10:        calls                       cell|20Mb|loss  16.00000000     0
#> 11:        calls                       cell|50Mb|gain  16.00000000     0
#> 12:        calls                        pool|arm|gain 121.00000000   119
#> 13:        calls                      pool|chrom|gain  34.00000000    34
#> 14:        calls                        pool|5Mb|gain  79.00000000    77
#> 15:        calls                       pool|10Mb|gain 194.00000000   194
#> 16:        calls                       pool|20Mb|gain  95.00000000    95
#> 17:        calls                       pool|50Mb|gain 107.00000000   107
#> 18:  false_calls                         arm|per_1000   0.00000000   776
#> 19:  false_calls                       chrom|per_1000   0.00000000   485
#> 20:  false_calls                         5Mb|per_1000   1.06647707  2813
#> 21:  false_calls                        10Mb|per_1000   0.68728522  1455
#> 22:  false_calls                        20Mb|per_1000   0.00000000   776
#> 23:  false_calls                        50Mb|per_1000   0.00000000    97
#> 24:  false_calls       class_x_stratum_range_per_1000   0.00000000    12
#> 25:  false_calls             arm|window_gain_per_1000   0.00000000   776
#> 26:  false_calls           chrom|window_gain_per_1000   0.00000000   485
#> 27:  false_calls            20Mb|window_gain_per_1000   0.00000000   776
#> 28:  false_calls            50Mb|window_gain_per_1000   0.00000000    97
#> 29: false_events          arm_calls_per_null_cell|any   0.00000000    97
#> 30: false_events         arm_calls_per_null_cell|loss   0.00000000    97
#> 31: false_events         arm_calls_per_null_cell|gain   0.00000000    97
#> 32: false_events        arm_calls_per_null_cell|cnloh   0.00000000    97
#> 33:       events      reportable_cell_events_per_cell   0.20000000    24
#> 34:       events reportable_cell_events_per_null_cell   0.00000000    97
#> 35:       events            cell_events_in_null_cells   0.00000000    97
#> 36:       events           expected_false_cell_events   0.00000000    24
#> 37:       events   expected_false_cell_event_fraction   0.00000000    24
#> 38:       events         expected_false_cell_events|A   0.00000000    24
#> 39:       events         expected_false_cell_events|X   0.00000000     0
#> 40:        calls expected_false_reportable_cell_calls   0.00000000    27
#> 41:       events             cell_events_q_below_0.05  24.00000000    24
#> 42:       events                    empirical_p_floor   0.01020408  3240
#> 43:       events                         pooled_calls 630.00000000 10206
#> 44:       events                     pooled_calls|knn 617.00000000  9720
#> 45:       events                    pooled_calls|type  13.00000000   486
#>          section                                 item        value     n
#>           <char>                               <char>        <num> <num>
#>                                                                                                                                                                                                                                                        note
#>                                                                                                                                                                                                                                                      <char>
#>  1:                                                                                                                                                                                                                                                    <NA>
#>  2:                                                                                                                                                                                                                                                    <NA>
#>  3:                                                                                                                                                                                                                                                    <NA>
#>  4:                                                                                                                                                                                                                                                    <NA>
#>  5:                                                                                                                                                                                                                                                    <NA>
#>  6:                                                                                                                                                                                                                     value = called rows, n = reportable
#>  7:                                                                                                                                                                                                                     value = called rows, n = reportable
#>  8:                                                                                                                                                                                                                     value = called rows, n = reportable
#>  9:                                                                                                                                                                                                                     value = called rows, n = reportable
#> 10:                                                                                                                                                                                                                     value = called rows, n = reportable
#> 11:                                                                                                                                                                                                                     value = called rows, n = reportable
#> 12:                                                                                                                                                                                                                     value = called rows, n = reportable
#> 13:                                                                                                                                                                                                                     value = called rows, n = reportable
#> 14:                                                                                                                                                                                                                     value = called rows, n = reportable
#> 15:                                                                                                                                                                                                                     value = called rows, n = reportable
#> 16:                                                                                                                                                                                                                     value = called rows, n = reportable
#> 17:                                                                                                                                                                                                                     value = called rows, n = reportable
#> 18:                                                                                                                                                                                                                                null rows, CV thresholds
#> 19:                                                                                                                                                                                                                                null rows, CV thresholds
#> 20:                                                                                                                                                                                                                                null rows, CV thresholds
#> 21:                                                                                                                                                                                                                                null rows, CV thresholds
#> 22:                                                                                                                                                                                                                                null rows, CV thresholds
#> 23:                                                                                                                                                                                                                                null rows, CV thresholds
#> 24:                                                                                                                                                                                                                                               max 1.089
#> 25:                                                                                                                                                                                                                  null rows passing the window gain rule
#> 26:                                                                                                                                                                                                                  null rows passing the window gain rule
#> 27:                                                                                                                                                                                                                  null rows passing the window gain rule
#> 28:                                                                                                                                                                                                                  null rows passing the window gain rule
#> 29:                                                                                                                                                                                                                                                    <NA>
#> 30:                                                                                                                                                                                                                                                    <NA>
#> 31:                                                                                                                                                                                                                                                    <NA>
#> 32:                                                                                                                                                                                                                                                    <NA>
#> 33:                                                                                                                                                                                                                                                    <NA>
#> 34:                                                                                                                                                                                                                                                    <NA>
#> 35:                                                                                                                                                                                                 n = null cells (selected on autosomes; chrX unscreened)
#> 36:                                                                                                      lower bound (null rate of the selected null cells x rows; chrX borrows the autosomal rate); n = cell events; per class x state: expected_false.tsv
#> 37:                                                                                                                                                                                                              expected false / cell events (lower bound)
#> 38:                                                                                                                                                                                                                              autosomes; n = cell events
#> 39:                                                                                                                                                                                                       X (borrowed autosomal null rate); n = cell events
#> 40:                                                                                                                                                                                                            lower bound; n = reportable called cell rows
#> 41: cell events whose top region has a row-level BH q below 0.05 (over 3240 tested per-cell rows, tail exponential); descriptive only: not a false discovery rate and not a filter (rows, not events; relative to the selected null cells; see event_fdr())
#> 42:                                                                                                                        largest 1 / (n_null + 1) of the null groups; n = tests m; with tail none a lone event's q cannot fall below ~ m x p_floor = 33.1
#> 43:                                                                                                                                                                                                                            called pool rows / pool rows
#> 44:                                                                                                                                                                                                                                kNN pools (one per cell)
#> 45:                                                                                                                                                                                                                           random pools within cell type
#>                                                                                                                                                                                                                                                        note
#>                                                                                                                                                                                                                                                      <char>
```

## Single-cell track plots

[`cell_tracks()`](https://ljwharbers.github.io/lasco/reference/cell_tracks.md)
collects, per cell, the data behind the calls: the depth log2 ratio (1
Mb and `agg` windows, plus the sizes of `bins`), the phased B-allele
fraction and the fitted copy-number segments (the cell’s events in
normal mode, its clone’s segments in tumour mode).
[`plot_cell_tracks()`](https://ljwharbers.github.io/lasco/reference/plot_cell_tracks.md)
plots one cell and
[`plot_cells_pdf()`](https://ljwharbers.github.io/lasco/reference/plot_cells_pdf.md)
writes many cells to a multi-page PDF, with one legend per page. The
figure shows the depth on the copy-number scale (each window’s log2
ratio converted to copies with the clone’s baseline and contrast) in one
window size chosen by the cell’s fragment count (1 Mb from 100,000
fragments, 5 Mb from 20,000, else 10 Mb, among the sizes the tracks
have; `bin` overrides it), the haplotype fraction (the fraction of the
cell’s molecule votes for haplotype A in each window; with
`orient = "clone"` A is the haplotype the cell’s clone favours, with
`"none"` haplotype A of the phasing input), the fitted copy number with
its nA:nB state in a lane above the depth panel (`labels`; on a male
chrX the copies, e.g. “2 (X)”) and a strip of the copies of the minor
allele. Windows above the copy-number axis are marked as triangles on
its top edge (`mark_clamped`); the line at the minor fraction is left
out for cells oriented to their clone (`mirror`). Points are coloured by
the call as in the copy-number heatmap, lighter where the cell inherits
the call from its clone without confirming it. `style = "classic"` draws
the log2 figure of lasco 0.2.2. They need the features with their allele
votes
([`cell_features()`](https://ljwharbers.github.io/lasco/reference/cell_features.md);
the result does not keep them) and the suggested packages ggplot2 and
patchwork (ggrastr, when installed, rasterises the points). For a
tumour-mode run,
[`clone_tracks()`](https://ljwharbers.github.io/lasco/reference/clone_tracks.md)
and
[`plot_clone_tracks()`](https://ljwharbers.github.io/lasco/reference/plot_clone_tracks.md)
draw the same figure for each clone pseudobulk from the result alone.

``` r

feat = cell_features(dir, cells = res$cells$cell, cell_meta = res$cells[, .(cell, cell_type)], method = "celltype",
                     sex = "female", centromeres = cen)
tr = cell_tracks(feat, res, bins = c(1e6, 5e6, 1e7))   # 10 Mb windows too, for shallow cells
plot_cell_tracks(tr, res$events$cell[1])
plot_cells_pdf(tr, file.path(tempdir(), "cells.pdf"), cells = unique(res$events$cell))
plot_cell_tracks(tr, res$events$cell[1], style = "classic")   # the log2 figure of lasco 0.2.2
```

On the command line, `plot_cells.R --run <output dir>` does the same for
a written run (one PDF per clone or depth stratum, see `--help`;
`--style classic` for the figure of 0.2.2, `--bin` for a fixed window
size, `--labels off` and `--mirror on|off` for the state labels and the
minor fraction’s line). For a tumour-mode run it also writes the
copy-number heatmaps of the clones and of all cells,
`cn_heatmap_clones.pdf` and `cn_heatmap_cells.pdf` (`--heatmap off`
leaves them out), and the tracks of every clone pseudobulk,
`clone_profiles.pdf` (`--clone-profiles off` leaves it out).

## Copy-number heatmap

[`plot_cn_heatmap()`](https://ljwharbers.github.io/lasco/reference/plot_cn_heatmap.md)
draws a tumour-mode result with one row per clone or per cell: the total
copy number relative to the chromosome’s baseline, and the copies of the
minor allele as a strip under each row or as a second panel
(`loh = "strip"`, `"panel"`, `"none"`; `"auto"` picks the strip up to 60
rows). The two neutrals differ: light grey for two copies in total, a
darker grey for one minor copy; haploid chromosomes (a male chrX) are
left white in the minor-allele panel, and the key says that their copies
are one fewer than it shows. Calls inherited from the clone but not
confirmed in the cell are drawn lighter, with a second key row for those
tones. The lines between the clones of the cell heatmap have a white
casing (`group_line_colour`, `group_line_casing`). It needs ggplot2 and
patchwork.

``` r

tum = read_lasco("results/tumour/caller")                   # a tumour-mode run
plot_cn_heatmap(tum)                                        # clones, minor-allele strip
plot_cn_heatmap(tum, level = "cell", min_frag = 50000)      # cells, minor-allele panel
hd = cn_heatmap_data(tum, level = "cell")                   # the segments and row order behind it
```

## Two routes: command line or R

Phasing site selection and extraction run on the command line; from the
cell metadata to the track plots every step runs on the command line or
in R, and the MEDICC2 input is written in R. The package ships two
scripts, `call_scn.R`
([`call_scn()`](https://ljwharbers.github.io/lasco/reference/call_scn.md) +
[`write_lasco()`](https://ljwharbers.github.io/lasco/reference/write_lasco.md))
and `plot_cells.R`
([`cell_tracks()`](https://ljwharbers.github.io/lasco/reference/cell_tracks.md) +
[`plot_cells_pdf()`](https://ljwharbers.github.io/lasco/reference/plot_cells_pdf.md)).
They are on the PATH in the container and in a conda environment built
from a checkout with the `install` line of the README; otherwise run
them with `Rscript <path>`, the path being

``` r

system.file("scripts", "call_scn.R", package = "lasco")
#> [1] "/home/runner/work/_temp/Library/lasco/scripts/call_scn.R"
```

(and `"plot_cells.R"` for the other).

| step | command line | R |
|----|----|----|
| phasing site selection | `lasco select-hets`, `lasco hybrid-phase` | command line only |
| extraction | `lasco run`, `lasco combine`, `lasco alleles-cdna` / `lasco merge-cdna` | command line only |
| cell metadata | a tab-separated file written with any tool, or the `cell_meta.tsv` of `lasco combine` | [`make_cell_meta()`](https://ljwharbers.github.io/lasco/reference/make_cell_meta.md) |
| calling | `call_scn.R` | [`call_scn()`](https://ljwharbers.github.io/lasco/reference/call_scn.md) + [`write_lasco()`](https://ljwharbers.github.io/lasco/reference/write_lasco.md) |
| sample yaml | `call_scn.R --config <yaml> --sample <key>` | [`read_config()`](https://ljwharbers.github.io/lasco/reference/read_config.md) + [`cli_sample()`](https://ljwharbers.github.io/lasco/reference/cli_sample.md) |
| caller parameters | `--caller-config` and the override flags (`--seed`, `--phase-span`, …) | [`caller_params()`](https://ljwharbers.github.io/lasco/reference/caller_params.md) |
| cDNA support of clone events | `call_scn.R --cdna` | [`cdna_support()`](https://ljwharbers.github.io/lasco/reference/cdna_support.md) |
| track plots | `plot_cells.R --run <dir>` | [`cell_tracks()`](https://ljwharbers.github.io/lasco/reference/cell_tracks.md) + [`plot_cells_pdf()`](https://ljwharbers.github.io/lasco/reference/plot_cells_pdf.md) |
| clone track plots (tumour mode) | `plot_cells.R --run <dir>` | [`clone_tracks()`](https://ljwharbers.github.io/lasco/reference/clone_tracks.md) + [`plot_clones_pdf()`](https://ljwharbers.github.io/lasco/reference/plot_clones_pdf.md) |
| copy-number heatmaps (tumour mode) | `plot_cells.R --run <dir>` | [`plot_cn_heatmap()`](https://ljwharbers.github.io/lasco/reference/plot_cn_heatmap.md) |
| reading a written run | – | [`read_lasco()`](https://ljwharbers.github.io/lasco/reference/read_lasco.md) |
| MEDICC2 input | R only | [`medicc2_pieces()`](https://ljwharbers.github.io/lasco/reference/medicc2_pieces.md), [`orient_clone_states()`](https://ljwharbers.github.io/lasco/reference/orient_clone_states.md), [`medicc2_table()`](https://ljwharbers.github.io/lasco/reference/medicc2_table.md) |

``` bash
call_scn.R --dir results/sample/extract --out results/sample/caller --sex female --mode normal \
    --cell-meta cell_meta.tsv --null-cells select
call_scn.R --dir results/tumour/extract --out results/tumour/caller --sex male --mode tumour \
    --events "20q_gain=chr20:28000000-;3p_loss=chr3:1-90000000"
plot_cells.R --run results/tumour/caller
call_scn.R --help
```

Both routes write the same files, which read back with
[`read_lasco()`](https://ljwharbers.github.io/lasco/reference/read_lasco.md).
`plot_cells.R` also works on a run written from R: it takes the
extraction directory, the sex and the centromere table from the `dir:`,
`sex:` and `centromeres:` lines of the run’s `NOTES.md`, which
[`call_scn()`](https://ljwharbers.github.io/lasco/reference/call_scn.md)
records and
[`write_lasco()`](https://ljwharbers.github.io/lasco/reference/write_lasco.md)
writes (a centromere table given in R as a table, not a path, is passed
with `--centromeres`). A run given the path of a features .rds reads
that file again (its `features:` line), as long as the file is unchanged
since the run (size and modification time, the `features_file:` line); a
run given a features object in R records `features: computed`, and its
features are recomputed (with `centromeres: table`, give
`--centromeres`). So you can switch from the command line to R at any
step.

## Parameters

[`caller_params()`](https://ljwharbers.github.io/lasco/reference/caller_params.md)
reads the parameter file shipped with the package
(`inst/config/caller.yaml`, one key per
[`caller_defaults()`](https://ljwharbers.github.io/lasco/reference/caller_defaults.md)
entry plus `normal:` / `tumour:` blocks). To change a value, copy the
file, edit it and pass it with `--caller-config` (or
`caller_params(file = ...)` in R). Every run writes the values it used
to `params.yaml`, which reads back with
[`caller_params()`](https://ljwharbers.github.io/lasco/reference/caller_params.md).

``` r

p = caller_params()
p[c("null_q", "eps", "mol_gap", "strata_breaks")]
#> $null_q
#> [1] 0.999
#> 
#> $eps
#> [1] 0.02
#> 
#> $mol_gap
#> [1] 2000
#> 
#> $strata_breaks
#> [1] 20000 50000
```

The defaults were calibrated on SPLONGGET normal-tissue and tumour
samples: the one-copy depth shifts (`shifts`) on depth-only spike-ins
into normal cells, `null_q` at 1 false call per 1,000 null cell-regions.
The depth strata (`strata_breaks`, clean fragments per cell) separate
cells whose power differs; with much deeper or shallower data, move
them.

## Tumour mode

Tumour mode needs read-phased alleles (the allele votes drive the clone
discovery). Phase blocks of longphase are not oriented between blocks;
the caller orients them per clone. Optional inputs: cells known to be
normal (`flat` in the cell metadata), groups for the block orientation
(`groups`, e.g. spatial regions), known events (`events`, reported as
their own regions) and multiplet probabilities (`multiplets`).

When you know the normal cells (e.g. from a matched RNA annotation),
flag them as `flat`: they set the input depth and allelic null (the
reference pool is always the normal clone the caller finds). Without
them, as in the run below, the null is fitted on cells the caller
selects, which is weaker (the run warns; see
[`vignette("lasco-calling-details")`](https://ljwharbers.github.io/lasco/articles/lasco-calling-details.md)).

``` r

res_t = call_scn("results/tumour/extract", mode = "tumour", sex = "male",
                 events = c(`20q_gain` = "chr20:28000000-"))
res_t$clones
head(res_t$segments)
```

The clone tables (`clones`, `segments`, `assignments`) are described in
[`vignette("lasco-outputs")`](https://ljwharbers.github.io/lasco/articles/lasco-outputs.md).
MEDICC2 trees of the clones:
[`medicc2_pieces()`](https://ljwharbers.github.io/lasco/reference/medicc2_pieces.md)
cuts the clone segments into common pieces,
[`orient_clone_states()`](https://ljwharbers.github.io/lasco/reference/orient_clone_states.md)
assigns each clone’s allele-specific copy numbers (`cn_a`, `cn_b`) from
the molecule votes of the features, and
[`medicc2_table()`](https://ljwharbers.github.io/lasco/reference/medicc2_table.md)
makes MEDICC2’s input table (write it yourself):

``` r

feat = cell_features("results/tumour/extract", method = "model", sex = "male")
res_t = call_scn("results/tumour/extract", mode = "tumour", features = feat)
pcs = medicc2_pieces(res_t$segments, res_t$clones)
ori = orient_clone_states(pcs, feat, res_t$assignments, res_t$clones)
data.table::fwrite(medicc2_table(ori), "medicc2_input.tsv", sep = "\t")
```
