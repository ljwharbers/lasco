# Write the tracks of every clone to a PDF

One page per clone
([`plot_clone_tracks()`](https://ljwharbers.github.io/lasco/reference/plot_clone_tracks.md))
with the colour legend under it, on the devices of
[`plot_cells_pdf()`](https://ljwharbers.github.io/lasco/reference/plot_cells_pdf.md).

## Usage

``` r
plot_clones_pdf(
  tracks,
  file,
  clones = tracks$meta$clone,
  width = 14,
  height = 5,
  ...
)
```

## Arguments

- tracks:

  [`clone_tracks()`](https://ljwharbers.github.io/lasco/reference/clone_tracks.md)
  output

- file:

  PDF path

- clones:

  clones (default all clones of the tracks)

- width, height:

  page size (inches)

- ...:

  passed to
  [`plot_clone_tracks()`](https://ljwharbers.github.io/lasco/reference/plot_clone_tracks.md)

## Value

`file`, invisibly

## See also

[`clone_tracks()`](https://ljwharbers.github.io/lasco/reference/clone_tracks.md)
