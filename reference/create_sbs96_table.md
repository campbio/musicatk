# Uses a genome object to find context and generate standard SBS96 tables

Uses a genome object to find context and generate standard SBS96 tables

## Usage

``` r
create_sbs96_table(musica, g, overwrite = FALSE)
```

## Arguments

- musica:

  A
  [`musica`](https://campbio.github.io/musicatk/reference/musica-class.md)
  object.

- g:

  A [BSgenome](https://rdrr.io/pkg/BSgenome/man/BSgenome-class.html)
  object indicating which genome reference the variants and their
  coordinates were derived from, or `NULL` for the genome of each
  sample's recorded build (see
  [`build_standard_table`](https://campbio.github.io/musicatk/reference/build_standard_table.md)).

- overwrite:

  Overwrite existing count table

## Value

Returns the created SBS96 count table object
