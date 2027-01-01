# Uses a genome object to find context and generate standard SBS192 table using transcript strand

Uses a genome object to find context and generate standard SBS192 table
using transcript strand

## Usage

``` r
create_sbs192_table(musica, g, strand_type, overwrite = FALSE)
```

## Arguments

- musica:

  Input samples

- g:

  A [BSgenome](https://rdrr.io/pkg/BSgenome/man/BSgenome-class.html)
  object indicating which genome reference the variants and their
  coordinates were derived from, or `NULL` for the genome of each
  sample's recorded build (see
  [`build_standard_table`](https://campbio.github.io/musicatk/reference/build_standard_table.md)).

- strand_type:

  Transcript_Strand or Replication_Strand

- overwrite:

  Overwrite existing count table

## Value

Returns the created SBS192 count table object built using either
transcript strand or replication strand
