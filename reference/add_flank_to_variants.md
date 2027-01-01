# Uses a genome object to find context and add it to the variant table

Uses a genome object to find context and add it to the variant table

## Usage

``` r
add_flank_to_variants(
  musica,
  g = NULL,
  flank_start,
  flank_end,
  build_table = TRUE,
  overwrite = FALSE
)
```

## Arguments

- musica:

  Input samples

- g:

  A [BSgenome](https://rdrr.io/pkg/BSgenome/man/BSgenome-class.html)
  object indicating which genome reference the variants and their
  coordinates were derived from. `NULL` (the default) uses
  [`select_genome`](https://campbio.github.io/musicatk/reference/select_genome.md)
  of the build recorded for the samples (see
  [`genome_build`](https://campbio.github.io/musicatk/reference/genome_build.md));
  samples recorded on several builds each use the genome of their own
  build. A BSgenome on another build than the recorded one gives an
  error, and so does any BSgenome for samples on several builds.
  Chromosome names that aren't in the genome, such as NCBI-style `"1"`
  against UCSC's `"chr1"`, are mapped to its naming style, with a
  message.

- flank_start:

  Start of flank area to add, can be positive or negative

- flank_end:

  End of flank area to add, can be positive or negative

- build_table:

  Automatically build a table using the annotation and add

- overwrite:

  Overwrite existing count table

## Value

None it to the musica

## Examples

``` r
data(musica_sbs96_tiny)
g <- select_genome("hg38")
add_flank_to_variants(musica_sbs96_tiny, g, 1, 2)
add_flank_to_variants(musica_sbs96_tiny, g, -2, -1)

# The genome of the build recorded for the samples
add_flank_to_variants(musica_sbs96_tiny,
  flank_start = 1, flank_end = 2,
  overwrite = TRUE
)
#> Warning: Overwriting counts table: rflank_1_to_2
```
