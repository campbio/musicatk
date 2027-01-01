# Get or set the genome build of each sample

A
[`musica`](https://campbio.github.io/musicatk/reference/musica-class.md)
object records the genome build its variants are on, for each sample.
[`create_musica_from_variants`](https://campbio.github.io/musicatk/reference/create_musica_from_variants.md)
records the build of its `genome`.
[`build_standard_table`](https://campbio.github.io/musicatk/reference/build_standard_table.md),
[`add_flank_to_variants`](https://campbio.github.io/musicatk/reference/add_flank_to_variants.md),
[`annotate_transcript_strand`](https://campbio.github.io/musicatk/reference/annotate_transcript_strand.md)
and
[`annotate_replication_strand`](https://campbio.github.io/musicatk/reference/annotate_replication_strand.md)
use the recorded build when no build is given, and stop when the given
one differs from it.
[`create_musica_from_counts`](https://campbio.github.io/musicatk/reference/create_musica_from_counts.md)
records no build.

## Usage

``` r
genome_build(object)

# S4 method for class 'musica'
genome_build(object)

genome_build(musica) <- value

# S4 method for class 'musica'
genome_build(musica) <- value

# S4 method for class 'musica'
updateObject(object, ..., verbose = FALSE)

# S4 method for class 'full_benchmark'
updateObject(object, ..., verbose = FALSE)
```

## Arguments

- object:

  A
  [`musica`](https://campbio.github.io/musicatk/reference/musica-class.md)
  object, or for
  [`updateObject()`](https://rdrr.io/pkg/BiocGenerics/man/updateObject.html),
  a
  [`musica`](https://campbio.github.io/musicatk/reference/musica-class.md)
  or
  [`full_benchmark`](https://campbio.github.io/musicatk/reference/full_benchmark-class.md)
  object.

- musica:

  A
  [`musica`](https://campbio.github.io/musicatk/reference/musica-class.md)
  object.

- value:

  One build for every sample, or one per sample. Builds named by sample
  are matched to the samples by name; unnamed ones are taken in the
  order of
  [`sample_names`](https://campbio.github.io/musicatk/reference/sample_names.md).
  `NA` records no build.

- ...:

  Passed to
  [`updateObject()`](https://rdrr.io/pkg/BiocGenerics/man/updateObject.html)
  for the object's parts.

- verbose:

  Whether to say what is updated.

## Value

`genome_build()` gives a character vector with the build of each sample,
named by sample, with `NA` where no build is recorded.
[`updateObject()`](https://rdrr.io/pkg/BiocGenerics/man/updateObject.html)
gives the updated object.

## Details

Known builds are stored by their UCSC names, so `"GRCh38"`, `"38"` and
`"HG38"` are stored as `"hg38"`; see
[`select_genome`](https://campbio.github.io/musicatk/reference/select_genome.md)
for the names it accepts. Other names, such as `"hs1"`, are stored as
given. A given build is compared with the recorded one only when both
are hg19, hg38, mm9 or mm10, as other builds can go by several names.

Objects saved with versions of musicatk before 2.7.34 don't hold a
build. `genome_build()` gives `NA` for their samples, and they are
updated, with no build recorded, the first time a musicatk function
changes or subsets them.
[`updateObject()`](https://rdrr.io/pkg/BiocGenerics/man/updateObject.html)
updates them explicitly, as well as the ground truth of a
[`full_benchmark`](https://campbio.github.io/musicatk/reference/full_benchmark-class.md).
Update such an object before saving it unchanged with
[`saveRDS()`](https://rdrr.io/pkg/BiocGenerics/man/saveRDS.html), as
Bioconductor's
[`saveRDS()`](https://rdrr.io/pkg/BiocGenerics/man/saveRDS.html) stops
on it.

## See also

[`supported_genomes`](https://campbio.github.io/musicatk/reference/supported_genomes.md)
for the builds that musicatk can use by name.

## Examples

``` r
data(musica)
genome_build(musica)
#> TCGA-95-7944-01A-11D-2184-08 TCGA-95-7562-01A-11D-2238-08 
#>                       "hg38"                       "hg38" 
#> TCGA-92-8065-01A-11D-2244-08 TCGA-91-6830-01A-11D-1945-08 
#>                       "hg38"                       "hg38" 
#> TCGA-55-A48Y-01A-11D-A24D-08 TCGA-44-6774-01A-21D-1855-08 
#>                       "hg38"                       "hg38" 
#> TCGA-44-2655-01A-01D-1553-08 TCGA-22-5472-01A-01D-1632-08 
#>                       "hg38"                       "hg38" 
#> TCGA-BF-A1PX-01A-12D-A19A-08 TCGA-EB-A3XD-01A-22D-A23B-08 
#>                       "hg38"                       "hg38" 
#> TCGA-EB-A41B-01A-11D-A24R-08 TCGA-ER-A3PL-06A-11D-A23B-08 
#>                       "hg38"                       "hg38" 

# The build of every sample
genome_build(musica) <- "GRCh38"

# The build of each sample, matched by name
builds <- rep("hg38", length(sample_names(musica)))
names(builds) <- sample_names(musica)
genome_build(musica) <- builds
```
