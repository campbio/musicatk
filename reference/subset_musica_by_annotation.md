# Creates a new musica object subsetted to only one value of a sample annotation

Creates a new musica object subsetted to only one value of a sample
annotation

## Usage

``` r
subset_musica_by_annotation(musica, annot_col, annot_names)
```

## Arguments

- musica:

  A
  [`musica`](https://campbio.github.io/musicatk/reference/musica-class.md)
  object.

- annot_col:

  Annotation class to use for subsetting

- annot_names:

  Annotational value to subset to

## Value

Returns a new musica object with sample annotations, count tables,
variants, and the exposures of stored results subsetted to only contain
samples of the specified annotation type

## Examples

``` r
data(musica_sbs96)
annot <- read.table(system.file("extdata", "sample_annotations.txt",
  package = "musicatk"
), sep = "\t", header = TRUE)

# Add the annotations, matching the Sample_Names column to the samples
musica_sbs96 <- add_samp_annot(musica_sbs96, annot, "Sample_Names")

musica_sbs96 <- subset_musica_by_annotation(
  musica_sbs96, "Tumor_Subtypes",
  "Lung"
)
```
