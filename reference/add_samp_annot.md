# Add sample annotations from a table

Adds the columns of a table, such as one read from an annotation file,
as sample annotations. Rows are matched to the samples in the
[`musica`](https://campbio.github.io/musicatk/reference/musica-class.md)
object by name, so they can be in any order, and the samples keep their
order. Rows for samples that aren't in the object are ignored. Samples
without a row get `NA`, with a warning. An annotation that already
exists is replaced.

## Usage

``` r
add_samp_annot(musica, annotations, sample_column, convert = FALSE)
```

## Arguments

- musica:

  A
  [`musica`](https://campbio.github.io/musicatk/reference/musica-class.md)
  object.

- annotations:

  A `data.frame` with one row per sample: a column of sample names and
  one column per annotation.

- sample_column:

  The name of the column in `annotations` that contains the sample
  names. They must match
  [`sample_names`](https://campbio.github.io/musicatk/reference/sample_names.md).

- convert:

  If `TRUE`, every character column other than `sample_column` is
  converted to logical, integer, numeric or character with
  [`type.convert`](https://rdrr.io/r/utils/type.convert.html), as
  [`read.table`](https://rdrr.io/r/utils/read.table.html) does. Use it
  on a table read with `colClasses = "character"`, which keeps sample
  names such as `"001"` as they are in the file, where `read.table`
  would read them as numbers, so `"001"` would become 1. Default
  `FALSE`.

## Value

The
[`musica`](https://campbio.github.io/musicatk/reference/musica-class.md)
object with every other column of `annotations` added to its sample
annotations.

## See also

[`samp_annot`](https://campbio.github.io/musicatk/reference/samp_annot.md)
to add a single annotation vector that is already in the order of the
samples.

## Examples

``` r
data(musica_sbs96)
annot <- read.table(system.file("extdata", "sample_annotations.txt",
  package = "musicatk"
), sep = "\t", header = TRUE)

# Add the annotations, matching the Sample_Names column to the samples
musica_sbs96 <- add_samp_annot(musica_sbs96, annot, "Sample_Names")

# View the sample annotations
samp_annot(musica_sbs96)
#>                         Samples Tumor_Subtypes
#> 1  TCGA-95-7944-01A-11D-2184-08           Lung
#> 2  TCGA-95-7562-01A-11D-2238-08           Lung
#> 3  TCGA-92-8065-01A-11D-2244-08           Lung
#> 4  TCGA-91-6830-01A-11D-1945-08           Lung
#> 5  TCGA-55-A48Y-01A-11D-A24D-08           Lung
#> 6  TCGA-44-6774-01A-21D-1855-08           Lung
#> 7  TCGA-44-2655-01A-01D-1553-08           Lung
#> 8  TCGA-22-5472-01A-01D-1632-08           Lung
#> 9  TCGA-BF-A1PX-01A-12D-A19A-08           Skin
#> 10 TCGA-EB-A3XD-01A-22D-A23B-08           Skin
#> 11 TCGA-EB-A41B-01A-11D-A24R-08           Skin
#> 12 TCGA-ER-A3PL-06A-11D-A23B-08           Skin
```
