# Extract variants from a maf object

Add description

## Usage

``` r
extract_variants_from_maf(maf, extra_fields = NULL)
```

## Arguments

- maf:

  MAF object loaded by read.maf() from the 'maftools' package

- extra_fields:

  Optionally extract additional columns from the maf object. Default
  `NULL`.

## Value

Returns a data.table of variants from a maf which can be used to create
a `musica` object.

## Examples

``` r
maf_file <- system.file("extdata", "public_TCGA_lung.maf",
  package = "musicatk"
)
library(maftools)
maf <- read.maf(maf_file)
#> -Reading
#> -Validating
#> -Silent variants: 531 
#> -Summarizing
#> --Possible FLAGS among top ten genes:
#>   MUC16
#>   SYNE1
#>   TTN
#> -Processing clinical data
#> --Missing clinical data
#> -Finished in 0.041s elapsed (0.041s cpu) 
variants <- extract_variants_from_maf(maf = maf)
```
