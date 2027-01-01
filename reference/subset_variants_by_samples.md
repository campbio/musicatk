# Return sample from musica_variant object

Return sample from musica_variant object

## Usage

``` r
subset_variants_by_samples(musica, sample_name)
```

## Arguments

- musica:

  A
  [`musica`](https://campbio.github.io/musicatk/reference/musica-class.md)
  object.

- sample_name:

  A character vector of one or more sample names to subset by

## Value

Returns the variants of the samples in `sample_name`

## Examples

``` r
data(musica)
subset_variants_by_samples(musica, "TCGA-92-8065-01A-11D-2244-08")
#>         chr     start       end    ref    alt                       sample
#>      <char>     <int>     <int> <char> <char>                       <fctr>
#>   1:   chr1    970737    970737      G      C TCGA-92-8065-01A-11D-2244-08
#>   2:   chr1   2592905   2592905      G      C TCGA-92-8065-01A-11D-2244-08
#>   3:   chr1  13224973  13224973      C      G TCGA-92-8065-01A-11D-2244-08
#>   4:   chr1  13782141  13782141      C      T TCGA-92-8065-01A-11D-2244-08
#>   5:   chr1  16969797  16969797      G      A TCGA-92-8065-01A-11D-2244-08
#>  ---                                                                      
#> 282:  chr20  63692828  63692828      G      A TCGA-92-8065-01A-11D-2244-08
#> 283:  chr22  30019909  30019909      G      A TCGA-92-8065-01A-11D-2244-08
#> 284:   chrX  70259292  70259292      G      T TCGA-92-8065-01A-11D-2244-08
#> 285:   chrX 107794292 107794292      C      T TCGA-92-8065-01A-11D-2244-08
#> 286:   chrX 138632889 138632889      C      G TCGA-92-8065-01A-11D-2244-08
#>      Variant_Type
#>            <char>
#>   1:          SBS
#>   2:          SBS
#>   3:          SBS
#>   4:          SBS
#>   5:          SBS
#>  ---             
#> 282:          SBS
#> 283:          SBS
#> 284:          SBS
#> 285:          SBS
#> 286:          SBS
```
