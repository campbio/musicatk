# Subsets a variant table based on Variant Type

Subsets a variant table based on Variant Type

## Usage

``` r
subset_variant_by_type(tab, type)
```

## Arguments

- tab:

  Input variant table

- type:

  Variant type to return e.g. "SBS", "INS", "DEL", "DBS"

## Value

Returns the input variant table subsetted to only contain variants of
the specified variant type

## Examples

``` r
data(musica)
annotate_variant_type(musica)
subset_variant_by_type(variants(musica), "SBS")
#>          chr     start       end    ref    alt                       sample
#>       <char>     <int>     <int> <char> <char>                       <fctr>
#>    1:   chr1   6136527   6136527      C      A TCGA-22-5472-01A-01D-1632-08
#>    2:   chr1   6532714   6532714      G      T TCGA-22-5472-01A-01D-1632-08
#>    3:   chr1   6588760   6588760      G      T TCGA-22-5472-01A-01D-1632-08
#>    4:   chr1   9731828   9731828      C      A TCGA-22-5472-01A-01D-1632-08
#>    5:   chr1  12777173  12777173      G      T TCGA-22-5472-01A-01D-1632-08
#>   ---                                                                      
#> 4010:  chr20  32797195  32797195      C      T TCGA-95-7944-01A-11D-2184-08
#> 4011:  chr21  41437043  41437043      G      A TCGA-95-7944-01A-11D-2184-08
#> 4012:  chr22  22901081  22901081      G      A TCGA-95-7944-01A-11D-2184-08
#> 4013:  chr22  50210721  50210721      G      A TCGA-95-7944-01A-11D-2184-08
#> 4014:   chrX 135051766 135051766      C      G TCGA-95-7944-01A-11D-2184-08
#>       Variant_Type
#>             <char>
#>    1:          SBS
#>    2:          SBS
#>    3:          SBS
#>    4:          SBS
#>    5:          SBS
#>   ---             
#> 4010:          SBS
#> 4011:          SBS
#> 4012:          SBS
#> 4013:          SBS
#> 4014:          SBS
```
