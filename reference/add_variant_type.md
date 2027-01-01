# Generates a variant type table

Generates a variant type table

## Usage

``` r
add_variant_type(tab)
```

## Arguments

- tab:

  Input variant table

## Value

Returns the inputted variant table with variant type ("SBS", "DBS",
"MNV", "INS", "DEL") added as an appended "Variant_Type" column

## Examples

``` r
data(musica)
variants <- variants(musica)
musicatk:::add_variant_type(variants)
#>          chr     start       end    ref    alt                       sample
#>       <char>     <int>     <int> <char> <char>                       <fctr>
#>    1:   chr1   6136527   6136527      C      A TCGA-22-5472-01A-01D-1632-08
#>    2:   chr1   6532714   6532714      G      T TCGA-22-5472-01A-01D-1632-08
#>    3:   chr1   6588760   6588760      G      T TCGA-22-5472-01A-01D-1632-08
#>    4:   chr1   9731828   9731828      C      A TCGA-22-5472-01A-01D-1632-08
#>    5:   chr1  12345374  12345375     AC      - TCGA-22-5472-01A-01D-1632-08
#>   ---                                                                      
#> 4162:  chr20  32797195  32797195      C      T TCGA-95-7944-01A-11D-2184-08
#> 4163:  chr21  41437043  41437043      G      A TCGA-95-7944-01A-11D-2184-08
#> 4164:  chr22  22901081  22901081      G      A TCGA-95-7944-01A-11D-2184-08
#> 4165:  chr22  50210721  50210721      G      A TCGA-95-7944-01A-11D-2184-08
#> 4166:   chrX 135051766 135051766      C      G TCGA-95-7944-01A-11D-2184-08
#>       Variant_Type
#>             <char>
#>    1:          SBS
#>    2:          SBS
#>    3:          SBS
#>    4:          SBS
#>    5:          DEL
#>   ---             
#> 4162:          SBS
#> 4163:          SBS
#> 4164:          SBS
#> 4165:          SBS
#> 4166:          SBS
```
