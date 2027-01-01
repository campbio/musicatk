# Extract count tables list from a musica object

Extract count tables list from a musica object

## Usage

``` r
extract_count_tables(musica)
```

## Arguments

- musica:

  A
  [`musica`](https://campbio.github.io/musicatk/reference/musica-class.md)
  object.

## Value

List of count tables objects

## Examples

``` r
data(musica)
extract_count_tables(musica)
#> $SBS96
#> Count_Table:  SBS96 
#> Motifs: 96 
#> Samples: 12 
#>  
#> **Annotations: 
#>            motif mutation context
#> C>A_ACA C>A_ACA      C>A     ACA
#> C>A_ACC C>A_ACC      C>A     ACC
#> C>A_ACG C>A_ACG      C>A     ACG
#> C>A_ACT C>A_ACT      C>A     ACT
#> C>A_CCA C>A_CCA      C>A     CCA
#> C>A_CCC C>A_CCC      C>A     CCC
#> 7           ...      ...     ... 
#> 
#> **Features: 
#>    mutation
#> 1  C>A_TCT
#> 2  C>A_CCA
#> 3  C>A_CCA
#> 4  C>A_GCA
#> 5  C>A_GCA
#> 6  C>A_TCA
#> 7      ... 
#> 
#> **Types: 
#>  SBS
#>  
#> **Color Variable: 
#>  mutation
#>  
#> **Color Mapping: 
#>  #5ABCEBFF
#>  #050708FF
#>  #D33C32FF
#>  #CBCACBFF
#>  #ABCD72FF
#>  #E7C9C6FF
#>  
#> **Descriptions: 
#>  Single Base Substitution table with one base upstream and downstream
#> 
```
