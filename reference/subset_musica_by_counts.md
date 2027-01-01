# Creates a new musica subsetted to only samples with enough variants

Creates a new musica subsetted to only samples with enough variants

## Usage

``` r
subset_musica_by_counts(musica, table_name, num_counts)
```

## Arguments

- musica:

  A
  [`musica`](https://campbio.github.io/musicatk/reference/musica-class.md)
  object.

- table_name:

  Name of table used for subsetting

- num_counts:

  Minimum sum count value to drop samples

## Value

Returns a new musica object with sample annotations, count tables,
variants, and the exposures of stored results subsetted to only contain
samples with the specified minimum number of counts (column sums) in the
specified table

## Examples

``` r
data(musica_sbs96)
subset_musica_by_counts(musica_sbs96, "SBS96", 20)
#> An object of class "musica"
#> Slot "variants":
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
#> 
#> Slot "count_tables":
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
#> 
#> Slot "sample_annotations":
#>                         Samples
#> 1  TCGA-95-7944-01A-11D-2184-08
#> 2  TCGA-95-7562-01A-11D-2238-08
#> 3  TCGA-92-8065-01A-11D-2244-08
#> 4  TCGA-91-6830-01A-11D-1945-08
#> 5  TCGA-55-A48Y-01A-11D-A24D-08
#> 6  TCGA-44-6774-01A-21D-1855-08
#> 7  TCGA-44-2655-01A-01D-1553-08
#> 8  TCGA-22-5472-01A-01D-1632-08
#> 9  TCGA-BF-A1PX-01A-12D-A19A-08
#> 10 TCGA-EB-A3XD-01A-22D-A23B-08
#> 11 TCGA-EB-A41B-01A-11D-A24R-08
#> 12 TCGA-ER-A3PL-06A-11D-A23B-08
#> 
#> Slot "result_list":
#> List of length 0
#> 
#> Slot "genome_build":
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
#> 
```
