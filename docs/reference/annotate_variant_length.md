# Adds an annotation to the input musica's variant table with length of each variant

The `Variant_Length` column is 1 for SBS and 2 for DBS. For indels it is
the number of inserted bases (positive) or deleted bases (negative), so
an insertion of `AT` is 2 and a deletion of `ATG` is -3. Other variant
types get `NA`.

## Usage

``` r
annotate_variant_length(musica)
```

## Arguments

- musica:

  Input samples

## Value

None

## Examples

``` r
data(musica)
annotate_variant_length(musica)
musica
#> An object of class "musica"
#> Slot "variants":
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
#>       Variant_Type Variant_Length
#>             <char>          <num>
#>    1:          SBS              1
#>    2:          SBS              1
#>    3:          SBS              1
#>    4:          SBS              1
#>    5:          DEL             -2
#>   ---                            
#> 4162:          SBS              1
#> 4163:          SBS              1
#> 4164:          SBS              1
#> 4165:          SBS              1
#> 4166:          SBS              1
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
