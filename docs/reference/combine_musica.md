# Combine musica objects

Combines the samples of two or more musica objects into one, keeping the
genome build recorded for each sample. Data called on different builds,
for example TCGA calls on hg19 and other data on hg38, can then be
annotated, counted and analyzed together: the functions that need a
reference genome use each sample's own build (see
[`genome_build`](https://www.camplab.net/musicatk/reference/genome_build.md)).

## Usage

``` r
combine_musica(...)
```

## Arguments

- ...:

  Two or more
  [`musica`](https://www.camplab.net/musicatk/reference/musica-class.md)
  objects, or a single list (or `SimpleList`) of them.

## Value

A [`musica`](https://www.camplab.net/musicatk/reference/musica-class.md)
object with the samples of all the objects.

## Details

The samples are kept in the order given: those of the first object, then
those of the second, and so on. Sample names must be unique across the
objects. Samples that are in more than one object stop the function:
rename them in the input data and create the objects again.

Variants and sample annotations are stacked. A variant or annotation
column that only some objects have is kept, with `NA` for the samples of
the other objects. A column must have the same class in every object,
such as `Date` or `logical`, though integer and double numbers, or text
and factors, can be combined. Change a column with
[`variants`](https://www.camplab.net/musicatk/reference/variants.md)`<-`
or
[`samp_annot`](https://www.camplab.net/musicatk/reference/samp_annot.md)`<-`
first.

A count table is kept when every object has a table of that name, with
the counts of all the samples side by side. Such a table must have the
same motifs, in the same order, and the same annotation and colors in
every object. Tables that only some objects have are dropped, with a
message.

Samples whose object records no genome build, such as objects saved by
musicatk before version 2.7.34, have no build in the combined object
either. When the other samples are on one build, functions that need a
genome use that build for them too, so a message names such objects: set
their build with
[`genome_build`](https://www.camplab.net/musicatk/reference/genome_build.md)`<-`
if it differs.

Stored results, such as discovered signatures and their exposures, are
dropped, with a message. Run discovery or prediction again on the
combined object.

An object without variants, such as one from
[`create_musica_from_counts`](https://www.camplab.net/musicatk/reference/create_musica_from_counts.md),
gives samples that have counts but no variants. Rebuilding a table of
the combined object with `overwrite = TRUE` would give those samples
zero counts.

## See also

[`genome_build`](https://www.camplab.net/musicatk/reference/genome_build.md)
for the build of each sample.

## Examples

``` r
# Create a musica object from the lung tumors in a MAF file
lung_maf <- system.file("extdata", "public_TCGA_lung.maf",
  package = "musicatk"
)
lung_variants <- extract_variants_from_maf_file(lung_maf)
g <- select_genome("hg38")
lung_musica <- create_musica_from_variants(lung_variants, g)
#> Checking that chromosomes in the 'variant' object match chromosomes in the 'genome' object.
#> Checking that the reference bases in the 'variant' object match the reference bases in the 'genome' object.
#> Standardizing INS/DEL style
#> Removing 3 complex variants whose first base differs between the reference and alternate alleles
#> Converting adjacent SBS into DBS
#> 18 pairs of adjacent SBS converted to DBS

# Create another from the melanoma VCF files
melanoma_vcfs <- list.files(system.file("extdata", package = "musicatk"),
  pattern = "SKCM.*vcf$", full.names = TRUE
)
melanoma_variants <- extract_variants(melanoma_vcfs)
#> 
  |                                                                            
  |                                                                      |   0%
  |                                                                            
  |==================                                                    |  25%
#> Extracted 1 out of 4 inputs: /private/var/folders/1w/8_6_xv0s6n38qthrgfbd55g40000gn/T/RtmpQEW7pI/temp_libpath33f742ba4eeb/musicatk/extdata/public_SKCM_TCGA-BF-A1PX-01A-12D-A19A-08.vcf
#> 
  |                                                                            
  |===================================                                   |  50%
#> Extracted 2 out of 4 inputs: /private/var/folders/1w/8_6_xv0s6n38qthrgfbd55g40000gn/T/RtmpQEW7pI/temp_libpath33f742ba4eeb/musicatk/extdata/public_SKCM_TCGA-EB-A3XD-01A-22D-A23B-08.vcf
#> 
  |                                                                            
  |====================================================                  |  75%
#> Extracted 3 out of 4 inputs: /private/var/folders/1w/8_6_xv0s6n38qthrgfbd55g40000gn/T/RtmpQEW7pI/temp_libpath33f742ba4eeb/musicatk/extdata/public_SKCM_TCGA-EB-A41B-01A-11D-A24R-08.vcf
#> 
  |                                                                            
  |======================================================================| 100%
#> Extracted 4 out of 4 inputs: /private/var/folders/1w/8_6_xv0s6n38qthrgfbd55g40000gn/T/RtmpQEW7pI/temp_libpath33f742ba4eeb/musicatk/extdata/public_SKCM_TCGA-ER-A3PL-06A-11D-A23B-08.vcf
melanoma_musica <- create_musica_from_variants(melanoma_variants, g)
#> Checking that chromosomes in the 'variant' object match chromosomes in the 'genome' object.
#> Checking that the reference bases in the 'variant' object match the reference bases in the 'genome' object.
#> Standardizing INS/DEL style
#> Converting 1 insertions
#> Converting 9 deletions
#> Converting adjacent SBS into DBS
#> 43 pairs of adjacent SBS converted to DBS

# Combine them; each sample keeps its genome build
combined_musica <- combine_musica(lung_musica, melanoma_musica)
genome_build(combined_musica)
#> TCGA-95-7944-01A-11D-2184-08 TCGA-95-7562-01A-11D-2238-08 
#>                       "hg38"                       "hg38" 
#> TCGA-92-8065-01A-11D-2244-08 TCGA-91-6830-01A-11D-1945-08 
#>                       "hg38"                       "hg38" 
#> TCGA-55-A48Y-01A-11D-A24D-08 TCGA-44-6774-01A-21D-1855-08 
#>                       "hg38"                       "hg38" 
#> TCGA-44-2655-01A-01D-1553-08 TCGA-BF-A1PX-01A-12D-A19A-08 
#>                       "hg38"                       "hg38" 
#> TCGA-EB-A3XD-01A-22D-A23B-08 TCGA-EB-A41B-01A-11D-A24R-08 
#>                       "hg38"                       "hg38" 
#> TCGA-ER-A3PL-06A-11D-A23B-08 
#>                       "hg38" 
```
