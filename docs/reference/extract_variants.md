# Extract variants from mutliple objects

Chooses the correct function to extract variants from input based on the
class of the object or the file extension. Different types of objects
can be mixed within the list. For example, the list can include VCF
files and maf objects. Certain parameters such as `id` and `rename` only
apply to VCF objects or files and need to be individually specified for
each VCF. Therefore, these parameters should be suppied as a vector that
is the same length as the number of inputs. If other types of objects
are in the input list, then the value of `id` and `rename` will be
ignored for these items.

## Usage

``` r
extract_variants(
  inputs,
  id = NULL,
  rename = NULL,
  sample_field = NULL,
  filename_as_id = FALSE,
  strip_extension = c(".vcf", ".vcf.gz", ".gz"),
  filter = TRUE,
  multiallele = c("expand", "exclude"),
  fix_vcf_errors = TRUE,
  extra_fields = NULL,
  chromosome_col = "chr",
  start_col = "start",
  end_col = "end",
  ref_col = "ref",
  alt_col = "alt",
  sample_col = "sample",
  verbose = TRUE
)
```

## Arguments

- inputs:

  A vector or list of objects or file names. Objects can be
  [CollapsedVCF](https://rdrr.io/pkg/VariantAnnotation/man/VCF-class.html),
  [ExpandedVCF](https://rdrr.io/pkg/VariantAnnotation/man/VCF-class.html),
  [MAF](https://rdrr.io/pkg/maftools/man/MAF-class.html), an object that
  inherits from `matrix` or `data.frame`, or character strings that
  denote the path to a vcf or maf file.

- id:

  A character vector the same length as `inputs` denoting the sample to
  extract from a vcf. See
  [`extract_variants_from_vcf`](https://www.camplab.net/musicatk/reference/extract_variants_from_vcf.md)
  for more details. Only used if the input is a vcf object or file.
  Default `NULL`.

- rename:

  A character vector the same length as `inputs` denoting what the same
  will be renamed to. See
  [`extract_variants_from_vcf`](https://www.camplab.net/musicatk/reference/extract_variants_from_vcf.md)
  for more details. Only used if the input is a vcf object or file.
  Default `NULL`.

- sample_field:

  Some algoriths will save the name of the sample in the \##SAMPLE
  portion of header in the VCF. See
  [`extract_variants_from_vcf`](https://www.camplab.net/musicatk/reference/extract_variants_from_vcf.md)
  for more details. Default `NULL`.

- filename_as_id:

  If set to `TRUE`, the file name will be used as the sample name. See
  [`extract_variants_from_vcf_file`](https://www.camplab.net/musicatk/reference/extract_variants_from_vcf_file.md)
  for more details. Only used if the input is a vcf file. Default
  `TRUE`.

- strip_extension:

  Only used if `filename_as_id` is set to `TRUE`. If set to `TRUE`, the
  file extention will be stripped from the filename before setting the
  sample name. See
  [`extract_variants_from_vcf_file`](https://www.camplab.net/musicatk/reference/extract_variants_from_vcf_file.md)
  for more details. Only used if the input is a vcf file. Default
  `c(".vcf",".vcf.gz",".gz")`

- filter:

  Exclude variants of VCF inputs whose `FILTER` column is not `PASS` or
  `.` (no filters applied). Default `TRUE`.

- multiallele:

  Multialleles are when multiple alternative variants are listed in the
  same row in the vcf. See
  [`extract_variants_from_vcf`](https://www.camplab.net/musicatk/reference/extract_variants_from_vcf.md)
  for more details. Only used if the input is a vcf object or file.
  Default `"expand"`.

- fix_vcf_errors:

  Attempt to automatically fix VCF file formatting errors. See
  [`extract_variants_from_vcf_file`](https://www.camplab.net/musicatk/reference/extract_variants_from_vcf_file.md)
  for more details. Only used if the input is a vcf file. Default
  `TRUE`.

- extra_fields:

  Optionally extract additional fields from all input objects. Default
  `NULL`.

- chromosome_col:

  The name of the column that contains the chromosome reference for each
  variant. Only used if the input is a matrix or data.frame. Default
  `"Chromosome"`.

- start_col:

  The name of the column that contains the start position for each
  variant. Only used if the input is a matrix or data.frame. Default
  `"Start_Position"`.

- end_col:

  The name of the column that contains the end position for each
  variant. Only used if the input is a matrix or data.frame. Default
  `"End_Position"`.

- ref_col:

  The name of the column that contains the reference base(s) for each
  variant. Only used if the input is a matrix or data.frame. Default
  `"Tumor_Seq_Allele1"`.

- alt_col:

  The name of the column that contains the alternative base(s) for each
  variant. Only used if the input is a matrix or data.frame. Default
  `"Tumor_Seq_Allele2"`.

- sample_col:

  The name of the column that contains the sample id for each variant.
  Only used if the input is a matrix or data.frame. Default `"sample"`.

- verbose:

  Show progress of variant extraction. Default `TRUE`.

## Value

Returns a data.table of variants from a vcf

## Examples

``` r
# Get the locations of the lung VCF, the melanoma VCFs and the lung MAF
lung_vcf_file <- system.file("extdata",
  "public_LUSC_TCGA-22-5472-01A-01D-1632-08.vcf",
  package = "musicatk"
)
lung_maf_file <- system.file("extdata", "public_TCGA_lung.maf",
  package = "musicatk"
)
melanoma_vcfs <- list.files(system.file("extdata", package = "musicatk"),
  pattern = glob2rx("*SKCM*vcf"), full.names = TRUE
)

# Read all files in at once
inputs <- c(lung_vcf_file, melanoma_vcfs, lung_maf_file)
variants <- extract_variants(inputs = inputs)
#> 
  |                                                                            
  |                                                                      |   0%
  |                                                                            
  |============                                                          |  17%
#> Extracted 1 out of 6 inputs: /private/var/folders/1w/8_6_xv0s6n38qthrgfbd55g40000gn/T/RtmpQEW7pI/temp_libpath33f742ba4eeb/musicatk/extdata/public_LUSC_TCGA-22-5472-01A-01D-1632-08.vcf
#> 
  |                                                                            
  |=======================                                               |  33%
#> Extracted 2 out of 6 inputs: /private/var/folders/1w/8_6_xv0s6n38qthrgfbd55g40000gn/T/RtmpQEW7pI/temp_libpath33f742ba4eeb/musicatk/extdata/public_SKCM_TCGA-BF-A1PX-01A-12D-A19A-08.vcf
#> 
  |                                                                            
  |===================================                                   |  50%
#> Extracted 3 out of 6 inputs: /private/var/folders/1w/8_6_xv0s6n38qthrgfbd55g40000gn/T/RtmpQEW7pI/temp_libpath33f742ba4eeb/musicatk/extdata/public_SKCM_TCGA-EB-A3XD-01A-22D-A23B-08.vcf
#> 
  |                                                                            
  |===============================================                       |  67%
#> Extracted 4 out of 6 inputs: /private/var/folders/1w/8_6_xv0s6n38qthrgfbd55g40000gn/T/RtmpQEW7pI/temp_libpath33f742ba4eeb/musicatk/extdata/public_SKCM_TCGA-EB-A41B-01A-11D-A24R-08.vcf
#> 
  |                                                                            
  |==========================================================            |  83%
#> Extracted 5 out of 6 inputs: /private/var/folders/1w/8_6_xv0s6n38qthrgfbd55g40000gn/T/RtmpQEW7pI/temp_libpath33f742ba4eeb/musicatk/extdata/public_SKCM_TCGA-ER-A3PL-06A-11D-A23B-08.vcf
#> 
  |                                                                            
  |======================================================================| 100%
#> Extracted 6 out of 6 inputs: /private/var/folders/1w/8_6_xv0s6n38qthrgfbd55g40000gn/T/RtmpQEW7pI/temp_libpath33f742ba4eeb/musicatk/extdata/public_TCGA_lung.maf
table(variants$sample)
#> 
#> TCGA-22-5472-01A-01D-1632-08 TCGA-BF-A1PX-01A-12D-A19A-08 
#>                          443                          373 
#> TCGA-EB-A3XD-01A-22D-A23B-08 TCGA-EB-A41B-01A-11D-A24R-08 
#>                          385                          482 
#> TCGA-ER-A3PL-06A-11D-A23B-08 TCGA-44-2655-01A-01D-1553-08 
#>                          443                          196 
#> TCGA-44-6774-01A-21D-1855-08 TCGA-55-A48Y-01A-11D-A24D-08 
#>                          315                          373 
#> TCGA-91-6830-01A-11D-1945-08 TCGA-92-8065-01A-11D-2244-08 
#>                          229                          287 
#> TCGA-95-7562-01A-11D-2238-08 TCGA-95-7944-01A-11D-2184-08 
#>                          439                          268 

# Run again but renaming the samples of the five VCFs
new_name <- c(paste0("Sample", 1:5), NA)
variants <- extract_variants(inputs = inputs, rename = new_name)
#> 
  |                                                                            
  |                                                                      |   0%
  |                                                                            
  |============                                                          |  17%
#> Extracted 1 out of 6 inputs: /private/var/folders/1w/8_6_xv0s6n38qthrgfbd55g40000gn/T/RtmpQEW7pI/temp_libpath33f742ba4eeb/musicatk/extdata/public_LUSC_TCGA-22-5472-01A-01D-1632-08.vcf
#> 
  |                                                                            
  |=======================                                               |  33%
#> Extracted 2 out of 6 inputs: /private/var/folders/1w/8_6_xv0s6n38qthrgfbd55g40000gn/T/RtmpQEW7pI/temp_libpath33f742ba4eeb/musicatk/extdata/public_SKCM_TCGA-BF-A1PX-01A-12D-A19A-08.vcf
#> 
  |                                                                            
  |===================================                                   |  50%
#> Extracted 3 out of 6 inputs: /private/var/folders/1w/8_6_xv0s6n38qthrgfbd55g40000gn/T/RtmpQEW7pI/temp_libpath33f742ba4eeb/musicatk/extdata/public_SKCM_TCGA-EB-A3XD-01A-22D-A23B-08.vcf
#> 
  |                                                                            
  |===============================================                       |  67%
#> Extracted 4 out of 6 inputs: /private/var/folders/1w/8_6_xv0s6n38qthrgfbd55g40000gn/T/RtmpQEW7pI/temp_libpath33f742ba4eeb/musicatk/extdata/public_SKCM_TCGA-EB-A41B-01A-11D-A24R-08.vcf
#> 
  |                                                                            
  |==========================================================            |  83%
#> Extracted 5 out of 6 inputs: /private/var/folders/1w/8_6_xv0s6n38qthrgfbd55g40000gn/T/RtmpQEW7pI/temp_libpath33f742ba4eeb/musicatk/extdata/public_SKCM_TCGA-ER-A3PL-06A-11D-A23B-08.vcf
#> 
  |                                                                            
  |======================================================================| 100%
#> Extracted 6 out of 6 inputs: /private/var/folders/1w/8_6_xv0s6n38qthrgfbd55g40000gn/T/RtmpQEW7pI/temp_libpath33f742ba4eeb/musicatk/extdata/public_TCGA_lung.maf
table(variants$sample)
#> 
#>                      Sample1                      Sample2 
#>                          443                          373 
#>                      Sample3                      Sample4 
#>                          385                          482 
#>                      Sample5 TCGA-44-2655-01A-01D-1553-08 
#>                          443                          196 
#> TCGA-44-6774-01A-21D-1855-08 TCGA-55-A48Y-01A-11D-A24D-08 
#>                          315                          373 
#> TCGA-91-6830-01A-11D-1945-08 TCGA-92-8065-01A-11D-2244-08 
#>                          229                          287 
#> TCGA-95-7562-01A-11D-2238-08 TCGA-95-7944-01A-11D-2184-08 
#>                          439                          268 
```
