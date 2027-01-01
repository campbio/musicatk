# Extracts variants from a VariantAnnotation VCF object

Variants are assigned to the sample selected by `id` using its GT field.
If the VCF has no GT field, all variants passing the filter are assigned
to the sample. A VCF without sample columns needs `rename`.

## Usage

``` r
extract_variants_from_vcf(
  vcf,
  id = NULL,
  rename = NULL,
  sample_field = NULL,
  filter = TRUE,
  multiallele = c("expand", "exclude"),
  extra_fields = NULL
)
```

## Arguments

- vcf:

  Location of vcf file

- id:

  ID of the sample to select from VCF. If `NULL`, then the first sample
  will be selected. Default `NULL`.

- rename:

  Rename the sample to this value when extracting variants. If `NULL`,
  then the sample will be named according to `ID`.

- sample_field:

  Some algoriths will save the name of the sample in the \##SAMPLE
  portion of header in the VCF (e.g.
  \##SAMPLE=\<ID=TUMOR,SampleName=TCGA-01-0001\>). If the ID is
  specified via the `id` parameter ("TUMOR" in this example), then
  `sample_field` can be used to specify the name of the tag
  ("SampleName" in this example). Default `NULL`.

- filter:

  Exclude variants whose `FILTER` column is not `PASS` or `.` (no
  filters applied). Default `TRUE`.

- multiallele:

  Multialleles are when multiple alternative variants are listed in the
  same row in the vcf. One of `"expand"` or `"exclude"`. If `"expand"`
  is selected, then each alternate allele carried by the sample gets its
  own row: with ALT `A,T`, a GT of `0/2` gives only the `T` allele. If
  `"exclude"` is selected, then these rows will be removed; in an
  [ExpandedVCF](https://rdrr.io/pkg/VariantAnnotation/man/VCF-class.html),
  rows that share a chromosome, position and reference allele are
  removed. An
  [ExpandedVCF](https://rdrr.io/pkg/VariantAnnotation/man/VCF-class.html)
  no longer records which allele each row is, so every row with a
  non-reference GT is kept. Default `"expand"`.

- extra_fields:

  Optionally extract additional fields from the `INFO` section of the
  VCF. Fields with one value per alternate allele (`Number=A`) get the
  value for each allele; other fields with several values are joined
  with commas. Default `NULL`.

## Value

Returns a data.table of variants from a vcf

## Details

Alleles are trimmed to their minimal form, which matters for
multiallelic sites: with `REF` `ATG` and `ALT` `A,AT`, the second allele
becomes the deletion `TG > T` one base on. Alternate alleles that are
not base sequences, such as `*` (a spanning deletion) or symbolic
alleles like `<DEL>`, are left out with a message.

Aaron - Need to describe differnce between ID, and name in the header,
and rename in terms of naming the sample. Need to describe differences
in multiallelic choices. Also need to describe the automatic error
fixing

## Examples

``` r
vcf_file <- system.file("extdata",
  "public_LUSC_TCGA-22-5472-01A-01D-1632-08.vcf",
  package = "musicatk"
)

library(VariantAnnotation)
#> Loading required package: MatrixGenerics
#> Loading required package: matrixStats
#> 
#> Attaching package: ‘matrixStats’
#> The following objects are masked from ‘package:Biobase’:
#> 
#>     anyMissing, rowMedians
#> 
#> Attaching package: ‘MatrixGenerics’
#> The following objects are masked from ‘package:matrixStats’:
#> 
#>     colAlls, colAnyNAs, colAnys, colAvgsPerRowSet, colCollapse,
#>     colCounts, colCummaxs, colCummins, colCumprods, colCumsums,
#>     colDiffs, colIQRDiffs, colIQRs, colLogSumExps, colMadDiffs,
#>     colMads, colMaxs, colMeans2, colMedians, colMins, colOrderStats,
#>     colProds, colQuantiles, colRanges, colRanks, colSdDiffs, colSds,
#>     colSums2, colTabulates, colVarDiffs, colVars, colWeightedMads,
#>     colWeightedMeans, colWeightedMedians, colWeightedSds,
#>     colWeightedVars, rowAlls, rowAnyNAs, rowAnys, rowAvgsPerColSet,
#>     rowCollapse, rowCounts, rowCummaxs, rowCummins, rowCumprods,
#>     rowCumsums, rowDiffs, rowIQRDiffs, rowIQRs, rowLogSumExps,
#>     rowMadDiffs, rowMads, rowMaxs, rowMeans2, rowMedians, rowMins,
#>     rowOrderStats, rowProds, rowQuantiles, rowRanges, rowRanks,
#>     rowSdDiffs, rowSds, rowSums2, rowTabulates, rowVarDiffs, rowVars,
#>     rowWeightedMads, rowWeightedMeans, rowWeightedMedians,
#>     rowWeightedSds, rowWeightedVars
#> The following object is masked from ‘package:Biobase’:
#> 
#>     rowMedians
#> Loading required package: Seqinfo
#> Loading required package: GenomicRanges
#> Loading required package: stats4
#> Loading required package: S4Vectors
#> 
#> Attaching package: ‘S4Vectors’
#> The following object is masked from ‘package:NMF’:
#> 
#>     nrun
#> The following object is masked from ‘package:utils’:
#> 
#>     findMatches
#> The following objects are masked from ‘package:base’:
#> 
#>     I, expand.grid, unname
#> Loading required package: IRanges
#> Loading required package: SummarizedExperiment
#> Loading required package: Rsamtools
#> Loading required package: Biostrings
#> Loading required package: XVector
#> 
#> Attaching package: ‘Biostrings’
#> The following object is masked from ‘package:base’:
#> 
#>     strsplit
#> 
#> Attaching package: ‘VariantAnnotation’
#> The following object is masked from ‘package:base’:
#> 
#>     tabulate
vcf <- readVcf(vcf_file)
variants <- extract_variants_from_vcf(vcf = vcf)
```
