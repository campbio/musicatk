# Extracts variants from a maf file

Add Description - Aaron

## Usage

``` r
extract_variants_from_maf_file(maf_file, extra_fields = NULL)
```

## Arguments

- maf_file:

  Location of maf file

- extra_fields:

  Optionally extract additional columns from the object. Default `NULL`.

## Value

Returns a data.table of variants from a maf, or `NULL` with a warning if
the file has no variant records. Files whose records are all silent or
non-coding are read in full.

## Examples

``` r
maf_file <- system.file("extdata", "public_TCGA_lung.maf",
  package = "musicatk"
)
maf <- extract_variants_from_maf_file(maf_file = maf_file)
```
