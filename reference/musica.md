# musica

Variants of 12 TCGA tumors from the example files in `inst/extdata`,
with an SBS96 table: four lung tumors with a strong smoking signature
(COSMIC SBS4), four lung tumors with a strong APOBEC signature (SBS2 and
SBS13) and four melanomas with a strong UV signature (SBS7a and SBS7b).

## Usage

``` r
data(musica)
```

## Format

An object of class `musica`. See
[`create_musica_from_variants`](https://campbio.github.io/musicatk/reference/create_musica_from_variants.md).

## Source

TCGA, hg38: the example files in `inst/extdata`
(`public_LUSC_TCGA-22-5472-01A-01D-1632-08.vcf`, `public_TCGA_lung.maf`
and four `public_SKCM_*.vcf` files), from GDC open-access aliquot
ensemble masked MAFs. The samples were chosen by
`data-raw/choose_example_samples.R`, the files written by
`data-raw/example_files.R`, and the objects built by
`data-raw/example_musica.R`.
