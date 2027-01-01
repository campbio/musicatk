# musica_sbs96_tiny

A very small musica for testing: the first 40 SBS by position of two
lung tumors in
[`musica`](https://campbio.github.io/musicatk/reference/musica.md), one
with a smoking and one with an APOBEC signature, with an SBS96 table.

## Usage

``` r
data(musica_sbs96_tiny)
```

## Format

An object of class `musica`. See
[`build_standard_table`](https://campbio.github.io/musicatk/reference/build_standard_table.md).

## Source

TCGA, hg38: the example files in `inst/extdata`
(`public_LUSC_TCGA-22-5472-01A-01D-1632-08.vcf`, `public_TCGA_lung.maf`
and four `public_SKCM_*.vcf` files), from GDC open-access aliquot
ensemble masked MAFs. The samples were chosen by
`data-raw/choose_example_samples.R`, the files written by
`data-raw/example_files.R`, and the objects built by
`data-raw/example_musica.R`.
