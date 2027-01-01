# res

[`musica`](https://campbio.github.io/musicatk/reference/musica.md) with
a three-signature NMF model on SBS96 (`model_id = "res"`). Signature1 is
an APOBEC signature (closest to COSMIC SBS2 and SBS13) and Signature2 a
smoking signature (SBS4), found in the lung tumors; Signature3 is a UV
signature (SBS7a), found in the melanomas.

## Usage

``` r
data(res)
```

## Format

An object of class `musica`. See
[`discover_signatures`](https://campbio.github.io/musicatk/reference/discover_signatures.md).

## Source

TCGA, hg38: the example files in `inst/extdata`
(`public_LUSC_TCGA-22-5472-01A-01D-1632-08.vcf`, `public_TCGA_lung.maf`
and four `public_SKCM_*.vcf` files), from GDC open-access aliquot
ensemble masked MAFs. The samples were chosen by
`data-raw/choose_example_samples.R`, the files written by
`data-raw/example_files.R`, and the objects built by
`data-raw/example_musica.R`.
