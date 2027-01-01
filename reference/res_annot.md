# res_annot

[`musica_annot`](https://campbio.github.io/musicatk/reference/musica_annot.md)
with a three-signature NMF model on SBS96 (`model_id = "res_annot"`), as
in [`res`](https://campbio.github.io/musicatk/reference/res.md).

## Usage

``` r
data(res_annot)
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
