# musica_annot

[`musica`](https://campbio.github.io/musicatk/reference/musica.md) with
the `Tumor_Subtypes` sample annotation (`"Lung"` or `"Skin"`) from
`inst/extdata/sample_annotations.txt`.

## Usage

``` r
data(musica_annot)
```

## Format

An object of class `musica`. See
[`samp_annot`](https://campbio.github.io/musicatk/reference/samp_annot.md).

## Source

TCGA, hg38: the example files in `inst/extdata`
(`public_LUSC_TCGA-22-5472-01A-01D-1632-08.vcf`, `public_TCGA_lung.maf`
and four `public_SKCM_*.vcf` files), from GDC open-access aliquot
ensemble masked MAFs. The samples were chosen by
`data-raw/choose_example_samples.R`, the files written by
`data-raw/example_files.R`, and the objects built by
`data-raw/example_musica.R`.
