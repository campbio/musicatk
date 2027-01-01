# dbs_musica

All variants of five TCGA lung adenocarcinomas, the open-access GDC
TCGA-LUAD MAFs with the most doublet base substitutions (DBS), with
SBS96 and DBS78 tables.

## Usage

``` r
data(dbs_musica)
```

## Format

An object of class `musica`. See
[`create_musica_from_variants`](https://campbio.github.io/musicatk/reference/create_musica_from_variants.md)
and
[`build_standard_table`](https://campbio.github.io/musicatk/reference/build_standard_table.md).

## Source

GDC open-access "Aliquot Ensemble Somatic Variant Merging and Masking"
MAFs (TCGA, WXS, hg38), GDC Data Release 46.0. Built by
`data-raw/gdc_example_musica.R`, which lists the GDC file IDs.
