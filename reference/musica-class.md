# The primary object that contains variants, count_tables, and samples annotations

Samples are matched by name, and
[`sample_names`](https://campbio.github.io/musicatk/reference/sample_names.md)
(the `Samples` column of the sample annotations) sets their order: every
count table has these samples as columns in this order, and the
exposures of every stored model have all or some of them as columns in
the same order. A validity method checks this.

## Usage

``` r
# S4 method for class 'musica'
show(object)
```

## Arguments

- object:

  A `musica` object.

## Value

[`show()`](https://rdrr.io/r/methods/show.html) prints the object and
returns `NULL` invisibly.

## Slots

- `variants`:

  `data.table` of variants

- `count_tables`:

  Summary table with per-sample unnormalized motif counts

- `sample_annotations`:

  Sample-level annotations (e.g. age, sex, primary)

- `result_list`:

  Results from various algorithms, modalities, and models

- `genome_build`:

  The genome build of each sample's variants, named by sample and in the
  order of
  [`sample_names`](https://campbio.github.io/musicatk/reference/sample_names.md),
  or empty when no build is recorded. Use
  [`genome_build`](https://campbio.github.io/musicatk/reference/genome_build.md)
  to get or set it.
