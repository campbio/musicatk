# Create a full_benchmark object

Initialize a
[`full_benchmark`](https://campbio.github.io/musicatk/reference/full_benchmark-class.md)
object for benchmarking

## Usage

``` r
create_benchmark(true_signatures, true_exposures, count_table, variant_class)
```

## Arguments

- true_signatures:

  A matrix of true signatures by mutational motifs

- true_exposures:

  A matrix or data.frame of true signature weights, with samples as rows
  and signatures as columns (signatures as rows and samples as columns
  is also accepted). Sample names must match the column names of
  `count_table`, and signature names the column names of
  `true_signatures`; they are matched by name, not position.

- count_table:

  Summary table with per-sample un-normalized motif counts

- variant_class:

  The count table: `"SBS96"` or `"DBS78"`. Aliases accepted by
  [create_musica_from_counts](https://campbio.github.io/musicatk/reference/create_musica_from_counts.md),
  such as `"SBS"` or `"DBS"`, are stored under the table name, which is
  the `prediction_modality` to give to
  [benchmark](https://campbio.github.io/musicatk/reference/benchmark.md).

## Value

A
[`full_benchmark`](https://campbio.github.io/musicatk/reference/full_benchmark-class.md)
object

## Examples

``` r
data(synthetic_breast_counts)
data(synthetic_breast_true_exposures)
true_sigs <- c("SBS1", "SBS2", "SBS3", "SBS8", "SBS13", "SBS17", "SBS18",
  "SBS26")
true_signatures <- signatures(cosmic_v2_sigs)[,true_sigs]
full_benchmark <- create_benchmark(true_signatures,
  synthetic_breast_true_exposures, synthetic_breast_counts, "SBS96")
#> 'x' has no row names, so its rows are assumed to be in the standard SBS96 order (C>A_ACA, C>A_ACC, ...).
```
