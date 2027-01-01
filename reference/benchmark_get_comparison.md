# Get benchmark comparison table

After a prediction has been benchmarked with the
[benchmark](https://campbio.github.io/musicatk/reference/benchmark.md)
function, this function can be used to extract the comparison table
between true and predicted signatures from any step in the benchmarking
process.

## Usage

``` r
benchmark_get_comparison(full_benchmark, method_id, prediction)
```

## Arguments

- full_benchmark:

  The
  [`full_benchmark`](https://campbio.github.io/musicatk/reference/full_benchmark-class.md)
  object for the benchmarking analysis

- method_id:

  The identifier for the
  [`single_benchmark`](https://campbio.github.io/musicatk/reference/single_benchmark-class.md)
  object containing the comparison of interest

- prediction:

  `"Initial"` for the comparison before any benchmarking adjustments
  have been made, `"Intermediate"` for the comparison after duplicates
  have been adjusted but before composites are adjusted, or `"Final"`
  for the comparison at the end of the benchmarking adjustments. Case is
  ignored, and `"Init"`, `"Inter"` and `"Fin"` are accepted too.

## Value

A data.frame containing the comparison between true and predicted
signatures

## Examples

``` r
data(full_benchmark_example)
final_comparison <- benchmark_get_comparison(full_benchmark_example,
  "example_k8", "Final")
```
