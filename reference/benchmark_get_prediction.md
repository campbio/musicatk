# Get a benchmark prediction

Access a
[`result_model`](https://campbio.github.io/musicatk/reference/result_model-class.md)
object containing a particular prediction from a
[`single_benchmark`](https://campbio.github.io/musicatk/reference/single_benchmark-class.md)
object.

## Usage

``` r
benchmark_get_prediction(indv_benchmark, prediction)
```

## Arguments

- indv_benchmark:

  A
  [`single_benchmark`](https://campbio.github.io/musicatk/reference/single_benchmark-class.md)
  object containing the desired prediction. This can be accessed using
  the
  [benchmark_get_entry](https://campbio.github.io/musicatk/reference/benchmark_get_entry.md)
  function.

- prediction:

  `"Initial"` for the prediction before any benchmarking adjustments
  have been made, `"Intermediate"` for the prediction after duplicates
  have been adjusted but before composites are adjusted, or `"Final"`
  for the prediction at the end of the benchmarking adjustments. Case is
  ignored, and `"Init"`, `"Inter"` and `"Fin"` are accepted too.

## Value

A
[`result_model`](https://campbio.github.io/musicatk/reference/result_model-class.md)
object

## Examples

``` r
data(full_benchmark_example)
indv_benchmark <- benchmark_get_entry(full_benchmark_example, "example_k8")
initial_prediction <- benchmark_get_prediction(indv_benchmark, "Initial")
```
