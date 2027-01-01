# Plot exposure comparison from a benchmarking analysis

After a prediction has been benchmarked with the
[benchmark](https://campbio.github.io/musicatk/reference/benchmark.md)
function, the comparison between the true and predicted exposures at any
stage of the benchmarking process can be plotted.

## Usage

``` r
benchmark_plot_exposures(full_benchmark, method_id, prediction)
```

## Arguments

- full_benchmark:

  The
  [`full_benchmark`](https://campbio.github.io/musicatk/reference/full_benchmark-class.md)
  object for the benchmarking analysis

- method_id:

  The identifier for the
  [`single_benchmark`](https://campbio.github.io/musicatk/reference/single_benchmark-class.md)
  object of interest

- prediction:

  `"Initial"` for the exposures before any benchmarking adjustments have
  been made, `"Intermediate"` for the exposures after duplicates have
  been adjusted but before composites are adjusted, or `"Final"` for the
  exposures at the end of the benchmarking adjustments. Case is ignored,
  and `"Init"`, `"Inter"` and `"Fin"` are accepted too.

## Value

Generates a ggplot object

## Examples

``` r
data(full_benchmark_example)
benchmark_plot_exposures(full_benchmark_example, "example_k8", "Final")
#> `geom_smooth()` using formula = 'y ~ x'

```
