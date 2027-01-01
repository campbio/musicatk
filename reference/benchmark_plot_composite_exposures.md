# Plot effect of composite correction

After a prediction has been benchmarked with the
[benchmark](https://campbio.github.io/musicatk/reference/benchmark.md)
function, the true and predicted exposures can be plotted both before
and after the composite signature adjustment. The effect of the
adjustment can then be observed.

## Usage

``` r
benchmark_plot_composite_exposures(full_benchmark, method_id)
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

## Value

A list of ggplot objects

## Examples

``` r
data(full_benchmark_example)
benchmark_plot_composite_exposures(full_benchmark_example, "example_k8")
#> list()
```
