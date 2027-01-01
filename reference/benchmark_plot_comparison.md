# Plot a signature comparison from a benchmarking analysis

After a prediction has been benchmarked with the
[benchmark](https://campbio.github.io/musicatk/reference/benchmark.md)
function, the comparison between the true and predicted signatures at
any step of the benchmarking process can be plotted.

## Usage

``` r
benchmark_plot_comparison(
  full_benchmark,
  method_id,
  prediction,
  decimals = 2,
  same_scale = FALSE
)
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

- decimals:

  Specifies rounding for similarity metric displayed. Default `2`.

- same_scale:

  If `TRUE`, the scale of the probability for each comparison will be
  the same. If `FALSE`, then the scale of the y-axis will be adjusted
  for each comparison. Default `FALSE`.

## Value

Returns the comparison plot

## Examples

``` r
data(full_benchmark_example)
benchmark_plot_comparison(full_benchmark_example, "example_k8", "Final")

#> TableGrob (10 x 2) "arrange": 2 grobs
#>   z     cells    name           grob
#> 1 1 (1-9,1-1) arrange gtable[layout]
#> 2 2 (1-9,2-2) arrange gtable[layout]
```
