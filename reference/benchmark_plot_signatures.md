# Plot signatures from a benchmarking analysis

After a prediction has been benchmarked with the
[benchmark](https://campbio.github.io/musicatk/reference/benchmark.md)
function, this function can be used to plot signatures from any step in
the benchmarking process. Comparable to the `plot_signatures` function
but compatible with benchmarking objects.

## Usage

``` r
benchmark_plot_signatures(
  full_benchmark,
  method_id,
  prediction,
  plotly = FALSE,
  color_variable = NULL,
  color_mapping = NULL,
  text_size = 10,
  show_x_labels = TRUE,
  show_y_labels = TRUE,
  same_scale = FALSE,
  y_max = NULL,
  annotation = NULL,
  percent = TRUE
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
  object containing the signatures to be plotted

- prediction:

  `"Initial"` for the signatures before any benchmarking adjustments
  have been made, `"Intermediate"` for the signatures after duplicates
  have been adjusted but before composites are adjusted, or `"Final"`
  for the signatures at the end of the benchmarking adjustments. Case is
  ignored, and `"Init"`, `"Inter"` and `"Fin"` are accepted too.

- plotly:

  If `TRUE`, the the plot will be made interactive using
  [`plotly`](https://rdrr.io/pkg/plotly/man/plotly.html). Default
  `FALSE`.

- color_variable:

  Name of the column in the variant annotation data.frame to use for
  coloring the mutation type bars. The variant annotation data.frame can
  be found within the count table of the
  [`musica`](https://campbio.github.io/musicatk/reference/musica-class.md)
  object. If `NULL`, then the default column specified in the count
  table will be used. Default `NULL`.

- color_mapping:

  A character vector used to map items in the `color_variable` to a
  color. The items in `color_mapping` correspond to the colors. The
  names of the items in `color_mapping` should correspond to the uniqeu
  items in `color_variable`. If `NULL`, then the default `color_mapping`
  specified in the count table will be used. Default `NULL`.

- text_size:

  Size of axis text. Default `10`.

- show_x_labels:

  If `TRUE`, the labels for the mutation types on the x-axis will be
  shown. Default `TRUE`.

- show_y_labels:

  If `TRUE`, the y-axis ticks and labels will be shown. Default `TRUE`.

- same_scale:

  If `TRUE`, the scale of the probability for each signature will be the
  same. If `FALSE`, then the scale of the y-axis will be adjusted for
  each signature. Default `FALSE`.

- y_max:

  Vector of maximum y-axis limits for each signature. One value may also
  be provided to specify a constant y-axis limit for all signatures.
  Vector length must be 1 or equivalent to the number of signatures.
  Default `NULL`.

- annotation:

  Vector of annotations to be displayed in the top right corner of each
  signature. Vector length must be equivalent to the number of
  signatures. Default `NULL`.

- percent:

  If `TRUE`, the y-axis will be represented in percent format instead of
  mutation counts. Default `TRUE`.

## Value

Generates a ggplot or plotly object

## Examples

``` r
data(full_benchmark_example)
benchmark_plot_signatures(full_benchmark_example, "example_k8", "Final")

```
