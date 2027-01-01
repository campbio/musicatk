# Plot reconstruction error for a sample

Displays the observed distribution of counts for each mutation type, the
distribution of reconstructed counts for each mutation type using the
inferred mutational signatures, and the difference between the two
distributions.

## Usage

``` r
plot_sample_reconstruction_error(
  musica,
  sample,
  model_id,
  modality = "SBS96",
  result_name = "result",
  plotly = FALSE
)
```

## Arguments

- musica:

  A
  [`musica`](https://campbio.github.io/musicatk/reference/musica-class.md)
  object.

- sample:

  Name of the sample within the
  [`musica`](https://campbio.github.io/musicatk/reference/musica-class.md)
  object.

- model_id:

  The name of the desired model.

- modality:

  The modality of the model. Must be "SBS96", "DBS78", or "IND83".
  Default `"SBS96"`.

- result_name:

  Name of the result list entry containing desired model. Default
  `"result"`.

- plotly:

  If `TRUE`, the the plot will be made interactive using
  [`plotly`](https://rdrr.io/pkg/plotly/man/plotly.html). Default
  `FALSE`.

## Value

Generates a ggplot or plotly object

## Examples

``` r
data(res)
plot_sample_reconstruction_error(res, "TCGA-ER-A3PL-06A-11D-A23B-08",
model_id = "res")
#> Warning: Removed 72 rows containing missing values or values outside the scale range (`geom_bar()`).
```
