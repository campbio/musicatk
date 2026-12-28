# Plot the correlation between the signatures of a multimodal model

Draws the correlation matrix of a model fitted jointly on several
modalities, such as one from
[`motive`](https://www.camplab.net/musicatk/reference/motive.md), as a
heatmap with one block for each pair of modalities. Correlations whose
credible interval excludes 0 are marked.

## Usage

``` r
plot_correlation(
  musica,
  model_id,
  result_name = "result",
  modality = NULL,
  cluster = FALSE,
  credible_only = FALSE,
  text_size = 10
)
```

## Arguments

- musica:

  A
  [`musica`](https://www.camplab.net/musicatk/reference/musica-class.md)
  object containing a multimodal model.

- model_id:

  The ID of the multimodal model.

- result_name:

  Name of the result list entry containing the model. Default
  `"result"`.

- modality:

  The modalities to plot, in the order given. Default `NULL`, all of the
  model's modalities.

- cluster:

  If `TRUE`, the signatures of each modality are reordered by
  hierarchical clustering (average linkage on 1 minus their
  correlation), so that positively correlated signatures sit together;
  modalities with fewer than 3 signatures keep their order. Default
  `FALSE`, the model's order.

- credible_only:

  If `TRUE`, correlations whose credible interval includes 0 are drawn
  grey instead of being coloured. Default `FALSE`, every correlation is
  coloured and the credible ones are marked with a dot.

- text_size:

  Size of the text. Default `10`.

## Value

A ggplot object.

## Details

The correlation is the one stored in the model's
[`other_parameters`](https://www.camplab.net/musicatk/reference/other_parameters.md)
as `correlation`. For
[`motive`](https://www.camplab.net/musicatk/reference/motive.md), it is
the correlation of the log exposures of the signatures across samples,
not of the exposures themselves. Signatures are shown by their current
names (see
[`name_signatures`](https://www.camplab.net/musicatk/reference/name_signatures.md)),
modality by modality.

A correlation is credible when the credible interval stored with the
model
([`credible_intervals`](https://www.camplab.net/musicatk/reference/credible_intervals.md))
excludes 0. Its level is the one used for the fit, 95% by default for
[`motive`](https://www.camplab.net/musicatk/reference/motive.md) (set
with `control = list(probs = )`). The plot doesn't recompute it. Without
stored intervals no entries are marked.

## See also

[`motive`](https://www.camplab.net/musicatk/reference/motive.md),
[`get_multimodal`](https://www.camplab.net/musicatk/reference/get_multimodal.md),
[`diagnostics`](https://www.camplab.net/musicatk/reference/diagnostics.md),
[`plot_diagnostics`](https://www.camplab.net/musicatk/reference/plot_diagnostics.md)

## Examples

``` r
# \donttest{
data(musica)
# Fit two SBS96 signatures with a short NUTS run
musica <- motive(musica,
  modality = "SBS96", num_signatures = 2, chains = 2,
  iter_warmup = 100, iter_sampling = 100, verbose = FALSE
)
#> Warning: No chain had split R-hat below 1.05; using 1.17, the smallest largest R-hat of any chain.
#> Warning: 20 parameters have R-hat above 1.05 in the kept draws.
# Plot the correlation between the signatures
plot_correlation(musica, "motive_2")

# }
```
