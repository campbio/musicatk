# Plot the correlation between the signatures of a multimodal model

Draws the correlation matrix of a model fitted jointly on several
modalities, such as one from
[`motive`](https://campbio.github.io/musicatk/reference/motive.md) or
[`motet`](https://campbio.github.io/musicatk/reference/motet.md), as a
heatmap. Correlations whose credible interval excludes 0 are marked.

## Usage

``` r
plot_correlation(
  musica,
  model_id,
  result_name = "result",
  modality = NULL,
  cluster = FALSE,
  credible_only = FALSE,
  triangle = FALSE,
  text_size = 10
)
```

## Arguments

- musica:

  A
  [`musica`](https://campbio.github.io/musicatk/reference/musica-class.md)
  object containing a multimodal model.

- model_id:

  The ID of the multimodal model.

- result_name:

  Name of the result list entry containing the model. Default
  `"result"`.

- modality:

  The modalities to plot, in the order given. For processes with
  signatures in several modalities, those with a signature in any of the
  modalities given are plotted. Default `NULL`, all of the model's
  modalities.

- cluster:

  If `TRUE`, the signatures of each modality, or all processes, are
  reordered by hierarchical clustering (average linkage on 1 minus their
  correlation), so that positively correlated ones sit together; groups
  of fewer than 3 keep their order. Default `FALSE`, the model's order.

- credible_only:

  If `TRUE`, correlations whose credible interval includes 0 are drawn
  grey instead of being coloured. Default `FALSE`, every correlation is
  coloured and the credible ones are marked with a dot.

- triangle:

  If `TRUE`, only the correlations below the diagonal are drawn, so that
  each pair is shown once and the diagonal is left out. Needs at least
  two signatures to be plotted. Default `FALSE`, the whole matrix.

- text_size:

  Size of the text. Default `10`.

## Value

A ggplot object.

## Details

The correlation is the one stored in the model's
[`other_parameters`](https://campbio.github.io/musicatk/reference/other_parameters.md)
as `correlation`. For
[`motive`](https://campbio.github.io/musicatk/reference/motive.md), it
is the correlation of the log exposures of the signatures across
samples, not of the exposures themselves, and for
[`motet`](https://campbio.github.io/musicatk/reference/motet.md) that of
the log activities of the processes, whose meaning depends on the offset
(see its Details).

When each signature belongs to one modality, as with
[`motive`](https://campbio.github.io/musicatk/reference/motive.md), the
heatmap has one block for each pair of modalities, and signatures are
shown by their current names (see
[`name_signatures`](https://campbio.github.io/musicatk/reference/name_signatures.md)).
When processes have signatures in several modalities, as with
[`motet`](https://campbio.github.io/musicatk/reference/motet.md), it is
a single block of processes, shown by their labels in the joint model,
such as `MP1`.

A correlation is credible when the credible interval stored with the
model
([`credible_intervals`](https://campbio.github.io/musicatk/reference/credible_intervals.md))
excludes 0. Its level is the one used for the fit, 95% by default for
[`motive`](https://campbio.github.io/musicatk/reference/motive.md) and
[`motet`](https://campbio.github.io/musicatk/reference/motet.md) (set
with `control = list(probs = )`). The plot doesn't recompute it. Without
stored intervals no entries are marked.

With `triangle = TRUE` only the half of the matrix below the diagonal is
drawn. The other half repeats it, and the diagonal is 1 by construction,
where it takes the strongest colour of the scale. The limits of the fill
stay `c(-1, 1)` either way, so a colour means the same thing in both. In
the layout with one block per pair of modalities, the blocks above the
diagonal are empty but still drawn, which keeps the modality labels
lined up with their rows and columns; a modality with a single signature
is the exception, as it leaves a whole row or column of blocks empty and
that row or column is dropped. At least two signatures have to be
plotted, since one leaves nothing below the diagonal.

## See also

[`motive`](https://campbio.github.io/musicatk/reference/motive.md),
[`motet`](https://campbio.github.io/musicatk/reference/motet.md),
[`get_multimodal`](https://campbio.github.io/musicatk/reference/get_multimodal.md),
[`diagnostics`](https://campbio.github.io/musicatk/reference/diagnostics.md),
[`plot_diagnostics`](https://campbio.github.io/musicatk/reference/plot_diagnostics.md)

## Examples

``` r
# \donttest{
data(musica)
# Fit two SBS96 signatures with a short NUTS run
musica <- motive(musica,
  modality = "SBS96", num_signatures = 2, chains = 2,
  iter_warmup = 100, iter_sampling = 100, verbose = FALSE
)
#> Warning: No chain had split R-hat below 1.05; using 1.1, the smallest of any chain.
#> Warning: 18 parameters have R-hat above 1.05 in the kept draws.
#> Warning: 1 of these are core parameters (correlation[SBS96:Signature1,SBS96:Signature2]), which affect every sample. Check them with plot_diagnostics(type = "parameters").
# Plot the correlation between the signatures
plot_correlation(musica, "motive_2")

# }
```
