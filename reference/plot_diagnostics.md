# Plot the fit diagnostics of a multimodal model

Plots the diagnostics stored with a model fitted jointly on several
modalities, such as one from
[`motive`](https://campbio.github.io/musicatk/reference/motive.md) or
[`motet`](https://campbio.github.io/musicatk/reference/motet.md): a
summary of each chain, the log posterior trace of each chain, or R-hat
and effective sample size by parameter group.

## Usage

``` r
plot_diagnostics(
  musica,
  model_id,
  result_name = "result",
  type = c("chains", "trace", "parameters"),
  warmup = FALSE,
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

- type:

  The plot: `"chains"`, `"trace"` or `"parameters"` (see Details).
  Default `"chains"`.

- warmup:

  For `type = "trace"`, if `TRUE` the warmup iterations are shown too,
  on a grey background. Default `FALSE`, as early warmup values are
  often far lower than the rest.

- text_size:

  Size of the text. Default `10`.

## Value

A ggplot object.

## Details

Each `type` draws one plot from
[`diagnostics`](https://campbio.github.io/musicatk/reference/diagnostics.md):

- `"chains"`: each chain's mean log posterior, approximate marginal log
  likelihood, split R-hat and number of divergent transitions, coloured
  by whether the chain was kept, not kept or failed. The split R-hat is
  the percentile used for chain selection, by default the 99th over all
  parameters, and a dashed line marks the threshold it was compared to.
  For models fitted before musicatk 2.7.42 it is the largest. Values a
  fit doesn't have are left out: for ADVI, only the approximate marginal
  log likelihood is shown.

- `"trace"`: the log posterior (`lp__`) at each iteration of each chain,
  with kept chains drawn thicker. Chains that stay apart have settled in
  different modes. Needs a NUTS fit from
  [`motive`](https://campbio.github.io/musicatk/reference/motive.md) in
  musicatk 2.7.40 or later, or from
  [`motet`](https://campbio.github.io/musicatk/reference/motet.md).

- `"parameters"`: split R-hat and bulk and tail effective sample sizes
  of the kept draws, as a boxplot for each group of parameters
  (signatures, exposures or activities, `mu`, `sigma`, correlation and,
  for [`motet`](https://campbio.github.io/musicatk/reference/motet.md),
  `epsilon`). Needs a NUTS fit. For
  [`motet`](https://campbio.github.io/musicatk/reference/motet.md), only
  the processes the model stores are shown, as are warned about; the
  diagnostics of the processes it pruned stay in
  `diagnostics()$per_parameter`.

## See also

[`motive`](https://campbio.github.io/musicatk/reference/motive.md),
[`motet`](https://campbio.github.io/musicatk/reference/motet.md),
[`diagnostics`](https://campbio.github.io/musicatk/reference/diagnostics.md),
[`get_multimodal`](https://campbio.github.io/musicatk/reference/get_multimodal.md),
[`plot_correlation`](https://campbio.github.io/musicatk/reference/plot_correlation.md)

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
# Summaries of each chain
plot_diagnostics(musica, "motive_2")

# The log posterior trace of each chain
plot_diagnostics(musica, "motive_2", type = "trace")

# R-hat and effective sample size by parameter group
plot_diagnostics(musica, "motive_2", type = "parameters")

# }
```
