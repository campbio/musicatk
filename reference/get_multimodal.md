# Retrieve a multimodal model from a musica or result_collection object

Gets the
[`multimodal_model`](https://campbio.github.io/musicatk/reference/multimodal_model-class.md)
that holds the joint parameters of a model fitted on several modalities.
The signatures and exposures of each modality are ordinary models, read
with
[`signatures`](https://campbio.github.io/musicatk/reference/signatures.md),
[`exposures`](https://campbio.github.io/musicatk/reference/exposures.md)
and
[`get_model`](https://campbio.github.io/musicatk/reference/get_model.md)
with the same model ID.

## Usage

``` r
get_multimodal(x, ...)

# S4 method for class 'musica'
get_multimodal(x, result, model_id)

# S4 method for class 'result_collection'
get_multimodal(x, model_id)
```

## Arguments

- x:

  A
  [`musica`](https://campbio.github.io/musicatk/reference/musica-class.md)
  or
  [`result_collection`](https://campbio.github.io/musicatk/reference/result_collection-class.md)
  object.

- ...:

  Other inputs

- result:

  The name of the result_list entry. Used when `x` is a
  [`musica`](https://campbio.github.io/musicatk/reference/musica-class.md)
  object.

- model_id:

  The model identifier of the multimodal model.

## Value

A
[`multimodal_model`](https://campbio.github.io/musicatk/reference/multimodal_model-class.md)
object

## See also

[`add_multimodal_result`](https://campbio.github.io/musicatk/reference/add_multimodal_result.md)

## Examples

``` r
data(res)
# Store a toy two-modality model (see add_multimodal_result())
sbs_signatures <- signatures(res, "result", "SBS96", "res")
sbs_exposures <- exposures(res, "result", "SBS96", "res")
toy_signatures <- matrix(c(0.7, 0.1, 0.1, 0.1, 0.1, 0.2, 0.3, 0.4),
  nrow = 4, dimnames = list(paste0("motif", 1:4), c("Sig1", "Sig2"))
)
toy_exposures <- matrix(10, nrow = 2, ncol = ncol(sbs_exposures),
  dimnames = list(c("Sig1", "Sig2"), colnames(sbs_exposures))
)
res <- add_multimodal_result(res,
  result_name = "result", model_id = "joint_example", method = "example",
  signatures = list(SBS96 = sbs_signatures, TOY = toy_signatures),
  exposures = list(SBS96 = sbs_exposures, TOY = toy_exposures)
)
# Get the joint model
get_multimodal(res, "result", "joint_example")
#> multimodal_model 'joint_example' (method: example)
#> Modalities: SBS96 (3), TOY (2)
#> other_parameters: none
#> sample_parameters: none
#> credible_intervals: none
#> diagnostics: none
#> draws: none
```
