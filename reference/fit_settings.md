# Retrieve the fit settings of a multimodal model

The settings used to fit the model, such as the inference engine,
algorithm, seed and package versions.

## Usage

``` r
fit_settings(x, ...)

# S4 method for class 'multimodal_model'
fit_settings(x)
```

## Arguments

- x:

  A
  [`multimodal_model`](https://campbio.github.io/musicatk/reference/multimodal_model-class.md)
  object, from
  [`get_multimodal`](https://campbio.github.io/musicatk/reference/get_multimodal.md).

- ...:

  Other inputs

## Value

A named list

## Examples

``` r
data(res)
# Store a toy two-modality model with its fit settings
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
  exposures = list(SBS96 = sbs_exposures, TOY = toy_exposures),
  fit_settings = list(engine = "none", seed = 1)
)
# Get the joint model, then its fit settings
joint <- get_multimodal(res, "result", "joint_example")
fit_settings(joint)
#> $engine
#> [1] "none"
#> 
#> $seed
#> [1] 1
#> 
```
