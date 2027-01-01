# Retrieve the fit diagnostics of a multimodal model

Diagnostics of the fit, such as `per_chain` and `per_parameter`
data.frames for Bayesian fits. Empty when they were not computed.

## Usage

``` r
diagnostics(x, ...)

# S4 method for class 'multimodal_model'
diagnostics(x)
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

A named `SimpleList`

## Examples

``` r
data(res)
# Store a toy two-modality model with one diagnostic
sbs_signatures <- signatures(res, "result", "SBS96", "res")
sbs_exposures <- exposures(res, "result", "SBS96", "res")
toy_signatures <- matrix(c(0.7, 0.1, 0.1, 0.1, 0.1, 0.2, 0.3, 0.4),
  nrow = 4, dimnames = list(paste0("motif", 1:4), c("Sig1", "Sig2"))
)
toy_exposures <- matrix(10, nrow = 2, ncol = ncol(sbs_exposures),
  dimnames = list(c("Sig1", "Sig2"), colnames(sbs_exposures))
)
per_chain <- data.frame(chain = 1:2, mean_lp = c(-100, -101))
res <- add_multimodal_result(res,
  result_name = "result", model_id = "joint_example", method = "example",
  signatures = list(SBS96 = sbs_signatures, TOY = toy_signatures),
  exposures = list(SBS96 = sbs_exposures, TOY = toy_exposures),
  diagnostics = list(per_chain = per_chain)
)
# Get the joint model, then its diagnostics
joint <- get_multimodal(res, "result", "joint_example")
diagnostics(joint)
#> List of length 1
#> names(1): per_chain
```
