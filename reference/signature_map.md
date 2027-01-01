# Retrieve the signature map of a multimodal model

The signature map links the joint parameters of a multimodal model to
the signatures of each modality. It has one row per signature of each
modality: `label` names the signature or process in the joint
parameters, and `signature` is its column name in that modality's
signatures.

## Usage

``` r
signature_map(x, ...)

# S4 method for class 'multimodal_model'
signature_map(x)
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

A data.frame with the columns `label`, `modality` and `signature`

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
# Get the joint model, then its signature map
joint <- get_multimodal(res, "result", "joint_example")
signature_map(joint)
#>              label modality  signature
#> 1 SBS96:Signature1    SBS96 Signature1
#> 2 SBS96:Signature2    SBS96 Signature2
#> 3 SBS96:Signature3    SBS96 Signature3
#> 4         TOY:Sig1      TOY       Sig1
#> 5         TOY:Sig2      TOY       Sig2
```
