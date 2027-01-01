# Retrieve the per-sample parameters of a multimodal model

Joint parameters with one column per sample, such as the activity of
each process in each sample. The columns are the samples of the model's
exposures, in the same order.

## Usage

``` r
sample_parameters(x, ...)

# S4 method for class 'multimodal_model'
sample_parameters(x, name = NULL)
```

## Arguments

- x:

  A
  [`multimodal_model`](https://campbio.github.io/musicatk/reference/multimodal_model-class.md)
  object, from
  [`get_multimodal`](https://campbio.github.io/musicatk/reference/get_multimodal.md).

- ...:

  Other inputs

- name:

  The name of one parameter to return, or `NULL` for all of them.
  Default `NULL`.

## Value

A matrix with samples as columns, or a `SimpleList` of them when `name`
is `NULL`

## Examples

``` r
data(res)
# Store a toy two-modality model with one per-sample parameter
sbs_signatures <- signatures(res, "result", "SBS96", "res")
sbs_exposures <- exposures(res, "result", "SBS96", "res")
toy_signatures <- matrix(c(0.7, 0.1, 0.1, 0.1, 0.1, 0.2, 0.3, 0.4),
  nrow = 4, dimnames = list(paste0("motif", 1:4), c("Sig1", "Sig2"))
)
toy_exposures <- matrix(10, nrow = 2, ncol = ncol(sbs_exposures),
  dimnames = list(c("Sig1", "Sig2"), colnames(sbs_exposures))
)
coverage <- matrix(1, nrow = 1, ncol = ncol(sbs_exposures),
  dimnames = list("coverage", colnames(sbs_exposures))
)
res <- add_multimodal_result(res,
  result_name = "result", model_id = "joint_example", method = "example",
  signatures = list(SBS96 = sbs_signatures, TOY = toy_signatures),
  exposures = list(SBS96 = sbs_exposures, TOY = toy_exposures),
  sample_parameters = list(coverage = coverage)
)
# Get the joint model, then its per-sample parameter
joint <- get_multimodal(res, "result", "joint_example")
sample_parameters(joint, "coverage")
#>          TCGA-95-7944-01A-11D-2184-08 TCGA-95-7562-01A-11D-2238-08
#> coverage                            1                            1
#>          TCGA-92-8065-01A-11D-2244-08 TCGA-91-6830-01A-11D-1945-08
#> coverage                            1                            1
#>          TCGA-55-A48Y-01A-11D-A24D-08 TCGA-44-6774-01A-21D-1855-08
#> coverage                            1                            1
#>          TCGA-44-2655-01A-01D-1553-08 TCGA-22-5472-01A-01D-1632-08
#> coverage                            1                            1
#>          TCGA-BF-A1PX-01A-12D-A19A-08 TCGA-EB-A3XD-01A-22D-A23B-08
#> coverage                            1                            1
#>          TCGA-EB-A41B-01A-11D-A24R-08 TCGA-ER-A3PL-06A-11D-A23B-08
#> coverage                            1                            1
```
