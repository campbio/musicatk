# Posterior draws of a multimodal model

Returns the posterior draws kept with a model fitted jointly on several
modalities, such as by
[`motive`](https://campbio.github.io/musicatk/reference/motive.md) with
`keep_draws = TRUE`. They are empty unless draws were kept.

## Usage

``` r
posterior_draws(x, ...)

# S4 method for class 'multimodal_model'
posterior_draws(x)
```

## Arguments

- x:

  A
  [multimodal_model](https://campbio.github.io/musicatk/reference/multimodal_model-class.md),
  from
  [`get_multimodal`](https://campbio.github.io/musicatk/reference/get_multimodal.md).

- ...:

  Other inputs

## Value

A `SimpleList`, empty when no draws were kept

## Details

The draws are a `SimpleList` with the entries:

- `chain`: the chain each draw came from;

- `joint`: arrays of joint parameters, such as `mu` (draws x labels) or
  `correlation` (draws x labels x labels), with the labels of
  [`signature_map`](https://campbio.github.io/musicatk/reference/signature_map.md);

- `modality`: for each modality, `signatures` (draws x motifs x
  signatures) and `exposures` (draws x signatures x samples).

The draws of all kept chains are stacked, and their signatures are
already matched to the same labels, so they can be summarized directly,
for example with `apply(draws$joint$correlation, c(2, 3), mean)`.

## See also

[`motive`](https://campbio.github.io/musicatk/reference/motive.md),
[multimodal_model](https://campbio.github.io/musicatk/reference/multimodal_model-class.md)

## Examples

``` r
data(res)
# Store a toy two-modality model; it has no draws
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
# Get the joint model, then its draws
joint <- get_multimodal(res, "result", "joint_example")
posterior_draws(joint)
#> List of length 0
```
