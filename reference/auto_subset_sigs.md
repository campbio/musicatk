# Automatic filtering of inactive signatures

Automatic filtering of inactive signatures

## Usage

``` r
auto_subset_sigs(
  musica,
  modality,
  signature_res,
  algorithm,
  min_exists = 0.05,
  proportion_samples = 0.25,
  rare_exposure = 0.4,
  result_name = "result",
  model_id = NULL,
  seed = 1
)
```

## Arguments

- musica:

  A
  [`musica`](https://campbio.github.io/musicatk/reference/musica-class.md)
  object.

- modality:

  Modality used for posterior prediction (e.g. SBS96)

- signature_res:

  Signatures to automatically subset from for prediction

- algorithm:

  Algorithm to use for prediction. Choose from "lda_posterior" and
  decompTumor2Sig

- min_exists:

  Threshold to consider a signature active in a sample

- proportion_samples:

  Threshold of samples to consider a signature active in the cohort

- rare_exposure:

  A sample will be considered active in the cohort if at least one
  sample has more than this threshold proportion

- result_name:

  Name for result_list entry to save the results to. Default `"result"`.

- model_id:

  Identifier for the result. If `NULL`, will be automatically set to the
  algorithm and number of signatures. If it is already used, `.1`, `.2`,
  and so on is added to it. Default `NULL`.

- seed:

  Seed for the random start of `algorithm = "lda"`. Default `1`.

## Value

Returns new
[`musica`](https://campbio.github.io/musicatk/reference/musica-class.md)
object with the results.
