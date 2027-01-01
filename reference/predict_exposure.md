# Prediction of exposures in new samples using pre-existing signatures

Exposures for samples will be predicted using an existing set of
signatures stored in a
[`result_model`](https://campbio.github.io/musicatk/reference/result_model-class.md)
object. Algorithms available for prediction include a modify version of
`"lda"`, and `"decompTumor2Sig"`.

Signatures are matched to the count table by motif name (row name), so
their rows may be in any order; prediction stops when the signatures and
the count table don't have the same motifs. `"decompTumor2Sig"` only
supports SBS96 tables. Samples with no mutations are left out of the
exposures, with a message naming them. If `model_id` is already a model
in `result_name` and `modality`, prediction stops with an error, unless
`overwrite = TRUE`, which replaces that model.

## Usage

``` r
predict_exposure(
  musica,
  modality,
  signature_res,
  algorithm = c("lda", "decompTumor2Sig"),
  result_name = "result",
  model_id = NULL,
  signatures_to_use = seq_len(ncol(signatures(signature_res))),
  verbose = FALSE,
  make_copy = FALSE,
  seed = 1,
  table_name = NULL,
  overwrite = FALSE
)
```

## Arguments

- musica:

  A
  [`musica`](https://campbio.github.io/musicatk/reference/musica-class.md)
  object.

- modality:

  Modality for posterior prediction. Must match the table type used to
  generate the prediction signatures

- signature_res:

  Signatures used to predict exposures for the samples `musica` object.
  Existing signatures need to stored in a
  [`result_model`](https://campbio.github.io/musicatk/reference/result_model-class.md)
  object.

- algorithm:

  Algorithm to use for prediction of exposures. One of `"lda"` or
  `"decompTumor2Sig"`.

- result_name:

  Name for result_list entry to save the results to. Default `"result"`.

- model_id:

  Identifier for the result. If `NULL`, will be automatically set to the
  algorithm and number of signatures. Default `NULL`.

- signatures_to_use:

  Which signatures in the `signature_res` result object to use. Default
  is to use all signatures.

- verbose:

  If `TRUE`, progress will be printing. Only used if
  `algorithm = "lda"`. Default `FALSE`.

- make_copy:

  If `FALSE`, the inputted
  [`musica`](https://campbio.github.io/musicatk/reference/musica-class.md)
  object is updated and nothing is returned. If `TRUE`, a new
  [`musica`](https://campbio.github.io/musicatk/reference/musica-class.md)
  object is created and returned. Default `FALSE`.

- seed:

  Seed for the random start of `algorithm = "lda"`, so results are
  reproducible; the caller's random number state is left unchanged. If
  `NULL`, the current random number state is used. Default `1`.

- table_name:

  Use modality instead

- overwrite:

  If `TRUE`, a model already stored at `model_id` in `result_name` and
  `modality` is replaced. If `FALSE`, an existing `model_id` is an
  error. Default `FALSE`.

## Value

Returns nothing or a new
[`musica`](https://campbio.github.io/musicatk/reference/musica-class.md)
object, depending on the `make_copy` parameter.

## Examples

``` r
data(musica)
data(cosmic_v2_sigs)
g <- select_genome("hg38")
build_standard_table(musica, g, "SBS96", overwrite = TRUE)
#> Building count table 'SBS96' from SBS with the SBS96 schema
#> Warning: Overwriting counts table: SBS96
result <- predict_exposure(
  musica = musica, modality = "SBS96",
  signature_res = cosmic_v2_sigs, algorithm = "lda"
)

# Predict using LDA-like algorithm with seed set to 2. The first
# prediction used the default model ID, so this one needs its own.
predict_exposure(
  musica = musica, modality = "SBS96",
  signature_res = cosmic_v2_sigs, algorithm = "lda", seed = 2,
  model_id = "lda_seed2"
)
```
