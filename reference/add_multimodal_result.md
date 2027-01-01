# Add a multimodal model to a musica object

Stores a model fitted jointly on several modalities, such as SBS96,
DBS78 and IND83. The signatures and exposures of each modality are
stored as an ordinary
[result_model](https://campbio.github.io/musicatk/reference/result_model-class.md)
under `model_id`, so plotting, COSMIC comparison, clustering, UMAP and
differential analysis work on each modality as for any other model. The
parameters that belong to no single modality, such as correlations
between signatures of different modalities, are stored in a
[multimodal_model](https://campbio.github.io/musicatk/reference/multimodal_model-class.md),
read with
[`get_multimodal`](https://campbio.github.io/musicatk/reference/get_multimodal.md).
The per-modality models of a multimodal model can only be replaced
together, with `overwrite = TRUE`.

## Usage

``` r
add_multimodal_result(
  musica,
  result_name,
  model_id,
  method,
  signatures,
  exposures,
  signature_map = NULL,
  other_parameters = S4Vectors::SimpleList(),
  sample_parameters = S4Vectors::SimpleList(),
  credible_intervals = S4Vectors::SimpleList(),
  diagnostics = S4Vectors::SimpleList(),
  fit_settings = list(),
  draws = S4Vectors::SimpleList(),
  overwrite = FALSE
)
```

## Arguments

- musica:

  A
  [musica](https://campbio.github.io/musicatk/reference/musica-class.md)
  object to add the model to.

- result_name:

  Name of the result list entry to store the model in.

- model_id:

  Name of the model, used for the multimodal model and for its model in
  each modality.

- method:

  The method used to fit the model, such as `"motive"`.

- signatures:

  A list of matrices or data.frames of motifs by signatures, named by
  modality.

- exposures:

  A list of matrices or data.frames of signatures by samples, with the
  same names as `signatures`, in the same order. The row names of each
  must be the signature names of its modality. The column names must be
  sample names of `musica` (all or some of them), the same for every
  modality; columns are put in
  [`sample_names`](https://campbio.github.io/musicatk/reference/sample_names.md)
  order.

- signature_map:

  A data.frame with the character columns `label`, `modality` and
  `signature`, linking the joint parameters to the signatures of each
  modality (see
  [multimodal_model](https://campbio.github.io/musicatk/reference/multimodal_model-class.md)).
  If `NULL`, each signature is its own label, named
  `"<modality>:<signature>"`. Default `NULL`.

- other_parameters:

  A named list or `SimpleList` of joint parameters. Default
  [`S4Vectors::SimpleList()`](https://rdrr.io/pkg/S4Vectors/man/SimpleList-class.html).

- sample_parameters:

  A named list or `SimpleList` of joint parameters with samples as
  columns; columns are put in
  [`sample_names`](https://campbio.github.io/musicatk/reference/sample_names.md)
  order. Default
  [`S4Vectors::SimpleList()`](https://rdrr.io/pkg/S4Vectors/man/SimpleList-class.html).

- credible_intervals:

  A list or `SimpleList` of credible intervals, named by parameter, each
  `list(lower, upper, probs)`. Default
  [`S4Vectors::SimpleList()`](https://rdrr.io/pkg/S4Vectors/man/SimpleList-class.html).

- diagnostics:

  A named list or `SimpleList` of fit diagnostics. Default
  [`S4Vectors::SimpleList()`](https://rdrr.io/pkg/S4Vectors/man/SimpleList-class.html).

- fit_settings:

  A named list of the settings used for the fit. Default
  [`list()`](https://rdrr.io/r/base/list.html).

- draws:

  A list or `SimpleList` of posterior draws, with the entries `chain`,
  `joint` and `modality` described in
  [multimodal_model](https://campbio.github.io/musicatk/reference/multimodal_model-class.md).
  The sample dimension of each modality's exposures draws, and of joint
  draws named in `sample_parameters`, is put in
  [`sample_names`](https://campbio.github.io/musicatk/reference/sample_names.md)
  order. Default
  [`S4Vectors::SimpleList()`](https://rdrr.io/pkg/S4Vectors/man/SimpleList-class.html),
  no draws.

- overwrite:

  If `TRUE`, a model already stored at `model_id` in `result_name`,
  multimodal or in one of the modalities, is replaced; a multimodal
  model is removed from all of its modalities. If `FALSE`, an existing
  `model_id` is an error. Default `FALSE`.

## Value

The
[musica](https://campbio.github.io/musicatk/reference/musica-class.md)
object with the model added

## Details

The list arguments can be plain lists. Note that `SimpleList()` takes a
lone list argument as its entries, so a `SimpleList` with a single
interval or data.frame is written `SimpleList(list(name = value))`.

## See also

[multimodal_model](https://campbio.github.io/musicatk/reference/multimodal_model-class.md),
[get_multimodal](https://campbio.github.io/musicatk/reference/get_multimodal.md),
[add_result](https://campbio.github.io/musicatk/reference/add_result.md)

## Examples

``` r
data(res)
# Signatures and exposures of an SBS96 model, as one modality
sbs_signatures <- signatures(res, "result", "SBS96", "res")
sbs_exposures <- exposures(res, "result", "SBS96", "res")
# A made-up second modality with two signatures over four motifs
toy_signatures <- matrix(c(0.7, 0.1, 0.1, 0.1, 0.1, 0.2, 0.3, 0.4),
  nrow = 4, dimnames = list(paste0("motif", 1:4), c("Sig1", "Sig2"))
)
toy_exposures <- matrix(10, nrow = 2, ncol = ncol(sbs_exposures),
  dimnames = list(c("Sig1", "Sig2"), colnames(sbs_exposures))
)
# Store both modalities as one joint model
res <- add_multimodal_result(res,
  result_name = "result", model_id = "joint_example", method = "example",
  signatures = list(SBS96 = sbs_signatures, TOY = toy_signatures),
  exposures = list(SBS96 = sbs_exposures, TOY = toy_exposures)
)
get_multimodal(res, "result", "joint_example")
#> multimodal_model 'joint_example' (method: example)
#> Modalities: SBS96 (3), TOY (2)
#> other_parameters: none
#> sample_parameters: none
#> credible_intervals: none
#> diagnostics: none
#> draws: none
```
