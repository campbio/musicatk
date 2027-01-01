# Object that contains a model fitted jointly on several modalities

A `multimodal_model` holds the parts of a model fitted on several
modalities at once, such as SBS96, DBS78 and IND83, that belong to no
single modality. Each modality's signatures and exposures are stored as
an ordinary
[`result_model`](https://campbio.github.io/musicatk/reference/result_model-class.md)
in the same result, under the same model ID, so that every function that
works on one modality works on them unchanged. Use
[`add_multimodal_result`](https://campbio.github.io/musicatk/reference/add_multimodal_result.md)
to store one and
[`get_multimodal`](https://campbio.github.io/musicatk/reference/get_multimodal.md)
to get it back.

## Details

Conventions:

- `signature_map` has one row per (`label`, `modality`) pair that has a
  signature. `label` identifies a signature or process across the joint
  parameters, and `signature` is its column name in that modality's
  [`result_model`](https://campbio.github.io/musicatk/reference/result_model-class.md).
  A process with no component in a modality has no row for it. Renaming
  a signature changes only the `signature` column.

- Joint parameters indexed by signature use the map's labels as names or
  dimnames.

- Entries of `sample_parameters` are matrices with the samples of the
  exposures as columns, in the same order. Subsetting the samples of the
  [`musica`](https://campbio.github.io/musicatk/reference/musica-class.md)
  object subsets them too.

- Each entry of `credible_intervals` is named by a parameter and is
  `list(lower, upper, probs)`: `lower` and `upper` have the shape and
  dimnames of the estimate, and `probs` gives their probabilities, such
  as `c(0.025, 0.975)`. The `credible_intervals` of a
  [`result_model`](https://campbio.github.io/musicatk/reference/result_model-class.md)
  use the same structure, keyed `"signatures"` and `"exposures"`.

- `diagnostics`, for Bayesian fits: `per_chain` (a data.frame with one
  row per chain) and `per_parameter` (a data.frame with one row per
  parameter). Empty when not computed. In a
  [`motet`](https://campbio.github.io/musicatk/reference/motet.md) model
  `per_parameter` covers every fitted process, stored or not, and its
  column `stored` marks the parameters of the stored ones.
  [`motet`](https://campbio.github.io/musicatk/reference/motet.md) adds
  `pruning`, a row per fitted process and modality, and `unpruned`, the
  posterior means and credible intervals of every fitted process, which
  [`motet_reprune`](https://campbio.github.io/musicatk/reference/motet_reprune.md)
  prunes again.

- `fit_settings`: at least `engine` (such as `"stan"`), `algorithm`
  (such as `"nuts"`), `seed` and `versions` (a named character vector of
  package and engine versions). Fitting functions add their own entries.

- `draws`, empty unless a fitting function was asked to keep posterior
  draws (such as `motive(keep_draws = TRUE)`): `chain`, the chain each
  draw came from; `joint`, arrays of joint parameters with the draw as
  first dimension, named like `other_parameters` and
  `sample_parameters`; and `modality`, for each modality, `signatures`
  (draws x motifs x signatures) and `exposures` (draws x signatures x
  samples). The draws are already aligned across chains. Subsetting
  samples and
  [`name_signatures`](https://campbio.github.io/musicatk/reference/name_signatures.md)
  keep them in step.

## Slots

- `model_id`:

  The model identifier, shared with the model's
  [`result_model`](https://campbio.github.io/musicatk/reference/result_model-class.md)
  in each modality

- `method`:

  The method used to fit the model, such as `"motive"`

- `modalities`:

  The modalities of the model

- `signature_map`:

  A data.frame with the character columns `label`, `modality` and
  `signature`, linking the joint parameters to the signatures of each
  modality

- `other_parameters`:

  A named `SimpleList` of joint parameters, such as a correlation matrix

- `sample_parameters`:

  A named `SimpleList` of joint parameters with samples as columns

- `credible_intervals`:

  A named `SimpleList` of credible intervals of the parameters

- `diagnostics`:

  A named `SimpleList` of fit diagnostics

- `fit_settings`:

  A named list of the settings used for the fit

- `draws`:

  A `SimpleList` of posterior draws, empty unless they were kept (see
  Details)

## See also

[`add_multimodal_result`](https://campbio.github.io/musicatk/reference/add_multimodal_result.md),
[`get_multimodal`](https://campbio.github.io/musicatk/reference/get_multimodal.md)
