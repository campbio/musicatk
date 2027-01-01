# Load an external model into a musica object

This function creates a
[result_model](https://campbio.github.io/musicatk/reference/result_model-class.md)
object from signatures, exposures, and a mutation count table, and
stores it in a provided musica object.

## Usage

``` r
add_result(
  signatures,
  exposures,
  musica,
  result_name,
  modality,
  model_id,
  make_copy = FALSE,
  overwrite = FALSE
)
```

## Arguments

- signatures:

  A matrix or data.frame of signatures by mutational motifs

- exposures:

  A matrix or data.frame of signature weights, with signatures as rows
  and samples as columns. The column names must be sample names from the
  `musica` object (all or some of them); columns are matched by name and
  put in
  [`sample_names`](https://campbio.github.io/musicatk/reference/sample_names.md)
  order.

- musica:

  Existing musica object to add the new model to

- result_name:

  Name of result list entry to store the model in

- modality:

  Modality of the model

- model_id:

  Name of model. If it is already a model in `result_name` and
  `modality`, this stops with an error, unless `overwrite = TRUE`, which
  replaces that model.

- make_copy:

  If `FALSE`, the inputted
  [`musica`](https://campbio.github.io/musicatk/reference/musica-class.md)
  object is updated and nothing is returned. If `TRUE`, a new
  [`musica`](https://campbio.github.io/musicatk/reference/musica-class.md)
  object is created and returned. Default `FALSE`.

- overwrite:

  If `TRUE`, a model already stored at `model_id` in `result_name` and
  `modality` is replaced. If `FALSE`, an existing `model_id` is an
  error. Default `FALSE`.

## Value

A [musica](https://campbio.github.io/musicatk/reference/musica-class.md)
object

## Examples

``` r
signatures <- signatures(res, "result", "SBS96", "res")
exposures <- exposures(res, "result", "SBS96", "res")
add_result(signatures, exposures, musica = musica_annot,
result_name = "result", modality = "SBS96", model_id = "example_model")
```
