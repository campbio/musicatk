# Rename signatures for a model

Rename signatures for a model

## Usage

``` r
name_signatures(
  musica,
  model_id,
  name_vector,
  modality = "SBS96",
  result_name = "result"
)
```

## Arguments

- musica:

  A
  [`musica`](https://campbio.github.io/musicatk/reference/musica-class.md)
  object containing a mutational signature discovery or prediction.

- model_id:

  The name of the model to rename signatures for.

- name_vector:

  Vector of user-defined signature names

- modality:

  The modality of the model. Must be "SBS96", "DBS78", or "IND83".
  Default `"SBS96"`.

- result_name:

  Name of the result list entry containing the model. Default
  `"result"`.

## Value

The
[`musica`](https://campbio.github.io/musicatk/reference/musica-class.md)
object with the user-defined signature names, invisibly. The object
passed as `musica` is also updated in place.

## Examples

``` r
data(res)
res <- name_signatures(res,
  model_id = "res",
  name_vector = c("apobec", "smoking", "uv")
)
```
