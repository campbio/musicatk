# Retrieve the model IDs from a musica or result collection object

Lists the IDs of the models that are stored in a result entry. A model
ID is the name that
[`get_model`](https://campbio.github.io/musicatk/reference/get_model.md)
and the plotting and comparison functions use to refer to a model, such
as the name that
[`discover_signatures`](https://campbio.github.io/musicatk/reference/discover_signatures.md)
or [`motive`](https://campbio.github.io/musicatk/reference/motive.md)
gave to its result.

## Usage

``` r
model_ids(x, ...)

# S4 method for class 'musica'
model_ids(x, result = "result", modality = NULL)

# S4 method for class 'result_collection'
model_ids(x, modality = NULL)
```

## Arguments

- x:

  A
  [`musica`](https://campbio.github.io/musicatk/reference/musica-class.md)
  or
  [`result_collection`](https://campbio.github.io/musicatk/reference/result_collection-class.md)
  object.

- ...:

  Other inputs

- result:

  The name of the result_list entry. Default `"result"`.

- modality:

  The modality whose models are returned. If `NULL`, the models of every
  modality in the result entry are returned. Default `NULL`.

## Value

A character vector of model IDs when `modality` is given, or a
`data.frame` with the columns `modality` and `model_id` when `modality`
is `NULL`.

## See also

[`get_model`](https://campbio.github.io/musicatk/reference/get_model.md)
to retrieve one of the models and
[`get_modality`](https://campbio.github.io/musicatk/reference/get_modality.md)
to retrieve all of them.

## Examples

``` r
data(res)
# The models of one modality
model_ids(res, "result", "SBS96")
#> [1] "res"
# Every model in the result entry
model_ids(res, "result")
#>   modality model_id
#> 1    SBS96      res
```
