# Load an external model into a result_model object

This function creates a
[result_model](https://www.camplab.net/musicatk/reference/result_model-class.md)
object from signatures, exposures, and a mutation count table.

## Usage

``` r
create_result_model(signatures, exposures, model_id, modality)
```

## Arguments

- signatures:

  A matrix or data.frame of signatures by mutational motifs

- exposures:

  A matrix or data.frame of samples by signature weights

- model_id:

  Name of model

- modality:

  Modality of the model

## Value

A
[result_model](https://www.camplab.net/musicatk/reference/result_model-class.md)
object

## Examples

``` r
signatures <- signatures(res, "result", "SBS96", "res")
exposures <- exposures(res, "result", "SBS96", "res")
model <- create_result_model(signatures, exposures, "example_model", "SBS96")
```
