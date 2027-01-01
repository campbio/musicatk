# Retrieve hyperparameter from a musica or result_collection object

The `hyperparameter` contain list of prior and tuning parameters

## Usage

``` r
hyperparameter(x, ...)

# S4 method for class 'musica'
hyperparameter(x, result)

# S4 method for class 'result_collection'
hyperparameter(x)

hyperparameter(x, ...) <- value

# S4 method for class 'musica,list'
hyperparameter(x, result) <- value

# S4 method for class 'result_collection,list'
hyperparameter(x) <- value
```

## Arguments

- x:

  A
  [`result_model`](https://campbio.github.io/musicatk/reference/result_model-class.md)
  or
  [`result_collection`](https://campbio.github.io/musicatk/reference/result_collection-class.md)
  object

- ...:

  Other inputs

- result:

  The name of the result_list entry.

- value:

  A [`list`](https://rdrr.io/r/methods/BasicClasses.html) of
  hyperparameters for model

## Value

A list of hyperparameters

## Examples

``` r
data(res)
hyperparameter(res, "result")
#> list()
```
