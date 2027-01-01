# Retrieve parameter from a musica or result_collection object

The `parameter` contains input parameters used in the model

## Usage

``` r
parameter(x, ...)

# S4 method for class 'musica'
parameter(x, result)

# S4 method for class 'result_collection'
parameter(x)

parameter(x, ...) <- value

# S4 method for class 'result_collection,list'
parameter(x) <- value

# S4 method for class 'musica,list'
parameter(x, result) <- value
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

  a list of input parameters

## Value

a list of parameters

## Examples

``` r
data(res)
parameter(res, "result")
#> list()
```
