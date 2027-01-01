# Retrieve intermediate prediction from a single_benchmark object

The `intermediate_prediction` contains the signatures and exposures
after duplicates are corrected but before composites are corrected.

## Usage

``` r
intermediate_pred(x)

# S4 method for class 'single_benchmark'
intermediate_pred(x)

intermediate_pred(x) <- value

# S4 method for class 'single_benchmark,result_model'
intermediate_pred(x) <- value
```

## Arguments

- x:

  A
  [`single_benchmark`](https://campbio.github.io/musicatk/reference/single_benchmark-class.md)
  object.

- value:

  A
  [`result_model`](https://campbio.github.io/musicatk/reference/result_model-class.md)
  object containing the signatures and exposures from the intermediate
  prediction.

## Value

An object of class
[`result_model`](https://campbio.github.io/musicatk/reference/result_model-class.md)
containing signatures and exposures from the intermediate prediction.
