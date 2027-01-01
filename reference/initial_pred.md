# Retrieve initial prediction from a single_benchmark object

The `initial_prediction` contains the signatures and exposures before
duplicates or composites are corrected.

## Usage

``` r
initial_pred(x)

# S4 method for class 'single_benchmark'
initial_pred(x)

initial_pred(x) <- value

# S4 method for class 'single_benchmark,result_model'
initial_pred(x) <- value
```

## Arguments

- x:

  A
  [`single_benchmark`](https://campbio.github.io/musicatk/reference/single_benchmark-class.md)` `object.

- value:

  A
  [`result_model`](https://campbio.github.io/musicatk/reference/result_model-class.md)
  object containing the signatures and exposures from the initial
  prediction.

## Value

An object of class
[`result_model`](https://campbio.github.io/musicatk/reference/result_model-class.md)
containing signatures and exposures from the initial prediction, before
duplicates and composites are corrected.
