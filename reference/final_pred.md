# Retrieve final prediction from a single_benchmark object

The `final_prediction` contains the signatures and exposures after
duplicates and composites are corrected.

## Usage

``` r
final_pred(x)

# S4 method for class 'single_benchmark'
final_pred(x)

final_pred(x) <- value

# S4 method for class 'single_benchmark,result_model'
final_pred(x) <- value
```

## Arguments

- x:

  A
  [`single_benchmark`](https://campbio.github.io/musicatk/reference/single_benchmark-class.md)
  object.

- value:

  A
  [`result_model`](https://campbio.github.io/musicatk/reference/result_model-class.md)
  object containing the signatures and exposures from the final
  prediction.

## Value

An object of class
[`result_model`](https://campbio.github.io/musicatk/reference/result_model-class.md)
containing signatures and exposures from the final prediction.
