# Retrieve final comparison between the prediction and the ground truth from a single_benchmark object

The `final_comparison` contains the comparison between the ground truth
and the final prediction, after duplicates and composites are corrected.

## Usage

``` r
final_comparison(x)

# S4 method for class 'single_benchmark'
final_comparison(x)

final_comparison(x) <- value

# S4 method for class 'single_benchmark,data.frame'
final_comparison(x) <- value
```

## Arguments

- x:

  A
  [`single_benchmark`](https://campbio.github.io/musicatk/reference/single_benchmark-class.md)
  object.

- value:

  A data.frame containing the comparisons between the intial prediction
  and the ground truth.

## Value

A data.frame containing the comparisons.
