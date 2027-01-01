# Retrieve intermediate comparison between the prediction and the ground truth from a single_benchmark object

The `intermediate_comparison` contains the comparison between the ground
truth and the intermediate prediction, after duplicates are corrected
but before composites are corrected.

## Usage

``` r
intermediate_comparison(x)

# S4 method for class 'single_benchmark'
intermediate_comparison(x)

intermediate_comparison(x) <- value

# S4 method for class 'single_benchmark,data.frame'
intermediate_comparison(x) <- value
```

## Arguments

- x:

  A
  [`single_benchmark`](https://campbio.github.io/musicatk/reference/single_benchmark-class.md)
  object.

- value:

  A data.frame containing the comparisons between the intermediate
  prediction and the ground truth.

## Value

A dataframe containing the comparisons.
