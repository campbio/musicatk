# Retrieve initial comparison between the prediction and the ground truth from a single_benchmark object

The `initial_comparison` contains the comparison between the ground
truth and the initial prediction, before duplicates or composites are
corrected.

## Usage

``` r
initial_comparison(x)

# S4 method for class 'single_benchmark'
initial_comparison(x)

initial_comparison(x) <- value

# S4 method for class 'single_benchmark,data.frame'
initial_comparison(x) <- value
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
