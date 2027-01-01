# Retrieve the single summary from a single_benchmark object

The `single_summary` is a one-row data.frame with the summary
information from the benchmark run, as in
[method_view_summary](https://campbio.github.io/musicatk/reference/method_view_summary.md).

## Usage

``` r
single_summary(x)

# S4 method for class 'single_benchmark'
single_summary(x)

single_summary(x) <- value

# S4 method for class 'single_benchmark,data.frame'
single_summary(x) <- value
```

## Arguments

- x:

  A
  [`single_benchmark`](https://campbio.github.io/musicatk/reference/single_benchmark-class.md)
  object.

- value:

  A one-row data.frame containing the summary information for the run.

## Value

A data.frame containing the summary.
