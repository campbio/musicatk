# Retrieve the method_view_summary from a full_benchmark object

The `method_view_summary` is a data.frame with one row per benchmark run
(the row names are the method IDs). Its columns are described in
[benchmark](https://campbio.github.io/musicatk/reference/benchmark.md).

## Usage

``` r
method_view_summary(x)

# S4 method for class 'full_benchmark'
method_view_summary(x)

method_view_summary(x) <- value

# S4 method for class 'full_benchmark,data.frame'
method_view_summary(x) <- value
```

## Arguments

- x:

  A
  [`full_benchmark`](https://campbio.github.io/musicatk/reference/full_benchmark-class.md)
  object.

- value:

  A data.frame containing the method_view_summary.

## Value

A data.frame containing the method view summary
