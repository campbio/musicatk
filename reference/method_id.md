# Retrieve the method id from a single_benchmark object

The `method_id` is the identifier for the benchmark run.

## Usage

``` r
method_id(x)

# S4 method for class 'single_benchmark'
method_id(x)

method_id(x) <- value

# S4 method for class 'single_benchmark,character'
method_id(x) <- value
```

## Arguments

- x:

  A
  [`single_benchmark`](https://campbio.github.io/musicatk/reference/single_benchmark-class.md)
  object.

- value:

  An identifier for the benchmark run.

## Value

A character string, the method ID.
