# Retrieve the indv_benchmarks list from a full_benchmark object

The `indv_benchmarks` list is a list of
[`single_benchmark`](https://campbio.github.io/musicatk/reference/single_benchmark-class.md)
objects, each containing information about a single benchmark run.

## Usage

``` r
indv_benchmarks(x)

# S4 method for class 'full_benchmark'
indv_benchmarks(x)

indv_benchmarks(x) <- value

# S4 method for class 'full_benchmark,list'
indv_benchmarks(x) <- value
```

## Arguments

- x:

  A
  [`full_benchmark`](https://campbio.github.io/musicatk/reference/full_benchmark-class.md)
  object.

- value:

  A list of
  [`single_benchmark`](https://campbio.github.io/musicatk/reference/single_benchmark-class.md)
  objects.

## Value

A list of
[`single_benchmark`](https://campbio.github.io/musicatk/reference/single_benchmark-class.md)
objects
