# Retrieve the threshold from a single_benchmark object

The `threshold` is the cosine similarity cutoff for comparing predicted
and true signatures.

## Usage

``` r
threshold(x)

# S4 method for class 'single_benchmark'
threshold(x)

threshold(x) <- value

# S4 method for class 'single_benchmark,numeric'
threshold(x) <- value
```

## Arguments

- x:

  A
  [`single_benchmark`](https://campbio.github.io/musicatk/reference/single_benchmark-class.md)
  object.

- value:

  The threshold

## Value

The threshold value.
