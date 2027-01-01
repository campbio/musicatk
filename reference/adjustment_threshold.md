# Retrieve the adjustment_threshold from a single_benchmark object

The `adjustment_threshold` is a cosine similarity value of high
confidence.Comparisons that meet this cutoff are assumed to be likely,
while those that fall below the cutoff will be disregarded if the
predicted signature is already captured above the threshold.

## Usage

``` r
adjustment_threshold(x)

# S4 method for class 'single_benchmark'
adjustment_threshold(x)

adjustment_threshold(x) <- value

# S4 method for class 'single_benchmark,numeric'
adjustment_threshold(x) <- value
```

## Arguments

- x:

  A
  [`single_benchmark`](https://campbio.github.io/musicatk/reference/single_benchmark-class.md)
  object.

- value:

  The adjustment_threshold

## Value

The adjustment_threshold value.
