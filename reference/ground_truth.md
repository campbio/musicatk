# Retrieve the ground_truth from a full_benchmark object

The `ground_truth` is a
[`musica`](https://campbio.github.io/musicatk/reference/musica-class.md)
object that contains the true signatures and exposures.

## Usage

``` r
ground_truth(x)

# S4 method for class 'full_benchmark'
ground_truth(x)

ground_truth(x) <- value

# S4 method for class 'full_benchmark,musica'
ground_truth(x) <- value
```

## Arguments

- x:

  A
  [`full_benchmark`](https://campbio.github.io/musicatk/reference/full_benchmark-class.md)
  object.

- value:

  A
  [`musica`](https://campbio.github.io/musicatk/reference/musica-class.md)
  object containing the ground truth.

## Value

A
[`musica`](https://campbio.github.io/musicatk/reference/musica-class.md)
object containing the ground truth.
