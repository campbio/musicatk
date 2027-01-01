# Get a single_benchmark object

Access a
[`single_benchmark`](https://campbio.github.io/musicatk/reference/single_benchmark-class.md)
object containing information from an individual benchmark run from a
[`full_benchmark`](https://campbio.github.io/musicatk/reference/full_benchmark-class.md)
object.

## Usage

``` r
benchmark_get_entry(full_benchmark, method_id)
```

## Arguments

- full_benchmark:

  The
  [`full_benchmark`](https://campbio.github.io/musicatk/reference/full_benchmark-class.md)
  object that contains the desired
  [`single_benchmark`](https://campbio.github.io/musicatk/reference/single_benchmark-class.md)
  object

- method_id:

  The identifier for the desired
  [`single_benchmark`](https://campbio.github.io/musicatk/reference/single_benchmark-class.md)
  object

## Value

A
[`single_benchmark`](https://campbio.github.io/musicatk/reference/single_benchmark-class.md)
object

## Examples

``` r
data(full_benchmark_example)
indv_benchmark <- benchmark_get_entry(full_benchmark_example, "example_k8")
```
