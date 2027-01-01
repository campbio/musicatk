# Retrieve the sig_view_summary from a full_benchmark object

The `sig_view_summary` is a data.frame with one row per true signature
(the row names are the signature names), summarizing the Final stage of
every benchmark run: the number of runs that found and missed the
signature (`"Times Found"`, `"Times Missed"`), the mean, minimum and
maximum over those runs of its best cosine similarity (`"Mean CS"`,
`"Min CS"`, `"Max CS"`; `NA` if it was never found), and the runs that
found it (`"Methods Found"`).

## Usage

``` r
sig_view_summary(x)

# S4 method for class 'full_benchmark'
sig_view_summary(x)

sig_view_summary(x) <- value

# S4 method for class 'full_benchmark,data.frame'
sig_view_summary(x) <- value
```

## Arguments

- x:

  A
  [`full_benchmark`](https://campbio.github.io/musicatk/reference/full_benchmark-class.md)
  object.

- value:

  A data.frame containing the sig_view_summary

## Value

A data.frame containing the signature view summary
