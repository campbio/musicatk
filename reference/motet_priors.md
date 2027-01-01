# Set the priors of the MOTET model

Creates the priors used by
[`motet`](https://campbio.github.io/musicatk/reference/motet.md). The
defaults suit most data.

## Usage

``` r
motet_priors(
  alpha = NULL,
  mu = NULL,
  sigma = c(shape = 3, rate = 3),
  lkj = 0.5,
  theta = 2
)
```

## Arguments

- alpha:

  Concentration of the Dirichlet prior of the signatures. `NULL` (the
  default) uses 0.5 for tables whose name starts with `"SBS"` and 0.25
  for other tables. Otherwise one positive number for every modality, or
  a list named by modality whose entries are one positive number or one
  per motif. Modalities missing from the list get the default.

- mu:

  Shape and scale of the inverse-Gamma prior of the mean activity of
  each process: two positive numbers, `c(shape, scale)`, or `NULL` (the
  default) to set them as described in Details.

- sigma:

  Shape and rate of the Gamma prior of the coefficient of variation of
  each process's activities: two positive numbers. Default
  `c(shape = 3, rate = 3)`.

- lkj:

  Shape of the LKJ prior of the correlation of the log activities: one
  positive number. Values below 1 favour stronger correlations. Default
  `0.5`.

- theta:

  Concentration of the Dirichlet prior of each process's split between
  modalities: one positive number for every modality, or positive
  numbers named by modality. Modalities missing from a named vector get
  the default. Default `2`.

## Value

A list with the entries `alpha`, `mu`, `sigma`, `lkj` and `theta`, to
pass to
[`motet`](https://campbio.github.io/musicatk/reference/motet.md).

## Details

MOTET's priors are:

- each process's signature in a modality follows a Dirichlet
  distribution with concentration `alpha` (one value per motif). An
  `alpha` below 1 favours sparse signatures, with a few motifs carrying
  most of the weight;

- the mean activity `mu` of each process follows an inverse-Gamma
  distribution (shape, scale);

- the coefficient of variation `sigma` of each process's activities
  follows a Gamma distribution (shape, rate). Neither prior shrinks a
  process that the data don't support to zero: the inverse-Gamma prior
  on `mu` has almost no weight near zero, so such a process keeps a
  small mean activity, and it is pruning
  ([`motet_pruning`](https://campbio.github.io/musicatk/reference/motet_pruning.md))
  that leaves it out of the stored model;

- the correlation of the log activities of all processes follows an LKJ
  distribution with shape `lkj`;

- the split of each process between the modalities, `epsilon`, follows a
  Dirichlet distribution with concentration `theta`. It controls how
  readily a process spreads across modalities: the default, 2, mildly
  favours spreading, and values below 1 favour processes that belong to
  one modality.

When `mu` is `NULL`, its prior depends on the `offset` argument of
[`motet`](https://campbio.github.io/musicatk/reference/motet.md). With
the offset, activities are measured relative to each sample's number of
mutations, and the prior has shape 2 and a median of 1 divided by the
number of processes, an even split. Without it, the prior is tuned from
the data: the inverse-Gamma distribution whose 25%, 50% and 75%
quantiles best match those of each sample's number of mutations, over
all modalities, divided by the number of processes.

## See also

[`motet`](https://campbio.github.io/musicatk/reference/motet.md),
[`motet_pruning`](https://campbio.github.io/musicatk/reference/motet_pruning.md)

## Examples

``` r
# The default priors
motet_priors()
#> $alpha
#> NULL
#> 
#> $mu
#> NULL
#> 
#> $sigma
#> shape  rate 
#>     3     3 
#> 
#> $lkj
#> [1] 0.5
#> 
#> $theta
#> [1] 2
#> 
# Favour processes that belong to one modality
motet_priors(theta = 0.5)
#> $alpha
#> NULL
#> 
#> $mu
#> NULL
#> 
#> $sigma
#> shape  rate 
#>     3     3 
#> 
#> $lkj
#> [1] 0.5
#> 
#> $theta
#> [1] 0.5
#> 
# Less sparse signatures in every modality
motet_priors(alpha = 1)
#> $alpha
#> [1] 1
#> 
#> $mu
#> NULL
#> 
#> $sigma
#> shape  rate 
#>     3     3 
#> 
#> $lkj
#> [1] 0.5
#> 
#> $theta
#> [1] 2
#> 
```
