# Set the priors of the MOTIVE model

Creates the priors used by
[`motive`](https://campbio.github.io/musicatk/reference/motive.md). Each
one can be left at its default, set once for every modality, or set per
modality with a list named by modality (count table names such as
`"SBS96"`).

## Usage

``` r
motive_priors(
  alpha = NULL,
  mu = NULL,
  sigma = c(shape = 3, rate = 3),
  lkj = 0.5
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

  Shape and scale of the inverse-Gamma prior of the mean exposure of
  each signature. `NULL` (the default) tunes them from the data.
  Otherwise a list named by modality of two positive numbers,
  `c(shape, scale)`; modalities missing from the list are tuned. The two
  numbers may be named, in either order, as in
  `c(shape = 3, scale = 100)`.

- sigma:

  Shape and rate of the Gamma prior of the coefficient of variation of
  each signature's exposures: two positive numbers for every modality,
  or a list named by modality of them. Modalities missing from the list
  get the default. The two numbers may be named, in either order.
  Default `c(shape = 3, rate = 3)`.

- lkj:

  Shape of the LKJ prior of the correlation of the log exposures: one
  positive number. Values below 1 favour stronger correlations. Default
  `0.5`.

## Value

A list with the entries `alpha`, `mu`, `sigma` and `lkj`, to pass to
[`motive`](https://campbio.github.io/musicatk/reference/motive.md).

## Details

MOTIVE's priors are:

- each signature of modality *m* follows a Dirichlet distribution with
  concentration `alpha` (one value per motif);

- the mean exposure `mu` of each signature of modality *m* follows an
  inverse-Gamma distribution (shape, scale);

- the coefficient of variation `sigma` of each signature's exposures
  follows a Gamma distribution (shape, rate);

- the correlation of the log exposures of all signatures follows an LKJ
  distribution with shape `lkj`.

The defaults copy the research implementation of MOTIVE, apart from the
tuning of `mu`. An `alpha` below 1 favours sparse signatures, with a few
motifs carrying most of the weight. The defaults, 0.5 for tables whose
name starts with `"SBS"` and 0.25 for other tables, lie near the
concentration of a Dirichlet distribution fitted to the COSMIC v3.6
signatures.

When `mu` isn't given for a modality, its prior is tuned from the data:
the inverse-Gamma distribution whose 25%, 50% and 75% quantiles best
match those of each sample's total number of mutations in that modality
divided by its number of signatures, a rough exposure per signature.

## See also

[`motive`](https://campbio.github.io/musicatk/reference/motive.md)

## Examples

``` r
# The default priors
motive_priors()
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
# Less sparse signatures in every modality
motive_priors(alpha = 1)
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
# A fixed prior for the mean exposure of DBS78 signatures
motive_priors(mu = list(DBS78 = c(3, 100)))
#> $alpha
#> NULL
#> 
#> $mu
#> $mu$DBS78
#> shape scale 
#>     3   100 
#> 
#> 
#> $sigma
#> shape  rate 
#>     3     3 
#> 
#> $lkj
#> [1] 0.5
#> 
```
