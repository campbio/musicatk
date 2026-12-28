# Calculates 1 - Jensen-Shannon Divergences between all pairs of columns between two matrices

Calculates 1 - Jensen-Shannon Divergences between all pairs of columns
between two matrices

## Usage

``` r
.jsd(p, q, epsilon = 1e-07)
```

## Arguments

- p:

  First matrix

- q:

  Second matrix

- epsilon:

  Number to add to all probabilities. Default `0.0000001`.

## Value

Returns matrix of 1 - Jensen-Shannon Divergences
