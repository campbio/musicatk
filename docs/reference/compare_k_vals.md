# Compare k values

Compare the stability and error of various k values to help determine
the correct number of signatures (k).

## Usage

``` r
compare_k_vals(
  musica,
  modality,
  reps = 100,
  min_k = 1,
  max_k = 10,
  error_type = "prop",
  algorithm = "nmf"
)
```

## Arguments

- musica:

  A
  [`musica`](https://www.camplab.net/musicatk/reference/musica-class.md)
  object.

- modality:

  The modality to use, either "SBS96", "DBS78", or "IND83".

- reps:

  Number of times prediction is performed. For each replicate, the count
  table data is perturbed. Multiple replicates allows for stability
  analysis by calculating silhouette width on the multiple results.
  Default `100`.

- min_k:

  Lower range of number of signatures for discovery. Default `1`.

- max_k:

  Upper range of number of signatures for discovery. Default `10`.

- error_type:

  Whether to calculate reconstruction error by proportions ("prop") or
  raw counts ("raw"). Default `"prop"`.

- algorithm:

  Algorithm for signature discovery. Default `"nmf"`.

## Value

a data.frame with stats for each k value tested

## Examples

``` r
data(musica)
compare_k_vals(musica, "SBS96", reps = 3, min_k = 1, max_k = 5)
#> 
#> k = 1:
#> Calculating signatures on original count table...
#> 
#> Replicate 1 of 3...
#> Replicate 2 of 3...
#> Replicate 3 of 3...
#> 
#> k = 2:
#> Calculating signatures on original count table...
#> 
#> Replicate 1 of 3...
#> Replicate 2 of 3...
#> Replicate 3 of 3...
#> 
#> k = 3:
#> Calculating signatures on original count table...
#> 
#> Replicate 1 of 3...
#> Replicate 2 of 3...
#> Replicate 3 of 3...
#> 
#> k = 4:
#> Calculating signatures on original count table...
#> 
#> Replicate 1 of 3...
#> Replicate 2 of 3...
#> Replicate 3 of 3...
#> 
#> k = 5:
#> Calculating signatures on original count table...
#> 
#> Replicate 1 of 3...
#> Replicate 2 of 3...
#> Replicate 3 of 3...
#> Warning: Removed 1 row containing missing values or values outside the scale range
#> (`geom_line()`).
#> Warning: Removed 1 row containing missing values or values outside the scale range
#> (`geom_point()`).

#>   k sil_width min_sil_width max_sil_width sd_sil_width sterror_sil_width
#> 1 1        NA            NA            NA           NA                NA
#> 2 2 0.9008376     0.8627095     0.9390019   0.02899181       0.010250152
#> 3 3 0.8756031     0.8359853     0.9245012   0.02852752       0.008235184
#> 4 4 0.7901862     0.6605269     0.9258580   0.09965626       0.024914066
#> 5 5 0.3881792    -0.7552080     0.7598693   0.51976800       0.116223658
#>       error min_error max_error  sd_error sterror_error
#> 1 11.502652 11.240106 11.657203 0.1984850     0.0992425
#> 2  7.811604  7.412064  8.160440 0.3148972     0.1574486
#> 3  4.613828  3.908073  4.948643 0.4870974     0.2435487
#> 4  3.573601  2.860600  3.952720 0.4890694     0.2445347
#> 5  3.195111  2.464967  3.532918 0.4916848     0.2458424
```
