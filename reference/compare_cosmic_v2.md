# Compare a result object to COSMIC V2 SBS Signatures (combination whole-exome and whole-genome)

Compare a result object to COSMIC V2 SBS Signatures (combination
whole-exome and whole-genome)

## Usage

``` r
compare_cosmic_v2(
  musica,
  model_id,
  modality = "SBS96",
  result_name = "result",
  metric = "cosine",
  threshold = 0.9,
  result_rename = deparse(substitute(result)),
  decimals = 2,
  same_scale = FALSE
)
```

## Arguments

- musica:

  A
  [`musica`](https://campbio.github.io/musicatk/reference/musica-class.md)
  object.

- model_id:

  The name of the model containing the signatures to compare.

- modality:

  Compare to SBS, DBS, or Indel. Default `"SBS96"`

- result_name:

  Name of the result list entry. Default `"result"`.

- metric:

  One of `"cosine"` for cosine similarity or `"jsd"` for 1 minus the
  Jensen-Shannon Divergence. Default `"cosine"`.

- threshold:

  threshold for similarity

- result_rename:

  title for plot user result signatures

- decimals:

  Specifies rounding for similarity metric displayed. Default `2`.

- same_scale:

  If `TRUE`, the scale of the probability for each signature will be the
  same. If `FALSE`, then the scale of the y-axis will be adjusted for
  each signature. Default `TRUE`.

## Value

Returns the comparisons

## Examples

``` r
data(res)
compare_cosmic_v2(res, model_id = "res", threshold = 0.7)

#>      cosine x_sig_index y_sig_index x_sig_name y_sig_name
#> 7 0.9939302           3           7 Signature3       SBS7
#> 3 0.8310391           2           4 Signature2       SBS4
#> 2 0.8255290           1          13 Signature1      SBS13
#> 1 0.8206732           1           2 Signature1       SBS2
#> 4 0.7963291           2          18 Signature2      SBS18
#> 8 0.7917483           3          11 Signature3      SBS11
#> 6 0.7818278           2          29 Signature2      SBS29
#> 5 0.7745834           2          24 Signature2      SBS24
#> 9 0.7650719           3          30 Signature3      SBS30
```
