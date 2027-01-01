# Run the benchmark framework on a prediction

Perform benchmarking on a signature discovery prediction compared to a
ground truth. Potential errors in the predicted signatures, such as
composite or duplicate signatures are adjusted, and a summary of the
accuracy of the prediction is given.

## Usage

``` r
benchmark(
  full_benchmark,
  prediction_musica,
  prediction_model_id,
  prediction_modality,
  prediction_result_name = "result",
  method_id = NULL,
  threshold = 0.8,
  adjustment_threshold = 0.9,
  re_method = "prop",
  description = NULL,
  plot = TRUE,
  make_copy = FALSE
)
```

## Arguments

- full_benchmark:

  An object of class
  [`full_benchmark`](https://campbio.github.io/musicatk/reference/full_benchmark-class.md)
  created with the
  [create_benchmark](https://campbio.github.io/musicatk/reference/create_benchmark.md)
  function or returned from a previous `benchmark` run.

- prediction_musica:

  An object of class
  [`musica`](https://campbio.github.io/musicatk/reference/musica-class.md)
  containing the predicted signatures and exposures to benchmark.

- prediction_model_id:

  The model id of the prediction to be located within prediction_musica

- prediction_modality:

  The modality of the prediction to benchmark, `"SBS96"` or `"DBS78"`.
  It must be the modality of the ground truth (the table name given by
  [create_benchmark](https://campbio.github.io/musicatk/reference/create_benchmark.md)).

- prediction_result_name:

  Name of the result list entry prediction to benchmark. Default
  `"result"`.

- method_id:

  An identifier for the prediction being benchmarked. If not supplied,
  it will be automatically set to the variable name of the prediction
  provided. Default `NULL`.

- threshold:

  Cosine similarity cutoff for comparing predicted and true signatures.
  Default `0.8`.

- adjustment_threshold:

  Cosine similarity value of high confidence. Comparisons that meet this
  cutoff are assumed to be likely, while those that fall below the
  cutoff will be disregarded if the predicted signature is already
  captured above the threshold. Default `0.9`.

- re_method:

  Method for reconstruction error calculation, either proportion or raw.
  Default `"prop"`.

- description:

  Further details about the prediction being benchmarked. Default
  `NULL`.

- plot:

  If `FALSE`, plots will be suppressed. Default `TRUE`.

- make_copy:

  If `TRUE`, the `full_benchmark` object provided will not be modified
  and a new object will be returned. If `FALSE`, the object provided
  will be modified and nothing will be returned. Default `FALSE`.

## Value

If `make_copy == TRUE`, a new `full_benchmark` object is returned. If
`make_copy == FALSE`, nothing is returned.

## Details

The prediction goes through three stages. *Initial* is the prediction as
given. In *Intermediate*, predicted signatures that duplicate a true
signature are merged: each predicted signature joins the true signature
it matches best, and the signatures of a group are replaced by their
exposure-weighted mean. In *Final*, each composite (a predicted
signature matching several true signatures) is split into
`"<true signature>_like"` pieces: the composite is fitted to those true
signatures with non-negative least squares, and each mutation type's
probability is divided among them in proportion to the fit. A true
signature with no weight in the fit gets no piece. The pieces add up to
the composite and keep its noise, and each gets the composite's exposure
times its share of the composite. Then a piece and another predicted
signature that match the same true signature best are merged, as in
Intermediate.

The run's summary, one row of
[method_view_summary](https://campbio.github.io/musicatk/reference/method_view_summary.md),
has these columns:

- Num Found, Num Missing:

  True signatures matched, and not matched, in the Final stage.

- Num Direct Matched, Num Spurious, Num Duplicates, Num Composites, Num
  Dup/Comp:

  Each Initial predicted signature is counted once. A duplicate matches
  a true signature that another predicted signature also matches; a
  composite matches several true signatures; Dup/Comp is both. Otherwise
  it is a direct match (one true signature) or spurious (none).

- Initial RE, Final RE:

  Reconstruction error of the Initial and Final predictions, by
  `re_method`.

- Mean CS, Min CS, Max CS:

  Mean, minimum and maximum, over the true signatures found, of each
  one's best cosine similarity in the Final stage; `NA` if none was
  found.

- Sigs Found:

  The true signatures found.

## Examples

``` r
data(synthetic_breast_counts)
data(synthetic_breast_true_exposures)
data(cosmic_v2_sigs)
true_sigs <- c("SBS1", "SBS2", "SBS3", "SBS8", "SBS13", "SBS17", "SBS18",
  "SBS26")
true_signatures <- signatures(cosmic_v2_sigs)[,true_sigs]
full_benchmark <- create_benchmark(true_signatures,
  synthetic_breast_true_exposures, synthetic_breast_counts, "SBS96")
#> 'x' has no row names, so its rows are assumed to be in the standard SBS96 order (C>A_ACA, C>A_ACC, ...).
prediction_musica <- create_musica_from_counts(synthetic_breast_counts,
  "SBS96")
#> 'x' has no row names, so its rows are assumed to be in the standard SBS96 order (C>A_ACA, C>A_ACC, ...).
discover_signatures(prediction_musica, "SBS96", 8, "nmf")
benchmark(full_benchmark, prediction_musica, "nmf8", "SBS96")
#> No method_id provided, automatically generated method_id: nmf8
#> 
#> Comparing to true signatures (initial)...
#> Correcting duplicates...
#> Comparing to true signatures (post duplicates corrected)...
#> Correcting composites...
#> Comparing to true signatures (post composites corrected)...
#> Creating summary...
#> Creating individual benchmark object...
#> Updating full benchmark object...
#> Generating plots...






#> `geom_smooth()` using formula = 'y ~ x'

#>      Num Found Num Direct Matched Num Missing Num Spurious Num Duplicates
#> nmf8         8                  8           0            0              0
#>      Num Composites Num Dup/Comp Initial RE Final RE Mean CS Min CS Max CS
#> nmf8              0            0     28.282   28.282   0.954  0.883  0.999
#>                                              Sigs Found
#> nmf8 SBS1, SBS2, SBS3, SBS8, SBS13, SBS17, SBS18, SBS26
#> 
#> Done.

data(synthetic_breast_counts)
data(synthetic_breast_true_exposures)
data(example_predicted_sigs)
data(example_predicted_exp)
true_sigs <- c("SBS1", "SBS2", "SBS3", "SBS8", "SBS13", "SBS17", "SBS18",
  "SBS26")
true_signatures <- signatures(cosmic_v2_sigs)[,true_sigs]
full_benchmark <- create_benchmark(true_signatures,
  synthetic_breast_true_exposures, synthetic_breast_counts, "SBS96")
#> 'x' has no row names, so its rows are assumed to be in the standard SBS96 order (C>A_ACA, C>A_ACC, ...).
prediction_musica <- create_musica_from_counts(synthetic_breast_counts,
  "SBS96")
#> 'x' has no row names, so its rows are assumed to be in the standard SBS96 order (C>A_ACA, C>A_ACC, ...).
add_result(example_predicted_sigs, example_predicted_exp, prediction_musica,
  "result", "SBS96", "example_k8")
benchmark(full_benchmark, prediction_musica, "example_k8", "SBS96")
#> No method_id provided, automatically generated method_id: example_k8
#> 
#> Comparing to true signatures (initial)...
#> Correcting duplicates...
#> Comparing to true signatures (post duplicates corrected)...
#> Correcting composites...
#> Comparing to true signatures (post composites corrected)...
#> Creating summary...
#> Creating individual benchmark object...
#> Updating full benchmark object...
#> Generating plots...






#> `geom_smooth()` using formula = 'y ~ x'

#>            Num Found Num Direct Matched Num Missing Num Spurious Num Duplicates
#> example_k8         8                  8           0            0              0
#>            Num Composites Num Dup/Comp Initial RE Final RE Mean CS Min CS
#> example_k8              0            0     28.282   28.282   0.954  0.883
#>            Max CS                                         Sigs Found
#> example_k8  0.999 SBS1, SBS2, SBS3, SBS8, SBS13, SBS17, SBS18, SBS26
#> 
#> Done.
```
