# Benchmarking signature predictions against a ground truth

## Introduction

There are many different tools available to perform mutational
signatures analysis. In order to compare their performances, or to
benchmark a new tool against existing methods, there needs to be a
standard way to evaluate how accurate the results are. To evaluate
result accuracy, we must have the ground truth signatures and exposures.
Then, the predicted signatures and exposures can be compared to the
truth, and the differences can be quantified.

Comparing prediction to ground truth necessitates mapping predicted
signatures to true signatures. In order to achieve a one-to-one matching
of predicted and true signatures, several artifacts need to be accounted
for. This includes duplicate signatures, where multiple predicted
signatures have similarity to the same true signature, and composite
signatures, where one predicted signature has similarity to multiple
true signatures. Missing signatures (true signatures that were not
recovered in the prediction) and spurious signatures (predicted
signatures that do not correlate to any true signature) must also be
noted.

In the benchmarking procedure below, these artifacts are addressed and
plots and summary tables are generated to qualitatively and
quantitatively assess how accurate the predicted results are compared to
the ground truth. The process can be run multiple times for different
predictions, and the summary tables will aggregate the results from the
multiple runs, allowing for easy comparison between different tools or
methods.

\
[`library`](https://rdrr.io/r/base/library.html)`(`[`musicatk`](https://campbio.github.io/musicatk/)`)`

    ## Loading required package: NMF

    ## Loading required package: registry

    ## Loading required package: rngtools

    ## Loading required package: cluster

    ## NMF - BioConductor layer [OK] | Shared memory capabilities [NO: bigmemory] | Cores 2/2

    ##   To enable shared memory capabilities, try: install.extras('
    ## NMF
    ## ')

    ## 
    ## Attaching package: 'NMF'

    ## The following object is masked from 'package:generics':
    ## 
    ##     fit

    ## 
    ## Attaching package: 'musicatk'

    ## The following objects are masked from 'package:Biobase':
    ## 
    ##     description, description<-

## Step 1. Initializing the Benchmarking Structure

Results from all analyses related to the same ground truth signatures
and exposures can be stored in one `full_benchmark` object. Benchmarking
can be performed on multiple prediction instances and stored in one
place, allowing for easy comparison between discovery methods or
discovery parameters.

The `full_benchmark` object is initialized using the ground truth
signatures and exposures, both of which must be a matrix, as well as the
mutation count table and modality. The signatures matrix should contain
signatures as columns and mutation types as rows. Each cell details that
mutation type’s percent contribution to the given signature. The
exposures matrix should contain signatures as columns and samples as
rows. Each cell details the number of mutations in the sample that are
attributed to the given signature. The count table should contain
mutation types as rows and samples as columns.

The example below prepares a `full_benchmark` object using a synthetic
breast cancer dataset provided in the package.

\
`# prepare true signatures`\
`true_sigs`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``"SBS1"``, ``"SBS2"``, ``"SBS3"``, ``"SBS8"``, ``"SBS13"``, ``"SBS17"``, ``"SBS18"``, ``"SBS26"``)`\
`true_signatures`` ``<-`` `[`signatures`](https://campbio.github.io/musicatk/reference/signatures.md)`(``cosmic_v2_sigs``)``[``,``true_sigs``]`\
\
`# load true exposures`\
[`data`](https://rdrr.io/r/utils/data.html)`(``"synthetic_breast_true_exposures"``)`\
`true_exposures`` ``<-`` ``synthetic_breast_true_exposures`\
\
`# load count table`\
[`data`](https://rdrr.io/r/utils/data.html)`(``"synthetic_breast_counts"``)`\
`count_table`` ``<-`` ``synthetic_breast_counts`

\
`# initialize full benchmark object with ground truth`\
`full_benchmark`` ``<-`` `[`create_benchmark`](https://campbio.github.io/musicatk/reference/create_benchmark.md)`(``true_signatures``, ``true_exposures``, ``count_table``, ``"SBS96"``)`

    ## 'x' has no row names, so its rows are assumed to be in the standard SBS96 order (C>A_ACA, C>A_ACC, ...).

## Step 2. Prepare prediction to benchmark

In order to benchmark the results of signature discovery, the prediction
results must be stored in a `musica` object.

### If signature discovery has already been completed externally

If signature discovery has already been performed and therefore
predicted signatures and predicted exposures already exist, this
information must be stored in a `musica` object using the
`create_musica_from_counts` (or `create_musica_from_variants`) function,
followed by the `add_result` function. Example data is used here. Note
that variant data or a mutation count table must be available in order
to initialize the `musica` object.

\
`# read in predicted signatures`\
[`data`](https://rdrr.io/r/utils/data.html)`(``example_predicted_sigs``)`\
`predicted_sigs`` ``<-`` ``example_predicted_sigs`\
\
`# read in predicted exposures`\
[`data`](https://rdrr.io/r/utils/data.html)`(``"example_predicted_exp"``)`\
`predicted_exposures`` ``<-`` ``example_predicted_exp`\
\
`# create musica object`\
`musica`` ``<-`` `[`create_musica_from_counts`](https://campbio.github.io/musicatk/reference/create_musica_from_counts.md)`(``count_table``, ``"SBS96"``)`

    ## 'x' has no row names, so its rows are assumed to be in the standard SBS96 order (C>A_ACA, C>A_ACC, ...).

\
`# add a result_model object for the prediction`\
[`add_result`](https://campbio.github.io/musicatk/reference/add_result.md)`(``predicted_sigs``, ``predicted_exposures``, ``musica``, result_name ``=`` ``"result"``, modality ``=`` ``"SBS96"``, model_id ``=`` ``"external_prediction"``)`

### If signature discovery has not yet been performed

Alternatively, if signature discovery has not yet been performed, it can
be done via the NMF or LDA algorithms within the musicatk package.
Mutation data can be read in and stored in a `musica` object either from
a file of variants or from a count table using the standard procedure.

In this example, mutation data is stored in a count table, which is used
to create a `musica` object. Signature discovery is then performed using
the NMF algorithm and 8 signatures.

\
`# create musica object from count table`\
`count_table`` ``<-`` ``synthetic_breast_counts`\
`musica`` ``<-`` `[`create_musica_from_counts`](https://campbio.github.io/musicatk/reference/create_musica_from_counts.md)`(``count_table``, ``"SBS96"``)`

    ## 'x' has no row names, so its rows are assumed to be in the standard SBS96 order (C>A_ACA, C>A_ACC, ...).

\
`# prediction`\
[`discover_signatures`](https://campbio.github.io/musicatk/reference/discover_signatures.md)`(``musica``, ``"SBS96"``, num_signatures ``=`` ``8``, algorithm ``=`` ``"nmf"``, result_name ``=`` ``"result"``, model_id ``=`` ``"nmf8"``)`

## Step 3. Perform benchmarking

Once the prediction is stored in a `musica_resut` object, and the ground
truth is stored in a `full_benchmark` object, benchmarking can be
performed for the prediction. To perform benchmarking in the simplest
form with all default parameters, the following command is used. The
inputted `full_benchmark` object is updated within the function, and
nothing is returned. Since no `method_id` is supplied, it is
automatically generated based on the variable name of the provided
prediction.

\
[`benchmark`](https://campbio.github.io/musicatk/reference/benchmark.md)`(``full_benchmark``, ``musica``, prediction_model_id ``=`` ``"nmf8"``, prediction_modality ``=`` ``"SBS96"``, prediction_result_name ``=`` ``"result"``)`

    ## No method_id provided, automatically generated method_id: nmf8

    ## 
    ## Comparing to true signatures (initial)...

    ## Correcting duplicates...

    ## Comparing to true signatures (post duplicates corrected)...

    ## Correcting composites...

    ## Comparing to true signatures (post composites corrected)...

    ## Creating summary...

    ## Creating individual benchmark object...

    ## Updating full benchmark object...

    ## Generating plots...

![](benchmarking_tutorial_files/figure-html/perform%20benchmarking-1.png)![](benchmarking_tutorial_files/figure-html/perform%20benchmarking-2.png)![](benchmarking_tutorial_files/figure-html/perform%20benchmarking-3.png)![](benchmarking_tutorial_files/figure-html/perform%20benchmarking-4.png)![](benchmarking_tutorial_files/figure-html/perform%20benchmarking-5.png)![](benchmarking_tutorial_files/figure-html/perform%20benchmarking-6.png)

    ## `geom_smooth()` using formula = 'y ~ x'

![](benchmarking_tutorial_files/figure-html/perform%20benchmarking-7.png)

    ##      Num Found Num Direct Matched Num Missing Num Spurious Num Duplicates
    ## nmf8         8                  8           0            0              0
    ##      Num Composites Num Dup/Comp Initial RE Final RE Mean CS Min CS Max CS
    ## nmf8              0            0     28.282   28.282   0.954  0.883  0.999
    ##                                              Sigs Found
    ## nmf8 SBS1, SBS2, SBS3, SBS8, SBS13, SBS17, SBS18, SBS26

    ## 
    ## Done.

### Returning a new object from the benchmarking process

If a new `full_benchmark` object is desired, the `make_copy` argument
can be used to return a new object, leaving the inputted one unchanged.
Below, the nmf8 prediction will be benchmarked and the result is saved
to a new object. For better readability, full plots are suppressed.

\
`new_benchmark`` ``<-`` `[`benchmark`](https://campbio.github.io/musicatk/reference/benchmark.md)`(``full_benchmark``, ``musica``, prediction_model_id ``=`` ``"nmf8"``, prediction_modality ``=`` ``"SBS96"``, prediction_result_name ``=`` ``"result"``, make_copy ``=`` ``TRUE``, plot ``=`` ``FALSE``)`

    ## No method_id provided, automatically generated method_id: nmf8

    ## method_id nmf8 already exists. method_id updated to nmf8.1

    ## 
    ## Comparing to true signatures (initial)...

    ## Correcting duplicates...

    ## Comparing to true signatures (post duplicates corrected)...

    ## Correcting composites...

    ## Comparing to true signatures (post composites corrected)...

    ## Creating summary...

    ## Creating individual benchmark object...

    ## Updating full benchmark object...

    ##        Num Found Num Direct Matched Num Missing Num Spurious Num Duplicates
    ## nmf8.1         8                  8           0            0              0
    ##        Num Composites Num Dup/Comp Initial RE Final RE Mean CS Min CS Max CS
    ## nmf8.1              0            0     28.282   28.282   0.954  0.883  0.999
    ##                                                Sigs Found
    ## nmf8.1 SBS1, SBS2, SBS3, SBS8, SBS13, SBS17, SBS18, SBS26

    ## 
    ## Done.

## Step 4: Downstream analyses and visualization

Any element of the `full_benchmark` or `single_benchmark` objects can be
easily extracted for further individualized analysis, and all plots
generated during the benchmarking process can be recreated.

### Summary Tables

Summary tables can easily be extracted from a `full_benchmark` object to
visualize the results of the full analysis. Both are data.frames. The
method view summary has one row per benchmark run. Its found and missing
counts and its cosine similarities describe the final prediction,
counting each true signature once at its best match, while the
duplicate, composite and spurious counts describe the initial
prediction. The `benchmark` help page describes each column.

\
[`method_view_summary`](https://campbio.github.io/musicatk/reference/method_view_summary.md)`(``full_benchmark``)`

    ##      Num Found Num Direct Matched Num Missing Num Spurious Num Duplicates
    ## nmf8         8                  8           0            0              0
    ##      Num Composites Num Dup/Comp Initial RE Final RE Mean CS Min CS Max CS
    ## nmf8              0            0     28.282   28.282   0.954  0.883  0.999
    ##                                              Sigs Found
    ## nmf8 SBS1, SBS2, SBS3, SBS8, SBS13, SBS17, SBS18, SBS26

The signature view summary has one row per true signature, with how many
runs found it and the mean, minimum and maximum over those runs of its
best cosine similarity in each.

\
[`sig_view_summary`](https://campbio.github.io/musicatk/reference/sig_view_summary.md)`(``full_benchmark``)`

    ##       Times Found Times Missed Mean CS Min CS Max CS Methods Found
    ## SBS1            1            0   0.992  0.992  0.992          nmf8
    ## SBS2            1            0   0.999  0.999  0.999          nmf8
    ## SBS3            1            0   0.897  0.897  0.897          nmf8
    ## SBS8            1            0   0.962  0.962  0.962          nmf8
    ## SBS13           1            0   0.951  0.951  0.951          nmf8
    ## SBS17           1            0   0.968  0.968  0.968          nmf8
    ## SBS18           1            0   0.982  0.982  0.982          nmf8
    ## SBS26           1            0   0.883  0.883  0.883          nmf8

### Accessing individual benchmark results or predictions

Functions to access an individual benchmark from the full object, or to
specifically access a prediction at an any step within a benchmarking
process make individualized downstream analyses easier.

\
`# pull out the single benchmark object for res2 from the full_benchmark object`\
`nmf8_benchmark`` ``<-`` `[`benchmark_get_entry`](https://campbio.github.io/musicatk/reference/benchmark_get_entry.md)`(``full_benchmark``, ``"nmf8"``)`

Once a single benchmark object has been extracted, the three different
predictions within it can be extracted. These include (1) the initial
prediction, before any benchmarking adjustments have been made, (2) the
intermediate prediction, after duplicate signatures have been merged,
and (3) the final prediction, after each composite signature has also
been split into pieces, one for each true signature it matches that has
weight in a fit of the composite. The pieces, named like `SBS3_like`,
add up to the composite and keep its noise, so they are not copies of
the true signatures. A piece and another predicted signature of the same
true signature are then merged, so the final prediction has one
signature per true signature.

\
`# extract the nmf8 prediction before benchmarking adjustments have been made`\
`nmf8_initial_prediction`` ``<-`` `[`benchmark_get_prediction`](https://campbio.github.io/musicatk/reference/benchmark_get_prediction.md)`(``nmf8_benchmark``, ``"initial"``)`\
\
`# extract the nmf8 prediction after duplicate signatures have been corrected, but before composites have been corrected`\
`nmf8_intermediate_prediction`` ``<-`` `[`benchmark_get_prediction`](https://campbio.github.io/musicatk/reference/benchmark_get_prediction.md)`(``nmf8_benchmark``, ``"intermediate"``)`\
\
`# extract the nmf8 prediction at the end of its benchmarking process`\
`nmf8_final_prediction`` ``<-`` `[`benchmark_get_prediction`](https://campbio.github.io/musicatk/reference/benchmark_get_prediction.md)`(``nmf8_benchmark``, ``"final"``)`

### Comparison table between true and predicted signatures

To extract a comparison between the predicted and true signatures from
any step in the benchmarking process, the `benchmark_get_comparison`
function can be used.

\
[`benchmark_get_comparison`](https://campbio.github.io/musicatk/reference/benchmark_get_comparison.md)`(``full_benchmark``, ``"nmf8"``, ``"Initial"``)`

    ##      cosine x_sig_index y_sig_index x_sig_name y_sig_name
    ## 4 0.9994872           3           2 Signature3       SBS2
    ## 7 0.9918452           6           1 Signature6       SBS1
    ## 6 0.9823614           5           7 Signature5      SBS18
    ## 9 0.9678201           8           6 Signature8      SBS17
    ## 3 0.9617141           2           4 Signature2       SBS8
    ## 1 0.9507961           1           5 Signature1      SBS13
    ## 8 0.8973966           7           3 Signature7       SBS3
    ## 5 0.8828151           4           8 Signature4      SBS26

### Recreating plots generated during the benchmarking process

A comparison between predicted and true signatures from any step in the
benchmarking process can be plotted with the `benchmark_plot_comparison`
function.

\
[`benchmark_plot_comparison`](https://campbio.github.io/musicatk/reference/benchmark_plot_comparison.md)`(``full_benchmark``, ``"nmf8"``, ``"Initial"``)`

![](benchmarking_tutorial_files/figure-html/plot%20signature%20comparison-1.png)

    ## TableGrob (10 x 2) "arrange": 2 grobs
    ##   z     cells    name           grob
    ## 1 1 (1-9,1-1) arrange gtable[layout]
    ## 2 2 (1-9,2-2) arrange gtable[layout]

Predicted signatures from any step in the benchmarking process can be
plotted with the `benchmark_plot_signatures` function. All of the
customization options found in the generic `plot_signatures` function,
such as `same_scale`, `show_x_labels`, `show_y_labels`, etc are valid.

\
[`benchmark_plot_signatures`](https://campbio.github.io/musicatk/reference/benchmark_plot_signatures.md)`(``full_benchmark``, ``"nmf8"``, ``"Intermediate"``)`

![](benchmarking_tutorial_files/figure-html/plot%20signatures-1.png)

A comparison between predicted and true exposures from any step in the
benchmarking process can be plotted with the `benchmark_plot_exposures`
function.

\
[`benchmark_plot_exposures`](https://campbio.github.io/musicatk/reference/benchmark_plot_exposures.md)`(``full_benchmark``, ``"nmf8"``, ``"Initial"``)`

    ## `geom_smooth()` using formula = 'y ~ x'

![](benchmarking_tutorial_files/figure-html/plot%20exposure%20comparison-1.png)

To recreate the plots comparing predicted and true exposures
before/after duplicate or composite signatures are corrected, the
`benchmark_plot_duplicate_exposures` and
`benchmark_plot_composite_exposures` functions can be used,
respectively. There are no duplicate or composite signatures for this
example, so no plots are produced here.

\
[`benchmark_plot_duplicate_exposures`](https://campbio.github.io/musicatk/reference/benchmark_plot_duplicate_exposures.md)`(``full_benchmark``, ``"nmf8"``)`

    ## list()

\
[`benchmark_plot_composite_exposures`](https://campbio.github.io/musicatk/reference/benchmark_plot_composite_exposures.md)`(``full_benchmark``, ``"nmf8"``)`

    ## list()
