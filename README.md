<!-- badges: start -->
[![R-CMD-check](https://github.com/campbio/musicatk/actions/workflows/R-CMD-check.yaml/badge.svg?branch=master)](https://github.com/campbio/musicatk/actions/workflows/R-CMD-check.yaml) <!-- badges: end -->


Mutational Signature Comprehensive Analysis Toolkit
================

# Introduction

A variety of exogenous exposures or endogenous biological processes can
contribute to the overall mutational load observed in human tumors. Many
different mutational patterns, or “mutational signatures”, have been
identified across different tumor types. These signatures can provide a
record of environmental exposure and can give clues about the etiology
of carcinogenesis. The Mutational Signature Comprehensive Analysis
Toolkit (musicatk) has utilities for extracting variants from a variety
of file formats, contains multiple methods for discovery of novel
signatures or prediction of known signatures, as well as many types of
downstream visualizations for exploratory analysis. This package has the
ability to parse and combine multiple motif classes in the mutational
signature discovery or prediction processes. Mutation motifs include
single base substitutions (SBS), double base substitutions (DBS),
insertions (INS) and deletions (DEL).

<img width="901" alt="image" src="https://github.com/user-attachments/assets/7c2d430e-0924-474a-b800-94b119c6d1b1">
<img width="903" alt="image" src="https://github.com/user-attachments/assets/5cc5ec7c-ee69-4625-aae6-dc75d49c1cf4">

# Models

musicatk offers three kinds of model, all working on the count tables
built from your variants.

## Discovering signatures

<img src="man/figures/models-discovery.svg" width="800" alt="A matrix of mutation counts, motifs by samples, approximated by a signatures matrix times an exposures matrix">

`discover_signatures()` finds signatures de novo: it factors the count
table into a set of signatures, each a spectrum over the mutation motifs,
and the exposure of every sample to each of them. It uses non-negative
matrix factorization (NMF) or latent Dirichlet allocation (LDA).
`compare_k_vals()` helps choose the number of signatures, and
`benchmark()` compares the signatures found with a known ground truth.
See
[Analysis in the R console](https://campbio.github.io/musicatk/articles/tutorial_tcga_cnsl.html)
and [Benchmarking signature predictions](https://campbio.github.io/musicatk/articles/benchmarking_tutorial.html).

## Predicting exposures to known signatures

<img src="man/figures/models-prediction.svg" width="800" alt="A sample's mutational spectrum and a set of known signatures give the share of the sample's mutations that each signature explains">

When the signatures are already known, `predict_exposure()` estimates how
much each contributes to every sample, with LDA or decompTumor2Sig. The
signatures can be COSMIC's (v2 or v3) or ones discovered earlier, and
`auto_predict_grid()` first narrows a large set down to the signatures
that are active in the cohort, or in each group of samples. See
[Analysis in the R console](https://campbio.github.io/musicatk/articles/tutorial_tcga_cnsl.html).

## Analyzing several modalities together

<img src="man/figures/models-multimodal.svg" width="800" alt="Left, MOTIVE: separate signatures for SBS, DBS and indels, with dashed links between signatures whose exposures are correlated. Right, MOTET: one mutational process with a signature in each modality and its mutations split between them">

One mutational process can produce more than one type of mutation: tobacco
smoke, for example, leaves single base substitutions, double base
substitutions and indels. The count tables of the modalities can be joined
with `combine_count_tables()` and used with the models above, or analyzed
with two Bayesian models fitted with Stan:

- **MOTIVE** (`motive()`) estimates a separate set of signatures for each
  modality, together with the correlations between their exposures across
  the samples. Signatures in different modalities that rise and fall
  together are likely to come from the same process. See
  [Multimodal signature analysis with MOTIVE](https://campbio.github.io/musicatk/articles/tutorial_motive.html).
- **MOTET** (`motet()`) estimates mutational processes (MPs) shared by the
  modalities. Each process has a signature in every modality, a single
  activity in each sample, and an estimate of how its mutations divide
  between the modalities. Processes that are not needed are pruned after
  the fit. See
  [Mutational Processes (MPs) with MOTET](https://campbio.github.io/musicatk/articles/tutorial_motet.html).


# Installation

Currently musicatk can be installed from on Bioconductor using the
following code:

``` r
if (!requireNamespace("BiocManager", quietly=TRUE)){
    install.packages("BiocManager")}
BiocManager::install("musicatk")
```

To install the latest version from Github, use the following code:

``` r
if (!requireNamespace("devtools", quietly=TRUE)){
    install.packages("devtools")}

library(devtools)
install_github("campbio/musicatk")
```

The package can be loaded using the `library` command.

``` r
library(musicatk)
```

# Tutorials

Detailed usage tutorials are available on the [musicatk website](https://campbio.github.io/musicatk/) under the 'Vignettes' drop-down.

