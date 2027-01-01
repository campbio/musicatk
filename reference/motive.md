# Discover signatures jointly across modalities with MOTIVE

Fits MOTIVE, a Bayesian model that discovers mutational signatures in
several modalities at once, such as single base substitutions (SBS96),
double base substitutions (DBS78) and indels (IND83), with each sample's
exposures correlated across all signatures of all modalities. The model
is fitted with Stan, by Hamiltonian Monte Carlo (NUTS) or variational
inference (ADVI).

## Usage

``` r
motive(
  musica,
  modality,
  num_signatures,
  algorithm = c("nuts", "advi"),
  result_name = "result",
  model_id = NULL,
  chains = 4,
  iter_warmup = 1000,
  iter_sampling = 1000,
  cores = 1,
  seed = 1,
  priors = motive_priors(),
  chain_selection = c("best", "pool"),
  keep_draws = FALSE,
  save_fit = NULL,
  control = list(),
  overwrite = FALSE,
  verbose = TRUE
)
```

## Arguments

- musica:

  A
  [musica](https://campbio.github.io/musicatk/reference/musica-class.md)
  object.

- modality:

  The names of the count tables to fit jointly, such as
  `c("SBS96", "DBS78", "IND83")`. One table is allowed.

- num_signatures:

  The number of signatures of each modality: one number for all of them,
  or one per modality, in the order of `modality` or named by modality.

- algorithm:

  `"nuts"` (Hamiltonian Monte Carlo) or `"advi"` (variational
  inference). Default `"nuts"`.

- result_name:

  Name of the result list entry to store the model in. Default
  `"result"`.

- model_id:

  Name of the model. Default `NULL`, which names it after the numbers of
  signatures, such as `"motive_10_5_5"`.

- chains:

  Number of NUTS chains or ADVI runs. Default `4`.

- iter_warmup:

  Number of NUTS warmup iterations per chain. Default `1000`.

- iter_sampling:

  Number of draws per chain or ADVI run. Default `1000`.

- cores:

  Number of NUTS chains run in parallel. Default `1`.

- seed:

  Seed for Stan and for the initial values. Default `1`.

- priors:

  The priors, from
  [`motive_priors`](https://campbio.github.io/musicatk/reference/motive_priors.md).
  Default
  [`motive_priors()`](https://campbio.github.io/musicatk/reference/motive_priors.md).

- chain_selection:

  `"best"` to keep the best chain, or `"pool"` to pool the chains that
  agree with it. Default `"best"`.

- keep_draws:

  If `TRUE`, the aligned draws of the kept chains are stored with the
  model. Default `FALSE`.

- save_fit:

  The path of a new file to save Stan's output to with
  [`saveRDS()`](https://rdrr.io/pkg/BiocGenerics/man/saveRDS.html): the
  `stanfit` for NUTS, or a list with one entry per ADVI run (its
  `stanfit`, or the error if the run failed). Default `NULL`, not saved.

- control:

  A named list of settings that replace these defaults:
  `adapt_delta = 0.9` and `max_treedepth = 10` (NUTS),
  `rhat_threshold = 1.05`, `rhat_quantile = 0.99` and
  `pool_threshold = 0.9` (chain selection; `rhat_quantile` is above 0
  and at most 1, and 1 compares each chain's largest split R-hat to the
  threshold), `probs = c(0.025, 0.975)` (credible intervals),
  `advi_algorithm = "meanfield"` and `advi_iter = 10000` (ADVI).

- overwrite:

  If `TRUE`, a model already stored at `model_id` is replaced. Default
  `FALSE`.

- verbose:

  If `TRUE`, Stan's progress and musicatk's messages are shown. Default
  `TRUE`.

## Value

The
[musica](https://campbio.github.io/musicatk/reference/musica-class.md)
object with the model added.

## Details

**The model.** Each modality has its own signatures, each a probability
distribution over that modality's motifs, with a Dirichlet prior. Each
sample's exposures to all signatures of all modalities are log-normal:
the log exposures follow a multivariate normal distribution whose
correlation is estimated, so a signature of one modality can inform the
exposures of signatures of another. A sample's counts in each modality
are Poisson, with rates given by that modality's signatures times their
exposures. The priors are set with
[`motive_priors`](https://campbio.github.io/musicatk/reference/motive_priors.md).
All modalities must have the same samples; samples with no mutations in
any of them are left out, with a message.

**Algorithms.** `"nuts"` samples the posterior with Stan's No-U-Turn
sampler; each chain gives `iter_sampling` draws after `iter_warmup`
warmup iterations. `"advi"` runs Stan's automatic differentiation
variational inference once per chain, from different seeds, each giving
`iter_sampling` draws from its approximation. It is much faster, but it
does not work well for this model: it often converges to the wrong
signatures, even on simulated data that NUTS recovers, and its intervals
are less reliable. Use it only to explore quickly, and use NUTS for
results.

**Chain selection.** Signatures can switch labels between chains, and
chains can settle in different modes, so the draws of different chains
can't be pooled as they come. Within each NUTS chain, every draw's
signatures are first matched one to one to those of the chain's draw
with the highest log posterior. With `chain_selection = "best"`, one
chain is kept. NUTS chains are first left out when the 99th percentile
(`control$rhat_quantile`) of the split R-hats of all their quantities
exceeds `control$rhat_threshold`, so a chain can have a few quantities
above the threshold. When every chain is left out, the threshold is
relaxed to keep the best one, with a warning. The remaining chains are
ranked by their mean log posterior and by their approximate marginal
likelihood (Pritchard et al. 2000), with the Borda count deciding. For
ADVI, the run with the highest approximate marginal likelihood is kept.
With `"pool"`, the other chains whose posterior-mean signatures match
the best chain's (an average matched cosine similarity of at least
`control$pool_threshold` in every modality) are aligned to it and
pooled. For NUTS, a warning gives the number of quantities whose R-hat
is above the threshold in the kept draws, and another names any core
parameters among them (`mu`, `sigma` and `correlation`), as these affect
every sample.

**Results.** The result is stored as a multimodal model (see
[multimodal_model](https://campbio.github.io/musicatk/reference/multimodal_model-class.md))
under `model_id`. Each modality's signatures and exposures, the
posterior means, are an ordinary model in that modality, with credible
intervals, so
[`plot_signatures`](https://campbio.github.io/musicatk/reference/plot_signatures.md),
[`plot_exposures`](https://campbio.github.io/musicatk/reference/plot_exposures.md),
[`compare_cosmic_v3`](https://campbio.github.io/musicatk/reference/compare_cosmic_v3.md)
and other functions work on them as usual. Exposures are expected
numbers of mutations. Signatures are named `Signature1`, `Signature2`,
... in each modality, and labelled `"<modality>:Signature<k>"` in the
joint parameters. The joint model, from
[`get_multimodal`](https://campbio.github.io/musicatk/reference/get_multimodal.md),
holds the correlation of the log exposures (`correlation`), each
signature's mean exposure (`mu`) and coefficient of variation (`sigma`),
read with
[`other_parameters`](https://campbio.github.io/musicatk/reference/other_parameters.md)
and
[`credible_intervals`](https://campbio.github.io/musicatk/reference/credible_intervals.md);
per-chain and per-parameter diagnostics
([`diagnostics`](https://campbio.github.io/musicatk/reference/diagnostics.md)),
and for NUTS the log posterior density (`lp__`) of every iteration of
every chain, warmup included (`diagnostics()$lp_trace`); and the
settings and priors used
([`fit_settings`](https://campbio.github.io/musicatk/reference/fit_settings.md)).
[`plot_correlation`](https://campbio.github.io/musicatk/reference/plot_correlation.md)
and
[`plot_diagnostics`](https://campbio.github.io/musicatk/reference/plot_diagnostics.md)
plot the correlation and the diagnostics.

**Draws.** With `keep_draws = TRUE`, the aligned draws of the kept
chains are stored too, read with
[`posterior_draws`](https://campbio.github.io/musicatk/reference/posterior_draws.md).
They can be large: about 100 MB for 500 samples with 10, 5 and 5
signatures and 1000 draws. `save_fit` saves Stan's own output to a file
instead, before any summary is made.

## References

Pritchard JK, Stephens M, Donnelly P (2000). Inference of population
structure using multilocus genotype data. *Genetics* 155, 945-959.

## See also

[`motive_priors`](https://campbio.github.io/musicatk/reference/motive_priors.md),
[`get_multimodal`](https://campbio.github.io/musicatk/reference/get_multimodal.md),
[`posterior_draws`](https://campbio.github.io/musicatk/reference/posterior_draws.md),
[`discover_signatures`](https://campbio.github.io/musicatk/reference/discover_signatures.md)

## Examples

``` r
data(musica)
# Fit two SBS96 signatures with a short variational run
musica <- motive(musica,
  modality = "SBS96", num_signatures = 2, algorithm = "advi",
  chains = 1, iter_sampling = 100, control = list(advi_iter = 2000),
  verbose = FALSE
)
#> Warning: Pareto k diagnostic value is 4.01. Resampling is disabled. Decreasing tol_rel_obj may help if variational algorithm has terminated prematurely. Otherwise consider using sampling instead.
# The joint parameters
joint <- get_multimodal(musica, "result", "motive_2")
joint
#> multimodal_model 'motive_2' (method: motive)
#> Modalities: SBS96 (2)
#> other_parameters: correlation, mu, sigma
#> sample_parameters: none
#> credible_intervals: correlation, mu, sigma
#> diagnostics: per_chain
#> draws: none
# The signatures of the SBS96 modality
plot_signatures(musica, "motive_2", modality = "SBS96")
```
