# Discover mutational processes across modalities with MOTET

Fits MOTET, a Bayesian model that discovers mutational processes that
act on several modalities at once, such as single base substitutions
(SBS96), double base substitutions (DBS78) and indels (IND83). Each
process has one activity in each sample, one signature in each modality
it touches, and a split that says how its mutations divide between the
modalities. The model is fitted with Stan, by Hamiltonian Monte Carlo
(NUTS) or variational inference (ADVI).

## Usage

``` r
motet(
  musica,
  modality,
  num_processes,
  algorithm = c("nuts", "advi"),
  result_name = "result",
  model_id = NULL,
  offset = TRUE,
  chains = 4,
  iter_warmup = 1000,
  iter_sampling = 1000,
  cores = 1,
  seed = 1,
  priors = motet_priors(),
  pruning = motet_pruning(),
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

  The names of the count tables to fit jointly, at least two, such as
  `c("SBS96", "DBS78", "IND83")`.

- num_processes:

  The number of processes to fit, at least 2.

- algorithm:

  `"nuts"` (Hamiltonian Monte Carlo) or `"advi"` (variational
  inference). Default `"nuts"`.

- result_name:

  Name of the result list entry to store the model in. Default
  `"result"`.

- model_id:

  Name of the model. Default `NULL`, which names it after the number of
  processes, such as `"motet_10"`.

- offset:

  If `TRUE`, activities are modelled relative to each sample's number of
  mutations. Default `TRUE`.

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
  [`motet_priors`](https://campbio.github.io/musicatk/reference/motet_priors.md).
  Default
  [`motet_priors()`](https://campbio.github.io/musicatk/reference/motet_priors.md).

- pruning:

  The rule for dropping unused processes, from
  [`motet_pruning`](https://campbio.github.io/musicatk/reference/motet_pruning.md).
  Default
  [`motet_pruning()`](https://campbio.github.io/musicatk/reference/motet_pruning.md).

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

  A named list of settings that replace the defaults, the same ones as
  for
  [`motive`](https://campbio.github.io/musicatk/reference/motive.md):
  `adapt_delta = 0.9` and `max_treedepth = 10` (NUTS),
  `rhat_threshold = 1.05`, `rhat_quantile = 0.99` and
  `pool_threshold = 0.9` (chain selection), `probs = c(0.025, 0.975)`
  (credible intervals), `advi_algorithm = "meanfield"` and
  `advi_iter = 10000` (ADVI).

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

**The model.** A process has a signature in every modality, a
probability distribution over that modality's motifs with a Dirichlet
prior. Its activity in a sample is the number of mutations it causes
there over all modalities, and its split between modalities (`epsilon`)
adds up to 1. The expected number of mutations of the process in a
modality is the activity times the split, and the counts are Poisson.
Activities are log-normal and their correlation between processes is
estimated. In
[`motive`](https://campbio.github.io/musicatk/reference/motive.md), by
contrast, every modality has its own signatures, which are linked only
by the correlation of their exposures. Use `motet` to find processes
shared by the modalities, and `motive` to study signatures of each
modality that may be related. The priors are set with
[`motet_priors`](https://campbio.github.io/musicatk/reference/motet_priors.md).
All modalities must have the same samples; samples with no mutations in
any of them are left out, with a message.

**The offset.** With `offset = TRUE`, each sample's activities are
modelled relative to its number of mutations over all fitted modalities
(its coverage), so that samples with many mutations don't dominate the
fit. A process's mean activity `mu` is then a share of a sample's
mutations, and the `mu` of all processes add up to about 1. With
`offset = FALSE`, `mu` is a number of mutations. The stored activities
and exposures are expected numbers of mutations either way.

**What the correlation means.** With the offset, the correlation is one
of log shares. The shares of a sample add up to about 1, so a process
can take a larger share only if others take a smaller one, which pulls
the correlations towards negative values, most of all with few
processes. A negative correlation from a model with the offset is
therefore not by itself evidence that two processes exclude each other.
Without the offset, differences between samples in their total number of
mutations push all correlations up instead.

**Number of processes and pruning.** `num_processes` can be set somewhat
higher than the number of processes expected: the model doesn't shrink
the extra ones to zero, but pruning drops those that carry little of any
modality. It should still be chosen with care rather than set as high as
possible: a model with far more processes than the data hold splits real
processes into near-duplicates instead of leaving the extra ones empty,
and pruning narrows that problem without curing it. After the fit, each
process is kept only in the modalities it contributes to, and processes
that contribute to none are dropped from the model, with a message. The
rule is described and set in
[`motet_pruning`](https://campbio.github.io/musicatk/reference/motet_pruning.md).

A process keeps the number it was fitted at, so the processes of a model
that dropped some have gaps in their names, such as `MP1`, `MP3`, `MP4`.
The table `diagnostics()$pruning` has a row for each fitted process and
modality, with its share of the mutations and whether it was kept; its
column `process` is the number of the process in the fit and `label` its
name. The mutations of pruned processes aren't given to the others. What
was dropped is not lost: `diagnostics()$unpruned` holds the posterior
means and credible intervals of every fitted process, and
[`motet_reprune`](https://campbio.github.io/musicatk/reference/motet_reprune.md)
applies other thresholds to the stored model in seconds, without fitting
it again.

**Algorithms.** `"nuts"` samples the posterior with Stan's No-U-Turn
sampler; each chain gives `iter_sampling` draws after `iter_warmup`
warmup iterations. `"advi"` runs Stan's automatic differentiation
variational inference once per chain, from different seeds, each giving
`iter_sampling` draws from its approximation. It is much faster, but it
often converges to the wrong signatures with models like this one, and
its intervals are less reliable. Use it only to explore quickly, and use
NUTS for results.

**Chain selection.** Processes can switch labels between chains, and
chains can settle in different modes, so the draws of different chains
can't be pooled as they come. Within each NUTS chain, every draw's
processes are first matched one to one to those of the chain's draw with
the highest log posterior. With `chain_selection = "best"`, one chain is
kept, chosen as in
[`motive`](https://campbio.github.io/musicatk/reference/motive.md): NUTS
chains are left out when the 99th percentile (`control$rhat_quantile`)
of their split R-hats exceeds `control$rhat_threshold`, and the others
are ranked by their mean log posterior and their approximate marginal
likelihood (Pritchard et al. 2000). For ADVI, the run with the highest
approximate marginal likelihood is kept. With `"pool"`, the other chains
that agree with the best one are aligned to it and pooled. Two chains
agree when the mean cosine similarity of their matched processes is at
least `control$pool_threshold`. The mean is weighted by the activity of
the processes and by their split between modalities, because a process
with hardly any mutations in a modality has no well-defined signature
there.

**Results.** The result is stored as a multimodal model (see
[multimodal_model](https://campbio.github.io/musicatk/reference/multimodal_model-class.md))
under `model_id`. Each modality's signatures and exposures, the
posterior means, are an ordinary model in that modality, with credible
intervals, so
[`plot_signatures`](https://campbio.github.io/musicatk/reference/plot_signatures.md),
[`plot_exposures`](https://campbio.github.io/musicatk/reference/plot_exposures.md),
[`compare_cosmic_v3`](https://campbio.github.io/musicatk/reference/compare_cosmic_v3.md)
and other functions work on them as usual. A process has the same name
in every modality. Exposures are expected numbers of mutations. The
joint model, from
[`get_multimodal`](https://campbio.github.io/musicatk/reference/get_multimodal.md),
holds:

- the correlation of the log activities (`correlation`), the mean
  activity (`mu`) and coefficient of variation (`sigma`) of each
  process, and its split between modalities (`epsilon`), read with
  [`other_parameters`](https://campbio.github.io/musicatk/reference/other_parameters.md);

- the activity of each process in each sample (`activity`) and, with the
  offset, each sample's `coverage`, read with
  [`sample_parameters`](https://campbio.github.io/musicatk/reference/sample_parameters.md);

- credible intervals
  ([`credible_intervals`](https://campbio.github.io/musicatk/reference/credible_intervals.md));

- diagnostics per chain and per parameter, the log posterior trace of
  every chain, the pruning table and the summaries of every fitted
  process, pruned or not
  ([`diagnostics`](https://campbio.github.io/musicatk/reference/diagnostics.md)).
  The per-parameter diagnostics cover every fitted process too, with a
  column `stored` marking the stored ones, which alone are warned about
  and plotted;

- the settings and priors used
  ([`fit_settings`](https://campbio.github.io/musicatk/reference/fit_settings.md)).

[`plot_correlation`](https://campbio.github.io/musicatk/reference/plot_correlation.md)
and
[`plot_diagnostics`](https://campbio.github.io/musicatk/reference/plot_diagnostics.md)
plot the correlation and the diagnostics.

**Draws.** With `keep_draws = TRUE`, the aligned draws of the kept
chains are stored too, read with
[`posterior_draws`](https://campbio.github.io/musicatk/reference/posterior_draws.md).
They can take hundreds of MB for hundreds of samples. `save_fit` saves
Stan's own output to a file instead, before any summary is made or any
process is pruned.

## References

Sun et al. Characterizing Multimodal Mutational Processes in Cancer
Using MOTET. *bioRxiv*.
[doi:10.64898/2026.11.12.765471](https://doi.org/10.64898/2026.11.12.765471)

Pritchard JK, Stephens M, Donnelly P (2000). Inference of population
structure using multilocus genotype data. *Genetics* 155, 945-959.

## See also

[`motet_priors`](https://campbio.github.io/musicatk/reference/motet_priors.md),
[`motet_pruning`](https://campbio.github.io/musicatk/reference/motet_pruning.md),
[`motet_reprune`](https://campbio.github.io/musicatk/reference/motet_reprune.md),
[`motive`](https://campbio.github.io/musicatk/reference/motive.md),
[`get_multimodal`](https://campbio.github.io/musicatk/reference/get_multimodal.md),
[`plot_correlation`](https://campbio.github.io/musicatk/reference/plot_correlation.md)

## Examples

``` r
data(dbs_musica)
# Fit two processes to the SBS96 and DBS78 tables with a short
# variational run. On so few samples the default rule may drop one of
# the two processes, so keep both for the example.
dbs_musica <- motet(dbs_musica,
  modality = c("SBS96", "DBS78"), num_processes = 2, algorithm = "advi",
  chains = 1, iter_sampling = 100, control = list(advi_iter = 2000),
  pruning = motet_pruning(min_contribution = 0), verbose = FALSE
)
#> Warning: Pareto k diagnostic value is 2.97. Resampling is disabled. Decreasing tol_rel_obj may help if variational algorithm has terminated prematurely. Otherwise consider using sampling instead.
# The joint model
joint <- get_multimodal(dbs_musica, "result", "motet_2")
joint
#> multimodal_model 'motet_2' (method: motet)
#> Modalities: SBS96 (2), DBS78 (2)
#> other_parameters: correlation, mu, sigma, epsilon
#> sample_parameters: activity, coverage
#> credible_intervals: correlation, mu, sigma, epsilon, activity
#> diagnostics: per_chain, pruning, unpruned
#> draws: none
# How the mutations of each process divide between the modalities
other_parameters(joint, "epsilon")
#>         SBS96      DBS78
#> MP1 0.9783340 0.02166597
#> MP2 0.9669267 0.03307334
# The signatures of the processes in the SBS96 modality
plot_signatures(dbs_musica, "motet_2", modality = "SBS96")
```
