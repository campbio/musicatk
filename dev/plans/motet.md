# Spec: `motet()`, the MOTET model fitted with Stan

- **Status:** drafted 2026-12-28, awaiting the maintainer's approval.
- **Issue:** none yet. Related: #309/PR #310 (the classes), #312/PR #314
  (`motive()`), PR #315 (the multimodal plots).
- **ADRs:** none new. ADR 0006 (multimodal results), 0007 (Stan through
  rstantools) and 0008 (the `draws` slot) already cover this model; ADR
  0006 and 0007 both name MOTET's fitting function as a follow-up.
- **Branch:** `feature/motet`, from `campbio/devel` at `cc993cb`. This
  spec is its first commit.
- **Version:** 2.7.41 → 2.7.42. Devel only, an enhancement.

This spec is written so an agent with no other context can build it. Read
all of it before starting, and follow AGENTS.md and the shared standards
(test first, Makefile targets only, no `@` outside `R/class_*.R`). Read
`dev/plans/motive.md` and `dev/plans/multimodal-classes.md` first: this
spec builds on both, and reuses most of `motive()`'s inference code.

## Background

MOTET (Sun et al., *Characterizing Multimodal Mutational Processes in
Cancer Using MOTET*, draft 5, 2026-11-17; bioRxiv 10.64898/2026.11.12.765471)
extends MOTIVE. Where MOTIVE gives every modality its own signatures and
correlates their exposures, MOTET defines **K mutational processes (MPs)
shared across modalities**: one process has one activity per sample, one
signature in each modality it touches, and a modality distribution saying
how its mutations divide between modalities.

The research implementation is in
`~/Documents/MUSICATK_MOTIVE/MUSICATK_MOTET`, in two variants that differ
only in the offset:

- `MOTET_offset/Offset_lambda_July_26_MOTIF_M3_different_alpha.stan`, the
  published model, and its driver
  `offset_different_alpha_motet_new_sort_evaluate.R`;
- `MOTET_without_offset/July_26_MOTIF_M3_alpha.stan`, the same model with
  no offset.

Both are written for exactly three modalities and call the model by
MOTIVE's old name, MOTIF. As with MOTIVE, the model is always called
**MOTET** in code, file names, docs and messages.

### The model

For modalities m = 1..M (M ≥ 2), samples n = 1..N, processes k = 1..K and
motifs d:

- `psi[k, m] ~ Dirichlet(alpha_m)`, a simplex over the D_m motifs of m:
  process k's signature in modality m.
- `epsilon[k] ~ Dirichlet(theta)`, a simplex over the M modalities: how
  process k's mutations divide between them.
- `mu[k] ~ InvGamma(m0, m1)` (shape, scale), the mean activity, and
  `sigma[k] ~ Gamma(s0, s1)` (shape, rate), its coefficient of variation.
  Together they are the ARD construction that shrinks unsupported
  processes towards zero, so K may be set generously.
- `L ~ LKJCholesky(r0)`, the K × K Cholesky factor of the correlation of
  log activities.
- `mu_tilde = log(mu) - 0.5 * log1p(sigma^2)`,
  `sigma_tilde = sqrt(log1p(sigma^2))`.
- `Z[, n] ~ Normal(0, I_K)`;
  `lambda[, n] = c[n] * exp(mu_tilde + diag(sigma_tilde) L Z[, n])`, the
  activities, where `c[n]` is the sample's coverage offset.
- `count[m][d, n] ~ Poisson(sum_k psi[k, m][d] * epsilon[k, m] *
  lambda[k, n])`.

The offset `c[n]` is the sample's total count over all fitted modalities.
It separates burden from pattern: with it, `exp(mu_tilde)` is a
*fraction* of a sample's burden rather than a count, and `sum_k mu[k]` is
about 1.

Compared with MOTIVE: one K instead of one per modality, `epsilon` and
the offset are new, the correlation is K × K rather than sum(K) × sum(K),
and the exposures of modality m are `lambda * epsilon[, m]` rather than
`lambda`'s rows for that modality.

## Decisions

Agreed with the maintainer on 2026-12-28:

- **One spec and PR for `motet()`**, plus the small change that lets
  `plot_correlation()` draw a MOTET model's process correlation (the
  maintainer asked for it on review: MOTET's correlation is one K × K
  matrix over processes, so it needs no modality blocks and the
  restriction that each signature belong to one modality simply does not
  apply). A plot of `epsilon` and a pkgdown article are later specs, as
  they were for MOTIVE.
- **The shared inference code is renamed** `R/motive_inference.R` →
  `R/multimodal_inference_MCMC.R` and generalized, so both fitters use
  one copy of the draws, alignment, chain-selection, R-hat and summary
  code. The name leaves room for a file of faster, non-sampling
  estimators later. The maintainer's decision here stands in for an ADR.
- **Pruning.** `epsilon` alone cannot say whether a process matters: it
  is the modality split and is constant across samples. The rule
  therefore works on the stored exposures `lambda * epsilon[, m]`, and
  keeps a process in a modality when it is either broadly present or
  dominant in at least one sample. Thresholds 0.001 / 0.10 / 10 counts.
- **A process pruned from every modality is dropped from the model**,
  label and all, with a message. Fitting an overcomplete K and letting
  ARD prune is the intended workflow.
- **`control$rhat_quantile`, default 0.99, for both fitters.** The paper
  calls a chain eligible when the 99th percentile of its split R-hat is
  below 1.05; `motive()` used the maximum. One badly mixed scalar should
  not disqualify an otherwise healthy chain, so `motive()` adopts it too,
  even though its chain choice may change (NEWS says so).
- **The `mu` prior is not the research driver's**; see "What the research
  run used for `mu`" below for why. With the offset on, tuning
  degenerates (totals ÷ (c[n] · K) is exactly 1/K for every sample), so
  the prior is set analytically with median 1/K. With the offset off, it
  is tuned from totals ÷ K as `motive()` does.
- **The stick-breaking Stan function is shared** through
  `inst/stan/include/`, so `motive.stan` and `motet.stan` hold one copy.
  `motive.stan` therefore changes; `dev/motive-validation/log-density.R`
  is re-run to show its log density is unchanged.
- **Algorithms `"nuts"` (default) and `"advi"`**, as `motive()`. The
  paper uses NUTS only, and ADVI often misses signatures with these
  models; the docs repeat `motive()`'s warning, and no accuracy test uses
  ADVI.
- **Out of scope:** the paper's downsampling of high-burden samples
  (percentile remap plus multinomial resampling) and the rescaling of
  exposures afterwards. It is preprocessing that applies to any method
  and gets its own spec.

## Files

| File | Change |
|---|---|
| `inst/stan/include/simplex_segments.stan` | **new**: the stick-breaking function, shared |
| `inst/stan/motive.stan` | the function replaced by an `#include` |
| `inst/stan/motet.stan` | **new**: the model |
| `src/`, `R/stanmodels.R` | regenerated by `rstantools::rstan_config()`; never hand-edited |
| `R/motive_inference.R` → `R/multimodal_inference_MCMC.R` | renamed and generalized (`git mv`) |
| `R/motive.R` | `rhat_quantile`, the shared `mu` tuner, chain structure |
| `R/motet.R` | **new**: `motet()`, `motet_priors()`, `motet_pruning()`, checks, priors, Stan data, pruning, storage |
| `R/plot_multimodal.R` | `plot_correlation()` draws a process correlation; `plot_diagnostics()` reads the new `rhat` column |
| `tests/testthat/helper-motet.R` | **new**: simulation fixture |
| `tests/testthat/test-motet.R` | **new** |
| `tests/testthat/test-motive.R` | `rhat_quantile` and the `rhat` column |
| `tests/testthat/helper-multimodal.R`, `test-plot-multimodal.R` | the toy diagnostics gain `rhat`, and a case keeping only `max_rhat` |
| `dev/motet-validation/` | **new**: log-density validation and its output |
| `dev/motive-validation/log-density.out` | re-run after the `#include` change |
| `DESCRIPTION` | version, Collate |
| `NAMESPACE`, `man/*.Rd` | regenerated by `make docs` |
| `_pkgdown.yml` | `motet()`, `motet_priors()`, `motet_pruning()` |
| `NEWS.md` | 2.7.42 entry |
| `AGENTS.md` | layout: the new files and the rename |

## Stan

### `inst/stan/include/simplex_segments.stan`

`simplex_segments_lp()`, moved verbatim out of `motive.stan`: the file
holds the function alone, with no `functions { }` wrapper, and both
models include it inside their own `functions` block as
`#include /include/simplex_segments.stan` (rstantools compiles with
`isystem` pointing at `inst/stan`, the same mechanism as its
`license.stan`). Its signature is unchanged, so `motet()` passes
`rep_array(K, M)` where `motive()` passes its per-modality `K`.

**Verify this first**, before writing anything else: run
`rstantools::rstan_config()` and `Rscript -e 'pkgbuild::compile_dll(debug = FALSE)'`
and confirm both models compile. If the include does not work cleanly on
this toolchain, abandon it: leave `motive.stan` untouched, copy the
function into `motet.stan` with a comment naming the original, drop
`inst/stan/include/` from this spec, and say so in the hand-off.

### `inst/stan/motet.stan`

Stan 2.32 syntax, as `motive.stan`.

```stan
data {
  int<lower=2> M;                   // modalities
  int<lower=2> N;                   // samples
  int<lower=2> K;                   // processes
  array[M] int<lower=2> D;          // motifs per modality
  vector<lower=0>[sum(D)] alpha;    // Dirichlet concentration of psi
  vector<lower=0>[M] theta;         // Dirichlet concentration of epsilon
  real<lower=0> m0;                 // inverse-Gamma shape of mu
  real<lower=0> m1;                 // inverse-Gamma scale of mu
  real<lower=0> s0;                 // Gamma shape of sigma
  real<lower=0> s1;                 // Gamma rate of sigma
  real<lower=0> r0;                 // LKJ shape
  vector<lower=0>[N] coverage;      // the offset; all 1 when it is off
  array[N * sum(D)] int<lower=0> counts;
  int<lower=0, upper=1> use_jacobian;
}
```

`counts` is each modality's motifs × samples table flattened in
column-major order (`as.vector(table)`), the modalities one after
another, exactly as in `motive.stan`.

```stan
parameters {
  matrix[K, N] Z;
  vector<lower=0>[K] mu;
  vector<lower=0>[K] sigma;
  cholesky_factor_corr[K] L;
  vector[P] psi_free;               // P = K * sum(D - 1), transformed data
  array[K] simplex[M] epsilon;
}
transformed parameters {
  vector[Q] psi;                    // Q = K * sum(D)
  matrix[K, N] lambda;
}
```

- `psi` is filled by `simplex_segments_lp(psi_free, rep_array(K, M), D,
  use_jacobian)`; each process's D_m entries for modality m lie one after
  another, modality by modality, as in `motive.stan`.
- `lambda = exp(rep_matrix(mu_tilde, N) + diag_pre_multiply(sigma_tilde, L)
  * Z + rep_matrix(to_row_vector(log(coverage)), K))`.
- Compute the per-modality offsets into `alpha`, `counts`, `psi` and
  `psi_free` in `transformed data`, not with repeated `sum()` calls.
- `epsilon` needs no stick-breaking: M is the same for every process, so
  `array[K] simplex[M]` is declared directly.

```stan
model {
  target += std_normal_lpdf(to_vector(Z));
  target += lkj_corr_cholesky_lpdf(L | r0);
  target += inv_gamma_lpdf(mu | m0, m1);
  target += gamma_lpdf(sigma | s0, s1);
  for (k in 1:K) {
    target += dirichlet_lpdf(epsilon[k] | theta);
  }
  for (m in 1:M) {
    // each process's psi segment of modality m ~ dirichlet(alpha of m)
    // Psi_m = to_matrix(psi block of m, D[m], K)      (motifs x processes)
    // rate_m = Psi_m * diag_pre_multiply(to_vector(epsilon[, m]), lambda)
    // target += poisson_lpmf(counts of m | to_vector(rate_m))
  }
}
generated quantities {
  matrix[K, K] correlation = multiply_lower_tri_self_transpose(L);
  real log_lik;                     // sum over modalities, as in the model
}
```

Use `target +=` throughout, so the normalizing constants match the
research model and `log_lik`.

When calling rstan, exclude `Z`, `psi_free` and `L`
(`pars = c("Z", "psi_free", "L"), include = FALSE`); `psi`, `epsilon`,
`lambda`, `mu`, `sigma`, `correlation`, `log_lik` and `lp__` remain.

## `R/multimodal_inference_MCMC.R`

`git mv R/motive_inference.R R/multimodal_inference_MCMC.R`, then
generalize. The point of the refactor is that alignment, pooling,
selection, R-hat and summaries never learn which model they are serving.

### The chain structure

A chain becomes:

```
list(lp, log_lik,
     signatures = list(<modality> = [draw, motif, signature]),
     exposures  = list(<modality> = [draw, signature, sample]),
     joint      = list(mu = [draw, label], sigma = [draw, label],
                       correlation = [draw, label, label],
                       epsilon  = [draw, label, modality],   # MOTET only
                       activity = [draw, label, sample]),    # MOTET only
     square     = "correlation")
```

`mu`, `sigma` and `correlation` move from top-level entries into `joint`;
`square` names the joint arrays indexed by label on **both** dimensions 2
and 3. Everything in `joint` is indexed by label on dimension 2.

### Changed helpers

- `.permute_chain(chain, permutations, joint_permutation, draws = NULL)`:
  takes the joint permutation explicitly instead of deriving it from
  per-modality block offsets. `motive()` passes the concatenation it
  builds today; `motet()` passes the single permutation. Each `joint`
  array is permuted on dimension 2, and also on dimension 3 when its name
  is in `square`.
- `.chain_scalars()`: flattens every `joint` array generically —
  `mu[<label>]`, `sigma[<label>]`, `correlation[<label>,<label>]` (upper
  triangle only), `epsilon[<label>,<modality>]`,
  `activity[<label>,<sample>]` — alongside the per-modality
  `signatures[...]` and `exposures[...]` it already produces.
- `.pool_chains()`, `.mean_over_draws()`, `.interval_over_draws()`: the
  three fixed joint names are replaced by a loop over `joint`.
- `.motive_summaries()` → `.multimodal_summaries(pooled, probs)`:
  returns `parameters` and `intervals` for every `joint` entry, plus the
  per-modality `signatures`, `exposures` and `model_intervals` as now.
  The caller decides which joint entries are `other_parameters` and
  which are `sample_parameters`.
- `.chain_rhat(chain, quantile)`: replaces `.chain_max_rhat()`. Returns
  `c(rhat = <quantile of the split R-hats>, max_rhat = <the maximum>)`,
  both over the same scalars, ignoring `NA`s. `stats::quantile(..., type = 7)`.
- `.best_chain(per_chain, algorithm, rhat_threshold, rhat_quantile)`:
  eliminates on the new `rhat` column rather than `max_rhat`. The
  relaxation when every chain fails, and its warning, are unchanged
  except that they too read `rhat`.
- `.chain_agreement(reference, estimate, threshold, matcher)`: takes the
  matching function, so MOTET can score one permutation across all
  modalities. `motive()` passes the per-modality matcher it uses today;
  `motet()` passes a closure over the reference chain's mean `epsilon`.
- `.motive_run()` → `.stan_run(model, ...)`, moved here with
  `.motive_excluded_pars` (the same three parameters are excluded from
  both models) and `.muffle_rstan_warnings()`. The NUTS and ADVI calls
  are otherwise unchanged.
- `.chain_values()`, `.nuts_per_chain()` and `.nuts_lp_trace()` move here
  unchanged: they read rstan's output and know nothing about the model.
  `.motive_chains()` itself stays in `R/motive.R` and `.motet_chains()`
  is its counterpart in `R/motet.R`, because only they know which
  quantities a model has.
- `.motive_tune_mu(totals, k, modality)` → `.tune_mu(x, hint)`, where
  `hint` is the sentence that tells the user how to set the prior by
  hand. Moves here from `R/motive.R`; `motive()` passes
  `"motive_priors(mu = list(<m> = c(shape, scale)))"` and the modality in
  its message, `motet()` passes `"motet_priors(mu = c(shape, scale))"`.
  The optimization itself does not change.

### New helper

- `.match_processes(reference, estimate, weights)`: `reference` and
  `estimate` are lists of motifs × K matrices named by modality, and
  `weights` is the reference's `epsilon`, K × M. The score is
  `S[k, j] = sum_m weights[k, m] * cos(reference[[m]][, k], estimate[[m]][, j])`,
  and the one-to-one match maximizing it comes from
  `clue::solve_LSAP(S, maximum = TRUE)` as elsewhere. Returns the
  permutation and the matched scores. Non-finite cosines (an all-zero
  signature) count as 0, as in `.match_signatures()`.

### `per_chain` columns

`rhat` is added next to `max_rhat`, which keeps its literal meaning. No
column is removed, so a model stored by 2.7.39–2.7.41 still plots.
`plot_diagnostics(type = "chains")` plots `rhat` when it is present and
falls back to `max_rhat`, and its axis label says which.

## `R/motet.R`

### `motet_priors()`

```r
motet_priors(alpha = NULL, mu = NULL, sigma = c(shape = 3, rate = 3),
             lkj = 0.5, theta = 2)
```

Returns `list(alpha, mu, sigma, lkj, theta)`, validated here and resolved
against the data inside `motet()`. Exported.

- `alpha`: as `motive_priors()` — `NULL` (0.5 for a table whose name
  starts with `"SBS"`, 0.25 otherwise), one positive number, or a list
  named by modality of one positive number or a positive vector of length
  D_m.
- `mu`: `NULL` (set from the offset and the data, below) or one positive
  `c(shape, scale)`. Unlike `motive_priors()` this is **not** a list by
  modality: `mu` is a process's mean activity over all modalities.
- `sigma`: one positive `c(shape, rate)`.
- `lkj`: one positive number.
- `theta`: one positive number for every modality, or a positive numeric
  vector named by modality. Modalities missing from a named vector get 2.

Errors, used as `regexp` in tests:

| Input | Message |
|---|---|
| `alpha` | `'alpha' must be NULL, one positive number, or a list named by modality of positive numbers.` |
| `mu` | `'mu' must be NULL or two positive numbers (shape, scale).` |
| `sigma` | `'sigma' must be two positive numbers (shape, rate).` |
| `lkj` | `'lkj' must be one positive number.` |
| `theta` | `'theta' must be one positive number, or positive numbers named by modality.` |

Inside `motet()`, names in `alpha` or `theta` that are not fitted
modalities stop with
`'<arg>' has entries for modalities that are not fitted: <list>.`, and an
`alpha` vector of the wrong length stops with the `motive()` message.

The `@details` say what each prior does, that `alpha < 1` favours sparse
signatures, that `theta` controls how readily a process spreads across
modalities (2, the published value, mildly favours spreading; below 1
favours modality-specific processes), and how `mu` is set when it is
`NULL`.

### Resolving `mu`

- `offset = TRUE`: `c(shape = 2, scale = (1 / K) * qgamma(0.5, 2))`, an
  inverse-Gamma with median 1/K — a sample's burden split evenly — and
  shape 2, which has no finite variance, so the prior is weak enough for
  ARD to prune. No data are used, because with the offset every sample's
  totals ÷ (c[n] · K) is exactly 1/K.
- `offset = FALSE`: `.tune_mu(totals / K, ...)` where `totals` are the
  kept samples' totals summed over all fitted modalities, the same
  least-squares quartile fit `motive()` uses.

#### What the research run used for `mu`

Recorded here because this is the one place the package departs from the
research code, and because the authors should know. The driver calls
`gamma.quantile.tuning(vals = as.vector(tcga.dat_combined), is.inverse =
sparse_tune, ...)`, and the qsub sets `sparsetune=0`, so `is.inverse` is
`FALSE`: it fits a **Gamma** to the quartiles of the *per-cell* counts,
which on the offset dataset are 0 / 0 / 1. The fitted shape 0.104 and
rate 0.0395 are then passed to Stan as
`inv_gamma_lpdf(mu | m0, m1)` — an **Inverse-Gamma shape and scale**. A
Gamma is fitted and an Inverse-Gamma is used.

That prior on `mu` has quartiles 1.0 / 51.5 / 40,960. Under the offset
model `sum_k mu[k]` should be about 1, so `mu[k]` belongs near 1/K; the
prior leaves only 5.1% of its mass below 1/15 and 1.1% below 1/40, and
its lower quartile is 15–40 times the target. ARD prunes through prior
mass near zero, so a prior with almost none there works against the
pruning the model relies on. Without the offset the same prior is
roughly centred (44% of its mass below the target at K = 15), which is
presumably why it went unnoticed.

Those figures are from the 567-sample table in `MOTET_offset/data`; the
PCAWG_ALL run's job script is not in the folders available here, so its
`sparsetune` setting and fitted values are unconfirmed. The mechanism is
the same whatever they were.

The manuscript does not describe any of this. Drafts 2 to 5 all say only
that `mu` and `sigma` get "weakly informative priors ... an ARD-style
construction", and none gives a value or a tuning procedure for `m0`,
`m1`, `s0`, `s1`, `r0` or `theta`; Table 1 lists `m0` and `m1` as
"unknown", which reads as inferred rather than fixed. The only numeric
priors in the Methods are the Dirichlet concentrations. The package
therefore cannot follow the paper here, because the paper does not say.

The maintainer confirmed the median-1/K default on 2026-12-28.
`motet_priors(mu = c(shape = 0.1038, scale = 0.0395))` reproduces the
research run on that dataset, for anyone comparing against it.

### `motet_pruning()`

```r
motet_pruning(min_contribution = 0.001, peak_contribution = 0.1,
              min_count = 10)
```

Returns the validated named list. Exported, so the rule is documented in
one place and can grow without lengthening `motet()`'s signature.

- `min_contribution`, `peak_contribution`: one number in [0, 1].
- `min_count`: one number ≥ 0.
- Errors: `'<arg>' must be one number between 0 and 1.` and
  `'min_count' must be one number that is not negative.`

### `motet()`

```r
motet(musica, modality, num_processes,
      algorithm = c("nuts", "advi"), result_name = "result",
      model_id = NULL, offset = TRUE, chains = 4,
      iter_warmup = 1000, iter_sampling = 1000, cores = 1, seed = 1,
      priors = motet_priors(), pruning = motet_pruning(),
      chain_selection = c("best", "pool"), keep_draws = FALSE,
      save_fit = NULL, control = list(), overwrite = FALSE,
      verbose = TRUE)
```

Returns the updated musica object; no in-place assignment. Exported.

#### Steps

1. **Check arguments**, all before any fitting, reusing `motive()`'s
   checks where the message is identical:
   - `musica` is a musica object; `modality` is a character vector of
     unique, non-empty count table names that exist. At least two:
     `'modality' must name at least two count tables: MOTET divides each process between modalities.`
   - `num_processes`: one whole number ≥ 2.
     `'num_processes' must be one whole number of at least 2.`
   - `offset`: `TRUE` or `FALSE`.
   - `algorithm`, `chain_selection`: `match.arg()`.
   - `chains`, `iter_warmup`, `iter_sampling`, `cores`, `seed`,
     `keep_draws`, `overwrite`, `verbose`, `result_name`, `model_id`,
     `save_fit`: exactly as `motive()`.
   - `priors`: `'priors' must be made with motet_priors().`
   - `pruning`: `'pruning' must be made with motet_pruning().`
   - `control`: unknown entries stop with `motive()`'s message. Defaults
     below.
   - `model_id` defaults to `paste0("motet_", num_processes)`.
   - With `overwrite = FALSE`, stop now if the ID is taken, through
     `.multimodal_conflicts()`.
2. **Counts.** `.motive_align_counts()` unchanged: every table must hold
   exactly the musica object's samples, columns are reordered, samples
   with no mutations in any fitted modality are dropped with a message,
   and fewer than two left stops — with MOTET's name in the message:
   `MOTET needs at least two samples with mutations.` (Give
   `.motive_align_counts()` a `model` argument for the name and move it
   to the shared file.)
3. **Coverage.** `offset = TRUE`: `c[n]` is the kept sample's total over
   all fitted modalities. `offset = FALSE`: all 1.
4. **Priors.** Resolve `alpha`, `theta` and `mu` as above.
5. **Stan data** (`.motet_stan_data()`), with `use_jacobian = 1`.
6. **Initial values** (`.motet_inits()`): `L = diag(K)` and `mu` at the
   prior median times `exp(runif(1, -0.5, 0.5))` per chain, inside
   `withr::with_seed(seed, ...)`, as `motive()` does. `epsilon` is left
   to rstan.
7. **Fit** (`.motive_run()`, which takes the model as an argument after
   this change), timed, then `save_fit` written before anything else can
   fail.
8. **Draws, alignment, selection.** As `motive()`, with MOTET's chain
   layout and `.match_processes()` as the matcher. Within a NUTS chain,
   every draw is matched to the chain's highest-`lp` draw, weighted by
   that reference draw's `epsilon`; the one permutation is applied to
   signatures, exposures and every `joint` array.
9. **Summaries**, then **pruning** (below), then store.

#### `control` defaults

`motive()`'s table, plus `rhat_quantile = 0.99`, which `motive()` gains
too. Valid when it is one number in (0, 1].

#### Pruning (`.motet_prune()`)

Runs on the pooled posterior means, after chain selection, because it
decides what is stored. For each modality m and process k, with
`exposure[k, n] = activity[k, n] * epsilon[k, m]`:

- `share[k, n] = exposure[k, n] / sum_j exposure[j, n]`, and 0 for a
  sample whose modality-m exposures are all 0;
- `mean_share[k] = mean(share[k, ])`;
- `peak_share[k] = max(share[k, n])` over the samples where
  `exposure[k, n] >= min_count`, and 0 when there are none;
- keep k in m when `mean_share[k] >= min_contribution` **or**
  `peak_share[k] >= peak_contribution`.

Then:

- A process kept in no modality is dropped from the model: no label in
  `signature_map`, `mu`, `sigma`, `epsilon`, `activity`, the correlation
  or the draws. Message, when `verbose`:
  `<n> of <K> processes contributed too little to any modality and were dropped: <labels>.`
- If every process fails in one modality, keep that modality's largest
  `mean_share` process, so the modality is not left empty (the class
  requires a row per modality), and warn:
  `Every process fell below the pruning thresholds in modality '<m>'; its strongest process '<label>' was kept so that the modality is not empty.`
- If no process survives anywhere, stop:
  `No process passed the pruning rules. Loosen 'pruning' or fit fewer processes.`
- Surviving processes are **renumbered** `MP1`..`MP<k>` in fitted order,
  so a stored model has no gaps in its labels. `diagnostics$pruning`
  keeps the fitted index in a `process` column, and `label` there is the
  stored label (`NA` for a dropped process), so the mapping back to the
  fit, the saved stanfit and the validation scripts is recoverable.

`.motet_prune()` returns the kept (process, modality) pairs, the
renumbering, and a data.frame `pruning` with one row per (process,
modality): `process` (the fitted index, 1..K), `label` (the stored label,
`NA` when the process was dropped), `modality`, `epsilon`, `mean_share`,
`peak_share`, `peak_count` (the exposure at the sample achieving
`peak_share`), `kept`, and `dropped_process` (TRUE when the whole process
went).

#### What `motet()` stores

Through `add_multimodal_result(..., method = "motet", ...)`, with an
explicit `signature_map`: one row per kept (label, modality), with
`label` and `signature` both `MP<k>`.

| Where | What |
|---|---|
| each modality's `result_model` | `signatures` (motifs × kept processes of that modality, posterior means, columns summing to 1), `exposures` (`activity * epsilon[, m]`, processes × kept samples), `credible_intervals = SimpleList(signatures, exposures)` |
| `other_parameters` | `correlation` (label × label), `mu`, `sigma` (named by label), `epsilon` (label × modality) |
| `sample_parameters` | `activity` (label × sample), and `coverage` (1 × sample, row name `"coverage"`) when `offset = TRUE` |
| `credible_intervals` | `correlation`, `mu`, `sigma`, `epsilon`, `activity` |
| `diagnostics` | `per_chain`, `per_parameter` and `lp_trace` (NUTS), and `pruning` |
| `fit_settings` | `engine = "stan"`, `algorithm`, `seed`, `chains`, `iter_warmup`, `iter_sampling`, `control`, `priors` (resolved), `pruning` (the thresholds), `chain_selection`, `offset`, `num_processes` (as requested), `kept_processes` (the fitted indices that survived pruning, in stored-label order), `kept_chains`, `dropped_samples`, `runtime`, `versions` |
| `draws` | with `keep_draws = TRUE`: `chain`, `joint` (`correlation`, `mu`, `sigma`, `epsilon`, `activity`), `modality` (`signatures`, `exposures`), all restricted to the kept labels |

`coverage` has no credible interval: it is data, not a parameter.

## `plot_correlation()` for processes (`R/plot_multimodal.R`)

`plot_correlation()` today requires every signature of the correlation to
belong to exactly one modality, and lays the matrix out in one block per
pair of modalities. A MOTET process belongs to several, so the function
stops. The change is small, because MOTET's correlation is already a
single K × K matrix over processes.

- Decide the layout from `signature_map(joint)`: when every label sits in
  exactly one modality, the modality-block layout is used, exactly as
  now. Otherwise, draw **one block** whose rows and columns are the
  process labels, with no modality separators and no modality strip.
- A label of the correlation with **no** row in the map is still an
  error, with its present message; only "in several" stops being one.
  Reword it to
  `plot_correlation() needs every signature of the correlation to belong to at least one modality; model '<id>' has signatures in none: <labels>.`
- `cluster = TRUE` in the single-block layout clusters the whole matrix
  (average linkage on `1 - r`, as it does within a block today) and
  applies that order to both dimensions.
- `modality` keeps the processes that have a signature in **any** of the
  named modalities, and the matrix is subset to them. Its check and
  message do not change. With the block layout its meaning is unchanged.
- `credible_only`, `text_size` and the marking of entries whose credible
  interval excludes 0 are untouched.
- The axis titles say "Process" in the single-block layout and
  "Signature" in the block layout.

Tests, in `test-plot-multimodal.R`: `.toy_motet()` (which `test 7` of the
plots spec currently uses to assert the error) now returns a ggplot;
its data have one row per ordered pair of processes; `modality` subsets
to the processes of that modality; `cluster = TRUE` reorders both
dimensions the same way; a model whose correlation has a label in no
modality still stops. The MOTIVE block layout keeps its existing tests
unchanged.

## Validation (`dev/motet-validation/`, not run by `make test`)

`log-density.R`, modelled on `dev/motive-validation/log-density.R` and
committed with its recorded output. For M = 3 with simulated data, it
compares the package model against
`MUSICATK_MOTET/MOTET_offset/Offset_lambda_July_26_MOTIF_M3_different_alpha.stan`
(and, with `coverage` all 1, against the no-offset file) at five random
constrained parameter points: both models' `log_prob(adjust_transform =
FALSE)`, with `use_jacobian = 0` for `motet.stan`, must agree to within
`1e-8` relative. It also checks that `use_jacobian = 1` adds exactly the
stick-breaking log-Jacobian computed in R. The research model fixes K and
puts `psi` in `K × D` rather than `D × K` order, so the script maps the
parameters explicitly and says so in comments. It stops with a clear
message when the research files are missing.

`dev/motive-validation/log-density.R` is re-run after the `#include`
change and its `.out` file updated, to show `motive.stan`'s log density
did not move.

## Tests

### Fixture (`tests/testthat/helper-motet.R`)

`.simulate_motet(n_samples = 12, k = 3, n_toy = 10, seed = 1,
burden = 400, offset = TRUE)`: the first modality is `SBS96` (96 motifs,
so `create_musica_from_counts()` can build the object) and the rest are
toy tables of `n_toy` motifs added with `.create_count_table()`, as
`.simulate_motive()` does. It draws sparse Dirichlet signatures per
process and modality; an `epsilon` with one process confined to a single
modality (about `c(1, 0, 0)`) and the others spread; per-sample coverage
`c[n]` log-normal around `burden`; `mu` summing to about 1 with one
strongly correlated pair of processes; then
`lambda[k, n] = c[n] * exp(...)` and Poisson counts. Returns
`list(musica, truth)`, with `truth` holding the signatures, `epsilon`,
`activity`, `mu`, the correlated pair and the coverage. Uses
`withr::with_seed()`.

### Unit tests, no Stan

1. `motet_priors()` and `motet_pruning()`: defaults, and one
   `expect_error(regexp =)` per message.
2. Resolving priors: the `SBS`/other `alpha` rule; `theta` recycled and
   named; unknown modality names stop; the wrong `alpha` length stops.
3. `mu` with `offset = TRUE` has median 1/K and uses no data (two
   different count tables give the same prior); with `offset = FALSE` it
   matches `.tune_mu(totals / K)`; constant totals stop with
   `regexp = "Could not tune"`.
4. `.motet_stan_data()`: each table is recovered from the flat `counts`
   vector with the modality offsets; `coverage` equals the per-sample
   totals with `offset = TRUE` and all 1 with `offset = FALSE`; one
   modality stops.
5. `.match_processes()`: a known permutation is recovered; weights
   decide — when a process's signatures agree in a modality it barely
   touches but disagree where `epsilon` is large, the match follows the
   large-`epsilon` modality; a case where two estimates are closest to
   the same reference still returns a permutation.
6. `.permute_chain()` with a joint permutation moves `correlation` on
   both dimensions, `epsilon` and `activity` on the label dimension only,
   and keeps dimnames.
7. `.chain_rhat()`: on a matrix of scalars with one deliberately bad
   column, `rhat` at 0.99 is below the threshold while `max_rhat` is
   above; `.best_chain()` keeps that chain at `rhat_quantile = 0.99` and
   eliminates it at 1.
8. `.motet_prune()` on hand-built means: the mean rule alone; the peak
   rule alone (a process real in one sample of twelve); the `min_count`
   guard (the same peak share in a sample with too few mutations does not
   rescue it); a process dropped everywhere; the modality rescue and its
   warning; everything pruned stops; `pruning` has one row per
   (process, modality) with the expected columns. Renumbering: when the
   fitted process 2 of 4 is dropped, the survivors are stored as `MP1`,
   `MP2`, `MP3`, `pruning$process` still reads 1, 3, 4 and
   `fit_settings$kept_processes` is `c(1, 3, 4)`.
9. `motet()` argument errors, one per message in step 1, each raised
   before any Stan call.

### End-to-end tests, Stan

On `.simulate_motet()` data, with the file kept under about 90 seconds.

10. NUTS, 2 chains × 100/100, `"best"`: the stored model has
    `method = "motet"`, the right modalities and labels, signature
    columns summing to 1, exposures equal to `activity * epsilon[, m]`
    within tolerance, `signature_map` rows only for kept pairs,
    `sample_parameters` holding `activity` and `coverage`, intervals with
    `lower <= mean <= upper`, the documented `fit_settings` names, and
    one kept chain.
11. `offset = FALSE`: no `coverage` in `sample_parameters`, and
    `fit_settings$offset` is `FALSE`.
12. `"pool"`: `kept_chains` agrees with `per_chain$agrees`.
13. `keep_draws = TRUE`: the draws hold only kept labels, with the right
    shapes and dimnames, and `save_fit` writes a readable stanfit.
14. ADVI, 2 runs: each run has exactly `iter_sampling` draws, and the
    best has the highest `amlp`.
15. `overwrite`: a second `motet()` with the same ID stops before
    fitting, and `overwrite = TRUE` replaces the model.
16. Recovery: 60 samples, `k = 3`, NUTS with 1 chain of 50 + 50
    iterations, `max_treedepth = 6`, started at the true values (a
    `.motet_true_inits()` helper mocked over `.motet_inits()`, as
    `test-motive.R` does): every true process has a matched estimate with
    cosine > 0.9 in the modalities where its `epsilon` exceeds 0.1, the
    estimated `epsilon` is within 0.1 of the truth, the single-modality
    process is pruned from the other modalities, and the true correlated
    pair has the largest estimated off-diagonal correlation.
17. `test-motive.R`: `motive()` still passes with the renamed file and
    the new chain layout; `control$rhat_quantile` is in `fit_settings`;
    `per_chain` has both `rhat` and `max_rhat`.

## Docs, NEWS, version, pkgdown

- Roxygen for `motet()` (title "Discover mutational processes across
  modalities with MOTET"), `motet_priors()` and `motet_pruning()`.
  `motet()`'s `@details`: the model in a few sentences and how it differs
  from `motive()`; the offset; the pruning rule and where to read what it
  did; algorithms, with ADVI's warning; chain selection; what is stored
  and where, naming `get_multimodal()`, `other_parameters()`,
  `sample_parameters()`, `credible_intervals()`, `diagnostics()`,
  `fit_settings()` and `posterior_draws()`; that exposures are expected
  mutation counts. `@references`: the MOTET preprint and Pritchard et al.
  (2000) for the AMLP. `@seealso` `motive()`, `plot_correlation()`.
  `plot_correlation()`'s own docs gain a sentence on the two layouts.
- The example follows the standards for novice-facing code — one
  operation per line, a comment per step, no `pkg::`: ADVI on the bundled
  `musica` object with two modalities and `num_processes = 2`,
  `chains = 1` and small iteration counts, a few seconds, then
  `get_multimodal()` and `plot_signatures()`.
- `make docs`, keeping `@importFrom` lines whole and reverting roxygen
  version churn in `DESCRIPTION`/`NAMESPACE` (AGENTS.md).
- NEWS 2.7.42: `motet()`, `motet_priors()` and `motet_pruning()`; one
  sub-bullet for `control$rhat_quantile` saying plainly that `motive()`
  now eliminates chains on the 99th percentile of split R-hat rather than
  the maximum, so **its chain choice, and therefore its results, can
  change**; one for the `rhat` column; one for `plot_correlation()` now
  taking a model whose processes span modalities, which it draws as a
  single process-by-process matrix; one saying no stored result is
  altered by the rename or the shared Stan include.
- `_pkgdown.yml`: the three new functions beside `motive()`; then
  `make site-check`.
- AGENTS.md: `R/motet.R` and `inst/stan/motet.stan` in the layout,
  `R/motive_inference.R`'s new name, `inst/stan/include/`, and
  `dev/motet-validation/`.

## Checks

`make test` and `make coverage` before hand-off; `make check-full` and
`make bioccheck` before the PR. Coverage must not drop.

## Follow-ups, not in this spec

- A plot of `epsilon`, the modality composition of each process (the
  paper's Fig. 3a).
- A pkgdown article on the 100 TCGA lung samples of
  `inst/extdata/tcga_lung_100.txt`, comparing MOTET with MOTIVE.
- The paper's downsampling of high-burden samples, with the matching
  rescaling of exposures.
- A fit-level comparison against the research code on TCGA data, as
  `dev/motive-validation/tcga-comparison.R` does for MOTIVE.
