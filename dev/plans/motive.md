# Spec: `motive()`, the MOTIVE model fitted with Stan

- **Status:** approved by the maintainer on 2026-12-23. Not yet built.
- **Issue:** #312 (ADR 0007 and 0008 proposal).
  Related: #206 (Stan prerequisites), #309 and PR #310 (the classes).
- **ADRs:** `dev/adr/0007-stan-via-rstantools.md` (accepted 2026-12-23) and
  `dev/adr/0008-posterior-draws-in-multimodal-model.md` (accepted 2026-12-23). Both
  must be accepted before any code is written.
- **Branch:** `feature/motive`, from `campbio/devel` at `82ffc51`. This
  spec and the two ADR drafts are its first commit.
- **Version:** 2.7.38 → 2.7.39. Devel only, an enhancement.

This spec is written so an agent with no other context can build it. Read
all of it before starting, and follow AGENTS.md and the shared standards
(test first, Makefile targets only, no `@` outside `R/class_*.R`). Read
`dev/plans/multimodal-classes.md` and ADR 0006 first: this spec builds on
the classes they describe.

## Background

MOTIVE is a Bayesian model of mutational signatures fitted jointly on
several count tables (**modalities**, such as SBS96, DBS78 and IND83).
Each modality *m* has its own K_m signatures. Each sample's exposures to
all sum(K) signatures of all modalities are log-normal and correlated. It
is the subject of a *Bioinformatics* paper; the paper's results will be
produced by running this package from a separate paper repository.

The research implementation (outside this repository, in
`~/Documents/MUSICATK_MOTIVE`; it calls the model by its old name, MOTIF)
is:

- `MOTIF_M3_alpha.stan`: the model for exactly 3 modalities;
- `kelly_TCGA_fit_motif_M3_tcga_alpha2.R`: the driver (prior tuning,
  CmdStan NUTS, alignment, diagnostics);
- `source/motif.R`, `source/rhat.R`, `source/chain-selection.R`: helpers,
  including `print.mmnmf()`, which generates the model's Stan file for
  any number of modalities.

PR #310 (v2.7.38, ADR 0006) added the classes that hold such a model: each
modality's signatures and exposures are an ordinary `result_model` under
the joint model's `model_id`, and a `multimodal_model` in
`result_collection@multimodal` holds what is joint (`signature_map`,
`other_parameters`, `credible_intervals`, `diagnostics`, `fit_settings`).
`add_multimodal_result()` stores both parts together.

The model is always called **MOTIVE** in code, file names, docs and
messages, never MOTIF. ("motif" in its musicatk sense, a row of a count
table such as `C>T_ACG`, is unaffected.)

### The model

For modalities m = 1..M, samples n = 1..N, signatures k of modality m,
motifs d:

- `psi[m, k] ~ Dirichlet(alpha_m)`, a simplex over the D_m motifs of m.
- Joint index j = 1..S over all S = sum(K) signatures, modality by
  modality.
- `mu[j] ~ InvGamma(m0[m], m1[m])` (shape, scale), the mean exposure;
  `sigma[j] ~ Gamma(s0[m], s1[m])` (shape, rate), the coefficient of
  variation; `L ~ LKJCholesky(r0)`, the S × S Cholesky factor of the
  correlation of log exposures.
- `mu_tilde = log(mu) - 0.5 * log1p(sigma^2)`,
  `sigma_tilde = sqrt(log1p(sigma^2))`.
- `Z[, n] ~ Normal(0, I_S)`;
  `lambda[, n] = exp(mu_tilde + diag(sigma_tilde) L Z[, n])`, the
  exposures (expected mutation counts per signature).
- `count[m][d, n] ~ Poisson(sum_k psi[m, k][d] * lambda[j(m, k), n])`.

## Decisions

Agreed with the maintainer on 2026-12-22:

- **Stan, compiled into musicatk through rstantools** (ADR 0007), not a
  companion package and not cmdstanr.
- **Any number of modalities** in one compiled model. Stan can't declare a
  ragged array of simplexes, so the signatures are one unconstrained
  vector mapped to simplexes by our own copy of Stan 2.32's stick-breaking
  transform, with its log-Jacobian added unless the data flag `jacobian`
  is 0. The posterior is exactly the Dirichlet model's, and the sampler
  sees the same geometry as with Stan's built-in `simplex`.
- **Algorithms: `"nuts"` (default) and `"advi"`.** MAP is **out of
  scope**: rstan 2.32's `optimizing()` finds the mode on the constrained
  scale, where the posterior is unbounded (Dirichlet with `alpha < 1`,
  LKJ with `r0 < 1`), so the mode is degenerate. A faster custom optimizer
  outside Stan may come later.
- **`mu` prior tuned on the exposure scale**: fit the inverse-Gamma to the
  quantiles of per-sample totals ÷ K_m (the research code used per-cell
  counts, about an order of magnitude too small).
- **Default `alpha`**: 0.5 for tables whose name starts with `"SBS"`,
  0.25 otherwise (the research run's values; near a Dirichlet fitted by
  maximum likelihood to COSMIC v3.6: SBS 0.38–0.64, DBS 0.30–0.55, ID
  0.21–0.44 depending on how zeros are smoothed).
- **One-to-one label alignment** (Hungarian, `clue::solve_LSAP`) instead
  of the research code's `apply(cs, 1, which.max)`, which can map two
  signatures to one reference.
- **Chain selection** `"best"` (default) or `"pool"`, as described below.
- **Stored correlation** is `rho_tilde = L Lᵀ`, the correlation of log
  exposures, as `other_parameters$correlation`. The exposure-scale
  correlation can be derived from it with `mu` and `sigma` if a plot needs
  it.
- **Summaries in the object; raw fit optionally to a file**
  (`save_fit = <path>`); **aligned draws optionally in the object**
  (`keep_draws = FALSE` by default) in a new `draws` slot of
  `multimodal_model` (ADR 0008).
- **Scope:** `motive()` only. `plot_correlation()` and
  `plot_diagnostics()` are the next spec and PR; the pkgdown article is the
  one after, and uses them.

## Files

| File | Change |
|---|---|
| `inst/stan/motive.stan` | **new**: the model |
| `src/`, `R/stanmodels.R`, `configure`, `configure.win`, `src/Makevars*` | **new**, generated by `rstantools::use_rstan()` and `rstantools::rstan_config()`; never hand-edited |
| `R/motive.R` | **new**: `motive()`, `motive_priors()`, input checks, prior tuning, Stan data, running Stan |
| `R/motive_inference.R` | **new**: draws extraction, alignment, chain selection, AMLP, summaries, diagnostics |
| `R/musicatk.R` | package-level `@useDynLib` and Stan imports |
| `R/class_multimodal_model.R` | `draws` slot, validity, `posterior_draws()`, `.joint_draws()`, link check L7, renaming, `show()` |
| `R/class_result_collection.R` | `.multimodal_conflicts()` factored out of `.store_multimodal()` |
| `R/class_musica.R` | `.update_musica()`, `.subset_joint_samples()`, `name_signatures()` |
| `R/load_data.R` | `add_multimodal_result(draws = )` |
| `tests/testthat/helper-motive.R` | **new**: simulation fixture |
| `tests/testthat/test-motive.R` | **new** |
| `tests/testthat/test-class-multimodal-model.R` | `draws` slot tests |
| `dev/motive-validation/` | **new**: validation scripts and their recorded output |
| `DESCRIPTION` | version, Imports, LinkingTo, SystemRequirements, Biarch, Collate |
| `NAMESPACE`, `man/*.Rd` | regenerated by `make docs` |
| `.Rbuildignore`, `.gitignore`, `.lintr` | generated build files (see "Build") |
| `_pkgdown.yml` | new entries |
| `NEWS.md` | 2.7.39 entry |
| `AGENTS.md` | compiled code, setup, layout |
| `dev/adr/0006-multimodal-results.md` | status line only: "Accepted; extended by [ADR-0008](0008-posterior-draws-in-multimodal-model.md)" |
| `dev/adr/README.md` | index rows for 0007 and 0008 |

## Build (ADR 0007)

- Run `rstantools::use_rstan()` once, then add `inst/stan/motive.stan`
  and run `rstantools::rstan_config()`. Follow rstantools' current
  layout for which generated files are committed and which are ignored;
  decontX (Campbell lab, Bioconductor) uses the same layout and is a
  working reference.
- DESCRIPTION, merged with what `use_rstan()` writes:
  - Imports: `rstan (>= 2.26.0)`, `rstantools (>= 2.3.0)`,
    `RcppParallel (>= 5.0.1)`, `Rcpp (>= 1.0.0)`, `posterior`, `clue`.
  - LinkingTo: `BH (>= 1.66.0)`, `Rcpp (>= 1.0.0)`,
    `RcppEigen (>= 0.3.3.3.0)`, `RcppParallel (>= 5.0.1)`,
    `rstan (>= 2.26.0)`, `StanHeaders (>= 2.26.0)`.
  - `SystemRequirements: GNU make`; `Biarch: true`.
- `R/musicatk.R` roxygen, each `@importFrom` on one line (roxygen 8.1.0
  is in use; see AGENTS.md):
  `@useDynLib musicatk, .registration = TRUE`, `@import Rcpp`,
  `@importFrom rstan sampling vb`,
  `@importFrom RcppParallel RcppParallelLibs`.
- A generated R file that is committed is excluded from lintr in
  `.lintr`. Compiled objects (`src/*.o`, `src/*.so`, `src/*.dll`) are
  ignored by git and by the build.
- The model compiles in about 20 s with a 2.7 GB memory peak (measured
  on the maintainer's Mac with rstan 2.32.7 and StanHeaders 2.39.1).
- `load_all()` and `make docs` now compile `src/` on first use; note this
  in AGENTS.md.

## `inst/stan/motive.stan`

Written for the Stan language version that rstan uses (2.32 syntax:
`array[]` declarations; no features newer than 2.32).

### Data

```stan
data {
  int<lower=1> M;                   // modalities
  int<lower=2> N;                   // samples
  array[M] int<lower=1> K;          // signatures per modality
  array[M] int<lower=2> D;          // motifs per modality
  vector<lower=0>[sum(D)] alpha;    // Dirichlet concentration, modality by modality
  array[M] real<lower=0> m0;        // inverse-Gamma shape of mu
  array[M] real<lower=0> m1;        // inverse-Gamma scale of mu
  array[M] real<lower=0> s0;        // Gamma shape of sigma
  array[M] real<lower=0> s1;        // Gamma rate of sigma
  real<lower=0> r0;                 // LKJ shape
  array[N * sum(D)] int<lower=0> counts;
  int<lower=0, upper=1> jacobian;   // 1 except in the validation script
}
```

`counts` is each modality's motifs × samples table flattened in
column-major order (`as.vector(table)`: motif fastest, then sample), the
modalities one after another. That is musicatk's own table layout, so no
transpose is needed.

### Parameters and transforms

```stan
parameters {
  matrix[S, N] Z;                   // S = sum(K), from transformed data
  vector<lower=0>[S] mu;
  vector<lower=0>[S] sigma;
  cholesky_factor_corr[S] L;
  vector[P] psi_free;               // P = sum(K[m] * (D[m] - 1))
}
transformed parameters {
  vector[Q] psi;                    // Q = sum(K[m] * D[m]); each signature's D[m] entries in turn
  matrix[S, N] lambda;              // exposures
}
```

- `psi` is filled by a function `simplex_segments_lp(psi_free, K, D,
  jacobian)` (the `_lp` suffix lets it add to `target`). For each
  signature, with y its D − 1 free values and D its modality's motif
  count, Stan 2.32's stick-breaking transform:
  - `z[k] = inv_logit(y[k] - log(D - k))` for k = 1..D − 1;
  - `x[k] = (1 - sum(x[1:(k-1)])) * z[k]`; `x[D] = 1 - sum(x[1:(D-1)])`;
  - when `jacobian == 1`, `target += sum over k of log(z[k]) +
    log1m(z[k]) + log(1 - sum(x[1:(k-1)]))`.
- `lambda = exp(rep_matrix(mu_tilde, N) + diag_pre_multiply(sigma_tilde,
  L) * Z)`, one matrix expression.
- Use integer offsets computed in `transformed data` (start of each
  modality's block in `alpha`, `counts`, `psi`, `psi_free`, and in the
  joint index), not repeated `sum()` calls in loops.

### Model

```stan
model {
  target += std_normal_lpdf(to_vector(Z));
  target += lkj_corr_cholesky_lpdf(L | r0);
  for (m in 1:M) {
    // joint indices of modality m: rows j0+1 .. j0+K[m]
    target += inv_gamma_lpdf(mu[rows] | m0[m], m1[m]);
    target += gamma_lpdf(sigma[rows] | s0[m], s1[m]);
    // for each signature of m: dirichlet_lpdf(its psi segment | alpha of m)
    // Psi_m = to_matrix(psi segment of m, D[m], K[m])   (motifs x signatures)
    // target += poisson_lpmf(counts of m | to_vector(Psi_m * lambda[rows, ]))
  }
}
```

Use the `target +=` form throughout, so normalizing constants are
included, as in the research model and in `log_lik` below.

### Generated quantities

```stan
generated quantities {
  matrix[S, S] correlation = multiply_lower_tri_self_transpose(L);
  real log_lik;   // sum over modalities of poisson_lpmf(counts | rates)
}
```

When calling rstan, exclude `Z`, `psi_free` and `L` from the saved
output (`pars = c("Z", "psi_free", "L"), include = FALSE`) to keep the
fit small; `psi`, `lambda`, `mu`, `sigma`, `correlation`, `log_lik` and
`lp__` remain.

## `motive_priors()` (`R/motive.R`)

```r
motive_priors(alpha = NULL, mu = NULL, sigma = c(shape = 3, rate = 3),
              lkj = 0.5)
```

Returns a named list `list(alpha, mu, sigma, lkj)`, validated here and
resolved against the data inside `motive()`. Exported.

- `alpha`: `NULL` (0.5 for a table whose name starts with `"SBS"`, 0.25
  otherwise); one positive number for every modality; or a list named by
  modality whose entries are one positive number or a positive vector of
  length D_m. Modalities missing from a named list get the default.
- `mu`: `NULL` (tuned from the data, below), or a list named by modality
  of positive `c(shape, scale)`. Modalities missing from the list are
  tuned.
- `sigma`: one positive `c(shape, rate)` for all modalities, or a list
  named by modality of them.
- `lkj`: one positive number.

Errors (used as `regexp` in tests):

| Input | Message |
|---|---|
| `alpha` | `'alpha' must be NULL, one positive number, or a list named by modality of positive numbers.` |
| `mu` | `'mu' must be NULL or a list named by modality of two positive numbers (shape, scale).` |
| `sigma` | `'sigma' must be two positive numbers (shape, rate), or a list named by modality of them.` |
| `lkj` | `'lkj' must be one positive number.` |

Inside `motive()`, after the modalities are known: names in `alpha`,
`mu` or `sigma` that are not among `modality` stop with
`'<arg>' has entries for modalities that are not fitted: <list>.`; an
`alpha` vector of the wrong length stops with `'alpha' for modality '<m>'
must have one value or <D_m> values (one per motif).`

The `@details` say: the defaults copy the research run, apart from `mu`
tuning; the `alpha` defaults sit near a Dirichlet fitted to COSMIC v3.6
signatures; `alpha < 1` favours sparse signatures.

### Tuning `mu` (`.motive_tune_mu(totals, k)`)

For a modality with per-sample totals `totals` (the kept samples) and
K_m = `k`: `x = totals / k`. Find (shape, scale) minimizing
`sum((q_invgamma(p) - quantile(x, p))^2)` for `p = c(0.25, 0.5, 0.75)`,
with `q_invgamma(p) = scale / qgamma(1 - p, shape)`. Optimize
`log(shape)` and `log(scale)` with `stats::optim(method = "BFGS")`,
starting from shape 2 and scale = `median(x) * qgamma(0.5, 2)`, which
puts the starting median at x's median. Stop when `optim()` doesn't
converge or `x` has fewer than 3 distinct values:
`Could not tune the prior of 'mu' for modality '<m>'. Set it with motive_priors(mu = list(<m> = c(shape, scale))).`

## `motive()` (`R/motive.R`)

```r
motive(musica, modality, num_signatures,
       algorithm = c("nuts", "advi"),
       result_name = "result", model_id = NULL,
       chains = 4, iter_warmup = 1000, iter_sampling = 1000,
       cores = 1, seed = 1, priors = motive_priors(),
       chain_selection = c("best", "pool"),
       keep_draws = FALSE, save_fit = NULL, control = list(),
       overwrite = FALSE, verbose = TRUE)
```

Returns the updated musica object; no in-place assignment. Exported.

### Steps

1. **Check arguments** (all before any fitting):
   - `musica` is a musica object; `modality` is a character vector of
     unique, non-empty count table names that exist; `num_signatures` is
     whole numbers ≥ 1, of length 1 (recycled) or `length(modality)`,
     and if named, named by exactly the modalities (then reordered to
     `modality`).
   - `algorithm`, `chain_selection`: `match.arg()`.
   - `chains`, `iter_warmup`, `iter_sampling`, `cores`: one whole number
     ≥ 1; `seed`: one whole number; `keep_draws`, `overwrite`,
     `verbose`: `TRUE` or `FALSE`; `result_name`: one non-empty string;
     `model_id`: `NULL` or one non-empty string.
   - `priors`: the output of `motive_priors()` (a list with exactly its
     four names; otherwise stop: `'priors' must be made with
     motive_priors().`).
   - `control`: a list whose names are among the defaults below;
     otherwise stop: `Unknown 'control' entries: <list>. Valid entries:
     <list>.` Merged over the defaults with `utils::modifyList()`.
   - `save_fit`: `NULL` or one string whose directory exists and which
     doesn't exist yet: `'save_fit' must be the path of a new file in an
     existing directory.`
   - `model_id` defaults to `paste0("motive_", paste(K, collapse =
     "_"))`, e.g. `motive_10_5_5`.
   - With `overwrite = FALSE`, stop now if the model ID is taken, using
     `.multimodal_conflicts()` (below), so a long run is never thrown away
     at the end.
2. **Counts.** For each modality, `.extract_count_table()`. Every table
   must have exactly the samples of `sample_names(musica)`:
   `The count table '<m>' doesn't have the same samples as the musica
   object (missing: <a>; extra: <b>).` Reorder columns to
   `sample_names()`. Drop samples whose total over all fitted modalities
   is 0, with a message naming how many and the first five. Stop if
   fewer than 2 samples remain: `MOTIVE needs at least two samples with
   mutations.`
3. **Priors.** Resolve `priors` against the modalities and the counts
   (default `alpha`, tuned `mu`).
4. **Stan data** (`.motive_stan_data()`): as in "Data" above, with
   `jacobian = 1`.
5. **Initial values** (`.motive_inits()`), one list per chain, inside
   `withr::with_seed(seed, ...)`: `L = diag(S)` (the research run's
   choice) and `mu` = each signature's prior median
   (`scale / qgamma(0.5, shape)`) × `exp(runif(1, -0.5, 0.5))`. Other
   parameters are left out, and rstan draws them at random. (Check that
   rstan accepts partial inits; a test covers it.)
6. **Fit** (`.motive_run()`), timing it:
   - `"nuts"`: one `rstan::sampling(stanmodels$motive, data, chains,
     iter = iter_warmup + iter_sampling, warmup = iter_warmup, cores,
     seed, init, control = list(adapt_delta, max_treedepth), pars, include
     = FALSE, refresh = if (verbose) max(1, floor((iter_warmup +
     iter_sampling) / 10)) else 0)`.
   - `"advi"`: for i in 1..`chains`, `rstan::vb(stanmodels$motive, data,
     seed = seed + i - 1, init = inits[[i]], algorithm =
     control$advi_algorithm, iter = control$advi_iter, output_samples =
     iter_sampling, pars, include = FALSE, refresh)`, each in
     `tryCatch()`. Check whether rstan returns the approximation's mean as
     an extra first draw; if so, drop it so each run has exactly
     `iter_sampling` draws (a test pins this).
7. **Save** the raw output to `save_fit` with `saveRDS()` now, before any
   further step can fail: the stanfit for NUTS, the list of stanfits (or
   error conditions) for ADVI.
8. **Per-chain draws, alignment, selection, summaries** (next sections).
9. **Store** with `add_multimodal_result()` and return its result.

### `control` defaults

| Entry | Default | Used by |
|---|---|---|
| `adapt_delta` | 0.9 | NUTS (research run's value) |
| `max_treedepth` | 10 | NUTS |
| `rhat_threshold` | 1.05 | chain selection |
| `pool_threshold` | 0.9 | `"pool"` |
| `probs` | `c(0.025, 0.975)` | credible intervals |
| `advi_algorithm` | `"meanfield"` | ADVI (`"fullrank"` needs an S'×S' covariance over all parameters, too large at TCGA scale) |
| `advi_iter` | 10000 | ADVI |

## Inference (`R/motive_inference.R`)

All helpers are internal and testable without Stan.

### Per-chain draws (`.motive_chain_draws()`)

From each chain (NUTS) or run (ADVI), the sampling draws as a list:
`lp` (NUTS; `NA` for ADVI), `log_lik`, and arrays with the draw as first
dimension: `signatures[[m]]` [draw, motif, signature], `exposures[[m]]`
[draw, signature, sample], `mu`, `sigma` [draw, label], `correlation`
[draw, label, label]. Dimnames: motif names from the count table,
`Signature1..K_m`, sample names, labels `"<modality>:Signature<k>"`.
`exposures[[m]]` is `lambda`'s rows of modality m. A chain or run that
failed or has no draws is recorded with its error message as `status`
and skipped.

### Alignment (`.match_signatures()`, `.permute_chain()`)

- `.match_signatures(reference, estimate)`: two motifs × signatures
  matrices; returns the permutation `p` that maximizes the total cosine
  similarity, so `estimate[, p]` matches `reference`, using
  `clue::solve_LSAP(similarity, maximum = TRUE)`, and the matched
  similarities.
- `.permute_chain(chain, permutations)`: `permutations` named by modality;
  reorders the signature dimension of `signatures[[m]]` and
  `exposures[[m]]` and the matching joint indices of `mu`, `sigma` and
  both dimensions of `correlation`. Dimnames stay in reference order (the
  permuted values take the reference's names).
- **Within a chain (NUTS only)**: every draw is matched, modality by
  modality, to the chain's highest-`lp` draw and permuted. Mean-field ADVI
  has one mode, so its draws need no alignment.

### Approximate marginal likelihood (`.amlp(log_lik)`)

Pritchard, Stephens and Donnelly (2000), as in the research code:
`dev <- -2 * log_lik`; `-0.5 * (mean(dev) + mean((dev - mean(dev))^2) /
4)` (population variance).

### Chain selection (`.select_chains()`)

Input: the per-chain draws and a `per_chain` table; output: the kept
chains (aligned to the reference) and the completed `per_chain` table.

- **`"best"`, NUTS:**
  1. For each chain, `max_rhat` = the largest `posterior::rhat()` (rank-
     normalized split R-hat on that chain alone) over every stored scalar:
     signature entries, exposures, `mu`, `sigma` and the off-diagonal
     upper triangle of `correlation`. `NA`s are ignored.
  2. Chains with `max_rhat > rhat_threshold` are out. If all are out, the
     threshold becomes the smallest `max_rhat`, with a warning:
     `No chain had split R-hat below <t>; using <t2>, the smallest
     largest R-hat of any chain.`
  3. Borda count among the survivors: rank by `mean_lp` (mean `lp__` over
     the sampling draws) and, separately, by `amlp`, highest first; each
     ranking gives (number of survivors − rank) points. The most points
     wins; a tie goes to the higher `mean_lp`, then the lower chain
     number.
- **`"best"`, ADVI:** the successful run with the highest `amlp`
  (`lp__` is not available from `vb()`, and R-hat doesn't apply).
- **`"pool"`** (NUTS or ADVI): the reference is the chain `"best"` picks.
  For every other surviving chain (NUTS) or successful run (ADVI), match
  its posterior-mean signatures to the reference's, modality by modality;
  it **agrees** when the matched cosine similarities average at least
  `pool_threshold` in every modality. Agreeing chains are permuted to the
  reference labels and pooled with it.

### Summaries (`.motive_summaries()`)

From the kept draws (pooled when `"pool"`):

- Each modality: `signatures` and `exposures` = means over draws;
  credible intervals = `list(lower, upper, probs)` from per-entry
  quantiles at `control$probs`.
- Joint: `correlation` (label × label), `mu`, `sigma` (named by label) =
  means; their credible intervals likewise.

### Diagnostics (`.motive_diagnostics()`)

- `per_chain`: one row per chain or run, columns `chain`, `status`
  (`"ok"` or the error message), `seconds`, `mean_lp`, `amlp`,
  `max_rhat`, `n_divergent`, `n_max_treedepth`, `borda`, `agrees`,
  `kept`, `reference`. Columns that don't apply are `NA`.
  `n_divergent` and `n_max_treedepth` come from
  `rstan::get_sampler_params()` over the sampling iterations.
- `per_parameter` (NUTS only): `parameter`, `rhat`, `ess_bulk`,
  `ess_tail` on the kept draws (across chains when pooled), with names
  `signatures[<label>,<motif>]`, `exposures[<label>,<sample>]`,
  `mu[<label>]`, `sigma[<label>]`, `correlation[<label>,<label>]` (upper
  triangle).
- Warnings: kept draws with divergences
  (`<n> divergent transitions in the kept chains. Consider raising
  control$adapt_delta.`); any `per_parameter` R-hat above
  `rhat_threshold` (`<n> parameters have R-hat above <t> in the kept
  draws.`).

## What `motive()` stores

Through `add_multimodal_result(musica, result_name, model_id, method =
"motive", signatures, exposures, other_parameters, credible_intervals,
diagnostics, fit_settings, draws, overwrite)`, with the default signature
map (labels `"<modality>:Signature<k>"`).

| Where | What |
|---|---|
| each modality's `result_model` | `signatures` (motifs × `Signature1..K_m`, posterior means; columns sum to 1), `exposures` (signatures × kept samples), `credible_intervals = SimpleList(signatures = ..., exposures = ...)` |
| `other_parameters` | `correlation`, `mu`, `sigma` |
| `credible_intervals` | `correlation`, `mu`, `sigma` |
| `sample_parameters` | empty |
| `diagnostics` | `per_chain`, `per_parameter` (NUTS) |
| `fit_settings` | `engine = "stan"`, `algorithm`, `seed`, `chains`, `iter_warmup`, `iter_sampling`, `control` (resolved), `priors` (resolved: per-modality `alpha` vectors, `mu`, `sigma`, `lkj`), `chain_selection`, `kept_chains`, `dropped_samples`, `runtime` (seconds), `versions = c(musicatk, rstan, StanHeaders)` |
| `draws` | only with `keep_draws = TRUE`; see below |

The per-modality `result_model`s' `credible_intervals` for exposures are
already subset with samples (#310); the docs of `motive()` say that
exposures are expected mutation counts.

## The `draws` slot (ADR 0008; `R/class_multimodal_model.R`)

- Add `draws = "SimpleList"` to `multimodal_model`, prototype
  `S4Vectors::SimpleList()`, with an `@slot` line.
- Layout, filled by `motive(keep_draws = TRUE)`:

  ```
  SimpleList(
    chain    = <integer, the kept chain each draw came from>,
    joint    = SimpleList(correlation = [draw, label, label],
                          mu = [draw, label], sigma = [draw, label]),
    modality = SimpleList(SBS96 = SimpleList(signatures = [draw, motif, signature],
                                             exposures  = [draw, signature, sample]),
                          ...))
  ```

  Plain arrays with dimnames, chains merged, already aligned.
- `.joint_draws(joint)`: returns `joint@draws`, or `SimpleList()` when
  the slot is missing (objects saved under 2.7.38). Every read goes
  through it.
- `.update_musica()`: for each joint model without the slot, set it with
  `methods::slot(joint, "draws", check = FALSE) <- SimpleList()`.
- Validity, only when `draws` is not empty (append to
  `.valid_multimodal_model()`):

  | # | Rule | Message |
  |---|---|---|
  | V18 | names ⊆ `chain`, `joint`, `modality`, and `chain` present | `'draws' must have an entry 'chain' and may have 'joint' and 'modality'; found: <list>.` |
  | V19 | `chain` is an integer vector, length ≥ 1, no `NA` | `'draws$chain' must be a vector of chain numbers.` |
  | V20 | every array in `joint` and in each `modality` entry has `dim()[1] == length(chain)` | `Every array in 'draws' must have one row per draw (<n>).` |
  | V21 | `joint` names ⊆ names of `other_parameters` and `sample_parameters` | `'draws$joint' has entries for parameters that don't exist: <list>.` |
  | V22 | `modality` names ⊆ `modalities`; each entry's names ⊆ `signatures`, `exposures` | `'draws$modality' must be named by the model's modalities, each with 'signatures' and/or 'exposures'.` |

  Run V20–V22 only when V18 and V19 pass.
- Link check L7 (in `.joint_link_errors()`): for each modality *m* with
  draws, `dimnames(signatures)[2:3]` equal the `result_model`'s
  signatures' row and column names, and `dimnames(exposures)[2:3]` equal
  its exposures' row and column names. Message after the prefix:
  `the draws of modality '<m>' don't match its model's signatures or samples.`
- Sample subsetting (`.subset_joint_samples()`): subset the sample
  dimension (the last) of each modality's `exposures` draws and of each
  `joint` entry whose name is in `sample_parameters`.
- `name_signatures()`: rename the joint model's map **and** the signature
  dimnames of that modality's draws. Rename `.rename_map_signatures()`
  to `.rename_joint_signatures()` and extend it; update its one caller.
  Joint draws are indexed by label, so they don't change.
- `add_multimodal_result(..., draws = S4Vectors::SimpleList())`: a new
  argument before `overwrite`, passed to the class. Reorder the sample
  dimension of each modality's `exposures` draws (and of `joint` entries
  named in `sample_parameters`) to `sample_names()`, as for
  `sample_parameters`; unknown samples stop with
  `The draws of '<name>' have samples that are not in the musica object: <list>.`
- New generic `posterior_draws(x)`, method for `multimodal_model`,
  returns `.joint_draws(x)`. Exported, with an example. Before adding it,
  check that no Imports package exports a function of that name.
- `show()`: add a line `draws: none` or `draws: <n> (chains <list>)`.

### `.multimodal_conflicts()` (`R/class_result_collection.R`)

Factor step 3 of `.store_multimodal()` (finding where a model ID is
already used: as a joint model, or in a modality) into
`.multimodal_conflicts(musica, result_name, model_id, modalities)`,
returning the character vector of places (empty when none). Use it in
`.store_multimodal()` (unchanged behaviour) and in `motive()`'s early
check, which stops with the same message.

## Validation (`dev/motive-validation/`, not run by `make test`)

Scripts and their recorded output are committed. They need the research
files in `~/Documents/MUSICATK_MOTIVE`; each script stops with a clear
message if they are missing.

1. **`log-density.R`**: for M = 1, 2, 3 and 4, with simulated data:
   compile the research model (M = 3: `MOTIF_M3_alpha.stan`; M = 1, 2, 4:
   the file `print.mmnmf(M, is.sparse = TRUE)` writes, whose priors match
   the alpha model's) and `motive.stan` from the package
   (`stanmodels$motive`). At five random constrained parameter points,
   compute `log_prob(adjust_transform = FALSE)` on both, with
   `jacobian = 0` for `motive.stan` (mapping `psi` to `psi_free` with the
   inverse stick-breaking transform in R: `z[k] = x[k] / (1 -
   sum(x[1:(k-1)]))`, `y[k] = qlogis(z[k]) + log(D - k)`). They must agree
   within `1e-8` relative. Also check that `jacobian = 1` adds exactly the
   stick-breaking log-Jacobian computed in R.
2. **`tcga-comparison.R`**: on about 100 samples of the TCGA tables in
   `~/Documents/MUSICATK_MOTIVE/data`, K = 10/5/5, with identical priors
   (the research run's per-cell `mu` tuning, passed explicitly through
   `motive_priors(mu = )`, so that only the code differs): fit both
   models with 2 chains × 500/500 iterations, same seed. Record, after
   one-to-one matching, the cosine similarity of the posterior-mean
   signatures (expect > 0.95 for the matched signatures of the best
   chains) and the correlation between the `mu` estimates, plus both run
   times. Run it in the background; if it takes more than a few hours,
   shrink it (fewer samples or iterations) and say so in the output.

## Tests

### Fixture (`tests/testthat/helper-motive.R`)

`.simulate_motive(n_samples = 12, k = c(SBS96 = 2, TOYA = 1), n_toy =
10, seed = 1, scale = 200)`: the first modality is always `SBS96` (96
motifs, because `create_musica_from_counts()` builds the object from a
standard table); every other modality is a toy table of `n_toy` motifs,
added with the internal `.create_count_table()`. It draws Dirichlet
signatures concentrated on a few motifs (so they are distinct),
correlated log-normal exposures with mean `scale` (one strongly
correlated pair between the first two modalities when there are two or
more), and Poisson counts. Returns `list(musica, truth)`. Uses
`withr::with_seed()`.

### Unit tests (no Stan)

1. `motive_priors()`: defaults; each error message; a list `alpha` by
   modality; the `SBS`/other default rule when resolved
   (`musicatk:::.motive_resolve_priors()`); wrong-length `alpha` and
   unknown modality names stop.
2. `.motive_tune_mu()`: on `x` drawn from a known inverse-Gamma (shape 3,
   scale 400, 2000 draws), the fitted quantiles are within 5% of the
   true ones; constant totals stop with `regexp = "Could not tune"`.
3. Stan data: `counts` rebuilt from the flat vector with the offsets
   equals each table; samples with no mutations are dropped with a
   message; a table missing a sample stops; fewer than 2 samples stop.
4. `.match_signatures()`: a known permutation is recovered; a case where
   two estimates are both closest to one reference (so `which.max` would
   map both to it) still returns a permutation; `.permute_chain()` moves
   `correlation` rows and columns together and keeps dimnames.
5. `.select_chains()` on hand-built per-chain inputs: the R-hat filter;
   the relaxed threshold with its warning; Borda points and both tie
   rules; ADVI picks the highest `amlp`; pool agreement just above and
   just below `pool_threshold`.
6. `.amlp()` against a hand computation.
7. `draws` slot (in `test-class-multimodal-model.R`, via
   `add_multimodal_result(draws = )` on the existing toy fixtures): one
   `expect_error(regexp =)` per rule V18–V22 and for L7; sample subsetting
   keeps the right draws; `name_signatures()` renames draws dimnames;
   `posterior_draws()` round-trips; `show()` prints the draws line; a
   joint model without the slot (removed with `attr(x, "draws") <- NULL`)
   is updated by `updateObject()`.
8. `motive()` argument errors, one per message in step 1, each before
   any Stan call.

### End-to-end tests (Stan)

On `.simulate_motive()` data. Keep the file under about 90 seconds.

9. NUTS, 2 chains × 100/100, `"best"`: the stored model has the right
   modalities, `num_signatures()`, dimnames, signature columns summing to
   1, credible intervals with `lower <= mean <= upper`, `per_chain` and
   `per_parameter` columns, `fit_settings` names, and exactly one kept
   chain.
10. The same with `"pool"`: `kept_chains` is consistent with
    `per_chain$agrees`.
11. `keep_draws = TRUE`: draws shapes and dimnames, `length(chain)` =
    100 × kept chains; `save_fit` writes a readable stanfit.
12. ADVI, 2 runs: each run has exactly `iter_sampling` draws; the best has
    the highest `amlp`.
13. Three modalities (one ADVI run): stored and valid.
14. `overwrite`: a second `motive()` with the same ID stops before fitting
    (`regexp = "already exists"`, and fast); with `overwrite = TRUE` it
    replaces the model.
15. Recovery: 60 samples, `k = c(SBS96 = 3, TOYA = 2)`, scale 500, NUTS
    with 1 chain of 50 + 50 iterations and `max_treedepth = 6`, started at
    the true values (`.motive_inits()` mocked): every true signature has a
    matched estimate with cosine > 0.9, and the true correlated pair has
    the largest estimated off-diagonal correlation across modalities.
    (Amended 2026-12-24 with the maintainer: the first version used ADVI
    with 2 runs, which passed only by luck of the seed. Only 2 of 8 seeds
    cleared 0.9 under either rstan 2.32.7 or 2.39.1 (the worst SBS96 match
    went as low as 0.26), while NUTS recovered every seed at 0.995 or
    better. The
    `motive()` docs now say ADVI does not work well for this model.)

## Docs, NEWS, version, pkgdown

- Roxygen for `motive()` (title "Discover signatures jointly across
  modalities with MOTIVE"), `motive_priors()`, `posterior_draws()` and the
  new slot. `motive()`'s `@details`: the model in a few sentences;
  algorithms; chain selection; what is stored and where (with
  `get_multimodal()`, `other_parameters()`, `credible_intervals()`,
  `diagnostics()`, `fit_settings()`, `posterior_draws()`); the size of
  draws (about 100 MB for 500 samples, K = 10/5/5, 1000 draws); that
  exposures are expected counts; `@references` Pritchard et al. (2000)
  for the AMLP. Its example, for R novices (one step per line, a comment
  each), runs ADVI on the bundled `musica` object (SBS96 only, K = 2,
  `chains = 1`, small `iter_sampling` and `advi_iter`) in a few seconds,
  then shows `get_multimodal()` and `plot_signatures()`.
- `make docs`; keep `@importFrom` lines whole and revert roxygen version
  churn (AGENTS.md / memory).
- `_pkgdown.yml`: add `motive`, `motive_priors`, `posterior_draws` to the
  "Multimodal models" section. Then `make site-check`.
- `NEWS.md`, `# musicatk 2.7.39 (<date>)`:
  - New function `motive()` fits MOTIVE, a Bayesian model that discovers
    signatures in several modalities at once (such as SBS, DBS and
    indels) with exposures correlated across all of them, using Stan
    (NUTS or variational inference). Results are stored as a multimodal
    model (ADR 0006); `motive_priors()` sets its priors. musicatk now
    contains compiled code (ADR 0007).
  - `multimodal_model` gains a `draws` slot, filled by
    `motive(keep_draws = TRUE)` and read with `posterior_draws()`; sample
    subsetting and `name_signatures()` keep it in step (ADR 0008).
  - `add_multimodal_result()` gains a `draws` argument.
- `DESCRIPTION`: `Version: 2.7.39`.
- `AGENTS.md`: replace "Pure R: no `src/`…" with the compiled layout
  (Stan model in `inst/stan/`, `src/` generated by rstantools, never
  hand-edited; a C++ toolchain and about 3 GB of memory to build;
  `load_all()` compiles on first use); add the new files to Layout.
- No vignette or article change.

## Workflow and checks

1. Before code: the maintainer accepts ADRs 0007 and 0008 (#312).
2. While developing: `make test-one FILTER=motive` and
   `FILTER=class-multimodal-model`. The discovery-prediction tests take
   about 10 minutes; run them only with the full suite.
3. Commits in small steps: build scaffolding and Stan model; validation
   scripts; priors and data; inference helpers; `motive()`; `draws` slot;
   docs and NEWS.
4. Before hand-off: `make test`, `make coverage` (must not drop),
   `make lint` (new and changed R code clean).
5. Before a PR: `make check-full`, `make bioccheck`. Expected NOTE:
   installed size (the compiled model); triage any other.
6. Review: a fresh subagent checks the diff against this spec, then
   `/code-review`.
7. Hand-off as in the standards. The PR says `Fixes #312` and
   "Part of #206".

## Done when

- [ ] ADRs 0007 and 0008 accepted; ADR 0006 status line and the ADR index
      updated
- [ ] `motive.stan` compiles in the package; `log-density.R` passes for
      M = 1–4; `tcga-comparison.R` run and recorded
- [ ] `motive()` and `motive_priors()` exported, documented, with a
      runnable example
- [ ] `draws` slot with V18–V22, L7, subsetting, renaming, `show()`,
      `posterior_draws()`, `add_multimodal_result(draws = )`
- [ ] Tests 1–15 pass; the whole suite passes; coverage doesn't drop
- [ ] `make docs`, `make site-check`, `make lint`, `make check-full`,
      `make bioccheck` clean (NOTEs triaged)
- [ ] NEWS 2.7.39, version bumped, `_pkgdown.yml` and AGENTS.md updated

## Out of scope

- MAP, and any custom optimizer outside Stan.
- MOTET's fitting function.
- `plot_correlation()` and `plot_diagnostics()` (next spec), and the
  MOTIVE pkgdown article (the spec after).
- The exposure-scale correlation (`calc.rho()` in the research code).
- Shiny support.
- Research-code issue to pass to the authors, not fixed here:
  `source/cosine_similarity.R:156` builds `rho.tilde` with
  `crossprod(L)` (LᵀL); the correlation is `tcrossprod(L)` (L Lᵀ).
