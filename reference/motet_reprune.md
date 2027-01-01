# Prune a stored MOTET model again, without fitting it again

Applies another pruning rule to a model fitted with
[`motet`](https://campbio.github.io/musicatk/reference/motet.md), using
the summaries of every fitted process that the fit kept in
[`diagnostics`](https://campbio.github.io/musicatk/reference/diagnostics.md)`()$unpruned`.
It takes seconds, where a refit takes minutes, and it can both drop
processes the model stores and restore processes it dropped.

## Usage

``` r
motet_reprune(
  musica,
  model_id,
  pruning = motet_pruning(),
  result_name = "result",
  new_model_id = NULL,
  overwrite = FALSE,
  verbose = TRUE
)
```

## Arguments

- musica:

  A
  [musica](https://campbio.github.io/musicatk/reference/musica-class.md)
  object holding the model.

- model_id:

  The name of a model fitted with
  [`motet`](https://campbio.github.io/musicatk/reference/motet.md).

- pruning:

  The rule to apply, from
  [`motet_pruning`](https://campbio.github.io/musicatk/reference/motet_pruning.md).
  Default
  [`motet_pruning()`](https://campbio.github.io/musicatk/reference/motet_pruning.md).

- result_name:

  Name of the result list entry holding the model. Default `"result"`.

- new_model_id:

  Name to store the re-pruned model under, so that two prunings of one
  fit can be compared. Default `NULL`, which replaces the model at
  `model_id`.

- overwrite:

  If `TRUE`, a model already stored at `new_model_id` is replaced.
  Default `FALSE`. Without `new_model_id`, the model at `model_id` is
  always replaced.

- verbose:

  If `TRUE`, messages say which processes the rule drops and restores,
  and which it removes from or adds to a modality. Default `TRUE`.

## Value

The
[musica](https://campbio.github.io/musicatk/reference/musica-class.md)
object with the re-pruned model.

## Details

The processes keep the numbers they were fitted at, so a process has the
same label in the re-pruned model as in the model it came from, and the
two can be compared process by process. Names given with
[`name_signatures`](https://campbio.github.io/musicatk/reference/name_signatures.md)
are carried across; a process the model didn't hold comes back under its
`MP<k>` label.

**What is restored is a summary.** `diagnostics()$unpruned` holds the
posterior means and credible intervals of every fitted process, not its
draws, so a re-pruned model has the same signatures, exposures and
intervals as a fit pruned that way, but posterior draws only when the
new rule keeps a subset of the processes the model already stores, in
the modalities it stores them in. When it restores a process, or adds
one to a modality, the draws are dropped, with a message, and only a new
fit can bring them back. The model is rebuilt from the fit, so anything
changed in it afterwards with `signatures<-`, `exposures<-` or
`credible_intervals<-` is replaced by the fitted values; names from
[`name_signatures`](https://campbio.github.io/musicatk/reference/name_signatures.md)
are the exception and are carried over.

**What describes the fit, not the stored model.**
[`fit_settings`](https://campbio.github.io/musicatk/reference/fit_settings.md)
keeps the fit's `runtime`, and the diagnostics per chain and per
parameter are those of the fit. The per-parameter diagnostics cover
every fitted process, so a restored process has its R-hat and effective
sample sizes, and a dropped one keeps them; their column `stored` is
updated, and R-hat is warned about for the stored processes, as a fit at
the new rule would. With `new_model_id = NULL` the model at `model_id`
is replaced, draws and all, whatever `overwrite` says; pass a name to
keep both and compare them.

## See also

[`motet`](https://campbio.github.io/musicatk/reference/motet.md),
[`motet_pruning`](https://campbio.github.io/musicatk/reference/motet_pruning.md)

## Examples

``` r
data(dbs_musica)
# Fit three processes with a short variational run. On five samples the
# default rule keeps only the one process that carries the mutations.
dbs_musica <- motet(dbs_musica,
  modality = c("SBS96", "DBS78"), num_processes = 3, algorithm = "advi",
  chains = 1, iter_sampling = 100, control = list(advi_iter = 2000),
  verbose = FALSE
)
#> Warning: Pareto k diagnostic value is 5.15. Resampling is disabled. Decreasing tol_rel_obj may help if variational algorithm has terminated prematurely. Otherwise consider using sampling instead.
# Look at the other two again, with no threshold on a process's share
dbs_musica <- motet_reprune(dbs_musica,
  model_id = "motet_3", pruning = motet_pruning(min_contribution = 0),
  new_model_id = "motet_3_all"
)
#> Re-pruned 'motet_3': 3 of 3 fitted processes are stored; restored MP2, MP3. See diagnostics()$pruning.
# Where each process fell under the new rule
joint <- get_multimodal(dbs_musica, "result", "motet_3_all")
diagnostics(joint)$pruning
#>   process label modality    epsilon  mean_share  peak_share peak_count
#> 1       1   MP1    SBS96 0.97661338 0.992644036 0.994320912 1712.23550
#> 2       1   MP1    DBS78 0.02338663 0.969807006 0.977060267   41.00161
#> 3       2   MP2    SBS96 0.87909574 0.002558551 0.000000000         NA
#> 4       2   MP2    DBS78 0.12090424 0.014735339 0.000000000         NA
#> 5       3   MP3    SBS96 0.92727530 0.004797413 0.006700901   10.03740
#> 6       3   MP3    DBS78 0.07272474 0.015457656 0.000000000         NA
#>   peak_samples kept dropped_process
#> 1            5 TRUE           FALSE
#> 2            5 TRUE           FALSE
#> 3            0 TRUE           FALSE
#> 4            0 TRUE           FALSE
#> 5            0 TRUE           FALSE
#> 6            0 TRUE           FALSE
```
