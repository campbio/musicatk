# Spec: classes for multimodal signature models (MOTIVE, MOTET)

Design agreed with the maintainer on 2026-12-21. This is the first of two
pieces of work that bring the MOTIVE model into musicatk for its
*Bioinformatics* paper:

1. **This spec:** the S4 classes, storage and accessors that hold a
   multimodal model, a model fitted jointly on several count tables
   (modalities). Pure R. No Stan, no fitting code.
2. **Next spec:** `motive()`, the Stan model compiled with rstantools,
   inference (NUTS, ADVI, MAP), priors and chain selection, with its own
   ADR for the Stan dependency.

The design must also hold MOTET, a second multimodal Stan model from the
same group (bioRxiv 10.64898/2026.11.12.765471). It was checked against
both models' Stan code. Inference may later move away from Stan, so
nothing in the classes is specific to Stan or to one model. The change
alters the object model, so it needs ADR 0006
(`dev/adr/0006-multimodal-results.md`). Devel only.

## The two models

- **MOTIVE.** Each modality *m* has its own K_m signatures (`psi_m`,
  D_m × K_m). Exposures are log-normal, correlated across all
  sum(K) signatures of all modalities (LKJ prior on the Cholesky factor).
  Joint parameters: the sum(K) × sum(K) correlation, and `mu`, `sigma` per
  signature. Every signature belongs to exactly one modality.
- **MOTET.** K mutational processes (MPs). A sample has one activity per
  MP (`lambda`, N × K, log-normal, correlated across MPs). Each MP has a
  component signature in each modality (`psi_m`) and a split across
  modalities (`epsilon`, K × M simplex). The modality-*m* counts of a
  sample come from `lambda * epsilon[, m]`. An MP may have no component
  in a modality (`epsilon[k, m]` near zero). One variant adds a
  per-sample offset, `coverage`.

## Decisions

- **One concrete class, `multimodal_model`, for every joint model.**
  Model-specific parameters go in named `SimpleList`s instead of typed
  slots per model, so a new model, or a new inference method, needs no
  class change.
- **The per-modality signatures and exposures stay ordinary
  `result_model` objects** in the existing
  `result_collection@modality[[modality]][[model_id]]`, under the joint
  model's `model_id`. Every existing function (plots, COSMIC comparison,
  clustering, UMAP, differential analysis) then works on each modality
  unchanged. The joint object holds only what belongs to no single
  modality. It isn't the only copy of the per-modality results; a
  validity check keeps the two in step instead, because
  `get_model()`, `get_modality()` and several plots read
  `@modality` directly.
- **A modality's `result_model` holds only the signatures present in that
  modality.** An all-zero column would break plots and cosine
  comparisons. Which MPs count as present is decided by the fitting
  function, not by the classes.
- **`signature_map` is the one link between joint parameters and
  per-modality signatures.** Joint parameters are indexed by a stable
  `label`; renaming a signature changes only the map.
- **Joint parameters with samples as columns are kept apart**, in
  `sample_parameters`, so subsetting samples can subset them without
  guessing.
- **Existing generics are reused where the meaning is the same**
  (`other_parameters()`, `credible_intervals()`, `model_id()`,
  `modality()`, `num_signatures()`). The settings accessor is
  `fit_settings()`.
- **Joint models are read through `get_multimodal()`**; the accessors
  above take the `multimodal_model`. They get no `musica` methods, so
  their argument lists stay the same as for `result_model`.

## Package code

### `multimodal_model` (`R/class_multimodal_model.R`, new)

```
multimodal_model
  @model_id            character(1)   e.g. "motive_10_5_5"
  @method              character(1)   e.g. "motive", "motet"
  @modalities          character      ordered, unique, e.g. c("SBS96", "DBS78", "IND83")
  @signature_map       data.frame     columns label, modality, signature (character)
  @other_parameters    SimpleList     joint parameters not indexed by sample
  @sample_parameters   SimpleList     joint parameters with samples as columns
  @credible_intervals  SimpleList     keyed by parameter name
  @diagnostics         SimpleList     fit diagnostics
  @fit_settings        list           how the model was fitted
```

**`signature_map`.** One row per (label, modality) pair that has a
signature.

| Model | label | modality | signature |
|---|---|---|---|
| MOTIVE | `SBS96:Signature1` | SBS96 | Signature1 |
| MOTIVE | `DBS78:Signature1` | DBS78 | Signature1 |
| MOTET | `MP3` | SBS96 | MP3 |
| MOTET | `MP3` | DBS78 | MP3 |

MOTET's `MP3` with no IND83 component has no IND83 row.

**Conventions** (documented on the class page; not enforced, except where
listed under validity):

- A joint parameter indexed by signature uses the map's labels as its
  names or dimnames: MOTIVE `correlation` is label × label, `mu` and
  `sigma` are vectors named by label; MOTET `epsilon` is label ×
  modality.
- `sample_parameters` entries are matrices with samples as columns: MOTET
  `activity` is label × sample and `coverage` is 1 × sample. An input
  indexed by sample, such as `coverage`, goes here too, so subsetting
  keeps it aligned.
- `credible_intervals[[name]]` is `list(lower, upper, probs)`: `lower`
  and `upper` have the shape and dimnames of the estimate, and `probs`
  is the pair of probabilities (e.g. `c(0.025, 0.975)`). The same
  structure is used in each `result_model`'s `credible_intervals`, keyed
  `"signatures"` and `"exposures"`. This is its first use.
- `diagnostics`: for Bayesian fits, `per_chain` (data.frame, one row per
  chain) and `per_parameter` (data.frame, one row per parameter). Empty
  when not computed.
- `fit_settings`: at least `engine` (e.g. `"stan"`), `algorithm` (e.g.
  `"nuts"`), `seed`, and `versions` (named character of package and engine
  versions). Model-specific entries (priors, chains, iterations) are
  added by the fitting function.

**Validity (class level)**

- `model_id`, `method`: one non-empty string each.
- `modalities`: non-empty, unique, no `NA` or `""`.
- `signature_map`: columns exactly `label`, `modality`, `signature`, all
  character with no `NA` or `""`; every `modality` value is in
  `@modalities`, and each of `@modalities` has at least one row; no
  duplicate (`modality`, `signature`) or (`label`, `modality`) pairs.
- `other_parameters`, `sample_parameters`: every entry named, names
  unique, and no name in both lists.
- `sample_parameters`: each entry a matrix with unique, non-empty column
  names, and all entries have the same column names in the same order.
- `credible_intervals`: names are a subset of the names in
  `other_parameters` and `sample_parameters`; each entry is a list with
  `lower`, `upper` and `probs`, where `lower` and `upper` have the same
  dimensions as the parameter, and `probs` is two increasing numbers in
  [0, 1].
- `diagnostics`: entries named. `fit_settings`: entries named.

### `result_collection` (`R/class_result_collection.R`)

- New slot `multimodal = "SimpleList"`, keyed by `model_id`, prototype
  `SimpleList()`.
- Validity, added to `.valid_result_collection()`, for each
  `multimodal` entry:
  - it is a `multimodal_model` whose `model_id` equals its name;
  - every one of its modalities has a `result_model` under the same
    `model_id`;
  - for each modality, the map's `signature` values are exactly the
    column names of that `result_model`'s signatures (no missing or
    extra signatures);
  - the exposures of all its `result_model`s have the same sample
    columns in the same order, and so do its `sample_parameters`.
- `.store_model()` stops when the (modality, `model_id`) it would replace
  belongs to a joint model: "Model 'x' in modality 'SBS96' is part of
  the multimodal model 'x' in result 'result'; replace the whole model
  instead." This reaches `discover_signatures()`, `predict_exposure()`
  and `add_result()` with `overwrite = TRUE`.
- New internal `.store_multimodal(musica, result_name, joint, models,
  overwrite)`, where `models` is a list of `result_model`s named by
  modality:
  1. checks that `names(models)` equals `modality(joint)` and that every
     model's `model_id` is `model_id(joint)`;
  2. with `overwrite = FALSE`, stops if that `model_id` exists as a joint
     model or in any of the modalities, naming where;
  3. with `overwrite = TRUE`, removes an existing joint model of that ID
     with all its per-modality models (its modalities may differ from the
     new ones), then writes;
  4. writes every per-modality model and the joint object, then
     validates the musica object once, so nothing is left half-written.

### `musica` (`R/class_musica.R`)

- `.update_musica()` also gives every `result_collection` that lacks the
  slot an empty `multimodal`, as it does for `genome_build` (ADR 0005).
  Objects saved by earlier versions then work after their first update;
  accessors on them call `.update_musica()` first.
- Validity: `sample_parameters` columns of every joint model must be
  samples of the object, as is checked for exposures now.
- `.subset_result_list()` also subsets, to the kept samples:
  `sample_parameters` and their `credible_intervals`, and the
  `"exposures"` intervals of each `result_model`.
- `name_signatures()`: when the model belongs to a joint model, also
  updates the `signature` column of that modality's rows in the map.
  Labels don't change, so the joint parameters stay valid.
- `combine_musica()` drops every result, so it drops joint models too;
  only its message is checked.

### Accessors (`R/class_multimodal_model.R`)

| Function | Kind | Returns |
|---|---|---|
| `get_multimodal(x, result, model_id)` | new generic; methods for `musica` and `result_collection` | the `multimodal_model`; stops naming the available joint models if not found |
| `model_id(x)` | existing generic, new method | `character(1)` |
| `modality(x)` | existing generic, new method | the modalities, in order |
| `num_signatures(x)` | existing generic, new method | named integer per modality, counted from the map |
| `other_parameters(x, name = NULL)` | existing generic, new method | the `SimpleList`, or one entry by name (stops naming the available ones if absent) |
| `credible_intervals(x, name = NULL)` | existing generic, new method | as above |
| `sample_parameters(x, name = NULL)` | new generic | as above |
| `signature_map(x)` | new generic | the data.frame |
| `diagnostics(x)` | new generic | the `SimpleList` |
| `fit_settings(x)` | new generic | the list |

No replacement methods: joint models are built whole and stored with
`.store_multimodal()`.

A `show()` method prints the method, model ID, modalities with their
signature counts, and the names in `other_parameters`,
`sample_parameters` and `diagnostics`.

### Adding a joint model by hand (`R/load_data.R`, next to `add_result()`)

`add_multimodal_result(musica, result_name, model_id, method, signatures,
exposures, signature_map = NULL, other_parameters = SimpleList(),
sample_parameters = SimpleList(), credible_intervals = SimpleList(),
diagnostics = SimpleList(), fit_settings = list(), overwrite = FALSE)`,
exported, returns the updated musica object.

- `signatures` and `exposures`: lists named by modality, of matrices as
  for `add_result()`.
- `signature_map = NULL` builds the MOTIVE-style map: one label
  `<modality>:<signature>` per signature.
- It builds the `result_model`s and the `multimodal_model` and calls
  `.store_multimodal()`.

It is the one public way to store a joint model, until each model has
its own fitting function. The paper repositories and MOTET's development
code can use it, and the tests use it to build fixtures. It returns the
object rather than changing it in place, so it doesn't add to #205.

## Tests (`tests/testthat/test-class-multimodal-model.R`, new)

Two hand-built fixtures with small random matrices and no Stan: a
MOTIVE-like model (two modalities, `correlation`, `mu`, `sigma`, intervals
for `correlation`) and a MOTET-like model (three modalities, one MP with
no component in one modality, `activity` and `coverage` in
`sample_parameters`), stored on a small musica object with
`add_multimodal_result()`.

- Accessors return the stored values. `num_signatures()` counts from the
  map, including the MOTET MP with a missing component. `name = ` returns
  one entry and stops on an unknown name (`regexp`).
- Downstream functions work on a modality of a joint model:
  `plot_signatures()` and `plot_exposures()` on one of its modalities.
- Each class-level validity rule fails with its own message (one
  `expect_error(..., regexp = )` per rule).
- Collection validity: a missing per-modality model, a map signature
  missing from the `result_model`, an extra signature not in the map, and
  mismatched samples each fail.
- `.store_multimodal()`: a duplicate ID stops without `overwrite`;
  `overwrite = TRUE` replaces it, including removing a modality the new
  model no longer has.
- `add_result(..., overwrite = TRUE)` on a modality of a joint model
  stops with the "part of the multimodal model" message.
- `subset_musica_by_annotation()` and `subset_musica_by_counts()` subset
  `sample_parameters`, their intervals and exposure intervals to the
  kept samples, in order.
- `name_signatures()` on a joint model's modality updates the map, and
  the object stays valid.
- An object whose `result_collection` lacks `@multimodal`, as one saved
  by an earlier version, works with `get_multimodal()` (a clean "not
  found" error) and `add_multimodal_result()`.
- `show()` output (`expect_output`).

Each new test must first fail on its assertion, not on a missing
function: stubs come first where needed.

## Docs, NEWS, version

- Roxygen for the class (slots and conventions), every new generic and
  method, and `add_multimodal_result()` with a runnable example (a
  hand-built two-modality model on the bundled `musica` object). Run
  `make docs`. Keep `@importFrom` on one line and revert any roxygen
  version churn in DESCRIPTION.
- `_pkgdown.yml`: a new reference section "Multimodal models" with
  `multimodal_model-class`, `add_multimodal_result`, `get_multimodal`,
  `sample_parameters`, `signature_map`, `diagnostics`, `fit_settings`;
  then `make site-check`.
- NEWS: one entry under 2.7.38 for `add_multimodal_result()`, the class
  and accessors, and the `.store_model()` change for joint models.
- Version 2.7.37 → 2.7.38.
- No vignette or article change. The MOTIVE article comes with
  `motive()`.
- ADR 0006, status Proposed. The ADR process asks for a GitHub issue
  proposing it; the maintainer decides whether to open one or extend
  #206.

## Checks

While developing: `make test-one FILTER=class-multimodal-model`. Before
hand-off: `make test`, `make coverage` (must not drop), `make lint` on
changed files. Before a PR: `make check-full` and `make bioccheck`.

## Out of scope (next spec: `motive()`)

- `motive()`, `inst/stan/motive.stan`, rstantools, and the Stan
  dependency ADR.
- Chain selection: best chain by default (split R-hat filter, then a
  Borda count of mean `lp__` and approximate marginal likelihood), with
  pooling of chains that agree as an option.
- Label alignment within chains: one-to-one matching, fixing the
  research code's `which.max`, which can map two signatures to one.
  Being reworked in another session.
- Priors: inverse-Gamma prior on `mu`, tuned as an inverse-Gamma (the
  research code tuned a Gamma and used it as inverse-Gamma). Open
  question for the authors: `mu` is tuned from per-motif counts, while
  it is the mean exposure of a signature, which is on a larger scale.
- MOTET: the threshold on `epsilon` for leaving an MP out of a
  modality's `result_model`.
- `plot_correlation()` and `plot_diagnostics()`.
- Shiny support.
