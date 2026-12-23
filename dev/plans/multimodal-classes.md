# Spec: classes for multimodal signature models (MOTIVE, MOTET)

- **Status:** approved by the maintainer on 2026-12-21. Not yet built.
- **Issue:** #309 (ADR proposal). Related: #206 (Stan prerequisites).
- **ADR:** `dev/adr/0006-multimodal-results.md`.
- **Branch:** `feature/multimodal-classes`, from `devel` at `fa28b7d`.
  Build on this branch; this spec and the ADR are its first commit.
- **Version:** 2.7.37 → 2.7.38. Devel only, an enhancement, not a release
  fix.

This spec is written so an agent with no other context can build it.
Read all of it before starting, and follow AGENTS.md and the shared
standards (test first, Makefile targets only, no `@` outside
`R/class_*.R`).

## Background

musicatk will get the MOTIVE model, a Bayesian model fitted in Stan, for
its *Bioinformatics* paper. A second model from the group, MOTET
(bioRxiv 10.64898/2026.11.12.765471), will follow. Both fit several count
tables (**modalities**, such as SBS96, DBS78 and IND83) at once. The work
comes in two pieces:

1. **This spec:** the S4 classes, storage, accessors and checks that hold
   a multimodal model. Pure R: no Stan, no fitting code, no new
   dependencies.
2. **A later spec:** `motive()`, the Stan model compiled through
   rstantools, inference, priors and chain selection, with its own ADR for
   the Stan dependency (see "Out of scope").

musicatk stores results as `result_list[[result_name]]` (a
`result_collection`), whose `@modality[[modality]][[model_id]]` is a
`result_model` (signatures: motifs × signatures; exposures: signatures ×
samples). Every downstream function finds a model by
`(result_name, modality, model_id)`.

### The two models

- **MOTIVE.** Each modality *m* has its own K_m signatures (`psi_m`).
  Exposures are log-normal and correlated across all sum(K) signatures of
  all modalities. Joint parameters: the sum(K) × sum(K) correlation, and
  `mu`, `sigma` per signature. Every signature belongs to exactly one
  modality.
- **MOTET.** K mutational processes (MPs). Each sample has one activity
  per MP (`lambda`, samples × K, log-normal, correlated across MPs). Each
  MP has a component signature per modality (`psi_m`) and a split across
  modalities (`epsilon`, K × M; rows sum to 1). The modality-*m* counts
  come from `lambda * epsilon[, m]`. An MP may have no component in a
  modality (`epsilon[k, m]` near zero). One variant adds a per-sample
  input, `coverage`. The fitting function will decide which MPs count as
  present in a modality; the classes only have to allow an MP to be
  missing from one.

How each model maps onto the classes below:

| Model quantity | Stored in |
|---|---|
| MOTIVE `psi_m`, exposures of modality *m* | that modality's `result_model` |
| MOTIVE correlation, `mu`, `sigma` | `other_parameters$correlation` (label × label), `$mu`, `$sigma` (named by label) |
| MOTET `psi_m` (MPs present in *m*) | that modality's `result_model` signatures, columns `MP1`, `MP2`, ... |
| MOTET `lambda * epsilon[, m]` | that modality's `result_model` exposures |
| MOTET `lambda` (activity) | `sample_parameters$activity` (label × sample) |
| MOTET `coverage` | `sample_parameters$coverage` (1 × sample) |
| MOTET `epsilon`, correlation, `mu`, `sigma` | `other_parameters` (label × modality, label × label, named vectors) |

## Decisions

- **One concrete class, `multimodal_model`, for every joint model.**
  Model-specific parameters go in named `SimpleList`s, not typed slots, so
  a new model or a new inference method needs no class change.
- **Per-modality results stay ordinary `result_model`s** in
  `@modality[[modality]][[model_id]]`, under the joint model's
  `model_id`. All existing functions then work on each modality
  unchanged. The joint object holds only what belongs to no single
  modality.
- **A modality's `result_model` holds only the signatures present in that
  modality.** No all-zero columns.
- **`signature_map` (label, modality, signature) is the one link** between
  joint parameters and per-modality signatures. Joint parameters are
  indexed by the stable `label`. Renaming a signature changes only the
  map's `signature` column.
- **Joint parameters with samples as columns go in `sample_parameters`**,
  apart from the others, so sample subsetting handles them without
  guessing.
- **Joint-model consistency is checked in one helper**,
  `.multimodal_link_errors()`, called from both `.valid_result_collection()`
  and `.valid_musica()`. Both calls are needed: `validObject()` doesn't
  validate objects nested in slots, and `.store_model()` edits the
  collection in place, then validates only the musica object.
- **Existing generics are reused where the meaning is the same**:
  `other_parameters()`, `credible_intervals()`, `model_id()`,
  `modality()`, `num_signatures()`. New generics: `get_multimodal()`,
  `sample_parameters()`, `signature_map()`, `diagnostics()`,
  `fit_settings()`.
- **The new accessors take the `multimodal_model`.** They get no `musica`
  methods; a user calls `get_multimodal()` first. This keeps their
  argument lists the same as for `result_model`.
- **No replacement methods** for `multimodal_model`. A joint model is
  built whole and stored with `.store_multimodal()`.
- **`add_multimodal_result()` is exported** as the one public way to store
  a joint model by hand. The paper repositories and MOTET's development
  code use it, and the tests use it to build fixtures. It returns the
  updated object and doesn't assign in place, so it doesn't add to #205.

## Files

| File | Change |
|---|---|
| `R/class_multimodal_model.R` | **new**: class, validity, internal helpers, generics, accessors, `show()` |
| `R/class_result_collection.R` | `multimodal` slot, validity call, `.store_model()` refusal, `.store_multimodal()` |
| `R/class_musica.R` | `.update_musica()`, `.valid_musica()`, `.subset_result_list()`, `name_signatures()` |
| `R/load_data.R` | `add_multimodal_result()`, after `add_result()` |
| `tests/testthat/helper-multimodal.R` | **new**: toy fixtures |
| `tests/testthat/test-class-multimodal-model.R` | **new**: tests |
| `DESCRIPTION` | version; Collate (regenerated by `make docs`) |
| `NAMESPACE`, `man/*.Rd` | regenerated by `make docs`, never hand-edited |
| `_pkgdown.yml` | new reference section |
| `NEWS.md` | 2.7.38 entry |
| `dev/adr/0006-multimodal-results.md` | status set by the maintainer; don't edit otherwise |

Start `R/class_multimodal_model.R` with `#' @include class_result_model.R`
followed by `NULL`, so roxygen collates it after the file that defines
`other_parameters()` and the other reused generics.
`R/class_full_benchmark.R` already uses `@include`, so `make docs`
rewrites the Collate field. Check the result.

## `multimodal_model` (`R/class_multimodal_model.R`)

### Class

```r
setClass("multimodal_model",
  slots = c(
    model_id = "character",
    method = "character",
    modalities = "character",
    signature_map = "data.frame",
    other_parameters = "SimpleList",
    sample_parameters = "SimpleList",
    credible_intervals = "SimpleList",
    diagnostics = "SimpleList",
    fit_settings = "list"
  ),
  prototype = list(
    model_id = character(0), method = character(0),
    modalities = character(0),
    signature_map = .empty_signature_map(),
    other_parameters = S4Vectors::SimpleList(),
    sample_parameters = S4Vectors::SimpleList(),
    credible_intervals = S4Vectors::SimpleList(),
    diagnostics = S4Vectors::SimpleList(),
    fit_settings = list()
  )
)
```

`.empty_signature_map()` returns
`data.frame(label = character(0), modality = character(0), signature =
character(0), stringsAsFactors = FALSE)`. Define it above `setClass()`.

Roxygen: `@exportClass multimodal_model`, one `@slot` per slot, and a
`@details` section stating the conventions below. The Rd topic is
`multimodal_model-class`.

### Conventions (documented, not enforced except where listed under validity)

- **`signature_map`**: one row per (label, modality) pair that has a
  signature. `label` identifies a signature (MOTIVE) or process (MOTET)
  across the joint parameters; `signature` is the column name in that
  modality's `result_model`.

  | Model | label | modality | signature |
  |---|---|---|---|
  | MOTIVE | `SBS96:Signature1` | SBS96 | Signature1 |
  | MOTIVE | `DBS78:Signature1` | DBS78 | Signature1 |
  | MOTET | `MP3` | SBS96 | MP3 |
  | MOTET | `MP3` | DBS78 | MP3 |

  MOTET's `MP3` with no IND83 component has no IND83 row.
- **Joint parameters indexed by signature** use the map's labels as names
  or dimnames.
- **`sample_parameters` entries** are matrices with samples as columns.
- **`credible_intervals[[name]]`** is `list(lower, upper, probs)`.
  `lower` and `upper` have the shape and dimnames of the estimate, and
  `probs` gives their probabilities, e.g. `c(0.025, 0.975)`. The same
  structure is documented for a `result_model`'s `credible_intervals`,
  keyed `"signatures"` and `"exposures"`. It is not enforced there:
  existing tests store other values in that slot.
- **`diagnostics`**: for Bayesian fits, `per_chain` (data.frame, one row
  per chain) and `per_parameter` (data.frame, one row per parameter).
  Empty when not computed.
- **`fit_settings`**: at least `engine` (e.g. `"stan"`), `algorithm`
  (e.g. `"nuts"`), `seed`, and `versions` (named character of package and
  engine versions). Fitting functions add model-specific entries.

### Validity (`.valid_multimodal_model()`, `setValidity()`)

Collect every error, as `.valid_result_collection()` does, and return
`TRUE` or the character vector. Messages, used as `regexp` in tests:

| # | Rule | Message |
|---|---|---|
| V1 | `model_id`: length 1, not `NA`, not `""` | `'model_id' must be a single non-empty string.` |
| V2 | `method`: same | `'method' must be a single non-empty string.` |
| V3 | `modalities`: length ≥ 1, unique, no `NA` or `""` | `'modalities' must be one or more unique, non-empty strings.` |
| V4 | map columns exactly `label`, `modality`, `signature` (any order), all character, no `NA` or `""` | `'signature_map' must have the character columns 'label', 'modality' and 'signature', with no missing or empty values.` |
| V5 | every map `modality` is in `modalities` | `'signature_map' has modalities that are not in 'modalities': <list>.` |
| V6 | every element of `modalities` has ≥ 1 map row | `Every modality needs at least one row in 'signature_map'; none for: <list>.` |
| V7 | no duplicate (`modality`, `signature`) | `'signature_map' lists a signature more than once in a modality: <modality>/<signature>, ...` |
| V8 | no duplicate (`label`, `modality`) | `'signature_map' lists a label more than once in a modality: <label>/<modality>, ...` |
| V9 | `other_parameters` names: all present, non-empty, unique (an empty list is fine) | `Every entry of 'other_parameters' must have a unique, non-empty name.` |
| V10 | same for `sample_parameters` | `Every entry of 'sample_parameters' must have a unique, non-empty name.` |
| V11 | no name in both lists | `These names are in both 'other_parameters' and 'sample_parameters': <list>.` |
| V12 | each `sample_parameters` entry is a matrix with column names that are unique and not `NA` or `""` | `Every entry of 'sample_parameters' must be a matrix with unique sample names as column names.` |
| V13 | all `sample_parameters` entries have identical column names (same order) | `All entries of 'sample_parameters' must have the same column names in the same order.` |
| V14 | `credible_intervals` names ⊆ names of the two parameter lists | `'credible_intervals' has entries for parameters that don't exist: <list>.` |
| V15 | each interval is a list with `lower`, `upper`, `probs`; `lower` and `upper` have the parameter's shape (`identical(dim())` and equal `length()`); `probs` is numeric, length 2, increasing, in [0, 1] | `Credible interval '<name>' must be a list of 'lower' and 'upper', each shaped like the parameter, and 'probs', two increasing probabilities between 0 and 1.` |
| V16 | `diagnostics` entries all named (or the list empty) | `Every entry of 'diagnostics' must be named.` |
| V17 | `fit_settings` entries all named (or the list empty) | `Every entry of 'fit_settings' must be named.` |

Run V5 to V8 only when V4 passes, and V13 only when V12 passes, so one
problem doesn't produce a cascade of errors. List at most five items in
`<list>`, followed by `, ...` when there are more, as `.valid_musica()`
does with `utils::head(x, 5)`.

### Internal helpers (same file)

- `.collection_multimodal(collection)`: returns `collection@multimodal`,
  or `S4Vectors::SimpleList()` when the slot is missing
  (`methods::.hasSlot()`), as it is in objects saved before 2.7.38. Every
  read of the slot goes through this helper.
- `.joint_model_of(collection, modality, model_id)`: returns `model_id`
  when a joint model of that ID exists in the collection and includes
  `modality`, otherwise `NULL`.
- `.multimodal_link_errors(collection, result_name)`: a character vector,
  empty when there are no problems. For each entry `id` of
  `.collection_multimodal(collection)`, the prefix
  `Multimodal model '<id>' (result '<result_name>'): ` followed by:

  | # | Rule | Message after the prefix |
  |---|---|---|
  | L1 | the entry is a `multimodal_model` | `must be a multimodal_model.` |
  | L2 | its `model_id` equals the entry name | `its model_id is '<x>', not its name.` |
  | L3 | each of its modalities has a `result_model` named `id` in `collection@modality` | `has no model in modality '<m>'.` |
  | L4 | for each modality, the map's `signature` values (rows of that modality) equal, as a set, the column names of that `result_model`'s signatures | `the signatures of modality '<m>' don't match its signature_map (missing from the model: <a>; not in the map: <b>).` |
  | L5 | the exposures of all its `result_model`s have identical column names (same order) | `the exposures of its modalities must have the same samples in the same order.` |
  | L6 | when `sample_parameters` is not empty, its column names equal those exposure column names (same order) | `the columns of 'sample_parameters' must be the samples of its exposures, in the same order.` |

  Skip L2 to L6 for an entry that fails L1, and L4 to L6 when L3 fails.
- `.rename_map_signatures(joint, modality, old, new)`: returns `joint`
  with the map's `signature` values of rows of `modality` replaced,
  `new[match(signature, old)]`. Labels don't change.
- `.parameter_entry(params, name, slot_name, model_id)`: used by the
  `name =` accessors. `NULL` name returns `params`. A name in
  `names(params)` returns that entry. Otherwise it stops with:
  `'<name>' is not in <slot_name> of model '<model_id>'. Available: <names, or "none">.`

### Generics and methods

Follow the existing style in `R/class_result_model.R`: `setGeneric(name
= ..., def = function(x, ...) standardGeneric(...))`, one `@rdname` per
generic, and `@export` on each new generic.

| Function | Generic | Method signature(s) | Returns |
|---|---|---|---|
| `get_multimodal` | new | `musica`: `function(x, result, model_id)`; `result_collection`: `function(x, model_id)` | the `multimodal_model` |
| `model_id` | existing | `multimodal_model`: `function(x)` | `x@model_id` |
| `modality` | existing | `multimodal_model`: `function(x)` | `x@modalities` |
| `num_signatures` | existing | `multimodal_model`: `function(x)` | named integer per modality, counted from the map, in `x@modalities` order |
| `other_parameters` | existing | `multimodal_model`: `function(x, name = NULL)` | `.parameter_entry(x@other_parameters, name, "other_parameters", x@model_id)` |
| `credible_intervals` | existing | `multimodal_model`: `function(x, name = NULL)` | as above, for `credible_intervals` |
| `sample_parameters` | new | `multimodal_model`: `function(x, name = NULL)` | as above, for `sample_parameters` |
| `signature_map` | new | `multimodal_model`: `function(x)` | `x@signature_map` |
| `diagnostics` | new | `multimodal_model`: `function(x)` | `x@diagnostics` |
| `fit_settings` | new | `multimodal_model`: `function(x)` | `x@fit_settings` |

`get_multimodal()`:
- The `musica` method calls `.update_musica(x)`, then stops if `result`
  isn't one string naming a result, with the message used by
  `.update_collection()` (`R/class_result_model.R:92`): `The result '<r>'
  was not found in the result list.` It then calls the
  `result_collection` method.
- The `result_collection` method stops when `model_id` isn't one string
  naming an entry of `.collection_multimodal(x)`: `The multimodal model
  '<id>' was not found. Multimodal models in this result: <names, or
  "none">.`

Document the new methods of the reused generics in their existing Rd
pages (`@rdname other_parameters` and so on), adding the `name` argument
to `other_parameters` and `credible_intervals`. Each new generic gets an
`@examples` block built from a joint model stored with
`add_multimodal_result()` (see below), so the examples run.

### `show()`

`setMethod("show", "multimodal_model", ...)` using `cat()`, as
`count_table`'s `show()` does (`R/class_count_table.R:40`). Output:

```
multimodal_model 'motive_10_5_5' (method: motive)
Modalities: SBS96 (10), DBS78 (5), IND83 (5)
other_parameters: correlation, mu, sigma
sample_parameters: none
credible_intervals: correlation
diagnostics: per_chain, per_parameter
```

## `result_collection` (`R/class_result_collection.R`)

- Add the slot `multimodal = "SimpleList"` to `setClass()`, prototype
  `SimpleList()`, and an `@slot multimodal` roxygen line: "joint models
  fitted on several modalities, keyed by model ID; see
  \linkS4class{multimodal_model}".
- `.valid_result_collection()`: append
  `.multimodal_link_errors(object, "<this result>")`. The collection
  doesn't know its own name, so pass `"this result"` as `result_name`.
- `.store_model()` (line 278): before writing, if
  `.joint_model_of(collection, modality, model_id)` is not `NULL`, stop:
  `Model '<id>' in modality '<m>' of result '<r>' is part of the
  multimodal model '<id>'. Replace the whole multimodal model instead,
  for example with add_multimodal_result(overwrite = TRUE).`
  This reaches `discover_signatures()` (`R/discovery_prediction.R:335`),
  `predict_exposure()` (`:451`) and `add_result()`
  (`R/load_data.R:1758`) with `overwrite = TRUE`. With `overwrite =
  FALSE`, `.check_model_id()` already stops first.
- Factor the "create the collection and the modality list when missing"
  lines of `.store_model()` into `.ensure_collection(musica, result_name,
  modality)`, and use it in both `.store_model()` and
  `.store_multimodal()`.
- New `.store_multimodal(musica, result_name, joint, models,
  overwrite)`. `models` is a list of `result_model`s named by modality.
  Steps:
  1. `musica <- .update_musica(musica)`; `methods::validObject(joint)`.
  2. Stop unless `identical(names(models), modality(joint))`:
     `The models must be named by the modalities of the multimodal model,
     in the same order: <modalities>.` Stop unless every model is a
     `result_model` whose `model_id` is `model_id(joint)`: `Every model
     must be a result_model with model_id '<id>'.`
  3. Find conflicts: `id` among the collection's joint models, and `id`
     in `@modality[[m]]` for each `m` of the joint model. With `overwrite
     = FALSE` and any conflict, stop: `A model named '<id>' already
     exists in result '<r>' (<where: "multimodal model" and/or
     "modality SBS96", ...>). Use another 'model_id', or 'overwrite =
     TRUE' to replace it.`
  4. With `overwrite = TRUE`: if a joint model `id` exists, remove it and
     remove `id` from every one of *its* modalities. Its modalities may
     differ from the new ones. Then plain models named `id` in the new
     modalities are replaced by the writes below.
  5. Write each `models[[m]]` to `@modality[[m]][[id]]` and the joint
     model to `@multimodal[[id]]`, directly with `@`, without calling
     `.store_model()`. Then return `.validate_musica(musica)`. The
     function works on a copy, so an error leaves the caller's object
     unchanged.

## `musica` (`R/class_musica.R`)

- **`.update_musica()`** (line ~1196): also, for each result whose
  collection lacks the slot (`!methods::.hasSlot(collection,
  "multimodal")`), set it with `methods::slot(collection, "multimodal",
  check = FALSE) <- S4Vectors::SimpleList()` and store the collection
  back. Update the comment to mention 2.7.38 and ADR 0006.
  `updateObject()` for musica already calls `.validate_musica()`, which
  calls `.update_musica()`, so it picks this up with no change.
- **`.valid_musica()`** (line ~43): in the loop over results, append
  `.multimodal_link_errors(collection, result_name)`. The existing
  exposure check already ensures that exposure columns are samples of the
  object, so L5 and L6 cover `sample_parameters`.
- **`.subset_result_list()`** (line ~209): with `keep <- samples[samples
  %in% colnames(m)]` for a matrix `m`:
  - for each joint model in `.collection_multimodal(collection)`, subset
    the columns of every `sample_parameters` entry, and of `lower` and
    `upper` of every `credible_intervals` entry whose name is in
    `sample_parameters`, with `drop = FALSE`;
  - for each `result_model`, if `credible_intervals` has an `exposures`
    entry that is a list whose `lower` and `upper` are matrices with
    column names, subset their columns the same way.

  Write the subset joint models back with `@`, as the function already
  does for models. If the collection lacks the slot, skip the joint part.
- **`name_signatures()`** (line ~604): capture `old <-
  colnames(signatures(result))` before renaming. After the two existing
  setter calls, if `.joint_model_of(get_result_list_entry(musica,
  result_name), modality, model_id)` is not `NULL`, replace the joint
  model with `.rename_map_signatures(joint, modality, old, name_vector)`,
  then call `musica <- .validate_musica(musica)` before the existing
  in-place update. Keep the existing in-place behaviour (#205). The
  `signatures<-` and `exposures<-` methods for musica don't validate, so
  the intermediate state never fails.
- `combine_musica()` drops every result, so it drops joint models too.
  No change. Its existing message test still covers it.

**Side effect, intended:** the musica-level setters that validate the
collection (`num_signatures<-`, `other_parameters<-`,
`credible_intervals<-`, `model_id<-`, `modality<-`, through
`.update_model()`) now fail when they break a joint model's links, for
example `model_id<-` on one of its modalities. Write no code for this;
test it once (see Tests).

## `add_multimodal_result()` (`R/load_data.R`, after `add_result()`)

```r
add_multimodal_result <- function(musica, result_name, model_id, method,
                                  signatures, exposures,
                                  signature_map = NULL,
                                  other_parameters = S4Vectors::SimpleList(),
                                  sample_parameters = S4Vectors::SimpleList(),
                                  credible_intervals = S4Vectors::SimpleList(),
                                  diagnostics = S4Vectors::SimpleList(),
                                  fit_settings = list(),
                                  overwrite = FALSE)
```

Returns the updated musica object, with no in-place assignment. Steps,
with these error messages:

1. `musica` must be a musica object: `'musica' must be a musica object.`
   `result_name`, `model_id` and `method` must each be a single non-empty
   string: `'<arg>' must be a single non-empty string.` `overwrite` must
   be `TRUE` or `FALSE`: `'overwrite' must be TRUE or FALSE.`
2. `signatures` and `exposures` must be lists with unique, non-empty
   names, and identical names (same order): `'signatures' and
   'exposures' must be lists named by modality, with the same names in
   the same order.` The names are the modalities, in this order.
3. Each signatures entry: `as.matrix()`, with non-empty column names.
   Each exposures entry: `as.matrix()`, rownames equal to that modality's
   signature column names: `The exposures of modality '<m>' must have the
   signature names of its signatures as row names.` Its column names must
   be sample names of `musica`: `The exposures of modality '<m>' have
   columns that are not samples: <list>.` Reorder the columns to
   `sample_names()` order, as `add_result()` does. All modalities must
   end up with the same columns: `The exposures of every modality must
   have the same samples.`
4. Reorder the columns of each `sample_parameters` entry the same way,
   and the `lower` and `upper` of their `credible_intervals` entries.
   Unknown samples stop with: `'sample_parameters' entry '<name>' has
   columns that are not samples: <list>.`
5. `signature_map = NULL` builds one row per signature: `label =
   paste0(modality, ":", signature)`. A given map must be a data.frame;
   validity checks the rest.
6. Build one `result_model` per modality, as `add_result()` does
   (`signatures`, `exposures`, `num_signatures = ncol(signatures)`,
   `model_id`, `modality`). Build the `multimodal_model` with
   `methods::new()`, which runs its validity. Call `.store_multimodal()`.

Roxygen: title "Add a multimodal model to a musica object"; describe
what is per-modality and what is joint; `@param` for every argument with
its default; `@return`; `@seealso` `\linkS4class{multimodal_model}`,
`\link{get_multimodal}`, `\link{add_result}`; `@export`. The example is
for R novices (standards: one step per line, a comment per step):

```r
data(res)
# Signatures and exposures of an SBS96 model, as one modality
sbs_signatures <- signatures(res, "result", "SBS96", "res")
sbs_exposures <- exposures(res, "result", "SBS96", "res")
# A made-up second modality with two signatures over four motifs
toy_signatures <- matrix(c(0.7, 0.1, 0.1, 0.1, 0.1, 0.2, 0.3, 0.4),
  nrow = 4, dimnames = list(paste0("motif", 1:4), c("Sig1", "Sig2"))
)
toy_exposures <- matrix(10, nrow = 2, ncol = ncol(sbs_exposures),
  dimnames = list(c("Sig1", "Sig2"), colnames(sbs_exposures))
)
# Store both modalities as one joint model
res <- add_multimodal_result(res,
  result_name = "result", model_id = "joint_example", method = "example",
  signatures = list(SBS96 = sbs_signatures, TOY = toy_signatures),
  exposures = list(SBS96 = sbs_exposures, TOY = toy_exposures)
)
get_multimodal(res, "result", "joint_example")
```

Check that `res`'s exposures have exactly the sample names of `res`. If
not, use `musica_annot`, the object that `add_result()`'s example uses.

## Tests

### Fixtures (`tests/testthat/helper-multimodal.R`, new)

testthat loads helper files before the tests. The fixtures use the
bundled `musica` object (12 samples, one SBS96 table). Only SBS96 is a
real modality; `TOYA` and `TOYB` are made-up modalities with a few motifs,
which storage allows because no check ties a model's modality to a count
table. Use `withr::with_seed()` for random values.

```r
# Columns sum to 1
.toy_signatures <- function(motifs, signatures) {
  values <- matrix(stats::runif(length(motifs) * length(signatures)),
    nrow = length(motifs), dimnames = list(motifs, signatures)
  )
  sweep(values, 2, colSums(values), "/")
}

.toy_exposures <- function(signatures, samples) {
  matrix(stats::rpois(length(signatures) * length(samples), 20) + 1,
    nrow = length(signatures), dimnames = list(signatures, samples)
  )
}

# MOTIVE-like: SBS96 (3 signatures) and TOYA (2), correlated
.toy_motive <- function(musica, model_id = "motive_toy") {
  withr::with_seed(1, {
    samples <- sample_names(musica)
    sbs_motifs <- rownames(signatures(res, "result", "SBS96", "res"))
    sbs <- paste0("Signature", 1:3)
    toya <- paste0("Signature", 1:2)
    labels <- c(paste0("SBS96:", sbs), paste0("TOYA:", toya))
    correlation <- diag(5)
    dimnames(correlation) <- list(labels, labels)
    correlation[1, 4] <- correlation[4, 1] <- 0.6
    add_multimodal_result(musica, "result", model_id, method = "motive",
      signatures = list(
        SBS96 = .toy_signatures(sbs_motifs, sbs),
        TOYA = .toy_signatures(paste0("a", 1:5), toya)
      ),
      exposures = list(
        SBS96 = .toy_exposures(sbs, samples),
        TOYA = .toy_exposures(toya, samples)
      ),
      other_parameters = S4Vectors::SimpleList(
        correlation = correlation,
        mu = stats::setNames(stats::runif(5, 5, 20), labels),
        sigma = stats::setNames(stats::runif(5), labels)
      ),
      credible_intervals = S4Vectors::SimpleList(correlation = list(
        lower = correlation - 0.1, upper = pmin(correlation + 0.1, 1),
        probs = c(0.025, 0.975)
      )),
      diagnostics = S4Vectors::SimpleList(per_chain = data.frame(
        chain = 1:2, mean_lp = c(-100, -101), kept = c(TRUE, FALSE)
      )),
      fit_settings = list(engine = "stan", algorithm = "nuts", seed = 1,
        versions = c(musicatk = "2.7.38"))
    )
  })
}
```

`.toy_motet(musica, model_id = "motet_toy")`: modalities SBS96, TOYA,
TOYB; processes `MP1`–`MP3`; `MP3` has no TOYB component (TOYB's
signatures and exposures have only `MP1`, `MP2`). It passes an explicit
`signature_map` (label = signature name = `MPk`, one row per modality the
MP is in, so 8 rows), and:
- `sample_parameters = SimpleList(activity = <3 × 12, rows MP1–MP3>,
  coverage = <1 × 12, row "coverage">)`;
- `credible_intervals` for `activity`;
- `other_parameters = SimpleList(epsilon = <3 × 3, rows MP1–MP3, columns
  the modalities, 0 at MP3/TOYB, rows sum to 1>, correlation = <3 × 3>)`.

The helpers are self-contained: `.toy_motive()` and `.toy_motet()`
start with `utils::data("res", package = "musicatk", envir =
environment())` to get the SBS96 motif names. `res` and `musica` have
the same 12 samples, in the same order.

### Tests (`tests/testthat/test-class-multimodal-model.R`, new)

Start the file with `library(musicatk)`, as the other test files do.
Internal functions are called as `musicatk:::.name()`, as in
`test-tables.R`. Each test must first fail on its assertion, not on a
missing function: add stubs (e.g. a generic that returns `NULL`) first
where needed, watch the test fail, then implement.

1. **Storing and accessors (MOTIVE).**
   - `get_multimodal()` returns a `multimodal_model`.
   - `model_id()` and `modality()` give `"motive_toy"` and
     `c("SBS96", "TOYA")`; `num_signatures()` gives
     `c(SBS96 = 3L, TOYA = 2L)`.
   - `other_parameters(x, "correlation")` equals the input;
     `other_parameters(x)` has names `correlation`, `mu`, `sigma`;
     `credible_intervals(x, "correlation")$probs` is
     `c(0.025, 0.975)`; `diagnostics(x)$per_chain` and
     `fit_settings(x)$engine` round-trip.
   - The default `signature_map()` has 5 rows with labels such as
     `"TOYA:Signature2"`.
   - `get_model(m, "result", "TOYA", "motive_toy")` is a `result_model`
     with the given signatures.
2. **MOTET-like.** `num_signatures()` gives
   `c(SBS96 = 3L, TOYA = 3L, TOYB = 2L)`; `sample_parameters(x,
   "activity")` has the 12 sample names as columns, in `sample_names()`
   order, even when the fixture passes them shuffled.
3. **Unknown names.** `other_parameters(x, "nope")` and
   `sample_parameters(x, "nope")` stop with `regexp = "is not in"`.
   `get_multimodal()` with an unknown ID stops with `regexp = "was not
   found"`, and with an unknown result stops with `regexp = "result list"`.
4. **Downstream.** `plot_signatures(m, "motive_toy", modality = "SBS96")`
   and `plot_exposures(m, "motive_toy", modality = "SBS96")` return
   ggplot objects (`expect_s3_class(p, "ggplot")`).
5. **Class validity.** One `expect_error(methods::new(...), regexp =)`
   per rule V1–V17, each from a valid base object with one thing broken.
   Build the base with a small helper inside the test file.
6. **Link validity.** Starting from the stored MOTIVE fixture:
   - removing the TOYA `result_model` (by editing the collection in the
     test and calling `methods::validObject()` on it) fails L3;
   - a map signature missing from the model, and a model signature
     missing from the map, fail L4;
   - mismatched exposure columns fail L5;
   - `sample_parameters` columns that differ from the exposures fail L6.
     Use the MOTET fixture.

   Also check `methods::validObject(m)` on the musica object for one of
   these, to confirm the `.valid_musica()` call.
7. **Overwriting.**
   - A second `.toy_motive()` with the same ID stops, `regexp = "already
     exists"`; with `overwrite = TRUE` it succeeds. Add that argument to
     the fixture helpers, passed through.
   - Storing a MOTET-like model as `"motive_toy"` with `overwrite = TRUE`
     replaces the MOTIVE model, and the old modalities the new one lacks
     no longer hold `"motive_toy"`.
   - Replacing a plain (non-joint) model of the same ID with `overwrite =
     TRUE` works.
8. **`.store_model()` refusal.** `add_result(..., modality = "SBS96",
   model_id = "motive_toy", overwrite = TRUE, make_copy = TRUE)` stops
   with `regexp = "part of the multimodal model"`. `model_id(m, "result",
   "TOYA", "motive_toy") <- "x"` stops (setter side effect).
9. **Subsetting.** `subset_musica_by_annotation()` on the MOTET fixture
   (the bundled object has only the `Samples` column, so first add one,
   e.g. `samp_annot(m, "group") <- rep(c("a", "b"), 6)`) keeps `activity`, `coverage`, their intervals and each
   modality's exposures with the kept samples, in order, and the object
   stays valid. `subset_musica_by_counts(m, "SBS96", 300)` likewise (the
   bundled SBS96 totals range from 182 to 453, so this drops some). A `result_model` with an `exposures` interval
   (set with `credible_intervals<-`) is subset too.
10. **`name_signatures()`.** Renaming TOYA's signatures of
    `"motive_toy"` updates the map's `signature` column for TOYA, keeps
    the labels, and leaves the object valid. Renaming SBS96 in the MOTET
    fixture keeps both MOTET maps consistent.
11. **Old objects.** Remove the slot from a collection
    (`attr(collection, "multimodal") <- NULL`) and put it back with
    `result_list<-`. Then `get_multimodal()` stops with `regexp = "was
    not found"`, `updateObject()` restores the slot, and
    `add_multimodal_result()` works on the old object.
12. **`show()`.** `expect_output(show(x), "multimodal_model 'motive_toy'
    \\(method: motive\\)")` and `expect_output(show(x),
    "TOYA \\(2\\)")`.
13. **`add_multimodal_result()` input errors.** One `expect_error(...,
    regexp =)` per message in its steps 1–4.

## Docs, NEWS, version, pkgdown

- `make docs`. Roxygen 8.1.0 is in use: keep each `@importFrom` on one
  line, and revert roxygen version churn in NAMESPACE or DESCRIPTION
  (such as `Config/roxygen2/version` changing to 7.3.2 or 8.1.1). Check
  that Collate has `class_multimodal_model.R` after
  `class_result_model.R`.
- `_pkgdown.yml`: a new reference section after "Accessing result data
  in musica objects":

  ```yaml
  - title: Multimodal models
    desc: Models fitted jointly on several modalities, such as SBS, DBS and indels
    contents:
    - '`multimodal_model-class`'
    - '`add_multimodal_result`'
    - '`get_multimodal`'
    - '`sample_parameters`'
    - '`signature_map`'
    - '`diagnostics`'
    - '`fit_settings`'
  ```

  Then `make site-check`.
- `NEWS.md`: a new top heading `# musicatk 2.7.38 (<date>)`, in the
  file's existing style. Suggested text:
  - New class `multimodal_model` and function `add_multimodal_result()`
    to store models fitted jointly on several modalities, such as SBS,
    DBS and indels, for the upcoming MOTIVE model (#309, ADR 0006).
    Each modality's signatures and exposures are an ordinary model under
    the same model ID, so plotting, COSMIC comparison, clustering, UMAP
    and differential analysis work on each modality as before. The joint
    parameters, such as correlations between signatures of different
    modalities, are read with `get_multimodal()`, `other_parameters()`,
    `sample_parameters()`, `credible_intervals()`, `signature_map()`,
    `diagnostics()` and `fit_settings()`.
  - Replacing one modality of a multimodal model on its own, with
    `discover_signatures()`, `predict_exposure()` or `add_result()` and
    `overwrite = TRUE`, stops; replace the whole multimodal model.
  - `name_signatures()` on a modality of a multimodal model keeps the
    joint model's signature map in step. Subsetting samples also subsets
    the joint model's per-sample parameters.
  - Objects saved with earlier versions work unchanged; `updateObject()`
    adds the new slot.
- `DESCRIPTION`: `Version: 2.7.38`.
- No vignette or article change. The MOTIVE pkgdown article comes with
  `motive()`.

## Workflow and checks

1. Branch `feature/multimodal-classes` already exists. Don't create
   another.
2. While developing: `make test-one FILTER=class-multimodal-model`.
   `test-discovery-prediction.R` takes about 10 minutes, so run it only
   at the end with the full suite.
3. Commit in small steps that say what and why: class and validity;
   collection and storage; musica changes; `add_multimodal_result()`;
   docs and NEWS.
4. Before hand-off: `make test` (whole suite), `make coverage` (must not
   drop), `make lint` (new and changed code clean).
5. Before a PR: `make check-full` and `make bioccheck`. Triage NOTEs.
6. Review: give a fresh subagent this spec and the diff, then run
   `/code-review` on the branch. Fix findings or say why one doesn't
   apply.
7. Hand-off as in the standards: no push, no PR, until the maintainer
   says so. The PR says `Fixes #309` and "Part of #206".

## Done when

- [ ] `multimodal_model` with validity V1–V17, accessors and `show()`
- [ ] `result_collection@multimodal`, link checks L1–L6 called from both
      validity functions, `.store_model()` refusal, `.store_multimodal()`
- [ ] `.update_musica()`, `.subset_result_list()` and `name_signatures()`
      updated
- [ ] `add_multimodal_result()` exported, documented, with a runnable
      example
- [ ] Tests 1–13 pass; the whole suite passes; coverage doesn't drop
- [ ] `make docs`, `make site-check`, `make lint`, `make check-full` and
      `make bioccheck` clean (NOTEs triaged)
- [ ] NEWS 2.7.38, version bumped, `_pkgdown.yml` updated

## Out of scope (the next spec, for `motive()`)

- `motive(musica, modality, num_signatures, algorithm = c("nuts", "advi",
  "map"), result_name, model_id, chains = 4, iter_warmup = 1000,
  iter_sampling = 1000, cores = 1, seed = 1, priors = motive_priors(),
  chain_selection = c("best", "pool"), overwrite, verbose)`, returning
  the musica object.
- `inst/stan/motive.stan`: 1 to 3 modalities in fixed blocks (unused
  blocks have size 0), vectorized Poisson likelihood, non-centered
  exposures. Checked against the research model's log density on
  simulated data. Compiled through rstantools, with a Stan dependency ADR.
  The research package build measured 18 s and 2.6 GB to compile
  locally; Bioconductor install adds about 2–3 minutes.
- Chain selection: `"best"` by default (split R-hat filter within each
  chain; then a Borda count of mean `lp__` and approximate marginal
  likelihood, as in the research code), `"pool"` as an option (align
  chains to the best chain, pool the ones that agree, compute
  cross-chain R-hat).
- Label alignment within chains with one-to-one matching. The research
  code's `apply(cs, 1, which.max)` can map two signatures to one
  reference. Being reworked in another session.
- Priors: an inverse-Gamma prior on `mu`, tuned as an inverse-Gamma (the
  research code fitted a Gamma and used its shape and rate as an
  inverse-Gamma's shape and scale). Open question for the authors: `mu`
  is tuned from per-motif counts, but it is a signature's mean exposure,
  on a larger scale.
- MOTET's fitting function, including the threshold on `epsilon` for
  leaving an MP out of a modality.
- `plot_correlation()` (any joint model with a `correlation` parameter)
  and `plot_diagnostics()`.
- A pkgdown article for MOTIVE, outside the Bioconductor vignette.
- Shiny support.
