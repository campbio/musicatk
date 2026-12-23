# 0006. Store multimodal signature models as a joint object linked to per-modality results

- **Status:** Accepted; extended by [ADR-0008](0008-posterior-draws-in-multimodal-model.md)
- **Date:** 2026-12-21
- **Deciders:** Joshua D. Campbell (maintainer), 2026-12-21 (#309)

## Context

musicatk stores results as `result_name → modality → model_id`, one
`result_model` per modality. Two Bayesian models from the group fit
several count tables (modalities) at once:

- **MOTIVE** estimates signatures per modality, with exposures correlated
  across all signatures of all modalities.
- **MOTET** estimates mutational processes. Each one has one activity per
  sample and a component signature in some or all modalities.

Both have parameters that belong to no single modality: a correlation
matrix, per-signature exposure parameters, MOTET's per-sample activity
and modality split. musicatk has nowhere to keep them.
`result_collection`'s `parameter` and `hyperparameter` slots are per
`result_name`, and `result_model`'s `other_parameters`,
`credible_intervals` and `metrics` are untyped and have never been
filled (#206).

The MOTIVE paper needs these models to be usable with the existing
downstream functions, which find a model by `(result_name, modality,
model_id)` and often read `@modality` directly. More multimodal models
are expected, and inference may move away from Stan, so the design
shouldn't need a class change for each new model.

## Decision

We will add one concrete S4 class, `multimodal_model`, and a
`multimodal` slot on `result_collection` keyed by `model_id`.

- Each modality's signatures and exposures stay an ordinary
  `result_model` in `@modality`, under the joint model's `model_id`,
  and holds only the signatures present in that modality.
- The `multimodal_model` holds only what is joint: `model_id`, `method`,
  `modalities`, a `signature_map` (label, modality, signature),
  `other_parameters` and `sample_parameters` (`SimpleList`s of
  model-specific parameters, the latter with samples as columns),
  `credible_intervals`, `diagnostics` and `fit_settings`.
- Joint parameters are indexed by the map's stable labels, so renaming
  signatures changes only the map.
- Validity on `result_collection` requires each joint model's
  per-modality models to exist and to match its map and samples.
  Storing goes through one helper that writes all parts together, and
  replacing one modality's part on its own is refused.
- `credible_intervals` entries, in both classes, are
  `list(lower, upper, probs)` with `lower` and `upper` shaped like the
  estimate.
- Old objects get the new slot from `.update_musica()`, as for
  `genome_build` in ADR 0005.

## Consequences

- Every existing function works on each modality of a joint model
  without change.
- A new joint model needs only a fitting function that fills the class;
  no class, storage or accessor change.
- Model-specific parameters aren't typed. A function that needs one,
  such as a correlation plot, checks that it is there and stops with a
  clear message if not. Validity checks only the structure shared by
  every model.
- The per-modality results and the joint object can only be changed
  together. `discover_signatures()`, `predict_exposure()` and
  `add_result()` with `overwrite = TRUE` stop on a modality of a joint
  model.
- Sample subsetting, `name_signatures()` and musica validity learn about
  joint models.
- Follow-ups: `motive()` and the Stan dependency (separate ADR); MOTET's
  fitting function; an `updateObject()` method (#209) can take over from
  `.update_musica()`.

## Alternatives considered

- **Joint parameters in each `result_model`'s untyped slots, copied per
  modality.** No class change, but the joint information is repeated in
  every modality, nothing keeps the copies in step, and the untyped slots
  stay untyped.
- **A subclass per model (`motive_model`, `motet_model`) with typed
  slots.** Safer typing, but every new model, or a change of inference
  method, would need a class change and an ADR.
- **The joint object as the only copy, holding its per-modality
  `result_model`s.** A single source of truth, but every function that
  reads `@modality` would have to look in a second place too, and missing
  one would be a silent bug.
- **One combined modality** (a single table of all motifs). Signatures
  would span modalities, which breaks signature plots and COSMIC
  comparison, and it can't express MOTET's components.
