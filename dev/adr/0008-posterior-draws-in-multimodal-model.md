# 0008. Keep optional posterior draws in multimodal_model

- **Status:** Accepted
- **Date:** 2026-12-23
- **Deciders:** Joshua D. Campbell (maintainer), 2026-12-23 (#312)

## Context

ADR 0006 stores a multimodal model as per-modality `result_model`s plus a
`multimodal_model` holding the joint parameters, their credible intervals,
diagnostics and fit settings. It has no place for posterior draws.

`motive()` (ADR 0007) samples a posterior. Point estimates and intervals
cover most uses, but the MOTIVE paper and some users need posterior
analyses: the probability that a correlation is positive, intervals for
derived quantities, posterior predictive checks. Those need draws.

Draws are large. At TCGA scale (about 500 samples, K = 10/5/5) the
aligned draws of signatures, exposures and joint parameters are about
100 MB for 1000 draws, and four times that pooled over four chains. The
raw Stan fit is larger still (about 700 MB for 4 chains × 1000 draws,
several GB with the research run's settings), and its labels aren't
aligned across chains. Draws stored in the object must also stay
consistent with sample subsetting and `name_signatures()`, which ADR 0006
taught to update joint models.

## Decision

We will add a `draws` slot (`SimpleList`) to `multimodal_model`, empty
unless the user asks for draws (`motive(keep_draws = TRUE)`).

- Fixed layout: `chain` (the kept chain of each draw), `joint` (arrays of
  joint parameters with the draw as first dimension, indexed by the
  signature map's labels) and `modality` (per modality, `signatures`
  [draw, motif, signature] and `exposures` [draw, signature, sample]).
  Plain arrays with dimnames, chains merged, already aligned.
- Validity checks the layout when the slot is not empty, and the link
  checks of ADR 0006 gain one: each modality's draws must match its
  `result_model`'s signatures and samples.
- Sample subsetting and `name_signatures()` update the draws.
- A new accessor, `posterior_draws()`; `add_multimodal_result()` gains a
  `draws` argument.
- The raw Stan fit is never stored in the object; `motive(save_fit =)`
  writes it to a file.
- Objects without the slot (saved under 2.7.38) read as having no draws,
  and `.update_musica()` adds it.

## Consequences

- Posterior analyses can work from the musica object alone, with labels
  already aligned and consistent with the per-modality results.
- Objects with draws are large; the default keeps them out, and the docs
  give the size.
- Validity, subsetting and renaming have one more thing to keep in step.
- The layout is shared by every joint model, so MOTET's fitting function
  can fill it without a class change.
- The object doesn't depend on rstan's classes, keeping ADR 0006's
  independence from the inference engine.

## Alternatives considered

- **Store the raw stanfit in the object.** Largest, labels not aligned,
  goes stale after subsetting or renaming, and ties the class to rstan.
- **Thinned draws in `other_parameters`.** No class change, but nothing
  would keep them in step with samples and signature names, and they
  would be indistinguishable from point estimates.
- **No draws in the object; only `save_fit`.** Enough for archiving, but
  every posterior analysis would have to redo the alignment and label
  mapping from the raw fit.
- **`posterior::draws_array` objects.** Their single variable dimension
  would flatten motif, signature and sample into names, which makes
  subsetting and renaming string manipulation.
