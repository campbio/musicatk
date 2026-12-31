# Spec: calibrate the pruning rule of `motet()`, and keep what it drops

- **Status:** approved 2026-12-30. Revised that day after measuring a first
  draft of this spec on real fits and finding it unsafe for small
  modalities (see "What changed in this revision"), and again after an
  external review of the implemented spec (see "Changes after review").
- **Issue:** none yet.
- **ADRs:** none new, deliberately. Everything new is stored in the
  `diagnostics` slot, which the class validates only as "every entry must
  be named", so no class change and no ADR are needed. The rejected
  alternative, a new slot, would have needed one (precedent: ADR 0008 for
  `draws`).
- **Needs:** nothing. `devel` is at 2.7.44.
- **Branch:** `fix/motet-pruning`, from `campbio/devel`.
- **Version:** 2.7.44 → 2.7.45. Devel only. A bug fix in behaviour (the
  current rule does not prune) plus one new exported function.
- **Results change:** yes, twice. A `motet()` fit repeated at the same seed
  stores fewer processes, and the surviving processes keep the numbers they
  had in the fit instead of being renumbered. NEWS says both.

Read `dev/plans/motet.md` first; this spec changes three parts of it: the
section "Pruning (`.motet_prune()`)", the renumbering described there, and
"What `motet()` stores".

## Background: the current rule never prunes

`motet()`'s documentation tells people to set `num_processes` generously
and let ARD and pruning remove what the data do not support. Measured on
real fits, that does not happen.

**The fits.** 100 TCGA lung samples curated from the cached cohort
(SBS96 95,920, DBS78 1,823 and IND83 3,227 mutations), fitted at
`num_processes` 6, 10 and 15 with the default priors, 4 chains and
`chain_selection = "pool"` (not the default, `"best"`). K=6 took 1013 s (4 of 4 chains kept, R-hat
1.011–1.022), K=10 1243 s (4 of 4, 1.013–1.032), K=15 1492 s (3 of 4,
1.021–1.053). A second cohort of 109 lung samples, built to span
31–3,487 mutations (112×, against 5.7× in the curated cohort), was fitted
at K=6 and K=15 to test the thresholds against burden.

**What the rule did.** It kept 6 of 6, 10 of 10 and 15 of 15 processes.
At K=15 it stored 43 of the 45 process–modality pairs. Sweeping
`min_contribution` up to 0.05 dropped no whole process.

**Why.** Both halves of the rule pass almost everything.
`min_contribution = 0.001` is far below any real share, and the peak half
needs a share of 0.1 in a **single** sample, which every process reaches
somewhere. The peak half is doing no filtering at all; it is a rescue
clause with nothing left to rescue.

**The fits that should have been pruned are visibly over-split.** At
K=15, 45 of the 105 DBS78 process pairs and 18 of the IND83 pairs have a
cosine similarity of at least 0.9 (at K=6: 1 and 0). Ten of the fifteen
SBS96 processes match the single flat `SBS40c`-like process of the K=6
fit (cosine 0.47–0.86) and six of them best-match COSMIC SBS3. One
process carries 55% of all activity and nine of the fifteen are never the
largest process in any sample. The K=6 fit, by contrast, is clean:
its processes match COSMIC SBS4 (0.97), SBS7b (0.95), SBS15 (0.96),
SBS26 (0.86), SBS2 and SBS40c.

**Signals that do not separate real processes from fragments**, each
tried and rejected:

- `mu` and its credible interval. ARD does not shrink here: the weakest
  K=15 process has `mu` 0.0053 with interval 0.0036–0.0077, bounded well
  away from zero. With the offset, `mu` is a share and the prior has
  median 1/K, so an unsupported process settles near 1/K rather than at 0.
- Redundancy between signatures weighted by `epsilon`. It flags the
  modality a process does not touch, not the fragments.
- Reproducibility across chains. K=15 scored *better* than K=6, because
  the DBS and IND signatures shared between fragments inflate it.
- Similarity to COSMIC. It does separate them, but it is circular in a
  function whose purpose is de novo discovery.

What does separate them is how much of a modality's data a process
accounts for, which is what the rule already measures and what the
thresholds fail to use.

## What changed in this revision

The first draft of this spec added a **process-level gate on each
process's share of a sample's total mutations across all modalities**,
applied before the existing per-modality rule. Measured afterwards, that
gate cannot see the small modalities and must not be used.

A sample's burden is about 95% SBS96 on exome data, so a share of the
total is very nearly a share of SBS96. A process that owns **100%** of a
modality reaches a mean total share of only **0.017 (DBS78)** and
**0.032 (IND83)** on the curated cohort, and 0.018 and 0.035 on the
burden cohort; no sample in either cohort has DBS78 or IND83 at 30% of
its burden. A DBS78-specific process therefore could not pass a gate of
0.03, nor be rescued, in **any** fit on data of this kind.

This is not hypothetical. In the K=15 curated fit, MP8 (`epsilon` DBS78
0.70) carries **81.6% of all DBS78 mutations**, peaking at 93% in one
sample, with a total share of 0.0207 — the gate dropped it. The stored
model was then left explaining this much of each modality's own
mutations:

```
curated K=6   keeps 6    SBS96 100%   DBS78 100%   IND83 100%
curated K=10  keeps 8    SBS96  95%   DBS78  99%   IND83  95%
curated K=15  keeps 7    SBS96  87%   DBS78   5%   IND83  73%
```

`exposures()` and `plot_exposures()` for DBS78 would be meaningless for
that model, since pruned mutations are not given to the others. The gate
is dropped from this spec.

## The rule

**The shape of the rule does not change.** It is applied per process and
modality, on the posterior mean exposures, exactly as now; only the
thresholds change and one condition is added. For modality m and process
k, with `exposure[k, n]` the posterior mean exposure of step 9 of
`dev/plans/motet.md`:

```
share[k, n]   = exposure[k, n] / sum_j exposure[j, n]     (0 if all are 0)
mean_share[k] = mean over n of share[k, n]
peak_samples[k] = number of n with share[k, n] >= peak_contribution
                  and exposure[k, n] >= min_count
```

- Keep k in m when `mean_share[k] >= min_contribution`, **or**
  `peak_samples[k] >= min_samples`. At the default `min_samples = 1` the
  second condition is exactly today's peak rule.
- A process kept in no modality is dropped from the model, as now.
- If no process passes in a modality, its largest `mean_share` process is
  kept there with the existing warning, as now.

The only new condition is `min_samples`, which lets the peak half demand
the share in several samples rather than one. It defaults to 1, so by
default the rule's shape is untouched and only the two thresholds move.

This keeps the decision on each modality's own scale, so a process that
matters to DBS78 is judged against DBS78. It also means there is no
second stage and no ordering question between a process-level gate and
the "a modality must not be empty" rescue: there is one rule, and the
rescue is the same rule's existing escape hatch.

### Defaults, and the evidence for them

| | now | proposed |
|---|---|---|
| `min_contribution` | 0.001 | **0.05** |
| `peak_contribution` | 0.1 | **0.3** |
| `min_samples` | — (effectively 1) | **1** |
| `min_count` | 10 | 10, unchanged |

`min_samples` defaults to 1, which is what the rule does today: one
sample reaching `peak_contribution` is enough. The developer chose that
default on 2026-12-30, so that a process confined to a single sample is
not missed — provided it has `min_count` mutations there, which in a
sparse modality it rarely does (see "What is not changed, and why"). The whole behaviour change therefore rests on the two
thresholds; `min_samples` is the knob for anyone who wants to tighten
against single-sample artifacts.

Measured on all five fits, with the processes each modality stores and
the share of that modality's mutations the stored model still explains:

| fit | kept | stored SBS96/DBS78/IND83 | mutations explained |
|---|---|---|---|
| curated K=6 | 6 of 6 | 6 / 2 / 4 | 100 / 100 / 100 % |
| curated K=10 | 8 of 10 | 8 / 4 / 5 | 96 / 99 / 95 % |
| curated K=15 | 10 of 15 | 6 / 2 / 5 | 88 / 97 / 97 % |
| burden K=6 | 6 of 6 | 6 / 3 / 3 | 100 / 100 / 100 % |
| burden K=15 | 11 of 15 | 7 / 3 / 5 | 91 / 96 / 94 % |

- **No modality is gutted.** The lowest figure anywhere is 88%.
- **The K=15 fit recovers the K=6 fit.** Each of the six K=6 processes
  has a match among the ten kept, at cosine 0.86, 0.87, 0.97, 1.00,
  1.00 and 1.00. MP8, the DBS78 process the rejected gate dropped, is
  kept as a DBS78-only process.
- **Nothing real is dropped on either cohort at K=6.** Both six-process
  fits keep all six, the burden cohort's single-sample SBS17b-like
  process included.
- **The threshold sits on a plateau, not a knife-edge.**
  `min_contribution` 0.05 and 0.08 keep the same 10 processes at K=15 and
  the same 8 at K=10 on the curated cohort. 0.03 keeps 11 at K=15.
- **Per-modality placement improves even where nothing is dropped.** At
  K=6 the current rule stores all 6 processes in all 3 modalities; the
  new one stores 6/2/4 and still explains 100% of every modality. The
  four processes dropped from DBS78 there carry essentially none of its
  mutations.
- **What `min_samples = 1` costs** is one flat fragment in each K=15 fit:
  curated MP15 (mean share 0.029/0.010/0.037, one peak sample, cosine
  0.74 to the K=6 flat process) and burden MP15 (0.014/0.004/0.002, one
  peak, cosine 0.90 to a K=6 process). `min_samples = 2` drops both, and
  also drops the burden cohort's genuine single-sample process — which is
  why it is not the default. The help states this trade directly.

**The thresholds are proportional**, a share of a modality's own
mutations in a sample, so they do not need to change between exome and
genome data. What they are sensitive to is cohort composition. On the
burden cohort five flat SBS3-like fragments still survive at K=15
(cosine 0.74–0.90 to each other), and within one cohort a process's mean
share moves with burden: across burden quartiles of the 109 samples
(median 54 / 162 / 486 / 1,061 mutations) an MMR process went from 0.242
in the lowest to 0.032 in the highest, a factor of 7.5. The help must
say so and point at `diagnostics()$pruning` and `motet_reprune()` rather
than present the numbers as settled.

**Burden weighting is not added.** Weighting each sample's share by its
burden instead of taking a plain mean changes a process's number by up to
2.4×, but changed the decision for only one process in four fits.

### What is not changed, and why

`min_count = 10` stays. It is a count floor on the peak half, and it is
poorly calibrated for sparse modalities — the median IND83 sample in the
curated cohort has 9 mutations in total and the median DBS78 sample 4, so
10 mutations of a *single* process is a bar almost nothing clears there,
and the rule falls back on the mean half. On this data it made no
difference at all (identical decisions at 0, 10, 25, 50 and 100), so
changing it would be a behaviour change with no evidence behind it. The
caveat is documented in `motet_pruning()`'s help instead.

**A threshold relative to 1/K** was considered and is left as a
follow-up. A process's mean share in a modality averages about 1/K, so a
fixed `min_contribution` of 0.05 becomes hard to pass by construction
much above K=20, and pruning there is effectively peak-driven. That is
the intended direction for an overcomplete K, but it means the default is
not scale-free in K. The help says so. No measurement supports a
particular formula yet, and the simulation below is the place to get one.

## Stable process numbers

**Surviving processes keep the number they had in the fit.** `MP7` is the
seventh process of the fit, in the fit's own order, whether or not MP1 to
MP6 survived, so a stored model's labels can have gaps: a K=15 fit might
store `MP5, MP6, MP7, MP8, MP9, MP11, MP12, MP13, MP14`. This replaces
the renumbering specified in `dev/plans/motet.md`, where survivors became
`MP1`..`MP<k>` in fitted order.

Why, beyond the gap being the visible evidence that pruning happened:

- **Re-pruning needs no relabelling.** The stored `draws` are a subset of
  the pooled draws, nothing more, and class validity (rules L3–L6) keeps
  holding because the dimnames never move.
- **`diagnostics$per_parameter` stays truthful.** Its rows are named by
  label (`mu[MP8]`, `signatures[DBS78:MP8,motif]`). Under renumbering,
  carrying that table through a re-prune would silently point each row at
  a different process.
- **Two prunings of one fit become comparable.** `motet_reprune()` can
  store a second model beside the first; under renumbering `MP2` would
  mean different processes in the two, which makes the feature a trap.
- **Names given by hand can be carried across a re-prune** by matching on
  (label, modality), so `motet_reprune()` needs no restriction on
  `name_signatures()` (see below).
- Labels line up with the saved `stanfit`, with `fit_settings$kept_processes`
  and with the validation scripts, all of which index processes 1..K.

Nothing in the package parses or sorts a label numerically (checked:
`R/motet.R:188,357,397` are the only places that build them), so this is a
change to `.motet_prune()` and `.motet_restrict()` only. `.motet_restrict()`
loses its relabelling and becomes a subset.

Consequences to carry through:

- `diagnostics$pruning$label` is `MP<process>` for **every** fitted
  process, dropped or not; `kept` and `dropped_process` carry the meaning
  that `NA` used to. Its help changes accordingly.
- The message when processes are dropped loses its "The others were
  renumbered from MP1" sentence.

## What is stored, so pruning can be undone

Today a dropped process leaves only its row in `diagnostics$pruning`: its
numbers, but not its signatures. The stored `draws` are restricted too,
because `.motet_restrict()` runs before `.multimodal_draws()`.

**`motet()` gains an entry `diagnostics$unpruned`**: the summaries of the
pooled chain computed **before** `.motet_restrict()`, for all K fitted
processes — `signatures` per modality, `exposures` per modality,
`activity`, `mu`, `sigma`, `epsilon`, `correlation`, and the matching
credible intervals. That is exactly what `.multimodal_summaries()`
already returns; the change is to call it once on the unrestricted pooled
chain as well, and keep the result.

- **Labels.** `MP1`..`MPK`, the same labels the stored model uses for the
  processes it kept. With stable numbers there is no second naming scheme
  to invent; the first draft of this spec needed `fit1`..`fitK` only
  because the stored labels were a renumbering.
- **Size.** For K=15, three modalities (257 motifs in all) and 109
  samples this is about 32,000 numbers — the signatures and activities
  alone serialized to 76 KB in the measured fit, against 961 KB for the
  whole stored model, and the intervals should bring it to a few hundred
  KB. It grows as K×(motifs + 3×samples), so it stays a small fraction of
  a model at any size worth fitting. No argument is added to switch it
  off.
- **`diagnostics` is the right home.** The slot's validity is only
  "Every entry of 'diagnostics' must be named", so this needs no class
  change. Storing all K processes in the model proper is not an option:
  validity rules L3–L6 require `signature_map` to match the signatures of
  each modality's `result_model` exactly, so the extra processes could not
  sit there inertly — they would appear in every `plot_signatures()` and
  `plot_exposures()` call and in every downstream comparison.

**`draws` stay restricted to the stored processes**, as now. Keeping all
K draws would multiply the largest thing in the object (hundreds of MB)
by K/k for no gain in the common case.

### `motet_reprune()`

```r
motet_reprune(musica, model_id, pruning = motet_pruning(),
              result_name = "result", new_model_id = NULL,
              overwrite = FALSE, verbose = TRUE)
```

Applies `pruning` again to a stored MOTET model, using
`diagnostics$unpruned`, and stores the result. No refit: seconds, not
minutes.

- `new_model_id = NULL` replaces the model under `model_id`, whatever
  `overwrite` says; a string stores a second model under that id, so two
  prunings of one fit can be compared side by side — and, with stable
  numbers, compared process by process. `overwrite` governs replacing an
  existing `new_model_id`, and a taken one is refused before the rule is
  applied, so no message describes a pruning that is never stored.
- Errors: `'model_id' must name a model fitted with motet().` when
  `method` is not `"motet"`; `This model was fitted before musicatk
  2.7.45 and did not keep its unpruned processes; refit it to re-prune.`
  when `diagnostics$unpruned` is missing; the usual checks on
  `result_name`, `model_id` and `pruning` (through `.check_made_with()`,
  which also rejects a `pruning` list from an older model's
  `fit_settings`, since it compares the names against the current
  `motet_pruning()` — hence the "fitted before 2.7.45" check runs first).
- It rebuilds the model through the same `.motet_store()` path as
  `motet()`, from the subset of `diagnostics$unpruned`, carries
  `diagnostics` and `fit_settings` across with `fit_settings$pruning` and
  `$kept_processes` updated, rewrites `diagnostics$pruning` for the new
  thresholds, and keeps `diagnostics$unpruned` so the model can be
  re-pruned again.
- **Draws.** When the new kept (process, modality) pairs are a subset of
  the current ones — tightening — the stored draws are subset, with no
  renaming. When the new set restores a process, or adds one to a
  modality, the draws cannot be rebuilt; they are dropped, with a message
  naming `keep_draws` and saying a refit is needed to get them back.
- **`diagnostics$per_parameter`** is carried across unchanged and
  describes the fit. `motet()` computes it over **every fitted process**,
  before the chains are restricted, so a restored process has its R-hat
  and ESS and a dropped one keeps them. A column `stored` marks the
  parameters of the stored processes (`.multimodal_diagnostics(warn_on =)`,
  given the names from `.motet_stored_parameters()`); only those are
  warned about and drawn by `plot_diagnostics(type = "parameters")`.
  `motet_reprune()` recomputes `stored` for its rule, from the posterior
  means in `diagnostics$unpruned` (`.motet_summary_as_chain()`), and
  warns about R-hat as `motet()` would (`.warn_high_rhat()`), so a
  re-pruned model carries exactly the per-parameter table, and gives the
  warnings, that a fit at the new rule would. (The first version of this spec computed it over the kept
  processes only, so a restored process had none; it can't be recomputed
  in `motet_reprune()`, as R-hat needs the chains separately and only the
  pooled draws survive, but `motet()` still has them.)
- **Renamed signatures are carried across.** `name_signatures()` changes
  `signature_map$signature`, never `label`, so each name is matched back
  by (label, modality) and reapplied to the rebuilt model's signatures
  and exposures. A restored process, which had no name, keeps its `MP<k>`
  label. The first draft of this spec stopped with an error here; stable
  numbers make the error unnecessary. One clash remains: a name given by
  hand that is the label of a process the new rule adds to the modality
  (`MP3` renamed `"MP2"`, then `MP2` restored or added there). That stops
  with an error asking for a rename with `name_signatures()` first.
- `verbose` messages which processes the new rule drops and restores
  relative to the model as it stands, and, for processes in both, which
  it removes from or adds to a modality. All messages, and the rule's
  own warnings, come after every check that can fail.

`motet()` itself does not change its storage path: it prunes once, as
now, and the new entry rides along.

## Files

| File | Change |
|---|---|
| `R/motet.R` | `motet_pruning()`: new defaults and a new last argument `min_samples`; `.motet_contribution()` gains `peak_samples` and uses it; `.motet_prune()` keeps the fitted numbers as labels; `.motet_restrict()` subsets without relabelling; new `motet_reprune()` and its helpers; `motet()` computes and stores `diagnostics$unpruned`; docs for all of it |
| `R/multimodal_inference_MCMC.R` | only if a helper for subsetting a summary belongs there rather than in `R/motet.R` |
| `tests/testthat/test-motet.R` | tests below |
| `tests/testthat/test-plot-multimodal.R` | check only: its toy models build labels by hand and should be unaffected |
| `man/` | regenerated, never hand-edited |
| `NAMESPACE` | regenerated: `motet_reprune` exported |
| `_pkgdown.yml` | `motet_reprune` beside `motet_pruning` |
| `NEWS.md` | 2.7.45 |
| `DESCRIPTION` | 2.7.45 |
| `dev/agent-log.md` | close the pruning entry, and the chain-selection entry (below) |
| `dev/motet-validation/` | new script and its recorded output (below) |
| `vignettes/articles/` | no MOTET article exists yet; check that none shows pruning output |

## Tests (`tests/testthat/test-motet.R`)

Written first, each failing on its assertion rather than on a missing
function.

1. `motet_pruning()`: the new defaults, `min_samples = 1` among them;
   `min_samples` rejected when it is not one whole number of at least 1,
   with its message; the returned list's entries and their order
   (`min_samples` last, so the existing positional calls keep their
   meaning).
2. `.motet_contribution()` on hand-built exposures: `mean_share`,
   `peak_share`, `peak_count` and the new `peak_samples`, including that
   a sample below `min_count` counts towards none of the three peak
   columns (it still counts towards `mean_share`).
3. `.motet_prune()` on hand-built means, covering: a process kept by its
   mean; one kept by a single peak at the default `min_samples`; the same
   process dropped at `min_samples = 2`, and kept again once a second
   sample reaches the peak; a process kept in one modality and dropped
   from another; the "modality must not be empty" rescue still firing and
   still warning; the `pruning` table's columns, including
   `peak_samples`.
4. **Stable numbers**: with a middle process dropped, the survivors keep
   their fitted numbers (`MP1`, `MP3`, `MP4`), `pruning$label` is
   `MP<process>` for every row including the dropped one, the dropped
   message names the dropped process and says nothing about renumbering,
   and `.motet_restrict()` subsets the draws and the joint parameters
   with those labels intact.
5. `motet()` end to end on the small test fixture: `diagnostics$unpruned`
   present, named `MP1`..`MPK`, holding every fitted process, with
   intervals; the stored model holding only the survivors under their
   fitted numbers; the two agreeing on a surviving process's signatures
   to within rounding.
6. `motet_reprune()`:
   - tightening reproduces, element for element, the model that `motet()`
     stores when given the same thresholds directly (the strongest check
     available: one path against the other);
   - loosening back to `min_contribution = 0` restores every fitted
     process, with signatures equal to `diagnostics$unpruned`;
   - `new_model_id` leaves the original model untouched, both are valid,
     and a process kept by both carries the same label in each;
   - draws kept on tightening, dropped with a message on loosening;
   - every error above, including a `motive()` model and a model with no
     `unpruned` entry;
   - a model whose signatures were renamed keeps its names across a
     re-prune, and a restored process comes back as `MP<k>`; a name that
     is the label of a restored process stops with its error;
   - a taken `new_model_id` is refused with no message or warning first;
   - the message on hand-built inputs, including a process removed from
     and one added to a modality;
   - on NUTS: a fit at a strict rule keeps per-parameter diagnostics for
     every fitted process, marks and warns about only the stored ones,
     and matches, in every diagnostic but timing, a looser fit re-pruned
     to the same rule; re-pruning back marks the restored processes and
     checks their R-hat;
   - `plot_diagnostics(type = "parameters")` leaves out rows not marked
     `stored`.
7. The existing end-to-end expectations that assert
   `paste0("MP", seq_along(...))` are updated to the fitted numbers, and
   the ADVI test that prunes to one process per modality is updated to
   the label that process actually has.

## Validation

`dev/motet-validation/pruning.R`, with its recorded output, not run by
`make test`:

- simulate counts from the MOTET model with a known number of processes
  (say 5) over three modalities, at two burden levels, **including at
  least one process confined to a small modality** — the case the
  rejected gate could not see, and the one the new rule must keep;
- fit at that K and at 2K and 3K;
- report what the old rule and the new rule keep at each, the share of
  each modality's mutations the stored model still explains, and the
  similarity of the kept processes to the truth.

This is the check that the rule recovers a known K rather than a
plausible one, which no measurement so far provides. It is also where a
threshold relative to 1/K could be measured, if the fixed default proves
weak at large K.

## Documentation

- `motet_pruning()`: the rule, with the two halves in the order they
  apply; the new `min_samples`, that 1 keeps a process confined to one
  sample, and that 2 or more trades such processes for fewer
  single-sample fragments, with the measured cost of each; that the
  thresholds are shares of a **modality's own** mutations, so they do not
  move between exome and genome data, and that this is deliberate,
  because a share of a sample's total burden would be a share of its
  SBS96; that they do move with cohort composition and with the burden
  range within a cohort, with the measured factor; that the mean half
  becomes hard to pass much above K=20; the `min_count` caveat.
- `motet()`, "Number of processes and pruning": that an overcomplete K
  splits real processes into near-duplicates rather than leaving them
  empty, so K should be chosen with care rather than set as high as
  possible; that processes keep the numbers they had in the fit, so
  labels can have gaps; that what was dropped is kept and can be restored
  with `motet_reprune()`; the new `diagnostics$unpruned` entry.
- `motet_reprune()`: its own help, with an example re-pruning a stored
  model at a lower `min_contribution`.
- `linkS4class{multimodal_model}`: `diagnostics` gains a sentence naming
  `unpruned` as an entry `motet()` adds.

## NEWS (2.7.45)

- `motet()` now drops processes that account for little of any modality,
  which the previous thresholds did not: on a 15-process fit of 100 TCGA
  lung samples it kept all 15, and the new defaults keep 10, recovering
  every process of a 6-process fit of the same data. **A fit repeated
  with the same seed will store fewer processes**, and each modality now
  stores only the processes that mark it; models already stored are not
  altered. `motet_pruning(min_contribution = 0.001, peak_contribution =
  0.1)` restores the old pruning decisions exactly, though the processes
  keep their fitted numbers.
  - `motet_pruning()` gains `min_samples`, the number of samples in which
    a process must reach `peak_contribution` to be kept on its peak
    alone. It defaults to 1, as before, so a process confined to one
    sample is still kept. Its other defaults change from 0.001 and 0.1 to
    0.05 and 0.3.
- `diagnostics()$per_parameter` covers every fitted process, stored or
  not, so a process `motet_reprune()` restores has its R-hat and ESS;
  its column `stored` marks the stored ones, which alone are warned
  about and plotted.
- The processes of a `motet()` model **keep the numbers they had in the
  fit**, so a model that dropped some has gaps in its labels, such as
  `MP1`, `MP3`, `MP4`. They used to be renumbered from `MP1`.
  `diagnostics()$pruning` maps every fitted process to its label and says
  whether it was kept.
- `motet()` keeps the processes it drops in `diagnostics()$unpruned`, and
  the new `motet_reprune()` applies different thresholds to a stored
  model without refitting it, in seconds.

## Changes after review

An external review (Gemini, 2026-12-30) of this spec and its
implementation led to these changes, all on this branch:

- `diagnostics$per_parameter` covers every fitted process, with a
  `stored` column that the warnings, the plot and `motet_reprune()` use
  (see `motet_reprune()` above). The code review of these changes found
  that without it a restored process went unchecked for R-hat and the
  plot showed processes that were never warned about.
- The help, and the comment on the `mu` prior in `motet_priors()`, no
  longer say the priors shrink unsupported processes to zero. The inverse-Gamma prior on `mu` has almost no weight near zero,
  which is why ARD does not prune here (see "Background"); the help says
  pruning does it.
- The `min_count` caveat now says that it overrides `min_samples` in
  sparse modalities.
- `motet_reprune()`: a taken `new_model_id` is refused first; messages
  cover changes within a modality and come after every check; the
  name clash above stops with a clear error; the `overwrite` help says
  it doesn't apply without `new_model_id`.
- The `motet()` example's comment no longer says two processes can both
  fail the default rule.
- NEWS no longer says the old thresholds restore the old behaviour
  "exactly", as the labels differ.
- Tests: the NUTS end-to-end test no longer assumes `MP1` and `MP2`
  survive, and the simulation test checks that the process confined to
  SBS96 is actually dropped from the other modalities.

Three points from the review need measurement rather than code and are
logged in `dev/agent-log.md`: the thresholds are untested at low burden
on an identifiable fit and above K=15; a fixed `min_contribution` drops
real processes when the true K is large (pan-cancer cohorts); and a
sample with no mutations in a modality still counts fully towards a
process's mean share there, through the model's expected exposures.

## Out of scope

- A redundancy diagnostic (pairwise similarity of the stored signatures,
  to make over-splitting visible). Worth having, independent of this, and
  better as its own small PR.
- Choosing K automatically.
- Any change to `min_count`, or a threshold relative to 1/K.
- Keeping all K processes' draws.

## Also on this branch

`dev/agent-log.md` holds an open entry asking whether chain selection
should run before pruning, since R-hat is then computed over processes
that will be dropped. Measured on the K=6, 10 and 15 fits above: R-hat
over all processes and over only the processes pruning would keep agree
to three decimal places at every K, and the one rejected chain is
rejected identically either way. The entry is closed as measured, with
these numbers, as agreed on 2026-12-30.

## Risks

- **The defaults are calibrated on lung cohorts.** Two cohorts, one 100
  and one 109 samples, both lung, both TCGA exomes. The rule's direction
  is well supported and the 0.05 threshold sits on a plateau, but it is
  not portable by proof. The simulation above is the mitigation, together
  with help text that treats the numbers as a starting point. No process
  that either cohort's K=6 fit found is dropped at these defaults, which
  is the property worth protecting.
- **People relying on the current output will see fewer processes, in
  fewer modalities, under labels with gaps.** Three NEWS bullets and an
  exact restoration of the old rule cover it.
- **`diagnostics$unpruned` is a summary, not draws**, so re-pruning
  restores posterior means and intervals but not the posterior itself.
  Stated in the help.
- **An overcomplete K is still over-split after pruning.** On the burden
  cohort at K=15 the rule keeps 11, and several flat SBS3-like fragments
  survive. Pruning narrows the problem; it does not choose K.
