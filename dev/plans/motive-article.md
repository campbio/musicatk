# Spec: the MOTIVE pkgdown article

- **Status:** design approved by the maintainer on 2026-12-25. Spec
  awaiting review.
- **Issue:** none yet. Stage 4 of the MOTIVE integration, after
  `motive()` (#314) and its plots (#315).
- **ADRs:** none needed: no dependency, class or API change.
- **Branch:** `feature/motive-article`, from `campbio/devel` at `8d58147`.
- **Version:** 2.7.40 → 2.7.41. Devel only.

Read `dev/plans/motive.md` and `dev/plans/motive-plots.md` first for what
`motive()` stores and plots. Follow AGENTS.md and the shared standards.

## Goal

A pkgdown article that shows an R novice how to fit MOTIVE jointly to
SBS96, DBS78 and IND83 tables from real tumours, check the fit, and read
the results, above all the correlations between signatures of different
modalities. It's published on the GitHub Pages site and never built by
Bioconductor, because the fit takes minutes.

## Data

TCGA lung adenocarcinoma and squamous cell carcinoma (TCGA-LUAD,
TCGA-LUSC) masked somatic mutation MAFs from GDC, downloaded with
TCGAbiolinks (already in Suggests) as in `tutorial_tcga_cnsl.Rmd`. The
genome is hg38.

About 100 samples, curated so that the signatures are clear:

- the 6–7 mismatch repair deficient samples (SBS6/15/26/44, with ID1/ID2);
- the 3 LUSC samples with UV signatures (SBS7a/b, with DBS1 and ID13);
- the rest: LUAD samples from smokers with high SBS4 (with DBS2 and ID3).

Every sample must have mutations in all three tables.

### Selection script

`inst/script/tcga_lung_100.R`, with its output recorded in
`inst/script/tcga_lung_100.out`. It lives in `inst/script/` rather than
`dev/`, because the article points readers at it and `dev/` is for
developers only. It:

1. downloads the MAFs and builds the SBS96, DBS78 and IND83 tables with
   musicatk;
2. predicts COSMIC v3.6 GRCh38 SBS exposures with `predict_exposure()`
   (the three groups are all defined by SBS signatures, so DBS and indel
   exposures aren't needed) and picks the samples above, with the thresholds
   and counts written at the top of the script and printed in the
   output;
3. writes the barcodes, one per line with a header, sorted, to
   `inst/extdata/tcga_lung_100.txt`, named for the cohort rather than
   the model, since MOTET will use the same samples;
4. runs a test fit with `motive()` at K = 7 for every modality (the
   maintainer's choice) with the article's settings, and records the run
   time, diagnostics, each signature's mean exposure `mu` with its
   credible interval, and each signature's best COSMIC match.

**Checkpoint.** The maintainer reviews the test fit before the article
is written. The concern is that the inverse-gamma prior on `mu`, tuned to
totals / K, keeps every signature active, so at K = 7 some processes may
be split across two signatures rather than left unused. The maintainer
then fixes K for the article (7/7/7 or other values); if the fit shows a
model problem, it becomes its own issue rather than part of this work.

*Resolved, 2026-12-25.* The K = 7 fit confirmed the concern: DBS had one
real signature (DBS2) and six at a mean exposure near 1, indels one (ID3)
and six near 2, and SBS4 was split across two signatures. Unneeded
signatures settle at a floor and absorb noise rather than emptying out.

The first selection also found only 3 of the 5 mismatch repair samples
and 1 of the 3 UV samples, because the minimum counts (5 DBS, 10 indels)
drop exactly those samples: these are exome data, where mismatch repair
tumours make few DBS and UV tumours few indels. The maintainer chose a
minimum of one mutation in each of the DBS78 and IND83 tables (SBS96
   stays at 50), which keeps all of them, and
K = 6 (SBS96), 3 (DBS78), 4 (IND83). On reviewing that fit the
maintainer lowered it again to K = 5 (SBS96), 2 (DBS78), 4 (IND83),
which drops the leftover DBS signature and splits nothing; the article
is written from that fit. Every expected process has a counterpart in
another modality. No model defect, so no issue was opened.

## The article: precomputed

As in decontX (its ADR 0007 and `dev/plans/2026-11-23-full-data-articles.md`):

- **Source:** `vignettes/articles/tutorial_motive.Rmd.orig`. A header
  comment says to edit this file, not the `.Rmd`, and gives the knit
  command, run from `vignettes/articles/`:
  `knitr::knit("tutorial_motive.Rmd.orig", "tutorial_motive.Rmd")`.
- **Knitted output, committed:** `vignettes/articles/tutorial_motive.Rmd`
  (results already in it) and `vignettes/articles/tutorial_motive-figures/`
  (PNGs). pkgdown renders the `.Rmd` without running any code and copies
  only the files it references, so the `.orig` never reaches the site.
- **Setup chunk:** `collapse = TRUE`, `comment = "#>"`, `fig.align`,
  `warning = FALSE` (the fit chunk sets `warning = TRUE`, so Stan's
  divergence warning is published while the download's noise is not),
  `fig.path = "tutorial_motive-figures/"`, `dev = "png"`, `dpi = 96`,
  `fig.cap = ""`, `message = FALSE`; every figure chunk gets `fig.alt`.
- Opens with "Computed with musicatk `r packageVersion("musicatk")` on
  `r Sys.Date()`", plus how much it downloads and how long it runs. Ends
  with `sessionInfo()`.
- Seeds: `motive()` uses its own `seed` default; `set.seed()` before any
  other random step.
- Signature names are written out in a visible chunk, so the code a
  reader copies runs as pasted, and a hidden check stops the knit if a
  re-fit no longer gives those names or no longer contains an expected
  process (SBS4, the MMR signature, UV). Every visible chunk must run
  using only objects from earlier visible chunks; derivation and
  formatting live in `echo = FALSE` chunks.

### Outline

Written for novices who copy code as is (standards, "User-facing code").

1. **Introduction.** Why fit modalities jointly: one process leaves
   marks in several modalities (smoking: SBS4, DBS2, ID3), and MOTIVE
   models each sample's exposures as correlated across all signatures.
   Links to the console tutorial for the basics.
2. **Data.** Download LUAD and LUSC MAFs, extract variants, read the
   barcode file from `system.file()`, keep those samples, create the
   musica object with hg38, and build the SBS96, DBS78 and IND83 tables.
   One sentence on why these samples were chosen, pointing to the
   selection script on GitHub.
3. **Fitting.** `motive()` with defaults, except `modality`,
   `num_signatures` and `cores = 1`. The default is one core, because
   readers paste the code as is and may have no parallel backend; the
   argument is written out so it is easy to see and to raise. Explain
   chains, warmup and run time, and define split R-hat and the effective
   sample size with links to the Stan reference manual and Vehtari et
   al. The model is looked up with `model_ids()` rather than by typing
   its name.
4. **Checking the fit.** `plot_diagnostics()` with `type = "chains"`,
   then `"trace"`, then `"parameters"`; what good convergence looks like.
5. **Signatures.** `plot_signatures()` for each modality;
   `compare_cosmic_v3()` for each; `name_signatures()` with names from
   the matches. The names come from the closest match by cosine, not
   from the comparison's threshold, so a signature that resembles the
   catalogue only loosely is still named; the article prints each
   signature's match and cosine and says that a middling cosine is a
   resemblance, not an identification.
6. **Exposures.** `plot_exposures()` for each modality, and the mean
   exposure of each signature with its credible interval
   (`other_parameters()`, `credible_intervals()`), showing which
   signatures carry the mutations.
7. **Correlations across modalities.** `plot_correlation()`, with and
   without `credible_only = TRUE`; reading SBS4 with DBS2 and ID3, MMR
   with ID1/ID2, UV with DBS1. The article also prints the strongest
   cross-modality pairs with their credible intervals, so its claims
   rest on numbers rather than on the colours of the heatmap, and quotes
   those numbers through inline R.
8. **Session information.**

## Other changes

- `_pkgdown.yml`: the article in the navbar's "Vignettes" menu, as
  "Joint analysis with MOTIVE".
- `.Rbuildignore`: `^vignettes/articles$`, in its own commit, so the
  knitted article and its figures don't ship. This also stops the
  existing articles from shipping. `vignettes/ui_screenshots`, which only
  they reference, is a separate path and is left alone as its own AGENTS.md
  hygiene item; the maintainer may drop the commit and ignore only the new
  files instead.
- `dev/RELEASE.md`: a step to re-knit the precomputed articles on `devel`
  before each release freeze.
- AGENTS.md, Layout: one line on the `.Rmd.orig` convention.
- `NEWS.md`: an entry under 2.7.41. DESCRIPTION: 2.7.41.
- The object the article carries through is called `musica`, as in the
  other tutorials, and the session information sits in a collapsed
  `<details>` box.

### `model_ids()`, added during the work

The article needs the fitted model's id, and the package had no accessor
that lists them: `get_model()` takes an id but nothing reports which ids
a result holds. `model_ids()` was added to
`R/class_result_collection.R` as an exported S4 generic with methods on
`musica` and `result_collection`. It returns a character vector for one
modality, and a data frame of modality and id when `modality` is
omitted. It is tested in `tests/testthat/test-model-id.R`, documented,
and listed in `_pkgdown.yml`. This is beyond the article itself, so the
maintainer may prefer to split it into its own PR.

## Tests and checks

- New test (written first, failing on its assertion): the barcode file
  exists, reads, and holds unique, well-formed TCGA aliquot barcodes,
  about 100 of them.
- The `.Rmd.orig` code runs top to bottom in the scratchpad with
  `load_all()` and an optimized Stan build (AGENTS.md), then is knitted
  there and the `.Rmd` and figures copied into the branch. The text is
  checked against the results and figures.
- `make article FILTER=tutorial_motive` and `make site-check`.
  `make article` uses the installed musicatk, which is 2.7.28 and lacks
  `motive()`; for the knitted article it needs no code to run, but if it
  fails, report it rather than work around it.
- Before handoff: `make test`, `make coverage`, `make lint` on changed
  files. Before the PR: `make check-full`, `make bioccheck`.

The only package code change is `model_ids()`, a new accessor that reads
existing slots, so no results change.
