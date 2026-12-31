# Spec: the MOTET pkgdown article

- **Status:** design agreed with the maintainer on 2026-12-30; spec
  revised on review (the main vignette) and awaiting approval.
- **Issue:** none for the article. The plotting function it stands in
  for is #329.
- **ADRs:** none needed: no dependency, class or API change.
- **Branch:** `feature/motet-article`, from `campbio/devel` at `c76bbf3`.
- **Version:** 2.7.45 → 2.7.46. Devel only.

Read `dev/plans/motive-article.md` first: this article copies its setup,
data and conventions, and this spec only lists what differs. Read
`dev/plans/motet.md` and `dev/plans/motet-pruning.md` for what `motet()`
fits, stores and prunes.

## Goal

A pkgdown article that shows an R novice how to fit `motet()` jointly to
the SBS96, DBS78 and IND83 tables of the same 100 TCGA lung tumours as
the MOTIVE article, check the fit, see what pruning kept, and read each
process across the three modalities: its signature in each, its split
between them (`epsilon`), its activity, and its correlation with the
others. Published on the GitHub Pages site only, as a precomputed
article, because the fit takes well over half an hour.

## Decisions (maintainer, 2026-12-30)

- **`num_processes = 10`, with the default pruning rule.** The article
  shows the intended workflow: ask for more processes than expected and
  let pruning drop the rest. The pruning calibration fitted these samples
  at K = 10 (with `chain_selection = "pool"`) and kept 8 processes,
  stored 8 / 4 / 5 in SBS96 / DBS78 / IND83. The article uses the
  default `chain_selection = "best"`, so its fit may differ.
- **MOTIVE comparison: qualitative only.** The introduction and a closing
  section contrast MOTIVE's correlated per-modality signatures with
  MOTET's shared processes and link to the MOTIVE article. MOTIVE is not
  fitted again.
- **`epsilon`: a table and a ggplot2 bar chart**, drawn by a few lines of
  visible code in the article until #329 adds a package function. Only
  ggplot2 (already an import) and base R; no new packages. *Revised on
  review (2026-12-31):* a stacked bar was drawn first, and every bar was
  about 95% SBS96, so the DBS78 and IND83 slices could not be read and
  the plot showed none of the comparison the text draws. The article now
  draws one panel per modality with a free y axis and the credible
  interval of each proportion.
- **COSMIC catalogue for SBS96: `sample_type = "exome"`** (maintainer,
  2026-12-31). These are whole-exome data, and COSMIC v3.6 does have
  exome-normalized SBS catalogues for GRCh37 and GRCh38
  (`cosmic_v3_6_sbs_sigs_grch38_exome`), so no older version is needed.
  DBS78 and IND83 have exome catalogues in no version and stay
  `"genome"`; `compare_cosmic_v3()` stops if they are asked for exome.
  The hidden chunk that builds the process table uses the same
  catalogues as the visible comparisons. The MOTIVE article still uses
  `"genome"`; changing it is logged in `dev/agent-log.md`, not done here.
- **How the processes are described** (maintainer, 2026-12-31). The flat
  process is described as SBS5 and SBS40 activity, the background most
  tumors carry, even though its closest single match is the mismatch
  repair signature SBS26: flat signatures resemble one another, and this
  process carries none of the ID1/ID2 slippage indels that defective
  mismatch repair would produce.
- **Review and language.** Antigravity (`agy-reviewer` in Herdr) checks
  the knitted article against its own results and figures, and smooths
  the wording. The prose follows the maintainer's style in
  `tutorial_tcga_cnsl.Rmd`, `vignettes/musicatk.Rmd` and the MOTIVE
  article: plain declarative sentences, "the `x` function", "Note
  that ...", parameters introduced by what they do. Every point Antigravity
  flags is checked against the results before the text is changed.

## Fit checkpoint

The K = 10 fit is run first: a first knit of a `.Rmd.orig` holding the
article's code with placeholder prose.

*Resolved, 2026-12-31.* The K = 10 fit divided the smoking process in
two: one process matching SBS4 (0.97) in SBS96 alone, and a second
carrying DBS2 (0.99) and ID3 (0.98) whose SBS96 signature matched
nothing well, the two correlated at 0.91. K = 10 with
`chain_selection = "pool"` divided it in three. The maintainer chose the
K = 6 fit, in which one process carries SBS4 (0.97), DBS2 (0.99) and
ID3 (0.98) together. Pruning keeps all six processes there but stores
only 11 of the 18 process-modality pairs, so the article shows pruning
as the restriction of a process to the modalities it marks, plus a
`motet_reprune()` example that drops whole processes.
Before writing the prose I check that it recovers the processes these
samples were chosen for: smoking (SBS4 with DBS2 and/or ID3), mismatch
repair (SBS15 or SBS26 with ID1/ID2) and UV (SBS7a/b with DBS1), each as
**one** process, and that what it keeps beyond them is explicable (SBS2,
a flat SBS40-like process). If it does, I write the article from it. If a
real process is split into near-duplicates, an expected one is missing,
or the chains disagree badly, I stop and bring the fit to the maintainer
with a proposal (another K, or `min_samples = 2`) rather than change the
design myself.

## The article: precomputed, as the MOTIVE article

- `vignettes/articles/tutorial_motet.Rmd.orig` → knitted
  `tutorial_motet.Rmd` and `tutorial_motet-figures/`, both committed. The
  header comment, setup chunk (with `fig.path = "tutorial_motet-figures/"`),
  "Computed with ..." line, `sessionInfo()` in a `<details>` box, and the
  `warning = TRUE` fit chunk are as in the MOTIVE article.
- The GDC download is cached in `vignettes/articles/GDCdata/`
  (gitignored), so knitting from `vignettes/articles/` reuses it.
- Every visible chunk runs using only objects from earlier visible
  chunks. Derivation and formatting live in `echo = FALSE` chunks.

### Processes keep their `MP<k>` labels

A MOTET process has one signature in each modality it is stored in, and
`plot_correlation()` labels processes by `MP<k>`. Renaming each modality's
signature with `name_signatures()` would give one process three names
(SBS4, DBS2, ID3) and leave the correlation plot on `MP<k>`. So the
article keeps the labels and prints a **process table** instead: one row
per stored process, with its closest COSMIC v3.6 match and cosine in each
modality it is stored in, its `epsilon` split and its `mu`. That table is
the article's centrepiece, and the text names processes as "the smoking
process (MP3)", with the label filled in by inline R, so a refit that
numbers them differently still reads correctly.

Hidden checks stop the knit if a refit no longer has one process each
matching SBS4, SBS7a/b and SBS15 or SBS26 in SBS96, or if the process
that the text pairs with DBS2, ID3, DBS1 or ID1/ID2 no longer holds it.
Matches use the closest COSMIC signature by cosine, as in the MOTIVE
article, and the text says a moderate cosine is a resemblance, not an
identification.

### Outline

1. **Introduction.** One process can mark several modalities (tobacco:
   SBS4, DBS2, ID3). MOTIVE fits a signature per modality and correlates
   their exposures; MOTET instead fits processes shared by the
   modalities, each with a signature in each, one activity per sample,
   and a split of its mutations between modalities. Cite Sun et al.
   (bioRxiv, doi 10.64898/2026.11.12.765471). Link the console tutorial
   and the MOTIVE article.
2. **Importing mutational data, and count tables.** The MOTIVE article's
   code unchanged (download, read the 100 barcodes, `musica`, the three
   tables), with one sentence saying these are the same samples.
3. **Fitting the model.** `motet(musica, modality = c("SBS96", "DBS78",
   "IND83"), num_processes = 10, cores = 1)`. Explain: one number of
   processes for all modalities; set it somewhat above the number
   expected, because pruning drops what isn't needed but a far larger
   number splits real processes; the offset default (activities relative
   to each sample's number of mutations); `cores`; run time; the model ID,
   looked up with `model_ids()`.
4. **Assessing convergence.** `plot_diagnostics()` with `"chains"`,
   `"trace"` and `"parameters"`, with R-hat and ESS defined briefly as in
   the MOTIVE article (readers may not have read it).
5. **Pruning.** The message `motet()` printed; `diagnostics(joint)$pruning`
   (visible, a few columns) to show which processes were dropped and which
   were kept only in some modalities, and what `mean_share` and
   `peak_share` mean. A short `motet_reprune()` example stored under a new
   ID (for example `motet_pruning(min_samples = 2)`, or whichever rule
   changes something on this fit) to show that thresholds can be tried
   without refitting.
6. **Signatures of each process.** `plot_signatures()` for each modality;
   `compare_cosmic_v3()` for each, with `cosmic_version = "3.6"`; then the
   process table.
7. **How each process divides between modalities.** `epsilon` from
   `other_parameters()` with its credible interval, printed rounded, and a
   stacked bar chart:
   ```r
   epsilon <- other_parameters(joint)$epsilon
   split <- as.data.frame(as.table(epsilon))
   colnames(split) <- c("process", "modality", "share")
   ggplot2::ggplot(split, ggplot2::aes(process, share, fill = modality)) +
     ggplot2::geom_col()
   ```
   (final form chosen when writing; `ggplot2::` or `library(ggplot2)`).
   One sentence says #329 will add a function for this. Reading: SBS96
   dominates every process in exomes, so the informative part is how
   much more of a process falls in DBS78 or IND83 than the cohort
   average (for example mismatch repair in IND83, UV in DBS78).
8. **Activities and exposures.** `plot_exposures()` for each modality.
   `mu` with its interval: with the offset, a process's average share of a
   sample's mutations, adding up to about 1.
9. **Correlations between processes.** `plot_correlation()`, one block of
   processes. The offset caveat from `?motet`: these are correlations of
   log shares, pulled towards negative values, so a negative one is not
   by itself evidence that two processes exclude each other. The strongest
   positive pairs with intervals, quoted through inline R, only where
   their interval excludes zero.
10. **MOTET and MOTIVE.** Qualitative: MOTIVE found the smoking, mismatch
    repair and UV signatures of different modalities through their
    correlation; MOTET puts each in one process and estimates the split
    directly. When to use which (`?motet`'s guidance).
11. **Session information.**

## The main vignette (`vignettes/musicatk.Rmd`)

Added on review (maintainer, 2026-12-30). The vignette Bioconductor
builds should point readers to both multimodal models. It keeps NMF for
its own examples, since NMF runs in seconds and the Stan models take tens
of minutes, so it gains no `motive()` or `motet()` code.

A new subsection, "Joint analysis of several modalities", goes at the end
of "Discovering Signatures and Exposures", after "Determining an
appropriate k value" and before "Plotting". It says, in two short
paragraphs plus links:

- the methods above fit one modality, or tables combined into one, at a
  time;
- **MOTIVE** (`motive()`) gives each modality its own signatures and
  estimates how their exposures are correlated across samples, so it
  shows which SBS, DBS and indel signatures tend to occur together.
  Linked as
  `https://www.camplab.net/musicatk/articles/tutorial_motive.html`;
- **MOTET** (`motet()`) finds processes shared by the modalities, each
  with a signature in every modality, one activity per sample, and a
  split of its mutations between the modalities; extra processes are
  pruned. Linked as
  `https://www.camplab.net/musicatk/articles/tutorial_motet.html`;
- both are Bayesian models fitted with Stan, which take much longer than
  NMF, so their tutorials are on the website rather than here.

Absolute URLs, because on Bioconductor the vignette is not part of the
pkgdown site. The MOTET link works once the site is next deployed (a
person runs `make site-deploy`). The existing "# Vignettes" paragraph at
the top already points to the website and is unchanged.

## Other changes

- `_pkgdown.yml`: in the navbar's "Vignettes" menu after the MOTIVE
  article, as "Shared processes with MOTET".
- `NEWS.md`: a 2.7.46 entry. `DESCRIPTION`: 2.7.46.
- `AGENTS.md` Layout and `dev/RELEASE.md`: name `tutorial_motet` beside
  `tutorial_motive` as a precomputed article.
- `inst/script/tcga_lung_100.R`: its header comment says the MOTET
  article also uses these samples. Comment only; the script and its
  recorded output are not rerun.
- `vignettes/articles` is already in `.Rbuildignore`, so nothing new
  ships in the tarball.

## Tests and checks

- No package code changes, so no new tests and no results change.
- The main vignette builds: `make check-full` rebuilds it.
- The article is knitted with `make knit-article FILTER=tutorial_motet`,
  which installs this checkout (optimized Stan build) into a temporary
  library and writes the `.Rmd` and figures in place; a failing chunk
  stops it. The text is then checked against the results and figures, by
  me and then by Antigravity. Prose-only edits after review are made in
  the `.Rmd.orig` and copied to the `.Rmd` by hand only where they touch
  no code or inline R; otherwise the article is knitted again.
- `make article FILTER=tutorial_motet` and `make site-check`.
  `make article` renders against the installed musicatk, which lacks
  `motet()`. The knitted `.Rmd` has no code to run, but if it fails,
  report it rather than work around it.
- `make lint` is not needed (no R files change). Before the PR:
  `make check-full` and `make bioccheck`, as the version changes.

## After the maintainer's review of the rendered article (2026-12-31)

Four follow-ups came out of the review, filed as issues #333 (the DBS78
and IND83 signature plot labels don't fit their boxes), #334 (draw half
the correlation heatmap, without the diagonal), #335 (the articles'
figures are rendered at dpi 96 and look soft) and the earlier #329 (a
plotting function for `epsilon`). The maintainer chose to land #334
first and then knit the article once, rather than knit it twice, so this
plan grew a package change and a second knit, both in this branch and at
version 2.7.47:

- `plot_correlation()` gains `triangle`. With `triangle = TRUE` it keeps
  the pairs whose row comes after its column in the plotted order, after
  any clustering has fixed that order, and the fill keeps its limits of
  -1 to 1 so colours stay comparable. A review of the change found that
  a single plotted signature left nothing to draw and broke
  `facet_grid`, so it now stops with a message; and that a modality with
  one signature loses its whole column of blocks, which the
  documentation now says. Tested in `test-plot-multimodal.R`.
- The article's setup chunk sets `fig.retina = 2` (#335), its `epsilon`
  plot orders the modality panels as the model does rather than
  alphabetically, and both correlation heatmaps pass `triangle = TRUE`.
- Knitted again. Only the figures, the `width` attribute knitr adds for
  `fig.retina`, the three edited chunks and the version stamp change; no
  number, table or sentence of the article moves, since the fit is the
  same one.
- The MOTIVE article keeps its current figures. Its own re-knit downloads
  the data and fits the model again, and #335 already tracks it for both
  articles; its correlation heatmaps show the full matrix until then.
