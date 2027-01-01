# musicatk: notes for coding agents

The shared development standards (r-bioc-dev-standards) load automatically
at session start in Claude Code. This file adds only what is specific to
this package. Other agents (for example through GEMINI.md) don't get them
automatically: read
https://raw.githubusercontent.com/campbio/r-bioc-dev-standards/v1/standards.md
(or the cached copy in `~/.cache/r-bioc-dev-standards/v1/`) before
starting, and follow it; those agents also aren't bound by
`.claude/settings.json`.

In Claude Code, if the standards aren't in your context at session start,
this clone has no `.claude/settings.json`, so neither the standards nor
the permission guardrails are active: stop, and ask the developer to run
`make claude-setup` in a terminal outside Claude Code (not with `!`, which
runs inside it and is refused), then restart `claude`.

## About

musicatk (MUtational SIgnature Comprehensive Analysis ToolKit) is a
Bioconductor package for discovering and analyzing mutational signatures in
cancer genomes. It extracts variants from VCF/MAF/matrix sources, builds
SBS/DBS/INS/DEL motif count tables with genomic context (including
replication and transcription strand), discovers signatures de novo or
predicts exposures against known signature sets, and supports comparison
against COSMIC v2/v3 plus clustering, UMAP, differential analysis and
visualization. A Shiny GUI in `inst/shiny` exposes the same workflow.

## Layout

- `R/class_*.R`: S4 class definitions (`musica`, `count_table`,
  `result_model`, `result_collection`, `single_benchmark`, `full_benchmark`)
- `R/load_data.R`, `R/annotate_variants.R`: variant import and annotation
- `R/standard_tables.R`, `R/table_utils.R`: motif count table construction
- `R/discovery_prediction.R`: discovery (NMF, LDA) and exposure prediction
- `R/compare_results.R`, `R/cosmic_data.R`: COSMIC v2/v3 comparison
- `R/differential_analysis.R`, `R/kmeans.R`, `R/umap.R`, `R/k_val_assit.R`:
  downstream analysis
- `R/plot_*.R`, `R/plotting.R`: visualization
- `R/benchmarking.R`: benchmarking framework
- `R/motive.R`: `motive()`, the MOTIVE model fitted jointly across modalities
  with Stan (ADR 0007); results are multimodal models (ADR 0006, 0008)
- `R/motet.R`: `motet()`, the MOTET model of processes shared by several
  modalities, with its priors (`motet_priors()`) and the rule that drops
  unused processes (`motet_pruning()`)
- `R/multimodal_inference_MCMC.R`: the inference code shared by the
  multimodal Stan models: checking settings, running Stan, alignment, chain
  selection, summaries and diagnostics. Its header describes the layout of a
  chain, and the matcher function each model supplies.
- `inst/stan/motive.stan`, `inst/stan/motet.stan`: the MOTIVE and MOTET Stan
  models
- `inst/stan/include/`: Stan code shared by the models, included with
  `#include /include/<file>.stan`
- `inst/shiny/`: Shiny app, `app.R` plus paired `ui_*.R` / `server_*.R` per
  tab. In scope for agents, under the standards' no-logic-in-the-app rule.
- `inst/extdata/`: example VCF/MAF/count-table fixtures
- `vignettes/musicatk.Rmd`: the package vignette
- `vignettes/articles/`: pkgdown-only articles (not built by R CMD check).
  An article whose code is slow is **precomputed**: `<name>.Rmd.orig` is
  the source, knitted locally into a committed `<name>.Rmd` that already
  holds the results, with its figures in `<name>-figures/`. Edit the
  `.Rmd.orig`, never the `.Rmd`; each source's header gives the knit
  command. `tutorial_motive` and `tutorial_motet` are two of these.
- `dev/agent-log.md`: findings awaiting triage into GitHub issues
- `dev/motive-validation/`, `dev/motet-validation/`: scripts (and their
  recorded output) checking `motive.stan` and `motet.stan` against the
  research models; not run by `make test`
- Compiled code: the Stan models only (ADR 0007). rstantools generates
  `src/`, `R/stanmodels.R` and `configure` from `inst/stan/*.stan`; they
  are committed and never hand-edited. After changing a `.stan` file, run
  `Rscript -e 'rstantools::rstan_config()'` to regenerate them.

**Naming.** Exported functions and arguments are snake_case (`.lintr`
enforces snake_case). Internal helpers are prefixed with `.`. Code is
indented with 2 spaces: `.lintr` sets `indentation_linter(indent = 2L)` to
match the existing code (4 spaces would report about 3,850 indentation
lints), and converting would be a separate restyling PR.

**pkgdown.** The site is `https://campbio.github.io/musicatk`, published
from the `gh-pages` branch of the `campbio` remote by `make site-deploy`,
which people run, not agents. `docs/` is the committed output of the
older scheme, where the site was copied to camplab.net by hand; it is
still in the repository and is removed in the second stage of
`dev/plans/gh-pages-site.md`, so leave it alone. Treat it as generated:
never hand-edit it, and never run `pkgdown::clean_site()` or
`pkgdown::deploy_to_branch()`. To preview one article or vignette, run
`make article FILTER=<name>`; it renders into a temporary folder and
leaves `docs/` alone.

**Known repo-hygiene issues**, tracked separately; don't fix them in
unrelated PRs:
- Duplicate pkgdown output under `docs/articles/articles/`.
- 48 committed macOS `" 2"` duplicate files, all under `docs/articles/`.
- `vignettes/ui_screenshots` (4.7 MB) and `vignettes/figures` (496 KB) ship
  in the tarball though only `vignettes/articles/` references them.

## Object model

`musica` is the primary container. Slots: `variants` (data.table),
`count_tables` (list), `sample_annotations` (data.frame), `result_list`
(SimpleList). Since v2.0.0 it also holds discovery/prediction
results, replacing the former `musica_result` class. `count_table` holds
per-sample motif counts; `result_model` / `result_collection` hold signature
results; `single_benchmark` / `full_benchmark` back `R/benchmarking.R`.

Accessors are S4 generics with replacement forms: `variants()`, `tables()`,
`samp_annot()`, `result_list()`, `sample_names()`, `signatures()`,
`exposures()`, `modality()`, and others. Use these, never `@`, outside
`R/class_*.R`.

## Tests

- `tests/testthat/` is thin: differentialanalysis, heatmap, kmeans,
  load-vcf, plotting, signatures. Coverage starts low; raise it, never let
  it drop.
- `inst/` is invisible to R CMD check, so tests and lintr are the only
  guards on the Shiny app. `make lint` covers `inst/shiny`.
- The Shiny golden path is meant to be covered by a small shinytest2 smoke
  suite in `tests/app/`, run with `make test-app`. It doesn't exist yet, so
  `make test-app` is a placeholder. Creating it needs shinytest2 in
  DESCRIPTION Suggests, which needs an ADR.
- Lint backlog: `make lint` reports about 2,150 lints. CI
  (`.github/workflows/lint.yaml`) lints only the R files a PR changes, so
  new and edited code must be clean.

## Extra make targets

The standard targets come from the shared `standards.mk` in
r-bioc-dev-standards; the Makefile holds only these extras.

- `site-check` is a standard target; see the standards.
- `test-app`: runs the shinytest2 suite (placeholder for now). Safe.
- `build`: builds the source tarball in the repo root. Ask first.
- `app`: launches the Shiny app for visual verification. Ask first.
- `style`: people only. It restyles the whole package, which conflicts
  with "styler on new files only".
- `site`, `site-deploy`: people only. Agents never build or deploy the
  pkgdown site. `site-deploy` pushes to the `campbio` remote
  (`PKGDOWN_REMOTE` overrides it).
- `clean`: people only. It deletes files.

The people-only targets are listed in the Makefile's `PEOPLE_ONLY`, so make
refuses them when run from Claude Code (in any position on the command
line), and `dev/claude-settings.json` adds deny rules for them too.

## Setup in a new worktree

- R >= 4.4.0. `NMF` is a hard Depends, not just an Import.
- Dependencies: `BiocManager::install("musicatk", dependencies = TRUE)`.
  The BSgenome hg19/hg38/mm9/mm10 and TxDb hg19/hg38 annotation packages are
  large and the first install is slow; don't reinstall them casually.
- renv is local-only: `renv/`, `renv.lock` and `.Rprofile` are gitignored,
  so there is no shared lockfile to restore. A fresh worktree uses whatever
  R library the developer's setup provides.
- Building needs a C++17 toolchain and about 3 GB of memory for each Stan
  model (about 20 s each on a recent Mac). `load_all()`, `make docs` and
  `make test` compile `src/` on first use, and again when it changes.
- `load_all()` (and so `make test` and `make test-one`) compiles at `-O0`,
  where Stan runs about 20 times slower and the `motive()` tests take
  minutes instead of seconds. Build an optimized copy once, and after each
  change to `src/`: delete the compiled objects (`src/*.o`, `src/*.so`,
  ignored by git), then run `Rscript -e 'pkgbuild::compile_dll(debug = FALSE)'`.
  `load_all()` reuses it while it is up to date. `make coverage` builds
  its own instrumented copy and stays slow.

## Related packages

None.

## Overrides

None.
