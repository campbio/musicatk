# Spec: samples on several genome builds, and chromosome naming styles (#300, #301, #304)

Design agreed with the maintainer on 2026-12-11. One PR fixes all three
issues. It follows ADR 0005 (`dev/adr/0005-per-sample-genome-build.md`)
and does the first of the follow-ups listed under its Consequences. This
change is devel only, as an enhancement and not a release fix.

## Problem

- **#300.** `build_standard_table()` and `add_flank_to_variants()` pass
  the variants' chromosome names to `getSeq()` unchanged. An object
  created with an NCBI-style BSgenome (`"1"`) records hg38, so the `NULL`
  default `g` loads UCSC hg38 (`"chr1"`) and stops with the naming-style
  error. The strand annotation functions already map the names with
  `.match_seqlevels()`.
- **#301.** These four functions stop when the samples are on several
  builds: `build_standard_table()`, `add_flank_to_variants()`,
  `annotate_transcript_strand()` and `annotate_replication_strand()`.
- **#304.** The Shiny Compare tab always passes its build input, which is
  `"hg19"` for a mixed-build object, so every sample is compared to the
  GRCh37 catalogue without notice. The tab doesn't show warnings from
  `compare_cosmic_v3()`. The Build Tables tab also always passes a genome,
  so a mixed-build object would still fail there after #301.

## Decisions

- **Split the rows by build at the reference lookup only** (approach A).
  Only the step that reads the reference runs once per build, on that
  build's variant rows: `getSeq()`, or the overlap with genes or
  `rep_range`. The results go back in the original row order. Counting,
  motif checks, warnings and table building run once, as now. We are not
  splitting the musica object and merging the results (approach B):
  musicatk has no way to merge count tables, and warnings would repeat
  once per part.
- **Mixed builds work only with the `NULL` default.** An explicit `g`,
  build name, TxDb or GRanges on an object whose samples are on several
  builds still stops.
- **On a mixed-build object, samples without a build stop the call.** The
  error names them and points to `genome_build<-`. When at most one build
  is recorded, samples without a build use that build, as now.
- **Variants keep their chromosome names.** Mapped names are used only to
  read the reference, as in the strand annotation functions.

## Package code

### Helpers (`R/load_data.R`, next to `.resolve_build()`)

- `.build_groups(musica, samples, arg, arg_name)`. `samples` holds the
  sample of each variant row. It returns a list of groups, each
  `list(ref = <value to use>, build = <build name or NA>, rows = <integer
  indices into samples>)`:
  - At most one distinct recorded build (`NA` aside): one group with all
    rows, and `ref = .resolve_build(musica, arg, arg_name)`. Behaviour is
    unchanged, including every existing error.
  - Several builds and `arg` not `NULL`: stop. The message lists the
    builds and says to leave out `arg_name` to use each sample's recorded
    build, or to subset the musica object to one build.
  - Several builds and some samples with no build: stop, naming up to a
    few of those samples (with a count), and pointing to
    `genome_build(musica) <-`.
  - Otherwise: one group per build, in sorted build order, with
    `ref = build` and `rows` the rows whose sample is on it. A build with
    no rows in `samples` gets no group.
- `.genome_groups(musica, dat, g)` replaces `.resolve_genome()`. It calls
  `.build_groups(musica, dat$sample, g, "g")`, then for each group:
  - Sets `g` to the group's ref when it is a BSgenome, or else to
    `select_genome(ref)`.
  - Maps the group's chromosome names with
    `.match_seqlevels(chr, seqnames(g), <name>)`. `<name>` is
    `select_genome("hg38")` for a loaded genome, or `'g'` for a given one.
    This gives the mapping message and the error when no names match.
  - Stops, naming them, when some mapped names are still not in `g`, for
    example `"MT"`, which is never mapped. The message says to pass the
    BSgenome the object was created with as `g`. Today these names get
    `getSeq()`'s unclear error.
  - Returns `list(g, rows, chr)` per group, where `chr` holds the mapped
    names of its rows.
- `.group_seq(groups, start, end)`: for each group, runs
  `getSeq(g, chr, start[rows], end[rows], as.character = TRUE)` and
  returns a character vector in row order. `start` and `end` cover all
  rows.
- `.resolve_genome()` is removed. `.resolve_build()` is kept: it handles
  the single-build case and `compare_cosmic_v3()` doesn't use it.

### Callers

- `create_sbs96_table()`, `create_sbs192_table()`, `.classify_indels()`,
  `add_flank_to_variants()`: take the groups for the rows they use (the SBS
  rows, the SBS rows with a strand annotation, or the indels), and call
  `.group_seq()` in place of `getSeq(g, chr, ...)`.
  `.classify_indels(indels, groups)` takes each group's `seqlengths()` for
  its mapped names. Its "not found in 'g'" error is replaced by the one in
  `.genome_groups()`.
- `build_standard_table()`: calls `.genome_groups()` in place of
  `.resolve_genome()` for SBS96, SBS192 and IND83, and passes the groups
  to the builders. DBS78 doesn't use a reference and is unchanged. The
  internal builders take groups in place of `g`, and their `@param` docs
  change to match.
- `annotate_transcript_strand()`: gets `.build_groups()` for the SBS rows.
  For each group it gets the genes (from the TxDb `ref`, or the bundled
  TxDb for the build, with the existing "Please select …" error
  otherwise), maps the names with `.match_seqlevels()`, finds overlaps and
  sets the `+`/`-` gene strand for the group's rows. The flip for A/G
  reference bases, the column and the table then run once on all rows, as
  now.
- `annotate_replication_strand()`: the same, using
  `.select_rep_range(ref)` per group.

### What changes for users

- Objects on one build: identical results. The only addition is the
  mapping message when names were mapped (#300).
- NCBI-style objects with the default `g`, and mixed-build objects with
  the defaults, now work where they stopped before.

## Shiny (`inst/shiny/server.R`)

No analysis logic in the app: the package decides when the app passes
`NULL`.

- New app helper `recorded_builds(musica)`: the sorted distinct non-`NA`
  builds, next to `shared_genome()`.
- When the samples are on two or more builds, the build lists of both
  tabs get a first choice labelled `"Recorded builds (hg19, hg38)"`, with
  the value `"recorded"`, and it is selected. Objects with one build or
  none keep their current lists and defaults.
- **Compare tab (#304).** `compare_genome_build` gets that choice. For
  `"recorded"` the app passes `genome_build = NULL` to
  `compare_cosmic_v3()`, so on a mixed object the call stops with its
  "Pass 'genome_build' …" error, shown as an error alert. The call runs
  inside `withCallingHandlers()`: warnings show as
  `showNotification(..., type = "warning")` and messages as
  `showNotification(..., type = "message")`, each then muffled.
- **Build Tables tab.** `table_genome_list` gets the same choice. For
  `"recorded"`, `annotate_transcript_strand()` and
  `annotate_replication_strand()` get `NULL`, and `build_standard_table()`
  gets `g = NULL`. `table_genome_problem()` returns `NULL` for it, so it
  doesn't check the genome. If a recorded build has no strand data, the
  package's error shows as the existing alert. The hint under the list
  says each sample uses its recorded build.

## Tests (written first; each fails on its assertion)

`test-genome-build.R` or `test-tables.R`, whichever already holds the
nearest tests:

- **#300.** The bundled hg38 tiny object with its chromosomes renamed to
  `"1"` style (the renaming fixture in `test-genome-build.R`), with the
  default `g`, gives the same tables as the UCSC-named original: SBS96,
  SBS192 with both strand types, and IND83 (on the indel object). It also
  gives the same `add_flank_to_variants()` column, gives the mapping
  message, and keeps the variants' names. A variant on a name that isn't
  in the genome (`"MT"`) stops with an error naming it.
- **#301.** A mixed object: the bundled object with some samples set to
  hg19 with `genome_build<-`. Each table's counts equal those built
  separately for each build's subset, in `sample_names()` order. The same
  holds for both strand annotation columns and the flank column. An
  explicit `g` or build on the mixed object stops. Mixed builds with an
  `NA` sample stop, naming it. These tests skip when the hg19 BSgenome or
  TxDb isn't installed.

`test-shiny-server.R` (`shiny::testServer()`):

- For a mixed object, Compare offers and selects `"recorded"`, and passes
  `genome_build = NULL` to a mocked `compare_cosmic_v3()`.
- A warning and a message from `compare_cosmic_v3()` become
  notifications.
- A single-build object still selects its build in both tabs.
- Build Tables builds a table on a mixed object with the `"recorded"`
  choice, and its hint doesn't report a problem.

## Docs, data, NEWS

- Roxygen: `@param g` of `build_standard_table()` and
  `add_flank_to_variants()`, `@param genome_build` of
  `annotate_transcript_strand()`, `@param rep_range` of
  `annotate_replication_strand()`, and the naming-style `@details`, to
  cover samples on several builds and name mapping for the BSgenome. Then
  `make docs`, reverting roxygen version churn.
- NEWS under a new 2.7.36 entry, with DESCRIPTION bumped to 2.7.36.
  Results don't change for single-build objects. Calls that stopped now
  work: NCBI-style names with the default `g`, and samples on several
  builds. The Shiny Compare tab now asks for a build on mixed objects
  where it used hg19, and shows warnings and messages. Build Tables
  handles mixed objects.
- ADR 0005: a dated note under Consequences saying that build-by-build
  annotation and table building were done in #301 (2.7.36). The decision
  text is unchanged.
- `dev/agent-log.md`: mark follow-ups 1 and 4 and the 2026-12-06 Compare
  tab entry as fixed.
- Vignette and articles: check for wording that says mixed builds stop,
  and update it. No new example is needed.
- No new exports, dependencies or data.

## Verification

- `make test-one` while developing; `make test`, `make coverage`
  (coverage must not drop), `make lint`, `make check-full` and
  `make bioccheck` before hand-off.
- The UI isn't verified with a screenshot: `make app` launches the
  installed package, not this branch. The hand-off will say so, and the
  Shiny changes are covered by the `testServer()` tests.
