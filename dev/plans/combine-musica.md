# Spec: combine musica objects, keeping each sample's genome build (#302)

Design agreed with the maintainer on 2026-12-13. It does the second of the
follow-ups listed under the Consequences of ADR 0005
(`dev/adr/0005-per-sample-genome-build.md`); the first was done in 2.7.36
(#301). This change is devel only, as an enhancement and not a release
fix. No new ADR: the class and its slots don't change, and the function
only adds to the API.

## Problem

musicatk can't combine musica objects. Data on different builds, for
example TCGA on hg19 and PCAWG on hg38, can only be combined as count
tables through `create_musica_from_counts()`, which records no build.
Since ADR 0005 an object records one build per sample, and since #301 the
table builders and strand annotation functions handle samples on several
builds, so a combined object can be used directly once it can be made.

## Interface

```r
combine_musica(...)
```

- `...`: two or more musica objects, or a single list of them.
- Returns a new musica object.
- Lives in `R/class_musica.R`, next to the sample subsetting functions,
  and builds the slots directly there. Returns through
  `.validate_musica()`.

## Checks, in this order

1. A single list argument is unpacked. After unpacking there must be at
   least two objects; otherwise stop: "'...' must be two or more musica
   objects, or a list of them."
2. Every object must be a musica object (`methods::is(x, "musica")`);
   otherwise stop and give its position, e.g. "Argument 2 is not a musica
   object."
3. Objects saved without the `genome_build` slot are upgraded with
   `.update_musica()`.
4. A sample name in more than one object stops, naming up to three of them
   (`.some_names()`), with a hint to rename those samples in the input
   data and create the objects again. Same-named samples are usually the
   same tumour; there is no renaming function, and none is added here.
5. Count tables with the same name but different motifs etc. stop (see
   below), after the dropped-table message.

## Merging each slot

- **Sample order.** Each object's `sample_names()`, in object order. This
  is the order of every slot below.
- **Genome builds.** `.stored_builds()` of each object (`NA` where none is
  recorded), joined in sample order. If every build is `NA`, the slot is
  left empty ("not recorded"), as for `create_musica_from_counts()`;
  otherwise it holds one build per sample, named by sample. No message
  about mixed builds.
  *Added 2026-12-15, agreed with the maintainer after `/code-review`:* a
  message names the objects with samples that have variants but no
  recorded build, when other samples have one. Under ADR 0005, when one
  build is recorded, samples without one use it, so old hg19 data
  combined with hg38 data would be read on hg38 without notice. The ADR's
  rule is unchanged.
- **Variants.** `data.table::rbindlist(use.names = TRUE, fill = TRUE)` of
  each object's variants, in object order; a column in only some objects
  is `NA` in the others. `sample` becomes a factor with the combined
  sample order as levels. Objects without variants add no rows.
- **Sample annotations.** Rows stacked the same way, columns in only some
  objects filled with `NA`. A `data.frame` with row names reset and
  `Samples` a factor in the combined sample order.
- **Column classes.** *Added 2026-12-14, agreed with the maintainer:* a
  variant or annotation column whose class differs between objects stops,
  naming the column and the class in each object, and pointing to
  `variants<-` or `samp_annot<-`. `rbindlist()` would coerce it, losing
  data (a `Date` and a character date give `NA`). Integer and double,
  character and factor, and logical columns that are all `NA` in an
  object are compatible (an all-`NA` column of another class, such as
  character, would still set the class, so it is compared).
- **Count tables.** Kept only when every object has a table of that name.
  - Others are dropped with one message naming each table and the
    objects (by position) that lack it.
  - Each kept table must have, in every object, the same row names in the
    same order, and the same `annotation`, `color_variable` and
    `color_mapping`; otherwise stop, naming the table and suggesting to
    drop or rebuild it before combining.
  - The combined table has the counts side by side in sample order,
    `features` stacked with `rbindlist(fill = TRUE)`, `type` joined (both
    are per variant), and the `name` and `description` of the first
    object's table. Tables from `combine_count_tables()` are treated the
    same way.
  - *Revised 2026-12-14, agreed with the maintainer:* the `features`
    column names are not compared. A table from
    `create_musica_from_counts()` holds a one-row placeholder in
    `features` (column `annotation$motif[1]`) and a length-1 `type`, so
    requiring the same columns stopped the main use case, count-only
    objects combined with objects built from variants. Nothing reads
    `features` except `combine_count_tables()` and `show()`; the
    placeholder row is carried over, with `NA` in other columns.
- **Results.** All dropped. If any object has results, a message names
  them and says to run discovery or prediction again on the combined
  object.
- **Documented caveat** (`@details`): when count-only objects are combined
  with objects that have variants, rebuilding a table with
  `overwrite = TRUE` counts only the samples with variants, so samples
  without variants get zero counts. Not guarded against.

## Changes to other functions

*Added 2026-12-15, agreed with the maintainer after `/code-review`:*

- `.build_groups()` (`R/load_data.R`): on samples on several builds, only
  samples with no build that have rows (variants the function uses) stop
  it. Count-only samples of a combined object have none, need no
  reference, and stopped every table builder and annotation function.
- `combine_count_tables()` (`R/table_utils.R`): `features` stacked with
  `rbindlist(fill = TRUE)`, as in `combine_musica()`, so a combined table
  that holds the count-only placeholder column can be combined with
  others. Base `rbind()` stopped.

## Tests (`tests/testthat/test-class-musica.R`)

Tiny objects split from the bundled data. Each test written first and
seen failing on its assertion.

- hg19 object + hg38 object: samples in input order; variant rows stacked
  with `sample` levels in that order; `NA` for variant columns and
  annotation columns in only one object; one build per sample; the count
  table equals the tables side by side, with `features` and `type`
  stacked; the result is valid.
- A list gives the same result as `...`.
- No build recorded: the slot stays empty. Some samples without a build:
  `NA` for those.
- Errors: duplicate samples (named), a non-musica argument (position),
  fewer than two objects, a table whose motifs differ, columns whose
  classes differ (and the compatible pairs that don't stop).
- Messages: a table in only some objects is dropped; stored results are
  dropped; samples with variants but no build next to recorded builds
  (none when no build is recorded, or for count-only samples).
- A count-only object combined with a variant object: variants from the
  latter only, `NA` build for the count-only samples, the SBS96 table
  combined.
- An object without the `genome_build` slot is upgraded.
- A combined hg19 + hg38 + count-only object: `add_flank_to_variants()`
  runs, and `combine_count_tables()` combines its SBS96 with a table
  whose features have other columns.
- End to end: `build_standard_table()` on a combined hg19 + hg38 object
  gives the same SBS96 counts as building each object's table on its own
  build (the BSgenome packages the #301 tests already use).

## Docs, data and release

- Roxygen for `combine_musica()` with `@param`, `@return`, `@details`
  and a runnable example: an object from the bundled lung MAF and one
  from the melanoma VCFs (hg38), combined, then `genome_build()`.
- `_pkgdown.yml`: under "musica objects". `make docs`, `make site-check`.
- Vignette: a short "Combining musica objects" subsection after "Creating
  a musica object", with the same two objects; the text says each
  sample's build is kept, so hg19 and hg38 data can be combined. Rendered
  with `make article FILTER=musicatk` (against a scratch `load_all`, as
  `make article` uses the installed package).
- NEWS entry under 2.7.37; DESCRIPTION version 2.7.37.
- `dev/agent-log.md`: follow-up 2 marked "Filed as #302; fixed in
  2.7.37."
- ADR 0005: a dated update bullet under Consequences, as #301 added, saying
  the combining function now exists. The decision is unchanged.
- No Shiny change; exposing combining in the app would be a follow-up.

## Results

No existing results change: this only adds a function.
