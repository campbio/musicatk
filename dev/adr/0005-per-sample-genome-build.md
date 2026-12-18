# 0005. Record the genome build of each sample in the musica object

- **Status:** Accepted
- **Date:** 2026-12-04
- **Deciders:** Joshua D. Campbell (maintainer)

## Context

A `musica` object doesn't record which genome build its variants are on
(#225). `create_musica_from_variants(x, genome)` uses the BSgenome to check
reference bases and then discards it. Every later step that depends on
coordinates is given the build again, and nothing checks that it matches:
`annotate_replication_strand()`, `annotate_transcript_strand()`,
`add_flank_to_variants()` and `build_standard_table()`. Before #220, the
examples, the vignette and the Shiny app paired hg38 variants with hg19
replication strand data, and replication strand came from the wrong
coordinates without an error or a warning.

Users also combine data from different builds or species, for example older
TCGA calls on hg19 with PCAWG on hg38, or mouse with human. Today that works
only at the count level, through `create_musica_from_counts()`, and
musicatk has no function that combines `musica` objects. A record of the
build should be able to describe such an object, so it isn't redesigned
when combining is added.

Constraints:

- A new slot is an object-model change. Objects saved before it, including
  users' `.rds` files, Shiny uploads, the 8 bundled `musica` data sets and
  the ground truth of `full_benchmark_example`, lack the slot. R's `validObject()` fails on them with "slots in class
  definition but not in object", and the `musica` replacement methods call
  `validObject()`.
- No new dependency: `updateObject()` is re-exported by S4Vectors, which is
  already imported.

## Decision

We will add a slot `genome_build` to `musica`: a character vector with one
entry per sample, named by sample.

- The names are `sample_names()`, in the same order, the rule the count
  tables follow. A zero-length vector means "not recorded" and is the
  prototype, so objects made with `new("musica", ...)` stay valid. Unknown
  builds are `NA`.
- Known builds are stored by their UCSC names (`"GRCh38"` and `"38"` become
  `"hg38"`); other names are kept as given.
- `genome_build()` returns one build per sample, `NA` where none is
  recorded, including for objects without the slot. `genome_build<-` sets
  one build for every sample or one per sample.
- `create_musica_from_variants()` records the build of its BSgenome for
  every sample. `create_musica_from_counts()` records none.
- Functions that need one reference default to the build the samples
  share, and stop when an explicit build argument differs from it or when
  the samples are on several builds. They never write the build: only
  `create_musica_from_variants()` and `genome_build<-` do.
- Objects saved by older versions are upgraded when they are used: the
  replacement methods and sample subsetting add the missing slot as
  "not recorded" before they change the object. `updateObject()` methods
  for `musica` and `full_benchmark` do the same explicitly.

## Consequences

- Wrong-build annotation and table building stop with an error instead of
  returning wrong results. Calls with the right build give the same results
  as before.
- Build arguments become optional for objects with a recorded build.
- Objects saved with earlier versions keep working: they get the slot, with
  no build recorded, the first time a musicatk function changes or subsets
  them. Their build stays unknown until it is set with `genome_build<-`, so
  build arguments are still needed for them and aren't checked. The
  bundled data sets, including the ground truth of
  `full_benchmark_example`, are updated by `data-raw/genome_build.R`.
- Every function that subsets, reorders or renames samples has to keep
  `genome_build` aligned, as it already does for count tables and
  exposures.
- Mixed-build objects can be stored, but this change gives them no special
  handling: functions that need one reference stop on them. Follow-up work:
  build-by-build annotation and table building, and a function that combines
  `musica` objects and their builds.
- *Update 2026-12-11 (#301, 2.7.36):* build-by-build annotation and table
  building is done. With their build argument left out, the four functions
  that need a reference use each sample's own build when the samples are
  on several; an argument for such samples still stops, and so do samples
  with no build among several. The decision above is unchanged.
- *Update 2026-12-14 (#302, 2.7.37):* `combine_musica()` combines musica
  objects and keeps the build of each sample, recording none when no
  object records one. The decision above is unchanged.

## Alternatives considered

- **One build per object.** Simpler, but a combined object could only record
  `NA`, and supporting mixed builds later would mean changing the slot again,
  with another update path for saved objects.
- **A column in the sample annotations.** No new slot, but users replace and
  edit sample annotations (`samp_annot<-`, `add_samp_annot()`), so the build
  could be lost or changed by accident, and it would show up as if it were an
  ordinary annotation.
- **An attribute or metadata on the variants `data.table`.** data.table
  operations drop attributes, and count-only objects have no variants.
- **Requiring `updateObject()` for old objects.** The replacement methods
  would stop on an object without the slot until the user updated it. Every
  annotate, build or discovery call on a saved object would fail, only to
  add a slot that can hold nothing but "not recorded", so upgrading on use
  was chosen instead.
- **Extending `GenomeInfoDb::genome()`** as the accessor. That generic returns
  a build per chromosome; a build per sample under the same name would be
  confusing.
