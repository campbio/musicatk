# Spec: record the genome build of each sample (#225)

Design agreed with the maintainer on 2026-11-29. The object-model decision
is ADR 0005 (`dev/adr/0005-per-sample-genome-build.md`). This change is
devel only, as an enhancement and not a release fix.

## Problem

A `musica` object doesn't record which genome build its variants are on.
Each later step that depends on coordinates is given the build again, and
nothing checks it, so a wrong build silently gives wrong results (#220 was
one case). The Shiny app can't default its Build Tables genome for uploaded
objects (#295).

## Data model

- New slot `genome_build` (`character`), one entry per sample, named by
  sample. Prototype `character(0)`, which means "not recorded".
- Validity: either zero length, or names identical to `sample_names()`
  (same order), like the count tables. Values may be `NA`.
- Values are normalized with `.genome_build()`: known builds become their
  UCSC names (`"GRCh38"`, `"38"` and `"HG38"` become `"hg38"`), other
  strings are kept as given, `NA` stays `NA`.
- `genome_build(musica)` (new generic, exported): a character vector named
  by sample, `NA` where none is recorded. A zero-length slot and an object
  saved without the slot both give `NA` for every sample.
- `genome_build(musica) <- value` (exported): one value for every sample,
  or one per sample, matched by name when named, otherwise in sample
  order. It stops when the length isn't 1 or the number of samples, or
  when the names aren't the sample names.
- `.subset_musica_samples()` subsets the builds with the samples.
- `create_musica_from_variants()` records the BSgenome's build for every
  sample: `metadata(genome)$genome`, or else a single non-`NA` value of
  `GenomeInfoDb::genome(genome)`, or else `NA`.
- `create_musica_from_counts()` records nothing (`NA` per sample).

## Objects saved before this change

- An `updateObject()` method for `musica` (generic from S4Vectors, no
  DESCRIPTION change) adds the missing slot as `character(0)`.
- The `validObject()` calls in the `musica` replacement methods (and in
  `R/class_result_collection.R`, which validates a `musica`) go through a
  helper that, for an object without the slot, stops with: "This musica
  object was saved with an older version of musicatk. Update it with
  `musica <- updateObject(musica)`."
- An object without the slot is detected by the absence of the
  `genome_build` attribute.

## Resolving the build in a call

One internal helper, given the object, the argument and its name,
returns what to use or stops:

- The object's build: the unique non-`NA` values of `genome_build()`.
  None means unknown; one is the build; more than one is mixed.
- The argument's build: a build name through `.genome_build()` (other
  strings as given); a BSgenome through `metadata()$genome`; a TxDb or
  GRanges through a single non-`NA` `GenomeInfoDb::genome()`. Otherwise it
  has none.
- Builds are compared after normalization.

| Argument | Object | Result |
|---|---|---|
| `NULL` | one build | use it |
| `NULL` | unknown | stop: no recorded build; pass the argument or set it with `genome_build(musica) <-` |
| `NULL` | mixed | stop: samples are on several builds (listed); subset to one build first |
| given, no build of its own | any but mixed | use it, no check |
| given | unknown | use it, no check |
| given | same | use it |
| given | different | stop, naming both builds and both fixes |
| given | mixed | stop with the mixed message |

## Function changes

Build arguments get a `NULL` default; argument order is unchanged, so
positional calls keep working.

- `build_standard_table(musica, g = NULL, modality, ...)`: for SBS96,
  SBS192 and IND83, `NULL` becomes `select_genome()` of the shared build.
  DBS78 doesn't use `g` and gets no check. The internal `create_*_table()`
  helpers are unchanged.
- `add_flank_to_variants(musica, g = NULL, ...)`: as above.
- `annotate_transcript_strand(musica, genome_build = NULL, ...)`: `NULL`
  becomes the shared build; a TxDb is checked by its genome.
- `annotate_replication_strand(musica, rep_range = NULL, ...)`: `NULL`
  becomes the shared build, which picks `rep_range` or `rep_range_hg38`; a
  tagged GRanges is checked by its genome.
- A stored build that `select_genome()` or the strand data doesn't support
  gives the existing "not supported" errors.

Results don't change for calls with a matching build. Calls with a
mismatched build now stop.

Out of scope (follow-up issues): build-by-build handling of mixed objects,
a function that combines `musica` objects, and making
`compare_cosmic_v3()` default to the stored build.

## Shiny (`inst/shiny/server.R`)

- `.rds` and `.rda` uploads go through `updateObject()`.
- After create and after upload, `vals$genome` is the samples' shared build
  (from `genome_build()`), or `NULL` when it is unknown or mixed. The
  Build Tables genome default, `default_predict_cosmic()` and the Compare
  build default already read `vals$genome`.
- Comments saying uploads don't record their build are updated.

## Data

- New `data-raw/genome_build.R`: loads the 8 bundled `musica` objects
  (`musica`, `musica_annot`, `musica_sbs96`, `musica_sbs96_tiny`, `res`,
  `res_annot`, `dbs_musica`, `indel_musica`, all made with
  `select_genome("hg38")`), runs `updateObject()`, sets `"hg38"` and saves
  them with the same compression as the existing scripts. Counts and
  results are unchanged.

## Docs

- Roxygen: the new slot in the class docs; a `genome_build` page for the
  accessor and setter, with examples; the `updateObject` method; the
  `NULL` defaults of the four functions, with one example each that uses
  the default.
- `_pkgdown.yml`: the new exports; `make site-check`.
- Vignette: one sentence where the object is created, saying it records the
  build and later steps default to it and check it. Code unchanged.
- NEWS under 2.7.34; DESCRIPTION version 2.7.34.
- ADR 0005 added to the ADR index as Proposed.

## Tests

Written first; each must fail on its assertion before the code exists.

- `test-genome-build.R`:
  - creation from variants records `"hg38"` for every sample, named by
    sample; creation from counts gives `NA`.
  - the setter normalizes names, recycles one value, matches named values
    by name, keeps `NA`, and stops on a wrong length or wrong names.
  - validity rejects misaligned builds.
  - subsetting by counts and by annotation keeps builds aligned.
  - each of the four functions with no build argument gives the same
    result as passing `"hg38"` (or `select_genome("hg38")`).
  - each stops on a mismatched argument, on a mixed object, and on an
    unknown build with no argument; an argument without a build is used
    without a check.
  - an object without the slot (simulated by removing the attribute):
    `genome_build()` gives `NA`, a setter stops with the
    `updateObject` message, and `updateObject()` makes it valid.
  - the bundled `musica` objects record `"hg38"`.
- `test-shiny-server.R`: uploading an hg19 object sets the Build Tables
  genome to hg19; uploading an object without the slot works and leaves
  the genome unset.
- `make test` and `make coverage` before hand-off.
