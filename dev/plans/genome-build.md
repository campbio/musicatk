# Spec: record the genome build of each sample (#225)

Design agreed with the maintainer on 2026-11-29 and revised after review
on 2026-12-04. The object-model decision is ADR 0005
(`dev/adr/0005-per-sample-genome-build.md`, Accepted). This change is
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
- Values are normalized with a new vectorized helper, `.normalize_build()`:
  known builds become their UCSC names (`"GRCh38"`, `"38"` and `"HG38"`
  become `"hg38"`), other strings are kept as given, `NA` stays `NA`. It
  uses `.genome_build()` for the known names. `.genome_build()` itself is
  unchanged, since `select_genome()`, `.select_rep_range()` and
  `.cosmic_build()` rely on it giving `NA` for other strings.
- `genome_build(musica)` (new generic, exported): a character vector named
  by sample, `NA` where none is recorded. A zero-length slot and an object
  saved without the slot both give `NA` for every sample.
- `genome_build(musica) <- value` (exported): one value for every sample,
  or one per sample, matched by name when named, otherwise in sample
  order. It stops when the length isn't 1 or the number of samples, or
  when the names aren't the sample names. It replaces a recorded build
  without a warning, even when annotations or tables were made with the
  old one.
- `.subset_musica_samples()` subsets the builds with the samples.
- `create_musica_from_variants()` records the BSgenome's build for every
  sample: `metadata(genome)$genome`, or else a single non-`NA` value of
  `GenomeInfoDb::genome(genome)`, or else `NA`.
- `create_musica_from_counts()` leaves the slot as `character(0)`.
- Only `create_musica_from_variants()` and `genome_build<-` write the
  slot. Functions given a build argument never record it.

## Objects saved before this change

- One internal helper adds the slot as `character(0)` to an object without
  it, detected with `methods::.hasSlot()`, and returns other objects
  unchanged.
- The `musica` replacement methods, the `validObject()` call in
  `R/class_result_collection.R` (`.store_model()`), and
  `.subset_musica_samples()` call it first, so an old object is upgraded
  the first time a musicatk function changes or subsets it. The replacement
  methods write back to the caller's object, so the upgrade sticks.
- `genome_build()` gives `NA` for every sample of an object without the
  slot, without changing it.
- `updateObject()` methods (generic re-exported by S4Vectors, no
  DESCRIPTION change) for `musica`, using the helper, and for
  `full_benchmark`, which runs `updateObject()` on its `ground_truth`.

## Resolving the build in a call

One internal helper, given the object, the argument and its name,
returns what to use or stops. It reads the object's builds through an
internal helper (`.stored_builds()`), not the exported `genome_build()`,
because `annotate_transcript_strand()` has an argument of that name.

- The object's build: the unique non-`NA` values of the stored builds.
  None means unknown; one is the build; more than one is mixed.
- The argument's build: a known build name through `.genome_build()`
  (other names have none, so the function's own "not supported" check
  rejects them); a BSgenome through `metadata()$genome`; a TxDb or GRanges
  through a single non-`NA` `GenomeInfoDb::genome()`, normalized.
  Otherwise it has none.
- Builds are compared after normalization, and only when both are builds
  `.genome_build()` knows (hg19, hg38, mm9, mm10). Other names, such as
  `"mm39"` and `"GRCm39"`, can be the same build under different names, so
  an argument is used without a check against them ("different" below
  means two different known builds).

| Argument | Object | Result |
|---|---|---|
| `NULL` | one build | use it |
| `NULL` | unknown | stop: no recorded build; pass the argument or set it with `genome_build(musica) <-` |
| `NULL` | mixed | stop: samples are on several builds (listed); subset to one build first |
| given, no build of its own | any but mixed | use it, no check |
| given | unknown | use it, no check, not recorded |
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
- `g` must be `NULL` or a BSgenome, checked before the build is resolved.
  Anything else, such as `build_standard_table(musica, "SBS96")` or
  `add_flank_to_variants(musica, 1, 2)`, stops with "`g` must be a
  BSgenome or NULL" and a hint that `modality` (or `flank_start`) is the
  third argument. `g` doesn't take build names.
- When `g` comes from the `NULL` default, the variants' chromosomes must be
  in that BSgenome. If none are (for example variants in NCBI or Ensembl
  style `"1"`, from an NCBI GRCh38 BSgenome, against UCSC hg38's
  `"chr1"`), it stops saying the naming styles differ and to pass `g`.
  The table builders don't map naming styles; that is a follow-up.
- `annotate_transcript_strand(musica, genome_build = NULL, ...)`: `NULL`
  becomes the shared build; a TxDb is checked by its genome.
- `annotate_replication_strand(musica, rep_range = NULL, ...)`: `NULL`
  becomes the shared build, which picks `rep_range` or `rep_range_hg38`; a
  tagged GRanges is checked by its genome.
- A stored build that `select_genome()` or the strand data doesn't support
  gives the existing "not supported" errors.

Results don't change for calls with a matching build. Calls with a
mismatched build now stop.

Out of scope, logged in `dev/agent-log.md` as follow-ups: build-by-build
handling of mixed objects, a function that combines `musica` objects,
making `compare_cosmic_v3()` default to the stored build, and mapping
chromosome naming styles in the table builders.

## Shiny (`inst/shiny/server.R`)

- `.rds` and `.rda` uploads go through `updateObject()`.
- After create and after upload, `vals$genome` is the samples' shared build
  (from `genome_build()`), or `NULL` when it is unknown or mixed. The
  Build Tables genome default, `default_predict_cosmic()` and the Compare
  build default already read `vals$genome`.
- `table_genome_problem()` also returns a message when the chosen genome
  differs from `vals$genome` (when that isn't `NULL`), so the hint under
  the list and the Create Table alert show a mismatch before the overwrite
  prompt.
- Comments saying uploads don't record their build are updated.

## Data

- New `data-raw/genome_build.R`: loads the 8 bundled `musica` objects
  (`musica`, `musica_annot`, `musica_sbs96`, `musica_sbs96_tiny`, `res`,
  `res_annot`, `dbs_musica`, `indel_musica`, all made with
  `select_genome("hg38")`) and `full_benchmark_example`, runs
  `updateObject()`, sets `"hg38"` on the 8 musica objects and saves them
  with the same compression as the existing scripts. The benchmark's
  `ground_truth` was made from counts, so it gets the slot with no build
  recorded, as `create_musica_from_counts()` gives. Counts and results are
  unchanged.

## Docs

- Roxygen: the new slot in the class docs; a `genome_build` page for the
  accessor and setter, with examples; the `updateObject` methods; the
  `NULL` defaults of the four functions, with one example each that uses
  the default.
- `_pkgdown.yml`: the new exports; `make site-check`.
- Vignette: one sentence where the object is created, saying it records the
  build and later steps default to it and check it. Code unchanged.
- NEWS under 2.7.34, naming each change in behavior: a build argument that
  differs from the recorded build now stops; build arguments are optional
  for objects with a recorded build; objects saved with earlier versions
  are upgraded when used, and `updateObject()` does it explicitly; the
  bundled data sets record hg38. DESCRIPTION version 2.7.34.
- `dev/agent-log.md`: the four follow-ups listed above.

## Tests

Written first; each must fail on its assertion before the code exists.

- Added to the existing `test-genome-build.R`:
  - creation from variants records `"hg38"` for every sample, named by
    sample; creation from counts gives `NA` and an empty slot.
  - the setter normalizes names, keeps other strings, recycles one value,
    matches named values by name, keeps `NA`, replaces a recorded build,
    and stops on a wrong length or wrong names.
  - validity rejects misaligned builds.
  - subsetting by counts and by annotation keeps builds aligned.
  - each of the four functions with no build argument gives the same
    result as passing `"hg38"` (or `select_genome("hg38")`).
  - each stops on a mismatched argument, on a mixed object, and on an
    unknown build with no argument; an argument without a build is used
    without a check; an argument on an object with an unknown build isn't
    recorded.
  - `build_standard_table(musica, "SBS96")` and
    `add_flank_to_variants(musica, 1, 2)` stop with the `g` type message.
  - the `NULL` default stops with the naming-style message for variants
    whose chromosomes are renamed to `"1"` style.
  - an object without the slot (simulated by removing the attribute):
    `genome_build()` gives `NA`; the setter, subsetting, and the annotate
    and build functions with an explicit build work on it and leave the
    slot in place; `updateObject()` makes it valid.
  - `updateObject()` on a `full_benchmark` whose `ground_truth` lacks the
    slot adds it.
  - the bundled `musica` objects record `"hg38"`, and the `ground_truth`
    of `full_benchmark_example` has the slot with no build.
- `test-shiny-server.R`: uploading an hg19 object sets the Build Tables
  genome to hg19; uploading an object without the slot works and leaves
  the genome unset; choosing a genome that differs from the recorded build
  gives the mismatch message from `table_genome_problem()`.
- `make test` and `make coverage` before hand-off.
