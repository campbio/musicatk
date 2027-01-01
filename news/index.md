# Changelog

## musicatk 2.7.48 (2027-01-01)

- The package website moves to `https://campbio.github.io/musicatk`,
  published from a `gh-pages` branch. It was copied to camplab.net by
  hand before, and that copy had not been refreshed since January 2025,
  so nothing added to the site since then had reached a reader. The old
  documentation pages under `camplab.net/musicatk/current` redirect to
  it; the landing page at `camplab.net/musicatk`, with its link to the
  hosted app, stays. The vignette, the README and `DESCRIPTION` now give
  the new address; no code or result changes.

## musicatk 2.7.47 (2026-12-31)

- [`plot_correlation()`](https://campbio.github.io/musicatk/reference/plot_correlation.md)
  gains `triangle`. With `triangle = TRUE` it draws only the half of the
  matrix below the diagonal: the other half repeats it, and the diagonal
  is 1 by construction, where it takes the strongest colour of the scale
  and pulls the eye away from the correlations that carry information.
  The fill keeps its limits of -1 to 1, so a colour means the same thing
  either way, and at least two signatures have to be plotted, since one
  leaves nothing below the diagonal. The default is unchanged.
- The MOTET article on the package website has been knitted again. Its
  figures are rendered at twice the pixel density, so they are no longer
  soft on a high-resolution screen; the panels of its epsilon plot
  follow the order of the modalities in the model rather than the
  alphabet; and its two correlation heatmaps show the half below the
  diagonal. No result in it changes.

## musicatk 2.7.46 (2026-12-30)

- New article “Mutational processes shared by several modalities with
  MOTET” on the package website fits
  [`motet()`](https://campbio.github.io/musicatk/reference/motet.md) to
  the SBS96, DBS78 and IND83 tables of the same 100 TCGA lung samples as
  the MOTIVE article, and shows how to read a process across the
  modalities: its signature in each, how its mutations divide between
  them, its activity, and its correlation with the other processes. It
  also covers pruning, including
  [`motet_reprune()`](https://campbio.github.io/musicatk/reference/motet_reprune.md).
  No existing results change.
- The main vignette now describes
  [`motive()`](https://campbio.github.io/musicatk/reference/motive.md)
  and [`motet()`](https://campbio.github.io/musicatk/reference/motet.md)
  and links to their tutorials on the website. Its own examples still
  use NMF.

## musicatk 2.7.45 (2026-12-30)

- [`motet()`](https://campbio.github.io/musicatk/reference/motet.md) now
  drops the processes that account for little of any modality, which its
  previous thresholds did not: on a 15-process fit of 100 TCGA lung
  samples it kept all 15, while the new defaults keep 10 and recover
  every process of a 6-process fit of the same data. **A fit repeated
  with the same seed will store fewer processes**, and each modality now
  stores only the processes that mark it; models already stored are not
  altered.
  `motet_pruning(min_contribution = 0.001, peak_contribution = 0.1)`
  restores the old pruning decisions exactly, though the processes keep
  their fitted numbers (below).
  - [`motet_pruning()`](https://campbio.github.io/musicatk/reference/motet_pruning.md)
    gains `min_samples`, the number of samples in which a process must
    reach `peak_contribution` to be kept on its peak alone. It defaults
    to 1, as before, so a process confined to one sample is still kept.
    Its other defaults change from 0.001 and 0.1 to 0.05 and 0.3.
- The processes of a
  [`motet()`](https://campbio.github.io/musicatk/reference/motet.md)
  model **keep the numbers they were fitted at**, so a model that
  dropped some has gaps in its labels, such as `MP1`, `MP3`, `MP4`. They
  used to be renumbered from `MP1`. `diagnostics()$pruning` gives every
  fitted process its label and says whether it was kept, and gains the
  column `peak_samples`.
- [`motet()`](https://campbio.github.io/musicatk/reference/motet.md) now
  keeps the processes it drops in `diagnostics()$unpruned`, the
  posterior means and credible intervals of every fitted process, and
  the new
  [`motet_reprune()`](https://campbio.github.io/musicatk/reference/motet_reprune.md)
  applies other thresholds to a stored model in seconds, without fitting
  it again. It can both drop processes the model stores and restore
  processes it dropped, carries over any names given with
  [`name_signatures()`](https://campbio.github.io/musicatk/reference/name_signatures.md),
  and can store the result beside the first model for comparison.
- `diagnostics()$per_parameter` of a
  [`motet()`](https://campbio.github.io/musicatk/reference/motet.md)
  model now covers every fitted process, stored or not, so a process
  [`motet_reprune()`](https://campbio.github.io/musicatk/reference/motet_reprune.md)
  restores has its R-hat and effective sample sizes. Its new column
  `stored` marks the stored processes, which alone are warned about and
  shown by `plot_diagnostics(type = "parameters")`;
  [`motet_reprune()`](https://campbio.github.io/musicatk/reference/motet_reprune.md)
  updates it and warns about R-hat as a fit at its rule would.

## musicatk 2.7.44 (2026-12-29)

- [`motive_priors()`](https://campbio.github.io/musicatk/reference/motive_priors.md)
  now reads the names of the two values of `mu` and `sigma`, so they can
  be given in either order. Before, the names were ignored:
  `sigma = c(rate = 1, shape = 3)` was silently used as shape 1 and rate
  3, and
  [`motive()`](https://campbio.github.io/musicatk/reference/motive.md)
  was fitted with the wrong prior. **Refit models whose `mu` or `sigma`
  was named in that order**, calling
  [`motive_priors()`](https://campbio.github.io/musicatk/reference/motive_priors.md)
  again, as priors saved from it hold the swapped values;
  [`fit_settings()`](https://campbio.github.io/musicatk/reference/fit_settings.md)
  shows the priors that were used. Unnamed values, values named in the
  documented order, and the defaults give the same results as before.
  - Values with any other names, such as
    `sigma = c(shape = 3, scale = 1)`, now stop with an error.

## musicatk 2.7.43 (2026-12-28)

- New function
  [`motet()`](https://campbio.github.io/musicatk/reference/motet.md)
  fits MOTET, a Bayesian model that discovers mutational processes
  shared by several modalities, such as SBS, DBS and indels. Each
  process has one activity per sample, a signature in each modality it
  touches, and a split of its mutations between the modalities. By
  default activities are modelled relative to each sample’s number of
  mutations (`offset = TRUE`). Processes that contribute too little are
  dropped after the fit, so more can be requested than expected. The
  result is a multimodal model, like that of
  [`motive()`](https://campbio.github.io/musicatk/reference/motive.md).
  No existing results change.
  - [`motet_priors()`](https://campbio.github.io/musicatk/reference/motet_priors.md)
    sets its priors, and
    [`motet_pruning()`](https://campbio.github.io/musicatk/reference/motet_pruning.md)
    the rule for dropping processes. What was dropped is listed in
    `diagnostics()$pruning`.
  - [`plot_correlation()`](https://campbio.github.io/musicatk/reference/plot_correlation.md)
    now also takes models whose processes have signatures in several
    modalities, such as those from
    [`motet()`](https://campbio.github.io/musicatk/reference/motet.md),
    and draws them as a single process-by-process matrix.

## musicatk 2.7.42 (2026-12-28)

- [`motive()`](https://campbio.github.io/musicatk/reference/motive.md)
  now leaves out NUTS chains on the 99th percentile of their split
  R-hats instead of the largest one, so **the chain it keeps, and its
  results, can change**. A chain is no longer rejected for a few slowly
  mixing parameters among thousands. `control = list(rhat_quantile = 1)`
  restores the old rule. Models already stored are not altered.
  - `diagnostics()$per_chain` gains the column `rhat`, the percentile
    used; `max_rhat` is still the largest.
    [`plot_diagnostics()`](https://campbio.github.io/musicatk/reference/plot_diagnostics.md)
    plots `rhat`, or `max_rhat` for models stored before this version.
  - A new warning names the core parameters (`mu`, `sigma` and
    `correlation`, which affect every sample) whose R-hat is above the
    threshold in the kept draws, as the percentile alone could hide
    them.

## musicatk 2.7.41 (2026-12-27)

- New article “Joint analysis of mutational modalities with MOTIVE” on
  the package website shows a full
  [`motive()`](https://campbio.github.io/musicatk/reference/motive.md)
  workflow on a curated set of 100 TCGA lung samples: building the
  SBS96, DBS78 and IND83 tables, fitting the three modalities jointly,
  assessing convergence with
  [`plot_diagnostics()`](https://campbio.github.io/musicatk/reference/plot_diagnostics.md),
  comparing the signatures to COSMIC, and interpreting the correlations
  between modalities with
  [`plot_correlation()`](https://campbio.github.io/musicatk/reference/plot_correlation.md).
  The samples are listed in `extdata/tcga_lung_100.txt` and were chosen
  by `script/tcga_lung_100.R`. No existing results change.
- New function
  [`model_ids()`](https://campbio.github.io/musicatk/reference/model_ids.md)
  lists the IDs of the models stored in a `musica` or
  `result_collection` object, so that the name needed by
  [`get_model()`](https://campbio.github.io/musicatk/reference/get_model.md)
  and the plotting functions can be looked up rather than remembered.
  With a modality it returns a character vector, and without one it
  returns a data frame of every modality and model in the result entry.

## musicatk 2.7.40 (2026-12-24)

- New functions
  [`plot_correlation()`](https://campbio.github.io/musicatk/reference/plot_correlation.md)
  and
  [`plot_diagnostics()`](https://campbio.github.io/musicatk/reference/plot_diagnostics.md)
  plot a multimodal model, such as one from
  [`motive()`](https://campbio.github.io/musicatk/reference/motive.md).
  [`plot_correlation()`](https://campbio.github.io/musicatk/reference/plot_correlation.md)
  draws the correlation between signatures, one block for each pair of
  modalities, and marks those whose credible interval excludes 0 (or,
  with `credible_only = TRUE`, greys out the rest); `cluster = TRUE`
  orders the signatures of each modality by clustering.
  [`plot_diagnostics()`](https://campbio.github.io/musicatk/reference/plot_diagnostics.md)
  plots a summary of each chain, the log posterior trace of each chain,
  or R-hat and effective sample size by parameter group.
  - [`motive()`](https://campbio.github.io/musicatk/reference/motive.md)
    NUTS fits now also store each chain’s log posterior trace, warmup
    included, as `diagnostics()$lp_trace`, which
    `plot_diagnostics(type = "trace")` uses. No existing results change.

## musicatk 2.7.39 (2026-12-23)

- New function
  [`motive()`](https://campbio.github.io/musicatk/reference/motive.md)
  fits MOTIVE, a Bayesian model that discovers signatures in several
  modalities at once, such as SBS, DBS and indels, with each sample’s
  exposures correlated across all signatures of all modalities
  ([\#312](https://github.com/campbio/musicatk/issues/312)). It runs
  Stan’s NUTS sampler or, for quick exploration only, variational
  inference (ADVI), which often misses signatures with this model; it
  aligns signatures within and between chains, keeps the best chain or
  pools the chains that agree with it, and stores posterior means,
  credible intervals, diagnostics and settings as a multimodal model
  (ADR 0006).
  [`motive_priors()`](https://campbio.github.io/musicatk/reference/motive_priors.md)
  sets its priors. No existing results change.
  - musicatk now contains compiled code: the Stan model, built when the
    package is installed (ADR 0007). Installing from source needs a C++
    toolchain and takes a few minutes longer.
  - `multimodal_model` gains a `draws` slot, filled by
    `motive(keep_draws = TRUE)` and read with
    [`posterior_draws()`](https://campbio.github.io/musicatk/reference/posterior_draws.md);
    sample subsetting and
    [`name_signatures()`](https://campbio.github.io/musicatk/reference/name_signatures.md)
    keep it in step (ADR 0008).
    [`add_multimodal_result()`](https://campbio.github.io/musicatk/reference/add_multimodal_result.md)
    gains a `draws` argument. Objects saved with 2.7.38 work unchanged;
    [`updateObject()`](https://rdrr.io/pkg/BiocGenerics/man/updateObject.html)
    adds the slot.

## musicatk 2.7.38 (2026-12-21)

- New class `multimodal_model` and function
  [`add_multimodal_result()`](https://campbio.github.io/musicatk/reference/add_multimodal_result.md)
  to store models fitted jointly on several modalities, such as SBS, DBS
  and indels, for the upcoming MOTIVE model
  ([\#309](https://github.com/campbio/musicatk/issues/309), ADR 0006).
  Each modality’s signatures and exposures are an ordinary model under
  the same model ID, so plotting, COSMIC comparison, clustering, UMAP
  and differential analysis work on each modality as before. The joint
  parameters, such as correlations between signatures of different
  modalities, are read with
  [`get_multimodal()`](https://campbio.github.io/musicatk/reference/get_multimodal.md),
  [`other_parameters()`](https://campbio.github.io/musicatk/reference/other_parameters.md),
  [`sample_parameters()`](https://campbio.github.io/musicatk/reference/sample_parameters.md),
  [`credible_intervals()`](https://campbio.github.io/musicatk/reference/credible_intervals.md),
  [`signature_map()`](https://campbio.github.io/musicatk/reference/signature_map.md),
  [`diagnostics()`](https://campbio.github.io/musicatk/reference/diagnostics.md)
  and
  [`fit_settings()`](https://campbio.github.io/musicatk/reference/fit_settings.md).
  - Replacing one modality of a multimodal model on its own, with
    [`discover_signatures()`](https://campbio.github.io/musicatk/reference/discover_signatures.md),
    [`predict_exposure()`](https://campbio.github.io/musicatk/reference/predict_exposure.md)
    or
    [`add_result()`](https://campbio.github.io/musicatk/reference/add_result.md)
    and `overwrite = TRUE`, stops; replace the whole multimodal model.
  - [`name_signatures()`](https://campbio.github.io/musicatk/reference/name_signatures.md)
    on a modality of a multimodal model keeps the joint model’s
    signature map in step. Subsetting samples also subsets the joint
    model’s per-sample parameters, and the exposure credible intervals
    of any model.
  - Objects saved with earlier versions work unchanged;
    [`updateObject()`](https://rdrr.io/pkg/BiocGenerics/man/updateObject.html)
    adds the new slot.

## musicatk 2.7.37 (2026-12-14)

- New function
  [`combine_musica()`](https://campbio.github.io/musicatk/reference/combine_musica.md)
  combines two or more musica objects into one, keeping the genome build
  recorded for each sample
  ([\#302](https://github.com/campbio/musicatk/issues/302), ADR 0005).
  Data called on different builds, such as hg19 and hg38, can then be
  annotated, counted and analyzed together, as each sample’s own build
  is used. No existing results change.
  - The samples are kept in the order given. Sample names must be unique
    across the objects; samples in more than one object stop the
    function.
  - Variants and sample annotations are stacked, with `NA` for columns
    that only some objects have. A column whose class differs between
    objects, such as a date in one and text in another, stops the
    function; integer and double numbers, and text and factors, can be
    combined.
  - Count tables that every object has are combined, and must have the
    same motifs and colors in each. Tables that only some objects have,
    and all stored results, are dropped, with a message.
  - Samples of an object with no recorded build, such as one saved
    before 2.7.34, have no build in the combined object either. When the
    other samples are on one build, the functions that need a genome use
    it for them too, so a message names such objects; set their build
    with `genome_build<-` if it differs.
- For samples on several genome builds, samples with no recorded build
  stop
  [`build_standard_table()`](https://campbio.github.io/musicatk/reference/build_standard_table.md),
  [`add_flank_to_variants()`](https://campbio.github.io/musicatk/reference/add_flank_to_variants.md),
  [`annotate_transcript_strand()`](https://campbio.github.io/musicatk/reference/annotate_transcript_strand.md)
  and
  [`annotate_replication_strand()`](https://campbio.github.io/musicatk/reference/annotate_replication_strand.md)
  only when they have variants that the function uses
  ([\#302](https://github.com/campbio/musicatk/issues/302)). Before, any
  sample without a build stopped them, including count-only samples from
  [`create_musica_from_counts()`](https://campbio.github.io/musicatk/reference/create_musica_from_counts.md)
  combined with variant data, which need no genome.
- [`combine_count_tables()`](https://campbio.github.io/musicatk/reference/combine_count_tables.md)
  combines tables whose per-variant features have different columns,
  such as a table from
  [`combine_musica()`](https://campbio.github.io/musicatk/reference/combine_musica.md)
  that holds count-only samples, filling the missing columns with `NA`
  ([\#302](https://github.com/campbio/musicatk/issues/302)). Before, it
  stopped with an
  [`rbind()`](https://rdrr.io/pkg/BiocGenerics/man/cbind.html) error.

## musicatk 2.7.36 (2026-12-11)

- Samples recorded on several genome builds can be annotated and counted
  without subsetting them first
  ([\#301](https://github.com/campbio/musicatk/issues/301)).
  [`build_standard_table()`](https://campbio.github.io/musicatk/reference/build_standard_table.md),
  [`add_flank_to_variants()`](https://campbio.github.io/musicatk/reference/add_flank_to_variants.md),
  [`annotate_transcript_strand()`](https://campbio.github.io/musicatk/reference/annotate_transcript_strand.md)
  and
  [`annotate_replication_strand()`](https://campbio.github.io/musicatk/reference/annotate_replication_strand.md),
  with their build argument left out, read each sample’s variants from
  the genome, transcript data or replication strand data of its own
  build, and give one table or annotation column for all samples.
  Results don’t change for samples on one build.
  - A build argument, or a BSgenome, TxDb or GRanges, for samples on
    several builds still stops: leave it out to use each sample’s build.
  - When the samples are on several builds, samples with no recorded
    build stop these functions. Record their build with
    `genome_build<-`. When the samples are on one build, samples without
    one use it, as before.
- [`build_standard_table()`](https://campbio.github.io/musicatk/reference/build_standard_table.md)
  and
  [`add_flank_to_variants()`](https://campbio.github.io/musicatk/reference/add_flank_to_variants.md)
  map the variants’ chromosome names to the naming style of the genome,
  with a message, as the strand annotation functions already did
  ([\#300](https://github.com/campbio/musicatk/issues/300)). An object
  created with an NCBI-style BSgenome, such as
  `BSgenome.Hsapiens.NCBI.GRCh38` (`"1"`), now works with the default
  UCSC genome (`"chr1"`) instead of stopping. The variants keep their
  names. Chromosome names still missing from the genome after mapping,
  such as `"MT"`, stop with an error that names them.
- Shiny app: for samples on several builds, the Compare tab’s and the
  Build Tables tab’s build lists start at “Recorded builds”, which uses
  each sample’s recorded build
  ([\#304](https://github.com/campbio/musicatk/issues/304),
  [\#301](https://github.com/campbio/musicatk/issues/301)). Before, the
  Compare tab compared such samples to the GRCh37 catalogue without
  saying so; it now asks for a build, as
  [`compare_cosmic_v3()`](https://campbio.github.io/musicatk/reference/compare_cosmic_v3.md)
  does. Its warnings, such as for a build other than the recorded one,
  and messages are shown as notifications.

## musicatk 2.7.35 (2026-12-06)

- [`compare_cosmic_v3()`](https://campbio.github.io/musicatk/reference/compare_cosmic_v3.md)’s
  `genome_build` now defaults to `NULL`, the build recorded for the
  samples, as for the other functions with a build argument
  ([\#299](https://github.com/campbio/musicatk/issues/299), ADR 0005).
  Results change for calls that leave out `genome_build` on samples
  recorded as hg38, including the bundled data sets: they are compared
  to the GRCh38 catalogue, where before the default was hg19 (GRCh37).
  - When no build is recorded, as for objects from
    [`create_musica_from_counts()`](https://campbio.github.io/musicatk/reference/create_musica_from_counts.md),
    or the recorded build has no COSMIC catalogue, such as mm10, hg19 is
    used as before, with a message.
  - Samples recorded on several builds stop unless `genome_build` is
    given.
  - The v3.0 SBS and DBS catalogues are GRCh37 only, so
    `cosmic_version = "3.0"` compares samples recorded as hg38 to them,
    with a message, and gives the same results as before.
  - Unlike the other functions, which stop, a given build that differs
    from the recorded one is used, with a warning.
  - The Indel catalogue is the same for every build, so Indel
    comparisons don’t use the recorded build.

## musicatk 2.7.34 (2026-12-04)

- A musica object records the genome build of each sample
  ([\#225](https://github.com/campbio/musicatk/issues/225), ADR 0005).
  Results don’t change for calls with the right build; calls with a
  build other than the recorded one now stop.
  - [`create_musica_from_variants()`](https://campbio.github.io/musicatk/reference/create_musica_from_variants.md)
    records the build of its BSgenome for every sample.
    [`genome_build()`](https://campbio.github.io/musicatk/reference/genome_build.md)
    gets the builds, named by sample, and `genome_build<-` sets them.
    Known builds are stored by their UCSC names, so “GRCh38” is stored
    as “hg38”.
    [`create_musica_from_counts()`](https://campbio.github.io/musicatk/reference/create_musica_from_counts.md)
    records no build.
  - The build arguments of
    [`build_standard_table()`](https://campbio.github.io/musicatk/reference/build_standard_table.md),
    [`add_flank_to_variants()`](https://campbio.github.io/musicatk/reference/add_flank_to_variants.md),
    [`annotate_transcript_strand()`](https://campbio.github.io/musicatk/reference/annotate_transcript_strand.md)
    and
    [`annotate_replication_strand()`](https://campbio.github.io/musicatk/reference/annotate_replication_strand.md)
    are now optional, and default to the build recorded for the samples.
    A given build, or a BSgenome, TxDb or GRanges on a build, that
    differs from the recorded one stops with an error; builds are
    compared when both are hg19, hg38, mm9 or mm10, by any of their
    names, including NCBI patch releases such as GRCh38.p14. Before, a
    wrong build gave wrong results silently. Samples on several builds
    stop these functions, and so does a missing build when none is
    recorded.
  - The `g` argument of
    [`build_standard_table()`](https://campbio.github.io/musicatk/reference/build_standard_table.md)
    and
    [`add_flank_to_variants()`](https://campbio.github.io/musicatk/reference/add_flank_to_variants.md)
    must be a BSgenome or `NULL`. A call that leaves out `g` but passes
    the next arguments by position, such as
    `build_standard_table(musica, "SBS96")`, stops and says to name
    them.
  - Objects saved with earlier versions don’t record a build. They are
    updated, with no build recorded, the first time a musicatk function
    changes or subsets them, and
    [`updateObject()`](https://rdrr.io/pkg/BiocGenerics/man/updateObject.html)
    updates them explicitly, including the ground truth of a
    `full_benchmark`. Update one before saving it unchanged with
    [`saveRDS()`](https://rdrr.io/pkg/BiocGenerics/man/saveRDS.html).
  - The bundled musica data sets record hg38. Their counts and results
    are unchanged.
  - In the Shiny app, uploaded objects are updated, and the Build Tables
    genome list, the Predict tab’s default COSMIC set and the Compare
    tab’s default build follow an uploaded object’s recorded build. For
    the bundled objects, uploaded, the defaults change from GRCh37 to
    GRCh38. The Build Tables hint and the Create Table alert say when
    the chosen genome isn’t the recorded build, before asking to
    overwrite a table.

## musicatk 2.7.33 (2026-11-27)

- Shiny app fixes. Tables built with the default genome, and the Predict
  and Compare defaults after an upload, can change.
  - The Build Tables tab’s reference genome list starts at the genome
    the musica object was created with on the import tab. Before, it
    always started at hg38, so a table built from hg19, mm9 or mm10
    variants without changing the list used the hg38 sequence, and for
    hg19 the hg38 transcript or replication strand data. For an uploaded
    musica object, whose build isn’t recorded, the list starts at hg38
    as before. The list offers the builds from
    [`supported_genomes()`](https://campbio.github.io/musicatk/reference/supported_genomes.md),
    like the import tab’s list
    ([\#295](https://github.com/campbio/musicatk/issues/295)).
  - Uploading a musica object clears the genome of an object created
    earlier in the session. Before, an upload after creating an hg38
    object kept hg38 as the default for the Predict tab’s COSMIC set and
    the Compare tab’s genome build; they now use their defaults for an
    unknown build, GRCh37 and hg19, as they do when an object is
    uploaded first
    ([\#295](https://github.com/campbio/musicatk/issues/295)).

## musicatk 2.7.32 (2026-11-25)

- Shiny app fixes; results don’t change.
  - Create Table asks before replacing an existing DBS78 or IND83 table.
    Before, choosing DBS or Indel replaced the table without asking,
    because the app looked for tables named “DBS” and “Indel”
    ([\#291](https://github.com/campbio/musicatk/issues/291)).
  - The import tab’s genome list offers only hg19, hg38, mm9 and mm10,
    the builds
    [`select_genome()`](https://campbio.github.io/musicatk/reference/select_genome.md)
    loads, as listed by
    [`supported_genomes()`](https://campbio.github.io/musicatk/reference/supported_genomes.md).
    Before, it also offered hg18 and every
    [`BSgenome::available.genomes()`](https://rdrr.io/pkg/BSgenome/man/available.genomes.html)
    build, and choosing one of those ended the session. An error while
    creating the musica object is now shown as an alert instead of
    ending the session, and its warnings are shown as notifications
    ([\#292](https://github.com/campbio/musicatk/issues/292)).
  - The Build Tables tab says under the reference genome list when the
    selected table needs another genome, such as hg19 or hg38 for the
    SBS192 strand tables, before Create Table is clicked
    ([\#293](https://github.com/campbio/musicatk/issues/293)).

## musicatk 2.7.31 (2026-11-25)

- New
  [`supported_genomes()`](https://campbio.github.io/musicatk/reference/supported_genomes.md)
  lists the genome builds that can be given by name: those
  [`select_genome()`](https://campbio.github.io/musicatk/reference/select_genome.md)
  loads, or with `strand_type`, those with bundled transcript or
  replication strand data (hg19 and hg38)
  ([\#227](https://github.com/campbio/musicatk/issues/227)).
- [`annotate_transcript_strand()`](https://campbio.github.io/musicatk/reference/annotate_transcript_strand.md)
  accepts the same build names as
  [`select_genome()`](https://campbio.github.io/musicatk/reference/select_genome.md),
  [`annotate_replication_strand()`](https://campbio.github.io/musicatk/reference/annotate_replication_strand.md)
  and
  [`compare_cosmic_v3()`](https://campbio.github.io/musicatk/reference/compare_cosmic_v3.md):
  any case, and `"GRCh37"`/`"GRCh38"`. Before, it took only `"19"`,
  `"hg19"`, `"38"` and `"hg38"`, so `"HG38"` or `"GRCh38"` gave an error
  ([\#223](https://github.com/campbio/musicatk/issues/223)). All four
  now share one build-name parser.
  [`select_genome()`](https://campbio.github.io/musicatk/reference/select_genome.md)
  given more than one build gives its own error instead of “the
  condition has length \> 1”. Results don’t change.
- The “Overwriting counts table” warning from
  [`build_standard_table()`](https://campbio.github.io/musicatk/reference/build_standard_table.md)
  and the other table builders now has class
  `musicatk_overwrite_warning`, so it can be handled apart from other
  warnings.
- Shiny app fixes; results don’t change.
  - Create Table checks the reference genome before asking whether to
    overwrite an existing table. Choosing mm9 or mm10 with an SBS192
    strand table shows an alert that it needs hg19 or hg38; before, the
    app first asked to overwrite and then failed
    ([\#227](https://github.com/campbio/musicatk/issues/227)).
  - Warnings from building a table, such as variants with motifs that
    weren’t counted, are shown as notifications. Before, the app didn’t
    show them ([\#223](https://github.com/campbio/musicatk/issues/223)).
    Replacing a table the user chose to overwrite doesn’t add one.

## musicatk 2.7.30 (2026-11-24)

- [`add_samp_annot()`](https://campbio.github.io/musicatk/reference/add_samp_annot.md)
  gains `convert = FALSE`. With `convert = TRUE`, character columns
  other than `sample_column` are converted to logical, integer, numeric
  or character with
  [`type.convert()`](https://rdrr.io/r/utils/type.convert.html), as
  [`read.table()`](https://rdrr.io/r/utils/read.table.html) does. Use it
  on a table read with `colClasses = "character"`, which keeps sample
  names such as `"001"` as they are in the file
  ([\#287](https://github.com/campbio/musicatk/issues/287)).
- Shiny app: uploaded sample annotations keep sample names that look
  like numbers. Before, the file was read with
  [`read.delim()`](https://rdrr.io/r/utils/read.table.html), which read
  `"001"` as 1, so those samples didn’t match and got `NA`, with a
  notification, or the upload failed when none matched
  ([\#287](https://github.com/campbio/musicatk/issues/287)). The other
  columns get the same types as before. Spaces around fields, such as
  after a comma, are now dropped from every column; before, only fields
  read as numbers lost them.

## musicatk 2.7.29 (2026-11-23)

- New
  [`add_samp_annot()`](https://campbio.github.io/musicatk/reference/add_samp_annot.md)
  adds the columns of an annotation table, such as one read from a file,
  as sample annotations. Rows are matched to
  [`sample_names()`](https://campbio.github.io/musicatk/reference/sample_names.md)
  by the names in `sample_column`, so they can be in any order. Rows for
  other samples are ignored, and samples without a row get `NA`, with a
  warning. The vignette and the
  [`subset_musica_by_annotation()`](https://campbio.github.io/musicatk/reference/subset_musica_by_annotation.md)
  example use it in place of
  [`match()`](https://rdrr.io/pkg/BiocGenerics/man/match.html)
  ([\#211](https://github.com/campbio/musicatk/issues/211)).
- Shiny app: uploading sample annotations matches the rows to the
  samples by name, using
  [`add_samp_annot()`](https://campbio.github.io/musicatk/reference/add_samp_annot.md),
  and samples without a row are listed in a notification
  ([\#211](https://github.com/campbio/musicatk/issues/211)). Before, the
  rows were sorted by sample name and added by position. Since 2.7.2,
  which checks that the samples stay in order, the upload failed with an
  alert whenever the samples weren’t already sorted; before that, it
  gave those samples the wrong annotations.

## musicatk 2.7.28 (2026-11-23)

- **[`discover_signatures()`](https://campbio.github.io/musicatk/reference/discover_signatures.md)
  and
  [`predict_exposure()`](https://campbio.github.io/musicatk/reference/predict_exposure.md)
  stop with an error when `model_id` is already a model in that
  `result_name` and `modality`, and
  [`add_result()`](https://campbio.github.io/musicatk/reference/add_result.md)
  does too.** Before, the first two stored the model as `<model_id>.1`,
  `.2` and so on, with a message, so a model couldn’t be replaced, and
  [`add_result()`](https://campbio.github.io/musicatk/reference/add_result.md)
  replaced it silently
  ([\#122](https://github.com/campbio/musicatk/issues/122)). Rerunning
  one of them with the same ID, including the default ID such as
  `"lda3"`, now needs another `model_id` or `overwrite = TRUE`. All
  three gain `overwrite = FALSE` as their last argument:
  `overwrite = TRUE` replaces the model, keeping its place among the
  others. The ID is checked before fitting, so a clash fails at once.
  [`generate_result_grid()`](https://campbio.github.io/musicatk/reference/generate_result_grid.md),
  [`auto_predict_grid()`](https://campbio.github.io/musicatk/reference/auto_predict_grid.md),
  [`combine_predict_grid()`](https://campbio.github.io/musicatk/reference/combine_predict_grid.md)
  and
  [`predict_and_benchmark()`](https://campbio.github.io/musicatk/reference/predict_and_benchmark.md)
  still add `.1`, `.2` and so on to IDs already used.
- Shiny app fixes; results don’t change.
  - Discover and Predict ask for another model ID when the one entered
    is already used in that result list entry and modality. Before, the
    app meant to ask whether to overwrite, but the prompt never showed:
    the package stored the model under another ID, and the app listed it
    under the one entered, so the new model couldn’t be selected
    ([\#282](https://github.com/campbio/musicatk/issues/282)).
  - An error in Discover or Predict, such as predicting with DBS
    signatures on an SBS96 table, is shown in an alert instead of ending
    the session. Nothing is stored, and the “completed” notification is
    not shown ([\#283](https://github.com/campbio/musicatk/issues/283)).

## musicatk 2.7.27 (2026-11-23)

- Shiny app fixes; results don’t change.
  - Discover, Predict and Compare Signatures check their inputs without
    ending the session when an input hasn’t been shown yet, and show the
    message for what is missing
    ([\#278](https://github.com/campbio/musicatk/issues/278)). So do
    “Group By” and “Color By” set to annotation in Data Visualization.
  - Discover accepts 10 or more signatures. Before, the number was
    compared as text, so “10” was rejected with “Must specify 2 or more
    signatures.”. It also asks for 2 or more samples consistently;
    before, a table with exactly 2 samples got the “2 or more samples”
    message whenever another input was missing.
  - Discover asks for a number of random starts of 1 or more, and
    Compare Signatures for a threshold from 0 to 1, when what’s entered
    isn’t one. Before, text such as “ten” passed the check and failed
    later.
  - Message wording: Combine asks for “a name for the combined table”
    (it said “result object”), and “Disocvery” is spelled “Discovery”.
  - Combining fewer than two count tables says “You must select two or
    more tables to combine.”, and comparing results with an empty
    threshold asks for one; before, neither message was shown
    ([\#277](https://github.com/campbio/musicatk/issues/277)).
  - When combining count tables fails, for example because a table with
    that name exists, the app no longer also says “Table created.”
    ([\#279](https://github.com/campbio/musicatk/issues/279)).
  - The alerts shown when a tab isn’t ready yet are styled as errors,
    and their text is fixed: missing spaces, “muscia”, an unclosed
    quote, and tab names that didn’t match the sidebar (“Import Musica”,
    “Discover”)
    ([\#280](https://github.com/campbio/musicatk/issues/280)).
  - Validation messages in Combine, Discover, Predict and Compare
    Signatures are cleared once the inputs are complete.
  - `inst/shiny/server_tables.R` is removed. Nothing sourced it, and its
    `add_tables()` was an outdated copy of the one in `server.R`
    ([\#226](https://github.com/campbio/musicatk/issues/226),
    [\#275](https://github.com/campbio/musicatk/issues/275)).

## musicatk 2.7.26 (2026-11-22)

- `inst/shiny/server.R`, the Shiny app’s server code, now passes lintr
  ([\#257](https://github.com/campbio/musicatk/issues/257)). Almost all
  the changes are formatting, and the app’s results don’t change. Two
  small fixes came with them. Comparing results before a result list is
  selected shows the “Please select a result object” message instead of
  ending the session (`||` instead of `|`). If every file is removed
  from the import table, it shows an empty table instead of a “differing
  number of rows” error ([`seq_len()`](https://rdrr.io/r/base/seq.html)
  instead of [`seq()`](https://rdrr.io/r/base/seq.html)).

## musicatk 2.7.25 (2026-11-22)

- [`annotate_transcript_strand()`](https://campbio.github.io/musicatk/reference/annotate_transcript_strand.md)
  and
  [`annotate_replication_strand()`](https://campbio.github.io/musicatk/reference/annotate_replication_strand.md)
  map chromosome names that aren’t in the TxDb or `rep_range` to its
  naming style, so Ensembl-style variants (`"1"`) are annotated against
  the bundled UCSC-style data (`"chr1"`), and the reverse
  ([\#230](https://github.com/campbio/musicatk/issues/230)). Before
  (since 2.7.24), they stopped with an error. Names are mapped one by
  one with
  [`GenomeInfoDb::mapSeqlevels()`](https://rdrr.io/pkg/GenomeInfoDb/man/seqlevelsStyle.html),
  so variants with mixed styles are annotated too, and a message says
  how many were mapped. The variants keep their names. Mitochondrial
  names are not mapped, because GRCh37 `"MT"` and hg19 `"chrM"` are
  different sequences. If no chromosome name matches, even after
  mapping, they still stop with the error. **Strand annotations and
  tables change for variants whose chromosome names are styled
  differently from the reference**: before 2.7.24 they were all `NA`,
  and in 2.7.24 they gave an error. For matching names, nothing changes.

## musicatk 2.7.24 (2026-11-22)

- [`annotate_transcript_strand()`](https://campbio.github.io/musicatk/reference/annotate_transcript_strand.md)
  and
  [`annotate_replication_strand()`](https://campbio.github.io/musicatk/reference/annotate_replication_strand.md)
  stop with an error when none of the variants’ chromosome names are in
  the TxDb or `rep_range`, as happens when their naming styles differ
  (for example `"1"` against `"chr1"`). The error shows example names
  from both and suggests
  [`GenomeInfoDb::seqlevelsStyle()`](https://rdrr.io/pkg/GenomeInfoDb/man/seqlevelsStyle.html).
  Before, every SBS was left without a strand, the table was all zeros,
  and the only sign was a GenomicRanges warning that the objects had no
  sequence levels in common
  ([\#230](https://github.com/campbio/musicatk/issues/230)). Variants on
  some chromosomes that aren’t in the reference, such as chrM or
  unplaced contigs, are still left without a strand, with no error. In
  the Shiny app, the error is shown in an alert when an SBS192 table is
  created, instead of ending the session.
- The vignette and the TCGA tutorials describe the SBS192_Trans strands
  as transcribed/untranscribed; before, they said
  translated/untranslated
  ([\#231](https://github.com/campbio/musicatk/issues/231)).

## musicatk 2.7.23 (2026-11-21)

- [`create_musica_from_counts()`](https://campbio.github.io/musicatk/reference/create_musica_from_counts.md)
  loads IND83 count tables, with `variant_class = "IND83"` (or `"ID83"`,
  `"ID"`, `"indel"` and the other indel aliases); before, it stopped
  with “Not yet supported.”
  ([\#239](https://github.com/campbio/musicatk/issues/239)). Rows are
  matched by name, and the ID83 names written by
  SigProfilerMatrixGenerator are accepted: `1:Del:C:0` is read as
  `DEL_C_1_0`, `2:Ins:R:5` as `INS_repeats_2_5+` and `5:Del:M:5` as
  `DEL_MH_5+_5+`. The table has the same motifs, annotation and colours
  as one from `build_standard_table(..., "IND83")`. An unknown
  `variant_class` now gets an error that lists `"SBS96"`, `"DBS78"` and
  `"IND83"`; before, it said only SBS and DBS were supported.

## musicatk 2.7.22 (2026-11-20)

- IND83 tables bin each indel as if it were left-aligned, so an indel in
  a repeat or a microhomology gets the same bin at any of the positions
  it can be written at
  ([\#235](https://github.com/campbio/musicatk/issues/235)). Before, an
  indel written mid-repeat could get another bin: inserting `CA` after
  the first `A` of `GG ACACACAC TT` was counted as `INS_repeats_2_3`
  instead of `INS_repeats_2_4`, and a deletion with its microhomology
  split between the two sides as `DEL_MH_4_1` instead of `DEL_MH_4_2`.
  The variants themselves are not changed. **IND83 counts change for
  indels written mid-repeat**; left-aligned and right-aligned
  (HGVS-style) indels keep their bins, and the bundled data don’t
  change. SigProfilerMatrixGenerator bins an indel at the position it is
  given, so the two give the same bins for left-aligned indels (for
  example from `bcftools norm`) but can differ for indels written
  mid-repeat.

## musicatk 2.7.21 (2026-11-18)

- [`k_select()`](https://campbio.github.io/musicatk/reference/k_select.md)
  clusters the samples as
  [`cluster_exposure()`](https://campbio.github.io/musicatk/reference/cluster_exposure.md)
  does, so a k chosen with it suits the clustering it is meant for
  ([\#248](https://github.com/campbio/musicatk/issues/248)). It gains
  `dis.method` (default `"euclidean"`) and `hc.method` (default
  `"ward.D"`), with the same options and restrictions as in
  [`cluster_exposure()`](https://campbio.github.io/musicatk/reference/cluster_exposure.md),
  and `clust.method = "fanny"`. “wss” and “silhouette” are computed from
  the chosen dissimilarity; before,
  [`k_select()`](https://campbio.github.io/musicatk/reference/k_select.md)
  always used Euclidean distance. For “fanny”, `n` is lowered, with a
  message, to half the number of samples minus one, the most
  [`cluster::fanny()`](https://rdrr.io/pkg/cluster/man/fanny.html)
  allows. **With the default arguments, “hclust” and “hkmeans” use Ward
  linkage `"ward.D"`, as
  [`cluster_exposure()`](https://campbio.github.io/musicatk/reference/cluster_exposure.md)
  does, instead of factoextra’s `"ward.D2"`, so their plots can
  change**; “kmeans”, “pam” and “clara” plots don’t.
  [`cluster_exposure()`](https://campbio.github.io/musicatk/reference/cluster_exposure.md)
  results don’t change.
- [`cluster_exposure()`](https://campbio.github.io/musicatk/reference/cluster_exposure.md)
  and
  [`k_select()`](https://campbio.github.io/musicatk/reference/k_select.md)
  no longer accept `dis.method = "jaccard"` with
  `method`/`clust.method = "clara"`, and stop with an error that
  suggests “pam”, “fanny” or “hclust”, which accept jaccard.
  `cluster::clara(metric = "jaccard")` (cluster 2.1.8.2) can crash R on
  ordinary data, and
  [`k_select()`](https://campbio.github.io/musicatk/reference/k_select.md)
  with “gap_stat” ran it on many simulated datasets. Before, with
  `res_annot`,
  [`cluster_exposure()`](https://campbio.github.io/musicatk/reference/cluster_exposure.md)
  stopped with a `dimnames` error at `nclust = 6`.
- [`exposure_differential_analysis()`](https://campbio.github.io/musicatk/reference/exposure_differential_analysis.md)
  accepts factors for `group1` and `group2`, such as values taken from a
  factor annotation; before, they stopped with “must be character
  vectors” ([\#249](https://github.com/campbio/musicatk/issues/249)).
- [`exposure_differential_analysis()`](https://campbio.github.io/musicatk/reference/exposure_differential_analysis.md)
  says why `group1` and `group2` were ignored: they are only used by
  `method = "wilcox"`, or the annotation has two values, so the two are
  compared. Before, it said “‘annotations’ is of length 2” in both
  cases, even with three or more values
  ([\#250](https://github.com/campbio/musicatk/issues/250)).
- [`exposure_differential_analysis()`](https://campbio.github.io/musicatk/reference/exposure_differential_analysis.md)
  stops when a wilcox pair of `group1` and `group2` is given more than
  once, in either order; before, the same comparison was run and
  reported twice
  ([\#251](https://github.com/campbio/musicatk/issues/251)). The error
  for a group compared with itself now says each pair must compare two
  different groups.

## musicatk 2.7.20 (2026-11-17)

- [`benchmark()`](https://campbio.github.io/musicatk/reference/benchmark.md)
  merges a group of duplicate signatures that has no exposure in any
  sample with equal weights, the plain mean of the group. Before, the
  exposure-weighted mean divided by 0, so the merged signature was all
  NaN, its true signature was counted as missing and Final RE was NaN
  ([\#263](https://github.com/campbio/musicatk/issues/263)). **Summaries
  of predictions with such a group change.**
- `benchmark(plot = TRUE)` prints each duplicate and composite figure on
  its own. Before, it printed the lists holding them, so “list()”
  appeared when there were none, and “\[\[1\]\]” above each figure
  ([\#262](https://github.com/campbio/musicatk/issues/262)).
- The reconstruction error used by
  [`benchmark()`](https://campbio.github.io/musicatk/reference/benchmark.md)
  and
  [`compare_k_vals()`](https://campbio.github.io/musicatk/reference/compare_k_vals.md)
  matches exposure rows to signatures by name, and stops if the names
  differ. Before, it assumed they were in the same order, so a
  `result_model` whose exposure rows had been reordered got a wrong
  error. Results from the package’s own discovery and benchmark
  functions don’t change
  ([\#264](https://github.com/campbio/musicatk/issues/264)).

## musicatk 2.7.19 (2026-11-15)

- `R/benchmarking.R` now passes lintr. This changes only formatting, not
  results, messages or the exported functions and their arguments
  ([\#257](https://github.com/campbio/musicatk/issues/257)).

## musicatk 2.7.18 (2026-11-13)

- [`benchmark()`](https://campbio.github.io/musicatk/reference/benchmark.md)
  splits a composite signature (one matching several true signatures)
  into pieces that keep its noise. The composite is fitted to its true
  signatures with non-negative least squares, and each mutation type’s
  probability is divided among them in proportion to the fit, so the
  `"<true signature>_like"` pieces add up to the composite (a true
  signature with no weight in the fit gets no piece). Each piece gets
  the composite’s exposure times its share of the composite, so Final RE
  equals the reconstruction error before the split, also for composites
  that don’t sum to 1. Before, a composite was replaced by copies of the
  true signatures, with cosine similarity 1, so a prediction with a
  composite scored better than the correct one
  ([\#191](https://github.com/campbio/musicatk/issues/191)). Composites
  of three or more signatures
  ([\#189](https://github.com/campbio/musicatk/issues/189)) and DBS78
  composites ([\#190](https://github.com/campbio/musicatk/issues/190))
  work; before, they stopped with an error. **Summaries of predictions
  with composites change.**
- The
  [`benchmark()`](https://campbio.github.io/musicatk/reference/benchmark.md)
  summary’s Num Found, Num Missing, Mean/Min/Max CS and Sigs Found all
  describe the Final stage, with each true signature counted once at its
  best cosine similarity, so Found + Missing is the number of true
  signatures. Before, Found counted rows of the Final comparison (a
  signature matched twice counted twice) and Missing came from the
  Initial one ([\#198](https://github.com/campbio/musicatk/issues/198)).
  [`sig_view_summary()`](https://campbio.github.io/musicatk/reference/sig_view_summary.md)
  also uses each run’s best cosine similarity, and lists the true
  signatures in their own order.
- [`benchmark()`](https://campbio.github.io/musicatk/reference/benchmark.md)
  merges each predicted signature into at most one group of duplicates,
  that of the true signature it matches best. Before, a signature
  matching two duplicated true signatures was merged into both, counting
  its exposure twice
  ([\#188](https://github.com/campbio/musicatk/issues/188)). After
  composites are split, a piece and another predicted signature that
  match the same true signature best are merged too, so the Final stage
  has one signature per true signature. The summary counts each
  predicted signature once: a duplicate matches a true signature that
  another prediction also matches, a composite matches several, and
  Dup/Comp is both; before, a signature in two duplicate groups was
  counted in both. Predicted signatures whose names contain “like” are
  no longer left out of duplicate merging.
- [`method_view_summary()`](https://campbio.github.io/musicatk/reference/method_view_summary.md),
  [`sig_view_summary()`](https://campbio.github.io/musicatk/reference/sig_view_summary.md)
  and
  [`single_summary()`](https://campbio.github.io/musicatk/reference/single_summary.md)
  return data.frames, with one row per benchmark run (or per signature
  for
  [`sig_view_summary()`](https://campbio.github.io/musicatk/reference/sig_view_summary.md)),
  integer counts, and numeric reconstruction errors and cosine
  similarities. Before, they were character matrices with runs or
  signatures as columns
  ([\#201](https://github.com/campbio/musicatk/issues/201), ADR 0004). A
  `full_benchmark` made with an earlier version must be recreated with
  [`create_benchmark()`](https://campbio.github.io/musicatk/reference/create_benchmark.md)
  before
  [`benchmark()`](https://campbio.github.io/musicatk/reference/benchmark.md)
  adds to it. `full_benchmark_example` is rebuilt by
  `data-raw/make_full_benchmark_example.R`; its results are unchanged. A
  global variable named `duplicated_signature_components` no longer
  changes the summary counts.
- `benchmark(plot = FALSE)` no longer draws plots
  ([\#196](https://github.com/campbio/musicatk/issues/196)). A
  prediction with no match above `threshold` is recorded as a total miss
  instead of stopping with “No matches found”
  ([\#200](https://github.com/campbio/musicatk/issues/200)).
- [`create_benchmark()`](https://campbio.github.io/musicatk/reference/create_benchmark.md)
  stores the ground truth under the count-table name, `"SBS96"` or
  `"DBS78"`, when given an alias such as `"SBS"` or `"DBS"`, and
  [`create_musica_from_counts()`](https://campbio.github.io/musicatk/reference/create_musica_from_counts.md)
  accepts `"DBS78"`. Before, `"SBS"` made `benchmark(..., "SBS96")`
  fail, and DBS benchmarks could not be run
  ([\#195](https://github.com/campbio/musicatk/issues/195)).
  [`benchmark()`](https://campbio.github.io/musicatk/reference/benchmark.md)
  stops with a clear error when `prediction_modality` isn’t the ground
  truth’s.
- [`benchmark_get_comparison()`](https://campbio.github.io/musicatk/reference/benchmark_get_comparison.md)
  accepts the stage aliases the other benchmark functions accept, such
  as `"final"`; before, they stopped with “object ‘comparison’ not
  found” ([\#193](https://github.com/campbio/musicatk/issues/193)). The
  aliases (`"Init"`, `"Inter"`, `"Fin"`, in any case) are now
  documented.
- [`predict_and_benchmark()`](https://campbio.github.io/musicatk/reference/predict_and_benchmark.md)
  benchmarks the model it has just discovered when `<algorithm><k>`
  already exists in the `musica` object, and names the run after it (for
  example `lda2.1`); before, it benchmarked the older model
  ([\#197](https://github.com/campbio/musicatk/issues/197)). It checks
  `full_benchmark` and `modality` before running any discovery.
- [`benchmark()`](https://campbio.github.io/musicatk/reference/benchmark.md)
  names a repeated `method_id` `<id>.10`, `<id>.11`, and so on; before,
  the eleventh repeat became `<id>..11` (as
  [\#148](https://github.com/campbio/musicatk/issues/148) for
  `model_id`).
- The benchmark functions accept subclasses of `full_benchmark` and
  `musica` ([\#94](https://github.com/campbio/musicatk/issues/94)). An
  internal duplicate of `.get_reconstruction_error()` was removed
  ([\#199](https://github.com/campbio/musicatk/issues/199)).

## musicatk 2.7.17 (2026-11-12)

- Code in `R/` (except `R/benchmarking.R`) now passes lintr. This
  changes only formatting and internal names, not results or the
  exported functions and their arguments
  ([\#257](https://github.com/campbio/musicatk/issues/257)).

## musicatk 2.7.16 (2026-11-12)

- Added the COSMIC v3.6 (May 2026) signatures as new data objects,
  following ADR 0003: `cosmic_v3_6_sbs_sigs_grch37`,
  `cosmic_v3_6_sbs_sigs_grch38`, `cosmic_v3_6_sbs_sigs_grch37_exome`,
  `cosmic_v3_6_sbs_sigs_grch38_exome`, `cosmic_v3_6_dbs_sigs_grch37`,
  `cosmic_v3_6_dbs_sigs_grch38` and `cosmic_v3_6_indel_sigs`. v3.6 has
  101 SBS, 22 DBS and 25 Indel signatures, and revises the probabilities
  of signatures that were in v3.0. COSMIC publishes one Indel catalogue
  per version, so the Indel object has no build.
  `data-raw/make_cosmic_v3_6.R` rebuilds them from the COSMIC files; the
  exome SBS files come from SigProfilerAssignment, whose genome files
  match COSMIC’s.
- `cosmic_v3_sbs_sigs`, `cosmic_v3_dbs_sigs`, `cosmic_v3_indel_sigs` and
  `cosmic_v3_sbs_sigs_exome` are unchanged and stay COSMIC v3.0
  (GRCh37), so code that uses them, for example in
  [`predict_exposure()`](https://campbio.github.io/musicatk/reference/predict_exposure.md),
  gives the same results. Their documentation now states the version and
  build.
- [`compare_cosmic_v3()`](https://campbio.github.io/musicatk/reference/compare_cosmic_v3.md)
  gains `genome_build` (`"hg19"`/`"GRCh37"` or `"hg38"`/`"GRCh38"`,
  default `"hg19"`) and `cosmic_version` (`"latest"`, `"3.0"` or
  `"3.6"`, default `"latest"`). `"latest"` uses the newest version with
  a catalogue for the sample type, modality and build, which is v3.6 for
  every catalogue musicatk ships, exome included. **With the defaults,
  genome and exome comparisons now use v3.6 instead of v3.0, so their
  matches and similarities change**; `cosmic_version = "3.0"` gives the
  earlier results. Each call prints a message naming the version,
  modality, sample type and build used. A combination musicatk doesn’t
  ship, such as `cosmic_version = "3.0"` with `genome_build = "hg38"`,
  is an error that lists the catalogues available. The two new arguments
  come last, so existing calls are unaffected. The result’s
  `"cosmic_catalogue"` attribute names the data object compared against.
- In the Shiny app, the prediction tab offers the COSMIC v3.6 sets for
  each build (including SBS exome) and the v3.0 sets, labelled with
  version and build, and defaults to v3.6 SBS for the build the variants
  were imported with. The comparison tab has one COSMIC V3 choice with a
  genome build choice, set from the import genome, and a COSMIC version
  choice; the comparison table names the COSMIC object used, and the
  plot title names its version. A failed comparison shows its error
  without ending the session. Signatures new in v3.6 without an
  aetiology label show their name, and SBS22a/b/c and SBS40a/b/c have
  labels.

## musicatk 2.7.15 (2026-11-11)

- `plot_heatmap(scale = TRUE)`, the default, z-scores each signature
  across samples. Before, it z-scored each sample across signatures, so
  default heatmaps look different; a signature with the same value in
  every sample is shown as 0
  ([\#176](https://github.com/campbio/musicatk/issues/176)).
- `plot_heatmap(subset_tumor =)` works. It keeps samples whose value in
  any sample annotation column exactly matches one of the given values
  (several are allowed), stops naming values found in no column or
  matching no sample in the model, and shows the `annotation` columns,
  or the columns the values were found in. Before, it always stopped
  with an error about the number of observations in the top annotation
  ([\#175](https://github.com/campbio/musicatk/issues/175)).
- [`plot_signatures()`](https://campbio.github.io/musicatk/reference/plot_signatures.md)
  colours the motif header boxes by name from `color_mapping`, matching
  the bars, and uses white text on dark boxes. Before, header colours
  were taken in the order of `color_mapping`, so a reordered mapping
  coloured headers and bars differently. An unnamed `color_mapping` now
  works, used in the order the values first appear along the motifs
  (before, it stopped with “arguments imply differing number of rows”);
  one missing a value stops with an error naming it
  ([\#177](https://github.com/campbio/musicatk/issues/177)).
- `plot_signatures(color_variable =)` uses the named column of the count
  table annotation, and a vector with one value per motif is matched to
  the motifs. Before, a column name was ignored and a vector was
  recycled across signatures. Without `color_mapping`, colours are
  generated when the table’s default mapping doesn’t cover the values
  ([\#178](https://github.com/campbio/musicatk/issues/178)).
- [`plot_signatures()`](https://campbio.github.io/musicatk/reference/plot_signatures.md)
  header boxes follow runs of equal values along the motifs, so a
  `color_variable` whose values recur in several places gets one box per
  run instead of overlapping boxes
  ([\#177](https://github.com/campbio/musicatk/issues/177),
  [\#178](https://github.com/campbio/musicatk/issues/178)).
- [`plot_signatures()`](https://campbio.github.io/musicatk/reference/plot_signatures.md)
  no longer adds a global variable named `annotation_text` to the plot
  ([\#186](https://github.com/campbio/musicatk/issues/186)).
- `plot_exposures(plot_type = "box")` and `"violin"` with the default
  `group_by = "none"` give one box or violin per signature. Before, they
  silently gave a bar plot
  ([\#179](https://github.com/campbio/musicatk/issues/179)).
- `plot_exposures(threshold =)` sets exposures below the threshold to 0,
  as documented. Before, it dropped them, which removed points from box
  and violin plots
  ([\#184](https://github.com/campbio/musicatk/issues/184)).
- [`plot_umap()`](https://campbio.github.io/musicatk/reference/plot_umap.md)
  colour scales include the largest exposure; before, rounding could
  leave the top samples grey
  ([\#180](https://github.com/campbio/musicatk/issues/180)). Annotation
  labels no longer stretch the y-axis
  ([\#181](https://github.com/campbio/musicatk/issues/181)).
  `color_by = "cluster"` needs `clust`, not `annotation`
  ([\#182](https://github.com/campbio/musicatk/issues/182)). Before
  [`create_umap()`](https://campbio.github.io/musicatk/reference/create_umap.md),
  it says to run
  [`create_umap()`](https://campbio.github.io/musicatk/reference/create_umap.md)
  first ([\#183](https://github.com/campbio/musicatk/issues/183)).
- [`create_umap()`](https://campbio.github.io/musicatk/reference/create_umap.md),
  and with `proportional = TRUE`
  [`cluster_exposure()`](https://campbio.github.io/musicatk/reference/cluster_exposure.md),
  [`k_select()`](https://campbio.github.io/musicatk/reference/k_select.md),
  `plot_cluster(group = "signature")`,
  [`plot_umap()`](https://campbio.github.io/musicatk/reference/plot_umap.md),
  [`plot_heatmap()`](https://campbio.github.io/musicatk/reference/plot_heatmap.md)
  and
  [`plot_exposures()`](https://campbio.github.io/musicatk/reference/plot_exposures.md),
  stop with an error naming samples whose exposures are all 0. Before,
  they failed with unclear errors or plotted missing values
  ([\#183](https://github.com/campbio/musicatk/issues/183)).
- [`plot_cluster()`](https://campbio.github.io/musicatk/reference/plot_cluster.md)
  no longer uses
  [`aes_string()`](https://ggplot2.tidyverse.org/reference/aes_.html),
  deprecated in ggplot2
  ([\#95](https://github.com/campbio/musicatk/issues/95)).

## musicatk 2.7.14 (2026-11-11)

- `build_standard_table(..., "DBS78")` works when no DBS has a reference
  that needs reverse-complementing (for example, only CC\>TT); before,
  it stopped with “Must be character or character vector”
  ([\#132](https://github.com/campbio/musicatk/issues/132),
  [\#52](https://github.com/campbio/musicatk/issues/52)).
  [`rc()`](https://campbio.github.io/musicatk/reference/rc.md) returns
  an empty vector for an empty input, and is vectorised, so it is much
  faster on long vectors.
- `build_standard_table(..., "SBS192")` without `strand_type` stops with
  an error saying it is needed; before, it failed with “argument is of
  length zero”
  ([\#136](https://github.com/campbio/musicatk/issues/136)). The check
  for an existing table uses the table’s name, `SBS192_Trans` or
  `SBS192_Rep`, as for the other tables: building it again stops with
  “already exists” instead of “Table names must be unique”, and with
  `overwrite = TRUE` it warns that the table is overwritten, which it
  didn’t before.
- [`build_standard_table()`](https://campbio.github.io/musicatk/reference/build_standard_table.md)
  messages name the table they create, for example “Building count table
  ‘SBS96’ …” for `modality = "SNV96"`, so the name to use afterwards is
  clear ([\#17](https://github.com/campbio/musicatk/issues/17)).
- [`combine_count_tables()`](https://campbio.github.io/musicatk/reference/combine_count_tables.md)
  names the tables in `to_comb` that don’t exist; before, that error
  failed with ‘argument “y” is missing’
  ([\#137](https://github.com/campbio/musicatk/issues/137)).

## musicatk 2.7.13 (2026-11-10)

- `exposure_differential_analysis(method = "glm.nb")` adjusted the wrong
  p-values: each `<group>(fdr)` column held the next group’s adjusted
  p-values, and the last held the ANOVA’s. Each non-reference group’s
  p-values are now BH-adjusted across signatures. The reference group
  (the first level of the annotation) has no group effect: its columns,
  which hold the intercept, are named `Intercept(coef)`,
  `Intercept(Std. Error)`, `Intercept(z)` and `Intercept(Pr(>|z|))`, and
  it has no `(fdr)` column. The other groups’ `(coef)` is their log fold
  change against the reference. Coefficients are read by name, so an
  aliased group gives NA instead of shifting the columns
  ([\#169](https://github.com/campbio/musicatk/issues/169)).
- `exposure_differential_analysis(method = "wilcox")` works with any
  number of comparisons in `group1` and `group2`; three or more failed
  with “only 0’s may be mixed with negative subscripts”
  ([\#170](https://github.com/campbio/musicatk/issues/170)). The
  p-values and FDRs are numbers instead of character strings, in columns
  renamed `p-value` and `fdr` (from `Pr(>|z|)` and `(fdr)`), as for
  `method = "kruskal"`. The FDR is adjusted within each comparison,
  across signatures. For two groups (one comparison) this gives the same
  values as before; with two comparisons, the FDR was adjusted across
  both together
  ([\#171](https://github.com/campbio/musicatk/issues/171)).
- `cluster_exposure(method = "kmeans")` runs k-means with
  [`stats::kmeans()`](https://rdrr.io/r/stats/kmeans.html), which
  [`k_select()`](https://campbio.github.io/musicatk/reference/k_select.md)
  already used, and needs `dis.method = "euclidean"`. It uses 10 random
  starts (new `nstart` argument) seeded by a new `seed` argument,
  default `1`, applied with
  [`withr::with_seed()`](https://withr.r-lib.org/reference/with_seed.html),
  so the clusters are the same each time and the caller’s random number
  state is left unchanged; `seed = NULL` uses it. Before, it ran fuzzy
  clustering
  ([`cluster::fanny()`](https://rdrr.io/pkg/cluster/man/fanny.html))
  with at most 10 iterations, which often warned that it hadn’t
  converged; that is now `method = "fanny"`, with up to 500 iterations
  by default (`iter.max` now defaults to `NULL`: 10 for `"kmeans"` and
  `"hkmeans"`, 500 for `"fanny"`). The Shiny app offers only Euclidean
  distance for k-means
  ([\#34](https://github.com/campbio/musicatk/issues/34)).
- [`k_select()`](https://campbio.github.io/musicatk/reference/k_select.md)
  takes a `seed` argument, default `1`, so its plot is the same each
  time, and runs k-means with 10 random starts.
- `cluster_exposure(method = "hclust")` clusters the dissimilarity
  matrix that `dis.method` chooses. Before, it clustered the Euclidean
  distances between rows of that matrix, so `dis.method` acted only
  indirectly and the clusters differ from those of the chosen distance
  ([\#173](https://github.com/campbio/musicatk/issues/173)).
- `cluster_exposure(dis.method = "cosine")` uses 1 - cosine similarity
  as the distance. Before, `"pam"` and `"kmeans"` used the cosine
  similarity itself, treating the most similar samples as the farthest
  apart.
- [`plot_differential_analysis()`](https://campbio.github.io/musicatk/reference/plot_differential_analysis.md)
  plots -log10(FDR) for each signature, for all three methods, with a
  dashed line at its new `threshold` argument (default 0.05). The method
  is read from the table’s columns. Before, it plotted only the first
  columns of the table as given, so for `"wilcox"` it plotted text and
  for `"glm.nb"` the intercept, and for other values of `analysis_type`
  it returned `NULL`. `analysis_type` and `samp_num` are ignored with a
  warning. For `"glm.nb"`, bars are labelled `"<group> vs <reference>"`,
  from a `"reference"` attribute that
  [`exposure_differential_analysis()`](https://campbio.github.io/musicatk/reference/exposure_differential_analysis.md)
  now sets; NA FDRs are left out with a message
  ([\#174](https://github.com/campbio/musicatk/issues/174)).
- [`k_select()`](https://campbio.github.io/musicatk/reference/k_select.md)
  lowers `n` to the number of samples minus one, with a message; with
  the default `n = 10` it failed on ten or fewer samples. It stops with
  an error for fewer than three samples, or when `n` isn’t a number of
  at least 2 ([\#185](https://github.com/campbio/musicatk/issues/185)).

## musicatk 2.7.12 (2026-11-09)

- [`predict_exposure()`](https://campbio.github.io/musicatk/reference/predict_exposure.md)
  and
  [`auto_predict_grid()`](https://campbio.github.io/musicatk/reference/auto_predict_grid.md)
  take a `seed` argument, default `1`, so `algorithm = "lda"` gives the
  same exposures each time, as
  [`discover_signatures()`](https://campbio.github.io/musicatk/reference/discover_signatures.md)
  does; the caller’s random number state is left unchanged, and
  `seed = NULL` uses it as before. LDA predictions change from earlier,
  unseeded runs. withr moves from Suggests to Imports for this
  (ADR 0002) ([\#152](https://github.com/campbio/musicatk/issues/152)).
- [`generate_result_grid()`](https://campbio.github.io/musicatk/reference/generate_result_grid.md)
  uses its `annotation` argument. Before, it always read a `Tumor_Type`
  column: with any other column it stored no models, and with
  `Tumor_Type` every group’s model overwrote the previous group’s.
  Models are now named `<algorithm><k>_<group>` (for example
  `lda3_Lung`), samples with a missing annotation are left out with a
  message, and an error in one group names the group
  ([\#140](https://github.com/campbio/musicatk/issues/140)).
- [`generate_result_grid()`](https://campbio.github.io/musicatk/reference/generate_result_grid.md)
  keeps the new fit when a model of the same name already exists,
  storing it as `lda2.1` and so on. Before, it silently kept the old
  model and discarded the new fit.
  [`auto_predict_grid()`](https://campbio.github.io/musicatk/reference/auto_predict_grid.md)
  had the same problem with its per-group models
  ([\#141](https://github.com/campbio/musicatk/issues/141)).
- [`predict_exposure()`](https://campbio.github.io/musicatk/reference/predict_exposure.md)
  matches signatures to the count table by motif name, and stores the
  signatures in the table’s motif order, as does
  [`combine_predict_grid()`](https://campbio.github.io/musicatk/reference/combine_predict_grid.md)
  for the models it combines. Before, signatures whose rows were in a
  different order from the table gave wrong exposures without an error,
  and signatures of another type (for example DBS78 on an SBS96 table)
  ran with only a recycling warning; these now stop with an error.
  `algorithm = "decompTumor2Sig"` stops for tables other than SBS96
  ([\#142](https://github.com/campbio/musicatk/issues/142)).
- Samples with no mutations in the count table are left out of the
  exposures with a message naming them, by
  [`discover_signatures()`](https://campbio.github.io/musicatk/reference/discover_signatures.md),
  [`predict_exposure()`](https://campbio.github.io/musicatk/reference/predict_exposure.md),
  [`generate_result_grid()`](https://campbio.github.io/musicatk/reference/generate_result_grid.md)
  and
  [`auto_predict_grid()`](https://campbio.github.io/musicatk/reference/auto_predict_grid.md);
  before, they were left out silently.
  [`generate_result_grid()`](https://campbio.github.io/musicatk/reference/generate_result_grid.md)
  and
  [`compare_k_vals()`](https://campbio.github.io/musicatk/reference/compare_k_vals.md)
  no longer fail on them (“subscript out of bounds”, “NA in probability
  vector”).
  [`discover_signatures()`](https://campbio.github.io/musicatk/reference/discover_signatures.md)
  needs at least two samples with mutations
  ([\#143](https://github.com/campbio/musicatk/issues/143)).
- [`auto_predict_grid()`](https://campbio.github.io/musicatk/reference/auto_predict_grid.md)
  works with a `result_name` other than `"result"`
  ([\#145](https://github.com/campbio/musicatk/issues/145)) and with a
  factor annotation column
  ([\#146](https://github.com/campbio/musicatk/issues/146)), and says
  which thresholds to lower when no signature passes them
  ([\#147](https://github.com/campbio/musicatk/issues/147)).
- Repeated model ids are numbered `.1`, `.2`, … `.10`, `.11`; the 12th
  copy was `..11`
  ([\#148](https://github.com/campbio/musicatk/issues/148)).
- [`compare_k_vals()`](https://campbio.github.io/musicatk/reference/compare_k_vals.md)
  stops with an error for an invalid `error_type` before running any
  fit; before, it ran every fit and returned NA
  ([\#149](https://github.com/campbio/musicatk/issues/149)).
- `predict_exposure(algorithm = "lda")` no longer gives 100 warnings for
  a single sample.
  [`generate_result_grid()`](https://campbio.github.io/musicatk/reference/generate_result_grid.md)
  documents its reconstruction error metric
  ([\#152](https://github.com/campbio/musicatk/issues/152)).
- [`compare_cosmic_v2()`](https://campbio.github.io/musicatk/reference/compare_cosmic_v2.md)
  and the other comparison functions work for a model with one signature
  ([\#162](https://github.com/campbio/musicatk/issues/162)).

## musicatk 2.7.11 (2026-11-09)

- The example files in `inst/extdata` are replaced by 12 TCGA samples
  chosen for strong mutational signatures, so the examples and vignette
  show clean signatures
  ([\#217](https://github.com/campbio/musicatk/issues/217),
  [\#238](https://github.com/campbio/musicatk/issues/238)):
  - four lung tumors with a strong smoking signature (COSMIC SBS4) and
    four with a strong APOBEC signature (SBS2 and SBS13), and four
    melanomas with a strong UV signature (SBS7a and SBS7b), each with
    150 to 500 SBS, from GDC open-access aliquot ensemble masked MAFs
    (hg38). `data-raw/choose_example_samples.R` chose them and
    `data-raw/example_files.R` writes the files.
  - The files are `public_LUSC_TCGA-22-5472-01A-01D-1632-08.vcf`,
    `public_TCGA_lung.maf` (the other seven lung tumors) and four
    `public_SKCM_*.vcf` files, 4,233 variants in all. They replace
    `public_LUAD_TCGA-97-7938.vcf`, `public_TCGA.LUSC.maf` and three
    `public_SKCM_*.vcf` files (911 variants from 7 samples), whose two
    lung signatures were weak and in which six insertions had a REF base
    that wasn’t the hg38 base at POS. Code that reads the old file names
    must use the new ones.
  - VCF REF and ALT match hg38, and indels start with the base before
    the event, so building a musica object from the example files no
    longer warns “Reference bases for 6 out of 911 variants did not
    match”.
  - `inst/extdata` is 659 KB instead of 912 KB.
- `inst/extdata/sample_annotations.txt` labels the lung tumors `"Lung"`
  and the melanomas `"Skin"`; the earlier file labelled its three
  melanomas `"Breast"`.
- The vignette names each discovered signature after the etiology of its
  most similar COSMIC V3 signature (Smoking, APOBEC or UV), instead of
  by position, and its comparison to COSMIC reports the matches it
  found. The vignette had named the signatures in the wrong order.
- The example datasets are rebuilt with the current import and table
  code, all from TCGA on hg38, and each has a `data-raw/` script and a
  `@source` ([\#217](https://github.com/campbio/musicatk/issues/217)):
  - `musica`, `musica_annot`, `musica_sbs96` and `musica_sbs96_tiny` are
    built from the new example files by `data-raw/example_musica.R`: 12
    samples, 4,014 SBS, 64 DBS, 73 deletions and 15 insertions (three
    complex deletion-insertions in the MAF are removed on import, as
    usual). `musica_sbs96_tiny` holds 40 SBS each of a smoking and an
    APOBEC lung tumor.
  - `res` and `res_annot` are a three-signature NMF fit on that SBS96
    table: Signature1 is an APOBEC signature (0.99 cosine to a mix of
    SBS2 and SBS13), Signature2 a smoking signature (SBS4, 0.86) and
    Signature3 a UV signature (SBS7a, 0.95), each carrying at least 93%
    of the exposure of its group’s samples.
  - These six objects take 137 KB instead of 45 KB.
  - `dbs_musica` holds all variants of the five TCGA-LUAD tumors with
    the most DBS in GDC open-access MAFs, leaving out
    whole-genome-amplified DNA (176 DBS), with SBS96 and DBS78 tables.
    Before, it mixed 400 SBS on hg38 with 400 DBS from other samples on
    hg19.
  - `indel_musica` holds the 211 insertions and deletions of the same
    five TCGA-UCEC tumors as before, from their current GDC MAFs. Its
    earlier 300 indels could not be traced to a source.

## musicatk 2.7.10 (2026-11-08)

- [`extract_variants()`](https://campbio.github.io/musicatk/reference/extract_variants.md)
  and the VCF readers keep records whose FILTER is `.` (no filters
  applied) when `filter = TRUE`, as well as `PASS`. Before, VCFs that
  mark passing calls with `.`, such as the PCAWG consensus VCFs,
  returned no variants. When no record passes, the warning lists the
  FILTER values found
  ([\#214](https://github.com/campbio/musicatk/issues/214)).
- [`extract_variants()`](https://campbio.github.io/musicatk/reference/extract_variants.md)
  and
  [`extract_variants_from_maf_file()`](https://campbio.github.io/musicatk/reference/extract_variants_from_maf_file.md)
  read MAFs whose records are all silent or non-coding; before,
  [`maftools::read.maf()`](https://rdrr.io/pkg/maftools/man/read.maf.html)
  stopped with “No non-synonymous mutations found”. A MAF with no
  records gives a warning and no variants, as a VCF does, so one such
  file no longer stops
  [`extract_variants()`](https://campbio.github.io/musicatk/reference/extract_variants.md)
  from reading the others
  ([\#241](https://github.com/campbio/musicatk/issues/241)).
- VCF alleles are trimmed to their minimal form. Splitting a
  multiallelic site can leave alleles that share more than one base: REF
  `ATG` with ALT `A,AT` gave `ATG>AT`, which was removed as a compound
  deletion, and REF `AT` with ALT `A,GT` gave the DBS `AT>GT`. They are
  now the deletion `TG>T` and the SBS `A>G`. Counts change only for VCFs
  with multiallelic sites or other alleles that share more than one
  base; the bundled example files have none
  ([\#213](https://github.com/campbio/musicatk/issues/213)).
- ALT `*` (an allele missing because of an overlapping deletion) and
  symbolic alleles such as `<DEL>` are left out of VCF input with a
  message. Before, `*` was counted as an SBS
  ([\#215](https://github.com/campbio/musicatk/issues/215)).
- IND83 tables count indels near the start or end of a chromosome, using
  the flank that is there; before, the whole table failed
  ([\#233](https://github.com/campbio/musicatk/issues/233)).
- `build_standard_table(..., "IND83")` stops with an error when indels
  are not standardized (built with `standardize_indels = FALSE`);
  before, the VCF anchor base was counted as part of the indel and gave
  wrong bins ([\#234](https://github.com/campbio/musicatk/issues/234)).
- IND83 tables warn when indels are left out because their motif isn’t
  in the table, for example an insertion of `N`
  ([\#236](https://github.com/campbio/musicatk/issues/236)).

## musicatk 2.7.9 (2026-11-08)

- IND83 tables put some indels in the wrong bin. On `indel_musica`, 16
  of 300 indels move to another bin (12 of the 56 1 bp insertions, 3
  longer insertions and 1 microhomology deletion); totals are unchanged.
  Rebuild IND83 tables made with an earlier version
  ([\#9](https://github.com/campbio/musicatk/issues/9)):
  - Insertion flanks start next to the insertion. Before, the left flank
    skipped the base before the insertion, and for MAF insertions the
    right flank skipped the base after it, so for example chr1:153056355
    +T in `indel_musica` was `INS_T_1_4` instead of `INS_T_1_5+`
    ([\#129](https://github.com/campbio/musicatk/issues/129)).
  - Repeats of multi-base units are counted on the left of the indel
    too. Before, a unit like `AC` never matched on the left, so indels
    with copies of their unit on the left (for example, deleting any
    copy but the first in a repeat) counted too few copies
    ([\#128](https://github.com/campbio/musicatk/issues/128)).
  - Microhomology on the left of a deletion is compared with the bases
    next to it, not the far end of the flank
    ([\#127](https://github.com/campbio/musicatk/issues/127)).
  - Insertions of 2 bp or more look five unit lengths to each side, as
    deletions do. Before, they looked 10 bp, so `INS_repeats_4_5+` and
    `INS_repeats_5+_5+` were almost never counted
    ([\#130](https://github.com/campbio/musicatk/issues/130)).
- [`build_standard_table()`](https://campbio.github.io/musicatk/reference/build_standard_table.md)
  builds IND83 tables when some indel classes are missing, for example
  with only deletions or only insertions; before, it stopped with an
  error. With no indels at all, it stops with “No insertions or
  deletions found.” The help page says how indels are binned
  ([\#126](https://github.com/campbio/musicatk/issues/126)).

## musicatk 2.7.8 (2026-11-07)

- [`annotate_transcript_strand()`](https://campbio.github.io/musicatk/reference/annotate_transcript_strand.md)
  leaves SBS in overlapping genes on opposite strands as `NA`, like SBS
  outside genes, so they are left out of SBS192_Trans tables. Before,
  they took the strand of whichever gene came last in the overlap list,
  so their `"T"` or `"U"` label was arbitrary. SBS192_Trans counts drop:
  on `data(musica)`, from 807 to 719 with hg38 and from 584 to 556 with
  hg19. Re-run
  [`annotate_transcript_strand()`](https://campbio.github.io/musicatk/reference/annotate_transcript_strand.md)
  on objects annotated with an earlier version before building
  SBS192_Trans
  ([\#221](https://github.com/campbio/musicatk/issues/221)).

## musicatk 2.7.7 (2026-11-06)

- [`annotate_replication_strand()`](https://campbio.github.io/musicatk/reference/annotate_replication_strand.md)
  gives A\>\* and G\>\* SBS the replication strand of their pyrimidine,
  the strand SBS192 counts them on. `rep_range` labels the plus strand,
  so these SBS now take the opposite label: a G\>T in a lagging range is
  a C\>A on the leading-strand template. Before, they kept the
  plus-strand label, so they were counted on the wrong strand in
  SBS192_Rep tables. SBS192_Rep counts and the `Replication_Strand`
  table change for every SBS with an A or G reference base; SBS with a C
  or T reference base are unchanged. Re-run
  [`annotate_replication_strand()`](https://campbio.github.io/musicatk/reference/annotate_replication_strand.md)
  on objects annotated with an earlier version before building
  SBS192_Rep. A GRanges passed as `rep_range` must label the plus
  strand, as `rep_range` does
  ([\#222](https://github.com/campbio/musicatk/issues/222)).

## musicatk 2.7.6 (2026-11-06)

- New `rep_range_hg38`: `rep_range` lifted over to hg38, for annotating
  replication strand on hg38 variants. Labels are swapped in regions
  inverted between the builds. The examples and the Shiny app use the
  object that matches the genome build; for mm9 or mm10 the app now
  shows an error instead of annotating with human data
  ([\#220](https://github.com/campbio/musicatk/issues/220)).
- [`annotate_replication_strand()`](https://campbio.github.io/musicatk/reference/annotate_replication_strand.md)
  accepts the genome build for `rep_range`: `"hg19"` (or `"GRCh37"`)
  uses `rep_range` and `"hg38"` (or `"GRCh38"`) uses `rep_range_hg38`. A
  GRanges still works as before
  ([\#220](https://github.com/campbio/musicatk/issues/220)).
- `rep_range` is tagged with genome `"hg19"` and its chromosome lengths,
  and is documented with its source (GEO GSM4305465) and what
  `"leading"` and `"lagging"` mean. `data-raw/rep_range.R` rebuilds both
  objects ([\#220](https://github.com/campbio/musicatk/issues/220)).
- `rep_range` bins are 1-based. Before, neighbouring bins shared an edge
  position, so a variant on an edge could match two bins and take
  whichever label came last. Replication strand changes only for
  variants on a bin edge
  ([\#220](https://github.com/campbio/musicatk/issues/220)).

## musicatk 2.7.5 (2026-11-06)

- [`annotate_transcript_strand()`](https://campbio.github.io/musicatk/reference/annotate_transcript_strand.md)
  leaves SBS outside genes as `NA`; before, they got the string `"NA"`
  and were labelled `"T"`. SBS192_Trans tables now count only SBS in
  genes, so their counts drop (on `data(musica)`, from 884 to 807)
  ([\#105](https://github.com/campbio/musicatk/issues/105)).
- [`add_flank_to_variants()`](https://campbio.github.io/musicatk/reference/add_flank_to_variants.md)
  takes the flank of A\>\* and G\>\* SBS from the pyrimidine strand;
  before, a left flank returned the bases 3’ of the mutated base and a
  right flank those 5’ of it
  ([\#104](https://github.com/campbio/musicatk/issues/104)).
- [`annotate_transcript_strand()`](https://campbio.github.io/musicatk/reference/annotate_transcript_strand.md)
  accepts a `TxDb` object for `genome_build`
  ([\#117](https://github.com/campbio/musicatk/issues/117)).
- [`annotate_replication_strand()`](https://campbio.github.io/musicatk/reference/annotate_replication_strand.md)
  no longer fails, or copies one strand to every row, when the variant
  table doesn’t end in SBS. Variants without a replication strand are
  `NA` rather than the string `"NA"`
  ([\#118](https://github.com/campbio/musicatk/issues/118)).
- [`annotate_variant_length()`](https://campbio.github.io/musicatk/reference/annotate_variant_length.md)
  gives indels a length: the number of inserted bases, or minus the
  number of deleted bases. Before, every indel length was `NA`
  ([\#119](https://github.com/campbio/musicatk/issues/119)).
- SBS96 and SBS192 tables warn when variants are left out because their
  motif isn’t in the table. For SBS96 this happens when a reference base
  doesn’t match `g`, for example when `g` is not the genome build the
  variants were called on; for both tables, when the context has N bases
  ([\#135](https://github.com/campbio/musicatk/issues/135)).
- Examples and the vignette use the hg38 genome for the hg38 example
  data. The `rep_range` docs say it is on hg19
  ([\#120](https://github.com/campbio/musicatk/issues/120)).

## musicatk 2.7.4 (2026-11-05)

- [`extract_variants_from_vcf()`](https://campbio.github.io/musicatk/reference/extract_variants_from_vcf.md)
  with `multiallele = "expand"` gives each sample only the alternate
  alleles in its GT; before, a sample carrying any alternate allele at a
  multiallelic site got all of them
  ([\#106](https://github.com/campbio/musicatk/issues/106)).
- `multiallele = "exclude"` returns `alt` as a character column and no
  longer drops every indel from an `ExpandedVCF`
  ([\#110](https://github.com/campbio/musicatk/issues/110)).
- VCFs without a GT field (for example from Strelka) keep all variants
  passing the filter, with a message; before, they returned `NULL`. Such
  a VCF with several sample columns needs `id` or `rename`, and one
  without sample columns needs `rename`
  ([\#111](https://github.com/campbio/musicatk/issues/111)).
- `extra_fields` keeps the column name of a single INFO field, gives
  per-allele (`Number=A`) fields the value for each allele, and joins
  other multi-value fields with commas
  ([\#121](https://github.com/campbio/musicatk/issues/121)).
- [`extract_variants_from_vcf_file()`](https://campbio.github.io/musicatk/reference/extract_variants_from_vcf_file.md)
  with `fix_vcf_errors = TRUE` removes malformed lines and reads the
  rest, with a warning; before, it returned the function
  [`stats::dt`](https://rdrr.io/r/stats/TDist.html)
  ([\#112](https://github.com/campbio/musicatk/issues/112)).
- [`extract_variants()`](https://campbio.github.io/musicatk/reference/extract_variants.md)
  reads `.vcf.gz` and `.maf.gz` files
  ([\#113](https://github.com/campbio/musicatk/issues/113)).
- [`create_musica_from_variants()`](https://campbio.github.io/musicatk/reference/create_musica_from_variants.md)
  accepts a matrix and factor columns
  ([\#114](https://github.com/campbio/musicatk/issues/114)), and reads
  lowercase bases as uppercase instead of removing them
  ([\#123](https://github.com/campbio/musicatk/issues/123)).
- [`create_musica_from_variants()`](https://campbio.github.io/musicatk/reference/create_musica_from_variants.md)
  moves VCF-style deletions to start at the first deleted base, as in
  MAF files, so a deletion gets the same ID83 bin from either format.
  ID83 counts from VCF input can change
  ([\#108](https://github.com/campbio/musicatk/issues/108)).
- Indels whose first base differs between `ref` and `alt` (for example
  `A > GGT`) are removed as complex variants with a message; before,
  they were rewritten as indels
  ([\#109](https://github.com/campbio/musicatk/issues/109)).
- `convert_dbs = TRUE` merges adjacent SBS only within a sample; before,
  SBS from different samples could become one DBS, and unsorted
  neighbours were missed. A run of three or more adjacent SBS becomes
  one variant of type `"MNV"`, which no standard count table includes.
  DBS78 and SBS96 counts can change
  ([\#107](https://github.com/campbio/musicatk/issues/107)).
- Variants on chromosomes missing from the genome are removed with a
  warning; before, they crashed the reference check
  ([\#115](https://github.com/campbio/musicatk/issues/115)).
- [`create_musica_from_counts()`](https://campbio.github.io/musicatk/reference/create_musica_from_counts.md)
  matches rows to motifs by row name; before, it overwrote the row
  names, so tables in another order were mislabelled. COSMIC/SigProfiler
  row names (`A[C>A]A`, `AC>CA`) are converted to musicatk motif names;
  other row names give an error
  ([\#116](https://github.com/campbio/musicatk/issues/116)).

## musicatk 2.7.3 (2026-11-05)

- [`name_signatures()`](https://campbio.github.io/musicatk/reference/name_signatures.md)
  returns the renamed `musica` object (invisibly), so
  `res <- name_signatures(res, ...)` works; before, it returned the
  vector of names. The object passed in is still renamed in place as
  before ([\#154](https://github.com/campbio/musicatk/issues/154)).
- The setters `num_signatures<-`, `other_parameters<-`,
  `credible_intervals<-`, `model_id<-` and `modality<-` now work; they
  could never be called before. `model_id<-` and `modality<-` on a
  `musica` or `result_collection` object also rename or move the stored
  model, so
  [`get_model()`](https://campbio.github.io/musicatk/reference/get_model.md)
  finds it by the new id or modality
  ([\#156](https://github.com/campbio/musicatk/issues/156)).
- `hyperparameter<-` on a `musica` object now assigns the value; before,
  it always failed
  ([\#157](https://github.com/campbio/musicatk/issues/157)).
- [`subset_musica_by_annotation()`](https://campbio.github.io/musicatk/reference/subset_musica_by_annotation.md)
  gives its intended error when the requested values are missing
  ([\#163](https://github.com/campbio/musicatk/issues/163)).
- `samp_annot<-` accepts Date and date-time (POSIXct, POSIXlt) vectors,
  and `variants<-` accepts a `data.frame`
  ([\#164](https://github.com/campbio/musicatk/issues/164)).
- [`subset_variants_by_samples()`](https://campbio.github.io/musicatk/reference/subset_variants_by_samples.md)
  returns all variants of every requested sample; with several names it
  returned only some of them
  ([\#48](https://github.com/campbio/musicatk/issues/48)).

## musicatk 2.7.2 (2026-11-04)

- Samples are now matched by name everywhere.
  [`sample_names()`](https://campbio.github.io/musicatk/reference/sample_names.md)
  (the `Samples` column of the sample annotations) sets the sample
  order; count tables and stored exposures follow it, and new validity
  methods for `musica`, `result_model` and `result_collection` check
  this ([\#153](https://github.com/campbio/musicatk/issues/153),
  [\#160](https://github.com/campbio/musicatk/issues/160)). Objects
  saved with older versions whose tables are out of order give an error
  asking to rebuild the table with `overwrite = TRUE`; a
  `full_benchmark` saved with an older version must be recreated with
  [`create_benchmark()`](https://campbio.github.io/musicatk/reference/create_benchmark.md).
- [`exposure_differential_analysis()`](https://campbio.github.io/musicatk/reference/exposure_differential_analysis.md),
  [`plot_heatmap()`](https://campbio.github.io/musicatk/reference/plot_heatmap.md)
  and
  [`plot_cluster()`](https://campbio.github.io/musicatk/reference/plot_cluster.md)
  pair annotations with exposures by sample name; before, results were
  wrong when the orders differed, as in the shipped `res_annot`
  ([\#153](https://github.com/campbio/musicatk/issues/153)).
  `plot_cluster(group = "annotation")` now uses the `annotation`
  argument ([\#172](https://github.com/campbio/musicatk/issues/172)).
- The shipped musica datasets and `full_benchmark_example` were repaired
  so their annotations, count tables and exposures share one sample
  order; no count or exposure values changed. The vignette now matches
  `sample_annotations.txt` to the samples by name; before, 6 of 7
  samples got the wrong `Tumor_Subtypes` label.
- [`sample_names()`](https://campbio.github.io/musicatk/reference/sample_names.md)
  returns a character vector and no longer partially matches a `Sample`
  column ([\#158](https://github.com/campbio/musicatk/issues/158)).
- [`create_musica_from_counts()`](https://campbio.github.io/musicatk/reference/create_musica_from_counts.md)
  stores the column names as sample names, so its objects can be
  annotated; it stops on missing or duplicated column names
  ([\#159](https://github.com/campbio/musicatk/issues/159)).
- [`subset_musica_by_counts()`](https://campbio.github.io/musicatk/reference/subset_musica_by_counts.md)
  and
  [`subset_musica_by_annotation()`](https://campbio.github.io/musicatk/reference/subset_musica_by_annotation.md)
  also subset stored exposures
  ([\#155](https://github.com/campbio/musicatk/issues/155)).
- Count tables no longer get all-zero columns for samples removed by
  subsetting ([\#134](https://github.com/campbio/musicatk/issues/134)),
  IND83 columns are named correctly
  ([\#131](https://github.com/campbio/musicatk/issues/131)), and
  [`combine_count_tables()`](https://campbio.github.io/musicatk/reference/combine_count_tables.md)
  aligns samples by name
  ([\#133](https://github.com/campbio/musicatk/issues/133)).
- [`add_result()`](https://campbio.github.io/musicatk/reference/add_result.md)
  matches exposure columns to the samples by name and puts them in
  sample order; unknown or missing sample names give an error.
- [`combine_predict_grid()`](https://campbio.github.io/musicatk/reference/combine_predict_grid.md)
  returns exposures in sample order and sets `num_signatures` and
  `model_id`; it stops when the models share samples
  ([\#144](https://github.com/campbio/musicatk/issues/144)).
- [`create_benchmark()`](https://campbio.github.io/musicatk/reference/create_benchmark.md)
  stores true exposures as signatures x samples and matches them to the
  count table by sample name; either orientation is accepted
  ([\#194](https://github.com/campbio/musicatk/issues/194)).

## musicatk 2.2.1 (2025-07-15)

- Removed conclust dependency
- Fixed plotting issues with indels
- Cosmetic changes to k value and plotting code

## musicatk 2.2.0 (2025-04-15)

- Updated version number to match Bioconductor

## musicatk 2.0.0 (2024-10-30)

- Restructure of the musica class to contain mutational signature
  discovery and prediction results, thus eliminating the need for the
  musica_result class.
- Added new functionality to help determine the correct number of
  signatures to predict (k-value).
- Musica objects can be created from variants or directly from count
  tables.

## musicatk 1.14.1 (2024-07-13)

- Removed deconstructSigs

## musicatk 1.14.0 (2024-05-03)

- Updated version number to match Bioconductor
- Fixed some minor bugs and dependencies

## musicatk 1.10.0 (2023-10-16)

- Updated version number to match Bioconductor

## musicatk 1.8.0 (2023-04-11)

- Updated version number to match Bioconductor

## musicatk 1.3.1 (2021-10-10)

- Updated version number to match Bioconductor

## musicatk 1.2.1 (2021-08-08)

- Fixed bug in fonts for some plots
- Added documentation site generated with pkgdown
- Added Shiny UI for interactive analysis of mutational signatures

## musicatk 1.2.0 (2021-08-08)

- Generated new release for Bioconductor 3.13

## musicatk 1.1.2 (2021-02-03)

- Added new functionality for analysis including clustering sample
  exposures using a variety of methods (e.g. k-means), differential
  exposure using a variety of methods (e.g., Wilcoxon rank-sum, Kruskal
  Wallis, GLM), and heatmap creation. Fixed a bug causing incorrect
  counting of mutations during creation of indel tables.
