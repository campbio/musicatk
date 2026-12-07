library(musicatk)

# compare_cosmic_v3() also draws a plot; keep it out of the test directory
.quiet_compare <- function(...) {
  path <- withr::local_tempfile(fileext = ".pdf")
  grDevices::pdf(path)
  on.exit(grDevices::dev.off(), add = TRUE)
  compare_cosmic_v3(...)
}

# The same, without the message that names the catalogue used
.silent_compare <- function(...) suppressMessages(.quiet_compare(...))

# The messages of .quiet_compare(...), its result in "value"
.compare_messages <- function(...) {
  value <- NULL
  messages <- testthat::capture_messages(value <- .quiet_compare(...))
  list(messages = messages, value = value)
}

# The comparison compare_cosmic_v3() should return against a given catalogue,
# which it names in the "cosmic_catalogue" attribute
.expected <- function(musica, modality, model_id, cosmic, threshold) {
  expected <- sig_compare(
    sig1 = signatures(musica, "result", modality, model_id),
    sig2 = signatures(cosmic), threshold = threshold
  )
  attr(expected, "cosmic_catalogue") <- deparse(substitute(cosmic))
  expected
}

# x with every sample recorded on one build, NA for none
.on_build <- function(x, build) {
  genome_build(x) <- build
  x
}

# A small DBS78 model to compare, predicted from the v3.0 DBS signatures
.dbs_model <- function() {
  data(dbs_musica)
  withr::with_seed(1, predict_exposure(dbs_musica, "DBS78",
    cosmic_v3_dbs_sigs, "lda",
    model_id = "dbs", make_copy = TRUE
  ))
}

test_that("the v3.0 objects are still COSMIC v3.0 (ADR 0003)", {
  expect_identical(ncol(signatures(cosmic_v3_sbs_sigs)), 67L)
  expect_identical(ncol(signatures(cosmic_v3_dbs_sigs)), 11L)
  expect_identical(ncol(signatures(cosmic_v3_indel_sigs)), 17L)
  expect_identical(ncol(signatures(cosmic_v3_sbs_sigs_exome)), 65L)
  expect_identical(model_id(cosmic_v3_sbs_sigs), "Cosmic_v3_SBS_Genome")
  expect_identical(model_id(cosmic_v3_dbs_sigs), "Cosmic_v3_DBS_Genome")
  expect_identical(model_id(cosmic_v3_indel_sigs), "Cosmic_v3_Indel_Genome")
  expect_identical(model_id(cosmic_v3_sbs_sigs_exome), "Cosmic_v3_SNV_Exome")
})

test_that("the v3.6 objects have the published signature counts", {
  expect_identical(ncol(signatures(cosmic_v3_6_sbs_sigs_grch37)), 101L)
  expect_identical(ncol(signatures(cosmic_v3_6_dbs_sigs_grch37)), 22L)
  expect_identical(ncol(signatures(cosmic_v3_6_indel_sigs)), 25L)
  expect_identical(
    colnames(signatures(cosmic_v3_6_sbs_sigs_grch38)),
    colnames(signatures(cosmic_v3_6_sbs_sigs_grch37))
  )
  expect_identical(
    colnames(signatures(cosmic_v3_6_dbs_sigs_grch38)),
    colnames(signatures(cosmic_v3_6_dbs_sigs_grch37))
  )
  # GRCh37 and GRCh38 catalogues are normalized differently
  expect_false(isTRUE(all.equal(
    signatures(cosmic_v3_6_sbs_sigs_grch38),
    signatures(cosmic_v3_6_sbs_sigs_grch37)
  )))
  expect_false(isTRUE(all.equal(
    signatures(cosmic_v3_6_dbs_sigs_grch38),
    signatures(cosmic_v3_6_dbs_sigs_grch37)
  )))
  # The exome catalogues have the genome signatures, normalized to the exome
  for (exome in list(
    cosmic_v3_6_sbs_sigs_grch37_exome, cosmic_v3_6_sbs_sigs_grch38_exome
  )) {
    expect_identical(
      dimnames(signatures(exome)),
      dimnames(signatures(cosmic_v3_6_sbs_sigs_grch37))
    )
  }
  expect_false(isTRUE(all.equal(
    signatures(cosmic_v3_6_sbs_sigs_grch37_exome),
    signatures(cosmic_v3_6_sbs_sigs_grch37)
  )))
  expect_false(isTRUE(all.equal(
    signatures(cosmic_v3_6_sbs_sigs_grch38_exome),
    signatures(cosmic_v3_6_sbs_sigs_grch37_exome)
  )))
  # Motifs in the same order as the v3.0 objects
  expect_identical(
    rownames(signatures(cosmic_v3_6_sbs_sigs_grch37)),
    rownames(signatures(cosmic_v3_sbs_sigs))
  )
  expect_identical(
    rownames(signatures(cosmic_v3_6_indel_sigs)),
    rownames(signatures(cosmic_v3_indel_sigs))
  )
})

test_that("the v3.6 objects carry no exposures and name version and build", {
  objects <- list(
    cosmic_v3_6_sbs_sigs_grch37 = "Cosmic_v3.6_SBS_Genome_GRCh37",
    cosmic_v3_6_sbs_sigs_grch38 = "Cosmic_v3.6_SBS_Genome_GRCh38",
    cosmic_v3_6_sbs_sigs_grch37_exome = "Cosmic_v3.6_SBS_Exome_GRCh37",
    cosmic_v3_6_sbs_sigs_grch38_exome = "Cosmic_v3.6_SBS_Exome_GRCh38",
    cosmic_v3_6_dbs_sigs_grch37 = "Cosmic_v3.6_DBS_Genome_GRCh37",
    cosmic_v3_6_dbs_sigs_grch38 = "Cosmic_v3.6_DBS_Genome_GRCh38",
    cosmic_v3_6_indel_sigs = "Cosmic_v3.6_Indel_Genome"
  )
  for (name in names(objects)) {
    obj <- get(name)
    expect_identical(model_id(obj), objects[[name]])
    expect_identical(dim(exposures(obj)), c(0L, 0L))
    expect_type(exposures(obj), "double")
  }
})

test_that("compare_cosmic_v3 defaults to the latest SBS catalogue per build", {
  data(res)
  expect_message(
    hg19 <- .quiet_compare(.on_build(res, "hg19"), "res", "genome",
      threshold = 0.5
    ),
    "COSMIC v3.6 SBS96 genome signatures \\(GRCh37\\)"
  )
  expect_equal(hg19, .expected(res, "SBS96", "res",
    cosmic_v3_6_sbs_sigs_grch37, 0.5
  ))
  # res records hg38, and genome_build defaults to the recorded build
  expect_message(
    hg38 <- .quiet_compare(res, "res", "genome", threshold = 0.5),
    "COSMIC v3.6 SBS96 genome signatures \\(GRCh38\\)"
  )
  expect_equal(hg38, .expected(res, "SBS96", "res",
    cosmic_v3_6_sbs_sigs_grch38, 0.5
  ))
  expect_equal(
    .silent_compare(res, "res", "genome", genome_build = "hg38",
      threshold = 0.5
    ),
    hg38
  )
  expect_equal(
    .silent_compare(res, "res", "genome", genome_build = "GRCh38",
      threshold = 0.5
    ),
    hg38
  )
  expect_equal(
    .silent_compare(res, "res", "genome", genome_build = "grch38",
      cosmic_version = "3.6", threshold = 0.5
    ),
    hg38
  )
  expect_equal(
    .silent_compare(res, "res", "genome", genome_build = 38, threshold = 0.5),
    hg38
  )
})

test_that("compare_cosmic_v3(cosmic_version = '3.0') gives the v3.0 result", {
  data(res)
  # v3.0 is GRCh37 only
  res <- .on_build(res, "hg19")
  expect_message(
    got <- .quiet_compare(res, "res", "genome", cosmic_version = "3.0",
      threshold = 0.5
    ),
    "COSMIC v3.0 SBS96 genome signatures \\(GRCh37\\)"
  )
  expect_equal(got, .expected(res, "SBS96", "res", cosmic_v3_sbs_sigs, 0.5))
  expect_equal(
    .silent_compare(res, "res", "genome", cosmic_version = 3.0,
      threshold = 0.5
    ),
    got
  )
  expect_equal(
    .silent_compare(res, "res", "genome", cosmic_version = "v3.0",
      threshold = 0.5
    ),
    got
  )
})

test_that("compare_cosmic_v3 picks the DBS catalogue by version and build", {
  m <- .dbs_model()
  # dbs_musica records hg38
  expect_equal(
    .silent_compare(m, "dbs", "genome", modality = "DBS78",
      threshold = 0.5
    ),
    .expected(m, "DBS78", "dbs", cosmic_v3_6_dbs_sigs_grch38, 0.5)
  )
  m <- .on_build(m, "hg19")
  expect_equal(
    .silent_compare(m, "dbs", "genome", modality = "DBS78",
      threshold = 0.5
    ),
    .expected(m, "DBS78", "dbs", cosmic_v3_6_dbs_sigs_grch37, 0.5)
  )
  expect_equal(
    .silent_compare(m, "dbs", "genome", modality = "DBS78",
      cosmic_version = "3.0", threshold = 0.5
    ),
    .expected(m, "DBS78", "dbs", cosmic_v3_dbs_sigs, 0.5)
  )
})

test_that("compare_cosmic_v3 has one Indel catalogue per version", {
  data(indel_musica)
  g <- select_genome("hg38")
  m <- indel_musica
  build_standard_table(m, g, "IND83")
  m <- withr::with_seed(1, predict_exposure(m, "IND83",
    cosmic_v3_indel_sigs, "lda",
    model_id = "ind", make_copy = TRUE
  ))
  latest <- .expected(m, "IND83", "ind", cosmic_v3_6_indel_sigs, 0.5)
  for (build in c("hg19", "hg38")) {
    expect_message(
      got <- .quiet_compare(m, "ind", "genome", modality = "IND83",
        genome_build = build, threshold = 0.5
      ),
      "COSMIC v3.6 IND83 genome signatures \\(one catalogue for all builds\\)"
    )
    expect_equal(got, latest)
  }
  # The build doesn't pick the catalogue, so a build that differs from the
  # recorded one, a missing build or several builds don't matter
  expect_no_warning(
    .silent_compare(m, "ind", "genome", modality = "IND83",
      genome_build = "hg19", threshold = 0.5
    )
  )
  mixed <- c("hg19", rep("hg38", length(sample_names(m)) - 1))
  for (builds in list(NA, mixed, "mm10")) {
    expect_no_warning(
      got <- .compare_messages(.on_build(m, builds), "ind", "genome",
        modality = "IND83", threshold = 0.5
      )
    )
    # Only the message naming the catalogue
    expect_length(got$messages, 1)
    expect_match(got$messages, "^Comparing to COSMIC v3.6 IND83")
    expect_equal(got$value, latest)
  }
  expect_equal(
    .silent_compare(m, "ind", "genome", modality = "IND83",
      genome_build = "hg38", cosmic_version = "3.0", threshold = 0.5
    ),
    .expected(m, "IND83", "ind", cosmic_v3_indel_sigs, 0.5)
  )
})

test_that("compare_cosmic_v3 picks the exome catalogue by version and build", {
  data(res)
  # res records hg38
  expect_message(
    got <- .quiet_compare(res, "res", "exome", threshold = 0.5),
    "COSMIC v3.6 SBS96 exome signatures \\(GRCh38\\)"
  )
  expect_equal(got, .expected(res, "SBS96", "res",
    cosmic_v3_6_sbs_sigs_grch38_exome, 0.5
  ))
  res <- .on_build(res, "hg19")
  expect_message(
    got <- .quiet_compare(res, "res", "exome", threshold = 0.5),
    "COSMIC v3.6 SBS96 exome signatures \\(GRCh37\\)"
  )
  expect_equal(got, .expected(res, "SBS96", "res",
    cosmic_v3_6_sbs_sigs_grch37_exome, 0.5
  ))
  # v3.0 exome is the catalogue earlier musicatk versions used
  expect_message(
    got <- .quiet_compare(res, "res", "exome", cosmic_version = "3.0",
      threshold = 0.5
    ),
    "COSMIC v3.0 SBS96 exome signatures \\(GRCh37\\)"
  )
  expect_equal(got, .expected(res, "SBS96", "res",
    cosmic_v3_sbs_sigs_exome, 0.5
  ))
  expect_no_warning(
    .silent_compare(res, "res", "exome", threshold = 0.5)
  )
})

test_that("compare_cosmic_v3 errors on a catalogue musicatk doesn't ship", {
  data(res)
  expect_error(
    .quiet_compare(res, "res", "exome", genome_build = "hg38",
      cosmic_version = "3.0"
    ),
    paste0(
      "no COSMIC v3.0 SBS96 exome catalogue for GRCh38. Available for SBS96 ",
      "exome: v3.0 GRCh37, v3.6 GRCh37, v3.6 GRCh38"
    ),
    fixed = TRUE
  )
  expect_error(
    .quiet_compare(res, "res", "genome", genome_build = "hg38",
      cosmic_version = "3.0"
    ),
    paste0(
      "no COSMIC v3.0 SBS96 genome catalogue for GRCh38. Available for SBS96 ",
      "genome: v3.0 GRCh37, v3.6 GRCh37, v3.6 GRCh38"
    ),
    fixed = TRUE
  )
  # Exome catalogues are SBS only
  expect_error(
    .quiet_compare(.dbs_model(), "dbs", "exome", modality = "DBS78"),
    "Only SBS class is available for whole-exome"
  )
})

test_that("compare_cosmic_v3 checks cosmic_version and genome_build", {
  data(res)
  expect_error(
    .quiet_compare(res, "res", "genome", cosmic_version = "2.0"),
    "cosmic_version must be \"latest\" or one of: 3.0, 3.6"
  )
  expect_error(
    .quiet_compare(res, "res", "genome", cosmic_version = NULL),
    "cosmic_version must be"
  )
  expect_error(
    .quiet_compare(res, "res", "genome", genome_build = "mm10"),
    "genome_build must be one of"
  )
  # NULL, also from a Shiny input that has not rendered yet, is the
  # recorded build
  expect_equal(
    .silent_compare(res, "res", "genome", genome_build = NULL,
      threshold = 0.5
    ),
    .expected(res, "SBS96", "res", cosmic_v3_6_sbs_sigs_grch38, 0.5)
  )
})

test_that("compare_cosmic_v3 uses hg19 when no human build is recorded", {
  data(res)
  grch37 <- .expected(res, "SBS96", "res", cosmic_v3_6_sbs_sigs_grch37, 0.5)
  # e.g. an object from create_musica_from_counts()
  none <- .on_build(res, NA)
  expect_message(
    got <- .quiet_compare(none, "res", "genome", threshold = 0.5),
    paste(
      "No genome build is recorded for the samples, so they are compared",
      "to the COSMIC catalogue for hg19 \\(GRCh37\\)"
    )
  )
  expect_equal(got, grch37)
  # COSMIC has no mouse catalogues
  mouse <- .on_build(res, "mm10")
  expect_message(
    got <- .quiet_compare(mouse, "res", "genome", threshold = 0.5),
    paste(
      "The samples are recorded as mm10, which has no COSMIC catalogue,",
      "so they are compared to the catalogue for hg19 \\(GRCh37\\)"
    )
  )
  expect_equal(got, grch37)
  # A given build is used as given, without the message
  got <- .compare_messages(none, "res", "genome", genome_build = "hg38",
    threshold = 0.5
  )
  expect_length(got$messages, 1)
  expect_match(got$messages, "^Comparing to COSMIC")
  expect_equal(
    got$value, .expected(res, "SBS96", "res", cosmic_v3_6_sbs_sigs_grch38, 0.5)
  )
  expect_no_warning(
    .silent_compare(mouse, "res", "genome", genome_build = "hg38",
      threshold = 0.5
    )
  )
})

test_that("compare_cosmic_v3 warns when genome_build differs from the record", {
  data(res)
  # res records hg38
  expect_warning(
    got <- .silent_compare(res, "res", "genome", genome_build = "GRCh37",
      threshold = 0.5
    ),
    "'genome_build' is hg19, but the samples are recorded as hg38"
  )
  expect_equal(
    got, .expected(res, "SBS96", "res", cosmic_v3_6_sbs_sigs_grch37, 0.5)
  )
  # Reproducing a v3.0 result on hg38 samples
  expect_warning(
    got <- .silent_compare(res, "res", "genome", genome_build = "hg19",
      cosmic_version = "3.0", threshold = 0.5
    ),
    "recorded as hg38"
  )
  expect_equal(got, .expected(res, "SBS96", "res", cosmic_v3_sbs_sigs, 0.5))
  # Without it, v3.0 is used for its one build, as before 2.7.35
  expect_message(
    got <- .quiet_compare(res, "res", "genome", cosmic_version = "3.0",
      threshold = 0.5
    ),
    paste(
      "COSMIC v3.0 SBS96 genome signatures are for GRCh37 only, so the",
      "samples, recorded as hg38, are compared to them"
    )
  )
  expect_equal(got, .expected(res, "SBS96", "res", cosmic_v3_sbs_sigs, 0.5))
  expect_no_warning(
    got <- .silent_compare(res, "res", "exome", cosmic_version = "3.0",
      threshold = 0.5
    )
  )
  expect_equal(got, .expected(res, "SBS96", "res",
    cosmic_v3_sbs_sigs_exome, 0.5
  ))
  got <- .silent_compare(.dbs_model(), "dbs", "genome", modality = "DBS78",
    cosmic_version = "3.0", threshold = 0.5
  )
  expect_identical(attr(got, "cosmic_catalogue"), "cosmic_v3_dbs_sigs")
  # A given build without a v3.0 catalogue still stops
  expect_error(
    .quiet_compare(res, "res", "genome", genome_build = "hg38",
      cosmic_version = "3.0"
    ),
    "v3.6 GRCh38$"
  )
})

test_that("compare_cosmic_v3 needs genome_build for mixed builds", {
  data(res)
  n <- length(sample_names(res))
  mixed <- .on_build(res, c("hg19", rep("hg38", n - 1)))
  expect_error(
    .quiet_compare(mixed, "res", "genome", threshold = 0.5),
    "on several genome builds \\(hg19, hg38\\).*Pass 'genome_build'"
  )
  expect_warning(
    got <- .silent_compare(mixed, "res", "genome", genome_build = "hg19",
      threshold = 0.5
    ),
    "'genome_build' is hg19, but some samples are recorded as hg38"
  )
  # Also when the other samples have no build or a mouse build
  for (other in c(NA, "mm10")) {
    expect_warning(
      .silent_compare(.on_build(res, c(other, rep("hg38", n - 1))), "res",
        "genome", genome_build = "hg19", threshold = 0.5
      ),
      "some samples are recorded as hg38"
    )
  }
  expect_equal(
    got, .expected(res, "SBS96", "res", cosmic_v3_6_sbs_sigs_grch37, 0.5)
  )
})

test_that("compare_results() returns the matches above the threshold", {
  data(res)
  sigs <- signatures(res, "result", "SBS96", "res")
  path <- withr::local_tempfile(fileext = ".pdf")
  grDevices::pdf(path)
  comparison <- compare_results(res, "res", "res", threshold = 0.8)
  grDevices::dev.off()
  expect_equal(comparison, sig_compare(sigs, sigs, threshold = 0.8))
  # each signature matches itself, most similar first
  self <- comparison$x_sig_name == comparison$y_sig_name
  expect_setequal(comparison$x_sig_name[self], colnames(sigs))
  expect_false(is.unsorted(rev(comparison$cosine)))
  expect_error(
    compare_results(res, "not_a_model", "res"),
    regexp = "not_a_model is not a valid model_id"
  )
  expect_error(
    sig_compare(sigs, sigs[, 1, drop = FALSE] * 0 + 1 / 96, threshold = 0.99),
    regexp = "No matches found"
  )
})
