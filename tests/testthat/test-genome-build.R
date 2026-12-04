library(musicatk)

test_that("supported_genomes lists the builds for each table (#227)", {
  expect_identical(supported_genomes(), c("hg19", "hg38", "mm9", "mm10"))
  expect_identical(supported_genomes("Transcript_Strand"), c("hg19", "hg38"))
  expect_identical(supported_genomes("Replication_Strand"), c("hg19", "hg38"))
})

test_that("supported_genomes rejects other strand types", {
  expect_error(supported_genomes("Strand"), regexp = "strand_type must be")
  expect_error(
    supported_genomes(c("Transcript_Strand", "Replication_Strand")),
    regexp = "strand_type must be"
  )
})

test_that("select_genome stops clearly for more than one build", {
  expect_error(
    select_genome(c("hg19", "hg38")),
    regexp = "That genome build is not currently selectable"
  )
})

test_that("select_genome takes a build number", {
  expect_identical(select_genome(38), select_genome("hg38"))
})

test_that("annotate_transcript_strand takes build names like select_genome", {
  # Issue #223
  data(musica)
  by_name <- musica
  annotate_transcript_strand(by_name, "hg38", build_table = FALSE)
  for (build in c("HG38", "GRCh38", "38")) {
    other <- musica
    annotate_transcript_strand(other, build, build_table = FALSE)
    expect_identical(
      variants(other)$Transcript_Strand,
      variants(by_name)$Transcript_Strand
    )
  }
})

test_that("annotate_transcript_strand rejects mouse builds clearly", {
  data(musica)
  # With no recorded build, so the build isn't rejected as a mismatch
  genome_build(musica) <- NA
  expect_error(
    annotate_transcript_strand(musica, "mm10"),
    regexp = "Please select hg19, hg38, or provide a TxDb object"
  )
  # A recorded build without bundled strand data (#225)
  genome_build(musica) <- "mm10"
  expect_error(
    annotate_transcript_strand(musica),
    regexp = "Please select hg19, hg38, or provide a TxDb object"
  )
  expect_error(
    annotate_replication_strand(musica),
    regexp = "Replication strand data is bundled for hg19 and hg38 only"
  )
  genome_build(musica) <- "hs1"
  expect_error(
    build_standard_table(musica, modality = "SBS96", overwrite = TRUE),
    regexp = "not currently selectable"
  )
})

# The genome build of each sample, recorded in the musica object (#225) ----

# musica_sbs96_tiny's variants, made into a musica object again with hg38
tiny_from_variants <- function() {
  v <- as.data.frame(variants(musica_sbs96_tiny))
  v <- v[, c("chr", "start", "end", "ref", "alt", "sample")]
  v$sample <- as.character(v$sample)
  create_musica_from_variants(v, select_genome("hg38"), verbose = FALSE)
}

# A musica object as saved by a version without the genome_build slot
without_build_slot <- function(x) {
  attr(x, "genome_build") <- NULL
  x
}

# The same object with its builds set, without its count tables
with_builds <- function(x, builds) {
  genome_build(x) <- builds
  tables(x) <- list()
  x
}

test_that("create_musica_from_variants records the build of each sample", {
  m <- tiny_from_variants()
  expect_identical(
    genome_build(m),
    stats::setNames(rep("hg38", 2), sample_names(m))
  )
})

test_that("create_musica_from_counts records no build", {
  counts <- get_count_table(extract_count_tables(musica_sbs96_tiny)$SBS96)
  m <- create_musica_from_counts(counts, "SBS96")
  expect_identical(
    genome_build(m),
    stats::setNames(rep(NA_character_, 2), sample_names(m))
  )
  expect_identical(methods::slot(m, "genome_build"), character(0))
})

test_that("genome_build<- normalizes, recycles and matches by name", {
  m <- musica_sbs96_tiny
  samples <- sample_names(m)
  genome_build(m) <- "GRCh37"
  expect_identical(genome_build(m), stats::setNames(rep("hg19", 2), samples))
  # An NCBI patch release is on its build's coordinates
  genome_build(m) <- "GRCh38.p14"
  expect_identical(genome_build(m), stats::setNames(rep("hg38", 2), samples))
  # A recorded build is replaced
  genome_build(m) <- c("38", "hs1")
  expect_identical(genome_build(m), stats::setNames(c("hg38", "hs1"), samples))
  genome_build(m) <- stats::setNames(c("mm10", NA), rev(samples))
  expect_identical(genome_build(m), stats::setNames(c(NA, "mm10"), samples))
  genome_build(m) <- NA
  expect_identical(
    genome_build(m),
    stats::setNames(rep(NA_character_, 2), samples)
  )
  # An empty name is no build
  genome_build(m) <- ""
  expect_identical(
    genome_build(m),
    stats::setNames(rep(NA_character_, 2), samples)
  )
})

test_that("genome_build<- works on an object with no samples", {
  m <- subset_musica_by_counts(musica_sbs96_tiny, "SBS96", Inf)
  expect_length(sample_names(m), 0)
  genome_build(m) <- "hg38"
  expect_identical(genome_build(m), stats::setNames(character(0),
                                                    character(0)))
})

test_that("genome_build<- stops on a wrong length or wrong names", {
  m <- musica_sbs96_tiny
  expect_error(
    genome_build(m) <- c("hg38", "hg38", "hg38"),
    regexp = "one build for every sample, or one per sample"
  )
  expect_error(
    genome_build(m) <- character(0),
    regexp = "one build for every sample, or one per sample"
  )
  expect_error(
    genome_build(m) <- c(a = "hg38", b = "hg19"),
    regexp = "The names of 'value' must be the sample names"
  )
  # One named build would otherwise be set for every sample
  expect_error(
    genome_build(m) <- stats::setNames("hg19", sample_names(m)[2]),
    regexp = "The names of 'value' must be the sample names"
  )
})

test_that("validity rejects builds that aren't aligned with the samples", {
  m <- musica_sbs96_tiny
  methods::slot(m, "genome_build") <- c(a = "hg38", b = "hg38")
  expect_error(methods::validObject(m), regexp = "genome_build")
  methods::slot(m, "genome_build") <- c(hg38 = "hg38")
  expect_error(methods::validObject(m), regexp = "genome_build")
})

test_that("subsetting samples keeps their builds", {
  m <- musica_sbs96
  builds <- stats::setNames(paste0("b", seq_along(sample_names(m))),
                            sample_names(m))
  genome_build(m) <- builds
  by_counts <- subset_musica_by_counts(m, "SBS96", 300)
  expect_lt(length(sample_names(by_counts)), length(builds))
  expect_identical(genome_build(by_counts), builds[sample_names(by_counts)])

  samp_annot(m, "group") <- rep(c("x", "y"), length.out = length(builds))
  by_annot <- subset_musica_by_annotation(m, "group", "y")
  expect_identical(genome_build(by_annot), builds[sample_names(by_annot)])
})

test_that("build_standard_table defaults to the recorded build", {
  default <- with_builds(musica_sbs96_tiny, "hg38")
  given <- default
  build_standard_table(default, modality = "SBS96")
  build_standard_table(given, select_genome("hg38"), "SBS96")
  expect_identical(tables(default), tables(given))

  default <- indel_musica
  given <- indel_musica
  build_standard_table(default, modality = "IND83")
  build_standard_table(given, select_genome("hg38"), "IND83")
  expect_identical(tables(default), tables(given))
})

test_that("strand annotation and SBS192 default to the recorded build", {
  default <- with_builds(musica_sbs96_tiny, "hg38")
  given <- default
  annotate_transcript_strand(default, build_table = FALSE)
  annotate_transcript_strand(given, "hg38", build_table = FALSE)
  annotate_replication_strand(default)
  annotate_replication_strand(given, "hg38")
  expect_identical(variants(default), variants(given))
  expect_identical(tables(default), tables(given))
  build_standard_table(default, modality = "SBS192",
                       strand_type = "Transcript_Strand")
  build_standard_table(given, select_genome("hg38"), "SBS192",
                       "Transcript_Strand")
  expect_identical(tables(default), tables(given))
})

test_that("add_flank_to_variants defaults to the recorded build", {
  default <- with_builds(musica_sbs96_tiny, "hg38")
  given <- default
  add_flank_to_variants(default, flank_start = 1, flank_end = 2)
  add_flank_to_variants(given, select_genome("hg38"), 1, 2)
  expect_identical(variants(default), variants(given))
  expect_identical(tables(default), tables(given))
})

test_that("a build argument that differs from the recorded build stops", {
  m <- with_builds(musica_sbs96_tiny, "hg38")
  hg19 <- select_genome("hg19")
  mismatch <- "on genome build hg19, but the samples are recorded as hg38"
  expect_error(build_standard_table(m, hg19, "SBS96"), regexp = mismatch)
  expect_error(add_flank_to_variants(m, hg19, 1, 2), regexp = mismatch)
  expect_error(annotate_transcript_strand(m, "GRCh37"), regexp = mismatch)
  expect_error(
    annotate_transcript_strand(
      m, TxDb.Hsapiens.UCSC.hg19.knownGene::TxDb.Hsapiens.UCSC.hg19.knownGene
    ),
    regexp = mismatch
  )
  expect_error(annotate_replication_strand(m, "hg19"), regexp = mismatch)
  expect_error(annotate_replication_strand(m, rep_range), regexp = mismatch)
  # The message names both fixes
  expect_error(
    annotate_replication_strand(m, "hg19"),
    regexp = "genome_build(musica) <- \"hg19\"", fixed = TRUE
  )
  expect_identical(variants(m), variants(musica_sbs96_tiny))
})

test_that("builds that aren't known builds aren't compared", {
  # "mm39" and "GRCm39" are the same build under different names
  m <- with_builds(musica_sbs96_tiny, "mm39")
  range <- rep_range_hg38
  GenomeInfoDb::genome(range) <- "GRCm39"
  expect_no_error(annotate_replication_strand(m, range, build_table = FALSE))
  m <- with_builds(musica_sbs96_tiny, "hg38")
  expect_no_error(annotate_replication_strand(m, range, build_table = FALSE))
})

test_that("a build name that isn't a known build isn't a mismatch", {
  m <- with_builds(musica_sbs96_tiny, "hg38")
  expect_error(
    annotate_transcript_strand(m, "banana"),
    regexp = "Please select hg19, hg38, or provide a TxDb object"
  )
  expect_error(
    annotate_replication_strand(m, ""),
    regexp = "Replication strand data is bundled for hg19 and hg38 only"
  )
})

test_that("samples on several builds stop the functions that need one", {
  m <- with_builds(musica_sbs96_tiny, c("hg19", "hg38"))
  mixed <- "The samples are on several genome builds \\(hg19, hg38\\)"
  expect_error(build_standard_table(m, modality = "SBS96"), regexp = mixed)
  expect_error(
    build_standard_table(m, select_genome("hg38"), "SBS96"),
    regexp = mixed
  )
  expect_error(
    add_flank_to_variants(m, flank_start = 1, flank_end = 2),
    regexp = mixed
  )
  expect_error(annotate_transcript_strand(m), regexp = mixed)
  expect_error(annotate_replication_strand(m, "hg38"), regexp = mixed)
})

test_that("no recorded build and no argument stops", {
  m <- with_builds(musica_sbs96_tiny, NA)
  unknown <- "No genome build is recorded for the samples"
  expect_error(build_standard_table(m, modality = "SBS96"), regexp = unknown)
  expect_error(
    add_flank_to_variants(m, flank_start = 1, flank_end = 2),
    regexp = unknown
  )
  expect_error(annotate_transcript_strand(m), regexp = unknown)
  expect_error(annotate_replication_strand(m), regexp = unknown)
})

test_that("an argument is used unchecked when either build is unknown", {
  # The argument has no build of its own
  m <- with_builds(musica_sbs96_tiny, "hg19")
  untagged <- rep_range_hg38
  GenomeInfoDb::genome(untagged) <- NA
  expect_no_error(annotate_replication_strand(m, untagged))

  # The object has no build, and the argument's build isn't recorded
  m <- with_builds(musica_sbs96_tiny, NA)
  annotate_transcript_strand(m, "hg38", build_table = FALSE)
  annotate_replication_strand(m, "hg38", build_table = FALSE)
  add_flank_to_variants(m, select_genome("hg38"), 1, 2, build_table = FALSE)
  build_standard_table(m, select_genome("hg38"), "SBS96")
  expect_true("SBS96" %in% names(tables(m)))
  expect_true(all(is.na(genome_build(m))))
})

test_that("g must be a BSgenome or NULL", {
  m <- with_builds(musica_sbs96_tiny, "hg38")
  expect_error(
    build_standard_table(m, "SBS96"),
    regexp = "'g' must be a BSgenome object or NULL.*modality = "
  )
  expect_error(
    add_flank_to_variants(m, 1, 2),
    regexp = "'g' must be a BSgenome object or NULL.*flank_start = "
  )
})

test_that("the default genome stops when chromosome naming styles differ", {
  m <- with_builds(musica_sbs96_tiny, "hg38")
  v <- variants(m)
  v$chr <- sub("^chr", "", v$chr)
  variants(m) <- v
  style <- "naming style"
  expect_error(build_standard_table(m, modality = "SBS96"), regexp = style)
  expect_error(
    add_flank_to_variants(m, flank_start = 1, flank_end = 2),
    regexp = style
  )

  # Only when none of them are in the genome
  m <- with_builds(musica_sbs96_tiny, "hg38")
  v <- variants(m)
  v$chr[1] <- "1"
  variants(m) <- v
  error <- tryCatch(
    build_standard_table(m, modality = "SBS96"),
    error = function(e) e
  )
  expect_false(grepl(style, conditionMessage(error)))
})

test_that("objects saved without the genome_build slot still work", {
  old <- without_build_slot(musica_sbs96_tiny)
  expect_false(methods::.hasSlot(old, "genome_build"))
  expect_error(methods::validObject(old))
  expect_identical(
    genome_build(old),
    stats::setNames(rep(NA_character_, 2), sample_names(old))
  )

  # Upgraded when changed or subsetted
  subset <- subset_musica_by_counts(old, "SBS96", 0)
  expect_true(methods::.hasSlot(subset, "genome_build"))
  expect_true(methods::validObject(subset))

  annotated <- old
  annotate_transcript_strand(annotated, "hg38", build_table = FALSE)
  expect_true(methods::.hasSlot(annotated, "genome_build"))
  annotated <- old
  annotate_replication_strand(annotated, "hg38", build_table = FALSE)
  expect_true(methods::.hasSlot(annotated, "genome_build"))
  flanked <- old
  add_flank_to_variants(flanked, select_genome("hg38"), 1, 2,
                        build_table = FALSE)
  expect_true(methods::.hasSlot(flanked, "genome_build"))
  annotated <- old
  samp_annot(annotated, "group") <- c("a", "b")
  expect_true(methods::.hasSlot(annotated, "genome_build"))

  built <- old
  expect_warning(
    build_standard_table(built, select_genome("hg38"), "SBS96",
                         overwrite = TRUE),
    regexp = "Overwriting"
  )
  expect_true(methods::.hasSlot(built, "genome_build"))

  set <- old
  genome_build(set) <- "hg38"
  expect_identical(genome_build(set), genome_build(musica_sbs96_tiny))

  # The build of an upgraded object is unknown
  expect_error(
    build_standard_table(old, modality = "SBS96", overwrite = TRUE),
    regexp = "No genome build is recorded"
  )

  updated <- updateObject(old)
  expect_true(methods::validObject(updated))
  expect_identical(methods::slot(updated, "genome_build"), character(0))

  # Printing doesn't stop on the missing slot
  expect_output(methods::show(old), "Slot \"genome_build\"")
})

test_that("updateObject adds the slot to a benchmark's ground truth", {
  fb <- full_benchmark_example
  methods::slot(fb, "ground_truth", check = FALSE) <-
    without_build_slot(ground_truth(fb))
  updated <- updateObject(fb)
  expect_true(methods::.hasSlot(ground_truth(updated), "genome_build"))
  expect_true(methods::validObject(ground_truth(updated)))
})

test_that("the bundled musica objects record hg38", {
  for (name in c("musica", "musica_annot", "musica_sbs96",
                 "musica_sbs96_tiny", "res", "res_annot", "dbs_musica",
                 "indel_musica")) {
    x <- get(name)
    expect_true(methods::.hasSlot(x, "genome_build"), info = name)
    expect_identical(
      genome_build(x),
      stats::setNames(rep("hg38", length(sample_names(x))), sample_names(x)),
      info = name
    )
  }
  # The benchmark's ground truth comes from counts, so it records no build
  truth <- ground_truth(full_benchmark_example)
  expect_true(methods::.hasSlot(truth, "genome_build"))
  expect_true(all(is.na(genome_build(truth))))
})
