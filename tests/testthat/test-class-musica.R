library(musicatk)

test_that("sample_names() reads the Samples column exactly, as character", {
  variants <- data.table::data.table(
    chr = "chr1", start = 10, end = 10, ref = "C", alt = "A",
    sample = factor(c("s2", "s1")), Variant_Type = "SBS"
  )
  annot <- data.frame(
    Samples = factor(c("s2", "s1"), levels = c("s2", "s1")),
    Sample = c("user_a", "user_b")
  )
  musica <- new("musica", variants = variants, sample_annotations = annot)
  expect_identical(sample_names(musica), c("s2", "s1"))
})

test_that("create_musica_from_counts() sets sample names for annotation", {
  data(musica_sbs96)
  counts <- get_count_table(tables(musica_sbs96)$SBS96)
  musica <- create_musica_from_counts(counts, "SBS96")
  expect_identical(sample_names(musica), colnames(counts))

  samp_annot(musica, "group") <- rep(c("a", "b"), c(6, 6))
  expect_identical(samp_annot(musica)$group, rep(c("a", "b"), c(6, 6)))

  unnamed <- unname(counts)
  expect_error(
    create_musica_from_counts(unnamed, "SBS96"),
    regexp = "'x' must have column names"
  )
  duplicated_names <- counts
  colnames(duplicated_names)[2] <- colnames(duplicated_names)[1]
  expect_error(
    create_musica_from_counts(duplicated_names, "SBS96"),
    regexp = "must be unique"
  )
})

test_that("sample_names() without annotations keeps the variant level order", {
  variants <- data.table::data.table(
    chr = "chr1", start = 10, end = 10, ref = "C", alt = "A",
    sample = factor(c("b", "a", "b"), levels = c("stale", "b", "a")),
    Variant_Type = "SBS"
  )
  musica <- new("musica", variants = variants)
  expect_identical(sample_names(musica), c("b", "a"))
})

test_that("Subsetting a musica object also subsets its results", {
  data(res_annot)
  lung <- subset_musica_by_annotation(res_annot, "Tumor_Subtypes", "Lung")
  lung_exposures <- exposures(lung, "result", "SBS96", "res_annot")
  expect_identical(colnames(lung_exposures), sample_names(lung))
  expect_length(sample_names(lung), 8)
  expect_identical(levels(variants(lung)$sample), sample_names(lung))

  counts <- get_count_table(tables(res_annot)$SBS96)
  keep <- colnames(counts)[colSums(counts) >= 300]
  high <- subset_musica_by_counts(res_annot, "SBS96", 300)
  expect_setequal(sample_names(high), keep)
  expect_identical(
    colnames(exposures(high, "result", "SBS96", "res_annot")),
    sample_names(high)
  )
})

test_that("Shipped musica objects satisfy the sample alignment invariant", {
  datasets <- c(
    "musica", "musica_annot", "musica_sbs96", "musica_sbs96_tiny",
    "dbs_musica", "indel_musica", "res", "res_annot"
  )
  for (dataset in datasets) {
    env <- new.env()
    data(list = dataset, envir = env)
    expect_true(validObject(get(dataset, envir = env)), label = dataset)
  }
  data(full_benchmark_example)
  expect_true(validObject(ground_truth(full_benchmark_example)))
})

test_that("musica validity rejects misaligned samples", {
  data(res_annot)
  samples <- sample_names(res_annot)
  sbs96 <- tables(res_annot)$SBS96
  reversed <- sbs96
  reversed@count_table <- get_count_table(sbs96)[, rev(samples)]

  expect_error(
    new("musica",
      variants = variants(res_annot),
      count_tables = list(SBS96 = reversed),
      sample_annotations = samp_annot(res_annot)
    ),
    regexp = "columns of count table 'SBS96'"
  )
  expect_error(
    tables(res_annot) <- list(SBS96 = reversed),
    regexp = "columns of count table 'SBS96'"
  )
  expect_error(
    new("musica",
      variants = variants(res_annot),
      sample_annotations = data.frame(Samples = samples[-1])
    ),
    regexp = "variant samples are missing"
  )
  expect_error(
    new("musica",
      sample_annotations = data.frame(Samples = c("a", "a"))
    ),
    regexp = "must be unique"
  )

  model <- get_model(res_annot, "result", "SBS96", "res_annot")
  model@exposures <- exposures(model)[, rev(samples)]
  results <- result_list(res_annot)
  results[["result"]]@modality[["SBS96"]][["res_annot"]] <- model
  expect_error(
    result_list(res_annot) <- results,
    regexp = "exposures of model 'res_annot'"
  )
})

test_that("result_model and result_collection validity", {
  data(res)
  model <- get_model(res, "result", "SBS96", "res")
  wrong_names <- exposures(model)
  rownames(wrong_names) <- c("x", "y", "z")
  expect_error(
    new("result_model",
      signatures = signatures(model), exposures = wrong_names
    ),
    regexp = "rownames of 'exposures' must match"
  )
  expect_error(
    new("result_collection",
      modality = S4Vectors::SimpleList(SBS96 = list(res = "not a model"))
    ),
    regexp = "result_model"
  )
})

test_that("Exposure setters and add_result() check sample alignment", {
  data(res_annot)
  samples <- sample_names(res_annot)
  model <- get_model(res_annot, "result", "SBS96", "res_annot")
  reversed <- exposures(model)[, rev(samples)]

  expect_error(
    exposures(res_annot, "result", "SBS96", "res_annot") <- reversed,
    regexp = "exposures of model 'res_annot'"
  )
  # add_result() matches columns by name and puts them in sample order
  added <- add_result(signatures(model), reversed, res_annot, "result",
    "SBS96", "reversed",
    make_copy = TRUE
  )
  expect_identical(
    exposures(added, "result", "SBS96", "reversed"),
    exposures(model)
  )
  renamed <- exposures(model)
  colnames(renamed)[1] <- "not_a_sample"
  expect_error(
    add_result(signatures(model), renamed, res_annot, "result", "SBS96",
      "renamed",
      make_copy = TRUE
    ),
    regexp = "exposures of model 'renamed'"
  )
  expect_error(
    add_result(signatures(model), unname(exposures(model)), res_annot,
      "result", "SBS96", "unnamed",
      make_copy = TRUE
    ),
    regexp = "exposures of model 'unnamed'"
  )
})

test_that("Count-only objects from older versions still have sample names", {
  data(musica_sbs96)
  sbs96 <- tables(musica_sbs96)$SBS96
  # Shape of a create_musica_from_counts() object saved before 2.7.2:
  # a count table, no variants and no sample annotations
  legacy <- new("musica")
  legacy@count_tables <- list(SBS96 = sbs96)
  expect_identical(sample_names(legacy), colnames(get_count_table(sbs96)))
  expect_true(validObject(legacy))
  samp_annot(legacy, "group") <- rep(c("a", "b"), c(6, 6))
  expect_identical(samp_annot(legacy)$group, rep(c("a", "b"), c(6, 6)))
})

test_that("subset_variants_by_samples() keeps every requested sample", {
  data(musica)
  samples <- sample_names(musica)[1:2]
  subset <- subset_variants_by_samples(musica, samples)
  expect_equal(nrow(subset), sum(variants(musica)$sample %in% samples))
  expect_setequal(as.character(unique(subset$sample)), samples)
})

test_that("subset_musica_by_annotation() reports values that are missing", {
  data(res_annot)
  expect_error(
    subset_musica_by_annotation(res_annot, "Tumor_Subtypes", c("Nope", "No")),
    regexp = "Nope, No not present in Tumor_Subtypes column",
    fixed = TRUE
  )
})

test_that("samp_annot<- accepts Date and date-time vectors", {
  data(musica)
  n <- length(sample_names(musica))
  dates <- rep(as.Date("2026-01-01"), n)
  samp_annot(musica, "date") <- dates
  expect_identical(samp_annot(musica)$date, dates)
  times <- rep(as.POSIXct("2026-01-01 10:00:00", tz = "UTC"), n)
  samp_annot(musica, "time") <- times
  expect_identical(samp_annot(musica)$time, times)
  expect_error(
    samp_annot(musica, "bad") <- matrix(1, n, 2),
    regexp = "must be a vector"
  )
  expect_error(
    samp_annot(musica, "bad") <- as.list(seq_len(n)),
    regexp = "must be a vector"
  )
  samp_annot(musica, "time_lt") <- as.POSIXlt(times)
  expect_identical(samp_annot(musica)$time_lt, times)
})

test_that("variants<- accepts a data.frame", {
  data(musica)
  variants_df <- as.data.frame(variants(musica))
  variants(musica) <- variants_df
  expect_s3_class(variants(musica), "data.table")
  expect_equal(nrow(variants(musica)), nrow(variants_df))
})

test_that("name_signatures() returns the musica object with new names", {
  data(res)
  new_names <- c("smoking", "apobec", "unknown")
  renamed <- name_signatures(res, "res", new_names)
  expect_s4_class(renamed, "musica")
  expect_identical(
    colnames(signatures(renamed, "result", "SBS96", "res")), new_names
  )
  expect_identical(
    rownames(exposures(renamed, "result", "SBS96", "res")), new_names
  )

  # The first argument does not have to be a variable
  renamed <- name_signatures(identity(res), "res", new_names)
  expect_identical(
    colnames(signatures(renamed, "result", "SBS96", "res")), new_names
  )

  # The caller's object is still renamed in place (see #205)
  data(res)
  name_signatures(res, "res", new_names)
  expect_identical(colnames(signatures(res, "result", "SBS96", "res")),
                   new_names)
})

test_that("add_samp_annot() matches annotation rows to samples by name", {
  data(musica_sbs96)
  samples <- sample_names(musica_sbs96)
  annot <- read.table(system.file("extdata", "sample_annotations.txt",
                                  package = "musicatk"),
                      sep = "\t", header = TRUE)
  # Rows in a different order from the samples, and one extra sample
  annot <- annot[rev(seq_len(nrow(annot))), ]
  annot <- rbind(annot, data.frame(Sample_Names = "Not_A_Sample",
                                   Tumor_Subtypes = "Skin"))
  annot$Age <- seq_len(nrow(annot))
  expect_false(identical(annot$Sample_Names[seq_along(samples)], samples))

  result <- add_samp_annot(musica_sbs96, annot, "Sample_Names")
  expected <- annot[match(samples, annot$Sample_Names), ]
  expect_identical(sample_names(result), samples)
  expect_identical(colnames(samp_annot(result)),
                   c("Samples", "Tumor_Subtypes", "Age"))
  expect_identical(samp_annot(result)$Tumor_Subtypes,
                   expected$Tumor_Subtypes)
  expect_identical(samp_annot(result)$Age, expected$Age)
  expect_true(methods::validObject(result))

  # An existing annotation of the same name is replaced
  annot$Tumor_Subtypes <- "Replaced"
  result <- add_samp_annot(result, annot, "Sample_Names")
  expect_identical(colnames(samp_annot(result)),
                   c("Samples", "Tumor_Subtypes", "Age"))
  expect_true(all(samp_annot(result)$Tumor_Subtypes == "Replaced"))
})

test_that("add_samp_annot() gives NA, with a warning, to missing samples", {
  data(musica_sbs96)
  samples <- sample_names(musica_sbs96)
  annot <- data.frame(id = factor(samples[3:1]), group = c("c", "b", "a"))
  expect_warning(
    result <- add_samp_annot(musica_sbs96, annot, "id"),
    regexp = paste0("9 samples have no row in 'annotations'.*", samples[4])
  )
  expect_identical(samp_annot(result)$group,
                   c("a", "b", "c", rep(NA, length(samples) - 3)))
})

test_that("add_samp_annot(convert = TRUE) keeps number-like IDs (#287)", {
  data(musica_sbs96)
  counts <- get_count_table(tables(musica_sbs96)$SBS96)[, 1:3]
  colnames(counts) <- c("001", "002", "100000")
  musica <- create_musica_from_counts(counts, "SBS96")
  annot_file <- withr::local_tempfile(fileext = ".txt")
  writeLines(c("id\tgroup\tscore\tflag",
               "100000\tA\t3\tTRUE",
               "001\tB\t1.5\tFALSE",
               "002\t\t\tTRUE"), annot_file)
  # Every column read as character, so the sample IDs keep their form
  annot <- utils::read.delim(annot_file, colClasses = "character")

  result <- add_samp_annot(musica, annot, "id", convert = TRUE)
  expect_identical(samp_annot(result)$Samples, c("001", "002", "100000"))
  expect_identical(samp_annot(result)$group, c("B", "", "A"))
  expect_identical(samp_annot(result)$score, c(1.5, NA, 3))
  expect_identical(samp_annot(result)$flag, c(FALSE, TRUE, TRUE))

  # The default leaves the columns as they are
  result <- add_samp_annot(musica, annot, "id")
  expect_identical(samp_annot(result)$score, c("1.5", "", "3"))
  expect_identical(samp_annot(result)$flag, c("FALSE", "TRUE", "TRUE"))
})

test_that("add_samp_annot() checks its inputs", {
  data(musica_sbs96)
  samples <- sample_names(musica_sbs96)
  annot <- data.frame(id = samples, group = "a")
  expect_error(add_samp_annot(musica_sbs96, as.matrix(annot), "id"),
               regexp = "'annotations' must be a data.frame")
  for (bad_column in list(c("id", "group"), NA_character_, 1)) {
    expect_error(add_samp_annot(musica_sbs96, annot, bad_column),
                 regexp = "'sample_column' must be a single column name")
  }
  expect_error(add_samp_annot(musica_sbs96, annot, "sample"),
               regexp = "'sample_column' \\('sample'\\) is not a column")
  expect_error(add_samp_annot(musica_sbs96, annot, "group"),
               regexp = "None of the sample names in column 'group'")
  duplicated_annot <- rbind(annot, annot[2, ])
  expect_error(add_samp_annot(musica_sbs96, duplicated_annot, "id"),
               regexp = paste0("more than once.*", samples[2]))
  samples_annot <- data.frame(id = samples, Samples = "a")
  expect_error(add_samp_annot(musica_sbs96, samples_annot, "id"),
               regexp = "'Samples' column")
  expect_error(add_samp_annot(musica_sbs96, annot["id"], "id"),
               regexp = "no columns other than 'sample_column'")
  for (bad_convert in list(NA, "yes", c(TRUE, FALSE))) {
    expect_error(add_samp_annot(musica_sbs96, annot, "id",
                                convert = bad_convert),
                 regexp = "'convert' must be TRUE or FALSE")
  }
  # A column that fails gives only the error, not the missing-sample warning
  list_annot <- data.frame(id = samples[-1])
  list_annot$group <- I(as.list(seq_len(nrow(list_annot))))
  expect_no_warning(
    expect_error(add_samp_annot(musica_sbs96, list_annot, "id"),
                 regexp = "must be a vector")
  )
})

# combine_musica() (#302) ----

# One musica object per sample of musica_sbs96_tiny, with the given builds
tiny_parts <- function(builds = c("hg19", "hg38")) {
  samples <- sample_names(musica_sbs96_tiny)
  lapply(seq_along(samples), function(i) {
    part <- .subset_musica_samples(musica_sbs96_tiny, samples[i])
    genome_build(part) <- builds[i]
    part
  })
}

test_that("combine_musica() combines samples, variants, tables and builds", {
  parts <- tiny_parts()
  first <- parts[[1]]
  second <- parts[[2]]
  variants(first)$depth <- seq_len(nrow(variants(first)))
  samp_annot(second, "group") <- "b"

  combined <- combine_musica(second, first)
  samples <- c(sample_names(second), sample_names(first))
  expect_true(validObject(combined))
  expect_identical(sample_names(combined), samples)
  expect_identical(levels(variants(combined)$sample), samples)
  expect_identical(
    as.character(variants(combined)$sample),
    c(as.character(variants(second)$sample),
      as.character(variants(first)$sample))
  )
  expect_identical(
    variants(combined)$depth,
    c(rep(NA_integer_, nrow(variants(second))), variants(first)$depth)
  )
  expect_identical(samp_annot(combined)$group, c("b", NA))
  expect_s3_class(samp_annot(combined), "data.frame")
  expect_identical(rownames(samp_annot(combined)), c("1", "2"))
  expect_identical(levels(samp_annot(combined)$Samples), samples)
  expect_identical(
    genome_build(combined),
    stats::setNames(c("hg38", "hg19"), samples)
  )

  table <- tables(combined)$SBS96
  expect_identical(
    get_count_table(table),
    cbind(
      get_count_table(tables(second)$SBS96),
      get_count_table(tables(first)$SBS96)
    )
  )
  expect_identical(
    get_count_features(table),
    rbind(
      get_count_features(tables(second)$SBS96),
      get_count_features(tables(first)$SBS96)
    )
  )
  expect_identical(
    as.character(get_count_type(table)),
    c(
      as.character(get_count_type(tables(second)$SBS96)),
      as.character(get_count_type(tables(first)$SBS96))
    )
  )
  expect_identical(get_annot_tab(table), get_annot_tab(tables(first)$SBS96))
})

test_that("combine_musica() takes a list of musica objects", {
  parts <- tiny_parts()
  expect_identical(
    combine_musica(parts),
    combine_musica(parts[[1]], parts[[2]])
  )
  # Named objects, as arguments or in a list
  expect_identical(
    combine_musica(lung = parts[[1]], skin = parts[[2]]),
    combine_musica(parts)
  )
  expect_identical(
    combine_musica(list(lung = parts[[1]], skin = parts[[2]])),
    combine_musica(parts)
  )
  expect_identical(
    combine_musica(S4Vectors::SimpleList(parts)),
    combine_musica(parts)
  )
})

test_that("combine_musica() keeps samples without a recorded build as NA", {
  parts <- tiny_parts(c(NA, NA))
  combined <- combine_musica(parts)
  expect_true(all(is.na(genome_build(combined))))

  parts <- tiny_parts(c("hg19", NA))
  expect_message(
    combined <- combine_musica(parts),
    regexp = "variants in object 2 have no recorded genome build"
  )
  expect_identical(unname(genome_build(combined)), c("hg19", NA))

  # No message when no build is recorded, or for samples without variants
  expect_no_message(combine_musica(tiny_parts(c(NA, NA))))
  expect_no_message(combine_musica(tiny_parts()))
})

test_that("combine_musica() checks its inputs", {
  parts <- tiny_parts()
  expect_error(combine_musica(parts[[1]]), regexp = "two or more musica")
  expect_error(combine_musica(parts[1]), regexp = "two or more musica")
  expect_error(
    combine_musica(data.frame(a = 1)),
    regexp = "two or more musica"
  )
  expect_error(
    combine_musica(parts[[1]], data.frame(a = 1)),
    regexp = "Argument 2 is not a musica object"
  )
  expect_error(
    combine_musica(parts[[1]], musica_sbs96_tiny),
    regexp = paste0("in more than one object: \"", sample_names(parts[[1]]))
  )
})

test_that("combine_musica() stops on columns whose classes differ", {
  parts <- tiny_parts()
  dated <- parts
  samp_annot(dated[[1]], "date") <- as.Date("2020-01-01")
  samp_annot(dated[[2]], "date") <- "2021-05-01"
  expect_error(
    combine_musica(dated),
    regexp = paste0(
      "sample annotation column 'date' has different classes in the ",
      "objects: Date \\(object 1\\), character \\(object 2\\)"
    )
  )
  mixed <- parts
  variants(mixed[[1]])$depth <- factor("high")
  variants(mixed[[2]])$depth <- 10
  expect_error(
    combine_musica(mixed),
    regexp = "variant column 'depth' has different classes.*variants<-"
  )
  # An all-NA column of another class would still take over
  missing_dates <- parts
  samp_annot(missing_dates[[1]], "date") <- NA_character_
  samp_annot(missing_dates[[2]], "date") <- as.Date("2020-01-01")
  expect_error(
    combine_musica(missing_dates),
    regexp = "'date' has different classes"
  )

  # Numbers, text and columns that are all NA can be combined
  compatible <- parts
  variants(compatible[[1]])$depth <- 1L
  variants(compatible[[2]])$depth <- 2.5
  samp_annot(compatible[[1]], "group") <- factor("a")
  samp_annot(compatible[[2]], "group") <- "b"
  samp_annot(compatible[[1]], "note") <- NA
  samp_annot(compatible[[2]], "note") <- "text"
  combined <- combine_musica(compatible)
  expect_identical(unique(variants(combined)$depth), c(1, 2.5))
  expect_identical(as.character(samp_annot(combined)$group), c("a", "b"))
  expect_identical(samp_annot(combined)$note, c(NA, "text"))
})

test_that("combine_musica() stops on tables of the same name that differ", {
  parts <- tiny_parts()
  table <- tables(parts[[2]])
  counts <- table$SBS96@count_table
  rownames(counts) <- rev(rownames(counts))
  table$SBS96@count_table <- counts
  tables(parts[[2]]) <- table
  expect_error(combine_musica(parts), regexp = "count table 'SBS96' differs")

  # The annotation and the colors must match too
  parts <- tiny_parts()
  table <- tables(parts[[2]])
  table$SBS96@color_mapping <- rev(table$SBS96@color_mapping)
  tables(parts[[2]]) <- table
  expect_error(combine_musica(parts), regexp = "count table 'SBS96' differs")
  parts <- tiny_parts()
  table <- tables(parts[[2]])
  table$SBS96@annotation$context <- "NNN"
  tables(parts[[2]]) <- table
  expect_error(combine_musica(parts), regexp = "count table 'SBS96' differs")

  # Tables that are dropped are named before the stop
  table$Other <- table$SBS96
  tables(parts[[2]]) <- table
  expect_message(
    expect_error(combine_musica(parts), regexp = "differs"),
    regexp = "'Other' \\(not in object 1\\)"
  )
})

test_that("combine_musica() drops tables in only some objects, and results", {
  parts <- tiny_parts()
  tables(parts[[2]]) <- list()
  expect_message(
    combined <- combine_musica(parts),
    regexp = "'SBS96'.*not in object 2"
  )
  expect_length(tables(combined), 0)

  data(res_annot)
  samples <- sample_names(res_annot)
  halves <- list(
    .subset_musica_samples(res_annot, samples[1:6]),
    .subset_musica_samples(res_annot, samples[7:12])
  )
  expect_message(
    combined <- combine_musica(halves),
    regexp = "Results were dropped: 'result'"
  )
  expect_length(result_list(combined), 0)
})

test_that("combine_musica() combines count-only and variant objects", {
  parts <- tiny_parts(c("hg38", NA))
  counts <- get_count_table(tables(parts[[2]])$SBS96)
  count_only <- create_musica_from_counts(counts, "SBS96")
  expect_no_message(combined <- combine_musica(parts[[1]], count_only))
  expect_identical(
    levels(variants(combined)$sample),
    sample_names(combined)
  )
  expect_identical(
    nrow(variants(combined)), nrow(variants(parts[[1]]))
  )
  expect_identical(unname(genome_build(combined)), c("hg38", NA))
  expect_identical(
    get_count_table(tables(combined)$SBS96)[, 2],
    counts[, 1]
  )
  # The placeholder features of the count-only table are carried over
  built <- tables(parts[[1]])$SBS96
  table <- tables(combined)$SBS96
  features <- get_count_features(table)
  expect_identical(nrow(features), nrow(get_count_features(built)) + 1L)
  expect_true(all(is.na(features[nrow(features), "mutation"])))
  expect_length(
    get_count_type(table),
    length(get_count_type(built)) + length(get_count_type(
      tables(count_only)$SBS96
    ))
  )
  expect_identical(table@name, built@name)
  expect_identical(table@description, built@description)
})

test_that("combine_musica() upgrades objects saved without genome_build", {
  parts <- tiny_parts(c("hg19", "hg38"))
  attr(parts[[1]], "genome_build") <- NULL
  expect_message(
    combined <- combine_musica(parts),
    regexp = "object 1 have no recorded genome build"
  )
  expect_identical(unname(genome_build(combined)), c(NA, "hg38"))
})

test_that("tables of combined hg19 and hg38 objects use each build (#302)", {
  parts <- tiny_parts()
  for (i in seq_along(parts)) {
    tables(parts[[i]]) <- list()
  }
  combined <- combine_musica(parts)
  # Variants read on another build than their own can give unmatched motifs
  suppressWarnings(build_standard_table(combined, modality = "SBS96"))
  counts <- get_count_table(tables(combined)$SBS96)
  for (i in seq_along(parts)) {
    part <- parts[[i]]
    suppressWarnings(build_standard_table(part, modality = "SBS96"))
    expect_identical(
      counts[, i, drop = FALSE],
      get_count_table(tables(part)$SBS96)
    )
  }
})

# Two objects on hg19 and hg38 combined with a count-only object
with_count_only <- function() {
  parts <- tiny_parts()
  counts <- get_count_table(tables(parts[[1]])$SBS96)
  colnames(counts) <- "count_only"
  count_only <- create_musica_from_counts(counts, "SBS96")
  combine_musica(parts[[1]], parts[[2]], count_only)
}

test_that("count-only samples don't stop work on several builds (#302)", {
  combined <- with_count_only()
  # They have no variants, so they need no build
  expect_no_error(
    add_flank_to_variants(combined, flank_start = 1, flank_end = 2,
                          build_table = FALSE)
  )
  expect_identical(
    is.na(variants(combined)$rflank_1_to_2),
    rep(FALSE, nrow(variants(combined)))
  )
})

test_that("combine_count_tables() takes tables with other features (#302)", {
  combined <- with_count_only()
  # The annotation columns of SBS96, so only the features differ
  types_annotation <- data.frame(motif = "SBS", mutation = "SBS", context = "")
  build_custom_table(combined, "Variant_Type", "Types",
    data_factor = factor("SBS"), annotation_df = types_annotation
  )
  combine_count_tables(combined, c("SBS96", "Types"), "both")
  both <- tables(combined)$both
  expect_identical(
    get_count_table(both),
    rbind(
      get_count_table(tables(combined)$SBS96),
      get_count_table(tables(combined)$Types)
    )
  )
  expect_identical(
    nrow(get_count_features(both)),
    nrow(get_count_features(tables(combined)$SBS96)) +
      nrow(get_count_features(tables(combined)$Types))
  )
})
