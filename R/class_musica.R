# Primary variant object/methods -------------------------------

#' The primary object that contains variants, count_tables,
#' and samples annotations
#'
#' Samples are matched by name, and \code{\link{sample_names}} (the
#' \code{Samples} column of the sample annotations) sets their order: every
#' count table has these samples as columns in this order, and the exposures
#' of every stored model have all or some of them as columns in the same
#' order. A validity method checks this.
#'
#' @slot variants \code{data.table} of variants
#' @slot count_tables Summary table with per-sample unnormalized motif counts
#' @slot sample_annotations Sample-level annotations (e.g. age, sex, primary)
#' @slot result_list Results from various algorithms, modalities, and models
#' @slot genome_build The genome build of each sample's variants, named by
#' sample and in the order of \code{\link{sample_names}}, or empty when no
#' build is recorded. Use \code{\link{genome_build}} to get or set it.
#' @export
#' @exportClass musica
setClass("musica",
  slots = c(
    variants = "data.table",
    count_tables = "list",
    sample_annotations = "data.frame",
    result_list = "SimpleList",
    genome_build = "character"
  ),
  prototype = list(
    variants = data.table::data.table(),
    count_tables = list(),
    sample_annotations = data.frame(),
    result_list = S4Vectors::SimpleList(),
    genome_build = character(0)
  )
)

# Validity: sample_names() is the source of truth for sample order. Every
# count table has exactly these columns in this order, every stored model's
# exposures have an ordered subset of them, every variant sample is one of
# them, and the genome builds, when recorded, are named by them in order.
# Every joint model is linked to its per-modality models.
.valid_musica <- function(object) {
  errors <- character()
  samples <- sample_names(object)
  annot <- object@sample_annotations
  if (nrow(annot) > 0 && !"Samples" %in% colnames(annot)) {
    errors <- c(errors, "'sample_annotations' must have a 'Samples' column.")
  }
  if (anyNA(samples) || anyDuplicated(samples) > 0) {
    errors <- c(errors, "Sample names must be unique and not NA.")
  }

  # unique() before as.character() keeps this cheap on large variant tables
  variant_samples <- as.character(unique(object@variants$sample))
  missing <- setdiff(variant_samples, samples)
  if (length(missing) > 0) {
    errors <- c(errors, paste0(
      "These variant samples are missing from the sample names: ",
      paste(utils::head(missing, 5), collapse = ", ")
    ))
  }

  builds <- object@genome_build
  if (length(builds) > 0 && !identical(names(builds), samples)) {
    errors <- c(errors, paste0(
      "'genome_build' must be empty or have one build per sample, named ",
      "by the sample names in the same order."
    ))
  }

  for (name in names(object@count_tables)) {
    columns <- colnames(object@count_tables[[name]]@count_table)
    if (!identical(as.character(columns), samples)) {
      errors <- c(errors, paste0(
        "The columns of count table '", name, "' must be the sample names ",
        "in the same order. Rebuild the table with 'overwrite = TRUE'."
      ))
    }
  }

  for (result_name in names(object@result_list)) {
    collection <- object@result_list[[result_name]]
    for (modality in names(collection@modality)) {
      models <- collection@modality[[modality]]
      for (model_id in names(models)) {
        exposures <- models[[model_id]]@exposures
        # An empty or single-NA placeholder matrix is not checked
        if (length(exposures) == 0 ||
              (length(exposures) == 1 && is.na(exposures))) {
          next
        }
        columns <- colnames(exposures)
        # identical() also catches missing, unknown or duplicated samples
        if (is.null(columns) ||
              !identical(columns, samples[samples %in% columns])) {
          errors <- c(errors, paste0(
            "The exposures of model '", model_id, "' (", result_name, ", ",
            modality, ") must have sample names as columns, in the same ",
            "order as the sample names."
          ))
        }
      }
    }
    errors <- c(errors, .multimodal_link_errors(collection, result_name))
  }

  if (length(errors) == 0) TRUE else errors
}

setValidity("musica", .valid_musica)

# Sample-Level object/methods -------------------------------

#' Creates a new musica subsetted to only samples with enough variants
#'
#' @param musica A \code{\linkS4class{musica}} object.
#' @param table_name Name of table used for subsetting
#' @param num_counts Minimum sum count value to drop samples
#' @return Returns a new musica object with sample annotations, count tables,
#' variants, and the exposures of stored results subsetted to only contain
#' samples with the specified minimum number of counts (column sums) in the
#' specified table
#' @examples
#' data(musica_sbs96)
#' subset_musica_by_counts(musica_sbs96, "SBS96", 20)
#' @export
subset_musica_by_counts <- function(musica, table_name, num_counts) {
  tab <- .extract_count_table(musica, table_name)
  min_samples <- colnames(tab)[which(colSums(tab) >= num_counts)]
  return(.subset_musica_samples(musica, min_samples))
}

#' Creates a new musica object subsetted to only one value of a sample
#' annotation
#'
#' @param musica A \code{\linkS4class{musica}} object.
#' @param annot_col Annotation class to use for subsetting
#' @param annot_names Annotational value to subset to
#' @return Returns a new musica object with sample annotations, count tables,
#' variants, and the exposures of stored results subsetted to only contain
#' samples of the specified annotation type
#' @examples
#' data(musica_sbs96)
#' annot <- read.table(system.file("extdata", "sample_annotations.txt",
#'   package = "musicatk"
#' ), sep = "\t", header = TRUE)
#'
#' # Add the annotations, matching the Sample_Names column to the samples
#' musica_sbs96 <- add_samp_annot(musica_sbs96, annot, "Sample_Names")
#'
#' musica_sbs96 <- subset_musica_by_annotation(
#'   musica_sbs96, "Tumor_Subtypes",
#'   "Lung"
#' )
#' @export
subset_musica_by_annotation <- function(musica, annot_col, annot_names) {
  if (!all(annot_col %in% colnames(samp_annot(musica)))) {
    stop(paste(annot_col, " not found in annotation columns, please review.",
      sep = ""
    ))
  }
  annotation_index <- which(samp_annot(musica)[[which(colnames(
    samp_annot(musica)
  ) %in% annot_col)]] %in% annot_names)
  if (length(annotation_index) == 0) {
    stop(
      paste(annot_names, collapse = ", "), " not present in ", annot_col,
      " column, please review."
    )
  }
  annotation_samples <- sample_names(musica)[annotation_index]
  return(.subset_musica_samples(musica, annotation_samples))
}

# Keep only 'samples' in the variants, sample annotations, count tables,
# genome builds and the exposures and UMAPs of every stored model, in
# sample_names() order
.subset_musica_samples <- function(musica, samples) {
  musica <- .update_musica(musica)
  all_samples <- sample_names(musica)
  keep <- all_samples[all_samples %in% samples]

  if (length(musica@genome_build) > 0) {
    musica@genome_build <- musica@genome_build[keep]
  }

  musica@count_tables <- .subset_count_tables(musica, keep)

  variants <- musica@variants
  variants <- variants[which(variants$sample %in% keep), ]
  if (is.factor(variants$sample)) {
    variants$sample <- factor(as.character(variants$sample), levels = keep)
  }
  musica@variants <- variants

  annot <- musica@sample_annotations
  if (nrow(annot) != 0) {
    annot <- annot[match(keep, all_samples), , drop = FALSE]
    if (is.factor(annot$Samples)) {
      annot$Samples <- factor(as.character(annot$Samples), levels = keep)
    }
    rownames(annot) <- NULL
    musica@sample_annotations <- annot
  }

  musica@result_list <- .subset_result_list(musica@result_list, keep)
  return(musica)
}

# The columns of the matrix 'x' that are in 'samples', in that order
.subset_sample_columns <- function(x, samples) {
  return(x[, samples[samples %in% colnames(x)], drop = FALSE])
}

# A credible interval, list(lower, upper, probs), with the columns of
# 'lower' and 'upper' subset to 'samples', in that order. Other values are
# returned unchanged.
.subset_interval <- function(interval, samples) {
  is_sample_matrix <- function(x) is.matrix(x) && !is.null(colnames(x))
  if (is.list(interval) && is_sample_matrix(interval$lower) &&
        is_sample_matrix(interval$upper)) {
    interval$lower <- .subset_sample_columns(interval$lower, samples)
    interval$upper <- .subset_sample_columns(interval$upper, samples)
  }
  return(interval)
}

# The sample dimension (the last) of an array of draws subset to 'samples',
# in that order. An array without sample names is returned unchanged.
.subset_draw_samples <- function(x, samples) {
  dims <- dim(x)
  sample_names <- dimnames(x)[[length(dims)]]
  if (is.null(sample_names)) {
    return(x)
  }
  keep <- match(samples[samples %in% sample_names], sample_names)
  index <- c(rep(list(TRUE), length(dims) - 1), list(keep))
  return(do.call(`[`, c(list(x), index, list(drop = FALSE))))
}

# The per-sample parameters of the joint model 'joint', their credible
# intervals and their draws, and the exposures draws of each modality,
# subset to 'samples'
.subset_joint_samples <- function(joint, samples) {
  sample_parameters <- joint@sample_parameters
  intervals <- joint@credible_intervals
  for (name in names(sample_parameters)) {
    sample_parameters[[name]] <- .subset_sample_columns(
      sample_parameters[[name]], samples
    )
    if (name %in% names(intervals)) {
      intervals[[name]] <- .subset_interval(intervals[[name]], samples)
    }
  }
  joint@sample_parameters <- sample_parameters
  joint@credible_intervals <- intervals

  draws <- .joint_draws(joint)
  if (length(draws) > 0) {
    for (name in intersect(names(draws$joint), names(sample_parameters))) {
      draws$joint[[name]] <- .subset_draw_samples(draws$joint[[name]],
                                                  samples)
    }
    for (modality in names(draws$modality)) {
      modality_draws <- draws$modality[[modality]]
      if (!is.null(modality_draws$exposures)) {
        modality_draws$exposures <- .subset_draw_samples(
          modality_draws$exposures, samples
        )
        draws$modality[[modality]] <- modality_draws
      }
    }
    joint@draws <- draws
  }
  return(joint)
}

.subset_result_list <- function(result_list, samples) {
  samples <- as.character(samples)
  for (result_name in names(result_list)) {
    collection <- result_list[[result_name]]
    for (modality in names(collection@modality)) {
      for (model_id in names(collection@modality[[modality]])) {
        model <- collection@modality[[modality]][[model_id]]
        model@exposures <- .subset_sample_columns(model@exposures, samples)
        umap <- model@umap
        if (!is.null(rownames(umap))) {
          model@umap <- umap[samples[samples %in% rownames(umap)], ,
            drop = FALSE
          ]
        }
        intervals <- model@credible_intervals
        if ("exposures" %in% names(intervals)) {
          intervals[["exposures"]] <- .subset_interval(
            intervals[["exposures"]], samples
          )
          model@credible_intervals <- intervals
        }
        collection@modality[[modality]][[model_id]] <- model
      }
    }
    # Collections saved before 2.7.38 have no joint models
    joints <- .collection_multimodal(collection)
    for (id in names(joints)) {
      if (methods::is(joints[[id]], "multimodal_model")) {
        collection@multimodal[[id]] <- .subset_joint_samples(
          joints[[id]], samples
        )
      }
    }
    result_list[[result_name]] <- collection
  }
  return(result_list)
}

#' Combine musica objects
#'
#' Combines the samples of two or more musica objects into one, keeping the
#' genome build recorded for each sample. Data called on different builds,
#' for example TCGA calls on hg19 and other data on hg38, can then be
#' annotated, counted and analyzed together: the functions that need a
#' reference genome use each sample's own build (see
#' \code{\link{genome_build}}).
#'
#' The samples are kept in the order given: those of the first object, then
#' those of the second, and so on. Sample names must be unique across the
#' objects. Samples that are in more than one object stop the function:
#' rename them in the input data and create the objects again.
#'
#' Variants and sample annotations are stacked. A variant or annotation
#' column that only some objects have is kept, with \code{NA} for the
#' samples of the other objects. A column must have the same class in every
#' object, such as \code{Date} or \code{logical}, though integer and
#' double numbers, or text and factors, can be combined. Change a column
#' with \code{\link{variants}<-} or \code{\link{samp_annot}<-} first.
#'
#' A count table is kept when every object has a table of that name, with
#' the counts of all the samples side by side. Such a table must have the
#' same motifs, in the same order, and the same annotation and colors in
#' every object. Tables that only some objects have are dropped, with a
#' message.
#'
#' Samples whose object records no genome build, such as objects saved by
#' musicatk before version 2.7.34, have no build in the combined object
#' either. When the other samples are on one build, functions that need a
#' genome use that build for them too, so a message names such objects:
#' set their build with \code{\link{genome_build}<-} if it differs.
#'
#' Stored results, such as discovered signatures and their exposures, are
#' dropped, with a message. Run discovery or prediction again on the
#' combined object.
#'
#' An object without variants, such as one from
#' \code{\link{create_musica_from_counts}}, gives samples that have counts
#' but no variants. Rebuilding a table of the combined object with
#' \code{overwrite = TRUE} would give those samples zero counts.
#'
#' @param ... Two or more \code{\linkS4class{musica}} objects, or a single
#' list (or \code{SimpleList}) of them.
#' @return A \code{\linkS4class{musica}} object with the samples of all the
#' objects.
#' @seealso \code{\link{genome_build}} for the build of each sample.
#' @examples
#' # Create a musica object from the lung tumors in a MAF file
#' lung_maf <- system.file("extdata", "public_TCGA_lung.maf",
#'   package = "musicatk"
#' )
#' lung_variants <- extract_variants_from_maf_file(lung_maf)
#' g <- select_genome("hg38")
#' lung_musica <- create_musica_from_variants(lung_variants, g)
#'
#' # Create another from the melanoma VCF files
#' melanoma_vcfs <- list.files(system.file("extdata", package = "musicatk"),
#'   pattern = "SKCM.*vcf$", full.names = TRUE
#' )
#' melanoma_variants <- extract_variants(melanoma_vcfs)
#' melanoma_musica <- create_musica_from_variants(melanoma_variants, g)
#'
#' # Combine them; each sample keeps its genome build
#' combined_musica <- combine_musica(lung_musica, melanoma_musica)
#' genome_build(combined_musica)
#' @export
combine_musica <- function(...) {
  objects <- list(...)
  if (length(objects) == 1 &&
        (inherits(objects[[1]], "list") || methods::is(objects[[1]], "List"))) {
    objects <- as.list(objects[[1]])
  }
  if (length(objects) < 2) {
    stop("'...' must be two or more musica objects, or a list of them.")
  }
  for (i in seq_along(objects)) {
    if (!methods::is(objects[[i]], "musica")) {
      stop("Argument ", i, " is not a musica object.")
    }
  }
  # Unnamed, as c() on named Rle objects in .combine_count_table() would
  # return a list
  objects <- lapply(unname(objects), .update_musica)

  samples <- unlist(lapply(objects, sample_names))
  repeated <- unique(samples[duplicated(samples)])
  if (length(repeated) > 0) {
    stop(
      "These sample names are in more than one object: ",
      .some_names(repeated), ". Rename them in the input data and create ",
      "the objects again."
    )
  }

  builds <- stats::setNames(
    unname(unlist(lapply(objects, .stored_builds))), samples
  )
  if (all(is.na(builds))) {
    builds <- character(0)
  }

  variant_tables <- lapply(objects, variants)
  .check_column_classes(variant_tables, "variant", "variants<-")
  variants <- data.table::rbindlist(variant_tables,
    use.names = TRUE, fill = TRUE
  )
  if ("sample" %in% colnames(variants)) {
    data.table::set(variants,
      j = "sample",
      value = factor(as.character(variants$sample), levels = samples)
    )
  }

  annot <- .combine_annotations(objects, samples)
  count_tables <- .combine_tables(objects)
  musica <- new("musica",
    variants = variants,
    count_tables = count_tables,
    sample_annotations = annot,
    genome_build = builds
  )
  .message_dropped_results(objects)
  .message_missing_builds(objects)
  return(.validate_musica(musica))
}

# The sample annotations of 'objects' stacked, with NA for columns that
# only some have. An object without annotations gives only its sample names.
.combine_annotations <- function(objects, samples) {
  annotations <- lapply(objects, function(object) {
    annot <- object@sample_annotations
    if (nrow(annot) == 0) {
      annot <- data.frame(Samples = sample_names(object))
    }
    annot$Samples <- as.character(annot$Samples)
    annot
  })
  .check_column_classes(annotations, "sample annotation", "samp_annot<-")
  annot <- as.data.frame(
    data.table::rbindlist(annotations, use.names = TRUE, fill = TRUE)
  )
  annot$Samples <- factor(annot$Samples, levels = samples)
  rownames(annot) <- NULL
  return(annot)
}

# Stop when a column of 'tables' (the variants or sample annotations of
# each object) has classes that rbindlist() would coerce, losing data, such
# as Date and character. Integer and double, character and factor, and
# logical columns that are all NA are compatible. 'what' names the columns and
# 'setter' the function that changes them.
.check_column_classes <- function(tables, what, setter) {
  columns <- unique(unlist(lapply(tables, colnames)))
  for (column in columns) {
    kinds <- character()
    classes <- character()
    for (i in seq_along(tables)) {
      values <- tables[[i]][[column]]
      # rbindlist() promotes an all-NA logical column without loss, but
      # takes the class of an all-NA column of another class
      if (is.null(values) || (is.logical(values) && all(is.na(values)))) {
        next
      }
      kinds <- c(kinds, .column_kind(values))
      classes <- c(classes, paste0(class(values)[1], " (object ", i, ")"))
    }
    if (length(unique(kinds)) > 1) {
      stop(
        "The ", what, " column '", column, "' has different classes in ",
        "the objects: ", paste(classes, collapse = ", "), ". Make them the ",
        "same with ", setter, " and combine the objects again."
      )
    }
  }
  invisible(TRUE)
}

# The kind of a column for .check_column_classes(): text and numbers are
# one kind each, other classes are their own
.column_kind <- function(values) {
  if (is.character(values) || is.factor(values)) {
    return("text")
  }
  if (is.numeric(values)) {
    return("number")
  }
  return(class(values)[1])
}

# The count tables that every object in 'objects' has, each with the counts
# of all the samples side by side. Tables that only some have are dropped,
# with a message.
.combine_tables <- function(objects) {
  table_names <- unique(unlist(lapply(objects, function(object) {
    names(object@count_tables)
  })))
  shared <- character()
  dropped <- character()
  for (name in table_names) {
    has_table <- vapply(objects, function(object) {
      name %in% names(object@count_tables)
    }, logical(1))
    if (all(has_table)) {
      shared <- c(shared, name)
    } else {
      dropped <- c(dropped, paste0(
        "'", name, "' (not in object ",
        paste(which(!has_table), collapse = ", "), ")"
      ))
    }
  }
  # Before any table that differs stops the function
  if (length(dropped) > 0) {
    message(
      "These count tables are not in every object and were dropped: ",
      paste(dropped, collapse = ", "), "."
    )
  }
  combined <- list()
  for (name in shared) {
    tables <- lapply(objects, function(object) object@count_tables[[name]])
    combined[[name]] <- .combine_count_table(tables, name)
  }
  return(combined)
}

# One count table from the tables of the same name in several objects: the
# counts side by side, and the per-variant features and types stacked, with
# NA for feature columns that only some tables have
.combine_count_table <- function(tables, name) {
  first <- tables[[1]]
  for (table in tables[-1]) {
    same <- identical(dim(table@count_table)[1], dim(first@count_table)[1]) &&
      identical(rownames(table@count_table), rownames(first@count_table)) &&
      identical(table@annotation, first@annotation) &&
      identical(table@color_variable, first@color_variable) &&
      identical(table@color_mapping, first@color_mapping)
    if (!same) {
      stop(
        "The count table '", name, "' differs between the objects: its ",
        "motifs, annotation or colors don't match. Drop it or rebuild it ",
        "in each object before combining."
      )
    }
  }
  first@count_table <- do.call(cbind, lapply(tables, get_count_table))
  # Count-only tables hold a placeholder, so feature columns can differ
  first@features <- as.data.frame(data.table::rbindlist(
    lapply(tables, get_count_features),
    use.names = TRUE, fill = TRUE
  ))
  first@type <- do.call(c, lapply(tables, get_count_type))
  return(first)
}

# Say which objects have samples with variants but no recorded build, when
# other samples have one: functions that need a genome use the one
# recorded build for them (ADR 0005), which may not be theirs
.message_missing_builds <- function(objects) {
  missing <- vapply(objects, function(object) {
    builds <- .stored_builds(object)
    with_variants <- unique(as.character(variants(object)$sample))
    anyNA(builds[with_variants])
  }, logical(1))
  recorded <- any(vapply(objects, function(object) {
    !all(is.na(.stored_builds(object)))
  }, logical(1)))
  if (any(missing) && recorded) {
    message(
      "Some samples with variants in object ",
      paste(which(missing), collapse = ", "), " have no recorded genome ",
      "build. When only one build is recorded, functions that need a ",
      "genome use it for them too. Set their build with genome_build<- ",
      "if it differs."
    )
  }
  invisible(missing)
}

# Say which stored results combine_musica() drops
.message_dropped_results <- function(objects) {
  results <- unique(unlist(lapply(objects, function(object) {
    names(object@result_list)
  })))
  if (length(results) > 0) {
    message(
      "Results were dropped: ", paste0("'", results, "'", collapse = ", "),
      ". Run discovery or prediction again on the combined object."
    )
  }
  invisible(results)
}

# Values of one sample annotation column, matched by name to 'samples'
# (for example the columns of an exposure matrix)
.annot_for_samples <- function(musica, annotation, samples) {
  annot <- samp_annot(musica)
  if (length(annotation) != 1 || !annotation %in% colnames(annot)) {
    stop(
      "The annotation '", paste(annotation, collapse = ", "),
      "' does not exist in the sample annotations. Current annotations ",
      "are: ", paste(colnames(annot), collapse = ", ")
    )
  }
  index <- match(as.character(samples), sample_names(musica))
  if (anyNA(index)) {
    stop(
      "These samples are missing from the sample annotations: ",
      paste(samples[is.na(index)], collapse = ", ")
    )
  }
  return(annot[[annotation]][index])
}

drop_na_variants <- function(variants, annot_col) {
  if (!annot_col %in% colnames(variants)) {
    stop(paste(annot_col, " not found in annotation columns, please review.",
      sep = ""
    ))
  }
  if (length(which(is.na(variants[[annot_col]]))) == 0) {
    return(variants)
  } else {
    return(variants[-which(is.na(variants[[annot_col]])), ])
  }
}


# Variant-Level object/methods -------------------------------

#' Return sample from musica_variant object
#'
#' @param musica A \code{\linkS4class{musica}} object.
#' @param sample_name A character vector of one or more sample names to
#' subset by
#' @return Returns the variants of the samples in \code{sample_name}
#' @examples
#' data(musica)
#' subset_variants_by_samples(musica, "TCGA-92-8065-01A-11D-2244-08")
#' @export
subset_variants_by_samples <- function(musica, sample_name) {
  return(variants(musica)[
    which(variants(musica)$sample %in% sample_name),
  ])
}

################################################################################

#' Rename signatures for a model
#'
#' @param musica A \code{\linkS4class{musica}} object containing a mutational
#' signature discovery or prediction.
#' @param model_id The name of the model to rename signatures for.
#' @param name_vector Vector of user-defined signature names
#' @param modality The modality of the model. Must be "SBS96", "DBS78", or
#' "IND83". Default \code{"SBS96"}.
#' @param result_name Name of the result list entry containing the model.
#' Default \code{"result"}.
#' @return The \code{\linkS4class{musica}} object with the user-defined
#' signature names, invisibly. The object passed as \code{musica} is also
#' updated in place.
#' @examples
#' data(res)
#' res <- name_signatures(res,
#'   model_id = "res",
#'   name_vector = c("apobec", "smoking", "uv")
#' )
#' @export
name_signatures <- function(musica, model_id, name_vector, modality = "SBS96",
                            result_name = "result") {
  target <- substitute(musica)
  # Get result object from musica object
  result <- get_model(musica,
    result = result_name,
    modality = modality,
    model = model_id
  )

  old_names <- colnames(signatures(result))
  num_sigs <- length(old_names)
  if (length(name_vector) != num_sigs) {
    stop(
      "Please provide a full list of signatures names (length = ",
      num_sigs, ")."
    )
  }
  # Rename the signatures in the signature map of a multimodal model first:
  # the exposures<- call below validates the object, which checks that the
  # map and the model match
  musica <- .update_musica(musica)
  collection <- get_result_list_entry(musica, result_name)
  joint_id <- .joint_model_of(collection, modality, model_id)
  if (!is.null(joint_id)) {
    joint <- .rename_joint_signatures(
      get_multimodal(collection, joint_id), modality, old_names, name_vector
    )
    musica@result_list[[result_name]]@multimodal[[joint_id]] <- joint
  }
  colnames(signatures(musica, result_name, modality, model_id)) <- name_vector
  rownames(exposures(musica, result_name, modality, model_id)) <- name_vector

  # Also update the caller's object in place, as before, when the argument
  # can be assigned to. Removing this in-place update is an API change
  # tracked in #205.
  if (.is_assignable(target)) {
    eval.parent(substitute(
      target <- value,
      list(target = target, value = musica)
    ))
  }
  return(invisible(musica))
}

# TRUE when 'expr' (an unevaluated argument) can be the target of an
# assignment, such as x, x$y, x[["y"]] or x@y
.is_assignable <- function(expr) {
  if (is.name(expr)) {
    return(TRUE)
  }
  if (is.call(expr) && length(expr) >= 2 &&
        as.character(expr[[1]])[1] %in% c("$", "[[", "[", "@")) {
    return(.is_assignable(expr[[2]]))
  }
  return(FALSE)
}

################################################################################

#' @title Retrieve variants from a musica object
#' @description The \code{variants} \code{data.table} contains the variants
#' and variant-level annotations
#' @param object A \code{\linkS4class{musica}} object generated by
#' the \link{create_musica_from_variants} or \link{create_musica_from_counts}
#' function.
#' @rdname variants
#' @return A data.table of variants
#' @export
#' @examples
#' data(res)
#' variants(res)
setGeneric(
  name = "variants",
  def = function(object) {
    standardGeneric("variants")
  }
)

#' @rdname variants
setMethod(
  f = "variants",
  signature = "musica",
  definition = function(object) {
    return(object@variants)
  }
)

#' @rdname variants
#' @param musica A \code{\linkS4class{musica}} object generated by
#' the \link{create_musica_from_variants} or \link{create_musica_from_counts}
#' function
#' @param value A \code{\link[data.table]{data.table}} or \code{data.frame} of
#' mutational variants and variant-level annotations. A \code{data.frame} is
#' converted to a \code{data.table}.
#' @export
setGeneric(
  name = "variants<-",
  def = function(musica, value) {
    standardGeneric("variants<-")
  }
)

#' @rdname variants
setReplaceMethod(
  f = "variants",
  signature = c("musica", "data.table"),
  definition = function(musica, value) {
    musica@variants <- value
    return(.validate_musica(musica))
  }
)

#' @rdname variants
setReplaceMethod(
  f = "variants",
  signature = c("musica", "data.frame"),
  definition = function(musica, value) {
    variants(musica) <- data.table::as.data.table(value)
    return(musica)
  }
)

#' @title Retrieve the list of count_tables from a musica object
#' @description The \code{count_tables} contains standard and/or custom
#' count tables created from variants
#' @param object A \code{\linkS4class{musica}} object generated by
#' the \link{create_musica_from_variants} or \link{create_musica_from_counts}
#' function.
#' @rdname tables
#' @return A list of count_tables
#' @export
#' @examples
#' data(res)
#' tables(res)
setGeneric(
  name = "tables",
  def = function(object) {
    standardGeneric("tables")
  }
)

#' @rdname tables
setMethod(
  f = "tables",
  signature = "musica",
  definition = function(object) {
    return(object@count_tables)
  }
)

#' @rdname tables
#' @param musica A \code{\linkS4class{musica}} object generated by
#' the \link{create_musica_from_variants} or \link{create_musica_from_counts}
#' function.
#' @param value A list of \code{\linkS4class{count_table}} objects representing
#' counts of motifs in samples
#' @export
setGeneric(
  name = "tables<-",
  def = function(musica, value) {
    standardGeneric("tables<-")
  }
)

#' @rdname tables
setReplaceMethod(
  f = "tables",
  signature = c("musica", "list"),
  definition = function(musica, value) {
    if (length(value) > 0) {
      if (!all(unlist(lapply(value, is, "count_table")))) {
        stop("All objects in the list must be count tables.")
      }
    }
    musica@count_tables <- value
    return(.validate_musica(musica))
  }
)

#' @title Get or set sample annotations from a musica object
#' @description  Sample annotations can be used to store information about
#' each sample such as tumor type or treatment status. These are used in
#' downstream plotting functions such as \code{\link{plot_exposures}} or
#' \code{\link{plot_umap}} to group or color samples by a particular annotation.
#' @param object A \code{\linkS4class{musica}} object generated by
#' the \link{create_musica_from_variants} or \link{create_musica_from_counts}
#' function.
#' @param name The name of the new annotation to add.
#' @param value A vector containing the new sample annotations, such as a
#' character, numeric, factor, Date or POSIXct vector. Needs to be the same
#' length as the number of samples in the object.
#' @rdname samp_annot
#' @return A new object with the sample annotations added to the table in the
#' \code{sample_annotations} slot.
#' @seealso See \code{\link{sample_names}} to get a vector of sample names in
#' the \code{\linkS4class{musica}} object.
#' @export
#' @examples
#' data(res_annot)
#' samp_annot(res_annot)
#'
#' # Add new annotation
#' samp_annot(res_annot, "New_Annotation") <- rep(c("A", "B"), c(6, 6))
#' samp_annot(res_annot)
setGeneric(
  name = "samp_annot",
  def = function(object) {
    standardGeneric("samp_annot")
  }
)

#' @rdname samp_annot
setMethod(
  f = "samp_annot",
  signature = "musica",
  definition = function(object) {
    return(object@sample_annotations)
  }
)

#' @rdname samp_annot
#' @examples
#' data(musica)
#' samp_annot(musica, "example") <- rep("ex", 12)
#' @export
setGeneric(
  name = "samp_annot<-",
  def = function(object, name, value) {
    standardGeneric("samp_annot<-")
  }
)

#' @rdname samp_annot
setReplaceMethod(
  f = "samp_annot",
  signature = c("musica", "character", "ANY"),
  definition = function(object, name, value) {
    # Initialize sample annotations in musica object
    if (nrow(samp_annot(object)) == 0) {
      object@sample_annotations <- data.frame(Samples = sample_names(object))
    }

    if (length(name) != 1 || !is.character(name)) {
      stop("The 'name' parameter must be a character of length 1.")
    }
    if (inherits(value, "POSIXlt")) {
      value <- as.POSIXct(value)
    }
    if (is.list(value) || !is.null(dim(value))) {
      stop(
        "The new sample annotation in 'value' must be a vector, such as ",
        "a character, numeric, factor or Date vector, not a list or matrix."
      )
    }
    if (length(value) != nrow(object@sample_annotations)) {
      stop(
        "The new sample annotation vector in 'value' must have the ",
        "length as the number of samples in the 'musica' object. Number ",
        "of samples in 'musica' object: ", nrow(object@sample_annotations),
        ". Length of new sample annotation: ",
        length(value), "."
      )
    }
    object@sample_annotations[[name]] <- value
    return(.validate_musica(object))
  }
)

#' @title Add sample annotations from a table
#' @description Adds the columns of a table, such as one read from an
#' annotation file, as sample annotations. Rows are matched to the samples in
#' the \code{\linkS4class{musica}} object by name, so they can be in any
#' order, and the samples keep their order. Rows for samples that aren't in
#' the object are ignored. Samples without a row get \code{NA}, with a
#' warning. An annotation that already exists is replaced.
#' @param musica A \code{\linkS4class{musica}} object.
#' @param annotations A \code{data.frame} with one row per sample: a column of
#' sample names and one column per annotation.
#' @param sample_column The name of the column in \code{annotations} that
#' contains the sample names. They must match \code{\link{sample_names}}.
#' @param convert If \code{TRUE}, every character column other than
#' \code{sample_column} is converted to logical, integer, numeric or
#' character with \code{\link[utils]{type.convert}}, as
#' \code{\link[utils]{read.table}} does. Use it on a table read with
#' \code{colClasses = "character"}, which keeps sample names such as
#' \code{"001"} as they are in the file, where \code{read.table} would read
#' them as numbers, so \code{"001"} would become 1. Default \code{FALSE}.
#' @return The \code{\linkS4class{musica}} object with every other column of
#' \code{annotations} added to its sample annotations.
#' @seealso \code{\link{samp_annot}} to add a single annotation vector that
#' is already in the order of the samples.
#' @export
#' @examples
#' data(musica_sbs96)
#' annot <- read.table(system.file("extdata", "sample_annotations.txt",
#'   package = "musicatk"
#' ), sep = "\t", header = TRUE)
#'
#' # Add the annotations, matching the Sample_Names column to the samples
#' musica_sbs96 <- add_samp_annot(musica_sbs96, annot, "Sample_Names")
#'
#' # View the sample annotations
#' samp_annot(musica_sbs96)
add_samp_annot <- function(musica, annotations, sample_column,
                           convert = FALSE) {
  if (!isTRUE(convert) && !isFALSE(convert)) {
    stop("'convert' must be TRUE or FALSE.")
  }
  new_columns <- .check_annot_table(annotations, sample_column)
  if (convert) {
    annotations[new_columns] <- lapply(annotations[new_columns], function(x) {
      if (is.character(x)) utils::type.convert(x, as.is = TRUE) else x
    })
  }
  samples <- sample_names(musica)
  rows <- .match_annot_rows(annotations[[sample_column]], samples,
                            sample_column)
  for (column in new_columns) {
    samp_annot(musica, column) <- annotations[[column]][rows]
  }

  # Warn only once every column has been added, so an error above isn't
  # preceded by a warning that suggests the annotations were added
  missing <- samples[is.na(rows)]
  if (length(missing) > 0) {
    missing_text <- paste(utils::head(missing, 5), collapse = ", ")
    if (length(missing) > 5) {
      missing_text <- paste0(missing_text, ", ...")
    }
    warning(
      length(missing),
      if (length(missing) == 1) {
        " sample has no row in 'annotations' and was given NA: "
      } else {
        " samples have no row in 'annotations' and were given NA: "
      },
      missing_text,
      call. = FALSE
    )
  }
  return(musica)
}

# Checks the 'annotations' and 'sample_column' arguments of add_samp_annot()
# and returns the names of the annotation columns to add
.check_annot_table <- function(annotations, sample_column) {
  if (!is.data.frame(annotations)) {
    stop("'annotations' must be a data.frame.")
  }
  if (!is.character(sample_column) || length(sample_column) != 1 ||
        is.na(sample_column)) {
    stop("'sample_column' must be a single column name.")
  }
  if (!sample_column %in% colnames(annotations)) {
    stop(
      "'sample_column' ('", sample_column, "') is not a column of ",
      "'annotations'."
    )
  }
  new_columns <- setdiff(colnames(annotations), sample_column)
  if (length(new_columns) == 0) {
    stop(
      "'annotations' has no columns other than 'sample_column', so there ",
      "are no annotations to add. Check the delimiter used to read it."
    )
  }
  if ("Samples" %in% new_columns) {
    stop(
      "'annotations' can't have a 'Samples' column other than ",
      "'sample_column', because 'Samples' holds the sample names."
    )
  }
  return(new_columns)
}

# Returns the row of 'ids' for each sample in 'samples', NA when there is
# none. Stops when no sample matches or a sample is in more than one row.
.match_annot_rows <- function(ids, samples, sample_column) {
  ids <- as.character(ids)
  rows <- match(samples, ids)
  if (all(is.na(rows))) {
    example_text <- paste(utils::head(samples, 3), collapse = ", ")
    stop(
      "None of the sample names in column '", sample_column,
      "' match the samples in 'musica', such as ", example_text,
      ". Check that 'sample_column' is the column with the sample names."
    )
  }
  # Repeated rows for samples that aren't in 'musica' are ignored like the
  # rest of those rows
  repeated <- unique(ids[duplicated(ids) & ids %in% samples])
  if (length(repeated) > 0) {
    repeated_text <- paste(utils::head(repeated, 5), collapse = ", ")
    stop(
      "These samples appear more than once in column '", sample_column,
      "' of 'annotations': ", repeated_text
    )
  }
  return(rows)
}

#' @title Retrieve sample names from a musica object
#' @description Sample names were included in the \code{sample} column
#' in the variant object passed to \code{\link{create_musica_from_variants}}, or
#' in the colnames of the count table object passed to
#' \code{\link{create_musica_from_counts}}. This returns a unique list of
#' samples names in the order they are inside the \code{\linkS4class{musica}}
#' object.
#' @param object A \code{\linkS4class{musica}} object generated by
#' the \link{create_musica_from_variants} or \link{create_musica_from_counts}
#' function.
#' @rdname sample_names
#' @return A character vector of sample names
#' @export
#' @examples
#' data(res)
#' sample_names(res)
setGeneric(
  name = "sample_names",
  def = function(object) {
    standardGeneric("sample_names")
  }
)

#' @rdname sample_names
setMethod(
  f = "sample_names",
  signature = "musica",
  definition = function(object) {
    annot <- object@sample_annotations
    if (nrow(annot) == 0 || !"Samples" %in% colnames(annot)) {
      # Legacy objects without annotations: variant samples in factor
      # level order, or sorted when the column is character
      sample <- object@variants$sample
      if (is.factor(sample)) {
        s <- levels(droplevels(sample))
      } else if (length(sample) > 0) {
        s <- gtools::mixedsort(unique(as.character(sample)))
      } else if (length(object@count_tables) > 0) {
        # Count-only objects: the first count table's columns
        s <- as.character(colnames(object@count_tables[[1]]@count_table))
      } else {
        s <- character(0)
      }
    } else {
      s <- as.character(annot[["Samples"]])
    }
    return(s)
  }
)

#' @title Get or set the genome build of each sample
#' @description A \code{\linkS4class{musica}} object records the genome
#' build its variants are on, for each sample.
#' \code{\link{create_musica_from_variants}} records the build of its
#' \code{genome}. \code{\link{build_standard_table}},
#' \code{\link{add_flank_to_variants}},
#' \code{\link{annotate_transcript_strand}} and
#' \code{\link{annotate_replication_strand}} use the recorded build when
#' no build is given, and stop when the given one differs from it.
#' \code{\link{create_musica_from_counts}} records no build.
#' @details Known builds are stored by their UCSC names, so \code{"GRCh38"},
#' \code{"38"} and \code{"HG38"} are stored as \code{"hg38"}; see
#' \code{\link{select_genome}} for the names it accepts. Other names, such
#' as \code{"hs1"}, are stored as given. A given build is compared with
#' the recorded one only when both are hg19, hg38, mm9 or mm10, as other
#' builds can go by several names.
#'
#' Objects saved with versions of musicatk before 2.7.34 don't hold a
#' build. \code{genome_build()} gives \code{NA} for their samples, and they
#' are updated, with no build recorded, the first time a musicatk function
#' changes or subsets them. \code{updateObject()} updates them explicitly,
#' as well as the ground truth of a \code{\linkS4class{full_benchmark}}.
#' Update such an object before saving it unchanged with
#' \code{saveRDS()}, as Bioconductor's \code{saveRDS()} stops on it.
#' @param object A \code{\linkS4class{musica}} object, or for
#' \code{updateObject()}, a \code{\linkS4class{musica}} or
#' \code{\linkS4class{full_benchmark}} object.
#' @rdname genome_build
#' @return \code{genome_build()} gives a character vector with the build of
#' each sample, named by sample, with \code{NA} where no build is recorded.
#' \code{updateObject()} gives the updated object.
#' @seealso \code{\link{supported_genomes}} for the builds that musicatk
#' can use by name.
#' @export
#' @examples
#' data(musica)
#' genome_build(musica)
#'
#' # The build of every sample
#' genome_build(musica) <- "GRCh38"
#'
#' # The build of each sample, matched by name
#' builds <- rep("hg38", length(sample_names(musica)))
#' names(builds) <- sample_names(musica)
#' genome_build(musica) <- builds
setGeneric(
  name = "genome_build",
  def = function(object) {
    standardGeneric("genome_build")
  }
)

#' @rdname genome_build
setMethod(
  f = "genome_build",
  signature = "musica",
  definition = function(object) {
    return(.stored_builds(object))
  }
)

#' @rdname genome_build
#' @param musica A \code{\linkS4class{musica}} object.
#' @param value One build for every sample, or one per sample. Builds named
#' by sample are matched to the samples by name; unnamed ones are taken in
#' the order of \code{\link{sample_names}}. \code{NA} records no build.
#' @export
setGeneric(
  name = "genome_build<-",
  def = function(musica, value) {
    standardGeneric("genome_build<-")
  }
)

#' @rdname genome_build
setReplaceMethod(
  f = "genome_build",
  signature = c("musica", "ANY"),
  definition = function(musica, value) {
    samples <- sample_names(musica)
    if (!is.atomic(value) || is.null(value) ||
          !length(value) %in% c(1, length(samples))) {
      stop(
        "'value' must have one build for every sample, or one per sample (",
        length(samples), ")."
      )
    }
    if (!is.null(names(value))) {
      # One named build is taken as the build of that sample alone, which
      # would leave the others out, so names must cover every sample
      if (length(value) != length(samples) ||
            anyDuplicated(names(value)) > 0 ||
            !setequal(names(value), samples)) {
        stop(
          "The names of 'value' must be the sample names, as given by ",
          "sample_names(musica)."
        )
      }
      value <- value[samples]
    }
    builds <- rep(.normalize_build(value), length.out = length(samples))
    musica <- .update_musica(musica)
    musica@genome_build <- stats::setNames(builds, samples)
    return(.validate_musica(musica))
  }
)

#' @rdname genome_build
#' @param ... Passed to \code{updateObject()} for the object's parts.
#' @param verbose Whether to say what is updated.
#' @importFrom S4Vectors updateObject
#' @export
setMethod(
  f = "updateObject",
  signature = "musica",
  definition = function(object, ..., verbose = FALSE) {
    if (isTRUE(verbose)) {
      message("updateObject(object = \"musica\")")
    }
    return(.validate_musica(object))
  }
)

# The default show(), which would stop on an object saved without the
# genome_build slot, as it shows every slot
#' @rdname musica-class
#' @param object A \code{musica} object.
#' @return \code{show()} prints the object and returns \code{NULL}
#' invisibly.
setMethod(
  f = "show",
  signature = "musica",
  definition = function(object) {
    methods::showDefault(.update_musica(object))
  }
)

# The build of each sample, named by sample, NA where none is recorded,
# also for objects saved without the genome_build slot
.stored_builds <- function(musica) {
  samples <- sample_names(musica)
  builds <- character(0)
  if (methods::.hasSlot(musica, "genome_build")) {
    builds <- musica@genome_build
  }
  if (length(builds) == 0) {
    builds <- rep(NA_character_, length(samples))
  }
  return(stats::setNames(unname(builds), samples))
}

# Add the slots that objects saved by earlier versions of musicatk lack:
# genome_build, recording no build (2.7.34, ADR 0005), the multimodal slot
# of each result_collection, holding no joint models (2.7.38, ADR 0006),
# and the draws slot of each joint model (2.7.39, ADR 0008). Other objects
# are unchanged.
.update_musica <- function(musica) {
  if (!methods::.hasSlot(musica, "genome_build")) {
    methods::slot(musica, "genome_build", check = FALSE) <- character(0)
  }
  for (result_name in names(musica@result_list)) {
    collection <- musica@result_list[[result_name]]
    if (methods::is(collection, "result_collection")) {
      musica@result_list[[result_name]] <-
        .update_result_collection(collection)
    }
  }
  return(musica)
}

# Update musica as above, check that it is valid and return it. Used by the
# replacement methods in place of validObject(), so an old object is
# updated the first time it is changed.
.validate_musica <- function(musica) {
  musica <- .update_musica(musica)
  methods::validObject(musica)
  return(musica)
}

#' @title Retrieve result_list from a musica object
#' @description The \code{result_list} contains results from various runs
#' @param object A \code{\linkS4class{musica}} object generated by
#' the \link{create_musica_from_variants} or \link{create_musica_from_counts}
#' function.
#' @rdname result_list
#' @return A list of results
#' @export
#' @examples
#' data(res)
#' result_list(res)
setGeneric(
  name = "result_list",
  def = function(object) {
    standardGeneric("result_list")
  }
)

#' @rdname result_list
setMethod(
  f = "result_list",
  signature = "musica",
  definition = function(object) {
    # Objects saved before 2.7.38 get the multimodal slot (ADR 0006)
    return(.update_musica(object)@result_list)
  }
)

#' @rdname result_list
#' @param musica A \code{\linkS4class{musica}} object generated by
#' the \link{create_musica_from_variants} or \link{create_musica_from_counts}
#' function
#' @param value A list of results
#' @export
setGeneric(
  name = "result_list<-",
  def = function(musica, value) {
    standardGeneric("result_list<-")
  }
)

#' @rdname result_list
setReplaceMethod(
  f = "result_list",
  signature = c("musica", "SimpleList"),
  definition = function(musica, value) {
    musica@result_list <- value
    return(.validate_musica(musica))
  }
)

#' @title Retrieve result_list entry from a musica object
#' @description The \code{result_list} contains results from various runs
#' @param object A \code{\linkS4class{musica}} object generated by
#' the \link{create_musica_from_variants} or \link{create_musica_from_counts}
#' function.
#' @param result_name The name of the result_list entry.
#' @rdname get_result_list_entry
#' @return A list of results
#' @export
#' @examples
#' data(res)
#' get_result_list_entry(res, "result")
setGeneric(
  name = "get_result_list_entry",
  def = function(object, result_name) {
    standardGeneric("get_result_list_entry")
  }
)

#' @rdname get_result_list_entry
setMethod(
  f = "get_result_list_entry",
  signature = c("musica", "character"),
  definition = function(object, result_name) {
    return(.update_musica(object)@result_list[[result_name]])
  }
)


################################################ 33

#' @title Retrieve the names of count_tables from a musica object
#' @description The \code{count_tables} contains standard and/or custom
#' count tables created from variants
#' @param object A \code{\linkS4class{musica}} object generated by
#' the \link{create_musica_from_variants} or \link{create_musica_from_counts}
#' function.
#' @rdname built_tables
#' @return The names of created count_tables
#' @export
#' @examples
#' data(res)
#' built_tables(res)
setGeneric(
  name = "built_tables",
  def = function(object) {
    standardGeneric("built_tables")
  }
)

#' @rdname built_tables
setMethod(
  f = "built_tables",
  signature = "musica",
  definition = function(object) {
    return(names(object@count_tables))
  }
)
