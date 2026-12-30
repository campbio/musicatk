#' @include class_result_collection.R class_result_model.R
NULL

# Multimodal model object -------------------------------

# An empty signature_map, with its three character columns
.empty_signature_map <- function() {
  data.frame(
    label = character(0), modality = character(0), signature = character(0),
    stringsAsFactors = FALSE
  )
}

#' Object that contains a model fitted jointly on several modalities
#'
#' A \code{multimodal_model} holds the parts of a model fitted on several
#' modalities at once, such as SBS96, DBS78 and IND83, that belong to no
#' single modality. Each modality's signatures and exposures are stored as an
#' ordinary \code{\linkS4class{result_model}} in the same result, under the
#' same model ID, so that every function that works on one modality works on
#' them unchanged. Use \code{\link{add_multimodal_result}} to store one and
#' \code{\link{get_multimodal}} to get it back.
#'
#' @details
#' Conventions:
#' \itemize{
#'   \item \code{signature_map} has one row per (\code{label},
#'   \code{modality}) pair that has a signature. \code{label} identifies a
#'   signature or process across the joint parameters, and \code{signature}
#'   is its column name in that modality's \code{\linkS4class{result_model}}.
#'   A process with no component in a modality has no row for it. Renaming
#'   a signature changes only the \code{signature} column.
#'   \item Joint parameters indexed by signature use the map's labels as
#'   names or dimnames.
#'   \item Entries of \code{sample_parameters} are matrices with the samples
#'   of the exposures as columns, in the same order. Subsetting the samples
#'   of the \code{\linkS4class{musica}} object subsets them too.
#'   \item Each entry of \code{credible_intervals} is named by a parameter
#'   and is \code{list(lower, upper, probs)}: \code{lower} and \code{upper}
#'   have the shape and dimnames of the estimate, and \code{probs} gives
#'   their probabilities, such as \code{c(0.025, 0.975)}. The
#'   \code{credible_intervals} of a \code{\linkS4class{result_model}} use the
#'   same structure, keyed \code{"signatures"} and \code{"exposures"}.
#'   \item \code{diagnostics}, for Bayesian fits: \code{per_chain} (a
#'   data.frame with one row per chain) and \code{per_parameter} (a
#'   data.frame with one row per parameter). Empty when not computed. In a
#'   \code{\link{motet}} model \code{per_parameter} covers every fitted
#'   process, stored or not, and its column \code{stored} marks the
#'   parameters of the stored ones. \code{\link{motet}} adds
#'   \code{pruning}, a row per fitted process and modality, and
#'   \code{unpruned}, the posterior means and credible intervals of every
#'   fitted process, which \code{\link{motet_reprune}} prunes again.
#'   \item \code{fit_settings}: at least \code{engine} (such as
#'   \code{"stan"}), \code{algorithm} (such as \code{"nuts"}), \code{seed}
#'   and \code{versions} (a named character vector of package and engine
#'   versions). Fitting functions add their own entries.
#'   \item \code{draws}, empty unless a fitting function was asked to keep
#'   posterior draws (such as \code{motive(keep_draws = TRUE)}):
#'   \code{chain}, the chain each draw came from; \code{joint}, arrays of
#'   joint parameters with the draw as first dimension, named like
#'   \code{other_parameters} and \code{sample_parameters}; and
#'   \code{modality}, for each modality, \code{signatures} (draws x motifs
#'   x signatures) and \code{exposures} (draws x signatures x samples).
#'   The draws are already aligned across chains. Subsetting samples and
#'   \code{\link{name_signatures}} keep them in step.
#' }
#'
#' @slot model_id The model identifier, shared with the model's
#' \code{\linkS4class{result_model}} in each modality
#' @slot method The method used to fit the model, such as \code{"motive"}
#' @slot modalities The modalities of the model
#' @slot signature_map A data.frame with the character columns \code{label},
#' \code{modality} and \code{signature}, linking the joint parameters to the
#' signatures of each modality
#' @slot other_parameters A named \code{SimpleList} of joint parameters, such
#' as a correlation matrix
#' @slot sample_parameters A named \code{SimpleList} of joint parameters with
#' samples as columns
#' @slot credible_intervals A named \code{SimpleList} of credible intervals
#' of the parameters
#' @slot diagnostics A named \code{SimpleList} of fit diagnostics
#' @slot fit_settings A named list of the settings used for the fit
#' @slot draws A \code{SimpleList} of posterior draws, empty unless they
#' were kept (see Details)
#' @seealso \code{\link{add_multimodal_result}}, \code{\link{get_multimodal}}
#' @exportClass multimodal_model
setClass("multimodal_model",
  slots = c(
    model_id = "character",
    method = "character",
    modalities = "character",
    signature_map = "data.frame",
    other_parameters = "SimpleList",
    sample_parameters = "SimpleList",
    credible_intervals = "SimpleList",
    diagnostics = "SimpleList",
    fit_settings = "list",
    draws = "SimpleList"
  ),
  prototype = list(
    model_id = character(0), method = character(0),
    modalities = character(0),
    signature_map = .empty_signature_map(),
    other_parameters = S4Vectors::SimpleList(),
    sample_parameters = S4Vectors::SimpleList(),
    credible_intervals = S4Vectors::SimpleList(),
    diagnostics = S4Vectors::SimpleList(),
    fit_settings = list(),
    draws = S4Vectors::SimpleList()
  )
)

# TRUE when 'x' is one string that is neither NA nor empty
.is_single_string <- function(x) {
  is.character(x) && length(x) == 1 && !is.na(x) && nzchar(x)
}

# TRUE when 'x' has no NA or empty values and no duplicates
.is_unique_strings <- function(x) {
  !anyNA(x) && all(nzchar(x)) && anyDuplicated(x) == 0
}

# At most five items of 'x' for a message, with ", ..." when there are more,
# else followed by 'end', so a sentence doesn't end in "...."
.head_items <- function(x, end = "") {
  items <- paste(utils::head(x, 5), collapse = ", ")
  if (length(x) > 5) {
    return(paste0(items, ", ..."))
  }
  return(paste0(items, end))
}

# TRUE when every entry of the list 'x' has a name (an empty list is fine)
.all_named <- function(x) {
  length(x) == 0 || (!is.null(names(x)) && !anyNA(names(x)) &&
                       all(nzchar(names(x))))
}

# Errors of the signature_map of a multimodal_model (rules V4 to V8)
.signature_map_errors <- function(map, modalities) {
  columns <- c("label", "modality", "signature")
  well_formed <- ncol(map) == 3 && setequal(colnames(map), columns) &&
    all(vapply(columns, function(column) {
      values <- map[[column]]
      is.character(values) && !anyNA(values) && all(nzchar(values))
    }, logical(1)))
  if (!well_formed) {
    return(paste0(
      "'signature_map' must have the character columns 'label', ",
      "'modality' and 'signature', with no missing or empty values."
    ))
  }
  errors <- character()
  unknown <- setdiff(map$modality, modalities)
  if (length(unknown) > 0) {
    errors <- c(errors, paste0(
      "'signature_map' has modalities that are not in 'modalities': ",
      .head_items(unknown, end = ".")
    ))
  }
  without_rows <- setdiff(modalities, map$modality)
  if (length(without_rows) > 0) {
    errors <- c(errors, paste0(
      "Every modality needs at least one row in 'signature_map'; none for: ",
      .head_items(without_rows, end = ".")
    ))
  }
  duplicated_rows <- duplicated(map[, c("modality", "signature")])
  if (any(duplicated_rows)) {
    errors <- c(errors, paste0(
      "'signature_map' lists a signature more than once in a modality: ",
      .head_items(unique(paste0(
        map$modality[duplicated_rows], "/", map$signature[duplicated_rows]
      )))
    ))
  }
  duplicated_rows <- duplicated(map[, c("label", "modality")])
  if (any(duplicated_rows)) {
    errors <- c(errors, paste0(
      "'signature_map' lists a label more than once in a modality: ",
      .head_items(unique(paste0(
        map$label[duplicated_rows], "/", map$modality[duplicated_rows]
      )))
    ))
  }
  return(errors)
}

# Errors of the sample_parameters of a multimodal_model (rules V12, V13)
.sample_parameter_errors <- function(sample_parameters) {
  # A matrix with no columns, after subsetting to samples the model doesn't
  # have, has no column names
  well_formed <- vapply(as.list(sample_parameters), function(value) {
    columns <- colnames(value)
    is.matrix(value) && (ncol(value) == 0 ||
                           (!is.null(columns) && .is_unique_strings(columns)))
  }, logical(1))
  if (!all(well_formed)) {
    return(paste0(
      "Every entry of 'sample_parameters' must be a matrix with unique ",
      "sample names as column names."
    ))
  }
  if (length(sample_parameters) > 1) {
    columns <- lapply(as.list(sample_parameters), colnames)
    if (!all(vapply(columns, identical, logical(1), columns[[1]]))) {
      return(paste0(
        "All entries of 'sample_parameters' must have the same column ",
        "names in the same order."
      ))
    }
  }
  return(character())
}

# TRUE when 'interval' is list(lower, upper, probs) with 'lower' and 'upper'
# shaped and named like 'parameter' and two increasing probabilities in
# [0, 1]. Names are required to match so the intervals can be subset and
# reordered by sample with the parameter.
.is_valid_interval <- function(interval, parameter) {
  if (!is.list(interval) ||
        !all(c("lower", "upper", "probs") %in% names(interval))) {
    return(FALSE)
  }
  same_shape <- function(x) {
    identical(dim(x), dim(parameter)) && length(x) == length(parameter) &&
      identical(dimnames(x), dimnames(parameter)) &&
      identical(names(x), names(parameter))
  }
  probs <- interval$probs
  same_shape(interval$lower) && same_shape(interval$upper) &&
    is.numeric(probs) && length(probs) == 2 && !anyNA(probs) &&
    probs[1] < probs[2] && all(probs >= 0 & probs <= 1)
}

# Errors of the credible_intervals of a multimodal_model (rules V14, V15)
.credible_interval_errors <- function(intervals, parameters) {
  interval_names <- names(intervals)
  if (is.null(interval_names)) {
    interval_names <- rep("", length(intervals))
  }
  errors <- character()
  unknown <- setdiff(interval_names, names(parameters))
  if (length(unknown) > 0) {
    errors <- c(errors, paste0(
      "'credible_intervals' has entries for parameters that don't exist: ",
      .head_items(unknown, end = ".")
    ))
  }
  for (name in intersect(interval_names, names(parameters))) {
    if (!.is_valid_interval(intervals[[name]], parameters[[name]])) {
      errors <- c(errors, paste0(
        "Credible interval '", name, "' must be a list of 'lower' and ",
        "'upper', each shaped and named like the parameter, and 'probs', ",
        "two increasing probabilities between 0 and 1."
      ))
    }
  }
  return(errors)
}

# The draws of a joint model, or an empty SimpleList for a joint model saved
# under 2.7.38, which has no 'draws' slot (ADR 0008). Every read of the slot
# goes through this helper.
.joint_draws <- function(joint) {
  if (!methods::.hasSlot(joint, "draws")) {
    return(S4Vectors::SimpleList())
  }
  return(joint@draws)
}

# Errors of the draws of a multimodal_model (rules V18 to V22), checked
# only when there are draws. 'parameter_names' are the names of its
# other_parameters and sample_parameters.
.draws_errors <- function(draws, parameter_names, modalities) {
  if (length(draws) == 0) {
    return(character())
  }
  entries <- names(draws)
  if (is.null(entries) || !"chain" %in% entries ||
        !all(entries %in% c("chain", "joint", "modality"))) {
    return(paste0(
      "'draws' must have an entry 'chain' and may have 'joint' and ",
      "'modality'; found: ",
      .head_items(if (is.null(entries)) "no names" else entries, end = ".")
    ))
  }
  chain <- draws$chain
  if (!is.numeric(chain) || length(chain) == 0 || anyNA(chain) ||
        any(chain != round(chain))) {
    return("'draws$chain' must be a vector of chain numbers.")
  }

  errors <- character()
  joint <- if ("joint" %in% entries) as.list(draws$joint) else list()
  modality_draws <- if ("modality" %in% entries) {
    as.list(draws$modality)
  } else {
    list()
  }
  arrays <- c(joint, unlist(lapply(modality_draws, as.list),
                            recursive = FALSE))
  has_rows <- vapply(arrays, function(x) {
    (is.array(x) || is.matrix(x)) && dim(x)[1] == length(chain)
  }, logical(1))
  if (!all(has_rows)) {
    errors <- c(errors, paste0(
      "Every array in 'draws' must have one row per draw (",
      length(chain), ")."
    ))
  }
  unknown <- setdiff(names(joint), parameter_names)
  if (length(joint) > 0 && (!.all_named(joint) || length(unknown) > 0)) {
    errors <- c(errors, paste0(
      "'draws$joint' has entries for parameters that don't exist: ",
      .head_items(unknown, end = ".")
    ))
  }
  entry_ok <- function(x) {
    length(x) > 0 && .all_named(x) &&
      all(names(x) %in% c("signatures", "exposures"))
  }
  modality_ok <- length(modality_draws) == 0 ||
    (.all_named(modality_draws) &&
       all(names(modality_draws) %in% modalities) &&
       all(vapply(modality_draws, entry_ok, logical(1))))
  if (!modality_ok) {
    errors <- c(errors, paste0(
      "'draws$modality' must be named by the model's modalities, each ",
      "with 'signatures' and/or 'exposures'."
    ))
  }
  return(errors)
}

# Validity: the structure shared by every joint model. Model-specific
# parameters are not checked.
.valid_multimodal_model <- function(object) {
  errors <- character()
  if (!.is_single_string(object@model_id)) {
    errors <- c(errors, "'model_id' must be a single non-empty string.")
  }
  if (!.is_single_string(object@method)) {
    errors <- c(errors, "'method' must be a single non-empty string.")
  }
  modalities <- object@modalities
  if (length(modalities) == 0 || !.is_unique_strings(modalities)) {
    errors <- c(errors, paste0(
      "'modalities' must be one or more unique, non-empty strings."
    ))
  }
  errors <- c(errors, .signature_map_errors(object@signature_map, modalities))

  other_parameters <- object@other_parameters
  sample_parameters <- object@sample_parameters
  for (slot_name in c("other_parameters", "sample_parameters")) {
    parameter_names <- names(methods::slot(object, slot_name))
    if (!.all_named(methods::slot(object, slot_name)) ||
          anyDuplicated(parameter_names) > 0) {
      errors <- c(errors, paste0(
        "Every entry of '", slot_name, "' must have a unique, non-empty name."
      ))
    }
  }
  in_both <- intersect(names(other_parameters), names(sample_parameters))
  in_both <- in_both[!is.na(in_both) & nzchar(in_both)]
  if (length(in_both) > 0) {
    errors <- c(errors, paste0(
      "These names are in both 'other_parameters' and 'sample_parameters': ",
      .head_items(in_both, end = ".")
    ))
  }
  errors <- c(errors, .sample_parameter_errors(sample_parameters))
  parameters <- c(as.list(other_parameters), as.list(sample_parameters))
  errors <- c(errors, .credible_interval_errors(
    object@credible_intervals, parameters
  ))

  if (!.all_named(object@diagnostics)) {
    errors <- c(errors, "Every entry of 'diagnostics' must be named.")
  }
  if (!.all_named(object@fit_settings)) {
    errors <- c(errors, "Every entry of 'fit_settings' must be named.")
  }
  errors <- c(errors, .draws_errors(
    .joint_draws(object),
    c(names(other_parameters), names(sample_parameters)), modalities
  ))
  if (length(errors) == 0) TRUE else errors
}

setValidity("multimodal_model", .valid_multimodal_model)

# Internal helpers -------------------------------

# The joint models of a result_collection, or an empty SimpleList for a
# collection saved before 2.7.38, which has no 'multimodal' slot. Every read
# of the slot goes through this helper.
.collection_multimodal <- function(collection) {
  if (!methods::.hasSlot(collection, "multimodal")) {
    return(S4Vectors::SimpleList())
  }
  return(collection@multimodal)
}

# The method a multimodal model was fitted with, such as "motet". Every
# read of the slot outside this file goes through this helper.
.model_method <- function(joint) {
  return(joint@method)
}

# 'model_id' when the collection has a joint model of that ID that includes
# 'modality', otherwise NULL
.joint_model_of <- function(collection, modality, model_id) {
  joints <- .collection_multimodal(collection)
  if (length(model_id) != 1 || !model_id %in% names(joints)) {
    return(NULL)
  }
  joint <- joints[[model_id]]
  if (methods::is(joint, "multimodal_model") &&
        modality %in% joint@modalities) {
    return(model_id)
  }
  return(NULL)
}

# Errors of the links of a joint model to its per-modality models (rules L3
# to L6), after the prefix naming the model
.joint_link_errors <- function(joint, models) {
  missing_models <- names(models)[!vapply(
    models, methods::is, logical(1), "result_model"
  )]
  if (length(missing_models) > 0) {
    return(paste0("has no model in modality '", missing_models, "'."))
  }
  errors <- character()
  map <- joint@signature_map
  for (modality in names(models)) {
    map_signatures <- map$signature[map$modality == modality]
    model_signatures <- colnames(models[[modality]]@signatures)
    missing_from_model <- setdiff(map_signatures, model_signatures)
    not_in_map <- setdiff(model_signatures, map_signatures)
    if (length(missing_from_model) > 0 || length(not_in_map) > 0) {
      errors <- c(errors, paste0(
        "the signatures of modality '", modality, "' don't match its ",
        "signature_map (missing from the model: ",
        if (length(missing_from_model) > 0) {
          .head_items(missing_from_model)
        } else {
          "none"
        },
        "; not in the map: ",
        if (length(not_in_map) > 0) .head_items(not_in_map) else "none",
        ")."
      ))
    }
  }
  samples <- lapply(models, function(model) colnames(model@exposures))
  if (!all(vapply(samples, identical, logical(1), samples[[1]]))) {
    errors <- c(errors, paste0(
      "the exposures of its modalities must have the same samples in the ",
      "same order."
    ))
  }
  sample_parameters <- as.list(joint@sample_parameters)
  if (length(sample_parameters) > 0 &&
        !all(vapply(lapply(sample_parameters, colnames), identical,
                    logical(1), samples[[1]]))) {
    errors <- c(errors, paste0(
      "the columns of 'sample_parameters' must be the samples of its ",
      "exposures, in the same order."
    ))
  }
  draws <- .joint_draws(joint)
  for (name in intersect(names(draws$joint), names(sample_parameters))) {
    x <- draws$joint[[name]]
    if (!identical(dimnames(x)[[length(dim(x))]],
                   colnames(sample_parameters[[name]]))) {
      errors <- c(errors, paste0(
        "the draws of '", name, "' must have the samples of its ",
        "sample_parameters entry as their last dimension."
      ))
    }
  }
  modality_draws <- draws$modality
  for (modality in intersect(names(modality_draws), names(models))) {
    model <- models[[modality]]
    draws <- modality_draws[[modality]]
    matches <- function(x, names) {
      is.null(x) || identical(unname(dimnames(x)[2:3]), unname(names))
    }
    if (!matches(draws$signatures, dimnames(model@signatures)) ||
          !matches(draws$exposures, dimnames(model@exposures))) {
      errors <- c(errors, paste0(
        "the draws of modality '", modality, "' don't match its model's ",
        "signatures or samples."
      ))
    }
  }
  return(errors)
}

# Errors of the joint models of a result_collection: each must be a valid
# multimodal_model named by its model_id, with a result_model of the same ID
# in each of its modalities that matches its signature_map and samples.
# Called by the validity methods of both result_collection and musica.
.multimodal_link_errors <- function(collection, result_name) {
  joints <- .collection_multimodal(collection)
  errors <- character()
  if (length(joints) > 0 &&
        (is.null(names(joints)) || !.is_unique_strings(names(joints)))) {
    errors <- c(errors, paste0(
      "The multimodal models of result '", result_name, "' must have ",
      "unique, non-empty names."
    ))
  }
  ids <- unique(names(joints))
  for (id in ids[!is.na(ids) & nzchar(ids)]) {
    prefix <- paste0(
      "Multimodal model '", id, "' (result '", result_name, "'): "
    )
    joint <- joints[[id]]
    if (!methods::is(joint, "multimodal_model")) {
      errors <- c(errors, paste0(prefix, "must be a multimodal_model."))
      next
    }
    if (!identical(joint@model_id, id)) {
      errors <- c(errors, paste0(
        prefix, "its model_id is '", paste(joint@model_id, collapse = ", "),
        "', not its name."
      ))
    }
    # validObject() doesn't check objects nested in slots, so check the
    # joint model itself, for example after its signatures were renamed
    joint_errors <- .valid_multimodal_model(joint)
    if (!isTRUE(joint_errors)) {
      errors <- c(errors, paste0(prefix, joint_errors))
      next
    }
    models <- lapply(joint@modalities, function(modality) {
      collection@modality[[modality]][[id]]
    })
    names(models) <- joint@modalities
    link_errors <- .joint_link_errors(joint, models)
    if (length(link_errors) > 0) {
      errors <- c(errors, paste0(prefix, link_errors))
    }
  }
  return(errors)
}

# 'joint' with the signatures of 'modality' renamed from 'old' to 'new', in
# its signature_map and in the dimnames of that modality's draws. Labels
# don't change, so joint parameters and their draws don't either. The
# result is not validated, so it can be used while the per-modality model
# is being renamed.
.rename_joint_signatures <- function(joint, modality, old, new) {
  map <- joint@signature_map
  rows <- map$modality == modality
  # as.character(): a factor would be stored as its integer codes
  map$signature[rows] <- as.character(new)[match(map$signature[rows], old)]
  joint@signature_map <- map

  draws <- .joint_draws(joint)
  modality_draws <- draws$modality[[modality]]
  if (!is.null(modality_draws)) {
    rename <- function(x, dim) {
      dimnames(x)[[dim]] <- as.character(new)[match(dimnames(x)[[dim]], old)]
      x
    }
    if (!is.null(modality_draws$signatures)) {
      modality_draws$signatures <- rename(modality_draws$signatures, 3)
    }
    if (!is.null(modality_draws$exposures)) {
      modality_draws$exposures <- rename(modality_draws$exposures, 2)
    }
    draws$modality[[modality]] <- modality_draws
    joint@draws <- draws
  }
  return(joint)
}

# The entry 'name' of 'params', or all of them when 'name' is NULL; used by
# the accessors that take 'name'
.parameter_entry <- function(params, name, slot_name, model_id) {
  if (is.null(name)) {
    return(params)
  }
  if (length(name) == 1 && !is.na(name) && name %in% names(params)) {
    return(params[[name]])
  }
  available <- if (length(params) == 0) {
    "none"
  } else {
    paste(names(params), collapse = ", ")
  }
  stop(
    "'", paste(name, collapse = ", "), "' is not in ", slot_name,
    " of model '", model_id, "'. Available: ", available, "."
  )
}

# Accessors -------------------------------

#' @title Retrieve a multimodal model from a musica or result_collection
#' object
#' @description Gets the \code{\linkS4class{multimodal_model}} that holds
#' the joint parameters of a model fitted on several modalities. The
#' signatures and exposures of each modality are ordinary models, read with
#' \code{\link{signatures}}, \code{\link{exposures}} and
#' \code{\link{get_model}} with the same model ID.
#' @param x A \code{\linkS4class{musica}} or
#' \code{\linkS4class{result_collection}} object.
#' @param result The name of the result_list entry. Used when \code{x} is a
#' \code{\linkS4class{musica}} object.
#' @param model_id The model identifier of the multimodal model.
#' @param ... Other inputs
#' @rdname get_multimodal
#' @return A \code{\linkS4class{multimodal_model}} object
#' @seealso \code{\link{add_multimodal_result}}
#' @export
#' @examples
#' data(res)
#' # Store a toy two-modality model (see add_multimodal_result())
#' sbs_signatures <- signatures(res, "result", "SBS96", "res")
#' sbs_exposures <- exposures(res, "result", "SBS96", "res")
#' toy_signatures <- matrix(c(0.7, 0.1, 0.1, 0.1, 0.1, 0.2, 0.3, 0.4),
#'   nrow = 4, dimnames = list(paste0("motif", 1:4), c("Sig1", "Sig2"))
#' )
#' toy_exposures <- matrix(10, nrow = 2, ncol = ncol(sbs_exposures),
#'   dimnames = list(c("Sig1", "Sig2"), colnames(sbs_exposures))
#' )
#' res <- add_multimodal_result(res,
#'   result_name = "result", model_id = "joint_example", method = "example",
#'   signatures = list(SBS96 = sbs_signatures, TOY = toy_signatures),
#'   exposures = list(SBS96 = sbs_exposures, TOY = toy_exposures)
#' )
#' # Get the joint model
#' get_multimodal(res, "result", "joint_example")
setGeneric(
  name = "get_multimodal",
  def = function(x, ...) {
    standardGeneric("get_multimodal")
  }
)

#' @rdname get_multimodal
setMethod(
  f = "get_multimodal",
  signature = "musica",
  definition = function(x, result, model_id) {
    x <- .update_musica(x)
    if (length(result) != 1 || !result %in% names(x@result_list)) {
      stop(
        "The result '", paste(result, collapse = ", "), "' was not found ",
        "in the result list."
      )
    }
    return(get_multimodal(x@result_list[[result]], model_id))
  }
)

#' @rdname get_multimodal
setMethod(
  f = "get_multimodal",
  signature = "result_collection",
  definition = function(x, model_id) {
    joints <- .collection_multimodal(x)
    if (length(model_id) != 1 || is.na(model_id) ||
          !model_id %in% names(joints)) {
      available <- if (length(joints) == 0) {
        "none"
      } else {
        paste(names(joints), collapse = ", ")
      }
      stop(
        "The multimodal model '", paste(model_id, collapse = ", "),
        "' was not found. Multimodal models in this result: ", available,
        "."
      )
    }
    return(joints[[model_id]])
  }
)

#' @rdname model_id
setMethod(
  f = "model_id",
  signature = "multimodal_model",
  definition = function(x) {
    return(x@model_id)
  }
)

#' @rdname modality
setMethod(
  f = "modality",
  signature = "multimodal_model",
  definition = function(x) {
    return(x@modalities)
  }
)

#' @rdname num_signatures
setMethod(
  f = "num_signatures",
  signature = "multimodal_model",
  definition = function(x) {
    map_modalities <- x@signature_map$modality
    return(vapply(x@modalities, function(modality) {
      sum(map_modalities == modality)
    }, integer(1)))
  }
)

#' @rdname other_parameters
#' @param name For a \code{\linkS4class{multimodal_model}}, the name of one
#' parameter to return, or \code{NULL} for all of them. Default \code{NULL}.
setMethod(
  f = "other_parameters",
  signature = "multimodal_model",
  definition = function(x, name = NULL) {
    return(.parameter_entry(
      x@other_parameters, name, "other_parameters", x@model_id
    ))
  }
)

#' @rdname credible_intervals
#' @param name For a \code{\linkS4class{multimodal_model}}, the name of the
#' parameter whose interval to return, or \code{NULL} for all of them.
#' Default \code{NULL}.
setMethod(
  f = "credible_intervals",
  signature = "multimodal_model",
  definition = function(x, name = NULL) {
    return(.parameter_entry(
      x@credible_intervals, name, "credible_intervals", x@model_id
    ))
  }
)

#' @title Retrieve the per-sample parameters of a multimodal model
#' @description Joint parameters with one column per sample, such as the
#' activity of each process in each sample. The columns are the samples of
#' the model's exposures, in the same order.
#' @param x A \code{\linkS4class{multimodal_model}} object, from
#' \code{\link{get_multimodal}}.
#' @param name The name of one parameter to return, or \code{NULL} for all
#' of them. Default \code{NULL}.
#' @param ... Other inputs
#' @rdname sample_parameters
#' @return A matrix with samples as columns, or a \code{SimpleList} of them
#' when \code{name} is \code{NULL}
#' @export
#' @examples
#' data(res)
#' # Store a toy two-modality model with one per-sample parameter
#' sbs_signatures <- signatures(res, "result", "SBS96", "res")
#' sbs_exposures <- exposures(res, "result", "SBS96", "res")
#' toy_signatures <- matrix(c(0.7, 0.1, 0.1, 0.1, 0.1, 0.2, 0.3, 0.4),
#'   nrow = 4, dimnames = list(paste0("motif", 1:4), c("Sig1", "Sig2"))
#' )
#' toy_exposures <- matrix(10, nrow = 2, ncol = ncol(sbs_exposures),
#'   dimnames = list(c("Sig1", "Sig2"), colnames(sbs_exposures))
#' )
#' coverage <- matrix(1, nrow = 1, ncol = ncol(sbs_exposures),
#'   dimnames = list("coverage", colnames(sbs_exposures))
#' )
#' res <- add_multimodal_result(res,
#'   result_name = "result", model_id = "joint_example", method = "example",
#'   signatures = list(SBS96 = sbs_signatures, TOY = toy_signatures),
#'   exposures = list(SBS96 = sbs_exposures, TOY = toy_exposures),
#'   sample_parameters = list(coverage = coverage)
#' )
#' # Get the joint model, then its per-sample parameter
#' joint <- get_multimodal(res, "result", "joint_example")
#' sample_parameters(joint, "coverage")
setGeneric(
  name = "sample_parameters",
  def = function(x, ...) {
    standardGeneric("sample_parameters")
  }
)

#' @rdname sample_parameters
setMethod(
  f = "sample_parameters",
  signature = "multimodal_model",
  definition = function(x, name = NULL) {
    return(.parameter_entry(
      x@sample_parameters, name, "sample_parameters", x@model_id
    ))
  }
)

#' @title Retrieve the signature map of a multimodal model
#' @description The signature map links the joint parameters of a
#' multimodal model to the signatures of each modality. It has one row per
#' signature of each modality: \code{label} names the signature or process
#' in the joint parameters, and \code{signature} is its column name in that
#' modality's signatures.
#' @param x A \code{\linkS4class{multimodal_model}} object, from
#' \code{\link{get_multimodal}}.
#' @param ... Other inputs
#' @rdname signature_map
#' @return A data.frame with the columns \code{label}, \code{modality} and
#' \code{signature}
#' @export
#' @examples
#' data(res)
#' # Store a toy two-modality model (see add_multimodal_result())
#' sbs_signatures <- signatures(res, "result", "SBS96", "res")
#' sbs_exposures <- exposures(res, "result", "SBS96", "res")
#' toy_signatures <- matrix(c(0.7, 0.1, 0.1, 0.1, 0.1, 0.2, 0.3, 0.4),
#'   nrow = 4, dimnames = list(paste0("motif", 1:4), c("Sig1", "Sig2"))
#' )
#' toy_exposures <- matrix(10, nrow = 2, ncol = ncol(sbs_exposures),
#'   dimnames = list(c("Sig1", "Sig2"), colnames(sbs_exposures))
#' )
#' res <- add_multimodal_result(res,
#'   result_name = "result", model_id = "joint_example", method = "example",
#'   signatures = list(SBS96 = sbs_signatures, TOY = toy_signatures),
#'   exposures = list(SBS96 = sbs_exposures, TOY = toy_exposures)
#' )
#' # Get the joint model, then its signature map
#' joint <- get_multimodal(res, "result", "joint_example")
#' signature_map(joint)
setGeneric(
  name = "signature_map",
  def = function(x, ...) {
    standardGeneric("signature_map")
  }
)

#' @rdname signature_map
setMethod(
  f = "signature_map",
  signature = "multimodal_model",
  definition = function(x) {
    return(x@signature_map)
  }
)

#' @title Retrieve the fit diagnostics of a multimodal model
#' @description Diagnostics of the fit, such as \code{per_chain} and
#' \code{per_parameter} data.frames for Bayesian fits. Empty when they were
#' not computed.
#' @param x A \code{\linkS4class{multimodal_model}} object, from
#' \code{\link{get_multimodal}}.
#' @param ... Other inputs
#' @rdname diagnostics
#' @return A named \code{SimpleList}
#' @export
#' @examples
#' data(res)
#' # Store a toy two-modality model with one diagnostic
#' sbs_signatures <- signatures(res, "result", "SBS96", "res")
#' sbs_exposures <- exposures(res, "result", "SBS96", "res")
#' toy_signatures <- matrix(c(0.7, 0.1, 0.1, 0.1, 0.1, 0.2, 0.3, 0.4),
#'   nrow = 4, dimnames = list(paste0("motif", 1:4), c("Sig1", "Sig2"))
#' )
#' toy_exposures <- matrix(10, nrow = 2, ncol = ncol(sbs_exposures),
#'   dimnames = list(c("Sig1", "Sig2"), colnames(sbs_exposures))
#' )
#' per_chain <- data.frame(chain = 1:2, mean_lp = c(-100, -101))
#' res <- add_multimodal_result(res,
#'   result_name = "result", model_id = "joint_example", method = "example",
#'   signatures = list(SBS96 = sbs_signatures, TOY = toy_signatures),
#'   exposures = list(SBS96 = sbs_exposures, TOY = toy_exposures),
#'   diagnostics = list(per_chain = per_chain)
#' )
#' # Get the joint model, then its diagnostics
#' joint <- get_multimodal(res, "result", "joint_example")
#' diagnostics(joint)
setGeneric(
  name = "diagnostics",
  def = function(x, ...) {
    standardGeneric("diagnostics")
  }
)

#' @rdname diagnostics
setMethod(
  f = "diagnostics",
  signature = "multimodal_model",
  definition = function(x) {
    return(x@diagnostics)
  }
)

#' @title Retrieve the fit settings of a multimodal model
#' @description The settings used to fit the model, such as the inference
#' engine, algorithm, seed and package versions.
#' @param x A \code{\linkS4class{multimodal_model}} object, from
#' \code{\link{get_multimodal}}.
#' @param ... Other inputs
#' @rdname fit_settings
#' @return A named list
#' @export
#' @examples
#' data(res)
#' # Store a toy two-modality model with its fit settings
#' sbs_signatures <- signatures(res, "result", "SBS96", "res")
#' sbs_exposures <- exposures(res, "result", "SBS96", "res")
#' toy_signatures <- matrix(c(0.7, 0.1, 0.1, 0.1, 0.1, 0.2, 0.3, 0.4),
#'   nrow = 4, dimnames = list(paste0("motif", 1:4), c("Sig1", "Sig2"))
#' )
#' toy_exposures <- matrix(10, nrow = 2, ncol = ncol(sbs_exposures),
#'   dimnames = list(c("Sig1", "Sig2"), colnames(sbs_exposures))
#' )
#' res <- add_multimodal_result(res,
#'   result_name = "result", model_id = "joint_example", method = "example",
#'   signatures = list(SBS96 = sbs_signatures, TOY = toy_signatures),
#'   exposures = list(SBS96 = sbs_exposures, TOY = toy_exposures),
#'   fit_settings = list(engine = "none", seed = 1)
#' )
#' # Get the joint model, then its fit settings
#' joint <- get_multimodal(res, "result", "joint_example")
#' fit_settings(joint)
setGeneric(
  name = "fit_settings",
  def = function(x, ...) {
    standardGeneric("fit_settings")
  }
)

#' @rdname fit_settings
setMethod(
  f = "fit_settings",
  signature = "multimodal_model",
  definition = function(x) {
    return(x@fit_settings)
  }
)

#' Posterior draws of a multimodal model
#'
#' Returns the posterior draws kept with a model fitted jointly on several
#' modalities, such as by \code{\link{motive}} with
#' \code{keep_draws = TRUE}. They are empty unless draws were kept.
#'
#' The draws are a \code{SimpleList} with the entries:
#' \itemize{
#'   \item \code{chain}: the chain each draw came from;
#'   \item \code{joint}: arrays of joint parameters, such as \code{mu}
#'   (draws x labels) or \code{correlation} (draws x labels x labels), with
#'   the labels of \code{\link{signature_map}};
#'   \item \code{modality}: for each modality, \code{signatures} (draws x
#'   motifs x signatures) and \code{exposures} (draws x signatures x
#'   samples).
#' }
#' The draws of all kept chains are stacked, and their signatures are
#' already matched to the same labels, so they can be summarized directly,
#' for example with \code{apply(draws$joint$correlation, c(2, 3), mean)}.
#'
#' @param x A \linkS4class{multimodal_model}, from
#' \code{\link{get_multimodal}}.
#' @param ... Other inputs
#' @return A \code{SimpleList}, empty when no draws were kept
#' @seealso \code{\link{motive}}, \linkS4class{multimodal_model}
#' @export
#' @examples
#' data(res)
#' # Store a toy two-modality model; it has no draws
#' sbs_signatures <- signatures(res, "result", "SBS96", "res")
#' sbs_exposures <- exposures(res, "result", "SBS96", "res")
#' toy_signatures <- matrix(c(0.7, 0.1, 0.1, 0.1, 0.1, 0.2, 0.3, 0.4),
#'   nrow = 4, dimnames = list(paste0("motif", 1:4), c("Sig1", "Sig2"))
#' )
#' toy_exposures <- matrix(10, nrow = 2, ncol = ncol(sbs_exposures),
#'   dimnames = list(c("Sig1", "Sig2"), colnames(sbs_exposures))
#' )
#' res <- add_multimodal_result(res,
#'   result_name = "result", model_id = "joint_example", method = "example",
#'   signatures = list(SBS96 = sbs_signatures, TOY = toy_signatures),
#'   exposures = list(SBS96 = sbs_exposures, TOY = toy_exposures)
#' )
#' # Get the joint model, then its draws
#' joint <- get_multimodal(res, "result", "joint_example")
#' posterior_draws(joint)
setGeneric(
  name = "posterior_draws",
  def = function(x, ...) {
    standardGeneric("posterior_draws")
  }
)

#' @rdname posterior_draws
setMethod(
  f = "posterior_draws",
  signature = "multimodal_model",
  definition = function(x) {
    return(.joint_draws(x))
  }
)

# Names of the entries of 'x' for show(), or "none"
.show_names <- function(x) {
  if (length(x) == 0) "none" else paste(names(x), collapse = ", ")
}

# The number of draws of 'draws' and their chains for show(), or "none"
.show_draws <- function(draws) {
  if (length(draws) == 0 || is.null(draws$chain)) {
    return("none")
  }
  paste0(length(draws$chain), " (chains ",
         paste(unique(draws$chain), collapse = ", "), ")")
}

setMethod("show", "multimodal_model", function(object) {
  counts <- num_signatures(object)
  cat(
    "multimodal_model '", object@model_id, "' (method: ", object@method,
    ")\n",
    "Modalities: ",
    paste0(names(counts), " (", counts, ")", collapse = ", "), "\n",
    "other_parameters: ", .show_names(object@other_parameters), "\n",
    "sample_parameters: ", .show_names(object@sample_parameters), "\n",
    "credible_intervals: ", .show_names(object@credible_intervals), "\n",
    "diagnostics: ", .show_names(object@diagnostics), "\n",
    "draws: ", .show_draws(.joint_draws(object)), "\n",
    sep = ""
  )
})
