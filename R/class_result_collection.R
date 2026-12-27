# Result Collection object -------------------------------

#' The Result Collection object that contains modality, input parameters, prior
#' hyperparameters
#' @slot modality a list contains model results for different modality
#' @slot parameter a list contains input parameters
#' @slot hyperparameter a list contains prior and tuning parameters
#' @slot multimodal joint models fitted on several modalities, keyed by model
#' ID; see \linkS4class{multimodal_model}
#' @importFrom S4Vectors SimpleList
#' @exportClass result_collection
#' @export
setClass("result_collection",
  slots = c(
    modality = "SimpleList",
    parameter = "list",
    hyperparameter = "list",
    multimodal = "SimpleList"
  ),
  prototype = list(
    modality = SimpleList(),
    parameter = list(),
    hyperparameter = list(),
    multimodal = SimpleList()
  )
)

# Validity: each modality entry is a named list of result_model objects, and
# each joint model is linked to its per-modality models. The collection
# doesn't know its own name, so the messages call it "this result".
.valid_result_collection <- function(object) {
  errors <- character()
  for (modality in names(object@modality)) {
    models <- object@modality[[modality]]
    if (length(models) == 0) {
      next
    }
    if (!all(vapply(models, methods::is, logical(1), "result_model"))) {
      errors <- c(errors, paste0(
        "Every entry of modality '", modality, "' must be a result_model."
      ))
    }
    model_ids <- names(models)
    bad_ids <- is.null(model_ids) || any(model_ids == "") ||
      anyDuplicated(model_ids) > 0
    if (bad_ids) {
      errors <- c(errors, paste0(
        "The models of modality '", modality, "' must have unique names."
      ))
    }
  }
  errors <- c(errors, .multimodal_link_errors(object, "this result"))
  if (length(errors) == 0) TRUE else errors
}

setValidity("result_collection", .valid_result_collection)

# Add the multimodal slot, holding no joint models, to a collection saved
# before 2.7.38 (ADR 0006), and the draws slot to its joint models saved
# under 2.7.38 (ADR 0008). Other collections are unchanged.
.update_result_collection <- function(collection) {
  if (!methods::.hasSlot(collection, "multimodal")) {
    methods::slot(collection, "multimodal", check = FALSE) <-
      S4Vectors::SimpleList()
  }
  # Joint models saved under 2.7.38 have no 'draws' slot (ADR 0008)
  joints <- collection@multimodal
  for (id in names(joints)) {
    joint <- joints[[id]]
    if (methods::is(joint, "multimodal_model") &&
          !methods::.hasSlot(joint, "draws")) {
      methods::slot(joint, "draws", check = FALSE) <- S4Vectors::SimpleList()
      collection@multimodal[[id]] <- joint
    }
  }
  return(collection)
}

# Update the collection as above, check that it is valid and return it.
# Used by the replacement methods in place of validObject(), which fails on
# a collection without the slot.
.validate_collection <- function(collection) {
  collection <- .update_result_collection(collection)
  methods::validObject(collection)
  return(collection)
}

#' @title Retrieve a specific modality entry from a musica or result_collection
#' object
#' @description  \code{modality} list contains model results for a modality
#' @param x  A \code{\linkS4class{result_model}} or
#' \code{\linkS4class{result_collection}} object
#' @param result The name of the result_list entry.
#' @param modality The modality.
#' @param ... Other inputs
#' @rdname get_modality
#' @return A list of modality which contains result_model objects
#' @export
#' @examples
#' data(res)
#' get_modality(res, "result", "SBS96")
setGeneric(
  name = "get_modality",
  def = function(x, ...) {
    standardGeneric("get_modality")
  }
)

#' @rdname get_modality
setMethod(
  f = "get_modality",
  signature = "musica",
  definition = function(x, result, modality) {
    return(x@result_list[[result]]@modality[[modality]])
  }
)

#' @rdname get_modality
setMethod(
  f = "get_modality",
  signature = "result_collection",
  definition = function(x, modality) {
    return(x@modality[[modality]])
  }
)

#' @title Retrieve parameter from a musica or result_collection object
#' @description  The \code{parameter} contains input parameters used in the
#' model
#' @param x  A \code{\linkS4class{result_model}} or
#' \code{\linkS4class{result_collection}} object
#' @param result The name of the result_list entry.
#' @param ... Other inputs
#' @rdname parameter
#' @return a list of parameters
#' @export
#' @examples
#' data(res)
#' parameter(res, "result")
setGeneric(
  name = "parameter",
  def = function(x, ...) {
    standardGeneric("parameter")
  }
)

#' @rdname parameter
setMethod(
  f = "parameter",
  signature = "musica",
  definition = function(x, result) {
    return(x@result_list[[result]]@parameter)
  }
)

#' @rdname parameter
setMethod(
  f = "parameter",
  signature = "result_collection",
  definition = function(x) {
    return(x@parameter)
  }
)

#' @param x  A \code{\linkS4class{result_model}} or
#' \code{\linkS4class{result_collection}} object
#' @param value a list of input parameters
#' @rdname parameter
#' @export

setGeneric(
  name = "parameter<-",
  def = function(x, ..., value) {
    standardGeneric("parameter<-")
  }
)

#' @rdname parameter
setReplaceMethod(
  f = "parameter",
  signature = c("result_collection", "list"),
  definition = function(x, value) {
    x@parameter <- value
    return(x)
  }
)

#' @rdname parameter
setReplaceMethod(
  f = "parameter",
  signature = c("musica", "list"),
  definition = function(x, result, value) {
    x <- .update_musica(x)
    x@result_list[[result]]@parameter <- value
    return(x)
  }
)

#' @title Retrieve hyperparameter from a musica or result_collection object
#' @description The \code{hyperparameter} contain list of prior and tuning
#' parameters
#' @param x  A \code{\linkS4class{result_model}} or
#' \code{\linkS4class{result_collection}} object
#' @param result The name of the result_list entry.
#' @param ... Other inputs
#' @rdname hyperparameter
#' @return A list of hyperparameters
#' @export
#' @examples
#' data(res)
#' hyperparameter(res, "result")
setGeneric(
  name = "hyperparameter",
  def = function(x, ...) {
    standardGeneric("hyperparameter")
  }
)

#' @rdname hyperparameter
setMethod(
  f = "hyperparameter",
  signature = "musica",
  definition = function(x, result) {
    return(x@result_list[[result]]@hyperparameter)
  }
)

#' @rdname hyperparameter
setMethod(
  f = "hyperparameter",
  signature = "result_collection",
  definition = function(x) {
    return(x@hyperparameter)
  }
)

#' @rdname hyperparameter
#' @param x  A \code{\linkS4class{result_model}} or
#' \code{\linkS4class{result_collection}} object
#' @param value A \code{\linkS4class{list}} of hyperparameters for model
#' @export
setGeneric(
  name = "hyperparameter<-",
  def = function(x, ..., value) {
    standardGeneric("hyperparameter<-")
  }
)

#' @rdname hyperparameter
setReplaceMethod(
  f = "hyperparameter",
  signature = c("musica", "list"),
  definition = function(x, result, value) {
    x@result_list[[result]]@hyperparameter <- value
    return(.validate_musica(x))
  }
)

#' @rdname hyperparameter
setReplaceMethod(
  f = "hyperparameter",
  signature = c("result_collection", "list"),
  definition = function(x, value) {
    x@hyperparameter <- value
    return(.validate_collection(x))
  }
)


#' @title Retrieve model from a musica or result collection object
#' @description Extract the \code{\linkS4class{result_model}} object from the
#' \code{\linkS4class{musica}} or \code{\linkS4class{result_collection}} object
#' that contains the model.
#' @param x A \code{\linkS4class{musica}} or
#' \code{\linkS4class{result_collection}} object.
#' @param result The name of the result_list entry.
#' @param modality The modality.
#' @param model The name of the model.
#' @param ... Other inputs
#' @rdname get_model
#' @return A \code{\linkS4class{result_model}} object
#' @export
#' @examples
#' data(res)
#' get_model(res, "result", "SBS96", "res")
setGeneric(
  name = "get_model",
  def = function(x, ...) {
    standardGeneric("get_model")
  }
)

#' @rdname get_model
setMethod(
  f = "get_model",
  signature = "musica",
  definition = function(x, result, modality, model) {
    return(x@result_list[[result]]@modality[[modality]][[model]])
  }
)

#' @rdname get_model
setMethod(
  f = "get_model",
  signature = "result_collection",
  definition = function(x, modality, model) {
    return(x@modality[[modality]][[model]])
  }
)

# The model IDs of 'collection': a character vector for one modality, or a
# data.frame of every modality when 'modality' is NULL
.collection_model_ids <- function(collection, modality) {
  modalities <- names(collection@modality)
  if (is.null(modalities)) {
    modalities <- character(0)
  }
  if (is.null(modality)) {
    ids <- lapply(modalities, function(m) {
      found <- names(collection@modality[[m]])
      if (is.null(found)) character(0) else found
    })
    return(data.frame(
      modality = rep(modalities, lengths(ids)),
      model_id = unlist(ids, use.names = FALSE),
      stringsAsFactors = FALSE
    ))
  }
  if (!is.character(modality) || length(modality) != 1 ||
        !modality %in% modalities) {
    stop(
      "'modality' must be the name of one modality in the result. ",
      "Modalities: ",
      if (length(modalities) > 0) .head_items(modalities, end = ".") else
        "none."
    )
  }
  found <- names(collection@modality[[modality]])
  if (is.null(found)) {
    return(character(0))
  }
  return(found)
}

#' @title Retrieve the model IDs from a musica or result collection object
#' @description Lists the IDs of the models that are stored in a result
#' entry. A model ID is the name that \code{\link{get_model}} and the
#' plotting and comparison functions use to refer to a model, such as the
#' name that \code{\link{discover_signatures}} or \code{\link{motive}}
#' gave to its result.
#' @param x A \code{\linkS4class{musica}} or
#' \code{\linkS4class{result_collection}} object.
#' @param result The name of the result_list entry. Default
#' \code{"result"}.
#' @param modality The modality whose models are returned. If \code{NULL},
#' the models of every modality in the result entry are returned. Default
#' \code{NULL}.
#' @param ... Other inputs
#' @rdname model_ids
#' @return A character vector of model IDs when \code{modality} is given,
#' or a \code{data.frame} with the columns \code{modality} and
#' \code{model_id} when \code{modality} is \code{NULL}.
#' @seealso \code{\link{get_model}} to retrieve one of the models and
#' \code{\link{get_modality}} to retrieve all of them.
#' @export
#' @examples
#' data(res)
#' # The models of one modality
#' model_ids(res, "result", "SBS96")
#' # Every model in the result entry
#' model_ids(res, "result")
setGeneric(
  name = "model_ids",
  def = function(x, ...) {
    standardGeneric("model_ids")
  }
)

#' @rdname model_ids
setMethod(
  f = "model_ids",
  signature = "musica",
  definition = function(x, result = "result", modality = NULL) {
    entries <- names(x@result_list)
    if (!is.character(result) || length(result) != 1 ||
          !result %in% entries) {
      stop(
        "'result' must be the name of one result_list entry. Entries: ",
        if (length(entries) > 0) .head_items(entries, end = ".") else "none."
      )
    }
    return(.collection_model_ids(x@result_list[[result]], modality))
  }
)

#' @rdname model_ids
setMethod(
  f = "model_ids",
  signature = "result_collection",
  definition = function(x, modality = NULL) {
    return(.collection_model_ids(x, modality))
  }
)

# Create the result_list entry 'result_name' of 'musica' and its 'modality'
# when they are missing, and return 'musica'
.ensure_collection <- function(musica, result_name, modality) {
  if (is.null(musica@result_list[[result_name]])) {
    musica@result_list[[result_name]] <- methods::new("result_collection",
      modality = S4Vectors::SimpleList(),
      parameter = list(), hyperparameter = list()
    )
  }
  if (is.null(musica@result_list[[result_name]]@modality[[modality]])) {
    musica@result_list[[result_name]]@modality[[modality]] <- list()
  }
  return(musica)
}

# Stop when the model 'model_id' in 'modality' of 'collection' (which may be
# NULL) is part of a multimodal model, which can only be replaced whole.
# 'result_name' is NULL when the caller doesn't know it.
.stop_if_joint <- function(collection, result_name, modality, model_id) {
  if (is.null(collection) ||
        is.null(.joint_model_of(collection, modality, model_id))) {
    return(invisible(NULL))
  }
  stop(
    "Model '", model_id, "' in modality '", modality, "'",
    if (!is.null(result_name)) paste0(" of result '", result_name, "'"),
    " is part of the multimodal model '", model_id, "'. Replace the whole ",
    "multimodal model instead, for example with ",
    "add_multimodal_result(overwrite = TRUE)."
  )
}

# Put 'model' (a result_model) at 'model_id' in 'result_name' and 'modality'
# of 'musica', replacing any model there in place, and return 'musica'. The
# result_list entry and the modality are created when missing. A model that
# is part of a multimodal model can't be replaced on its own.
.store_model <- function(musica, result_name, modality, model_id, model) {
  .stop_if_joint(
    musica@result_list[[result_name]], result_name, modality, model_id
  )
  musica <- .ensure_collection(musica, result_name, modality)
  musica@result_list[[result_name]]@modality[[modality]][[model_id]] <- model
  return(.validate_musica(musica))
}

# Where the model ID 'model_id' is already used in result 'result_name' of
# 'musica', for a multimodal model of 'modalities': "multimodal model"
# and/or "modality <m>" for each of 'modalities' that has a model of that
# ID. Empty when it is free.
.multimodal_conflicts <- function(musica, result_name, model_id,
                                  modalities) {
  collection <- musica@result_list[[result_name]]
  if (is.null(collection)) {
    return(character())
  }
  where <- character()
  if (model_id %in% names(.collection_multimodal(collection))) {
    where <- "multimodal model"
  }
  in_modality <- vapply(modalities, function(modality) {
    model_id %in% names(collection@modality[[modality]])
  }, logical(1))
  if (any(in_modality)) {
    where <- c(where, paste("modality", modalities[in_modality]))
  }
  return(where)
}

# Stop when the model ID 'model_id' is already used (see
# .multimodal_conflicts())
.stop_on_multimodal_conflicts <- function(musica, result_name, model_id,
                                          modalities) {
  where <- .multimodal_conflicts(musica, result_name, model_id, modalities)
  if (length(where) > 0) {
    stop(
      "A model named '", model_id, "' already exists in result '",
      result_name, "' (", paste(where, collapse = ", "), "). Use another ",
      "'model_id', or 'overwrite = TRUE' to replace it."
    )
  }
  return(invisible(NULL))
}

# Put the multimodal model 'joint' and its per-modality result_models
# 'models' (a list named by modality) at its model ID in 'result_name' of
# 'musica', and return 'musica'. With 'overwrite = TRUE', a joint model of
# the same ID is removed with all its per-modality models, and plain models
# of the same ID in the new modalities are replaced. Works on a copy, so an
# error leaves the caller's object unchanged.
.store_multimodal <- function(musica, result_name, joint, models,
                              overwrite) {
  musica <- .update_musica(musica)
  methods::validObject(joint)
  id <- model_id(joint)
  modalities <- modality(joint)
  if (!identical(names(models), modalities)) {
    stop(
      "The models must be named by the modalities of the multimodal ",
      "model, in the same order: ", paste(modalities, collapse = ", "), "."
    )
  }
  is_model <- vapply(models, function(model) {
    methods::is(model, "result_model") && identical(model@model_id, id)
  }, logical(1))
  if (!all(is_model)) {
    stop("Every model must be a result_model with model_id '", id, "'.")
  }

  collection <- musica@result_list[[result_name]]
  old_joint <- NULL
  if (!is.null(collection)) {
    joints <- .collection_multimodal(collection)
    if (id %in% names(joints)) {
      old_joint <- joints[[id]]
    }
  }
  if (!overwrite) {
    .stop_on_multimodal_conflicts(musica, result_name, id, modalities)
  }

  # Remove the old joint model and its per-modality models, which may be in
  # other modalities than the new ones
  if (!is.null(old_joint)) {
    old_modalities <- if (methods::is(old_joint, "multimodal_model")) {
      old_joint@modalities
    } else {
      character(0)
    }
    for (modality in old_modalities) {
      old_models <- collection@modality[[modality]]
      old_models[[id]] <- NULL
      if (length(old_models) == 0) {
        collection@modality[[modality]] <- NULL
      } else {
        collection@modality[[modality]] <- old_models
      }
    }
    collection@multimodal[[id]] <- NULL
    musica@result_list[[result_name]] <- collection
  }

  for (modality in modalities) {
    musica <- .ensure_collection(musica, result_name, modality)
    musica@result_list[[result_name]]@modality[[modality]][[id]] <-
      models[[modality]]
  }
  musica@result_list[[result_name]]@multimodal[[id]] <- joint
  return(.validate_musica(musica))
}
