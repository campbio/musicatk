library(musicatk)

# A valid multimodal_model built directly; arguments replace its parts
.base_joint <- function(...) {
  args <- list(
    model_id = "joint", method = "toy", modalities = c("A", "B"),
    signature_map = data.frame(
      label = c("L1", "L2", "L3"), modality = c("A", "A", "B"),
      signature = c("S1", "S2", "S1"), stringsAsFactors = FALSE
    ),
    other_parameters = S4Vectors::SimpleList(
      mu = c(L1 = 1, L2 = 2, L3 = 3)
    ),
    sample_parameters = S4Vectors::SimpleList(activity = matrix(1,
      nrow = 3, ncol = 2, dimnames = list(c("L1", "L2", "L3"), c("s1", "s2"))
    )),
    # SimpleList() takes a single list argument as its entries
    credible_intervals = S4Vectors::SimpleList(list(mu = list(
      lower = c(L1 = 0, L2 = 1, L3 = 2), upper = c(L1 = 2, L2 = 3, L3 = 4),
      probs = c(0.025, 0.975)
    ))),
    diagnostics = S4Vectors::SimpleList(list(
      per_chain = data.frame(chain = 1)
    )),
    fit_settings = list(engine = "stan")
  )
  changes <- list(...)
  args[names(changes)] <- changes
  do.call(methods::new, c(list("multimodal_model"), args))
}

# The message of the error from 'expr', or "" when there is none
.error_message <- function(expr) {
  tryCatch({
    expr
    ""
  }, error = conditionMessage)
}

test_that("a MOTIVE-like model is stored and read back", {
  data(musica)
  m <- .toy_motive(musica)
  x <- get_multimodal(m, "result", "motive_toy")
  expect_s4_class(x, "multimodal_model")
  expect_identical(model_id(x), "motive_toy")
  expect_identical(modality(x), c("SBS96", "TOYA"))
  expect_identical(num_signatures(x), c(SBS96 = 3L, TOYA = 2L))

  correlation <- other_parameters(x, "correlation")
  expect_identical(dim(correlation), c(5L, 5L))
  expect_identical(correlation["SBS96:Signature1", "TOYA:Signature1"], 0.6)
  expect_identical(names(other_parameters(x)), c("correlation", "mu", "sigma"))
  expect_identical(
    credible_intervals(x, "correlation")$probs, c(0.025, 0.975)
  )
  expect_identical(diagnostics(x)$per_chain$mean_lp, c(-100, -101))
  expect_identical(fit_settings(x)$engine, "stan")

  map <- signature_map(x)
  expect_identical(nrow(map), 5L)
  expect_true("TOYA:Signature2" %in% map$label)
  expect_identical(
    map$signature[map$label == "TOYA:Signature2"], "Signature2"
  )

  toya <- get_model(m, "result", "TOYA", "motive_toy")
  expect_s4_class(toya, "result_model")
  expect_identical(colnames(signatures(toya)), c("Signature1", "Signature2"))
  expect_identical(rownames(signatures(toya)), paste0("a", 1:5))
  expect_identical(colnames(exposures(toya)), sample_names(m))

  # Also from the result_collection
  collection <- get_result_list_entry(m, "result")
  expect_identical(get_multimodal(collection, "motive_toy"), x)
})

test_that("a MOTET-like model has per-sample parameters in sample order", {
  data(musica)
  m <- .toy_motet(musica)
  x <- get_multimodal(m, "result", "motet_toy")
  expect_identical(num_signatures(x), c(SBS96 = 3L, TOYA = 3L, TOYB = 2L))
  activity <- sample_parameters(x, "activity")
  expect_identical(colnames(activity), sample_names(m))
  expect_identical(rownames(activity), c("MP1", "MP2", "MP3"))
  expect_identical(colnames(sample_parameters(x, "coverage")), sample_names(m))
  interval <- credible_intervals(x, "activity")
  expect_identical(colnames(interval$lower), sample_names(m))
  expect_equal(interval$lower, activity * 0.8)
  expect_identical(names(sample_parameters(x)), c("activity", "coverage"))
  expect_false("MP3" %in% signature_map(x)$signature[
    signature_map(x)$modality == "TOYB"
  ])
  expect_identical(
    colnames(signatures(m, "result", "TOYB", "motet_toy")), c("MP1", "MP2")
  )
})

test_that("unknown parameter, model and result names stop", {
  data(musica)
  m <- .toy_motive(musica)
  x <- get_multimodal(m, "result", "motive_toy")
  expect_error(other_parameters(x, "nope"), regexp = "is not in")
  expect_error(other_parameters(x, "nope"), regexp = "correlation, mu, sigma")
  expect_error(sample_parameters(x, "nope"), regexp = "is not in")
  expect_error(sample_parameters(x, "nope"), regexp = "Available: none")
  expect_error(credible_intervals(x, "mu"), regexp = "is not in")
  expect_error(get_multimodal(m, "result", "nope"), regexp = "was not found")
  expect_error(
    get_multimodal(m, "result", "nope"), regexp = "in this result: motive_toy"
  )
  expect_error(get_multimodal(m, "nope", "motive_toy"), regexp = "result list")
})

test_that("plots work on one modality of a multimodal model", {
  data(musica)
  m <- .toy_motive(musica)
  p <- plot_signatures(m, "motive_toy", modality = "SBS96")
  expect_s3_class(p, "ggplot")
  p <- plot_exposures(m, "motive_toy", modality = "SBS96")
  expect_s3_class(p, "ggplot")
})

test_that("multimodal_model validity checks each rule", {
  expect_true(methods::validObject(.base_joint()))
  # V1, V2, V3
  expect_error(.base_joint(model_id = c("a", "b")),
    regexp = "'model_id' must be a single non-empty string"
  )
  expect_error(.base_joint(model_id = NA_character_),
    regexp = "'model_id' must be a single non-empty string"
  )
  expect_error(.base_joint(method = ""),
    regexp = "'method' must be a single non-empty string"
  )
  expect_error(.base_joint(modalities = c("A", "A")),
    regexp = "'modalities' must be one or more unique, non-empty strings"
  )
  expect_error(.base_joint(modalities = character(0)),
    regexp = "'modalities' must be one or more unique, non-empty strings"
  )
  # V4 to V8
  base_map <- data.frame(
    label = c("L1", "L2", "L3"), modality = c("A", "A", "B"),
    signature = c("S1", "S2", "S1"), stringsAsFactors = FALSE
  )
  expect_error(.base_joint(signature_map = base_map[, 1:2]),
    regexp = "'signature_map' must have the character columns"
  )
  na_map <- base_map
  na_map$signature[2] <- NA
  expect_error(.base_joint(signature_map = na_map),
    regexp = "'signature_map' must have the character columns"
  )
  extra_map <- rbind(base_map, data.frame(
    label = "L4", modality = "C", signature = "S1"
  ))
  expect_error(.base_joint(signature_map = extra_map),
    regexp = "has modalities that are not in 'modalities': C\\."
  )
  expect_error(.base_joint(modalities = c("A", "B", "C")),
    regexp = "needs at least one row in 'signature_map'; none for: C\\."
  )
  dup_signature <- base_map
  dup_signature$signature[2] <- "S1"
  expect_error(.base_joint(signature_map = dup_signature),
    regexp = "lists a signature more than once in a modality: A/S1"
  )
  dup_label <- base_map
  dup_label$label[2] <- "L1"
  expect_error(.base_joint(signature_map = dup_label),
    regexp = "lists a label more than once in a modality: L1/A"
  )
  # V9 to V13
  expect_error(.base_joint(other_parameters = S4Vectors::SimpleList(1, 2)),
    regexp = "Every entry of 'other_parameters' must have a unique"
  )
  activity <- matrix(1, nrow = 3, ncol = 2,
    dimnames = list(c("L1", "L2", "L3"), c("s1", "s2"))
  )
  expect_error(
    .base_joint(sample_parameters = S4Vectors::SimpleList(
      activity = activity, activity = activity
    )),
    regexp = "Every entry of 'sample_parameters' must have a unique"
  )
  expect_error(
    .base_joint(other_parameters = S4Vectors::SimpleList(activity = 1)),
    regexp = "in both 'other_parameters' and 'sample_parameters': activity\\."
  )
  expect_error(
    .base_joint(sample_parameters = S4Vectors::SimpleList(activity = 1:2)),
    regexp = "must be a matrix with unique sample names as column names"
  )
  duplicated_samples <- activity
  colnames(duplicated_samples) <- c("s1", "s1")
  expect_error(
    .base_joint(sample_parameters = S4Vectors::SimpleList(
      activity = duplicated_samples
    )),
    regexp = "must be a matrix with unique sample names as column names"
  )
  expect_error(
    .base_joint(sample_parameters = S4Vectors::SimpleList(
      activity = activity, coverage = activity[, 2:1]
    )),
    regexp = "must have the same column names in the same order"
  )
  # V14, V15
  interval <- list(lower = 1:2, upper = 3:4, probs = c(0.1, 0.9))
  expect_error(
    .base_joint(credible_intervals = S4Vectors::SimpleList(list(
      nope = interval
    ))),
    regexp = "has entries for parameters that don't exist: nope\\."
  )
  bad_probs <- list(
    lower = c(L1 = 0, L2 = 1, L3 = 2), upper = c(L1 = 2, L2 = 3, L3 = 4),
    probs = c(0.975, 0.025)
  )
  expect_error(
    .base_joint(credible_intervals = S4Vectors::SimpleList(list(
      mu = bad_probs
    ))),
    regexp = "Credible interval 'mu' must be a list"
  )
  bad_shape <- list(lower = activity[, 1], upper = activity, probs = c(0, 1))
  expect_error(
    .base_joint(credible_intervals = S4Vectors::SimpleList(list(
      activity = bad_shape
    ))),
    regexp = "Credible interval 'activity' must be a list"
  )
  # V16, V17
  expect_error(
    .base_joint(diagnostics = S4Vectors::SimpleList(list(
      data.frame(chain = 1)
    ))),
    regexp = "Every entry of 'diagnostics' must be named"
  )
  expect_error(.base_joint(fit_settings = list("stan")),
    regexp = "Every entry of 'fit_settings' must be named"
  )
  # Empty lists are fine
  expect_true(methods::validObject(.base_joint(
    other_parameters = S4Vectors::SimpleList(),
    credible_intervals = S4Vectors::SimpleList(),
    diagnostics = S4Vectors::SimpleList(), fit_settings = list()
  )))
})

test_that("a joint model must match its per-modality models", {
  data(musica)
  m <- .toy_motive(musica)
  collection <- get_result_list_entry(m, "result")
  # Moving or renaming the TOYA model would leave the joint model without
  # it (L3, tested below with a collection built whole)
  expect_error(
    modality(collection, "TOYA", "motive_toy") <- "TOYC",
    regexp = "Model 'motive_toy' in modality 'TOYA' is part of the multimodal"
  )
  expect_error(
    model_id(collection, "TOYA", "motive_toy") <- "other",
    regexp = "Model 'motive_toy' in modality 'TOYA' is part of the multimodal"
  )
  # L4: a map signature missing from the model
  toya_signatures <- signatures(collection, "TOYA", "motive_toy")
  broken <- collection
  signatures(broken, "TOYA", "motive_toy") <-
    toya_signatures[, 1, drop = FALSE]
  expect_error(methods::validObject(broken),
    regexp = "missing from the model: Signature2; not in the map: none"
  )
  # L4: a model signature missing from the map
  broken <- collection
  signatures(broken, "TOYA", "motive_toy") <-
    cbind(toya_signatures, Signature3 = 0)
  expect_error(methods::validObject(broken),
    regexp = "missing from the model: none; not in the map: Signature3"
  )
  # L5: exposures in a different sample order
  toya_exposures <- exposures(collection, "TOYA", "motive_toy")
  broken <- collection
  exposures(broken, "TOYA", "motive_toy") <- toya_exposures[, 12:1]
  expect_error(methods::validObject(broken),
    regexp = "must have the same samples in the same order"
  )
  # The musica object's validity runs the same checks
  broken_musica <- m
  signatures(broken_musica, "result", "TOYA", "motive_toy") <-
    toya_signatures[, 1, drop = FALSE]
  expect_error(methods::validObject(broken_musica),
    regexp = paste0(
      "'motive_toy' \\(result 'result'\\): ",
      "the signatures of modality 'TOYA'"
    )
  )

  # L6: per-sample parameters whose samples differ from the exposures
  m <- .toy_motet(musica)
  collection <- get_result_list_entry(m, "result")
  for (modality in c("SBS96", "TOYA", "TOYB")) {
    model_exposures <- exposures(collection, modality, "motet_toy")
    exposures(collection, modality, "motet_toy") <-
      model_exposures[, -1, drop = FALSE]
  }
  expect_error(methods::validObject(collection),
    regexp = "the columns of 'sample_parameters' must be the samples"
  )
})

test_that("multimodal models are replaced only with overwrite = TRUE", {
  data(musica)
  m <- .toy_motive(musica)
  expect_error(.toy_motive(m), regexp = "already exists")
  expect_error(.toy_motive(m),
    regexp = "\\(multimodal model, modality SBS96, modality TOYA\\)"
  )
  m2 <- .toy_motive(m, overwrite = TRUE)
  expect_identical(
    get_multimodal(m2, "result", "motive_toy"),
    get_multimodal(m, "result", "motive_toy")
  )

  # A MOTET-like model replaces the MOTIVE-like one of the same ID
  m3 <- .toy_motet(m, model_id = "motive_toy", overwrite = TRUE)
  x <- get_multimodal(m3, "result", "motive_toy")
  expect_identical(modality(x), c("SBS96", "TOYA", "TOYB"))
  expect_identical(
    colnames(signatures(m3, "result", "TOYA", "motive_toy")),
    c("MP1", "MP2", "MP3")
  )
  expect_true(methods::validObject(m3))

  # A MOTET-like model whose modalities differ: the old TOYA model is removed
  m4 <- .toy_motive(musica)
  m4 <- add_multimodal_result(m4, "result", "motive_toy",
    method = "other",
    signatures = list(
      SBS96 = signatures(m4, "result", "SBS96", "motive_toy"),
      TOYB = signatures(m4, "result", "TOYA", "motive_toy")
    ),
    exposures = list(
      SBS96 = exposures(m4, "result", "SBS96", "motive_toy"),
      TOYB = exposures(m4, "result", "TOYA", "motive_toy")
    ),
    overwrite = TRUE
  )
  expect_identical(modality(get_multimodal(m4, "result", "motive_toy")),
    c("SBS96", "TOYB")
  )
  # TOYA held only the old model, so it is removed
  expect_null(get_modality(m4, "result", "TOYA"))
  expect_true(methods::validObject(m4))

  # A plain model of the same ID is replaced
  data(res)
  plain <- add_result(
    signatures(res, "result", "SBS96", "res"),
    exposures(res, "result", "SBS96", "res"),
    musica = musica, result_name = "result", modality = "SBS96",
    model_id = "motive_toy", make_copy = TRUE
  )
  expect_error(.toy_motive(plain), regexp = "\\(modality SBS96\\)")
  replaced <- .toy_motive(plain, overwrite = TRUE)
  expect_identical(
    num_signatures(get_multimodal(replaced, "result", "motive_toy")),
    c(SBS96 = 3L, TOYA = 2L)
  )
  expect_identical(
    ncol(signatures(replaced, "result", "SBS96", "motive_toy")), 3L
  )
})

test_that("one modality of a multimodal model can't be replaced alone", {
  data(musica)
  data(res)
  m <- .toy_motive(musica)
  expect_error(
    add_result(
      signatures(res, "result", "SBS96", "res"),
      exposures(res, "result", "SBS96", "res"),
      musica = m, result_name = "result", modality = "SBS96",
      model_id = "motive_toy", overwrite = TRUE, make_copy = TRUE
    ),
    regexp = "part of the multimodal model 'motive_toy'"
  )
  expect_error(model_id(m, "result", "TOYA", "motive_toy") <- "x",
    regexp = "part of the multimodal model 'motive_toy'"
  )
  # Checked before any fitting
  expect_error(
    discover_signatures(m, "SBS96", num_signatures = 2,
      model_id = "motive_toy", overwrite = TRUE
    ),
    regexp = "of result 'result' is part of the multimodal model"
  )
  # Other models in the same modality are unaffected
  m <- add_result(
    signatures(res, "result", "SBS96", "res"),
    exposures(res, "result", "SBS96", "res"),
    musica = m, result_name = "result", modality = "SBS96",
    model_id = "plain", make_copy = TRUE
  )
  expect_true("plain" %in% names(get_modality(m, "result", "SBS96")))
})

test_that("subsetting samples subsets per-sample parameters", {
  data(musica)
  m <- .toy_motet(musica)
  samp_annot(m, "group") <- rep(c("a", "b"), 6)
  kept <- sample_names(m)[samp_annot(m)$group == "a"]
  sub <- subset_musica_by_annotation(m, "group", "a")
  expect_true(methods::validObject(sub))
  x <- get_multimodal(sub, "result", "motet_toy")
  full <- get_multimodal(m, "result", "motet_toy")
  expect_identical(
    sample_parameters(x, "activity"),
    sample_parameters(full, "activity")[, kept, drop = FALSE]
  )
  expect_identical(colnames(sample_parameters(x, "coverage")), kept)
  expect_identical(colnames(credible_intervals(x, "activity")$lower), kept)
  expect_identical(colnames(credible_intervals(x, "activity")$upper), kept)
  for (modality in c("SBS96", "TOYA", "TOYB")) {
    expect_identical(
      colnames(exposures(sub, "result", modality, "motet_toy")), kept
    )
  }

  sub <- subset_musica_by_counts(m, "SBS96", 300)
  counts <- colSums(tables(m)$SBS96@count_table)
  kept <- sample_names(m)[counts >= 300]
  expect_lt(length(kept), 12)
  expect_true(methods::validObject(sub))
  x <- get_multimodal(sub, "result", "motet_toy")
  expect_identical(colnames(sample_parameters(x, "activity")), kept)
  expect_identical(colnames(sample_parameters(x, "coverage")), kept)
  expect_identical(colnames(credible_intervals(x, "activity")$upper), kept)
  for (modality in c("SBS96", "TOYA", "TOYB")) {
    expect_identical(
      colnames(exposures(sub, "result", modality, "motet_toy")), kept
    )
  }

  # An exposures interval of a result_model is subset too
  data(res)
  res_exposures <- exposures(res, "result", "SBS96", "res")
  credible_intervals(res, "result", "SBS96", "res") <-
    S4Vectors::SimpleList(list(exposures = list(
      lower = res_exposures * 0.5, upper = res_exposures * 2,
      probs = c(0.025, 0.975)
    )))
  sub <- subset_musica_by_counts(res, "SBS96", 300)
  interval <- credible_intervals(sub, "result", "SBS96", "res")$exposures
  expect_identical(colnames(interval$lower), sample_names(sub))
  expect_identical(colnames(interval$upper), sample_names(sub))
  expect_lt(length(sample_names(sub)), 12)
})

test_that("name_signatures() keeps the signature map in step", {
  data(musica)
  m <- .toy_motive(musica)
  m <- name_signatures(m, "motive_toy", c("Clock", "APOBEC"),
    modality = "TOYA"
  )
  map <- signature_map(get_multimodal(m, "result", "motive_toy"))
  expect_identical(map$signature[map$modality == "TOYA"], c("Clock", "APOBEC"))
  expect_identical(
    map$label[map$modality == "TOYA"], c("TOYA:Signature1", "TOYA:Signature2")
  )
  expect_identical(
    colnames(signatures(m, "result", "TOYA", "motive_toy")),
    c("Clock", "APOBEC")
  )
  expect_true(methods::validObject(m))

  m <- .toy_motet(musica)
  m <- name_signatures(m, "motet_toy", c("SBS1", "SBS5", "SBS40"))
  map <- signature_map(get_multimodal(m, "result", "motet_toy"))
  expect_identical(
    map$signature[map$modality == "SBS96"], c("SBS1", "SBS5", "SBS40")
  )
  expect_identical(
    map$signature[map$modality == "TOYA"], c("MP1", "MP2", "MP3")
  )
  expect_identical(map$label[map$modality == "SBS96"], c("MP1", "MP2", "MP3"))
  expect_true(methods::validObject(m))
})

test_that("objects saved before the multimodal slot still work", {
  data(musica)
  data(res)
  old <- res
  results <- result_list(old)
  collection <- results[["result"]]
  attr(collection, "multimodal") <- NULL
  expect_false(methods::.hasSlot(collection, "multimodal"))
  results[["result"]] <- collection
  # Set the slot directly: result_list<- would update the object
  old@result_list <- results
  expect_false(methods::.hasSlot(old@result_list[["result"]], "multimodal"))
  # The getters give updated collections, which print
  expect_true(methods::.hasSlot(result_list(old)[["result"]], "multimodal"))
  entry <- get_result_list_entry(old, "result")
  expect_true(methods::.hasSlot(entry, "multimodal"))
  expect_output(print(entry), "multimodal")

  expect_error(get_multimodal(collection, "motive_toy"),
    regexp = "was not found"
  )
  expect_error(get_multimodal(old, "result", "motive_toy"),
    regexp = "was not found"
  )
  expect_true(methods::validObject(old))
  updated <- S4Vectors::updateObject(old)
  expect_true(methods::.hasSlot(result_list(updated)[["result"]], "multimodal"))
  m <- .toy_motive(old)
  expect_s4_class(get_multimodal(m, "result", "motive_toy"), "multimodal_model")
  expect_true(methods::validObject(m))
  expect_true(methods::.hasSlot(result_list(m)[["result"]], "multimodal"))
})

test_that("show() prints a summary", {
  data(musica)
  x <- get_multimodal(.toy_motive(musica), "result", "motive_toy")
  expect_output(show(x), "multimodal_model 'motive_toy' \\(method: motive\\)")
  expect_output(show(x), "Modalities: SBS96 \\(3\\), TOYA \\(2\\)")
  expect_output(show(x), "other_parameters: correlation, mu, sigma")
  expect_output(show(x), "sample_parameters: none")
  expect_output(show(x), "credible_intervals: correlation")
  expect_output(show(x), "diagnostics: per_chain")
})

test_that("add_multimodal_result() checks its inputs", {
  data(musica)
  data(res)
  samples <- sample_names(musica)
  sbs_signatures <- signatures(res, "result", "SBS96", "res")
  sbs_exposures <- exposures(res, "result", "SBS96", "res")
  toy_signatures <- matrix(0.5, nrow = 2, ncol = 2,
    dimnames = list(c("m1", "m2"), c("Sig1", "Sig2"))
  )
  toy_exposures <- matrix(10, nrow = 2, ncol = length(samples),
    dimnames = list(c("Sig1", "Sig2"), samples)
  )
  add <- function(...) {
    args <- list(
      musica = musica, result_name = "result", model_id = "joint",
      method = "toy",
      signatures = list(SBS96 = sbs_signatures, TOY = toy_signatures),
      exposures = list(SBS96 = sbs_exposures, TOY = toy_exposures)
    )
    changes <- list(...)
    args[names(changes)] <- changes
    do.call(add_multimodal_result, args)
  }
  expect_s4_class(add(), "musica")
  # Plain lists of parameters work like SimpleLists
  per_chain <- data.frame(chain = 1:2)
  m <- add(diagnostics = list(per_chain = per_chain))
  expect_identical(
    diagnostics(get_multimodal(m, "result", "joint"))$per_chain, per_chain
  )
  # Data frames work like matrices
  expect_s4_class(
    add(signatures = list(
      SBS96 = as.data.frame(sbs_signatures), TOY = toy_signatures
    )),
    "musica"
  )

  # Step 1
  expect_error(add(musica = list()),
    regexp = "'musica' must be a musica object"
  )
  expect_error(add(result_name = c("a", "b")),
    regexp = "'result_name' must be a single non-empty string"
  )
  expect_error(add(model_id = ""),
    regexp = "'model_id' must be a single non-empty string"
  )
  expect_error(add(method = NA_character_),
    regexp = "'method' must be a single non-empty string"
  )
  expect_error(add(overwrite = NA),
    regexp = "'overwrite' must be TRUE or FALSE"
  )

  # Step 2
  expect_error(
    add(exposures = list(TOY = toy_exposures, SBS96 = sbs_exposures)),
    regexp = "must be lists named by modality, with the same names"
  )
  expect_error(add(signatures = list(sbs_signatures, toy_signatures)),
    regexp = "must be lists named by modality, with the same names"
  )
  expect_error(add(signatures = sbs_signatures),
    regexp = "must be lists named by modality, with the same names"
  )

  # Step 3
  unnamed <- toy_signatures
  colnames(unnamed) <- NULL
  unnamed_exposures <- toy_exposures
  rownames(unnamed_exposures) <- NULL
  expect_error(
    add(
      signatures = list(SBS96 = sbs_signatures, TOY = unnamed),
      exposures = list(SBS96 = sbs_exposures, TOY = unnamed_exposures)
    ),
    regexp = "The signatures of modality 'TOY' must have signature names"
  )
  expect_error(
    add(exposures = list(
      SBS96 = sbs_exposures, TOY = toy_exposures[2:1, ]
    )),
    regexp = "exposures of modality 'TOY' must have the signature names"
  )
  wrong_samples <- toy_exposures
  colnames(wrong_samples)[1] <- "nobody"
  expect_error(
    add(exposures = list(SBS96 = sbs_exposures, TOY = wrong_samples)),
    regexp = "modality 'TOY' have columns that are not samples: nobody\\."
  )
  expect_error(
    add(exposures = list(
      SBS96 = sbs_exposures, TOY = toy_exposures[, -1]
    )),
    regexp = "The exposures of every modality must have the same samples"
  )
  # Columns are put in sample order
  m <- add(exposures = list(
    SBS96 = sbs_exposures, TOY = toy_exposures[, rev(samples)]
  ))
  expect_identical(colnames(exposures(m, "result", "TOY", "joint")), samples)

  repeated <- cbind(toy_exposures, toy_exposures[, 1, drop = FALSE])
  expect_error(
    add(
      exposures = list(
        SBS96 = cbind(sbs_exposures, sbs_exposures[, 1, drop = FALSE]),
        TOY = repeated
      )
    ),
    regexp = "modality 'SBS96' have repeated columns: TCGA"
  )

  # Step 4
  repeated_coverage <- matrix(1, nrow = 1, ncol = 2,
    dimnames = list("coverage", samples[c(1, 1)])
  )
  expect_error(
    add(sample_parameters = list(coverage = repeated_coverage)),
    regexp = "'sample_parameters' entry 'coverage' has repeated columns"
  )
  activity <- matrix(1, nrow = 1, ncol = 2,
    dimnames = list("activity", c("nobody", samples[1]))
  )
  expect_error(
    add(sample_parameters = S4Vectors::SimpleList(activity = activity)),
    regexp = paste0(
      "'sample_parameters' entry 'activity' has columns that are not ",
      "samples: nobody\\."
    )
  )

  # Step 5
  expect_error(add(signature_map = list(label = "a")),
    regexp = "'signature_map' must be a data.frame"
  )
  # A given map is checked by the class
  bad_map <- data.frame(
    label = c("x", "y", "z"), modality = c("SBS96", "TOY", "TOY"),
    signature = c("Signature1", "Sig1", "Sig2")
  )
  expect_error(add(signature_map = bad_map),
    regexp = "the signatures of modality 'SBS96' don't match"
  )
})

test_that("validity skips follow-on rules and shortens long lists", {
  base_map <- data.frame(
    label = c("L1", "L2", "L3"), modality = c("A", "A", "B"),
    signature = c("S1", "S2", "S1"), stringsAsFactors = FALSE
  )
  # V5 to V8 are skipped when V4 fails
  bad_map <- base_map
  bad_map$modality[3] <- ""
  message <- .error_message(.base_joint(
    signature_map = bad_map, modalities = c("A", "B", "C")
  ))
  expect_match(message, "must have the character columns")
  expect_no_match(message, "needs at least one row")
  # V13 is skipped when V12 fails
  message <- .error_message(.base_joint(
    sample_parameters = S4Vectors::SimpleList(a = 1:2, b = 1:3)
  ))
  expect_match(message, "must be a matrix with unique sample names")
  expect_no_match(message, "same column names in the same order")
  # At most five items are listed
  expect_error(.base_joint(modalities = c("A", "B", paste0("M", 1:6))),
    regexp = "none for: M1, M2, M3, M4, M5, \\.\\.\\.$"
  )
  # Intervals must have the parameter's names
  unnamed <- list(lower = c(0, 1, 2), upper = c(2, 3, 4), probs = c(0, 1))
  expect_error(
    .base_joint(credible_intervals = S4Vectors::SimpleList(list(
      mu = unnamed
    ))),
    regexp = "Credible interval 'mu' must be a list"
  )
})

test_that("link checks cover the joint models' names and validity", {
  data(musica)
  m <- .toy_motive(musica)
  joint <- get_multimodal(m, "result", "motive_toy")
  modalities <- S4Vectors::SimpleList(
    SBS96 = get_modality(m, "result", "SBS96"),
    TOYA = get_modality(m, "result", "TOYA")
  )
  # L1
  expect_error(
    methods::new("result_collection",
      multimodal = S4Vectors::SimpleList(x = 1)
    ),
    regexp = "Multimodal model 'x' \\(result 'this result'\\): must be a"
  )
  # L2
  expect_error(
    methods::new("result_collection",
      modality = modalities,
      multimodal = S4Vectors::SimpleList(other = joint)
    ),
    regexp = "its model_id is 'motive_toy', not its name"
  )
  # Entries without names
  expect_error(
    methods::new("result_collection",
      modality = modalities, multimodal = S4Vectors::SimpleList(joint)
    ),
    regexp = "must have unique, non-empty names"
  )
  # L4 to L6 are skipped when L3 fails
  message <- .error_message(methods::new("result_collection",
    modality = modalities[1],
    multimodal = S4Vectors::SimpleList(motive_toy = joint)
  ))
  expect_match(message, "has no model in modality 'TOYA'")
  expect_no_match(message, "signatures of modality")
  # A valid collection
  collection <- methods::new("result_collection",
    modality = modalities,
    multimodal = S4Vectors::SimpleList(motive_toy = joint)
  )
  expect_true(methods::validObject(collection))
  expect_error(get_multimodal(get_result_list_entry(
    .toy_motive(musica, model_id = "other"), "result"
  ), "nope"), regexp = "in this result: other\\.")
  data(res)
  expect_error(get_multimodal(res, "result", "nope"),
    regexp = "in this result: none\\."
  )
})

test_that(".store_multimodal() checks its models", {
  data(musica)
  m <- .toy_motive(musica)
  joint <- get_multimodal(m, "result", "motive_toy")
  models <- list(
    SBS96 = get_model(m, "result", "SBS96", "motive_toy"),
    TOYA = get_model(m, "result", "TOYA", "motive_toy")
  )
  expect_error(
    musicatk:::.store_multimodal(musica, "result", joint, rev(models), FALSE),
    regexp = "must be named by the modalities .* same order: SBS96, TOYA\\."
  )
  wrong_id <- models
  model_id(wrong_id$TOYA) <- "other"
  expect_error(
    musicatk:::.store_multimodal(musica, "result", joint, wrong_id, FALSE),
    regexp = "Every model must be a result_model with model_id 'motive_toy'"
  )
  stored <- musicatk:::.store_multimodal(musica, "result", joint, models,
    FALSE
  )
  expect_identical(get_multimodal(stored, "result", "motive_toy"), joint)
})

test_that("subsetting to samples the joint model lacks keeps it valid", {
  data(musica)
  data(res)
  samples <- sample_names(musica)
  sbs_signatures <- signatures(res, "result", "SBS96", "res")
  toy_signatures <- matrix(0.5, nrow = 2, ncol = 2,
    dimnames = list(c("m1", "m2"), c("Sig1", "Sig2"))
  )
  first <- samples[1:3]
  m <- add_multimodal_result(musica, "result", "joint",
    method = "toy",
    signatures = list(SBS96 = sbs_signatures, TOY = toy_signatures),
    exposures = list(
      SBS96 = exposures(res, "result", "SBS96", "res")[, first],
      TOY = matrix(1, nrow = 2, ncol = 3, dimnames = list(
        c("Sig1", "Sig2"), first
      ))
    ),
    sample_parameters = list(coverage = matrix(1, nrow = 1, ncol = 3,
      dimnames = list("coverage", first)
    ))
  )
  samp_annot(m, "group") <- rep(c("a", "b"), c(3, 9))
  sub <- subset_musica_by_annotation(m, "group", "b")
  expect_true(methods::validObject(sub))
  x <- get_multimodal(sub, "result", "joint")
  expect_identical(ncol(sample_parameters(x, "coverage")), 0L)
})

test_that("invalid joint models are caught after renaming", {
  data(musica)
  m <- .toy_motive(musica)
  expect_error(
    name_signatures(m, "motive_toy", c("X", "X"), modality = "TOYA"),
    regexp = "lists a signature more than once in a modality: TOYA/X"
  )
  # A factor gives the same names as text. name_signatures() also changes
  # its argument in place (#205), so use a copy.
  renamed <- m
  renamed <- name_signatures(renamed, "motive_toy", factor(c("Y", "X")),
    modality = "TOYA"
  )
  map <- signature_map(get_multimodal(renamed, "result", "motive_toy"))
  expect_identical(map$signature[map$modality == "TOYA"], c("Y", "X"))
  # The caller's object is unchanged
  expect_identical(
    colnames(signatures(m, "result", "TOYA", "motive_toy")),
    c("Signature1", "Signature2")
  )
})

test_that("old collections work with the collection setters", {
  data(res)
  collection <- result_list(res)[["result"]]
  attr(collection, "multimodal") <- NULL
  model_id(collection, "SBS96", "res") <- "res2"
  expect_identical(names(get_modality(collection, "SBS96")), "res2")
  expect_true(methods::.hasSlot(collection, "multimodal"))

  collection <- result_list(res)[["result"]]
  attr(collection, "multimodal") <- NULL
  hyperparameter(collection) <- list(alpha = 1)
  expect_identical(hyperparameter(collection), list(alpha = 1))

  # name_signatures() on an old musica object
  old <- res
  results <- result_list(old)
  results[["result"]] <- collection
  # Set the slot directly: result_list<- would update the object
  old@result_list <- results
  new_names <- paste0("Sig", seq_len(num_signatures(old, "result", "SBS96",
                                                    "res")))
  old <- name_signatures(old, "res", new_names)
  expect_identical(
    colnames(signatures(old, "result", "SBS96", "res")), new_names
  )
})

# Posterior draws (ADR 0008) ------------------------------------------------

# 'n' draws for the stored joint model 'model_id': copies of its stored
# signatures, exposures, 'mu' (MOTIVE) and 'activity' (MOTET)
.toy_draws <- function(musica, model_id, n = 3) {
  joint <- get_multimodal(musica, "result", model_id)
  repeat_draws <- function(x) {
    if (is.null(dim(x))) {
      return(array(rep(x, each = n), c(n, length(x)), list(NULL, names(x))))
    }
    array(rep(x, each = n), c(n, dim(x)), c(list(NULL), dimnames(x)))
  }
  modality_draws <- lapply(modality(joint), function(m) {
    S4Vectors::SimpleList(list(
      signatures = repeat_draws(signatures(musica, "result", m, model_id)),
      exposures = repeat_draws(exposures(musica, "result", m, model_id))
    ))
  })
  names(modality_draws) <- modality(joint)
  joint_draws <- list()
  if ("mu" %in% names(other_parameters(joint))) {
    joint_draws$mu <- repeat_draws(other_parameters(joint, "mu"))
  }
  if ("activity" %in% names(sample_parameters(joint))) {
    joint_draws$activity <- repeat_draws(sample_parameters(joint, "activity"))
  }
  S4Vectors::SimpleList(list(
    chain = rep(1L, n), joint = S4Vectors::SimpleList(joint_draws),
    modality = S4Vectors::SimpleList(modality_draws)
  ))
}

test_that("a joint model can keep posterior draws", {
  data(musica)
  draws <- .toy_draws(.toy_motive(musica), "motive_toy")
  m <- .toy_motive(musica, draws = draws)
  joint <- get_multimodal(m, "result", "motive_toy")
  expect_equal(posterior_draws(joint), draws)
  expect_output(show(joint), "draws: 3 \\(chains 1\\)")
  expect_output(
    show(get_multimodal(.toy_motive(musica), "result", "motive_toy")),
    "draws: none"
  )
  expect_length(
    posterior_draws(get_multimodal(.toy_motive(musica), "result",
                                   "motive_toy")),
    0
  )

  # Draws given with samples in another order are put in sample order
  shuffled <- draws
  toya <- shuffled$modality$TOYA
  toya$exposures <- toya$exposures[, , rev(sample_names(musica)),
                                   drop = FALSE]
  shuffled$modality$TOYA <- toya
  m <- .toy_motive(musica, draws = shuffled)
  stored <- posterior_draws(get_multimodal(m, "result", "motive_toy"))
  expect_identical(dimnames(stored$modality$TOYA$exposures)[[3]],
                   sample_names(musica))

  unknown <- draws
  toya <- unknown$modality$TOYA
  dimnames(toya$exposures)[[3]][1] <- "nope"
  unknown$modality$TOYA <- toya
  expect_error(.toy_motive(musica, draws = unknown),
    regexp = "The draws of 'TOYA' have samples that are not in the musica"
  )
})

test_that("draws validity checks each rule", {
  labels <- c("L1", "L2", "L3")
  good <- S4Vectors::SimpleList(list(
    chain = c(1L, 2L),
    joint = S4Vectors::SimpleList(list(
      mu = array(0, c(2, 3), list(NULL, labels))
    )),
    modality = S4Vectors::SimpleList(list(A = S4Vectors::SimpleList(list(
      signatures = array(0.5, c(2, 2, 2))
    ))))
  ))
  expect_s4_class(.base_joint(draws = good), "multimodal_model")

  no_chain <- good
  no_chain$chain <- NULL
  expect_error(.base_joint(draws = no_chain),
    regexp = "'draws' must have an entry 'chain' and may have 'joint'"
  )
  extra <- good
  extra$other <- 1
  expect_error(.base_joint(draws = extra),
    regexp = "'draws' must have an entry 'chain'.*found: chain, joint"
  )
  for (bad in list(c(1, NA), "a", numeric(0), c(1.5, 2))) {
    bad_chain <- good
    bad_chain$chain <- bad
    expect_error(.base_joint(draws = bad_chain),
      regexp = "'draws\\$chain' must be a vector of chain numbers"
    )
  }
  rows <- good
  rows$joint$mu <- array(0, c(3, 3), list(NULL, labels))
  expect_error(.base_joint(draws = rows),
    regexp = "Every array in 'draws' must have one row per draw \\(2\\)"
  )
  not_array <- good
  not_array$joint$mu <- 1:2
  expect_error(.base_joint(draws = not_array),
    regexp = "Every array in 'draws' must have one row per draw"
  )
  unknown <- good
  unknown$joint <- S4Vectors::SimpleList(list(nope = array(0, c(2, 1))))
  expect_error(.base_joint(draws = unknown),
    regexp = "'draws\\$joint' has entries for parameters that don't exist: "
  )
  for (bad in list(
    S4Vectors::SimpleList(list(C = S4Vectors::SimpleList(list(
      signatures = array(0, c(2, 1, 1))
    )))),
    S4Vectors::SimpleList(list(A = S4Vectors::SimpleList(list(
      other = array(0, c(2, 1, 1))
    ))))
  )) {
    bad_modality <- good
    bad_modality$modality <- bad
    expect_error(.base_joint(draws = bad_modality),
      regexp = "'draws\\$modality' must be named by the model's modalities"
    )
  }
})

test_that("draws must match their per-modality models", {
  data(musica)
  draws <- .toy_draws(.toy_motive(musica), "motive_toy")
  renamed <- draws
  toya <- renamed$modality$TOYA
  dimnames(toya$signatures)[[3]] <- c("X", "Y")
  renamed$modality$TOYA <- toya
  expect_error(.toy_motive(musica, draws = renamed),
    regexp = "the draws of modality 'TOYA' don't match its model"
  )
  motifs <- draws
  toya <- motifs$modality$TOYA
  dimnames(toya$signatures)[[2]][1] <- "z1"
  motifs$modality$TOYA <- toya
  expect_error(.toy_motive(musica, draws = motifs),
    regexp = "the draws of modality 'TOYA' don't match its model"
  )
  samples <- draws
  toya <- samples$modality$TOYA
  toya$exposures <- toya$exposures[, , -1, drop = FALSE]
  samples$modality$TOYA <- toya
  expect_error(.toy_motive(musica, draws = samples),
    regexp = "the draws of modality 'TOYA' don't match its model"
  )
})

test_that("subsetting samples subsets the draws", {
  data(musica)
  m <- .toy_motet(musica)
  m <- .toy_motet(musica, draws = .toy_draws(m, "motet_toy"))
  samp_annot(m, "group") <- rep(c("a", "b"), 6)
  kept <- sample_names(m)[samp_annot(m)$group == "a"]
  sub <- subset_musica_by_annotation(m, "group", "a")
  expect_true(methods::validObject(sub))
  draws <- posterior_draws(get_multimodal(sub, "result", "motet_toy"))
  for (modality in c("SBS96", "TOYA", "TOYB")) {
    expect_identical(dimnames(draws$modality[[modality]]$exposures)[[3]],
                     kept)
  }
  expect_identical(dimnames(draws$joint$activity)[[3]], kept)
  expect_identical(dim(draws$joint$activity), c(3L, 3L, length(kept)))

  # Joint draws of a sample parameter must carry its samples
  unnamed <- .toy_draws(.toy_motet(musica), "motet_toy")
  joint <- unnamed$joint
  dimnames(joint$activity)[[3]] <- NULL
  unnamed$joint <- joint
  expect_error(.toy_motet(musica, draws = unnamed),
    regexp = "the draws of 'activity' must have the samples of its"
  )
})

test_that("name_signatures() renames the draws", {
  data(musica)
  m <- .toy_motive(musica)
  m <- .toy_motive(musica, draws = .toy_draws(m, "motive_toy"))
  m <- name_signatures(m, "motive_toy", c("Clock", "APOBEC"),
    modality = "TOYA"
  )
  draws <- posterior_draws(get_multimodal(m, "result", "motive_toy"))
  expect_identical(dimnames(draws$modality$TOYA$signatures)[[3]],
                   c("Clock", "APOBEC"))
  expect_identical(dimnames(draws$modality$TOYA$exposures)[[2]],
                   c("Clock", "APOBEC"))
  expect_identical(colnames(draws$joint$mu)[4:5],
                   c("TOYA:Signature1", "TOYA:Signature2"))
  expect_true(methods::validObject(m))
})

test_that("joint models saved without the draws slot still work", {
  data(musica)
  m <- .toy_motive(musica)
  collection <- result_list(m)[["result"]]
  joints <- methods::slot(collection, "multimodal")
  joint <- joints[["motive_toy"]]
  attr(joint, "draws") <- NULL
  expect_false(methods::.hasSlot(joint, "draws"))
  joints[["motive_toy"]] <- joint
  methods::slot(collection, "multimodal", check = FALSE) <- joints
  old <- m
  # Set the slot directly: result_list<- would update the object
  old@result_list[["result"]] <- collection

  expect_length(posterior_draws(joint), 0)
  expect_output(show(joint), "draws: none")
  expect_true(methods::validObject(old))
  updated <- S4Vectors::updateObject(old)
  expect_true(methods::.hasSlot(
    get_multimodal(updated, "result", "motive_toy"), "draws"
  ))
  sub <- subset_musica_by_counts(old, "SBS96", 300)
  expect_true(methods::validObject(sub))
})
