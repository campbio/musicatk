# plot_correlation() and plot_diagnostics() on toy multimodal models
# (helper-multimodal.R); no Stan.

# The geoms of a plot's layers, such as "GeomTile"
.layer_geoms <- function(p) {
  unname(vapply(p$layers, function(layer) class(layer$geom)[1],
                character(1)))
}

.layer_data_of <- function(p, geom) {
  p$layers[[which(.layer_geoms(p) == geom)]]$data
}

test_that("plot_correlation() draws one tile per signature pair", {
  data(musica)
  m <- .toy_motive(musica)
  p <- plot_correlation(m, "motive_toy")
  expect_s3_class(p, "ggplot")
  expect_identical(nrow(p$data), 25L)
  expect_identical(levels(p$data$row_modality), c("SBS96", "TOYA"))
  expect_identical(levels(p$data$column_modality), c("SBS96", "TOYA"))
  expect_identical(p$scales$get_scales("fill")$limits, c(-1, 1))
  # The first signature is at the top: the row levels are reversed
  expect_identical(levels(p$data$row)[1], "TOYA:Signature2")
  expect_identical(levels(p$data$column)[1], "SBS96:Signature1")
  pair <- p$data$row == "SBS96:Signature1" &
    p$data$column == "TOYA:Signature1"
  expect_equal(p$data$value[pair], 0.6)
  expect_no_error(ggplot2::ggplot_build(p))
})

test_that("plot_correlation() keeps a diagonal rounded just above 1", {
  # Correlations computed as L L^T can exceed 1 by rounding; outside the
  # fill limits they would be drawn grey, like missing values
  labels <- c("A:S1", "A:S2")
  correlation <- matrix(c(1 + 1e-15, 0.3, 0.3, 1 + 1e-15), nrow = 2,
                        dimnames = list(labels, labels))
  map <- data.frame(label = labels, modality = "A", signature = c("S1", "S2"))
  data <- musicatk:::.correlation_long(correlation, NULL, map,
                                       list(A = labels))
  expect_true(all(data$value >= -1 & data$value <= 1))
  expect_equal(data$value[data$row == data$column], c(1, 1))
})

test_that("plot_correlation() shows the current signature names", {
  data(musica)
  m <- .toy_motive(musica)
  m <- name_signatures(m, "motive_toy", c("Clock", "APOBEC"),
    modality = "TOYA"
  )
  p <- plot_correlation(m, "motive_toy")
  expect_true(all(c("Clock", "APOBEC") %in% p$data$column_signature))
  expect_false("Signature2" %in%
                 p$data$column_signature[p$data$column_modality == "TOYA"])
  built <- ggplot2::ggplot_build(p)
  x_labels <- unlist(lapply(built$layout$panel_scales_x, function(scale) {
    scale$get_labels()
  }))
  expect_true(all(c("Clock", "APOBEC", "Signature3") %in% x_labels))
})

test_that("plot_correlation() marks credible correlations", {
  data(musica)
  m <- .toy_motive(musica)
  p <- plot_correlation(m, "motive_toy")
  expect_true("GeomPoint" %in% .layer_geoms(p))
  marked <- .layer_data_of(p, "GeomPoint")
  expect_setequal(
    paste(marked$row, marked$column),
    c("SBS96:Signature1 TOYA:Signature1", "TOYA:Signature1 SBS96:Signature1")
  )
  expect_match(p$labels$caption, "95% credible interval excludes 0")

  # credible_only = TRUE greys out the rest instead
  p <- plot_correlation(m, "motive_toy", credible_only = TRUE)
  expect_false("GeomPoint" %in% .layer_geoms(p))
  off_diagonal <- p$data$row != p$data$column
  expect_true(all(is.na(p$data$value[off_diagonal & !p$data$credible])))
  expect_false(anyNA(p$data$value[!off_diagonal | p$data$credible]))
  expect_match(p$labels$caption, "95% credible interval includes 0")
})

test_that("plot_correlation() works without credible intervals", {
  data(musica)
  m <- .toy_motive(musica, intervals = FALSE)
  p <- plot_correlation(m, "motive_toy")
  expect_false("GeomPoint" %in% .layer_geoms(p))
  expect_null(p$labels$caption)
  expect_false(any(p$data$credible))
  expect_error(plot_correlation(m, "motive_toy", credible_only = TRUE),
    regexp = "'credible_only = TRUE' needs credible intervals of"
  )
})

test_that("plot_correlation() plots the modalities asked for", {
  data(musica)
  m <- .toy_motive(musica)
  p <- plot_correlation(m, "motive_toy", modality = "TOYA")
  expect_identical(nrow(p$data), 4L)
  expect_identical(levels(p$data$row_modality), "TOYA")
  p <- plot_correlation(m, "motive_toy", modality = c("TOYA", "SBS96"))
  expect_identical(levels(p$data$row_modality), c("TOYA", "SBS96"))
  expect_error(plot_correlation(m, "motive_toy", modality = "DBS78"),
    regexp = "'modality' must be one or more of the model's modalities"
  )
  expect_error(
    plot_correlation(m, "motive_toy", modality = c("TOYA", "TOYA")),
    regexp = "'modality' must be one or more of the model's modalities"
  )
})

test_that("signatures are clustered within each modality", {
  labels <- c(paste0("A:S", 1:4), paste0("B:S", 1:2))
  correlation <- diag(6)
  dimnames(correlation) <- list(labels, labels)
  correlation["A:S1", "A:S3"] <- correlation["A:S3", "A:S1"] <- 0.9
  correlation["A:S2", "A:S4"] <- correlation["A:S4", "A:S2"] <- 0.8
  correlation["A:S1", "A:S2"] <- correlation["A:S2", "A:S1"] <- -0.5
  by_modality <- list(A = labels[1:4], B = labels[5:6])
  clustered <- musicatk:::.cluster_within_modality(correlation, by_modality)
  expect_named(clustered, c("A", "B"))
  expect_setequal(clustered$A, by_modality$A)
  position <- stats::setNames(seq_along(clustered$A), clustered$A)
  expect_identical(abs(position[["A:S1"]] - position[["A:S3"]]), 1L)
  expect_identical(abs(position[["A:S2"]] - position[["A:S4"]]), 1L)
  # Fewer than 3 signatures keep their order
  expect_identical(clustered$B, by_modality$B)

  data(musica)
  m <- .toy_motive(musica)
  p <- plot_correlation(m, "motive_toy", cluster = TRUE)
  expect_identical(nrow(p$data), 25L)
})

test_that("plot_correlation() can draw the half below the diagonal", {
  data(musica)
  m <- .toy_motive(musica)
  p <- plot_correlation(m, "motive_toy", triangle = TRUE)
  expect_s3_class(p, "ggplot")
  # Each of the 10 pairs of 5 signatures once, without the diagonal
  expect_identical(nrow(p$data), 10L)
  expect_identical(nrow(unique(p$data[, c("row", "column")])), 10L)
  expect_false(any(as.character(p$data$row) == as.character(p$data$column)))
  # The half kept is the one below the diagonal, so the first signature is
  # only ever a column and the last only ever a row
  expect_false("SBS96:Signature1" %in% as.character(p$data$row))
  expect_false("TOYA:Signature2" %in% as.character(p$data$column))
  pair <- p$data$row == "TOYA:Signature1" &
    p$data$column == "SBS96:Signature1"
  expect_equal(p$data$value[pair], 0.6)
  expect_true(p$data$credible[pair])
  # The fill still spans the whole range, so colours keep their meaning
  expect_identical(p$scales$get_scales("fill")$limits, c(-1, 1))

  built <- ggplot2::ggplot_build(p)
  # The blocks above the diagonal are empty but still drawn
  expect_identical(nrow(built$layout$layout), 4L)
  # The empty first row and last column leave the axes with their levels
  expect_identical(built$layout$panel_scales_x[[2]]$get_labels(), "Signature1")
  expect_setequal(built$layout$panel_scales_y[[1]]$get_labels(),
                  c("Signature2", "Signature3"))
})

test_that("the half below the diagonal follows the clustered order", {
  data(musica)
  m <- .toy_motive(musica)
  p <- plot_correlation(m, "motive_toy", cluster = TRUE, triangle = TRUE)
  expect_identical(nrow(p$data), 10L)
  # The row levels are the plotting order reversed, the first at the top
  ordered <- rev(levels(p$data$row))
  position <- stats::setNames(seq_along(ordered), ordered)
  expect_true(all(position[as.character(p$data$row)] >
                    position[as.character(p$data$column)]))
})

test_that("the half below the diagonal works with credible_only", {
  data(musica)
  m <- .toy_motive(musica)
  p <- plot_correlation(m, "motive_toy", credible_only = TRUE,
                        triangle = TRUE)
  expect_identical(nrow(p$data), 10L)
  # Only the one correlation whose interval excludes 0 keeps its colour
  expect_equal(p$data$value[!is.na(p$data$value)], 0.6)
  expect_identical(.layer_geoms(p), "GeomTile")
  expect_no_error(ggplot2::ggplot_build(p))
})

test_that("plot_correlation() checks 'triangle'", {
  data(musica)
  m <- .toy_motive(musica)
  expect_error(plot_correlation(m, "motive_toy", triangle = "lower"),
               "'triangle' must be TRUE or FALSE")
  expect_error(plot_correlation(m, "motive_toy", triangle = NA),
               "'triangle' must be TRUE or FALSE")
})

test_that("the half below the diagonal needs two signatures", {
  data(musica)
  # One signature leaves nothing below the diagonal, where the whole matrix
  # is still its diagonal cell
  one <- .toy_motive_counts(musica, sbs = 1, toya = 0, model_id = "one")
  expect_no_error(ggplot2::ggplot_build(plot_correlation(one, "one")))
  expect_error(plot_correlation(one, "one", triangle = TRUE),
               "needs at least two signatures")
  # What counts is the signatures plotted, not the model's
  m <- .toy_motive_counts(musica, sbs = 3, toya = 1, model_id = "three_one")
  expect_error(
    plot_correlation(m, "three_one", modality = "TOYA", triangle = TRUE),
    "needs at least two signatures"
  )
  # A modality with a single signature is never a column, so its column of
  # blocks is empty and is dropped, unlike the empty blocks of a modality
  # with several
  p <- plot_correlation(m, "three_one", triangle = TRUE)
  expect_identical(nrow(p$data), 6L)
  built <- ggplot2::ggplot_build(p)
  expect_identical(nrow(built$layout$layout), 2L)
  expect_identical(as.character(built$layout$layout$column_modality),
                   c("SBS96", "SBS96"))
})

test_that("plot_correlation() draws one block of processes", {
  data(musica)
  # MP1 to MP3 in SBS96 and TOYA; TOYB has no MP3
  m <- .toy_motet(musica)
  processes <- paste0("MP", 1:3)
  p <- plot_correlation(m, "motet_toy")
  expect_s3_class(p, "ggplot")
  expect_identical(nrow(p$data), 9L)
  expect_identical(nrow(unique(p$data[, c("row", "column")])), 9L)
  expect_identical(levels(p$data$column), processes)
  expect_identical(levels(p$data$row), rev(processes))
  expect_identical(p$labels$x, "Process")
  expect_identical(p$labels$y, "Process")
  expect_identical(p$scales$get_scales("fill")$name,
                   "Correlation\n(log activities)")
  # One panel, with no strip
  built <- ggplot2::ggplot_build(p)
  expect_identical(nrow(built$layout$layout), 1L)
  expect_s3_class(p$facet, "FacetNull")

  # The processes of any of the modalities asked for
  p <- plot_correlation(m, "motet_toy", modality = "TOYB")
  expect_identical(levels(p$data$column), c("MP1", "MP2"))
  expect_identical(nrow(p$data), 4L)
  p <- plot_correlation(m, "motet_toy", modality = c("TOYB", "SBS96"))
  expect_identical(levels(p$data$column), processes)
  # One modality has each process once, but it is still a process model
  p <- plot_correlation(m, "motet_toy", modality = "SBS96")
  expect_identical(p$labels$x, "Process")
  expect_error(plot_correlation(m, "motet_toy", modality = "NOPE"),
    regexp = "'modality' must be one or more of the model's modalities"
  )

  # A process renamed in one modality keeps its label
  m <- name_signatures(m, "motet_toy", c("Smoking", "MP2", "MP3"),
                       modality = "SBS96")
  p <- plot_correlation(m, "motet_toy")
  built <- ggplot2::ggplot_build(p)
  expect_identical(built$layout$panel_scales_x[[1]]$get_labels(), processes)
})

test_that("a block of processes can be drawn below the diagonal", {
  data(musica)
  m <- .toy_motet(musica)
  p <- plot_correlation(m, "motet_toy", triangle = TRUE)
  expect_identical(nrow(p$data), 3L)
  expect_setequal(paste(p$data$row, p$data$column),
                  c("MP2 MP1", "MP3 MP1", "MP3 MP2"))
  built <- ggplot2::ggplot_build(p)
  expect_identical(built$layout$panel_scales_x[[1]]$get_labels(),
                   c("MP1", "MP2"))
  expect_setequal(built$layout$panel_scales_y[[1]]$get_labels(),
                  c("MP2", "MP3"))
})

test_that("processes pruned to one modality each are still processes", {
  data(musica)
  # Every process is kept in one modality, as strict pruning can leave them,
  # so the signature map alone looks like a model of one modality each
  m <- .toy_motet(musica)
  joint <- get_multimodal(m, "result", "motet_toy")
  modalities <- modality(joint)
  # TOYB has no MP3 in the toy model, so it takes MP1
  one_each <- data.frame(
    label = c("MP3", "MP2", "MP1"), modality = modalities,
    signature = c("MP3", "MP2", "MP1"), stringsAsFactors = FALSE
  )
  m <- add_multimodal_result(m, "result", "one_each",
    method = "motet",
    signatures = lapply(stats::setNames(nm = modalities), function(x) {
      label <- one_each$label[one_each$modality == x]
      signatures(m, "result", x, "motet_toy")[, label, drop = FALSE]
    }),
    exposures = lapply(stats::setNames(nm = modalities), function(x) {
      label <- one_each$label[one_each$modality == x]
      exposures(m, "result", x, "motet_toy")[label, , drop = FALSE]
    }),
    signature_map = one_each,
    other_parameters = list(
      correlation = other_parameters(joint, "correlation"),
      epsilon = other_parameters(joint, "epsilon")
    )
  )
  p <- plot_correlation(m, "one_each")
  expect_identical(p$labels$x, "Process")
  expect_s3_class(p$facet, "FacetNull")
  expect_identical(p$scales$get_scales("fill")$name,
                   "Correlation\n(log activities)")
  # Without a modality split there is nothing to tell the layouts apart, and
  # the model is drawn in blocks, as a model of one modality each
  without <- add_multimodal_result(m, "result", "no_epsilon",
    method = "example",
    signatures = lapply(stats::setNames(nm = modalities), function(x) {
      signatures(m, "result", x, "one_each")
    }),
    exposures = lapply(stats::setNames(nm = modalities), function(x) {
      exposures(m, "result", x, "one_each")
    }),
    signature_map = one_each,
    other_parameters = list(
      correlation = other_parameters(joint, "correlation")
    )
  )
  expect_identical(plot_correlation(without, "no_epsilon")$labels$x, NULL)
})

test_that("plot_correlation() clusters and marks processes", {
  data(musica)
  m <- .toy_motet(musica)
  joint <- get_multimodal(m, "result", "motet_toy")
  processes <- paste0("MP", 1:3)
  # MP1 and MP3 belong together
  correlation <- diag(3)
  dimnames(correlation) <- list(processes, processes)
  correlation["MP1", "MP3"] <- correlation["MP3", "MP1"] <- 0.9
  modalities <- modality(joint)
  m <- add_multimodal_result(m, "result", "clustered",
    method = "motet",
    signatures = lapply(stats::setNames(nm = modalities), function(x) {
      signatures(m, "result", x, "motet_toy")
    }),
    exposures = lapply(stats::setNames(nm = modalities), function(x) {
      exposures(m, "result", x, "motet_toy")
    }),
    signature_map = signature_map(joint),
    other_parameters = list(correlation = correlation),
    credible_intervals = list(correlation = list(
      lower = correlation - 0.1, upper = correlation + 0.1,
      probs = c(0.025, 0.975)
    ))
  )
  p <- plot_correlation(m, "clustered", cluster = TRUE)
  order <- levels(p$data$column)
  expect_setequal(order, processes)
  expect_identical(abs(diff(match(c("MP1", "MP3"), order))), 1L)
  # Both dimensions take the same order
  expect_identical(levels(p$data$row), rev(order))
  # Fewer than 3 processes keep their order
  p <- plot_correlation(m, "clustered", cluster = TRUE, modality = "TOYB")
  expect_identical(levels(p$data$column), c("MP1", "MP2"))

  marked <- .layer_data_of(plot_correlation(m, "clustered"), "GeomPoint")
  expect_setequal(paste(marked$row, marked$column), c("MP1 MP3", "MP3 MP1"))
  p <- plot_correlation(m, "clustered", credible_only = TRUE)
  expect_identical(sum(is.na(p$data$value)), 4L)
})

test_that("plot_correlation() checks its input", {
  data(musica)
  m <- .toy_motive(musica)
  expect_error(plot_correlation(m, "nothing"),
    regexp = "The multimodal model 'nothing' was not found"
  )
  labels <- c("A:S1", "A:S2")
  map <- data.frame(label = labels, modality = "A", signature = c("S1", "S2"))
  expect_error(
    musicatk:::.check_correlation_map(diag(2), map, "toy"),
    regexp = "The 'correlation' of model 'toy' must have the signature labels"
  )
  extra <- diag(3)
  dimnames(extra) <- list(c(labels, "B:S1"), c(labels, "B:S1"))
  expect_error(musicatk:::.check_correlation_map(extra, map, "toy"),
    regexp = paste("needs every signature of the correlation to belong to at",
                   "least one modality; model 'toy' has signatures in none:",
                   "B:S1.")
  )
  m <- add_multimodal_result(m, "result", "no_correlation",
    method = "example",
    signatures = list(
      SBS96 = signatures(m, "result", "SBS96", "motive_toy"),
      TOYA = signatures(m, "result", "TOYA", "motive_toy")
    ),
    exposures = list(
      SBS96 = exposures(m, "result", "SBS96", "motive_toy"),
      TOYA = exposures(m, "result", "TOYA", "motive_toy")
    )
  )
  expect_error(plot_correlation(m, "no_correlation"),
    regexp = "The multimodal model 'no_correlation' has no 'correlation'"
  )
  expect_error(plot_correlation(m, "motive_toy", cluster = NA),
    regexp = "'cluster' must be TRUE or FALSE"
  )
  expect_error(plot_correlation(m, "motive_toy", credible_only = "yes"),
    regexp = "'credible_only' must be TRUE or FALSE"
  )
  expect_error(plot_correlation(m, "motive_toy", text_size = -1),
    regexp = "'text_size' must be one positive number"
  )
})

test_that("plot_diagnostics() summarizes the chains", {
  data(musica)
  m <- .toy_motive(musica, diagnostics = .toy_diagnostics())
  p <- plot_diagnostics(m, "motive_toy")
  expect_s3_class(p, "ggplot")
  expect_identical(levels(p$data$metric), c(
    "Mean log posterior", "Approximate marginal log likelihood",
    "99th percentile of split R-hat", "Divergent transitions"
  ))
  rhat <- p$data[p$data$metric == "99th percentile of split R-hat", ]
  expect_identical(rhat$value, c(1.005, 1.04))
  # Failed chains have no values but keep their place on the x axis
  expect_identical(levels(p$data$chain), c("1", "2", "3"))
  expect_setequal(as.character(p$data$status), c("kept", "not kept"))
  threshold <- .layer_data_of(p, "GeomHline")
  expect_identical(nrow(threshold), 1L)
  expect_identical(as.character(threshold$metric),
                   "99th percentile of split R-hat")
  expect_identical(threshold$yintercept, 1.05)
  expect_no_error(ggplot2::ggplot_build(p))

  status <- musicatk:::.chain_status(.toy_diagnostics()$per_chain)
  expect_identical(as.character(status), c("kept", "not kept", "failed"))
  expect_identical(levels(status), c("kept", "not kept", "failed"))
  per_chain <- .toy_diagnostics()$per_chain
  per_chain$status[2] <- NA
  expect_identical(as.character(musicatk:::.chain_status(per_chain)),
                   c("kept", "failed", "failed"))

  # An ADVI fit has only the approximate marginal likelihood
  m <- .toy_motive(musica, diagnostics = .toy_diagnostics(advi = TRUE),
                   overwrite = TRUE)
  p <- plot_diagnostics(m, "motive_toy")
  expect_identical(as.character(unique(p$data$metric)),
                   "Approximate marginal log likelihood")
  expect_false("GeomHline" %in% .layer_geoms(p))
})

test_that("plot_diagnostics() labels the R-hat used for chain selection", {
  data(musica)
  rhat_panel <- function(diagnostics, ...) {
    m <- .toy_motive(musica, diagnostics = diagnostics, ...)
    p <- plot_diagnostics(m, "motive_toy")
    label <- grep("R-hat", levels(p$data$metric), value = TRUE)
    # The threshold is drawn in the R-hat panel, whatever its label
    expect_identical(as.character(.layer_data_of(p, "GeomHline")$metric),
                     label)
    list(label = label, values = p$data$value[p$data$metric == label])
  }
  expect_identical(rhat_panel(.toy_diagnostics()), list(
    label = "99th percentile of split R-hat", values = c(1.005, 1.04)
  ))
  expect_identical(rhat_panel(.toy_diagnostics(), rhat_quantile = 0.975)$label,
                   "97.5th percentile of split R-hat")
  # A quantile of 1 is the maximum
  expect_identical(rhat_panel(.toy_diagnostics(), rhat_quantile = 1)$label,
                   "Largest split R-hat")
  # Models stored before 2.7.42 have only 'max_rhat', and no quantile
  old <- .toy_diagnostics()
  old$per_chain$rhat <- NULL
  expect_identical(rhat_panel(old, rhat_quantile = NULL), list(
    label = "Largest split R-hat", values = c(1.01, 1.2)
  ))
  ordinals <- vapply(c(0.5, 0.91, 0.92, 0.93, 0.11, 0.12, 0.13), function(x) {
    musicatk:::.rhat_label(x)
  }, character(1))
  expect_identical(sub(" percentile.*", "", ordinals),
                   c("50th", "91st", "92nd", "93rd", "11th", "12th", "13th"))
  # A 'rhat' column without its quantile in the settings
  expect_identical(musicatk:::.rhat_label(NULL), "Split R-hat")
})

test_that("plot_diagnostics() draws the lp__ trace of each chain", {
  data(musica)
  m <- .toy_motive(musica, diagnostics = .toy_diagnostics())
  p <- plot_diagnostics(m, "motive_toy", type = "trace")
  expect_identical(nrow(p$data), 20L)
  expect_false(any(p$data$warmup))
  expect_setequal(as.character(p$data$status), c("kept", "not kept"))
  expect_false("GeomRect" %in% .layer_geoms(p))
  # The kept chain is drawn thicker
  lines <- ggplot2::layer_data(p, 1)
  expect_gt(unique(lines$linewidth[lines$group == 1]),
            unique(lines$linewidth[lines$group == 2]))
  p <- plot_diagnostics(m, "motive_toy", type = "trace", warmup = TRUE)
  expect_identical(nrow(p$data), 40L)
  expect_identical(.layer_geoms(p)[1], "GeomRect")
  expect_no_error(ggplot2::ggplot_build(p))
})

test_that("plot_diagnostics() shows R-hat and ESS by parameter group", {
  data(musica)
  m <- .toy_motive(musica, diagnostics = .toy_diagnostics())
  p <- plot_diagnostics(m, "motive_toy", type = "parameters")
  expect_identical(levels(p$data$group), c(
    "signatures", "exposures", "mu", "sigma", "correlation"
  ))
  expect_identical(levels(p$data$metric),
                   c("Split R-hat", "Bulk ESS", "Tail ESS"))
  # The one NA R-hat is left out
  expect_identical(nrow(p$data), 17L)
  threshold <- .layer_data_of(p, "GeomHline")
  expect_identical(as.character(threshold$metric), "Split R-hat")
  expect_no_error(ggplot2::ggplot_build(p))
  # Parameters the model doesn't store, such as those of the processes
  # motet() pruned, are left out
  diagnostics <- .toy_diagnostics()
  parameters <- diagnostics$per_parameter$parameter
  diagnostics$per_parameter$stored <- !startsWith(parameters, "signatures")
  stored <- plot_diagnostics(
    .toy_motive(musica, diagnostics = diagnostics, overwrite = TRUE),
    "motive_toy", type = "parameters"
  )
  expect_false("signatures" %in% as.character(stored$data$group))
  expect_true("mu" %in% as.character(stored$data$group))
  groups <- musicatk:::.parameter_groups(c("zeta[1]", "mu[a]", "alpha"))
  expect_identical(levels(groups), c("mu", "alpha", "zeta"))
  # MOTET's groups keep the order they are stored in
  groups <- musicatk:::.parameter_groups(c(
    "epsilon[MP1,A]", "activity[MP1,s1]", "signatures[A:MP1,a1]", "mu[MP1]"
  ))
  expect_identical(levels(groups), c("signatures", "activity", "mu",
                                     "epsilon"))
})

test_that("plot_diagnostics() checks its input", {
  data(musica)
  m <- .toy_motive(musica, diagnostics = S4Vectors::SimpleList())
  expect_error(plot_diagnostics(m, "motive_toy"),
    regexp = "Model 'motive_toy' has no diagnostics to plot"
  )
  m <- .toy_motive(musica, diagnostics = .toy_diagnostics(advi = TRUE),
                   overwrite = TRUE)
  expect_error(plot_diagnostics(m, "motive_toy", type = "trace"),
    regexp = "Model 'motive_toy' has no lp__ trace"
  )
  expect_error(plot_diagnostics(m, "motive_toy", type = "parameters"),
    regexp = "Model 'motive_toy' has no per-parameter diagnostics"
  )
  no_values <- .toy_diagnostics()
  no_values$per_parameter[, c("rhat", "ess_bulk", "ess_tail")] <- NA_real_
  m <- .toy_motive(musica, diagnostics = no_values, overwrite = TRUE)
  expect_error(plot_diagnostics(m, "motive_toy", type = "parameters"),
    regexp = "Model 'motive_toy' has no per-parameter values to plot"
  )
  per_chain <- .toy_diagnostics(advi = TRUE)$per_chain
  per_chain$amlp <- NA_real_
  m <- .toy_motive(musica,
    diagnostics = S4Vectors::SimpleList(list(per_chain = per_chain)),
    overwrite = TRUE
  )
  expect_error(plot_diagnostics(m, "motive_toy"),
    regexp = "Model 'motive_toy' has no per-chain values to plot"
  )
  expect_error(plot_diagnostics(m, "motive_toy", warmup = NA),
    regexp = "'warmup' must be TRUE or FALSE"
  )
  expect_error(plot_diagnostics(m, "motive_toy", type = "pairs"),
    regexp = "'arg' should be one of"
  )
})
