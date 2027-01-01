#' @include class_multimodal_model.R
#' @importFrom rlang .data
NULL

# Plots of multimodal models: the correlation between signatures and the
# fit diagnostics. They read only the stored, model-agnostic structures of
# a multimodal_model (ADR 0006), so any joint model with the same entries
# can use them.

# Argument checks ----------------------------------------------------------

.check_flag <- function(x, name) {
  if (!(isTRUE(x) || isFALSE(x))) {
    stop("'", name, "' must be TRUE or FALSE.")
  }
}

.check_text_size <- function(text_size) {
  if (!is.numeric(text_size) || length(text_size) != 1 ||
        is.na(text_size) || text_size <= 0) {
    stop("'text_size' must be one positive number.")
  }
}

# The modalities to plot: all of the model's, or the ones asked for, in the
# order given
.plot_modalities <- function(joint, modality) {
  available <- modality(joint)
  if (is.null(modality)) {
    return(available)
  }
  if (!is.character(modality) || length(modality) == 0 ||
        anyDuplicated(modality) || !all(modality %in% available)) {
    stop(
      "'modality' must be one or more of the model's modalities: ",
      paste(available, collapse = ", "), "."
    )
  }
  return(modality)
}

# Correlation --------------------------------------------------------------

# Stop unless the correlation is named by labels and each label is in the
# signature map, so it belongs to at least one modality
.check_correlation_map <- function(correlation, map, model_id) {
  labels <- rownames(correlation)
  if (is.null(labels) || !identical(labels, colnames(correlation))) {
    stop(
      "The 'correlation' of model '", model_id, "' must have the signature ",
      "labels of its signature map as row and column names."
    )
  }
  bad <- setdiff(labels, map$label)
  if (length(bad) > 0) {
    stop(
      "plot_correlation() needs every signature of the correlation to ",
      "belong to at least one modality; model '", model_id, "' has ",
      "signatures in none: ", paste(bad, collapse = ", "), "."
    )
  }
}

# TRUE when the model's labels are processes that can span modalities, as
# motet()'s are: one has signatures in several modalities, or the model stores
# how each label's mutations divide between them ('epsilon'). The second
# matters when pruning has left every process in one modality, where the
# signature map alone looks like motive()'s.
.has_processes <- function(joint, labels) {
  map <- signature_map(joint)
  if (anyDuplicated(map$label[map$label %in% labels]) > 0) {
    return(TRUE)
  }
  epsilon <- other_parameters(joint)$epsilon
  return(is.matrix(epsilon) && all(labels %in% rownames(epsilon)) &&
           identical(colnames(epsilon), modality(joint)))
}

# The correlation of a model whose processes have signatures in several
# modalities, such as motet()'s, is one block of processes. This is a map
# with 'labels', the processes of the correlation that have a signature in
# any of the modalities 'modality', in one made-up modality, so that it is
# plotted like the correlation within a modality. Processes are shown by
# label, as they can have another name in each modality.
.process_map <- function(map, labels, modality) {
  labels <- labels[labels %in% map$label[map$modality %in% modality]]
  data.frame(label = labels, modality = "process", signature = labels,
             stringsAsFactors = FALSE)
}

# Correlations computed as L L^T can leave [-1, 1] by rounding; outside the
# fill limits they would be drawn grey, like missing values
.clamp_correlation <- function(x) {
  pmin(pmax(x, -1), 1)
}

# The labels of the correlation in each modality, in map order, named by
# modality
.labels_by_modality <- function(map, labels, modality) {
  map <- map[map$label %in% labels, , drop = FALSE]
  by_modality <- lapply(modality, function(m) map$label[map$modality == m])
  names(by_modality) <- modality
  return(by_modality)
}

# Reorder the labels of each modality by average-linkage clustering of
# 1 - correlation within that modality. Modalities with fewer than 3
# signatures keep their order.
.cluster_within_modality <- function(correlation, labels) {
  clustered <- lapply(labels, function(block) {
    if (length(block) < 3) {
      return(block)
    }
    r <- correlation[block, block, drop = FALSE]
    tree <- stats::hclust(stats::as.dist(1 - r), method = "average")
    return(block[tree$order])
  })
  names(clustered) <- names(labels)
  return(clustered)
}

# One row per pair of plotted labels: the labels (factors in plotting order,
# rows reversed so the first is at the top), their modalities and current
# signature names, the correlation and whether its interval excludes 0
.correlation_long <- function(correlation, intervals, map, labels) {
  ordered <- unlist(labels, use.names = FALSE)
  modality_of <- rep(names(labels), lengths(labels))
  names(modality_of) <- ordered
  signature_of <- map$signature[match(ordered, map$label)]
  names(signature_of) <- ordered
  pairs <- expand.grid(row = ordered, column = ordered,
                       stringsAsFactors = FALSE)
  index <- cbind(pairs$row, pairs$column)
  credible <- rep(FALSE, nrow(pairs))
  if (!is.null(intervals)) {
    lower <- intervals$lower[index]
    upper <- intervals$upper[index]
    credible <- pairs$row != pairs$column & !is.na(lower) & !is.na(upper) &
      (lower > 0 | upper < 0)
  }
  data.frame(
    row = factor(pairs$row, levels = rev(ordered)),
    column = factor(pairs$column, levels = ordered),
    row_modality = factor(modality_of[pairs$row], levels = names(labels)),
    column_modality = factor(modality_of[pairs$column],
                             levels = names(labels)),
    row_signature = unname(signature_of[pairs$row]),
    column_signature = unname(signature_of[pairs$column]),
    value = .clamp_correlation(correlation[index]),
    credible = credible,
    stringsAsFactors = FALSE
  )
}

# The pairs below the diagonal: those whose row comes after its column in
# the plotted order 'ordered'. The correlation is symmetric and its diagonal
# is 1, so this leaves each pair once and drops the cells that carry no
# information. The discrete scales drop the levels this leaves unused, so the
# empty first row and last column go with them.
.lower_triangle <- function(data, ordered) {
  position <- stats::setNames(seq_along(ordered), ordered)
  keep <- position[as.character(data$row)] >
    position[as.character(data$column)]
  return(data[keep, , drop = FALSE])
}

#' @title Plot the correlation between the signatures of a multimodal model
#' @description Draws the correlation matrix of a model fitted jointly on
#' several modalities, such as one from \code{\link{motive}} or
#' \code{\link{motet}}, as a heatmap. Correlations whose credible interval
#' excludes 0 are marked.
#' @details The correlation is the one stored in the model's
#' \code{\link{other_parameters}} as \code{correlation}. For
#' \code{\link{motive}}, it is the correlation of the log exposures of the
#' signatures across samples, not of the exposures themselves, and for
#' \code{\link{motet}} that of the log activities of the processes, whose
#' meaning depends on the offset (see its Details).
#'
#' When each signature belongs to one modality, as with \code{\link{motive}},
#' the heatmap has one block for each pair of modalities, and signatures are
#' shown by their current names (see \code{\link{name_signatures}}). When
#' processes have signatures in several modalities, as with
#' \code{\link{motet}}, it is a single block of processes, shown by their
#' labels in the joint model, such as \code{MP1}.
#'
#' A correlation is credible when the credible interval stored with the
#' model (\code{\link{credible_intervals}}) excludes 0. Its level is the one
#' used for the fit, 95\% by default for \code{\link{motive}} and
#' \code{\link{motet}} (set with \code{control = list(probs = )}). The plot
#' doesn't recompute it. Without stored intervals no entries are marked.
#'
#' With \code{triangle = TRUE} only the half of the matrix below the diagonal
#' is drawn. The other half repeats it, and the diagonal is 1 by
#' construction, where it takes the strongest colour of the scale. The limits
#' of the fill stay \code{c(-1, 1)} either way, so a colour means the same
#' thing in both. In the layout with one block per pair of modalities, the
#' blocks above the diagonal are empty but still drawn, which keeps the
#' modality labels lined up with their rows and columns; a modality with a
#' single signature is the exception, as it leaves a whole row or column of
#' blocks empty and that row or column is dropped. At least two signatures
#' have to be plotted, since one leaves nothing below the diagonal.
#' @param musica A \code{\linkS4class{musica}} object containing a
#' multimodal model.
#' @param model_id The ID of the multimodal model.
#' @param result_name Name of the result list entry containing the model.
#' Default \code{"result"}.
#' @param modality The modalities to plot, in the order given. For processes
#' with signatures in several modalities, those with a signature in any of the
#' modalities given are plotted. Default \code{NULL}, all of the model's
#' modalities.
#' @param cluster If \code{TRUE}, the signatures of each modality, or all
#' processes, are reordered by hierarchical clustering (average linkage on 1
#' minus their correlation), so that positively correlated ones sit together;
#' groups of fewer than 3 keep their order. Default
#' \code{FALSE}, the model's order.
#' @param credible_only If \code{TRUE}, correlations whose credible interval
#' includes 0 are drawn grey instead of being coloured. Default
#' \code{FALSE}, every correlation is coloured and the credible ones are
#' marked with a dot.
#' @param triangle If \code{TRUE}, only the correlations below the diagonal
#' are drawn, so that each pair is shown once and the diagonal is left out.
#' Needs at least two signatures to be plotted. Default \code{FALSE}, the
#' whole matrix.
#' @param text_size Size of the text. Default \code{10}.
#' @return A ggplot object.
#' @seealso \code{\link{motive}}, \code{\link{motet}},
#' \code{\link{get_multimodal}}, \code{\link{diagnostics}},
#' \code{\link{plot_diagnostics}}
#' @export
#' @examples
#' \donttest{
#' data(musica)
#' # Fit two SBS96 signatures with a short NUTS run
#' musica <- motive(musica,
#'   modality = "SBS96", num_signatures = 2, chains = 2,
#'   iter_warmup = 100, iter_sampling = 100, verbose = FALSE
#' )
#' # Plot the correlation between the signatures
#' plot_correlation(musica, "motive_2")
#' }
plot_correlation <- function(musica, model_id, result_name = "result",
                             modality = NULL, cluster = FALSE,
                             credible_only = FALSE, triangle = FALSE,
                             text_size = 10) {
  joint <- get_multimodal(musica, result_name, model_id)
  .check_flag(cluster, "cluster")
  .check_flag(credible_only, "credible_only")
  .check_flag(triangle, "triangle")
  .check_text_size(text_size)
  correlation <- other_parameters(joint)$correlation
  if (is.null(correlation)) {
    stop(
      "The multimodal model '", model_id, "' has no 'correlation' ",
      "parameter."
    )
  }
  map <- signature_map(joint)
  .check_correlation_map(correlation, map, model_id)
  modality <- .plot_modalities(joint, modality)
  intervals <- credible_intervals(joint)$correlation
  if (credible_only && is.null(intervals)) {
    stop(
      "'credible_only = TRUE' needs credible intervals of 'correlation', ",
      "which model '", model_id, "' doesn't have."
    )
  }

  # Signatures of one modality each are drawn in blocks, by modality
  in_blocks <- !.has_processes(joint, rownames(correlation))
  if (!in_blocks) {
    map <- .process_map(map, rownames(correlation), modality)
    modality <- "process"
  }
  labels <- .labels_by_modality(map, rownames(correlation), modality)
  if (cluster) {
    labels <- .cluster_within_modality(correlation, labels)
  }
  if (triangle && length(unlist(labels, use.names = FALSE)) < 2) {
    stop(
      "'triangle = TRUE' needs at least two signatures to draw, and model '",
      model_id, "' has one to plot."
    )
  }
  data <- .correlation_long(correlation, intervals, map, labels)
  if (triangle) {
    data <- .lower_triangle(data, unlist(labels, use.names = FALSE))
  }
  caption <- NULL
  if (!is.null(intervals)) {
    level <- round(100 * diff(range(intervals$probs)))
    caption <- paste0("Dots: ", level, "% credible interval excludes 0")
  }
  if (credible_only) {
    data$value[data$row != data$column & !data$credible] <- NA
    caption <- paste0("Grey: ", level, "% credible interval includes 0")
  }
  signature_name <- function(x) map$signature[match(x, map$label)]

  p <- ggplot2::ggplot(data, ggplot2::aes(
    x = .data$column, y = .data$row, fill = .data$value
  )) +
    ggplot2::geom_tile() +
    ggplot2::scale_fill_gradient2(
      low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0,
      limits = c(-1, 1), na.value = "grey85",
      name = paste0("Correlation\n(log ",
                    if (in_blocks) "exposures" else "activities", ")")
    ) +
    ggplot2::scale_x_discrete(labels = signature_name) +
    ggplot2::scale_y_discrete(labels = signature_name) +
    ggplot2::labs(x = NULL, y = NULL, caption = caption)
  if (in_blocks) {
    p <- p + ggplot2::facet_grid(row_modality ~ column_modality,
                                 scales = "free", space = "free")
  } else {
    p <- p + ggplot2::labs(x = "Process", y = "Process")
  }
  if (!is.null(intervals) && !credible_only) {
    p <- p + ggplot2::geom_point(
      data = data[data$credible, , drop = FALSE], size = 1,
      colour = "black", show.legend = FALSE
    )
  }
  p <- .gg_default_theme(p, text_size) + ggplot2::theme(
    axis.text.x = ggplot2::element_text(angle = 90, hjust = 1, vjust = 0.5)
  )
  return(p)
}

# Diagnostics --------------------------------------------------------------

# kept, not kept or failed, for each row of a per_chain table; a status
# other than "ok", or NA, is failed. A table without 'status' counts every
# chain as successful, and one without 'kept'
# counts every successful chain as kept.
.chain_status <- function(per_chain) {
  failed <- if (is.null(per_chain$status)) {
    rep(FALSE, nrow(per_chain))
  } else {
    !(per_chain$status %in% "ok")
  }
  kept <- if (is.null(per_chain$kept)) {
    rep(TRUE, nrow(per_chain))
  } else {
    per_chain$kept %in% TRUE
  }
  status <- ifelse(failed, "failed", ifelse(kept, "kept", "not kept"))
  return(factor(status, levels = c("kept", "not kept", "failed")))
}

.status_colors <- c(kept = "#1B7837", "not kept" = "grey50",
                    failed = "#B2182B")

# The R-hat threshold used for the fit, or NULL
.rhat_threshold <- function(joint) {
  threshold <- fit_settings(joint)$control$rhat_threshold
  if (is.numeric(threshold) && length(threshold) == 1 && !is.na(threshold)) {
    return(threshold)
  }
  return(NULL)
}

# The panel label of the chains' split R-hat at the quantile 'rhat_quantile',
# such as "99th percentile of split R-hat"
.rhat_label <- function(rhat_quantile) {
  if (is.null(rhat_quantile)) {
    return("Split R-hat")
  }
  if (rhat_quantile == 1) {
    return("Largest split R-hat")
  }
  percent <- signif(100 * rhat_quantile, 6)
  ending <- "th"
  if (percent %in% c(1:3, seq(21, 91, 10), seq(22, 92, 10),
                     seq(23, 93, 10))) {
    ending <- c("st", "nd", "rd")[percent %% 10]
  }
  return(paste0(format(percent), ending, " percentile of split R-hat"))
}

# Long data of the columns of 'table' named in 'metrics' (named by their
# labels), keeping only those that are present and not all NA, then
# dropping NA values. 'metric' is a factor in the order of 'metrics'.
.long_metrics <- function(table, metrics, keep) {
  present <- metrics[metrics %in% names(table)]
  present <- present[vapply(present, function(column) {
    !all(is.na(table[[column]]))
  }, logical(1))]
  long <- lapply(seq_along(present), function(i) {
    data.frame(table[keep], metric = names(present)[i],
               value = table[[present[i]]], stringsAsFactors = FALSE)
  })
  long <- do.call(rbind, c(list(data.frame()), long))
  if (nrow(long) == 0) {
    return(long)
  }
  long$metric <- factor(long$metric, levels = names(present))
  return(long[!is.na(long$value), , drop = FALSE])
}

# A dashed threshold line in one panel only
.threshold_line <- function(threshold, metric, levels) {
  ggplot2::geom_hline(
    data = data.frame(metric = factor(metric, levels = levels),
                      yintercept = threshold),
    ggplot2::aes(yintercept = .data$yintercept), linetype = "dashed",
    colour = "grey30"
  )
}

# 'rhat_quantile' is the quantile that per_chain$rhat holds. Models stored
# before musicatk 2.7.42 have only 'max_rhat', which is plotted instead.
.plot_chain_summaries <- function(per_chain, threshold, rhat_quantile,
                                  model_id) {
  per_chain$status <- .chain_status(per_chain)
  per_chain$chain <- factor(per_chain$chain, levels = per_chain$chain)
  has_rhat <- "rhat" %in% names(per_chain)
  rhat_label <- .rhat_label(if (has_rhat) rhat_quantile else 1)
  metrics <- c(
    "Mean log posterior" = "mean_lp",
    "Approximate marginal log likelihood" = "amlp",
    stats::setNames(if (has_rhat) "rhat" else "max_rhat", rhat_label),
    "Divergent transitions" = "n_divergent"
  )
  data <- .long_metrics(per_chain, metrics, c("chain", "status"))
  if (nrow(data) == 0) {
    stop("Model '", model_id, "' has no per-chain values to plot.")
  }
  p <- ggplot2::ggplot(data, ggplot2::aes(
    x = .data$chain, y = .data$value, colour = .data$status
  )) +
    ggplot2::geom_point(size = 2.5) +
    ggplot2::facet_wrap(~metric, scales = "free_y") +
    ggplot2::scale_x_discrete(drop = FALSE) +
    ggplot2::scale_colour_manual(values = .status_colors, name = "Status") +
    ggplot2::labs(x = "Chain", y = NULL)
  if (!is.null(threshold) && rhat_label %in% data$metric) {
    p <- p + .threshold_line(threshold, rhat_label, levels(data$metric))
  }
  return(p)
}

.plot_lp_trace <- function(lp_trace, per_chain, warmup) {
  status <- .chain_status(per_chain)
  data <- lp_trace
  data$status <- status[match(data$chain, per_chain$chain)]
  data$chain <- factor(data$chain)
  if (!warmup) {
    data <- data[!data$warmup, , drop = FALSE]
  }
  colors <- .discrete_colors(nlevels(data$chain))
  names(colors) <- levels(data$chain)
  p <- ggplot2::ggplot(data, ggplot2::aes(
    x = .data$iteration, y = .data$lp, group = .data$chain,
    colour = .data$chain, linewidth = .data$status
  ))
  if (warmup && any(data$warmup)) {
    p <- p + ggplot2::annotate(
      "rect", xmin = 0.5, xmax = max(data$iteration[data$warmup]) + 0.5,
      ymin = -Inf, ymax = Inf, fill = "grey90"
    )
  }
  p <- p + ggplot2::geom_line() +
    ggplot2::scale_colour_manual(values = colors, name = "Chain") +
    ggplot2::scale_linewidth_manual(
      values = c(kept = 0.7, "not kept" = 0.3, failed = 0.3),
      name = "Status"
    ) +
    ggplot2::labs(x = "Iteration", y = "Log posterior (lp__)")
  return(p)
}

# The group of each parameter name: the text before the first "[", as a
# factor with the groups motive() stores first, then any others in
# alphabetical order
.parameter_groups <- function(parameter) {
  group <- sub("\\[.*$", "", parameter)
  known <- c("signatures", "exposures", "activity", "mu", "sigma",
             "correlation", "epsilon")
  levels <- c(intersect(known, group), sort(setdiff(group, known)))
  return(factor(group, levels = levels))
}

.plot_parameter_diagnostics <- function(per_parameter, threshold,
                                        model_id) {
  per_parameter$group <- .parameter_groups(per_parameter$parameter)
  metrics <- c("Split R-hat" = "rhat", "Bulk ESS" = "ess_bulk",
               "Tail ESS" = "ess_tail")
  data <- .long_metrics(per_parameter, metrics, "group")
  if (nrow(data) == 0) {
    stop("Model '", model_id, "' has no per-parameter values to plot.")
  }
  p <- ggplot2::ggplot(data, ggplot2::aes(x = .data$group,
                                          y = .data$value)) +
    ggplot2::geom_boxplot(outlier.size = 0.8) +
    ggplot2::facet_wrap(~metric, scales = "free_y") +
    ggplot2::labs(x = NULL, y = NULL)
  rhat_label <- "Split R-hat"
  if (!is.null(threshold) && rhat_label %in% data$metric) {
    p <- p + .threshold_line(threshold, rhat_label, levels(data$metric))
  }
  return(p)
}

#' @title Plot the fit diagnostics of a multimodal model
#' @description Plots the diagnostics stored with a model fitted jointly on
#' several modalities, such as one from \code{\link{motive}} or
#' \code{\link{motet}}: a summary of each chain, the log posterior trace of
#' each chain, or R-hat and effective sample size by parameter group.
#' @details Each \code{type} draws one plot from
#' \code{\link{diagnostics}}:
#' \itemize{
#'   \item \code{"chains"}: each chain's mean log posterior, approximate
#'   marginal log likelihood, split R-hat and number of divergent
#'   transitions, coloured by whether the chain was kept, not kept or
#'   failed. The split R-hat is the percentile used for chain selection, by
#'   default the 99th over all parameters, and a dashed line marks the
#'   threshold it was compared to. For models fitted before musicatk 2.7.42
#'   it is the largest. Values a fit doesn't have are left out: for ADVI,
#'   only the approximate marginal log likelihood is shown.
#'   \item \code{"trace"}: the log posterior (\code{lp__}) at each
#'   iteration of each chain, with kept chains drawn thicker. Chains that
#'   stay apart have settled in different modes. Needs a NUTS fit from
#'   \code{\link{motive}} in musicatk 2.7.40 or later, or from
#'   \code{\link{motet}}.
#'   \item \code{"parameters"}: split R-hat and bulk and tail effective
#'   sample sizes of the kept draws, as a boxplot for each group of
#'   parameters (signatures, exposures or activities, \code{mu},
#'   \code{sigma}, correlation and, for \code{\link{motet}},
#'   \code{epsilon}). Needs a NUTS fit. For \code{\link{motet}}, only the
#'   processes the model stores are shown, as are warned about; the
#'   diagnostics of the processes it pruned stay in
#'   \code{diagnostics()$per_parameter}.
#' }
#' @param musica A \code{\linkS4class{musica}} object containing a
#' multimodal model.
#' @param model_id The ID of the multimodal model.
#' @param result_name Name of the result list entry containing the model.
#' Default \code{"result"}.
#' @param type The plot: \code{"chains"}, \code{"trace"} or
#' \code{"parameters"} (see Details). Default \code{"chains"}.
#' @param warmup For \code{type = "trace"}, if \code{TRUE} the warmup
#' iterations are shown too, on a grey background. Default \code{FALSE},
#' as early warmup values are often far lower than the rest.
#' @param text_size Size of the text. Default \code{10}.
#' @return A ggplot object.
#' @seealso \code{\link{motive}}, \code{\link{motet}},
#' \code{\link{diagnostics}}, \code{\link{get_multimodal}},
#' \code{\link{plot_correlation}}
#' @export
#' @examples
#' \donttest{
#' data(musica)
#' # Fit two SBS96 signatures with a short NUTS run
#' musica <- motive(musica,
#'   modality = "SBS96", num_signatures = 2, chains = 2,
#'   iter_warmup = 100, iter_sampling = 100, verbose = FALSE
#' )
#' # Summaries of each chain
#' plot_diagnostics(musica, "motive_2")
#' # The log posterior trace of each chain
#' plot_diagnostics(musica, "motive_2", type = "trace")
#' # R-hat and effective sample size by parameter group
#' plot_diagnostics(musica, "motive_2", type = "parameters")
#' }
plot_diagnostics <- function(musica, model_id, result_name = "result",
                             type = c("chains", "trace", "parameters"),
                             warmup = FALSE, text_size = 10) {
  joint <- get_multimodal(musica, result_name, model_id)
  type <- match.arg(type)
  .check_flag(warmup, "warmup")
  .check_text_size(text_size)
  diagnostics <- diagnostics(joint)
  per_chain <- diagnostics$per_chain
  if (is.null(per_chain)) {
    stop("Model '", model_id, "' has no diagnostics to plot.")
  }
  threshold <- .rhat_threshold(joint)

  if (type == "chains") {
    p <- .plot_chain_summaries(per_chain, threshold,
                               fit_settings(joint)$control$rhat_quantile,
                               model_id)
  } else if (type == "trace") {
    if (is.null(diagnostics$lp_trace)) {
      stop(
        "Model '", model_id, "' has no lp__ trace. It is stored by ",
        "motive() in musicatk 2.7.40 or later and by motet(), with ",
        "algorithm = \"nuts\"."
      )
    }
    p <- .plot_lp_trace(diagnostics$lp_trace, per_chain, warmup)
  } else {
    if (is.null(diagnostics$per_parameter)) {
      stop(
        "Model '", model_id, "' has no per-parameter diagnostics; ",
        "motive() and motet() compute them for NUTS fits only."
      )
    }
    per_parameter <- diagnostics$per_parameter
    # A motet() model's table also covers the processes it pruned
    if (!is.null(per_parameter$stored)) {
      per_parameter <- per_parameter[per_parameter$stored, ]
    }
    p <- .plot_parameter_diagnostics(per_parameter, threshold, model_id)
  }
  p <- .gg_default_theme(p, text_size)
  if (type == "parameters") {
    p <- p + ggplot2::theme(
      axis.text.x = ggplot2::element_text(angle = 45, hjust = 1)
    )
  }
  return(p)
}
