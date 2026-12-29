# MOTET: mutational processes shared by several modalities, each with one
# activity per sample and one signature in each modality it touches, fitted
# with Stan (ADR 0007). The Stan model is inst/stan/motet.stan. This file
# holds what is specific to MOTET; running Stan, alignment, chain selection
# and summaries are in multimodal_inference_MCMC.R.

# Priors -------------------------------------------------------------------

# The default Dirichlet concentration of a process's split between modalities
.motet_theta_default <- 2

#' Set the priors of the MOTET model
#'
#' Creates the priors used by \code{\link{motet}}. The defaults suit most
#' data.
#'
#' MOTET's priors are:
#' \itemize{
#'   \item each process's signature in a modality follows a Dirichlet
#'   distribution with concentration \code{alpha} (one value per motif). An
#'   \code{alpha} below 1 favours sparse signatures, with a few motifs
#'   carrying most of the weight;
#'   \item the mean activity \code{mu} of each process follows an
#'   inverse-Gamma distribution (shape, scale);
#'   \item the coefficient of variation \code{sigma} of each process's
#'   activities follows a Gamma distribution (shape, rate). Together with
#'   \code{mu} it shrinks processes that the data don't support towards zero;
#'   \item the correlation of the log activities of all processes follows an
#'   LKJ distribution with shape \code{lkj};
#'   \item the split of each process between the modalities, \code{epsilon},
#'   follows a Dirichlet distribution with concentration \code{theta}. It
#'   controls how readily a process spreads across modalities: the default,
#'   2, mildly favours spreading, and values below 1 favour processes that
#'   belong to one modality.
#' }
#'
#' When \code{mu} is \code{NULL}, its prior depends on the \code{offset}
#' argument of \code{\link{motet}}. With the offset, activities are measured
#' relative to each sample's number of mutations, and the prior has shape 2
#' and a median of 1 divided by the number of processes, an even split.
#' Without it, the prior is tuned from the data: the inverse-Gamma
#' distribution whose 25\%, 50\% and 75\% quantiles best match those of each
#' sample's number of mutations, over all modalities, divided by the number of
#' processes.
#'
#' @param alpha Concentration of the Dirichlet prior of the signatures.
#' \code{NULL} (the default) uses 0.5 for tables whose name starts with
#' \code{"SBS"} and 0.25 for other tables. Otherwise one positive number for
#' every modality, or a list named by modality whose entries are one
#' positive number or one per motif. Modalities missing from the list get
#' the default.
#' @param mu Shape and scale of the inverse-Gamma prior of the mean activity
#' of each process: two positive numbers, \code{c(shape, scale)}, or
#' \code{NULL} (the default) to set them as described in Details.
#' @param sigma Shape and rate of the Gamma prior of the coefficient of
#' variation of each process's activities: two positive numbers. Default
#' \code{c(shape = 3, rate = 3)}.
#' @param lkj Shape of the LKJ prior of the correlation of the log
#' activities: one positive number. Values below 1 favour stronger
#' correlations. Default \code{0.5}.
#' @param theta Concentration of the Dirichlet prior of each process's split
#' between modalities: one positive number for every modality, or positive
#' numbers named by modality. Modalities missing from a named vector get the
#' default. Default \code{2}.
#' @return A list with the entries \code{alpha}, \code{mu}, \code{sigma},
#' \code{lkj} and \code{theta}, to pass to \code{\link{motet}}.
#' @seealso \code{\link{motet}}, \code{\link{motet_pruning}}
#' @export
#' @examples
#' # The default priors
#' motet_priors()
#' # Favour processes that belong to one modality
#' motet_priors(theta = 0.5)
#' # Less sparse signatures in every modality
#' motet_priors(alpha = 1)
motet_priors <- function(alpha = NULL, mu = NULL,
                         sigma = c(shape = 3, rate = 3), lkj = 0.5,
                         theta = 2) {
  .check_alpha(alpha)
  if (!is.null(mu)) {
    mu <- .prior_pair(mu, c("shape", "scale"), "'mu' must be NULL or two ")
  }
  sigma <- .prior_pair(sigma, c("shape", "rate"), "'sigma' must be two ")
  if (!.is_positive_number(lkj)) {
    stop("'lkj' must be one positive number.")
  }
  theta_ok <- .is_positive_numbers(theta) &&
    if (is.null(names(theta))) {
      length(theta) == 1
    } else {
      .is_unique_strings(names(theta))
    }
  if (!theta_ok) {
    stop(
      "'theta' must be one positive number, or positive numbers named by ",
      "modality."
    )
  }
  return(list(alpha = alpha, mu = mu, sigma = sigma, lkj = lkj,
              theta = theta))
}

# 'x', the prior that should be two positive numbers called 'names': given in
# either order when it is named, and taken in order when it isn't. 'problem'
# starts the error message, which ends with the names.
.prior_pair <- function(x, names, problem) {
  given <- base::names(x)
  if (!.is_positive_numbers(x, n = 2) ||
        (!is.null(given) && !setequal(given, names))) {
    stop(problem, "positive numbers (", paste(names, collapse = ", "), ").")
  }
  if (!is.null(given)) {
    x <- x[names]
  }
  return(stats::setNames(as.numeric(x), names))
}

# The priors of 'priors' (from motet_priors()) for the fitted tables 'counts'
# (motifs x samples, named by modality) and 'k' processes: 'alpha' (a list
# named by modality of one value per motif), 'mu' (shape, scale), 'sigma'
# (shape, rate), 'lkj' and 'theta' (named by modality)
.motet_resolve_priors <- function(priors, counts, k, offset) {
  modalities <- names(counts)
  if (is.list(priors$alpha)) {
    .stop_on_unfitted(names(priors$alpha), "alpha", modalities)
  }
  .stop_on_unfitted(names(priors$theta), "theta", modalities)

  theta <- stats::setNames(rep(.motet_theta_default, length(modalities)),
                           modalities)
  if (is.null(names(priors$theta))) {
    theta[] <- priors$theta
  } else {
    theta[names(priors$theta)] <- priors$theta
  }
  mu <- priors$mu
  if (is.null(mu) && offset) {
    # Median 1/k: with the offset, the mean activities add up to about 1. No
    # data are used, as each sample's total divided by its offset is 1. The
    # variance is infinite at shape 2, so processes can still be shrunk away.
    mu <- c(shape = 2, scale = stats::qgamma(0.5, 2) / k)
  } else if (is.null(mu)) {
    totals <- Reduce(`+`, lapply(counts, colSums))
    mu <- .tune_mu(totals / k, what = "",
                   hint = "motet_priors(mu = c(shape, scale))")
  }
  return(list(alpha = .resolve_alpha(priors$alpha, counts), mu = mu,
              sigma = priors$sigma, lkj = priors$lkj, theta = theta))
}

# Data ---------------------------------------------------------------------

# The data list for inst/stan/motet.stan from 'counts' (motifs x samples
# tables named by modality, same samples), 'k' processes and resolved priors
.motet_stan_data <- function(counts, k, priors, offset) {
  modalities <- names(counts)
  coverage <- if (offset) {
    unname(Reduce(`+`, lapply(counts, colSums)))
  } else {
    rep(1, ncol(counts[[1]]))
  }
  return(list(
    M = length(modalities),
    N = ncol(counts[[1]]),
    K = as.integer(k),
    D = vapply(counts, nrow, integer(1), USE.NAMES = FALSE),
    alpha = unlist(priors$alpha[modalities], use.names = FALSE),
    theta = unname(priors$theta[modalities]),
    m0 = priors$mu[["shape"]], m1 = priors$mu[["scale"]],
    s0 = priors$sigma[["shape"]], s1 = priors$sigma[["rate"]],
    r0 = priors$lkj, coverage = coverage,
    counts = as.integer(unlist(lapply(counts, as.vector), use.names = FALSE)),
    use_jacobian = 1L
  ))
}

# Initial values of each chain: the identity correlation, and 'mu' at its
# prior median with one jitter per chain. rstan draws the other parameters at
# random.
.motet_inits <- function(priors, k, chains, seed) {
  median <- priors$mu[["scale"]] / stats::qgamma(0.5, priors$mu[["shape"]])
  withr::with_seed(seed, lapply(seq_len(chains), function(i) {
    list(L = diag(k), mu = rep(median * exp(stats::runif(1, -0.5, 0.5)), k))
  }))
}

# Chains -------------------------------------------------------------------

# A chain from 'values', a draws x quantities matrix of one chain or ADVI run
# with rstan's column names (psi[q], epsilon[k,m], lambda[k,n], mu[k],
# sigma[k], correlation[j,k], log_lik and lp__), for 'k' processes. 'motifs'
# is a list of motif names named by modality, and 'samples' are the samples
# fitted. The modality exposures are left out, as they follow from 'activity'
# and 'epsilon' (see .motet_exposures()) and would take several times the
# memory of the rest.
.motet_chain_from_values <- function(values, k, motifs, samples,
                                     has_lp = TRUE) {
  modalities <- names(motifs)
  processes <- paste0("MP", seq_len(k))
  # The draws of one Stan parameter, with its dimensions named
  draws_of <- function(name, ...) {
    names <- list(...)
    columns <- do.call(.value_columns, c(list(values, name),
                                         lapply(unname(names), seq_along)))
    array(columns, c(nrow(values), lengths(names)), c(list(NULL), names))
  }
  names <- lapply(motifs, function(x) processes)
  return(list(
    lp = if (has_lp) values[, "lp__"] else rep(NA_real_, nrow(values)),
    log_lik = values[, "log_lik"],
    signatures = .signature_draws(values, motifs, names),
    joint = list(
      correlation = draws_of("correlation", processes, processes),
      mu = draws_of("mu", processes), sigma = draws_of("sigma", processes),
      epsilon = draws_of("epsilon", processes, modalities),
      activity = draws_of("lambda", processes, samples)
    ),
    square = "correlation"
  ))
}

# The matcher (see multimodal_inference_MCMC.R) of MOTET: processes are
# matched one to one, with the same permutation in every modality. The
# similarity of two processes is the cosine similarity of their signatures
# in each modality, weighted by the share of the reference process's
# mutations in that modality, and 'score' is the mean similarity of the
# matched processes, weighted by the reference's activity. A signature that
# the data don't support (a process that hardly touches a modality, or has
# hardly any activity) comes from the prior and rarely matches, so it must
# not count as much as the others.
.motet_matcher <- function(reference, estimate) {
  modalities <- names(reference$signatures)
  epsilon <- reference$joint$epsilon
  similarity <- Reduce(`+`, lapply(modalities, function(modality) {
    cosine <- .cosine(reference$signatures[[modality]],
                      estimate$signatures[[modality]])
    cosine[!is.finite(cosine)] <- 0
    epsilon[, modality] * cosine
  }))
  permutation <- as.integer(clue::solve_LSAP(similarity, maximum = TRUE))
  matched <- similarity[cbind(seq_along(permutation), permutation)]
  weight <- rowSums(reference$joint$activity)
  return(list(
    permutations = lapply(stats::setNames(nm = modalities),
                          function(modality) permutation),
    joint = permutation,
    score = sum(weight * matched) / sum(weight)
  ))
}

# The 'exposures' of a chain: the activity of each process times its share
# of each modality, in every draw. The mean of the products isn't the product
# of the means.
.motet_exposures <- function(chain) {
  activity <- chain$joint$activity
  epsilon <- chain$joint$epsilon
  lapply(stats::setNames(nm = dimnames(epsilon)[[3]]), function(modality) {
    # epsilon[, , modality] (draws x processes) is recycled over the samples
    activity * as.vector(epsilon[, , modality])
  })
}

# Pruning ------------------------------------------------------------------

#' Set the rule that drops unused processes from a MOTET model
#'
#' Creates the thresholds that \code{\link{motet}} uses to decide which
#' processes are stored. It is usual to fit more processes than the data
#' support; the ones that aren't needed end up with hardly any mutations and
#' are left out of the stored model.
#'
#' The rule is applied to each process in each modality, on the posterior
#' mean exposures. A process's share is its exposure in a sample divided by
#' the exposures of all processes in that sample and modality. The process is
#' kept in the modality when either
#' \itemize{
#'   \item its mean share over all samples is at least
#'   \code{min_contribution}, so it is present broadly; or
#'   \item its share is at least \code{peak_contribution} in one or more
#'   samples where it has at least \code{min_count} mutations, so it matters
#'   to a few samples.
#' }
#' A process that is kept in no modality is dropped from the model. If no
#' process passes in a modality, the one with the largest mean share is kept
#' there, with a warning.
#'
#' @param min_contribution Smallest mean share: one number between 0 and 1.
#' Default \code{0.001}.
#' @param peak_contribution Smallest share in a single sample: one number
#' between 0 and 1. Default \code{0.1}.
#' @param min_count Smallest number of mutations (exposure) of a process in a
#' sample for its share there to count towards \code{peak_contribution}: one
#' number that is not negative. Default \code{10}.
#' @return A list with the entries \code{min_contribution},
#' \code{peak_contribution} and \code{min_count}, to pass to
#' \code{\link{motet}}.
#' @seealso \code{\link{motet}}, \code{\link{motet_priors}}
#' @export
#' @examples
#' # The default thresholds
#' motet_pruning()
#' # Keep only processes with at least 1% of the mutations on average, or 20%
#' # in some sample
#' motet_pruning(min_contribution = 0.01, peak_contribution = 0.2)
#' # Keep every process
#' motet_pruning(min_contribution = 0)
motet_pruning <- function(min_contribution = 0.001, peak_contribution = 0.1,
                          min_count = 10) {
  is_number <- function(x) {
    is.numeric(x) && length(x) == 1 && is.finite(x) && x >= 0
  }
  shares <- list(min_contribution = min_contribution,
                 peak_contribution = peak_contribution)
  for (arg in names(shares)) {
    if (!is_number(shares[[arg]]) || shares[[arg]] > 1) {
      stop("'", arg, "' must be one number between 0 and 1.")
    }
  }
  if (!is_number(min_count)) {
    stop("'min_count' must be one number that is not negative.")
  }
  return(c(shares, list(min_count = min_count)))
}

# The contribution of each process to one modality, from its posterior mean
# 'exposure' (processes x samples): the columns 'mean_share', 'peak_share' and
# 'peak_count' of diagnostics$pruning, and whether the process passes
.motet_contribution <- function(exposure, pruning) {
  totals <- colSums(exposure)
  share <- sweep(exposure, 2, totals, "/")
  share[, totals == 0] <- 0
  # Shares in samples with enough mutations of the process
  eligible <- share
  eligible[exposure < pruning$min_count] <- 0
  peak <- max.col(eligible, ties.method = "first")
  at_peak <- cbind(seq_along(peak), peak)
  peak_count <- exposure[at_peak]
  peak_count[eligible[at_peak] == 0] <- NA_real_
  contribution <- data.frame(mean_share = rowMeans(share),
                             peak_share = eligible[at_peak],
                             peak_count = peak_count, row.names = NULL)
  # A peak counts only in a sample with enough mutations of the process
  has_peak <- !is.na(contribution$peak_count) &
    contribution$peak_share >= pruning$peak_contribution
  contribution$kept <-
    contribution$mean_share >= pruning$min_contribution | has_peak
  return(contribution)
}

# Apply the thresholds 'pruning' (from motet_pruning()) to the posterior mean
# 'exposures' (processes x samples, named by modality). 'epsilon' (processes x
# modalities) is only recorded. Returns 'kept' (processes x modalities, TRUE
# where the process is stored), 'processes' (the fitted numbers of the stored
# processes, which are renumbered in that order) and 'pruning' (the table
# diagnostics$pruning, with one row per process and modality).
.motet_prune <- function(exposures, epsilon, pruning, verbose = TRUE) {
  modalities <- names(exposures)
  n_processes <- nrow(epsilon)
  contributions <- lapply(exposures, .motet_contribution, pruning = pruning)
  kept <- vapply(contributions, `[[`, logical(n_processes), "kept")
  # A model needs at least one process in each modality
  rescued <- vapply(contributions, function(x) which.max(x$mean_share),
                    integer(1))[colSums(kept) == 0]
  kept[cbind(rescued, match(names(rescued), modalities))] <- TRUE

  processes <- which(rowSums(kept) > 0)
  labels <- rep(NA_character_, n_processes)
  labels[processes] <- paste0("MP", seq_along(processes))
  for (modality in names(rescued)) {
    warning(
      "Every process fell below the pruning thresholds in modality '",
      modality, "'; its strongest process '", labels[rescued[[modality]]],
      "' was kept so that the modality is not empty.", call. = FALSE
    )
  }
  dropped <- setdiff(seq_len(n_processes), processes)
  if (length(dropped) > 0 && verbose) {
    message(
      length(dropped), " of ", n_processes, " processes contributed too ",
      "little to any modality and were dropped: ",
      .head_items(paste0("MP", dropped), end = "."),
      " The others were renumbered from MP1; see diagnostics()$pruning."
    )
  }

  table <- do.call(rbind, lapply(modalities, function(modality) {
    data.frame(
      process = seq_len(n_processes), label = labels, modality = modality,
      epsilon = unname(epsilon[, modality]),
      contributions[[modality]][, c("mean_share", "peak_share",
                                    "peak_count")],
      kept = unname(kept[, modality]),
      dropped_process = seq_len(n_processes) %in% dropped,
      stringsAsFactors = FALSE
    )
  }))
  table <- table[order(table$process), ]
  rownames(table) <- NULL
  return(list(kept = kept, processes = processes, pruning = table))
}

# 'chain', one chain or the pooled one, with only the processes of 'kept' (from
# .motet_prune()): the joint parameters keep every process that is stored in
# some modality, and each modality its own. The processes are renumbered
# MP1, MP2, ... in fitted order.
.motet_restrict <- function(chain, kept) {
  processes <- which(rowSums(kept) > 0)
  labels <- paste0("MP", seq_along(processes))
  for (modality in names(chain$signatures)) {
    own <- which(kept[, modality])
    own_labels <- labels[match(own, processes)]
    signatures <- chain$signatures[[modality]][, , own, drop = FALSE]
    dimnames(signatures)[[3]] <- own_labels
    chain$signatures[[modality]] <- signatures
    if (!is.null(chain$exposures)) {
      exposures <- chain$exposures[[modality]][, own, , drop = FALSE]
      dimnames(exposures)[[2]] <- own_labels
      chain$exposures[[modality]] <- exposures
    }
  }
  for (name in names(chain$joint)) {
    draws <- chain$joint[[name]]
    if (name %in% chain$square) {
      draws <- draws[, processes, processes, drop = FALSE]
      dimnames(draws)[[3]] <- labels
    } else if (length(dim(draws)) == 3) {
      draws <- draws[, processes, , drop = FALSE]
    } else {
      draws <- draws[, processes, drop = FALSE]
    }
    dimnames(draws)[[2]] <- labels
    chain$joint[[name]] <- draws
  }
  return(chain)
}

# Argument checks ----------------------------------------------------------

# Check the arguments that motive() doesn't have
.motet_check_inputs <- function(musica, modality, num_processes, offset) {
  .check_tables(musica, modality)
  if (length(modality) < 2) {
    stop("'modality' must name at least two count tables: MOTET divides ",
         "each process between modalities.")
  }
  if (!.is_count(num_processes) || num_processes < 2) {
    stop("'num_processes' must be one whole number of at least 2.")
  }
  .check_flag(offset, "offset")
}

# motet() ------------------------------------------------------------------

# Store a MOTET model in 'musica'. 'counts' are the fitted tables, 'summary'
# comes from .multimodal_summaries() and 'pooled' is the pooled chain, or NULL
# when the draws aren't kept.
.motet_store <- function(musica, result_name, model_id, counts, summary,
                         diagnostics, fit_settings, pooled, overwrite) {
  modalities <- names(counts)
  labels <- lapply(summary$signatures, colnames)
  signature_map <- data.frame(
    label = unlist(labels, use.names = FALSE),
    modality = rep(modalities, lengths(labels)),
    signature = unlist(labels, use.names = FALSE), stringsAsFactors = FALSE
  )
  per_sample <- names(summary$parameters) == "activity"
  sample_parameters <- summary$parameters[per_sample]
  if (fit_settings$offset) {
    totals <- Reduce(`+`, lapply(counts, colSums))
    sample_parameters$coverage <- matrix(
      totals, nrow = 1, dimnames = list("coverage", names(totals))
    )
  }
  musica <- add_multimodal_result(musica, result_name, model_id,
    method = "motet", signatures = summary$signatures,
    exposures = summary$exposures, signature_map = signature_map,
    other_parameters = summary$parameters[!per_sample],
    sample_parameters = sample_parameters,
    credible_intervals = summary$intervals, diagnostics = diagnostics,
    fit_settings = fit_settings,
    draws = if (is.null(pooled)) {
      S4Vectors::SimpleList()
    } else {
      .multimodal_draws(pooled)
    },
    overwrite = overwrite
  )
  for (modality in modalities) {
    credible_intervals(musica, result_name, modality, model_id) <-
      summary$model_intervals[[modality]]
  }
  return(musica)
}

#' Discover mutational processes across modalities with MOTET
#'
#' Fits MOTET, a Bayesian model that discovers mutational processes that act
#' on several modalities at once, such as single base substitutions (SBS96),
#' double base substitutions (DBS78) and indels (IND83). Each process has one
#' activity in each sample, one signature in each modality it touches, and a
#' split that says how its mutations divide between the modalities. The model
#' is fitted with Stan, by Hamiltonian Monte Carlo (NUTS) or variational
#' inference (ADVI).
#'
#' @details
#' \strong{The model.} A process has a signature in every modality, a
#' probability distribution over that modality's motifs with a Dirichlet
#' prior. Its activity in a sample is the number of mutations it causes there
#' over all modalities, and its split between modalities (\code{epsilon})
#' adds up to 1. The expected number of mutations of the process in a modality
#' is the activity times the split, and the counts are Poisson. Activities
#' are log-normal and their correlation between processes is estimated. In
#' \code{\link{motive}}, by contrast, every modality has its own signatures,
#' which are linked only by the correlation of their exposures. Use
#' \code{motet} to find processes shared by the modalities, and
#' \code{motive} to study signatures of each modality that may be related.
#' The priors are set with \code{\link{motet_priors}}. All modalities must
#' have the same samples; samples with no mutations in any of them are left
#' out, with a message.
#'
#' \strong{The offset.} With \code{offset = TRUE}, each sample's activities
#' are modelled relative to its number of mutations over all fitted
#' modalities (its coverage), so that samples with many mutations don't
#' dominate the fit. A process's mean activity \code{mu} is then a share of a
#' sample's mutations, and the \code{mu} of all processes add up to about 1.
#' With \code{offset = FALSE}, \code{mu} is a number of mutations. The stored
#' activities and exposures are expected numbers of mutations either way.
#'
#' \strong{What the correlation means.} With the offset, the correlation is
#' one of log shares. The shares of a sample add up to about 1, so a process
#' can take a larger share only if others take a smaller one, which pulls the
#' correlations towards negative values, most of all with few processes. A
#' negative correlation from a model with the offset is therefore not by
#' itself evidence that two processes exclude each other. Without the offset,
#' differences between samples in their total number of mutations push all
#' correlations up instead.
#'
#' \strong{Number of processes and pruning.} \code{num_processes} can be set
#' higher than the number of processes expected, as the model shrinks those
#' the data don't support. After the fit, each process is kept only in the
#' modalities it contributes to, and processes that contribute to none are
#' dropped from the model, with a message. The rule is described and set in
#' \code{\link{motet_pruning}}. The processes that are left are named
#' \code{MP1}, \code{MP2}, ... in the order they were fitted. The table
#' \code{diagnostics()$pruning} has a row for each fitted process and
#' modality, with its share of the mutations and whether it was kept;
#' its column \code{process} is the number of the process in the fit and
#' \code{label} its name in the stored model. The mutations of pruned
#' processes aren't given to the others.
#'
#' \strong{Algorithms.} \code{"nuts"} samples the posterior with Stan's
#' No-U-Turn sampler; each chain gives \code{iter_sampling} draws after
#' \code{iter_warmup} warmup iterations. \code{"advi"} runs Stan's
#' automatic differentiation variational inference once per chain, from
#' different seeds, each giving \code{iter_sampling} draws from its
#' approximation. It is much faster, but it often converges to the wrong
#' signatures with models like this one, and its intervals are less reliable.
#' Use it only to explore quickly, and use NUTS for results.
#'
#' \strong{Chain selection.} Processes can switch labels between chains, and
#' chains can settle in different modes, so the draws of different chains
#' can't be pooled as they come. Within each NUTS chain, every draw's
#' processes are first matched one to one to those of the chain's draw with
#' the highest log posterior. With \code{chain_selection = "best"}, one chain
#' is kept, chosen as in \code{\link{motive}}: NUTS chains are left out when
#' the 99th percentile (\code{control$rhat_quantile}) of their split R-hats
#' exceeds \code{control$rhat_threshold}, and the others are ranked by their
#' mean log posterior and their approximate marginal likelihood (Pritchard et
#' al. 2000). For ADVI, the run with the highest approximate marginal
#' likelihood is kept. With \code{"pool"}, the other chains that agree with
#' the best one are aligned to it and pooled. Two chains agree when the mean
#' cosine similarity of their matched processes is at least
#' \code{control$pool_threshold}. The mean is weighted by the activity of the
#' processes and by their split between modalities, because a process with
#' hardly any mutations in a modality has no well-defined signature there.
#'
#' \strong{Results.} The result is stored as a multimodal model (see
#' \linkS4class{multimodal_model}) under \code{model_id}. Each modality's
#' signatures and exposures, the posterior means, are an ordinary model in
#' that modality, with credible intervals, so \code{\link{plot_signatures}},
#' \code{\link{plot_exposures}}, \code{\link{compare_cosmic_v3}} and other
#' functions work on them as usual. A process has the same name in every
#' modality. Exposures are expected numbers of mutations. The joint model,
#' from \code{\link{get_multimodal}}, holds:
#' \itemize{
#'   \item the correlation of the log activities (\code{correlation}), the
#'   mean activity (\code{mu}) and coefficient of variation (\code{sigma}) of
#'   each process, and its split between modalities (\code{epsilon}), read
#'   with \code{\link{other_parameters}};
#'   \item the activity of each process in each sample (\code{activity}) and,
#'   with the offset, each sample's \code{coverage}, read with
#'   \code{\link{sample_parameters}};
#'   \item credible intervals (\code{\link{credible_intervals}});
#'   \item diagnostics per chain and per parameter, the log posterior trace of
#'   every chain, and the pruning table (\code{\link{diagnostics}});
#'   \item the settings and priors used (\code{\link{fit_settings}}).
#' }
#' \code{\link{plot_correlation}} and \code{\link{plot_diagnostics}} plot the
#' correlation and the diagnostics.
#'
#' \strong{Draws.} With \code{keep_draws = TRUE}, the aligned draws of the
#' kept chains are stored too, read with \code{\link{posterior_draws}}. They
#' can take hundreds of MB for hundreds of samples. \code{save_fit} saves
#' Stan's own output to a file instead, before any summary is made or any
#' process is pruned.
#'
#' @param musica A \linkS4class{musica} object.
#' @param modality The names of the count tables to fit jointly, at least
#' two, such as \code{c("SBS96", "DBS78", "IND83")}.
#' @param num_processes The number of processes to fit, at least 2.
#' @param algorithm \code{"nuts"} (Hamiltonian Monte Carlo) or
#' \code{"advi"} (variational inference). Default \code{"nuts"}.
#' @param result_name Name of the result list entry to store the model in.
#' Default \code{"result"}.
#' @param model_id Name of the model. Default \code{NULL}, which names it
#' after the number of processes, such as \code{"motet_10"}.
#' @param offset If \code{TRUE}, activities are modelled relative to each
#' sample's number of mutations. Default \code{TRUE}.
#' @param chains Number of NUTS chains or ADVI runs. Default \code{4}.
#' @param iter_warmup Number of NUTS warmup iterations per chain. Default
#' \code{1000}.
#' @param iter_sampling Number of draws per chain or ADVI run. Default
#' \code{1000}.
#' @param cores Number of NUTS chains run in parallel. Default \code{1}.
#' @param seed Seed for Stan and for the initial values. Default \code{1}.
#' @param priors The priors, from \code{\link{motet_priors}}. Default
#' \code{motet_priors()}.
#' @param pruning The rule for dropping unused processes, from
#' \code{\link{motet_pruning}}. Default \code{motet_pruning()}.
#' @param chain_selection \code{"best"} to keep the best chain, or
#' \code{"pool"} to pool the chains that agree with it. Default
#' \code{"best"}.
#' @param keep_draws If \code{TRUE}, the aligned draws of the kept chains
#' are stored with the model. Default \code{FALSE}.
#' @param save_fit The path of a new file to save Stan's output to with
#' \code{saveRDS()}: the \code{stanfit} for NUTS, or a list with one entry
#' per ADVI run (its \code{stanfit}, or the error if the run failed).
#' Default \code{NULL}, not saved.
#' @param control A named list of settings that replace the defaults, the
#' same ones as for \code{\link{motive}}: \code{adapt_delta = 0.9} and
#' \code{max_treedepth = 10} (NUTS), \code{rhat_threshold = 1.05},
#' \code{rhat_quantile = 0.99} and \code{pool_threshold = 0.9} (chain
#' selection), \code{probs = c(0.025, 0.975)} (credible intervals),
#' \code{advi_algorithm = "meanfield"} and \code{advi_iter = 10000} (ADVI).
#' @param overwrite If \code{TRUE}, a model already stored at
#' \code{model_id} is replaced. Default \code{FALSE}.
#' @param verbose If \code{TRUE}, Stan's progress and musicatk's messages
#' are shown. Default \code{TRUE}.
#' @return The \linkS4class{musica} object with the model added.
#' @references Sun et al. Characterizing Multimodal Mutational Processes in
#' Cancer Using MOTET. \emph{bioRxiv}.
#' \doi{10.64898/2026.11.12.765471}
#'
#' Pritchard JK, Stephens M, Donnelly P (2000). Inference of population
#' structure using multilocus genotype data. \emph{Genetics} 155, 945-959.
#' @seealso \code{\link{motet_priors}}, \code{\link{motet_pruning}},
#' \code{\link{motive}}, \code{\link{get_multimodal}},
#' \code{\link{plot_correlation}}
#' @export
#' @examples
#' data(dbs_musica)
#' # Fit two processes to the SBS96 and DBS78 tables with a short
#' # variational run
#' dbs_musica <- motet(dbs_musica,
#'   modality = c("SBS96", "DBS78"), num_processes = 2, algorithm = "advi",
#'   chains = 1, iter_sampling = 100, control = list(advi_iter = 2000),
#'   verbose = FALSE
#' )
#' # The joint model
#' joint <- get_multimodal(dbs_musica, "result", "motet_2")
#' joint
#' # How the mutations of each process divide between the modalities
#' other_parameters(joint, "epsilon")
#' # The signatures of the processes in the SBS96 modality
#' plot_signatures(dbs_musica, "motet_2", modality = "SBS96")
motet <- function(musica, modality, num_processes,
                  algorithm = c("nuts", "advi"), result_name = "result",
                  model_id = NULL, offset = TRUE, chains = 4,
                  iter_warmup = 1000, iter_sampling = 1000, cores = 1,
                  seed = 1, priors = motet_priors(),
                  pruning = motet_pruning(),
                  chain_selection = c("best", "pool"), keep_draws = FALSE,
                  save_fit = NULL, control = list(), overwrite = FALSE,
                  verbose = TRUE) {
  # Every argument is checked before anything is fitted
  .motet_check_inputs(musica, modality, num_processes, offset)
  k <- as.integer(num_processes)
  algorithm <- match.arg(algorithm)
  chain_selection <- match.arg(chain_selection)
  control <- .check_fit_settings(
    chains = chains, iter_warmup = iter_warmup, iter_sampling = iter_sampling,
    cores = cores, seed = seed, keep_draws = keep_draws,
    overwrite = overwrite, verbose = verbose, result_name = result_name,
    model_id = model_id, control = control, save_fit = save_fit,
    fitter = "motet"
  )
  priors <- .check_made_with(priors, "priors", motet_priors, "motet_priors")
  pruning <- .check_made_with(pruning, "pruning", motet_pruning,
                              "motet_pruning")
  if (is.null(model_id)) {
    model_id <- paste0("motet_", k)
  }
  musica <- .update_musica(musica)
  if (!overwrite) {
    # Stop now rather than after a long fit
    .stop_on_multimodal_conflicts(musica, result_name, model_id, modality)
  }

  # Data, priors and initial values
  count_tables <- lapply(stats::setNames(nm = modality), function(m) {
    .extract_count_table(musica, m)
  })
  aligned <- .align_counts(count_tables, sample_names(musica),
                           model = "MOTET", verbose = verbose)
  counts <- aligned$counts
  resolved <- .motet_resolve_priors(priors, counts, k, offset)
  data <- .motet_stan_data(counts, k, resolved, offset)
  inits <- .motet_inits(resolved, k, chains, seed)

  # Fit, then save Stan's output before anything else can fail
  start <- Sys.time()
  fits <- .stan_run(stanmodels$motet, data, algorithm, inits, chains,
                    iter_warmup, iter_sampling, cores, seed, control,
                    verbose)
  runtime <- as.numeric(difftime(Sys.time(), start, units = "secs"))
  if (!is.null(save_fit)) {
    .save_fits(fits, algorithm, save_fit)
  }

  # Draws, alignment and chain selection
  from_values <- function(values, has_lp) {
    .motet_chain_from_values(values, k, lapply(counts, rownames),
                             colnames(counts[[1]]), has_lp)
  }
  extracted <- .fit_chains(fits, algorithm, from_values, .motet_matcher,
                           control, chains, iter_warmup, iter_sampling)
  lp_trace <- extracted$lp_trace
  # The draws of every chain are no longer needed: free them, as they can
  # take hundreds of MB
  rm(fits)
  selected <- .select_chains(extracted$chains, extracted$per_chain,
                             algorithm, chain_selection, control,
                             .motet_matcher)
  rm(extracted)

  # Prune, then summarize what is left under its new labels
  pooled <- .pool_chains(selected$chains, selected$kept)
  pooled$exposures <- .motet_exposures(pooled)
  pruned <- .motet_prune(lapply(pooled$exposures, .mean_over_draws),
                         .mean_over_draws(pooled$joint$epsilon), pruning,
                         verbose)
  pooled <- .motet_restrict(pooled, pruned$kept)
  selected$chains <- lapply(selected$chains, .motet_restrict,
                            kept = pruned$kept)
  summary <- .multimodal_summaries(pooled, control$probs)
  diagnostics <- .multimodal_diagnostics(selected, algorithm, control,
                                         lp_trace)
  diagnostics$pruning <- pruned$pruning
  fit_settings <- list(
    engine = "stan", algorithm = algorithm, seed = seed, chains = chains,
    iter_warmup = iter_warmup, iter_sampling = iter_sampling,
    control = control, priors = resolved, pruning = pruning,
    chain_selection = chain_selection, offset = offset, num_processes = k,
    kept_processes = pruned$processes, kept_chains = selected$kept,
    dropped_samples = aligned$dropped, runtime = runtime,
    versions = .fit_versions()
  )
  .motet_store(musica, result_name, model_id, counts, summary, diagnostics,
               fit_settings, if (keep_draws) pooled else NULL, overwrite)
}
