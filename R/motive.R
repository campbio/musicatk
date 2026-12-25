# MOTIVE: mutational signatures discovered jointly across modalities, with
# exposures correlated across all of them, fitted with Stan (ADR 0007). The
# Stan model is inst/stan/motive.stan; draws, alignment, chain selection and
# summaries are in motive_inference.R.

# Priors -------------------------------------------------------------------

# TRUE when 'x' is one positive number
.is_positive_number <- function(x) {
  is.numeric(x) && length(x) == 1 && !is.na(x) && x > 0
}

# TRUE when 'x' is positive numbers, 'n' of them when 'n' is given
.is_positive_numbers <- function(x, n = NULL) {
  is.numeric(x) && length(x) >= 1 && (is.null(n) || length(x) == n) &&
    !anyNA(x) && all(x > 0)
}

# TRUE when 'x' is a non-empty list with unique, non-empty names
.is_named_list <- function(x) {
  is.list(x) && length(x) > 0 && !is.null(names(x)) &&
    .is_unique_strings(names(x))
}

# The default Gamma prior (shape, rate) of sigma
.motive_sigma_default <- c(shape = 3, rate = 3)

#' Set the priors of the MOTIVE model
#'
#' Creates the priors used by \code{\link{motive}}. Each one can be left at
#' its default, set once for every modality, or set per modality with a list
#' named by modality (count table names such as \code{"SBS96"}).
#'
#' MOTIVE's priors are:
#' \itemize{
#'   \item each signature of modality \emph{m} follows a Dirichlet
#'   distribution with concentration \code{alpha} (one value per motif);
#'   \item the mean exposure \code{mu} of each signature of modality
#'   \emph{m} follows an inverse-Gamma distribution (shape, scale);
#'   \item the coefficient of variation \code{sigma} of each signature's
#'   exposures follows a Gamma distribution (shape, rate);
#'   \item the correlation of the log exposures of all signatures follows
#'   an LKJ distribution with shape \code{lkj}.
#' }
#'
#' The defaults copy the research implementation of MOTIVE, apart from the
#' tuning of \code{mu}. An \code{alpha} below 1 favours sparse signatures,
#' with a few motifs carrying most of the weight. The defaults, 0.5 for
#' tables whose name starts with \code{"SBS"} and 0.25 for other tables, lie
#' near the concentration of a Dirichlet distribution fitted to the COSMIC
#' v3.6 signatures.
#'
#' When \code{mu} isn't given for a modality, its prior is tuned from the
#' data: the inverse-Gamma distribution whose 25\%, 50\% and 75\% quantiles
#' best match those of each sample's total number of mutations in that
#' modality divided by its number of signatures, a rough exposure per
#' signature.
#'
#' @param alpha Concentration of the Dirichlet prior of the signatures.
#' \code{NULL} (the default) uses 0.5 for tables whose name starts with
#' \code{"SBS"} and 0.25 for other tables. Otherwise one positive number for
#' every modality, or a list named by modality whose entries are one
#' positive number or one per motif. Modalities missing from the list get
#' the default.
#' @param mu Shape and scale of the inverse-Gamma prior of the mean exposure
#' of each signature. \code{NULL} (the default) tunes them from the data.
#' Otherwise a list named by modality of two positive numbers,
#' \code{c(shape, scale)}; modalities missing from the list are tuned.
#' @param sigma Shape and rate of the Gamma prior of the coefficient of
#' variation of each signature's exposures: two positive numbers for every
#' modality, or a list named by modality of them. Modalities missing from
#' the list get the default. Default \code{c(shape = 3, rate = 3)}.
#' @param lkj Shape of the LKJ prior of the correlation of the log
#' exposures: one positive number. Values below 1 favour stronger
#' correlations. Default \code{0.5}.
#' @return A list with the entries \code{alpha}, \code{mu}, \code{sigma} and
#' \code{lkj}, to pass to \code{\link{motive}}.
#' @seealso \code{\link{motive}}
#' @export
#' @examples
#' # The default priors
#' motive_priors()
#' # Less sparse signatures in every modality
#' motive_priors(alpha = 1)
#' # A fixed prior for the mean exposure of DBS78 signatures
#' motive_priors(mu = list(DBS78 = c(3, 100)))
motive_priors <- function(alpha = NULL, mu = NULL,
                          sigma = c(shape = 3, rate = 3), lkj = 0.5) {
  alpha_ok <- is.null(alpha) || .is_positive_number(alpha) ||
    (.is_named_list(alpha) &&
       all(vapply(alpha, .is_positive_numbers, logical(1))))
  if (!alpha_ok) {
    stop(
      "'alpha' must be NULL, one positive number, or a list named by ",
      "modality of positive numbers."
    )
  }
  mu_ok <- is.null(mu) || (.is_named_list(mu) &&
                             all(vapply(mu, .is_positive_numbers,
                                        logical(1), n = 2)))
  if (!mu_ok) {
    stop(
      "'mu' must be NULL or a list named by modality of two positive ",
      "numbers (shape, scale)."
    )
  }
  sigma_ok <- (!is.list(sigma) && .is_positive_numbers(sigma, n = 2)) ||
    (.is_named_list(sigma) &&
       all(vapply(sigma, .is_positive_numbers, logical(1), n = 2)))
  if (!sigma_ok) {
    stop(
      "'sigma' must be two positive numbers (shape, rate), or a list named ",
      "by modality of them."
    )
  }
  if (!.is_positive_number(lkj)) {
    stop("'lkj' must be one positive number.")
  }

  shape_scale <- function(x) stats::setNames(as.numeric(x), c("shape", "scale"))
  shape_rate <- function(x) stats::setNames(as.numeric(x), c("shape", "rate"))
  if (is.list(mu)) {
    mu <- lapply(mu, shape_scale)
  }
  sigma <- if (is.list(sigma)) lapply(sigma, shape_rate) else shape_rate(sigma)
  return(list(alpha = alpha, mu = mu, sigma = sigma, lkj = lkj))
}

# The priors of 'priors' (from motive_priors()) for each fitted modality:
# 'counts' is a list of motifs x samples tables named by modality, and 'k'
# the number of signatures of each, named by modality. Returns lists named
# by modality: 'alpha' (one value per motif), 'mu' (shape, scale) and
# 'sigma' (shape, rate), and 'lkj'.
.motive_resolve_priors <- function(priors, counts, k) {
  modalities <- names(counts)
  for (arg in c("alpha", "mu", "sigma")) {
    value <- priors[[arg]]
    if (is.list(value)) {
      unknown <- setdiff(names(value), modalities)
      if (length(unknown) > 0) {
        stop(
          "'", arg, "' has entries for modalities that are not fitted: ",
          .head_items(unknown, end = ".")
        )
      }
    }
  }

  alpha <- lapply(modalities, function(modality) {
    n_motifs <- nrow(counts[[modality]])
    value <- if (is.list(priors$alpha)) {
      priors$alpha[[modality]]
    } else {
      priors$alpha
    }
    if (is.null(value)) {
      value <- if (startsWith(modality, "SBS")) 0.5 else 0.25
    }
    if (length(value) == 1) {
      return(rep(value, n_motifs))
    }
    if (length(value) != n_motifs) {
      stop(
        "'alpha' for modality '", modality, "' must have one value or ",
        n_motifs, " values (one per motif)."
      )
    }
    return(as.numeric(value))
  })
  mu <- lapply(modalities, function(modality) {
    if (!is.null(priors$mu[[modality]])) {
      return(priors$mu[[modality]])
    }
    .motive_tune_mu(colSums(counts[[modality]]), k[[modality]], modality)
  })
  sigma <- lapply(modalities, function(modality) {
    if (!is.list(priors$sigma)) {
      return(priors$sigma)
    }
    if (is.null(priors$sigma[[modality]])) {
      return(.motive_sigma_default)
    }
    priors$sigma[[modality]]
  })
  names(alpha) <- names(mu) <- names(sigma) <- modalities
  return(list(alpha = alpha, mu = mu, sigma = sigma, lkj = priors$lkj))
}

# Shape and scale of an inverse-Gamma prior for the mean exposure of the
# signatures of 'modality', from each sample's total count 'totals' and the
# number of signatures 'k': the inverse-Gamma whose quartiles best match
# those of totals / k, by least squares (as the research code did, but on
# the exposure scale and optimized on the log scale)
.motive_tune_mu <- function(totals, k, modality) {
  fail <- function() {
    stop(
      "Could not tune the prior of 'mu' for modality '", modality, "'. ",
      "Set it with motive_priors(mu = list(", modality,
      " = c(shape, scale)))."
    )
  }
  x <- totals / k
  if (length(unique(x)) < 3) {
    fail()
  }
  p <- c(0.25, 0.5, 0.75)
  observed <- stats::quantile(x, p, names = FALSE)
  # Inverse-Gamma quantiles: scale / qgamma(1 - p, shape)
  ssr <- function(par) {
    sum((exp(par[2]) / stats::qgamma(1 - p, exp(par[1])) - observed)^2)
  }
  # Start where the inverse-Gamma's median is x's median
  start <- c(log(2), log(stats::median(x) * stats::qgamma(0.5, 2)))
  fit <- tryCatch(stats::optim(start, ssr, method = "BFGS"),
                  error = function(e) NULL)
  if (is.null(fit) || fit$convergence != 0 || !all(is.finite(fit$par))) {
    fail()
  }
  return(c(shape = exp(fit$par[1]), scale = exp(fit$par[2])))
}

# Data ---------------------------------------------------------------------

# Check that every table of 'tables' (motifs x samples, named by modality)
# holds counts of exactly the samples 'samples', put their columns in that
# order, and drop samples with no mutations in any table, with a message
# when 'verbose'. Returns list(counts, dropped).
.motive_align_counts <- function(tables, samples, verbose = TRUE) {
  for (modality in names(tables)) {
    table <- tables[[modality]]
    columns <- colnames(table)
    missing <- setdiff(samples, columns)
    extra <- setdiff(columns, samples)
    if (length(missing) > 0 || length(extra) > 0 ||
          anyDuplicated(columns) > 0) {
      stop(
        "The count table '", modality, "' doesn't have the same samples as ",
        "the musica object (missing: ",
        if (length(missing) > 0) .head_items(missing) else "none",
        "; extra: ",
        if (length(extra) > 0) .head_items(extra) else "none", ")."
      )
    }
    if (nrow(table) < 2) {
      stop("The count table '", modality, "' must have at least two motifs.")
    }
    if (anyNA(table) || any(table < 0) || any(table != round(table))) {
      stop("The count table '", modality, "' must hold non-negative whole ",
           "numbers.")
    }
    tables[[modality]] <- table[, samples, drop = FALSE]
  }

  totals <- Reduce(`+`, lapply(tables, colSums))
  dropped <- samples[totals == 0]
  if (length(dropped) > 0 && verbose) {
    message(
      length(dropped),
      if (length(dropped) == 1) " sample has" else " samples have",
      " no mutations in any fitted modality and ",
      if (length(dropped) == 1) "was" else "were", " dropped: ",
      .head_items(dropped, end = ".")
    )
  }
  keep <- samples[totals > 0]
  if (length(keep) < 2) {
    stop("MOTIVE needs at least two samples with mutations.")
  }
  tables <- lapply(tables, function(table) table[, keep, drop = FALSE])
  return(list(counts = tables, dropped = dropped))
}

# The data list for inst/stan/motive.stan from 'counts' (motifs x samples
# tables named by modality, same samples), 'k' (signatures per modality)
# and resolved priors. Arrays of size M are passed with as.array(), which
# rstan needs when M is 1.
.motive_stan_data <- function(counts, k, priors) {
  modalities <- names(counts)
  prior_values <- function(entry, name) {
    as.array(vapply(priors[[entry]][modalities], function(x) x[[name]],
                    numeric(1), USE.NAMES = FALSE))
  }
  return(list(
    M = length(modalities),
    N = ncol(counts[[1]]),
    K = as.array(as.integer(k[modalities])),
    D = as.array(vapply(counts, nrow, integer(1), USE.NAMES = FALSE)),
    alpha = unlist(priors$alpha[modalities], use.names = FALSE),
    m0 = prior_values("mu", "shape"),
    m1 = prior_values("mu", "scale"),
    s0 = prior_values("sigma", "shape"),
    s1 = prior_values("sigma", "rate"),
    r0 = priors$lkj,
    counts = as.integer(unlist(lapply(counts, as.vector), use.names = FALSE)),
    use_jacobian = 1L
  ))
}

# Running Stan -------------------------------------------------------------

# TRUE when 'x' is one whole number of at least 1
.is_count <- function(x) {
  is.numeric(x) && length(x) == 1 && !is.na(x) && x >= 1 && x == round(x)
}

# Defaults of motive()'s 'control' argument
.motive_control_defaults <- function() {
  list(adapt_delta = 0.9, max_treedepth = 10, rhat_threshold = 1.05,
       pool_threshold = 0.9, probs = c(0.025, 0.975),
       advi_algorithm = "meanfield", advi_iter = 10000)
}

# Names of the entries of 'control' (merged with the defaults) whose values
# are invalid
.invalid_control <- function(control) {
  whole <- .is_count
  in_range <- function(x, lower, upper) {
    is.numeric(x) && length(x) == 1 && !is.na(x) && x > lower && x <= upper
  }
  valid <- c(
    adapt_delta = in_range(control$adapt_delta, 0, 1) &&
      control$adapt_delta < 1,
    max_treedepth = whole(control$max_treedepth),
    rhat_threshold = in_range(control$rhat_threshold, 1 - 1e-12, Inf),
    pool_threshold = in_range(control$pool_threshold, 0, 1),
    probs = is.numeric(control$probs) && length(control$probs) == 2 &&
      !anyNA(control$probs) && all(control$probs >= 0 & control$probs <= 1) &&
      control$probs[1] < control$probs[2],
    advi_algorithm = .is_single_string(control$advi_algorithm) &&
      control$advi_algorithm %in% c("meanfield", "fullrank"),
    advi_iter = whole(control$advi_iter)
  )
  return(names(valid)[!valid])
}

# Initial values of each chain: the identity correlation (as in the research
# run) and 'mu' near each signature's prior median, with one jitter per
# chain. rstan draws the other parameters at random.
.motive_inits <- function(priors, k, chains, seed) {
  medians <- unlist(lapply(names(k), function(modality) {
    prior <- priors$mu[[modality]]
    rep(prior[["scale"]] / stats::qgamma(0.5, prior[["shape"]]),
        k[[modality]])
  }), use.names = FALSE)
  withr::with_seed(seed, lapply(seq_len(chains), function(i) {
    list(L = diag(length(medians)),
         mu = as.array(medians * exp(stats::runif(1, -0.5, 0.5))))
  }))
}

# rstan's R-hat, ESS and divergence warnings are computed across chains
# before their signatures are aligned, and count the constant diagonal of
# the correlation, so motive() reports its own diagnostics instead
.muffle_rstan_warnings <- function(expr) {
  pattern <- "R-hat|Effective Samples Size|divergent transitions|pairs\\(\\)"
  withCallingHandlers(expr, warning = function(w) {
    if (grepl(pattern, conditionMessage(w))) {
      invokeRestart("muffleWarning")
    }
  })
}

# Quantities left out of the saved draws, to keep fits small
.motive_excluded_pars <- c("Z", "psi_free", "L")

# Fit the model: one rstan::sampling() call for NUTS, or one rstan::vb() call
# per run for ADVI (a list of list(fit, seconds), 'fit' being the error when
# a run failed)
.motive_run <- function(data, algorithm, inits, chains, iter_warmup,
                        iter_sampling, cores, seed, control, verbose) {
  refresh <- if (verbose) {
    max(1, floor((iter_warmup + iter_sampling) / 10))
  } else {
    0
  }
  if (algorithm == "nuts") {
    return(.muffle_rstan_warnings(rstan::sampling(
      stanmodels$motive, data = data, chains = chains,
      iter = iter_warmup + iter_sampling, warmup = iter_warmup,
      cores = cores, seed = seed, init = inits,
      control = list(adapt_delta = control$adapt_delta,
                     max_treedepth = control$max_treedepth),
      pars = .motive_excluded_pars, include = FALSE, refresh = refresh,
      show_messages = verbose
    )))
  }
  lapply(seq_len(chains), function(i) {
    start <- Sys.time()
    fit <- tryCatch(.muffle_rstan_warnings(rstan::vb(
      stanmodels$motive, data = data, seed = seed + i - 1,
      init = inits[[i]], algorithm = control$advi_algorithm,
      iter = control$advi_iter, output_samples = iter_sampling,
      pars = .motive_excluded_pars, include = FALSE, refresh = refresh
    )), error = function(e) e)
    list(fit = fit,
         seconds = as.numeric(difftime(Sys.time(), start, units = "secs")))
  })
}

# A draws x quantities matrix from an iterations x chains x quantities array
.chain_values <- function(values, chain) {
  matrix(values[, chain, , drop = FALSE], nrow = dim(values)[1],
         dimnames = list(NULL, dimnames(values)[[3]]))
}

# The first columns of diagnostics$per_chain for NUTS: one row per chain
# 1..'chains'. 'returned' are the IDs of the chains that returned draws, and
# 'fit_chains', 'seconds' and 'sampler' (rstan's sampler parameters) are in
# that order. Chains that returned nothing are marked as failed.
.nuts_per_chain <- function(returned, chains, fit_chains, seconds, sampler,
                            max_treedepth) {
  per_chain <- data.frame(
    chain = seq_len(chains),
    status = "Sampling failed for this chain; see Stan's messages.",
    seconds = NA_real_, mean_lp = NA_real_, amlp = NA_real_,
    max_rhat = NA_real_, n_divergent = NA_real_, n_max_treedepth = NA_real_,
    stringsAsFactors = FALSE
  )
  per_chain$status[returned] <- "ok"
  per_chain$seconds[returned] <- seconds
  per_chain$mean_lp[returned] <- vapply(fit_chains, function(x) {
    mean(x$lp)
  }, numeric(1))
  per_chain$amlp[returned] <- vapply(fit_chains, function(x) {
    .amlp(x$log_lik)
  }, numeric(1))
  per_chain$max_rhat[returned] <- vapply(fit_chains, .chain_max_rhat,
                                         numeric(1))
  per_chain$n_divergent[returned] <- vapply(sampler, function(x) {
    sum(x[, "divergent__"])
  }, numeric(1))
  per_chain$n_max_treedepth[returned] <- vapply(sampler, function(x) {
    sum(x[, "treedepth__"] >= max_treedepth)
  }, numeric(1))
  return(per_chain)
}

# diagnostics$lp_trace for NUTS: lp__ at every iteration of every chain
# that returned draws, warmup included. 'returned' are Stan's chain IDs, in
# the order of the fit's chains.
.nuts_lp_trace <- function(fits, returned, iter_warmup) {
  lp <- rstan::get_logposterior(fits, inc_warmup = TRUE)
  traces <- lapply(seq_along(returned), function(i) {
    n <- length(lp[[i]])
    data.frame(
      chain = rep(returned[i], n), iteration = seq_len(n),
      warmup = seq_len(n) <= iter_warmup, lp = as.numeric(lp[[i]])
    )
  })
  trace <- do.call(rbind, traces)
  rownames(trace) <- NULL
  return(trace)
}

# The chains of a fit (NULL for failed ones), NUTS chains aligned within
# themselves, the first columns of diagnostics$per_chain, and for NUTS the
# lp__ trace
.motive_chains <- function(fits, algorithm, k, motifs, samples, control,
                           chains, iter_warmup, iter_sampling) {
  if (algorithm == "nuts") {
    values <- tryCatch(as.array(fits), error = function(e) NULL)
    if (is.null(values) || length(dim(values)) != 3 || dim(values)[1] == 0) {
      stop("Sampling failed for every chain; Stan returned no draws. See ",
           "Stan's messages above.")
    }
    # Stan's own chain IDs of the chains that returned draws: a chain that
    # failed is missing from the fit, and later chains must keep their IDs
    returned <- as.integer(vapply(fits@stan_args, function(x) x$chain_id,
                                  numeric(1)))
    if (length(returned) < chains) {
      warning(chains - length(returned), " of ", chains, " chains returned ",
              "no draws.", call. = FALSE)
    }
    fit_chains <- lapply(seq_along(returned), function(i) {
      .motive_chain_from_values(.chain_values(values, i), k, motifs, samples)
    })
    fit_chains <- lapply(fit_chains, .align_within_chain)
    sampler <- rstan::get_sampler_params(fits, inc_warmup = FALSE)
    per_chain <- .nuts_per_chain(
      returned, chains, fit_chains,
      seconds = unname(rowSums(rstan::get_elapsed_time(fits))),
      sampler = sampler, max_treedepth = control$max_treedepth
    )
    lp_trace <- .nuts_lp_trace(fits, returned, iter_warmup)
    placed <- vector("list", chains)
    placed[returned] <- fit_chains
    fit_chains <- placed
    return(list(chains = fit_chains, per_chain = per_chain,
                lp_trace = lp_trace))
  }

  fit_chains <- vector("list", length(fits))
  status <- character(length(fits))
  for (i in seq_along(fits)) {
    fit <- fits[[i]]$fit
    if (inherits(fit, "condition")) {
      status[i] <- conditionMessage(fit)
      next
    }
    values <- tryCatch(as.array(fit), error = function(e) NULL)
    if (is.null(values) || dim(values)[1] == 0) {
      status[i] <- "ADVI returned no draws; see Stan's messages."
      next
    }
    values <- .chain_values(values, 1)
    # Keep the last 'iter_sampling' draws, should rstan also return the
    # approximation's mean as a first row
    values <- values[utils::tail(seq_len(nrow(values)), iter_sampling), ,
                     drop = FALSE]
    fit_chains[[i]] <- .motive_chain_from_values(values, k, motifs, samples,
                                                 has_lp = FALSE)
    status[i] <- "ok"
  }
  if (!any(status == "ok")) {
    stop("No ADVI run returned draws. Stan's message for the first run: ",
         status[1])
  }
  per_chain <- data.frame(
    chain = seq_along(fits), status = status,
    seconds = vapply(fits, `[[`, numeric(1), "seconds"),
    mean_lp = NA_real_,
    amlp = vapply(fit_chains, function(x) {
      if (is.null(x)) NA_real_ else .amlp(x$log_lik)
    }, numeric(1)),
    max_rhat = NA_real_, n_divergent = NA_real_, n_max_treedepth = NA_real_,
    stringsAsFactors = FALSE
  )
  return(list(chains = fit_chains, per_chain = per_chain))
}

# Argument checks ----------------------------------------------------------

# Check motive()'s data arguments and return the number of signatures of
# each modality, named by modality
.motive_check_inputs <- function(musica, modality, num_signatures) {
  if (!methods::is(musica, "musica")) {
    stop("'musica' must be a musica object.")
  }
  table_names <- names(tables(musica))
  if (!is.character(modality) || length(modality) == 0 ||
        !.is_unique_strings(modality) || !all(modality %in% table_names)) {
    stop(
      "'modality' must be unique names of count tables in the musica ",
      "object. Tables: ",
      if (length(table_names) > 0) .head_items(table_names, end = ".") else
        "none."
    )
  }
  k_names <- names(num_signatures)
  k_ok <- is.numeric(num_signatures) && !anyNA(num_signatures) &&
    length(num_signatures) %in% c(1, length(modality)) &&
    all(num_signatures >= 1) && all(num_signatures == round(num_signatures))
  if (k_ok && !is.null(k_names)) {
    k_ok <- length(num_signatures) == length(modality) &&
      setequal(k_names, modality) && anyDuplicated(k_names) == 0
  }
  if (!k_ok) {
    stop(
      "'num_signatures' must be whole numbers of at least 1: one for all ",
      "modalities, or one per modality (named by modality, if named)."
    )
  }
  k <- if (is.null(k_names)) {
    rep(num_signatures, length.out = length(modality))
  } else {
    num_signatures[modality]
  }
  return(stats::setNames(as.integer(k), modality))
}

# Check motive()'s settings. Returns the priors, checked again with
# motive_priors(), and 'control' merged with its defaults.
.motive_check_settings <- function(chains, iter_warmup, iter_sampling, cores,
                                   seed, keep_draws, overwrite, verbose,
                                   result_name, model_id, priors, control,
                                   save_fit) {
  counts_args <- list(chains = chains, iter_warmup = iter_warmup,
                      iter_sampling = iter_sampling, cores = cores)
  for (arg in names(counts_args)) {
    if (!.is_count(counts_args[[arg]])) {
      stop("'", arg, "' must be one whole number of at least 1.")
    }
  }
  # Stan needs a non-negative 32-bit seed; ADVI run i uses seed + i - 1
  max_seed <- .Machine$integer.max - chains + 1
  if (!is.numeric(seed) || length(seed) != 1 || is.na(seed) ||
        seed != round(seed) || seed < 0 || seed > max_seed) {
    stop("'seed' must be one whole number from 0 to ", max_seed, ".")
  }
  flags <- list(keep_draws = keep_draws, overwrite = overwrite,
                verbose = verbose)
  for (arg in names(flags)) {
    if (!isTRUE(flags[[arg]]) && !isFALSE(flags[[arg]])) {
      stop("'", arg, "' must be TRUE or FALSE.")
    }
  }
  if (!.is_single_string(result_name)) {
    stop("'result_name' must be a single non-empty string.")
  }
  if (!is.null(model_id) && !.is_single_string(model_id)) {
    stop("'model_id' must be NULL or a single non-empty string.")
  }
  if (!is.null(save_fit) &&
        (!.is_single_string(save_fit) || !dir.exists(dirname(save_fit)) ||
           file.exists(save_fit))) {
    stop("'save_fit' must be the path of a new file in an existing ",
         "directory.")
  }
  return(list(priors = .motive_check_priors(priors),
              control = .motive_check_control(control)))
}

# 'priors' checked again with motive_priors(), in case the list was edited
# by hand
.motive_check_priors <- function(priors) {
  if (!is.list(priors) ||
        !identical(names(priors), c("alpha", "mu", "sigma", "lkj"))) {
    stop("'priors' must be made with motive_priors().")
  }
  tryCatch(do.call(motive_priors, priors), error = function(e) {
    stop("'priors' must be made with motive_priors(): ", conditionMessage(e),
         call. = FALSE)
  })
}

# 'control' merged with its defaults, after checking its names and values
.motive_check_control <- function(control) {
  defaults <- .motive_control_defaults()
  if (!is.list(control) ||
        (length(control) > 0 && !.all_named(control)) ||
        !all(names(control) %in% names(defaults))) {
    unknown <- setdiff(names(control), names(defaults))
    stop(
      "Unknown 'control' entries: ",
      if (length(unknown) > 0) .head_items(unknown) else "unnamed entries",
      ". Valid entries: ", paste(names(defaults), collapse = ", "), "."
    )
  }
  control <- utils::modifyList(defaults, control)
  invalid <- .invalid_control(control)
  if (length(invalid) > 0) {
    stop("Invalid 'control' entries: ", paste(invalid, collapse = ", "),
         ". See ?motive for the valid values.")
  }
  return(control)
}

# Results ------------------------------------------------------------------

# diagnostics$per_chain, and for NUTS diagnostics$per_parameter and
# diagnostics$lp_trace, from the selected chains; warns about divergences
# and high R-hat in the kept draws
.motive_diagnostics <- function(selected, algorithm, control,
                                lp_trace = NULL) {
  per_chain <- selected$per_chain[, c(
    "chain", "status", "seconds", "mean_lp", "amlp", "max_rhat",
    "n_divergent", "n_max_treedepth", "borda", "agrees", "kept", "reference"
  )]
  rownames(per_chain) <- NULL
  diagnostics <- list(per_chain = per_chain)
  if (algorithm != "nuts") {
    return(diagnostics)
  }
  diagnostics$per_parameter <- .per_parameter(selected$chains)
  diagnostics$lp_trace <- lp_trace
  divergent <- sum(per_chain$n_divergent[per_chain$kept])
  if (divergent > 0) {
    warning(divergent, " divergent transitions in the kept chains. ",
            "Consider raising control$adapt_delta.", call. = FALSE)
  }
  high_rhat <- sum(diagnostics$per_parameter$rhat > control$rhat_threshold,
                   na.rm = TRUE)
  if (high_rhat > 0) {
    warning(high_rhat, " parameters have R-hat above ",
            control$rhat_threshold, " in the kept draws.", call. = FALSE)
  }
  return(diagnostics)
}

# The draws slot (ADR 0008) from a pooled chain
.motive_draws <- function(pooled) {
  modality_draws <- lapply(names(pooled$signatures), function(m) {
    S4Vectors::SimpleList(list(signatures = pooled$signatures[[m]],
                               exposures = pooled$exposures[[m]]))
  })
  names(modality_draws) <- names(pooled$signatures)
  S4Vectors::SimpleList(list(
    chain = pooled$chain,
    joint = S4Vectors::SimpleList(pooled[c("correlation", "mu", "sigma")]),
    modality = S4Vectors::SimpleList(modality_draws)
  ))
}

# Versions of musicatk and of the Stan interface used, for fit_settings
.motive_versions <- function() {
  c(musicatk = as.character(utils::packageVersion("musicatk")),
    rstan = as.character(utils::packageVersion("rstan")),
    StanHeaders = as.character(utils::packageVersion("StanHeaders")))
}

# motive() -----------------------------------------------------------------

#' Discover signatures jointly across modalities with MOTIVE
#'
#' Fits MOTIVE, a Bayesian model that discovers mutational signatures in
#' several modalities at once, such as single base substitutions (SBS96),
#' double base substitutions (DBS78) and indels (IND83), with each sample's
#' exposures correlated across all signatures of all modalities. The model
#' is fitted with Stan, by Hamiltonian Monte Carlo (NUTS) or variational
#' inference (ADVI).
#'
#' @details
#' \strong{The model.} Each modality has its own signatures, each a
#' probability distribution over that modality's motifs, with a Dirichlet
#' prior. Each sample's exposures to all signatures of all modalities are
#' log-normal: the log exposures follow a multivariate normal distribution
#' whose correlation is estimated, so a signature of one modality can inform
#' the exposures of signatures of another. A sample's counts in each
#' modality are Poisson, with rates given by that modality's signatures
#' times their exposures. The priors are set with
#' \code{\link{motive_priors}}. All modalities must have the same samples;
#' samples with no mutations in any of them are left out, with a message.
#'
#' \strong{Algorithms.} \code{"nuts"} samples the posterior with Stan's
#' No-U-Turn sampler; each chain gives \code{iter_sampling} draws after
#' \code{iter_warmup} warmup iterations. \code{"advi"} runs Stan's
#' automatic differentiation variational inference once per chain, from
#' different seeds, each giving \code{iter_sampling} draws from its
#' approximation. It is much faster, but it does not work well for this
#' model: it often converges to the wrong signatures, even on simulated
#' data that NUTS recovers, and its intervals are less reliable. Use it
#' only to explore quickly, and use NUTS for results.
#'
#' \strong{Chain selection.} Signatures can switch labels between chains,
#' and chains can settle in different modes, so the draws of different
#' chains can't be pooled as they come. Within each NUTS chain, every draw's
#' signatures are first matched one to one to those of the chain's draw with
#' the highest log posterior. With \code{chain_selection = "best"}, one
#' chain is kept: NUTS chains whose split R-hat exceeds
#' \code{control$rhat_threshold} for any quantity are left out (when all
#' chains are, the threshold is relaxed to keep the best one, with a
#' warning), and the remaining chains are ranked by their mean log posterior
#' and by their approximate marginal likelihood (Pritchard et al. 2000),
#' with the Borda count deciding. For ADVI, the run with the highest
#' approximate marginal likelihood is kept. With \code{"pool"}, the other
#' chains whose posterior-mean signatures match the best chain's (an
#' average matched cosine similarity of at least
#' \code{control$pool_threshold} in every modality) are aligned to it and
#' pooled.
#'
#' \strong{Results.} The result is stored as a multimodal model (see
#' \linkS4class{multimodal_model}) under \code{model_id}. Each modality's
#' signatures and exposures, the posterior means, are an ordinary model in
#' that modality, with credible intervals, so \code{\link{plot_signatures}},
#' \code{\link{plot_exposures}}, \code{\link{compare_cosmic_v3}} and other
#' functions work on them as usual. Exposures are expected numbers of
#' mutations. Signatures are named \code{Signature1}, \code{Signature2}, ...
#' in each modality, and labelled \code{"<modality>:Signature<k>"} in the
#' joint parameters. The joint model, from \code{\link{get_multimodal}},
#' holds the correlation of the log exposures (\code{correlation}), each
#' signature's mean exposure (\code{mu}) and coefficient of variation
#' (\code{sigma}), read with \code{\link{other_parameters}} and
#' \code{\link{credible_intervals}}; per-chain and per-parameter
#' diagnostics (\code{\link{diagnostics}}), and for NUTS the log posterior
#' density (\code{lp__}) of every iteration of every chain, warmup
#' included (\code{diagnostics()$lp_trace}); and the settings and priors
#' used (\code{\link{fit_settings}}). \code{\link{plot_correlation}} and
#' \code{\link{plot_diagnostics}} plot the correlation and the
#' diagnostics.
#'
#' \strong{Draws.} With \code{keep_draws = TRUE}, the aligned draws of the
#' kept chains are stored too, read with \code{\link{posterior_draws}}.
#' They can be large: about 100 MB for 500 samples with 10, 5 and 5
#' signatures and 1000 draws. \code{save_fit} saves Stan's own output to a
#' file instead, before any summary is made.
#'
#' @param musica A \linkS4class{musica} object.
#' @param modality The names of the count tables to fit jointly, such as
#' \code{c("SBS96", "DBS78", "IND83")}. One table is allowed.
#' @param num_signatures The number of signatures of each modality: one
#' number for all of them, or one per modality, in the order of
#' \code{modality} or named by modality.
#' @param algorithm \code{"nuts"} (Hamiltonian Monte Carlo) or
#' \code{"advi"} (variational inference). Default \code{"nuts"}.
#' @param result_name Name of the result list entry to store the model in.
#' Default \code{"result"}.
#' @param model_id Name of the model. Default \code{NULL}, which names it
#' after the numbers of signatures, such as \code{"motive_10_5_5"}.
#' @param chains Number of NUTS chains or ADVI runs. Default \code{4}.
#' @param iter_warmup Number of NUTS warmup iterations per chain. Default
#' \code{1000}.
#' @param iter_sampling Number of draws per chain or ADVI run. Default
#' \code{1000}.
#' @param cores Number of NUTS chains run in parallel. Default \code{1}.
#' @param seed Seed for Stan and for the initial values. Default \code{1}.
#' @param priors The priors, from \code{\link{motive_priors}}. Default
#' \code{motive_priors()}.
#' @param chain_selection \code{"best"} to keep the best chain, or
#' \code{"pool"} to pool the chains that agree with it. Default
#' \code{"best"}.
#' @param keep_draws If \code{TRUE}, the aligned draws of the kept chains
#' are stored with the model. Default \code{FALSE}.
#' @param save_fit The path of a new file to save Stan's output to with
#' \code{saveRDS()}: the \code{stanfit} for NUTS, or a list with one entry
#' per ADVI run (its \code{stanfit}, or the error if the run failed).
#' Default \code{NULL}, not saved.
#' @param control A named list of settings that replace these defaults:
#' \code{adapt_delta = 0.9} and \code{max_treedepth = 10} (NUTS),
#' \code{rhat_threshold = 1.05} and \code{pool_threshold = 0.9} (chain
#' selection), \code{probs = c(0.025, 0.975)} (credible intervals),
#' \code{advi_algorithm = "meanfield"} and \code{advi_iter = 10000}
#' (ADVI).
#' @param overwrite If \code{TRUE}, a model already stored at
#' \code{model_id} is replaced. Default \code{FALSE}.
#' @param verbose If \code{TRUE}, Stan's progress and musicatk's messages
#' are shown. Default \code{TRUE}.
#' @return The \linkS4class{musica} object with the model added.
#' @references Pritchard JK, Stephens M, Donnelly P (2000). Inference of
#' population structure using multilocus genotype data. \emph{Genetics}
#' 155, 945-959.
#' @seealso \code{\link{motive_priors}}, \code{\link{get_multimodal}},
#' \code{\link{posterior_draws}}, \code{\link{discover_signatures}}
#' @export
#' @examples
#' data(musica)
#' # Fit two SBS96 signatures with a short variational run
#' musica <- motive(musica,
#'   modality = "SBS96", num_signatures = 2, algorithm = "advi",
#'   chains = 1, iter_sampling = 100, control = list(advi_iter = 2000),
#'   verbose = FALSE
#' )
#' # The joint parameters
#' joint <- get_multimodal(musica, "result", "motive_2")
#' joint
#' # The signatures of the SBS96 modality
#' plot_signatures(musica, "motive_2", modality = "SBS96")
motive <- function(musica, modality, num_signatures,
                   algorithm = c("nuts", "advi"), result_name = "result",
                   model_id = NULL, chains = 4, iter_warmup = 1000,
                   iter_sampling = 1000, cores = 1, seed = 1,
                   priors = motive_priors(),
                   chain_selection = c("best", "pool"), keep_draws = FALSE,
                   save_fit = NULL, control = list(), overwrite = FALSE,
                   verbose = TRUE) {
  # Every argument is checked before anything is fitted
  k <- .motive_check_inputs(musica, modality, num_signatures)
  algorithm <- match.arg(algorithm)
  chain_selection <- match.arg(chain_selection)
  settings <- .motive_check_settings(
    chains = chains, iter_warmup = iter_warmup, iter_sampling = iter_sampling,
    cores = cores, seed = seed, keep_draws = keep_draws,
    overwrite = overwrite, verbose = verbose, result_name = result_name,
    model_id = model_id, priors = priors, control = control,
    save_fit = save_fit
  )
  priors <- settings$priors
  control <- settings$control
  if (is.null(model_id)) {
    model_id <- paste0("motive_", paste(k, collapse = "_"))
  }
  musica <- .update_musica(musica)
  if (!overwrite) {
    # Stop now rather than after a long fit
    .stop_on_multimodal_conflicts(musica, result_name, model_id, modality)
  }

  # Data, priors and initial values
  count_tables <- lapply(modality, function(m) {
    .extract_count_table(musica, m)
  })
  names(count_tables) <- modality
  aligned <- .motive_align_counts(count_tables, sample_names(musica),
                                  verbose = verbose)
  counts <- aligned$counts
  resolved <- .motive_resolve_priors(priors, counts, k)
  data <- .motive_stan_data(counts, k, resolved)
  inits <- .motive_inits(resolved, k, chains, seed)

  # Fit, then save Stan's output before anything else can fail
  start <- Sys.time()
  fits <- .motive_run(data, algorithm, inits, chains, iter_warmup,
                      iter_sampling, cores, seed, control, verbose)
  runtime <- as.numeric(difftime(Sys.time(), start, units = "secs"))
  if (!is.null(save_fit)) {
    saveRDS(if (algorithm == "nuts") fits else lapply(fits, `[[`, "fit"),
            save_fit)
  }

  # Draws, alignment, chain selection, summaries
  extracted <- .motive_chains(fits, algorithm, k, lapply(counts, rownames),
                              colnames(counts[[1]]), control, chains,
                              iter_warmup, iter_sampling)
  lp_trace <- extracted$lp_trace
  # The draws of every chain are no longer needed: free them, as they can
  # take hundreds of MB
  rm(fits)
  selected <- .select_chains(extracted$chains, extracted$per_chain,
                             algorithm, chain_selection, control)
  rm(extracted)
  pooled <- .pool_chains(selected$chains, selected$kept)
  summary <- .motive_summaries(pooled, control$probs)
  diagnostics <- .motive_diagnostics(selected, algorithm, control,
                                     lp_trace)
  fit_settings <- list(
    engine = "stan", algorithm = algorithm, seed = seed, chains = chains,
    iter_warmup = iter_warmup, iter_sampling = iter_sampling,
    control = control, priors = resolved, chain_selection = chain_selection,
    kept_chains = selected$kept, dropped_samples = aligned$dropped,
    runtime = runtime, versions = .motive_versions()
  )

  musica <- add_multimodal_result(musica, result_name, model_id,
    method = "motive", signatures = summary$signatures,
    exposures = summary$exposures,
    other_parameters = S4Vectors::SimpleList(summary$parameters),
    credible_intervals = S4Vectors::SimpleList(summary$intervals),
    diagnostics = S4Vectors::SimpleList(diagnostics),
    fit_settings = fit_settings,
    draws = if (keep_draws) .motive_draws(pooled) else S4Vectors::SimpleList(),
    overwrite = overwrite
  )
  for (m in modality) {
    credible_intervals(musica, result_name, m, model_id) <-
      summary$model_intervals[[m]]
  }
  return(musica)
}
