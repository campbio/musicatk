# MOTIVE: mutational signatures discovered jointly across modalities, with
# exposures correlated across all of them, fitted with Stan (ADR 0007). The
# Stan model is inst/stan/motive.stan. This file holds what is specific to
# MOTIVE; running Stan, alignment, chain selection and summaries are in
# multimodal_inference_MCMC.R.

# Priors -------------------------------------------------------------------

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
    # Each sample's total divided by the number of signatures: a rough
    # exposure per signature
    .tune_mu(
      colSums(counts[[modality]]) / k[[modality]],
      what = paste0(" for modality '", modality, "'"),
      hint = paste0("motive_priors(mu = list(", modality,
                    " = c(shape, scale)))")
    )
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

# Data ---------------------------------------------------------------------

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

# Chains -------------------------------------------------------------------

# The joint labels ("SBS96:Signature1", ...) of 'k', signatures per
# modality named by modality
.motive_labels <- function(k) {
  unlist(lapply(names(k), function(modality) {
    paste0(modality, ":Signature", seq_len(k[[modality]]))
  }), use.names = FALSE)
}

# A chain from 'values', a draws x quantities matrix of one chain or ADVI run
# with rstan's column names (psi[q], lambda[j,n], mu[j], sigma[j],
# correlation[i,j], log_lik and lp__). 'motifs' is a list of motif names and
# 'k' the signatures, both named by modality; 'samples' are the samples fitted.
.motive_chain_from_values <- function(values, k, motifs, samples,
                                      has_lp = TRUE) {
  n_draws <- nrow(values)
  n_samples <- length(samples)
  modalities <- names(k)
  labels <- .motive_labels(k)
  n_signatures <- length(labels)
  columns <- function(name, ...) {
    index <- expand.grid(..., KEEP.OUT.ATTRS = FALSE)
    values[, paste0(name, "[", do.call(paste, c(index, sep = ",")), "]"),
      drop = FALSE
    ]
  }

  lambda <- array(columns("lambda", seq_len(n_signatures),
                          seq_len(n_samples)),
                  c(n_draws, n_signatures, n_samples))
  correlation <- array(columns("correlation", seq_len(n_signatures),
                               seq_len(n_signatures)),
                       c(n_draws, n_signatures, n_signatures),
                       list(NULL, labels, labels))
  psi <- columns("psi", seq_len(sum(k * lengths(motifs[modalities]))))

  signatures <- list()
  exposures <- list()
  joint_start <- 0
  psi_start <- 0
  for (modality in modalities) {
    n_motifs <- length(motifs[[modality]])
    n_k <- k[[modality]]
    signature_names <- paste0("Signature", seq_len(n_k))
    signatures[[modality]] <- array(
      psi[, psi_start + seq_len(n_motifs * n_k)],
      c(n_draws, n_motifs, n_k),
      list(NULL, motifs[[modality]], signature_names)
    )
    exposures[[modality]] <- array(
      lambda[, joint_start + seq_len(n_k), , drop = FALSE],
      c(n_draws, n_k, n_samples),
      list(NULL, signature_names, samples)
    )
    psi_start <- psi_start + n_motifs * n_k
    joint_start <- joint_start + n_k
  }

  mu <- columns("mu", seq_len(n_signatures))
  sigma <- columns("sigma", seq_len(n_signatures))
  dimnames(mu) <- dimnames(sigma) <- list(NULL, labels)
  return(list(
    lp = if (has_lp) values[, "lp__"] else rep(NA_real_, n_draws),
    log_lik = values[, "log_lik"],
    signatures = signatures, exposures = exposures,
    joint = list(correlation = correlation, mu = mu, sigma = sigma),
    square = "correlation"
  ))
}

# The matcher (see multimodal_inference_MCMC.R) of MOTIVE: each modality's
# signatures are matched on their own, one to one, and the joint labels run
# over the modalities' signatures in turn. 'score' is the mean cosine
# similarity of the matched signatures of each modality.
.motive_matcher <- function(reference, estimate) {
  matches <- lapply(
    stats::setNames(nm = names(reference$signatures)),
    function(modality) {
      .match_signatures(reference$signatures[[modality]],
                        estimate$signatures[[modality]])
    }
  )
  permutations <- lapply(matches, `[[`, "permutation")
  sizes <- lengths(permutations, use.names = FALSE)
  first <- cumsum(sizes) - sizes
  return(list(
    permutations = permutations,
    joint = unlist(permutations, use.names = FALSE) + rep(first, sizes),
    score = vapply(matches, function(x) mean(x$similarity), numeric(1))
  ))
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
    fit_chains <- lapply(fit_chains, .align_within_chain,
                         matcher = .motive_matcher)
    sampler <- rstan::get_sampler_params(fits, inc_warmup = FALSE)
    per_chain <- .nuts_per_chain(
      returned, chains, fit_chains,
      seconds = unname(rowSums(rstan::get_elapsed_time(fits))),
      sampler = sampler, max_treedepth = control$max_treedepth,
      rhat_quantile = control$rhat_quantile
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
    rhat = NA_real_, max_rhat = NA_real_, n_divergent = NA_real_,
    n_max_treedepth = NA_real_,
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
#' chain is kept. NUTS chains are first left out when the 99th percentile
#' (\code{control$rhat_quantile}) of the split R-hats of all their
#' quantities exceeds \code{control$rhat_threshold}, so a chain can have a
#' few quantities above the threshold. When every chain is left out, the
#' threshold is relaxed to keep the best one, with a warning. The remaining
#' chains are ranked by their mean log posterior
#' and by their approximate marginal likelihood (Pritchard et al. 2000),
#' with the Borda count deciding. For ADVI, the run with the highest
#' approximate marginal likelihood is kept. With \code{"pool"}, the other
#' chains whose posterior-mean signatures match the best chain's (an
#' average matched cosine similarity of at least
#' \code{control$pool_threshold} in every modality) are aligned to it and
#' pooled. For NUTS, a warning gives the number of quantities whose R-hat is
#' above the threshold in the kept draws, and another names any core
#' parameters among them (\code{mu}, \code{sigma} and \code{correlation}),
#' as these affect every sample.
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
#' \code{rhat_threshold = 1.05}, \code{rhat_quantile = 0.99} and
#' \code{pool_threshold = 0.9} (chain selection; \code{rhat_quantile} is
#' above 0 and at most 1, and 1 compares each chain's largest split R-hat to
#' the threshold), \code{probs = c(0.025, 0.975)} (credible intervals),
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
  control <- .check_fit_settings(
    chains = chains, iter_warmup = iter_warmup, iter_sampling = iter_sampling,
    cores = cores, seed = seed, keep_draws = keep_draws,
    overwrite = overwrite, verbose = verbose, result_name = result_name,
    model_id = model_id, control = control, save_fit = save_fit,
    fitter = "motive"
  )
  priors <- .motive_check_priors(priors)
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
  aligned <- .align_counts(count_tables, sample_names(musica),
                           model = "MOTIVE", verbose = verbose)
  counts <- aligned$counts
  resolved <- .motive_resolve_priors(priors, counts, k)
  data <- .motive_stan_data(counts, k, resolved)
  inits <- .motive_inits(resolved, k, chains, seed)

  # Fit, then save Stan's output before anything else can fail
  start <- Sys.time()
  fits <- .stan_run(stanmodels$motive, data, algorithm, inits, chains,
                    iter_warmup, iter_sampling, cores, seed, control,
                    verbose)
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
                             algorithm, chain_selection, control,
                             .motive_matcher)
  rm(extracted)
  pooled <- .pool_chains(selected$chains, selected$kept)
  summary <- .multimodal_summaries(pooled, control$probs)
  diagnostics <- .multimodal_diagnostics(selected, algorithm, control,
                                         lp_trace)
  fit_settings <- list(
    engine = "stan", algorithm = algorithm, seed = seed, chains = chains,
    iter_warmup = iter_warmup, iter_sampling = iter_sampling,
    control = control, priors = resolved, chain_selection = chain_selection,
    kept_chains = selected$kept, dropped_samples = aligned$dropped,
    runtime = runtime, versions = .fit_versions()
  )

  musica <- add_multimodal_result(musica, result_name, model_id,
    method = "motive", signatures = summary$signatures,
    exposures = summary$exposures,
    other_parameters = S4Vectors::SimpleList(summary$parameters),
    credible_intervals = S4Vectors::SimpleList(summary$intervals),
    diagnostics = S4Vectors::SimpleList(diagnostics),
    fit_settings = fit_settings,
    draws = if (keep_draws) {
      .multimodal_draws(pooled)
    } else {
      S4Vectors::SimpleList()
    },
    overwrite = overwrite
  )
  for (m in modality) {
    credible_intervals(musica, result_name, m, model_id) <-
      summary$model_intervals[[m]]
  }
  return(musica)
}
