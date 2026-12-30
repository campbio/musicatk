# Inference code shared by the models fitted jointly on several modalities
# with Stan, such as motive() (see motive.R): argument checks, running Stan,
# label alignment, chain selection, the approximate marginal likelihood,
# summaries and diagnostics. Apart from .excluded_pars and .core_parameters,
# nothing here knows a model's parameters, and apart from the functions that
# run or read a Stan fit, every helper works on plain lists and arrays, so it
# can be tested without Stan.
#
# A "chain" is a list of the draws of one chain or ADVI run. In every array
# the draw is the first dimension:
#   lp          lp__ of each draw (NA for ADVI)
#   log_lik     the log-likelihood of each draw
#   signatures  list named by modality of [draw, motif, signature] arrays
#   exposures   list named by modality of [draw, signature, sample] arrays.
#               May be absent; every helper then skips them.
#   joint       named list of the joint parameters, such as mu [draw, label]
#               and correlation [draw, label, label]. The joint label is
#               always dimension 2.
#   square      names of the 'joint' arrays that have the label as dimension
#               3 too. They are symmetric.
#
# A "point" is the signatures and joint parameters of one draw, or their
# means over draws, without the draw dimension (see .chain_point()).
#
# A "matcher" is a function(reference, estimate) of two points, and the only
# thing that knows how a model's signatures are matched. It returns
#   permutations  list named by modality: new signature i of 'estimate' is
#                 its old signature permutations[[modality]][i]
#   joint         the same for the joint labels
#   score         one or more similarities. Two chains agree when all of
#                 them are at least control$pool_threshold.

# Argument checks ----------------------------------------------------------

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

# Stop unless 'alpha', a Dirichlet concentration, is NULL, one positive number
# or a list named by modality of positive numbers
.check_alpha <- function(alpha) {
  if (!(is.null(alpha) || .is_positive_number(alpha) ||
          (.is_named_list(alpha) &&
             all(vapply(alpha, .is_positive_numbers, logical(1)))))) {
    stop(
      "'alpha' must be NULL, one positive number, or a list named by ",
      "modality of positive numbers."
    )
  }
}

# 'x', a prior that should be two positive numbers called 'names': given in
# either order when it is named, and taken in order when it isn't. Stops with
# the message 'problem' otherwise.
.prior_pair <- function(x, names, problem) {
  given <- base::names(x)
  if (!.is_positive_numbers(x, n = 2) ||
        (!is.null(given) && !setequal(given, names))) {
    stop(problem, call. = FALSE)
  }
  if (!is.null(given)) {
    x <- x[names]
  }
  return(stats::setNames(as.numeric(x), names))
}

# TRUE when 'x' is one whole number of at least 1
.is_count <- function(x) {
  is.numeric(x) && length(x) == 1 && !is.na(x) && x >= 1 && x == round(x)
}

# Defaults of the 'control' argument of the fitting functions
.control_defaults <- function() {
  list(adapt_delta = 0.9, max_treedepth = 10, rhat_threshold = 1.05,
       rhat_quantile = 0.99, pool_threshold = 0.9, probs = c(0.025, 0.975),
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
    rhat_quantile = in_range(control$rhat_quantile, 0, 1),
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

# 'control' merged with its defaults, after checking its names and values.
# 'fitter' is the name of the fitting function, whose help page lists them.
.check_control <- function(control, fitter) {
  defaults <- .control_defaults()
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
         ". See ?", fitter, " for the valid values.")
  }
  return(control)
}

# Check the settings that every fitting function has, and return 'control'
# merged with its defaults. 'fitter' is the function's name, for messages.
.check_fit_settings <- function(chains, iter_warmup, iter_sampling, cores,
                                seed, keep_draws, overwrite, verbose,
                                result_name, model_id, control, save_fit,
                                fitter) {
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
  return(.check_control(control, fitter))
}

# Check that 'modality' names count tables of 'musica'
.check_tables <- function(musica, modality) {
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
}

# The settings 'value' of the argument 'arg', checked again with 'maker', the
# exported function called 'maker_name' that makes them, in case the list was
# edited by hand
.check_made_with <- function(value, arg, maker, maker_name) {
  if (!is.list(value) || !identical(names(value), names(formals(maker)))) {
    stop("'", arg, "' must be made with ", maker_name, "().")
  }
  tryCatch(do.call(maker, value), error = function(e) {
    stop("'", arg, "' must be made with ", maker_name, "(): ",
         conditionMessage(e), call. = FALSE)
  })
}

# Data and priors ----------------------------------------------------------

# Check that every table of 'tables' (motifs x samples, named by modality)
# holds counts of exactly the samples 'samples', put their columns in that
# order, and drop samples with no mutations in any table, with a message
# when 'verbose'. 'model' is the model's name, for messages. Returns
# list(counts, dropped).
.align_counts <- function(tables, samples, model, verbose = TRUE) {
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
    stop(model, " needs at least two samples with mutations.")
  }
  tables <- lapply(tables, function(table) table[, keep, drop = FALSE])
  return(list(counts = tables, dropped = dropped))
}

# Stop when 'names', those of the entries of the prior 'arg', aren't all
# fitted modalities
.stop_on_unfitted <- function(names, arg, modalities) {
  unknown <- setdiff(names, modalities)
  if (length(unknown) > 0) {
    stop(
      "'", arg, "' has entries for modalities that are not fitted: ",
      .head_items(unknown, end = ".")
    )
  }
}

# The Dirichlet concentration of the signatures, one value per motif, in a
# list named by modality. 'alpha' is NULL, one number, or a list named by
# modality; 'counts' is a list of motifs x samples tables named by modality.
.resolve_alpha <- function(alpha, counts) {
  modalities <- names(counts)
  resolved <- lapply(modalities, function(modality) {
    n_motifs <- nrow(counts[[modality]])
    value <- if (is.list(alpha)) alpha[[modality]] else alpha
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
  names(resolved) <- modalities
  return(resolved)
}

# Shape and scale of an inverse-Gamma prior for the mean exposure 'mu' of a
# signature, from rough exposures 'x' of each sample, such as its total count
# divided by the number of signatures: the inverse-Gamma whose quartiles best
# match those of 'x', by least squares (as the research code did, but on the
# exposure scale and optimized on the log scale). When that fails, the error
# is about 'mu'<what> and says to set it with 'hint'.
.tune_mu <- function(x, what, hint) {
  fail <- function() {
    stop("Could not tune the prior of 'mu'", what, ". Set it with ", hint,
         ".")
  }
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

# Running Stan -------------------------------------------------------------

# rstan's R-hat, ESS and divergence warnings are computed across chains
# before their signatures are aligned, and count the constant diagonal of
# the correlation, so the fitting functions report their own diagnostics
# instead
.muffle_rstan_warnings <- function(expr) {
  pattern <- "R-hat|Effective Samples Size|divergent transitions|pairs\\(\\)"
  withCallingHandlers(expr, warning = function(w) {
    if (grepl(pattern, conditionMessage(w))) {
      invokeRestart("muffleWarning")
    }
  })
}

# Quantities left out of the saved draws, to keep fits small
.excluded_pars <- c("Z", "psi_free", "L")

# Fit 'model', a compiled Stan model: one rstan::sampling() call for NUTS, or
# one rstan::vb() call per run for ADVI (a list of list(fit, seconds), 'fit'
# being the error when a run failed)
.stan_run <- function(model, data, algorithm, inits, chains, iter_warmup,
                      iter_sampling, cores, seed, control, verbose) {
  refresh <- if (verbose) {
    max(1, floor((iter_warmup + iter_sampling) / 10))
  } else {
    0
  }
  if (algorithm == "nuts") {
    return(.muffle_rstan_warnings(rstan::sampling(
      model, data = data, chains = chains,
      iter = iter_warmup + iter_sampling, warmup = iter_warmup,
      cores = cores, seed = seed, init = inits,
      control = list(adapt_delta = control$adapt_delta,
                     max_treedepth = control$max_treedepth),
      pars = .excluded_pars, include = FALSE, refresh = refresh,
      show_messages = verbose
    )))
  }
  lapply(seq_len(chains), function(i) {
    start <- Sys.time()
    fit <- tryCatch(.muffle_rstan_warnings(rstan::vb(
      model, data = data, seed = seed + i - 1,
      init = inits[[i]], algorithm = control$advi_algorithm,
      iter = control$advi_iter, output_samples = iter_sampling,
      pars = .excluded_pars, include = FALSE, refresh = refresh
    )), error = function(e) e)
    list(fit = fit,
         seconds = as.numeric(difftime(Sys.time(), start, units = "secs")))
  })
}

# Save Stan's output, from .stan_run(), to 'file': the stanfit for NUTS, or a
# list of each ADVI run's stanfit or error
.save_fits <- function(fits, algorithm, file) {
  saveRDS(if (algorithm == "nuts") fits else lapply(fits, `[[`, "fit"), file)
}

# A draws x quantities matrix from an iterations x chains x quantities array
.chain_values <- function(values, chain) {
  matrix(values[, chain, , drop = FALSE], nrow = dim(values)[1],
         dimnames = list(NULL, dimnames(values)[[3]]))
}

# The columns name[i,j,...] of 'values', a draws x quantities matrix with
# rstan's column names, for the indices given, the first fastest
.value_columns <- function(values, name, ...) {
  index <- expand.grid(..., KEEP.OUT.ATTRS = FALSE)
  values[, paste0(name, "[", do.call(paste, c(index, sep = ",")), "]"),
    drop = FALSE
  ]
}

# The signatures of a chain from the columns psi[q] of 'values', which hold
# each signature's motifs in turn, modality by modality. 'motifs' and 'names',
# the signature names, are lists named by modality.
.signature_draws <- function(values, motifs, names) {
  modalities <- names(names)
  sizes <- lengths(motifs[modalities]) * lengths(names)
  psi <- .value_columns(values, "psi", seq_len(sum(sizes)))
  first <- cumsum(sizes) - sizes
  signatures <- lapply(modalities, function(modality) {
    array(
      psi[, first[[modality]] + seq_len(sizes[[modality]])],
      c(nrow(values), length(motifs[[modality]]), length(names[[modality]])),
      list(NULL, motifs[[modality]], names[[modality]])
    )
  })
  names(signatures) <- modalities
  return(signatures)
}

# The first columns of diagnostics$per_chain for NUTS: one row per chain
# 1..'chains'. 'returned' are the IDs of the chains that returned draws, and
# 'fit_chains', 'seconds' and 'sampler' (rstan's sampler parameters) are in
# that order. 'rhat' is the 'rhat_quantile' quantile of the chain's split
# R-hats, and 'max_rhat' the largest. Chains that returned nothing are marked
# as failed.
.nuts_per_chain <- function(returned, chains, fit_chains, seconds, sampler,
                            max_treedepth, rhat_quantile) {
  per_chain <- data.frame(
    chain = seq_len(chains),
    status = "Sampling failed for this chain; see Stan's messages.",
    seconds = NA_real_, mean_lp = NA_real_, amlp = NA_real_,
    rhat = NA_real_, max_rhat = NA_real_, n_divergent = NA_real_,
    n_max_treedepth = NA_real_,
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
  rhat <- vapply(fit_chains, .chain_rhat, numeric(2),
                 quantile = rhat_quantile)
  per_chain$rhat[returned] <- rhat["rhat", ]
  per_chain$max_rhat[returned] <- rhat["max_rhat", ]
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

# Alignment ----------------------------------------------------------------

# The one-to-one match of the columns of 'estimate' to those of 'reference'
# (both motifs x signatures) with the largest total cosine similarity:
# 'permutation' such that estimate[, permutation] matches reference, and
# the 'similarity' of each matched pair. Replaces the research code's
# apply(similarity, 1, which.max), which can map two signatures to one.
.match_signatures <- function(reference, estimate) {
  similarity <- .cosine(reference, estimate)
  similarity[!is.finite(similarity)] <- 0
  permutation <- as.integer(clue::solve_LSAP(similarity, maximum = TRUE))
  return(list(
    permutation = permutation,
    similarity = similarity[cbind(seq_along(permutation), permutation)]
  ))
}

# One draw of an array whose first dimension is the draw, shaped like
# .mean_over_draws(draws)
.one_draw <- function(draws, draw) {
  dims <- dim(draws)
  if (length(dims) == 2) {
    return(stats::setNames(draws[draw, ], dimnames(draws)[[2]]))
  }
  return(array(draws[draw, , ], dims[-1], dimnames(draws)[-1]))
}

# The point of a chain at the draw 'draw', or its means over draws when 'draw'
# is NULL: list(signatures, joint), as a matcher takes
.chain_point <- function(chain, draw = NULL) {
  value <- function(draws) {
    if (is.null(draw)) .mean_over_draws(draws) else .one_draw(draws, draw)
  }
  return(list(signatures = lapply(chain$signatures, value),
              joint = lapply(chain$joint, value)))
}

# 'chain' with its signatures reordered by 'permutations' (a list named by
# modality: new signature i is old signature permutations[[m]][i]) and its
# joint labels by 'joint', in the draws 'draws' (all when NULL). The dimnames
# don't change, so the moved values take the reference's names.
.permute_chain <- function(chain, permutations, joint, draws = NULL) {
  if (is.null(draws)) {
    draws <- seq_along(chain$log_lik)
  }
  for (modality in names(chain$signatures)) {
    chain$signatures[[modality]][draws, , ] <-
      chain$signatures[[modality]][draws, , permutations[[modality]],
                                   drop = FALSE]
  }
  for (modality in names(chain$exposures)) {
    chain$exposures[[modality]][draws, , ] <-
      chain$exposures[[modality]][draws, permutations[[modality]], ,
                                  drop = FALSE]
  }
  for (name in names(chain$joint)) {
    if (name %in% chain$square) {
      chain$joint[[name]][draws, , ] <-
        chain$joint[[name]][draws, joint, joint, drop = FALSE]
    } else if (length(dim(chain$joint[[name]])) == 3) {
      chain$joint[[name]][draws, , ] <-
        chain$joint[[name]][draws, joint, , drop = FALSE]
    } else {
      chain$joint[[name]][draws, ] <-
        chain$joint[[name]][draws, joint, drop = FALSE]
    }
  }
  return(chain)
}

# Signatures can switch labels within a NUTS chain: match every draw to the
# chain's highest-lp draw with 'matcher', and reorder it. Draws that need the
# same reordering are moved together.
.align_within_chain <- function(chain, matcher) {
  reference <- .chain_point(chain, which.max(chain$lp))
  matches <- lapply(seq_along(chain$log_lik), function(draw) {
    matcher(reference, .chain_point(chain, draw))[c("permutations", "joint")]
  })
  keys <- vapply(matches, function(x) paste(unlist(x), collapse = ","),
                 character(1))
  for (key in unique(keys)) {
    draws <- which(keys == key)
    match <- matches[[draws[1]]]
    in_order <- vapply(c(match$permutations, list(match$joint)),
                       function(x) all(x == seq_along(x)), logical(1))
    if (!all(in_order)) {
      chain <- .permute_chain(chain, match$permutations, match$joint, draws)
    }
  }
  return(chain)
}

# The chains of a fit (NULL for failed ones), NUTS chains aligned within
# themselves with 'matcher', the first columns of diagnostics$per_chain, and
# for NUTS the lp__ trace. 'from_values' is a function(values, has_lp) that
# makes a chain from the draws x quantities matrix of one chain or ADVI run.
.fit_chains <- function(fits, algorithm, from_values, matcher, control,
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
      from_values(.chain_values(values, i), has_lp = TRUE)
    })
    fit_chains <- lapply(fit_chains, .align_within_chain, matcher = matcher)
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
    fit_chains[[i]] <- from_values(values, has_lp = FALSE)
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

# Selection ----------------------------------------------------------------

# Approximate log marginal likelihood from the log-likelihood of each draw
# (Pritchard, Stephens and Donnelly 2000, equations A3-A5), as in the
# research code, with the population variance
.amlp <- function(log_lik) {
  deviance <- -2 * log_lik
  centre <- mean(deviance)
  return(-0.5 * (centre + mean((deviance - centre)^2) / 4))
}

# The chain to use as the reference. 'per_chain' has the columns chain,
# status, mean_lp, amlp and rhat, the quantile of its split R-hats chosen
# with control$rhat_quantile. NUTS: chains whose 'rhat' exceeds
# 'rhat_threshold' are out (when all are, the threshold is relaxed to the
# smallest 'rhat'); the survivors are ranked by mean_lp and by amlp, each
# ranking giving (survivors - rank) points; the most points wins, then the
# higher mean_lp, then the lower chain number.
# ADVI: the successful run with the highest amlp. Returns the updated
# 'per_chain' (borda, reference), the 'survivors' and the 'threshold' used.
.best_chain <- function(per_chain, algorithm, rhat_threshold) {
  ok <- per_chain$status == "ok"
  per_chain$borda <- NA_real_
  per_chain$reference <- FALSE
  threshold <- rhat_threshold
  if (algorithm == "nuts") {
    rhat <- per_chain$rhat
    passes <- ok & !is.na(rhat) & rhat <= threshold
    if (!any(passes) && any(ok & !is.na(rhat))) {
      relaxed <- min(rhat[ok], na.rm = TRUE)
      warning(
        "No chain had split R-hat below ", format(threshold), "; using ",
        format(signif(relaxed, 3)), ", the smallest of any chain.",
        call. = FALSE
      )
      threshold <- relaxed
      passes <- ok & !is.na(rhat) & rhat <= threshold
    }
    if (!any(passes)) {
      passes <- ok
    }
    survivors <- which(passes)
    n_survivors <- length(survivors)
    points <- function(x) n_survivors - rank(-x, ties.method = "min")
    per_chain$borda[survivors] <- points(per_chain$mean_lp[survivors]) +
      points(per_chain$amlp[survivors])
    best <- survivors[order(-per_chain$borda[survivors],
                            -per_chain$mean_lp[survivors],
                            per_chain$chain[survivors])][1]
  } else {
    survivors <- which(ok)
    best <- survivors[order(-per_chain$amlp[survivors],
                            per_chain$chain[survivors])][1]
  }
  per_chain$reference[best] <- TRUE
  return(list(per_chain = per_chain, survivors = per_chain$chain[survivors],
              threshold = threshold))
}

# The kept chains: the reference alone ("best"), or the reference and the
# surviving chains whose posterior means agree with its own under 'matcher',
# aligned to its labels ("pool"). 'chains' is a list of chains (NULL for
# failed ones) in the order of per_chain$chain. Returns the completed
# 'per_chain' (agrees, kept) and the kept chains, aligned.
.select_chains <- function(chains, per_chain, algorithm, chain_selection,
                           control, matcher) {
  best <- .best_chain(per_chain, algorithm, control$rhat_threshold)
  per_chain <- best$per_chain
  reference <- which(per_chain$reference)
  per_chain$agrees <- NA
  per_chain$agrees[reference] <- TRUE
  kept <- reference
  if (chain_selection == "pool") {
    reference_means <- .chain_point(chains[[reference]])
    for (i in setdiff(match(best$survivors, per_chain$chain), reference)) {
      match <- matcher(reference_means, .chain_point(chains[[i]]))
      per_chain$agrees[i] <- all(match$score >= control$pool_threshold)
      if (per_chain$agrees[i]) {
        chains[[i]] <- .permute_chain(chains[[i]], match$permutations,
                                      match$joint)
        kept <- c(kept, i)
      }
    }
    kept <- sort(kept)
  }
  per_chain$kept <- seq_len(nrow(per_chain)) %in% kept
  return(list(per_chain = per_chain, chains = chains[kept],
              kept = per_chain$chain[kept]))
}

# Pooling and summaries ----------------------------------------------------

# Arrays with the draw as first dimension, stacked along it
.bind_draws <- function(arrays) {
  if (length(arrays) == 1) {
    return(arrays[[1]])
  }
  dims <- dim(arrays[[1]])
  n_draws <- vapply(arrays, function(x) dim(x)[1], integer(1))
  flat <- do.call(rbind, lapply(arrays, function(x) {
    matrix(x, nrow = dim(x)[1])
  }))
  return(array(flat, c(sum(n_draws), dims[-1]), dimnames(arrays[[1]])))
}

# The per-modality parts that 'chain' has: a chain may leave out its exposures
.modality_parts <- function(chain) {
  intersect(c("signatures", "exposures"), names(chain))
}

# The kept chains merged into one, with 'chain' saying where each draw came
# from
.pool_chains <- function(chains, chain_numbers) {
  pooled <- list(
    chain = rep(as.integer(chain_numbers),
                vapply(chains, function(x) length(x$log_lik), integer(1))),
    lp = unlist(lapply(chains, `[[`, "lp"), use.names = FALSE),
    log_lik = unlist(lapply(chains, `[[`, "log_lik"), use.names = FALSE)
  )
  for (part in .modality_parts(chains[[1]])) {
    pooled[[part]] <- lapply(stats::setNames(nm = names(chains[[1]][[part]])),
                             function(modality) {
                               .bind_draws(lapply(chains, function(x) {
                                 x[[part]][[modality]]
                               }))
                             })
  }
  pooled$joint <- lapply(
    stats::setNames(nm = names(chains[[1]]$joint)), function(name) {
      .bind_draws(lapply(chains, function(x) x$joint[[name]]))
    }
  )
  pooled$square <- chains[[1]]$square
  return(pooled)
}

# The mean over draws of an array whose first dimension is the draw, shaped
# like one draw, with its dimnames
.mean_over_draws <- function(draws) {
  dims <- dim(draws)
  means <- colMeans(matrix(draws, nrow = dims[1]))
  if (length(dims) == 2) {
    return(stats::setNames(means, dimnames(draws)[[2]]))
  }
  return(array(means, dims[-1], dimnames(draws)[-1]))
}

# The credible interval of an array of draws: list(lower, upper, probs),
# 'lower' and 'upper' shaped like .mean_over_draws(draws)
.interval_over_draws <- function(draws, probs) {
  dims <- dim(draws)
  bounds <- apply(matrix(draws, nrow = dims[1]), 2, stats::quantile,
                  probs = probs, names = FALSE)
  shape <- function(x) {
    if (length(dims) == 2) {
      return(stats::setNames(x, dimnames(draws)[[2]]))
    }
    return(array(x, dims[-1], dimnames(draws)[-1]))
  }
  return(list(lower = shape(bounds[1, ]), upper = shape(bounds[2, ]),
              probs = probs))
}

# Posterior means and credible intervals of a pooled chain: 'signatures'
# and 'exposures' (matrices by modality), their 'model_intervals' (by
# modality, list(signatures, exposures)), and the joint 'parameters' and
# their 'intervals', one entry per 'joint' array
.multimodal_summaries <- function(pooled, probs) {
  parts <- .modality_parts(pooled)
  summary <- lapply(pooled[parts], lapply, .mean_over_draws)
  # Each signature's mean is a simplex up to rounding; make it exact
  summary$signatures <- lapply(summary$signatures, function(x) {
    sweep(x, 2, colSums(x), "/")
  })
  summary$model_intervals <- lapply(
    stats::setNames(nm = names(pooled$signatures)), function(modality) {
      S4Vectors::SimpleList(lapply(pooled[parts], function(draws) {
        .interval_over_draws(draws[[modality]], probs)
      }))
    }
  )
  summary$parameters <- lapply(pooled$joint, .mean_over_draws)
  summary$intervals <- lapply(pooled$joint, .interval_over_draws,
                              probs = probs)
  return(summary)
}

# Diagnostics --------------------------------------------------------------

# The draws of one 'joint' array as a draws x quantities matrix, with the
# names name[label] or name[label,<other>], where <other> is the third
# dimension. When that is the label too ('square'), only the upper triangle is
# returned, as the array is symmetric.
.joint_scalars <- function(draws, name, square) {
  labels <- dimnames(draws)[[2]]
  if (length(dim(draws)) == 2) {
    return(matrix(draws, nrow = dim(draws)[1],
                  dimnames = list(NULL, paste0(name, "[", labels, "]"))))
  }
  others <- dimnames(draws)[[3]]
  scalars <- matrix(draws, nrow = dim(draws)[1], dimnames = list(NULL, paste0(
    name, "[", labels, ",", rep(others, each = length(labels)), "]"
  )))
  if (square) {
    scalars <- scalars[, upper.tri(diag(length(labels))), drop = FALSE]
  }
  return(scalars)
}

# Every stored scalar of a chain or pooled chain as a draws x quantities
# matrix, named as in diagnostics$per_parameter: signatures[label,motif],
# exposures[label,sample], then the joint parameters (see .joint_scalars()),
# the square ones last
.chain_scalars <- function(chain) {
  flat <- function(draws, names) {
    matrix(draws, nrow = dim(draws)[1], dimnames = list(NULL, names))
  }
  parts <- list()
  for (modality in names(chain$signatures)) {
    draws <- chain$signatures[[modality]]
    labels <- paste0(modality, ":", dimnames(draws)[[3]])
    parts[[length(parts) + 1]] <- flat(draws, paste0(
      "signatures[", rep(labels, each = dim(draws)[2]), ",",
      dimnames(draws)[[2]], "]"
    ))
  }
  for (modality in names(chain$exposures)) {
    draws <- chain$exposures[[modality]]
    labels <- paste0(modality, ":", dimnames(draws)[[2]])
    parts[[length(parts) + 1]] <- flat(draws, paste0(
      "exposures[", labels, ",",
      rep(dimnames(draws)[[3]], each = dim(draws)[2]), "]"
    ))
  }
  is_square <- names(chain$joint) %in% chain$square
  for (name in names(chain$joint)[order(is_square)]) {
    parts[[length(parts) + 1]] <- .joint_scalars(
      chain$joint[[name]], name, name %in% chain$square
    )
  }
  return(do.call(cbind, parts))
}

# 'rhat', the quantile 'quantile' of the split R-hats of every stored scalar
# of one chain, and 'max_rhat', the largest, ignoring constant quantities.
# With quantile = 1 they are equal.
.chain_rhat <- function(chain, quantile) {
  rhat <- apply(.chain_scalars(chain), 2, posterior::rhat)
  if (all(is.na(rhat))) {
    return(c(rhat = NA_real_, max_rhat = NA_real_))
  }
  return(c(
    rhat = stats::quantile(rhat, quantile, na.rm = TRUE, names = FALSE,
                           type = 7),
    max_rhat = max(rhat, na.rm = TRUE)
  ))
}

# R-hat and ESS of every stored scalar of the kept chains, across chains
# when there are several of equal length (else within the one chain)
.per_parameter <- function(chains) {
  scalars <- lapply(chains, .chain_scalars)
  n_draws <- vapply(scalars, nrow, integer(1))
  if (length(scalars) > 1 && length(unique(n_draws)) == 1) {
    series <- function(j) {
      vapply(scalars, function(x) x[, j], numeric(n_draws[1]))
    }
  } else {
    pooled <- do.call(rbind, scalars)
    series <- function(j) pooled[, j]
  }
  names <- colnames(scalars[[1]])
  stats_of <- function(j) {
    x <- series(j)
    c(posterior::rhat(x), posterior::ess_bulk(x), posterior::ess_tail(x))
  }
  # posterior caps very large ESS values and says so for each one
  values <- withCallingHandlers(
    vapply(seq_along(names), stats_of, numeric(3)),
    warning = function(w) {
      if (grepl("ESS has been capped", conditionMessage(w))) {
        invokeRestart("muffleWarning")
      }
    }
  )
  return(data.frame(parameter = names, rhat = values[1, ],
                    ess_bulk = values[2, ], ess_tail = values[3, ],
                    stringsAsFactors = FALSE))
}

# Results ------------------------------------------------------------------

# The joint parameters that affect every sample. They are few beside the
# signatures and exposures, so all of them could have a high R-hat within the
# share of parameters that control$rhat_quantile ignores.
.core_parameters <- c("mu", "sigma", "correlation", "epsilon")

# diagnostics$per_chain, and for NUTS diagnostics$per_parameter and
# diagnostics$lp_trace, from the selected chains; warns about divergences
# and high R-hat in the kept draws, naming the core parameters among them.
# 'warn_on', when given, names the only parameters whose R-hat is warned
# about, those of the processes a model stores; the table still has every
# parameter, and marks those in a column 'stored'.
.multimodal_diagnostics <- function(selected, algorithm, control,
                                    lp_trace = NULL, warn_on = NULL) {
  per_chain <- selected$per_chain[, c(
    "chain", "status", "seconds", "mean_lp", "amlp", "rhat", "max_rhat",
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
  if (!is.null(warn_on)) {
    diagnostics$per_parameter$stored <-
      diagnostics$per_parameter$parameter %in% warn_on
  }
  .warn_high_rhat(diagnostics$per_parameter, control$rhat_threshold)
  return(diagnostics)
}

# Warn about the parameters of 'per_parameter' (diagnostics$per_parameter)
# with R-hat above 'threshold', naming the core parameters among them. Only
# the rows marked 'stored' count, when the table has that column.
.warn_high_rhat <- function(per_parameter, threshold) {
  if (!is.null(per_parameter$stored)) {
    per_parameter <- per_parameter[per_parameter$stored, ]
  }
  high_rhat <- per_parameter$parameter[which(per_parameter$rhat > threshold)]
  if (length(high_rhat) > 0) {
    warning(length(high_rhat), " parameters have R-hat above ", threshold,
            " in the kept draws.", call. = FALSE)
  }
  core <- high_rhat[sub("\\[.*$", "", high_rhat) %in% .core_parameters]
  if (length(core) > 0) {
    warning(length(core), " of these are core parameters (",
            .head_items(core), "), which affect every sample. Check them ",
            "with plot_diagnostics(type = \"parameters\").", call. = FALSE)
  }
  return(invisible(NULL))
}

# The draws slot (ADR 0008) from a pooled chain
.multimodal_draws <- function(pooled) {
  parts <- .modality_parts(pooled)
  modality_draws <- lapply(
    stats::setNames(nm = names(pooled$signatures)), function(modality) {
      S4Vectors::SimpleList(lapply(pooled[parts], `[[`, modality))
    }
  )
  S4Vectors::SimpleList(list(
    chain = pooled$chain,
    joint = S4Vectors::SimpleList(pooled$joint),
    modality = S4Vectors::SimpleList(modality_draws)
  ))
}

# Versions of musicatk and of the Stan interface used, for fit_settings
.fit_versions <- function() {
  c(musicatk = as.character(utils::packageVersion("musicatk")),
    rstan = as.character(utils::packageVersion("rstan")),
    StanHeaders = as.character(utils::packageVersion("StanHeaders")))
}
