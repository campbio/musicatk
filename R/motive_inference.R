# MOTIVE inference: per-chain draws from rstan, label alignment, chain
# selection, the approximate marginal likelihood, summaries and diagnostics.
# See motive.R. Every helper here works on plain lists and arrays, so it
# can be tested without Stan.
#
# A "chain" is a list: 'lp' (lp__ per draw, NA for ADVI), 'log_lik', and
# arrays whose first dimension is the draw: 'signatures' and 'exposures'
# (lists named by modality of [draw, motif, signature] and
# [draw, signature, sample] arrays), 'mu' and 'sigma' ([draw, label]) and
# 'correlation' ([draw, label, label]).

# Draws --------------------------------------------------------------------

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
    mu = mu, sigma = sigma, correlation = correlation
  ))
}

# Alignment ----------------------------------------------------------------

# Cosine similarity of the columns of 'a' and 'b'
.cosine_columns <- function(a, b) {
  crossprod(a, b) / outer(sqrt(colSums(a^2)), sqrt(colSums(b^2)))
}

# The one-to-one match of the columns of 'estimate' to those of 'reference'
# (both motifs x signatures) with the largest total cosine similarity:
# 'permutation' such that estimate[, permutation] matches reference, and
# the 'similarity' of each matched pair. Replaces the research code's
# apply(similarity, 1, which.max), which can map two signatures to one.
.match_signatures <- function(reference, estimate) {
  similarity <- .cosine_columns(reference, estimate)
  similarity[!is.finite(similarity)] <- 0
  permutation <- as.integer(clue::solve_LSAP(similarity, maximum = TRUE))
  return(list(
    permutation = permutation,
    similarity = similarity[cbind(seq_along(permutation), permutation)]
  ))
}

# 'chain' with its signatures reordered by 'permutations' (a list named by
# modality: new signature i is old signature permutations[[m]][i]), in the
# draws 'draws' (all when NULL). The joint parameters move with them. The
# dimnames don't change, so the moved values take the reference's names.
.permute_chain <- function(chain, permutations, draws = NULL) {
  if (is.null(draws)) {
    draws <- seq_along(chain$log_lik)
  }
  joint <- integer()
  for (modality in names(chain$signatures)) {
    permutation <- permutations[[modality]]
    chain$signatures[[modality]][draws, , ] <-
      chain$signatures[[modality]][draws, , permutation, drop = FALSE]
    chain$exposures[[modality]][draws, , ] <-
      chain$exposures[[modality]][draws, permutation, , drop = FALSE]
    joint <- c(joint, length(joint) + permutation)
  }
  chain$mu[draws, ] <- chain$mu[draws, joint, drop = FALSE]
  chain$sigma[draws, ] <- chain$sigma[draws, joint, drop = FALSE]
  chain$correlation[draws, , ] <-
    chain$correlation[draws, joint, joint, drop = FALSE]
  return(chain)
}

# Signatures can switch labels within a NUTS chain: match every draw, modality
# by modality, to the chain's highest-lp draw, and reorder it. Draws that need
# the same reordering are moved together.
.align_within_chain <- function(chain) {
  reference_draw <- which.max(chain$lp)
  modalities <- names(chain$signatures)
  # One draw's signatures as a motifs x signatures matrix, even with one
  # signature
  draw_signatures <- function(modality, draw) {
    draws <- chain$signatures[[modality]]
    matrix(draws[draw, , , drop = FALSE], nrow = dim(draws)[2])
  }
  permutations <- lapply(seq_along(chain$log_lik), function(draw) {
    lapply(stats::setNames(modalities, modalities), function(modality) {
      .match_signatures(
        draw_signatures(modality, reference_draw),
        draw_signatures(modality, draw)
      )$permutation
    })
  })
  keys <- vapply(permutations, function(p) {
    paste(unlist(lapply(p, paste, collapse = ",")), collapse = "|")
  }, character(1))
  identity_key <- paste(vapply(modalities, function(modality) {
    paste(seq_len(dim(chain$signatures[[modality]])[3]), collapse = ",")
  }, character(1)), collapse = "|")
  for (key in setdiff(unique(keys), identity_key)) {
    draws <- which(keys == key)
    chain <- .permute_chain(chain, permutations[[draws[1]]], draws)
  }
  return(chain)
}

# The posterior-mean signatures of a chain, motifs x signatures by modality
.chain_mean_signatures <- function(chain) {
  lapply(chain$signatures, function(draws) {
    .mean_over_draws(draws)
  })
}

# Whether 'estimate' agrees with 'reference' (posterior-mean signatures by
# modality): after one-to-one matching, the matched cosine similarities
# average at least 'threshold' in every modality. Returns 'agrees', the
# 'permutations' that align 'estimate' to 'reference' and the mean
# 'similarity' per modality.
.chain_agreement <- function(reference, estimate, threshold) {
  matches <- lapply(names(reference), function(modality) {
    .match_signatures(reference[[modality]], estimate[[modality]])
  })
  names(matches) <- names(reference)
  similarity <- vapply(matches, function(x) mean(x$similarity), numeric(1))
  return(list(
    agrees = all(similarity >= threshold),
    permutations = lapply(matches, `[[`, "permutation"),
    similarity = similarity
  ))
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
# status, mean_lp, amlp and max_rhat. NUTS: chains whose largest split
# R-hat exceeds 'rhat_threshold' are out (when all are, the threshold is
# relaxed to the smallest largest R-hat); the survivors are ranked by
# mean_lp and by amlp, each ranking giving (survivors - rank) points; the
# most points wins, then the higher mean_lp, then the lower chain number.
# ADVI: the successful run with the highest amlp. Returns the updated
# 'per_chain' (borda, reference), the 'survivors' and the 'threshold' used.
.best_chain <- function(per_chain, algorithm, rhat_threshold) {
  ok <- per_chain$status == "ok"
  per_chain$borda <- NA_real_
  per_chain$reference <- FALSE
  threshold <- rhat_threshold
  if (algorithm == "nuts") {
    rhat <- per_chain$max_rhat
    passes <- ok & !is.na(rhat) & rhat <= threshold
    if (!any(passes) && any(ok & !is.na(rhat))) {
      relaxed <- min(rhat[ok], na.rm = TRUE)
      warning(
        "No chain had split R-hat below ", format(threshold), "; using ",
        format(signif(relaxed, 3)), ", the smallest largest R-hat of any ",
        "chain.", call. = FALSE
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
# surviving chains whose signatures agree with it, aligned to its labels
# ("pool"). 'chains' is a list of chains (NULL for failed ones) in the order
# of per_chain$chain. Returns the completed 'per_chain' (agrees, kept) and
# the kept chains, aligned.
.select_chains <- function(chains, per_chain, algorithm, chain_selection,
                           control) {
  best <- .best_chain(per_chain, algorithm, control$rhat_threshold)
  per_chain <- best$per_chain
  reference <- which(per_chain$reference)
  per_chain$agrees <- NA
  per_chain$agrees[reference] <- TRUE
  kept <- reference
  if (chain_selection == "pool") {
    reference_means <- .chain_mean_signatures(chains[[reference]])
    for (i in setdiff(match(best$survivors, per_chain$chain), reference)) {
      agreement <- .chain_agreement(
        reference_means, .chain_mean_signatures(chains[[i]]),
        control$pool_threshold
      )
      per_chain$agrees[i] <- agreement$agrees
      if (agreement$agrees) {
        chains[[i]] <- .permute_chain(chains[[i]], agreement$permutations)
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

# The kept chains merged into one, with 'chain' saying where each draw came
# from
.pool_chains <- function(chains, chain_numbers) {
  pooled <- list(
    chain = rep(as.integer(chain_numbers),
                vapply(chains, function(x) length(x$log_lik), integer(1))),
    lp = unlist(lapply(chains, `[[`, "lp"), use.names = FALSE),
    log_lik = unlist(lapply(chains, `[[`, "log_lik"), use.names = FALSE)
  )
  for (part in c("signatures", "exposures")) {
    pooled[[part]] <- lapply(stats::setNames(nm = names(chains[[1]][[part]])),
                             function(modality) {
                               .bind_draws(lapply(chains, function(x) {
                                 x[[part]][[modality]]
                               }))
                             })
  }
  for (part in c("mu", "sigma", "correlation")) {
    pooled[[part]] <- .bind_draws(lapply(chains, `[[`, part))
  }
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
# modality, list(signatures, exposures)), and the joint 'parameters'
# (correlation, mu, sigma) and their 'intervals'
.motive_summaries <- function(pooled, probs) {
  modalities <- names(pooled$signatures)
  summary <- list(
    signatures = lapply(pooled$signatures, .mean_over_draws),
    exposures = lapply(pooled$exposures, .mean_over_draws),
    model_intervals = lapply(stats::setNames(nm = modalities),
                             function(modality) {
                               S4Vectors::SimpleList(list(
                                 signatures = .interval_over_draws(
                                   pooled$signatures[[modality]], probs
                                 ),
                                 exposures = .interval_over_draws(
                                   pooled$exposures[[modality]], probs
                                 )
                               ))
                             }),
    parameters = lapply(pooled[c("correlation", "mu", "sigma")],
                        .mean_over_draws),
    intervals = lapply(pooled[c("correlation", "mu", "sigma")],
                       .interval_over_draws, probs = probs)
  )
  # Each signature's mean is a simplex up to rounding; make it exact
  summary$signatures <- lapply(summary$signatures, function(x) {
    sweep(x, 2, colSums(x), "/")
  })
  return(summary)
}

# Diagnostics --------------------------------------------------------------

# Every stored scalar of a chain or pooled chain as a draws x quantities
# matrix, named as in diagnostics$per_parameter: signatures[label,motif],
# exposures[label,sample], mu[label], sigma[label] and the upper triangle
# of correlation[label,label]
.chain_scalars <- function(chain) {
  parts <- list()
  for (modality in names(chain$signatures)) {
    draws <- chain$signatures[[modality]]
    labels <- paste0(modality, ":", dimnames(draws)[[3]])
    parts[[length(parts) + 1]] <- stats::setNames(
      as.data.frame(matrix(draws, nrow = dim(draws)[1])),
      paste0("signatures[", rep(labels, each = dim(draws)[2]), ",",
             dimnames(draws)[[2]], "]")
    )
  }
  for (modality in names(chain$exposures)) {
    draws <- chain$exposures[[modality]]
    labels <- paste0(modality, ":", dimnames(draws)[[2]])
    parts[[length(parts) + 1]] <- stats::setNames(
      as.data.frame(matrix(draws, nrow = dim(draws)[1])),
      paste0("exposures[", labels, ",",
             rep(dimnames(draws)[[3]], each = dim(draws)[2]), "]")
    )
  }
  labels <- colnames(chain$mu)
  parts[[length(parts) + 1]] <- stats::setNames(
    as.data.frame(chain$mu), paste0("mu[", labels, "]")
  )
  parts[[length(parts) + 1]] <- stats::setNames(
    as.data.frame(chain$sigma), paste0("sigma[", labels, "]")
  )
  upper <- which(upper.tri(diag(length(labels))), arr.ind = TRUE)
  if (nrow(upper) > 0) {
    flat <- matrix(chain$correlation, nrow = dim(chain$correlation)[1])
    index <- (upper[, "col"] - 1) * length(labels) + upper[, "row"]
    parts[[length(parts) + 1]] <- stats::setNames(
      as.data.frame(flat[, index, drop = FALSE]),
      paste0("correlation[", labels[upper[, "row"]], ",",
             labels[upper[, "col"]], "]")
    )
  }
  return(as.matrix(do.call(cbind, parts)))
}

# The largest split R-hat of any stored scalar of one chain, ignoring
# constant quantities
.chain_max_rhat <- function(chain) {
  scalars <- .chain_scalars(chain)
  rhat <- apply(scalars, 2, posterior::rhat)
  if (all(is.na(rhat))) {
    return(NA_real_)
  }
  return(max(rhat, na.rm = TRUE))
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
