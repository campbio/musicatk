# Random signatures (motifs x signatures), each concentrated on a few motifs
# so that they are distinct
.distinct_signatures <- function(motifs, names) {
  n_motifs <- length(motifs)
  values <- vapply(names, function(name) {
    shape <- rep(0.05, n_motifs)
    shape[sample(n_motifs, max(2, n_motifs %/% 8))] <- 5
    draws <- stats::rgamma(n_motifs, shape) + 1e-8
    draws / sum(draws)
  }, numeric(n_motifs))
  matrix(values, nrow = n_motifs, dimnames = list(motifs, names))
}

# A musica object holding 'counts', a list of motifs x samples tables named by
# modality. SBS96 must be one of them; the others can be toy tables.
.musica_from_tables <- function(counts) {
  m <- create_musica_from_counts(counts[["SBS96"]], "SBS96")
  for (modality in setdiff(names(counts), "SBS96")) {
    toy_motifs <- rownames(counts[[modality]])
    annotation <- data.frame(motif = toy_motifs, mutation = modality,
                             row.names = toy_motifs)
    # return_table = TRUE: the in-place path stores a list, not the table
    # (logged in dev/agent-log.md)
    table <- musicatk:::.create_count_table(m, modality, counts[[modality]],
      features = data.frame(motif = toy_motifs),
      type = rep(modality, length(toy_motifs)), annotation = annotation,
      color_variable = "mutation",
      color_mapping = stats::setNames("#888888", modality),
      return_table = TRUE
    )
    all_tables <- tables(m)
    all_tables[[modality]] <- table
    tables(m) <- all_tables
  }
  return(m)
}

# The stick-breaking values of simplex_segments_lp() for 'signatures' (motifs
# x signatures): one for each motif but the last, for each signature in turn
.stick_breaking <- function(signatures) {
  n_motifs <- nrow(signatures)
  breaks <- seq_len(n_motifs - 1)
  unlist(lapply(seq_len(ncol(signatures)), function(i) {
    x <- signatures[, i]
    stick <- 1 - c(0, cumsum(x))[breaks]
    fraction <- pmin(pmax(x[breaks] / stick, 1e-12), 1 - 1e-12)
    stats::qlogis(fraction) + log(n_motifs - breaks)
  }))
}

# Simulated data for test-motive.R, drawn from the MOTIVE model with known
# signatures, exposures and correlation. The first modality is always SBS96
# (96 motifs), because create_musica_from_counts() builds the object from a
# standard table; every other modality is a toy table of 'n_toy' motifs.
# Returns list(musica, truth).
.simulate_motive <- function(n_samples = 12, k = c(SBS96 = 2, TOYA = 1),
                             n_toy = 10, seed = 1, scale = 200) {
  utils::data("musica", package = "musicatk", envir = environment())
  sbs_motifs <- rownames(musicatk:::.extract_count_table(musica, "SBS96"))
  withr::with_seed(seed, {
    modalities <- names(k)
    samples <- paste0("sample", seq_len(n_samples))
    motifs <- lapply(modalities, function(modality) {
      if (modality == "SBS96") {
        sbs_motifs
      } else {
        paste0(modality, "_", seq_len(n_toy))
      }
    })
    names(motifs) <- modalities

    signatures <- lapply(modalities, function(modality) {
      .distinct_signatures(motifs[[modality]],
                           paste0("Signature", seq_len(k[[modality]])))
    })
    names(signatures) <- modalities

    # Correlated log-normal exposures: one strongly correlated pair between
    # the first signatures of the first two modalities
    labels <- unlist(lapply(modalities, function(modality) {
      paste0(modality, ":Signature", seq_len(k[[modality]]))
    }))
    correlation <- diag(length(labels))
    dimnames(correlation) <- list(labels, labels)
    if (length(k) > 1) {
      second <- k[[1]] + 1
      correlation[1, second] <- correlation[second, 1] <- 0.9
    }
    normal <- t(chol(correlation)) %*%
      matrix(stats::rnorm(length(labels) * n_samples), nrow = length(labels))
    all_exposures <- scale * exp(0.5 * normal - 0.125)
    dimnames(all_exposures) <- list(labels, samples)

    counts <- list()
    exposures <- list()
    first <- 0
    for (modality in modalities) {
      rows <- first + seq_len(k[[modality]])
      first <- first + k[[modality]]
      exposures[[modality]] <- all_exposures[rows, , drop = FALSE]
      rownames(exposures[[modality]]) <- colnames(signatures[[modality]])
      rate <- signatures[[modality]] %*% exposures[[modality]]
      counts[[modality]] <- matrix(stats::rpois(length(rate), rate),
        nrow = nrow(rate), dimnames = list(motifs[[modality]], samples)
      )
    }
  })

  list(musica = .musica_from_tables(counts), truth = list(
    signatures = signatures, exposures = exposures,
    correlation = correlation, counts = counts
  ))
}

# Initial values at the true parameters of a .simulate_motive() result, in
# the layout of motive.stan's parameters block, so NUTS can start near the
# answer. 'scale' is the one passed to .simulate_motive(), whose exposures
# have log-scale mean log(scale) - 0.125 and standard deviation 0.5.
.motive_true_inits <- function(truth, scale) {
  psi_free <- unlist(lapply(truth$signatures, .stick_breaking),
                     use.names = FALSE)
  log_exposures <- log(do.call(rbind, unname(truth$exposures)))
  lower <- t(chol(truth$correlation))
  n_signatures <- nrow(lower)
  list(
    Z = forwardsolve(lower, (log_exposures - log(scale) + 0.125) / 0.5),
    mu = as.array(rep(scale, n_signatures)),
    sigma = as.array(rep(sqrt(exp(0.25) - 1), n_signatures)),
    L = unname(lower),
    psi_free = as.array(psi_free)
  )
}

# A hand-built chain, in the layout of multimodal_inference_MCMC.R, for testing
# chain selection without Stan: modality A (2 signatures over 4 motifs) and B (1
# signature over 3 motifs), 2 samples, 'n' draws scattered around the
# signatures 'a' (motifs x signatures) and 'b'. 'order' reorders A's
# signatures, as label switching between chains would.
.toy_chain <- function(n = 20, seed = 1,
                       a = cbind(c(0.7, 0.1, 0.1, 0.1), c(0.1, 0.1, 0.1, 0.7)),
                       b = cbind(c(0.5, 0.3, 0.2)), order = 1:2,
                       lp = -100) {
  withr::with_seed(seed, {
    noisy <- function(x) {
      values <- x * exp(stats::rnorm(length(x), sd = 0.05))
      values / sum(values)
    }
    draws_of <- function(x) {
      values <- vapply(seq_len(n), function(i) apply(x, 2, noisy), x)
      aperm(array(values, c(dim(x), n)), c(3, 1, 2))
    }
    labels <- c("A:Signature1", "A:Signature2", "B:Signature1")
    signature_names <- function(k) paste0("Signature", seq_len(k))
    signatures <- list(A = draws_of(a[, order, drop = FALSE]),
                       B = draws_of(b))
    dimnames(signatures$A) <- list(NULL, paste0("a", 1:4), signature_names(2))
    dimnames(signatures$B) <- list(NULL, paste0("b", 1:3), signature_names(1))
    exposures <- list(
      A = array(stats::rgamma(n * 4, 10), c(n, 2, 2),
                list(NULL, signature_names(2), c("s1", "s2"))),
      B = array(stats::rgamma(n * 2, 10), c(n, 1, 2),
                list(NULL, signature_names(1), c("s1", "s2")))
    )
    correlation <- array(diag(3), c(3, 3, n))
    correlation <- aperm(correlation, c(3, 1, 2))
    dimnames(correlation) <- list(NULL, labels, labels)
    list(
      lp = lp + stats::rnorm(n), log_lik = lp + stats::rnorm(n),
      signatures = signatures, exposures = exposures,
      joint = list(
        correlation = correlation,
        mu = array(stats::rgamma(n * 3, 10), c(n, 3), list(NULL, labels)),
        sigma = array(stats::runif(n * 3), c(n, 3), list(NULL, labels))
      ),
      square = "correlation"
    )
  })
}

# A .toy_chain() of 400 draws with 60 samples, so 200 scalars, of which one
# drifts and the others have converged: the first exposure of modality A
# (drift = "exposures") or mu of A's first signature ("mu")
.drifting_chain <- function(drift, seed = 1, lp = -100) {
  n <- 400
  samples <- paste0("s", 1:60)
  chain <- .toy_chain(n = n, seed = seed, lp = lp)
  chain$exposures <- withr::with_seed(seed, lapply(
    chain$exposures, function(x) {
      dims <- c(n, dim(x)[2], length(samples))
      array(stats::rgamma(prod(dims), 10), dims,
            list(NULL, dimnames(x)[[2]], samples))
    }
  ))
  trend <- seq(0, 20, length.out = n)
  if (drift == "mu") {
    chain$joint$mu[, 1] <- chain$joint$mu[, 1] + trend
  } else {
    chain$exposures$A[, 1, 1] <- chain$exposures$A[, 1, 1] + trend
  }
  return(chain)
}
