# Simulated data for test-motet.R, drawn from the MOTET model with known
# processes. The modalities are SBS96 (96 motifs, so that
# create_musica_from_counts() can build the object) and the toy tables TOYA
# and TOYB of 'n_toy' motifs. The last process is confined to SBS96, and the
# others are spread over all three. The log activities of processes 1 and 2
# have a correlation of 0.8. 'burden' is a typical sample's expected number of
# mutations. With offset = TRUE each sample has its own coverage and 'mu' is a
# share of it, adding up to 1; with offset = FALSE there is no coverage and
# 'mu' is a number of mutations. Returns list(musica, truth).
.simulate_motet <- function(n_samples = 12, k = 3, n_toy = 10, seed = 1,
                            burden = 400, offset = TRUE) {
  utils::data("musica", package = "musicatk", envir = environment())
  sbs_motifs <- rownames(musicatk:::.extract_count_table(musica, "SBS96"))
  withr::with_seed(seed, {
    processes <- paste0("MP", seq_len(k))
    samples <- paste0("sample", seq_len(n_samples))
    motifs <- list(SBS96 = sbs_motifs, TOYA = paste0("TOYA_", seq_len(n_toy)),
                   TOYB = paste0("TOYB_", seq_len(n_toy)))
    signatures <- lapply(motifs, .distinct_signatures, names = processes)

    epsilon <- matrix(stats::runif(3 * k, 0.2, 0.5), nrow = k,
                      dimnames = list(processes, names(motifs)))
    epsilon <- epsilon / rowSums(epsilon)
    epsilon[k, ] <- c(0.998, 0.001, 0.001)

    # Shares of a sample's mutations, the first process the largest
    mu <- stats::setNames(rev(seq_len(k)) + k, processes)
    mu <- mu / sum(mu)
    coverage <- burden * exp(stats::rnorm(n_samples, sd = 0.3))
    if (!offset) {
      mu <- mu * burden
      coverage <- rep(1, n_samples)
    }
    correlation <- diag(k)
    dimnames(correlation) <- list(processes, processes)
    correlation[1, 2] <- correlation[2, 1] <- 0.8
    log_sd <- 0.5
    normal <- t(chol(correlation)) %*%
      matrix(stats::rnorm(k * n_samples), nrow = k)
    activity <- sweep(exp(log(mu) - log_sd^2 / 2 + log_sd * normal), 2,
                      coverage, "*")
    dimnames(activity) <- list(processes, samples)

    counts <- lapply(names(motifs), function(modality) {
      rate <- signatures[[modality]] %*% (activity * epsilon[, modality])
      matrix(stats::rpois(length(rate), rate), nrow = nrow(rate),
             dimnames = list(motifs[[modality]], samples))
    })
    names(counts) <- names(motifs)
  })
  list(musica = .musica_from_tables(counts), truth = list(
    signatures = signatures, epsilon = epsilon, activity = activity, mu = mu,
    log_sd = log_sd, correlation = correlation, correlated = processes[1:2],
    coverage = stats::setNames(coverage, samples), counts = counts,
    totals = Reduce(`+`, lapply(counts, colSums))
  ))
}

# Initial values at the true parameters of a .simulate_motet(offset = TRUE)
# result, in the layout of motet.stan's parameters block, so that NUTS can
# start near the answer. The model's coverage is each sample's total count.
.motet_true_inits <- function(truth) {
  lower <- t(chol(truth$correlation))
  k <- nrow(lower)
  log_share <- log(sweep(truth$activity, 2, truth$totals, "/"))
  centred <- log_share - log(truth$mu) + truth$log_sd^2 / 2
  list(
    Z = forwardsolve(lower, unname(centred) / truth$log_sd),
    mu = unname(truth$mu),
    sigma = rep(sqrt(exp(truth$log_sd^2) - 1), k),
    L = unname(lower),
    psi_free = unlist(lapply(truth$signatures, .stick_breaking),
                      use.names = FALSE),
    epsilon = unname(truth$epsilon)
  )
}

# A hand-built MOTET chain, in the layout of multimodal_inference_MCMC.R:
# processes MP1..MP<k> in modalities A (4 motifs) and B (3 motifs), 2 samples
# and 'n' draws. Every value is different, so that a value in the wrong place
# is noticed.
.toy_motet_chain <- function(n = 5, k = 4, seed = 1) {
  processes <- paste0("MP", seq_len(k))
  samples <- c("s1", "s2")
  withr::with_seed(seed, {
    values <- function(...) {
      names <- list(...)
      array(stats::runif(n * prod(lengths(names))), c(n, lengths(names)),
            c(list(NULL), names))
    }
    correlation <- values(processes, processes)
    correlation <- (correlation + aperm(correlation, c(1, 3, 2))) / 2
    list(
      lp = stats::rnorm(n), log_lik = stats::rnorm(n),
      signatures = list(A = values(paste0("a", 1:4), processes),
                        B = values(paste0("b", 1:3), processes)),
      joint = list(correlation = correlation, mu = values(processes),
                   sigma = values(processes),
                   epsilon = values(processes, c("A", "B")),
                   activity = values(processes, samples)),
      square = "correlation"
    )
  })
}
