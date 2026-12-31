library(musicatk)

# Unit tests: no Stan ------------------------------------------------------

test_that("motive_priors() has the documented defaults and checks input", {
  priors <- motive_priors()
  expect_named(priors, c("alpha", "mu", "sigma", "lkj"))
  expect_null(priors$alpha)
  expect_null(priors$mu)
  expect_equal(priors$sigma, c(shape = 3, rate = 3))
  expect_equal(priors$lkj, 0.5)
  # The sigma default is the one used for modalities missing from a list
  expect_equal(priors$sigma, musicatk:::.motive_sigma_default)

  expect_equal(motive_priors(alpha = 0.3)$alpha, 0.3)
  expect_equal(motive_priors(alpha = list(TOYA = 1))$alpha, list(TOYA = 1))
  for (bad in list(-1, "a", c(0.5, 0.5), list(0.5), list(TOYA = -1))) {
    expect_error(motive_priors(alpha = bad), regexp = "'alpha' must be NULL")
  }
  for (bad in list(c(2, 100), list(TOYA = c(2, -1)), list(c(2, 100)),
                   list(TOYA = 2))) {
    expect_error(motive_priors(mu = bad), regexp = "'mu' must be NULL")
  }
  for (bad in list(3, c(3, -3), list(TOYA = 3))) {
    expect_error(motive_priors(sigma = bad),
                 regexp = "'sigma' must be two positive numbers")
  }
  for (bad in list(0, c(1, 2), "a")) {
    expect_error(motive_priors(lkj = bad),
                 regexp = "'lkj' must be one positive number")
  }
})

test_that("motive_priors() reads the names of a prior's two values", {
  # Named values may be given in either order, alone or in a list
  expect_identical(motive_priors(sigma = c(rate = 1, shape = 3))$sigma,
                   c(shape = 3, rate = 1))
  expect_identical(
    motive_priors(sigma = list(TOYA = c(rate = 1, shape = 3),
                               SBS96 = c(shape = 4, rate = 2)))$sigma,
    list(TOYA = c(shape = 3, rate = 1), SBS96 = c(shape = 4, rate = 2))
  )
  expect_identical(
    motive_priors(mu = list(TOYA = c(scale = 100, shape = 2)))$mu,
    list(TOYA = c(shape = 2, scale = 100))
  )
  # Unnamed values are taken in order
  expect_identical(motive_priors(sigma = c(3, 1))$sigma,
                   c(shape = 3, rate = 1))
  expect_identical(motive_priors(mu = list(TOYA = c(2, 100)))$mu,
                   list(TOYA = c(shape = 2, scale = 100)))

  # Any other name is a mistake, such as a scale where a rate is expected
  for (bad in list(c(shape = 3, scale = 1), c(shape = 3, 1),
                   c(shape = 3, shape = 1))) {
    expect_error(motive_priors(sigma = bad),
                 regexp = "'sigma' must be two positive numbers")
    expect_error(motive_priors(sigma = list(TOYA = bad)),
                 regexp = "'sigma' must be two positive numbers")
  }
  expect_error(motive_priors(mu = list(TOYA = c(shape = 2, rate = 100))),
               regexp = "'mu' must be NULL")
})

test_that("priors are resolved against the fitted modalities", {
  sim <- .simulate_motive()
  counts <- sim$truth$counts
  k <- c(SBS96 = 2L, TOYA = 1L)

  resolved <- musicatk:::.motive_resolve_priors(motive_priors(), counts, k)
  expect_equal(resolved$alpha, list(SBS96 = rep(0.5, 96),
                                    TOYA = rep(0.25, 10)))
  expect_named(resolved$mu, c("SBS96", "TOYA"))
  expect_named(resolved$mu$SBS96, c("shape", "scale"))
  expect_equal(resolved$sigma, list(SBS96 = c(shape = 3, rate = 3),
                                    TOYA = c(shape = 3, rate = 3)))
  expect_equal(resolved$lkj, 0.5)

  resolved <- musicatk:::.motive_resolve_priors(
    motive_priors(alpha = 0.3), counts, k
  )
  expect_equal(resolved$alpha$TOYA, rep(0.3, 10))
  resolved <- musicatk:::.motive_resolve_priors(
    motive_priors(alpha = list(TOYA = seq(0.1, 1, by = 0.1)),
                  mu = list(TOYA = c(2, 100)),
                  sigma = list(TOYA = c(2, 2))),
    counts, k
  )
  expect_equal(resolved$alpha$SBS96, rep(0.5, 96))
  expect_equal(resolved$alpha$TOYA, seq(0.1, 1, by = 0.1))
  expect_equal(resolved$mu$TOYA, c(shape = 2, scale = 100))
  expect_named(resolved$mu$SBS96, c("shape", "scale"))
  expect_equal(resolved$sigma$TOYA, c(shape = 2, rate = 2))
  expect_equal(resolved$sigma$SBS96, c(shape = 3, rate = 3))

  expect_error(
    musicatk:::.motive_resolve_priors(
      motive_priors(alpha = list(TOYA = 1:3)), counts, k
    ),
    regexp = "'alpha' for modality 'TOYA' must have one value or 10 values"
  )
  for (arg in c("alpha", "mu", "sigma")) {
    value <- switch(arg, alpha = list(NOPE = 1), mu = list(NOPE = c(2, 9)),
                    sigma = list(NOPE = c(2, 2)))
    expect_error(
      musicatk:::.motive_resolve_priors(
        do.call(motive_priors, stats::setNames(list(value), arg)), counts, k
      ),
      regexp = paste0("'", arg, "' has entries for modalities that are ",
                      "not fitted: NOPE")
    )
  }
})

test_that("the mu prior is tuned on the exposure scale", {
  exposures <- withr::with_seed(1, 400 / stats::rgamma(2000, shape = 3))
  hint <- "motive_priors(mu = list(SBS96 = c(shape, scale)))"
  tuned <- musicatk:::.tune_mu(exposures, " for modality 'SBS96'", hint)
  expect_named(tuned, c("shape", "scale"))
  p <- c(0.25, 0.5, 0.75)
  fitted <- tuned[["scale"]] / stats::qgamma(1 - p, tuned[["shape"]])
  expect_equal(fitted, unname(stats::quantile(exposures, p)),
               tolerance = 0.05)
  expect_error(
    musicatk:::.tune_mu(rep(50, 20), " for modality 'SBS96'", hint),
    regexp = paste0("Could not tune the prior of 'mu' for modality 'SBS96'. ",
                    "Set it with ", hint, "."), fixed = TRUE
  )

  # motive() tunes each modality's prior on its totals divided by its number
  # of signatures, and names the modality when that fails
  counts <- list(SBS96 = matrix(exposures * 2, nrow = 1))
  resolved <- musicatk:::.motive_resolve_priors(motive_priors(), counts,
                                                c(SBS96 = 2L))
  expect_equal(resolved$mu$SBS96, tuned)
  constant <- list(SBS96 = matrix(100, 1, 20))
  expect_error(
    musicatk:::.motive_resolve_priors(motive_priors(), constant,
                                      c(SBS96 = 2L)),
    regexp = paste0("Could not tune the prior of 'mu' for modality 'SBS96'. ",
                    "Set it with ", hint, "."), fixed = TRUE
  )
})

test_that("count tables are checked, aligned and flattened for Stan", {
  sim <- .simulate_motive()
  tables <- sim$truth$counts
  samples <- colnames(tables$SBS96)

  shuffled <- tables
  shuffled$TOYA <- shuffled$TOYA[, rev(samples)]
  aligned <- musicatk:::.align_counts(shuffled, samples, "MOTIVE")
  expect_equal(aligned$counts, tables)
  expect_length(aligned$dropped, 0)

  # A sample with no mutations in any modality is dropped
  empty <- tables
  empty$SBS96[, 3] <- 0
  empty$TOYA[, 3] <- 0
  expect_message(
    aligned <- musicatk:::.align_counts(empty, samples, "MOTIVE"),
    regexp = "1 sample has no mutations"
  )
  expect_equal(aligned$dropped, samples[3])
  expect_equal(colnames(aligned$counts$TOYA), samples[-3])
  # ... but not one with mutations in another modality
  partial <- tables
  partial$TOYA[, 3] <- 0
  expect_length(
    musicatk:::.align_counts(partial, samples, "MOTIVE")$dropped, 0
  )

  missing <- tables
  missing$TOYA <- missing$TOYA[, -1]
  expect_error(musicatk:::.align_counts(missing, samples, "MOTIVE"),
               regexp = paste0("The count table 'TOYA' doesn't have the ",
                               "same samples as the musica object ",
                               "\\(missing: sample1; extra: none\\)"))
  one_motif <- tables
  one_motif$TOYA <- one_motif$TOYA[1, , drop = FALSE]
  expect_error(musicatk:::.align_counts(one_motif, samples, "MOTIVE"),
               regexp = "The count table 'TOYA' must have at least two motifs")
  few <- lapply(tables, function(x) {
    x[, -1] <- 0
    x
  })
  expect_error(suppressMessages(
    musicatk:::.align_counts(few, samples, "MOTIVE")
  ), regexp = "MOTIVE needs at least two samples with mutations")
  expect_error(suppressMessages(
    musicatk:::.align_counts(few, samples, "OTHER")
  ), regexp = "OTHER needs at least two samples with mutations")

  k <- c(SBS96 = 2L, TOYA = 1L)
  priors <- musicatk:::.motive_resolve_priors(motive_priors(), tables, k)
  data <- musicatk:::.motive_stan_data(tables, k, priors)
  expect_equal(data$M, 2L)
  expect_equal(data$N, 12L)
  # rstan needs arrays of size 1 as arrays, so these are 1-d arrays
  expect_equal(as.vector(data$K), c(2L, 1L))
  expect_equal(as.vector(data$D), c(96L, 10L))
  expect_length(data$alpha, 106)
  expect_equal(data$use_jacobian, 1L)
  expect_equal(data$r0, 0.5)
  expect_equal(as.vector(data$m0), c(priors$mu$SBS96[["shape"]],
                                     priors$mu$TOYA[["shape"]]))
  expect_equal(as.vector(data$s1), c(3, 3))
  # The flat counts rebuild each table, motif fastest, then sample
  sbs_end <- 96 * 12
  expect_equal(matrix(data$counts[seq_len(sbs_end)], nrow = 96),
               unname(tables$SBS96))
  expect_equal(matrix(data$counts[-seq_len(sbs_end)], nrow = 10),
               unname(tables$TOYA))
})

test_that("signatures are matched one to one", {
  reference <- diag(4)[, 1:3] + 0.01
  estimate <- reference[, c(3, 1, 2)]
  match <- musicatk:::.match_signatures(reference, estimate)
  expect_equal(match$permutation, c(2L, 3L, 1L))
  expect_equal(match$similarity, rep(1, 3))

  # Both estimates are closest to reference 1; which.max would map both to
  # it, but a one-to-one match must use each reference once
  reference <- cbind(c(1, 0, 0), c(0.6, 0.8, 0))
  estimate <- cbind(c(0.9, 0.1, 0), c(0.95, 0.05, 0))
  match <- musicatk:::.match_signatures(reference, estimate)
  expect_setequal(match$permutation, 1:2)
})

test_that(".permute_chain() reorders signatures and joint parameters", {
  labels <- c("A:Signature1", "A:Signature2", "B:Signature1")
  correlation <- array(0, c(1, 3, 3), list(NULL, labels, labels))
  correlation[1, , ] <- matrix(1:9, 3)
  chain <- list(
    lp = 1, log_lik = 1,
    signatures = list(
      A = array(1:4, c(1, 2, 2), list(NULL, c("m1", "m2"),
                                      c("Signature1", "Signature2"))),
      B = array(1:2, c(1, 2, 1), list(NULL, c("m1", "m2"), "Signature1"))
    ),
    exposures = list(
      A = array(1:4, c(1, 2, 2), list(NULL, c("Signature1", "Signature2"),
                                      c("s1", "s2"))),
      B = array(1:2, c(1, 1, 2), list(NULL, "Signature1", c("s1", "s2")))
    ),
    joint = list(
      correlation = correlation,
      mu = array(c(10, 20, 30), c(1, 3), list(NULL, labels)),
      sigma = array(c(1, 2, 3), c(1, 3), list(NULL, labels))
    ),
    square = "correlation"
  )
  permuted <- musicatk:::.permute_chain(chain, list(A = c(2L, 1L), B = 1L),
                                        joint = c(2L, 1L, 3L))
  expect_equal(unname(permuted$signatures$A[1, , ]), cbind(3:4, 1:2))
  expect_equal(dimnames(permuted$signatures$A), dimnames(chain$signatures$A))
  expect_equal(unname(permuted$exposures$A[1, , ]), rbind(c(2, 4), c(1, 3)))
  expect_equal(unname(permuted$joint$mu[1, ]), c(20, 10, 30))
  expect_equal(unname(permuted$joint$sigma[1, ]), c(2, 1, 3))
  expect_equal(unname(permuted$joint$correlation[1, , ]),
               matrix(1:9, 3)[c(2, 1, 3), c(2, 1, 3)])
  expect_equal(dimnames(permuted$joint$correlation), dimnames(correlation))
})

test_that("a joint array with another third dimension moves on the label", {
  # epsilon, [draw, label, modality], as MOTET will have
  chain <- .toy_chain(n = 3)
  labels <- colnames(chain$joint$mu)
  epsilon <- array(seq_len(18), c(3, 3, 2), list(NULL, labels, c("A", "B")))
  chain$joint$epsilon <- epsilon
  permuted <- musicatk:::.permute_chain(chain, list(A = c(2L, 1L), B = 1L),
                                        joint = c(2L, 1L, 3L), draws = 2L)
  expect_identical(unname(permuted$joint$epsilon[2, , ]),
                   unname(epsilon[2, c(2, 1, 3), ]))
  expect_identical(permuted$joint$epsilon[-2, , ], epsilon[-2, , ])
  expect_identical(dimnames(permuted$joint$epsilon), dimnames(epsilon))

  # Named label first, then the other dimension, with no value left out
  scalars <- musicatk:::.chain_scalars(chain)
  expect_identical(scalars[, "epsilon[A:Signature2,B]"],
                   as.numeric(epsilon[, "A:Signature2", "B"]))
  expect_length(grep("^epsilon", colnames(scalars)), 6)
  # ... but only the upper triangle of a square one
  expect_setequal(grep("^correlation", colnames(scalars), value = TRUE), c(
    "correlation[A:Signature1,A:Signature2]",
    "correlation[A:Signature1,B:Signature1]",
    "correlation[A:Signature2,B:Signature1]"
  ))
})

test_that("a chain without exposures passes through every helper", {
  with_exposures <- list(.toy_chain(seed = 1, lp = -90),
                         .toy_chain(seed = 2, order = 2:1))
  # epsilon, [draw, label, modality], as MOTET will have
  with_exposures <- lapply(with_exposures, function(x) {
    labels <- colnames(x$joint$mu)
    x$joint$epsilon <- array(x$joint$mu, c(20, 3, 2),
                             list(NULL, labels, c("A", "B")))
    x
  })
  # One draw of the first chain, not its reference, has A's labels switched
  in_order <- with_exposures[[1]]
  with_exposures[[1]] <- musicatk:::.permute_chain(
    in_order, list(A = 2:1, B = 1L), c(2L, 1L, 3L),
    draws = which.min(in_order$lp)
  )
  expect_false(identical(with_exposures[[1]], in_order))
  without <- lapply(with_exposures, function(x) x[names(x) != "exposures"])
  run <- function(chains) {
    chains <- lapply(chains, musicatk:::.align_within_chain,
                     matcher = musicatk:::.motive_matcher)
    per_chain <- data.frame(chain = 1:2, status = "ok",
                            mean_lp = c(-90, -100), amlp = c(-90, -100),
                            rhat = 1)
    selected <- musicatk:::.select_chains(
      chains, per_chain, "nuts", "pool",
      list(rhat_threshold = 1.05, pool_threshold = 0.9),
      musicatk:::.motive_matcher
    )
    pooled <- musicatk:::.pool_chains(selected$chains, selected$kept)
    sampler <- list(cbind(divergent__ = 0, treedepth__ = 3))[c(1, 1)]
    selected$per_chain <- cbind(
      musicatk:::.nuts_per_chain(1:2, 2, chains, seconds = c(1, 1),
                                 sampler = sampler, max_treedepth = 10,
                                 rhat_quantile = 0.99),
      selected$per_chain[, c("borda", "agrees", "kept", "reference")]
    )
    diagnostics <- suppressWarnings(musicatk:::.multimodal_diagnostics(
      selected, "nuts", list(rhat_threshold = 1.05)
    ))
    list(chains = chains, kept = selected$kept, pooled = pooled,
         diagnostics = diagnostics,
         summary = musicatk:::.multimodal_summaries(pooled, c(0.1, 0.9)),
         draws = musicatk:::.multimodal_draws(pooled),
         scalars = musicatk:::.chain_scalars(pooled),
         rhat = musicatk:::.chain_rhat(pooled, 0.99),
         per_parameter = musicatk:::.per_parameter(selected$chains))
  }
  full <- run(with_exposures)
  bare <- run(without)
  expect_identical(bare$kept, 1:2)
  expect_null(bare$pooled$exposures)
  expect_null(bare$summary$exposures)
  expect_named(bare$summary$model_intervals$A, "signatures")
  expect_named(bare$draws$modality$A, "signatures")
  expect_false(any(startsWith(colnames(bare$scalars), "exposures")))
  # Everything else is what it is with the exposures
  expect_identical(bare$pooled$signatures, full$pooled$signatures)
  expect_identical(bare$pooled$joint, full$pooled$joint)
  expect_identical(bare$summary$parameters, full$summary$parameters)
  expect_named(bare$summary$parameters,
               c("correlation", "mu", "sigma", "epsilon"))
  expect_identical(dim(bare$pooled$joint$epsilon), c(40L, 3L, 2L))
  expect_identical(dim(bare$summary$intervals$epsilon$lower), c(3L, 2L))
  expect_identical(bare$diagnostics$per_parameter, bare$per_parameter)
  expect_false(anyNA(bare$diagnostics$per_chain$rhat))
  expect_identical(bare$draws$joint, full$draws$joint)
  in_both <- !startsWith(full$per_parameter$parameter, "exposures")
  expect_equal(as.list(bare$per_parameter),
               as.list(full$per_parameter[in_both, ]))
  # The switched draw was put back, and its joint parameters with it
  expect_equal(full$chains[[1]], in_order)
})

test_that(".amlp() is the Pritchard et al. approximation", {
  log_lik <- c(-100, -102, -98)
  deviance <- -2 * log_lik
  expected <- -0.5 * (mean(deviance) + mean((deviance - 200)^2) / 4)
  expect_equal(musicatk:::.amlp(log_lik), expected)
  expect_equal(musicatk:::.amlp(log_lik), -0.5 * (200 + (32 / 3) / 4))
})

test_that("the best chain survives the R-hat filter and wins the Borda count", {
  per_chain <- data.frame(
    chain = 1:4, status = "ok", mean_lp = c(-10, -12, -11, -9),
    amlp = c(-20, -19, -25, -30), rhat = c(1.01, 1.02, 1.03, 1.2)
  )
  best <- musicatk:::.best_chain(per_chain, "nuts", 1.05)
  # Chain 4 fails R-hat; among 1-3, mean_lp ranks 1, 3, 2 (points 2, 0, 1)
  # and amlp ranks 2, 1, 3 (points 1, 2, 0): totals 3, 2, 1
  expect_equal(best$per_chain$borda, c(3, 2, 1, NA))
  expect_equal(best$per_chain$reference, c(TRUE, FALSE, FALSE, FALSE))
  expect_equal(best$survivors, 1:3)
  expect_equal(best$threshold, 1.05)

  # A tie goes to the higher mean_lp, then the lower chain number
  tie <- data.frame(chain = 1:2, status = "ok", mean_lp = c(-11, -10),
                    amlp = c(-19, -20), rhat = c(1, 1))
  expect_equal(musicatk:::.best_chain(tie, "nuts", 1.05)$per_chain$reference,
               c(FALSE, TRUE))
  tie$mean_lp <- c(-10, -10)
  tie$amlp <- c(-20, -20)
  expect_equal(musicatk:::.best_chain(tie, "nuts", 1.05)$per_chain$reference,
               c(TRUE, FALSE))

  # When every chain fails, the threshold is relaxed so one survives
  all_fail <- per_chain
  all_fail$rhat <- c(1.3, 1.1, 1.2, 1.4)
  expect_warning(
    relaxed <- musicatk:::.best_chain(all_fail, "nuts", 1.05),
    regexp = paste0("No chain had split R-hat below 1.05; using 1.1, ",
                    "the smallest of any chain")
  )
  expect_equal(relaxed$threshold, 1.1)
  expect_equal(relaxed$survivors, 2L)
  expect_equal(relaxed$per_chain$reference, c(FALSE, TRUE, FALSE, FALSE))

  # Failed chains never survive
  failed <- per_chain
  failed$status[1] <- "Error: no draws"
  failed$mean_lp[1] <- NA
  failed$amlp[1] <- NA
  failed$rhat[1] <- NA
  expect_equal(musicatk:::.best_chain(failed, "nuts", 1.05)$survivors, 2:3)

  # ADVI: the highest amlp among successful runs
  advi <- data.frame(chain = 1:3, status = c("ok", "ok", "Error: failed"),
                     mean_lp = NA, amlp = c(-20, -19, NA), rhat = NA)
  best <- musicatk:::.best_chain(advi, "advi", 1.05)
  expect_equal(best$per_chain$reference, c(FALSE, TRUE, FALSE))
  expect_equal(best$survivors, 1:2)
  expect_true(all(is.na(best$per_chain$borda)))
})

test_that("chains agree when their matched signatures are similar enough", {
  reference <- list(A = diag(3) + 0.05, B = cbind(c(1, 0.1)))
  close <- list(A = (diag(3) + 0.05)[, c(2, 3, 1)], B = cbind(c(0.9, 0.2)))
  match <- musicatk:::.motive_matcher(list(signatures = reference),
                                      list(signatures = close))
  expect_true(all(match$score >= 0.9))
  expect_equal(match$permutations, list(A = c(3L, 1L, 2L), B = 1L))
  # The joint labels run over A's signatures, then B's
  expect_equal(match$joint, c(3L, 1L, 2L, 4L))
  expect_named(match$score, c("A", "B"))

  # Whether a chain is pooled turns on the lowest score
  chains <- list(.toy_chain(seed = 1, lp = -90),
                 .toy_chain(seed = 2, b = cbind(c(0.3, 0.5, 0.2))))
  per_chain <- data.frame(chain = 1:2, status = "ok", mean_lp = c(-90, -100),
                          amlp = c(-90, -100), rhat = 1)
  score <- musicatk:::.motive_matcher(
    musicatk:::.chain_point(chains[[1]]), musicatk:::.chain_point(chains[[2]])
  )$score
  expect_lt(score[["B"]], score[["A"]])
  agrees_at <- function(threshold) {
    musicatk:::.select_chains(
      chains, per_chain, "nuts", "pool",
      list(rhat_threshold = 1.05, pool_threshold = threshold),
      musicatk:::.motive_matcher
    )$per_chain$agrees[2]
  }
  expect_true(agrees_at(min(score) - 1e-6))
  expect_false(agrees_at(min(score) + 1e-6))
})

test_that("NUTS chains keep Stan's chain IDs when one fails", {
  chains <- list(.toy_chain(seed = 1), .toy_chain(seed = 3))
  sampler <- list(
    cbind(divergent__ = c(0, 1, 0), treedepth__ = c(10, 3, 10)),
    cbind(divergent__ = c(0, 0, 0), treedepth__ = c(2, 3, 4))
  )
  # Chain 2 of 3 failed: the fit holds chains 1 and 3
  per_chain <- musicatk:::.nuts_per_chain(c(1L, 3L), 3, chains,
    seconds = c(5, 6), sampler = sampler, max_treedepth = 10,
    rhat_quantile = 0.99
  )
  expect_identical(per_chain$chain, 1:3)
  expect_identical(per_chain$status[c(1, 3)], c("ok", "ok"))
  expect_match(per_chain$status[2], "Sampling failed for this chain")
  expect_equal(per_chain$seconds, c(5, NA, 6))
  expect_equal(per_chain$n_divergent, c(1, NA, 0))
  expect_equal(per_chain$n_max_treedepth, c(2, NA, 0))
  expect_equal(per_chain$mean_lp[3], mean(chains[[2]]$lp))
  expect_true(is.na(per_chain$amlp[2]))
  expect_false(is.na(per_chain$max_rhat[3]))
  expect_identical(is.na(per_chain$rhat), c(FALSE, TRUE, FALSE))
})

test_that(".chain_rhat() takes a quantile of the split R-hats", {
  chain <- .drifting_chain("exposures")
  expect_gte(ncol(musicatk:::.chain_scalars(chain)), 101)
  rhat <- musicatk:::.chain_rhat(chain, 0.99)
  expect_named(rhat, c("rhat", "max_rhat"))
  # The one drifting scalar is in the ignored 1%, but still in the maximum
  expect_lt(rhat[["rhat"]], 1.05)
  expect_gt(rhat[["max_rhat"]], 1.05)
  # At 1 the rule is the maximum, exactly
  at_1 <- musicatk:::.chain_rhat(chain, 1)
  expect_identical(at_1[["rhat"]], at_1[["max_rhat"]])
  expect_identical(at_1[["max_rhat"]], rhat[["max_rhat"]])

  # Constant quantities have no R-hat and don't count towards the quantile
  values <- apply(musicatk:::.chain_scalars(chain), 2, posterior::rhat)
  expect_true(anyNA(values))
  expect_equal(rhat[["rhat"]],
               stats::quantile(values[!is.na(values)], 0.99, names = FALSE))
  constant <- chain
  constant$signatures <- lapply(constant$signatures, function(x) x * 0 + 1)
  constant$exposures <- NULL
  constant$joint <- lapply(constant$joint, function(x) x * 0 + 1)
  expect_identical(musicatk:::.chain_rhat(constant, 0.99),
                   c(rhat = NA_real_, max_rhat = NA_real_))
})

test_that("control$rhat_quantile decides whether a drifting chain survives", {
  # Chain 1 fits better, but one of its 200 scalars drifts
  chains <- list(.drifting_chain("exposures", lp = -90),
                 .toy_chain(n = 400, seed = 2, lp = -100))
  sampler <- list(cbind(divergent__ = 0, treedepth__ = 3))[c(1, 1)]
  survivors_at <- function(quantile) {
    per_chain <- musicatk:::.nuts_per_chain(1:2, 2, chains,
      seconds = c(1, 1), sampler = sampler, max_treedepth = 10,
      rhat_quantile = quantile
    )
    musicatk:::.best_chain(per_chain, "nuts", 1.05)
  }
  at_99 <- survivors_at(0.99)
  expect_identical(at_99$survivors, 1:2)
  expect_identical(at_99$per_chain$reference, c(TRUE, FALSE))
  at_1 <- survivors_at(1)
  expect_identical(at_1$survivors, 2L)
  expect_identical(at_1$per_chain$reference, c(FALSE, TRUE))
})

test_that("high R-hat in the kept draws names the core parameters", {
  warnings_of <- function(chain) {
    per_chain <- musicatk:::.nuts_per_chain(1L, 1, list(chain), seconds = 1,
      sampler = list(cbind(divergent__ = 0, treedepth__ = 3)),
      max_treedepth = 10, rhat_quantile = 0.99
    )
    control <- list(rhat_threshold = 1.05, pool_threshold = 0.9)
    messages <- character()
    withCallingHandlers({
      selected <- musicatk:::.select_chains(list(chain), per_chain, "nuts",
                                            "best", control,
                                            musicatk:::.motive_matcher)
      musicatk:::.multimodal_diagnostics(selected, "nuts", control)
    }, warning = function(w) {
      messages <<- c(messages, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
    messages
  }
  count <- "1 parameters have R-hat above 1.05 in the kept draws."
  # An exposure affects one sample; mu affects them all
  expect_identical(warnings_of(.drifting_chain("exposures")), count)
  expect_identical(warnings_of(.drifting_chain("mu")), c(count, paste0(
    "1 of these are core parameters (mu[A:Signature1]), which affect every ",
    "sample. Check them with plot_diagnostics(type = \"parameters\")."
  )))
  # Six of 200 parameters are more than the ignored 1%, so the threshold is
  # relaxed too. A long list of names is cut.
  chain <- .drifting_chain("mu")
  chain$joint$mu[] <- chain$joint$mu[, 1]
  chain$joint$sigma[] <- chain$joint$mu[, 1]
  messages <- warnings_of(chain)
  expect_length(messages, 3)
  expect_match(messages[1], "No chain had split R-hat below 1.05")
  expect_match(messages[3], fixed = TRUE, paste0(
    "6 of these are core parameters (mu[A:Signature1], mu[A:Signature2], ",
    "mu[B:Signature1], sigma[A:Signature1], sigma[A:Signature2], ...), which"
  ))
})

test_that("the R-hat warnings can be limited to some parameters", {
  chain <- .drifting_chain("mu")
  per_chain <- musicatk:::.nuts_per_chain(1L, 1, list(chain), seconds = 1,
    sampler = list(cbind(divergent__ = 0, treedepth__ = 3)),
    max_treedepth = 10, rhat_quantile = 0.99
  )
  control <- list(rhat_threshold = 1.05, pool_threshold = 0.9)
  selected <- musicatk:::.select_chains(list(chain), per_chain, "nuts",
                                        "best", control,
                                        musicatk:::.motive_matcher)
  diagnose <- function(warn_on) {
    musicatk:::.multimodal_diagnostics(selected, "nuts", control,
                                       warn_on = warn_on)
  }
  # The drifting parameter is left out of the warnings, not out of the table
  expect_no_warning(quiet <- diagnose(warn_on = "mu[A:Signature2]"))
  expect_true("mu[A:Signature1]" %in% quiet$per_parameter$parameter)
  # and the table marks the parameters that were checked
  expect_identical(quiet$per_parameter$stored,
                   quiet$per_parameter$parameter == "mu[A:Signature2]")
  expect_null(suppressWarnings(diagnose(warn_on = NULL))$per_parameter$stored)
  for (warn_on in list("mu[A:Signature1]", NULL)) {
    warnings <- testthat::capture_warnings(diagnose(warn_on = warn_on))
    expect_identical(warnings[1],
                     "1 parameters have R-hat above 1.05 in the kept draws.")
  }
})

test_that(".select_chains() pools only the chains that agree", {
  other <- cbind(c(0.1, 0.7, 0.1, 0.1), c(0.1, 0.1, 0.7, 0.1))
  chains <- list(
    .toy_chain(seed = 1, lp = -90),
    # The same signatures with A's labels switched
    .toy_chain(seed = 2, order = 2:1),
    # Different signatures
    .toy_chain(seed = 3, a = other),
    NULL
  )
  per_chain <- data.frame(
    chain = 1:4, status = c("ok", "ok", "ok", "Sampling failed"),
    mean_lp = c(-90, -100, -100, NA), amlp = c(-90, -100, -110, NA),
    rhat = c(1, 1, 1, NA)
  )
  control <- list(rhat_threshold = 1.05, pool_threshold = 0.9)

  best <- musicatk:::.select_chains(chains, per_chain, "nuts", "best",
                                    control, musicatk:::.motive_matcher)
  expect_identical(best$kept, 1L)
  expect_identical(best$per_chain$kept, c(TRUE, FALSE, FALSE, FALSE))
  expect_identical(best$per_chain$agrees, c(TRUE, NA, NA, NA))

  pooled <- musicatk:::.select_chains(chains, per_chain, "nuts", "pool",
                                      control, musicatk:::.motive_matcher)
  expect_identical(pooled$kept, 1:2)
  expect_identical(pooled$per_chain$agrees, c(TRUE, TRUE, FALSE, NA))
  expect_identical(pooled$per_chain$kept, c(TRUE, TRUE, FALSE, FALSE))
  # The agreeing chain was put in the reference's label order
  reference <- musicatk:::.chain_point(pooled$chains[[1]])$signatures$A
  aligned <- musicatk:::.chain_point(pooled$chains[[2]])$signatures$A
  expect_gt(min(diag(musicatk:::.cosine(reference, aligned))), 0.99)
  pooled_chain <- musicatk:::.pool_chains(pooled$chains, pooled$kept)
  expect_identical(pooled_chain$chain, rep(1:2, each = 20))
  expect_identical(dim(pooled_chain$signatures$A), c(40L, 4L, 2L))
})

test_that("motive() checks its arguments before fitting", {
  m <- .simulate_motive()$musica
  call_motive <- function(...) {
    args <- list(musica = m, modality = c("SBS96", "TOYA"),
                 num_signatures = c(2, 1))
    changes <- list(...)
    args[names(changes)] <- changes
    do.call(motive, args)
  }
  expect_error(call_motive(musica = 1), "'musica' must be a musica object")
  for (bad in list("NOPE", c("SBS96", "SBS96"), character(0), 1)) {
    expect_error(call_motive(modality = bad),
                 "'modality' must be unique names of count tables")
  }
  for (bad in list(0, 1.5, c(1, 2, 3), "a", c(TOYA = 1, NOPE = 2))) {
    expect_error(call_motive(num_signatures = bad),
                 "'num_signatures' must be whole numbers of at least 1")
  }
  expect_error(call_motive(algorithm = "map"), "should be one of")
  expect_error(call_motive(chain_selection = "all"), "should be one of")
  for (arg in c("chains", "iter_warmup", "iter_sampling", "cores")) {
    for (bad in list(0, 1.5, c(1, 2), "a")) {
      expect_error(do.call(call_motive, stats::setNames(list(bad), arg)),
                   paste0("'", arg, "' must be one whole number of at least 1"))
    }
  }
  for (bad in list(1.5, -1, 3e9)) {
    expect_error(call_motive(seed = bad),
                 "'seed' must be one whole number from 0 to")
  }
  for (arg in c("keep_draws", "overwrite", "verbose")) {
    expect_error(do.call(call_motive, stats::setNames(list(NA), arg)),
                 paste0("'", arg, "' must be TRUE or FALSE"))
  }
  expect_error(call_motive(result_name = ""),
               "'result_name' must be a single non-empty string")
  expect_error(call_motive(model_id = c("a", "b")),
               "'model_id' must be NULL or a single non-empty string")
  expect_error(call_motive(priors = list(alpha = 1)),
               "'priors' must be made with motive_priors\\(\\)")
  edited <- motive_priors()
  edited$lkj <- -1
  expect_error(call_motive(priors = edited),
               "'priors' must be made with motive_priors\\(\\): 'lkj'")
  expect_error(call_motive(control = list(adapt_delta = 0.95, nope = 1)),
               "Unknown 'control' entries: nope. Valid entries: adapt_delta")
  expect_error(call_motive(control = list(probs = c(0.9, 0.1),
                                          adapt_delta = 1,
                                          advi_algorithm = "other")),
               "Invalid 'control' entries: adapt_delta, probs, advi_algorithm")
  for (bad in list(0, 1.01, -0.5, NA_real_, c(0.9, 0.99), "0.99")) {
    expect_error(call_motive(control = list(rhat_quantile = bad)),
                 "Invalid 'control' entries: rhat_quantile. See \\?motive")
  }
  expect_error(call_motive(save_fit = file.path(tempdir(), "no", "fit.rds")),
               "'save_fit' must be the path of a new file")
  existing <- withr::local_tempfile(fileext = ".rds")
  writeLines("x", existing)
  expect_error(call_motive(save_fit = existing),
               "'save_fit' must be the path of a new file")
})

# End-to-end tests: Stan ----------------------------------------------------
# Short runs on simulated data. Short NUTS runs don't converge, so their
# R-hat warnings are expected and suppressed, except where tested.

test_that("motive() fits and stores a NUTS model", {
  sim <- .simulate_motive()
  fit_file <- withr::local_tempfile(fileext = ".rds")
  m <- suppressWarnings(motive(sim$musica, c("SBS96", "TOYA"), c(2, 1),
    chains = 2, iter_warmup = 60, iter_sampling = 60, keep_draws = TRUE,
    save_fit = fit_file, verbose = FALSE
  ))
  joint <- get_multimodal(m, "result", "motive_2_1")
  expect_s4_class(joint, "multimodal_model")
  expect_identical(modality(joint), c("SBS96", "TOYA"))
  expect_identical(num_signatures(joint), c(SBS96 = 2L, TOYA = 1L))
  labels <- c("SBS96:Signature1", "SBS96:Signature2", "TOYA:Signature1")
  expect_identical(signature_map(joint)$label, labels)

  # Per-modality models: posterior means with intervals around them
  sbs <- signatures(m, "result", "SBS96", "motive_2_1")
  expect_identical(colnames(sbs), c("Signature1", "Signature2"))
  expect_identical(rownames(sbs), rownames(sim$truth$counts$SBS96))
  expect_equal(unname(colSums(sbs)), c(1, 1))
  toya_exposures <- exposures(m, "result", "TOYA", "motive_2_1")
  expect_identical(colnames(toya_exposures), sample_names(sim$musica))
  intervals <- credible_intervals(m, "result", "TOYA", "motive_2_1")
  expect_named(intervals, c("signatures", "exposures"))
  expect_true(all(intervals$exposures$lower <= toya_exposures &
                    toya_exposures <= intervals$exposures$upper))
  expect_identical(intervals$exposures$probs, c(0.025, 0.975))
  sbs_intervals <- credible_intervals(m, "result", "SBS96",
                                      "motive_2_1")$signatures
  expect_identical(dimnames(sbs_intervals$lower), dimnames(sbs))
  # The stored signatures are renormalized means, so allow for rounding
  expect_true(all(sbs_intervals$lower <= sbs + 1e-8 &
                    sbs - 1e-8 <= sbs_intervals$upper))

  # Joint parameters
  correlation <- other_parameters(joint, "correlation")
  expect_identical(dimnames(correlation), list(labels, labels))
  expect_equal(unname(diag(correlation)), rep(1, 3))
  expect_named(other_parameters(joint, "mu"), labels)
  mu <- other_parameters(joint, "mu")
  expect_true(all(credible_intervals(joint, "mu")$lower <= mu &
                    mu <= credible_intervals(joint, "mu")$upper))

  # Diagnostics and settings
  per_chain <- diagnostics(joint)$per_chain
  expect_named(per_chain, c(
    "chain", "status", "seconds", "mean_lp", "amlp", "rhat", "max_rhat",
    "n_divergent", "n_max_treedepth", "borda", "agrees", "kept", "reference"
  ))
  expect_identical(nrow(per_chain), 2L)
  expect_identical(sum(per_chain$kept), 1L)
  expect_identical(per_chain$kept, per_chain$reference)
  expect_true(all(per_chain$rhat <= per_chain$max_rhat))
  per_parameter <- diagnostics(joint)$per_parameter
  expect_named(per_parameter, c("parameter", "rhat", "ess_bulk", "ess_tail"))
  expect_true("mu[TOYA:Signature1]" %in% per_parameter$parameter)
  expect_true(
    "correlation[SBS96:Signature1,TOYA:Signature1]" %in%
      per_parameter$parameter
  )
  # Every iteration's lp__ of every chain, warmup included
  lp_trace <- diagnostics(joint)$lp_trace
  expect_named(lp_trace, c("chain", "iteration", "warmup", "lp"))
  expect_identical(nrow(lp_trace), 240L)
  expect_identical(sort(unique(lp_trace$chain)),
                   per_chain$chain[per_chain$status == "ok"])
  expect_identical(lp_trace$warmup, lp_trace$iteration <= 60)
  expect_setequal(lp_trace$iteration, 1:120)
  expect_true(all(is.finite(lp_trace$lp)))
  settings <- fit_settings(joint)
  expect_named(settings, c(
    "engine", "algorithm", "seed", "chains", "iter_warmup", "iter_sampling",
    "control", "priors", "chain_selection", "kept_chains",
    "dropped_samples", "runtime", "versions"
  ))
  expect_identical(settings$engine, "stan")
  expect_identical(settings$algorithm, "nuts")
  expect_identical(settings$kept_chains, per_chain$chain[per_chain$kept])
  expect_named(settings$versions, c("musicatk", "rstan", "StanHeaders"))
  expect_equal(settings$priors$alpha$TOYA, rep(0.25, 10))
  expect_named(settings$control$probs, NULL)
  expect_identical(settings$control$rhat_quantile, 0.99)

  # Draws and the saved fit
  draws <- posterior_draws(joint)
  expect_length(draws$chain, 60)
  expect_identical(dim(draws$modality$SBS96$signatures), c(60L, 96L, 2L))
  expect_identical(dim(draws$modality$TOYA$exposures), c(60L, 1L, 12L))
  expect_identical(dim(draws$joint$correlation), c(60L, 3L, 3L))
  expect_identical(dimnames(draws$modality$SBS96$signatures)[2:3],
                   dimnames(sbs))
  expect_identical(dimnames(draws$modality$TOYA$exposures)[2:3],
                   dimnames(toya_exposures))
  expect_identical(dimnames(draws$joint$correlation)[2:3],
                   list(labels, labels))
  expect_identical(colnames(draws$joint$mu), labels)
  expect_s4_class(readRDS(fit_file), "stanfit")

  # Downstream functions work on a modality
  expect_s3_class(plot_signatures(m, "motive_2_1", modality = "SBS96"),
                  "ggplot")

  # The model ID is taken: stop before fitting, unless overwrite = TRUE
  expect_error(
    motive(m, c("SBS96", "TOYA"), c(2, 1), verbose = FALSE),
    regexp = "A model named 'motive_2_1' already exists"
  )
})

test_that("chain_selection = 'pool' pools the chains that agree", {
  sim <- .simulate_motive()
  m <- suppressWarnings(motive(sim$musica, c("SBS96", "TOYA"), c(2, 1),
    chains = 2, iter_warmup = 60, iter_sampling = 60,
    chain_selection = "pool", keep_draws = TRUE, verbose = FALSE,
    control = list(pool_threshold = 0.5, rhat_threshold = 10)
  ))
  joint <- get_multimodal(m, "result", "motive_2_1")
  per_chain <- diagnostics(joint)$per_chain
  kept <- per_chain$chain[per_chain$kept]
  expect_identical(fit_settings(joint)$kept_chains, kept)
  expect_identical(per_chain$kept, per_chain$agrees %in% TRUE)
  expect_length(posterior_draws(joint)$chain, 60 * length(kept))
  expect_setequal(unique(posterior_draws(joint)$chain), kept)
})

test_that("motive() fits with ADVI", {
  sim <- .simulate_motive()
  fit_file <- withr::local_tempfile(fileext = ".rds")
  m <- suppressWarnings(motive(sim$musica, c("SBS96", "TOYA"), c(2, 1),
    algorithm = "advi", chains = 2, iter_sampling = 40,
    control = list(advi_iter = 2000), keep_draws = TRUE,
    save_fit = fit_file, verbose = FALSE
  ))
  joint <- get_multimodal(m, "result", "motive_2_1")
  per_chain <- diagnostics(joint)$per_chain
  ok <- per_chain$status == "ok"
  expect_true(any(ok))
  expect_true(all(is.na(per_chain$mean_lp)))
  expect_true(all(is.na(per_chain$rhat)))
  reference <- which(per_chain$reference)
  expect_identical(per_chain$amlp[reference], max(per_chain$amlp[ok]))
  expect_null(diagnostics(joint)$per_parameter)
  expect_null(diagnostics(joint)$lp_trace)
  # Each run gives exactly iter_sampling draws
  expect_length(posterior_draws(joint)$chain, 40)
  saved <- readRDS(fit_file)
  expect_length(saved, 2)
  for (run in saved[ok]) {
    expect_s4_class(run, "stanfit")
    expect_identical(dim(as.array(run))[1], 40L)
  }
  expect_identical(fit_settings(joint)$algorithm, "advi")
})

test_that("motive() fits three modalities and replaces a model", {
  sim <- .simulate_motive(k = c(SBS96 = 2, TOYA = 1, TOYB = 2))
  m <- suppressWarnings(motive(sim$musica, c("SBS96", "TOYA", "TOYB"),
    c(SBS96 = 2, TOYB = 2, TOYA = 1), algorithm = "advi", chains = 1,
    iter_sampling = 20, control = list(advi_iter = 1000),
    model_id = "three", verbose = FALSE
  ))
  joint <- get_multimodal(m, "result", "three")
  expect_identical(num_signatures(joint), c(SBS96 = 2L, TOYA = 1L, TOYB = 2L))
  expect_true(methods::validObject(m))

  m <- suppressWarnings(motive(m, "TOYB", 1, algorithm = "advi", chains = 1,
    iter_sampling = 20, control = list(advi_iter = 1000),
    model_id = "three", overwrite = TRUE, verbose = FALSE
  ))
  joint <- get_multimodal(m, "result", "three")
  expect_identical(modality(joint), "TOYB")
  expect_null(get_model(m, "result", "SBS96", "three"))
  expect_true(methods::validObject(m))
})

test_that("motive() recovers simulated signatures and correlation", {
  sim <- .simulate_motive(n_samples = 60, k = c(SBS96 = 3, TOYA = 2),
                          scale = 500, seed = 3)
  # NUTS, because ADVI often misses these signatures. Starting at the true
  # values lets a short run with a shallow tree depth check that the
  # posterior stays there.
  inits <- .motive_true_inits(sim$truth, scale = 500)
  local_mocked_bindings(.motive_inits = function(priors, k, chains, seed) {
    rep(list(inits), chains)
  })
  m <- suppressWarnings(motive(sim$musica, c("SBS96", "TOYA"), c(3, 2),
    algorithm = "nuts", chains = 1, iter_warmup = 50, iter_sampling = 50,
    control = list(max_treedepth = 6), verbose = FALSE
  ))
  for (modality in c("SBS96", "TOYA")) {
    estimate <- signatures(m, "result", modality, "motive_3_2")
    match <- musicatk:::.match_signatures(sim$truth$signatures[[modality]],
                                          estimate)
    expect_gt(min(match$similarity), 0.9)
  }
  # The truly correlated pair has the largest cross-modality correlation
  correlation <- other_parameters(
    get_multimodal(m, "result", "motive_3_2"), "correlation"
  )
  sbs_match <- musicatk:::.match_signatures(
    sim$truth$signatures$SBS96,
    signatures(m, "result", "SBS96", "motive_3_2")
  )$permutation
  toya_match <- musicatk:::.match_signatures(
    sim$truth$signatures$TOYA,
    signatures(m, "result", "TOYA", "motive_3_2")
  )$permutation
  cross <- correlation[1:3, 4:5]
  expect_identical(
    unname(which(cross == max(cross), arr.ind = TRUE)[1, ]),
    c(sbs_match[1], toya_match[1])
  )
})
