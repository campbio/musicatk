# motet(): the unit tests need no Stan; the end-to-end tests fit simulated
# data (helper-motet.R) with short runs.

test_that("motet_priors() has the documented defaults and checks input", {
  expect_identical(motet_priors(), list(
    alpha = NULL, mu = NULL, sigma = c(shape = 3, rate = 3), lkj = 0.5,
    theta = 2
  ))
  priors <- motet_priors(alpha = list(SBS96 = 1), mu = c(2, 0.1),
                         sigma = c(1, 2), lkj = 1, theta = c(SBS96 = 0.5))
  expect_identical(priors$mu, c(shape = 2, scale = 0.1))
  expect_identical(priors$sigma, c(shape = 1, rate = 2))
  expect_identical(priors$theta, c(SBS96 = 0.5))

  for (bad in list(0, c(1, 2), list(1), list(A = -1), "a")) {
    expect_error(motet_priors(alpha = bad), regexp = paste(
      "'alpha' must be NULL, one positive number, or a list named by",
      "modality of positive numbers."
    ))
  }
  for (bad in list(1, c(1, 0), c(1, 2, 3), list(A = c(1, 2)),
                   c(shape = 1, nope = 2))) {
    expect_error(motet_priors(mu = bad), regexp =
                   "'mu' must be NULL or two positive numbers \\(shape, scale")
  }
  for (bad in list(NULL, 1, c(1, -1), list(A = c(1, 2)),
                   c(shape = 1, scale = 2))) {
    expect_error(motet_priors(sigma = bad), regexp =
                   "'sigma' must be two positive numbers \\(shape, rate\\)")
  }
  # Named values may be given in either order
  expect_identical(motet_priors(mu = c(scale = 0.1, shape = 2))$mu,
                   c(shape = 2, scale = 0.1))
  expect_identical(motet_priors(sigma = c(rate = 1, shape = 3))$sigma,
                   c(shape = 3, rate = 1))
  for (bad in list(NULL, 0, c(1, 1), "a")) {
    expect_error(motet_priors(lkj = bad),
                 regexp = "'lkj' must be one positive number")
  }
  for (bad in list(NULL, 0, c(1, 2), c(A = 1, A = 2), c(A = 1, 2),
                   list(A = 1))) {
    expect_error(motet_priors(theta = bad), regexp = paste(
      "'theta' must be one positive number, or positive numbers named by",
      "modality."
    ))
  }
})

test_that("motet_pruning() has the documented defaults and checks input", {
  expect_identical(motet_pruning(), list(
    min_contribution = 0.05, peak_contribution = 0.3, min_count = 10,
    min_samples = 1
  ))
  # min_samples is last, so the existing arguments keep their positions
  expect_identical(motet_pruning(0, 1, 0), list(
    min_contribution = 0, peak_contribution = 1, min_count = 0,
    min_samples = 1
  ))
  expect_identical(motet_pruning(min_samples = 3)$min_samples, 3)
  for (arg in c("min_contribution", "peak_contribution")) {
    for (bad in list(-0.1, 1.1, NA_real_, c(0.1, 0.2), "0.1", NULL)) {
      expect_error(
        do.call(motet_pruning, stats::setNames(list(bad), arg)),
        regexp = paste0("'", arg, "' must be one number between 0 and 1")
      )
    }
  }
  for (bad in list(-1, NA_real_, Inf, c(1, 2), "1")) {
    expect_error(motet_pruning(min_count = bad),
                 regexp = "'min_count' must be one number that is not negative")
  }
  for (bad in list(0, 1.5, -1, NA_real_, Inf, c(1, 2), "1", NULL)) {
    expect_error(motet_pruning(min_samples = bad), regexp =
                   "'min_samples' must be one whole number of at least 1")
  }
})

test_that("MOTET's priors are resolved against the fitted modalities", {
  counts <- .simulate_motet()$truth$counts
  resolve <- function(...) {
    musicatk:::.motet_resolve_priors(motet_priors(...), counts, 3, TRUE)
  }
  modalities <- c("SBS96", "TOYA", "TOYB")
  resolved <- resolve()
  expect_named(resolved, c("alpha", "mu", "sigma", "lkj", "theta"))
  expect_equal(resolved$alpha, list(
    SBS96 = rep(0.5, 96), TOYA = rep(0.25, 10), TOYB = rep(0.25, 10)
  ))
  expect_equal(resolved$sigma, c(shape = 3, rate = 3))
  expect_equal(resolved$lkj, 0.5)
  # theta: one value for all, or by name, in the order of the modalities
  expect_equal(resolved$theta, stats::setNames(rep(2, 3), modalities))
  expect_equal(resolve(theta = 0.7)$theta,
               stats::setNames(rep(0.7, 3), modalities))
  expect_equal(resolve(theta = c(TOYB = 5, SBS96 = 1))$theta,
               c(SBS96 = 1, TOYA = 2, TOYB = 5))
  expect_equal(resolve(mu = c(3, 4))$mu, c(shape = 3, scale = 4))

  expect_error(resolve(theta = c(NOPE = 1)), regexp =
                 "'theta' has entries for modalities that are not fitted: NOPE")
  expect_error(resolve(alpha = list(NOPE = 1)), regexp =
                 "'alpha' has entries for modalities that are not fitted: NOPE")
  expect_error(resolve(alpha = list(TOYA = 1:3)), regexp =
                 "'alpha' for modality 'TOYA' must have one value or 10 values")
})

test_that("the mu prior depends on the offset", {
  counts <- .simulate_motet(seed = 1)$truth$counts
  other_counts <- .simulate_motet(seed = 2, burden = 900)$truth$counts
  mu_of <- function(counts, k, offset) {
    musicatk:::.motet_resolve_priors(motet_priors(), counts, k, offset)$mu
  }
  # With the offset: median 1/K, whatever the data
  mu <- mu_of(counts, 4, TRUE)
  expect_named(mu, c("shape", "scale"))
  expect_equal(mu[["shape"]], 2)
  expect_equal(mu[["scale"]] / stats::qgamma(0.5, mu[["shape"]]), 1 / 4)
  expect_identical(mu_of(other_counts, 4, TRUE), mu)

  # Without it: tuned from each sample's total over all modalities
  totals <- Reduce(`+`, lapply(counts, colSums))
  expect_equal(mu_of(counts, 3, FALSE), musicatk:::.tune_mu(
    totals / 3, what = "", hint = ""
  ))
  constant <- lapply(counts, function(x) {
    x[] <- 1
    x
  })
  expect_error(mu_of(constant, 3, FALSE), regexp = paste(
    "Could not tune the prior of 'mu'. Set it with",
    "motet_priors\\(mu = c\\(shape, scale\\)\\)"
  ))
})

test_that("MOTET's data are flattened for Stan", {
  counts <- .simulate_motet()$truth$counts
  stan_data <- function(offset) {
    priors <- musicatk:::.motet_resolve_priors(
      motet_priors(theta = c(TOYA = 7)), counts, 3, offset
    )
    musicatk:::.motet_stan_data(counts, 3, priors, offset)
  }
  data <- stan_data(TRUE)
  expect_identical(c(data$M, data$N, data$K), c(3L, 12L, 3L))
  expect_identical(as.vector(data$D), c(96L, 10L, 10L))
  expect_equal(data$theta, c(2, 7, 2))
  expect_equal(data$alpha, rep(c(0.5, 0.25), c(96, 20)))
  expect_identical(data$use_jacobian, 1L)
  start <- 0
  for (modality in names(counts)) {
    table <- counts[[modality]]
    flat <- data$counts[start + seq_along(table)]
    expect_equal(matrix(flat, nrow(table)), unname(table))
    start <- start + length(table)
  }
  expect_length(data$counts, start)
  # The offset is each sample's total over all modalities
  expect_equal(data$coverage,
               unname(Reduce(`+`, lapply(counts, colSums))))
  expect_identical(stan_data(FALSE)$coverage, rep(1, 12))
})

test_that("MOTET's initial values start near the prior", {
  priors <- list(mu = c(shape = 2, scale = stats::qgamma(0.5, 2) / 4))
  inits <- musicatk:::.motet_inits(priors, 4, chains = 2, seed = 1)
  expect_length(inits, 2)
  expect_identical(inits[[1]]$L, diag(4))
  for (init in inits) {
    # The prior's median, 1/4, times one jitter per chain
    expect_length(unique(init$mu), 1)
    expect_length(init$mu, 4)
    expect_lt(abs(log(init$mu[1] * 4)), 0.5)
  }
  expect_false(inits[[1]]$mu[1] == inits[[2]]$mu[1])
  expect_identical(musicatk:::.motet_inits(priors, 4, 2, 1), inits)
})

test_that("a MOTET chain is read from Stan's column names", {
  motifs <- list(A = c("a1", "a2"), B = c("b1", "b2", "b3"))
  # 2 draws, 2 processes, 2 samples
  names <- c(
    paste0("psi[", 1:10, "]"),
    paste0("epsilon[", rep(1:2, 2), ",", rep(1:2, each = 2), "]"),
    paste0("lambda[", rep(1:2, 2), ",", rep(1:2, each = 2), "]"),
    "mu[1]", "mu[2]", "sigma[1]", "sigma[2]",
    paste0("correlation[", rep(1:2, 2), ",", rep(1:2, each = 2), "]"),
    "log_lik", "lp__"
  )
  # The value of a column is its position, plus 100 in the second draw.
  # The columns are shuffled, as they must be found by name.
  values <- rbind(seq_along(names), 100 + seq_along(names))
  colnames(values) <- names
  values <- values[, rev(names)]
  chain <- musicatk:::.motet_chain_from_values(values, 2, motifs,
                                               c("s1", "s2"))
  at <- function(name) unname(values[1, name])
  expect_named(chain$signatures, c("A", "B"))
  expect_identical(dimnames(chain$signatures$B),
                   list(NULL, motifs$B, c("MP1", "MP2")))
  expect_equal(unname(chain$signatures$A[1, , "MP2"]), c(3, 4))
  expect_equal(unname(chain$signatures$B[1, , "MP2"]), c(8, 9, 10))
  expect_equal(unname(chain$signatures$B[2, , "MP1"]), 100 + 5:7)
  expect_equal(chain$joint$epsilon[1, "MP1", "B"], at("epsilon[1,2]"))
  expect_equal(chain$joint$activity[1, "MP2", "s1"], at("lambda[2,1]"))
  expect_equal(chain$joint$mu[[1, "MP2"]], at("mu[2]"))
  expect_equal(chain$joint$sigma[[1, "MP1"]], at("sigma[1]"))
  expect_equal(chain$joint$correlation[1, "MP1", "MP2"],
               at("correlation[1,2]"))
  expect_equal(unname(chain$log_lik), unname(values[, "log_lik"]))
  expect_identical(chain$square, "correlation")
  # The modality exposures are derived later
  expect_null(chain$exposures)
  expect_true(all(is.na(
    musicatk:::.motet_chain_from_values(values, 2, motifs, c("s1", "s2"),
                                        has_lp = FALSE)$lp
  )))
})

# A point for the matcher: 'signatures' are motifs x processes by modality
.motet_point <- function(signatures, epsilon, activity) {
  list(signatures = signatures,
       joint = list(epsilon = epsilon, activity = activity))
}

test_that(".motet_matcher() recovers a known permutation", {
  point <- musicatk:::.chain_point(.toy_motet_chain(k = 4), 1)
  order <- c(3L, 1L, 4L, 2L)
  shuffled <- point
  shuffled$signatures <- lapply(point$signatures, function(x) x[, order])
  shuffled$joint$epsilon <- point$joint$epsilon[order, ]
  match <- musicatk:::.motet_matcher(point, shuffled)
  expect_named(match, c("permutations", "joint", "score"))
  # New process i is the shuffled process order(order)[i], in all modalities
  expect_identical(match$joint, order(order))
  expect_identical(match$permutations, list(A = order(order),
                                            B = order(order)))
  # epsilon must add up to 1 for a score of 1
  point$joint$epsilon <- point$joint$epsilon / rowSums(point$joint$epsilon)
  expect_equal(musicatk:::.motet_matcher(point, shuffled)$score, 1)
})

test_that(".motet_matcher() follows the modalities a process touches", {
  # The two references are swapped in A and in order in B
  one_hot <- diag(2) * 0.98 + 0.01
  reference <- list(A = one_hot, B = one_hot)
  estimate <- list(A = one_hot[, 2:1], B = one_hot)
  activity <- matrix(1, 2, 3)
  epsilon <- function(a) {
    cbind(A = c(a, a), B = 1 - c(a, a))
  }
  match_with <- function(a) {
    musicatk:::.motet_matcher(
      .motet_point(reference, epsilon(a), activity),
      .motet_point(estimate, epsilon(0.5), activity)
    )$joint
  }
  expect_identical(match_with(0.9), 2:1)
  expect_identical(match_with(0.1), 1:2)

  # Two estimates closest to the same reference still give a permutation,
  # and a signature with no finite similarity counts as 0
  estimate <- list(A = one_hot[, c(1, 1)], B = one_hot[, c(1, 1)])
  match <- musicatk:::.motet_matcher(
    .motet_point(reference, epsilon(0.5), activity),
    .motet_point(estimate, epsilon(0.5), activity)
  )
  expect_setequal(match$joint, 1:2)
  estimate$A[, 1] <- 0
  match <- musicatk:::.motet_matcher(
    .motet_point(reference, epsilon(0.5), activity),
    .motet_point(estimate, epsilon(0.5), activity)
  )
  expect_true(is.finite(match$score))
})

test_that("the score of two chains is weighted by activity", {
  motifs <- diag(4) * 0.96 + 0.01
  reference <- list(A = motifs[, 1:3], B = motifs[, 1:3])
  # The third process has almost no activity, and another signature
  estimate <- list(A = motifs[, c(1, 2, 4)], B = motifs[, c(1, 2, 4)])
  epsilon <- matrix(0.5, 3, 2, dimnames = list(NULL, c("A", "B")))
  score <- function(third) {
    musicatk:::.motet_matcher(
      .motet_point(reference, epsilon, rbind(c(50, 50), c(40, 60), third)),
      .motet_point(estimate, epsilon, matrix(1, 3, 2))
    )$score
  }
  expect_length(score(c(1, 1)), 1)
  expect_gt(score(c(1, 1)), 0.9)
  # As an unweighted mean it would be well below
  expect_lt(score(c(50, 50)), 0.9)
})

test_that(".permute_chain() moves a MOTET chain's processes", {
  chain <- .toy_motet_chain(k = 3)
  order <- c(2L, 3L, 1L)
  permuted <- musicatk:::.permute_chain(chain, list(A = order, B = order),
                                        joint = order)
  expect_identical(unname(permuted$joint$correlation),
                   unname(chain$joint$correlation[, order, order]))
  for (name in c("epsilon", "activity")) {
    expect_identical(unname(permuted$joint[[name]]),
                     unname(chain$joint[[name]][, order, ]))
  }
  expect_identical(unname(permuted$joint$mu),
                   unname(chain$joint$mu[, order]))
  expect_identical(lapply(permuted$joint, dimnames),
                   lapply(chain$joint, dimnames))
})

test_that("the modality exposures are derived draw by draw", {
  chain <- .toy_motet_chain(n = 6, k = 3)
  exposures <- musicatk:::.motet_exposures(chain)
  expect_named(exposures, c("A", "B"))
  for (modality in c("A", "B")) {
    for (draw in 1:6) {
      expect_equal(
        exposures[[modality]][draw, , ],
        chain$joint$activity[draw, , ] *
          chain$joint$epsilon[draw, , modality]
      )
    }
  }
})

# Exposures and epsilon for the pruning tests: 'share' is processes x samples
# for each modality, and every sample has 'total' mutations in each
.pruning_case <- function(shares, total = 1000) {
  processes <- paste0("MP", seq_len(nrow(shares[[1]])))
  exposures <- lapply(shares, function(share) {
    dimnames(share) <- list(processes, paste0("s", seq_len(ncol(share))))
    sweep(share, 2, total, "*")
  })
  epsilon <- matrix(1 / length(shares), length(processes), length(shares),
                    dimnames = list(processes, names(shares)))
  list(exposures = exposures, epsilon = epsilon)
}
.prune <- function(case, ..., verbose = FALSE) {
  musicatk:::.motet_prune(case$exposures, case$epsilon, motet_pruning(...),
                          verbose = verbose)
}

test_that(".motet_contribution() measures a process's share of a modality", {
  # Four samples, the last with few mutations. MP1 is broad and owns the
  # small sample, MP2 is present in two samples and MP3 in one.
  exposure <- rbind(
    MP1 = c(600, 600, 600, 20),
    MP2 = c(400, 400, 0, 0),
    MP3 = c(0, 0, 400, 0)
  )
  colnames(exposure) <- paste0("s", 1:4)
  contribution <- function(...) {
    musicatk:::.motet_contribution(exposure, motet_pruning(...))
  }
  table <- contribution(peak_contribution = 0.5)
  expect_named(table, c("mean_share", "peak_share", "peak_count",
                        "peak_samples", "kept"))
  expect_equal(table$mean_share, c(0.7, 0.2, 0.1))
  # MP1 has the whole of the small sample; the others never reach half
  expect_equal(table$peak_share, c(1, 0.4, 0.4))
  expect_equal(table$peak_count, c(20, 400, 400))
  expect_identical(table$peak_samples, c(4L, 0L, 0L))

  # A sample below min_count counts towards none of the peak columns
  table <- contribution(peak_contribution = 0.5, min_count = 50)
  expect_equal(table$peak_share, c(0.6, 0.4, 0.4))
  expect_equal(table$peak_count, c(600, 400, 400))
  expect_identical(table$peak_samples, c(3L, 0L, 0L))

  # Every sample where the process reaches peak_contribution is counted
  expect_identical(contribution(peak_contribution = 0.4)$peak_samples,
                   c(4L, 2L, 1L))
  # A process with no mutations of its own never peaks, whatever the
  # thresholds, so peak_samples and peak_count agree
  empty <- rbind(MP1 = c(10, 10), MP2 = c(0, 0))
  table <- musicatk:::.motet_contribution(
    empty, motet_pruning(min_contribution = 0.1, peak_contribution = 0,
                         min_count = 0)
  )
  expect_identical(table$peak_samples, c(2L, 0L))
  expect_true(is.na(table$peak_count[2]))
  expect_identical(table$kept, c(TRUE, FALSE))
  # A process is kept on its peak only in at least min_samples samples
  expect_identical(
    contribution(min_contribution = 0.5, peak_contribution = 0.4)$kept,
    c(TRUE, TRUE, TRUE)
  )
  expect_identical(
    contribution(min_contribution = 0.5, peak_contribution = 0.4,
                 min_samples = 2)$kept,
    c(TRUE, TRUE, FALSE)
  )
})

test_that("a process is kept by its mean or by its peak contribution", {
  n <- 12
  # MP1 dominant; MP2 present everywhere at 7%, never dominant; MP3 real in
  # one sample of twelve only (mean share 0.0375); MP4 absent
  weak <- rep(0.07, n)
  one_sample <- c(0.45, rep(0, n - 1))
  absent <- rep(0.0001, n)
  share <- rbind(1 - weak - one_sample - absent, weak, one_sample, absent)
  case <- .pruning_case(list(A = share, B = share))
  kept <- function(...) unname(.prune(case, ...)$kept[, "A"])
  expect_identical(kept(), c(TRUE, TRUE, TRUE, FALSE))
  # The mean rule alone, then the peak rule alone
  expect_identical(kept(peak_contribution = 1), c(TRUE, TRUE, FALSE, FALSE))
  expect_identical(kept(min_contribution = 0.1, peak_contribution = 1),
                   c(TRUE, FALSE, FALSE, FALSE))
  expect_identical(kept(min_contribution = 0.1),
                   c(TRUE, FALSE, TRUE, FALSE))
  # One peak sample is enough by default, but not at min_samples = 2
  expect_identical(kept(min_contribution = 0.1, min_samples = 2),
                   c(TRUE, FALSE, FALSE, FALSE))
  two_peaks <- share
  two_peaks[3, 2] <- 0.45
  two_peaks[1, 2] <- 1 - sum(two_peaks[-1, 2])
  two <- .pruning_case(list(A = two_peaks, B = two_peaks))
  expect_identical(
    unname(.prune(two, min_contribution = 0.1, min_samples = 2)$kept[, "A"]),
    c(TRUE, FALSE, TRUE, FALSE)
  )

  # The same peak in a sample with too few mutations rescues nothing
  few <- .pruning_case(list(A = share, B = share),
                       total = c(20, rep(1000, n - 1)))
  expect_identical(unname(.prune(few, min_contribution = 0.1)$kept[, "A"]),
                   c(TRUE, FALSE, FALSE, FALSE))
  expect_identical(
    unname(.prune(few, min_contribution = 0.1, min_count = 5)$kept[, "A"]),
    c(TRUE, FALSE, TRUE, FALSE)
  )
  # A peak threshold of 0 still needs a sample with enough mutations: only
  # the process that passes on its mean share is kept
  expect_identical(
    unname(.prune(few, min_contribution = 0.1, peak_contribution = 0,
                  min_count = 1e6)$kept[, "A"]),
    c(TRUE, FALSE, FALSE, FALSE)
  )
})

test_that("pruning is recorded for every process and modality", {
  share_a <- rbind(rep(0.5, 4), rep(0.0001, 4), c(0.2, 0.4, 0.3, 0.3), 0)
  share_a[4, ] <- 1 - colSums(share_a[1:3, ])
  share_b <- rbind(rep(0.5, 4), rep(0.0001, 4), rep(0.0002, 4), 0)
  share_b[4, ] <- 1 - colSums(share_b[1:3, ])
  case <- .pruning_case(list(A = share_a, B = share_b))
  # MP2 is dropped, and MP3 is kept in A only
  pruned <- .prune(case)
  expect_identical(pruned$processes, c(1L, 3L, 4L))
  expect_identical(unname(pruned$kept), cbind(c(TRUE, FALSE, TRUE, TRUE),
                                              c(TRUE, FALSE, FALSE, TRUE)))
  expect_identical(rownames(pruned$kept), paste0("MP", 1:4))
  table <- pruned$pruning
  expect_named(table, c(
    "process", "label", "modality", "epsilon", "mean_share", "peak_share",
    "peak_count", "peak_samples", "kept", "dropped_process"
  ))
  expect_identical(nrow(table), 8L)
  expect_identical(nrow(unique(table[, c("process", "modality")])), 8L)
  # Every fitted process has its own number as its label, dropped or not
  expect_identical(table$label, paste0("MP", table$process))
  expect_identical(table$dropped_process, table$process == 2)
  row <- table[table$process == 3 & table$modality == "A", ]
  expect_equal(row$mean_share, 0.3)
  expect_equal(row$peak_share, 0.4)
  expect_equal(row$peak_count, 400)
  expect_identical(row$peak_samples, 3L)
  expect_equal(row$epsilon, 0.5)
  # A share that no sample has enough mutations for is no peak
  row <- table[table$process == 3 & table$modality == "B", ]
  expect_identical(row$peak_share, 0)
  expect_true(is.na(row$peak_count))
  expect_identical(row$peak_samples, 0L)
  message <- testthat::capture_message(.prune(case, verbose = TRUE))
  expect_match(conditionMessage(message), paste(
    "1 of 4 processes contributed too little to any modality and were",
    "dropped: MP2."
  ), fixed = TRUE)
  # The processes that are left keep their numbers, so nothing is renumbered
  expect_false(grepl("renumber", conditionMessage(message)))
  expect_silent(.prune(case))
})

test_that("the processes that are left keep the numbers they were fitted at", {
  share <- rbind(rep(0.4, 4), rep(0.0001, 4), rep(0.3, 4), rep(0.3, 4))
  share[1, ] <- 1 - colSums(share[-1, ])
  case <- .pruning_case(list(A = share, B = share))
  pruned <- .prune(case)
  expect_identical(pruned$processes, c(1L, 3L, 4L))
  labels <- paste0("MP", c(1, 3, 4))
  expect_identical(rownames(pruned$kept)[rowSums(pruned$kept) > 0], labels)
  stored <- pruned$pruning$label[!pruned$pruning$dropped_process]
  expect_identical(unique(stored), labels)
  expect_identical(unique(pruned$pruning$label[pruned$pruning$dropped_process]),
                   "MP2")
})

test_that("a modality always keeps its strongest process", {
  share <- rbind(rep(0.5, 4), rep(0.3, 4), rep(0.2, 4))
  case <- .pruning_case(list(A = share, B = share[3:1, ]))
  # Every process fails everywhere. A keeps MP1, and B keeps MP3, which
  # keeps its fitted number even though MP2 is dropped.
  warnings <- testthat::capture_warnings(
    pruned <- .prune(case, min_contribution = 0.9, peak_contribution = 1)
  )
  expect_length(warnings, 2)
  expect_match(warnings[1], paste(
    "Every process fell below the pruning thresholds in modality 'A'; its",
    "strongest process 'MP1' was kept so that the modality is not empty."
  ), fixed = TRUE)
  expect_match(warnings[2], "in modality 'B'; its strongest process 'MP3'",
               fixed = TRUE)
  expect_identical(unname(pruned$kept), cbind(c(TRUE, FALSE, FALSE),
                                              c(FALSE, FALSE, TRUE)))
  expect_identical(pruned$processes, c(1L, 3L))

  # Samples with no exposure in a modality have shares of 0, not NaN
  case$exposures$A[, 1] <- 0
  expect_equal(.prune(case)$pruning$mean_share[1], 0.5 * 3 / 4)
})

test_that(".motet_restrict() drops processes and keeps their numbers", {
  chain <- .toy_motet_chain(n = 5, k = 4)
  chain$exposures <- musicatk:::.motet_exposures(chain)
  # Fitted process 2 is dropped, and 3 kept in A only
  kept <- cbind(A = c(TRUE, FALSE, TRUE, TRUE), B = c(TRUE, FALSE, FALSE, TRUE))
  rownames(kept) <- paste0("MP", 1:4)
  restricted <- musicatk:::.motet_restrict(chain, kept)
  labels <- c("MP1", "MP3", "MP4")
  expect_identical(colnames(restricted$joint$mu), labels)
  expect_identical(restricted$joint$mu[, "MP3"], chain$joint$mu[, "MP3"])
  expect_identical(dimnames(restricted$joint$correlation),
                   list(NULL, labels, labels))
  expect_identical(restricted$joint$correlation[, "MP3", "MP4"],
                   chain$joint$correlation[, "MP3", "MP4"])
  expect_identical(dimnames(restricted$joint$epsilon),
                   list(NULL, labels, c("A", "B")))
  expect_identical(restricted$joint$activity[, "MP4", ],
                   chain$joint$activity[, "MP4", ])
  # Each modality holds only its own processes
  expect_identical(dimnames(restricted$signatures$A)[[3]], labels)
  expect_identical(dimnames(restricted$signatures$B)[[3]], c("MP1", "MP4"))
  expect_identical(restricted$signatures$B[, , "MP4"],
                   chain$signatures$B[, , "MP4"])
  expect_identical(dimnames(restricted$exposures$B)[[2]], c("MP1", "MP4"))
  expect_identical(restricted$exposures$A[, "MP3", ],
                   chain$exposures$A[, "MP3", ])
  expect_identical(restricted$lp, chain$lp)

  # The scalars behind diagnostics$per_parameter use the stored labels
  scalars <- musicatk:::.chain_scalars(restricted)
  expect_equal(scalars[, "mu[MP3]"], unname(chain$joint$mu[, "MP3"]))
  expect_equal(scalars[, "activity[MP4,s2]"],
               unname(chain$joint$activity[, "MP4", "s2"]))
  expect_false(any(grepl("MP2", colnames(scalars))))
  expect_false(any(grepl("signatures[B:MP3", colnames(scalars),
                         fixed = TRUE)))

  # One process left, in both modalities
  one <- musicatk:::.motet_restrict(chain, kept & c(TRUE, FALSE, FALSE, FALSE))
  expect_identical(dim(one$joint$correlation), c(5L, 1L, 1L))
  expect_identical(dim(one$signatures$A), c(5L, 4L, 1L))
})

test_that("the parameters of the stored processes are named as in the table", {
  chain <- .toy_motet_chain(n = 5, k = 4)
  kept <- cbind(A = c(TRUE, FALSE, TRUE, TRUE), B = c(TRUE, FALSE, FALSE, TRUE))
  rownames(kept) <- paste0("MP", 1:4)
  stored <- musicatk:::.motet_stored_parameters(chain, kept)
  expect_identical(stored, colnames(musicatk:::.chain_scalars(
    musicatk:::.motet_restrict(chain, kept)
  )))
  expect_true(all(c("mu[MP3]", "correlation[MP1,MP4]") %in% stored))
  expect_false(any(grepl("MP2", stored)))
  # The same names come from the posterior means, as motet_reprune() has
  # no draws
  with_exposures <- chain
  with_exposures$exposures <- musicatk:::.motet_exposures(chain)
  summary <- musicatk:::.multimodal_summaries(with_exposures, c(0.025, 0.975))
  expect_setequal(musicatk:::.motet_stored_parameters(
    musicatk:::.motet_summary_as_chain(summary), kept
  ), stored)
})

test_that(".motet_restrict_summary() keeps the same processes as the draws", {
  chain <- .toy_motet_chain(n = 5, k = 4)
  chain$exposures <- musicatk:::.motet_exposures(chain)
  kept <- cbind(A = c(TRUE, FALSE, TRUE, TRUE), B = c(TRUE, FALSE, FALSE, TRUE))
  rownames(kept) <- paste0("MP", 1:4)
  probs <- c(0.025, 0.975)
  summary <- musicatk:::.multimodal_summaries(chain, probs)
  restricted <- musicatk:::.motet_restrict_summary(summary, kept)
  # Restricting the summary gives what summarizing the restricted draws does
  expect_equal(restricted, musicatk:::.multimodal_summaries(
    musicatk:::.motet_restrict(chain, kept), probs
  ))
  labels <- c("MP1", "MP3", "MP4")
  expect_identical(names(restricted$parameters$mu), labels)
  expect_identical(dimnames(restricted$parameters$correlation),
                   list(labels, labels))
  expect_identical(rownames(restricted$parameters$activity), labels)
  expect_identical(colnames(restricted$signatures$B), c("MP1", "MP4"))
  expect_identical(rownames(restricted$exposures$B), c("MP1", "MP4"))
  expect_identical(
    colnames(restricted$model_intervals$B$signatures$lower),
    c("MP1", "MP4")
  )
  expect_identical(
    rownames(restricted$model_intervals$B$exposures$upper),
    c("MP1", "MP4")
  )
  expect_identical(names(restricted$intervals$mu$lower), labels)
})

test_that("MOTET chains are pooled only when their processes agree", {
  # Two chains of the same processes in another order, and one whose second
  # process has another signature in the modality it belongs to
  chain <- .toy_motet_chain(n = 8, k = 2)
  one_hot <- diag(2) * 0.98 + 0.01
  chain$signatures <- list(A = array(rep(t(one_hot), each = 8), c(8, 2, 2)),
                           B = array(rep(t(one_hot), each = 8), c(8, 2, 2)))
  chain$joint$epsilon[] <- 0.5
  chain$joint$activity[] <- 10
  swapped <- musicatk:::.permute_chain(chain, list(A = 2:1, B = 2:1),
                                       joint = 2:1)
  different <- chain
  different$signatures$A[, , 2] <- different$signatures$A[, , 1]
  different$signatures$B[, , 2] <- different$signatures$B[, , 1]
  per_chain <- data.frame(
    chain = 1:3, status = "ok", mean_lp = c(-10, -11, -12),
    amlp = c(-10, -11, -12), rhat = 1.01, stringsAsFactors = FALSE
  )
  control <- musicatk:::.control_defaults()
  selected <- musicatk:::.select_chains(
    list(chain, swapped, different), per_chain, "nuts", "pool", control,
    musicatk:::.motet_matcher
  )
  expect_identical(selected$per_chain$agrees, c(TRUE, TRUE, FALSE))
  expect_identical(selected$kept, c(1L, 2L))
  # The pooled chain is aligned to the first
  expect_equal(selected$chains[[2]]$signatures$A,
               selected$chains[[1]]$signatures$A)

  # A process with hardly any activity doesn't decide whether they agree
  weak <- chain
  weak$joint$activity[, 2, ] <- 0.001
  weak_different <- musicatk:::.permute_chain(different, list(A = 1:2,
                                                              B = 1:2),
                                              joint = 1:2)
  weak_different$joint$activity[, 2, ] <- 0.001
  selected <- musicatk:::.select_chains(
    list(weak, weak_different), per_chain[1:2, ], "nuts", "pool", control,
    musicatk:::.motet_matcher
  )
  expect_identical(selected$per_chain$agrees, c(TRUE, TRUE))
})

test_that("motet() checks its arguments before fitting", {
  # Any call of Stan would fail the test with another message
  local_mocked_bindings(.stan_run = function(...) stop("Stan was called"))
  m <- .simulate_motet()$musica
  call_motet <- function(...) {
    args <- list(musica = m, modality = c("SBS96", "TOYA"),
                 num_processes = 2)
    changes <- list(...)
    args[names(changes)] <- changes
    do.call(motet, args)
  }
  expect_error(call_motet(), "Stan was called")
  expect_error(call_motet(musica = 1), "'musica' must be a musica object")
  for (bad in list("NOPE", c("SBS96", "SBS96"), character(0), 1)) {
    expect_error(call_motet(modality = bad),
                 "'modality' must be unique names of count tables")
  }
  expect_error(call_motet(modality = "SBS96"), regexp = paste(
    "'modality' must name at least two count tables: MOTET divides each",
    "process between modalities."
  ))
  for (bad in list(1, 2.5, c(2, 3), NA, "a", NULL)) {
    expect_error(call_motet(num_processes = bad),
                 "'num_processes' must be one whole number of at least 2")
  }
  for (bad in list(NA, "yes", c(TRUE, FALSE))) {
    expect_error(call_motet(offset = bad), "'offset' must be TRUE or FALSE")
  }
  expect_error(call_motet(algorithm = "map"), "should be one of")
  expect_error(call_motet(chain_selection = "all"), "should be one of")
  expect_error(call_motet(chains = 0),
               "'chains' must be one whole number of at least 1")
  expect_error(call_motet(seed = -1),
               "'seed' must be one whole number from 0 to")
  expect_error(call_motet(keep_draws = NA),
               "'keep_draws' must be TRUE or FALSE")
  expect_error(call_motet(model_id = c("a", "b")),
               "'model_id' must be NULL or a single non-empty string")
  expect_error(call_motet(priors = motive_priors()),
               "'priors' must be made with motet_priors\\(\\)")
  edited <- motet_priors()
  edited$theta <- -1
  expect_error(call_motet(priors = edited),
               "'priors' must be made with motet_priors\\(\\): 'theta'")
  expect_error(call_motet(pruning = list(min_count = 1)),
               "'pruning' must be made with motet_pruning\\(\\)")
  expect_error(call_motet(control = list(nope = 1)),
               "Unknown 'control' entries: nope")
  expect_error(call_motet(control = list(adapt_delta = 2)),
               "Invalid 'control' entries: adapt_delta. See \\?motet")
  expect_error(call_motet(save_fit = file.path(tempdir(), "no", "fit.rds")),
               "'save_fit' must be the path of a new file")

  # Samples with no mutations are dropped, and at least two must be left
  empty <- .simulate_motet()$truth$counts[c("SBS96", "TOYA")]
  empty <- lapply(empty, function(x) {
    x[, -1] <- 0
    x
  })
  expect_error(
    suppressMessages(call_motet(musica = .musica_from_tables(empty))),
    "MOTET needs at least two samples with mutations"
  )
})

# End-to-end tests: Stan ----------------------------------------------------
# Short NUTS runs don't converge, so their R-hat warnings are expected and
# suppressed.

test_that("motet() fits and stores a NUTS model", {
  sim <- .simulate_motet()
  modalities <- c("SBS96", "TOYA", "TOYB")
  fit_file <- withr::local_tempfile(fileext = ".rds")
  m <- suppressWarnings(motet(sim$musica, modalities, 3,
    chains = 2, iter_warmup = 100, iter_sampling = 100, keep_draws = TRUE,
    save_fit = fit_file, verbose = FALSE
  ))
  joint <- get_multimodal(m, "result", "motet_3")
  expect_identical(joint@method, "motet")
  expect_identical(modality(joint), modalities)
  labels <- names(other_parameters(joint, "mu"))
  expect_identical(labels, paste0("MP", fit_settings(joint)$kept_processes))

  # The map has a row for each kept pair, and no other
  map <- signature_map(joint)
  expect_identical(map$label, map$signature)
  pruning <- diagnostics(joint)$pruning
  expect_identical(nrow(pruning), 9L)
  expect_setequal(paste(map$label, map$modality),
                  paste(pruning$label, pruning$modality)[pruning$kept])

  for (modality in modalities) {
    own <- map$label[map$modality == modality]
    estimate <- signatures(m, "result", modality, "motet_3")
    exposure <- exposures(m, "result", modality, "motet_3")
    expect_identical(colnames(estimate), own)
    expect_identical(dimnames(exposure), list(own, sample_names(sim$musica)))
    expect_equal(unname(colSums(estimate)), rep(1, length(own)))
    intervals <- credible_intervals(m, "result", modality, "motet_3")
    expect_named(intervals, c("signatures", "exposures"))
    expect_true(all(intervals$exposures$lower <= exposure &
                      exposure <= intervals$exposures$upper))
  }

  # Joint parameters, all named by label
  expect_named(other_parameters(joint),
               c("correlation", "mu", "sigma", "epsilon"))
  expect_identical(dimnames(other_parameters(joint, "correlation")),
                   list(labels, labels))
  epsilon <- other_parameters(joint, "epsilon")
  expect_identical(dimnames(epsilon), list(labels, modalities))
  expect_equal(unname(rowSums(epsilon)), rep(1, length(labels)))
  expect_named(sample_parameters(joint), c("activity", "coverage"))
  activity <- sample_parameters(joint, "activity")
  expect_identical(dimnames(activity), list(labels, sample_names(sim$musica)))
  coverage <- sample_parameters(joint, "coverage")
  expect_identical(rownames(coverage), "coverage")
  expect_equal(coverage[1, ], sim$truth$totals)
  intervals <- credible_intervals(joint)
  expect_named(intervals,
               c("correlation", "mu", "sigma", "epsilon", "activity"))
  estimates <- c(as.list(other_parameters(joint)), list(activity = activity))
  for (name in names(intervals)) {
    expect_true(all(intervals[[name]]$lower <= estimates[[name]] + 1e-8 &
                      estimates[[name]] - 1e-8 <= intervals[[name]]$upper))
  }

  # Diagnostics and settings
  expect_named(diagnostics(joint),
               c("per_chain", "per_parameter", "lp_trace", "pruning",
                 "unpruned"))
  per_chain <- diagnostics(joint)$per_chain
  expect_identical(sum(per_chain$kept), 1L)
  # The per-parameter diagnostics cover every fitted process, stored or not
  per_parameter <- diagnostics(joint)$per_parameter
  expect_true(all(c(paste0("mu[MP", 1:3, "]"), "epsilon[MP1,TOYA]",
                    "activity[MP1,sample1]", "correlation[MP1,MP2]",
                    "correlation[MP2,MP3]") %in% per_parameter$parameter))
  # The modality exposures are derived, so they have no diagnostics
  expect_false(any(startsWith(per_parameter$parameter, "exposures")))
  expect_identical(nrow(diagnostics(joint)$lp_trace), 400L)
  settings <- fit_settings(joint)
  expect_named(settings, c(
    "engine", "algorithm", "seed", "chains", "iter_warmup", "iter_sampling",
    "control", "priors", "pruning", "chain_selection", "offset",
    "num_processes", "kept_processes", "kept_chains", "dropped_samples",
    "runtime", "versions"
  ))
  expect_true(settings$offset)
  expect_identical(settings$num_processes, 3L)
  expect_identical(settings$kept_processes,
                   unique(pruning$process[!pruning$dropped_process]))
  expect_identical(settings$pruning, motet_pruning())

  # Every fitted process is kept in diagnostics$unpruned, with intervals,
  # and agrees with the stored model where the process was stored
  unpruned <- diagnostics(joint)$unpruned
  expect_named(unpruned, c("signatures", "exposures", "model_intervals",
                           "parameters", "intervals"))
  fitted_labels <- paste0("MP", seq_len(settings$num_processes))
  expect_named(unpruned$parameters$mu, fitted_labels)
  for (modality in modalities) {
    expect_identical(colnames(unpruned$signatures[[modality]]), fitted_labels)
    expect_identical(rownames(unpruned$exposures[[modality]]), fitted_labels)
    expect_named(unpruned$model_intervals[[modality]],
                 c("signatures", "exposures"))
    own <- map$label[map$modality == modality]
    expect_equal(unpruned$signatures[[modality]][, own, drop = FALSE],
                 signatures(m, "result", modality, "motet_3"))
    expect_equal(unpruned$exposures[[modality]][own, , drop = FALSE],
                 exposures(m, "result", modality, "motet_3"))
  }
  expect_named(unpruned$intervals,
               c("correlation", "mu", "sigma", "epsilon", "activity"))
  expect_named(unpruned$intervals$mu$lower, fitted_labels)
  expect_named(settings$priors, c("alpha", "mu", "sigma", "lkj", "theta"))

  # The draws of each modality hold its own processes, and its exposures are
  # activity * epsilon in every draw
  draws <- posterior_draws(joint)
  expect_length(draws$chain, 100)
  expect_named(draws$joint,
               c("correlation", "mu", "sigma", "epsilon", "activity"))
  for (modality in modalities) {
    own <- map$label[map$modality == modality]
    modality_draws <- draws$modality[[modality]]
    estimate <- signatures(m, "result", modality, "motet_3")
    expect_identical(dimnames(modality_draws$signatures)[2:3],
                     dimnames(estimate))
    exposure_draws <- modality_draws$exposures
    expect_identical(dimnames(exposure_draws)[2:3],
                     list(own, sample_names(sim$musica)))
    for (draw in c(1, 100)) {
      expect_equal(
        exposure_draws[draw, , ],
        draws$joint$activity[draw, own, ] *
          draws$joint$epsilon[draw, own, modality]
      )
    }
    expect_equal(apply(exposure_draws, 2:3, mean),
                 exposures(m, "result", modality, "motet_3"))
  }
  expect_s4_class(readRDS(fit_file), "stanfit")

  # The multimodal functions work on the model
  expect_s3_class(plot_correlation(m, "motet_3"), "ggplot")
  expect_s3_class(plot_diagnostics(m, "motet_3", type = "parameters"),
                  "ggplot")
  expect_s3_class(plot_signatures(m, "motet_3", modality = "SBS96"),
                  "ggplot")

  # The model ID is taken: stop before fitting, unless overwrite = TRUE
  refit <- function(...) {
    suppressWarnings(motet(m, modalities, 3, algorithm = "advi", chains = 1,
      iter_sampling = 20, control = list(advi_iter = 1000), verbose = FALSE,
      ...
    ))
  }
  expect_error(refit(), regexp = "A model named 'motet_3' already exists")
  replaced <- get_multimodal(refit(overwrite = TRUE), "result", "motet_3")
  expect_identical(fit_settings(replaced)$algorithm, "advi")
  # Draws are stored only when asked for
  expect_length(posterior_draws(replaced), 0)
})

test_that("motet() keeps the diagnostics of the processes it drops", {
  sim <- .simulate_motet()
  real <- musicatk:::.multimodal_diagnostics
  warn_on <- NULL
  local_mocked_bindings(.multimodal_diagnostics = function(...) {
    warn_on <<- list(...)$warn_on
    real(...)
  })
  fit <- function(pruning) {
    suppressWarnings(motet(sim$musica, c("TOYB", "SBS96"), 3,
      chains = 2, iter_warmup = 50, iter_sampling = 50, model_id = "motet",
      pruning = pruning, verbose = FALSE
    ))
  }
  strict <- fit(motet_pruning(1, 1))
  joint <- get_multimodal(strict, "result", "motet")
  kept <- fit_settings(joint)$kept_processes
  expect_lt(length(kept), 3)
  per_parameter <- diagnostics(joint)$per_parameter
  expect_true(all(paste0("mu[MP", 1:3, "]") %in% per_parameter$parameter))
  # R-hat is warned about only for the processes that are stored, which the
  # table marks
  expect_setequal(grep("^mu\\[", warn_on, value = TRUE),
                  paste0("mu[MP", kept, "]"))
  mu_rows <- startsWith(per_parameter$parameter, "mu[")
  expect_setequal(per_parameter$parameter[mu_rows & per_parameter$stored],
                  paste0("mu[MP", kept, "]"))

  # Re-pruning a looser fit gives the diagnostics of a fit at the stricter
  # rule
  loose <- fit(motet_pruning(0))
  repruned <- suppressWarnings(
    motet_reprune(loose, "motet", motet_pruning(1, 1), verbose = FALSE)
  )
  # The two runs differ only in how long they took
  untimed <- function(joint) {
    parts <- as.list(diagnostics(joint))[
      c("per_chain", "per_parameter", "lp_trace", "pruning", "unpruned")
    ]
    parts$per_chain$seconds <- NULL
    parts
  }
  expect_equal(untimed(get_multimodal(repruned, "result", "motet")),
               untimed(joint))

  # Restoring processes checks their R-hat, as a fit at that rule would
  checked <- NULL
  local_mocked_bindings(.warn_high_rhat = function(per_parameter, threshold) {
    checked <<- per_parameter
  })
  back <- motet_reprune(strict, "motet", motet_pruning(0), verbose = FALSE)
  restored <- paste0("mu[MP", setdiff(1:3, kept), "]")
  expect_true(all(checked$stored[checked$parameter %in% restored]))
  expect_identical(
    diagnostics(get_multimodal(back, "result", "motet"))$per_parameter,
    checked
  )
})

test_that("motet() pools the chains that agree, without the offset", {
  sim <- .simulate_motet(offset = FALSE)
  m <- suppressWarnings(motet(sim$musica, c("SBS96", "TOYA", "TOYB"), 3,
    offset = FALSE, chains = 2, iter_warmup = 60, iter_sampling = 60,
    chain_selection = "pool", keep_draws = TRUE, verbose = FALSE,
    control = list(pool_threshold = 0.3, rhat_threshold = 10,
                   max_treedepth = 7)
  ))
  joint <- get_multimodal(m, "result", "motet_3")
  expect_named(sample_parameters(joint), "activity")
  expect_false(fit_settings(joint)$offset)
  per_chain <- diagnostics(joint)$per_chain
  kept <- per_chain$chain[per_chain$kept]
  expect_length(kept, 2)
  expect_identical(per_chain$kept, per_chain$agrees %in% TRUE)
  expect_identical(fit_settings(joint)$kept_chains, kept)
  expect_length(posterior_draws(joint)$chain, 60 * length(kept))
})

test_that("motet() fits with ADVI and drops unused processes", {
  sim <- .simulate_motet()
  fit <- function(...) {
    suppressWarnings(motet(sim$musica, c("TOYB", "SBS96"), 4,
      algorithm = "advi", chains = 2, iter_sampling = 40,
      control = list(advi_iter = 2000), keep_draws = TRUE, verbose = FALSE,
      ...
    ))
  }
  joint <- get_multimodal(fit(), "result", "motet_4")
  expect_identical(modality(joint), c("TOYB", "SBS96"))
  per_chain <- diagnostics(joint)$per_chain
  ok <- per_chain$status == "ok"
  expect_identical(per_chain$amlp[per_chain$reference],
                   max(per_chain$amlp[ok]))
  expect_named(diagnostics(joint), c("per_chain", "pruning", "unpruned"))
  # Each run gives exactly iter_sampling draws
  expect_length(posterior_draws(joint)$chain, 40)

  # With thresholds that nothing passes, one process is left in each
  # modality, and the model is still valid
  strict <- get_multimodal(
    fit(model_id = "strict", pruning = motet_pruning(1, 1)),
    "result", "strict"
  )
  expect_true(methods::validObject(strict))
  expect_identical(unname(num_signatures(strict)), c(1L, 1L))
  kept <- fit_settings(strict)$kept_processes
  expect_lte(length(kept), 2)
  expect_identical(fit_settings(strict)$num_processes, 4L)
  # The processes that are left keep the numbers they were fitted at
  labels <- paste0("MP", kept)
  expect_named(other_parameters(strict, "mu"), labels)
  # The stored values are those of the fitted processes that were kept
  expect_equal(other_parameters(strict, "mu"),
               diagnostics(strict)$unpruned$parameters$mu[labels])
})

test_that("motet() recovers simulated processes", {
  sim <- .simulate_motet(n_samples = 60, burden = 1500, seed = 3)
  truth <- sim$truth
  # Starting at the true values lets a short run with a shallow tree depth
  # check that the posterior stays there
  inits <- .motet_true_inits(truth)
  local_mocked_bindings(.motet_inits = function(priors, k, chains, seed) {
    rep(list(inits), chains)
  })
  m <- suppressWarnings(motet(sim$musica, c("SBS96", "TOYA", "TOYB"), 3,
    chains = 1, iter_warmup = 50, iter_sampling = 50,
    control = list(max_treedepth = 6), verbose = FALSE
  ))
  joint <- get_multimodal(m, "result", "motet_3")
  expect_identical(fit_settings(joint)$kept_processes, 1:3)
  # Every process has its main signatures and its split between modalities
  match <- musicatk:::.match_signatures(
    truth$signatures$SBS96, signatures(m, "result", "SBS96", "motet_3")
  )$permutation
  matched <- paste0("MP", match)
  for (modality in c("SBS96", "TOYA", "TOYB")) {
    estimate <- signatures(m, "result", modality, "motet_3")
    for (k in which(truth$epsilon[, modality] > 0.1)) {
      similarity <- musicatk:::.cosine(
        truth$signatures[[modality]][, k, drop = FALSE],
        estimate[, matched[k], drop = FALSE]
      )
      expect_gt(similarity[1, 1], 0.9)
    }
  }
  epsilon <- other_parameters(joint, "epsilon")[matched, ]
  expect_lt(max(abs(epsilon - truth$epsilon)), 0.1)
  # The process confined to SBS96 has almost no share of the others
  pruning <- diagnostics(joint)$pruning
  confined <- pruning$process == match[3] & pruning$modality != "SBS96"
  expect_lt(max(pruning$mean_share[confined]), 0.05)
  # and is stored in SBS96 alone
  expect_false(any(pruning$kept[confined]))
  # The offset makes the correlation one of log shares, so it is compared to
  # that of the true log shares
  log_share <- log(sweep(truth$activity, 2, truth$totals, "/"))
  expected <- stats::cor(t(log_share))
  strong <- abs(expected) > 0.5 & upper.tri(expected)
  expect_true(any(strong))
  estimate <- other_parameters(joint, "correlation")[matched, matched]
  expect_identical(unname(sign(estimate[strong])),
                   unname(sign(expected[strong])))
})

# motet_reprune() ----------------------------------------------------------

# A short MOTET fit of the simulated data, with every process kept unless
# 'pruning' says otherwise, under the model ID "motet"
.reprune_fixture <- function(pruning = motet_pruning(0), ...) {
  sim <- .simulate_motet()
  suppressWarnings(motet(sim$musica, c("TOYB", "SBS96"), 4,
    algorithm = "advi", chains = 2, iter_sampling = 40,
    control = list(advi_iter = 2000), keep_draws = TRUE, verbose = FALSE,
    model_id = "motet", pruning = pruning, ...
  ))
}

# The fit settings of a stored model, which differ in their runtime alone
.settings_without_runtime <- function(joint) {
  settings <- fit_settings(joint)
  settings$runtime <- NULL
  return(settings)
}

test_that("motet_reprune() repeats what motet() stores at the same rule", {
  m <- .reprune_fixture()
  strict <- motet_pruning(1, 1)
  direct <- .reprune_fixture(pruning = strict)
  repruned <- suppressWarnings(
    motet_reprune(m, "motet", strict, verbose = FALSE)
  )
  one <- get_multimodal(repruned, "result", "motet")
  two <- get_multimodal(direct, "result", "motet")
  expect_identical(signature_map(one), signature_map(two))
  expect_equal(as.list(other_parameters(one)), as.list(other_parameters(two)))
  expect_equal(as.list(sample_parameters(one)),
               as.list(sample_parameters(two)))
  expect_equal(as.list(credible_intervals(one)),
               as.list(credible_intervals(two)))
  expect_equal(.settings_without_runtime(one), .settings_without_runtime(two))
  expect_equal(diagnostics(one)$pruning, diagnostics(two)$pruning)
  expect_equal(diagnostics(one)$unpruned, diagnostics(two)$unpruned)
  for (modality in c("TOYB", "SBS96")) {
    expect_equal(signatures(repruned, "result", modality, "motet"),
                 signatures(direct, "result", modality, "motet"))
    expect_equal(exposures(repruned, "result", modality, "motet"),
                 exposures(direct, "result", modality, "motet"))
    expect_equal(credible_intervals(repruned, "result", modality, "motet"),
                 credible_intervals(direct, "result", modality, "motet"))
  }
  # Tightening keeps the draws, as they hold every stored process
  draws <- posterior_draws(one)
  expect_equal(as.list(draws$joint), as.list(posterior_draws(two)$joint))
  expect_length(draws$chain, 40)
})

test_that("motet_reprune() restores the processes a stricter rule dropped", {
  tight <- .reprune_fixture(pruning = motet_pruning(1, 1))
  joint <- get_multimodal(tight, "result", "motet")
  expect_lt(length(unique(signature_map(joint)$label)), 4)

  messages <- testthat::capture_messages(
    loose <- motet_reprune(tight, "motet", motet_pruning(0))
  )
  back <- get_multimodal(loose, "result", "motet")
  expect_identical(unique(signature_map(back)$label), paste0("MP", 1:4))
  expect_identical(fit_settings(back)$kept_processes, 1:4)
  expect_identical(fit_settings(back)$pruning, motet_pruning(0))
  unpruned <- diagnostics(back)$unpruned
  for (modality in c("TOYB", "SBS96")) {
    expect_equal(signatures(loose, "result", modality, "motet"),
                 unpruned$signatures[[modality]])
    expect_equal(exposures(loose, "result", modality, "motet"),
                 unpruned$exposures[[modality]])
  }
  expect_equal(other_parameters(back, "mu"), unpruned$parameters$mu)
  # The draws can't be rebuilt for a process the model didn't store
  expect_length(posterior_draws(back), 0)
  expect_match(paste(messages, collapse = " "), "keep_draws")
  # The re-pruned model can be re-pruned again
  expect_s4_class(
    suppressWarnings(motet_reprune(loose, "motet", motet_pruning(1, 1),
                                   verbose = FALSE)),
    "musica"
  )
})

test_that("motet_reprune() can store a second pruning beside the first", {
  m <- .reprune_fixture()
  two <- suppressWarnings(motet_reprune(m, "motet", motet_pruning(1, 1),
                                        new_model_id = "tight",
                                        verbose = FALSE))
  first <- get_multimodal(two, "result", "motet")
  second <- get_multimodal(two, "result", "tight")
  expect_true(methods::validObject(first))
  expect_true(methods::validObject(second))
  # The first model is untouched, and a process kept by both has one label
  expect_identical(unique(signature_map(first)$label), paste0("MP", 1:4))
  expect_identical(fit_settings(first)$pruning, motet_pruning(0))
  shared <- intersect(signature_map(second)$label[
    signature_map(second)$modality == "SBS96"
  ], signature_map(first)$label)
  expect_gt(length(shared), 0)
  expect_equal(signatures(two, "result", "SBS96", "tight")[, shared],
               signatures(two, "result", "SBS96", "motet")[, shared])
  # An ID that is taken needs overwrite = TRUE, and is refused before the
  # rule is applied, so nothing is said about a pruning that isn't stored
  conditions <- character()
  withCallingHandlers(
    expect_error(
      motet_reprune(two, "motet", motet_pruning(1, 1), new_model_id = "tight"),
      regexp = "A model named 'tight' already exists"
    ),
    message = function(m) {
      conditions <<- c(conditions, conditionMessage(m))
      invokeRestart("muffleMessage")
    },
    warning = function(w) {
      conditions <<- c(conditions, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  expect_identical(conditions, character())
  expect_s4_class(
    suppressWarnings(motet_reprune(two, "motet", motet_pruning(1, 1),
                                   new_model_id = "tight", overwrite = TRUE,
                                   verbose = FALSE)),
    "musica"
  )
})

test_that("motet_reprune() says what changed, down to the modality", {
  # Stored: MP1 in A and B, MP3 in A. The new rule keeps MP1 in A only,
  # MP3 in A and B, and MP4 in B; MP2 stays dropped.
  map <- data.frame(label = c("MP1", "MP1", "MP3"),
                    modality = c("A", "B", "A"),
                    signature = c("MP1", "MP1", "MP3"))
  kept <- cbind(A = c(TRUE, FALSE, TRUE, FALSE),
                B = c(FALSE, FALSE, TRUE, TRUE))
  rownames(kept) <- paste0("MP", 1:4)
  expect_message(
    musicatk:::.motet_reprune_message("m", map, list(kept = kept)),
    paste0(
      "Re-pruned 'm': 3 of 4 fitted processes are stored; restored MP4; ",
      "removed from a modality: MP1 in B; added to a modality: MP3 in B. ",
      "See diagnostics()$pruning."
    ),
    fixed = TRUE
  )
  # Nothing changed
  kept <- cbind(A = c(TRUE, FALSE, TRUE, FALSE),
                B = c(TRUE, FALSE, FALSE, FALSE))
  rownames(kept) <- paste0("MP", 1:4)
  expect_message(
    musicatk:::.motet_reprune_message("m", map, list(kept = kept)),
    "Re-pruned 'm': 2 of 4 fitted processes are stored. See",
    fixed = TRUE
  )
})

test_that("motet_reprune() checks its arguments", {
  data(musica)
  m <- .reprune_fixture()
  expect_error(motet_reprune(m, "nope"),
               regexp = "The multimodal model 'nope' was not found")
  expect_error(motet_reprune(m, "motet", result_name = "nope"),
               regexp = "The result 'nope' was not found")
  expect_error(motet_reprune(m, "motet", pruning = list(min_count = 1)),
               regexp = "'pruning' must be made with motet_pruning\\(\\)")
  expect_error(motet_reprune(m, "motet", new_model_id = c("a", "b")),
               regexp = "'new_model_id' must be NULL or a single non-empty")
  expect_error(motet_reprune(m, "motet", overwrite = NA),
               regexp = "'overwrite' must be TRUE or FALSE")
  expect_error(motet_reprune(m, "motet", verbose = NA),
               regexp = "'verbose' must be TRUE or FALSE")
  # A model of another method, and one fitted before the unpruned processes
  # were kept
  expect_error(motet_reprune(.toy_motive(musica), "motive_toy"),
               regexp = "'model_id' must name a model fitted with motet\\(\\)")
  expect_error(motet_reprune(.toy_motet(musica), "motet_toy"), regexp = paste(
    "This model was fitted before musicatk 2.7.45 and did not keep its",
    "unpruned processes; refit it to re-prune."
  ), fixed = TRUE)
})

test_that("motet_reprune() keeps the names given to the signatures", {
  m <- .reprune_fixture()
  names <- c("smoking", "uv", "apobec", "clock")
  m <- name_signatures(m, "motet", names, modality = "SBS96")
  tight <- suppressWarnings(
    motet_reprune(m, "motet", motet_pruning(1, 1), verbose = FALSE)
  )
  map <- signature_map(get_multimodal(tight, "result", "motet"))
  sbs <- map[map$modality == "SBS96", ]
  expect_lt(nrow(sbs), 4)
  expect_identical(sbs$signature,
                   names[as.integer(sub("MP", "", sbs$label))])
  expect_identical(colnames(signatures(tight, "result", "SBS96", "motet")),
                   sbs$signature)
  expect_identical(rownames(exposures(tight, "result", "SBS96", "motet")),
                   sbs$signature)
  # A process the model didn't hold comes back under its label
  loose <- suppressMessages(motet_reprune(tight, "motet", motet_pruning(0)))
  map <- signature_map(get_multimodal(loose, "result", "motet"))
  restored <- map[map$modality == "SBS96", ]
  expect_identical(restored$label, paste0("MP", 1:4))
  expect_identical(restored$signature[restored$label %in% sbs$label],
                   sbs$signature)
  expect_identical(restored$signature[!restored$label %in% sbs$label],
                   setdiff(paste0("MP", 1:4), sbs$label))

  # A name that is the label of a process the rule adds to the modality is
  # refused, before any warning from the rule is given
  taken <- setdiff(paste0("MP", 1:4), sbs$label)[1]
  # name_signatures() also renames in its argument (#205), so rename a copy
  clash <- tight
  clash <- name_signatures(clash, "motet",
                           c(taken, sbs$signature[-1]), modality = "SBS96")
  real <- musicatk:::.motet_prune
  local_mocked_bindings(.motet_prune = function(...) {
    warning("a rescue")
    real(...)
  })
  expect_no_warning(expect_error(
    motet_reprune(clash, "motet", motet_pruning(0), verbose = FALSE),
    paste0(
      "The signature '", taken, "' of modality 'SBS96' is named like the ",
      "process ", taken, ", which this rule adds to that modality. Rename ",
      "it with name_signatures() first."
    ),
    fixed = TRUE
  ))
  # Without the clash, the rule's warnings are given after all
  expect_warning(
    motet_reprune(tight, "motet", motet_pruning(0), verbose = FALSE),
    "a rescue", fixed = TRUE
  )
})
