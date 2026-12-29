# Check musicatk's MOTET Stan model against the two research files, with and
# without the coverage offset (which call the model by its old name, MOTIF).
#
# The research files compute the log activities as
#   lambda_tilde_raw * diag_pre_multiply(sigma_tilde, rho_tilde_L)
# with samples as rows, where a row version of diag(sigma_tilde) L z needs
# that matrix transposed. They are therefore a different model from
# motet.stan: the covariance of a sample's log activities is L' diag(s^2) L
# instead of diag(s) L L' diag(s). See dev/plans/motet.md, "What the research
# code does differently".
#
# Everything else must agree, and this script checks it. With
# A = diag(s) L and motet.stan's Z (processes x samples), the research model
# is given Z_r = t(A Z) A^-1 (samples x processes), so that both models have
# the same activities. Only the density of Z then differs, and each model's
# own is subtracted. The script also records that the full log densities
# don't agree at the same parameter values, when Z isn't mapped.
#
# Log densities are computed without the Jacobians of the parameter
# transforms (rstan::log_prob(adjust_transform = FALSE) and use_jacobian = 0
# in motet.stan). A last check confirms that use_jacobian = 1 adds exactly
# the log-Jacobian of the stick-breaking transform, computed here in R.
#
# If the authors fix their files, drop the mapping and compare directly.
#
# Run from the repository root:
#   Rscript dev/motet-validation/log-density.R \
#     > dev/motet-validation/log-density.out 2> /dev/null
# The research files are read from MOTET_RESEARCH_DIR, by default
# ~/Documents/MUSICATK_MOTIVE/MUSICATK_MOTET.

research_dir <- path.expand(
  Sys.getenv("MOTET_RESEARCH_DIR",
             "~/Documents/MUSICATK_MOTIVE/MUSICATK_MOTET")
)
research_files <- c(
  offset = file.path(research_dir, "MOTET_offset",
                     "Offset_lambda_July_26_MOTIF_M3_different_alpha.stan"),
  no_offset = file.path(research_dir, "MOTET_without_offset",
                        "July_26_MOTIF_M3_alpha.stan")
)
if (!all(file.exists(research_files))) {
  stop(
    "The research files were not found in '", research_dir, "'. Set ",
    "MOTET_RESEARCH_DIR to the folder holding ",
    paste(file.path(basename(dirname(research_files)),
                    basename(research_files)), collapse = " and "), "."
  )
}

suppressMessages(pkgload::load_all(".", quiet = TRUE))

# Inverse of the stick-breaking transform for one simplex, and its log
# Jacobian (Stan 2.32 reference manual, "Unit simplex")
stick_free <- function(x) {
  n_values <- length(x)
  y <- numeric(n_values - 1)
  stick <- 1
  for (d in seq_len(n_values - 1)) {
    y[d] <- stats::qlogis(x[d] / stick) + log(n_values - d)
    stick <- stick - x[d]
  }
  y
}
stick_log_jacobian <- function(x) {
  stick <- 1
  total <- 0
  for (d in seq_len(length(x) - 1)) {
    z <- x[d] / stick
    total <- total + log(z) + log1p(-z) + log(stick)
    stick <- stick - x[d]
  }
  total
}

rdirichlet <- function(alpha) {
  g <- stats::rgamma(length(alpha), alpha)
  g / sum(g)
}

# 'n' draws of a simplex, one per row, as the array[n] simplex[] of Stan
simplex_rows <- function(n, alpha) {
  t(vapply(seq_len(n), function(i) rdirichlet(alpha), numeric(length(alpha))))
}

random_cholesky_corr <- function(size) {
  w <- stats::rWishart(1, size + 2, diag(size))[, , 1]
  t(chol(stats::cov2cor(w)))
}

normal_lpdf <- function(x) sum(stats::dnorm(x, log = TRUE))

# One research file at 'n_points' random parameter values
check_case <- function(offset, k = 4, d = c(6, 5, 4), n_samples = 8,
                       n_points = 5, seed = 1) {
  set.seed(seed)
  counts <- lapply(d, function(dm) {
    matrix(stats::rpois(dm * n_samples, 15), nrow = dm)
  })
  coverage <- if (offset) {
    Reduce(`+`, lapply(counts, colSums))
  } else {
    rep(1, n_samples)
  }
  alpha <- lapply(d, function(dm) stats::runif(dm, 0.2, 1))
  theta <- c(2L, 1L, 3L)            # whole numbers in the research files
  prior <- list(m0 = 2.5, m1 = if (offset) 0.4 else 40, s0 = 3, s1 = 2.5,
                r0 = 0.5)
  motet_data <- c(prior, list(
    M = length(d), N = n_samples, K = k, D = d, alpha = unlist(alpha),
    theta = theta, coverage = coverage,
    counts = unlist(lapply(counts, as.vector)), use_jacobian = 0L
  ))
  # The research counts are samples x motifs, and K and the priors of mu and
  # sigma are arrays of one value
  research_data <- list(
    K = as.array(k), N = n_samples, D = d, alpha_sbs = alpha[[1]],
    alpha_dbs = alpha[[2]], alpha_ind = alpha[[3]], theta = theta,
    m0 = as.array(prior$m0), m1 = as.array(prior$m1),
    s0 = as.array(prior$s0), s1 = as.array(prior$s1), r0 = prior$r0,
    count1 = t(counts[[1]]), count2 = t(counts[[2]]), count3 = t(counts[[3]])
  )
  if (offset) {
    research_data$coverage <- coverage
  }

  research_file <- research_files[[if (offset) "offset" else "no_offset"]]
  research_fit <- rstan::sampling(
    rstan::stan_model(research_file, verbose = FALSE, auto_write = FALSE,
                      save_dso = FALSE),
    data = research_data, chains = 0
  )
  motet_fit <- rstan::sampling(stanmodels$motet, data = motet_data,
                               chains = 0)
  jacobian_data <- motet_data
  jacobian_data$use_jacobian <- 1L
  jacobian_fit <- rstan::sampling(stanmodels$motet, data = jacobian_data,
                                  chains = 0)

  research_lp_at <- function(pars) {
    lp <- rstan::log_prob(research_fit,
                          rstan::unconstrain_pars(research_fit, pars),
                          adjust_transform = FALSE)
    # The offset file writes to_vector(lambda_tilde_raw) ~ normal(0, 1),
    # which drops this constant; the other file uses target +=
    if (offset) lp - k * n_samples / 2 * log(2 * pi) else lp
  }

  results <- lapply(seq_len(n_points), function(point) {
    z <- matrix(stats::rnorm(k * n_samples), k)
    mu <- stats::runif(k, 0.5, 1.5) * if (offset) 1 / k else 50
    sigma <- stats::runif(k, 0.2, 2)
    lower <- random_cholesky_corr(k)
    epsilon <- simplex_rows(k, c(2, 2, 2))
    # processes x motifs, as the research files' array[K] simplex[D]
    psi <- lapply(alpha, function(a) simplex_rows(k, a + 0.5))
    # motet.stan holds each process's motifs in turn, modality by modality
    signatures <- unlist(lapply(psi, function(p) {
      lapply(seq_len(k), function(i) p[i, ])
    }), recursive = FALSE)

    motet_upars <- rstan::unconstrain_pars(motet_fit, list(
      Z = z, mu = mu, sigma = sigma, L = lower,
      psi_free = unlist(lapply(signatures, stick_free)), epsilon = epsilon
    ))
    motet_lp <- rstan::log_prob(motet_fit, motet_upars,
                                adjust_transform = FALSE)
    jacobian_lp <- rstan::log_prob(jacobian_fit, motet_upars,
                                   adjust_transform = FALSE)

    a <- diag(sqrt(log1p(sigma^2))) %*% lower
    z_mapped <- t(a %*% z) %*% solve(a)
    research_pars <- list(
      mu = mu, sigma = sigma, rho_tilde_L = lower, psi1 = psi[[1]],
      psi2 = psi[[2]], psi3 = psi[[3]], epsilon = epsilon
    )
    unmapped_lp <- research_lp_at(c(research_pars,
                                    list(lambda_tilde_raw = t(z))))
    mapped_lp <- research_lp_at(c(research_pars,
                                  list(lambda_tilde_raw = z_mapped)))
    # Without each model's own density of Z
    motet_rest <- motet_lp - normal_lpdf(z)
    research_rest <- mapped_lp - normal_lpdf(z_mapped)

    data.frame(
      offset = offset, point = point, motet = motet_rest,
      research = research_rest,
      difference = abs(motet_rest - research_rest) / abs(research_rest),
      unmapped_difference = abs(motet_lp - unmapped_lp) / abs(unmapped_lp),
      jacobian_error = abs((jacobian_lp - motet_lp) - sum(vapply(
        signatures, stick_log_jacobian, numeric(1)
      )))
    )
  })
  do.call(rbind, results)
}

# The compiled research models are independent, so they can run together
results <- do.call(rbind, parallel::mclapply(
  c(TRUE, FALSE), function(offset) check_case(offset, seed = 1 + offset),
  mc.cores = 2
))

cat("MOTET log-density validation,", format(Sys.time(), "%Y-%m-%d"), "\n")
cat("musicatk", as.character(utils::packageVersion("musicatk")),
    "| rstan", as.character(utils::packageVersion("rstan")),
    "| StanHeaders", as.character(utils::packageVersion("StanHeaders")),
    "\n\n")
cat("Log densities without the density of Z, which is mapped so that both\n",
    "models have the same activities. 'difference' is their relative\n",
    "difference; 'unmapped_difference' is that of the full log densities at\n",
    "the same parameter values, where the two models differ.\n\n", sep = "")
options(width = 120)
print(results, digits = 6, row.names = FALSE)
pass <- all(results$difference < 1e-8) && all(results$jacobian_error < 1e-8)
differ <- all(results$unmapped_difference > 1e-4)
cat("\nEverything but the covariance of the log activities agrees:", pass,
    "\n")
cat("The models differ at the same parameter values:", differ, "\n")
if (!pass || !differ) {
  stop("The log densities are not as expected.")
}
