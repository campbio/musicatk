# Check that musicatk's MOTIVE Stan model has the same log density as the
# research model (old name MOTIF) for 1, 2, 3 and 4 modalities.
#
# The research model for 3 modalities is MOTIF_M3_alpha.stan; for 1, 2 and 4
# modalities it is the file the research generator print.mmnmf() writes with
# is.sparse = TRUE, whose priors are the same. At random constrained
# parameter values, both models' log densities are computed without the
# Jacobians of their transforms (rstan::log_prob(adjust_transform = FALSE)
# and use_jacobian = 0 in motive.stan), so they must agree exactly. A
# second check confirms that use_jacobian = 1 adds exactly the log-Jacobian
# of the stick-breaking transform, computed here in R.
#
# Run from the repository root:
#   Rscript dev/motive-validation/log-density.R \
#     > dev/motive-validation/log-density.out 2> /dev/null
# The research files are read from MOTIVE_RESEARCH_DIR, by default
# ~/Documents/MUSICATK_MOTIVE.

research_dir <- path.expand(
  Sys.getenv("MOTIVE_RESEARCH_DIR", "~/Documents/MUSICATK_MOTIVE")
)
alpha_file <- file.path(research_dir, "MOTIF_M3_alpha.stan")
generator_file <- file.path(research_dir, "source", "motif.R")
if (!file.exists(alpha_file) || !file.exists(generator_file)) {
  stop(
    "The research files were not found in '", research_dir, "'. Set ",
    "MOTIVE_RESEARCH_DIR to the folder holding MOTIF_M3_alpha.stan and ",
    "source/motif.R."
  )
}

suppressMessages(pkgload::load_all(".", quiet = TRUE))

# Only the generator functions are taken from motif.R, which otherwise
# loads packages that aren't needed here (such as cmdstanr)
generator <- new.env()
for (expr in parse(generator_file)) {
  if (is.call(expr) && identical(expr[[1]], as.name("<-")) &&
        as.character(expr[[2]]) %in% c("print.mmnmf.1M",
                                       "print.mmnmf.Mplus")) {
    eval(expr, generator)
  }
}

stan_dir <- tempfile("motive-validation-")
dir.create(stan_dir)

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

random_cholesky_corr <- function(size) {
  if (size == 1) {
    return(matrix(1))
  }
  w <- stats::rWishart(1, size + 2, diag(size))[, , 1]
  t(chol(stats::cov2cor(w)))
}

# One case: M modalities with K signatures and D motifs each
check_case <- function(k, d, n_samples = 8, n_points = 5, seed = 1) {
  set.seed(seed)
  n_modalities <- length(k)
  n_signatures <- sum(k)
  counts <- lapply(d, function(dm) {
    matrix(stats::rpois(dm * n_samples, 15), nrow = dm)
  })
  alpha <- lapply(d, function(dm) stats::runif(dm, 0.2, 1))
  m0 <- stats::runif(n_modalities, 2, 4)
  m1 <- stats::runif(n_modalities, 50, 200)
  s0 <- stats::runif(n_modalities, 2, 4)
  s1 <- stats::runif(n_modalities, 2, 4)
  r0 <- 0.5

  motive_data <- list(
    M = n_modalities, N = n_samples, K = as.array(k), D = as.array(d),
    alpha = unlist(alpha), m0 = as.array(m0), m1 = as.array(m1),
    s0 = as.array(s0), s1 = as.array(s1), r0 = r0,
    counts = unlist(lapply(counts, as.vector)), use_jacobian = 0L
  )

  # The research model and its data. Its counts are samples x motifs.
  if (n_modalities == 3) {
    research_file <- alpha_file
    research_data <- list(
      K = k, N = n_samples, D = d, alpha_sbs = alpha[[1]],
      alpha_dbs = alpha[[2]], alpha_ind = alpha[[3]], m0 = m0, m1 = m1,
      s0 = s0, s1 = s1, r0 = r0
    )
  } else {
    research_file <- file.path(stan_dir, paste0("motif_M", n_modalities,
                                                ".stan"))
    if (n_modalities == 1) {
      suppressMessages(generator$print.mmnmf.1M(research_file,
                                                is.sparse = TRUE))
      research_data <- list(
        K = k, N = n_samples, D = d, alpha = alpha[[1]], m0 = m0, m1 = m1,
        s0 = s0, s1 = s1, r0 = r0
      )
    } else {
      suppressMessages(generator$print.mmnmf.Mplus(research_file,
                                                   n_modalities,
                                                   is.sparse = TRUE))
      alpha_matrix <- matrix(1, n_modalities, max(d))
      for (m in seq_len(n_modalities)) {
        alpha_matrix[m, seq_len(d[m])] <- alpha[[m]]
      }
      research_data <- list(
        K = k, N = n_samples, D = d, alpha = alpha_matrix, m0 = m0,
        m1 = m1, s0 = s0, s1 = s1, r0 = r0
      )
    }
  }
  for (m in seq_len(n_modalities)) {
    research_data[[paste0("count", m)]] <- t(counts[[m]])
  }

  research_model <- rstan::stan_model(research_file, verbose = FALSE)
  research_fit <- rstan::sampling(research_model, data = research_data,
                                  chains = 0)
  motive_fit <- rstan::sampling(stanmodels$motive, data = motive_data,
                                chains = 0)
  motive_data_jacobian <- motive_data
  motive_data_jacobian$use_jacobian <- 1L
  motive_fit_jacobian <- rstan::sampling(stanmodels$motive,
                                         data = motive_data_jacobian,
                                         chains = 0)

  results <- data.frame()
  for (point in seq_len(n_points)) {
    z <- matrix(stats::rnorm(n_signatures * n_samples), n_signatures)
    mu <- stats::runif(n_signatures, 5, 100)
    sigma <- stats::runif(n_signatures, 0.2, 2)
    chol_corr <- random_cholesky_corr(n_signatures)
    # signatures x motifs, as the research model's array[K] simplex[D]
    psi <- lapply(seq_len(n_modalities), function(m) {
      t(vapply(seq_len(k[m]), function(i) rdirichlet(alpha[[m]] + 0.5),
               numeric(d[m])))
    })

    research_pars <- list(lambda_tilde_raw = t(z), mu = mu, sigma = sigma,
                          rho_tilde_L = chol_corr)
    for (m in seq_len(n_modalities)) {
      research_pars[[paste0("psi", m)]] <- psi[[m]]
    }
    signatures <- unlist(lapply(psi, function(p) {
      lapply(seq_len(nrow(p)), function(i) p[i, ])
    }), recursive = FALSE)
    motive_pars <- list(
      Z = z, mu = mu, sigma = sigma, L = chol_corr,
      psi_free = unlist(lapply(signatures, stick_free))
    )

    research_lp <- rstan::log_prob(
      research_fit, rstan::unconstrain_pars(research_fit, research_pars),
      adjust_transform = FALSE
    )
    motive_upars <- rstan::unconstrain_pars(motive_fit, motive_pars)
    motive_lp <- rstan::log_prob(motive_fit, motive_upars,
                                 adjust_transform = FALSE)
    motive_lp_jacobian <- rstan::log_prob(motive_fit_jacobian, motive_upars,
                                          adjust_transform = FALSE)
    psi_back <- rstan::constrain_pars(motive_fit, motive_upars)$psi
    results <- rbind(results, data.frame(
      M = n_modalities, point = point, research = research_lp,
      motive = motive_lp,
      relative_difference = abs(motive_lp - research_lp) / abs(research_lp),
      jacobian_error = abs((motive_lp_jacobian - motive_lp) -
                             sum(vapply(signatures, stick_log_jacobian,
                                        numeric(1)))),
      psi_error = max(abs(psi_back - unlist(signatures)))
    ))
  }
  results
}

cases <- list(
  list(k = 2, d = 6),
  list(k = c(2, 1), d = c(6, 5)),
  list(k = c(2, 2, 1), d = c(6, 5, 4)),
  list(k = c(1, 2, 1, 1), d = c(5, 6, 4, 3))
)
results <- do.call(rbind, lapply(seq_along(cases), function(i) {
  check_case(cases[[i]]$k, cases[[i]]$d, seed = i)
}))

cat("MOTIVE log-density validation,", format(Sys.time(), "%Y-%m-%d"), "\n")
cat("musicatk", as.character(utils::packageVersion("musicatk")),
    "| rstan", as.character(utils::packageVersion("rstan")),
    "| StanHeaders", as.character(utils::packageVersion("StanHeaders")),
    "\n\n")
print(results, digits = 10, row.names = FALSE)
pass <- all(results$relative_difference < 1e-8) &&
  all(results$jacobian_error < 1e-8) && all(results$psi_error < 1e-12)
cat("\nAll cases agree:", pass, "\n")
if (!pass) {
  stop("The log densities don't agree.")
}
