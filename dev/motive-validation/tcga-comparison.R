# Compare musicatk's MOTIVE Stan model with the research model (old name
# MOTIF) on real data: about 100 samples of the TCGA lung SBS96, DBS78 and
# ID83 tables used by the research run, K = 10/5/5.
#
# Both models get identical data, priors and initial values: the research
# run's priors (alpha 0.5/0.25/0.25, sigma Gamma(3, 3), LKJ(0.5), and its
# per-cell Gamma quantile tuning of mu, used as the inverse-Gamma's shape and
# scale as the research run did with sparsetune = 0), so only the code
# differs. Both are compiled the same way, with rstan::stan_model(), so their
# run times can be compared. Each runs 2 chains of 500 warmup and 500
# sampling iterations with the same seed. The script records, for the chain
# with the highest mean lp__ of each model, the cosine similarity of
# one-to-one matched posterior-mean signatures, the correlation of the
# matched mu estimates, and the run times.
#
# Run from the repository root (it takes hours; run it in the background):
#   Rscript dev/motive-validation/tcga-comparison.R \
#     > dev/motive-validation/tcga-comparison.out 2> /dev/null
# The research files are read from MOTIVE_RESEARCH_DIR, by default
# ~/Documents/MUSICATK_MOTIVE. MOTIVE_N_SAMPLES and MOTIVE_ITER (warmup and
# sampling iterations each) shrink the run if needed.

research_dir <- path.expand(
  Sys.getenv("MOTIVE_RESEARCH_DIR", "~/Documents/MUSICATK_MOTIVE")
)
n_samples <- as.integer(Sys.getenv("MOTIVE_N_SAMPLES", "100"))
n_iter <- as.integer(Sys.getenv("MOTIVE_ITER", "500"))
alpha_file <- file.path(research_dir, "MOTIF_M3_alpha.stan")
data_files <- file.path(research_dir, "data",
                        c("SBS96.txt", "DBS78.txt", "ID83.txt"))
if (!all(file.exists(c(alpha_file, data_files)))) {
  stop(
    "The research files were not found in '", research_dir, "'. Set ",
    "MOTIVE_RESEARCH_DIR to the folder holding MOTIF_M3_alpha.stan and ",
    "data/."
  )
}
k <- c(SBS96 = 10, DBS78 = 5, ID83 = 5)
seed <- 123

# Motifs x samples tables, restricted to samples present in all three
tables <- lapply(data_files, function(file) {
  x <- utils::read.delim(file, check.names = FALSE)
  rownames(x) <- x[[1]]
  as.matrix(x[, -1])
})
names(tables) <- names(k)
samples <- Reduce(intersect, lapply(tables, colnames))
set.seed(1)
samples <- sort(sample(samples, n_samples))
tables <- lapply(tables, function(x) x[, samples])
d <- vapply(tables, nrow, integer(1))

# The research run's tuning of mu: a Gamma fitted to the quantiles of all
# cells of a table, with a lower bound 'eps' on both parameters
gamma_quantile_tuning <- function(values, eps) {
  q <- c(0.25, 0.5, 0.75)
  observed <- stats::quantile(values, probs = q)
  ssr <- function(par) {
    sum((stats::qgamma(q, shape = par[1], rate = par[2]) - observed)^2)
  }
  stats::optim(rep(1, 2), ssr, lower = rep(eps, 2), upper = rep(Inf, 2),
               method = "L-BFGS-B")$par
}
mu_prior <- mapply(function(x, eps) gamma_quantile_tuning(as.vector(x), eps),
                   tables, c(0.001, 0.01, 0.01))

alpha <- list(rep(0.5, d[1]), rep(0.25, d[2]), rep(0.25, d[3]))
priors <- list(m0 = mu_prior[1, ], m1 = mu_prior[2, ], s0 = rep(3, 3),
               s1 = rep(3, 3), r0 = 0.5)

research_data <- c(list(
  K = unname(k), N = n_samples, D = unname(d), alpha_sbs = alpha[[1]],
  alpha_dbs = alpha[[2]], alpha_ind = alpha[[3]],
  count1 = t(tables[[1]]), count2 = t(tables[[2]]), count3 = t(tables[[3]])
), lapply(priors, unname))
motive_data <- c(list(
  M = 3L, N = n_samples, K = unname(k), D = unname(d),
  alpha = unlist(alpha), counts = unlist(lapply(tables, as.vector)),
  use_jacobian = 1L
), lapply(priors, unname))

run <- function(file, data, init_name) {
  model <- rstan::stan_model(file, verbose = FALSE)
  init <- lapply(1:2, function(i) {
    stats::setNames(list(diag(sum(k))), init_name)
  })
  start <- Sys.time()
  fit <- rstan::sampling(model, data = data, chains = 2, cores = 2,
                         iter = 2 * n_iter, warmup = n_iter, seed = seed,
                         init = init, refresh = 0,
                         control = list(adapt_delta = 0.9,
                                        max_treedepth = 10))
  list(fit = fit, seconds = as.numeric(difftime(Sys.time(), start,
                                                units = "secs")))
}
research <- run(alpha_file, research_data, "rho_tilde_L")
motive <- run("inst/stan/motive.stan", motive_data, "L")

# Posterior means of the chain with the highest mean lp__: signatures as
# motifs x signatures per modality, and mu
chain_means <- function(fit, signatures) {
  draws <- rstan::extract(fit, permuted = FALSE)
  lp <- apply(draws[, , "lp__", drop = FALSE], 2, mean)
  best <- which.max(lp)
  means <- colMeans(draws[, best, ])
  list(best = best, lp = lp, mu = means[grep("^mu\\[", names(means))],
       signatures = signatures(means))
}
research_means <- chain_means(research$fit, function(means) {
  lapply(1:3, function(m) {
    values <- means[grep(paste0("^psi", m, "\\["), names(means))]
    # psi_m[k, d], column-major: k fastest
    t(matrix(values, nrow = k[m]))
  })
})
motive_means <- chain_means(motive$fit, function(means) {
  values <- means[grep("^psi\\[", names(means))]
  ends <- cumsum(k * d)
  starts <- ends - k * d + 1
  lapply(1:3, function(m) {
    matrix(values[starts[m]:ends[m]], nrow = d[m])
  })
})

cosine <- function(a, b) {
  crossprod(a, b) / outer(sqrt(colSums(a^2)), sqrt(colSums(b^2)))
}
matched <- data.frame()
mu_order <- integer()
offset <- 0
for (m in 1:3) {
  similarity <- cosine(research_means$signatures[[m]],
                       motive_means$signatures[[m]])
  permutation <- as.integer(clue::solve_LSAP(similarity, maximum = TRUE))
  matched <- rbind(matched, data.frame(
    modality = names(k)[m], research_signature = seq_len(k[m]),
    motive_signature = permutation,
    cosine = similarity[cbind(seq_len(k[m]), permutation)]
  ))
  mu_order <- c(mu_order, offset + permutation)
  offset <- offset + k[m]
}

cat("MOTIVE vs research model on TCGA,", format(Sys.time(), "%Y-%m-%d"),
    "\n")
cat("rstan", as.character(utils::packageVersion("rstan")), "| StanHeaders",
    as.character(utils::packageVersion("StanHeaders")), "\n")
cat(n_samples, "samples; K =", paste(k, collapse = "/"), ";", n_iter,
    "warmup +", n_iter, "sampling iterations; 2 chains; seed", seed, "\n\n")
cat("Run time (seconds): research", round(research$seconds),
    "| MOTIVE", round(motive$seconds), "| speedup",
    round(research$seconds / motive$seconds, 1), "\n")
cat("Mean lp__ per chain: research", round(research_means$lp, 1),
    "| MOTIVE", round(motive_means$lp, 1), "\n")
cat("Best chains: research", research_means$best, "| MOTIVE",
    motive_means$best, "\n\n")
print(matched, digits = 4, row.names = FALSE)
cat("\nMean matched cosine similarity by modality:\n")
print(tapply(matched$cosine, matched$modality, mean), digits = 4)
cat("\nCorrelation of matched mu (log scale):",
    round(stats::cor(log(research_means$mu), log(motive_means$mu[mu_order])),
          4), "\n")
cat("Divergences: research",
    sum(vapply(rstan::get_sampler_params(research$fit, inc_warmup = FALSE),
               function(x) sum(x[, "divergent__"]), numeric(1))),
    "| MOTIVE",
    sum(vapply(rstan::get_sampler_params(motive$fit, inc_warmup = FALSE),
               function(x) sum(x[, "divergent__"]), numeric(1))), "\n")
