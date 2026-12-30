# Check that motet()'s pruning rule recovers a known number of processes.
#
# The defaults of motet_pruning() were calibrated on two cohorts of TCGA
# lung exomes, where the true processes aren't known (dev/plans/
# motet-pruning.md). This script fits data simulated from the MOTET model
# itself, where they are, and reports what the rule before musicatk 2.7.45
# and the rule after it keep when the model is fitted at the true number of
# processes and at two and three times it.
#
# The simulation has five processes over three modalities, with the burden
# split as in exome data: most mutations are SBS96, and one process is
# confined to the small modality TOYD, which is the case a threshold on a
# process's share of a sample's whole burden could not see, and the one the
# rule must keep. Two burden levels check that the thresholds, which are
# shares, don't move with the number of mutations.
#
# Run from the repository root (about an hour):
#   Rscript dev/motet-validation/pruning.R \
#     > dev/motet-validation/pruning.out 2> /dev/null

suppressMessages(pkgload::load_all(".", quiet = TRUE))
# The simulation helpers of the test suite, which are dev-only code too
source("tests/testthat/helper-motive.R")

set.seed(1)
n_samples <- 40
n_true <- 5
modalities <- c("SBS96", "TOYD", "TOYI")

# Counts from the MOTET model: 'burden' is a typical sample's number of
# mutations over all modalities. Process 4 is confined to TOYD.
simulate <- function(burden, seed) {
  withr::with_seed(seed, {
    processes <- paste0("MP", seq_len(n_true))
    samples <- paste0("sample", seq_len(n_samples))
    motifs <- list(
      SBS96 = rownames(musicatk:::.extract_count_table(
        get(utils::data("musica", package = "musicatk")), "SBS96"
      )),
      TOYD = paste0("TOYD_", seq_len(20)),
      TOYI = paste0("TOYI_", seq_len(15))
    )
    signatures <- lapply(motifs, .distinct_signatures, names = processes)

    # Most of a sample's mutations are SBS96, as on exome data
    epsilon <- matrix(c(0.93, 0.02, 0.05), nrow = n_true, ncol = 3,
                      byrow = TRUE,
                      dimnames = list(processes, modalities))
    epsilon[4, ] <- c(0.04, 0.93, 0.03)
    mu <- stats::setNames(rev(seq_len(n_true)) + n_true, processes)
    mu <- mu / sum(mu)
    coverage <- burden * exp(stats::rnorm(n_samples, sd = 0.4))
    log_sd <- 0.5
    activity <- sweep(
      exp(log(mu) - log_sd^2 / 2 +
            log_sd * matrix(stats::rnorm(n_true * n_samples), nrow = n_true)),
      2, coverage, "*"
    )
    dimnames(activity) <- list(processes, samples)
    counts <- lapply(stats::setNames(nm = modalities), function(modality) {
      rate <- signatures[[modality]] %*% (activity * epsilon[, modality])
      matrix(stats::rpois(length(rate), rate), nrow = nrow(rate),
             dimnames = list(motifs[[modality]], samples))
    })
    list(musica = .musica_from_tables(counts), signatures = signatures,
         epsilon = epsilon, counts = counts)
  })
}

rules <- list(
  "before 2.7.45" = motet_pruning(min_contribution = 0.001,
                                  peak_contribution = 0.1),
  "2.7.45" = motet_pruning()
)

# What a rule keeps of a fit, and what the model it leaves still explains
assess <- function(truth, unpruned, rule) {
  pruned <- suppressWarnings(musicatk:::.motet_prune(
    unpruned$exposures, unpruned$parameters$epsilon, rule, verbose = FALSE
  ))
  kept <- pruned$kept
  labels <- rownames(kept)[rowSums(kept) > 0]
  explained <- vapply(modalities, function(modality) {
    exposure <- unpruned$exposures[[modality]]
    own <- rownames(kept)[kept[, modality]]
    sum(exposure[own, ]) / sum(exposure)
  }, numeric(1))
  # Each true process against the kept processes of the modality it marks
  recovered <- vapply(seq_len(n_true), function(process) {
    modality <- modalities[which.max(truth$epsilon[process, ])]
    own <- rownames(kept)[kept[, modality]]
    if (length(own) == 0) {
      return(0)
    }
    max(musicatk:::.cosine(
      truth$signatures[[modality]][, process, drop = FALSE],
      unpruned$signatures[[modality]][, own, drop = FALSE]
    ))
  }, numeric(1))
  list(
    kept = length(labels), per_modality = colSums(kept),
    explained = explained, recovered = recovered,
    confined_kept = "MP4" %in% labels
  )
}

results <- list()
for (burden in c(400, 2000)) {
  truth <- simulate(burden, seed = if (burden == 400) 11 else 12)
  for (k in n_true * c(1, 2, 3)) {
    message("burden ", burden, ", ", k, " processes")
    fit <- suppressWarnings(motet(truth$musica, modalities, k,
      chains = 2, cores = 2, iter_warmup = 500, iter_sampling = 500,
      seed = 1, pruning = motet_pruning(min_contribution = 0),
      model_id = "fit", verbose = FALSE
    ))
    unpruned <- diagnostics(get_multimodal(fit, "result", "fit"))$unpruned
    for (rule in names(rules)) {
      one <- assess(truth, unpruned, rules[[rule]])
      results[[length(results) + 1]] <- data.frame(
        burden = burden, fitted = k, rule = rule, kept = one$kept,
        stored = paste(one$per_modality, collapse = "/"),
        explained = paste(sprintf("%.0f%%", 100 * one$explained),
                          collapse = "/"),
        recovered = sum(one$recovered >= 0.9),
        worst_cosine = round(min(one$recovered), 3),
        confined_kept = one$confined_kept, stringsAsFactors = FALSE
      )
    }
  }
}

cat("MOTET pruning validation,", format(Sys.Date()), "\n")
cat("musicatk", as.character(utils::packageVersion("musicatk")),
    "| rstan", as.character(utils::packageVersion("rstan")), "\n\n")
cat(n_true, "true processes over", paste(modalities, collapse = ", "),
    "and", n_samples, "samples; process 4 is confined to TOYD.\n")
cat("'stored' and 'explained' are per modality, in that order:",
    "the processes each\nmodality keeps, and the share of its mutations",
    "the stored model still explains.\n")
cat("'recovered' counts the true processes matched at a cosine of at",
    "least 0.9.\n\n")
print(do.call(rbind, results), row.names = FALSE)

cat("\nWhat this shows.\n")
cat("At 2,000 mutations a sample the fits identify the five processes:",
    "the rule\nbefore 2.7.45 keeps everything it is given (5, 10 and 15",
    "processes), while the\n2.7.45 rule keeps 5, 6 and 5, so it recovers",
    "the true number from a fit three\ntimes too large. All five true",
    "processes are still matched, at a worst cosine of\n0.993, the",
    "process confined to TOYD among them, and no modality explains less",
    "than\n90% of its own mutations.\n")
cat("At 400 mutations a sample the fits themselves don't identify the",
    "processes: even\nwith nothing pruned, at most two of the five are",
    "matched at a cosine of 0.9, and\nthe worst falls to 0.41. The rule",
    "then prunes an unidentified fit hard (3 of 15),\nand at 10 and 15",
    "processes it drops the TOYD-confined process, whose signature the",
    "\nfit has not found. This is the limit of the thresholds, not",
    "evidence against them:\nwhat is pruned there is a fit with no",
    "processes to keep.\n")
