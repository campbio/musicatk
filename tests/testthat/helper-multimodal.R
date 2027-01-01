# Toy multimodal models for test-class-multimodal-model.R. They use the
# bundled musica object (12 samples, one SBS96 table). Only SBS96 is a real
# modality; TOYA and TOYB are made-up modalities with a few motifs.

# Random signatures whose columns sum to 1
.toy_signatures <- function(motifs, signatures) {
  values <- matrix(stats::runif(length(motifs) * length(signatures)),
    nrow = length(motifs), dimnames = list(motifs, signatures)
  )
  sweep(values, 2, colSums(values), "/")
}

# Random exposures, signatures x samples
.toy_exposures <- function(signatures, samples) {
  matrix(stats::rpois(length(signatures) * length(samples), 20) + 1,
    nrow = length(signatures), dimnames = list(signatures, samples)
  )
}

# MOTIVE-like: SBS96 (3 signatures) and TOYA (2), correlated
.toy_motive <- function(musica, model_id = "motive_toy", overwrite = FALSE,
                        draws = S4Vectors::SimpleList(),
                        diagnostics = NULL, intervals = TRUE,
                        rhat_quantile = 0.99) {
  utils::data("res", package = "musicatk", envir = environment())
  withr::with_seed(1, {
    samples <- sample_names(musica)
    sbs_motifs <- rownames(signatures(res, "result", "SBS96", "res"))
    sbs <- paste0("Signature", 1:3)
    toya <- paste0("Signature", 1:2)
    labels <- c(paste0("SBS96:", sbs), paste0("TOYA:", toya))
    correlation <- diag(5)
    dimnames(correlation) <- list(labels, labels)
    correlation[1, 4] <- correlation[4, 1] <- 0.6
    add_multimodal_result(musica, "result", model_id,
      method = "motive",
      signatures = list(
        SBS96 = .toy_signatures(sbs_motifs, sbs),
        TOYA = .toy_signatures(paste0("a", 1:5), toya)
      ),
      exposures = list(
        SBS96 = .toy_exposures(sbs, samples),
        TOYA = .toy_exposures(toya, samples)
      ),
      other_parameters = S4Vectors::SimpleList(
        correlation = correlation,
        mu = stats::setNames(stats::runif(5, 5, 20), labels),
        sigma = stats::setNames(stats::runif(5), labels)
      ),
      # SimpleList() takes a single list argument as its entries
      credible_intervals = if (intervals) {
        S4Vectors::SimpleList(list(correlation = list(
          lower = correlation - 0.1, upper = pmin(correlation + 0.1, 1),
          probs = c(0.025, 0.975)
        )))
      } else {
        S4Vectors::SimpleList()
      },
      diagnostics = if (is.null(diagnostics)) {
        S4Vectors::SimpleList(list(per_chain = data.frame(
          chain = 1:2, mean_lp = c(-100, -101), kept = c(TRUE, FALSE)
        )))
      } else {
        diagnostics
      },
      fit_settings = list(
        engine = "stan", algorithm = "nuts", seed = 1,
        control = list(rhat_threshold = 1.05, rhat_quantile = rhat_quantile),
        versions = c(musicatk = "2.7.38")
      ),
      draws = draws, overwrite = overwrite
    )
  })
}

# MOTET-like: processes MP1-MP3 in SBS96, TOYA and TOYB; MP3 has no TOYB
# component. The per-sample parameters are passed with their samples in
# reverse order, to check that they are put in sample order.
.toy_motet <- function(musica, model_id = "motet_toy", overwrite = FALSE,
                       draws = S4Vectors::SimpleList()) {
  utils::data("res", package = "musicatk", envir = environment())
  withr::with_seed(2, {
    samples <- sample_names(musica)
    sbs_motifs <- rownames(signatures(res, "result", "SBS96", "res"))
    processes <- paste0("MP", 1:3)
    modalities <- c("SBS96", "TOYA", "TOYB")
    activity <- matrix(exp(stats::rnorm(3 * length(samples), 3)),
      nrow = 3, dimnames = list(processes, samples)
    )
    epsilon <- matrix(stats::runif(9), nrow = 3,
      dimnames = list(processes, modalities)
    )
    epsilon["MP3", "TOYB"] <- 0
    epsilon <- epsilon / rowSums(epsilon)
    toyb <- c("MP1", "MP2")
    exposures <- list(
      SBS96 = activity * epsilon[, "SBS96"],
      TOYA = activity * epsilon[, "TOYA"],
      TOYB = activity[toyb, ] * epsilon[toyb, "TOYB"]
    )
    correlation <- diag(3)
    dimnames(correlation) <- list(processes, processes)
    coverage <- matrix(stats::runif(length(samples), 0.5, 1),
      nrow = 1, dimnames = list("coverage", samples)
    )
    signature_map <- data.frame(
      label = c(processes, processes, toyb),
      modality = rep(modalities, c(3, 3, 2)),
      signature = c(processes, processes, toyb),
      stringsAsFactors = FALSE
    )
    shuffled <- rev(samples)
    add_multimodal_result(musica, "result", model_id,
      method = "motet",
      signatures = list(
        SBS96 = .toy_signatures(sbs_motifs, processes),
        TOYA = .toy_signatures(paste0("a", 1:5), processes),
        TOYB = .toy_signatures(paste0("b", 1:4), toyb)
      ),
      exposures = exposures,
      signature_map = signature_map,
      other_parameters = S4Vectors::SimpleList(
        epsilon = epsilon, correlation = correlation
      ),
      sample_parameters = S4Vectors::SimpleList(
        activity = activity[, shuffled],
        coverage = coverage[, shuffled, drop = FALSE]
      ),
      credible_intervals = S4Vectors::SimpleList(list(activity = list(
        lower = activity[, shuffled] * 0.8,
        upper = activity[, shuffled] * 1.2,
        probs = c(0.05, 0.95)
      ))),
      draws = draws, overwrite = overwrite
    )
  })
}

# Diagnostics laid out as motive() stores them, for the toy MOTIVE model:
# chain 1 kept, chain 2 not kept, chain 3 failed; an lp__ trace of 10
# warmup and 10 sampling iterations for chains 1 and 2; a few parameters of
# each group. With advi = TRUE, the per-chain table of an ADVI fit (only
# 'amlp' is set) and nothing else.
.toy_diagnostics <- function(advi = FALSE) {
  per_chain <- data.frame(
    chain = 1:3, status = c("ok", "ok", "Sampling failed."),
    seconds = c(10, 12, NA), mean_lp = c(-100, -120, NA),
    amlp = c(-90, -95, NA), rhat = c(1.005, 1.04, NA),
    max_rhat = c(1.01, 1.2, NA),
    n_divergent = c(0, 3, NA), n_max_treedepth = c(0, 0, NA),
    borda = c(2, 0, NA), agrees = c(TRUE, NA, NA),
    kept = c(TRUE, FALSE, FALSE), reference = c(TRUE, FALSE, FALSE),
    stringsAsFactors = FALSE
  )
  if (advi) {
    per_chain[, c("mean_lp", "rhat", "max_rhat", "n_divergent",
                  "n_max_treedepth")] <- NA_real_
    return(S4Vectors::SimpleList(list(per_chain = per_chain)))
  }
  lp_trace <- data.frame(
    chain = rep(1:2, each = 20), iteration = rep(1:20, 2),
    warmup = rep(rep(c(TRUE, FALSE), each = 10), 2),
    lp = c(seq(-500, -100, length.out = 20), seq(-600, -120, length.out = 20))
  )
  per_parameter <- data.frame(
    parameter = c(
      "correlation[SBS96:Signature1,TOYA:Signature1]",
      "sigma[TOYA:Signature1]", "mu[SBS96:Signature1]",
      "exposures[SBS96:Signature1,sample1]",
      "signatures[SBS96:Signature1,A[C>A]A]",
      "signatures[TOYA:Signature2,a1]"
    ),
    rhat = c(1.001, 1.01, 1.02, 1.002, NA, 1.03),
    ess_bulk = c(400, 350, 300, 500, 200, 250),
    ess_tail = c(380, 330, 290, 450, 210, 260),
    stringsAsFactors = FALSE
  )
  S4Vectors::SimpleList(list(
    per_chain = per_chain, lp_trace = lp_trace, per_parameter = per_parameter
  ))
}

# MOTIVE-like with a chosen number of signatures in each modality, for the
# edge cases of plot_correlation(triangle = TRUE): a model with a single
# signature, and a modality with one. TOYA is left out when 'toya' is 0.
.toy_motive_counts <- function(musica, sbs = 3, toya = 2,
                               model_id = "motive_counts") {
  utils::data("res", package = "musicatk", envir = environment())
  withr::with_seed(3, {
    samples <- sample_names(musica)
    sbs_motifs <- rownames(signatures(res, "result", "SBS96", "res"))
    sbs_names <- paste0("Signature", seq_len(sbs))
    labels <- paste0("SBS96:", sbs_names)
    signatures <- list(SBS96 = .toy_signatures(sbs_motifs, sbs_names))
    exposures <- list(SBS96 = .toy_exposures(sbs_names, samples))
    if (toya > 0) {
      toya_names <- paste0("Signature", seq_len(toya))
      labels <- c(labels, paste0("TOYA:", toya_names))
      signatures$TOYA <- .toy_signatures(paste0("a", 1:5), toya_names)
      exposures$TOYA <- .toy_exposures(toya_names, samples)
    }
    correlation <- diag(length(labels))
    dimnames(correlation) <- list(labels, labels)
    add_multimodal_result(musica, "result", model_id,
      method = "motive", signatures = signatures, exposures = exposures,
      other_parameters = S4Vectors::SimpleList(correlation = correlation)
    )
  })
}
