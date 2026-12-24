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
                        draws = S4Vectors::SimpleList()) {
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
      credible_intervals = S4Vectors::SimpleList(list(correlation = list(
        lower = correlation - 0.1, upper = pmin(correlation + 0.1, 1),
        probs = c(0.025, 0.975)
      ))),
      diagnostics = S4Vectors::SimpleList(list(per_chain = data.frame(
        chain = 1:2, mean_lp = c(-100, -101), kept = c(TRUE, FALSE)
      ))),
      fit_settings = list(
        engine = "stan", algorithm = "nuts", seed = 1,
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
