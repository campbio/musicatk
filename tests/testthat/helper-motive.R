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

    # Signatures concentrated on a few motifs, so they are distinct
    signatures <- lapply(modalities, function(modality) {
      n_motifs <- length(motifs[[modality]])
      values <- vapply(seq_len(k[[modality]]), function(i) {
        shape <- rep(0.05, n_motifs)
        shape[sample(n_motifs, max(2, n_motifs %/% 8))] <- 5
        draws <- stats::rgamma(n_motifs, shape) + 1e-8
        draws / sum(draws)
      }, numeric(n_motifs))
      matrix(values, nrow = n_motifs, dimnames = list(
        motifs[[modality]], paste0("Signature", seq_len(k[[modality]]))
      ))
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

  m <- create_musica_from_counts(counts[["SBS96"]], "SBS96")
  for (modality in setdiff(modalities, "SBS96")) {
    toy_motifs <- motifs[[modality]]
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
  list(musica = m, truth = list(
    signatures = signatures, exposures = exposures,
    correlation = correlation, counts = counts
  ))
}
