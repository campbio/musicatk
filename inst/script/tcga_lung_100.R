# Choose the 100 TCGA lung samples in inst/extdata/tcga_lung_100.txt, and
# run a test fit on them.
#
# These samples are used by the MOTIVE and MOTET articles
# (vignettes/articles/tutorial_motive.Rmd.orig and tutorial_motet.Rmd.orig),
# which fit the SBS96, DBS78 and IND83 tables of all 100 of them jointly,
# and they are meant to serve other multimodal models as well. The
# samples are curated so that several mutational processes are clearly
# present and each one marks more than one modality:
#
#   * mismatch repair deficient samples (SBS6/14/15/20/21/26/44, with
#     ID1/ID2 from slippage at repeats),
#   * samples with UV signatures (SBS7a-d, with DBS1 and ID13),
#   * the rest: tobacco smoking samples with a high SBS4 (with DBS2 and
#     ID3).
#
# Every sample must have enough mutations in all three tables. The chosen
# barcodes are written to inst/extdata/tcga_lung_100.txt, which the article
# reads, so that the article neither downloads every lung sample nor
# repeats this selection.
#
# The script then fits MOTIVE once with the article's settings, so the
# number of signatures can be chosen from a real fit. It prints the run
# time, the convergence diagnostics, each signature's mean exposure with
# its credible interval, and each signature's closest COSMIC match.
#
# Run from the repository root (it downloads about 120 MB from the GDC,
# builds count tables for every lung sample and fits the model, so it
# takes well over an hour; run it in the background):
#   Rscript inst/script/tcga_lung_100.R > inst/script/tcga_lung_100.out 2>&1
#
# Intermediate results are cached in MUSICATK_TCGA_LUNG_CACHE (by default
# ~/.cache/musicatk-tcga-lung-100), so a second run skips the download and
# the count tables. The thresholds and the number of signatures of the test
# fit are set at the top of the script.

suppressPackageStartupMessages({
  library(musicatk)
  library(TCGAbiolinks)
})

cache_dir <- path.expand(
  Sys.getenv("MUSICATK_TCGA_LUNG_CACHE", "~/.cache/musicatk-tcga-lung-100")
)
dir.create(cache_dir, showWarnings = FALSE, recursive = TRUE)
barcode_file <- file.path("inst", "extdata", "tcga_lung_100.txt")
if (!dir.exists(dirname(barcode_file))) {
  stop("Run this script from the repository root.")
}

# Selection parameters. Each is printed below, so the recorded output says
# exactly how the samples were chosen.
target_n <- 100L
# Only one mutation is asked for in the smaller tables: these are exome
# data, where mismatch repair samples have very few double base
# substitutions and UV samples very few indels, so a higher minimum drops
# exactly the samples the article is about
min_counts <- c(SBS96 = 50, DBS78 = 1, IND83 = 1)
mmr_sigs <- c("SBS6", "SBS14", "SBS15", "SBS20", "SBS21", "SBS26", "SBS44")
uv_sigs <- c("SBS7a", "SBS7b", "SBS7c", "SBS7d")
smoking_sig <- "SBS4"
mmr_min_prop <- 0.2
uv_min_prop <- 0.2
smoking_min_prop <- 0.25
projects <- c("TCGA-LUAD", "TCGA-LUSC")
genome <- "hg38"
modalities <- c("SBS96", "DBS78", "IND83")
# The number of signatures of the test fit. The model keeps every
# signature it is given: unneeded ones settle at a low mean exposure and
# absorb noise rather than emptying out, so these follow the processes the
# samples are expected to carry.
test_k <- c(SBS96 = 5, DBS78 = 2, IND83 = 4)
seed <- 1

cat("TCGA lung sample selection,", format(Sys.Date()), "\n")
cat("musicatk", as.character(packageVersion("musicatk")),
    "| TCGAbiolinks", as.character(packageVersion("TCGAbiolinks")),
    "| rstan", as.character(packageVersion("rstan")), "\n")
cat("Projects:", paste(projects, collapse = ", "), "| genome", genome, "\n")
cat("Target samples:", target_n, "| test fit K =",
    paste(modalities, test_k[modalities], sep = " ", collapse = ", "), "\n")
cat("Minimum counts per table:",
    paste(names(min_counts), min_counts, sep = " ", collapse = ", "), "\n")
cat("Minimum exposure proportion: MMR", mmr_min_prop, "| UV", uv_min_prop,
    "| smoking", smoking_min_prop, "\n")
cat("MMR signatures:", paste(mmr_sigs, collapse = ", "), "\n")
cat("UV signatures:", paste(uv_sigs, collapse = ", "), "\n\n")

# A step's result is computed once and then read from the cache. The
# settings a step depends on go in its file name, so that changing them,
# for example adding a project or another genome build, computes the step
# again instead of silently reusing a result from the old settings.
cached <- function(name, expr, settings = NULL) {
  stamp <- paste(c(name, settings), collapse = "-")
  file <- file.path(cache_dir, paste0(stamp, ".rds"))
  if (file.exists(file)) {
    cat("Reading", name, "from the cache\n")
    return(readRDS(file))
  }
  value <- force(expr)
  saveRDS(value, file)
  return(value)
}
# What each cached step depends on
variant_settings <- c(sub("TCGA-", "", projects), genome)
count_settings <- c(variant_settings, modalities)

# Variants and the tumour type of every lung sample --------------------

downloaded <- cached("variants", settings = variant_settings, expr = {
  cat("Downloading the masked somatic mutations of",
      paste(projects, collapse = " and "), "from the GDC\n")
  variants <- NULL
  annot <- NULL
  for (project in projects) {
    query <- GDCquery(
      project = project,
      data.category = "Simple Nucleotide Variation",
      data.type = "Masked Somatic Mutation",
      workflow.type = "Aliquot Ensemble Somatic Variant Merging and Masking",
      experimental.strategy = "WXS",
      data.format = "maf"
    )
    # In chunks: the GDC sometimes returns a corrupt archive when all of
    # a project's files are asked for at once
    GDCdownload(query, directory = file.path(cache_dir, "GDCdata"),
                files.per.chunk = 100)
    maf <- GDCprepare(query, directory = file.path(cache_dir, "GDCdata"))
    project_variants <- extract_variants_from_matrix(maf)
    project_samples <- unique(as.character(project_variants$sample))
    variants <- rbind(variants, project_variants)
    annot <- rbind(annot, data.frame(
      ID = project_samples,
      Tumor_Type = sub("TCGA-", "", project),
      stringsAsFactors = FALSE
    ))
  }
  list(variants = variants, annot = annot)
})
variants <- downloaded$variants
annot <- downloaded$annot
rownames(annot) <- annot$ID
cat("Lung samples with variants:", nrow(annot), "\n")
cat("By tumour type:",
    paste(names(table(annot$Tumor_Type)), table(annot$Tumor_Type),
          sep = " ", collapse = ", "), "\n\n")

# Count tables for every lung sample -----------------------------------

counts <- cached("counts", settings = count_settings, expr = {
  cat("Building the", paste(modalities, collapse = ", "), "tables\n")
  g <- select_genome(genome)
  musica <- create_musica_from_variants(variants, g, verbose = FALSE)
  samp_annot(musica, "Tumor_Type") <- annot[sample_names(musica), "Tumor_Type"]
  for (modality in modalities) {
    build_standard_table(musica, g, modality, overwrite = TRUE)
  }
  lapply(modalities, function(modality) {
    get_count_table(tables(musica)[[modality]])
  })
})
names(counts) <- modalities
totals <- vapply(counts, colSums, numeric(ncol(counts[[1]])))
cat("Samples in every table:", nrow(totals), "\n")

# Samples with enough mutations in all three tables
enough <- rownames(totals)[
  rowSums(totals >= rep(min_counts[colnames(totals)],
                        each = nrow(totals))) == length(modalities)
]
cat("Samples with enough mutations in all three tables:", length(enough),
    "\n")
cat("Median counts of those samples:",
    paste(modalities,
          round(apply(totals[enough, modalities, drop = FALSE], 2, median)),
          sep = " ", collapse = ", "), "\n\n")

# COSMIC exposures, to see which processes each sample carries ---------

# Predicted for every sample, not only the candidates, so the cache stays
# valid when the thresholds above change
exposure_props <- cached("cosmic_all", settings = count_settings, expr = {
  cat("Predicting COSMIC v3.6 SBS exposures for all",
      ncol(counts[["SBS96"]]), "samples\n")
  data(cosmic_v3_6_sbs_sigs_grch38, package = "musicatk")
  musica <- create_musica_from_counts(counts[["SBS96"]], "SBS96")
  predict_exposure(
    musica = musica, modality = "SBS96",
    signature_res = cosmic_v3_6_sbs_sigs_grch38, algorithm = "lda",
    model_id = "cosmic"
  )
  exposure <- exposures(get_model(musica, "result", "SBS96", "cosmic"))
  sweep(exposure, 2, colSums(exposure), "/")
})
exposure_props <- exposure_props[, enough]

process_prop <- function(signature_names) {
  present <- intersect(signature_names, rownames(exposure_props))
  colSums(exposure_props[present, , drop = FALSE])
}
mmr_prop <- process_prop(mmr_sigs)
uv_prop <- process_prop(uv_sigs)
smoking_prop <- process_prop(smoking_sig)

# The samples of each group, most exposed first -------------------------

mmr_samples <- names(sort(mmr_prop[mmr_prop >= mmr_min_prop],
                          decreasing = TRUE))
uv_samples <- setdiff(
  names(sort(uv_prop[uv_prop >= uv_min_prop], decreasing = TRUE)),
  mmr_samples
)
smoking_candidates <- setdiff(
  names(smoking_prop)[smoking_prop >= smoking_min_prop],
  c(mmr_samples, uv_samples)
)
# Of the smoking samples, the ones with the most mutations, so their
# signatures are well determined in every modality
smoking_order <- smoking_candidates[
  order(totals[smoking_candidates, "SBS96"], decreasing = TRUE)
]
n_smoking <- max(0L, target_n - length(mmr_samples) - length(uv_samples))
smoking_samples <- head(smoking_order, n_smoking)
selected <- c(mmr_samples, uv_samples, smoking_samples)

report_group <- function(label, samples, prop) {
  cat(label, ": ", length(samples), " samples", sep = "")
  if (length(samples) == 0) {
    cat("\n")
    return(invisible(NULL))
  }
  cat(" (", paste(names(table(annot[samples, "Tumor_Type"])),
                  table(annot[samples, "Tumor_Type"]),
                  sep = " ", collapse = ", "), ")\n", sep = "")
  group <- data.frame(
    sample = samples,
    type = annot[samples, "Tumor_Type"],
    proportion = round(prop[samples], 3),
    SBS96 = totals[samples, "SBS96"],
    DBS78 = totals[samples, "DBS78"],
    IND83 = totals[samples, "IND83"]
  )
  print(head(group, 20), row.names = FALSE)
  if (nrow(group) > 20) {
    cat("... and", nrow(group) - 20, "more\n")
  }
  cat("\n")
}

cat("\nSelected samples\n")
report_group("Mismatch repair deficient", mmr_samples, mmr_prop)
report_group("UV", uv_samples, uv_prop)
report_group("Smoking", smoking_samples, smoking_prop)
cat("Total selected:", length(selected), "\n\n")

writeLines(c("sample", sort(selected)), barcode_file)
cat("Wrote", length(selected), "barcodes to", barcode_file, "\n\n")

# The test fit ----------------------------------------------------------

cat("Fitting MOTIVE with K =",
    paste(modalities, test_k[modalities], sep = " ", collapse = ", "),
    "on", length(selected), "samples\n")
g <- select_genome(genome)
fit_variants <- variants[variants$sample %in% selected, ]
fit_musica <- create_musica_from_variants(fit_variants, g, verbose = FALSE)
for (modality in modalities) {
  build_standard_table(fit_musica, g, modality, overwrite = TRUE)
}
elapsed <- system.time({
  fit_musica <- motive(fit_musica,
    modality = modalities, num_signatures = test_k,
    cores = 4, seed = seed
  )
})
model_id <- paste(c("motive", test_k[modalities]), collapse = "_")
cat("\nFit time (seconds):", round(elapsed[["elapsed"]]), "\n\n")

joint <- get_multimodal(fit_musica, "result", model_id)
cat("Per-chain diagnostics\n")
print(diagnostics(joint)$per_chain, row.names = FALSE)
per_parameter <- diagnostics(joint)$per_parameter
cat("\nWorst R-hat:", round(max(per_parameter$rhat, na.rm = TRUE), 3),
    "| smallest bulk ESS:",
    round(min(per_parameter$ess_bulk, na.rm = TRUE)), "\n\n")

mu <- other_parameters(joint)$mu
mu_interval <- credible_intervals(joint)$mu
cat("Mean exposure of each signature\n")
print(data.frame(
  label = names(mu),
  mu = round(mu, 1),
  lower = round(mu_interval$lower, 1),
  upper = round(mu_interval$upper, 1)
), row.names = FALSE)

cat("\nClosest COSMIC v3.6 match of each signature\n")
cosmic_sets <- c(SBS96 = "cosmic_v3_6_sbs_sigs_grch38",
                 DBS78 = "cosmic_v3_6_dbs_sigs_grch38",
                 IND83 = "cosmic_v3_6_indel_sigs")
for (modality in modalities) {
  data(list = cosmic_sets[[modality]], package = "musicatk")
  reference <- signatures(get(cosmic_sets[[modality]]))
  fitted <- signatures(get_model(fit_musica, "result", modality, model_id))
  similarity <- t(apply(fitted, 2, function(signature) {
    apply(reference, 2, function(other) {
      sum(signature * other) /
        sqrt(sum(signature^2) * sum(other^2))
    })
  }))
  best <- apply(similarity, 1, function(row) {
    order(row, decreasing = TRUE)[seq_len(2)]
  })
  cat("\n", modality, "\n", sep = "")
  print(data.frame(
    signature = rownames(similarity),
    best = colnames(reference)[best[1, ]],
    cosine = round(similarity[cbind(seq_len(nrow(similarity)), best[1, ])], 3),
    second = colnames(reference)[best[2, ]],
    cosine2 = round(similarity[cbind(seq_len(nrow(similarity)), best[2, ])], 3)
  ), row.names = FALSE)
}

cat("\nSession information\n")
print(sessionInfo())
