# Record the genome build in the bundled musica objects (#225, ADR 0005).
#
# The 8 bundled musica objects were made from variants with
# select_genome("hg38") (data-raw/example_musica.R and
# data-raw/gdc_example_musica.R), so each sample is recorded as hg38. The
# ground truth of full_benchmark_example is made from counts
# (data-raw/make_full_benchmark_example.R), so it gets the genome_build slot
# with no build recorded, as create_musica_from_counts() gives. Variants,
# count tables, annotations and results are unchanged; the script checks it.
#
# Run from the package root with the package source loaded:
#   Rscript data-raw/genome_build.R

pkgload::load_all(".", quiet = TRUE)

# Stop unless 'after' holds the same data as 'before' in every other slot
check_unchanged <- function(before, after, name) {
  for (slot_name in setdiff(methods::slotNames(after), "genome_build")) {
    if (!identical(methods::slot(before, slot_name),
                   methods::slot(after, slot_name))) {
      stop(name, ": slot '", slot_name, "' changed")
    }
  }
}

musica_datasets <- c(
  "musica", "musica_annot", "musica_sbs96", "musica_sbs96_tiny", "res",
  "res_annot", "dbs_musica", "indel_musica"
)
for (dataset in musica_datasets) {
  env <- new.env()
  load(file.path("data", paste0(dataset, ".rda")), envir = env)
  before <- get(dataset, envir = env)
  after <- updateObject(before)
  genome_build(after) <- "hg38"
  methods::validObject(after)
  check_unchanged(before, after, dataset)
  assign(dataset, after, envir = env)
  save(list = dataset, envir = env, compress = "xz",
    file = file.path("data", paste0(dataset, ".rda"))
  )
  message(dataset, ": ", length(sample_names(after)), " samples on hg38")
}

env <- new.env()
load(file.path("data", "full_benchmark_example.rda"), envir = env)
before <- env$full_benchmark_example
full_benchmark_example <- updateObject(before)
invisible(methods::validObject(ground_truth(full_benchmark_example)))
check_unchanged(
  ground_truth(before), ground_truth(full_benchmark_example),
  "full_benchmark_example ground truth"
)
for (slot_name in setdiff(methods::slotNames(before), "ground_truth")) {
  stopifnot(identical(
    methods::slot(before, slot_name),
    methods::slot(full_benchmark_example, slot_name)
  ))
}
save(full_benchmark_example, compress = "bzip2",
  file = file.path("data", "full_benchmark_example.rda")
)
message("full_benchmark_example: ground truth updated, no build recorded")
