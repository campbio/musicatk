context("Test the sample list of the MOTIVE article")
library("musicatk")

test_that(desc = "The MOTIVE article's sample list is usable", {
  sample_file <- system.file("extdata", "motive_tcga_lung_samples.txt",
    package = "musicatk"
  )
  expect_true(file.exists(sample_file))

  samples <- read.table(sample_file, header = TRUE)$sample
  # About 100 samples were chosen; the exact number depends on how many
  # carry each process (dev/motive-article/select-samples.R)
  expect_gt(length(samples), 50)
  expect_lt(length(samples), 150)
  expect_false(anyDuplicated(samples) > 0)

  # Every entry is a TCGA aliquot barcode, as the GDC MAFs name samples
  barcode <- paste0(
    "^TCGA-[0-9A-Z]{2}-[0-9A-Z]{4}-[0-9]{2}[A-Z]-[0-9]{2}[A-Z]",
    "-[0-9A-Z]{4}-[0-9]{2}$"
  )
  expect_true(all(grepl(barcode, samples)))
})
