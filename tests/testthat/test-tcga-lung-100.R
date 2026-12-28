context("Test the curated TCGA lung sample list")
library("musicatk")

test_that(desc = "The curated TCGA lung sample list is usable", {
  sample_file <- system.file("extdata", "tcga_lung_100.txt",
    package = "musicatk"
  )
  expect_true(file.exists(sample_file))

  samples <- read.table(sample_file, header = TRUE)$sample
  # 100 samples were chosen by inst/script/tcga_lung_100.R; the test
  # allows a range so that a re-selection does not have to change it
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
