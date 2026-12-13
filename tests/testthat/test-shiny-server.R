# Tests for inst/shiny/server.R, driven with shiny::testServer(). An error
# in an observer ends a real session, and closes the test session, so
# session$isClosed() shows whether an observer failed.

test_that("combining one table says two or more are needed (#277)", {
  env <- shiny_server_env()
  shiny::testServer(env$server, {
    vals$musica <- dbs_musica
    session$setInputs(combined_table_name = "comb", combine_tables = "SBS96")
    session$setInputs(Combine = 1)
    expect_false(session$isClosed())
    expect_error(output$combine_warning, "two or more tables")
  })
})

test_that("comparing with no threshold asks for one (#277)", {
  env <- shiny_server_env()
  shiny::testServer(env$server, {
    session$setInputs(select_result_a = "result", select_model_a = "model",
                      Threshold = "")
    session$setInputs(compare_results = 1)
    expect_false(session$isClosed())
    expect_error(output$compare_validate, "similarity threshold")
  })
})

test_that("comparing with a threshold outside 0 to 1 asks for one", {
  env <- shiny_server_env()
  shiny::testServer(env$server, {
    session$setInputs(select_result_a = "result", select_model_a = "model")
    for (threshold in c("abc", "5")) {
      session$setInputs(Threshold = threshold)
      session$setInputs(compare_results = threshold)
      expect_error(output$compare_validate, "similarity threshold")
    }
  })
})

test_that("comparing before the model input exists doesn't fail (#278)", {
  env <- shiny_server_env()
  shiny::testServer(env$server, {
    session$setInputs(select_result_a = "result", Threshold = ".5")
    session$setInputs(compare_results = 1)
    expect_false(session$isClosed())
    expect_error(output$compare_validate, "model ID")
  })
})

test_that("predicting before its inputs exist doesn't fail (#278)", {
  env <- shiny_server_env()
  shiny::testServer(env$server, {
    vals$musica <- musica_sbs96_tiny
    session$setInputs(predict_sigs = 1)
    expect_false(session$isClosed())
    expect_error(output$predict_warning, "result list name")
  })
})

test_that("discovering before its inputs exist doesn't fail (#278)", {
  env <- shiny_server_env()
  shiny::testServer(env$server, {
    vals$musica <- musica_sbs96_tiny
    session$setInputs(discover_signatures = 1)
    expect_false(session$isClosed())
    expect_error(output$discover_warning, "result list name")
  })
})

test_that("discovery accepts 10 or more signatures (#278)", {
  env <- shiny_server_env()
  shiny::testServer(env$server, {
    vals$musica <- musica_sbs96_tiny
    # The model ID is missing, so the check stops before discovery runs.
    # number_of_signatures is text, and "10" >= 2 is FALSE as strings.
    session$setInputs(discover_result_name = "result",
                      discover_model_name = "",
                      number_of_signatures = "10", n_start = "1",
                      select_discover_table = "SBS96")
    session$setInputs(discover_signatures = 1)
    msg <- tryCatch(output$discover_warning,
                    error = function(e) conditionMessage(e))
    expect_match(msg, "model ID")
    expect_no_match(msg, "2 or more signatures")
  })
})

test_that("discovery asks for random starts that are a number of 1 or more", {
  env <- shiny_server_env()
  shiny::testServer(env$server, {
    vals$musica <- musica_sbs96_tiny
    session$setInputs(discover_result_name = "result",
                      discover_model_name = "model",
                      number_of_signatures = "2",
                      select_discover_table = "SBS96")
    for (n_start in c("ten", "0")) {
      session$setInputs(n_start = n_start)
      session$setInputs(discover_signatures = n_start)
      expect_false(session$isClosed())
      expect_error(output$discover_warning, "random starts")
    }
  })
})

test_that("group and color by annotation work before the other exists (#278)", {
  env <- shiny_server_env()
  alerts <- record_shinyalerts()
  shiny::testServer(env$server, {
    vals$musica <- musica_sbs96_tiny
    session$setInputs(group1 = "annotation")
    expect_false(session$isClosed())
  })
  shiny::testServer(env$server, {
    vals$musica <- musica_sbs96_tiny
    session$setInputs(color = "annotation")
    expect_false(session$isClosed())
  })
  # musica_sbs96_tiny has no annotations, so each says so
  texts <- vapply(alerts(), `[[`, "", "text")
  expect_length(texts, 2)
  expect_match(texts, "Annotation not found")
})

test_that("a failed combine doesn't say the table was created (#279)", {
  notes <- character()
  local_mocked_bindings(
    showNotification = function(ui, ...) {
      notes <<- c(notes, as.character(ui))
      invisible(NULL)
    },
    .package = "shiny"
  )
  alerts <- record_shinyalerts()
  env <- shiny_server_env()
  shiny::testServer(env$server, {
    vals$musica <- dbs_musica
    # "SBS96" exists already, and combine_count_tables() won't overwrite it
    session$setInputs(combined_table_name = "SBS96",
                      combine_tables = c("SBS96", "DBS78"))
    session$setInputs(Combine = 1)
    expect_false(session$isClosed())
  })
  expect_length(alerts(), 1)
  expect_false("Table created." %in% notes)
})

test_that("a successful combine says the table was created (#279)", {
  notes <- character()
  local_mocked_bindings(
    showNotification = function(ui, ...) {
      notes <<- c(notes, as.character(ui))
      invisible(NULL)
    },
    .package = "shiny"
  )
  env <- shiny_server_env()
  shiny::testServer(env$server, {
    vals$musica <- dbs_musica
    session$setInputs(combined_table_name = "comb",
                      combine_tables = c("SBS96", "DBS78"))
    session$setInputs(Combine = 1)
    expect_true("comb" %in% names(tables(vals$musica)))
  })
  expect_true("Table created." %in% notes)
})

test_that("tab-navigation alerts are errors with well-formed text (#280)", {
  alerts <- record_shinyalerts()
  env <- shiny_server_env()
  shiny::testServer(env$server, {
    # Nothing uploaded
    for (tab in c("musica", "annotations", "download", "tables", "discover",
                  "visualization")) {
      session$setInputs(menu = tab)
    }
    # Variants uploaded, but no musica object created
    vals$var <- variants(musica_sbs96_tiny)
    for (tab in c("tables", "predict", "compare")) {
      session$setInputs(menu = tab)
    }
    # musica object created, but no count tables
    musica_no_tables <- musica_sbs96_tiny
    tables(musica_no_tables) <- list()
    vals$musica <- musica_no_tables
    for (tab in c("discover", "heatmap")) {
      session$setInputs(menu = tab)
    }
    expect_false(session$isClosed())
  })
  shown <- alerts()
  expect_length(shown, 11)
  for (alert in shown) {
    expect_identical(alert$type, "error")
    expect_no_match(alert$text, "muscia")
    # Each sentence and clause is followed by a space
    expect_no_match(alert$text, "[.,]\\S")
    expect_no_match(alert$text, "error$")
    # Quotes come in pairs
    expect_true(lengths(regmatches(alert$text,
                                   gregexpr("\"", alert$text))) %% 2 == 0)
  }
})

# Sets the Discover inputs for a 2-signature lda run with model ID 'model'
set_discover_inputs <- function(session, model) {
  session$setInputs(discover_result_name = "result",
                    discover_model_name = model, Method = "lda",
                    number_of_signatures = "2", n_start = "1",
                    select_discover_table = "SBS96")
}

# Sets the Predict inputs for an lda prediction with model ID 'model', using
# the first two signatures of 'sigs'
set_predict_inputs <- function(session, model, sigs) {
  session$setInputs(predict_result_name = "result",
                    predict_model_name = model, predict_table = "SBS96",
                    predict_algorithm = "lda",
                    pred_sigs = colnames(signatures(sigs))[1:2])
}

test_that("discovery with a model ID already used asks for another (#282)", {
  env <- shiny_server_env()
  shiny::testServer(env$server, {
    vals$musica <- discover_signatures(musica_sbs96_tiny, "SBS96", 2,
                                       nstart = 1, model_id = "m1",
                                       make_copy = TRUE)
    vals$res_names <- "result/SBS96/m1"
    set_discover_inputs(session, "m1")
    session$setInputs(discover_signatures = 1)
    expect_false(session$isClosed())
    expect_error(output$discover_warning, "already exists")
    expect_identical(names(get_modality(vals$musica, "result", "SBS96")),
                     "m1")
    expect_identical(vals$res_names, "result/SBS96/m1")
  })
})

test_that("prediction with a model ID already used asks for another (#282)", {
  env <- shiny_server_env()
  shiny::testServer(env$server, {
    vals$musica <- predict_exposure(musica_sbs96_tiny, "SBS96",
                                    cosmic_v2_sigs, algorithm = "lda",
                                    model_id = "p1", make_copy = TRUE)
    vals$res_names <- "result/SBS96/p1"
    vals$p_res <- cosmic_v2_sigs
    set_predict_inputs(session, "p1", cosmic_v2_sigs)
    session$setInputs(predict_sigs = 1)
    expect_false(session$isClosed())
    expect_error(output$predict_warning, "already exists")
    expect_identical(names(get_modality(vals$musica, "result", "SBS96")),
                     "p1")
    expect_identical(vals$res_names, "result/SBS96/p1")
  })
})

test_that("a failed prediction shows the error and stores nothing (#283)", {
  notes <- record_notifications()
  alerts <- record_shinyalerts()
  env <- shiny_server_env()
  shiny::testServer(env$server, {
    vals$musica <- musica_sbs96_tiny
    # DBS signatures don't fit the SBS96 table
    vals$p_res <- cosmic_v3_dbs_sigs
    set_predict_inputs(session, "p1", cosmic_v3_dbs_sigs)
    session$setInputs(predict_sigs = 1)
    expect_false(session$isClosed())
    expect_null(vals$res_names)
    expect_length(result_list(vals$musica), 0)
  })
  expect_length(alerts(), 1)
  expect_match(alerts()[[1]]$text, "motifs of 'signature_res' don't match")
  expect_length(notes(), 0)
})

test_that("a successful discovery is recorded and announced", {
  notes <- record_notifications()
  env <- shiny_server_env()
  shiny::testServer(env$server, {
    vals$musica <- musica_sbs96_tiny
    set_discover_inputs(session, "m1")
    session$setInputs(discover_signatures = 1)
    expect_identical(vals$res_names, "result/SBS96/m1")
    expect_identical(vals$res_names_full$result$SBS96, "m1")
    expect_identical(names(get_modality(vals$musica, "result", "SBS96")),
                     "m1")
  })
  expect_match(notes(), "Discovery, m1, completed")
})

test_that("the model ID check uses the current musica object", {
  notes <- record_notifications()
  env <- shiny_server_env()
  shiny::testServer(env$server, {
    # IDs left from an earlier object, which the current one doesn't have
    vals$res_names <- "result/SBS96/m1"
    vals$musica <- musica_sbs96_tiny
    set_discover_inputs(session, "m1")
    session$setInputs(discover_signatures = 1)
    expect_false(session$isClosed())
    expect_identical(names(get_modality(vals$musica, "result", "SBS96")),
                     "m1")
  })
  expect_match(notes(), "Discovery, m1, completed")

  alerts <- record_shinyalerts()
  shiny::testServer(env$server, {
    # A model the object has, though the app's list doesn't name it
    vals$musica <- predict_exposure(musica_sbs96_tiny, "SBS96",
                                    cosmic_v2_sigs, algorithm = "lda",
                                    model_id = "p1", make_copy = TRUE)
    vals$p_res <- cosmic_v2_sigs
    set_predict_inputs(session, "p1", cosmic_v2_sigs)
    session$setInputs(predict_sigs = 1)
    expect_false(session$isClosed())
    expect_error(output$predict_warning, "already exists")
  })
  expect_length(alerts(), 0)
})

test_that("uploaded annotations are matched to samples by name (#211)", {
  notes <- record_notifications()
  alerts <- record_shinyalerts()
  annot <- read.table(system.file("extdata", "sample_annotations.txt",
                                  package = "musicatk"),
                      sep = "\t", header = TRUE)
  env <- shiny_server_env()
  shiny::testServer(env$server, {
    vals$musica <- musica_sbs96
    vals$annotations <- annot
    session$setInputs(annot_sample_column = "Sample_Names")
    session$setInputs(add_annotation = 1)
    expect_false(session$isClosed())
    samples <- sample_names(musica_sbs96)
    expect_identical(sample_names(vals$musica), samples)
    expected <- annot$Tumor_Subtypes[match(samples, annot$Sample_Names)]
    expect_identical(samp_annot(vals$musica)$Tumor_Subtypes, expected)
  })
  expect_length(alerts(), 0)
  expect_identical(notes(), "Annotations have been added")
})

test_that("uploaded annotations keep number-like sample IDs (#287)", {
  notes <- record_notifications()
  alerts <- record_shinyalerts()
  counts <- get_count_table(tables(musica_sbs96)$SBS96)[, 1:3]
  colnames(counts) <- c("001", "002", "100000")
  musica <- create_musica_from_counts(counts, "SBS96")
  annot_file <- withr::local_tempfile(fileext = ".txt")
  # Spaces after the commas, which number-like IDs read as numbers lost
  writeLines(c("group, id, score", "A, 100000, 3", "B, 001, 1.5",
               "C, 002, 2"), annot_file)
  env <- shiny_server_env()
  shiny::testServer(env$server, {
    vals$musica <- musica
    session$setInputs(annotation_header = TRUE, annotation_delimiter = ",",
                      annotations_file = list(name = "annot.txt",
                                              datapath = annot_file))
    output$annotations
    session$setInputs(annot_sample_column = "id")
    session$setInputs(add_annotation = 1)
    expect_false(session$isClosed())
    expect_identical(samp_annot(vals$musica)$group, c("B", "C", "A"))
    expect_identical(samp_annot(vals$musica)$score, c(1.5, 2, 3))
  })
  expect_length(alerts(), 0)
  expect_identical(notes(), "Annotations have been added")
})

test_that("annotation upload shows missing samples in a notification", {
  notes <- record_notifications()
  alerts <- record_shinyalerts()
  samples <- sample_names(musica_sbs96)
  env <- shiny_server_env()
  shiny::testServer(env$server, {
    vals$musica <- musica_sbs96
    vals$annotations <- data.frame(id = samples[-1], group = "a")
    session$setInputs(annot_sample_column = "id")
    session$setInputs(add_annotation = 1)
    expect_false(session$isClosed())
    expect_identical(samp_annot(vals$musica)$group,
                     c(NA, rep("a", length(samples) - 1)))
  })
  expect_length(alerts(), 0)
  expect_length(notes(), 2)
  expect_match(notes()[1], "1 sample has no row")
  expect_identical(notes()[2], "Annotations have been added")
})

test_that("unsupported strand genomes are rejected before overwriting (#227)", {
  for (choice in c("SBS192 - Transcript_Strand",
                   "SBS192 - Replication_Strand")) {
    modals <- record_modals()
    alerts <- record_shinyalerts()
    musica_strand <- musica_sbs96
    # Stands in for an existing SBS192 table, so the overwrite prompt applies
    tables(musica_strand)[["SBS192_Trans"]] <- tables(musica_strand)$SBS96
    tables(musica_strand)[["SBS192_Rep"]] <- tables(musica_strand)$SBS96
    env <- shiny_server_env()
    shiny::testServer(env$server, {
      vals$musica <- musica_strand
      session$setInputs(select_table = choice, table_genome_list = "mm10")
      session$setInputs(add_table = 1)
      expect_false(session$isClosed())
      expect_identical(vals$musica, musica_strand)
    })
    expect_identical(modals(), 0)
    expect_length(alerts(), 1)
    expect_match(alerts()[[1]]$text, "genomes: hg19, hg38\\.$")
  }
})

test_that("an unsupported strand genome is rejected for a new table (#223)", {
  alerts <- record_shinyalerts()
  env <- shiny_server_env()
  shiny::testServer(env$server, {
    vals$musica <- musica_sbs96
    session$setInputs(select_table = "SBS192 - Transcript_Strand",
                      table_genome_list = "mm9")
    session$setInputs(add_table = 1)
    expect_false(session$isClosed())
    expect_identical(vals$musica, musica_sbs96)
  })
  expect_length(alerts(), 1)
  expect_match(alerts()[[1]]$text, "genomes: hg19, hg38\\.$")
})

test_that("a supported strand genome still builds the table", {
  notes <- record_notifications()
  alerts <- record_shinyalerts()
  env <- shiny_server_env()
  shiny::testServer(env$server, {
    vals$musica <- musica_sbs96
    session$setInputs(select_table = "SBS192 - Replication_Strand",
                      table_genome_list = "hg38")
    session$setInputs(add_table = 1)
    expect_false(session$isClosed())
    expect_true("SBS192_Rep" %in% names(tables(vals$musica)))
  })
  expect_length(alerts(), 0)
  expect_true("Table created." %in% notes())
})

test_that("warnings from building a table are shown as notifications (#223)", {
  local_mocked_bindings(
    build_standard_table = function(...) {
      warning("2 of 9 variants have motifs not in the SBS96 schema")
    },
    .package = "musicatk"
  )
  notes <- record_notifications()
  alerts <- record_shinyalerts()
  env <- shiny_server_env()
  shiny::testServer(env$server, {
    vals$musica <- musica_sbs96
    session$setInputs(select_table = "DBS", table_genome_list = "hg38")
    session$setInputs(add_table = 1)
    expect_false(session$isClosed())
  })
  expect_length(alerts(), 0)
  expect_identical(
    notes(),
    c("2 of 9 variants have motifs not in the SBS96 schema", "Table created.")
  )
})

test_that("Create Table without a genome shows an alert", {
  alerts <- record_shinyalerts()
  env <- shiny_server_env()
  shiny::testServer(env$server, {
    vals$musica <- musica_sbs96
    session$setInputs(select_table = "SBS96")
    session$setInputs(add_table = 1)
    expect_false(session$isClosed())
  })
  expect_length(alerts(), 1)
  expect_match(alerts()[[1]]$text, "genomes: hg19, hg38, mm9, mm10\\.$")
})

test_that("a confirmed overwrite doesn't also show a warning (#223)", {
  notes <- record_notifications()
  alerts <- record_shinyalerts()
  env <- shiny_server_env()
  shiny::testServer(env$server, {
    vals$musica <- musica_sbs96
    session$setInputs(select_table = "SBS96", table_genome_list = "hg38")
    session$setInputs(add_table = 1)
    session$setInputs(confirmOverwrite = 1)
    expect_false(session$isClosed())
  })
  expect_length(alerts(), 0)
  expect_identical(notes(), "Table created.")
})

test_that("Create Table asks before replacing a DBS or Indel table (#291)", {
  musica_existing <- dbs_musica
  # Stands in for an existing IND83 table, so the overwrite prompt applies
  tables(musica_existing)[["IND83"]] <- tables(musica_existing)$SBS96
  for (choice in c("DBS", "Indel")) {
    modals <- record_modals()
    notes <- record_notifications()
    env <- shiny_server_env()
    shiny::testServer(env$server, {
      vals$musica <- musica_existing
      session$setInputs(select_table = choice, table_genome_list = "hg38")
      session$setInputs(add_table = 1)
      expect_false(session$isClosed())
      expect_identical(vals$musica, musica_existing)
    })
    expect_identical(modals(), 1)
    expect_length(notes(), 0)
  }
})

test_that("the import genome list offers only selectable builds (#292)", {
  env <- shiny_server_env()
  shiny::testServer(env$server, {
    html <- as.character(output$genome_list$html)
    values <- regmatches(html, gregexpr("value=\"[^\"]+\"", html))[[1]]
    expect_setequal(gsub("value=|\"", "", values), supported_genomes())
    expect_match(html, "value=\"hg38\" selected")
  })
})

test_that("a failed musica object creation shows an alert (#292)", {
  alerts <- record_shinyalerts()
  spinners <- character()
  local_mocked_bindings(
    show_spinner = function(...) spinners <<- c(spinners, "show"),
    hide_spinner = function(...) spinners <<- c(spinners, "hide"),
    .package = "shinybusy"
  )
  env <- shiny_server_env()
  shiny::testServer(env$server, {
    vals$var <- variants(musica_sbs96_tiny)
    # select_genome() doesn't load hg18
    session$setInputs(GenomeSelect = "hg18")
    session$setInputs(get_musica_object = 1)
    expect_false(session$isClosed())
    expect_null(vals$musica)
    expect_null(vals$genome)
  })
  expect_length(alerts(), 1)
  expect_match(alerts()[[1]]$text, "not currently selectable")
  expect_identical(spinners, c("show", "hide"))
})

test_that("warnings from creating a musica object are notifications (#292)", {
  local_mocked_bindings(
    create_musica_from_variants = function(...) {
      warning("Some variants were dropped")
      musica_sbs96_tiny
    },
    .package = "musicatk"
  )
  notes <- record_notifications()
  alerts <- record_shinyalerts()
  env <- shiny_server_env()
  shiny::testServer(env$server, {
    vals$var <- variants(musica_sbs96_tiny)
    session$setInputs(GenomeSelect = "hg38")
    session$setInputs(get_musica_object = 1)
    expect_false(session$isClosed())
    expect_identical(vals$musica, musica_sbs96_tiny)
    expect_identical(vals$genome, "hg38")
  })
  expect_length(alerts(), 0)
  expect_identical(notes(), c("Some variants were dropped",
                              "Musica Object successfully created! "))
})

test_that("Build Tables says when the genome doesn't fit the table (#293)", {
  alerts <- record_shinyalerts()
  env <- shiny_server_env()
  shiny::testServer(env$server, {
    vals$musica <- musica_sbs96
    session$setInputs(select_table = "SBS192 - Transcript_Strand",
                      table_genome_list = "mm10")
    hint <- output$table_genome_warning
    expect_identical(hint, paste0("SBS192 - Transcript_Strand needs one of ",
                                  "these reference genomes: hg19, hg38."))
    # Create Table gives the same message
    session$setInputs(add_table = 1)
    expect_identical(alerts()[[1]]$text, hint)
    session$setInputs(table_genome_list = "hg38")
    expect_identical(output$table_genome_warning, "")
    session$setInputs(select_table = "SBS96", table_genome_list = "mm10")
    expect_identical(output$table_genome_warning, "")
  })
})

# The value of the selected option in a rendered selectInput()
selected_option <- function(ui) {
  html <- as.character(ui$html)
  sub("value=\"([^\"]+)\" selected", "\\1",
      regmatches(html, regexpr("value=\"[^\"]+\" selected", html)))
}

test_that("the Build Tables genome list offers the selectable builds (#295)", {
  env <- shiny_server_env()
  shiny::testServer(env$server, {
    html <- as.character(output$table_genome_ui$html)
    values <- regmatches(html, gregexpr("value=\"[^\"]+\"", html))[[1]]
    expect_identical(gsub("value=|\"", "", values), supported_genomes())
    # With no import genome, hg38 is selected
    expect_identical(selected_option(output$table_genome_ui), "hg38")
  })
})

# Replaces create_musica_from_variants() for the calling test with one that
# returns musica_sbs96_tiny on the build of 'genome', as the real function
# records it
mock_create_musica <- function(env = parent.frame()) {
  local_mocked_bindings(
    create_musica_from_variants = function(x, genome, ...) {
      m <- musica_sbs96_tiny
      genome_build(m) <- S4Vectors::metadata(genome)$genome
      m
    },
    .package = "musicatk",
    .env = env
  )
}

test_that("Build Tables selects the genome of the created object (#295)", {
  mock_create_musica()
  record_notifications()
  env <- shiny_server_env()
  shiny::testServer(env$server, {
    vals$var <- variants(musica_sbs96_tiny)
    expect_identical(selected_option(output$table_genome_ui), "hg38")
    session$setInputs(GenomeSelect = "mm10")
    session$setInputs(get_musica_object = 1)
    expect_identical(selected_option(output$table_genome_ui), "mm10")
  })
})

test_that("re-creating an object with the same genome resets the list (#295)", {
  mock_create_musica()
  record_notifications()
  # The rendered HTML is the same each time, so renders are counted: a
  # choice made on the client is only replaced by rendering the list again
  renders <- 0
  select_input <- shiny::selectInput
  local_mocked_bindings(
    selectInput = function(...) {
      if (identical(list(...)[[1]], "table_genome_list")) {
        renders <<- renders + 1
      }
      select_input(...)
    },
    .package = "shiny"
  )
  env <- shiny_server_env()
  shiny::testServer(env$server, {
    vals$var <- variants(musica_sbs96_tiny)
    session$setInputs(GenomeSelect = "mm10")
    session$setInputs(get_musica_object = 1)
    output$table_genome_ui
    before <- renders
    # The user picks another genome, then creates the object again
    session$setInputs(table_genome_list = "hg19")
    session$setInputs(get_musica_object = 2)
    expect_identical(selected_option(output$table_genome_ui), "mm10")
    expect_gt(renders, before)
  })
})

test_that("an uploaded musica object resets the import genome (#295)", {
  mock_create_musica()
  record_notifications()
  # Saved by a version that didn't record the build (#225)
  old <- musica_sbs96_tiny
  attr(old, "genome_build") <- NULL
  path <- withr::local_tempfile(fileext = ".rds")
  # Bioconductor's saveRDS() stops on an object without the slot
  base::saveRDS(old, path)
  env <- shiny_server_env()
  shiny::testServer(env$server, {
    # An object created earlier with mm10
    vals$var <- variants(musica_sbs96_tiny)
    session$setInputs(GenomeSelect = "mm10")
    session$setInputs(get_musica_object = 1)
    expect_identical(selected_option(output$table_genome_ui), "mm10")
    session$setInputs(musica_file = list(name = "object.rds",
                                         datapath = path))
    session$setInputs(upload_musica = 1)
    # Uploads are updated, so the object is valid
    expect_identical(vals$musica, updateObject(old))
    expect_true(methods::validObject(vals$musica))
    # The uploaded object's build isn't known
    expect_null(vals$genome)
    expect_identical(selected_option(output$table_genome_ui), "hg38")
  })
})

test_that("Build Tables selects the build of an uploaded object (#225)", {
  hg19 <- musica_sbs96_tiny
  genome_build(hg19) <- "hg19"
  path <- withr::local_tempfile(fileext = ".rds")
  saveRDS(hg19, path)
  env <- shiny_server_env()
  shiny::testServer(env$server, {
    session$setInputs(musica_file = list(name = "object.rds",
                                         datapath = path))
    session$setInputs(upload_musica = 1)
    expect_identical(vals$genome, "hg19")
    expect_identical(selected_option(output$table_genome_ui), "hg19")
  })
})

test_that("importing the example data sets its build (#225)", {
  record_notifications()
  hg19 <- musica_sbs96_tiny
  genome_build(hg19) <- "hg19"
  path <- withr::local_tempfile(fileext = ".rds")
  saveRDS(hg19, path)
  env <- shiny_server_env()
  shiny::testServer(env$server, {
    session$setInputs(musica_file = list(name = "object.rds",
                                         datapath = path))
    session$setInputs(upload_musica = 1)
    expect_identical(selected_option(output$table_genome_ui), "hg19")
    session$setInputs(example = 1)
    expect_identical(vals$genome, "hg38")
    expect_identical(selected_option(output$table_genome_ui), "hg38")
  })
})

test_that("an uploaded .rda object without a build is updated (#225)", {
  old <- musica_sbs96_tiny
  attr(old, "genome_build") <- NULL
  path <- withr::local_tempfile(fileext = ".rda")
  save(old, file = path)
  env <- shiny_server_env()
  shiny::testServer(env$server, {
    session$setInputs(musica_file = list(name = "object.rda",
                                         datapath = path))
    session$setInputs(upload_musica = 1)
    expect_true(methods::.hasSlot(vals$musica, "genome_build"))
    expect_true(methods::validObject(vals$musica))
    expect_null(vals$genome)
  })
})

test_that("Build Tables says when the recorded build can't be used (#225)", {
  hs1 <- musica_sbs96_tiny
  genome_build(hs1) <- "hs1"
  path <- withr::local_tempfile(fileext = ".rds")
  saveRDS(hs1, path)
  env <- shiny_server_env()
  shiny::testServer(env$server, {
    session$setInputs(musica_file = list(name = "object.rds",
                                         datapath = path))
    session$setInputs(upload_musica = 1)
    expect_identical(selected_option(output$table_genome_ui), "hg38")
    session$setInputs(select_table = "SBS96", table_genome_list = "hg38")
    expect_identical(output$table_genome_warning,
                     paste0("The samples of this musica object are on hs1, ",
                            "which the app can't build tables for."))
  })
})

test_that("Build Tables says when the genome isn't the recorded one (#225)", {
  alerts <- record_shinyalerts()
  modals <- record_modals()
  path <- withr::local_tempfile(fileext = ".rds")
  saveRDS(musica_sbs96_tiny, path)
  env <- shiny_server_env()
  shiny::testServer(env$server, {
    session$setInputs(musica_file = list(name = "object.rds",
                                         datapath = path))
    session$setInputs(upload_musica = 1)
    session$setInputs(select_table = "SBS96", table_genome_list = "hg19")
    hint <- output$table_genome_warning
    expect_identical(hint, paste0("The samples of this musica object are ",
                                  "on hg38. Choose hg38 as the reference ",
                                  "genome."))
    # Create Table gives the same message, before asking to overwrite the
    # SBS96 table
    session$setInputs(add_table = 1)
    expect_identical(alerts()[[1]]$text, hint)
    session$setInputs(table_genome_list = "hg38")
    expect_identical(output$table_genome_warning, "")
  })
  expect_identical(modals(), 0)
})

test_that("creating a musica object before importing shows an error", {
  alerts <- record_shinyalerts()
  env <- shiny_server_env()
  shiny::testServer(env$server, {
    session$setInputs(GenomeSelect = "hg38")
    session$setInputs(get_musica_object = 1)
    expect_false(session$isClosed())
    expect_null(vals$musica)
  })
  expect_length(alerts(), 1)
  expect_identical(alerts()[[1]]$title, "Error")
  expect_identical(alerts()[[1]]$type, "error")
  expect_identical(alerts()[[1]]$text,
                   "Please import files first in the Import section.")
})

# Samples on several builds (#301, #304) ----

# The value selected in the select input 'id' of a rendered UI
selected_in <- function(ui, id) {
  html <- as.character(ui$html)
  select <- regmatches(html, regexpr(
    paste0("<select id=\"", id, "\"[^>]*>.*?</select>"), html
  ))
  sub("value=\"([^\"]+)\" selected", "\\1",
      regmatches(select, regexpr("value=\"[^\"]+\" selected", select)))
}

# Uploads musica_sbs96_tiny with its two samples on 'builds'
upload_with_builds <- function(session, builds) {
  m <- musica_sbs96_tiny
  genome_build(m) <- builds
  path <- withr::local_tempfile(fileext = ".rds", .local_envir = parent.frame())
  saveRDS(m, path)
  session$setInputs(musica_file = list(name = "object.rds", datapath = path))
  session$setInputs(upload_musica = 1)
}

test_that("Compare selects the recorded builds for several builds (#304)", {
  env <- shiny_server_env()
  shiny::testServer(env$server, {
    upload_with_builds(session, c("hg19", "hg38"))
    session$setInputs(cosmic_button = "cosmic")
    ui <- output$compare_result_b_cosmic
    expect_identical(selected_in(ui, "compare_genome_build"), "recorded")
    expect_match(as.character(ui$html), "Recorded builds (hg19, hg38)",
                 fixed = TRUE)
  })
  # One build: that build, with no recorded choice
  env <- shiny_server_env()
  shiny::testServer(env$server, {
    upload_with_builds(session, "hg19")
    session$setInputs(cosmic_button = "cosmic")
    ui <- output$compare_result_b_cosmic
    expect_identical(selected_in(ui, "compare_genome_build"), "hg19")
    expect_no_match(as.character(ui$html), "Recorded builds")
  })
})

test_that("Compare passes the recorded builds as NULL and shows notes (#304)", {
  given <- list()
  local_mocked_bindings(
    compare_cosmic_v3 = function(..., genome_build) {
      given[["genome_build"]] <<- list(genome_build)
      message("Compared to the catalogue for hg19")
      warning("The samples are recorded as hg38")
      result <- data.frame(a = 1, b = 1, c = 1, d = "x", e = "y")
      attr(result, "cosmic_catalogue") <- "cosmic_v3.4_sbs_genome_GRCh37"
      result
    },
    .package = "musicatk"
  )
  notes <- record_notifications()
  alerts <- record_shinyalerts()
  env <- shiny_server_env()
  shiny::testServer(env$server, {
    upload_with_builds(session, c("hg19", "hg38"))
    session$setInputs(select_result_a = "result", select_model_a = "model",
                      select_modality_a = "SBS96", Threshold = ".9",
                      compare_metric = "cosine", cosmic_button = "cosmic",
                      select_result_b_cosmic = "cosmic_v3",
                      compare_genome_build = "recorded",
                      compare_cosmic_version = "latest")
    session$setInputs(compare_results = 1)
    expect_false(session$isClosed())
    expect_false(is.null(vals$comparison))
  })
  expect_identical(given$genome_build, list(NULL))
  expect_length(alerts(), 0)
  expect_true("Compared to the catalogue for hg19" %in% notes())
  expect_true("The samples are recorded as hg38" %in% notes())
})

test_that("Build Tables builds tables for several builds (#301)", {
  notes <- record_notifications()
  alerts <- record_shinyalerts()
  env <- shiny_server_env()
  shiny::testServer(env$server, {
    upload_with_builds(session, c("hg19", "hg38"))
    expect_identical(selected_option(output$table_genome_ui), "recorded")
    session$setInputs(select_table = "SBS192 - Transcript_Strand",
                      table_genome_list = "recorded")
    expect_identical(
      output$table_genome_warning,
      "Each sample uses the reference genome of its recorded build."
    )
    session$setInputs(add_table = 1)
    expect_false(session$isClosed())
    expect_true("SBS192_Trans" %in% names(tables(vals$musica)))
    # One genome for samples on several builds says to choose the
    # recorded builds, before Create Table
    session$setInputs(table_genome_list = "hg38")
    hint <- paste0("The samples of this musica object are on several ",
                   "builds (hg19, hg38). Choose Recorded builds, so each ",
                   "sample uses its own.")
    expect_identical(output$table_genome_warning, hint)
    session$setInputs(add_table = 2)
    expect_identical(alerts()[[1]]$text, hint)
    expect_false(all(is.na(variants(vals$musica)$Transcript_Strand)))
  })
  expect_length(alerts(), 1)
  expect_true("Table created." %in% notes())
})
