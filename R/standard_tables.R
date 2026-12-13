#' Uses a genome object to find context and generate standard SBS96 tables
#'
#' @param musica A \code{\linkS4class{musica}} object.
#' @param g A \link[BSgenome:BSgenome-class]{BSgenome} object indicating
#' which genome reference the variants and their coordinates were derived
#' from, or \code{NULL} for the genome of each sample's recorded build (see
#' \code{\link{build_standard_table}}).
#' @param overwrite Overwrite existing count table
#' @return Returns the created SBS96 count table object
#' @keywords internal
create_sbs96_table <- function(musica, g, overwrite = FALSE) {
  dat <- subset_variant_by_type(variants(musica), type = "SBS")
  ref <- as.character(dat$ref)
  alt <- as.character(dat$alt)
  mut_type <- paste(ref, ">", alt, sep = "")

  # Mutation Context, from the genome of each sample's build
  groups <- .genome_groups(musica, dat, g)
  context <- .group_seq(groups, dat$start - 1, dat$end + 1)

  final_mut_type <- rep(NA, length(ref))
  final_mut_context <- rep(NA, length(ref))

  # Get mutation context info for those on "+" strand
  forward_change <- c("C>A", "C>G", "C>T", "T>A", "T>C", "T>G")
  ind <- mut_type %in% forward_change
  final_mut_type[ind] <- paste(as.character(ref[ind]), ">",
    as.character(alt[ind]),
    sep = ""
  )
  final_mut_context[ind] <- context[ind]

  # Get mutation context info for those on "-" strand
  rev_change <- c("A>G", "A>T", "A>C", "G>T", "G>C", "G>A")
  ind <- mut_type %in% rev_change

  # Reverse complement the context so only 6 mutation categories instead of 12
  rev_context <- as.character(Biostrings::reverseComplement(
    Biostrings::DNAStringSet(context[ind])
  ))
  rev_refbase <- as.character(Biostrings::reverseComplement(
    Biostrings::DNAStringSet(ref[ind])
  ))
  rev_altbase <- as.character(Biostrings::reverseComplement(
    Biostrings::DNAStringSet(alt[ind])
  ))

  final_mut_type[ind] <- paste0(rev_refbase, ">", rev_altbase)
  final_mut_context[ind] <- rev_context
  final_motif <- paste0(final_mut_type, "_", final_mut_context)

  ###### Now we separate into samples
  ## Define all mutation types for 96 substitution scheme
  b1 <- rep(rep(c("A", "C", "G", "T"), each = 4), 6)
  b2 <- rep(c("C", "T"), each = 48)
  b3 <- rep(c("A", "C", "G", "T"), 24)
  mut_trinuc <- apply(cbind(b1, b2, b3), 1, paste, collapse = "")
  mut <- rep(forward_change, each = 16)
  annotation <- data.frame(
    "motif" = paste0(mut, "_", mut_trinuc),
    "mutation" = mut,
    "context" = mut_trinuc
  )
  rownames(annotation) <- annotation$motif


  mut_id <- apply(cbind(mut, mut_trinuc), 1, paste,
    collapse = "_"
  )
  .warn_unmatched_motifs(final_motif, annotation$motif, "SBS96")
  mutation <- factor(final_motif, levels = annotation$motif)

  sample <- .as_sample_factor(musica, dat$sample)
  mut_table <- as.matrix(as.data.frame.matrix(xtabs(~ mutation + sample)))
  # xtabs adds sample as dimname[2] so we remove it
  dimnames(mut_table) <- list(rownames(mut_table), colnames(mut_table))

  # Use COSMIC color scheme
  color_mapping <- c(
    "C>A" = "#5ABCEBFF",
    "C>G" = "#050708FF",
    "C>T" = "#D33C32FF",
    "T>A" = "#CBCACBFF",
    "T>C" = "#ABCD72FF",
    "T>G" = "#E7C9C6FF"
  )

  # Need to think about this more carefully - what happens if indel are zero but
  #  not SNV and the user wants to combine them?
  #  zero_samps <- which(colSums(mut_table) == 0)
  #  if (length(zero_samps) > 0) {
  #    warning(paste0("Dropping the following zero count samples: ",
  #                   paste(names(zero_samps), collapse = ", ")))
  #    mut_table <- mut_table[, -zero_samps, drop = FALSE]
  #  }
  tab <- .create_count_table(
    musica = musica, name = "SBS96",
    count_table = mut_table,
    annotation = annotation,
    features = data.frame(mutation = final_motif),
    type = as.character(dat$Variant_Type),
    color_variable = "mutation",
    color_mapping = color_mapping,
    description = paste0(
      "Single Base Substitution table with",
      " one base upstream and downstream"
    ), return_table = TRUE,
    overwrite = overwrite
  )
  return(tab)
}

# Checks strand_type and returns the SBS192 table name built from it
.sbs192_table_name <- function(strand_type) {
  table_names <- c(Transcript_Strand = "SBS192_Trans",
                   Replication_Strand = "SBS192_Rep")
  if (is.null(strand_type)) {
    stop(
      "SBS192 needs a 'strand_type': Transcript_Strand or ",
      "Replication_Strand."
    )
  }
  if (length(strand_type) != 1 || !strand_type %in% names(table_names)) {
    bad <- paste(strand_type, collapse = ", ")
    stop(
      "'strand_type' must be Transcript_Strand or Replication_Strand, ",
      "not '", bad, "'."
    )
  }
  return(table_names[[strand_type]])
}

#' Uses a genome object to find context and generate standard SBS192 table
#' using transcript strand
#'
#' @param musica Input samples
#' @param g A \link[BSgenome:BSgenome-class]{BSgenome} object indicating
#' which genome reference the variants and their coordinates were derived
#' from, or \code{NULL} for the genome of each sample's recorded build (see
#' \code{\link{build_standard_table}}).
#' @param strand_type Transcript_Strand or Replication_Strand
#' @param overwrite Overwrite existing count table
#' @return Returns the created SBS192 count table object built using either
#' transcript strand or replication strand
#' @keywords internal
create_sbs192_table <- function(musica, g, strand_type, overwrite = FALSE) {
  table_name <- .sbs192_table_name(strand_type)
  dat <- variants(musica)
  dat <- subset_variant_by_type(dat, "SBS")
  dat <- drop_na_variants(dat, strand_type)
  if (nrow(dat) == 0) {
    stop(
      "No SBS have a ", strand_type, " annotation, so there is nothing ",
      "to count. Check that the annotation used the variants' genome build."
    )
  }

  # The flanking bases, from the genome of each sample's build
  groups <- .genome_groups(musica, dat, g)
  range_start <- dat$start
  range_end <- dat$end
  lflank <- .group_seq(groups, range_start - 1, range_start - 1)
  rflank <- .group_seq(groups, range_end + 1, range_end + 1)
  ref_context <- paste(lflank, dat$ref, rflank, sep = "")

  final_mut_type <- rep(NA, nrow(dat))
  final_mut_context <- rep(NA, nrow(dat))

  ## Get mutation type
  initial_maf_type <- paste(dat$ref, ">", dat$alt,
    sep = ""
  )

  ## Get mutation context info for those on "+" strand
  forward_change <- c("C>A", "C>G", "C>T", "T>A", "T>C", "T>G")
  ind <- dat$Variant_Type == "SBS" & initial_maf_type %in% forward_change

  final_mut_type[ind] <- initial_maf_type[ind]
  final_mut_context[ind] <- ref_context[ind]

  ## Get mutation context info for those on "-" strand
  rev_change <- c("A>G", "A>T", "A>C", "G>T", "G>C", "G>A")
  ind <- dat$Variant_Type == "SBS" & initial_maf_type %in% rev_change

  ## Reverse complement the context so only 6 mutation categories instead of 12
  rev_context <- Biostrings::reverseComplement(Biostrings::DNAStringSet(
    ref_context[ind]
  ))
  rev_refbase <- Biostrings::reverseComplement(Biostrings::DNAStringSet(
    dat$ref[ind]
  ))
  rev_altbase <- Biostrings::reverseComplement(Biostrings::DNAStringSet(
    dat$alt[ind]
  ))

  final_mut_type[ind] <- paste(as.character(rev_refbase), ">",
    as.character(rev_altbase),
    sep = ""
  )
  final_mut_context[ind] <- rev_context

  maf_mut_id <- paste(final_mut_type, final_mut_context, dat[[strand_type]],
    sep = "_"
  )
  tumor_id <- .as_sample_factor(musica, dat$sample)

  ## Define all mutation types for 196 substitution scheme
  b1 <- rep(rep(c("A", "C", "G", "T"), each = 24), 2)
  b2 <- rep(rep(c("C", "T"), each = 12), 8)
  b3 <- rep(c("A", "C", "G", "T"), 48)
  mut_trinuc <- apply(cbind(b1, b2, b3), 1, paste, collapse = "")
  mut_type <- rep(rep(rep(forward_change, each = 4), 4), 2)
  if (strand_type == "Transcript_Strand") {
    mut_strand <- rep(c("T", "U"), each = 96)
  } else if (strand_type == "Replication_Strand") {
    mut_strand <- rep(c("leading", "lagging"), each = 96)
  }
  mut_id <- apply(cbind(mut_type, mut_trinuc, mut_strand), 1, paste,
    collapse = "_"
  )

  .warn_unmatched_motifs(maf_mut_id, mut_id, table_name)
  mutation <- factor(maf_mut_id, levels = mut_id)

  mut_table <- xtabs(~ mutation + tumor_id)

  # Convert to table by dropping xtabs class and call
  attr(mut_table, "call") <- NULL
  attr(mut_table, "class") <- NULL

  annotation <- data.frame(
    motif = mut_id, mutation =
      unlist(lapply(strsplit(mut_id, "_"), "[[", 1)),
    context = paste(
      unlist(lapply(
        strsplit(mut_id, "_"),
        "[[", 2
      )),
      unlist(lapply(
        strsplit(mut_id, "_"),
        "[[", 3
      )),
      sep = "_"
    ),
    row.names = mut_id
  )
  color_mapping <- .gg_color_hue(length(unique(annotation$mutation)))
  names(color_mapping) <- unique(annotation$mutation)
  tab <- .create_count_table(
    musica = musica, name = table_name,
    count_table = mut_table,
    annotation = annotation,
    features = data.frame(mutation = maf_mut_id),
    type = paste(as.character(dat$Variant_Type),
                 ifelse(strand_type ==
                          "Transcript_Strand", "Trans", "Rep"), sep = "_"),
    color_variable = "mutation",
    color_mapping = color_mapping,
    description = paste0(
      "Single Base Substitution ",
      "table with one base ",
      "upstream and downstream and",
      " transcript strand"
    ),
    return_table = TRUE, overwrite = overwrite
  )
  return(tab)
}

#' Creates and adds a table for standard doublet base subsitution (DBS)
#'
#' @param musica A \code{\linkS4class{musica}} object.
#' @param overwrite Overwrite existing count table
#' @return Returns the created DBS table object
#' @keywords internal
create_dbs78_table <- function(musica, overwrite = overwrite, verbose) {
  dbs <- subset_variant_by_type(variants(musica), "DBS")

  ref <- dbs$ref
  alt <- dbs$alt

  # Reverse Complement broad categories to the other strand
  rc_ref <- which(ref %in% c("GT", "GG", "AG", "GA", "CA", "AA"))
  ref[rc_ref] <- rc(ref[rc_ref])
  alt[rc_ref] <- rc(alt[rc_ref])

  # Reverse complement more specific categories to the other strand
  rc_alt <- NULL
  rc_ref_at <- which(ref == "AT")
  rc_alt <- c(rc_alt, rc_ref_at[which(alt[rc_ref_at] %in% c("TG", "GG", "TC"))])

  rc_ref_cg <- which(ref == "CG")
  rc_alt <- c(rc_alt, rc_ref_cg[which(alt[rc_ref_cg] %in% c("AC", "GA", "AA"))])

  rc_ref_gc <- which(ref == "GC")
  rc_alt <- c(rc_alt, rc_ref_gc[which(alt[rc_ref_gc] %in% c("TT", "CT", "TG"))])

  rc_ref_ta <- which(ref == "TA")
  rc_alt <- c(rc_alt, rc_ref_ta[which(alt[rc_ref_ta] %in% c("AG", "CC", "AC"))])

  alt[rc_alt] <- rc(alt[rc_alt])

  full <- paste(ref, ">NN_", alt, sep = "")
  full_motif <- c(
    paste0("AC>NN", "_", c(
      "CA", "CG", "CT", "GA", "GG", "GT",
      "TA", "TG", "TT"
    )),
    paste0("AT>NN", "_", c("CA", "CC", "CG", "GA", "GC", "TA")),
    paste0("CC>NN", "_", c(
      "AA", "AG", "AT", "GA", "GG", "GT", "TA",
      "TG", "TT"
    )),
    paste0("CG>NN", "_", c("AT", "GC", "GT", "TA", "TC", "TT")),
    paste0("CT>NN", "_", c(
      "AA", "AC", "AG", "GA", "GC", "GG", "TA",
      "TC", "TG"
    )),
    paste0("GC>NN", "_", c("AA", "AG", "AT", "CA", "CG", "TA")),
    paste0("TA>NN", "_", c("AT", "CG", "CT", "GC", "GG", "GT")),
    paste0("TC>NN", "_", c(
      "AA", "AG", "AT", "CA", "CG", "CT", "GA",
      "GG", "GT"
    )),
    paste0("TG>NN", "_", c(
      "AA", "AC", "AT", "CA", "CC", "CT", "GA",
      "GC", "GT"
    )),
    paste0("TT>NN", "_", c(
      "AA", "AC", "AG", "CA", "CC", "CG", "GA",
      "GC", "GG"
    ))
  )

  sample_names <- sample_names(musica)
  num_samples <- length(sample_names)
  variant_tables <- vector("list", length = num_samples)
  if (isTRUE(verbose)) {
    pb <- utils::txtProgressBar(
      min = 0, max = num_samples, initial = 0,
      style = 3
    )
    i <- 0
  }
  for (i in seq_len(num_samples)) {
    sample_index <- which(dbs$sample == sample_names[i])
    if (length(sample_index) > 0) {
      variant_tables[[i]] <- table(factor(full[sample_index],
        levels = full_motif
      ))
    } else {
      variant_tables[[i]] <- rep(0, length(full_motif))
    }
    if (isTRUE(verbose)) {
      i <- i + 1
      utils::setTxtProgressBar(pb, i)
    }
  }
  mut_table <- do.call(cbind, variant_tables)
  dimnames(mut_table) <- list(full_motif, sample_names)

  annotation <- data.frame(
    motif = full_motif, mutation =
      unlist(lapply(strsplit(full_motif, "_"), "[[", 1)),
    context = unlist(lapply(
      strsplit(full_motif, "_"),
      "[[", 2
    )),
    row.names = full_motif
  )
  color_mapping <- .gg_color_hue(length(unique(annotation$mutation)))
  names(color_mapping) <- unique(annotation$mutation)
  tab <- .create_count_table(
    musica = musica, name = "DBS78",
    count_table = mut_table,
    annotation = annotation,
    features = data.frame(mutation = full),
    type = as.character(dbs$Variant_Type),
    color_variable = "mutation",
    color_mapping = color_mapping,
    description = paste0(
      "Standard count table for ",
      "double base substitutions",
      "using COSMIC v3 schema"
    ),
    return_table = TRUE, overwrite = overwrite
  )
  return(tab)
}

.gg_color_hue <- function(n) {
  hues <- base::seq(15, 375, length = n + 1)
  return(grDevices::hcl(h = hues, l = 65, c = 100)[seq_len(n)])
}

#' Reverse complement of a string using biostrings
#'
#' @param dna Input DNA string, or a character vector of them. An empty
#' vector gives an empty vector.
#' @return Returns the reverse complement of each input DNA string, without
#' names
#' @examples
#' rc("ATGC")
#' @export
rc <- function(dna) {
  if (!is.character(dna)) {
    stop("Must be character or character vector")
  }
  rev_com <- Biostrings::reverseComplement(Biostrings::DNAStringSet(dna))
  return(as.character(rev_com, use.names = FALSE))
}

#' Builds count tables using various mutation type schemas
#'
#' Generates count tables for different mutation type schemas which can be
#' used as input to the mutational signature discovery or prediction functions.
#' \code{"SBS96"} generates a table for single base substitutions following the
#' standard 96 mutation types derived from the trinucleotide context.
#' \code{"SBS192"} is the 96 mutation type schema with the addition of
#' transcriptional strand or replication strand information added to each base.
#' \code{"DBS"} generates a table for the double base substitution schema
#' used in COSMIC V3. \code{"Indel"} generates a table for insertions and
#' deletions following the schema used in COSMIC V3.
#'
#' @details In the \code{"Indel"} (ID83) table, 1 bp insertions and deletions
#' are named by their pyrimidine base (an A or G indel is counted as T or
#' C) and binned by the number of copies of that base next to the indel,
#' on either side. Longer indels are binned by their length and by the
#' number of whole copies of the inserted or deleted sequence next to them,
#' on either side. A deletion of 2 bp or more with no adjacent copy, but
#' whose first bases match the bases after it or whose last bases match
#' the bases before it, is binned by the length of that microhomology.
#' Deletions are read as spanning \code{start} to the last deleted base,
#' and insertions as following the base at \code{start}, the convention
#' \code{\link{create_musica_from_variants}} uses.
#'
#' An indel in a repeat or a microhomology can be written at several
#' positions that all give the same sequence. Each indel is binned as if
#' it were shifted as far left as it goes (left-aligned), so all of them
#' get the same bin; the variants themselves are not changed.
#' SigProfilerMatrixGenerator bins an indel at the position it is given,
#' so the two give the same bins for indels that are left-aligned, for
#' example with \code{bcftools norm}, but can differ for indels written
#' in the middle of a repeat or a microhomology.
#'
#' @param musica A \code{\linkS4class{musica}} object.
#' @param g A \link[BSgenome:BSgenome-class]{BSgenome} object indicating
#' which genome reference the variants and their coordinates were derived
#' from. \code{NULL} (the default) uses \code{\link{select_genome}} of the
#' build recorded for the samples (see \code{\link{genome_build}}); samples
#' recorded on several builds each use the genome of their own build. A
#' BSgenome on another build than the recorded one gives an error, and so
#' does any BSgenome for samples on several builds. Chromosome names that
#' aren't in the genome, such as NCBI-style \code{"1"} against UCSC's
#' \code{"chr1"}, are mapped to its naming style, with a message. Not used
#' for DBS78 tables.
#' @param modality Modality of table to build. One of \code{"SBS96"},
#' \code{"SBS192"}, \code{"DBS"}, or \code{"Indel"}.
#' @param strand_type Strand type to use in SBS192 schema. One of
#' \code{"Transcript_Strand"} or \code{"Replication_Strand"}. Required for,
#' and only used by, \code{modality = "SBS192"}. The table is named
#' \code{"SBS192_Trans"} or \code{"SBS192_Rep"}.
#' @param overwrite If \code{TRUE}, any existing count table with the same
#' name will be overwritten. If \code{FALSE}, then an error will be thrown
#' if a table with the same name exists within the \code{musica} object.
#' @param verbose Show progress bar for processed samples
#' @param table_name Use modality instead
#' @return No object will be returned. The count tables will be automatically
#' added to the \code{musica} object, named \code{"SBS96"},
#' \code{"SBS192_Trans"}, \code{"SBS192_Rep"}, \code{"DBS78"} or
#' \code{"IND83"} depending on \code{modality} and \code{strand_type}.
#' @examples
#' g <- select_genome("hg38")
#'
#' data(musica)
#' build_standard_table(musica, g, "SBS96", overwrite = TRUE)
#'
#' data(musica)
#' annotate_transcript_strand(musica, "hg38")
#' build_standard_table(musica, g, "SBS192", "Transcript_Strand")
#'
#' data(musica)
#' annotate_replication_strand(musica, "hg38")
#' build_standard_table(musica, g, "SBS192", "Replication_Strand")
#'
#' data(dbs_musica)
#' build_standard_table(dbs_musica, g, "DBS", overwrite = TRUE)
#'
#' data(indel_musica)
#' build_standard_table(indel_musica, g, modality = "INDEL")
#'
#' # The genome of the build recorded for the samples
#' data(musica)
#' build_standard_table(musica, modality = "SBS96", overwrite = TRUE)
#' @export
build_standard_table <- function(musica, g = NULL, modality,
                                 strand_type = NULL, overwrite = FALSE,
                                 verbose = FALSE, table_name = NULL) {
  .check_genome_arg(g, paste(
    "modality is the third argument: name it, for example",
    "modality = \"SBS96\"."
  ))
  if (!is.null(table_name)) {
    warning("table_name argument deprecated. Use modality instead.")
    modality <- table_name
  }

  if (modality %in% c("SNV96", "SNV", "96", "SBS", "SBS96")) {
    message("Building count table 'SBS96' from SBS with the SBS96 schema")
    # Check g against the recorded builds before the table name. The
    # builders read the genome of each build for the variants they count.
    .check_genome_groups(musica, g)
    .table_exists_warning(musica, "SBS96", overwrite)
    tab <- create_sbs96_table(musica, g, overwrite)
  } else if (modality %in% c("SBS192", "192")) {
    # The table is named after the strand, for example SBS192_Trans
    name <- .sbs192_table_name(strand_type)
    message(
      "Building count table '", name, "' from SBS and ", strand_type,
      " with the SBS192 schema"
    )
    # Check g first, as for SBS96
    .check_genome_groups(musica, g)
    .table_exists_warning(musica, name, overwrite)
    tab <- create_sbs192_table(musica, g, strand_type, overwrite)
  } else if (modality %in% c("DBS78", "DBS", "doublet")) {
    message("Building count table 'DBS78' from DBS with the DBS78 schema")
    .table_exists_warning(musica, "DBS78", overwrite)
    tab <- create_dbs78_table(musica, overwrite, verbose)
  } else if (modality %in% c(
    "IND83", "INDEL83", "INDEL", "IND", "indel",
    "Indel"
  )) {
    message("Building count table 'IND83' from INDELs with the IND83 schema")
    # Check g first, as for SBS96
    .check_genome_groups(musica, g)
    .table_exists_warning(musica, "IND83", overwrite)
    tab <- create_ind83_table(musica, g, overwrite, verbose)
  } else {
    stop(paste0(
      "There is no standard table named: ", modality,
      " please select from SBS96, SBS192, DBS78, IND83."
    ))
  }
  tab_list <- tables(musica)
  tab_list[[get_tab_name(tab)]] <- tab
  eval.parent(substitute(tables(musica) <- tab_list))
}

.table_exists_warning <- function(musica, modality, overwrite = FALSE) {
  if (modality %in% names(musica@count_tables)) {
    if (!overwrite) {
      stop(paste0(
        "Table: ", modality,
        " already exists, use overwrite to continue."
      ))
    } else {
      # Classed so callers that already confirmed, such as the Shiny app,
      # can leave it out
      overwriting <- warningCondition(
        paste0("Overwriting counts table: ", modality),
        class = "musicatk_overwrite_warning"
      )
      warning(overwriting)
    }
  }
}

create_ind83_table <- function(musica, g, overwrite = FALSE,
                               verbose = FALSE) {
  var <- variants(musica)
  if (!"Variant_Type" %in% colnames(var)) {
    stop(
      "No Variant_Type annotation found, ",
      "please run annotate_variant_type first."
    )
  }
  indels <- as.data.frame(var[which(var$Variant_Type %in% c("INS", "DEL")), ])
  if (nrow(indels) == 0) {
    stop("No insertions or deletions found.")
  }
  # The classifier needs the standardized form, with "-" for the empty
  # allele; a VCF anchor base would be counted as part of the indel
  unstandardized <- (indels$Variant_Type == "INS" & indels$ref != "-") |
    (indels$Variant_Type == "DEL" & indels$alt != "-")
  if (any(unstandardized)) {
    stop(
      sum(unstandardized), " insertions or deletions are not standardized ",
      "(their reference or alternate allele is not '-'). Create the musica ",
      "object with create_musica_from_variants(standardize_indels = TRUE) ",
      "to build IND83 tables."
    )
  }

  motifs <- .ind83_motifs()
  # Count every sample in sample_names() order, matched by name, and every
  # motif, whichever indel classes are present
  labels <- .classify_indels(indels, .genome_groups(musica, indels, g))
  .warn_unmatched_motifs(labels, motifs, "IND83",
    hint = "Their inserted or deleted bases may include N."
  )
  labels <- factor(labels, levels = motifs)
  samples <- .as_sample_factor(musica, indels$sample)
  dimlist <- list(row_names = motifs, column_names = levels(samples))
  mut_table <- matrix(table(labels, samples),
    nrow = length(motifs),
    ncol = nlevels(samples),
    dimnames = dimlist
  )
  annotation <- .ind83_annotation()
  color_mapping <- .ind83_color_mapping(annotation)

  dummy_features <- rep(NA, nrow(indels))

  tab <- .create_count_table(
    musica = musica, name = "IND83",
    count_table = mut_table,
    annotation = annotation,
    features = data.frame(mutation = dummy_features),
    type = Rle(rep("INDEL", nrow(indels))),
    color_variable = "mutation",
    color_mapping = color_mapping,
    description = paste0(
      "Standard count table for ",
      "small insertions and",
      " deletions"
    ),
    return_table = TRUE, overwrite = overwrite
  )
  return(tab)
}

# The 83 IND83 motifs in standard (COSMIC) order
.ind83_motifs <- function() {
  c(
    .get_indel_motifs("bp1", 0, 0),
    .get_indel_motifs("bp1", 1, 0),
    .get_indel_motifs("del", NA, NA),
    .get_indel_motifs("ins", NA, NA),
    .get_indel_motifs("micro", NA, NA)
  )
}

# The motif, mutation and context of each IND83 motif, used by
# create_ind83_table() and create_musica_from_counts()
.ind83_annotation <- function() {
  motif <- .ind83_motifs()
  mutation <- c(
    substr(motif[seq_len(24)], 1, 5),
    paste(unlist(lapply(strsplit(motif[25:83], "_"), "[[", 1)),
      unlist(lapply(strsplit(motif[25:83], "_"), "[[", 2)),
      unlist(lapply(strsplit(motif[25:83], "_"), "[[", 3)),
      sep = "_"
    )
  )
  context <- c(rep(c("1_1", "1_2", "1_3", "1_4", "1_5", "1_6+"), 2),
    rep(c("1_0", "1_1", "1_2", "1_3", "1_4", "1_5+"), 2),
    rep(c("1", "2", "3", "4", "5", "6+"), 4),
    unlist(lapply(strsplit(motif[49:83], "_"), "[[", 4))
  )
  data.frame(
    motif = motif, mutation = mutation,
    context = context
  )
}

# One colour per IND83 mutation type in 'annotation'
.ind83_color_mapping <- function(annotation) {
  color_mapping <- .gg_color_hue(length(unique(annotation$mutation)))
  names(color_mapping) <- unique(annotation$mutation)
  color_mapping
}

.get_indel_motifs <- function(indel, ins, plus) {
  if (indel == "bp1") {
    return(paste(ifelse(ins, "INS", "DEL"), c(
      "C", "C", "C", "C", "C", "C", "T",
      "T", "T", "T", "T", "T"
    ), 1,
    c(c(
      0, 1, 2, 3, 4, paste0(5 + plus, "+"), 0, 1, 2, 3, 4,
      paste0(5 + plus, "+")
    )),
    sep = "_"
    ))
  } else if (indel == "ins") {
    return(paste(paste("INS_repeats", c(
      "2", "2", "2", "2", "2", "2", "3", "3", "3", "3",
      "3", "3", "4", "4", "4", "4", "4", "4", "5+",
      "5+", "5+", "5+", "5+", "5+"
    ),
    c(
      "0", "1", "2", "3", "4", "5+", "0", "1", "2", "3", "4",
      "5+", "0", "1", "2", "3", "4", "5+", "0", "1", "2", "3",
      "4", "5+"
    ),
    sep = "_"
    )))
  } else if (indel == "micro") {
    return(paste("DEL_MH", c(
      "2", "3", "3", "4", "4", "4", "5+", "5+",
      "5+", "5+", "5+"
    ),
    c(
      "1", "1", "2", "1", "2", "3", "1", "2",
      "3", "4", "5+"
    ),
    sep = "_"
    ))
  } else if (indel == "del") {
    return(paste("DEL_repeats", c(
      "2", "2", "2", "2", "2", "2", "3", "3", "3", "3",
      "3", "3", "4", "4", "4", "4", "4", "4", "5+",
      "5+", "5+", "5+", "5+", "5+"
    ),
    c(
      "0", "1", "2", "3", "4", "5+", "0", "1", "2", "3", "4",
      "5+", "0", "1", "2", "3", "4", "5+", "0", "1", "2", "3",
      "4", "5+"
    ),
    sep = "_"
    ))
  } else {
    stop("Unrecognized indel type")
  }
}

# The ID83 motif of each indel in 'indels', read from the genomes of
# 'groups' (see .genome_groups()). Deletions span 'start' to the last
# deleted base; insertions follow the base at 'start'.
.classify_indels <- function(indels, groups) {
  ins <- indels$Variant_Type == "INS"
  unit <- ifelse(ins, indels$alt, indels$ref)
  len <- nchar(unit)
  # Enough for the counts, which stop at 5+. .left_align_indels() relies
  # on this: an indel in a longer repeat isn't shifted all the way, but
  # it already has 5 or more copies next to it.
  width <- ifelse(len == 1, 7L, len * 5L)
  left_end <- ifelse(ins, indels$start, indels$start - 1L)
  right_start <- ifelse(ins, indels$start + 1L, indels$start + len)
  # Flanks stop at the chromosome ends; a flank wholly outside is empty
  chr_length <- integer(nrow(indels))
  for (group in groups) {
    chr_length[group$rows] <- GenomeInfoDb::seqlengths(group$g)[group$chr]
  }
  left_start <- pmax(left_end - width + 1L, 1L)
  right_end <- pmin(right_start + width - 1L, chr_length)
  has_left <- left_end >= 1L
  has_right <- right_start <= chr_length
  lflank <- rflank <- character(nrow(indels))
  left <- which(has_left)
  lflank[left] <- .group_seq(
    .subset_groups(groups, left), left_start[left], left_end[left]
  )
  right <- which(has_right)
  rflank[right] <- .group_seq(
    .subset_groups(groups, right), right_start[right], right_end[right]
  )

  # Bin each indel as if it were left-aligned, so an indel gets the same
  # bin wherever it is written along a repeat or a microhomology (#235)
  aligned <- .left_align_indels(unit, lflank, rflank)
  unit <- aligned$unit
  lflank <- aligned$lflank
  rflank <- aligned$rflank

  # 1 bp indels are named by their pyrimidine base, so A and G indels are
  # read on the other strand
  purine <- which(len == 1 & unit %in% c("A", "G"))
  rev_comp <- function(x) {
    as.character(Biostrings::reverseComplement(Biostrings::DNAStringSet(x)))
  }
  unit[purine] <- rev_comp(unit[purine])
  purine_lflank <- rev_comp(rflank[purine])
  rflank[purine] <- rev_comp(lflank[purine])
  lflank[purine] <- purine_lflank

  repeats <- vapply(seq_along(unit), function(i) {
    .count_repeat_left(unit[i], lflank[i]) + .count_repeat(unit[i], rflank[i])
  }, numeric(1))
  micro <- vapply(seq_along(unit), function(i) {
    if (ins[i] || len[i] == 1 || repeats[i] > 0) {
      return(0)
    }
    max(.micro_left(unit[i], lflank[i]), .micro_right(unit[i], rflank[i]))
  }, numeric(1))

  capped <- function(x) ifelse(x >= 5, "5+", as.character(x))
  labels <- ifelse(ins,
    paste("INS_repeats", capped(len), capped(repeats), sep = "_"),
    ifelse(repeats == 0 & micro > 0,
      paste("DEL_MH", capped(len), capped(micro), sep = "_"),
      paste("DEL_repeats", capped(len), capped(repeats), sep = "_")
    )
  )
  bp1 <- len == 1
  labels[bp1] <- paste(ifelse(ins[bp1], "INS", "DEL"), unit[bp1], 1,
    capped(repeats[bp1]),
    sep = "_"
  )
  labels
}

# Shift each indel left within its flanks, as far as it goes: the inserted
# or deleted sequence 'unit' moves one base left while the base before it
# equals its last base, which rotates the unit and moves that base from
# 'lflank' to the front of 'rflank'. Whole copies of the unit at the end of
# 'lflank' are moved first; that doesn't change the number of copies on
# both sides, so the flanks only need to hold the copies that are counted.
# Then at most nchar(unit) - 1 single-base shifts are left. Returns a list
# of the shifted 'unit', 'lflank' and 'rflank'.
.left_align_indels <- function(unit, lflank, rflank) {
  # Only an indel whose last base matches the base before it can shift
  shifts <- which(
    substring(lflank, nchar(lflank)) == substring(unit, nchar(unit)) &
      nchar(lflank) > 0
  )
  aligned <- vapply(shifts, function(i) {
    u <- unit[i]
    left <- lflank[i]
    right <- rflank[i]
    len <- nchar(u)
    copies <- .count_repeat_left(u, left)
    if (copies > 0) {
      left <- substr(left, 1, nchar(left) - copies * len)
      right <- paste0(strrep(u, copies), right)
    }
    last <- substr(u, len, len)
    while (nchar(left) > 0 && substr(left, nchar(left), nchar(left)) == last) {
      u <- paste0(last, substr(u, 1, len - 1))
      left <- substr(left, 1, nchar(left) - 1)
      right <- paste0(last, right)
      last <- substr(u, len, len)
    }
    c(u, left, right)
  }, character(3))
  unit[shifts] <- aligned[1, ]
  lflank[shifts] <- aligned[2, ]
  rflank[shifts] <- aligned[3, ]
  list(unit = unit, lflank = lflank, rflank = rflank)
}

.micro_right <- function(letter, string) {
  len <- nchar(letter)
  elem <- len - 1
  while (elem > 0) {
    if (substr(letter, 1, elem) == substr(string, 1, elem)) {
      return(elem)
    } else {
      elem <- elem - 1
    }
  }
  return(0)
}

# Longest microhomology on the left: the last k bases of the deleted
# sequence 'letter' match the last k bases of the left flank 'string'
.micro_left <- function(letter, string) {
  len <- nchar(letter)
  flank_len <- nchar(string)
  for (k in rev(seq_len(len - 1))) {
    deleted_end <- substr(letter, len - k + 1, len)
    if (deleted_end == substr(string, flank_len - k + 1, flank_len)) {
      return(k)
    }
  }
  return(0)
}

# Number of copies of 'letter' at the end of the left flank 'string'
.count_repeat_left <- function(letter, string) {
  .count_repeat(stringi::stri_reverse(letter), stringi::stri_reverse(string))
}

.count_repeat <- function(letter, string) {
  len <- nchar(letter)
  if (letter != substr(string, 1, len)) {
    return(0)
  } else {
    next_matches <- TRUE
    counts <- 1
    while (next_matches) {
      # message(paste0("Counts: ", counts))
      if (letter != substr(string, counts * len + 1, counts * len + len)) {
        return(counts)
      } else {
        counts <- counts + 1
      }
    }
  }
}
