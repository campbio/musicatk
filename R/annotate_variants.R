# roxygen2 8 needs each @importFrom on one line, so these exceed 80 columns
# nolint start: line_length_linter.
#' @importFrom IRanges IRanges findOverlaps
#' @importFrom GenomicFeatures genes
#' @importFrom S4Vectors queryHits decode subjectHits
#' @importFrom GenomicRanges strand
#' @importFrom TxDb.Hsapiens.UCSC.hg38.knownGene TxDb.Hsapiens.UCSC.hg38.knownGene
#' @importFrom TxDb.Hsapiens.UCSC.hg19.knownGene TxDb.Hsapiens.UCSC.hg19.knownGene
#' @importFrom data.table data.table
NULL
# nolint end

#' Uses a genome object to find context and add it to the variant table
#'
#' @param musica Input samples
#' @param g A \link[BSgenome:BSgenome-class]{BSgenome} object indicating
#' which genome reference the variants and their coordinates were derived
#' from. \code{NULL} (the default) uses \code{\link{select_genome}} of the
#' build recorded for the samples (see \code{\link{genome_build}}); samples
#' recorded on several builds each use the genome of their own build. A
#' BSgenome on another build than the recorded one gives an error, and so
#' does any BSgenome for samples on several builds. Chromosome names that
#' aren't in the genome, such as NCBI-style \code{"1"} against UCSC's
#' \code{"chr1"}, are mapped to its naming style, with a message.
#' @param flank_start Start of flank area to add, can be positive or negative
#' @param flank_end End of flank area to add, can be positive or negative
#' @param build_table Automatically build a table using the annotation and add
#' @param overwrite Overwrite existing count table
#' @return None
#' it to the musica
#' @examples
#' data(musica_sbs96_tiny)
#' g <- select_genome("hg38")
#' add_flank_to_variants(musica_sbs96_tiny, g, 1, 2)
#' add_flank_to_variants(musica_sbs96_tiny, g, -2, -1)
#'
#' # The genome of the build recorded for the samples
#' add_flank_to_variants(musica_sbs96_tiny,
#'   flank_start = 1, flank_end = 2,
#'   overwrite = TRUE
#' )
#' @export
add_flank_to_variants <- function(musica, g = NULL, flank_start, flank_end,
                                  build_table = TRUE, overwrite = FALSE) {
  .check_genome_arg(g, paste(
    "flank_start is the third argument: name it, for example",
    "flank_start = 1."
  ))
  dat <- variants(musica)
  # The genome of each sample's build
  groups <- .genome_groups(musica, dat, g)
  stopifnot(sign(flank_start) == sign(flank_end), flank_start < flank_end)

  direction <- ifelse(sign(flank_start) == 1, "r", "l")

  # Determine output and calculations based on selected context area
  output_column <- paste(direction, "flank_", abs(flank_start), "_to_",
    abs(flank_end),
    sep = ""
  )

  mut_type <- paste(dat$ref, ">", dat$alt, sep = "")

  if (sign(flank_start) == 1) {
    center <- dat$end
    mirror_center <- dat$start
  } else {
    center <- dat$start
    mirror_center <- dat$end
  }
  ref <- dat$ref
  type <- mut_type

  forward_change <- c("C>A", "C>G", "C>T", "T>A", "T>C", "T>G")
  rev_change <- c("A>G", "A>T", "A>C", "G>T", "G>C", "G>A")
  rev_ind <- type %in% rev_change

  # For a purine reference, the flank on the pyrimidine strand lies on the
  # other side of the variant on the "+" strand
  flank_from <- ifelse(rev_ind, mirror_center - flank_end,
    center + flank_start
  )
  flank_to <- ifelse(rev_ind, mirror_center - flank_start,
    center + flank_end
  )

  # Mutation Context
  flank <- .group_seq(groups, flank_from, flank_to)
  final_mut_context <- rep(NA, length(ref))

  # Get mutation context info for those on "+" strand
  ind <- type %in% forward_change

  final_mut_context[ind] <- flank[ind]

  # Get mutation context info for those on "-" strand, reverse complemented
  # so only 6 mutation categories instead of 12
  rev_flank <- Biostrings::reverseComplement(
    Biostrings::DNAStringSet(flank[rev_ind])
  )

  final_mut_context[rev_ind] <- as.character(rev_flank)
  dat[[output_column]] <- final_mut_context
  eval.parent(substitute(variants(musica) <- dat))
  if (build_table) {
    dat_musica <- methods::new("musica",
      variants = dat, count_tables =
        tables(musica),
      sample_annotations = samp_annot(musica)
    )
    tab <- build_custom_table(dat_musica,
      variant_annotation = output_column,
      name = output_column, return_instead = FALSE,
      overwrite = overwrite
    )
    eval.parent(substitute(tables(musica)[[output_column]] <- tab))
  }
}

#' Adds an annotation to the input musica's variant table with length of each
#' variant
#'
#' The \code{Variant_Length} column is 1 for SBS and 2 for DBS. For indels it
#' is the number of inserted bases (positive) or deleted bases (negative), so
#' an insertion of \code{AT} is 2 and a deletion of \code{ATG} is -3. Other
#' variant types get \code{NA}.
#'
#' @param musica Input samples
#' @return None
#' @examples
#' data(musica)
#' annotate_variant_length(musica)
#' musica
#' @export
annotate_variant_length <- function(musica) {
  dat <- variants(musica)
  var_length <- rep(NA, nrow(dat))
  var_length[which(dat$Variant_Type == "SBS")] <- 1
  var_length[which(dat$Variant_Type == "DBS")] <- 2
  indels <- which(dat$Variant_Type %in% c("INS", "DEL"))
  # "-" stands for no bases
  ref <- as.character(dat$ref[indels])
  alt <- as.character(dat$alt[indels])
  ref_length <- ifelse(ref == "-", 0L, nchar(ref))
  alt_length <- ifelse(alt == "-", 0L, nchar(alt))
  var_length[indels] <- alt_length - ref_length
  dat[["Variant_Length"]] <- var_length
  eval.parent(substitute(variants(musica) <- dat))
}

#' Drops a column from the variant table that the user no longer needs
#'
#' @param musica A \code{\linkS4class{musica}} object.
#' @param column_name Name of column to drop
#' @return None
#' @examples
#' data(musica)
#' drop_annotation(musica, "Variant_Type")
#' @export
drop_annotation <- function(musica, column_name) {
  dat <- variants(musica)
  stopifnot(column_name %in% colnames(dat))
  data.table::set(dat, j = column_name, value = NULL)
  eval.parent(substitute(variants(musica) <- dat))
}

#' Generates a variant type table
#'
#' @param tab Input variant table
#' @return Returns the inputted variant table with variant type ("SBS", "DBS",
#' "MNV", "INS", "DEL") added as an appended "Variant_Type" column
#' @examples
#' data(musica)
#' variants <- variants(musica)
#' musicatk:::add_variant_type(variants)
#' @keywords internal
add_variant_type <- function(tab) {
  ref <- as.character(tab$ref)
  alt <- as.character(tab$alt)
  type <- rep(NA, nrow(tab))
  type[which(nchar(ref) == 1 & nchar(alt) == 1)] <- "SBS"
  type[which(nchar(ref) == 2 & nchar(alt) == 2)] <- "DBS"
  type[which(nchar(ref) > 2 & nchar(ref) == nchar(alt))] <- "MNV"
  type[which(ref == "-")] <- "INS"
  type[which(alt == "-")] <- "DEL"
  type[which(nchar(ref) < nchar(alt))] <- "INS"
  type[which(nchar(ref) > nchar(alt))] <- "DEL"
  type[which(is.na(type))] <- "unknown"
  tab[["Variant_Type"]] <- type
  return(tab)
}

#' Annotate variants with variant type ("SBS", "INS", "DEl", "DBS")
#'
#' @param musica A \code{\linkS4class{musica}} object.
#' @return None
#' @examples
#' data(musica)
#' annotate_variant_type(musica)
#' @export
annotate_variant_type <- function(musica) {
  type_added <- add_variant_type(variants(musica))
  eval.parent(substitute(variants(musica) <- type_added))
}

#' Subsets a variant table based on Variant Type
#'
#' @param tab Input variant table
#' @param type Variant type to return e.g. "SBS", "INS", "DEL", "DBS"
#' @return Returns the input variant table subsetted to only contain variants
#' of the specified variant type
#' @examples
#' data(musica)
#' annotate_variant_type(musica)
#' subset_variant_by_type(variants(musica), "SBS")
#' @export
subset_variant_by_type <- function(tab, type) {
  if (!"Variant_Type" %in% colnames(tab)) {
    stop(paste(
      "No Variant_Type annotation found, ",
      "please run annotate_variant_type first."
    ))
  }
  if (!any(tab$Variant_Type %in% type)) {
    stop(paste("No variants of type: ", type))
  }
  return(tab[which(tab$Variant_Type %in% type), ])
}

#' Add transcript strand annotation to SBS variants (defined in genes only)
#'
#' @param musica A \code{\linkS4class{musica}} object.
#' @param genome_build Which genome build to use: \code{"hg19"} (also
#' \code{"19"} or \code{"GRCh37"}), \code{"hg38"} (also \code{"38"} or
#' \code{"GRCh38"}), in any case, or a custom TxDb object. See
#' \code{\link{supported_genomes}}. \code{NULL} (the default) uses the
#' build recorded for the samples (see \code{\link{genome_build}}); samples
#' recorded on several builds each use their own build. A build, or a TxDb
#' on a build, other than the recorded one gives an error, and so does any
#' build or TxDb for samples on several builds.
#' @param build_table Automatically build a table from this annotation
#' @details Each SBS in a gene gets \code{"T"} (transcribed) or \code{"U"}
#' (untranscribed): the strand its pyrimidine (C or T) reference base is
#' on, relative to the gene. SBS outside genes, and SBS in overlapping
#' genes on opposite strands (where the transcribed strand is unknown), get
#' \code{NA}. They are left out of the Transcript_Strand table and of
#' SBS192 tables built with \code{"Transcript_Strand"}.
#'
#' Chromosome names that aren't in the TxDb, such as Ensembl-style
#' \code{"1"} against the \code{"chr1"} of the bundled hg19 and hg38
#' builds, are mapped to the TxDb's naming style with
#' \code{\link[GenomeInfoDb]{mapSeqlevels}}, with a message. The variants
#' keep their names. Mitochondrial names aren't mapped, because the
#' mitochondrial sequences of some builds differ (GRCh37 \code{"MT"} and
#' hg19 \code{"chrM"}). If no chromosome name matches the TxDb, even after
#' mapping, an error is given.
#' @return None
#' @examples
#' data(musica)
#' annotate_transcript_strand(musica, "hg38")
#'
#' # The build recorded for the samples
#' data(musica)
#' annotate_transcript_strand(musica)
#' @export
annotate_transcript_strand <- function(musica, genome_build = NULL,
                                       build_table = TRUE) {
  dat <- variants(musica)
  # The genes of each sample's build, for its SBS
  groups <- .build_groups(musica, dat$sample, genome_build, "genome_build")
  # Loaded first, so a build without a TxDb stops before the variants are
  # checked
  for (i in seq_along(groups)) {
    groups[[i]]$genes <- .strand_genes(groups[[i]]$ref)
  }
  sbs_index <- which(dat$Variant_Type == "SBS")
  sbs <- subset_variant_by_type(dat, "SBS")
  groups <- .subset_groups(groups, sbs_index)
  transcribed_variants <- rep(NA_character_, nrow(dat))
  for (group in .groups_with_rows(groups)) {
    rows <- group$rows
    transcribed_variants[sbs_index[rows]] <- .gene_strand(
      sbs[rows, ], group$genes
    )
  }

  # Match transcription and +, -, to account for reverse complement
  mut_type <- paste(dat$ref, ">", dat$alt,
    sep = ""
  )
  final_strand <- rep(NA, nrow(dat))
  forward_change <- c("C>A", "C>G", "C>T", "T>A", "T>C", "T>G")
  ind <- mut_type %in% forward_change
  final_strand[ind] <- ifelse(transcribed_variants[ind] == "+", "U", "T")
  rev_change <- c("A>G", "A>T", "A>C", "G>T", "G>C", "G>A")
  ind <- mut_type %in% rev_change
  final_strand[ind] <- ifelse(transcribed_variants[ind] == "-", "U", "T")

  dat[["Transcript_Strand"]] <- final_strand
  eval.parent(substitute(variants(musica) <- dat))
  if (build_table) {
    dat_musica <- methods::new("musica",
      variants = drop_na_variants(
        dat, "Transcript_Strand"
      ), count_tables = tables(musica),
      sample_annotations = samp_annot(musica)
    )
    tab <- build_custom_table(
      musica = dat_musica, variant_annotation =
        "Transcript_Strand", name =
        "Transcript_Strand", data_factor = factor(c("T", "U")),
      return_instead = TRUE
    )
    eval.parent(substitute(tables(musica)[["Transcript_Strand"]] <- tab))
  }
}

#' Add replication strand annotation to SBS variants based on bedgraph file
#'
#' @param musica A \code{\linkS4class{musica}} object.
#' @param rep_range The genome build of the variants, to use the bundled
#' replication strand data: \code{"hg19"} (also \code{"19"} or
#' \code{"GRCh37"}) uses \code{\link{rep_range}}, and \code{"hg38"} (also
#' \code{"38"} or \code{"GRCh38"}) uses \code{\link{rep_range_hg38}}. Case
#' doesn't matter. Or a GRanges object on the same build as the variants,
#' whose first metadata column labels each range \code{"leading"} or
#' \code{"lagging"} for the plus strand: \code{"lagging"} means the plus
#' strand is the lagging-strand template, as in \code{\link{rep_range}}.
#' \code{NULL} (the default) uses the build recorded for the samples (see
#' \code{\link{genome_build}}); samples recorded on several builds each use
#' their own build. A build, or a GRanges whose
#' \code{GenomeInfoDb::genome()} is a build, other than the recorded one
#' gives an error, and so does any build or GRanges for samples on several
#' builds.
#' @param build_table Automatically build a table from this annotation
#' @return None
#' @details Each SBS gets the replication strand of its pyrimidine (C or T)
#' reference base, the strand it is counted on in SBS192 tables. SBS with
#' a C or T reference base take the label of the range they fall in. SBS
#' with an A or G reference base have their pyrimidine on the minus
#' strand, so they take the opposite label: a G>T in a \code{"lagging"}
#' range is a C>A on the leading-strand template and is labelled
#' \code{"leading"}.
#'
#' Chromosome names that aren't in \code{rep_range}, such as
#' Ensembl-style \code{"1"} against the \code{"chr1"} of the bundled data,
#' are mapped to its naming style with
#' \code{\link[GenomeInfoDb]{mapSeqlevels}}, with a message. The variants
#' keep their names. Mitochondrial names aren't mapped, because the
#' mitochondrial sequences of some builds differ (GRCh37 \code{"MT"} and
#' hg19 \code{"chrM"}). If no chromosome name matches \code{rep_range},
#' even after mapping, an error is given.
#' @examples
#' data(musica)
#' annotate_replication_strand(musica, "hg38")
#'
#' # The build recorded for the samples
#' data(musica)
#' annotate_replication_strand(musica)
#' @export
annotate_replication_strand <- function(musica, rep_range = NULL,
                                        build_table = TRUE) {
  dat <- variants(musica)
  # The replication strand data of each sample's build, for its SBS
  groups <- .build_groups(musica, dat$sample, rep_range, "rep_range")
  # Selected first, so a build without data stops before the variants are
  # checked
  for (i in seq_along(groups)) {
    groups[[i]]$ranges <- .select_rep_range(groups[[i]]$ref)
  }
  sbs_index <- which(dat$Variant_Type == "SBS")
  sbs <- subset_variant_by_type(dat, "SBS")
  groups <- .subset_groups(groups, sbs_index)
  repl_variants <- rep(NA_character_, nrow(dat))
  for (group in .groups_with_rows(groups)) {
    rows <- group$rows
    repl_variants[sbs_index[rows]] <- .range_label(
      sbs[rows, ], group$ranges, "rep_range"
    )
  }
  # rep_range labels the plus strand. SBS192 counts each SBS on the strand
  # of its pyrimidine, which for A>* and G>* is the minus strand, so these
  # take the opposite label
  repl_variants <- .swap_rep_strand(repl_variants, dat$ref %in% c("A", "G"))
  dat[["Replication_Strand"]] <- repl_variants
  eval.parent(substitute(variants(musica) <- dat))
  if (build_table) {
    dat_musica <- methods::new("musica",
      variants = drop_na_variants(
        dat, "Replication_Strand"
      ), count_tables = tables(musica),
      sample_annotations = samp_annot(musica)
    )
    tab <- build_custom_table(dat_musica,
      variant_annotation =
        "Replication_Strand", name =
        "Replication_Strand", data_factor =
        factor(c("leading", "lagging")),
      return_instead = FALSE
    )
    eval.parent(substitute(tables(musica)[["Replication_Strand"]] <- tab))
  }
}

# The genes of genome_build, the argument of annotate_transcript_strand():
# a TxDb's, or those of the bundled TxDb for a build
.strand_genes <- function(genome_build) {
  if (methods::is(genome_build, "TxDb")) {
    return(genes(genome_build))
  }
  # Anything but a TxDb or a build in supported_genomes() gets the error
  build <- .genome_build(genome_build)
  txdb_pkgs <- .strand_data()$Transcript_Strand
  if (!build %in% names(txdb_pkgs)) {
    stop(
      "Please select ",
      paste(supported_genomes("Transcript_Strand"), collapse = ", "),
      ", or provide a TxDb object"
    )
  }
  pkg <- txdb_pkgs[[build]]
  genes(getExportedValue(pkg, pkg))
}

# The strand, "+" or "-", of the gene each SBS in 'sbs' is in, or NA for
# SBS outside genes and in overlapping genes on opposite strands, where
# the transcribed strand is unknown
.gene_strand <- function(sbs, genes) {
  chr <- .match_seqlevels(sbs$chr, GenomeInfoDb::seqlevels(genes), "the TxDb")
  # Create VRanges object to determine strand of variants within genes
  vrange <- VariantAnnotation::VRanges(
    seqnames = chr, ranges = IRanges(sbs$start, sbs$end),
    ref = sbs$ref, alt = sbs$alt
  )
  overlaps <- findOverlaps(vrange, genes)
  gene_strand <- as.character(decode(strand(genes[subjectHits(overlaps)])))
  hits <- queryHits(overlaps)
  on_plus <- hits[gene_strand == "+"]
  on_minus <- hits[gene_strand == "-"]
  strands <- rep(NA_character_, nrow(sbs))
  strands[on_plus] <- "+"
  strands[on_minus] <- "-"
  strands[intersect(on_plus, on_minus)] <- NA
  strands
}

# The label, from the first metadata column of 'ranges', of the range each
# SBS in 'sbs' falls in, or NA. 'ranges_name' names the ranges in messages.
.range_label <- function(sbs, ranges, ranges_name) {
  chr <- .match_seqlevels(
    sbs$chr, GenomeInfoDb::seqlevels(ranges), ranges_name
  )
  # Create GRanges object to determine strand of variants within genes
  dat_range <- GenomicRanges::GRanges(
    seqnames = chr, ranges = IRanges(sbs$start, sbs$end),
    ref = sbs$ref, alt = sbs$alt
  )
  overlaps <- GenomicRanges::findOverlaps(dat_range, ranges)
  labels <- rep(NA_character_, nrow(sbs))
  labels[S4Vectors::queryHits(overlaps)] <-
    as.character(S4Vectors::mcols(ranges)[[1]][
      S4Vectors::subjectHits(overlaps)
    ])
  labels
}

# Return the chromosome names chr, with names that aren't in the reference
# mapped to its naming style where GenomeInfoDb can ("1" to "chr1"), so
# they overlap its ranges. Stop if none of them match the reference.
# 'purpose' says in the message what the mapped names are for.
.match_seqlevels <- function(chr, ref_seqlevels, ref_name,
                             purpose = "to find overlaps") {
  chr <- as.character(chr)
  unmatched <- setdiff(unique(chr), ref_seqlevels)
  styles <- .seqlevels_styles(ref_seqlevels)
  mapped <- character(0)
  if (length(unmatched) > 0 && length(styles) > 0) {
    mapped <- vapply(unmatched, .map_seqlevel, character(1),
      styles = styles, ref_seqlevels = ref_seqlevels
    )
    mapped <- mapped[!is.na(mapped)]
  }
  if (length(mapped) > 0) {
    message(
      "Mapped ", length(mapped), " chromosome ",
      ngettext(length(mapped), "name", "names"), " to the naming style of ",
      ref_name, " (for example \"", names(mapped)[1], "\" to \"",
      mapped[1], "\") ", purpose, ". The variants keep their names."
    )
    hit <- chr %in% names(mapped)
    chr[hit] <- mapped[chr[hit]]
  }
  if (!any(chr %in% ref_seqlevels)) {
    examples <- function(x) {
      paste0("\"", utils::head(unique(x), 2), "\"", collapse = ", ")
    }
    stop(
      "None of the variants' chromosome names (for example ", examples(chr),
      ") are in ", ref_name, " (for example ", examples(ref_seqlevels),
      "), and they couldn't be mapped to its naming style. Use the same ",
      "naming style for both, for example with ",
      "GenomeInfoDb::seqlevelsStyle().",
      call. = FALSE
    )
  }
  chr
}

# The GenomeInfoDb naming styles that fit the reference's seqlevels (often
# more than one, such as NCBI and Ensembl), or none
.seqlevels_styles <- function(seqlevels) {
  tryCatch(
    GenomeInfoDb::seqlevelsStyle(seqlevels),
    error = function(e) character(0)
  )
}

# One chromosome name mapped to the reference's naming styles, or NA if it
# can't be. GenomeInfoDb can give several candidates for one name ("chr4"
# to "4" or "LGIV"), so only one that is in the reference is used.
# Mitochondrial names are never mapped: GRCh37 "MT" and hg19 "chrM" are
# different sequences, so positions would not match.
.map_seqlevel <- function(name, styles, ref_seqlevels) {
  if (toupper(sub("^chr", "", name, ignore.case = TRUE)) %in% c("M", "MT")) {
    return(NA_character_)
  }
  candidates <- unlist(lapply(styles, function(style) {
    tryCatch(
      as.character(GenomeInfoDb::mapSeqlevels(name, style)),
      error = function(e) character(0)
    )
  }))
  candidates <- intersect(candidates, ref_seqlevels)
  if (length(candidates) == 1) candidates else NA_character_
}

# Swap "leading" and "lagging" where swap is TRUE; other labels are kept
.swap_rep_strand <- function(strand, swap) {
  leading <- swap & strand %in% "leading"
  lagging <- swap & strand %in% "lagging"
  strand[leading] <- "lagging"
  strand[lagging] <- "leading"
  strand
}

# Return rep_range if it is a GRanges, or the bundled replication strand
# data for a build name
.select_rep_range <- function(rep_range) {
  if (methods::is(rep_range, "GRanges")) {
    return(rep_range)
  }
  build <- .genome_build(rep_range)
  data_sets <- .strand_data()$Replication_Strand
  if (!build %in% names(data_sets)) {
    stop(
      "Replication strand data is bundled for ",
      paste(supported_genomes("Replication_Strand"), collapse = " and "),
      " only. For another genome build, pass rep_range as a GRanges object.",
      call. = FALSE
    )
  }
  # The lazy-loaded copy, so the .rda isn't read again on every call
  getExportedValue("musicatk", data_sets[[build]])
}
