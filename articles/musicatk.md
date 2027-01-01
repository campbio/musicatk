# Mutational Signature Comprehensive Analysis Toolkit

## Vignettes

Due to the range of features that are available in musicatk, we have
prepared several vignettes to help you get started, which are all
available at <https://campbio.github.io/musicatk/>

## Introduction

A variety of exogenous exposures or endogenous biological processes can
contribute to the overall mutational load observed in human tumors. Many
different mutational patterns, or “mutational signatures”, have been
identified across different tumor types. These signatures can provide a
record of environmental exposure and can give clues about the etiology
of carcinogenesis. The Mutational Signature Comprehensive Analysis
Toolkit (musicatk) has utilities for extracting variants from a variety
of file formats, contains multiple methods for discovery of novel
signatures or prediction of known signatures, as well as many types of
downstream visualizations for exploratory analysis. This package has the
ability to parse and combine multiple motif classes in the mutational
signature discovery or prediction processes. Mutation motifs include
single base substitutions (SBS), double base substitutions (DBS),
insertions (INS) and deletions (DEL).

## Installation

Currently musicatk can be installed from on Bioconductor using the
following code:

\
`if`` ``(``!`[`requireNamespace`](https://rdrr.io/r/base/ns-load.html)`(``"BiocManager"``, quietly ``=`` ``TRUE``)``)`` ``{`\
`  `[`install.packages`](https://rdrr.io/r/utils/install.packages.html)`(``"BiocManager"``)`\
`}`\
`BiocManager``::`[`install`](https://bioconductor.github.io/BiocManager/reference/install.html)`(``"musicatk"``)`

To install the latest version from Github, use the following code:

\
`if`` ``(``!`[`requireNamespace`](https://rdrr.io/r/base/ns-load.html)`(``"devtools"``, quietly ``=`` ``TRUE``)``)`` ``{`\
`  `[`install.packages`](https://rdrr.io/r/utils/install.packages.html)`(``"devtools"``)`\
`}`\
\
[`library`](https://rdrr.io/r/base/library.html)`(`[`devtools`](https://devtools.r-lib.org/)`)`\
[`install_github`](https://devtools.r-lib.org/reference/install-deprecated.html)`(``"campbio/musicatk"``)`

The package can be loaded using the `library` command.

\
[`library`](https://rdrr.io/r/base/library.html)`(`[`musicatk`](https://campbio.github.io/musicatk/)`)`

## Setting up a musica object

In order to discover or predict mutational signatures, we must first set
up our musica object by 1) extracting variants from files or objects
such as VCFs and MAFs, 2) selecting the appropriate reference genome 3)
creating a musica object, and 4) building a count tables for our
variants of interest. Alternatively, a musica object can be created
directly from a count table.

### Extracting variants

Variants can be extracted from various formats using the following
functions:

- The
  [`extract_variants_from_vcf_file()`](https://campbio.github.io/musicatk/reference/extract_variants_from_vcf_file.md)
  function will extract variants from a
  [VCF](https://samtools.github.io/hts-specs/) file. The file will be
  imported using the readVcf function from the
  [VariantAnnotation](https://bioconductor.org/packages/release/bioc/html/VariantAnnotation.html)
  package and then the variant information will be extracted from this
  object.
- The
  [`extract_variants_from_vcf()`](https://campbio.github.io/musicatk/reference/extract_variants_from_vcf.md)
  function extracts variants from a `CollapsedVCF` or `ExpandedVCF`
  object from the
  [VariantAnnotation](https://bioconductor.org/packages/release/bioc/html/VariantAnnotation.html)
  package.
- The
  [`extract_variants_from_maf_file()`](https://campbio.github.io/musicatk/reference/extract_variants_from_maf_file.md)
  function will extract variants from a file in [Mutation Annotation
  Format
  (MAF)](https://docs.gdc.cancer.gov/Data/File_Formats/MAF_Format/) used
  by TCGA.
- The
  [`extract_variants_from_maf()`](https://campbio.github.io/musicatk/reference/extract_variants_from_maf.md)
  function will extract variants from a MAF object created by the
  [maftools](https://www.bioconductor.org/packages/release/bioc/html/maftools.html)
  package.
- The
  [`extract_variants_from_matrix()`](https://campbio.github.io/musicatk/reference/extract_variants_from_matrix.md)
  function will get the information from a matrix or data.frame like
  object that has columns for the chromosome, start position, end
  position, reference allele, mutation allele, and sample name.
- The
  [`extract_variants()`](https://campbio.github.io/musicatk/reference/extract_variants.md)
  function will extract variants from a list of objects. These objects
  can be any combination of VCF files, VariantAnnotation objects, MAF
  files, MAF objects, and data.frame objects.

Below are some examples of extracting variants from MAF and VCF files:

\
`# Extract variants from a MAF File`\
`lung_maf`` ``<-`` `[`system.file`](https://rdrr.io/r/base/system.file.html)`(``"extdata"``, ``"public_TCGA_lung.maf"``, package ``=`` ``"musicatk"``)`\
`maf_variants`` ``<-`` `[`extract_variants_from_maf_file`](https://campbio.github.io/musicatk/reference/extract_variants_from_maf_file.md)`(``maf_file ``=`` ``lung_maf``)`\
\
`# Extract variants from an individual VCF file`\
`lung_vcf`` ``<-`` `[`system.file`](https://rdrr.io/r/base/system.file.html)`(``"extdata"``,`\
`  ``"public_LUSC_TCGA-22-5472-01A-01D-1632-08.vcf"``,`\
`  package ``=`` ``"musicatk"`\
`)`\
`vcf_variants`` ``<-`` `[`extract_variants_from_vcf_file`](https://campbio.github.io/musicatk/reference/extract_variants_from_vcf_file.md)`(``vcf_file ``=`` ``lung_vcf``)`\
\
`# Extract variants from multiple files and/or objects`\
`melanoma_vcfs`` ``<-`` `[`list.files`](https://rdrr.io/r/base/list.files.html)`(`[`system.file`](https://rdrr.io/r/base/system.file.html)`(``"extdata"``, package ``=`` ``"musicatk"``)``,`\
`  pattern ``=`` `[`glob2rx`](https://rdrr.io/r/utils/glob2rx.html)`(``"*SKCM*vcf"``)``, full.names ``=`` ``TRUE`\
`)`\
`variants`` ``<-`` `[`extract_variants`](https://campbio.github.io/musicatk/reference/extract_variants.md)`(`[`c`](https://rdrr.io/r/base/c.html)`(``lung_maf``, ``lung_vcf``, ``melanoma_vcfs``)``)`

    ##   |                                                                              |                                                                      |   0%  |                                                                              |============                                                          |  17%

    ##   |                                                                              |=======================                                               |  33%

    ##   |                                                                              |===================================                                   |  50%

    ##   |                                                                              |===============================================                       |  67%

    ##   |                                                                              |==========================================================            |  83%

    ##   |                                                                              |======================================================================| 100%

### Choosing a genome

musicatk uses
[BSgenome](https://bioconductor.org/packages/release/bioc/html/BSgenome.html)
objects to access genome sequence information that flanks each mutation
which is used bases for generating mutation count tables. BSgenome
objects store full genome sequences for different organisms. A full list
of supported organisms can be obtained by running `available.genomes()`
after loading the BSgenome library. Custom genomes can be forged as well
(see
[BSgenome](https://bioconductor.org/packages/release/bioc/html/BSgenome.html)
documentation). musicatk provides a utility function called
[`select_genome()`](https://campbio.github.io/musicatk/reference/select_genome.md)
to allow users to quickly select human genome build versions “hg19” and
“hg38” or mouse genome builds “mm9” and “mm10”. The reference sequences
for these genomes are in UCSC format (e.g. chr1).

\
`g`` ``<-`` `[`select_genome`](https://campbio.github.io/musicatk/reference/select_genome.md)`(``"hg38"``)`

### Creating a musica object

The last preprocessing step is to create an object with the variants and
the genome using the `create_musica_from_variants` function. This
function will perform checks to ensure that the chromosome names and
reference alleles in the input variant object match those in supplied
BSgenome object. These checks can be turned off by setting
`check_ref_chromosomes = FALSE` and `check_ref_bases = FALSE`,
respectively. This function also looks for adjacent single base
substitutions (SBSs) in the same sample and will convert pairs of them
to double base substitutions (DBSs). A run of three or more adjacent
SBSs becomes one multi-nucleotide variant (MNV), which is not counted in
the standard count tables. To disable this automatic conversion, set
`convert_dbs = FALSE`. The object records the genome build of each
sample, which
[`genome_build()`](https://campbio.github.io/musicatk/reference/genome_build.md)
shows; later steps that need the genome, such as building count tables,
use it when no genome is given and stop when a given genome is on
another build.

\
`musica`` ``<-`` `[`create_musica_from_variants`](https://campbio.github.io/musicatk/reference/create_musica_from_variants.md)`(``x ``=`` ``variants``, genome ``=`` ``g``)`

    ## Checking that chromosomes in the 'variant' object match chromosomes in the 'genome' object.

    ## Checking that the reference bases in the 'variant' object match the reference bases in the 'genome' object.

    ## Standardizing INS/DEL style

    ## Removing 3 complex variants whose first base differs between the reference and alternate alleles

    ## Converting 3 insertions

    ## Converting 16 deletions

    ## Converting adjacent SBS into DBS

    ## 64 pairs of adjacent SBS converted to DBS

### Combining musica objects

Data from different studies can be put into one object with
[`combine_musica()`](https://campbio.github.io/musicatk/reference/combine_musica.md).
Each sample keeps the genome build it was recorded with, so data called
on hg19 can be combined with data called on hg38: later steps that need
the genome use each sample’s own build. Sample names must be unique
across the objects. Count tables that every object has are combined, and
stored results are dropped, so run discovery or prediction on the
combined object.

\
`# Create a musica object from the lung tumors in the MAF file`\
`lung_musica`` ``<-`` `[`create_musica_from_variants`](https://campbio.github.io/musicatk/reference/create_musica_from_variants.md)`(``x ``=`` ``maf_variants``, genome ``=`` ``g``)`\
\
`# Create another from the melanoma VCF files`\
`melanoma_variants`` ``<-`` `[`extract_variants`](https://campbio.github.io/musicatk/reference/extract_variants.md)`(``melanoma_vcfs``)`

    ##   |                                                                              |                                                                      |   0%  |                                                                              |==================                                                    |  25%

    ##   |                                                                              |===================================                                   |  50%

    ##   |                                                                              |====================================================                  |  75%

    ##   |                                                                              |======================================================================| 100%

\
`melanoma_musica`` ``<-`` `[`create_musica_from_variants`](https://campbio.github.io/musicatk/reference/create_musica_from_variants.md)`(`\
`  x ``=`` ``melanoma_variants``,`\
`  genome ``=`` ``g`\
`)`\
\
`# Combine them into one object`\
`combined_musica`` ``<-`` `[`combine_musica`](https://campbio.github.io/musicatk/reference/combine_musica.md)`(``lung_musica``, ``melanoma_musica``)`\
\
`# Each sample keeps its genome build`\
[`genome_build`](https://campbio.github.io/musicatk/reference/genome_build.md)`(``combined_musica``)`

    ## TCGA-95-7944-01A-11D-2184-08 TCGA-95-7562-01A-11D-2238-08 
    ##                       "hg38"                       "hg38" 
    ## TCGA-92-8065-01A-11D-2244-08 TCGA-91-6830-01A-11D-1945-08 
    ##                       "hg38"                       "hg38" 
    ## TCGA-55-A48Y-01A-11D-A24D-08 TCGA-44-6774-01A-21D-1855-08 
    ##                       "hg38"                       "hg38" 
    ## TCGA-44-2655-01A-01D-1553-08 TCGA-BF-A1PX-01A-12D-A19A-08 
    ##                       "hg38"                       "hg38" 
    ## TCGA-EB-A3XD-01A-22D-A23B-08 TCGA-EB-A41B-01A-11D-A24R-08 
    ##                       "hg38"                       "hg38" 
    ## TCGA-ER-A3PL-06A-11D-A23B-08 
    ##                       "hg38"

## Creating mutation count tables

Motifs are the building blocks of mutational signatures. Motifs
themselves are a mutation combined with other genomic information. For
instance, **SBS96** motifs are constructed from an SBS mutation and one
upstream and one downstream base sandwiched together. We build tables by
counting these motifs for each sample.

\
[`build_standard_table`](https://campbio.github.io/musicatk/reference/build_standard_table.md)`(``musica``, g ``=`` ``g``, table_name ``=`` ``"SBS96"``)`

    ## Warning in build_standard_table(musica, g = g, table_name = "SBS96"):
    ## table_name argument deprecated. Use modality instead.

    ## Building count table 'SBS96' from SBS with the SBS96 schema

Here is a list of mutation tables that can be created by setting the
`table_name` parameter in the `build_standard_table` function:

- SBS96 - Motifs are the six possible single base pair mutation types
  times the four possibilities each for upstream and downstream context
  bases (4*6*4 = 96 motifs)
- SBS192_Trans - Motifs are an extension of SBS96 multiplied by the
  transcriptional strand (transcribed/untranscribed), can be specified
  with `"Transcript_Strand"`.
- SBS192_Rep - Motifs are an extension of SBS96 multiplied by the
  replication strand (leading/lagging), can be specified with
  `"Replication_Strand"`.
- DBS - Motifs are the 78 possible double-base-pair substitutions
- INDEL - Motifs are 83 categories intended to capture different
  categories of indels based on base-pair change, repeats, or
  microhomology, insertion or deletion, and length.

\
[`data`](https://rdrr.io/r/utils/data.html)`(``dbs_musica``)`\
[`build_standard_table`](https://campbio.github.io/musicatk/reference/build_standard_table.md)`(``dbs_musica``, ``g``, ``"SBS96"``, overwrite ``=`` ``TRUE``)`

    ## Building count table 'SBS96' from SBS with the SBS96 schema

    ## Warning: Overwriting counts table: SBS96

\
[`build_standard_table`](https://campbio.github.io/musicatk/reference/build_standard_table.md)`(``dbs_musica``, ``g``, ``"DBS78"``, overwrite ``=`` ``TRUE``)`

    ## Building count table 'DBS78' from DBS with the DBS78 schema

    ## Warning: Overwriting counts table: DBS78

\
`# Both tables have the same samples, so they can be combined`\
[`combine_count_tables`](https://campbio.github.io/musicatk/reference/combine_count_tables.md)`(`\
`  musica ``=`` ``dbs_musica``, to_comb ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"SBS96"``, ``"DBS78"``)``,`\
`  name ``=`` ``"sbs_dbs"``, description ``=`` ``"An example combined`\
`                     table, combining SBS96 and DBS"``, overwrite ``=`` ``TRUE`\
`)`

\
[`annotate_transcript_strand`](https://campbio.github.io/musicatk/reference/annotate_transcript_strand.md)`(``musica``, ``"hg38"``, build_table ``=`` ``FALSE``)`

    ##   2169 genes were dropped because they have exons located on both strands of
    ##   the same reference sequence or on more than one reference sequence, so cannot
    ##   be represented by a single genomic range.
    ##   Use 'single.strand.genes.only=FALSE' to get all the genes in a GRangesList
    ##   object, or use suppressMessages() to suppress this message.

\
[`build_custom_table`](https://campbio.github.io/musicatk/reference/build_custom_table.md)`(`\
`  musica ``=`` ``musica``, variant_annotation ``=`` ``"Transcript_Strand"``,`\
`  name ``=`` ``"Transcript_Strand"``,`\
`  description ``=`` ``"A table of transcript strand of variants"``,`\
`  data_factor ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"T"``, ``"U"``)``, overwrite ``=`` ``TRUE`\
`)`

Different count tables can be combined into one using the
`combine_count_tables` function. For example, the SBS96 and the DBS
tables could be combined and mutational signature discovery could be
performed across both mutations modalities. Tables with information
about the same types of variants (e.g.  two related SBS tables) should
generally not be combined and used together.

Custom count tables can be created from user-defined mutation-level
annotations using the `build_custom_table` function.

## Creating a musica object directly from a count table

If a count table is already available, a musica object can be created
directly without need for a variant file and building tables.

\
`luad_count_table_path`` ``<-`` `[`system.file`](https://rdrr.io/r/base/system.file.html)`(``"extdata"``, ``"luad_tcga_count_table.csv"``,`\
`  package ``=`` ``"musicatk"`\
`)`\
`luad_count_table`` ``<-`` `[`as.matrix`](https://rdrr.io/r/base/matrix.html)`(`[`read.csv`](https://rdrr.io/r/utils/read.table.html)`(``luad_count_table_path``)``)`\
\
`musica_from_counts`` ``<-`` `[`create_musica_from_counts`](https://campbio.github.io/musicatk/reference/create_musica_from_counts.md)`(``luad_count_table``, ``"SBS96"``)`

## Discovering Signatures and Exposures

Mutational signature discovery is the process of deconvoluting a matrix
containing counts for each mutation type in each sample into two
matrices: 1) a **signature** matrix containing the probability of each
mutation motif in signature and 2) an **exposure** matrix containing the
estimated counts of each signature in each sample. Discovery and
prediction results are saved in the result_list slot of a `musica`
object.

\
[`discover_signatures`](https://campbio.github.io/musicatk/reference/discover_signatures.md)`(`\
`  musica ``=`` ``musica``, modality ``=`` ``"SBS96"``, num_signatures ``=`` ``3``,`\
`  algorithm ``=`` ``"nmf"``, model_id ``=`` ``"ex_result"``, nstart ``=`` ``10`\
`)`

Supported signature discovery algorithms include:

- Non-negative matrix factorization (nmf)
- Latent Dirichlet Allocation (lda)

Both have built-in `seed` capabilities for reproducible results,
`nstarts` for multiple independent chains from which the best final
result will be chosen. NMF also allows for parallel processing via
`par_cores`.

To get the signatures or exposures from a result within a musica object,
the following functions can be used:

\
`# Extract the exposure matrix`\
`expos`` ``<-`` `[`exposures`](https://campbio.github.io/musicatk/reference/exposures.md)`(``musica``, ``"result"``, ``"SBS96"``, ``"ex_result"``)`\
`expos``[``1``:``3``, ``1``:``3``]`

    ##            TCGA-95-7944-01A-11D-2184-08 TCGA-95-7562-01A-11D-2238-08
    ## Signature1                 7.140689e+00                  19.43023708
    ## Signature2                 1.084786e-07                 371.48049667
    ## Signature3                 2.538593e+02                   0.08926626
    ##            TCGA-92-8065-01A-11D-2244-08
    ## Signature1                 8.110921e+00
    ## Signature2                 7.980659e-11
    ## Signature3                 2.758891e+02

\
`# Extract the signature matrix`\
`sigs`` ``<-`` `[`signatures`](https://campbio.github.io/musicatk/reference/signatures.md)`(``musica``, ``"result"``, ``"SBS96"``, ``"ex_result"``)`\
`sigs``[``1``:``3``, ``1``:``3``]`

    ##           Signature1 Signature2  Signature3
    ## C>A_ACA 2.838751e-20 0.04067783 0.003658827
    ## C>A_ACC 1.280063e-03 0.02706428 0.001782892
    ## C>A_ACG 2.838751e-20 0.02152001 0.002755508

### Determining an appropriate k value

The k value is the number of signatures that are predicted from a
discovery method. To help determine an appropriate k value, the
`compare_k_vals` function can be used to compare to the stability and
error associated with various k values. Generally, 100 replicates is
suggested, as well as a larger span of k values to test. Here, fewer k
values and replicates are used for simplicity.

\
`k_comparison`` ``<-`` `[`compare_k_vals`](https://campbio.github.io/musicatk/reference/compare_k_vals.md)`(``musica``, ``"SBS96"``,`\
`  reps ``=`` ``5``, min_k ``=`` ``2``, max_k ``=`` ``4``,`\
`  algorithm ``=`` ``"nmf"`\
`)`

    ## 
    ## k = 2:

    ## Calculating signatures on original count table...

    ## Replicate 1 of 5...

    ## Replicate 2 of 5...

    ## Replicate 3 of 5...

    ## Replicate 4 of 5...

    ## Replicate 5 of 5...

    ## 
    ## k = 3:

    ## Calculating signatures on original count table...

    ## Replicate 1 of 5...

    ## Replicate 2 of 5...

    ## Replicate 3 of 5...

    ## Replicate 4 of 5...

    ## Replicate 5 of 5...

    ## 
    ## k = 4:

    ## Calculating signatures on original count table...

    ## Replicate 1 of 5...

    ## Replicate 2 of 5...

    ## Replicate 3 of 5...

    ## Replicate 4 of 5...

    ## Replicate 5 of 5...

![](musicatk_files/figure-html/compare_k_vals-1.png)

### Joint analysis of several modalities

The methods above discover signatures in one modality at a time, or in
tables that have been combined into one. A single mutational process can
produce more than one type of mutation, however. Tobacco smoke, for
example, produces single base substitutions (SBS4), double base
substitutions (DBS2), and small insertions and deletions (ID3). musicatk
includes two Bayesian models that analyze the SBS, DBS and indel
modalities jointly:

- **MOTIVE**
  ([`motive()`](https://campbio.github.io/musicatk/reference/motive.md))
  estimates a separate set of signatures for each modality, as in the
  standard workflow, but also estimates the correlation between the
  exposures of every pair of signatures across the samples. This can be
  used to identify signatures in different modalities that tend to occur
  together and are therefore likely to be produced by the same process.
  See the [MOTIVE
  tutorial](https://campbio.github.io/musicatk/articles/tutorial_motive.html).
- **MOTET**
  ([`motet()`](https://campbio.github.io/musicatk/reference/motet.md))
  estimates mutational processes that are shared by the modalities. Each
  process has a signature in every modality, a single activity in each
  sample, and an estimate of how its mutations are divided between the
  modalities. More processes can be requested than are expected, as the
  ones that are not needed are pruned after the model is fit. See the
  [MOTET
  tutorial](https://campbio.github.io/musicatk/articles/tutorial_motet.html).

Both models are fit with Stan and take considerably longer than NMF, so
they are demonstrated in the tutorials on the website rather than in
this vignette.

## Plotting

### Signatures

Barplots showing the probability of each mutation type in each signature
can be plotted with the `plot_signatures` function:

\
[`plot_signatures`](https://campbio.github.io/musicatk/reference/plot_signatures.md)`(``musica``, model_id ``=`` ``"ex_result"``, modality ``=`` ``"SBS96"``)`

![](musicatk_files/figure-html/plot_sigs-1.png)

By default, the scales on the y-axis are forced to be the same across
all signatures. This behavior can be turned off by setting
`same_scale = FALSE`. Signatures can be re-named based on prior
knowledge and displayed in the plots. Here, each signature is named
after the etiology of the most similar COSMIC V3 signature among a few
with well-known etiologies (see the comparison to COSMIC below). The
exome version of the COSMIC signatures is used because these samples
were sequenced by whole exome sequencing. The catalogue is for the
genome build recorded for the samples, hg38 here. When no build is
recorded, as for objects created from count tables, hg19 is used unless
`genome_build` is set. For whole genome data, use
`sample_type = "genome"`. By default the comparison uses the latest
COSMIC version, v3.6 (101 SBS signatures), and `compare_cosmic_v3`
prints a message naming the version and build it used. Set
`cosmic_version = "3.0"` to reproduce results from earlier versions of
musicatk; v3.0 is for hg19 only, so hg38 data are compared to it with a
message. Only matches to the signatures in the list of etiologies are
used, since a newer COSMIC signature of another etiology can be slightly
more similar; a signature with no such match keeps its name. APOBEC
activity usually causes two COSMIC signatures together, SBS2 and SBS13,
so a discovered APOBEC signature is often a mix of both and less similar
to either one alone; a threshold of 0.7 keeps it among the matches:

\
`# Compare each signature to the COSMIC V3 signatures`\
`matches`` ``<-`` `[`compare_cosmic_v3`](https://campbio.github.io/musicatk/reference/compare_cosmic_v3.md)`(``musica``, ``"ex_result"``, ``"exome"``, threshold ``=`` ``0.7``)`

    ## Comparing to COSMIC v3.6 SBS96 exome signatures (GRCh38).

![](musicatk_files/figure-html/name_sigs-1.png)

\
`# COSMIC signatures with well-known etiologies`\
`etiology`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(`\
`  SBS4 ``=`` ``"Smoking"``, SBS2 ``=`` ``"APOBEC"``, SBS13 ``=`` ``"APOBEC"``,`\
`  SBS7a ``=`` ``"UV"``, SBS7b ``=`` ``"UV"`\
`)`\
\
`# Keep the most similar of these for each signature (matches are sorted by`\
`# decreasing similarity)`\
`matches`` ``<-`` ``matches``[``matches``$``y_sig_name`` `[`%in%`](https://rdrr.io/pkg/BiocGenerics/man/match.html)` `[`names`](https://rdrr.io/r/base/names.html)`(``etiology``)``, ``]`\
`best`` ``<-`` ``matches``[``!`[`duplicated`](https://rdrr.io/pkg/BiocGenerics/man/duplicated.html)`(``matches``$``x_sig_name``)``, ``]`\
`best_match`` ``<-`` ``best``$``y_sig_name``[`[`match`](https://rdrr.io/pkg/BiocGenerics/man/match.html)`(`[`colnames`](https://rdrr.io/pkg/BiocGenerics/man/row_colnames.html)`(``sigs``)``, ``best``$``x_sig_name``)``]`\
\
`# Name each signature after the etiology of that COSMIC signature`\
`sig_names`` ``<-`` `[`colnames`](https://rdrr.io/pkg/BiocGenerics/man/row_colnames.html)`(``sigs``)`\
`sig_names``[``!`[`is.na`](https://rdrr.io/r/base/NA.html)`(``best_match``)``]`` ``<-`` ``etiology``[``best_match``[``!`[`is.na`](https://rdrr.io/r/base/NA.html)`(``best_match``)``]``]`\
`# Signature names must be unique, e.g. if two signatures look like APOBEC`\
`sig_names`` ``<-`` `[`make.unique`](https://rdrr.io/r/base/make.unique.html)`(``sig_names``, sep ``=`` ``" "``)`\
[`name_signatures`](https://campbio.github.io/musicatk/reference/name_signatures.md)`(``musica``, ``"ex_result"``, ``sig_names``)`\
[`plot_signatures`](https://campbio.github.io/musicatk/reference/plot_signatures.md)`(``musica``, model_id ``=`` ``"ex_result"``, modality ``=`` ``"SBS96"``)`

![](musicatk_files/figure-html/name_sigs-2.png)

### Exposures

Barplots showing the exposures in each sample can be plotted with the
`plot_exposures` function:

\
[`plot_exposures`](https://campbio.github.io/musicatk/reference/plot_exposures.md)`(``musica``, ``"ex_result"``, plot_type ``=`` ``"bar"``)`

![](musicatk_files/figure-html/exposures_raw-1.png)

The proportion of each exposure in each tumor can be shown by setting
`proportional = TRUE`:

\
[`plot_exposures`](https://campbio.github.io/musicatk/reference/plot_exposures.md)`(``musica``, ``"ex_result"``, plot_type ``=`` ``"bar"``, proportional ``=`` ``TRUE``)`

![](musicatk_files/figure-html/exposures_prop-1.png)

Counts for individual samples can also be plotted with the
`plot_sample_counts` function. Here we plot one sample with each of the
three signatures:

\
`samples`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(`\
`  ``"TCGA-22-5472-01A-01D-1632-08"``, ``# lung tumor, smoking`\
`  ``"TCGA-92-8065-01A-11D-2244-08"``, ``# lung tumor, APOBEC`\
`  ``"TCGA-ER-A3PL-06A-11D-A23B-08"``  ``# melanoma, UV`\
`)`\
[`plot_sample_counts`](https://campbio.github.io/musicatk/reference/plot_sample_counts.md)`(``musica``, sample_names ``=`` ``samples``, modality ``=`` ``"SBS96"``)`

![](musicatk_files/figure-html/sample_counts-1.png)

### Comparison to external signatures (e.g. COSMIC)

A common analysis is to compare the signatures estimated in a dataset to
those generated in other datasets or to those in the [COSMIC
database](https://cancer.sanger.ac.uk/cosmic/signatures). We have a set
of functions that can be used to easily perform pairwise correlations
between signatures. The `compare_results` functions compares the
signatures between two models in the same or different `musica` objects.
The `compare_cosmic_v2` will correlate the signatures between a model
and the SBS signatures in COSMIC V2. For example:

\
`cosmic_v2_matches`` ``<-`` `[`compare_cosmic_v2`](https://campbio.github.io/musicatk/reference/compare_cosmic_v2.md)`(``musica``, ``"ex_result"``, threshold ``=`` ``0.7``)`

![](musicatk_files/figure-html/compare_cosmic-1.png)

\
`cosmic_v2_matches`

    ##      cosine x_sig_index y_sig_index x_sig_name y_sig_name
    ## 1 0.9939302           1           7         UV       SBS7
    ## 4 0.8310391           2           4    Smoking       SBS4
    ## 9 0.8255290           3          13     APOBEC      SBS13
    ## 8 0.8206732           3           2     APOBEC       SBS2
    ## 5 0.7963291           2          18    Smoking      SBS18
    ## 2 0.7917483           1          11         UV      SBS11
    ## 7 0.7818278           2          29    Smoking      SBS29
    ## 6 0.7745834           2          24    Smoking      SBS24
    ## 3 0.7650719           1          30         UV      SBS30

\
`# The most similar COSMIC V2 signature of each signature`\
`best_v2`` ``<-`` ``cosmic_v2_matches``[``!`[`duplicated`](https://rdrr.io/pkg/BiocGenerics/man/duplicated.html)`(``cosmic_v2_matches``$``x_sig_name``)``, ``]`

In this example, the most similar COSMIC V2 signatures were SBS7 for the
UV signature, SBS4 for the Smoking signature, and SBS13 for the APOBEC
signature. COSMIC SBS4 is associated with tobacco smoking, SBS2 and
SBS13 with APOBEC activity, and SBS7 with UV light, so this may indicate
that samples in our dataset were exposed to cigarette smoke, APOBEC
mutagenesis, or UV radiation. Only pairs of signatures who have a
correlation above the `threshold` parameter will be returned. If no
pairs of signatures are found, then you may want to consider lowering
the threshold. The default correlation metric is the cosine similarity,
but this can be changed to using 1 - Jensen-Shannon Divergence by
setting `metric = "jsd"`. Signatures can also be correlated to those in
the COSMIC V3 database using the `compare_cosmic_v3` function, as we did
above to name the signatures.

## Predicting exposures using pre-existing signatures

Instead of discovering mutational signatures and exposures from a
dataset *de novo*, one might get better results by predicting the
exposures of signatures that have been previously estimated in other
datasets. We incorporate several methods for estimating exposures given
a set of pre-existing signatures. For example, we can predict exposures
for COSMIC signatures 1, 4, 7, and 13 in our current dataset:

\
`# Load COSMIC V2 data`\
[`data`](https://rdrr.io/r/utils/data.html)`(``"cosmic_v2_sigs"``)`\
\
`# Predict pre-existing exposures using the "lda" method`\
[`predict_exposure`](https://campbio.github.io/musicatk/reference/predict_exposure.md)`(`\
`  musica ``=`` ``musica``, modality ``=`` ``"SBS96"``,`\
`  signature_res ``=`` ``cosmic_v2_sigs``, model_id ``=`` ``"ex_pred_result"``,`\
`  signatures_to_use ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``1``, ``4``, ``7``, ``13``)``, algorithm ``=`` ``"lda"`\
`)`\
\
`# Plot exposures`\
[`plot_exposures`](https://campbio.github.io/musicatk/reference/plot_exposures.md)`(``musica``, ``"ex_pred_result"``, plot_type ``=`` ``"bar"``)`

![](musicatk_files/figure-html/predict_cosmic-1.png)

The `cosmic_v2_sigs` object is a `result_model` object containing COSMIC
V2 signatures without any sample or exposure information. Note that if
`signatures_to_use` is not supplied by the user, then exposures for all
signatures in the result object will be estimated. We can predict
exposures for samples in any `musica` object from any `result_model`
object as long as the same mutation schema was utilized.

We can list which signatures are present in each tumor type according to
the [COSMIC V2
database](https://cancer.sanger.ac.uk/cosmic/signatures_v2.tt). For
example, we can find which signatures are present in lung cancers:

\
[`cosmic_v2_subtype_map`](https://campbio.github.io/musicatk/reference/cosmic_v2_subtype_map.md)`(``"lung"``)`

    ## lung adeno

    ## 124561317

    ## lung  small cell

    ## 14515

    ## lung  squamous

    ## 124513

We can predict exposures for samples in a `musica` object using the
signatures from any `result_model` object. Just for illustration, we
will predict exposures using the estimated signatures from model we
created earlier:

\
`model`` ``<-`` `[`get_model`](https://campbio.github.io/musicatk/reference/get_model.md)`(``musica``, ``"result"``, ``"SBS96"``, ``"ex_result"``)`\
[`predict_exposure`](https://campbio.github.io/musicatk/reference/predict_exposure.md)`(`\
`  musica ``=`` ``musica``, modality ``=`` ``"SBS96"``,`\
`  signature_res ``=`` ``model``, algorithm ``=`` ``"lda"``,`\
`  model_id ``=`` ``"pred_our_sigs"`\
`)`

Of course, this example is not very useful because we are predicting
exposures using signatures that were learned on the same set of samples.
Most of the time, you want to give the `signature_res` parameter a
`result_model` object that was generated using independent samples from
those in the input `musica` object. As mentioned above, different
signatures in different models can be compared to each other using the
`compare_results` function:

\
[`compare_results`](https://campbio.github.io/musicatk/reference/compare_results.md)`(``musica``,`\
`  model_id ``=`` ``"ex_pred_result"``,`\
`  other_model_id ``=`` ``"pred_our_sigs"``, threshold ``=`` ``0.60`\
`)`

![](musicatk_files/figure-html/predict_compare-1.png)

    ##      cosine x_sig_index y_sig_index x_sig_name y_sig_name
    ## 2 0.9939302           3           1       SBS7         UV
    ## 1 0.8310391           2           2       SBS4    Smoking
    ## 3 0.8255290           4           3      SBS13     APOBEC

## Comparing samples between groups using Sample Annotations

### Adding sample annotations

We first must add an annotation to the `musica` object. You can view the
samples in the `musica` object with the `sample_names` function:

\
[`sample_names`](https://campbio.github.io/musicatk/reference/sample_names.md)`(``musica``)`

    ##  [1] "TCGA-95-7944-01A-11D-2184-08" "TCGA-95-7562-01A-11D-2238-08"
    ##  [3] "TCGA-92-8065-01A-11D-2244-08" "TCGA-91-6830-01A-11D-1945-08"
    ##  [5] "TCGA-55-A48Y-01A-11D-A24D-08" "TCGA-44-6774-01A-21D-1855-08"
    ##  [7] "TCGA-44-2655-01A-01D-1553-08" "TCGA-22-5472-01A-01D-1632-08"
    ##  [9] "TCGA-BF-A1PX-01A-12D-A19A-08" "TCGA-EB-A3XD-01A-22D-A23B-08"
    ## [11] "TCGA-EB-A41B-01A-11D-A24R-08" "TCGA-ER-A3PL-06A-11D-A23B-08"

The `add_samp_annot` function adds every column of an annotation table.
It matches the rows to the samples by the names in the column given in
`sample_column`, so the rows can be in any order:

\
`# Read the annotation file`\
`annot`` ``<-`` `[`read.table`](https://rdrr.io/r/utils/read.table.html)`(`[`system.file`](https://rdrr.io/r/base/system.file.html)`(``"extdata"``, ``"sample_annotations.txt"``,`\
`                                package ``=`` ``"musicatk"``)``,`\
`                    sep ``=`` ``"\t"``, header ``=`` ``TRUE``)`\
`# Add the annotations, matching the Sample_Names column to the samples`\
`musica`` ``<-`` `[`add_samp_annot`](https://campbio.github.io/musicatk/reference/add_samp_annot.md)`(``musica``, ``annot``, sample_column ``=`` ``"Sample_Names"``)`\
`# View the sample annotations`\
[`samp_annot`](https://campbio.github.io/musicatk/reference/samp_annot.md)`(``musica``)`

    ##                         Samples Tumor_Subtypes
    ## 1  TCGA-95-7944-01A-11D-2184-08           Lung
    ## 2  TCGA-95-7562-01A-11D-2238-08           Lung
    ## 3  TCGA-92-8065-01A-11D-2244-08           Lung
    ## 4  TCGA-91-6830-01A-11D-1945-08           Lung
    ## 5  TCGA-55-A48Y-01A-11D-A24D-08           Lung
    ## 6  TCGA-44-6774-01A-21D-1855-08           Lung
    ## 7  TCGA-44-2655-01A-01D-1553-08           Lung
    ## 8  TCGA-22-5472-01A-01D-1632-08           Lung
    ## 9  TCGA-BF-A1PX-01A-12D-A19A-08           Skin
    ## 10 TCGA-EB-A3XD-01A-22D-A23B-08           Skin
    ## 11 TCGA-EB-A41B-01A-11D-A24R-08           Skin
    ## 12 TCGA-ER-A3PL-06A-11D-A23B-08           Skin

A single annotation vector can also be added with the `samp_annot`
function, but the vector must then be in the same order as
`sample_names(musica)`. Note that the annotations can also be added
directly to the `musica` object in the beginning. These annotations will
then automatically be included in any down-stream result object.

### Plotting exposures by a Sample Annotation

As mentioned previously, the `plot_exposures` function can plot sample
exposures in a `musica_result` object. It can group exposures by either
a sample annotation or by a signature by setting the `group_by`
parameter. Here will will group the exposures by the `Tumor_Subtype`
annotation:

\
[`plot_exposures`](https://campbio.github.io/musicatk/reference/plot_exposures.md)`(``musica``, ``"ex_result"``,`\
`  plot_type ``=`` ``"bar"``, group_by ``=`` ``"annotation"``,`\
`  annotation ``=`` ``"Tumor_Subtypes"`\
`)`

![](musicatk_files/figure-html/plot_exposures_by_subtype-1.png)

The distribution of exposures with respect to annotation can be viewed
using boxplots by setting `plot_type = "box"` and
`group_by = "annotation"`:

\
[`plot_exposures`](https://campbio.github.io/musicatk/reference/plot_exposures.md)`(``musica``, ``"ex_result"``, plot_type ``=`` ``"box"``, group_by ``=`` ``"annotation"``,`\
`               annotation ``=`` ``"Tumor_Subtypes"``)`

![](musicatk_files/figure-html/plot_exposures_box_annot-1.png)

Note that the name of the annotation must be supplied via the
`annotation` parameter. Boxplots can be converted to violin plots by
setting `plot_type = "violin"`. To compare the level of each exposure
across sample groups within a signature, we can set
`group_by = "signature"` and `color_by = "annotation"`:

\
[`plot_exposures`](https://campbio.github.io/musicatk/reference/plot_exposures.md)`(``musica``, ``"ex_result"``,`\
`  plot_type ``=`` ``"box"``, group_by ``=`` ``"signature"``,`\
`  color_by ``=`` ``"annotation"``, annotation ``=`` ``"Tumor_Subtypes"`\
`)`

![](musicatk_files/figure-html/plot_exposures_box_sig-1.png)

### Visualizing samples in 2D using UMAP

The `create_umap` function embeds samples in 2 dimensions using the
`umap` function from the
[uwot](https://cran.r-project.org/web/packages/uwot/index.html) package.
The major parameters for fine tuning the UMAP are `n_neighbors`,
`min_dist`, and `spread`. See
[`?uwot::umap`](https://jlmelville.github.io/uwot/reference/umap.html)
for more information on these parameters.

\
[`create_umap`](https://campbio.github.io/musicatk/reference/create_umap.md)`(``musica``, ``"ex_result"``)`

    ## The parameter 'n_neighbors' cannot be bigger than the total number of samples. Setting 'n_neighbors' to 12.

The `plot_umap` function will generate a scatter plot of the UMAP
coordinates. The points of plot will be colored by the level of a
signature by default:

\
[`plot_umap`](https://campbio.github.io/musicatk/reference/plot_umap.md)`(``musica``, ``"ex_result"``)`

![](musicatk_files/figure-html/umap_plot-1.png)

By default, the exposures for each sample will share the same color
scale. However, exposures for some signatures may have really high
levels compared to others. To make a plot where exposures for each
signature will have their own color scale, you can set
`same_scale = FALSE`:

\
[`plot_umap`](https://campbio.github.io/musicatk/reference/plot_umap.md)`(``musica``, ``"ex_result"``, same_scale ``=`` ``FALSE``)`

![](musicatk_files/figure-html/umap_plot_same_scale-1.png)

Lastly, points can be colored by a Sample Annotation by setting
`color_by = "annotation"` and `annotation` to the name of the
annotation:

\
[`plot_umap`](https://campbio.github.io/musicatk/reference/plot_umap.md)`(``musica``, ``"ex_result"``,`\
`  color_by ``=`` ``"annotation"``,`\
`  annotation ``=`` ``"Tumor_Subtypes"``, add_annotation_labels ``=`` ``TRUE`\
`)`

![](musicatk_files/figure-html/umap_plot_annot-1.png)

When `add_annotation_labels = TRUE`, the centroid of each group is
identified using medians and the labels are plotted on top of the
centroid.

## Use of Plotly in plotting

plot_signatures, plot_exposures, and plot_umap, all have builty in
ggplotly capabilities. Simply specifying `plotly = TRUE` enables
interactive plots that allows examination of individuals sections,
zooming and resizing, and turning on and off annotation types and legend
values.

\
[`plot_signatures`](https://campbio.github.io/musicatk/reference/plot_signatures.md)`(``musica``, ``"ex_result"``, plotly ``=`` ``TRUE``)`

\
[`plot_exposures`](https://campbio.github.io/musicatk/reference/plot_exposures.md)`(``musica``, ``"ex_result"``, plotly ``=`` ``TRUE``)`

\
[`plot_umap`](https://campbio.github.io/musicatk/reference/plot_umap.md)`(``musica``, ``"ex_result"``, plotly ``=`` ``TRUE``)`

## Note on reproducibility

Several functions make use of stochastic algorithms or procedures which
require the use of random number generator (RNG) for simulation or
sampling. *discover_signatures* and *predict_exposure* take a `seed`
argument (default `1`), so they give the same results each time they are
run with the same settings; *predict_exposure* also leaves your own RNG
state unchanged. Use a different `seed` to get a different random start:

\
`# Predict exposures with a different random start`\
[`predict_exposure`](https://campbio.github.io/musicatk/reference/predict_exposure.md)`(`\
`  musica ``=`` ``musica``, modality ``=`` ``"SBS96"``,`\
`  signature_res ``=`` ``model``, algorithm ``=`` ``"lda"``,`\
`  model_id ``=`` ``"reproducible_ex"``, seed ``=`` ``2`\
`)`

Other functions, such as *create_umap*, use the RNG without a `seed`
argument. Call [`set.seed()`](https://rdrr.io/r/base/Random.html) before
them to get the same results each time.

## Session Information

\
[`sessionInfo`](https://rdrr.io/r/utils/sessionInfo.html)`(``)`

    ## R version 4.6.1 (2026-06-24)
    ## Platform: aarch64-apple-darwin23
    ## Running under: macOS Sequoia 15.6
    ## 
    ## Matrix products: default
    ## BLAS:   /Library/Frameworks/R.framework/Versions/4.6/Resources/lib/libRblas.0.dylib 
    ## LAPACK: /Library/Frameworks/R.framework/Versions/4.6/Resources/lib/libRlapack.dylib;  LAPACK version 3.12.1
    ## 
    ## locale:
    ## [1] en_US.UTF-8/en_US.UTF-8/en_US.UTF-8/C/en_US.UTF-8/en_US.UTF-8
    ## 
    ## time zone: America/Indiana/Indianapolis
    ## tzcode source: internal
    ## 
    ## attached base packages:
    ## [1] parallel  stats     graphics  grDevices utils     datasets  methods  
    ## [8] base     
    ## 
    ## other attached packages:
    ##  [1] doParallel_1.0.17   iterators_1.0.14    foreach_1.5.2      
    ##  [4] musicatk_2.7.48     NMF_0.28            Biobase_2.72.0     
    ##  [7] BiocGenerics_0.58.1 generics_0.1.4      cluster_2.1.8.2    
    ## [10] rngtools_1.5.2      registry_0.5-1      BiocStyle_2.40.0   
    ## 
    ## loaded via a namespace (and not attached):
    ##   [1] RcppAnnoy_0.0.23                        
    ##   [2] splines_4.6.1                           
    ##   [3] BiocIO_1.22.0                           
    ##   [4] bitops_1.1-0                            
    ##   [5] matrixTests_0.2.3.1                     
    ##   [6] tibble_3.3.1                            
    ##   [7] XML_3.99-0.24                           
    ##   [8] lifecycle_1.0.5                         
    ##   [9] rstatix_1.1.0                           
    ##  [10] StanHeaders_2.39.1                      
    ##  [11] lattice_0.22-9                          
    ##  [12] MASS_7.3-65                             
    ##  [13] crosstalk_1.2.2                         
    ##  [14] backports_1.5.1                         
    ##  [15] magrittr_2.0.5                          
    ##  [16] plotly_4.12.1                           
    ##  [17] sass_0.4.10                             
    ##  [18] rmarkdown_2.32                          
    ##  [19] jquerylib_0.1.4                         
    ##  [20] yaml_2.3.12                             
    ##  [21] BSgenome.Hsapiens.UCSC.hg38_1.4.5       
    ##  [22] otel_0.2.0                              
    ##  [23] pkgbuild_1.4.8                          
    ##  [24] cowplot_1.2.0                           
    ##  [25] DBI_1.3.0                               
    ##  [26] RColorBrewer_1.1-3                      
    ##  [27] abind_1.4-8                             
    ##  [28] GenomicRanges_1.64.0                    
    ##  [29] purrr_1.2.2                             
    ##  [30] RCurl_1.98-1.20                         
    ##  [31] lsei_1.3-1                              
    ##  [32] VariantAnnotation_1.58.0                
    ##  [33] circlize_0.4.18                         
    ##  [34] IRanges_2.46.0                          
    ##  [35] S4Vectors_0.50.3                        
    ##  [36] ggrepel_0.9.8                           
    ##  [37] inline_0.3.21                           
    ##  [38] RSpectra_0.16-2                         
    ##  [39] pkgdown_2.2.1                           
    ##  [40] codetools_0.2-20                        
    ##  [41] DelayedArray_0.38.2                     
    ##  [42] DNAcopy_1.86.0                          
    ##  [43] tidyselect_1.2.1                        
    ##  [44] shape_1.4.6.1                           
    ##  [45] UCSC.utils_1.8.0                        
    ##  [46] farver_2.1.2                            
    ##  [47] matrixStats_1.5.0                       
    ##  [48] stats4_4.6.1                            
    ##  [49] Seqinfo_1.2.0                           
    ##  [50] GenomicAlignments_1.48.0                
    ##  [51] jsonlite_2.0.0                          
    ##  [52] GetoptLong_1.1.1                        
    ##  [53] Formula_1.2-6                           
    ##  [54] survival_3.8-6                          
    ##  [55] systemfonts_1.3.2                       
    ##  [56] tools_4.6.1                             
    ##  [57] TxDb.Hsapiens.UCSC.hg19.knownGene_3.22.1
    ##  [58] ragg_1.5.2                              
    ##  [59] Rcpp_1.1.2                              
    ##  [60] glue_1.8.1                              
    ##  [61] gridExtra_2.3.1                         
    ##  [62] SparseArray_1.12.3                      
    ##  [63] xfun_0.61                               
    ##  [64] MatrixGenerics_1.24.0                   
    ##  [65] GenomeInfoDb_1.48.0                     
    ##  [66] dplyr_1.2.1                             
    ##  [67] loo_2.10.1                              
    ##  [68] withr_3.0.3                             
    ##  [69] combinat_0.0-9                          
    ##  [70] BiocManager_1.30.27                     
    ##  [71] fastmap_1.2.0                           
    ##  [72] MCMCprecision_0.4.2                     
    ##  [73] digest_0.6.39                           
    ##  [74] R6_2.6.1                                
    ##  [75] textshaping_1.0.5                       
    ##  [76] colorspace_2.1-3                        
    ##  [77] gtools_3.9.5                            
    ##  [78] RSQLite_3.53.3                          
    ##  [79] cigarillo_1.2.1                         
    ##  [80] tidyr_1.3.2                             
    ##  [81] data.table_1.18.6.1                     
    ##  [82] rtracklayer_1.72.0                      
    ##  [83] httr_1.4.9                              
    ##  [84] htmlwidgets_1.6.4                       
    ##  [85] S4Arrays_1.12.1                         
    ##  [86] uwot_0.2.5                              
    ##  [87] pkgconfig_2.0.3                         
    ##  [88] gtable_0.3.6                            
    ##  [89] blob_1.3.0                              
    ##  [90] ComplexHeatmap_2.28.0                   
    ##  [91] S7_0.2.2                                
    ##  [92] XVector_0.52.0                          
    ##  [93] htmltools_0.5.9                         
    ##  [94] carData_3.0-6                           
    ##  [95] bookdown_0.48                           
    ##  [96] clue_0.3-68                             
    ##  [97] scales_1.4.0                            
    ##  [98] tidyverse_2.0.0                         
    ##  [99] TxDb.Hsapiens.UCSC.hg38.knownGene_3.22.0
    ## [100] png_0.1-9                               
    ## [101] knitr_1.52                              
    ## [102] reshape2_1.4.5                          
    ## [103] rjson_0.2.23                            
    ## [104] curl_8.0.0                              
    ## [105] cachem_1.1.0                            
    ## [106] GlobalOptions_0.1.4                     
    ## [107] stringr_1.6.0                           
    ## [108] AnnotationDbi_1.74.0                    
    ## [109] restfulr_0.0.17                         
    ## [110] desc_1.4.3                              
    ## [111] pillar_1.11.1                           
    ## [112] grid_4.6.1                              
    ## [113] vctrs_0.7.3                             
    ## [114] ggpubr_1.0.0                            
    ## [115] car_3.1-5                               
    ## [116] evaluate_1.0.5                          
    ## [117] GenomicFeatures_1.64.0                  
    ## [118] cli_3.6.6                               
    ## [119] compiler_4.6.1                          
    ## [120] Rsamtools_2.28.0                        
    ## [121] rlang_1.3.0                             
    ## [122] crayon_1.5.3                            
    ## [123] rstantools_2.7.1                        
    ## [124] ggsignif_0.6.4                          
    ## [125] labeling_0.4.3                          
    ## [126] maftools_2.28.0                         
    ## [127] plyr_1.8.9                              
    ## [128] fs_2.1.0                                
    ## [129] stringi_1.8.9                           
    ## [130] rstan_2.32.7                            
    ## [131] viridisLite_0.4.3                       
    ## [132] gridBase_0.4-7                          
    ## [133] QuickJSR_1.11.0                         
    ## [134] BiocParallel_1.46.0                     
    ## [135] Biostrings_2.80.2                       
    ## [136] V8_8.2.0                                
    ## [137] Matrix_1.7-5                            
    ## [138] BSgenome_1.80.0                         
    ## [139] bit64_4.8.6                             
    ## [140] ggplot2_4.0.3                           
    ## [141] KEGGREST_1.52.2                         
    ## [142] SummarizedExperiment_1.42.0             
    ## [143] broom_1.0.13                            
    ## [144] memoise_2.0.1                           
    ## [145] RcppParallel_6.2.1                      
    ## [146] bslib_0.12.0                            
    ## [147] bit_4.6.0
