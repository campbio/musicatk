# Builds count tables using various mutation type schemas

Generates count tables for different mutation type schemas which can be
used as input to the mutational signature discovery or prediction
functions. `"SBS96"` generates a table for single base substitutions
following the standard 96 mutation types derived from the trinucleotide
context. `"SBS192"` is the 96 mutation type schema with the addition of
transcriptional strand or replication strand information added to each
base. `"DBS"` generates a table for the double base substitution schema
used in COSMIC V3. `"Indel"` generates a table for insertions and
deletions following the schema used in COSMIC V3.

## Usage

``` r
build_standard_table(
  musica,
  g = NULL,
  modality,
  strand_type = NULL,
  overwrite = FALSE,
  verbose = FALSE,
  table_name = NULL
)
```

## Arguments

- musica:

  A
  [`musica`](https://campbio.github.io/musicatk/reference/musica-class.md)
  object.

- g:

  A [BSgenome](https://rdrr.io/pkg/BSgenome/man/BSgenome-class.html)
  object indicating which genome reference the variants and their
  coordinates were derived from. `NULL` (the default) uses
  [`select_genome`](https://campbio.github.io/musicatk/reference/select_genome.md)
  of the build recorded for the samples (see
  [`genome_build`](https://campbio.github.io/musicatk/reference/genome_build.md));
  samples recorded on several builds each use the genome of their own
  build. A BSgenome on another build than the recorded one gives an
  error, and so does any BSgenome for samples on several builds.
  Chromosome names that aren't in the genome, such as NCBI-style `"1"`
  against UCSC's `"chr1"`, are mapped to its naming style, with a
  message. Not used for DBS78 tables.

- modality:

  Modality of table to build. One of `"SBS96"`, `"SBS192"`, `"DBS"`, or
  `"Indel"`.

- strand_type:

  Strand type to use in SBS192 schema. One of `"Transcript_Strand"` or
  `"Replication_Strand"`. Required for, and only used by,
  `modality = "SBS192"`. The table is named `"SBS192_Trans"` or
  `"SBS192_Rep"`.

- overwrite:

  If `TRUE`, any existing count table with the same name will be
  overwritten. If `FALSE`, then an error will be thrown if a table with
  the same name exists within the `musica` object.

- verbose:

  Show progress bar for processed samples

- table_name:

  Use modality instead

## Value

No object will be returned. The count tables will be automatically added
to the `musica` object, named `"SBS96"`, `"SBS192_Trans"`,
`"SBS192_Rep"`, `"DBS78"` or `"IND83"` depending on `modality` and
`strand_type`.

## Details

In the `"Indel"` (ID83) table, 1 bp insertions and deletions are named
by their pyrimidine base (an A or G indel is counted as T or C) and
binned by the number of copies of that base next to the indel, on either
side. Longer indels are binned by their length and by the number of
whole copies of the inserted or deleted sequence next to them, on either
side. A deletion of 2 bp or more with no adjacent copy, but whose first
bases match the bases after it or whose last bases match the bases
before it, is binned by the length of that microhomology. Deletions are
read as spanning `start` to the last deleted base, and insertions as
following the base at `start`, the convention
[`create_musica_from_variants`](https://campbio.github.io/musicatk/reference/create_musica_from_variants.md)
uses.

An indel in a repeat or a microhomology can be written at several
positions that all give the same sequence. Each indel is binned as if it
were shifted as far left as it goes (left-aligned), so all of them get
the same bin; the variants themselves are not changed.
SigProfilerMatrixGenerator bins an indel at the position it is given, so
the two give the same bins for indels that are left-aligned, for example
with `bcftools norm`, but can differ for indels written in the middle of
a repeat or a microhomology.

## Examples

``` r
g <- select_genome("hg38")

data(musica)
build_standard_table(musica, g, "SBS96", overwrite = TRUE)
#> Building count table 'SBS96' from SBS with the SBS96 schema
#> Warning: Overwriting counts table: SBS96

data(musica)
annotate_transcript_strand(musica, "hg38")
#>   2169 genes were dropped because they have exons located on both strands of
#>   the same reference sequence or on more than one reference sequence, so cannot
#>   be represented by a single genomic range.
#>   Use 'single.strand.genes.only=FALSE' to get all the genes in a GRangesList
#>   object, or use suppressMessages() to suppress this message.
build_standard_table(musica, g, "SBS192", "Transcript_Strand")
#> Building count table 'SBS192_Trans' from SBS and Transcript_Strand with the SBS192 schema

data(musica)
annotate_replication_strand(musica, "hg38")
build_standard_table(musica, g, "SBS192", "Replication_Strand")
#> Building count table 'SBS192_Rep' from SBS and Replication_Strand with the SBS192 schema

data(dbs_musica)
build_standard_table(dbs_musica, g, "DBS", overwrite = TRUE)
#> Building count table 'DBS78' from DBS with the DBS78 schema
#> Warning: Overwriting counts table: DBS78

data(indel_musica)
build_standard_table(indel_musica, g, modality = "INDEL")
#> Building count table 'IND83' from INDELs with the IND83 schema

# The genome of the build recorded for the samples
data(musica)
build_standard_table(musica, modality = "SBS96", overwrite = TRUE)
#> Building count table 'SBS96' from SBS with the SBS96 schema
#> Warning: Overwriting counts table: SBS96
```
