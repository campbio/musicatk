# Add transcript strand annotation to SBS variants (defined in genes only)

Add transcript strand annotation to SBS variants (defined in genes only)

## Usage

``` r
annotate_transcript_strand(musica, genome_build = NULL, build_table = TRUE)
```

## Arguments

- musica:

  A
  [`musica`](https://campbio.github.io/musicatk/reference/musica-class.md)
  object.

- genome_build:

  Which genome build to use: `"hg19"` (also `"19"` or `"GRCh37"`),
  `"hg38"` (also `"38"` or `"GRCh38"`), in any case, or a custom TxDb
  object. See
  [`supported_genomes`](https://campbio.github.io/musicatk/reference/supported_genomes.md).
  `NULL` (the default) uses the build recorded for the samples (see
  [`genome_build`](https://campbio.github.io/musicatk/reference/genome_build.md));
  samples recorded on several builds each use their own build. A build,
  or a TxDb on a build, other than the recorded one gives an error, and
  so does any build or TxDb for samples on several builds.

- build_table:

  Automatically build a table from this annotation

## Value

None

## Details

Each SBS in a gene gets `"T"` (transcribed) or `"U"` (untranscribed):
the strand its pyrimidine (C or T) reference base is on, relative to the
gene. SBS outside genes, and SBS in overlapping genes on opposite
strands (where the transcribed strand is unknown), get `NA`. They are
left out of the Transcript_Strand table and of SBS192 tables built with
`"Transcript_Strand"`.

Chromosome names that aren't in the TxDb, such as Ensembl-style `"1"`
against the `"chr1"` of the bundled hg19 and hg38 builds, are mapped to
the TxDb's naming style with
[`mapSeqlevels`](https://rdrr.io/pkg/GenomeInfoDb/man/seqlevelsStyle.html),
with a message. The variants keep their names. Mitochondrial names
aren't mapped, because the mitochondrial sequences of some builds differ
(GRCh37 `"MT"` and hg19 `"chrM"`). If no chromosome name matches the
TxDb, even after mapping, an error is given.

## Examples

``` r
data(musica)
annotate_transcript_strand(musica, "hg38")
#>   2169 genes were dropped because they have exons located on both strands of
#>   the same reference sequence or on more than one reference sequence, so cannot
#>   be represented by a single genomic range.
#>   Use 'single.strand.genes.only=FALSE' to get all the genes in a GRangesList
#>   object, or use suppressMessages() to suppress this message.

# The build recorded for the samples
data(musica)
annotate_transcript_strand(musica)
#>   2169 genes were dropped because they have exons located on both strands of
#>   the same reference sequence or on more than one reference sequence, so cannot
#>   be represented by a single genomic range.
#>   Use 'single.strand.genes.only=FALSE' to get all the genes in a GRangesList
#>   object, or use suppressMessages() to suppress this message.
#> Error in .table_exists_warning(musica = musica, modality = name, overwrite = overwrite): Table: Transcript_Strand already exists, use overwrite to continue.
```
