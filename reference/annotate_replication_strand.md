# Add replication strand annotation to SBS variants based on bedgraph file

Add replication strand annotation to SBS variants based on bedgraph file

## Usage

``` r
annotate_replication_strand(musica, rep_range = NULL, build_table = TRUE)
```

## Arguments

- musica:

  A
  [`musica`](https://campbio.github.io/musicatk/reference/musica-class.md)
  object.

- rep_range:

  The genome build of the variants, to use the bundled replication
  strand data: `"hg19"` (also `"19"` or `"GRCh37"`) uses
  [`rep_range`](https://campbio.github.io/musicatk/reference/rep_range.md),
  and `"hg38"` (also `"38"` or `"GRCh38"`) uses
  [`rep_range_hg38`](https://campbio.github.io/musicatk/reference/rep_range_hg38.md).
  Case doesn't matter. Or a GRanges object on the same build as the
  variants, whose first metadata column labels each range `"leading"` or
  `"lagging"` for the plus strand: `"lagging"` means the plus strand is
  the lagging-strand template, as in
  [`rep_range`](https://campbio.github.io/musicatk/reference/rep_range.md).
  `NULL` (the default) uses the build recorded for the samples (see
  [`genome_build`](https://campbio.github.io/musicatk/reference/genome_build.md));
  samples recorded on several builds each use their own build. A build,
  or a GRanges whose `GenomeInfoDb::genome()` is a build, other than the
  recorded one gives an error, and so does any build or GRanges for
  samples on several builds.

- build_table:

  Automatically build a table from this annotation

## Value

None

## Details

Each SBS gets the replication strand of its pyrimidine (C or T)
reference base, the strand it is counted on in SBS192 tables. SBS with a
C or T reference base take the label of the range they fall in. SBS with
an A or G reference base have their pyrimidine on the minus strand, so
they take the opposite label: a G\>T in a `"lagging"` range is a C\>A on
the leading-strand template and is labelled `"leading"`.

Chromosome names that aren't in `rep_range`, such as Ensembl-style `"1"`
against the `"chr1"` of the bundled data, are mapped to its naming style
with
[`mapSeqlevels`](https://rdrr.io/pkg/GenomeInfoDb/man/seqlevelsStyle.html),
with a message. The variants keep their names. Mitochondrial names
aren't mapped, because the mitochondrial sequences of some builds differ
(GRCh37 `"MT"` and hg19 `"chrM"`). If no chromosome name matches
`rep_range`, even after mapping, an error is given.

## Examples

``` r
data(musica)
annotate_replication_strand(musica, "hg38")

# The build recorded for the samples
data(musica)
annotate_replication_strand(musica)
#> Error in .table_exists_warning(musica = musica, modality = name, overwrite = overwrite): Table: Replication_Strand already exists, use overwrite to continue.
```
