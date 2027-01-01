# Genome builds that can be selected by name

Lists the genome builds that musicatk functions accept by name, for all
count tables or for the strand annotation of SBS192 tables. Other builds
can still be used by passing a `BSgenome`, `TxDb` or `GRanges` object
instead of a name.

## Usage

``` r
supported_genomes(strand_type = NULL)
```

## Arguments

- strand_type:

  `NULL` (the default) for the builds that
  [`select_genome`](https://campbio.github.io/musicatk/reference/select_genome.md)
  loads, which can build the SBS96, DBS78 and IND83 tables.
  `"Transcript_Strand"` for the builds with bundled gene annotation,
  used by
  [`annotate_transcript_strand`](https://campbio.github.io/musicatk/reference/annotate_transcript_strand.md),
  or `"Replication_Strand"` for the builds with bundled replication
  strand data, used by
  [`annotate_replication_strand`](https://campbio.github.io/musicatk/reference/annotate_replication_strand.md).
  These are the `strand_type` values of
  [`build_standard_table`](https://campbio.github.io/musicatk/reference/build_standard_table.md).

## Value

A character vector of UCSC build names. Each function also accepts these
names in any case, and the aliases listed in
[`select_genome`](https://campbio.github.io/musicatk/reference/select_genome.md).

## Examples

``` r
supported_genomes()
#> [1] "hg19" "hg38" "mm9"  "mm10"
supported_genomes("Transcript_Strand")
#> [1] "hg19" "hg38"
```
