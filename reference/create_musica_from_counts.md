# Creates a musica object from a mutation count table

This function creates a
[musica](https://campbio.github.io/musicatk/reference/musica-class.md)
object from a mutation count table or matrix. The
[musica](https://campbio.github.io/musicatk/reference/musica-class.md)
class stores variants information, variant-level annotations,
sample-level annotations, and count tables and is used as input to the
mutational signature discovery and prediction algorithms.

## Usage

``` r
create_musica_from_counts(x, variant_class)
```

## Arguments

- x:

  A data.table, matrix, or data.frame that contains counts of mutation
  types for each sample, with samples as columns. The column names are
  used as the sample names and must be unique. If `x` has row names,
  they must be the standard motif names (e.g. `"C>A_ACA"` for SBS96,
  `"AC>NN_CA"` for DBS78 or `"DEL_C_1_0"` for IND83) or the
  COSMIC/SigProfiler names (e.g. `"A[C>A]A"`, `"AC>CA"` or
  `"1:Del:C:0"`), and the rows are matched to the motifs by name.
  Without row names, the rows must be in the standard motif order.

- variant_class:

  `"SBS96"` (or `"SBS"`, `"SNV96"`, `"SNV"`, `"snv"`), `"DBS78"` (or
  `"DBS"`, `"dbs"`, `"doublet"`) or `"IND83"` (or `"ID83"`, `"ID"`,
  `"IND"`, `"ind"`, `"INDEL"`, `"Indel"`, `"indel"`). The count table is
  stored under the table name: `"SBS96"`, `"DBS78"` or `"IND83"`.

## Value

Returns a musica object

## Examples

``` r
data(musica)
count_table <- get_count_table(extract_count_tables(musica)$SBS96)
musica <- create_musica_from_counts(count_table, "SBS96")

# Simulate indel counts for two samples, one row per IND83 motif
data(cosmic_v3_indel_sigs)
indel_motifs <- rownames(signatures(cosmic_v3_indel_sigs))
set.seed(1)
simulated_counts <- rpois(166, lambda = 5)
indel_counts <- matrix(simulated_counts, nrow = 83)
rownames(indel_counts) <- indel_motifs
colnames(indel_counts) <- c("sample1", "sample2")

# Create a musica object holding the IND83 table
indel_counts_musica <- create_musica_from_counts(indel_counts, "IND83")
```
