# Replication strand of the hg38 genome as a GRanges object

[`rep_range`](https://campbio.github.io/musicatk/reference/rep_range.md)
lifted over from hg19 to hg38 (GRCh38) with the UCSC hg19ToHg38 chain.
Use it with variants called on hg38. The labels mean the same as in
[`rep_range`](https://campbio.github.io/musicatk/reference/rep_range.md):
`"lagging"` means the plus strand is the lagging-strand template.

## Usage

``` r
data(rep_range_hg38)
```

## Format

A `"GRanges"` object with 89,121 ranges, tagged with genome `"hg38"`.
Its one metadata column, `X`, is `"leading"` or `"lagging"`. See
[`annotate_replication_strand`](https://campbio.github.io/musicatk/reference/annotate_replication_strand.md).

## Source

Lifted over from
[`rep_range`](https://campbio.github.io/musicatk/reference/rep_range.md);
GEO sample GSM4305465, series
<https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE134225>

## Details

In regions that are inverted between hg19 and hg38, the plus strand of
hg38 is the minus strand of hg19, so the label is swapped. Positions
where bins with different labels land on each other are left out, as are
the 95 bins that don't map and hg38 bases with no hg19 counterpart.
Neighbouring ranges with the same label are merged, so the ranges are
segments rather than 10 kb bins.

`data-raw/rep_range.R` in the package source builds the object.

## References

Sriramachandran, A. M. et al. (2020) Genome-wide Nucleotide-Resolution
Mapping of DNA Replication Patterns, Single-Strand Breaks, and Lesions
by GLOE-Seq. (\[Molecular Cell\] (doi:10.1016/j.molcel.2020.03.027))
