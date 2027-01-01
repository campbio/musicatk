# Replication strand of the hg19 genome as a GRanges object

Leading and lagging replication strand on the hg19 (GRCh37) genome
build, from the replication fork directionality (RFD) that GLOE-seq
measured in 10 kb bins in HCT116 colon cancer cells with ligase 1
depleted. Neighbouring bins with the same RFD are stored as one range,
so a few ranges are 20 to 50 kb. Use it only with variants called on
hg19; for hg38 use
[`rep_range_hg38`](https://campbio.github.io/musicatk/reference/rep_range_hg38.md).

## Usage

``` r
data(rep_range)
```

## Format

A `"GRanges"` object with 280,770 ranges, tagged with genome `"hg19"`.
Its one metadata column, `X`, is `"leading"` or `"lagging"`. See
[`annotate_replication_strand`](https://campbio.github.io/musicatk/reference/annotate_replication_strand.md).

## Source

GEO sample GSM4305465 (`WT_siLIG1_rep1`, 10 kb RFD), series
<https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE134225>

## Details

Each bin is labelled by the sign of its RFD, (REV - FWD) / (REV + FWD).
In these cells the breaks GLOE-seq captures lie on the newly made
lagging strand. A positive RFD therefore means the fork moves toward
higher coordinates, and the plus (reference) strand is copied as the
lagging strand. So `"lagging"` means the plus strand is the
lagging-strand template, and `"leading"` means it is the leading-strand
template. Bins where the RFD is 0 carry no direction and are left out.

`data-raw/rep_range.R` in the package source builds the object.

## References

Sriramachandran, A. M. et al. (2020) Genome-wide Nucleotide-Resolution
Mapping of DNA Replication Patterns, Single-Strand Breaks, and Lesions
by GLOE-Seq. (\[Molecular Cell\] (doi:10.1016/j.molcel.2020.03.027))
