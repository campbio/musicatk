# COSMIC v3.0 Indel Genome Signatures Result Object

Data from COSMIC formatted to be used for prediction with individual
tumors and cohorts. Contains the 17 COSMIC v3.0 Indel signatures. COSMIC
publishes one Indel catalogue per version, used for any build.

## Usage

``` r
data(cosmic_v3_indel_sigs)
```

## Format

An object of class `result_model`. See \[predict_exposure()\].

## Source

COSMIC v3.0 (May 2019), \<https://cancer.sanger.ac.uk/signatures/\>

## Version

This object is COSMIC v3.0 and will stay v3.0, so code that uses it
gives the same results across musicatk releases. Newer COSMIC versions
ship as separate objects with the version in their names, such as
[`cosmic_v3_6_indel_sigs`](https://campbio.github.io/musicatk/reference/cosmic_v3_6_indel_sigs.md).
[`compare_cosmic_v3()`](https://campbio.github.io/musicatk/reference/compare_cosmic_v3.md)
uses the newest version by default; set `cosmic_version = "3.0"` to
compare against this object.

## References

Alexandrov, L.B., Kim, J., Haradhvala, N.J. et al. (2020) The repertoire
of mutational signatures in human cancer. Nature 578, 94-101
(\[Nature\](https://doi.org/10.1038/s41586-020-1943-3))
