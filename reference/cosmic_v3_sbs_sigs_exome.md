# COSMIC v3.0 SBS96 Exome Signatures Result Object (GRCh37)

Data from COSMIC formatted to be used for prediction with individual
tumors and cohorts. Contains the 65 COSMIC v3.0 SBS signatures
normalized to the GRCh37 exome.

## Usage

``` r
data(cosmic_v3_sbs_sigs_exome)
```

## Format

An object of class `result_model`. See \[predict_exposure()\].

## Source

COSMIC v3.0 (May 2019), \<https://cancer.sanger.ac.uk/signatures/\>

## Version

This object is COSMIC v3.0 and will stay v3.0, so code that uses it
gives the same results across musicatk releases. The v3.6 exome
catalogues are
[`cosmic_v3_6_sbs_sigs_grch37_exome`](https://campbio.github.io/musicatk/reference/cosmic_v3_6_sbs_sigs_grch37_exome.md)
and
[`cosmic_v3_6_sbs_sigs_grch38_exome`](https://campbio.github.io/musicatk/reference/cosmic_v3_6_sbs_sigs_grch38_exome.md).
`compare_cosmic_v3(sample_type = "exome")` uses the newest version by
default; set `cosmic_version = "3.0"` to compare against this object.

## References

Alexandrov, L.B., Kim, J., Haradhvala, N.J. et al. (2020) The repertoire
of mutational signatures in human cancer. Nature 578, 94-101
(\[Nature\](https://doi.org/10.1038/s41586-020-1943-3))
