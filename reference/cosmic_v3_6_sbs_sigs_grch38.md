# COSMIC v3.6 SBS96 Genome Signatures Result Object (GRCh38)

Data from COSMIC formatted to be used for prediction with individual
tumors and cohorts. Contains the 101 COSMIC v3.6 SBS signatures
normalized to the GRCh38 trinucleotide frequencies.
[`cosmic_v3_6_sbs_sigs_grch37`](https://campbio.github.io/musicatk/reference/cosmic_v3_6_sbs_sigs_grch37.md)
has the same signatures normalized to GRCh37. Use the object that
matches the build the variants were called against.
[`compare_cosmic_v3()`](https://campbio.github.io/musicatk/reference/compare_cosmic_v3.md)
picks it from `genome_build`, by default the build recorded for the
samples.

## Usage

``` r
data(cosmic_v3_6_sbs_sigs_grch38)
```

## Format

An object of class `result_model`. See \[predict_exposure()\].

## Source

COSMIC v3.6 (May 2026), \<https://cancer.sanger.ac.uk/signatures/\>

## References

Alexandrov, L.B., Kim, J., Haradhvala, N.J. et al. (2020) The repertoire
of mutational signatures in human cancer. Nature 578, 94-101
(\[Nature\](https://doi.org/10.1038/s41586-020-1943-3))
