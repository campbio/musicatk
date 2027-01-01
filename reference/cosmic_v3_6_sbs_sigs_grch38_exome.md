# COSMIC v3.6 SBS96 Exome Signatures Result Object (GRCh38)

Data from COSMIC formatted to be used for prediction with individual
tumors and cohorts. Contains the 101 COSMIC v3.6 SBS signatures
normalized to the GRCh38 exome trinucleotide frequencies, for
whole-exome data.
[`cosmic_v3_6_sbs_sigs_grch37_exome`](https://campbio.github.io/musicatk/reference/cosmic_v3_6_sbs_sigs_grch37_exome.md)
has the same signatures normalized to the GRCh37 exome, and
[`cosmic_v3_6_sbs_sigs_grch38`](https://campbio.github.io/musicatk/reference/cosmic_v3_6_sbs_sigs_grch38.md)
to the GRCh38 genome. `compare_cosmic_v3(sample_type = "exome")` picks
it from `genome_build`, by default the build recorded for the samples.

## Usage

``` r
data(cosmic_v3_6_sbs_sigs_grch38_exome)
```

## Format

An object of class `result_model`. See \[predict_exposure()\].

## Source

COSMIC v3.6 (May 2026), exome-normalized matrices from
SigProfilerAssignment
(\<https://github.com/SigProfilerSuite/SigProfilerAssignment\>), whose
genome matrices match \<https://cancer.sanger.ac.uk/signatures/\>

## References

Alexandrov, L.B., Kim, J., Haradhvala, N.J. et al. (2020) The repertoire
of mutational signatures in human cancer. Nature 578, 94-101
(\[Nature\](https://doi.org/10.1038/s41586-020-1943-3))
