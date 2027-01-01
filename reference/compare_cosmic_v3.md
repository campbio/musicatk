# Compare a result object to COSMIC V3 Signatures; Select exome or genome for SBS and only genome for DBS or Indel classes

Compare a result object to COSMIC V3 Signatures; Select exome or genome
for SBS and only genome for DBS or Indel classes

## Usage

``` r
compare_cosmic_v3(
  musica,
  model_id,
  sample_type,
  modality = "SBS96",
  result_name = "result",
  metric = "cosine",
  threshold = 0.9,
  result_rename = deparse(substitute(model_id)),
  decimals = 2,
  same_scale = FALSE,
  genome_build = NULL,
  cosmic_version = "latest"
)
```

## Arguments

- musica:

  A
  [`musica`](https://campbio.github.io/musicatk/reference/musica-class.md)
  object.

- model_id:

  The name of the model containing the signatures to compare.

- sample_type:

  exome (SBS only) or genome

- modality:

  Compare to SBS, DBS, or Indel. Default `"SBS96"`

- result_name:

  Name of the result list entry. Default `"result"`.

- metric:

  One of `"cosine"` for cosine similarity or `"jsd"` for 1 minus the
  Jensen-Shannon Divergence. Default `"cosine"`.

- threshold:

  threshold for similarity

- result_rename:

  title for plot user result signatures

- decimals:

  Specifies rounding for similarity metric displayed. Default `2`.

- same_scale:

  If `TRUE`, the scale of the probability for each signature will be the
  same. If `FALSE`, then the scale of the y-axis will be adjusted for
  each signature. Default `TRUE`.

- genome_build:

  Reference build the COSMIC signatures are normalized to, either
  `"hg19"`/`"GRCh37"` or `"hg38"`/`"GRCh38"`. This should match the
  build the variants were called against. Case is ignored, and `"19"`,
  `"38"`, `19` and `38` also work. If `NULL`, the build recorded for the
  samples (see
  [`genome_build`](https://campbio.github.io/musicatk/reference/genome_build.md))
  is used. When no build is recorded, as for objects from
  [`create_musica_from_counts`](https://campbio.github.io/musicatk/reference/create_musica_from_counts.md),
  or the recorded build has no COSMIC catalogue, such as mm10, hg19 is
  used, with a message. Samples recorded on several builds need
  `genome_build`. A given build that differs from the recorded one is
  used, with a warning. COSMIC publishes one Indel catalogue per
  version, used for any build, so `NULL` needs no recorded build for
  Indel. The v3.0 SBS and DBS catalogues are GRCh37 only, so with
  `cosmic_version = "3.0"`, `NULL` compares samples recorded as hg38 to
  them, with a message. Default `NULL`.

- cosmic_version:

  COSMIC version to compare against: `"latest"`, `"3.0"` or `"3.6"`
  (also given as the number `3.6` or as `"v3.6"`). `"latest"` uses the
  newest version that has a catalogue for the sample type, modality and
  build, which is v3.6 for every catalogue musicatk ships. Use `"3.0"`
  to reproduce results from musicatk 2.7.15 and earlier, which compared
  against v3.0 (GRCh37) only. A version without a matching catalogue is
  an error listing the catalogues musicatk ships; there is no fallback
  to another version or build. Default `"latest"`.

## Value

Returns the comparisons. Its `"cosmic_catalogue"` attribute is the name
of the COSMIC data object compared against, such as
`"cosmic_v3_6_sbs_sigs_grch37"`, and a message names its version,
modality, sample type and build.

## See also

[`cosmic_v3_6_sbs_sigs_grch37`](https://campbio.github.io/musicatk/reference/cosmic_v3_6_sbs_sigs_grch37.md)
and the other COSMIC signature objects.

## Examples

``` r
data(res)
# Compare to the catalogue for the samples' recorded build, hg38
compare_cosmic_v3(res,
  model_id = "res", modality = "SBS96",
  sample_type = "genome", threshold = 0.8
)
#> Comparing to COSMIC v3.6 SBS96 genome signatures (GRCh38).

#>      cosine x_sig_index y_sig_index x_sig_name y_sig_name
#> 9 0.9202699           3           8 Signature3      SBS7b
#> 8 0.9147871           3           7 Signature3      SBS7a
#> 1 0.8904615           2           4 Signature2       SBS4
#> 6 0.8762169           2          88 Signature2     SBS100
#> 7 0.8364096           2         101 Signature2     SBS113
#> 5 0.8301385           2          83 Signature2      SBS95
#> 2 0.8206294           2          47 Signature2      SBS38
#> 3 0.8157264           2          56 Signature2      SBS45
#> 4 0.8103407           2          82 Signature2      SBS94
```
