# Compare exposures of annotated samples

`exposure_differential_analysis` is used to run differential analysis on
the signature exposures of annotated samples.

## Usage

``` r
exposure_differential_analysis(
  musica,
  model_name,
  annotation,
  modality = "SBS96",
  result_name = "result",
  method = c("wilcox", "kruskal", "glm.nb"),
  group1 = NULL,
  group2 = NULL,
  ...
)
```

## Arguments

- musica:

  A
  [`musica`](https://campbio.github.io/musicatk/reference/musica-class.md)
  object.

- model_name:

  The name of the model.

- annotation:

  Column in the sample_annotations table of the
  [`musica`](https://campbio.github.io/musicatk/reference/musica-class.md)
  object

- modality:

  The modality. Must be "SBS96", "DBS78", or "IND83". Default `"SBS96"`.

- result_name:

  Name of the result list entry. Default `"result"`.

- method:

  Any method in `c("wilcox", "kruskal", "glm.nb")` used to perform
  differential analysis on signature exposures. For `"glm.nb"`, the
  first level of `annotation` (the first in sorted order for a character
  column) is the reference group.

- group1:

  Character vector or factor used in the Wilcox test. Elements in
  `group1` are compared to elements in `group2`. This is required for
  `annotation` with more than 2 levels; with 2 levels, or for other
  methods, it is ignored with a message. Each pair must compare two
  different groups and be given once, in either order. Default `NULL`.

- group2:

  Character vector or factor used in the Wilcox test. Elements in
  `group2` are compared to elements in `group1`. This is required for
  `annotation` with more than 2 levels. Default `NULL`.

- ...:

  Additional arguments to be passed to the chosen method

## Value

A data frame whose columns depend on the method. P-values are adjusted
with the Benjamini-Hochberg method (`fdr` columns).

- `"wilcox"`:

  One row per signature and comparison, with columns `Signature`,
  `Group1`, `Group2`, `p-value` and `fdr`. The FDR is adjusted within
  each comparison, across signatures.

- `"kruskal"`:

  One row per signature, with columns `K-W chi-squared`, `df`, `p-value`
  and `fdr`.

- `"glm.nb"`:

  One row per signature. `Intercept(coef)`, `Intercept(Std. Error)`,
  `Intercept(z)` and `Intercept(Pr(>|z|))` describe the reference group.
  For each other group, `<group>(coef)` is its log fold change against
  the reference, with `<group>(Std. Error)`, `<group>(z)`,
  `<group>(Pr(>|z|))` and `<group>(fdr)`, adjusted across signatures.
  `ANOVA(Pr(>Chi))` and `ANOVA(fdr)` test the annotation as a whole. The
  reference group's name is stored in the `"reference"` attribute.

## Examples

``` r
data("res_annot")
exposure_differential_analysis(res_annot,
  model_name = "res_annot",
  annotation = "Tumor_Subtypes", method = "wilcox"
)
#>    Signature Group1 Group2     p-value        fdr
#> 1 Signature1   Lung   Skin 0.048484848 0.07272727
#> 2 Signature2   Lung   Skin 0.214141414 0.21414141
#> 3 Signature3   Lung   Skin 0.004040404 0.01212121
```
