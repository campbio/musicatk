# Plot a differential analysis of exposures

`plot_differential_analysis` plots the false discovery rate of each
signature from a table made by
[`exposure_differential_analysis`](https://campbio.github.io/musicatk/reference/exposure_differential_analysis.md),
as \\(-log\_{10}(FDR)\\) bars. The method is read from the table's
columns:

- `"wilcox"`:

  one bar per comparison, labelled `"<Group1> vs <Group2>"`;

- `"kruskal"`:

  one bar per signature;

- `"glm.nb"`:

  one bar per non-reference group, labelled `"<group> vs <reference>"`,
  and one for the ANOVA.

An FDR of zero is plotted at the smallest positive double. NA FDRs
(terms that could not be estimated) are left out with a message.

## Usage

``` r
plot_differential_analysis(
  analysis,
  analysis_type = NULL,
  samp_num = NULL,
  threshold = 0.05
)
```

## Arguments

- analysis:

  A table made by `exposure_differential_analysis`.

- analysis_type:

  Ignored, with a warning. The method is read from `analysis`.

- samp_num:

  Ignored, with a warning.

- threshold:

  The FDR drawn as a dashed line. Default `0.05`.

## Value

A ggplot object.

## Examples

``` r
data("res_annot")
analysis <- exposure_differential_analysis(res_annot,
  model_name = "res_annot",
  annotation = "Tumor_Subtypes", method = "wilcox"
)
plot_differential_analysis(analysis)
```
