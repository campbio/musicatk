# Generate result_grid from musica based on annotation and range of k

Discovers signatures for each number of signatures from `k_start` to
`k_end`, either in all samples or separately in each group of samples
defined by an annotation column.

## Usage

``` r
generate_result_grid(
  musica,
  modality,
  algorithm = "lda",
  annotation = NA,
  k_start,
  k_end,
  result_name = "result_grid",
  n_start = 1,
  seed = NULL,
  par_cores = FALSE,
  verbose = FALSE,
  make_copy = FALSE,
  table_name = NULL
)
```

## Arguments

- musica:

  A
  [`musica`](https://campbio.github.io/musicatk/reference/musica-class.md)
  object.

- modality:

  Modality used for signature discovery

- algorithm:

  Algorithm for signature discovery

- annotation:

  Name of a sample annotation column. Signatures are discovered
  separately in the samples of each of its values; samples with a
  missing value are left out. If `NA`, all samples are used together.
  Default `NA`.

- k_start:

  Lower range of number of signatures for discovery

- k_end:

  Upper range of number of signatures for discovery

- result_name:

  Name for result_list entry to save the results to. Default
  `"result_grid"`.

- n_start:

  Number of times to discover signatures and compare based on posterior
  loglikihood

- seed:

  Seed to use for reproducible results, set to null to disable

- par_cores:

  Number of parallel cores to use (NMF only)

- verbose:

  Whether to output loop iterations

- make_copy:

  If `FALSE`, the inputted
  [`musica`](https://campbio.github.io/musicatk/reference/musica-class.md)
  object is updated and nothing is returned. If `TRUE`, a new
  [`musica`](https://campbio.github.io/musicatk/reference/musica-class.md)
  object is created and returned. Default `FALSE`.

- table_name:

  Use modality instead

## Value

Returns nothing or a new
[`musica`](https://campbio.github.io/musicatk/reference/musica-class.md)
object, depending on the `make_copy` parameter.

## Details

Models are stored in `result_name` as `<algorithm><k>`, for example
`lda3`, or with an annotation as `<algorithm><k>_<group>`, for example
`lda3_Lung`. If a name is already used, for example by an earlier run,
`.1`, `.2`, and so on is added to it, and earlier models are kept.

Each model's
[`metrics()`](https://campbio.github.io/musicatk/reference/metrics.md)
holds a `reconstruction_error`: for each sample, the mean over motifs of
the squared difference between the observed and reconstructed counts,
then the mean of the squares of those per-sample values. It is on the
scale of squared counts, so it is not comparable with the reconstruction
error of
[compare_k_vals](https://campbio.github.io/musicatk/reference/compare_k_vals.md).

## Examples

``` r
data(musica_sbs96)
grid <- generate_result_grid(musica_sbs96, "SBS96", "lda",
  k_start = 2,
  k_end = 5
)
```
