# Discover mutational signatures

Mutational signatures and exposures will be discovered using methods
such as Latent Dirichlet Allocation (lda) or Non-Negative Matrix
Factorization (nmf). These algorithms will deconvolute a matrix of
counts for mutation types in each sample to two matrices: 1) a
"signature" matrix containing the probability of each mutation type in
each sample and 2) an "exposure" matrix containing the estimated counts
for each signature in each sample. Before mutational discovery can be
performed, samples first need to be stored in a
[`musica`](https://campbio.github.io/musicatk/reference/musica-class.md)
object using the
[create_musica_from_variants](https://campbio.github.io/musicatk/reference/create_musica_from_variants.md)
or
[create_musica_from_counts](https://campbio.github.io/musicatk/reference/create_musica_from_counts.md)
function and mutation count tables need to be created using functions
such as
[build_standard_table](https://campbio.github.io/musicatk/reference/build_standard_table.md)
if
[create_musica_from_counts](https://campbio.github.io/musicatk/reference/create_musica_from_counts.md)
was not used.

Samples with no mutations in the count table are left out of the fit and
of the exposures, with a message naming them. At least two samples need
mutations. If `model_id` is already a model in `result_name` and
`modality`, discovery stops with an error before fitting, unless
`overwrite = TRUE`, which replaces that model.

## Usage

``` r
discover_signatures(
  musica,
  modality,
  num_signatures,
  algorithm = "lda",
  result_name = "result",
  model_id = NULL,
  seed = 1,
  nstart = 10,
  par_cores = 1,
  make_copy = FALSE,
  table_name = NULL,
  overwrite = FALSE
)
```

## Arguments

- musica:

  A
  [`musica`](https://campbio.github.io/musicatk/reference/musica-class.md)
  object.

- modality:

  Modality to use for signature discovery. Needs to be the same name
  supplied to the table building functions such as
  [build_standard_table](https://campbio.github.io/musicatk/reference/build_standard_table.md).

- num_signatures:

  Number of signatures to discover.

- algorithm:

  Method to use for mutational signature discovery. One of `"lda"` or
  `"nmf"`. Default `"lda"`.

- result_name:

  Name for result_list entry to save the results to. Default `"result"`.

- model_id:

  Identifier for the result. If `NULL`, will be automatically set to the
  algorithm and number of signatures. Default `NULL`.

- seed:

  Seed to be used for the random number generators in the signature
  discovery algorithms. Default `1`.

- nstart:

  Number of independent random starts used in the mutational signature
  algorithms. Default `10`.

- par_cores:

  Number of parallel cores to use. Only used if `method = "nmf"`.
  Default `1`.

- make_copy:

  If `FALSE`, the inputted
  [`musica`](https://campbio.github.io/musicatk/reference/musica-class.md)
  object is updated and nothing is returned. If `TRUE`, a new
  [`musica`](https://campbio.github.io/musicatk/reference/musica-class.md)
  object is created and returned. Default `FALSE`.

- table_name:

  Use modality instead

- overwrite:

  If `TRUE`, a model already stored at `model_id` in `result_name` and
  `modality` is replaced. If `FALSE`, an existing `model_id` is an
  error. Default `FALSE`.

## Value

Returns nothing or a new
[`musica`](https://campbio.github.io/musicatk/reference/musica-class.md)
object, depending on the `make_copy` parameter.

## Examples

``` r
data(musica)
g <- select_genome("hg38")
build_standard_table(musica, g, "SBS96", overwrite = TRUE)
#> Building count table 'SBS96' from SBS with the SBS96 schema
#> Warning: Overwriting counts table: SBS96
discover_signatures(
  musica = musica, modality = "SBS96",
  num_signatures = 3, algorithm = "lda", seed = 12345, nstart = 1
)
```
