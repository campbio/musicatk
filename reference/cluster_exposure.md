# Perform clustering analysis from a musica result object

Proportional sample exposures will be used as input to perform
clustering.

## Usage

``` r
cluster_exposure(
  musica,
  model_name,
  modality = "SBS96",
  result_name = "result",
  nclust,
  proportional = TRUE,
  method = "kmeans",
  dis.method = "euclidean",
  hc.method = "ward.D",
  clara.samples = 5,
  iter.max = NULL,
  tol = 1e-15,
  nstart = 10,
  seed = 1
)
```

## Arguments

- musica:

  A
  [`musica`](https://campbio.github.io/musicatk/reference/musica-class.md)
  object containing a mutational discovery or prediction.

- model_name:

  The name of the desired model.

- modality:

  The modality of the model. Must be "SBS96", "DBS78", or "IND83".
  Default `"SBS96"`.

- result_name:

  Name of the result list entry containing desired model. Default
  `"result"`.

- nclust:

  Pre-defined number of clusters.

- proportional:

  Logical, indicating if proportional exposure (default) will be used
  for clustering.

- method:

  Clustering algorithms. Options are "kmeans" (K-means, with
  [kmeans](https://rdrr.io/r/stats/kmeans.html), seeded by `seed`),
  "fanny" (fuzzy clustering, with
  [fanny](https://rdrr.io/pkg/cluster/man/fanny.html)), "hkmeans"
  (hybrid of hierarchical K-means), "hclust" (hierarchical clustering),
  "pam" (PAM), and "clara" (Clara).

- dis.method:

  Methods to calculate dissimilarity matrix. Options are "euclidean"
  (default), "manhattan", "jaccard", "cosine" (1 - cosine similarity),
  and "canberra". "kmeans" accepts only "euclidean", "hkmeans" accepts
  "euclidean", "manhattan" and "canberra", and "clara" accepts
  "euclidean" and "manhattan"
  ([clara](https://rdrr.io/pkg/cluster/man/clara.html)'s "jaccard" can
  crash R).

- hc.method:

  Methods to perform hierarchical clustering. Options are "ward.D"
  (default), "ward.D2", "single", "complete", "average", "mcquitty",
  "median", and "centroid".

- clara.samples:

  Number of samples to be drawn from dataset. Only used when "clara" is
  selected. Default is 5.

- iter.max:

  Maximum number of iterations, for "kmeans", "hkmeans" and "fanny".
  Default `NULL` uses 10 for "kmeans" and "hkmeans" and 500 for "fanny".

- tol:

  Tolerance for convergence, for "fanny" only.

- nstart:

  Number of random starts, for "kmeans" only. Default `10`.

- seed:

  Seed for the random starts of "kmeans", so the clusters are the same
  each time; the caller's random number state is left unchanged. `NULL`
  uses the caller's random number state. Default `1`.

## Value

A one-column data frame with sample IDs as row names and cluster number
for each sample.

## See also

[kmeans](https://rdrr.io/r/stats/kmeans.html)

## Examples

``` r
set.seed(123)
data(res_annot)
clust_out <- cluster_exposure(res_annot, model_name = "res_annot",
nclust = 2)
```
