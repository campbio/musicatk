# Plots for helping decide number of clusters

To help decide the number of cluster, three different methods are
provided: total within cluster sum of squares, average silhouette
coefficient, and gap statistics.

## Usage

``` r
k_select(
  musica,
  model_name,
  modality = "SBS96",
  result_name = "result",
  method = "wss",
  clust.method = "kmeans",
  n = 10,
  proportional = TRUE,
  seed = 1,
  dis.method = "euclidean",
  hc.method = "ward.D"
)
```

## Arguments

- musica:

  A
  [`musica`](https://campbio.github.io/musicatk/reference/musica-class.md)
  object containing a mutational discovery or prediction. A
  two-dimensional UMAP has to be stored in this object.

- model_name:

  The name of the desired model.

- modality:

  The modality of the model. Must be "SBS96", "DBS78", or "IND83".
  Default `"SBS96"`.

- result_name:

  Name of the result list entry containing desired model. Default
  `"result"`.

- method:

  A single character string indicating which statistic to use for plot.
  Options are "wss" (total within cluster sum of squares), "silhouette"
  (average silhouette coefficient), and "gap_stat" (gap statistic).
  Default is "wss".

- clust.method:

  A character string indicating clustering method. Options are "kmeans"
  (default), "fanny", "hkmeans", "hclust" (hierarchical clustering),
  "pam", and "clara". The samples are clustered as
  [`cluster_exposure`](https://campbio.github.io/musicatk/reference/cluster_exposure.md)
  clusters them, with its default settings for the other arguments.

- n:

  An integer indicating maximum number of clusters to test. Default
  is 10. It is lowered, with a message, to the number of samples minus
  one, or for "fanny" to half the number of samples minus one. At least
  three samples (six for "fanny") are needed.

- proportional:

  Logical, indicating if proportional exposure (default) will be used
  for clustering.

- seed:

  Seed for the random steps (k-means starts, and the bootstrap of
  "gap_stat"), so the plot is the same each time; the caller's random
  number state is left unchanged. `NULL` uses the caller's random number
  state. Default `1`.

- dis.method:

  Method to calculate the dissimilarity between samples, as in
  [`cluster_exposure`](https://campbio.github.io/musicatk/reference/cluster_exposure.md).
  Options are "euclidean" (default), "manhattan", "jaccard", "cosine"
  (1 - cosine similarity), and "canberra". "kmeans" accepts only
  "euclidean", "hkmeans" accepts "euclidean", "manhattan" and
  "canberra", and "clara" accepts "euclidean" and "manhattan". "wss" and
  "silhouette" are computed from this dissimilarity (for "hkmeans", with
  [dist](https://rdrr.io/r/stats/dist.html), as
  [hkmeans](https://rpkgs.datanovia.com/factoextra/reference/hkmeans.html)
  uses). "gap_stat" clusters with it, but
  [clusGap](https://rdrr.io/pkg/cluster/man/clusGap.html) measures the
  spread within clusters with Euclidean distance. With "gap_stat",
  "fanny" also clusters the data
  [clusGap](https://rdrr.io/pkg/cluster/man/clusGap.html) simulates, and
  may warn that it has not converged on some of it.

- hc.method:

  Method of hierarchical clustering, for "hclust" and "hkmeans", as in
  [`cluster_exposure`](https://campbio.github.io/musicatk/reference/cluster_exposure.md).
  Options are "ward.D" (default), "ward.D2", "single", "complete",
  "average", "mcquitty", "median", and "centroid".

## Value

A ggplot object.

## See also

[fviz_nbclust](https://rpkgs.datanovia.com/factoextra/reference/fviz_nbclust.html)

## Examples

``` r
data(res_annot)
set.seed(123)
# Make an elbow plot
k_select(res_annot, model_name = "res_annot", method = "wss", n = 6)

# Plot average silhouette coefficient against number of clusters
k_select(res_annot, model_name = "res_annot", method = "silhouette", n = 6)

# Plot gap statistics against number of clusters
k_select(res_annot, model_name = "res_annot", method = "gap_stat", n = 6)

# Choose k for hierarchical clustering on 1 - cosine similarity
k_select(res_annot, model_name = "res_annot", method = "silhouette",
  clust.method = "hclust", dis.method = "cosine", n = 6)
```
