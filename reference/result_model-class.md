# Object that contains results for a single model

Object that contains results for a single model

## Slots

- `signatures`:

  A matrix of signatures by mutational motifs

- `exposures`:

  A matrix of samples by signature weights

- `num_signatures`:

  Number of signatures in the model

- `other_parameters`:

  Parameters relevant to the model

- `credible_intervals`:

  Credible intervals for parameters

- `metrics`:

  Performance metrics for the model

- `umap`:

  List of umap data.frames for plotting and analysis

- `model_id`:

  Model identifier

- `modality`:

  Modality of result (SBS96, DBS78, IND83)
