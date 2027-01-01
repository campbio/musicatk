# Object that contains information for a full benchmarking analysis where multiple predictions may be benchmarked

Object that contains information for a full benchmarking analysis where
multiple predictions may be benchmarked

## Slots

- `ground_truth`:

  A
  [`musica`](https://campbio.github.io/musicatk/reference/musica-class.md)
  object containing the true signatures and exposures.

- `method_view_summary`:

  A data.frame summarizing each benchmark run, with one row per run. See
  [method_view_summary](https://campbio.github.io/musicatk/reference/method_view_summary.md).

- `sig_view_summary`:

  A data.frame summarizing each true signature across all benchmark
  runs, with one row per signature. See
  [sig_view_summary](https://campbio.github.io/musicatk/reference/sig_view_summary.md).

- `indv_benchmarks`:

  A list of
  [`single_benchmark`](https://campbio.github.io/musicatk/reference/single_benchmark-class.md)
  objects, each containing information from a single benchmark run.
