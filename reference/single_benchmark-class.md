# Object that contains information for an individual benchmark run

Object that contains information for an individual benchmark run

## Slots

- `initial_pred`:

  The initial prediction

- `intermediate_pred`:

  The intermediate prediction, after duplicates are corrected, but
  before composites are corrected

- `final_pred`:

  The final prediction

- `initial_comparison`:

  The initial comparison between predicted and true signatures

- `intermediate_comparison`:

  The intermediate comparison between predicted and true signatures

- `final_comparison`:

  The final comparison between predicted and true signatures

- `single_summary`:

  A one-row data.frame summarizing the benchmark run

- `method_id`:

  An identifier for the benchmark run

- `threshold`:

  Cosine similarity cutoff for comparing predicted and true signatures

- `adjustment_threshold`:

  Cosine similarity value of high confidence. Comparisons that meet this
  cutoff are assumed to be likely, while those that fall below the
  cutoff will be disregarded if the predicted signature is already
  captured above the threshold.

- `description`:

  Further details about the prediction being benchmarked.
