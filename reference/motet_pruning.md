# Set the rule that drops unused processes from a MOTET model

Creates the thresholds that
[`motet`](https://campbio.github.io/musicatk/reference/motet.md) uses to
decide which processes are stored. It is usual to fit more processes
than the data support; the ones that aren't needed end up with hardly
any mutations and are left out of the stored model.

## Usage

``` r
motet_pruning(
  min_contribution = 0.05,
  peak_contribution = 0.3,
  min_count = 10,
  min_samples = 1
)
```

## Arguments

- min_contribution:

  Smallest mean share: one number between 0 and 1. Default `0.05`.

- peak_contribution:

  Smallest share in a single sample: one number between 0 and 1. Default
  `0.3`.

- min_count:

  Smallest number of mutations (exposure) of a process in a sample for
  its share there to count towards `peak_contribution`: one number that
  is not negative. Default `10`.

- min_samples:

  Number of samples in which a process must reach `peak_contribution` to
  be kept on its peak alone: one whole number of at least 1. Default
  `1`, which keeps a process confined to a single sample, if it has at
  least `min_count` mutations there. With 2 or more, such a process is
  kept only when another sample supports it. The trade was measured on
  two 15-process fits of about 100 TCGA lung exomes each:
  `min_samples = 1` let one flat single-sample fragment through in each
  fit, and `min_samples = 2` dropped both, but also dropped one cohort's
  genuine single-sample process.

## Value

A list with the entries `min_contribution`, `peak_contribution`,
`min_count` and `min_samples`, to pass to
[`motet`](https://campbio.github.io/musicatk/reference/motet.md).

## Details

The rule is applied to each process in each modality, on the posterior
mean exposures. A process's share is its exposure in a sample divided by
the exposures of all processes in that sample and modality. The process
is kept in the modality when either

- its mean share over all samples is at least `min_contribution`, so it
  is present broadly; or

- its share is at least `peak_contribution` in at least `min_samples`
  samples where it has at least `min_count` mutations, so it matters to
  a few samples.

A process that is kept in no modality is dropped from the model. If no
process passes in a modality, the one with the largest mean share is
kept there, with a warning.

**The thresholds are shares of a modality's own mutations**, not of a
sample's total burden, so a process is judged against the modality it
belongs to and the defaults need not change between exome and genome
data. This is deliberate: about 95 SBS96, so a share of its total would
be a share of its SBS96, and a process that carries most of the DBS78
mutations of a cohort would reach only about 0.02 of it.

**What the defaults are worth.** They were calibrated on two cohorts of
about 100 TCGA lung exomes, fitted at 6, 10 and 15 processes. They are a
starting point, not settled numbers: a process's mean share moves with
the composition of the cohort and with its range of mutation burdens
(across burden quartiles of one cohort a mismatch-repair process went
from 0.24 to 0.03, a factor of 7.5). A process's mean share in a
modality averages about 1/`num_processes`, so above roughly 20 processes
a fixed `min_contribution` of 0.05 is hard to pass and pruning is driven
by the peak half of the rule. Read
[`diagnostics`](https://campbio.github.io/musicatk/reference/diagnostics.md)`()$pruning`
to see where each process fell, and use
[`motet_reprune`](https://campbio.github.io/musicatk/reference/motet_reprune.md)
to try other thresholds without refitting.

`min_count` is a floor in mutations on the peak half only. It is poorly
calibrated for sparse modalities: when the median sample has a handful
of DBS78 or IND83 mutations in total, no single process reaches 10 of
them and the rule falls back on its mean half. A process confined to a
few samples of such a modality then is kept only if its mean share is
high enough, whatever `min_samples` says. Lower `min_count` when judging
such a modality on its peaks matters.

## See also

[`motet`](https://campbio.github.io/musicatk/reference/motet.md),
[`motet_reprune`](https://campbio.github.io/musicatk/reference/motet_reprune.md),
[`motet_priors`](https://campbio.github.io/musicatk/reference/motet_priors.md)

## Examples

``` r
# The default thresholds
motet_pruning()
#> $min_contribution
#> [1] 0.05
#> 
#> $peak_contribution
#> [1] 0.3
#> 
#> $min_count
#> [1] 10
#> 
#> $min_samples
#> [1] 1
#> 
# Keep only processes with at least 10% of the mutations on average, or
# half of them in some sample
motet_pruning(min_contribution = 0.1, peak_contribution = 0.5)
#> $min_contribution
#> [1] 0.1
#> 
#> $peak_contribution
#> [1] 0.5
#> 
#> $min_count
#> [1] 10
#> 
#> $min_samples
#> [1] 1
#> 
# Ask for two samples before a process is kept on its peak alone
motet_pruning(min_samples = 2)
#> $min_contribution
#> [1] 0.05
#> 
#> $peak_contribution
#> [1] 0.3
#> 
#> $min_count
#> [1] 10
#> 
#> $min_samples
#> [1] 2
#> 
# Keep every process
motet_pruning(min_contribution = 0)
#> $min_contribution
#> [1] 0
#> 
#> $peak_contribution
#> [1] 0.3
#> 
#> $min_count
#> [1] 10
#> 
#> $min_samples
#> [1] 1
#> 
```
