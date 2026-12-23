# 0007. Fit MOTIVE with a Stan model compiled into musicatk through rstantools

- **Status:** Accepted
- **Date:** 2026-12-23
- **Deciders:** Joshua D. Campbell (maintainer), 2026-12-23 (#312)

## Context

MOTIVE, a Bayesian model of mutational signatures fitted jointly on
several modalities, is written in Stan, and musicatk's *Bioinformatics*
paper needs it in the package. ADR 0006 added the classes that hold its
results; this ADR is about how musicatk runs Stan.

Constraints:

- Bioconductor accepts only dependencies from CRAN and Bioconductor,
  including Suggests.
- Users shouldn't need a separate Stan installation or a C++ toolchain at
  run time.
- musicatk is pure R today: no `src/`, no compilation. Every install would
  pay any build cost, including for users who never fit MOTIVE.
- Compiling the model takes about 20 s and a 2.7 GB memory peak (measured
  with rstan 2.32.7, StanHeaders 2.39.1), a few minutes on a Bioconductor
  builder.
- CI pins BH to 1.90.0-1 for now (#311), because BH 1.93 breaks
  BiocParallel's source build.
- Nine Bioconductor software packages already ship a Stan model compiled
  through rstantools (BASiCStan, cellmig, ClustIRR, decemedip, decontX,
  IgGeneUsage, MetaboDynamics, ppcseq, scMET), with the same LinkingTo
  set. decontX is from this lab.

## Decision

We will compile the MOTIVE Stan model into musicatk with rstantools.

- The model is `inst/stan/motive.stan`. `rstantools::use_rstan()` and
  `rstan_config()` generate `src/`, `R/stanmodels.R` and the configure
  scripts, and the model is built when the package is installed.
- DESCRIPTION gains Imports `rstan`, `rstantools`, `RcppParallel`, `Rcpp`;
  LinkingTo `BH`, `Rcpp`, `RcppEigen`, `RcppParallel`, `rstan`,
  `StanHeaders`; `SystemRequirements: GNU make`; `Biarch: true`.
- It also gains Imports `posterior` (R-hat, ESS) and `clue`
  (`solve_LSAP()`, one-to-one signature matching). Both are on CRAN. `posterior`
  is already installed with rstan (rstan imports loo, which imports
  posterior), and `clue` is small (it imports only `cluster`, already in
  musicatk's Imports, and base packages).
- Inference runs through rstan: NUTS (`sampling()`) and variational
  inference (`vb()`).

## Consequences

- MOTIVE runs anywhere musicatk installs, with no extra setup.
- musicatk becomes a compiled package. Every install compiles the model:
  slower installs, about 3 GB of memory during the build, and a C++
  toolchain for source installs. Binary builds (Bioconductor's macOS and
  Windows) hide this from most users.
- `R CMD check` reports a larger installed size, an expected NOTE.
- Contributors need a toolchain; `load_all()` and `make docs` compile
  `src/` on first use. AGENTS.md changes accordingly.
- BH becomes a build dependency. musicatk needs BH >= 1.66, which the CI
  pin (#311) satisfies; removing that pin should be checked against the
  Stan build too.
- rstan follows Stan's releases slowly. Features newer than the Stan
  version rstan ships (2.32 today) can't be used in the model. A move to
  another interface, such as cmdstanr if it reaches CRAN, would need a new
  ADR; the stored results don't depend on the engine (ADR 0006).
- rstan's `optimizing()` has no Jacobian option, so a posterior mode on
  the unconstrained scale isn't available; MAP is left out of `motive()`
  for now.
- Follow-ups: MOTET's fitting function can add its own model to
  `inst/stan/` with no further build change.

## Alternatives considered

- **A companion package (for example musicatkStan) holding the model.**
  Keeps musicatk pure R and installs fast, but means two packages to
  release and keep in step, a model that the main package can't use
  without a soft dependency, and a second Bioconductor submission.
- **cmdstanr.** Compiles models at run time against a user's CmdStan
  installation, and supports newer Stan features. Not on CRAN, so
  Bioconductor won't accept it, even in Suggests, and users would have to
  install CmdStan and a toolchain themselves.
- **instantiate** (CRAN): pre-compiles models into a package, but runs
  them through cmdstanr, with the same problem.
- **Rewriting the model in TMB, nimble or plain R.** Avoids Stan but needs
  a second implementation of the paper's model to validate, and loses
  Stan's NUTS and ADVI.
