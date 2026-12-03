# acir

[![R-CMD-check](https://github.com/biometryhub/ACI/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/biometryhub/ACI/actions/workflows/R-CMD-check.yaml)
[![Lifecycle:
experimental](https://img.shields.io/badge/lifecycle-experimental-orange.svg)](https://github.com/biometryhub/ACI/blob/main/acir/API_STABILITY.md)
[![Licence:
MIT](https://img.shields.io/badge/licence-MIT-blue.svg)](https://github.com/biometryhub/ACI/blob/main/acir/LICENSE.md)

acir implements assimilative causal inference (ACI) for conditional
Gaussian nonlinear systems. It reconstructs unobserved variables from a
supplied model and observations, then measures how later observations
change that reconstructed distribution. It also estimates the forward
causal influence range, which summarises how far into the future those
observations remain informative. The package consolidates `aci` and
`aciR` into one implementation.

Start with a model specifying the observed and hidden variables, a
complete observation record on an equally spaced time grid, and an
initial Gaussian distribution for the hidden variables. The first
vignette,
[`vignette("vignette-1-intro", package = "acir")`](https://biometryhub.github.io/ACI/articles/vignette-1-intro.md),
explains these inputs and walks through the reconstruction, ACI metric
and influence range.

## Status

Version 0.1.0 marked the original reference-comparison milestone. See
`DESCRIPTION` for the current version.

Maintainer: Aidan Moller. Authors: Aidan Moller and Max Moldovan.

The public interface may still change before 1.0, and every such change
is announced in `NEWS.md`. Numerical results may also change between
releases, and a change to a registered value is announced in `NEWS.md`
with its register row. Details are in `API_STABILITY.md`.

## Installation

From a source checkout of this repository (the package lives in the
`acir/` subdirectory):

``` sh
R CMD INSTALL acir
```

or directly from GitHub:

``` r

# install.packages("remotes")
remotes::install_github("biometryhub/ACI", subdir = "acir")
```

## A first run

This example simulates a dyad, reconstructs its hidden variable, and
plots the ACI metric. It uses the default initial uncertainty, for which
the package issues a warning. The introductory vignette shows how to
specify the initial mean and covariance explicitly.

``` r

library(acir)
model <- aci_dyad_model()
sim <- aci_simulate(model, t_end = 5, dt = 0.005, seed = 1)
fit <- aci(model, sim)
fit
plot(fit)
```

## Reference comparisons

The filter, smoother and total ACI metric are compared with outputs from
MATLAB harnesses adapted from the authors’ scripts for the dyad and
predator-prey systems. The online smoother and influence range have
those comparisons for the dyad record only. Other checks use independent
transcriptions, analytic identities or references derived from source
code. Six registered comparisons use outputs from `aci` 0.0.30.

`inst/evidence/register.csv` names the comparator, evidence class and
tolerance for each checked feature. See `inst/validation/README.md` and
the MATLAB vignette for what each class of evidence establishes.

## Licence

MIT; see `LICENSE` and `inst/COPYRIGHTS` for the notices of the
reference implementations the package is verified against.
