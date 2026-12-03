# Numerical validation of acir

acir records numerical comparisons and behavioural tests in an evidence
register. The kind of reference determines what a comparison establishes:

- MATLAB harnesses adapted from the authors' scripts supply the dyad and
  predator-prey reference outputs. The harnesses generate saved files
  locally. Those files were not distributed by the authors.
- Source-derived references use inputs and calculations from the reference
  scripts. For the scalar ENSO cases, the tests compare `acir` with saved
  results from its predecessor, `aci` 0.0.30, to detect changes since the
  packages were combined. These comparisons use no independently generated
  MATLAB output.
- Independent transcriptions implement equations or script calculations
  separately in R or MATLAB. The `T_C` fixtures were generated in R by
  `tools/fixtures/make-tc-fixtures.R`. They do not establish agreement with
  an execution of the authors' MATLAB script.
- Analytic identities establish relations that follow by construction.
- Agreement between R packages sharing reference files helps locate
  differences, but is not an independent reference.
- Behavioural tests check package requirements, such as rejecting unsupported
  inputs. They do not establish agreement with MATLAB.

The evidence is in three places in this package:

- `inst/evidence/register.csv`: one row per checked feature of the public
  interface, naming the check, what it is checked against, the tolerance class
  and, where applicable, the saved reference file and its hash. A test fails
  the build if an exported function has no row or a row names a fixture whose
  bytes moved.
- `tests/testthat/fixtures/oracles/`: the reference outputs and their
  manifests, compared file by file in the test suite.
- `inst/evidence/gate_liveness.md`: records tests that deliberately violate
  a requirement and confirm that the corresponding check detects it.

Tests also cover short records, one or several hidden variables, covariance
updates that cease to be positive definite, loss of precision on long
records, and agreement between generic and library model calculations.

## Waiver

The following is the historical process decision for version 0.1.0.
Its wording is retained here. The evidence distinctions above describe the
comparisons available to readers.

The scenario-registry and execution-grid formats are waived for this release.

- Reason: the byte-pinned reference oracle above is the stronger evidence for
  a reimplementation, and every capability of the public surface is executed
  by the test suite from the built package under `R CMD check`.
- Version: 0.1.0.
- Owner: Max Moldovan.
