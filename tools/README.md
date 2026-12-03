# Reference results and their sources

The [evidence register](../inst/evidence/register.csv) gives the comparator
and tolerance for each registered quantity. The [validation guide](../inst/validation/README.md)
explains the evidence classes. The [MATLAB harnesses](oracle/), [saved parity
reports](oracle/parity/reports/), [fixture generators](fixtures/) and
[package fixtures](../tests/testthat/fixtures/oracles/) are kept with the code.
The [provenance check](oracle/check_fixture_provenance.R) compares the shared
CSV files. The [benchmark](bench/) has its own timing baseline.

## Historical records

- The [core specification](https://github.com/biometryhub/acir/blob/6204cf6cbf64b12926c5ed4b14cb7a7def3cc19c/dev/specification.md) records Max Moldovan's original performance budgets.
- The [consolidation rationale](https://github.com/biometryhub/acir/blob/6204cf6cbf64b12926c5ed4b14cb7a7def3cc19c/dev/acir-process-rationale.md) explains the numbered decisions cited in the tests and vignettes.
- The [quantity-to-comparator map](https://github.com/biometryhub/acir/blob/6204cf6cbf64b12926c5ed4b14cb7a7def3cc19c/dev/work/2026-09-08-initial-release-corrections/quantity-to-comparator.md) records how the tests supported the evidence register at that revision.
- The [reserve register](https://github.com/biometryhub/acir/blob/6204cf6cbf64b12926c5ed4b14cb7a7def3cc19c/dev/reserve/DISPOSITIONS.md) locates the deferred code, producers, patch files and their verification limits. It includes the FBCIR material cited in the online smoother.
- The [design records](design/) and [decision ledgers](ledger/) contain earlier numerical analyses, including the [CIR residual table](design/artefacts/2026-08-14_cir_residual_rows.csv) and [its probe](design/artefacts/2026-08-14_reviewer_probe.R). Historical references to `dev/` can be followed in the [archived directory](https://github.com/biometryhub/acir/tree/6204cf6cbf64b12926c5ed4b14cb7a7def3cc19c/dev).
