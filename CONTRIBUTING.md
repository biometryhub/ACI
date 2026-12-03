# Contributing to acir

Describe the problem, the proposed change and how you checked it in the
issue or pull request. For a bug report, include a reproducible example
and your R and package versions. Report vulnerabilities through
[Security](https://biometryhub.github.io/acir/SECURITY.md).

## Numerical changes

Name the quantity, model, input data and reference used for comparison.
Explain any change to a fixture, test or tolerance. For a change to the
numerical core, compare stored results on the same reference records
before and after the change. Investigate differences above the project’s
1e-12 regression threshold. Each comparison with an external reference
has its own tolerance in the [evidence
register](https://biometryhub.github.io/acir/inst/evidence/register.csv).

Record a ported kernel’s source file, function and revision in its
documentation and in [NEWS](https://biometryhub.github.io/acir/NEWS.md).
Add a register row for a new export. Document user-visible changes in
NEWS and identify the register row when a registered result changes. The
[reference tools
guide](https://biometryhub.github.io/acir/tools/README.md) points to
fixtures and their origins.

## Review

Every PR into `main` needs approval from a human code owner who did not
write the change. Reviewers check the affected results and edge cases,
fixture provenance and any changes to the tests or tolerances. Resolve
unexplained reference differences, weakened tests and bypassed checks
before merging.

Report the affected tests and reference comparisons. The package check
(`R CMD check --as-cran`), 85% coverage floor and fixture provenance
check are blocking. Lint findings and benchmark drift are advisory.
