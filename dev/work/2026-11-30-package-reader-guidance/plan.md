# Package documentation plan

## Files and changes

- Source documentation under acir/R/ and paired acir/man/ help: clarify model
  inputs, reconstruction outputs, covariance handling and numerical limits.
- acir/README.md, API_STABILITY.md, SUPPORT.md and description/site metadata:
  align terminology, package scope and help navigation.
- Existing test and fixture-procedure comments: correct explanations of
  numerical settings and reference evidence without changing executable code.
- acir/NEWS.md: append a documentation entry while preserving release history.

The documentation proposal changes 71 package files plus NEWS. It does not
change the vignettes.

## Integration

The vignette PR has merged. Prepare this documentation PR from the integrated
main. Review source/help correspondence, run PR CI and resolve findings before
merge.

## Risks and validation

Preserve statements, strings, examples, test expressions, expected values,
fixtures, evidence records and package version. Static comparisons and exact
patch application have been checked. Source and Rd prose are paired manually.

Local R tests, benchmarks, package build/check and roxygen generation were not
run. New PR CI and review remain pending. CI does not regenerate help, so
manual source/Rd correspondence remains part of review.

The documented numerical limitations remain. Clarifications to the interpretation
of PRs #35 and #37 do not constitute a numerical repair.
