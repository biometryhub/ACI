# Vignette documentation plan

## Files and changes

- acir/vignettes/vignette-1-intro.Rmd: show and interpret the first reconstruction
  before detailed theory; explain inputs and link related examples.
- acir/vignettes/vignette-2-advanced.Rmd: organise advanced choices and diagnostics,
  identify example dependencies and streamed versus retained-table results.
- acir/vignettes/vignette-3-matlab.Rmd: distinguish common comparison settings
  from range settings and link the source evidence behind historical claims.
- acir/NEWS.md: add a documentation entry without changing release history.

## Integration

Review the complete vignette changes and validation together. Merge this PR
before the separate package documentation proposal, then reconcile that proposal
with the merged main branch.

## Risks and validation

Preserve executable examples, mathematical definitions, scientific qualifications,
source attribution and adverse results. Check relative links and interpretation
after moving passages.

Static source comparisons and exact patch application have been checked.
Editorial HTML inspection covers prose and layout without evaluating R output.
Local R tests, benchmarks and package build/check were not run. New PR CI and
review remain pending. Static preservation does not establish numerical accuracy
or successful evaluation of the vignettes.
