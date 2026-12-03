# Getting help with acir

## Guides and function help

To read an article, run its command in R.

- *Assimilative causal inference (ACI) in R* walks the whole workflow on
  a worked example.
  [`vignette("vignette-1-intro", package = "acir")`](https://biometryhub.github.io/acir/articles/vignette-1-intro.md)
- *The closed-form ACI engine* explains how to write a model, choose
  filter, smoother and online smoother arguments, and interpret their
  outputs.
  [`vignette("vignette-2-advanced", package = "acir")`](https://biometryhub.github.io/acir/articles/vignette-2-advanced.md)
- *Reproducing the reference MATLAB codebase* explains comparison
  settings, differences from the reference scripts and the available
  evidence.
  [`vignette("vignette-3-matlab", package = "acir")`](https://biometryhub.github.io/acir/articles/vignette-3-matlab.md)

See [`?aci`](https://biometryhub.github.io/acir/reference/aci.md) for
reconstruction and information values, or
[`?aci_range`](https://biometryhub.github.io/acir/reference/aci_range.md)
for influence ranges.

## Asking a question

Open an issue at <https://github.com/biometryhub/acir/issues>.

A question about a result is easiest to answer with the model, the
parameters and the observed output. A short reproducible example is
ideal, and
[`aci_simulate()`](https://biometryhub.github.io/acir/reference/aci_simulate.md)
takes a `seed`, so a simulated case can be made reproducible in one
line.

## Reporting a numerical disagreement

The issue tracker offers a template for numerical disagreements.

Please include the system, the parameters, the quantity that disagrees,
and the size of the disagreement. If you have compared against another
implementation, say which one and at what settings. Different initial
distributions, grids or integration conventions can produce different
results, so include those choices in the report.

`inst/evidence/register.csv` names each comparison’s reference and
tolerance. The references have different origins. See
`inst/validation/README.md` for their scope. `tools/oracle/parity/` in
the repository holds the comparison harnesses and associated records.

## Reporting a defect

Report defects through the same issue tracker, with the output of
[`sessionInfo()`](https://rdrr.io/r/utils/sessionInfo.html), the call
that produced the problem, and what you expected instead.
