# API stability

acir is at version 0.x. What that means for a user:

- Numerical comparisons are defined by `inst/evidence/register.csv`.
  Each row names the quantity, its reference and the comparison
  tolerance. References include outputs from MATLAB harnesses adapted
  from the method authors’ scripts, source-derived runs, independent
  transcriptions and analytic identities. Agreement within the recorded
  tolerances applies to the cases listed in the register. Numerical
  results may change between releases, and a change to a registered
  value is announced in `NEWS.md` with its register row.
- The public interface may still change before 1.0: argument names, the
  shape of returned objects, and the names of the model coefficient
  functions. Every such change is announced in `NEWS.md` under a
  “Breaking changes” heading, with the old form kept working for one
  minor version where that is possible.
- From 1.0, the interface follows semantic versioning: breaking changes
  only at a major version, with a deprecation period.

Bugs and numerical disagreements:
<https://github.com/biometryhub/acir/issues>.
