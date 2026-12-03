# acir: Assimilative Causal Inference for Conditional Gaussian Systems

Implements assimilative causal inference (ACI) for conditional Gaussian
nonlinear systems (CGNS). Reconstructs unobserved variables from a
supplied stochastic model and observations, and measures how later
observations change the reconstructed distribution. Provides filtering
and smoothing based on closed-form CGNS equations, lag tables, online
smoothing, conditional ACI and forward causal influence ranges, with
benchmark models from the reference 'MATLAB' codebase. Based on Andreou,
Chen & Bollt (2026)
[doi:10.1038/s41467-026-68568-0](https://doi.org/10.1038/s41467-026-68568-0)
, with the causal influence range of Andreou & Chen (2026)
[doi:10.48550/arXiv.2510.21889](https://doi.org/10.48550/arXiv.2510.21889)
and the adaptive online smoother of Andreou, Chen & Li (2026)
[doi:10.1007/s00332-026-10271-x](https://doi.org/10.1007/s00332-026-10271-x)
.

## Details

Start with
[`vignette("vignette-1-intro")`](https://biometryhub.github.io/acir/articles/vignette-1-intro.md)
for a complete workflow.
[`vignette("vignette-2-advanced")`](https://biometryhub.github.io/acir/articles/vignette-2-advanced.md)
explains model assumptions, numerical settings and result fields.
[`vignette("vignette-3-matlab")`](https://biometryhub.github.io/acir/articles/vignette-3-matlab.md)
documents the reference comparisons, compatibility choices and their
evidence.

## See also

Useful links:

- <https://github.com/biometryhub/acir>

- <https://biometryhub.github.io/acir/>

- Report bugs at <https://github.com/biometryhub/acir/issues>

## Author

**Maintainer**: Aidan Moller <aidan.moller@adelaide.edu.au> \[copyright
holder\]

Authors:

- Max Moldovan ([ORCID](https://orcid.org/0000-0001-9680-8474))
  \[copyright holder\]

Other contributors:

- Marios Andreou (Author and copyright holder of the MIT-licensed
  reference MATLAB implementation 'ACI_code', against which this package
  is verified and from which parts of its numerical core derive; see
  inst/COPYRIGHTS) \[copyright holder\]
