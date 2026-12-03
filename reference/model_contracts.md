# Model and observation contracts

Constructors and coercion helpers for uniformly sampled observations,
general stochastic models, and conditional-Gaussian nonlinear systems.
[`aci_model_from_affine()`](https://biometryhub.github.io/acir/reference/aci_model_from_affine.md)
checks the supplied drifts at a finite set of inputs before constructing
a CGNS representation. Detected violations of affinity are refused, but
the probes do not prove the requirement everywhere. The drifts must be
linear in the hidden state plus terms independent of it.

## See also

[`aci_filter()`](https://biometryhub.github.io/acir/reference/aci_filter.md),
[`stats::simulate()`](https://rdrr.io/r/stats/simulate.html)
