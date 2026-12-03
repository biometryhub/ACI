# Assimilative causal inference

Runs the filter and smoother for a model and observed record and scores
each time by the relative entropy of the smoother from the filter. By
default, `aci()` uses
[`aci_smoother()`](https://biometryhub.github.io/acir/reference/aci_smoother.md),
which numerically integrates the backward smoothing equations, including
the correlated-noise correction, independently of `keep`.
[`lag_table()`](https://biometryhub.github.io/acir/reference/lag_table.md)
and `aci(table = ...)` instead use the online Theorem 3 smoother with
the complete record. Their values at lag zero can therefore differ from
default ACI at a finite time step.

## Usage

``` r
aci(
  model,
  obs,
  engine = c("auto", "cgns"),
  conditional = NULL,
  table = NULL,
  keep = c("paths", "table", "none"),
  decompose = TRUE,
  init = NULL,
  stepper = c("explicit", "implicit"),
  nsub = 1L,
  regularize = NULL,
  loglik = TRUE,
  ...
)
```

## Arguments

- model:

  A `cgns_model` object.

- obs:

  An observed trajectory, or anything
  [`as_obs()`](https://biometryhub.github.io/acir/reference/as_obs.md)
  accepts.

- engine:

  One of `"auto"` or `"cgns"`; `"auto"` selects the closed-form engine
  for a conditional-Gaussian model.

- conditional:

  Optional `aci_conditional_spec`; see
  [`aci_conditional()`](https://biometryhub.github.io/acir/reference/aci_conditional.md).

- table:

  Optional precomputed `lag_table`, whose online diagonal is used in
  place of the default smoother. The table fixes `stepper`, `nsub` and
  `regularize` when
  [`lag_table()`](https://biometryhub.github.io/acir/reference/lag_table.md)
  builds it, so supplying any of them with `table` is an error; give
  them to
  [`lag_table()`](https://biometryhub.github.io/acir/reference/lag_table.md).

- keep:

  One of `"paths"`, `"table"` or `"none"`, selecting which objects are
  retained on the result. It does not select a smoother.

- decompose:

  `TRUE` to retain the signal and dispersion parts.

- init:

  Optional list with the Gaussian prior's initial hidden `mean` and
  `cov`, describing the state estimate and its uncertainty before
  assimilation. Any other entry is an error, except `source`, which a
  stored `meta$init` carries.

- stepper:

  Either `"explicit"` or `"implicit"`.

- nsub:

  Positive whole number of sub-steps taken per observation.

- regularize:

  Covariance adjustment setting. See
  [`aci_filter()`](https://biometryhub.github.io/acir/reference/aci_filter.md).
  `"none"` stops when a covariance fails the numerical checks. `"floor"`
  allows covariance adjustments so that the calculation can continue.
  One record covers the filter, smoother and any table this call builds,
  and is returned in `meta$regularization`. An adjustment does not
  establish the accuracy of the reconstruction or information score.
  Large finite values obtained after an adjustment require
  investigation.

- loglik:

  `TRUE` (the default) accumulates the predictive log-likelihood on the
  internal filter, where `keep = "paths"` exposes it as
  `paths$filter$meta$loglik`. ACI itself never uses it, so `FALSE` skips
  that work and leaves `paths$filter$meta$loglik` `NULL`; every ACI
  quantity is unchanged.

- ...:

  Must be empty; unused arguments are an error.

## Value

An object of class `aci_result` with observation times `t` and ACI
values `aci` in nats. With `decompose = TRUE`, `signal` and `dispersion`
give the contributions from differences in means and covariances. Its
`meta` records `stepper` and `nsub`, the integration settings the filter
and smoother ran under (`"explicit"` and `1L` for a result built on a
reused table, which is what
[`lag_table()`](https://biometryhub.github.io/acir/reference/lag_table.md)
admits), beside `engine`, `smoother_scheme` and `regularization`.
[`aci_range()`](https://biometryhub.github.io/acir/reference/aci_range.md)
reads those two fields when the result kept no paths; see its help for
what it then reports.

## Details

ACI is measured under the model, prior and observation record supplied
to it. The prior specifies initial uncertainty about the hidden state
before assimilation. ACI scores how much the later observations change
the reconstructed mean and covariance. Each value is in nats, the
information units obtained with natural logarithms. Summing the values
and multiplying by the time step gives an integrated value in nats times
model time. A positive value alone is not an empirically identified
causal effect, an intervention effect or a significance statement.
Numerical error can also produce a positive value. On a structurally
independent Brownian null (`dx = dW1`, `dy = dW2`, uncoupled in both
directions) with prior variance 1, one observed interval of length `dt`,
the observed path `x(t) = 2t`, the explicit stepper at `nsub = 1` and
`regularize = "none"`, the default backward smoother returns 1.0135e-4
nats at `dt = 0.1` and 2.4419e-8 at `dt = 0.0125`. The same null returns
much larger values at a step that is coarse against the prior and
process variance scales: at prior variance 0.1 and `dt = 0.07` it
returns 1.4660115 nats, which `nsub = 20` reduces to 0.0140779. Every
one of those runs is positive definite and finite and needs no
covariance adjustment, so finite, positive-definite output does not
certify that the time step resolved the problem.

A larger `nsub` does not take that null's value to 0; see the section
"Sub-steps and steppers" in
[`aci_filter()`](https://biometryhub.github.io/acir/reference/aci_filter.md).

## See also

[`aci_model()`](https://biometryhub.github.io/acir/reference/aci_model.md)
for model requirements,
[`aci_metric()`](https://biometryhub.github.io/acir/reference/aci_metric.md)
for the metric, and
[`aci_range()`](https://biometryhub.github.io/acir/reference/aci_range.md)
and
[`lag_table()`](https://biometryhub.github.io/acir/reference/lag_table.md)
for influence ranges. The [introductory
vignette](https://biometryhub.github.io/acir/doc/vignette-1-intro.md)
gives a worked example from model and observations to reconstruction,
ACI and influence range.

## Examples

``` r
m <- aci_dyad_model()
sim <- simulate(m, seed = 1, t_end = 2, dt = 0.01)
ob <- as_obs(sim)
a <- aci(m, ob)
#> Warning: No init$cov supplied; using a diffuse prior. Its opening steps are prior-dominated; a prior far wider than the hidden state's own scale can also destabilise the explicit step, which is a refusal rather than a window to discard.
a
#> <aci_result> engine = cgns | peak ACI = 2.523 at t = 0.03
```
