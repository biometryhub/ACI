# Data assimilation filter

Reconstructs the hidden state using observations through each time. The
numerical reconstruction is represented by a Gaussian mean and
covariance. The closed-form method is used for a `cgns_model`. A general
`stochastic_model` is out of scope in this release.

## Usage

``` r
aci_filter(model, obs, ...)

# S3 method for class 'cgns_model'
aci_filter(
  model,
  obs,
  init = NULL,
  conditional = NULL,
  stepper = c("explicit", "implicit"),
  nsub = 1L,
  regularize = NULL,
  loglik = TRUE,
  ...
)

# S3 method for class 'stochastic_model'
aci_filter(model, obs, ...)
```

## Arguments

- model:

  A `cgns_model` or `stochastic_model` object.

- obs:

  An observed trajectory, or anything
  [`as_obs()`](https://biometryhub.github.io/acir/reference/as_obs.md)
  accepts.

- ...:

  Arguments passed to methods.

- init:

  Initial Gaussian prior for the hidden state at the first observation
  time: a list with a mean vector `mean` and positive-definite
  covariance matrix `cov`. These describe the assumed starting values
  and uncertainty. Omitting `mean` uses zero. Omitting `cov` uses the
  package's default initial covariance and warns. Other entries are
  errors, except `source`, which is carried by a stored `meta$init`.

- conditional:

  Optional `aci_conditional_spec` selecting a conditional ACI reduction;
  see
  [`aci_conditional()`](https://biometryhub.github.io/acir/reference/aci_conditional.md).

- stepper:

  Either `"explicit"` or `"implicit"`. The implicit covariance update is
  designed to preserve positive definiteness when its solves are
  nonsingular. See "Sub-steps and steppers" above.

- nsub:

  Positive whole number of sub-steps taken per observation.

- regularize:

  How to handle a computed covariance that is not positive definite
  (that is, has a non-positive eigenvalue). `NULL` reads the session
  option `aci.regularize`. When unset, the default is `"none"`. `"none"`
  stops with `aci_error_covariance_not_spd`, naming the affected
  calculation, grid index and time. `"floor"` uses
  [`spd_floor()`](https://biometryhub.github.io/acir/reference/spd_floor.md)
  to adjust a finite covariance by raising eigenvalues below a small
  positive threshold. Non-finite covariances can still cause the
  calculation to stop. Adjustments are recorded in
  `meta$regularization`: `policy` records the setting, `fired` says
  whether adjustments occurred, `n_events` counts them, and `sites`
  records where. One `aci_warn_regularized` per call identifies the
  first adjustment. This changes the computed uncertainty and does not
  establish accuracy. A large ACI value after an adjustment is not by
  itself evidence of a strong influence. The observation-noise Gram
  `gxx` is the covariance per unit time of the process noise in the
  observed dynamics, `Sx1 %*% t(Sx1) + Sx2 %*% t(Sx2)`. It is not
  additional sensor-error covariance. A reciprocal condition number
  below 1e-12 at an interval start raises `aci_error_gram_path`, a
  subclass of `aci_error_gram`, naming the grid index, the time and the
  `rcond`; that check runs before covariance adjustments, so
  `regularize = "floor"` does not bypass it. It tests numerical
  conditioning, not the noise amplitude:
  [`rcond()`](https://rdrr.io/r/base/kappa.html) is invariant under a
  uniform rescaling of the Gram, so for a one-dimensional observed state
  the mathematical reciprocal condition number of every positive Gram
  is 1. Small positive noise can therefore pass; condition estimation
  can also fail at extreme floating-point scales. Depending on the
  coupling and time step, explicit integration may fail, while implicit
  integration can return finite positive covariances without a warning
  or covariance adjustment. Such a return does not establish that the
  step resolves the covariance dynamics. Assess sensitivity to time
  resolution when process noise in the observed variables is small
  relative to the coupling. The regularization record counts covariance
  adjustments, not all sources of numerical error. A large reduction in
  uncertainty can also be valid for a sufficiently informative
  observation model; no additional noise-scale or variance-drop
  threshold is imposed. A mean or predictive log-likelihood that
  overflows to `Inf` or `NaN` raises `aci_error_nonfinite` naming the
  quantity, the grid index and the time.

- loglik:

  `TRUE` (the default) accumulates the predictive log-likelihood into
  `meta$loglik`: the sum of log densities assigned to the observed
  increments by the filter's predictions. `FALSE` skips that work. The
  filter moments are unchanged and `meta$loglik` is `NULL`. The
  likelihood is not used by ACI, so `FALSE` is the cheaper choice when
  only the state estimate is wanted.

## Value

A `da_path_gaussian` object with observation times `t`, a `mean` matrix
with one row per time and one column per hidden variable, and a `cov`
array with one hidden-state covariance matrix per time. These are the
posterior moments: the mean and covariance after using the observations
through that time. Its `meta$loglik` holds the predictive log-likelihood
of the observed record, or `NULL` when the method was called with
`loglik = FALSE`.

## Methods (by class)

- `aci_filter(cgns_model)`: Closed-form filter for a
  conditional-Gaussian model.

- `aci_filter(stochastic_model)`: Classed not-implemented condition for
  a general (non-CGNS) stochastic model.

## Sub-steps and steppers

`nsub` splits each observation interval into `nsub` equal steps for the
forward filter. The observed rate and the model coefficients are held at
their values at the start of the interval. Increasing `nsub` refines
this interval integration, while the observation grid and coefficient
values remain fixed.

The smoother's backward pass takes the same `nsub` steps, but holds the
filter mean and covariance at their values at the start of each
interval. More sub-steps can improve the smoothed moments and ACI
without removing the error from those fixed values. In the uncoupled
example in
[`aci()`](https://biometryhub.github.io/acir/reference/aci.md), where
the exact ACI is 0, the largest ACI falls from 1.4660 at `nsub = 1` to
0.0141 at `nsub = 20` and 0.0121 at `nsub = 10000`. Agreement as `nsub`
increases does not establish an exact smoother or ACI value.

`stepper` applies to the forward filter only. `"implicit"` is designed
to preserve positive definiteness when its matrix solves are
nonsingular. The smoother's backward pass is explicit under either
stepper, and it can still fail with `aci_error_covariance_not_spd`.

## See also

[`aci_smoother()`](https://biometryhub.github.io/acir/reference/aci_smoother.md),
[`aci()`](https://biometryhub.github.io/acir/reference/aci.md),
[`lag_table()`](https://biometryhub.github.io/acir/reference/lag_table.md)

## Examples

``` r
m <- aci_dyad_model()
sim <- simulate(m, seed = 1, t_end = 2, dt = 0.01)
ob <- as_obs(sim)
f <- aci_filter(m, ob)
#> Warning: No init$cov supplied; using a diffuse prior. Its opening steps are prior-dominated; a prior far wider than the hidden state's own scale can also destabilise the explicit step, which is a refusal rather than a window to discard.
f
#> <da_path_gaussian> kind = filter, l = 1, N+1 = 201
```
