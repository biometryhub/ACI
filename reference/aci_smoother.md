# Data assimilation smoother

Reconstructs the hidden state at each time using the whole observed
record. The numerical reconstruction is represented by a Gaussian mean
and covariance, including information from later observations. The
closed-form method is used for a `cgns_model`; a general
`stochastic_model` is out of scope in this release.

## Usage

``` r
aci_smoother(model, obs, ...)

# S3 method for class 'cgns_model'
aci_smoother(
  model,
  obs,
  filter = NULL,
  conditional = NULL,
  init = NULL,
  stepper = c("explicit", "implicit"),
  nsub = 1L,
  regularize = NULL,
  force_validate = FALSE,
  ...
)

# S3 method for class 'stochastic_model'
aci_smoother(model, obs, ...)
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

- filter:

  Optional precomputed filter path; recomputed when `NULL`.

- conditional:

  Optional `aci_conditional_spec` selecting a conditional ACI reduction;
  see
  [`aci_conditional()`](https://biometryhub.github.io/acir/reference/aci_conditional.md).

- init:

  Initial Gaussian prior at the first observation time, supplied as a
  list with mean vector `mean` and covariance matrix `cov`. See
  [`aci_filter()`](https://biometryhub.github.io/acir/reference/aci_filter.md).
  If `filter` is supplied, its stored prior is used and any explicit
  `init` must agree with it. Other entries are errors, except `source`,
  which is carried by a stored `meta$init`.

- stepper:

  Either `"explicit"` or `"implicit"`.

- nsub:

  Positive whole number of sub-steps taken per observation.

- regularize:

  Covariance adjustment setting. See
  [`aci_filter()`](https://biometryhub.github.io/acir/reference/aci_filter.md).
  The returned `meta$regularization` records adjustments made while
  computing the filter and smoother. It also includes earlier
  adjustments recorded on a supplied `filter`. The combined record then
  has `policy = "floor"`, even when this call uses `regularize = "none"`
  and permits no new adjustments. A call with new or inherited
  adjustments raises one `aci_warn_regularized`. These changes to the
  computed covariance do not establish the accuracy of the
  reconstruction.

- force_validate:

  `FALSE` (the default) lets a `filter` that
  [`aci_filter()`](https://biometryhub.github.io/acir/reference/aci_filter.md)
  produced for this same model, observations and conditional
  specification, and that has not been altered since, skip the per-step
  re-validation of its covariances. Any other supplied path, including
  one that has been through
  [`saveRDS()`](https://rdrr.io/r/base/readRDS.html), is validated in
  full as before. `TRUE` validates unconditionally. The smoother result
  is the same either way.

## Value

A `da_path_gaussian` object with times `t`, a `mean` matrix with one row
per time and one column per hidden variable, and a `cov` array with one
hidden-state covariance matrix per time.

## Details

The backward pass is explicit under either `stepper`. See the section
"Sub-steps and steppers" in
[`aci_filter()`](https://biometryhub.github.io/acir/reference/aci_filter.md)
for the limits of increasing `nsub`.

## Methods (by class)

- `aci_smoother(cgns_model)`: Closed-form backward-ODE smoother for a
  conditional-Gaussian model.

- `aci_smoother(stochastic_model)`: Classed not-implemented condition
  for a general (non-CGNS) stochastic model.

## See also

[`aci_filter()`](https://biometryhub.github.io/acir/reference/aci_filter.md),
[`aci()`](https://biometryhub.github.io/acir/reference/aci.md)

## Examples

``` r
m <- aci_dyad_model()
sim <- simulate(m, seed = 1, t_end = 2, dt = 0.01)
ob <- as_obs(sim)
f <- aci_filter(m, ob)
#> Warning: No init$cov supplied; using a diffuse prior. Its opening steps are prior-dominated; a prior far wider than the hidden state's own scale can also destabilise the explicit step, which is a refusal rather than a window to discard.
aci_smoother(m, ob, filter = f)
#> <da_path_gaussian> kind = smoother, l = 1, N+1 = 201
```
