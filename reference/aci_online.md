# Fixed-lag online data assimilation

Reconstructs the hidden state at each time using observations up to a
fixed number of observation steps later. The closed-form method is used
for a `cgns_model`; a general `stochastic_model` is out of scope in this
release.

## Usage

``` r
aci_online(model, obs, lag, ...)

# S3 method for class 'cgns_model'
aci_online(
  model,
  obs,
  lag,
  filter = NULL,
  conditional = NULL,
  init = NULL,
  regularize = NULL,
  force_validate = FALSE,
  ...
)

# S3 method for class 'stochastic_model'
aci_online(model, obs, lag, ...)
```

## Arguments

- model:

  A `cgns_model` or `stochastic_model` object.

- obs:

  An observed trajectory, or anything
  [`as_obs()`](https://biometryhub.github.io/acir/reference/as_obs.md)
  accepts.

- lag:

  Number of future observation steps used for each estimate: a
  non-negative whole number, or `Inf` for the whole record. It must be
  supplied explicitly. `lag = Inf` uses the online scheme described
  above, which can differ from
  [`aci_smoother()`](https://biometryhub.github.io/acir/reference/aci_smoother.md).

- ...:

  Arguments passed to methods.

- filter:

  Optional precomputed filter path; recomputed when `NULL`. It must be
  the explicit single-step filter, which is the discretization the
  Theorem 3 recursions are derived for.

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

- regularize:

  Covariance adjustment setting. See
  [`aci_filter()`](https://biometryhub.github.io/acir/reference/aci_filter.md).
  The returned `meta$regularization` includes adjustments made in this
  call and earlier ones recorded on a supplied `filter`. Inherited
  adjustments set the combined record's `policy` to `"floor"`, even if
  this call uses `regularize = "none"` and permits no new adjustments. A
  call with new or inherited adjustments raises one
  `aci_warn_regularized`. An adjustment does not establish the accuracy
  of the reconstruction. The setting also applies to the accumulated
  covariance for each requested lag window. That covariance can fail the
  positive-definiteness check even when the individual updates passed.

- force_validate:

  `FALSE` (the default) lets a `filter` that
  [`aci_filter()`](https://biometryhub.github.io/acir/reference/aci_filter.md)
  produced for this same run, unaltered since, skip per-step
  re-validation, as in
  [`aci_smoother()`](https://biometryhub.github.io/acir/reference/aci_smoother.md).

## Value

A `da_path_gaussian` object of kind `"online"`, with times `t`, a `mean`
matrix (time by hidden variable) and a `cov` array (hidden variable by
hidden variable by time). It carries the requested `meta$lag`,
`meta$scheme`, and `meta$lag_effective`, the number of future
observation steps actually used at each time. `meta$saturated` is a
single logical flag that is `TRUE` when every anchor's window reaches
the end of the record. An anchor is the time of the hidden state being
reconstructed. The path's kind distinguishes it from a complete
smoother: `lag_table(smoother = )` rejects it with `aci_error_dims`.

## Details

`lag` is the number of future observations each estimate may condition
on: the estimate at index `j` uses the observed record through index
`j + lag`, or through the end of the record if that comes first.
`lag = 0` returns the filter means and covariances unchanged.
`lag = Inf` composes the Theorem 3 updates over the whole record.

It always uses the explicit filter with `nsub = 1`. The section
"Sub-steps and steppers" in
[`aci_filter()`](https://biometryhub.github.io/acir/reference/aci_filter.md)
says what `nsub` and `stepper` do.

## Methods (by class)

- `aci_online(cgns_model)`: Closed-form fixed-lag online Theorem 3
  smoother for a conditional-Gaussian model.

- `aci_online(stochastic_model)`: Classed not-implemented condition for
  a general (non-CGNS) stochastic model.

## Scheme

`aci_online()` composes the published **discrete** Theorem 3 updates,
which retain the leading-order terms of the continuous-time conditional
equations under the explicit single-step discretization. Its finite-step
output approximates the continuous-time conditional distribution and is
not generally the exact posterior for an Euler-sampled record: for
`dx = y dt + dW1`, `dy = dW2`, `y0 ~ N(0, 1)`, `dt = 0.1` and one
observed increment 0.2 it returns mean 0.2 and variance 0.9, where exact
conditioning on that Euler-sampled increment gives 0.1818 and 0.9091.
The gap falls with the step.
[`aci_smoother()`](https://biometryhub.github.io/acir/reference/aci_smoother.md)
integrates the **continuous** backward smoothing equations with explicit
Euler steps. These are different discretizations of the same
continuous-time conditional distribution. At a finite observation step,
`aci_online(lag = Inf)` need not reproduce
[`aci_smoother()`](https://biometryhub.github.io/acir/reference/aci_smoother.md).
Their difference depends on the record. It is not a fixed offset. On the
packaged ENSO partition (`l = 3`, `dt = 0.005`) the smoothed means
differ by up to 1.89e-02 against a mean scale of 0.388 over 401
observation times, and by up to 9.58e-02 against a scale of 2.22 over
4001 observation times. The resulting ACI values differ by up to 0.104
against a scale of 1.093 at 401 observation times and 0.482 against
2.347 at 4001. These comparisons do not establish a general relation
between the difference and record length.
[`lag_table()`](https://biometryhub.github.io/acir/reference/lag_table.md)
and the causal influence range estimators use the discrete scheme
throughout, which is why
[`lt_diag()`](https://biometryhub.github.io/acir/reference/lt_diag.md)
and `aci()$aci` can differ by that same amount. `meta$scheme` records
which scheme produced a path: `"theorem3_discrete"` here and on the lag
table's reference smoother, `"backward_ode_euler"` on
[`aci_smoother()`](https://biometryhub.github.io/acir/reference/aci_smoother.md).

At `lag = 0` the returned moments are the filter moments, unchanged
value for value.

## Range of the scheme

One diagnostic compares one step of hidden noise with the filter
variance at the start of each interval: the largest eigenvalue of
`Q Rf^-1 dt`, with `Rf` the filter covariance and `Q` the hidden
process-noise covariance per unit time after accounting for the observed
increment. The update factor also depends on the hidden drift, so this
ratio is not a general stability or accuracy criterion. A ratio above 1
warns of a step that can make the smoothed covariance exceed the filter
covariance. A ratio at or below 1 does not rule that out. `aci_online()`
and
[`lag_table()`](https://biometryhub.github.io/acir/reference/lag_table.md),
and [`aci()`](https://biometryhub.github.io/acir/reference/aci.md) and
[`aci_range()`](https://biometryhub.github.io/acir/reference/aci_range.md)
when they build a table, raise one `aci_warn_leading_order` per call
when a ratio is above 1. The condition carries `ratio`, `index` and
`time` for the interval it reports. The returned values are those the
scheme gives. With `Q` and `Rf` fixed, a smaller `dt` lowers the ratio.
At the first interval, increasing the prior covariance can also lower
it. The message mentions the prior only for that interval. If a filter
covariance was adjusted under `regularize = "floor"`, that interval and
all later intervals are excluded from this diagnostic: their covariances
depend on the numerical adjustment. The separate `aci_warn_regularized`
warning reports that adjustment. This applies to a filter computed in
the call or supplied from an earlier call. Passing an existing table to
[`aci()`](https://biometryhub.github.io/acir/reference/aci.md) or
[`aci_range()`](https://biometryhub.github.io/acir/reference/aci_range.md)
forms no new update and does not repeat this ratio warning.

## References

Andreou, M., Chen, N. and Li, Y. (2026). An adaptive online smoother
with closed-form solutions and information-theoretic lag selection for
conditional Gaussian nonlinear systems. *Journal of Nonlinear Science*
**36**(4), 71.
[doi:10.1007/s00332-026-10271-x](https://doi.org/10.1007/s00332-026-10271-x)

## See also

[`aci_filter()`](https://biometryhub.github.io/acir/reference/aci_filter.md),
[`aci_smoother()`](https://biometryhub.github.io/acir/reference/aci_smoother.md),
[`lag_table()`](https://biometryhub.github.io/acir/reference/lag_table.md)

## Examples

``` r
m <- aci_dyad_model()
sim <- simulate(m, seed = 1, t_end = 2, dt = 0.01)
ob <- as_obs(sim)
aci_online(m, ob, lag = 5)
#> Warning: No init$cov supplied; using a diffuse prior. Its opening steps are prior-dominated; a prior far wider than the hidden state's own scale can also destabilise the explicit step, which is a refusal rather than a window to discard.
#> <da_path_gaussian> kind = online, l = 1, N+1 = 201
```
