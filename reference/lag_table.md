# Divergences across observation lags

Builds the lag table used to calculate causal influence ranges. Each row
holds one hidden-state time fixed and compares its reconstruction using
the complete record with reconstructions using observations through
later cutoffs. The entries are the relative entropy of the
complete-record distribution from the distribution using observations
through each cutoff. The reference is the complete online Theorem 3
smoother. Its calculation costs O(N) work for N observation intervals.
Table construction then costs work proportional to the retained lag
cells, with O(N^2) cells for a full table in the worst case.

## Usage

``` r
lag_table(
  model,
  obs,
  mode = c("forward", "full"),
  tol = getOption("aci.default_tol", 1e-08),
  window = 3L,
  max_lag = Inf,
  filter = NULL,
  smoother = NULL,
  conditional = NULL,
  init = NULL,
  stepper = "explicit",
  nsub = 1L,
  regularize = NULL,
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

- mode:

  `"forward"` allows adaptive truncation. `"full"` retains every row
  through the end of the record, ignores `tol` and `window`, and
  requires `max_lag = Inf`.

- tol:

  Non-negative threshold for the current divergence plus a heuristic
  estimate of the remaining tail. Once the test passes for `window`
  consecutive eligible steps, no more cells are retained in that row.
  Zero disables this rule, but does not remove a finite `max_lag` cap.

- window:

  Positive whole number of consecutive eligible steps required by the
  `tol` rule.

- max_lag:

  Maximum positive lag retained, in observation steps: a positive whole
  number, or `Inf` for no cap.

- filter:

  Optional precomputed filter path from the same model, observations,
  prior and conditional specification. A filter using an implicit
  stepper or more than one step per interval is recomputed with a
  warning, using its stored prior.

- smoother:

  Optional precomputed complete smoother path from the same calculation.
  A backward-equation smoother is recomputed using Theorem 3, with a
  warning. An
  [`aci_online()`](https://biometryhub.github.io/acir/reference/aci_online.md)
  path is not accepted here. Its kind is `"online"`, including when
  `lag = Inf`.

- conditional:

  Optional `aci_conditional_spec`; see
  [`aci_conditional()`](https://biometryhub.github.io/acir/reference/aci_conditional.md).

- init:

  Initial Gaussian prior at the first observation time, supplied as a
  list with mean vector `mean` and covariance matrix `cov`. See
  [`aci_filter()`](https://biometryhub.github.io/acir/reference/aci_filter.md).
  If `filter` is supplied, its stored prior is used and any explicit
  `init` must agree with it. Other entries are errors, except `source`,
  which is carried by a stored `meta$init`.

- stepper:

  Must be `"explicit"`; any other value raises `aci_error_stepper`.

- nsub:

  Must be 1; any other value raises `aci_error_stepper`.

- regularize:

  Covariance adjustment setting. See
  [`aci_filter()`](https://biometryhub.github.io/acir/reference/aci_filter.md).
  One `meta$regularization` record covers the filter, reference smoother
  and covariance matrices used in the divergence calculations. If a
  supplied filter carries earlier adjustments, they are included and the
  combined record has `policy = "floor"`, even when this call permits no
  new adjustments. New or inherited adjustments raise one
  `aci_warn_regularized`. Reusing the finished table in
  [`aci()`](https://biometryhub.github.io/acir/reference/aci.md) or
  [`aci_range()`](https://biometryhub.github.io/acir/reference/aci_range.md)
  carries its record without repeating this warning. Covariance
  adjustments do not establish the accuracy of the divergences or the
  ranges calculated from them.

- ...:

  Must be empty; unused arguments are an error.

## Value

An object of class `lag_table`, with times `t`, observation step `dt`,
retained divergence `rows`, and maximum retained lag `L` in observation
steps for each row. `diag` contains the lag-zero divergences. `tailbnd`
contains heuristic tail estimates, not certified error bounds. Use
[`lt_diag()`](https://biometryhub.github.io/acir/reference/lt_diag.md),
[`lt_row()`](https://biometryhub.github.io/acir/reference/lt_row.md) and
[`lt_tail_bound()`](https://biometryhub.github.io/acir/reference/lt_tail_bound.md)
to read these values.

## Details

The reference uses the numerical approximation described in
[`aci_online()`](https://biometryhub.github.io/acir/reference/aci_online.md),
including its limitations and the `aci_warn_leading_order` diagnostic.

## References

Andreou, M. and Chen, N. (2026). Bridging prediction and attribution:
identifying forward and backward causal influence ranges using
assimilative causal inference. arXiv:2510.21889v2, 4 August 2026.
[doi:10.48550/arXiv.2510.21889](https://doi.org/10.48550/arXiv.2510.21889)

Andreou, M., Chen, N. and Li, Y. (2026). An adaptive online smoother
with closed-form solutions and information-theoretic lag selection for
conditional Gaussian nonlinear systems. *Journal of Nonlinear Science*
**36**(4), 71.
[doi:10.1007/s00332-026-10271-x](https://doi.org/10.1007/s00332-026-10271-x)

## See also

[`aci_range()`](https://biometryhub.github.io/acir/reference/aci_range.md),
[`lt_row()`](https://biometryhub.github.io/acir/reference/lt_row.md)

## Examples

``` r
m <- aci_dyad_model()
sim <- simulate(m, seed = 1, t_end = 2, dt = 0.01)
ob <- as_obs(sim)
lag_table(m, ob, mode = "forward")
#> Warning: No init$cov supplied; using a diffuse prior. Its opening steps are prior-dominated; a prior far wider than the hidden state's own scale can also destabilise the explicit step, which is a refusal rather than a window to discard.
#> <lag_table> mode = forward, N+1 = 201, tol = 1e-08
#>   mean retained lag: 100.0 steps; max heuristic tail estimate: 0.00e+00
```
