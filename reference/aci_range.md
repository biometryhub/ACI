# Causal influence range

Summarizes how long the hidden state at each target time influences the
future observed process under the supplied model. Target times are
called anchors. Each lag table row keeps that hidden-state time fixed
and compares the smoother using the complete record with smoothers using
progressively more future observations. The range is computed on the
discrete time grid. A finite adaptive table is labelled
`objective_on_truncated_table`; its `tail_bound` field is a heuristic
tail estimate and must not be interpreted as a certified error bound. It
is a diagnostic under the retained record, not a guarantee about the
cells the truncation dropped. The `l1_linf` estimators are ratios,
integrated with composite Simpson over the whole span by default,
following the ACI reference code; `quadrature = "sum"` uses the L1 grid
sum instead.

## Usage

``` r
aci_range(x, direction = c("forward", "backward"), ...)

# S3 method for class 'lag_table'
aci_range(
  x,
  direction = c("forward", "backward"),
  method = c("exact", "l1_linf"),
  epsilon = NULL,
  min_M = "auto",
  masked_value = c("na", "zero"),
  quadrature = c("simpson", "sum", "matlab_eps_grid"),
  simpson_close = c("quadratic", "trapezoid"),
  anchors = NULL,
  convention = c("count", "lag_time"),
  epsilon_grid = NULL,
  ...
)

# S3 method for class 'aci_result'
aci_range(x, direction = c("forward", "backward"), ...)
```

## Arguments

- x:

  A `lag_table` or `aci_result` object.

- direction:

  `"forward"`, the only direction in this release. See above.

- ...:

  Arguments passed to methods.

- method:

  The objective functional. `"exact"` is the definitional objective
  range, the subjective range averaged over every threshold; at each
  cell, the suffix maximum is the largest divergence at that or any
  later cell. These maxima give the finite sum
  `dt * sum(suffix max) / M`, with no quadrature error. That is exact
  for its discrete counting functional on the retained grid; it is not
  exact continuous-time inference. `"l1_linf"` is the efficient ratio
  the ACI reference script computes, `dt * integral(row) / M`. They are
  different functionals, not two quadratures of one. On a row that
  decreases with lag the suffix maximum is the row itself, so the two
  agree term by term and coincide when the ratio is reduced with
  `quadrature = "sum"`; under the default `quadrature = "simpson"` they
  still differ. On `c(1, 0.5, 0)` with `M = 1` the objective is
  `1.5 * dt`, the summed ratio `1.5 * dt` and the Simpson ratio
  `1 * dt`.

- epsilon:

  Optional numeric vector of finite non-negative thresholds at which the
  subjective range is also reported. Its reporting convention is set by
  `convention`. The MATLAB-compatibility quadrature instead takes its
  integration nodes from the separate `epsilon_grid` argument.

- min_M:

  Minimum strength in nats: `"auto"` reads the `aci.cir_min_strength`
  option (default `1e-5`). A finite non-negative number sets it
  directly. Ranges with `M` below this threshold are masked. This
  threshold concerns influence strength, not covariance adjustment. It
  also supplies the threshold for `status`. `min_M = NULL` disables
  masking, while `status` still uses the automatic threshold.

- masked_value:

  What a masked range reports: `"na"` (the default) keeps the masking
  visible as `NA`; `"zero"` follows andreou2026cir Remarks B.4 and C.4
  and the FBCIR scripts, which set the length to 0. The paper's forward
  figures are computed on an untruncated table; the adaptive truncation
  of the default
  [`lag_table()`](https://biometryhub.github.io/acir/reference/lag_table.md)
  is a package storage device whose use is recorded in the result's
  `bound` label, and `tol = 0` reproduces the untruncated convention.

- quadrature:

  How a row is reduced to its objective range, recorded in
  `meta$quadrature`. For `method = "l1_linf"`: `"simpson"` (the default)
  follows the ACI and EnKBS codebases' active lines, and `"sum"` is the
  literal andreou2026cir eq. G.8 L1 grid-function sum, which the FBCIR
  scripts' active lines use. For `method = "exact"` the threshold
  average is a finite sum, so there is no time-axis quadrature to choose
  and `"simpson"` and `"sum"` return the same exact value;
  `"matlab_eps_grid"` instead reproduces the reference script's
  `defn_objective_CIR`, a Simpson quadrature of the subjective range
  over the threshold grid `epsilon_grid`. `"matlab_eps_grid"` is defined
  for `method = "exact"` only.

- simpson_close:

  Closing rule for the leftover interval when a grid has an even number
  of points: `"quadratic"` (the default) fits a quadratic through the
  last three points, following `simps.m` in the ACI reference code;
  `"trapezoid"` is the rule `aci`, the predecessor of `acir`, used up to
  version 0.0.20, and reproduces the results it reported. Odd-length
  grids are unaffected.

- anchors:

  Optional distinct observation-row indices in `1:length(x$t)`, not time
  values. `NULL` (the default) reports every anchor. From an ACI result
  without a retained table, only the requested rows are computed and
  reduced. From an existing table, only their ranges are computed. The
  table has already been built. Results follow the requested order and
  record the indices in `meta$anchors`.

- convention:

  The reporting convention for the subjective range. `"count"` (the
  default) is the ACI reference script's `subj_CIR_idx * dt`, the
  1-based index of the last exceedance times the step. `"lag_time"` is
  andreou2026cir eq. G.7, the lag time of that exceedance with the first
  cell at lag 0, one grid step below. Cells with no exceedance report 0
  under both. The objective range is not affected: `"exact"` and
  `"matlab_eps_grid"` both average the range under the counting
  convention used in the definition.

- epsilon_grid:

  Threshold quadrature nodes for `quadrature = "matlab_eps_grid"`,
  strictly increasing. `NULL` (the default) uses the reference script's
  513-point grid, `10^seq(-6, 0.5, length.out = 513)`. Supplying it with
  any other `quadrature` is an error. `epsilon` and `epsilon_grid` have
  separate purposes, even if their numeric values coincide.

## Value

An object of class `cir_result` with `direction` `"forward"`. Its main
fields are `t` (anchor times), `tau` (ranges in model time units), `M`
(the largest divergence in each retained row, in nats) and `status` (the
diagnostic labels described below). `tau` summarizes duration. `M`
summarizes strength. With default settings, `tau` averages the
subjective range over thresholds from zero to `M`. Interpret a range
together with its strength, available horizon and covariance adjustment
record in `meta$regularization`.

## Details

Only `direction = "forward"` is in this release. The backward range is a
`FBCIR_code-main` feature: it appears in no ACI_code script, and `acir`
does not implement it. `direction = "backward"` raises
`aci_error_not_implemented`, and never returns a forward answer under a
backward label.

## Methods (by class)

- `aci_range(lag_table)`: Forward range from a precomputed lag table.

- `aci_range(aci_result)`: Forward range from an ACI result. When no
  table was retained, the requested rows are computed without retaining
  a full table. The covariance adjustment setting is read from the
  result's own `meta$regularization`, so re-analysing a saved result in
  a new session cannot silently change it. If the retained filter
  contains covariance adjustments, their record is included in the range
  result and the call raises one `aci_warn_regularized`. The integration
  settings are read off the retained filter or the result's own
  `meta$stepper` and `meta$nsub`; see the section above.

## Integration settings and provenance

The lag table recursions are defined for the explicit single-step filter
and smoother. An `aci_result` computed with `stepper = "implicit"` or
`nsub > 1` therefore has its range computed from a recomputed explicit
single-step filter and smoother, under the result's own prior. Each
`aci_range()` call reports this with one `aci_warn_stepper` warning,
using the retained filter's settings or the result's own `meta$stepper`
and `meta$nsub`. With `keep = "table"`,
[`aci()`](https://biometryhub.github.io/acir/reference/aci.md) also
warns when building the table; `aci_range()` later reports reuse of that
explicit single-step table without recomputing it. Older table results
can supply their settings through the retained filter. With the same
model, observations, initial distribution, covariance adjustment
setting, lag table tolerance and range arguments, all routes use the
explicit single-step construction. Numerical rounding may differ between
retained and streamed calculations. A result saved by acir 0.2.0 or
earlier with `keep = "none"` records no settings, so it cannot report
that provenance and is treated as the explicit single-step result it may
not be.

## Status

The labels are checked in this order. `"insufficient"` means fewer than
three observation times are available, including the anchor. It does not
itself mask the range. `"below_threshold"` means `M` is below the
strength threshold selected by `min_M` (the automatic threshold when
`min_M = NULL`). `"censored"` means the last divergence above that
threshold lies in the second half of the available row, or a row cut by
`max_lag` ends above it. This flags possible sensitivity to the
available horizon. It is not a certified lower bound for a longer
record. `"resolved"` means none of these conditions applies, not that
the calculation or scientific assumptions have been validated.

## References

Andreou, M. and Chen, N. (2026). Bridging prediction and attribution:
identifying forward and backward causal influence ranges using
assimilative causal inference. arXiv:2510.21889v2, 4 August 2026.
[doi:10.48550/arXiv.2510.21889](https://doi.org/10.48550/arXiv.2510.21889)

## See also

[`lag_table()`](https://biometryhub.github.io/acir/reference/lag_table.md)
for retention settings. The advanced vignette compares truncated and
complete tables under [Table storage
arguments](https://biometryhub.github.io/acir/doc/vignette-2-advanced.html#table-storage-arguments).

## Examples

``` r
m <- aci_dyad_model()
sim <- simulate(m, seed = 1, t_end = 2, dt = 0.01)
ob <- as_obs(sim)
tb <- lag_table(m, ob, mode = "forward")
#> Warning: No init$cov supplied; using a diffuse prior. Its opening steps are prior-dominated; a prior far wider than the hidden state's own scale can also destabilise the explicit step, which is a refusal rather than a window to discard.
aci_range(tb)
#> Warning: 1 forward CIR values masked (M < 1e-05); interpret CIRs jointly with the ACI metric (Andreou & Chen 2026, Remark B.4).
#> <cir_result> forward | method = exact (layer_cake_objective) | masked/NA: 1 of 201
#>   status: resolved 21, censored 178, insufficient 2
```
