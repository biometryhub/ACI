# The closed-form ACI engine

The [introductory
tutorial](https://biometryhub.github.io/acir/articles/vignette-1-intro.md)
demonstrates a first analysis. The examples here assume acir is loaded
with [`library(acir)`](https://github.com/biometryhub/acir).

| Task | Section |
|----|----|
| Supply my own model or observations | [Models and observations](#models-and-observations) |
| Choose integration settings or compare reconstructions | [Filter, smoother and metric](#engine) |
| Interpret a range, an `NA` or a status flag | [Forward influence range](#forward-range) |
| Select which observed effects contribute information | [Conditional ACI](#conditional-aci) |
| Limit the future observations used for reconstruction | [Two smoothers](#smoother-schemes) |
| Investigate covariance errors or prior sensitivity | [Numerical diagnostics](#numerical-diagnostics) |

The [MATLAB comparison
guide](https://biometryhub.github.io/acir/articles/vignette-3-matlab.md)
describes the reference implementation’s conventions and the evidence
for agreement with it.

## 1. Models and observations

Choose a constructor according to the model you already have:

- Use a built-in constructor for the supplied dyad, ENSO or
  predator-prey model.
- Use
  [`aci_model()`](https://biometryhub.github.io/acir/reference/aci_model.md)
  when you can supply the coefficient blocks below.
- Use
  [`aci_model_from_affine()`](https://biometryhub.github.io/acir/reference/aci_model_from_affine.md)
  when you have full drift functions with the required dependence on the
  hidden state.
- Use
  [`aci_linear_model()`](https://biometryhub.github.io/acir/reference/aci_linear_model.md)
  for constant coupling and diffusion matrices.

### The CGNS class

The observed state x contains the variables supplied as observations.
The hidden state y contains the candidate causes whose influence on x is
being assessed. Their values are reconstructed from x. A **drift**
describes a deterministic rate of change, while the **diffusion
matrices** specify the amplitudes of random process noise.

ACI’s closed form requires drifts that are **affine in y**: for fixed
(t,x), each is linear in y plus a term independent of y. The diffusion
matrices must not depend on y. With a Gaussian initial prior, which
specifies the hidden state’s mean and covariance before using the
observations, the filter and smoother are Gaussian conditional on the
observed path. A conditional Gaussian nonlinear system (CGNS) is written

\mathrm{d}x = \big\[L_x(t,x)\\y + f_x(t,x)\big\]\mathrm{d}t +
\Sigma\_{x,1}\mathrm{d}W_1 + \Sigma\_{x,2}\mathrm{d}W_2 .

\mathrm{d}y = \big\[L_y(t,x)\\y + f_y(t,x)\big\]\mathrm{d}t +
\Sigma\_{y,1}\mathrm{d}W_1 + \Sigma\_{y,2}\mathrm{d}W_2 .

The coefficient functions, including the diffusion matrices, may depend
nonlinearly on (t, x), subject to the model’s regularity and dimension
requirements. They must not depend on y: the displayed drift terms carry
its affine dependence. W_1 and W_2 are independent Wiener processes
(Brownian motion). Either can drive both x and y, allowing correlated
process noise between them, which the filter accounts for.

### Writing a model

[`aci_model()`](https://biometryhub.github.io/acir/reference/aci_model.md)
takes the blocks directly. Here `k = 2` is the observed dimension and
`l = 1` the hidden dimension. The example correlates noise between the
two observed channels, while the hidden noise is independent:

``` r

m2 <- aci_model(
  Lx  = function(t, x) matrix(c(1, 0), 2, 1),
  fx  = function(t, x) -0.5 * x,
  Ly  = function(t, x) matrix(-0.5, 1, 1),
  fy  = function(t, x) 0,
  Sx1 = function(t, x) matrix(c(0.5, 0.3, 0, 0.4), 2, 2),
  Sy2 = function(t, x) matrix(1, 1, 1),
  k = 2, l = 1, name = "correlated observation noise")
m2
#> <cgns_model> 'correlated observation noise': k = 2 observed, l = 1 hidden
```

[`aci_model_from_affine()`](https://biometryhub.github.io/acir/reference/aci_model_from_affine.md)
takes full drift functions and recovers their coefficients. For example:

``` r

hand_dyad <- aci_model_from_affine(
  f_full    = function(t, x, y) -0.5 * x + 2 * x * y + 0.5,
  g_full    = function(t, x, y) -0.5 * y - 2 * x^2 + 1,
  Sx        = function(t, x) matrix(0.5, 1, 1),
  Sy_hidden = function(t, x) matrix(1, 1, 1),
  k = 1, l = 1, name = "hand-built dyad")
hand_dyad
#> <cgns_model> 'hand-built dyad': k = 1 observed, l = 1 hidden
```

### Helper for deliberate errors

A small helper catches the errors shown below and prints their condition
class and message, so each example can continue:

``` r

refused <- function(expr) {
  tryCatch({
    force(expr)
    cat("no condition was signalled\n")
  }, error = function(e) {
    cat(class(e)[1L], ": ", conditionMessage(e), "\n", sep = "")
  })
}
```

### Checking the affine requirement

[`aci_model_from_affine()`](https://biometryhub.github.io/acir/reference/aci_model_from_affine.md)
checks a finite set of input values and rejects a drift when those
checks show that it is not linear plus a constant in y, as in the
quadratic example below. Passing these checks does not prove that the
requirement holds everywhere.

``` r

refused(aci_model_from_affine(
  f_full    = function(t, x, y) -0.5 * x + y^2,
  g_full    = function(t, x, y) -0.5 * y,
  Sx        = function(t, x) matrix(0.5, 1, 1),
  Sy_hidden = function(t, x) matrix(1, 1, 1),
  k = 1, l = 1))
#> aci_error_model_contract: Observed drift is not affine in the hidden state.
```

[`aci_linear_model()`](https://biometryhub.github.io/acir/reference/aci_linear_model.md)
supplies constant matrices for the coupling from y to x, the linear
drift in y, and the diffusion terms. Its remaining drifts, `fx` and
`fy`, may still be functions of (t, x). Scalars are expanded where their
matrix shape is unambiguous. It returns a `cgns_model` that uses the
same engine:

``` r

lin <- aci_linear_model(lambda_x = 1, lambda_y = -0.5,
                        fx = 0, fy = 0,
                        sigma_x = 0.5, sigma_y = 1,
                        k = 1, l = 1)
lin
#> <aci_linear_model> 'conditionally_linear': k = 1 observed, l = 1 hidden
c(Lx = lin$Lx(0, 1), Ly = lin$Ly(0, 1))
#>   Lx   Ly 
#>  1.0 -0.5

s_lin <- simulate(lin, seed = 2, t_end = 4, dt = 0.01, burn_in = 1)
max(aci(lin, as_obs(s_lin), init = list(mean = 0, cov = matrix(1, 1, 1)))$aci)
#> [1] 1.506861
```

For a fixed (t,x), coefficient functions must return deterministic
values with stable shapes. The closed-form routes may evaluate each
coefficient once on the observation grid and reuse those values.
Coefficient functions must not draw random numbers or change their
values according to previous calls.

### Benchmark constructors

Three constructors carry the reference MATLAB codebase’s models:
[`aci_dyad_model()`](https://biometryhub.github.io/acir/reference/aci_dyad_model.md),
[`aci_enso_model()`](https://biometryhub.github.io/acir/reference/aci_enso_model.md)
and
[`aci_predprey_model()`](https://biometryhub.github.io/acir/reference/aci_predprey_model.md).
Each records its provenance and how far the correspondence has been
checked. *Reproducing the reference MATLAB codebase* goes through those
records model by model and exercises the predator-prey partitions.

``` r

sapply(list(dyad          = aci_dyad_model(),
            enso6         = aci_enso_model(hidden = "tau"),
            predator_prey = aci_predprey_model(hidden = "prey")),
       function(mm) c(observed = mm$k, hidden = mm$l))
#>          dyad enso6 predator_prey
#> observed    1     5             1
#> hidden      1     1             1
```

The ENSO partition with T_C hidden requires an explicit approximation
and does not support simulation. The [TC
example](https://biometryhub.github.io/acir/articles/vignette-3-matlab.html#tc-approximation)
shows the required approximation and inputs. The same guide
distinguishes coefficient and inference comparisons from simulator
agreement. [`simulate()`](https://rdrr.io/r/stats/simulate.html) uses
Euler-Maruyama throughout.

### Observations

This release assimilates a complete record of the observed state on a
uniform grid, taken as noise-free: every observed channel present at
every time, uniform spacing, and no independent sensor error.
[`observed_trajectory()`](https://biometryhub.github.io/acir/reference/observed_trajectory.md)
checks finite, complete values and uniform spacing, and derives `dt`
from the supplied times. It cannot detect unreported sensor error. An
uneven time grid is refused:

``` r

refused(observed_trajectory(c(0, 0.01, 0.03), matrix(c(1, 2, 3), ncol = 1)))
#> aci_error_obs_contract: Observations must lie on a uniform time grid. Resample or subset the record onto one before constructing the trajectory; interpolation onto a uniform grid does not create independent observations and does not remove observation error.
```

Resampling can produce a uniform grid, but interpolation does not remove
sensor error or supply new observations. Its effect on inference must be
assessed. The model’s diffusion terms describe random changes in the
processes, not sensor error.

Naming the columns is what makes the conditional questions of section 4
readable, because
[`aci_conditional()`](https://biometryhub.github.io/acir/reference/aci_conditional.md)
accepts channel names.

## 2. The engine: filter, smoother, metric

### Dyad setup

``` r

m    <- aci_dyad_model()
sim  <- simulate(m, seed = 7, t_end = 8, dt = 0.01, burn_in = 1)
ob   <- observed_trajectory(sim$obs$t, sim$obs$x, names = "x")
init <- list(mean = 0, cov = matrix(1, 1, 1))

filt <- aci_filter(m, ob, init = init)
smoo <- aci_smoother(m, ob, filter = filt)
a    <- aci(m, ob, init = init)
```

The objects `filt` and `smoo` contain reconstructed means and
covariances. `a` contains their ACI comparison. Use `plot(smoo)` to
inspect the reconstruction and `plot(a)` to inspect ACI, as in the
introductory tutorial.

Choose `init` to describe the hidden state’s initial uncertainty.
Omitting its covariance uses an automatic value and raises a warning. A
common automatic variance can be unsuitable for variables with different
scales.

By default a covariance that is not positive definite stops the
calculation. For the scalar hidden state here, this requires a positive
variance. Investigate the prior and integration settings before allowing
an adjustment with `regularize = "floor"`, which changes the computed
uncertainty. A completed calculation, with or without adjustments, does
not establish accuracy. [Numerical diagnostics](#numerical-diagnostics)
illustrates covariance failures and error that remains without
covariance adjustments.

### Steppers

The `stepper` argument selects the numerical update used to advance the
filter between observation times. The default explicit stepper follows
the reference scheme and is required by the lag table in section 3. The
implicit filter stepper is designed to preserve positive definiteness
when its matrix solves are nonsingular. It can help when the explicit
update is unstable, including with a very uncertain initial state.
`nsub` sets the number of integration steps per observation interval.
The backward smoother uses explicit updates with either filter stepper:

``` r

filt_i <- aci_filter(m, ob, init = init, stepper = "implicit", nsub = 5)
a_i    <- aci(m, ob, init = init, stepper = "implicit", nsub = 5)

c(filter_mean_gap = max(abs(filt$mean - filt_i$mean)),
  aci_gap         = max(abs(a$aci - a_i$aci)),
  peak_aci        = max(a$aci))
#> filter_mean_gap         aci_gap        peak_aci 
#>      0.03779429      0.07789620      1.51958662
```

This example changes both the stepper and `nsub`, so the reported gap
does not isolate the stepper’s contribution. The difference is
substantial relative to this metric. Record both settings with the
result.

Increasing `nsub` refines the filter integration within each observed
interval. The backward pass also takes smaller steps, but holds the
filter mean and covariance at their values at the start of the interval.
Smaller integration steps can therefore reduce error without removing
the error from those fixed values. Agreement as `nsub` increases does
not establish an exact smoother or ACI value.

[`lag_table()`](https://biometryhub.github.io/acir/reference/lag_table.md)
requires `stepper = "explicit"` and `nsub = 1` for its Theorem 3
recursions. It rejects other values of those arguments.
[`refused()`](#error-helper) displays the error:

``` r

refused(lag_table(m, ob, mode = "forward", init = init, stepper = "implicit"))
#> aci_error_stepper: lag_table requires stepper = 'explicit' and nsub = 1.
```

### The metric, and its parts

[`aci_metric_pair()`](https://biometryhub.github.io/acir/reference/aci_metric_pair.md)
takes two Gaussian distributions, each specified by a mean and
covariance. For ACI, supply the smoother values as `mu_p` and `R_p`, and
the filter values as `mu_q` and `R_q`. They must concern the same hidden
variables, in the same order, at the same time, under the same model and
prior. Only the observations used for reconstruction differ. Another
method can supply these means and covariances.
[`aci_metric()`](https://biometryhub.github.io/acir/reference/aci_metric.md)
compares two `da_path_gaussian` objects over their common time grid:

``` r

aci_metric_pair(mu_p = 0, R_p = matrix(1, 1, 1),
                mu_q = 0.5, R_q = matrix(2, 1, 1))
#>      total     signal dispersion 
#> 0.15907359 0.06250000 0.09657359
max(abs(aci_metric(smoo, filt)$total - a$aci))
#> [1] 0
```

Any negative signal or dispersion value is set to zero before the parts
are summed. This prevents small negative values from numerical rounding
from appearing in the decomposition.

## 3. The forward causal influence range

These examples use `m`, `ob`, `init` and `a` from the [dyad
setup](#dyad-setup). The introductory tutorial uses the name `res` for
its own ACI result. The deliberate error example uses
[`refused()`](#error-helper).

Each row concerns one hidden state y_t at a fixed target time t, called
the anchor. The reference reconstruction uses the complete observation
record. Other reconstructions use observations only up to t + L, where
the lag L measures how far they extend beyond t. At lag zero, the
shorter reconstruction is the filter.

The row stores the relative entropy of the reference from each
reconstruction at a finite lag. `M` is the largest value in that row.
The reference comes from the online smoother using the complete record.
Section 5 explains how it differs from
[`aci_smoother()`](https://biometryhub.github.io/acir/reference/aci_smoother.md).

### Two routes, and what they cost

These divergences can be stored in a lag table or processed one row at a
time.

- [`lag_table()`](https://biometryhub.github.io/acir/reference/lag_table.md)
  **retains** the divergence rows. Work and storage grow with the number
  of values retained. A full table has O(N^2) values, where N is the
  number of observation times. It can be used repeatedly to calculate
  ranges without recomputing those rows.
- [`aci_range()`](https://biometryhub.github.io/acir/reference/aci_range.md)
  on an `aci_result` without a retained table **streams**: it calculates
  one row, reduces it to a range, then discards the row. Its memory
  requirement grows linearly with the record length.

Both calculate the same range when their settings match. Computer
arithmetic uses finite precision, so differences in rounding can produce
different last digits. On this record, calculating only selected anchors
takes a fraction of the work required for every anchor:

``` r

anchors <- seq(1L, length(ob$t), by = 8L)
fc <- aci_range(a, anchors = anchors)
#> Warning in .forward_cir_compiled(bundle, filter = x$paths$filter, init =
#> x$handles$init, : 1 forward CIR values masked (M < 1e-05); interpret CIRs
#> jointly with the ACI metric (Andreou & Chen 2026, Remark B.4).
l1 <- aci_range(a, anchors = anchors, method = "l1_linf")
#> Warning in .forward_cir_compiled(bundle, filter = x$paths$filter, init =
#> x$handles$init, : 1 forward CIR values masked (M < 1e-05); interpret CIRs
#> jointly with the ACI metric (Andreou & Chen 2026, Remark B.4).
fc
#> <cir_result> forward | method = exact (objective_on_truncated_table) | masked/NA: 1 of 101
#>   status: resolved 55, censored 45, insufficient 1
```

Read the duration `tau` together with the peak divergence `M`, which
measures the size of the information update. A long range need not mean
a large update.

### Statuses and masking

``` r

table(fc$status)
#> 
#>        resolved        censored below_threshold    insufficient 
#>              55              45               0               1
sum(is.na(fc$tau))
#> [1] 1
```

`status` classifies each anchor’s divergence row, including any zero
padding. The strength threshold used below is controlled by `min_M`. It
concerns the size of the divergence, not the covariance adjustments in
section 6. The checks are applied in this order:

- `insufficient`: fewer than three observation times are available,
  including the anchor. The final anchor is always `insufficient`. This
  status does not itself mask the computed range.
- `below_threshold`: among rows with at least three observation times,
  the peak divergence is below the strength threshold. The range is `NA`
  by default.
- `censored`: the last divergence above the strength threshold lies in
  the second half of the row, or the row was cut by `max_lag` while its
  last retained divergence still exceeded the threshold.
- `resolved`: none of the preceding conditions applies.

At the end of a complete row, the online estimate and the reference
smoother use the same complete observation record, so their divergence
is zero in exact arithmetic. The check on the second half therefore uses
the last exceedance within the row. A row cut earlier by `max_lag` is
also marked `censored` if its last retained divergence still exceeds the
strength threshold.

This check is a heuristic, not a test of numerical accuracy. Extending
the record also changes the reference smoother used in each divergence.
A `censored` range is therefore not guaranteed to be a lower bound for a
longer record, and `resolved` does not guarantee an unchanged range.

`min_M` controls whether a range is reported when its peak divergence is
small. Below this threshold, the range is replaced by `NA` under the
default `masked_value = "na"`. Setting `masked_value = "zero"`
reproduces the published zero convention. This replacement is called
masking. It does not estimate the influence as zero.

### Select target times and manage work

`anchors` takes the observation indices of the target times to report.
The streamed calculation forms only those rows. Asking for fifteen
anchors therefore avoids calculating the other ranges. The following
example compares them with the corresponding values from the calculation
using every anchor:

``` r

ob_w <- observed_trajectory(ob$t[1:401], ob$x[1:401, , drop = FALSE],
                            names = "x")
a_w  <- aci(m, ob_w, init = init)
w15  <- seq(1L, 401L, by = 28L)

t_all <- system.time(f_all <- aci_range(a_w))[["elapsed"]]
#> Warning in .forward_cir_compiled(bundle, filter = x$paths$filter, init =
#> x$handles$init, : 1 forward CIR values masked (M < 1e-05); interpret CIRs
#> jointly with the ACI metric (Andreou & Chen 2026, Remark B.4).
t_w15 <- system.time(f_w15 <- aci_range(a_w, anchors = w15))[["elapsed"]]

c(all_401_anchors = t_all, fifteen_anchors = t_w15, ratio = t_all / t_w15)
#> all_401_anchors fifteen_anchors           ratio 
#>        0.055000        0.006000        9.166667
identical(f_all$tau[w15], f_w15$tau)    # the same values, not a resample
#> [1] TRUE
```

This saving in row construction is on the streamed route only.
[`lag_table()`](https://biometryhub.github.io/acir/reference/lag_table.md)
builds every anchor row, with work depending on the retained lags.
Selecting `anchors` when reducing an existing table saves only reduction
work. The development record has the measurements behind that split.

What `anchors` does not do is cap how far forward each row looks. Row
length is governed separately, at the end of this section.

### Two range definitions and a compatibility mode

The package offers three calculations for turning a divergence row into
a range:

- `method = "exact"` (the default) averages the subjective range over
  thresholds from zero to `M`. It uses the counting convention: the last
  lag exceeding a threshold plus one observation step, or zero if there
  is no exceedance. The average is evaluated exactly for the computed
  row as `dt * sum(suffix max) / M`. Each suffix maximum is the largest
  divergence at that cell or any later cell. No numerical integration
  over thresholds is needed, so `quadrature = "simpson"` and
  `quadrature = "sum"` give the same result for this method.
- `method = "l1_linf"` computes the reference script’s **efficient
  ratio**: the row’s time integral divided by its peak divergence `M`.
- `method = "exact", quadrature = "matlab_eps_grid"` reproduces the
  reference script’s `defn_objective_CIR`. It evaluates subjective
  ranges at selected thresholds and uses Simpson quadrature, a rule for
  numerical integration, to average over that threshold grid.

The first two are different functionals, not two quadratures of one. On
a row that decreases with lag they agree term by term, so they coincide
under `quadrature = "sum"`. Under the default Simpson rule they can
differ. On the row `c(1, 0.5, 0)` with `M = 1` the objective is
`1.5 * dt` while the Simpson ratio is `1 * dt`. On this record the two
differ by a factor of

``` r

round(max(fc$tau / l1$tau, na.rm = TRUE), 3)
#> [1] 3.169
```

This is a naming hazard the comparison of the two predecessor packages
flagged: the word “objective” in one of them names the *ratio*, not the
definitional form. Mapping by name alone pairs quantities that differ by
a factor of up to 1.9 on the shared fixture. Read `method`, `bound` and
`meta$quadrature` from the result instead of relying on a remembered
default.

The compatibility mode approximates the threshold integral numerically.
Unlike the exact sum, it integrates only over the interval covered by
`epsilon_grid`. Adding nodes can reduce quadrature error within that
interval, but cannot recover contributions outside it. The following
comparison keeps the threshold interval fixed and increases its
resolution:

``` r

mg   <- aci_range(a, anchors = anchors, quadrature = "matlab_eps_grid")
#> Warning in .forward_cir_compiled(bundle, filter = x$paths$filter, init =
#> x$handles$init, : 1 forward CIR values masked (M < 1e-05); interpret CIRs
#> jointly with the ACI metric (Andreou & Chen 2026, Remark B.4).
mg4k <- aci_range(a, anchors = anchors, quadrature = "matlab_eps_grid",
                  epsilon_grid = 10^seq(-6, 0.5, length.out = 4097))
#> Warning in .forward_cir_compiled(bundle, filter = x$paths$filter, init =
#> x$handles$init, : 1 forward CIR values masked (M < 1e-05); interpret CIRs
#> jointly with the ACI metric (Andreou & Chen 2026, Remark B.4).
mg$meta$quadrature
#> [1] "matlab_eps_grid"
c(default_513_nodes = max(abs(mg$tau   - fc$tau), na.rm = TRUE),
  refined_4097      = max(abs(mg4k$tau - fc$tau), na.rm = TRUE))
#> default_513_nodes      refined_4097 
#>       0.006239067       0.001413819
```

Use the compatibility mode to reproduce the reference script’s threshold
quadrature. The default evaluates the discrete objective sum directly.

Two arguments fix the ratio’s quadrature:

- `quadrature`: `"simpson"` (the default) follows the ACI reference
  code’s active line, `"sum"` is the literal L1 grid-function sum used
  by the FBCIR scripts.
- `simpson_close`: the closing rule for the leftover interval when a
  grid has an even number of points. `"quadratic"` reproduces `simps.m`,
  `"trapezoid"` reproduces results reported by earlier package versions.

``` r

sum_rule <- aci_range(a, anchors = anchors, method = "l1_linf",
                      quadrature = "sum")
#> Warning in .forward_cir_compiled(bundle, filter = x$paths$filter, init =
#> x$handles$init, : 1 forward CIR values masked (M < 1e-05); interpret CIRs
#> jointly with the ACI metric (Andreou & Chen 2026, Remark B.4).
c(max_abs = max(abs(sum_rule$tau - l1$tau), na.rm = TRUE),
  max_rel = max(abs(sum_rule$tau - l1$tau) / l1$tau, na.rm = TRUE))
#>    max_abs    max_rel 
#> 0.00794573 0.26913812
```

A quadrature choice is worth tens of percent here, so it is not a
formatting detail. `simpson_close` affects only rows with an even number
of points, so when every row has an odd number of points the two closing
rules agree exactly. That is a property of the record, not evidence that
the argument is inert.

### The subjective range and its reporting conventions

The **subjective** range uses a divergence threshold chosen by the user.
Supply one or more thresholds through `epsilon`. The range is determined
by the last lag exceeding each threshold:

``` r

sc <- aci_range(a, anchors = anchors,
                epsilon = 10^seq(-4, 0, length.out = 30))
#> Warning in .forward_cir_compiled(bundle, filter = x$paths$filter, init =
#> x$handles$init, : 1 forward CIR values masked (M < 1e-05); interpret CIRs
#> jointly with the ACI metric (Andreou & Chen 2026, Remark B.4).
dim(sc$subjective)
#> [1] 101  30
sc$meta$convention
#> [1] "count"
```

`convention` selects how that last exceedance is reported:

- `"count"` (the default) adds one observation step to the lag of the
  last exceedance. This is the ACI reference script’s
  `subj_CIR_idx * dt`, where the first cell has index 1.
- `"lag_time"` reports the elapsed lag of that exceedance, with the
  first cell at lag zero, as in the CIR paper.

Both return zero if the threshold is never exceeded.

``` r

lag_time <- aci_range(a, anchors = anchors,
                      epsilon = 10^seq(-4, 0, length.out = 30),
                      convention = "lag_time")
#> Warning in .forward_cir_compiled(bundle, filter = x$paths$filter, init =
#> x$handles$init, : 1 forward CIR values masked (M < 1e-05); interpret CIRs
#> jointly with the ACI metric (Andreou & Chen 2026, Remark B.4).
gap <- sc$subjective - lag_time$subjective
c(dt              = sc$dt,
  min_gap         = min(gap),
  max_gap         = max(gap),
  only_0_or_dt    = all(abs(gap) < 1e-12 | abs(gap - sc$dt) < 1e-12))
#>           dt      min_gap      max_gap only_0_or_dt 
#>         0.01         0.00         0.01         1.00
```

The difference is exactly `dt`, or zero where nothing exceeded the
threshold. `convention` changes only the reported subjective range. The
objective calculation continues to average the count convention. Both
conventions are supported. The development record documents their
comparison on the shared reference record.

`epsilon` selects thresholds for reporting subjective ranges.
`epsilon_grid` supplies quadrature nodes only when
`method = "exact", quadrature = "matlab_eps_grid"`. Both arguments can
be supplied in that mode. The following call is refused because it
supplies `epsilon_grid` without selecting the compatibility mode:

``` r

refused(aci_range(a, anchors = anchors, epsilon_grid = c(1e-3, 1e-2)))
#> aci_error_dims: epsilon_grid supplies quadrature nodes for quadrature = 'matlab_eps_grid' only; use epsilon for reporting thresholds.
```

### Table storage arguments

Three arguments control how much of each row is retained. Stopping early
saves time and storage but omits the row’s later lags, called its tail:

- `tol` is compared with the current divergence plus a heuristic
  estimate of the remaining tail.
- `window` sets how many consecutive eligible steps must satisfy that
  test before the package stops adding values to the row. With
  `window > 1`, one small value is not enough.
- `max_lag` limits the number of future observation steps retained.

The following example compares these settings with an untruncated table
on a shorter record:

``` r

ob_s <- observed_trajectory(ob$t[1:301], ob$x[1:301, , drop = FALSE],
                            names = "x")
reduce_tab <- function(...) {
  tb <- lag_table(m, ob_s, mode = "forward", init = init, ...)
  f  <- aci_range(tb, min_M = 0)
  c(mean_retained_lag = round(mean(tb$L), 1),
    Mb                = round(as.numeric(object.size(tb)) / 2^20, 2),
    max_tail_bound    = signif(max(f$tail_bound), 2),
    tau               = list(f$tau))
}
untruncated <- reduce_tab(tol = 0)
compare <- function(...) {
  r <- reduce_tab(...)
  c(unlist(r[1:3]),
    max_tau_error = signif(max(abs(r$tau - untruncated$tau), na.rm = TRUE), 2))
}
rbind(`tol=0 (reference)` = compare(tol = 0),
      `tol=1e-2`          = compare(tol = 1e-2),
      `tol=1e-1`          = compare(tol = 1e-1),
      `max_lag=50`        = compare(tol = 0, max_lag = 50))
#>                   mean_retained_lag   Mb max_tail_bound max_tau_error
#> tol=0 (reference)             150.0 0.45         0.0000        0.0000
#> tol=1e-2                      116.9 0.37         0.0099        0.0012
#> tol=1e-1                       81.4 0.29         0.0990        0.0550
#> max_lag=50                     45.8 0.21         0.3900        0.6300
```

Three functions retrieve values from a retained table.
[`lt_diag()`](https://biometryhub.github.io/acir/reference/lt_diag.md)
returns the divergence at lag zero for each anchor.
[`lt_row()`](https://biometryhub.github.io/acir/reference/lt_row.md)
returns one anchor’s row, padded to the length it would have if retained
in full.
[`lt_tail_bound()`](https://biometryhub.github.io/acir/reference/lt_tail_bound.md)
returns the heuristic estimate of the omitted tail.

Use `lt_row(pad = "na")` to see where a row stopped. It marks omitted
values as `NA` instead of zero. With the default zero padding, those
values cannot be distinguished from calculated divergences of zero:

``` r

tb_s <- lag_table(m, ob_s, mode = "forward", init = init, tol = 1e-2)
r10  <- lt_row(tb_s, 10, pad = "na")

c(row_cells_padded_out = length(r10),
  cells_actually_kept  = sum(!is.na(r10)),
  retained_lag_L       = tb_s$L[10])
#> row_cells_padded_out  cells_actually_kept       retained_lag_L 
#>                  292                  192                  191
lt_tail_bound(tb_s, 10)
#> [1] 0.007551115
round(utils::head(lt_row(tb_s, 10), 5), 4)
#> [1] 0.2442 0.2292 0.1824 0.1905 0.2109
```

The next chunk returns to the earlier streamed results `fc` and `l1` on
`ob`, rather than the retained table `tb_s` on `ob_s`. These results
also record truncation: `bound` labels whether later lags were omitted,
and `tail_bound` estimates their contribution.

``` r

c(bound = fc$bound, l1_bound = l1$bound)
#>                                 bound                              l1_bound 
#>        "objective_on_truncated_table" "lower_ratio_on_truncated_table_only"
max(fc$tail_bound)
#> [1] 9.342417e-09
```

`tail_bound` is a heuristic estimate, not a certified error bound. The
`max_tail_bound` values in the retained-table comparison on `ob_s` track
the realised `max_tau_error` to within an order of magnitude for the
`tol` rule, and understate it for the hard `max_lag` cap. Setting
`options(aci.default_tol = 0)` disables tolerance-based truncation and
reproduces the untruncated convention of the published figures. The
streamed route reads `tol` from that option instead of from an argument.

An explicit finite `max_lag` remains a cap even when `tol = 0`.

`mode = "full"` stores the same rows as `mode = "forward"` with
`tol = 0`, ignores `tol` and `window`, and requires `max_lag = Inf`.

On the streamed route, `anchors` selects which rows to form, while the
truncation tolerance comes from `options(aci.default_tol = )`. That
route uses a window of three consecutive steps and no maximum lag. Use a
retained table when you need to set `window` or `max_lag`, or inspect
divergence rows.

## 4. Conditional ACI

The first two examples use the [correlated-noise model
`m2`](#coefficient-model) and [`refused()`](#error-helper). The later
ENSO examples define their own model and observations.

`aci_conditional(target = "TC", method = "mask")` selects `TC` as the
observed effect. The hidden candidate cause is still specified by the
model. You can instead name the excluded observed channels with `given`,
but do not supply both. The choice of observed effects changes the
causal question.

### The construction

With several observed effects, “does y influence the observations”
becomes “does y influence x_A once x_B is accounted for”.
[`aci_conditional()`](https://biometryhub.github.io/acir/reference/aci_conditional.md)
names the observed effects x_A through `target`, or their **complement**
x_B through `given`, and offers two constructions:

- `method = "mask"` keeps x_B in the dynamics but gives no assimilation
  weight to its innovations: the differences between its observed
  changes and the changes predicted by the model.
- `method = "reduce"` treats the supplied x_B series as known forcing in
  the equations and removes those variables from the observed block.

These are different operations. `method = "reduce"` requires the noise
driving x_A to be uncorrelated with the noise driving x_B. In the
covariance matrix G\_{xx} for process noise, this means the block
linking the two groups is zero. The package checks along the observed
path instead of checking only the first point:

``` r

s2 <- simulate(m2, seed = 1, t_end = 1, dt = 0.01)
o2 <- observed_trajectory(s2$obs$t, s2$obs$x, names = c("xA", "xB"))
refused(aci_conditional_reduce(m2, o2, aci_conditional("xB", "reduce")))
#> aci_error_nontarget_crossnoise: The observation-noise Gram gxx couples the target and non-target channels; method = 'reduce' needs a vanishing cross-block, so use aci_conditional(method = 'mask').
```

`method = "mask"` carries no such restriction and works on the same
model:

``` r

init2 <- list(mean = 0, cov = matrix(1, 1, 1))
c(total = max(aci(m2, o2, init = init2)$aci),
  conditional = max(aci(m2, o2, init = init2,
                        conditional = aci_conditional("xB", "mask"))$aci))
#>       total conditional 
#>   0.7190804   0.5099931
```

When the process noises in the observed variables are mutually
uncorrelated and also uncorrelated with the hidden noise, the two
methods give the same update equations under the default
`first_step = "uniform"`. Their numerical results need not be exactly
identical because the implementations perform different arithmetic
operations. The package tests compare them on a saved tau record. The
shorter h_W record below illustrates their numerical agreement and is
also used in the rest of this section.

### Set up the ENSO conditional comparison

``` r

me     <- aci_enso_model(hidden = "hW")
se     <- simulate(me, seed = 12, t_end = 4, dt = 5e-3, burn_in = 1)
obe    <- as_obs(se)
init_e <- list(mean = me$meta$ic_default$y0, cov = matrix(0.1, 1, 1))

a_inf <- aci(me, obe, init = init_e,
             conditional = aci_conditional(target = "TC", method = "mask"))
a_pf  <- aci(me, obe, init = init_e,
             conditional = aci_conditional(target = "TC",
                                           method = "reduce"))
max(abs(a_inf$aci - a_pf$aci))
#> [1] 2.775558e-17
```

That agreement is a property of this model’s noise structure, not a
general identity, and it should not be carried over to a model whose
noise structure has not been checked. On `m2` above, the process noise
in x_A is correlated with that in x_B, so `method = "reduce"` is
refused.

### State the causal question

These comparisons use `me`, `obe` and `init_e` from the [ENSO
conditional setup](#conditional-setup).

Each of the reference conditional scripts fixes a specific target. The
h_W script studies h_W \to T_C \mid (u, T_E, \tau, I), with two further
targets present but commented out.
[`aci_conditional()`](https://biometryhub.github.io/acir/reference/aci_conditional.md)
takes either side of that split, `target` or `given`, never both, and
the constructor records the quantity the script estimates (the estimand)
and its source:

``` r

me$meta$causal_link
#> [1] "(hW) -> (TC) | (u,TE,tau,I)"
me$meta$estimand_provenance
#> [1] "ENSO_model_cond_ACI_h_W_unobs.m:1202 (S_xoS_x_inv(1,1,:) = 1/sigma_C^2)"

by_target     <- aci_conditional(target = "TC", method = "mask")
by_complement <- aci_conditional(given = me$meta$vars$observed[
                             me$meta$conditioning_obs_idx],
                           method = "mask")
by_target
#> <aci_conditional_spec> x_A = {TC}, method = mask
by_complement
#> <aci_conditional_spec> x_B = {u, TE, tau, I}, method = mask

a_total <- aci(me, obe, init = init_e)
a_tc    <- aci(me, obe, init = init_e, conditional = by_target)
a_comp  <- aci(me, obe, init = init_e, conditional = by_complement)

c(total = max(a_total$aci), target_TC = max(a_tc$aci))
#>     total target_TC 
#>  2.689974  1.565727
identical(a_tc$aci, a_comp$aci)         # one split, named from either side
#> [1] TRUE
```

The conditional and total calculations give different values on this
record. The result depends on which channels supply assimilation
information. Here the hidden state enters the observed drift through the
nonzero rows of L_x:

``` r

Lx_max <- sapply(seq_along(obe$t),
                 function(j) abs(drop(me$Lx(obe$t[j], obe$x[j, ]))))
setNames(round(apply(Lx_max, 1, max), 4), me$meta$vars$observed)
#>      u     TC     TE    tau      I 
#> 0.0000 0.4875 0.4875 0.0000 0.0000
```

Three of the five rows are identically zero. In this model, the noises
driving the observed variables are mutually uncorrelated and are also
uncorrelated with the noises driving the hidden variables. Masking those
three rows gives exactly the same result as the unconditional
calculation:

``` r

a_inert <- aci(me, obe, init = init_e,
               conditional = aci_conditional(given = c("u", "tau", "I"),
                                             method = "mask"))
identical(a_inert$aci, a_total$aci)     # masking {u, tau, I} changes nothing
#> [1] TRUE
max(abs(a_total$aci - a_tc$aci))        # removing TE changes this much
#> [1] 1.324153
```

Whether a conditional mask changes the result depends on both the drift
coupling and the noise structure. Check both when interpreting a new
model. `causal_link` and `conditioning_obs_idx` record the estimand the
source script defines. Conditioning is applied only when a specification
is supplied to
[`aci()`](https://biometryhub.github.io/acir/reference/aci.md) or
declared by the constructor.

### Two conditional conventions covered elsewhere

Two further choices matter when matching the reference scripts.
`aci_conditional(first_step = "matlab")` reproduces their convention of
using every observed channel for the first assimilation update.
`aci_enso_model(observations = )` selects between the three observed
variables used by the script with \tau hidden and the full set of five.
Both change the reported values, and the second changes the causal
question instead of just the method used to answer it. *Reproducing the
reference MATLAB codebase* explains and demonstrates both choices.

## 5. Two smoothers, two schemes

These examples use the model, observations and reconstructions from the
[dyad setup](#dyad-setup).

The package carries two smoothing **discretisations**, and they are not
interchangeable at finite \Delta t.

- [`aci_smoother()`](https://biometryhub.github.io/acir/reference/aci_smoother.md)
  is an Euler discretisation of the **continuous** backward equation. By
  default,
  [`aci()`](https://biometryhub.github.io/acir/reference/aci.md)
  computes ACI from this smoother.
- The **discrete** Theorem 3 approximation is what
  [`lag_table()`](https://biometryhub.github.io/acir/reference/lag_table.md)
  accumulates and
  [`aci_online()`](https://biometryhub.github.io/acir/reference/aci_online.md)
  returns. Using it with the complete observation record supplies the
  reference distribution for every CIR divergence.

These schemes need not agree at finite \Delta t. Smoother paths and lag
tables record the scheme in `meta$scheme`, and an `aci_result` records
it in `meta$smoother_scheme`. A path’s finer implementation tag is
separate, in `meta$route`.

### Record the schemes

The lag table `tb` below uses the [dyad setup](#dyad-setup).

``` r

tb <- lag_table(m, ob, mode = "forward", init = init, max_lag = 1)

c(aci          = a$meta$smoother_scheme,
  aci_smoother    = smoo$meta$scheme,
  lag_table    = tb$meta$scheme,
  aci_online    = aci_online(m, ob, lag = Inf, init = init)$meta$scheme)
#>                  aci         aci_smoother            lag_table 
#> "backward_ode_euler" "backward_ode_euler"  "theorem3_discrete" 
#>           aci_online 
#>  "theorem3_discrete"
c(smoother_route = smoo$meta$route,
  table_reference_smoother = tb$meta$reference_smoother)
#>           smoother_route table_reference_smoother 
#>           "backward_ode"  "thmD1_online_complete"
```

`max_lag = 1` builds a narrow table. For each anchor it retains the
divergence at lag zero and, where a later observation is available, at
one observation step. Work therefore grows linearly with the record
length instead of quadratically. Its diagonal has the same values as the
diagonal of a full table.

The gap between the two schemes on this record:

``` r

c(max_abs_gap = max(abs(lt_diag(tb) - a$aci)),
  peak_aci    = max(a$aci))
#> max_abs_gap    peak_aci 
#>   0.1227121   1.5195866
```

The two schemes give different results at this step size. The
predecessor package comparison reported the same ENSO gap in both
implementations: 1.04276e-01 on a scale of 1.09324 (development record).
That agreement supports consistency between the implementations, but
does not establish the accuracy of either discretisation.

Supply a table to
[`aci()`](https://biometryhub.github.io/acir/reference/aci.md) to
calculate ACI from its diagonal using the discrete scheme. The result
records that choice:

``` r

a_discrete <- aci(m, ob, init = init, table = tb)
c(engine = a_discrete$meta$engine,
  scheme = a_discrete$meta$smoother_scheme)
#>              engine              scheme 
#>      "reused_table" "theorem3_discrete"
```

When comparing an ACI curve against a published figure, check which
smoother the figure used before concluding anything from a discrepancy
of this size.

### The fixed-lag online smoother

The comparisons below use the [dyad setup](#dyad-setup), the [lag table
`tb`](#scheme-setup) and [`refused()`](#error-helper).

[`aci_online()`](https://biometryhub.github.io/acir/reference/aci_online.md)
returns the reconstruction at a chosen lag. For the state at index j, it
uses observations through index j + \mathtt{lag}, or through the end of
the record if that comes first. The result records how many future
observation steps were available for each anchor:

``` r

on <- aci_online(m, ob, lag = 20, init = init)
on
#> <da_path_gaussian> kind = online, l = 1, N+1 = 801
on$meta$lag
#> [1] 20
steps_to_end <- length(on$t) - seq_along(on$t)
c(saturated_anchors = sum(on$meta$lag_effective == steps_to_end),
  lag_at_the_start  = on$meta$lag_effective[1],
  lag_at_the_end    = utils::tail(on$meta$lag_effective, 1))
#> saturated_anchors  lag_at_the_start    lag_at_the_end 
#>                21                20                 0
```

Near the end of the record, fewer future observation steps are available
than the requested lag. `lag_effective` records the number actually
used, reaching zero at the final anchor. The comparison above counts the
anchors whose windows reach the end of the record. `meta$saturated` is a
single flag that is `TRUE` only when every anchor’s window does so.
Nothing is padded or extrapolated.

`lag = 0` returns exactly the filter moments. With `lag = Inf`, the
function combines the Theorem 3 updates over the whole record and
returns the lag table’s reference smoother instead of the output from
[`aci_smoother()`](https://biometryhub.github.io/acir/reference/aci_smoother.md).
It approximates the conditional distribution under the continuous-time
model. It does not give the exact conditional distribution under the
discrete model obtained by Euler approximation:

``` r

on_full <- aci_online(m, ob, lag = Inf, init = init)

identical(aci_online(m, ob, lag = 0, init = init)$mean, filt$mean)
#> [1] TRUE
c(full_lag_vs_table_diagonal =
    max(abs(aci_metric(on_full, filt)$total - lt_diag(tb))),
  full_lag_vs_da_smooth = max(abs(on_full$mean - smoo$mean)))
#> full_lag_vs_table_diagonal      full_lag_vs_da_smooth 
#>               4.440892e-16               6.333986e-02
```

That last number compares the smoothed means from the two schemes. The
difference depends on the record. In the recorded ENSO comparison at
`dt = 0.005`, the maximum ACI gaps were 0.104, 0.103, 0.156 and 0.483
for 401, 1001, 2001 and 4001 observation times, respectively
(development record). Those cases show that the gap is not a fixed
offset, without establishing a general relation to record length.

Specify `lag` as a nonnegative integer number of observation steps or
`Inf`. It has no default. For a fixed state dimension, cost is linear in
the record length at each lag, although actual timings can differ:

``` r

lags <- c(1, 20, 400, 800)
setNames(sapply(lags, function(L)
  system.time(aci_online(m, ob, lag = L, init = init))[["elapsed"]]),
  paste0("lag_", lags))
#>   lag_1  lag_20 lag_400 lag_800 
#>   0.010   0.019   0.018   0.002
```

The returned path has `kind = "online"`. `lag_table(smoother = )`
rejects this object instead of accepting it as a complete backward
smoother:

``` r

refused(lag_table(m, ob, mode = "forward", init = init,
                  filter = filt, smoother = on))
#> aci_error_dims: smoother has kind 'online', not 'smoother'.
```

## 6. Numerical diagnostics

These examples use the [dyad setup](#dyad-setup) and
[`refused()`](#error-helper). The ENSO examples define a separate model
and observation record.

### When a covariance is not positive definite

A covariance is positive definite when all its eigenvalues are positive.
For a single variable, this means a positive variance. By default,
`regularize = "none"` stops the calculation if a covariance fails this
requirement. The error has a condition class that a script can catch.
Errors during the state updates identify the calculation, grid index,
time and offending value. Direct input errors may have less context. On
a twentyfold coarser grid, the explicit covariance update overshoots:

``` r

idx    <- seq.int(1L, length(ob$t), by = 20L)
ob_bad <- observed_trajectory(ob$t[idx], ob$x[idx, , drop = FALSE],
                              names = "x")
refused(aci_filter(m, ob_bad, init = init))
#> aci_error_covariance_not_spd: The filter covariance must stay finite and positive definite; it reached -0.1336333 at index 37 (time 7.2), in the explicit Riccati step. The realised observation-noise Gram was accepted against the constructor's relative-conditioning contract at every step of this record, so this is integration instability on a valid observation model: reduce dt or raise nsub. stepper = "implicit" preserves positivity in the forward filter only; the smoother's backward pass is explicit under either stepper. To keep the previous behaviour, call with regularize = "floor"; every floored step is then recorded in the result's meta$regularization. Flooring changes the numerical covariance; it does not establish that the step resolves the dynamics.
```

Setting `regularize = "floor"` allows the calculation to adjust a finite
covariance that is not positive definite. It raises eigenvalues below a
small positive minimum, called the floor, so the updates can continue.
This changes the computed uncertainty and does not establish accuracy.
The setting is available on
[`aci()`](https://biometryhub.github.io/acir/reference/aci.md),
[`aci_filter()`](https://biometryhub.github.io/acir/reference/aci_filter.md),
[`aci_smoother()`](https://biometryhub.github.io/acir/reference/aci_smoother.md),
[`aci_online()`](https://biometryhub.github.io/acir/reference/aci_online.md)
and
[`lag_table()`](https://biometryhub.github.io/acir/reference/lag_table.md).
`options(aci.regularize = "floor")` makes it the default for the
session. Each adjustment is recorded:

``` r

bad <- aci_filter(m, ob_bad, init = init, regularize = "floor")
#> Warning in .cgns_filter_scalar(bundle, init, nsub, validate = validate, :
#> Explicit Riccati step is unstable (max ||Lx' gxx^-1 Lx R|| dt = 2.44 > 1): the
#> covariance can overshoot, leave the positive-definite cone, and oscillate. Use
#> the positivity-preserving implicit stepper, or reduce dt / increase nsub.
#> Warning in .aci_reg_report(rec): regularize = "floor" projected a covariance
#> update back into the positive-definite cone (first at filter_explicit, index
#> 37, time 7.2). The returned moments and every quantity derived from them are
#> regularized, not validated; meta$regularization records every event of this
#> call.
bad$meta$regularization[c("policy", "fired", "n_events")]
#> $policy
#> [1] "floor"
#> 
#> $fired
#> [1] TRUE
#> 
#> $n_events
#> [1] 1
bad$meta$regularization$sites
#>              site              role n first_index first_time worst_value
#> 1 filter_explicit filter covariance 1          37        7.2  -0.1336333
```

The `meta$regularization` record is present even when no covariance was
adjusted. `policy` records the setting, `fired` says whether adjustments
occurred, and `n_events` counts them. Passing a filter to
[`aci_smoother()`](https://biometryhub.github.io/acir/reference/aci_smoother.md)
or
[`lag_table()`](https://biometryhub.github.io/acir/reference/lag_table.md)
includes its earlier adjustments in the new result’s record. These
remain visible even if the later call uses `regularize = "none"` and
permits no new adjustments. The combined record then reports
`policy = "floor"`. The earlier result `a` has no adjustments:

``` r

a$meta$regularization[c("policy", "fired", "n_events")]
#> $policy
#> [1] "none"
#> 
#> $fired
#> [1] FALSE
#> 
#> $n_events
#> [1] 0
nrow(a$meta$regularization$sites)
#> [1] 0
```

A call that adjusts a covariance raises one `aci_warn_regularized`
warning naming the first affected calculation, grid index and time. A
later call also warns when it inherits adjustments from a supplied
filter. A script can catch the warning class, as in this example:

``` r

seen_classes <- character(0)
withCallingHandlers(
  bad2 <- aci_filter(m, ob_bad, init = init, regularize = "floor"),
  warning = function(w) {
    seen_classes <<- c(seen_classes, class(w)[1L])
    invokeRestart("muffleWarning")
  })
seen_classes
#> [1] "aci_warn_riccati_stiff" "aci_warn_regularized"
```

### Compare prior choices and covariance adjustments

The dyad example required covariance adjustments on a coarse grid. The
next example uses the ENSO model with u, h_W and \tau hidden. Reference
variance scales calculated from their initial coefficients differ
substantially, but the default prior gives them all the same variance
and zero covariance between variables. The comparison changes both the
prior and the regularization setting: first the default prior with
adjustments allowed, then a supplied prior with a separate variance for
each variable and no adjustments allowed. The subsection on choosing the
initial prior explains these variance choices.

``` r

m_e  <- aci_enso_model(hidden = c("u", "hW", "tau"))
ob_e <- as_obs(simulate(m_e, seed = 12, t_end = 4, dt = 5e-3, burn_in = 0))

## Ornstein-Uhlenbeck stationary variance scale gyy_ii / (2 |Ly_ii|) for
## each hidden variable, using the coefficients at the first observation.
## The subsection *Choosing the initial prior for several hidden variables*
## explains these reference scales and their limitations.
d0    <- function(f) diag(as.matrix(f(ob_e$t[1], ob_e$x[1, ])))
gyy   <- d0(function(t, x) tcrossprod(m_e$Sy1(t, x)) +
              tcrossprod(m_e$Sy2(t, x)))
ini_e <- list(mean = m_e$meta$ic_default$y0,
              cov  = diag(gyy / (2 * abs(d0(m_e$Ly)))))

a_floor <- aci(m_e, ob_e, regularize = "floor")
#> Warning in .compiled_filter_init(bundle, init): No init$cov supplied; using a
#> diffuse prior. Its opening steps are prior-dominated; a prior far wider than
#> the hidden state's own scale can also destabilise the explicit step, which is a
#> refusal rather than a window to discard.
#> Warning in .cgns_filter_matrix_compiled(bundle, init, stepper = stepper, :
#> Explicit Riccati step is unstable (max ||Lx' gxx^-1 Lx R|| dt = 5.86 > 1): the
#> covariance can overshoot, leave the positive-definite cone, and oscillate. Use
#> the positivity-preserving implicit stepper, or reduce dt / increase nsub.
#> Warning in .aci_reg_report(rec): regularize = "floor" projected a covariance
#> update back into the positive-definite cone (first at filter_explicit, index 2,
#> time 0.005). The returned moments and every quantity derived from them are
#> regularized, not validated; meta$regularization records every event of this
#> call.
a_prior <- aci(m_e, ob_e, init = ini_e)

c(floored_peak      = max(a_floor$aci),
  stated_prior_peak = max(a_prior$aci))
#>      floored_peak stated_prior_peak 
#>      6.000646e+21      1.830865e+00
c(floored_events = a_floor$meta$regularization$n_events,
  stated_events  = a_prior$meta$regularization$n_events)
#> floored_events  stated_events 
#>              2              0
a_floor
#> <aci_result> engine = cgns | peak ACI = 6.001e+21 at t = 0.005
#>   regularized: 2 floor event(s) under regularize = "floor"; see meta$regularization
```

With the supplied prior, the calculation completes without adjusting any
covariance, but that alone does not establish numerical accuracy. With
the default prior and adjustments enabled, ACI peaks at `t = 0.005`,
index 2, where the calculation without adjustments stops. That large
value is computed from modified covariance matrices and cannot be read
as evidence of a stronger influence. Report the regularization setting,
number of adjustments and where they occurred, and investigate the prior
and integration settings before interpreting the result.

### Check a result without covariance adjustments

A calculation without covariance adjustments can also be inaccurate.
Take the structurally independent Brownian null dx = dW_1, dy = dW_2,
whose true information gain is zero at every step and for every prior,
on a single observed interval of length h = 0.07 with prior variance v =
0.1 and the observed path x(t) = 2t:

``` r

null_m <- aci_model(Lx = function(t, x) matrix(0),
                    fx = function(t, x) 0,
                    Ly = function(t, x) matrix(0),
                    fy = function(t, x) 0,
                    Sx1 = function(t, x) matrix(1),
                    Sy2 = function(t, x) matrix(1), k = 1, l = 1)
ob_n  <- observed_trajectory(c(0, 0.07), matrix(c(0, 0.14), ncol = 1))
ini_n <- list(mean = 0, cov = matrix(0.1, 1, 1))

n1  <- aci(null_m, ob_n, init = ini_n, regularize = "none")
n20 <- aci(null_m, ob_n, init = ini_n, nsub = 20, regularize = "none")

c(one_substep = max(n1$aci), twenty_substeps = max(n20$aci))
#>     one_substep twenty_substeps 
#>      1.46601150      0.01407792
c(events_1  = n1$meta$regularization$n_events,
  events_20 = n20$meta$regularization$n_events)
#>  events_1 events_20 
#>         0         0
```

The ACI value computed from the backward smoother is 1.4660115 nats,
against the model’s exact value of zero, although every covariance
remained positive definite and none was adjusted. With `nsub = 20` on
the same record, the value falls to 0.0140779. The recorded check at
`nsub = 10000` still gives 0.0121. These results show why the absence of
covariance adjustments does not establish numerical accuracy. The
[stepper guidance](#steppers) explains why smaller integration steps
alone do not remove this error.

When
[`aci_range()`](https://biometryhub.github.io/acir/reference/aci_range.md)
receives an `aci_result`, it uses the regularization setting stored in
that result instead of the current session option. The exported helpers
[`spd_floor()`](https://biometryhub.github.io/acir/reference/spd_floor.md)
and
[`safe_chol()`](https://biometryhub.github.io/acir/reference/safe_chol.md)
also adjust invalid covariance matrices.
[`spd_floor()`](https://biometryhub.github.io/acir/reference/spd_floor.md)
raises eigenvalues to a positive minimum when needed.
[`safe_chol()`](https://biometryhub.github.io/acir/reference/safe_chol.md)
first tries to factor the supplied matrix, then tries adding
successively larger positive values to its diagonal. It fails if none
can be factored. A successful adjustment factors the modified matrix:

``` r

spd_floor(matrix(c(1, 0, 0, -1e-14), 2, 2))
#>      [,1]  [,2]
#> [1,]    1 0e+00
#> [2,]    0 1e-12
safe_chol(matrix(c(2, 1, 1, 2), 2, 2))
#>          [,1]      [,2]
#> [1,] 1.414214 0.7071068
#> [2,] 0.000000 1.2247449
refused(safe_chol(matrix(-1, 1, 1)))
#> aci_error_spd: Matrix (covariance) is not positive definite even after jitter ladder; min eig = -1.000e+00.
```

### Choosing the initial prior for several hidden variables

The [ENSO comparison](#enso-prior-example) defines `m_e`, `ob_e`,
`ini_e` and `a_prior` used here. Deliberate errors are caught by
[`refused()`](#error-helper).

The prior specifies the hidden state’s assumed mean and uncertainty at
the start of the record. The stepper controls how the equations update
them numerically. A prior with large variances can require smaller
steps. By default,
[`aci_enso_model()`](https://biometryhub.github.io/acir/reference/aci_enso_model.md)
treats h_W and \tau as hidden. The earlier example also treats u as
hidden. Its initial variance scales for u and h_W are much smaller than
the scale for \tau. When `init$cov` is omitted, the default prior uses a
common variance computed from averages of the initial coefficients, with
zero covariance between variables. That variance is much larger than the
initial scales for u and h_W here. The explicit covariance update loses
positive definiteness at index 2, the first update:

``` r

refused(aci(m_e, ob_e))
#> Warning in .compiled_filter_init(bundle, init): No init$cov supplied; using a
#> diffuse prior. Its opening steps are prior-dominated; a prior far wider than
#> the hidden state's own scale can also destabilise the explicit step, which is a
#> refusal rather than a window to discard.
#> aci_error_covariance_not_spd: The filter covariance must stay finite and positive definite; it reached -7.14936 at index 2 (time 0.005), in the explicit Riccati step. The realised observation-noise Gram was accepted against the constructor's relative-conditioning contract at every step of this record, so this is integration instability on a valid observation model: reduce dt or raise nsub. stepper = "implicit" preserves positivity in the forward filter only; the smoother's backward pass is explicit under either stepper. To keep the previous behaviour, call with regularize = "floor"; every floored step is then recorded in the result's meta$regularization. Flooring changes the numerical covariance; it does not establish that the step resolves the dynamics.
```

The run ends at the first update, so discarding an opening window cannot
repair it. The earlier example uses an Ornstein-Uhlenbeck variance scale
`gyy_ii / (2 |Ly_ii|)` for each hidden variable at the first
observation. Here `gyy_ii` is the variance added by its process noise
per unit time, and `|Ly_ii|` is its damping rate. These are reference
scales with coefficients held fixed, not the joint stationary covariance
of the coupled model. A prior for an application should represent its
initial uncertainty, instead of being chosen only to avoid a numerical
refusal:

``` r

diag(ini_e$cov)
#> [1] 0.0032000 0.0008000 0.2836974
a_prior
#> <aci_result> engine = cgns | peak ACI = 1.831 at t = 2.93
a_prior$meta$regularization[c("policy", "fired", "n_events")]
#> $policy
#> [1] "none"
#> 
#> $fired
#> [1] FALSE
#> 
#> $n_events
#> [1] 0
```

The example retains the default explicit stepper, `nsub = 1`, and the
setting `regularize = "none"`. The recursions used by
[`lag_table()`](https://biometryhub.github.io/acir/reference/lag_table.md)
and
[`aci_online()`](https://biometryhub.github.io/acir/reference/aci_online.md)
require one explicit step per observation interval, but also allow
covariance adjustments when `regularize = "floor"`. The range and
smoother examples in sections 3 and 5 use the earlier dyad record, with
shorter portions for some tables.

Varying `nsub` or `stepper` while keeping observations and prior fixed
compares numerical settings on the same inference problem. Agreement is
not an accuracy guarantee. Simulating again at a different `dt` produces
a different record, so that comparison also changes the observations.

``` r

nsubs   <- c(1, 2, 4, 20)
exp_tau <- sapply(nsubs, function(n)
  max(aci(m_e, ob_e, init = ini_e, nsub = n)$aci))
imp_tau <- sapply(c(1, 20), function(n)
  max(aci(m_e, ob_e, init = ini_e, stepper = "implicit", nsub = n)$aci))
setNames(round(c(exp_tau, imp_tau), 6),
         c(paste0("explicit_nsub", nsubs), paste0("implicit_nsub", c(1, 20))))
#>  explicit_nsub1  explicit_nsub2  explicit_nsub4 explicit_nsub20  implicit_nsub1 
#>        1.830865        1.821365        1.816720        1.813052        1.638131 
#> implicit_nsub20 
#>        1.803244
```

The explicit sequence settles near 1.813 and the implicit one climbs
towards it from below. The two schemes are different discretisations and
are not required to agree at `nsub = 1`. The gap measures that
disagreement on this record.

The next example keeps the prior mean fixed and multiplies its
covariance by several factors:

``` r

scales <- c(0.5, 1, 2, 4)
setNames(round(sapply(scales, function(s)
  max(aci(m_e, ob_e, init = list(mean = ini_e$mean,
                                 cov  = s * ini_e$cov))$aci)), 6),
         paste0(scales, "x"))
#>     0.5x       1x       2x       4x 
#> 1.814876 1.830865 1.851048 1.971858
refused(aci(m_e, ob_e, init = list(mean = ini_e$mean, cov = 8 * ini_e$cov)))
#> aci_error_covariance_not_spd: The filter covariance must stay finite and positive definite; it reached -1.710848 at index 2 (time 0.005), in the explicit Riccati step. The realised observation-noise Gram was accepted against the constructor's relative-conditioning contract at every step of this record, so this is integration instability on a valid observation model: reduce dt or raise nsub. stepper = "implicit" preserves positivity in the forward filter only; the smoother's backward pass is explicit under either stepper. To keep the previous behaviour, call with regularize = "floor"; every floored step is then recorded in the result's meta$regularization. Flooring changes the numerical covariance; it does not establish that the step resolves the dynamics.
```

With four times `ini_e$cov`, this calculation completes. With eight
times that covariance, it stops. These two settings do not locate a
general stability boundary. A reported peak depends on the model, the
assumed initial distribution, the observations and the numerical
settings. Report the initial mean and covariance and the integration
settings with it.

The process noise in the observed equations has covariance per unit time

G\_{xx}(t,x)=\Sigma\_{x,1}\Sigma\_{x,1}^{\mathsf T}
+\Sigma\_{x,2}\Sigma\_{x,2}^{\mathsf T}.

The package calls this the observation-noise Gram. It describes noise in
the dynamics, not sensor error. The calculation below checks its
smallest eigenvalue and reciprocal condition number along the observed
record. The matrix remains nonsingular here, so the earlier covariance
failure occurs in numerical integration, not in this requirement on the
model:

``` r

gram <- vapply(seq_along(ob_e$t), function(j) {
  G <- tcrossprod(m_e$Sx1(ob_e$t[j], ob_e$x[j, ])) +
       tcrossprod(m_e$Sx2(ob_e$t[j], ob_e$x[j, ]))
  c(min(eigen(G, symmetric = TRUE, only.values = TRUE)$values), rcond(G))
}, numeric(2))
c(min_eigenvalue = min(gram[1, ]), min_rcond = min(gram[2, ]))
#> min_eigenvalue      min_rcond 
#>    0.000325000    0.002436891
```

Passing the check on G\_{xx} does not ensure accurate integration.
Investigate a smaller integration step or the implicit stepper, and
assess whether the prior represents the intended initial uncertainty. If
G\_{xx} is singular or fails the package’s numerical conditioning check,
the calculation stops before the state updates begin.

## 7. Additional filter options

These examples use `m`, `ob`, `init` and `filt` from the [dyad
setup](#dyad-setup).

### The predictive likelihood

The filter can accumulate a predictive log-likelihood, which measures
how well the model predicts each observed increment from earlier
observations. ACI does not use it, so the calculation can be switched
off:

``` r

filt$meta$loglik
#> [1] 1261.46
is.null(aci_filter(m, ob, init = init, loglik = FALSE)$meta$loglik)
#> [1] TRUE
```

`loglik = FALSE` leaves every ACI quantity unchanged and skips that
calculation.

### Supplying a filter to the smoother

[`aci_smoother()`](https://biometryhub.github.io/acir/reference/aci_smoother.md)
can reuse an unchanged filter from the same run without repeating every
covariance check. Other supplied paths, including reloaded filters, are
validated in full. `force_validate = TRUE` requests validation
unconditionally. This changes the validation work, not the smoother
result:

``` r

identical(aci_smoother(m, ob, filter = filt)$mean,
          aci_smoother(m, ob, filter = filt, force_validate = TRUE)$mean)
#> [1] TRUE
```

## Recording results

Record the model and observed channels, time grid, initial mean and
covariance, numerical settings and any covariance adjustments with an
ACI result. For a range, also record the method, reporting thresholds,
retained lags and status flags. These choices determine what a
comparison between results can support.

Use
[`?aci_filter`](https://biometryhub.github.io/acir/reference/aci_filter.md),
[`?aci_smoother`](https://biometryhub.github.io/acir/reference/aci_smoother.md),
[`?aci_range`](https://biometryhub.github.io/acir/reference/aci_range.md),
[`?lag_table`](https://biometryhub.github.io/acir/reference/lag_table.md)
and
[`?aci_online`](https://biometryhub.github.io/acir/reference/aci_online.md)
for arguments and returned values.

## Evidence

The measurements cited above are recorded in the source repository’s
[development
record](https://github.com/biometryhub/acir/blob/367146eb3441e249d8345eac0dea0d915db3e206/dev/acir-process-rationale.md),
together with the checks used to assess each change. Numbers computed in
this vignette use its own short records and are separate from those
measurements. *Reproducing the reference MATLAB codebase* explains the
evidence behind the package’s fidelity claims and what each comparison
establishes.
