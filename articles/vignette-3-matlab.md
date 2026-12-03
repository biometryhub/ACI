# Reproducing the reference MATLAB codebase

Use this guide when comparing acir results with the reference MATLAB
implementation `ACI_code` or choosing settings to match it. It explains
which models and numerical results have been compared, where acir
differs, and what the evidence establishes.

For a first analysis, start with *Assimilative causal inference (ACI) in
R*
([`vignette("vignette-1-intro")`](https://biometryhub.github.io/acir/articles/vignette-1-intro.md)).
[The closed-form ACI
engine](https://biometryhub.github.io/acir/articles/vignette-2-advanced.md)
([`vignette("vignette-2-advanced")`](https://biometryhub.github.io/acir/articles/vignette-2-advanced.md))
explains the package’s arguments.

These R examples use simulated records and require
[`library(acir)`](https://github.com/biometryhub/acir). They do not
execute the MATLAB scripts or need a MATLAB installation.

The [common comparison settings](#comparison-settings) apply to
reconstructions and ACI curves. CIR comparisons also require the [range
settings](#range-settings).

| Comparison task | Section |
|----|----|
| Check what a built-in model reproduces | [Model provenance](#model-provenance) |
| Reconstruct hidden central Pacific temperature | [The TC approximation](#tc-approximation) and [the omitted contribution](#tc-compatibility) |
| Match a conditional script’s first update | [First-update convention](#first-update) |
| Choose the observations used with hidden tau | [Two observation sets](#tau-observations) |
| Compare a causal influence range | [Range settings](#range-settings) |
| Assess a correspondence claim | [Evidence](#evidence) |

Two kinds of agreement must be distinguished. **Coefficient and
inference agreement** compares the coefficients evaluated along the same
observed record, followed by the filter, smoother and ACI results. The
comparison uses matching parameters, initial distributions for the
hidden variables, observation sets and numerical settings. Agreement is
limited to the cases, quantities and tolerances documented in the
evidence records. **Pathwise simulator agreement** would mean that
[`simulate()`](https://rdrr.io/r/stats/simulate.html) generates the same
trajectories as the MATLAB script. That is not claimed here.

## 1. Match the comparison settings

### Common requirements

For any comparison, match the observed record and channels, model
parameters, initial distribution and numerical settings. For
reconstructed states and ACI, check the smoother scheme and any
covariance adjustments. An ACI result records these in
`meta$smoother_scheme` and `meta$regularization`:

- `meta$smoother_scheme` distinguishes numerical integration of the
  continuous backward equation from a discrete recursion based on
  Theorem 3. Both are finite-step approximations. Agreement with a
  reference recursion does not establish accuracy for the continuous
  model. *The closed-form ACI engine*, section 5, reports their
  differences on the saved comparison record.
- A `meta$regularization$policy` value of `"floor"` means covariance
  adjustments were allowed by the selected `regularize` setting, or were
  inherited from a filter or lag table used in the calculation. The full
  `meta$regularization` list reports whether any covariance was
  adjusted, how many times and where. *The closed-form ACI engine*,
  section 6, explains the adjustment.

### Settings for causal influence ranges

When comparing CIR, also match the range calculation and its reporting
conventions. These settings are additional to the [common
requirements](#comparison-settings):

- `method` distinguishes the objective range, which averages ranges
  calculated at different thresholds, from the reference script’s ratio
  of the row’s time integral to its peak. `bound` also records whether
  rows were truncated. The two calculations are not interchangeable: the
  predecessor R package used “objective” to name the ratio.
- `meta$quadrature` covers the `"matlab_eps_grid"` compatibility mode
  and the `"simpson"` / `"sum"` split between the ACI and FBCIR
  reference scripts.
- `meta$convention` distinguishes the reference script’s count from the
  paper’s lag time. The count adds one observation step to the last lag
  exceeding the threshold. Both conventions return zero when nothing
  exceeds it.

The CIR arguments are documented in *The closed-form ACI engine*,
section 3, with examples of how the choices change the reported ranges.

### Recorded settings

This dyad example prints the common and CIR settings. The later model
examples do not use the objects created here.

``` r

m    <- aci_dyad_model()
sim  <- simulate(m, seed = 7, t_end = 4, dt = 0.01, burn_in = 1)
ob   <- as_obs(sim)
init <- list(mean = 0, cov = matrix(1, 1, 1))
a    <- aci(m, ob, init = init)
fc   <- aci_range(a, anchors = seq(1L, length(ob$t), by = 20L))
#> Warning in .forward_cir_compiled(bundle, filter = x$paths$filter, init =
#> x$handles$init, : 1 forward CIR values masked (M < 1e-05); interpret CIRs
#> jointly with the ACI metric (Andreou & Chen 2026, Remark B.4).

c(smoother_scheme = a$meta$smoother_scheme,
  regularization  = a$meta$regularization$policy,
  cir_method      = fc$method,
  cir_bound       = fc$bound,
  cir_quadrature  = fc$meta$quadrature,
  cir_convention  = fc$meta$convention)
#>        smoother_scheme         regularization             cir_method 
#>   "backward_ode_euler"                 "none"                "exact" 
#>              cir_bound         cir_quadrature         cir_convention 
#> "layer_cake_objective"              "simpson"                "count"
```

## 2. What is claimed, model by model

Three constructors carry the reference codebase’s models. Each records
its provenance and how far the correspondence has been checked:

``` r

aci_dyad_model()$meta$provenance
#> [1] "andreou2026aci Sections 3.1 and SI.4.1; ACI_code-main/dyad_interaction_model.m"
aci_dyad_model()$meta$source_status
#> [1] "paper + MATLAB checked"
aci_enso_model(hidden = "tau")$meta$source_partition
#> [1] "tau"
aci_enso_model(hidden = "tau")$meta$matlab_simulator_parity
#> [1] FALSE
aci_predprey_model(hidden = "prey")$meta$provenance
#> [1] "andreou2026aci SI.4.2; ACI_code noisy_predator_prey_model.m"
aci_predprey_model(hidden = "prey")$meta$source_status
#> [1] "paper + MATLAB checked"
aci_predprey_model(hidden = "prey")$meta$matlab_simulator_parity
#> [1] TRUE
```

The ENSO family records `matlab_simulator_parity = FALSE` because
[`simulate()`](https://rdrr.io/r/stats/simulate.html) uses
Euler-Maruyama throughout, while the MATLAB ENSO scripts use Euler
updates for the interannual variables and Milstein-style updates for I
and \tau.

### The predator-prey partitions

The stochastic Lotka-Volterra example of the supplementary material is
supplied as two partitions through
[`aci_predprey_model()`](https://biometryhub.github.io/acir/reference/aci_predprey_model.md),
because the MATLAB file contains sequential direction-specific blocks:
one run treats the prey as hidden, a later one treats the predator as
hidden, and they are separate causal questions on the same system. The
package keeps them separate, and the metric answers each on its own
model:

``` r

mp_prey <- aci_predprey_model(hidden = "prey")
mp_pred <- aci_predprey_model(hidden = "predator")
c(prey_hidden = mp_prey$meta$vars$hidden,
  prey_observed = mp_prey$meta$vars$observed,
  predator_hidden = mp_pred$meta$vars$hidden,
  predator_observed = mp_pred$meta$vars$observed)
#>       prey_hidden     prey_observed   predator_hidden predator_observed 
#>            "prey"        "predator"        "predator"            "prey"

sp_prey <- simulate(mp_prey, seed = 11, t_end = 20, dt = 0.01, burn_in = 5)
sp_pred <- simulate(mp_pred, seed = 11, t_end = 20, dt = 0.01, burn_in = 5)
a_prey  <- aci(mp_prey, as_obs(sp_prey),
               init = list(mean = mp_prey$meta$ic_default$y0,
                           cov = matrix(1, 1, 1)))
a_pred  <- aci(mp_pred, as_obs(sp_pred),
               init = list(mean = mp_pred$meta$ic_default$y0,
                           cov = matrix(1, 1, 1)))
c(peak_prey_hidden = max(a_prey$aci), peak_predator_hidden = max(a_pred$aci))
#>     peak_prey_hidden peak_predator_hidden 
#>            0.9290962            2.3191319
```

These peaks describe different hidden states on separately simulated
records. They do not rank the two directions on a shared predator-prey
record. For that comparison, both partitions would need the same
underlying record and specified initial distributions and numerical
settings. Each partition can also be compared with its own decoupled
behaviour.

[`aci_predprey_model()`](https://biometryhub.github.io/acir/reference/aci_predprey_model.md)
records `source_status = "paper + MATLAB checked"`: its coefficients are
compared with the authors’ source in the package tests.
`matlab_simulator_parity = TRUE` records that
[`simulate()`](https://rdrr.io/r/stats/simulate.html) and
`noisy_predator_prey_model.m` both use Euler-Maruyama. The
`simulation_convention` field limits this claim to the numerical scheme.
Their random-number streams differ, so identical simulated trajectories
are not claimed.

## 3. Reconstructing TC with an approximation

The [TC setup](#tc-setup) supplies the model and inputs used in the
[omitted-contribution comparison](#tc-compatibility).

[`aci_enso_model()`](https://biometryhub.github.io/acir/reference/aci_enso_model.md)
covers the five hidden partitions of the reference codebase. Four of
them split the six-state drift exactly. The fifth, T_C hidden, cannot:
the damping c_1(t, T_C)\\T_C is cubic in T_C, so the system is not
conditionally Gaussian with T_C withheld, and the reference script
restores conditional linearity by freezing c_1 at the climatology T_C =
0. The constructor requires that substitution to be named, and the model
it returns takes (T_E, I) as its observed channels. The supplied u, h_W
and \tau series enter its equations as known inputs, called prescribed
forcings. Their values are read at the matching indices of the supplied
time grid.

### Set up the TC comparison

``` r

mj   <- aci_enso_model(hidden = c("u", "hW", "tau"))
sj   <- simulate(mj, seed = 21, t_end = 4, dt = 5e-3, burn_in = 1)
path <- data.frame(t = sj$obs$t, u = sj$hidden[, 1], hW = sj$hidden[, 2],
                   tau = sj$hidden[, 3])

mtc <- aci_enso_model(hidden = "TC", approximation = "zeroth_order_c1",
                      prescribed = path)
mtc
#> <cgns_model> 'ENSO6[aci_code] (TC hidden, zeroth-order c1)': k = 2 observed, l = 1 hidden
c(observed = paste(mtc$meta$vars$observed, collapse = ", "),
  prescribed = paste(mtc$meta$vars$prescribed, collapse = ", "),
  approximation = mtc$meta$approximation)
#>          observed        prescribed     approximation 
#>           "TE, I"      "u, hW, tau" "zeroth_order_c1"
```

A small helper catches the error shown below and prints its condition
class and message, so the example can continue:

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

The filter and smoother numerically approximate the means and
covariances of the model with c_1 frozen at T_C = 0, instead of those of
the original six-state system. This constructor refuses simulation and
names a constructor for the full system:

``` r

refused(simulate(mtc, seed = 1, t_end = 1, dt = 5e-3))
#> aci_error_model_contract: 'ENSO6[aci_code] (TC hidden, zeroth-order c1)' is an inference-only model: its coefficients approximate a larger system that it cannot itself generate. L_y is the time-only series r_C - c1(t, 0), a zeroth-order Taylor expansion of the cubic damping about the climatology TC = 0 (ENSO_model_cond_ACI_T_C_unobs.m:1052, :1150). The filter and smoother moments are those of this approximating model, not of the six-state system, whose simulator keeps the full nonlinear c1(t, TC) (:1105-1106, :1124). Simulate the full system with aci_enso_model(hidden = c("u", "hW", "tau"), variant = "aci_code") and build this model from that path.
```

## 4. Choose whether to reproduce the omitted contribution

This comparison uses `sj`, `path` and `mtc` from the [TC
setup](#tc-setup).

By default, the model with T_C hidden includes \gamma_C h_W in its
drift, the deterministic rate of change. Here h_W is the anomaly in
western Pacific thermocline depth, and \gamma_C sets its contribution to
the central Pacific sea surface temperature anomaly T_C. The thermocline
is the layer where water temperature changes rapidly with depth.

The reference script includes this contribution when simulating T_C, but
omits it from the forcing used by its filter and smoother. Setting
`matlab_defect_compat = TRUE` asks
[`aci_enso_model()`](https://biometryhub.github.io/acir/reference/aci_enso_model.md)
to omit the same contribution. This changes the reconstructed means and
ACI, while leaving the covariance sequences unchanged because the term
enters only the mean equations:

``` r

obc    <- observed_trajectory(sj$obs$t,
                              cbind(TE = sj$obs$x[, "TE"], I = sj$obs$x[, "I"]))
init_c <- list(mean = sj$obs$x[1, "TC"], cov = matrix(0.1, 1, 1))
mtd    <- aci_enso_model(hidden = "TC", approximation = "zeroth_order_c1",
                         prescribed = path, matlab_defect_compat = TRUE)

f_inc  <- aci_filter(mtc, obc, init = init_c)   # TC drift includes gamma * hW
f_omit <- aci_filter(mtd, obc, init = init_c)   # TC drift omits gamma * hW
a_inc  <- aci(mtc, obc, init = init_c)
a_omit <- aci(mtd, obc, init = init_c)

identical(f_inc$cov, f_omit$cov)        # an identity, not a tolerance
#> [1] TRUE
c(filter_mean_gap  = max(abs(f_inc$mean - f_omit$mean)),
  aci_gap          = max(abs(a_inc$aci - a_omit$aci)),
  integrated_ratio = sum(a_omit$aci) / sum(a_inc$aci))
#>  filter_mean_gap          aci_gap integrated_ratio 
#>       0.01268602       0.20901185       1.23047787
```

Keep the default to include \gamma_C h_W (`gamma * hW` in the R model).
Select `matlab_defect_compat = TRUE` when reproducing the script’s
omission, and report that choice. The switch does not reproduce every
script convention: the package evaluates seasonal coefficients at each
state time, whereas the MATLAB stored arrays evaluate them one step
ahead after the first element. `meta$coefficient_phase` and
`meta$coefficient_phase_note` record that distinction.

## 5. The first update in the conditional scripts

The observation precision matrix is the inverse of G\_{xx}, the
covariance per unit time of the noise driving the observed variables.
The reference conditional scripts include all observed variables in the
first stored precision matrix. Later matrices are masked to give weight
only to the selected observations.

The `first_step` argument controls this difference. The default,
`"uniform"`, applies the mask at every time. `"matlab"` leaves the first
matrix unmasked, matching the reference scripts:

``` r

me     <- aci_enso_model(hidden = "hW")
se     <- simulate(me, seed = 12, t_end = 4, dt = 5e-3, burn_in = 1)
obe    <- as_obs(se)
init_e <- list(mean = me$meta$ic_default$y0, cov = matrix(0.1, 1, 1))

by_target <- aci_conditional(target = "TC", method = "mask")
by_matlab <- aci_conditional(target = "TC", method = "mask",
                             first_step = "matlab")

f_u  <- aci_filter(me, obe, init = init_e, conditional = by_target)
f_m  <- aci_filter(me, obe, init = init_e, conditional = by_matlab)
a_tc <- aci(me, obe, init = init_e, conditional = by_target)
a_m  <- aci(me, obe, init = init_e, conditional = by_matlab)

c(step2_filter_mean_gap = abs(f_u$mean[2] - f_m$mean[2]),
  step2_relative        = abs(f_u$mean[2] - f_m$mean[2]) / abs(f_u$mean[2]),
  last_step_gap         = abs(f_u$mean[nrow(f_u$mean)] -
                              f_m$mean[nrow(f_m$mean)]),
  peak_aci_gap          = max(a_tc$aci) - max(a_m$aci),
  integrated_relative   = sum(a_m$aci) / sum(a_tc$aci) - 1)
#> step2_filter_mean_gap        step2_relative         last_step_gap 
#>           0.311642248           5.639302856           0.004861257 
#>          peak_aci_gap   integrated_relative 
#>          -0.277286818          -0.142954074
```

On this record of 801 observation times, changing the first precision
matrix affects later filter updates. The output shows the difference
between the filter means at the final observation, along with changes in
ACI. `first_step = "matlab"` applies only to `method = "mask"`. It has
no effect when the mask itself does not affect the calculation.

## 6. Choose the observed effects for the \tau partition

The reference script with \tau hidden assimilates (T_C, T_E, I) and
supplies u and h_W as known series in the equations. It states that this
“will yield the same results” as assimilating all five observed
variables. On the record below, the results differ. The observed changes
in u and h_W carry information about \tau. Supplying those series only
as forcing retains their effects on the drift but excludes their
assimilation updates.

The constructor’s `observations` argument selects between these two
estimands, which use different sets of observed effects.
`observations = "reduced"` selects the reference script’s set and is the
default when \tau is hidden. The assimilation functions apply it
automatically and refuse an additional `conditional` argument.
`observations = "full"` assimilates all five observed variables:

``` r

mt_red  <- aci_enso_model(hidden = "tau")
mt_full <- aci_enso_model(hidden = "tau", observations = "full")
c(default = mt_red$meta$observations, alternative = mt_full$meta$observations)
#>     default alternative 
#>   "reduced"      "full"
mt_red$meta$estimand_nontarget
#> <aci_conditional_spec> x_B = {1, 2}, method = reduce

st     <- simulate(mt_full, seed = 3, t_end = 8, dt = 5e-3, burn_in = 1)
obt    <- as_obs(st)
init_t <- list(mean = mt_red$meta$ic_default$y0, cov = matrix(0.1, 1, 1))

a_reduced <- aci(mt_red,  obt, init = init_t)
a_full    <- aci(mt_full, obt, init = init_t)

Lx_tau <- sapply(seq_along(obt$t),
                 function(j) abs(drop(mt_full$Lx(obt$t[j], obt$x[j, ]))))
setNames(round(apply(Lx_tau, 1, max), 5), mt_full$meta$vars$observed)
#>       u      hW      TC      TE       I 
#> 0.04368 0.08737 0.17473 0.21842 0.00000

c(peak_full        = max(a_full$aci),
  peak_reduced     = max(a_reduced$aci),
  max_abs_diff     = max(abs(a_full$aci - a_reduced$aci)),
  mean_ratio       = mean(a_reduced$aci) / mean(a_full$aci),
  pearson          = cor(a_full$aci, a_reduced$aci))
#>    peak_full peak_reduced max_abs_diff   mean_ratio      pearson 
#>    1.3300178    1.1042079    0.3462538    0.9578252    0.9088972
```

Observations are supplied on all five channels either way. What changes
is which of them are assimilated and which are read as known forcing.

The saved measurement on the shared comparison record, kept in the
[development record linked below](#evidence), found time-resolved ACI
differing by up to 0.776, with Pearson correlation 0.905. The
*time-averaged* ACI differed by about 0.5%. On that record, similar
averages therefore accompanied substantial differences in the
time-resolved curves. The two observation sets need not give similar
averages on other records.

The two forms are therefore **different estimands**, and any fidelity
claim has to say which observation set it reproduces.
`meta$observations` records which one a model carries, and the
development record has the measurements behind the choice of default.

## 7. What the evidence establishes

Fidelity claims in this package depend on the kind of evidence behind
them, and the kinds are not interchangeable.

- A **MATLAB harness adapted from the authors’ scripts** supplies the
  dyad and predator-prey reference outputs. These harnesses are programs
  run locally to generate saved reference files, called fixtures. The
  authors did not ship those files. Their provenance and the quantities
  compared are recorded in the fixture manifests and the source
  repository’s [evidence
  register](https://github.com/biometryhub/acir/blob/367146eb3441e249d8345eac0dea0d915db3e206/acir/inst/evidence/register.csv).
- A **source-derived reference** uses inputs and calculations drawn from
  the reference scripts. Six registered comparisons use saved outputs
  from the predecessor package `aci` 0.0.30. Those establish agreement
  with that implementation, without an independent MATLAB execution.
- An **independent transcription** re-implements published equations or
  a script’s calculations separately from the package, in R or MATLAB,
  and compares the results. The T_C fixtures are of this kind. Their
  reference values were generated by
  [`make-tc-fixtures.R`](https://github.com/biometryhub/acir/blob/367146eb3441e249d8345eac0dea0d915db3e206/acir/tools/fixtures/make-tc-fixtures.R)
  in the source repository. No MATLAB was executed to make them, so this
  comparison is between two transcriptions, without executing the
  authors’ MATLAB script.
- **Analytic identities** are checks that must hold by construction,
  such as the two covariance sequences in section 4 being exactly
  identical because the omitted term enters only the mean equations.
  They are checked for exact equality instead of agreement within a
  tolerance.
- **Package-to-package agreement** between two R implementations sharing
  a fixture set is shared evidence, not an independent reference. It
  helps locate a disagreement but does not by itself establish MATLAB
  fidelity.
- **Behavioural tests** fix the package’s own contracts, such as which
  inputs are refused. They say nothing about the reference at all.

The measurements cited above by name are in the source repository’s
[development
record](https://github.com/biometryhub/acir/blob/367146eb3441e249d8345eac0dea0d915db3e206/dev/acir-process-rationale.md),
which records each adopted change with the measurement and the checks
used to assess it. Numbers computed in this vignette are computed on its
own short records and are not those measurements.

## Reporting a comparison

State which record and reference you compared, the quantity and
tolerance, and the settings that differed from the defaults. For a
discrepancy, check the observation set, initial distribution, smoother
and relevant compatibility settings, including range settings for CIR.
Similar peaks or averages alone do not establish agreement of the
time-resolved results.
