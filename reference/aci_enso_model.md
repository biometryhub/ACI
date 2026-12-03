# Six-variable stochastic conceptual ENSO model (andreou2026aci SI via chen2022enso eqs. 1a-1f).

Constructs the six-variable ENSO system split into an observed and a
hidden component at `hidden`. `I` must remain observed, and so must `TC`
unless the zeroth-order approximation below is requested. The
coefficients are the fixed-state ones of the ACI_code conditional ENSO
scripts. The constructor's default partition is
`hidden = c("hW", "tau")`.

## Usage

``` r
aci_enso_model(
  hidden = c("hW", "tau"),
  sigma_E = NULL,
  lambda = 2/60,
  params = NULL,
  variant = "aci_code",
  observations = c("reduced", "full"),
  approximation = c("exact", "zeroth_order_c1"),
  prescribed = NULL,
  matlab_defect_compat = FALSE
)
```

## Arguments

- hidden:

  Character vector naming hidden ENSO variables.

- sigma_E:

  Eastern-Pacific temperature noise amplitude.

- lambda:

  Decay rate for the diversity index.

- params:

  Optional complete parameter list overriding the preset.

- variant:

  Parameter and coefficient convention.

- observations:

  Observation set the estimand is defined on, `"reduced"` or `"full"`.
  `"reduced"` is defined for `hidden = "tau"` and `hidden = "TC"`, where
  it is the default and, for `"TC"`, the only value; every other
  partition is `"full"`. For `hidden = "tau"` observations are still
  supplied on all five observed channels either way, and `"reduced"`
  prescribes `u` and `h_W` from them instead of assimilating them.

- approximation:

  Either `"exact"`, the conditionally linear split of the six-state
  drift, or `"zeroth_order_c1"`, the `T_C`-hidden substitution
  `c1(t, TC) -> c1(t, 0)` described above. `"zeroth_order_c1"` is
  defined only for `hidden = "TC"`, and `hidden = "TC"` requires it.

- prescribed:

  For `hidden = "TC"` only, and then required: a data frame or named
  list carrying `t`, `u`, `hW` and `tau` as equal-length numeric series
  on one strictly increasing uniform time grid. Other elements, such as
  the remaining channels of a simulated path, are ignored.

- matlab_defect_compat:

  For `hidden = "TC"` only. The default `FALSE` includes `gamma_C * h_W`
  in the hidden drift. Here `h_W` is the western Pacific thermocline
  depth anomaly. `gamma_C` (the R parameter `gamma`) scales its
  contribution to the central Pacific sea surface temperature anomaly
  `T_C`. Set `TRUE` to omit this contribution as the reference script's
  filter and smoother do. Omitting the term can change the reconstructed
  means and ACI. It leaves covariances unchanged. The MATLAB vignette
  shows the [comparison and other differences from the
  script](https://biometryhub.github.io/acir/doc/vignette-3-matlab.html#tc-compatibility).

## Value

A `cgns_model` for the chosen ENSO partition, ready for assimilation.
Partitions other than `hidden = "TC"` also support
[`simulate()`](https://rdrr.io/r/stats/simulate.html). The `TC`
approximation requires prescribed input series and refuses simulation.

## Prior for several hidden variables

Supply the hidden state's initial mean and covariance through `init` in
[`aci()`](https://biometryhub.github.io/acir/reference/aci.md) or
[`aci_filter()`](https://biometryhub.github.io/acir/reference/aci_filter.md).
If `init$cov` is omitted, the package uses the same variance for all
hidden variables and zero covariances between them. With this default,
the first covariance update fails in the example below.

The example instead calculates a separate reference variance for each
hidden variable from its initial noise and damping coefficients. These
are reference scales for individual variables, not the joint stationary
covariance of the coupled model. For an application, choose `init` to
represent the initial uncertainty and assess sensitivity to the prior
and numerical settings. The advanced vignette illustrates these choices
in [Compare prior choices and covariance
adjustments](https://biometryhub.github.io/acir/doc/vignette-2-advanced.html#enso-prior-example).

## T_C hidden (zeroth-order)

The six-state ENSO system is not conditionally Gaussian with `T_C`
hidden: the damping `c_1(t, T_C) T_C` is cubic in `T_C`. `ACI_code`'s
`ENSO_model_cond_ACI_T_C_unobs.m` restores conditional linearity by a
zeroth-order Taylor expansion of `c_1` about the climatology `T_C = 0`,
replacing the state-dependent damping with the time-only series
`r_C - c_1(t, 0)`. `approximation = "zeroth_order_c1"` builds that
inference model: observed `(T_E, I)`, hidden `T_C`, with `u`, `h_W` and
`tau` entering as known input series, called prescribed forcings,
supplied through `prescribed`. The six-variable simulator keeps the full
nonlinear `c_1(t, T_C)`, while the filter and smoother numerically
approximate the moments of the model with `c_1` frozen.
[`simulate()`](https://rdrr.io/r/stats/simulate.html) is refused on the
result for that reason; generate a path from
`aci_enso_model(hidden = c("u", "hW", "tau"))` and build this model from
it.

The prescribed series are looked up by index on the grid they were
supplied on, never interpolated, and assimilation refuses an observation
grid that is not that grid.

## Observation set for the tau partition

`hidden = "tau"` has two estimands, and they are not the same causal
quantity. `observations = "reduced"`, the default for that partition, is
the reference script's: the observed process is `(T_C, T_E, I)`, and `u`
and `h_W` enter the target drifts as known input series instead of as
assimilated channels (`ENSO_model_cond_ACI_tau_unobs.m:1020-1039`,
`:1136-1141`). `observations = "full"` assimilates all five observed
channels `(u, h_W, T_C, T_E, I)` and so uses strictly more information:
both prescribed drifts carry `tau` (`Lx[u] = -0.0407`,
`Lx[h_W] = -0.0814`), and prescribing them reproduces their effect on
the `T_C`/`T_E` drift but not their innovations, the differences between
observed changes and the changes predicted by the filter.

The script asserts the two agree. On a 4001-point source-derived path
they do not: filter means differ by up to 0.247, the ACI series by up to
0.776 - about three times its own mean level, with Pearson correlation
0.905 - while the time-averaged ACI differs by about 0.5%. On that
record, similar averages accompany substantial differences in the
time-resolved curves. Other records need not give similar averages. Any
fidelity claim must name which observation set it reproduces.
`meta$observations` records which one a model carries.

## References

Andreou, M., Chen, N. and Bollt, E. (2026). Assimilative causal
inference. *Nature Communications* **17**, 1854.
[doi:10.1038/s41467-026-68568-0](https://doi.org/10.1038/s41467-026-68568-0)

Chen, N., Fang, X. and Yu, J.-Y. (2022). A multiscale model for El Nino
complexity. *npj Climate and Atmospheric Science* **5**, 16.
arXiv:2104.07174.

## Examples

``` r
aci_enso_model()
#> <cgns_model> 'ENSO6[aci_code] (hW,tau hidden)': k = 4 observed, l = 2 hidden

# The T_C-hidden partition is not self-contained: it needs the u, h_W and
# tau series it treats as prescribed forcings.
sim <- simulate(aci_enso_model(hidden = c("u", "hW", "tau")),
                seed = 1, t_end = 1, dt = 0.005)
path <- data.frame(t = sim$obs$t, u = sim$hidden[, 1],
                   hW = sim$hidden[, 2], tau = sim$hidden[, 3])
aci_enso_model(hidden = "TC", approximation = "zeroth_order_c1",
            prescribed = path)
#> <cgns_model> 'ENSO6[aci_code] (TC hidden, zeroth-order c1)': k = 2 observed, l = 1 hidden

# Reconstructing u, h_W and tau with a separate reference variance for each.
# gyy_ii / (2 |Ly_ii|) is an Ornstein-Uhlenbeck scale evaluated at the first
# observation, with coefficients held fixed. These separate scales are not
# the joint stationary covariance of the model. Default explicit stepper,
# nsub = 1.
m   <- aci_enso_model(hidden = c("u", "hW", "tau"))
ob  <- as_obs(simulate(m, seed = 12, t_end = 4, dt = 0.005, burn_in = 0))
d0  <- function(f) diag(as.matrix(f(ob$t[1], ob$x[1, ])))
gyy <- d0(function(t, x) tcrossprod(m$Sy1(t, x)) + tcrossprod(m$Sy2(t, x)))
Ly  <- d0(m$Ly)
ini <- list(mean = m$meta$ic_default$y0, cov = diag(gyy / (2 * abs(Ly))))
diag(ini$cov)                      # 0.0032, 0.0008, 0.283697
#> [1] 0.0032000 0.0008000 0.2836974
a <- aci(m, ob, init = ini)
max(a$aci)                         # 1.830865
#> [1] 1.830865
a$meta$regularization[c("policy", "fired", "n_events")]
#> $policy
#> [1] "none"
#> 
#> $fired
#> [1] FALSE
#> 
#> $n_events
#> [1] 0
#> 

# Omitting init assigns the same variance to all hidden variables. It is
# much larger than the u and h_W reference scales, and the first update fails.
e <- tryCatch(suppressWarnings(aci(m, ob)), error = function(e) e)
class(e)[1]
#> [1] "aci_error_covariance_not_spd"
c(index = e$index, time = e$time, value = e$value)
#>    index     time    value 
#>  2.00000  0.00500 -7.14936 

# \donttest{
# Checks on the configuration above, not alternatives to it. Sub-steps
# with this prior need no covariance corrections and give about 1.81. Increasing
# nsub alone does not establish convergence to the exact posterior (see
# ?aci_filter). The explicit and implicit schemes are not required to agree
# at a finite step. This is a self-consistency check on one record, not an
# accuracy guarantee.
max(aci(m, ob, init = ini, nsub = 20)$aci)                    # 1.813052
#> [1] 1.813052
max(aci(m, ob, init = ini, stepper = "implicit", nsub = 20)$aci)
#> [1] 1.803244

# More sub-steps allow the automatic prior to run, but it gives a different
# result. Changing the prior changes the inference problem.
max(suppressWarnings(aci(m, ob, nsub = 20))$aci)              # 4.821106
#> [1] 4.821106
max(suppressWarnings(aci(m, ob, stepper = "implicit"))$aci)   # 4.821235
#> [1] 4.821235

# Scaling this prior by 0.5 to 4 requires no covariance corrections on this
# record. A scale of 8 is refused at index 2 in the recorded comparison.
vapply(c(0.5, 1, 2, 4), function(s) {
  max(aci(m, ob, init = list(mean = ini$mean, cov = s * ini$cov))$aci)
}, numeric(1))
#> [1] 1.814876 1.830865 1.851048 1.971858
# }
```
