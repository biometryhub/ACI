# Assimilative causal inference (ACI) in R

This tutorial takes you from a simulated observation record to a
reconstruction, an ACI curve and a forward influence range. You need
basic R and an installed copy of acir. Load it with
[`library(acir)`](https://github.com/biometryhub/acir). The simulation
supplies a hidden path for comparison. Your own observations need not
include that path.

## 1. The question

Assimilative causal inference (Andreou, Chen and Bollt, 2026) treats
causality as an inverse problem. A model describes how an observed
process x and a candidate cause y evolve together. Here y is called
hidden because its values are not supplied as observations for the
calculation. ACI asks whether the future of x carries information about
y_t that the past of x did not. If it does, y influenced x under the
supplied model, and the amount of new information is the strength of
that influence at time t. The answer is computed along one trajectory
instead of being averaged across trajectories. It depends on the model,
observation record and initial distribution assumed for y (the prior).
It is not an empirically identified causal effect or a significance
test. A positive computed value can also reflect numerical error.

The causal influence range (Andreou and Chen, 2026) extends the question
from strength to duration: for how long does an influence planted at
time t persist, and how far back did the precursors of an event reach.
This release computes the forward range.

## 2. The model comes first

In a regression workflow the model is the output:
[`lm()`](https://rdrr.io/r/stats/lm.html) is handed data and returns
coefficients. Here the model is the input, a statement of how the
observed and hidden variables evolve and how noisy each is, supplied
before the question is asked. You can use a built-in model such as
[`aci_dyad_model()`](https://biometryhub.github.io/acir/reference/aci_dyad_model.md),
or supply its coefficient functions through
[`aci_model()`](https://biometryhub.github.io/acir/reference/aci_model.md).
The package does not learn the model from the record. The [model
guide](https://biometryhub.github.io/acir/articles/vignette-2-advanced.html#models-and-observations)
explains the requirements and constructor choices.

## 3. A worked example

The separate filter and smoother calls let you inspect the
reconstructions compared by
[`aci()`](https://biometryhub.github.io/acir/reference/aci.md).

The example uses a dyad: two coupled scalar processes, with x_1 observed
and y hidden. The `d_x` and `d_y` parameters set damping, `f_x` and
`f_y` set constant forcing, `s_x` and `s_y` set process-noise
amplitudes, and `gamma` sets their coupling. The example simulates both
processes and holds the hidden path aside to check the reconstruction
against.

``` r

truth <- aci_dyad_model(params = list(d_x = 1, gamma = 2, f_x = 1.5, s_x = 0.7,
                                      d_y = 1, f_y = 0.5, s_y = 2))
sim <- simulate(truth, seed = 8, t_end = 5, dt = 5e-3, burn_in = 1)
dat <- data.frame(t = sim$obs$t, x1 = sim$obs$x[, 1], y = sim$hidden[, 1])
head(dat, 3)
#>       t       x1         y
#> 1 0.000 1.221123 0.4218527
#> 2 0.005 1.198887 0.4526444
#> 3 0.010 1.194724 0.5773667
```

The engine takes an observation object instead of a data frame, so the
observed column goes through
[`observed_trajectory()`](https://biometryhub.github.io/acir/reference/observed_trajectory.md).
That call is also the way in for your own data. It requires a finite
value for every observed variable at each time, with equal spacing
between the supplied times. It derives the time step from that spacing.
The observed path is treated as noise-free. The model can include
process noise, but this interface does not account for additional
measurement error.

``` r

ob <- observed_trajectory(dat$t, dat$x1, names = "x1")
ob
#> <obs_traj> k = 1, N+1 = 1001, dt = 0.005, span [0, 5]
```

Supply the model, the observations and a prior on the hidden state. Here
`init` specifies a Gaussian prior with mean zero and variance one at the
first observation time, before using the observations.
[`aci_filter()`](https://biometryhub.github.io/acir/reference/aci_filter.md)
and
[`aci_smoother()`](https://biometryhub.github.io/acir/reference/aci_smoother.md)
return the two reconstructions, and
[`aci()`](https://biometryhub.github.io/acir/reference/aci.md) runs the
pair and computes the ACI value at each time point.

``` r

init <- list(mean = 0, cov = matrix(1, 1, 1))
filt <- aci_filter(truth, ob, init = init)
smoo <- aci_smoother(truth, ob, filter = filt)
res  <- aci(truth, ob, init = init)
```

Choose the prior explicitly. Omitting `cov` uses the package’s default
initial covariance and produces a warning. This choice can dominate the
opening part of the ACI record. Check sensitivity to plausible priors
and numerical integration before interpreting the result. For measured
data, the observation times determine `dt`. *The closed-form ACI engine*
explains how taking smaller numerical steps between observations can
help, and what errors can remain.

## 4. Read the result

The filter reconstructs the hidden state at each time using observations
up to that time. The smoother also uses the later observations. The plot
below shows the smoother’s reconstructed mean and a band of two standard
deviations.

``` r

plot(smoo, truth = dat$y)
legend("topright", c("reconstruction, two standard deviations", "withheld truth"),
       col = c(1, 2), lty = 1, bty = "n")
```

![Line plot of the smoothed mean and its band over time, with the true
hidden path
overlaid.](vignette-1-intro_files/figure-html/quickstart-latent-1.png)

The smoother’s reconstruction of the hidden path with a band of two
standard deviations, against the path that was withheld.

Compare the reconstruction with the withheld path to assess it on this
simulation. The band describes the model’s reconstructed uncertainty. A
close reconstruction and a large ACI value answer different questions:
the latter measures how much the later observations changed that
distribution.

``` r

plot(res)
```

![Line plot of the metric over time, with a dashed signal curve and a
dotted dispersion
curve.](vignette-1-intro_files/figure-html/quickstart-metric-1.png)

The ACI metric along the record, with its signal and dispersion parts.

Peaks in this curve mark target times whose reconstruction changed most
when later observations were included. The signal and dispersion curves
distinguish changes in the mean from changes in uncertainty. A peak is
not a significance threshold or an estimate of an intervention effect.

[`print()`](https://rdrr.io/r/base/print.html) reports the largest ACI
value across the record and its time:

``` r

res
#> <aci_result> engine = cgns | peak ACI = 0.9968 at t = 2.77
```

### Two reconstructions and one number

For the conditional Gaussian models supported here, a Gaussian prior on
the initial hidden state gives two Gaussian reconstructions:

- the **filter** p(y_t \mid x\_{\le t}), using observations through time
  t.
- the **smoother** p(y_t \mid x\_{\le T}), also using the later
  observations through the end of the record, T.

Both describe the same hidden state y_t. The later observations can
change its reconstructed mean as well as its uncertainty. The ACI metric
measures this change by the relative entropy of the smoother from the
filter,

\mathrm{ACI}(t) = D\_{\mathrm{KL}}\\\big(p^{\text{smoother}}\_t
\\\big\\\\ p^{\text{filter}}\_t\big) \ge 0,

\mathrm{ACI}(t) measures information gain at time t, in nats, the units
obtained using natural logarithms. Summing the values over the record
and multiplying by the time step gives the time integral, in nats times
model time. It splits into a **signal** part, from disagreement between
the two means, and a **dispersion** part, from disagreement between the
two spreads.

## 5. The influence range

For how long does y_t influence the future of x_1?
[`aci_range()`](https://biometryhub.github.io/acir/reference/aci_range.md)
answers for selected target times t, called anchors in the package. The
`anchors` argument takes observation indices. Here it selects every 25th
observation time, starting with the first:

``` r

fc <- aci_range(res, anchors = seq(1L, length(ob$t), by = 25L))
#> Warning in .forward_cir_compiled(bundle, filter = x$paths$filter, init =
#> x$handles$init, : 1 forward CIR values masked (M < 1e-05); interpret CIRs
#> jointly with the ACI metric (Andreou & Chen 2026, Remark B.4).
fc
#> <cir_result> forward | method = exact (objective_on_truncated_table) | masked/NA: 1 of 41
#>   status: resolved 20, censored 20, insufficient 1
head(data.frame(t = fc$t, tau = fc$tau, M = fc$M, status = fc$status), 4)
#>       t        tau         M   status
#> 1 0.000 0.05790157 0.2617151 resolved
#> 2 0.125 0.11452837 0.1107143 resolved
#> 3 0.250 0.07026236 0.3480466 resolved
#> 4 0.375 0.03668586 0.4332652 resolved
plot(fc)
```

![Line plot of the range against anchor
time.](vignette-1-intro_files/figure-html/quickstart-cir-1.png)

The forward causal influence range at the reported anchor times.

Each row concerns the hidden state at one anchor time `t`. A lag is the
elapsed time after that anchor. At each lag, the package compares the
reconstruction using observations through that later time with the one
using the complete record. `M` is the largest of these divergences, in
nats. `tau` is the forward range in the model’s time units, averaged
over divergence thresholds from zero to `M`. Section 3 of *The
closed-form ACI engine* explains how those durations are counted. Only
the requested rows are computed, which saves work when the observation
record is long.

By default, `tau` is reported as `NA` when `M` is below the minimum
strength threshold set by `min_M`. The warning counts the affected rows.
The `status` column flags small divergences and other limits on
interpreting a range:

``` r

table(fc$status)
#> 
#>        resolved        censored below_threshold    insufficient 
#>              20              20               0               1
```

Here 20 of the 41 anchors have status `censored`. This flags possible
sensitivity of the range to the end of the observation record. It does
not establish a lower bound for the range computed from a longer record.
*The closed-form ACI engine* gives the full status vocabulary and the
conventions each number is computed under.

Read `tau` together with `M` and `status`: a long duration can accompany
a small information update. The [range
guide](https://biometryhub.github.io/acir/articles/vignette-2-advanced.html#forward-range)
covers chosen divergence thresholds and `NA` or flagged ranges.

## 6. Scope and further examples

This release provides the closed-form engine for models in the
conditional Gaussian nonlinear system (CGNS) class. It numerically
integrates the filter and smoother equations on the observation grid,
computes ACI from the resulting Gaussian distributions, and calculates
the forward influence range. Learning the dynamics from data, the
backward range, significance testing and the ensemble engine for systems
outside the class are not in this release.

- [The closed-form ACI
  engine](https://biometryhub.github.io/acir/articles/vignette-2-advanced.md)
  covers model construction, numerical settings and conditional
  questions.
- [Reproducing the reference MATLAB
  codebase](https://biometryhub.github.io/acir/articles/vignette-3-matlab.md)
  documents comparisons with the authors’ reference implementation.
- [`?aci`](https://biometryhub.github.io/acir/reference/aci.md),
  [`?aci_range`](https://biometryhub.github.io/acir/reference/aci_range.md)
  and
  [`?aci_references`](https://biometryhub.github.io/acir/reference/aci_references.md)
  document arguments, returned fields and sources. The guides are also
  available through
  [`vignette("vignette-2-advanced")`](https://biometryhub.github.io/acir/articles/vignette-2-advanced.md)
  and
  [`vignette("vignette-3-matlab")`](https://biometryhub.github.io/acir/articles/vignette-3-matlab.md).

## References

Andreou, M., Chen, N. and Bollt, E. (2026). Assimilative causal
inference. *Nature Communications*, 17, 1854.
[doi:10.1038/s41467-026-68568-0](https://doi.org/10.1038/s41467-026-68568-0)

Andreou, M. and Chen, N. (2026). Bridging prediction and attribution:
identifying forward and backward causal influence ranges using
assimilative causal inference. arXiv:2510.21889.
[doi:10.48550/arXiv.2510.21889](https://doi.org/10.48550/arXiv.2510.21889)
