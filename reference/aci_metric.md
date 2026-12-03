# Gaussian relative entropy along a pair of paths

Evaluates the relative entropy at every time of two assimilation paths
on a common grid. For ACI, supply the smoother as `p` and the filter as
`q`. Both paths must describe the same hidden variables in the same
order, using the same model, initial distribution and observation
record. The function checks compatible dimensions and times, not those
scientific assumptions.

## Usage

``` r
aci_metric(p, q, decompose = TRUE)
```

## Arguments

- p:

  A `da_path_gaussian` object, the smoother path for ACI.

- q:

  A `da_path_gaussian` object on the same time grid, the filter path for
  ACI. Relative entropy is computed as `p` relative to `q`.

- decompose:

  `TRUE` to return the signal and dispersion parts alongside the total.

## Value

A data frame with the time column `t` and either `total` alone or
`total`, `signal` and `dispersion`. The metric columns are in nats
(natural logarithms). `aci_metric()` scores the supplied means and
covariances and keeps no record of covariance adjustments itself. If
either input covariance was adjusted, the score describes those modified
distributions. Read `p$meta$regularization` and `q$meta$regularization`
for the settings and adjustments recorded when the input paths were
computed.

## Details

For a one-dimensional hidden state, dispersion is evaluated as
`0.5 * ((r - 1) - log(r))`, where `r = R_p / R_q`. Taking the logarithm
of `r` directly avoids losing a small positive ratio when subtracting
one. Ratios below `.Machine$double.xmin` instead use
`log(R_p) - log(R_q)` to avoid loss of relative precision or underflow.
If the ratio overflows, its half is computed as `(0.5 * R_p) / R_q`,
with the logarithm again obtained from the separate variance logs. This
retains finite dispersion when it is representable, even if the ratio is
not. Two or more hidden components use the trace and log-difference
form, whose relative precision on the dispersion degrades as the two
covariances approach each other.
[`aci_metric_pair()`](https://biometryhub.github.io/acir/reference/aci_metric_pair.md)
documents that boundary with the measured figures, and uses the trace
form at every dimension, so it and this function need not agree in the
last digits on one-dimensional inputs.

If the initial one-dimensional signal calculation overflows, a scaled
calculation avoids overflow of the intermediate mean difference or
square. Signals that exceed the rounding range of double precision
remain infinite. This fallback does not apply to
[`aci_metric_pair()`](https://biometryhub.github.io/acir/reference/aci_metric_pair.md)
or multivariate paths.

## See also

[`aci_metric_pair()`](https://biometryhub.github.io/acir/reference/aci_metric_pair.md),
[`aci()`](https://biometryhub.github.io/acir/reference/aci.md)

## Examples

``` r
m <- aci_dyad_model()
sim <- simulate(m, seed = 1, t_end = 2, dt = 0.01)
ob <- as_obs(sim)
f <- aci_filter(m, ob)
#> Warning: No init$cov supplied; using a diffuse prior. Its opening steps are prior-dominated; a prior far wider than the hidden state's own scale can also destabilise the explicit step, which is a refusal rather than a window to discard.
s <- aci_smoother(m, ob, filter = f)
head(aci_metric(s, f))
#>      t     total    signal dispersion
#> 1 0.00 1.7548143 0.5349939  1.2198205
#> 2 0.01 2.4916834 1.9988182  0.4928653
#> 3 0.02 2.0958385 1.6500602  0.4457784
#> 4 0.03 2.5225164 2.1165660  0.4059504
#> 5 0.04 1.2681616 0.8911746  0.3769870
#> 6 0.05 0.9794228 0.6355366  0.3438862
```
