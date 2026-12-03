# Gaussian relative entropy

Relative entropy of one multivariate Gaussian from another, optionally
split into its signal (difference in means) and dispersion (difference
in covariances) parts. The orientation is the first distribution, `p`,
relative to the second, `q`.

## Usage

``` r
aci_metric_pair(mu_p, R_p, mu_q, R_q, decompose = TRUE)
```

## Arguments

- mu_p:

  Numeric vector, mean of the first distribution.

- R_p:

  Covariance matrix of the first distribution.

- mu_q:

  Numeric vector, mean of the second distribution.

- R_q:

  Covariance matrix of the second distribution.

- decompose:

  `TRUE` to return the signal and dispersion parts alongside the total.

## Value

With `decompose = TRUE`, a named numeric vector with `total`, `signal`
and `dispersion`. Otherwise returns the total as one number. All values
are in nats (natural logarithms).

## Details

For ACI, supply the smoother as `p` and the filter as `q`. Their means
and covariances must describe the same hidden variables in the same
order and at the same time, under the same model, initial distribution
and observation record. Comparing arbitrary Gaussian distributions
computes relative entropy but does not establish an ACI interpretation.

Both covariance matrices must be symmetric and positive definite. The
function stops on invalid input without automatically changing it.
Callers can explicitly adjust a covariance with
[`spd_floor()`](https://biometryhub.github.io/acir/reference/spd_floor.md),
but the score then describes the adjusted distributions. andreou2026cir
(Section 2.2, closing paragraph) states that regularization is expected
only in the degenerate limit. The assimilation functions also stop on
invalid covariances by default. `regularize = "floor"` allows
adjustments during those calculations. See
[`aci_filter()`](https://biometryhub.github.io/acir/reference/aci_filter.md).

The dispersion part is `O(delta^2)` in `delta = R_p / R_q - 1`, and this
function evaluates it in the trace and log-difference form
`0.5 * (tr(R_q^-1 R_p) - l + log det R_q - log det R_p)` at every
dimension, including `l = 1`. That form loses relative precision to
cancellation as the two covariances approach each other: measured
against the exact series at `R_q = 1`, `R_p = 1 + delta`, its relative
error is 4.5e-05 at `delta = 1e-06`, 1.2e-02 at 1e-07 and a factor of
two from 1e-08 down. Unit variance is close to the best case: over `R_q`
from 1e-03 to 1e+03 the relative error reaches 1.9e-03 at
`delta = 1e-06` and 0.11 at 1e-07, and from 1e-08 down it exceeds the
value itself.
[`aci_metric()`](https://biometryhub.github.io/acir/reference/aci_metric.md)
instead evaluates the scalar dispersion directly from the variance
ratio, avoiding the Cholesky-based trace calculation, so the two routes
can disagree on identical one-dimensional inputs in that regime. The
absolute error stays below 3e-17 nats at unit variance and below 5e-16
nats across the wider sweep, because the quantity itself is quadratic in
`delta`, so this is a precision boundary and not a demonstrated accuracy
failure on ordinary inputs. Positivity is imposed by `max(., 0)` on each
part. That is a guard, not an accuracy proof.

## See also

[`aci_metric()`](https://biometryhub.github.io/acir/reference/aci_metric.md),
[`aci()`](https://biometryhub.github.io/acir/reference/aci.md)

## Examples

``` r
aci_metric_pair(mu_p = 0, R_p = matrix(1), mu_q = 1, R_q = matrix(2))
#>      total     signal dispersion 
#> 0.34657359 0.25000000 0.09657359 
```
