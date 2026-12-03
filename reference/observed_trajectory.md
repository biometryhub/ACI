# Observed trajectory on a uniform time grid

Constructs the observation record used by the package. Every observed
variable must have a finite value at every time, and the times must be
strictly increasing and uniformly spaced. The record is treated as free
of measurement error. The function rejects `noise_free = FALSE`, but
cannot detect undeclared measurement error in the supplied values.

## Usage

``` r
observed_trajectory(t, x, noise_free = TRUE, names = NULL)
```

## Arguments

- t:

  Numeric vector of observation times, strictly increasing and uniformly
  spaced.

- x:

  Numeric matrix of observations with one row per time and at least one
  column, or a vector coerced to a single column.

- noise_free:

  Logical declaration that the observations are treated as free of
  measurement error. Must be `TRUE`.

- names:

  Optional character vector of unique, non-empty column names, one per
  observed channel.

## Value

An object of class `obs_traj`: a list with the time vector `t`, the
observation matrix `x`, the step `dt`, the observed dimension `k` and
the flag `noise_free`.

## Details

Observation error is outside this interface's scope. Section 2.1 and the
Discussion of andreou2026cir also leave it to future work. The model's
process noise describes randomness in the dynamics and does not replace
a model for measurement error. Interpolation onto a uniform grid neither
removes that error nor creates additional independent observations.

## See also

[`as_obs()`](https://biometryhub.github.io/acir/reference/as_obs.md),
[`aci_filter()`](https://biometryhub.github.io/acir/reference/aci_filter.md)

## Examples

``` r
observed_trajectory(t = seq(0, 1, by = 0.1),
                    x = matrix(rnorm(11), ncol = 1))
#> <obs_traj> k = 1, N+1 = 11, dt = 0.1, span [0, 1]
```
