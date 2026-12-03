# Conditional-Gaussian nonlinear system

Constructs a conditional-Gaussian nonlinear system. The hidden state `y`
contains the candidate causes reconstructed from the observed process
`x`. Both drifts, the deterministic rates of change, are affine in `y`:
they have the form `L %*% y + f`, linear in `y` plus a term independent
of it. The diffusion matrices set the amplitudes and correlations of
process noise and must not depend on `y`. With a Gaussian initial prior,
which specifies the hidden state's initial mean and uncertainty, the
filter and smoother distributions are Gaussian conditional on the
observed path. Two independent Wiener processes (Brownian motion) may
each drive both `x` and `y`, allowing correlated process noise between
them.

## Usage

``` r
aci_model(
  Lx,
  fx,
  Ly,
  fy,
  Sx1,
  Sx2 = NULL,
  Sy1 = NULL,
  Sy2,
  k,
  l,
  name = NULL,
  meta = list()
)
```

## Arguments

- Lx:

  Function of `(t, x)` giving the coupling of the hidden state into the
  observed drift, a `k` by `l` matrix.

- fx:

  Function of `(t, x)` giving the remaining observed drift.

- Ly:

  Function of `(t, x)` giving the coefficient multiplying `y` in its own
  drift, an `l` by `l` matrix.

- fy:

  Function of `(t, x)` giving the remaining hidden drift.

- Sx1:

  Function of `(t, x)` giving the observed diffusion on the first Wiener
  channel.

- Sx2:

  Optional function of `(t, x)` giving the observed diffusion on the
  second Wiener channel; `NULL` is a zero block matched to `Sy2`.

- Sy1:

  Optional function of `(t, x)` giving the hidden diffusion on the first
  Wiener channel; `NULL` is a zero block matched to `Sx1`.

- Sy2:

  Function of `(t, x)` giving the hidden diffusion on the second Wiener
  channel.

- k:

  Observed dimension; a positive whole number.

- l:

  Hidden dimension; a positive whole number.

- name:

  Optional 1-length character label for the model.

- meta:

  Optional named list of metadata carried on the object.

## Value

An object of class `cgns_model`, which also inherits from
`stochastic_model`.

## Details

CGNS coefficient functions are mathematical coefficients: for a fixed
`(t, x)` they must return deterministic values with stable shapes and
diffusion-channel counts. Random-number generation or result-changing
mutable state inside a coefficient function is outside the model
contract. Closed-form execution may realise each coefficient once on the
observation grid and reuse that realised path.

The observed process-noise covariance per unit time is
`Sx1 %*% t(Sx1) + Sx2 %*% t(Sx2)`, with the blocks evaluated at
`(t, x)`. This product is called the observation-noise Gram matrix in
diagnostics. It describes process noise, not independent sensor error.
The package checks its relative conditioning before assimilation. See
[`aci_filter()`](https://biometryhub.github.io/acir/reference/aci_filter.md).

Do not assign into an existing model, as in `m$Lx <- ...`. No warning or
error is given, and an assigned drift coefficient (`Lx`, `fx`, `Ly` or
`fy`) changes the results of
[`aci_filter()`](https://biometryhub.github.io/acir/reference/aci_filter.md),
[`aci_smoother()`](https://biometryhub.github.io/acir/reference/aci_smoother.md),
[`aci_online()`](https://biometryhub.github.io/acir/reference/aci_online.md),
[`lag_table()`](https://biometryhub.github.io/acir/reference/lag_table.md)
and [`aci()`](https://biometryhub.github.io/acir/reference/aci.md) but
not those of [`simulate()`](https://rdrr.io/r/stats/simulate.html). An
assigned diffusion coefficient (`Sx1`, `Sx2`, `Sy1` or `Sy2`) changes
all of them. To change a parameter, build a new model with
`aci_model()`.

## See also

[`aci_model_from_affine()`](https://biometryhub.github.io/acir/reference/aci_model_from_affine.md),
[`aci_filter()`](https://biometryhub.github.io/acir/reference/aci_filter.md),
[`aci()`](https://biometryhub.github.io/acir/reference/aci.md)

## Examples

``` r
aci_model(
  Lx = function(t, x) matrix(1, 1, 1),
  fx = function(t, x) -0.5 * x,
  Ly = function(t, x) matrix(-0.5, 1, 1),
  fy = function(t, x) 0,
  Sx1 = function(t, x) matrix(0.5, 1, 1),
  Sy2 = function(t, x) matrix(1, 1, 1),
  k = 1, l = 1)
#> <cgns_model> 'cgns_model': k = 1 observed, l = 1 hidden

# Two models that differ in one parameter.
make_dyadish <- function(lambda)
  aci_model(Lx = function(t, x) matrix(1, 1, 1),
            fx = function(t, x) lambda * x,
            Ly = function(t, x) matrix(-0.5, 1, 1),
            fy = function(t, x) 0,
            Sx1 = function(t, x) matrix(0.5, 1, 1),
            Sy2 = function(t, x) matrix(1, 1, 1),
            k = 1, l = 1)
m_a <- make_dyadish(-0.5)
m_b <- make_dyadish(-1)
```
