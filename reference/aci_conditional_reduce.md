# Reduce a model by prescribing the conditioning channels

Rewrites a model so that the conditioning channels `x_B` enter its
equations as known time series. Only the target channels `x_A` then
update the hidden state `y`. The supplied values of `x_B` are looked up
on the observation grid. They are not interpolated.

## Usage

``` r
aci_conditional_reduce(model, obs, spec)
```

## Arguments

- model:

  A `cgns_model` object.

- obs:

  An observed trajectory, or anything
  [`as_obs()`](https://biometryhub.github.io/acir/reference/as_obs.md)
  accepts.

- spec:

  A `aci_conditional_spec` object; see
  [`aci_conditional()`](https://biometryhub.github.io/acir/reference/aci_conditional.md).

## Value

A list with the reduced `model`, the reduced observations `obs`, and
`map`, whose entries `A` and `B` give the original column indices of the
target and conditioning channels.

## Details

The process noises driving `x_A` and `x_B` must have zero
cross-covariance along the observed path. The function rejects a model
that violates this requirement. See
[`aci_conditional()`](https://biometryhub.github.io/acir/reference/aci_conditional.md)
for the masking alternative and the conditions under which the two
methods agree.

## See also

[`aci_conditional()`](https://biometryhub.github.io/acir/reference/aci_conditional.md)

## Examples

``` r
m2 <- aci_model(
  Lx = function(t, x) matrix(c(1, 0), 2, 1),
  fx = function(t, x) -0.5 * x,
  Ly = function(t, x) matrix(-0.5, 1, 1),
  fy = function(t, x) 0,
  Sx1 = function(t, x) diag(0.5, 2),
  Sy2 = function(t, x) matrix(1, 1, 1),
  k = 2, l = 1)
sim2 <- simulate(m2, seed = 1, t_end = 1, dt = 0.01)
aci_conditional_reduce(m2, as_obs(sim2), aci_conditional(2, "reduce"))
#> $model
#> <cgns_model> 'cgns_model|reduced': k = 1 observed, l = 1 hidden
#> 
#> $obs
#> <obs_traj> k = 1, N+1 = 101, dt = 0.01, span [0, 1]
#> 
#> $map
#> $map$A
#> [1] 1
#> 
#> $map$B
#> [1] 2
#> 
#> 
```
