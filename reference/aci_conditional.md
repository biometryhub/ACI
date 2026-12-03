# Conditional ACI specification

Specifies which observed channels are the target of the causal question
and which are treated as known conditioning information. Pass the
returned specification as `conditional` to the assimilation functions.
`"mask"` changes the observation weights. `"reduce"` requests the model
reduction described in
[`aci_conditional_reduce()`](https://biometryhub.github.io/acir/reference/aci_conditional_reduce.md).

## Usage

``` r
aci_conditional(
  given = NULL,
  method = c("mask", "reduce"),
  target = NULL,
  first_step = c("uniform", "matlab")
)
```

## Arguments

- given:

  Integer or character vector naming the conditioning observed channels
  `x_B`. Supply this or `target`, not both.

- method:

  Either `"mask"`, which gives the conditioning channels' innovations
  zero weight in the filter, or `"reduce"`, which substitutes them as
  known forcing.

- target:

  Integer or character vector naming the target observed channels `x_A`.
  Supply this or `given`, not both.

- first_step:

  Either `"uniform"`, which masks the observation precision at every
  step, or `"matlab"`, which leaves the first matrix unmasked as the
  reference scripts do. `"matlab"` requires `method = "mask"`.

## Value

An object of class `aci_conditional_spec`.

## Causal question and methods

Split the observed process into target and conditioning channels,
`x = (x_A, x_B)`, with hidden process `y`. The causal quantity, or
estimand, is `y(t) -> x_A | x_B`: the influence of `y(t)` on `x_A` with
`x_B` accounted for. Both methods retain the observed values of `x_B` in
the model coefficients. `"mask"` gives their innovations zero weight in
the state updates. An innovation is the observed change minus the change
predicted by the model. `"reduce"` instead rewrites the equations so
that `x_B` enters as known time series, leaving only `x_A` in the
observed block.

Reduction requires zero process-noise cross-covariance between `x_A` and
`x_B`. The package checks this along the whole observed path. This
restriction alone does not establish equivalence with masking. A
sufficient case for equal update equations is mutually uncorrelated
noise in the observed variables, no correlation of that noise with the
hidden noise, and `first_step = "uniform"`. Numerical rounding can still
differ between the two implementations.

`target` names `x_A` directly, which is how the reference scripts write
the question (`h_W(t) -> T_C | (u, T_E, tau, I)`,
`ENSO_model_cond_ACI_h_W_unobs.m:1199-1202`). `given` names the
complement `x_B`. Supply exactly one; the other side is derived.

## First-update convention

Observation precision matrices determine which observed channels update
the hidden-state estimate. They are formed from the inverse covariance
per unit time of the process noise in the observed dynamics. The
reference scripts leave the first matrix unmasked and mask only later
matrices (`ENSO_model_cond_ACI_h_W_unobs.m:1197` against `:1250`).
`first_step` selects between masking every update, `"uniform"`, and
leaving the first unmasked, `"matlab"`. This can affect more than
numerical rounding: on a 4001-point ENSO path with `h_W` hidden and
`T_C` the target it moves the step-2 filter mean by 0.108 and the peak
ACI by 0.574, and the difference decays through the record instead of
vanishing. If applying the mask has no effect on the updates, changing
when it is first applied also has no effect. `"matlab"` applies only to
`method = "mask"`.

## See also

[`aci_conditional_reduce()`](https://biometryhub.github.io/acir/reference/aci_conditional_reduce.md),
[`aci_filter()`](https://biometryhub.github.io/acir/reference/aci_filter.md)

## Examples

``` r
aci_conditional(given = 2, method = "mask")
#> <aci_conditional_spec> x_B = {2}, method = mask
aci_conditional(target = 1, method = "mask")
#> <aci_conditional_spec> x_A = {1}, method = mask
```
