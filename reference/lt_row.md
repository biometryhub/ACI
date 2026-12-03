# One row of a lag table

Accesses the divergences at one anchor time across increasing lag,
starting at lag 0, padding the cells that adaptive storage did not
retain.

## Usage

``` r
lt_row(x, j, pad = c("zero", "na"))
```

## Arguments

- x:

  A `lag_table` object.

- j:

  Integer index of the anchor time.

- pad:

  Either `"zero"` or `"na"`, the value used for cells the table did not
  retain. Use `"na"` to distinguish omitted cells from divergences that
  were actually computed as zero.

## Value

Numeric vector of divergences at lags of 0, 1, 2, and so on observation
steps, through the end of the record. Multiply these lag indices by
`x$dt` for elapsed time. The first element is the anchor's lag-zero
divergence.

## See also

[`lt_diag()`](https://biometryhub.github.io/acir/reference/lt_diag.md),
[`aci_range()`](https://biometryhub.github.io/acir/reference/aci_range.md)

## Examples

``` r
m <- aci_dyad_model()
sim <- simulate(m, seed = 1, t_end = 2, dt = 0.01)
ob <- as_obs(sim)
tb <- lag_table(m, ob, mode = "forward")
#> Warning: No init$cov supplied; using a diffuse prior. Its opening steps are prior-dominated; a prior far wider than the hidden state's own scale can also destabilise the explicit step, which is a refusal rather than a window to discard.
head(lt_row(tb, 1))
#> [1] 1.7308809 2.3055094 1.8721223 2.1967183 1.0153139 0.7241675
```
