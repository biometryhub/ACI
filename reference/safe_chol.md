# Cholesky factor with optional diagonal adjustment

Symmetrises a square numeric matrix and attempts a Cholesky
factorisation. If it fails, adds progressively larger positive values to
the diagonal, from `1e-12` to `1e-6` times the mean diagonal entry. The
multiplier uses a scale of 1 if the mean diagonal entry is non-positive
or not finite. Raises an error if none of these adjustments permits the
factorisation.

## Usage

``` r
safe_chol(R, where = "covariance")
```

## Arguments

- R:

  Symmetric covariance matrix.

- where:

  Context label used in numerical error messages.

## Value

Upper-triangular Cholesky factor of the symmetrised matrix, possibly
with a positive value added to its diagonal.

## See also

[`spd_floor()`](https://biometryhub.github.io/acir/reference/spd_floor.md)

## Examples

``` r
safe_chol(matrix(c(2, 0.5, 0.5, 1), 2, 2))
#>          [,1]      [,2]
#> [1,] 1.414214 0.3535534
#> [2,] 0.000000 0.9354143
```
