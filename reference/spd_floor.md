# Adjust a matrix to be positive definite

Symmetrises `R` and returns that matrix unchanged if its Cholesky
factorisation succeeds. Otherwise, computes its eigenvalues, raises any
below `max(eps * max(abs(eigenvalues), 1e-300), 1e-300)` to that
threshold, and reconstructs the matrix. This covariance adjustment
changes the numerical result. It does not establish the accuracy of a
covariance update.

## Usage

``` r
spd_floor(R, eps = 1e-12)
```

## Arguments

- R:

  Symmetric matrix.

- eps:

  Positive multiplier in the eigenvalue threshold.

## Value

A symmetric positive-definite matrix of the same dimension as `R`.

## See also

[`safe_chol()`](https://biometryhub.github.io/acir/reference/safe_chol.md)

## Examples

``` r
spd_floor(matrix(c(1, 2, 2, 1), 2, 2))
#>      [,1] [,2]
#> [1,]  1.5  1.5
#> [2,]  1.5  1.5
```
