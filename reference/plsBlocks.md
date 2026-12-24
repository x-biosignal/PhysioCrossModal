# Two-block partial least squares (PLS-SVD)

Finds the linear combinations of two modality blocks with maximal
cross-modal COVARIANCE (unlike CCA's correlation), by the singular value
decomposition of the cross-covariance and successive deflation. Robust
when features outnumber observations, so it suits high-dimensional
modalities.

## Usage

``` r
plsBlocks(X, Y, ncomp = 2L)
```

## Arguments

- X, Y:

  Matrices with the same `n` rows (observations).

- ncomp:

  Number of PLS components (default 2).

## Value

a `pls_blocks` object: `xweights`, `yweights` (the paired directions),
`xscores`, `yscores`, `covariance` (per-component score covariance) and
`correlation` (per-component score correlation).

## References

Wold H (1975); Bookstein (1994) PLS-SVD; Krishnan et al. (2011).

## See also

[`cca()`](https://x-biosignal.github.io/PhysioCrossModal/reference/cca.md),
[`coupledNMF()`](https://x-biosignal.github.io/PhysioCrossModal/reference/coupledNMF.md)

## Examples

``` r
set.seed(1); z <- matrix(rnorm(40), 40, 1)
X <- z %*% matrix(rnorm(6), 1, 6) + matrix(rnorm(40 * 6, 0, .3), 40, 6)
Y <- z %*% matrix(rnorm(5), 1, 5) + matrix(rnorm(40 * 5, 0, .3), 40, 5)
plsBlocks(X, Y, ncomp = 1)$correlation
#> [1] 0.9507855
```
