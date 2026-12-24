# Canonical correlation analysis between two modalities

Finds the linear combinations of two modality blocks whose scores are
maximally correlated – the directions in which the modalities co-vary.
Ridge regularisation keeps it well-posed when a block has more features
than observations.

## Usage

``` r
cca(X, Y, ncomp = NULL, lambda_x = 0, lambda_y = 0)
```

## Arguments

- X, Y:

  Matrices with the same `n` rows (observations); columns are the
  features of each modality.

- ncomp:

  Number of canonical pairs (default: `min(ncol(X), ncol(Y))`).

- lambda_x, lambda_y:

  Ridge penalties; if `0` (default) a small ridge is added automatically
  when a block is rank-deficient (features \>= n).

## Value

a `cca` object: `cor` (canonical correlations, decreasing), `xcoef`,
`ycoef` (canonical vectors), `xscores`, `yscores` (canonical variates).

## References

Hotelling H (1936); Vinod HD (1976) ridge CCA.

## See also

[`plsBlocks()`](https://x-biosignal.github.io/PhysioCrossModal/reference/plsBlocks.md),
[`rvCoefficient()`](https://x-biosignal.github.io/PhysioCrossModal/reference/rvCoefficient.md)

## Examples

``` r
set.seed(1); z <- matrix(rnorm(50 * 2), 50, 2)
X <- z %*% matrix(rnorm(2 * 5), 2, 5) + matrix(rnorm(50 * 5, 0, .3), 50, 5)
Y <- z %*% matrix(rnorm(2 * 4), 2, 4) + matrix(rnorm(50 * 4, 0, .3), 50, 4)
cca(X, Y)$cor
#> [1] 0.9829492 0.9472207 0.4129729 0.1315539
```
