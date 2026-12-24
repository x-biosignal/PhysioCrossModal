# RV coefficient between two modality blocks

The multivariate generalisation of a squared correlation: how much the
two blocks' configurations of observations agree, in \[0, 1\] (0 =
unrelated, 1 = identical up to rotation/scaling).

## Usage

``` r
rvCoefficient(X, Y, center = TRUE, permutations = 0L, seed = NULL)
```

## Arguments

- X, Y:

  Matrices with the same `n` rows (observations).

- center:

  Column-centre each block first (default `TRUE`).

- permutations:

  Row permutations for the null p-value (default 0 = skip).

- seed:

  Optional RNG seed for the permutation test.

## Value

an `rv_coefficient` object: `rv`, `p_value`, `n`.

## References

Robert P, Escoufier Y (1976) Appl Stat 25:257-265.

## See also

[`distanceCorrelation()`](https://x-biosignal.github.io/PhysioCrossModal/reference/distanceCorrelation.md),
[`representationalSimilarity()`](https://x-biosignal.github.io/PhysioCrossModal/reference/representationalSimilarity.md),
[`cca()`](https://x-biosignal.github.io/PhysioCrossModal/reference/cca.md)

## Examples

``` r
set.seed(1); z <- matrix(rnorm(40 * 2), 40, 2)
X <- z %*% matrix(rnorm(2 * 5), 2, 5) + matrix(rnorm(40 * 5, 0, .3), 40, 5)
Y <- z %*% matrix(rnorm(2 * 4), 2, 4) + matrix(rnorm(40 * 4, 0, .3), 40, 4)
rvCoefficient(X, Y)$rv
#> [1] 0.6629083
```
