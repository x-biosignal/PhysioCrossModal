# Multiple Factor Analysis (multi-block PCA)

A global PCA over several blocks in which each block is first scaled by
its leading singular value, so a large or high-variance modality cannot
dominate the shared factors (Escofier & Pages 1994). Gives global factor
scores on the shared observations, with each block's contribution to
each factor.

## Usage

``` r
multipleFactorAnalysis(
  blocks,
  ncomp = 2L,
  center = TRUE,
  scale_columns = FALSE
)
```

## Arguments

- blocks:

  A list of \>= 2 matrices, each `n x p_k` (shared rows).

- ncomp:

  Number of global factors (default 2).

- center, scale_columns:

  Center (and, if `TRUE`, unit-variance scale) each column before the
  block weighting.

## Value

an `mfa` object: `scores` (`n x ncomp` global factor scores),
`eigenvalues`, `explained` (proportion of variance per factor),
`contributions` (block x factor, each block's share of a factor's
inertia), `block_weights`.

## References

Escofier B, Pages J (1994) Comput Stat Data Anal 18:121-140.

## See also

[`jive()`](https://x-biosignal.github.io/PhysioCrossModal/reference/jive.md),
[`rvCoefficient()`](https://x-biosignal.github.io/PhysioCrossModal/reference/rvCoefficient.md)

## Examples

``` r
set.seed(1)
s <- matrix(rnorm(30 * 2), 30, 2)
b1 <- s %*% matrix(rnorm(2 * 5), 2, 5) + matrix(rnorm(30 * 5, 0, .3), 30, 5)
b2 <- s %*% matrix(rnorm(2 * 4), 2, 4) + matrix(rnorm(30 * 4, 0, .3), 30, 4)
multipleFactorAnalysis(list(kin = b1, grf = b2))$explained
#> [1] 0.6096133 0.3624183
```
