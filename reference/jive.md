# JIVE: Joint and Individual Variation Explained

Decomposes several modality blocks that share an observation dimension
into a low-rank JOINT structure common to all blocks, low-rank
INDIVIDUAL structure specific to each, and residual noise (Lock et al.
2013). The joint scores are the integrated multi-modal representation;
the per-block variance split tells you how much of each modality is
shared versus idiosyncratic.

## Usage

``` r
jive(
  blocks,
  rank_joint = 1L,
  rank_individual = 1L,
  center = TRUE,
  scale = TRUE,
  max_iter = 1000L,
  tol = 1e-08
)
```

## Arguments

- blocks:

  A list of \>= 2 matrices, each `n x p_k`: the same `n` observations
  (e.g. subjects, or gait-cycle points), different features per
  modality.

- rank_joint:

  Rank of the joint structure.

- rank_individual:

  Rank of each block's individual structure (a scalar, recycled, or a
  per-block vector).

- center, scale:

  Row-center each feature and scale each block to unit Frobenius norm
  (so blocks contribute comparably); both default `TRUE`.

- max_iter, tol:

  Iteration budget and convergence tolerance.

## Value

a `jive` object: `joint` and `individual` (lists of `n x p_k` matrices),
`joint_scores` (`n x rank_joint`, the shared component scores),
`variance` (data frame of joint / individual / residual fraction per
block), `ranks`, `iterations`.

## References

Lock EF, Hoadley KA, Marron JS, Nobel AB (2013) Ann Appl Stat 7:523-542.

## See also

[`multipleFactorAnalysis()`](https://x-biosignal.github.io/PhysioCrossModal/reference/multipleFactorAnalysis.md),
[`cca()`](https://x-biosignal.github.io/PhysioCrossModal/reference/cca.md)

## Examples

``` r
set.seed(1)
shared <- matrix(rnorm(40 * 2), 40, 2)                 # common subject scores
k <- shared %*% matrix(rnorm(2 * 6), 2, 6) + matrix(rnorm(40 * 6, 0, .3), 40, 6)
e <- shared %*% matrix(rnorm(2 * 5), 2, 5) + matrix(rnorm(40 * 5, 0, .3), 40, 5)
fit <- jive(list(kin = k, emg = e), rank_joint = 2, rank_individual = 1)
fit$variance
#>   block     joint individual   residual
#> 1   kin 0.9086048 0.04789560 0.04349955
#> 2   emg 0.9209523 0.03939983 0.03964784
```
