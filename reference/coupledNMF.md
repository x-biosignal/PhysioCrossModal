# Coupled non-negative matrix factorization across two modalities

Factorises two non-negative blocks that share the observation dimension
into a SHARED factor matrix `W` and modality-specific loadings `Hx`,
`Hy`, minimising `||X - W Hx||^2 + ||Y - W Hy||^2`. The shared `W` is
the common latent drive recovered jointly from both modalities.

## Usage

``` r
coupledNMF(
  X,
  Y,
  rank,
  max_iter = 500L,
  tol = 1e-07,
  n_restart = 5L,
  seed = NULL
)
```

## Arguments

- X, Y:

  Non-negative matrices with the same `n` rows (shared observations,
  e.g. time or gait-cycle points); columns are each modality's channels.

- rank:

  Number of shared factors.

- max_iter, tol:

  Iteration budget and convergence tolerance.

- n_restart:

  Random restarts (best kept; default 5).

- seed:

  Optional RNG seed.

## Value

a `coupled_nmf` object: `shared` (`n x rank` shared factor `W`), `Hx`,
`Hy` (`rank x p` and `rank x q` loadings), `vaf_x`, `vaf_y`, `vaf`
(combined), `iterations`.

## References

Lee & Seung (2001) NMF; Cichocki et al. (2009) coupled/joint NMF.

## See also

[`plsBlocks()`](https://x-biosignal.github.io/PhysioCrossModal/reference/plsBlocks.md),
[`jive()`](https://x-biosignal.github.io/PhysioCrossModal/reference/jive.md)

## Examples

``` r
set.seed(1); W <- matrix(runif(50 * 2), 50, 2)      # shared drive
X <- W %*% matrix(runif(2 * 6), 2, 6); Y <- W %*% matrix(runif(2 * 4), 2, 4)
fit <- coupledNMF(X, Y, rank = 2, n_restart = 2)
fit$vaf
#> [1] 1
```
