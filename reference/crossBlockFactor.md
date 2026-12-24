# Cross-block common-factor model

Fits a maximum-likelihood common-factor model to the pooled,
standardised modality blocks and flags which latent factors are SHARED
across modalities (load on more than one block) versus modality-specific
– a latent-variable view of multi-modal integration.

## Usage

``` r
crossBlockFactor(blocks, nfactors, load_threshold = 0.4)
```

## Arguments

- blocks:

  A list of \>= 2 matrices, each `n x p_k` (shared rows). Requires more
  observations than total features.

- nfactors:

  Number of common factors.

- load_threshold:

  A factor is considered to load on a block if any of the block's
  variables has `|loading| >=` this (default 0.4).

## Value

a `crossblock_factor` object: `loadings` (variables x factors, with a
`block` attribute), `shared` (logical per factor: loads on \>= 2
blocks), `n_shared`, and the fitted `factanal`.

## References

Spearman/Thurstone common-factor model; McDonald (1985).

## See also

[`jive()`](https://x-biosignal.github.io/PhysioCrossModal/reference/jive.md),
[`multipleFactorAnalysis()`](https://x-biosignal.github.io/PhysioCrossModal/reference/multipleFactorAnalysis.md)

## Examples

``` r
set.seed(1); f <- matrix(rnorm(80 * 1), 80, 1)
a <- f %*% matrix(rnorm(4), 1, 4) + matrix(rnorm(80 * 4, 0, .4), 80, 4)
b <- f %*% matrix(rnorm(3), 1, 3) + matrix(rnorm(80 * 3, 0, .4), 80, 3)
crossBlockFactor(list(a = a, b = b), nfactors = 1)$shared
#> [1] TRUE
```
