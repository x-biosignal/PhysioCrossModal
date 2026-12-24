# Representational similarity across modalities (RSA)

Compares the *geometry of observations* between modalities: each block's
representational dissimilarity matrix (RDM – pairwise distances between
the shared observations, using that modality's features) is compared
across blocks. Two modalities are "representationally similar" if
observations that are far apart in one are far apart in the other.

## Usage

``` r
representationalSimilarity(
  blocks,
  method = c("euclidean", "correlation"),
  compare = c("spearman", "pearson"),
  permutations = 0L,
  seed = NULL
)
```

## Arguments

- blocks:

  A list of \>= 2 matrices, each `n x p_k` (shared rows).

- method:

  RDM distance: `"euclidean"` (default) or `"correlation"` (`1 - cor`).

- compare:

  RDM comparison: `"spearman"` (default) or `"pearson"`.

- permutations:

  For a PAIR of blocks, Mantel permutations for a p-value (default 0).

- seed:

  Optional RNG seed.

## Value

an `rsa` object: `similarity` (block x block RSA matrix) and, for two
blocks with `permutations > 0`, `p_value` (Mantel).

## References

Kriegeskorte N, et al. (2008) Front Syst Neurosci 2:4.

## See also

[`rvCoefficient()`](https://x-biosignal.github.io/PhysioCrossModal/reference/rvCoefficient.md),
[`distanceCorrelation()`](https://x-biosignal.github.io/PhysioCrossModal/reference/distanceCorrelation.md)

## Examples

``` r
set.seed(1); z <- matrix(rnorm(30 * 2), 30, 2)
a <- z %*% matrix(rnorm(2 * 5), 2, 5); b <- z %*% matrix(rnorm(2 * 4), 2, 4)
representationalSimilarity(list(a = a, b = b))$similarity
#>           a         b
#> a 1.0000000 0.9599695
#> b 0.9599695 1.0000000
```
