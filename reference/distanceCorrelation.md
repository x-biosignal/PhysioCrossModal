# Distance correlation between two modality blocks

A dependence measure that captures NON-linear as well as linear
cross-modal relationships and is zero if and only if the modalities are
independent (Szekely et al. 2007). In \[0, 1\].

## Usage

``` r
distanceCorrelation(X, Y, permutations = 0L, seed = NULL)
```

## Arguments

- X, Y:

  Matrices with the same `n` rows.

- permutations:

  Row permutations for the null p-value (default 0).

- seed:

  Optional RNG seed.

## Value

a `distance_correlation` object: `dcor`, `dcov`, `p_value`, `n`.

## References

Szekely GJ, Rizzo ML, Bakirov NK (2007) Ann Stat 35:2769-2794.

## See also

[`rvCoefficient()`](https://x-biosignal.github.io/PhysioCrossModal/reference/rvCoefficient.md),
[`representationalSimilarity()`](https://x-biosignal.github.io/PhysioCrossModal/reference/representationalSimilarity.md)

## Examples

``` r
set.seed(1); x <- rnorm(60); y <- x^2 + rnorm(60, 0, 0.3)   # nonlinear
distanceCorrelation(x, y)$dcor
#> [1] 0.5181817
```
