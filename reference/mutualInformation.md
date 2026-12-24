# Mutual Information (histogram estimator)

Computes the mutual information (Shannon, 1948) between two signals –
the amount of information one signal carries about the other, a
symmetric, *undirected*, nonlinear measure of statistical dependence. It
is the information-theoretic complement of
[`transferEntropy`](https://x-biosignal.github.io/PhysioCrossModal/reference/transferEntropy.md)
(directed): \\I(X;Y) = \sum p(x,y)\\\log\frac{p(x,y)}{p(x)\\p(y)}\\,
zero iff the two signals are independent.

## Usage

``` r
mutualInformation(x, y, bins = 16L)
```

## Arguments

- x, y:

  Numeric vectors of equal length.

- bins:

  Number of equal-width bins per signal (default 16).

## Value

A single numeric value, the mutual information in nats.

## Details

This is the **histogram** estimator: each signal is discretized into
`bins` equal-width bins and the mutual information of the resulting
joint distribution is returned, in **nats** (natural log), matching
`sklearn.metrics.mutual_info_score` on the same binning. The histogram
estimator has a positive finite-sample bias (a shuffled surrogate has
non-zero MI), so compare against a shuffled control or use more data /
fewer bins for a cleaner estimate.

## References

Shannon, C. E. (1948). "A mathematical theory of communication." *Bell
System Technical Journal*, 27(3), 379–423.

## See also

[`transferEntropy`](https://x-biosignal.github.io/PhysioCrossModal/reference/transferEntropy.md)
for the directed (model-free) coupling,
[`coherence`](https://x-biosignal.github.io/PhysioCrossModal/reference/coherence.md)
for frequency-domain coupling.

## Examples

``` r
set.seed(1)
a <- rnorm(1000); b <- a + rnorm(1000)
mutualInformation(a, b)   # > 0 (dependent)
#> [1] 0.3834156
mutualInformation(a, rnorm(1000))  # near the finite-sample floor
#> [1] 0.0825129
```
