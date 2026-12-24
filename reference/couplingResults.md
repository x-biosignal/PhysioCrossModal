# Cached coupling results for a container

Returns the coupling results computed for `x` in this session by
[`couplingAnalysisCached`](https://x-biosignal.github.io/PhysioCrossModal/reference/couplingAnalysisCached.md).

## Usage

``` r
couplingResults(x)

# S4 method for class 'MultiPhysioExperiment'
couplingResults(x)

couplingResults(x) <- value

# S4 method for class 'MultiPhysioExperiment'
couplingResults(x) <- value
```

## Arguments

- x:

  A `MultiPhysioExperiment`.

- value:

  A named list of results to cache for `x`, or `NULL` /
  [`list()`](https://rdrr.io/r/base/list.html) to clear them.

## Value

A named list of cached results (empty when nothing is cached).

## Details

The cache is keyed on the signal values, the clock, the assay, the
channels, the method and its parameters, so a result is only returned
for inputs it was actually computed from. It is held for the session
rather than stored inside the container: a cache carried inside a saved
object outlives any evidence that it still matches its inputs.

## See also

[`couplingAnalysisCached()`](https://x-biosignal.github.io/PhysioCrossModal/reference/couplingAnalysisCached.md)
