# Feature-level fusion of modality blocks

Concatenates several modality blocks into a single design matrix for
downstream (multi-view) machine learning, scaling each block so a large
or high-variance modality does not dominate the fused features.

## Usage

``` r
fuseBlocks(blocks, method = c("zscore", "mfa", "frobenius"))
```

## Arguments

- blocks:

  A list of matrices, each `n x p_k` (shared rows).

- method:

  Block scaling before concatenation: `"zscore"` (per-column
  standardise, default), `"mfa"` (divide each block by its leading
  singular value), or `"frobenius"` (unit Frobenius norm per block).

## Value

a `fused_blocks` object: `matrix` (`n x sum(p_k)`) and `block_index`
(column ranges per block).

## See also

[`multipleFactorAnalysis()`](https://x-biosignal.github.io/PhysioCrossModal/reference/multipleFactorAnalysis.md),
[`multimodalGaitIndex()`](https://x-biosignal.github.io/PhysioCrossModal/reference/multimodalGaitIndex.md)

## Examples

``` r
fuseBlocks(list(a = matrix(rnorm(20), 10, 2), b = matrix(rnorm(30) * 50, 10, 3)))$matrix
#>              [,1]       [,2]       [,3]        [,4]         [,5]
#>  [1,] -0.83397934  0.7022120 -1.0367080  0.64349189  0.213609270
#>  [2,]  2.25138673 -0.2307237  1.3215127  0.21361059 -0.446099943
#>  [3,] -0.34776530  1.3796985 -0.8464394 -0.06106452  0.843138418
#>  [4,] -0.28932365 -1.5667637  0.0701954 -0.62167354  0.672124842
#>  [5,] -0.15688827  1.0563776 -0.4275424 -1.13349760 -0.824380331
#>  [6,]  1.19950253 -1.5927165 -0.1489901 -0.75541234  1.983775674
#>  [7,] -0.11245768  0.1831231  2.0162381  1.14774406 -0.462380217
#>  [8,] -0.05250195 -0.1435978  0.4371157 -0.33912348 -1.624732752
#>  [9,] -1.12716983 -0.3215662 -0.5575333 -1.03900704 -0.352425850
#> [10,] -0.53080324  0.5339568 -0.8278487  1.94493198 -0.002629112
```
