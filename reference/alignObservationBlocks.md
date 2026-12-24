# Align feature blocks using explicit observation keys

Establishes row correspondence before positional multiblock analyses
such as
[`jive()`](https://x-biosignal.github.io/PhysioCrossModal/reference/jive.md)
or
[`multipleFactorAnalysis()`](https://x-biosignal.github.io/PhysioCrossModal/reference/multipleFactorAnalysis.md).
Keys may describe, for example, participant, trial and cycle together.
Their meaning and granularity must be chosen by the caller; equality
does not verify units, timing or independence.

## Usage

``` r
alignObservationBlocks(blocks, keys, by, missing = c("error", "intersection"))
```

## Arguments

- blocks:

  Named list of at least two finite numeric matrices, with observations
  in rows and features in columns.

- keys:

  Named list of data.frames in the same order as `blocks`. Each table
  has one row per observation in its corresponding block.

- by:

  Nonempty character vector naming the composite key columns. Columns
  must be plain character, integer, numeric or logical vectors, with
  identical types across blocks, without missing or non-finite values.

- missing:

  Policy for unequal observation sets: `"error"` (default) or explicit
  `"intersection"`. No imputation or aggregation is performed.

## Value

A list with `blocks` aligned in first-block observation order,
`observations` containing their composite keys, `row_index` mapping
output rows to each input block, `excluded_rows` listing omitted input
row indices, and `by` and `missing` recording the chosen contract.
Duplicate keys are always errors. The caller should retain the input
keys with this mapping.

## Examples

``` r
a <- matrix(1:6, nrow = 3)
b <- matrix(7:12, nrow = 3)
ids <- data.frame(participant = c("P1", "P2", "P3"))
aligned <- alignObservationBlocks(
  list(emg = a, motion = b[3:1, , drop = FALSE]),
  list(emg = ids, motion = ids[3:1, , drop = FALSE]), "participant")
```
