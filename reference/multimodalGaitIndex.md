# Composite multi-modal gait deviation index

A Gait-Deviation-Index-style score (Schwartz & Rozumalski 2008)
generalised across modalities: how far each subject's multi-modal gait
feature vector lies from a normative reference cloud, scaled so a
typical control scores ~100 and every 10 points is one standard
deviation of deviation. Optionally broken down per modality to show
which modality drives the deviation.

## Usage

``` r
multimodalGaitIndex(
  features,
  reference,
  blocks = NULL,
  ve = 0.95,
  mean_index = 100,
  sd_index = 10
)
```

## Arguments

- features:

  An `n x p` matrix of subjects' multi-modal gait features (kinematics,
  kinetics, EMG summaries, spatiotemporal, ... concatenated).

- reference:

  An `m x p` matrix of the same features for a normative (control)
  sample.

- blocks:

  Optional named list mapping each modality to its column indices in
  `features`, for a per-modality breakdown.

- ve:

  Reference variance retained by the PCA whitening (default 0.95).

- mean_index, sd_index:

  Scaling (default 100 and 10, as for GDI).

## Value

a `multimodal_index` object: `index` (per subject; ~100 = typical),
`distance`, `reference_mean_index`, and (if `blocks` given)
`by_modality` (subject x modality index matrix).

## References

Schwartz MH, Rozumalski A (2008) Gait Posture 28:351-357.

## See also

[`jive()`](https://x-biosignal.github.io/PhysioCrossModal/reference/jive.md),
[`fuseBlocks()`](https://x-biosignal.github.io/PhysioCrossModal/reference/fuseBlocks.md)

## Examples

``` r
set.seed(1); ctrl <- matrix(rnorm(60 * 8), 60, 8)
subj <- rbind(matrix(rnorm(5 * 8), 5, 8),               # typical
              matrix(rnorm(5 * 8, 3), 5, 8))            # deviant
multimodalGaitIndex(subj, ctrl)$index
#>  [1] 83.49255 91.17571 94.82447 94.93922 71.30475 57.54509 45.75421 42.33237
#>  [9] 46.69033 39.16214
```
