# Resample a PhysioExperiment to a target sampling rate

Resamples the first assay on a regular grid. A rate change drops
additional assays with a warning. Matching rates return the original
object unchanged.

## Usage

``` r
alignToRate(x, target_rate, method = c("linear", "spline", "fft"))
```

## Arguments

- x:

  A `PhysioExperiment` object.

- target_rate:

  Numeric scalar: desired sampling rate in Hz.

- method:

  Character: resampling method. One of `"linear"` (default), `"spline"`,
  or `"fft"`.

## Value

A new `PhysioExperiment` with resampled data and updated `samplingRate`.
The assay name is preserved from the original.

## Details

Linear and natural spline interpolation use zero-based sample times
`j / rate` with `round(n * target_rate / samplingRate(x))` output
samples. Beyond the last observation they hold the last value. Linear
interpolation preserves missing samples and never bridges them. Spline
and FFT resampling require complete data. FFT resampling assumes a
periodic record and preserves its period, so a rounded output length can
introduce a fractional-sample timing difference. Regular measured clocks
keep their origin. Irregular measured clocks require explicit alignment
first.

Downsampling filters each uninterrupted channel segment at 90 percent of
the target Nyquist frequency before resampling. Installing
PhysioPreprocess no longer bypasses this anti-aliasing step for linear
interpolation.

## See also

[`alignSignals()`](https://x-biosignal.github.io/PhysioCrossModal/reference/alignSignals.md),
[`mergePhysio()`](https://x-biosignal.github.io/PhysioCrossModal/reference/mergePhysio.md),
[`MultiPhysioExperiment()`](https://rdrr.io/pkg/PhysioExperiment/man/MultiPhysioExperiment.html)

## Examples

``` r
eeg_data <- matrix(rnorm(1000 * 4), nrow = 1000, ncol = 4)
pe <- PhysioExperiment(
  assays = list(raw = eeg_data),
  colData = S4Vectors::DataFrame(
    label = paste0("Ch", 1:4),
    type = rep("EEG", 4)
  ),
  samplingRate = 1000
)
pe500 <- alignToRate(pe, target_rate = 500)
samplingRate(pe500)  # 500
#> [1] 500
```
