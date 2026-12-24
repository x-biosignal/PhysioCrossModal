library(testthat)
library(PhysioCrossModal)

# ---- helpers ----------------------------------------------------------------

make_pe <- function(n_time = 1000, n_ch = 4, sr = 1000, seed = 42) {
  set.seed(seed)
  data <- matrix(rnorm(n_time * n_ch), nrow = n_time, ncol = n_ch)
  PhysioExperiment(
    assays = list(raw = data),
    colData = S4Vectors::DataFrame(
      label = paste0("Ch", seq_len(n_ch)),
      type  = rep("EEG", n_ch)
    ),
    samplingRate = sr
  )
}

# ---- alignToRate tests ------------------------------------------------------

test_that("alignToRate resamples 1000Hz PE to 500Hz correctly", {
  pe <- make_pe(n_time = 1000, n_ch = 4, sr = 1000)
  pe_out <- alignToRate(pe, target_rate = 500)

  expect_s4_class(pe_out, "PhysioExperiment")
  expect_equal(samplingRate(pe_out), 500)
  # 1 s of data at 1000Hz -> 1 s at 500Hz = 500 samples
  expect_equal(nrow(SummarizedExperiment::assay(pe_out)), 500)
  # Channels preserved

  expect_equal(ncol(SummarizedExperiment::assay(pe_out)), 4)
})

test_that("alignToRate returns input unchanged when rate already matches", {
  pe <- make_pe(n_time = 500, n_ch = 2, sr = 500)
  pe_out <- alignToRate(pe, target_rate = 500)

  expect_identical(pe_out, pe)
})

test_that("alignToRate works with 3D assay", {
  set.seed(123)
  arr <- array(rnorm(1000 * 4 * 3), dim = c(1000, 4, 3))
  pe <- PhysioExperiment(
    assays = list(raw = arr),
    samplingRate = 1000
  )
  pe_out <- alignToRate(pe, target_rate = 500)

  expect_equal(samplingRate(pe_out), 500)
  out_dims <- dim(SummarizedExperiment::assay(pe_out))
  expect_equal(out_dims[1], 500)
  expect_equal(out_dims[2], 4)
  expect_equal(out_dims[3], 3)
})

test_that("alignToRate validates inputs", {
  pe <- make_pe()
  expect_error(alignToRate(pe, target_rate = -1), "positive")
  expect_error(alignToRate(pe, target_rate = "abc"), "positive")
  expect_error(alignToRate(pe, target_rate = Inf), "positive")
  expect_error(alignToRate(pe, target_rate = NA_real_), "positive")
  expect_error(alignToRate(pe, target_rate = 0.01), "number of samples")
  expect_error(alignToRate("not_pe", target_rate = 500), "PhysioExperiment")
})

test_that("alignToRate evaluates the actual target grid and holds the last value", {
  t <- (0:999) / 100
  pulse <- exp(-0.5 * ((t - 8.42) / 0.04)^2)
  pe <- PhysioExperiment(assays = list(raw = cbind(t, pulse)), samplingRate = 100)
  for (method in c("linear", "spline")) {
    out <- alignToRate(pe, 2000, method)
    sampled <- SummarizedExperiment::assay(out, "raw")
    expect_equal(unname(sampled[, 1]), pmin((0:19999) / 2000, 9.99), tolerance = 1e-12)
    expect_equal(which.max(sampled[, 2]), 1 + 8.42 * 2000)
    expect_equal(sampled[seq(1, 20000, 20), ], cbind(t, pulse), tolerance = 1e-12)
  }
})

test_that("linear rate conversion preserves gaps during interpolation and filtering", {
  x <- c(rep(1, 50), NA, NA, rep(9, 48))
  pe <- PhysioExperiment(assays = list(raw = cbind(x)), samplingRate = 100)
  up <- SummarizedExperiment::assay(alignToRate(pe, 200))[, 1]
  expect_equal(up, c(rep(1, 99), rep(NA_real_, 5), rep(9, 96)))
  down <- SummarizedExperiment::assay(alignToRate(pe, 50))[, 1]
  expect_equal(down, c(rep(1, 25), NA, rep(9, 24)))
  expect_error(alignToRate(pe, 200, "spline"), "Missing samples")
  expect_error(alignToRate(pe, 200, "fft"), "Missing samples")
  sparse <- cbind(empty = rep(NA_real_, 3), isolated = c(NA, 5, NA), end = c(NA, NA, 7))
  out <- alignToRate(PhysioExperiment(assays = list(raw = sparse), samplingRate = 2), 4)
  y <- SummarizedExperiment::assay(out)
  expect_true(all(is.na(y[, "empty"])))
  expect_equal(y[, "isolated"], c(NA, NA, 5, NA, NA, NA))
  expect_equal(y[, "end"], c(NA, NA, NA, NA, 7, 7))
})

test_that("downsampling suppresses aliasing even with PhysioPreprocess installed", {
  t <- (0:4999) / 500
  x <- sin(2 * pi * 5 * t) + sin(2 * pi * 130 * t)
  pe <- PhysioExperiment(assays = list(raw = cbind(x)), samplingRate = 500)
  y <- SummarizedExperiment::assay(alignToRate(pe, 100))[, 1]
  inside <- 101:900
  expected <- sin(2 * pi * 5 * (inside - 1) / 100)
  expect_lt(max(abs(y[inside] - expected)), 1e-4)
})

test_that("regular measured clocks keep their origin and irregular clocks are refused", {
  pe <- PhysioExperiment(assays = list(raw = cbind(1:6)), samplingRate = 10,
    rowData = S4Vectors::DataFrame(time_seconds = 3 + (0:5) / 10))
  out <- alignToRate(pe, 25)
  expect_equal(SummarizedExperiment::rowData(out)$time_from_t0, 3 + (0:14) / 25)
  SummarizedExperiment::rowData(pe)$time_seconds[6] <- 3.7
  expect_error(alignToRate(pe, 25), "Irregular measured timestamps")
})

test_that("alignToRate handles one channel per trial and records the selected assay", {
  raw <- array(c(1:4, 11:14), c(4, 1, 2), dimnames = list(NULL, "x", c("A", "B")))
  pe <- PhysioExperiment(assays = list(raw = raw, other = 2 * raw), samplingRate = 2)
  expect_warning(out <- alignToRate(pe, 4), "Additional assays")
  y <- SummarizedExperiment::assay(out, "raw")
  expect_identical(dim(y), c(8L, 1L, 2L))
  expect_identical(dimnames(y)[[3]], c("A", "B"))
  expect_equal(y[seq(1, 8, 2), , , drop = FALSE], raw)
  expect_equal(PhysioExperiment::provenance(out)$activity, "alignToRate")
  single <- PhysioExperiment(assays = list(raw = matrix(3)), samplingRate = 2)
  expect_equal(as.numeric(SummarizedExperiment::assay(alignToRate(single, 4))), c(3, 3))
})

# ---- alignSignals tests ----------------------------------------------------

test_that("alignSignals with lowest_rate: 500Hz + 1000Hz -> both 500Hz", {
  pe500  <- make_pe(n_time = 500,  n_ch = 2, sr = 500)
  pe1000 <- make_pe(n_time = 1000, n_ch = 3, sr = 1000)

  mpe <- alignSignals(EEG = pe500, EMG = pe1000, method = "lowest_rate")

  expect_s4_class(mpe, "MultiPhysioExperiment")
  rates <- samplingRates(mpe)
  expect_equal(unname(rates), c(500, 500))
})

test_that("alignSignals with target_rate: 500Hz + 1000Hz -> both 250Hz", {
  pe500  <- make_pe(n_time = 500,  n_ch = 2, sr = 500)
  pe1000 <- make_pe(n_time = 1000, n_ch = 3, sr = 1000)

  mpe <- alignSignals(EEG = pe500, EMG = pe1000,
                       method = "resample", target_rate = 250)

  expect_s4_class(mpe, "MultiPhysioExperiment")
  rates <- samplingRates(mpe)
  expect_equal(unname(rates), c(250, 250))

  # Both should have duration * 250 samples
  eeg_assay <- SummarizedExperiment::assay(experiments(mpe)[["EEG"]])
  emg_assay <- SummarizedExperiment::assay(experiments(mpe)[["EMG"]])
  expect_equal(nrow(eeg_assay), 250)
  expect_equal(nrow(emg_assay), 250)
})

test_that("alignSignals same rate returns MPE without resampling", {
  pe1 <- make_pe(n_time = 500, n_ch = 2, sr = 500, seed = 1)
  pe2 <- make_pe(n_time = 500, n_ch = 3, sr = 500, seed = 2)

  mpe <- alignSignals(A = pe1, B = pe2)

  expect_s4_class(mpe, "MultiPhysioExperiment")
  rates <- samplingRates(mpe)
  expect_equal(unname(rates), c(500, 500))

  # Data should be untouched
  expect_equal(
    SummarizedExperiment::assay(experiments(mpe)[["A"]]),
    SummarizedExperiment::assay(pe1)
  )
  expect_equal(
    SummarizedExperiment::assay(experiments(mpe)[["B"]]),
    SummarizedExperiment::assay(pe2)
  )
})

test_that("alignSignals with common_rate picks highest rate", {
  pe500  <- make_pe(n_time = 500,  n_ch = 2, sr = 500)
  pe1000 <- make_pe(n_time = 1000, n_ch = 3, sr = 1000)

  mpe <- alignSignals(EEG = pe500, EMG = pe1000, method = "common_rate")

  rates <- samplingRates(mpe)
  expect_equal(unname(rates), c(1000, 1000))
})

test_that("alignSignals requires target_rate for method='resample'", {
  pe <- make_pe(n_time = 500, n_ch = 2, sr = 500)
  expect_error(
    alignSignals(A = pe, method = "resample"),
    "target_rate is required"
  )
})

test_that("alignSignals requires named arguments", {
  pe <- make_pe()
  expect_error(alignSignals(pe), "named")
})

# ---- mergePhysio tests ------------------------------------------------------

test_that("mergePhysio combines two 4-ch PEs into 8-ch PE with prefixed labels", {
  pe1 <- make_pe(n_time = 100, n_ch = 4, sr = 500, seed = 1)
  pe2 <- make_pe(n_time = 100, n_ch = 4, sr = 500, seed = 2)

  merged <- mergePhysio(pe1, pe2)

  expect_s4_class(merged, "PhysioExperiment")
  expect_equal(ncol(SummarizedExperiment::assay(merged)), 8)
  expect_equal(nrow(SummarizedExperiment::assay(merged)), 100)
  expect_equal(samplingRate(merged), 500)

  labels <- SummarizedExperiment::colData(merged)$label
  expect_equal(length(labels), 8)
  # First four should have x_ prefix, last four y_ prefix
  expect_true(all(grepl("^x_", labels[1:4])))
  expect_true(all(grepl("^y_", labels[5:8])))
})

test_that("mergePhysio errors when sampling rates differ", {
  pe1 <- make_pe(n_time = 100, n_ch = 2, sr = 500)
  pe2 <- make_pe(n_time = 100, n_ch = 2, sr = 1000)

  expect_error(mergePhysio(pe1, pe2), "Sampling rates must match")
})

test_that("mergePhysio errors when time points differ", {
  pe1 <- make_pe(n_time = 100, n_ch = 2, sr = 500)
  pe2 <- make_pe(n_time = 200, n_ch = 2, sr = 500)

  expect_error(mergePhysio(pe1, pe2), "time points must match")
})

# ---- .resample_fft tests -----------------------------------------------------

test_that(".resample_fft odd downsample produces correct length without warning", {
  x <- sin(2 * pi * 5 * seq(0, 1, length.out = 100))
  # Downsample from 100 to 77 (odd target)
  result <- PhysioCrossModal:::.resample_fft(x, 77)
  expect_length(result, 77)
})

test_that(".resample_fft even downsample produces correct length without warning", {
  x <- sin(2 * pi * 5 * seq(0, 1, length.out = 100))
  # Downsample from 100 to 60 (even target)
  result <- PhysioCrossModal:::.resample_fft(x, 60)
  expect_length(result, 60)
})

test_that(".resample_fft roundtrip upsample-then-downsample recovers signal", {
  set.seed(42)
  n_orig <- 100
  x <- sin(2 * pi * 3 * seq(0, 1, length.out = n_orig))

  # Upsample to 200, then back to 100
  upsampled <- PhysioCrossModal:::.resample_fft(x, 200)
  roundtrip <- PhysioCrossModal:::.resample_fft(upsampled, n_orig)

  expect_length(roundtrip, n_orig)
  # Should recover original signal closely
  expect_equal(roundtrip, x, tolerance = 0.05)
})

test_that(".resample_fft identity returns input unchanged", {
  x <- rnorm(50)
  result <- PhysioCrossModal:::.resample_fft(x, 50)
  expect_equal(result, x)
})

test_that(".resample_fft folds the two signs of the target Nyquist into one bin", {
  x <- cos(2 * pi * 25 * (0:99) / 100)
  expect_equal(PhysioCrossModal:::.resample_fft(x, 50), (-1)^(0:49), tolerance = 1e-12)
})

test_that("mergePhysio respects custom prefix", {
  pe1 <- make_pe(n_time = 100, n_ch = 2, sr = 500, seed = 1)
  pe2 <- make_pe(n_time = 100, n_ch = 2, sr = 500, seed = 2)

  merged <- mergePhysio(pe1, pe2, prefix = c("eeg_", "emg_"))

  labels <- SummarizedExperiment::colData(merged)$label
  expect_true(all(grepl("^eeg_", labels[1:2])))
  expect_true(all(grepl("^emg_", labels[3:4])))
})
