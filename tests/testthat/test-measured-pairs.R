paired_pe <- function(time, value = sin(19 * time)) {
  PhysioExperiment(assays = list(raw = matrix(value, ncol = 1)),
                   rowData = S4Vectors::DataFrame(time_from_t0 = time),
                   samplingRate = 100)
}

test_that("direct experiment pairs use the measured overlap and respect gaps", {
  t <- (0:100) / 100
  x <- paired_pe(t)
  y <- paired_pe(t + .04)
  z <- crossCorrelation(x, y, max_lag = 10)
  expect_equal(z$peak_lag, 0)
  expect_equal(z$peak_correlation, 1, tolerance = 1e-12)
  expect_error(crossCorrelation(x, paired_pe(t[-50])), "no samples between")
  expect_error(crossCorrelation(x, paired_pe(replace(t, 50, t[49]))),
               "strictly increasing")
  expect_error(crossCorrelation(x, paired_pe(t, replace(cos(t), 50, NA_real_))),
               "Missing or non-finite")
})

test_that("mergePhysio preserves a matching measured clock and rejects false matches", {
  t <- c(.05, .06, .071, .09)
  a <- paired_pe(t)
  merged <- mergePhysio(a, paired_pe(t + 1e-15))
  expect_equal(SummarizedExperiment::rowData(merged)$time_from_t0, t)
  expect_error(mergePhysio(a, paired_pe(t + .02)), "sample times must match")
  expect_error(mergePhysio(a, paired_pe(replace(t, 3, .07))), "sample times must match")
  regular <- PhysioExperiment(assays = list(raw = matrix(1:4, ncol = 1)),
                              samplingRate = 100)
  expect_error(mergePhysio(a, regular), "sample times must match")
  aligned <- mergePhysio(regular, paired_pe((0:3) / 100))
  expect_equal(SummarizedExperiment::rowData(aligned)$time_from_t0, (0:3) / 100)
})

test_that("invalid clocks are not interpreted as identical or absent timestamps", {
  t <- (0:5) / 100
  good <- paired_pe(t)
  for (bad in list(rep(NA_real_, 6), replace(t, 2, NA_real_), replace(t, 2, Inf),
                   replace(t, 3, t[2]), replace(t, 3, t[2] - .005))) {
    pe <- paired_pe(bad, value = seq_along(t))
    # A later, valid column cannot repair a corrupt authoritative clock.
    SummarizedExperiment::rowData(pe)$xdf_time <- t
    expect_error(mergePhysio(pe, pe), "finite and strictly increasing")
    expect_error(mergePhysio(good, pe), "finite and strictly increasing")
    expect_error(alignToRate(pe, 200), "finite and strictly increasing")
    expect_error(crossCorrelation(good, pe), "finite and strictly increasing")
    pair <- MultiPhysioExperiment(streams = list(a = good, b = pe), offsets = c(a = 0, b = 0))
    expect_error(crossCorrelation(pair, modality_x = "a", modality_y = "b"),
                 "finite and strictly increasing")
  }

  absent <- PhysioExperiment(assays = list(raw = matrix(1:6, ncol = 1)),
                              samplingRate = 100)
  empty_clock <- paired_pe(rep(NA_real_, 6), value = seq_along(t))
  expect_error(mergePhysio(empty_clock, empty_clock), "finite and strictly increasing")
  expect_error(mergePhysio(absent, empty_clock), "finite and strictly increasing")
  expect_equal(nrow(SummarizedExperiment::assay(mergePhysio(absent, absent))), 6)
  exact <- t + 1e-12
  merged <- mergePhysio(absent, paired_pe(exact))
  expect_identical(SummarizedExperiment::rowData(merged)$time_from_t0, exact)
})
