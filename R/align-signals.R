# Signal alignment functions for PhysioCrossModal
#
# Functions for resampling and aligning multiple PhysioExperiment objects
# to a common sampling rate, and merging channels from different modalities.

# ---- Resampling internals ---------------------------------------------------

# A missing interval must interrupt filtering as well as interpolation.
.align_channel <- function(vec, t_old, t_new, sr, target_rate, method) {
  if (any(is.infinite(vec))) stop("Infinite sample in assay", call. = FALSE)
  missing <- anyNA(vec)
  if (missing && method != "linear") {
    stop("Missing samples require method = 'linear'", call. = FALSE)
  }
  if (length(vec) == 1L) return(rep(vec, length(t_new)))
  if (missing && sum(!is.na(vec)) < 2L) {
    # approx() requires two non-missing samples even with na.rm = FALSE.
    # An isolated value is valid only at that sample and on the final hold.
    return(vec[match(pmin(t_new, t_old[length(t_old)]), t_old)])
  }
  if (target_rate < sr) {
    filter_run <- function(v) {
      if (length(v) == 1L) return(v)
      # Remove DC before filtering to preserve a constant baseline at the edges.
      level <- mean(v)
      .lowpass_filter(v - level, cutoff = 0.9 * target_rate / 2, sr = sr) + level
    }
    if (missing) {
      runs <- rle(!is.na(vec))
      ends <- cumsum(runs$lengths)
      for (i in which(runs$values)) {
        index <- seq.int(ends[i] - runs$lengths[i] + 1L, ends[i])
        vec[index] <- filter_run(vec[index])
      }
    } else {
      vec <- filter_run(vec)
    }
  }
  switch(method,
    linear = stats::approx(t_old, vec, xout = t_new, rule = 2, na.rm = FALSE,
                           ties = "ordered")$y,
    spline = stats::spline(t_old, vec, xout = pmin(t_new, t_old[length(t_old)]),
                           method = "natural")$y,
    fft = .resample_fft(vec, length(t_new))
  )
}

#' FFT-based resampling for a single vector
#'
#' @param x Numeric vector.
#' @param n_new Target length.
#' @return Resampled numeric vector of length \code{n_new}.
#' @noRd
.resample_fft <- function(x, n_new) {
  n_old <- length(x)
  if (n_new == n_old) return(x)

  fft_x <- stats::fft(x)

  if (n_new > n_old) {
    # Upsample: zero-pad in frequency domain
    half <- floor(n_old / 2)
    fft_new <- complex(n_new)
    # Copy positive frequencies (DC through just below Nyquist)
    fft_new[seq_len(half)] <- fft_x[seq_len(half)]
    # Copy negative frequencies
    fft_new[(n_new - half + 1):n_new] <- fft_x[(n_old - half + 1):n_old]
    # Handle Nyquist bin for even-length signals: split between pos and neg
    if (n_old %% 2 == 0) {
      nyquist_val <- fft_x[half + 1] / 2
      fft_new[half + 1] <- nyquist_val
      fft_new[n_new - half + 1] <- nyquist_val
    } else {
      fft_new[half + 1] <- fft_x[half + 1]
    }
  } else {
    # Downsample: truncate in frequency domain
    half <- floor(n_new / 2)
    fft_new <- complex(n_new)
    # Copy positive frequencies (DC through half)
    fft_new[seq_len(half + 1)] <- fft_x[seq_len(half + 1)]
    # Copy negative frequencies from end of original
    n_neg <- n_new - half - 1L
    if (n_neg > 0L) {
      fft_new[(n_new - n_neg + 1):n_new] <- fft_x[(n_old - n_neg + 1):n_old]
    }
    # The target Nyquist bin represents both signs of this frequency.
    if (n_new %% 2L == 0L) {
      fft_new[half + 1L] <- fft_x[half + 1L] + fft_x[n_old - half + 1L]
    }
  }

  # R's fft(inverse=TRUE) does NOT divide by N, so divide by n_new
  # then scale by n_new/n_old for amplitude preservation => / n_old
  Re(stats::fft(fft_new, inverse = TRUE)) / n_old
}

# ---- alignToRate ------------------------------------------------------------

#' Resample a PhysioExperiment to a target sampling rate
#'
#' Resamples the first assay on a regular grid. A rate change drops additional
#' assays with a warning. Matching rates return the original object unchanged.
#'
#' Linear and natural spline interpolation use zero-based sample times
#' \code{j / rate} with \code{round(n * target_rate / samplingRate(x))}
#' output samples. Beyond the last observation they hold the last value.
#' Linear interpolation preserves missing samples and never bridges them.
#' Spline and FFT resampling require complete data. FFT resampling assumes a
#' periodic record and preserves its period, so a rounded output length can
#' introduce a fractional-sample timing difference. Regular measured clocks
#' keep their origin. Irregular measured clocks require explicit alignment first.
#'
#' Downsampling filters each uninterrupted channel segment at 90 percent of
#' the target Nyquist frequency before resampling. Installing PhysioPreprocess
#' no longer bypasses this anti-aliasing step for linear interpolation.
#'
#' @param x A \code{PhysioExperiment} object.
#' @param target_rate Numeric scalar: desired sampling rate in Hz.
#' @param method Character: resampling method. One of \code{"linear"}
#'   (default), \code{"spline"}, or \code{"fft"}.
#' @return A new \code{PhysioExperiment} with resampled data and updated
#'   \code{samplingRate}. The assay name is preserved from the original.
#' @seealso [alignSignals()], [mergePhysio()],
#'   [MultiPhysioExperiment()]
#' @export
#' @examples
#' eeg_data <- matrix(rnorm(1000 * 4), nrow = 1000, ncol = 4)
#' pe <- PhysioExperiment(
#'   assays = list(raw = eeg_data),
#'   colData = S4Vectors::DataFrame(
#'     label = paste0("Ch", 1:4),
#'     type = rep("EEG", 4)
#'   ),
#'   samplingRate = 1000
#' )
#' pe500 <- alignToRate(pe, target_rate = 500)
#' samplingRate(pe500)  # 500
alignToRate <- function(x, target_rate,
                        method = c("linear", "spline", "fft")) {
  stopifnot(inherits(x, "PhysioExperiment"))
  method <- match.arg(method)

  sr <- samplingRate(x)
  if (!is.finite(sr) || sr <= 0) {
    stop("Valid sampling rate required for resampling", call. = FALSE)
  }
  if (!is.numeric(target_rate) || length(target_rate) != 1 ||
      !is.finite(target_rate) || target_rate <= 0) {
    stop("target_rate must be a single positive number", call. = FALSE)
  }


  # No resampling needed if rates already match
  if (abs(sr - target_rate) < 1e-6) {
    return(x)
  }

  assay_names <- SummarizedExperiment::assayNames(x)
  if (length(SummarizedExperiment::assays(x)) > 1L) {
    warning("Only the first assay ('", assay_names[1],
            "') is resampled. Additional assays are dropped.")
  }
  data <- SummarizedExperiment::assay(x, 1L)
  dims <- dim(data)
  n_old <- dims[1]

  if (!length(dims) %in% 2:3) {
    stop("Only 2D or 3D assays are supported", call. = FALSE)
  }
  n_new <- round(n_old * target_rate / sr)
  if (!is.finite(n_new) || n_new < 1 || n_new > .Machine$integer.max) {
    stop("Target rate gives an invalid number of samples", call. = FALSE)
  }
  t_old <- (seq_len(n_old) - 1) / sr
  t_new <- (seq_len(n_new) - 1) / target_rate
  new_row_data <- S4Vectors::DataFrame(time_idx = seq_len(n_new))
  measured <- .measured_time_column(x)
  if (!is.null(measured)) {
    tol <- 8 * .Machine$double.eps * max(1, abs(measured))
    if (any(!is.finite(measured)) || any(diff(measured) <= 0) ||
        any(abs(measured - measured[1L] - t_old) > tol)) {
      stop("Irregular measured timestamps require explicit alignment first", call. = FALSE)
    }
    new_row_data$time_from_t0 <- measured[1L] + t_new
  }

  # Keep singleton channel and trial dimensions during resampling.
  resampled <- matrix(NA_real_, nrow = n_new, ncol = prod(dims[-1L]))
  for (ch in seq_len(dims[2L])) {
    if (length(dims) == 2L) {
      resampled[, ch] <- .align_channel(data[, ch], t_old, t_new, sr, target_rate, method)
    } else {
      for (s in seq_len(dims[3L])) {
        resampled[, ch + (s - 1L) * dims[2L]] <-
          .align_channel(data[, ch, s], t_old, t_new, sr, target_rate, method)
      }
    }
  }
  dim(resampled) <- c(n_new, dims[-1L])
  labels <- dimnames(data)
  if (!is.null(labels)) dimnames(resampled) <- c(list(NULL), labels[-1L])

  new_pe <- PhysioExperiment(
    assays = S4Vectors::SimpleList(resampled),
    rowData = new_row_data,
    colData = SummarizedExperiment::colData(x),
    metadata = S4Vectors::metadata(x),
    samplingRate = target_rate
  )

  names(SummarizedExperiment::assays(new_pe)) <- assay_names[1]
  PhysioExperiment::appendProvenance(
    new_pe, activity = "alignToRate",
    params = list(source_rate = sr, target_rate = target_rate, method = method),
    input_assay = assay_names[1L], output_assay = assay_names[1L],
    package = "PhysioCrossModal",
    software_version = as.character(utils::packageVersion("PhysioCrossModal"))
  )
}

# ---- alignSignals -----------------------------------------------------------

#' Align multiple PhysioExperiment objects to a common sampling rate
#'
#' Takes two or more named \code{PhysioExperiment} objects and resamples them
#' so they all share a single sampling rate, then wraps the result in a
#' \code{\link{MultiPhysioExperiment}}.
#'
#' Three alignment strategies are available:
#' \describe{
#'   \item{\code{"lowest_rate"}}{(default) Resample all signals to the lowest
#'     sampling rate present.}
#'   \item{\code{"common_rate"}}{Resample all signals to the highest sampling
#'     rate present.}
#'   \item{\code{"resample"}}{Resample all signals to the rate given by
#'     \code{target_rate} (which must be supplied).}
#'   \item{\code{"elastic"}}{Resample to the lowest rate, then additionally
#'     apply an elastic (SRVF) time warping of every object onto the first, so
#'     that shared events line up in phase. The warping is computed from each
#'     object's first channel and carried to all its channels; it is stored in
#'     \code{metadata()$elastic_warp}. Objects whose duration differs from the
#'     reference after rate alignment are left un-warped. See [elasticAlign()].}
#' }
#'
#' If every input already shares the same sampling rate, no resampling is
#' performed regardless of the chosen method (elastic warping, if requested, is
#' still applied).
#'
#' @param ... Named \code{PhysioExperiment} objects.
#' @param method Character: one of \code{"lowest_rate"} (default),
#'   \code{"common_rate"}, \code{"resample"}, or \code{"elastic"}.
#' @param target_rate Numeric scalar: required when \code{method = "resample"}.
#' @return A \code{\link{MultiPhysioExperiment}} containing the (possibly
#'   resampled) input objects.
#' @seealso [alignToRate()], [mergePhysio()],
#'   [MultiPhysioExperiment()], [couplingAnalysis()]
#' @export
#' @examples
#' eeg <- PhysioExperiment(
#'   assays = list(raw = matrix(rnorm(500 * 2), nrow = 500)),
#'   samplingRate = 500
#' )
#' emg <- PhysioExperiment(
#'   assays = list(raw = matrix(rnorm(1000 * 2), nrow = 1000)),
#'   samplingRate = 1000
#' )
#' mpe <- alignSignals(EEG = eeg, EMG = emg, method = "lowest_rate")
alignSignals <- function(...,
                         method = c("lowest_rate", "common_rate", "resample",
                                    "elastic"),
                         target_rate = NULL) {
  method <- match.arg(method)
  pes <- list(...)

  if (length(pes) == 0) {
    stop("At least one PhysioExperiment must be provided", call. = FALSE)
  }
  if (is.null(names(pes)) || any(names(pes) == "")) {
    stop("All PhysioExperiment arguments must be named", call. = FALSE)
  }
  if (!all(vapply(pes, inherits, logical(1), "PhysioExperiment"))) {
    stop("All arguments in ... must be PhysioExperiment objects", call. = FALSE)
  }

  rates <- vapply(pes, samplingRate, numeric(1))

  # Determine target rate
  if (method == "resample") {
    if (is.null(target_rate)) {
      stop("target_rate is required when method = 'resample'", call. = FALSE)
    }
  } else if (method == "common_rate") {
    target_rate <- max(rates)
  } else {
    # lowest_rate (default) and elastic both align to the lowest rate first
    target_rate <- min(rates)
  }

  # If all rates already match the target, skip resampling
  all_match <- all(abs(rates - target_rate) < 1e-6)
  if (!all_match) {
    pes <- lapply(pes, function(pe) {
      if (abs(samplingRate(pe) - target_rate) < 1e-6) {
        pe
      } else {
        alignToRate(pe, target_rate)
      }
    })
  }

  # Elastic (SRVF) time-warping onto the first object, after rate alignment.
  if (method == "elastic" && length(pes) > 1) {
    pes <- .warp_pes_to_reference(pes)
  }

  do.call(MultiPhysioExperiment, pes)
}

# ---- mergePhysio ------------------------------------------------------------

#' Merge two PhysioExperiment objects by combining channels
#'
#' Horizontally concatenates the channels (columns) of two
#' \code{PhysioExperiment} objects that share the **same** sampling rate.
#' Channel labels are prefixed to avoid name collisions.
#'
#' Both objects must have the same number of time points (rows) and the same
#' sampling rate. Only the first assay of each object is merged.
#' Measured times must be finite, strictly increasing and agree sample by
#' sample. The common measured clock is preserved in the result.
#' An input without timestamps is assumed to start at zero on its nominal grid.
#'
#' @param x A \code{PhysioExperiment} object.
#' @param y A \code{PhysioExperiment} object.
#' @param prefix Character vector of length 2: prefixes added to channel
#'   labels from \code{x} and \code{y} respectively (default
#'   \code{c("x_", "y_")}).
#' @return A single \code{PhysioExperiment} with the columns of both inputs.
#' @seealso [alignToRate()], [alignSignals()],
#'   [MultiPhysioExperiment()]
#' @export
#' @examples
#' pe1 <- PhysioExperiment(
#'   assays = list(raw = matrix(rnorm(100 * 4), nrow = 100)),
#'   colData = S4Vectors::DataFrame(label = paste0("A", 1:4)),
#'   samplingRate = 500
#' )
#' pe2 <- PhysioExperiment(
#'   assays = list(raw = matrix(rnorm(100 * 4), nrow = 100)),
#'   colData = S4Vectors::DataFrame(label = paste0("B", 1:4)),
#'   samplingRate = 500
#' )
#' merged <- mergePhysio(pe1, pe2)
mergePhysio <- function(x, y, prefix = c("x_", "y_")) {
  stopifnot(inherits(x, "PhysioExperiment"))
  stopifnot(inherits(y, "PhysioExperiment"))

  if (length(prefix) != 2 || !is.character(prefix)) {
    stop("prefix must be a character vector of length 2", call. = FALSE)
  }

  sr_x <- samplingRate(x)
  sr_y <- samplingRate(y)
  if (abs(sr_x - sr_y) > 1e-6) {
    stop(
      sprintf(
        "Sampling rates must match for mergePhysio (got %.1f and %.1f). ",
        sr_x, sr_y
      ),
      "Use alignToRate() first to resample.",
      call. = FALSE
    )
  }

  data_x <- SummarizedExperiment::assay(x, 1L)
  data_y <- SummarizedExperiment::assay(y, 1L)

  if (nrow(data_x) != nrow(data_y)) {
    stop(
      sprintf(
        "Number of time points must match (got %d and %d)",
        nrow(data_x), nrow(data_y)
      ),
      call. = FALSE
    )
  }

  # Matching rates and row counts do not establish a shared sample clock.
  tx <- .measured_time_column(x)
  ty <- .measured_time_column(y)
  measured_time <- if (!is.null(tx)) tx else ty
  if (!is.null(measured_time)) {
    if (is.null(tx)) tx <- (seq_len(nrow(data_x)) - 1) / sr_x
    if (is.null(ty)) ty <- (seq_len(nrow(data_y)) - 1) / sr_y
    if (any(!is.finite(tx)) || any(!is.finite(ty)) ||
        any(abs(tx - ty) > 1e-9 + 8 * .Machine$double.eps * pmax(abs(tx), abs(ty)))) {
      stop("Measured sample times must match for mergePhysio. Align the clocks first.",
           call. = FALSE)
    }
  }
  merged_data <- cbind(data_x, data_y)

  # Build merged colData with prefixed labels

  cd_x <- SummarizedExperiment::colData(x)
  cd_y <- SummarizedExperiment::colData(y)

  # Prefix the label column if it exists; otherwise create one
  if ("label" %in% colnames(cd_x)) {
    cd_x$label <- paste0(prefix[1], cd_x$label)
  } else {
    cd_x$label <- paste0(prefix[1], "ch", seq_len(ncol(data_x)))
  }
  if ("label" %in% colnames(cd_y)) {
    cd_y$label <- paste0(prefix[2], cd_y$label)
  } else {
    cd_y$label <- paste0(prefix[2], "ch", seq_len(ncol(data_y)))
  }

  # Harmonise colData columns before rbind
  all_cols <- union(colnames(cd_x), colnames(cd_y))
  for (col in all_cols) {
    if (!col %in% colnames(cd_x)) {
      cd_x[[col]] <- rep(NA, nrow(cd_x))
    }
    if (!col %in% colnames(cd_y)) {
      cd_y[[col]] <- rep(NA, nrow(cd_y))
    }
  }
  merged_cd <- rbind(cd_x[, all_cols, drop = FALSE], cd_y[, all_cols, drop = FALSE])

  # Combine metadata
  meta_x <- S4Vectors::metadata(x)
  meta_y <- S4Vectors::metadata(y)
  merged_meta <- c(meta_x, meta_y)

  assay_name_x <- SummarizedExperiment::assayNames(x)[1]
  assay_name <- if (!is.na(assay_name_x)) assay_name_x else "raw"

  new_pe <- PhysioExperiment(
    assays = S4Vectors::SimpleList(merged_data),
    colData = merged_cd,
    metadata = merged_meta,
    samplingRate = sr_x
  )

  names(SummarizedExperiment::assays(new_pe)) <- assay_name
  if (!is.null(measured_time)) {
    SummarizedExperiment::rowData(new_pe)$time_from_t0 <- measured_time
  }
  new_pe
}
