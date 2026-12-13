# ============================================================================
# SPECTRAL ANALYSIS OF NORTHERN HEMISPHERE SEA-ICE EXTENT
# Based on Chapter 10, "Analyse spectrale", of the supplied course notes.
# Main methods: Fourier frequencies, periodogram, Daniell-smoothed spectrum,
# approximate confidence interval, and AR-based spectral estimate.
# ============================================================================
# Results will be displayed in R; nothing is saved to disk.
# 0. Packages and input -------------------------------------------------------
if (!requireNamespace("readxl", quietly = TRUE)) {
  stop("Package 'readxl' is required. Install it with install.packages('readxl').")
}

input_file <- "N_seaice_extent_daily_v4.0(1).xlsx"
if (!file.exists(input_file)) {
  message("Select the supplied Northern Hemisphere sea-ice Excel workbook.")
  input_file <- file.choose()
}


# The workbook has a column-name row, followed by a units row, then observations.
dat <- as.data.frame(readxl::read_excel(input_file, .name_repair = "minimal"))
names(dat) <- trimws(names(dat))
required <- c("Year", "Month", "Day", "Extent")
if (!all(required %in% names(dat))) {
  stop("The workbook must contain columns Year, Month, Day and Extent.")
}
for (nm in required) dat[[nm]] <- suppressWarnings(as.numeric(dat[[nm]]))
dat <- dat[!is.na(dat$Year) & !is.na(dat$Month) & !is.na(dat$Day) &
             !is.na(dat$Extent), ]
dat$Date <- as.Date(sprintf("%04d-%02d-%02d", as.integer(dat$Year),
                            as.integer(dat$Month), as.integer(dat$Day)))
dat <- dat[!is.na(dat$Date), ]
dat <- dat[order(dat$Date), ]
dat$MonthStart <- as.Date(format(dat$Date, "%Y-%m-01"))

# 1. Monthly regularization ---------------------------------------------------
# Exclude the incomplete first and last calendar months. Monthly averages are
# computed from the observations available in each month.
monthly0 <- aggregate(Extent ~ MonthStart, data = dat, FUN = mean)
counts <- aggregate(Extent ~ MonthStart, data = dat, FUN = length)
names(counts)[2] <- "N_observations"
monthly <- merge(monthly0, counts, by = "MonthStart", sort = TRUE)
first_month <- min(dat$MonthStart)
last_month <- max(dat$MonthStart)
monthly <- monthly[monthly$MonthStart > first_month &
                      monthly$MonthStart < last_month, ]

# Complete the monthly calendar if a month is absent.
calendar <- data.frame(MonthStart = seq(min(monthly$MonthStart),
                                         max(monthly$MonthStart), by = "month"))
monthly <- merge(calendar, monthly, by = "MonthStart", all.x = TRUE, sort = TRUE)

# Quality-control rule: fewer than 10 observations is inadequate for a monthly
# average in this file. Dec-1987 has only two observations because the source
# series contains a 42-day gap (1987-12-02 to 1988-01-13). Mark it missing and
# linearly interpolate between adjacent monthly means to preserve regularity.
# This affects one month only; a sensitivity check is discussed in the report.
monthly$imputed <- is.na(monthly$N_observations) | monthly$N_observations < 10
monthly$Extent[monthly$imputed] <- NA_real_
valid <- which(!is.na(monthly$Extent))
if (length(valid) < 10) stop("Too few valid monthly observations.")
monthly$Extent <- approx(x = valid, y = monthly$Extent[valid],
                         xout = seq_len(nrow(monthly)), method = "linear",
                         rule = 2)$y

x <- as.numeric(monthly$Extent)
n <- length(x)
time_index <- 0:(n - 1)
if (n != 577) warning(paste("Expected 577 months after trimming; found", n,
                            "Check the workbook version and preprocessing."))

# 2. Trend and descriptive seasonal cycle -----------------------------------
trend_fit <- lm(x ~ time_index)
trend <- as.numeric(fitted(trend_fit))
x_detrended <- as.numeric(residuals(trend_fit))
trend_per_decade <- unname(coef(trend_fit)[2]) * 120

monthly$CalendarMonth <- as.integer(format(monthly$MonthStart, "%m"))
climatology <- aggregate(Extent ~ CalendarMonth, data = monthly, FUN = mean)
names(climatology) <- c("Month", "Mean_extent_million_km2")

# 3. Chapter 10 periodogram ---------------------------------------------------
# For a real series of odd length n, Fourier frequencies are j/n, j=1,...,(n-1)/2.
# The course definition is I(w_j) = d_c(w_j)^2 + d_s(w_j)^2.
periodogram_ch10 <- function(y) {
  y <- as.numeric(y - mean(y))
  nn <- length(y)
  z <- fft(y)
  j <- seq_len(floor((nn - 1) / 2))
  data.frame(frequency = j / nn,
             period = nn / j,
             I = Mod(z[j + 1])^2 / nn)
}

pg_raw <- periodogram_ch10(x)
pg_det <- periodogram_ch10(x_detrended)

# Check against the base-R function used in the course notes.
pg_R <- stats::spec.pgram(x_detrended, taper = 0, detrend = FALSE,
                          demean = TRUE, fast = FALSE, plot = FALSE)
max_difference <- max(abs(pg_det$I - as.numeric(pg_R$spec)), na.rm = TRUE)

# Dominant local maxima of the detrended periodogram.
I <- pg_det$I
local_idx <- which(I[2:(length(I) - 1)] > I[1:(length(I) - 2)] &
                     I[2:(length(I) - 1)] >= I[3:length(I)]) + 1
local_idx <- local_idx[order(I[local_idx], decreasing = TRUE)]
peak_idx <- head(local_idx, 10)
peaks <- pg_det[peak_idx, c("frequency", "period", "I")]
peaks$period_years <- peaks$period / 12

# No harmonic decomposition or Fourier-regression comparison is performed.

# 4. Smoothed periodogram: Daniell kernel, L = 5 ------------------------------
# Chapter 10 uses L=2m+1 consecutive Fourier ordinates; m=2 gives L=5.
L <- 5
sm <- stats::spec.pgram(x_detrended,
                        kernel = stats::kernel("daniell", m = 2),
                        taper = 0, detrend = FALSE, demean = TRUE,
                        fast = FALSE, plot = FALSE)
sm_freq <- as.numeric(sm$freq)
sm_spec <- as.numeric(sm$spec)
df_ci <- 2 * L
ci_low <- 2 * L * sm_spec / qchisq(0.975, df = df_ci)
ci_high <- 2 * L * sm_spec / qchisq(0.025, df = df_ci)
sm_table <- data.frame(frequency = sm_freq, period_months = 1 / sm_freq,
                       smoothed_spectrum = sm_spec,
                       lower_95 = ci_low, upper_95 = ci_high)

# 5. Parametric AR spectrum selected by AIC ----------------------------------
# The AR spectral density is sigma^2 / |1 - sum(phi_k exp(-i 2 pi k w))|^2.
# The real-valued denominator below follows the sine/cosine form in Chapter 10.
ar_fit <- stats::ar(x_detrended, aic = TRUE, method = "burg")
p <- ar_fit$order
phi <- if (p > 0) as.numeric(ar_fit$ar) else numeric(0)
ar_freq <- seq(0, 0.5, length.out = 2001)
if (p > 0) {
  kk <- seq_len(p)
  den_real <- vapply(ar_freq, function(w) 1 - sum(phi * cos(2 * pi * kk * w)), numeric(1))
  den_imag <- vapply(ar_freq, function(w) sum(phi * sin(2 * pi * kk * w)), numeric(1))
} else {
  den_real <- rep(1, length(ar_freq))
  den_imag <- rep(0, length(ar_freq))
}
ar_spectrum <- as.numeric(ar_fit$var.pred) / (den_real^2 + den_imag^2)
ar_table <- data.frame(frequency = ar_freq, period_months = ifelse(ar_freq > 0, 1/ar_freq, Inf),
                       AR_spectrum = ar_spectrum)

# 6. Figures: displayed directly in the active R graphics device --------------
plot(monthly$MonthStart, x, type = "l", col = "#17365D", lwd = 1.1,
     xlab = "Date", ylab = "Sea-ice extent (million km^2)",
     main = "Northern Hemisphere sea-ice extent: monthly means")
lines(monthly$MonthStart, trend, col = "#C0504D", lwd = 2)
legend("topright", c("Monthly mean", "Estimated linear trend"),
       col = c("#17365D", "#C0504D"), lty = 1, lwd = c(1.1, 2), bty = "n")

plot(pg_raw$frequency, pg_raw$I, type = "l", log = "y", col = "#777777",
     xlab = "Frequency (cycles per month)", ylab = "Periodogram I(omega)",
     main = "Periodogram before and after linear detrending")
lines(pg_det$frequency, pg_det$I, col = "#17365D", lwd = 1.2)
abline(v = 1/12, col = "#C0504D", lty = 2)
legend("topright", c("Centered original series", "Linearly detrended series",
                      "Annual frequency 1/12"),
       col = c("#777777", "#17365D", "#C0504D"),
       lty = c(1, 1, 2), bty = "n")

plot(sm_freq, sm_spec, type = "l", log = "y", col = "#17365D", lwd = 1.4,
     xlab = "Frequency (cycles per month)", ylab = "Spectral estimate",
     main = "Smoothed periodogram (Daniell L=5) and AR estimate")
lines(sm_freq, ci_low, col = "#777777", lty = 2)
lines(sm_freq, ci_high, col = "#777777", lty = 2)
lines(ar_freq[ar_freq > 0], ar_spectrum[ar_freq > 0], col = "#C0504D", lwd = 1.2)
abline(v = 1/12, col = "#2E8B57", lty = 3)
legend("topright", c("Smoothed periodogram", "Approx. 95% CI", "AR(AIC) spectrum", "1/12"),
       col = c("#17365D", "#777777", "#C0504D", "#2E8B57"),
       lty = c(1, 2, 1, 3), bty = "n")

plot(climatology$Month, climatology$Mean_extent_million_km2, type = "b", pch = 19,
     xaxt = "n", xlab = "Calendar month", ylab = "Mean extent (million km^2)",
     main = "Average seasonal cycle")
axis(1, at = 1:12, labels = month.abb)

# 7. Display numerical results in R -------------------------------------------
cat("\n--- Monthly climatology ---\n")
print(climatology, row.names = FALSE)

cat("\n--- Ten dominant periodogram peaks ---\n")
print(peaks, row.names = FALSE)

cat("\n--- Smoothed spectrum and approximate 95% confidence limits (first 15 rows) ---\n")
print(head(sm_table, 15), row.names = FALSE)

cat("\n--- AR spectral estimate (selected rows) ---\n")
print(ar_table[round(seq(1, nrow(ar_table), length.out = 10)), ], row.names = FALSE)

# In RStudio, these open the complete tables in the Data Viewer.
if (interactive()) {
  View(monthly)
  View(climatology)
  View(peaks)
  View(sm_table)
  View(ar_table)
}

# 8. Reproducibility summary (printed in the R console) -----------------------
summary_lines <- c(
  "SPECTRAL ANALYSIS — NORTHERN HEMISPHERE SEA-ICE EXTENT",
  paste("Input:", basename(input_file)),
  paste("Raw observations:", nrow(dat)),
  paste("Monthly observations:", n),
  paste("Period:", as.character(min(monthly$MonthStart)), "to", as.character(max(monthly$MonthStart))),
  paste("Imputed low-count months:", paste(as.character(monthly$MonthStart[monthly$imputed]), collapse = ", ")),
  paste("Linear trend (million km^2 per decade):", round(trend_per_decade, 4)),
  paste("Dominant periodogram frequency:", round(pg_det$frequency[which.max(pg_det$I)], 6), "cycles/month"),
  paste("Period at dominant peak (months):", round(pg_det$period[which.max(pg_det$I)], 3)),
  paste("AR order selected by AIC:", p),
  paste("Maximum absolute difference between textbook FFT periodogram and spec.pgram:",
        signif(max_difference, 5)),
  "Note: the smoothed-spectrum confidence interval is approximate and does not account for smoothing bias."
)
cat(paste(summary_lines, collapse = "\n"), "\n")

