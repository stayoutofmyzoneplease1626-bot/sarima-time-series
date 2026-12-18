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

# ============================================================================
# 9. EVOLUTION OF THE ANNUAL SEASONAL CYCLE OVER TIME
# ============================================================================

# Divide the monthly series into three historical periods.
# The last period ends in November 2026 because this is the latest
# available month in our dataset.

periods <- data.frame(
  Period = c("1979-1994", "1995-2010", "2011-2026"),
  Start = as.Date(c("1979-01-01", "1995-01-01", "2011-01-01")),
  End = as.Date(c("1994-12-01", "2010-12-01", "2026-11-01"))
)

# Store results
seasonal_results <- list()
seasonal_curves <- list()

# Analyse each period separately
for (i in seq_len(nrow(periods))) {
  
  # Select observations belonging to the current period
  d <- monthly[
    monthly$MonthStart >= periods$Start[i] &
      monthly$MonthStart <= periods$End[i], 
  ]
  
  d <- d[order(d$MonthStart), ]
  
  # Local time index for the trend
  d$t <- seq_len(nrow(d))
  
  # Calendar month: January = 1, ..., December = 12
  d$MonthNumber <- as.integer(format(d$MonthStart, "%m"))
  
  # Annual Fourier terms
  d$cos12 <- cos(2 * pi * (d$MonthNumber - 1) / 12)
  d$sin12 <- sin(2 * pi * (d$MonthNumber - 1) / 12)
  
  # Fit a linear trend + annual seasonal cycle
  fit <- lm(Extent ~ t + cos12 + sin12, data = d)
  
  # Extract Fourier coefficients
  beta_cos <- coef(fit)["cos12"]
  beta_sin <- coef(fit)["sin12"]
  
  # Annual-cycle amplitude
  amplitude <- sqrt(beta_cos^2 + beta_sin^2)
  
  # Peak-to-trough seasonal variation
  peak_to_trough <- 2 * amplitude
  
  # Seasonal curve for the 12 calendar months
  months <- 1:12
  
  seasonal_component <-
    beta_cos * cos(2 * pi * (months - 1) / 12) +
    beta_sin * sin(2 * pi * (months - 1) / 12)
  
  # Save results
  seasonal_results[[i]] <- data.frame(
    Period = periods$Period[i],
    Observations = nrow(d),
    Amplitude = as.numeric(amplitude),
    Peak_to_trough = as.numeric(peak_to_trough),
    RMSE = sqrt(mean(residuals(fit)^2)),
    R_squared = summary(fit)$r.squared
  )
  
  seasonal_curves[[i]] <- data.frame(
    Month = months,
    Seasonal_component = as.numeric(seasonal_component),
    Period = periods$Period[i]
  )
}

# Combine results into tables
seasonal_comparison <- do.call(rbind, seasonal_results)
seasonal_curves_df <- do.call(rbind, seasonal_curves)

# Display results in R
cat("\nANNUAL SEASONAL CYCLE COMPARISON\n")
print(seasonal_comparison, row.names = FALSE)

# Save results
write.csv(
  seasonal_comparison,
  file.path(out_dir, "annual_cycle_amplitude_comparison.csv"),
  row.names = FALSE
)

write.csv(
  seasonal_curves_df,
  file.path(out_dir, "annual_seasonal_curves_by_period.csv"),
  row.names = FALSE
)
library(dplyr)
library(ggplot2)

# Define the three periods
monthly_seasonal <- monthly %>%
  mutate(
    Year = as.integer(format(MonthStart, "%Y")),
    Period = case_when(
      Year >= 1979 & Year <= 1994 ~ "1979-1994",
      Year >= 1995 & Year <= 2010 ~ "1995-2010",
      Year >= 2011 & Year <= 2026 ~ "2011-2026"
    )
  ) %>%
  filter(!is.na(Period))

# Calculate annual maximum and minimum
annual_extremes <- monthly_seasonal %>%
  group_by(Period, Year) %>%
  summarise(
    Winter_Max = max(Extent, na.rm = TRUE),
    Summer_Min = min(Extent, na.rm = TRUE),
    .groups = "drop"
  )

# Compare average maximum and minimum by period
extremes_comparison <- annual_extremes %>%
  group_by(Period) %>%
  summarise(
    Average_Winter_Max = mean(Winter_Max),
    Average_Summer_Min = mean(Summer_Min),
    Average_Difference = Average_Winter_Max - Average_Summer_Min,
    .groups = "drop"
  )

print(extremes_comparison)
# ============================================================================
# 10. PLOT: COMPARISON OF THE ANNUAL SEASONAL CYCLE
# ============================================================================

# Plot the estimated seasonal curves
plot(
  1:12, seasonal_curves[[1]]$Seasonal_component,
  type = "l",
  lwd = 2,
  col = "blue",
  xaxt = "n",
  xlab = "Calendar month",
  ylab = "Seasonal component (million km^2)",
  main = "Evolution of the Annual Seasonal Cycle"
)

axis(1, at = 1:12, labels = month.abb)

lines(
  1:12, seasonal_curves[[2]]$Seasonal_component,
  col = "red", lwd = 2
)

lines(
  1:12, seasonal_curves[[3]]$Seasonal_component,
  col = "darkgreen", lwd = 2
)

legend(
  "topright",
  legend = periods$Period,
  col = c("blue", "red", "darkgreen"),
  lwd = 2,
  bty = "n"
)

# Plot annual-cycle amplitude across periods
barplot(
  seasonal_comparison$Amplitude,
  names.arg = seasonal_comparison$Period,
  col = "steelblue",
  xlab = "Historical period",
  ylab = "Annual-cycle amplitude (million km^2)",
  main = "Comparison of Annual Seasonal Amplitude"
)

# Save figures
png(
  file.path(out_dir, "05_annual_seasonal_cycle_evolution.png"),
  width = 1400, height = 750, res = 150
)

plot(
  1:12, seasonal_curves[[1]]$Seasonal_component,
  type = "l", lwd = 2, col = "blue",
  xaxt = "n",
  xlab = "Calendar month",
  ylab = "Seasonal component (million km^2)",
  main = "Evolution of the Annual Seasonal Cycle"
)
axis(1, at = 1:12, labels = month.abb)
lines(1:12, seasonal_curves[[2]]$Seasonal_component,
      col = "red", lwd = 2)
lines(1:12, seasonal_curves[[3]]$Seasonal_component,
      col = "darkgreen", lwd = 2)
legend("topright", legend = periods$Period,
       col = c("blue", "red", "darkgreen"),
       lwd = 2, bty = "n")

dev.off()

png(
  file.path(out_dir, "06_annual_amplitude_comparison.png"),
  width = 1200, height = 650, res = 150
)

barplot(
  seasonal_comparison$Amplitude,
  names.arg = seasonal_comparison$Period,
  col = "steelblue",
  xlab = "Historical period",
  ylab = "Annual-cycle amplitude (million km^2)",
  main = "Comparison of Annual Seasonal Amplitude"
)

dev.off()

cat("\nSeasonal evolution analysis completed.\n")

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

                     
