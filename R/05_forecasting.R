library(forecast); library(ggplot2)
setwd(file.path(Sys.getenv("USERPROFILE"), "sarima_project"))
y <- readRDS("data/seaice_monthly.rds")
origins <- readRDS("data/origins.rds")
w <- 360; h <- 12

fit <- function(x, o) Arima(x, order = o, seasonal = c(0, 1, 1),
                            include.drift = TRUE, lambda = 2, method = "ML")

# residual checks for the new model
m <- fit(readRDS("data/train.rds"), c(1, 0, 1))
r <- window(residuals(m), start = c(1980, 1))
print(tseries::jarque.bera.test(r))
png("figures/08_residuals.png", 1600, 1100, res = 180)
tsdisplay(r, lag.max = 48, main = "(1,0,1)(0,1,1), lambda = 2"); dev.off()
png("figures/08_qq.png", 1200, 1000, res = 180)
qqnorm(r); qqline(r); dev.off()
err <- function(a, f) {
  e <- as.numeric(a) - as.numeric(f)
  c(RMSE = sqrt(mean(e^2)), MAE = mean(abs(e)),
    MAPE = 100 * mean(abs(e / as.numeric(a))))
}

# ---- 1. Walk-forward (17 folds) ----
res <- list(); cover <- NULL
for (i in seq_along(origins)) {
  k <- origins[i]
  tr <- subset(y, start = k - w + 1, end = k)
  te <- subset(y, start = k + 1, end = k + h)
  f1 <- forecast(fit(tr, c(1, 0, 1)), h = h)
  f2 <- forecast(fit(tr, c(2, 0, 0)), h = h)
  f3 <- snaive(tr, h = h)
  res[[i]] <- rbind(ARMA11 = err(te, f1$mean), AR2 = err(te, f2$mean),
                    SNaive = err(te, f3$mean))
  inside <- function(j) mean(te >= f1$lower[, j] & te <= f1$upper[, j])
  cover <- rbind(cover, c(PI80 = inside(1), PI95 = inside(2)))
}
cat("\nAverage errors over the folds\n"); print(Reduce("+", res) / length(res))
cat("\nInterval coverage (ARMA11)\n");    print(colMeans(cover))

yearly <- ts(sapply(res, function(m) m["ARMA11", "RMSE"]), start = 2009)
p1 <- autoplot(yearly) + labs(title = "RMSE by test year", y = "Million km²")

# ---- 2. Check on January-November 2026 ----
tr <- tail(window(y, end = c(2025, 12)), w)
te <- window(y, start = c(2026, 1))
f26 <- forecast(fit(tr, c(1, 0, 1)), h = length(te))
cat("\n2026 check\n"); print(err(te, f26$mean))
p2 <- autoplot(f26, include = 48) + autolayer(te, series = "Observed") +
  labs(title = "Forecast vs observed, 2026", y = "Million km²")

# ---- 3. Future: December 2026 to December 2028 ----
final <- fit(tail(y, w), c(1, 0, 1))
fc <- forecast(final, h = 25)
print(summary(final)); print(fc)
p3 <- autoplot(fc, include = 120) +
  labs(title = "Forecast to December 2028", y = "Million km²")

print(p1); print(p2); print(p3)
ggsave("figures/10_rmse_years.png", p1, width = 9, height = 5)
ggsave("figures/11_check_2026.png", p2, width = 9, height = 5)
ggsave("figures/12_forecast.png",   p3, width = 9, height = 5)
write.csv(as.data.frame(fc), "data/forecast_2026_2028.csv")