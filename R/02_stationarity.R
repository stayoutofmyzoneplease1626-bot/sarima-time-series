library(forecast); library(ggplot2); library(tseries)
setwd(file.path(Sys.getenv("USERPROFILE"), "sarima_project"))
train <- readRDS("data/train.rds")

# 1. Variance
print(BoxCox.lambda(train, method = "guerrero"))
year <- rep(1979:2008, each = 12)
plot(tapply(train, year, mean), tapply(train, year, sd),
     xlab = "Yearly mean", ylab = "Yearly sd")

# 2. Differences
x12   <- diff(train, lag = 12)      # seasonal
x12_1 <- diff(x12)                  # seasonal + regular

# 3. Tests
check <- function(x) c(ADF_p = adf.test(x)$p.value, KPSS_p = kpss.test(x)$p.value)
print(rbind(original = check(train), D1 = check(x12), D1_d1 = check(x12_1)))
print(nsdiffs(train)); print(ndiffs(x12))

# 4. Plots (series, ACF, PACF)
series <- list("05_original" = train, "06_D1" = x12, "07_D1_d1" = x12_1)
for (n in names(series)) {
  png(paste0("figures/", n, ".png"), width = 1600, height = 1100, res = 180)
  ggtsdisplay(series[[n]], lag.max = 48, main = n)
  dev.off()
}