# Run the install line once only
#install.packages(c("readxl", "forecast", "tseries", "urca", "lmtest", "ggplot2"))

library(readxl); library(forecast); library(ggplot2)
setwd(file.path(Sys.getenv("USERPROFILE"), "sarima_project"))

# ---- Load ----
raw <- read_excel("data/N_seaice_extent_daily_v4.0.xlsx", col_types = "text")
raw <- as.data.frame(raw[-1, 1:4])          # drop the units row
names(raw) <- c("Year", "Month", "Day", "Extent")
raw[] <- lapply(raw, as.numeric)

# ---- Monthly series ----
monthly <- aggregate(Extent ~ Year + Month, data = raw, FUN = mean)
monthly <- monthly[order(monthly$Year, monthly$Month), ]
y <- ts(monthly$Extent, start = c(1978, 10), frequency = 12)
window(y, start = c(1987, 12), end = c(1987, 12)) <- NA
y <- window(y, start = c(1979, 1), end = c(2026, 11))
y <- na.interp(y)
print(length(y))                            # expect 575

# ---- Walk-forward setup ----
w <- 360; h <- 12
n_dev <- length(window(y, end = c(2025, 12)))
origins <- seq(w, n_dev - h, by = h)
print(length(origins))                      # expect 17
train <- subset(y, end = w)                 # 1979-2008
holdout <- window(y, start = c(2026, 1))

saveRDS(y, "data/seaice_monthly.rds")
saveRDS(train, "data/train.rds")
saveRDS(holdout, "data/holdout.rds")
saveRDS(origins, "data/origins.rds")

# ---- Plots (first window only) ----
plots <- list(
  "01_series"    = autoplot(train) + labs(title = "Arctic sea ice extent, 1979-2008", y = "Million km²"),
  "02_season"    = ggseasonplot(train) + labs(title = "Seasonal plot"),
  "03_subseries" = ggsubseriesplot(train) + labs(title = "Subseries plot"),
  "04_stl"       = autoplot(stl(train, s.window = "periodic")) + labs(title = "STL decomposition")
)
for (n in names(plots)) {
  print(plots[[n]])
  ggsave(paste0("figures/", n, ".png"), plots[[n]], width = 9, height = 6)
}