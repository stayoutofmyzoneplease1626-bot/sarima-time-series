# Run the install line once only
#install.packages("TSA")

library(forecast); library(TSA)
setwd(file.path(Sys.getenv("USERPROFILE"), "sarima_project"))
train <- readRDS("data/train.rds")

# A. EACF of the seasonally differenced series
x12 <- diff(train, lag = 12)
eacf(x12, ar.max = 7, ma.max = 13)


# B. EACF after filtering out the seasonal part (easier to read for p and q)
sfit <- Arima(train, seasonal = c(0, 1, 1), include.drift = TRUE, method = "ML")
eacf(residuals(sfit), ar.max = 7, ma.max = 13)