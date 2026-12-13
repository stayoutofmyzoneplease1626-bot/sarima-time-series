library(forecast); library(lmtest)
setwd(file.path(Sys.getenv("USERPROFILE"), "sarima_project"))
train <- readRDS("data/train.rds")

fit <- function(o, s = c(0, 1, 1)) {
  Arima(train, order = o, seasonal = s, include.drift = TRUE, method = "ML")
}

models <- list(
  "(2,0,0)(0,1,1)" = fit(c(2, 0, 0)),
  "(1,0,1)(0,1,1)" = fit(c(1, 0, 1)),
  "(3,0,0)(0,1,1)" = fit(c(3, 0, 0)),
  "(2,0,1)(0,1,1)" = fit(c(2, 0, 1)),
  "(2,0,0)(1,1,1)" = fit(c(2, 0, 0), c(1, 1, 1))
)

print(data.frame(AIC  = sapply(models, AIC),
                 AICc = sapply(models, function(m) m$aicc),
                 BIC  = sapply(models, BIC)))

for (n in names(models)) {
  cat("\n=====", n, "=====\n")
  print(coeftest(models[[n]]))
}

saveRDS(models, "data/models.rds")