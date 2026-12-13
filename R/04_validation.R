library(forecast); library(tseries)
setwd(file.path(Sys.getenv("USERPROFILE"), "sarima_project"))
models <- readRDS("data/models.rds")

validate <- function(name, file) {
  m <- models[[name]]
  r <- window(residuals(m), start = c(1980, 1))   # skip first year
  cat("\n=====", name, "=====\n")
  
  for (L in c(12, 24, 36)) {
    p <- Box.test(r, lag = L, type = "Ljung-Box", fitdf = 3)$p.value
    cat("Ljung-Box lag", L, ": p =", p, "\n")
  }
  cat("McLeod-Li p =", Box.test(r^2, lag = 24, type = "Ljung-Box")$p.value, "\n")
  cat("Mean =", mean(r), "  t-test p =", t.test(r)$p.value, "\n")
  cat("Shapiro p =", shapiro.test(r)$p.value, "\n")
  cat("Jarque-Bera p =", jarque.bera.test(r)$p.value, "\n")
  
  png(paste0("figures/", file, "_residuals.png"), 1600, 1100, res = 180)
  tsdisplay(r, lag.max = 48, main = name); dev.off()
  png(paste0("figures/", file, "_qq.png"), 1200, 1000, res = 180)
  qqnorm(r); qqline(r); dev.off()
}

validate("(1,0,1)(0,1,1)", "08")
validate("(2,0,0)(0,1,1)", "09")