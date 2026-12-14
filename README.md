# SARIMA and spectral analysis of Arctic sea ice extent
Data: NSIDC Sea Ice Index (monthly means, Jan 1979 to Nov 2026)

## Done
- R/01_data.R: preparation, plots, walk-forward setup (360-month window, horizon 12, 17 folds, 2026 held out)
- R/02_stationarity.R: d = 0, D = 1, s = 12, no transformation
- R/02b_eacf.R: EACF suggests ARMA(1,1)
- R/03_estimation.R: best model SARIMA(1,0,1)(0,1,1)12 with drift
  (challenger: (2,0,0)(0,1,1)12)
- R/04_validation.R: residuals uncorrelated (Ljung-Box p > 0.05); variance not constant, heavy tails; final model SARIMA(1,0,1)(0,1,1)12
- R/05_forecasting.R: walk-forward RMSE 0.356 vs 0.398 (seasonal naive), MAPE 3.6%; forecasts to Dec 2028
- R/06_spectral_analysis.R: periodogram, smoothed periodogram, and AR spectral estimate; identification of dominant frequencies and annual (12-month) cycle
                                                                                                                                                                       
## How to run
Clone into your user folder as sarima_project, then run the scripts in order.
Packages: readxl, forecast, tseries, urca, lmtest, ggplot2, TSA
