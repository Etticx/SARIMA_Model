# SARIMA Model: Quarterly Beverage Sales

SARIMA forecasting in R using the Box-Jenkins method, for STA572 (Time Series Analysis and Forecasting).

## Data

`data/beverage_sales.csv`: 80 quarterly sales values in RM million, 2006 Q1 to 2025 Q4. The data is synthetic.

## Run

1. Install the packages:

   ```r
   install.packages(c("fpp3", "forecast", "ggplot2", "gridExtra", "tseries"))
   ```

2. In `SARIMAmodel_ch5.R`, change `setwd("~/STA572")` to your own folder.
3. Run the script.

## Steps

1. Split the data: 56 quarters for estimation, 24 for evaluation.
2. Take the seasonal difference (lag 4) and check with the ADF test (p = 0.046, stationary).
3. Fit five SARIMA models.
4. Compare them using Ljung-Box, AIC, AICc and BIC.
5. Check accuracy on the evaluation set against Holt-Winters.
6. Refit the best model on all data and forecast 8 quarters.

## Result

Best model: **SARIMA(1,0,0)(0,1,1)[4] with drift**

| Model | MSE | MAPE |
|---|---|---|
| SARIMA(1,0,0)(0,1,1)[4] | 55.04 | 2.39% |
| Holt-Winters additive | 162.40 | 4.36% |

Errors are for the 24-quarter evaluation set.
