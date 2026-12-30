# STA572 - SARIMA (follows notes section 5.7): quarterly beverage sales
library(fpp3)
library(forecast)
library(ggplot2)
library(gridExtra)
library(tseries)

setwd("~/STA572")

# load data (s = 4, quarterly)
sales_raw <- read.csv("data/beverage_sales.csv")
sales_ts  <- ts(sales_raw$sales, start = c(2006, 1), frequency = 4)

# ══ 5.7.1 Stage 1 - Model Identification ═════════════════════════════════════
# ── Data and Partition ──
# Estimation (first 56 obs = 70%) and evaluation (remaining 24 = 30%) sets
n_total  <- length(sales_ts)
sest     <- head(sales_ts, 56)
seva     <- tail(sales_ts, n_total - 56)

cat("Estimation set:", length(sest), "observations\n")
cat("Evaluation set:", length(seva), "observations\n")

# ── Step 1: Time Series Plot and Decomposition ──
autoplot(sest) +
  labs(title = "Quarterly Beverage Sales - Estimation Set", x = "Year", y = "Sales") +
  theme_minimal(base_size = 12)

autoplot(decompose(sest)) +
  labs(title = "Decomposition of Beverage Sales") +
  theme_minimal(base_size = 12)

# ── Step 2: ACF, PACF and ADF of Raw Series ──
p_acf  <- ggAcf(sest, lag.max = 16) +
  labs(title = "ACF - Sales Estimation Set") + theme_minimal(base_size = 12)
p_pacf <- ggPacf(sest, lag.max = 16) +
  labs(title = "PACF - Sales Estimation Set") + theme_minimal(base_size = 12)
grid.arrange(p_acf, p_pacf, ncol = 2)

adf.test(sest)     # p = 0.8092 > 0.05 -> not stationary

# ── Step 3: Seasonal Differencing ──
zt <- diff(sest, 4)

p_zt    <- autoplot(zt) +
  labs(title = expression("Seasonally Differenced Sales " ~ (z[t])),
       x = "Year", y = "") +
  theme_minimal(base_size = 12)
p_acfzt <- ggAcf(zt, lag.max = 16) +
  labs(title = "ACF - After Seasonal Differencing") +
  theme_minimal(base_size = 12)
grid.arrange(p_zt, p_acfzt, nrow = 2)

adf.test(zt)       # p = 0.04615 < 0.05 -> stationary

# ── Step 4: Regular Differencing (if needed) ──
# Not needed: ADF on zt already rejects H0, so d = 0 and D = 1

# ── Step 5: ACF and PACF for Order Determination ──
p_acf_z  <- ggAcf(zt,  lag.max = 16) +
  labs(title = "ACF - Stationary Series") + theme_minimal(base_size = 12)
p_pacf_z <- ggPacf(zt, lag.max = 16) +
  labs(title = "PACF - Stationary Series") + theme_minimal(base_size = 12)
grid.arrange(p_acf_z, p_pacf_z, ncol = 2)

# ══ 5.7.2 Stage 2 - Model Estimation ═════════════════════════════════════════
sest_tbl  <- as_tsibble(sest)
seva_tbl  <- as_tsibble(seva)
sales_tbl <- as_tsibble(sales_ts)

smodel1 <- sest_tbl |> model(ARIMA(value ~ pdq(1,0,0) + PDQ(0,1,1)))
smodel2 <- sest_tbl |> model(ARIMA(value ~ pdq(2,0,0) + PDQ(0,1,1)))
smodel3 <- sest_tbl |> model(ARIMA(value ~ pdq(1,0,1) + PDQ(0,1,1)))
smodel4 <- sest_tbl |> model(ARIMA(value ~ pdq(1,0,0) + PDQ(1,1,0)))
smodel5 <- sest_tbl |> model(ARIMA(value ~ pdq(0,0,1) + PDQ(0,1,1)))

report(smodel1)
report(smodel2)
report(smodel3)
report(smodel4)
report(smodel5)

# ══ 5.7.3 Stage 3 - Model Validation ═════════════════════════════════════════
# ── ACF and PACF of Residuals ──
se1 <- residuals(smodel1)

p_ra  <- ggAcf(se1$.resid,  lag.max = 16) +
  labs(title = "Residual ACF")  + theme_minimal(base_size = 12)
p_rpa <- ggPacf(se1$.resid, lag.max = 16) +
  labs(title = "Residual PACF") + theme_minimal(base_size = 12)
grid.arrange(p_ra, p_rpa, ncol = 2)

# ── Ljung-Box Test: h = 2m = 2 x 4 = 8 ──
Box.test(se1$.resid, lag = 8, type = "Ljung-Box")

# ── Model Comparison ──
lb_results <- data.frame(
  Model = c("SARIMA(1,0,0)(0,1,1)[4]",
            "SARIMA(2,0,0)(0,1,1)[4]",
            "SARIMA(1,0,1)(0,1,1)[4]",
            "SARIMA(1,0,0)(1,1,0)[4]",
            "SARIMA(0,0,1)(0,1,1)[4]"),
  p_value = c(
    Box.test(residuals(smodel1)$.resid, lag=8, type="Ljung-Box")$p.value,
    Box.test(residuals(smodel2)$.resid, lag=8, type="Ljung-Box")$p.value,
    Box.test(residuals(smodel3)$.resid, lag=8, type="Ljung-Box")$p.value,
    Box.test(residuals(smodel4)$.resid, lag=8, type="Ljung-Box")$p.value,
    Box.test(residuals(smodel5)$.resid, lag=8, type="Ljung-Box")$p.value
  )
)
lb_results$Decision <- ifelse(lb_results$p_value > 0.05,
                              "Fail to reject H0", "Reject H0")
lb_results$Conclusion <- ifelse(lb_results$p_value > 0.05,
                                "White noise", "Not white noise")
print(lb_results)

bind_rows(
  glance(smodel1) |> mutate(Model = "SARIMA(1,0,0)(0,1,1)[4]"),
  glance(smodel2) |> mutate(Model = "SARIMA(2,0,0)(0,1,1)[4]"),
  glance(smodel3) |> mutate(Model = "SARIMA(1,0,1)(0,1,1)[4]"),
  glance(smodel4) |> mutate(Model = "SARIMA(1,0,0)(1,1,0)[4]"),
  glance(smodel5) |> mutate(Model = "SARIMA(0,0,1)(0,1,1)[4]")
) |>
  select(Model, AIC, AICc, BIC) |>
  arrange(AIC)

# ── Hold-out Check ──
sfits <- sest_tbl |> model(
  `SARIMA(1,0,0)(0,1,1)[4]` = ARIMA(value ~ pdq(1,0,0) + PDQ(0,1,1)),
  `SARIMA(2,0,0)(0,1,1)[4]` = ARIMA(value ~ pdq(2,0,0) + PDQ(0,1,1)),
  `SARIMA(1,0,1)(0,1,1)[4]` = ARIMA(value ~ pdq(1,0,1) + PDQ(0,1,1)),
  `SARIMA(1,0,0)(1,1,0)[4]` = ARIMA(value ~ pdq(1,0,0) + PDQ(1,1,0)),
  `SARIMA(0,0,1)(0,1,1)[4]` = ARIMA(value ~ pdq(0,0,1) + PDQ(0,1,1))
)

sfits |>
  forecast(h = nrow(seva_tbl)) |>
  accuracy(seva_tbl) |>
  mutate(MSE = RMSE^2) |>
  select(.model, MSE, RMSE, MAE, MAPE) |>
  arrange(RMSE)

# ── Project brief part 5b: compare with the univariate model (MSE, MAPE) ──
hw_add <- hw(sest, h = length(seva), seasonal = "additive")
hw_e   <- as.numeric(seva) - as.numeric(hw_add$mean)
data.frame(Model = "Holt-Winters additive",
           MSE   = mean(hw_e^2),
           MAPE  = 100 * mean(abs(hw_e / as.numeric(seva))))

# ══ 5.7.4 Stage 4 - Model Application: Forecasting ═══════════════════════════
# Chosen order (lowest AIC among those with white noise residuals), re-estimated on the full series
best_sarima <- sales_tbl |> model(ARIMA(value ~ pdq(1,0,0) + PDQ(0,1,1)))
report(best_sarima)

best_sarima |> forecast(h = 8)

best_sarima |>
  forecast(h = 8) |>
  autoplot(sales_tbl, level = c(80, 95)) +
  labs(title = "Beverage Sales - 8-Quarter Ahead Forecast",
       subtitle = "SARIMA(1,0,0)(0,1,1)[4]",
       x = "Year", y = "Sales (RM million)") +
  theme_minimal(base_size = 12)
