#SEMINAR PROJECT MMA702 - EGARCH - Paolo Nardi, Kelly Muzaneza

library(pastecs)
library(tseries)
library(moments)
library(quantmod)
library(forecast)
library(rugarch)
library(zoo)
library(FinTS)

set.seed(123456) #to get always the same random results

#PART 0 - PREPROCESSING

Volvo<-read.csv2("VOLVO.csv", header=TRUE)

DateVolvo <- as.Date(Volvo[,1], format="%Y-%m-%d")
CloseVolvo<-as.numeric(Volvo[,5])
n<-length(CloseVolvo)

Returns<- CloseVolvo[-1]/CloseVolvo[-n]-1 
Returns_pct<- Returns*100

logReturns<-log(Returns + 1)
DateReturns<-DateVolvo[-1]
logReturns_pct<-logReturns*100
n_r<-length(logReturns_pct)


#PART 1 - DIAGNOSTIC TESTS

#Plot 1 - time series of Close Prices
plot(DateVolvo, CloseVolvo,
     type = "l",
     col  = "steelblue",
     lwd  = 1.5,
     main = "Daily Close Prices of Volvo",
     xlab = "Date",
     ylab = "Close Price (SEK)",
     xaxt = "n")   #suppress default x-axis

# Draw a clean date axis
axis.Date(1, at = seq(min(DateVolvo), max(DateVolvo), by = "year"),
          format = "%Y", las = 2)

grid(nx = NA, ny = NULL, lty = "dotted", col = "grey80")

#Plot 2 - time series of log-Returns
plot(DateVolvo[-n], logReturns,
     type = "l",
     col  = "brown",
     lwd  = 1.5,
     main = "Daily Log-Returns of Volvo",
     xlab = "Date",
     ylab = "Log Return (SEK)",
     xaxt = "n")          # suppress default x-axis so we draw a nicer one

# Draw a clean date axis
axis.Date(1, at = seq(min(DateVolvo), max(DateVolvo[-n]), by = "year"),
          format = "%Y", las = 2)

grid(nx = NA, ny = NULL, lty = "dotted", col = "grey80")

#Plot 3 - Histogram compared with the theoretical normal curve
hist(logReturns, 
     freq = FALSE, 
     main = "Histogram with normal curve overlaid",
     xlab = "Values",
     ylab = "Density",
     col = "lightblue",
     border = "black")

#Theoretical normal curve
curve(dnorm(x, mean = mean(logReturns), sd = sd(logReturns)), 
      col = "red", 
      lwd = 2, 
      add = TRUE)  # add = TRUE to overlay the histogram

legend("topright", 
       legend = c("Histogram", "Theoric Normal curve"),
       fill = c("lightblue", NA),
       col = c(NA, "red"),
       lwd = c(NA, 2),
       border = c("black", NA))

#From the plot we see that histogram is over the theoretical normal curve, meaning that the distribution of returns exhibites fat tails

# Plot 4 - Q-Q-plot of Returns against Normality
qqnorm(logReturns)
qqline(logReturns, col="red", lwd=3)

#The S-shape can be interprated as not normality, in particular is the typical plot of a leptokurtic distribution

#Plot 5 - ACF
acf(Returns, main="ACF of Simple Returns") #near 0, so the returns are unpredictable
acf(Returns^2, main="ACF of Squared Simple Returns") #very slow decay, that shows volatility clustering

#Excess Kurtosis
kurtosis<-kurtosis(logReturns)
print(kurtosis-3) #>>0 so leptokurtic distribution, fat tails (not normal)

#Jarque-Bera Test
jb_result<-jarque.bera.test(Returns)
print(jb_result)
if(jb_result$p.value>0.05){
  print("Fail to reject H_0: Simple Returns are normally distributed")
}else{
  print("Reject H_0: Simple Returns are not normally distributed")
}
#the Jarque Bera test reject H0, so reject normality

#Box test 
LB_results<-Box.test(logReturns^2, lag=20, type="Ljung-Box")
print(LB_results)
if(LB_results$p.value>0.05){
  print("Fail to reject H0: there is no autocorrelations, so no significative ARCH effects")
} else{
  print("Reject H0: There is autocorrelation, ARCH effects are significative")
}

LB1_results<-ArchTest(Returns^2, lags=12)
print(LB1_results)
if(LB1_results$p.value>0.05){
  print("Fail to reject H0: there is no autocorrelations, so no significative ARCH effects")
} else{
  print("Reject H0: There is autocorrelation, ARCH effects are significative")
}

#Table X reports the Ljung-Box test on squared log returns and Engle's ARCH LM test. 
#Both tests reject the null hypothesis of no ARCH effects at the 5% significance level (p-value < 0.05), 
#confirming the presence of significant volatility clustering and conditional heteroskedasticity in Volvo daily returns. 
#This provides formal statistical justification for modeling the conditional variance using an EGARCH specification.


#PART 2
#We want to show asymmetry in raw data, and in particular capture leverage effect

#Rolling volatility (20 days window)
roll_vol <- rollapply(logReturns_pct,
                      width  = 20,  #since there are a lot of data, we consider a window of twenty observations at each step 
                      FUN    = sd,  #it applies the function, standard deviation, to the data of twenty observations (it could be any function) 
                      fill   = NA,  #put NA where the window doesn't fit (so the first 19 lags are NA)
                      align  = "right") #backward looking

#Cross Correlation between r_t and r_{t+k}^2 for k=1,...,20
max_lag  <- 20 
ccf_vals <- numeric(max_lag) #We are creating a vector with the values of cross correlation between r_t, r_{t+k}

for(k in 1:max_lag){
  ccf_vals[k] <- cor(logReturns_pct[1:(n_r - k)],  #r_t
                     logReturns_pct[(1 + k):n_r]^2, #r_{t+k}
                     use = "complete.obs") #it deletes automatically missing values
}

ci <- 1.96 / sqrt(n_r)   # 95% confidence band

#Lagged series (we will use them in the Scatter Plot)
r_lag <- logReturns_pct[-n_r]      # r_{t-1}
r_sq  <- logReturns_pct[-1]^2      # r_t^2
r_lag_1_valid <- c(NA, logReturns_pct[-n_r])   # for vol vs lagged return, so it has the same length
valid <- !is.na(roll_vol) & !is.na(r_lag_1_valid) #logical operator marking the positions where both rolling variance and r_lag_1_valid are non missing

#Plot 6 - 20-Days rolling volatility
plot(DateReturns, roll_vol,
     type = "l",
     col  = "firebrick",
     lwd  = 1.5,
     main = "20-Day Rolling Volatility",
     xlab = "Date",
     ylab = "Rolling Std Dev (%)",
     xaxt = "n")
axis.Date(1,
          at     = seq(min(DateReturns), max(DateReturns), by = "year"),
          format = "%Y",
          las    = 2,
          cex.axis = 0.75)
grid(nx = NA, ny = NULL, lty = "dotted", col = "grey80")

#Plot 7 - Lagged Return vs Realized Volatility
plot(r_lag_1_valid[valid], roll_vol[valid],
     pch  = 16,
     cex  = 0.35,
     col  = adjustcolor("steelblue", alpha.f = 0.4),
     main = expression(r[t-1] ~ "vs Rolling Volatility"),
     xlab = expression(r[t-1] ~ "(%)"),
     ylab = "20-Day Rolling Vol (%)")
lines(lowess(r_lag_1_valid[valid], roll_vol[valid], f = 0.3),
      col = "firebrick", lwd = 2)
abline(v = 0, lty = 2, col = "grey40")
legend("topright",
       legend = "LOWESS fit",   #it is a very popular non parametric smoothing technique
       col    = "firebrick",
       lwd    = 2,
       bty    = "n",
       cex    = 0.8)

#Plot 8 - Cross-Correlation r_t vs r_{t+k}^2
barplot(ccf_vals,
        names.arg = 1:max_lag,
        col       = ifelse(ccf_vals < 0, "firebrick", "steelblue"),
        border    = NA,
        main      = expression("CCF: " ~ r[t] ~ "vs" ~ r[t+k]^2),
        xlab      = "Lag k",
        ylab      = expression(Corr(r[t] ~ "," ~ r[t+k]^2)),
        cex.names = 0.8,
        ylim      = c(min(ccf_vals) - 0.02, max(ccf_vals) + 0.02))
abline(h =  ci, lty = 2, lwd = 1.5, col = "black")
abline(h = -ci, lty = 2, lwd = 1.5, col = "black")
abline(h =  0,  lty = 1, col = "grey50")
legend("bottomright",
       legend = c("Negative (leverage)", "Positive", "95% CI"),
       fill   = c("firebrick", "steelblue", NA),
       lty    = c(NA, NA, 2),
       lwd    = c(NA, NA, 1.5),
       border = NA,
       bty    = "n",
       cex    = 0.75)

#Plot 9 - Scatter r_{t-1} vs r_t^2
neg_idx <- r_lag < 0
pos_idx <- r_lag >= 0

plot(r_lag, r_sq,
     pch  = 16,
     cex  = 0.35,
     col  = ifelse(neg_idx,
                   adjustcolor("firebrick", alpha.f = 0.35),
                   adjustcolor("steelblue", alpha.f = 0.35)),
     main = expression(r[t-1] ~ "vs" ~ r[t]^2 ~ "— Asymmetry"),
     xlab = expression(r[t-1] ~ "(%)"),
     ylab = expression(r[t]^2 ~ "(%" ^2 * ")"))
abline(v = 0, lty = 2, lwd = 1.5, col = "grey40")
lines(lowess(r_lag[neg_idx], r_sq[neg_idx], f = 0.5),
      col = "firebrick", lwd = 2.5)
lines(lowess(r_lag[pos_idx], r_sq[pos_idx], f = 0.5),
      col = "steelblue", lwd = 2.5)
legend("topright",
       legend = c("Negative returns", "Positive returns"),
       col    = c("firebrick", "steelblue"),
       lwd    = 2,
       bty    = "n",
       cex    = 0.8)

#PART 3 - Fitting EGARCH model 
cat("============================================================\n")
cat("MODEL ESTIMATION\n")
cat("============================================================\n\n")

#Standard GARCH(1,1) ---------------------------
spec_garch <- ugarchspec(
  variance.model = list(model = "sGARCH", garchOrder = c(1, 1)),
  mean.model     = list(armaOrder = c(0, 0), include.mean = TRUE),
  distribution.model = "std"   # Student-t errors
)
fit_garch <- ugarchfit(spec = spec_garch, data = logReturns_pct)
cat("GARCH(1,1) fitted.\n")

#EGARCH(1,1) ----------------------------------
spec_egarch <- ugarchspec(
  variance.model = list(model = "eGARCH", garchOrder = c(1, 1)),
  mean.model     = list(armaOrder = c(0, 0), include.mean = TRUE),
  distribution.model = "std"
)
fit_egarch <- ugarchfit(spec = spec_egarch, data = logReturns_pct)
cat("EGARCH(1,1) fitted.\n\n")

# PART 4 - Model Comparison Via Information Criteria
cat("============================================================\n")
cat("MODEL COMPARISON: AIC AND BIC\n")
cat("============================================================\n\n")

aic_garch  <- infocriteria(fit_garch)[1]
bic_garch  <- infocriteria(fit_garch)[2]
aic_egarch <- infocriteria(fit_egarch)[1]
bic_egarch <- infocriteria(fit_egarch)[2]

cat(sprintf("%-15s  AIC: %8.4f   BIC: %8.4f\n", "GARCH(1,1)",    aic_garch,  bic_garch))
cat(sprintf("%-15s  AIC: %8.4f   BIC: %8.4f\n", "EGARCH(1,1)",   aic_egarch, bic_egarch))

best_aic <- which.min(c(aic_garch, aic_egarch))
models   <- c("GARCH(1,1)", "EGARCH(1,1)")
cat("\nBest model by AIC:", models[best_aic], "\n")
best_bic <- which.min(c(bic_garch, bic_egarch))
cat("Best model by BIC:", models[best_bic], "\n\n")

#Part 5 - Post Estimation Diagnostic on EGARCH residuals 
cat("============================================================\n")
cat("POST-ESTIMATION DIAGNOSTICS (EGARCH)\n")
cat("============================================================\n\n")

# Extract standardised residuals from the EGARCH fit
std_resid <- residuals(fit_egarch, standardize = TRUE)

# --- 5a. Ljung-Box on standardised residuals ---
# Tests for remaining serial correlation in the mean equation.
lb_resid <- Box.test(std_resid, lag = 10, type = "Ljung-Box")
cat("Ljung-Box on standardised residuals (lag 10):\n")
cat("  p-value:", round(lb_resid$p.value, 4), "\n")
if (lb_resid$p.value > 0.05) {
  cat("  -> Not significant: no serial correlation remaining. Good.\n\n")
} else {
  cat("  -> Significant: serial correlation remains. Consider adding ARMA terms.\n\n")
}

# --- 5b. Ljung-Box on squared standardised residuals ---
# Tests for remaining ARCH effects in the variance equation.
lb_resid2 <- Box.test(std_resid^2, lag = 10, type = "Ljung-Box")
cat("Ljung-Box on SQUARED standardised residuals (lag 10):\n")
cat("  p-value:", round(lb_resid2$p.value, 4), "\n")
if (lb_resid2$p.value > 0.05) {
  cat("  -> Not significant: no ARCH effects remaining. Model fits well.\n\n")
} else {
  cat("  -> Significant: ARCH effects remain. Consider higher GARCH order.\n\n")
}

# --- 5c. ARCH-LM test on standardised residuals ---
arch_resid <- ArchTest(std_resid, lags = 10)
cat("ARCH-LM test on standardised residuals (lag 10):\n")
cat("  p-value:", round(arch_resid$p.value, 4), "\n")
if (arch_resid$p.value > 0.05) {
  cat("  -> Not significant: no remaining ARCH effects. Good.\n\n")
} else {
  cat("  -> Significant: model has not fully captured volatility clustering.\n\n")
}

# --- 5d. Jarque-Bera on standardised residuals ---
jb_resid <- jarque.bera.test(as.numeric(std_resid))
cat("Jarque-Bera normality test on standardised residuals:\n")
cat("  p-value:", round(jb_resid$p.value, 6), "\n")
if (jb_resid$p.value > 0.05) {
  cat("  -> Normality not rejected: distribution assumption is adequate.\n\n")
} else {
  cat("  -> Normality rejected: residuals still have fat tails.\n")
  cat("     This is common; Student-t specification already accounts for this.\n\n")
}

# --- 5e. Sign Bias Test ---
# Tests formally whether positive and negative shocks have different effects.
# A significant result supports the use of an asymmetric model (EGARCH/GJR).
cat("Sign Bias Test (tests for asymmetric effects):\n")
sb_test <- signbias(fit_egarch)
print(sb_test)
cat("\n")



plot(DateReturns,sigma(fit_egarch), type = "l", col = "red",
     main = "EGARCH(1,1) Conditional Volatility Vs Realized Volatility",
     xlab = "Time", ylab = "Volatility (%)")
lines(DateReturns, roll_vol, col = "steelblue",lwd = 1.5, lty = 2)
legend("topright", legend=c("EGARCH Vol", "Realized Vol"), col=c("red","steelblue"),lwd    = 2,bty    = "n", cex    = 0.8 )

# Plot 3: Standardised residuals
plot(std_resid, type = "l", col = "darkgreen",
     main = "Standardised Residuals",
     xlab = "Time", ylab = "Std. Residuals")
abline(h = c(-3, 3), col = "red", lty = 2)

# Plot 4: ACF of standardised residuals
acf(as.numeric(std_resid), main = "ACF of Standardised Residuals", lag.max = 30)

# Plot 5: ACF of squared standardised residuals
acf(as.numeric(std_resid)^2, main = "ACF of Squared Std. Residuals", lag.max = 30)

# Plot 6: QQ plot of standardised residuals
qqnorm(as.numeric(std_resid), main = "QQ Plot of Standardised Residuals")
qqline(as.numeric(std_resid), col = "red")

