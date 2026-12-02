# A worked example of Markowitz portfolio inference with MarkowitzR.
# Run with: Rscript example.R
# Uses only MarkowitzR and stats; sandwich is used if installed.
library(MarkowitzR)
set.seed(20261201)

# Fake monthly data: three assets, a market factor, a risk-free rate, and
# one predictive feature, divyld, known at the start of each month.
n <- 360
divyld <- rnorm(n)
MKT <- 0.006 + 0.04 * rnorm(n)
rf <- 0.002 + 0.0005 * rnorm(n)
A <- 0.004 + 0.5 * MKT + 0.002 * divyld + 0.03 * rnorm(n)
B <- 0.003 + 0.8 * MKT + 0.04 * rnorm(n)
C <- 0.002 + 1.1 * MKT - 0.001 * divyld + 0.05 * rnorm(n)
df <- data.frame(A, B, C, MKT, rf, divyld)

# 1. Unconditional Markowitz portfolio of excess returns.
fit0 <- mpfit(I(A - rf) + I(B - rf) + I(C - rf) ~ 1, data=df)
print(fit0)
coef(fit0)                       # the Markowitz portfolio, Sigma^-1 mu
confint(fit0)                    # Wald intervals on the weights
confint(fit0, parm="zeta.sq")    # Cholesky interval on the squared SNR

# 2. Hedged against the market: what do A, B, C add over MKT?
fit1 <- mpfit(A + B + C ~ 1 | MKT, data=df)
summary(fit1)
zeta_sq_test(fit1)               # H0: no gain over the market

# 3. Conditional on divyld, hedged against the market.
fit2 <- mpfit(A + B + C ~ divyld | MKT, data=df)
coef(fit2)                       # one column per feature
# does divyld add anything over the unconditional mean?
zeta_sq_test(fit2, given="(Intercept)")
# the conditional portfolio for the latest feature value:
coef(fit2) %*% c(1, tail(df$divyld, 1))

# 4. Robust standard errors, if sandwich is available.
if (requireNamespace("sandwich", quietly=TRUE)) {
  fit3 <- mpfit(A + B + C ~ divyld | MKT, data=df, vcov.func=sandwich::vcovHAC)
  print(coef(summary(fit3)))
}

# 5. Tidy output: tidy and glance are registered for the generics package.
if (requireNamespace("generics", quietly=TRUE)) {
  print(generics::tidy(fit2, conf.int=TRUE))
  print(generics::glance(fit2))
}

# 6. Annualizing: zeta^2 is in per-period units; for monthly data, the
# annualized squared SNR is 12 times it, and the annualized SNR is the
# square root of that.
zs <- confint(fit1, parm="zeta.sq")
sqrt(12 * pmax(zs, 0))
