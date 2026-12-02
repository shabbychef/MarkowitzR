---
name: markowitz-inference
description: Statistical inference on the Markowitz (maximum Sharpe) portfolio with the MarkowitzR R package. Use when estimating mean-variance optimal portfolio weights from asset returns and asking how uncertain they are; testing whether assets add Sharpe over a benchmark or hedge (spanning, Rao or Giri tests); fitting a conditional portfolio whose expected returns are linear in predictive features; or getting confidence intervals and tests on the squared signal-noise ratio (squared Sharpe) of the optimal portfolio, or the Hotelling-Lawley trace. Covers mpfit, mp_vcov, confint, zeta_sq_test, summary, tidy and glance.
---

# Markowitz portfolio inference with MarkowitzR

MarkowitzR estimates the Markowitz portfolio, W = Sigma^-1 mu, or its
conditional generalization, the Markowitz coefficient, together with the
asymptotic covariance of the estimate. It does this by the delta method on
the second moment of the augmented vector [features, returns], so any
sandwich-type variance estimator (robust, HAC) carries through. It also
gives inference on the squared signal-noise ratio of the optimal portfolio
by the "Cholesky trick", which behaves far better than a normal
approximation near zero.

A runnable tour of everything below is in `scripts/example.R`. The model,
the output fields and the theory are in `references/details.md`. Once the
package is installed, this directory is at
`system.file("skills/markowitz-inference", package="MarkowitzR")`.

## When to use it

- "Which of these assets matter in the max-Sharpe portfolio, and are the
  weights significantly different from zero?"
- "Do these strategies add anything over the market (or over a set of
  factors)?" This is a hedged fit, and the test is on the squared SNR gained
  over the hedges.
- "Does this predictor (dividend yield, a signal, a regime dummy) improve
  the optimal portfolio?" This is a conditional fit, tested with `given`.
- "What is a confidence interval on the maximal achievable Sharpe ratio of
  these assets?"

It is not for portfolio construction under budget, long-only, leverage or
position constraints; see "Limits" below.

## The main entry point: `mpfit`

```r
library(MarkowitzR)
fit <- mpfit(assets ~ features | hedges, data=df,
             weights=, subset=, na.action=,
             vcov.func=vcov, Jmat=NULL, Gmat=NULL,
             normalize_wts=TRUE, keep_theta=FALSE)
```

The formula has three parts.

- **Assets**, on the left: columns joined with `+`. Expressions work, and
  are the way to use excess returns: `I(A - rf) + I(B - rf)`. There is no
  `offset`. A lone `.` means every column of `data` not used elsewhere
  (as a feature, hedge, weight or in `subset`). A repeated asset counts
  once, as in `lm`.
- **Features**, between `~` and `|`: the linear conditional expectation
  model, E[x | f] = B f. `~ 1` is the unconditional model. They go through
  `model.matrix`, so factors, `log(x)` and interactions work. `0 +` drops
  the intercept, and then at least one feature is needed.
- **Hedges**, after `|`: plain column names of assets the portfolio must
  have zero covariance with. They are held in the portfolio, so they get
  rows in `coef(fit)`. To hedge a combination of assets, pass `Gmat`.

Rules that are easy to get wrong:

- **Timing.** Row i must hold the features known at time i and the
  returns over the next period. Lag the features yourself; `mpfit` does
  not.
- **Units.** Everything is per period, in the units of the returns.
  Annualize the squared SNR by multiplying by the number of periods per
  year (12 for monthly data); annualize the SNR by its square root. Do not
  pass annualized or percentage returns and then compare across
  frequencies.
- **Excess returns.** The Markowitz portfolio should be computed on
  returns in excess of the risk-free rate, unless the question is about
  raw returns.

`mp_vcov(X, feat=, ...)` computes the same thing from a return matrix `X`
and a feature matrix `feat`, without names or a formula. `mpfit` is
preferred; use `mp_vcov` when the data are already matrices.

## Reading the output

| Call | Gives |
|---|---|
| `print(fit)`, `summary(fit)` | coefficient table with Wald z values, and the squared SNR with its Cholesky interval and test |
| `coef(fit)` | W: one row per asset (hedges included), one column per feature, intercept first |
| `vcov(fit)` | covariance of vec(W), named like `"A x (Intercept)"` |
| `coef(summary(fit))` | the coefficient table as a matrix, as for `lm` |
| `confint(fit)` | Wald intervals on the elements of W; `parm=` picks them by name or index |
| `confint(fit, parm="zeta.sq")` | Cholesky interval on the squared SNR (see below) |
| `zeta_sq_test(fit, zeta_sq_0=0)` | Cholesky test, an `htest`; one-sided "greater" by default |
| `generics::tidy(fit, conf.int=TRUE)` | one row per element of W, grouped by asset, with a `hedge` column |
| `generics::glance(fit)` | one row: nobs, counts, zeta.sq, its interval and p-value, the vcov name |
| `nobs(fit)` | the effective sample size |

Interpreting W:

- The Markowitz portfolio is scale free: any positive multiple of W has
  the same Sharpe ratio. W itself is the portfolio with unit risk aversion,
  not a set of weights summing to one. To scale it to a target volatility
  sigma*, use `w * sigma* / sqrt(t(w) %*% S %*% w)`, with S the sample
  covariance of the returns.
- In a conditional fit, the portfolio at time t is `coef(fit) %*% c(1, f_t)`,
  the coefficient times that period's features, intercept included.
- Wald statistics on single weights answer "is this weight zero, holding
  the others in the portfolio". They are not tests of whether an asset
  should be held at all; for that, compare fits with and without it, or
  use a hedged fit.

## The squared signal-noise ratio

`zeta.sq` (in `glance`, `summary`, `confint(parm="zeta.sq")` and
`zeta_sq_test`) is:

- unconditional, no hedges: zeta^2 = mu' Sigma^-1 mu, the squared Sharpe
  ratio of the optimal portfolio;
- with hedges: the squared SNR gained over the hedges (the Rao, or Giri,
  statistic). A test of zero is a test that the assets add nothing over the
  hedges;
- conditional: the Hotelling-Lawley trace, the expected squared SNR of the
  conditional Markowitz portfolio;
- with `given=` features: the part of it due to the other features beyond
  what the given ones predict. `given="(Intercept)"` asks whether the
  features add anything over the unconditional mean.

The interval and test compare |v|^2 / d^2 with a noncentral chi-square.
`d.sq` is printed by `zeta_sq_test`. A `given` set that does not lead the
features of the fit (for example, the second feature alone) needs the second
moment kept: refit with `update(fit, keep_theta=TRUE)`.

The estimate is biased upward, often badly when the true value is small,
so report the interval, not just the point estimate. The lower limit is
often exactly zero.

## Choosing `vcov.func`

- `vcov` (default): iid returns, any distribution. Allows heavy tails.
- `"normal"`: assumes Gaussian returns, and needs the intercept. Use it
  only when normality is credible.
- `sandwich::vcovHC`: heteroskedasticity, no autocorrelation.
- `sandwich::vcovHAC`: autocorrelation or volatility clustering (GARCH),
  typical for daily or overlapping returns.

The variance being estimated is that of the second moment of
[features, returns], which has (k + p)(k + p + 1)/2 entries for k features
(including the intercept) and p assets and hedges. Robust estimators,
especially HAC, need n to be large compared with that count. With 10 assets
and 120 monthly observations, HAC intervals on the squared SNR under-cover.
Prefer fewer assets, or the default `vcov`, when n is small.

## Weights

`weights=` are replication weights: the second moment is the weighted mean.

- `normalize_wts=TRUE` (default): survey weights, rescaled to mean one. The
  sample size stays the number of rows, and any `vcov.func` works. Inverse
  variance weights, `1/sigma_t^2`, give weighted least squares under
  conditional heteroskedasticity. The portfolio at time t is then
  `coef(fit) %*% f_t / sigma_t^2`.
- `normalize_wts=FALSE`: frequency weights. Equivalent to repeating rows,
  with the sum of the weights as the sample size. Only with the default
  `vcov` or `"normal"`.

## Constraints

- **Hedges** (zero covariance with some assets): the `| hedges` part of the
  formula, or `Gmat` for combinations. Each row of `Gmat` is a portfolio,
  with one column per asset and hedge, assets first; colnames are matched
  to names.
- **Subspace** (invest only in some portfolios): `Jmat`, one row per
  allowed portfolio. Results are mapped back to the assets. The rowspace of
  `Gmat` must lie in that of `Jmat`.

## Limits

- No budget (weights sum to one), long-only, leverage or position-size
  constraints. These are inequality or scale-dependent constraints that the
  delta-method framework here does not handle. A long-only fit conditional
  on which weights are zero is a `Jmat` fit on the remaining assets, but
  its intervals ignore the selection.
- The covariance of returns is assumed not to depend on the features.
  Handle time-varying volatility with inverse variance `weights`.
- The intervals are asymptotic. When the number of assets times features
  is more than about a tenth of n, the zeta.sq interval sits too high and
  under-covers; say so when reporting.

## Lower-level functions

`theta_vcov(X)` and `itheta_vcov(X)` give the second moment of [1, x] and
its inverse, with their asymptotic covariance. The inverse holds the
negative Markowitz portfolio; passing `-X` is the idiom for getting it with
a positive sign. Most users want `mpfit` or `mp_vcov` instead.

## Reporting checklist

1. State the returns used (excess or raw), the frequency, n, and the
   `vcov.func`.
2. Give W with standard errors or intervals, and note that it is scale
   free.
3. Give zeta.sq with its Cholesky interval, annualized if helpful, and
   the test of zero (or of the gain over hedges).
4. For conditional fits, say whether the features add anything
   (`zeta_sq_test(fit, given="(Intercept)")`).
5. Flag small n relative to the number of assets and features, and
   whether the features were lagged.
