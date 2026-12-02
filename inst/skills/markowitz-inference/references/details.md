# MarkowitzR: model, output fields and theory

## The model

Let x be the p-vector of asset returns and f the k-vector of features,
the first of which is usually the constant 1. Assume

    E[x | f] = B f,    Var(x | f) = Sigma,

with Sigma not depending on f. The Markowitz coefficient is
W = Sigma^-1 B, a p x k matrix. Given f, the portfolio W f maximizes the
conditional Sharpe ratio, and any positive multiple of it does as well.
With only the intercept, W = Sigma^-1 mu, the classical Markowitz
portfolio.

Let z = [f, x] and Theta = E[z z'], the uncentered second moment. The
inverse of Theta holds -W in its lower left block and Sigma^-1 in its lower
right block. MarkowitzR estimates Theta by the sample mean of z z' (the
weighted mean, with weights), estimates the covariance of vech(Theta-hat)
from the regression of vech(z z') on a constant with `vcov.func`, and maps
it to W and Sigma^-1 by the delta method.

## Constraints

- Jmat (p_j x p): the portfolio must be J' v for some v. The computation is
  done on the p_j returns J x, then mapped back to the p assets.
- Gmat (p_g x p): the portfolio must have zero covariance with each row of
  G, that is G Sigma w = 0. Its rowspace must lie in that of Jmat.
  In `mpfit`, each hedge contributes a row selecting that asset, stacked on
  top of any `Gmat` given.

## Fields of a `markowitz` object

`mp_vcov` returns, and `mpfit` extends:

| field | meaning |
|---|---|
| `W` | the Markowitz coefficient, p x k, sign flipped to be positive |
| `What` | covariance of vec(W) |
| `mu`, `Ohat` | vech(Theta^-1) and its covariance (note: not the sign-flipped version) |
| `widxs` | indices of W within `mu` and `Ohat` |
| `n` | effective sample size |
| `zeta.sq` | squared SNR, gain over hedges, or Hotelling-Lawley trace |
| `chol.V`, `chol.V.vcov` | the Cholesky block and its covariance, for the zeta.sq inference |
| `Theta`, `Theta.vcov` | only with `keep_theta=TRUE` |
| `fit.intercept`, `Jmat`, `Gmat`, `weights`, `normalize_wts`, `vcov.name` | the settings used |

`mpfit` adds `call`, `formula`, `terms`, `assets`, `hedges`, `features` and
`na.action`.

## The Cholesky trick

Factor Theta = C C' with C lower triangular. Blocked as Theta is,

    C = [C_Gamma, 0; B C_Gamma, C_Sigma],

where Gamma = E[f f']. Let V = C_Sigma^-1 B C_Gamma. Its squared Frobenius
norm is tr(Sigma^-1 B Gamma B'), the Hotelling-Lawley trace. With only the
intercept, this is zeta^2 = mu' Sigma^-1 mu.

Hedges rotate the assets to [G x, Q' x], and `given` features are moved to
the front. The target is then the sum of squares of the trailing block of
V, of length nu. By the delta method, using the derivative of the Cholesky
factor (Murray, 2016), v-hat is asymptotically normal with covariance
Omega_v. With d^2 = tr(Omega_v) / nu, the Cholesky coordinates make
Omega_v close to d^2 I, so

    |v-hat|^2 / d^2  ~  noncentral chi-square(nu, zeta^2 / d^2), approximately.

The interval inverts this in the noncentrality. The test of zero compares
|v-hat|^2 / d^2 with a central chi-square on nu degrees of freedom.

Known behavior:

- For iid Gaussian returns, the exact law is Hotelling's noncentral F, and
  the chi-square is its large-n limit. When nu is more than about a tenth
  of n, the chi-square interval sits too high and under-covers.
- Matching the first two moments of the quadratic form (a Satterthwaite
  correction) does not improve on the trace scaling d^2.
- With HAC estimators, the covariance of vech(Theta) has
  (k + p)(k + p + 1)/2 rows and is poorly estimated unless n is much
  larger than that.

## References

- Pav, S. E. "Asymptotic Distribution of the Markowitz Portfolio." 2013.
  doi:10.48550/arXiv.1312.0557
- Pav, S. E. "The Sharpe Ratio: Statistics and Applications." CRC Press,
  2021.
- Murray, I. "Differentiation of the Cholesky decomposition." 2016.
  doi:10.48550/arXiv.1602.07527
