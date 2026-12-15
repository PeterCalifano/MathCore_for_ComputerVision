# Statistics

MATLAB functions for linear regression with heteroskedasticity-consistent inference, a median-based line fit, and
multiple-test p-value adjustment.

| Function | Purpose |
|---|---|
| `FitLinearRegressionHCCM` | OLS fit with classical or HC0-HC3 covariance, t tests and confidence intervals |
| `FitLinearRegressionHCCMCore` | Positional `%#codegen` entry point of the fit |
| `EnumRegressionCovarianceType` | Covariance selector: `CLASSICAL`, `HC0`, `HC1`, `HC2`, `HC3` |
| `EstimateTheilSenLine` | Median pairwise slope line (Theil-Sen) |
| `AdjustPValuesHolm` | Holm step-down adjusted p-values |

`FitLinearRegressionHCCM` and its core need `tcdf` and `tinv` (Statistics and Machine Learning Toolbox). The other
functions use base MATLAB.

## Definitions

- **OLS model.** $y = X\beta + \varepsilon$ with an $N \times K$ design $X$ of full column rank and $N > K$.
  Include a column of ones for an intercept.
- **Residual.** $e_i = y_i - x_i^\top \hat{\beta}$, where $x_i^\top$ is row $i$ of $X$.
- **Leverage.** $h_i = [X(X^\top X)^{-1}X^\top]_{ii}$, the $i$-th diagonal entry of the hat matrix. It is the
  derivative of the fitted value $\hat{y}_i$ with respect to $y_i$, with $0 \le h_i \le 1$ and $\sum_i h_i = K$.
- **Held-out prediction error.** $\tilde{e}_i = y_i - x_i^\top \hat{\beta}_{(i)} = e_i / (1 - h_i)$, where
  $\hat{\beta}_{(i)}$ is the fit without row $i$.
- **Heteroskedasticity.** The noise variance differs between observations. The classical covariance assumes one
  common variance and is then inconsistent.
- **HCCM (heteroskedasticity-consistent covariance matrix).** A covariance of $\hat{\beta}$ that stays valid under
  heteroskedasticity. It replaces the common variance with a separate weight $\omega_i$ per observation, built from
  the residual of that observation (White, 1980). Long and Ervin (2000) call these estimators HCCM.
- **HC0-HC3.** The variants of $\omega_i$ in the table below. HC1 adds a degrees-of-freedom factor to HC0
  (MacKinnon and White, 1985). HC2 and HC3 correct each residual for its leverage, because under constant variance
  $\operatorname{Var}(e_i) = \sigma^2 (1 - h_i)$ and high-leverage rows have small fitted residuals. HC2 is then
  unbiased. HC3 uses the squared held-out prediction error and approximates the jackknife covariance
  estimator. Long and Ervin (2000) recommend HC3 for $N < 250$.

## Implemented equations

### OLS fit

With the economy QR factorization $X = QR$:

$$\hat{\beta} = R^{-1} Q^\top y, \qquad e = y - X\hat{\beta}, \qquad h_i = \lVert Q_{i,:} \rVert^2, \qquad
\nu = N - K .$$

The design must have full column rank, tested as $\sigma_\min(R) > N\,\operatorname{eps}(\sigma_\max(R))$, where
$\operatorname{eps}(a)$ is the floating-point spacing at $a$.

### Covariance

All variants use the sandwich form

$$\hat{V} = (X^\top X)^{-1} X^\top \Omega X (X^\top X)^{-1}, \qquad \Omega = \operatorname{diag}(\omega_i),$$

computed as $\hat{V} = AA^\top$ with $A = (R^{-1}Q^\top)\operatorname{diag}(\sqrt{\omega_i})$, since
$(X^\top X)^{-1}X^\top = R^{-1}Q^\top$.

| `enumCovarianceType` | $\omega_i$ | Reference |
|---|---|---|
| `CLASSICAL` | $s^2 = \sum_j e_j^2 / \nu$ (gives $s^2 (X^\top X)^{-1}$) | |
| `HC0` | $e_i^2$ | White (1980) |
| `HC1` | $\dfrac{N}{\nu}\, e_i^2$ | MacKinnon and White (1985) |
| `HC2` | $\dfrac{e_i^2}{1 - h_i} = \tilde{e}_i^2 (1 - h_i)$ | MacKinnon and White (1985) |
| `HC3` (default) | $\dfrac{e_i^2}{(1 - h_i)^2} = \tilde{e}_i^2$ | MacKinnon and White (1985); Long and Ervin (2000) |

**High-leverage rows.** The computed $h_i$ carries an absolute rounding error of order eps, so $1 - h_i$ has a
relative error of order $\text{eps}/(1 - h_i)$. The fitted residual $e_i = (1 - h_i)\,\tilde{e}_i$ loses precision
at the same rate. For $h_i \le 0.5$ this error stays below about 2 eps, so the full-fit values are used. For
$h_i > 0.5$ the fit deletes row $i$, refits by QR ($X_{(i)} = Q_{(i)} R_{(i)}$) and uses

$$\tilde{e}_i = y_i - x_i^\top \hat{\beta}_{(i)}, \qquad
1 - h_i = \frac{1}{1 + \lVert R_{(i)}^{-\top} x_i \rVert^2}$$

(Sherman-Morrison formula, Belsley, Kuh and Welsch, 1980). The deleted design must keep full column rank, otherwise
the fit raises `FitLinearRegressionHCCM:UnitLeverage`. Since $\sum_i h_i = K$, fewer than $2K$ rows need a refit.

### Inference

$$\operatorname{SE}_j = \sqrt{\hat{V}_{jj}}, \qquad t_j = \frac{\hat{\beta}_j}{\operatorname{SE}_j}, \qquad
p_j = 2\,F_\nu(-|t_j|), \qquad
\hat{\beta}_j \pm t_{\nu,\,1-\alpha/2}\,\operatorname{SE}_j$$

$F_\nu$ is the Student t CDF with $\nu$ degrees of freedom, $t_{\nu,\,q}$ its quantile, and
$\alpha = 1 - $ `dConfidenceLevel`. With HC covariances the t reference is an approximation. A zero coefficient with
zero standard error gives undefined $t$ and $p$ (NaN).

### Theil-Sen line (Theil, 1950; Sen, 1968)

$$b = \operatorname{median}\left\{ \frac{y_j - y_i}{x_j - x_i} : i < j,\ x_i \ne x_j \right\}, \qquad
a = \operatorname{median}_i\,(y_i - b\,x_i)$$

The line is $y = a + b\,x$. Pairs with equal predictors are skipped before allocation. If a difference overflows,
both differences of that pair are recomputed from halved values, which leaves the ratio unchanged. The slope
buffer holds up to $N(N-1)/2$ values and the median sorts a copy, so all-distinct samples need about $8N^2$ bytes,
which is 3.2 GB at $N = 2 \times 10^4$.

### Holm adjustment (Holm, 1979)

For $m$ p-values sorted as $p_{(1)} \le \dots \le p_{(m)}$:

$$\tilde{p}_{(i)} = \min\!\left(1,\ \max_{j \le i}\,(m - j + 1)\, p_{(j)}\right)$$

The adjusted values are returned in the input order. Rejecting every hypothesis with $\tilde{p} \le \alpha$
controls the family-wise error rate at $\alpha$.

## References

- White, H. (1980). A heteroskedasticity-consistent covariance matrix estimator and a direct test for
  heteroskedasticity. Econometrica, 48(4), 817-838. https://doi.org/10.2307/1912934
- MacKinnon, J. G., and White, H. (1985). Some heteroskedasticity-consistent covariance matrix estimators with
  improved finite sample properties. Journal of Econometrics, 29(3), 305-325.
  https://doi.org/10.1016/0304-4076(85)90158-7
- Long, J. S., and Ervin, L. H. (2000). Using heteroscedasticity consistent standard errors in the linear
  regression model. The American Statistician, 54(3), 217-224. https://doi.org/10.1080/00031305.2000.10474549
- Belsley, D. A., Kuh, E., and Welsch, R. E. (1980). Regression Diagnostics: Identifying Influential Data and
  Sources of Collinearity. Wiley. https://doi.org/10.1002/0471725153
- Theil, H. (1950). A rank-invariant method of linear and polynomial regression analysis, I, II, III. Proceedings
  of the Koninklijke Nederlandse Akademie van Wetenschappen, 53, 386-392, 521-525, 1397-1412.
- Sen, P. K. (1968). Estimates of the regression coefficient based on Kendall's tau. Journal of the American
  Statistical Association, 63(324), 1379-1389. https://doi.org/10.1080/01621459.1968.10480934
- Holm, S. (1979). A simple sequentially rejective multiple test procedure. Scandinavian Journal of Statistics,
  6(2), 65-70.
