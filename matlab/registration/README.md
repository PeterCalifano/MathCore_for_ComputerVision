# Registration

MATLAB functions that fit a similarity transform between corresponding 3-D point sets and split a point-cloud
error into offset, rotation, scale and residual parts.

| Function | Purpose |
|---|---|
| `EstimateSimilarityTransform` | Weighted fit of `target = s*R*source + t`, squared or radial Huber loss |
| `DecomposeSimilarityError` | Error budget of an estimated point cloud against its truth |
| `EnumSimilarityFitLoss` | Loss selector: `SQUARED` or `HUBER` |
| `EstimateSimilarityTransformCore`, `DecomposeSimilarityErrorCore` | Positional `%#codegen` entry points with typed inputs |

The public functions check the raw inputs and options and then call the cores. Code generation uses the cores.

## Definitions

- **Source and target.** Corresponding columns $x_i$ (source) and $y_i$ (target), $i = 1, \dots, N$, $N \ge 3$.
- **Weights.** $w_i \ge 0$. Only pairs with $w_i > 0$ enter the fit, the rank test and the sums. Zero-weight pairs
  still get residuals.
- **Similarity transform.** Scale $s > 0$, proper rotation $R \in SO(3)$ and translation $t$, mapping source to
  target: $y \approx sRx + t$. A rigid fit fixes $s = 1$.
- **Residual.** $r_i = y_i - (sRx_i + t)$, expressed in the target frame.

## Implemented equations

### Weighted similarity fit (Umeyama, 1991)

The fit minimizes

$$\sum_i w_i \lVert y_i - (sRx_i + t) \rVert^2 ,$$

so the residual and the scale estimate refer to the target frame. Horn (1987) discusses a symmetric scale
criterion that treats both point sets alike. This function does not use it.

With normalized weights $p_i = w_i / \sum_j w_j$ (the weights are first divided by their maximum to avoid
overflow):

$$\bar{x} = \sum_i p_i x_i, \qquad \bar{y} = \sum_i p_i y_i, \qquad \tilde{x}_i = x_i - \bar{x}, \qquad
\tilde{y}_i = y_i - \bar{y}$$

$$\sigma_x^2 = \sum_i p_i \lVert \tilde{x}_i \rVert^2, \qquad
\Sigma_{yx} = \sum_i p_i\, \tilde{y}_i \tilde{x}_i^\top = U D V^\top \ \text{(SVD)}$$

$$S = \operatorname{diag}\!\left(1,\ 1,\ \operatorname{sign}\det(UV^\top)\right), \qquad R = U S V^\top$$

$$s = \frac{\operatorname{tr}(DS)}{\sigma_x^2}, \qquad t = \bar{y} - sR\bar{x}$$

$S$ turns a reflection into the closest proper rotation by flipping the least-constrained axis. The centroids are
accumulated relative to the first active point to reduce cancellation. The returned `dWeightedRss` is
$\sum_i w_i \lVert \tilde{y}_i - sR\tilde{x}_i \rVert^2$ with the weights of the returned fit (`dWeights`). For
the Huber loss these include the robust factors.

**Rank test.** Let $\sigma_1 \ge \sigma_2 \ge \sigma_3$ be the singular values of the matrix with columns
$\sqrt{p_i}\,\tilde{x}_i$. The fit requires $\sigma_2 > \max(3, N_\text{active})\,\operatorname{eps}(\sigma_1)$,
so the source must span at least two dimensions. The tolerance has the same form as the one of the MATLAB `rank`
function, with the larger matrix dimension as the factor. `dSourceScatterEigenvalues` returns $\sigma_k^2$ and
`dSourceSpread` returns $\sigma_x^2 = \sum_k \sigma_k^2$.

If $\Sigma_{yx}$ has rank one, any rotation about the matched axis is optimal. The function then returns one proper
minimizer, and only the objective and the scale are unique.

### Radial Huber loss by IRLS (Huber, 1964; Holland and Welsch, 1977)

`enumLoss = EnumSimilarityFitLoss.HUBER` selects this loss. The default, `SQUARED`, stops after the closed-form fit.

Each iteration uses the residual norms $\rho_i = \lVert r_i \rVert$ of the previous fit over the active pairs:

$$c = k \, \frac{\operatorname{median}_i(\rho_i)}{1.5382}, \qquad
w_i^{(n+1)} = w_i \min\!\left(1, \frac{c}{\rho_i}\right)$$

Here $\chi^2_3(q)$ is the $q$ quantile of the chi-squared distribution with three degrees of freedom.
$1.5382 = \sqrt{\chi^2_3(0.5)}$ is the median norm of a 3-D standard normal vector, so for isotropic Gaussian noise
$\operatorname{median}(\rho)/1.5382$ estimates the per-axis standard deviation. With the default
$k = \sqrt{\chi^2_3(0.95)} = 2.7955$, about 5 % of the residuals of such noise exceed the cutoff and are
downweighted. Iteration stops when

$$\max\!\left(\frac{|\Delta s|}{s},\ \frac{\lVert \Delta R \rVert_F}{\sqrt{3}},\
\frac{\lVert \Delta t \rVert}{\max(\lVert t \rVert,\ s\,\sigma_x)}\right) < \text{tol}$$

or after `ui32MaxIterations` refits. If $c = 0$ the function returns the current fit and reports convergence only
when all residual norms are zero.

### Error decomposition (`DecomposeSimilarityError`)

Truth points are the source $x_i$ and estimated points the target $y_i$. With $e_i = y_i - x_i$,
$W = \sum_i w_i$ and the weighted mean error $\bar{e} = \sum_i w_i e_i / W$:

| Term | Equation |
|---|---|
| Total | $E_\text{tot} = \sum_i w_i \lVert e_i \rVert^2$ |
| Offset | $E_\text{off} = W \lVert \bar{e} \rVert^2$ |
| Rotation | $E_\text{rot} = \sum_i w_i \lVert e_i - \bar{e} \rVert^2 - E_\text{rigid}$ |
| Scale | $E_\text{scale} = (s - 1)^2\, W \sigma_x^2$ |
| Residual | $E_\text{res} = \sum_i w_i \lVert \tilde{y}_i - sR\tilde{x}_i \rVert^2$ |

$$E_\text{tot} = E_\text{off} + E_\text{rot} + E_\text{scale} + E_\text{res}$$

The rigid residual uses the rotation of the similarity fit:

$$E_\text{rigid} = \sum_i w_i \lVert \tilde{y}_i - R\tilde{x}_i \rVert^2, \qquad
\tilde{y}_i - R\tilde{x}_i = (e_i - \bar{e}) + (I - R)\,\tilde{x}_i .$$

For $s > 0$ both the rigid and the similarity objectives are minimized by the $R$ that maximizes
$\operatorname{tr}(R^\top \Sigma_{yx})$, so one SVD serves both fits. Substituting the optimal $s$ gives
$E_\text{rigid} - E_\text{res} = (s-1)^2 W \sigma_x^2$. $E_\text{rot} \ge 0$ in exact arithmetic because
$R = I$ is a feasible rigid fit. A computed $E_\text{rot}$ that is negative by less than
$N\,\text{eps}\,(E_\text{tot} - E_\text{off} + W\sigma_x^2)$ is round-off and is set to zero.
`dErrorsUpToTranslation` holds $\lVert e_i - \bar{e} \rVert$ for every pair.

## References

- Umeyama, S. (1991). Least-squares estimation of transformation parameters between two point patterns. IEEE
  Transactions on Pattern Analysis and Machine Intelligence, 13(4), 376-380. https://doi.org/10.1109/34.88573
- Horn, B. K. P. (1987). Closed-form solution of absolute orientation using unit quaternions. Journal of the
  Optical Society of America A, 4(4), 629-642. https://doi.org/10.1364/JOSAA.4.000629
- Huber, P. J. (1964). Robust estimation of a location parameter. The Annals of Mathematical Statistics, 35(1),
  73-101. https://doi.org/10.1214/aoms/1177703732
- Holland, P. W., and Welsch, R. E. (1977). Robust regression using iteratively reweighted least-squares.
  Communications in Statistics - Theory and Methods, 6(9), 813-827. https://doi.org/10.1080/03610927708827533
