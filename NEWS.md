# cmpp 0.1.0

## Results that must be computed again

The regression results of versions 0.0.1, 0.0.2 and 0.0.3 are wrong. Every analysis made with the functions listed here must be repeated.

- `estimate_parameters_GOR()`, `estimate_parameters_POM()`, `estimate_parameters_PHM()`: the log-likelihood was squared before it was maximised.
  As a log-likelihood is usually negative, the search moved away from the best fit and often stayed near the start values. The estimates,
  standard errors and p-values were therefore wrong.
- `Cmpp_CIF()`: its curves and tables come from these fits and were wrong.
- `log_f_rcpp()`, `log_f_rcpp2()`, `log_f_rcpp3()` and their gradients and Hessian: they gave the square of the log-likelihood and its derivatives.
- `CIF_res1()`, `CIF_Figs()`, `compute_hessian()`: the second derivatives had wrong signs. The standard errors and the confidence limits were
  wrong; the estimates of this model without covariates were not affected.
- `CIF_Figs()`: with the default names, the event of `delta1` was labelled as the competing risk and the other way round.

`FineGray_Model()` uses the package `cmprsk` and was not affected.

## Changes

- The fits are objects of class `cmpp_fit` with the methods `print`, `summary`, `coef`, `vcov`, `confint`, `logLik` (and so `AIC` and `BIC`),
  `nobs`, `predict`, `plot` and `as.data.frame`. The columns of the former data frame are still read with `$` and `[`.
- `predict(fit, newdata, times, cause)` gives the risk with one row per subject and one column per time, as functions for the evaluation of
  predictions need it.
- `Cmpp_CIF()` also returns the three fits and a table with their log-likelihood, AIC and BIC.
- The coefficients have the column names of `features`, when there are any, and not `Beta1`, `Beta2`, ...
- Gradients and Hessians are exact, no longer finite differences. The argument `h` of `Initialize()` is kept, without effect.
- The maximisation starts from values computed from the data and ends with Newton steps. Start values are no longer needed
  (`initial_params = NULL`) and those given do not change the result.
- Warnings when a fit does not converge, when the information matrix is singular, when `alpha` of the generalized odds rate model lies at the
  limit 0 of its range, and when the two fitted cumulative incidences of a subject add up to more than 1.
- `rho` may be positive; its sign was changed silently before. `alpha` or `rho` equal to 0 is computed as the limit.
- Wald p-values are given for `rho` and the coefficients, no longer for `alpha` and `tau`, for which 0 is the limit of the range.
- `CIF_Figs()`: the limits lie between 0 and 1 and are shown as a shaded band; new argument `level`.
- `Cmpp_CIF()` works with a single time in `predTime`. The figures start at time 0 and say which covariate values they show.
- `bootstrap_variance()` no longer changes the data set by `Initialize()`.
- `make_Dummy()` works for a single two-level column. `Data` and `features` have no default.
- Wrong or missing data, wrong arguments and collinear covariates stop with a message that says what is allowed.
- The data are kept in R, not behind a pointer in C++.
- The former example data set is replaced by simulated data, `sim_risks`.
- The packages dplyr, MASS, numDeriv, Rcpp, RcppEigen, tidyr and tidyselect are no longer needed.
- Tests are included.
