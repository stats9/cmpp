# cmpp

<!-- badges: start -->
[![Ubuntu](https://github.com/stats9/cmpp/actions/workflows/check-ubuntu.yaml/badge.svg)](https://github.com/stats9/cmpp/actions/workflows/check-ubuntu.yaml)
[![Ubuntu R-devel](https://github.com/stats9/cmpp/actions/workflows/check-ubuntu-devel.yaml/badge.svg)](https://github.com/stats9/cmpp/actions/workflows/check-ubuntu-devel.yaml)
[![Ubuntu R-oldrel](https://github.com/stats9/cmpp/actions/workflows/check-ubuntu-oldrel.yaml/badge.svg)](https://github.com/stats9/cmpp/actions/workflows/check-ubuntu-oldrel.yaml)
[![macOS](https://github.com/stats9/cmpp/actions/workflows/check-macos.yaml/badge.svg)](https://github.com/stats9/cmpp/actions/workflows/check-macos.yaml)
[![Windows](https://github.com/stats9/cmpp/actions/workflows/check-windows.yaml/badge.svg)](https://github.com/stats9/cmpp/actions/workflows/check-windows.yaml)
[![Sanitizers](https://github.com/stats9/cmpp/actions/workflows/sanitizers.yaml/badge.svg)](https://github.com/stats9/cmpp/actions/workflows/sanitizers.yaml)
[![CRAN](https://img.shields.io/cran/v/cmpp.svg)](https://CRAN.R-project.org/package=cmpp)
[![Downloads](https://cranlogs.r-pkg.org/badges/grand-total/cmpp)](https://CRAN.R-project.org/package=cmpp)
[![License: GPL (>= 2)](https://img.shields.io/badge/license-GPL%20(%3E%3D%202)-blue.svg)](https://www.gnu.org/licenses/old-licenses/gpl-2.0.html)
<!-- badges: end -->

Direct parametric models of the cumulative incidence functions of two competing risks, estimated together by maximum likelihood
(Jeong and Fine, 2006, 2007).

> **Results of the regression functions of versions 0.0.1 to 0.0.3 were wrong and must be computed again.** See [NEWS](NEWS.md).

| Model | Function | exp(coefficient) |
|---|---|---|
| Gompertz form, without covariates | `estimate_parameters()`, `CIF_res1()`, `CIF_Figs()` | |
| Proportional hazards | `estimate_parameters_PHM()` | subdistribution hazard ratio |
| Proportional odds | `estimate_parameters_POM()` | odds ratio of the cumulative incidence |
| Generalized odds rate, contains both | `estimate_parameters_GOR()` | depends on `alpha` |

`Cmpp_CIF()` gives the cumulative incidences of the three regression models for chosen covariate values. `FineGray_Model()` fits the
semiparametric Fine-Gray model with the package `cmprsk`, for comparison.

## Installation

```r
# install.packages("remotes")
remotes::install_github("stats9/cmpp")
```

## Example

`sim_risks` holds simulated data of 400 subjects: treatment, age, time, and cause (0 = censored, 1 = event of interest, 2 = competing event).

```r
library(cmpp)
with(sim_risks, Initialize(cbind(treatment, age), time, cause == 1, cause == 2))

ph <- estimate_parameters_PHM()
po <- estimate_parameters_POM()
summary(ph)
AIC(ph, po)
BIC(ph, po)
predict(ph, data.frame(treatment = 0:1, age = 60), times = c(1, 5, 10), cause = 1)

res <- Cmpp_CIF(featureID = c(1, 2), featureValue = c(1, 65), RiskNames = c("Relapse", "Death"),
                TypeMethod = "PHM", predTime = c(1, 5, 10))
res$CIF$CIFAdjusted
res$Plot$Plot_InputModel

CIF_Figs(RiskNames = c("Relapse", "Death"))   # without covariates, with confidence limits
```

A categorical covariate is coded first, for example with `make_Dummy()`.

## Evaluation of the predictions

`predict()` returns the matrix of risks (subjects by times) that evaluation functions ask for. With `assess()` of the package
[SurvX](https://github.com/stats9/SurvX) a fit is used directly:

```r
SurvX::assess(list(PH = ph, PO = po), time = "time", status = "cause", data = sim_risks, times = c(3, 6), cause = 1)

# 5-fold cross-validation: the model is fitted again to each training set
refit <- function(data) {
  with(data, Initialize(cbind(treatment, age), time, cause == 1, cause == 2))
  estimate_parameters_PHM()
}
SurvX::assess(ph, time = "time", status = "cause", data = sim_risks, times = c(3, 6), cause = 1,
              fit = refit, validation = "cv", seed = 1)
```

## Limits

- Two competing risks, right-censored data, covariates that do not change with time.
- The curves have a Gompertz form. The figure of `FineGray_Model()` shows nonparametric curves for comparison.
- The two fitted cumulative incidences can add up to more than 1 when few subjects are censored late; a warning says so.

## References

Jeong, J.-H. and Fine, J. (2006). Direct parametric inference for the cumulative incidence function. *Applied Statistics*, 55(2), 187-200.
<https://doi.org/10.1111/j.1467-9876.2006.00532.x>

Jeong, J.-H. and Fine, J. P. (2007). Parametric regression on cumulative incidence function. *Biostatistics*, 8(2), 184-196.
<https://doi.org/10.1093/biostatistics/kxj040>
