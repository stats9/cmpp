#' Cumulative incidence and density of the regression models
#'
#' Cumulative incidence \eqn{F(x; z)} of one risk and its derivative \eqn{f(x; z)}, for given parameters and covariates. The names without
#' a number belong to the generalized odds rate model (GOR), those with 2 to the proportional odds model (POM) and those with 3 to the
#' proportional hazards model (PHM).
#'
#' @param Params parameters of one risk: \code{(alpha, tau, rho, beta)} for GOR, \code{(tau, rho, beta)} for POM and PHM, with one
#'   \code{beta} per covariate. \code{alpha >= 0} and \code{tau > 0}; the formula is in \code{\link{cmpp-package}}.
#' @param Z covariate values of one subject.
#' @param x numeric vector of times, not negative.
#' @return A numeric vector as long as \code{x}.
#' @examples
#' F_cdf_rcpp3(c(0.12, -0.25, -0.6), Z = 1, x = c(1, 5, 10))
#' F_cdf_rcpp2(c(0.12, -0.25, -0.6), Z = 1, x = c(1, 5, 10))
#' F_cdf_rcpp(c(0.5, 0.12, -0.25, -0.6), Z = 1, x = c(1, 5, 10))
#' f_pdf_rcpp3(c(0.12, -0.25, -0.6), Z = 1, x = c(1, 5, 10))
#' @name F_cdf_rcpp
NULL
#' @rdname F_cdf_rcpp
#' @export
F_cdf_rcpp <- function(Params, Z, x) .model_curve(Params, Z, x, "GOR", 1L)
#' @rdname F_cdf_rcpp
#' @export
F_cdf_rcpp2 <- function(Params, Z, x) .model_curve(Params, Z, x, "POM", 1L)
#' @rdname F_cdf_rcpp
#' @export
F_cdf_rcpp3 <- function(Params, Z, x) .model_curve(Params, Z, x, "PHM", 1L)
#' @rdname F_cdf_rcpp
#' @export
f_pdf_rcpp <- function(Params, Z, x) .model_curve(Params, Z, x, "GOR", 2L)
#' @rdname F_cdf_rcpp
#' @export
f_pdf_rcpp2 <- function(Params, Z, x) .model_curve(Params, Z, x, "POM", 2L)
#' @rdname F_cdf_rcpp
#' @export
f_pdf_rcpp3 <- function(Params, Z, x) .model_curve(Params, Z, x, "PHM", 2L)

#' Log-likelihood of the regression models
#'
#' Log-likelihood of the data of \code{\link{Initialize}}, its gradient and its Hessian. The names without a number belong to the
#' generalized odds rate model (GOR), those with 2 to the proportional odds model (POM) and those with 3 to the proportional hazards model
#' (PHM).
#'
#' @param Params parameters of both risks one after the other: \code{(alpha, tau, rho, beta)} for GOR, \code{(tau, rho, beta)} for POM and
#'   PHM, with one \code{beta} per covariate.
#' @details A subject with an event of risk \eqn{k} contributes \eqn{\log f_k(t; z)}{log f_k(t; z)}, a censored subject
#'   \eqn{\log\{1 - F_1(t; z) - F_2(t; z)\}}{log(1 - F_1(t; z) - F_2(t; z))} (Jeong and Fine, 2007).
#' @return \code{log_f_rcpp}, \code{log_f_rcpp2}, \code{log_f_rcpp3}: the log-likelihood, \code{-Inf} where the model is impossible for the
#'   data (\code{alpha < 0}, \code{tau <= 0}, or cumulative incidences that add up to 1 or more for a censored subject).
#'   \code{compute_log_f_gradient_*}: vector of the first derivatives. \code{compute_log_f_hessian_rcpp}: matrix of the second derivatives.
#'   The derivatives are exact, and \code{NA} where the value is \code{-Inf}.
#' @references Jeong, J.-H. and Fine, J. P. (2007). Parametric regression on cumulative incidence function.
#'   \emph{Biostatistics}, 8(2), 184-196.
#' @examples
#' with(sim_risks, Initialize(treatment, time, cause == 1, cause == 2))
#' log_f_rcpp3(c(0.12, -0.25, -0.6, 0.06, -0.2, 0.2))
#' compute_log_f_gradient_rcpp3(c(0.12, -0.25, -0.6, 0.06, -0.2, 0.2))
#' @name log_f_rcpp
NULL
#' @rdname log_f_rcpp
#' @export
log_f_rcpp <- function(Params) .loglik(Params, .data_now(), "GOR")$value
#' @rdname log_f_rcpp
#' @export
log_f_rcpp2 <- function(Params) .loglik(Params, .data_now(), "POM")$value
#' @rdname log_f_rcpp
#' @export
log_f_rcpp3 <- function(Params) .loglik(Params, .data_now(), "PHM")$value
#' @rdname log_f_rcpp
#' @export
compute_log_f_gradient_rcpp <- function(Params) .loglik(Params, .data_now(), "GOR")$gradient
#' @rdname log_f_rcpp
#' @export
compute_log_f_gradient_rcpp2 <- function(Params) .loglik(Params, .data_now(), "POM")$gradient
#' @rdname log_f_rcpp
#' @export
compute_log_f_gradient_rcpp3 <- function(Params) .loglik(Params, .data_now(), "PHM")$gradient
#' @rdname log_f_rcpp
#' @export
compute_log_f_hessian_rcpp <- function(Params) .loglik(Params, .data_now(), "GOR")$hessian

#' Fit of the regression models
#'
#' Estimates the cumulative incidence functions of both risks together by maximum likelihood (Jeong and Fine, 2007), for the data of
#' \code{\link{Initialize}}: generalized odds rate model (GOR), proportional odds model (POM) or proportional hazards model (PHM).
#'
#' @param initial_params start values of all parameters in the order of the result, or \code{NULL} for start values computed from the data.
#'   The maximisation is also started from the values of the data when others are given, and the better maximum is returned.
#' @param FeaturesNames names of the covariates in the result and in \code{predict}. \code{NULL}: the column names of \code{features} in
#'   \code{\link{Initialize}}, or \code{Beta1}, \code{Beta2}, ... when there are none.
#' @param Method method of \code{\link[stats]{optim}} for the first part of the maximisation, as in \code{\link{estimate_parameters}}.
#' @details
#' The model is written in \code{\link{cmpp-package}}. \code{exp(Beta)} is a subdistribution hazard ratio in PHM and an odds ratio of the
#' cumulative incidence in POM. In GOR its meaning depends on \code{alpha}; that model mainly shows which of the other two is closer to the
#' data (\code{alpha} near 0: PHM, near 1: POM). The data say little about \code{alpha}: in simulated data of
#' 20000 subjects its standard error was still about 0.5. With fewer events it is often estimated as 0, the limit of its range. This is said in a warning, and the standard errors are then those for \code{alpha} held at 0.
#'
#' Standard errors come from the observed information. There is a warning when the maximisation does not converge, when the information is
#' singular, and when the two fitted cumulative incidences of a subject add up to more than 1.
#' @return An object of class \code{\link{cmpp_fit}}, for which \code{summary}, \code{logLik}, \code{AIC}, \code{BIC}, \code{coef}, \code{vcov},
#'   \code{confint}, \code{nobs}, \code{predict} and \code{plot} work. \code{as.data.frame} gives the printed table, whose columns are also elements of the object:
#'   \code{Parameter}, \code{Estimate}, \code{S.E} and \code{PValue} (Wald test of the value 0; \code{NA} for \code{alpha} and \code{tau}, for which 0 is the
#'   limit of the range).
#' @references Jeong, J.-H. and Fine, J. P. (2007). Parametric regression on cumulative incidence function.
#'   \emph{Biostatistics}, 8(2), 184-196.
#' @seealso \code{\link{Cmpp_CIF}} for the cumulative incidences of the three models at once.
#' @examples
#' with(sim_risks, Initialize(cbind(treatment, age), time, cause == 1, cause == 2))
#' fit <- estimate_parameters_PHM()
#' fit
#' logLik(fit)
#' AIC(fit)
#' estimate_parameters_POM()
#' @name estimate_parameters_PHM
NULL
#' @rdname estimate_parameters_PHM
#' @export
estimate_parameters_GOR <- function(initial_params = NULL, FeaturesNames = NULL, Method = "BFGS") .regression("GOR", initial_params, FeaturesNames, Method)
#' @rdname estimate_parameters_PHM
#' @export
estimate_parameters_POM <- function(initial_params = NULL, FeaturesNames = NULL, Method = "BFGS") .regression("POM", initial_params, FeaturesNames, Method)
#' @rdname estimate_parameters_PHM
#' @export
estimate_parameters_PHM <- function(initial_params = NULL, FeaturesNames = NULL, Method = "BFGS") .regression("PHM", initial_params, FeaturesNames, Method)

.regression <- function(model, initial_params, FeaturesNames, Method) {
  d <- .data_now()
  features <- .covariate_names(if (is.null(FeaturesNames)) .own_names(d$features) else FeaturesNames, ncol(d$features), "Beta", "FeaturesNames")
  .regression_fit(.fit(d, model, initial_params, Method), model, d, features)
}
.regression_fit <- function(f, model, d, features) {
  one <- c(if (model == "GOR") "alpha", "tau", "rho", features)
  .new_fit(f, model, d, c(paste0("Risk1:", one), paste0("Risk2:", one)), rep(seq_along(one) >= length(one) - length(features), 2L), features)
}
# column names of the data, when every covariate has a different one
.own_names <- function(X) {
  v <- colnames(X)
  if (is.null(v) || anyNA(v) || any(v == "") || anyDuplicated(v)) NULL else v
}

.covariate_names <- function(names, p, prefix, argument) {
  if (is.null(names)) return(paste0(prefix, seq_len(p)))
  if (!is.character(names) || length(names) != p || anyNA(names) || anyDuplicated(names)) stop(argument, " must have one different name for each of the ", p, " covariate(s)", call. = FALSE)
  names
}

#' Cumulative incidences for given covariate values
#'
#' Fits the three regression models of \code{\link{estimate_parameters_PHM}} and computes and draws the cumulative incidences of both
#' risks for one set of covariate values.
#'
#' @param featureID column numbers of the covariates whose values are given in \code{featureValue}.
#' @param featureValue values of these covariates. All other covariates are held at their means in the data. \code{NULL} for both
#'   arguments: all covariates at their means.
#' @param RiskNames names of the events of \code{delta1} and \code{delta2}. \code{NULL}: \code{"Risk1"} and \code{"Risk2"}.
#' @param TypeMethod model of the tables and of the single figure: \code{"GOR"}, \code{"POM"} or \code{"PHM"}.
#' @param predTime times, not negative. \code{NULL}: the times in the data.
#' @param optimMethod method of \code{\link[stats]{optim}}, as in \code{\link{estimate_parameters}}.
#' @details The mean of a 0/1 covariate is a proportion, and the curve at the means is that of an average covariate value, not the average
#'   of the curves of the subjects.
#' @return A list:
#' \describe{
#'   \item{Time}{\code{InputTime}, the argument \code{predTime}, and the times of the figures, \code{TimeForPlotAdjusted} (0 to the largest
#'     time asked for) and \code{TimeForPlotnull} (0 to the largest time in the data).}
#'   \item{CIF}{\code{CIFNULL} (columns \code{CIF}, \code{Time}, \code{Risk}): all covariates at their means; \code{CIFAdjusted} (columns
#'     \code{Time}, \code{CIFAdjusted}, \code{Risk}): the given values at the times \code{predTime}; both for the model \code{TypeMethod}.}
#'   \item{Plot}{\code{ggplot} objects: \code{PlotNull_AllModels}, \code{PlotAdjusted_AllModels} (the three models side by side) and
#'     \code{Plot_InputModel}.}
#'   \item{Fits}{the three fitted models, objects of class \code{\link{cmpp_fit}}.}
#'   \item{Comparison}{data frame with the number of parameters, the log-likelihood, \code{AIC} and \code{BIC} of each model.}
#' }
#' @examples
#' with(sim_risks, Initialize(cbind(treatment, age), time, cause == 1, cause == 2))
#' res <- Cmpp_CIF(featureID = c(1, 2), featureValue = c(1, 65), RiskNames = c("Relapse", "Death"),
#'                 TypeMethod = "PHM", predTime = c(1, 5, 10))
#' res$CIF$CIFAdjusted
#' res$Comparison
#' res$Plot$Plot_InputModel
#' @export
Cmpp_CIF <- function(featureID = NULL, featureValue = NULL, RiskNames = NULL, TypeMethod = "GOR", predTime = NULL, optimMethod = "BFGS") {
  d <- .data_now()
  models <- names(.models)
  if (!is.character(TypeMethod) || length(TypeMethod) != 1L || !TypeMethod %in% models) stop("TypeMethod must be \"GOR\", \"POM\" or \"PHM\"", call. = FALSE)
  RiskNames <- .risk_names(RiskNames, c("Risk1", "Risk2"))
  p <- ncol(d$features)
  zNull <- z <- unname(colMeans(d$features))
  if (is.null(featureID) != is.null(featureValue)) stop("featureID and featureValue must be given together", call. = FALSE)
  if (!is.null(featureID)) {
    if (!is.numeric(featureID) || !all(featureID %in% seq_len(p)) || anyDuplicated(featureID)) stop("featureID must have different column numbers from 1 to ", p, call. = FALSE)
    if (!is.numeric(featureValue) || length(featureValue) != length(featureID) || any(!is.finite(featureValue)))
      stop("featureValue must have one finite number for each value of featureID", call. = FALSE)
    z[featureID] <- featureValue
  }
  times <- if (is.null(predTime)) d$time else predTime
  if (!is.numeric(times) || !length(times) || any(!is.finite(times)) || any(times < 0)) stop("predTime must have finite times that are not negative", call. = FALSE)
  features <- .covariate_names(.own_names(d$features), p, "Beta", "")
  fits <- lapply(stats::setNames(models, models), function(m) .regression_fit(.fit(d, m, NULL, optimMethod), m, d, features))
  par <- lapply(fits, function(f) f$Estimate)
  l <- lapply(fits, logLik.cmpp_fit)
  comparison <- data.frame(Model = models, df = vapply(l, attr, 0, "df"), logLik = vapply(l, as.numeric, 0), AIC = vapply(l, stats::AIC, 0),
                           BIC = vapply(l, stats::BIC, 0), row.names = NULL)
  table <- function(t, z, value) {
    out <- do.call(rbind, lapply(models, function(m) do.call(rbind, lapply(1:2, function(k) {
      v <- .model_curve(par[[m]][seq_len(length(par[[m]]) / 2) + (k - 1L) * length(par[[m]]) / 2], z, t, m, 1L)
      data.frame(Model = m, Time = t, CIF = v, Risk = RiskNames[k])
    }))))
    out$Model <- factor(out$Model, levels = models)
    out$Risk <- factor(out$Risk, levels = RiskNames)
    names(out)[3L] <- value
    out
  }
  only <- function(a, columns) { a <- a[a$Model == TypeMethod, columns]; rownames(a) <- NULL; a }
  end <- if (max(times) > 0) max(times) else max(d$time)
  t_fig <- seq(0, end, length.out = 100L)
  t_null <- seq(0, max(d$time), length.out = 100L)
  fig <- table(t_fig, z, "CIFAdjusted")
  null <- table(t_null, zNull, "CIF")
  title <- "Cumulative incidence functions"
  at <- if (is.null(featureID)) "All covariates at their means" else paste0("Covariate ", paste(featureID, "=", format(featureValue, trim = TRUE), collapse = ", "),
                                                                       if (length(featureID) < p) "; the others at their means")
  facets <- ggplot2::facet_wrap(ggplot2::vars(.data$Model))
  list(Time = list(InputTime = predTime, TimeForPlotAdjusted = t_fig, TimeForPlotnull = t_null),
       CIF = list(CIFNULL = only(null, c("CIF", "Time", "Risk")), CIFAdjusted = only(table(times, z, "CIFAdjusted"), c("Time", "CIFAdjusted", "Risk"))),
       Plot = list(PlotNull_AllModels = .cif_plot(null, "CIF") + facets + ggplot2::labs(title = title, caption = "All covariates at their means"),
                   PlotAdjusted_AllModels = .cif_plot(fig, "CIFAdjusted") + facets + ggplot2::labs(title = title, caption = at),
                   Plot_InputModel = .cif_plot(fig[fig$Model == TypeMethod, ], "CIFAdjusted") + ggplot2::labs(title = title, subtitle = .long_names[[TypeMethod]], caption = at)),
       Fits = fits, Comparison = comparison)
}

#' Fine-Gray model for the same data
#'
#' Fits the semiparametric proportional subdistribution hazards model with \code{\link[cmprsk]{crr}} and computes nonparametric cumulative
#' incidences with \code{\link[cmprsk]{cuminc}}, as a comparison for \code{\link{estimate_parameters_PHM}}.
#'
#' @param CovarNames names of the covariates. \code{NULL}: \code{beta1}, \code{beta2}, ...
#' @param Failcode risk that is modelled, 1 (\code{delta1}) or 2 (\code{delta2}).
#' @param RiskNames names of the two risks. \code{NULL}: \code{"Risk1"} and \code{"Risk2"}.
#' @return A list with \code{Results}, the summary of the \code{crr} fit, \code{Plot}, a \code{ggplot} of the nonparametric cumulative
#'   incidences, and \code{CIF_Results}, a data frame of their steps (\code{Risk}, \code{Time}, \code{CIF}). These do not depend on the
#'   covariates.
#' @references Fine, J. P. and Gray, R. J. (1999). A proportional hazards model for the subdistribution of a competing risk.
#'   \emph{Journal of the American Statistical Association}, 94(446), 496-509.
#' @examples
#' with(sim_risks, Initialize(cbind(treatment, age), time, cause == 1, cause == 2))
#' FineGray_Model(CovarNames = c("treatment", "age"))$Results
#' @export
FineGray_Model <- function(CovarNames = NULL, Failcode = 1, RiskNames = NULL) {
  d <- .data_now()
  if (!is.numeric(Failcode) || length(Failcode) != 1L || !Failcode %in% 1:2) stop("Failcode must be 1 or 2", call. = FALSE)
  RiskNames <- .risk_names(RiskNames, c("Risk1", "Risk2"))
  X <- d$features
  colnames(X) <- .covariate_names(CovarNames, ncol(X), "beta", "CovarNames")
  if (!all(1:2 %in% d$cause)) stop("the data must have events of both types", call. = FALSE)
  fit <- cmprsk::crr(ftime = d$time, fstatus = d$cause, cov1 = X, failcode = Failcode, cencode = 0)
  ci <- cmprsk::cuminc(ftime = d$time, fstatus = d$cause, cencode = 0)
  tab <- do.call(rbind, lapply(1:2, function(k) data.frame(Risk = RiskNames[k], Time = ci[[k]]$time, CIF = ci[[k]]$est)))
  tab$Risk <- factor(tab$Risk, levels = RiskNames)
  list(Results = summary(fit), Plot = .cif_plot(tab, "CIF") + ggplot2::labs(title = "Cumulative incidence functions", subtitle = "Nonparametric estimates"),
       CIF_Results = tab)
}
