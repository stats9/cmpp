# Object of the fits. A list, not a data frame, so that functions that take a list of models do not mistake it for one; the columns
# of the table are elements of the list, and `[` works on the table.
.new_fit <- function(f, model, d, names, wald, features) {
  se <- sqrt(diag(f$vcov))
  p <- 2 * stats::pnorm(-abs(f$par / se))
  p[!wald] <- NA_real_
  X <- f$X
  colnames(X) <- features
  structure(list(Parameter = names, Estimate = unname(f$par), S.E = unname(se), PValue = unname(p), model = model,
                 coefficients = stats::setNames(f$par, names), vcov = matrix(f$vcov, length(names), dimnames = list(names, names)),
                 loglik = f$value, nobs = length(d$time), events = c(sum(d$cause == 1L), sum(d$cause == 2L)), converged = f$converged,
                 features = features, x = X, time = d$time, cause = d$cause),
            class = "cmpp_fit")
}

.long_names <- c(GOR = "Generalized odds rate model", POM = "Proportional odds model", PHM = "Proportional hazards model",
                 Gompertz = "Gompertz form, without covariates")

# (alpha, tau, rho, beta) of one risk
.risk_par <- function(object, cause) {
  est <- object$Estimate
  k <- length(est) / 2
  a <- est[seq_len(k) + (cause - 1L) * k]
  switch(object$model, GOR = a, POM = c(1, a), PHM = c(0, a), Gompertz = c(0, a[2L], a[1L]))
}

.newdata <- function(object, newdata) {
  if (is.null(newdata)) return(object$x)
  p <- length(object$features)
  if (is.numeric(newdata) && is.null(dim(newdata))) newdata <- if (is.null(names(newdata))) matrix(newdata, ncol = max(p, 1L)) else t(newdata)
  if (!is.data.frame(newdata) && !is.matrix(newdata)) stop("newdata must be a data frame or a matrix with the covariates of the model", call. = FALSE)
  if (!p) return(matrix(0, nrow(newdata), 0L))
  if (is.null(colnames(newdata))) {
    if (ncol(newdata) != p) stop("newdata without column names must have ", p, " column(s), in the order of the covariates of the model", call. = FALSE)
    X <- newdata
  } else {
    absent <- setdiff(object$features, colnames(newdata))
    if (length(absent)) stop("newdata: no column ", paste(absent, collapse = ", "), ". The model knows its covariates by the column names of features in Initialize(), or by FeaturesNames", call. = FALSE)
    X <- newdata[, object$features, drop = FALSE]
  }
  if (is.data.frame(X)) {
    bad <- !vapply(X, function(v) is.numeric(v) || is.logical(v), NA)
    if (any(bad)) stop("newdata: column ", paste(names(X)[bad], collapse = ", "), " must be numeric, coded as in the data of the model", call. = FALSE)
    X <- data.matrix(X)
  }
  if (!is.numeric(X)) stop("newdata must be numeric", call. = FALSE)
  storage.mode(X) <- "double"
  X
}

#' Methods for the fitted models
#'
#' The functions \code{\link{estimate_parameters_PHM}}, \code{\link{estimate_parameters_POM}}, \code{\link{estimate_parameters_GOR}} and
#' \code{\link{estimate_parameters}} return an object of class \code{cmpp_fit}, which answers the usual functions for models.
#'
#' @param object,x a fitted model.
#' @param newdata data frame or matrix with the covariates of the model, found by name: the column names of \code{features} in
#'   \code{\link{Initialize}}, or \code{FeaturesNames}. A matrix without column names has them in the order of the model. \code{NULL}: the data of the fit.
#' @param times times, not negative, at which the risk or the density is computed. Not used with \code{type = "lp"}.
#' @param cause 1 or 2: the event of \code{delta1} or of \code{delta2}.
#' @param type \code{"risk"}: cumulative incidence of the cause; \code{"density"}: its derivative; \code{"lp"}: linear predictor
#'   \eqn{z'\beta} of the cause, larger for a higher risk.
#' @param level confidence level of the Wald intervals.
#' @param RiskNames names of the two risks in the figure.
#' @param digits number of significant digits.
#' @param row.names,optional,... not used.
#' @details
#' \code{logLik} gives the maximised full log-likelihood of both risks. Its degrees of freedom are the number of parameters, with
#' \code{alpha} counted also when it is estimated as 0. \code{AIC} and \code{BIC} work through \code{logLik}; the sample size of \code{BIC} is
#' the number of subjects, \code{nobs(object)}. The four models have the same likelihood for the same data, so that their \code{AIC} and
#' \code{BIC} can be compared with each other; they cannot be compared with those of a Cox or Fine-Gray model, whose likelihood is partial.
#'
#' \code{predict} returns the risk with one row per subject and one column per time, the form that functions for the evaluation of
#' predictions ask for: the Brier score, the AUC and calibration at given times.
#'
#' A row of \code{newdata} with a missing covariate has missing predictions.
#' @return \code{coef}: named vector; \code{vcov}: matrix; \code{confint}: matrix of Wald limits (for \code{tau}, whose range is positive, computed on the
#'   log scale); \code{logLik}: object of class \code{logLik}; \code{nobs}: number of subjects; \code{predict}: matrix, or a vector for
#'   \code{type = "lp"}; \code{as.data.frame}: the table \code{Parameter}, \code{Estimate}, \code{S.E}, \code{PValue}; \code{summary}: a list with the table
#'   of the estimates, for PHM and POM the hazard or odds ratios with limits, the log-likelihood, \code{AIC} and \code{BIC}; \code{plot}: a \code{ggplot}
#'   of both cumulative incidences for the first row of \code{newdata}, by default for the means of the covariates.
#' @examples
#' with(sim_risks, Initialize(cbind(treatment, age), time, cause == 1, cause == 2))
#' ph <- estimate_parameters_PHM()
#' po <- estimate_parameters_POM()
#' logLik(ph)
#' AIC(ph, po, estimate_parameters())
#' BIC(ph, po)
#' summary(ph)
#' confint(ph)
#' predict(ph, data.frame(treatment = 0:1, age = 60), times = c(1, 5, 10))
#' plot(ph, data.frame(treatment = 1, age = 60))
#' @name cmpp_fit
NULL

#' @rdname cmpp_fit
#' @export
print.cmpp_fit <- function(x, digits = max(3L, getOption("digits") - 3L), ...) {
  cat(.long_names[[x$model]], "\n", x$nobs, " subjects, ", x$events[1L], " events of risk 1, ", x$events[2L], " of risk 2\n\n", sep = "")
  print(as.data.frame(x), digits = digits, row.names = FALSE)
  .print_loglik(logLik(x), stats::AIC(x), stats::BIC(x))
  if (!x$converged) cat("The maximisation did not converge: do not use the estimates.\n")
  invisible(x)
}
.print_loglik <- function(l, aic, bic)
  cat(sprintf("\nLog-likelihood %.3f (df = %d), AIC %.3f, BIC %.3f\n", as.numeric(l), as.integer(attr(l, "df")), aic, bic))

#' @rdname cmpp_fit
#' @export
as.data.frame.cmpp_fit <- function(x, row.names = NULL, optional = FALSE, ...)
  data.frame(Parameter = x$Parameter, Estimate = x$Estimate, S.E = x$S.E, PValue = x$PValue)
#' @export
`[.cmpp_fit` <- function(x, ...) as.data.frame(x)[...]

#' @rdname cmpp_fit
#' @export
coef.cmpp_fit <- function(object, ...) object$coefficients
#' @rdname cmpp_fit
#' @export
vcov.cmpp_fit <- function(object, ...) object$vcov
#' @rdname cmpp_fit
#' @export
nobs.cmpp_fit <- function(object, ...) object$nobs
#' @rdname cmpp_fit
#' @export
logLik.cmpp_fit <- function(object, ...) structure(object$loglik, df = length(object$Estimate), nobs = object$nobs, class = "logLik")

#' @rdname cmpp_fit
#' @param parm names or numbers of the parameters; all when missing.
#' @export
confint.cmpp_fit <- function(object, parm, level = 0.95, ...) {
  .check_level(level)
  b <- object$coefficients
  if (missing(parm)) parm <- names(b)
  if (is.numeric(parm)) parm <- names(b)[parm]
  if (!length(parm) || anyNA(parm) || !all(parm %in% names(b))) stop("parm must have names or numbers of parameters of the model", call. = FALSE)
  se <- stats::setNames(object$S.E, names(b))
  a <- c((1 - level) / 2, (1 + level) / 2)
  z <- stats::qnorm(a)
  out <- b + outer(se, z)
  positive <- grepl(if (object$model == "Gompertz") "^beta" else "^Risk[12]:tau$", names(b)) & seq_along(b) %in% .tau_at(object)
  out[positive, ] <- b[positive] * exp(outer(se[positive] / b[positive], z))
  dimnames(out) <- list(names(b), paste(format(100 * a, trim = TRUE, digits = 3), "%"))
  out[parm, , drop = FALSE]
}
.tau_at <- function(object) {
  i <- switch(object$model, GOR = 2L, Gompertz = 2L, 1L)
  c(i, i + length(object$Estimate) / 2)
}
.check_level <- function(level)
  if (!is.numeric(level) || length(level) != 1L || !is.finite(level) || level <= 0 || level >= 1) stop("level must be one number between 0 and 1", call. = FALSE)

#' @rdname cmpp_fit
#' @export
summary.cmpp_fit <- function(object, level = 0.95, ...) {
  .check_level(level)
  ratio <- NULL
  if (object$model %in% c("PHM", "POM") && length(object$features)) {
    i <- !seq_along(object$Estimate) %in% c(.tau_at(object), .tau_at(object) + 1L)
    ratio <- data.frame(Parameter = object$Parameter[i], Ratio = exp(object$Estimate[i]), exp(stats::confint(object, which(i), level)), check.names = FALSE, row.names = NULL)
    names(ratio)[3:4] <- c("Lower", "Upper")
  }
  l <- logLik(object)
  structure(list(model = object$model, coefficients = as.data.frame(object), ratio = ratio, level = level, logLik = l, AIC = stats::AIC(l), BIC = stats::BIC(l),
                 nobs = object$nobs, events = object$events, converged = object$converged), class = "summary.cmpp_fit")
}
#' @export
print.summary.cmpp_fit <- function(x, digits = max(3L, getOption("digits") - 3L), ...) {
  cat(.long_names[[x$model]], "\n", x$nobs, " subjects, ", x$events[1L], " events of risk 1, ", x$events[2L], " of risk 2\n\n", sep = "")
  print(x$coefficients, digits = digits, row.names = FALSE)
  if (!is.null(x$ratio)) {
    cat("\n", if (x$model == "PHM") "Subdistribution hazard ratios" else "Odds ratios of the cumulative incidence", " with ", format(100 * x$level), "% limits\n", sep = "")
    print(x$ratio, digits = digits, row.names = FALSE)
  }
  .print_loglik(x$logLik, x$AIC, x$BIC)
  if (!x$converged) cat("The maximisation did not converge: do not use the estimates.\n")
  invisible(x)
}

#' @rdname cmpp_fit
#' @export
predict.cmpp_fit <- function(object, newdata = NULL, times, cause = 1, type = c("risk", "density", "lp"), ...) {
  type <- match.arg(type)
  if (!is.numeric(cause) || length(cause) != 1L || !cause %in% 1:2) stop("cause must be 1 or 2", call. = FALSE)
  X <- .newdata(object, newdata)
  p <- .risk_par(object, cause)
  eta <- drop(X %*% p[-(1:3)])
  if (type == "lp") return(unname(eta))
  if (missing(times)) stop("times must be given: the times at which the ", type, " is computed", call. = FALSE)
  if (!is.numeric(times) || !length(times) || any(!is.finite(times)) || any(times < 0)) stop("times must be finite numbers that are not negative", call. = FALSE)
  .Call(cmpp_risk, as.double(p[1:3]), as.double(eta), as.double(times), type == "density")
}

#' @rdname cmpp_fit
#' @export
plot.cmpp_fit <- function(x, newdata = NULL, times = NULL, RiskNames = NULL, ...) {
  RiskNames <- .risk_names(RiskNames, c("Risk1", "Risk2"))
  if (is.null(times)) times <- seq(0, max(x$time), length.out = 100L)
  z <- if (is.null(newdata)) matrix(colMeans(x$x), 1L) else .newdata(x, newdata)[1L, , drop = FALSE]
  if (anyNA(z)) stop("newdata: the first row has a missing covariate", call. = FALSE)
  colnames(z) <- x$features
  d <- do.call(rbind, lapply(1:2, function(k) data.frame(Time = times, Risk = RiskNames[k], CIF = drop(stats::predict(x, z, times, k)))))
  d$Risk <- factor(d$Risk, levels = RiskNames)
  .cif_plot(d, "CIF") + ggplot2::labs(title = "Cumulative incidence functions", subtitle = .long_names[[x$model]],
    caption = if (length(x$features)) paste(x$features, "=", vapply(z, format, "", digits = 3), collapse = ", "))
}
