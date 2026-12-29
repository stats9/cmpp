#' Gompertz form of a cumulative incidence function
#'
#' Distribution function \eqn{F(x) = 1 - \exp[\beta\{1 - \exp(\alpha x)\}/\alpha]}{F(x) = 1 - exp[beta (1 - exp(alpha x))/alpha]} and
#' its derivative (Jeong and Fine, 2006).
#'
#' @param x numeric vector of times, not negative.
#' @param alpha shape, any number. With a negative value the distribution is improper: \eqn{F} stays below
#'   \eqn{1 - \exp(\beta/\alpha)}{1 - exp(beta/alpha)}. At 0 it is the exponential distribution.
#' @param beta positive number, the value of the density at time 0.
#' @return A numeric vector as long as \code{x}.
#' @references Jeong, J.-H. and Fine, J. (2006). Direct parametric inference for the cumulative incidence function.
#'   \emph{Applied Statistics}, 55(2), 187-200.
#' @examples
#' cdf_gomp(c(1, 5, 100), alpha = -0.5, beta = 0.2)
#' pdf_gomp(c(1, 5, 100), alpha = -0.5, beta = 0.2)
#' @export
cdf_gomp <- function(x, alpha, beta) .gompertz(x, alpha, beta, 1L)
#' @rdname cdf_gomp
#' @export
pdf_gomp <- function(x, alpha, beta) .gompertz(x, alpha, beta, 2L)

.gompertz <- function(x, alpha, beta, column) {
  one <- function(a) is.numeric(a) && length(a) == 1L && is.finite(a)
  if (!one(alpha)) stop("alpha must be one finite number", call. = FALSE)
  if (!one(beta) || beta <= 0) stop("beta must be one positive number", call. = FALSE)
  .curve(c(0, beta, alpha, 0), x)[, column]
}

#' Log-likelihood of the model without covariates
#'
#' Negative log-likelihood of the two Gompertz cumulative incidence functions for the data of \code{\link{Initialize}}, its gradient and
#' its Hessian. The covariates are not used.
#'
#' @param param numeric vector \code{(alpha1, beta1, alpha2, beta2)}, see \code{\link{cdf_gomp}}.
#' @return \code{LogLike1}: the negative log-likelihood, \code{Inf} where the model is impossible for the data (a \code{beta} that is not
#'   positive, or two cumulative incidences that add up to 1 or more for a censored subject). \code{compute_grad}: vector of its 4 first
#'   derivatives. \code{compute_hessian}: matrix of its second derivatives, at the maximum the observed information. The derivatives are
#'   exact, and \code{NA} where the value is \code{Inf}.
#' @examples
#' with(sim_risks, Initialize(cbind(treatment, age), time, cause == 1, cause == 2))
#' p <- c(-0.2, 0.1, -0.2, 0.1)
#' LogLike1(p)
#' compute_grad(p)
#' compute_hessian(p)
#' @export
LogLike1 <- function(param) -.loglik1(param)$value
#' @rdname LogLike1
#' @export
compute_grad <- function(param) -.gompertz_swap(.loglik1(param)$gradient)
#' @rdname LogLike1
#' @export
compute_hessian <- function(param) -.loglik1(param)$hessian[c(2L, 1L, 4L, 3L), c(2L, 1L, 4L, 3L)]

.loglik1 <- function(param) {
  d <- .data_now()
  if (!is.numeric(param) || length(param) != 4L) stop("param must have 4 values: alpha1, beta1, alpha2, beta2", call. = FALSE)
  .loglik(.gompertz_swap(param), d, "PHM", X = matrix(0, length(d$time), 0L))
}

#' Fit of the model without covariates
#'
#' \code{estimate_parameters} estimates the two Gompertz cumulative incidence functions together by maximum likelihood (Jeong and Fine,
#' 2006). \code{CIF_res1} gives the same estimates with standard errors as a table.
#'
#' @param initial_params start values \code{(alpha1, beta1, alpha2, beta2)}, or \code{NULL} for start values computed from the data. The
#'   maximisation is also started from the values of the data when others are given.
#' @param optimMethod,Method method of \code{\link[stats]{optim}} for the first part of the maximisation: \code{"BFGS"},
#'   \code{"Nelder-Mead"}, \code{"CG"}, \code{"L-BFGS-B"} or \code{"SANN"}. Newton steps with the exact second derivatives follow in every case.
#' @return \code{estimate_parameters}: an object of class \code{\link{cmpp_fit}}, for which \code{summary}, \code{logLik}, \code{AIC}, \code{BIC},
#'   \code{vcov}, \code{predict} and others work. As in the result of \code{optim} it has the elements \code{par}, \code{value} (negative log-likelihood),
#'   \code{counts} and \code{convergence} (0 = converged).
#'   \code{CIF_res1}: a data frame with columns \code{Params}, \code{Estimation} and \code{STD} (standard error).
#' @seealso \code{\link{CIF_Figs}} for the curves with confidence limits.
#' @references Jeong, J.-H. and Fine, J. (2006). Direct parametric inference for the cumulative incidence function.
#'   \emph{Applied Statistics}, 55(2), 187-200.
#' @examples
#' with(sim_risks, Initialize(cbind(treatment, age), time, cause == 1, cause == 2))
#' estimate_parameters()$par
#' CIF_res1()
#' @export
estimate_parameters <- function(initial_params = NULL, optimMethod = "BFGS") {
  d <- .data_now()
  f <- .fit_gompertz(d, initial_params, optimMethod)
  o <- c(2L, 1L, 4L, 3L)
  f$par <- f$par[o]
  f$vcov <- f$vcov[o, o]
  out <- .new_fit(f, "Gompertz", d, c("alpha1", "beta1", "alpha2", "beta2"), c(TRUE, FALSE, TRUE, FALSE), character(0))
  out[c("par", "value", "counts", "convergence")] <- list(out$coefficients, -f$value, f$counts, if (f$converged) 0L else 1L)
  out
}
#' @rdname estimate_parameters
#' @export
CIF_res1 <- function(initial_params = NULL, Method = "BFGS") {
  f <- estimate_parameters(initial_params, Method)
  data.frame(Params = names(f$par), Estimation = unname(f$par), STD = f$S.E)
}

#' Figure of the cumulative incidences without covariates
#'
#' Fits the model of \code{\link{estimate_parameters}} and draws both cumulative incidence functions with pointwise confidence limits.
#'
#' @param initial_params,Method as in \code{\link{estimate_parameters}}.
#' @param TimeFailure times at which the curves are computed. \code{NULL}: 100 times from 0 to the largest time in the data.
#' @param OrderType order of the two default names \code{"Event"} and \code{"CompetingRisk"}: \code{c(1, 2)} gives the first name to the
#'   event of \code{delta1}, \code{c(2, 1)} to that of \code{delta2}. Not used when \code{RiskNames} is given.
#' @param RiskNames names of the events of \code{delta1} and \code{delta2}, in this order.
#' @param level confidence level.
#' @details The limits come from the delta method on the scale \eqn{\log\{-\log(1 - F)\}}{log(-log(1 - F))}, so that they lie between
#'   0 and 1.
#' @return A \code{ggplot} object. Its \code{data} has the columns \code{Time}, \code{Risk}, \code{CIF}, \code{Lower} and \code{Upper}.
#' @examples
#' with(sim_risks, Initialize(cbind(treatment, age), time, cause == 1, cause == 2))
#' CIF_Figs(RiskNames = c("Relapse", "Death"))
#' @export
CIF_Figs <- function(initial_params = NULL, TimeFailure = NULL, OrderType = c(1, 2), RiskNames = NULL, Method = "BFGS", level = 0.95) {
  d <- .data_now()
  .check_level(level)
  if (!is.numeric(OrderType) || length(OrderType) != 2L || !setequal(OrderType, 1:2)) stop("OrderType must be c(1, 2) or c(2, 1)", call. = FALSE)
  RiskNames <- .risk_names(RiskNames, c("Event", "CompetingRisk")[OrderType])
  if (is.null(TimeFailure)) TimeFailure <- seq(0, max(d$time), length.out = 100L)
  if (!is.numeric(TimeFailure) || !length(TimeFailure) || any(!is.finite(TimeFailure)) || any(TimeFailure < 0)) stop("TimeFailure must have finite times that are not negative", call. = FALSE)
  t <- sort(unique(TimeFailure))
  f <- .fit_gompertz(d, initial_params, Method)
  z <- stats::qnorm(1 - (1 - level) / 2)
  dat <- do.call(rbind, lapply(1:2, function(k) {
    i <- 2L * (k - 1L) + 1:2
    v <- .curve(c(0, f$par[i], 0), t)
    G <- v[, 5:6, drop = FALSE] / v[, 3L]                    # derivatives of log(lambda), lambda = -log(1 - F)
    half <- z * sqrt(rowSums((G %*% f$vcov[i, i]) * G))
    lo <- -expm1(-v[, 3L] * exp(-half))
    up <- -expm1(-v[, 3L] * exp(half))
    if (!anyNA(f$vcov)) lo[t == 0] <- up[t == 0] <- 0
    data.frame(Time = t, Risk = RiskNames[k], CIF = v[, 1L], Lower = lo, Upper = up)
  }))
  dat$Risk <- factor(dat$Risk, levels = RiskNames)
  p <- .cif_plot(dat, "CIF")
  if (!anyNA(dat$Lower)) p <- p + ggplot2::geom_ribbon(ggplot2::aes(ymin = .data$Lower, ymax = .data$Upper, fill = .data$Risk), alpha = 0.2, colour = NA) +
    ggplot2::scale_fill_manual(values = .colours)
  p + ggplot2::labs(title = "Cumulative incidence functions", subtitle = "Gompertz form, without covariates", fill = "Risk",
                    caption = if (anyNA(dat$Lower)) NULL else sprintf("Shaded: pointwise %s%% confidence limits", format(100 * level)))
}

.colours <- c("#0072B2", "#D55E00")

.risk_names <- function(RiskNames, default) {
  if (is.null(RiskNames)) return(default)
  if (!(is.character(RiskNames) || is.factor(RiskNames)) || length(RiskNames) != 2L || anyNA(RiskNames) || RiskNames[1L] == RiskNames[2L])
    stop("RiskNames must be two different names", call. = FALSE)
  as.character(RiskNames)
}

.cif_plot <- function(dat, y) {
  ggplot2::ggplot(dat, ggplot2::aes(x = .data$Time, y = .data[[y]], colour = .data$Risk, linetype = .data$Risk)) +
    ggplot2::geom_line(linewidth = 0.9) + ggplot2::scale_colour_manual(values = .colours) +
    ggplot2::coord_cartesian(ylim = c(0, 1)) + ggplot2::theme_bw() +
    ggplot2::labs(x = "Time", y = "Cumulative incidence", colour = "Risk", linetype = "Risk")
}

#' Bootstrap variances of the model without covariates
#'
#' Draws subjects with replacement, fits the model of \code{\link{estimate_parameters}} to each sample and computes the variances of the
#' estimates.
#'
#' @param features,x,delta1,delta2 the data, as in \code{\link{Initialize}}. The data set by \code{Initialize} are neither used nor changed.
#' @param initial_params,optimMethod as in \code{\link{estimate_parameters}}.
#' @param n_bootstrap number of samples, at least 2.
#' @details The samples come from the random number generator of R: call \code{set.seed} before, for results that can be repeated.
#' @return A list with \code{variances}, the 4 variances, and \code{bootstrap_estimates}, a matrix with one row per sample. A sample whose
#'   fit failed or did not converge has a row of \code{NA} and is left out of the variances, with a warning that gives their number.
#' @examples
#' set.seed(1)
#' with(sim_risks, bootstrap_variance(cbind(treatment, age), time, cause == 1, cause == 2,
#'                                    n_bootstrap = 20))$variances
#' @export
bootstrap_variance <- function(features, x, delta1, delta2, initial_params = NULL, n_bootstrap = 200, optimMethod = "BFGS") {
  d <- .make_data(features, x, delta1, delta2)
  if (!is.numeric(n_bootstrap) || length(n_bootstrap) != 1L || !is.finite(n_bootstrap) || n_bootstrap < 2 || n_bootstrap != round(n_bootstrap))
    stop("n_bootstrap must be a whole number, at least 2", call. = FALSE)
  first <- .fit_gompertz(d, initial_params, optimMethod)
  o <- c(2L, 1L, 4L, 3L)
  B <- matrix(NA_real_, n_bootstrap, 4L, dimnames = list(NULL, c("alpha1", "beta1", "alpha2", "beta2")))
  for (b in seq_len(n_bootstrap)) {
    i <- sample.int(length(d$time), replace = TRUE)
    s <- list(time = d$time[i], cause = d$cause[i])
    f <- tryCatch(.fit_gompertz(s, first$par[o], optimMethod, warn = FALSE), error = function(e) NULL)
    if (!is.null(f) && f$converged) B[b, ] <- f$par[o]
  }
  failed <- sum(is.na(B[, 1L]))
  if (failed) warning("the fit failed in ", failed, " of ", n_bootstrap, " bootstrap samples; they are left out of the variances", call. = FALSE)
  list(variances = apply(B, 2L, stats::var, na.rm = TRUE), bootstrap_estimates = B)
}
