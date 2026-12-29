#' Direct parametric models of cumulative incidence functions
#'
#' Models the cumulative incidence functions of two competing risks directly and estimates both together by maximum
#' likelihood (Jeong and Fine, 2006, 2007).
#'
#' @details
#' The cumulative incidence of risk \eqn{k} at time \eqn{t} for covariates \eqn{z} is
#' \deqn{F_k(t; z) = 1 - \{1 + \alpha_k w_k\}^{-1/\alpha_k}, \quad w_k = \tau_k \exp(z'\beta_k) \{\exp(\rho_k t) - 1\}/\rho_k.}{F_k(t; z) = 1 - (1 + alpha_k w_k)^(-1/alpha_k),  w_k = tau_k exp(z'beta_k) (exp(rho_k t) - 1)/rho_k.}
#' \describe{
#'   \item{GOR}{generalized odds rate model, \eqn{\alpha_k \ge 0}{alpha_k >= 0} estimated;}
#'   \item{POM}{proportional odds model, \eqn{\alpha_k = 1}{alpha_k = 1}: \eqn{\exp(\beta)}{exp(beta)} is an odds ratio of the cumulative incidence;}
#'   \item{PHM}{proportional hazards model, the limit \eqn{\alpha_k \to 0}{alpha_k -> 0}, \eqn{F = 1 - \exp(-w)}{F = 1 - exp(-w)}:
#'     \eqn{\exp(\beta)}{exp(beta)} is a subdistribution hazard ratio.}
#' }
#' With \eqn{\rho_k < 0}{rho_k < 0} the cumulative incidence stays below 1 at all times, as it must when another risk competes.
#'
#' The steps of an analysis are \code{\link{Initialize}} with the data, then \code{\link{estimate_parameters_PHM}},
#' \code{\link{estimate_parameters_POM}} or \code{\link{estimate_parameters_GOR}} for a regression, \code{\link{Cmpp_CIF}} for the
#' cumulative incidences of given covariate values, \code{\link{CIF_res1}} and \code{\link{CIF_Figs}} for the model without
#' covariates, and \code{\link{FineGray_Model}} for a semiparametric comparison.
#'
#' Results of the regression functions of versions 0.0.1 to 0.0.3 were wrong and must be computed again; see
#' \code{news(package = "cmpp")}.
#'
#' @references
#' Jeong, J.-H. and Fine, J. (2006). Direct parametric inference for the cumulative incidence function.
#' \emph{Applied Statistics}, 55(2), 187-200. \doi{10.1111/j.1467-9876.2006.00532.x}
#'
#' Jeong, J.-H. and Fine, J. P. (2007). Parametric regression on cumulative incidence function.
#' \emph{Biostatistics}, 8(2), 184-196. \doi{10.1093/biostatistics/kxj040}
#' @useDynLib cmpp, .registration = TRUE
#' @importFrom ggplot2 .data
#' @importFrom stats coef confint logLik nobs predict vcov
#' @keywords package
"_PACKAGE"

#' Simulated competing risks data
#'
#' Data of 400 simulated subjects, for the examples. They describe no real persons. Both cumulative incidences follow the
#' proportional hazards model of \code{\link{estimate_parameters_PHM}}.
#'
#' @format A data frame with 400 rows and 4 columns:
#' \describe{
#'   \item{treatment}{0 = control, 1 = treated. True coefficients: -0.6 for cause 1 and 0.2 for cause 2.}
#'   \item{age}{age in years. True coefficients per year: 0.03 and 0.02.}
#'   \item{time}{time to the event or to censoring.}
#'   \item{cause}{0 = censored, 1 = event of interest, 2 = competing event.}
#' }
#' @source Simulated; the program is \file{data-raw/sim_risks.R} in the source repository.
#' @examples
#' table(sim_risks$treatment, sim_risks$cause)
#' @keywords datasets
"sim_risks"
