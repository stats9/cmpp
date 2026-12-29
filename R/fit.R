# Data of the current analysis: set by Initialize(), removed by Cleanup(). No state is kept in C++.
.state <- new.env(parent = emptyenv())

.data_now <- function() {
  if (is.null(.state$data)) stop("no data: call Initialize(features, x, delta1, delta2) first", call. = FALSE)
  .state$data
}

# The data in the form of the C++ routines; every argument is checked here
.make_data <- function(features, x, delta1, delta2) {
  if (is.data.frame(features)) features <- data.matrix(features)
  if (!is.numeric(features) || !length(features)) stop("features must be a numeric matrix with one row per subject", call. = FALSE)
  features <- as.matrix(features)
  storage.mode(features) <- "double"
  n <- nrow(features)
  if (!is.numeric(x) || length(x) != n) stop("x must be a numeric vector with one time per row of features (", n, ")", call. = FALSE)
  if (anyNA(x) || any(!is.finite(x)) || any(x < 0)) stop("x: the times must be finite numbers that are not negative", call. = FALSE)
  if (all(x == 0)) stop("x: all times are 0", call. = FALSE)
  if (any(!is.finite(features))) stop("features must not contain missing or infinite values", call. = FALSE)
  check <- function(d, name) {
    if (!(is.numeric(d) || is.logical(d)) || length(d) != n || anyNA(d) || !all(d %in% c(0, 1)))
      stop(name, " must have one value 0 or 1 per row of features", call. = FALSE)
    as.integer(d)
  }
  delta1 <- check(delta1, "delta1")
  delta2 <- check(delta2, "delta2")
  if (any(delta1 + delta2 > 1L)) stop("delta1 and delta2 are both 1 for ", sum(delta1 + delta2 > 1L), " subject(s): a subject has at most one event", call. = FALSE)
  list(features = features, time = as.double(x), delta1 = delta1, delta2 = delta2, cause = delta1 + 2L * delta2)
}

.models <- c(GOR = 0L, POM = 1L, PHM = 2L)

.loglik <- function(theta, d, model, X = d$features, second = TRUE) {
  if (!is.numeric(theta) || anyNA(theta)) stop("the parameters must be numbers without missing values", call. = FALSE)
  r <- .Call(cmpp_loglik, as.double(theta), d$time, d$cause, X, .models[[model]], second)
  names(r) <- c("value", "gradient", "hessian", "over")
  r
}

# Working scale of the maximisation: time divided by its mean, covariates centred and divided by their standard deviation, tau on
# the log scale. Linear in (log tau, rho, beta), so that the maximum is the same.
.scale_of <- function(d, X) {
  s <- if (ncol(X)) apply(X, 2L, stats::sd) else numeric(0)
  list(time = mean(d$time), mean = colMeans(X), sd = s)
}

# For each cause: u = (alpha or log alpha,) log(tau) + log(mean time) + sum(beta mean), rho mean time, beta sd
.to_natural <- function(u, sc, gor, log_alpha) {
  q <- if (gor) 3L else 2L
  per <- q + length(sc$mean)
  P <- 2L * per
  theta <- numeric(P)
  J <- matrix(0, P, P)
  curved <- vector("list", 2L)
  for (k in 1:2) {
    o <- (k - 1L) * per
    if (gor) {
      theta[o + 1L] <- if (log_alpha) exp(u[o + 1L]) else u[o + 1L]
      J[o + 1L, o + 1L] <- if (log_alpha) theta[o + 1L] else 1
    }
    b <- o + q + seq_along(sc$mean)
    theta[b] <- u[b] / sc$sd
    J[cbind(b, b)] <- 1 / sc$sd
    tau <- o + q - 1L
    theta[tau] <- exp(u[tau] - log(sc$time) - sum(theta[b] * sc$mean))
    J[tau, tau] <- theta[tau]
    J[tau, b] <- -theta[tau] * sc$mean / sc$sd
    theta[tau + 1L] <- u[tau + 1L] / sc$time
    J[tau + 1L, tau + 1L] <- 1 / sc$time
    curved[[k]] <- list(tau = tau, row = J[tau, ] / theta[tau])
  }
  list(theta = theta, J = J, curved = curved)
}

.to_working <- function(theta, sc, gor, log_alpha) {
  q <- if (gor) 3L else 2L
  per <- q + length(sc$mean)
  u <- theta
  for (k in 1:2) {
    o <- (k - 1L) * per
    if (gor && log_alpha) u[o + 1L] <- log(theta[o + 1L])
    b <- o + q + seq_along(sc$mean)
    u[b] <- theta[b] * sc$sd
    u[o + q - 1L] <- log(theta[o + q - 1L]) + log(sc$time) + sum(theta[b] * sc$mean)
    u[o + q] <- theta[o + q] * sc$time
  }
  u
}

# Start values from the data: each curve reaches 95 % of the observed proportion of its events at the largest time, no effect of covariates
.start_values <- function(d, sc, model) {
  gor <- model == "GOR"
  rho <- -0.5
  end <- expm1(rho * max(d$time) / sc$time) / rho
  unlist(lapply(1:2, function(k) {
    F <- 0.95 * mean(d$cause == k)
    a <- c(GOR = 0.5, POM = 1, PHM = 0)[[model]]
    w <- if (a == 0) -log1p(-F) else ((1 - F)^(-a) - 1) / a
    c(if (gor) log(a), log(w / end), rho, numeric(length(sc$mean)))
  }))
}

# Maximum likelihood: optim() with the exact gradient from the start values of the user and from those of the data, then Newton steps with the
# exact Hessian. alpha >= 0; at the limit 0 it is held there when the likelihood increases towards negative values.
.fit <- function(d, model, initial_params = NULL, Method = "BFGS", X = d$features, warn = TRUE) {
  gor <- model == "GOR"
  p <- ncol(X)
  per <- (if (gor) 3L else 2L) + p
  P <- 2L * per
  if (!is.null(initial_params) && (!is.numeric(initial_params) || length(initial_params) != P || any(!is.finite(initial_params))))
    stop("initial_params must have ", P, " finite numbers, or be NULL for start values computed from the data", call. = FALSE)
  if (!is.character(Method) || length(Method) != 1L || !Method %in% c("BFGS", "Nelder-Mead", "CG", "L-BFGS-B", "SANN"))
    stop("the optimization method must be one of \"BFGS\", \"Nelder-Mead\", \"CG\", \"L-BFGS-B\", \"SANN\"", call. = FALSE)
  events <- c(sum(d$cause == 1L), sum(d$cause == 2L))
  if (any(events == 0L)) stop("there is no event of type ", paste(which(events == 0L), collapse = " and "), ": the model has two causes with events", call. = FALSE)
  if (p) {
    q <- qr(cbind(1, scale(X, scale = FALSE)), tol = 1e-9)
    if (q$rank < p + 1L) {
      bad <- setdiff(q$pivot[seq(q$rank + 1L, p + 1L)] - 1L, 0L)
      stop("features: column(s) ", paste(if (is.null(colnames(X))) bad else colnames(X)[bad], collapse = ", "),
           " are constant or a linear combination of the others; remove them", call. = FALSE)
    }
  }
  sc <- .scale_of(d, X)
  at <- function(u, log_alpha, second = TRUE) {
    m <- .to_natural(u, sc, gor, log_alpha)
    if (any(!is.finite(m$theta))) return(list(value = -Inf))
    e <- .loglik(m$theta, d, model, X, second)
    if (!is.finite(e$value)) return(list(value = -Inf))
    if (!second) return(list(value = e$value, gradient = drop(crossprod(m$J, e$gradient))))
    H <- crossprod(m$J, e$hessian %*% m$J)
    for (cv in m$curved) H <- H + e$gradient[cv$tau] * m$theta[cv$tau] * tcrossprod(cv$row)
    list(value = e$value, gradient = drop(crossprod(m$J, e$gradient)), hessian = (H + t(H)) / 2, map = m, natural = e)
  }
  starts <- list(.start_values(d, sc, model))
  if (!is.null(initial_params)) {
    tau <- c(0L, per) + (if (gor) 2L else 1L)
    fine <- all(initial_params[tau] > 0) && (!gor || all(initial_params[c(1L, per + 1L)] > 0))
    if (fine) starts <- c(list(.to_working(initial_params, sc, gor, TRUE)), starts)
  }
  last <- list()                                     # optim() asks for the value and the gradient at the same point one after the other
  quick <- function(u) {
    if (!identical(u, last$u)) last <<- list(u = u, at = at(u, TRUE, FALSE))
    last$at
  }
  best <- NULL
  for (u in starts) {
    if (!is.finite(quick(u)$value)) next
    o <- tryCatch(suppressWarnings(stats::optim(u, function(u) { v <- -quick(u)$value; if (is.finite(v)) v else 1e300 },
      function(u) { g <- quick(u)$gradient; if (is.null(g)) numeric(P) else -g }, method = Method, control = list(maxit = if (Method == "SANN") 5000L else 1000L))),
      error = function(e) NULL)
    if (!is.null(o) && (is.null(best) || o$value < best$value)) best <- o
  }
  if (is.null(best)) stop("the maximisation could not start: check the data, for example times of very different size", call. = FALSE)
  u <- best$par
  a_at <- if (gor) c(1L, per + 1L) else integer(0)
  u[a_at] <- exp(u[a_at])
  u[a_at][u[a_at] < 1e-3] <- 0
  e <- at(u, FALSE)
  steps <- 0L
  converged <- FALSE
  repeat {
    held <- a_at[u[a_at] <= 0 & e$gradient[a_at] <= 0]
    free <- setdiff(seq_len(P), held)
    ev <- eigen(-e$hessian[free, free, drop = FALSE], symmetric = TRUE)
    size <- pmax(abs(ev$values), 1e-8 * max(abs(ev$values)))
    step <- drop(ev$vectors %*% (crossprod(ev$vectors, e$gradient[free]) / size))
    if (sum(step * e$gradient[free]) < 1e-12) { converged <- TRUE; break }
    if (steps >= 200L) break
    steps <- steps + 1L
    len <- 1
    repeat {
      v <- u
      v[free] <- v[free] + len * step
      v[a_at] <- pmax(v[a_at], 0)
      new <- at(v, FALSE)
      if (new$value > e$value || len < 1e-10) break
      len <- len / 2
    }
    if (!(new$value > e$value)) { converged <- sum(step * e$gradient[free]) < 1e-6; break }
    u <- v
    e <- new
  }
  definite <- min(ev$values) > 1e-9 * max(ev$values)
  V <- matrix(NA_real_, P, P)
  if (definite) {
    V[] <- 0
    V[free, free] <- ev$vectors %*% (t(ev$vectors) / ev$values)
    V <- e$map$J %*% V %*% t(e$map$J)
    V[held, ] <- V[, held] <- NA_real_
  }
  over <- e$natural$over
  if (warn) {
    if (!converged) warning("the maximisation of the ", model, " model did not converge: do not use the estimates. Possible reasons are few events, a covariate group without events, or events at time 0", call. = FALSE)
    else if (!definite) warning("the information matrix of the ", model, " model is singular: the data do not determine all parameters, and no standard errors are given", call. = FALSE)
    if (converged && length(held)) warning("alpha of risk ", paste(match(held, a_at), collapse = " and "), " is estimated as 0, the limit of its range: the proportional hazards form fits best there, ",
                              "and alpha has no standard error", call. = FALSE)
    if (over > 0L) warning("the two fitted cumulative incidences add up to more than 1 at the time of ", over, " subject(s). This happens when few subjects are censored late in ",
                           "follow-up; the absolute risks are then not reliable", call. = FALSE)
  }
  list(par = e$map$theta, value = e$value, vcov = V, converged = converged, definite = definite, held = held, over = over,
       counts = best$counts, newton = steps, per = per, X = X)
}

.fit_gompertz <- function(d, initial_params = NULL, Method = "BFGS", warn = TRUE)
  .fit(d, "PHM", if (is.null(initial_params)) NULL else .gompertz_swap(initial_params), Method, X = matrix(0, length(d$time), 0L), warn = warn)

# (alpha, beta) of the Gompertz form of Jeong and Fine (2006) are (rho, tau) of the regression models
.gompertz_swap <- function(v) if (is.numeric(v) && length(v) == 4L) v[c(2L, 1L, 4L, 3L)] else v

.curve <- function(par, t) {
  if (!is.numeric(t) || anyNA(t) || any(t < 0)) stop("times must be numbers that are not negative", call. = FALSE)
  if (!length(t)) stop("no time is given", call. = FALSE)
  .Call(cmpp_curve, as.double(par), as.double(t))
}
# F and f of the three models for one covariate vector
.model_curve <- function(Params, Z, x, model, column) {
  q <- if (model == "GOR") 3L else 2L
  if (!is.numeric(Params) || !is.numeric(Z) || anyNA(Params) || anyNA(Z)) stop("Params and Z must be numbers without missing values", call. = FALSE)
  if (length(Params) != q + length(Z)) stop("Params must have ", q, " + length(Z) = ", q + length(Z), " values, not ", length(Params), call. = FALSE)
  if (model == "GOR" && Params[1L] < 0) stop("alpha must not be negative", call. = FALSE)
  if (Params[q - 1L] <= 0) stop("tau must be positive", call. = FALSE)
  a <- c(GOR = Params[[1L]], POM = 1, PHM = 0)[[model]]
  .curve(c(a, Params[q - 1L], Params[q], sum(Z * Params[-seq_len(q)])), x)[, column]
}
