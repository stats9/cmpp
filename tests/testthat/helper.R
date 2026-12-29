# The model written a second time in plain R, for comparison with the C++ code
ref_F <- function(t, eta, a, tau, rho) {
  w <- tau * exp(eta) * (if (rho == 0) t else (exp(rho * t) - 1) / rho)
  if (a == 0) 1 - exp(-w) else 1 - (1 + a * w)^(-1 / a)
}
ref_f <- function(t, eta, a, tau, rho) {
  w <- tau * exp(eta) * (if (rho == 0) t else (exp(rho * t) - 1) / rho)
  tau * exp(eta + rho * t) * (if (a == 0) exp(-w) else (1 + a * w)^(-1 / a - 1))
}
ref_loglik <- function(theta, model, d = sim_risks, X = with(d, cbind(treatment, age))) {
  P <- matrix(theta, ncol = 2)
  a <- switch(model, GOR = P[1, ], POM = c(1, 1), PHM = c(0, 0))
  if (model == "GOR") P <- P[-1, ]
  eta <- X %*% P[-(1:2), , drop = FALSE]
  one <- function(f, k) f(d$time, eta[, k], a[k], P[1, k], P[2, k])
  sum(ifelse(d$cause == 1, log(one(ref_f, 1)), ifelse(d$cause == 2, log(one(ref_f, 2)), log(1 - one(ref_F, 1) - one(ref_F, 2)))))
}
use_sim <- function(d = sim_risks) with(d, Initialize(cbind(treatment, age), time, cause == 1, cause == 2))

# n subjects of the proportional hazards (a = 0) or proportional odds (a = 1) model
simulate_risks <- function(n, a) {
  b <- cbind(c(0.12, -0.25, -0.6), c(0.06, -0.2, 0.3))
  z <- rbinom(n, 1, 0.5)
  end <- sapply(1:2, function(k) { w <- -b[1, k] * exp(z * b[3, k]) / b[2, k]; if (a) w / (1 + w) else 1 - exp(-w) })
  u <- runif(n)
  type <- ifelse(u < end[, 1], 1, ifelse(u < rowSums(end), 2, 0))
  t <- rep(Inf, n)
  for (k in 1:2) {
    i <- type == k
    F <- if (k == 1) u[i] else u[i] - end[i, 1]
    w <- if (a) F / (1 - F) else -log(1 - F)
    t[i] <- log(1 + b[2, k] * w / (b[1, k] * exp(z[i] * b[3, k]))) / b[2, k]
  }
  C <- runif(n, 2, 12)
  list(z = z, time = pmin(t, C), cause = ifelse(t <= C, type, 0), truth = c(b))
}
