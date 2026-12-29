fit <- function(model, ...) suppressWarnings(switch(model, GOR = estimate_parameters_GOR(...), POM = estimate_parameters_POM(...), PHM = estimate_parameters_PHM(...)))

test_that("the estimates are a maximum, with standard errors from the information", {
  skip_if_not_installed("numDeriv")
  use_sim()
  for (m in c("POM", "PHM")) {
    f <- fit(m)
    ll <- ref_loglik(f$Estimate, m)
    expect_true(f$converged)
    expect_equal(f$loglik, ll, tolerance = 1e-12)
    expect_lt(max(abs(numDeriv::grad(ref_loglik, f$Estimate, model = m) * f$S.E)), 1e-4)
    set.seed(1)
    near <- replicate(200, ref_loglik(f$Estimate + rnorm(8, 0, 0.1) * f$S.E, m))
    expect_true(all(near < ll))
    expect_equal(f$S.E, sqrt(diag(solve(-numDeriv::hessian(ref_loglik, f$Estimate, model = m)))), tolerance = 1e-3)
    expect_equal(f$PValue[3:4], 2 * pnorm(-abs(f$Estimate / f$S.E))[3:4])
    expect_true(all(is.na(f$PValue[c(1, 5)])))
  }
})

test_that("the estimates are near the true values", {
  set.seed(11)
  for (a in 0:1) {
    s <- simulate_risks(20000, a)
    Initialize(s$z, s$time, s$cause == 1, s$cause == 2)
    f <- fit(if (a) "POM" else "PHM")
    expect_lt(max(abs((f$Estimate - s$truth) / f$S.E)), 3.5)
    expect_lt(max(abs(f$Estimate - s$truth)), 0.1)
    g <- fit("GOR")
    expect_lt(max(abs(g$Estimate - append(append(s$truth, a, 3), a, 0)) / g$S.E), 3.5)
    expect_gte(g$loglik, f$loglik - 1e-8)
  }
})

test_that("start values and optimiser do not change the result", {
  use_sim()
  f <- fit("PHM")
  for (s in list(rep(0.001, 8), rep(0.01, 8), c(1, 1, -1, 0, 1, 1, -1, 0))) expect_equal(fit("PHM", s)$Estimate, f$Estimate, tolerance = 1e-6)
  for (m in c("Nelder-Mead", "CG", "L-BFGS-B")) expect_equal(fit("PHM", Method = m)$Estimate, f$Estimate, tolerance = 1e-6)
})

test_that("units of time and of the covariates do not matter", {
  use_sim()
  f <- fit("POM")
  d <- transform(sim_risks, time = time * 365.25, age = age / 1000)
  use_sim(d)
  g <- fit("POM")
  scale <- rep(c(1 / 365.25, 1 / 365.25, 1, 1000), 2)
  expect_equal(g$Estimate, f$Estimate * scale, tolerance = 1e-6)
  expect_equal(g$S.E, f$S.E * scale, tolerance = 1e-5)
})

test_that("the generalized odds rate model reports alpha at its limit", {
  use_sim()
  a <- suppressWarnings(estimate_parameters_GOR())
  at_limit <- a$Estimate[c(1, 6)] == 0
  if (any(at_limit)) expect_warning(estimate_parameters_GOR(), "limit of its range")
  expect_equal(is.na(a$S.E[c(1, 6)]), at_limit)
  expect_true(all(is.finite(a$S.E[-c(1, 6)])))
  expect_gte(a$loglik, max(fit("PHM")$loglik, fit("POM")$loglik) - 1e-8)
})

test_that("the model without covariates agrees with the bootstrap", {
  use_sim()
  r <- CIF_res1()
  expect_equal(r$Estimation, unname(estimate_parameters()$par))
  expect_lt(max(abs(compute_grad(r$Estimation) * r$STD)), 1e-5)
  expect_equal(r$STD, sqrt(diag(solve(compute_hessian(r$Estimation)))), tolerance = 1e-8)
  set.seed(3)
  d <- GetData()
  b <- bootstrap_variance(d$features, d$timee, d$delta1, d$delta2, n_bootstrap = 150)
  expect_equal(unname(sqrt(b$variances)) / r$STD, rep(1, 4), tolerance = 0.25)
  expect_identical(GetData(), d)
})

test_that("effects are close to those of the Fine-Gray model", {
  use_sim()
  f <- fit("PHM")
  for (k in 1:2) {
    g <- FineGray_Model(Failcode = k)$Results$coef[, 1]
    expect_lt(max(abs(f$Estimate[4 * (k - 1) + 3:4] - g) / f$S.E[4 * (k - 1) + 3:4]), 0.5)
  }
})
