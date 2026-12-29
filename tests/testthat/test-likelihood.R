theta <- list(GOR = c(0.4, 0.05, -0.2, -0.5, 0.01, 0.8, 0.03, -0.1, 0.2, 0.01), POM = c(0.05, -0.2, -0.5, 0.01, 0.03, -0.1, 0.2, 0.01))
theta$PHM <- theta$POM

test_that("the log-likelihoods equal an independent calculation", {
  use_sim()
  expect_equal(log_f_rcpp(theta$GOR), ref_loglik(theta$GOR, "GOR"), tolerance = 1e-12)
  expect_equal(log_f_rcpp2(theta$POM), ref_loglik(theta$POM, "POM"), tolerance = 1e-12)
  expect_equal(log_f_rcpp3(theta$PHM), ref_loglik(theta$PHM, "PHM"), tolerance = 1e-12)
  p <- c(-0.2, 0.1, -0.1, 0.05)
  expect_equal(LogLike1(p), -ref_loglik(c(0.1, -0.2, 0.05, -0.1), "PHM", X = matrix(0, nrow(sim_risks), 0)), tolerance = 1e-12)
})

test_that("gradients and Hessians equal numerical derivatives", {
  skip_if_not_installed("numDeriv")
  use_sim()
  expect_equal(compute_log_f_gradient_rcpp(theta$GOR), numDeriv::grad(ref_loglik, theta$GOR, model = "GOR"), tolerance = 1e-6)
  expect_equal(compute_log_f_gradient_rcpp2(theta$POM), numDeriv::grad(ref_loglik, theta$POM, model = "POM"), tolerance = 1e-6)
  expect_equal(compute_log_f_gradient_rcpp3(theta$PHM), numDeriv::grad(ref_loglik, theta$PHM, model = "PHM"), tolerance = 1e-6)
  expect_equal(compute_log_f_hessian_rcpp(theta$GOR), numDeriv::hessian(ref_loglik, theta$GOR, model = "GOR"), tolerance = 1e-5)
  p <- c(-0.2, 0.1, -0.1, 0.05)
  expect_equal(compute_grad(p), numDeriv::grad(LogLike1, p), tolerance = 1e-6)
  expect_equal(compute_hessian(p), numDeriv::hessian(LogLike1, p), tolerance = 1e-6)
})

test_that("the curves are right, also near alpha = 0, rho = 0 and time 0", {
  t <- c(0, 0.01, 1, 7, 50)
  for (a in c(0, 1e-9, 1e-3, 0.4, 1, 3)) for (rho in c(-0.5, 0, 1e-10, 0.05)) {
    b <- if (a == 1e-9) 0 else a
    r <- if (rho == 1e-10) 0 else rho
    expect_equal(F_cdf_rcpp(c(a, 0.1, rho, 0.7), 1, t), ref_F(t, 0.7, b, 0.1, r), tolerance = 1e-7)
    expect_equal(f_pdf_rcpp(c(a, 0.1, rho, 0.7), 1, t), ref_f(t, 0.7, b, 0.1, r), tolerance = 1e-7)
  }
  expect_equal(F_cdf_rcpp2(c(0.1, -0.2, 0.7), 1, t), ref_F(t, 0.7, 1, 0.1, -0.2), tolerance = 1e-12)
  expect_equal(f_pdf_rcpp2(c(0.1, -0.2, 0.7), 1, t), ref_f(t, 0.7, 1, 0.1, -0.2), tolerance = 1e-12)
  expect_equal(F_cdf_rcpp3(c(0.1, -0.2, 0.7), 1, t), ref_F(t, 0.7, 0, 0.1, -0.2), tolerance = 1e-12)
  expect_equal(f_pdf_rcpp3(c(0.1, -0.2, 0.7), 1, t), ref_f(t, 0.7, 0, 0.1, -0.2), tolerance = 1e-12)
  expect_equal(cdf_gomp(t, -0.2, 0.1), ref_F(t, 0, 0, 0.1, -0.2), tolerance = 1e-12)
  expect_equal(integrate(pdf_gomp, 0, 5, alpha = 0.1, beta = 0.2)$value, cdf_gomp(5, 0.1, 0.2), tolerance = 1e-8)
})

test_that("impossible parameters give an infinite value, not a number", {
  use_sim()
  expect_equal(log_f_rcpp3(c(-0.1, -0.2, 0, 0, 0.05, -0.2, 0, 0)), -Inf)
  expect_equal(log_f_rcpp3(c(5, 0, 0, 0, 5, 0, 0, 0)), -Inf)
  expect_equal(LogLike1(c(0, 5, 0, 5)), Inf)
  expect_true(all(is.na(compute_grad(c(0, 5, 0, 5)))))
})
