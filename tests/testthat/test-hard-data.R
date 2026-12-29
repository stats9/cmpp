test_that("a fit without a maximum is announced", {
  q <- with(sim_risks, ifelse(treatment == 1 & cause == 1, 0, cause))
  with(sim_risks, Initialize(treatment, time, q == 1, q == 2))
  expect_warning(f <- estimate_parameters_PHM(), "did not converge")
  expect_false(f$converged)
})

test_that("cumulative incidences that add up to more than 1 are announced", {
  with(sim_risks, Initialize(treatment, time, cause != 2, cause == 2))
  expect_warning(estimate_parameters_PHM(), "add up to more than 1")
})

test_that("tied times and times of any size are possible", {
  d <- transform(sim_risks, time = ceiling(time) * 1e6)
  use_sim(d)
  expect_true(estimate_parameters_PHM()$converged)
})
