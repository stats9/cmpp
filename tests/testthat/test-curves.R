test_that("Cmpp_CIF gives the curve of the fitted model", {
  use_sim()
  r <- suppressWarnings(Cmpp_CIF(featureID = 1, featureValue = 1, RiskNames = c("A", "B"), TypeMethod = "POM", predTime = c(2, 5)))
  p <- estimate_parameters_POM()$Estimate
  z <- c(1, mean(sim_risks$age))
  expect_equal(r$CIF$CIFAdjusted$CIFAdjusted, c(F_cdf_rcpp2(p[1:4], z, c(2, 5)), F_cdf_rcpp2(p[5:8], z, c(2, 5))), tolerance = 1e-10)
  expect_equal(as.character(r$CIF$CIFAdjusted$Risk), c("A", "A", "B", "B"))
  one <- suppressWarnings(Cmpp_CIF(predTime = 5, TypeMethod = "PHM"))
  expect_equal(nrow(one$CIF$CIFAdjusted), 2)
  expect_equal(range(one$Time$TimeForPlotAdjusted), c(0, 5))
  for (g in c(r$Plot, one$Plot)) expect_silent(ggplot2::ggplot_build(g))
})

test_that("the confidence limits hold the nonparametric curve and the names are in order", {
  use_sim()
  g <- CIF_Figs(TimeFailure = c(0, 1, 3, 6, 10))
  d <- g$data
  expect_silent(ggplot2::ggplot_build(g))
  expect_true(all(d$Lower <= d$CIF & d$CIF <= d$Upper & d$Lower >= 0 & d$Upper <= 1))
  expect_equal(levels(d$Risk), c("Event", "CompetingRisk"))
  np <- cmprsk::timepoints(cmprsk::cuminc(sim_risks$time, sim_risks$cause), c(1, 3, 6, 10))
  half <- 1.96 * sqrt(np$var)
  for (k in 1:2) expect_true(all(abs(np$est[k, ] - d$CIF[d$Risk == levels(d$Risk)[k] & d$Time > 0]) < half[k, ]))
  sd_parametric <- (d$Upper - d$Lower)[d$Time == 6] / 3.92
  expect_equal(sd_parametric / sqrt(np$var[, 3]), c(1, 1), tolerance = 0.3, ignore_attr = TRUE)
})
