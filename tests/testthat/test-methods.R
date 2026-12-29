use_sim()
ph <- estimate_parameters_PHM()
po <- estimate_parameters_POM()
gor <- suppressWarnings(estimate_parameters_GOR())
none <- estimate_parameters()
new <- data.frame(age = c(50, 70, NA), other = 1, treatment = c(0, 1, 1))

test_that("logLik, AIC and BIC follow their definitions", {
  for (f in list(ph, po, gor, none)) {
    l <- if (f$model == "Gompertz") -LogLike1(f$par) else ref_loglik(coef(f), f$model)
    k <- length(coef(f))
    expect_equal(as.numeric(logLik(f)), l, tolerance = 1e-10)
    expect_equal(attr(logLik(f), "df"), k)
    expect_equal(AIC(f), -2 * l + 2 * k)
    expect_equal(BIC(f), -2 * l + log(400) * k)
    expect_equal(nobs(f), 400)
  }
  expect_equal(AIC(ph, po, none)$AIC, c(AIC(ph), AIC(po), AIC(none)))
  r <- suppressWarnings(Cmpp_CIF(predTime = 5))
  expect_equal(r$Comparison$AIC, c(AIC(gor), AIC(po), AIC(ph)))
  expect_s3_class(r$Fits$PHM, "cmpp_fit")
})

test_that("coef, vcov, confint and the table agree", {
  for (f in list(ph, po, gor, none)) {
    expect_equal(unname(sqrt(diag(vcov(f)))), f$S.E)
    ci <- confint(f)
    expect_equal(rownames(ci), names(coef(f)))
    ok <- !is.na(f$S.E)
    expect_true(all(ci[ok, 1] < coef(f)[ok] & coef(f)[ok] < ci[ok, 2]))
    expect_named(as.data.frame(f), c("Parameter", "Estimate", "S.E", "PValue"))
    expect_output(print(f), "AIC")
    expect_output(print(summary(f)), "BIC")
  }
  expect_equal(unname(confint(ph, "Risk1:age", 0.9)[1, ]), coef(ph)[["Risk1:age"]] + qnorm(c(0.05, 0.95)) * ph$S.E[4])
  expect_true(all(confint(ph)[c(1, 5), ] > 0))
  expect_equal(ph[1:2, 2], ph$Estimate[1:2])
  expect_equal(summary(ph)$ratio$Ratio, exp(ph$Estimate[c(3, 4, 7, 8)]))
  expect_error(confint(ph, "x"), "parm")
})

test_that("predict gives the risk of every subject at every time", {
  t <- c(5, 1, 0)
  fun <- list(PHM = F_cdf_rcpp3, POM = F_cdf_rcpp2, GOR = F_cdf_rcpp)
  den <- list(PHM = f_pdf_rcpp3, POM = f_pdf_rcpp2, GOR = f_pdf_rcpp)
  for (f in list(ph, po, gor)) for (k in 1:2) {
    p <- matrix(coef(f), ncol = 2)[, k]
    r <- predict(f, new, times = t, cause = k)
    expect_equal(dim(r), c(3, 3))
    expect_equal(r[2, ], fun[[f$model]](p, c(1, 70), t))
    expect_equal(predict(f, new, t, k, "density")[1, ], den[[f$model]](p, c(0, 50), t))
    expect_true(all(is.na(r[3, ])))
    expect_equal(predict(f, new, cause = k, type = "lp")[2], sum(tail(p, 2) * c(1, 70)))
  }
  expect_equal(dim(predict(ph, times = 1:2)), c(400, 2))
  expect_equal(predict(ph, cbind(1, 70), 5), predict(ph, new[2, ], 5))
  expect_equal(predict(none, new, t)[1, ], cdf_gomp(t, none$par[[1]], none$par[[2]]))
  expect_error(predict(ph, new), "times must be given")
  expect_error(predict(ph, new["age"], 1), "no column treatment")
  expect_error(predict(ph, new, 1, 3), "cause must be")
  expect_error(predict(ph, transform(new, age = "a"), 1), "must be numeric")
})

test_that("the figure shows the predictions", {
  d <- plot(ph, new, times = c(0, 5), RiskNames = c("A", "B"))$data
  expect_equal(d$CIF, c(predict(ph, new, c(0, 5), 1)[1, ], predict(ph, new, c(0, 5), 2)[1, ]))
  for (f in list(ph, gor, none)) expect_silent(ggplot2::ggplot_build(plot(f)))
})
