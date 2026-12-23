test_that("getAICc applies the small-sample correction factor once", {
  for (dataset in c("model.annual.fitted.221201", "model.seasonal.fitted.415201")) {
    env <- new.env(parent = emptyenv())
    data(list = dataset, package = "hydroState", envir = env)
    m <- env[[dataset]]

    np <- length(hydroState:::getParameters.asVector(m))
    n <- nrow(hydroState:::getQhat(m@Qhat.object, m@input.data))
    expected_corr <- 2 * np * (np + 1) / (n - np - 1)

    expect_equal(
      hydroState:::getAICc(m),
      hydroState:::getAIC(m) + expected_corr
    )
  }
})

test_that("getAIC on hydroState.allModels uses corrected AICc when use.sampleSize.penality is TRUE", {
  env <- new.env(parent = emptyenv())
  data("model.annual.fitted.221201", package = "hydroState", envir = env)
  m <- env$model.annual.fitted.221201

  all_models <- methods::new("hydroState.allModels", models = list(m1 = m), siteID = "221201")
  res <- hydroState:::getAIC(all_models, plot.data = FALSE, use.sampleSize.penality = TRUE)

  expect_equal(unname(res["m1", "AIC"]), hydroState:::getAICc(m))
  expect_equal(unname(res["m1", "nParameters"]), length(hydroState:::getParameters.asVector(m)))
})
