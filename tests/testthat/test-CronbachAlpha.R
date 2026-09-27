test_that("CronbachAlpha runs", {

  dat <- matrix(rnorm(100 * 5), ncol = 5)

  out <- CronbachAlpha(dat, B = 10)

  expect_true(is.data.frame(out))
})
