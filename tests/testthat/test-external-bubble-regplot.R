test_that("bubble draws and returns labels in fitted-study order", {
  dat <- data.frame(yi = c(-0.2, 0.1, 0.6, 0.3, 0.8, 0.4, 1.1, 0.5),
                    se = c(0.2, 0.15, 0.3, 0.25, 0.2, 0.3, 0.25, 0.2),
                    dose = c(1, 2, 3, NA, 5, 6, 7, 8),
                    study = paste("Study", 1:8))
  ma <- metagen(yi, se, studlab = study, data = dat,
                subset = c(7, 2, 4, 6, 3, 5), method.tau = "REML")
  expect_warning(mr <- metareg(ma, ~ dose, subset = c(1, 2, 3, 5, 6)),
                 "NAs omitted from model fitting", fixed = TRUE)

  grDevices::pdf(NULL)
  withr::defer(grDevices::dev.off())
  result <- withVisible(bubble(mr, studlab = TRUE))

  rows <- c(7L, 2L, 3L, 5L)
  expect_false(result$visible)
  expect_identical(result$value$slab, dat$study[rows])
  expect_equal(result$value$x, dat$dose[rows])
  expect_equal(result$value$y, dat$yi[rows])
})
