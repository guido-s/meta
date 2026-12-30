test_that("metareg fits the estimable, non-excluded studies in subset order", {
  dat <- data.frame(yi = c(0.2, NA, 0.5, 0.3, 0.9, 0.4, 0.6, 1),
                    se = c(0.2, 0.3, Inf, 0.25, 0.2, 0.3, 0.15, 0.2),
                    moderator = c(2, 4, 1, 3, 7, 5, 6, 8), id = 1:8)
  ma <- metagen(yi, se, data = dat, subset = c(7, 2, 5, 3, 6, 4, 1),
                exclude = id == 4, method.tau = "REML", warn = FALSE)
  expect_warning(mr <- metareg(ma, ~ moderator),
                 "2 studies with a non-estimable effect omitted", fixed = TRUE)

  rows <- c(7L, 5L, 6L, 1L)
  reference <- metafor::rma.uni(yi, sei = se, mods = ~ moderator,
                               data = dat[rows, ], method = "REML", test = "z")
  expect_identical(mr$data$id, rows)
  expect_equal(as.numeric(mr$yi), dat$yi[rows])
  expect_equal(coef(mr), coef(reference))
  expect_equal(mr[c("se", "tau2")], reference[c("se", "tau2")])
})
