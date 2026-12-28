test_that("NNT handles zero, null, and infinite odds ratios and confidence limits", {
  res <- nnt(c(0, 1, Inf), p.c = 0.2, sm = "OR",
             lower = c(0, 0.5, 1), upper = c(0.5, 2, Inf))
  expect_equal(res$NNT, c(5, Inf, -1.25))
  expect_equal(res$lower.NNT, c(5, 11.25, Inf))
  expect_equal(res$upper.NNT, c(11.25, -7.5, -1.25))
  expect_true(is.na(nnt(NA_real_, p.c = 0.2, sm = "OR")$NNT))
  expect_true(is.infinite(nnt(0, sm = "RD")$NNT))
})

test_that("NNT preserves the sign of log odds ratios close to zero", {
  res <- nnt(c(-1e-16, 0, 1e-16), p.c = 0.1, sm = "OR", transf = TRUE)
  expected <- 1 / (0.1 * 0.9 * 1e-16)
  expect_equal(res$NNT, c(expected, Inf, -expected))
})

test_that("NNT recycles odds ratios across baseline risks", {
  res <- nnt(c(Inf, 0), p.c = c(0.2, 0.25, 0.4, 0.5), sm = "OR")
  expect_equal(res$NNT, c(-1.25, 4, -1 / 0.6, 2))
})

test_that("NNT for meta-analysis objects handles infinite upper OR limits", {
  x <- metagen(c(-0.2, 0.1, 0.4), rep(0.15, 3), sm = "OR",
                method.tau = "DL")
  x$upper.common <- x$upper.random <- Inf
  res <- nnt(x, p.c = 0.2, common = TRUE, random = TRUE)
  expect_equal(res$nnt.common$upper.NNT, -1.25)
  expect_equal(res$nnt.random$upper.NNT, -1.25)
})
