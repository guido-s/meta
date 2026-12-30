test_that("formatCI shows lone bounds only when requested", {
  lower <- c(0.4, 0.4, NA, NA)
  upper <- c(0.9, NA, 0.9, NA)
  args <- list(lower, upper, bracket.left = "[", separator = "; ",
               lower.blank = FALSE, upper.blank = FALSE, digits = 1,
               na.lab = TRUE, lab.NA = "missing")

  expect_identical(do.call(formatCI, args),
                   c("[0.4; 0.9]", rep("missing", 3)))
  expect_identical(do.call(formatCI, c(args, list(single.limit = TRUE))),
                   c("[0.4; 0.9]", ">= 0.4", "<= 0.9", "missing"))
})

test_that("rd prints a single limit next to each estimate", {
  lower <- rd(0.6, p.c = 0.1, sm = "RR", lower = 0.4, pscale = 100,
              small.values = "undesirable")
  upper <- rd(0.6, p.c = 0.1, sm = "RR", upper = 0.9, pscale = 100,
              small.values = "undesirable")

  out <- capture.output(print(lower, digits = 2, digits.prop = 2))
  expect_true(any(grepl("0[.]60 +>= 0[.]40 +10[.]00 +4[.]00 +<= 6[.]00", out)))
  out <- capture.output(print(upper, digits = 2, digits.prop = 2))
  expect_true(any(grepl("0[.]60 +<= 0[.]90 +10[.]00 +4[.]00 +>= 1[.]00", out)))

  none <- rd(0.6, p.c = 0.1, sm = "RR")
  expect_false(any(grepl("95% CI", capture.output(print(none)), fixed = TRUE)))
})

test_that("rd retains two-sided rounding and prints lone random-effects limits", {
  both <- rd(0.02, sm = "RD", lower = 0.005, upper = 0.035)
  out <- capture.output(print(both, digits = 2, digits.prop = 2))
  expect_true(any(grepl("[0.00; 0.04]", out, fixed = TRUE)))

  ma <- metagen(log(c(0.5, 0.6, 0.7)), rep(0.12, 3), sm = "RR")
  ma$lower.random <- NA_real_
  out <- capture.output(print(rd(ma, p.c = 0.1), common = FALSE,
                              details = FALSE))
  expect_true(any(grepl("RR +95% CI +Risk[.]c +ARR +95% CI", out)))
  expect_true(any(grepl("<=.+>=", out)))
})
