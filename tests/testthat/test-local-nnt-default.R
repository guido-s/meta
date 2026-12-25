test_that("nnt() switches a single confidence limit for undesirable values", {
  both <- nnt(0.6, p.c = 0.1, sm = "RR", lower = 0.4, upper = 0.9,
              small.values = "undesirable")
  lower <- nnt(0.6, p.c = 0.1, sm = "RR", lower = 0.4,
               small.values = "undesirable")
  upper <- nnt(0.6, p.c = 0.1, sm = "RR", upper = 0.9,
               small.values = "undesirable")

  expect_equal(both$lower.NNT, -100)
  expect_equal(both$upper.NNT, -1 / 0.06)
  expect_equal(lower$upper.NNT, both$upper.NNT)
  expect_false("lower.NNT" %in% names(lower))
  expect_equal(upper$lower.NNT, both$lower.NNT)
  expect_false("upper.NNT" %in% names(upper))
})

test_that("printing nnt() rounds the control group probability", {
  out <- capture.output(print(nnt(0.6, p.c = 0.123456, sm = "RR")))
  expect_match(out[2], "0.1235", fixed = TRUE)
  expect_false(any(grepl("p.e|0.123456", out)))

  out <- capture.output(print(nnt(0.73, p.c = 0.754321, sm = "HR")))
  expect_match(out[1], "Surv.c", fixed = TRUE)
  expect_false(any(grepl("p.e|0.754321", out)))
})
