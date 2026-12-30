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
  expect_match(out[1], "Risk.c", fixed = TRUE)
  expect_match(out[2], "0.1235", fixed = TRUE)
  expect_false(any(grepl("p[.]e|p[.]c|0[.]123456", out)))

  out <- capture.output(print(nnt(0.73, p.c = 0.754321, sm = "HR")))
  expect_match(out[1], "Surv.c", fixed = TRUE)
  expect_false(any(grepl("p.e|0.754321", out)))
})

test_that("nnt prints effect limits next to the effect estimate", {
  x <- nnt(0.6, p.c = 0.1, sm = "RR", lower = 0.4,
           small.values = "undesirable")
  header <- capture.output(print(x))[1]
  expect_identical(strsplit(trimws(header), " +")[[1]],
                   c("RR", "lower.RR", "Risk.c", "NNT", "upper.NNT"))
  expect_true("p.c" %in% names(x))
})

test_that("printing nnt meta results explains the direction of benefit", {
  ma <- metagen(log(c(0.4, 0.5, 0.6)), rep(0.1, 3), sm = "RR",
                common = TRUE, random = TRUE)
  x <- nnt(ma, p.c = 0.1, small.values = "undesirable")
  out <- paste(capture.output(print(x, details = TRUE)), collapse = "\n")
  expect_match(out, "Details:", fixed = TRUE)
  expect_match(out, "Risk.c: risk in control group", fixed = TRUE)
  expect_match(out, "RR > 1 indicates a beneficial effect", fixed = TRUE)
  expect_false(any(grepl("Details:", capture.output(print(x, details = FALSE)),
                        fixed = TRUE)))

  x$small.values <- NULL
  out <- capture.output(print(x, details = TRUE))
  expect_true(any(grepl("Details:", out, fixed = TRUE)))
  expect_false(any(grepl("indicates a beneficial effect", out, fixed = TRUE)))
})
