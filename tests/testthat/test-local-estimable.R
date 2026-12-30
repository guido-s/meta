test_that("estimable requires finite effects and positive finite standard errors", {
  x <- list(TE = c(0, 1, Inf, -Inf, NA, NaN, 2, 3, 4, 5, 6, 7),
            seTE = c(0.1, 0.2, 0.3, 0.4, 0.5, 0.6, Inf, -Inf, NA, NaN, 0, -0.1))
  expected <- c(TRUE, TRUE, rep(FALSE, 10))
  expect_identical(meta:::is_estimable(x), expected)
  expect_identical(meta:::estimable(x, warn = FALSE), expected)

  x$exclude <- rep(FALSE, length(x$TE))
  expect_identical(meta:::estimable(x, warn = FALSE), expected)
  x$exclude[2] <- TRUE
  expect_identical(meta:::estimable(x, warn = FALSE), c(TRUE, rep(FALSE, 11)))
  expect_false(anyNA(meta:::estimable(x, warn = FALSE)))
  x$exclude[] <- TRUE
  expect_error(meta:::estimable(x),
               "No studies with estimable effect available.", fixed = TRUE)
})

test_that("estimable selects correlation studies without changing user exclusions", {
  x <- metacor(c(1, 0.1, 0.2, 0.3, 0.4), c(20, 20, 30, 40, 50))
  x <- meta:::updateversion(x)
  original <- x
  expect_identical(meta:::estimable(x, warn = FALSE), c(FALSE, TRUE, TRUE, TRUE, TRUE))
  expect_equal(sum(meta:::estimable(x, warn = FALSE)), x$k)
  expect_identical(x, original)

  x <- update(x, exclude = c(FALSE, FALSE, TRUE, FALSE, FALSE))
  original <- x
  expect_identical(meta:::estimable(x, warn = FALSE), c(FALSE, TRUE, FALSE, TRUE, TRUE))
  expect_identical(meta:::is_estimable(x), c(FALSE, TRUE, TRUE, TRUE, TRUE))
  expect_identical(x, original)
})

test_that("estimable warns only about non-estimable effects not already excluded", {
  x <- list(TE = c(0.1, Inf, NA_real_, 0.2), seTE = c(0.1, 0.2, 0.3, 0))
  expected <- c(TRUE, FALSE, FALSE, FALSE)
  expect_warning(selected <- meta:::estimable(x),
                 "3 studies with a non-estimable effect omitted.", fixed = TRUE)
  expect_identical(selected, expected)

  x$exclude <- c(FALSE, TRUE, FALSE, FALSE)
  original <- x
  expect_warning(selected <- meta:::estimable(x),
                 "2 studies with a non-estimable effect omitted.", fixed = TRUE)
  expect_identical(selected, expected)
  expect_identical(x, original)
  expect_no_condition(selected <- meta:::estimable(x, warn = FALSE))
  expect_identical(selected, expected)

  x$exclude <- c(FALSE, TRUE, FALSE, TRUE)
  expect_warning(meta:::estimable(x, prefix = "Funnel plot: "),
                 "Funnel plot: 1 study with a non-estimable effect omitted.",
                 fixed = TRUE)

  x$exclude <- c(FALSE, TRUE, TRUE, TRUE)
  expect_no_condition(selected <- meta:::estimable(x))
  expect_identical(selected, expected)

  x <- list(TE = c(0.1, 0.2), seTE = c(0.1, 0.2))
  expect_no_condition(selected <- meta:::estimable(x))
  expect_identical(selected, c(TRUE, TRUE))
})

test_that("estimable rejects empty study selections with an informative message", {
  x <- list(TE = numeric(0), seTE = numeric(0))
  expect_error(meta:::estimable(x),
               "No studies with estimable effect available.", fixed = TRUE)
  x$exclude <- logical(0)
  expect_error(meta:::estimable(x),
               "No studies with estimable effect available.", fixed = TRUE)
  expect_error(meta:::estimable(x, prefix = "Funnel plot: "),
               "Funnel plot: no studies with estimable effect available.",
               fixed = TRUE)

  x <- list(TE = c(Inf, NA_real_), seTE = c(0.1, 0.2))
  expect_error(meta:::estimable(x),
               "No studies with estimable effect available.", fixed = TRUE)
})
