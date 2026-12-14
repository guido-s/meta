local_catmeth_transform_fixture <- function() {
  metagen(c(1, exp(.4), exp(.8)), rep(.2, 3), sm = "MD",
          func.transf = "log", func.backtransf = "exp",
          method.tau = "DL", method.tau.ci = "", null.effect = NA,
          common = TRUE, random = FALSE)
}

local_catmeth_transform_text <- function(x, ..., forest = FALSE,
                                         backtransf = TRUE) {
  output <- capture.output(text <- meta:::catmeth(
    x, common = TRUE, random = FALSE, prediction = FALSE,
    overall = TRUE, overall.hetstat = FALSE,
    backtransf = backtransf, big.mark = "", digits = 4, digits.tau = 2,
    text.tau = "tau", text.tau2 = "tau^2", text.I2 = "I^2",
    forest = forest, ...))
  if (forest) text else paste(output, collapse = "\n")
}

test_that("catmeth defaults use both stored transformation functions", {
  x <- local_catmeth_transform_fixture()
  for (forest in c(FALSE, TRUE)) {
    text <- local_catmeth_transform_text(x, forest = forest)
    expect_identical(text, local_catmeth_transform_text(
      x, forest = forest, func.transf = x$func.transf,
      func.backtransf = x$func.backtransf))
    expect_match(text, "- User-specified transformation: log", fixed = TRUE)
    expect_match(text, "- User-specified back-transformation: exp", fixed = TRUE)

    untransformed <- local_catmeth_transform_text(
      x, forest = forest, backtransf = FALSE)
    expect_match(untransformed, "- User-specified transformation: log", fixed = TRUE)
    expect_false(grepl("User-specified back-transformation:", untransformed,
                       fixed = TRUE))
  }
})

test_that("catmeth preserves explicit NULL and transformation overrides", {
  x <- local_catmeth_transform_fixture()
  for (forest in c(FALSE, TRUE)) {
    no_forward <- local_catmeth_transform_text(
      x, forest = forest, func.transf = NULL)
    expect_false(grepl("User-specified transformation:", no_forward, fixed = TRUE))
    expect_match(no_forward, "User-specified back-transformation: exp", fixed = TRUE)
    no_inverse <- local_catmeth_transform_text(
      x, forest = forest, func.backtransf = NULL)
    expect_match(no_inverse, "User-specified transformation: log", fixed = TRUE)
    expect_false(grepl("User-specified back-transformation:", no_inverse, fixed = TRUE))
    neither <- local_catmeth_transform_text(
      x, forest = forest, func.transf = NULL, func.backtransf = NULL)
    expect_false(grepl("User-specified", neither, fixed = TRUE))

    override <- local_catmeth_transform_text(
      x, forest = forest, func.transf = "sqrt", func.backtransf = "identity")
    expect_match(override, "User-specified transformation: sqrt", fixed = TRUE)
    expect_match(override, "User-specified back-transformation: identity", fixed = TRUE)
    expect_false(grepl("User-specified transformation: log", override, fixed = TRUE))
    expect_false(grepl("User-specified back-transformation: exp", override, fixed = TRUE))
  }
})

test_that("print.meta uses stored forward and overridden inverse transformations", {
  x <- local_catmeth_transform_fixture()
  stored <- x[c("func.transf", "func.backtransf", "TE", "TE.common")]
  baseline <- capture.output(print(x, details.methods = TRUE, digits = 4))
  override <- capture.output(print(
    x, details.methods = TRUE, digits = 4, func.backtransf = "identity"))
  expected <- x
  expected$func.backtransf <- "identity"
  expect_identical(override, capture.output(print(
    expected, details.methods = TRUE, digits = 4)))
  expect_false(identical(override, baseline))
  text <- paste(override, collapse = "\n")
  expect_match(text, "User-specified transformation: log", fixed = TRUE)
  expect_match(text, "User-specified back-transformation: identity", fixed = TRUE)
  expect_false(grepl("User-specified back-transformation: exp", text, fixed = TRUE))
  expect_true(any(grepl("0.4000", override, fixed = TRUE)))
  expect_identical(x[c("func.transf", "func.backtransf", "TE", "TE.common")], stored)
})
