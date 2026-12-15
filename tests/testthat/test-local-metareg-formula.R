test_that("long moderator formulas retain all predictors with and without an intercept", {
  data(Fleiss1993cont)
  Fleiss1993cont$very_long_covariate_name_one <- c(1, 2, 3, 4, 5)
  Fleiss1993cont$very_long_covariate_name_two <- c(5, 3, 4, 2, 1)
  Fleiss1993cont$very_long_covariate_name_three <- c(2, 4, 1, 5, 3)

  m <- metacont(n.psyc, mean.psyc, sd.psyc, n.cont, mean.cont, sd.cont,
                data = Fleiss1993cont, sm = "SMD")
  f <- ~ very_long_covariate_name_one +
    very_long_covariate_name_two +
    very_long_covariate_name_three
  covariates <- c("very_long_covariate_name_one",
                  "very_long_covariate_name_two",
                  "very_long_covariate_name_three")

  expect_gt(length(deparse(f)), 1L)

  for (intercept in c(TRUE, FALSE)) {
    expect_warning(mr <- metareg(m, f, intercept = intercept), NA)

    if (intercept)
      expected <- c("intrcpt", covariates)
    else
      expected <- covariates

    expect_identical(rownames(mr$beta), expected)
    expect_identical(colnames(mr$X), expected)
    expect_identical(all.vars(mr$formula.mods), covariates)
    expect_identical(attr(terms(mr$formula.mods), "intercept"),
                     as.integer(intercept))
    expect_equal(unname(mr$X[, covariates, drop = FALSE]),
                 unname(as.matrix(Fleiss1993cont[covariates])))
  }
})
