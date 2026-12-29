metabias_score_fixture <- function(sm = "OR", method.tau = "DL", ...) {
  dat <- data.frame(id = paste0("study", 1:10),
                    event.e = c(0, 2, 5, 8, 3, 10, 6, 12, 4, 9),
                    event.c = c(3, 1, 3, 4, 7, 5, 2, 8, 6, 4),
                    n.e = seq(80, 125, 5), n.c = seq(110, 83, -3))
  metabin(event.e, n.e, event.c, n.c, studlab = id, data = dat,
          sm = sm, incr = 0, method.tau = method.tau, ...)
}

expect_metabias_score_fit <- function(actual, x, included = seq_along(x$TE)) {
  a <- x$event.e[included]
  c <- x$event.c[included]
  ne <- x$n.e[included]
  nc <- x$n.c[included]
  if (x$sm %in% c("RR", "VE")) {
    score <- (a * (ne + nc) - (a + c) * ne) / (ne - a + nc - c)
    variance <- ne * nc * (a + c) / ((ne + nc) * (ne - a + nc - c))
  }
  else {
    score <- a - (a + c) * ne / (ne + nc)
    variance <- ne * nc * (a + c) * (ne - a + nc - c) /
      ((ne + nc)^2 * (ne + nc - 1))
  }
  reference <- meta:::linregcore(score / variance, 1 / sqrt(variance))
  expect_equal(actual$statistic, reference$statistic)
  expect_equal(actual$df, reference$df)
  expect_equal(actual$pval, reference$pval)
  expect_equal(unname(actual$estimate),
               unname(c(reference$slope, reference$se.slope)))
  expect_equal(actual$intercept, reference$intercept)
  expect_equal(actual$se.intercept, reference$se.intercept)
  expect_equal(actual$tau, reference$tau)
}

test_that("Harbord retains finite scores despite infinite individual estimates", {
  x <- metabias_score_fixture()
  original <- x
  expect_false(is.finite(x$TE[1]))
  expect_false(is.finite(x$seTE[1]))
  expect_silent(actual <- metabias(x, method.bias = "Harbord"))
  expect_metabias_score_fit(actual, x)
  expect_silent(default <- metabias(x, method.bias = NULL))
  expect_equal(default$statistic, actual$statistic)
  expect_identical(x, original)
  expect_identical(actual$x, meta:::updateversion(original))

  x <- metabias_score_fixture(sm = "RR")
  expect_silent(actual <- metabias(x, method.bias = "Harbord"))
  expect_metabias_score_fit(actual, x)
})

test_that("Harbord aligns scores, exclusions and subsets without changing input", {
  x <- metabias_score_fixture(subset = c(10, 1, 7, 3, 8, 4, 6, 2),
                              exclude = c(3, 8))
  original <- x
  included <- which(!x$exclude)
  expect_silent(actual <- metabias(x, method.bias = "Harbord", k.min = 3))
  expect_metabias_score_fit(actual, x, included)
  expect_identical(x, original)
})

test_that("Harbord retains the zero-cell score in a GLMM meta-analysis", {
  skip_if_not_installed("lme4")
  expect_silent(x <- metabias_score_fixture(method = "GLMM", method.tau = "ML"))
  original <- x
  expect_false(is.finite(x$TE[1]))
  expect_false(is.finite(x$seTE[1]))
  expect_silent(actual <- metabias(x, method.bias = "Harbord"))
  expect_metabias_score_fit(actual, x)
  expect_identical(x, original)
})

test_that("Harbord counts only nonexcluded invalid scores as inestimable", {
  x <- metabias_score_fixture(exclude = 3)
  x$event.e[2:3] <- x$event.c[2:3] <- 0
  original <- x
  warnings <- character()
  actual <- withCallingHandlers(
    metabias(x, method.bias = "Harbord", k.min = 3),
    warning = function(w) {
      warnings <<- c(warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
  expect_identical(warnings, "metabias(): 1 study with a non-estimable effect omitted.")
  expect_metabias_score_fit(actual, x, c(1, 4:10))
  expect_identical(x, original)
  expect_warning(low <- metabias(x, method.bias = "Harbord"),
                 "metabias(): 1 study with a non-estimable effect omitted.", fixed = TRUE)
  expect_equal(low$k, 8)
  expect_equal(low$k.min, 10)
  expect_null(low$statistic)

  x$event.e[] <- x$event.c[] <- 0
  expect_error(metabias(x, method.bias = "Harbord"),
               "metabias(): no studies with estimable effect available.", fixed = TRUE)
})

test_that("Harbord respects minimum study counts and method validation", {
  x <- metabias_score_fixture(exclude = 3:10)
  expect_silent(actual <- metabias(x, method.bias = "Harbord", k.min = 1))
  expect_equal(actual$k, 2)
  expect_null(actual$statistic)
  expect_error(metabias(x, method.bias = "not-a-method"))
  expect_error(metabias(x, method.bias = "Harbord", k.min = 0))
  generic <- metagen(seq(.1, 1, .1), seq(.1, .3, length.out = 10))
  expect_error(metabias(generic, method.bias = "Harbord"),
               "only defined for meta-analysis conducted with metabin()",
               fixed = TRUE)
})

test_that("Egger filters nonfinite estimates and preserves regression alignment", {
  x <- metabias_score_fixture(exclude = 3)
  x$TE[3] <- NA_real_
  x$seTE[4:5] <- c(0, -1)
  x$TE[6] <- NaN
  x$seTE[7] <- Inf
  original <- x
  expect_warning(actual <- metabias(x, method.bias = "Egger", k.min = 3),
                 "metabias(): 5 studies with a non-estimable effect omitted.", fixed = TRUE)
  included <- c(2, 8:10)
  reference <- meta:::linregcore(x$TE[included], x$seTE[included])
  expect_equal(actual$statistic, reference$statistic)
  expect_equal(actual$pval, reference$pval)
  expect_equal(actual$df, 2)
  expect_identical(x, original)
})

test_that("Schwarzer uses count eligibility rather than individual precision", {
  x <- metabias_score_fixture(exclude = 4)
  original <- x
  expect_silent(actual <- metabias(x, method.bias = "Schwarzer", k.min = 3))
  # Changing unused individual estimates must not change this count-based test.
  x$TE[1] <- 0
  x$seTE[1] <- 1
  expect_silent(reference <- metabias(x, method.bias = "Schwarzer", k.min = 3))
  expect_equal(actual$statistic, reference$statistic)
  expect_equal(actual$pval, reference$pval)
  expect_identical(actual$x, meta:::updateversion(original))

  dat <- original$data[!original$exclude, ]
  selected <- metabin(event.e, n.e, event.c, n.c, data = dat,
                      sm = "OR", incr = 0, method.tau = "DL")
  reference <- metabias(selected, method.bias = "Schwarzer", k.min = 3)
  expect_equal(actual$statistic, reference$statistic)
  expect_equal(actual$pval, reference$pval)
})

test_that("raw-weight regressions still require finite treatment effects", {
  x <- metabias_score_fixture(exclude = 4)
  original <- x
  included <- c(2:3, 5:10)
  ne <- x$n.e[included]
  nc <- x$n.c[included]
  events <- x$event.e[included] + x$event.c[included]
  total <- ne + nc
  for (method in c("Macaskill", "Peters", "Deeks")) {
    expect_warning(actual <- metabias(x, method.bias = method, k.min = 3),
                   "metabias(): 1 study with a non-estimable effect omitted.", fixed = TRUE)
    if (method == "Deeks") {
      se <- 1 / sqrt(4 * ne * nc / total)
      predictor <- se
    }
    else {
      se <- sqrt(1 / events + 1 / (total - events))
      predictor <- if (method == "Peters") 1 / total else total
    }
    reference <- meta:::linregcore(x$TE[included], se, predictor)
    expect_equal(actual$statistic, reference$statistic)
    expect_equal(actual$pval, reference$pval)
    expect_equal(actual$df, length(included) - 2)
  }
  expect_identical(x, original)
})

test_that("Harbord test for risk ratios uses score variance for unequal groups", {
  # Score and variance of the log risk ratio at the null as in Stata command
  # metabias (Harbord et al., 2009)
  dat <- data.frame(a = c(4, 6, 3, 62, 33, 180), n1 = c(123, 306, 231, 13598, 5069, 1541),
                    c = c(11, 29, 11, 248, 47, 372), n0 = c(139, 303, 220, 12867, 5808, 1451))
  n <- dat$n1 + dat$n0
  events <- dat$a + dat$c
  Z <- (dat$a * n - events * dat$n1) / (n - events)
  V <- dat$n1 * dat$n0 * events / (n * (n - events))
  egger <- coef(summary(lm(I(Z / sqrt(V)) ~ sqrt(V))))["(Intercept)", ]
  #
  x <- metabin(a, n1, c, n0, data = dat, sm = "RR")
  actual <- metabias(x, method.bias = "Harbord", k.min = 3)
  expect_equal(unname(actual$estimate), unname(egger[1:2]))
  expect_equal(unname(actual$pval), unname(egger[4]))
})
