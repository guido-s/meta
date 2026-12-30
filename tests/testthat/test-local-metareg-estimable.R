expect_metareg_reference <- function(fit, reference, ids, original) {
  expect_equal(coef(fit), coef(reference))
  expect_equal(fit$se, reference$se)
  expect_equal(as.numeric(fit$yi), as.numeric(reference$yi))
  expect_equal(fit$X, reference$X)
  expect_identical(fit$data$id, ids)
  expect_identical(fit$.meta$x, original)
}

test_that("metareg omits infinite correlations but does not count user exclusions", {
  dat <- data.frame(r = c(1, -1, .1, .4, .2, .6, .3, .5),
                    n = seq(30, 100, 10), moderator = 1:8, id = 1:8)
  x <- metacor(r, n, data = dat, exclude = id == 2)
  original <- x
  expect_identical(x$TE[1:2], c(Inf, -Inf))
  rows <- with(dat, is.finite(atanh(r)) & is.finite(1 / sqrt(n - 3)) &
                 1 / sqrt(n - 3) > 0 & id != 2)
  reference <- metafor::rma.uni(yi = atanh(r), sei = 1 / sqrt(n - 3),
                               mods = ~ moderator, data = dat[rows, ],
                               method = x$method.tau)
  expect_warning(fit <- metareg(x, ~ moderator),
                 "Meta-regression: 1 study with a non-estimable effect omitted.", fixed = TRUE)
  expect_metareg_reference(fit, reference, dat$id[rows], original)
  expect_identical(x, original)
})

test_that("metareg aligns invalid standard errors after reordered and logical subsets", {
  dat <- data.frame(yi = c(.2, .1, .5, .3, .9, .4, .6, .8, .7, 1),
                    sei = c(Inf, NA, 0, rep(.2, 7)), moderator = 1:10, id = 1:10)
  for (subset in list(c(10, 1, 9, 2, 8, 3, 7, 4, 6), 1:10 != 5)) {
    x <- metagen(yi, sei, data = dat, subset = subset,
                 exclude = id == 4, warn = FALSE)
    original <- x
    expect_true(is.na(x$seTE[match(3L, dat$id[subset])]))
    selected <- dat[subset, ]
    selected <- selected[with(selected, is.finite(yi) & is.finite(sei) &
                               sei > 0 & id != 4), ]
    reference <- metafor::rma.uni(yi = yi, sei = sei, mods = ~ moderator,
                                 data = selected, method = x$method.tau)
    expect_warning(fit <- metareg(x, ~ moderator),
                    "Meta-regression: 3 studies with a non-estimable effect omitted.", fixed = TRUE)
    expect_metareg_reference(fit, reference, selected$id, original)
    expect_identical(x, original)
  }
})

test_that("metareg rejects all-invalid studies without mutating its input", {
  x <- metacor(c(1, -1), c(30, 40))
  original <- x
  expect_error(metareg(x, ~ 1),
               "Meta-regression: no studies with estimable effect available.", fixed = TRUE)
  expect_identical(x, original)
})

test_that("three-level metareg rebuilds indices and selects covariance and robust clusters", {
  skip_if_not_installed("metadat")
  dat <- metadat::dat.konstantopoulos2011
  dat$id <- seq_len(nrow(dat))
  dat$moderator <- (dat$year - 1970) / 10
  dat$yi[1] <- Inf
  dat$vi[2] <- Inf
  x <- metagen(yi, sqrt(vi), data = dat, cluster = district, rho = .2,
               subset = rev(dat$id), exclude = id == 3, warn = FALSE)
  original <- x
  selected <- dat[rev(dat$id), ]
  selected <- selected[with(selected, is.finite(yi) & is.finite(vi) &
                             vi > 0 & id != 3), ]
  selected$.idx <- seq_len(nrow(selected))
  reference <- metafor::rma.mv(yi, V = metafor::vcalc(vi, cluster = district,
                               obs = .idx, rho = .2, data = selected),
                              mods = ~ moderator, random = ~ 1 | district / .idx,
                              data = selected, method = x$method.tau, test = "z")
  for (ci in c("classic", "CR1")) {
    expected <- if (ci == "classic") reference else
      metafor::robust(reference, cluster = selected$district,
                      adjust = TRUE, clubSandwich = FALSE)
    expect_warning(fit <- metareg(x, ~ moderator, method.random.ci = ci),
                    "Meta-regression: 2 studies with a non-estimable effect omitted.", fixed = TRUE)
    expect_metareg_reference(fit, expected, selected$id, original)
    expect_identical(fit$data$.idx, seq_len(nrow(selected)))
    expect_equal(fit$data$.cluster, selected$district)
    expect_equal(fit$V, reference$V)
  }
  expect_identical(x, original)
})

test_that("all GLMM dispatches retain zero events and align selected raw vectors", {
  dat <- data.frame(e = c(0, 2, 5, 8, 3, 10, 6, 12, 4, 9),
                    control = c(3, 1, 3, 4, 7, 5, 2, 8, 6, 4),
                    n = 100, time = 1000, moderator = 1:10, id = 1:10)
  subset <- c(9, 1, 8, 2, 7, 3, 6, 4, 5)
  fits <- list(
    metabin(e, n, control, n, data = dat, subset = subset, exclude = id == 3,
            method = "GLMM", incr = 0),
    metainc(e, time, control, time, data = dat, subset = subset, exclude = id == 3,
            method = "GLMM", incr = 0),
    metaprop(e, n, data = dat, subset = subset, exclude = id == 3,
             method = "GLMM", incr = 0),
    metarate(e, time, data = dat, subset = subset, exclude = id == 3,
             method = "GLMM", incr = 0))
  raw_columns <- list(c(ai = "e", n1i = "n", ci = "control", n2i = "n"),
                      c(x1i = "e", t1i = "time", x2i = "control", t2i = "time"),
                      c(xi = "e", ni = "n"), c(xi = "e", ti = "time"))
  selected <- dat[subset, ]
  selected <- selected[selected$id != 3, ]
  reference <- metafor::rma.glmm(xi = e, ni = n, mods = ~ moderator,
                                data = selected, measure = "PLO", method = "FE")
  real_fit <- metareg(fits[[3]], ~ moderator, method.tau = "FE")
  expect_metareg_reference(real_fit, reference, selected$id, fits[[3]])
  captured <- NULL
  local_mocked_bindings(rma.glmm = function(...) {
    captured <<- list(...)
    list()
  }, .package = "meta")
  for (i in seq_along(fits)) {
    for (small in c(FALSE, TRUE)) {
      x <- fits[[i]]
      if (small) {
        # Keep the fixture's original-order and subset-order exclusion masks aligned.
        x$data$.exclude <- !x$data$id %in% c(1, 8)
        x$exclude <- x$data$.exclude[x$subset]
      }
      original <- x
      expect_identical(x$TE[match(1L, dat$id[subset])], -Inf)
      expect_identical(x$seTE[match(1L, dat$id[subset])], Inf)
      if (small)
        expect_warning(fit <- metareg(x, ~ moderator), "Fallback to common effect model")
      else
        expect_no_condition(fit <- metareg(x, ~ moderator))
      selected <- dat[subset, ]
      selected <- selected[if (small) selected$id %in% c(1, 8) else selected$id != 3, ]
      expect_identical(captured$data$id, selected$id)
      expect_equal(model.matrix(captured$mods, captured$data)[, 2], selected$moderator,
                   ignore_attr = TRUE)
      for (arg in names(raw_columns[[i]]))
        expect_identical(captured[[arg]], selected[[raw_columns[[i]][[arg]]]])
      expect_identical(captured$method, if (small) "FE" else x$method.tau)
      expect_identical(captured$measure, c("OR", "IRR", "PLO", "IRLN")[i])
      expect_identical(fit$.meta$x, original)
      expect_identical(x, original)
    }
  }
})
