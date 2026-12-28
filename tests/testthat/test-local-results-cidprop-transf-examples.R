test_that("cidprop transforms thresholds for supported summary measures", {
  dat.prop <- data.frame(event = c(2, 5, 8, 12, 18),
                         n = c(30, 40, 35, 50, 45))
  dat.rate <- data.frame(event = c(2, 5, 8, 12, 18),
                         time = c(30, 40, 35, 50, 45))
  dat.mean <- data.frame(n = c(20, 30, 40, 25, 35),
                         mean = c(2, 3, 4, 5, 6),
                         sd = c(0.5, 0.7, 0.8, 1.0, 1.1))
  dat.cor <- data.frame(cor = c(0.1, 0.2, 0.3, 0.4, 0.5),
                        n = c(30, 40, 35, 50, 45))
  
  tests <- list(
    list(m = metaprop(event, n, data = dat.prop, sm = "PLOGIT",
                      prediction = TRUE), lower = 0.1, upper = 0.4),
    list(m = metaprop(event, n, data = dat.prop, sm = "PLN",
                      prediction = TRUE), lower = 0.1, upper = 0.4),
    list(m = metaprop(event, n, data = dat.prop, sm = "PAS",
                      prediction = TRUE), lower = 0.1, upper = 0.4),
    list(m = metarate(event, time, data = dat.rate, sm = "IRLN",
                      prediction = TRUE), lower = 0.1, upper = 0.4),
    list(m = metarate(event, time, data = dat.rate, sm = "IRS",
                      prediction = TRUE), lower = 0.1, upper = 0.4),
    list(m = metarate(event, time, data = dat.rate, sm = "IRFT",
                      prediction = TRUE), lower = 0.1, upper = 0.4),
    list(m = metamean(n, mean, sd, data = dat.mean, sm = "MLN",
                      prediction = TRUE), lower = 2, upper = 5),
    list(m = metacor(cor, n, data = dat.cor, sm = "ZCOR",
                     prediction = TRUE), lower = 0.1, upper = 0.4)
  )
  
  for (x in tests) {
    pp <- cidprop(x$m, cid.below.null = x$lower, cid.above.null = x$upper)
    cid.below <- transf(x$lower, x$m$sm, time = x$m$t.harmonic.mean)
    cid.above <- transf(x$upper, x$m$sm, time = x$m$t.harmonic.mean)
    
    expect_equal(pp$prop.cid.below.null,
                 pt((cid.below - x$m$TE.random) / x$m$seTE.predict,
                    x$m$df.predict))
    expect_equal(pp$prop.cid.above.null,
                 pt((cid.above - x$m$TE.random) / x$m$seTE.predict,
                    x$m$df.predict, lower.tail = FALSE))
  }
})

test_that("cidprop reports unavailable probabilities rather than a proportion of one", {
  x <- metacor(c(1, -1), c(20, 25), prediction = TRUE)
  expect_equal(x$k, 0)
  pp <- cidprop(x, cid.below.null = c(0, 0.1), cid.above.null = 0.4)
  expect_s3_class(pp, "cidprop")
  expect_identical(pp$prop.cid.below.null, rep(NA_real_, 2))
  expect_identical(pp$prop.cid.above.null, NA_real_)
  expect_identical(pp$prop.within.cid, NA_real_)

  output <- capture.output(print(pp, details.methods = FALSE))
  expect_true(any(grepl("^Not important effect.*[[:space:]]NA$", output)))
  expect_false(any(grepl("NA%", output, fixed = TRUE)))
  expect_error(plot(pp), "Cannot draw CID plot: expected proportions are unavailable",
               fixed = TRUE)
  expect_error(plot(pp, cid.below.null = c(0.1, 0.2)),
               "Cannot draw CID plot: expected proportions are unavailable",
               fixed = TRUE)
})

test_that("cidprop handles missing or invalid prediction inputs", {
  x <- metagen(c(-0.2, 0.1, 0.4, 0.7), rep(0.15, 4), sm = "MD",
                prediction = TRUE, method.tau = "DL")
  for (field in c("TE.random", "seTE.predict", "df.predict")) {
    unavailable <- x
    unavailable[[field]] <- NULL
    pp <- cidprop(unavailable, cid.below.null = -0.1)
    expect_identical(pp$prop.cid.below.null, NA_real_, info = field)
    expect_identical(pp$prop.within.cid, NA_real_, info = field)
  }

  x$df.predict <- 0
  expect_no_condition(pp <- cidprop(x, cid.above.null = 0.5))
  expect_identical(pp$prop.cid.above.null, NA_real_)
  expect_identical(pp$prop.within.cid, NA_real_)
})

test_that("cidprop subtracts only supplied tails on OR and VE scales", {
  x <- metabin(c(6, 8, 15, 12, 4), rep(100, 5),
                c(12, 20, 18, 19, 17), rep(100, 5),
                sm = "OR", prediction = TRUE, method.tau = "DL")
  for (sm in c("OR", "VE")) {
    m <- update(x, sm = sm)
    m$df.predict <- Inf
    if (sm == "OR") {
      below <- 0.5
      above <- 2
      p.below <- pnorm((log(below) - m$TE.random) / m$seTE.predict)
      p.above <- pnorm((log(above) - m$TE.random) / m$seTE.predict,
                        lower.tail = FALSE)
    }
    else {
      below <- 20
      above <- 60
      p.below <- pnorm((log1p(-below / 100) - m$TE.random) / m$seTE.predict,
                        lower.tail = FALSE)
      p.above <- pnorm((log1p(-above / 100) - m$TE.random) / m$seTE.predict)
    }
    pp <- cidprop(m, cid.below.null = below)
    expect_equal(pp$prop.cid.below.null, p.below)
    expect_true(is.na(pp$prop.cid.above.null))
    expect_equal(pp$prop.within.cid, 1 - p.below)
    pp <- cidprop(m, cid.above.null = above)
    expect_true(is.na(pp$prop.cid.below.null))
    expect_equal(pp$prop.cid.above.null, p.above)
    expect_equal(pp$prop.within.cid, 1 - p.above)
  }

  pp <- cidprop(x, cid = 1)
  expect_identical(pp$prop.within.cid, 0)
  expect_output(print(pp, details.methods = FALSE), "Beneficial effect")
  grDevices::pdf(NULL)
  withr::defer(grDevices::dev.off())
  expect_no_error(plot(pp))
})
