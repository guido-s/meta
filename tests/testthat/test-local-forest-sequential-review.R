sequential_review_fixture <- function() {
  metagen(c(-.8, .9, -.4, 1.2, .3, 1.6), c(.12, .3, .18, .35, .22, .4),
          method.tau = "DL", method.random.ci = "classic", method.predict = "V",
          prediction = FALSE)
}

sequential_review_draw <- function(x, ...) {
  supplied <- drawn <- NULL
  warnings <- character()
  draw <- meta:::forest.meta
  render <- meta:::forest_meta_internal
  testthat::local_mocked_bindings(
    forest.meta = function(...) {
      supplied <<- list(...)
      do.call(draw, supplied)
    },
    forest_meta_internal = function(...) {
      drawn <<- list(...)
      do.call(render, drawn)
    }, .package = "meta", .env = environment())
  grDevices::pdf(NULL, width = 16, height = 12)
  on.exit(grDevices::dev.off(), add = TRUE)
  result <- withCallingHandlers(withVisible(forest(x, ...)), warning = function(w) {
    warnings <<- c(warnings, conditionMessage(w))
    invokeRestart("muffleWarning")
  })
  labels <- lapply(drawn$cols, function(column)
    vapply(column$labels, function(g) trimws(paste(as.character(g$label),
                                                 collapse = "")), character(1)))
  list(args = supplied, drawn = drawn, labels = labels,
       warnings = warnings, visible = result$visible)
}

test_that("sequential plot capture restores mocked bindings after each call", {
  draw <- meta:::forest.meta
  render <- meta:::forest_meta_internal
  device <- grDevices::dev.cur()
  x <- metacum(sequential_review_fixture())
  for (i in 1:2) {
    result <- sequential_review_draw(x)
    expect_false(result$visible)
    expect_identical(meta:::forest.meta, draw)
    expect_identical(meta:::forest_meta_internal, render)
    expect_identical(getS3method("forest", "meta"), draw)
    expect_identical(grDevices::dev.cur(), device)
  }
})

test_that("sequential forest plots format numeric p-values once and save PDFs", {
  ma <- sequential_review_fixture()
  for (constructor in list(metacum, metainf)) {
    x <- constructor(ma, pooled = "random")
    original <- x
    for (overall in c(FALSE, TRUE)) {
      for (scientific in c(FALSE, TRUE)) {
        file <- tempfile(fileext = ".pdf")
        withr::defer(unlink(file))
        result <- sequential_review_draw(
          x, overall = overall, filename = file, scientific.pval = scientific,
          digits = list(pval = 3, stat = 2), print = list(stat = TRUE))
        expect_false(result$visible)
        expect_length(result$warnings, 0)
        expect_true(file.exists(file))
        expected <- trimws(meta:::formatPT(x$pval, digits = 3,
                                           scientific = scientific))
        expect_equal(tail(result$labels$col.pval, length(x$pval)), expected)
        expect_true(is.numeric(result$args$x$pval))
        expect_equal(result$args$x$pval, x$pval)
        if (overall)
          expect_equal(result$args$x$pval.random, x$pval.pooled)
      }
    }
    expect_identical(x, original)
  }
})

test_that("sequential forest plots warn consistently for ignored test controls", {
  for (constructor in list(metacum, metainf)) {
    x <- constructor(sequential_review_fixture())
    named <- sequential_review_draw(
      x, test = list(overall = TRUE, subgroup = FALSE, not.available = TRUE))
    expect_identical(named$warnings, c(
      "Element 'overall' in named list 'test' ignored as it is set internally.",
      "Element 'subgroup' in named list 'test' ignored as it is not applicable.",
      "Element 'not.available' in named list 'test' ignored as it is not applicable."))
    individual <- sequential_review_draw(x, test.overall = TRUE,
                                          test.subgroup = FALSE)
    expect_identical(individual$warnings, c(
      "Argument 'test.overall' ignored as it is set internally.",
      "Argument 'test.subgroup' ignored as it is not applicable."))
    expect_identical(named$args$test,
                     list(overall = FALSE, overall.common = FALSE,
                          overall.random = FALSE))
    expect_identical(individual$args$test, named$args$test)
  }
})

test_that("prediction rows retain numeric results and blank display-only cells", {
  for (constructor in list(metacum, metainf)) {
    x <- constructor(sequential_review_fixture(), pooled = "random", prediction = TRUE)
    result <- sequential_review_draw(x, print = list(stat = TRUE), lab.NA = "missing")
    model <- result$args$x
    prediction <- result$args$type.study == "predict"
    expect_true(any(prediction))
    for (field in c("pval", "statistic", "Q", "df.Q", "pval.Q", "tau2", "tau", "I2"))
      expect_true(is.numeric(model[[field]]), info = field)
    expect_true(all(is.na(model$TE[prediction])))
    expect_true(all(is.na(model$seTE[prediction])))
    rows <- which(result$drawn$col.forest$type == "predict") + 1L
    for (field in c("pval", "statistic", "tau2", "tau", "I2"))
      expect_true(all(result$labels[[paste0("col.", field)]][rows] == ""),
                  info = field)
    expect_true("missing" %in% result$labels$col.I2 || inherits(x, "metainf"))
  }
})

test_that("sequential constructors retain the Q statistics of each fitted subset", {
  ma <- sequential_review_fixture()
  original <- ma
  for (method in c("metacum", "metainf")) {
    for (pooled in c("common", "random")) {
      x <- get(method)(ma, pooled = pooled, sortvar = 6:1)
      for (i in seq_along(x$TE)) {
        if (method == "metacum")
          selected <- (6:1)[seq_len(i)]
        else
          selected <- (6:1)[-i]
        fit <- update(ma, subset = selected)
        for (field in c("Q", "df.Q", "pval.Q"))
          expect_equal(x[[field]][i], as.numeric(meta:::replaceNULL(fit[[field]])),
                       info = field)
      }
      for (field in c("Q", "df.Q", "pval.Q"))
        expect_equal(x[[paste0(field, ".pooled")]], ma[[field]], info = field)
    }
  }
  expect_identical(ma, original)
})

test_that("sequential Q columns honour numeric, scientific, and missing-value formatting", {
  for (constructor in list(metacum, metainf)) {
    for (prediction in c(FALSE, TRUE)) {
      x <- constructor(sequential_review_fixture(), pooled = "random",
                       prediction = prediction)
      for (scientific in c(FALSE, TRUE)) {
        result <- sequential_review_draw(
          x, print = list(Q = TRUE, pval.Q = TRUE), lab.NA = "missing",
          digits = list(Q = 1, pval.Q = 3), scientific.pval = scientific)
        model <- result$args$x
        expected.Q <- trimws(meta:::formatN(model$Q, digits = 1, lab.NA = "missing"))
        expected.p <- trimws(meta:::formatPT(model$pval.Q, digits = 3,
                                             scientific = scientific, lab.NA = "missing"))
        if (prediction) {
          rows <- result$args$type.study == "predict"
          expected.Q[rows] <- expected.p[rows] <- ""
        }
        expect_equal(tail(result$labels$col.Q, length(model$TE)), expected.Q)
        expect_equal(tail(result$labels$col.pval.Q, length(model$TE)), expected.p)
        expect_length(result$warnings, 0)
      }
    }
  }
})

test_that("multiple heterogeneity tests do not expand sequential result rows", {
  ma <- sequential_review_fixture()
  fields <- c("Q", "df.Q", "pval.Q")
  for (field in fields)
    ma[[field]] <- c(ma[[field]], ma[[field]])
  fit <- meta::metagen
  testthat::local_mocked_bindings(
    metagen = function(...) {
      result <- fit(...)
      for (field in fields)
        result[[field]] <- rep(meta:::replaceNULL(result[[field]]), 2)
      result
    }, .package = "meta")
  for (constructor in list(metacum, metainf)) {
    x <- constructor(ma, pooled = "random")
    result <- sequential_review_draw(x, print = list(Q = TRUE, pval.Q = TRUE))
    for (field in fields) {
      expect_length(x[[field]], length(x$TE))
      expect_identical(x[[paste0(field, ".pooled")]], ma[[field]])
      expect_length(result$args$data.pooled[[field]], 1)
      expect_equal(result$args$data.pooled[[field]], ma[[field]][1])
    }
  }
})

test_that("original columns remain aligned after subset, sorting, and prediction insertion", {
  dat <- data.frame(TE = c(-.8, .9, -.4, 1.2, .3, 1.6), seTE = rep(.2, 6),
                    lower = 100, upper = 200, studlab = letters[1:6],
                    x = 1:6, group = LETTERS[1:6], marker = 11:16,
                    Q = 1000, df.Q = 1000, pval.Q = .999,
                    tau2 = 1000, tau = 1000, I2 = .999)
  ma <- metagen(TE, seTE, studlab = studlab, data = dat, sm = "MD",
                 subset = c(6, 2, 5, 1), keepdata = TRUE, method.tau = "DL",
                 prediction = FALSE, level.ma = .9, level.predict = .8)
  original <- ma
  for (constructor in list(metacum, metainf)) {
    x <- constructor(ma, pooled = "random", sortvar = 4:1)
    expect_equal(which(!is.na(x$x$data$.order)), sort(c(6, 2, 5, 1)))
    expect_equal(x$x$data$.order[c(1, 5, 2, 6)], 1:4)
    for (prediction in list(FALSE, TRUE, c(FALSE, TRUE, FALSE, TRUE))) {
      result <- sequential_review_draw(
        x, prediction = !!prediction, leftcols = c("studlab", "group", "marker"),
        rightcols = c("effect", "ci"), lab.NA = "missing")
      model <- result$args$x
      rows <- result$args$type.study == "predict"
      expect_equal(model$TE[!rows], x$TE)
      expect_equal(model$seTE[!rows], x$seTE)
      expect_equal(model$lower[!rows], x$lower)
      expect_equal(model$upper[!rows], x$upper)
      expect_equal(model$data$group[!rows], dat$group[c(1, 5, 2, 6)])
      expect_true(all(is.na(model$data$group[rows])))
      expect_equal(model$lower[rows], x$lower.predict[rep_len(prediction, 4)])
      for (field in c("Q", "df.Q", "pval.Q", "tau2", "tau", "I2"))
        expect_equal(model$data[[field]], model[[field]], info = field)
      for (field in c("group", "marker")) {
        labels <- tail(result$labels[[paste0("col.", field)]], length(model$TE))
        expect_true(all(labels[rows] == ""), info = field)
      }
      expect_length(result$warnings, 0)
    }
    modern <- sequential_review_draw(x, leftcols = c("studlab", "marker"),
                                     rightcols = FALSE, just = list(addcols = "left"))
    legacy <- sequential_review_draw(x, leftcols = c("studlab", "marker"),
                                     rightcols = FALSE, just.addcols = "left")
    expect_length(modern$warnings, 0)
    expect_length(legacy$warnings, 0)
    expect_identical(modern$drawn$cols$col.marker$labels[[2]]$just, "left")
    expect_identical(legacy$drawn$cols$col.marker$labels[[2]]$just, "left")
  }
  expect_identical(ma, original)
})

test_that("sequential plots preserve custom inverses, supplied intervals, and circle colours", {
  ma <- metagen(c(.1, .2, .3, .4), rep(.2, 4), method.tau = "DL",
                 func.backtransf = "pnorm", args.backtransf = list(mean = 2),
                 level.ma = .9, level.predict = .8, prediction = FALSE)
  for (constructor in list(metacum, metainf)) {
    x <- constructor(ma, pooled = "random", prediction = TRUE)
    expect_identical(x$args.backtransf, list(mean = 2))
    result <- sequential_review_draw(
      x, type = "circle", col = list(bg = "orange", border = "purple"))
    rows <- result$args$type.study == "predict"
    n <- length(rows)
    expect_equal(result$args$x$lower[!rows], x$lower)
    expect_equal(result$args$x$lower[rows], x$lower.predict)
    expect_identical(result$args$x$args.backtransf, list(mean = 2))
    expect_equal(tail(result$drawn$col.forest$eff, n)[!rows], pnorm(x$TE, mean = 2))
    expect_true(all(tail(result$drawn$col.forest$col.circle, n)[!rows] == "orange"))
    expect_true(all(tail(result$drawn$col.forest$col.circle.lines, n)[!rows] == "purple"))
    expect_length(result$warnings, 0)
  }
})

test_that("older sequential objects remain plottable without new Q fields or row mapping", {
  for (constructor in list(metacum, metainf)) {
    x <- constructor(sequential_review_fixture(), pooled = "random", prediction = TRUE)
    x[c("Q", "df.Q", "pval.Q", "df.Q.pooled", "pval.Q.pooled")] <- NULL
    x$x$data$.order <- NULL
    for (overall in c(FALSE, TRUE)) {
      result <- sequential_review_draw(x, overall = overall,
                                       print = list(Q = TRUE, pval.Q = TRUE))
      expect_length(result$args$x$Q, length(result$args$x$TE))
      expect_true(all(is.na(result$args$x$Q)))
      expect_length(result$warnings, 0)
    }
  }
})

test_that("named numeric additional columns use statistical formatting without changing characters", {
  dat <- data.frame(TE = c(.1, .2, .3), se = .2,
                    Q = c(1, 2, NA), pval.Q = c(.1, .001, NA),
                    tau2 = c(1, 4, NA), tau = c(1, 2, NA), I2 = c(0, 1, NA))
  for (characters in c(FALSE, TRUE)) {
    if (characters)
      dat[c("Q", "pval.Q", "tau2", "tau", "I2")] <-
        lapply(dat[c("Q", "pval.Q", "tau2", "tau", "I2")], as.character)
    ma <- metagen(TE, se, data = dat, method.tau = "DL", prediction = FALSE)
    for (scientific in c(FALSE, TRUE)) {
      result <- sequential_review_draw(
        ma, leftcols = c("studlab", "Q", "pval.Q", "tau2", "tau", "I2"),
        rightcols = FALSE, digits = list(Q = 1, pval.Q = 3, tau2 = 2, tau = 2, I2 = 1),
        scientific.pval = scientific, lab.NA = "missing")
      if (characters) {
        expected <- lapply(dat[c("Q", "pval.Q", "tau2", "tau", "I2")],
                           function(z) replace(z, is.na(z), ""))
      }
      else
        expected <- list(
          Q = meta:::formatN(dat$Q, digits = 1, lab.NA = "missing"),
          pval.Q = meta:::formatPT(dat$pval.Q, digits = 3, scientific = scientific,
                                  lab.NA = "missing"),
          tau2 = meta:::formatPT(dat$tau2, digits = 2, lab.NA = "missing"),
          tau = meta:::formatPT(dat$tau, digits = 2, lab.NA = "missing"),
          I2 = meta:::percent_label(dat$I2, "", 1, meta:::formatN, lab.NA = "missing"))
      for (field in names(expected))
        expect_equal(tail(result$labels[[paste0("col.", field)]], 3),
                     trimws(expected[[field]]), info = field)
    }
  }
})

test_that("leave-one-out forest plots honour explicit prediction overrides", {
  for (inherited in c(FALSE, TRUE)) {
    x <- metainf(sequential_review_fixture(), pooled = "random", prediction = inherited)
    result <- sequential_review_draw(x, prediction = !inherited)
    expect_identical(any(result$args$type.study == "predict"), !inherited)
    expect_length(result$args$x$TE, length(x$TE) * if (inherited) 1L else 2L)
  }
})

test_that("prediction rows interleave study-specific types and colours", {
  x <- metacum(sequential_review_fixture(), pooled = "random", prediction = TRUE)
  types <- rep(c("square", "circle", "diamond"), 2)
  colours <- rep(c("red", "blue", "green"), 2)
  supplied <- NULL
  testthat::local_mocked_bindings(
    forest.meta = function(...) {
      supplied <<- list(...)
      invisible(NULL)
    }, .package = "meta")
  forest(x, type = types, col = list(bg = colours, border = colours,
                                    bg.predict = "orange", border.predict = "purple"))
  expect_identical(supplied$type.study, as.vector(rbind(types, "predict")))
  expect_identical(supplied$col$square, as.vector(rbind(colours, "orange")))
  expect_length(supplied$col$square.lines, 2 * length(x$TE))
})
