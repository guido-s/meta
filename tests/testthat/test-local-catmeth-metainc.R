local_inc_cc <- function(...) {
  args <- modifyList(
    list(event.e = c(0, 3, 5), time.e = c(40, 50, 60),
         event.c = c(2, 4, 6), time.c = c(60, 70, 80),
         sm = "IRR", method = "MH", common = TRUE, random = TRUE,
         incr = .5, method.incr = "only0", method.tau = "DL"),
    list(...), keep.null = TRUE)
  do.call(metainc, args)
}

local_inc_cc_text <- function(x, ..., forest = FALSE, normalize = TRUE) {
  before <- serialize(x, NULL)
  if (forest)
    text <- meta:::catmeth(
      x, common = x$common, random = x$random, prediction = FALSE,
      overall = x$overall, overall.hetstat = FALSE,
      func.transf = NULL, backtransf = TRUE, func.backtransf = NULL,
      big.mark = "", digits = 2, digits.tau = 2,
      text.tau = "tau", text.tau2 = "tau^2", text.I2 = "I^2", forest = TRUE)
  else
    text <- capture.output(print(x, details.methods = TRUE, ...))
  expect_identical(serialize(x, NULL), before)
  text <- paste(text, collapse = "\n")
  if (normalize) trimws(gsub("[[:space:]]+", " ", text)) else text
}

test_that("incidence corrections distinguish MH pooling and corrected study results", {
  for (sm in c("IRR", "VE", "IRD")) {
    for (random in c(FALSE, TRUE)) {
      x <- local_inc_cc(sm = sm, random = random)
      for (forest in c(FALSE, TRUE)) {
        text <- local_inc_cc_text(x, forest = forest)
        expect_match(text, "No continuity correction for the Mantel-Haenszel method",
                     fixed = TRUE)
        expect_match(text, "Continuity correction of 0.5 to event counts", fixed = TRUE)
        expect_identical(grepl("for standard errors and weights", text, fixed = TRUE),
                         sm == "IRD")
        expect_match(text, "in studies with zero event counts", fixed = TRUE)
        expect_match(text, if (random)
                     "(individual study and random-effects results)" else
                     "(individual study results)", fixed = TRUE)
        expect_false(grepl("per cell|group sample sizes", text))
      }
      if (sm == "IRD") {
        expect_equal(x$TE, x$event.e / x$time.e - x$event.c / x$time.c)
        expect_equal(x$seTE[1], sqrt(.5 / 40^2 + 2.5 / 60^2))
      }
      else
        expect_equal(x$TE[1], log((.5 / 40) / (2.5 / 60)))
      uncorrected <- update(x, incr = 0)
      expect_equal(x$TE.common, uncorrected$TE.common)
      expect_equal(x$seTE.common, uncorrected$seTE.common)
    }
  }
})

test_that("incidence no-correction statements require a zero-event study", {
  for (sm in c("IRR", "VE", "IRD", "IRSD")) {
    for (args in list(list(incr = 0), list(event.e = c(1, 3, 5)),
                     list(subset = 2:3), list(event.e = c(NA, 3, 5)))) {
      x <- suppressWarnings(do.call(local_inc_cc,
                                   c(list(sm = sm, method = if (sm == "IRSD")
                                     "Inverse" else "MH"), args)))
      for (forest in c(FALSE, TRUE)) {
        text <- local_inc_cc_text(x, forest = forest)
        zero.events <- any(x$event.e == 0 | x$event.c == 0, na.rm = TRUE)
        expect_identical(grepl("- No continuity correction", text, fixed = TRUE),
                         zero.events)
        expect_false(grepl("No continuity correction for the Mantel-Haenszel", text,
                           fixed = TRUE))
        expect_false(grepl("Continuity correction of", text, fixed = TRUE))
        if (zero.events)
          expect_length(gregexpr("No continuity correction", text, fixed = TRUE)[[1]], 1)
      }
    }
  }
})

test_that("incidence correction scope follows displayed methods and excluded studies", {
  x <- local_inc_cc(exclude = 1)
  text <- local_inc_cc_text(x)
  expect_match(text, "(individual study results)", fixed = TRUE)
  expect_false(grepl("random-effects results", text, fixed = TRUE))
  for (args in list(list(common = FALSE), list(overall = FALSE),
                   list(common = FALSE, random = FALSE))) {
    text <- do.call(local_inc_cc_text, c(list(x = local_inc_cc()), args))
    expect_false(grepl("for the Mantel-Haenszel method", text, fixed = TRUE))
  }
  x <- local_inc_cc(method = "Inverse")
  text <- local_inc_cc_text(x)
  expect_match(text, "0.5 to event counts", fixed = TRUE)
  expect_false(grepl("for the Mantel-Haenszel method|individual study results", text))
  x <- local_inc_cc(event.e = 0, time.e = 40, event.c = 2, time.c = 60)
  text <- local_inc_cc_text(x)
  expect_match(text, "0.5 to event counts", fixed = TRUE)
  expect_false(grepl("for the Mantel-Haenszel method", text, fixed = TRUE))
})

test_that("incidence scope starts a new line after the study-selection phrase", {
  withr::local_options(width = 55)
  for (rule in c("only0", "all", "if0all")) {
    x <- local_inc_cc(method.incr = rule)
    where <- if (rule == "only0") "in studies with zero event counts" else
      "in all studies"
    for (forest in c(FALSE, TRUE)) {
      text <- local_inc_cc_text(x, forest = forest, normalize = FALSE)
      expect_match(text, paste0(if (forest) " " else "\n  ", where,
                                "\n  (individual study and random-effects results)"),
                   fixed = TRUE)
    }
    if (rule != "only0")
      expect_true(all(x$incr.e > 0))
  }
  x <- local_inc_cc(event.e = c(1, 3, 5), method.incr = "if0all")
  expect_false(grepl("Continuity correction of", local_inc_cc_text(x), fixed = TRUE))
})

test_that("incidence user-defined and varying corrections report actual increments", {
  for (keep in c(FALSE, TRUE)) {
    for (increment in c(0, .25)) {
      x <- suppressWarnings(local_inc_cc(
        method.incr = "user", incr.e = rep(increment, 3),
        incr.c = rep(increment, 3), keepdata = keep))
      text <- local_inc_cc_text(x)
      expect_identical(grepl("User-defined continuity correction", text, fixed = TRUE),
                       increment > 0)
    }
    x <- local_inc_cc(incr = c(.25, .5, .75), method.incr = "all",
                      incr.e = NULL, incr.c = NULL, keepdata = keep)
    expect_match(local_inc_cc_text(x), "correction of {0.25, 0.5, 0.75} to event counts",
                 fixed = TRUE)
    x <- suppressWarnings(local_inc_cc(
      method.incr = "user", incr.e = c(.25, .5, .75), incr.c = c(.75, .5, .25),
      subset = 2:3, keepdata = keep))
    expect_match(local_inc_cc_text(x), "User-defined continuity correction", fixed = TRUE)
  }
})

test_that("merged incidence analyses preserve model-specific correction amounts", {
  for (method in c("MH", "Inverse")) {
    x <- local_inc_cc(method = method)
    merged <- metamerge(x, update(x, incr = .25))
    text <- local_inc_cc_text(merged)
    expect_match(text, "correction of 0.5 to event counts", fixed = TRUE)
    expect_match(text, "correction of 0.25 to event counts", fixed = TRUE)
    expect_s3_class(as.data.frame(merged), "data.frame")
    expect_false(".cc" %in% names(as.data.frame(merged)))
  }
})

test_that("merged incidence corrections retain their original scope and exclusions", {
  x <- local_inc_cc(incr = 0, random = FALSE)
  merged <- metamerge(x, update(x, incr = .25))
  text <- local_inc_cc_text(merged)
  expect_match(text, "- No continuity correction", fixed = TRUE)
  expect_false(grepl("Continuity correction of", text, fixed = TRUE))
  expect_identical(merged$TE, x$TE)

  x <- local_inc_cc(exclude = 1)
  merged <- metamerge(x, update(x, exclude = integer(0)))
  text <- local_inc_cc_text(merged)
  expect_match(text, "(individual study and random-effects results)", fixed = TRUE)

  x <- suppressWarnings(local_inc_cc(
    method = "Inverse", method.incr = "user", incr.e = rep(0, 3), incr.c = rep(0, 3)))
  y <- suppressWarnings(update(x, incr.e = rep(.25, 3), incr.c = rep(.25, 3)))
  merged <- metamerge(x, y, keep.w = FALSE)
  text <- local_inc_cc_text(merged)
  expect_match(text, "User-defined continuity correction", fixed = TRUE)
  expect_match(text, "(common-effect and random-effects results)", fixed = TRUE)
  expect_false(grepl("- No continuity correction", text, fixed = TRUE))
  expect_identical(merged$TE, x$TE)

  merged <- metamerge(merged, local_inc_cc(method = "Inverse", incr = .75))
  text <- local_inc_cc_text(merged, common = FALSE)
  expect_match(text, "User-defined continuity correction", fixed = TRUE)
  expect_match(text, "0.75 to event counts", fixed = TRUE)
})

test_that("merged incidence metadata does not interfere with forest or generic results", {
  x <- local_inc_cc(method = "Inverse")
  merged <- metamerge(x, update(x, incr = .25))
  grDevices::pdf(NULL)
  tryCatch(expect_silent(forest(merged, sortvar = 3:1)),
           finally = grDevices::dev.off())
  generic <- metagen(x$TE, x$seTE, sm = "IRR", method.tau = "DL",
                     data = x$data, keepdata = TRUE)
  merged <- metamerge(merged, generic)
  expect_match(local_inc_cc_text(merged), "0.25 to event counts", fixed = TRUE)
  merged$.cc <- NULL
  expect_type(local_inc_cc_text(merged), "character")
})

test_that("forest sorting preserves incidence correction eligibility", {
  original <- meta:::text_cc_metainc
  seen <- character()
  local_mocked_bindings(
    text_cc_metainc = function(...) {
      text <- original(...)
      seen <<- c(seen, text)
      text
    }, .package = "meta")
  grDevices::pdf(NULL)
  withr::defer(grDevices::dev.off())
  for (keep in c(FALSE, TRUE)) {
    x <- suppressWarnings(local_inc_cc(event.e = c(0, NA, 5), keepdata = keep))
    y <- suppressWarnings(local_inc_cc(event.e = c(0, NA, 5), keepdata = keep,
                                       incr = .25))
    for (result in list(x, metamerge(x, y))) {
      for (all in c(FALSE, TRUE)) {
        seen <- character()
        expect_silent(forest(result, sortvar = c(2, 1, 3), allstudies = all))
        expect_gt(length(seen), 0)
        expect_true(all(grepl("correction of 0.5 to event counts", seen, fixed = TRUE)))
      }
    }
  }
})

test_that("incidence GLMM corrections concern individual results only", {
  for (rule in c("only0", "all", "if0all")) {
    x <- local_inc_cc(event.e = c(0, 8, 12, 15), time.e = c(40, 70, 100, 150),
                      event.c = c(2, 10, 9, 20), time.c = c(50, 80, 110, 160),
                      method = "GLMM", model.glmm = "UM.FS", method.tau = "ML",
                      method.incr = rule)
    for (args in list(list(), list(common = FALSE), list(random = FALSE))) {
      text <- do.call(local_inc_cc_text, c(list(x = x), args))
      expect_match(text, "0.5 to event counts", fixed = TRUE)
      expect_match(text, "(individual study results)", fixed = TRUE)
      expect_false(grepl("random-effects results", text, fixed = TRUE))
      expect_false(grepl("No continuity correction", text, fixed = TRUE))
    }
    if (rule != "only0")
      expect_match(local_inc_cc_text(x), "in all studies", fixed = TRUE)
  }
  uncorrected <- update(x, incr = 0)
  for (forest in c(FALSE, TRUE))
    expect_false(grepl("continuity correction",
                       local_inc_cc_text(uncorrected, forest = forest), ignore.case = TRUE))
  values <- c("TE.common", "seTE.common", "TE.random", "seTE.random", "tau2")
  expect_equal(uncorrected[values], x[values])
})

test_that("Cochran reporting follows corrected study effects rather than MH rules", {
  x <- local_inc_cc(method = "Cochran", random = FALSE)
  text <- local_inc_cc_text(x)
  expect_equal(x$TE.common, weighted.mean(x$TE, x$w.common))
  expect_false(isTRUE(all.equal(x$TE.common, update(x, incr = 0)$TE.common)))
  expect_match(text, "0.5 to event counts", fixed = TRUE)
  expect_false(grepl("for the Mantel-Haenszel method|individual study results", text))
})

test_that("cumulative and influence incidence results describe pooling corrections", {
  x <- local_inc_cc()
  for (pooled in c("common", "random")) {
    for (result in list(metacum(x, pooled = pooled), metainf(x, pooled = pooled))) {
      text <- local_inc_cc_text(result)
      if (pooled == "common") {
        expect_match(text, "- No continuity correction", fixed = TRUE)
        expect_false(grepl("Continuity correction of", text, fixed = TRUE))
      }
      else {
        expect_match(text, "0.5 to event counts", fixed = TRUE)
        expect_false(grepl("individual study", text, fixed = TRUE))
      }
    }
  }
})
