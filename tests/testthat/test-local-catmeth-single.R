local_single_cc <- function(type = "prop", ...) {
  defaults <- list(event = c(0, 3, 7), method = "Inverse", incr = .5,
                   method.incr = "only0", method.ci = "NAsm",
                   method.tau = "DL", common = TRUE, random = TRUE)
  if (type == "prop") {
    defaults$n <- rep(10, 3)
    defaults$sm <- "PLOGIT"
  }
  else {
    defaults$time <- rep(100, 3)
    defaults$sm <- "IRLN"
  }
  do.call(if (type == "prop") metaprop else metarate,
          modifyList(defaults, list(...), keep.null = TRUE))
}

local_single_cc_text <- function(x, ..., forest = FALSE, backtransf = TRUE,
                                 normalize = TRUE) {
  before <- serialize(x, NULL)
  if (forest)
    text <- meta:::catmeth(
      x, common = x$common, random = x$random, prediction = FALSE,
      overall = x$overall, overall.hetstat = FALSE,
      func.transf = NULL, backtransf = backtransf, func.backtransf = NULL,
      big.mark = "", digits = 2, digits.tau = 2,
      text.tau = "tau", text.tau2 = "tau^2", text.I2 = "I^2", forest = TRUE)
  else
    text <- capture.output(print(x, details.methods = TRUE,
                                 backtransf = backtransf, ...))
  expect_identical(serialize(x, NULL), before)
  text <- paste(text, collapse = "\n")
  if (normalize) trimws(gsub("[[:space:]]+", " ", text)) else text
}

test_that("single-outcome corrections describe the quantities actually corrected", {
  for (type in c("prop", "rate")) {
    for (sm in if (type == "prop") c("PLOGIT", "PLN", "PRAW") else c("IR", "IRLN")) {
      x <- local_single_cc(type, sm = sm)
      for (forest in c(FALSE, TRUE)) {
        text <- local_single_cc_text(x, forest = forest)
        expect_match(text, paste0("correction of 0.5 ", switch(sm,
          PLOGIT = "to event and non-event counts",
          PLN = "to event counts and sample sizes",
          PRAW = "to event and non-event counts for standard errors and weights",
          "to event counts")), fixed = TRUE)
        expect_match(text, if (type == "prop") "in studies with zero or all events"
                     else "in studies with zero event counts", fixed = TRUE)
      }
    }
  }
})

test_that("if0all describes correction of all studies including non-boundary studies", {
  withr::local_options(width = 55)
  for (type in c("prop", "rate")) {
    for (rule in c("only0", "if0all", "all")) {
      x <- local_single_cc(type, method.incr = rule)
      text <- local_single_cc_text(x)
      expect_match(text, if (rule == "only0") {
        if (type == "prop") "in studies with zero or all events" else
          "in studies with zero event counts"
      } else "in all studies", fixed = TRUE)
      expect_equal(x$incr.event, if (rule == "only0") c(.5, 0, 0) else rep(.5, 3))
    }
    for (rule in c("only0", "if0all")) {
      x <- local_single_cc(type, event = c(1, 3, 7), method.incr = rule)
      expect_false(grepl("Continuity correction of", local_single_cc_text(x), fixed = TRUE))
    }
    x <- local_single_cc(type, event = c(1, 3, 7), method.incr = "all")
    expect_match(local_single_cc_text(x), "in all studies", fixed = TRUE)
  }
  x <- local_single_cc(event = c(10, 3, 7), method.incr = "if0all")
  expect_match(local_single_cc_text(x), "in all studies", fixed = TRUE)
  expect_equal(x$incr.event, rep(.5, 3))
})

test_that("transformations that ignore increments never claim an additive correction", {
  for (type in c("prop", "rate")) {
    for (sm in if (type == "prop") c("PAS", "PFT") else c("IRS", "IRFT")) {
      for (rule in c("only0", "if0all", "all", "user")) {
        x <- local_single_cc(type, sm = sm, method.incr = rule)
        for (forest in c(FALSE, TRUE)) {
          text <- local_single_cc_text(x, forest = forest)
          expect_false(grepl("Continuity correction of|User-defined continuity correction", text))
          expect_match(text, "- No continuity correction", fixed = TRUE)
        }
        uncorrected <- update(x, incr = 0)
        expect_equal(x$TE, uncorrected$TE)
        expect_equal(x$seTE, uncorrected$seTE)
      }
    }
  }
})

test_that("actual increments determine whether single-outcome corrections are reported", {
  for (type in c("prop", "rate")) {
    for (keep in c(FALSE, TRUE)) {
      for (args in list(list(incr = 0), list(incr = c(0, .5, .5)),
                       list(subset = 2:3), list(event = c(NA, 3, 7)))) {
        x <- suppressWarnings(do.call(local_single_cc,
          c(list(type = type, keepdata = keep), args)))
        text <- local_single_cc_text(x)
        expect_identical(grepl("- No continuity correction", text, fixed = TRUE),
                         any(x$event == 0, na.rm = TRUE))
        expect_false(grepl("Continuity correction of", text, fixed = TRUE))
      }
      x <- local_single_cc(type, method.incr = "user", incr = c(.25, .5, .75),
                           keepdata = keep)
      expect_match(local_single_cc_text(x), "User-defined continuity correction", fixed = TRUE)
      x <- local_single_cc(type, method.incr = "all", incr = c(.25, .5, .75),
                           keepdata = keep)
      expect_match(local_single_cc_text(x), "correction of {0.25, 0.5, 0.75}", fixed = TRUE)
    }
  }
})

test_that("single-outcome no-correction statements require a zero-event study", {
  for (type in c("prop", "rate")) {
    for (sm in if (type == "prop") c("PLOGIT", "PLN", "PRAW", "PAS", "PFT") else
               c("IR", "IRLN", "IRS", "IRFT")) {
      x <- local_single_cc(type, sm = sm, event = c(1, 3, 7))
      for (forest in c(FALSE, TRUE))
        expect_false(grepl("No continuity correction",
                           local_single_cc_text(x, forest = forest), fixed = TRUE))
    }
  }
})

test_that("excluded boundary studies are distinguished from pooled corrections", {
  for (type in c("prop", "rate")) {
    x <- local_single_cc(type, exclude = 1)
    text <- local_single_cc_text(x)
    expect_match(text, "(individual study results)", fixed = TRUE)
    expect_false(grepl("random-effects results", text, fixed = TRUE))
    x <- local_single_cc(type, exclude = 1, method.incr = "if0all")
    text <- local_single_cc_text(x)
    expect_match(text, "in all studies", fixed = TRUE)
    expect_false(grepl("(individual study results)", text, fixed = TRUE))
    x <- local_single_cc(type, exclude = 1,
                         method.ci = if (type == "prop") "CP" else "Poisson")
    expect_match(local_single_cc_text(x), "- No continuity correction", fixed = TRUE)
    expect_match(local_single_cc_text(x, backtransf = FALSE),
                 "(individual study results)", fixed = TRUE)
  }
})

test_that("single-outcome scope starts a new line after the study-selection phrase", {
  for (type in c("prop", "rate")) {
    x <- local_single_cc(type, exclude = 1)
    where <- if (type == "prop") "in studies with zero or all events" else
      "in studies with zero event counts"
    for (forest in c(FALSE, TRUE)) {
      text <- local_single_cc_text(x, forest = forest, normalize = FALSE)
      expect_match(text, paste0(if (forest) " " else "\n  ", where,
                                "\n  (individual study results)"),
                   fixed = TRUE)
    }
  }
})

test_that("pooled single-outcome corrections wrap consistently within each output type", {
  for (width in c(55, 120)) {
    withr::local_options(width = width)
    for (type in c("prop", "rate")) {
      x <- local_single_cc(type, method.ci = if (type == "prop") "CP" else "Poisson")
      where <- if (type == "prop") "in studies with zero or all events" else
        "in studies with zero event counts"
      for (forest in c(FALSE, TRUE)) {
        text <- local_single_cc_text(x, forest = forest, normalize = FALSE)
        expect_match(text, paste0(if (forest) " " else "\n  ", where,
                                  "\n  (common-effect and random-effects results)"),
                     fixed = TRUE)
      }
    }
  }
})

test_that("CI-specific corrections are not contradicted by a global no-correction claim", {
  for (ci in c("WSCC", "SACC")) {
    x <- local_single_cc(method.ci = ci, incr = 0)
    text <- local_single_cc_text(summary(x))
    expect_match(text, "with continuity correction", fixed = TRUE)
    expect_false(grepl("- No continuity correction", text, fixed = TRUE))
  }
})

test_that("merged single rates retain model-specific increments and user corrections", {
  x <- local_single_cc("rate", random = FALSE, method.incr = "all")
  y <- local_single_cc("rate", common = FALSE, method.incr = "all", incr = 1)
  merged <- metamerge(x, y)
  text <- local_single_cc_text(merged, random = FALSE)
  expect_match(text, "correction of 0.5 to event counts", fixed = TRUE)
  expect_false(grepl("correction of 1", text, fixed = TRUE))
  expect_false(grepl("correction of {", text, fixed = TRUE))
  text <- local_single_cc_text(merged)
  expect_match(text, "correction of 1 to event counts", fixed = TRUE)
  expect_match(text, "(random-effects results)", fixed = TRUE)
  expect_s3_class(as.data.frame(merged), "data.frame")
  expect_false(".cc" %in% names(as.data.frame(merged)))

  y <- local_single_cc("rate", method.incr = "user", incr = .25)
  merged <- metamerge(x, y)
  text <- local_single_cc_text(merged)
  expect_match(text, "correction of 0.5 to event counts", fixed = TRUE)
  expect_match(text, "User-defined continuity correction", fixed = TRUE)
  merged <- metamerge(merged, local_single_cc("rate", incr = .75))
  expect_match(local_single_cc_text(merged), "correction of 0.75 to event counts", fixed = TRUE)
})

test_that("forest sorting preserves single-outcome correction eligibility", {
  original <- meta:::text_cc_single
  seen <- character()
  local_mocked_bindings(text_cc_single = function(...) {
    text <- original(...)
    seen <<- c(seen, text)
    text
  }, .package = "meta")
  grDevices::pdf(NULL)
  withr::defer(grDevices::dev.off())
  for (type in c("prop", "rate")) {
    for (keep in c(FALSE, TRUE)) {
      x <- suppressWarnings(local_single_cc(type, event = c(0, NA, 7), keepdata = keep))
      for (all in c(FALSE, TRUE)) {
        seen <- character()
        expect_silent(forest(x, sortvar = c(2, 1, 3), allstudies = all))
        expect_gt(length(seen), 0)
        expect_true(all(grepl("correction of 0.5", seen, fixed = TRUE)))
      }
    }
  }
})

test_that("single-outcome GLMM correction descriptions follow study presentation", {
  for (type in c("prop", "rate")) {
    args <- list(type = type, event = c(0, 3, 7, 9), method = "GLMM",
                 method.tau = "ML", warn = FALSE)
    args[[if (type == "prop") "n" else "time"]] <- rep(100, 4)
    x <- do.call(local_single_cc, args)
    for (flags in list(list(), list(common = FALSE), list(random = FALSE))) {
      text <- do.call(local_single_cc_text, c(list(x = x), flags))
      expect_match(text, "(individual study results)", fixed = TRUE)
      expect_false(grepl("random-effects results", text, fixed = TRUE))
      expect_false(grepl("No continuity correction", text, fixed = TRUE))
    }
    x <- update(x, method.ci = if (type == "prop") "CP" else "Poisson")
    for (forest in c(FALSE, TRUE))
      expect_false(grepl("continuity correction",
                         local_single_cc_text(x, forest = forest), ignore.case = TRUE))
    expect_match(local_single_cc_text(x, backtransf = FALSE),
                 "(individual study results)", fixed = TRUE)
    meth <- meta:::gm(x)$meth
    meth$row <- seq_len(nrow(meth))
    text <- meta:::text_cc_single(x, meth, meta:::cc_data(x), common = TRUE, random = TRUE,
                                  individual = FALSE, backtransf = FALSE)
    expect_false(grepl("continuity correction|individual study results", text,
                       ignore.case = TRUE))
    uncorrected <- update(x, incr = 0, method.ci = "NAsm")
    for (forest in c(FALSE, TRUE))
      expect_false(grepl("continuity correction",
                         local_single_cc_text(uncorrected, forest = forest),
                         ignore.case = TRUE))
    values <- c("TE.common", "seTE.common", "TE.random", "seTE.random", "tau2")
    expect_equal(uncorrected[values], x[values])
  }
})

test_that("default and NAsm proportion GLMMs differ only in study correction details", {
  default <- metaprop(0:5, 100:105)
  nasm <- update(default, method.ci = "NAsm")
  values <- c("TE.common", "seTE.common", "TE.random", "seTE.random", "tau2")
  expect_equal(default[values], nasm[values])
  for (forest in c(FALSE, TRUE)) {
    expect_false(grepl("continuity correction",
                       local_single_cc_text(default, forest = forest), ignore.case = TRUE))
    text <- local_single_cc_text(nasm, forest = forest)
    expect_match(text, "Continuity correction of 0.5 to event and non-event counts",
                 fixed = TRUE)
    expect_match(text, "(individual study results)", fixed = TRUE)
    expect_false(grepl("No continuity correction", text, fixed = TRUE))
  }
})

test_that("cumulative and influence inverse-variance results report single-outcome corrections", {
  for (type in c("prop", "rate")) {
    x <- local_single_cc(type, method.incr = "if0all")
    for (result in list(metacum(x), metainf(x))) {
      text <- local_single_cc_text(result)
      expect_match(text, "in all studies", fixed = TRUE)
      expect_false(grepl("individual study", text, fixed = TRUE))
    }
  }
})
