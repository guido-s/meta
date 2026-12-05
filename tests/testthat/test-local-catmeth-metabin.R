local_cc_text <- function(x, ..., forest = FALSE, normalize = TRUE) {
  before <- serialize(x, NULL)
  if (forest) {
    text <- meta:::catmeth(
      x, common = x$common, random = x$random, prediction = FALSE,
      overall = x$overall, overall.hetstat = FALSE,
      func.transf = NULL, backtransf = TRUE, func.backtransf = NULL,
      big.mark = "", digits = 2, digits.tau = 2,
      text.tau = "tau", text.tau2 = "tau^2", text.I2 = "I^2",
      forest = TRUE
    )
  }
  else
    text <- capture.output(print(x, details.methods = TRUE, ...))
  expect_identical(serialize(x, NULL), before)
  if (!normalize)
    return(paste(text, collapse = "\n"))
  trimws(gsub("[[:space:]]+", " ", paste(text, collapse = " ")))
}

local_cc_metabin <- function(...) {
  args <- modifyList(
    list(event.e = c(0, 0, 0), n.e = rep(40, 3),
         event.c = c(2, 4, 6), n.c = rep(40, 3),
         sm = "RR", method = "MH", common = TRUE, random = TRUE,
         MH.exact = TRUE, RR.Cochrane = FALSE, incr = 0.5,
          method.incr = "only0", method.tau = "DL", warn = FALSE),
    list(...)
  )
  do.call(metabin, args)
}

test_that("MH RR reporting distinguishes study corrections from MH policy", {
  for (cochrane in c(FALSE, TRUE)) {
    for (random in c(FALSE, TRUE)) {
      x <- local_cc_metabin(RR.Cochrane = cochrane, random = random)
      text <- local_cc_text(x)
      expect_match(text, "- Mantel-Haenszel method", fixed = TRUE)
      expect_false(grepl("Exact Mantel-Haenszel", text, fixed = TRUE))
      expect_match(text,
                   "- No continuity correction for the Mantel-Haenszel method",
                   fixed = TRUE)
      expect_match(text,
                   if (cochrane) "0.5 per cell" else
                     "0.5 to event counts and group sample sizes",
                   fixed = TRUE)
      expect_match(text, "in studies with zero cell frequencies", fixed = TRUE)
      expect_match(text,
                   if (random)
                      "(individual study and random-effects results)"
                    else "(individual study results)",
                   fixed = TRUE)
      # RR.Cochrane changes study denominators, not correction-free MH pooling.
      expect_equal(x$TE, log(0.5 / (c(2, 4, 6) + 0.5)))
    }
  }
})

test_that("a single printed RR study has no MH policy line", {
  for (cochrane in c(FALSE, TRUE)) {
    for (random in c(FALSE, TRUE)) {
      x <- local_cc_metabin(event.e = 0, n.e = 40,
                            event.c = 2, n.c = 40,
                            RR.Cochrane = cochrane, random = random)
      expect_false(x$overall)
      text <- local_cc_text(x)
      expect_match(text,
                   if (cochrane) "0.5 per cell" else
                     "0.5 to event counts and group sample sizes",
                   fixed = TRUE)
      expect_false(grepl("for the Mantel-Haenszel method", text, fixed = TRUE))
      expect_false(grepl("Exact Mantel-Haenszel", text, fixed = TRUE))
    }
  }
})

test_that("corrected MH RR descriptions are combined only for matching conventions", {
  for (cochrane in c(FALSE, TRUE)) {
    for (random in c(FALSE, TRUE)) {
      x <- local_cc_metabin(MH.exact = FALSE,
                            RR.Cochrane = cochrane, random = random)
      text <- local_cc_text(x)
      if (cochrane) {
        expect_match(text, "0.5 per cell in studies with zero cell frequencies",
                     fixed = TRUE)
        expect_length(gregexpr("Continuity correction of", text, fixed = TRUE)[[1]], 1)
        expect_false(grepl("for the Mantel-Haenszel method", text, fixed = TRUE))
      }
      else
        expect_match(text, "0.5 per cell for the Mantel-Haenszel method",
                     fixed = TRUE)
      expect_false(grepl("No continuity correction for the Mantel-Haenszel",
                          text, fixed = TRUE))
      if (!cochrane)
        expect_match(text, "0.5 to event counts and group sample sizes",
                     fixed = TRUE)
    }
  }
})

test_that("OR DOR and RD describe the cells receiving the correction", {
  for (sm in c("OR", "DOR", "RD")) {
    x <- local_cc_metabin(sm = sm)
    text <- local_cc_text(x)
    expect_match(text,
                 if (sm == "RD")
                   "0.5 per cell for standard errors and weights"
                 else "0.5 per cell",
                 fixed = TRUE)
    expect_false(grepl("to event counts and group sample sizes", text,
                        fixed = TRUE))
    expect_false(grepl("Exact Mantel-Haenszel", text, fixed = TRUE))
  }
})

test_that("single-study variance corrections describe the standard error without weights", {
  fits <- list(
    metabin(7, 91, 0, 60, sm = "RD", method = "MH", MH.exact = TRUE),
    metainc(7, 91, 0, 60, sm = "IRD", method = "MH"),
    metaprop(0, 10, sm = "PRAW", method = "Inverse", method.ci = "NAsm"))
  for (x in fits) {
    for (forest in c(FALSE, TRUE)) {
      text <- local_cc_text(x, forest = forest)
      expect_match(text, "for standard error", fixed = TRUE)
      expect_false(grepl("for standard errors|weights", text))
    }
  }
  expect_match(local_cc_text(fits[[1]]),
               "Continuity correction of 0.5 per cell for standard error", fixed = TRUE)
})

test_that("MH policy describes actual positive corrections on included studies", {
  cases <- list(
    list(incr = 0),
    list(event.e = c(1, 3, 5)),
    list(event.e = c(0, 3, 5), exclude = c(TRUE, FALSE, FALSE)),
    list(event.e = c(0, 3, 5), event.c = c(0, 4, 6)),
    list(event.e = c(0, 3, 5), subset = 2:3)
  )
  for (args in cases) {
    x <- do.call(local_cc_metabin, c(list(MH.exact = FALSE), args))
    text <- local_cc_text(x)
    if (any((x$event.e == 0 & x$event.c > 0) |
            (x$event.c == 0 & x$event.e > 0), na.rm = TRUE))
      expect_match(text,
                 if (!is.null(args$exclude))
                   "- No continuity correction for the Mantel-Haenszel method"
                 else "- No continuity correction",
                 fixed = TRUE)
    else
      expect_false(grepl("No continuity correction", text, fixed = TRUE))
    if (is.null(args$exclude))
      expect_false(grepl("No continuity correction for the Mantel-Haenszel", text,
                          fixed = TRUE))
    expect_false(grepl("0.5 per cell for the Mantel-Haenszel method", text,
                        fixed = TRUE))
  }
  for (rule in c("only0", "if0all")) {
    x <- local_cc_metabin(event.e = c(1, 3, 5), MH.exact = FALSE,
                          method.incr = rule)
    text <- local_cc_text(x)
    expect_false(grepl("Continuity correction of", text, fixed = TRUE))
  }
  x <- local_cc_metabin(event.e = c(1, 3, 5), MH.exact = FALSE,
                        method.incr = "all")
  text <- local_cc_text(x)
  expect_match(text, "0.5 per cell for the Mantel-Haenszel method", fixed = TRUE)
  expect_match(text, "in all studies", fixed = TRUE)
  expect_true(all(x$incr.e > 0))
})

test_that("no correction anywhere is described once without model restrictions", {
  for (measure in c("OR", "RR", "RD")) {
    for (exact in c(FALSE, TRUE)) {
      for (random in c(FALSE, TRUE)) {
        x <- local_cc_metabin(sm = measure, MH.exact = exact, random = random,
                              incr = 0)
        for (forest in c(FALSE, TRUE)) {
          text <- local_cc_text(x, forest = forest)
          expect_match(text, "- No continuity correction", fixed = TRUE)
          expect_false(grepl("No continuity correction for the Mantel-Haenszel", text,
                              fixed = TRUE))
          expect_false(grepl("Continuity correction of", text, fixed = TRUE))
          expect_length(gregexpr("No continuity correction", text, fixed = TRUE)[[1]], 1)
        }
      }
    }
  }
  x <- local_cc_metabin(event.e = c(1, 3, 5), MH.exact = FALSE)
  text <- local_cc_text(x)
  expect_false(grepl("No continuity correction", text, fixed = TRUE))
  expect_false(grepl("No continuity correction for the Mantel-Haenszel", text,
                      fixed = TRUE))
})

test_that("no-correction details are omitted when there are no zero-event studies", {
  for (measure in c("OR", "RR", "RD")) {
    for (args in list(list(event.e = c(1, 3, 5)),
                     list(event.e = 1, n.e = 20, event.c = 2, n.c = 20))) {
      x <- do.call(local_cc_metabin, c(list(sm = measure), args))
      for (forest in c(FALSE, TRUE))
        expect_false(grepl("No continuity correction",
                           local_cc_text(x, forest = forest), fixed = TRUE))
    }
  }
})

test_that("double-zero ratio studies do not trigger global no-correction details", {
  for (measure in c("OR", "DOR", "RR", "VE")) {
    cases <- list(
      list(event.e = 0, n.e = 10, event.c = 0, n.c = 10),
      list(event.e = c(0, 1, 2), event.c = c(0, 3, 4)),
      list(event.e = 0, n.e = 10, event.c = 0, n.c = 10,
           allstudies = TRUE, incr = 0))
    for (args in cases) {
      x <- do.call(local_cc_metabin, c(list(sm = measure), args))
      for (forest in c(FALSE, TRUE))
        expect_false(grepl("- No continuity correction",
                           local_cc_text(x, forest = forest), fixed = TRUE))
    }
    x <- local_cc_metabin(sm = measure, event.e = c(0, 1, 2),
                          event.c = c(2, 3, 4), incr = 0)
    for (forest in c(FALSE, TRUE))
      expect_match(local_cc_text(x, forest = forest), "- No continuity correction",
                   fixed = TRUE)
  }
})

test_that("method policy lines require a displayed common MH result", {
  x <- local_cc_metabin()
  for (args in list(list(common = FALSE, random = TRUE),
                    list(common = FALSE, random = FALSE),
                    list(overall = FALSE))) {
    text <- do.call(local_cc_text, c(list(x = x), args))
    expect_false(grepl("for the Mantel-Haenszel method", text, fixed = TRUE))
  }
  text <- local_cc_text(local_cc_metabin(method = "Inverse"))
  expect_false(grepl("for the Mantel-Haenszel method", text, fixed = TRUE))
})

test_that("non-numeric correction descriptions remain intact", {
  for (exact in c(FALSE, TRUE)) {
    x <- local_cc_metabin(MH.exact = exact, incr = "TACC")
    text <- local_cc_text(x)
    expect_match(text, "Treatment arm continuity correction", fixed = TRUE)
    expect_false(grepl("TACC per cell", text, fixed = TRUE))
    x <- metabin(c(0, 0, 0), rep(40, 3), c(2, 4, 6), rep(40, 3),
                 sm = "RR", method = "MH", MH.exact = exact,
                 method.incr = "user", method.tau = "DL", warn = FALSE,
                 incr.e = c(0.25, 0.5, 0.75),
                 incr.c = c(0.75, 0.5, 0.25))
    text <- local_cc_text(x)
    expect_match(text, "User-defined continuity correction", fixed = TRUE)
  }
})

test_that("forest method details preserve the correction convention and scope", {
  for (cochrane in c(FALSE, TRUE)) {
    for (random in c(FALSE, TRUE)) {
      x <- local_cc_metabin(RR.Cochrane = cochrane, random = random)
      text <- local_cc_text(x, forest = TRUE)
      expect_match(text,
                   "No continuity correction for the Mantel-Haenszel method",
                   fixed = TRUE)
      expect_match(text,
                   if (cochrane) "0.5 per cell" else
                     "0.5 to event counts and group sample sizes",
                   fixed = TRUE)
      expect_match(text,
                   if (random)
                      "(individual study and random-effects results)"
                    else "(individual study results)",
                   fixed = TRUE)
      expect_false(grepl("Exact Mantel-Haenszel", text, fixed = TRUE))
    }
  }
})

test_that("wrapped console details retain correction messages", {
  withr::local_options(width = 55)
  text <- local_cc_text(local_cc_metabin())
  expect_match(text, "0.5 to event counts and group sample sizes", fixed = TRUE)
  expect_match(text, "in studies with zero cell frequencies", fixed = TRUE)
  expect_match(text, "(individual study and random-effects results)",
               fixed = TRUE)
})

test_that("scope qualifiers start a new line after study-selection phrases", {
  for (width in c(55, 120)) {
    withr::local_options(width = width)
    for (rule in c("only0", "all", "if0all")) {
      for (random in c(FALSE, TRUE)) {
        x <- local_cc_metabin(method.incr = rule, random = random)
        where <- if (rule == "only0")
          "in studies with zero cell frequencies" else "in all studies"
        scope <- if (random)
          "(individual study and random-effects results)" else
            "(individual study results)"
        for (forest in c(FALSE, TRUE)) {
          text <- local_cc_text(x, forest = forest, normalize = FALSE)
          expect_match(text, paste0(if (forest) " " else "\n  ", where,
                                    "\n  ", scope), fixed = TRUE)
          expect_false(grepl(paste(where, scope), text, fixed = TRUE))
        }
      }
    }
  }
})

test_that("default RR metadata does not imply the MH per-cell convention", {
  x <- metabin(c(0, 1, 3), c(40, 50, 60), c(2, 4, 6), c(60, 70, 80),
               sm = "RR", method = "MH", MH.exact = FALSE,
               incr = 0.5, method.incr = "only0", method.tau = "DL")
  expect_false(x$RR.Cochrane)
  expect_equal(x$TE[1], log((0.5 / 40.5) / (2.5 / 60.5)))
  text <- local_cc_text(x)
  expect_match(text, "0.5 per cell for the Mantel-Haenszel method", fixed = TRUE)
  expect_match(text, "0.5 to event counts and group sample sizes", fixed = TRUE)
})

test_that("actual correction reporting does not depend on retaining original data", {
  for (keep in c(FALSE, TRUE)) {
    x <- local_cc_metabin(keepdata = keep)
    text <- local_cc_text(x)
    expect_match(text, "0.5 to event counts and group sample sizes", fixed = TRUE)
    expect_match(text, "No continuity correction for the Mantel-Haenszel method",
                 fixed = TRUE)
    for (increment in c(0, .25)) {
      x <- metabin(c(0, 3, 5), rep(40, 3), c(2, 4, 6), rep(40, 3),
                   sm = "OR", method = "MH", MH.exact = TRUE,
                   incr.e = rep(increment, 3), incr.c = rep(increment, 3),
                   keepdata = keep, method.tau = "DL", warn = FALSE)
      text <- local_cc_text(x)
      expect_identical(grepl("User-defined continuity correction", text, fixed = TRUE),
                        increment > 0)
    }
  }
})

test_that("excluded zero cells only contribute an individual-study correction description", {
  x <- local_cc_metabin(event.e = c(0, 3, 5), MH.exact = FALSE, exclude = 1)
  text <- local_cc_text(x)
  expect_match(text, "No continuity correction for the Mantel-Haenszel method",
               fixed = TRUE)
  expect_match(text, "(individual study results)", fixed = TRUE)
  expect_false(grepl("random-effects results", text, fixed = TRUE))
  x <- suppressWarnings(local_cc_metabin(event.e = c(0, 3, 0), MH.exact = FALSE,
                                         incr = c(.5, 0, .25), exclude = 1))
  text <- local_cc_text(x)
  expect_match(text, "0.25 per cell for the Mantel-Haenszel method", fixed = TRUE)
  expect_false(grepl("0.5 per cell for the Mantel-Haenszel method", text,
                      fixed = TRUE))
})

test_that("Peto and arcsine difference do not claim a continuity correction", {
  for (args in list(list(method = "Peto", sm = "OR"),
                     list(method = "Inverse", sm = "ASD"))) {
    x <- suppressWarnings(do.call(local_cc_metabin, args))
    for (forest in c(FALSE, TRUE)) {
      text <- local_cc_text(x, forest = forest)
      expect_false(grepl("continuity correction", text, ignore.case = TRUE))
      expect_false(grepl("for the Mantel-Haenszel method", text, fixed = TRUE))
    }
  }
})

test_that("identical per-cell corrections are reported once across result types", {
  for (measure in c("OR", "DOR", "RD", "RR")) {
    for (random in c(FALSE, TRUE)) {
      x <- local_cc_metabin(sm = measure, MH.exact = FALSE,
                            RR.Cochrane = TRUE, random = random)
      for (forest in c(FALSE, TRUE)) {
        text <- local_cc_text(x, forest = forest)
        expect_match(text, "Continuity correction of 0.5 per cell", fixed = TRUE)
        expect_length(gregexpr("Continuity correction of", text, fixed = TRUE)[[1]], 1)
        expect_false(grepl("for the Mantel-Haenszel method", text, fixed = TRUE))
        expect_false(grepl("(individual study", text, fixed = TRUE))
        if (measure == "RD")
          expect_match(text, "for standard errors and weights", fixed = TRUE)
      }
    }
  }
})

test_that("GLMM corrections describe individual study results, not pooling", {
  x <- metabin(c(0, 8, 12, 15), c(40, 70, 100, 150),
                c(2, 10, 9, 20), c(40, 70, 100, 150),
                sm = "OR", method = "GLMM", method.tau = "ML")
  for (flags in list(list(common = TRUE, random = TRUE),
                     list(common = FALSE, random = TRUE),
                     list(common = TRUE, random = FALSE))) {
    text <- do.call(local_cc_text, c(list(x = x), flags))
    expect_match(text, "Continuity correction of 0.5 per cell", fixed = TRUE)
    expect_match(text, "(individual study results)", fixed = TRUE)
    expect_false(grepl("random-effects results", text, fixed = TRUE))
    expect_false(grepl("results only)", text, fixed = TRUE))
  }
  text <- local_cc_text(x, forest = TRUE)
  expect_match(text, "(individual study results)", fixed = TRUE)
  uncorrected <- update(x, incr = 0)
  for (forest in c(FALSE, TRUE))
    expect_false(grepl("continuity correction",
                       local_cc_text(uncorrected, forest = forest), ignore.case = TRUE))
})

test_that("LRP corrections describe individual study results, not penalized fits", {
  skip_if_not_installed("brglm2")
  x <- metabin(c(0, 8, 12, 15), c(40, 70, 100, 150),
                c(2, 10, 9, 20), c(40, 70, 100, 150),
                sm = "OR", method = "LRP", method.tau = "DL")
  for (flags in list(list(common = TRUE, random = TRUE),
                     list(common = FALSE, random = TRUE),
                     list(common = TRUE, random = FALSE))) {
    text <- do.call(local_cc_text, c(list(x = x), flags))
    expect_match(text, "Continuity correction of 0.5 per cell", fixed = TRUE)
    expect_match(text, "(individual study results)", fixed = TRUE)
    expect_false(grepl("random-effects results", text, fixed = TRUE))
    expect_false(grepl("results only)", text, fixed = TRUE))
  }
  uncorrected <- update(x, incr = 0)
  for (forest in c(FALSE, TRUE))
    expect_false(grepl("continuity correction",
                       local_cc_text(uncorrected, forest = forest), ignore.case = TRUE))
})

test_that("no-correction reporting follows selected methods in mixed binary models", {
  glmm <- metabin(c(0, 8, 12, 15), c(40, 70, 100, 150),
                  c(2, 10, 9, 20), c(40, 70, 100, 150),
                  sm = "OR", method = "GLMM", method.tau = "ML", incr = 0)
  inverse <- update(glmm, method = "Inverse", method.tau = "DL")
  merged <- metamerge(glmm, inverse, common1 = FALSE, random2 = FALSE)
  expect_false(grepl("No continuity correction",
                     local_cc_text(merged, common = FALSE, random = TRUE), fixed = TRUE))
  expect_match(local_cc_text(merged, common = TRUE, random = FALSE),
               "- No continuity correction", fixed = TRUE)
})

test_that("SSW pooling uses the corrected study effects", {
  x <- metabin(c(0, 8, 12, 15), c(40, 70, 100, 150),
                c(2, 10, 9, 20), c(40, 70, 100, 150),
                sm = "OR", method = "SSW", method.tau = "DL")
  for (flags in list(list(common = TRUE, random = TRUE),
                     list(common = FALSE, random = TRUE),
                     list(common = TRUE, random = FALSE))) {
    text <- do.call(local_cc_text, c(list(x = x), flags))
    expect_match(text, "Continuity correction of 0.5 per cell", fixed = TRUE)
    expect_false(grepl("(individual study results)", text, fixed = TRUE))
    expect_false(grepl("for the Mantel-Haenszel method", text, fixed = TRUE))
  }
  expect_equal(x$TE[1], log((.5 * 38.5) / (40.5 * 2.5)))
  expect_equal(x$TE.common, weighted.mean(x$TE, x$w.common))
  expect_equal(x$TE.random, weighted.mean(x$TE, x$w.random))
})

test_that("merged correction amounts retain their model-specific values", {
  for (method in c("Inverse", "MH")) {
    first <- local_cc_metabin(sm = "OR", method = method, MH.exact = FALSE, incr = .5)
    second <- update(first, incr = .25)
    merged <- metamerge(first, second)
    text <- local_cc_text(merged)
    expect_match(text, "Continuity correction of 0.5 per cell", fixed = TRUE)
    expect_match(text, "Continuity correction of 0.25 per cell", fixed = TRUE)
    expect_false(grepl("No continuity correction for the Mantel-Haenszel", text,
                        fixed = TRUE))
  }
})

test_that("small changes in standard errors do not hide user-defined corrections", {
  texts <- character()
  for (keep in c(FALSE, TRUE)) {
    x <- metabin(c(400000, 450000, 500000), rep(1e6, 3),
                  c(420000, 470000, 510000), rep(1e6, 3),
                  sm = "OR", method = "MH", MH.exact = TRUE,
                  incr.e = rep(.5, 3), incr.c = rep(.5, 3),
                  keepdata = keep, method.tau = "DL")
    text <- local_cc_text(x)
    expect_match(text, "User-defined continuity correction", fixed = TRUE)
    texts <- c(texts, text)
  }
  expect_identical(texts[1], texts[2])
})

test_that("GLMM descriptions follow the corrections actually applied to studies", {
  for (rule in c("all", "if0all")) {
    for (zero in c(FALSE, TRUE)) {
      events <- c(if (zero) 0 else 3, 8, 12, 15)
      x <- metabin(events, c(40, 70, 100, 150),
                    c(2, 10, 9, 20), c(40, 70, 100, 150),
                    sm = "OR", method = "GLMM", method.tau = "ML",
                    method.incr = rule)
      text <- local_cc_text(x)
      expect_identical(grepl("Continuity correction", text, fixed = TRUE), zero)
      expect_false(grepl("in all studies", text, fixed = TRUE))
      expect_equal(x$incr.e, c(if (zero) .5 else 0, 0, 0, 0))
      if (zero) {
        expect_match(text, "in studies with zero cell frequencies", fixed = TRUE)
        expect_match(text, "(individual study results)", fixed = TRUE)
      }
    }
  }
})
