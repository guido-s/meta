cc_metadata_fit <- function(type = "bin", ...) {
  args <- list(method = "Inverse", method.tau = "DL", incr = 0.5,
               method.incr = "only0", common = TRUE, random = TRUE,
               studlab = LETTERS[1:3])
  if (type %in% c("bin", "inc")) {
    args$event.e <- c(0, 3, 5)
    args$event.c <- c(2, 4, 6)
    if (type == "bin") {
      args$n.e <- args$n.c <- rep(40, 3)
      args$sm <- "OR"
    }
    else {
      args$time.e <- args$time.c <- rep(100, 3)
      args$sm <- "IRR"
    }
  }
  else {
    args$event <- c(0, 3, 7)
    args$method.ci <- "NAsm"
    if (type == "prop") {
      args$n <- rep(10, 3)
      args$sm <- "PLOGIT"
    }
    else {
      args$time <- rep(100, 3)
      args$sm <- "IRLN"
    }
  }
  args <- modifyList(args, list(...), keep.null = TRUE)
  if (!is.null(args$incr.e) && !is.null(args$incr.c))
    args$incr <- NULL
  do.call(switch(type, bin = metabin, inc = metainc,
                 prop = metaprop, rate = metarate), args)
}

cc_metadata_text <- function(x, ...) {
  if (!inherits(x, "metamerge"))
    expect_false(".cc" %in% names(x))
  before <- serialize(x, NULL)
  output <- capture.output(print(x, details.methods = TRUE, ...))
  expect_identical(serialize(x, NULL), before)
  if (!inherits(x, "metamerge"))
    expect_false(".cc" %in% names(x))
  trimws(gsub("[[:space:]]+", " ", paste(output, collapse = " ")))
}

expect_cc_metadata <- function(x, columns) {
  expect_identical(grep("^\\.cc", names(x), value = TRUE),
                   if (inherits(x, "metamerge")) ".cc" else character())
  before <- serialize(x, NULL)
  cc <- meta:::cc_data(x)
  expect_identical(serialize(x, NULL), before)
  expect_named(cc, c("individual", "common", "random"))
  expect_type(cc$common, "list")
  expect_type(cc$random, "list")
  expect_length(cc$common, length(x$lower.common))
  expect_length(cc$random, length(x$lower.random))
  for (record in c(list(cc$individual), cc$common, cc$random)) {
    expect_true(all(c("incr", "valid", "exclude", "rule", "method", "tacc",
                      "RR.Cochrane", "per.cell", "allstudies", "doublezeros") %in%
                    names(record)))
    expect_true(is.matrix(record$incr))
    expect_true(is.numeric(record$incr))
    expect_identical(dim(record$incr), c(length(x$TE), as.integer(columns)))
    expect_type(record$valid, "logical")
    expect_length(record$valid, length(x$TE))
    expect_true(is.null(record$exclude) ||
                  (is.logical(record$exclude) && length(record$exclude) == length(x$TE)))
    for (field in c("rule", "method")) {
      expect_type(record[[field]], "character")
      expect_length(record[[field]], 1)
    }
    for (field in c("tacc", "RR.Cochrane", "per.cell", "allstudies", "doublezeros")) {
      expect_type(record[[field]], "logical")
      expect_length(record[[field]], 1)
      expect_false(is.na(record[[field]]))
    }
  }
  invisible(cc)
}

test_that("all four constructors prepare correction metadata without caching it", {
  for (type in c("bin", "inc", "prop", "rate")) {
    for (ci in list("classic", c("classic", "HK"))) {
      x <- cc_metadata_fit(type, method.random.ci = ci)
      cc <- expect_cc_metadata(x, if (type %in% c("bin", "inc")) 2 else 1)
      expect_length(cc$common, 1)
      expect_length(cc$random, length(ci))
      expected <- matrix(c(0.5, 0, 0), ncol = 1)
      if (type %in% c("bin", "inc"))
        expected <- cbind(expected, expected)
      expect_equal(unname(cc$individual$incr), expected)
      for (record in c(cc$common, cc$random))
        expect_equal(unname(record$incr), expected)
      # Three studies also equals the number of outer metadata elements.
      before <- serialize(x, NULL)
      frame <- as.data.frame(x)
      expect_identical(nrow(frame), 3L)
      expect_false(any(grepl("^\\.cc", names(frame))))
      expect_equal(frame$TE, x$TE)
      expect_equal(frame$seTE, x$seTE)
      expect_identical(serialize(x, NULL), before)
      text <- cc_metadata_text(x)
      expect_match(text, "Continuity correction of 0.5", fixed = TRUE)
      expect_identical(as.data.frame(x), frame)
    }
  }
})

test_that("catmeth prepares records once and formatters only use supplied records", {
  fits <- lapply(c("bin", "inc", "prop", "rate"), cc_metadata_fit)
  records <- lapply(fits, meta:::cc_data)
  methods <- lapply(fits, function(x) {
    meth <- meta:::gm(x)$meth
    meth$row <- seq_len(nrow(meth))
    meth
  })
  original <- meta:::cc_data
  calls <- 0L
  local_mocked_bindings(cc_data = function(...) {
    calls <<- calls + 1L
    original(...)
  }, .package = "meta")
  for (x in fits) {
    calls <- 0L
    text <- meta:::catmeth(
      x, common = TRUE, random = TRUE, prediction = FALSE,
      overall = TRUE, overall.hetstat = FALSE,
      func.transf = NULL, backtransf = TRUE, func.backtransf = NULL,
      big.mark = "", digits = 2, digits.tau = 2,
      text.tau = "tau", text.tau2 = "tau^2", text.I2 = "I^2", forest = TRUE)
    expect_match(text, "Continuity correction of 0.5", fixed = TRUE)
    expect_identical(calls, 1L)
  }
  local_mocked_bindings(cc_data = function(...) {
    stop("Formatting must not prepare correction records")
  }, .package = "meta")
  for (i in seq_along(fits)) {
    text <- meta:::text_cc_results(fits[[i]], methods[[i]], records[[i]],
                                   common = TRUE, random = TRUE,
                                   individual = TRUE, forest = FALSE)
    expect_match(text, "Continuity correction of 0.5", fixed = TRUE)
  }
})

test_that("exact MH prepares actual increments from retained internal data", {
  cases <- list(list(incr = 0.5), list(incr = "TACC"),
                list(method.incr = "user", incr.e = c(0.25, 0.5, 0.75),
                     incr.c = c(0.75, 0.5, 0.25)))
  for (args in cases) {
    for (keep in c(FALSE, TRUE)) {
      x <- do.call(cc_metadata_fit,
                   c(list(method = "MH", MH.exact = TRUE, keepdata = keep,
                          n.c = rep(60, 3), method.random.ci = c("classic", "HK")), args))
      expected <- if (identical(args$method.incr, "user"))
        cbind(args$incr.e, args$incr.c) else if (identical(args$incr, "TACC"))
          cbind(c(0.4, 0, 0), c(0.6, 0, 0)) else
            cbind(c(0.5, 0, 0), c(0.5, 0, 0))
      cc <- expect_cc_metadata(x, 2)
      expect_equal(unname(cc$individual$incr), expected)
      cells <- cbind(x$event.e, x$n.e - x$event.e,
                     x$event.c, x$n.c - x$event.c) + expected[, c(1, 1, 2, 2)]
      expect_equal(x$TE, log(cells[, 1] * cells[, 4] / (cells[, 2] * cells[, 3])))
      expect_equal(x$seTE, sqrt(rowSums(1 / cells)))
      expect_true(all(x$incr.e == 0))
      expect_true(all(x$incr.c == 0))
      expect_true(all(cc$common[[1]]$incr == 0))
      for (record in cc$random)
        expect_equal(unname(record$incr), expected)
      expect_true(all(c(".event.e", ".n.e", ".event.c", ".n.c",
                        ".incr.e", ".incr.c") %in% names(x$data)))
      expect_equal(unname(as.matrix(x$data[c(".incr.e", ".incr.c")])), expected)
      expect_match(cc_metadata_text(x), "correction", fixed = TRUE)
    }
  }
})

test_that("keepdata controls supplied columns but always retains internal columns", {
  supplied <- data.frame(source = letters[1:3], unused = 11:13)
  for (type in c("bin", "inc", "prop", "rate")) {
    columns <- switch(type,
                      bin = c(".event.e", ".n.e", ".event.c", ".n.c",
                              ".incr.e", ".incr.c"),
                      inc = c(".event.e", ".time.e", ".event.c", ".time.c",
                              ".incr.e", ".incr.c"),
                      prop = c(".event", ".n", ".incr"),
                      rate = c(".event", ".time", ".incr"))
    for (keep in c(FALSE, TRUE)) {
      x <- cc_metadata_fit(type, data = supplied, keepdata = keep)
      expect_s3_class(x$data, "data.frame")
      expect_equal(nrow(x$data), 3L)
      expect_true(all(columns %in% names(x$data)))
      expect_identical(names(supplied) %in% names(x$data), rep(keep, 2))
      if (!keep)
        expect_true(all(startsWith(names(x$data), ".")))
      expect_cc_metadata(x, if (type %in% c("bin", "inc")) 2 else 1)
      expect_match(cc_metadata_text(x), "Continuity correction of 0.5", fixed = TRUE)
    }
  }
})

test_that("local preparation uses internal increments for every correction rule and method", {
  for (type in c("bin", "inc", "prop", "rate")) {
    methods <- switch(type, bin = c("Inverse", "MH", "Peto", "SSW"),
                      inc = c("Inverse", "MH", "Cochran"), "Inverse")
    for (method in methods) {
      for (rule in c("only0", "if0all", "all", "user")) {
        args <- list(type = type, method = method, method.incr = rule,
                     keepdata = FALSE)
        if (rule == "user" && type %in% c("bin", "inc")) {
          args$incr.e <- c(.25, .5, .75)
          args$incr.c <- c(.75, .5, .25)
        }
        x <- do.call(cc_metadata_fit, args)
        cc <- expect_cc_metadata(x, if (type %in% c("bin", "inc")) 2 else 1)
        if (type %in% c("bin", "inc")) {
          x$incr.e <- rep(17, 3)
          x$incr.c <- rep(23, 3)
        }
        else
          x$incr.event <- rep(31, 3)
        expect_identical(meta:::cc_data(x), cc)
        expect_false(".cc" %in% names(x))
      }
    }
  }
})

test_that("internal increments are authoritative for each fresh local preparation", {
  for (type in c("bin", "inc", "prop", "rate")) {
    x <- cc_metadata_fit(type, method.incr = "all", keepdata = FALSE)
    before <- meta:::cc_data(x)
    columns <- if (type %in% c("bin", "inc")) c(".incr.e", ".incr.c") else ".incr"
    for (column in columns)
      x$data[[column]] <- rep(99, 3)
    cc <- expect_cc_metadata(x, length(columns))
    expect_true(all(cc$individual$incr == 99))
    for (record in c(cc$common, cc$random))
      expect_true(all(record$incr == 99))
    expect_false(identical(cc, before))
  }
})

test_that("local validity comes from internal original outcome columns", {
  for (type in c("bin", "inc", "prop", "rate")) {
    x <- cc_metadata_fit(type, keepdata = FALSE)
    cc <- expect_cc_metadata(x, if (type %in% c("bin", "inc")) 2 else 1)
    fields <- switch(type, bin = c("event.e", "n.e", "event.c", "n.c"),
                     inc = c("event.e", "time.e", "event.c", "time.c"),
                     prop = c("event", "n"), rate = c("event", "time"))
    for (field in fields)
      x[[field]] <- rep(NA_real_, 3)
    expect_identical(meta:::cc_data(x), cc)
  }
})

test_that("exact MH user increments need no inference from study standard errors", {
  x <- cc_metadata_fit(method = "MH", MH.exact = TRUE, keepdata = FALSE,
                       method.incr = "user", incr.e = c(.125, .375, .625),
                       incr.c = c(.875, .625, .375))
  expected <- cbind(c(.125, .375, .625), c(.875, .625, .375))
  x$seTE <- rep(NA_real_, 3)
  cc <- expect_cc_metadata(x, 2)
  expect_equal(unname(cc$individual$incr), expected)
  expect_true(all(cc$common[[1]]$incr == 0))
  for (record in cc$random)
    expect_equal(unname(record$incr), expected)
})

test_that("reordered subsets align original internal rows and exclusion masks", {
  for (type in c("bin", "inc", "prop", "rate")) {
    for (keep in c(FALSE, TRUE)) {
      x <- cc_metadata_fit(type, subset = c(3, 1),
                           exclude = c(TRUE, FALSE, FALSE), keepdata = keep)
      cc <- expect_cc_metadata(x, if (type %in% c("bin", "inc")) 2 else 1)
      columns <- if (type %in% c("bin", "inc")) c(".incr.e", ".incr.c") else ".incr"
      expected <- matrix(c(0, .5), ncol = 1)
      if (length(columns) == 2)
        expected <- cbind(expected, expected)
      expect_identical(x$subset, c(3, 1))
      expect_identical(x$studlab, c("C", "A"))
      expect_equal(nrow(x$data), 3L)
      expect_identical(x$data$.exclude, c(TRUE, FALSE, FALSE))
      expect_equal(unname(as.matrix(x$data[c(3, 1), columns, drop = FALSE])), expected)
      for (record in c(list(cc$individual), cc$common, cc$random)) {
        expect_equal(unname(record$incr), expected)
        expect_identical(record$exclude, c(FALSE, TRUE))
        expect_identical(record$valid, c(TRUE, TRUE))
      }
      x$exclude <- c(TRUE, FALSE)
      expect_identical(meta:::cc_data(x), cc)
      x$exclude <- c(FALSE, TRUE)
      text <- cc_metadata_text(x)
      expect_match(text, "(individual study results)", fixed = TRUE)
      expect_false(grepl("No continuity correction", text, fixed = TRUE))
    }
  }
})

test_that("ignored single-outcome increments and Peto pooling store zero corrections", {
  for (type in c("prop", "rate")) {
    for (sm in if (type == "prop") c("PAS", "PFT") else c("IRS", "IRFT")) {
      x <- cc_metadata_fit(type, sm = sm, method.incr = "all")
      cc <- expect_cc_metadata(x, 1)
      for (record in c(list(cc$individual), cc$common, cc$random))
        expect_true(all(record$incr == 0))
    }
  }
  x <- cc_metadata_fit(method = "Peto")
  cc <- expect_cc_metadata(x, 2)
  for (record in c(cc$common, cc$random))
    expect_true(all(record$incr == 0))
})

test_that("GLMM pooling stores zero corrections independently of study increments", {
  for (type in c("bin", "inc", "prop", "rate")) {
    if (type == "rate")
      expect_warning(x <- cc_metadata_fit(type, method = "GLMM", method.tau = "ML"),
                     "continuity correction only used to calculate individual study results",
                     fixed = TRUE)
    else
      x <- cc_metadata_fit(type, method = "GLMM", method.tau = "ML")
    cc <- expect_cc_metadata(x, if (type %in% c("bin", "inc")) 2 else 1)
    expect_true(any(cc$individual$incr > 0))
    for (record in c(cc$common, cc$random))
      expect_true(all(record$incr == 0))
    if (type %in% c("bin", "inc")) {
      x$incr.e <- rep(17, 3)
      x$incr.c <- rep(23, 3)
    }
    else
      x$incr.event <- rep(31, 3)
    expect_identical(meta:::cc_data(x), cc)
  }
})

test_that("penalised logistic pooling stores zero corrections", {
  skip_if_not_installed("brglm2")
  expect_warning(x <- cc_metadata_fit(method = "LRP", method.tau = "ML"),
                 "Argument 'method.tau' ignored for penalised logistic regression.",
                 fixed = TRUE)
  cc <- expect_cc_metadata(x, 2)
  for (record in c(cc$common, cc$random))
    expect_true(all(record$incr == 0))
  x$incr.e <- rep(17, 3)
  x$incr.c <- rep(23, 3)
  expect_identical(meta:::cc_data(x), cc)
})

test_that("merged binary corrections retain actual source increments per CI row", {
  first <- cc_metadata_fit(incr = 0.5)
  second <- cc_metadata_fit(incr = 0.25, method.random.ci = c("classic", "HK"))
  x <- metamerge(first, second)
  expect_cc_metadata(x, 2)
  expect_identical(x$.cc$individual, meta:::cc_data(first)$individual)
  for (model in c("common", "random")) {
    expect_identical(x$.cc[[model]],
                     c(meta:::cc_data(first)[[model]], meta:::cc_data(second)[[model]]))
    expect_equal(unname(x[[paste0("lower.", model)]]),
                 unname(c(first[[paste0("lower.", model)]],
                          second[[paste0("lower.", model)]])))
  }
  withr::local_options(width = 55)
  text <- cc_metadata_text(x)
  expect_match(text, "0.5 per cell in studies with zero cell frequencies (individual study and common-effect and random-effects results)", fixed = TRUE)
  expect_match(text, "0.25 per cell in studies with zero cell frequencies (common-effect and random-effects results)", fixed = TRUE)
  expect_false(grepl("No continuity correction", text, fixed = TRUE))
})

test_that("a positive second user correction is not hidden by a correction-free first fit", {
  first <- cc_metadata_fit(event.e = c(1, 3, 5), method.incr = "user",
                           incr.e = rep(0, 3), incr.c = rep(0, 3))
  second <- cc_metadata_fit(event.e = c(1, 3, 5), method.incr = "user",
                            incr.e = c(0.25, 0.5, 0.75),
                            incr.c = c(0.75, 0.5, 0.25))
  x <- metamerge(first, second)
  expect_true(all(x$.cc$individual$incr == 0))
  expect_identical(x$.cc$random[[2]], meta:::cc_data(second)$random[[1]])
  text <- cc_metadata_text(x)
  expect_match(text, "User-defined continuity correction (common-effect and random-effects results)", fixed = TRUE)
  expect_false(grepl("No continuity correction", text, fixed = TRUE))
})

test_that("second-model exclusions control pooled correction attribution", {
  first <- cc_metadata_fit(exclude = c(TRUE, FALSE, FALSE))
  second <- cc_metadata_fit(incr = 0.25, exclude = c(FALSE, TRUE, FALSE))
  x <- metamerge(first, second, common1 = FALSE, common2 = FALSE)
  expect_identical(x$.cc$random[[1]]$exclude, first$exclude)
  expect_identical(x$.cc$random[[2]]$exclude, second$exclude)
  expect_length(x$.cc$common, length(x$lower.common))
  expect_match(cc_metadata_text(x),
               "0.25 per cell in studies with zero cell frequencies (random-effects results)", fixed = TRUE)
  # With both pooled corrections excluded, the displayed study still has one.
  x <- metamerge(first, first, common1 = FALSE, common2 = FALSE)
  text <- cc_metadata_text(x)
  expect_match(text, "(individual study results)", fixed = TRUE)
  expect_false(grepl("No continuity correction", text, fixed = TRUE))
})

test_that("corrected and exact MH common models retain distinct correction policies", {
  corrected <- cc_metadata_fit(method = "MH", MH.exact = FALSE)
  exact <- cc_metadata_fit(method = "MH", MH.exact = TRUE)
  for (sources in list(list(corrected, exact), list(exact, corrected))) {
    x <- metamerge(sources[[1]], sources[[2]], random1 = FALSE, random2 = FALSE)
    expect_length(x$.cc$random, length(x$lower.random))
    expect_identical(x$.cc$common,
                     c(meta:::cc_data(sources[[1]])$common,
                       meta:::cc_data(sources[[2]])$common))
    text <- cc_metadata_text(x)
    expect_match(text, "No continuity correction for the Mantel-Haenszel method", fixed = TRUE)
    expect_match(text, "0.5 per cell for the Mantel-Haenszel method", fixed = TRUE)
  }
})

test_that("nested merges and dropped models preserve correction row alignment", {
  first <- cc_metadata_fit(incr = 0.5)
  second <- cc_metadata_fit(incr = 0.25, method.random.ci = c("classic", "HK"))
  third <- cc_metadata_fit(incr = 0.75, method.random.ci = c("HK", "classic"))
  combined <- metamerge(first, second)
  for (selection in list(list(), list(common1 = FALSE, random2 = FALSE),
                         list(common2 = FALSE, random1 = FALSE),
                         list(common1 = FALSE, common2 = FALSE),
                         list(random1 = FALSE, random2 = FALSE))) {
    x <- do.call(metamerge, c(list(meta1 = combined, meta2 = third), selection))
    expect_cc_metadata(x, 2)
    expect_identical(x$.cc$individual, meta:::cc_data(first)$individual)
    for (model in c("common", "random")) {
      # With both sources hidden, metamerge retains the first source's CI rows.
      left <- !identical(selection[[paste0(model, "1")]], FALSE) ||
        identical(selection[[paste0(model, "2")]], FALSE)
      right <- !identical(selection[[paste0(model, "2")]], FALSE)
      expected <- c(if (left) combined$.cc[[model]],
                    if (right) meta:::cc_data(third)[[model]])
      expect_identical(x$.cc[[model]], expected)
      if (left || right)
        expect_equal(unname(x[[paste0("lower.", model)]]),
                     unname(c(if (left) combined[[paste0("lower.", model)]],
                              if (right) third[[paste0("lower.", model)]])))
    }
    expect_match(cc_metadata_text(x), "Continuity correction", fixed = TRUE)
  }
})

test_that("sorted binary forests retain corrections with missing or omitted studies", {
  grDevices::pdf(NULL)
  device <- grDevices::dev.cur()
  withr::defer(grDevices::dev.off(device))
  for (keep in c(FALSE, TRUE)) {
    for (missing in c(FALSE, TRUE)) {
      x <- cc_metadata_fit(method = "MH", MH.exact = TRUE, allstudies = FALSE,
                            keepdata = keep,
                             event.e = c(0, 0, 3),
                             event.c = c(2, if (missing) NA else 0, 4))
      x$incr.e <- rep(17, 3)
      x$incr.c <- rep(23, 3)
      before <- serialize(x, NULL)
      cc <- expect_cc_metadata(x, 2)
      expect_equal(unname(cc$individual$incr[1, ]), c(0.5, 0.5))
      expect_false(cc$individual$valid[2])
      expect_equal(nrow(x$data), 3L)
      expect_equal(x$data$.event.e, c(0, 0, 3))
      expect_equal(x$data$.event.c, c(2, if (missing) NA else 0, 4))
      for (omit in c(FALSE, TRUE)) {
        plot <- forest(x, sortvar = c(3, 2, 1), allstudies = !omit)
        expect_identical(plot$studlab, if (omit) c("C", "A") else c("C", "B", "A"))
        labels <- unlist(lapply(grid::grid.ls(print = FALSE)$name, function(name) {
          grob <- grid::grid.get(name)
          if (inherits(grob, "text")) as.character(grob$label) else character()
        }), use.names = FALSE)
        text <- trimws(gsub("[[:space:]]+", " ", paste(labels, collapse = " ")))
        expect_match(text, "Continuity correction of 0.5", fixed = TRUE)
        expect_match(text, "individual study and random-effects results", fixed = TRUE)
        expect_identical(serialize(x, NULL), before)
        expect_false(".cc" %in% names(x))
        expect_identical(meta:::cc_data(x), cc)
      }
    }
  }
})

test_that("saved binary fits acquire metadata before model settings are dropped", {
  for (method in c("Inverse", "MH")) {
    first <- cc_metadata_fit(method = method, MH.exact = TRUE, keepdata = FALSE)
    second <- cc_metadata_fit(method = method, MH.exact = TRUE, incr = .25,
                               keepdata = FALSE)
    expect_false(".cc" %in% names(first))
    expect_false(".cc" %in% names(second))
    for (flags in list(list(common1 = FALSE), list(common2 = FALSE),
                       list(random1 = FALSE))) {
      merged <- do.call(metamerge, c(list(first, second), flags))
      text <- cc_metadata_text(merged)
      expect_match(text, "0.5 per cell", fixed = TRUE)
      expect_match(text, "0.25 per cell", fixed = TRUE)
      expect_equal(unname(merged$.cc$individual$incr),
                   cbind(c(.5, 0, 0), c(.5, 0, 0)))
    }
  }
})

test_that("legacy exact-MH fallback keeps inferred corrections aligned in sorted forests", {
  x <- cc_metadata_fit(method = "MH", MH.exact = TRUE, method.incr = "user",
                        incr.e = c(.5, 0, 0), incr.c = c(.5, 0, 0), exclude = 1)
  x$data$.incr.e <- x$data$.incr.c <- NULL
  before <- serialize(x, NULL)
  grDevices::pdf(NULL)
  withr::defer(grDevices::dev.off())
  for (order in list(1:3, 3:1)) {
    forest(x, sortvar = order)
    labels <- unlist(lapply(grid::grid.ls(print = FALSE)$name, function(name) {
      grob <- grid::grid.get(name)
      if (inherits(grob, "text")) as.character(grob$label) else character()
    }), use.names = FALSE)
    text <- trimws(gsub("[[:space:]]+", " ", paste(labels, collapse = " ")))
    expect_match(text, "User-defined continuity correction (individual study results)",
                 fixed = TRUE)
    expect_false(grepl("individual study and random-effects results", text, fixed = TRUE))
    expect_identical(serialize(x, NULL), before)
  }
})

test_that("saved merged objects retain available model-specific correction policies", {
  for (type in c("bin", "inc", "rate")) {
    first <- cc_metadata_fit(type)
    second <- cc_metadata_fit(type, incr = .25, method.incr = "all")
    merged <- metamerge(first, second)
    expected <- merged$.cc
    merged$.cc <- NULL
    recovered <- meta:::cc_data(merged)
    for (model in c("common", "random")) {
      expect_equal(unname(recovered[[model]][[1]]$incr),
                   unname(expected[[model]][[1]]$incr))
      expect_equal(unname(recovered[[model]][[2]]$incr),
                   unname(expected[[model]][[2]]$incr))
      expect_identical(recovered[[model]][[2]]$rule, "all")
    }
    text <- cc_metadata_text(merged)
    expect_match(text, "correction of 0.5", fixed = TRUE)
    expect_match(text, "correction of 0.25", fixed = TRUE)
    expect_match(text, "in all studies", fixed = TRUE)
    combined <- metamerge(merged, first)
    expect_equal(unname(combined$.cc$random[[2]]$incr),
                 unname(expected$random[[2]]$incr))
  }
})

test_that("saved exact-MH merges can mix numeric and treatment-arm corrections", {
  first <- cc_metadata_fit(method = "MH", MH.exact = TRUE, keepdata = FALSE,
                            n.c = rep(60, 3))
  second <- cc_metadata_fit(method = "MH", MH.exact = TRUE, keepdata = FALSE,
                             n.c = rep(60, 3), incr = "TACC")
  merged <- metamerge(first, second)
  expected <- merged$.cc
  merged$.cc <- NULL
  recovered <- meta:::cc_data(merged)
  for (i in 1:2)
    expect_equal(unname(recovered$random[[i]]$incr),
                 unname(expected$random[[i]]$incr))
  text <- cc_metadata_text(merged)
  expect_match(text, "Continuity correction of 0.5 per cell", fixed = TRUE)
  expect_match(text, "Treatment arm continuity correction", fixed = TRUE)
  expect_identical(metamerge(merged, first)$.cc$random[[2]]$tacc, TRUE)
})
