storage_fit <- function(type, keepdata, ...) {
  if (type == "cr") {
    source <- read.rm5(system.file("extdata", "Fleiss1993.rm5", package = "meta"))
    source$original_only <- seq_len(nrow(source))
    return(metacr(source, method = "Inverse", method.tau = "DL",
                  keepdata = keepdata, ...))
  }
  d <- data.frame(original_only = letters[1:5], label = LETTERS[1:5],
                  n1 = c(30, 45, 50, 35, 60), n2 = c(32, 40, 55, 38, 65),
                  e1 = c(0, 4, 9, 2, 12), e2 = c(3, 0, 6, 5, 8),
                  t1 = c(90, 120, 150, 100, 180), t2 = c(95, 110, 160, 105, 190))
  args <- switch(type,
    bin = list(event.e = d$e1, n.e = d$n1, event.c = d$e2, n.c = d$n2,
               method = "Inverse", sm = "OR"),
    inc = list(event.e = d$e1, time.e = d$t1, event.c = d$e2, time.c = d$t2,
               method = "Inverse", sm = "IRR"),
    prop = list(event = d$e1, n = d$n1, method = "Inverse", sm = "PLOGIT"),
    rate = list(event = d$e1, time = d$t1, sm = "IRLN"),
    cont = list(n.e = d$n1, mean.e = 3:7, sd.e = rep(2, 5),
                n.c = d$n2, mean.c = 2:6, sd.c = rep(3, 5), sm = "MD"),
    cor = list(cor = c(.1, .2, .4, .3, .5), n = d$n1),
    gen = list(TE = c(-.4, .1, .6, -.2, .8), seTE = c(.2, .3, .25, .35, .4)),
    mean = list(n = d$n1, mean = 3:7, sd = rep(2, 5)))
  args <- modifyList(c(args, list(data = d, studlab = d$label,
                                  keepdata = keepdata, method.tau = "DL")),
                     list(...), keep.null = TRUE)
  do.call(get(paste0("meta", type), mode = "function"), args)
}

storage_numeric <- function(x) {
  x[c("TE", "seTE", "lower", "upper", "statistic", "pval",
       "TE.common", "seTE.common", "lower.common", "upper.common",
       "statistic.common", "pval.common", "TE.random", "seTE.random",
       "lower.random", "upper.random", "statistic.random", "pval.random",
       "w.common", "w.random", "Q", "df.Q", "pval.Q", "tau2", "tau", "I2", "H")]
}

expect_storage_data_match <- function(x, y, different) {
  before <- serialize(list(x, y), NULL)
  expect_identical(meta:::samedata(x, y, stop = FALSE), different)
  expect_identical(meta:::samedata(y, x, stop = FALSE), different)
  if (different) {
    expect_error(meta:::samedata(x, y), "different data sets", fixed = TRUE)
    expect_error(meta:::samedata(y, x), "different data sets", fixed = TRUE)
  }
  else {
    expect_silent(meta:::samedata(x, y))
    expect_silent(meta:::samedata(y, x))
  }
  expect_identical(serialize(list(x, y), NULL), before)
}

for (type in c("bin", "inc", "prop", "rate", "cont", "cor", "gen", "mean", "cr")) {
  test_that(paste(type, "retains internal data without changing numerical results"), {
    fits <- lapply(c(FALSE, TRUE), function(keep) storage_fit(type, keep))
    expect_equal(storage_numeric(fits[[1]]), storage_numeric(fits[[2]]))
    columns <- switch(type,
      bin =, cr = c(".event.e", ".n.e", ".event.c", ".n.c", ".incr.e", ".incr.c"),
      inc = c(".event.e", ".time.e", ".event.c", ".time.c", ".incr.e", ".incr.c"),
      prop = c(".event", ".n", ".incr"), rate = c(".event", ".time", ".incr"),
      cont = c(".n.e", ".mean.e", ".sd.e", ".n.c", ".mean.c", ".sd.c"),
      cor = c(".cor", ".n"), gen = c(".TE", ".seTE"),
      mean = c(".n", ".mean", ".sd"))
    for (i in seq_along(fits)) {
      keep <- c(FALSE, TRUE)[i]
      x <- fits[[i]]
      expect_s3_class(x$data, "data.frame")
      expect_true(all(c(".studlab", columns) %in% names(x$data)))
      expect_identical("original_only" %in% names(x$data), keep)
      expect_identical(x$keepdata, keep)
      expect_null(x[[".cc"]])
      before <- serialize(x, NULL)
      capture.output(print(x, details.methods = TRUE))
      expect_identical(serialize(x, NULL), before)
      expect_null(x[[".cc"]])
    }
  })
}

test_that("retained metadata and results preserve subset order under either setting", {
  for (type in c("bin", "inc", "prop", "rate", "cont", "cor", "gen", "mean")) {
    fits <- lapply(c(FALSE, TRUE), function(keep) storage_fit(
      type, keep, subset = c(5, 2, 1), exclude = c(FALSE, TRUE, FALSE, FALSE, FALSE),
      cluster = paste0("cluster", 1:5)))
    expect_equal(storage_numeric(fits[[1]]), storage_numeric(fits[[2]]))
    for (x in fits) {
      expect_equal(nrow(x$data), 5L)
      expect_identical(x$data$.studlab, LETTERS[1:5])
      expect_identical(x$data$.exclude, c(FALSE, TRUE, FALSE, FALSE, FALSE))
      expect_identical(x$data$.cluster, paste0("cluster", 1:5))
      expect_identical(x$subset, c(5, 2, 1))
      expect_identical(x$studlab, c("E", "B", "A"))
      expect_identical(x$exclude, c(FALSE, TRUE, FALSE))
      expect_null(x[[".cc"]])
    }
  }
})

test_that("subgroup metadata is retained without original dataset columns", {
  for (type in c("bin", "inc", "prop", "rate", "cont", "cor", "gen", "mean")) {
    group <- c("one", "one", "two", "two", "two")
    first <- storage_fit(type, FALSE, subgroup = group)
    second <- storage_fit(type, TRUE, subgroup = group)
    expect_equal(storage_numeric(first), storage_numeric(second))
    expect_identical(first$data$.subgroup, group)
    expect_identical(second$data$.subgroup, group)
  }
})

test_that("automatic approximations are written to the original internal rows", {
  for (keep in c(FALSE, TRUE)) {
    for (type in c("mean", "cont")) {
      d <- data.frame(original_only = letters[1:3])
      args <- list(data = d, keepdata = keep, subset = c(3, 1), method.tau = "DL")
      if (type == "mean")
        args <- c(args, list(n = c(30, 40, 50), median = c(3, 5, 7),
                             q1 = c(2, 4, 6), q3 = c(4, 6, 9)))
      else
        args <- c(args, list(n.e = c(30, 40, 50), median.e = c(3, 5, 7),
                             q1.e = c(2, 4, 6), q3.e = c(4, 6, 9),
                             n.c = c(32, 42, 52), mean.c = c(2, 4, 6), sd.c = c(1, 2, 1)))
      x <- do.call(if (type == "mean") metamean else metacont, args)
      fields <- if (type == "mean") c("mean", "sd", "approx.mean", "approx.sd") else
        c("mean.e", "sd.e", "approx.mean.e", "approx.sd.e")
      for (field in fields)
        expect_equal(x$data[[paste0(".", field)]][x$subset], x[[field]])
      for (field in fields[startsWith(fields, "approx")])
        expect_identical(x$data[[paste0(".", field)]], c("iqr", "", "iqr"))
    }
  }
})

test_that("metacr passes selected risk-of-bias columns independently of keepdata", {
  d <- read.rm5(system.file("extdata", "Fleiss1993.rm5", package = "meta"))
  risk <- data.frame(studlab = unique(d$studlab))
  risk$D1 <- rep(c("Low", "High"), length.out = nrow(risk))
  attr(risk, "rob") <- TRUE
  attr(risk, "domains") <- "Domain 1"
  source <- structure(list(data = d, rob = risk), class = "cdir")
  received <- NULL
  local_mocked_bindings(rob = function(studlab, item1, ..., data) {
    received <<- list(studlab = studlab, item1 = item1)
    data
  }, .package = "meta")
  for (keep in c(FALSE, TRUE)) {
    x <- metacr(source, method = "Inverse", method.tau = "DL", keepdata = keep)
    expect_identical(received$studlab, x$studlab)
    expect_identical(received$item1, risk$D1[match(x$studlab, risk$studlab)])
    expect_identical("D1" %in% names(x$data), keep)
    expect_null(x[[".cc"]])
  }
})

test_that("same-data checks use essential variables symmetrically for every type", {
  for (type in c("bin", "inc", "cont", "cor", "mean", "prop", "rate", "gen")) {
    x <- storage_fit(type, TRUE)
    y <- storage_fit(type, FALSE)
    columns <- switch(type,
      bin = c(".event.e", ".n.e", ".event.c", ".n.c"),
      inc = c(".event.e", ".time.e", ".event.c", ".time.c"),
      cont = c(".n.e", ".mean.e", ".sd.e", ".n.c", ".mean.c", ".sd.c"),
      cor = c(".cor", ".n"), mean = c(".n", ".mean", ".sd"),
      prop = c(".event", ".n"), rate = c(".event", ".time"),
      gen = c(".TE", ".seTE"))
    expect_storage_data_match(x, y, FALSE)
    y$data$.exclude <- rep(TRUE, nrow(y$data))
    y$data$.weights.common <- seq_len(nrow(y$data))
    expect_storage_data_match(x, y, FALSE)
    for (column in columns) {
      altered <- y
      altered$data[[column]][1] <- altered$data[[column]][1] + .01
      expect_storage_data_match(x, altered, TRUE)
    }
    altered <- y
    altered$data <- altered$data[-1, , drop = FALSE]
    expect_storage_data_match(x, altered, TRUE)
  }
})

test_that("optional generic sample sizes do not determine data compatibility", {
  d <- data.frame(TE = c(.1, .3, .5), seTE = rep(.2, 3), n = c(20, 30, 40))
  unknown <- metagen(TE, seTE, data = d, keepdata = FALSE, method.tau = "DL")
  known <- metagen(TE, seTE, n.e = n, data = d, method.tau = "DL")
  expect_storage_data_match(unknown, known, FALSE)
  other <- metagen(TE, seTE, n.e = n + 10, data = d, method.tau = "DL")
  expect_storage_data_match(known, other, FALSE)
  for (pair in list(list(unknown, known), list(known, unknown))) {
    merged <- metamerge(pair[[1]], pair[[2]])
    expect_equal(unname(merged$TE.common),
                 unname(c(pair[[1]]$TE.common, pair[[2]]$TE.common)))
  }
})

test_that("mixed-class checks prefer common raw data and otherwise compare study results", {
  for (type in c("bin", "inc", "cont", "cor", "mean", "prop", "rate")) {
    x <- storage_fit(type, TRUE)
    generic <- metagen(x$TE, x$seTE, studlab = x$studlab, sm = x$sm,
                       data = x$data, keepdata = TRUE, method.tau = "DL")
    expect_storage_data_match(x, generic, FALSE)
    different.results <- generic
    different.results$TE <- different.results$TE + .1
    different.results$data$.TE <- different.results$TE
    expect_storage_data_match(x, different.results, FALSE)

    generic <- metagen(x$TE, x$seTE, studlab = x$studlab, sm = x$sm,
                       keepdata = FALSE, method.tau = "DL")
    expect_storage_data_match(x, generic, FALSE)
    for (field in c("TE", "seTE", "studlab")) {
      altered <- generic
      if (field == "studlab")
        altered$studlab <- rev(altered$studlab)
      else
        altered[[field]][1] <- altered[[field]][1] + .1
      expect_storage_data_match(x, altered, TRUE)
    }
  }
  expect_storage_data_match(storage_fit("bin", FALSE), storage_fit("inc", FALSE), TRUE)
})
