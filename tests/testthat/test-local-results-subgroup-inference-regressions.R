test_that("subgroup P fallback distinguishes Q from F and retains method names", {
  statistic <- c(classic = 4.2, HK = 3.1)
  dfs <- list(classic = 2, HK = c(2, 8))
  expected <- c(classic = pchisq(4.2, 2, lower.tail = FALSE),
                HK = pf(3.1, 2, 8, lower.tail = FALSE))
  expect_equal(meta:::pval_subgroup(statistic, dfs), expected)
  expect_equal(meta:::pval_subgroup(rev(statistic), rev(dfs)), rev(expected))
  expect_equal(meta:::pval_subgroup(c(first = 4.2, second = 3.1), 2),
               c(first = pchisq(4.2, 2, lower.tail = FALSE),
                 second = pchisq(3.1, 2, lower.tail = FALSE)))
  for (denominator in c(6.42, Inf))
    expect_equal(meta:::pval_subgroup(c(HK = 3.1), c(2, denominator)),
                 c(HK = pf(3.1, 2, denominator, lower.tail = FALSE)))
})

test_that("print and real forest recover absent common and random subgroup P", {
  x <- subgroup_inference_fixture(c("HK", "classic"))
  # Exercise a fractional F denominator through both presentation paths too.
  x$df.Q.b.random[[1]] <- c(1, 6.42)
  x$pval.Q.b.random[1] <- pf(x$Q.b.random[1], 1, 6.42, lower.tail = FALSE)
  expect_equal(unname(x$pval.Q.b.common),
               pchisq(x$Q.b.common, x$df.Q.b.common, lower.tail = FALSE))
  baseline.print <- subgroup_inference_print(x)
  baseline.forest <- subgroup_inference_forest(x)
  expect_length(baseline.forest, 2)
  expect_true(any(grepl("INFERENCE_COMMON", baseline.forest)))
  expect_true(any(grepl("INFERENCE_RANDOM", baseline.forest)))
  for (field in c("pval.Q.b.common", "pval.Q.b.random")) {
    missing <- x
    missing[[field]] <- NULL
    expect_identical(subgroup_inference_print(missing), baseline.print)
    expect_identical(subgroup_inference_forest(missing), baseline.forest)
    expect_null(missing[[field]])
  }
})

test_that("print and real forest preserve stored subgroup P including NA", {
  x <- subgroup_inference_fixture()
  for (field in c("pval.Q.b.common", "pval.Q.b.random")) {
    missing <- x
    missing[[field]] <- NULL
    fallback.print <- subgroup_inference_print(missing)
    fallback.forest <- subgroup_inference_forest(missing)
    tag <- if (field == "pval.Q.b.common") "INFERENCE_COMMON" else "INFERENCE_RANDOM"
    for (value in c(0.4321, NA_real_)) {
      stored <- x
      stored[[field]] <- value
      printed <- subgroup_inference_print(stored)
      drawn <- subgroup_inference_forest(stored)
      expect_false(identical(printed, fallback.print))
      expect_false(identical(drawn, fallback.forest))
      label <- drawn[grepl(tag, drawn, fixed = TRUE)]
      expect_length(label, 1)
      expect_match(label, if (is.na(value)) "NA" else "0.4321", fixed = TRUE)
      rows <- printed[grepl("^Between groups", printed)]
      row <- rows[if (field == "pval.Q.b.common") 1 else 2]
      expect_match(row, if (is.na(value)) "--" else "0.4321", fixed = TRUE)
      expect_identical(stored[[field]], value)
    }
  }
})

test_that("common forest annotations extract scalar DF from merged lists", {
  ma <- metagen(c(-0.3, 0.2, 0.1, 0.4, 0.7, 0.9, 0.6, 1.2, 0.8), rep(0.2, 9),
                 sm = "MD", subgroup = rep(c("A", "B", "C"), each = 3),
                 method.tau = "DL")
  merged <- metamerge(ma, ma)
  nested <- metamerge(merged, ma)
  observed <- NULL
  draw <- meta:::forest_meta_internal
  testthat::local_mocked_bindings(
    forest_meta_internal = function(...) {
      observed <<- mget(c("text.subgroup.common", "df.Q.b.common",
                          "hetstat.Q.b.common"), envir = parent.frame())
      draw(...)
    }, .package = "meta")
  grDevices::pdf(NULL, width = 20, height = 16)
  on.exit(grDevices::dev.off(), add = TRUE)
  for (x in list(ma, merged, nested)) {
    before <- x
    expected <- unname(unlist(x$df.Q.b.common))
    for (layout in c("meta", "meta8", "RevMan5", "BMJ", "JAMA")) {
      expect_silent(forest(
        x, layout = layout, random = FALSE, details = FALSE,
        print.Q.subgroup = TRUE, test.subgroup.common = TRUE,
        overall.hetstat = FALSE, resid.hetstat = FALSE))
      expect_true(is.numeric(observed$df.Q.b.common))
      expect_equal(unname(observed$df.Q.b.common), expected)
      expect_length(observed$hetstat.Q.b.common, length(expected))
      label <- observed$text.subgroup.common
      expect_identical(label[[3]][[1]], as.name("^"))
      if (layout %in% c("meta", "meta8", "JAMA")) {
        df <- label[[3]][[2]][[3]]
        expect_true(is.numeric(df))
        expect_length(df, 1L)
        expect_equal(unname(df), expected[1])
      }
      else {
        expect_true(all(mapply(grepl, paste0("df ?= ?", expected, "$"),
                               observed$hetstat.Q.b.common)))
      }
    }
    expect_identical(x, before)
  }
})

test_that("native clustered CR2 fractional subgroup DF reach print and summary", {
  skip_if_not_installed("clubSandwich")
  x <- metagen(
    c(0.1, 0.4, 0.2, 0.8, 1.2, 1.5, 0.9, 1.8),
    c(0.1, 0.2, 0.15, 0.25, 0.1, 0.2, 0.15, 0.25),
    subgroup = rep(c("A", "B"), each = 4), cluster = rep(1:4, 2),
    method.random.ci = "CR2", common = FALSE, tau.common = TRUE,
    method.tau.ci = "")
  df <- x$df.Q.b.random
  expect_length(df, 2L)
  expect_true(is.finite(df[2]))
  expect_gt(abs(df[2] - round(df[2])), 1e-4)
  expect_equal(unname(x$pval.Q.b.random),
               pf(x$Q.b.random, df[1], df[2], lower.tail = FALSE))
  before <- x
  printed <- subgroup_inference_print(x)
  summarized <- subgroup_inference_print(summary(x))
  label <- meta:::format_df(df, lab.NA = "NA")
  for (output in list(printed, summarized)) {
    expect_true(any(grepl(label, output, fixed = TRUE)))
    expect_true(any(grepl("F", output[grepl("d.f.", output, fixed = TRUE)],
                          fixed = TRUE)))
  }
  drawn <- subgroup_inference_forest(x)
  expect_length(drawn, 1L)
  expect_match(drawn, paste(df, collapse = ", "), fixed = TRUE)
  x$pval.Q.b.random <- NULL
  expect_identical(subgroup_inference_print(x), printed)
  expect_identical(subgroup_inference_print(summary(x)), summarized)
  expect_identical(subgroup_inference_forest(x), drawn)
  expect_identical(x[names(x) != "pval.Q.b.random"],
                   before[names(before) != "pval.Q.b.random"])
})

test_that("missing DF entries stay unavailable without flattening adjacent pairs", {
  statistic <- c(unavailable = 3, fractional = 4, infinite = 5)
  for (missing in list(NULL, numeric(), NA_real_)) {
    df <- list(missing, c(1, 6.42), c(1, Inf))
    before <- df
    expect_identical(meta:::subgroup_test_df(df, 3L), df)
    expect_equal(meta:::pval_subgroup(statistic, df),
                 c(unavailable = NA_real_,
                   fractional = pf(4, 1, 6.42, lower.tail = FALSE),
                   infinite = pf(5, 1, Inf, lower.tail = FALSE)))
    expect_identical(df, before)
  }
})

test_that("common subgroup heterogeneity omits zero-SE and user-excluded studies", {
  dat <- data.frame(r = c(1, 0.2, 0.3, 0.1, 0.5, 0.4, 0.3, 0.2),
                    n = 20:27, group = rep(c("A", "B"), each = 4))
  fit <- metacor(r, n, data = dat, sm = "COR", subgroup = group,
                 tau.common = TRUE, method.tau = "REML", method.tau.ci = "QP",
                 exclude = 5)
  reference <- metacor(r, n, data = dat[-c(1, 5), ], sm = "COR",
                       subgroup = group, tau.common = TRUE,
                       method.tau = "REML", method.tau.ci = "QP")
  expect_equal(fit$k, 6)
  expect_equal(fit$TE[1], 1)
  expect_identical(which(fit$exclude), 5L)
  expect_true(is.finite(fit$upper.tau2.resid))
  fields <- c("tau2.resid", "Q.resid", "df.Q.resid", "I2.resid",
              "lower.tau2.resid", "upper.tau2.resid")
  expect_equal(fit[fields], reference[fields])
})

test_that("common subgroup heterogeneity handles zero or one usable study", {
  dat <- data.frame(r = c(1, 0.2, 0.3, 0.4), n = 20:23,
                    group = c("A", "A", "B", "B"))
  for (k in 0:1) {
    exclude <- if (k == 0) 2:4 else 3:4
    fit <- metacor(r, n, data = dat, sm = "ZCOR", subgroup = group,
                   tau.common = TRUE, method.tau = "REML", method.tau.ci = "QP",
                   exclude = exclude)
    expect_equal(fit$k, k)
    expect_length(fit$studlab, nrow(dat))
    expect_identical(which(fit$exclude), exclude)
    expect_equal(fit$df.Q.resid, 0)
    expect_equal(fit$Q.resid, if (k == 0) NA_real_ else 0)
    for (field in c("tau2.resid", "tau.resid", "pval.Q.resid",
                    "H.resid", "I2.resid", "lower.tau2.resid", "upper.tau2.resid",
                    "lower.tau.resid", "upper.tau.resid", "lower.H.resid",
                    "upper.H.resid", "lower.I2.resid", "upper.I2.resid"))
      expect_true(length(fit[[field]]) == 1L && is.na(fit[[field]]), info = field)
    expect_identical(fit$sign.lower.tau.resid, "")
    expect_identical(fit$sign.upper.tau.resid, "")
  }
})

test_that("all wrappers honour exclusions and compute common subgroup intervals", {
  dat <- data.frame(a = c(5, 20, 7, 30, 10, 5, 8, 2),
                    b = c(10, 9, 16, 11, 15, 12, 4, 8),
                    n = 100:107, time = 200:207,
                    mean.e = c(3, 10, 4, 7, 1, 5, 9, 2), mean.c = 2,
                    sd = seq(1, 2, length.out = 8),
                    r = c(0.2, 0.8, 0.1, 0.4, 0.6, 0.1, 0.3, 0.2),
                    group = rep(c("A", "B"), each = 4))
  fits <- list(
    metabin = function(d, ...) metabin(a, n, b, n, data = d, subgroup = group, ...),
    metacont = function(d, ...) metacont(n, mean.e, sd, n, mean.c, sd,
                                        data = d, subgroup = group, ...),
    metacor = function(d, ...) metacor(r, n, data = d, subgroup = group, ...),
    metainc = function(d, ...) metainc(a, time, b, time, data = d, subgroup = group, ...),
    metamean = function(d, ...) metamean(n, mean.e, sd, data = d, subgroup = group, ...),
    metaprop = function(d, ...) metaprop(a, n, data = d, subgroup = group,
                                        method = "Inverse", ...),
    metarate = function(d, ...) metarate(a, time, data = d, subgroup = group,
                                        method = "Inverse", ...))
  fields <- c("tau2.resid", "Q.resid", "df.Q.resid", "I2.resid",
              "lower.tau2.resid", "upper.tau2.resid")
  for (name in names(fits)) {
    fit <- fits[[name]](dat, tau.common = TRUE, method.tau = "REML",
                        method.tau.ci = "QP", exclude = 2)
    reference <- fits[[name]](dat[-2, ], tau.common = TRUE, method.tau = "REML",
                              method.tau.ci = "QP")
    expect_true(is.finite(fit$upper.tau2.resid), info = name)
    expect_equal(fit[fields], reference[fields], info = name)
  }
})

test_that("overall limits are preserved when residual degrees of freedom are zero", {
  effects <- c(0.1, 0.5)
  errors <- c(0.1, 0.2)
  reference <- metagen(effects, errors, method.tau = "REML", method.tau.ci = "QP")
  fit <- metagen(effects, errors, subgroup = c("A", "B"), tau.common = TRUE,
                  method.tau = "REML", method.tau.ci = "QP")
  fields <- c("method.tau.ci", "lower.tau2", "upper.tau2", "lower.tau", "upper.tau")
  expect_true(is.finite(fit$upper.tau2))
  expect_equal(fit[fields], reference[fields])
  expect_equal(fit$df.Q.resid, 0)
  expect_true(is.na(fit$upper.tau2.resid))
  expect_true(is.na(fit$upper.tau.resid))
})

test_that("one residual degree of freedom gives intervals only to nonempty subgroups", {
  fit <- metagen(c(0.1, 0.4, 0.8, 0.2), c(0.1, 0.2, 0.15, 0.2),
                  subgroup = c("A", "A", "B", "C"), exclude = 4,
                  tau.common = TRUE, method.tau = "REML", method.tau.ci = "QP")
  expect_equal(fit$df.Q.resid, 1)
  expect_true(is.finite(fit$upper.tau2.resid))
  expect_true(is.finite(fit$upper.tau.resid))
  for (field in c("lower.tau2", "upper.tau2", "lower.tau", "upper.tau")) {
    bounds <- fit[[paste0(field, ".w")]]
    expect_equal(unname(bounds[c("A", "B")]), rep(fit[[paste0(field, ".resid")]], 2))
    expect_true(is.na(bounds["C"]))
  }
})

test_that("Q-based residual H and I2 intervals are not overwritten", {
  fit <- metagen(c(0.1, 0.4, 0.8, 0.2, 0.6, 1.1),
                  c(0.1, 0.2, 0.15, 0.2, 0.3, 0.1),
                  subgroup = rep(c("A", "B"), each = 3), tau.common = TRUE,
                  method.I2 = "Q", method.tau = "REML", method.tau.ci = "QP")
  H <- meta:::calcH(fit$Q.resid, fit$df.Q.resid, fit$level.hetstat)
  I2 <- meta:::isquared(fit$Q.resid, fit$df.Q.resid, fit$level.hetstat)
  expect_equal(c(fit$lower.H.resid, fit$upper.H.resid), c(H$lower, H$upper))
  expect_equal(c(fit$lower.I2.resid, fit$upper.I2.resid), c(I2$lower, I2$upper))
})

test_that("BJ and Jackson residual intervals work with a single subgroup", {
  for (method in c("BJ", "J")) {
    fit <- metagen(c(0.1, 0.4, 0.8), c(0.1, 0.2, 0.15),
                    subgroup = rep("A", 3), tau.common = TRUE,
                    method.tau = "DL", method.tau.ci = method)
    expect_equal(fit$df.Q.resid, 2)
    expect_true(is.finite(fit$upper.tau2.resid))
    expect_equal(fit$upper.tau2.resid, fit$upper.tau2)
  }
})

test_that("cluster checks and interval methods follow the retained studies", {
  dat <- data.frame(r = c(0.1, 0.2, 0.3, 0.2, 0.4, 0.5, 0.5, 0.6, 0.7, 0.6, 0.8, 0.9),
                    n = 30:41, group = rep(c("A", "B"), each = 6),
                    id = rep(1:6, each = 2))
  fit <- metacor(r, n, data = dat, subgroup = group, cluster = id, rho = 0.2,
                  tau.common = TRUE, method.tau = "REML", method.tau.ci = "PL",
                  exclude = 2)
  reference <- metagen(fit$TE, fit$seTE, subgroup = dat$group, cluster = dat$id,
                       rho = 0.2, tau.common = TRUE, method.tau = "REML",
                       method.tau.ci = "PL", exclude = 2)
  fields <- c("tau2.resid", "Q.resid", "df.Q.resid", "lower.tau2.resid", "upper.tau2.resid")
  expect_true(fit$three.level)
  for (field in fields)
    expect_equal(unname(fit[[field]]), unname(reference[[field]]), info = field)

  excluded <- seq(2, 12, by = 2)
  for (method in c("DL", "REML")) {
    fit <- metacor(r, n, data = dat, subgroup = group, cluster = id, rho = 0.2,
                    tau.common = TRUE, common = TRUE, method.tau = method,
                    method.tau.ci = "PL", exclude = excluded)
    method.ci <- if (method == "DL") "J" else "QP"
    reference <- metacor(r, n, data = dat[-excluded, ], subgroup = group,
                          tau.common = TRUE, method.tau = method, method.tau.ci = method.ci)
    expect_false(fit$three.level)
    expect_true(fit$common)
    expect_identical(fit$method.tau, method)
    expect_identical(fit$method.tau.ci, method.ci)
    expect_equal(fit[fields], reference[fields])
  }
})

test_that("unavailable DL references use ordinary heterogeneity calculations", {
  args <- list(TE = c(0.1, 0.4, 0.8), seTE = c(0.1, 0.2, 0.15),
               method.tau = "DL", method.tau.ci = "J", TE.tau = NULL,
               method.I2 = "Q", level = 0.95, control = list())
  reference <- do.call(meta:::hetcalc, args)
  for (value in c(NA_real_, NaN, Inf, -Inf)) {
    args$TE.tau <- value
    expect_equal(do.call(meta:::hetcalc, args), reference)
  }
  args$TE.tau <- 0
  expect_equal(do.call(meta:::hetcalc, args)$Q, sum((args$TE / args$seTE)^2))
})

test_that("presets and DL references are validated only when used by GLMM-capable wrappers", {
  fit <- metagen(c(0.1, 0.4, 0.8), c(0.1, 0.2, 0.15),
                  method.tau = "DL", tau.preset = 0, TE.tau = -0.1)
  expect_equal(fit$tau2, 0)
  expect_equal(fit$TE.tau, -0.1)
  for (value in list(NA_real_, Inf, c(0, 1))) {
    expect_error(metagen(1:3, rep(0.2, 3), tau.preset = value), "'tau.preset'")
    expect_error(metagen(1:3, rep(0.2, 3), TE.tau = value), "'TE.tau'")
  }
  expect_error(metagen(1:3, rep(0.2, 3), tau.preset = -0.1), "'tau.preset'")

  skip_if_not_installed("lme4")
  expect_warning(
    expect_warning(fit <- metaprop(c(3, 5, 8, 13, 17), rep(30, 5), method = "GLMM",
                                    tau.preset = NA_real_, TE.tau = Inf),
                   "Argument 'TE.tau' not considered for GLMM", fixed = TRUE),
    "Argument 'tau.preset' not considered for GLMM", fixed = TRUE)
  expect_null(fit$tau.preset)
})

subgroup_forest_text <- function(g) {
  c(if (inherits(g, "text"))
      paste(deparse(g$label, width.cutoff = 500L), collapse = " "),
    unlist(lapply(g$children, subgroup_forest_text), use.names = FALSE))
}

subgroup_hetstat_labels <- function(x, tag, squared, ...) {
  grDevices::pdf(NULL, width = 16, height = 12)
  withr::defer(grDevices::dev.off())
  grob <- grid::grid.grabExpr(
    forest(x, layout = "meta", overall.hetstat = FALSE,
           print.I2 = FALSE, print.Q = FALSE, print.pval.Q = FALSE,
           print.tau2 = squared, print.tau = !squared,
           print.tau2.ci = squared, print.tau.ci = !squared,
           digits.tau2 = 4, digits.tau = 4, ...),
    width = 16, height = 12)
  labels <- subgroup_forest_text(grob)
  labels[grepl(tag, labels, fixed = TRUE)]
}

test_that("residual bound signs appear in print and forest", {
  dat <- data.frame(yi = c(0, 0.01, -0.01, 2, 2.01, 1.99), se = 0.2,
                    group = rep(c("A", "B"), each = 3))
  fit <- metagen(yi, se, data = dat, subgroup = group, tau.common = TRUE,
                  method.tau = "REML", method.tau.ci = "QP", level.hetstat = 0.95)
  direct <- metafor::rma.uni(yi, sei = se, mods = ~ group, data = dat,
                             method = "REML")
  limits <- confint(direct, level = 95)
  expect_identical(c(limits$lb.sign, limits$ub.sign), c("<", "<"))
  expect_identical(fit$sign.lower.tau.resid, limits$lb.sign)
  expect_identical(fit$sign.upper.tau.resid, limits$ub.sign)
  expect_identical(c(fit$sign.lower.tau, fit$sign.upper.tau), c("", ""))

  printed <- capture.output(print(
    fit, print.tau2 = TRUE, print.tau = TRUE, print.tau2.ci = TRUE,
    print.tau.ci = TRUE, digits.tau2 = 4, digits.tau = 4, details.methods = FALSE))
  heading <- grep("^Quantifying residual heterogeneity", printed)
  expect_length(heading, 1L)
  interval <- "[<0.0000; <0.0000]"
  for (stat in c("tau^2", "tau"))
    expect_match(printed[heading + 1L], paste(stat, "= 0", interval), fixed = TRUE)

  for (squared in c(TRUE, FALSE)) {
    drawn <- subgroup_hetstat_labels(fit, "ISSUE128_RESIDUAL", squared,
                                     resid.hetstat = TRUE,
                                     resid.hetlab = "ISSUE128_RESIDUAL")
    expect_length(drawn, 1L)
    expect_match(drawn, interval, fixed = TRUE)
  }
})

test_that("forest shows tau intervals by default for a subgroup with two usable studies", {
  fit <- metagen(c(0, 0.4, 9, 1, 1.7, 1.2), rep(0.2, 6),
                  subgroup = rep(c("A", "B"), each = 3), exclude = 3,
                  tau.common = FALSE, method.tau = "REML", method.tau.ci = "QP",
                  level.hetstat = 0.95)
  expect_equal(fit$k.w, c(A = 2, B = 3))
  for (squared in c(TRUE, FALSE)) {
    stat <- if (squared) "tau2" else "tau"
    lower <- fit[[paste0("lower.", stat, ".w")]]
    upper <- fit[[paste0("upper.", stat, ".w")]]
    expect_true(all(is.finite(lower) & is.finite(upper) & lower < upper))
    intervals <- sprintf("[%.4f; %.4f]", lower, upper)
    drawn <- subgroup_hetstat_labels(fit, "ISSUE128_SUBGROUP", squared,
                                     hetstat = TRUE, hetlab = "ISSUE128_SUBGROUP",
                                     resid.hetstat = FALSE)
    expect_length(drawn, 2L)
    for (i in seq_along(intervals))
      expect_match(drawn[i], intervals[i], fixed = TRUE)

    hidden <- subgroup_hetstat_labels(fit, "ISSUE128_SUBGROUP", squared,
                                      hetstat = TRUE, hetlab = "ISSUE128_SUBGROUP",
                                      resid.hetstat = FALSE,
                                      print.tau2.ci.subgroup = FALSE,
                                      print.tau.ci.subgroup = FALSE)
    expect_length(hidden, 2L)
    expect_false(any(grepl("[", hidden, fixed = TRUE)))
  }
})

test_that("three-level residual PL bounds match an independent moderator fit", {
  dat <- data.frame(
    yi = c(0.1, 0.6, 12, -0.4, 0.4, 0.7, 1.5, 2, 2.7, 1.6, 2.6, 2.7, 3.8),
    se = c(0.1, 0.2, 0.1, rep(c(0.15, 0.1, 0.2), length.out = 10)),
    cluster = c(1, 1, 2, 2, 2, rep(3:6, each = 2)),
    group = rep(c("A", "B"), c(7, 6)), id = seq_len(13))
  rho <- 0.6
  fit <- metagen(yi, se, data = dat, cluster = cluster, subgroup = group,
                  exclude = 3, rho = rho, tau.common = TRUE, method.tau = "REML",
                  method.tau.ci = "PL", level.hetstat = 0.9)
  expect_true(fit$three.level)
  expect_identical(which(fit$exclude), 3L)

  retained <- dat[-3L, ]
  V <- metafor::vcalc(vi = retained$se^2, cluster = retained$cluster,
                       obs = retained$id, rho = rho)
  direct <- metafor::rma.mv(yi, V = V, mods = ~ group,
                             random = ~ 1 | cluster / id, data = retained,
                             method = "REML")
  limits <- lapply(1:2, function(i) confint(direct, sigma2 = i, level = 90))
  expect_equal(unname(fit$tau2.resid), direct$sigma2)
  expect_equal(fit$Q.resid, direct$QE)
  expect_equal(fit$df.Q.resid, nrow(retained) - 2L)
  for (stat in c("tau2", "tau")) {
    rows <- if (stat == "tau2") paste0("sigma^2.", 1:2) else paste0("sigma.", 1:2)
    for (bound in c("lower", "upper")) {
      column <- if (bound == "lower") "ci.lb" else "ci.ub"
      expected <- vapply(1:2, function(i) limits[[i]]$random[rows[i], column],
                          numeric(1))
      field <- paste(bound, stat, "resid", sep = ".")
      expect_true(all(is.finite(expected)))
      expect_equal(unname(fit[[field]]), expected, tolerance = 1e-6)
    }
  }
  expect_false(isTRUE(all.equal(fit$upper.tau2.resid, fit$upper.tau2)))
})
