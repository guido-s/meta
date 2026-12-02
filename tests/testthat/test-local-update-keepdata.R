local_keepdata_fixture <- function() {
  data.frame(label = paste0("Study ", 1:5),
             original_only = 1:5,
             event.e = c(0, 4, 9, 2, 12), n.e = c(30, 45, 50, 35, 60),
             event.c = c(3, 0, 6, 5, 8), n.c = c(32, 40, 55, 38, 65),
             time.e = c(90, 120, 150, 100, 180),
             time.c = c(95, 110, 160, 105, 190),
             TE = c(-0.4, 0.1, 0.6, -0.2, 0.8),
             seTE = c(0.2, 0.3, 0.25, 0.35, 0.4),
             mean.e = c(5, 6, 8, 4, 9), mean.c = c(4, 7, 6, 5, 7),
             sd.e = c(2, 3, 2, 4, 3), sd.c = c(3, 2, 4, 3, 2),
             cor = c(0.2, 0.4, 0.1, 0.5, 0.3),
             wc = c(2, 7, 3, 11, 5), wr = c(13, 3, 8, 2, 6))
}

local_keepdata_fit <- function(type, keepdata, ...) {
  d <- local_keepdata_fixture()
  args <- switch(type,
    bin = list(event.e = d$event.e, n.e = d$n.e,
               event.c = d$event.c, n.c = d$n.c, method = "Inverse", sm = "OR"),
    inc = list(event.e = d$event.e, time.e = d$time.e,
               event.c = d$event.c, time.c = d$time.c, method = "Inverse"),
    prop = list(event = d$event.e, n = d$n.e, method = "Inverse", sm = "PLOGIT"),
    rate = list(event = d$event.e, time = d$time.e, sm = "IRLN"),
    gen = list(TE = d$TE, seTE = d$seTE),
    cont = list(n.e = d$n.e, mean.e = d$mean.e, sd.e = d$sd.e,
                n.c = d$n.c, mean.c = d$mean.c, sd.c = d$sd.c, sm = "MD"),
    cor = list(cor = d$cor, n = d$n.e),
    mean = list(n = d$n.e, mean = d$mean.e, sd = d$sd.e))
  args <- modifyList(c(args, list(data = d, studlab = d$label, exclude = rep(FALSE, 5),
                                 keepdata = keepdata, method.tau = "DL")),
                     list(...), keep.null = TRUE)
  do.call(get(paste0("meta", type), mode = "function"), args)
}

local_keepdata_numeric <- function(x) {
  x[c("TE", "seTE", "lower", "upper", "TE.common", "seTE.common",
      "lower.common", "upper.common", "TE.random", "seTE.random",
      "lower.random", "upper.random", "w.common", "w.random",
      "Q", "df.Q", "pval.Q", "tau2", "tau", "I2", "H")]
}

for (type in c("bin", "inc", "prop", "rate", "gen", "cont", "cor", "mean")) {
  for (keep in c(TRUE, FALSE)) {
    test_that(paste(type, "updates use retained internal data; keepdata", keep), {
      m <- local_keepdata_fit(type, keep)
      expect_true(is.data.frame(m$data))
      expect_equal(nrow(m$data), 5L)
      expect_true(all(c(".studlab", ".exclude") %in% names(m$data)))
      expect_identical("original_only" %in% names(m$data), keep)
      expect_null(m[[".cc"]])
      expect_equal(local_keepdata_numeric(update(m, keepdata = keep)),
                   local_keepdata_numeric(m))

      changed <- update(m, level = 0.9, level.ma = 0.9, keepdata = keep)
      fresh <- local_keepdata_fit(type, keep, level = 0.9, level.ma = 0.9)
      expect_equal(local_keepdata_numeric(changed), local_keepdata_numeric(fresh))
      expect_identical(changed$keepdata, keep)
      expect_null(changed[[".cc"]])

      stripped <- update(m, keepdata = FALSE)
      expect_false("original_only" %in% names(stripped$data))
      expect_true(all(names(m$data)[startsWith(names(m$data), ".")] %in%
                        names(stripped$data)))
      restored <- update(stripped, keepdata = TRUE)
      expect_false("original_only" %in% names(restored$data))
      expect_equal(local_keepdata_numeric(restored), local_keepdata_numeric(m))
    })
  }
}

test_that("bare internal subset, labels and exclusions work without supplied columns", {
  d <- local_keepdata_fixture()
  for (keep in c(TRUE, FALSE)) {
    m <- local_keepdata_fit("gen", keep)
    u <- update(m, subset = .TE > 0, studlab = paste0(.studlab, " revised"),
                exclude = .seTE > 0.35, keepdata = keep)
    fresh <- local_keepdata_fit("gen", keep, subset = d$TE > 0,
                               studlab = paste0(d$label, " revised"),
                               exclude = d$seTE > 0.35)
    expect_equal(local_keepdata_numeric(u), local_keepdata_numeric(fresh))
    expect_equal(u$studlab, fresh$studlab)
    expect_equal(u$exclude, fresh$exclude)
    if (keep)
      expect_equal(local_keepdata_numeric(update(m, subset = original_only > 2)),
                   local_keepdata_numeric(local_keepdata_fit("gen", keep,
                                                             subset = 3:5)))
    else
      expect_error(update(m, subset = original_only > 2))
  }
})

for (type in c("bin", "inc", "prop", "rate")) {
  for (keep in c(TRUE, FALSE)) {
    test_that(paste(type, "evaluates bare increment expressions; keepdata", keep), {
      m <- local_keepdata_fit(type, keep, incr = 0.5, method.incr = "all")
      paired <- type %in% c("bin", "inc")
      requested <- if (paired) m$data$.incr.e * 2 else m$data$.incr * 2
      u <- if (paired)
        update(m, incr = .incr.e * 2, keepdata = keep)
      else
        update(m, incr = .incr * 2, keepdata = keep)
      fresh <- if (paired)
        local_keepdata_fit(type, keep, incr = requested)
      else
        local_keepdata_fit(type, keep, incr = requested, method.incr = "all")
      expect_equal(local_keepdata_numeric(u), local_keepdata_numeric(fresh))
      expect_equal(u$method.incr, fresh$method.incr)
      expect_equal(local_keepdata_numeric(update(u, keepdata = keep)),
                   local_keepdata_numeric(fresh))

      if (paired) {
        arms <- update(m, incr.e = .incr.e * 2, incr.c = .incr.c * 3,
                       keepdata = keep)
        fresh.arms <- local_keepdata_fit(type, keep,
                                         incr.e = m$data$.incr.e * 2,
                                         incr.c = m$data$.incr.c * 3)
        expect_equal(local_keepdata_numeric(arms),
                     local_keepdata_numeric(fresh.arms))
      }
    })
  }
}

for (keep in c(TRUE, FALSE)) {
  test_that(paste("custom weights retain full row alignment; keepdata", keep), {
    d <- local_keepdata_fixture()
    m <- local_keepdata_fit("gen", keep, subset = c(5, 2, 1),
                           exclude = c(FALSE, TRUE, FALSE, FALSE, FALSE),
                           weights.common = d$wc, weights.random = d$wr)
    before <- serialize(m, NULL)
    expect_equal(m$data$.weights.common, d$wc)
    expect_equal(m$data$.weights.random, d$wr)
    expect_equal(m$weights.common, d$wc[c(5, 2, 1)])
    expect_equal(m$weights.random, d$wr[c(5, 2, 1)])
    u <- update(m, keepdata = keep)
    expect_equal(local_keepdata_numeric(u), local_keepdata_numeric(m))
    expect_equal(local_keepdata_numeric(update(u, keepdata = keep)),
                 local_keepdata_numeric(m))

    changed <- update(u, subset = c(4, 1, 2), keepdata = keep)
    fresh <- local_keepdata_fit("gen", keep, subset = c(4, 1, 2),
                               exclude = c(FALSE, TRUE, FALSE, FALSE, FALSE),
                               weights.common = d$wc, weights.random = d$wr)
    expect_equal(local_keepdata_numeric(changed), local_keepdata_numeric(fresh))
    expect_equal(changed$data$.weights.common, d$wc)
    expect_equal(changed$data$.weights.random, d$wr)
    capture.output(print(m))
    expect_identical(serialize(m, NULL), before)
  })

  test_that(paste("explicit weights are evaluated and override omissions; keepdata", keep), {
    d <- local_keepdata_fixture()
    m <- local_keepdata_fit("gen", keep, weights.common = d$wc,
                           weights.random = d$wr, subset = c(5, 2, 1))
    numeric <- update(m, weights.common = d$wc + 4,
                      weights.random = d$wr * 2, keepdata = keep)
    bare <- update(m, weights.common = .weights.common + 4,
                   weights.random = .weights.random * 2, keepdata = keep)
    fresh <- local_keepdata_fit("gen", keep, weights.common = d$wc + 4,
                               weights.random = d$wr * 2, subset = c(5, 2, 1))
    expect_equal(local_keepdata_numeric(bare), local_keepdata_numeric(fresh))
    expect_equal(local_keepdata_numeric(numeric), local_keepdata_numeric(fresh))
    common <- update(m, weights.common = .weights.common + 4, keepdata = keep)
    random <- update(m, weights.random = .weights.random * 2, keepdata = keep)
    expect_equal(local_keepdata_numeric(common), local_keepdata_numeric(
      local_keepdata_fit("gen", keep, weights.common = d$wc + 4,
                         weights.random = d$wr, subset = c(5, 2, 1))))
    expect_equal(local_keepdata_numeric(random), local_keepdata_numeric(
      local_keepdata_fit("gen", keep, weights.common = d$wc,
                         weights.random = d$wr * 2, subset = c(5, 2, 1))))

    shared <- update(m, weights = .weights.common + 2, keepdata = keep)
    expect_equal(local_keepdata_numeric(shared), local_keepdata_numeric(
      local_keepdata_fit("gen", keep, weights = d$wc + 2, subset = c(5, 2, 1))))
    expect_equal(local_keepdata_numeric(shared), local_keepdata_numeric(
      update(m, weights = d$wc + 2, keepdata = keep)))
    cleared <- update(shared, weights = NULL, keepdata = keep)
    expect_null(cleared$weights.common)
    expect_null(cleared$weights.random)
    expect_false(any(c(".weights.common", ".weights.random") %in%
                       names(cleared$data)))
    expect_equal(local_keepdata_numeric(cleared), local_keepdata_numeric(
      local_keepdata_fit("gen", keep, subset = c(5, 2, 1))))
    expect_equal(local_keepdata_numeric(update(cleared, keepdata = keep)),
                 local_keepdata_numeric(cleared))
  })
}

test_that("continuity correction metadata belongs to merged objects only", {
  for (keep in c(TRUE, FALSE)) {
    m <- local_keepdata_fit("bin", keep)
    u <- update(m, incr = 1, keepdata = keep)
    expect_null(m[[".cc"]])
    expect_null(u[[".cc"]])
    merged <- metamerge(m, u)
    expect_false(is.null(merged[[".cc"]]))
    before <- serialize(merged, NULL)
    capture.output(print(merged))
    expect_identical(serialize(merged, NULL), before)
  }
})
