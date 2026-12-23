studlab_rownames_data <- function() {
  data.frame(MD = c(0.1, 0.3, 0.2, 0.4),
              seMD = c(0.05, 0.08, 0.06, 0.07),
              event.e = c(5, 8, 12, 16), n.e = rep(100, 4),
              event.c = c(3, 6, 9, 13), n.c = rep(100, 4),
              time.e = c(1000, 1200, 1400, 1600),
              time.c = c(1100, 1300, 1500, 1700),
              mean.e = c(12, 14, 10, 13), sd.e = c(2, 3, 2, 2.5),
              mean.c = c(10, 11, 9, 12), sd.c = c(2, 2.5, 2, 3),
              cor = c(0.1, 0.3, 0.2, 0.4),
              label = c("A", "B", "C", "D"),
              row.names = c("Study A", "Study B", "Study C", "Study D"))
}

test_that("meta-analysis constructors use data row names as study labels", {
  dat <- studlab_rownames_data()[c(3, 1, 4, 2), ]
  calls <- list(
    metabin = quote(metabin(event.e, n.e, event.c, n.c)),
    metacont = quote(metacont(n.e, mean.e, sd.e, n.c, mean.c, sd.c)),
    metacor = quote(metacor(cor, n.e)),
    metagen = quote(metagen(MD, seMD)),
    metainc = quote(metainc(event.e, time.e, event.c, time.c)),
    metamean = quote(metamean(n.e, mean.e, sd.e)),
    metaprop = quote(metaprop(event.e, n.e, method = "Inverse")),
    metarate = quote(metarate(event.e, time.e)))

  for (call in calls) {
    call$data <- quote(dat)
    call$studlab <- quote(rownames())
    call$method.tau <- "DL"
    expect_no_condition(m <- eval(call))
    expect_identical(m$studlab, rownames(dat))
    expect_identical(m$data$.studlab, rownames(dat))

    explicit <- call
    explicit$studlab <- quote(rownames(dat))
    reference <- eval(explicit)
    expect_identical(m$studlab, reference$studlab)
    expect_equal(m$TE, reference$TE)
    expect_equal(m$seTE, reference$seTE)
    expect_equal(m$TE.common, reference$TE.common)
    expect_equal(m$TE.random, reference$TE.random)

    for (subset in list(c(4, 2), c(TRUE, FALSE, TRUE, FALSE))) {
      selected <- call
      selected$subset <- subset
      fit <- eval(selected)
      expect_identical(fit$studlab, rownames(dat)[subset])
      expect_equal(fit$TE, m$TE[subset])
      expect_identical(fit$data$.studlab, rownames(dat))
    }

    labelled <- call
    labelled$studlab <- quote(label)
    expect_identical(eval(labelled)$studlab, dat$label)
    labelled$studlab <- quote(paste("Trial", label))
    expect_identical(eval(labelled)$studlab, paste("Trial", dat$label))
    labelled$studlab <- NULL
    expect_equal(eval(labelled)$studlab, seq_len(nrow(dat)))

    automatic <- dat
    rownames(automatic) <- NULL
    automatic.call <- call
    automatic.call$data <- quote(automatic)
    expect_identical(eval(automatic.call)$studlab, rownames(automatic))

    updated <- update(m, subset = c(4, 2))
    expect_identical(updated$studlab, rownames(dat)[c(4, 2)])
    updated <- update(m, studlab = rownames(), subset = c(4, 2))
    expect_identical(updated$studlab, rownames(dat)[c(4, 2)])
    replacement <- dat
    rownames(replacement) <- paste("New", seq_len(nrow(dat)))
    updated <- update(m, data = replacement, studlab = rownames())
    expect_identical(updated$studlab, rownames(replacement))
  }
})

test_that("conversion constructors accept rownames() with raw input data", {
  dat <- studlab_rownames_data()
  for (call in list(quote(or2smd(dat$MD, dat$seMD)),
                    quote(smd2or(dat$MD, dat$seMD)))) {
    call$data <- quote(dat)
    call$studlab <- quote(rownames())
    capture.output(m <- eval(call))
    expect_identical(m$studlab, rownames(dat))

    explicit <- call
    explicit$studlab <- quote(rownames(dat))
    capture.output(reference <- eval(explicit))
    expect_equal(m$TE, reference$TE)
    expect_equal(m$seTE, reference$seTE)

    call$subset <- c(TRUE, FALSE, TRUE, FALSE)
    capture.output(selected <- eval(call))
    expect_identical(selected$studlab, rownames(dat)[c(1, 3)])
  }
})

test_that("GLMM constructors share row-name study-label handling", {
  skip_if_not_installed("lme4")
  dat <- studlab_rownames_data()
  calls <- list(
    quote(metabin(event.e, n.e, event.c, n.c, method = "GLMM")),
    quote(metainc(event.e, time.e, event.c, time.c, method = "GLMM")),
    quote(metaprop(event.e, n.e, method = "GLMM")),
    quote(metarate(event.e, time.e, method = "GLMM")))
  for (call in calls) {
    call$data <- quote(dat)
    call$studlab <- quote(rownames())
    m <- eval(call)
    expect_identical(m$studlab, rownames(dat))
    expect_identical(m$data$.studlab, rownames(dat))
  }
})
