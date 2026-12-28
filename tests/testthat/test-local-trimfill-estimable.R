trimfill_aux_fields <- c(
  "n.e", "n.c", "n", "event.e", "event.c", "event",
  "time.e", "time.c", "time", "cor", "mean.e", "mean.c", "sd.e", "sd.c"
)

local_trimfill_count <- function(k0, .env = parent.frame()) {
  testthat::local_mocked_bindings(
    estimate.missing = function(...) list(res0 = k0, res0.plus = k0),
    .package = "meta", .env = .env
  )
}

trimfill_fixture <- function() {
  x <- metagen(c(0.7, -0.3, 1.1, 0.2, -0.6, 0.5, 0.9, -0.1),
               c(0.21, 0.12, 0.34, 0.18, 0.29, 0.16, 0.38, 0.25),
               studlab = paste0("study_", seq_len(8)),
               method.tau = "DL", method.tau.ci = "")
  # Distinct values expose permutation errors in every auxiliary vector.
  for (i in seq_along(trimfill_aux_fields))
    x[[trimfill_aux_fields[i]]] <- i * 100 + seq_along(x$TE)
  x
}

trimfill_reference <- function(x, selected, left) {
  ref <- metagen(x$TE[selected], x$seTE[selected],
                 studlab = x$studlab[selected], sm = x$sm,
                 method.tau = x$method.tau, method.tau.ci = x$method.tau.ci)
  for (field in trimfill_aux_fields)
    if (!is.null(x[[field]]))
      ref[[field]] <- x[[field]][selected]
  trimfill(ref, left = left)
}

expect_trimfill_alignment <- function(tf, x, ref, selected, k0) {
  n_original <- length(x$TE)
  originals <- seq_len(n_original)
  filled <- n_original + seq_len(k0)
  ref_filled <- sum(selected) + seq_len(k0)

  expect_s3_class(tf, "trimfill")
  expect_equal(tf$k0, k0)
  expect_equal(tf$k, sum(selected) + k0)
  expect_length(tf$TE, n_original + k0)
  expect_equal(tf$k.all, n_original + k0)
  expect_identical(tf$studlab[originals], x$studlab)
  expect_equal(tf$TE[originals], x$TE)
  expect_equal(tf$seTE[originals], x$seTE)
  expect_identical(tf$trimfill, c(rep(FALSE, n_original), rep(TRUE, k0)))
  expect_true(all(tf$mirror[which(!selected)]))
  expect_true(all(tf$w.common[which(!selected)] == 0))
  expect_true(all(tf$w.random[which(!selected)] == 0))
  if (any(x$exclude)) {
    expect_identical(tf$exclude, c(x$exclude, rep(NA, k0)))
  } else {
    expect_null(tf$exclude)
  }

  pooled <- c("TE.common", "seTE.common", "lower.common", "upper.common",
              "statistic.common", "pval.common", "TE.random", "seTE.random",
              "lower.random", "upper.random", "statistic.random", "pval.random",
              "tau2", "Q", "df.Q", "pval.Q", "H", "I2", "Rb")
  for (field in pooled)
    expect_equal(tf[[field]], ref[[field]], info = field)

  fields <- c("studlab", "TE", "seTE", "statistic", "pval", "df",
              "lower", "upper", "w.common", "w.random", "exclude",
              "trimfill", "mirror", trimfill_aux_fields)
  for (field in fields) {
    if (!is.null(tf[[field]]))
      expect_equal(length(tf[[field]]), length(tf$TE), info = field)
  }
  selected_positions <- which(selected)
  for (field in c("TE", "seTE", "statistic", "pval", "lower", "upper",
                  "w.common", "w.random", "mirror", trimfill_aux_fields)) {
    if (!is.null(x[[field]]) || field %in% c("mirror", "w.common", "w.random")) {
      expect_equal(tf[[field]][selected_positions],
                   ref[[field]][seq_len(sum(selected))], info = field)
      expect_equal(tf[[field]][filled], ref[[field]][ref_filled], info = field)
    }
  }
  expect_identical(tf$studlab[filled], ref$studlab[ref_filled])
  for (field in trimfill_aux_fields) {
    if (!is.null(x[[field]])) {
      expect_equal(tf[[field]][originals], x[[field]], info = field)
      if (k0 > 0) {
        donors <- match(sub("^Filled: ", "", tf$studlab[filled]), x$studlab)
        expect_equal(tf[[field]][filled], x[[field]][donors], info = field)
      }
    }
  }
}

test_that("trimfill filters studies and restores order and all auxiliary fields", {
  for (scenario in c("none", "all_false", "excluded", "inestimable", "mixed")) {
    x <- trimfill_fixture()
    if (scenario != "none")
      x$exclude <- rep(FALSE, length(x$TE))
    if (scenario %in% c("excluded", "mixed"))
      x$exclude[c(2, 7)] <- TRUE
    if (scenario %in% c("inestimable", "mixed")) {
      x$TE[c(3, 5)] <- c(NA_real_, Inf)
      x$seTE[8] <- Inf
    }
    selected <- is.finite(x$TE) & is.finite(x$seTE) & x$seTE > 0
    if (!is.null(x$exclude))
      selected <- selected & !x$exclude
    original <- x
    for (left in c(TRUE, FALSE)) {
      for (k0 in 0:1) {
        local_trimfill_count(k0)
        ref <- trimfill_reference(x, selected, left)
        if (scenario %in% c("inestimable", "mixed")) {
          expect_warning(tf <- trimfill(x, left = left),
                          "Trim-and-fill: 3 studies with a non-estimable effect omitted.",
                         fixed = TRUE)
        } else {
          expect_no_condition(tf <- trimfill(x, left = left))
        }
        expect_trimfill_alignment(tf, x, ref, selected, k0)
        expect_identical(x, original)
      }
    }
  }
})

test_that("automatic trimfill direction uses the selected regression slope", {
  local_trimfill_count(1)
  for (effect_sign in c(1, -1)) {
    x <- trimfill_fixture()
    x$TE <- effect_sign * x$TE
    slope <- meta:::linregcore(x$TE, x$seTE)$slope
    old_egger <- metabias(x, method.bias = "Egger", k.min = 3)
    expect_equal(unname(old_egger$estimate[1]), unname(slope))
    expected_left <- as.logical(sign(slope) == 1)
    automatic <- trimfill(x)
    explicit <- trimfill(x, left = expected_left)
    expect_identical(automatic$left, expected_left)
    expect_equal(automatic$TE, explicit$TE)
    expect_equal(automatic$TE.random, explicit$TE.random)

    x$exclude <- c(TRUE, rep(FALSE, 7))
    x$TE[3] <- NA_real_
    selected <- !x$exclude & is.finite(x$TE)
    expected_left <- as.logical(sign(meta:::linregcore(
      x$TE[selected], x$seTE[selected])$slope) == 1)
    expect_warning(automatic <- trimfill(x),
                   "Trim-and-fill: 1 study with a non-estimable effect omitted.", fixed = TRUE)
    ref <- trimfill_reference(x, selected, expected_left)
    expect_identical(automatic$left, expected_left)
    expect_equal(automatic$TE.random, ref$TE.random)
    expect_equal(automatic$TE[automatic$trimfill], ref$TE[ref$trimfill])
  }
})

test_that("equal precision requires direction only when it is automatic", {
  local_trimfill_count(0)
  x <- metagen(c(-0.2, 0.3, 0.8, 0.1), rep(0.2, 4),
               method.tau = "DL", method.tau.ci = "")
  expect_error(trimfill(x), "Provide the direction", fixed = TRUE)
  for (left in c(TRUE, FALSE)) {
    expect_no_condition(tf <- trimfill(x, left = left))
    expect_equal(tf$TE, x$TE)
    expect_identical(tf$left, left)
    expect_equal(tf$TE.random, x$TE.random)
  }
  # Precision must be checked after, not before, study selection.
  x$exclude <- c(TRUE, FALSE, FALSE, FALSE)
  x$seTE[1] <- 0.5
  expect_error(trimfill(x), "Provide the direction", fixed = TRUE)
})

test_that("trimfill rejects empty selections and warns below three studies", {
  x <- trimfill_fixture()
  x$TE[] <- NA_real_
  expect_error(trimfill(x, left = TRUE),
               "Trim-and-fill: no studies with estimable effect available.", fixed = TRUE)
  x <- trimfill_fixture()
  x$exclude <- rep(TRUE, length(x$TE))
  expect_error(trimfill(x, left = FALSE),
               "Trim-and-fill: no studies with estimable effect available.", fixed = TRUE)

  for (n_selected in 1:2) {
    x <- trimfill_fixture()
    x$exclude <- seq_along(x$TE) > n_selected
    expect_warning(tf <- trimfill(x, left = TRUE),
                   "Minimal number of three studies", fixed = TRUE)
    expect_null(tf)
  }
  x <- trimfill_fixture()
  x$TE[3:8] <- NA_real_
  expect_warning(
    expect_warning(tf <- trimfill(x, left = FALSE),
                   "Trim-and-fill: 6 studies with a non-estimable effect omitted.", fixed = TRUE),
    "Minimal number of three studies", fixed = TRUE
  )
  expect_null(tf)
  local_trimfill_count(0)
  x <- trimfill_fixture()
  x$exclude <- seq_along(x$TE) > 3
  expect_no_condition(tf <- trimfill(x, left = TRUE))
  expect_equal(tf$k, 3)
})

test_that("real missing-effect and perfect-correlation objects remain plottable", {
  grDevices::pdf(NULL)
  device <- grDevices::dev.cur()
  withr::defer(grDevices::dev.off(device))
  fixtures <- list(
    metagen(c(0.2, NA, -0.3, 0.7, 0.1, 0.6),
            c(0.1, 0.2, 0.3, 0.15, 0.22, 0.18),
            studlab = paste0("generic_", 1:6),
            exclude = c(FALSE, FALSE, TRUE, FALSE, FALSE, FALSE),
            method.tau = "DL", method.tau.ci = ""),
    metacor(c(1, 0.1, 0.2, 0.3, 0.4, -0.2), c(20, 25, 30, 40, 50, 35),
            studlab = paste0("correlation_", 1:6),
            exclude = c(FALSE, TRUE, FALSE, FALSE, FALSE, FALSE),
            method.tau = "DL", method.tau.ci = "")
  )
  expect_false(is.finite(fixtures[[2]]$TE[1]))
  for (x in fixtures) {
    original <- x
    selected <- is.finite(x$TE) & is.finite(x$seTE) & x$seTE > 0 & !x$exclude
    for (k0 in 0:1) {
      local_trimfill_count(k0)
      ref <- trimfill_reference(x, selected, FALSE)
      expect_warning(tf <- trimfill(x, left = FALSE),
                     "Trim-and-fill: 1 study with a non-estimable effect omitted.", fixed = TRUE)
      expect_trimfill_alignment(tf, x, ref, selected, k0)
      expect_warning(funnel(tf), "Funnel plot: 1 study with a non-estimable effect omitted.",
                     fixed = TRUE)
      expect_no_error(forest(tf))
      expect_identical(x, original)
    }
  }
})

test_that("trimfill prints perfect correlations without adding them to the fit", {
  x <- metacor(c(1, 0.1, 0.2, 0.3, 0.4), c(20, 20, 30, 40, 50),
                sm = "ZCOR", studlab = c("Boundary", LETTERS[1:4]))
  expect_warning(tf <- trimfill(x), "Trim-and-fill: 1 study with a non-estimable effect omitted.",
                 fixed = TRUE)
  expect_output(print(summary(tf)), "Boundary[[:space:]]+1\\.0000")
  expect_equal(tf$k, x$k + tf$k0)
  expect_equal(tf$w.random[1], 0)
  expect_null(tf$exclude)
})
