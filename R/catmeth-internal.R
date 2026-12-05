text_meth <- function(x, i, random, method) {
  #
  if (x$method[i] == "MH" & x$model[i] == "common")
    txt <- text_MH(x, i, random)
  else if (x$method[i] == "Peto")
    txt <- text_Peto(x, i, random)
  else if (x$method[i] == "Inverse" |
           (x$method[i] == "MH" & x$model[i] == "random"))
    txt <- text_Inverse(x, i, random, method)
  else if (x$method[i] == "GLMM")
    txt <- text_GLMM(x, i, random, method)
  else if (x$method[i] == "LRP")
    txt <- text_LRP(x, i, random, method)
  else if (x$method[i] == "Cochran")
    txt <- text_Cochran(x, i, random)
  else if (x$method[i] == "SSW")
    txt <- text_SSW(x, i, random)
  else if (x$method[i] != "") 
    txt <- paste("\n-", x$method[i])
  else
    txt <- ""
  #
  txt
}


text_MH <- function(x, i, random) {
  txt <- "\n- Mantel-Haenszel method"
  #
  if (random)
    txt <- paste0(txt, " (", gs("text.w.common"), " effect model)")
  #
  txt
}


text_cc_metabin <- function(x, meth, cc, common, random, show.mh,
                            individual = TRUE, forest = FALSE) {
  if (x$sm == "ASD")
    return("")
  text_cc_results(x, meth, cc, common, random, individual, forest, show.mh)
}


text_cc_metainc <- function(x, meth, cc, common, random, show.mh,
                            individual = TRUE, forest = FALSE) {
  text_cc_results(x, meth, cc, common, random, individual, forest, show.mh)
}


cc_data <- function(x, correction = NULL) {
  stored <- x[[".cc"]]
  #
  if (!is.null(stored)) {
    if (length(x$lower.common) == 0)
      stored$common <- list()
    if (length(x$lower.random) == 0)
      stored$random <- list()
    return(stored)
  }
  #
  binary <- inherits(x, "metabin")
  incidence <- inherits(x, "metainc")
  single <- inherits(x, c("metaprop", "metarate"))
  #
  data <- x$data
  #
  if (!is.null(data) && !is.null(x$subset))
    data <- data[x$subset, , drop = FALSE]
  #
  if (binary)
    columns <- c(".event.e", ".n.e", ".event.c", ".n.c")
  else if (incidence)
    columns <- c(".event.e", ".time.e", ".event.c", ".time.c")
  else if (single) {
    columns <- ".event"
    #
    if (inherits(x, "metaprop"))
      columns <- c(columns, ".n")
    else
      columns <- c(columns, ".time")
  }
  else
    columns <- character()
  #
  if (binary || incidence)
    increment.columns <- c(".incr.e", ".incr.c")
  else
    increment.columns <- ".incr"
  #
  internal <-
    length(columns) > 0 && all(c(columns, increment.columns) %in% names(data))
  #
  if (!is.null(correction))
    n <- length(correction$valid)
  else if (internal)
    n <- nrow(data)
  else
    n <- length(x$TE)
  #
  if (binary || incidence) {
    if (internal)
      event.e <- data[[columns[1]]]
    else
      event.e <- x$event.e
    #
    if (internal)
      denominator.e <- data[[columns[2]]]
    else if (binary)
      denominator.e <- x$n.e
    else
      denominator.e <- x$time.e
    #
    if (internal)
      event.c <- data[[columns[3]]]
    else
      event.c <- x$event.c
    #
    if (internal)
      denominator.c <- data[[columns[4]]]
    else if (binary)
      denominator.c <- x$n.c
    else
      denominator.c <- x$time.c
  }
  else if (single) {
    if (internal)
      event <- data[[columns[1]]]
    else
      event <- x$event
    #
    if (internal)
      denominator <- data[[columns[2]]]
    else if (inherits(x, "metaprop"))
      denominator <- x$n
    else
      denominator <- x$time
  }
  #
  method <- replaceNULL(x$method[1], replaceNULL(x$method.random[1], ""))
  #
  if (inherits(x, "metamerge"))
    amount <- x$incr[1]
  else
    amount <- x$incr
  #
  rule <- replaceNULL(x$method.incr[1], NA_character_)
  #
  if (binary && method %in% c("Peto", "GLMM") && !isTRUE(rule == "user"))
    rule <- "only0"
  #
  if (is.null(correction)) {
    valid <- rep(FALSE, n)
    increments <- matrix(0, n, if (binary || incidence) 2 else 1)
    #
    if (binary || incidence) {
      valid <- is.finite(event.e) & is.finite(event.c) &
        event.e >= 0 & event.c >= 0 &
        is.finite(denominator.e) & is.finite(denominator.c) &
        denominator.e > 0 & denominator.c > 0
      #
      if (binary) {
        valid <- valid & event.e <= denominator.e & event.c <= denominator.c
        #
        if (!isTRUE(x$allstudies[1])) {
          if (x$sm %in% c("OR", "DOR"))
            valid <- valid &
              !((event.e == 0 & event.c == 0) |
                  (event.e == denominator.e & event.c == denominator.c))
          else if (x$sm %in% c("RR", "VE"))
            valid <- valid & !(event.e == 0 & event.c == 0)
        }
      }
      #
      if (internal)
        increments <- as.matrix(data[increment.columns])
      else
        increments <- cbind(rep_len(replaceNULL(x$incr.e, 0), n),
              rep_len(replaceNULL(x$incr.c, 0), n))
      #
      # Older objects without internal increments may have cleared their
      # public study corrections during MH pooling
      #
      if (!internal && binary && method == "MH" && isTRUE(x$MH.exact[1])) {
        if (!isTRUE(rule == "user")) {
          zero <- valid &
            (event.e == 0 | event.c == 0 |
               event.e == denominator.e | event.c == denominator.c)
          #
          if (isTRUE(rule == "all"))
            selected <- valid
          else if (isTRUE(rule == "if0all"))
            selected <- valid & any(zero, na.rm = TRUE)
          else
            selected <- zero
          #
          if (any(amount == "TACC", na.rm = TRUE))
            increments <- cbind(denominator.e, denominator.c) /
              (denominator.e + denominator.c) * selected
          else
            increments <-
              matrix(suppressWarnings(as.numeric(amount)), n, 2) * selected
        }
        else {
          a <- event.e
          b <- denominator.e - a
          c <- event.c
          d <- denominator.c - c
          #
          if (x$sm %in% c("OR", "DOR"))
            raw.se <- sqrt(1 / a + 1 / b + 1 / c + 1 / d)
          else if (x$sm %in% c("RR", "VE"))
            raw.se <-
            sqrt(1 / a - 1 / denominator.e + 1 / c - 1 / denominator.c)
          else
            raw.se <- sqrt(a * b / denominator.e^3 + c * d / denominator.c^3)
          #
          changed <- is.finite(x$seTE) & (!is.finite(raw.se) | x$seTE != raw.se)
          increments <- cbind(as.numeric(changed), as.numeric(changed))
        }
      }
    }
    else if (single) {
      valid <- is.finite(event) & event >= 0 &
        is.finite(denominator) & denominator > 0
      #
      if (inherits(x, "metaprop"))
        valid <- valid & event <= denominator
      #
      if (internal)
        increments <- as.matrix(data[increment.columns])
      else
        increments <- matrix(rep_len(replaceNULL(x$incr.event, 0), n), ncol = 1)
    }
    #
    if (internal && !is.null(x$exclude) && isCol(data, ".exclude"))
      exclude <- data$.exclude
    else
      exclude <- x$exclude
    #
    correction <- list(incr = increments, valid = valid, exclude = exclude)
    #
    if (incidence)
      correction$positive.control <- event.c > 0
  }
  #
  correction$rule <- rule
  correction$method <- method
  #
  if (binary || incidence)
    zero.events <- event.e == 0 | event.c == 0
  else if (single)
    zero.events <- event == 0
  else
    zero.events <- rep(FALSE, n)
  #
  # Exclude double-zero ratio studies from the no-correction reporting check
  #
  if ((binary || incidence) && x$sm %in% c("OR", "DOR", "RR", "VE", "IRR"))
    zero.events <- zero.events & (event.e > 0 | event.c > 0)
  #
  correction$zero.events <- any(correction$valid & zero.events, na.rm = TRUE)
  correction$tacc <- any(amount == "TACC", na.rm = TRUE)
  correction$RR.Cochrane <- isTRUE(x$RR.Cochrane[1])
  correction$per.cell <-
    !binary || !x$sm %in% c("RR", "VE") || correction$RR.Cochrane
  correction$allstudies <- isTRUE(x$allstudies[1])
  correction$doublezeros <- isTRUE(x$doublezeros[1])
  #
  if (any(x$sm %in% c("ASD", "IRSD", "PAS", "PFT", "IRS", "IRFT")) ||
      (binary && correction$method == "Peto"))
    correction$incr[, ] <- 0
  #
  common <- random <- correction
  #
  random$method <- replaceNULL(x$method.random[1], "")
  #
  if (common$method %in% c("Peto", "GLMM", "LRP") ||
      (common$method == "MH" &&
       (incidence || (binary && isTRUE(x$MH.exact[1])))))
    common$incr[, ] <- 0
  #
  if (random$method %in% c("Peto", "GLMM", "LRP"))
    random$incr[, ] <- 0
  #
  if (binary && common$method == "MH")
    common$per.cell <- TRUE
  #
  if (incidence && common$method == "Cochran")
    common$exclude <- replaceNULL(common$exclude, rep(FALSE, n)) |
    !replaceNULL(correction$positive.control, event.c > 0)
  #
  res <- list(individual = correction,
              common = rep(list(common), length(x$lower.common)),
              random = rep(list(random), length(x$lower.random)))
  #
  # Older merged objects retain model settings, but not per-model increments
  #
  if (inherits(x, "metamerge")) {
    meth <- gm(x)$meth
    #
    for (model in c("common", "random")) {
      rows <- which(meth$model == model)
      #
      for (j in seq_along(rows)) {
        i <- rows[j]
        source <- x
        class(source) <- setdiff(class(source), "metamerge")
        source$method <- source$method.random <- meth$method[i]
        source$method.incr <- meth$method.incr[i]
        if (isTRUE(meth$incr[i] == "TACC"))
          source$incr <- "TACC"
        else
          source$incr <- suppressWarnings(as.numeric(meth$incr[i]))
        #
        for (field in intersect(c("MH.exact", "RR.Cochrane", "allstudies",
                                  "doublezeros"),
                                names(meth)))
          source[[field]] <- meth[[field]][i]
        #
        record <- cc_data(source)$individual
        #
        if (is.na(record$rule))
          record$valid[] <- FALSE
        else if (record$rule == "user")
          record$incr <- correction$incr
        else {
          if (binary || incidence)
            zero <- event.e == 0 | event.c == 0
          else
            zero <- event == 0
          #
          if (binary)
            zero <- record$valid & (zero | event.e == denominator.e |
                                      event.c == denominator.c)
          else if (inherits(x, "metaprop"))
            zero <- zero | event == denominator
          #
          if (record$rule == "all")
            selected <- rep(TRUE, n)
          else if (record$rule == "if0all")
            selected <- rep(any(zero, na.rm = TRUE), n)
          else
            selected <- zero
          #
          if (isTRUE(record$tacc))
            record$incr <- cbind(denominator.e, denominator.c) /
              (denominator.e + denominator.c) * selected
          else
            record$incr <- matrix(source$incr, n, ncol(record$incr)) * selected
        }
        #
        res[[model]][[j]] <- cc_data(source, record)[[model]][[1]]
      }
    }
  }
  res
}


text_cc_single <- function(x, meth, cc, common, random, individual = TRUE,
                           forest = FALSE, backtransf = TRUE) {
  text_cc_results(x, meth, cc, common, random, individual, forest,
                  backtransf = backtransf)
}


text_cc_results <- function(x, meth, cc, common, random, individual,
                            forest, show.mh = FALSE, backtransf = TRUE) {
  binary <- inherits(x, "metabin")
  single <- inherits(x, c("metaprop", "metarate"))
  #
  sources <- c(cc$common, cc$random)
  #
  records <- list()
  scopes <- character()
  #
  if (individual && (!single || x$method.ci == "NAsm" || !backtransf)) {
    records <- list(cc$individual)
    records[[1]]$exclude <- NULL
    scopes <- "individual study"
  }
  #
  for (i in seq_len(nrow(meth))) {
    model <- meth$model[i]
    if ((model == "common" && !common) || (model == "random" && !random) ||
        (meth$method[i] == "MH" && model == "common" && !show.mh))
      next
    #
    correction <- sources[[meth$row[i]]]
    correction$mh <- model == "common" && meth$method[i] == "MH"
    records <- c(records, list(correction))
    scopes <-
      c(scopes, if (model == "common") "common-effect" else "random-effects")
  }
  #
  describe <- function(correction, mh = FALSE) {
    n <- length(correction$valid)
    increments <- correction$incr
    selected <- correction$valid & rowSums(increments > 0, na.rm = TRUE) > 0 &
      !replaceNULL(correction$exclude, rep(FALSE, n))
    selected[is.na(selected)] <- FALSE
    #
    if (!any(selected))
      return("")
    #
    rule <- correction$rule
    #
    if (isTRUE(rule == "user"))
      text <- "User-defined continuity correction"
    else if (isTRUE(correction$tacc))
      text <- "Treatment arm continuity correction"
    else {
      increments <-
        sort(unique(as.vector(increments[selected, , drop = FALSE])))
      increments <- increments[!is.na(increments) & increments > 0]
      #
      if (length(increments) == 1)
        increment <- increments
      else
        increment <- paste0("{", paste(increments, collapse = ", "), "}")
      #
      text <-
        paste0(
          "Continuity correction of ", increment,
          if (binary) {
            if (isTRUE(correction$per.cell)) " per cell" else
              " to event counts and group sample sizes"
          }
          else if (x$sm %in% c("PLOGIT", "PRAW"))
            " to event and non-event counts"
          else if (x$sm == "PLN")
            " to event counts and sample sizes"
          else
            " to event counts",
          #
          if (x$sm %in% c("IRD", "PRAW") || (x$sm == "RD" && !mh))
            if (n == 1) " for standard error" else
              " for standard errors and weights")
    }
    #
    if (mh)
      text <- paste0(text, " for the Mantel-Haenszel method")
    #
    if (n > 1 && isTRUE(!is.na(rule) && rule != "user")) {
      if (rule %in% c("all", "if0all"))
        where <- "in all studies"
      else if (binary)
        where <- "in studies with zero cell frequencies"
      else if (inherits(x, "metaprop"))
        where <- "in studies with zero or all events"
      else
        where <- "in studies with zero event counts"
      #
      text <- paste0(text, if (forest) " " else "\n  ", where)
    }
    #
    text
  }
  #
  descriptions <- vapply(records, describe, character(1))
  mh <- vapply(records, function(x) isTRUE(x$mh), logical(1))
  #
  if (binary && any(vapply(records, function(x)
    isTRUE(x$allstudies) && isTRUE(x$doublezeros), logical(1)))) {
    if (length(cc$individual$valid) > 1)
      extra <- "\n- Studies with double zeros included in meta-analysis"
    else
      extra <- "\n- Study with double zeros considered"
  }
  else
    extra <- ""
  #
  texts <- unique(descriptions[descriptions != ""])
  #
  if (length(texts) == 0) {
    zero.events <- any(vapply(c(list(cc$individual), cc$common, cc$random),
                              function(x) isTRUE(x$zero.events), logical(1)))
    #
    return(
      paste0(
        if (zero.events &&
            any(meth$method %in% c("MH", "Inverse", "SSW", "Cochran")) &&
            !any(x$method.ci %in% c("WSCC", "SACC")))
          "\n- No continuity correction" else "", extra))
  }
  #
  no.mh <- show.mh && any(mh & descriptions == "")
  #
  if (no.mh)
    details <- "\n- No continuity correction for the Mantel-Haenszel method"
  else
    details <- character()
  #
  if (binary)
    keys <- paste(descriptions, vapply(records, function(x) x$rule, character(1)),
          vapply(records, function(x) isTRUE(x$per.cell), logical(1)))
  else
    keys <- descriptions
  #
  for (key in unique(keys[descriptions != ""])) {
    selected <- which(keys == key & descriptions != "")
    mh.selected <- selected[mh[selected]]
    #
    if (binary && length(mh.selected) > 0 &&
        (no.mh || any(vapply(records[scopes != "individual study"], function(x)
          x$method %in% c("Peto", "GLMM", "LRP"), logical(1))) ||
         (x$sm %in% c("RR", "VE") &&
          any(!vapply(records[mh.selected],
                      function(x) x$RR.Cochrane, logical(1)))))) {
      details <- c(details,
                   paste0(
                     "\n- ", unique(vapply(records[mh.selected],
                                           describe, character(1), mh = TRUE))))
      #
      selected <- selected[!mh[selected]]
    }
    #
    if (length(selected) == 0)
      next
    #
    text <- descriptions[selected[1]]
    scope <- unique(scopes[selected])
    #
    if ((individual && !"individual study" %in% scope) ||
        (common && !"common-effect" %in% scope) ||
        (random && !"random-effects" %in% scope) || length(texts) > 1) {
      text <-
        paste0(
          text,
          if (forest && !(length(records[[selected[1]]]$valid) > 1 &&
                          isTRUE(records[[selected[1]]]$rule != "user")))
            " " else "\n  ",
          "(", paste(scope, collapse = " and "), " results)")
    }
    details <- c(details, paste0("\n- ", text))
  }
  #
  paste0(paste0(unique(details), collapse = ""), extra)
}


text_Peto <- function(x, i, random) {
  meth.i <- x[i, , drop = FALSE]
  #
  txt <- "\n- Peto method"
  #
  if (meth.i$model == "common" &
      !any(x$method[x$model == "random"] == "Peto"))
    txt <- paste0(txt, " (", gs("text.w.common"), " effect model)")
  else if (meth.i$model == "random" &
           !any(x$method[x$model == "common"] == "Peto"))
    txt <- paste0(txt, " (", gs("text.w.random"), " effects model)")
  #
  txt
}


text_Inverse <- function(x, i, random, method) {
  meth.i <- x[i, , drop = FALSE]
  #
  txt <- "\n- Inverse variance method"
  #
  if (isTRUE(meth.i$three.level))
    txt <-
    paste0(txt,
           " (three-level model",
           if (meth.i$rho != 0)
             paste0(", rho = ", meth.i$rho, ")")
           else
             ")")
  else {
    if (meth.i$model == "common" && any(x$model == "random") &&
        !any(x$method[x$model == "random"] == "Inverse"))
      txt <- paste0(txt, " (", gs("text.w.common"), " effect model)")
    else if (meth.i$model == "random" && any(x$model == "common") &&
             !any(x$method[x$model == "common"] == "Inverse"))
      txt <- paste0(txt, " (", gs("text.w.random"), " effects model)")
  }
  #
  txt <-
    paste0(txt,
           if (method == "metacont" &&
               !is.null(meth.i$pooledvar) &&
               !is.na(meth.i$pooledvar) && meth.i$pooledvar)
             " (with pooled variance for individual studies)"
           else
             "")
  #
  txt
}


text_GLMM <- function(x, i, random, method) {
  meth.i <- x[i, , drop = FALSE]
  #
  if ("metabin" %in% method) {
    txt <-
      if (meth.i$model.glmm == "UM.FS")
        "\n- Logistic regression model (fixed study effects)"
    else if (meth.i$model.glmm == "UM.RS")
      paste0(
        "\n- Mixed-effects logistic regression model ",
        "(random study effects)")
    else if (meth.i$model.glmm == "CM.EL")
      paste0(
        "\n- Generalised linear mixed model ",
        "(conditional Hypergeometric-Normal)")
    else if (meth.i$model.glmm == "CM.AL")
      "\n- Generalised linear mixed model (conditional Binomial-Normal)"
  }
  else if ("metainc" %in% method) {
    txt <-
      if (meth.i$model.glmm == "UM.FS")
        "\n- Poisson regression model (fixed study effects)"
    else if (meth.i$model.glmm == "UM.RS")
      paste0(
        "\n- Mixed-effects Poisson regression model ",
        "(random study effects)")
    else if (meth.i$model.glmm == "CM.EL")
      paste0(
        "\n- Generalised linear mixed model ",
        "(conditional Poisson-Normal)")
  }
  else if ("metaprop" %in% method)
    txt <-
      "\n- Random intercept logistic regression model"
  else if ("metarate" %in% method)
    txt <-
      "\n- Random intercept Poisson regression model"
  #
  if (meth.i$model == "common" && any(x$model == "random") &&
      !any(x$method[x$model == "random"] == "GLMM"))
    txt <- paste0(txt, " (", gs("text.w.common"), " effect model)")
  else  if (meth.i$model == "random" && any(x$model == "common") &&
            !any(x$method[x$model == "common"] == "GLMM"))
    txt <- paste0(txt, " (", gs("text.w.random"), " effects model)")
  #
  txt
}


text_LRP <- function(x, i, random, method) {
  meth.i <- x[i, , drop = FALSE]
  #
  txt <- "\n- Penalised logistic regression model"
  #
  if (any(x$method == "LRP" & x$model == "random"))
    txt <- paste0(txt, " (sqrt(phi) = ", round(sqrt(x$phi[i]), 4), ")")
  #
  txt
}


text_Cochran <- function(x, i, random) {
  meth.i <- x[i, , drop = FALSE]
  #
  txt <- "\n- Cochran method"
  #
  if (random)
    txt <- paste0(txt, " (", gs("text.w.common"), " effect model)")
  #
  txt
}


text_SSW <- function(x, i, random) {
  meth.i <- x[i, , drop = FALSE]
  #
  txt <- "\n- Sample size method"
  #
  if (meth.i$model == "common" &
      !any(x$method[x$model == "random"] == "SSW"))
    txt <- paste0(txt, " (", gs("text.w.common"), " effect model)")
  else if (meth.i$model == "random" &
           !any(x$method[x$model == "common"] != "SSW"))
    txt <- paste0(txt, " (", gs("text.w.random"), " effects model)")
  #
  txt
}
