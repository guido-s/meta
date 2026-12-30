#' Calculate expected proportion of comparable studies with clinically important
#' benefit or harm
#'
#' @description
#' Calculate expected proportion of comparable studies with clinically important
#' benefit or harm which is derived from the prediction interval.
#'
#' @aliases cidprop cidprop.meta
#'
#' @param x An object of class \code{meta}.
#' @param cid A numeric value or vector specifying clinically important
#'   differences (CID) / decision thresholds used to calculate expected
#'   proportions of clinically important benefit or harm (see Details).
#' @param cid.below.null A numeric value or vector specifying CID limits below
#'   the null effect (see Details).
#' @param cid.above.null A numeric value or vector specifying CID limits above
#'   the null effect (see Details).
#' @param label.cid A character string or vector specifying labels for
#'   clinically important differences. Must be of same length as argument
#'   \code{cid}.
#' @param label.cid.below.null A character string or vector specifying labels
#'   for clinically important differences below the null effect. Must be of
#'   same length as argument \code{cid.below.null} (or \code{cid}).
#' @param label.cid.above.null A character string or vector specifying labels
#'   for clinically important differences above the null effect. Must be of
#'   same length as argument \code{cid.above.null} (or \code{cid}).
#' @param small.values A character string specifying whether small
#'   treatment effects indicate a beneficial (\code{"desirable"}) or
#'   harmful (\code{"undesirable"}) effect, can be abbreviated.
#' @param big.mark A character used as thousands separator.
#' @param details.methods A logical specifying whether details on
#'   statistical methods should be printed.
#' @param \dots Additional arguments. The print method accepts formatting
#'   settings described in \code{\link{meta-formatting}}; otherwise ignored.
#' 
#' @details
#' Expected proportions of comparable studies with clinically important
#' benefit or harm are derived from the prediction interval in
#' the meta-analysis (Siemens et al., 2025).
#' 
#' Clinically important benefit or harm can be defined using either argument
#' \code{cid} or \code{cid.below.null} and \code{cid.above.null}.
#' Input for the latter arguments will be ignored if argument \code{cid} was
#' specified. In this case, the values of \code{cid.below.null} and
#' \code{cid.above.null} will be equal to
#' \itemize{
#' \item \code{cid} and \code{1 / cid} for ratio measures,
#' \item \code{cid} and \code{-cid} for difference measures.
#' }
#' 
#' By default, i.e., if no input is provided for argument \code{cid}, the
#' null effect is used as threshold.
#' 
#' Thresholds based on argument \code{cid} will always be symmetric. Asymmetric
#' thresholds can be defined using arguments \code{cid.below.null} and
#' \code{cid.above.null}.
#' 
#' Note, the input to arguments \code{cid}, \code{cid.below.null}, and
#' \code{cid.above.null} is always on the scale of the outcome measure.
#' For example, risk ratios instead of log risk ratios have to be provided for
#' the risk ratio as summary measure.
#'
#' @return
#' A list with elements
#' \item{prop.cid.below.null}{Expected proportion of comparable studies below
#'   lower CID(s)}
#' \item{prop.cid.above.null}{Expected proportion of comparable studies above
#'   upper CID(s)}
#' \item{prop.within.cid}{Expected proportion of comparable studies between
#'   lower and upper CID(s)}
#' \item{cid, cid.below.null, cid.above.null, small.values, x}{As defined
#'   above}
#' \item{label.cid, label.cid.below.null, label.cid.above.null}{As defined
#'   above}
#' 
#' @author Guido Schwarzer \email{guido.schwarzer@@uniklinik-freiburg.de}
#'
#' @seealso \code{\link{plot.cidprop}}
#' 
#' @references
#' Siemens W, Borenstein M, Evrenoglou T, Meerpohl JJ, Schwarzer G (2025):
#' Beyond prediction intervals in meta-analysis: reporting the expected
#' proportion of comparable studies with clinically relevant benefit or harm.
#' \emph{BMC Medical Research Methodology},
#' \bold{25}, 275
#' 
#' @examples
#' oldset <- settings.meta(digits.cid = 0)
#' 
#' m <- metagen(1:10 - 3, 1:10, sm = "MD")
#' #
#' pp1 <- cidprop(m, cid = 2)
#' pp1
#' #
#' pp2 <- cidprop(m, cid.below = 0.5, cid.above = 2)
#' pp2
#' #
#' pp3 <- cidprop(m, cid.below = 0.5, cid.above = 2, small.values = "u")
#' pp3
#' 
#' pp4 <- cidprop(m, cid = 1:2, label.cid = c("moderate", "large"))
#' pp4
#' #
#' pp5 <- cidprop(m, cid.below = -1.5, cid.above = 1:2,
#'   label.cid.below = "large", label.cid.above = c("moderate", "large"))
#' pp5
#' 
#' settings.meta(oldset)
#'
#' @rdname cidprop
#' @method cidprop meta
#' @export

cidprop.meta <- function(x,
                         cid = NULL,
                         cid.below.null = NULL, cid.above.null = NULL,
                         #
                         label.cid = "",
                         label.cid.below.null = NULL,
                         label.cid.above.null = NULL,
                         #
                         small.values =
                           if (x$sm != "VE") "desirable" else "undesirable",
                         ...) {
  
  #
  #
  # (1) Check meta-analysis object and arguments
  #
  #
  
  chkclass(x, "meta")
  #
  warn_ignore_dots(list(...), "cidprop")
  #
  sm <- x$sm
  is_relative <- is_relative_effect(sm)
  is_VE <- sm == "VE"
  n.pft <- if (sm == "PFT") x$n.harmonic.mean else NULL
  time.irft <- if (sm == "IRFT") x$t.harmonic.mean else NULL
  use.transf <- sm %in% c("PLOGIT", "PLN", "PAS", "PFT",
                          "IRLN", "IRS", "IRFT", "MLN", "ZCOR")
  #
  missing.cid <- missing(cid)
  #
  if (is_single(sm)) {
    if (is_prop(sm))
      outcome <- "proportions"
    else if (is_rate(sm))
      outcome <- "rates"
    else if (is_mean(sm))
      outcome <- "means"
    else
      outcome <- "correlations"
    #
    ref <- replaceNULL(x$null.effect)
    #
    if (is.na(ref) & !missing.cid)
      stop("Argument 'cid' can only be used for meta-analysis of single ",
           outcome, " if argument 'null.effect' was specified.",
           call. = FALSE)
  }
  else if (is_relative)
    ref <- 1
  else
    ref <- 0
  #
  small.values <- setchar(small.values, c("desirable", "undesirable"))
  #
  # CID
  #
  avail.cid <- !missing.cid & !is.null(cid) & !all(is.na(cid))
  avail.cid.below.null <-
    !missing(cid.below.null) & !is.null(cid.below.null) &
    !all(is.na(cid.below.null))
  avail.cid.above.null <-
    !missing(cid.above.null) & !is.null(cid.above.null) &
    !all(is.na(cid.above.null))
  #
  if (!avail.cid & !avail.cid.below.null & !avail.cid.above.null) {
    cid <- x$null.effect
    #
    if (is.na(cid))
      stop("At least one decision threshold (argument 'cid', ",
           "'cid.below.null', or 'cid.above.null') must be specified.",
           call. = FALSE)
    else if (!is_single(sm))
      cid <- backtransf(cid, sm)
    #
    avail.cid <- TRUE
  }
  #
  if (avail.cid) {
    if (any(is.na(cid)))
      stop("Missing values not allows in argument 'cid'.",
           call. = FALSE)
    #
    if (avail.cid.below.null + avail.cid.above.null == 2)
      warning("Arguments 'cid.below.null' and 'cid.above.null' ignored as ",
              "argument 'cid' is provided.",
              call. = FALSE)
    else if (avail.cid.below.null)
      warning(
        "Argument 'cid.below.null' ignored as argument 'cid' is provided.",
        call. = FALSE)
    else if (avail.cid.above.null)
      warning(
        "Argument 'cid.above.null' ignored as argument 'cid' is provided.",
        call. = FALSE)
    #
    if (any(diff(cid) <= 0))
      stop("Values for argument 'cid' must be increasing.",
           call. = FALSE)
    #
    if (any(cid < ref) & any(cid > ref))
      stop("All values provided for argument 'cid' must be either ",
           "smaller or larger than reference value of ", ref, ".",
           call. = FALSE)
    #
    if (is_single(sm)) {
        cid.below.null <- cid
        cid.above.null <- cid
    }
    else {
      if (all(cid == ref)) {
        cid.below.null <- cid
        cid.above.null <- cid
      }
      else if (all(cid <= ref)) {
        cid.below.null <- cid
        #
        if (is_relative)
          cid.above.null <- rev(1 / cid)
        else if (is_VE)
          cid.above.null <- rev(logVR2VE(-VE2logVR(cid)))
        else
          cid.above.null <- rev(-cid)
      }
      else {
        cid.above.null <- cid
        #
        if (is_relative)
          cid.below.null <- rev(1 / cid)
        else if (is_VE)
          cid.below.null <- rev(logVR2VE(-VE2logVR(cid)))
        else
          cid.below.null <- rev(-cid)
      }
    }
    #
    avail.cid.below.null <- TRUE
    avail.cid.above.null <- TRUE
  }
  #
  if (avail.cid.below.null) {
    chknumeric(cid.below.null)
    #
    cid.below.null.transf <- cid.below.null
    #
    if (is_relative)
      cid.below.null.transf <- log(cid.below.null)
    else if (use.transf) {
      cid.below.null.transf <-
        transf(cid.below.null, sm, n = n.pft, time = time.irft)
    }
  }
  else {
    cid.below.null <- NA
    cid.below.null.transf <- NA
  }
  #
  if (avail.cid.above.null) {
    chknumeric(cid.above.null)
    #
    cid.above.null.transf <- cid.above.null
    #
    if (is_relative)
      cid.above.null.transf <- log(cid.above.null)
    else if (use.transf) {
      cid.above.null.transf <-
        transf(cid.above.null, sm, n = n.pft, time = time.irft)
    }
  }
  else {
    cid.above.null <- NA
    cid.above.null.transf <- NA
  }
  #
  if (is_VE) {
    cid.below.null.transf <- VE2logVR(cid.above.null)
    cid.above.null.transf <- VE2logVR(cid.below.null)
  }
  #
  # CID labels
  #
  avail.label.cid <- !missing(label.cid) & !is.null(label.cid)
  avail.label.cid.below.null <-
    !missing(label.cid.below.null) & !is.null(label.cid.below.null)
  avail.label.cid.above.null <-
    !missing(label.cid.above.null) & !is.null(label.cid.above.null)
  #
  if (avail.cid & avail.label.cid && length(cid) != length(label.cid))
    stop("Arguments 'cid' and 'label.cid' must be of same length.",
         call. = FALSE)
  #
  if (avail.cid.below.null & avail.label.cid.below.null &&
      length(cid.below.null) != length(label.cid.below.null))
    stop("Arguments 'cid.below.null' and 'label.cid.below.null' must be of same length.",
         call. = FALSE)
  #
  if (avail.cid.above.null & avail.label.cid.above.null &&
      length(cid.above.null) != length(label.cid.above.null))
    stop("Arguments 'cid.above.null' and 'label.cid.above.null' must be of same length.",
         call. = FALSE)
  #
  if (avail.label.cid) {
    if (avail.label.cid.below.null + avail.label.cid.above.null == 2)
      warning("Arguments 'label.cid.below.null' and 'label.cid.above.null' ignored as ",
              "argument 'label.cid' is provided.",
              call. = FALSE)
    else if (avail.label.cid.below.null)
      warning("Argument 'label.cid.below.null' ignored as argument 'label.cid' is provided.",
              call. = FALSE)
    else if (avail.label.cid.above.null)
      warning("Argument 'label.cid.above.null' ignored as argument 'label.cid' is provided.",
              call. = FALSE)
    #
    if (all(cid < ref)) {
      label.cid.below.null <- label.cid
      label.cid.above.null <- rev(label.cid)
    }
    else {
      label.cid.below.null <- rev(label.cid)
      label.cid.above.null <- label.cid
    }
    #
    avail.label.cid.below.null <- TRUE
    avail.label.cid.above.null <- TRUE
  }
  #
  if (!avail.label.cid.below.null)
    label.cid.below.null <-
    if (length(cid.below.null) == 1) "" else rev(seq_along(cid.below.null))
  #
  if (!avail.label.cid.above.null)
    label.cid.above.null <-
    if (length(cid.above.null) == 1) "" else seq_along(cid.above.null)
  
  
  #
  #
  # (2) Only consider results of first random effects meta-analysis
  #
  #
  
  method.predict <- x$method.predict[1]
  #
  TE.random <- replaceNULL(x[["TE.random"]][1L], NA_real_)
  seTE.predict <- replaceNULL(x[["seTE.predict"]][1L], NA_real_)
  df.predict <- replaceNULL(x[["df.predict"]][1L], NA_real_)
  
  
  #
  #
  # (3) Calculate expected proportions
  #
  #
  
  prop.cid.below.null <- rep(NA_real_, length(cid.below.null.transf))
  prop.cid.above.null <- rep(NA_real_, length(cid.above.null.transf))
  #
  if (is.finite(TE.random) &&
      is.finite(seTE.predict) && seTE.predict > 0 &&
      !is.na(df.predict) && df.predict > 0) {
    prop.cid.below.null <-
      pt((cid.below.null.transf - TE.random) / seTE.predict, df.predict)
    #
    prop.cid.above.null <-
      pt((cid.above.null.transf - TE.random) / seTE.predict, df.predict,
         lower.tail = FALSE)
  }
  #
  if (is_VE) {
    prop.tmp <- prop.cid.below.null
    prop.cid.below.null <- prop.cid.above.null
    prop.cid.above.null <- prop.tmp
  }
  #
  prop.within.cid <- 1
  #
  if (avail.cid.below.null)
    prop.within.cid <- prop.within.cid - max(prop.cid.below.null)
  #
  if (avail.cid.above.null)
    prop.within.cid <- prop.within.cid - max(prop.cid.above.null)
  #
  if (is.na(prop.within.cid))
    prop.within.cid <- NA_real_
  else if (is_zero(prop.within.cid))
    prop.within.cid <- 0
  
  
  #
  #
  # (4) Return cidprop object
  #
  #
  
  res <- list(prop.cid.below.null = prop.cid.below.null, 
              prop.cid.above.null = prop.cid.above.null,
              prop.within.cid = prop.within.cid,
              #
              cid = cid,
              cid.below.null = cid.below.null, cid.above.null = cid.above.null,
              #
              label.cid = label.cid,
              label.cid.below.null = label.cid.below.null,
              label.cid.above.null = label.cid.above.null,
              #
              small.values = small.values,
              #
              ref = ref,
              #
              x = x)
  #
  class(res) <- "cidprop"
  #
  res
}


#' @rdname cidprop
#' @export cidprop

cidprop <- function(x, ...)
  UseMethod("cidprop")


#' @rdname cidprop
#' @param digits A named list controlling rounding; see
#'   \code{\link{meta-formatting}}. A scalar rounds thresholds.
#' @method print cidprop
#' @export

print.cidprop <- function(x,
                           #
                           digits = NULL,
                           #
                           big.mark = gs("big.mark"),
                           details.methods = gs("details"),
                           ...) {
  
  #
  #
  # (1) Check and set arguments
  #
  #
    
  chkclass(x, "cidprop")
  #
  args <- list(...)
  #
  # Digits used to round results
  #
  scalar.digits <- !is.null(digits) && !is.list(digits)
  digits <- as_named_list(digits)
  if (scalar.digits)
    names(digits) <- "cid"
  #
  digits.list <-
    merge_legacy(digits, args, list(cid = gs("digits.cid"), percent = 1),
                 check_unknown = TRUE)
  #
  digits <- digits.list$res
  args <- digits.list$args
  #
  digits.cid <- digits$cid
  digits.percent <- digits$percent
  #
  chknumeric(digits.cid, min = 0, length = 1)
  chknumeric(digits.percent, min = 0, length = 1)
  chkchar(big.mark, length = 1)
  chklogical(details.methods)
  
  #
  #
  # (2) Extract information from cidprop object
  #
  #
    
  cid.below.null <- x$cid.below.null
  cid.above.null <- x$cid.above.null
  #
  avail.cid.below.null <- !all(is.na(cid.below.null))
  avail.cid.above.null <- !all(is.na(cid.above.null))
  #
  prop.cid.below.null <- x$prop.cid.below.null
  prop.cid.above.null <- x$prop.cid.above.null
  prop.within.cid <- x$prop.within.cid
  #
  label.cid.below.null <- x$label.cid.below.null
  label.cid.above.null <- x$label.cid.above.null
  #
  # If meta-analysis object is available
  #
  if (!is.null(x$x)) {
    if (!x$x$backtransf) {
      n.pft <- if (x$x$sm == "PFT") x$x$n.harmonic.mean else NULL
      time.irft <- if (x$x$sm == "IRFT") x$x$t.harmonic.mean else NULL
      cid.below.null <-
        transf(cid.below.null, x$x$sm, n = n.pft, time = time.irft)
      cid.above.null <-
        transf(cid.above.null, x$x$sm, n = n.pft, time = time.irft)
    }
    #
    if (x$x$sm == "")
      smlab <- ""
    else if (is_prop(x$x$sm))
      smlab <- "P "
    else if (is_rate(x$x$sm))
      smlab <- "R "
    else if (is_mean(x$x$sm))
      smlab <- "Mean "
    else if (is_cor(x$x$sm))
      smlab <- "Cor "
    else
      smlab <-
        paste0(smlab(x$x$sm, x$x$backtransf), " ")
    #
    crtitle(x$x)
  }
  else
    smlab <- ""
  #
  svd <- x$small.values == "desirable"
  
  #
  #
  # (3) Data set with CID information
  #
  #
  
  dat.l <- dat.u <- dat.w <- NULL
  #
  if (avail.cid.below.null) {
    dat.l <-
      data.frame(Threshold = cid.below.null, prop = prop.cid.below.null,
                 label = label.cid.below.null,
                 category =
                   if (svd) "Beneficial effect" else "Harmful effect",
                 sign = "\u2264 ")
    #
    max.cid.below.null <- max(cid.below.null, na.rm = TRUE)
  }
  #
  if (avail.cid.above.null) {
    dat.u <-
      data.frame(Threshold = cid.above.null, prop = prop.cid.above.null,
                 label = label.cid.above.null,
                 category =
                   if (svd) "Harmful effect" else "Beneficial effect",
                 sign = "\u2265 ")
    #
    min.cid.above.null <- min(cid.above.null, na.rm = TRUE)
    #
    if (avail.cid.below.null && !is.na(prop.within.cid) &&
        prop.within.cid == 0) {
      dat.u %<>%
        mutate(sign = if_else(Threshold == min.cid.above.null, "> ", sign))
    }
  }
  #
  if (is.na(prop.within.cid) || prop.within.cid > 0) {
    dat.w <- data.frame(Threshold = NA,
                        prop = prop.within.cid,
                        label = "",
                        category = "Not important effect",
                        sign = "")
    #
    if (avail.cid.below.null & avail.cid.above.null) {
      within.cid <-
        formatN(c(max.cid.below.null, min.cid.above.null),
                digits = digits.cid, big.mark = big.mark)
      #
      within.cid <- paste(within.cid[1], "to", within.cid[2])
    }
    else if (avail.cid.below.null) {
      within.cid <-
        formatN(max.cid.below.null, digits = digits.cid, big.mark = big.mark)
      #
      within.cid <- paste(">", within.cid)
    }
    else if (avail.cid.above.null) {
      within.cid <-
        formatN(min.cid.above.null, digits = digits.cid, big.mark = big.mark)
      #
      within.cid <- paste("<", within.cid)
    }
  }
  else
    within.cid <- ""
  #
  Threshold <- prop <- label <- category <- sign <- NULL
  #
  three.categories <- !is.null(dat.l) + !is.null(dat.w) + !is.null(dat.u)
  dat.cid <- rbind(dat.l, dat.w, dat.u)
  #
  dat.cid %<>%
    mutate(Threshold = formatN(Threshold, digits = digits.cid,
                               big.mark = big.mark, lab.NA = ""))
  #
  if (three.categories) {
    dat.cid %<>%
      mutate(Threshold = if_else(category != "Not important effect",
                                 paste0(smlab, sign, Threshold), within.cid))
  }
  else {
    dat.cid %<>%
      mutate(Threshold = if_else(category != "Not important effect",
                                 paste0(smlab, sign, Threshold),
                                 paste0(smlab, within.cid)))
  }
  #
  dat.cid %<>%
    mutate(
      prop = percent_label(prop, "", digits.percent, formatPT, lab.NA = "NA"),
      category =
        if_else(label == "", category, paste(category, label)),
      category = paste0(category, " ")) %>%
    column_to_rownames("category") %>%
    rename(Percent = prop) %>%
    select(-label, -sign)
  #
  print(dat.cid)
  #
  if (details.methods & !is.null(x$x)) {
    catmeth(x$x,
            FALSE, FALSE, TRUE, FALSE, TRUE,
            #
            backtransf = FALSE,
            #
            big.mark = "", digits = 2,
            digits.tau = gs("digits.tau"),
            text.tau = gs("text.tau"), text.tau2 = gs("text.tau2"),
            #
            print.tau2 = TRUE,
            print.tau2.ci = FALSE,
            print.tau = TRUE,
            print.tau.ci = FALSE,
            #
            print.I2 = FALSE, text.I2 = "",
            #
            print.df = TRUE, prediction.subgroup = FALSE)
  }
  #
  invisible(NULL)
}
