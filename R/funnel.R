#' Funnel plot
#' 
#' @description
#' Draw a funnel plot which can be used to assess small study effects
#' in meta-analysis. A contour-enhanced funnel plot can also be
#' produced to assess causes of funnel plot asymmetry.
#' 
#' @aliases funnel funnel.meta
#' 
#' @param x An object of class \code{meta}.
#' @param type A character string indicating the type of funnel plot. Either
#'   \code{"standard"} or \code{"contour"}, can be abbreviated.
#' @param xlim The x limits (min, max) of the plot. If
#'   \code{backtransf = TRUE}, values are on the original scale,
#'   including scaling by \code{pscale} or \code{irscale}.
#' @param ylim The y limits (min,max) of the plot.
#' @param xlab A label for the x-axis.
#' @param ylab A label for the y-axis.
#' @param common A logical indicating whether the common effect
#'   estimate should be plotted.
#' @param random A logical indicating whether the random effects
#'   estimate should be plotted.
#' @param axes A logical indicating whether axes should be drawn on
#'   the plot.
#' @param at Points at which tick-marks are to be drawn on the x-axis.
#'   If \code{backtransf = TRUE}, values are on the original scale,
#'   including scaling by \code{pscale} or \code{irscale}.
#' @param pch The plotting symbol(s) used for individual studies.
#' @param text A character vector specifying the text to be used
#'   instead of plotting symbols.
#' @param cex The magnification to be used for plotting symbols.
#' @param lty.common Line type (common effect estimate).
#' @param lty.random Line type (random effects estimate).
#' @param col A vector with colour of plotting symbols.
#' @param bg A vector with background colour of plotting symbols (only
#'   used if \code{pch} in \code{21:25}).
#' @param col.common Colour of line representing common effect estimate.
#' @param col.random Colour of line representing random effects
#'   estimate.
#' @param lwd The line width for confidence intervals (if \code{level}
#'   is not \code{NULL}).
#' @param lwd.common The line width for common effect estimate (if
#'   \code{common} is not \code{NULL}).
#' @param lwd.random The line width for random effects estimate (if
#'   \code{random} is not \code{NULL}).
#' @param log A character string which contains \code{"x"} if the
#'   x-axis is to be logarithmic, \code{"y"} if the y-axis is to be
#'   logarithmic and \code{"xy"} or \code{"yx"} if both axes are to be
#'   logarithmic.
#' @param yaxis A character string indicating which type of weights
#'   are to be used. Either \code{"se"}, \code{"invvar"},
#'   \code{"invse"}, \code{"size"}, \code{"invsqrtsize"}, or
#'   \code{"ess"}.
#' @param contour.levels A numeric vector specifying contour levels to
#'   produce a contour-enhanced funnel plot.
#' @param col.contour Colour of contours.
#' @param ref Reference value (null effect) used to produce a
#'   contour-enhanced funnel plot.
#' @param level The confidence level utilised in the plot. For the
#'   funnel plot, confidence limits are not drawn if
#'   \code{yaxis="size"} or \code{yaxis="invsqrtsize"}.
#' @param studlab A logical indicating whether study labels should be
#'   printed in the graph. A vector with study labels can also be
#'   provided (must be of same length as \code{x$TE} then).
#' @param cex.studlab Size(s) of study labels, see argument \code{cex} in
#'   \code{\link{text}}.
#' @param pos.studlab Position of study labels, see argument
#'   \code{pos} in \code{\link{text}}.
#' @param ref.triangle A logical indicating whether approximate
#'   confidence limits should be printed around reference value (null
#'   effect).
#' @param lty.ref Line type (reference value).
#' @param lwd.ref The line width for the reference value and
#'   corresponding confidence intervals (if \code{ref.triangle} is
#'   TRUE and \code{level} is not \code{NULL}).
#' @param col.ref Colour of line representing reference value.
#' @param lty.ref.triangle Line type (confidence intervals of
#'   reference value).
#' @param backtransf A logical indicating whether results should be
#'   back-transformed on the x-axis. For example, odds ratios rather than
#'   log odds ratios are shown if \code{backtransf = TRUE}. For transformed
#'   proportions, rates, means, and correlations, plots retain the
#'   transformed coordinates and show back-transformed x-axis tick labels.
#' @param pscale A finite numeric scaling factor for x-axis tick labels and the
#'   default axis label when \code{backtransf = TRUE}. Used for proportions
#'   and risk differences, i.e., \code{sm = "PLOGIT"}, \code{"PLN"},
#'   \code{"PRAW"}, \code{"PAS"}, \code{"PFT"}, or \code{"RD"}.
#' @param irscale A finite numeric scaling factor for x-axis tick labels and the
#'   default axis label when \code{backtransf = TRUE}. Used for incidence
#'   rates and incidence rate differences, i.e., \code{sm = "IR"},
#'   \code{"IRLN"}, \code{"IRS"}, \code{"IRFT"}, or \code{"IRD"}.
#' @param irunit A character specifying the time unit used to calculate
#'   rates, e.g., \code{"person-years"}. Used in the default x-axis label
#'   when \code{backtransf = TRUE}; does not convert the underlying times.
#' @param warn.deprecated A logical indicating whether warnings should
#'   be printed if deprecated arguments are used.
#' @param vals Vector with values used in \code{setvals} (see Examples).
#' @param \dots Additional arguments (passed on to plot.default).
#' 
#' @details
#' A funnel plot (Light & Pillemer, 1984) is drawn in the active
#' graphics window. If \code{common} is TRUE, the estimate of the
#' common effect model is plotted as a vertical line. Similarly, if
#' \code{random} is TRUE, the estimate of the random effects model is
#' plotted. If \code{level} is not NULL, the corresponding approximate
#' confidence limits are drawn around the common effect estimate (if
#' \code{common} is TRUE) or the random effects estimate (if
#' \code{random} is TRUE and \code{common} is FALSE).
#' 
#' In the funnel plot, the standard error of the treatment estimates
#' is plotted on the y-axis by default (\code{yaxis = "se"}) which is
#' likely to be the best choice (Sterne & Egger, 2001). The only exception
#' is meta-analysis of diagnostic test accuracy studies (Deeks et al.,
#' 2005) where the inverse of the square root of the \emph{effective
#' study size} is used (\code{yaxis = "ess"}). Other possible choices
#' for \code{yaxis} are \code{"invvar"} (inverse of the variance),
#' \code{"invse"} (inverse of the standard error), \code{"size"}
#' (study size), and \code{"invsqrtsize"} (1 / sqrt(study size)).
#' 
#' If argument \code{yaxis} is not equal to \code{"size"},
#' \code{"invsqrtsize"} or \code{"ess"}, contour-enhanced funnel plots
#' can be produced (Peters et al., 2008) by specifying the contour
#' levels (argument \code{contour.levels}). By default (argument
#' \code{col.contour} missing), suitable gray levels will be used to
#' distinguish the contours. Different colours can be chosen by
#' argument \code{col.contour}.
#'
#' @note
#' R function \code{setvals} can be used to easily define the input for the
#' arguments \code{pch}, \code{text}, \code{cex}, \code{col}, \code{bg},
#' and \code{cex.studlab}.
#' 
#' @author Guido Schwarzer \email{guido.schwarzer@@uniklinik-freiburg.de}, Petra
#'   Graham \email{pgraham@@efs.mq.edu.au}
#' 
#' @seealso \code{\link{metabias}}, \code{\link{metabin}},
#'   \code{\link{metagen}}, \code{\link{radial}}
#' 
#' @references
#' Deeks JJ, Macaskill P, Irwig L (2005):
#' The performance of tests of publication bias and other sample size
#' effects in systematic reviews of diagnostic test accuracy was
#' assessed.
#' \emph{Journal of Clinical Epidemiology},
#' \bold{58}:882--93
#'
#' Light RJ & Pillemer DB (1984):
#' \emph{Summing Up. The Science of Reviewing Research}.
#' Cambridge: Harvard University Press
#' 
#' Peters JL, Sutton AJ, Jones DR, Abrams KR, Rushton L (2008):
#' Contour-enhanced meta-analysis funnel plots help distinguish
#' publication bias from other causes of asymmetry.
#' \emph{Journal of Clinical Epidemiology},
#' \bold{61}, 991--6
#' 
#' Sterne JAC & Egger M (2001):
#' Funnel plots for detecting bias in meta-analysis: Guidelines on
#' choice of axis.
#' \emph{Journal of Clinical Epidemiology},
#' \bold{54}, 1046--55
#' 
#' @keywords hplot
#' 
#' @examples
#' data(Olkin1995)
#' ma <- metabin(ev.exp, n.exp, ev.cont, n.cont,
#'   data = Olkin1995, subset = c(41, 47, 51, 59),
#'   studlab = paste(author, year),
#'   sm = "RR", method = "I")
#' 
#' # Standard funnel plot
#' #
#' funnel(ma)
#' 
#' # Funnel plot with confidence intervals, common effect estimate and
#' # contours
#' #
#' fun <- funnel(ma, common = TRUE, level = 0.95, type = "contour")
#' legend("topleft", fun$text.contour, fill = fun$col.contour, bg = "white")
#' 
#' # Contour-enhanced funnel plot with user-chosen colours
#' #
#' funnel(ma, common = TRUE,
#'   level = 0.95, contour = c(0.9, 0.95, 0.99),
#'   col.contour = c("darkgreen", "green", "lightgreen"),
#'   lwd = 2, cex = 2, pch = 16, studlab = TRUE, cex.studlab = 1.25)
#' legend(0.05, 0.05,
#'   c("0.1 > p > 0.05", "0.05 > p > 0.01", "< 0.01"),
#'   fill = c("darkgreen", "green", "lightgreen"))
#' 
#' fun <- funnel(ma, common = TRUE,
#'   level = 0.95, contour = c(0.9, 0.95, 0.99),
#'   col.contour = c("darkgreen", "green", "lightgreen"),
#'   lwd = 2, cex = 2, pch = 16, studlab = TRUE, cex.studlab = 1.25)
#' legend(0.05, 0.05, fun$text.contour, fill = fun$col.contour)
#' 
#' # Use different colours for log risk ratios below and above 0
#' #
#' funnel(ma, bg = setvals(TE < 0, c("green", "red")))
#'
#' @method funnel meta
#' @export

funnel.meta <- function(x,
                        #
                        type = "standard",
                        #
                        xlim = NULL, ylim = NULL, xlab = NULL, ylab = NULL,
                        #
                        common = x$common, random = x$random,
                        #
                        axes = TRUE,
                        at = NULL,
                        pch = if (!inherits(x, "trimfill"))
                                21 else ifelse(x$trimfill, 1, 21),
                        text = NULL, cex = 1,
                        lty.common = 2, lty.random = 9,
                        lwd = 1, lwd.common = lwd, lwd.random = lwd,
                        col = "black", bg = "darkgray",
                        col.common = "black", col.random = "black",
                        #
                        log, yaxis,
                        contour.levels =
                          if (type == "contour")
                            c(0.90, 0.95, 0.99) else NULL,
                        col.contour =
                          if (type == "contour")
                            c("gray80", "gray70", "gray60") else NULL,
                        #
                        ref,
                        #
                        level = if (common | random) x$level else NULL,
                        studlab = FALSE, cex.studlab = 0.8, pos.studlab = 2,
                        #
                        ref.triangle = FALSE,
                        lty.ref = 1,
                        lwd.ref = lwd,
                        col.ref = "black",
                        lty.ref.triangle = 5,
                        #
                        backtransf = x$backtransf,
                        pscale = x$pscale,
                        irscale = x$irscale,
                        irunit = x$irunit,
                        #
                        warn.deprecated = gs("warn.deprecated"),
                        ...) {
  
  #
  #
  # (1) Check for meta object and upgrade older meta object
  #
  #
  
  chkclass(x, "meta")
  chksuitable(x, "Funnel plot", "metamerge", check.mlm = FALSE)
  #
  x.name <- deparse(substitute(x))
  x <- updateversion(x)
  #
  selected <- estimable(x, "Funnel plot: ")
  
  
  #
  #
  # (2) Check other arguments
  #
  #
  
  type <- setchar(type, c("standard", "contour"))
  #
  args  <- list(...)
  chklogical(warn.deprecated)
  #
  common <- deprecated(common, missing(common), args, "fixed",
                       warn.deprecated)
  chklogical(common)
  chklogical(random)
  chklogical(axes)
  if (!is.null(at))
    chknumeric(at)
  #
  if (!missing(pch)) {
    error <- try(pch <- catch(enquo(pch), x), silent = TRUE)
    if (inherits(error, "try-error")) {
      pch <- catch(enquo(pch), x$data)
      if (isCol(x$data, ".subset"))
        pch <- pch[x$data$.subset]
    }
  }
  chknumeric(pch)
  #
  if (!missing(text)) {
    error <- try(text <- catch(enquo(text), x), silent = TRUE)
    if (inherits(error, "try-error")) {
      text <- catch(enquo(text), x$data)
      if (isCol(x$data, ".subset"))
        text <- text[x$data$.subset]
    }
  }
  #
  if (!missing(cex)) {
    error <- try(cex <- catch(enquo(cex), x), silent = TRUE)
    if (inherits(error, "try-error")) {
      cex <- catch(enquo(cex), x$data)
      if (isCol(x$data, ".subset"))
        cex <- cex[x$data$.subset]
    }
  }
  if (length(cex) == 1 & length(x$TE) > 1)
    cex <- rep(cex, length(x$TE))
  chknumeric(cex)
  #
  lty.common <- deprecated(lty.common, missing(lty.common), args, "lty.fixed",
                           warn.deprecated)
  chknumeric(lty.common, length = 1)
  chknumeric(lty.random, length = 1)
  chknumeric(lwd, length = 1)
  lwd.common <- deprecated(lwd.common, missing(lwd.common), args, "lwd.fixed",
                           warn.deprecated)
  chknumeric(lwd.common, length = 1)
  chknumeric(lwd.random, length = 1)
  #
  if (!missing(col)) {
    error <- try(col <- catch(enquo(col), x), silent = TRUE)
    if (inherits(error, "try-error")) {
      col <- catch(enquo(col), x$data)
      if (isCol(x$data, ".subset"))
        col <- col[x$data$.subset]
    }
  }
  #
  if (length(col) == 1 & length(x$TE) > 1)
    col <- rep(col, length(x$TE))
  #
  if (!missing(bg)) {
    error <- try(bg <- catch(enquo(bg), x), silent = TRUE)
    if (inherits(error, "try-error")) {
      bg <- catch(enquo(bg), x$data)
      if (isCol(x$data, ".subset"))
        bg <- bg[x$data$.subset]
    }
  }
  #
  if (length(bg) == 1 & length(x$TE) > 1)
    bg <- rep(bg, length(x$TE))
  #
  if (length(pch) == 1 & length(x$TE) > 1)
    pch <- rep(pch, length(x$TE))
  #
  col.common <- deprecated(col.common, missing(col.common), args, "col.fixed",
                           warn.deprecated)
  #
  sm <- x$sm
  #
  if (missing(yaxis))
    if (inherits(x, "metabin") && sm == "DOR")
      yaxis <- "ess"
  else
    yaxis <- "se"
  #
  yaxis <- setchar(yaxis, c("se", "invse", "invvar",
                            "size", "invsqrtsize", "ess"))
  #
  if (!is.null(contour.levels))
    chklevel(contour.levels, length = 0, ci = FALSE)
  #
  chklogical(backtransf)
  #
  pscale <- replaceNULL(pscale, 1)
  chknumeric_strict(pscale, length = 1)
  #
  irscale <- replaceNULL(irscale, 1)
  chknumeric_strict(irscale, length = 1)
  #
  irunit <- replaceNA(irunit, "")
  if (!is.null(irunit))
    chkchar(irunit, length = 1)
  #
  scale <- 1
  if (backtransf) {
    if (is_prop(sm) || sm == "RD")
      scale <- pscale
    else if (is_rate(sm) || sm == "IRD")
      scale <- irscale
  }
  #
  x.backtransf <- is_relative_effect(sm) & backtransf
  VE.backtransf <- sm == "VE" & backtransf
  #
  axis.only.backtransf <-
    backtransf &&
    (sm %in% c("ZCOR",
               "PLOGIT", "PLN", "PAS", "PFT",
               "IRLN", "IRS", "IRFT",
               "MLN") ||
       (scale != 1 && sm %in% c("PRAW", "IR", "RD", "IRD")))
  #
  miss.ref <- missing(ref)
  if (miss.ref) {
    if (is_single(sm)) {
      if (!is.null(x$null.effect))
        ref <- x$null.effect
      else
        ref <- NA
    }
    else if (x.backtransf)
      ref <- 1
    else
      ref <- 0
  }
  else
    chknumeric(ref, length = 1)
  if (!is.null(level))
    chklevel(level)
  #
  if (!missing(cex.studlab)) {
    error <-
      try(cex.studlab <- catch(enquo(cex.studlab), x), silent = TRUE)
    if (inherits(error, "try-error")) {
      cex.studlab <- catch(enquo(cex.studlab), x$data)
      if (isCol(x$data, ".subset"))
        cex.studlab <- cex.studlab[x$data$.subset]
    }
  }
  if (length(cex.studlab) == 1 & length(x$TE) > 1)
    cex.studlab <- rep(cex.studlab, length(x$TE))
  chknumeric(cex.studlab)
  #
  pos.studlab <- as.numeric(setchar(pos.studlab, as.character(1:4)))
  chklogical(ref.triangle)
  chknumeric(lty.ref, length = 1)
  chknumeric(lwd.ref, length = 1)
  chknumeric(lty.ref.triangle, length = 1)
  
  
  #
  #
  # (3) Check length of essential variables
  #
  #
  
  TE <- x$TE
  k.All <- length(TE)
  seTE <- x$seTE
  seTE[is.infinite(seTE)] <- NA
  #
  if (is.logical(studlab))
    if (studlab) {
      slab <- TRUE
      studlab <- x$studlab
    }
  else
    slab <- FALSE
  else
    slab <- TRUE
  #
  fun <- "funnel"
  chklength(seTE, k.All, fun)
  if (slab)
    chklength(studlab, k.All, fun)
  #
  if (!is.null(text))
    chklength(text, k.All, fun)
  #
  # Exclude studies from funnel plot
  #
  if (!all(selected)) {
    TE <- TE[selected]
    seTE <- seTE[selected]
    if (slab)
      studlab <- studlab[selected]
    #
    if (!is.null(pch))
      pch <- pch[selected]
    if (!is.null(text))
      text <- text[selected]
    if (!is.null(cex))
      cex <- cex[selected]
    if (!is.null(col))
      col <- col[selected]
    if (!is.null(bg))
      bg <- bg[selected]
    if (!is.null(cex.studlab))
      cex.studlab <- cex.studlab[selected]
    if (length(pos.studlab) > 1L)
      pos.studlab <- rep_len(pos.studlab, length(selected))[selected]
  }
  
  
  #
  #
  # (4) Further assignments
  #
  #
  
  TE.common <- x$TE.common
  TE.random <- x$TE.random[1]
  #
  if (missing(log))
    if (x.backtransf)
      log <- "x"
  else
    log <- ""
  #  
  if (yaxis == "se")
    seTE.min <- 0
  else
    seTE.min <- min(seTE, na.rm = TRUE)
  #
  seTE.max <- max(seTE, na.rm = TRUE)
  #
  if (x.backtransf)
    ref <- log(ref)
  else if (sm == "PFT") {
    if (inherits(x, "trimfill"))
      ref <- transf(ref, "PAS")
    else
      ref <- transf(ref, sm, n = x$n.harmonic.mean)
  }
  else if (sm == "IRFT") {
    if (inherits(x, "trimfill"))
      ref <- transf(ref, "IRS")
    else
      ref <- transf(ref, sm, time = x$t.harmonic.mean)
  }
  else if (is_single(sm))
    ref <- transf(ref, sm)
  #
  ref.contour <- ref
  #
  if (!is.null(level)) {
    #
    seTE.seq <- seq(seTE.min, seTE.max, length.out = 500)
    #
    if (random & !common)
      ciTE <- ci(TE.random, seTE.seq, level)
    else
      ciTE <- ci(TE.common, seTE.seq, level)
    #
    ciTE.ref <- ci(ref, seTE.seq, level)
    #
    if ((common | random) & ref.triangle) {
      xlim.lower <- min(c(TE, ciTE$lower, ciTE.ref$lower), na.rm = TRUE)
      xlim.upper <- max(c(TE, ciTE$upper, ciTE.ref$upper), na.rm = TRUE)
    }
    #
    else if (ref.triangle) {
      xlim.lower <- min(c(TE, ciTE.ref$lower), na.rm = TRUE)
      xlim.upper <- max(c(TE, ciTE.ref$upper), na.rm = TRUE)
    }
    #
    else {
      xlim.lower <- min(c(TE, ciTE$lower), na.rm = TRUE)
      xlim.upper <- max(c(TE, ciTE$upper), na.rm = TRUE)
    }
    #
    TE.xlim <- c(xlim.lower * ifelse(xlim.lower < 0, 1.025, 1 / 1.025),
                 xlim.upper * ifelse(xlim.upper > 0, 1.025, 1 / 1.025))
  }
  #
  if (x.backtransf) {
    TE <- exp(TE)
    TE.common <- exp(TE.common)
    TE.random <- exp(TE.random)
    ref <- exp(ref)
    #
    if (!is.null(level)) {
      ciTE$lower <- exp(ciTE$lower)
      ciTE$upper <- exp(ciTE$upper)
      #
      ciTE.ref$lower <- exp(ciTE.ref$lower)
      ciTE.ref$upper <- exp(ciTE.ref$upper)
      #
      TE.xlim <- exp(TE.xlim)
    }
  }
  else if (VE.backtransf) {
    TE <- -TE
    TE.common <- -TE.common
    TE.random <- -TE.random
    ref <- -ref
    #
    if (!is.null(level)) {
      tl <- -ciTE$upper
      ciTE$upper <- -ciTE$lower
      ciTE$lower <- tl
      #
      tl <- -ciTE.ref$upper
      ciTE.ref$upper <- -ciTE.ref$lower
      ciTE.ref$lower <- tl
      #
      TE.xlim <- rev(-TE.xlim)
    }
  }
  # y-value: weight
  #
  if (yaxis == "se")
    weight <- seTE
  else if (yaxis == "invse")
    weight <- 1 / seTE
  else if (yaxis == "invvar")
    weight <- 1 / seTE^2
  else if (yaxis %in% c("size", "invsqrtsize")) {
    if (inherits(x, "metabin") || inherits(x, "metacont"))
      weight <- floor(x$n.e) + floor(x$n.c)
    else if (length(x$n.e) > 0 & length(x$n.c) > 0)
      weight <- floor(x$n.e) + floor(x$n.c)
    else if (inherits(x, "metaprop"))
      weight <- floor(x$n)
    else if (length(x$n) > 0)
      weight <- floor(x$n)
    else if (length(x$n.e) > 0)
      weight <- floor(x$n.e)
    else if (length(x$n.c) > 0)
      weight <- floor(x$n.c)
    else
      stop("No information on sample size available in object '",
           x.name, "'.")
  }
  else if (yaxis == "ess") {
    if (inherits(x, "metabin") || inherits(x, "metacont"))
      weight <- 4 * floor(x$n.e) * floor(x$n.c) /
        (floor(x$n.e) + floor(x$n.c))
    else if (length(x$n.e) > 0 & length(x$n.c) > 0)
      weight <- 4 * floor(x$n.e) * floor(x$n.c) /
        (floor(x$n.e) + floor(x$n.c))
    else
      stop("No information on sample size available in object '",
           x.name, "'.")
  }
  #
  if (yaxis %in% c("size", "invsqrtsize", "ess"))
    weight <- weight[selected]
  #
  if (yaxis %in% c("invsqrtsize", "ess"))
    weight <- 1 / sqrt(weight)
  #
  # x-axis: labels / xlim
  #
  if (is.null(xlab)) {
    if (backtransf) {
      xlab <- xlab_meta(sm, backtransf, pscale = scale,
                        irscale = scale, irunit = irunit)
      #
      if (xlab == "") {
        if (is_prop(sm))
          xlab <- "Proportion"
        else if (is_rate(sm))
          xlab <- "Incidence Rate"
        else if (is_mean(sm))
          xlab <- "Mean"
      }
    }
    else
      xlab <- xlab_meta(sm, FALSE)
  }
  #
  if (axis.only.backtransf & !is.null(xlim)) {
    xlim.transf <- transf_xvals(xlim / scale, sm, x)
    #
    xlim.fallback <-
      if (!is.null(level) &
          (yaxis == "se" |
           yaxis == "invse" |
           yaxis == "invvar"))
        TE.xlim
    else
      range(TE, na.rm = TRUE)
    #
    xlim.transf[!is.finite(xlim.transf)] <-
      xlim.fallback[!is.finite(xlim.transf)]
    #
    xlim <- xlim.transf
  }
  #
  if (is.null(xlim) & !is.null(level) & yaxis %in% c("se", "invse", "invvar"))
    xlim <- TE.xlim
  else if (is.null(xlim))
    xlim <- range(TE, na.rm = TRUE)
  #
  # y-axis: labels / ylim
  #
  if (yaxis == "se" & is.null(ylab))
    ylab <- "Standard Error"
  else if (yaxis == "invse" & is.null(ylab))
    ylab <- "Inverse of Standard Error"
  else if (yaxis == "invvar" & is.null(ylab))
    ylab <- "Inverse of Variance"
  else if (yaxis == "size" & is.null(ylab))
    ylab <- "Study Size"
  else if (yaxis == "invsqrtsize" & is.null(ylab))
    ylab <- "1 / root(Study Size)"
  else if (yaxis == "ess" & is.null(ylab))
    ylab <- "1 / root(Effective Study Size)"
  #
  if (is.null(ylim) & yaxis %in% c("se", "invsqrtsize", "ess"))
    ylim <- c(max(weight, na.rm = TRUE), 0)
  if (is.null(ylim))
    ylim <- range(weight, na.rm = TRUE)
  
  
  #
  #
  # (5) Produce funnel plot
  #
  #
  
  args$x <- TE
  args$y <- weight
  args$type <- "n"
  args$xlim <- xlim
  args$ylim <- ylim
  args$xlab <- xlab
  args$ylab <- ylab
  #
  args$axes <- FALSE
  #
  args$log <- log
  #
  args$fixed <- NULL
  args$lty.fixed <- NULL
  args$lwd.fixed <- NULL
  args$col.fixed <- NULL
  #
  do.call("plot", args)
  #
  if (axes)
    axes_ticks1(xlim, sm, x, at, VE.backtransf, axis.only.backtransf, scale)
  #
  # Add contour shades (enhanced funnel plots)
  #
  if (!is.null(contour.levels) &
      !(yaxis %in% c("size", "invsqrtsize", "ess"))) {
    #
    if (is.null(col.contour))
      if (length(contour.levels) < 2)
        col.contour <- "gray60"
    else
      col.contour <- gray(seq(0.6, 0.9, len = length(contour.levels)))
    #
    if (length(contour.levels) != length(col.contour))
      stop("Arguments 'contour.levels' and 'col.contour' must be of ",
           "the same length.")
    #
    seTE.cont <- seq(seTE.max, seTE.min, length.out = 500)
    #
    j <- 0
    #
    for (i in contour.levels) {
      #
      j <- j + 1
      #
      ciContour <- ci(ref.contour, seTE.cont, i)
      #
      if (x.backtransf) {
        ciContour$TE    <- exp(ciContour$TE)
        ciContour$lower <- exp(ciContour$lower)
        ciContour$upper <- exp(ciContour$upper)
      }
      else if (VE.backtransf) {
        ciContour$TE <- -ciContour$TE
        #
        tl <- -ciContour$upper
        ciContour$upper <- -ciContour$lower
        ciContour$lower <- tl
      }
      #
      sel.l <- ciContour$lower > min(xlim) & ciContour$lower < max(xlim)
      sel.u <- ciContour$upper > min(xlim) & ciContour$upper < max(xlim)
      #
      min.l <- min(ciContour$lower)
      max.l <- max(ciContour$lower)
      min.u <- min(ciContour$upper)
      max.u <- max(ciContour$upper)
      #
      if (yaxis == "se") {
        if (max.u < min(xlim) | min.l > max(xlim)) {
          contour.u.x <- c(min(xlim), min(xlim), max(xlim), max(xlim))
          contour.u.y <- c(min(ylim), max(ylim), max(ylim), min(ylim))
          contour.l.x <- NA
          contour.l.y <- NA
        }
        else {
          contour.l.x <- c(min(xlim), min(xlim),
                           ciContour$lower[sel.l],
                           if (any(sel.l)) max(ciContour$lower[sel.l]) else NA)
          contour.l.y <- c(min(ylim), max(ylim), seTE.cont[sel.l],
                           min(ylim))
          #
          contour.u.x <- c(max(xlim), max(xlim),
                           ciContour$upper[sel.u],
                           if (any(sel.u)) min(ciContour$upper[sel.u]) else NA)
          contour.u.y <- c(min(ylim), max(ylim), seTE.cont[sel.u],
                           min(ylim))
        }
      }
      #
      if (yaxis == "invvar") {
        if (max.u < min(xlim) | min.l > max(xlim)) {
          contour.u.x <- c(min(xlim), min(xlim), max(xlim), max(xlim))
          contour.u.y <- c(max(ylim), min(ylim), min(ylim), max(ylim))
          contour.l.x <- NA
          contour.l.y <- NA
        }
        else {
          contour.l.x <- c(min(xlim), min(xlim),
                           ciContour$lower[sel.l],
                           if (any(sel.l)) max(ciContour$lower[sel.l]) else NA)
          contour.l.y <- c(max(ylim), min(ylim), 1 / seTE.cont[sel.l]^2,
                           max(ylim))
          #
          contour.u.x <- c(max(xlim), max(xlim),
                           ciContour$upper[sel.u],
                           if (any(sel.u)) min(ciContour$upper[sel.u]) else NA)
          contour.u.y <- c(max(ylim), min(ylim), 1 / seTE.cont[sel.u]^2,
                           max(ylim))
        }
      }
      #
      if (yaxis == "invse") {
        if (max.u < min(xlim) | min.l > max(xlim)) {
          contour.u.x <- c(min(xlim), min(xlim), max(xlim), max(xlim))
          contour.u.y <- c(max(ylim), min(ylim), min(ylim), max(ylim))
          contour.l.x <- NA
          contour.l.y <- NA
        }
        else {
          contour.l.x <- c(min(xlim), min(xlim),
                           ciContour$lower[sel.l],
                           if (any(sel.l)) max(ciContour$lower[sel.l]) else NA)
          contour.l.y <- c(max(ylim), min(ylim), 1 / seTE.cont[sel.l],
                           max(ylim))
          #
          contour.u.x <- c(max(xlim), max(xlim),
                           ciContour$upper[sel.u],
                           if (any(sel.u)) min(ciContour$upper[sel.u]) else NA)
          contour.u.y <- c(max(ylim), min(ylim), 1 / seTE.cont[sel.u],
                           max(ylim))
        }
      }
      #
      polygon(contour.l.x, contour.l.y,
              col = col.contour[j], border = FALSE)
      #
      polygon(contour.u.x, contour.u.y,
              col = col.contour[j], border = FALSE)
    }
  }
  #
  # Add results for individual studies
  #
  if (is.null(text))
    points(TE, weight, pch = pch, cex = cex, col = col, bg = bg)
  else
    text(TE, weight, labels = text, cex = cex, col = col)
  #
  # Add results for meta-analysis
  #
  if (common)
    lines(c(TE.common, TE.common), range(ylim),
          lty = lty.common, lwd = lwd.common, col = col.common)
  #
  if (random)
    lines(c(TE.random, TE.random), range(ylim),
          lty = lty.random, lwd = lwd.random, col = col.random)
  #
  if (ref.triangle)
    lines(c(ref, ref), range(ylim),
          lty = lty.ref, lwd = lwd.ref, col = col.ref)
  #
  # Add approximate confidence intervals
  #
  if (!is.null(level)) {
    if (common | random | !ref.triangle) {
      tlow <- ciTE$lower
      tupp <- ciTE$upper
      #
      lty.lines <- if (random & !common) lty.random else lty.common
      lwd.lines <- if (random & !common) lwd.random else lwd.common
      col.lines <- if (random & !common) col.random else col.common
      #
      if (yaxis == "se") {
        points(tlow, seTE.seq, type = "l", lty = lty.lines, lwd = lwd.lines,
               col = col.lines)
        points(tupp, seTE.seq, type = "l", lty = lty.lines, lwd = lwd.lines,
               col = col.lines)
      }
      else if (yaxis == "invse") {
        points(tlow, 1 / seTE.seq, type = "l",
               lty = lty.lines, lwd = lwd.lines,
               col = col.lines)
        points(tupp, 1 / seTE.seq, type = "l",
               lty = lty.lines, lwd = lwd.lines,
               col = col.lines)
      }
      else if (yaxis == "invvar") {
        points(tlow, 1 / seTE.seq^2, type = "l",
               lty = lty.lines, lwd = lwd.lines,
               col = col.lines)
        points(tupp, 1 / seTE.seq^2, type = "l",
               lty = lty.lines, lwd = lwd.lines,
               col = col.lines)
      }
    }
    #
    if (ref.triangle) {
      tlow <- ciTE.ref$lower
      tupp <- ciTE.ref$upper
      #
      if (yaxis == "se") {
        points(tlow, seTE.seq, type = "l", lty = lty.ref.triangle,
               lwd = lwd.ref, col = col.ref)
        points(tupp, seTE.seq, type = "l", lty = lty.ref.triangle,
               lwd = lwd.ref, col = col.ref)
      }
      else if (yaxis == "invse") {
        points(tlow, 1 / seTE.seq, type = "l", lty = lty.ref.triangle,
               lwd = lwd.ref, col = col.ref)
        points(tupp, 1 / seTE.seq, type = "l", lty = lty.ref.triangle,
               lwd = lwd.ref, col = col.ref)
      }
      else if (yaxis == "invvar") {
        points(tlow, 1 / seTE.seq^2, type = "l", lty = lty.ref.triangle,
               lwd = lwd.ref, col = col.ref)
        points(tupp, 1 / seTE.seq^2, type = "l", lty = lty.ref.triangle,
               lwd = lwd.ref, col = col.ref)
      }
    }
  }
  #
  # Add study labels
  #
  if (!is.logical(studlab) && length(studlab) > 0)
    text(TE, weight, labels = studlab, pos = pos.studlab, cex = cex.studlab) 
  
  
  #
  #
  # (6) Return information on funnel plot
  #
  #
  
  res <- list(xvals = TE, yvals = weight,
              pch = pch, text = text, cex = cex, col = col,
              bg = bg, cex.studlab = cex.studlab)
  #
  res$xlim <- xlim
  res$ylim <- ylim
  #
  if (!is.null(contour.levels) &
      !(yaxis %in% c("size", "invsqrtsize", "ess"))) {
    res$contour.levels <- contour.levels
    res$col.contour <- col.contour
    #
    tc <- vector("character", 0)
    #
    while (length(contour.levels) >= 2) {
      tc <- c(tc, paste(1 - contour.levels[1], "> p >", 1 - contour.levels[2]))
      contour.levels <- contour.levels[-1]
    }
    #
    res$text.contour <- c(tc, paste("<", 1 - contour.levels))
  }
  
  invisible(res)
}





#' @rdname funnel.meta
#' @export setvals

setvals <- function(x, vals = seq_along(unique(x))) {
  if (is.factor(x))
    levs <- levels(x)
  else
    levs <- sort(unique(x))
  #
  if (length(levs) != length(vals))
    stop("Length of argument 'vals' must be identical to the number of ",
         "unique values in argument 'x'.", call. = FALSE)
  #
  res <- factor(x, levels = levs, labels = vals)
  #
  res <- as.character(res)
  #
  if (is.numeric(vals))
    res <- as.numeric(res)
  #
  res
}
