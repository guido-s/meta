#' Bubble plot to display the result of a meta-regression
#'
#' @description
#' Draw a bubble plot to display the result of a meta-regression. This is a
#' wrapper function for \code{\link[metafor]{regplot}} from R package
#' \bold{metafor} (Viechtbauer 2010).
# 
#' @aliases bubble bubble.metareg
#'
#' @param x An object of class \code{metareg}.
#' @param covariate A character string naming a non-intercept column of the
#'   fitted model matrix. By default, the first such column is selected.
#' @param regline A logical indicating whether the fitted regression line
#'   should be displayed.
#' @param ci A logical indicating whether pointwise confidence intervals
#'   for the mean effect should be displayed.
#' @param prediction A logical indicating whether prediction intervals
#'   for the true effect in a new study should be displayed.
#' @param level The level for both confidence and prediction intervals.
#' @param xlim The x-axis limits, on the covariate scale.
#' @param ylim The y-axis limits, on the original scale when automatic
#'   back-transformation is active, including any scaling by \code{pscale}
#'   or \code{irscale}, and on the transformed scale otherwise; see Details.
#' @param xlab A label for the x-axis.
#' @param ylab A label for the y-axis.
#' @param ref A numeric reference value, using the same scale convention as
#'   \code{\link{forest.meta}}; see Details. No reference line is plotted if
#'   \code{ref = NA}.
#' @param backtransf A logical indicating whether y-axis tick labels should
#'   be back-transformed; study and model coordinates are unchanged. For
#'   example, odds ratios rather than log odds ratios are shown if
#'   \code{TRUE}. Freeman-Tukey transformations use approximate
#'   back-transformations; see Details.
#' @param pscale A numeric scaling factor for printing single event
#'   probabilities or risk differences when the summary measure of the
#'   original meta-analysis is \code{"PLOGIT"}, \code{"PLN"},
#'   \code{"PRAW"}, \code{"PAS"}, \code{"PFT"}, or \code{"RD"}.
#' @param irscale A numeric defining a scaling factor for printing of
#'   single incidence rates or incidence rate differences when the summary
#'   measure of the original meta-analysis is \code{"IR"}, \code{"IRLN"},
#'   \code{"IRS"}, \code{"IRFT"}, or \code{"IRD"}.
#' @param irunit A character specifying the time unit used to
#'   calculate rates, e.g., person-years.
#' @param cex Numeric plotting sizes, or \code{"common"}, \code{"fixed"}, or
#'   \code{"random"}. If omitted or \code{"random"}, sizes are based on the
#'   fitted model weights. \code{"common"} and \code{"fixed"} use inverse
#'   standard errors. Numeric sizes are passed directly to
#'   \code{\link[metafor]{regplot}}.
#' @param min.cex,max.cex Lower and upper plotting-size limits used by
#'   \code{\link[metafor]{regplot}} when sizes are not explicitly provided
#'   for individual studies.
#' @param pch Plotting symbols for individual studies.
#' @param bg Background colours of plotting symbols (used for \code{pch} in
#'   \code{21:25}).
#' @param lty A named list specifying line types, or a line type for the
#'   regression line; see \code{\link{meta-formatting}}. Numeric codes,
#'   names (\code{"blank"}, \code{"solid"}, \code{"dashed"}, \code{"dotted"},
#'   \code{"dotdash"}, \code{"longdash"}, \code{"twodash"}), and custom dash
#'   patterns as described in \code{\link[graphics]{par}} are accepted.
#' @param lwd A named list specifying line widths, or a line width for the
#'   regression line; see \code{\link{meta-formatting}}.
#' @param col A named list specifying colours, or colours for study-symbol
#'   borders; see \code{\link{meta-formatting}}.
#' @param fill A named list specifying confidence- and prediction-band fills;
#'   see \code{\link{meta-formatting}}.
#' @param studlab A logical indicating whether to print study labels, or a
#'   vector of custom labels. Labels are subsetted automatically to the
#'   plotted studies.
#' @param cex.studlab The size of study labels, passed to \code{labsize} in
#'   \code{\link[metafor]{regplot}}.
#' @param \dots Additional arguments to \code{\link[metafor]{regplot}},
#'   including individual formatting arguments; see Details.
#' @param pred A logical or prediction object created with
#'   \code{\link[metafor]{predict.rma}}, passed to
#'   \code{\link[metafor]{regplot}}. This argument must be supplied using its
#'   full name, \code{pred}. A prediction object must be accompanied by
#'   argument \code{xvals} in \code{...}.
#'
#' @details
#' A bubble plot displays observed study effects against one column of the
#' model matrix from the fitted meta-regression. The plot is drawn by
#' \code{\link[metafor]{regplot}}, which determines bubble sizes, label
#' placement, axes, regression lines, and interval bands.
#'
#' Argument \code{covariate} selects the model-matrix column shown on the
#' x-axis. For a numeric covariate entered as a single linear term, this column
#' is equal to the covariate. Factors, interactions, polynomials, and splines
#' can produce several columns in the model-matrix. The mean values of other
#' columns from the model-matrix are used to calculate the regression line.
#' Factor columns, if selected by argument \code{covariate}, are displayed
#' individually; separate reference-versus-category plots are no longer
#' available.
#'
#' Note that selecting a single column from a covariate entered as a polynomial
#' or spline in the meta-regression does not reconstruct the fitted curve. For
#' such situations, predictions can be supplied through arguments \code{pred}
#' and \code{xvals}; see \code{\link[metafor]{regplot}}.
#'
#' Confidence bands describe uncertainty in the mean effect and are pointwise,
#' not simultaneous. Prediction bands additionally incorporate between-study
#' heterogeneity. Both use argument \code{level}.
#'
#' Argument \code{atransf} supplied through \code{\dots} takes precedence
#' over \code{backtransf}. If \code{atransf} is not supplied and
#' \code{backtransf = TRUE}, tick labels are back-transformed using
#' \code{\link{backtransf}} and scaled by \code{pscale} for proportions and
#' risk differences, or \code{irscale} for rates and rate differences.
#'
#' Arcsine differences (\code{"ASD"}) and differences of square-root rates
#' (\code{"IRSD"}) have no unique back-transformation. Without a custom
#' back-transformation, their tick labels, limits, and reference values remain
#' on the transformed scale. An explicit request for \code{backtransf = TRUE}
#' is ignored with a warning. Explicit \code{atransf} still takes precedence.
#'
#' For vaccine efficacy or effectiveness (\code{sm = "VE"}), plotting
#' coordinates retain the log vaccine-ratio orientation, preserving the visual
#' slope of the regression line. With automatic back-transformation, tick
#' labels show efficacy or effectiveness percentages. Supply \code{ylim},
#' \code{at}, and \code{ref} as percentages; they are converted internally.
#' Limits supplied in \code{ylim} are ordered internally so that percentages
#' increase from top to bottom.
#'
#' With automatic back-transformation, supply \code{ylim} and tick positions
#' in \code{at} on the original scale, including any scaling by \code{pscale}
#' or \code{irscale}, as in \code{\link{forest.meta}}. For example, use
#' \code{at = c(0.02, 0.1, 0.27)} for proportions, or
#' \code{at = c(2, 10, 27)} with \code{pscale = 100}. Values are transformed
#' internally to the transformed scale and must map to finite values.
#' With \code{backtransf = FALSE}, supply transformed-scale coordinates instead.
#' If the original meta-analysis defines a custom \code{func.backtransf},
#' automatic conversion of supplied \code{ylim} or \code{at} requires
#' \code{func.transf}. The known exponential inverse is supported without
#' \code{func.transf}. Default plots without supplied coordinates, and
#' \code{at = NULL} or \code{at = numeric(0)}, do not require a forward
#' transformation. Alternatively, supply explicit \code{atransf} with
#' transformed-scale limits and ticks.
#'
#' For Freeman-Tukey transformed proportions (\code{"PFT"}), the PAS inverse
#' is used; for Freeman-Tukey transformed rates (\code{"IRFT"}), the IRS
#' inverse is used. These denominator-free display scales are approximate
#' and do not generally recover the original study proportions or rates.
#' Limits and ticks use the corresponding PAS or IRS forward transformation.
#' Automatic tick marks outside the valid domain of the built-in
#' back-transformation are omitted; the regression line and limits of confidence
#' and prediction intervals are not clipped to that domain.
#'
#' Other tick-label transformations can be supplied through \code{atransf},
#' for example, \code{atransf = function(z) 1000 * backtransf(z, sm = "PAS")}
#' for arcsine-transformed proportions expressed as events per 1000
#' observations. An appropriate \code{ylab} should also be supplied.
#' For such custom transformations, provide \code{ylim} and \code{at}
#' on the transformed scale, since their inverse cannot generally be inferred.
#' The exception is explicit \code{atransf = exp}, for which original-scale
#' limits and ticks are converted using \code{log}. Automatic scaling is not
#' applied when \code{atransf} is supplied explicitly.
#'
#' Plotting coordinates remain on the transformed scale. For single-outcome
#' summary measures, explicit \code{ref} values are supplied on the
#' untransformed scale, without scaling by \code{pscale} or \code{irscale},
#' even when \code{backtransf = FALSE}, as in \code{\link{forest.meta}}.
#' For exponential axes, and for vaccine efficacy with automatic
#' back-transformation, \code{ref} is also supplied on the unscaled
#' untransformed scale. Otherwise, \code{ref} is on the transformed scale.
#' For Freeman-Tukey transformed proportions (\code{sm = "PFT"}) and
#' rates (\code{sm = "IRFT"}), automatic back-transformation uses the arcsine
#' (\code{sm = "PAS"} in \code{\link{metaprop}}) or square root
#' (\code{sm = "IRS"} in \code{\link{metarate}}) reference conversion,
#' respectively. Otherwise, the stored harmonic-mean sample size or
#' observation time is used, except for trim-and-fill results, which use
#' PAS or IRS. Stored null effects are converted automatically when
#' necessary. Argument \code{transf} is ignored with a warning to use
#' \code{atransf}.
#'
#' Deprecated arguments \code{pos.studlab}, \code{offset}, \code{axes},
#' and \code{box} are ignored with a warning.
#'
#' Bubble sizing follows \code{\link[metafor]{regplot}}. The default uses
#' square roots of the weights from the fitted meta-regression, rescaled
#' between \code{min.cex} and \code{max.cex}. Numeric \code{cex} values are used
#' directly. Like \code{studlab}, arguments \code{cex}, \code{pch}, \code{bg},
#' and \code{col} (or \code{col$col} when supplied as a named list) accept
#' study-specific vectors. Values for excluded or omitted studies are
#' removed automatically.
#'
#' @return Invisibly returns the object produced by
#'   \code{\link[metafor]{regplot}}, containing information about the
#'   plotted studies.
#'
#' @author Guido Schwarzer \email{guido.schwarzer@@uniklinik-freiburg.de}
#'
#' @seealso \code{\link{metareg}}, \code{\link[metafor]{regplot}},
#'   \code{\link{meta-formatting}}
#'
#' @references
#' Thompson SG, Higgins JP (2002):
#' How should meta-regression analyses be undertaken and interpreted?
#' \emph{Statistics in Medicine}, \bold{21}, 1559--73
#'
#' Viechtbauer W (2010):
#' Conducting Meta-Analyses in R with the Metafor Package.
#' \emph{Journal of Statistical Software},
#' \bold{36}, 1--48
#' 
#' @keywords hplot
#' 
#' @examples
#' data(Fleiss1993cont)
#' 
#' # Add some (fictitious) grouping variables:
#' Fleiss1993cont$age <- c(55, 65, 52, 65, 58)
#' Fleiss1993cont$region <- c("Europe", "Europe", "Asia", "Asia", "Europe")
#' 
#' ma <- metacont(n.psyc, mean.psyc, sd.psyc, n.cont, mean.cont, sd.cont,
#'   data = Fleiss1993cont, sm = "SMD", studlab = study)
#' 
#' mr <- metareg(ma, age)
#' bubble(mr)
#' bubble(mr, ci = FALSE, lwd = 2, col.line = "blue", studlab = TRUE)
#' bubble(mr, prediction = TRUE, fill = list(ci = "gray80", predict = NA))
#' 
#' mr2 <- metareg(ma, age + region)
#' bubble(mr2, covariate = "age", xlim = c(50, 70))
#'
#' @rdname bubble.metareg
#' @method bubble metareg
#' @export

bubble.metareg <- function(x,
                           #
                           covariate = NULL,
                           #
                           regline = TRUE, ci = TRUE, prediction = FALSE,
                           level = x$.meta$level.ma,
                           #
                           xlim, ylim, xlab, ylab,
                           #
                           ref,
                           #
                           backtransf = x$.meta$x$backtransf,
                           pscale = x$.meta$x$pscale,
                           irscale = x$.meta$x$irscale,
                           irunit = x$.meta$x$irunit,
                           #
                           cex, min.cex = 0.5, max.cex = 3,
                           pch = 21, bg = "darkgray",
                           #
                           lty = NULL,
                           lwd = NULL,
                           col = NULL,
                           fill = NULL,
                           #
                           studlab = FALSE, cex.studlab = 0.8,
                           #
                           ...,
                           pred = regline) {
  
  #
  #
  # (1) Check for metareg object
  #
  #
  
  chkclass(x, "metareg")
  
  #
  #
  # (2) Check other arguments
  #
  #
  
  chklogical(regline)
  chklogical(ci)
  chklogical(prediction)
  #
  level <- replaceNULL(level, gs("level.ma"))
  chknumeric_strict(level, length = 1, name = "level")
  chklevel(level, length = 1)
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
  chknumeric_strict(min.cex, min = 0, zero = TRUE, length = 1, name = "min.cex")
  chknumeric_strict(max.cex, min = 0, zero = TRUE, length = 1, name = "max.cex")
  #
  if (min.cex > max.cex)
    stop("Argument 'min.cex' must not exceed 'max.cex'.", call. = FALSE)
  chknumeric_strict(cex.studlab, min = 0, length = 1, name = "cex.studlab")
  #
  chkcolor(bg)
  #
  # Arguments in '...'
  #
  args <- list(...)
  #
  if (anyDuplicated(names(args)))
    stop("Additional arguments must not be duplicated.", call. = FALSE)
  #
  ignored <- c("pos.studlab", "offset", "axes", "box")
  #
  args <- drop_from_list(args, ignored, deprecated = TRUE)
  args <- drop_from_list(args, "transf", replace = list(transf = "atransf"))
  #
  # lty
  #
  lty <- as_named_list(lty)
  lty.list <- merge_legacy(lty, args, lty_defaults(class = "metareg"),
                           check_unknown = TRUE)
  #
  lty <- lty.list$res
  args <- lty.list$args
  #
  lty.names <- c("blank", "solid", "dashed", "dotted", "dotdash",
                 "longdash", "twodash")
  #
  for (i in names(lty)) {
    value <- lty[[i]]
    #
    if (is.numeric(value) && !is.complex(value) && length(value) == 1L &&
        is.finite(value) && value >= 0) {
      value <- trunc(value)
      #
      if (value > 0) {
        value <- value %% 6
        #
        if (value == 0)
          value <- 6
      }
      #
      # Use names so regplot() legends do not coerce numeric codes to strings
      #
      lty[[i]] <- lty.names[value + 1]
    }
    else if (!(is.character(value) && length(value) == 1L && !is.na(value) &&
               (value %in% lty.names ||
                grepl("^([1-9A-Fa-f]{2}){1,4}$", value))))
      stop("Argument 'lty.", i, "' must be a non-negative finite number, ",
           "a line-type name, or a valid dash pattern.", call. = FALSE)
  }
  #
  # Line width(s)
  #
  lwd <- as_named_list(lwd)
  lwd.list <- merge_legacy(lwd, args, lwd_defaults(class = "metareg"),
                           check_unknown = TRUE)
  #
  lwd <- lwd.list$res
  args <- lwd.list$args
  #
  chknumeric_list(lwd, strict = TRUE)
  #
  # Define colours
  #
  col <- as_named_list(col)
  col.list <- merge_legacy(col, args, col_defaults(class = "metareg"),
                           NA_as_char = TRUE, check_unknown = TRUE)
  #
  col <- col.list$res
  args <- col.list$args
  #
  chkcolor_list(col, length = list(line = 1, ref = 1, ci = 1, predict = 1),
                NULL.ok = "ref")
  #
  # Fill colours
  #
  fill.list <- merge_legacy(fill, args, fill_defaults(class = "metareg"),
                            NA_as_char = TRUE, check_unknown = TRUE)
  #
  fill <- fill.list$res
  args <- fill.list$args
  #
  chkcolor_list(fill, length = list(ci = 1, predict = 1))
  
  #
  #
  # (3) Extract covariate, study labels, and bubble sizes
  #
  #
  
  covar.names <- colnames(x$X)
  #
  if (isTRUE(x$int.incl))
    covar.names <- covar.names[-1]
  #
  if (length(covar.names) == 0) {
    warning("No covariate in meta-regression.", call. = FALSE)
    return(invisible(NULL))
  }
  #
  if (is.null(covariate))
    covariate <- covar.names[1]
  #
  if (!is.character(covariate) || length(covariate) != 1L ||
      is.na(covariate) || !covariate %in% covar.names)
    stop("Argument 'covariate' must name a model-matrix column: ",
         paste(shQuote(covar.names), collapse = ", "), ".", call. = FALSE)
  #
  ma <- x$.meta$x
  selected <- x$.meta$selected
  if (is.null(selected) && !is.null(ma$exclude))
    selected <- !ma$exclude
  #
  sm.axis <- ma$sm
  #
  if (sm.axis == "PFT")
    sm.axis <- "PAS"
  else if (sm.axis == "IRFT")
    sm.axis <- "IRS"
  #
  rows <- seq_len(x$k.all)
  #
  if (!is.null(x$subset))
    rows <- rows[x$subset]
  #
  if (length(rows) != length(x$not.na))
    stop("Stored data and study-inclusion information have different lengths.",
         call. = FALSE)
  #
  rows <- rows[x$not.na]
  #
  # Define study labels
  #
  label <- TRUE
  #
  if (is.logical(studlab)) {
    chklogical(studlab)
    label <- studlab
    labels <- x$data[[".studlab"]]
    if (is.null(labels)) {
      labels <- ma$studlab
      if (!is.null(selected))
        labels <- labels[selected]
    }
  }
  else
    labels <- studlab
  #
  if (!is.null(labels))
    labels <- align_studies(as.character(labels), "studlab", scalar = FALSE,
                            ma = ma, k = x$k.all, rows = rows,
                            selected = selected)
  else
    label <- FALSE
  #
  sizes <- NULL
  #
  if (!missing(cex)) {
    if (is.character(cex)) {
      cex <- setchar(cex, c("common", "fixed", "random"), length = 1)
      if (cex != "random")
        sizes <- "seinv"
    }
    else {
      chkvector(cex)
      chknumeric(cex, min = 0)
      sizes <- align_studies(cex, "cex", ma = ma, k = x$k.all, rows = rows,
                             selected = selected)
    }
  }
  
  #
  #
  # (4) Settings for back-transformation, reference line, and x- and y-labels
  #
  #
  
  # Back-transformation
  #
  axis_transf <- FALSE
  label.backtransf <- FALSE
  scale <- 1
  exponential.axis <- FALSE
  automatic.backtransf <- backtransf && !("atransf" %in% names(args))
  #
  fbt <- ma$func.backtransf
  if (is.atomic(fbt) && length(fbt) == 1L &&
      (is.na(fbt) || identical(fbt, "")))
    fbt <- NULL
  #
  if (automatic.backtransf && ma$sm %in% c("ASD", "IRSD") && is.null(fbt)) {
    if (!missing(backtransf))
      warning("Argument 'backtransf = TRUE' is ignored for '", ma$sm,
              "'; no unique back-transformation is available.", call. = FALSE)
    automatic.backtransf <- FALSE
  }
  #
  exponential <- identical(fbt, "exp") || identical(fbt, exp) ||
    (is.null(fbt) && (is_relative_effect(ma$sm) || is_log_effect(ma$sm)))
  #
  if ("atransf" %in% names(args)) {
    axis_transf <- args$atransf
    label.backtransf <- identical(axis_transf, exp)
    exponential.axis <- label.backtransf
  }
  else if (automatic.backtransf) {
    if (is_prop(ma$sm) || ma$sm == "RD")
      scale <- pscale
    else if (is_rate(ma$sm) || ma$sm == "IRD")
      scale <- irscale
    #
    # R function used in regplot() for the transformation of tick marks
    #
    axis_transf <- function(x)
      scale * backtransf(x, sm.axis,
                         func = ma$func.backtransf, args = ma$args.backtransf)
    #
    label.backtransf <- TRUE
    exponential.axis <- exponential
  }
  #
  # Reference line
  #
  missing.ref <- missing(ref)
  #
  if (missing.ref)
    ref <- replaceNULL(ma$null.effect, if (is_single(ma$sm)) NA else 0)
  #
  chknumeric(ref, length = 1)
  #
  if (!missing.ref && exponential.axis)
    ref <- log(ref)
  else if (!missing.ref && automatic.backtransf && ma$sm == "VE")
    ref <- transf(ref, sm.axis, func = ma$func.transf, args = ma$args.transf)
  else if ((missing.ref &&
            inherits(ma, c("metacor", "metamean", "metaprop", "metarate"))) ||
           (!missing.ref && is_single(ma$sm))) {
    sm.ref <- ma$sm
    #
    if (inherits(ma, "trimfill") || automatic.backtransf) {
      if (sm.ref == "PFT")
        sm.ref <- "PAS"
      else if (sm.ref == "IRFT")
        sm.ref <- "IRS"
    }
    #
    ref <- transf(ref, sm.ref, n = ma$n.harmonic.mean,
                  time = ma$t.harmonic.mean,
                  func = ma$func.transf, args = ma$args.transf)
  }
  #
  # Labels for x- and y-axis
  #
  if (missing(xlab)) {
    covar.label <- covariate
    if (startsWith(covariate, ".subgroup") && !is.null(ma$subgroup.name))
      covar.label <- sub(".subgroup", ma$subgroup.name, covariate, fixed = TRUE)
    #
    xlab <- paste("Covariate", covar.label)
  }
  #
  if (missing(ylab))
    ylab <- xlab_meta(
      ma$sm, label.backtransf,
      pscale = if (is_prop(ma$sm) || ma$sm == "RD") scale else 1,
      irscale = if (is_rate(ma$sm) || ma$sm == "IRD") scale else 1,
      irunit = irunit,
      func.transf = ma$func.transf,
      func.backtransf = ma$func.backtransf)
  
  #
  #
  # (5) Create the bubble plot by calling regplot()
  #
  #
  
  args.regplot <-
    list(x = x,
         mod = covariate, pred = pred, ci = ci, pi = prediction,
         #
         level = 100 * level,
         #
         psize = sizes, plim = c(min.cex, max.cex),
         #
         pch = align_studies(pch, "pch", ma = ma, k = x$k.all, rows = rows,
                             selected = selected),
         col = align_studies(col$col, "col", ma = ma, k = x$k.all, rows = rows,
                             selected = selected),
         bg = align_studies(bg, "bg", ma = ma, k = x$k.all, rows = rows,
                            selected = selected),
         #
         slab = labels, label = label, labsize = cex.studlab,
         #
         lcol = unname(unlist(col[c("line", "ci", "predict", "ref")])),
         lty = unname(unlist(lty[c("lty", "ci", "predict", "ref")])),
         lwd = unname(unlist(lwd[c("lwd", "ci", "predict", "ref")])),
         #
         shade =
           as.character(unlist(fill[c("ci", "predict")], use.names = FALSE)),
         #
         atransf = axis_transf,
         #
         refline = ref, xlab = xlab, ylab = ylab)
  #
  if (is.null(labels))
    args.regplot$slab <- NULL
  #
  if (is.null(sizes))
    args.regplot$psize <- NULL
  #
  if (!missing(xlim)) {
    args.regplot$xlim <- xlim
    if (!any(c("predlim", "xvals") %in% names(args)))
      args.regplot$predlim <- xlim
  }
  #
  if (exponential.axis || automatic.backtransf) {
    if (!missing(ylim))
      ylim <- axis_forward(
        ylim, "ylim", exponential.axis, scale, sm.axis,
        ma, automatic.backtransf)
    #
    if (!is.null(args[["at"]]))
      args[["at"]] <- axis_forward(
        args[["at"]], "at", exponential.axis, scale, sm.axis,
        ma, automatic.backtransf)
  }
  #
  if (!missing(ylim))
    args.regplot$ylim <- ylim
  #
  args.regplot <- modifyList(args.regplot, args, keep.null = TRUE)
  #
  if (automatic.backtransf && is.null(fbt) &&
      is.null(args[["at"]]) && is.null(args[["at.lab"]])) {
    limits <- switch(sm.axis,
                     IRS = c(0, Inf), IR = c(0, Inf),
                     PRAW = c(0, 1), PAS = c(0, pi / 2),
                     PLN = c(-Inf, 0))
    if (!is.null(limits))
      return(regplot_bounded_axis(args.regplot, limits, args))
  }
  #
  do.call(regplot, args.regplot)
}

#' @rdname bubble.metareg
#' @export bubble

bubble <- function(x, ...)
  UseMethod("bubble")
