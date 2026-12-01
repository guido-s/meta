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
#' @param ylim The y-axis limits, on the original scale when exponential
#'   tick-label transformation is active, and on the transformed scale
#'   otherwise.
#' @param xlab A label for the x-axis.
#' @param ylab A label for the y-axis.
#' @param ref A numeric reference value, using the same scale convention as
#'   \code{\link{forest.meta}}; see Details. No reference line is plotted if
#'   \code{ref = NA}.
#' @param backtransf A logical indicating whether y-axis tick labels should
#'   be back-transformed; plotting coordinates are unchanged. Exponential
#'   back-transformations are supported, e.g., odds ratios rather than log
#'   odds ratios are shown if \code{TRUE}. Explicitly supplying \code{TRUE}
#'   for an unsupported back-transformation produces a warning.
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
#'   regression line; see \code{\link{meta-formatting}}.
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
#' \code{backtransf = TRUE}, \code{atransf = exp} is used for appropriate
#' summary measures in the internal call to \code{\link[metafor]{regplot}}.
#'
#' When exponential tick-label transformation is active, supply \code{ylim},
#' tick positions in \code{at}, and \code{ref} on the original scale, as in
#' \code{\link{forest.meta}}. For example, use \code{at = c(0.5, 1, 2, 4)}
#' for ratio labels and \code{ref = 1} for the null effect. Limits and tick
#' positions must be positive and finite; values are transformed internally
#' using \code{log}.
#'
#' Other tick-label transformations can be supplied through \code{atransf},
#' for example, \code{atransf = function(z) 1000 * backtransf(z, sm = "PAS")}
#' for arcsine-transformed proportions expressed as events per 1000
#' observations. An appropriate \code{ylab} should also be supplied.
#' For such custom transformations, provide \code{ylim} and \code{at}
#' on the transformed scale, since their inverse cannot generally be inferred.
#'
#' Plotting coordinates remain on the transformed scale. For single-outcome
#' summary measures, explicit \code{ref} values are supplied on the original
#' scale even when tick labels are not back-transformed, as in
#' \code{\link{forest.meta}}. Otherwise, when exponential tick-label
#' transformation is not active, \code{ref} is on the transformed scale.
#' Stored null effects are converted automatically when necessary.
#' Argument \code{transf} is ignored with a warning to use \code{atransf}.
#'
#' Deprecated arguments \code{pos.studlab}, \code{offset}, \code{axes},
#' \code{box}, \code{pscale}, and \code{irscale} are ignored with a warning.
#' For custom tick-label scaling, replace \code{pscale} or \code{irscale}
#' with an appropriate \code{atransf} function and specify \code{ylab}
#' accordingly, as illustrated above.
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
                           cex, min.cex = 0.5, max.cex = 5,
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
  args <- drop_from_dots(args, ignored, deprecated = TRUE)
  #
  args <- drop_from_dots(
    args, c("pscale", "irscale"), deprecated = TRUE,
    text.deprecated = "Use argument 'atransf' to scale y-axis tick labels.")
  #
  args <- drop_from_dots(args, "transf", replace = list(transf = "atransf"))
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
  chknumeric_list(lty, strict = TRUE)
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
  chkcolor_list(col, length = list(line = 1, ref = 1, ci = 1, predict = 1))
  #
  # fill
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
  # Normalize vectors to regplot()'s pre-subset row basis; regplot() filters once.
  #
  align_studies <- function(value, name, scalar = TRUE) {
    if (is.null(value) || (scalar && length(value) == 1L) ||
        length(value) == x$k.all)
      return(value)
    #
    if (is.data.frame(ma$data) && length(value) == nrow(ma$data) &&
        !is.null(ma$subset))
      value <- value[ma$subset]
    #
    if (length(value) == length(ma$TE)) {
      if (!is.null(ma$exclude))
        value <- value[!ma$exclude]
      #
      if (length(value) == x$k.all)
        return(value)
    }
    #
    if (length(value) == length(rows)) {
      result <- value[rep(NA_integer_, x$k.all)]
      result[rows] <- value
      #
      return(result)
    }
    stop("Length of argument '", name, "' must match the stored data, ",
         "the original meta-analysis studies, or the fitted studies.",
         call. = FALSE)
  }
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
      if (!is.null(ma$exclude))
        labels <- labels[!ma$exclude]
    }
  }
  else
    labels <- studlab
  #
  if (!is.null(labels))
    labels <- align_studies(as.character(labels), "studlab", scalar = FALSE)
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
      sizes <- align_studies(cex, "cex")
    }
  }
  
  #
  #
  # (4) Settings for backtransformation, reference line, and x- and y-labels
  #
  #
  
  # Backtransformation
  #
  axis.transf <- FALSE
  label.backtransf <- FALSE
  fbt <- ma$func.backtransf
  #
  exponential <- identical(fbt, "exp") || identical(fbt, exp) ||
    (is.null(fbt) && (is_relative_effect(ma$sm) || is_log_effect(ma$sm)))
  #
  identity <- identical(fbt, "I") || identical(fbt, I) ||
    (is.null(fbt) && (ma$sm == "" || is_untransformed(ma$sm)))
  #
  if ("atransf" %in% names(args)) {
    axis.transf <- args$atransf
    label.backtransf <- identical(axis.transf, exp)
  }
  else if (backtransf) {
    if (exponential || identity) {
      if (exponential)
        axis.transf <- exp
      label.backtransf <- TRUE
    }
    else if (!missing(backtransf))
      warning("Argument 'backtransf = TRUE' is ignored for ",
              "this transformation; ",
              "y-axis labels remain on the analysis scale.",
              call. = FALSE)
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
  if (!missing.ref && identical(axis.transf, exp))
    ref <- log(ref)
  else if ((missing.ref &&
            inherits(ma, c("metacor", "metamean", "metaprop", "metarate"))) ||
           (!missing.ref && is_single(ma$sm))) {
    sm.ref <- ma$sm
    if (inherits(ma, "trimfill")) {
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
  if (missing(ylab))
    ylab <- xlab_meta(ma$sm, label.backtransf,
                      irunit = ma$irunit, func.transf = ma$func.transf,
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
         pch = align_studies(pch, "pch"),
         col = align_studies(col$col, "col"),
         bg = align_studies(bg, "bg"),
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
         atransf = axis.transf,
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
  if (!missing(ylim)) {
    if (identical(axis.transf, exp)) {
      chkvector(ylim)
      chknumeric_strict(ylim, length = 2, name = "ylim")
      #
      if (any(!is.finite(ylim) | ylim <= 0))
        stop("Argument 'ylim' must contain two positive finite values ",
             "when using exponential tick-label transformation.",
             call. = FALSE)
      #
      ylim <- log(ylim)
    }
    #
    args.regplot$ylim <- ylim
  }
  #
  if (identical(axis.transf, exp) && !is.null(args[["at"]])) {
    at <- args[["at"]]
    #
    if (!is.numeric(at) || is.complex(at) || !is.null(dim(at)) ||
        any(!is.finite(at) | at <= 0))
      stop("Argument 'at' must contain positive finite numeric values ",
           "when using exponential tick-label transformation.", call. = FALSE)
    #
    args[["at"]] <- log(at)
  }
  #
  do.call(regplot, modifyList(args.regplot, args, keep.null = TRUE))
}

#' @rdname bubble.metareg
#' @export bubble

bubble <- function(x, ...)
  UseMethod("bubble")
