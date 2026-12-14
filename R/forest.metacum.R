#' Forest plot to display the result of a cumulative meta-analysis
#' 
#' @description
#' Draws a forest plot showing the results as studies are cumulatively added,
#' using the grid graphics system.
#' 
#' @aliases forest.metacum
#' 
#' @param x An object of class \code{\link{metacum}}.
#' @param layout A character string specifying the layout of the
#'   forest plot (see \code{\link{forest.meta}}).
#' @param prediction A logical indicating whether prediction
#'   intervals should be printed.
#' @param overall A logical indicating whether overall results should be
#'   shown.
#' @param leftcols A character vector specifying columns to be printed on the
#'   left side of the forest plot or a logical value; see
#'   \code{\link{forest.meta}}.
#' @param rightcols A character vector specifying columns to be printed on the
#'   right side of the forest plot or a logical value; see
#'   \code{\link{forest.meta}}.
#' @param leftlabs A character vector specifying labels for columns on the left
#'   side of the forest plot (see Details).
#' @param rightlabs A character vector specifying labels for columns on the
#'   right side of the forest plot (see Details).
#' @param lab.NA A character string to label missing values.
#' @param col A named list specifying colours.
#'   A colour can also be supplied directly to set \code{col$col}.
#'   See Details for defaults specific to this function and
#'   \code{\link{meta-formatting}} for information on the elements.
#' @param print A named list controlling displayed information.
#'   See Details for defaults specific to this function and
#'   \code{\link{meta-formatting}} for information on the elements.
#' @param type A character string or vector specifying how to
#'   plot treatment effects and confidence intervals for cumulative
#'   meta-analysis results.
#' @param digits A named list specifying digits used for displayed results; a
#'   scalar value is also accepted.
#'   See Details for defaults specific to this function and
#'   \code{\link{meta-formatting}} for information on the elements.
#' @param backtransf A logical indicating whether results should be
#'   back transformed in forest plots. If \code{backtransf = TRUE},
#'   results for \code{sm = "OR"} are presented as odds ratios rather
#'   than log odds ratios, for example.
#' @param big.mark A character used as thousands separator.
#' @param main A title for the forest plot.
#' @param filename File name to store forest plot.
#' @param path Path of the directory to save plot to: `path` and `filename` are
#'   combined to create the fully qualified file name. Defaults to the working
#'   directory.
#' @param device Device to use. Can either be a device function (e.g.,
#'   \code{\link[grDevices:png]{png()}}), or one of \code{"pdf"},
#'   \code{"cairo_pdf"}, \code{"eps"}, \code{"ps"}, \code{"cairo_ps"},
#'   \code{"tex"} (pictex), \code{"jpeg"}, \code{"tiff"}, \code{"png"},
#'   \code{"bmp"}, \code{"svg"}, \code{"emf"}, or \code{"wmf"}
#'   (both Windows only).
#'   By default, the device is guessed based on the `filename` extension.
#' @param device.args List with additional graphical parameters passed on
#'   to graphics function.
#' @param units Units of the `width` and `height` of the file containing the
#'   forest plot. One of \code{"in"} (for inches, default), \code{"cm"},
#'   \code{"mm"}, or \code{"px"} (for pixels), can be abbreviated.
#' @param height Height of the graphics file.
#' @param width Width of the graphics file.
#' @param dpi Plot resolution.
#' @param dev.off A logical to specify whether current graphics device
#'   should be shut down.
#' @param new A logical value indicating whether a new figure should
#'   be printed in an existing graphics window.
#' @param \dots Additional graphical arguments (passed on to
#'   \code{\link{forest.meta}}).
#' 
#' @details
#' Each row of the forest plot represents a meta-analysis based on the first
#' \code{k} studies in the cumulative sequence. Results are shown in the order
#' in which studies were added to the cumulative meta-analysis. The pooling
#' model is determined by argument \code{pooled} in \code{\link{metacum}}.
#' Prediction intervals and additional result columns can be selected when
#' drawing the forest plot.
#'
#' A forest plot, also called a confidence interval plot, is drawn in the
#' active graphics window using the grid graphics system. To save the plot,
#' specify a file name with argument \code{filename}; the graphics device is
#' selected from the file extension by default (see \code{\link{forest.meta}}
#' for examples).
#' 
#' The named list \code{print} determines the default result columns.
#' Argument \code{layout} determines their default placement, which can be
#' overridden with \code{leftcols} and \code{rightcols}.
#'
#' Arguments \code{leftcols} and \code{rightcols} can be used to specify
#' columns printed on the left or right side, respectively. Arguments
#' \code{leftlabs} and \code{rightlabs} can be used to provide headings for
#' these columns. Use \code{NA} for a column heading to retain its default
#' label.
#'
#' \subsection{Formatting defaults}{
#' Unless listed below, defaults for supported formatting elements are
#' described in \code{\link{meta-formatting}}.
#'
#' \tabular{ll}{
#' \bold{Element} \tab \bold{Default} \cr
#' \code{print$I2}, \code{print$tau2}, \code{print$tau} \tab \code{TRUE} \cr
#' \code{print$stat}, \code{print$Q}, \code{print$pval.Q} \tab \code{FALSE} \cr
#' \code{print$I2.ci}, \code{print$tau2.ci}, \code{print$tau.ci} \tab \code{FALSE}
#' }
#' The named list \code{col} controls colours using the following elements:
#' \itemize{
#' \item \code{col}: colour of confidence interval lines;
#' \item \code{bg}: fill colour of result symbols;
#' \item \code{border}: border colour of result symbols;
#' \item \code{bg.predict}: fill colour of prediction intervals;
#' \item \code{border.predict}: border colour of prediction intervals.
#' }
#' Each element defaults to \code{NULL}, with colours determined automatically
#' from the layout and plotting symbol.
#'
#' Argument \code{type} defaults to \code{"square"}. Available values are
#' \code{"square"}, \code{"diamond"}, \code{"circle"}, and
#' \code{"squarediamond"}.
#' }
#' 
#' @return
#' Invisibly returns a list with information about the forest plot,
#' including the selected columns (\code{leftcols}, \code{rightcols}),
#' their headings (\code{leftlabs}, \code{rightlabs}), formatted results,
#' and graphical settings (see \code{\link{forest.meta}}).
#' Element \code{data} contains the dataset used to create the forest plot.
#'
#' @author Guido Schwarzer \email{guido.schwarzer@@uniklinik-freiburg.de}
#'
#' @seealso \code{\link{forest.meta}}, \code{\link{metacum}},
#'   \code{\link{settings.meta}}
#' 
#' @keywords hplot
#' 
#' @examples
#' data(Fleiss1993bin)
#' ma <- metabin(d.asp, n.asp, d.plac, n.plac,
#'   data = Fleiss1993bin, studlab = study, sm = "RR", method = "I")
#' ma
#' metacum(ma)
#' metacum(ma, pooled = "random")
#' 
#' forest(metacum(ma))
#' forest(metacum(ma, pooled = "random"))
#' forest(metacum(ma, pooled = "random", prediction = TRUE))
#'
#' @method forest metacum
#' @export

forest.metacum <- function(x,
                           #
                           layout = gs("layout"),
                           #
                           prediction = x$prediction,
                           overall = x$overall,
                           #
                           leftcols = NULL, rightcols = NULL,
                           leftlabs = NULL, rightlabs = NULL,
                           #
                           lab.NA = gs("lab.NA"),
                           #
                           col = NULL,
                           print = NULL,
                           type = "square",
                           digits = NULL,
                           #
                           backtransf = x$backtransf,
                           big.mark = gs("big.mark"),
                           #
                           main = "Cumulative Meta-Analysis",
                           #
                           # Output
                           #
                           filename = NULL,
                           path = NULL,
                           device = NULL, device.args = NULL,
                           units = "in",
                           height = NULL, width = NULL,
                           dpi = 300,
                           dev.off = NULL,
                           new = TRUE,
                           #
                           ...) {
  
  #
  #
  # (1) Check and set arguments
  #
  #
  
  chkclass(x, c("metacum", "metainf"))
  x <- updateversion(x)
  #
  layout <- setchar(layout, c(gs("layout4forest"), "subgroup"), length = 1)
  #
  common <- x$pooled == "common"
  random <- x$pooled == "random"
  #
  k.all <- length(x$TE)
  #
  # Get rid of warning 'no visible binding for global variable'
  #
  .order <- NULL
  #
  # Recover original data in sequential-result order
  #
  data <- x$x$data
  #
  if (!is.null(data) && isCol(data, ".order"))
    data <- data |> filter(!is.na(.order)) |> arrange(.order)
  else
    data <- NULL
  #
  # Drop internally used arguments from '...'
  #
  drop_args <- c(
    "col.study", "col.square", "col.square.lines", "type.study",
    "weight.study", "common", "random", "overall.hetstat",
    "test.overall", "test.overall.common", "test.overall.random",
    "data.pooled")
  #
  replace_args <- list(col.study = "col", col.square = "col.bg",
                       col.square.lines = "col.border")
  #
  args <- drop_from_list(list(...), drop_args, replace_args)
  #
  args <- drop_from_list(
    args,
    c("test.subgroup", "test.subgroup.common", "test.subgroup.random",
      "test.effect.subgroup", "test.effect.subgroup.common",
      "test.effect.subgroup.random"),
    text.ignored = "as it is not applicable")
  #
  if (!missing(prediction))
    prediction <- catch(enquo(prediction), x)
  #
  chklogical(prediction, length = c(1, k.all))
  #
  if (length(prediction) == 1)
    prediction <- rep(prediction, k.all)
  #
  prediction <- prediction & !common
  #
  chklogical(overall)
  #
  type <- setchar(type, c("square", "diamond", "circle", "squarediamond"))
  #
  # Print information on statistical tests
  #
  test <- args[["test"]]
  #
  if (!is.null(test)) {
    test <- drop_from_list(
      test,
      c("overall", "overall.common", "overall.random"),
      listname = "test")
    #
    test <- drop_from_list(
      test,
      names(test),
      listname = "test",
      text.ignored = "as it is not applicable")
  }
  #
  args[["test"]] <- NULL
  #
  # Define colours
  #
  col <- as_named_list(col)
  col.list <- merge_legacy(col, args, col_defaults(x, "metacum"),
                           check_unknown = TRUE)
  #
  col <- col.list$res
  args <- col.list$args
  #
  cols <- col.list$res
  #
  col <- cols$col
  col.bg <- cols$bg
  col.border <- cols$border
  col.bg.predict <- cols$bg.predict
  col.border.predict <- cols$border.predict
  #
  # Colour schemes for layouts:
  # - colors[1] - vertical line for common effect or random effects model
  # - colors[2] - diamond for meta-analysis results
  # - colors[3] - outer lines of diamonds
  # - colors[4] - square  colour
  # - colors[5] - outer lines of squares
  # - colors[6] - line color (axes, reference line, header lines)
  # - colors[7] - prediction interval
  # - colors[8] - outer lines of prediction intervals
  # - colors[9] - subgroups
  # - colors[10] - color within squares or circles
  # - colors[11] - color of circles and outer lines of circles
  #
  colors <- layout_colors(layout)
  #
  col <- replaceNULL(col, colors[1])
  #
  if (is.null(col.bg))
    col.bg <- ifelse(type == "diamond", colors[2],
                     ifelse(type == "circle", colors[11], colors[4]))
  #
  if (is.null(col.border))
    col.border <- ifelse(type == "diamond", colors[3],
                         ifelse(type == "circle", colors[11], colors[5]))
  #
  if (is.null(col.bg.predict))
    col.bg.predict <- colors[7]
  #
  if (is.null(col.border.predict))
    col.border.predict = colors[8]
  #
  # Print information
  #
  print.list <- merge_legacy(print, args, print_defaults(x, "metacum"),
                             check_unknown = TRUE)
  #
  print <- print.list$res
  args <- print.list$args
  #
  print.pval <- print$pval
  print.stat <- print$stat
  print.I2 <- print$I2
  print.I2.ci <- print$I2.ci
  print.tau2 <- print$tau2
  print.tau2.ci <- print$tau2.ci
  print.tau <- print$tau
  print.tau.ci <- print$tau.ci
  print.Q <- print$Q
  print.pval.Q <- print$pval.Q
  print.prob <- print$prob
  #
  chklogical(print.pval)
  chklogical(print.stat)
  chklogical(print.I2)
  chklogical(print.I2.ci)
  chklogical(print.tau2)
  chklogical(print.tau2.ci)
  chklogical(print.tau)
  chklogical(print.tau.ci)
  chklogical(print.Q)
  chklogical(print.pval.Q)
  chklogical(print.prob)
  #
  print.tau2.ci <- print.tau2.ci && print.tau2
  print.tau.ci <- print.tau.ci && print.tau
  print.I2.ci <- print.I2.ci && print.I2
  #
  print.prob.below.null <- print.prob &&
    !is.null(x$prop.cid.below.null) && !(all(is.na(x$prop.cid.below.null)))
  print.prob.above.null <- print.prob &&
    !is.null(x$prop.cid.above.null) && !(all(is.na(x$prop.cid.above.null)))
  #
  chklogical(backtransf)
  #
  # Digits
  #
  digits <- as_named_list(digits)
  digits.list <- merge_legacy(digits, args, digits_defaults("metacum"),
                              check_unknown = TRUE)
  #
  digitss <- digits.list$res
  args <- digits.list$args
  #
  digits <- digitss$digits
  digits.pval <- digitss$pval
  digits.stat <- digitss$stat
  digits.Q <- digitss$Q
  digits.pval.Q <- digitss$pval.Q
  digits.tau2 <- digitss$tau2
  digits.tau <- digitss$tau
  digits.I2 <- digitss$I2
  digits.cid <- digitss$cid
  digits.percent <- digitss$percent
  #
  chknumeric(digits, min = 0, length = 1)
  chknumeric(digits.pval, min = 0, length = 1)
  chknumeric(digits.stat, min = 0, length = 1)
  chknumeric(digits.Q, min = 0, length = 1)
  chknumeric(digits.pval.Q, min = 0, length = 1)
  chknumeric(digits.tau2, min = 0, length = 1)
  chknumeric(digits.tau, min = 0, length = 1)
  chknumeric(digits.I2, min = 0, length = 1)
  chknumeric(digits.cid, min = 0, length = 1)
  chknumeric(digits.percent, min = 0, length = 1)
  #
  print.pval <- print.pval && ! all(is.na(x$pval))
  print.stat <- print.stat && !all(is.na(x$statistic))
  
  
  #
  #
  # (2) Columns and labels shown in forest plot
  #
  #
  
  # Columns and labels on the left side
  #
  if (is.null(leftcols)) {
    leftcols <- "studlab"
    #
    if (layout != "meta8") {
      if (print.tau2)
        leftcols <- c(leftcols, "tau2")
      #
      if (print.tau2.ci)
        leftcols <- c(leftcols, "tau2.ci")
      #
      if (print.tau)
        leftcols <- c(leftcols, "tau")
      #
      if (print.tau.ci)
        leftcols <- c(leftcols, "tau.ci")
      #
      if (print.I2)
        leftcols <- c(leftcols, "I2")
      #
      if (print.I2.ci)
        leftcols <- c(leftcols, "I2.ci")
      #
      if (print.Q)
        leftcols <- c(leftcols, "Q")
      #
      if (print.pval.Q)
        leftcols <- c(leftcols, "pval.Q")
      #
      if (print.prob.below.null)
        leftcols <- c(leftcols, "prop.cid.below.null")
      #
      if (print.prob.above.null)
        leftcols <- c(leftcols, "prop.cid.above.null")
      #
      if (layout == "RevMan5" || layout == "JAMA")
        leftcols <- c(leftcols, "effect.ci")
      else if (layout != "BMJ")
        leftcols <- c(leftcols, "effect", "ci")
      #
      if (print.stat && !(layout == "BMJ" || layout == "meta8"))
        leftcols <- c(leftcols, "statistic")
      #
      if (print.pval && !(layout == "BMJ" || layout == "meta8"))
        leftcols <- c(leftcols, "pval")
    }
  }
  #
  # Argument leftlabs
  #
  if (is.null(leftlabs))
    leftlabs <- rep_len(NA, length(leftcols))
  else {
    if (length(leftlabs) != length(leftcols))
      stop("Argument 'leftlabs' must provide ", length(leftcols),
           " labels (leftcols: ",
           paste(leftcols, collapse = ", "), ")",
           call. = FALSE)
  }
  #
  if (print.tau2.ci && "tau2.ci" %in% leftcols &&
      is.na(leftlabs[leftcols == "tau2.ci"]))
    leftlabs[leftcols == "tau2.ci"] <- percent_label(x$level.hetstat)
  #
  if (print.tau.ci && "tau.ci" %in% leftcols &&
      is.na(leftlabs[leftcols == "tau.ci"]))
    leftlabs[leftcols == "tau.ci"] <- percent_label(x$level.hetstat)
  #
  if (print.I2.ci && "I2.ci" %in% leftcols &&
      is.na(leftlabs[leftcols == "I2.ci"]))
    leftlabs[leftcols == "I2.ci"] <- percent_label(x$level.hetstat)
  
  # Columns and labels on the right side
  #
  if (is.null(rightcols)) {
    if (layout == "BMJ") {
      rightcols <- c("effect.ci")
      #
      if (print.stat)
        rightcols <- c(rightcols, "statistic")
      #
      if (print.pval)
        rightcols <- c(rightcols, "pval")
    }
    else if (layout == "meta8") {
      rightcols <- c("effect", "ci")
      #
      if (print.stat)
        rightcols <- c(rightcols, "statistic")
      #
      if (print.pval)
        rightcols <- c(rightcols, "pval")
      #
      if (print.tau2)
        rightcols <- c(rightcols, "tau2")
      #
      if (print.tau2.ci)
        rightcols <- c(rightcols, "tau2.ci")
      #
      if (print.tau)
        rightcols <- c(rightcols, "tau")
      #
      if (print.tau.ci)
        rightcols <- c(rightcols, "tau.ci")
      #
      if (print.I2)
        rightcols <- c(rightcols, "I2")
      #
      if (print.I2.ci)
        rightcols <- c(rightcols, "I2.ci")
      #
      if (print.prob.below.null)
        rightcols <- c(rightcols, "prop.cid.below.null")
      #
      if (print.prob.above.null)
        rightcols <- c(rightcols, "prop.cid.above.null")
    }
    else
      rightcols <- FALSE
  }
  #
  # Argument rightlabs
  #
  if (is.null(rightlabs))
    rightlabs <- rep_len(NA, length(rightcols))
  else {
    if (length(rightlabs) != length(rightcols))
      stop("Argument 'rightlabs' must provide ", length(rightcols),
           " labels (rightcols: ",
           paste(rightcols, collapse = ", "), ")",
           call. = FALSE)
  }
  #
  if (print.tau2.ci && "tau2.ci" %in% rightcols &&
      is.na(rightlabs[rightcols == "tau2.ci"]))
    rightlabs[rightcols == "tau2.ci"] <- percent_label(x$level.hetstat)
  #
  if (print.tau.ci && "tau.ci" %in% 
      rightcols && is.na(rightlabs[rightcols == "tau.ci"]))
    rightlabs[rightcols == "tau.ci"] <- percent_label(x$level.hetstat)
  #
  if (print.I2.ci && "I2.ci" %in% rightcols &&
      is.na(rightlabs[rightcols == "I2.ci"]))
    rightlabs[rightcols == "I2.ci"] <- percent_label(x$level.hetstat)


  #
  #
  # (3) Round and format results
  #
  #
  
  pval <- c(x$pval, if (overall) x$pval.pooled)
  statistic <- c(x$statistic, if (overall) x$statistic.pooled)
  #
  Q <- c(replaceNULL(x[["Q"]], rep(NA_real_, k.all)),
         if (overall) replaceNULL(x[["Q.pooled"]])[1])
  df.Q <- c(replaceNULL(x[["df.Q"]], rep(NA_real_, k.all)),
            if (overall) replaceNULL(x[["df.Q.pooled"]])[1])
  pval.Q <- c(replaceNULL(x[["pval.Q"]], rep(NA_real_, k.all)),
              if (overall) replaceNULL(x[["pval.Q.pooled"]])[1])
  #
  tau2 <- c(x$tau2, if (overall) x$tau2.pooled)
  tau <- c(x$tau, if (overall) x$tau.pooled)
  I2 <- c(x$I2, if (overall) x$I2.pooled)
  #
  lower.tau2 <- c(x$lower.tau2, if (overall) x$lower.tau2.pooled)
  upper.tau2 <- c(x$upper.tau2, if (overall) x$upper.tau2.pooled)
  lower.tau <- c(x$lower.tau, if (overall) x$lower.tau.pooled)
  upper.tau <- c(x$upper.tau, if (overall) x$upper.tau.pooled)
  lower.I2 <- c(x$lower.I2, if (overall) x$lower.I2.pooled)
  upper.I2 <- c(x$upper.I2, if (overall) x$upper.I2.pooled)
  #
  prop.cid.below.null <-
    c(x$prop.cid.below.null, if (overall) x$prop.cid.below.null.pooled)
  prop.cid.above.null <-
    c(x$prop.cid.above.null, if (overall) x$prop.cid.above.null.pooled)
  #
  # Format confidence intervals and probabilities
  #
  if (print.tau2.ci) {
    tau2.ci <-
      formatCI(lower.tau2, upper.tau2,
               digits = digits.tau2, lab.NA = lab.NA, na.lab = TRUE)
  }
  #
  if (print.tau.ci) {
    tau.ci <-
      formatCI(lower.tau, upper.tau,
               digits = digits.tau, lab.NA = lab.NA, na.lab = TRUE)
  }
  #
  if (print.I2.ci) {
    I2.ci <-
      formatCI(lower.I2, upper.I2, scale = 100, suffix = "%",
               digits = digits.I2, lab.NA = lab.NA, na.lab = TRUE)
  }
  #
  if (print.prob.below.null) {
    prop.cid.below.null <-
      percent_label(prop.cid.below.null, "", digits.percent, formatPT,
                    lab.NA = lab.NA)
  }
  #
  if (print.prob.above.null) {
    prop.cid.above.null <-
      percent_label(prop.cid.above.null, "", digits.percent, formatPT,
                    lab.NA = lab.NA)
  }
  #
  if (overall) {
    pval.pooled <- pval[length(pval)]
    pval <- pval[-length(pval)]
    #
    statistic.pooled <- statistic[length(statistic)]
    statistic <- statistic[-length(statistic)]
    #
    Q.pooled <- Q[length(Q)]
    Q <- Q[-length(Q)]
    #
    df.Q.pooled <- df.Q[length(df.Q)]
    df.Q <- df.Q[-length(df.Q)]
    #
    pval.Q.pooled <- pval.Q[length(pval.Q)]
    pval.Q <- pval.Q[-length(pval.Q)]
    #
    tau2.pooled <- tau2[length(tau2)]
    tau2 <- tau2[-length(tau2)]
    #
    tau.pooled <- tau[length(tau)]
    tau <- tau[-length(tau)]
    #
    I2.pooled <- I2[length(I2)]
    I2 <- I2[-length(I2)]
    #
    if (print.tau2.ci) {
      tau2.ci.pooled <- tau2.ci[length(tau2.ci)]
      tau2.ci <- tau2.ci[-length(tau2.ci)]
    }
    #
    if (print.tau.ci) {
      tau.ci.pooled <- tau.ci[length(tau.ci)]
      tau.ci <- tau.ci[-length(tau.ci)]
    }
    #
    if (print.I2.ci) {
      I2.ci.pooled <- I2.ci[length(I2.ci)]
      I2.ci <- I2.ci[-length(I2.ci)]
    }
    #
    if (print.prob.below.null) {
      prop.cid.below.null.pooled <-
        prop.cid.below.null[length(prop.cid.below.null)]
      prop.cid.below.null <- prop.cid.below.null[-length(prop.cid.below.null)]
    }
    #
    if (print.prob.above.null) {
      prop.cid.above.null.pooled <-
        prop.cid.above.null[length(prop.cid.above.null)]
      prop.cid.above.null <- prop.cid.above.null[-length(prop.cid.above.null)]
    }
  }
  #
  x.tmp <- x
  x.tmp$prediction <- any(prediction)
  class(x.tmp) <-
    c(class(x.tmp), if (inherits(x, "metainf")) "metainf" else "metacum")
  #
  text.details <-
    catmeth(x.tmp,
            x$common, x$random, any(prediction), overall, TRUE,
            #
            backtransf = backtransf,
            #
            big.mark = big.mark, digits = digits,
            digits.tau = digits.tau,
            text.tau = gs("text.tau"), text.tau2 = gs("text.tau2"),
            #
            print.tau2 = print.tau2 | x$pooled == "random",
            print.tau2.ci = print.tau2.ci,
            print.tau = print.tau | x$pooled == "random",
            print.tau.ci = print.tau.ci,
            #
            print.I2 = print.I2, text.I2 = gs("text.I2"),
            #
            print.df = TRUE, prediction.subgroup = FALSE,
            #
            forest = TRUE)
  #
  if (print.prob.below.null || print.prob.above.null)
    svd <- x$small.values == "desirable"
  #
  if (print.prob.below.null) {
    text.details <-
      paste0(text.details,
             paste0("\n- Lower decision threshold (",
                    if (svd) "beneficial " else "harmful ",
                    "effects): ",
                    formatN(x$cid.below.null, digits = digits.cid,
                            big.mark = big.mark)))
  }
  #
  if (print.prob.above.null) {
    text.details <-
      paste0(text.details,
             paste0("\n- Upper decision threshold (",
                    if (svd) "harmful " else "beneficial ",
                    "effects): ",
                    formatN(x$cid.above.null, digits = digits.cid,
                            big.mark = big.mark)))
  }
  
  #
  # Print prediction intervals in separate rows
  #
  if (any(prediction)) {
    TE <- as.vector(
      matrix(c(x$TE, rep(NA, k.all)),
             ncol = k.all, byrow = TRUE))
    #
    seTE <- as.vector(
      matrix(c(x$seTE, rep(NA, k.all)),
             ncol = k.all, byrow = TRUE))
    #
    lower <- as.vector(
      matrix(c(x$lower, x$lower.predict),
               ncol = k.all, byrow = TRUE))
    #
    upper <- as.vector(
      matrix(c(x$upper,
               x$upper.predict),
               ncol = k.all, byrow = TRUE))
    #
    studlab <- as.vector(
      matrix(c(x$studlab,
               rep("", k.all)),
               ncol = k.all, byrow = TRUE))
    #
    sel.pred <- as.vector(
      matrix(c(rep(TRUE, k.all), prediction),
             ncol = k.all, byrow = TRUE))
    #
    if (!is.null(data)) {
      data <- data[rep(seq_len(k.all), each = 2L), , drop = FALSE]
      data[rep(c(FALSE, TRUE), k.all), ] <- NA
      data <- data[sel.pred, , drop = FALSE]
    }
    #
    m <- metagen(TE = !!TE[sel.pred], seTE = !!seTE[sel.pred],
                 lower = !!lower[sel.pred], upper = !!upper[sel.pred],
                 studlab = !!studlab[sel.pred],
                 #
                 data = data,
                 keepdata = TRUE,
                 #
                 approx.TE = "", approx.seTE = "",
                 #
                 common = common, random = !common,
                 prediction = any(prediction),
                 overall = overall,
                 #
                 sm = x$sm,
                 transf = TRUE,
                 backtransf = backtransf,
                 func.backtransf = x$func.backtransf,
                 args.backtransf = x$args.backtransf,
                 #
                 pscale = x$pscale, irscale = x$irscale, irunit = x$irunit,
                 #
                 level = x$level, level.ci = !!x$level,
                 level.ma = x$level.ma,
                 level.predict = x$level.predict,
                 level.hetstat = x$level.hetstat,
                 #
                 method.I2 = x$method.I2,
                 #
                 null.effect = x$null.effect,
                 #
                 label.left = x$label.left,
                 label.right = x$label.right,
                 #
                 method.tau = "DL")
    #
    if (x$sm == "PFT") {
      m$n.harmonic.mean <- as.vector(
        matrix(c(x$n.harmonic.mean, x$n.harmonic.mean),
               ncol = k.all, byrow = TRUE))[sel.pred]
      #
      if (overall)
        m$n.harmonic.mean.pooled <- x$n.harmonic.mean.pooled
    }
    else if (x$sm == "IRFT") {
      m$t.harmonic.mean <- as.vector(
        matrix(c(x$t.harmonic.mean, x$t.harmonic.mean),
               ncol = k.all, byrow = TRUE))[sel.pred]
      #
      if (overall)
        m$t.harmonic.mean.pooled <- x$t.harmonic.mean.pooled
    }
    #
    m$pval <- as.vector(
      matrix(c(pval, rep(NA, k.all)),
             ncol = k.all, byrow = TRUE))[sel.pred]
    #
    m$statistic <- as.vector(
      matrix(c(statistic, rep(NA, k.all)),
             ncol = k.all, byrow = TRUE))[sel.pred]
    #
    m$Q <- as.vector(
      matrix(c(Q, rep(NA, k.all)),
             ncol = k.all, byrow = TRUE))[sel.pred]
    #
    m$df.Q <- as.vector(
      matrix(c(df.Q, rep(NA, k.all)),
             ncol = k.all, byrow = TRUE))[sel.pred]
    #
    m$pval.Q <- as.vector(
      matrix(c(pval.Q, rep(NA, k.all)),
             ncol = k.all, byrow = TRUE))[sel.pred]
    #
    m$tau2 <- as.vector(matrix(c(tau2, rep(NA, k.all)),
                               ncol = k.all, byrow = TRUE))[sel.pred]
    if (print.tau2.ci)
      m$tau2.ci <- as.vector(matrix(c(tau2.ci, rep("", k.all)),
                                    ncol = k.all, byrow = TRUE))[sel.pred]
    #
    m$tau <- as.vector(matrix(c(tau, rep(NA, k.all)),
                              ncol = k.all, byrow = TRUE))[sel.pred]
    if (print.tau.ci)
      m$tau.ci <- as.vector(matrix(c(tau.ci, rep("", k.all)),
                                   ncol = k.all, byrow = TRUE))[sel.pred]
    #
    m$I2 <- as.vector(matrix(c(I2, rep(NA, k.all)),
                             ncol = k.all, byrow = TRUE))[sel.pred]
      
    if (print.I2.ci)
      m$I2.ci <- as.vector(matrix(c(I2.ci, rep("", k.all)),
                                  ncol = k.all, byrow = TRUE))[sel.pred]
    #
    if (print.prob.below.null)
      m$prop.cid.below.null <- as.vector(
        matrix(c(prop.cid.below.null, rep("", k.all)),
               ncol = k.all, byrow = TRUE))[sel.pred]
    #
    if (print.prob.above.null)
      m$prop.cid.above.null <- as.vector(
        matrix(c(prop.cid.above.null, rep("", k.all)),
               ncol = k.all, byrow = TRUE))[sel.pred]
    #
    type.study <- interleave_prediction_rows(type, "predict", k.all, sel.pred)
    #
    col <- interleave_prediction_rows(col, k = k.all, sel = sel.pred)
    col.bg <- interleave_prediction_rows(col.bg, col.bg.predict,
                                         k.all, sel.pred)
    col.border <- interleave_prediction_rows(col.border, col.border.predict,
                                             k.all, sel.pred)
  }
  #
  else {
    TE <- x$TE
    seTE <- x$seTE
    #
    lower <- x$lower
    upper <- x$upper
    #
    studlab <- x$studlab
    #
    m <- metagen(TE = !!TE, seTE = !!seTE,
                 lower = !!lower, upper = !!upper,
                 studlab = !!studlab,
                 #
                 data = data,
                 keepdata = TRUE,
                 #
                 common = common, random = !common,
                 prediction = any(prediction),
                 overall = overall,
                 #
                 sm = x$sm,
                 #
                 transf = TRUE,
                 backtransf = backtransf,
                 func.backtransf = x$func.backtransf,
                 args.backtransf = x$args.backtransf,
                 #
                 null.effect = x$null.effect,
                 #
                 pscale = x$pscale, irscale = x$irscale, irunit = x$irunit,
                 #
                 level = x$level, level.ci = !!x$level,
                 level.ma = x$level.ma,
                 level.predict = x$level.predict,
                 level.hetstat = x$level.hetstat,
                 #
                 method.I2 = x$method.I2,
                 #
                 label.left = x$label.left,
                 label.right = x$label.right,
                 #
                 method.tau = "DL")
    #
    if (x$sm == "PFT") {
      m$n.harmonic.mean <- x$n.harmonic.mean
      #
      if (overall)
        m$n.harmonic.mean.pooled <- x$n.harmonic.mean.pooled
    }
    else if (x$sm == "IRFT") {
      m$t.harmonic.mean <- x$t.harmonic.mean
      #
      if (overall)
        m$t.harmonic.mean.pooled <- x$t.harmonic.mean.pooled
    }
    #
    m$pval <- pval
    m$statistic <- statistic
    #
    m$Q <- Q
    m$df.Q <- df.Q
    m$pval.Q <- pval.Q
    #
    m$tau2 <- tau2
    if (print.tau2.ci)
      m$tau2.ci <- tau2.ci
    #
    m$tau <- tau
    if (print.tau.ci)
      m$tau.ci <- tau.ci
    #
    m$I2 <- I2
    if (print.I2.ci)
      m$I2.ci <- I2.ci
    #
    if (print.prob.below.null)
      m$prop.cid.below.null <- prop.cid.below.null
    #
    if (print.prob.above.null)
      m$prop.cid.above.null <- prop.cid.above.null
    #
    type.study <- type
  }
  #
  if (overall) {
    m$TE.common <- x$TE.pooled
    m$lower.common <- x$lower.pooled
    m$upper.common <- x$upper.pooled
    m$statistic.common <- statistic.pooled
    m$pval.common <- pval.pooled
    #
    m$TE.random <- x$TE.pooled
    m$lower.random <- x$lower.pooled
    m$upper.random <- x$upper.pooled
    m$statistic.random <- statistic.pooled
    m$pval.random <- pval.pooled
    #
    m$df.random <- x$df.random.pooled
    #
    if (any(prediction)) {
      m$lower.predict <- x$lower.predict.pooled
      m$upper.predict <- x$upper.predict.pooled
      m$method.predict <- x$method.predict
    }
  }
  #
  m$method <- x$method
  m$method.random <- x$method.random
  #
  m$method.random.ci <- x$method.random.ci
  m$adhoc.hakn.ci <- x$adhoc.hakn.ci
  #
  m$method.tau <- x$method.tau
  m$method.tau.ci <- x$method.tau.ci
  #
  m$tau.preset <- x$tau.preset
  m$TE.tau <- x$TE.tau
  #
  if (overall) {
    m$k <- x$k.pooled
    m$k.study <- x$k.study.pooled
    m$k.all <- x$k.all.pooled
    m$k.TE <- x$k.TE.pooled
  }
  #
  if (!is.null(data)) {
    # Calculated result columns take precedence over same-named source columns.
    for (i in c("Q", "df.Q", "pval.Q", "tau2", "tau", "I2",
                "tau2.ci", "tau.ci", "I2.ci",
                "prop.cid.below.null", "prop.cid.above.null"))
      if (i %in% names(m$data) && !is.null(m[[i]]))
        m$data[[i]] <- m[[i]]
  }
  #
  m$.text.details.methods <- text.details
  
  # Row with overall results
  #
  if (overall) {
    data.p <-
      data.frame(tau2 = tau2.pooled, tau = tau.pooled, I2 = I2.pooled,
                 Q = Q.pooled, df.Q = df.Q.pooled, pval.Q = pval.Q.pooled)
    #
    if (print.tau2.ci)
      data.p$tau2.ci <- tau2.ci.pooled
    #
    if (print.tau.ci)
      data.p$tau.ci <- tau.ci.pooled
    #
    if (print.I2.ci)
      data.p$I2.ci <- I2.ci.pooled
    #
    if (print.prob.below.null)
      data.p$prop.cid.below.null <- prop.cid.below.null.pooled
    #
    if (print.prob.above.null)
      data.p$prop.cid.above.null <- prop.cid.above.null.pooled
  }
  else
    data.p <- NULL


  #
  #
  # (4) Create forest plot
  #
  #

  class(m) <- c(class(m), class(x))
  m$classes <- x$classes
  #
  forest_args <-
    list(x = m,
         #
         layout = layout,
         #
         leftcols = leftcols, leftlabs = leftlabs,
         rightcols = rightcols, rightlabs = rightlabs,
         #
         test = list(overall = FALSE,
                     overall.common = FALSE, overall.random = FALSE),
         overall.hetstat = FALSE,
         #
         type.study = type.study,
         weight.study = "same",
         lab.NA = lab.NA,
         #
         main = main,
         data.pooled = data.p,
         #
         backtransf = backtransf,
         #
         big.mark = big.mark,
         #
         col = list(study = col,
                    square = col.bg, square.lines = col.border,
                    circle = col.bg, circle.lines = col.border),
         #
         digits = list(digits = digits,
                       pval = digits.pval, stat = digits.stat,
                       Q = digits.Q, pval.Q = digits.pval.Q,
                       tau2 = digits.tau2, tau = digits.tau,
                       I2 = digits.I2),
         #
         # Output
         #
         filename = filename,
         path = path,
         device = device, device.args = device.args,
         units = units,
         height = height, width = width,
         dpi = dpi,
         dev.off = dev.off,
         new = new
    )
  #
  res <- do.call("forest.meta", c(forest_args, args))
  #
  invisible(res)
}

interleave_prediction_rows <- function(x, y = x, k, sel) {
  if (is.null(x))
    return(NULL)
  #
  if (!(length(x) %in% c(1L, k)) || !(length(y) %in% c(1L, k)))
    stop("Plotting types and colours must have length 1 or ", k, ".",
         call. = FALSE)
  #
  as.vector(rbind(rep_len(x, k), rep_len(y, k)))[sel]
}
