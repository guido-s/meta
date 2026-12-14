#' Forest plot to display the result of a leave-one-out meta-analysis
#' 
#' @description
#' Draws a forest plot showing the results of omitting each study in turn,
#' using the grid graphics system.
#' 
#' @aliases forest.metainf
#' 
#' @param x An object of class \code{\link{metainf}}.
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
#'   plot treatment effects and confidence intervals for meta-analysis results.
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
#' Each row of the forest plot represents a meta-analysis after omitting one
#' study from the original meta-analysis. Results are shown in the order of
#' the omitted studies. The pooling model is determined by argument
#' \code{pooled} in \code{\link{metainf}}. Prediction intervals and additional
#' result columns can be selected when drawing the forest plot.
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
#' Formatting defaults are the same as in \code{\link{forest.metacum}}.
#' General defaults and supported elements are described in
#' \code{\link{meta-formatting}}.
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
#' @seealso \code{\link{forest.metacum}}, \code{\link{forest.meta}},
#'   \code{\link{metainf}}, \code{\link{settings.meta}}
#' 
#' @keywords hplot
#' 
#' @examples
#' data(Fleiss1993bin)
#' ma <- metabin(d.asp, n.asp, d.plac, n.plac,
#'   data = Fleiss1993bin, studlab = study, sm = "RR", method = "I")
#' ma
#' metainf(ma)
#' metainf(ma, pooled = "random")
#' 
#' forest(metainf(ma))
#' forest(metainf(ma, pooled = "random"))
#' forest(metainf(ma, pooled = "random", prediction = TRUE))
#'
#' @method forest metainf
#' @export

forest.metainf <- function(x,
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
                           main = "Leave-One-Out Meta-Analysis",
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
  
  chkclass(x, "metainf")
  x <- updateversion(x)
  
  invisible(
    forest.metacum(x,
                   #
                   layout = layout,
                   #
                   prediction = !!prediction,
                   overall = overall,
                   #
                   leftcols = leftcols, rightcols = rightcols,
                   leftlabs = leftlabs, rightlabs = rightlabs,
                   #
                   lab.NA = lab.NA,
                   #
                   col = col,
                   print = print,
                   type = type,
                   digits = digits,
                   #
                   backtransf = backtransf,
                   big.mark = big.mark,
                   #
                   main = main,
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
                   new = new,
                   #
                   ...)
  )
}
