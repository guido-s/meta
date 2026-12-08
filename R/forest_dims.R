#' Auxiliary functions to calculate the dimensions of a forest plot
#'
#' @description
#' Calculates the width and height of a \code{meta} forest plot from its
#' internal grid layout using the font metrics of the specified graphics device.
#'
#' @details
#' \code{forest_dims()} constructs the forest plot's grid layout and measures
#' its column widths and row heights on the requested graphics \code{device}.
#' Because font metrics differ across graphics devices, pass the same
#' \code{device}, \code{dpi}, and \code{device.args} used when saving the plot
#' so the measured dimensions match the output.
#'
#' @param x An object of class \code{meta} (e.g., from \code{\link{metacont}},
#'   \code{\link{metabin}}, or \code{\link{metagen}}).
#' @param \dots Additional arguments passed on to the underlying forest plot
#'   method (e.g., \code{\link{forest.meta}}, \code{\link{forest.metabind}},
#'   \code{\link{forest.metacum}}, or \code{\link{forest.metainf}}).
#' @param units Units of the returned \code{width} and \code{height}. One of
#'   \code{"in"} (for inches, default), \code{"cm"}, \code{"mm"}, or
#'   \code{"px"} (for pixels), can be abbreviated.
#' @param dpi Plot resolution (used for raster devices and when
#'   converting to or from \code{"px"}).
#' @param device Graphics device whose font metrics are used for measurement.
#'   Can either be a device function (e.g., \code{\link{png}}), or one of
#'   \code{"pdf"} (default), \code{"cairo_pdf"}, \code{"eps"}, \code{"ps"},
#'   \code{"cairo_ps"}, \code{"tex"} (pictex), \code{"jpeg"}, \code{"tiff"},
#'   \code{"png"}, \code{"bmp"}, \code{"svg"}, \code{"emf"}, or \code{"wmf"}
#'   (both Windows only).
#' @param device.args Named list of additional graphical parameters passed on
#'   to the graphics device (e.g., \code{list(pointsize = 14)}).
#'
#' @return A named list with elements:
#' \item{width}{Forest plot width.}
#' \item{height}{Forest plot height.}
#' \item{units}{Units of \code{width} and \code{height}.}
#' \item{dpi}{Forest plot resolution.}
#'
#' @author Nour Edin Darwish \email{nouredindarwish@gmail.com}
#'
#' @examples
#' # Create a simple meta-analysis object
#' ma <- metagen(TE = c(0.5, 0.8, 0.3), seTE = c(0.2, 0.3, 0.15),
#'   studlab = paste("Study", LETTERS[1:3]))
#'
#' # Get dimensions in inches for default PDF output
#' forest_dims(ma)
#'
#' # Get dimensions in centimetres for PNG output at 150 DPI
#' forest_dims(ma, units = "cm", dpi = 150, device = "png")
#'
#' # Get dimensions in centimetres (PDF output) for forest plot without
#' # details on meta-analysis methods
#' forest_dims(ma, units = "cm", details = FALSE)
#'
#' @export

forest_dims <- function(
  x,
  ...,
  units = "in",
  dpi = 300,
  device = "pdf",
  device.args = NULL) {
  chklength(units, 1, text = "Argument 'units' must be of length 1.")
  units <- setchar(units, c("in", "cm", "mm", "px"), pre = "either ")
  chknumeric(
    dpi,
    min = 0,
    zero = TRUE,
    length = 1,
    NA.ok = FALSE,
    NULL.ok = FALSE
  )
  validate_device_args(device.args)
  
  # Capture ... unevaluated so NSE arguments (e.g., sortvar = TE) resolve in
  # the caller's environment inside forest().
  dots_exprs <- enexprs(...)
  ignored <- intersect(
    names(dots_exprs),
    c("filename", "path", "width", "height", "dev.off")
  )
  if (length(ignored) > 0) {
    cli_warn("Ignoring {.arg {ignored}} in {.fn forest_dims}.")
    dots_exprs[names(dots_exprs) %in% ignored] <- NULL
  }
  
  user_env <- parent.frame()
  call_expr <- expr(
    (!!forest)(
      !!x,
      !!!dots_exprs,
      units = !!units,
      dpi = !!dpi,
      device = !!device,
      device.args = !!device.args,
      .measure.only = TRUE,
      .call = !!environment()
    )
  )
  #
  res <- eval(call_expr, envir = user_env)
  #
  res[c("width", "height", "units", "dpi")]
}


#' @rdname forest_dims
#' @export

units2inches <- function(x, units = "in", dpi = 300) {
  chklength(units, 1, text = "Argument 'units' must be of length 1.")
  units <- setchar(units, c("in", "cm", "mm", "px"), pre = "either ")
  chknumeric(
    dpi,
    min = 0,
    zero = TRUE,
    length = 1,
    NA.ok = FALSE,
    NULL.ok = FALSE
  )
  #
  x / c("in" = 1, cm = 2.54, mm = 2.54 * 10, px = dpi)[[units]]
}


#' @rdname forest_dims
#' @export

inches2units <- function(x, units = "in", dpi = 300) {
  chklength(units, 1, text = "Argument 'units' must be of length 1.")
  units <- setchar(units, c("in", "cm", "mm", "px"), pre = "either ")
  chknumeric(
    dpi,
    min = 0,
    zero = TRUE,
    length = 1,
    NA.ok = FALSE,
    NULL.ok = FALSE
  )
  #
  x * c("in" = 1, cm = 2.54, mm = 2.54 * 10, px = dpi)[[units]]
}
