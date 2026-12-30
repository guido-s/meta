#' Save a plot to a file
#'
#' Adapted from \code{\link[ggplot2]{ggsave}}. A general-purpose plot-saving
#' function that works with any R plotting system. Accepts `ggplot` objects,
#' `grid` objects, or any plotting call wrapped in a function. Unlike
#' \code{\link[ggplot2]{ggsave}}, which only supports `ggplot` and `grid`
#' objects, `save_plot()` can capture any plotting call (e.g., base R) by
#' wrapping it in a function (e.g., `function() plot(1:10)`).
#'
#' @param plot Plot to save. A `ggplot` object, a `grid` object, or any plotting
#'   call (e.g., base R) wrapped in a function (e.g., `function() plot(1:10)`).
#' @param filename File name to create on disk.
#' @param device Device to use. Can either be a device function (e.g. [png]),
#'   or one of `"eps"`, `"ps"`, `"cairo_ps"`, `"tex"` (pictex), `"pdf"`,
#'   `"cairo_pdf"`, `"jpeg"`, `"tiff"`, `"png"`, `"bmp"`, `"svg"`, `"emf"`, or
#'   `"wmf"` (both Windows only). If `NULL` (default), the device is guessed
#'   based on the `filename` extension.
#' @param path Path of the directory to save plot to: `path` and `filename` are
#'   combined to create the fully qualified file name. Defaults to the working
#'   directory.
#' @param width,height Plot size in units expressed by the `units` argument. If
#'   not supplied, uses the size of the current graphics device.
#' @param units One of the following units in which the `width` and `height`
#'   arguments are expressed: `"in"`, `"cm"`, `"mm"` or `"px"`.
#' @param dpi Plot resolution.
#' @param ... Other arguments passed on to the graphics device function, as
#'   specified by `device`.
#'
#' @return A named list (returned invisibly) with elements:
#' * `file`: Full file path.
#' * `width`: Plot width.
#' * `height`: Plot height.
#' * `units`: Units of `width` and `height`.
#' * `dpi`: Plot resolution.
#' 
#' @author Nour Edin Darwish \email{nouredindarwish@gmail.com}
#'
#' @seealso \code{\link[ggplot2]{ggsave}}
#'
#' @noRd

save_plot <- function(plot, filename, device = NULL, path = NULL,
                      width = NA, height = NA, units = "in", dpi = 300,
                      dev.off = TRUE,
                      ..., call = parent.frame()) {
  filename <- validate_path(path, filename, call = call)
  #
  chklength(units, 1, text = "Argument 'units' must be of length 1.")
  units <- setchar(units, c("in", "cm", "mm", "px"), pre = "either ")
  
  dev <- validate_device(device, filename, dpi = dpi, call = call)
  dim <- plot_dim(c(width, height), units = units, dpi = dpi, call = call)
  
  old_dev <- dev.cur()
  new_dev <- NULL
  if (dev.off) {
    on.exit({
      # Close opened device (or any device left open if dev() failed midway)
      #
      if (!is.null(new_dev)) {
        if (new_dev %in% dev.list())
          dev.off(new_dev)
      }
      else if (dev.cur() != old_dev && dev.cur() > 1) {
        dev.off()
      }
      #
      # Restore old device if it still exists
      #
      if (old_dev %in% dev.list())
        dev.set(old_dev)
    }, add = TRUE)
  }
  dev(filename = filename, width = dim[1], height = dim[2], ...)
  new_dev <- dev.cur()
  
  if (is.function(plot))
    plot()
  else {
    if (!is_bare_list(plot))
      plot <- list(plot)
    #
    lapply(plot, grid.draw)
  }
  
  # Convert back to user's units for the return value
  #
  dims <- inches2units(dim, units, dpi = dpi)
  
  res <- list(file = filename, width  = dims[1], height = dims[2],
              units = units, dpi = dpi)
  #
  invisible(res)
}

validate_path <- function(path, filename, call = parent.frame()) {
  if (length(filename) > 1 && is.character(filename)) {
    cli_warn(
      c("{.arg filename} must have length 1, not {length(filename)}.",
        "!" = "Only the first, {.file {filename[1]}}, will be used."),
      call = call)
    #
    filename <- filename[1]
  }
  #
  chkchar(filename)
  if (nchar(filename) < 1)
    cli_abort(
      paste0("{.arg filename} must be a string, ",
             "not {.obj_type_friendly {filename}}."),
      call = call)
  #
  chkchar(path, NULL.ok = TRUE)
  #
  if (!is.null(path))
    filename <- file.path(path, filename)
  else
    path <- dirname(filename)
  
  # Happy path: directory exists
  #
  if (dir.exists(path))
    return(filename)
  
  # Always attempt to create directory
  #
  dir.create(path, recursive = TRUE)
  
  # Check if creation was successful
  #
  if (dir.exists(path)) {
    cli_alert_success("Created directory: {.path {path}}.")
    #
    return(filename)
  }
  
  # Only strictly error if creation failed (permissions, invalid path, etc.)
  #
  cli_abort("Cannot find or create directory {.path {path}}.", call = call)
}

plot_dim <- function(dim = c(NA, NA), units = "in", dpi = 300,
                     call = parent.frame()) {
  chklength(dim, 2, text = "Argument 'dim' must be of length 2.")
  #
  units <-
    setchar(units, c("in", "cm", "mm", "px"), pre = "either ", length = 1)
  #
  chknumeric(dpi, min = 0, zero = TRUE, length = 1,
             NA.ok = FALSE, NULL.ok = FALSE)
  
  dim <- units2inches(dim, units, dpi = dpi)
  #
  if (anyNA(dim)) {
    if (length(dev.list()) == 0) {
      default_dim <- c(7, 7)
    }
    else {
      default_dim <- dev.size()
    }
    #
    dim[is.na(dim)] <- default_dim[is.na(dim)]
    dim_f <- prettyNum(inches2units(dim, units, dpi = dpi), digits = 3) # nolint
  }
  #
  dim
}

validate_device <- function(device, filename = NULL, dpi = 300,
                            call = parent.frame()) {
  
  force(filename)
  force(dpi)
  #
  chknumeric(dpi, min = 0, zero = TRUE, length = 1,
             NA.ok = FALSE, NULL.ok = FALSE)
  
  if (is.function(device)) {
    args <- formals(device)
    call_args <- list()
    if ("file" %in% names(args)) {
      call_args$file <- filename
      call_args["filename"] <- list(NULL)
    }
    if ("res" %in% names(args)) {
      call_args$res <- dpi
    }
    if ("units" %in% names(args)) {
      call_args$units <- "in"
    }
    dev <- function(...) {
      args <- modifyList(list(...), call_args)
      do.call("device", args)
    }
    return(dev)
  }
  
  eps <- function(filename, ...) {
    postscript(
      file = filename,
      ...,
      onefile = FALSE,
      horizontal = FALSE,
      paper = "special"
    )
  }
  #
  if (requireNamespace("ragg", quietly = TRUE)) {
    png_dev <- absorb_grdevice_args(ragg::agg_png)
    jpeg_dev <- absorb_grdevice_args(ragg::agg_jpeg)
    tiff_dev <- absorb_grdevice_args(ragg::agg_tiff)
  }
  else {
    png_dev <- png
    jpeg_dev <- jpeg
    tiff_dev <- tiff
  }
  devices <- list(
    eps = eps,
    ps = eps,
    tex = function(filename, ...) pictex(file = filename, ...),
    pdf = function(filename, ..., version = "1.4") {
      pdf(file = filename, ..., version = version)
    },
    cairo_pdf = grDevices::cairo_pdf,
    cairo_ps = grDevices::cairo_ps,
    svg = function(filename, ...) {
      if (is_installed_package("svglite", stop = FALSE))
        return(svglite::svglite(file = filename, ...))
      else
        return(svg(filename = filename, ...))
    },
    #
    # win.metafile() is only available under Windows and doesn't have the
    # `bg` argument
    #
    emf = function(..., bg = NULL) {
      if (.Platform$OS.type != "windows")
        stop("EMF output is only supported on Windows.", call. = FALSE)
      #
      win_metafile <- get("win.metafile", envir = asNamespace("grDevices"))
      win_metafile(...)
    },
    wmf = function(..., bg = NULL) {
      if (.Platform$OS.type != "windows")
        stop("WMF output is only supported on Windows.", call. = FALSE)
      #
      win_metafile <- get("win.metafile", envir = asNamespace("grDevices"))
      win_metafile(...)
    },
    png = function(...) png_dev(..., res = dpi, units = "in"),
    jpg = function(...) jpeg_dev(..., res = dpi, units = "in"),
    jpeg = function(...) jpeg_dev(..., res = dpi, units = "in"),
    bmp = function(...) bmp(..., res = dpi, units = "in"),
    tiff = function(...) tiff_dev(..., res = dpi, units = "in"),
    tif = function(...) tiff_dev(..., res = dpi, units = "in")
  )
  
  device <- resolve_device_name(device, filename = filename, call = call)

  dev <- devices[[device]]
  #
  if (is.null(dev))
    cli_abort("Unknown graphics device {.val {device}}", call = call)
  #
  dev
}

resolve_device_name <- function(device,
                                filename = NULL,
                                call = parent.frame()) {
  if (is.null(device) && !is.null(filename)) {
    device <- tolower(file_ext(filename))
    if (identical(device, "")) {
      cli_abort(
        c("Can't save to {filename}.",
          i = paste0(
            "Either supply {.arg filename} with a file extension ",
            "or supply {.arg device}.")),
        call = call)
    }
  }
  
  if (!is.character(device) || length(device) != 1) {
    cli_abort(
      paste0("{.arg device} must be a string or function, ",
             "not {.obj_type_friendly {device}}."),
      call = call)
  }
  
  device
}

absorb_grdevice_args <- function(f) {
  function(..., type, antialias) {
    if (!missing(type) || !missing(antialias)) {
      cli_warn(
        paste0(
          "Using ragg device as default. ",
          "Ignoring {.arg type} and {.arg antialias} arguments"
        )
      )
    }
    #
    f(...)
  }
}

# Validate `device.args`: must be NULL or a named list that does not conflict
# with device arguments managed by `save_plot()` / `with_measure_device()`
#
validate_device_args <- function(device.args, call = parent.frame()) {
  if (is.null(device.args)) {
    return(invisible(NULL))
  }
  chklist(device.args)
  if (length(device.args) == 0) {
    return(invisible(NULL))
  }
  nms <- names(device.args)
  if (is.null(nms) || any(is.na(nms) | !nzchar(nms))) {
    cli_abort("All elements of {.arg device.args} must be named.", call = call)
  }
  reserved <- intersect(
    nms,
    c("file", "filename", "width", "height", "units", "res", "dpi")
  )
  if (length(reserved) > 0) {
    cli_abort(
      c(
        "{.arg device.args} can't contain {.arg {reserved}}.",
        i = paste(
          "Only pass extra device parameters",
          "(for example, {.arg pointsize} or {.arg family})."
        )
      ),
      call = call
    )
  }
  invisible(NULL)
}

# Evaluate `code` with a temporary graphics device opened solely to measure
# text and layout metrics, closing the device and deleting any temp file on
# exit:
# - PDF uses `pdf(file = NULL)` to avoid creating a temp file;
# - Recognized raster devices use 32 x 32 px (`32 / dpi` in): avoids large
#   bitmap allocations at high DPI while staying safely above base `png()`'s
#   <20 px warning threshold;
# - Vector devices and custom functions use 7 x 7 in: no pixel-buffer cost,
#   and PDF/PostScript shrink default pointsize on very small pages.
#
with_measure_device <- function(
  device,
  code,
  filename = NULL,
  dpi = 300,
  device.args = NULL,
  call = parent.frame()) {
  chkchar(filename, length = 1, NULL.ok = TRUE)
  chknumeric(
    dpi,
    min = 0,
    zero = TRUE,
    length = 1,
    NA.ok = FALSE,
    NULL.ok = FALSE
  )
  validate_device_args(device.args, call = call)

  is_fn <- is.function(device)
  #
  if (!is_fn) {
    device <- resolve_device_name(device, filename = filename, call = call)
  }

  old_dev <- dev.cur()
  new_dev <- NULL
  tmpfile <- NULL
  #
  on.exit(
    {
      # Close opened device (or any device left open if opening failed midway).
      if (!is.null(new_dev)) {
        if (new_dev %in% dev.list()) {
          dev.off(new_dev)
        }
      }
      else if (dev.cur() != old_dev && dev.cur() > 1) {
        dev.off()
      }
      # Restore old device if it still exists.
      if (old_dev %in% dev.list()) {
        dev.set(old_dev)
      }
      if (!is.null(tmpfile)) {
        unlink(tmpfile)
      }
    },
    add = TRUE
  )

  if (identical(device, "pdf") || identical(device, pdf)) {
    # Open an in-memory PDF device directly to avoid creating a temp file.
    do.call("pdf", c(list(file = NULL, width = 7, height = 7), device.args))
  }
  else {
    # Reference canvas size in inches: 32 x 32 px (32 / dpi in) for recognized
    # raster devices (safely above base png()'s < 20 px warning threshold while
    # keeping bitmap allocation tiny), 7 x 7 in for vector and custom devices.
    arg_names <- if (is_fn) names(formals(device)) else NULL
    is_raster <- if (is_fn) {
      identical(device, png) ||
        identical(device, jpeg) ||
        identical(device, tiff) ||
        identical(device, bmp) ||
        (isNamespaceLoaded("ragg") &&
           (identical(device, ragg::agg_png) ||
              identical(device, ragg::agg_jpeg) ||
              identical(device, ragg::agg_tiff)))
    }
    else {
      device %in% c("png", "jpg", "jpeg", "tiff", "tif", "bmp")
    }
    #
    size <- if (is_raster) 32 / dpi else 7

    # Unlike save_plot(), measurement also supports fileless devices (such as
    # ragg::agg_record); only create a temp file when the device expects one
    #
    args <- list(width = size, height = size)
    needs_file <- !is_fn || any(c("file", "filename", "...") %in% arg_names)
    #
    if (needs_file) {
      tmpfile <- tempfile()
      args$filename <- tmpfile
    }

    # Build uniform opener (adapting file/res/units) and open the device
    #
    dev <- validate_device(device, filename = tmpfile, dpi = dpi, call = call)
    do.call("dev", c(args, device.args))
  }

  new_dev <- dev.cur()
  force(code)
}
