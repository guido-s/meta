# Auxiliary function for forest_dims()
#
# Package: meta
# Author:  Nour Edin Darwish <nouredindarwish@gmail.com>
# License: GPL (>= 2)
#

forest_dims_internal <- function(
  forest.args,
  device,
  filename = NULL,
  units = "in",
  dpi = 300,
  device.args = NULL,
  call = parent.frame()
) {
  chklength(units, 1, text = "Argument 'units' must be of length 1.")
  units <- setchar(units, c("in", "cm", "mm", "px"), pre = "either ")

  # Build the shared grid layout and measure it in inches on the target device.
  layout <- forest_layout(
    nrow = forest.args$nrow,
    widths = forest.args$x1,
    spacing = forest.args$spacing,
    rows.main = forest.args$rows.main,
    spacing.main = forest.args$spacing.main,
    bottom.rows = forest.args$bottom.rows,
    bottom.heights = forest.args$bottom.heights
  )
  overhang <- forest.args$top.depth.lines + forest.args$bottom.depth.lines

  measured <- with_measure_device(
    device = device,
    filename = filename,
    dpi = dpi,
    device.args = device.args,
    call = call,
    code = {
      list(
        width = convertWidth(sum(layout$widths), "inches", valueOnly = TRUE),
        height = convertHeight(sum(layout$heights), "inches", valueOnly = TRUE),
        overhang = convertHeight(
          unit(overhang, "lines"),
          "inches",
          valueOnly = TRUE
        )
      )
    }
  )

  # Add margins, expanding vertically if header/xlab lines overhang the grid
  #
  extra_width <- 0.3
  extra_height_default <- 0.3
  extra_height <- if (overhang == 0) {
    if (isTRUE(attr(forest.args, "details"))) 0 else extra_height_default
  }
  else {
    max(extra_height_default, measured$overhang)
  }

  # Convert to requested units (round pixels up to avoid 1-px clipping)
  #
  width <- inches2units(measured$width + extra_width, units, dpi = dpi)
  height <- inches2units(measured$height + extra_height, units, dpi = dpi)
  #
  if (units == "px") {
    width <- ceiling(width)
    height <- ceiling(height)
  }

  list(width = width, height = height, units = units, dpi = dpi)
}
