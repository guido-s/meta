#
# Normalize vectors to regplot()'s pre-subset row basis
#
align_studies <- function(value, name, scalar = TRUE, ma, k, rows, selected) {
  if (is.null(value) || (scalar && length(value) == 1L) || length(value) == k)
    return(value)
  #
  if (is.data.frame(ma$data) && length(value) == nrow(ma$data) &&
      !is.null(ma$subset))
    value <- value[ma$subset]
  #
  if (length(value) == length(ma$TE)) {
    if (!is.null(selected))
      value <- value[selected]
    #
    if (length(value) == k)
      return(value)
  }
  #
  if (length(value) == length(rows)) {
    res <- value[rep(NA_integer_, k)]
    res[rows] <- value
    #
    return(res)
  }
  #
  stop("Length of argument '", name, "' must match the stored data, ",
       "the original meta-analysis studies, or the fitted studies.",
       call. = FALSE)
}

axis_forward <- function(x, name, exponential.axis, scale, sm.axis,
                         ma, automatic.backtransf) {
  if (!is.numeric(x) || is.complex(x) || !is.null(dim(x)) ||
      (name == "ylim" && length(x) != 2L) || any(!is.finite(x)))
    stop("Argument '", name, "' must contain ",
         if (name == "ylim") "two finite numeric values." else
           "finite numeric values.", call. = FALSE)
  #
  if (exponential.axis) {
    if (any(x <= 0))
      stop("Argument '", name, "' must contain positive values ",
           "when using exponential tick-label transformation.",
           call. = FALSE)
    #
    res <- log(x / scale)
  }
  else {
    fbt <- ma$func.backtransf
    #
    if (is.atomic(fbt) && length(fbt) == 1L &&
        (is.na(fbt) || identical(fbt, "")))
      fbt <- NULL
    #
    if (length(x) > 0L && !is.null(fbt) && is.null(ma$func.transf))
      stop("Cannot convert '", name, "' to the transformed scale: ",
           "the original meta-analysis specifies 'func.backtransf' ",
           "but no 'func.transf'. Either rerun the meta-analysis supplying ",
           "'func.transf' or use argument 'atransf' in bubble() ",
           "with transformed limits and ticks.",
           call. = FALSE)
    #
    res <- transf(x / scale, sm.axis,
                  func = ma$func.transf, args = ma$args.transf)
  }
  #
  if (any(!is.finite(res)))
    stop("Argument '", name, "' must map to finite transformed-scale values.",
         call. = FALSE)
  #
  if (automatic.backtransf && ma$sm == "VE" && name == "ylim")
    res <- sort(res)
  #
  res
}

regplot_bounded_axis <- function(args, limits, axis.args) {
  old.yaxt <- par("yaxt")
  #
  if (old.yaxt == "n" || identical(args$yaxt, "n"))
    return(do.call(regplot, args))
  #
  par(yaxt = "n")
  on.exit(par(yaxt = old.yaxt))
  #
  res <- do.call(regplot, args)
  #
  par(yaxt = old.yaxt)
  #
  ticks <- axTicks(2)
  ticks <- ticks[ticks >= limits[1] & ticks <= limits[2]]
  #
  if (length(ticks) > 0) {
    digits <- replaceNULL(args$digits, 2L)
    values <- vapply(ticks, args$atransf, numeric(1))
    labels <- ifelse(is.na(values), "NA",
                     formatC(values, digits = digits[[1]], format = "f",
                             drop0trailing = is.integer(digits[[1]])))
    #
    # Preserve axis styling passed through regplot()'s graphical arguments
    #
    axis.args <- axis.args[intersect(
      names(axis.args),
      c(setdiff(names(formals(axis)), c("side", "at", "labels", "...")),
        names(par(no.readonly = TRUE))))]
    #
    do.call(axis, c(list(side = 2, at = ticks, labels = labels), axis.args))
  }
  #
  invisible(res)
}
