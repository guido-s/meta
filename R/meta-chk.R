# Auxiliary functions to check function arguments
#
# Package: meta
# Author: Guido Schwarzer <guido.schwarzer@uniklinik-freiburg.de>
# License: GPL (>= 2)
#

chkchar <- function(x, length = 0, name = NULL, nchar = NULL, NULL.ok = FALSE) {
  if (is.null(x) & NULL.ok)
    return(invisible(NULL))
  #
  if (is.null(name))
    name <- deparse(substitute(x))
  #
  if (length && length(x) != length) {
    if (length == 1)
      stop("Argument '", name, "' must be a character string.",
           call. = FALSE)
    else
      stop("Argument '", name, "' must be a character vector of length ",
           length, ".",
           call. = FALSE)
  }
  #
  if (length == 1) {
    if (!is.null(nchar) && !(nchar(x) %in% nchar))
      if (length(nchar) == 1 && nchar == 1)
        stop("Argument '", name, "' must be a single character.",
             call. = FALSE)
    else
      stop("Argument '", name, "' must be a character string of length ",
           if (length(nchar) == 2)
             paste0(nchar, collapse = " or ")
           else
             paste0(nchar, collapse = ", "),
           ".",
           call. = FALSE)
  }
  #
  if (!is.character(x) & !is.numeric(x)) {
    if (length == 0)
      stop("Argument '", name, "' must be a character vector.")
    else if (length == 1)
      stop("Argument '", name, "' must be a character string.",
           call. = FALSE)
    else
      stop("Argument '", name, "' must be a character vector of length ",
           length, ".",
           call. = FALSE)
  }
  else {
    if (!is.null(nchar) & any(!(nchar(x) %in% nchar)))
      if (length(nchar) == 1 && nchar == 1)
        stop("Argument '", name, "' must be a vector of single characters.",
             call. = FALSE)
    else
      stop("Argument '", name, "' must be a character vector where ",
           "each element has ",
           if (length(nchar) == 2)
             paste0(nchar, collapse = " or ")
           else
             paste0(nchar, collapse = ", "),
           " characters.",
           call. = FALSE)
  }
  #
  invisible(NULL)
}

chkchar_list <- function(x, length = list(), NULL.ok = character(),
                         name = deparse(substitute(x))) {
  for (i in names(x)) {
    length.i <- 1
    if (i %in% names(length))
      length.i <- length[[i]]
    #
    chkchar(x[[i]], length = length.i,
             NULL.ok = i %in% NULL.ok,
             name = paste0(name, ".", i))
  }
}

chkclass <- function(x, class, name = NULL) {
  #
  # Check class of R object
  #
  if (is.null(name))
    name <- deparse(substitute(x))
  #
  n.class <- length(class)
  if (n.class == 1)
    text.class <- paste0('"', class, '"')
  else if (n.class == 2)
    text.class <- paste0('"', class, '"', collapse = " or ")
  else
    text.class <- paste0(paste0('"', class[-n.class], '"', collapse = ", "),
                         ', or ', '"', class[n.class], '"')
  #
  if (!inherits(x, class))
    stop("Argument '", name, "' must be an object of class ", text.class, ".",
         call. = FALSE)
  #
  invisible(NULL)
}

chkcolor <- function(x, length = 0, name = NULL, one = FALSE) {
  if (is.null(name))
    name <- deparse(substitute(x))
  #
  if (length && length(x) != length)
    stop("Argument '", name, "' must be a character or ",
         "numeric vector of length ",
         if (one & length != 1) "1 or ", length, ".",
         call. = FALSE)
  else if (!(is.character(x) || is.numeric(x)))
    stop("Argument '", name, "' must be a character or numeric vector.",
         call. = FALSE)
}

chkcolor_list <- function(x, length = list(), one = FALSE,
                          NULL.ok = character()) {
  name <- deparse(substitute(x))
  #
  chklogical(one)
  #
  for (i in names(x)) {
    if (is.null(x[[i]]) && i %in% NULL.ok)
      next
    #
    length.i <- 0
    if (i %in% names(length))
      length.i <- length[[i]]
    #
    chkcolor(x[[i]], length = length.i, one = one,
              name = paste0(name, ".", i))
  }
}

chkfunc <- function(x, name = NULL) {
  #
  # Check whether argument is a function
  #
  if (is.null(name))
    name <- deparse(substitute(x))
  #
  if (!is.null(x)) {
    if (is.character(x)) {
      if (length(find(x)) == 0)
        stop("Function '", x, "' not available.", call. = FALSE)
    }
    else if (!is.function(x))
      stop("Argument '", name, "' must be a function.", call. = FALSE)
  }
  #
  invisible(NULL)
}

chklength <- function(x, k.all, fun = "", text, name = NULL, internal = TRUE) {
  #
  # Check length of vector
  #
  if (is.null(name))
    name <- deparse(substitute(x))
  #
  if (internal && length(x) != k.all) {
    funcs <- c("metabin", "metacont", "metacor",
               "metagen", "metainc", "metamean",
               "metaprop", "metarate",
               "funnel", "forest.meta")
    args <- c("event.e", "n.e", "cor",
              "TE", "event.e", "n",
              "event", "event",
              "TE", "TE")
    #
    idx <- charmatch(fun, funcs, nomatch = NA)
    if (!is.na(idx))
      argname <- args[idx]
    else
      argname <- fun
    #
    if (missing(text))
      stop("Arguments '", argname, "' and '", name,
           "' must have the same length.",
           call. = FALSE)
    else
      stop(text, call. = FALSE)
  }
  #
  if (!internal && length(x) != k.all) {
    stop("Argument '", name, "' must be of length ", k.all, ".",
         call. = FALSE)
  }
  #
  invisible(NULL)
}

chklevel <- function(x, length = 0, ci = TRUE, name = NULL) {
  # Check for levels of confidence interval / contour level
  #
  if (is.null(name))
    name <- deparse(substitute(x))
  if (ci)
    "level for confidence interval (range: 0-1)"
  else
    "contour levels (range: 0-1)"
  #
  if (!is.numeric(x))
    if (length && length(x) != length)
      stop("Argument '", name, "' must be a numeric of length ", length, ".",
           call. = FALSE)
  else
    stop("Argument '", name, "' must be numeric.",
         call. = FALSE)
  #
  if (length && length(x) != length)
    stop("Argument '", name, "' must be a numeric of length ", length, ".",
         call. = FALSE)
  #
  if (any(x <= 0, na.rm = TRUE) | any(x >= 1, na.rm = TRUE))
    stop("Argument '", name, "' must be a numeric between 0 and 1.",
         call. = FALSE)
  #
  invisible(NULL)
}

chklist <- function(x, name = NULL) {
  #
  # Check whether argument is a list
  #
  if (is.null(name))
    name <- deparse(substitute(x))
  #
  if (!is.null(x) && !is.list(x))
    stop("Argument '", name, "' must be a list.", call. = FALSE)
  #
  invisible(NULL)
}

chklogical <- function(x, name = NULL, text = "", length = 1, NULL.ok = FALSE) {
  
  if (NULL.ok && is.null(x))
    return(invisible(NULL))
  
  #
  # Check whether argument is logical
  #
  if (is.null(name))
    name <- deparse(substitute(x))
  #
  # Do not check length if length = 0
  #
  length <- sort(unique(length))
  check.length <- !(length(length) == 1 && length == 0)
  #
  if (is.numeric(x))
    x <- as.logical(x)
  #
  if (!check.length)
    txt.length <- "logical vector"
  else if (length(length) == 1 && length == 1) {
    txt.length <- "logical"
  }
  else {
    txt.length <-
      paste("logical vector",
            if (length(length) == 1) "of length" else "whose length is",
            collapse_choices(length))
  }
  #
  if ((check.length && !(length(x) %in% length)) || !is.logical(x) || anyNA(x))
    stop("Argument '", name, "' must be a ",
         txt.length,
         if (text != "") " ", text, ".", call. = FALSE)
  #
  invisible(NULL)
}

chklogical_list <- function(x, NULL.ok = character(), length = list()) {
  name <- deparse(substitute(x))
  #
  for (i in names(x)) {
    length.i <- 1
    if (i %in% names(length))
      length.i <- length[[i]]
    #
    chklogical(x[[i]],
               name = paste0(name, ".", i),
               length = length.i,
               NULL.ok = i %in% NULL.ok)
  }
}

chkmiss <- function(x, name = NULL) {
  #
  # Check for missing values
  #
  if (is.null(name))
    name <- deparse(substitute(x))
  #
  if (anyNA(x))
    stop("Missing values in argument '", name, "'.",
         call. = FALSE)
  #
  invisible(NULL)
}

chknull <- function(x, name = NULL, text = "Argument") {
  #
  # Check whether argument is NULL
  #
  if (is.null(name))
    name <- deparse(substitute(x))
  #
  if (is.null(x))
    stop(text, " '", name, "' is NULL.", call. = FALSE)
  #
  invisible(NULL)
}

chknumeric <- function(x, min, max, zero = FALSE, length = 0,
                       name = NULL, integer = FALSE,
                       NA.ok = TRUE, NULL.ok = TRUE, Inf.ok = TRUE,
                       vector = FALSE) {
  # Check numeric variable
  #
  if (is.null(name))
    name <- deparse(substitute(x))
  #
  if (vector)
    chkvector(x, name = name, NULL.ok = NULL.ok)
  #
  if (is.null(x)) {
    if (NULL.ok)
      return(NULL)
    else
      stop("Argument '", name, "' must not be NULL.",
           call. = FALSE)
  }
  #
  if (length(x) == 0) {
    if (NULL.ok)
      return(NULL)
    else
      stop("Argument '", name, "' must not have length 0.",
           call. = FALSE)
  }
  #
  if (NA.ok)
    x <- x[!is.na(x)]
  else if (anyNA(x))
    stop("Missing values not allowed in argument '", name, "'.",
         call. = FALSE)
  #
  if (length(x) == 0) {
    if (NULL.ok)
      return(NULL)
    else
      stop("Argument '", name, "' must not have length 0.",
           call. = FALSE)
  }
  #
  if (!is.numeric(x))
    stop("Non-numeric value for argument '", name, "'.",
         call. = FALSE)
  #
  if (!Inf.ok && any(is.infinite(x)))
    stop("Infinite values not allowed in argument '", name, "'.",
         call. = FALSE)
  #
  if (length && length(x) != length)
    stop("Argument '", name, "' must be a numeric of length ", length, ".",
         call. = FALSE)
  #
  if (!missing(min) & missing(max)) {
    if (zero & min == 0 & any(x <= min, na.rm = TRUE))
      stop("Argument '", name, "' must be positive.",
           call. = FALSE)
    else if (any(x < min, na.rm = TRUE))
      stop("Argument '", name, "' must be larger equal ",
           min, ".", call. = FALSE)
  }
  #
  if (missing(min) & !missing(max)) {
    if (zero & max == 0 & any(x >= max, na.rm = TRUE))
      stop("Argument '", name, "' must be negative.",
           call. = FALSE)
    else if (any(x > max, na.rm = TRUE))
      stop("Argument '", name, "' must be smaller equal ",
           max, ".", call. = FALSE)
  }
  #
  if ((!missing(min) & !missing(max)) &&
      (any(x < min, na.rm = TRUE) | any(x > max, na.rm = TRUE)))
    stop("Argument '", name, "' must be between ",
         min, " and ", max, ".", call. = FALSE)
  #
  if (integer && any(!is_wholenumber(x))) {
    if (length(x) == 1)
      stop("Argument '", name, "' must be an integer.",
           call. = FALSE)
    else
      stop("Argument '", name, "' may only contain integers.",
           call. = FALSE)
  }
  #
  invisible(NULL)
}

chknumeric_strict <- function(x, min, max, zero = FALSE, length = 0,
                              name = NULL, integer = FALSE) {
  if (is.null(name))
    name <- deparse(substitute(x))
  #
  chknumeric(x, min = min, max = max, zero = zero, length = length,
             name = name, integer = integer,
             NA.ok = FALSE, NULL.ok = FALSE, Inf.ok = FALSE)
}

argid <- function(x, value) {
  if (any(x == value))
    res <- seq(along = x)[x == value]
  else
    res <- NA
  res
}

chknumeric_list <- function(x, min = list(), length = list(),
                            strict = FALSE, miss = list()) {
  name <- deparse(substitute(x))
  #
  chklogical(strict)
  #
  if (strict)
    check <- chknumeric_strict
  else
    check <- chknumeric
  #
  for (i in names(x)) {
    if (!(i %in% names(miss) && isTRUE(miss[[i]]))) {
      if (i %in% names(length))
        length.i <- length[[i]]
      else
        length.i <- 1
      #
      if (i %in% names(min))
        min.i <- min[[i]]
      else
        min.i <- 0
      #
      check(x[[i]],
            min = min.i,
            length = length.i,
            name = paste0(name, ".", i))
    }
  }
}

chkvector <- function(x, name = NULL, NULL.ok = FALSE) {
  if (is.null(x) && NULL.ok)
    return(invisible(NULL))
  #
  if (is.null(name))
    name <- deparse(substitute(x))
  #
  if (is.null(x) || !is.atomic(x) || !is.null(dim(x)))
    stop("Argument '", name,
         "' must be a vector (for example, numbers, text, or a factor).\n",
         "An object of class '", paste(class(x), collapse = "/"),
         "' was supplied.",
         call. = FALSE)
  #
  invisible(NULL)
}

chkdeprecated <- function(x, new, old, warn = TRUE) {
  depr <- !is.na(argid(x, old))
  #
  if (depr & warn) {
    if (is.null(new))
      warning("Argument '", old, "' is deprecated and ignored.",
              call. = FALSE)
    else {
      new.given <- !is.na(argid(x, new))
      if (new.given)
        warning("Deprecated argument '", old, "' ignored as ",
                "'", new, "' is also provided, see help(meta).",
                call. = FALSE)
      else
        warning("Use argument '", new, "' instead of '",
                old, "' (deprecated), see help(meta).",
                call. = FALSE)
    }
  }
  #
  invisible(depr)
}

chkglmm <- function(sm, method.tau, method.random.ci, method.predict,
                    adhoc.hakn.ci, adhoc.hakn.pi,
                    sm.allowed) {
  
  if (!(sm %in% sm.allowed))
    stop("Generalised linear mixed models only possible with ",
         "argument 'sm = \"", paste0(sm.allowed, collapse = ", "), "\"'.",
         call. = FALSE)
  #
  if (method.tau != "ML")
    stop("Generalised linear mixed models only possible with ",
         "argument 'method.tau = \"ML\"'.",
         call. = FALSE)
  #
  if (any(method.random.ci == "KR"))
    stop("Kenward-Roger method for random effects meta-analysis not ",
         "available for GLMMs.",
         call. = FALSE)
  #
  if (any(method.random.ci %in% c("CR0", "CR1", "CR2")))
    stop("Cluster-robust variance estimation method not available for GLMMs.",
         call. = FALSE)
  #
  if (any(method.random.ci == "HK" & adhoc.hakn.ci != ""))
    stop("Hartung-Knapp method with ad hoc correction not ",
         "available for GLMMs.",
         call. = FALSE)
  #
  if (any(method.predict == "KR"))
    stop("Kenward-Roger method for prediction interval not ",
         "available for GLMMs.",
         call. = FALSE)
  #
  if (any(method.predict == "NNF"))
    stop("Bootstrap method for prediction interval not ",
         "available for GLMMs.",
         call. = FALSE)
  #
  if (any(method.predict == "HK")) 
    stop("Hartung-Knapp method for prediction interval not ",
         "available for GLMMs; use 'method.predict = \"V\".",
         call. = FALSE)
  
  return(invisible(NULL))
}

chkmlm <- function(method.tau, missing.method.tau,
                   method.predict,
                   method = "Inverse", missing.method = FALSE) {
  
  if (method != "Inverse" & !missing.method)
    warning("Inverse variance method used in three-level model.",
            call. = FALSE)
  #
  if (!(method.tau %in% c("REML", "ML")) & !missing.method.tau)
    warning("For three-level model, argument 'method.tau' set to ",
            "\"REML\".",
            call. = FALSE)
  #
  if (any(!(method.predict %in% c("V", "HTS", "S"))))
    stop("Available prediction interval methods for ",
         "three-level models: \"V\", \"HTS\", \"S\".",
         call. = FALSE)
  #
  return(invisible(NULL))
}

chklrp <- function(sm, method.tau, method.random.ci, method.predict,
                   adhoc.hakn.ci, adhoc.hakn.pi,
                   sm.allowed) {
  
  if (!(sm %in% sm.allowed))
    stop("Penalised logistic regression only possible with ",
         "argument 'sm = \"", paste0(sm.allowed, collapse = ", "), "\"'.",
         call. = FALSE)
  #
  if (any(method.random.ci == "KR"))
    stop("Kenward-Roger method for random effects meta-analysis not ",
         "available for penalised logistic regression.",
         call. = FALSE)
  #
  if (any(method.random.ci %in% c("CR0", "CR1", "CR2")))
    stop("Cluster-robust variance estimation method not available for",
         "penalised logistic regression.",
         call. = FALSE)
  #
  if (any(method.random.ci == "HK" & adhoc.hakn.ci != ""))
    stop("Hartung-Knapp method with ad hoc correction not ",
         "available for penalised logistic regression.",
         call. = FALSE)
  #
  if (any(method.predict == "KR"))
    stop("Kenward-Roger method for prediction interval not ",
         "available for penalised logistic regression.",
         call. = FALSE)
  #
  if (any(method.predict == "NNF"))
    stop("Bootstrap method for prediction interval not ",
         "available for penalised logistic regression.",
         call. = FALSE)
  #
  if (any(method.predict == "HK")) 
    stop("Hartung-Knapp method for prediction interval not ",
         "available for penalised logistic regression; use ",
         "'method.predict = \"V\".",
         call. = FALSE)
  
  return(invisible(NULL))
}

chksuitable <- function(x, method,
                        classes =
                          c("metacum", "metainf",
                            "netpairwise"),
                        addtext = NULL,
                        check.mlm = TRUE,
                        stop = TRUE,
                        status = "suitable") {
  if (missing(addtext)) {
    addtext <- rep("", length(classes))
    addtext[classes == "netpairwise"] <-
      " without argument 'separate = TRUE'"
  }
  #
  func <- if (stop) base::stop else base::warning
  #
  for (i in seq_along(classes)) {
    if (inherits(x, classes[i])) {
      do.call(func,
              list(paste0(method, " not ", status, " for an object of class \"",
                          classes[i], "\"", addtext[i], "."),
                   call. = FALSE))
      #
      return(FALSE)
    }
  }
  #
  if (check.mlm) {
    if (!is.null(x$three.level) && any(x$three.level)) {
      do.call(func,
              list(paste(method, "not implemented for three-level model."),
                   call. = FALSE))
      #
      return(FALSE)
    }
  }
  #
  return(TRUE)
}

chkfontface <- function(x, length = 1, name = NULL) {
  if (is.null(x))
    return(invisible(NULL))
  #
  if (is.null(name))
    name <- deparse(substitute(x))
  #
  values <- c("plain", "bold", "italic", "oblique", "bold.italic")
  #
  if (length && length(x) != length)
    stop("Argument '", name, "' must be a font face of length ", length, ".",
         call. = FALSE)
  #
  if (!(is.character(x) || is.numeric(x)))
    stop("Argument '", name, "' must be a character or numeric font face.",
         call. = FALSE)
  #
  if (anyNA(x))
    stop("Argument '", name, "' must not contain missing values.",
         call. = FALSE)
  #
  if (is.character(x) && any(!(x %in% values)))
    stop("Argument '", name, "' must be one of ",
         paste0('"', values, '"', collapse = ", "), ".",
         call. = FALSE)
  #
  if (is.numeric(x) && any(!(x %in% 1:4)))
    stop("Argument '", name, "' must be 1, 2, 3, or 4.",
         call. = FALSE)
  #
  invisible(NULL)
}

chkfontface_list <- function(x, length = 1) {
  name <- deparse(substitute(x))
  #
  for (i in names(x))
    chkfontface(x[[i]],
                length = length,
                name = paste0(name, ".", i))
}
