#' Meta-regression
#' 
#' @description
#' Meta-regression for objects of class \code{meta}. This is a wrapper
#' function for the R functions \code{\link[metafor]{rma.uni}},
#' \code{\link[metafor]{rma.glmm}}, and \code{\link[metafor]{rma.mv}} in the R
#' package \bold{metafor} (Viechtbauer 2010).
#' 
#' @details
#' This R function is a wrapper function for R functions
#' \code{\link[metafor]{rma.uni}}, \code{\link[metafor]{rma.glmm}}, and
#' \code{\link[metafor]{rma.mv}} in the R package \bold{metafor}
#' (Viechtbauer 2010).
#' 
#' If argument \code{method.random.ci} is a vector, only the first element is
#' considered as the R functions in \bold{metafor} expect a single method.
#' 
#' Note, results are not back-transformed in printouts of
#' meta-analyses using summary measures with transformations, e.g.,
#' log risk ratios are printed instead of the risk ratio if argument
#' \code{sm = "RR"} and logit transformed proportions are printed if
#' argument \code{sm = "PLOGIT"}.
#' 
#' Argument '\dots{}' can be used to pass additional arguments to R
#' functions \code{\link[metafor]{rma.uni}}, \code{\link[metafor]{rma.glmm}},
#' and \code{\link[metafor]{rma.mv}}. For example, argument
#' \code{control} to provide a list of control values for the
#' iterative estimation algorithm. See help page of R functions
#' \code{\link[metafor]{rma.uni}}, \code{\link[metafor]{rma.glmm}}, and
#' \code{\link[metafor]{rma.mv}}, for more details.
#' 
#' For inverse-variance meta-regression, inestimable study results are
#' omitted before fitting. An additional \code{subset} argument passed
#' through \code{...} refers to the rows passed to \pkg{metafor}, after
#' applying the meta-analysis subset, exclusions, and estimability check.
#'
#' @param x An object of class \code{meta}.
#' @param formula Either a character string or a formula object.
#' @param method.tau A character string indicating which method is
#'   used to estimate the between-study variance tau-squared. Either
#'   \code{"FE"}, \code{"DL"}, \code{"REML"}, \code{"ML"},
#'   \code{"HS"}, \code{"SJ"}, \code{"HE"}, or \code{"EB"}, can be
#'   abbreviated.
#' @param method.random.ci A character string indicating which method
#'   is used to calculate the confidence interval and test statistic for
#'   the random effects estimate (see \code{\link{meta-package}}).
#' @param level.ma The level used to calculate confidence intervals
#'   for parameter estimates in the meta-regression model.
#' @param intercept A logical indicating whether an intercept should
#'   be included in the meta-regression model.
#' @param hakn Deprecated argument (replaced by 'method.random.ci').
#' @param \dots Additional arguments passed to R function
#'   \code{\link[metafor]{rma.uni}}, \code{\link[metafor]{rma.glmm}}, and
#'   \code{\link[metafor]{rma.mv}}.
#' 
#' @return
#' An object of class \code{c("metareg", "rma")}. Please
#' look at the help pages of R functions \code{\link[metafor]{rma.uni}},
#' \code{\link[metafor]{rma.glmm}}, and \code{\link[metafor]{rma.mv}}
#' for more details on the output from these functions.
#' 
#' In addition, a list \code{.meta} is added to the output containing
#' the following components:
#' \item{x, formula, method.tau, method.random.ci, hakn, level.ma, intercept}{As
#'   defined above.}
#' \item{dots}{Information provided in argument '\dots{}'.}
#' \item{selected}{Logical vector identifying the studies passed to the
#' regression function, in the order stored in \code{x}.}
#' \item{call}{Function call.}
#' \item{version}{Version of R package \bold{meta} used to create
#'   object.}
#' \item{version.metafor}{Version of R package \bold{metafor} used to
#'   create object.}
#' 
#' @author Guido Schwarzer \email{guido.schwarzer@@uniklinik-freiburg.de}
#' 
#' @seealso \code{\link{bubble}}, \code{\link{summary.meta}},
#'   \code{\link{metagen}}
#' 
#' @references
#' Viechtbauer W (2010):
#' Conducting Meta-Analyses in R with the Metafor Package.
#' \emph{Journal of Statistical Software},
#' \bold{36}, 1--48
#' 
#' @keywords models regression
#' 
#' @examples
#' data(Fleiss1993cont)
#' # Add some (fictitious) grouping variables:
#' Fleiss1993cont$age <- c(55, 65, 55, 65, 55)
#' Fleiss1993cont$region <- c("Europe", "Europe", "Asia", "Asia", "Europe")
#' 
#' ma1 <- metacont(n.psyc, mean.psyc, sd.psyc, n.cont, mean.cont, sd.cont,
#'   data = Fleiss1993cont, sm = "SMD")
#' \dontrun{
#' # Warning as no information on covariate is available
#' #
#' metareg(ma1)
#' }
#' 
#' # Do meta-regression for covariate region
#' #
#' ma2 <- update(ma1, subgroup = region, tau.common = TRUE, common = FALSE)
#' metareg(ma2)
#' 
#' # Same result for
#' # - tau-squared
#' # - test of heterogeneity
#' # - test for subgroup differences
#' # (as argument 'tau.common' was used to create ma2)
#' #
#' ma2
#' metareg(ma2, intercept = FALSE)
#' metareg(ma1, region)
#' 
#' # Different result for
#' # - tau-squared
#' # - test of heterogeneity
#' # - test for subgroup differences
#' # (as argument 'tau.common' is - by default - FALSE)
#' #
#' ma3 <- update(ma1, subgroup = region)
#' ma3
#' 
#' # Generate bubble plot
#' #
#' bubble(metareg(ma2))
#' 
#' # Do meta-regression with two covariates
#' #
#' metareg(ma3, region + age)
#' 
#' # Do same meta-regressions using formula notation
#' #
#' metareg(ma1, ~ region)
#' metareg(ma3, ~ region + age)
#' 
#' # Print intermediate results for iterative estimation algorithm;
#' # furthermore print results with three digits.
#' #
#' metareg(ma3, region, control = list(verbose = TRUE), digits = 3)
#' 
#' @rdname metareg
#' @method metareg meta
#' @export

metareg.meta <- function(x, formula, method.tau = x$method.tau,
                         method.random.ci = x$method.random.ci,
                         level.ma = x$level.ma, intercept = TRUE,
                         hakn = method.random.ci == "HK",
                         ...) {

  if ("data" %in% names(list(...))) {
    warning("Please note, argument 'data' has been renamed to 'x' ",
            "in version 3.0-0 of R package meta ",
            "(see help page of R function metareg). ",
            "No meta-regression conducted.")
    return(invisible(NULL))
  }

  if (is.call(x)) {
    warning("Please note, first two arguments of R function metareg ",
            "have been interchanged in version 3.0-0 of R package meta. ",
            "No meta-regression conducted.")
    return(invisible(NULL))
  }


  #
  #
  # (1) Check for meta object
  #
  #
  chkclass(x, "meta")
  chksuitable(x, "Meta-regression", c("metamerge", "netpairwise"),
               check.mlm = FALSE)
  #
  missing.method.random.ci <- missing(method.random.ci)
  #
  x <- updateversion(x)
  #
  if (x$method == "GLMM") {
    selected <- rep(TRUE, length(x$TE))
    #
    if (!is.null(x$exclude))
      selected <- selected & !x$exclude
  }
  else
    selected <- estimable(x, "Meta-regression: ")
  
  
  #
  # Assignments
  #
  TE <- x$TE
  seTE <- x$seTE
  method <- x$method
  CRs <- c("CR0", "CR1", "CR2")
  #
  model.glmm <- x$model.glmm
  #
  metabin <- inherits(x, "metabin")
  metainc <- inherits(x, "metainc")
  metaprop <- inherits(x, "metaprop")
  metarate <- inherits(x, "metarate")
  #
  if (metabin) {
    if (x$method == "LRP")
      stop("Meta-regression not implemented for penalised logistic regression.",
           call. = FALSE)
    #
    event.e <- x$event.e
    n.e <- x$n.e
    event.c <- x$event.c
    n.c <- x$n.c
  }
  else if (metainc) {
    event.e <- x$event.e
    time.e <- x$time.e
    event.c <- x$event.c
    time.c <- x$time.c
  }
  else if (metaprop) {
    event <- x$event
    n <- x$n
  }
  else if (metarate) {
    event <- x$event
    time <- x$time
  }
  
  
  if (missing(formula)) {
    if (isCol(x$data, ".subgroup"))
      if (intercept)
        formula <- as.call(~ .subgroup)
      else
        formula <- as.call(~ .subgroup - 1)
    else {
      warning("No meta-regression conducted as argument 'formula' ",
              "is missing and no information is provided on subgroup ",
              "variable, i.e. list element 'subgroup' in meta-analysis object ",
              "'x' (see help page of R function metareg).")
      return(invisible(NULL))
    }
  }
  else {
    as.char <-
      try(is.character(formula) || is.numeric(formula) ||
          is.function(formula), silent = TRUE)
    #
    if (inherits(as.char, "try-error"))
      formula.text <- deparse(substitute(formula))
    else {
      if ((as.char & length(formula) != 1) ||
          is.function(formula))
        formula.text <- paste("~", deparse(substitute(formula)))
      else
        formula.text <- deparse(formula)
    }
    #
    formula.text <- paste(formula.text, collapse = " ")
    #
    formula.text <- gsub("~", "", formula.text)
    formula.text <- gsub("\\\"", "", formula.text)
    formula.text <- gsub("\\\'", "", formula.text)
    #
    nulldata <- is.null(x$data)
    #
    for (i in as.vector(sapply(strsplit(formula.text, "+", fixed = TRUE),
                               trimws, which = "both"))) {
      if (".GlobalEnv" %in% find(i)) {
        if (nulldata) {
          if (is.null(x$data)) {
            x$data <- data.frame(first = .GlobalEnv[[i]])
            names(x$data) <- i
          }
          else
            x$data[[i]] <- .GlobalEnv[[i]]
        }
        else {
          if (isCol(x$data, i))
            warning("R object '", i, "' found in .GlobalEnv used in ",
                    "meta-regression instead of data from ",
                    "meta-analysis object.")
          x$data[[i]] <- .GlobalEnv[[i]]
        }
      }
    }
    #
    if (!intercept)
      formula.text <- paste0(formula.text, " - 1")
    #
    formula <- as.formula(paste("~", formula.text))
  }
  
  
  if (is.null(method.tau))
    method.tau <- "DL"
  #
  method.tau <- setchar(method.tau, c(gs("meth4tau"), "FE"), length = 1)
  #
  method.random.ci <-
    deprecated2(method.random.ci, missing.method.random.ci,
                hakn, missing(hakn))
  #
  if (is.logical(method.random.ci))
    if (method.random.ci)
      method.random.ci <- "HK"
    else
      method.random.ci <- "classic"
  #
  method.random.ci <- setchar(method.random.ci, gs("meth4random.ci"))
  #
  if (length(method.random.ci) > 1) {
    warning("Only first element of argument 'method.random.ci' considered ",
            "in meta-regression.",
            call. = FALSE)
    method.random.ci <- method.random.ci[1]
  }
  #
  if (method.random.ci == "CR2")
    is_installed_package("clubSandwich", argument = "method.random.ci",
                         value = "CR2")
  hakn <- method.random.ci == "HK"
  #
  chklogical(hakn)
  #
  if (method == "GLMM" && method.random.ci %in% CRs)
    stop("Methods 'CR0', 'CR1', and 'CR2' not available for ",
         "generalized linear mixed models.",
         call. = FALSE)
  #
  chklevel(level.ma)
  chklogical(intercept)

  if (is.null(x$data)) {
    warning("Necessary data not available. Please, recreate meta-analysis ",
            "object without option 'keepdata = FALSE'.")
    return(invisible(NULL))
  }


  #
  # Use subset of studies in meta-regression
  #
  if (!is.null(x$subset))
    dataset <- x$data[x$subset, ]
  else
    dataset <- x$data


  #
  # Exclude studies from meta-regression
  #
  dataset <- dataset[selected, , drop = FALSE]
  #
  three.level <- method != "GLMM" && !is.null(x[["cluster"]]) &&
    anyDuplicated(x[["cluster"]][selected]) > 0L

  #
  # Argument test in rma.uni(), rma.glmm() and rma.mv()
  #
  test <- ifelse(!hakn, "z",
                 ifelse(method == "GLMM" | three.level, "t", "knha"))

  #
  # Covariate 'x' makes problems without removing meta-analysis object x
  #
  ..x <- x
  rm(x)
  #
  warn.FE <- paste("Fallback to common effect model (argument",
                   "method.tau = \"FE\") due to small number of studies.")
  #
  if (method != "GLMM") {
    #
    # Three-level model
    #
    if (three.level) {
      #
      dataset$.idx <- seq_len(nrow(dataset))
      #
      res <-
        runNN(rma.mv,
              list(yi = TE[selected],
                   V = vcalc(vi = seTE[selected]^2,
                             cluster = dataset$.cluster, obs = dataset$.idx,
                             rho = replaceNULL(..x[["rho"]], 0)),
                   data = dataset,
                   mods = formula, method = method.tau,
                   random = as.call(~ 1 | .cluster / .idx),
                   test = test, level = 100 * level.ma,
                   ...))
      #
      if (method.random.ci %in% CRs)
        res <-
          suppressPackageStartupMessages(
            robust(res, cluster = dataset$.cluster,
                   adjust = method.random.ci != "CR0",
                   clubSandwich = method.random.ci == "CR2"))
    }
    else {
      res <-
        runNN(rma.uni,
              list(yi = TE[selected], sei = seTE[selected],
                   data = dataset,
                   mods = formula, method = method.tau,
                   test = test, level = 100 * level.ma,
                   ...))
      #
      if (method.random.ci %in% CRs)
        res <-
        suppressPackageStartupMessages(
          robust(res, cluster = dataset$.studlab,
                 adjust = method.random.ci != "CR0",
                 clubSandwich = method.random.ci == "CR2"))
    }
  }
  else {
    if (metabin) {
      if (sum(selected) > 2)
        res <-
          runNN(rma.glmm,
                list(ai = event.e[selected], n1i = n.e[selected],
                     ci = event.c[selected], n2i = n.c[selected],
                     data = dataset,
                     mods = formula, method = method.tau,
                     test = test, level = 100 * level.ma,
                     measure = "OR", model = model.glmm,
                     ...))
      else {
        if (method.tau != "FE")
          warning(warn.FE)
        res <-
          runNN(rma.glmm,
                list(ai = event.e[selected], n1i = n.e[selected],
                     ci = event.c[selected], n2i = n.c[selected],
                     data = dataset,
                     mods = formula, method = "FE",
                     test = test, level = 100 * level.ma,
                     measure = "OR", model = model.glmm,
                     ...))
      }
    }
    else if (metainc) {
      if (sum(selected) > 2)
        res <-
          runNN(rma.glmm,
                list(x1i = event.e[selected], t1i = time.e[selected],
                     x2i = event.c[selected], t2i = time.c[selected],
                     data = dataset,
                     mods = formula, method = method.tau,
                     test = test, level = 100 * level.ma,
                     measure = "IRR", model = model.glmm,
                     ...))
      else {
        if (method.tau != "FE")
          warning(warn.FE)
        res <-
          runNN(rma.glmm,
                list(x1i = event.e[selected], t1i = time.e[selected],
                     x2i = event.c[selected], t2i = time.c[selected],
                     data = dataset,
                     mods = formula, method = "FE",
                     test = test, level = 100 * level.ma,
                     measure = "IRR", model = model.glmm,
                     ...))
      }
    }
    else if (metaprop) {
      if (sum(selected) > 2)
        res <-
          runNN(rma.glmm,
                list(xi = event[selected], ni = n[selected],
                      data = dataset,
                     mods = formula, method = method.tau,
                     test = test, level = 100 * level.ma,
                     measure = "PLO",
                     ...))
      else {
        if (method.tau != "FE")
          warning(warn.FE)
        res <-
          runNN(rma.glmm,
                 list(xi = event[selected], ni = n[selected],
                      data = dataset,
                      mods = formula, method = "FE",
                      test = test, level = 100 * level.ma,
                      measure = "PLO",
                      ...))
      }
    }
    else if (metarate) {
      if (sum(selected) > 2)
        res <-
          runNN(rma.glmm,
                list(xi = event[selected], ti = time[selected],
                     data = dataset,
                     mods = formula, method = method.tau,
                     test = test, level = 100 * level.ma,
                     measure = "IRLN",
                     ...))
      else {
        if (method.tau != "FE")
          warning(warn.FE)
        res <-
          runNN(rma.glmm,
                list(xi = event[selected], ti = time[selected],
                     data = dataset,
                     mods = formula, method = "FE",
                     test = test, level = 100 * level.ma,
                     measure = "IRLN",
                     ...))
      }
    }
  }
  
  
  res$.meta <- list(x = ..x,
                    selected = selected,
                    formula = formula,
                    method.tau = method.tau,
                    method.random.ci = method.random.ci,
                    hakn = hakn,
                    level.ma = level.ma,
                    level.predict = ..x$level.predict,
                    intercept = intercept,
                    dots = list(...),
                    call = match.call(),
                    version = packageDescription("meta")$Version,
                    version.metafor = packageDescription("metafor")$Version)
  
  class(res) <- c("metareg", class(res))
  res$call <- NULL
  
  res
}





#' @rdname metareg
#' @export metareg

metareg <- function(x, ...) 
  UseMethod("metareg")





#' @rdname metareg
#' @method metareg default
#' @export

metareg.default <- function(x, ...)
  stop("Meta-regression not available for an object of class '",
       class(x)[1], "'.",
       call. = FALSE)
