#' Set, read and remove the data of the analysis
#'
#' \code{Initialize} checks the data and keeps them for the other functions of the package; \code{GetData} and \code{GetDim} return
#' them and their size; \code{Cleanup} removes them.
#'
#' @param features numeric matrix (or data frame of numeric columns) of covariates, one row per subject, without missing values.
#'   Categorical variables are coded before, for example with \code{\link{make_Dummy}}.
#' @param x numeric vector of times to the event or to censoring, not negative.
#' @param delta1,delta2 vectors of 0 and 1: 1 for a subject with the first or the second event. A subject with 0 in both is censored;
#'   1 in both is an error.
#' @param h not used. It was the step of the numerical derivatives of earlier versions; the derivatives are now exact.
#' @return \code{Initialize} and \code{Cleanup} return \code{NULL} invisibly. \code{GetData} returns a list with \code{features},
#'   \code{timee}, \code{delta1} and \code{delta2}. \code{GetDim} returns a list with the number of subjects, \code{Nsamp}, and of
#'   covariates, \code{Nfeature}.
#' @examples
#' with(sim_risks, Initialize(cbind(treatment, age), time, cause == 1, cause == 2))
#' GetDim()
#' str(GetData())
#' Cleanup()
#' @export
Initialize <- function(features, x, delta1, delta2, h = 1e-5) {
  .state$data <- .make_data(features, x, delta1, delta2)
  invisible(NULL)
}
#' @rdname Initialize
#' @export
GetData <- function() {
  d <- .data_now()
  list(features = d$features, timee = d$time, delta1 = d$delta1, delta2 = d$delta2)
}
#' @rdname Initialize
#' @export
GetDim <- function() {
  d <- .data_now()
  list(Nsamp = nrow(d$features), Nfeature = ncol(d$features))
}
#' @rdname Initialize
#' @export
Cleanup <- function() {
  .state$data <- NULL
  invisible(NULL)
}

#' Indicator variables of categorical columns
#'
#' Replaces categorical columns of a data frame by 0/1 columns, one for each level except the reference level.
#'
#' @param Data data frame.
#' @param features names of the categorical columns.
#' @param reff reference level: \code{"first"} or \code{"last"} level of the factor. The levels of a column that is not a factor are
#'   sorted.
#' @return A list with \code{New_Data}, the data frame in which each column \code{name} of \code{features} is replaced by columns
#'   \code{name:i} for level number \code{i} (missing values stay missing), and \code{Original_Data}, the data frame given.
#' @examples
#' d <- data.frame(id = 1:4, stage = c("I", "II", "III", "II"))
#' make_Dummy(d, "stage")$New_Data
#' @export
make_Dummy <- function(Data, features, reff = c("first", "last")) {
  if (!is.data.frame(Data)) stop("Data must be a data frame", call. = FALSE)
  if (!is.character(features) || !length(features)) stop("features must be a character vector of column names", call. = FALSE)
  absent <- setdiff(features, names(Data))
  if (length(absent)) stop("features: no column ", paste(absent, collapse = ", "), " in Data", call. = FALSE)
  reff <- match.arg(reff)
  new <- Data[setdiff(names(Data), features)]
  for (name in unique(features)) {
    f <- as.factor(Data[[name]])
    k <- nlevels(f)
    if (k < 2L) stop("features: column ", name, " has fewer than two levels", call. = FALSE)
    for (i in setdiff(seq_len(k), if (reff == "first") 1L else k)) new[[paste(name, i, sep = ":")]] <- as.numeric(as.integer(f) == i)
  }
  list(New_Data = new, Original_Data = Data)
}

#' Matrix filled with one value
#'
#' @param n,m numbers of rows and columns.
#' @param value number in every cell.
#' @return A numeric matrix.
#' @examples
#' makeMat(2, 3, 5)
#' @export
makeMat <- function(n, m, value) {
  whole <- function(a) is.numeric(a) && length(a) == 1L && is.finite(a) && a >= 0 && a == round(a)
  if (!whole(n) || !whole(m)) stop("n and m must be whole numbers that are not negative", call. = FALSE)
  if (!is.numeric(value) || length(value) != 1L) stop("value must be one number", call. = FALSE)
  matrix(as.double(value), n, m)
}
