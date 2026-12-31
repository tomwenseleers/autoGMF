#' Extract CLR-Centred Log-Ratio Loadings from a Fitted GMF
#'
#' Centres each column of the loading matrix \code{fit$V} to zero sum
#' (\eqn{\sum_{j=1}^p \tilde{v}_{jd} = 0}), yielding strict centred log-ratio
#' (CLR) contrasts on the link scale. For log-link models fitted with
#' \code{row_intercept = TRUE} and dense loadings, \code{fit$V} is already
#' orthogonal to \eqn{\mathbf{1}_p}; this helper guarantees exact zero-sum
#' contrasts even under sparsity or without row intercepts.
#'
#' @param object A fitted \code{autoGMF} object.
#' @param shrink Logical; use optimally shrunk factors when available.
#' @return A numeric matrix of CLR-centred loadings (\eqn{p \times k}) with
#'   column sums equal to zero.
#' @seealso \code{\link{fitted_compositions}}, \code{\link{coda_transform}},
#'   \code{\link{ordplot}}
#' @example examples/clr_loadings.R
#' @export
clr_loadings <- function(object, shrink = FALSE) {
  stopifnot(inherits(object, "autoGMF"))
  V <- if (isTRUE(shrink) && !is.null(object$shrunken)) object$shrunken$V else object$V
  V <- as.matrix(V)
  if (!ncol(V)) return(V)
  out <- sweep(V, 2L, colMeans(V), "-")
  rownames(out) <- rownames(object$V)
  colnames(out) <- paste0("Dim", seq_len(ncol(out)))
  out
}

#' Extract Fitted Simplex Compositions (Relative Abundances)
#'
#' Converts fitted nonnegative mean predictions from a \code{autoGMF} model
#' into row-normalised relative abundances
#' \eqn{\hat{\pi}_{ij} = \hat{\mu}_{ij} / \sum_{l=1}^p \hat{\mu}_{il}} on the
#' simplex \eqn{\Delta^{p-1}}. Under \code{family = poisson("log")} with
#' \code{row_intercept = TRUE, column_intercept = TRUE}, these are the fitted
#' multinomial probabilities obtained by normalising the current means.
#' Scaling a row of observed counts changes its weight in a refit.
#'
#' @param object A fitted \code{autoGMF} object with nonnegative mean
#'   predictions (such as Poisson, negative binomial, Gamma, or nonnegative
#'   models).
#' @param rows,cols Optional integer row and column indices.
#' @param shrink Logical; pass through to \code{\link{predict.autoGMF}}.
#' @return A numeric matrix of row-normalised compositions summing to 1 across
#'   each row.
#' @seealso \code{\link{clr_loadings}}, \code{\link{coda_transform}},
#'   \code{\link{gmf}}
#' @example examples/fitted_compositions.R
#' @export
fitted_compositions <- function(object, rows = NULL, cols = NULL, shrink = FALSE) {
  stopifnot(inherits(object, "autoGMF"))
  mu <- predict.autoGMF(object, rows = rows, cols = cols,
                            type = "response", shrink = shrink)
  if (any(mu < 0, na.rm = TRUE)) {
    stop("fitted_compositions() requires nonnegative mean predictions.")
  }
  rs <- rowSums(mu)
  rs[rs <= 0] <- 1
  out <- sweep(mu, 1L, rs, "/")
  if (is.null(rows) && !is.null(rownames(object$U))) rownames(out) <- rownames(object$U)
  if (is.null(cols) && !is.null(rownames(object$V))) colnames(out) <- rownames(object$V)
  out
}

#' Compositional Data Transformations (CLR, ILR, ALR, and Centered Arcsine Contrast)
#'
#' Dependency-free implementation of classical Aitchison log-ratio
#' transformations and the Centered Arcsine Contrast (CAC; Zhang et al., 2024)
#' for pre-closed continuous simplex data or benchmark comparisons against
#' pseudocount-free exponential-family GMF.
#'
#' @param y Nonnegative numeric matrix of counts or proportions
#'   (\eqn{n \times p}).
#' @param method One of \code{"clr"} (centred log-ratio), \code{"ilr"}
#'   (isometric log-ratio via orthonormal Helmert contrast matrix, returning
#'   \eqn{n \times (p-1)}), \code{"cac"} (Centered Arcsine Contrast:
#'   \eqn{\arcsin\sqrt{p_{ij}} - p^{-1}\sum_l \arcsin\sqrt{p_{il}}}; requires
#'   no pseudocount), or \code{"alr"} (additive log-ratio against column
#'   \code{ref}, returning \eqn{n \times (p-1)}).
#' @param pseudocount Nonnegative pseudocount added before log-ratio
#'   transformations when zeros are present (ignored for \code{"cac"}). Set to
#'   \code{0} for strictly positive compositions.
#' @param ref Integer reference column index for \code{"alr"} (default: last
#'   column).
#' @return A numeric matrix of transformed coordinates. For \code{"ilr"}, the
#'   orthonormal \eqn{p \times (p-1)} Helmert basis is attached as attribute
#'   \code{"basis"}.
#' @references
#' Aitchison, J. (1986). \emph{The Statistical Analysis of Compositional Data}.
#' Chapman & Hall.
#'
#' Zhang, Y., Schluter, J., Zhang, L., and Zhang, L. (2024). Review and revamp
#' of compositional data transformation: A new framework combining proportion
#' conversion and contrast transformation. \emph{Computational and Structural
#' Biotechnology Journal}, 23, 4195--4208.
#' @example examples/coda_transform.R
#' @export
coda_transform <- function(y, method = c("clr", "ilr", "cac", "alr"),
                           pseudocount = 0.5, ref = ncol(y)) {
  method <- match.arg(method)
  y <- as.matrix(y)
  storage.mode(y) <- "double"
  if (length(dim(y)) != 2L || ncol(y) < 2L) {
    stop("y must be a numeric matrix with at least 2 columns.")
  }
  if (any(!is.finite(y)) || any(y < 0)) {
    stop("y must contain finite nonnegative values.")
  }
  n <- nrow(y); p <- ncol(y)
  if (method == "cac") {
    rs <- rowSums(y)
    if (any(rs <= 0)) stop("Every row must have positive total for CAC.")
    P <- sweep(y, 1L, rs, "/")
    A <- asin(sqrt(pmin(pmax(P, 0), 1)))
    out <- sweep(A, 1L, rowMeans(A), "-")
    rownames(out) <- rownames(y)
    colnames(out) <- colnames(y)
    return(out)
  }
  if (!is.numeric(pseudocount) || length(pseudocount) != 1L || pseudocount < 0) {
    stop("pseudocount must be a single nonnegative number.")
  }
  Y_pos <- if (any(y == 0)) y + pseudocount else y
  if (any(Y_pos <= 0)) {
    stop("Zeros present in y: supply a positive pseudocount or use native Poisson/NB2 gmf().")
  }
  L <- log(Y_pos)
  if (method == "clr") {
    out <- sweep(L, 1L, rowMeans(L), "-")
    rownames(out) <- rownames(y)
    colnames(out) <- colnames(y)
    return(out)
  }
  if (method == "alr") {
    ref <- as.integer(ref)
    if (length(ref) != 1L || is.na(ref) || ref < 1L || ref > p) {
      stop("ref must be an integer column index between 1 and ncol(y).")
    }
    keep <- setdiff(seq_len(p), ref)
    out <- sweep(L[, keep, drop = FALSE], 1L, L[, ref], "-")
    rownames(out) <- rownames(y)
    if (!is.null(colnames(y))) colnames(out) <- paste0(colnames(y)[keep], "/", colnames(y)[ref])
    return(out)
  }
  # Isometric log-ratio (orthonormal Helmert contrast matrix H: p x (p-1))
  H <- matrix(0, nrow = p, ncol = p - 1L)
  for (j in seq_len(p - 1L)) {
    H[seq_len(j), j] <- 1 / sqrt(j * (j + 1))
    H[j + 1L, j] <- -j / sqrt(j * (j + 1))
  }
  CLR <- sweep(L, 1L, rowMeans(L), "-")
  out <- CLR %*% H
  rownames(out) <- rownames(y)
  colnames(out) <- paste0("ILR", seq_len(p - 1L))
  attr(out, "basis") <- H
  out
}
