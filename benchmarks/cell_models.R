library(bestrankGMF)

depth_fit <- function(x, model, cap = 16L, criterion = 'prediction', keep = NULL) {
  # Before subsetting genes, count all molecules in each library.
  lib <- rowSums(x)
  if (is.null(keep)) keep <- head(order(colSums(x), decreasing = TRUE),500L)
  y <- unname(x[,keep,drop=FALSE])
  stopifnot(all(lib > 0))
  mult <- model %in% c("P_log","NB_log")
  fam <- switch(model, P_log = poisson(), NB_log = gmf_nb(),
                P = poisson("identity"), NB = gmf_nb(link="identity"))
  set.seed(8)
  if (mult) {
    O <- matrix(log(lib), nrow(y), ncol(y))
    f <- bestrankGMF(y, family = fam, offset = O, center = TRUE,
                     ic = criterion, max_rank = cap)
  } else {
    # With free nonnegative scores and no intercept, row exposure can
    # equivalently be absorbed into the scores. Fit in count units.
    f <- bestrankGMF(y, family = fam, nonnegative = TRUE, intercept = FALSE,
                     offset = 1e-10, ic = criterion, max_rank = cap)
  }
  theta <- if(is.null(f$theta)) Inf else f$theta
  mu <- predict(f)
  stopifnot(all(is.finite(mu)), all(mu>0))
  obs <- data.frame(model, k=f$k, at_limit=f$k==cap, theta,
                    min_library=min(lib), max_library=max(lib),
                    pearson=mean((y-mu)^2/(mu+mu^2/theta)))
  # Scores in units of fitted molecules per original library molecule.
  ss <- if(!mult) sweep(f$U/lib, 2, colSums(f$V), "*")
  list(summary = obs, scores = ss, fit = f, keep = keep, size = lib)
}
