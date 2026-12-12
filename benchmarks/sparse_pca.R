# Sparse PCA vs. dense SVD phase-transition benchmark under the sparse spiked
# covariance model (n = 96, p = 960, k0 = 3 disjoint 12-variable spikes).
# Compare both sides of the asymptotic dense separation point (c = 1) using
# bestrankGMF(..., sparse = "loadings", center = TRUE).
library(bestrankGMF)

run_sparse_pca <- function(reps = 20L, n = 96L, p = 960L,
                            levels = c(0, 0.5, 0.8, 1.0, 1.3, 1.8, 2.4, 4.0),
                            seed_base = 710000L, loading_check = FALSE) {
  V0 <- matrix(0, p, 3L)
  for (h in 1:3) V0[(1:12) + (h - 1L) * 12L, h] <- rep(c(1, -1), 6L) / sqrt(12)
  true_supp <- 1:36

  out <- list()
  for (lev in levels) {
    k0 <- if (lev == 0) 0L else 3L
    for (r in seq_len(reps)) {
      set.seed(seed_base + round(lev * 100) * 100L + r)
      U0 <- matrix(rnorm(n * 3L), n, 3L)
      Fmat <- if (k0 == 0L) matrix(0, n, p) else sqrt(lev * sqrt(p / n)) * tcrossprod(U0, V0)
      mu_col <- rnorm(p, sd = 0.5)
      Y <- rep(mu_col, each = n) + Fmat + matrix(rnorm(n * p), n, p)
      F_cent <- sweep(Fmat, 2L, colMeans(Fmat))

      eval_fit <- function(name, expr) {
        t0 <- proc.time()[3]
        fit <- eval(expr)
        sec <- proc.time()[3] - t0
        # Evaluate reconstructed signal after removing column means
        Fhat <- if (fit$k > 0L) tcrossprod(fit$U, fit$V) else matrix(0, n, p)
        Fhat <- sweep(Fhat, 2L, colMeans(Fhat))
        loss <- sum((Fhat - F_cent)^2) / (n + p)
        if (k0 > 0L && fit$k > 0L) {
          if (grepl("^spca_", name)) {
            sel <- which(rowSums(fit$V != 0) > 0)
          } else {
            # Top-36 variables by squared loading norm for dense SVD
            sel <- order(rowSums(fit$V^2), decreasing = TRUE)[seq_len(36L)]
          }
          tp <- length(intersect(sel, true_supp))
          prec <- if (length(sel) > 0L) tp / length(sel) else 0
          rec <- tp / length(true_supp)
          f1 <- if (prec + rec > 0) 2 * prec * rec / (prec + rec) else 0
        } else {
          prec <- rec <- f1 <- if (k0 == 0L) NA_real_ else 0
        }
        if (loading_check && grepl("^spca_", name) && k0 > 0) {
          # One-to-one matching of loading vectors. A missed term contributes
          # zero to the cosine and Jaccard averages; signs are immaterial.
          cost <- J <- matrix(0,max(k0,fit$k),max(k0,fit$k))
          if(fit$k > 0L) {
            v <- sweep(fit$V,2,sqrt(colSums(fit$V^2)),"/")
            cost[1:3,seq_len(fit$k)] <- abs(crossprod(V0,v))
            I <- crossprod(1*(V0!=0),1*(v!=0))
            J[1:3,seq_len(fit$k)] <- I/(outer(colSums(V0!=0),colSums(v!=0),"+")-I)
          }
          idx <- cbind(1:3,as.integer(clue::solve_LSAP(cost,maximum=TRUE))[1:3])
          return(data.frame(p,level=lev,rep=r,method=name,k=fit$k,
                            cosine=mean(cost[idx]),min_cosine=min(cost[idx]),
                            Jaccard=mean(J[idx]),exact_masks=sum(J[idx]==1)))
        }
        data.frame(
          level = lev, rep = r, method = name, truth = k0, k = fit$k,
          exact = as.integer(fit$k == k0), loss = loss,
          precision = prec, recall = rec, f1 = f1, seconds = unname(sec)
        )
      }

      out[[length(out) + 1L]] <- eval_fit("svd_prediction",
        quote(bestrankGMF(Y, center = TRUE, dispersion = 1, ic = "prediction", max_rank = 8L)))
      out[[length(out) + 1L]] <- eval_fit("svd_simulated",
        quote(bestrankGMF(Y, center = TRUE, dispersion = 1, ic = "support", null_draws = 199L, max_rank = 8L)))
      out[[length(out) + 1L]] <- eval_fit("spca_prediction",
        quote(bestrankGMF(Y, sparse = "loadings", center = TRUE, dispersion = 1, ic = "prediction", max_rank = 8L)))
      out[[length(out) + 1L]] <- eval_fit("spca_support",
        quote(bestrankGMF(Y, sparse = "loadings", center = TRUE, dispersion = 1, ic = "support", max_rank = 8L)))
    }
  }
  if (loading_check) out <- Filter(function(x) 'cosine' %in% names(x),out)
  do.call(rbind, out)
}

if (sys.nframe() == 0L) {
  dir.create("runs/results", recursive = TRUE, showWarnings = FALSE)
  res <- run_sparse_pca(reps = 20L)
  write.csv(res, "runs/results/sparse_pca.csv", row.names = FALSE)
  agg <- aggregate(res[c('exact','f1','loss','seconds')], res[c('method','level')],
                   mean, na.rm = TRUE)
  print(agg)
}
