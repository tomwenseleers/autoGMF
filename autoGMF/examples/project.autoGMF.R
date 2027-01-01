library(autoGMF)

# Train reference NMF atlas and project new query samples onto frozen loadings V
set.seed(7)
U_tr <- matrix(rexp(60 * 3), 60, 3)
V_true <- matrix(rexp(40 * 3), 40, 3)
rownames(V_true) <- paste0("Gene_", seq_len(40))
Y_tr <- tcrossprod(U_tr, V_true) + matrix(rnorm(60 * 40, sd = 0.25), 60, 40)
Y_tr <- pmax(Y_tr, 0)
colnames(Y_tr) <- rownames(V_true)

fit <- gmf(Y_tr, family = gaussian(), nonnegative = TRUE, max_rank = 4L, ncores = 2L)

# New query samples with 10% missing values (NA)
U_new_true <- matrix(rexp(15 * 3), 15, 3)
Y_new <- pmax(tcrossprod(U_new_true, V_true) + matrix(rnorm(15 * 40, sd = 0.25), 15, 40), 0)
colnames(Y_new) <- rownames(V_true)
Y_new[sample(length(Y_new), 40L)] <- NA_real_

proj <- project(fit, Y_new, ncores = 2L)
cat("Projected score dimensions:", dim(proj$U), "\n")
# Equivalent predict() shorthand:
scores <- predict(fit, newdata = Y_new, type = "scores", ncores = 2L)
cat("Max score diff:", max(abs(proj$U - scores)), "\n")
