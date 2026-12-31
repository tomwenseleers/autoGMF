# Extracting exact zero-sum Aitchison CLR loadings from a microbiome count GMF
set.seed(33)
n <- 50; p <- 16
taxa <- c("Bacteroides", "Prevotella", "Faecalibacterium", "Roseburia",
          "Ruminococcus", "Akkermansia", "Bifidobacterium", "Blautia",
          "Alistipes", "Parabacteroides", "Coprococcus", "Dorea",
          "Dialister", "Veillonella", "Lactobacillus", "Enterococcus")
u1 <- rep(c(-1.3, 1.3), each = n / 2) + rnorm(n, 0, 0.35)
u2 <- rnorm(n, 0, 0.7)
v1 <- seq(-1.0, 1.0, length.out = p)
v2 <- sin(seq(0, 2 * pi, length.out = p)) * 0.7
depth <- rnorm(n, 0, 0.6)
eta <- outer(depth, rep(1, p)) + outer(rep(1, n), runif(p, 1.0, 2.5)) +
  outer(u1, v1) + outer(u2, v2)
Y_gut <- matrix(rpois(n * p, exp(eta)), n, p,
                dimnames = list(paste0("Donor", seq_len(n)), taxa))

fit <- gmf(Y_gut, family = poisson("log"),
           row_intercept = TRUE, column_intercept = TRUE,
           max_rank = 4L, ncores = 1L)

V_clr <- clr_loadings(fit)
# Verify exact zero-sum CLR gauge across taxa on every axis
round(colSums(V_clr), 10)
# Top opposing indicator genera along Axis 1
head(sort(V_clr[, 1L]), 3L)
tail(sort(V_clr[, 1L]), 3L)
