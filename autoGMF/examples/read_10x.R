# Single-cell RNA-seq 10x Matrix Market (and optional HDF5) round-trip I/O
set.seed(11)
n_cells <- 40; n_genes <- 35
cell_type <- rep(c("Tcell", "Bcell"), each = n_cells / 2)
lambda <- matrix(0.25, n_cells, n_genes)
lambda[1:20, 1:12] <- 3.2
lambda[21:40, 13:24] <- 3.5
Y_umi <- Matrix::Matrix(matrix(rpois(n_cells * n_genes, lambda), n_cells, n_genes),
                        sparse = TRUE)
rownames(Y_umi) <- paste0(cell_type, "_", sprintf("%03d", seq_len(n_cells)))
colnames(Y_umi) <- c("CD3D", "CD3E", "IL7R", "CD8A", "MS4A1", "CD79A",
                     paste0("Gene", seq_len(n_genes - 6L)))

# Write compressed 10x Matrix Market directory and read back with QC filtering
d10x <- tempfile("gmf_10x_")
write_10x(Y_umi, d10x, format = "mtx", gzip = TRUE)
Y_read <- read_10x(d10x, min_cells = 2L, min_features = 2L, compute_offset = TRUE)
dim(Y_read)
head(round(attr(Y_read, "offset"), 3))

# Direct path interface: pass the 10x directory straight to gmf()
fit_10x <- gmf(d10x, family = gaussian(), center = TRUE, max_rank = 3L, ncores = 1L)
fit_10x$k
unlink(d10x, recursive = TRUE)

# Optional 10x Cell Ranger HDF5 (.h5) round-trip when Bioconductor rhdf5 is available
if (requireNamespace("rhdf5", quietly = TRUE)) {
  h5_file <- tempfile("gmf_10x_", fileext = ".h5")
  write_10x(Y_umi, h5_file, format = "h5")
  Y_h5 <- read_10x(h5_file)
  stopifnot(all(as.matrix(Y_h5) == as.matrix(Y_umi)))
  unlink(h5_file)
}
