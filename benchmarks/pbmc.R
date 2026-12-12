# Blind factorisation of ten purified peripheral blood populations.
# Run from the repository root. See benchmarks/DATA.md for the source.
source("benchmarks/cell_models.R")
library(Matrix)

read_pbmc <- function(path = "inputs/zheng") {
  old <- options(timeout = max(600L,getOption('timeout')))
  on.exit(options(old))
  dir.create(path, showWarnings = FALSE, recursive = TRUE)
  md5 <- c(b_cells = "5fd25a3b26ff9479992741ba5b2e476e",
           cd14_monocytes = "effabe3df39e3ec9867f206f1fbdd219",
           cd56_nk = "e18994a991f074ff36fb98e24b9e6fe3",
           cd4_t_helper = "60350b2fcc73b93ac31087f487472954",
           cd34 = "7b7074800cd0dc5160c3232397d67689",
           cytotoxic_t = "6b5b724a8d13daa8e4732ee078648e8e",
           memory_t = "7f5b3bdc3d0007a716bd7abb729f93d7",
           naive_cytotoxic = "f61dd8b8b0873c141e67f80d48ac7b86",
           naive_t = "47f61d742d10e43e3183cc478453c833",
           regulatory_t = "4ecb9e8aff4bc0fad9a76cdc425b587a")
  root <- "https://cf.10xgenomics.com/samples/cell-exp/1.1.0"
  one <- function(id) {
    filename <- paste0(id, "_filtered_gene_bc_matrices.tar.gz")
    z <- file.path(path, filename)
    if (!file.exists(z)) download.file(paste(root, id, filename, sep = "/"), z, mode = "wb")
    stopifnot(unname(tools::md5sum(z)) == md5[[id]])
    d <- tempfile()
    dir.create(d)
    members <- untar(z, list = TRUE)
    gene_file <- grep("/genes[.]tsv$", members, value = TRUE)
    mtx_file <- grep("/matrix[.]mtx$", members, value = TRUE)
    stopifnot(length(gene_file) == 1, length(mtx_file) == 1)
    untar(z, files = c(gene_file, mtx_file), exdir = d)
    genes <- read.delim(file.path(d,gene_file), header = FALSE)
    counts <- as(Matrix::readMM(file.path(d,mtx_file)), "CsparseMatrix")
    rownames(counts) <- make.unique(genes[[2]])
    counts
  }
  blocks <- lapply(names(md5),one)
  names(blocks) <- c("B cells","Monocytes","NK cells","CD4 T cells",
                     "CD34+","CD8 T cells","Memory T","Naive CD8",
                     "Naive CD4","Regulatory T")
  stopifnot(all(vapply(blocks, function(m) identical(rownames(m),rownames(blocks[[1]])),TRUE)))
  blocks
}

pbmc_sample <- function(blocks, seed = 612L, n = 40L) {
  set.seed(seed)
  parts <- lapply(blocks, function(x) x[,sample.int(ncol(x), n),drop=FALSE])
  ij <- sample.int(n * length(parts))
  Y <- as.matrix(t(do.call(cbind, unname(parts))))[ij,,drop=FALSE]
  labels <- factor(rep(names(blocks), each = n)[ij], levels = names(blocks))
  list(y = Y, labels = labels)
}

# Score only after fitting. Match components one to one with the known
# populations. A surplus or missing component gets no matched cells.
pbmc_score <- function(fit, labels) {
  k <- fit$summary$k
  a <- if (is.null(fit$scores) || !k) NULL else fit$scores
  if (is.null(a)) return(list(matched = NA_integer_, ari = NA_real_))
  j <- max.col(a, ties.method = "first")
  conf <- table(labels, factor(j,levels=seq_len(k)))
  cm <- matrix(0,max(dim(conf)),max(dim(conf)))
  cm[seq_len(nrow(conf)), seq_len(k)] <- conf
  to <- as.integer(clue::solve_LSAP(cm,maximum=TRUE))
  hits <- sum(cm[cbind(seq_along(to), to)])
  pairs <- function(z) sum(z * (z-1)/2)
  ca <- pairs(rowSums(conf))
  cb <- pairs(colSums(conf))
  baseline <- ca * cb / pairs(length(labels))
  ari <- (pairs(conf) - baseline) / ((ca+cb)/2 - baseline)
  list(matched = hits, ari = ari, counts = conf, to = to, labels = labels)
}


pbmc_fit <- function(blocks, model = "NB", ic = "prediction", seed = 612L) {
  four <- length(blocks) == 4L
  b <- pbmc_sample(blocks, seed, n = if (four) 100L else 40L)
  z <- depth_fit(b$y, model, cap = if (four) 12L else 20L, criterion = ic)
  z$score <- pbmc_score(z,b$labels)
  z$genes <- colnames(b$y)[z$keep]
  z$result <- cbind(populations = length(blocks), seed, ic, z$summary,
                    matched = z$score$matched, ARI = z$score$ari)
  z
}

pbmc_benchmarks <- function(blocks = read_pbmc()) {
  one <- function(m, ic, seed = 612L, b = blocks)
    pbmc_fit(b, m, ic, seed)$result
  run <- function(b) {
    tab <- do.call(rbind, lapply(c("P","NB","P_log","NB_log"), function(m)
      one(m,"prediction",b=b)))
    for(ic in c("support","chen_li")) for(m in c("P","NB","NB_log")){
      if(ic == "support" && m == "NB_log") next
      if(length(b)==10 && m != "NB") next
      tab <- rbind(tab, one(m,ic,b=b))
    }
    tab
  }
  tab <- rbind(run(blocks), run(blocks[1:4]))
  for(i in 101:104) tab <- rbind(tab, one("NB","prediction",i))
  for(i in 101:108) tab <- rbind(tab, one("NB","chen_li",i,blocks[1:4]))
  write.csv(tab,"benchmarks/results/pbmc.csv",row.names=FALSE)
  invisible(tab)
}
