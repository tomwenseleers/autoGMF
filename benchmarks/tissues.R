# Reproduce the mouse tissue comparison from the published Tabula Muris files.
# Run from the repository root. The expression archive is 393 MB.
library(bestrankGMF)
library(Matrix)

read_tissues <- function(path = "inputs/tabula-muris") {
  dir.create(path, showWarnings = FALSE, recursive = TRUE)
  fetch <- function(name, id, hash) {
    dest <- file.path(path, name)
    if (!file.exists(dest)) {
      old <- options(timeout = max(600L, getOption("timeout")))
      on.exit(options(old))
      download.file(paste0("https://ndownloader.figshare.com/files/", id),
                    dest, mode = "wb", quiet = TRUE)
    }
    stopifnot(unname(tools::md5sum(dest)) == hash)
    dest
  }
  z <- fetch("droplet.zip", 10700167, "54b906fda6d1deca563860de75412527")
  anno <- read.csv(fetch("annotations_droplet.csv", 13088039,
                         "a67280033b45205806ff464d99473cec"))
  # Restrict to one animal to avoid confounding tissue with animal.
  organs <- c("Bladder", "Liver", "Spleen", "Tongue")
  a <- subset(anno, mouse.id == "3-F-56" & tissue %in% organs)
  all_files <- unzip(z, list = TRUE)$Name
  one <- function(ch) {
    b <- a[a$channel == ch, ]
    prefix <- paste0("droplet/", unique(b$tissue), "-", ch, "/")
    files <- paste0(prefix, c("barcodes.tsv", "genes.tsv", "matrix.mtx"))
    stopifnot(all(files %in% all_files))
    d <- tempfile()
    dir.create(d)
    f <- unzip(z, files = files, exdir = d)
    bc <- readLines(f[1])
    ids <- paste0(ch, "_", sub("-1$", "", bc))
    genes <- read.delim(f[2], header = FALSE)
    counts <- as(Matrix::readMM(f[3]), "CsparseMatrix")
    rownames(counts) <- make.unique(genes[[2]])
    colnames(counts) <- ids
    stopifnot(all(b$cell %in% ids))
    counts[, b$cell, drop = FALSE]
  }
  blocks <- lapply(unique(a$channel), one)
  stopifnot(all(vapply(blocks, function(m) identical(rownames(m), rownames(blocks[[1]])), TRUE)))
  X <- do.call(cbind, blocks)
  a <- a[match(colnames(X), a$cell), ]
  stopifnot(!anyNA(a$cell), !anyDuplicated(a$cell), identical(colnames(X), a$cell))
  list(X = X, tissue = factor(a$tissue, organs), celltype = a$cell_ontology_class)
}

tissue_counts <- function(a, seed, n=100L, reads=1000L){
  set.seed(seed)
  ids <- sample(unlist(lapply(split(seq_along(a$tissue),a$tissue),sample,n), use.names=FALSE))
  T <- a$tissue[ids]
  # Rarefy each held-out cell to the same depth. Technical control from remaining cells.
  counts <- a$X[,ids]
  measured <- vapply(1:length(ids),function(i){
    y <- as.numeric(counts[,i])
    tabulate(rep(seq_along(y),y)[sample.int(sum(y),reads)],length(y))
  },integer(nrow(a$X)))
  ref <- sapply(levels(T),function(t) Matrix::rowSums(a$X[,setdiff(which(a$tissue==t),ids)]))
  control <- vapply(seq_along(ids),function(i)rmultinom(1,reads,ref[,T[i]])[,1],integer(nrow(a$X)))
  # Full rank of the four resampling probabilities is checked after gene selection.
  list(measured = t(measured), control = t(control), tissue = T, ref = ref)
}

tissue_fit <- function(x, tissue, ref, ic = "prediction", cap = 12L, seed = 8L) {
  # Choose highly expressed genes without annotations or reference profiles.
  keep <- order(colSums(x), decreasing = TRUE)[seq_len(500)]
  y <- x[,keep]
  dimnames(y) <- NULL
  set.seed(seed)
  f <- bestrankGMF(y, family = poisson("identity"), nonnegative = TRUE,
                   ic = ic, max_rank = cap)
  # Match to the known origins after fitting. Scale the gene loadings to sum to one.
  scores <- sweep(f$U, 2, colSums(f$V), "*")
  assigned <- max.col(scores, ties.method = "first")
  k <- ncol(scores)
  counts <- table(tissue, factor(assigned, levels = seq_len(k)))
  cm <- matrix(0, max(dim(counts)), max(dim(counts)))
  cm[seq_len(nrow(counts)),seq_len(k)] <- counts
  to <- as.integer(clue::solve_LSAP(cm, maximum = TRUE))
  hits <- sum(cm[cbind(seq_along(to), to)])
  choose2 <- function(z) sum(z * (z - 1) / 2)
  ca <- choose2(rowSums(counts))
  cb <- choose2(colSums(counts))
  expected <- ca * cb / choose2(nrow(y))
  ari <- (choose2(counts) - expected) / ((ca+cb)/2 - expected)
  summary <- data.frame(ic = ic, k = k, at_limit = k == cap,
                        matched = hits, total = length(tissue), ARI = ari)
  list(fit = f, summary = summary, scores = scores, tissue = tissue, to = to,
       genes = rownames(ref)[keep], memberships = assigned, counts = counts,
       profile_rank = qr(ref[keep,])$rank)
}

# The complete count vector defines the exposure, before any gene selection.
depth_data <- function(a, seed = 612L, n = 100L, mean_depth = NULL) {
  set.seed(seed)
  ids <- sample(unlist(lapply(split(seq_along(a$tissue),a$tissue),sample,n), use.names=FALSE))
  T <- a$tissue[ids]
  real <- as.matrix(t(a$X[,ids]))
  ref <- sapply(levels(T), function(t)
    Matrix::rowSums(a$X[,setdiff(which(a$tissue==t),ids)]))
  ref <- sweep(ref, 2, colSums(ref), "/")
  mu <- t(ref[,as.integer(T)]) * rowSums(real)
  if (!is.null(mean_depth)) mu <- mu * (mean_depth / mean(rowSums(real)))
  simulated <- matrix(rnbinom(length(mu), mu = mu, size = 5),nrow(real))
  list(measured = real, simulated = simulated, tissue = T, ref = ref)
}

source("benchmarks/cell_models.R")

# Replicate the fixed-depth and variable-depth comparisons.
tissue_benchmarks <- function(a = read_tissues()) {
  one <- function(seed, depth, types, criteria) {
    dat <- tissue_counts(a, seed, reads = depth)
    do.call(rbind, lapply(types, function(type) {
      do.call(rbind, lapply(criteria, function(ic) {
        f <- tissue_fit(dat[[type]], dat$tissue, dat$ref, ic)
        stopifnot(f$profile_rank == 4L)
        cbind(type, depth, seed, f$summary)
      }))
    }))
  }
  both <- c("prediction", "support")
  tab <- do.call(rbind, lapply(c(100, 250, 500, 1000), function(d)
    one(612, d, c("measured", "control"), both)))
  for (seed in 101:112) {
    tab <- rbind(tab, one(seed, 250, "measured", both),
                 one(seed, 1000, "control", "prediction"))
  }
  write.csv(tab, "benchmarks/results/tissue_depth.csv", row.names = FALSE)
  d <- depth_data(a)
  d$moderate <- depth_data(a, mean_depth = 1000)$simulated
  run <- function(origin, model, ic) {
    z <- depth_fit(d[[origin]], model, criterion = ic)
    cbind(origin, z$summary, ic)
  }
  comparisons <- do.call(rbind, lapply(c("measured","simulated","moderate"), function(origin)
    do.call(rbind, lapply(c("P","NB","P_log","NB_log"), function(m)
      run(origin,m,"prediction")))))
  for (ic in c("support","chen_li")) for (model in c("NB","NB_log"))
    comparisons <- rbind(comparisons,run("simulated",model,ic))
  write.csv(comparisons,"benchmarks/results/tissue_models.csv",row.names = FALSE)
  invisible(list(depth = tab, models = comparisons))
}
