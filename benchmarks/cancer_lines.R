# Predict half an expression panel in held-out NCI cell lines (Ross et al., 2000, ISLR).
# From the repository root, Rscript --vanilla benchmarks/cancer_lines.R [cache-directory]
suppressPackageStartupMessages(library(autoGMF))
args <- commandArgs(TRUE)
cache <- if (length(args)) args[1] else file.path(tempdir(),"autoGMF")
out <- file.path("benchmarks","results")
fig <- file.path("autoGMF-paper","source","figures")
for (d in c(cache,out,fig)) dir.create(d,recursive=TRUE,showWarnings=FALSE)
file <- file.path(cache,"NCI60.rda")
url <- "https://raw.githubusercontent.com/cran/ISLR/a59ca667e0f5ca5c6d4e26e6ace4bcfd0b41b03a/data/NCI60.rda"
if (!file.exists(file)) {
    options(timeout=max(getOption("timeout"),600))
    temp <- tempfile(tmpdir=cache)
    download.file(url,temp,mode="wb")
    stopifnot(file.rename(temp,file))
}
if (tools::md5sum(file) != "b6a242fabf6d95b7552fd8e3bed32d20")
    stop("Data version differs from the paper. Verify the source and version.")
load(file)
write_table <- function(x,stem) write.csv(x,file.path(out,paste0("cancer_lines_",stem,".csv")),row.names=FALSE)

x <- as.matrix(NCI60$data)
label <- as.character(NCI60$labs)
stopifnot(nrow(x)==64,ncol(x)==6830,all(is.finite(x)))
# The supplied data include four explicit reproducibility controls and an
# unclassified line. Keep each labelled, non-control profile as one unit.
ok <- !grepl("-repro$",label) & label!="UNKNOWN"
x <- x[ok,]
label <- label[ok]
stopifnot(nrow(x)==59L)
n <- nrow(x)
p <- ncol(x)
fit <- function(y,ic) gmf(y,ic=ic,center=TRUE,materialize=FALSE,ncores=1)
full <- fit(x,"prediction")
support <- fit(x,"support")
energy <- sum(scale(x,scale=FALSE)^2)
panel <- data.frame(component=seq_along(full$d),singular=full$d,
                 percent=100*full$d^2/energy,
                 prediction_cut=full$threshold,support_cut=support$threshold)
write_table(panel,"spectrum")
print(c(k_prediction=full$k,k_support=support$k,variance=full$dispersion))
# Distances and these labels are descriptive. No tissue label enters fitting.
nn <- function(Z) {
    d <- as.matrix(dist(Z))
    diag(d) <- Inf
    j <- apply(d,1,which.min)
    c(matches=sum(label[j]==label),n=n,fraction=mean(label[j]==label))
}
bs <- rbind(raw=nn(x),two=nn(full$U[,1:2]),prediction=nn(full$U),support=nn(support$U))
expected <- sum(table(label)*(table(label)-1))/(n*(n-1))
write_table(data.frame(method=rownames(bs),bs,expected=expected),"neighbours")
print(bs)
print(expected)
# Orient scores by requiring the largest absolute score on each axis
# to be positive. Signs have no biological interpretation.
Z <- full$U[,1:2]
Z <- sweep(Z,2,apply(Z,2,function(z) sign(z[which.max(abs(z))])),"*")
write_table(data.frame(tissue=label,axis1=Z[,1],axis2=Z[,2]),"scores")

# Five folds of cell lines per repetition. Only an anchor half of the genes
# is observed for a new line. The complementary half determines every score.
evaluate <- function(rep_id) {
    set.seed(7200+rep_id)
    fold <- sample(rep(1:5,length.out=n))
    anchor <- sample.int(p,p%/%2)
    target <- setdiff(seq_len(p),anchor)
    do.call(rbind,lapply(1:5,function(h) {
        train <- x[fold!=h,,drop=FALSE]
        held <- x[fold==h,,drop=FALSE]
        f <- fit(train,"prediction")
        g <- fit(train,"support")
        stopifnot(!f$cap_reached,!g$cap_reached)
        # Refit a new line's scores by ordinary least squares on anchor genes.
        # All gene loadings and means come solely from the training lines.
        m <- colMeans(train)
        A <- sweep(held[,anchor],2,m[anchor],"-")
        B <- sweep(held[,target],2,m[target],"-")
        s <- svd(sweep(train,2,m,"-"),nu=0,nv=nrow(train)-1L)
        calculate <- function(V,w=rep(1,ncol(V))) {
            if (!ncol(V)) return(sum(B^2))
            coeff <- qr.solve(V[anchor,,drop=FALSE],t(A))
            pred <- t(V[target,,drop=FALSE] %*% (w*coeff))
            sum((pred-B)^2)
        }
        loss <- c(Mean=sum(B^2),PC2=calculate(s$v[,1:2]),PC5=calculate(s$v[,1:5]),
                  PC10=calculate(s$v[,1:10]),PC20=calculate(s$v[,1:20]),
                  PC30=calculate(s$v[,1:30]),PC40=calculate(s$v[,1:40]),
                  All=calculate(s$v),Prediction=calculate(f$V),
                  Attenuated=calculate(f$V,f$shrunken$weights),Support=calculate(g$V))
        data.frame(rep_id=rep_id,fold=h,k_prediction=f$k,k_support=g$k,
                   method=names(loss),sse=unname(loss),N=length(B))
    }))
}
z <- do.call(rbind,lapply(1:10,evaluate))
write_table(z,"folds")
a <- aggregate(cbind(sse,N)~method+rep_id,z,sum)
a$rmse <- sqrt(a$sse/a$N)
a$r2 <- 1-a$sse/a$sse[a$method=="Mean"][match(a$rep_id,a$rep_id[a$method=="Mean"])]
stopifnot(all(a$N==n*(p/2)),all(is.finite(a$r2)))
write_table(a,"splits")
summary <- do.call(rbind,lapply(split(a,a$method),function(b) {
    data.frame(method=b$method[1],rmse=sqrt(sum(b$sse)/sum(b$N)),r2=mean(b$r2),
               lowest=min(b$r2),highest=max(b$r2))
}))
print(summary)
print(summary_k <- apply(z[z$method=="Prediction",c("k_prediction","k_support")],2,
                         function(u) c(min(u),median(u),max(u))))
write_table(summary,"summary")
if (file.exists("benchmarks/plot_cancer_lines.R")) source("benchmarks/plot_cancer_lines.R")
