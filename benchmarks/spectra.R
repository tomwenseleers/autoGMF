# Measured spectra used for external checks. Only derived summaries are saved.
# See DATA.md for attribution. No raw measurements are included in the repository.
library(bestrankGMF)
get_spectra <- function(cache){
  base <- "https://raw.githubusercontent.com/gaetanosettembre/data_unmixing/29774c39f00d385b1d7898a8b1f26b3710aa036b/Datasets/"
  urls <- c(paste0(base,c("Samson/Samson.mat","Samson/Samson_GT.mat","Jasper/jasperRidge2_R198.mat","Jasper/Jasper_GT.mat")),
         "https://sid.erda.dk/share_redirect/aRo4Zu63tP/Dorrit%20fluorescence%20data.zip")
  hashes <- c("1d2e99de9b28d9503b74ed28c11d6bee","470f5164cd884a8ff6fb121b52fcf0ba",
              "c78ec18ba657e63a403a70b14daa36da","cc0e792f4b7da8dc1db37c74be13f780",
              "1c41b48029d2a43a2dd472caa7705046")
  dir.create(cache,recursive=TRUE,showWarnings=FALSE)
  fn <- file.path(cache,c(basename(urls[1:4]),"dorrit.zip"))
  for(i in seq_along(urls)){
    if(!file.exists(fn[i]))download.file(urls[i],fn[i],mode="wb")
    stopifnot(unname(tools::md5sum(fn[i]))==hashes[i])
  }
  tmp <- tempfile()
  dir.create(tmp)
  raw <- unzip(unzip(fn[5],"dorrit.zip",exdir=tmp),"dorrit.mat",exdir=tmp)
  m <- lapply(c(fn[1:4],raw),function(f)suppressWarnings(R.matlab::readMat(f)))
  # Use actual dimensions of the supplied MATLAB object.
  stopifnot(identical(dim(m[[5]]$EEM$data),c(27L,121L,24L)))
  eem <- matrix(m[[5]]$EEM$data,27)
  eem <- eem[,colSums(!is.finite(eem))==0,drop=FALSE]
  stopifnot(ncol(eem)==2109L)
  list(Samson=list(Y=t(m[[1]]$V),A=t(m[[2]]$A),B=m[[2]]$M),
       Jasper=list(Y=t(m[[3]]$Y)/as.numeric(m[[3]]$maxValue),A=t(m[[4]]$A),B=m[[4]]$M),
       Dorrit=list(Y=eem,A=m[[5]]$Y$data))
}
run_spectra <- function(cache){
  cases <- get_spectra(cache)
  out <- list()
  for(nm in names(cases)){
    a <- cases[[nm]]
    for(kind in if(is.null(a$B))"measured" else c("measured","reference_mix")){
      set.seed(72014)
      Y <- if(kind=="measured")a$Y else tcrossprod(a$A,a$B)
      if(kind=="reference_mix") Y <- Y+matrix(rnorm(length(Y),sd=.01),nrow(Y))
      for(nn in c(FALSE,TRUE)){
        take <- if(nn && nrow(Y)>600L)unique(round(seq(1,nrow(Y),length.out=600))) else seq_len(nrow(Y))
        y <- Y[take,,drop=FALSE]
        for(ic in c("prediction","support","chen_li")){
          set.seed(1550)
          tm <- system.time(f <- bestrankGMF(y,nonnegative=nn,ic=ic,
                    max_rank=if(nn)10L else min(dim(y)),sweeps=10L))
          A <- a$A[take,,drop=FALSE]
          denom <- sum(A*A)
          proj <- if(f$k)sum(qr.fitted(qr(f$U),A)^2)/denom else 0
          loss <- sqrt(sum((predict(f)-y)^2)/sum(y^2))
          out[[length(out)+1L]] <- data.frame(name=nm,kind,nn,ic,n=nrow(y),p=ncol(y),
                  nominal=ncol(A),k=f$k,cap=f$cap_reached,relative_error=loss,ref_projection=proj,
                  sigma=sqrt(f$dispersion),seconds=unname(tm[3]))
          cat(nm,kind,nn,ic,f$k,loss,"\n")
        }
      }
    }
  }
  do.call(rbind,out)
}
