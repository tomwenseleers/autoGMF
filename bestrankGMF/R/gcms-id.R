#' Read predicted electron ionisation spectra from GCMS-ID
#'
#' Download the NP-Atlas archive once or use a local copy. The package
#' contains no third-party spectra. The SHA-256 digest identifies the
#' exact archive used for the multichannel deconvolution benchmark.
#'
#' @param file A path for the cached zip file. An existing file is never
#'   overwritten. Set this to an existing archive to work offline.
#' @param download If false, fail if the file is absent.
#' @return A list with a sparse matrix \code{spectra} (compounds by nominal
#'   masses 30 to 579, row sums one), \code{metadata}, original row numbers
#'   \code{index} and the \code{sha256} digest. Only spectra labelled
#'   SemiStdNP with a finite retention index and at least two positive
#'   intensities in range are retained. The intensities and retention
#'   indices were predicted, not measured.
#' @details The upstream archive contains 1,984 records. The website's
#'   download table lists a different count. Use of the files is subject
#'   to the terms of their providers. No download occurs on installation.
#' @references \url{https://gcms-id.ca/downloads},
#'   \url{https://www.npatlas.org/terms}.
#' @export
#' @example examples/gcms_id_spectra.R
gcms_id_spectra <- function(file = file.path(tools::R_user_dir("bestrankGMF","cache"),
                                              "NP-Atlas.zip"), download = TRUE) {
  stopifnot(is.character(file),length(file)==1L,!is.na(file),nzchar(file),
            is.logical(download),length(download)==1L,!is.na(download))
  if (!requireNamespace("digest", quietly = TRUE))
    stop("Install the suggested package 'digest' to verify the archive.")
  expected <- "739f98c7fff3c085d7bd1471c8d926b1928647bd661f51c63c9525ec483bd679"
  verify <- function(path) {
    if (!identical(digest::digest(file=path,algo="sha256"), expected))
      stop("Unexpected GCMS-ID SHA-256. Check the file or obtain the benchmark version.")
  }
  if (!file.exists(file)) {
    if (!download) stop("No cached GCMS-ID archive.")
    dir.create(dirname(file),recursive=TRUE,showWarnings=FALSE)
    tmp <- tempfile(tmpdir=dirname(file),fileext=".zip")
    on.exit(unlink(tmp),add=TRUE)
    if (utils::download.file("https://gcms-id.ca/NP-Atlas.zip",tmp,mode="wb") != 0)
      stop("Could not retrieve GCMS-ID spectra.")
    verify(tmp)
    if (!file.copy(tmp,file,overwrite=FALSE) && !file.exists(file))
      stop("Cannot cache the GCMS-ID archive.")
  }
  verify(file)
  a <- utils::read.csv(unz(file,"NP-Atlas.csv"),stringsAsFactors=FALSE)
  stopifnot(nrow(a)==1984L,!anyDuplicated(a$inchikey))
  i <- which(endsWith(a$compound_name,"_SemiStdNP") & is.finite(a$retention_index_value))
  z <- lapply(a$peak_list[i],function(x) {
    s <- scan(text=gsub(";"," ",x,fixed=TRUE),quiet=TRUE)
    stopifnot(length(s)%%2==0, all(is.finite(s)), all(s>=0))
    matrix(s,ncol=2L,byrow=TRUE)
  })
  peaks <- do.call(rbind,z)
  m <- peaks[,1L]
  use <- m>=30 & m<=579 & peaks[,2L]>0
  stopifnot(all(m==floor(m)))
  P <- Matrix::sparseMatrix(i=rep(seq_along(z),vapply(z,nrow,1L))[use],
        j=m[use]-29L,x=peaks[use,2L],dims=c(length(i),550L))
  keep <- Matrix::rowSums(P>0)>=2L
  P <- P[keep,,drop=FALSE]
  i <- i[keep]
  P <- Matrix::Diagonal(x=1/Matrix::rowSums(P)) %*% P
  dimnames(P) <- list(a$inchikey[i],as.character(30:579))
  list(spectra=P,metadata=a[i,setdiff(names(a),"peak_list"),drop=FALSE],
       index=i,sha256=expected)
}
