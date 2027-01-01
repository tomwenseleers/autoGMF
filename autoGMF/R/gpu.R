#' Check Cross-Platform OpenCL GPU Availability and Hardware Capabilities
#'
#' Dynamically probes the system OpenCL 1.2+ runtime (\code{OpenCL.dll} on
#' Windows, \code{libOpenCL.so.1} on Linux, \code{OpenCL.framework} on macOS)
#' with \strong{zero} compile-time GPU SDK or external package dependencies.
#' Automatically selects native NVIDIA, AMD, Apple, or Intel GPUs over software
#' wrappers and falls back transparently to OpenMP C++17 CPU execution whenever
#' no GPU driver is available.
#'
#' @details
#' \strong{System prerequisites for \code{gpu = TRUE} / \code{"auto"}:}
#' No CUDA toolkit, OpenCL SDK, or extra R packages are needed to install or
#' compile \pkg{autoGMF}. At runtime, \pkg{autoGMF} loads the system OpenCL
#' driver library dynamically:
#' \itemize{
#'   \item \strong{Windows}: Included automatically with standard vendor GPU
#'     drivers (\code{OpenCL.dll} in \code{System32}) for NVIDIA GeForce/RTX,
#'     AMD Radeon, and Intel Arc/Iris GPUs. No CUDA toolkit or Visual Studio
#'     installation is required.
#'   \item \strong{Linux}: Install the OpenCL ICD loader and your GPU vendor's
#'     OpenCL ICD runtime---for example on Ubuntu/Debian:
#'     \code{sudo apt install ocl-icd-libopencl1} plus
#'     \code{nvidia-opencl-icd} (NVIDIA), \code{rocm-opencl-runtime} or
#'     \code{mesa-opencl-icd} (AMD), or \code{intel-opencl-icd} (Intel).
#'     Run \code{autoGMF::gpu_info()} to verify detection.
#'   \item \strong{macOS}: \code{OpenCL.framework} is preinstalled with macOS
#'     for Apple Silicon and AMD/Intel GPUs; no additional driver installation
#'     is required.
#' }
#' When \code{gpu = "auto"}, \code{\link{gmf}} dispatches large dense
#' matrices (\eqn{n p \ge 250{,}000} for iterative exponential-family / NMF /
#' sparse sweeps, or \eqn{n p \ge 2{,}000{,}000} for Krylov partial SVD) to the
#' GPU and caches \code{(Y, W)} in VRAM across all sweeps of a fit.
#'
#' @return
#' \itemize{
#'   \item \code{gpu_available()}: scalar logical (\code{TRUE} if a usable
#'     OpenCL GPU is detected).
#'   \item \code{gpu_info()}: list with logical \code{available}, character
#'     \code{reason}, character \code{setup_hint}, and data frame \code{devices}
#'     reporting device name, vendor, platform, compute units, VRAM (MB), local
#'     memory (KB), FP64 support, and active device selection.
#' }
#' @name gpu_support
#' @example examples/gpu_support.R
#' @export
gpu_available <- function() {
  isTRUE(gmf_gpu_available_cpp())
}

#' @rdname gpu_support
#' @export
gpu_info <- function() {
  info <- gmf_gpu_info_cpp()
  sys <- Sys.info()[["sysname"]]
  info$setup_hint <- if (isTRUE(info$available)) {
    "OpenCL GPU ready; pass gpu = TRUE or gpu = 'auto' to gmf()."
  } else if (identical(sys, "Windows")) {
    "Install or update your NVIDIA, AMD, or Intel graphics driver (provides OpenCL.dll); no CUDA toolkit needed."
  } else if (identical(sys, "Darwin")) {
    "macOS OpenCL.framework reported no GPU device; CPU OpenMP backend will be used automatically."
  } else {
    "Install OpenCL ICD loader + vendor driver, e.g. 'sudo apt install ocl-icd-libopencl1 nvidia-opencl-icd' (or intel-opencl-icd / mesa-opencl-icd)."
  }
  info
}

# Internal helper: resolve gpu = FALSE / TRUE / "auto"
.use_gpu_gmf <- function(gpu, n_cells, threshold = 250000) {
  if (isFALSE(gpu) || is.null(gpu)) return(FALSE)
  if (identical(gpu, "auto")) {
    return(as.double(n_cells) >= threshold && gpu_available())
  }
  if (isTRUE(gpu)) {
    if (!gpu_available()) {
      warning("gpu = TRUE requested, but no OpenCL GPU was detected (",
              gpu_info()$setup_hint, "); falling back to OpenMP CPU.", call. = FALSE)
      return(FALSE)
    }
    return(TRUE)
  }
  stop("gpu must be FALSE, TRUE, or 'auto'.", call. = FALSE)
}
