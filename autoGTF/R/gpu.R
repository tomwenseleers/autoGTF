#' Check Cross-Platform OpenCL GPU Availability and Hardware Capabilities
#'
#' Dynamically probes the system OpenCL 1.2+ runtime (\code{OpenCL.dll} on
#' Windows, \code{libOpenCL.so.1} on Linux, \code{OpenCL.framework} on macOS)
#' with \strong{zero} compile-time GPU SDK or external package dependencies.
#' Automatically ranks native NVIDIA, AMD, Apple, and Intel GPUs ahead of
#' translation wrappers and falls back cleanly to OpenMP C++17 CPU execution
#' whenever no GPU driver is present.
#'
#' @details
#' \strong{System prerequisites for \code{gpu = TRUE} / \code{"auto"}:}
#' No CUDA toolkit, OpenCL SDK, or extra R packages are needed to install or
#' compile \pkg{autoGTF}. At runtime, \pkg{autoGTF} loads the system OpenCL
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
#'     On HPC clusters such as KU Leuven VSC, \code{/usr/lib64/libOpenCL.so.1}
#'     and \code{/etc/OpenCL/vendors/nvidia.icd} are preinstalled system-wide
#'     (and \code{$EBROOTCUDA/lib64/libOpenCL.so.1} is also probed automatically).
#'   \item \strong{macOS}: \code{OpenCL.framework} is preinstalled with macOS
#'     for Apple Silicon and AMD/Intel GPUs; no additional driver installation
#'     is required.
#' }
#'
#' @return
#' \itemize{
#'   \item \code{gpu_available()}: scalar logical.
#'   \item \code{gpu_info()}: list with \code{available}, \code{reason},
#'     \code{setup_hint}, and data frame \code{devices}.
#' }
#' @name gpu_support
#' @example examples/gpu_support.R
#' @export
gpu_available <- function() {
  isTRUE(gtf_gpu_available_cpp())
}

#' @rdname gpu_support
#' @export
gpu_info <- function() {
  info <- gtf_gpu_info_cpp()
  sys <- Sys.info()[["sysname"]]
  info$setup_hint <- if (isTRUE(info$available)) {
    "OpenCL GPU ready; pass gpu = TRUE or gpu = 'auto' to gtf()."
  } else if (identical(sys, "Windows")) {
    "Install or update your NVIDIA, AMD, or Intel graphics driver (provides OpenCL.dll); no CUDA toolkit needed."
  } else if (identical(sys, "Darwin")) {
    "macOS OpenCL.framework reported no GPU device; CPU OpenMP backend will be used automatically."
  } else {
    "Install OpenCL ICD loader + vendor driver, e.g. 'sudo apt install ocl-icd-libopencl1 nvidia-opencl-icd' (or intel-opencl-icd / mesa-opencl-icd)."
  }
  info
}

.use_gpu_gtf <- function(gpu, n_cells, threshold = 250000) {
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
