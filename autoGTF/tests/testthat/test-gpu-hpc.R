test_that("autoGTF OpenCL GPU backend, CPU fallback, and SLURM/BLAS thread control work", {
  expect_true(is.logical(gpu_available()) && length(gpu_available()) == 1L)
  gi <- gpu_info()
  expect_true(is.list(gi) && is.data.frame(gi$devices) && is.character(gi$setup_hint))

  set.seed(123)
  dims <- c(30L, 24L, 14L)
  A <- matrix(rnorm(dims[1] * 2, sd = 0.85), dims[1], 2)
  B <- matrix(rnorm(dims[2] * 2, sd = 0.85), dims[2], 2)
  C <- matrix(rnorm(dims[3] * 2, sd = 0.85), dims[3], 2)
  eta <- array(0, dims)
  for (q in 1:2) eta <- eta + outer(outer(A[, q], B[, q]), C[, q])
  Y <- array(rpois(prod(dims), exp(0.8 + eta)), dims)

  fc <- gtf(Y, family = poisson("log"), max_rank = 3L, sweeps = 3L, ncores = 2L, gpu = FALSE)
  fg <- suppressWarnings(gtf(Y, family = poisson("log"), max_rank = 3L, sweeps = 3L, ncores = 2L, gpu = TRUE))
  expect_gte(fc$k, 1L)
  expect_equal(fc$k, fg$k)
  expect_gt(cor(as.numeric(fc$eta), as.numeric(fg$eta)), 0.995)

  # SLURM core detection + BLAS runtime thread control
  old_s <- Sys.getenv("SLURM_CPUS_PER_TASK", unset = NA_character_)
  old_c <- Sys.getenv("_R_CHECK_LIMIT_CORES_", unset = NA_character_)
  on.exit({
    if (is.na(old_s)) Sys.unsetenv("SLURM_CPUS_PER_TASK") else Sys.setenv(SLURM_CPUS_PER_TASK = old_s)
    if (is.na(old_c)) Sys.unsetenv("_R_CHECK_LIMIT_CORES_") else Sys.setenv(`_R_CHECK_LIMIT_CORES_` = old_c)
  }, add = TRUE)
  Sys.unsetenv("_R_CHECK_LIMIT_CORES_")
  Sys.setenv(SLURM_CPUS_PER_TASK = "6")
  expect_lte(autoGTF:::.hpc_available_cores(), 6L)
  th <- autoGTF:::hpc_threads_cpp(0L, 0L)
  expect_true(is.list(th) && is.character(th$api))
})
