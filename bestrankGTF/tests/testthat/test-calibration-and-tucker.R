test_that("tensor_component_price matches exact Gavish-Donoho at M = 2", {
  # For square n x n matrix at M = 2, Gavish-Donoho squared hard threshold is (16/3)*n
  for (n in c(30, 80, 200)) {
    S_gd <- (16 / 3) * n
    p <- tensor_component_price(c(n, n), S_gd, ic = "prediction")
    expect_equal(p$component, S_gd, tolerance = 1e-10)
    # Support criterion matches (2*sqrt(n) + sqrt(2*log(1/alpha)))^2
    ps <- tensor_component_price(c(n, n), S_gd, ic = "support", alpha = 0.05)
    expect_equal(ps$component, (2 * sqrt(n) + sqrt(2 * log(20)))^2, tolerance = 1e-10)
  }
  # Rectangular a x b matrix matches exact M=2 formula
  a <- 40; b <- 90; S <- 400
  p2 <- tensor_component_price(c(a, b), S, ic = "prediction", code = 5)
  gap <- max(2 * sqrt(a * b), S - a - b)
  tau <- 0.5 * (gap + sqrt(max(0, gap^2 - 4 * a * b)))
  expect_equal(p2$component, 2 * (a + b + 2 * a * b / tau + 5), tolerance = 1e-10)
})

test_that("tensor_component_price scales cleanly for M = 3 and M = 4 with participation fractions", {
  dims3 <- c(25, 30, 35)
  edge3 <- sum(sqrt(dims3))^2
  # Below edge: participation fractions do not shrink effective dimensions (omega = 0)
  p_lo_u <- tensor_component_price(dims3, edge3 * 0.8, ic = "prediction", fractions = c(1, 1, 1))
  p_lo_h <- tensor_component_price(dims3, edge3 * 0.8, ic = "prediction", fractions = c(0.4, 0.5, 0.6))
  expect_equal(p_lo_u$component, p_lo_h$component, tolerance = 1e-12)
  # Above edge: heterogeneous participation reduces effective df and penalty
  p_hi_u <- tensor_component_price(dims3, edge3 * 3.0, ic = "prediction", fractions = c(1, 1, 1))
  p_hi_h <- tensor_component_price(dims3, edge3 * 3.0, ic = "prediction", fractions = c(0.4, 0.5, 0.6))
  expect_lt(p_hi_h$component, p_hi_u$component)
  # Asymptotic large-S limit approaches 2 * sum(dims)
  p_inf <- tensor_component_price(c(12, 14, 16, 18), 1e9, ic = "prediction")
  expect_equal(p_inf$component, 2 * sum(c(12, 14, 16, 18)), tolerance = 1e-3)
})

test_that("tensor_noise_edge is deterministic across OpenMP threads", {
  e1 <- tensor_noise_edge(c(10, 12, 14), alpha = 0.05, draws = 20L, seed = 42L, ncores = 1L)
  e2 <- tensor_noise_edge(c(10, 12, 14), alpha = 0.05, draws = 20L, seed = 42L, ncores = 2L)
  expect_identical(e1$draws, e2$draws)
  expect_equal(e1$support_threshold, e2$support_threshold)
  ea <- tensor_noise_edge(c(10, 12, 14), alpha = 0.05, draws = 0L)
  expect_equal(ea$edge, sum(sqrt(c(10, 12, 14)))^2)
})

test_that("Gaussian Tucker / HOSVD / HOOI recovers null and exact multilinear ranks", {
  set.seed(101)
  E <- array(rnorm(16 * 18 * 20), dim = c(16, 18, 20))
  f0p <- bestrankGTF(E, model = "tucker", ic = "prediction")
  f0s <- bestrankGTF(E, model = "tucker", ic = "support")
  expect_identical(f0p$ranks, c(0L, 0L, 0L))
  expect_identical(f0s$ranks, c(0L, 0L, 0L))

  U1 <- qr.Q(qr(matrix(rnorm(20 * 3), 20, 3)))
  U2 <- qr.Q(qr(matrix(rnorm(18 * 2), 18, 2)))
  U3 <- qr.Q(qr(matrix(rnorm(24 * 4), 24, 4)))
  G <- array(0, dim = c(3, 2, 4))
  G[1, 1, 1] <- 40; G[2, 1, 2] <- 38; G[3, 1, 3] <- 36
  G[1, 2, 4] <- 35; G[2, 2, 1] <- 32; G[3, 2, 2] <- 30
  S <- bestrankGTF:::.tucker_reconstruct(G, list(U1, U2, U3))
  Y <- S + array(rnorm(length(S)), dim = dim(S))
  ft_p <- bestrankGTF(Y, model = "tucker", ic = "prediction")
  ft_s <- bestrankGTF(Y, model = "tucker", ic = "support")
  expect_identical(ft_p$ranks, c(3L, 2L, 4L))
  expect_identical(ft_s$ranks, c(3L, 2L, 4L))
  expect_gt(1 - sum((S - ft_p$mu)^2) / sum((S - mean(S))^2), 0.95)
  # Sliced prediction matches full prediction
  sub <- predict(ft_p, indices = list(1:5, NULL, 2:6))
  expect_equal(sub, ft_p$mu[1:5, , 2:6, drop = FALSE], tolerance = 1e-10)
  # Bro-Smilde centring on Tucker
  shift <- array(rnorm(18 * 24, sd = 4), dim = c(1, 18, 24))
  Yc <- Y + array(rep(shift, each = 20), dim = c(20, 18, 24))
  ft_c <- bestrankGTF(Yc, model = "tucker", center = 1L, ic = "prediction")
  expect_identical(ft_c$ranks, c(3L, 2L, 4L))
  expect_equal(predict(ft_c), ft_c$mu, tolerance = 1e-10)
})
