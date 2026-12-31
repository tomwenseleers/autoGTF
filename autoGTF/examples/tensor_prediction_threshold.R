# Exact scalar prediction threshold across tensor orders and sparse designs

# 1. Compare dense retention thresholds across 2-way, 3-way, and 4-way arrays
designs <- list(
  matrix_2way = c(20L, 20L),
  cube_3way   = c(20L, 15L, 10L),
  array_4way  = c(10L, 10L, 8L, 6L)
)

res <- do.call(rbind, lapply(names(designs), function(nm) {
  d <- designs[[nm]]
  s_star <- tensor_prediction_threshold(d)
  # Verify exact fixed-point identity: penalty(s_star) == s_star
  chk <- tensor_component_price(d, s_star, ic = "prediction")
  data.frame(
    design    = nm,
    dims      = paste(d, collapse = "x"),
    sf_edge   = round(sum(sqrt(d))^2, 1),
    threshold = round(s_star, 2),
    gap_check = signif(abs(chk$component - s_star), 2)
  )
}))
print(res, row.names = FALSE)

# 2. Dense global factor vs sparse localised hotspot in a 20 x 20 x 12 tensor
full_dims <- c(20L, 20L, 12L)
sub_dims  <- c(6L, 6L, 5L)
code_sub  <- sum(log(full_dims) + lchoose(full_dims, sub_dims))

s_dense  <- tensor_prediction_threshold(full_dims, code = 0)
s_sparse <- tensor_prediction_threshold(sub_dims, code = code_sub)
cat(sprintf("20x20x12 dense threshold = %.1f vs sparse 6x6x5 hotspot threshold = %.1f\n",
            s_dense, s_sparse))
