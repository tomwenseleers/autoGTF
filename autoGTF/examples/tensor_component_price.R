# Adaptive component pricing across prediction vs support criteria,
# sparse Kraft support coding, and heterogeneous Fisher participation
dims <- c(20L, 15L, 12L)
strengths <- c(80, 160, 280, 500)

# 1. Prediction-risk vs component-support penalty on a 20 x 15 x 12 tensor
p_pred <- tensor_component_price(dims, strengths, ic = "prediction")
p_supp <- tensor_component_price(dims, strengths, ic = "support", alpha = 0.05)

summary_tbl <- data.frame(
  strength       = strengths,
  pred_penalty   = round(p_pred$component, 1),
  keep_pred      = strengths > p_pred$component,
  supp_penalty   = round(p_supp$component, 1),
  keep_support   = strengths > p_supp$component
)
print(summary_tbl, row.names = FALSE)

# 2. Sparse co-cluster pricing (6 x 5 x 4 active block inside 20 x 15 x 12)
sub_dims <- c(6L, 5L, 4L)
kraft_code <- sum(log(dims) + lchoose(dims, sub_dims))
p_sparse <- tensor_component_price(sub_dims, strengths, ic = "prediction",
                                   code = kraft_code)
cat(sprintf("Sparse (6x5x4) Kraft code = %.1f nats | penalty at S=280: %.1f (vs dense %.1f)\n",
            kraft_code, p_sparse$component[3L], p_pred$component[3L]))

# 3. Heterogeneous Fisher participation (e.g., uneven counts / missingness)
fracs <- c(0.65, 0.80, 0.55)
p_het <- tensor_component_price(dims, strengths, ic = "prediction",
                                fractions = fracs)
cat(sprintf("Effective df drops from %.1f (uniform) to %.1f (heterogeneous) at S=500\n",
            p_pred$df[4L], p_het$df[4L]))

# 4. Plot adaptive prediction penalty vs squared Fisher strength (showing crossing)
s_grid <- seq(60, 420, length.out = 100L)
curve_pred <- tensor_component_price(dims, s_grid, ic = "prediction")
s_star <- tensor_prediction_threshold(dims)

op <- par(mar = c(4, 4, 2.5, 1))
plot(s_grid, curve_pred$component, type = "l", lwd = 2.5, col = "#00798c",
     ylim = range(c(s_grid, curve_pred$component, p_supp$component[1L])),
     xlab = "Squared Fisher strength (S)", ylab = "Component penalty",
     main = "Adaptive Prediction vs Support Pricing (20 x 15 x 12)")
abline(0, 1, lty = 2, col = "grey45")
abline(h = p_supp$component[1L], lty = 3, lwd = 2, col = "#d1495b")
points(s_star, s_star, pch = 19, cex = 1.2, col = "#edae49")
legend("topleft", bty = "n", lwd = c(2.5, 1, 2, NA), lty = c(1, 2, 3, NA),
       pch = c(NA, NA, NA, 19),
       col = c("#00798c", "grey45", "#d1495b", "#edae49"),
       legend = c("Prediction penalty", "Retention boundary (S = penalty)",
                  "Support threshold (alpha = 0.05)",
                  sprintf("Prediction threshold (S* = %.1f)", s_star)))
par(op)
