# Mathematical Theory & Calibration

## 1. Unified Exponential-Family Tensor Objective

Let \mathcal{Y} \in \mathbb{R}^{n_1 \times \dots \times n_M} be an
order-M response tensor (M \ge 2) with observation weights w\_{i_1 \dots
i_M} \ge 0 (where w = 0 encodes missing `NA` entries and positive
integers encode binomial trial counts). Under an exponential dispersion
family with inverse link h, variance function V(\mu), unit deviance d(y,
\mu), and dispersion \phi \> 0, `bestrankGTF` minimises the penalised
scaled deviance

Q(\Theta) = \frac{1}{\phi} \sum\_{i : w_i \> 0} w_i \\
d\\\bigl(\mathcal{Y}\_i,\\ h(\eta_i)\bigr) + \sum\_{q=1}^{k} P_q.

## 2. Finite-Sample Random-Tensor Noise Edge (Sudakov–Fernique + Borell–TIS)

For an order-M standard Gaussian noise tensor \mathcal{E} \in
\mathbb{R}^{n_1 \times \dots \times n_M}, fitting a rank-one component
reduces the scaled deviance by the squared injective tensor norm

\\\mathcal{E}\\\_\sigma^2 = \sup\_{\\u^{(1)}\\\_2 = \dots =
\\u^{(M)}\\\_2 = 1} \left\langle \mathcal{E},\\ u^{(1)} \otimes \dots
\otimes u^{(M)} \right\rangle^2.

**Proposition (Finite-Sample Tensor Noise Envelope).** *For every order
M \ge 2, every shape (n_1,\dots,n_M), and every \alpha \in (0,1),*

\mathbb{E}\\\mathcal{E}\\\_\sigma \le \sum\_{m=1}^{M} \sqrt{n_m}, \qquad
\mathbb{P}\\\left(\\\mathcal{E}\\\_\sigma \ge \sum\_{m=1}^{M}
\sqrt{n_m} + \sqrt{2\log(1/\alpha)}\right) \le \alpha.

*Proof sketch.* Define X(u) = \langle \mathcal{E}, \bigotimes\_{m=1}^M
u^{(m)} \rangle and the decoupled Gaussian process Y(u) = \sum\_{m=1}^M
\langle g^{(m)}, u^{(m)} \rangle with independent g^{(m)} \sim
\mathcal{N}(0, I\_{n_m}). With a_m = \langle u^{(m)}, v^{(m)} \rangle
\in \[-1, 1\], induction on M gives 1 - \prod\_{m=1}^M a_m \le
\sum\_{m=1}^M (1 - a_m) because (1 - P)(1 - a_M) \ge 0 whenever P, a_M
\in \[-1, 1\]. Hence \mathbb{E}\[(X(u) - X(v))^2\] \le
\mathbb{E}\[(Y(u) - Y(v))^2\] for all u, v, so Sudakov–Fernique yields
\mathbb{E}\\\mathcal{E}\\\_\sigma \le \sum\_{m=1}^M
\mathbb{E}\\g^{(m)}\\\_2 \le \sum\_{m=1}^M \sqrt{n_m}. Finally,
\mathcal{E} \mapsto \\\mathcal{E}\\\_\sigma is 1-Lipschitz in Frobenius
norm, so the Borell–TIS inequality gives the exponential tail bound.

## 3. Prediction Risk vs. Support Recovery Penalties

Let a_1, \dots, a_M be the signal-weighted effective mode dimensions of
component q computed from the frozen null Fisher-information tensor
\mathcal{W}\_i = w_i h'(\eta^0_i)^2 / (\phi V(h(\eta^0_i))), with d_1 =
\sum\_{m=1}^M a_m, E_0 = (\sum\_{m=1}^M \sqrt{a_m})^2, R_0 = E_0 - d_1,
and sparse-mode Kraft code C = \sum\_{m \in \mathcal{S}}(\log n_m +
\log\binom{n_m}{s_m}).

- **Prediction (`ic = "prediction"`)**: Q\_{\mathrm{pred}} =
  2\\\left(d_1 + \frac{R_0^2}{2\tau} + C\right), \qquad \tau = \frac{g +
  \sqrt{\max(0, g^2 - R_0^2)}}{2}, \quad g = \max(R_0, S - d_1). At M =
  2, R_0 = 2\sqrt{a_1 a_2} and Q\_{\mathrm{pred}} reduces identically to
  Gavish–Donoho optimal hard thresholding. For any M \ge 2 and large S,
  Q\_{\mathrm{pred}} \to 2(d_1 + C).
- **Support (`ic = "support"`)**: Q\_{\mathrm{sup}} =
  \left(\sum\_{m=1}^M \sqrt{a_m} + \sqrt{2(C +
  \log(1/\alpha))}\right)^2, or the tighter finite-sample white-tensor
  Monte Carlo quantile via `null_draws > 0`.

## 4. Why Naive Tensor Chen–Li Overfits Moderate Tensors

Extending the matrix Chen–Li penalty \max(n, p)\log(\min(n, p)) directly
to order-M tensors as \max_m(n_m)\log(N / \max_m n_m) grows as (M -
1)n\log n for balanced n \times \dots \times n tensors, whereas the
white-noise squared injective norm grows as \approx c_M^2 n \approx
(0.8\text{--}0.9)^2 M^2 n. Consequently, naive Chen–Li sits *below* the
noise floor whenever (M - 1)\log n \< c_M^2 M^2 (for M = 3, most tensors
with n \< 60; for M = 4, virtually all practical tensors), causing
systematic rank overestimation.

## 5. Border-Rank Degeneracy vs. Nonnegative CP Well-Posedness

In unconstrained real CP (M \ge 3), pairs of components can diverge with
opposing signs while approximating a border-rank limit (“swamps”).
`bestrankGTF` guards against this by monitoring pairwise Kruskal
congruence and norm blow-up (`ridge_guard = TRUE`). Under
`nonnegative = TRUE`, all outer products are nonnegative and a best
nonnegative rank-k approximation always exists (Lim & Comon, 2009),
making Bregman NTF provably free of border-rank degeneracy.
