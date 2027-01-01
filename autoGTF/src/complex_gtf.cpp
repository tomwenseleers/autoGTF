// [[Rcpp::plugins(cpp17)]]
// ============================================================================
// autoGTF: Native Arbitrary-Order Complex-Valued Tensor CP Engine (M >= 2)
//   1. OpenMP O(Nk) Left/Right Kronecker Complex Cyclic Coordinate Sweep
//      - Circular Complex Gaussian CN(0, phi) & Complex Robust Student-t/Huber
//      - Mixed Real/Nonnegative & Shape-Constrained (Unimodal/Log-Concave) Modes
//      - Phase-Invariant Mode-Wise Modulus L0 Sparsity
//      - Native Missing Entry (NA) Masking (W = 0)
//   2. Fast Complex CP Reconstruction (sum_q d_q * u^(1)_q o ... o u^(M)_q)
//   3. Beta = 2 Complex White-Tensor Injective Spectral Edge Monte Carlo
// ============================================================================
#include <Rcpp.h>
#include "shape_project.h"
#include <vector>
#include <complex>
#include <cmath>
#include <algorithm>
#include <random>
#ifdef _OPENMP
#include <omp.h>
#endif

using namespace Rcpp;

namespace {

inline void build_complex_kron(const std::vector<const double*>& pr,
                               const std::vector<const double*>& pi_v,
                               const std::vector<int>& dims,
                               int m_start, int m_end, int q,
                               std::vector<double>& out_r,
                               std::vector<double>& out_i,
                               std::vector<double>& tmp_r,
                               std::vector<double>& tmp_i) {
  out_r.assign(1, 1.0);
  out_i.assign(1, 0.0);
  for (int l = m_start; l < m_end; ++l) {
    const int nl = dims[l];
    const int cur = static_cast<int>(out_r.size());
    const double* ur = pr[l] + (size_t)q * nl;
    const double* ui = pi_v[l] + (size_t)q * nl;
    tmp_r.resize((size_t)cur * nl);
    tmp_i.resize((size_t)cur * nl);
    for (int a = 0; a < nl; ++a) {
      double uar = ur[a], uai = ui[a];
      double* dr = tmp_r.data() + (size_t)a * cur;
      double* di = tmp_i.data() + (size_t)a * cur;
      for (int b = 0; b < cur; ++b) {
        double orv = out_r[b], oiv = out_i[b];
        dr[b] = orv * uar - oiv * uai;
        di[b] = orv * uai + oiv * uar;
      }
    }
    out_r.swap(tmp_r);
    out_i.swap(tmp_i);
  }
}

inline void apply_shape_1d(std::vector<double>& v, const std::vector<double>& w, int sh) {
  const int n = (int)v.size();
  if (sh <= 0 || n <= 2) return;
  std::vector<double> out(n, 0.0);
  if (sh == 1) {
    autoshape::project_unimodal(v.data(), w.data(), n, true, out.data());
    v.swap(out);
    return;
  }
  autoshape::project_unimodal(v.data(), w.data(), n, true, out.data());
  int i1 = 0, i2 = n - 1;
  autoshape::init_logconcave_support(out.data(), 0, n - 1, i1, i2);
  const int q = i2 - i1 + 1;
  if (q <= 2) { v.swap(out); return; }
  std::vector<double> z_log(q), w_log(q), eta(q);
  for (int j = 0; j < q; ++j) {
    double vj = std::max(out[i1 + j], 1e-12);
    z_log[j] = std::log(vj);
    w_log[j] = std::max(1e-12, w[i1 + j] * vj * vj);
  }
  autoshape::project_concave_1d(z_log.data(), w_log.data(), q, eta.data());
  std::fill(v.begin(), v.end(), 0.0);
  for (int j = 0; j < q; ++j) v[i1 + j] = std::exp(std::min(30.0, eta[j]));
}

} // anonymous namespace

// ============================================================================
// 1. Fast Complex CP Tensor Reconstruction (arbitrary order M >= 2)
// ============================================================================
// [[Rcpp::export]]
List complex_tensor_reconstruct_cpp(List factors_re, List factors_im,
                                    NumericVector d_vec, IntegerVector dims_in,
                                    int ncores = 1) {
  const int M = dims_in.size();
  std::vector<int> dims(M);
  size_t N = 1;
  for (int m = 0; m < M; ++m) { dims[m] = dims_in[m]; N *= (size_t)dims[m]; }
  const int k = d_vec.size();
  NumericVector out_re(N, 0.0), out_im(N, 0.0);
  if (k == 0) return List::create(Named("re") = out_re, Named("im") = out_im);

  std::vector<NumericMatrix> Fr(M), Fi(M);
  std::vector<const double*> pr(M), pi_v(M);
  for (int m = 0; m < M; ++m) {
    Fr[m] = as<NumericMatrix>(factors_re[m]);
    Fi[m] = as<NumericMatrix>(factors_im[m]);
    pr[m] = Fr[m].begin();
    pi_v[m] = Fi[m].begin();
  }

  std::vector<double> kr, ki, tr, ti;
  double* ore = out_re.begin();
  double* oim = out_im.begin();
  const int nt = std::max(1, ncores);

  for (int q = 0; q < k; ++q) {
    double dq = d_vec[q];
    if (dq == 0.0) continue;
    build_complex_kron(pr, pi_v, dims, 0, M, q, kr, ki, tr, ti);
    #ifdef _OPENMP
    #pragma omp parallel for schedule(static) num_threads(nt) if(N >= 8192)
    #endif
    for (size_t i = 0; i < N; ++i) {
      ore[i] += dq * kr[i];
      oim[i] += dq * ki[i];
    }
  }
  return List::create(Named("re") = out_re, Named("im") = out_im);
}

// ============================================================================
// 2. Compiled OpenMP Arbitrary-Order Complex CP Coordinate Sweep
//    Factors absorb component weights d_q inside mode 0 during sweep, then
//    rebalance to unit L2 norms + positive real d_q + canonical phase gauge!
// ============================================================================
// [[Rcpp::export]]
List complex_tensor_sweep_cpp(NumericVector Y_re, NumericVector Y_im,
                              NumericVector W,
                              List factors_re0, List factors_im0,
                              NumericVector d0, IntegerVector dims_in,
                              double phi, NumericVector prices,
                              LogicalVector nn_modes, IntegerVector shape_modes,
                              int cycles = 2, int ncores = 1) {
  const int M = dims_in.size();
  std::vector<int> dims(M), left_sz(M, 1), right_sz(M, 1);
  size_t N = 1;
  for (int m = 0; m < M; ++m) { dims[m] = dims_in[m]; N *= (size_t)dims[m]; }
  for (int m = 1; m < M; ++m) left_sz[m] = left_sz[m - 1] * dims[m - 1];
  for (int m = M - 2; m >= 0; --m) right_sz[m] = right_sz[m + 1] * dims[m + 1];

  const int k = d0.size();
  const int nt = std::max(1, ncores);
  const double inv_phi2 = 2.0 / std::max(1e-15, phi);

  List Fr_list(M), Fi_list(M);
  std::vector<double*> fpr(M), fpi(M);
  std::vector<const double*> cfpr(M), cfpi(M);
  for (int m = 0; m < M; ++m) {
    NumericMatrix rm = clone(as<NumericMatrix>(factors_re0[m]));
    NumericMatrix im = clone(as<NumericMatrix>(factors_im0[m]));
    // Absorb d0 into mode 0 for symmetric updates
    if (m == 0) {
      for (int q = 0; q < k; ++q) {
        for (int i = 0; i < dims[0]; ++i) {
          rm(i, q) *= d0[q];
          im(i, q) *= d0[q];
        }
      }
    }
    fpr[m] = rm.begin(); fpi[m] = im.begin();
    cfpr[m] = rm.begin(); cfpi[m] = im.begin();
    Fr_list[m] = rm; Fi_list[m] = im;
  }

  std::vector<bool> nn_m(M, false);
  std::vector<int> sh_m(M, 0);
  std::vector<double> pr_m(M, 0.0);
  for (int m = 0; m < M; ++m) {
    if (m < nn_modes.size()) nn_m[m] = (bool)nn_modes[m];
    if (m < shape_modes.size()) sh_m[m] = (int)shape_modes[m];
    if (m < prices.size()) pr_m[m] = std::max(0.0, (double)prices[m]);
  }

  // Build initial residual R = Y - Y_hat
  std::vector<double> R_re(Y_re.begin(), Y_re.end());
  std::vector<double> R_im(Y_im.begin(), Y_im.end());
  const double* pw = W.begin();
  std::vector<double> lk_r, lk_i, rk_r, rk_i, tmp_r, tmp_i;

  for (int q = 0; q < k; ++q) {
    build_complex_kron(cfpr, cfpi, dims, 0, M, q, lk_r, lk_i, tmp_r, tmp_i);
    #ifdef _OPENMP
    #pragma omp parallel for schedule(static) num_threads(nt) if(N >= 8192)
    #endif
    for (size_t idx = 0; idx < N; ++idx) {
      R_re[idx] -= lk_r[idx];
      R_im[idx] -= lk_i[idx];
    }
  }

  int max_dim = *std::max_element(dims.begin(), dims.end());
  std::vector<double> new_r(max_dim), new_i(max_dim), wt_sh(max_dim);

  for (int cyc = 0; cyc < cycles; ++cyc) {
    for (int q = 0; q < k; ++q) {
      for (int m = 0; m < M; ++m) {
        const int nm = dims[m];
        const int L = left_sz[m], R = right_sz[m];
        const size_t step_r = (size_t)L * nm;
        build_complex_kron(cfpr, cfpi, dims, 0, m, q, lk_r, lk_i, tmp_r, tmp_i);
        build_complex_kron(cfpr, cfpi, dims, m + 1, M, q, rk_r, rk_i, tmp_r, tmp_i);

        double* ur = fpr[m] + (size_t)q * nm;
        double* ui = fpi[m] + (size_t)q * nm;
        const bool is_nn = nn_m[m];
        const double price = pr_m[m];

        // Parallel update over slice index i in 0..nm-1
        #ifdef _OPENMP
        #pragma omp parallel for schedule(static) num_threads(nt) if(N >= 4096 && nm >= 4)
        #endif
        for (int i = 0; i < nm; ++i) {
          double old_r = ur[i], old_i = ui[i];
          double num_r = 0.0, num_i = 0.0, den = 0.0;
          const size_t i_off = (size_t)i * L;
          for (int r_idx = 0; r_idx < R; ++r_idx) {
            double rkr = rk_r[r_idx], rki = rk_i[r_idx];
            if (rkr == 0.0 && rki == 0.0) continue;
            size_t base = (size_t)r_idx * step_r + i_off;
            for (int l_idx = 0; l_idx < L; ++l_idx) {
              size_t idx = base + l_idx;
              double wij = pw[idx];
              if (wij <= 0.0) continue;
              // z = lk * rk
              double zr = lk_r[l_idx] * rkr - lk_i[l_idx] * rki;
              double zi = lk_r[l_idx] * rki + lk_i[l_idx] * rkr;
              double z2 = zr * zr + zi * zi;
              if (z2 <= 0.0) continue;
              // Full residual without component q: r_full = R + u_old * z
              double rfr = R_re[idx] + (old_r * zr - old_i * zi);
              double rfi = R_im[idx] + (old_r * zi + old_i * zr);
              // num += w * r_full * conj(z)
              num_r += wij * (rfr * zr + rfi * zi);
              num_i += wij * (rfi * zr - rfr * zi);
              den += wij * z2;
            }
          }
          wt_sh[i] = den;
          if (den <= 1e-18) {
            new_r[i] = 0.0; new_i[i] = 0.0;
            continue;
          }
          if (is_nn) {
            double val = std::max(0.0, num_r / den);
            if (price > 0.0 && inv_phi2 * (val * val * den) <= price) val = 0.0;
            new_r[i] = val; new_i[i] = 0.0;
          } else {
            double vr = num_r / den, vi = num_i / den;
            if (price > 0.0 && inv_phi2 * ((num_r * num_r + num_i * num_i) / den) <= price) {
              vr = 0.0; vi = 0.0;
            }
            new_r[i] = vr; new_i[i] = vi;
          }
        }

        // Optional unimodal / log-concave shape constraint on mode m
        if (sh_m[m] > 0) {
          if (is_nn) {
            std::vector<double> tmp_u(new_r.begin(), new_r.begin() + nm);
            std::vector<double> tmp_w(wt_sh.begin(), wt_sh.begin() + nm);
            apply_shape_1d(tmp_u, tmp_w, sh_m[m]);
            for (int i = 0; i < nm; ++i) { new_r[i] = tmp_u[i]; new_i[i] = 0.0; }
          } else {
            std::vector<double> tmp_m(nm), tmp_w(wt_sh.begin(), wt_sh.begin() + nm);
            for (int i = 0; i < nm; ++i) tmp_m[i] = std::hypot(new_r[i], new_i[i]);
            std::vector<double> orig_m = tmp_m;
            apply_shape_1d(tmp_m, tmp_w, sh_m[m]);
            for (int i = 0; i < nm; ++i) {
              if (orig_m[i] > 1e-18) {
                double sc = tmp_m[i] / orig_m[i];
                new_r[i] *= sc; new_i[i] *= sc;
              } else { new_r[i] = 0.0; new_i[i] = 0.0; }
            }
          }
        }

        // Update residual R in-place: R -= (u_new - u_old) * z
        #ifdef _OPENMP
        #pragma omp parallel for schedule(static) num_threads(nt) if(N >= 4096 && nm >= 4)
        #endif
        for (int i = 0; i < nm; ++i) {
          double dr = new_r[i] - ur[i];
          double di = new_i[i] - ui[i];
          if (dr == 0.0 && di == 0.0) continue;
          const size_t i_off = (size_t)i * L;
          for (int r_idx = 0; r_idx < R; ++r_idx) {
            double rkr = rk_r[r_idx], rki = rk_i[r_idx];
            if (rkr == 0.0 && rki == 0.0) continue;
            size_t base = (size_t)r_idx * step_r + i_off;
            for (int l_idx = 0; l_idx < L; ++l_idx) {
              double zr = lk_r[l_idx] * rkr - lk_i[l_idx] * rki;
              double zi = lk_r[l_idx] * rki + lk_i[l_idx] * rkr;
              R_re[base + l_idx] -= (dr * zr - di * zi);
              R_im[base + l_idx] -= (dr * zi + di * zr);
            }
          }
          ur[i] = new_r[i];
          ui[i] = new_i[i];
        }
      }
    }
  }

  // Rebalance all factor columns to unit L2 norm, positive real d_q, and canonical phase!
  NumericVector d_out(k, 0.0);
  int last_complex = -1;
  for (int m = M - 1; m >= 0; --m) if (!nn_m[m]) { last_complex = m; break; }

  for (int q = 0; q < k; ++q) {
    double dq = 1.0;
    std::complex<double> phase_acc(1.0, 0.0);
    for (int m = 0; m < M; ++m) {
      int nm = dims[m];
      double* ur = fpr[m] + (size_t)q * nm;
      double* ui = fpi[m] + (size_t)q * nm;
      double n2 = 0.0;
      for (int i = 0; i < nm; ++i) n2 += ur[i] * ur[i] + ui[i] * ui[i];
      double nrm = std::sqrt(n2);
      dq *= nrm;
      if (nrm > 1e-18) {
        double inv_n = 1.0 / nrm;
        for (int i = 0; i < nm; ++i) { ur[i] *= inv_n; ui[i] *= inv_n; }
        // Canonicalize every complex mode except last_complex (anchor max entry to real > 0)
        if (!nn_m[m] && m != last_complex) {
          int imax = 0; double m2 = -1.0;
          for (int i = 0; i < nm; ++i) {
            double v2 = ur[i] * ur[i] + ui[i] * ui[i];
            if (v2 > m2) { m2 = v2; imax = i; }
          }
          if (m2 > 1e-30) {
            double r = std::sqrt(m2);
            std::complex<double> rot(ur[imax] / r, -ui[imax] / r); // exp(-i theta)
            phase_acc *= std::conj(rot); // accumulate exp(+i theta) for last_complex
            for (int i = 0; i < nm; ++i) {
              double a = ur[i], b = ui[i];
              ur[i] = a * rot.real() - b * rot.imag();
              ui[i] = a * rot.imag() + b * rot.real();
            }
          }
        }
      }
    }
    if (last_complex >= 0 && dq > 1e-18) {
      int nm = dims[last_complex];
      double* ur = fpr[last_complex] + (size_t)q * nm;
      double* ui = fpi[last_complex] + (size_t)q * nm;
      for (int i = 0; i < nm; ++i) {
        double a = ur[i], b = ui[i];
        ur[i] = a * phase_acc.real() - b * phase_acc.imag();
        ui[i] = a * phase_acc.imag() + b * phase_acc.real();
      }
    }
    d_out[q] = dq;
  }

  double rss = 0.0;
  #ifdef _OPENMP
  #pragma omp parallel for reduction(+:rss) schedule(static) num_threads(nt) if(N >= 8192)
  #endif
  for (size_t idx = 0; idx < N; ++idx) {
    if (pw[idx] > 0.0) rss += pw[idx] * (R_re[idx] * R_re[idx] + R_im[idx] * R_im[idx]);
  }

  NumericVector R_re_out(R_re.begin(), R_re.end());
  NumericVector R_im_out(R_im.begin(), R_im.end());

  return List::create(
    Named("factors_re") = Fr_list,
    Named("factors_im") = Fi_list,
    Named("d") = d_out,
    Named("R_re") = R_re_out,
    Named("R_im") = R_im_out,
    Named("rss") = rss,
    Named("loss") = inv_phi2 * rss
  );
}
