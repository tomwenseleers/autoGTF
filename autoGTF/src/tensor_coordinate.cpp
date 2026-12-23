// [[Rcpp::plugins(cpp17)]]
#include <Rcpp.h>
#include <vector>
#include <cmath>
#include <limits>
#include <algorithm>
#ifdef _OPENMP
#include <omp.h>
#endif

namespace {

struct GTFModel {
  // 0 Gaussian, 1 Poisson, 2 binomial, 3 Gamma, 4 IG, 5 NB2.
  int family, link;
  double theta, lo, hi, phi;
  explicit GTFModel(Rcpp::NumericVector cfg)
      : family(static_cast<int>(cfg[0])),
        link(static_cast<int>(cfg[1])),
        theta(cfg[2]),
        lo(cfg[3]),
        hi(cfg[4]),
        phi(cfg[5]) {}

  inline double mean(double e, double& d) const {
    double a = 0., m = 0.;
    switch (link) {
      case 0: d = 1.; return e;
      case 1: d = std::exp(e); return d;
      case 2: d = -1. / (e * e); return 1. / e;
      case 3: d = 2. * e; return e * e;
      case 4:
        a = std::exp(-std::abs(e));
        d = a / ((1. + a) * (1. + a));
        return e >= 0. ? 1. / (1. + a) : a / (1. + a);
      case 5:
        d = std::exp(-0.5 * e * e) * 0.39894228040143267794;
        return 0.5 * std::erfc(-e * 0.70710678118654752440);
      case 6:
        a = std::exp(e);
        d = a * std::exp(-a);
        return -std::expm1(-a);
      case 7:
        d = 1. / (M_PI * (1. + e * e));
        return 0.5 + std::atan(e) / M_PI;
      default:
        m = 1. / std::sqrt(e);
        d = -m / (2. * e);
        return m;
    }
  }

  inline double var(double m) const {
    switch (family) {
      case 0: return 1.;
      case 1: return m;
      case 2: return m * (1. - m);
      case 3: return m * m;
      case 4: return m * m * m;
      default: return m * (1. + m / theta);
    }
  }

  inline double dev(double y, double m) const {
    double z = y - m;
    switch (family) {
      case 0: return z * z;
      case 1: return 2. * ((y > 0. ? y * std::log(y / m) : 0.) - z);
      case 2: return -2. * ((y > 0. ? y * std::log(m) : 0.) + (y < 1. ? (1. - y) * std::log1p(-m) : 0.));
      case 3: return 2. * (z / m - std::log(y / m));
      case 4: return z * z / (y * m * m);
      default: return 2. * ((y > 0. ? y * std::log(y / m) : 0.) - (y + theta) * std::log1p(z / (m + theta)));
    }
  }

  inline bool valid(double e) const {
    return std::isfinite(e) && e >= lo && e <= hi && !(link == 2 && std::abs(e) < 1e-12);
  }
};

// Build outer product of columns q for modes in [m_start, m_end).
inline void build_kron(const std::vector<const double*>& ptrs,
                       const std::vector<int>& dims,
                       int m_start, int m_end, int q,
                       std::vector<double>& out,
                       std::vector<double>& tmp) {
  out.assign(1, 1.0);
  for (int l = m_start; l < m_end; ++l) {
    const int nl = dims[l];
    const int cur = static_cast<int>(out.size());
    const double* u = ptrs[l] + static_cast<size_t>(q) * nl;
    tmp.resize(static_cast<size_t>(cur) * nl);
    for (int a = 0; a < nl; ++a) {
      const double ua = u[a];
      double* dst = tmp.data() + static_cast<size_t>(a) * cur;
      for (int b = 0; b < cur; ++b) dst[b] = out[b] * ua;
    }
    out.swap(tmp);
  }
}

}  // namespace

// Arbitrary-order cyclic Fisher/Newton scoring sweep for Generalised CP (GCP)
// tensors. Supports missing entries (w[idx] == 0), nonnegativity, mode-wise L0
// sparsity, exact Gaussian HALS, self-bounded log-curvature 1-step monotone
// Newton descent, and general safeguarded backtracking. OpenMP parallelises
// independent mode coordinates while keeping summation order bit-identical.
// [[Rcpp::export]]
Rcpp::List tensor_coordinate_sweep(
    Rcpp::NumericVector y,
    Rcpp::NumericVector w,
    Rcpp::NumericVector eta0,
    Rcpp::List factors0,
    Rcpp::IntegerVector dims_in,
    Rcpp::NumericVector cfg,
    Rcpp::NumericVector prices,
    bool positive,
    int cycles,
    int mode_sel = 0,
    int ncores = 1) {

  GTFModel M(cfg);
  const int nmodes = dims_in.size();
  if (nmodes < 2) Rcpp::stop("Tensor must have at least two modes.");
  std::vector<int> dims(nmodes);
  long long Nll = 1;
  for (int m = 0; m < nmodes; ++m) {
    dims[m] = dims_in[m];
    Nll *= dims[m];
  }
  if (Nll > 2147483647LL) Rcpp::stop("Dense tensor kernel requires fewer than 2^31 cells.");
  const int N = static_cast<int>(Nll);
  if (y.size() != N || w.size() != N || eta0.size() != N)
    Rcpp::stop("Tensor y, w, and eta lengths must match prod(dims).");

  Rcpp::NumericVector eta = Rcpp::clone(eta0);
  Rcpp::List factors(nmodes);
  std::vector<double*> fptrs(nmodes);
  std::vector<const double*> cfptrs(nmodes);
  int k = 0;
  for (int m = 0; m < nmodes; ++m) {
    Rcpp::NumericMatrix Um = Rcpp::clone(Rcpp::as<Rcpp::NumericMatrix>(factors0[m]));
    if (m == 0) k = Um.ncol();
    else if (Um.ncol() != k) Rcpp::stop("All factor matrices must have the same number of columns.");
    if (Um.nrow() != dims[m]) Rcpp::stop("Factor matrix row count must match tensor mode dimension.");
    fptrs[m] = Um.begin();
    cfptrs[m] = Um.begin();
    factors[m] = Um;
  }
  if (k == 0) {
    return Rcpp::List::create(Rcpp::_["factors"] = factors, Rcpp::_["eta"] = eta);
  }

  if (ncores < 1) ncores = 1;
  const bool use_omp = (ncores > 1) && (Nll >= 4096LL);
  const bool gauss_exact = (M.family == 0 && M.link == 0 && !std::isfinite(M.lo) && !std::isfinite(M.hi));
  const bool logcurv_family = (M.family == 1 && M.link == 1) ||
                              (M.family == 2 && M.link == 4) ||
                              (M.family == 5 && M.link == 1) ||
                              (M.family == 3 && M.link == 1);

  const double *py = y.begin(), *pw = w.begin();
  double *pe = eta.begin();

  // Precompute strides per mode.
  std::vector<int> inner_v(nmodes), outer_v(nmodes), stride_out_v(nmodes);
  {
    int acc = 1;
    for (int m = 0; m < nmodes; ++m) {
      inner_v[m] = acc;
      acc *= dims[m];
      stride_out_v[m] = acc;
      outer_v[m] = N / acc;
    }
  }

  std::vector<double> left, right, ktmp;
  std::vector<int> nz_left, nz_right;
  std::vector<double> gvec, hvec, lowvec, highvec, stepv;
  std::vector<int> fb;

  // Determine mode visitation order (0 = all modes, 1..nmodes = single mode).
  std::vector<int> mode_order;
  if (mode_sel >= 1 && mode_sel <= nmodes) {
    mode_order.push_back(mode_sel - 1);
  } else {
    for (int m = nmodes - 1; m >= 0; --m) mode_order.push_back(m);
  }

  for (int pass = 0; pass < cycles; ++pass) {
    if (pass == 0) Rcpp::checkUserInterrupt();
    double maxchange = 0.;

    for (int m : mode_order) {
      const int nm = dims[m];
      const int inner = inner_v[m];
      const int outer = outer_v[m];
      const int stride_out = stride_out_v[m];
      const double price = M.phi * prices[m];
      const double threshold = price * (1. + 8. * std::numeric_limits<double>::epsilon());
      const bool certify = (price == 0.) && logcurv_family;

      for (int q = 0; q < k; ++q) {
        double* b = fptrs[m] + static_cast<size_t>(q) * nm;
        build_kron(cfptrs, dims, 0, m, q, left, ktmp);
        build_kron(cfptrs, dims, m + 1, nmodes, q, right, ktmp);

        nz_left.clear();
        double max_l = 0.;
        for (int i = 0; i < inner; ++i) {
          if (left[i] != 0.) {
            nz_left.push_back(i);
            max_l = std::max(max_l, std::abs(left[i]));
          }
        }
        nz_right.clear();
        double max_r = 0.;
        for (int i = 0; i < outer; ++i) {
          if (right[i] != 0.) {
            nz_right.push_back(i);
            max_r = std::max(max_r, std::abs(right[i]));
          }
        }
        if (nz_left.empty() || nz_right.empty()) {
          std::fill(b, b + nm, 0.);
          continue;
        }
        const int nl_nz = static_cast<int>(nz_left.size());
        const int nr_nz = static_cast<int>(nz_right.size());
        const double maxx = max_l * max_r;

        auto fallback_update = [&](int j) -> double {
          double old = b[j], g = 0., h = 0., loss = 0., zero = 0.;
          double lower = positive ? 0. : -INFINITY, upper = INFINITY;
          for (int ro = 0; ro < nr_nz; ++ro) {
            const int io = nz_right[ro];
            const double xr = right[io];
            const int base_idx = io * stride_out + j * inner;
            for (int ri = 0; ri < nl_nz; ++ri) {
              const int ii = nz_left[ri];
              const double xi = left[ii] * xr;
              const int a = base_idx + ii;
              const double e = pe[a];
              const double base = e - old * xi;
              const double l = (M.lo - base) / xi;
              const double u = (M.hi - base) / xi;
              lower = std::max(lower, std::min(l, u));
              upper = std::min(upper, std::max(l, u));
              const double wa = pw[a];
              if (wa <= 0.) continue;
              double d;
              const double mv = M.mean(e, d);
              const double t = wa * d / M.var(mv);
              g += xi * t * (py[a] - mv);
              h += xi * xi * t * d;
              loss += wa * M.dev(py[a], mv);
              if (price > 0. && old != 0.) {
                zero += M.valid(base) ? wa * M.dev(py[a], M.mean(base, d)) : INFINITY;
              }
            }
          }
          if (!(h > 0.) || !std::isfinite(g) || lower > upper) return 0.;
          if (old == 0.) zero = loss;
          double v = std::max(lower, std::min(upper, old + g / h));
          double value = loss;
          for (int bt = 0; bt <= 25; ++bt) {
            value = 0.;
            bool ok = true;
            for (int ro = 0; ro < nr_nz && ok; ++ro) {
              const int io = nz_right[ro];
              const double xr = right[io];
              const int base_idx = io * stride_out + j * inner;
              for (int ri = 0; ri < nl_nz; ++ri) {
                const int ii = nz_left[ri];
                const double xi = left[ii] * xr;
                const int a = base_idx + ii;
                const double t = pe[a] + xi * (v - old);
                if (!M.valid(t)) { ok = false; break; }
                const double wa = pw[a];
                if (wa > 0.) {
                  double d;
                  value += wa * M.dev(py[a], M.mean(t, d));
                }
              }
            }
            if (ok && std::isfinite(value) && value <= loss) break;
            if (bt == 25) { v = old; value = loss; break; }
            v = 0.5 * (old + v);
          }
          if (price > 0. && zero - value <= price) v = 0.;
          const double st = v - old;
          if (st == 0.) return 0.;
          double chg = 0.;
          for (int ro = 0; ro < nr_nz; ++ro) {
            const int io = nz_right[ro];
            const double xr = right[io] * st;
            const int base_idx = io * stride_out + j * inner;
            for (int ri = 0; ri < nl_nz; ++ri) {
              const int ii = nz_left[ri];
              const double delta = left[ii] * xr;
              pe[base_idx + ii] += delta;
              chg = std::max(chg, std::abs(delta));
            }
          }
          b[j] = v;
          return chg;
        };

        // Fast path 1: Exact closed-form Gaussian identity (supports w == 0, NTF, L0-sparse).
        if (gauss_exact) {
          double sum_l2 = 0., sum_r2 = 0.;
          for (int ri = 0; ri < nl_nz; ++ri) { double v = left[nz_left[ri]]; sum_l2 += v * v; }
          for (int ro = 0; ro < nr_nz; ++ro) { double v = right[nz_right[ro]]; sum_r2 += v * v; }
          const double h_full = sum_l2 * sum_r2;
          if (inner == 1) {
            // Mode 0: j is contiguous in memory.
            gvec.assign(nm, 0.);
            hvec.assign(nm, 0.);
#ifdef _OPENMP
            #pragma omp parallel num_threads(ncores) if (use_omp && nm >= 32)
            {
              const int tid = omp_get_thread_num();
              const int nth = omp_get_num_threads();
              const int j0 = (nm * tid) / nth;
              const int j1 = (nm * (tid + 1)) / nth;
              for (int ro = 0; ro < nr_nz; ++ro) {
                const int io = nz_right[ro];
                const double xi = right[io], xi2 = xi * xi;
                const double *yi = py + io * nm, *wi = pw + io * nm, *ei = pe + io * nm;
                for (int j = j0; j < j1; ++j) {
                  const double wj = wi[j];
                  if (wj > 0.) {
                    gvec[j] += wj * xi * (yi[j] - ei[j]);
                    hvec[j] += wj * xi2;
                  }
                }
              }
            }
#else
            for (int ro = 0; ro < nr_nz; ++ro) {
              const int io = nz_right[ro];
              const double xi = right[io], xi2 = xi * xi;
              const double *yi = py + io * nm, *wi = pw + io * nm, *ei = pe + io * nm;
              for (int j = 0; j < nm; ++j) {
                const double wj = wi[j];
                if (wj > 0.) {
                  gvec[j] += wj * xi * (yi[j] - ei[j]);
                  hvec[j] += wj * xi2;
                }
              }
            }
#endif
            stepv.assign(nm, 0.);
            bool anychg = false;
            for (int j = 0; j < nm; ++j) {
              const double h = hvec[j];
              if (!(h > 0.) || !std::isfinite(gvec[j])) continue;
              const double old = b[j];
              double v = 0.;
              if (h_full > 0. && h < 0.005 * h_full) {
                // Weakly observed / block-masked slice: damp to prevent unobserved-corner spikes
                v = (old * h + gvec[j]) / (h + 0.02 * h_full);
              } else {
                v = old + gvec[j] / h;
              }
              if (positive && v < 0.) v = 0.;
              if (price > 0. && h * v * v <= threshold) v = 0.;
              const double st = v - old;
              if (st != 0.) {
                b[j] = v;
                stepv[j] = st;
                anychg = true;
                maxchange = std::max(maxchange, maxx * std::abs(st));
              }
            }
            if (anychg) {
#ifdef _OPENMP
              #pragma omp parallel num_threads(ncores) if (use_omp && nm >= 32)
              {
                const int tid = omp_get_thread_num();
                const int nth = omp_get_num_threads();
                const int j0 = (nm * tid) / nth;
                const int j1 = (nm * (tid + 1)) / nth;
                for (int ro = 0; ro < nr_nz; ++ro) {
                  const int io = nz_right[ro];
                  const double xi = right[io];
                  double* ei = pe + io * nm;
                  for (int j = j0; j < j1; ++j) {
                    if (stepv[j] != 0.) ei[j] += xi * stepv[j];
                  }
                }
              }
#else
              for (int ro = 0; ro < nr_nz; ++ro) {
                const int io = nz_right[ro];
                const double xi = right[io];
                double* ei = pe + io * nm;
                for (int j = 0; j < nm; ++j) {
                  if (stepv[j] != 0.) ei[j] += xi * stepv[j];
                }
              }
#endif
            }
          } else {
            // Mode m > 0: parallelise over disjoint j slices.
#ifdef _OPENMP
            #pragma omp parallel for schedule(static) num_threads(ncores) reduction(max:maxchange) if (use_omp && nm >= 8)
#endif
            for (int j = 0; j < nm; ++j) {
              double g = 0., h = 0.;
              for (int ro = 0; ro < nr_nz; ++ro) {
                const int io = nz_right[ro];
                const double xr = right[io];
                const int base_idx = io * stride_out + j * inner;
                const double *yj = py + base_idx, *wj = pw + base_idx, *ej = pe + base_idx;
                for (int ri = 0; ri < nl_nz; ++ri) {
                  const int ii = nz_left[ri];
                  const double wa = wj[ii];
                  if (wa > 0.) {
                    const double xi = left[ii] * xr;
                    g += wa * xi * (yj[ii] - ej[ii]);
                    h += wa * xi * xi;
                  }
                }
              }
              if (!(h > 0.) || !std::isfinite(g)) continue;
              const double old = b[j];
              double v = 0.;
              if (h_full > 0. && h < 0.005 * h_full) {
                v = (old * h + g) / (h + 0.02 * h_full);
              } else {
                v = old + g / h;
              }
              if (positive && v < 0.) v = 0.;
              if (price > 0. && h * v * v <= threshold) v = 0.;
              const double st = v - old;
              if (st != 0.) {
                for (int ro = 0; ro < nr_nz; ++ro) {
                  const int io = nz_right[ro];
                  const double xr = right[io] * st;
                  double* ej = pe + io * stride_out + j * inner;
                  for (int ri = 0; ri < nl_nz; ++ri) {
                    const int ii = nz_left[ri];
                    ej[ii] += left[ii] * xr;
                  }
                }
                b[j] = v;
                maxchange = std::max(maxchange, maxx * std::abs(st));
              }
            }
          }
          continue;
        }

        // Fast path 2: Self-bounded log-curvature 1-step monotone Newton descent.
        if (certify) {
          if (inner == 1) {
            gvec.assign(nm, 0.);
            hvec.assign(nm, 0.);
            lowvec.assign(nm, INFINITY);
            highvec.assign(nm, -INFINITY);
#ifdef _OPENMP
            #pragma omp parallel num_threads(ncores) if (use_omp && nm >= 32)
            {
              const int tid = omp_get_thread_num();
              const int nth = omp_get_num_threads();
              const int j0 = (nm * tid) / nth;
              const int j1 = (nm * (tid + 1)) / nth;
              for (int ro = 0; ro < nr_nz; ++ro) {
                const int io = nz_right[ro];
                const double xi = right[io];
                const double *yi = py + io * nm, *wi = pw + io * nm, *ei = pe + io * nm;
                if (M.family == 1) {
                  for (int j = j0; j < j1; ++j) {
                    const double e = ei[j];
                    if (e < lowvec[j]) lowvec[j] = e;
                    if (e > highvec[j]) highvec[j] = e;
                    const double wj = wi[j];
                    if (wj > 0.) {
                      const double mu = std::exp(e), wx = xi * wj;
                      gvec[j] += wx * (yi[j] - mu);
                      hvec[j] += wx * xi * mu;
                    }
                  }
                } else if (M.family == 2) {
                  for (int j = j0; j < j1; ++j) {
                    const double e = ei[j];
                    if (e < lowvec[j]) lowvec[j] = e;
                    if (e > highvec[j]) highvec[j] = e;
                    const double wj = wi[j];
                    if (wj > 0.) {
                      const double a = std::exp(-std::abs(e));
                      const double mu = e >= 0. ? 1. / (1. + a) : a / (1. + a);
                      const double wx = xi * wj;
                      gvec[j] += wx * (yi[j] - mu);
                      hvec[j] += wx * xi * mu * (1. - mu);
                    }
                  }
                } else if (M.family == 5) {
                  const double th = M.theta;
                  for (int j = j0; j < j1; ++j) {
                    const double e = ei[j];
                    if (e < lowvec[j]) lowvec[j] = e;
                    if (e > highvec[j]) highvec[j] = e;
                    const double wj = wi[j];
                    if (wj > 0.) {
                      const double mu = std::exp(e), inv = 1. / (th + mu);
                      const double t = th * inv, pr = mu * inv, wx = xi * wj;
                      gvec[j] += wx * t * (yi[j] - mu);
                      hvec[j] += wx * xi * (yi[j] + th) * t * pr;
                    }
                  }
                } else {
                  for (int j = j0; j < j1; ++j) {
                    const double e = ei[j];
                    if (e < lowvec[j]) lowvec[j] = e;
                    if (e > highvec[j]) highvec[j] = e;
                    const double wj = wi[j];
                    if (wj > 0.) {
                      const double ye = yi[j] * std::exp(-e), wx = xi * wj;
                      gvec[j] += wx * (ye - 1.);
                      hvec[j] += wx * xi * ye;
                    }
                  }
                }
              }
            }
#else
            for (int ro = 0; ro < nr_nz; ++ro) {
              const int io = nz_right[ro];
              const double xi = right[io];
              const double *yi = py + io * nm, *wi = pw + io * nm, *ei = pe + io * nm;
              for (int j = 0; j < nm; ++j) {
                const double e = ei[j];
                if (e < lowvec[j]) lowvec[j] = e;
                if (e > highvec[j]) highvec[j] = e;
                const double wj = wi[j];
                if (wj <= 0.) continue;
                const double wx = xi * wj;
                if (M.family == 1) {
                  const double mu = std::exp(e);
                  gvec[j] += wx * (yi[j] - mu);
                  hvec[j] += wx * xi * mu;
                } else if (M.family == 2) {
                  const double a = std::exp(-std::abs(e));
                  const double mu = e >= 0. ? 1. / (1. + a) : a / (1. + a);
                  gvec[j] += wx * (yi[j] - mu);
                  hvec[j] += wx * xi * mu * (1. - mu);
                } else if (M.family == 5) {
                  const double th = M.theta, mu = std::exp(e), inv = 1. / (th + mu);
                  const double t = th * inv, pr = mu * inv;
                  gvec[j] += wx * t * (yi[j] - mu);
                  hvec[j] += wx * xi * (yi[j] + th) * t * pr;
                } else {
                  const double ye = yi[j] * std::exp(-e);
                  gvec[j] += wx * (ye - 1.);
                  hvec[j] += wx * xi * ye;
                }
              }
            }
#endif
            stepv.assign(nm, 0.);
            fb.clear();
            bool anychg = false;
            for (int j = 0; j < nm; ++j) {
              const double h = hvec[j], g = gvec[j];
              if (h > 0. && std::isfinite(g)) {
                const double old = b[j];
                double next = old + g / h;
                if (positive && next < 0.) next = 0.;
                const double st = next - old, r = maxx * std::abs(st);
                if (r <= 1.75 && lowvec[j] - r >= M.lo && highvec[j] + r <= M.hi) {
                  if (st != 0.) {
                    b[j] = next;
                    stepv[j] = st;
                    anychg = true;
                    maxchange = std::max(maxchange, r);
                  }
                  continue;
                }
              }
              fb.push_back(j);
            }
            if (anychg) {
#ifdef _OPENMP
              #pragma omp parallel num_threads(ncores) if (use_omp && nm >= 32)
              {
                const int tid = omp_get_thread_num();
                const int nth = omp_get_num_threads();
                const int j0 = (nm * tid) / nth;
                const int j1 = (nm * (tid + 1)) / nth;
                for (int ro = 0; ro < nr_nz; ++ro) {
                  const int io = nz_right[ro];
                  const double xi = right[io];
                  double* ei = pe + io * nm;
                  for (int j = j0; j < j1; ++j) {
                    if (stepv[j] != 0.) ei[j] += xi * stepv[j];
                  }
                }
              }
#else
              for (int ro = 0; ro < nr_nz; ++ro) {
                const int io = nz_right[ro];
                const double xi = right[io];
                double* ei = pe + io * nm;
                for (int j = 0; j < nm; ++j) {
                  if (stepv[j] != 0.) ei[j] += xi * stepv[j];
                }
              }
#endif
            }
            const int nfb = static_cast<int>(fb.size());
#ifdef _OPENMP
            #pragma omp parallel for schedule(static) num_threads(ncores) reduction(max:maxchange) if (use_omp && nfb >= 16)
#endif
            for (int idx_fb = 0; idx_fb < nfb; ++idx_fb) {
              maxchange = std::max(maxchange, fallback_update(fb[idx_fb]));
            }
          } else {
            // Mode m > 0: parallelise directly over j.
#ifdef _OPENMP
            #pragma omp parallel for schedule(static) num_threads(ncores) reduction(max:maxchange) if (use_omp && nm >= 8)
#endif
            for (int j = 0; j < nm; ++j) {
              double g = 0., h = 0., low = INFINITY, high = -INFINITY;
              for (int ro = 0; ro < nr_nz; ++ro) {
                const int io = nz_right[ro];
                const double xr = right[io];
                const int base_idx = io * stride_out + j * inner;
                const double *yj = py + base_idx, *wj = pw + base_idx, *ej = pe + base_idx;
                if (M.family == 1) {
                  for (int ri = 0; ri < nl_nz; ++ri) {
                    const int ii = nz_left[ri];
                    const double e = ej[ii];
                    if (e < low) low = e;
                    if (e > high) high = e;
                    const double wa = wj[ii];
                    if (wa > 0.) {
                      const double xi = left[ii] * xr, mu = std::exp(e), wx = xi * wa;
                      g += wx * (yj[ii] - mu);
                      h += wx * xi * mu;
                    }
                  }
                } else if (M.family == 2) {
                  for (int ri = 0; ri < nl_nz; ++ri) {
                    const int ii = nz_left[ri];
                    const double e = ej[ii];
                    if (e < low) low = e;
                    if (e > high) high = e;
                    const double wa = wj[ii];
                    if (wa > 0.) {
                      const double xi = left[ii] * xr, a = std::exp(-std::abs(e));
                      const double mu = e >= 0. ? 1. / (1. + a) : a / (1. + a);
                      const double wx = xi * wa;
                      g += wx * (yj[ii] - mu);
                      h += wx * xi * mu * (1. - mu);
                    }
                  }
                } else if (M.family == 5) {
                  const double th = M.theta;
                  for (int ri = 0; ri < nl_nz; ++ri) {
                    const int ii = nz_left[ri];
                    const double e = ej[ii];
                    if (e < low) low = e;
                    if (e > high) high = e;
                    const double wa = wj[ii];
                    if (wa > 0.) {
                      const double xi = left[ii] * xr, mu = std::exp(e), inv = 1. / (th + mu);
                      const double t = th * inv, pr = mu * inv, wx = xi * wa;
                      g += wx * t * (yj[ii] - mu);
                      h += wx * xi * (yj[ii] + th) * t * pr;
                    }
                  }
                } else {
                  for (int ri = 0; ri < nl_nz; ++ri) {
                    const int ii = nz_left[ri];
                    const double e = ej[ii];
                    if (e < low) low = e;
                    if (e > high) high = e;
                    const double wa = wj[ii];
                    if (wa > 0.) {
                      const double xi = left[ii] * xr, ye = yj[ii] * std::exp(-e), wx = xi * wa;
                      g += wx * (ye - 1.);
                      h += wx * xi * ye;
                    }
                  }
                }
              }
              if (h > 0. && std::isfinite(g)) {
                const double old = b[j];
                double next = old + g / h;
                if (positive && next < 0.) next = 0.;
                const double st = next - old, r = maxx * std::abs(st);
                if (r <= 1.75 && low - r >= M.lo && high + r <= M.hi) {
                  if (st != 0.) {
                    for (int ro = 0; ro < nr_nz; ++ro) {
                      const int io = nz_right[ro];
                      const double xr = right[io] * st;
                      double* ej = pe + io * stride_out + j * inner;
                      for (int ri = 0; ri < nl_nz; ++ri) {
                        const int ii = nz_left[ri];
                        ej[ii] += left[ii] * xr;
                      }
                    }
                    b[j] = next;
                    maxchange = std::max(maxchange, r);
                  }
                  continue;
                }
              }
              maxchange = std::max(maxchange, fallback_update(j));
            }
          }
          continue;
        }

        // Fast path 3: General safeguarded Newton + backtracking (arbitrary links / L0-sparse).
#ifdef _OPENMP
        #pragma omp parallel for schedule(static) num_threads(ncores) reduction(max:maxchange) if (use_omp && nm >= 8)
#endif
        for (int j = 0; j < nm; ++j) {
          maxchange = std::max(maxchange, fallback_update(j));
        }
      }
    }
    if (maxchange < 1e-8) break;
  }

  return Rcpp::List::create(Rcpp::_["factors"] = factors, Rcpp::_["eta"] = eta);
}

// Fast C++17 Kruskal tensor reconstruction: sum_q d[q] * outer(u_1[,q], ..., u_M[,q]).
// [[Rcpp::export]]
Rcpp::NumericVector tensor_reconstruct(
    Rcpp::List factors,
    Rcpp::NumericVector d,
    Rcpp::IntegerVector dims_in,
    int ncores = 1) {
  const int nmodes = dims_in.size();
  std::vector<int> dims(nmodes);
  long long Nll = 1;
  for (int m = 0; m < nmodes; ++m) {
    dims[m] = dims_in[m];
    Nll *= dims[m];
  }
  const int N = static_cast<int>(Nll);
  Rcpp::NumericVector out(N);
  const int k = d.size();
  if (k == 0) {
    out.attr("dim") = dims_in;
    return out;
  }
  std::vector<const double*> ptrs(nmodes);
  for (int m = 0; m < nmodes; ++m) {
    Rcpp::NumericMatrix Um = Rcpp::as<Rcpp::NumericMatrix>(factors[m]);
    ptrs[m] = Um.begin();
  }
  const int n0 = dims[0];
  const int outer = N / n0;
  std::vector<double> right, ktmp;
  double* po = out.begin();
  if (ncores < 1) ncores = 1;
  const bool use_omp = (ncores > 1) && (Nll >= 4096LL);

  for (int q = 0; q < k; ++q) {
    const double dq = d[q];
    if (dq == 0.) continue;
    build_kron(ptrs, dims, 1, nmodes, q, right, ktmp);
    const double* u0 = ptrs[0] + static_cast<size_t>(q) * n0;
#ifdef _OPENMP
    #pragma omp parallel for schedule(static) num_threads(ncores) if (use_omp && outer >= 16)
#endif
    for (int io = 0; io < outer; ++io) {
      const double sc = dq * right[io];
      if (sc == 0.) continue;
      double* dst = po + static_cast<size_t>(io) * n0;
      for (int j = 0; j < n0; ++j) dst[j] += sc * u0[j];
    }
  }
  out.attr("dim") = dims_in;
  return out;
}

// Compute squared Fisher strength S_q and mode-wise participation fractions
// rho_{m,q} for each component q = 1..k in O(N * k) C++17.
// [[Rcpp::export]]
Rcpp::List tensor_fisher_info(
    Rcpp::NumericVector W,
    Rcpp::List factors,
    Rcpp::NumericVector d,
    Rcpp::LogicalVector sparse_modes,
    Rcpp::IntegerVector dims_in,
    int ncores = 1) {
  const int nmodes = dims_in.size();
  std::vector<int> dims(nmodes);
  long long Nll = 1;
  for (int m = 0; m < nmodes; ++m) {
    dims[m] = dims_in[m];
    Nll *= dims[m];
  }
  const int N = static_cast<int>(Nll);
  const int k = d.size();
  Rcpp::NumericVector strength(k);
  Rcpp::NumericMatrix fractions(nmodes, k);
  Rcpp::IntegerMatrix support(nmodes, k);
  if (k == 0) {
    return Rcpp::List::create(Rcpp::_["strength"] = strength,
                              Rcpp::_["fractions"] = fractions,
                              Rcpp::_["support"] = support);
  }
  std::vector<const double*> ptrs(nmodes);
  for (int m = 0; m < nmodes; ++m) {
    Rcpp::NumericMatrix Um = Rcpp::as<Rcpp::NumericMatrix>(factors[m]);
    ptrs[m] = Um.begin();
  }
  std::vector<int> inner_v(nmodes), outer_v(nmodes), stride_out_v(nmodes);
  {
    int acc = 1;
    for (int m = 0; m < nmodes; ++m) {
      inner_v[m] = acc;
      acc *= dims[m];
      stride_out_v[m] = acc;
      outer_v[m] = N / acc;
    }
  }

  const double* pW = W.begin();
  if (ncores < 1) ncores = 1;
  const bool use_omp = (ncores > 1) && (Nll >= 4096LL);
  std::vector<double> left, right, ktmp;
  std::vector<double> info_m;

  for (int q = 0; q < k; ++q) {
    const double dq2 = d[q] * d[q];
    for (int m = 0; m < nmodes; ++m) {
      const int nm = dims[m];
      const int inner = inner_v[m];
      const int outer = outer_v[m];
      const int stride_out = stride_out_v[m];
      const double* um = ptrs[m] + static_cast<size_t>(q) * nm;
      const bool sp_m = sparse_modes[m];

      // Build squared outer product for all modes != m.
      build_kron(ptrs, dims, 0, m, q, left, ktmp);
      build_kron(ptrs, dims, m + 1, nmodes, q, right, ktmp);
      for (double& v : left) v *= v;
      for (double& v : right) v *= v;

      info_m.assign(nm, 0.);
      if (inner == 1) {
#ifdef _OPENMP
        #pragma omp parallel num_threads(ncores) if (use_omp && nm >= 32)
        {
          const int tid = omp_get_thread_num();
          const int nth = omp_get_num_threads();
          const int j0 = (nm * tid) / nth;
          const int j1 = (nm * (tid + 1)) / nth;
          for (int io = 0; io < outer; ++io) {
            const double xr = right[io];
            if (xr == 0.) continue;
            const double* Wi = pW + io * nm;
            for (int j = j0; j < j1; ++j) info_m[j] += Wi[j] * xr;
          }
        }
#else
        for (int io = 0; io < outer; ++io) {
          const double xr = right[io];
          if (xr == 0.) continue;
          const double* Wi = pW + io * nm;
          for (int j = 0; j < nm; ++j) info_m[j] += Wi[j] * xr;
        }
#endif
      } else {
#ifdef _OPENMP
        #pragma omp parallel for schedule(static) num_threads(ncores) if (use_omp && nm >= 8)
#endif
        for (int j = 0; j < nm; ++j) {
          double acc = 0.;
          for (int io = 0; io < outer; ++io) {
            const double xr = right[io];
            if (xr == 0.) continue;
            const double* Wj = pW + io * stride_out + j * inner;
            for (int ii = 0; ii < inner; ++ii) {
              if (left[ii] != 0.) acc += Wj[ii] * left[ii] * xr;
            }
          }
          info_m[j] = acc;
        }
      }

      int sm = 0;
      double sum_d = 0., sum_d2 = 0., sq = 0.;
      for (int j = 0; j < nm; ++j) {
        const bool active = sp_m ? (um[j] != 0.) : true;
        if (active) {
          ++sm;
          const double dj = info_m[j];
          sum_d += dj;
          sum_d2 += dj * dj;
        }
        if (m == 0) sq += info_m[j] * um[j] * um[j];
      }
      if (m == 0) strength[q] = dq2 * sq;
      support(m, q) = sm;
      double frac = 1.0;
      if (sm > 0 && sum_d2 > 0.) {
        frac = (sum_d * sum_d) / (static_cast<double>(sm) * sum_d2);
        frac = std::min(1.0, std::max(1.0 / static_cast<double>(sm), frac));
      }
      fractions(m, q) = frac;
    }
  }

  return Rcpp::List::create(Rcpp::_["strength"] = strength,
                            Rcpp::_["fractions"] = fractions,
                            Rcpp::_["support"] = support);
}

// Monotone Newton/Fisher update for an additive mode-m slab intercept vector
// beta_m (length dims[m]), broadcasting across all other modes.
// [[Rcpp::export]]
Rcpp::List tensor_main_effect_sweep(
    Rcpp::NumericVector y,
    Rcpp::NumericVector w,
    Rcpp::NumericVector eta0,
    Rcpp::NumericVector beta0,
    int mode,
    Rcpp::IntegerVector dims_in,
    Rcpp::NumericVector cfg,
    int ncores = 1) {

  GTFModel M(cfg);
  const int nmodes = dims_in.size();
  const int m = mode - 1;
  if (m < 0 || m >= nmodes) Rcpp::stop("Invalid mode index for main effect.");
  int inner = 1;
  for (int l = 0; l < m; ++l) inner *= dims_in[l];
  const int nm = dims_in[m];
  const int stride_out = inner * nm;
  const int N = y.size();
  const int outer = N / stride_out;

  Rcpp::NumericVector eta = Rcpp::clone(eta0);
  Rcpp::NumericVector beta = Rcpp::clone(beta0);
  const double *py = y.begin(), *pw = w.begin();
  double *pe = eta.begin(), *pb = beta.begin();
  if (ncores < 1) ncores = 1;
  const bool use_omp = (ncores > 1) && (N >= 4096);

#ifdef _OPENMP
  #pragma omp parallel for schedule(static) num_threads(ncores) if (use_omp && nm >= 8)
#endif
  for (int j = 0; j < nm; ++j) {
    double g = 0., h = 0., loss = 0.;
    double lower = -INFINITY, upper = INFINITY;
    const double old = pb[j];
    for (int io = 0; io < outer; ++io) {
      const int base_idx = io * stride_out + j * inner;
      for (int ii = 0; ii < inner; ++ii) {
        const int a = base_idx + ii;
        const double e = pe[a];
        const double base = e - old;
        lower = std::max(lower, M.lo - base);
        upper = std::min(upper, M.hi - base);
        const double wa = pw[a];
        if (wa <= 0.) continue;
        double d;
        const double mv = M.mean(e, d);
        const double t = wa * d / M.var(mv);
        g += t * (py[a] - mv);
        h += t * d;
        loss += wa * M.dev(py[a], mv);
      }
    }
    if (!(h > 0.) || !std::isfinite(g) || lower > upper) continue;
    double v = std::max(lower, std::min(upper, old + g / h));
    for (int bt = 0; bt <= 25; ++bt) {
      double value = 0.;
      bool ok = true;
      for (int io = 0; io < outer && ok; ++io) {
        const int base_idx = io * stride_out + j * inner;
        for (int ii = 0; ii < inner; ++ii) {
          const int a = base_idx + ii;
          const double t = pe[a] + (v - old);
          if (!M.valid(t)) { ok = false; break; }
          const double wa = pw[a];
          if (wa > 0.) {
            double d;
            value += wa * M.dev(py[a], M.mean(t, d));
          }
        }
      }
      if (ok && std::isfinite(value) && value <= loss) break;
      if (bt == 25) { v = old; break; }
      v = 0.5 * (old + v);
    }
    const double st = v - old;
    if (st != 0.) {
      for (int io = 0; io < outer; ++io) {
        double* ej = pe + io * stride_out + j * inner;
        for (int ii = 0; ii < inner; ++ii) ej[ii] += st;
      }
      pb[j] = v;
    }
  }
  return Rcpp::List::create(Rcpp::_["beta"] = beta, Rcpp::_["eta"] = eta);
}
