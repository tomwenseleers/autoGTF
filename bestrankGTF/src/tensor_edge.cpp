// [[Rcpp::plugins(cpp17)]]
#include <Rcpp.h>
#include <vector>
#include <cmath>
#include <random>
#include <algorithm>
#ifdef _OPENMP
#include <omp.h>
#endif

namespace {

inline void build_kron_vec(const std::vector<std::vector<double>>& u,
                           const std::vector<int>& dims,
                           int m_start, int m_end,
                           std::vector<double>& out,
                           std::vector<double>& tmp) {
  out.assign(1, 1.0);
  for (int l = m_start; l < m_end; ++l) {
    const int nl = dims[l];
    const int cur = static_cast<int>(out.size());
    const double* ul = u[l].data();
    tmp.resize(static_cast<size_t>(cur) * nl);
    for (int a = 0; a < nl; ++a) {
      const double ua = ul[a];
      double* dst = tmp.data() + static_cast<size_t>(a) * cur;
      for (int b = 0; b < cur; ++b) dst[b] = out[b] * ua;
    }
    out.swap(tmp);
  }
}

// Contract arbitrary-order tensor Y along all modes except mode m.
inline void contract_mode(const double* Y,
                          const std::vector<std::vector<double>>& u,
                          const std::vector<int>& dims,
                          const std::vector<int>& inner_v,
                          const std::vector<int>& outer_v,
                          const std::vector<int>& stride_out_v,
                          int m,
                          std::vector<double>& out_m,
                          std::vector<double>& left,
                          std::vector<double>& right,
                          std::vector<double>& ktmp) {
  const int nmodes = static_cast<int>(dims.size());
  const int nm = dims[m];
  const int inner = inner_v[m];
  const int outer = outer_v[m];
  const int stride_out = stride_out_v[m];
  out_m.assign(nm, 0.);
  if (inner == 1) {
    build_kron_vec(u, dims, 1, nmodes, right, ktmp);
    for (int io = 0; io < outer; ++io) {
      const double xr = right[io];
      if (xr == 0.) continue;
      const double* Yi = Y + static_cast<size_t>(io) * nm;
      for (int j = 0; j < nm; ++j) out_m[j] += Yi[j] * xr;
    }
  } else {
    build_kron_vec(u, dims, 0, m, left, ktmp);
    build_kron_vec(u, dims, m + 1, nmodes, right, ktmp);
    for (int j = 0; j < nm; ++j) {
      double acc = 0.;
      for (int io = 0; io < outer; ++io) {
        const double xr = right[io];
        if (xr == 0.) continue;
        const double* Yj = Y + static_cast<size_t>(io) * stride_out + static_cast<size_t>(j) * inner;
        for (int ii = 0; ii < inner; ++ii) acc += Yj[ii] * left[ii] * xr;
      }
      out_m[j] = acc;
    }
  }
}

inline double run_rank1_als(const double* Y,
                            const std::vector<int>& dims,
                            const std::vector<int>& inner_v,
                            const std::vector<int>& outer_v,
                            const std::vector<int>& stride_out_v,
                            std::vector<std::vector<double>>& u,
                            int max_iter,
                            double tol,
                            std::vector<double>& buf,
                            std::vector<double>& left,
                            std::vector<double>& right,
                            std::vector<double>& ktmp) {
  const int nmodes = static_cast<int>(dims.size());
  double d_old = 0., d_new = 0.;
  for (int it = 0; it < max_iter; ++it) {
    for (int m = 0; m < nmodes; ++m) {
      contract_mode(Y, u, dims, inner_v, outer_v, stride_out_v, m, buf, left, right, ktmp);
      double nrm2 = 0.;
      for (double v : buf) nrm2 += v * v;
      const double nrm = std::sqrt(nrm2);
      if (nrm > 1e-14) {
        const double inv = 1. / nrm;
        for (int j = 0; j < dims[m]; ++j) u[m][j] = buf[j] * inv;
      }
      d_new = nrm;
    }
    if (std::abs(d_new - d_old) <= tol * (1. + d_new)) break;
    d_old = d_new;
  }
  return d_new;
}

}  // namespace

// Fast C++17 rank-1 alternating least squares for arbitrary-order tensor.
// [[Rcpp::export]]
Rcpp::List tensor_rank1_als_cpp(
    Rcpp::NumericVector Y,
    Rcpp::IntegerVector dims_in,
    Rcpp::List init_u,
    int max_iter = 40,
    double tol = 1e-7) {
  const int nmodes = dims_in.size();
  std::vector<int> dims(nmodes), inner_v(nmodes), outer_v(nmodes), stride_out_v(nmodes);
  int N = 1;
  for (int m = 0; m < nmodes; ++m) {
    dims[m] = dims_in[m];
    inner_v[m] = N;
    N *= dims[m];
    stride_out_v[m] = N;
  }
  for (int m = 0; m < nmodes; ++m) outer_v[m] = N / stride_out_v[m];

  std::vector<std::vector<double>> u(nmodes);
  for (int m = 0; m < nmodes; ++m) {
    Rcpp::NumericVector vm = Rcpp::as<Rcpp::NumericVector>(init_u[m]);
    u[m].assign(vm.begin(), vm.end());
    double nrm2 = 0.;
    for (double x : u[m]) nrm2 += x * x;
    double nrm = std::sqrt(nrm2);
    if (nrm > 1e-14) for (double& x : u[m]) x /= nrm;
  }

  std::vector<double> buf, left, right, ktmp;
  double d = run_rank1_als(Y.begin(), dims, inner_v, outer_v, stride_out_v,
                           u, max_iter, tol, buf, left, right, ktmp);

  Rcpp::List out_u(nmodes);
  for (int m = 0; m < nmodes; ++m) {
    out_u[m] = Rcpp::NumericVector(u[m].begin(), u[m].end());
  }
  return Rcpp::List::create(Rcpp::_["d"] = d, Rcpp::_["u"] = out_u);
}

// Monte Carlo white-tensor null calibration: draws independent standard
// Gaussian tensors of shape dims, returning the squared empirical rank-1 norm
// for each draw. Deterministic across thread counts via per-draw seeding.
// [[Rcpp::export]]
Rcpp::NumericVector tensor_null_edge(
    Rcpp::IntegerVector dims_in,
    int draws = 39,
    int n_starts = 4,
    int max_iter = 25,
    int seed = 1,
    int ncores = 1) {
  const int nmodes = dims_in.size();
  if (nmodes < 2) Rcpp::stop("Tensor must have at least two modes.");
  if (draws < 1) Rcpp::stop("draws must be positive.");
  std::vector<int> dims(nmodes), inner_v(nmodes), outer_v(nmodes), stride_out_v(nmodes);
  long long Nll = 1;
  for (int m = 0; m < nmodes; ++m) {
    dims[m] = dims_in[m];
    inner_v[m] = static_cast<int>(Nll);
    Nll *= dims[m];
    stride_out_v[m] = static_cast<int>(Nll);
  }
  if (Nll > 2147483647LL) Rcpp::stop("Tensor too large for null calibration.");
  const int N = static_cast<int>(Nll);
  for (int m = 0; m < nmodes; ++m) outer_v[m] = N / stride_out_v[m];

  if (ncores < 1) ncores = 1;
  Rcpp::NumericVector out(draws);
  double* po = out.begin();

#ifdef _OPENMP
  #pragma omp parallel for schedule(dynamic) num_threads(ncores) if (ncores > 1 && draws >= 4)
#endif
  for (int dr = 0; dr < draws; ++dr) {
    std::mt19937_64 rng(static_cast<uint64_t>(seed) * 1000003ULL + static_cast<uint64_t>(dr) * 97ULL + 17ULL);
    std::normal_distribution<double> stdnorm(0., 1.);
    std::vector<double> E(N);
    for (int i = 0; i < N; ++i) E[i] = stdnorm(rng);

    std::vector<std::vector<double>> u(nmodes);
    for (int m = 0; m < nmodes; ++m) u[m].resize(dims[m]);
    std::vector<double> buf, left, right, ktmp;

    double best_d = 0.;
    for (int st = 0; st < n_starts; ++st) {
      for (int m = 0; m < nmodes; ++m) {
        double nrm2 = 0.;
        for (int j = 0; j < dims[m]; ++j) {
          double v = stdnorm(rng);
          u[m][j] = v;
          nrm2 += v * v;
        }
        double inv = 1. / std::max(1e-14, std::sqrt(nrm2));
        for (int j = 0; j < dims[m]; ++j) u[m][j] *= inv;
      }
      double d = run_rank1_als(E.data(), dims, inner_v, outer_v, stride_out_v,
                               u, max_iter, 1e-6, buf, left, right, ktmp);
      if (d > best_d) best_d = d;
    }
    po[dr] = best_d * best_d;
  }

  return out;
}
