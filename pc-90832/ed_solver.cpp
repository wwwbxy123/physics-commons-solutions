// Self-contained C++17/OpenMP exact-diagonalization and Lanczos solver for the
// 4-site Hubbard plaquette coupled to 4*nb momentum-diagonal bath orbitals.
//
// Symmetries exploited:
//   - (N_up, N_dn) particle numbers (only N_up >= N_dn stored)
//   - Plaquette D_4 = (Z_2 x Z_2) \rtimes Z_2:
//       irrep 0: Q=(0,0),   sigma_d=+1  (mult 1)
//       irrep 1: Q=(0,0),   sigma_d=-1  (mult 1)
//       irrep 2: Q=(pi,pi), sigma_d=+1  (mult 1)
//       irrep 3: Q=(pi,pi), sigma_d=-1  (mult 1)
//       irrep 4: Q=(0,pi),  E doublet   (mult 2; partner Q=(pi,0) via sigma_d)
//   - Spin-exchange transpose T = exp(i*pi*S_y) on N_up == N_dn:
//       tf = +1 (even total spin S), tf = -1 (odd total spin S), or 0 (off)
//   - Exact S^2 measurement via S^2 = S_z(S_z+1) + ||S_+ |psi>||^2
//
// Interaction in the momentum basis:
//   U sum_{i=0}^3 n_{i,up} n_{i,dn} = (U/4) sum_{p=0}^3 rho_{p,up} rho_{p,dn},
//   rho_{p,s} = sum_{q=0}^3 d^+_{q^p, s} d_{q, s}.
//
// All reductions use a fixed chunk count (64) and serial final summation so
// results are bit-identical across OpenMP thread counts.

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <complex>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace {

constexpr double kInvSqrt2 = 0.707106781186547524400844362104849039;
constexpr double kSqrt2 = 1.41421356237309504880168872420969808;
constexpr double kPi = 3.14159265358979323846264338327950288;
constexpr double kKB = 8.617333262e-5;  // eV/K (CODATA 2018, matches impurity.py)
constexpr int kRedChunks = 64;

[[noreturn]] void die(const std::string& msg) {
  std::cerr << "ERROR: " << msg << "\n";
  std::exit(1);
}

inline double wall_sec() {
  using clk = std::chrono::steady_clock;
  return std::chrono::duration<double>(clk::now().time_since_epoch()).count();
}

inline int popcnt32(uint32_t x) { return __builtin_popcount(x); }

// ---------------------------------------------------------------------------
// Deterministic SplitMix64 RNG + explicit Box-Muller Gaussian
// ---------------------------------------------------------------------------
inline uint64_t splitmix64(uint64_t& x) {
  uint64_t z = (x += 0x9e3779b97f4a7c15ULL);
  z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
  z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
  return z ^ (z >> 31);
}

inline double u01_open(uint64_t& state) {
  // Uniform in (0, 1), strictly positive (min 2^-54).
  uint64_t r = splitmix64(state) >> 11;  // 53 bits
  return (static_cast<double>(r) + 0.5) * (1.0 / 9007199254740992.0);
}

void fill_gaussian(double* x, size_t n, uint64_t seed) {
  if (n == 0) return;
  const int nc = (n < 4096) ? 1 : kRedChunks;
#pragma omp parallel for schedule(static) if (nc > 1)
  for (int c = 0; c < nc; ++c) {
    size_t lo = (n * static_cast<size_t>(c)) / static_cast<size_t>(nc);
    size_t hi = (n * static_cast<size_t>(c + 1)) / static_cast<size_t>(nc);
    uint64_t st = seed ^ (0x517cc1b727220a95ULL * static_cast<uint64_t>(c + 1));
    splitmix64(st);
    size_t i = lo;
    for (; i + 1 < hi; i += 2) {
      double u1 = u01_open(st);
      double u2 = u01_open(st);
      double rad = std::sqrt(-2.0 * std::log(u1));
      double ang = 2.0 * kPi * u2;
      x[i] = rad * std::cos(ang);
      x[i + 1] = rad * std::sin(ang);
    }
    if (i < hi) {
      double u1 = u01_open(st);
      double u2 = u01_open(st);
      x[i] = std::sqrt(-2.0 * std::log(u1)) * std::cos(2.0 * kPi * u2);
    }
  }
}

// ---------------------------------------------------------------------------
// Deterministic parallel vector ops
// ---------------------------------------------------------------------------
double vec_dot(size_t n, const double* x, const double* y) {
  if (n < 8192) {
    double s = 0.0;
    for (size_t i = 0; i < n; ++i) s += x[i] * y[i];
    return s;
  }
  double part[kRedChunks];
#pragma omp parallel for schedule(static)
  for (int c = 0; c < kRedChunks; ++c) {
    size_t lo = (n * static_cast<size_t>(c)) / kRedChunks;
    size_t hi = (n * static_cast<size_t>(c + 1)) / kRedChunks;
    double s0 = 0.0, s1 = 0.0, s2 = 0.0, s3 = 0.0;
    size_t i = lo;
    for (; i + 3 < hi; i += 4) {
      s0 += x[i] * y[i];
      s1 += x[i + 1] * y[i + 1];
      s2 += x[i + 2] * y[i + 2];
      s3 += x[i + 3] * y[i + 3];
    }
    double s = (s0 + s1) + (s2 + s3);
    for (; i < hi; ++i) s += x[i] * y[i];
    part[c] = s;
  }
  double total = 0.0;
  for (int c = 0; c < kRedChunks; ++c) total += part[c];
  return total;
}

double vec_norm(size_t n, const double* x) {
  return std::sqrt(std::max(0.0, vec_dot(n, x, x)));
}

void vec_scale(size_t n, double a, double* x) {
#pragma omp parallel for schedule(static) if (n >= 16384)
  for (size_t i = 0; i < n; ++i) x[i] *= a;
}

void vec_axpy(size_t n, double a, const double* x, double* y) {
  if (a == 0.0) return;
#pragma omp parallel for schedule(static) if (n >= 16384)
  for (size_t i = 0; i < n; ++i) y[i] += a * x[i];
}

// Orthogonalize w against a list of orthonormal vectors using CGS / DGKS (blocked).
// When adaptive=true and passes>=2, the second pass runs only if ||h|| > 0.1 * ||w_new||
// (standard DGKS "twice is enough" criterion, skipping redundant memory traffic).
void cgs2_against(size_t n, const std::vector<const double*>& basis, double* w,
                  int passes = 2, bool adaptive = false) {
  const size_t k = basis.size();
  if (k == 0 || n == 0) return;
  std::vector<double> h(k, 0.0);
  for (int pass = 0; pass < passes; ++pass) {
    if (n < 8192) {
      for (size_t r = 0; r < k; ++r) {
        double s = 0.0;
        const double* vr = basis[r];
        for (size_t i = 0; i < n; ++i) s += vr[i] * w[i];
        h[r] = s;
      }
      for (size_t r = 0; r < k; ++r) {
        double hr = h[r];
        if (hr == 0.0) continue;
        const double* vr = basis[r];
        for (size_t i = 0; i < n; ++i) w[i] -= hr * vr[i];
      }
    } else {
      std::vector<double> part(static_cast<size_t>(kRedChunks) * k, 0.0);
#pragma omp parallel for schedule(static)
      for (int c = 0; c < kRedChunks; ++c) {
        size_t lo = (n * static_cast<size_t>(c)) / kRedChunks;
        size_t hi = (n * static_cast<size_t>(c + 1)) / kRedChunks;
        double* pc = part.data() + static_cast<size_t>(c) * k;
        constexpr size_t BLK = 4096;
        for (size_t b = lo; b < hi; b += BLK) {
          size_t be = std::min(hi, b + BLK);
          for (size_t r = 0; r < k; ++r) {
            const double* vr = basis[r];
            double s0 = 0.0, s1 = 0.0, s2 = 0.0, s3 = 0.0;
            size_t i = b;
            for (; i + 3 < be; i += 4) {
              s0 += vr[i] * w[i];
              s1 += vr[i + 1] * w[i + 1];
              s2 += vr[i + 2] * w[i + 2];
              s3 += vr[i + 3] * w[i + 3];
            }
            double s = (s0 + s1) + (s2 + s3);
            for (; i < be; ++i) s += vr[i] * w[i];
            pc[r] += s;
          }
        }
      }
      for (size_t r = 0; r < k; ++r) {
        double s = 0.0;
        for (int c = 0; c < kRedChunks; ++c) s += part[static_cast<size_t>(c) * k + r];
        h[r] = s;
      }
#pragma omp parallel for schedule(static)
      for (int c = 0; c < kRedChunks; ++c) {
        size_t lo = (n * static_cast<size_t>(c)) / kRedChunks;
        size_t hi = (n * static_cast<size_t>(c + 1)) / kRedChunks;
        constexpr size_t BLK = 4096;
        for (size_t b = lo; b < hi; b += BLK) {
          size_t be = std::min(hi, b + BLK);
          for (size_t r = 0; r < k; ++r) {
            double hr = h[r];
            if (hr == 0.0) continue;
            const double* vr = basis[r];
            for (size_t i = b; i < be; ++i) w[i] -= hr * vr[i];
          }
        }
      }
    }
    if (adaptive && pass + 1 < passes) {
      double h2 = 0.0;
      for (size_t r = 0; r < k; ++r) h2 += h[r] * h[r];
      double w2 = vec_dot(n, w, w);
      if (h2 <= 0.01 * w2) break;
    }
  }
}

// ---------------------------------------------------------------------------
// Dense & tridiagonal symmetric eigensolver (Householder + implicit QL)
// ---------------------------------------------------------------------------
// z is row-major n x n; on output, column k (z[i*n + k]) is eigenvector for d[k].
void tqli(int n, std::vector<double>& d, std::vector<double>& e,
          std::vector<double>* z) {
  if (n <= 1) return;
  // e[0..n-2] holds subdiagonal; shift to e[0..n-2], e[n-1]=0.
  e.resize(n);
  e[n - 1] = 0.0;
  for (int l = 0; l < n; ++l) {
    int iter = 0;
    int m;
    do {
      for (m = l; m < n - 1; ++m) {
        double dd = std::abs(d[m]) + std::abs(d[m + 1]);
        if (std::abs(e[m]) <= std::numeric_limits<double>::epsilon() * dd) break;
      }
      if (m != l) {
        if (++iter > 200) die("tqli failed to converge");
        double g = (d[l + 1] - d[l]) / (2.0 * e[l]);
        double r = std::hypot(g, 1.0);
        g = d[m] - d[l] + e[l] / (g + std::copysign(r, g));
        double s = 1.0, c = 1.0, p = 0.0;
        int i;
        for (i = m - 1; i >= l; --i) {
          double f = s * e[i];
          double b = c * e[i];
          r = std::hypot(f, g);
          e[i + 1] = r;
          if (r == 0.0) {
            d[i + 1] -= p;
            e[m] = 0.0;
            break;
          }
          s = f / r;
          c = g / r;
          g = d[i + 1] - p;
          r = (d[i] - g) * s + 2.0 * c * b;
          p = s * r;
          d[i + 1] = g + p;
          g = c * r - b;
          if (z) {
            double* zp = z->data();
            for (int k = 0; k < n; ++k) {
              double fk = zp[k * n + i + 1];
              double zk = zp[k * n + i];
              zp[k * n + i + 1] = s * zk + c * fk;
              zp[k * n + i] = c * zk - s * fk;
            }
          }
        }
        if (r == 0.0 && i >= l) continue;
        d[l] -= p;
        e[l] = g;
        e[m] = 0.0;
      }
    } while (m != l);
  }
  // Sort ascending.
  std::vector<int> ord(n);
  for (int i = 0; i < n; ++i) ord[i] = i;
  std::sort(ord.begin(), ord.end(), [&](int a, int b) { return d[a] < d[b]; });
  std::vector<double> ds(n);
  for (int i = 0; i < n; ++i) ds[i] = d[ord[i]];
  d.swap(ds);
  if (z) {
    std::vector<double> zs(static_cast<size_t>(n) * n);
    for (int i = 0; i < n; ++i)
      for (int j = 0; j < n; ++j)
        zs[static_cast<size_t>(i) * n + j] = (*z)[static_cast<size_t>(i) * n + ord[j]];
    z->swap(zs);
  }
}

void eigh_tridiag(const std::vector<double>& al, const std::vector<double>& be,
                  std::vector<double>& evals, std::vector<double>* evecs) {
  int n = static_cast<int>(al.size());
  evals = al;
  std::vector<double> e(n, 0.0);
  for (int i = 0; i + 1 < n; ++i) e[i] = be[i];
  if (evecs) {
    evecs->assign(static_cast<size_t>(n) * n, 0.0);
    for (int i = 0; i < n; ++i) (*evecs)[static_cast<size_t>(i) * n + i] = 1.0;
  }
  tqli(n, evals, e, evecs);
}

// Symmetric dense eigh. Input A (row-major n x n, symmetric).
// Output evals[0..n-1] ascending, evecs[i*n + k] = k-th eigenvector entry i.
void eigh_dense(int n, const std::vector<double>& A, std::vector<double>& evals,
                std::vector<double>& evecs) {
  evals.assign(n, 0.0);
  evecs = A;
  if (n == 0) return;
  if (n == 1) {
    evals[0] = A[0];
    evecs[0] = 1.0;
    return;
  }
  std::vector<double> e(n, 0.0);
  auto at = [&](int i, int j) -> double& {
    return evecs[static_cast<size_t>(i) * n + j];
  };
  // Householder reduction (tred2).
  for (int i = n - 1; i > 0; --i) {
    int l = i - 1;
    double h = 0.0, scale = 0.0;
    if (l > 0) {
      for (int k = 0; k <= l; ++k) scale += std::abs(at(i, k));
      if (scale == 0.0) {
        e[i] = at(i, l);
      } else {
        double invs = 1.0 / scale;
        for (int k = 0; k <= l; ++k) {
          at(i, k) *= invs;
          h += at(i, k) * at(i, k);
        }
        double f = at(i, l);
        double g = (f >= 0.0 ? -std::sqrt(h) : std::sqrt(h));
        e[i] = scale * g;
        h -= f * g;
        at(i, l) = f - g;
        f = 0.0;
        for (int j = 0; j <= l; ++j) {
          at(j, i) = at(i, j) / h;
          double gj = 0.0;
          for (int k = 0; k <= j; ++k) gj += at(j, k) * at(i, k);
          for (int k = j + 1; k <= l; ++k) gj += at(k, j) * at(i, k);
          e[j] = gj / h;
          f += e[j] * at(i, j);
        }
        double hh = f / (h + h);
        for (int j = 0; j <= l; ++j) {
          double fj = at(i, j);
          double gj = e[j] - hh * fj;
          e[j] = gj;
          for (int k = 0; k <= j; ++k) at(j, k) -= (fj * e[k] + gj * at(i, k));
        }
      }
    } else {
      e[i] = at(i, l);
    }
    evals[i] = h;
  }
  evals[0] = 0.0;
  e[0] = 0.0;
  for (int i = 0; i < n; ++i) {
    if (evals[i] != 0.0) {
      for (int j = 0; j < i; ++j) {
        double g = 0.0;
        for (int k = 0; k < i; ++k) g += at(i, k) * at(k, j);
        for (int k = 0; k < i; ++k) at(k, j) -= g * at(k, i);
      }
    }
    evals[i] = at(i, i);
    at(i, i) = 1.0;
    for (int j = 0; j < i; ++j) at(j, i) = at(i, j) = 0.0;
  }
  std::vector<double> sub(n, 0.0);
  for (int i = 0; i + 1 < n; ++i) sub[i] = e[i + 1];
  tqli(n, evals, sub, &evecs);
}

// Solve (z*I - T) y = e_0 for complex z (Im z != 0), real symmetric tridiagonal T.
// Uses Gaussian elimination with partial pivoting (O(n), exact & stable).
std::vector<std::complex<double>> solve_tridiag_e0(
    const std::vector<double>& al, const std::vector<double>& be,
    std::complex<double> z) {
  int n = static_cast<int>(al.size());
  using cd = std::complex<double>;
  std::vector<cd> y(n, cd(0.0, 0.0));
  if (n == 0) return y;
  std::vector<cd> d(n), u1(n, 0.0), u2(n, 0.0), rhs(n, 0.0);
  for (int i = 0; i < n; ++i) d[i] = z - al[i];
  for (int i = 0; i + 1 < n; ++i) u1[i] = -be[i];
  rhs[0] = 1.0;
  for (int i = 0; i + 1 < n; ++i) {
    cd sub = -be[i];
    if (std::abs(sub) > std::abs(d[i])) {
      std::swap(d[i], sub);
      std::swap(u1[i], d[i + 1]);
      std::swap(u2[i], u1[i + 1]);
      std::swap(rhs[i], rhs[i + 1]);
    }
    cd fac = sub / d[i];
    d[i + 1] -= fac * u1[i];
    u1[i + 1] -= fac * u2[i];
    rhs[i + 1] -= fac * rhs[i];
  }
  for (int i = n - 1; i >= 0; --i) {
    cd s = rhs[i];
    if (i + 1 < n) s -= u1[i] * y[i + 1];
    if (i + 2 < n) s -= u2[i] * y[i + 2];
    y[i] = s / d[i];
  }
  return y;
}

// ---------------------------------------------------------------------------
// Model parameters
// ---------------------------------------------------------------------------
struct Model {
  int nb = 0;
  int L = 0;
  double U = 0.0;
  double eps_d = 0.0;
  std::array<std::vector<double>, 4> e_bath;
  std::array<std::vector<double>, 4> v_bath;
  std::vector<int> orb_q;
  std::vector<int> orb_perm;  // sigma_d permutation (swaps q=1 <-> q=2)
  std::vector<double> orb_e;

  static Model load(const std::string& path) {
    std::ifstream in(path);
    if (!in) die("cannot open params file: " + path);
    Model m;
    if (!(in >> m.nb)) die("bad nb in " + path);
    if (m.nb < 0 || m.nb > 4) die("nb out of range [0,4]");
    if (!(in >> m.U >> m.eps_d)) die("bad U/eps_d in " + path);
    for (int q = 0; q < 4; ++q) {
      m.e_bath[q].resize(m.nb);
      m.v_bath[q].resize(m.nb);
      for (int l = 0; l < m.nb; ++l) {
        if (!(in >> m.e_bath[q][l] >> m.v_bath[q][l]))
          die("bad bath entry in " + path);
      }
    }
    for (int l = 0; l < m.nb; ++l) {
      if (m.e_bath[1][l] != m.e_bath[2][l] || m.v_bath[1][l] != m.v_bath[2][l])
        die("model violates sigma_d symmetry: (pi,0) != (0,pi)");
    }
    m.L = 4 * (1 + m.nb);
    if (m.L > 20) die("L > 20 unsupported");
    m.orb_q.resize(m.L);
    m.orb_perm.resize(m.L);
    m.orb_e.resize(m.L);
    const int qp[4] = {0, 2, 1, 3};
    for (int q = 0; q < 4; ++q) {
      m.orb_q[q] = q;
      m.orb_perm[q] = qp[q];
      m.orb_e[q] = m.eps_d;
      for (int l = 0; l < m.nb; ++l) {
        int a = 4 + q * m.nb + l;
        m.orb_q[a] = q;
        m.orb_perm[a] = 4 + qp[q] * m.nb + l;
        m.orb_e[a] = m.e_bath[q][l];
      }
    }
    return m;
  }

  std::complex<double> g0_inv(int q, std::complex<double> z) const {
    std::complex<double> r = z - eps_d;
    for (int l = 0; l < nb; ++l) {
      double v = v_bath[q][l];
      r -= (v * v) / (z - e_bath[q][l]);
    }
    return r;
  }
};

// ---------------------------------------------------------------------------
// CSR sparse matrix (small single-spin operators, dim <= ~3300)
// ---------------------------------------------------------------------------
struct CSR {
  int nrows = 0;
  int ncols = 0;
  std::vector<int> row_ptr;
  std::vector<int> col;
  std::vector<double> val;
  std::vector<int> nz_rows;  // indices i with row_ptr[i] < row_ptr[i+1]

  bool empty() const { return col.empty(); }
  size_t nnz() const { return col.size(); }
};

// ---------------------------------------------------------------------------
// Single-spin D_4-adapted basis: c = 0(0+), 1(0-), 2(3+), 3(3-), 4(q=1), 5(q=2)
// ---------------------------------------------------------------------------
struct BasisState {
  uint32_t m1 = 0, m2 = 0;
  double w1 = 0.0, w2 = 0.0;
  int nterms = 0;
};

struct InvEntry {
  int8_t c = -1;
  int32_t idx = -1;
  double w = 0.0;
};

struct InvSlot {
  int8_t cnt = 0;
  InvEntry e[2];
};

constexpr int kSubQ[6] = {0, 0, 3, 3, 1, 2};
constexpr int kSubSdMap[6] = {0, 1, 2, 3, 5, 4};
constexpr int kSubSdSgn[6] = {+1, -1, +1, -1, +1, +1};

struct SpinBasis {
  int L = 0;
  int n = 0;
  std::array<std::vector<BasisState>, 6> states;
  std::array<std::vector<double>, 6> diag;
  std::array<std::vector<double>, 6> nd;
  std::vector<InvSlot> inv;  // size 1 << L

  // Operators within same n:
  std::array<CSR, 6> T;  // off-diagonal 1-body hopping
  // rho[p][c_dst][c_src] for p = 0..3 (p=0 unused, diagonal via nd)
  CSR rho[4][6][6];

  int dim(int c) const { return static_cast<int>(states[c].size()); }
  int total_dim() const {
    int s = 0;
    for (int c = 0; c < 6; ++c) s += dim(c);
    return s;
  }

  static std::pair<uint32_t, int> apply_sigma_d(const Model& mod, uint32_t m) {
    int img[24];
    int k = 0;
    uint32_t mp = 0;
    for (int a = 0; a < mod.L; ++a) {
      if ((m >> a) & 1U) {
        int b = mod.orb_perm[a];
        img[k++] = b;
        mp |= (1U << b);
      }
    }
    int invs = 0;
    for (int i = 0; i < k; ++i)
      for (int j = i + 1; j < k; ++j)
        if (img[i] > img[j]) ++invs;
    return {mp, (invs & 1) ? -1 : +1};
  }

  template <typename FockFn>
  static CSR build_block(const SpinBasis& dst, const SpinBasis& src, int cd,
                         int cs, FockFn&& fn) {
    CSR out;
    out.nrows = dst.dim(cd);
    out.ncols = src.dim(cs);
    out.row_ptr.assign(out.nrows + 1, 0);
    if (out.nrows == 0 || out.ncols == 0) return out;
    std::vector<std::vector<std::pair<int, double>>> rows(out.nrows);
    auto emit = [&](int j, double coeff, uint32_t m_out) {
      const InvSlot& sl = dst.inv[m_out];
      for (int t = 0; t < sl.cnt; ++t) {
        if (sl.e[t].c == cd) {
          rows[sl.e[t].idx].emplace_back(j, coeff * sl.e[t].w);
        }
      }
    };
    for (int j = 0; j < out.ncols; ++j) {
      const BasisState& bs = src.states[cs][j];
      fn(bs.m1, [&](uint32_t mo, double v) { emit(j, bs.w1 * v, mo); });
      if (bs.nterms == 2) {
        fn(bs.m2, [&](uint32_t mo, double v) { emit(j, bs.w2 * v, mo); });
      }
    }
    size_t total = 0;
    for (int i = 0; i < out.nrows; ++i) {
      auto& r = rows[i];
      if (r.empty()) continue;
      std::sort(r.begin(), r.end(),
                [](const auto& a, const auto& b) { return a.first < b.first; });
      size_t w = 0;
      for (size_t p = 0; p < r.size();) {
        int col = r[p].first;
        double sum = 0.0;
        while (p < r.size() && r[p].first == col) {
          sum += r[p].second;
          ++p;
        }
        if (std::abs(sum) > 1e-14) r[w++] = {col, sum};
      }
      r.resize(w);
      total += w;
    }
    out.col.reserve(total);
    out.val.reserve(total);
    for (int i = 0; i < out.nrows; ++i) {
      out.row_ptr[i] = static_cast<int>(out.col.size());
      if (!rows[i].empty()) out.nz_rows.push_back(i);
      for (const auto& kv : rows[i]) {
        out.col.push_back(kv.first);
        out.val.push_back(kv.second);
      }
    }
    out.row_ptr[out.nrows] = static_cast<int>(out.col.size());
    return out;
  }

  static SpinBasis build(const Model& mod, int n) {
    SpinBasis sb;
    sb.L = mod.L;
    sb.n = n;
    const uint32_t nmask = 1U << mod.L;
    sb.inv.assign(nmask, InvSlot{});
    if (n < 0 || n > mod.L) return sb;

    auto add_inv = [&](uint32_t m, int c, int idx, double w) {
      InvSlot& sl = sb.inv[m];
      if (sl.cnt >= 2) die("inv slot overflow");
      sl.e[sl.cnt++] = InvEntry{static_cast<int8_t>(c), idx, w};
    };
    auto mask_e = [&](uint32_t m) {
      double e = 0.0;
      for (int a = 0; a < mod.L; ++a)
        if ((m >> a) & 1U) e += mod.orb_e[a];
      return e;
    };

    for (uint32_t m = 0; m < nmask; ++m) {
      if (popcnt32(m) != n) continue;
      int q = 0;
      for (int a = 0; a < mod.L; ++a)
        if ((m >> a) & 1U) q ^= mod.orb_q[a];
      auto [mp, sgn] = apply_sigma_d(mod, m);
      double em = mask_e(m);
      double ndm = static_cast<double>(popcnt32(m & 15U));
      if (q == 0 || q == 3) {
        int cp = (q == 0) ? 0 : 2;
        int cm = cp + 1;
        if (mp == m) {
          int c = (sgn > 0) ? cp : cm;
          int idx = static_cast<int>(sb.states[c].size());
          sb.states[c].push_back({m, 0, 1.0, 0.0, 1});
          sb.diag[c].push_back(em);
          sb.nd[c].push_back(ndm);
          add_inv(m, c, idx, 1.0);
        } else if (m < mp) {
          int ip = static_cast<int>(sb.states[cp].size());
          sb.states[cp].push_back({m, mp, kInvSqrt2, sgn * kInvSqrt2, 2});
          sb.diag[cp].push_back(em);
          sb.nd[cp].push_back(ndm);
          int im = static_cast<int>(sb.states[cm].size());
          sb.states[cm].push_back({m, mp, kInvSqrt2, -sgn * kInvSqrt2, 2});
          sb.diag[cm].push_back(em);
          sb.nd[cm].push_back(ndm);
          add_inv(m, cp, ip, kInvSqrt2);
          add_inv(m, cm, im, kInvSqrt2);
          add_inv(mp, cp, ip, sgn * kInvSqrt2);
          add_inv(mp, cm, im, -sgn * kInvSqrt2);
        }
      } else if (q == 1) {
        int idx = static_cast<int>(sb.states[4].size());
        sb.states[4].push_back({m, 0, 1.0, 0.0, 1});
        sb.diag[4].push_back(em);
        sb.nd[4].push_back(ndm);
        add_inv(m, 4, idx, 1.0);
        // |5, idx> := sigma_d |4, idx> = sgn * |mp>
        sb.states[5].push_back({mp, 0, static_cast<double>(sgn), 0.0, 1});
        sb.diag[5].push_back(em);
        sb.nd[5].push_back(ndm);
        add_inv(mp, 5, idx, static_cast<double>(sgn));
      }
    }

    // Build off-diagonal hopping T[c].
    auto hop_fn = [&](uint32_t m, auto&& cb) {
      for (int q = 0; q < 4; ++q) {
        int a = q;
        for (int l = 0; l < mod.nb; ++l) {
          int b = 4 + q * mod.nb + l;
          double v = mod.v_bath[q][l];
          if (v == 0.0) continue;
          uint32_t ba = (m >> a) & 1U;
          uint32_t bb = (m >> b) & 1U;
          if (ba ^ bb) {
            // a < b always; sign is (-1)^popcount(bits strictly between a and b).
            uint32_t between = ((1U << b) - 1U) ^ ((1U << (a + 1)) - 1U);
            double s = (popcnt32(m & between) & 1) ? -1.0 : 1.0;
            cb(m ^ (1U << a) ^ (1U << b), v * s);
          }
        }
      }
    };
    for (int c = 0; c < 6; ++c) {
      sb.T[c] = build_block(sb, sb, c, c, hop_fn);
    }

    // Build rho[p][cd][cs] for p = 1, 2, 3.
    for (int p = 1; p <= 3; ++p) {
      auto rho_fn = [p](uint32_t m, auto&& cb) {
        for (int q = 0; q < 4; ++q) {
          int a = q ^ p;
          int b = q;
          if (((m >> b) & 1U) && !((m >> a) & 1U)) {
            int lo = std::min(a, b), hi = std::max(a, b);
            uint32_t between = ((1U << hi) - 1U) ^ ((1U << (lo + 1)) - 1U);
            double s = (popcnt32(m & between) & 1) ? -1.0 : 1.0;
            cb(m ^ (1U << a) ^ (1U << b), s);
          }
        }
      };
      for (int cd = 0; cd < 6; ++cd) {
        for (int cs = 0; cs < 6; ++cs) {
          if ((kSubQ[cd] ^ kSubQ[cs]) != p) continue;
          sb.rho[p][cd][cs] = build_block(sb, sb, cd, cs, rho_fn);
        }
      }
    }
    return sb;
  }
};

struct BasisCache {
  const Model& mod;
  std::vector<std::unique_ptr<SpinBasis>> cache;
  explicit BasisCache(const Model& m) : mod(m), cache(m.L + 1) {}
  const SpinBasis& get(int n) {
    if (n < 0 || n > mod.L) die("BasisCache::get out of range");
    if (!cache[n]) cache[n] = std::make_unique<SpinBasis>(SpinBasis::build(mod, n));
    return *cache[n];
  }
};

// Build single-spin creation (is_create=true) or annihilation operator for orbital a.
void build_fermion_op(const SpinBasis& dst, const SpinBasis& src, int a,
                      bool is_create, CSR out[6][6]) {
  auto fn = [a, is_create](uint32_t m, auto&& cb) {
    uint32_t bit = (m >> a) & 1U;
    if (is_create ? (bit == 0) : (bit == 1)) {
      uint32_t below = (1U << a) - 1U;
      double s = (popcnt32(m & below) & 1) ? -1.0 : 1.0;
      cb(m ^ (1U << a), s);
    }
  };
  for (int cd = 0; cd < 6; ++cd)
    for (int cs = 0; cs < 6; ++cs)
      out[cd][cs] = SpinBasis::build_block(dst, src, cd, cs, fn);
}

// ---------------------------------------------------------------------------
// Raw Q-space state (dense blocks Psi[cu][cd] for kSubQ[cu]^kSubQ[cd] == Q)
// ---------------------------------------------------------------------------
struct RawQState {
  int nu = 0, nd = 0, Q = 0;
  int mu[6] = {}, md[6] = {};
  std::vector<double> blk[6][6];

  void init(const SpinBasis& bu, const SpinBasis& bd, int q_tot) {
    nu = bu.n;
    nd = bd.n;
    Q = q_tot;
    for (int c = 0; c < 6; ++c) {
      mu[c] = bu.dim(c);
      md[c] = bd.dim(c);
    }
    for (int cu = 0; cu < 6; ++cu)
      for (int cd = 0; cd < 6; ++cd) {
        if ((kSubQ[cu] ^ kSubQ[cd]) == Q && mu[cu] > 0 && md[cd] > 0)
          blk[cu][cd].assign(static_cast<size_t>(mu[cu]) * md[cd], 0.0);
        else
          blk[cu][cd].clear();
      }
  }

  double norm2() const {
    double s = 0.0;
    for (int cu = 0; cu < 6; ++cu)
      for (int cd = 0; cd < 6; ++cd)
        if (!blk[cu][cd].empty())
          s += vec_dot(blk[cu][cd].size(), blk[cu][cd].data(), blk[cu][cd].data());
    return s;
  }
};

void transpose_tiled(int r, int c, const double* src, double* dst, double scale = 1.0) {
  constexpr int BS = 32;
  int nrb = (r + BS - 1) / BS;
  int ncb = (c + BS - 1) / BS;
  int nb = nrb * ncb;
#pragma omp parallel for schedule(static) if (static_cast<size_t>(r) * c >= 16384)
  for (int b = 0; b < nb; ++b) {
    int i0 = (b / ncb) * BS;
    int j0 = (b % ncb) * BS;
    int i1 = std::min(r, i0 + BS);
    int j1 = std::min(c, j0 + BS);
    for (int i = i0; i < i1; ++i) {
      const double* si = src + static_cast<size_t>(i) * c;
      for (int j = j0; j < j1; ++j) {
        dst[static_cast<size_t>(j) * r + i] = scale * si[j];
      }
    }
  }
}

// ---------------------------------------------------------------------------
// Two-spin symmetry sector
// ---------------------------------------------------------------------------
enum class BlockKind { RECT, SYM, ASYM };

struct PackedBlock {
  int cu = 0, cd = 0;
  int mu = 0, md = 0;
  BlockKind kind = BlockKind::RECT;
  bool has_sd_partner = false;
  int sd_cu = -1, sd_cd = -1;
  double sd_sgn = 1.0;
  bool has_tf_partner = false;
  int tf_cu = -1, tf_cd = -1;
  double tf_sgn = 1.0;
  double alpha = 1.0;  // Psi[cu, cd] = alpha * B
  size_t offset = 0;
  size_t len = 0;
  // For SYM/ASYM: row_off[i] = offset (relative to block start) of row i's packed entries.
  std::vector<size_t> row_off;
};

struct UTerm {
  const CSR* ru = nullptr;
  const CSR* rd = nullptr;
  int su = 0, sd = 0;
  double coeff = 0.0;  // includes (U/4) * inv_alpha * slot_scale (and *2 if folded)
};

struct SlotView {
  bool active = false;
  const double* ptr = nullptr;
  double scale = 0.0;
  int mu = 0, md = 0;
};

struct QWorkspace {
  std::vector<std::vector<double>> bufs;
  std::vector<double> sym_y;  // scratch for T_u * B on SYM/ASYM blocks
};

constexpr int kIrrepQ[5] = {0, 0, 3, 3, 2};
constexpr int kIrrepSd[5] = {+1, -1, +1, -1, 0};
constexpr int kIrrepMult[5] = {1, 1, 1, 1, 2};

struct Sector {
  const Model& mod;
  const SpinBasis& bu;
  const SpinBasis& bd;
  int nu = 0, nd = 0, irrep = 0, tf = 0, Q = 0;
  size_t dim = 0;
  std::vector<PackedBlock> blocks;
  // Precomputed slot mapping for unpacking:
  // For each packed block, optional index into workspace.bufs for unpacked B (SYM/ASYM)
  // or transposed B^T (tf_partner).
  std::vector<int> blk_buf_main;
  std::vector<int> blk_buf_tr;
  std::vector<size_t> buf_sizes;
  size_t max_sym_sq = 0;

  // Precomputed U-terms per packed block (excluding slot_scale, filled with factor).
  struct RawUTerm {
    int p, su, sd;
    double mult;  // 1.0 or 2.0 (if p=1,2 folded)
  };
  std::vector<std::vector<RawUTerm>> u_terms;

  Sector(const Model& m, const SpinBasis& u, const SpinBasis& d, int irr, int tf_in)
      : mod(m), bu(u), bd(d), nu(u.n), nd(d.n), irrep(irr), tf(tf_in) {
    if (nu < nd) die("Sector requires nu >= nd");
    if (irrep < 0 || irrep > 4) die("bad irrep");
    if (nu != nd && tf != 0) die("tf != 0 requires nu == nd");
    if (tf != 0 && tf != 1 && tf != -1) die("bad tf");
    Q = kIrrepQ[irrep];

    auto add_blk = [&](int cu, int cd, BlockKind kind, bool sd_p, int scu, int scd,
                       double ssgn, bool tf_p, int tcu, int tcd, double tsgn) {
      int mu = bu.dim(cu), md = bd.dim(cd);
      if (mu == 0 || md == 0) return;
      PackedBlock pb;
      pb.cu = cu; pb.cd = cd; pb.mu = mu; pb.md = md;
      pb.kind = kind;
      pb.has_sd_partner = sd_p; pb.sd_cu = scu; pb.sd_cd = scd; pb.sd_sgn = ssgn;
      pb.has_tf_partner = tf_p; pb.tf_cu = tcu; pb.tf_cd = tcd; pb.tf_sgn = tsgn;
      int orb = (sd_p ? 2 : 1) * (tf_p ? 2 : 1);
      pb.alpha = 1.0 / std::sqrt(static_cast<double>(orb));
      pb.offset = dim;
      if (kind == BlockKind::RECT) {
        pb.len = static_cast<size_t>(mu) * md;
      } else if (kind == BlockKind::SYM) {
        if (mu != md) die("SYM requires mu == md");
        pb.row_off.resize(mu);
        size_t off = 0;
        for (int i = 0; i < mu; ++i) { pb.row_off[i] = off; off += static_cast<size_t>(mu - i); }
        pb.len = off;
      } else {
        if (mu != md) die("ASYM requires mu == md");
        pb.row_off.resize(mu);
        size_t off = 0;
        for (int i = 0; i < mu; ++i) { pb.row_off[i] = off; off += static_cast<size_t>(mu - 1 - i); }
        pb.len = off;
      }
      if (pb.len == 0) return;
      dim += pb.len;
      blocks.push_back(std::move(pb));
    };

    auto sym_kind = [](int s) { return (s > 0) ? BlockKind::SYM : BlockKind::ASYM; };

    if (irrep == 0) {
      for (int c = 0; c < 4; ++c) {
        if (tf == 0) add_blk(c, c, BlockKind::RECT, false, -1, -1, 1, false, -1, -1, 1);
        else add_blk(c, c, sym_kind(tf), false, -1, -1, 1, false, -1, -1, 1);
      }
      if (tf == 0) add_blk(4, 4, BlockKind::RECT, true, 5, 5, +1.0, false, -1, -1, 1);
      else add_blk(4, 4, sym_kind(tf), true, 5, 5, +1.0, false, -1, -1, 1);
    } else if (irrep == 1) {
      const int pairs[2][2] = {{0, 1}, {2, 3}};
      for (auto& pr : pairs) {
        if (tf == 0) {
          add_blk(pr[0], pr[1], BlockKind::RECT, false, -1, -1, 1, false, -1, -1, 1);
          add_blk(pr[1], pr[0], BlockKind::RECT, false, -1, -1, 1, false, -1, -1, 1);
        } else {
          add_blk(pr[0], pr[1], BlockKind::RECT, false, -1, -1, 1, true, pr[1], pr[0], tf);
        }
      }
      if (tf == 0) add_blk(4, 4, BlockKind::RECT, true, 5, 5, -1.0, false, -1, -1, 1);
      else add_blk(4, 4, sym_kind(tf), true, 5, 5, -1.0, false, -1, -1, 1);
    } else if (irrep == 2) {
      const int pairs[2][2] = {{0, 2}, {1, 3}};
      for (auto& pr : pairs) {
        if (tf == 0) {
          add_blk(pr[0], pr[1], BlockKind::RECT, false, -1, -1, 1, false, -1, -1, 1);
          add_blk(pr[1], pr[0], BlockKind::RECT, false, -1, -1, 1, false, -1, -1, 1);
        } else {
          add_blk(pr[0], pr[1], BlockKind::RECT, false, -1, -1, 1, true, pr[1], pr[0], tf);
        }
      }
      if (tf == 0) add_blk(4, 5, BlockKind::RECT, true, 5, 4, +1.0, false, -1, -1, 1);
      else add_blk(4, 5, sym_kind(+tf), true, 5, 4, +1.0, false, -1, -1, 1);
    } else if (irrep == 3) {
      const int pairs[2][2] = {{0, 3}, {1, 2}};
      for (auto& pr : pairs) {
        if (tf == 0) {
          add_blk(pr[0], pr[1], BlockKind::RECT, false, -1, -1, 1, false, -1, -1, 1);
          add_blk(pr[1], pr[0], BlockKind::RECT, false, -1, -1, 1, false, -1, -1, 1);
        } else {
          add_blk(pr[0], pr[1], BlockKind::RECT, false, -1, -1, 1, true, pr[1], pr[0], tf);
        }
      }
      if (tf == 0) add_blk(4, 5, BlockKind::RECT, true, 5, 4, -1.0, false, -1, -1, 1);
      else add_blk(4, 5, sym_kind(-tf), true, 5, 4, -1.0, false, -1, -1, 1);
    } else {
      const int pairs[4][2] = {{0, 5}, {1, 5}, {2, 4}, {3, 4}};
      for (auto& pr : pairs) {
        if (tf == 0) {
          add_blk(pr[0], pr[1], BlockKind::RECT, false, -1, -1, 1, false, -1, -1, 1);
          add_blk(pr[1], pr[0], BlockKind::RECT, false, -1, -1, 1, false, -1, -1, 1);
        } else {
          add_blk(pr[0], pr[1], BlockKind::RECT, false, -1, -1, 1, true, pr[1], pr[0], tf);
        }
      }
    }

    // Track active slots and workspace buffers.
    bool slot_active[6][6] = {};
    blk_buf_main.assign(blocks.size(), -1);
    blk_buf_tr.assign(blocks.size(), -1);
    for (size_t bi = 0; bi < blocks.size(); ++bi) {
      const auto& pb = blocks[bi];
      slot_active[pb.cu][pb.cd] = true;
      if (pb.has_sd_partner) slot_active[pb.sd_cu][pb.sd_cd] = true;
      if (pb.has_tf_partner) slot_active[pb.tf_cu][pb.tf_cd] = true;
      if (pb.kind != BlockKind::RECT) {
        blk_buf_main[bi] = static_cast<int>(buf_sizes.size());
        size_t sq = static_cast<size_t>(pb.mu) * pb.md;
        buf_sizes.push_back(sq);
        max_sym_sq = std::max(max_sym_sq, sq);
      }
      if (pb.has_tf_partner) {
        blk_buf_tr[bi] = static_cast<int>(buf_sizes.size());
        buf_sizes.push_back(static_cast<size_t>(pb.mu) * pb.md);
      }
    }

    // Precompute U off-diagonal terms per block.
    // For irrep 0..3 and cu,cd in {0..3}, sigma_d maps (p=1, su, sd) <-> (p=2, su', sd')
    // with identical contribution to (cu, cd) since Psi and (cu, cd) share the same
    // sigma_d parity and sigma_d (rho_1 x rho_1) sigma_d = rho_2 x rho_2.
    u_terms.resize(blocks.size());
    for (size_t bi = 0; bi < blocks.size(); ++bi) {
      const auto& pb = blocks[bi];
      bool can_fold_12 = (irrep < 4 && pb.cu < 4 && pb.cd < 4);
      for (int p = 1; p <= 3; ++p) {
        if (can_fold_12 && p == 2) continue;
        double mult = (can_fold_12 && p == 1) ? 2.0 : 1.0;
        for (int su = 0; su < 6; ++su) {
          if (bu.rho[p][pb.cu][su].empty()) continue;
          for (int sd = 0; sd < 6; ++sd) {
            if (!slot_active[su][sd]) continue;
            if (bd.rho[p][pb.cd][sd].empty()) continue;
            u_terms[bi].push_back({p, su, sd, mult});
          }
        }
      }
    }
  }

  void ensure_ws(QWorkspace& ws) const {
    if (ws.bufs.size() < buf_sizes.size()) ws.bufs.resize(buf_sizes.size());
    for (size_t i = 0; i < buf_sizes.size(); ++i)
      if (ws.bufs[i].size() < buf_sizes[i]) ws.bufs[i].resize(buf_sizes[i]);
    if (ws.sym_y.size() < max_sym_sq) ws.sym_y.resize(max_sym_sq);
  }

  static void unpack_tri(const PackedBlock& pb, const double* src, double* dst) {
    const int m = pb.mu;
    const bool is_sym = (pb.kind == BlockKind::SYM);
#pragma omp parallel for schedule(dynamic, 16) if (static_cast<size_t>(m) * m >= 16384)
    for (int i = 0; i < m; ++i) {
      const double* sp = src + pb.row_off[i];
      double* di = dst + static_cast<size_t>(i) * m;
      if (is_sym) {
        di[i] = sp[0];
        for (int j = i + 1; j < m; ++j) {
          double v = sp[j - i] * kInvSqrt2;
          di[j] = v;
          dst[static_cast<size_t>(j) * m + i] = v;
        }
      } else {
        di[i] = 0.0;
        for (int j = i + 1; j < m; ++j) {
          double v = sp[j - i - 1] * kInvSqrt2;
          di[j] = v;
          dst[static_cast<size_t>(j) * m + i] = -v;
        }
      }
    }
  }

  void apply_H(const double* x, double* y, QWorkspace& ws) const {
    if (dim == 0) return;
    ensure_ws(ws);
    SlotView slots[6][6];
    for (size_t bi = 0; bi < blocks.size(); ++bi) {
      const auto& pb = blocks[bi];
      const double* xp = x + pb.offset;
      const double* bptr = xp;
      if (pb.kind != BlockKind::RECT) {
        double* dst = ws.bufs[blk_buf_main[bi]].data();
        unpack_tri(pb, xp, dst);
        bptr = dst;
      }
      slots[pb.cu][pb.cd] = {true, bptr, pb.alpha, pb.mu, pb.md};
      if (pb.has_sd_partner) {
        slots[pb.sd_cu][pb.sd_cd] = {true, bptr, pb.alpha * pb.sd_sgn, pb.mu, pb.md};
      }
      if (pb.has_tf_partner) {
        double* td = ws.bufs[blk_buf_tr[bi]].data();
        transpose_tiled(pb.mu, pb.md, bptr, td, 1.0);
        slots[pb.tf_cu][pb.tf_cd] = {true, td, pb.alpha * pb.tf_sgn, pb.md, pb.mu};
      }
    }

    const double u4 = 0.25 * mod.U;
    for (size_t bi = 0; bi < blocks.size(); ++bi) {
      const auto& pb = blocks[bi];
      const int mu = pb.mu, md = pb.md;
      const double* B = slots[pb.cu][pb.cd].ptr;
      const double inv_a = 1.0 / pb.alpha;
      const CSR& Tu = bu.T[pb.cu];
      const CSR& Td = bd.T[pb.cd];
      const double* du = bu.diag[pb.cu].data();
      const double* dd = bd.diag[pb.cd].data();
      const double* ndu = bu.nd[pb.cu].data();
      const double* ndd = bd.nd[pb.cd].data();
      double* yp = y + pb.offset;

      std::vector<UTerm> uts;
      uts.reserve(u_terms[bi].size());
      int max_mds = 0;
      for (const auto& rt : u_terms[bi]) {
        const auto& sv = slots[rt.su][rt.sd];
        uts.push_back({&bu.rho[rt.p][pb.cu][rt.su], &bd.rho[rt.p][pb.cd][rt.sd],
                       rt.su, rt.sd, u4 * inv_a * sv.scale * rt.mult});
        max_mds = std::max(max_mds, sv.md);
      }

      if (pb.kind == BlockKind::RECT) {
        const bool par = (static_cast<size_t>(mu) * md >= 8192);
        constexpr int BR = 4;
        const int ntiles = (mu + BR - 1) / BR;
#pragma omp parallel if (par)
        {
          std::vector<double> tmp(static_cast<size_t>(BR) * max_mds);
#pragma omp for schedule(dynamic, 2)
          for (int ti = 0; ti < ntiles; ++ti) {
            const int i0 = ti * BR;
            const int br = std::min(BR, mu - i0);
            // 1 & 2. Diagonal + p=0 interaction + T_u * B (unit-stride axpy)
            for (int r = 0; r < br; ++r) {
              const int i = i0 + r;
              double* out = yp + static_cast<size_t>(i) * md;
              const double* Bi = B + static_cast<size_t>(i) * md;
              const double dui = du[i];
              const double undui = u4 * ndu[i];
              for (int j = 0; j < md; ++j) {
                out[j] = (dui + dd[j] + undui * ndd[j]) * Bi[j];
              }
              for (int k = Tu.row_ptr[i]; k < Tu.row_ptr[i + 1]; ++k) {
                const double v = Tu.val[k];
                const double* Bk = B + static_cast<size_t>(Tu.col[k]) * md;
                for (int j = 0; j < md; ++j) out[j] += v * Bk[j];
              }
            }
            // 3. B * T_d^T (share Td CSR traversal across BR=4 rows)
            if (br == 4) {
              const double* B0 = B + static_cast<size_t>(i0) * md;
              const double* B1 = B0 + md;
              const double* B2 = B1 + md;
              const double* B3 = B2 + md;
              double* O0 = yp + static_cast<size_t>(i0) * md;
              double* O1 = O0 + md;
              double* O2 = O1 + md;
              double* O3 = O2 + md;
              for (int j : Td.nz_rows) {
                double s0 = 0.0, s1 = 0.0, s2 = 0.0, s3 = 0.0;
                const int k0 = Td.row_ptr[j], k1 = Td.row_ptr[j + 1];
                for (int k = k0; k < k1; ++k) {
                  const int c = Td.col[k];
                  const double v = Td.val[k];
                  s0 += v * B0[c];
                  s1 += v * B1[c];
                  s2 += v * B2[c];
                  s3 += v * B3[c];
                }
                O0[j] += s0; O1[j] += s1; O2[j] += s2; O3[j] += s3;
              }
            } else {
              for (int r = 0; r < br; ++r) {
                const double* Bi = B + static_cast<size_t>(i0 + r) * md;
                double* out = yp + static_cast<size_t>(i0 + r) * md;
                for (int j : Td.nz_rows) {
                  double s = 0.0;
                  for (int k = Td.row_ptr[j]; k < Td.row_ptr[j + 1]; ++k)
                    s += Td.val[k] * Bi[Td.col[k]];
                  out[j] += s;
                }
              }
            }
            // 4. (U/4) sum_{p=1}^3 rho_{p,u} * Psi_src * rho_{p,d}^T
            for (const auto& ut : uts) {
              const auto& sv = slots[ut.su][ut.sd];
              const int mds = sv.md;
              const double* tps[BR];
              double ces[BR];
              double* outs[BR];
              int na = 0;
              for (int r = 0; r < br; ++r) {
                const int i = i0 + r;
                int r0 = ut.ru->row_ptr[i], r1 = ut.ru->row_ptr[i + 1];
                if (r0 == r1) continue;
                outs[na] = yp + static_cast<size_t>(i) * md;
                if (r1 - r0 == 1) {
                  tps[na] = sv.ptr + static_cast<size_t>(ut.ru->col[r0]) * mds;
                  ces[na] = ut.coeff * ut.ru->val[r0];
                } else {
                  double* tr = tmp.data() + static_cast<size_t>(na) * mds;
                  const double* s0 = sv.ptr + static_cast<size_t>(ut.ru->col[r0]) * mds;
                  const double v0 = ut.ru->val[r0];
                  for (int j = 0; j < mds; ++j) tr[j] = v0 * s0[j];
                  for (int k = r0 + 1; k < r1; ++k) {
                    const double* sk = sv.ptr + static_cast<size_t>(ut.ru->col[k]) * mds;
                    const double vk = ut.ru->val[k];
                    for (int j = 0; j < mds; ++j) tr[j] += vk * sk[j];
                  }
                  tps[na] = tr;
                  ces[na] = ut.coeff;
                }
                ++na;
              }
              if (na == 0) continue;
              const CSR& Rd = *ut.rd;
              if (na == 4) {
                for (int j : Rd.nz_rows) {
                  int d0 = Rd.row_ptr[j], d1 = Rd.row_ptr[j + 1];
                  int c0 = Rd.col[d0]; double v0 = Rd.val[d0];
                  double s0 = v0 * tps[0][c0], s1 = v0 * tps[1][c0];
                  double s2 = v0 * tps[2][c0], s3 = v0 * tps[3][c0];
                  for (int l = d0 + 1; l < d1; ++l) {
                    int cl = Rd.col[l]; double vl = Rd.val[l];
                    s0 += vl * tps[0][cl]; s1 += vl * tps[1][cl];
                    s2 += vl * tps[2][cl]; s3 += vl * tps[3][cl];
                  }
                  outs[0][j] += ces[0] * s0; outs[1][j] += ces[1] * s1;
                  outs[2][j] += ces[2] * s2; outs[3][j] += ces[3] * s3;
                }
              } else {
                for (int a = 0; a < na; ++a) {
                  const double* tp = tps[a];
                  const double ce = ces[a];
                  double* out = outs[a];
                  for (int j : Rd.nz_rows) {
                    int d0 = Rd.row_ptr[j], d1 = Rd.row_ptr[j + 1];
                    double s = Rd.val[d0] * tp[Rd.col[d0]];
                    for (int l = d0 + 1; l < d1; ++l) s += Rd.val[l] * tp[Rd.col[l]];
                    out[j] += ce * s;
                  }
                }
              }
            }
          }
        }
      } else {
        // SYM or ASYM: B^T = sym_sgn * B, and T[cu] == T[cd], so
        // T_u * B + B * T_d^T = Y + sym_sgn * Y^T where Y = T_u * B.
        const bool is_sym = (pb.kind == BlockKind::SYM);
        const double sym_sgn = is_sym ? 1.0 : -1.0;
        double* Y = ws.sym_y.data();
        const bool par = (static_cast<size_t>(mu) * mu >= 8192);
#pragma omp parallel for schedule(dynamic, 8) if (par)
        for (int i = 0; i < mu; ++i) {
          double* Yi = Y + static_cast<size_t>(i) * mu;
          int k0 = Tu.row_ptr[i], k1 = Tu.row_ptr[i + 1];
          if (k0 == k1) {
            std::memset(Yi, 0, static_cast<size_t>(mu) * sizeof(double));
          } else {
            const double v0 = Tu.val[k0];
            const double* B0 = B + static_cast<size_t>(Tu.col[k0]) * mu;
            for (int j = 0; j < mu; ++j) Yi[j] = v0 * B0[j];
            for (int k = k0 + 1; k < k1; ++k) {
              const double vk = Tu.val[k];
              const double* Bk = B + static_cast<size_t>(Tu.col[k]) * mu;
              for (int j = 0; j < mu; ++j) Yi[j] += vk * Bk[j];
            }
          }
        }
#pragma omp parallel if (par)
        {
          std::vector<double> tmp(max_mds);
          std::vector<double> row(mu);
#pragma omp for schedule(dynamic, 8)
          for (int i = 0; i < mu; ++i) {
            const int j0 = is_sym ? i : (i + 1);
            if (j0 >= mu) continue;
            const double* Bi = B + static_cast<size_t>(i) * mu;
            const double* Yi = Y + static_cast<size_t>(i) * mu;
            const double dui = du[i];
            const double undui = u4 * ndu[i];
            for (int j = j0; j < mu; ++j) {
              row[j] = (dui + dd[j] + undui * ndd[j]) * Bi[j] + Yi[j] +
                       sym_sgn * Y[static_cast<size_t>(j) * mu + i];
            }
            for (const auto& ut : uts) {
              int r0 = ut.ru->row_ptr[i], r1 = ut.ru->row_ptr[i + 1];
              if (r0 == r1) continue;
              const auto& sv = slots[ut.su][ut.sd];
              const int mds = sv.md;
              const double* tp = nullptr;
              double c_eff = ut.coeff;
              if (r1 - r0 == 1) {
                tp = sv.ptr + static_cast<size_t>(ut.ru->col[r0]) * mds;
                c_eff *= ut.ru->val[r0];
              } else {
                const double* s0 = sv.ptr + static_cast<size_t>(ut.ru->col[r0]) * mds;
                const double v0 = ut.ru->val[r0];
                for (int j = 0; j < mds; ++j) tmp[j] = v0 * s0[j];
                for (int k = r0 + 1; k < r1; ++k) {
                  const double* sk = sv.ptr + static_cast<size_t>(ut.ru->col[k]) * mds;
                  const double vk = ut.ru->val[k];
                  for (int j = 0; j < mds; ++j) tmp[j] += vk * sk[j];
                }
                tp = tmp.data();
              }
              const CSR& Rd = *ut.rd;
              for (int j = j0; j < mu; ++j) {
                int d0 = Rd.row_ptr[j], d1 = Rd.row_ptr[j + 1];
                if (d0 == d1) continue;
                double s = Rd.val[d0] * tp[Rd.col[d0]];
                for (int l = d0 + 1; l < d1; ++l) s += Rd.val[l] * tp[Rd.col[l]];
                row[j] += c_eff * s;
              }
            }
            double* op = yp + pb.row_off[i];
            if (is_sym) {
              op[0] = row[i];
              for (int j = i + 1; j < mu; ++j) op[j - i] = kSqrt2 * row[j];
            } else {
              for (int j = i + 1; j < mu; ++j) op[j - i - 1] = kSqrt2 * row[j];
            }
          }
        }
      }
    }
  }

  // Unpack a normalized packed vector into RawQState.
  void unpack_raw(const double* x, RawQState& raw) const {
    raw.init(bu, bd, Q);
    for (const auto& pb : blocks) {
      const double* xp = x + pb.offset;
      auto& main_b = raw.blk[pb.cu][pb.cd];
      if (pb.kind == BlockKind::RECT) {
        for (size_t i = 0; i < pb.len; ++i) main_b[i] = pb.alpha * xp[i];
      } else {
        unpack_tri(pb, xp, main_b.data());
        vec_scale(main_b.size(), pb.alpha, main_b.data());
      }
      if (pb.has_sd_partner) {
        auto& sb = raw.blk[pb.sd_cu][pb.sd_cd];
        for (size_t i = 0; i < main_b.size(); ++i) sb[i] = pb.sd_sgn * main_b[i];
      }
      if (pb.has_tf_partner) {
        auto& tb = raw.blk[pb.tf_cu][pb.tf_cd];
        transpose_tiled(pb.mu, pb.md, main_b.data(), tb.data(), pb.tf_sgn);
      }
    }
  }

  // Orthogonal projection of an arbitrary RawQState (same nu, nd, Q) onto this sector:
  // computes v = U_sec^T * raw (exact adjoint of unpack_raw).
  void project_from_raw(const RawQState& raw, double* out) const {
    if (raw.nu != nu || raw.nd != nd || raw.Q != Q)
      die("project_from_raw mismatch");
    for (const auto& pb : blocks) {
      double* op = out + pb.offset;
      const int mu = pb.mu, md = pb.md;
      const double* m0 = raw.blk[pb.cu][pb.cd].data();
      const double* ms = pb.has_sd_partner ? raw.blk[pb.sd_cu][pb.sd_cd].data() : nullptr;
      const double* mt = pb.has_tf_partner ? raw.blk[pb.tf_cu][pb.tf_cd].data() : nullptr;
      if (pb.kind == BlockKind::RECT) {
#pragma omp parallel for schedule(static) if (pb.len >= 16384)
        for (int i = 0; i < mu; ++i) {
          for (int j = 0; j < md; ++j) {
            size_t ij = static_cast<size_t>(i) * md + j;
            double v = m0[ij];
            if (ms) v += pb.sd_sgn * ms[ij];
            if (mt) v += pb.tf_sgn * mt[static_cast<size_t>(j) * mu + i];
            op[ij] = pb.alpha * v;
          }
        }
      } else {
        const bool is_sym = (pb.kind == BlockKind::SYM);
        const double ss = is_sym ? 1.0 : -1.0;
#pragma omp parallel for schedule(dynamic, 16) if (pb.len >= 16384)
        for (int i = 0; i < mu; ++i) {
          double* ri = op + pb.row_off[i];
          if (is_sym) {
            size_t ii = static_cast<size_t>(i) * mu + i;
            double v = m0[ii] + (ms ? pb.sd_sgn * ms[ii] : 0.0);
            ri[0] = pb.alpha * v;
          }
          for (int j = i + 1; j < mu; ++j) {
            size_t ij = static_cast<size_t>(i) * mu + j;
            size_t ji = static_cast<size_t>(j) * mu + i;
            double vij = m0[ij] + (ms ? pb.sd_sgn * ms[ij] : 0.0);
            double vji = m0[ji] + (ms ? pb.sd_sgn * ms[ji] : 0.0);
            double val = pb.alpha * kInvSqrt2 * (vij + ss * vji);
            ri[is_sym ? (j - i) : (j - i - 1)] = val;
          }
        }
      }
    }
  }

  // Expectation value <N_d> = <N_{d,up} + N_{d,dn}> on normalized packed vector x.
  double expect_nd(const double* x) const {
    double total = 0.0;
    for (const auto& pb : blocks) {
      const double* xp = x + pb.offset;
      const double* ndu = bu.nd[pb.cu].data();
      const double* ndd = bd.nd[pb.cd].data();
      const int mu = pb.mu, md = pb.md;
      double part[kRedChunks] = {};
      if (pb.kind == BlockKind::RECT) {
#pragma omp parallel for schedule(static) if (pb.len >= 16384)
        for (int c = 0; c < kRedChunks; ++c) {
          int i0 = (mu * c) / kRedChunks, i1 = (mu * (c + 1)) / kRedChunks;
          double s = 0.0;
          for (int i = i0; i < i1; ++i) {
            const double* ri = xp + static_cast<size_t>(i) * md;
            double nu_i = ndu[i];
            for (int j = 0; j < md; ++j) s += (nu_i + ndd[j]) * ri[j] * ri[j];
          }
          part[c] = s;
        }
      } else {
        const bool is_sym = (pb.kind == BlockKind::SYM);
#pragma omp parallel for schedule(static) if (pb.len >= 16384)
        for (int c = 0; c < kRedChunks; ++c) {
          int i0 = (mu * c) / kRedChunks, i1 = (mu * (c + 1)) / kRedChunks;
          double s = 0.0;
          for (int i = i0; i < i1; ++i) {
            const double* ri = xp + pb.row_off[i];
            double nu_i = ndu[i];
            if (is_sym) s += (nu_i + ndd[i]) * ri[0] * ri[0];
            for (int j = i + 1; j < mu; ++j) {
              double v = ri[is_sym ? (j - i) : (j - i - 1)];
              s += (nu_i + ndd[j]) * v * v;
            }
          }
          part[c] = s;
        }
      }
      for (int c = 0; c < kRedChunks; ++c) total += part[c];
    }
    return total;
  }
};

// Accumulate dst += coeff * (Au * src * Ad^T) where Au is CSR (mu_d x mu_s),
// Ad is CSR (md_d x md_s), src is (mu_s x md_s), dst is (mu_d x md_d).
void add_kron_csr(const CSR& Au, const CSR& Ad, const double* src, double* dst,
                  double coeff) {
  if (Au.empty() || Ad.empty() || coeff == 0.0) return;
  const int mud = Au.nrows, mdd = Ad.nrows, mds = Ad.ncols;
  const bool par = (static_cast<size_t>(mud) * mdd >= 8192);
#pragma omp parallel if (par)
  {
    std::vector<double> tmp(mds);
#pragma omp for schedule(dynamic, 8)
    for (int i = 0; i < mud; ++i) {
      int r0 = Au.row_ptr[i], r1 = Au.row_ptr[i + 1];
      if (r0 == r1) continue;
      const double* tp = nullptr;
      double ce = coeff;
      if (r1 - r0 == 1) {
        tp = src + static_cast<size_t>(Au.col[r0]) * mds;
        ce *= Au.val[r0];
      } else {
        const double* s0 = src + static_cast<size_t>(Au.col[r0]) * mds;
        double v0 = Au.val[r0];
        for (int j = 0; j < mds; ++j) tmp[j] = v0 * s0[j];
        for (int k = r0 + 1; k < r1; ++k) {
          const double* sk = src + static_cast<size_t>(Au.col[k]) * mds;
          double vk = Au.val[k];
          for (int j = 0; j < mds; ++j) tmp[j] += vk * sk[j];
        }
        tp = tmp.data();
      }
      double* out = dst + static_cast<size_t>(i) * mdd;
      for (int j = 0; j < mdd; ++j) {
        int d0 = Ad.row_ptr[j], d1 = Ad.row_ptr[j + 1];
        if (d0 == d1) continue;
        double s = Ad.val[d0] * tp[Ad.col[d0]];
        for (int l = d0 + 1; l < d1; ++l) s += Ad.val[l] * tp[Ad.col[l]];
        out[j] += ce * s;
      }
    }
  }
}

// Accumulate dst += coeff * (Au * src) (identity on dn), optionally scaled by diag_d[j].
void add_left_csr(const CSR& Au, int md, const double* src, double* dst,
                  double coeff, const double* diag_d = nullptr) {
  if (Au.empty() || md == 0 || coeff == 0.0) return;
  const int mud = Au.nrows;
#pragma omp parallel for schedule(dynamic, 8) if (static_cast<size_t>(mud) * md >= 8192)
  for (int i = 0; i < mud; ++i) {
    double* out = dst + static_cast<size_t>(i) * md;
    for (int k = Au.row_ptr[i]; k < Au.row_ptr[i + 1]; ++k) {
      double v = coeff * Au.val[k];
      const double* sk = src + static_cast<size_t>(Au.col[k]) * md;
      if (!diag_d) {
        for (int j = 0; j < md; ++j) out[j] += v * sk[j];
      } else {
        for (int j = 0; j < md; ++j) out[j] += v * diag_d[j] * sk[j];
      }
    }
  }
}

// Accumulate dst += coeff * (src * Ad^T) (identity on up), optionally scaled by diag_u[i].
void add_right_csr(int mu, const CSR& Ad, const double* src, double* dst,
                   double coeff, const double* diag_u = nullptr) {
  if (Ad.empty() || mu == 0 || coeff == 0.0) return;
  const int mdd = Ad.nrows, mds = Ad.ncols;
#pragma omp parallel for schedule(dynamic, 8) if (static_cast<size_t>(mu) * mdd >= 8192)
  for (int i = 0; i < mu; ++i) {
    double ci = diag_u ? (coeff * diag_u[i]) : coeff;
    if (ci == 0.0) continue;
    const double* si = src + static_cast<size_t>(i) * mds;
    double* out = dst + static_cast<size_t>(i) * mdd;
    for (int j = 0; j < mdd; ++j) {
      int d0 = Ad.row_ptr[j], d1 = Ad.row_ptr[j + 1];
      if (d0 == d1) continue;
      double s = Ad.val[d0] * si[Ad.col[d0]];
      for (int l = d0 + 1; l < d1; ++l) s += Ad.val[l] * si[Ad.col[l]];
      out[j] += ci * s;
    }
  }
}

// Compute <psi | S^2 | psi> = Sz(Sz+1) + ||S_+ |psi>||^2 (streaming row-by-row,
// minimal memory: only allocates raw input and 1 target row per thread!).
double compute_s2(const Sector& sec, BasisCache& bc, const RawQState& psi) {
  const double sz = 0.5 * static_cast<double>(sec.nu - sec.nd);
  if (sec.nu == sec.mod.L || sec.nd == 0) return sz * (sz + 1.0);
  const SpinBasis& bu_p = bc.get(sec.nu + 1);
  const SpinBasis& bd_m = bc.get(sec.nd - 1);
  const int L = sec.mod.L;
  // Build c^+_a (nu -> nu+1) and c_a (nd -> nd-1) for all orbitals a.
  struct OpPair { CSR cu[6][6]; CSR cd[6][6]; };
  std::vector<OpPair> ops(L);
  for (int a = 0; a < L; ++a) {
    build_fermion_op(bu_p, sec.bu, a, true, ops[a].cu);
    build_fermion_op(bd_m, sec.bd, a, false, ops[a].cd);
  }
  double sp_norm2 = 0.0;
  for (int dcu = 0; dcu < 6; ++dcu) {
    for (int dcd = 0; dcd < 6; ++dcd) {
      if ((kSubQ[dcu] ^ kSubQ[dcd]) != sec.Q) continue;
      // For irrep < 4, skip (5,5) or (5,4) and double (4,4) or (4,5) since [S_+, sigma_d]=0.
      double mult = 1.0;
      if (sec.irrep < 4) {
        if ((dcu == 5 && dcd == 5) || (dcu == 5 && dcd == 4)) continue;
        if ((dcu == 4 && dcd == 4) || (dcu == 4 && dcd == 5)) mult = 2.0;
        if (dcu < 4 && dcd < 4) {
          if (kSubSdSgn[dcu] * kSubSdSgn[dcd] != kIrrepSd[sec.irrep]) continue;
        }
      }
      const int mud = bu_p.dim(dcu), mdd = bd_m.dim(dcd);
      if (mud == 0 || mdd == 0) continue;
      struct Term { const CSR* au; const CSR* ad; const double* src; int mds; };
      std::vector<Term> terms;
      int max_mds = 0;
      for (int a = 0; a < L; ++a) {
        for (int scu = 0; scu < 6; ++scu) {
          if (ops[a].cu[dcu][scu].empty()) continue;
          for (int scd = 0; scd < 6; ++scd) {
            if (psi.blk[scu][scd].empty()) continue;
            if (ops[a].cd[dcd][scd].empty()) continue;
            terms.push_back({&ops[a].cu[dcu][scu], &ops[a].cd[dcd][scd],
                             psi.blk[scu][scd].data(), psi.md[scd]});
            max_mds = std::max(max_mds, psi.md[scd]);
          }
        }
      }
      if (terms.empty()) continue;
      double part[kRedChunks] = {};
#pragma omp parallel if (static_cast<size_t>(mud) * mdd >= 4096)
      {
        std::vector<double> row(mdd), tmp(max_mds);
#pragma omp for schedule(static)
        for (int ch = 0; ch < kRedChunks; ++ch) {
          int i0 = (mud * ch) / kRedChunks, i1 = (mud * (ch + 1)) / kRedChunks;
          double acc = 0.0;
          for (int i = i0; i < i1; ++i) {
            std::fill(row.begin(), row.end(), 0.0);
            for (const auto& t : terms) {
              int r0 = t.au->row_ptr[i], r1 = t.au->row_ptr[i + 1];
              if (r0 == r1) continue;
              const double* tp = nullptr;
              double ce = 1.0;
              if (r1 - r0 == 1) {
                tp = t.src + static_cast<size_t>(t.au->col[r0]) * t.mds;
                ce = t.au->val[r0];
              } else {
                const double* s0 = t.src + static_cast<size_t>(t.au->col[r0]) * t.mds;
                double v0 = t.au->val[r0];
                for (int j = 0; j < t.mds; ++j) tmp[j] = v0 * s0[j];
                for (int k = r0 + 1; k < r1; ++k) {
                  const double* sk = t.src + static_cast<size_t>(t.au->col[k]) * t.mds;
                  double vk = t.au->val[k];
                  for (int j = 0; j < t.mds; ++j) tmp[j] += vk * sk[j];
                }
                tp = tmp.data();
              }
              const CSR& Ad = *t.ad;
              for (int j = 0; j < mdd; ++j) {
                int d0 = Ad.row_ptr[j], d1 = Ad.row_ptr[j + 1];
                if (d0 == d1) continue;
                double s = Ad.val[d0] * tp[Ad.col[d0]];
                for (int l = d0 + 1; l < d1; ++l) s += Ad.val[l] * tp[Ad.col[l]];
                row[j] += ce * s;
              }
            }
            for (int j = 0; j < mdd; ++j) acc += row[j] * row[j];
          }
          part[ch] = acc;
        }
      }
      double bs = 0.0;
      for (int ch = 0; ch < kRedChunks; ++ch) bs += part[ch];
      sp_norm2 += mult * bs;
    }
  }
  return sz * (sz + 1.0) + sp_norm2;
}

// Apply d_{qK, spin}^{(+)} (and optionally f_{qK, spin}^{(+)}) to RawQState psi,
// then canonicalize to nu' >= nd' (via transpose T) and Q' != 1 (via sigma_d).
void apply_d_and_f(BasisCache& bc, const RawQState& psi, int qK, int spin,
                   bool is_create, RawQState& out_d, RawQState* out_f_ptr) {
  const SpinBasis& bu = bc.get(psi.nu);
  const SpinBasis& bd = bc.get(psi.nd);
  int nu_p = psi.nu + ((spin == 0) ? (is_create ? 1 : -1) : 0);
  int nd_p = psi.nd + ((spin == 1) ? (is_create ? 1 : -1) : 0);
  const SpinBasis& bu_p = bc.get(nu_p);
  const SpinBasis& bd_p = bc.get(nd_p);
  int Q_p = psi.Q ^ qK;
  const bool want_f = (out_f_ptr != nullptr);
  RawQState td, tf;
  td.init(bu_p, bd_p, Q_p);
  if (want_f) tf.init(bu_p, bd_p, Q_p);
  const double fsign = (spin == 1 && (psi.nu & 1)) ? -1.0 : 1.0;

  if (spin == 0) {
    CSR dop[4][6][6];
    int pmax = want_f ? 4 : 1;
    for (int p = 0; p < pmax; ++p)
      build_fermion_op(bu_p, bu, qK ^ p, is_create, dop[p]);
    for (int scu = 0; scu < 6; ++scu) {
      for (int scd = 0; scd < 6; ++scd) {
        if (psi.blk[scu][scd].empty()) continue;
        const double* src = psi.blk[scu][scd].data();
        for (int dcu = 0; dcu < 6; ++dcu) {
          if (!dop[0][dcu][scu].empty()) {
            add_left_csr(dop[0][dcu][scu], psi.md[scd], src,
                         td.blk[dcu][scd].data(), fsign);
            if (want_f) {
              add_left_csr(dop[0][dcu][scu], psi.md[scd], src,
                           tf.blk[dcu][scd].data(), 0.25 * fsign, bd.nd[scd].data());
            }
          }
          if (!want_f) continue;
          for (int p = 1; p <= 3; ++p) {
            if (dop[p][dcu][scu].empty()) continue;
            for (int dcd = 0; dcd < 6; ++dcd) {
              if (bd.rho[p][dcd][scd].empty()) continue;
              add_kron_csr(dop[p][dcu][scu], bd.rho[p][dcd][scd], src,
                           tf.blk[dcu][dcd].data(), 0.25 * fsign);
            }
          }
        }
      }
    }
  } else {
    CSR dop[4][6][6];
    int pmax = want_f ? 4 : 1;
    for (int p = 0; p < pmax; ++p)
      build_fermion_op(bd_p, bd, qK ^ p, is_create, dop[p]);
    for (int scu = 0; scu < 6; ++scu) {
      for (int scd = 0; scd < 6; ++scd) {
        if (psi.blk[scu][scd].empty()) continue;
        const double* src = psi.blk[scu][scd].data();
        for (int dcd = 0; dcd < 6; ++dcd) {
          if (!dop[0][dcd][scd].empty()) {
            add_right_csr(psi.mu[scu], dop[0][dcd][scd], src,
                          td.blk[scu][dcd].data(), fsign);
            if (want_f) {
              add_right_csr(psi.mu[scu], dop[0][dcd][scd], src,
                            tf.blk[scu][dcd].data(), 0.25 * fsign, bu.nd[scu].data());
            }
          }
          if (!want_f) continue;
          for (int p = 1; p <= 3; ++p) {
            if (dop[p][dcd][scd].empty()) continue;
            for (int dcu = 0; dcu < 6; ++dcu) {
              if (bu.rho[p][dcu][scu].empty()) continue;
              add_kron_csr(bu.rho[p][dcu][scu], dop[p][dcd][scd], src,
                           tf.blk[dcu][dcd].data(), 0.25 * fsign);
            }
          }
        }
      }
    }
  }

  auto canon = [&](RawQState& st) {
    if (st.nu < st.nd) {
      RawQState tr;
      tr.init(bc.get(st.nd), bc.get(st.nu), st.Q);
      for (int cu = 0; cu < 6; ++cu)
        for (int cd = 0; cd < 6; ++cd)
          if (!st.blk[cu][cd].empty())
            transpose_tiled(st.mu[cu], st.md[cd], st.blk[cu][cd].data(),
                            tr.blk[cd][cu].data(), 1.0);
      st = std::move(tr);
    }
    if (st.Q == 1) {
      RawQState sd;
      sd.init(bc.get(st.nu), bc.get(st.nd), 2);
      for (int cu = 0; cu < 6; ++cu)
        for (int cd = 0; cd < 6; ++cd)
          if (!st.blk[cu][cd].empty()) {
            int ncu = kSubSdMap[cu], ncd = kSubSdMap[cd];
            double s = static_cast<double>(kSubSdSgn[cu] * kSubSdSgn[cd]);
            auto& dst = sd.blk[ncu][ncd];
            const auto& src = st.blk[cu][cd];
            for (size_t i = 0; i < src.size(); ++i) dst[i] = s * src[i];
          }
      st = std::move(sd);
    }
  };
  canon(td);
  out_d = std::move(td);
  if (want_f) {
    canon(tf);
    *out_f_ptr = std::move(tf);
  }
}

// ---------------------------------------------------------------------------
// Thick-Restart Lanczos (TRLan) with full CGS2 reorthogonalization
// ---------------------------------------------------------------------------
struct EigResult {
  std::vector<double> evals;
  std::vector<double> res;
  std::vector<std::vector<double>> vecs;
  int matvecs = 0;
  int restarts = 0;
  bool converged = false;
  double max_orth_err = 0.0;
};

// Rotate V[0..m-1] -> V[0..k-1] using first k columns of Y (m x m row-major),
// in-place with tiny row-block buffer.
void rotate_basis_inplace(std::vector<std::vector<double>>& V, int m, int k,
                          const std::vector<double>& Y, size_t n) {
  constexpr size_t BLK = 2048;
  size_t nb = (n + BLK - 1) / BLK;
#pragma omp parallel if (n >= 16384)
  {
    std::vector<double> tmp(static_cast<size_t>(k) * BLK);
#pragma omp for schedule(static)
    for (size_t b = 0; b < nb; ++b) {
      size_t lo = b * BLK;
      size_t len = std::min(BLK, n - lo);
      std::fill(tmp.begin(), tmp.begin() + static_cast<size_t>(k) * len, 0.0);
      for (int j = 0; j < m; ++j) {
        const double* vj = V[j].data() + lo;
        const double* yj = Y.data() + static_cast<size_t>(j) * m;
        for (int r = 0; r < k; ++r) {
          double c = yj[r];
          double* tr = tmp.data() + static_cast<size_t>(r) * len;
          for (size_t i = 0; i < len; ++i) tr[i] += c * vj[i];
        }
      }
      for (int r = 0; r < k; ++r) {
        double* vr = V[r].data() + lo;
        const double* tr = tmp.data() + static_cast<size_t>(r) * len;
        std::memcpy(vr, tr, len * sizeof(double));
      }
    }
  }
}

EigResult solve_trlan(const Sector& sec, QWorkspace& ws, int nev, int m_max,
                      int max_restarts, double tol, uint64_t seed,
                      const std::vector<std::vector<double>>* locked = nullptr,
                      double e_stop = std::numeric_limits<double>::infinity(),
                      int e_stop_buf = 2, bool verbose = false,
                      double tol_buf = -1.0, bool use_pro = true,
                      bool no_dense = false) {
  EigResult er;
  const size_t n = sec.dim;
  const int nlock = locked ? static_cast<int>(locked->size()) : 0;
  if (n == 0 || nev <= 0 || static_cast<size_t>(nlock) >= n) {
    er.converged = true;
    return er;
  }
  if (tol_buf < 0.0) tol_buf = tol;
  const int avail = static_cast<int>(std::min<size_t>(n - nlock, 1000000000ULL));
  nev = std::min(nev, avail);

  // Dense path for small sectors (no locked vectors).
  if (!no_dense && n <= 800 && nlock == 0) {
    int ni = static_cast<int>(n);
    std::vector<double> A(n * n, 0.0), e(n, 0.0), col(n, 0.0);
    for (int j = 0; j < ni; ++j) {
      e[j] = 1.0;
      sec.apply_H(e.data(), col.data(), ws);
      e[j] = 0.0;
      for (int i = 0; i < ni; ++i) A[static_cast<size_t>(i) * ni + j] = col[i];
    }
    // Symmetrize tiny rounding.
    for (int i = 0; i < ni; ++i)
      for (int j = i + 1; j < ni; ++j) {
        double avg = 0.5 * (A[static_cast<size_t>(i) * ni + j] +
                            A[static_cast<size_t>(j) * ni + i]);
        A[static_cast<size_t>(i) * ni + j] = A[static_cast<size_t>(j) * ni + i] = avg;
      }
    std::vector<double> ev, Z;
    eigh_dense(ni, A, ev, Z);
    int keep = nev;
    if (std::isfinite(e_stop)) {
      int cnt = 0;
      while (cnt < ni && ev[cnt] <= e_stop) ++cnt;
      keep = std::min(nev, std::min(ni, cnt + e_stop_buf));
    }
    er.evals.resize(keep);
    er.res.resize(keep);
    er.vecs.resize(keep, std::vector<double>(n));
    for (int r = 0; r < keep; ++r) {
      er.evals[r] = ev[r];
      for (int i = 0; i < ni; ++i) er.vecs[r][i] = Z[static_cast<size_t>(i) * ni + r];
      sec.apply_H(er.vecs[r].data(), col.data(), ws);
      vec_axpy(n, -ev[r], er.vecs[r].data(), col.data());
      er.res[r] = vec_norm(n, col.data());
    }
    er.matvecs = ni;
    er.converged = true;
    return er;
  }

  m_max = std::max(m_max, nev + 8);
  m_max = std::min(m_max, avail);
  std::vector<std::vector<double>> V(m_max + 1);
  for (int j = 0; j <= m_max; ++j) V[j].assign(n, 0.0);
  std::vector<double> T(static_cast<size_t>(m_max) * m_max, 0.0);
  auto Tat = [&](int i, int j) -> double& {
    return T[static_cast<size_t>(i) * m_max + j];
  };

  uint64_t rng_cnt = 0;
  auto make_basis_ptrs = [&](int upto) {
    std::vector<const double*> ptrs;
    ptrs.reserve(nlock + upto);
    for (int i = 0; i < nlock; ++i) ptrs.push_back((*locked)[i].data());
    for (int i = 0; i < upto; ++i) ptrs.push_back(V[i].data());
    return ptrs;
  };
  auto init_rand_orth = [&](int idx) {
    for (int tries = 0; tries < 5; ++tries) {
      fill_gaussian(V[idx].data(), n, seed + 0x9e3779b9ULL * (++rng_cnt));
      auto ptrs = make_basis_ptrs(idx);
      cgs2_against(n, ptrs, V[idx].data(), 2);
      double nm = vec_norm(n, V[idx].data());
      if (nm > 1e-12) {
        vec_scale(n, 1.0 / nm, V[idx].data());
        return true;
      }
    }
    return false;
  };

  std::vector<const double*> lock_ptrs;
  lock_ptrs.reserve(nlock);
  for (int i = 0; i < nlock; ++i) lock_ptrs.push_back((*locked)[i].data());

  if (!init_rand_orth(0)) die("TRLan failed to initialize random vector");
  int k_start = 0;
  std::vector<double> theta, Y;
  int n_want_done = nev;
  const double eps_m = std::numeric_limits<double>::epsilon();
  const double pro_eta = 1e-10;
  double h_norm_est = 60.0;
  int n_reorth_calls = 0;

  for (int rst = 0; rst <= max_restarts; ++rst) {
    er.restarts = rst;
    int m_used = m_max;
    double beta_last = 0.0;
    // Conservative orthogonality tracker |<v_i, v_j>| for Wu-Simon PRO.
    const int ws_n = m_max + 1;
    std::vector<double> om(static_cast<size_t>(ws_n) * ws_n, 4.0 * eps_m);
    auto omat = [&](int i, int j) -> double& {
      return om[static_cast<size_t>(i) * ws_n + j];
    };
    for (int i = 0; i < ws_n; ++i) omat(i, i) = 1.0;
    bool force_next = true;
    for (int j = k_start; j < m_max; ++j) {
      double* w = V[j + 1].data();
      sec.apply_H(V[j].data(), w, ws);
      ++er.matvecs;
      if (j == k_start && k_start > 0) {
        for (int r = 0; r < k_start; ++r) {
          double sr = Tat(r, j);
          if (sr != 0.0) vec_axpy(n, -sr, V[r].data(), w);
        }
      } else if (j > k_start) {
        double bp = Tat(j - 1, j);
        if (bp != 0.0) vec_axpy(n, -bp, V[j - 1].data(), w);
      }
      double aj = vec_dot(n, V[j].data(), w);
      Tat(j, j) = aj;
      vec_axpy(n, -aj, V[j].data(), w);
      if (!lock_ptrs.empty()) cgs2_against(n, lock_ptrs, w, 2, true);
      double bj_pre = vec_norm(n, w);
      h_norm_est = std::max(h_norm_est, std::abs(aj) + 2.0 * bj_pre);

      bool do_reorth = (!use_pro) || force_next || (j == k_start) ||
                       (j + 1 == m_max) || (bj_pre < 1e-6 * h_norm_est);
      if (!do_reorth) {
        double max_om = 0.0;
        double rnd = 4.0 * eps_m * h_norm_est;
        double bp = (j > k_start) ? Tat(j - 1, j) : 0.0;
        for (int k = 0; k < j; ++k) {
          double acc = std::abs(Tat(k, k) - aj) * omat(j, k) + rnd;
          if (k < k_start) {
            acc += std::abs(Tat(k, k_start)) * omat(j, k_start);
          } else {
            if (k > k_start) acc += std::abs(Tat(k - 1, k)) * omat(j, k - 1);
            else if (k == k_start) {
              for (int r = 0; r < k_start; ++r)
                acc += std::abs(Tat(r, k_start)) * omat(j, r);
            }
            if (k + 1 < j) acc += std::abs(Tat(k, k + 1)) * omat(j, k + 1);
          }
          if (j > k_start && k != j - 1) acc += std::abs(bp) * omat(j - 1, k);
          double val = acc / bj_pre;
          omat(j + 1, k) = omat(k, j + 1) = val;
          max_om = std::max(max_om, val);
        }
        omat(j + 1, j) = omat(j, j + 1) = rnd / bj_pre;
        max_om = std::max(max_om, omat(j + 1, j));
        if (max_om > pro_eta) do_reorth = true;
      }

      double bj = bj_pre;
      if (do_reorth) {
        auto ptrs = make_basis_ptrs(j + 1);
        cgs2_against(n, ptrs, w, 2, true);
        ++n_reorth_calls;
        bj = vec_norm(n, w);
        for (int k = 0; k <= j; ++k) omat(j + 1, k) = omat(k, j + 1) = 4.0 * eps_m;
        // Simon's two-step rule: after a triggered reorth, also reorth the next step.
        force_next = !force_next && (j > k_start);
      } else {
        force_next = false;
      }

      if (bj < 1e-12) {
        // Invariant subspace hit.
        if (j + 1 < m_max) {
          Tat(j, j + 1) = Tat(j + 1, j) = 0.0;
          if (!init_rand_orth(j + 1)) {
            m_used = j + 1;
            beta_last = 0.0;
            break;
          }
          for (int k = 0; k <= j; ++k) omat(j + 1, k) = omat(k, j + 1) = 4.0 * eps_m;
          force_next = true;
        } else {
          beta_last = 0.0;
        }
      } else {
        vec_scale(n, 1.0 / bj, w);
        if (j + 1 < m_max) Tat(j, j + 1) = Tat(j + 1, j) = bj;
        else beta_last = bj;
      }
    }

    // Diagonalize leading m_used x m_used of T.
    std::vector<double> Tsub(static_cast<size_t>(m_used) * m_used, 0.0);
    for (int i = 0; i < m_used; ++i)
      for (int j = 0; j < m_used; ++j)
        Tsub[static_cast<size_t>(i) * m_used + j] = Tat(i, j);
    eigh_dense(m_used, Tsub, theta, Y);

    std::vector<double> ritz_res(m_used);
    for (int r = 0; r < m_used; ++r) {
      ritz_res[r] = std::abs(beta_last * Y[static_cast<size_t>(m_used - 1) * m_used + r]);
    }
    int nconv_prefix = 0;
    while (nconv_prefix < m_used && ritz_res[nconv_prefix] <= tol) ++nconv_prefix;

    bool stop_now = false;
    if (nconv_prefix >= nev || m_used == avail) {
      stop_now = true;
      n_want_done = std::min(nev, m_used);
      er.converged = true;
    } else if (std::isfinite(e_stop)) {
      // Stop early once all states <= e_stop meet tol AND e_stop_buf states
      // strictly above e_stop meet tol_buf. (Only return states meeting tol,
      // unless e_stop_buf state also meets tol, so locked/deflated basis stays exact!)
      int n_below = 0;
      while (n_below < m_used && theta[n_below] <= e_stop) ++n_below;
      int need = std::min(nev, n_below + e_stop_buf);
      if (need > n_below && nconv_prefix >= n_below) {
        bool buf_ok = true;
        for (int r = n_below; r < need; ++r) {
          if (ritz_res[r] > tol_buf || theta[r] - ritz_res[r] <= e_stop) {
            buf_ok = false;
            break;
          }
        }
        if (buf_ok) {
          stop_now = true;
          // Return only states converged to tol (plus any buf states converged to tol).
          n_want_done = std::min(need, nconv_prefix);
          er.converged = true;
        }
      }
    }
    if (verbose) {
      int chk = std::min(nev, m_used) - 1;
      std::cerr << "  [TRLan rst=" << rst << " mv=" << er.matvecs
                << " ro=" << n_reorth_calls
                << " nconv=" << nconv_prefix << "/" << nev
                << " th0=" << std::setprecision(10) << theta[0]
                << " r0=" << std::scientific << std::setprecision(2) << ritz_res[0]
                << " th_k=" << std::fixed << std::setprecision(6) << theta[chk]
                << " r_k=" << std::scientific << std::setprecision(2) << ritz_res[chk]
                << "]\n" << std::defaultfloat;
    }
    if (stop_now || rst == max_restarts) {
      if (!stop_now) n_want_done = std::min(nev, m_used);
      if (n_want_done > 0) rotate_basis_inplace(V, m_used, n_want_done, Y, n);
      break;
    }

    // Thick restart: keep k_keep Ritz vectors (adaptive between nev and m_used-6).
    int k_keep = std::max(nev, nconv_prefix + (m_used - nconv_prefix) / 2);
    k_keep = std::min(k_keep, m_used - std::max(6, (m_used - nev) / 3));
    k_keep = std::max(1, std::min(k_keep, m_used - 2));
    rotate_basis_inplace(V, m_used, k_keep, Y, n);
    // Re-orthogonalize V[m_used] into V[k_keep].
    V[k_keep].swap(V[m_used]);
    std::fill(T.begin(), T.end(), 0.0);
    for (int r = 0; r < k_keep; ++r) {
      Tat(r, r) = theta[r];
      double sr = beta_last * Y[static_cast<size_t>(m_used - 1) * m_used + r];
      Tat(r, k_keep) = Tat(k_keep, r) = sr;
    }
    if (beta_last < 1e-12) {
      if (!init_rand_orth(k_keep)) break;
      for (int r = 0; r < k_keep; ++r) Tat(r, k_keep) = Tat(k_keep, r) = 0.0;
    } else {
      auto ptrs = make_basis_ptrs(k_keep);
      cgs2_against(n, ptrs, V[k_keep].data(), 2, true);
      double nm = vec_norm(n, V[k_keep].data());
      if (nm > 1e-12) vec_scale(n, 1.0 / nm, V[k_keep].data());
      else {
        if (!init_rand_orth(k_keep)) break;
        for (int r = 0; r < k_keep; ++r) Tat(r, k_keep) = Tat(k_keep, r) = 0.0;
      }
    }
    k_start = k_keep;
  }

  // Polish mutual orthogonality of returned vectors (when PRO used) and verify
  // exact Rayleigh quotients, residuals, and orthogonality.
  std::vector<double> hv(n);
  er.evals.resize(n_want_done);
  er.res.resize(n_want_done);
  er.vecs.resize(n_want_done);
  for (int r = 0; r < n_want_done; ++r) {
    if (use_pro && (r > 0 || nlock > 0)) {
      std::vector<const double*> prev = lock_ptrs;
      for (int j = 0; j < r; ++j) prev.push_back(er.vecs[j].data());
      cgs2_against(n, prev, V[r].data(), 2, true);
    }
    double nm = vec_norm(n, V[r].data());
    vec_scale(n, 1.0 / nm, V[r].data());
    sec.apply_H(V[r].data(), hv.data(), ws);
    double rq = vec_dot(n, V[r].data(), hv.data());
    vec_axpy(n, -rq, V[r].data(), hv.data());
    er.evals[r] = rq;
    er.res[r] = vec_norm(n, hv.data());
    er.vecs[r] = std::move(V[r]);
  }
  double max_oe = 0.0;
  for (int i = 0; i < n_want_done; ++i) {
    for (int j = i + 1; j < n_want_done; ++j)
      max_oe = std::max(max_oe, std::abs(vec_dot(n, er.vecs[i].data(), er.vecs[j].data())));
    for (int j = 0; j < nlock; ++j)
      max_oe = std::max(max_oe, std::abs(vec_dot(n, er.vecs[i].data(), (*locked)[j].data())));
  }
  er.max_orth_err = max_oe;
  return er;
}

// ---------------------------------------------------------------------------
// Lanczos for dynamical resolvent (G and Bulla EOM F) and deflated FTLM
// ---------------------------------------------------------------------------
struct LanczosChain {
  double norm_d = 0.0;
  double norm_f = 0.0;
  double beta_last = 0.0;
  std::vector<double> al;
  std::vector<double> be;
  std::vector<double> c_d;  // <v_0, v_j> (detects loss of orthogonality; exact FOM)
  std::vector<double> c_f;  // <u_f, v_j> (for Bulla EOM F)
};

LanczosChain run_lanczos_chain(
    const Sector& sec, QWorkspace& ws, const std::vector<double>& v_init,
    const std::vector<double>* u_f, int max_steps, bool full_reorth,
    const std::vector<std::vector<double>>* deflate = nullptr,
    bool adaptive_res = false, std::complex<double> z_check = {0.0, 0.0},
    double res_tol = 0.0, int min_steps = 60, bool record_cd = true) {
  LanczosChain ch;
  const size_t n = sec.dim;
  if (n == 0 || max_steps <= 0) return ch;
  std::vector<const double*> def_ptrs;
  if (deflate) {
    for (const auto& dv : *deflate) def_ptrs.push_back(dv.data());
  }
  std::vector<double> v = v_init;
  if (!def_ptrs.empty()) cgs2_against(n, def_ptrs, v.data(), 2);
  ch.norm_d = vec_norm(n, v.data());
  if (u_f) ch.norm_f = vec_norm(n, u_f->data());
  if (ch.norm_d < 1e-14) return ch;
  vec_scale(n, 1.0 / ch.norm_d, v.data());

  std::vector<double> v0;
  if (record_cd) v0 = v;
  std::vector<double> vold(n, 0.0), w(n, 0.0);
  std::vector<std::vector<double>> hist;
  int steps = static_cast<int>(std::min<size_t>(max_steps, n - def_ptrs.size()));
  if (full_reorth) hist.reserve(steps);

  double b_prev = 0.0;
  for (int j = 0; j < steps; ++j) {
    if (record_cd) ch.c_d.push_back(vec_dot(n, v0.data(), v.data()));
    if (u_f) ch.c_f.push_back(vec_dot(n, u_f->data(), v.data()));
    if (full_reorth) hist.push_back(v);

    sec.apply_H(v.data(), w.data(), ws);
    if (j > 0) vec_axpy(n, -b_prev, vold.data(), w.data());
    double a = vec_dot(n, v.data(), w.data());
    ch.al.push_back(a);
    vec_axpy(n, -a, v.data(), w.data());

    if (full_reorth) {
      std::vector<const double*> ptrs = def_ptrs;
      for (const auto& hv : hist) ptrs.push_back(hv.data());
      cgs2_against(n, ptrs, w.data(), 2, true);
    } else if (!def_ptrs.empty()) {
      cgs2_against(n, def_ptrs, w.data(), 2, true);
    }

    double b = vec_norm(n, w.data());
    ch.beta_last = b;
    if (b < 1e-13) {
      ch.beta_last = 0.0;
      break;
    }
    if (adaptive_res && (j + 1) >= min_steps && ((j + 1) % 20 == 0)) {
      auto y = solve_tridiag_e0(ch.al, ch.be, z_check);
      double bnd = ch.norm_d * ch.norm_d * b * std::abs(y.back()) /
                   std::abs(z_check.imag());
      if (bnd < res_tol) break;
    }
    if (j + 1 < steps) {
      ch.be.push_back(b);
      vec_scale(n, 1.0 / b, w.data());
      vold.swap(v);
      v.swap(w);
      b_prev = b;
    }
  }
  return ch;
}

// ---------------------------------------------------------------------------
// JSON serialization helpers (full IEEE-754 precision %.17g)
// ---------------------------------------------------------------------------
void write_vec_json(std::ostream& os, const std::vector<double>& v) {
  os << "[";
  for (size_t i = 0; i < v.size(); ++i) {
    if (i) os << ",";
    os << std::setprecision(17) << v[i];
  }
  os << "]";
}

std::vector<std::pair<int, int>> target_sectors_for_Q(int nu, int nd, int Q) {
  std::vector<int> irreps;
  if (Q == 0) irreps = {0, 1};
  else if (Q == 3) irreps = {2, 3};
  else if (Q == 2) irreps = {4};
  else die("unexpected non-canonical Q=" + std::to_string(Q));
  std::vector<std::pair<int, int>> res;
  for (int irr : irreps) {
    if (nu == nd) {
      res.push_back({irr, +1});
      res.push_back({irr, -1});
    } else {
      res.push_back({irr, 0});
    }
  }
  return res;
}

// ---------------------------------------------------------------------------
// Mode: selftest (dimension check, symmetry check, exact L=8 Test 1, EOM, SU(2))
// ---------------------------------------------------------------------------
int cmd_selftest(const Model& mod, const std::string& out_json) {
  BasisCache bc(mod);
  QWorkspace ws;
  std::cout << std::setprecision(15);

  // 1. Check dimension sums and H symmetry on all (nu, nd) with nu >= nd (if L<=8)
  //    or small/selected sectors (if L>8).
  double max_sym_err = 0.0;
  double max_proj_err = 0.0;
  double max_t_diff = 0.0;
  for (int n = 0; n <= mod.L; ++n) {
    const auto& sb = bc.get(n);
    // Verify T[4] == T[5]
    if (sb.T[4].col != sb.T[5].col || sb.T[4].row_ptr != sb.T[5].row_ptr)
      die("T[4] structure != T[5]");
    for (size_t i = 0; i < sb.T[4].val.size(); ++i)
      max_t_diff = std::max(max_t_diff, std::abs(sb.T[4].val[i] - sb.T[5].val[i]));
  }
  std::cout << "max |T[4]-T[5]| = " << max_t_diff << "\n";

  auto comb = [](int n, int k) -> uint64_t {
    if (k < 0 || k > n) return 0;
    if (k > n - k) k = n - k;
    uint64_t r = 1;
    for (int i = 1; i <= k; ++i) r = r * static_cast<uint64_t>(n - k + i) / i;
    return r;
  };

  for (int nu = 0; nu <= mod.L; ++nu) {
    for (int nd = 0; nd <= nu; ++nd) {
      uint64_t expect = comb(mod.L, nu) * comb(mod.L, nd);
      uint64_t got = 0;
      for (int irr = 0; irr < 5; ++irr) {
        std::vector<int> tfs = (nu == nd) ? std::vector<int>{+1, -1} : std::vector<int>{0};
        for (int tf : tfs) {
          Sector sec(mod, bc.get(nu), bc.get(nd), irr, tf);
          got += static_cast<uint64_t>(kIrrepMult[irr]) * sec.dim;
          if (sec.dim > 0 && sec.dim <= 50000) {
            std::vector<double> x(sec.dim), y(sec.dim), hx(sec.dim), hy(sec.dim);
            fill_gaussian(x.data(), sec.dim, 1000ULL + nu * 100 + nd * 10 + irr * 2 + (tf < 0));
            fill_gaussian(y.data(), sec.dim, 2000ULL + nu * 100 + nd * 10 + irr * 2 + (tf < 0));
            double nx = vec_norm(sec.dim, x.data()), ny = vec_norm(sec.dim, y.data());
            vec_scale(sec.dim, 1.0 / nx, x.data());
            vec_scale(sec.dim, 1.0 / ny, y.data());
            sec.apply_H(x.data(), hx.data(), ws);
            sec.apply_H(y.data(), hy.data(), ws);
            double err = std::abs(vec_dot(sec.dim, x.data(), hy.data()) -
                                  vec_dot(sec.dim, hx.data(), y.data()));
            max_sym_err = std::max(max_sym_err, err);
            RawQState raw;
            sec.unpack_raw(x.data(), raw);
            max_proj_err = std::max(max_proj_err, std::abs(raw.norm2() - 1.0));
            std::vector<double> xp(sec.dim);
            sec.project_from_raw(raw, xp.data());
            vec_axpy(sec.dim, -1.0, x.data(), xp.data());
            max_proj_err = std::max(max_proj_err, vec_norm(sec.dim, xp.data()));
          }
        }
      }
      if (got != expect) {
        die("dim mismatch for (" + std::to_string(nu) + "," + std::to_string(nd) +
            "): got " + std::to_string(got) + " expected " + std::to_string(expect));
      }
    }
  }
  std::cout << "All sector dimension sums EXACT for L=" << mod.L << "\n";
  std::cout << "max |<x,Hy>-<Hx,y>| = " << max_sym_err << "\n";
  std::cout << "max unpack/project err = " << max_proj_err << "\n";

  if (mod.L != 8) return 0;

  // 2. Full exact diagonalization of L=8 using ONLY reduced sectors, AND compute
  //    Test (1) at T = 200, 400, 800 K using:
  //    (a) All (nu, nd) sectors with nu >= nd (no SU(2) shortcut)
  //    (b) SU(2) shortcut (only Sz=0 and Sz=1/2, weighted by 2S+1)
  //    (c) Both Dyson and Bulla EOM for Sigma_K!
  double t0 = wall_sec();
  struct SecKey { int nu, nd, irr, tf; };
  struct SecEig {
    SecKey key;
    std::vector<double> ev;
    std::vector<std::vector<double>> vecs;
  };
  std::vector<SecEig> all;
  double E0 = 1e100;
  double max_s2_err = 0.0;
  double max_car_err = 0.0;
  double max_eom_sum_err = 0.0;
  for (int nu = 0; nu <= 8; ++nu) {
    for (int nd = 0; nd <= nu; ++nd) {
      for (int irr = 0; irr < 5; ++irr) {
        std::vector<int> tfs = (nu == nd) ? std::vector<int>{+1, -1} : std::vector<int>{0};
        for (int tf : tfs) {
          Sector sec(mod, bc.get(nu), bc.get(nd), irr, tf);
          if (sec.dim == 0) continue;
          auto er = solve_trlan(sec, ws, static_cast<int>(sec.dim),
                                static_cast<int>(sec.dim), 0, 1e-12, 1);
          E0 = std::min(E0, er.evals[0]);
          all.push_back({{nu, nd, irr, tf}, std::move(er.evals), std::move(er.vecs)});
        }
      }
    }
  }
  std::cout << "L=8 full ED done in " << (wall_sec() - t0) << " s, E0 = " << E0 << "\n";

  // Helper to evaluate G and F from a LanczosChain (with full reorth on L=8, exact!).
  using cd = std::complex<double>;
  const double Ts[3] = {200.0, 400.0, 800.0};
  const char* kNames[4] = {"(0,0)", "(pi,0)", "(0,pi)", "(pi,pi)"};

  // Accumulate over all eigenstates with exp(-beta_min * (E - E0)) > 1e-16 (beta_min at 800 K).
  const double beta_min = 1.0 / (kKB * 800.0);
  double Z_all[3] = {}, N_all[3] = {};
  double Z_su2[3] = {}, N_su2[3] = {};
  cd G_all[3][4][2] = {}, F_all[3][4][2] = {};
  cd G_su2[3][4][2] = {}, F_su2[3][4][2] = {};

  // Index lookup for exact Lehmann via dense eigenvectors (fast!) AND test Lanczos on active states.
  auto find_sec = [&](int nu, int nd, int irr, int tf) -> const SecEig* {
    for (const auto& se : all)
      if (se.key.nu == nu && se.key.nd == nd && se.key.irr == irr && se.key.tf == tf)
        return &se;
    return nullptr;
  };

  for (const auto& se : all) {
    int nu = se.key.nu, nd = se.key.nd, irr = se.key.irr, tf = se.key.tf;
    int sp_mult = (nu == nd) ? 1 : 2;
    int d4_mult = kIrrepMult[irr];
    Sector sec(mod, bc.get(nu), bc.get(nd), irr, tf);
    for (size_t i = 0; i < se.ev.size(); ++i) {
      double ei = se.ev[i];
      for (int ti = 0; ti < 3; ++ti) {
        double w = std::exp(-(ei - E0) / (kKB * Ts[ti]));
        Z_all[ti] += sp_mult * d4_mult * w;
        N_all[ti] += sp_mult * d4_mult * (nu + nd) * w;
      }
      if (std::exp(-beta_min * (ei - E0)) < 1e-16) continue;
      RawQState psi;
      sec.unpack_raw(se.vecs[i].data(), psi);
      double nd_exp = sec.expect_nd(se.vecs[i].data());

      // Compute spin-averaged g_K, f_K for qK = 0, 2, 3 (and 1 via symmetry).
      // For irr == 4 (Q=2), average over qK=2 and qK=1 for (0,pi)/(pi,0).
      cd g_state[3][4][2] = {}, f_state[3][4][2] = {};
      int nspins = (nu == nd) ? 1 : 2;
      for (int qK = 0; qK < 4; ++qK) {
        if (qK == 1 && irr != 4) continue;  // equals qK=2 on sigma_d eigenstates
        double car_sum = 0.0;
        double eom_sum = 0.0;
        for (int spin = 0; spin < nspins; ++spin) {
          double sp_w = 1.0 / nspins;
          for (int ic = 0; ic < 2; ++ic) {
            bool is_cr = (ic == 1);
            int nup = nu + ((spin == 0) ? (is_cr ? 1 : -1) : 0);
            int ndp = nd + ((spin == 1) ? (is_cr ? 1 : -1) : 0);
            if (nup < 0 || nup > 8 || ndp < 0 || ndp > 8) continue;
            RawQState rd, rf;
            apply_d_and_f(bc, psi, qK, spin, is_cr, rd, &rf);
            auto tgts = target_sectors_for_Q(rd.nu, rd.nd, rd.Q);
            for (auto [tirr, ttf] : tgts) {
              const SecEig* tse = find_sec(rd.nu, rd.nd, tirr, ttf);
              if (!tse) continue;
              Sector tsec(mod, bc.get(rd.nu), bc.get(rd.nd), tirr, ttf);
              std::vector<double> vd(tsec.dim), vf(tsec.dim);
              tsec.project_from_raw(rd, vd.data());
              tsec.project_from_raw(rf, vf.data());
              double nd2 = vec_dot(tsec.dim, vd.data(), vd.data());
              if (nd2 < 1e-30) continue;
              car_sum += sp_w * nd2;
              eom_sum += sp_w * vec_dot(tsec.dim, vf.data(), vd.data());
              for (size_t f = 0; f < tse->ev.size(); ++f) {
                double ad = vec_dot(tsec.dim, tse->vecs[f].data(), vd.data());
                if (std::abs(ad) < 1e-16) continue;
                double af = vec_dot(tsec.dim, tse->vecs[f].data(), vf.data());
                double ef = tse->ev[f];
                double de = is_cr ? (ei - ef) : (ef - ei);
                for (int ti = 0; ti < 3; ++ti) {
                  for (int wn = 0; wn < 2; ++wn) {
                    cd z(0.0, (2 * wn + 1) * kPi * kKB * Ts[ti]);
                    cd inv = sp_w / (z + de);
                    g_state[ti][qK][wn] += (ad * ad) * inv;
                    f_state[ti][qK][wn] += (af * ad) * inv;
                  }
                }
              }
            }
          }
        }
        max_car_err = std::max(max_car_err, std::abs(car_sum - 1.0));
        // Spin-averaged <N_{d, sbar}> / 4 = <N_d> / 8.
        max_eom_sum_err = std::max(max_eom_sum_err, std::abs(eom_sum - nd_exp / 8.0));
      }
      // Symmetrize qK=1,2.
      for (int ti = 0; ti < 3; ++ti) {
        for (int wn = 0; wn < 2; ++wn) {
          if (irr != 4) {
            g_state[ti][1][wn] = g_state[ti][2][wn];
            f_state[ti][1][wn] = f_state[ti][2][wn];
          } else {
            cd ga = 0.5 * (g_state[ti][1][wn] + g_state[ti][2][wn]);
            cd fa = 0.5 * (f_state[ti][1][wn] + f_state[ti][2][wn]);
            g_state[ti][1][wn] = g_state[ti][2][wn] = ga;
            f_state[ti][1][wn] = f_state[ti][2][wn] = fa;
          }
        }
      }
      for (int ti = 0; ti < 3; ++ti) {
        double w = sp_mult * d4_mult * std::exp(-(ei - E0) / (kKB * Ts[ti]));
        for (int qK = 0; qK < 4; ++qK)
          for (int wn = 0; wn < 2; ++wn) {
            G_all[ti][qK][wn] += w * g_state[ti][qK][wn];
            F_all[ti][qK][wn] += w * f_state[ti][qK][wn];
          }
      }
      // Also accumulate SU(2) shortcut from Sz=0 or Sz=1/2 (skipping accidental
      // S-mixing only if present; check how close S^2 is to S(S+1)).
      if (nu - nd <= 1) {
        double s2 = compute_s2(sec, bc, psi);
        double s_val = 0.5 * (std::sqrt(std::max(0.0, 1.0 + 4.0 * s2)) - 1.0);
        int two_s = static_cast<int>(std::llround(2.0 * s_val));
        double s_exact = 0.5 * two_s;
        double serr = std::abs(s2 - s_exact * (s_exact + 1.0));
        max_s2_err = std::max(max_s2_err, serr);
        if (nu == nd && serr < 1e-6) {
          int expect_tf = ((two_s / 2) % 2 == 0) ? +1 : -1;
          if (tf != expect_tf) die("tf != (-1)^S violation!");
        }
        int mult_s = two_s + 1;
        for (int ti = 0; ti < 3; ++ti) {
          double w = mult_s * d4_mult * std::exp(-(ei - E0) / (kKB * Ts[ti]));
          Z_su2[ti] += w;
          N_su2[ti] += (nu + nd) * w;
          for (int qK = 0; qK < 4; ++qK)
            for (int wn = 0; wn < 2; ++wn) {
              G_su2[ti][qK][wn] += w * g_state[ti][qK][wn];
              F_su2[ti][qK][wn] += w * f_state[ti][qK][wn];
            }
        }
      }
    }
  }
  std::cout << "max CAR sum-rule err = " << max_car_err << "\n";
  std::cout << "max EOM sum-rule err = " << max_eom_sum_err << "\n";
  std::cout << "max |<S^2>-S(S+1)|   = " << max_s2_err << "\n";

  std::ofstream js;
  if (!out_json.empty()) js.open(out_json);
  if (js) js << std::setprecision(17) << "{\n \"E0\": " << E0;

  double max_eom_diff = 0.0, max_su2_diff = 0.0;
  for (int ti = 0; ti < 3; ++ti) {
    double Z = Z_all[ti], Navg = N_all[ti] / Z;
    max_su2_diff = std::max(max_su2_diff, std::abs(Z - Z_su2[ti]) / Z);
    std::cout << "T=" << Ts[ti] << " Z=" << Z << " (su2 diff=" << std::abs(Z - Z_su2[ti])
              << ") N=" << Navg << "\n";
    if (js) {
      js << ",\n \"" << static_cast<int>(Ts[ti]) << "\": {\"N\": " << Navg
         << ", \"Z\": " << Z;
    }
    for (int qK = 0; qK < 4; ++qK) {
      double sd[2], se_v[2];
      for (int wn = 0; wn < 2; ++wn) {
        cd z(0.0, (2 * wn + 1) * kPi * kKB * Ts[ti]);
        cd g = G_all[ti][qK][wn] / Z;
        cd f = F_all[ti][qK][wn] / Z;
        cd sig_d = mod.g0_inv(qK, z) - 1.0 / g;
        cd sig_e = mod.U * f / g;
        max_eom_diff = std::max(max_eom_diff, std::abs(sig_d - sig_e));
        cd gs = G_su2[ti][qK][wn] / Z_su2[ti];
        max_su2_diff = std::max(max_su2_diff, std::abs(g - gs));
        sd[wn] = -sig_d.imag();
        se_v[wn] = -sig_e.imag();
      }
      std::cout << "  " << kNames[qK] << " Dyson: " << sd[0] << " " << sd[1]
                << " R=" << sd[0] / sd[1] << "  |dEOM|="
                << std::max(std::abs(sd[0] - se_v[0]), std::abs(sd[1] - se_v[1])) << "\n";
      if (js) {
        js << ", \"" << kNames[qK] << "\": [" << sd[0] << ", " << sd[1] << ", "
           << (sd[0] / sd[1]) << "]";
      }
    }
    if (js) js << "}";
  }
  if (js) js << "\n}\n";
  std::cout << "max |Sigma_Dyson - Sigma_EOM| = " << max_eom_diff << "\n";
  std::cout << "max SU(2) shortcut diff       = " << max_su2_diff << "\n";
  return 0;
}

// ---------------------------------------------------------------------------
// Mode: bench
// ---------------------------------------------------------------------------
int cmd_bench(const Model& mod, int nu, int nd, int irr, int tf, int reps) {
  BasisCache bc(mod);
  double t0 = wall_sec();
  Sector sec(mod, bc.get(nu), bc.get(nd), irr, tf);
  double tb = wall_sec() - t0;
  QWorkspace ws;
  std::vector<double> x(sec.dim), y(sec.dim);
  fill_gaussian(x.data(), sec.dim, 42);
  sec.apply_H(x.data(), y.data(), ws);  // warmup
  double t1 = wall_sec();
  for (int r = 0; r < reps; ++r) {
    sec.apply_H((r & 1) ? y.data() : x.data(), (r & 1) ? x.data() : y.data(), ws);
  }
  double dt = (wall_sec() - t1) / reps;
  // Also test symmetry on the big sector!
  std::vector<double> z(sec.dim), hz(sec.dim);
  fill_gaussian(x.data(), sec.dim, 101);
  fill_gaussian(z.data(), sec.dim, 202);
  vec_scale(sec.dim, 1.0 / vec_norm(sec.dim, x.data()), x.data());
  vec_scale(sec.dim, 1.0 / vec_norm(sec.dim, z.data()), z.data());
  sec.apply_H(x.data(), y.data(), ws);
  sec.apply_H(z.data(), hz.data(), ws);
  double sym_err = std::abs(vec_dot(sec.dim, x.data(), hz.data()) -
                            vec_dot(sec.dim, y.data(), z.data()));
  std::cout << "bench (" << nu << "," << nd << ") irr=" << irr << " tf=" << tf
            << " dim=" << sec.dim << " (" << (sec.dim * 8.0 / 1e6) << " MB/vec)"
            << " build=" << tb << "s  apply_H=" << dt << "s"
            << "  sym_err=" << sym_err << "\n";
  return 0;
}

// Compute out[r] = <basis[r], w> for r = 0..k-1 deterministically.
void multi_dot(size_t n, const std::vector<std::vector<double>>& basis,
               const double* w, double* out) {
  const size_t k = basis.size();
  if (k == 0) return;
  if (n < 8192) {
    for (size_t r = 0; r < k; ++r) {
      double s = 0.0;
      const double* vr = basis[r].data();
      for (size_t i = 0; i < n; ++i) s += vr[i] * w[i];
      out[r] = s;
    }
    return;
  }
  std::vector<double> part(static_cast<size_t>(kRedChunks) * k, 0.0);
#pragma omp parallel for schedule(static)
  for (int c = 0; c < kRedChunks; ++c) {
    size_t lo = (n * static_cast<size_t>(c)) / kRedChunks;
    size_t hi = (n * static_cast<size_t>(c + 1)) / kRedChunks;
    double* pc = part.data() + static_cast<size_t>(c) * k;
    constexpr size_t BLK = 4096;
    for (size_t b = lo; b < hi; b += BLK) {
      size_t be = std::min(hi, b + BLK);
      for (size_t r = 0; r < k; ++r) {
        const double* vr = basis[r].data();
        double s = 0.0;
        for (size_t i = b; i < be; ++i) s += vr[i] * w[i];
        pc[r] += s;
      }
    }
  }
  for (size_t r = 0; r < k; ++r) {
    double s = 0.0;
    for (int c = 0; c < kRedChunks; ++c) s += part[static_cast<size_t>(c) * k + r];
    out[r] = s;
  }
}

// ---------------------------------------------------------------------------
// Mode: sector (TRLan exact eigenstates + S^2 + dynamical Lanczos + deflated FTLM/LTLM)
// ---------------------------------------------------------------------------
struct SectorOpts {
  std::string params;
  std::string out;
  int nu = 0, nd = 0, irr = 0, tf = 0;
  int nev = 1;
  int m_max = 36;
  int max_restarts = 40;
  double tol = 1e-10;
  double tol_buf = -1.0;
  bool use_pro = true;
  bool no_dense = false;
  double e_ref = 0.0;
  double de_eig = 1e9;     // stop TRLan once eigenvalues exceed e_ref + de_eig (+ buf)
  int de_buf = 2;
  double de_gf = -1.0;     // compute dynamical Lanczos for states with E <= e_ref + de_gf
  int dyn_from = 0;        // skip dynamical Lanczos for state index < dyn_from
  int dyn_steps = 220;
  int dyn_min = 80;
  double dyn_tol = 0.0;    // if >0, adaptive stop at T_dyn
  double dyn_tol_w = 0.0;  // if >0, Boltzmann-weighted stop: dyn_tol_w / exp(-beta*(E_i-e_ref))
  double dyn_T = 200.0;
  bool dyn_reorth = false;
  bool dyn_all_k = false;  // if true, compute qK=0,2,3 (else only antinodal (0,pi)/(pi,0))
  bool do_s2 = true;
  int ftlm_r = 0;
  int ftlm_m = 140;
  bool ftlm_reorth = false;
  int ltlm_r = 0;
  int ltlm_m1 = 160;
  int ltlm_m2 = 200;
  double ltlm_T = 200.0;
  int ltlm_kmax = 16;
  double ltlm_wcut = 1e-4;
  double ltlm_bin = 1e-4;
  bool ltlm_eom = false;
  double ltlm_skip_z = 0.0;  // skip LTLM dynamical channels if sample Z_r < ltlm_skip_z
  uint64_t seed = 20261225ULL;
  bool verbose = false;
  std::string load_vecs;   // optional binary file of previously converged eigenstates
  std::string save_vecs;   // optional binary file to save all converged eigenstates
};

int cmd_sector(const Model& mod, const SectorOpts& opt) {
  double t_start = wall_sec();
  BasisCache bc(mod);
  Sector sec(mod, bc.get(opt.nu), bc.get(opt.nd), opt.irr, opt.tf);
  QWorkspace ws;

  // Optionally load previously converged eigenstates as locked subspace.
  std::vector<std::vector<double>> locked_vecs;
  std::vector<double> locked_evals, locked_res;
  if (!opt.load_vecs.empty()) {
    std::ifstream bf(opt.load_vecs, std::ios::binary);
    if (!bf) die("cannot open load_vecs: " + opt.load_vecs);
    uint64_t hdr[2] = {0, 0};
    bf.read(reinterpret_cast<char*>(hdr), sizeof(hdr));
    if (hdr[1] != sec.dim) die("load_vecs dim mismatch");
    size_t nl = static_cast<size_t>(hdr[0]);
    locked_evals.resize(nl);
    bf.read(reinterpret_cast<char*>(locked_evals.data()), nl * sizeof(double));
    locked_vecs.resize(nl, std::vector<double>(sec.dim));
    locked_res.resize(nl, 0.0);
    std::vector<double> hv(sec.dim);
    for (size_t i = 0; i < nl; ++i) {
      bf.read(reinterpret_cast<char*>(locked_vecs[i].data()), sec.dim * sizeof(double));
      if (!bf) die("short read in load_vecs");
      sec.apply_H(locked_vecs[i].data(), hv.data(), ws);
      double rq = vec_dot(sec.dim, locked_vecs[i].data(), hv.data());
      vec_axpy(sec.dim, -rq, locked_vecs[i].data(), hv.data());
      locked_evals[i] = rq;
      locked_res[i] = vec_norm(sec.dim, hv.data());
    }
  }

  double e_stop = (opt.de_eig < 1e8) ? (opt.e_ref + opt.de_eig)
                                     : std::numeric_limits<double>::infinity();
  EigResult er;
  if (opt.nev > 0 && sec.dim > locked_vecs.size()) {
    er = solve_trlan(sec, ws, opt.nev, opt.m_max, opt.max_restarts, opt.tol,
                     opt.seed, locked_vecs.empty() ? nullptr : &locked_vecs,
                     e_stop, opt.de_buf, opt.verbose, opt.tol_buf, opt.use_pro,
                     opt.no_dense);
  } else {
    er.converged = true;
  }

  // Combine locked + newly found (keeping locked first so --dyn_from works cleanly).
  if (!locked_vecs.empty()) {
    std::vector<double> ev = locked_evals, rs = locked_res;
    std::vector<std::vector<double>> vs = std::move(locked_vecs);
    for (size_t i = 0; i < er.evals.size(); ++i) {
      ev.push_back(er.evals[i]);
      rs.push_back(er.res[i]);
      vs.push_back(std::move(er.vecs[i]));
    }
    er.evals = std::move(ev);
    er.res = std::move(rs);
    er.vecs = std::move(vs);
  }

  // Filter: keep all returned states, compute S^2, N_d, and optional dynamical Lanczos.
  // First release TRLan workspace? Already released inside solve_trlan; only er.vecs remain.
  const int nk = static_cast<int>(er.evals.size());
  std::vector<double> s2_vals(nk, -1.0), nd_vals(nk, 0.0);

  struct DynEntry {
    int state_idx;
    int qK;
    int spin;
    int is_create;
    int t_nu, t_nd, t_irr, t_tf;
    LanczosChain ch;
  };
  std::vector<DynEntry> dyn_entries;
  std::vector<double> car_errs(nk, -1.0), eom_errs(nk, -1.0);

  const double w0_check = kPi * kKB * opt.dyn_T;

  for (int i = 0; i < nk; ++i) {
    nd_vals[i] = sec.expect_nd(er.vecs[i].data());
    bool need_gf = (i >= opt.dyn_from && opt.de_gf >= 0.0 &&
                    er.evals[i] <= opt.e_ref + opt.de_gf);
    bool need_s2 = opt.do_s2;
    if (!need_gf && !need_s2) continue;
    RawQState psi;
    sec.unpack_raw(er.vecs[i].data(), psi);
    if (need_s2) {
      s2_vals[i] = compute_s2(sec, bc, psi);
    }
    if (need_gf) {
      int nspins = (opt.nu == opt.nd) ? 1 : 2;
      std::vector<int> qlist;
      if (opt.dyn_all_k) {
        if (opt.irr == 4) qlist = {0, 1, 2, 3};
        else qlist = {0, 2, 3};
      } else {
        if (opt.irr == 4) qlist = {1, 2};
        else qlist = {2};
      }
      double max_ce = 0.0, max_ee = 0.0;
      for (int qK : qlist) {
        double car = 0.0, eom = 0.0;
        for (int spin = 0; spin < nspins; ++spin) {
          double sp_w = 1.0 / nspins;
          for (int ic = 0; ic < 2; ++ic) {
            bool is_cr = (ic == 1);
            int nup = opt.nu + ((spin == 0) ? (is_cr ? 1 : -1) : 0);
            int ndp = opt.nd + ((spin == 1) ? (is_cr ? 1 : -1) : 0);
            if (nup < 0 || nup > mod.L || ndp < 0 || ndp > mod.L) continue;
            RawQState rd, rf;
            apply_d_and_f(bc, psi, qK, spin, is_cr, rd, &rf);
            double rd_n2 = rd.norm2();
            double proj_n2 = 0.0;
            auto tgts = target_sectors_for_Q(rd.nu, rd.nd, rd.Q);
            // Project each target, run Lanczos, free immediately to minimize RAM.
            for (auto [tirr, ttf] : tgts) {
              Sector tsec(mod, bc.get(rd.nu), bc.get(rd.nd), tirr, ttf);
              if (tsec.dim == 0) continue;
              std::vector<double> vd(tsec.dim), vf(tsec.dim);
              tsec.project_from_raw(rd, vd.data());
              tsec.project_from_raw(rf, vf.data());
              double nd2 = vec_dot(tsec.dim, vd.data(), vd.data());
              proj_n2 += nd2;
              if (nd2 < 1e-28) continue;
              car += sp_w * nd2;
              eom += sp_w * vec_dot(tsec.dim, vf.data(), vd.data());
              std::complex<double> zc = is_cr
                  ? std::complex<double>(er.evals[i], w0_check)
                  : std::complex<double>(er.evals[i], -w0_check);
              double eff_tol = opt.dyn_tol;
              if (opt.dyn_tol_w > 0.0) {
                double bw = std::exp(-(er.evals[i] - opt.e_ref) / (kKB * opt.dyn_T));
                eff_tol = opt.dyn_tol_w / std::max(bw, 1e-12);
                if (opt.dyn_tol > 0.0) eff_tol = std::max(eff_tol, opt.dyn_tol);
              }
              QWorkspace tws;
              auto ch = run_lanczos_chain(
                  tsec, tws, vd, &vf, opt.dyn_steps, opt.dyn_reorth, nullptr,
                  (eff_tol > 0.0), zc, eff_tol, opt.dyn_min, true);
              dyn_entries.push_back(
                  {i, qK, spin, ic, rd.nu, rd.nd, tirr, ttf, std::move(ch)});
            }
            if (std::abs(proj_n2 - rd_n2) > 1e-10) {
              die("Parseval mismatch in target projection: " +
                  std::to_string(proj_n2) + " vs " + std::to_string(rd_n2));
            }
          }
        }
        max_ce = std::max(max_ce, std::abs(car - 1.0));
        max_ee = std::max(max_ee, std::abs(eom - nd_vals[i] / 8.0));
      }
      car_errs[i] = max_ce;
      eom_errs[i] = max_ee;
    }
  }

  // Optional: save converged eigenstates (for later 2-sided TPQ if needed).
  if (!opt.save_vecs.empty() && nk > 0) {
    std::ofstream bf(opt.save_vecs, std::ios::binary);
    if (!bf) die("cannot open save_vecs: " + opt.save_vecs);
    uint64_t hdr[2] = {static_cast<uint64_t>(nk), static_cast<uint64_t>(sec.dim)};
    bf.write(reinterpret_cast<const char*>(hdr), sizeof(hdr));
    bf.write(reinterpret_cast<const char*>(er.evals.data()), nk * sizeof(double));
    for (int i = 0; i < nk; ++i)
      bf.write(reinterpret_cast<const char*>(er.vecs[i].data()), sec.dim * sizeof(double));
  }

  // Deflated FTLM on Q = I - sum_{i=0}^{nk-1} |v_i><v_i|.
  std::vector<LanczosChain> ftlm_chains;
  std::vector<double> ftlm_emin;
  size_t dim_rem = (sec.dim > static_cast<size_t>(nk)) ? (sec.dim - nk) : 0;
  if (opt.ftlm_r > 0 && dim_rem > 0) {
    std::vector<double> g(sec.dim);
    for (int r = 0; r < opt.ftlm_r; ++r) {
      uint64_t rseed = opt.seed ^ (0x2545f4914f6cdd1dULL * static_cast<uint64_t>(r + 1001));
      fill_gaussian(g.data(), sec.dim, rseed);
      auto ch = run_lanczos_chain(sec, ws, g, nullptr, opt.ftlm_m, opt.ftlm_reorth,
                                  (nk > 0 ? &er.vecs : nullptr), false, {0, 0}, 0.0,
                                  0, true);
      std::vector<double> ev;
      eigh_tridiag(ch.al, ch.be, ev, nullptr);
      ftlm_emin.push_back(ev.empty() ? 1e100 : ev[0]);
      ftlm_chains.push_back(std::move(ch));
    }
  }

  // Deflated (or undeflated) single-second-Lanczos LTLM on Q for G_tail (and F_tail).
  struct LtlmChan {
    int qK, spin, is_create;
    int t_nu, t_nd, t_irr, t_tf;
    double norm_y0 = 0.0;
    double beta_last = 0.0;
    std::vector<double> al, be;
    std::vector<double> ud_norms, uf_norms;
    std::vector<std::vector<double>> o_d;  // [K][M2]
    std::vector<std::vector<double>> o_f;  // [K][M2] (optional)
  };
  struct LtlmSample {
    double norm_g = 0.0;
    double e_shift = 0.0;
    double z_tridiag = 0.0;   // sum a_hat^2 (relative to e_shift)
    double w_norm2 = 0.0;     // ||w_beta||^2 (relative to e_shift)
    double drop_frac = 0.0;
    double max_bin_w = 0.0;
    std::vector<double> al1, be1;
    std::vector<double> eps_b;
    std::vector<LtlmChan> chans;
  };
  std::vector<LtlmSample> ltlm_samples;
  if (opt.ltlm_r > 0 && dim_rem > 0) {
    const double beta_l = 1.0 / (kKB * opt.ltlm_T);
    const size_t n = sec.dim;
    std::vector<const double*> def_ptrs;
    for (const auto& dv : er.vecs) def_ptrs.push_back(dv.data());
    for (int r = 0; r < opt.ltlm_r; ++r) {
      LtlmSample smp;
      uint64_t rseed = opt.seed ^ (0x9e3779b97f4a7c15ULL * static_cast<uint64_t>(r + 50001));
      std::vector<double> g(n);
      fill_gaussian(g.data(), n, rseed);
      if (!def_ptrs.empty()) cgs2_against(n, def_ptrs, g.data(), 2, false);
      smp.norm_g = vec_norm(n, g.data());
      if (smp.norm_g < 1e-14) continue;
      // Pass 1: Lanczos on Q H Q.
      int m1_req = static_cast<int>(std::min<size_t>(opt.ltlm_m1, dim_rem));
      std::vector<double> v(n), vold(n, 0.0), w(n, 0.0);
      for (size_t i = 0; i < n; ++i) v[i] = g[i] / smp.norm_g;
      std::vector<std::vector<double>> hist;
      if (opt.ftlm_reorth) hist.reserve(m1_req);
      double bp = 0.0;
      for (int j = 0; j < m1_req; ++j) {
        if (opt.ftlm_reorth) hist.push_back(v);
        sec.apply_H(v.data(), w.data(), ws);
        if (j > 0) vec_axpy(n, -bp, vold.data(), w.data());
        double a = vec_dot(n, v.data(), w.data());
        smp.al1.push_back(a);
        vec_axpy(n, -a, v.data(), w.data());
        if (opt.ftlm_reorth) {
          std::vector<const double*> ptrs = def_ptrs;
          for (const auto& hv : hist) ptrs.push_back(hv.data());
          cgs2_against(n, ptrs, w.data(), 2, true);
        } else if (!def_ptrs.empty()) {
          cgs2_against(n, def_ptrs, w.data(), 2, true);
        }
        double b = vec_norm(n, w.data());
        if (b < 1e-13) break;
        if (j + 1 < m1_req) {
          smp.be1.push_back(b);
          vec_scale(n, 1.0 / b, w.data());
          vold.swap(v);
          v.swap(w);
          bp = b;
        }
      }
      int m1 = static_cast<int>(smp.al1.size());
      std::vector<double> eps, U;
      eigh_tridiag(smp.al1, smp.be1, eps, &U);
      smp.e_shift = eps[0];
      std::vector<double> ahat(m1, 0.0);
      double zt = 0.0;
      for (int m = 0; m < m1; ++m) {
        double ex = -0.5 * beta_l * (eps[m] - smp.e_shift);
        double am = (ex > -700.0) ? (smp.norm_g * U[m] * std::exp(ex)) : 0.0;
        ahat[m] = am;
        zt += am * am;
      }
      smp.z_tridiag = zt;
      double z_est_ref = zt * std::exp(std::max(-700.0, -beta_l * (smp.e_shift - opt.e_ref)));
      if (opt.ltlm_skip_z > 0.0 && z_est_ref < opt.ltlm_skip_z) {
        smp.w_norm2 = zt;
        ltlm_samples.push_back(std::move(smp));
        continue;
      }
      double sz = std::sqrt(std::max(0.0, zt));
      struct Bin {
        double lo, hi, w2, we;
        std::vector<int> idx;
      };
      std::vector<Bin> bins;
      double drop2 = 0.0;
      for (int m = 0; m < m1; ++m) {
        if (std::abs(ahat[m]) <= opt.ltlm_wcut * sz) {
          drop2 += ahat[m] * ahat[m];
          continue;
        }
        double w2 = ahat[m] * ahat[m];
        if (!bins.empty() && (eps[m] - bins.back().lo) <= opt.ltlm_bin) {
          bins.back().hi = eps[m];
          bins.back().w2 += w2;
          bins.back().we += w2 * eps[m];
          bins.back().idx.push_back(m);
        } else {
          bins.push_back({eps[m], eps[m], w2, w2 * eps[m], {m}});
        }
      }
      if (bins.empty()) {
        double w2 = ahat[0] * ahat[0];
        bins.push_back({eps[0], eps[0], w2, w2 * eps[0], {0}});
        drop2 = zt - w2;
      }
      while (static_cast<int>(bins.size()) > opt.ltlm_kmax) {
        int best = 0;
        double best_gap = 1e100;
        for (int b = 0; b + 1 < static_cast<int>(bins.size()); ++b) {
          double gap = bins[b + 1].hi - bins[b].lo;
          if (gap < best_gap) { best_gap = gap; best = b; }
        }
        bins[best].hi = bins[best + 1].hi;
        bins[best].w2 += bins[best + 1].w2;
        bins[best].we += bins[best + 1].we;
        for (int id : bins[best + 1].idx) bins[best].idx.push_back(id);
        bins.erase(bins.begin() + best + 1);
      }
      const int K = static_cast<int>(bins.size());
      smp.drop_frac = (zt > 0.0) ? (drop2 / zt) : 0.0;
      smp.eps_b.resize(K);
      for (int b = 0; b < K; ++b) {
        smp.eps_b[b] = bins[b].we / bins[b].w2;
        smp.max_bin_w = std::max(smp.max_bin_w, bins[b].hi - bins[b].lo);
      }
      std::vector<double> Cw(m1, 0.0);
      std::vector<std::vector<double>> Cb(K, std::vector<double>(m1, 0.0));
      for (int j = 0; j < m1; ++j) {
        double sw = 0.0;
        const double* uj = U.data() + static_cast<size_t>(j) * m1;
        for (int m = 0; m < m1; ++m) sw += ahat[m] * uj[m];
        Cw[j] = sw;
        for (int b = 0; b < K; ++b) {
          double sb = 0.0;
          for (int m : bins[b].idx) sb += ahat[m] * uj[m];
          Cb[b][j] = sb;
        }
      }
      // Pass 2: assemble w_beta and psi_b[0..K-1].
      std::vector<double> w_beta(n, 0.0);
      std::vector<std::vector<double>> psi_b(K, std::vector<double>(n, 0.0));
      if (opt.ftlm_reorth) {
        for (int j = 0; j < m1; ++j) {
          vec_axpy(n, Cw[j], hist[j].data(), w_beta.data());
          for (int b = 0; b < K; ++b)
            vec_axpy(n, Cb[b][j], hist[j].data(), psi_b[b].data());
        }
        std::vector<std::vector<double>>().swap(hist);
      } else {
        for (size_t i = 0; i < n; ++i) { v[i] = g[i] / smp.norm_g; vold[i] = 0.0; }
        bp = 0.0;
        for (int j = 0; j < m1; ++j) {
          vec_axpy(n, Cw[j], v.data(), w_beta.data());
          for (int b = 0; b < K; ++b)
            vec_axpy(n, Cb[b][j], v.data(), psi_b[b].data());
          if (j + 1 == m1) break;
          sec.apply_H(v.data(), w.data(), ws);
          if (j > 0) vec_axpy(n, -bp, vold.data(), w.data());
          double a = vec_dot(n, v.data(), w.data());
          vec_axpy(n, -a, v.data(), w.data());
          if (!def_ptrs.empty()) cgs2_against(n, def_ptrs, w.data(), 2, true);
          double b = vec_norm(n, w.data());
          if (b < 1e-13) break;
          vec_scale(n, 1.0 / b, w.data());
          vold.swap(v);
          v.swap(w);
          bp = b;
        }
      }
      std::vector<double>().swap(g);
      std::vector<double>().swap(v);
      std::vector<double>().swap(vold);
      std::vector<double>().swap(w);
      smp.w_norm2 = vec_dot(n, w_beta.data(), w_beta.data());

      // Dynamical Lanczos from d^{(+)} |w_beta>, recording overlaps with d^{(+)} |psi_b>.
      RawQState raw_w;
      sec.unpack_raw(w_beta.data(), raw_w);
      int nspins = (opt.nu == opt.nd) ? 1 : 2;
      std::vector<int> qlist;
      if (opt.dyn_all_k) qlist = (opt.irr == 4) ? std::vector<int>{0, 1, 2, 3}
                                                : std::vector<int>{0, 2, 3};
      else qlist = (opt.irr == 4) ? std::vector<int>{1, 2} : std::vector<int>{2};
      double w_nm = std::sqrt(std::max(0.0, smp.w_norm2));
      for (int qK : qlist) {
        for (int spin = 0; spin < nspins; ++spin) {
          for (int ic = 0; ic < 2; ++ic) {
            bool is_cr = (ic == 1);
            int nup = opt.nu + ((spin == 0) ? (is_cr ? 1 : -1) : 0);
            int ndp = opt.nd + ((spin == 1) ? (is_cr ? 1 : -1) : 0);
            if (nup < 0 || nup > mod.L || ndp < 0 || ndp > mod.L) continue;
            RawQState rd_w;
            apply_d_and_f(bc, raw_w, qK, spin, is_cr, rd_w, nullptr);
            auto tgts = target_sectors_for_Q(rd_w.nu, rd_w.nd, rd_w.Q);
            for (auto [tirr, ttf] : tgts) {
              Sector tsec(mod, bc.get(rd_w.nu), bc.get(rd_w.nd), tirr, ttf);
              if (tsec.dim == 0) continue;
              std::vector<double> y0(tsec.dim);
              tsec.project_from_raw(rd_w, y0.data());
              double ny0 = vec_norm(tsec.dim, y0.data());
              if (ny0 < 1e-13 * std::max(w_nm, 1e-300)) continue;
              std::vector<std::vector<double>> ud(K, std::vector<double>(tsec.dim));
              std::vector<std::vector<double>> uf;
              if (opt.ltlm_eom) uf.assign(K, std::vector<double>(tsec.dim));
              LtlmChan lc;
              lc.qK = qK; lc.spin = spin; lc.is_create = ic;
              lc.t_nu = rd_w.nu; lc.t_nd = rd_w.nd; lc.t_irr = tirr; lc.t_tf = ttf;
              lc.norm_y0 = ny0;
              lc.ud_norms.resize(K);
              if (opt.ltlm_eom) lc.uf_norms.resize(K);
              for (int b = 0; b < K; ++b) {
                RawQState rb, rdb, rfb;
                sec.unpack_raw(psi_b[b].data(), rb);
                apply_d_and_f(bc, rb, qK, spin, is_cr, rdb, opt.ltlm_eom ? &rfb : nullptr);
                tsec.project_from_raw(rdb, ud[b].data());
                lc.ud_norms[b] = vec_norm(tsec.dim, ud[b].data());
                if (opt.ltlm_eom) {
                  tsec.project_from_raw(rfb, uf[b].data());
                  lc.uf_norms[b] = vec_norm(tsec.dim, uf[b].data());
                }
              }
              int m2 = static_cast<int>(std::min<size_t>(opt.ltlm_m2, tsec.dim));
              lc.o_d.assign(K, {});
              if (opt.ltlm_eom) lc.o_f.assign(K, {});
              std::vector<double> tv = std::move(y0);
              vec_scale(tsec.dim, 1.0 / ny0, tv.data());
              std::vector<double> tvold(tsec.dim, 0.0), tw(tsec.dim, 0.0);
              std::vector<double> dots(K);
              QWorkspace tws;
              double tbp = 0.0;
              for (int l = 0; l < m2; ++l) {
                multi_dot(tsec.dim, ud, tv.data(), dots.data());
                for (int b = 0; b < K; ++b) lc.o_d[b].push_back(dots[b]);
                if (opt.ltlm_eom) {
                  multi_dot(tsec.dim, uf, tv.data(), dots.data());
                  for (int b = 0; b < K; ++b) lc.o_f[b].push_back(dots[b]);
                }
                tsec.apply_H(tv.data(), tw.data(), tws);
                if (l > 0) vec_axpy(tsec.dim, -tbp, tvold.data(), tw.data());
                double a = vec_dot(tsec.dim, tv.data(), tw.data());
                lc.al.push_back(a);
                vec_axpy(tsec.dim, -a, tv.data(), tw.data());
                double bl = vec_norm(tsec.dim, tw.data());
                lc.beta_last = bl;
                if (bl < 1e-13) { lc.beta_last = 0.0; break; }
                if (l + 1 < m2) {
                  lc.be.push_back(bl);
                  vec_scale(tsec.dim, 1.0 / bl, tw.data());
                  tvold.swap(tv);
                  tv.swap(tw);
                  tbp = bl;
                }
              }
              smp.chans.push_back(std::move(lc));
            }
          }
        }
      }
      ltlm_samples.push_back(std::move(smp));
    }
  }

  double elapsed = wall_sec() - t_start;

  // Write JSON output.
  std::ofstream os(opt.out);
  if (!os) die("cannot open output: " + opt.out);
  os << std::setprecision(17);
  os << "{\n";
  os << "  \"nu\": " << opt.nu << ", \"nd\": " << opt.nd
     << ", \"irrep\": " << opt.irr << ", \"tf\": " << opt.tf
     << ", \"d4_mult\": " << kIrrepMult[opt.irr]
     << ", \"dim\": " << sec.dim << ", \"dim_rem\": " << dim_rem << ",\n";
  os << "  \"seed\": " << opt.seed << ", \"e_ref\": " << opt.e_ref
     << ", \"tol\": " << opt.tol << ", \"m_max\": " << opt.m_max
     << ", \"trlan_matvecs\": " << er.matvecs
     << ", \"trlan_restarts\": " << er.restarts
     << ", \"trlan_converged\": " << (er.converged ? "true" : "false")
     << ", \"max_orth_err\": " << er.max_orth_err
     << ", \"elapsed_sec\": " << elapsed << ",\n";
  os << "  \"evals\": "; write_vec_json(os, er.evals); os << ",\n";
  os << "  \"residuals\": "; write_vec_json(os, er.res); os << ",\n";
  os << "  \"s2\": "; write_vec_json(os, s2_vals); os << ",\n";
  os << "  \"nd_exp\": "; write_vec_json(os, nd_vals); os << ",\n";
  os << "  \"car_errs\": "; write_vec_json(os, car_errs); os << ",\n";
  os << "  \"eom_errs\": "; write_vec_json(os, eom_errs); os << ",\n";
  os << "  \"ftlm_reorth\": " << (opt.ftlm_reorth ? "true" : "false")
     << ", \"ftlm_emin\": "; write_vec_json(os, ftlm_emin); os << ",\n";
  os << "  \"ftlm\": [\n";
  for (size_t r = 0; r < ftlm_chains.size(); ++r) {
    const auto& ch = ftlm_chains[r];
    if (r) os << ",\n";
    os << "    {\"norm\": " << ch.norm_d << ", \"beta_last\": " << ch.beta_last
       << ", \"al\": "; write_vec_json(os, ch.al);
    os << ", \"be\": "; write_vec_json(os, ch.be);
    os << ", \"c_d\": "; write_vec_json(os, ch.c_d);
    os << "}";
  }
  os << "\n  ],\n";
  os << "  \"dyn_reorth\": " << (opt.dyn_reorth ? "true" : "false")
     << ", \"dyn\": [\n";
  for (size_t k = 0; k < dyn_entries.size(); ++k) {
    const auto& de = dyn_entries[k];
    if (k) os << ",\n";
    os << "    {\"i\": " << de.state_idx << ", \"qK\": " << de.qK
       << ", \"spin\": " << de.spin << ", \"cr\": " << de.is_create
       << ", \"t\": [" << de.t_nu << "," << de.t_nd << "," << de.t_irr << "," << de.t_tf << "]"
       << ", \"norm_d\": " << de.ch.norm_d << ", \"norm_f\": " << de.ch.norm_f
       << ", \"beta_last\": " << de.ch.beta_last
       << ", \"al\": "; write_vec_json(os, de.ch.al);
    os << ", \"be\": "; write_vec_json(os, de.ch.be);
    os << ", \"c_d\": "; write_vec_json(os, de.ch.c_d);
    os << ", \"c_f\": "; write_vec_json(os, de.ch.c_f);
    os << "}";
  }
  os << "\n  ],\n";
  os << "  \"ltlm_T\": " << opt.ltlm_T << ", \"ltlm\": [\n";
  for (size_t r = 0; r < ltlm_samples.size(); ++r) {
    const auto& s = ltlm_samples[r];
    if (r) os << ",\n";
    os << "    {\"norm_g\": " << s.norm_g << ", \"e_shift\": " << s.e_shift
       << ", \"z_tridiag\": " << s.z_tridiag << ", \"w_norm2\": " << s.w_norm2
       << ", \"drop_frac\": " << s.drop_frac << ", \"max_bin_w\": " << s.max_bin_w
       << ", \"al1\": "; write_vec_json(os, s.al1);
    os << ", \"be1\": "; write_vec_json(os, s.be1);
    os << ", \"eps_b\": "; write_vec_json(os, s.eps_b);
    os << ", \"chans\": [";
    for (size_t ci = 0; ci < s.chans.size(); ++ci) {
      const auto& lc = s.chans[ci];
      if (ci) os << ",";
      os << "{\"qK\":" << lc.qK << ",\"spin\":" << lc.spin << ",\"cr\":" << lc.is_create
         << ",\"t\":[" << lc.t_nu << "," << lc.t_nd << "," << lc.t_irr << "," << lc.t_tf << "]"
         << ",\"norm_y0\":" << lc.norm_y0 << ",\"beta_last\":" << lc.beta_last
         << ",\"al\":"; write_vec_json(os, lc.al);
      os << ",\"be\":"; write_vec_json(os, lc.be);
      os << ",\"ud_norms\":"; write_vec_json(os, lc.ud_norms);
      os << ",\"o_d\":[";
      for (size_t b = 0; b < lc.o_d.size(); ++b) {
        if (b) os << ",";
        write_vec_json(os, lc.o_d[b]);
      }
      os << "]";
      if (!lc.o_f.empty()) {
        os << ",\"uf_norms\":"; write_vec_json(os, lc.uf_norms);
        os << ",\"o_f\":[";
        for (size_t b = 0; b < lc.o_f.size(); ++b) {
          if (b) os << ",";
          write_vec_json(os, lc.o_f[b]);
        }
        os << "]";
      }
      os << "}";
    }
    os << "]}";
  }
  os << "\n  ]\n}\n";

  // Concise stdout summary.
  std::cout << std::fixed << std::setprecision(9)
            << "sector (" << opt.nu << "," << opt.nd << ") irr=" << opt.irr
            << " tf=" << opt.tf << " dim=" << sec.dim << " nk=" << nk
            << " conv=" << er.converged << " mv=" << er.matvecs;
  if (nk > 0) {
    std::cout << " E0=" << er.evals[0] << " (dE=" << (er.evals[0] - opt.e_ref)
              << ", r=" << std::scientific << std::setprecision(1) << er.res[0]
              << std::fixed << std::setprecision(6) << ")";
    if (nk > 1) std::cout << " E_last=" << (er.evals.back() - opt.e_ref);
  }
  if (!ftlm_emin.empty()) {
    double mn = *std::min_element(ftlm_emin.begin(), ftlm_emin.end());
    std::cout << " ftlm_dEmin=" << std::fixed << std::setprecision(6) << (mn - opt.e_ref);
  }
  std::cout << " dyn=" << dyn_entries.size()
            << " t=" << std::setprecision(1) << elapsed << "s\n";
  return 0;
}

}  // namespace

int main(int argc, char** argv) {
  if (argc < 3) {
    std::cerr << "usage:\n"
              << "  ed_solver selftest <params> [out.json]\n"
              << "  ed_solver bench <params> <nu> <nd> <irr> <tf> [reps]\n"
              << "  ed_solver sector --params <f> --out <f> --nu N --nd N --irr I --tf T [opts]\n";
    return 2;
  }
  std::string mode = argv[1];
  if (mode == "selftest") {
    Model mod = Model::load(argv[2]);
    std::string out = (argc >= 4) ? argv[3] : "";
    return cmd_selftest(mod, out);
  }
  if (mode == "bench") {
    if (argc < 7) die("bench needs params nu nd irr tf [reps]");
    Model mod = Model::load(argv[2]);
    int nu = std::stoi(argv[3]), nd = std::stoi(argv[4]);
    int irr = std::stoi(argv[5]), tf = std::stoi(argv[6]);
    int reps = (argc >= 8) ? std::stoi(argv[7]) : 5;
    return cmd_bench(mod, nu, nd, irr, tf, reps);
  }
  if (mode == "sector") {
    SectorOpts opt;
    for (int i = 2; i < argc; ++i) {
      std::string a = argv[i];
      auto need = [&]() -> std::string {
        if (i + 1 >= argc) die("missing value for " + a);
        return argv[++i];
      };
      if (a == "--params") opt.params = need();
      else if (a == "--out") opt.out = need();
      else if (a == "--nu") opt.nu = std::stoi(need());
      else if (a == "--nd") opt.nd = std::stoi(need());
      else if (a == "--irr") opt.irr = std::stoi(need());
      else if (a == "--tf") opt.tf = std::stoi(need());
      else if (a == "--nev") opt.nev = std::stoi(need());
      else if (a == "--m_max") opt.m_max = std::stoi(need());
      else if (a == "--max_restarts") opt.max_restarts = std::stoi(need());
      else if (a == "--tol") opt.tol = std::stod(need());
      else if (a == "--tol_buf") opt.tol_buf = std::stod(need());
      else if (a == "--pro") opt.use_pro = (std::stoi(need()) != 0);
      else if (a == "--no_dense") opt.no_dense = (std::stoi(need()) != 0);
      else if (a == "--e_ref") opt.e_ref = std::stod(need());
      else if (a == "--de_eig") opt.de_eig = std::stod(need());
      else if (a == "--de_buf") opt.de_buf = std::stoi(need());
      else if (a == "--de_gf") opt.de_gf = std::stod(need());
      else if (a == "--dyn_from") opt.dyn_from = std::stoi(need());
      else if (a == "--dyn_steps") opt.dyn_steps = std::stoi(need());
      else if (a == "--dyn_min") opt.dyn_min = std::stoi(need());
      else if (a == "--dyn_tol") opt.dyn_tol = std::stod(need());
      else if (a == "--dyn_tol_w") opt.dyn_tol_w = std::stod(need());
      else if (a == "--dyn_T") opt.dyn_T = std::stod(need());
      else if (a == "--dyn_reorth") opt.dyn_reorth = (std::stoi(need()) != 0);
      else if (a == "--dyn_all_k") opt.dyn_all_k = (std::stoi(need()) != 0);
      else if (a == "--do_s2") opt.do_s2 = (std::stoi(need()) != 0);
      else if (a == "--ftlm_r") opt.ftlm_r = std::stoi(need());
      else if (a == "--ftlm_m") opt.ftlm_m = std::stoi(need());
      else if (a == "--ftlm_reorth") opt.ftlm_reorth = (std::stoi(need()) != 0);
      else if (a == "--ltlm_r") opt.ltlm_r = std::stoi(need());
      else if (a == "--ltlm_m1") opt.ltlm_m1 = std::stoi(need());
      else if (a == "--ltlm_m2") opt.ltlm_m2 = std::stoi(need());
      else if (a == "--ltlm_T") opt.ltlm_T = std::stod(need());
      else if (a == "--ltlm_kmax") opt.ltlm_kmax = std::stoi(need());
      else if (a == "--ltlm_wcut") opt.ltlm_wcut = std::stod(need());
      else if (a == "--ltlm_bin") opt.ltlm_bin = std::stod(need());
      else if (a == "--ltlm_eom") opt.ltlm_eom = (std::stoi(need()) != 0);
      else if (a == "--ltlm_skip_z") opt.ltlm_skip_z = std::stod(need());
      else if (a == "--seed") opt.seed = std::stoull(need());
      else if (a == "--verbose") opt.verbose = (std::stoi(need()) != 0);
      else if (a == "--load_vecs") opt.load_vecs = need();
      else if (a == "--save_vecs") opt.save_vecs = need();
      else die("unknown flag: " + a);
    }
    if (opt.params.empty() || opt.out.empty()) die("sector requires --params and --out");
    Model mod = Model::load(opt.params);
    return cmd_sector(mod, opt);
  }
  die("unknown mode: " + mode);
}
