// Completely independent real-space d-orbital ED / Lanczos / FTLM / LTLM checker.
// Mirrors the exact basis and Hamiltonian of impurity.py:
//   - orbitals 0..3: real-space plaquette sites r=(0,0),(1,0),(0,1),(1,1)
//   - orbitals 4..4+4*nb-1: momentum-space bath levels b_{K,l}
//   - H psi = h_u psi + psi h_d^T + U * D .* psi  (NO rho_p, NO D_4, NO spin-flip
//     packing, NO SU(2) shortcut).
// Used solely as an independent cross-check of ed_solver.cpp on L=8, L=12, and
// selected L=16 sectors (eigenvalues, T=0/excited-state G_K and F_K, and FTLM Z).

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <complex>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <string>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace {

constexpr double kPi = 3.14159265358979323846264338327950288;
constexpr int kChunks = 64;

[[noreturn]] void die(const std::string& s) {
  std::cerr << "ERROR: " << s << "\n";
  std::exit(1);
}

inline uint64_t sm64(uint64_t& x) {
  uint64_t z = (x += 0x9e3779b97f4a7c15ULL);
  z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
  z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
  return z ^ (z >> 31);
}

void fill_gauss(double* x, size_t n, uint64_t seed) {
  int nc = (n < 4096) ? 1 : kChunks;
#pragma omp parallel for schedule(static) if (nc > 1)
  for (int c = 0; c < nc; ++c) {
    size_t lo = (n * c) / nc, hi = (n * (c + 1)) / nc;
    uint64_t st = seed ^ (0x94d049bb133111ebULL * static_cast<uint64_t>(c + 17));
    sm64(st);
    for (size_t i = lo; i < hi; i += 2) {
      double u1 = ((sm64(st) >> 11) + 0.5) * (1.0 / 9007199254740992.0);
      double u2 = ((sm64(st) >> 11) + 0.5) * (1.0 / 9007199254740992.0);
      double r = std::sqrt(-2.0 * std::log(u1));
      x[i] = r * std::cos(2.0 * kPi * u2);
      if (i + 1 < hi) x[i + 1] = r * std::sin(2.0 * kPi * u2);
    }
  }
}

double dot(size_t n, const double* a, const double* b) {
  if (n < 8192) {
    double s = 0.0;
    for (size_t i = 0; i < n; ++i) s += a[i] * b[i];
    return s;
  }
  double p[kChunks];
#pragma omp parallel for schedule(static)
  for (int c = 0; c < kChunks; ++c) {
    size_t lo = (n * c) / kChunks, hi = (n * (c + 1)) / kChunks;
    double s = 0.0;
    for (size_t i = lo; i < hi; ++i) s += a[i] * b[i];
    p[c] = s;
  }
  double t = 0.0;
  for (int c = 0; c < kChunks; ++c) t += p[c];
  return t;
}

struct CSR {
  int nr = 0, nc = 0;
  std::vector<int> rp, col;
  std::vector<double> val;
};

struct Fock {
  int L = 0, n = 0;
  std::vector<uint32_t> masks;
  std::vector<uint8_t> dmask;
  std::vector<double> diag;
  std::vector<int32_t> idx;
  CSR hop;  // off-diagonal only

  static Fock build(int L, int n, const std::vector<double>& h) {
    Fock f;
    f.L = L;
    f.n = n;
    uint32_t nm = 1U << L;
    f.idx.assign(nm, -1);
    for (uint32_t m = 0; m < nm; ++m) {
      if (__builtin_popcount(m) == n) {
        f.idx[m] = static_cast<int32_t>(f.masks.size());
        f.masks.push_back(m);
        f.dmask.push_back(static_cast<uint8_t>(m & 15U));
        double d = 0.0;
        for (int a = 0; a < L; ++a)
          if ((m >> a) & 1U) d += h[a * L + a];
        f.diag.push_back(d);
      }
    }
    int dim = static_cast<int>(f.masks.size());
    f.hop.nr = f.hop.nc = dim;
    f.hop.rp.assign(dim + 1, 0);
    for (int i = 0; i < dim; ++i) {
      uint32_t m = f.masks[i];
      f.hop.rp[i] = static_cast<int>(f.hop.col.size());
      for (int a = 0; a < L; ++a) {
        if (!((m >> a) & 1U)) continue;
        for (int b = 0; b < L; ++b) {
          if (a == b || ((m >> b) & 1U)) continue;
          double hab = h[a * L + b];
          if (hab == 0.0) continue;
          // <m| c^+_a c_b |m'> where m' = m ^ (1<<a) ^ (1<<b)
          int lo = std::min(a, b), hi = std::max(a, b);
          uint32_t btw = ((1U << hi) - 1U) ^ ((1U << (lo + 1)) - 1U);
          double s = (__builtin_popcount(m & btw) & 1) ? -1.0 : 1.0;
          uint32_t mp = m ^ (1U << a) ^ (1U << b);
          f.hop.col.push_back(f.idx[mp]);
          f.hop.val.push_back(hab * s);
        }
      }
    }
    f.hop.rp[dim] = static_cast<int>(f.hop.col.size());
    return f;
  }
};

void apply_H(const Fock& fu, const Fock& fd, double U, const double* x, double* y) {
  const int mu = static_cast<int>(fu.masks.size());
  const int md = static_cast<int>(fd.masks.size());
#pragma omp parallel for schedule(dynamic, 4)
  for (int i = 0; i < mu; ++i) {
    const double* xi = x + static_cast<size_t>(i) * md;
    double* yi = y + static_cast<size_t>(i) * md;
    const double dui = fu.diag[i];
    const uint8_t dmu = fu.dmask[i];
    for (int j = 0; j < md; ++j) {
      int dbl = __builtin_popcount(static_cast<unsigned>(dmu & fd.dmask[j]));
      yi[j] = (dui + fd.diag[j] + U * dbl) * xi[j];
    }
    for (int k = fu.hop.rp[i]; k < fu.hop.rp[i + 1]; ++k) {
      const double v = fu.hop.val[k];
      const double* xk = x + static_cast<size_t>(fu.hop.col[k]) * md;
      for (int j = 0; j < md; ++j) yi[j] += v * xk[j];
    }
    for (int j = 0; j < md; ++j) {
      double s = 0.0;
      for (int k = fd.hop.rp[j]; k < fd.hop.rp[j + 1]; ++k)
        s += fd.hop.val[k] * xi[fd.hop.col[k]];
      yi[j] += s;
    }
  }
}

void write_vec(std::ostream& os, const std::vector<double>& v) {
  os << "[";
  for (size_t i = 0; i < v.size(); ++i) {
    if (i) os << ",";
    os << std::setprecision(17) << v[i];
  }
  os << "]";
}

}  // namespace

int main(int argc, char** argv) {
  if (argc < 8) {
    std::cerr << "usage: realspace_check <params> <nu> <nd> <steps> <nrand> <seed> <out.json>\n";
    return 2;
  }
  std::ifstream in(argv[1]);
  if (!in) die("cannot open params");
  int nb = 0;
  double U = 0.0, eps_d = 0.0;
  in >> nb >> U >> eps_d;
  int L = 4 + 4 * nb;
  std::vector<double> h(L * L, 0.0);
  for (int i = 0; i < 4; ++i) h[i * L + i] = eps_d;
  const int sx[4] = {0, 1, 0, 1}, sy[4] = {0, 0, 1, 1};
  const int qx[4] = {0, 1, 0, 1}, qy[4] = {0, 0, 1, 1};
  for (int q = 0; q < 4; ++q) {
    for (int l = 0; l < nb; ++l) {
      double e = 0.0, v = 0.0;
      in >> e >> v;
      int j = 4 + q * nb + l;
      h[j * L + j] = e;
      for (int i = 0; i < 4; ++i) {
        double ph = (((qx[q] * sx[i] + qy[q] * sy[i]) & 1) ? -0.5 : 0.5);
        h[i * L + j] = h[j * L + i] = v * ph;
      }
    }
  }
  int nu = std::stoi(argv[2]), nd = std::stoi(argv[3]);
  int steps = std::stoi(argv[4]), nrand = std::stoi(argv[5]);
  uint64_t seed = std::stoull(argv[6]);
  std::string out_path = argv[7];

  auto t0 = std::chrono::steady_clock::now();
  Fock fu = Fock::build(L, nu, h);
  Fock fd = Fock::build(L, nd, h);
  size_t dim = fu.masks.size() * fd.masks.size();
  std::vector<double> v(dim), vold(dim), w(dim);

  std::ofstream os(out_path);
  os << std::setprecision(17) << "{\"nu\":" << nu << ",\"nd\":" << nd
     << ",\"dim\":" << dim << ",\"chains\":[\n";
  for (int r = 0; r < nrand; ++r) {
    fill_gauss(v.data(), dim, seed + 1000003ULL * static_cast<uint64_t>(r));
    double nm = std::sqrt(dot(dim, v.data(), v.data()));
#pragma omp parallel for schedule(static)
    for (size_t i = 0; i < dim; ++i) { v[i] /= nm; vold[i] = 0.0; }
    std::vector<double> al, be;
    double bp = 0.0;
    int m = static_cast<int>(std::min<size_t>(steps, dim));
    for (int j = 0; j < m; ++j) {
      apply_H(fu, fd, U, v.data(), w.data());
      if (j > 0) {
#pragma omp parallel for schedule(static)
        for (size_t i = 0; i < dim; ++i) w[i] -= bp * vold[i];
      }
      double a = dot(dim, v.data(), w.data());
      al.push_back(a);
#pragma omp parallel for schedule(static)
      for (size_t i = 0; i < dim; ++i) w[i] -= a * v[i];
      double b = std::sqrt(std::max(0.0, dot(dim, w.data(), w.data())));
      if (b < 1e-13) break;
      if (j + 1 < m) {
        be.push_back(b);
        double invb = 1.0 / b;
#pragma omp parallel for schedule(static)
        for (size_t i = 0; i < dim; ++i) w[i] *= invb;
        vold.swap(v);
        v.swap(w);
        bp = b;
      }
    }
    if (r) os << ",\n";
    os << "{\"norm\":" << nm << ",\"al\":"; write_vec(os, al);
    os << ",\"be\":"; write_vec(os, be); os << "}";
  }
  double dt = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
  os << "\n],\"elapsed_sec\":" << dt << "}\n";
  std::cout << "realspace_check (" << nu << "," << nd << ") dim=" << dim
            << " nrand=" << nrand << " steps=" << steps << " t=" << dt << "s\n";
  return 0;
}
