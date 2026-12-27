// hint_fast.cpp: Strictly UNTRUSTED witness-generation helpers (batched Jacobi-PCG
// and approximate lower-triangular Cholesky) compiled in a separate translation unit
// with -O3 -march=native -std=c++17 -fno-lto (no -ffast-math, so FTZ/DAZ is never enabled and crtfastmath
// is never linked). Never modifies the floating-point rounding mode or MXCSR.
// Every output (y, L) is independently validated for finiteness and certified from
// scratch inside the FE_UPWARD translation units (verify_box.cpp / verify_car.cpp / schur_cert.hpp).

#include <cstddef>
#include <cstdint>
#include <cstring>

namespace {

inline bool is_fin_u(double x) noexcept {
    uint64_t u;
    std::memcpy(&u, &x, 8);
    return (u & 0x7ff0000000000000ULL) != 0x7ff0000000000000ULL;
}

inline double dabs_u(double x) noexcept {
    uint64_t u;
    std::memcpy(&u, &x, 8);
    u &= 0x7fffffffffffffffULL;
    std::memcpy(&x, &u, 8);
    return x;
}

inline double sqrt_approx(double x) noexcept {
    if (!(x > 0.0) || !is_fin_u(x)) return 0.0;
    uint64_t u;
    std::memcpy(&u, &x, 8);
    int e = static_cast<int>((u >> 52) & 0x7ff) - 1023;
    if (e < -1022) e = -1022;
    uint64_t ru = static_cast<uint64_t>((e / 2) + 1023) << 52;
    double r = 0.0;
    std::memcpy(&r, &ru, 8);
    for (int it = 0; it < 7; ++it) {
        r = 0.5 * (r + x / r);
    }
    return r;
}

}  // namespace

extern "C" int hint_pcg_blk16(
    int n1,
    const double* __restrict__ md,
    const double* __restrict__ inv_md,
    const double* __restrict__ inv_d1,
    const int32_t* __restrict__ q_ptr,
    const int32_t* __restrict__ q_idx,
    const double* __restrict__ mv,
    double* __restrict__ y,       // n1 * 16 (initial guess in, approx sol out)
    double* __restrict__ r,       // n1 * 16 (initial residual b - A*y in, scratch)
    double* __restrict__ pv,      // n1 * 16 scratch
    double* __restrict__ ap,      // n1 * 16 scratch
    const uint8_t* __restrict__ act_in,  // 16
    double rtol2,
    int maxit
) {
    constexpr int BLK = 16;
    uint8_t act[BLK];
    for (int c = 0; c < BLK; ++c) act[c] = act_in[c];
    double rz[BLK] = {}, rn2[BLK] = {};
    for (int i = 0; i < n1; ++i) {
        const double im = inv_md[i], id1 = inv_d1[i];
        const std::size_t base = static_cast<std::size_t>(i) * BLK;
        for (int c = 0; c < BLK; ++c) {
            const double ri = r[base + c];
            const double zi = im * ri;
            pv[base + c] = zi;
            rz[c] += ri * zi;
            rn2[c] += (ri * ri) * id1;
        }
    }
    int tot_it = 0;
    for (int it = 0; it < maxit; ++it) {
        bool keep = false;
        for (int c = 0; c < BLK; ++c) {
            if (act[c] && (rn2[c] <= rtol2 || !(rz[c] > 0.0) || !is_fin_u(rz[c]))) {
                act[c] = 0;
            }
            if (act[c]) keep = true;
        }
        if (!keep) break;
        double pap[BLK] = {};
        for (int i = 0; i < n1; ++i) {
            const double mdi = md[i];
            const std::size_t base = static_cast<std::size_t>(i) * BLK;
            const double* __restrict__ pi = pv + base;
            double s[BLK];
            for (int c = 0; c < BLK; ++c) s[c] = mdi * pi[c];
            const int32_t q0 = q_ptr[i], q1 = q_ptr[i + 1];
            for (int32_t q = q0; q < q1; ++q) {
                const double w = mv[q];
                const double* __restrict__ pk = pv + static_cast<std::size_t>(q_idx[q]) * BLK;
                for (int c = 0; c < BLK; ++c) s[c] += w * pk[c];
            }
            double* __restrict__ api = ap + base;
            for (int c = 0; c < BLK; ++c) {
                api[c] = s[c];
                pap[c] += pi[c] * s[c];
            }
        }
        double al[BLK] = {};
        keep = false;
        for (int c = 0; c < BLK; ++c) {
            if (act[c]) {
                if (!(pap[c] > 0x1p-400) || !is_fin_u(pap[c]) || !(rz[c] < 0x1p400) ||
                    pap[c] <= rz[c] * 0x1p-200) {
                    act[c] = 0;
                } else {
                    al[c] = rz[c] / pap[c];
                    ++tot_it;
                    keep = true;
                }
            }
        }
        if (!keep) break;
        double rz_new[BLK] = {};
        for (int c = 0; c < BLK; ++c) rn2[c] = 0.0;
        for (int i = 0; i < n1; ++i) {
            const double im = inv_md[i], id1 = inv_d1[i];
            const std::size_t base = static_cast<std::size_t>(i) * BLK;
            for (int c = 0; c < BLK; ++c) {
                const double a = al[c];
                y[base + c] += a * pv[base + c];
                const double ri = r[base + c] - a * ap[base + c];
                r[base + c] = ri;
                rz_new[c] += (ri * ri) * im;
                rn2[c] += (ri * ri) * id1;
            }
        }
        double bt[BLK] = {};
        double am[BLK] = {};
        for (int c = 0; c < BLK; ++c) {
            if (act[c]) {
                if (!is_fin_u(rz_new[c]) || !(rz_new[c] > 0.0) || !(rz_new[c] < 0x1p400) ||
                    rz[c] <= rz_new[c] * 0x1p-200) {
                    act[c] = 0;
                } else {
                    bt[c] = rz_new[c] / rz[c];
                    am[c] = 1.0;
                    rz[c] = rz_new[c];
                }
            }
        }
        for (int i = 0; i < n1; ++i) {
            const double im = inv_md[i];
            const std::size_t base = static_cast<std::size_t>(i) * BLK;
            for (int c = 0; c < BLK; ++c) {
                pv[base + c] = (am[c] * im) * r[base + c] + bt[c] * pv[base + c];
            }
        }
    }
    return tot_it;
}

extern "C" bool hint_chol_lower(
    int n,
    const double* __restrict__ M,  // n x n row-major (lower triangle read)
    double tau,
    double* __restrict__ L         // n x n row-major (lower triangle written)
) {
    const std::size_t nn = static_cast<std::size_t>(n);
    constexpr int B = 32;
    for (int i = 0; i < n; ++i) {
        double* Li = L + static_cast<std::size_t>(i) * nn;
        const double* Mi = M + static_cast<std::size_t>(i) * nn;
        for (int j = 0; j < i; ++j) Li[j] = Mi[j];
        Li[i] = Mi[i] - tau;
    }
    for (int k0 = 0; k0 < n; k0 += B) {
        const int k1 = (k0 + B < n) ? (k0 + B) : n;
        // Panel factorization [k0, k1)
        for (int i = k0; i < k1; ++i) {
            double* Li = L + static_cast<std::size_t>(i) * nn;
            for (int j = k0; j < i; ++j) {
                const double* Lj = L + static_cast<std::size_t>(j) * nn;
                double s = Li[j];
                for (int k = k0; k < j; ++k) s -= Li[k] * Lj[k];
                const double djj = Lj[j];
                if (!(djj > 0x1p-100) || !is_fin_u(djj) || !is_fin_u(s) || dabs_u(s) > 0x1p200)
                    return false;
                const double v = s / djj;
                if (!is_fin_u(v) || dabs_u(v) > 0x1p200) return false;
                Li[j] = v;
            }
            double s = Li[i];
            for (int k = k0; k < i; ++k) s -= Li[k] * Li[k];
            if (!(s > 0x1p-200) || !is_fin_u(s)) return false;
            const double rt = sqrt_approx(s);
            if (!(rt > 0.0) || !is_fin_u(rt)) return false;
            Li[i] = rt;
        }
        // TRSM: rows [k1, n), cols [k0, k1)
        for (int i = k1; i < n; ++i) {
            double* Li = L + static_cast<std::size_t>(i) * nn;
            for (int j = k0; j < k1; ++j) {
                const double* Lj = L + static_cast<std::size_t>(j) * nn;
                double s = Li[j];
                for (int k = k0; k < j; ++k) s -= Li[k] * Lj[k];
                const double v = s / Lj[j];
                if (!is_fin_u(v) || dabs_u(v) > 0x1p200) return false;
                Li[j] = v;
            }
        }
        // Trailing SYRK: rows [k1, n), cols [k1, i] (tiled, transposed Bt for SIMD without -ffast-math)
        const int kb = k1 - k0;
        double Bt[B][B];
        for (int j0 = k1; j0 < n; j0 += B) {
            const int j1 = (j0 + B < n) ? (j0 + B) : n;
            const int jb = j1 - j0;
            for (int jj = 0; jj < jb; ++jj) {
                const double* Lj = L + static_cast<std::size_t>(j0 + jj) * nn + k0;
                for (int kk = 0; kk < kb; ++kk) Bt[kk][jj] = Lj[kk];
            }
            for (int i0 = j0; i0 < n; i0 += B) {
                const int i1 = (i0 + B < n) ? (i0 + B) : n;
                if (i0 > j0 && jb == B) {
                    for (int i = i0; i < i1; ++i) {
                        double* Li = L + static_cast<std::size_t>(i) * nn;
                        double acc[B];
                        for (int jj = 0; jj < B; ++jj) acc[jj] = Li[j0 + jj];
                        for (int kk = 0; kk < kb; ++kk) {
                            const double lik = Li[k0 + kk];
                            for (int jj = 0; jj < B; ++jj) acc[jj] -= lik * Bt[kk][jj];
                        }
                        for (int jj = 0; jj < B; ++jj) Li[j0 + jj] = acc[jj];
                    }
                } else {
                    for (int i = i0; i < i1; ++i) {
                        double* Li = L + static_cast<std::size_t>(i) * nn;
                        const int je = (j1 - 1 < i) ? jb : (i + 1 - j0);
                        for (int kk = 0; kk < kb; ++kk) {
                            const double lik = Li[k0 + kk];
                            for (int jj = 0; jj < je; ++jj) Li[j0 + jj] -= lik * Bt[kk][jj];
                        }
                    }
                }
            }
        }
    }
    return true;
}
