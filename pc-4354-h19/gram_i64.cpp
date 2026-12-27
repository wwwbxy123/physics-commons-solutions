// gram_i64.cpp: Pure-integer, zero-floating-point, overflow-proved exact 2-limb Gram kernel.
// Computes exact int64_t accumulators for U * U^T where U[i, m] = hi[i, m] * 2^25 + lo[i, m].
//   Preconditions (strictly checked at runtime; returns false on violation):
//     0 <= N <= 2048, 0 <= r <= 2048
//     |hi[i, m]| < 2^25  (33554432)
//     0 <= lo[i, m] < 2^25  (33554432)
//   Then for every 0 <= i <= j < N, with ZERO truncation error:
//     (U U^T)[i, j] = P_hh[i, j] * 2^50 + P_hl[i, j] * 2^25 + P_ll[i, j]
//   where:
//     P_hh[i, j] = sum_{m=0}^{r-1} hi[i, m] * hi[j, m],   |P_hh| < 2048 * 2^50 = 2^61 < 2^63 - 1
//     P_hl[i, j] = sum_{m=0}^{r-1} (hi[i, m] * lo[j, m] + lo[i, m] * hi[j, m]),
//                                                          |P_hl| < 2 * 2048 * 2^50 = 2^62 < 2^63 - 1
//     P_ll[i, j] = sum_{m=0}^{r-1} lo[i, m] * lo[j, m],   0 <= P_ll < 2048 * 2^50 = 2^61 < 2^63 - 1
//   Hence |(U U^T)[i, j]| < 2^111 + 2^87 + 2^61 < 2^112, so both P_p + P_m and P_p - P_m
//   fit in signed 128-bit integer arithmetic with >14 bits of headroom.
//   Compile separately (no floating-point operations exist in this translation unit):
//     g++ -O3 -std=c++17 -fwrapv -fno-lto -Wall -Wextra -c gram_i64.cpp

#include <cstddef>
#include <cstdint>
#include <cstring>

extern "C" bool gram_2limb_exact_upper(
    int N, int r,
    const int32_t* __restrict__ hi,   // (N, r) row-major
    const int32_t* __restrict__ lo,   // (N, r) row-major
    int64_t* __restrict__ P_hh,       // (N, N) row-major, fills upper triangle i <= j
    int64_t* __restrict__ P_hl,       // (N, N) row-major, fills upper triangle i <= j
    int64_t* __restrict__ P_ll,       // (N, N) row-major, fills upper triangle i <= j
    int64_t* __restrict__ scratch_hl  // (N, N) row-major, temporary for hi * lo^T
) {
    constexpr int32_t LIM = 1 << 25;
    if (N < 0 || N > 2048 || r < 0 || r > 2048) return false;
    const std::size_t nr = static_cast<std::size_t>(N) * static_cast<std::size_t>(r);
    if (nr > 0 && (hi == nullptr || lo == nullptr)) return false;
    for (std::size_t t = 0; t < nr; ++t) {
        const int32_t h = hi[t];
        const int32_t l = lo[t];
        if (h <= -LIM || h >= LIM || l < 0 || l >= LIM) return false;
    }
    const std::size_t NN = static_cast<std::size_t>(N) * static_cast<std::size_t>(N);
    if (NN == 0) return true;
    if (P_hh == nullptr || P_hl == nullptr || P_ll == nullptr || scratch_hl == nullptr) return false;
    std::memset(P_hh, 0, NN * sizeof(int64_t));
    std::memset(P_ll, 0, NN * sizeof(int64_t));
    std::memset(scratch_hl, 0, NN * sizeof(int64_t));
    if (r == 0) {
        std::memset(P_hl, 0, NN * sizeof(int64_t));
        return true;
    }

    constexpr int BM = 256;
    constexpr int BI = 64;
    for (int m0 = 0; m0 < r; m0 += BM) {
        const int m1 = (m0 + BM < r) ? (m0 + BM) : r;
        for (int i0 = 0; i0 < N; i0 += BI) {
            const int i1 = (i0 + BI < N) ? (i0 + BI) : N;
            // P_hh and P_ll upper triangles (j0 >= i0)
            for (int j0 = i0; j0 < N; j0 += BI) {
                const int j1 = (j0 + BI < N) ? (j0 + BI) : N;
                for (int i = i0; i < i1; ++i) {
                    const int32_t* hi_i = hi + static_cast<std::size_t>(i) * r;
                    int64_t* out_hh = P_hh + static_cast<std::size_t>(i) * N;
                    const int js = (j0 == i0) ? i : j0;
                    for (int j = js; j < j1; ++j) {
                        const int32_t* hi_j = hi + static_cast<std::size_t>(j) * r;
                        int64_t s = 0;
                        for (int m = m0; m < m1; ++m) {
                            s += static_cast<int64_t>(hi_i[m]) * static_cast<int64_t>(hi_j[m]);
                        }
                        out_hh[j] += s;
                    }
                }
                for (int i = i0; i < i1; ++i) {
                    const int32_t* lo_i = lo + static_cast<std::size_t>(i) * r;
                    int64_t* out_ll = P_ll + static_cast<std::size_t>(i) * N;
                    const int js = (j0 == i0) ? i : j0;
                    for (int j = js; j < j1; ++j) {
                        const int32_t* lo_j = lo + static_cast<std::size_t>(j) * r;
                        int64_t s = 0;
                        for (int m = m0; m < m1; ++m) {
                            s += static_cast<int64_t>(lo_i[m]) * static_cast<int64_t>(lo_j[m]);
                        }
                        out_ll[j] += s;
                    }
                }
            }
            // scratch_hl = hi * lo^T (full N x N, then symmetrize into P_hl upper triangle)
            for (int j0 = 0; j0 < N; j0 += BI) {
                const int j1 = (j0 + BI < N) ? (j0 + BI) : N;
                for (int i = i0; i < i1; ++i) {
                    const int32_t* hi_i = hi + static_cast<std::size_t>(i) * r;
                    int64_t* out_i = scratch_hl + static_cast<std::size_t>(i) * N;
                    for (int j = j0; j < j1; ++j) {
                        const int32_t* lo_j = lo + static_cast<std::size_t>(j) * r;
                        int64_t s = 0;
                        for (int m = m0; m < m1; ++m) {
                            s += static_cast<int64_t>(hi_i[m]) * static_cast<int64_t>(lo_j[m]);
                        }
                        out_i[j] += s;
                    }
                }
            }
        }
    }
    for (int i = 0; i < N; ++i) {
        for (int j = i; j < N; ++j) {
            P_hl[static_cast<std::size_t>(i) * N + j] =
                scratch_hl[static_cast<std::size_t>(i) * N + j] +
                scratch_hl[static_cast<std::size_t>(j) * N + i];
        }
    }
    return true;
}
