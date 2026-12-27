// gram_i64.cpp: Pure-integer, zero-floating-point, overflow-proved exact 2-limb Gram kernel.
// Computes the EXACT 128-bit integer upper triangle of U * U^T where
//   U[i, m] = hi[i, m] * 2^26 + lo[i, m]   (|U[i, m]| < 2^52).
//
// Preconditions (strictly checked at runtime; returns false on violation):
//   0 <= N <= 4096, 0 <= r <= 4096
//   |hi[i, m]| < 2^26  (67108864)
//   0 <= lo[i, m] < 2^26  (67108864)
//
// Exact Karatsuba identity per block [m0, m1) of length <= BM = 256 = 2^8:
//   Let sm[i, m] = hi[i, m] + lo[i, m]; then -2^26 < sm[i, m] < 2^27, so |sm| < 2^27.
//   shh = sum_{m=m0}^{m1-1} hi[i, m] * hi[j, m],   |shh| < 256 * 2^52 = 2^60 < 2^63 - 1
//   sll = sum_{m=m0}^{m1-1} lo[i, m] * lo[j, m],   0 <= sll < 256 * 2^52 = 2^60 < 2^63 - 1
//   sss = sum_{m=m0}^{m1-1} sm[i, m] * sm[j, m],   |sss| < 256 * 2^54 = 2^62 < 2^63 - 1
//   |sss - shh| < 2^62 + 2^60 < 2^63 - 1
//   shl = (sss - shh) - sll = sum (hi[i, m]*lo[j, m] + lo[i, m]*hi[j, m]),
//                                                   |shl| < 2 * 256 * 2^52 = 2^61 < 2^63 - 1
//   Block contribution: shh * 2^52 + shl * 2^26 + sll (multiplied, never left-shifting
//   negative signed integers, so strictly defined in C++17).
//   Total over all m in [0, r):
//     |P_out[i, j]| = |sum_{m=0}^{r-1} U[i, m] * U[j, m]| < 4096 * 2^104 = 2^116 < 2^127 - 1.
//   No limb is dropped: P_out[i, j] is bit-for-bit exact for every 0 <= i <= j < N.
//
// Compile separately (no floating-point operations exist in this translation unit):
//   g++ -O3 -march=native -std=c++17 -fno-lto -fwrapv -Wall -Wextra -Werror -c gram_i64.cpp

#include <cstddef>
#include <cstdint>
#include <cstring>
#include <vector>

namespace {

constexpr int BM = 256;
constexpr int BI = 64;

inline void sym_tile_dot(
    const int32_t* __restrict__ A, int r,
    int m0, int m1,
    int i0, int i1, int j0, int j1,
    int64_t tile[BI][BI]
) {
    const bool diag = (i0 == j0);
    for (int i = i0; i < i1; ++i) {
        const int32_t* ai = A + static_cast<std::size_t>(i) * r;
        const int ii = i - i0;
        const int js = diag ? i : j0;
        for (int j = js; j < j1; ++j) {
            const int32_t* aj = A + static_cast<std::size_t>(j) * r;
            int64_t s = 0;
            for (int m = m0; m < m1; ++m) {
                s += static_cast<int64_t>(ai[m]) * static_cast<int64_t>(aj[m]);
            }
            tile[ii][j - j0] = s;
        }
    }
}

}  // namespace

extern "C" bool gram_2limb_exact_upper(
    int N, int r,
    const int32_t* __restrict__ hi,   // (N, r) row-major, |hi| < 2^26
    const int32_t* __restrict__ lo,   // (N, r) row-major, 0 <= lo < 2^26
    __int128* __restrict__ P_out      // (N, N) row-major, fills exact upper triangle i <= j
) {
    constexpr int32_t LIM = 1 << 26;
    if (N < 0 || N > 4096 || r < 0 || r > 4096) return false;
    if (N == 0) return true;
    if (!P_out) return false;
    const std::size_t NN = static_cast<std::size_t>(N) * static_cast<std::size_t>(N);
    std::memset(P_out, 0, NN * sizeof(__int128));
    if (r == 0) return true;
    if (!hi || !lo) return false;

    const std::size_t nr = static_cast<std::size_t>(N) * static_cast<std::size_t>(r);
    std::vector<int32_t> sm(nr);
    for (std::size_t t = 0; t < nr; ++t) {
        const int32_t h = hi[t];
        const int32_t l = lo[t];
        if (h <= -LIM || h >= LIM || l < 0 || l >= LIM) return false;
        sm[t] = h + l;  // |sm[t]| < 2^27, fits in int32_t
    }

    const __int128 B26 = static_cast<__int128>(1) << 26;
    const __int128 B52 = static_cast<__int128>(1) << 52;
    int64_t thh[BI][BI];
    int64_t tll[BI][BI];
    int64_t tss[BI][BI];

    for (int m0 = 0; m0 < r; m0 += BM) {
        const int m1 = (m0 + BM < r) ? (m0 + BM) : r;
        for (int i0 = 0; i0 < N; i0 += BI) {
            const int i1 = (i0 + BI < N) ? (i0 + BI) : N;
            for (int j0 = i0; j0 < N; j0 += BI) {
                const int j1 = (j0 + BI < N) ? (j0 + BI) : N;
                sym_tile_dot(hi, r, m0, m1, i0, i1, j0, j1, thh);
                sym_tile_dot(lo, r, m0, m1, i0, i1, j0, j1, tll);
                sym_tile_dot(sm.data(), r, m0, m1, i0, i1, j0, j1, tss);
                const bool diag = (i0 == j0);
                for (int i = i0; i < i1; ++i) {
                    const int ii = i - i0;
                    const int js = diag ? i : j0;
                    __int128* out_i = P_out + static_cast<std::size_t>(i) * N;
                    for (int j = js; j < j1; ++j) {
                        const int jj = j - j0;
                        const int64_t shh = thh[ii][jj];
                        const int64_t sll = tll[ii][jj];
                        const int64_t shl = (tss[ii][jj] - shh) - sll;
                        out_i[j] += static_cast<__int128>(shh) * B52 +
                                    static_cast<__int128>(shl) * B26 +
                                    static_cast<__int128>(sll);
                    }
                }
            }
        }
    }
    return true;
}

// Lower-triangular specialization (r == N): verifies at runtime that
// hi[i, m] == 0 and lo[i, m] == 0 for every m > i, and skips zero blocks m >= i1
// (since for i < i1 and m >= i1, U[i, m] == 0). Same exact overflow bounds as above.
extern "C" bool gram_2limb_exact_lower_tri(
    int N,
    const int32_t* __restrict__ hi,   // (N, N) row-major, |hi| < 2^26, 0 for m > i
    const int32_t* __restrict__ lo,   // (N, N) row-major, 0 <= lo < 2^26, 0 for m > i
    __int128* __restrict__ P_out      // (N, N) row-major, fills exact upper triangle i <= j
) {
    constexpr int32_t LIM = 1 << 26;
    if (N < 0 || N > 4096) return false;
    const std::size_t NN = static_cast<std::size_t>(N) * static_cast<std::size_t>(N);
    if (N == 0) return true;
    if (!P_out || !hi || !lo) return false;
    std::memset(P_out, 0, NN * sizeof(__int128));

    std::vector<int32_t> sm(NN, 0);
    for (int i = 0; i < N; ++i) {
        const std::size_t row = static_cast<std::size_t>(i) * static_cast<std::size_t>(N);
        for (int m = 0; m <= i; ++m) {
            const int32_t h = hi[row + m];
            const int32_t l = lo[row + m];
            if (h <= -LIM || h >= LIM || l < 0 || l >= LIM) return false;
            sm[row + m] = h + l;
        }
        for (int m = i + 1; m < N; ++m) {
            if (hi[row + m] != 0 || lo[row + m] != 0) return false;
        }
    }

    const __int128 B26 = static_cast<__int128>(1) << 26;
    const __int128 B52 = static_cast<__int128>(1) << 52;
    int64_t thh[BI][BI];
    int64_t tll[BI][BI];
    int64_t tss[BI][BI];

    for (int m0 = 0; m0 < N; m0 += BM) {
        const int m1 = (m0 + BM < N) ? (m0 + BM) : N;
        for (int i0 = m0; i0 < N; i0 += BI) {
            const int i1 = (i0 + BI < N) ? (i0 + BI) : N;
            const int me = (i1 < m1) ? i1 : m1;
            for (int j0 = i0; j0 < N; j0 += BI) {
                const int j1 = (j0 + BI < N) ? (j0 + BI) : N;
                sym_tile_dot(hi, N, m0, me, i0, i1, j0, j1, thh);
                sym_tile_dot(lo, N, m0, me, i0, i1, j0, j1, tll);
                sym_tile_dot(sm.data(), N, m0, me, i0, i1, j0, j1, tss);
                const bool diag = (i0 == j0);
                for (int i = i0; i < i1; ++i) {
                    const int ii = i - i0;
                    const int js = diag ? i : j0;
                    __int128* out_i = P_out + static_cast<std::size_t>(i) * static_cast<std::size_t>(N);
                    for (int j = js; j < j1; ++j) {
                        const int jj = j - j0;
                        const int64_t shh = thh[ii][jj];
                        const int64_t sll = tll[ii][jj];
                        const int64_t shl = (tss[ii][jj] - shh) - sll;
                        out_i[j] += static_cast<__int128>(shh) * B52 +
                                    static_cast<__int128>(shl) * B26 +
                                    static_cast<__int128>(sll);
                    }
                }
            }
        }
    }
    return true;
}
