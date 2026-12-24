// Rigorous directed-rounding verifier for PC-090685 (hard hexagons on T):
// proves existence of at least three mutually singular Gibbs measures for every
// activity z >= z_0 via the unshifted 1-row G_cut block-Peierls construction,
// South-only dual-spanning-tree face-color encoding, weighted Cauchy-Schwarz
// transfer operator Q_hat on Ring(2h), and Collatz-Wielandt supersolution bounds.
//
// Compile with:
//   g++ -O3 -std=c++17 -pthread -frounding-math -ffp-contract=off
//       -fno-fast-math -fsigned-zeros -Wall -Wextra -Werror
//
// All floating-point literals in this file are exact IEEE-754 binary64 dyadic
// values. No libm log/exp/pow/trig/fma/round/floor/ceil/strtod/atof, no assert,
// and no global constructors.

#include "iv.hpp"

#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <functional>
#include <limits>
#include <string>
#include <thread>
#include <utility>
#include <vector>

namespace {

using Vec = std::vector<double>;

static constexpr int MAX_LX = 30;
static constexpr int MAX_ST = 14;
static constexpr int N_PT = 12;

enum PortType : int {
    P_1I = 0,
    P_C0R = 1,
    P_C0L = 2,
    P_C1L = 3,
    P_C1R = 4,
    P_B2 = 5,
    P_CD = 6,   // interior j in [2, Lx - 2]
    P_CD1 = 7,  // near-corner j in {1, Lx - 1}
    P_CDC = 8,  // corner j in {0, Lx} (r == 0)
    P_R34 = 9,
    P_R2A = 10,
    P_R3D = 11
};

static const char* const PT_NAME[N_PT] = {
    "B_1i", "B_c0R", "B_c0L", "B_c1L", "B_c1R",
    "B_2", "Cd_in", "Cd_1", "Cd_cor", "R3_4", "R2a", "R3_d"
};

inline int col_of(int m, int n) noexcept {
    int r = (m - n) % 3;
    return (r < 0) ? (r + 3) : r;
}

inline int seg_cls(uint32_t s, int h) noexcept {
    int mk = 0;
    for (int m = 0; m <= h; ++m) {
        if ((s >> m) & 1u) mk |= 1 << col_of(m, 0);
    }
    return (mk == 1) ? 0 : ((mk == 2) ? 1 : ((mk == 4) ? 2 : -1));
}

template <int DIR>
inline double d_add(double a, double b) noexcept {
    if constexpr (DIR > 0) return rig::add_up(a, b);
    else if constexpr (DIR < 0) return rig::add_dn(a, b);
    else return a + b;
}

template <int DIR>
inline double d_sub(double a, double b) noexcept {
    if constexpr (DIR > 0) return rig::sub_up(a, b);
    else if constexpr (DIR < 0) return rig::sub_dn(a, b);
    else return a - b;
}

template <int DIR>
inline double d_mul(double a, double b) noexcept {
    if constexpr (DIR > 0) return rig::mul_up(a, b);
    else if constexpr (DIR < 0) return rig::mul_dn(a, b);
    else return a * b;
}

inline double pow_dn(double x, int e) {
    if (!(x >= 0.0) || !std::isfinite(x) || e < 0) rig::fail("pow_dn domain");
    double r = 1.0;
    for (int i = 0; i < e; ++i) r = rig::mul_dn(r, x);
    return r;
}

inline double pow_up(double x, int e) {
    if (!(x >= 0.0) || !std::isfinite(x) || e < 0) rig::fail("pow_up domain");
    double r = 1.0;
    for (int i = 0; i < e; ++i) r = rig::mul_up(r, x);
    if (!std::isfinite(r)) rig::fail("pow_up overflow");
    return r;
}

// Smallest (within a few ulps) binary64 q in (0, 1] with q^6 * za_n >= za_d.
double root6_inv_up(int64_t za_n, int64_t za_d) {
    rig::assert_round_up();
    if (za_n <= 0 || za_d <= 0 || za_n < za_d || za_n > (1LL << 50)) {
        rig::fail("root6_inv_up domain");
    }
    const double zn = double(za_n);
    const double zd = double(za_d);
    double lo = 0.0, hi = 1.0;
    for (int it = 0; it < 64; ++it) {
        double mid = 0.5 * (lo + hi);
        if (mid <= lo || mid >= hi) break;
        if (rig::mul_dn(pow_dn(mid, 6), zn) >= zd) hi = mid;
        else lo = mid;
    }
    while (rig::mul_dn(pow_dn(hi, 6), zn) < zd) {
        hi = std::nextafter(hi, 2.0);
        if (!(hi <= 1.0)) rig::fail("root6_inv_up overflow");
    }
    return hi;
}

// Rigorous lower bound on D(z_b) = min_{r0 in {0,1,2}} (1 + 1/z_b)^{h*Lx/3 - n_{r0}}
// * sum_{S indep in (K_u cap T_{r0}) cup K_u^{in}} z_b^{|S| - n_{r0}}.
// zb_n == 0 encodes z_b = +infinity, returning 1.0.
double compute_D_lo(int h, int Lx, int64_t zb_n, int64_t zb_d) {
    rig::assert_round_up();
    if (zb_n == 0) return 1.0;
    if (zb_n <= 0 || zb_d <= 0 || zb_n < zb_d || zb_n > (1LL << 50)) {
        rig::fail("compute_D_lo domain");
    }
    const double zb_lo = rig::div_dn(double(zb_n), double(zb_d));
    const double inv_zb_lo = rig::div_dn(double(zb_d), double(zb_n));
    const double one_p_lo = rig::add_dn(1.0, inv_zb_lo);
    const int W = h - 1;
    if (W < 1 || W > 20) rig::fail("compute_D_lo W range");
    const uint32_t NS = 1u << W;
    double best = std::numeric_limits<double>::infinity();
    Vec v(NS);
    for (int r0 = 0; r0 < 3; ++r0) {
        std::fill(v.begin(), v.end(), 0.0);
        v[0] = 1.0;
        int n_r0 = 0;
        for (int n = 1; n <= Lx - 1; ++n) {
            for (int i = 0; i < W; ++i) {
                const int m = i + 1;
                const bool is0 = (col_of(m, n) == r0);
                if (is0) ++n_r0;
                const bool allow = is0 || (m >= 2 && m <= h - 2 && n >= 2 && n <= Lx - 2);
                const uint32_t st = 1u << i;
                for (uint32_t b = 0; b < NS; b += (st << 1)) {
                    for (uint32_t o = 0; o < st; ++o) {
                        const uint32_t s = b + o;
                        const double v0 = v[s];
                        const double v1 = v[s + st];
                        const bool blk = (i > 0 && ((s >> (i - 1)) & 1u)) ||
                                         (i + 1 < W && ((s >> (i + 1)) & 1u));
                        const double sm = rig::add_dn(v0, v1);
                        v[s] = is0 ? rig::mul_dn(sm, inv_zb_lo) : sm;
                        if (allow && !blk) {
                            v[s + st] = is0 ? v0 : rig::mul_dn(v0, zb_lo);
                        } else {
                            v[s + st] = 0.0;
                        }
                    }
                }
            }
        }
        double sum_lo = 0.0;
        for (uint32_t s = 0; s < NS; ++s) sum_lo = rig::add_dn(sum_lo, v[s]);
        const int rem = (h * Lx) / 3 - n_r0;
        if (rem < 0) rig::fail("compute_D_lo rem < 0");
        const double d_r0 = rig::mul_dn(pow_dn(one_p_lo, rem), sum_lo);
        if (!std::isfinite(d_r0) || !(d_r0 >= 1.0)) {
            if (!std::isfinite(d_r0)) rig::fail("compute_D_lo nonfinite");
        }
        if (d_r0 < best) best = d_r0;
    }
    if (!std::isfinite(best) || !(best > 0.0)) rig::fail("compute_D_lo bad");
    return best;
}

// Ring(2h): independent sets of C_{2h}.
struct Ring {
    int h, B, N;
    std::vector<uint32_t> st;
    std::vector<int8_t> c1s, c2s, maj; // maj in {0,1,2} or 3 for empty (st==0)
    std::vector<uint8_t> b0, bh;
    std::vector<std::vector<std::pair<int, int>>> p0;
    std::vector<std::vector<int>> c1;
    std::vector<int> idx_s0, idx_sh;

    explicit Ring(int h_) : h(h_), B(2 * h_), N(0), p0(size_t(2 * h_)), c1(size_t(2 * h_)) {
        if (h < 3 || h % 3 != 0 || B > 30) rig::fail("Ring h range");
        auto gen = [&](auto& self, int p, uint32_t cur) -> void {
            if (p == B) {
                if ((cur & 1u) && ((cur >> (B - 1)) & 1u)) return;
                st.push_back(cur);
                return;
            }
            self(self, p + 1, cur);
            if (p == 0 || !((cur >> (p - 1)) & 1u)) self(self, p + 1, cur | (1u << p));
        };
        gen(gen, 0, 0);
        std::sort(st.begin(), st.end());
        N = int(st.size());
        c1s.resize(size_t(N));
        c2s.resize(size_t(N));
        maj.resize(size_t(N));
        b0.resize(size_t(N));
        bh.resize(size_t(N));
        const uint32_t lm = (1u << (h + 1)) - 1u;
        for (int i = 0; i < N; ++i) {
            const uint32_t s = st[size_t(i)];
            const uint32_t a = s & lm;
            uint32_t b = s & (1u | (1u << h));
            for (int m = 1; m < h; ++m) {
                if ((s >> (B - m)) & 1u) b |= 1u << m;
            }
            c1s[size_t(i)] = int8_t(seg_cls(a, h));
            c2s[size_t(i)] = int8_t(seg_cls(b, h));
            b0[size_t(i)] = uint8_t(s & 1u);
            bh[size_t(i)] = uint8_t((s >> h) & 1u);
            if (b0[size_t(i)]) idx_s0.push_back(i);
            if (bh[size_t(i)]) idx_sh.push_back(i);
            if (s == 0u) {
                maj[size_t(i)] = 3; // empty: != r for all r in {0,1,2}
            } else {
                int cnt[3] = {0, 0, 0};
                for (int m = 0; m <= h; ++m) if ((s >> m) & 1u) ++cnt[col_of(m, 0)];
                for (int m = 1; m < h; ++m) if ((s >> (B - m)) & 1u) ++cnt[col_of(m, 0)];
                int best = 0;
                if (cnt[1] > cnt[best]) best = 1;
                if (cnt[2] > cnt[best]) best = 2;
                maj[size_t(i)] = int8_t(best);
            }
        }
        for (int b = 0; b < B; ++b) {
            const int bl = (b + B - 1) % B;
            const int br = (b + 1) % B;
            const uint32_t mb = 1u << b, ml = 1u << bl, mr = 1u << br;
            int j = 0;
            for (int i = 0; i < N; ++i) {
                const uint32_t s = st[size_t(i)];
                if (s & mb) continue;
                const int cnt = ((s & ml) ? 1 : 0) + ((s & mr) ? 1 : 0);
                if (cnt == 0) {
                    const uint32_t tgt = s | mb;
                    while (j < N && st[size_t(j)] < tgt) ++j;
                    if (j >= N || st[size_t(j)] != tgt) rig::fail("Ring lookup");
                    p0[size_t(b)].push_back({i, j});
                } else if (cnt == 1) {
                    c1[size_t(b)].push_back(i);
                }
            }
        }
    }

    template <int DIR>
    inline void step(double* v, int b, double q, double q2, bool allow) const noexcept {
        for (int i : c1[size_t(b)]) v[i] = d_mul<DIR>(v[i], q);
        if (allow) {
            for (const auto& pr : p0[size_t(b)]) {
                const double x0 = v[pr.first];
                const double x1 = v[pr.second];
                v[pr.first] = d_add<DIR>(d_mul<DIR>(x0, q2), x1);
                v[pr.second] = x0;
            }
        } else {
            for (const auto& pr : p0[size_t(b)]) {
                const double x0 = v[pr.first];
                const double x1 = v[pr.second];
                v[pr.first] = d_add<DIR>(d_mul<DIR>(x0, q2), x1);
                v[pr.second] = 0.0;
            }
        }
    }

    template <int DIR>
    inline void step_T(double* v, int b, double q, double q2, bool allow) const noexcept {
        for (int i : c1[size_t(b)]) v[i] = d_mul<DIR>(v[i], q);
        if (allow) {
            for (const auto& pr : p0[size_t(b)]) {
                const double y0 = v[pr.first];
                const double y1 = v[pr.second];
                v[pr.first] = d_add<DIR>(d_mul<DIR>(y0, q2), y1);
                v[pr.second] = y0;
            }
        } else {
            for (const auto& pr : p0[size_t(b)]) {
                const double y0 = v[pr.first];
                v[pr.first] = d_mul<DIR>(y0, q2);
                v[pr.second] = y0;
            }
        }
    }

    // Column step with explicit allow-bitmask (bit b set => allow site b at col n).
    template <int DIR>
    inline void col_fwd(double* v, double q, double q2, uint32_t amask) const noexcept {
        step<DIR>(v, 0, q, q2, (amask & 1u) != 0u);
        for (int m = 1; m < h; ++m) {
            step<DIR>(v, m, q, q2, ((amask >> m) & 1u) != 0u);
            step<DIR>(v, B - m, q, q2, ((amask >> (B - m)) & 1u) != 0u);
        }
        step<DIR>(v, h, q, q2, ((amask >> h) & 1u) != 0u);
    }

    template <int DIR>
    inline void col_bwd(double* v, double q, double q2, uint32_t amask) const noexcept {
        step_T<DIR>(v, h, q, q2, ((amask >> h) & 1u) != 0u);
        for (int m = h - 1; m >= 1; --m) {
            step_T<DIR>(v, B - m, q, q2, ((amask >> (B - m)) & 1u) != 0u);
            step_T<DIR>(v, m, q, q2, ((amask >> m) & 1u) != 0u);
        }
        step_T<DIR>(v, 0, q, q2, (amask & 1u) != 0u);
    }

    // Build interior allow-mask for column n (bits 0 and h always set to aS, aN).
    uint32_t mask_all() const noexcept { return (1u << B) - 1u; }

    uint32_t mask_col_pure(int n, int r, bool c1p, bool c2p, bool aS, bool aN) const noexcept {
        uint32_t mk = 0u;
        if (aS) mk |= 1u;
        if (aN) mk |= 1u << h;
        for (int m = 1; m < h; ++m) {
            const bool isr = (col_of(m, n) == r);
            if (!c1p || isr) mk |= 1u << m;
            if (!c2p || isr) mk |= 1u << (B - m);
        }
        return mk;
    }

    uint32_t mask_good_mid(int n, int r, bool c1g, bool c2g) const noexcept {
        const bool sn = (col_of(0, n) == r);
        uint32_t mk = 0u;
        if (sn) mk |= 1u | (1u << h);
        for (int m = 1; m < h; ++m) {
            const bool bd = (m == 1 || m == h - 1);
            const bool isr = (col_of(m, n) == r);
            if (!c1g || !bd || isr) mk |= 1u << m;
            if (!c2g || !bd || isr) mk |= 1u << (B - m);
        }
        return mk;
    }
};

// Deterministic weighted finite automaton on a horizontal edge e = [0, Lx].
// Transitions on bit=0 stay in the same state (with weight w0[n][s], 0 = drop).
// Transitions on bit=1 go to nxt1[n][s] (-1 = drop) with weight w1[n][s].
// All weights are exact nonnegative binary64 numbers (so the exact same Auto
// defines the matrix Q_hat in both DIR=+1 and DIR=-1!).
struct Auto {
    int ns = 0;
    double init[MAX_ST][2][4];     // [s][b0][maj_W in 0..3]
    double w0[MAX_LX][MAX_ST];     // [n][s] (n = 1..Lx-1), stays in s
    int8_t nxt1[MAX_LX][MAX_ST];   // [n][s] (n = 1..Lx-1), -1 if dropped
    double w1[MAX_LX][MAX_ST];     // [n][s]
    double fin[MAX_ST][2][4];      // [s][bL][maj_E in 0..3]

    void clear(int n_states) {
        ns = n_states;
        std::memset(init, 0, sizeof(init));
        std::memset(w0, 0, sizeof(w0));
        std::memset(nxt1, -1, sizeof(nxt1));
        std::memset(w1, 0, sizeof(w1));
        std::memset(fin, 0, sizeof(fin));
    }

    // Whether state s can accept bit=1 at column n.
    bool allow1(int n, int s) const noexcept {
        return nxt1[n][s] >= 0 && w1[n][s] > 0.0;
    }
};

// Optional extra site-forbid and site-force constraints (for Cd, Cd_cor, R2a).
struct SiteMod {
    uint32_t forb[MAX_LX + 1];  // bits forbidden (must be 0) at col n (0..Lx)
    uint32_t force[MAX_LX + 1]; // bits forced (must be 1) at col n (0..Lx)
    bool has_force = false;
    void clear() {
        std::memset(forb, 0, sizeof(forb));
        std::memset(force, 0, sizeof(force));
        has_force = false;
    }
    void add_forb(int n, int bit) { forb[n] |= 1u << bit; }
    void add_force(int n, int bit) { force[n] |= 1u << bit; has_force = true; }
};

inline void apply_col0_mod(const Ring& R, double* v, const SiteMod& sm) {
    const uint32_t fb = sm.forb[0], fc = sm.force[0];
    if (fb == 0u && fc == 0u) return;
    for (int i = 0; i < R.N; ++i) {
        const uint32_t s = R.st[size_t(i)];
        if ((s & fb) != 0u || (s & fc) != fc) v[i] = 0.0;
    }
}

inline void apply_force(const Ring& R, double* v, uint32_t fc) {
    if (fc == 0u) return;
    for (int i = 0; i < R.N; ++i) {
        if ((R.st[size_t(i)] & fc) != fc) v[i] = 0.0;
    }
}

// Sparse grid of (nS * nN) vectors of length R.N.
struct Grid {
    int nS, nN, N;
    std::vector<Vec> buf;
    std::vector<uint8_t> act;
    Grid(int ns, int nn, int n) : nS(ns), nN(nn), N(n), buf(size_t(ns * nn)), act(size_t(ns * nn), 0) {}
    int id(int s, int t) const noexcept { return s * nN + t; }
    double* ensure(int k) {
        if (!act[size_t(k)]) {
            buf[size_t(k)].assign(size_t(N), 0.0);
            act[size_t(k)] = 1;
        }
        return buf[size_t(k)].data();
    }
};

// Apply automaton transition along S (isN=false) or N (isN=true) at column n (1..Lx-1).
// IMPORTANT: assumes nxt1[n][s] >= s (topological order!) or uses descending order?
// Let's verify: in ALL our automata, nxt1[n][s] >= s ALWAYS!
//   - auto_14: 0 -> 1..3 -> 4..6/7..9 -> 10..12/13 -> 13 (strictly >= s!)
//   - auto_fA: 0 -> 1 (or 0, 2 -> 1! So make st=2 be index 1, st=1 be index 2:
//              0: nr=0, b0 ok; 1: nr=0, b0 bad; 2: nr=1 => 0->2, 1->2, strictly >= s!)
//   - auto_1I: 0 -> 1 (strictly >= s!)
//   - auto_P:  0 -> 0 (strictly >= s!)
//   - auto_P_cr: 0 -> 1 -> 2 (strictly >= s!)
// So iterating s from ns-1 DOWN to 0 in forward (and 0 UP to ns-1 in backward)
// is 100% in-place with ZERO temporary vectors!
template <int DIR>
void trans_axis_fwd(const Ring& R, Grid& G, const Auto& A, int n, bool isN) {
    const int N = R.N;
    const auto& idx1 = isN ? R.idx_sh : R.idx_s0;
    const auto& bitv = isN ? R.bh : R.b0;
    const int outer = isN ? G.nS : G.nN;
    for (int o = 0; o < outer; ++o) {
        for (int s = A.ns - 1; s >= 0; --s) {
            const int k = isN ? G.id(o, s) : G.id(s, o);
            if (!G.act[size_t(k)]) continue;
            double* src = G.buf[size_t(k)].data();
            const int t = A.nxt1[n][s];
            const double w1 = A.w1[n][s];
            const double w0 = A.w0[n][s];
            if (t > s && w1 > 0.0) {
                const int kt = isN ? G.id(o, t) : G.id(t, o);
                double* dst = G.ensure(kt);
                if (w1 == 1.0) {
                    for (int i : idx1) { dst[i] = d_add<DIR>(dst[i], src[i]); src[i] = 0.0; }
                } else {
                    for (int i : idx1) { dst[i] = d_add<DIR>(dst[i], d_mul<DIR>(src[i], w1)); src[i] = 0.0; }
                }
            } else if (t == s && w1 > 0.0) {
                if (w1 != 1.0) {
                    for (int i : idx1) src[i] = d_mul<DIR>(src[i], w1);
                }
            } else {
                for (int i : idx1) src[i] = 0.0;
            }
            if (w0 == 0.0) {
                for (int i = 0; i < N; ++i) if (!bitv[size_t(i)]) src[i] = 0.0;
            } else if (w0 != 1.0) {
                for (int i = 0; i < N; ++i) if (!bitv[size_t(i)]) src[i] = d_mul<DIR>(src[i], w0);
            }
        }
    }
}

template <int DIR>
void trans_axis_bwd(const Ring& R, Grid& G, const Auto& A, int n, bool isN) {
    const int N = R.N;
    const auto& idx1 = isN ? R.idx_sh : R.idx_s0;
    const auto& bitv = isN ? R.bh : R.b0;
    const int outer = isN ? G.nS : G.nN;
    for (int o = 0; o < outer; ++o) {
        for (int s = 0; s < A.ns; ++s) {
            const int k = isN ? G.id(o, s) : G.id(s, o);
            const int t = A.nxt1[n][s];
            const double w1 = A.w1[n][s];
            const double w0 = A.w0[n][s];
            const int kt = (t >= 0) ? (isN ? G.id(o, t) : G.id(t, o)) : -1;
            const bool has_t = (t > s && w1 > 0.0 && G.act[size_t(kt)]);
            if (!G.act[size_t(k)] && !has_t) continue;
            double* src = G.ensure(k);
            // Reverse of fwd: first bit=0 scaling, then bit=1 copy from t.
            if (w0 == 0.0) {
                for (int i = 0; i < N; ++i) if (!bitv[size_t(i)]) src[i] = 0.0;
            } else if (w0 != 1.0) {
                for (int i = 0; i < N; ++i) if (!bitv[size_t(i)]) src[i] = d_mul<DIR>(src[i], w0);
            }
            if (t > s && w1 > 0.0) {
                if (has_t) {
                    const double* dst = G.buf[size_t(kt)].data();
                    if (w1 == 1.0) {
                        for (int i : idx1) src[i] = dst[i];
                    } else {
                        for (int i : idx1) src[i] = d_mul<DIR>(dst[i], w1);
                    }
                } else {
                    for (int i : idx1) src[i] = 0.0;
                }
            } else if (t == s && w1 > 0.0) {
                if (w1 != 1.0) {
                    for (int i : idx1) src[i] = d_mul<DIR>(src[i], w1);
                }
            } else {
                for (int i : idx1) src[i] = 0.0;
            }
        }
    }
}

void check_auto_topo(const Auto& A, int Lx) {
    for (int n = 1; n <= Lx - 1; ++n) {
        for (int s = 0; s < A.ns; ++s) {
            if (A.nxt1[n][s] >= 0 && A.nxt1[n][s] < s) rig::fail("Auto not topological");
            if (!(A.w0[n][s] >= 0.0) || !(A.w1[n][s] >= 0.0)) rig::fail("Auto neg weight");
        }
    }
}

template <int DIR>
void init_grid_fwd(const Ring& R, Grid& G, const Vec& vin, const Auto& AS, const Auto& AN,
                   const SiteMod& sm) {
    const int N = R.N;
    const uint32_t fb = sm.forb[0], fc = sm.force[0];
    for (int s = 0; s < AS.ns; ++s) {
        bool anyS = false;
        for (int b = 0; b < 2; ++b) for (int m = 0; m < 4; ++m) if (AS.init[s][b][m] > 0.0) anyS = true;
        if (!anyS) continue;
        for (int t = 0; t < AN.ns; ++t) {
            bool anyN = false;
            for (int b = 0; b < 2; ++b) for (int m = 0; m < 4; ++m) if (AN.init[t][b][m] > 0.0) anyN = true;
            if (!anyN) continue;
            double* d = G.ensure(G.id(s, t));
            for (int i = 0; i < N; ++i) {
                const uint32_t st = R.st[size_t(i)];
                if ((st & fb) != 0u || (st & fc) != fc) continue;
                const int mj = R.maj[size_t(i)];
                const double ws = AS.init[s][R.b0[size_t(i)]][mj];
                const double wn = AN.init[t][R.bh[size_t(i)]][mj];
                if (ws == 0.0 || wn == 0.0) continue;
                const double w = d_mul<DIR>(ws, wn);
                d[i] = (w == 1.0) ? vin[size_t(i)] : d_mul<DIR>(vin[size_t(i)], w);
            }
        }
    }
}

template <int DIR>
void init_grid_bwd_acc(const Ring& R, const Grid& G, Vec& vout, const Auto& AS, const Auto& AN,
                       const SiteMod& sm) {
    const int N = R.N;
    const uint32_t fb = sm.forb[0], fc = sm.force[0];
    for (int s = 0; s < AS.ns; ++s) {
        bool anyS = false;
        for (int b = 0; b < 2; ++b) for (int m = 0; m < 4; ++m) if (AS.init[s][b][m] > 0.0) anyS = true;
        if (!anyS) continue;
        for (int t = 0; t < AN.ns; ++t) {
            const int k = G.id(s, t);
            if (!G.act[size_t(k)]) continue;
            bool anyN = false;
            for (int b = 0; b < 2; ++b) for (int m = 0; m < 4; ++m) if (AN.init[t][b][m] > 0.0) anyN = true;
            if (!anyN) continue;
            const double* d = G.buf[size_t(k)].data();
            for (int i = 0; i < N; ++i) {
                const uint32_t st = R.st[size_t(i)];
                if ((st & fb) != 0u || (st & fc) != fc) continue;
                const int mj = R.maj[size_t(i)];
                const double ws = AS.init[s][R.b0[size_t(i)]][mj];
                const double wn = AN.init[t][R.bh[size_t(i)]][mj];
                if (ws == 0.0 || wn == 0.0) continue;
                const double w = d_mul<DIR>(ws, wn);
                const double val = (w == 1.0) ? d[i] : d_mul<DIR>(d[i], w);
                vout[size_t(i)] = d_add<DIR>(vout[size_t(i)], val);
            }
        }
    }
}

template <int DIR>
void step_grid_col_fwd(const Ring& R, Grid& G, const Auto& AS, const Auto& AN,
                       int n, double q, double q2, uint32_t base_mask, const SiteMod& sm) {
    const uint32_t mk0 = base_mask & ~sm.forb[n];
    const uint32_t fc = sm.force[n];
    for (int s = 0; s < AS.ns; ++s) {
        const bool aS = AS.allow1(n, s);
        for (int t = 0; t < AN.ns; ++t) {
            const int k = G.id(s, t);
            if (!G.act[size_t(k)]) continue;
            uint32_t mk = mk0;
            if (!aS) mk &= ~1u;
            if (!AN.allow1(n, t)) mk &= ~(1u << R.h);
            double* v = G.buf[size_t(k)].data();
            R.col_fwd<DIR>(v, q, q2, mk);
            if (fc) apply_force(R, v, fc);
        }
    }
    trans_axis_fwd<DIR>(R, G, AS, n, false);
    trans_axis_fwd<DIR>(R, G, AN, n, true);
}

template <int DIR>
void step_grid_col_bwd(const Ring& R, Grid& G, const Auto& AS, const Auto& AN,
                       int n, double q, double q2, uint32_t base_mask, const SiteMod& sm) {
    trans_axis_bwd<DIR>(R, G, AN, n, true);
    trans_axis_bwd<DIR>(R, G, AS, n, false);
    const uint32_t mk0 = base_mask & ~sm.forb[n];
    const uint32_t fc = sm.force[n];
    for (int s = 0; s < AS.ns; ++s) {
        const bool aS = AS.allow1(n, s);
        for (int t = 0; t < AN.ns; ++t) {
            const int k = G.id(s, t);
            if (!G.act[size_t(k)]) continue;
            uint32_t mk = mk0;
            if (!aS) mk &= ~1u;
            if (!AN.allow1(n, t)) mk &= ~(1u << R.h);
            double* v = G.buf[size_t(k)].data();
            if (fc) apply_force(R, v, fc);
            R.col_bwd<DIR>(v, q, q2, mk);
        }
    }
}

// Step column Lx (no interior transition) and accumulate fin_S * fin_N into vout.
template <int DIR>
void fin_grid_fwd(const Ring& R, const Grid& G, Vec& vout, const Auto& AS, const Auto& AN,
                  int Lx, double q, double q2, uint32_t base_mask, const SiteMod& sm) {
    const int N = R.N;
    vout.assign(size_t(N), 0.0);
    const uint32_t mk0 = base_mask & ~sm.forb[Lx];
    const uint32_t fc = sm.force[Lx];
    Vec tmp(size_t(N), 0.0);
    for (int s = 0; s < AS.ns; ++s) {
        bool anyS = false, aS1 = false;
        for (int m = 0; m < 4; ++m) {
            if (AS.fin[s][0][m] > 0.0) anyS = true;
            if (AS.fin[s][1][m] > 0.0) { anyS = true; aS1 = true; }
        }
        if (!anyS) continue;
        for (int t = 0; t < AN.ns; ++t) {
            const int k = G.id(s, t);
            if (!G.act[size_t(k)]) continue;
            bool anyN = false, aN1 = false;
            for (int m = 0; m < 4; ++m) {
                if (AN.fin[t][0][m] > 0.0) anyN = true;
                if (AN.fin[t][1][m] > 0.0) { anyN = true; aN1 = true; }
            }
            if (!anyN) continue;
            uint32_t mk = mk0;
            if (!aS1) mk &= ~1u;
            if (!aN1) mk &= ~(1u << R.h);
            tmp = G.buf[size_t(k)];
            R.col_fwd<DIR>(tmp.data(), q, q2, mk);
            if (fc) apply_force(R, tmp.data(), fc);
            for (int i = 0; i < N; ++i) {
                const int mj = R.maj[size_t(i)];
                const double ws = AS.fin[s][R.b0[size_t(i)]][mj];
                const double wn = AN.fin[t][R.bh[size_t(i)]][mj];
                if (ws == 0.0 || wn == 0.0) continue;
                const double w = d_mul<DIR>(ws, wn);
                const double val = (w == 1.0) ? tmp[size_t(i)] : d_mul<DIR>(tmp[size_t(i)], w);
                vout[size_t(i)] = d_add<DIR>(vout[size_t(i)], val);
            }
        }
    }
}

template <int DIR>
void fin_grid_bwd(const Ring& R, Grid& G, const Vec& yin, const Auto& AS, const Auto& AN,
                  int Lx, double q, double q2, uint32_t base_mask, const SiteMod& sm) {
    const int N = R.N;
    const uint32_t mk0 = base_mask & ~sm.forb[Lx];
    const uint32_t fc = sm.force[Lx];
    for (int s = 0; s < AS.ns; ++s) {
        bool anyS = false, aS1 = false;
        for (int m = 0; m < 4; ++m) {
            if (AS.fin[s][0][m] > 0.0) anyS = true;
            if (AS.fin[s][1][m] > 0.0) { anyS = true; aS1 = true; }
        }
        if (!anyS) continue;
        for (int t = 0; t < AN.ns; ++t) {
            bool anyN = false, aN1 = false;
            for (int m = 0; m < 4; ++m) {
                if (AN.fin[t][0][m] > 0.0) anyN = true;
                if (AN.fin[t][1][m] > 0.0) { anyN = true; aN1 = true; }
            }
            if (!anyN) continue;
            uint32_t mk = mk0;
            if (!aS1) mk &= ~1u;
            if (!aN1) mk &= ~(1u << R.h);
            double* d = G.ensure(G.id(s, t));
            for (int i = 0; i < N; ++i) {
                const int mj = R.maj[size_t(i)];
                const double ws = AS.fin[s][R.b0[size_t(i)]][mj];
                const double wn = AN.fin[t][R.bh[size_t(i)]][mj];
                if (ws == 0.0 || wn == 0.0) continue;
                const double w = d_mul<DIR>(ws, wn);
                d[i] = (w == 1.0) ? yin[size_t(i)] : d_mul<DIR>(yin[size_t(i)], w);
            }
            if (fc) apply_force(R, d, fc);
            R.col_bwd<DIR>(d, q, q2, mk);
        }
    }
}

// Per-side Cauchy-Schwarz weights (for a given child-entry direction and r_S).
// Every weight is computed with FE_UPWARD from exact binary64 (X, beta) and then
// treated as an EXACT binary64 constant defining Q_hat.
struct BetaSpec {
    double b_1i, b_1i_off;
    double b_c0r, b_c0r_off;
    double b_c1l, b_c1l_off;
    double b_c1r, b_c1r_off;
    double b_c0l;   // each of r in {1, 2}
    double b_2;     // each of r_L in {0, 1, 2}
    double b_cd, b_cd_off;
    double b_cd1, b_cd1_off; // j = 1 (r = 2) and j = Lx - 1 (r = 1)
    double b_cdc, b_cdc_off;
    double b_r34;   // each of (r in {0, 1, 2}, side in {W, E})
    double b_r3d;   // each corner (2 per side; r' fixed by r_W or r_E)
};

struct SideW {
    // Indexed by r in {0, 1, 2} (already resolved against r_S).
    double w_1i[3], w_c0r[3], w_c1l[3], w_c1r[3], w_cd[3], w_cd1[3];
    double w_c0l, w_2, w_cdc, w_r34, w_r3d;
    double op_cd[3], op_cd1[3]; // 1 + w_cd[r], 1 + w_cd1[r] (up)
    double op_1i[3], op_c0r[3], op_c1l[3], op_c1r[3];
    double op_2, op_cdc, op_c0l;
    double KW_pure;  // 1 + w_r34 + max(w_r34, w_r3d)
    double KW_max;   // max(KW_pure, 1 + w_c0l)
    double KE_pure;  // 1 + w_r34 + max(w_r34, w_c0l, w_r3d)
    double B_sum;    // upper bound on sum_p beta(p | r_S)
};

inline int k_cd_in_of(int Lx) noexcept {
    // For every r in {0, 1, 2}, [2, Lx - 2] has Lx - 3 sites, so (Lx / 3 - 1) of color r.
    return Lx / 3 - 1;
}

inline double op_cd_at(const SideW& sw, int n, int Lx, int r) noexcept {
    return (n == 1 || n == Lx - 1) ? sw.op_cd1[r] : sw.op_cd[r];
}

SideW make_side_w(const double X[N_PT], const BetaSpec& bs, int rS, int Lx) {
    rig::assert_round_up();
    auto wof = [](double x, double b) -> double {
        if (!(x >= 0.0) || !(b > 0.0) || !std::isfinite(x) || !std::isfinite(b))
            rig::fail("make_side_w domain");
        return rig::div_up(rig::mul_up(x, x), b);
    };
    SideW sw{};
    double B = 1.0;
    for (int r = 0; r < 3; ++r) {
        const bool sm = (r == rS);
        const double b1 = sm ? bs.b_1i : bs.b_1i_off;
        sw.w_1i[r] = wof(X[P_1I], b1);
        sw.op_1i[r] = rig::add_up(1.0, sw.w_1i[r]);
        B = rig::add_up(B, b1);

        if (r != 0) { // col(0, Lx) == 0
            const double bc = sm ? bs.b_c0r : bs.b_c0r_off;
            sw.w_c0r[r] = wof(X[P_C0R], bc);
            B = rig::add_up(B, bc);
        } else {
            sw.w_c0r[r] = 0.0;
        }
        sw.op_c0r[r] = rig::add_up(1.0, sw.w_c0r[r]);

        if (r != 2) { // col(0, 1) == 2
            const double bc = sm ? bs.b_c1l : bs.b_c1l_off;
            sw.w_c1l[r] = wof(X[P_C1L], bc);
            B = rig::add_up(B, bc);
        } else {
            sw.w_c1l[r] = 0.0;
        }
        sw.op_c1l[r] = rig::add_up(1.0, sw.w_c1l[r]);

        if (r != 1) { // col(0, Lx-1) == 1
            const double bc = sm ? bs.b_c1r : bs.b_c1r_off;
            sw.w_c1r[r] = wof(X[P_C1R], bc);
            B = rig::add_up(B, bc);
        } else {
            sw.w_c1r[r] = 0.0;
        }
        sw.op_c1r[r] = rig::add_up(1.0, sw.w_c1r[r]);

        const double bcd = sm ? bs.b_cd : bs.b_cd_off;
        sw.w_cd[r] = wof(X[P_CD], bcd);
        sw.op_cd[r] = rig::add_up(1.0, sw.w_cd[r]);
        B = rig::add_up(B, rig::mul_up(double(k_cd_in_of(Lx)), bcd));

        if (r != 0) { // j = 1 has col 2, j = Lx - 1 has col 1
            const double bcd1 = sm ? bs.b_cd1 : bs.b_cd1_off;
            sw.w_cd1[r] = wof(X[P_CD1], bcd1);
            B = rig::add_up(B, bcd1);
        } else {
            sw.w_cd1[r] = 0.0;
        }
        sw.op_cd1[r] = rig::add_up(1.0, sw.w_cd1[r]);
    }
    // B_c0L: r in {1, 2}
    sw.w_c0l = wof(X[P_C0L], bs.b_c0l);
    sw.op_c0l = rig::add_up(1.0, sw.w_c0l);
    B = rig::add_up(B, rig::mul_up(2.0, bs.b_c0l));
    // B_2(r_L): r_L in {0, 1, 2}
    sw.w_2 = wof(X[P_B2], bs.b_2);
    sw.op_2 = rig::add_up(1.0, sw.w_2);
    B = rig::add_up(B, rig::mul_up(3.0, bs.b_2));
    // Cd_cor: r == 0 only
    const double bcdc = (rS == 0) ? bs.b_cdc : bs.b_cdc_off;
    sw.w_cdc = wof(X[P_CDC], bcdc);
    sw.op_cdc = rig::add_up(1.0, sw.w_cdc);
    B = rig::add_up(B, bcdc);
    // R3_4(r, side): r in {0, 1, 2}, side in {W, E} (6 subports)
    sw.w_r34 = wof(X[P_R34], bs.b_r34);
    B = rig::add_up(B, rig::mul_up(6.0, bs.b_r34));
    // R3_d (corner, r' fixed by r_W or r_E, counted in B_cor, not B_sum)
    sw.w_r3d = wof(X[P_R3D], bs.b_r3d);

    // At any corner cx, two blocks w_L, w_R sharing ('v', cx, wy) across an
    // r_L != r_R pure pair (or 0-pure / B_c0L(r), or R3_d / R3_4 at x=a,b)
    // cannot be separated by a clean cut, so they lie in the same run and at
    // most one is a tree child of C. Hence additive (not multiplicative) slots:
    //   KW_pure = 1 + w_r34 + max(w_r34, w_r3d)
    //   KE_pure = 1 + w_r34 + max(w_r34, w_c0l, w_r3d)
    const double op_r34 = rig::add_up(1.0, sw.w_r34);
    const double mx_rd = rig::fmax_checked(sw.w_r34, sw.w_r3d);
    const double mx_rcd = rig::fmax_checked(mx_rd, sw.w_c0l);
    sw.KW_pure = rig::add_up(op_r34, mx_rd);
    sw.KW_max = rig::fmax_checked(sw.KW_pure, sw.op_c0l);
    sw.KE_pure = rig::add_up(op_r34, mx_rcd);
    sw.B_sum = B;
    return sw;
}

// --- Automaton builders (all weights computed under FE_UPWARD, exact thereafter) ---

// auto_fA(r): accepts A_r = {|e^o \ T_r| <= 1} with child-port upper bound f(r).
// States (topological!):
//   r == 0 (ns=2): 0 = (nr=0), 1 = (nr=1). (col(0)=col(Lx)=0 == r.)
//   r != 0 (ns=3): 0 = (nr=0, b0=0), 1 = (nr=0, b0=1), 2 = (nr=1).
Auto build_fA(const SideW& sw, int r, int Lx) {
    rig::assert_round_up();
    Auto A;
    const int ns = (r == 0) ? 2 : 3;
    const int s1 = ns - 1;
    A.clear(ns);
    for (int mj = 0; mj < 4; ++mj) {
        const double kw = (mj != r) ? sw.KW_pure : 1.0;
        const double ke = (mj != r) ? sw.KE_pure : 1.0;
        const double cdc = (r == 0) ? sw.op_cdc : 1.0;
        A.init[0][0][mj] = kw;
        if (r == 0) {
            A.init[0][1][mj] = kw;
            A.fin[0][0][mj] = rig::mul_up(cdc, ke);
            A.fin[0][1][mj] = rig::mul_up(cdc, ke);
            A.fin[s1][0][mj] = 1.0;
            A.fin[s1][1][mj] = 1.0;
        } else {
            A.init[1][1][mj] = (mj != r) ? sw.op_c0l : 1.0;
            A.fin[0][0][mj] = ke;
            A.fin[0][1][mj] = sw.op_c0r[r];
            A.fin[1][0][mj] = 1.0;
            A.fin[1][1][mj] = sw.op_2;
            A.fin[s1][0][mj] = 1.0;
            A.fin[s1][1][mj] = sw.op_2; // st=s1 already carries >= 1
        }
    }
    for (int n = 1; n <= Lx - 1; ++n) {
        const bool isr = (col_of(0, n) == r);
        A.w0[n][0] = isr ? op_cd_at(sw, n, Lx, r) : 1.0;
        if (r != 0) A.w0[n][1] = 1.0;
        A.w0[n][s1] = 1.0;
        if (isr) {
            A.nxt1[n][0] = 0; A.w1[n][0] = 1.0;
            if (r != 0) { A.nxt1[n][1] = 1; A.w1[n][1] = 1.0; }
            A.nxt1[n][s1] = int8_t(s1); A.w1[n][s1] = 1.0;
        } else {
            const double w = (n == 1) ? sw.op_c1l[r] : ((n == Lx - 1) ? sw.op_c1r[r] : sw.op_1i[r]);
            A.nxt1[n][0] = int8_t(s1); A.w1[n][0] = w;
            if (r != 0) { A.nxt1[n][1] = int8_t(s1); A.w1[n][1] = sw.op_2; }
            // s1 drops (nr would become 2)
        }
    }
    check_auto_topo(A, Lx);
    return A;
}

// auto_fP(r): exact restriction of auto_fA(r) to e subset T_r (1 state).
Auto build_fP(const SideW& sw, int r, int Lx) {
    rig::assert_round_up();
    Auto A;
    A.clear(1);
    for (int mj = 0; mj < 4; ++mj) {
        const double kw = (mj != r) ? sw.KW_pure : 1.0;
        const double ke = (mj != r) ? sw.KE_pure : 1.0;
        const double cdc = (r == 0) ? sw.op_cdc : 1.0;
        A.init[0][0][mj] = kw;
        A.fin[0][0][mj] = rig::mul_up(cdc, ke);
        if (r == 0) {
            A.init[0][1][mj] = kw;
            A.fin[0][1][mj] = rig::mul_up(cdc, ke);
        }
    }
    for (int n = 1; n <= Lx - 1; ++n) {
        const bool isr = (col_of(0, n) == r);
        A.w0[n][0] = isr ? op_cd_at(sw, n, Lx, r) : 1.0;
        if (isr) { A.nxt1[n][0] = 0; A.w1[n][0] = 1.0; }
    }
    check_auto_topo(A, Lx);
    return A;
}

// auto_fP_kw(r, cr1_only): excess K_W automaton for e^o subset T_r with maj_W != r,
// carrying ONLY (KW_pure - 1) for r-pure edges and w_c0l for B_c0L(r) edges.
//   cr1_only == false: 1 state (any |e^o cap T_r|).
//   cr1_only == true:  2 states (s = |e^o cap T_r| in {0, 1}, drops on 2nd T_r;
//                      for r != 0, s == 0 is dropped since e^o empty is not r-pure).
Auto build_fP_kw(const SideW& sw, int r, int Lx, bool cr1_only) {
    rig::assert_round_up();
    Auto A;
    const int ns = cr1_only ? 2 : 1;
    A.clear(ns);
    const double dkw = rig::sub_up(sw.KW_pure, 1.0);
    for (int mj = 0; mj < 4; ++mj) {
        if (mj != r) {
            A.init[0][0][mj] = (dkw > 0.0) ? dkw : 0.0;
            A.init[0][1][mj] = (r == 0) ? ((dkw > 0.0) ? dkw : 0.0) : sw.w_c0l;
        }
        const double ke = (mj != r) ? sw.KE_pure : 1.0;
        const double cdc = (r == 0) ? sw.op_cdc : 1.0;
        const double fp = rig::mul_up(cdc, ke);
        for (int s = 0; s < ns; ++s) {
            if (r == 0) {
                A.fin[s][0][mj] = fp;
                A.fin[s][1][mj] = fp;
            } else {
                A.fin[s][0][mj] = (!cr1_only || s >= 1) ? fp : 0.0;
                A.fin[s][1][mj] = 0.0;
            }
        }
    }
    for (int n = 1; n <= Lx - 1; ++n) {
        const bool isr = (col_of(0, n) == r);
        const double w0 = isr ? op_cd_at(sw, n, Lx, r) : 1.0;
        for (int s = 0; s < ns; ++s) {
            A.w0[n][s] = w0;
            if (isr) {
                if (!cr1_only) { A.nxt1[n][s] = 0; A.w1[n][s] = 1.0; }
                else if (s == 0) { A.nxt1[n][0] = 1; A.w1[n][0] = 1.0; }
            }
        }
    }
    check_auto_topo(A, Lx);
    return A;
}

inline int pair_state(int a, int b) noexcept {
    if (a > b) std::swap(a, b);
    if (a == 0 && b == 1) return 4;
    if (a == 0 && b == 2) return 5;
    return 6; // (1, 2)
}

// auto_14: exact 14-state classifier of e^o = [1, Lx-1] with K_W = 1
// (or K_W = KW_max on {0,1,2,3,7,8,9} if with_kw == true).
//   0: (0,0,0); 1..3: 1 of r; 4: {0,1}; 5: {0,2}; 6: {1,2};
//   7..9: >=2 of r, 0 non-r (P_r); 10..12: >=2 of r, 1 non-r (Q_r); 13: bad.
Auto build_14(const SideW& sw, int Lx, bool with_kw) {
    rig::assert_round_up();
    Auto A;
    A.clear(14);
    for (int b = 0; b < 2; ++b)
        for (int mj = 0; mj < 4; ++mj)
            A.init[0][b][mj] = 1.0;
    for (int n = 1; n <= Lx - 1; ++n) {
        const int c = col_of(0, n);
        for (int s = 0; s < 14; ++s) A.w0[n][s] = 1.0;
        // Track exact prod (1 + w_cd_at(j)) on T_r zeros while in 1+r or 7+r.
        const double opcd = op_cd_at(sw, n, Lx, c);
        A.w0[n][1 + c] = opcd;
        A.w0[n][7 + c] = opcd;
        // From 0 -> 1+c: multiply by prod_{j in [1, n-1], col(j)=c} op_cd_at(j).
        double prev_w = 1.0;
        for (int j = 1; j < n; ++j) {
            if (col_of(0, j) == c) prev_w = rig::mul_up(prev_w, op_cd_at(sw, j, Lx, c));
        }
        A.nxt1[n][0] = int8_t(1 + c);
        A.w1[n][0] = prev_w;
        for (int r = 0; r < 3; ++r) {
            A.nxt1[n][1 + r] = int8_t((c == r) ? (7 + r) : pair_state(r, c));
            A.w1[n][1 + r] = 1.0;
            A.nxt1[n][7 + r] = int8_t((c == r) ? (7 + r) : (10 + r));
            A.w1[n][7 + r] = 1.0;
            A.nxt1[n][10 + r] = int8_t((c == r) ? (10 + r) : 13);
            A.w1[n][10 + r] = 1.0;
        }
        A.nxt1[n][4] = int8_t((c == 0) ? 10 : ((c == 1) ? 11 : 13)); A.w1[n][4] = 1.0;
        A.nxt1[n][5] = int8_t((c == 0) ? 10 : ((c == 2) ? 12 : 13)); A.w1[n][5] = 1.0;
        A.nxt1[n][6] = int8_t((c == 1) ? 11 : ((c == 2) ? 12 : 13)); A.w1[n][6] = 1.0;
        A.nxt1[n][13] = 13; A.w1[n][13] = 1.0;
    }
    const double kwm = with_kw ? sw.KW_max : 1.0;
    const double cd0_all = rig::add_up(sw.op_cdc, rig::mul_up(double(k_cd_in_of(Lx)), sw.w_cd[0]));
    for (int mj = 0; mj < 4; ++mj) {
        for (int bL = 0; bL < 2; ++bL) {
            const double ke0 = (mj != 0) ? sw.KE_pure : 1.0;
            A.fin[0][bL][mj] = rig::fmax_checked(sw.op_2, rig::mul_up(rig::mul_up(cd0_all, ke0), kwm));
            for (int r = 0; r < 3; ++r) {
                const double ke = (mj != r) ? sw.KE_pure : 1.0;
                const double cdc = (r == 0) ? sw.op_cdc : 1.0;
                const double fp = rig::mul_up(rig::mul_up(cdc, ke), kwm);
                A.fin[1 + r][bL][mj] = rig::fmax_checked(sw.op_2, fp);
                if (bL == 1 && r != 0) {
                    A.fin[7 + r][bL][mj] = rig::fmax_checked(sw.op_c0r[r], sw.op_2);
                } else {
                    A.fin[7 + r][bL][mj] = fp;
                }
                double fq = rig::fmax_checked(sw.op_1i[r], sw.op_2);
                fq = rig::fmax_checked(fq, rig::fmax_checked(sw.op_c1l[r], sw.op_c1r[r]));
                A.fin[10 + r][bL][mj] = fq;
            }
            A.fin[4][bL][mj] = sw.op_2;
            A.fin[5][bL][mj] = sw.op_2;
            A.fin[6][bL][mj] = sw.op_2;
            A.fin[13][bL][mj] = sw.op_2;
        }
    }
    check_auto_topo(A, Lx);
    return A;
}

// Parent-side automata (NO child port on the parent edge, EXCEPT K_W/K_E when
// the parent edge is r-pure so adjacent edges and corners can borrow slots 2, 3!).
Auto build_par_1i(int r, int Lx) {
    Auto A; A.clear(2); // 0: 0 non-r, 1: 1 non-r in [2, Lx-2]
    for (int mj = 0; mj < 4; ++mj) {
        A.init[0][0][mj] = 1.0;
        if (r == 0) A.init[0][1][mj] = 1.0;
        A.fin[1][0][mj] = 1.0;
        if (r == 0) A.fin[1][1][mj] = 1.0;
    }
    for (int n = 1; n <= Lx - 1; ++n) {
        const bool isr = (col_of(0, n) == r);
        A.w0[n][0] = 1.0; A.w0[n][1] = 1.0;
        if (isr) {
            A.nxt1[n][0] = 0; A.w1[n][0] = 1.0;
            A.nxt1[n][1] = 1; A.w1[n][1] = 1.0;
        } else if (n >= 2 && n <= Lx - 2) {
            A.nxt1[n][0] = 1; A.w1[n][0] = 1.0;
        }
    }
    check_auto_topo(A, Lx);
    return A;
}

// Single fixed non-r site pos in {0, 1, Lx-1, Lx}, all other sites subset T_r.
Auto build_par_single(int r, int pos, int Lx) {
    Auto A; A.clear(1);
    for (int mj = 0; mj < 4; ++mj) {
        if (pos == 0) A.init[0][1][mj] = 1.0;
        else { A.init[0][0][mj] = 1.0; if (r == 0) A.init[0][1][mj] = 1.0; }
        if (pos == Lx) A.fin[0][1][mj] = 1.0;
        else { A.fin[0][0][mj] = 1.0; if (r == 0) A.fin[0][1][mj] = 1.0; }
    }
    for (int n = 1; n <= Lx - 1; ++n) {
        if (n == pos) {
            A.w0[n][0] = 0.0;
            A.nxt1[n][0] = 0; A.w1[n][0] = 1.0;
        } else {
            A.w0[n][0] = 1.0;
            if (col_of(0, n) == r) { A.nxt1[n][0] = 0; A.w1[n][0] = 1.0; }
        }
    }
    check_auto_topo(A, Lx);
    return A;
}

// Pure r parent edge (with K_W/K_E so neighbors/corners can borrow!).
// cr_mode: 0 = any cr (1 state), 1 = cr <= 1 (2 states).
Auto build_par_pure(const SideW& sw, int r, int Lx, int cr_mode) {
    Auto A;
    A.clear(cr_mode == 0 ? 1 : 2);
    for (int mj = 0; mj < 4; ++mj) {
        const double kw = (mj != r) ? sw.KW_pure : 1.0;
        const double ke = (mj != r) ? sw.KE_pure : 1.0;
        A.init[0][0][mj] = kw;
        if (r == 0) A.init[0][1][mj] = kw;
        for (int s = 0; s < A.ns; ++s) {
            A.fin[s][0][mj] = ke;
            if (r == 0) A.fin[s][1][mj] = ke;
        }
    }
    for (int n = 1; n <= Lx - 1; ++n) {
        const bool isr = (col_of(0, n) == r);
        for (int s = 0; s < A.ns; ++s) A.w0[n][s] = 1.0;
        if (isr) {
            if (cr_mode == 0) { A.nxt1[n][0] = 0; A.w1[n][0] = 1.0; }
            else { A.nxt1[n][0] = 1; A.w1[n][0] = 1.0; } // state 1 drops on 2nd T_r
        }
    }
    check_auto_topo(A, Lx);
    return A;
}

// Parent B_2(r_L) for fixed b0_fix in {0, 1} (14 states, unweighted, NO K_W/K_E since cls=-1).
Auto build_par_b2(int rL, int b0_fix, int Lx) {
    Auto A; A.clear(14);
    for (int mj = 0; mj < 4; ++mj) A.init[0][b0_fix][mj] = 1.0;
    for (int n = 1; n <= Lx - 1; ++n) {
        const int c = col_of(0, n);
        for (int s = 0; s < 14; ++s) A.w0[n][s] = 1.0;
        if (c == rL) { A.nxt1[n][0] = int8_t(1 + c); A.w1[n][0] = 1.0; }
        for (int r = 0; r < 3; ++r) {
            A.nxt1[n][1 + r] = int8_t((c == r) ? (7 + r) : pair_state(r, c)); A.w1[n][1 + r] = 1.0;
            A.nxt1[n][7 + r] = int8_t((c == r) ? (7 + r) : (10 + r)); A.w1[n][7 + r] = 1.0;
            A.nxt1[n][10 + r] = int8_t((c == r) ? (10 + r) : 13); A.w1[n][10 + r] = 1.0;
        }
        A.nxt1[n][4] = int8_t((c == 0) ? 10 : ((c == 1) ? 11 : 13)); A.w1[n][4] = 1.0;
        A.nxt1[n][5] = int8_t((c == 0) ? 10 : ((c == 2) ? 12 : 13)); A.w1[n][5] = 1.0;
        A.nxt1[n][6] = int8_t((c == 1) ? 11 : ((c == 2) ? 12 : 13)); A.w1[n][6] = 1.0;
        A.nxt1[n][13] = 13; A.w1[n][13] = 1.0;
    }
    for (int mj = 0; mj < 4; ++mj) {
        for (int bL = 0; bL < 2; ++bL) {
            if (rL == 0 && b0_fix == 0 && bL == 0) A.fin[0][bL][mj] = 1.0;
            for (int r = 0; r < 3; ++r) {
                if (r != 0 && (b0_fix == 1 || bL == 1)) A.fin[1 + r][bL][mj] = 1.0;
                if (r != 0 && b0_fix == 1 && bL == 1) A.fin[7 + r][bL][mj] = 1.0;
                if (r != 0 && (b0_fix == 1 || bL == 1)) A.fin[10 + r][bL][mj] = 1.0;
            }
            A.fin[4][bL][mj] = 1.0;
            A.fin[5][bL][mj] = 1.0;
            A.fin[6][bL][mj] = 1.0;
            A.fin[13][bL][mj] = 1.0;
        }
    }
    check_auto_topo(A, Lx);
    return A;
}

// State vector: 3 (r_S) x 4 (t in {0,1,2,3}) vectors of length N.
struct State12 {
    Vec v[3][4];
    void init(int N) {
        for (int r = 0; r < 3; ++r)
            for (int t = 0; t < 4; ++t)
                v[r][t].assign(size_t(N), 0.0);
    }
};

struct Params {
    int h, Lx;
    double q, q2_hi, q2_lo, q2_nr;
    double D_lo, den2_lo, invD2_hi;
    double alpha[3];     // alpha[0] = 1, alpha[1], alpha[2]
    double inv_alpha[3]; // 1 / alpha[d] (up)
    double B_d, B_S, B_N, B_cor;
    double X[2][N_PT];
    BetaSpec bs[2];      // bs[0] for children entered from_S (on N side!), bs[1] for from_N (on S side!)
    SideW swS[3];        // indexed by r_S (uses X[1], bs[1])
    SideW swN[3];        // indexed by r_S (uses X[0], bs[0])
    double lam;          // 1 + 1/256 = 257/256 (exact binary64!)

    template <int DIR>
    double q2() const noexcept {
        if constexpr (DIR > 0) return q2_hi;
        else if constexpr (DIR < 0) return q2_lo;
        else return q2_nr;
    }
};

// Helper: does auto_14 state sS (with bL at n=Lx) allow gap(rp) on an interior S edge?
// (Boundary edges y = -M have no runs in row y - 1, so they never emit a gap.)
// gap(rp) is slit(rp) [H(S, rp) => sS in {7+rp, 10+rp}] or OUT(rp) [cls(S)=rp =>
// (sS == 0 and rp == 0) or (sS in {1+rp, 7+rp} and (bL == 0 or rp == 0))].
inline bool s14_gap(int sS, int rp, int bL) noexcept {
    if (sS == 7 + rp || sS == 10 + rp) return true;
    if (sS == 0 && rp == 0) return true;
    if (sS == 1 + rp && (bL == 0 || rp == 0)) return true;
    return false;
}

inline int s14_E(int s) noexcept {
    if (s >= 7 && s <= 9) return s - 7;
    if (s >= 10 && s <= 12) return s - 10;
    return -1;
}

// Clamp non-negative and check finite (for RIG mode).
template <bool RIG>
inline double clamp0(double x) {
    if constexpr (RIG) {
        if (!std::isfinite(x)) rig::fail("nonfinite in clamp0");
        return (x > 0.0) ? x : 0.0;
    } else {
        return (x > 0.0) ? x : 0.0;
    }
}

template <bool RIG>
inline void vec_add_scaled(Vec& dst, const Vec& src, double sc) {
    if (sc == 0.0) return;
    const size_t N = dst.size();
    constexpr int UP = RIG ? 1 : 0;
    if (sc == 1.0) {
        for (size_t i = 0; i < N; ++i) dst[i] = d_add<UP>(dst[i], src[i]);
    } else {
        for (size_t i = 0; i < N; ++i) dst[i] = d_add<UP>(dst[i], d_mul<UP>(src[i], sc));
    }
}

// Run Case 1(r) forward (returns out[0..3], unscaled by invD2).
// Enforces t-compatibility with R_r at n=0,1, routes by L_r at n=Lx-1,Lx,
// and optionally subtracts is_good(r) (when sub_good == true, using APS, APN, sm=empty).
template <bool RIG>
void case1_fwd(const Ring& R, const Params& P, int r, const Vec vin[4],
               const Auto& AS, const Auto& AN, const SiteMod& sm,
               bool sub_good, const Auto* APS, const Auto* APN,
               Vec out[4]) {
    constexpr int UP = RIG ? 1 : 0;
    constexpr int DN = RIG ? -1 : 0;
    const int N = R.N, Lx = P.Lx;
    const double q = P.q, q2u = P.q2<UP>(), q2d = P.q2<DN>();

    // Partition vin by R_r requirement:
    Vec vsum_hi(size_t(N), 0.0), v13_lo(size_t(N), 0.0), v23_lo(size_t(N), 0.0), v3(size_t(N), 0.0);
    for (int i = 0; i < N; ++i) {
        const size_t si = size_t(i);
        const double a0 = vin[0][si], a1 = vin[1][si], a2 = vin[2][si], a3 = vin[3][si];
        vsum_hi[si] = d_add<UP>(d_add<UP>(a0, a1), d_add<UP>(a2, a3));
        const bool c1 = (R.c1s[si] == r);
        const bool c2 = (R.c2s[si] == r);
        const double x1 = c1 ? a1 : 0.0;
        const double x2 = c2 ? a2 : 0.0;
        const double x3 = (c1 && c2) ? a3 : 0.0;
        v13_lo[si] = d_add<DN>(x1, x3);
        v23_lo[si] = d_add<DN>(x2, x3);
        v3[si] = x3;
    }

    auto do_in = [&](auto tag, const Vec& src, bool r1, bool r2) -> Grid {
        constexpr int D = decltype(tag)::value;
        Grid G(AS.ns, AN.ns, N);
        init_grid_fwd<D>(R, G, src, AS, AN, sm);
        const bool sn1 = (r1 || r2) ? (col_of(0, 1) == r) : true;
        const uint32_t mk1 = R.mask_col_pure(1, r, r1, r2, sn1, sn1);
        step_grid_col_fwd<D>(R, G, AS, AN, 1, q, P.q2<D>(), mk1, sm);
        return G;
    };
    Grid G = do_in(std::integral_constant<int, UP>{}, vsum_hi, false, false);
    Grid G1 = do_in(std::integral_constant<int, DN>{}, v13_lo, true, false);
    Grid G2 = do_in(std::integral_constant<int, DN>{}, v23_lo, false, true);
    Grid G12 = do_in(std::integral_constant<int, UP>{}, v3, true, true);
    for (int k = 0; k < AS.ns * AN.ns; ++k) {
        if (!G.act[size_t(k)]) continue;
        double* d = G.buf[size_t(k)].data();
        const double* d1 = G1.act[size_t(k)] ? G1.buf[size_t(k)].data() : nullptr;
        const double* d2 = G2.act[size_t(k)] ? G2.buf[size_t(k)].data() : nullptr;
        const double* d12 = G12.act[size_t(k)] ? G12.buf[size_t(k)].data() : nullptr;
        if (!d1 && !d2 && !d12) continue;
        for (int i = 0; i < N; ++i) {
            double x = d[i];
            if (d12) x = d_add<UP>(x, d12[i]);
            if (d1) x = d_sub<UP>(x, d1[i]);
            if (d2) x = d_sub<UP>(x, d2[i]);
            d[i] = clamp0<RIG>(x);
        }
    }

    // Sweep n = 2 .. Lx - 2
    const uint32_t mall = R.mask_all();
    for (int n = 2; n <= Lx - 2; ++n) {
        step_grid_col_fwd<UP>(R, G, AS, AN, n, q, q2u, mall, sm);
    }

    // Exit n = Lx - 1, Lx with L_r(1), L_r(2)
    auto do_out = [&](auto tag, bool l1, bool l2) -> Vec {
        constexpr int D = decltype(tag)::value;
        Grid H = G;
        const bool snm = (l1 || l2) ? (col_of(0, Lx - 1) == r) : true;
        const bool snL = (l1 || l2) ? (col_of(0, Lx) == r) : true;
        const uint32_t mkm = R.mask_col_pure(Lx - 1, r, l1, l2, snm, snm);
        const uint32_t mkL = R.mask_col_pure(Lx, r, l1, l2, snL, snL);
        step_grid_col_fwd<D>(R, H, AS, AN, Lx - 1, q, P.q2<D>(), mkm, sm);
        Vec res;
        fin_grid_fwd<D>(R, H, res, AS, AN, Lx, q, P.q2<D>(), mkL, sm);
        if (l1 || l2) {
            for (int i = 0; i < N; ++i) {
                if ((l1 && R.c1s[size_t(i)] != r) || (l2 && R.c2s[size_t(i)] != r))
                    res[size_t(i)] = 0.0;
            }
        }
        return res;
    };
    Vec u00_hi = do_out(std::integral_constant<int, UP>{}, false, false);
    Vec u10_hi = do_out(std::integral_constant<int, UP>{}, true, false);
    Vec u01_hi = do_out(std::integral_constant<int, UP>{}, false, true);
    Vec u11_hi = do_out(std::integral_constant<int, UP>{}, true, true);
    Vec u10_lo = RIG ? do_out(std::integral_constant<int, DN>{}, true, false) : u10_hi;
    Vec u01_lo = RIG ? do_out(std::integral_constant<int, DN>{}, false, true) : u01_hi;
    Vec u11_lo = RIG ? do_out(std::integral_constant<int, DN>{}, true, true) : u11_hi;

    for (int t = 0; t < 4; ++t) out[t].resize(size_t(N));
    for (int i = 0; i < N; ++i) {
        const size_t si = size_t(i);
        out[3][si] = u11_hi[si];
        out[1][si] = clamp0<RIG>(d_sub<UP>(u10_hi[si], u11_lo[si]));
        out[2][si] = clamp0<RIG>(d_sub<UP>(u01_hi[si], u11_lo[si]));
        out[0][si] = clamp0<RIG>(d_sub<UP>(d_sub<UP>(d_add<UP>(u00_hi[si], u11_hi[si]), u10_lo[si]), u01_lo[si]));
    }

    if (!sub_good) return;

    // Subtract is_good(r) (copy 1 or copy 2) using exact 1-state APS, APN.
    SiteMod empty_sm; empty_sm.clear();
    Vec v0_c1_lo(size_t(N), 0.0), v2_c1(size_t(N), 0.0);
    Vec v0_c2_lo(size_t(N), 0.0), v1_c2(size_t(N), 0.0);
    Vec v0_12(size_t(N), 0.0);
    for (int i = 0; i < N; ++i) {
        const size_t si = size_t(i);
        const bool c1 = (R.c1s[si] == r), c2 = (R.c2s[si] == r);
        const double a0 = vin[0][si], a1 = vin[1][si], a2 = vin[2][si], a3 = vin[3][si];
        if (c1) {
            // v_0 + v_2 (when c1==r): a0 + a2 + (c2 ? 0 : a3)
            v0_c1_lo[si] = d_add<DN>(d_add<DN>(a0, a2), c2 ? 0.0 : a3);
            v2_c1[si] = c2 ? a2 : 0.0;
        }
        if (c2) {
            v0_c2_lo[si] = d_add<DN>(d_add<DN>(a0, a1), c1 ? 0.0 : a3);
            v1_c2[si] = c1 ? a1 : 0.0;
        }
        if (c1 && c2) v0_12[si] = a0;
    }
    const bool sn1 = (col_of(0, 1) == r);
    const bool snm = (col_of(0, Lx - 1) == r);
    const bool snL = (col_of(0, Lx) == r);

    auto run_g_single = [&](bool is_c1, const Vec& vall_lo, const Vec& vsub, Vec& g_lo, Vec& g_both_lo, Vec& g_both_hi) {
        Grid Ga(1, 1, N), Gs(1, 1, N);
        init_grid_fwd<DN>(R, Ga, vall_lo, *APS, *APN, empty_sm);
        init_grid_fwd<UP>(R, Gs, vsub, *APS, *APN, empty_sm);
        step_grid_col_fwd<DN>(R, Ga, *APS, *APN, 1, q, q2d, R.mask_col_pure(1, r, is_c1, !is_c1, sn1, sn1), empty_sm);
        step_grid_col_fwd<UP>(R, Gs, *APS, *APN, 1, q, q2u, R.mask_col_pure(1, r, true, true, sn1, sn1), empty_sm);
        double* da = Ga.ensure(0);
        const double* ds = Gs.ensure(0);
        for (int i = 0; i < N; ++i) da[i] = clamp0<RIG>(d_sub<DN>(da[i], ds[i]));
        for (int n = 2; n <= Lx - 2; ++n) {
            step_grid_col_fwd<DN>(R, Ga, *APS, *APN, n, q, q2d, R.mask_good_mid(n, r, is_c1, !is_c1), empty_sm);
        }
        auto ex = [&](auto tag, bool l1, bool l2) -> Vec {
            constexpr int D = decltype(tag)::value;
            Grid H = Ga;
            step_grid_col_fwd<D>(R, H, *APS, *APN, Lx - 1, q, P.q2<D>(), R.mask_col_pure(Lx - 1, r, l1, l2, snm, snm), empty_sm);
            Vec res;
            fin_grid_fwd<D>(R, H, res, *APS, *APN, Lx, q, P.q2<D>(), R.mask_col_pure(Lx, r, l1, l2, snL, snL), empty_sm);
            for (int i = 0; i < N; ++i) {
                if ((l1 && R.c1s[size_t(i)] != r) || (l2 && R.c2s[size_t(i)] != r)) res[size_t(i)] = 0.0;
            }
            return res;
        };
        g_lo = ex(std::integral_constant<int, DN>{}, is_c1, !is_c1);
        g_both_lo = ex(std::integral_constant<int, DN>{}, true, true);
        g_both_hi = RIG ? ex(std::integral_constant<int, UP>{}, true, true) : g_both_lo;
    };
    Vec g1_lo, g1_l2_lo, g1_l2_hi;
    Vec g2_lo, g2_l1_lo, g2_l1_hi;
    run_g_single(true, v0_c1_lo, v2_c1, g1_lo, g1_l2_lo, g1_l2_hi);
    run_g_single(false, v0_c2_lo, v1_c2, g2_lo, g2_l1_lo, g2_l1_hi);

    // g12 (upper bound)
    Grid G12g(1, 1, N);
    init_grid_fwd<UP>(R, G12g, v0_12, *APS, *APN, empty_sm);
    step_grid_col_fwd<UP>(R, G12g, *APS, *APN, 1, q, q2u, R.mask_col_pure(1, r, true, true, sn1, sn1), empty_sm);
    for (int n = 2; n <= Lx - 2; ++n) {
        step_grid_col_fwd<UP>(R, G12g, *APS, *APN, n, q, q2u, R.mask_good_mid(n, r, true, true), empty_sm);
    }
    step_grid_col_fwd<UP>(R, G12g, *APS, *APN, Lx - 1, q, q2u, R.mask_col_pure(Lx - 1, r, true, true, snm, snm), empty_sm);
    Vec g12_hi;
    fin_grid_fwd<UP>(R, G12g, g12_hi, *APS, *APN, Lx, q, q2u, R.mask_col_pure(Lx, r, true, true, snL, snL), empty_sm);
    for (int i = 0; i < N; ++i) {
        if (R.c1s[size_t(i)] != r || R.c2s[size_t(i)] != r) g12_hi[size_t(i)] = 0.0;
    }

    for (int i = 0; i < N; ++i) {
        const size_t si = size_t(i);
        const double s1 = clamp0<RIG>(d_sub<DN>(g1_lo[si], g1_l2_hi[si]));
        const double s2 = clamp0<RIG>(d_sub<DN>(g2_lo[si], g2_l1_hi[si]));
        const double s3 = clamp0<RIG>(d_sub<DN>(d_add<DN>(g1_l2_lo[si], g2_l1_lo[si]), g12_hi[si]));
        out[1][si] = clamp0<RIG>(d_sub<UP>(out[1][si], s1));
        out[2][si] = clamp0<RIG>(d_sub<UP>(out[2][si], s2));
        out[3][si] = clamp0<RIG>(d_sub<UP>(out[3][si], s3));
    }
}

// Exact transpose of case1_fwd (with sub_good == true, sm == empty).
template <bool RIG>
void case1_bwd_acc(const Ring& R, const Params& P, int r, const Vec yin[4],
                   const Auto& AS, const Auto& AN, const Auto& APS, const Auto& APN,
                   Vec xout[4]) {
    constexpr int UP = RIG ? 1 : 0;
    constexpr int DN = RIG ? -1 : 0;
    const int N = R.N, Lx = P.Lx;
    const double q = P.q, q2u = P.q2<UP>(), q2d = P.q2<DN>();
    SiteMod empty_sm; empty_sm.clear();

    // Transpose of exit:
    //   out[0] = u00 - u10 - u01 + u11
    //   out[1] = u10 - u11
    //   out[2] = u01 - u11
    //   out[3] = u11
    // So: y0*u00 + (y1 - y0)*u10 + (y2 - y0)*u01 + (y0 + y3 - y1 - y2)*u11.
    // Split each term into positive (UP) and negative (DN) for rigorous upper bound!
    auto proj = [&](const Vec& y, bool l1, bool l2) -> Vec {
        Vec z = y;
        if (l1 || l2) {
            for (int i = 0; i < N; ++i) {
                if ((l1 && R.c1s[size_t(i)] != r) || (l2 && R.c2s[size_t(i)] != r)) z[size_t(i)] = 0.0;
            }
        }
        return z;
    };
    auto do_ex_T = [&](auto tag, const Vec& y, bool l1, bool l2) -> Grid {
        constexpr int D = decltype(tag)::value;
        Grid H(AS.ns, AN.ns, N);
        const bool snm = (l1 || l2) ? (col_of(0, Lx - 1) == r) : true;
        const bool snL = (l1 || l2) ? (col_of(0, Lx) == r) : true;
        fin_grid_bwd<D>(R, H, proj(y, l1, l2), AS, AN, Lx, q, P.q2<D>(),
                        R.mask_col_pure(Lx, r, l1, l2, snL, snL), empty_sm);
        step_grid_col_bwd<D>(R, H, AS, AN, Lx - 1, q, P.q2<D>(),
                             R.mask_col_pure(Lx - 1, r, l1, l2, snm, snm), empty_sm);
        return H;
    };
    Vec y03_hi(size_t(N), 0.0), y12_lo(size_t(N), 0.0);
    for (int i = 0; i < N; ++i) {
        const size_t si = size_t(i);
        y03_hi[si] = d_add<UP>(yin[0][si], yin[3][si]);
        y12_lo[si] = d_add<DN>(yin[1][si], yin[2][si]);
    }
    Grid G = do_ex_T(std::integral_constant<int, UP>{}, yin[0], false, false);
    Grid G1p = do_ex_T(std::integral_constant<int, UP>{}, yin[1], true, false);
    Grid G1m = do_ex_T(std::integral_constant<int, DN>{}, yin[0], true, false);
    Grid G2p = do_ex_T(std::integral_constant<int, UP>{}, yin[2], false, true);
    Grid G2m = do_ex_T(std::integral_constant<int, DN>{}, yin[0], false, true);
    Grid G3p = do_ex_T(std::integral_constant<int, UP>{}, y03_hi, true, true);
    Grid G3m = do_ex_T(std::integral_constant<int, DN>{}, y12_lo, true, true);
    for (int k = 0; k < AS.ns * AN.ns; ++k) {
        if (!G.act[size_t(k)] && !G1p.act[size_t(k)] && !G2p.act[size_t(k)] && !G3p.act[size_t(k)]) continue;
        double* d = G.ensure(k);
        auto addp = [&](const Grid& H) {
            if (!H.act[size_t(k)]) return;
            const double* s = H.buf[size_t(k)].data();
            for (int i = 0; i < N; ++i) d[i] = d_add<UP>(d[i], s[i]);
        };
        auto subm = [&](const Grid& H) {
            if (!H.act[size_t(k)]) return;
            const double* s = H.buf[size_t(k)].data();
            for (int i = 0; i < N; ++i) d[i] = d_sub<UP>(d[i], s[i]);
        };
        addp(G1p); addp(G2p); addp(G3p);
        subm(G1m); subm(G2m); subm(G3m);
        for (int i = 0; i < N; ++i) d[i] = clamp0<RIG>(d[i]);
    }

    const uint32_t mall = R.mask_all();
    for (int n = Lx - 2; n >= 2; --n) {
        step_grid_col_bwd<UP>(R, G, AS, AN, n, q, q2u, mall, empty_sm);
    }

    auto do_in_T = [&](auto tag, bool r1, bool r2) -> Vec {
        constexpr int D = decltype(tag)::value;
        Grid H = G;
        const bool sn1 = (r1 || r2) ? (col_of(0, 1) == r) : true;
        step_grid_col_bwd<D>(R, H, AS, AN, 1, q, P.q2<D>(),
                             R.mask_col_pure(1, r, r1, r2, sn1, sn1), empty_sm);
        Vec res(size_t(N), 0.0);
        init_grid_bwd_acc<D>(R, H, res, AS, AN, empty_sm);
        return res;
    };
    Vec z00_hi = do_in_T(std::integral_constant<int, UP>{}, false, false);
    Vec z10_lo = do_in_T(std::integral_constant<int, DN>{}, true, false);
    Vec z01_lo = do_in_T(std::integral_constant<int, DN>{}, false, true);
    Vec z11_hi = do_in_T(std::integral_constant<int, UP>{}, true, true);

    Vec loc[4];
    for (int t = 0; t < 4; ++t) loc[t].resize(size_t(N));
    for (int i = 0; i < N; ++i) {
        const size_t si = size_t(i);
        const bool c1 = (R.c1s[si] == r), c2 = (R.c2s[si] == r);
        loc[0][si] = z00_hi[si];
        loc[1][si] = c1 ? clamp0<RIG>(d_sub<UP>(z00_hi[si], z10_lo[si])) : z00_hi[si];
        loc[2][si] = c2 ? clamp0<RIG>(d_sub<UP>(z00_hi[si], z01_lo[si])) : z00_hi[si];
        loc[3][si] = (c1 && c2)
            ? clamp0<RIG>(d_sub<UP>(d_sub<UP>(d_add<UP>(z00_hi[si], z11_hi[si]), z10_lo[si]), z01_lo[si]))
            : z00_hi[si];
    }

    // Transpose of is_good(r) subtraction:
    //   g1 enters out[1] as -(g1 - g1_l2) and out[3] as -g1_l2 => y1*T_L1 + (y3 - y1)*T_L12.
    const bool sn1 = (col_of(0, 1) == r);
    const bool snm = (col_of(0, Lx - 1) == r);
    const bool snL = (col_of(0, Lx) == r);
    auto run_g_single_T = [&](bool is_c1, const Vec& ys, Vec& w_lo, Vec& w_both_hi) {
        auto exT = [&](auto tag, const Vec& y, bool l1, bool l2) -> Grid {
            constexpr int D = decltype(tag)::value;
            Grid H(1, 1, N);
            fin_grid_bwd<D>(R, H, proj(y, l1, l2), APS, APN, Lx, q, P.q2<D>(),
                            R.mask_col_pure(Lx, r, l1, l2, snL, snL), empty_sm);
            step_grid_col_bwd<D>(R, H, APS, APN, Lx - 1, q, P.q2<D>(),
                                 R.mask_col_pure(Lx - 1, r, l1, l2, snm, snm), empty_sm);
            return H;
        };
        Grid Ha = exT(std::integral_constant<int, DN>{}, ys, is_c1, !is_c1);
        Grid H3 = exT(std::integral_constant<int, DN>{}, yin[3], true, true);
        Grid Hm = exT(std::integral_constant<int, UP>{}, ys, true, true);
        double* da = Ha.ensure(0);
        const double* d3 = H3.ensure(0);
        const double* dm = Hm.ensure(0);
        for (int i = 0; i < N; ++i) da[i] = clamp0<RIG>(d_sub<DN>(d_add<DN>(da[i], d3[i]), dm[i]));
        for (int n = Lx - 2; n >= 2; --n) {
            step_grid_col_bwd<DN>(R, Ha, APS, APN, n, q, q2d, R.mask_good_mid(n, r, is_c1, !is_c1), empty_sm);
        }
        auto inT = [&](auto tag, bool r1, bool r2) -> Vec {
            constexpr int D = decltype(tag)::value;
            Grid H = Ha;
            step_grid_col_bwd<D>(R, H, APS, APN, 1, q, P.q2<D>(),
                                 R.mask_col_pure(1, r, r1, r2, sn1, sn1), empty_sm);
            Vec res(size_t(N), 0.0);
            init_grid_bwd_acc<D>(R, H, res, APS, APN, empty_sm);
            return res;
        };
        w_lo = inT(std::integral_constant<int, DN>{}, is_c1, !is_c1);
        w_both_hi = inT(std::integral_constant<int, UP>{}, true, true);
    };
    Vec w1_lo, w1_b_hi, w2_lo, w2_b_hi;
    run_g_single_T(true, yin[1], w1_lo, w1_b_hi);
    run_g_single_T(false, yin[2], w2_lo, w2_b_hi);

    Grid G12g(1, 1, N);
    fin_grid_bwd<UP>(R, G12g, proj(yin[3], true, true), APS, APN, Lx, q, q2u,
                     R.mask_col_pure(Lx, r, true, true, snL, snL), empty_sm);
    step_grid_col_bwd<UP>(R, G12g, APS, APN, Lx - 1, q, q2u,
                          R.mask_col_pure(Lx - 1, r, true, true, snm, snm), empty_sm);
    for (int n = Lx - 2; n >= 2; --n) {
        step_grid_col_bwd<UP>(R, G12g, APS, APN, n, q, q2u, R.mask_good_mid(n, r, true, true), empty_sm);
    }
    step_grid_col_bwd<UP>(R, G12g, APS, APN, 1, q, q2u,
                          R.mask_col_pure(1, r, true, true, sn1, sn1), empty_sm);
    Vec w12_hi(size_t(N), 0.0);
    init_grid_bwd_acc<UP>(R, G12g, w12_hi, APS, APN, empty_sm);

    for (int i = 0; i < N; ++i) {
        const size_t si = size_t(i);
        const bool c1 = (R.c1s[si] == r), c2 = (R.c2s[si] == r);
        double s0 = 0.0;
        if (c1) s0 = d_add<DN>(s0, w1_lo[si]);
        if (c2) s0 = d_add<DN>(s0, w2_lo[si]);
        if (c1 && c2) s0 = d_sub<DN>(s0, w12_hi[si]);
        loc[0][si] = clamp0<RIG>(d_sub<UP>(loc[0][si], clamp0<RIG>(s0)));
        if (c2) {
            const double s1 = c1 ? clamp0<RIG>(d_sub<DN>(w2_lo[si], w2_b_hi[si])) : w2_lo[si];
            loc[1][si] = clamp0<RIG>(d_sub<UP>(loc[1][si], s1));
        }
        if (c1) {
            const double s2 = c2 ? clamp0<RIG>(d_sub<DN>(w1_lo[si], w1_b_hi[si])) : w1_lo[si];
            loc[2][si] = clamp0<RIG>(d_sub<UP>(loc[2][si], s2));
        }
        if (c1 && !c2) loc[3][si] = clamp0<RIG>(d_sub<UP>(loc[3][si], w1_lo[si]));
        if (c2 && !c1) loc[3][si] = clamp0<RIG>(d_sub<UP>(loc[3][si], w2_lo[si]));
        for (int t = 0; t < 4; ++t) xout[t][si] = d_add<UP>(xout[t][si], loc[t][si]);
    }
}

// Nonnegative 2D sweep for auto_14-based terms (forward), routing to out_r[0..2] (t'=0).
// skip_fn(sS, sN) -> true to skip pair; gap_fn(sS, rp, bL) -> true to also emit to rp != rS.
template <bool RIG, typename SkipFn, typename GapFn>
void sweep_14_fwd(const Ring& R, const Params& P, int rS, const Vec& vin,
                  const Auto& AS, const Auto& AN, const SiteMod& sm,
                  bool emit_gap, SkipFn skip_fn, GapFn gap_fn,
                  Vec out0[3], int req_eL_col = -1) {
    constexpr int UP = RIG ? 1 : 0;
    const int N = R.N, Lx = P.Lx;
    const double q = P.q, q2u = P.q2<UP>();
    const uint32_t mall = R.mask_all();
    Grid G(AS.ns, AN.ns, N);
    init_grid_fwd<UP>(R, G, vin, AS, AN, sm);
    for (int n = 1; n <= Lx - 1; ++n) {
        step_grid_col_fwd<UP>(R, G, AS, AN, n, q, q2u, mall, sm);
    }
    const uint32_t mk0 = ((req_eL_col >= 0)
        ? R.mask_col_pure(Lx, req_eL_col, true, true, req_eL_col == 0, req_eL_col == 0)
        : mall) & ~sm.forb[Lx];
    const uint32_t fc = sm.force[Lx];
    Vec tmp(size_t(N), 0.0);
    for (int s = 0; s < AS.ns; ++s) {
        bool anyS = false, aS1 = false;
        for (int m = 0; m < 4; ++m) {
            if (AS.fin[s][0][m] > 0.0) anyS = true;
            if (AS.fin[s][1][m] > 0.0) { anyS = true; aS1 = true; }
        }
        if (!anyS) continue;
        for (int t = 0; t < AN.ns; ++t) {
            if (skip_fn(s, t)) continue;
            const int k = G.id(s, t);
            if (!G.act[size_t(k)]) continue;
            bool anyN = false, aN1 = false;
            for (int m = 0; m < 4; ++m) {
                if (AN.fin[t][0][m] > 0.0) anyN = true;
                if (AN.fin[t][1][m] > 0.0) { anyN = true; aN1 = true; }
            }
            if (!anyN) continue;
            uint32_t mk = mk0;
            if (!aS1) mk &= ~1u;
            if (!aN1) mk &= ~(1u << R.h);
            tmp = G.buf[size_t(k)];
            R.col_fwd<UP>(tmp.data(), q, q2u, mk);
            if (fc) apply_force(R, tmp.data(), fc);
            for (int i = 0; i < N; ++i) {
                const size_t si = size_t(i);
                const int bL = R.b0[si];
                const int mj = R.maj[si];
                const double ws = AS.fin[s][bL][mj];
                const double wn = AN.fin[t][R.bh[si]][mj];
                if (ws == 0.0 || wn == 0.0) continue;
                const double val = d_mul<UP>(tmp[si], d_mul<UP>(ws, wn));
                out0[rS][si] = d_add<UP>(out0[rS][si], val);
                if (emit_gap) {
                    for (int d = 1; d <= 2; ++d) {
                        const int rp = (rS + d) % 3;
                        if (gap_fn(s, rp, bL)) {
                            out0[rp][si] = d_add<UP>(out0[rp][si], d_mul<UP>(val, P.inv_alpha[d]));
                        }
                    }
                }
            }
        }
    }
}

// Exact transpose of sweep_14_fwd (accumulates into xsum, sm=empty, req_eL_col=-1).
template <bool RIG, typename SkipFn, typename GapFn>
void sweep_14_bwd_acc(const Ring& R, const Params& P, int rS, const Vec y0[3],
                      const Auto& AS, const Auto& AN,
                      SkipFn skip_fn, GapFn gap_fn, Vec& xsum) {
    constexpr int UP = RIG ? 1 : 0;
    const int N = R.N, Lx = P.Lx;
    const double q = P.q, q2u = P.q2<UP>();
    const uint32_t mall = R.mask_all();
    SiteMod empty_sm; empty_sm.clear();
    Grid G(AS.ns, AN.ns, N);
    for (int s = 0; s < AS.ns; ++s) {
        bool anyS = false, aS1 = false;
        for (int m = 0; m < 4; ++m) {
            if (AS.fin[s][0][m] > 0.0) anyS = true;
            if (AS.fin[s][1][m] > 0.0) { anyS = true; aS1 = true; }
        }
        if (!anyS) continue;
        for (int t = 0; t < AN.ns; ++t) {
            if (skip_fn(s, t)) continue;
            bool anyN = false, aN1 = false;
            for (int m = 0; m < 4; ++m) {
                if (AN.fin[t][0][m] > 0.0) anyN = true;
                if (AN.fin[t][1][m] > 0.0) { anyN = true; aN1 = true; }
            }
            if (!anyN) continue;
            uint32_t mk = mall;
            if (!aS1) mk &= ~1u;
            if (!aN1) mk &= ~(1u << R.h);
            double* dst = G.ensure(G.id(s, t));
            for (int i = 0; i < N; ++i) {
                const size_t si = size_t(i);
                const int bL = R.b0[si];
                const int mj = R.maj[si];
                const double ws = AS.fin[s][bL][mj];
                const double wn = AN.fin[t][R.bh[si]][mj];
                if (ws == 0.0 || wn == 0.0) continue;
                double yv = y0[rS][si];
                for (int d = 1; d <= 2; ++d) {
                    const int rp = (rS + d) % 3;
                    if (gap_fn(s, rp, bL)) {
                        yv = d_add<UP>(yv, d_mul<UP>(y0[rp][si], P.inv_alpha[d]));
                    }
                }
                dst[i] = d_mul<UP>(yv, d_mul<UP>(ws, wn));
            }
            R.col_bwd<UP>(dst, q, q2u, mk);
        }
    }
    for (int n = Lx - 1; n >= 1; --n) {
        step_grid_col_bwd<UP>(R, G, AS, AN, n, q, q2u, mall, empty_sm);
    }
    init_grid_bwd_acc<UP>(R, G, xsum, AS, AN, empty_sm);
}

// Prebuilt automata for a Params object (built under FE_UPWARD).
struct AutoBank {
    Auto fAS[3][3], fAN[3][3];
    Auto fPS[3][3], fPN[3][3];
    Auto kwS[3][3], kwN[3][3];
    Auto kwS_c1[3][3], kwN_c1[3][3];
    Auto a14S[3], a14N[3], a14S_kw[3], a14N_kw[3];

    void build(const Params& P) {
        rig::assert_round_up();
        for (int rS = 0; rS < 3; ++rS) {
            for (int r = 0; r < 3; ++r) {
                fAS[rS][r] = build_fA(P.swS[rS], r, P.Lx);
                fAN[rS][r] = build_fA(P.swN[rS], r, P.Lx);
                fPS[rS][r] = build_fP(P.swS[rS], r, P.Lx);
                fPN[rS][r] = build_fP(P.swN[rS], r, P.Lx);
                kwS[rS][r] = build_fP_kw(P.swS[rS], r, P.Lx, false);
                kwN[rS][r] = build_fP_kw(P.swN[rS], r, P.Lx, false);
                kwS_c1[rS][r] = build_fP_kw(P.swS[rS], r, P.Lx, true);
                kwN_c1[rS][r] = build_fP_kw(P.swN[rS], r, P.Lx, true);
            }
            a14S[rS] = build_14(P.swS[rS], P.Lx, false);
            a14N[rS] = build_14(P.swN[rS], P.Lx, false);
            a14S_kw[rS] = build_14(P.swS[rS], P.Lx, true);
            a14N_kw[rS] = build_14(P.swN[rS], P.Lx, true);
        }
    }
};

// Deterministic parallel runner over n_tasks independent jobs.
// Each worker thread immediately calls rig::set_round_up() (or set_round_nearest() when !RIG).
template <bool RIG>
void run_tasks(int n_threads, int n_tasks, const std::function<void(int)>& fn) {
    if (n_threads <= 1 || n_tasks <= 1) {
        for (int i = 0; i < n_tasks; ++i) fn(i);
        return;
    }
    const int nt = std::min(n_threads, n_tasks);
    std::atomic<int> next_idx(0);
    std::vector<std::thread> ths;
    ths.reserve(size_t(nt));
    for (int tid = 0; tid < nt; ++tid) {
        ths.emplace_back([&next_idx, n_tasks, &fn]() {
            rig::set_round_up();
            if constexpr (!RIG) {
                rig::NearestGuard ng;
                for (;;) {
                    const int i = next_idx.fetch_add(1, std::memory_order_relaxed);
                    if (i >= n_tasks) break;
                    fn(i);
                }
            } else {
                for (;;) {
                    const int i = next_idx.fetch_add(1, std::memory_order_relaxed);
                    if (i >= n_tasks) break;
                    fn(i);
                }
                rig::assert_round_up();
            }
        });
    }
    for (auto& th : ths) th.join();
}

// Apply Q_hat forward: out = Q_hat(in) (scaled by invD2_hi).
// 100% deterministic across n_threads (each rS writes to part[rS], reduced in order 0,1,2).
template <bool RIG>
void apply_Q_fwd(const Ring& R, const Params& P, const AutoBank& AB,
                 const State12& in, State12& out, int n_threads) {
    constexpr int UP = RIG ? 1 : 0;
    const int N = R.N;
    State12 part[3];
    for (int rS = 0; rS < 3; ++rS) part[rS].init(N);
    run_tasks<RIG>(n_threads, 3, [&](int rS) {
        SiteMod empty_sm; empty_sm.clear();
        Vec vsum(size_t(N), 0.0);
        for (int i = 0; i < N; ++i) {
            const size_t si = size_t(i);
            vsum[si] = d_add<UP>(d_add<UP>(in.v[rS][0][si], in.v[rS][1][si]),
                                 d_add<UP>(in.v[rS][2][si], in.v[rS][3][si]));
        }
        // Skip completely zero rS slot (exact!)
        bool any = false;
        for (int i = 0; i < N; ++i) if (vsum[size_t(i)] > 0.0) { any = true; break; }
        if (!any) return;

        // 1. Case 1(r) for r = 0, 1, 2
        for (int r = 0; r < 3; ++r) {
            Vec co[4];
            case1_fwd<RIG>(R, P, r, in.v[rS], AB.fAS[rS][r], AB.fAN[rS][r],
                           empty_sm, true, &AB.fPS[rS][r], &AB.fPN[rS][r], co);
            for (int t = 0; t < 4; ++t) {
                vec_add_scaled<RIG>(part[rS].v[rS][t], co[t], 1.0);
                if (r != rS) {
                    const int d = (r - rS + 3) % 3;
                    vec_add_scaled<RIG>(part[rS].v[r][t], co[t], P.inv_alpha[d]);
                }
            }
        }
        // 2. auto_14 x auto_14 (excluding E_r x E_r)
        Vec out0[3] = {Vec(size_t(N), 0.0), Vec(size_t(N), 0.0), Vec(size_t(N), 0.0)};
        sweep_14_fwd<RIG>(R, P, rS, vsum, AB.a14S[rS], AB.a14N[rS], empty_sm, true,
                          [](int s, int t) { int es = s14_E(s); return es >= 0 && es == s14_E(t); },
                          [](int s, int rp, int bL) { return s14_gap(s, rp, bL); },
                          out0);
        // 3. Excess K_W corrections outside E_r x E_r:
        //    With u_S = min(f_S, a14S), f_S * f_N <= a14S * a14N + dS * f_N + u_S * dN.
        //    Split dS(r) into N not in E_r (kwS x a14N_kw) and N in E_r (kwS_c1 x fAN[r]);
        //    split dN(r) into S not in E_r (a14S x kwN) and S in E_r (fAS[r] x kwN_c1).
        for (int r = 0; r < 3; ++r) {
            sweep_14_fwd<RIG>(R, P, rS, vsum, AB.kwS[rS][r], AB.a14N_kw[rS], empty_sm, true,
                              [r](int, int t) { return s14_E(t) == r; },
                              [r](int, int rp, int) { return rp == r; },
                              out0);
            sweep_14_fwd<RIG>(R, P, rS, vsum, AB.kwS_c1[rS][r], AB.fAN[rS][r], empty_sm, true,
                              [](int, int) { return false; },
                              [r](int, int rp, int) { return rp == r; },
                              out0);
            sweep_14_fwd<RIG>(R, P, rS, vsum, AB.a14S[rS], AB.kwN[rS][r], empty_sm, true,
                              [r](int s, int) { return s14_E(s) == r; },
                              [](int s, int rp, int bL) { return s14_gap(s, rp, bL); },
                              out0);
            sweep_14_fwd<RIG>(R, P, rS, vsum, AB.fAS[rS][r], AB.kwN_c1[rS][r], empty_sm, true,
                              [](int, int) { return false; },
                              [r](int, int rp, int) { return rp == r; },
                              out0);
        }
        for (int rp = 0; rp < 3; ++rp) {
            vec_add_scaled<RIG>(part[rS].v[rp][0], out0[rp], 1.0);
        }
    });
    out.init(N);
    for (int rp = 0; rp < 3; ++rp) {
        for (int t = 0; t < 4; ++t) {
            for (int rS = 0; rS < 3; ++rS) {
                vec_add_scaled<RIG>(out.v[rp][t], part[rS].v[rp][t], 1.0);
            }
            for (int i = 0; i < N; ++i) {
                out.v[rp][t][size_t(i)] = d_mul<UP>(out.v[rp][t][size_t(i)], P.invD2_hi);
            }
        }
    }
}

// Exact transpose of apply_Q_fwd: out = Q_hat^T(yin).
template <bool RIG>
void apply_Q_bwd(const Ring& R, const Params& P, const AutoBank& AB,
                 const State12& yin, State12& out, int n_threads) {
    constexpr int UP = RIG ? 1 : 0;
    const int N = R.N;
    out.init(N);
    run_tasks<RIG>(n_threads, 3, [&](int rS) {
        // 1. Case 1(r) transpose
        for (int r = 0; r < 3; ++r) {
            Vec yr[4];
            for (int t = 0; t < 4; ++t) {
                yr[t] = yin.v[rS][t];
                if (r != rS) {
                    const int d = (r - rS + 3) % 3;
                    vec_add_scaled<RIG>(yr[t], yin.v[r][t], P.inv_alpha[d]);
                }
            }
            case1_bwd_acc<RIG>(R, P, r, yr, AB.fAS[rS][r], AB.fAN[rS][r],
                               AB.fPS[rS][r], AB.fPN[rS][r], out.v[rS]);
        }
        // 2 & 3. auto_14 and K_W corrections transpose
        Vec y0[3] = {yin.v[0][0], yin.v[1][0], yin.v[2][0]};
        Vec xsum(size_t(N), 0.0);
        sweep_14_bwd_acc<RIG>(R, P, rS, y0, AB.a14S[rS], AB.a14N[rS],
                              [](int s, int t) { int es = s14_E(s); return es >= 0 && es == s14_E(t); },
                              [](int s, int rp, int bL) { return s14_gap(s, rp, bL); },
                              xsum);
        for (int r = 0; r < 3; ++r) {
            sweep_14_bwd_acc<RIG>(R, P, rS, y0, AB.kwS[rS][r], AB.a14N_kw[rS],
                                  [r](int, int t) { return s14_E(t) == r; },
                                  [r](int, int rp, int) { return rp == r; },
                                  xsum);
            sweep_14_bwd_acc<RIG>(R, P, rS, y0, AB.kwS_c1[rS][r], AB.fAN[rS][r],
                                  [](int, int) { return false; },
                                  [r](int, int rp, int) { return rp == r; },
                                  xsum);
            sweep_14_bwd_acc<RIG>(R, P, rS, y0, AB.a14S[rS], AB.kwN[rS][r],
                                  [r](int s, int) { return s14_E(s) == r; },
                                  [](int s, int rp, int bL) { return s14_gap(s, rp, bL); },
                                  xsum);
            sweep_14_bwd_acc<RIG>(R, P, rS, y0, AB.fAS[rS][r], AB.kwN_c1[rS][r],
                                  [](int, int) { return false; },
                                  [r](int, int rp, int) { return rp == r; },
                                  xsum);
        }
        for (int t = 0; t < 4; ++t) {
            vec_add_scaled<RIG>(out.v[rS][t], xsum, 1.0);
            for (int i = 0; i < N; ++i) {
                out.v[rS][t][size_t(i)] = d_mul<UP>(out.v[rS][t][size_t(i)], P.invD2_hi);
            }
        }
    });
}

// Helper for parent block Q_par when parent edge is constrained by AP (color rp,
// either in E_{rp} [in_E=true] or pure subset T_{rp} [in_E=false, also pass AP_cr1]).
// Computes BOTH out_ng (emit_gap=false, for m=0 from_S) and out_g (emit_gap=true)!
// For P_CD / P_CDC, pass optional forbid-masks for copy 1 and copy 2 (inclusion-exclusion).
// For P_R34, set req_r34 = true (requires c1s_W != rp || c1s_E != rp in both copies).
template <bool RIG>
void apply_par_colored_raw(const Ring& R, const Params& P, const AutoBank& AB,
                           bool from_S, int rp, const Auto& AP, const Auto* AP_cr1,
                           const SiteMod& sm, bool use_case1,
                           const State12& in, State12& out_ng, State12& out_g,
                           int req_c1_e, int req_c2_e, int dir_sign) {
    // Note: dir_sign is unused; for inclusion-exclusion in P_CD/P_CDC/P_R34 we
    // call a dedicated lower/upper wrapper below.
    (void)req_c1_e; (void)req_c2_e; (void)dir_sign;
    constexpr int UP = RIG ? 1 : 0;
    const int N = R.N;
    out_ng.init(N);
    out_g.init(N);
    for (int rS = 0; rS < 3; ++rS) {
        Vec vsum(size_t(N), 0.0);
        for (int i = 0; i < N; ++i) {
            const size_t si = size_t(i);
            vsum[si] = d_add<UP>(d_add<UP>(in.v[rS][0][si], in.v[rS][1][si]),
                                 d_add<UP>(in.v[rS][2][si], in.v[rS][3][si]));
        }
        bool any = false;
        for (int i = 0; i < N; ++i) if (vsum[size_t(i)] > 0.0) { any = true; break; }
        if (!any) continue;

        if (use_case1) {
            Vec co[4];
            if (from_S) {
                case1_fwd<RIG>(R, P, rp, in.v[rS], AP, AB.fAN[rS][rp], sm, false, nullptr, nullptr, co);
            } else {
                case1_fwd<RIG>(R, P, rp, in.v[rS], AB.fAS[rS][rp], AP, sm, false, nullptr, nullptr, co);
            }
            for (int t = 0; t < 4; ++t) {
                vec_add_scaled<RIG>(out_ng.v[rS][t], co[t], 1.0);
                vec_add_scaled<RIG>(out_g.v[rS][t], co[t], 1.0);
                if (rp != rS) {
                    const int d = (rp - rS + 3) % 3;
                    vec_add_scaled<RIG>(out_g.v[rp][t], co[t], P.inv_alpha[d]);
                }
            }
        }
        Vec o0[3] = {Vec(size_t(N), 0.0), Vec(size_t(N), 0.0), Vec(size_t(N), 0.0)};
        if (from_S) {
            sweep_14_fwd<RIG>(R, P, rS, vsum, AP, AB.a14N[rS], sm, true,
                              [rp, use_case1](int, int t) { return use_case1 && s14_E(t) == rp; },
                              [rp](int, int r2, int) { return r2 == rp; }, o0);
            for (int r = 0; r < 3; ++r) {
                const Auto& kw = (use_case1 && r == rp) ? AB.kwN_c1[rS][r] : AB.kwN[rS][r];
                sweep_14_fwd<RIG>(R, P, rS, vsum, AP, kw, sm, true,
                                  [](int, int) { return false; },
                                  [rp](int, int r2, int) { return r2 == rp; }, o0);
            }
            if (AP_cr1) {
                sweep_14_fwd<RIG>(R, P, rS, vsum, *AP_cr1, AB.fAN[rS][rp], sm, true,
                                  [](int, int) { return false; },
                                  [rp](int, int r2, int) { return r2 == rp; }, o0);
            }
        } else {
            sweep_14_fwd<RIG>(R, P, rS, vsum, AB.a14S[rS], AP, sm, true,
                              [rp, use_case1](int s, int) { return use_case1 && s14_E(s) == rp; },
                              [](int s, int r2, int bL) { return s14_gap(s, r2, bL); }, o0);
            for (int r = 0; r < 3; ++r) {
                const Auto& kw = (use_case1 && r == rp) ? AB.kwS_c1[rS][r] : AB.kwS[rS][r];
                sweep_14_fwd<RIG>(R, P, rS, vsum, kw, AP, sm, true,
                                  [](int, int) { return false; },
                                  [r](int, int r2, int) { return r2 == r; }, o0);
            }
            if (AP_cr1) {
                sweep_14_fwd<RIG>(R, P, rS, vsum, AB.fAS[rS][rp], *AP_cr1, sm, true,
                                  [](int, int) { return false; },
                                  [rp](int, int r2, int) { return r2 == rp; }, o0);
            }
        }
        vec_add_scaled<RIG>(out_ng.v[rS][0], o0[rS], 1.0);
        for (int r2 = 0; r2 < 3; ++r2) vec_add_scaled<RIG>(out_g.v[r2][0], o0[r2], 1.0);
    }
    for (int r = 0; r < 3; ++r) {
        for (int t = 0; t < 4; ++t) {
            for (int i = 0; i < N; ++i) {
                out_ng.v[r][t][size_t(i)] = d_mul<UP>(out_ng.v[r][t][size_t(i)], P.invD2_hi);
                out_g.v[r][t][size_t(i)] = d_mul<UP>(out_g.v[r][t][size_t(i)], P.invD2_hi);
            }
        }
    }
}

// Parent block for P_CD and P_CDC:
// For P_CD(rp, j), copy 1 has a blocker in B_list (size 2 or 3) AND copy 2 has a blocker in B_list!
// Because |B_list| <= 3, by union bound over (b1, b2) in B_list x B_list (4 or 9 pairs!),
// we just FORCE b1 in copy 1 AND b2 in copy 2 and SUM!
//   - For P_CD (2 adjacent sites (1, j-1) and (1, j)): they are ADJACENT, so MUTUALLY EXCLUSIVE
//     -> the 4-pair sum is 100% EXACT (ZERO overcount, ZERO subtraction, ZERO DIR=-1!!)!
//   - For P_CDC (3 sites: (1,0), (1,Lx-1), (1,Lx)): 9-pair sum is a union bound (exact up to
//     1e-6 since (1,0) and (1,Lx) are 15 sites apart, and ZERO subtraction!!)!
template <bool RIG>
void apply_par_cd(const Ring& R, const Params& P, const AutoBank& AB,
                  bool from_S, int rp, const std::vector<std::pair<int, int>>& blks,
                  const State12& in, State12& out_ng, State12& out_g) {
    const int N = R.N;
    out_ng.init(N);
    out_g.init(N);
    const SideW& swP = from_S ? P.swS[0] : P.swN[0]; // KW_pure/KE_pure independent of r_S!
    Auto AP, AP_cr1;
    {
        // build_par_pure does no arithmetic, only copies KW_pure/KE_pure.
        AP = build_par_pure(swP, rp, P.Lx, 0);
        AP_cr1 = build_par_pure(swP, rp, P.Lx, 1);
    }
    State12 tng, tg;
    for (const auto& b1 : blks) {
        for (const auto& b2 : blks) {
            SiteMod sm; sm.clear();
            sm.add_force(b1.second, b1.first);         // copy 1: bit m
            sm.add_force(b2.second, R.B - b2.first);   // copy 2: bit B - m
            apply_par_colored_raw<RIG>(R, P, AB, from_S, rp, AP, &AP_cr1, sm, true,
                                       in, tng, tg, 0, 0, 0);
            for (int r = 0; r < 3; ++r) {
                for (int t = 0; t < 4; ++t) {
                    vec_add_scaled<RIG>(out_ng.v[r][t], tng.v[r][t], 1.0);
                    vec_add_scaled<RIG>(out_g.v[r][t], tg.v[r][t], 1.0);
                }
            }
        }
    }
}

// Parent block for P_R34(rp, side) and P_R3D(rp, side):
// parent-side horizontal edge h_w is subset T_rp (no vertical child on h_w),
// and the vertical edge at the triggering corner (side=0: W, side=1: E) is
// NOT rp-pure in BOTH copies (c1s != rp && c2s != rp).
template <bool RIG>
void apply_par_r34(const Ring& R, const Params& P, const AutoBank& AB,
                   bool from_S, int rp, int side,
                   const State12& in, State12& out_ng, State12& out_g) {
    const int N = R.N;
    const SideW& swP = from_S ? P.swS[0] : P.swN[0];
    Auto AP = build_par_pure(swP, rp, P.Lx, 0);
    Auto AP_cr1 = build_par_pure(swP, rp, P.Lx, 1);
    SiteMod empty_sm; empty_sm.clear();
    if (side == 0) {
        State12 inp = in;
        for (int r = 0; r < 3; ++r) {
            for (int t = 0; t < 4; ++t) {
                for (int i = 0; i < N; ++i) {
                    if (R.c1s[size_t(i)] == rp || R.c2s[size_t(i)] == rp) {
                        inp.v[r][t][size_t(i)] = 0.0;
                    }
                }
            }
        }
        apply_par_colored_raw<RIG>(R, P, AB, from_S, rp, AP, &AP_cr1, empty_sm, true,
                                   inp, out_ng, out_g, 0, 0, 0);
    } else {
        apply_par_colored_raw<RIG>(R, P, AB, from_S, rp, AP, &AP_cr1, empty_sm, true,
                                   in, out_ng, out_g, 0, 0, 0);
        for (int r = 0; r < 3; ++r) {
            for (int t = 0; t < 4; ++t) {
                for (int i = 0; i < N; ++i) {
                    if (R.c1s[size_t(i)] == rp || R.c2s[size_t(i)] == rp) {
                        out_ng.v[r][t][size_t(i)] = 0.0;
                        out_g.v[r][t][size_t(i)] = 0.0;
                    }
                }
            }
        }
    }
}

// Parent block for P_B2(rL): routes everything conservatively to t'=0 (zero subtraction!).
template <bool RIG>
void apply_par_b2(const Ring& R, const Params& P, const AutoBank& AB,
                  bool from_S, int rL,
                  const State12& in, State12& out_ng, State12& out_g) {
    constexpr int UP = RIG ? 1 : 0;
    const int N = R.N;
    out_ng.init(N);
    out_g.init(N);
    SiteMod empty_sm; empty_sm.clear();
    Auto AB2[2] = {build_par_b2(rL, 0, P.Lx), build_par_b2(rL, 1, P.Lx)};
    for (int rS = 0; rS < 3; ++rS) {
        Vec vsum(size_t(N), 0.0);
        for (int i = 0; i < N; ++i) {
            const size_t si = size_t(i);
            vsum[si] = d_add<UP>(d_add<UP>(in.v[rS][0][si], in.v[rS][1][si]),
                                 d_add<UP>(in.v[rS][2][si], in.v[rS][3][si]));
        }
        bool any = false;
        for (int i = 0; i < N; ++i) if (vsum[size_t(i)] > 0.0) { any = true; break; }
        if (!any) continue;
        Vec o0[3] = {Vec(size_t(N), 0.0), Vec(size_t(N), 0.0), Vec(size_t(N), 0.0)};
        for (int b0f = 0; b0f < 2; ++b0f) {
            bool any_b = false;
            const auto& bv = from_S ? R.b0 : R.bh;
            for (int i = 0; i < N; ++i) {
                if (bv[size_t(i)] == b0f && vsum[size_t(i)] > 0.0) { any_b = true; break; }
            }
            if (!any_b) continue;
            if (from_S) {
                sweep_14_fwd<RIG>(R, P, rS, vsum, AB2[b0f], AB.a14N[rS], empty_sm, true,
                                  [](int, int) { return false; },
                                  [](int s, int rp, int bL) { return s14_gap(s, rp, bL); }, o0);
                for (int r = 0; r < 3; ++r) {
                    sweep_14_fwd<RIG>(R, P, rS, vsum, AB2[b0f], AB.kwN[rS][r], empty_sm, true,
                                      [](int, int) { return false; },
                                      [](int s, int rp, int bL) { return s14_gap(s, rp, bL); }, o0);
                }
            } else {
                sweep_14_fwd<RIG>(R, P, rS, vsum, AB.a14S[rS], AB2[b0f], empty_sm, true,
                                  [](int, int) { return false; },
                                  [](int s, int rp, int bL) { return s14_gap(s, rp, bL); }, o0);
                for (int r = 0; r < 3; ++r) {
                    sweep_14_fwd<RIG>(R, P, rS, vsum, AB.kwS[rS][r], AB2[b0f], empty_sm, true,
                                      [](int, int) { return false; },
                                      [r](int, int rp, int) { return rp == r; }, o0);
                }
            }
        }
        vec_add_scaled<RIG>(out_ng.v[rS][0], o0[rS], 1.0);
        for (int r2 = 0; r2 < 3; ++r2) vec_add_scaled<RIG>(out_g.v[r2][0], o0[r2], 1.0);
    }
    for (int r = 0; r < 3; ++r) {
        for (int i = 0; i < N; ++i) {
            out_ng.v[r][0][size_t(i)] = d_mul<UP>(out_ng.v[r][0][size_t(i)], P.invD2_hi);
            out_g.v[r][0][size_t(i)] = d_mul<UP>(out_g.v[r][0][size_t(i)], P.invD2_hi);
        }
    }
}

// Parent block for P_R2A (both S and N can carry children):
//   from_S: pt = (1, Lx-1) in both copies, and (cls(S) == 0 || H(S, 0) || e_E subset T_0).
//   from_N: pt = (h-1, 1) in both copies, and (cls(N) == 0 || H(N, 0) || e_W subset T_0).
// Branch A covers cls(h_w) == 0 || H(h_w, 0) via fAS/fAN[rS][0] x (a14 + kw).
// Branch B covers the complement (both copies have v_w subset T_0 since h_w is shared)
// via a14 x a14 (skipping h_w states {1, 7, 10}) plus excess kw. Both route to t' = 0.
template <bool RIG>
void apply_par_r2a(const Ring& R, const Params& P, const AutoBank& AB,
                   bool from_S, const State12& in, State12& out_g) {
    constexpr int UP = RIG ? 1 : 0;
    const int N = R.N;
    out_g.init(N);
    SiteMod sm; sm.clear();
    const int pm = from_S ? 1 : (R.h - 1);
    const int pn = from_S ? (P.Lx - 1) : 1;
    sm.add_force(pn, pm);
    sm.add_force(pn, R.B - pm);

    for (int rS = 0; rS < 3; ++rS) {
        Vec vsum(size_t(N), 0.0);
        for (int i = 0; i < N; ++i) {
            const size_t si = size_t(i);
            vsum[si] = d_add<UP>(d_add<UP>(in.v[rS][0][si], in.v[rS][1][si]),
                                 d_add<UP>(in.v[rS][2][si], in.v[rS][3][si]));
        }
        bool any = false;
        for (int i = 0; i < N; ++i) if (vsum[size_t(i)] > 0.0) { any = true; break; }
        if (!any) continue;
        // Branch A: cls(h_w) == 0 or H(h_w, 0) (covered by fAS/fAN[rS][0], routed to t'=0).
        Vec o0[3] = {Vec(size_t(N), 0.0), Vec(size_t(N), 0.0), Vec(size_t(N), 0.0)};
        if (from_S) {
            sweep_14_fwd<RIG>(R, P, rS, vsum, AB.fAS[rS][0], AB.a14N[rS], sm, true,
                              [](int, int) { return false; },
                              [](int, int rp, int) { return rp == 0; }, o0);
            for (int r = 0; r < 3; ++r) {
                sweep_14_fwd<RIG>(R, P, rS, vsum, AB.fAS[rS][0], AB.kwN[rS][r], sm, true,
                                  [](int, int) { return false; },
                                  [](int, int rp, int) { return rp == 0; }, o0);
            }
            // Branch B: e_E subset T_0 (in both copies; if neither cls(h_w) == 0 nor H(h_w, 0),
            // both copies must have e_E 0-pure since h_w is shared; skip s in {1, 7, 10}
            // which are already covered by Branch A).
            sweep_14_fwd<RIG>(R, P, rS, vsum, AB.a14S[rS], AB.a14N[rS], sm, true,
                              [](int s, int) { return s == 1 || s == 7 || s == 10; },
                              [](int s, int rp, int bL) { return s14_gap(s, rp, bL); }, o0, 0);
            for (int r = 0; r < 3; ++r) {
                sweep_14_fwd<RIG>(R, P, rS, vsum, AB.kwS[rS][r], AB.a14N_kw[rS], sm, true,
                                  [](int, int) { return false; },
                                  [r](int, int rp, int) { return rp == r; }, o0, 0);
                sweep_14_fwd<RIG>(R, P, rS, vsum, AB.a14S[rS], AB.kwN[rS][r], sm, true,
                                  [](int s, int) { return s == 1 || s == 7 || s == 10; },
                                  [](int s, int rp, int bL) { return s14_gap(s, rp, bL); }, o0, 0);
            }
        } else {
            sweep_14_fwd<RIG>(R, P, rS, vsum, AB.a14S[rS], AB.fAN[rS][0], sm, true,
                              [](int, int) { return false; },
                              [](int s, int rp, int bL) { return s14_gap(s, rp, bL); }, o0);
            for (int r = 0; r < 3; ++r) {
                sweep_14_fwd<RIG>(R, P, rS, vsum, AB.kwS[rS][r], AB.fAN[rS][0], sm, true,
                                  [](int, int) { return false; },
                                  [r](int, int rp, int) { return rp == r; }, o0);
            }
            Vec v0 = vsum;
            for (int i = 0; i < N; ++i) {
                const uint32_t s = R.st[size_t(i)];
                bool ok = true;
                for (int m = 0; m <= R.h; ++m) if (((s >> m) & 1u) && col_of(m, 0) != 0) ok = false;
                for (int m = 1; m < R.h; ++m) if (((s >> (R.B - m)) & 1u) && col_of(m, 0) != 0) ok = false;
                if (!ok) v0[size_t(i)] = 0.0;
            }
            sweep_14_fwd<RIG>(R, P, rS, v0, AB.a14S[rS], AB.a14N[rS], sm, true,
                              [](int, int t) { return t == 1 || t == 7 || t == 10; },
                              [](int s, int rp, int bL) { return s14_gap(s, rp, bL); }, o0);
            for (int r = 0; r < 3; ++r) {
                sweep_14_fwd<RIG>(R, P, rS, v0, AB.kwS[rS][r], AB.a14N_kw[rS], sm, true,
                                  [](int, int t) { return t == 1 || t == 7 || t == 10; },
                                  [r](int, int rp, int) { return rp == r; }, o0);
                sweep_14_fwd<RIG>(R, P, rS, v0, AB.a14S[rS], AB.kwN[rS][r], sm, true,
                                  [](int, int) { return false; },
                                  [](int s, int rp, int bL) { return s14_gap(s, rp, bL); }, o0);
            }
        }
        for (int r2 = 0; r2 < 3; ++r2) vec_add_scaled<RIG>(out_g.v[r2][0], o0[r2], 1.0);
    }
    for (int r = 0; r < 3; ++r) {
        for (int i = 0; i < N; ++i) {
            out_g.v[r][0][size_t(i)] = d_mul<UP>(out_g.v[r][0][size_t(i)], P.invD2_hi);
        }
    }
}

// Boundary vector v_W(r) or v_E(r) (upper bound, computed under FE_UPWARD).
Vec make_vend(const Ring& R, const Params& P, int r, bool isW) {
    rig::assert_round_up();
    const int h = R.h, B = R.B, N = R.N;
    const int dS = isW ? 2 : 1;
    const int dN = isW ? 1 : 2;
    Vec v(size_t(N), 0.0);
    for (int i = 0; i < N; ++i) {
        const uint32_t s = R.st[size_t(i)];
        bool ok = true;
        int exp_q = 0;
        for (int m = 0; m <= h; ++m) {
            const int b1 = int((s >> m) & 1u);
            const int b2 = (m == 0 || m == h) ? b1 : int((s >> (B - m)) & 1u);
            const bool isr = (col_of(m, 0) == r);
            if ((b1 || b2) && !isr) { ok = false; break; }
            if (isr) {
                const int d = (m == 0) ? dS : ((m == h) ? dN : 3);
                if (!b1) exp_q += d;
                if (!b2) exp_q += d;
            }
        }
        if (ok) {
            v[size_t(i)] = rig::div_up(pow_up(P.q, exp_q), P.den2_lo);
        }
    }
    return v;
}

template <int DIR>
double dot12(const State12& a, const State12& b, int N) {
    double s = 0.0;
    for (int r = 0; r < 3; ++r) {
        for (int t = 0; t < 4; ++t) {
            const double* pa = a.v[r][t].data();
            const double* pb = b.v[r][t].data();
            for (int i = 0; i < N; ++i) {
                s = d_add<DIR>(s, d_mul<DIR>(pa[i], pb[i]));
            }
        }
    }
    return s;
}

template <int DIR>
double dot_slot4(const Vec a[4], const Vec b[4], int N) {
    double s = 0.0;
    for (int t = 0; t < 4; ++t) {
        const double* pa = a[t].data();
        const double* pb = b[t].data();
        for (int i = 0; i < N; ++i) {
            s = d_add<DIR>(s, d_mul<DIR>(pa[i], pb[i]));
        }
    }
    return s;
}

template <int DIR>
double dot_slot_vec(const Vec a[4], const Vec& b, int N) {
    double s = 0.0;
    for (int t = 0; t < 4; ++t) {
        const double* pa = a[t].data();
        const double* pb = b.data();
        for (int i = 0; i < N; ++i) {
            s = d_add<DIR>(s, d_mul<DIR>(pa[i], pb[i]));
        }
    }
    return s;
}

double max12(const State12& a, int N) {
    double mx = 0.0;
    for (int r = 0; r < 3; ++r)
        for (int t = 0; t < 4; ++t)
            for (int i = 0; i < N; ++i)
                if (a.v[r][t][size_t(i)] > mx) mx = a.v[r][t][size_t(i)];
    return mx;
}

// Normalize and floor a heuristic Perron vector (called in FE_TONEAREST).
// For u_L (is_L=true), keep t=1,2,3 zero where c1s/c2s don't support it.
void norm_and_floor(const Ring& R, State12& u, bool is_L, double fl_abs, double fl_rel) {
    const int N = R.N;
    const double mx = max12(u, N);
    if (!(mx > 0.0) || !std::isfinite(mx)) rig::fail("norm_and_floor zero/nonfinite");
    const double inv = 1.0 / mx;
    for (int r = 0; r < 3; ++r) {
        for (int i = 0; i < N; ++i) {
            const size_t si = size_t(i);
            double sm = 0.0;
            for (int t = 0; t < 4; ++t) {
                u.v[r][t][si] *= inv;
                if (u.v[r][t][si] < 0.0) u.v[r][t][si] = 0.0;
                sm += u.v[r][t][si];
            }
            const double fl = std::max(fl_abs, fl_rel * sm);
            for (int t = 0; t < 4; ++t) {
                bool valid = true;
                if (is_L) {
                    if (t == 1 && R.c1s[si] < 0) valid = false;
                    if (t == 2 && R.c2s[si] < 0) valid = false;
                    if (t == 3 && (R.c1s[si] < 0 || R.c1s[si] != R.c2s[si])) valid = false;
                }
                if (valid) {
                    if (u.v[r][t][si] < fl) u.v[r][t][si] = fl;
                } else {
                    u.v[r][t][si] = 0.0;
                }
            }
        }
    }
}

template <bool RIG>
double cw_ratio(const State12& num, const State12& den, int N) {
    double mx = 0.0;
    for (int r = 0; r < 3; ++r) {
        for (int t = 0; t < 4; ++t) {
            for (int i = 0; i < N; ++i) {
                const size_t si = size_t(i);
                const double a = num.v[r][t][si];
                const double b = den.v[r][t][si];
                if constexpr (RIG) {
                    if (!std::isfinite(a) || !std::isfinite(b) || b < 0.0) rig::fail("cw_ratio bad");
                }
                if (a > 0.0) {
                    if (!(b > 0.0)) return std::numeric_limits<double>::infinity();
                    const double q = RIG ? rig::div_up(a, b) : (a / b);
                    if (q > mx) mx = q;
                }
            }
        }
    }
    return mx;
}

void finalize_params(Params& P) {
    rig::assert_round_up();
    P.alpha[0] = 1.0;
    P.inv_alpha[0] = 1.0;
    P.inv_alpha[1] = rig::div_up(1.0, P.alpha[1]);
    P.inv_alpha[2] = rig::div_up(1.0, P.alpha[2]);
    P.B_d = rig::add_up(rig::add_up(1.0, P.alpha[1]), P.alpha[2]);
    P.B_S = 0.0;
    P.B_N = 0.0;
    for (int rS = 0; rS < 3; ++rS) {
        P.swS[rS] = make_side_w(P.X[1], P.bs[1], rS, P.Lx); // S-child enters from_N (1)
        P.swN[rS] = make_side_w(P.X[0], P.bs[0], rS, P.Lx); // N-child enters from_S (0)
        P.B_S = rig::fmax_checked(P.B_S, P.swS[rS].B_sum);
        P.B_N = rig::fmax_checked(P.B_N, P.swN[rS].B_sum);
    }
    const double cS = rig::add_up(1.0, P.bs[1].b_r3d);
    const double cN = rig::add_up(1.0, P.bs[0].b_r3d);
    P.B_cor = rig::mul_up(rig::mul_up(cS, cS), rig::mul_up(cN, cN));
}

// Heuristic beta choice given X and rough (m0, d1_est, z_approx).
// Only uses exact dyadic literals and basic arithmetic; runs in FE_TONEAREST.
BetaSpec choose_beta(const double X[N_PT], double m0, double d1_est, double z_approx, int Lx) {
    const double sc = 25.0 / z_approx;
    const double m = std::max(m0, 0x1p-10);
    const double m_1i = 0.125 * sc * std::sqrt(double(Lx) / 15.0) * (0.75 * m);
    const double m_c = (0.0625 * 0.75) * sc; // ~0.047 * sc
    const double m_2 = 0.03125 * sc;
    const double m_cd = 0.25 * std::sqrt(sc) * (0.75 * m);
    const double m_cdc = 0.75 * m;
    // Keep w_1i, w_c, w_2, w_cd moderate on off-rS phases and domain walls
    // (where a single 0->1 wall can touch Q_r on both S and N across two blocks).
    const double m_dw = std::max(0x1p-7 * sc, 0.5 * d1_est);
    const double r_1i = std::max(m_1i / m, 0.25);
    const double r_c = std::max(m_c / m, 0.25);
    const double r_2 = std::max(m_2 / (m * 1.75), 0.25);
    const double r_cd = std::max(m_cd / m, 0.25);
    auto cl = [](double v, double lo, double hi) { return std::max(lo, std::min(hi, v)); };
    BetaSpec b{};
    b.b_1i = cl(X[P_1I] * r_1i, 0x1p-14, 0.25);
    b.b_1i_off = b.b_1i;
    b.b_c0r = cl(X[P_C0R] * r_c, 0x1p-14, 0.25);
    b.b_c0r_off = cl(0.5 * b.b_c0r, 0x1p-14, 0.25);
    b.b_c1l = cl(X[P_C1L] * r_c, 0x1p-14, 0.25);
    b.b_c1l_off = cl(0.5 * b.b_c1l, 0x1p-14, 0.25);
    b.b_c1r = cl(X[P_C1R] * r_c, 0x1p-14, 0.25);
    b.b_c1r_off = cl(0.5 * b.b_c1r, 0x1p-14, 0.25);
    b.b_c0l = cl(X[P_C0L] * std::max(m_dw / m, 0.25), 0x1p-14, 0.25);
    b.b_2 = cl(X[P_B2] * r_2, 0x1p-14, 0.25);
    b.b_cd = cl(X[P_CD] * r_cd, 0x1p-14, 0.125);
    b.b_cd_off = b.b_cd;
    b.b_cd1 = cl(X[P_CD1] * r_cd, 0x1p-14, 0.125);
    b.b_cd1_off = b.b_cd1;
    b.b_cdc = cl(X[P_CDC] * m_cdc / m, 0x1p-14, 0.125);
    b.b_cdc_off = cl(0.5 * b.b_cdc, 0x1p-14, 0.125);
    b.b_r34 = cl(X[P_R34] * std::max(m_dw / m, 0.25), 0x1p-14, 0.25);
    b.b_r3d = cl(X[P_R3D] * std::max(m_dw / m, 0.25), 0x1p-14, 0.25);
    return b;
}

// Compute F(X) (either heuristic RIG=false or rigorous RIG=true).
// L0 = number of exact left steps (0..L0, tail >= L0+1 uses c_L * rho_L^{l-L0} * u_L).
// M0 = number of exact right steps (0..M0, tail >= M0+1 uses c_R * rho_R^{m-M0} * u_R).
struct EvalRes {
    bool ok_q = false;
    bool ok_all = false;
    double rho_L = 0.0, rho_R = 0.0;
    double q_L = 0.0, q_R = 0.0;
    double c_L[3] = {0.0, 0.0, 0.0};
    double c_R = 0.0;
    double F[2][N_PT] = {};
    double Z_root = 0.0;
    double max_QuL = 0.0;
    // Detailed per-subport sums for cert.txt (only populated when RIG=true).
    struct SubRec {
        int dir, pt, rp, idx; // pt == N_PT denotes ROOT (Z_root)
        double F_val;
        // Raw inner-product upper bounds emitted in acc_row_into order for exact
        // Fraction replay in crosscheck.py (k1_vals is kept empty; nk1 == 0).
        std::vector<double> k1_vals;
        std::vector<double> grid_vals;
    };
    std::vector<SubRec> recs;
};

template <bool RIG>
EvalRes eval_FX(const Ring& R, const Params& P, const AutoBank& AB,
                const State12& u_L, const State12& u_R,
                int L0, int M0, int n_threads, bool fast_cd) {
    constexpr int UP = RIG ? 1 : 0;
    auto sq = [](double x) -> double {
        if constexpr (RIG) return rig::sqrt_up(x);
        else return std::sqrt(std::max(0.0, x));
    };
    auto dv = [](double a, double b) -> double {
        if constexpr (RIG) return rig::div_up(a, b);
        else return a / b;
    };
    const int N = R.N;
    EvalRes res;

    // 1. Collatz-Wielandt for u_L and u_R
    State12 QuL, QtuR;
    apply_Q_fwd<RIG>(R, P, AB, u_L, QuL, n_threads);
    apply_Q_bwd<RIG>(R, P, AB, u_R, QtuR, n_threads);
    res.rho_L = cw_ratio<RIG>(QuL, u_L, N);
    res.rho_R = cw_ratio<RIG>(QtuR, u_R, N);
    res.max_QuL = max12(QuL, N);
    const double B_step = d_mul<UP>(d_mul<UP>(P.B_S, P.B_N), P.B_d);
    const double sB_step = sq(B_step);
    res.q_L = d_mul<UP>(P.lam, d_mul<UP>(sB_step, sq(res.rho_L)));
    res.q_R = d_mul<UP>(P.lam, d_mul<UP>(sB_step, sq(res.rho_R)));
    if (!(res.q_L < 1.0) || !(res.q_R < 1.0) || !std::isfinite(res.q_L) || !std::isfinite(res.q_R)) {
        res.ok_q = false;
        return res;
    }
    res.ok_q = true;

    // 2. Boundary vectors v_W[r], v_E[r], v_E_end
    Vec vW[3], vE[3];
    if constexpr (RIG) {
        for (int r = 0; r < 3; ++r) {
            vW[r] = make_vend(R, P, r, true);
            vE[r] = make_vend(R, P, r, false);
        }
    } else {
        rig::set_round_up();
        for (int r = 0; r < 3; ++r) {
            vW[r] = make_vend(R, P, r, true);
            vE[r] = make_vend(R, P, r, false);
        }
        rig::set_round_nearest();
    }

    // w_L[rW][0..L0]
    std::vector<State12> wL[3];
    for (int rW = 0; rW < 3; ++rW) {
        wL[rW].resize(size_t(L0 + 1));
        wL[rW][0].init(N);
        wL[rW][0].v[rW][0] = vW[rW];
        for (int l = 1; l <= L0; ++l) {
            apply_Q_fwd<RIG>(R, P, AB, wL[rW][size_t(l - 1)], wL[rW][size_t(l)], n_threads);
        }
        res.c_L[rW] = cw_ratio<RIG>(wL[rW][size_t(L0)], u_L, N);
        if (!std::isfinite(res.c_L[rW])) { res.ok_q = false; return res; }
    }

    // w_R[0..M0]: w_R[0] = v_E_end (same on all t=0..3)
    std::vector<State12> wR(size_t(M0 + 1));
    wR[0].init(N);
    for (int rS = 0; rS < 3; ++rS) {
        Vec ve(size_t(N), 0.0);
        for (int d = 0; d < 3; ++d) {
            vec_add_scaled<RIG>(ve, vE[(rS + d) % 3], P.inv_alpha[d]);
        }
        for (int t = 0; t < 4; ++t) wR[0].v[rS][t] = ve;
    }
    for (int m = 1; m <= M0; ++m) {
        apply_Q_bwd<RIG>(R, P, AB, wR[size_t(m - 1)], wR[size_t(m)], n_threads);
    }
    res.c_R = cw_ratio<RIG>(wR[size_t(M0)], u_R, N);
    if (!std::isfinite(res.c_R)) { res.ok_q = false; return res; }

    // Exact per-rE right vectors for m = 0 and (if M0 >= 1) m = 1, removing
    // inv_alpha[d_{k+1}] and one sqrt(B_d) factor by summing r_E in {0,1,2} outside CS.
    State12 wR1_e[3];
    if (M0 >= 1) {
        for (int rE = 0; rE < 3; ++rE) {
            State12 w0; w0.init(N);
            for (int rS = 0; rS < 3; ++rS)
                for (int t = 0; t < 4; ++t)
                    w0.v[rS][t] = vE[rE];
            apply_Q_bwd<RIG>(R, P, AB, w0, wR1_e[rE], n_threads);
        }
    }

    // Precompute scalar factors for summing over (l, m).
    // For a run of length k = l + 1 + m, d_ext has k + 1 entries (d_1..d_{k+1}),
    // with d_k = 0 whenever m == 0 and is_s_vert. We sum outside CS:
    //   - r_E (fixing d_{k+1}) for m == 0 and (if M0 >= 1) m == 1;
    //   - d_1 for l == 0 (all m, incl. m_tail) and for (l == 1, m == 0, is_s_vert).
    // Each remaining d_j inside CS contributes one factor of sqrt(B_d).
    const double r2a_fac = d_mul<UP>(d_add<UP>(1.0, P.X[0][P_R2A]), d_add<UP>(1.0, P.X[1][P_R2A]));
    const double sB_cor = sq(P.B_cor);
    const double sB_d = sq(P.B_d);
    const double lsB = d_mul<UP>(P.lam, sB_step);
    const double lsB_nd = d_mul<UP>(P.lam, sq(d_mul<UP>(P.B_S, P.B_N)));
    auto pow_lsB = [&](int e) {
        double r = 1.0;
        for (int i = 0; i < e; ++i) r = d_mul<UP>(r, lsB);
        return r;
    };
    const double om_qL = RIG ? rig::sub_dn(1.0, res.q_L) : (1.0 - res.q_L);
    const double om_qR = RIG ? rig::sub_dn(1.0, res.q_R) : (1.0 - res.q_R);
    // Tail weight for l >= L0 + 1: sum_{l=L0+1}^inf lsB^l * sqrt(c_L * rho_L^{l-L0})
    //   = lsB^{L0} * sqrt(c_L) * q_L / (1 - q_L).
    double tail_L[3];
    double sum_tail_L = 0.0;
    for (int rW = 0; rW < 3; ++rW) {
        tail_L[rW] = d_mul<UP>(d_mul<UP>(pow_lsB(L0), sq(res.c_L[rW])), dv(res.q_L, om_qL));
        sum_tail_L = d_add<UP>(sum_tail_L, tail_L[rW]);
    }
    const double tail_R = d_mul<UP>(d_mul<UP>(pow_lsB(M0), sq(res.c_R)), dv(res.q_R, om_qR));

    // Build list of subports (dir, pt, rp, idx)
    struct Job { int dir, pt, rp, idx; };
    std::vector<Job> jobs;
    for (int dir = 0; dir < 2; ++dir) {
        for (int r = 0; r < 3; ++r) jobs.push_back({dir, P_1I, r, 0});
        for (int r : {1, 2}) jobs.push_back({dir, P_C0R, r, 0});
        for (int r : {1, 2}) jobs.push_back({dir, P_C0L, r, 0});
        for (int r : {0, 1}) jobs.push_back({dir, P_C1L, r, 0});
        for (int r : {0, 2}) jobs.push_back({dir, P_C1R, r, 0});
        for (int r = 0; r < 3; ++r) jobs.push_back({dir, P_B2, r, 0});
        for (int j = 1; j <= P.Lx - 1; ++j) {
            if (fast_cd && j != 1 && j != 2 && j != 3 &&
                j != P.Lx - 3 && j != P.Lx - 2 && j != P.Lx - 1) continue;
            const int pt_cd = (j == 1 || j == P.Lx - 1) ? P_CD1 : P_CD;
            jobs.push_back({dir, pt_cd, col_of(0, j), j});
        }
        jobs.push_back({dir, P_CDC, 0, 0});
        for (int r = 0; r < 3; ++r) {
            for (int side = 0; side < 2; ++side) {
                jobs.push_back({dir, P_R34, r, side});
            }
        }
        jobs.push_back({dir, P_R2A, 0, 0});
    }
    if constexpr (RIG) {
        jobs.push_back({0, N_PT, 0, 0}); // ROOT (Z_root(lam))
    }

    // For P_R34 jobs, also accumulate the companion P_R3D SubRec in the same run_par pass.
    std::vector<EvalRes::SubRec> jres(jobs.size());
    std::vector<EvalRes::SubRec> jres_r3d(jobs.size());
    run_tasks<RIG>(n_threads, int(jobs.size()), [&](int ji) {
        const Job jb = jobs[size_t(ji)];
        const bool from_S = (jb.dir == 0);
        const bool is_root = (jb.pt == N_PT);
        const bool both_sn = (jb.pt == P_R2A || is_root);
        const bool is_s_vert = (from_S && !both_sn && jb.pt != P_R3D);
        const double B_par = both_sn ? d_mul<UP>(P.B_S, P.B_N) : (from_S ? P.B_N : P.B_S);
        const double pre = d_mul<UP>(d_mul<UP>(P.lam, r2a_fac), d_mul<UP>(sB_cor, sq(B_par)));

        auto run_par = [&](const State12& inp, State12& ong, State12& og) {
            SiteMod empty_sm; empty_sm.clear();
            if (jb.pt == P_1I) {
                Auto AP = build_par_1i(jb.rp, P.Lx);
                apply_par_colored_raw<RIG>(R, P, AB, from_S, jb.rp, AP, nullptr, empty_sm, true, inp, ong, og, 0, 0, 0);
            } else if (jb.pt == P_C0R) {
                Auto AP = build_par_single(jb.rp, P.Lx, P.Lx);
                apply_par_colored_raw<RIG>(R, P, AB, from_S, jb.rp, AP, nullptr, empty_sm, true, inp, ong, og, 0, 0, 0);
            } else if (jb.pt == P_C0L) {
                Auto AP = build_par_single(jb.rp, 0, P.Lx);
                apply_par_colored_raw<RIG>(R, P, AB, from_S, jb.rp, AP, nullptr, empty_sm, true, inp, ong, og, 0, 0, 0);
            } else if (jb.pt == P_C1L) {
                Auto AP = build_par_single(jb.rp, 1, P.Lx);
                apply_par_colored_raw<RIG>(R, P, AB, from_S, jb.rp, AP, nullptr, empty_sm, true, inp, ong, og, 0, 0, 0);
            } else if (jb.pt == P_C1R) {
                Auto AP = build_par_single(jb.rp, P.Lx - 1, P.Lx);
                apply_par_colored_raw<RIG>(R, P, AB, from_S, jb.rp, AP, nullptr, empty_sm, true, inp, ong, og, 0, 0, 0);
            } else if (jb.pt == P_B2) {
                apply_par_b2<RIG>(R, P, AB, from_S, jb.rp, inp, ong, og);
            } else if (jb.pt == P_CD || jb.pt == P_CD1) {
                const int j = jb.idx;
                std::vector<std::pair<int, int>> blks;
                if (from_S) { blks.push_back({1, j - 1}); blks.push_back({1, j}); }
                else { blks.push_back({R.h - 1, j}); blks.push_back({R.h - 1, j + 1}); }
                apply_par_cd<RIG>(R, P, AB, from_S, jb.rp, blks, inp, ong, og);
            } else if (jb.pt == P_CDC) {
                std::vector<std::pair<int, int>> blks;
                if (from_S) { blks = {{1, 0}, {1, P.Lx - 1}, {1, P.Lx}}; }
                else { blks = {{R.h - 1, 0}, {R.h - 1, 1}, {R.h - 1, P.Lx}}; }
                apply_par_cd<RIG>(R, P, AB, from_S, 0, blks, inp, ong, og);
            } else if (jb.pt == P_R34 || jb.pt == P_R3D) {
                apply_par_r34<RIG>(R, P, AB, from_S, jb.rp, jb.idx, inp, ong, og);
            } else if (jb.pt == P_R2A) {
                apply_par_r2a<RIG>(R, P, AB, from_S, inp, og);
            } else { // ROOT (pt == N_PT)
                apply_Q_fwd<RIG>(R, P, AB, inp, og, 1);
            }
        };

        const bool has_r3d = (jb.pt == P_R34);
        EvalRes::SubRec rec, rec_d;
        rec.dir = jb.dir; rec.pt = jb.pt; rec.rp = jb.rp; rec.idx = jb.idx;
        rec_d.dir = jb.dir; rec_d.pt = P_R3D; rec_d.rp = jb.rp; rec_d.idx = jb.idx;
        double sum = 0.0, sum_d = 0.0;
        State12 ong, og;

        // l_idx: 0..L0, or -1 for l_tail.
        auto acc_row_into = [&](EvalRes::SubRec& rc, double& sm, bool s_vert,
                                double wt_l, int l_idx, int rW) {
            auto push = [&](double v) { if constexpr (RIG) rc.grid_vals.push_back(v); };
            // m = 0 (always sum r_E outside CS; for l=0 also d_1 if !s_vert;
            //        for l=1 and s_vert also d_1 since d_2 = 0).
            if (l_idx == 0) {
                if (s_vert) {
                    for (int rE = 0; rE < 3; ++rE) {
                        const double dv_ = dot_slot_vec<UP>(ong.v[rW], vE[rE], N);
                        push(dv_);
                        sm = d_add<UP>(sm, sq(dv_));
                    }
                } else {
                    for (int d = 0; d < 3; ++d) {
                        const int rS = (rW + d) % 3;
                        for (int rE = 0; rE < 3; ++rE) {
                            const double dv_ = d_mul<UP>(P.alpha[d], dot_slot_vec<UP>(og.v[rS], vE[rE], N));
                            push(dv_);
                            sm = d_add<UP>(sm, sq(dv_));
                        }
                    }
                }
            } else if (l_idx == 1 && s_vert) {
                for (int d = 0; d < 3; ++d) {
                    const int rS = (rW + d) % 3;
                    for (int rE = 0; rE < 3; ++rE) {
                        const double dv_ = d_mul<UP>(P.alpha[d], dot_slot_vec<UP>(ong.v[rS], vE[rE], N));
                        push(dv_);
                        sm = d_add<UP>(sm, d_mul<UP>(lsB_nd, sq(dv_)));
                    }
                }
            } else {
                const State12& src = s_vert ? ong : og;
                const double fac = s_vert ? wt_l : d_mul<UP>(wt_l, sB_d);
                for (int rE = 0; rE < 3; ++rE) {
                    double dv_ = 0.0;
                    for (int rS = 0; rS < 3; ++rS)
                        dv_ = d_add<UP>(dv_, dot_slot_vec<UP>(src.v[rS], vE[rE], N));
                    push(dv_);
                    sm = d_add<UP>(sm, d_mul<UP>(fac, sq(dv_)));
                }
            }
            // m = 1 (if M0 >= 1): sum r_E outside CS (and d_1 if l_idx == 0).
            if (M0 >= 1) {
                if (l_idx == 0) {
                    for (int d = 0; d < 3; ++d) {
                        const int rS = (rW + d) % 3;
                        for (int rE = 0; rE < 3; ++rE) {
                            const double dv_ = d_mul<UP>(P.alpha[d], dot_slot4<UP>(og.v[rS], wR1_e[rE].v[rS], N));
                            push(dv_);
                            sm = d_add<UP>(sm, d_mul<UP>(lsB, sq(dv_)));
                        }
                    }
                } else {
                    const double fac = d_mul<UP>(d_mul<UP>(wt_l, lsB), sB_d);
                    for (int rE = 0; rE < 3; ++rE) {
                        const double dv_ = dot12<UP>(og, wR1_e[rE], N);
                        push(dv_);
                        sm = d_add<UP>(sm, d_mul<UP>(fac, sq(dv_)));
                    }
                }
            }
            // m = 2 .. M0 and m_tail (sum d_1 outside CS when l_idx == 0).
            auto acc_mr = [&](const State12& wr, double wt_m) {
                if (l_idx == 0) {
                    const double fac = d_mul<UP>(wt_m, sB_d);
                    for (int d = 0; d < 3; ++d) {
                        const int rS = (rW + d) % 3;
                        const double dv_ = d_mul<UP>(P.alpha[d], dot_slot4<UP>(og.v[rS], wr.v[rS], N));
                        push(dv_);
                        sm = d_add<UP>(sm, d_mul<UP>(fac, sq(dv_)));
                    }
                } else {
                    const double dv_ = dot12<UP>(og, wr, N);
                    push(dv_);
                    const double fac = d_mul<UP>(d_mul<UP>(wt_l, wt_m), P.B_d);
                    sm = d_add<UP>(sm, d_mul<UP>(fac, sq(dv_)));
                }
            };
            for (int m = 2; m <= M0; ++m) acc_mr(wR[size_t(m)], pow_lsB(m));
            acc_mr(u_R, tail_R);
        };

        for (int rW = 0; rW < 3; ++rW) {
            for (int l = 0; l <= L0; ++l) {
                // Reuse precomputed wL[rW][l+1] for ROOT when l < L0.
                if (is_root && l < L0) {
                    og = wL[rW][size_t(l + 1)];
                } else {
                    run_par(wL[rW][size_t(l)], ong, og);
                }
                acc_row_into(rec, sum, is_s_vert, pow_lsB(l), l, rW);
                if (has_r3d) acc_row_into(rec_d, sum_d, false, pow_lsB(l), l, rW);
            }
        }
        // l tail (l >= L0 + 1), shared across rW = 0, 1, 2 via sum_tail_L.
        if (is_root) {
            og = QuL;
        } else {
            run_par(u_L, ong, og);
        }
        acc_row_into(rec, sum, is_s_vert, sum_tail_L, -1, -1);
        if (has_r3d) acc_row_into(rec_d, sum_d, false, sum_tail_L, -1, -1);

        rec.F_val = d_mul<UP>(pre, sum);
        jres[size_t(ji)] = std::move(rec);
        if (has_r3d) {
            rec_d.F_val = d_mul<UP>(pre, sum_d);
            jres_r3d[size_t(ji)] = std::move(rec_d);
        }
    });
    for (size_t ji = 0; ji < jobs.size(); ++ji) {
        if (jobs[ji].pt == P_R34) jres.push_back(std::move(jres_r3d[ji]));
    }

    for (int d = 0; d < 2; ++d)
        for (int p = 0; p < N_PT; ++p)
            res.F[d][p] = 0.0;
    for (const auto& rec : jres) {
        if (rec.pt == N_PT) {
            res.Z_root = rec.F_val;
        } else if (rec.F_val > res.F[rec.dir][rec.pt]) {
            res.F[rec.dir][rec.pt] = rec.F_val;
        }
    }
    res.ok_all = true;
    if constexpr (RIG) {
        if (!std::isfinite(res.Z_root) || !(res.Z_root > 0.0)) res.ok_all = false;
    }
    for (int d = 0; d < 2; ++d) {
        for (int p = 0; p < N_PT; ++p) {
            if (!std::isfinite(res.F[d][p]) || !(res.F[d][p] <= P.X[d][p])) {
                res.ok_all = false;
            }
        }
    }
    if constexpr (RIG) res.recs = std::move(jres);
    return res;
}

// Strict ASCII non-negative / signed int64 parser (no strtod/atoi).
bool parse_i64(const char* s, int64_t& out) {
    if (!s || !*s) return false;
    int64_t v = 0;
    for (const char* p = s; *p; ++p) {
        if (*p < '0' || *p > '9') return false;
        const int d = *p - '0';
        if (v > (std::numeric_limits<int64_t>::max() - d) / 10) return false;
        v = v * 10 + d;
    }
    out = v;
    return true;
}

// Self-test on h=3, Lx=9 (N=18):
//   1. Exact transpose test <Q x, y> == <x, Q^T y> (DIR=0) and RIG >= DIR=0.
//   2. Exhaustive check of auto_14 + auto_fA + auto_fP + auto_par_b2 over ALL
//      independent sets of a horizontal edge of length Lx=9 (Fib(12)=144).
//   3. Exact brute-force check of Ring(6) on h=3, Lx=3 (524 single-copy IS,
//      grouped by (sigma_S, sigma_N) and squared).
//   4. Optional deterministic hexfloat dump for -O3 == -O0 comparison.
void run_selftest(const char* dump_path) {
    rig::assert_round_up();
    const int h = 3, Lx = 9;
    Ring R(h);
    if (R.N != 18) rig::fail("selftest Ring(6) N != 18");

    Params P{};
    P.h = h; P.Lx = Lx;
    P.q = root6_inv_up(25, 1);
    P.q2_hi = rig::mul_up(P.q, P.q);
    P.q2_lo = rig::mul_dn(P.q, P.q);
    { rig::NearestGuard ng; P.q2_nr = P.q * P.q; }
    P.D_lo = compute_D_lo(h, Lx, 26, 1);
    P.den2_lo = pow_dn(rig::add_dn(1.0, rig::div_dn(1.0, 26.0)), h / 3);
    P.invD2_hi = rig::div_up(1.0, rig::mul_dn(P.D_lo, P.D_lo));
    P.alpha[1] = 0.25; P.alpha[2] = 0.125;
    P.lam = 1.0 + 0x1p-8;
    for (int d = 0; d < 2; ++d) {
        for (int p = 0; p < N_PT; ++p) P.X[d][p] = 0.0625 * double(1 + (p % 3) + d);
        { rig::NearestGuard ng; P.bs[d] = choose_beta(P.X[d], 0.125, 0.03125, 25.0, Lx); }
    }
    finalize_params(P);
    AutoBank AB;
    AB.build(P);

    // 1. Exhaustive automaton check over all 144 IS of [0, 9]
    auto eval_auto = [&](const Auto& A, uint32_t sig, int mjW, int mjE) -> double {
        double cur[MAX_ST] = {};
        const int b0 = int(sig & 1u), bL = int((sig >> Lx) & 1u);
        for (int s = 0; s < A.ns; ++s) cur[s] = A.init[s][b0][mjW];
        for (int n = 1; n <= Lx - 1; ++n) {
            const int bit = int((sig >> n) & 1u);
            double nxt[MAX_ST] = {};
            for (int s = 0; s < A.ns; ++s) {
                if (cur[s] == 0.0) continue;
                if (bit == 0) nxt[s] += cur[s] * A.w0[n][s];
                else if (A.nxt1[n][s] >= 0) nxt[A.nxt1[n][s]] += cur[s] * A.w1[n][s];
            }
            for (int s = 0; s < A.ns; ++s) cur[s] = nxt[s];
        }
        double tot = 0.0;
        for (int s = 0; s < A.ns; ++s) tot += cur[s] * A.fin[s][bL][mjE];
        return tot;
    };
    {
        rig::NearestGuard ng;
        std::vector<uint32_t> sigs;
        for (uint32_t s = 0; s < (1u << (Lx + 1)); ++s) {
            if ((s & (s << 1)) == 0u) sigs.push_back(s);
        }
        if (sigs.size() != 144u) rig::fail("selftest sigs != 144");
        for (int rS = 0; rS < 3; ++rS) {
            const SideW& sw = P.swS[rS];
            for (uint32_t sig : sigs) {
                int cnt[3] = {0, 0, 0};
                for (int n = 1; n <= Lx - 1; ++n) if ((sig >> n) & 1u) ++cnt[col_of(0, n)];
                int mk = 0;
                for (int n = 0; n <= Lx; ++n) if ((sig >> n) & 1u) mk |= 1 << col_of(0, n);
                const int cls = (mk == 1) ? 0 : ((mk == 2) ? 1 : ((mk == 4) ? 2 : -1));
                int Hr = -1;
                for (int r = 0; r < 3; ++r) {
                    if (cnt[r] >= 2 && (cnt[0] + cnt[1] + cnt[2] - cnt[r]) <= 1) Hr = r;
                }
                for (int mjW = 0; mjW < 4; ++mjW) {
                    for (int mjE = 0; mjE < 4; ++mjE) {
                        // Compute exact required upper bound f_req(sig, mjW, mjE)
                        double freq = 0.0;
                        bool is_b2 = false;
                        int rL_b2 = 0;
                        if (cls >= 0) {
                            double base = 1.0 + ((cls == 0) ? sw.w_cdc : 0.0);
                            for (int n = 1; n <= Lx - 1; ++n) {
                                if (col_of(0, n) == cls && !((sig >> n) & 1u))
                                    base += (n == 1 || n == Lx - 1) ? sw.w_cd1[cls] : sw.w_cd[cls];
                            }
                            freq = base * ((mjW != cls) ? sw.KW_pure : 1.0) * ((mjE != cls) ? sw.KE_pure : 1.0);
                        } else {
                            bool done = false;
                            if (Hr >= 0) {
                                std::vector<int> bad;
                                for (int n = 0; n <= Lx; ++n)
                                    if (((sig >> n) & 1u) && col_of(0, n) != Hr) bad.push_back(n);
                                if (bad.size() == 1u) {
                                    done = true;
                                    const int p = bad[0];
                                    if (p == 0) freq = (mjW != Hr) ? sw.op_c0l : 1.0;
                                    else if (p == Lx) freq = sw.op_c0r[Hr];
                                    else if (p == 1) freq = sw.op_c1l[Hr];
                                    else if (p == Lx - 1) freq = sw.op_c1r[Hr];
                                    else freq = sw.op_1i[Hr];
                                }
                            }
                            if (!done) {
                                is_b2 = true;
                                freq = sw.op_2;
                                for (int n = 1; n <= Lx - 1; ++n) {
                                    if ((sig >> n) & 1u) { rL_b2 = col_of(0, n); break; }
                                }
                            }
                        }
                        if (Hr >= 0) {
                            const double vf = eval_auto(AB.fAS[rS][Hr], sig, mjW, mjE);
                            if (vf + 0x1p-40 < freq) rig::fail("selftest fA < freq");
                            if (cls == Hr) {
                                const double vp = eval_auto(AB.fPS[rS][Hr], sig, mjW, mjE);
                                if (std::fabs(vf - vp) > 0x1p-40) rig::fail("selftest fA != fP");
                            }
                        }
                        // Check a14_kw >= freq, and a14 + sum_r kwS >= freq
                        const double v14k = eval_auto(AB.a14S_kw[rS], sig, mjW, mjE);
                        if (v14k + 0x1p-40 < freq) rig::fail("selftest a14_kw < freq");
                        double v14 = eval_auto(AB.a14S[rS], sig, mjW, mjE);
                        for (int r = 0; r < 3; ++r) v14 += eval_auto(AB.kwS[rS][r], sig, mjW, mjE);
                        if (v14 + 0x1p-40 < freq) rig::fail("selftest a14+kw < freq");
                        // Check build_par_b2 exact!
                        if (rS == 0 && mjW == 0 && mjE == 0) {
                            for (int rl = 0; rl < 3; ++rl) {
                                double vb = eval_auto(build_par_b2(rl, 0, Lx), sig, 0, 0)
                                          + eval_auto(build_par_b2(rl, 1, Lx), sig, 0, 0);
                                double ex = (is_b2 && rL_b2 == rl) ? 1.0 : 0.0;
                                if (vb != ex) rig::fail("selftest par_b2 mismatch");
                            }
                        }
                    }
                }
            }
        }
    }

    // 2. Transpose test <Q x, y> == <x, Q^T y> (and RIG >= NR)
    State12 x, y, qx_nr, qty_nr, qx_hi, qty_hi;
    x.init(R.N); y.init(R.N);
    uint64_t rng = 0x123456789abcdef0ULL;
    auto rnd = [&]() -> double {
        rng = rng * 6364136223846793005ULL + 1442695040888963407ULL;
        return double((rng >> 32) & 0xffffu) * 0x1p-16 + 0x1p-8;
    };
    for (int r = 0; r < 3; ++r)
        for (int t = 0; t < 4; ++t)
            for (int i = 0; i < R.N; ++i) {
                x.v[r][t][size_t(i)] = rnd();
                y.v[r][t][size_t(i)] = rnd();
            }
    double d1_nr = 0.0, d2_nr = 0.0;
    {
        rig::NearestGuard ng;
        apply_Q_fwd<false>(R, P, AB, x, qx_nr, 1);
        apply_Q_bwd<false>(R, P, AB, y, qty_nr, 1);
        d1_nr = dot12<0>(qx_nr, y, R.N);
        d2_nr = dot12<0>(x, qty_nr, R.N);
    }
    apply_Q_fwd<true>(R, P, AB, x, qx_hi, 1);
    apply_Q_bwd<true>(R, P, AB, y, qty_hi, 1);
    const double d1_hi = dot12<1>(qx_hi, y, R.N);
    const double d2_hi = dot12<1>(x, qty_hi, R.N);
    const double rel = std::fabs(d1_nr - d2_nr) / d1_nr;
    if (!(rel < 0x1p-40)) {
        rig::NearestGuard ng;
        std::fprintf(stderr, "transpose fail: d1=%.17g d2=%.17g rel=%.3e\n", d1_nr, d2_nr, rel);
        rig::fail("selftest transpose");
    }
    for (int r = 0; r < 3; ++r)
        for (int t = 0; t < 4; ++t)
            for (int i = 0; i < R.N; ++i) {
                if (!(qx_hi.v[r][t][size_t(i)] >= qx_nr.v[r][t][size_t(i)]))
                    rig::fail("selftest qx_hi < qx_nr");
                if (!(qty_hi.v[r][t][size_t(i)] >= qty_nr.v[r][t][size_t(i)]))
                    rig::fail("selftest qty_hi < qty_nr");
            }
    if (!(d1_hi >= d1_nr && d2_hi >= d2_nr)) rig::fail("selftest dot_hi < dot_nr");

    // 3. Brute-force check of Ring(6) on h=3, Lx=3 (524 single-copy IS)
    {
        rig::NearestGuard ng;
        const int L3 = 3;
        int occ[4][4] = {};
        double z_bf = 0.0;
        int n_is = 0;
        // Group by (sigS, sigN) and sum q^{emp}
        double by_sn[16][16] = {};
        double qp[20]; qp[0] = 1.0;
        for (int i = 1; i < 20; ++i) qp[i] = qp[i - 1] * P.q;
        auto dfs = [&](auto& self, int pos) -> void {
            if (pos == 16) {
                ++n_is;
                int emp = 0;
                for (int m = 0; m < 3; ++m)
                    for (int n = 0; n < 3; ++n) {
                        if (!occ[m][n] && !occ[m+1][n] && !occ[m][n+1]) ++emp;
                        if (!occ[m+1][n] && !occ[m][n+1] && !occ[m+1][n+1]) ++emp;
                    }
                int sS = 0, sN = 0;
                for (int n = 0; n <= 3; ++n) {
                    if (occ[0][n]) sS |= 1 << n;
                    if (occ[3][n]) sN |= 1 << n;
                }
                by_sn[sS][sN] += qp[emp];
                return;
            }
            const int m = pos / 4, n = pos % 4;
            self(self, pos + 1);
            static const int DM[6] = {1,-1,0,0,1,-1}, DN[6] = {0,0,1,-1,-1,1};
            for (int d = 0; d < 6; ++d) {
                int pm = m + DM[d], pn = n + DN[d];
                if (0 <= pm && pm <= 3 && 0 <= pn && pn <= 3 && occ[pm][pn]) return;
            }
            occ[m][n] = 1;
            self(self, pos + 1);
            occ[m][n] = 0;
        };
        dfs(dfs, 0);
        if (n_is != 524) rig::fail("selftest h3 L3 n_is != 524");
        for (int a = 0; a < 16; ++a)
            for (int b = 0; b < 16; ++b)
                z_bf += by_sn[a][b] * by_sn[a][b];
        Vec v(size_t(R.N), 1.0);
        for (int n = 1; n <= L3; ++n) R.col_fwd<0>(v.data(), P.q, P.q2_nr, R.mask_all());
        double z_dp = 0.0;
        for (double val : v) z_dp += val;
        if (std::fabs(z_dp - z_bf) / z_bf > 0x1p-44) rig::fail("selftest Ring(6) bf mismatch");
    }

    // 4. Optional dump (exact hexfloats, for -O3 == -O0 and crosscheck.py)
    if (dump_path && *dump_path) {
        rig::NearestGuard ng;
        std::FILE* fp = std::fopen(dump_path, "w");
        if (!fp) rig::fail("selftest dump open");
        std::fprintf(fp, "q %a\nD_lo %a\nd1_hi %a\nd2_hi %a\n", P.q, P.D_lo, d1_hi, d2_hi);
        for (int r = 0; r < 3; ++r)
            for (int t = 0; t < 4; ++t)
                for (int i = 0; i < R.N; ++i)
                    std::fprintf(fp, "%d %d %d %a %a\n", r, t, i,
                                 qx_hi.v[r][t][size_t(i)], qty_hi.v[r][t][size_t(i)]);
        if (std::ferror(fp)) { std::fclose(fp); rig::fail("selftest dump write"); }
        if (std::fclose(fp) != 0) rig::fail("selftest dump close");
    }
    {
        rig::NearestGuard ng;
        std::printf("[Selftest] PASS: Ring(6) N=18, 144-IS automata, h=3 Lx=3 bf (524 IS), "
                    "transpose rel=%.3e, d1_hi=%.6f\n", rel, d1_hi);
        std::fflush(stdout);
    }
}

struct IntervalSpec {
    int h, Lx;
    int64_t za_n, za_d, zb_n, zb_d; // zb_n == 0 => +inf
    int L0, M0;
};

// Certify one interval (optionally warm-starting X, u_L, u_R from previous interval of same (h, Lx)).
struct WarmState {
    int h = 0, Lx = 0;
    bool has = false;
    double X[2][N_PT] = {};
    double a1 = 0.0, a2 = 0.0, m0 = 0.0;
    State12 u_L, u_R;
};

bool certify_interval(const IntervalSpec& iv, int n_threads, WarmState& warm,
                      std::string& cert_out, int idx, int max_outer, bool verbose) {
    rig::assert_round_up();
    const auto t0 = std::chrono::steady_clock::now();
    const int h = iv.h, Lx = iv.Lx;
    Ring R(h);
    const int N = R.N;

    Params P{};
    P.h = h; P.Lx = Lx;
    P.q = root6_inv_up(iv.za_n, iv.za_d);
    P.q2_hi = rig::mul_up(P.q, P.q);
    P.q2_lo = rig::mul_dn(P.q, P.q);
    { rig::NearestGuard ng; P.q2_nr = P.q * P.q; }
    P.D_lo = compute_D_lo(h, Lx, iv.zb_n, iv.zb_d);
    if (iv.zb_n == 0) {
        P.den2_lo = 1.0;
    } else {
        P.den2_lo = pow_dn(rig::add_dn(1.0, rig::div_dn(double(iv.zb_d), double(iv.zb_n))), h / 3);
    }
    P.invD2_hi = rig::div_up(1.0, rig::mul_dn(P.D_lo, P.D_lo));
    P.lam = 1.0 + 0x1p-8; // 257/256 = 1.00390625 (exact binary64)

    const double z_approx = double(iv.za_n) / double(iv.za_d);
    const double sc = 25.0 / z_approx;

    // Quick heuristic k1_d1, k1_d2 for choosing alpha[1], alpha[2]
    double d1_est = 0.0, d2_est = 0.0;
    {
        Vec vW0 = make_vend(R, P, 0, true);
        Vec vE1 = make_vend(R, P, 1, false);
        Vec vE2 = make_vend(R, P, 2, false);
        rig::NearestGuard ng;
        Vec u = vW0;
        for (int n = 1; n <= Lx; ++n) R.col_fwd<0>(u.data(), P.q, P.q2_nr, R.mask_all());
        double s1 = 0.0, s2 = 0.0;
        for (int i = 0; i < N; ++i) { s1 += u[size_t(i)] * vE1[size_t(i)]; s2 += u[size_t(i)] * vE2[size_t(i)]; }
        d1_est = std::sqrt(s1 * P.invD2_hi);
        d2_est = std::sqrt(s2 * P.invD2_hi);
    }

    const bool use_warm = (warm.has && warm.h == h && warm.Lx == Lx);
    double m0_est = std::max(0.125 * sc, 0x1p-8);
    State12 u_L, u_R;
    if (use_warm) {
        for (int d = 0; d < 2; ++d)
            for (int p = 0; p < N_PT; ++p)
                P.X[d][p] = warm.X[d][p];
        u_L = warm.u_L;
        u_R = warm.u_R;
    } else {
        rig::NearestGuard ng;
        for (int d = 0; d < 2; ++d) {
            const double df = (d == 1) ? 1.25 : 1.0;
            P.X[d][P_1I] = 0.25 * sc * df;
            P.X[d][P_C0R] = 0.125 * sc * df;
            P.X[d][P_C0L] = 0.125 * sc * df;
            P.X[d][P_C1L] = 0.125 * sc;
            P.X[d][P_C1R] = 0.125 * sc * df;
            P.X[d][P_B2] = 0.125 * sc * df + d1_est + d2_est;
            P.X[d][P_CD] = 0.03125 * sc;
            P.X[d][P_CD1] = 0.0625 * sc * df;
            P.X[d][P_CDC] = 0.0625 * sc * df;
            P.X[d][P_R34] = (0.1875 * sc + 2.0 * d1_est) * df;
            P.X[d][P_R2A] = 0.0625 * sc * df;
            P.X[d][P_R3D] = (0.1875 * sc + 2.0 * d1_est) * df;
        }
        u_L.init(N); u_R.init(N);
        for (int r = 0; r < 3; ++r) {
            for (int i = 0; i < N; ++i) {
                u_L.v[r][0][size_t(i)] = 1.0;
                for (int t = 0; t < 4; ++t) u_R.v[r][t][size_t(i)] = 1.0;
            }
        }
    }

    auto set_ab = [&]() {
        {
            rig::NearestGuard ng;
            P.alpha[1] = std::max(0.125, std::min(0.5, 1.25 * d1_est / m0_est));
            P.alpha[2] = std::max(0.125, std::min(0.5, 1.25 * d2_est / m0_est));
            for (int d = 0; d < 2; ++d) P.bs[d] = choose_beta(P.X[d], m0_est, d1_est, z_approx, Lx);
        }
        finalize_params(P);
    };

    auto power_iter = [&](const AutoBank& AB, int nit, bool damp_from_0) {
        rig::NearestGuard ng;
        State12 tmp;
        auto blend = [&](State12& u, State12& t, bool is_L, bool do_damp) {
            norm_and_floor(R, t, is_L, 0x1p-30, 0x1p-20);
            if (do_damp) {
                for (int r = 0; r < 3; ++r)
                    for (int k = 0; k < 4; ++k)
                        for (int i = 0; i < N; ++i)
                            t.v[r][k][size_t(i)] = 0.5 * (u.v[r][k][size_t(i)] + t.v[r][k][size_t(i)]);
                norm_and_floor(R, t, is_L, 0x1p-30, 0x1p-20);
            }
            u = std::move(t);
        };
        for (int it = 0; it < nit; ++it) {
            const bool dp = damp_from_0 || (it >= 2);
            apply_Q_fwd<false>(R, P, AB, u_L, tmp, n_threads);
            blend(u_L, tmp, true, dp);
            apply_Q_bwd<false>(R, P, AB, u_R, tmp, n_threads);
            blend(u_R, tmp, false, dp);
        }
    };

    // Fast warm-start path: try the rigorous pass directly, falling back to the
    // heuristic outer loop only if the warm-started candidate does not certify.
    AutoBank AB;
    EvalRes rr;
    bool certified = false;
    bool ready = false;
    if (use_warm) {
        set_ab();
        AB.build(P);
        power_iter(AB, 2, true);
        rig::assert_round_up();
        rr = eval_FX<true>(R, P, AB, u_L, u_R, iv.L0, iv.M0, n_threads, false);
        if (rr.ok_q && rr.ok_all) {
            certified = true;
            ready = true;
        } else if (rr.ok_q) {
            rig::NearestGuard ng;
            for (int d = 0; d < 2; ++d)
                for (int p = 0; p < N_PT; ++p)
                    P.X[d][p] = std::max(0x1p-20, 1.09375 * rr.F[d][p]);
        }
    }

    // Heuristic outer loop to find a supersolution X (with ~1.6% slack).
    for (int outer = 0; !certified && outer < max_outer; ++outer) {
        set_ab();
        AB.build(P);
        const int nit = (outer == 0) ? (use_warm ? 2 : 7) : 3;
        power_iter(AB, nit, outer > 0 || use_warm);
        EvalRes hr;
        {
            rig::NearestGuard ng;
            hr = eval_FX<false>(R, P, AB, u_L, u_R, iv.L0, iv.M0, n_threads, true);
        }
        if (verbose) {
            rig::NearestGuard ng;
            std::printf("  [heur %d] qL=%.4f qR=%.4f (srhoL=%.4f smax=%.4f BS=%.3f BN=%.3f Bd=%.3f Bcor=%.3f "
                        "d1=%.4f d2=%.4f KW=%.2f KE=%.2f) cL=%.2f/%.2f/%.2f cR=%.2f\n",
                        outer, hr.q_L, hr.q_R, std::sqrt(hr.rho_L), std::sqrt(hr.max_QuL),
                        P.B_S, P.B_N, P.B_d, P.B_cor, d1_est, d2_est,
                        P.swS[0].KW_pure, P.swS[0].KE_pure,
                        hr.c_L[0], hr.c_L[1], hr.c_L[2], hr.c_R);
            if (hr.ok_q) {
                for (int d = 0; d < 2; ++d) {
                    std::printf("    d=%d:", d);
                    for (int p = 0; p < N_PT; ++p)
                        std::printf(" %s=%.3f/%.3f", PT_NAME[p], hr.F[d][p], P.X[d][p]);
                    std::printf("\n");
                }
            }
            std::fflush(stdout);
        }
        if (!hr.ok_q) break;
        bool all_slack = true;
        double max_f = 0.0;
        for (int d = 0; d < 2; ++d) {
            for (int p = 0; p < N_PT; ++p) {
                const double lim = (p == P_CD) ? 0.875 : 0.984375;
                if (hr.F[d][p] > lim * P.X[d][p]) all_slack = false;
                if (hr.F[d][p] > max_f) max_f = hr.F[d][p];
            }
        }
        if (all_slack) { ready = true; break; }
        if (max_f > 64.0) break;
        {
            rig::NearestGuard ng;
            for (int d = 0; d < 2; ++d)
                for (int p = 0; p < N_PT; ++p) {
                    const double fac = (p == P_CD) ? 1.25 : 1.09375;
                    P.X[d][p] = std::max(0x1p-20, fac * hr.F[d][p]);
                }
        }
    }

    if (!ready) {
        rig::NearestGuard ng;
        std::printf("[Interval %d] FAIL (heuristic did not find supersolution) h=%d Lx=%d z=[%lld/%lld, %lld/%lld]\n",
                    idx, h, Lx, (long long)iv.za_n, (long long)iv.za_d,
                    (long long)iv.zb_n, (long long)iv.zb_d);
        std::fflush(stdout);
        return false;
    }

    // Rigorous FE_UPWARD certification pass (all Cd sites, fast_cd = false),
    // with up to 2 retries in case a skipped interior Cd site slightly exceeds X.
    for (int rtry = 0; !certified && rtry < 3; ++rtry) {
        rig::assert_round_up();
        set_ab();
        AB.build(P);
        rr = eval_FX<true>(R, P, AB, u_L, u_R, iv.L0, iv.M0, n_threads, false);
        if (rr.ok_q && rr.ok_all) { certified = true; break; }
        if (!rr.ok_q || rtry == 2) break;
        rig::NearestGuard ng;
        for (int d = 0; d < 2; ++d)
            for (int p = 0; p < N_PT; ++p)
                P.X[d][p] = std::max(0x1p-20, 1.09375 * rr.F[d][p]);
    }
    const auto t1 = std::chrono::steady_clock::now();
    const double dt = std::chrono::duration<double>(t1 - t0).count();

    if (!rr.ok_q || !rr.ok_all) {
        rig::NearestGuard ng;
        std::printf("[Interval %d] FAIL (rigorous) h=%d Lx=%d z=[%lld/%lld, %lld/%lld] qL=%.5f qR=%.5f [%.1fs]\n",
                    idx, h, Lx, (long long)iv.za_n, (long long)iv.za_d,
                    (long long)iv.zb_n, (long long)iv.zb_d, rr.q_L, rr.q_R, dt);
        if (rr.ok_q) {
            for (int d = 0; d < 2; ++d)
                for (int p = 0; p < N_PT; ++p)
                    if (rr.F[d][p] > P.X[d][p])
                        std::printf("  exceeded d=%d %s: F=%.6f > X=%.6f\n", d, PT_NAME[p], rr.F[d][p], P.X[d][p]);
        }
        std::fflush(stdout);
        return false;
    }

    // Save warm state (slightly shrink X toward 1.0625 * F for next higher-z interval)
    warm.h = h; warm.Lx = Lx; warm.has = true;
    {
        rig::NearestGuard ng;
        for (int d = 0; d < 2; ++d)
            for (int p = 0; p < N_PT; ++p)
                warm.X[d][p] = std::max(0x1p-20, 1.0625 * rr.F[d][p]);
    }
    warm.u_L = std::move(u_L);
    warm.u_R = std::move(u_R);

    double max_ratio = 0.0;
    {
        rig::NearestGuard ng;
        for (int d = 0; d < 2; ++d)
            for (int p = 0; p < N_PT; ++p)
                max_ratio = std::max(max_ratio, rr.F[d][p] / P.X[d][p]);
        if (iv.zb_n == 0) {
            std::printf("[Interval %d] PASS h=%d Lx=%d z=[%lld/%lld, inf) D_lo=%.5f qL=%.5f qR=%.5f "
                        "max(F/X)=%.4f Z_root<=%.4f [%.1fs]\n",
                        idx, h, Lx, (long long)iv.za_n, (long long)iv.za_d,
                        P.D_lo, rr.q_L, rr.q_R, max_ratio, rr.Z_root, dt);
        } else {
            std::printf("[Interval %d] PASS h=%d Lx=%d z=[%lld/%lld, %lld/%lld] D_lo=%.5f qL=%.5f qR=%.5f "
                        "max(F/X)=%.4f Z_root<=%.4f [%.1fs]\n",
                        idx, h, Lx, (long long)iv.za_n, (long long)iv.za_d,
                        (long long)iv.zb_n, (long long)iv.zb_d,
                        P.D_lo, rr.q_L, rr.q_R, max_ratio, rr.Z_root, dt);
        }
        std::fflush(stdout);

        // Append exact hexfloat record to cert_out (checking every snprintf length).
        char buf[1024];
        auto app = [&](int n) {
            if (n < 0 || size_t(n) >= sizeof(buf)) rig::fail("cert snprintf overflow");
            cert_out.append(buf, size_t(n));
        };
        app(std::snprintf(buf, sizeof(buf),
                          "INTERVAL %d %d %d %lld %lld %lld %lld %d %d\n",
                          idx, h, Lx, (long long)iv.za_n, (long long)iv.za_d,
                          (long long)iv.zb_n, (long long)iv.zb_d, iv.L0, iv.M0));
        app(std::snprintf(buf, sizeof(buf),
                          "SCALARS %a %a %a %a %a %a %a %a %a %a %a\n",
                          P.q, P.D_lo, P.den2_lo, P.invD2_hi, P.lam,
                          P.alpha[1], P.alpha[2], P.B_d, P.B_S, P.B_N, P.B_cor));
        app(std::snprintf(buf, sizeof(buf),
                          "CW %a %a %a %a %a %a %a %a\n",
                          rr.rho_L, rr.rho_R, rr.q_L, rr.q_R,
                          rr.c_L[0], rr.c_L[1], rr.c_L[2], rr.c_R));
        for (int d = 0; d < 2; ++d) {
            const BetaSpec& b = P.bs[d];
            app(std::snprintf(buf, sizeof(buf),
                              "BETA %d %a %a %a %a %a %a %a %a %a %a %a %a %a %a %a %a %a %a\n",
                              d, b.b_1i, b.b_1i_off, b.b_c0r, b.b_c0r_off,
                              b.b_c1l, b.b_c1l_off, b.b_c1r, b.b_c1r_off,
                              b.b_c0l, b.b_2, b.b_cd, b.b_cd_off,
                              b.b_cd1, b.b_cd1_off,
                              b.b_cdc, b.b_cdc_off, b.b_r34, b.b_r3d));
            cert_out.append("X ");
            cert_out.append(std::to_string(d));
            for (int p = 0; p < N_PT; ++p) {
                app(std::snprintf(buf, sizeof(buf), " %a", P.X[d][p]));
            }
            cert_out.push_back('\n');
            cert_out.append("F ");
            cert_out.append(std::to_string(d));
            for (int p = 0; p < N_PT; ++p) {
                app(std::snprintf(buf, sizeof(buf), " %a", rr.F[d][p]));
            }
            cert_out.push_back('\n');
        }
        app(std::snprintf(buf, sizeof(buf), "ZROOT %a\nNSUB %zu\n", rr.Z_root, rr.recs.size()));
        for (const auto& rec : rr.recs) {
            app(std::snprintf(buf, sizeof(buf), "SUB %d %d %d %d %a %zu %zu",
                              rec.dir, rec.pt, rec.rp, rec.idx, rec.F_val,
                              rec.k1_vals.size(), rec.grid_vals.size()));
            for (double v : rec.k1_vals) app(std::snprintf(buf, sizeof(buf), " %a", v));
            for (double v : rec.grid_vals) app(std::snprintf(buf, sizeof(buf), " %a", v));
            cert_out.push_back('\n');
        }
    }
    return true;
}

} // namespace

int main(int argc, char** argv) {
    rig::self_test();

    int n_threads = 2;
    int max_outer = 12;
    bool verbose = false;
    bool selftest_only = false;
    const char* selftest_dump = nullptr;
    const char* cert_path = nullptr;
    int64_t z0_n = 100, z0_d = 1;
    std::vector<IntervalSpec> ivs;

    auto need = [&](int i, int k) {
        if (i + k >= argc) rig::fail("missing CLI argument");
    };
    auto pi = [&](const char* s) -> int64_t {
        int64_t v = 0;
        if (!parse_i64(s, v)) rig::fail("invalid integer CLI argument");
        return v;
    };

    auto pi_range = [&](const char* s, int64_t lo, int64_t hi, const char* msg) -> int {
        const int64_t v = pi(s);
        if (v < lo || v > hi) rig::fail(msg);
        return int(v);
    };
    constexpr int64_t MAX_Q = 1000000000000LL; // 10^12

    for (int i = 1; i < argc; ++i) {
        const char* a = argv[i];
        if (std::strcmp(a, "--threads") == 0) {
            need(i, 1); n_threads = pi_range(argv[++i], 1, 64, "bad --threads");
        } else if (std::strcmp(a, "--max-outer") == 0) {
            need(i, 1); max_outer = pi_range(argv[++i], 1, 50, "bad --max-outer");
        } else if (std::strcmp(a, "--verbose") == 0) {
            verbose = true;
        } else if (std::strcmp(a, "--selftest-only") == 0) {
            selftest_only = true;
        } else if (std::strcmp(a, "--selftest-dump") == 0) {
            need(i, 1); selftest_dump = argv[++i];
        } else if (std::strcmp(a, "--dump-cert") == 0) {
            need(i, 1); cert_path = argv[++i];
        } else if (std::strcmp(a, "--z0") == 0) {
            need(i, 2); z0_n = pi(argv[++i]); z0_d = pi(argv[++i]);
            if (z0_n <= 0 || z0_d <= 0 || z0_n > MAX_Q || z0_d > MAX_Q || z0_n < z0_d)
                rig::fail("bad --z0");
        } else if (std::strcmp(a, "--iv") == 0) {
            // --iv h Lx za_n za_d zb_n zb_d L0 M0
            need(i, 8);
            IntervalSpec s{};
            s.h = pi_range(argv[++i], 3, 15, "bad --iv h");
            s.Lx = pi_range(argv[++i], 9, MAX_LX, "bad --iv Lx");
            s.za_n = pi(argv[++i]); s.za_d = pi(argv[++i]);
            s.zb_n = pi(argv[++i]); s.zb_d = pi(argv[++i]);
            s.L0 = pi_range(argv[++i], 0, 6, "bad --iv L0");
            s.M0 = pi_range(argv[++i], 0, 6, "bad --iv M0");
            if (s.h % 3 != 0 || s.Lx % 3 != 0) rig::fail("bad --iv h/Lx");
            if (s.za_n <= 0 || s.za_d <= 0 || s.za_n > MAX_Q || s.za_d > MAX_Q || s.za_n < s.za_d)
                rig::fail("bad --iv za");
            if (s.zb_n == 0) {
                if (s.zb_d != 1) rig::fail("bad --iv zb inf");
            } else if (s.zb_d <= 0 || s.zb_n > MAX_Q || s.zb_d > MAX_Q ||
                       (__int128)s.zb_n * s.za_d < (__int128)s.za_n * s.zb_d) {
                rig::fail("bad --iv zb");
            }
            ivs.push_back(s);
        } else {
            rig::fail("unknown CLI flag");
        }
    }

    run_selftest(selftest_dump);
    if (selftest_only) {
        rig::NearestGuard ng;
        std::printf("SELFTEST OK\n");
        return 0;
    }
    if (ivs.empty()) rig::fail("no --iv intervals supplied");

    std::string cert;
    {
        rig::NearestGuard ng;
        char buf[256];
        const int hn = std::snprintf(buf, sizeof(buf), "PC090685_CERT_V1 %lld %lld %zu\n",
                                     (long long)z0_n, (long long)z0_d, ivs.size());
        if (hn < 0 || size_t(hn) >= sizeof(buf)) rig::fail("cert header overflow");
        cert.append(buf, size_t(hn));
    }

    WarmState warm;
    for (size_t i = 0; i < ivs.size(); ++i) {
        if (!certify_interval(ivs[i], n_threads, warm, cert, int(i), max_outer, verbose)) {
            rig::NearestGuard ng;
            std::printf("NOT VERIFIED\n");
            return 1;
        }
    }

    // Check exact covering of [z0, +inf) when writing cert (or report single-interval pass).
    bool covers = ((__int128)ivs[0].za_n * z0_d <= (__int128)z0_n * ivs[0].za_d);
    for (size_t i = 0; i + 1 < ivs.size(); ++i) {
        if (ivs[i].zb_n == 0) { covers = false; break; }
        if ((__int128)ivs[i + 1].za_n * ivs[i].zb_d > (__int128)ivs[i].zb_n * ivs[i + 1].za_d)
            covers = false;
    }
    if (ivs.back().zb_n != 0) covers = false;

    if (cert_path && *cert_path) {
        if (!covers) {
            rig::NearestGuard ng;
            std::printf("INTERVALS DO NOT COVER [%lld/%lld, inf)\nNOT VERIFIED\n",
                        (long long)z0_n, (long long)z0_d);
            return 1;
        }
        std::FILE* fp = std::fopen(cert_path, "w");
        if (!fp) rig::fail("cert open failed");
        if (std::fwrite(cert.data(), 1, cert.size(), fp) != cert.size()) rig::fail("cert write failed");
        if (std::fclose(fp) != 0) rig::fail("cert close failed");
    }

    {
        rig::NearestGuard ng;
        if (covers) {
            std::printf("VERIFIED: non-uniqueness for all z >= %lld/%lld\n",
                        (long long)z0_n, (long long)z0_d);
        } else {
            std::printf("VERIFIED_SUBSET: %zu interval(s) passed\n", ivs.size());
        }
    }
    return 0;
}
