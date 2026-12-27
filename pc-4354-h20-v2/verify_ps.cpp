// verify_ps.cpp: Standalone certified IEEE-754 FE_UPWARD verifier for HPS1 certificates
// (minimal pseudospin / ground-state stability of the 2D square-lattice Hubbard model
// at filling n = 7/8, L = 4(m+1), via SU(2) arrow-diagram plane-wave Theorem SD & SD-C).
//
// Modes:
//   1 (INTERVAL): proves no TI/D4/SU(2)/real state with n in [n_lo, n_cap] is
//     stationary and +-1-electron stable at mu = U/2 for any U in [U_a, U_b]
//     (or any U >= U_a when U_b_den == 0), for all L = 4(m+1) >= L_0.
//     Uses shared kind-10 Q^+- (with strictly k-independent Gershgorin eta_R),
//     shared u_1/u_2 choices, shared EOM multipliers lam_E, and separate kind-0
//     positivity blocks X_a^+-, X_b^+- at the two endpoints (or endpoint + V_0 slope).
//   2 (WEAK_HW): proves minimal pseudospin for all U in (0, U_1] and all
//     L = 4(m+1) >= L_0 via the (weighted) single-particle stability inequality
//     with w(k) = P(k)^2 >= 0 (R0 = 0, lam = 0 gives the exact 5-line bound with
//     e_{free,L}(1) < -16/pi^2 + 8/(3 L^2)) and concavity of the ground-state
//     energy of H_tot(U) = lam*(T + U*D) + H_w(U) in U.
//
// Compile (link with pure-integer gram_i64.o):
//   g++ -O3 -std=c++17 -fwrapv -fno-lto -Wall -Wextra -c gram_i64.cpp -o gram_i64.o
//   g++ -O2 -std=c++17 -frounding-math -ffp-contract=off -mno-fma -mfpmath=sse -msse2
//       -fno-tree-vectorize -fno-tree-slp-vectorize -fno-lto -Wall -Wextra
//       verify_ps.cpp gram_i64.o -o verify_ps
//
// Usage:
//   verify_ps <cert.hps1> < <untrusted_factors_stream>
//   verify_ps --shard <cert.hps1> <bi> <k0> <k1> <out.shard> < <untrusted_shard_stream>
//   verify_ps --merge <cert.hps1> <shard_list.txt>
//   (When flags & 8 is set on a kind=0 block, untrusted E_2 factors U_e precede
//    the k-point (U_1, U_2) pairs in single mode and in the k0 == 0 shard.)
//   Exit codes: 0 = VERIFIED (or SHARD_OK for --shard), 1 = NOT VERIFIED, 2 = invalid CLI args.

#include "iv.hpp"

#include <algorithm>
#include <array>
#include <cerrno>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <exception>
#include <limits>
#include <map>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

extern "C" bool gram_2limb_exact_upper(
    int N, int r,
    const int32_t* hi, const int32_t* lo,
    __int128* P_out);

using iv::Iv;

namespace {

constexpr int MAXA = 10;
constexpr int64_t MAX_N = 4096;
constexpr int64_t MAX_M = 1024;
constexpr int64_t MAX_R = 32;
constexpr int64_t MAX_RAT = 1000000000000LL;  // 10^12, prevents __int128 overflow in rational checks

[[noreturn]] void fail(const char* msg) {
    std::fprintf(stderr, "ERROR: %s\n", msg);
    std::printf("NOT VERIFIED\n");
    std::fflush(stdout);
    std::exit(1);
}

inline void req(bool cond, const char* msg) {
    if (!cond) fail(msg);
}

// Exact power of two 2^e for -900 <= e <= 900 (no libm ldexp).
inline double pow2_exact(int e) {
    req(e >= -900 && e <= 900, "pow2 exponent out of range");
    uint64_t bits = static_cast<uint64_t>(1023 + e) << 52;
    double d;
    std::memcpy(&d, &bits, sizeof(d));
    return d;
}

// Exact FE_UPWARD enclosure of any int64_t (splits into two <= 34-bit exact doubles).
inline Iv iv_from_i64(int64_t x) {
    if (x == 0) return Iv(0.0, 0.0);
    bool neg = (x < 0);
    uint64_t u = neg ? (0ULL - static_cast<uint64_t>(x)) : static_cast<uint64_t>(x);
    uint64_t lo_u = u & ((1ULL << 30) - 1ULL);
    uint64_t hi_u = u >> 30;  // <= 2^33, exact in binary64
    double dh = static_cast<double>(hi_u) * 0x1p30;  // exact (power of 2)
    double dl = static_cast<double>(lo_u);           // exact
    Iv r(iv::add_dn(dh, dl), iv::add_up(dh, dl));
    return neg ? (-r) : r;
}

inline Iv iv_from_u128(unsigned __int128 u) {
    uint64_t l0 = static_cast<uint64_t>(u & ((1ULL << 40) - 1ULL));
    uint64_t l1 = static_cast<uint64_t>((u >> 40) & ((1ULL << 40) - 1ULL));
    uint64_t l2 = static_cast<uint64_t>(u >> 80);  // < 2^48, exact in binary64
    Iv r(static_cast<double>(l2) * 0x1p80);
    r += Iv(static_cast<double>(l1) * 0x1p40);
    r += Iv(static_cast<double>(l0));
    return r;
}

inline Iv iv_from_i128(__int128 x) {
    if (x == 0) return Iv(0.0, 0.0);
    bool neg = (x < 0);
    unsigned __int128 u = neg
        ? (static_cast<unsigned __int128>(0) - static_cast<unsigned __int128>(x))
        : static_cast<unsigned __int128>(x);
    Iv r = iv_from_u128(u);
    return neg ? (-r) : r;
}

inline Iv iv_rat_i64(int64_t p, int64_t q) {
    req(q > 0, "non-positive rational denominator");
    return iv::div_pos(iv_from_i64(p), iv_from_i64(q));
}

// Certified atan(1/m) for integer m >= 2 via alternating Taylor series (|x| <= 1/2).
Iv atan_inv(int m) {
    req(m >= 2, "atan_inv m < 2");
    Iv x = iv::rat(1, m);
    Iv x2 = x * x;
    Iv term = x;
    Iv sum(0.0, 0.0);
    for (int k = 0; k < 20; ++k) {
        Iv c = iv::div_pos(term, Iv(static_cast<double>(2 * k + 1)));
        if (k & 1) sum -= c;
        else sum += c;
        term = term * x2;
    }
    // Alternating remainder bounded by |term| / 41
    double rem = iv::div_up(term.mag(), 41.0);
    return sum + Iv(-rem, rem);
}

// Certified cos(x) and sin(x) for x in [0, pi/4 + 0.01] via Taylor + Lagrange remainder.
void sincos_small(Iv x, Iv& s_out, Iv& c_out) {
    req(x.valid() && x.lo >= 0.0 && x.hi <= 0.8, "sincos_small out of range");
    Iv x2 = iv::mul_nn(x, x);
    // cos(x) = sum_{k=0}^{9} (-1)^k x^{2k} / (2k)! + R, |R| <= x^{20} / 20!
    Iv c_sum(1.0), c_term(1.0);
    for (int k = 1; k <= 9; ++k) {
        double denom = static_cast<double>((2 * k - 1) * (2 * k));
        c_term = iv::div_pos(iv::mul_nn(c_term, x2), Iv(denom));
        if (k & 1) c_sum -= c_term;
        else c_sum += c_term;
    }
    Iv c_next = iv::div_pos(iv::mul_nn(c_term, x2), Iv(380.0));
    double cr = c_next.hi;
    c_out = c_sum + Iv(-cr, cr);

    // sin(x) = sum_{k=0}^{9} (-1)^k x^{2k+1} / (2k+1)! + R, |R| <= x^{21} / 21!
    Iv s_sum = x, s_term = x;
    for (int k = 1; k <= 9; ++k) {
        double denom = static_cast<double>((2 * k) * (2 * k + 1));
        s_term = iv::div_pos(iv::mul_nn(s_term, x2), Iv(denom));
        if (k & 1) s_sum -= s_term;
        else s_sum += s_term;
    }
    Iv s_next = iv::div_pos(iv::mul_nn(s_term, x2), Iv(420.0));
    double sr = s_next.hi;
    s_out = s_sum + Iv(-sr, sr);
}

// Build certified tables cos(2*pi*j/M), sin(2*pi*j/M) for j = 0..M-1 (M even, >= 2).
void build_trig_table(int M, Iv pi, std::vector<Iv>& ct, std::vector<Iv>& st) {
    req(M >= 2 && (M % 2 == 0), "M must be even >= 2");
    ct.resize(M); st.resize(M);
    // Reduce j using octants of 2*pi*j/M = (pi/4) * (8*j / M).
    for (int j = 0; j < M; ++j) {
        int q = (8 * j) / M;       // 0..7
        int rem = (8 * j) - q * M; // 0..M-1
        Iv alpha;
        bool flip = (q & 1) != 0;
        if (!flip) {
            alpha = iv::div_pos(pi * static_cast<double>(rem), Iv(static_cast<double>(4 * M)));
        } else {
            alpha = iv::div_pos(pi * static_cast<double>(M - rem), Iv(static_cast<double>(4 * M)));
        }
        Iv s, c;
        sincos_small(alpha, s, c);
        Iv cj, sj;
        switch (q) {
            case 0: cj =  c; sj =  s; break;
            case 1: cj =  s; sj =  c; break;
            case 2: cj = -s; sj =  c; break;
            case 3: cj = -c; sj =  s; break;
            case 4: cj = -c; sj = -s; break;
            case 5: cj = -s; sj = -c; break;
            case 6: cj =  s; sj = -c; break;
            default: cj = c; sj = -s; break;
        }
        if (j == 0) { cj = Iv(1.0); sj = Iv(0.0); }
        else if (j == M / 2) { cj = Iv(-1.0); sj = Iv(0.0); }
        Iv n2 = cj * cj + sj * sj;
        req(cj.valid() && sj.valid() && n2.lo <= 1.0 && n2.hi >= 1.0, "trig sanity failed");
        ct[j] = cj; st[j] = sj;
    }
}

Iv inv_sqrt2_iv() {
    double s2_hi = 0.0;
    req(iv::sqrt_up_checked(2.0, s2_hi), "sqrt(2) failed");
    double s2_lo = iv::div_dn(2.0, s2_hi);
    req(iv::mul_up(s2_lo, s2_lo) <= 2.0 && iv::mul_dn(s2_hi, s2_hi) >= 2.0, "sqrt(2) bracket failed");
    return Iv(0.5 * s2_lo, 0.5 * s2_hi);  // * 0.5 is exact
}

// ---- Exact lattice & arrow-diagram algebra (Z^2, L = 0) ----
struct Pt {
    int8_t x, y;
    bool operator==(const Pt& o) const { return x == o.x && y == o.y; }
    bool operator!=(const Pt& o) const { return x != o.x || y != o.y; }
    bool operator<(const Pt& o) const { return x != o.x ? x < o.x : y < o.y; }
};

template<typename T>
inline void isort(T* a, int n) {
    for (int i = 1; i < n; ++i) {
        T v = a[i]; int j = i - 1;
        while (j >= 0 && v < a[j]) { a[j + 1] = a[j]; --j; }
        a[j + 1] = v;
    }
}

inline Pt d4_act(Pt p, int g) {
    int x = (g >= 4) ? -static_cast<int>(p.x) : static_cast<int>(p.x);
    int y = static_cast<int>(p.y);
    switch (g & 3) {
        case 0: return {static_cast<int8_t>(x), static_cast<int8_t>(y)};
        case 1: return {static_cast<int8_t>(-y), static_cast<int8_t>(x)};
        case 2: return {static_cast<int8_t>(-x), static_cast<int8_t>(-y)};
        default: return {static_cast<int8_t>(y), static_cast<int8_t>(-x)};
    }
}

inline Pt add_pt(Pt a, Pt b) {
    int x = static_cast<int>(a.x) + static_cast<int>(b.x);
    int y = static_cast<int>(a.y) + static_cast<int>(b.y);
    req(x >= -100 && x <= 100 && y >= -100 && y <= 100, "Pt overflow");
    return {static_cast<int8_t>(x), static_cast<int8_t>(y)};
}

struct Arrow {
    Pt s, t;
    bool operator==(const Arrow& o) const { return s == o.s && t == o.t; }
    bool operator<(const Arrow& o) const { return s != o.s ? s < o.s : t < o.t; }
};

inline uint64_t pack_vec(const uint8_t* v, int a) {
    uint64_t h = static_cast<uint64_t>(a) << 40;
    for (int i = 0; i < a; ++i) h |= static_cast<uint64_t>(v[i]) << (4 * i);
    return h;
}

inline void sort_v_in_u(const uint8_t* u, uint8_t* v, int a) {
    for (int i = 0; i + 1 < a; ++i) {
        if (u[i] == u[i + 1] && v[i] > v[i + 1]) std::swap(v[i], v[i + 1]);
    }
}

inline bool lex_lt(const uint8_t* x, const uint8_t* y, int a) {
    for (int i = 0; i < a; ++i) {
        if (x[i] != y[i]) return x[i] < y[i];
    }
    return false;
}

const int P6[6][3] = {{0,1,2},{0,2,1},{1,0,2},{1,2,0},{2,0,1},{2,1,0}};

// Certified interval S_3 straightener (no RREF, no tolerance dropping, checks strict lex decrease).
struct IvStraightener {
    int a = 0;
    uint8_t u[MAXA]{};
    std::unordered_map<uint64_t, std::vector<std::pair<uint64_t, Iv>>> cache;

    const std::vector<std::pair<uint64_t, Iv>>& get(uint64_t vk) {
        auto it = cache.find(vk);
        if (it != cache.end()) return it->second;
        uint8_t v[MAXA]{};
        for (int i = 0; i < a; ++i) v[i] = static_cast<uint8_t>((vk >> (4 * i)) & 15);
        int bi = -1, bj = -1, bk = -1;
        for (int i = 0; i < a && bi < 0; ++i) {
            for (int j = i + 1; j < a && bi < 0; ++j) {
                for (int k = j + 1; k < a; ++k) {
                    uint8_t w[3] = {v[i], v[j], v[k]};
                    if (w[0] > w[1]) std::swap(w[0], w[1]);
                    if (w[1] > w[2]) std::swap(w[1], w[2]);
                    if (w[0] > w[1]) std::swap(w[0], w[1]);
                    uint8_t t[3] = {w[2], w[1], w[0]};
                    if (u[i] == u[j] && t[0] > t[1]) std::swap(t[0], t[1]);
                    if (u[j] == u[k] && t[1] > t[2]) std::swap(t[1], t[2]);
                    if (t[0] == v[i] && t[1] == v[j] && t[2] == v[k]) {
                        bi = i; bj = j; bk = k; break;
                    }
                }
            }
        }
        if (bi < 0) {
            return cache.emplace(vk, std::vector<std::pair<uint64_t, Iv>>{{vk, Iv(1.0)}}).first->second;
        }
        uint8_t w[3] = {v[bi], v[bj], v[bk]};
        int c_self = 0, no = 0, tot = 0;
        std::pair<uint64_t, int> others[6];
        for (int p = 0; p < 6; ++p) {
            uint8_t nv[MAXA]{};
            for (int i = 0; i < a; ++i) nv[i] = v[i];
            nv[bi] = w[P6[p][0]]; nv[bj] = w[P6[p][1]]; nv[bk] = w[P6[p][2]];
            sort_v_in_u(u, nv, a);
            uint64_t nk = pack_vec(nv, a);
            ++tot;
            if (nk == vk) {
                ++c_self;
            } else {
                req(lex_lt(nv, v, a), "S3 rewrite failed strict lex decrease");
                bool found = false;
                for (int q = 0; q < no; ++q) {
                    if (others[q].first == nk) { others[q].second++; found = true; break; }
                }
                if (!found) others[no++] = {nk, 1};
            }
        }
        req(tot == 6 && (c_self == 1 || c_self == 2 || c_self == 4), "S3 invalid c_self");
        std::vector<std::pair<uint64_t, Iv>> raw;
        for (int q = 0; q < no; ++q) {
            // Exact dyadic factor: -others[q].second / c_self (c_self in {1, 2, 4})
            Iv fac = iv::rat(-others[q].second, c_self);
            std::vector<std::pair<uint64_t, Iv>> sub = get(others[q].first);
            for (const auto& kv : sub) raw.push_back({kv.first, fac * kv.second});
        }
        std::stable_sort(raw.begin(), raw.end(), [](const auto& x, const auto& y) { return x.first < y.first; });
        std::vector<std::pair<uint64_t, Iv>> res;
        for (std::size_t i = 0; i < raw.size(); ) {
            uint64_t k = raw[i].first;
            Iv s(0.0, 0.0);
            while (i < raw.size() && raw[i].first == k) { s += raw[i].second; ++i; }
            req(s.valid(), "S3 invalid interval");
            if (!(s.lo == 0.0 && s.hi == 0.0)) res.push_back({k, s});
        }
        return cache.emplace(vk, std::move(res)).first->second;
    }
};

struct STKey {
    uint8_t a = 0;
    int8_t data[4 * MAXA]{};
    bool operator==(const STKey& o) const {
        return a == o.a && std::memcmp(data, o.data, static_cast<std::size_t>(4 * a)) == 0;
    }
};
struct STKeyHash {
    std::size_t operator()(const STKey& k) const {
        uint64_t h = 1469598103934665603ULL ^ k.a;
        const uint8_t* p = reinterpret_cast<const uint8_t*>(k.data);
        for (int i = 0; i < 4 * k.a; ++i) { h ^= p[i]; h *= 1099511628211ULL; }
        return static_cast<std::size_t>(h);
    }
};

struct StabElem {
    uint8_t rv;
    uint8_t ms[MAXA], mt[MAXA];
};

struct OrbitAcc {
    int a = 0, ns = 0, nt = 0;
    Pt S[MAXA]{}, T[MAXA]{};
    Pt ds[MAXA]{}, dt[MAXA]{};
    uint8_t u[MAXA]{};
    bool dbl_s = false, dbl_t = false;
    std::unordered_map<uint64_t, Iv> raw;
};

struct ResidualAcc {
    std::unordered_map<STKey, int, STKeyHash> st_map;
    std::vector<OrbitAcc> orbs;
    std::unordered_map<uint64_t, IvStraightener> straights;

    IvStraightener& get_st(const uint8_t* u, int a) {
        uint64_t uk = pack_vec(u, a);
        auto it = straights.find(uk);
        if (it != straights.end()) return it->second;
        IvStraightener s; s.a = a;
        for (int i = 0; i < a; ++i) s.u[i] = u[i];
        return straights.emplace(uk, std::move(s)).first->second;
    }

    static void make_key(const Pt* S, const Pt* T, int a, STKey& k) {
        k.a = static_cast<uint8_t>(a);
        for (int i = 0; i < a; ++i) {
            k.data[2 * i] = S[i].x; k.data[2 * i + 1] = S[i].y;
            k.data[2 * a + 2 * i] = T[i].x; k.data[2 * a + 2 * i + 1] = T[i].y;
        }
    }

    void add(const Arrow* d, int a, Iv coef) {
        if (coef.lo == 0.0 && coef.hi == 0.0) return;
        req(a >= 0 && a <= MAXA, "arrow count out of range");
        if (a == 0) {
            STKey key{};
            auto it = st_map.find(key);
            int oid;
            if (it == st_map.end()) {
                oid = static_cast<int>(orbs.size());
                OrbitAcc o; o.a = 0;
                orbs.push_back(std::move(o));
                st_map[key] = oid;
            } else oid = it->second;
            orbs[oid].raw[0] += coef;
            return;
        }
        Pt sS[MAXA]{}, sT[MAXA]{};
        for (int i = 0; i < a; ++i) { sS[i] = d[i].s; sT[i] = d[i].t; }
        isort(sS, a); isort(sT, a);
        // Pauli exclusion: >= 3 creations or annihilations at one site => W(d) == 0.
        for (int i = 0; i + 2 < a; ++i) {
            if (sS[i] == sS[i + 2] || sT[i] == sT[i + 2]) return;
        }
        STKey best{}, cand{};
        bool have = false;
        int brv = 0, bg = 0, bsx = 0, bsy = 0;
        Pt bS[MAXA]{}, bT[MAXA]{}, gS[MAXA]{}, gT[MAXA]{}, cS[MAXA]{}, cT[MAXA]{};
        for (int rv = 0; rv < 2; ++rv) {
            const Pt* src = rv ? sT : sS;
            const Pt* tgt = rv ? sS : sT;
            for (int g = 0; g < 8; ++g) {
                int mx = 127, my = 127;
                for (int i = 0; i < a; ++i) {
                    gS[i] = d4_act(src[i], g);
                    gT[i] = d4_act(tgt[i], g);
                    mx = std::min(mx, std::min(static_cast<int>(gS[i].x), static_cast<int>(gT[i].x)));
                    my = std::min(my, std::min(static_cast<int>(gS[i].y), static_cast<int>(gT[i].y)));
                }
                for (int i = 0; i < a; ++i) {
                    int sx = gS[i].x - mx, sy = gS[i].y - my;
                    int tx = gT[i].x - mx, ty = gT[i].y - my;
                    req(sx >= 0 && sx <= 120 && sy >= 0 && sy <= 120 &&
                        tx >= 0 && tx <= 120 && ty >= 0 && ty <= 120, "shifted coord overflow");
                    cS[i] = {static_cast<int8_t>(sx), static_cast<int8_t>(sy)};
                    cT[i] = {static_cast<int8_t>(tx), static_cast<int8_t>(ty)};
                }
                isort(cS, a); isort(cT, a);
                make_key(cS, cT, a, cand);
                if (!have || std::memcmp(cand.data, best.data, static_cast<std::size_t>(4 * a)) < 0) {
                    have = true; best = cand;
                    brv = rv; bg = g; bsx = -mx; bsy = -my;
                    for (int i = 0; i < a; ++i) { bS[i] = cS[i]; bT[i] = cT[i]; }
                }
            }
        }
        auto it = st_map.find(best);
        int oid;
        if (it == st_map.end()) {
            oid = static_cast<int>(orbs.size());
            OrbitAcc o; o.a = a;
            for (int i = 0; i < a; ++i) { o.S[i] = bS[i]; o.T[i] = bT[i]; }
            for (int i = 0; i < a; ++i) {
                if (i == 0 || bS[i] != bS[i - 1]) o.ds[o.ns++] = bS[i];
                else o.dbl_s = true;
                o.u[i] = static_cast<uint8_t>(o.ns - 1);
            }
            for (int i = 0; i < a; ++i) {
                if (i == 0 || bT[i] != bT[i - 1]) o.dt[o.nt++] = bT[i];
                else o.dbl_t = true;
            }
            orbs.push_back(std::move(o));
            st_map[best] = oid;
        } else oid = it->second;
        OrbitAcc& o = orbs[oid];
        std::pair<uint8_t, uint8_t> pr[MAXA];
        for (int i = 0; i < a; ++i) {
            Pt ps = d4_act(brv ? d[i].t : d[i].s, bg);
            Pt pt = d4_act(brv ? d[i].s : d[i].t, bg);
            ps = {static_cast<int8_t>(ps.x + bsx), static_cast<int8_t>(ps.y + bsy)};
            pt = {static_cast<int8_t>(pt.x + bsx), static_cast<int8_t>(pt.y + bsy)};
            auto is = std::lower_bound(o.ds, o.ds + o.ns, ps);
            auto jt = std::lower_bound(o.dt, o.dt + o.nt, pt);
            req(is != o.ds + o.ns && *is == ps && jt != o.dt + o.nt && *jt == pt, "orbit lookup failed");
            pr[i] = {static_cast<uint8_t>(is - o.ds), static_cast<uint8_t>(jt - o.dt)};
        }
        isort(pr, a);
        uint8_t v[MAXA]{};
        for (int i = 0; i < a; ++i) v[i] = pr[i].second;
        o.raw[pack_vec(v, a)] += coef;
    }

    // Finalize: average each orbit over stab(S, T), apply S_3 straightener, extract c0, mu, c2D, r0, r1.
    void finalize(Iv& rem_1, Iv& rem_n, Iv& rem_2D, double& r0_hi, double& r1_hi, std::size_t& n_basis) {
        rem_1 = Iv(0.0); rem_n = Iv(0.0); rem_2D = Iv(0.0);
        r0_hi = 0.0; r1_hi = 0.0; n_basis = 0;
        for (const OrbitAcc& o : orbs) {
            int a = o.a;
            if (a == 0) {
                for (const auto& kv : o.raw) rem_1 += kv.second;
                continue;
            }
            if (a == 1 && o.S[0] == Pt{0, 0} && o.T[0] == Pt{0, 0}) {
                for (const auto& kv : o.raw) rem_n += kv.second;
                continue;
            }
            if (a == 2 && o.S[0] == Pt{0, 0} && o.S[1] == Pt{0, 0} &&
                o.T[0] == Pt{0, 0} && o.T[1] == Pt{0, 0}) {
                for (const auto& kv : o.raw) rem_2D += kv.second;
                continue;
            }
            // Compute stabilizer of (o.S, o.T) under D4 x {id, rv} x translation.
            std::vector<StabElem> stab;
            Pt gS[MAXA]{}, gT[MAXA]{}, cS[MAXA]{}, cT[MAXA]{};
            for (int rv = 0; rv < 2; ++rv) {
                const Pt* src = rv ? o.T : o.S;
                const Pt* tgt = rv ? o.S : o.T;
                for (int g = 0; g < 8; ++g) {
                    int mx = 127, my = 127;
                    for (int i = 0; i < a; ++i) {
                        gS[i] = d4_act(src[i], g); gT[i] = d4_act(tgt[i], g);
                        mx = std::min(mx, std::min(static_cast<int>(gS[i].x), static_cast<int>(gT[i].x)));
                        my = std::min(my, std::min(static_cast<int>(gS[i].y), static_cast<int>(gT[i].y)));
                    }
                    for (int i = 0; i < a; ++i) {
                        cS[i] = {static_cast<int8_t>(gS[i].x - mx), static_cast<int8_t>(gS[i].y - my)};
                        cT[i] = {static_cast<int8_t>(gT[i].x - mx), static_cast<int8_t>(gT[i].y - my)};
                    }
                    isort(cS, a); isort(cT, a);
                    bool eq = true;
                    for (int i = 0; i < a; ++i) if (cS[i] != o.S[i] || cT[i] != o.T[i]) { eq = false; break; }
                    if (!eq) continue;
                    StabElem e{}; e.rv = static_cast<uint8_t>(rv);
                    const Pt* dst_s = rv ? o.dt : o.ds; int nds = rv ? o.nt : o.ns;
                    const Pt* dst_t = rv ? o.ds : o.dt; int ndt = rv ? o.ns : o.nt;
                    for (int i = 0; i < o.ns; ++i) {
                        Pt p = d4_act(o.ds[i], g);
                        p = {static_cast<int8_t>(p.x - mx), static_cast<int8_t>(p.y - my)};
                        auto it = std::lower_bound(dst_s, dst_s + nds, p);
                        req(it != dst_s + nds && *it == p, "stab source lookup failed");
                        e.ms[i] = static_cast<uint8_t>(it - dst_s);
                    }
                    for (int i = 0; i < o.nt; ++i) {
                        Pt p = d4_act(o.dt[i], g);
                        p = {static_cast<int8_t>(p.x - mx), static_cast<int8_t>(p.y - my)};
                        auto it = std::lower_bound(dst_t, dst_t + ndt, p);
                        req(it != dst_t + ndt && *it == p, "stab target lookup failed");
                        e.mt[i] = static_cast<uint8_t>(it - dst_t);
                    }
                    stab.push_back(e);
                }
            }
            req(!stab.empty() && (16 % stab.size() == 0), "invalid stabilizer size");
            // Average raw over stab (|stab| in {1, 2, 4, 8, 16}, exact power of 2).
            std::map<uint64_t, Iv> avg;
            Iv inv_s = iv::rat(1, static_cast<int64_t>(stab.size()));
            for (const auto& kv : o.raw) {
                uint8_t v[MAXA]{};
                for (int i = 0; i < a; ++i) v[i] = static_cast<uint8_t>((kv.first >> (4 * i)) & 15);
                Iv w = kv.second * inv_s;
                for (const auto& e : stab) {
                    std::pair<uint8_t, uint8_t> pr[MAXA];
                    if (!e.rv) for (int i = 0; i < a; ++i) pr[i] = {e.ms[o.u[i]], e.mt[v[i]]};
                    else       for (int i = 0; i < a; ++i) pr[i] = {e.mt[v[i]], e.ms[o.u[i]]};
                    isort(pr, a);
                    uint8_t nv[MAXA]{};
                    for (int i = 0; i < a; ++i) nv[i] = pr[i].second;
                    avg[pack_vec(nv, a)] += w;
                }
            }
            // Apply certified S_3 straightener.
            IvStraightener& st = get_st(o.u, a);
            std::map<uint64_t, Iv> red;
            for (const auto& kv : avg) {
                if (kv.second.lo == 0.0 && kv.second.hi == 0.0) continue;
                for (const auto& sv : st.get(kv.first)) {
                    red[sv.first] += kv.second * sv.second;
                }
            }
            // Exact Cauchy-Schwarz + (weighted) AM-GM + telescoping bound:
            //   |w(W(d))| <= sqrt(A_s * A_t), where A_s = b0_s + b1_s * w(D),
            //   (b0, b1) = (0, 2^{ns}) if repeated site, else (1, 2^a - 1).
            //   If dbl_s == dbl_t: sqrt(A_s * A_t) <= 0.5 * A_s + 0.5 * A_t.
            //   If exactly one has a repeated site: sqrt(A_dbl * A_sng) <= A_dbl + 0.25 * A_sng
            //   (since (sqrt(A_dbl) - 0.5 * sqrt(A_sng))^2 >= 0; all weights exact in binary64).
            double b0_s = o.dbl_s ? 0.0 : 1.0;
            double b1_s = o.dbl_s ? static_cast<double>(1 << o.ns) : static_cast<double>((1 << a) - 1);
            double b0_t = o.dbl_t ? 0.0 : 1.0;
            double b1_t = o.dbl_t ? static_cast<double>(1 << o.nt) : static_cast<double>((1 << a) - 1);
            double w0, w1;
            if (o.dbl_s == o.dbl_t) {
                w0 = 0.5 * (b0_s + b0_t);  // exact (0 or 1)
                w1 = 0.5 * (b1_s + b1_t);  // exact (<= 1023)
            } else if (o.dbl_s) {
                w0 = 0.25;                 // exact
                w1 = b1_s + 0.25 * b1_t;   // exact (<= 767.75)
            } else {
                w0 = 0.25;                 // exact
                w1 = b1_t + 0.25 * b1_s;   // exact (<= 767.75)
            }
            for (const auto& kv : red) {
                req(kv.second.valid(), "invalid reduced residual interval");
                double m = kv.second.mag();
                if (w0 > 0.0) r0_hi = iv::add_up(r0_hi, iv::mul_up(m, w0));
                r1_hi = iv::add_up(r1_hi, iv::mul_up(m, w1));
                ++n_basis;
            }
        }
    }
};

// Exact Wick/CAR contractions for kind-0 O_t(y0, L) = W(L) c_{y0,t} (= (-1)^|L| nst(L; c_{y0,t})).
void emit_P0(const Arrow& w, const Arrow* L, int iL, int nL,
             const Arrow* M, int nM, uint32_t usedM,
             Arrow* acc, int nacc, bool skip_unc,
             ResidualAcc& ra, Iv scale) {
    if (iL == nL) {
        if (skip_unc && usedM == 0) return;
        Arrow d[MAXA]; int nd = 0;
        req(1 + nacc + nM <= MAXA, "P0 arrow overflow");
        d[nd++] = w;
        for (int i = 0; i < nacc; ++i) d[nd++] = acc[i];
        for (int j = 0; j < nM; ++j) if (!(usedM & (1u << j))) d[nd++] = M[j];
        ra.add(d, nd, scale);
        return;
    }
    Arrow a = L[iL];
    acc[nacc] = {a.t, a.s};
    emit_P0(w, L, iL + 1, nL, M, nM, usedM, acc, nacc + 1, skip_unc, ra, scale);
    for (int j = 0; j < nM; ++j) {
        if (!(usedM & (1u << j)) && M[j].s == a.s) {
            acc[nacc] = {a.t, M[j].t};
            emit_P0(w, L, iL + 1, nL, M, nM, usedM | (1u << j), acc, nacc + 1, skip_unc, ra, scale);
        }
    }
}

void emit_PW(const Arrow* L, int iL, int nL,
             const Arrow* M, int nM, uint32_t usedM,
             Arrow* acc, int nacc,
             ResidualAcc& ra, Iv scale) {
    if (iL == nL) {
        Arrow d[MAXA]; int nd = 0;
        req(nacc + nM <= MAXA, "PW arrow overflow");
        for (int i = 0; i < nacc; ++i) d[nd++] = acc[i];
        for (int j = 0; j < nM; ++j) if (!(usedM & (1u << j))) d[nd++] = {M[j].t, M[j].s};
        ra.add(d, nd, scale);
        return;
    }
    Arrow a = L[iL];
    acc[nacc] = a;
    emit_PW(L, iL + 1, nL, M, nM, usedM, acc, nacc + 1, ra, scale);
    for (int j = 0; j < nM; ++j) {
        if (!(usedM & (1u << j)) && M[j].t == a.t) {
            acc[nacc] = {a.s, M[j].s};
            emit_PW(L, iL + 1, nL, M, nM, usedM | (1u << j), acc, nacc + 1, ra, scale);
        }
    }
}

void emit_P1(Pt y0, Pt z0, const Arrow* L, int iL, int nL,
             const Arrow* M, int nM, uint32_t usedM,
             Arrow* acc, int nacc, bool skip_unc,
             ResidualAcc& ra, Iv scale) {
    if (iL == nL) {
        req(1 + nacc + nM <= MAXA, "P1 arrow overflow");
        Arrow d[MAXA];
        if (!(skip_unc && usedM == 0)) {
            int nd = 0; d[nd++] = {z0, y0};
            for (int i = 0; i < nacc; ++i) d[nd++] = acc[i];
            for (int j = 0; j < nM; ++j) if (!(usedM & (1u << j))) d[nd++] = {M[j].t, M[j].s};
            ra.add(d, nd, -scale);
        }
        for (int j = 0; j < nM; ++j) {
            if (!(usedM & (1u << j)) && M[j].t == y0) {
                int nd = 0; d[nd++] = {z0, M[j].s};
                for (int i = 0; i < nacc; ++i) d[nd++] = acc[i];
                for (int k = 0; k < nM; ++k) if (k != j && !(usedM & (1u << k))) d[nd++] = {M[k].t, M[k].s};
                ra.add(d, nd, -scale);
            }
        }
        if (y0 == z0) {
            int nd = 0;
            for (int i = 0; i < nacc; ++i) d[nd++] = acc[i];
            for (int j = 0; j < nM; ++j) if (!(usedM & (1u << j))) d[nd++] = {M[j].t, M[j].s};
            ra.add(d, nd, 2.0 * scale);
        }
        return;
    }
    Arrow a = L[iL];
    acc[nacc] = a;
    emit_P1(y0, z0, L, iL + 1, nL, M, nM, usedM, acc, nacc + 1, skip_unc, ra, scale);
    for (int j = 0; j < nM; ++j) {
        if (!(usedM & (1u << j)) && M[j].t == a.t) {
            acc[nacc] = {a.s, M[j].s};
            emit_P1(y0, z0, L, iL + 1, nL, M, nM, usedM | (1u << j), acc, nacc + 1, skip_unc, ra, scale);
        }
    }
    if (a.t == z0) {
        Arrow R2[MAXA]; int nr = 0;
        for (int k = iL + 1; k < nL; ++k) R2[nr++] = L[k];
        R2[nr++] = {a.s, y0};
        emit_PW(R2, 0, nr, M, nM, usedM, acc, nacc, ra, -scale);
    }
}

struct Term {
    int64_t c_num;  // scaled to common denominator 2^20 for exact D4 matching
    Iv c_iv;
    Pt y0;
    std::vector<Arrow> L;
};
struct PolyOp {
    std::vector<Term> terms;
    std::vector<Pt> srcs, tgts;
};

std::string poly_key_exact(const std::vector<Term>& ts, int sign) {
    std::vector<std::pair<std::string, int64_t>> items;
    for (const auto& t : ts) {
        std::string k;
        k.push_back(static_cast<char>(t.y0.x));
        k.push_back(static_cast<char>(t.y0.y));
        std::vector<Arrow> L = t.L;
        std::sort(L.begin(), L.end());
        k.push_back(static_cast<char>(L.size()));
        for (const auto& a : L) {
            k.push_back(static_cast<char>(a.s.x)); k.push_back(static_cast<char>(a.s.y));
            k.push_back(static_cast<char>(a.t.x)); k.push_back(static_cast<char>(a.t.y));
        }
        items.push_back({k, sign * t.c_num});
    }
    std::sort(items.begin(), items.end());
    std::string out;
    for (std::size_t i = 0; i < items.size(); ) {
        std::string k = items[i].first;
        __int128 s = 0;
        while (i < items.size() && items[i].first == k) { s += items[i].second; ++i; }
        req(s > -(static_cast<__int128>(1) << 60) && s < (static_cast<__int128>(1) << 60), "poly coef overflow");
        int64_t s64 = static_cast<int64_t>(s);
        if (s64 != 0) {
            out += k;
            char buf[8]; std::memcpy(buf, &s64, 8); out.append(buf, 8);
        }
    }
    return out;
}

inline uint64_t pack_abr(int a, int b, int rx, int ry) {
    return (static_cast<uint64_t>(static_cast<uint16_t>(a)) << 40) |
           (static_cast<uint64_t>(static_cast<uint16_t>(b)) << 24) |
           (static_cast<uint64_t>(static_cast<uint8_t>(rx + 64)) << 8) |
           static_cast<uint64_t>(static_cast<uint8_t>(ry + 64));
}

struct Entry { int16_t a, b, rx, ry; int32_t mult; };
struct SpItem { int32_t ri, ab, eid; int8_t sg; };
struct IbzPt { int h1, h2, w; };  // k = pi * h / M = 2*pi * h / (2*M)

// Exact integer-coefficient Pauli check and commutators [T, O], [2 V_0, O] for kind-0 ops.
// All c_num are scaled by 2^20; zero floating-point tolerance dropping.
bool pauli_ok_k0(Pt y0, const std::vector<Arrow>& L) {
    Pt cr[MAXA + 2], an[MAXA + 2];
    int nc = 0, na = 0;
    an[na++] = y0;
    for (const auto& a : L) { cr[nc++] = a.s; an[na++] = a.t; }
    isort(cr, nc); isort(an, na);
    for (int i = 0; i + 2 < nc; ++i) if (cr[i] == cr[i + 2]) return false;
    for (int i = 0; i + 2 < na; ++i) if (an[i] == an[i + 2]) return false;
    return true;
}

PolyOp finalize_poly_k0(std::vector<std::pair<Term, __int128>>& raw) {
    std::map<std::string, std::pair<Term, __int128>> mp;
    for (auto& kv : raw) {
        if (kv.second == 0) continue;
        Term tt = kv.first;
        if (!pauli_ok_k0(tt.y0, tt.L)) continue;
        std::sort(tt.L.begin(), tt.L.end());
        std::string k;
        k.push_back(static_cast<char>(tt.y0.x));
        k.push_back(static_cast<char>(tt.y0.y));
        k.push_back(static_cast<char>(tt.L.size()));
        for (const auto& a : tt.L) {
            k.push_back(static_cast<char>(a.s.x)); k.push_back(static_cast<char>(a.s.y));
            k.push_back(static_cast<char>(a.t.x)); k.push_back(static_cast<char>(a.t.y));
        }
        auto it = mp.find(k);
        if (it == mp.end()) mp.emplace(std::move(k), std::make_pair(std::move(tt), kv.second));
        else it->second.second += kv.second;
    }
    PolyOp out;
    const double p20 = pow2_exact(-20);
    const __int128 lim = static_cast<__int128>(1) << 60;
    for (auto& kv : mp) {
        __int128 s = kv.second.second;
        if (s == 0) continue;
        req(s > -lim && s < lim, "commutator poly coef overflow");
        Term tt = std::move(kv.second.first);
        tt.c_num = static_cast<int64_t>(s);
        tt.c_iv = iv_from_i64(tt.c_num) * p20;
        out.tgts.push_back(tt.y0);
        for (const auto& a : tt.L) { out.srcs.push_back(a.s); out.tgts.push_back(a.t); }
        out.terms.push_back(std::move(tt));
    }
    auto uniq = [](std::vector<Pt>& v) {
        std::sort(v.begin(), v.end());
        v.erase(std::unique(v.begin(), v.end()), v.end());
    };
    uniq(out.srcs); uniq(out.tgts);
    return out;
}

const int DX4[4] = {1, -1, 0, 0};
const int DY4[4] = {0, 0, 1, -1};

PolyOp comm_T_k0(const PolyOp& op) {
    // T = -sum_{x, e, s} c^+_{x+e, s} c_{x, s}: [T, c_y] = +sum_e c_{y+e}, [T, c^+_x] = -sum_e c^+_{x+e}.
    std::vector<std::pair<Term, __int128>> raw;
    for (const auto& t : op.terms) {
        __int128 cn = static_cast<__int128>(t.c_num);
        for (int e = 0; e < 4; ++e) {
            Pt d{static_cast<int8_t>(DX4[e]), static_cast<int8_t>(DY4[e])};
            { Term nt = t; nt.y0 = add_pt(t.y0, d); raw.emplace_back(std::move(nt), cn); }
            for (std::size_t i = 0; i < t.L.size(); ++i) {
                { Term nt = t; nt.L[i].t = add_pt(t.L[i].t, d); raw.emplace_back(std::move(nt), cn); }
                { Term nt = t; nt.L[i].s = add_pt(t.L[i].s, d); raw.emplace_back(std::move(nt), -cn); }
            }
        }
    }
    return finalize_poly_k0(raw);
}

PolyOp comm_2V0_k0(const PolyOp& op) {
    // 2 V_0 = sum_z (n_z^2 - 2 n_z); O_t = W(L) c_{y0, t}:
    // [2 V_0, O] = sum_{z: q_z != 0} [ (q_z^2 - 2 q_z + 2 q_z m_t(z)) O + 2 q_z W(L u {(z,z)}) c_{y0,t} ].
    std::vector<std::pair<Term, __int128>> raw;
    for (const auto& t : op.terms) {
        if (!pauli_ok_k0(t.y0, t.L)) continue;
        __int128 cn = static_cast<__int128>(t.c_num);
        Pt sites[2 * MAXA + 2]; int ns = 0;
        sites[ns++] = t.y0;
        for (const auto& a : t.L) { sites[ns++] = a.s; sites[ns++] = a.t; }
        isort(sites, ns);
        ns = static_cast<int>(std::unique(sites, sites + ns) - sites);
        int diag = 0;
        for (int i = 0; i < ns; ++i) {
            Pt z = sites[i];
            int ms = 0, mt = (t.y0 == z) ? 1 : 0;
            for (const auto& a : t.L) {
                if (a.s == z) ++ms;
                if (a.t == z) ++mt;
            }
            int q = ms - mt;
            if (q == 0) continue;
            diag += q * q - 2 * q + 2 * q * mt;
            if (ms < 2 && mt < 2) {
                Term nt = t;
                nt.L.push_back({z, z});
                raw.emplace_back(std::move(nt), static_cast<__int128>(2 * q) * cn);
            }
        }
        if (diag != 0) raw.emplace_back(t, static_cast<__int128>(diag) * cn);
    }
    return finalize_poly_k0(raw);
}

void emit_pair_k0(const PolyOp& oa, const PolyOp& ob, Pt r, int mode, ResidualAcc& ra, Iv wt) {
    // mode == 0: P0 + P1 (skip_unc = true); mode == 1: P0 - P1 (skip_unc = false).
    if (wt.lo == 0.0 && wt.hi == 0.0) return;
    Arrow M_sh[MAXA], acc[MAXA];
    const bool sk = (mode == 0);
    for (const auto& ta : oa.terms) {
        int nL = static_cast<int>(ta.L.size());
        for (const auto& tb : ob.terms) {
            Iv c = wt * ta.c_iv * tb.c_iv;
            if (c.lo == 0.0 && c.hi == 0.0) continue;
            Pt z0 = add_pt(tb.y0, r);
            int nM = static_cast<int>(tb.L.size());
            for (int j = 0; j < nM; ++j) M_sh[j] = {add_pt(tb.L[j].s, r), add_pt(tb.L[j].t, r)};
            emit_P0({ta.y0, z0}, ta.L.data(), 0, nL, M_sh, nM, 0, acc, 0, sk, ra, c);
            emit_P1(ta.y0, z0, ta.L.data(), 0, nL, M_sh, nM, 0, acc, 0, sk, ra, sk ? c : (-c));
        }
    }
}

struct SavedStab {
    bool valid = false;
    int s_max = 0;
    std::vector<PolyOp> ops, Tops, Vops;
};

std::vector<IbzPt> build_ibz_any(int M, bool shifted) {
    req(M >= 2 && M <= 4096, "IBZ M out of range");
    const int M2 = 2 * M;
    const int sh = shifted ? 1 : 0;
    std::vector<IbzPt> out;
    std::vector<uint8_t> cov(static_cast<std::size_t>(M) * M, 0);
    int64_t tot = 0;
    for (int h1 = sh; h1 <= M; h1 += 2) {
        for (int h2 = sh; h2 <= h1; h2 += 2) {
            std::pair<int, int> seen[8]; int ns = 0;
            for (int g = 0; g < 8; ++g) {
                int x = (g >= 4) ? -h1 : h1, y = h2, gx, gy;
                switch (g & 3) {
                    case 0: gx = x; gy = y; break;
                    case 1: gx = -y; gy = x; break;
                    case 2: gx = -x; gy = -y; break;
                    default: gx = y; gy = -x; break;
                }
                gx = ((gx % M2) + M2) % M2;
                gy = ((gy % M2) + M2) % M2;
                req((gx & 1) == sh && (gy & 1) == sh, "IBZ parity mismatch");
                bool dup = false;
                for (int i = 0; i < ns; ++i) if (seen[i].first == gx && seen[i].second == gy) { dup = true; break; }
                if (!dup) {
                    std::size_t ci = static_cast<std::size_t>((gx - sh) / 2) * M + static_cast<std::size_t>((gy - sh) / 2);
                    req(cov[ci] == 0, "IBZ orbit overlap");
                    cov[ci] = 1;
                    seen[ns++] = {gx, gy};
                }
            }
            out.push_back({h1, h2, ns});
            tot += ns;
        }
    }
    req(tot == static_cast<int64_t>(M) * M, "IBZ weight sum mismatch");
    return out;
}

void to_eo_iv(std::vector<Iv>& M, int N, int nfp, int np, Iv is2) {
    if (np == 0) return;
    const int ne = nfp + np;
    for (int i = 0; i < N; ++i) {
        Iv* r = M.data() + static_cast<std::size_t>(i) * N;
        for (int j = 0; j < np; ++j) {
            Iv x = r[nfp + j], y = r[ne + j];
            r[nfp + j] = (x + y) * is2;
            r[ne + j] = (x - y) * is2;
        }
    }
    for (int i = 0; i < np; ++i) {
        Iv* ra = M.data() + static_cast<std::size_t>(nfp + i) * N;
        Iv* rb = M.data() + static_cast<std::size_t>(ne + i) * N;
        for (int j = 0; j < N; ++j) {
            Iv x = ra[j], y = rb[j];
            ra[j] = (x + y) * is2;
            rb[j] = (x - y) * is2;
        }
    }
}

void fread_exact(FILE* f, void* buf, std::size_t n, const char* what) {
    if (n == 0) return;
    req(std::fread(buf, 1, n, f) == n, what);
}

// Split int64 u (|u| < 2^52 - 2^26) into exact u = hi * 2^26 + lo with |hi| < 2^26, 0 <= lo < 2^26.
void split_u_2limb(const int64_t* u, std::size_t n, int32_t* hi, int32_t* lo) {
    constexpr int64_t BASE = 1LL << 26;
    constexpr int64_t ULIM = (1LL << 52) - BASE;
    constexpr uint64_t MASK = static_cast<uint64_t>(BASE - 1LL);
    for (std::size_t i = 0; i < n; ++i) {
        int64_t v = u[i];
        req(v > -ULIM && v < ULIM, "factor entry exceeds 2^52 - 2^26");
        int64_t l = static_cast<int64_t>(static_cast<uint64_t>(v) & MASK);
        int64_t h = (v - l) / BASE;
        req(h > -BASE && h < BASE && h * BASE + l == v, "2-limb split check failed");
        hi[i] = static_cast<int32_t>(h);
        lo[i] = static_cast<int32_t>(l);
    }
}


struct FileDigest {
    uint64_t size = 0;
    uint64_t h1 = 1469598103934665603ULL;
    uint64_t h2 = 0x9e3779b97f4a7c15ULL;
};

FileDigest compute_file_digest_stream(FILE* f) {
    req(f != nullptr, "cannot open certificate for digest");
    FileDigest d;
    uint8_t buf[65536];
    for (;;) {
        std::size_t n = std::fread(buf, 1, sizeof(buf), f);
        if (n == 0) break;
        d.size += static_cast<uint64_t>(n);
        for (std::size_t i = 0; i < n; ++i) {
            d.h1 ^= buf[i];
            d.h1 *= 1099511628211ULL;
            d.h2 = (d.h2 ^ (static_cast<uint64_t>(buf[i]) + 0x517cc1b727220a95ULL)) * 0xbf58476d1ce4e5b9ULL;
            d.h2 ^= (d.h2 >> 29);
        }
    }
    req(std::feof(f) && !std::ferror(f), "read error during digest");
    return d;
}

constexpr uint64_t SHARD_MAGIC = 0x4850535348524431ULL;  // "HPSSHRD1"

struct ShardHdr {
    uint64_t magic;
    uint64_t cert_size;
    uint64_t cert_h1;
    uint64_t cert_h2;
    int64_t bi;
    int64_t k_tot;
    int64_t k0;
    int64_t k1;
    int64_t nA;
    double max_eta;
    double max_tr_eta;
    double eta_c_blk;
};
static_assert(sizeof(ShardHdr) == 96, "unexpected ShardHdr layout");
static_assert(sizeof(Iv) == 16, "unexpected Iv layout");

int64_t parse_i64_arg(const char* s) {
    if (s[0] == '\0') {
        std::fprintf(stderr, "invalid integer argument: empty\n");
        std::exit(2);
    }
    for (const char* p = s; *p != '\0'; ++p) {
        if (*p < '0' || *p > '9') {
            std::fprintf(stderr, "invalid integer argument: %s\n", s);
            std::exit(2);
        }
    }
    errno = 0;
    char* end = nullptr;
    long long v = std::strtoll(s, &end, 10);
    if (errno == ERANGE || end == nullptr || *end != '\0' ||
        v < 0 || v > std::numeric_limits<int64_t>::max()) {
        std::fprintf(stderr, "invalid integer argument: %s\n", s);
        std::exit(2);
    }
    return static_cast<int64_t>(v);
}

}  // namespace

static int run_main(int argc, char** argv) {
    enum class RunMode { kSingle, kShard, kMerge };
    RunMode run_mode = RunMode::kSingle;
    const char* cert_path = nullptr;
    int64_t shard_bi = -1, shard_k0 = 0, shard_k1 = 0;
    const char* shard_out = nullptr;
    const char* merge_list = nullptr;
    if (argc == 2) {
        cert_path = argv[1];
    } else if (argc == 7 && std::strcmp(argv[1], "--shard") == 0) {
        run_mode = RunMode::kShard;
        cert_path = argv[2];
        shard_bi = parse_i64_arg(argv[3]);
        shard_k0 = parse_i64_arg(argv[4]);
        shard_k1 = parse_i64_arg(argv[5]);
        shard_out = argv[6];
        if (shard_bi < 0 || shard_k0 < 0 || shard_k1 <= shard_k0) {
            std::fprintf(stderr, "invalid shard range\n");
            return 2;
        }
    } else if (argc == 4 && std::strcmp(argv[1], "--merge") == 0) {
        run_mode = RunMode::kMerge;
        cert_path = argv[2];
        merge_list = argv[3];
    } else {
        std::fprintf(stderr,
                     "Usage: verify_ps <cert.hps1>\n"
                     "       verify_ps --shard <cert.hps1> <bi> <k0> <k1> <out.shard>\n"
                     "       verify_ps --merge <cert.hps1> <shard_list.txt>\n");
        return 2;
    }
    FileDigest cert_dig;
    std::vector<std::string> merge_paths;
    if (run_mode == RunMode::kMerge) {
        FILE* fl = std::fopen(merge_list, "rb");
        req(fl != nullptr, "cannot open shard list");
        std::string cur_line;
        for (;;) {
            int ch = std::fgetc(fl);
            if (ch == EOF || ch == '\n') {
                while (!cur_line.empty() && cur_line.back() == '\r') cur_line.pop_back();
                if (!cur_line.empty()) {
                    req(merge_paths.size() < 1000000, "too many shard paths");
                    merge_paths.push_back(std::move(cur_line));
                    cur_line.clear();
                }
                if (ch == EOF) break;
                continue;
            }
            req(ch != '\0', "embedded NUL byte in shard list");
            req(cur_line.size() < 4095, "shard list line too long");
            cur_line.push_back(static_cast<char>(ch));
        }
        req(std::feof(fl) && !std::ferror(fl), "error reading shard list");
        std::fclose(fl);
        req(!merge_paths.empty(), "empty shard list");
    }
    req(iv::init_upward(), "FE_UPWARD initialization failed");
#if defined(__GNUC__) || defined(__clang__)
    asm volatile("" ::: "memory");
#endif

    // Certified pi via Machin's formula: pi = 4 * (4 * atan(1/5) - atan(1/239)).
    Iv pi = 4.0 * (4.0 * atan_inv(5) - atan_inv(239));
    req(pi.valid() && pi.lo > 3.141592653589 && pi.hi < 3.141592653591, "pi sanity failed");
    Iv is2 = inv_sqrt2_iv();

    FILE* fc = std::fopen(cert_path, "rb");
    req(fc != nullptr, "cannot open certificate file");
    uint64_t fc_size = 0;
    bool have_fc_size = false;
    if (std::fseek(fc, 0, SEEK_END) == 0) {
        long sz = std::ftell(fc);
        if (sz >= 0 && std::fseek(fc, 0, SEEK_SET) == 0) {
            fc_size = static_cast<uint64_t>(sz);
            have_fc_size = true;
        } else {
            req(false, "cannot rewind certificate file");
        }
    }
    if (run_mode != RunMode::kSingle) {
        req(have_fc_size, "certificate must be seekable in shard/merge mode");
        cert_dig = compute_file_digest_stream(fc);
        req(cert_dig.size == fc_size, "certificate size changed during digest");
        req(std::fseek(fc, 0, SEEK_SET) == 0, "cannot rewind certificate after digest");
    }

    int64_t hdr[12];
    fread_exact(fc, hdr, sizeof(hdr), "short header");
    req(hdr[0] == 0x48505331 && hdr[1] == 1, "bad HPS1 magic/version");
    const int64_t mode = hdr[2];
    req(mode == 1 || mode == 2, "invalid HPS1 mode");
    const int64_t Ua_num = hdr[3], Ua_den = hdr[4];
    const int64_t Ub_num = hdr[5], Ub_den = hdr[6];
    const int64_t nlo_num = hdr[7], nlo_den = hdr[8];
    const int64_t ncap_num = hdr[9], ncap_den = hdr[10];
    const int64_t nb = hdr[11];
    req(Ua_den > 0 && Ua_num > 0 && Ua_den <= MAX_RAT && Ua_num <= MAX_RAT, "invalid U_a (must be in (0, 10^12])");
    req(Ub_den >= 0 && Ub_num >= 0 && Ub_den <= MAX_RAT && Ub_num <= MAX_RAT, "invalid U_b/lam range");
    req(nlo_den > 0 && ncap_den > 0 && nlo_den <= MAX_RAT && ncap_den <= MAX_RAT, "invalid n denominator");
    req(nlo_num >= 0 && ncap_num >= 0 && nlo_num <= 2 * MAX_RAT && ncap_num <= 2 * MAX_RAT, "invalid n numerator");
    req(static_cast<__int128>(nlo_num) * ncap_den <= static_cast<__int128>(ncap_num) * nlo_den, "n_lo > n_cap");
    req(static_cast<__int128>(ncap_num) <= 2 * static_cast<__int128>(ncap_den), "n_cap > 2");
    req(nb >= 1 && nb <= 16, "invalid n_blocks");
    if (run_mode == RunMode::kShard) req(shard_bi < nb, "shard bi out of range");

    const bool is_inf = (mode == 1 && Ub_den == 0);
    if (mode == 1) {
        if (is_inf) {
            req(Ub_num == 0, "Ub_num must be 0 when Ub_den == 0 (+inf)");
        } else {
            req(Ub_den > 0 && static_cast<__int128>(Ub_num) * Ua_den >= static_cast<__int128>(Ua_num) * Ub_den,
                "invalid U_b (need U_b >= U_a)");
        }
    } else {
        req(Ub_den > 0 && Ub_num >= 0, "invalid lam (need >= 0)");
        req(nlo_num == 0, "mode 2 requires n_lo == 0");
        req(static_cast<__int128>(ncap_num) * 8 == static_cast<__int128>(7) * ncap_den,
            "mode 2 requires n_cap == 7/8");
    }

    const Iv Ua_iv = iv_rat_i64(Ua_num, Ua_den);
    const Iv Ub_iv = is_inf ? Iv(0.0) : iv_rat_i64(Ub_num, Ub_den);
    const Iv cV_a = 0.5 * Ua_iv;
    const Iv cV_b = is_inf ? Iv(0.5) : (0.5 * Ub_iv);
    const Iv nlo_iv = iv_rat_i64(nlo_num, nlo_den);
    const Iv ncap_iv = iv_rat_i64(ncap_num, ncap_den);

    // Mode 1: ra_a, ra_b accumulate +coeff_SOS (0 <= coeff @ m); prove sup_a < 0 and sup_b < 0.
    // Mode 2: ra_a accumulates target - coeff_SOS (target >= rem @ m); prove lb > RHS_L^{aff}(U_1).
    ResidualAcc ra_a, ra_b;
    int64_t L0_max = 4;
    int64_t R0 = 0, p_shift = 0, L0_req = 0, M_quad = 0;
    std::vector<int64_t> p_int;
    std::vector<Iv> p_iv;

    if (mode == 1) {
        int64_t has_eup = 0;
        fread_exact(fc, &has_eup, 8, "short has_eup");
        req(has_eup == 0, "unsupported has_eup");
    } else {
        int64_t sh4[4];
        fread_exact(fc, sh4, sizeof(sh4), "short mode-2 subheader");
        R0 = sh4[0]; p_shift = sh4[1]; L0_req = sh4[2]; M_quad = sh4[3];
        req(R0 >= 0 && R0 <= 15, "invalid R0");
        req(p_shift >= 0 && p_shift <= 50, "invalid p_shift");
        req(L0_req >= 16 && L0_req <= 1000000000000LL && (L0_req % 4 == 0), "invalid L0_req");
        if (R0 == 0 && Ub_num == 0) {
            req(M_quad == 0, "M_quad must be 0 for R0=0, lam=0");
        } else {
            req(M_quad >= 64 && M_quad <= 4096 && (M_quad % 2 == 0), "invalid M_quad");
        }
        const int side = static_cast<int>(2 * R0 + 1);
        p_int.resize(static_cast<std::size_t>(side) * side);
        fread_exact(fc, p_int.data(), p_int.size() * 8, "short p_int");
        const int64_t PLIM = 1LL << 40;
        bool any_nz = false;
        auto pidx = [R0, side](int x, int y) -> std::size_t {
            return static_cast<std::size_t>(x + static_cast<int>(R0)) * side +
                   static_cast<std::size_t>(y + static_cast<int>(R0));
        };
        for (int rx = -static_cast<int>(R0); rx <= static_cast<int>(R0); ++rx) {
            for (int ry = -static_cast<int>(R0); ry <= static_cast<int>(R0); ++ry) {
                int64_t v = p_int[pidx(rx, ry)];
                req(v > -PLIM && v < PLIM, "p_int out of range");
                if (v != 0) any_nz = true;
                for (int g = 0; g < 8; ++g) {
                    Pt gr = d4_act({static_cast<int8_t>(rx), static_cast<int8_t>(ry)}, g);
                    req(p_int[pidx(gr.x, gr.y)] == v, "p_int not D4-invariant");
                }
            }
        }
        req(any_nz, "p_int identically zero");
        if (R0 == 0 && Ub_num == 0) {
            req(p_int[0] == 1 && p_shift == 0, "R0=0, lam=0 requires p_0 = 1, p_shift = 0");
        }
        const double p_pow = pow2_exact(-static_cast<int>(p_shift));
        p_iv.resize(p_int.size());
        for (std::size_t i = 0; i < p_int.size(); ++i) p_iv[i] = iv_from_i64(p_int[i]) * p_pow;

        // Exact convolution w_r = sum_s p_s p_{r - s} so w(k) = P(k)^2 >= 0 for all k in T^2.
        const int R = static_cast<int>(2 * R0);
        const int wside = 2 * R + 1;
        std::vector<__int128> w_int(static_cast<std::size_t>(wside) * wside, 0);
        for (int sx = -static_cast<int>(R0); sx <= static_cast<int>(R0); ++sx) {
            for (int sy = -static_cast<int>(R0); sy <= static_cast<int>(R0); ++sy) {
                int64_t ps = p_int[pidx(sx, sy)];
                if (ps == 0) continue;
                for (int tx = -static_cast<int>(R0); tx <= static_cast<int>(R0); ++tx) {
                    for (int ty = -static_cast<int>(R0); ty <= static_cast<int>(R0); ++ty) {
                        int64_t pt = p_int[pidx(tx, ty)];
                        if (pt == 0) continue;
                        std::size_t wi = static_cast<std::size_t>(sx + tx + R) * wside +
                                         static_cast<std::size_t>(sy + ty + R);
                        w_int[wi] += static_cast<__int128>(ps) * static_cast<__int128>(pt);
                    }
                }
            }
        }
        const double w_pow = pow2_exact(-2 * static_cast<int>(p_shift));
        // Add lam * (T + U_1 D) / V
        if (Ub_num > 0) {
            Arrow a_h = {{0, 0}, {1, 0}};
            ra_a.add(&a_h, 1, (-4.0) * Ub_iv);
            Arrow a_d[2] = {{{0, 0}, {0, 0}}, {{0, 0}, {0, 0}}};
            ra_a.add(a_d, 2, 0.5 * Ua_iv * Ub_iv);
        }
        // Add H_w(U_1) = sum_r w_r [ -sum_e W(0, r+e) - (U_1/2) W(0, r) + U_1 W((0,0),(0,r)) ]
        for (int rx = -R; rx <= R; ++rx) {
            for (int ry = -R; ry <= R; ++ry) {
                __int128 wv = w_int[static_cast<std::size_t>(rx + R) * wside + static_cast<std::size_t>(ry + R)];
                if (wv == 0) continue;
                Iv wr = iv_from_i128(wv) * w_pow;
                Pt rp{static_cast<int8_t>(rx), static_cast<int8_t>(ry)};
                for (int e = 0; e < 4; ++e) {
                    Arrow ah = {{0, 0}, {static_cast<int8_t>(rx + DX4[e]), static_cast<int8_t>(ry + DY4[e])}};
                    ra_a.add(&ah, 1, -wr);
                }
                Arrow an = {{0, 0}, rp};
                ra_a.add(&an, 1, (-0.5) * Ua_iv * wr);
                Arrow ax[2] = {{{0, 0}, {0, 0}}, {{0, 0}, rp}};
                ra_a.add(ax, 2, Ua_iv * wr);
            }
        }
        L0_max = std::max<int64_t>(16, 2 * R + 3);
    }

    std::vector<SavedStab> saved_stab(static_cast<std::size_t>(nb));
    double global_max_eta = 0.0;
    double global_max_tr_eta = 0.0;
    double global_max_eta_c = 0.0;
    bool saw_stab = false;
    bool have_pending_shard = false;
    ShardHdr pending_sh{};
    std::vector<Iv> pending_acc;

    auto emit_stab_both = [&](const std::vector<PolyOp>& ops_,
                              const std::vector<PolyOp>& Tops_,
                              const std::vector<PolyOp>& Vops_,
                              int a, int b, int rx, int ry, uint8_t u2, int mode_e, Iv wt) {
        if (wt.lo == 0.0 && wt.hi == 0.0) return;
        const int ia = u2 ? b : a;
        const int ib = u2 ? a : b;
        const Pt r{static_cast<int8_t>(u2 ? -rx : rx), static_cast<int8_t>(u2 ? -ry : ry)};
        emit_pair_k0(ops_[ia], Tops_[ib], r, mode_e, ra_a, wt);
        emit_pair_k0(ops_[ia], Vops_[ib], r, mode_e, ra_a, wt * cV_a);
        if (!is_inf) emit_pair_k0(ops_[ia], Tops_[ib], r, mode_e, ra_b, wt);
        emit_pair_k0(ops_[ia], Vops_[ib], r, mode_e, ra_b, wt * cV_b);
    };

    for (int64_t bi = 0; bi < nb; ++bi) {
        int64_t bh[12];
        fread_exact(fc, bh, sizeof(bh), "short block header");
        const int64_t kind = bh[0], role = bh[1];
        const int64_t N64 = bh[2], rho_D = bh[3], M_fine = bh[4], w = bh[5];
        const int64_t d_shift = bh[6], sc_shift = bh[7], nD = bh[8], nA_hint = bh[9], M_E = bh[10];
        const int64_t flags = bh[11];
        if (mode == 2) {
            req(kind == 0 && role == 0, "mode 2 allows only kind=0, role=0");
        } else {
            req((kind == 0 && (role == 0 || role == 1)) || (kind == 10 && role == 2),
                "invalid kind/role for mode 1");
        }
        const bool is_stab = (kind == 10);
        if (is_stab) saw_stab = true;
        req(N64 >= 1 && N64 <= MAX_N, "invalid N");
        req(rho_D >= 0 && rho_D <= MAX_R, "invalid rho_D");
        req(M_fine >= 4 && M_fine <= MAX_M, "invalid M_fine");
        req(w >= 1 && w <= M_fine - rho_D && w > rho_D, "invalid window width w (need rho_D < w <= M_fine - rho_D)");
        req(d_shift >= 0 && d_shift <= 60 && sc_shift >= 0 && sc_shift <= 60, "invalid shift");
        req(nD >= 0 && nD <= 100000000 && nA_hint >= 0 && nA_hint <= 100000000, "invalid nD/nA_hint");
        if (have_fc_size) {
            req(static_cast<uint64_t>(w) * 8ULL + static_cast<uint64_t>(N64) * 8ULL <= fc_size &&
                static_cast<uint64_t>(nD) * 16ULL <= fc_size &&
                static_cast<uint64_t>(nA_hint) * 16ULL <= fc_size,
                "block size exceeds certificate file size");
        }
        req(flags >= 0 && flags <= 15, "unsupported block flags");
        const bool e_fp32 = (flags & 1) != 0;
        const bool sh_fine = (flags & 2) != 0;
        const bool sh_E = (flags & 4) != 0;
        const bool has_e2 = (flags & 8) != 0;
        if (is_stab) {
            req(M_E == 0 && !e_fp32 && !sh_E && !has_e2, "kind=10 requires M_E == 0 and no E_2");
        } else {
            req(M_E == 0 || (M_E >= 2 && M_E <= MAX_M), "invalid M_E");
        }
        const int N = static_cast<int>(N64);
        const std::size_t NN = static_cast<std::size_t>(N) * N;

        // Exact integer window v[0..w-1] -> exact rational F1[r] via u128.
        std::vector<int64_t> v_int(static_cast<std::size_t>(w));
        fread_exact(fc, v_int.data(), static_cast<std::size_t>(w) * 8, "short v_int");
        unsigned __int128 F0_u = 0;
        for (int64_t i = 0; i < w; ++i) {
            req(v_int[i] >= 0 && v_int[i] <= (1LL << 30), "v_int out of range");
            req(v_int[i] == v_int[w - 1 - i], "v_int not symmetric");
            F0_u += static_cast<unsigned __int128>(v_int[i]) * static_cast<unsigned __int128>(v_int[i]);
        }
        req(F0_u > 0, "zero window");
        Iv F0_iv = iv_from_u128(F0_u);
        std::vector<Iv> F1(static_cast<std::size_t>(w) + 1, Iv(0.0));
        for (int64_t r = 0; r < w; ++r) {
            unsigned __int128 num = 0;
            for (int64_t i = 0; i < w - r; ++i) {
                num += static_cast<unsigned __int128>(v_int[i]) * static_cast<unsigned __int128>(v_int[i + r]);
            }
            F1[r] = iv::div_pos(iv_from_u128(num), F0_iv);
        }

        // Operator scalings (exact dyadic).
        std::vector<int64_t> sc_int(N);
        fread_exact(fc, sc_int.data(), static_cast<std::size_t>(N) * 8, "short sc_int");
        double sc_pow = pow2_exact(-static_cast<int>(sc_shift));
        std::vector<Iv> sc(N);
        for (int i = 0; i < N; ++i) {
            req(sc_int[i] > 0, "non-positive operator scale");
            sc[i] = iv_from_i64(sc_int[i]) * sc_pow;
        }

        // Operators (exact dyadic polynomial kind-0).
        std::vector<PolyOp> ops(N);
        std::unordered_map<std::string, int> op_idx;
        int s_max = 0;
        for (int i = 0; i < N; ++i) {
            int32_t nt = 0;
            fread_exact(fc, &nt, 4, "short n_terms");
            req(nt >= 1 && nt <= 256, "invalid n_terms");
            ops[i].terms.resize(nt);
            for (int m = 0; m < nt; ++m) {
                int64_t cn; int32_t cs, nL; int8_t yx, yy;
                fread_exact(fc, &cn, 8, "short cn");
                fread_exact(fc, &cs, 4, "short cs");
                fread_exact(fc, &yx, 1, "short yx");
                fread_exact(fc, &yy, 1, "short yy");
                fread_exact(fc, &nL, 4, "short nL");
                req(cs >= 0 && cs <= 20, "invalid c_shift");
                req(cn != 0 && cn > -(1LL << 32) && cn < (1LL << 32), "invalid or zero c_num");
                req(nL >= 0 && nL <= (MAXA - (is_stab ? 2 : 1)) / 2, "invalid nL for MAXA");
                req(std::abs(static_cast<int>(yx)) <= 16 && std::abs(static_cast<int>(yy)) <= 16, "y0 out of range");
                s_max = std::max(s_max, std::max(std::abs(static_cast<int>(yx)), std::abs(static_cast<int>(yy))));
                Term& t = ops[i].terms[m];
                t.c_num = cn * (1LL << (20 - cs));
                t.c_iv = iv_from_i64(cn) * pow2_exact(-cs);
                t.y0 = {yx, yy};
                ops[i].tgts.push_back(t.y0);
                t.L.resize(nL);
                for (int j = 0; j < nL; ++j) {
                    int8_t c4[4];
                    fread_exact(fc, c4, 4, "short arrow");
                    for (int q = 0; q < 4; ++q) {
                        req(std::abs(static_cast<int>(c4[q])) <= 16, "arrow coord out of range");
                        s_max = std::max(s_max, std::abs(static_cast<int>(c4[q])));
                    }
                    t.L[j] = {{c4[0], c4[1]}, {c4[2], c4[3]}};
                    ops[i].srcs.push_back(t.L[j].s);
                    ops[i].tgts.push_back(t.L[j].t);
                }
                std::sort(t.L.begin(), t.L.end());
            }
            // Reject duplicate (y0, L) terms so srcs/tgts are strictly D4-equivariant.
            for (int m1 = 0; m1 < nt; ++m1) {
                for (int m2 = m1 + 1; m2 < nt; ++m2) {
                    req(!(ops[i].terms[m1].y0 == ops[i].terms[m2].y0 &&
                          ops[i].terms[m1].L == ops[i].terms[m2].L),
                        "duplicate term inside operator");
                }
            }
            auto uniq = [](std::vector<Pt>& v) { std::sort(v.begin(), v.end()); v.erase(std::unique(v.begin(), v.end()), v.end()); };
            uniq(ops[i].srcs); uniq(ops[i].tgts);
            std::string kp = poly_key_exact(ops[i].terms, 1);
            std::string km = poly_key_exact(ops[i].terms, -1);
            req(!kp.empty() && !op_idx.count(kp) && !op_idx.count(km), "zero or duplicate (+-) operator");
            op_idx[kp] = i;
        }
        // For kind=10, [T, O_b] lies in [-(s_max+1), s_max+1]^2 (width 2*s_max+3), so
        // L >= w + 2*s_max + 2 prevents both pair wraparound (|r| <= w-1) and self-wraparound (even at w=1).
        L0_max = std::max(L0_max, w + 2 * static_cast<int64_t>(s_max) + (is_stab ? 2 : 0));
        std::vector<PolyOp> Tops, Vops;
        if (is_stab) {
            Tops.resize(N); Vops.resize(N);
            for (int i = 0; i < N; ++i) {
                Tops[i] = comm_T_k0(ops[i]);
                Vops[i] = comm_2V0_k0(ops[i]);
            }
        }

        // Verify exact signed D4 closure and D4-invariant scaling.
        std::vector<std::array<int, 8>> perm(N);
        std::vector<std::array<int8_t, 8>> sgn(N);
        for (int i = 0; i < N; ++i) {
            for (int g = 0; g < 8; ++g) {
                std::vector<Term> gt = ops[i].terms;
                for (auto& t : gt) {
                    t.y0 = d4_act(t.y0, g);
                    for (auto& a : t.L) a = {d4_act(a.s, g), d4_act(a.t, g)};
                }
                auto itp = op_idx.find(poly_key_exact(gt, 1));
                if (itp != op_idx.end()) { perm[i][g] = itp->second; sgn[i][g] = 1; }
                else {
                    auto itm = op_idx.find(poly_key_exact(gt, -1));
                    req(itm != op_idx.end(), "operator set not signed-D4-closed");
                    perm[i][g] = itm->second; sgn[i][g] = -1;
                }
                req(sc_int[perm[i][g]] == sc_int[i], "scaling not D4-invariant");
            }
        }

        // Reorder to [fix_p, pa, pb, fix_m] for the (e, o) inversion-adapted basis.
        std::vector<int> fp, pa, pb, fm;
        std::vector<int8_t> pb_s;
        for (int a = 0; a < N; ++a) {
            int b = perm[a][2]; int8_t sa = sgn[a][2];
            req(perm[b][2] == a && sgn[b][2] == sa, "inversion not involution");
            if (b == a) (sa > 0 ? fp : fm).push_back(a);
            else if (a < b) { pa.push_back(a); pb.push_back(b); pb_s.push_back(sa); }
        }
        const int nfp = static_cast<int>(fp.size()), np = static_cast<int>(pa.size()), nfm = static_cast<int>(fm.size());
        const int ne = nfp + np, no = np + nfm;
        const bool has_im = (ne > 0 && no > 0);
        req(ne + no == N, "reorder count mismatch");
        std::vector<int> order, inv_order(N);
        std::vector<int8_t> bsgn, bsgn_orig(N);
        for (int x : fp) { order.push_back(x); bsgn.push_back(1); }
        for (int x : pa) { order.push_back(x); bsgn.push_back(1); }
        for (int i = 0; i < np; ++i) { order.push_back(pb[i]); bsgn.push_back(pb_s[i]); }
        for (int x : fm) { order.push_back(x); bsgn.push_back(1); }
        for (int i = 0; i < N; ++i) { inv_order[order[i]] = i; bsgn_orig[order[i]] = bsgn[i]; }

        auto canon_mult = [&](int a, int b, int rx, int ry) -> int {
            uint64_t self = pack_abr(a, b, rx, ry);
            int eq = 0; bool zero = false;
            for (int g = 0; g < 8; ++g) {
                int ga = perm[a][g], gb = perm[b][g];
                int sg = static_cast<int>(sgn[a][g]) * static_cast<int>(sgn[b][g]);
                Pt gr = d4_act({static_cast<int8_t>(rx), static_cast<int8_t>(ry)}, g);
                uint64_t k1 = pack_abr(ga, gb, gr.x, gr.y);
                if (k1 < self) return 0;
                if (k1 == self) { ++eq; if (sg < 0) zero = true; }
                uint64_t k2 = pack_abr(gb, ga, -gr.x, -gr.y);
                if (k2 < self) return 0;
                if (k2 == self) { ++eq; if (sg < 0) zero = true; }
            }
            return zero ? -1 : (16 / eq);
        };

        // Independently enumerate ALL potentially nonzero canonical A-orbits (srcs or tgts overlap).
        std::vector<int> a_min(N);
        for (int i = 0; i < N; ++i) a_min[i] = *std::min_element(perm[i].begin(), perm[i].end());
        std::vector<Entry> A_ent;
        std::vector<Pt> cand_r;
        int max_A_r = 0;
        for (int a = 0; a < N; ++a) {
            if (a_min[a] != a) continue;
            for (int b = 0; b < N; ++b) {
                if (a_min[b] < a) continue;
                cand_r.clear();
                auto add_diff = [&](const PolyOp& X, const PolyOp& Y) {
                    for (Pt p : X.srcs) for (Pt q : Y.srcs)
                        cand_r.push_back({static_cast<int8_t>(p.x - q.x), static_cast<int8_t>(p.y - q.y)});
                    for (Pt p : X.tgts) for (Pt q : Y.tgts)
                        cand_r.push_back({static_cast<int8_t>(p.x - q.x), static_cast<int8_t>(p.y - q.y)});
                };
                if (!is_stab) {
                    add_diff(ops[a], ops[b]);
                } else {
                    add_diff(ops[a], Tops[b]); add_diff(ops[a], Vops[b]);
                    add_diff(Tops[a], ops[b]); add_diff(Vops[a], ops[b]);
                }
                std::sort(cand_r.begin(), cand_r.end());
                cand_r.erase(std::unique(cand_r.begin(), cand_r.end()), cand_r.end());
                for (Pt r : cand_r) {
                    int mult = canon_mult(a, b, r.x, r.y);
                    if (mult <= 0) continue;
                    A_ent.push_back({static_cast<int16_t>(a), static_cast<int16_t>(b), r.x, r.y, mult});
                    max_A_r = std::max(max_A_r, std::max(std::abs(static_cast<int>(r.x)), std::abs(static_cast<int>(r.y))));
                }
            }
        }
        req(max_A_r < w && M_fine > 2 * std::max<int64_t>(rho_D, max_A_r), "M_fine/w too small for max_A_r");

        // Read certified D_tilde orbits and verify canonical, unique, |r|_inf <= rho_D.
        std::vector<Entry> D_ent(static_cast<std::size_t>(nD));
        std::vector<Iv> d_orb(static_cast<std::size_t>(nD));
        double d_pow = pow2_exact(-static_cast<int>(d_shift));
        std::vector<uint64_t> d_keys(static_cast<std::size_t>(nD));
        for (int64_t i = 0; i < nD; ++i) {
            int16_t h4[4]; int64_t dv;
            fread_exact(fc, h4, 8, "short D_ent");
            fread_exact(fc, &dv, 8, "short d_int");
            int a = h4[0], b = h4[1], rx = h4[2], ry = h4[3];
            req(a >= 0 && a < N && b >= 0 && b < N, "D_ent op out of range");
            req(std::abs(rx) <= rho_D && std::abs(ry) <= rho_D, "D_ent r exceeds rho_D");
            int mult = canon_mult(a, b, rx, ry);
            req(mult > 0, "D_ent not canonical or self-cancelling");
            D_ent[i] = {h4[0], h4[1], h4[2], h4[3], mult};
            d_orb[i] = iv_from_i64(dv) * d_pow;
            d_keys[i] = pack_abr(a, b, rx, ry);
        }
        std::sort(d_keys.begin(), d_keys.end());
        for (std::size_t i = 1; i < d_keys.size(); ++i) req(d_keys[i] != d_keys[i - 1], "duplicate D_ent");
        d_keys.clear(); d_keys.shrink_to_fit();

        // For kind=10, read shared u_1/u_2 choice bits (exact modulo stationarity).
        std::vector<uint8_t> D_u2, A_u2(A_ent.size(), 0);
        if (is_stab) {
            D_u2.resize(static_cast<std::size_t>(nD));
            if (nD > 0) fread_exact(fc, D_u2.data(), static_cast<std::size_t>(nD), "short D_u2");
            for (uint8_t u : D_u2) req(u == 0 || u == 1, "invalid D_u2 bit");
            int64_t nA_u2 = 0;
            fread_exact(fc, &nA_u2, 8, "short nA_u2");
            req(nA_u2 >= 0 && static_cast<uint64_t>(nA_u2) <= A_ent.size(), "invalid nA_u2");
            if (have_fc_size) {
                req(static_cast<uint64_t>(nA_u2) <= fc_size / 8ULL,
                    "nA_u2 exceeds certificate file size");
            }
            if (nA_u2 > 0) {
                std::unordered_map<uint64_t, std::size_t> a_map;
                a_map.reserve(A_ent.size() * 2 + 1);
                for (std::size_t i = 0; i < A_ent.size(); ++i) {
                    a_map.emplace(pack_abr(A_ent[i].a, A_ent[i].b, A_ent[i].rx, A_ent[i].ry), i);
                }
                for (int64_t i = 0; i < nA_u2; ++i) {
                    int16_t h4[4];
                    fread_exact(fc, h4, 8, "short A_u2 entry");
                    req(h4[0] >= 0 && h4[0] < N && h4[1] >= 0 && h4[1] < N, "A_u2 op out of range");
                    req(std::abs(h4[2]) <= max_A_r && std::abs(h4[3]) <= max_A_r, "A_u2 r out of range");
                    auto it = a_map.find(pack_abr(h4[0], h4[1], h4[2], h4[3]));
                    req(it != a_map.end(), "A_u2 entry not in canonical A_ent");
                    req(A_u2[it->second] == 0, "duplicate A_u2 entry");
                    A_u2[it->second] = 1;
                }
            }
        }

        // Read and discard untrusted A_orb hint (detects truncated files; never used in proof).
        {
            uint64_t rem_bytes = 8ULL + static_cast<uint64_t>(nA_hint) * 16ULL;
            uint8_t skip_buf[4096];
            while (rem_bytes > 0) {
                std::size_t ch = static_cast<std::size_t>(std::min<uint64_t>(rem_bytes, sizeof(skip_buf)));
                fread_exact(fc, skip_buf, ch, "short A hint");
                rem_bytes -= ch;
            }
        }

        // Build r-list and sparse expanded orbit lists for A and D.
        std::map<Pt, int> rmap;
        std::vector<Pt> rlist;
        auto get_ri = [&](int rx, int ry) -> int {
            Pt p{static_cast<int8_t>(rx), static_cast<int8_t>(ry)};
            auto it = rmap.find(p);
            if (it != rmap.end()) return it->second;
            int id = static_cast<int>(rlist.size());
            rlist.push_back(p); rmap[p] = id;
            return id;
        };
        auto expand = [&](const std::vector<Entry>& ents) -> std::vector<SpItem> {
            req(ents.size() <= static_cast<std::size_t>(INT32_MAX), "too many orbits");
            std::vector<SpItem> out;
            for (std::size_t e = 0; e < ents.size(); ++e) {
                const Entry& en = ents[e];
                uint64_t seen[16]; int8_t seen_s[16]; int ns = 0;
                auto push = [&](int ga, int gb, int gx, int gy, int8_t sg) {
                    int gar = inv_order[ga], gbr = inv_order[gb];
                    int8_t sgt = static_cast<int8_t>(sg * bsgn_orig[ga] * bsgn_orig[gb]);
                    uint64_t key = pack_abr(gar, gbr, gx, gy);
                    for (int i = 0; i < ns; ++i) {
                        if (seen[i] == key) { req(seen_s[i] == sgt, "orbit sign conflict"); return; }
                    }
                    seen[ns] = key; seen_s[ns] = sgt; ++ns;
                    out.push_back({get_ri(gx, gy), gar * N + gbr, static_cast<int32_t>(e), sgt});
                };
                for (int g = 0; g < 8; ++g) {
                    int ga = perm[en.a][g], gb = perm[en.b][g];
                    int8_t sg = static_cast<int8_t>(sgn[en.a][g] * sgn[en.b][g]);
                    Pt gr = d4_act({static_cast<int8_t>(en.rx), static_cast<int8_t>(en.ry)}, g);
                    push(ga, gb, gr.x, gr.y, sg);
                    push(gb, ga, -gr.x, -gr.y, sg);
                }
                req(ns == en.mult, "orbit multiplicity mismatch");
            }
            std::sort(out.begin(), out.end(), [](const SpItem& x, const SpItem& y) {
                if (x.ab != y.ab) return x.ab < y.ab;
                if (x.ri != y.ri) return x.ri < y.ri;
                if (x.eid != y.eid) return x.eid < y.eid;
                return x.sg < y.sg;
            });
            return out;
        };
        std::vector<SpItem> A_sp = expand(A_ent);
        std::vector<SpItem> D_sp = expand(D_ent);
        const int nR = static_cast<int>(rlist.size());

        std::vector<Iv> acc_A(A_ent.size(), Iv(0.0));
        std::vector<Iv> Re(NN), Im(has_im ? NN : 1), S_eo(NN);
        std::vector<Iv> cr(nR), sr(nR);

        // Optional certified E_coarse: E(k) = V_k V_k^T >= 0 on IBZ(M_E) (same window F).
        if (M_E > 0) {
            const int ME = static_cast<int>(M_E);
            const int ME2 = 2 * ME;
            std::vector<Iv> ctE, stE;
            build_trig_table(ME2, pi, ctE, stE);
            auto ibzE = build_ibz_any(ME, sh_E);
            for (const auto& kp : ibzE) {
                int32_t rk = 0;
                fread_exact(fc, &rk, 4, "short E rk");
                req(rk >= 0 && rk <= N, "invalid E rk");
                if (rk == 0) continue;
                if (have_fc_size) {
                    req(static_cast<uint64_t>(N) * static_cast<uint64_t>(rk) * (e_fp32 ? 4ULL : 8ULL) <= fc_size,
                        "E Vk exceeds certificate file size");
                }
                static_assert(sizeof(double) == 8 && std::numeric_limits<double>::is_iec559,
                              "IEEE-754 binary64 required");
#if defined(__BYTE_ORDER__) && defined(__ORDER_LITTLE_ENDIAN__)
                static_assert(__BYTE_ORDER__ == __ORDER_LITTLE_ENDIAN__,
                              "little-endian byte order required");
#endif
                std::vector<double> Vk(static_cast<std::size_t>(N) * rk);
                if (e_fp32) {
                    static_assert(sizeof(float) == 4 && std::numeric_limits<float>::is_iec559,
                                  "IEEE-754 binary32 required");
                    std::vector<float> Vf(Vk.size());
                    fread_exact(fc, Vf.data(), Vf.size() * 4, "short E Vk (f32)");
                    for (std::size_t t = 0; t < Vf.size(); ++t) {
                        // Every finite IEEE-754 binary32 widens to binary64 with zero rounding.
                        double x = static_cast<double>(Vf[t]);
                        req(iv::is_fin(x) && iv::dabs(x) < 1e30, "invalid E Vk (f32) entry");
                        Vk[t] = x;
                    }
                } else {
                    fread_exact(fc, Vk.data(), Vk.size() * 8, "short E Vk");
                    for (double x : Vk) req(iv::is_fin(x) && iv::dabs(x) < 1e100, "invalid E Vk entry");
                }
                if (run_mode == RunMode::kShard) continue;
                // Compute E = Vk * Vk^T in FE_UPWARD (coarse grid, only a few dozen k-points).
                for (int i = 0; i < N; ++i) {
                    const double* vi = Vk.data() + static_cast<std::size_t>(i) * rk;
                    for (int j = i; j < N; ++j) {
                        const double* vj = Vk.data() + static_cast<std::size_t>(j) * rk;
                        double lo = 0.0, hi = 0.0;
                        for (int m = 0; m < rk; ++m) {
                            lo = iv::add_dn(lo, iv::mul_dn(vi[m], vj[m]));
                            hi = iv::add_up(hi, iv::mul_up(vi[m], vj[m]));
                        }
                        Iv eij(lo, hi);
                        S_eo[static_cast<std::size_t>(i) * N + j] = eij;
                        S_eo[static_cast<std::size_t>(j) * N + i] = eij;
                    }
                }
                std::fill(Re.begin(), Re.end(), Iv(0.0));
                if (has_im) std::fill(Im.begin(), Im.end(), Iv(0.0));
                for (int i = 0; i < ne; ++i) {
                    for (int j = 0; j < ne; ++j) Re[i * N + j] = S_eo[i * N + j];
                    for (int j = ne; j < N; ++j) {
                        Iv v = S_eo[i * N + j];
                        Im[i * N + j] = -v;
                        Im[j * N + i] = v;
                    }
                }
                for (int i = ne; i < N; ++i)
                    for (int j = ne; j < N; ++j) Re[i * N + j] = S_eo[i * N + j];
                to_eo_iv(Re, N, nfp, np, is2);
                if (has_im) to_eo_iv(Im, N, nfp, np, is2);
                Iv wk = iv::rat(kp.w, static_cast<int64_t>(ME) * ME);
                for (int ri = 0; ri < nR; ++ri) {
                    int idx = ((kp.h1 * rlist[ri].x + kp.h2 * rlist[ri].y) % ME2 + ME2) % ME2;
                    cr[ri] = ctE[idx] * wk;
                    sr[ri] = stE[idx] * wk;
                }
                for (const auto& it : A_sp) {
                    Iv val = cr[it.ri] * Re[it.ab];
                    if (has_im) val += sr[it.ri] * Im[it.ab];
                    if (it.sg > 0) acc_A[it.eid] += val;
                    else acc_A[it.eid] -= val;
                }
            }
        }

        // Optional E_2 (flags & 8, kind=0 only): read M_E2 and discard untrusted e2_orb[nA_hint] hint.
        int64_t M_E2 = 0;
        if (has_e2) {
            fread_exact(fc, &M_E2, 8, "short M_E2");
            req(M_E2 >= 2 && M_E2 <= MAX_M && (M_E2 % 2 == 0), "invalid M_E2");
            uint8_t skip_buf[4096];
            std::size_t rem_b = static_cast<std::size_t>(nA_hint) * 8;
            while (rem_b > 0) {
                std::size_t ch = std::min<std::size_t>(rem_b, sizeof(skip_buf));
                fread_exact(fc, skip_buf, ch, "short e2_orb hint");
                rem_b -= ch;
            }
        }

        // Stream over IBZ(M_fine, sh_fine): verify untrusted (U_1, U_2) = (U_-, U_+)
        // via exact 2-limb __int128 Gram products + FE_UPWARD Gershgorin.
        const int MF = static_cast<int>(M_fine);
        const int MF2 = 2 * MF;
        std::vector<Iv> ctF, stF;
        build_trig_table(MF2, pi, ctF, stF);
        auto ibzF = build_ibz_any(MF, sh_fine);
        const int64_t k_tot = static_cast<int64_t>(ibzF.size());
        int64_t k_beg = 0, k_end = k_tot;
        if (run_mode == RunMode::kShard) {
            if (bi == shard_bi) {
                req(shard_k1 <= k_tot, "shard k1 out of range");
                k_beg = shard_k0;
                k_end = shard_k1;
            } else {
                k_beg = 0; k_end = 0;
            }
        } else if (run_mode == RunMode::kMerge) {
            k_beg = 0; k_end = 0;
        }
        double eta_c_blk = 0.0;  // strictly k-independent Gershgorin shift for kind=10.
        std::vector<int64_t> u_buf;
        const bool do_e2 = has_e2 && (
            run_mode == RunMode::kSingle ||
            (run_mode == RunMode::kShard && bi == shard_bi && shard_k0 == 0));
        const std::size_t p_sz = (k_beg < k_end || do_e2) ? NN : 0;
        std::vector<__int128> Pp(p_sz), Pm(p_sz);
        std::vector<int32_t> hi_buf, lo_buf;
        std::vector<double> row_sum(N);
        bool d_all_exact = true;
        for (const Iv& dv : d_orb) {
            if (dv.lo != dv.hi) { d_all_exact = false; break; }
        }

        auto read_gram = [&](int32_t& r_out, int32_t& exp_out, std::vector<__int128>& P_out) {
            fread_exact(stdin, &r_out, 4, "short factor rank from stdin");
            fread_exact(stdin, &exp_out, 4, "short factor exp from stdin");
            req(r_out >= 0 && r_out <= 4096, "invalid factor rank");
            req(exp_out >= -400 && exp_out <= 100, "invalid factor exp");
            std::size_t nr = static_cast<std::size_t>(N) * static_cast<std::size_t>(r_out);
            u_buf.resize(nr); hi_buf.resize(nr); lo_buf.resize(nr);
            fread_exact(stdin, u_buf.data(), nr * 8, "short factor data from stdin");
            split_u_2limb(u_buf.data(), nr, hi_buf.data(), lo_buf.data());
            req(gram_2limb_exact_upper(N, r_out, hi_buf.data(), lo_buf.data(), P_out.data()),
                "gram_2limb_exact_upper precondition failed");
        };

        // Optional streamed pure-anticommutator PSD term E_2(k) = 2^(2*ee) U_e U_e^T >= 0 on IBZ(M_E2, 0).
        // Accumulated once per block: in kSingle, or in kShard for (bi == shard_bi && shard_k0 == 0).
        if (do_e2) {
            const int ME2 = static_cast<int>(M_E2);
            const int ME2_2 = 2 * ME2;
            std::vector<Iv> ctE2, stE2;
            build_trig_table(ME2_2, pi, ctE2, stE2);
            auto ibzE2 = build_ibz_any(ME2, false);
            for (const auto& kp : ibzE2) {
                int32_t re = 0, ee = 0;
                read_gram(re, ee, Pp);
                if (re == 0) continue;
                const double se = pow2_exact(2 * ee);
                for (int i = 0; i < N; ++i) {
                    for (int j = i; j < N; ++j) {
                        std::size_t ij = static_cast<std::size_t>(i) * N + j;
                        Iv eij = iv_from_i128(Pp[ij]) * se;
                        S_eo[ij] = eij;
                        S_eo[static_cast<std::size_t>(j) * N + i] = eij;
                    }
                }
                std::fill(Re.begin(), Re.end(), Iv(0.0));
                if (has_im) std::fill(Im.begin(), Im.end(), Iv(0.0));
                for (int i = 0; i < ne; ++i) {
                    for (int j = 0; j < ne; ++j) Re[i * N + j] = S_eo[i * N + j];
                    for (int j = ne; j < N; ++j) {
                        Iv v = S_eo[i * N + j];
                        Im[i * N + j] = -v;
                        Im[j * N + i] = v;
                    }
                }
                for (int i = ne; i < N; ++i)
                    for (int j = ne; j < N; ++j) Re[i * N + j] = S_eo[i * N + j];
                to_eo_iv(Re, N, nfp, np, is2);
                if (has_im) to_eo_iv(Im, N, nfp, np, is2);
                Iv wk = iv::rat(kp.w, static_cast<int64_t>(ME2) * ME2);
                for (int ri = 0; ri < nR; ++ri) {
                    int idx = ((kp.h1 * rlist[ri].x + kp.h2 * rlist[ri].y) % ME2_2 + ME2_2) % ME2_2;
                    cr[ri] = ctE2[idx] * wk;
                    sr[ri] = stE2[idx] * wk;
                }
                for (const auto& it : A_sp) {
                    Iv val = cr[it.ri] * Re[it.ab];
                    if (has_im) val += sr[it.ri] * Im[it.ab];
                    if (it.sg > 0) acc_A[it.eid] += val;
                    else acc_A[it.eid] -= val;
                }
            }
        }

        for (int64_t ki = k_beg; ki < k_end; ++ki) {
            const auto& kp = ibzF[static_cast<std::size_t>(ki)];
            for (int ri = 0; ri < nR; ++ri) {
                int idx = ((kp.h1 * rlist[ri].x + kp.h2 * rlist[ri].y) % MF2 + MF2) % MF2;
                cr[ri] = ctF[idx];
                sr[ri] = stF[idx];
            }
            // Build exact-enclosed D_tilde(k) in (even, odd) basis.
            std::fill(Re.begin(), Re.end(), Iv(0.0));
            if (has_im) std::fill(Im.begin(), Im.end(), Iv(0.0));
            if (d_all_exact) {
                for (const auto& it : D_sp) {
                    double dv = (it.sg > 0) ? d_orb[it.eid].lo : (-d_orb[it.eid].lo);
                    Re[it.ab] += cr[it.ri] * dv;
                    if (has_im) Im[it.ab] += sr[it.ri] * dv;
                }
            } else {
                for (const auto& it : D_sp) {
                    Iv dv = (it.sg > 0) ? d_orb[it.eid] : (-d_orb[it.eid]);
                    Re[it.ab] += dv * cr[it.ri];
                    if (has_im) Im[it.ab] += dv * sr[it.ri];
                }
            }
            to_eo_iv(Re, N, nfp, np, is2);
            if (has_im) to_eo_iv(Im, N, nfp, np, is2);

            int32_t rp = 0, ep = 0, rm = 0, em = 0;
            read_gram(rp, ep, Pp);
            read_gram(rm, em, Pm);
            if (rp == 0) ep = em;
            else if (rm == 0) em = ep;
            const int de = ep - em;
            const bool exact_align = (de >= -5 && de <= 5);
            const int e_min = (ep < em) ? ep : em;
            // |Pp|, |Pm| < 2^116; scaling by <= 2^10 keeps |scaled| < 2^126 and |sum/diff| < 2^127.
            const __int128 mp = (exact_align && ep > em) ? (static_cast<__int128>(1) << (2 * de)) : 1;
            const __int128 mm = (exact_align && em > ep) ? (static_cast<__int128>(1) << (-2 * de)) : 1;
            const double s_min = pow2_exact(2 * e_min);
            const double sp = pow2_exact(2 * ep);
            const double sm = pow2_exact(2 * em);

            std::fill(row_sum.begin(), row_sum.end(), 0.0);
            for (int i = 0; i < N; ++i) {
                for (int j = i; j < N; ++j) {
                    std::size_t ij = static_cast<std::size_t>(i) * N + j;
                    Iv diff_iv, sij;
                    if (exact_align) {
                        __int128 ap = Pp[ij] * mp;
                        __int128 am = Pm[ij] * mm;
                        diff_iv = iv_from_i128(ap - am) * s_min;
                        sij = iv_from_i128(ap + am) * s_min;
                    } else {
                        Iv pp = iv_from_i128(Pp[ij]) * sp;
                        Iv pm = iv_from_i128(Pm[ij]) * sm;
                        diff_iv = pp - pm;
                        sij = pp + pm;
                    }
                    Iv dij = (i < ne && j >= ne) ? (-Im[ij]) : Re[ij];
                    // kind=0:  P1 - P2 ≈ D_tilde, S = P1 + P2 (+ diag(row_sum)).
                    // kind=10: P1 + P2 ≈ D_tilde^C, S^C = P1 - P2 (R and eta_R cancel in Q^- - Q^+).
                    Iv rij = is_stab ? (dij - sij) : (dij - diff_iv);
                    req(rij.valid(), "invalid R_ij interval");
                    double mag = rij.mag();
                    row_sum[i] = iv::add_up(row_sum[i], mag);
                    if (j != i) row_sum[j] = iv::add_up(row_sum[j], mag);
                    Iv s_out = is_stab ? diff_iv : sij;
                    S_eo[ij] = s_out;
                    S_eo[static_cast<std::size_t>(j) * N + i] = s_out;
                }
            }
            double eta = 0.0, tr_eta = 0.0;
            for (int i = 0; i < N; ++i) {
                double di = row_sum[i];
                req(iv::is_fin(di) && di >= 0.0, "invalid row_sum");
                eta = iv::dmax(eta, di);
                tr_eta = iv::add_up(tr_eta, di);
                if (!is_stab) {
                    // Diagonal Gershgorin: diag(d) +- R >= 0 (pairs with finite-range A).
                    S_eo[static_cast<std::size_t>(i) * N + i] += Iv(di);
                }
            }
            req(iv::is_fin(tr_eta), "invalid tr_eta");
            if (is_stab) {
                // Strictly k-independent eta_c_blk = max_k ||R(k)||_inf so Q^- + Q^+ = D_tilde^C + eta_c_blk * I
                // remains supported strictly on |r|_inf <= rho_D (no leakage to |r| > rho_D).
                eta_c_blk = iv::dmax(eta_c_blk, eta);
            } else {
                global_max_eta = iv::dmax(global_max_eta, eta);
                global_max_tr_eta = iv::dmax(global_max_tr_eta, tr_eta);
            }

            // Transform S_eo back to (Re, Im) and accumulate weighted Fourier coefficients into acc_A.
            std::fill(Re.begin(), Re.end(), Iv(0.0));
            if (has_im) std::fill(Im.begin(), Im.end(), Iv(0.0));
            for (int i = 0; i < ne; ++i) {
                for (int j = 0; j < ne; ++j) Re[i * N + j] = S_eo[i * N + j];
                for (int j = ne; j < N; ++j) {
                    Iv v = S_eo[i * N + j];
                    Im[i * N + j] = -v;
                    Im[j * N + i] = v;
                }
            }
            for (int i = ne; i < N; ++i)
                for (int j = ne; j < N; ++j) Re[i * N + j] = S_eo[i * N + j];
            to_eo_iv(Re, N, nfp, np, is2);
            if (has_im) to_eo_iv(Im, N, nfp, np, is2);

            Iv wk = iv::rat(kp.w, static_cast<int64_t>(MF) * MF);
            for (int ri = 0; ri < nR; ++ri) {
                cr[ri] = cr[ri] * wk;
                sr[ri] = sr[ri] * wk;
            }
            for (const auto& it : A_sp) {
                Iv val = cr[it.ri] * Re[it.ab];
                if (has_im) val += sr[it.ri] * Im[it.ab];
                if (it.sg > 0) acc_A[it.eid] += val;
                else acc_A[it.eid] -= val;
            }
        }

        if (run_mode == RunMode::kShard) {
            if (bi == shard_bi) {
                for (const Iv& v : acc_A) req(v.valid(), "invalid shard acc_A interval");
                req(iv::is_fin(global_max_eta) && global_max_eta >= 0.0 &&
                    iv::is_fin(global_max_tr_eta) && global_max_tr_eta >= 0.0 &&
                    iv::is_fin(eta_c_blk) && eta_c_blk >= 0.0, "invalid shard eta");
                if (!is_stab) req(eta_c_blk == 0.0, "nonzero eta_c_blk on kind=0 shard");
                volatile double me_v = global_max_eta;
                volatile double mte_v = global_max_tr_eta;
                volatile double ec_v = eta_c_blk;
#if defined(__GNUC__) || defined(__clang__)
                asm volatile("" ::: "memory");
#endif
                req(iv::check_fenv_clean(), "FP exception or rounding-mode corruption in shard");
                ShardHdr sh{};
                sh.magic = SHARD_MAGIC;
                sh.cert_size = cert_dig.size;
                sh.cert_h1 = cert_dig.h1;
                sh.cert_h2 = cert_dig.h2;
                sh.bi = bi;
                sh.k_tot = k_tot;
                sh.k0 = shard_k0;
                sh.k1 = shard_k1;
                sh.nA = static_cast<int64_t>(acc_A.size());
                sh.max_eta = me_v;
                sh.max_tr_eta = mte_v;
                sh.eta_c_blk = ec_v;
                req(!have_pending_shard, "duplicate shard block");
                pending_sh = sh;
                pending_acc = std::move(acc_A);
                have_pending_shard = true;
            }
            if (is_stab) {
                saved_stab[static_cast<std::size_t>(bi)] = {
                    true, s_max, std::move(ops), std::move(Tops), std::move(Vops)
                };
            }
            continue;
        }
        if (run_mode == RunMode::kMerge) {
            std::vector<uint8_t> k_cov(static_cast<std::size_t>(k_tot), 0);
            std::vector<Iv> sbuf(acc_A.size());
            for (const std::string& sp_path : merge_paths) {
                FILE* fs = std::fopen(sp_path.c_str(), "rb");
                req(fs != nullptr, "cannot open shard file");
                ShardHdr sh{};
                fread_exact(fs, &sh, sizeof(sh), "short shard header");
                req(sh.magic == SHARD_MAGIC, "bad shard magic");
                req(sh.cert_size == cert_dig.size && sh.cert_h1 == cert_dig.h1 &&
                    sh.cert_h2 == cert_dig.h2, "shard certificate digest mismatch");
                req(sh.bi >= 0 && sh.bi < nb, "shard block index out of range");
                if (sh.bi != bi) { std::fclose(fs); continue; }
                req(sh.k_tot == k_tot && sh.nA == static_cast<int64_t>(acc_A.size()),
                    "shard dimension mismatch");
                req(sh.k0 >= 0 && sh.k1 <= k_tot && sh.k0 < sh.k1, "bad shard k range");
                for (int64_t ki = sh.k0; ki < sh.k1; ++ki) {
                    req(k_cov[static_cast<std::size_t>(ki)] == 0, "overlapping shard k range");
                    k_cov[static_cast<std::size_t>(ki)] = 1;
                }
                req(iv::is_fin(sh.max_eta) && sh.max_eta >= 0.0 &&
                    iv::is_fin(sh.max_tr_eta) && sh.max_tr_eta >= 0.0 &&
                    iv::is_fin(sh.eta_c_blk) && sh.eta_c_blk >= 0.0, "bad shard eta");
                if (!is_stab) req(sh.eta_c_blk == 0.0, "nonzero eta_c_blk on kind=0 shard");
                global_max_eta = iv::dmax(global_max_eta, sh.max_eta);
                global_max_tr_eta = iv::dmax(global_max_tr_eta, sh.max_tr_eta);
                eta_c_blk = iv::dmax(eta_c_blk, sh.eta_c_blk);
                if (!sbuf.empty()) {
                    fread_exact(fs, sbuf.data(), sbuf.size() * sizeof(Iv), "short shard data");
                }
                uint8_t ex = 0;
                req(std::fread(&ex, 1, 1, fs) == 0 && std::feof(fs) && !std::ferror(fs),
                    "trailing bytes in shard file");
                std::fclose(fs);
                for (std::size_t e = 0; e < acc_A.size(); ++e) {
                    req(sbuf[e].valid(), "invalid interval in shard file");
                    acc_A[e] += sbuf[e];
                }
            }
            for (int64_t ki = 0; ki < k_tot; ++ki) {
                req(k_cov[static_cast<std::size_t>(ki)] == 1, "incomplete shard k coverage");
            }
        }

        // Accumulate SOS moment contributions (A and D).
        if (!is_stab) {
            ResidualAcc& ra_dst = (role == 1) ? ra_b : ra_a;
            const double sgn_acc = (mode == 2) ? -1.0 : 1.0;
            for (std::size_t e = 0; e < A_ent.size(); ++e) {
                const Entry& en = A_ent[e];
                Iv F_r = F1[std::abs(static_cast<int>(en.rx))] * F1[std::abs(static_cast<int>(en.ry))];
                Iv wt = sgn_acc * (acc_A[e] * F_r * sc[en.a] * sc[en.b]);
                emit_pair_k0(ops[en.a], ops[en.b], {static_cast<int8_t>(en.rx), static_cast<int8_t>(en.ry)},
                             0, ra_dst, wt);
            }
            for (std::size_t e = 0; e < D_ent.size(); ++e) {
                const Entry& en = D_ent[e];
                Iv F_r = F1[std::abs(static_cast<int>(en.rx))] * F1[std::abs(static_cast<int>(en.ry))];
                Iv wt = sgn_acc * (d_orb[e] * static_cast<double>(en.mult) * F_r * sc[en.a] * sc[en.b]);
                emit_pair_k0(ops[en.a], ops[en.b], {static_cast<int8_t>(en.rx), static_cast<int8_t>(en.ry)},
                             1, ra_dst, wt);
            }
        } else {
            global_max_eta_c = iv::dmax(global_max_eta_c, eta_c_blk);
            for (std::size_t e = 0; e < A_ent.size(); ++e) {
                const Entry& en = A_ent[e];
                Iv F_r = F1[std::abs(static_cast<int>(en.rx))] * F1[std::abs(static_cast<int>(en.ry))];
                Iv wt = acc_A[e] * F_r * sc[en.a] * sc[en.b];
                emit_stab_both(ops, Tops, Vops, en.a, en.b, en.rx, en.ry, A_u2[e], 0, wt);
            }
            for (std::size_t e = 0; e < D_ent.size(); ++e) {
                const Entry& en = D_ent[e];
                Iv F_r = F1[std::abs(static_cast<int>(en.rx))] * F1[std::abs(static_cast<int>(en.ry))];
                Iv wt = d_orb[e] * static_cast<double>(en.mult) * F_r * sc[en.a] * sc[en.b];
                emit_stab_both(ops, Tops, Vops, en.a, en.b, en.rx, en.ry, D_u2[e], 1, wt);
            }
            // Add identical k-independent eta_c_blk * I at r = (0, 0) (F(0, 0) = 1) to BOTH endpoints.
            if (eta_c_blk > 0.0) {
                Iv eta_iv(eta_c_blk);
                for (int a = 0; a < N; ++a) {
                    emit_stab_both(ops, Tops, Vops, a, a, 0, 0, 0, 1, eta_iv * sc[a] * sc[a]);
                }
            }
            saved_stab[static_cast<std::size_t>(bi)] = {
                true, s_max, std::move(ops), std::move(Tops), std::move(Vops)
            };
        }
        std::printf("block %lld: kind=%lld role=%lld N=%d s_max=%d rho_D=%lld max_A_r=%d M_fine=%lld%s w=%lld nA=%zu nD=%lld M_E=%lld%s M_E2=%lld\n",
                    static_cast<long long>(bi), static_cast<long long>(kind), static_cast<long long>(role),
                    N, s_max, static_cast<long long>(rho_D), max_A_r,
                    static_cast<long long>(M_fine), sh_fine ? "s" : "u",
                    static_cast<long long>(w), A_ent.size(),
                    static_cast<long long>(nD), static_cast<long long>(M_E),
                    (M_E > 0) ? (sh_E ? "s" : "u") : "",
                    static_cast<long long>(M_E2));
    }

    // Shared EOM rows (mode 1 only): lam * (u_1 - u_2) = 0 by stationarity, TI, and reality.
    int64_t nE_read = 0;
    if (mode == 1) {
        req(saw_stab, "mode 1 requires at least one kind=10 block");
        int64_t eh[2];
        fread_exact(fc, eh, sizeof(eh), "short EOM header");
        nE_read = eh[0];
        const int64_t lam_shift = eh[1];
        req(nE_read >= 0 && nE_read <= 5000000, "invalid nE");
        if (have_fc_size) {
            req(static_cast<uint64_t>(nE_read) * 20ULL <= fc_size, "nE exceeds certificate file size");
        }
        req(lam_shift >= 0 && lam_shift <= 60, "invalid lam_shift");
        const double l_pow = pow2_exact(-static_cast<int>(lam_shift));
        for (int64_t i = 0; i < nE_read; ++i) {
            int16_t m6[6]; int64_t lv;
            fread_exact(fc, m6, 12, "short EOM meta");
            fread_exact(fc, &lv, 8, "short EOM lam");
            int sbi = m6[0], me = m6[1], a = m6[2], b = m6[3], rx = m6[4], ry = m6[5];
            req(sbi >= 0 && sbi < nb && saved_stab[static_cast<std::size_t>(sbi)].valid, "invalid EOM block");
            const SavedStab& ss = saved_stab[static_cast<std::size_t>(sbi)];
            const int Ns = static_cast<int>(ss.ops.size());
            req(me == 0 || me == 1, "invalid EOM mode");
            req(a >= 0 && a < Ns && b >= 0 && b < Ns, "invalid EOM op index");
            int rmax = std::max(std::abs(rx), std::abs(ry));
            req(rmax <= MAX_R, "EOM r out of range");
            // Ensure O_a and T_r [H_0, O_b] (and [T, O_b] itself, even at r = 0) do not wrap around on L x L.
            L0_max = std::max<int64_t>(L0_max, rmax + 2 * ss.s_max + 3);
            Iv lam = iv_from_i64(lv) * l_pow;
            if (run_mode != RunMode::kShard) {
                emit_stab_both(ss.ops, ss.Tops, ss.Vops, a, b, rx, ry, 0, me, lam);
                emit_stab_both(ss.ops, ss.Tops, ss.Vops, a, b, rx, ry, 1, me, -lam);
            }
        }
    }

    // Ensure no trailing garbage or read error in certificate or stdin stream.
    uint8_t extra = 0;
    req(std::fread(&extra, 1, 1, fc) == 0 && std::feof(fc) && !std::ferror(fc),
        "trailing bytes or read error in certificate");
    std::fclose(fc);
    if (run_mode != RunMode::kMerge) {
        req(std::fread(&extra, 1, 1, stdin) == 0 && std::feof(stdin) && !std::ferror(stdin),
            "trailing bytes or read error in factor stream");
    }
    if (run_mode == RunMode::kShard) {
        req(have_pending_shard, "shard block not produced");
        req(iv::check_fenv_clean(), "FP exception or rounding-mode corruption in shard");
        FILE* fo = std::fopen(shard_out, "wb");
        req(fo != nullptr, "cannot open shard output");
        bool wok = (std::fwrite(&pending_sh, sizeof(pending_sh), 1, fo) == 1);
        if (wok && !pending_acc.empty()) {
            wok = (std::fwrite(pending_acc.data(), sizeof(Iv), pending_acc.size(), fo) == pending_acc.size());
        }
        if (std::fclose(fo) != 0) wok = false;
        if (!wok) {
            std::remove(shard_out);
            req(false, "shard write or close failed");
        }
        std::printf("SHARD_OK\n");
        return 0;
    }

    if (mode == 1) {
        // Round L0_max up to a multiple of 4 (L = 4(m+1)); if n_lo > 0, enforce n_cap - 2/L0^2 >= n_lo.
        int64_t L0 = ((std::max<int64_t>(L0_max, 4) + 3) / 4) * 4;
        if (nlo_num > 0) {
            __int128 gap_num = static_cast<__int128>(ncap_num) * nlo_den - static_cast<__int128>(nlo_num) * ncap_den;
            __int128 gap_den = static_cast<__int128>(ncap_den) * nlo_den;
            req(gap_num > 0, "n_lo == n_cap cannot cover n_L = n_cap - 2/L^2");
            // Exact ceil(2 * gap_den / gap_num); gap_den <= 10^24, gap_num <= 2e24, no __int128 overflow.
            __int128 need_sq = (2 * gap_den + gap_num - 1) / gap_num;
            constexpr int64_t L0_LIM = 1000000000LL;
            req(need_sq <= static_cast<__int128>(L0_LIM) * static_cast<__int128>(L0_LIM),
                "L0 overflow for n_lo");
            if (static_cast<__int128>(L0) * static_cast<__int128>(L0) < need_sq) {
                int64_t lo = L0 / 4, hi = L0_LIM / 4;
                while (lo < hi) {
                    int64_t mid = lo + (hi - lo) / 2;
                    __int128 lm = static_cast<__int128>(4) * mid;
                    if (lm * lm >= need_sq) hi = mid;
                    else lo = mid + 1;
                }
                L0 = 4 * lo;
            }
        }
        auto eval_sup = [&](ResidualAcc& ra, Iv& c0, Iv& c1, Iv& c2D,
                            double& r0_hi, double& r1_hi, double& dc_hi,
                            double& c1e_hi, double& sup_hi, std::size_t& nbas) {
            ra.finalize(c0, c1, c2D, r0_hi, r1_hi, nbas);
            req(c0.valid() && c1.valid() && c2D.valid() && iv::is_fin(r0_hi) && iv::is_fin(r1_hi),
                "invalid finalized intervals");
            // 0 <= c0 + c1*n + 2*c2D*D + rem <= c0.hi + c1.hi*n + dc_hi*D + r0_hi (since n >= 0, D >= 0).
            // If dc_hi > 0, use D <= n/2.
            dc_hi = iv::add_up(iv::mul_up(2.0, c2D.hi), r1_hi);
            c1e_hi = (dc_hi > 0.0) ? iv::add_up(c1.hi, iv::mul_up(0.5, dc_hi)) : c1.hi;
            double cn_hi = (c1e_hi >= 0.0) ? iv::mul_up(c1e_hi, ncap_iv.hi) : iv::mul_up(c1e_hi, nlo_iv.lo);
            sup_hi = iv::add_up(iv::add_up(c0.hi, cn_hi), r0_hi);
            req(iv::is_fin(sup_hi) && iv::is_fin(c1e_hi) && iv::is_fin(dc_hi), "non-finite sup");
        };
        Iv c0a, c1a, c2a, c0b, c1b, c2b;
        double r0a, r1a, dca, c1ea, supa, r0b, r1b, dcb, c1eb, supb;
        std::size_t nba = 0, nbb = 0;
        eval_sup(ra_a, c0a, c1a, c2a, r0a, r1a, dca, c1ea, supa, nba);
        eval_sup(ra_b, c0b, c1b, c2b, r0b, r1b, dcb, c1eb, supb, nbb);
        const volatile double vs_supa = supa, vs_supb = supb;
        const volatile double vs_c0a = c0a.hi, vs_c1ea = c1ea, vs_r0a = r0a, vs_r1a = r1a, vs_dca = dca;
        const volatile double vs_c0b = c0b.hi, vs_c1eb = c1eb, vs_r0b = r0b, vs_r1b = r1b, vs_dcb = dcb;
        const volatile bool ok_v = (vs_supa < 0.0) && (vs_supb < 0.0);
#if defined(__GNUC__) || defined(__clang__)
        asm volatile("" ::: "memory");
#endif
        req(iv::check_fenv_clean(), "FP exception or rounding-mode corruption detected");
        const bool ok = ok_v;
#if defined(__GNUC__) || defined(__clang__)
        asm volatile("" ::: "memory");
#endif
        std::fesetround(FE_TONEAREST);
        std::printf("MODE=1 Ua=%lld/%lld Ub=%lld/%lld nlo=%lld/%lld ncap=%lld/%lld L0=%lld nE=%lld "
                    "max_eta=%.6e max_tr_eta=%.6e max_eta_c=%.6e\n",
                    static_cast<long long>(Ua_num), static_cast<long long>(Ua_den),
                    static_cast<long long>(Ub_num), static_cast<long long>(Ub_den),
                    static_cast<long long>(nlo_num), static_cast<long long>(nlo_den),
                    static_cast<long long>(ncap_num), static_cast<long long>(ncap_den),
                    static_cast<long long>(L0), static_cast<long long>(nE_read),
                    global_max_eta, global_max_tr_eta, global_max_eta_c);
        std::printf("end_a: basis=%zu c0_hi=%.12g c1e_hi=%.12g r0_hi=%.6e r1_hi=%.6e dc_hi=%.6e sup_hi=%.12e\n",
                    nba, static_cast<double>(vs_c0a), static_cast<double>(vs_c1ea),
                    static_cast<double>(vs_r0a), static_cast<double>(vs_r1a),
                    static_cast<double>(vs_dca), static_cast<double>(vs_supa));
        std::printf("end_b: basis=%zu c0_hi=%.12g c1e_hi=%.12g r0_hi=%.6e r1_hi=%.6e dc_hi=%.6e sup_hi=%.12e\n",
                    nbb, static_cast<double>(vs_c0b), static_cast<double>(vs_c1eb),
                    static_cast<double>(vs_r0b), static_cast<double>(vs_r1b),
                    static_cast<double>(vs_dcb), static_cast<double>(vs_supb));
        std::printf(ok ? "VERIFIED\n" : "NOT VERIFIED\n");
        return ok ? 0 : 1;
    }

    // Mode 2 (WEAK_HW): H_tot(U_1)/V >= c0_lo + mu_eff_lo * n for all L >= L0_max.
    req(L0_req >= L0_max, "L0_req smaller than SD/support L0_max");
    const int64_t L0 = L0_req;
    Iv rem_1, rem_n, rem_2D;
    double r0_hi = 0.0, r1_hi = 0.0;
    std::size_t n_basis = 0;
    ra_a.finalize(rem_1, rem_n, rem_2D, r0_hi, r1_hi, n_basis);
    req(rem_1.valid() && rem_n.valid() && rem_2D.valid() && iv::is_fin(r0_hi) && iv::is_fin(r1_hi),
        "invalid finalized intervals");
    double d_coef_lo = iv::sub_dn(iv::mul_dn(2.0, rem_2D.lo), r1_hi);
    double c0_lo = iv::sub_dn(rem_1.lo, r0_hi);
    double mu_eff_lo = (d_coef_lo < 0.0) ? iv::add_dn(rem_n.lo, iv::mul_dn(0.5, d_coef_lo)) : rem_n.lo;
    const Iv L0_iv = iv_from_i64(L0);
    const Iv L0_sq = L0_iv * L0_iv;
    const Iv n_min_iv = ncap_iv - iv::div_pos(Iv(2.0), L0_sq);
    req(n_min_iv.lo > 0.0, "n_min <= 0");

    double lhs_lo = 0.0, rhs_hi = 0.0;
    if (R0 == 0 && Ub_num == 0) {
        // Exact 5-line bound: H_w(U_1)/V <= e_{free,L}(1) - U_1*(1 - n_L)/2
        // with e_{free,L}(1) = -(8/L^2)(2 csc^2(pi/L) - 1) < -16/pi^2 + 8/(3 L^2) for L = 4(m+1).
        double slope_lo = iv::sub_dn(mu_eff_lo, iv::mul_up(0.5, Ua_iv.hi));
        double sn_lo = (slope_lo >= 0.0) ? iv::mul_dn(slope_lo, n_min_iv.lo) : iv::mul_dn(slope_lo, ncap_iv.hi);
        lhs_lo = iv::add_dn(c0_lo, sn_lo);
        Iv rhs_iv = (-iv::div_pos(Iv(16.0), pi * pi))
                    + iv::div_pos(Iv(8.0), 3.0 * L0_sq)
                    - 0.5 * Ua_iv;
        rhs_hi = rhs_iv.hi;
    } else {
        // General weighted Fermi-shell bound: w(k) = P(k)^2 >= 0, h_L >= h_0 = U_1 / 16.
        // LHS >= c0_lo + mu_eff_lo * n_L for n_L in [7/8 - 2/L0^2, 7/8].
        double sn_lo = (mu_eff_lo >= 0.0) ? iv::mul_dn(mu_eff_lo, n_min_iv.lo) : iv::mul_dn(mu_eff_lo, ncap_iv.hi);
        lhs_lo = iv::add_dn(c0_lo, sn_lo);
        const int MQ = static_cast<int>(M_quad);
        const int MQ2 = 2 * MQ;
        std::vector<Iv> ctQ, stQ;
        build_trig_table(MQ2, pi, ctQ, stQ);
        auto ibzQ = build_ibz_any(MQ, false);
        const Iv hq = iv::div_pos(pi, Iv(static_cast<double>(MQ)));  // cell half-width
        const Iv hq2 = hq * hq;
        const Iv h0 = iv::div_pos(Ua_iv, Iv(16.0));
        const double delta = 0.015625;  // 1/64, exact
        const double inv_d = 64.0;      // exact
        const int side = static_cast<int>(2 * R0 + 1);
        // Precompute non-negative-quadrant cosine coefficients of D4-invariant P(k) = sum p_r cos(k.r)
        // = sum_{rx=0}^{R0} sum_{ry=0}^{R0} c_{rx,ry} cos(rx k1) cos(ry k2), plus P1, P2 derivative bounds.
        struct PC { int rx, ry; Iv c; };
        std::vector<PC> pcs;
        double P1 = 0.0, P2 = 0.0;
        for (int rx = -static_cast<int>(R0); rx <= static_cast<int>(R0); ++rx) {
            for (int ry = -static_cast<int>(R0); ry <= static_cast<int>(R0); ++ry) {
                Iv pv = p_iv[static_cast<std::size_t>(rx + static_cast<int>(R0)) * side +
                             static_cast<std::size_t>(ry + static_cast<int>(R0))];
                double pm = pv.mag();
                if (pm == 0.0) continue;
                int ax = std::abs(rx);
                P1 = iv::add_up(P1, iv::mul_up(static_cast<double>(ax), pm));
                P2 = iv::add_up(P2, iv::mul_up(static_cast<double>(ax * ax), pm));
                if (rx >= 0 && ry >= 0) {
                    double mult = (rx > 0 ? 2.0 : 1.0) * (ry > 0 ? 2.0 : 1.0);
                    pcs.push_back({rx, ry, mult * pv});
                }
            }
        }
        const double dP_cell = iv::mul_up(iv::mul_up(2.0, hq.hi), P1);
        const Iv mu0 = iv::rat(-248, 1000);
        const Iv mu1 = iv::rat(-224, 1000);
        const Iv dm = iv::rat(4, 1000);
        const Iv inv_dm = Iv(250.0);  // exact 1 / 0.004
        auto g_of = [&](Iv e) -> Iv {
            // g(e) = min(e, 0) - h0 * clamp(-e / delta, 0, 1), monotone non-decreasing, <= 0.
            auto g_pt = [&](double x, bool upper) -> double {
                if (x >= 0.0) return 0.0;
                if (x <= -delta) return upper ? iv::sub_up(x, h0.lo) : iv::sub_dn(x, h0.hi);
                // x in (-delta, 0): g(x) = x * (1 + h0 / delta)
                Iv sl = Iv(1.0) + h0 * inv_d;
                return upper ? iv::mul_up(x, sl.lo) : iv::mul_dn(x, sl.hi);
            };
            return Iv(g_pt(e.lo, false), g_pt(e.hi, true));
        };
        auto ramp_lo = [&](Iv e, Iv top) -> double {
            // lower bound on clamp((top - e) / dm, 0, 1) (decreasing in e)
            double v = iv::mul_dn(iv::sub_dn(top.lo, e.hi), inv_dm.lo);
            return v <= 0.0 ? 0.0 : (v >= 1.0 ? 1.0 : v);
        };
        auto ramp_hi = [&](Iv e, Iv top) -> double {
            double v = iv::mul_up(iv::sub_up(top.hi, e.lo), inv_dm.hi);
            return v <= 0.0 ? 0.0 : (v >= 1.0 ? 1.0 : v);
        };
        double If_hi = 0.0, Lf_max = 0.0;
        double Ie0_hi = 0.0, n0_lo = 0.0, n0_hi = 0.0, n1_lo = 0.0;
        const double hq2_6 = iv::div_up(hq2.hi, 6.0);
        const double g_lip = iv::add_up(1.0, iv::mul_up(h0.hi, inv_d));
        const Iv inv_MQ2 = iv::rat(1, static_cast<int64_t>(MQ) * MQ);
        for (const auto& kp : ibzQ) {
            Iv wk = static_cast<double>(kp.w) * inv_MQ2;
            Iv c1 = ctQ[kp.h1], s1 = stQ[kp.h1];
            Iv c2 = ctQ[kp.h2], s2 = stQ[kp.h2];
            Iv ec = (-2.0) * (c1 + c2);
            double de = iv::mul_up(2.0, iv::add_up(
                iv::mul_up(hq.hi, iv::add_up(s1.mag(), s2.mag())), hq2.hi));
            Iv e_iv(iv::sub_dn(ec.lo, de), iv::add_up(ec.hi, de));
            // Evaluate P(k_j) only if e_iv.lo < 0 (since g == 0 for e >= 0).
            if (e_iv.lo < 0.0) {
                Iv Pc(0.0);
                for (const auto& t : pcs) {
                    int i1 = (t.rx * kp.h1) % MQ2;
                    int i2 = (t.ry * kp.h2) % MQ2;
                    Pc += t.c * ctQ[i1] * ctQ[i2];
                }
                Iv P_iv(iv::sub_dn(Pc.lo, dP_cell), iv::add_up(Pc.hi, dP_cell));
                double pmag = P_iv.mag();
                double w_hi = iv::mul_up(pmag, pmag);
                double w_lo = (P_iv.lo > 0.0) ? iv::mul_dn(P_iv.lo, P_iv.lo)
                            : ((P_iv.hi < 0.0) ? iv::mul_dn(P_iv.hi, P_iv.hi) : 0.0);
                double w1_hi = iv::mul_up(iv::mul_up(2.0, pmag), P1);
                Iv g_iv = g_of(e_iv);
                double gmag = g_iv.mag();
                // Local l1-Lipschitz constant of f(k) = 2 w(k) g(eps_k) on this cell.
                double lf_c = iv::mul_up(2.0, iv::add_up(
                    iv::mul_up(w1_hi, gmag), iv::mul_up(iv::mul_up(2.0, w_hi), g_lip)));
                Lf_max = iv::dmax(Lf_max, lf_c);
                double cell_f_hi;
                if (e_iv.hi < -delta) {
                    // Iterated 1D C^2 midpoint rule (no f_12 term):
                    //   |avg_x f(x, y) - f(0, y)| <= (hq^2 / 6) sup |f_11|,
                    //   |avg_y f(0, y) - f(0, 0)| <= (hq^2 / 6) sup |f_22|,
                    // so |avg_{[-hq,hq]^2} f - f(0, 0)| <= (hq^2 / 6) (sup |f_11| + sup |f_22|).
                    // Here g(e) = e - h0, g' = 1, g'' = 0, |e_j| <= 2, |e_jj| <= 2.
                    double w2_hi = iv::mul_up(2.0, iv::add_up(iv::mul_up(P1, P1), iv::mul_up(pmag, P2)));
                    double fjj = iv::mul_up(2.0, iv::add_up(
                        iv::mul_up(w2_hi, gmag),
                        iv::add_up(iv::mul_up(4.0, w1_hi), iv::mul_up(2.0, w_hi))));
                    Iv wc = Pc * Pc;
                    if (wc.lo < 0.0) wc.lo = 0.0;
                    Iv fc_iv = 2.0 * wc * (ec - h0);
                    cell_f_hi = iv::add_up(fc_iv.hi, iv::mul_up(hq2_6, iv::mul_up(2.0, fjj)));
                } else {
                    Iv f_iv = 2.0 * Iv(w_lo, w_hi) * g_iv;
                    cell_f_hi = f_iv.hi;
                }
                double term = (cell_f_hi >= 0.0) ? iv::mul_up(wk.hi, cell_f_hi) : iv::mul_up(wk.lo, cell_f_hi);
                If_hi = iv::add_up(If_hi, term);
            }
            if (Ub_num > 0) {
                // 2 * min(eps - mu0, 0)
                if (e_iv.lo < mu0.hi) {
                    double ce_hi;
                    if (e_iv.hi < mu0.lo) {
                        // C^2 midpoint: |2 e_11| + |2 e_22| <= 8.
                        ce_hi = iv::add_up((2.0 * (ec - mu0)).hi, iv::mul_up(hq2_6, 8.0));
                    } else {
                        double em = iv::sub_up(e_iv.hi, mu0.lo);
                        ce_hi = (em < 0.0) ? iv::mul_up(2.0, em) : 0.0;
                    }
                    double te = (ce_hi >= 0.0) ? iv::mul_up(wk.hi, ce_hi) : iv::mul_up(wk.lo, ce_hi);
                    Ie0_hi = iv::add_up(Ie0_hi, te);
                }
                n0_lo = iv::add_dn(n0_lo, iv::mul_dn(iv::mul_dn(2.0, wk.lo), ramp_lo(e_iv, mu0)));
                n0_hi = iv::add_up(n0_hi, iv::mul_up(iv::mul_up(2.0, wk.hi), ramp_hi(e_iv, mu0 + dm)));
                n1_lo = iv::add_dn(n1_lo, iv::mul_dn(iv::mul_dn(2.0, wk.lo), ramp_lo(e_iv, mu1)));
            }
        }
        // Riemann-sum error on L x L grid: avg_{[-pi/L, pi/L]^2} (|dk1| + |dk2|) = pi / L.
        const double pi_L = iv::div_up(pi.hi, L0_iv.lo);
        rhs_hi = iv::add_up(If_hi, iv::mul_up(Lf_max, pi_L));
        if (Ub_num > 0) {
            // Lip_1 of 2 * ramp(eps) is 2 * 2 / dm = 1000; Lip_1 of 2 * min(eps - mu0, 0) is 4.
            const double dn_err = iv::mul_up(1000.0, pi_L);
            const double n0L_lo = iv::sub_dn(n0_lo, dn_err);
            const double n0L_hi = iv::add_up(n0_hi, dn_err);
            const double n1L_lo = iv::sub_dn(n1_lo, dn_err);
            req(n0L_hi <= ncap_iv.lo && n1L_lo >= ncap_iv.hi,
                "e_free(7/8) bracket n_L(mu0) <= 7/8 <= n_L(mu1) failed (increase M_quad or L0_req)");
            double Ie0L_hi = iv::add_up(Ie0_hi, iv::mul_up(4.0, pi_L));
            Iv ef_ub = Iv(Ie0L_hi) + mu0 * ncap_iv + (mu1 - mu0) * Iv(0.0, iv::sub_up(ncap_iv.hi, n0L_lo));
            Iv ehf_ub = ef_ub + Ua_iv * iv::rat(49, 256);
            rhs_hi = iv::add_up(rhs_hi, (Ub_iv * ehf_ub).hi);
        }
    }

    req(iv::is_fin(lhs_lo) && iv::is_fin(rhs_hi) &&
        iv::is_fin(c0_lo) && iv::is_fin(mu_eff_lo) && iv::is_fin(d_coef_lo),
        "non-finite mode-2 bound");
    const double margin_lo = iv::sub_dn(lhs_lo, rhs_hi);
    req(iv::is_fin(margin_lo), "non-finite mode-2 margin");
    const volatile double vs_c0 = c0_lo, vs_mu = mu_eff_lo, vs_r0 = r0_hi, vs_r1 = r1_hi, vs_dc = d_coef_lo;
    const volatile double vs_lhs = lhs_lo, vs_rhs = rhs_hi, vs_mar = margin_lo;
    const volatile bool ok_v = (vs_lhs > vs_rhs);
#if defined(__GNUC__) || defined(__clang__)
    asm volatile("" ::: "memory");
#endif
    req(iv::check_fenv_clean(), "FP exception or rounding-mode corruption detected");
    const bool ok = ok_v;
#if defined(__GNUC__) || defined(__clang__)
    asm volatile("" ::: "memory");
#endif
    std::fesetround(FE_TONEAREST);
    std::printf("MODE=2 U1=%lld/%lld lam=%lld/%lld R0=%lld ncap=%lld/%lld L0=%lld L0_sd=%lld "
                "basis=%zu max_eta=%.6e max_tr_eta=%.6e\n",
                static_cast<long long>(Ua_num), static_cast<long long>(Ua_den),
                static_cast<long long>(Ub_num), static_cast<long long>(Ub_den),
                static_cast<long long>(R0),
                static_cast<long long>(ncap_num), static_cast<long long>(ncap_den),
                static_cast<long long>(L0), static_cast<long long>(L0_max),
                n_basis, global_max_eta, global_max_tr_eta);
    std::printf("c0_lo=%.17g mu_eff_lo=%.17g r0_hi=%.6e r1_hi=%.6e d_coef_lo=%.6e\n",
                static_cast<double>(vs_c0), static_cast<double>(vs_mu),
                static_cast<double>(vs_r0), static_cast<double>(vs_r1), static_cast<double>(vs_dc));
    std::printf("lhs_lo=%.17g rhs_hi=%.17g margin_lo=%.12e\n",
                static_cast<double>(vs_lhs), static_cast<double>(vs_rhs), static_cast<double>(vs_mar));
    std::printf(ok ? "VERIFIED\n" : "NOT VERIFIED\n");
    return ok ? 0 : 1;
}

int main(int argc, char** argv) {
    try {
        return run_main(argc, argv);
    } catch (const std::exception&) {
        fail("internal error or allocation failure");
    } catch (...) {
        fail("unknown internal error");
    }
}
