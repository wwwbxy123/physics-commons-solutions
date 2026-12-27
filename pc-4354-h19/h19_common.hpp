// h19_common.hpp: Shared certified IEEE-754 FE_UPWARD primitives and exact
// SU(2) arrow-diagram / fermion-monomial algebra for H19 verification.
// Zero libm transcendentals, zero RREF, zero asserts (all checks use req()).
// D4 numbering:
//   0:(x,y) 1:(-x,y) 2:(x,-y) 3:(-x,-y) [inversion I]
//   4:(y,x) 5:(-y,x) 6:(y,-x) 7:(-y,-x)

#ifndef H19_COMMON_HPP
#define H19_COMMON_HPP

#include "iv.hpp"

#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <exception>
#include <map>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

extern "C" bool gram_2limb_exact_upper(
    int N, int r,
    const int32_t* hi, const int32_t* lo,
    int64_t* P_hh, int64_t* P_hl, int64_t* P_ll,
    int64_t* scratch_hl);

namespace h19 {

using iv::Iv;

constexpr int MAXA = 10;
constexpr int MAX_D = 2048;
constexpr int MAX_M = 1024;
constexpr int MAX_R = 64;
constexpr int MAX_J = 16;

[[noreturn]] inline void fail(const char* msg) {
    std::fprintf(stderr, "ERROR: %s\n", msg);
    std::printf("NOT VERIFIED\n");
    std::fflush(stdout);
    std::exit(1);
}

inline void req(bool cond, const char* msg) {
    if (!cond) fail(msg);
}

inline void fread_exact(FILE* f, void* buf, std::size_t n, const char* what) {
    if (n == 0) return;
    req(std::fread(buf, 1, n, f) == n, what);
}

inline int imod(int x, int m) {
    int r = x % m;
    return (r < 0) ? (r + m) : r;
}

inline double pow2_exact(int e) {
    req(e >= -900 && e <= 900, "pow2 exponent out of range");
    uint64_t bits = static_cast<uint64_t>(1023 + e) << 52;
    double d;
    std::memcpy(&d, &bits, sizeof(d));
    return d;
}

inline Iv iv_from_i64(int64_t x) {
    if (x == 0) return Iv(0.0, 0.0);
    bool neg = (x < 0);
    uint64_t u = neg ? (0ULL - static_cast<uint64_t>(x)) : static_cast<uint64_t>(x);
    uint64_t lo_u = u & ((1ULL << 30) - 1ULL);
    uint64_t hi_u = u >> 30;  // <= 2^33, exact
    double dh = static_cast<double>(hi_u) * 0x1p30;
    double dl = static_cast<double>(lo_u);
    Iv r(iv::add_dn(dh, dl), iv::add_up(dh, dl));
    return neg ? (-r) : r;
}

inline Iv iv_from_u128(unsigned __int128 u) {
    uint64_t l0 = static_cast<uint64_t>(u & ((1ULL << 40) - 1ULL));
    uint64_t l1 = static_cast<uint64_t>((u >> 40) & ((1ULL << 40) - 1ULL));
    uint64_t l2 = static_cast<uint64_t>(u >> 80);  // < 2^48, exact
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

inline Iv atan_inv(int m) {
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
    double rem = iv::div_up(term.mag(), 41.0);
    return sum + Iv(-rem, rem);
}

inline Iv compute_pi() {
    Iv pi = 4.0 * (4.0 * atan_inv(5) - atan_inv(239));
    req(pi.valid() && pi.lo > 3.141592653589 && pi.hi < 3.141592653591, "pi sanity failed");
    return pi;
}

inline Iv inv_sqrt2_iv() {
    double s2_hi = 0.0;
    req(iv::sqrt_up_checked(2.0, s2_hi), "sqrt(2) failed");
    double s2_lo = iv::div_dn(2.0, s2_hi);
    req(iv::mul_up(s2_lo, s2_lo) <= 2.0 && iv::mul_dn(s2_hi, s2_hi) >= 2.0, "sqrt(2) bracket failed");
    return Iv(0.5 * s2_lo, 0.5 * s2_hi);
}

// Certified cos(x), sin(x) for x in [-0.8, 0.8] via Taylor + Lagrange remainder.
inline void sincos_small(Iv x, Iv& s_out, Iv& c_out) {
    req(x.valid() && x.lo >= -0.8 && x.hi <= 0.8, "sincos_small out of range");
    double xm = x.mag();
    double x2_lo = (x.lo > 0.0) ? iv::mul_dn(x.lo, x.lo)
                 : (x.hi < 0.0) ? iv::mul_dn(-x.hi, -x.hi) : 0.0;
    Iv x2(x2_lo, iv::mul_up(xm, xm));
    Iv c_sum(1.0), c_term(1.0);
    for (int k = 1; k <= 9; ++k) {
        double denom = static_cast<double>((2 * k - 1) * (2 * k));
        c_term = iv::div_pos(iv::mul_nn(c_term, x2), Iv(denom));
        if (k & 1) c_sum -= c_term;
        else c_sum += c_term;
    }
    Iv c_next = iv::div_pos(iv::mul_nn(c_term, x2), Iv(380.0));
    c_out = c_sum + Iv(-c_next.hi, c_next.hi);

    Iv s_sum = x, s_term = x;
    for (int k = 1; k <= 9; ++k) {
        double denom = static_cast<double>((2 * k) * (2 * k + 1));
        s_term = iv::div_pos(s_term * x2, Iv(denom));
        if (k & 1) s_sum -= s_term;
        else s_sum += s_term;
    }
    Iv s_next = iv::div_pos(s_term * x2, Iv(420.0));
    double sr = s_next.mag();
    s_out = s_sum + Iv(-sr, sr);
}

// Certified cos(x), sin(x) for any narrow interval x with |x| <= 1e6 and width <= 0.02.
inline void sincos_any(Iv x, Iv pi, Iv& s_out, Iv& c_out) {
    req(x.valid() && x.mag() <= 1e6 && iv::sub_up(x.hi, x.lo) <= 0.02, "sincos_any range");
    Iv hpi = 0.5 * pi;
    double qd = x.mid_approx() / hpi.mid_approx();
    int64_t q = static_cast<int64_t>(qd >= 0.0 ? qd + 0.5 : qd - 0.5);
    Iv r = x - iv_from_i64(q) * hpi;
    req(r.lo >= -0.8 && r.hi <= 0.8, "sincos_any reduction failed");
    Iv s, c;
    sincos_small(r, s, c);
    int m = static_cast<int>(((q % 4) + 4) % 4);
    if (m == 0) { s_out = s; c_out = c; }
    else if (m == 1) { s_out = c; c_out = -s; }
    else if (m == 2) { s_out = -s; c_out = -c; }
    else { s_out = -c; c_out = s; }
}

// Certified tables cos(2*pi*j/M), sin(2*pi*j/M) for j = 0..M-1 (any M >= 2).
inline void build_trig_table(int M, Iv pi, std::vector<Iv>& ct, std::vector<Iv>& st) {
    req(M >= 2 && M <= 1000000, "invalid trig table M");
    ct.resize(M); st.resize(M);
    for (int j = 0; j < M; ++j) {
        int64_t j8 = 8LL * j;
        int q = static_cast<int>(j8 / M);
        int64_t rem = j8 - static_cast<int64_t>(q) * M;
        bool flip = (q & 1) != 0;
        int64_t num = flip ? (M - rem) : rem;
        Iv alpha = iv::div_pos(pi * static_cast<double>(num), Iv(static_cast<double>(4LL * M)));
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
        else if ((M % 2 == 0) && j == M / 2) { cj = Iv(-1.0); sj = Iv(0.0); }
        Iv n2 = cj * cj + sj * sj;
        req(cj.valid() && sj.valid() && n2.lo <= 1.0 && n2.hi >= 1.0, "trig sanity failed");
        ct[j] = cj; st[j] = sj;
    }
}

// Split int64 u (|u| <= 2^49) into exact u = hi * 2^25 + lo with |hi| < 2^25, 0 <= lo < 2^25.
inline void split_u_2limb(const int64_t* u, std::size_t n, int32_t* hi, int32_t* lo) {
    constexpr int64_t ULIM = 1LL << 49;
    constexpr int64_t MASK = (1LL << 25) - 1LL;
    for (std::size_t i = 0; i < n; ++i) {
        int64_t v = u[i];
        req(v >= -ULIM && v <= ULIM, "factor entry exceeds 2^49");
        int64_t l = static_cast<int64_t>(static_cast<uint64_t>(v) & static_cast<uint64_t>(MASK));
        int64_t h = (v - l) / (1LL << 25);
        req(h * (1LL << 25) + l == v, "2-limb split check failed");
        hi[i] = static_cast<int32_t>(h);
        lo[i] = static_cast<int32_t>(l);
    }
}

inline __int128 combine_gram_i128(int64_t hh, int64_t hl, int64_t ll) {
    constexpr __int128 S25 = static_cast<__int128>(1) << 25;
    constexpr __int128 S50 = static_cast<__int128>(1) << 50;
    return static_cast<__int128>(hh) * S50 + static_cast<__int128>(hl) * S25 + static_cast<__int128>(ll);
}

// ---- Lattice & D4 ----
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

inline std::pair<int, int> d4_int(int x, int y, int g) {
    switch (g) {
        case 0: return { x,  y};
        case 1: return {-x,  y};
        case 2: return { x, -y};
        case 3: return {-x, -y};
        case 4: return { y,  x};
        case 5: return {-y,  x};
        case 6: return { y, -x};
        case 7: return {-y, -x};
        default: fail("invalid D4 element");
    }
}

inline Pt d4_act(Pt p, int g) {
    auto [gx, gy] = d4_int(p.x, p.y, g);
    req(gx >= -120 && gx <= 120 && gy >= -120 && gy <= 120, "d4_act overflow");
    return {static_cast<int8_t>(gx), static_cast<int8_t>(gy)};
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

// Valid when u is sorted and every value in u has multiplicity <= 2.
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

inline constexpr int P6[6][3] = {{0,1,2},{0,2,1},{1,0,2},{1,2,0},{2,0,1},{2,1,0}};

// Certified interval S_3 straightener (no RREF, no tolerance dropping, strict lex decrease).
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
            Iv fac = iv::rat(-others[q].second, c_self);
            std::vector<std::pair<uint64_t, Iv>> sub = get(others[q].first);
            for (const auto& kv : sub) raw.push_back({kv.first, fac * kv.second});
        }
        std::sort(raw.begin(), raw.end(), [](const auto& x, const auto& y) { return x.first < y.first; });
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
    uint8_t phi = 0;
    int8_t data[4 * MAXA]{};
    bool operator==(const STKey& o) const {
        return a == o.a && phi == o.phi &&
               std::memcmp(data, o.data, static_cast<std::size_t>(4 * a)) == 0;
    }
};
struct STKeyHash {
    std::size_t operator()(const STKey& k) const {
        uint64_t h = 1469598103934665603ULL ^ (static_cast<uint64_t>(k.a) * 131ULL + k.phi);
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
    int a = 0, phi = 0, ns = 0, nt = 0;
    Pt S[MAXA]{}, T[MAXA]{};
    Pt ds[MAXA]{}, dt[MAXA]{};
    uint8_t u[MAXA]{};
    bool dbl_s = false, dbl_t = false;
    Pt rep_s{0, 0}, rep_t{0, 0};
    std::unordered_map<uint64_t, Iv> raw;
};

// General ResidualAcc supporting J = 0 (local, no translation), J = 1 (TI), and J >= 2 (J-periodic with psh).
struct ResidualAcc {
    int J = 1, c1 = 0, c2 = 0, gmask = 255;
    std::vector<int> gs;
    int eps_g[8]{};
    int psh[8]{};
    std::unordered_map<STKey, int, STKeyHash> st_map;
    std::vector<OrbitAcc> orbs;
    std::unordered_map<uint64_t, IvStraightener> straights;

    void init(int J_, int c1_, int c2_, int gmask_, const int* psh_in = nullptr) {
        req(J_ >= 0 && J_ <= MAX_J, "invalid J");
        req((gmask_ & ~255) == 0, "invalid gmask bits");
        J = J_; c1 = c1_; c2 = c2_; gmask = gmask_;
        gs.clear();
        for (int g = 0; g < 8; ++g) {
            psh[g] = (psh_in && J > 1) ? imod(psh_in[g], J) : 0;
            if ((gmask >> g) & 1) gs.push_back(g);
        }
        req(!gs.empty() && (gmask & 1) && (8 % gs.size() == 0), "invalid gmask");
        // Verify gs is a subgroup of D4 and preserves q up to +-1 mod J, and psh is a valid cocycle.
        for (int g : gs) {
            if (J > 1) {
                auto [e1x, e1y] = d4_int(1, 0, g);
                auto [e2x, e2y] = d4_int(0, 1, g);
                int q1 = chi(e1x, e1y), q2 = chi(e2x, e2y);
                if (q1 == imod(c1, J) && q2 == imod(c2, J)) eps_g[g] = 1;
                else if (q1 == imod(-c1, J) && q2 == imod(-c2, J)) eps_g[g] = -1;
                else fail("gmask element does not map q to +-q mod J");
            } else eps_g[g] = 1;
        }
        if (J > 1) req(psh[0] == 0, "psh[0] must be 0");
        for (int g1 : gs) {
            for (int g2 : gs) {
                auto [a1, b1] = d4_int(1, 2, g2);
                auto [a2, b2] = d4_int(a1, b1, g1);
                int g12 = -1;
                for (int g : gs) {
                    auto [x, y] = d4_int(1, 2, g);
                    if (x == a2 && y == b2) { g12 = g; break; }
                }
                req(g12 >= 0, "gmask not closed under composition");
                if (J > 1) {
                    for (int s = 0; s < J; ++s)
                        req(g_phi(g1, g_phi(g2, s)) == g_phi(g12, s), "psh not a group action");
                }
            }
        }
        st_map.clear(); orbs.clear();
    }

    int chi(int x, int y) const { return (J <= 1) ? 0 : imod(c1 * x + c2 * y, J); }
    int g_phi(int g, int s) const { return (J <= 1) ? 0 : imod(eps_g[g] * s + psh[g], J); }
    int canon_phi(int s) const {
        if (J <= 1) return 0;
        int b = imod(s, J);
        for (int g : gs) b = std::min(b, g_phi(g, s));
        return b;
    }

    IvStraightener& get_st(const uint8_t* u, int a) {
        uint64_t uk = pack_vec(u, a);
        auto it = straights.find(uk);
        if (it != straights.end()) return it->second;
        IvStraightener s; s.a = a;
        for (int i = 0; i < a; ++i) s.u[i] = u[i];
        return straights.emplace(uk, std::move(s)).first->second;
    }

    static void make_key(const Pt* S, const Pt* T, int a, int phi, STKey& k) {
        k.a = static_cast<uint8_t>(a);
        k.phi = static_cast<uint8_t>(phi);
        for (int i = 0; i < a; ++i) {
            k.data[2 * i] = S[i].x; k.data[2 * i + 1] = S[i].y;
            k.data[2 * a + 2 * i] = T[i].x; k.data[2 * a + 2 * i + 1] = T[i].y;
        }
    }

    static bool key_lt(const STKey& x, const STKey& y, int a) {
        if (x.phi != y.phi) return x.phi < y.phi;
        return std::memcmp(x.data, y.data, static_cast<std::size_t>(4 * a)) < 0;
    }

    void add(const Arrow* d, int a, Iv coef, int phi0 = 0) {
        if (coef.lo == 0.0 && coef.hi == 0.0) return;
        req(a >= 0 && a <= MAXA, "arrow count out of range");
        if (a == 0) {
            STKey key{};
            auto it = st_map.find(key);
            int oid;
            if (it == st_map.end()) {
                oid = static_cast<int>(orbs.size());
                OrbitAcc o; o.a = 0; o.phi = 0;
                orbs.push_back(std::move(o));
                st_map[key] = oid;
            } else oid = it->second;
            orbs[oid].raw[0] += coef;
            return;
        }
        Pt sS[MAXA]{}, sT[MAXA]{};
        for (int i = 0; i < a; ++i) { sS[i] = d[i].s; sT[i] = d[i].t; }
        isort(sS, a); isort(sT, a);
        for (int i = 0; i + 2 < a; ++i) {
            if (sS[i] == sS[i + 2] || sT[i] == sT[i + 2]) return;
        }
        int ph = (J <= 1) ? 0 : imod(phi0, J);
        STKey best{}, cand{};
        bool have = false;
        int brv = 0, bg = 0, bsx = 0, bsy = 0, bphi = 0;
        Pt bS[MAXA]{}, bT[MAXA]{}, gS[MAXA]{}, gT[MAXA]{}, cS[MAXA]{}, cT[MAXA]{};
        for (int rv = 0; rv < 2; ++rv) {
            const Pt* src = rv ? sT : sS;
            const Pt* tgt = rv ? sS : sT;
            for (int g : gs) {
                int mx = 0, my = 0;
                if (J >= 1) { mx = 127; my = 127; }
                for (int i = 0; i < a; ++i) {
                    gS[i] = d4_act(src[i], g);
                    gT[i] = d4_act(tgt[i], g);
                    if (J >= 1) {
                        mx = std::min(mx, std::min(static_cast<int>(gS[i].x), static_cast<int>(gT[i].x)));
                        my = std::min(my, std::min(static_cast<int>(gS[i].y), static_cast<int>(gT[i].y)));
                    }
                }
                for (int i = 0; i < a; ++i) {
                    int sx = gS[i].x - mx, sy = gS[i].y - my;
                    int tx = gT[i].x - mx, ty = gT[i].y - my;
                    req(sx >= -120 && sx <= 120 && sy >= -120 && sy <= 120 &&
                        tx >= -120 && tx <= 120 && ty >= -120 && ty <= 120, "shifted coord overflow");
                    cS[i] = {static_cast<int8_t>(sx), static_cast<int8_t>(sy)};
                    cT[i] = {static_cast<int8_t>(tx), static_cast<int8_t>(ty)};
                }
                isort(cS, a); isort(cT, a);
                int cphi = (J <= 1) ? 0 : imod(g_phi(g, ph) + chi(mx, my), J);
                make_key(cS, cT, a, cphi, cand);
                if (!have || key_lt(cand, best, a)) {
                    have = true; best = cand;
                    brv = rv; bg = g; bsx = -mx; bsy = -my; bphi = cphi;
                    for (int i = 0; i < a; ++i) { bS[i] = cS[i]; bT[i] = cT[i]; }
                }
            }
        }
        auto it = st_map.find(best);
        int oid;
        if (it == st_map.end()) {
            oid = static_cast<int>(orbs.size());
            OrbitAcc o; o.a = a; o.phi = bphi;
            for (int i = 0; i < a; ++i) { o.S[i] = bS[i]; o.T[i] = bT[i]; }
            for (int i = 0; i < a; ++i) {
                if (i == 0 || bS[i] != bS[i - 1]) o.ds[o.ns++] = bS[i];
                else if (!o.dbl_s) { o.dbl_s = true; o.rep_s = bS[i]; }
                o.u[i] = static_cast<uint8_t>(o.ns - 1);
            }
            for (int i = 0; i < a; ++i) {
                if (i == 0 || bT[i] != bT[i - 1]) o.dt[o.nt++] = bT[i];
                else if (!o.dbl_t) { o.dbl_t = true; o.rep_t = bT[i]; }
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

    std::map<uint64_t, Iv> reduce_orbit(const OrbitAcc& o) {
        int a = o.a;
        std::vector<StabElem> stab;
        Pt gS[MAXA]{}, gT[MAXA]{}, cS[MAXA]{}, cT[MAXA]{};
        for (int rv = 0; rv < 2; ++rv) {
            const Pt* src = rv ? o.T : o.S;
            const Pt* tgt = rv ? o.S : o.T;
            for (int g : gs) {
                int mx = 0, my = 0;
                if (J >= 1) { mx = 127; my = 127; }
                for (int i = 0; i < a; ++i) {
                    gS[i] = d4_act(src[i], g); gT[i] = d4_act(tgt[i], g);
                    if (J >= 1) {
                        mx = std::min(mx, std::min(static_cast<int>(gS[i].x), static_cast<int>(gT[i].x)));
                        my = std::min(my, std::min(static_cast<int>(gS[i].y), static_cast<int>(gT[i].y)));
                    }
                }
                int cphi = (J <= 1) ? 0 : imod(g_phi(g, o.phi) + chi(mx, my), J);
                if (cphi != o.phi) continue;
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
                    e.ms[i] = static_cast<uint8_t>(std::lower_bound(dst_s, dst_s + nds, p) - dst_s);
                }
                for (int i = 0; i < o.nt; ++i) {
                    Pt p = d4_act(o.dt[i], g);
                    p = {static_cast<int8_t>(p.x - mx), static_cast<int8_t>(p.y - my)};
                    e.mt[i] = static_cast<uint8_t>(std::lower_bound(dst_t, dst_t + ndt, p) - dst_t);
                }
                stab.push_back(e);
            }
        }
        req(!stab.empty() && ((2 * gs.size()) % stab.size() == 0), "invalid stabilizer size");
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
        IvStraightener& st = get_st(o.u, a);
        std::map<uint64_t, Iv> red;
        for (const auto& kv : avg) {
            if (kv.second.lo == 0.0 && kv.second.hi == 0.0) continue;
            for (const auto& sv : st.get(kv.first)) red[sv.first] += kv.second * sv.second;
        }
        return red;
    }

    // Finalize for J >= 1: returns rem_1, rem_2D[canon_phi], r0_hi, r1_hi[canon_phi]
    // using exact weighted AM-GM (for md == 1: (2, 1/8) if a <= 3, (1, 1/4) if a >= 4;
    // (1/2, 1/2) otherwise; all exact dyadic with 4 * ws * wt = 1).
    void finalize_per(Iv& rem_1, std::vector<Iv>& rem_2D, double& r0_hi,
                      std::vector<double>& r1_hi, std::size_t& n_basis) {
        req(J >= 1, "finalize_per requires J >= 1");
        rem_1 = Iv(0.0);
        rem_2D.assign(J, Iv(0.0));
        r0_hi = 0.0;
        r1_hi.assign(J, 0.0);
        n_basis = 0;
        for (const OrbitAcc& o : orbs) {
            int a = o.a;
            if (a == 0) {
                for (const auto& kv : o.raw) rem_1 += kv.second;
                continue;
            }
            if (a == 2 && o.S[0] == Pt{0, 0} && o.S[1] == Pt{0, 0} &&
                o.T[0] == Pt{0, 0} && o.T[1] == Pt{0, 0}) {
                int cp = canon_phi(o.phi);
                for (const auto& kv : o.raw) rem_2D[cp] += kv.second;
                continue;
            }
            auto red = reduce_orbit(o);
            double msum = 0.0;
            for (const auto& kv : red) {
                req(kv.second.valid(), "invalid reduced residual interval");
                msum = iv::add_up(msum, kv.second.mag());
                ++n_basis;
            }
            if (msum == 0.0) continue;
            // |w(A^+ B)| <= ws * w(A^+ A) + wt * w(B^+ B) with 4 * ws * wt = 1 (exact dyadic).
            double ws = 0.5, wt = 0.5;
            const double wd = (a >= 4) ? 1.0 : 2.0;
            const double wn = (a >= 4) ? 0.25 : 0.125;
            if (o.dbl_s && !o.dbl_t) { ws = wd; wt = wn; }
            else if (!o.dbl_s && o.dbl_t) { ws = wn; wt = wd; }
            auto acc_side = [&](bool dbl, Pt rep, const Pt* ds, int ns, double wside) {
                double mw = iv::mul_up(msum, wside);
                if (dbl) {
                    int cp = canon_phi(o.phi + chi(rep.x, rep.y));
                    r1_hi[cp] = iv::add_up(r1_hi[cp], iv::mul_up(mw, static_cast<double>(1 << ns)));
                } else {
                    r0_hi = iv::add_up(r0_hi, mw);
                    for (int i = 0; i < a; ++i) {
                        int cp = canon_phi(o.phi + chi(ds[i].x, ds[i].y));
                        r1_hi[cp] = iv::add_up(r1_hi[cp], iv::mul_up(mw, static_cast<double>(1 << i)));
                    }
                }
            };
            acc_side(o.dbl_s, o.rep_s, o.ds, o.ns, ws);
            acc_side(o.dbl_t, o.rep_t, o.dt, o.nt, wt);
        }
    }
};

// Exact Wick/CAR contractions for kind-0 O_t(y0, L) = W(L) c_{y0, t}.
template<typename Fn>
inline void emit_P0(const Arrow& w, const Arrow* L, int iL, int nL,
                    const Arrow* M, int nM, uint32_t usedM,
                    Arrow* acc, int nacc, bool skip_unc, Iv scale, Fn&& fn) {
    if (iL == nL) {
        if (skip_unc && usedM == 0) return;
        Arrow d[MAXA]; int nd = 0;
        req(1 + nacc + nM <= MAXA, "P0 arrow overflow");
        d[nd++] = w;
        for (int i = 0; i < nacc; ++i) d[nd++] = acc[i];
        for (int j = 0; j < nM; ++j) if (!(usedM & (1u << j))) d[nd++] = M[j];
        fn(d, nd, scale);
        return;
    }
    req(nacc >= 0 && nacc < MAXA && nM >= 0 && nM <= MAXA, "P0 acc overflow");
    Arrow a = L[iL];
    acc[nacc] = {a.t, a.s};
    emit_P0(w, L, iL + 1, nL, M, nM, usedM, acc, nacc + 1, skip_unc, scale, fn);
    for (int j = 0; j < nM; ++j) {
        if (!(usedM & (1u << j)) && M[j].s == a.s) {
            acc[nacc] = {a.t, M[j].t};
            emit_P0(w, L, iL + 1, nL, M, nM, usedM | (1u << j), acc, nacc + 1, skip_unc, scale, fn);
        }
    }
}

template<typename Fn>
inline void emit_PW(const Arrow* L, int iL, int nL,
                    const Arrow* M, int nM, uint32_t usedM,
                    Arrow* acc, int nacc, Iv scale, Fn&& fn) {
    if (iL == nL) {
        Arrow d[MAXA]; int nd = 0;
        req(nacc + nM <= MAXA, "PW arrow overflow");
        for (int i = 0; i < nacc; ++i) d[nd++] = acc[i];
        for (int j = 0; j < nM; ++j) if (!(usedM & (1u << j))) d[nd++] = {M[j].t, M[j].s};
        fn(d, nd, scale);
        return;
    }
    req(nacc >= 0 && nacc < MAXA && nM >= 0 && nM <= MAXA, "PW acc overflow");
    Arrow a = L[iL];
    acc[nacc] = a;
    emit_PW(L, iL + 1, nL, M, nM, usedM, acc, nacc + 1, scale, fn);
    for (int j = 0; j < nM; ++j) {
        if (!(usedM & (1u << j)) && M[j].t == a.t) {
            acc[nacc] = {a.s, M[j].s};
            emit_PW(L, iL + 1, nL, M, nM, usedM | (1u << j), acc, nacc + 1, scale, fn);
        }
    }
}

template<typename Fn>
inline void emit_P1(Pt y0, Pt z0, const Arrow* L, int iL, int nL,
                    const Arrow* M, int nM, uint32_t usedM,
                    Arrow* acc, int nacc, bool skip_unc, Iv scale, Fn&& fn) {
    if (iL == nL) {
        Arrow d[MAXA];
        req(1 + nacc + nM <= MAXA, "P1 arrow overflow");
        if (!(skip_unc && usedM == 0)) {
            int nd = 0; d[nd++] = {z0, y0};
            for (int i = 0; i < nacc; ++i) d[nd++] = acc[i];
            for (int j = 0; j < nM; ++j) if (!(usedM & (1u << j))) d[nd++] = {M[j].t, M[j].s};
            fn(d, nd, -scale);
        }
        for (int j = 0; j < nM; ++j) {
            if (!(usedM & (1u << j)) && M[j].t == y0) {
                int nd = 0; d[nd++] = {z0, M[j].s};
                for (int i = 0; i < nacc; ++i) d[nd++] = acc[i];
                for (int k = 0; k < nM; ++k) if (k != j && !(usedM & (1u << k))) d[nd++] = {M[k].t, M[k].s};
                fn(d, nd, -scale);
            }
        }
        if (y0 == z0) {
            int nd = 0;
            for (int i = 0; i < nacc; ++i) d[nd++] = acc[i];
            for (int j = 0; j < nM; ++j) if (!(usedM & (1u << j))) d[nd++] = {M[j].t, M[j].s};
            fn(d, nd, 2.0 * scale);
        }
        return;
    }
    req(nacc >= 0 && nacc < MAXA && nL <= MAXA && nM >= 0 && nM <= MAXA, "P1 acc overflow");
    Arrow a = L[iL];
    acc[nacc] = a;
    emit_P1(y0, z0, L, iL + 1, nL, M, nM, usedM, acc, nacc + 1, skip_unc, scale, fn);
    for (int j = 0; j < nM; ++j) {
        if (!(usedM & (1u << j)) && M[j].t == a.t) {
            acc[nacc] = {a.s, M[j].s};
            emit_P1(y0, z0, L, iL + 1, nL, M, nM, usedM | (1u << j), acc, nacc + 1, skip_unc, scale, fn);
        }
    }
    if (a.t == z0) {
        Arrow R2[MAXA]; int nr = 0;
        for (int k = iL + 1; k < nL; ++k) R2[nr++] = L[k];
        R2[nr++] = {a.s, y0};
        emit_PW(R2, 0, nr, M, nM, usedM, acc, nacc, -scale, fn);
    }
}

struct Term {
    int64_t c_num;  // exact coefficient = c_num / 2^20
    Iv c_iv;
    Pt y0;
    std::vector<Arrow> L;
};
struct PolyOp {
    std::vector<Term> terms;
    std::vector<Pt> srcs, tgts;
};

// ---- Exact __int128 normal-ordered fermion monomial algebra (for [H, O_b] verification) ----
// Mode = (spin in {0,1}, x, y), packed as uint32_t; monomial = sorted cr + sorted an (no dups).
struct FMode {
    uint8_t s; int8_t x, y;
    bool operator==(const FMode& o) const { return s == o.s && x == o.x && y == o.y; }
    bool operator<(const FMode& o) const {
        if (s != o.s) return s < o.s;
        if (x != o.x) return x < o.x;
        return y < o.y;
    }
};
using FMon = std::pair<std::vector<FMode>, std::vector<FMode>>;
using FPoly = std::map<FMon, __int128>;

inline void fpoly_add_no(FPoly& out, std::vector<FMode> cr, std::vector<FMode> an, __int128 c) {
    if (c == 0) return;
    int sgn = 1;
    auto sort_sgn = [&](std::vector<FMode>& v) -> bool {
        for (std::size_t i = 1; i < v.size(); ++i) {
            std::size_t j = i;
            while (j > 0 && v[j] < v[j - 1]) { std::swap(v[j], v[j - 1]); sgn = -sgn; --j; }
            if (j > 0 && v[j] == v[j - 1]) return false;
        }
        return true;
    };
    if (!sort_sgn(cr) || !sort_sgn(an)) return;
    constexpr __int128 FLIM = static_cast<__int128>(1) << 110;
    req(c > -FLIM && c < FLIM, "fpoly term overflow");
    __int128& dst = out[{std::move(cr), std::move(an)}];
    dst += sgn * c;
    req(dst > -FLIM && dst < FLIM, "fpoly overflow");
    if (dst == 0) { /* cleaned by fpoly_is_zero */ }
}

// Expand T_{(dx,dy)} O_up into exact FPoly, multiplying c_num (already *2^20) by scale.
// O_up(y0, L) = sum_{s_1..s_k} c+_{u1,s1}..c+_{uk,sk} c_{vk,sk}..c_{v1,s1} c_{y0,0}.
inline void polyop_to_fpoly(const PolyOp& op, int dx, int dy, __int128 scale, FPoly& out) {
    req(dx >= -32 && dx <= 32 && dy >= -32 && dy <= 32, "polyop shift out of range");
    req(scale > -(static_cast<__int128>(1) << 50) && scale < (static_cast<__int128>(1) << 50),
        "polyop scale out of range");
    for (const auto& t : op.terms) {
        int k = static_cast<int>(t.L.size());
        req(k <= 6, "polyop_to_fpoly k too large");
        __int128 c = static_cast<__int128>(t.c_num) * scale;
        for (int mask = 0; mask < (1 << k); ++mask) {
            std::vector<FMode> cr, an;
            cr.reserve(k); an.reserve(k + 1);
            for (int i = 0; i < k; ++i) {
                uint8_t s = static_cast<uint8_t>((mask >> i) & 1);
                cr.push_back({s, static_cast<int8_t>(t.L[i].s.x + dx), static_cast<int8_t>(t.L[i].s.y + dy)});
            }
            for (int i = k - 1; i >= 0; --i) {
                uint8_t s = static_cast<uint8_t>((mask >> i) & 1);
                an.push_back({s, static_cast<int8_t>(t.L[i].t.x + dx), static_cast<int8_t>(t.L[i].t.y + dy)});
            }
            an.push_back({0, static_cast<int8_t>(t.y0.x + dx), static_cast<int8_t>(t.y0.y + dy)});
            fpoly_add_no(out, std::move(cr), std::move(an), c);
        }
    }
}

// Compute [U_den * H, P] = -U_den * [T_hop, P] + U_num * [sum_x n_{x,0} n_{x,1}, P]
// directly from CAR on normal-ordered monomials M = C * A:
//   [H_T, c+_{x,s}] = -sum_e c+_{x+e,s},   [H_T, c_{x,s}] = +sum_e c_{x+e,s}.
//   For n_{x,0} n_{x,1} M - M n_{x,0} n_{x,1}:
//     n_m M = M if m in C, else (-1)^{|C|+|A|} c+_m M c_m (if m not in A), else 0 (if m in A and not in C).
//     M n_m = M if m in A, else (-1)^{|C|+|A|} c+_m M c_m (if m not in C), else 0 (if m in C and not in A).
//     Since n_{x,0} and n_{x,1} commute and are even, apply sequentially.
inline void comm_H_fpoly(const FPoly& P, int64_t U_num, int64_t U_den, FPoly& out) {
    static constexpr int NN4[4][2] = {{1,0},{-1,0},{0,1},{0,-1}};
    auto has = [](const std::vector<FMode>& v, FMode m) {
        return std::find(v.begin(), v.end(), m) != v.end();
    };
    auto apply_n = [&](std::vector<FMode>& cr, std::vector<FMode>& an, FMode m, bool left) -> bool {
        bool ic = has(cr, m), ia = has(an, m);
        if (left) {
            if (ic) return true;
            if (ia) return false;
        } else {
            if (ia) return true;
            if (ic) return false;
        }
        // n_m C A = C A n_m = (-1)^{|C|+|A|} c+_m C A c_m when m is absent from C and A.
        // Caller multiplies the coefficient by (-1)^{|C|+|A|} whenever cr grows.
        cr.insert(cr.begin(), m);
        an.push_back(m);
        return true;
    };
    constexpr __int128 CLIM = static_cast<__int128>(1) << 90;
    req(U_den > 0 && U_den < (1LL << 20) && U_num > -(1LL << 20) && U_num < (1LL << 20),
        "comm_H U out of range");
    for (const auto& [mon, coef] : P) {
        if (coef == 0) continue;
        req(coef > -CLIM && coef < CLIM, "comm_H coef overflow");
        const auto& cr = mon.first;
        const auto& an = mon.second;
        // Hopping: H_T = -sum_{x, e, s} c+_{x+e, s} c_{x, s}
        for (std::size_t i = 0; i < cr.size(); ++i) {
            for (int e = 0; e < 4; ++e) {
                auto nc = cr;
                nc[i].x = static_cast<int8_t>(nc[i].x + NN4[e][0]);
                nc[i].y = static_cast<int8_t>(nc[i].y + NN4[e][1]);
                fpoly_add_no(out, std::move(nc), an, -coef * U_den);
            }
        }
        for (std::size_t i = 0; i < an.size(); ++i) {
            for (int e = 0; e < 4; ++e) {
                auto na = an;
                na[i].x = static_cast<int8_t>(na[i].x + NN4[e][0]);
                na[i].y = static_cast<int8_t>(na[i].y + NN4[e][1]);
                fpoly_add_no(out, cr, std::move(na), +coef * U_den);
            }
        }
        // Interaction: only sites appearing in cr or an can have nonzero [n_{x,0} n_{x,1}, M].
        std::vector<Pt> sites;
        for (auto m : cr) sites.push_back({m.x, m.y});
        for (auto m : an) sites.push_back({m.x, m.y});
        std::sort(sites.begin(), sites.end());
        sites.erase(std::unique(sites.begin(), sites.end()), sites.end());
        int par = ((cr.size() + an.size()) & 1) ? -1 : 1;
        for (Pt x : sites) {
            FMode m0{0, x.x, x.y}, m1{1, x.x, x.y};
            for (int side = 0; side < 2; ++side) {
                bool left = (side == 0);
                auto nc = cr; auto na = an;
                int sg = left ? 1 : -1;
                std::size_t sz0 = nc.size();
                if (!apply_n(nc, na, m0, left)) continue;
                if (nc.size() != sz0) sg *= par;
                std::size_t sz1 = nc.size();
                if (!apply_n(nc, na, m1, left)) continue;
                if (nc.size() != sz1) sg *= par;  // parity unchanged (added 2 ops)
                fpoly_add_no(out, std::move(nc), std::move(na), sg * coef * U_num);
            }
        }
    }
}

inline bool fpoly_is_zero(const FPoly& P) {
    for (const auto& kv : P) if (kv.second != 0) return false;
    return true;
}

}  // namespace h19

#endif
