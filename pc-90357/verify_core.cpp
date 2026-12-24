// Certified IEEE-754 binary64 FE_UPWARD core verifier for PC-90357.
//
// Parts:
//   A0: Small-kappa scalar bound |m_sc| < 1 on [0, 3/8] x [0, 16] x [4, 40] x [-5, 5].
//   A1: 1D Grushin parabolic-ray Cauchy exclusion of unit-circle eigenvalues near
//       (L, d) = (0, 0) for scaled slab 0 (k in [0, 1]) and unscaled slabs 1..5
//       (k in [1, 10]).
//   A2: 3D adaptive Birman-Schwinger scan (0c, 0d, 0e, and slabs 1..5) excluding
//       |mu| = 1 outside the A1-certified corners (and 0d-covered corner of 0e).
//   B:  3-site 2nd-order (k, ell)-jet ODE enclosure of f_3 on [10, 26] x [0, 4],
//       plus refined bracket points BP near (ell_*, K(ell_*)) and ell = 2.
//
// Zero assert statements, zero libm transcendental calls, all floating-point
// literals exact IEEE-754 binary64 dyadics, permanent FE_UPWARD on every thread.

#include "iv.hpp"

#include <algorithm>
#include <array>
#include <atomic>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <memory>
#include <sstream>
#include <string>
#include <thread>
#include <utility>
#include <vector>

namespace {

using iv::Civ;
using iv::Iv;
using iv::abs2;
using iv::abs_dn;
using iv::abs_up;
using iv::add_dn;
using iv::add_up;
using iv::cfrom_re;
using iv::civ_cosh;
using iv::civ_sinh;
using iv::conj;
using iv::cpt;
using iv::csym;
using iv::div_dn;
using iv::div_up;
using iv::exp_dn;
using iv::exp_up;
using iv::fma_pt_fin;
using iv::fmt_hex;
using iv::from_rat;
using iv::hull;
using iv::is_fin;
using iv::is_valid;
using iv::iv_cosh;
using iv::iv_sincos;
using iv::iv_sinh;
using iv::iv_sqrt;
using iv::iv_tanh_sech2;
using iv::mag;
using iv::make;
using iv::mid;
using iv::mig;
using iv::mul_add_fin;
using iv::mul_add_s_fin;
using iv::mul_dn;
using iv::mul_up;
using iv::nan_civ;
using iv::nan_iv;
using iv::PI_HI;
using iv::PI_IV;
using iv::PI_LO;
using iv::pt;
using iv::qnan;
using iv::sqr;
using iv::sqrt_dn;
using iv::sqrt_up;
using iv::strict_in;
using iv::strictly_neg;
using iv::strictly_pos;
using iv::sub_dn;
using iv::sub_up;
using iv::sym;

constexpr int N_B = 36;
constexpr int N2_B = 120;
constexpr int NMID = N2_B - N_B;  // 84
constexpr int J_B = 2304;
constexpr int H_DEN = 64;
constexpr int J_R = 768;          // X_2 = 12
constexpr int J_R0 = 512;         // X_0 = 8
constexpr int J_PAD = 3;
constexpr int J_COLS = J_B + J_PAD;
constexpr int M_B = 176;
constexpr double H0 = 0x1p-6;     // 1/64
constexpr double X_Q = 36.0;
constexpr double X_0 = 8.0;
constexpr double X_2 = 12.0;
constexpr double DELTA_D = 0x1p-51;
constexpr double C_TAIL_SC = 20.0;
constexpr std::uint64_t BASIS_MAGIC = 0x5043393033353701ULL;

inline double dmax(double a, double b) noexcept {
    if (!is_fin(a) || !is_fin(b)) return qnan();
    return a > b ? a : b;
}

inline double dmin(double a, double b) noexcept {
    if (!is_fin(a) || !is_fin(b)) return qnan();
    return a < b ? a : b;
}

inline double hypot_up(double a, double b) noexcept {
    if (!is_fin(a) || !is_fin(b)) return qnan();
    return sqrt_up(add_up(mul_up(a, a), mul_up(b, b)));
}

inline double two_pi_lo() noexcept { return mul_dn(2.0, PI_LO); }
inline double two_pi_hi() noexcept { return mul_up(2.0, PI_HI); }

inline Civ chull(Civ a, Civ b) noexcept {
    return Civ{hull(a.re, b.re), hull(a.im, b.im)};
}

inline double iv_rad_from(Iv x, double c) noexcept {
    if (!is_valid(x) || !is_fin(c)) return qnan();
    return dmax(sub_up(x.hi, c), sub_up(c, x.lo));
}

inline double civ_rad_from(Civ z, double cr, double ci) noexcept {
    return hypot_up(iv_rad_from(z.re, cr), iv_rad_from(z.im, ci));
}

inline double split_mid(double lo, double hi) noexcept {
    double m = mid(Iv{lo, hi});
    if (!(lo < m && m < hi)) return qnan();
    return m;
}

// ============================================================================
// 1. Basis table loader
// ============================================================================

struct Basis {
    // D_p[j * N_B + a] = t_d_{a+1}(j * H0), j in [0, J_COLS), a in [0, N_B).
    std::vector<double> D_p;
    // D_m[j * NMID + b] = t_d_{N_B+1+b}(j * H0), j in [0, J_COLS), b in [0, NMID).
    std::vector<double> D_m;
    std::vector<double> rN_hi;       // [J_R]
    std::vector<double> rN2_hi;      // [J_R]
    std::vector<double> sqrt_rN2;    // [J_R]
    std::vector<double> rN_blk16;    // [J_R0 / 16]
    double tau_cont_sum = 0.0;
    double tau_trap_sum[4] = {};     // strides 1, 2, 4, 8
    double c_h[4] = {};              // >= 8 / (exp(pi / h) - 1)
    double sqrt2_up = 0.0;
    double sqrtN_dD = 0.0;
    double sqrtNmid_dD = 0.0;
    double d_pair_err = 0.0;         // >= (2*sqrt(2) + sqrt(N)*dD) * sqrt(N)*dD
    double d_mid_pair_err = 0.0;     // >= sqrt(2)*(sN + sNm) + sN*sNm
    std::uint64_t checksum = 0;
};

int stride_idx(int s) noexcept {
    if (s == 1) return 0;
    if (s == 2) return 1;
    if (s == 4) return 2;
    if (s == 8) return 3;
    return -1;
}

std::uint64_t read_u64_le(const unsigned char* p) noexcept {
    std::uint64_t v = 0;
    for (int i = 0; i < 8; ++i) {
        v |= static_cast<std::uint64_t>(p[i]) << (8 * i);
    }
    return v;
}

std::int64_t read_i64_le(const unsigned char* p) noexcept {
    std::uint64_t u = read_u64_le(p);
    std::int64_t s;
    std::memcpy(&s, &u, 8);
    return s;
}

std::uint64_t fnv1a_64(const unsigned char* data, std::size_t len) noexcept {
    std::uint64_t h = 0xcbf29ce484222325ULL;
    for (std::size_t i = 0; i < len; ++i) {
        h ^= static_cast<std::uint64_t>(data[i]);
        h *= 0x100000001b3ULL;
    }
    return h;
}

bool load_basis(const std::string& path, Basis& B, std::string& err) {
    const std::size_t n_hdr = 8;
    const std::size_t n_D = static_cast<std::size_t>(N2_B) * J_COLS;
    const std::size_t n_r = static_cast<std::size_t>(J_R);
    const std::size_t n_words = n_hdr + n_D + 2 * n_r + 1 + 4 + 1;
    const std::size_t expect_bytes = n_words * 8;

    std::ifstream fh(path, std::ios::binary | std::ios::ate);
    if (!fh) { err = "cannot open basis file"; return false; }
    std::streamsize sz = fh.tellg();
    if (sz < 0 || static_cast<std::size_t>(sz) != expect_bytes) {
        err = "basis file size mismatch";
        return false;
    }
    fh.seekg(0, std::ios::beg);
    std::vector<unsigned char> buf(expect_bytes);
    if (!fh.read(reinterpret_cast<char*>(buf.data()), sz)) {
        err = "failed reading basis file";
        return false;
    }
    const unsigned char* p = buf.data();
    std::uint64_t got_ck = read_u64_le(p + expect_bytes - 8);
    std::uint64_t calc_ck = fnv1a_64(p, expect_bytes - 8);
    if (got_ck != calc_ck) { err = "basis file checksum mismatch"; return false; }
    B.checksum = got_ck;

    if (read_u64_le(p + 0) != BASIS_MAGIC ||
        read_u64_le(p + 8) != static_cast<std::uint64_t>(N_B) ||
        read_u64_le(p + 16) != static_cast<std::uint64_t>(N2_B) ||
        read_u64_le(p + 24) != static_cast<std::uint64_t>(J_B) ||
        read_u64_le(p + 32) != static_cast<std::uint64_t>(H_DEN) ||
        read_u64_le(p + 40) != static_cast<std::uint64_t>(J_R) ||
        read_u64_le(p + 48) != static_cast<std::uint64_t>(J_PAD) ||
        read_u64_le(p + 56) != static_cast<std::uint64_t>(M_B)) {
        err = "basis file header mismatch";
        return false;
    }
    std::size_t off = n_hdr * 8;
    constexpr std::int64_t LIM52 = 1LL << 52;
    constexpr std::int64_t LIM51 = 1LL << 51;
    B.D_p.assign(static_cast<std::size_t>(J_COLS) * N_B, 0.0);
    B.D_m.assign(static_cast<std::size_t>(J_COLS) * NMID, 0.0);
    for (int a = 0; a < N2_B; ++a) {
        for (int j = 0; j < J_COLS; ++j) {
            std::int64_t q = read_i64_le(p + off);
            off += 8;
            if (q < -LIM52 || q > LIM52) { err = "basis D entry out of range"; return false; }
            double v = static_cast<double>(q) * 0x1p-51;  // exact
            if (a < N_B) B.D_p[static_cast<std::size_t>(j) * N_B + a] = v;
            else B.D_m[static_cast<std::size_t>(j) * NMID + (a - N_B)] = v;
        }
    }
    B.rN_hi.resize(J_R);
    B.rN2_hi.resize(J_R);
    B.sqrt_rN2.resize(J_R);
    for (int j = 0; j < J_R; ++j) {
        std::int64_t q = read_i64_le(p + off);
        off += 8;
        if (q < 0 || q > LIM51) { err = "basis rN entry out of range"; return false; }
        B.rN_hi[j] = static_cast<double>(q) * 0x1p-50;
    }
    for (int j = 0; j < J_R; ++j) {
        std::int64_t q = read_i64_le(p + off);
        off += 8;
        if (q < 0 || q > LIM51) { err = "basis rN2 entry out of range"; return false; }
        B.rN2_hi[j] = static_cast<double>(q) * 0x1p-50;
        B.sqrt_rN2[j] = sqrt_up(B.rN2_hi[j]);
    }
    B.rN_blk16.assign(J_R0 / 16, 0.0);
    for (int b = 0; b < J_R0 / 16; ++b) {
        double mx = 0.0;
        for (int t = 0; t < 16; ++t) mx = dmax(mx, B.rN_hi[b * 16 + t]);
        B.rN_blk16[b] = mx;
    }
    std::uint64_t qc = read_u64_le(p + off);
    off += 8;
    if (qc > static_cast<std::uint64_t>(LIM52)) { err = "basis tau_cont out of range"; return false; }
    B.tau_cont_sum = static_cast<double>(qc) * 0x1p-80;
    for (int s = 0; s < 4; ++s) {
        std::uint64_t qt = read_u64_le(p + off);
        off += 8;
        if (qt > static_cast<std::uint64_t>(LIM52)) { err = "basis tau_trap out of range"; return false; }
        B.tau_trap_sum[s] = static_cast<double>(qt) * 0x1p-80;
        double h = static_cast<double>(1 << s) * H0;
        double arg = div_dn(PI_LO, h);
        double den = sub_dn(exp_dn(arg), 1.0);
        if (!(den > 0.0)) { err = "basis c_h failed"; return false; }
        B.c_h[s] = div_up(8.0, den);
    }
    B.sqrt2_up = sqrt_up(2.0);
    B.sqrtN_dD = mul_up(sqrt_up(static_cast<double>(N_B)), DELTA_D);
    B.sqrtNmid_dD = mul_up(sqrt_up(static_cast<double>(NMID)), DELTA_D);
    B.d_pair_err = mul_up(add_up(mul_up(2.0, B.sqrt2_up), B.sqrtN_dD), B.sqrtN_dD);
    B.d_mid_pair_err = add_up(mul_up(B.sqrt2_up, add_up(B.sqrtN_dD, B.sqrtNmid_dD)),
                              mul_up(B.sqrtN_dD, B.sqrtNmid_dD));
    return true;
}

// ============================================================================
// 2. 1D 2nd-order Taylor jets in k (for linearized perturbation) and symbols m_sc, m_un
// ============================================================================

struct RJ2 { Iv c0, c1, c2; };   // f, f', f''/2
struct CJ2 { Civ c0, c1, c2; };

inline RJ2 rj_const(Iv a) noexcept { return {a, pt(0.0), pt(0.0)}; }
inline RJ2 rj_var(Iv k) noexcept { return {k, pt(1.0), pt(0.0)}; }
inline RJ2 operator+(RJ2 a, RJ2 b) noexcept { return {a.c0 + b.c0, a.c1 + b.c1, a.c2 + b.c2}; }
inline RJ2 operator-(RJ2 a, RJ2 b) noexcept { return {a.c0 - b.c0, a.c1 - b.c1, a.c2 - b.c2}; }
inline RJ2 operator+(double a, RJ2 b) noexcept { return {a + b.c0, b.c1, b.c2}; }
inline RJ2 operator*(RJ2 a, double b) noexcept { return {a.c0 * b, a.c1 * b, a.c2 * b}; }
inline RJ2 operator/(RJ2 a, double b) noexcept { return {a.c0 / b, a.c1 / b, a.c2 / b}; }
inline RJ2 operator*(RJ2 a, RJ2 b) noexcept {
    return {a.c0 * b.c0,
            a.c0 * b.c1 + a.c1 * b.c0,
            a.c0 * b.c2 + a.c1 * b.c1 + a.c2 * b.c0};
}
inline RJ2 rj_inv(RJ2 b) noexcept {
    Iv r0 = 1.0 / b.c0;
    Iv r1 = -(r0 * b.c1) / b.c0;
    Iv r2 = -(r1 * b.c1 + r0 * b.c2) / b.c0;
    return {r0, r1, r2};
}

inline CJ2 cj_const(Civ a) noexcept { return {a, cpt(0.0), cpt(0.0)}; }
inline CJ2 cj_from_r(RJ2 a) noexcept { return {cfrom_re(a.c0), cfrom_re(a.c1), cfrom_re(a.c2)}; }
inline CJ2 operator+(CJ2 a, CJ2 b) noexcept { return {a.c0 + b.c0, a.c1 + b.c1, a.c2 + b.c2}; }
inline CJ2 operator-(CJ2 a, CJ2 b) noexcept { return {a.c0 - b.c0, a.c1 - b.c1, a.c2 - b.c2}; }
inline CJ2 operator+(double a, CJ2 b) noexcept { return {b.c0 + a, b.c1, b.c2}; }
inline CJ2 operator-(CJ2 a, double b) noexcept { return {a.c0 - b, a.c1, a.c2}; }
inline CJ2 operator*(CJ2 a, double b) noexcept { return {a.c0 * b, a.c1 * b, a.c2 * b}; }
inline CJ2 operator/(CJ2 a, double b) noexcept {
    Iv inv = 1.0 / pt(b);
    return {a.c0 * inv, a.c1 * inv, a.c2 * inv};
}
inline CJ2 operator*(CJ2 a, Civ b) noexcept { return {a.c0 * b, a.c1 * b, a.c2 * b}; }
inline CJ2 operator*(RJ2 a, Civ b) noexcept { return {a.c0 * b, a.c1 * b, a.c2 * b}; }
inline CJ2 operator*(CJ2 a, CJ2 b) noexcept {
    return {a.c0 * b.c0,
            a.c0 * b.c1 + a.c1 * b.c0,
            a.c0 * b.c2 + a.c1 * b.c1 + a.c2 * b.c0};
}
inline CJ2 operator/(CJ2 a, CJ2 b) noexcept {
    Civ r0 = a.c0 / b.c0;
    Civ r1 = (a.c1 - r0 * b.c1) / b.c0;
    Civ r2 = (a.c2 - r1 * b.c1 - r0 * b.c2) / b.c0;
    return {r0, r1, r2};
}
inline bool is_valid(CJ2 a) noexcept {
    return is_valid(a.c0) && is_valid(a.c1) && is_valid(a.c2);
}

// sinhc(k) = sinh(k)/k, |k| <= 1, degree 20 (j=0..10), |R|,|R'|,|R''| < 2^-64.
inline Iv sinhc_iv(Iv k) noexcept {
    if (!is_valid(k) || mag(k) > 1.0) return nan_iv();
    Iv u = sqr(k);
    Iv s = pt(1.0);
    for (int j = 10; j >= 1; --j) {
        s = 1.0 + (u * s) / static_cast<double>(2 * j * (2 * j + 1));
    }
    return s + sym(0x1p-64);
}

inline RJ2 sinhc_j2(Iv k) noexcept {
    if (!is_valid(k) || mag(k) > 1.0) return {nan_iv(), nan_iv(), nan_iv()};
    RJ2 kj = rj_var(k);
    RJ2 u = kj * kj;
    RJ2 s = rj_const(pt(1.0));
    for (int j = 10; j >= 1; --j) {
        s = 1.0 + (u * s) / static_cast<double>(2 * j * (2 * j + 1));
    }
    Iv e = sym(0x1p-64);
    return {s.c0 + e, s.c1 + e, s.c2 + e};
}

// sigma2(k) = (sinh(k)^2 - k^2)/k^4, |k| <= 1, j=2..14, |R|,|R'|,|R''| < 2^-64.
inline Iv sigma2_iv(Iv k) noexcept {
    if (!is_valid(k) || mag(k) > 1.0) return nan_iv();
    Iv u = 4.0 * sqr(k);
    Iv s = pt(1.0);
    for (int j = 14; j >= 3; --j) {
        s = 1.0 + (u * s) / static_cast<double>((2 * j - 1) * (2 * j));
    }
    return s / 3.0 + sym(0x1p-64);
}

inline RJ2 sigma2_j2(Iv k) noexcept {
    if (!is_valid(k) || mag(k) > 1.0) return {nan_iv(), nan_iv(), nan_iv()};
    RJ2 kj = rj_var(k);
    RJ2 u = (kj * kj) * 4.0;
    RJ2 s = rj_const(pt(1.0));
    for (int j = 14; j >= 3; --j) {
        s = 1.0 + (u * s) / static_cast<double>((2 * j - 1) * (2 * j));
    }
    s = s / 3.0;
    Iv e = sym(0x1p-64);
    return {s.c0 + e, s.c1 + e, s.c2 + e};
}

// chi4(z) = (2 cosh(z) - 2 - z^2)/z^4, |z| <= 4, j=2..20, |R|,|R'|,|R''| < 2^-70.
inline Civ chi4_civ(Civ z) noexcept {
    double az = abs_up(z);
    if (!(az <= 4.0)) return nan_civ();
    Civ u = sqr(z);
    Civ s = cpt(1.0);
    for (int j = 20; j >= 3; --j) {
        Iv inv = 1.0 / pt(static_cast<double>((2 * j - 1) * (2 * j)));
        s = (u * s) * inv + 1.0;
    }
    return s * (1.0 / pt(12.0)) + csym(0x1p-70);
}

inline CJ2 chi4_j2(Iv k, Civ p) noexcept {
    Civ z0 = k * p;
    if (!(abs_up(z0) <= 4.0)) return {nan_civ(), nan_civ(), nan_civ()};
    CJ2 z{z0, p, cpt(0.0)};
    CJ2 u = z * z;
    CJ2 s = cj_const(cpt(1.0));
    for (int j = 20; j >= 3; --j) {
        s = 1.0 + (u * s) / static_cast<double>((2 * j - 1) * (2 * j));
    }
    s = s / 12.0;
    double ap = abs_up(p);
    double e0 = 0x1p-70;
    double e1 = mul_up(e0, ap);
    double e2 = mul_up(e1, ap);
    return {s.c0 + csym(e0), s.c1 + csym(e1), s.c2 + csym(e2)};
}

struct ParamBox {
    bool scaled = false;
    Iv k;
    Civ L;   // scaled: Lambda; unscaled: lam_tau
    Civ d;   // scaled: delta;  unscaled: ell
    // Cached k-dependent intervals
    Iv k2, sc, sc2, sig2;
    Iv sh, b_inv;  // unscaled: sinh(k), 1/sinh(k)^2
    bool ok = false;

    static ParamBox make_box(bool scaled_, Iv k_, Civ L_, Civ d_) noexcept {
        ParamBox P;
        P.scaled = scaled_;
        P.k = k_;
        P.L = L_;
        P.d = d_;
        if (!is_valid(k_) || !is_valid(L_) || !is_valid(d_)) return P;
        if (scaled_) {
            if (k_.lo < 0.0 || k_.hi > 1.0) return P;
            P.k2 = sqr(k_);
            P.sc = sinhc_iv(k_);
            P.sc2 = sqr(P.sc);
            P.sig2 = sigma2_iv(k_);
            if (k_.lo > 0.0) {
                P.sh = iv_sinh(k_);
                P.b_inv = 1.0 / sqr(P.sh);
            } else {
                P.sh = nan_iv();
                P.b_inv = nan_iv();
            }
            P.ok = is_valid(P.sc2) && is_valid(P.sig2);
        } else {
            if (!(k_.lo > 0.0 && k_.hi <= 16.0)) return P;
            P.sh = iv_sinh(k_);
            P.b_inv = 1.0 / sqr(P.sh);
            if (k_.hi <= 1.0) {
                P.k2 = sqr(k_);
                P.sig2 = sigma2_iv(k_);
                P.ok = is_valid(P.b_inv) && is_valid(P.k2) && is_valid(P.sig2);
            } else {
                P.ok = is_valid(P.b_inv);
            }
        }
        return P;
    }
};

// High-frequency tail C_tail >= sup_{|xi| >= X_Q} xi^2 |m(xi)|, also certifying
// D != 0 on |xi| >= X_Q for all alpha in al_iv.
double tail_const_up(const ParamBox& P, Iv al_iv) noexcept {
    if (!P.ok || !is_valid(al_iv)) return qnan();
    if (P.scaled) {
        if (!(al_iv.lo >= 0.75 && al_iv.hi <= 1.25)) return qnan();
        double aL = abs_up(P.L), ad = abs_up(P.d);
        double k2h = mul_up(P.k.hi, P.k.hi);
        double k4h = mul_up(k2h, k2h);
        if (!(aL <= 4.0 && ad <= 16.0 &&
              mul_up(k2h, aL) <= 1.0 && mul_up(k4h, ad) <= 1.0)) {
            return qnan();
        }
        return C_TAIL_SC;
    }
    if (!(al_iv.lo > 0.0 && al_iv.hi < 2.0)) return qnan();
    Iv ch = iv_cosh(pt(mul_up(al_iv.hi, P.k.hi)));
    if (!is_valid(ch)) return qnan();
    double Bmax = add_up(add_up(mul_up(2.0, ch.hi), 2.0), abs_up(P.d));
    double ymin = sub_dn(X_Q, mag(P.L.im));
    if (!(ymin > 0.0)) return qnan();
    double q = div_dn(ymin, X_Q);
    double q2 = mul_dn(q, q);
    double sub = div_up(mul_up(P.b_inv.hi, Bmax), mul_dn(X_Q, X_Q));
    double den = sub_dn(q2, sub);
    if (!(den > 0.0)) return qnan();
    return div_up(Bmax, den);
}

// Evaluate (N, D) in consistent representation (scaled-series if use_series,
// else unscaled). Returns false if cannot evaluate cleanly.
inline void eval_nd_un(const ParamBox& P, Iv al, Iv xi, Civ& N, Civ& D) noexcept {
    Civ p{-al, xi};
    Civ B = 2.0 * civ_cosh(P.k * p) - 2.0;
    N = B - P.d;
    D = sqr(P.L - p) - P.b_inv * N;
}

// Exact s^2-multiplied unscaled (N, D) cancelling k^2 p^2, for k in (0, 1], |k*p| <= 4.
inline void eval_nd_un_series(const ParamBox& P, Iv al, Iv xi, Civ& N, Civ& D) noexcept {
    Civ p{-al, xi};
    Civ p2 = sqr(p);
    Civ p4ch = sqr(p2) * chi4_civ(P.k * p);
    Iv s2 = sqr(P.sh);
    Iv k4 = sqr(P.k2);
    N = s2 * (P.k2 * p2 + k4 * p4ch - P.d);
    D = k4 * (P.sig2 * p2 - p4ch) - (2.0 * s2) * (P.L * p) + s2 * sqr(P.L) + P.d;
}

inline void eval_nd_sc_series(const ParamBox& P, Iv al, Iv xi, Civ& N, Civ& D) noexcept {
    Civ p{-al, xi};
    Civ p2 = sqr(p);
    Civ p4 = sqr(p2);
    Civ ch = chi4_civ(P.k * p);
    Civ p4ch = p4 * ch;
    N = P.sc2 * (p2 + P.k2 * p4ch - P.k2 * P.d);
    D = P.sig2 * p2 - p4ch - (2.0 * P.sc) * (P.L * p) + P.k2 * sqr(P.L) + P.d;
}

inline void eval_nd_sc_direct(const ParamBox& P, Iv al, Iv xi, Civ& N, Civ& D) noexcept {
    Civ p{-al, xi};
    Civ B = 2.0 * civ_cosh(P.k * p) - 2.0;
    Iv k3 = P.k2 * P.k;
    Iv k4 = sqr(P.k2);
    Civ ell = k4 * P.d;
    Civ Bm = B - ell;
    N = sqr(P.sh) * Bm;
    D = sqr(k3 * P.L - P.sh * p) - Bm;
}

// Evaluate |m| upper bound (and certify D != 0) on (P, al, xi).
double eval_m_abs_up(const ParamBox& P, Iv al, Iv xi) noexcept {
    if (!P.ok) return qnan();
    Civ N, D;
    if (!P.scaled) {
        if (P.k.hi <= 1.0 && P.k.lo < P.k.hi && abs_up(P.k * Civ{-al, xi}) <= 4.0) {
            eval_nd_un_series(P, al, xi, N, D);
        } else {
            eval_nd_un(P, al, xi, N, D);
        }
    } else {
        Civ z = P.k * Civ{-al, xi};
        if (abs_up(z) <= 4.0) {
            eval_nd_sc_series(P, al, xi, N, D);
        } else if (P.k.lo > 0.0 && abs_dn(z) >= 1.0) {
            eval_nd_sc_direct(P, al, xi, N, D);
        } else {
            return qnan();
        }
    }
    double dn = abs_dn(D);
    if (!(dn > 0.0)) return qnan();
    return div_up(abs_up(N), dn);
}

// Evaluate m as Civ at (P, al, xi) (point or narrow interval).
Civ eval_m_civ(const ParamBox& P, Iv al, Iv xi) noexcept {
    if (!P.ok) return nan_civ();
    Civ N, D;
    if (!P.scaled) {
        if (P.k.hi <= 1.0 && P.k.lo < P.k.hi && abs_up(P.k * Civ{-al, xi}) <= 4.0) {
            eval_nd_un_series(P, al, xi, N, D);
        } else {
            eval_nd_un(P, al, xi, N, D);
        }
    } else {
        Civ z = P.k * Civ{-al, xi};
        if (abs_up(z) <= 4.0) {
            eval_nd_sc_series(P, al, xi, N, D);
        } else if (P.k.lo > 0.0 && abs_dn(z) >= 1.0) {
            eval_nd_sc_direct(P, al, xi, N, D);
        } else {
            return nan_civ();
        }
    }
    return N / D;
}

// Evaluate |m(P, xi) - m0| (and optionally Civ enclosure of m(P, xi) - m0)
// at a single point xi, given P0 (point in k, L, d) and m0 = (m0r, m0i).
bool eval_dm_pt(const ParamBox& P, const ParamBox& P0, double al, double xi,
                double m0r, double m0i, double& dm_up, Civ* dm_civ) noexcept {
    Civ p{pt(-al), pt(xi)};
    Civ m0 = cpt(m0r, m0i);
    if (!P.scaled) {
        Civ dL = P.L - P0.L;
        Civ dd = P.d - P0.d;
        Civ B0 = 2.0 * civ_cosh(P0.k * p) - 2.0;
        Civ dB = cpt(0.0);
        if (P.k.lo != P0.k.lo || P.k.hi != P0.k.hi) {
            Iv dk = P.k - P0.k;
            Iv sk = P.k + P0.k;
            dB = 4.0 * (civ_sinh((0.5 * dk) * p) * civ_sinh((0.5 * sk) * p));
        }
        Civ N0 = B0 - P0.d;
        Civ dN = dB - dd;
        Civ N = N0 + dN;
        Civ D0 = sqr(P0.L - p) - P0.b_inv * N0;
        Iv db = P.b_inv - P0.b_inv;
        Civ dD = dL * (P.L + P0.L - 2.0 * p) - (db * N + P0.b_inv * dN);
        Civ D = D0 + dD;
        // m(P) - m0 = ((N0 - m0*D0) + (dN - m0*dD)) / D
        Civ num = (N0 - m0 * D0) + (dN - m0 * dD);
        double dn = abs_dn(D);
        if (!(dn > 0.0)) return false;
        dm_up = div_up(abs_up(num), dn);
        if (!is_fin(dm_up)) return false;
        if (dm_civ) {
            *dm_civ = num / D;
            if (!is_valid(*dm_civ)) return false;
        }
        return true;
    }
    // Scaled case: switch to unscaled (lam_tau, ell) only when |k*p| > 4 (and |k*p| >= 1),
    // preserving exact p^2 - b*B cancellation in the scaled series for |k*p| <= 4.
    Civ z = P.k * p;
    Civ z0 = P0.k * p;
    if (P.k.lo > 0.0 && P0.k.lo > 0.0 && abs_up(z) > 4.0 && abs_dn(z) >= 1.0) {
        Iv k3s = P.k2 / P.sc, k3s0 = P0.k2 / P0.sc;
        Iv k4 = sqr(P.k2), k40 = sqr(P0.k2);
        Civ Lu = k3s * P.L, Lu0 = k3s0 * P0.L;
        Civ du0 = k40 * P0.d;
        Civ dL = (k3s - k3s0) * P.L + k3s0 * (P.L - P0.L);
        Civ dd = (k4 - k40) * P.d + k40 * (P.d - P0.d);
        Civ B0 = 2.0 * civ_cosh(P0.k * p) - 2.0;
        Civ dB = cpt(0.0);
        if (P.k.lo != P0.k.lo || P.k.hi != P0.k.hi) {
            dB = 4.0 * (civ_sinh((0.5 * (P.k - P0.k)) * p) *
                        civ_sinh((0.5 * (P.k + P0.k)) * p));
        }
        Civ N0 = B0 - du0;
        Civ dN = dB - dd;
        Civ N = N0 + dN;
        Civ D0 = sqr(Lu0 - p) - P0.b_inv * N0;
        Iv db = P.b_inv - P0.b_inv;
        Civ dD = dL * (Lu + Lu0 - 2.0 * p) - (db * N + P0.b_inv * dN);
        Civ D = D0 + dD;
        Civ num = (N0 - m0 * D0) + (dN - m0 * dD);
        double dn = abs_dn(D);
        if (!(dn > 0.0)) return false;
        dm_up = div_up(abs_up(num), dn);
        if (!is_fin(dm_up)) return false;
        if (dm_civ) {
            *dm_civ = num / D;
            if (!is_valid(*dm_civ)) return false;
        }
        return true;
    }
    if (abs_up(z) <= 4.0 && abs_up(z0) <= 4.0) {
        Civ p2 = sqr(p);
        Civ p4 = sqr(p2);
        Civ ch0 = chi4_civ(P0.k * p);
        Civ dch = cpt(0.0);
        if (P.k.lo != P0.k.lo || P.k.hi != P0.k.hi) {
            dch = chi4_civ(z) - ch0;
        }
        Civ p4ch0 = p4 * ch0;
        Civ dp4ch = p4 * dch;
        Civ dL = P.L - P0.L;
        Civ dd = P.d - P0.d;
        Iv dk2 = P.k2 - P0.k2;
        Iv dsc = P.sc - P0.sc;
        Iv dsc2 = P.sc2 - P0.sc2;
        Iv dsig2 = P.sig2 - P0.sig2;
        Civ inner0 = p2 + P0.k2 * p4ch0 - P0.k2 * P0.d;
        Civ dinner = dk2 * (p4ch0 + dp4ch - P.d) + P0.k2 * (dp4ch - dd);
        Civ N0 = P0.sc2 * inner0;
        Civ dN = dsc2 * (inner0 + dinner) + P0.sc2 * dinner;
        Civ D0 = P0.sig2 * p2 - p4ch0 - (2.0 * P0.sc) * (P0.L * p) + P0.k2 * sqr(P0.L) + P0.d;
        Civ dD = dsig2 * p2 - dp4ch
                 - (2.0 * dsc) * (P.L * p) - (2.0 * P0.sc) * (dL * p)
                 + dk2 * sqr(P.L) + P0.k2 * (dL * (P.L + P0.L)) + dd;
        Civ D = D0 + dD;
        Civ num = (N0 - m0 * D0) + (dN - m0 * dD);
        double dn = abs_dn(D);
        if (!(dn > 0.0)) return false;
        dm_up = div_up(abs_up(num), dn);
        if (!is_fin(dm_up)) return false;
        if (dm_civ) {
            *dm_civ = num / D;
            if (!is_valid(*dm_civ)) return false;
        }
        return true;
    }
    if (P.k.lo > 0.0 && P0.k.lo > 0.0 && abs_dn(z) >= 1.0) {
        Civ B0 = 2.0 * civ_cosh(P0.k * p) - 2.0;
        Civ dB = cpt(0.0);
        if (P.k.lo != P0.k.lo || P.k.hi != P0.k.hi) {
            dB = 4.0 * (civ_sinh((0.5 * (P.k - P0.k)) * p) *
                        civ_sinh((0.5 * (P.k + P0.k)) * p));
        }
        Iv k3 = P.k2 * P.k, k30 = P0.k2 * P0.k;
        Iv k4 = sqr(P.k2), k40 = sqr(P0.k2);
        Civ ell0 = k40 * P0.d;
        Civ dell = (k4 - k40) * P.d + k40 * (P.d - P0.d);
        Civ Bm0 = B0 - ell0;
        Civ dBm = dB - dell;
        Iv s2 = sqr(P.sh), s20 = sqr(P0.sh);
        Civ N0 = s20 * Bm0;
        Civ dN = (s2 - s20) * (Bm0 + dBm) + s20 * dBm;
        Civ w0 = k30 * P0.L - P0.sh * p;
        Civ dw = (k3 - k30) * P.L + k30 * (P.L - P0.L) - (P.sh - P0.sh) * p;
        Civ D0 = sqr(w0) - Bm0;
        Civ dD = dw * (2.0 * w0 + dw) - dBm;
        Civ D = D0 + dD;
        Civ num = (N0 - m0 * D0) + (dN - m0 * dD);
        double dn = abs_dn(D);
        if (!(dn > 0.0)) return false;
        dm_up = div_up(abs_up(num), dn);
        if (!is_fin(dm_up)) return false;
        if (dm_civ) {
            *dm_civ = num / D;
            if (!is_valid(*dm_civ)) return false;
        }
        return true;
    }
    // Fallback: split k once or twice if k straddles |k*p| in [1, 4].
    if (P.k.lo < P.k.hi) {
        double km = split_mid(P.k.lo, P.k.hi);
        if (!is_fin(km)) return false;
        ParamBox P1 = ParamBox::make_box(true, Iv{P.k.lo, km}, P.L, P.d);
        ParamBox P2 = ParamBox::make_box(true, Iv{km, P.k.hi}, P.L, P.d);
        // Only recurse if width shrinks noticeably and not stuck.
        if (sub_up(P.k.hi, P.k.lo) < 0x1p-12) return false;
        auto eval_sub = [&](const ParamBox& Ps, double& u, Civ& c) {
            Civ mv = eval_m_civ(Ps, pt(al), pt(xi));
            if (!is_valid(mv)) return false;
            c = mv - m0;
            u = abs_up(c);
            return is_fin(u);
        };
        double u1, u2;
        Civ c1, c2;
        if (!eval_sub(P1, u1, c1) || !eval_sub(P2, u2, c2)) return false;
        dm_up = dmax(u1, u2);
        if (dm_civ) *dm_civ = chull(c1, c2);
        return is_fin(dm_up);
    }
    return false;
}

// Fast upper bound on sup_{xi in xi_iv} |m(P, xi) - m(P0, xi)| for unscaled
// high frequencies (|xi| >= 4), avoiding oscillation of cosh(k*p).
double eval_dm_un_hi(const ParamBox& P, const ParamBox& P0, double al, Iv xi_iv) noexcept {
    double dk = dmax(sub_up(P.k.hi, P0.k.lo), sub_up(P0.k.hi, P.k.lo));
    double xi_lo = mig(xi_iv), xi_hi = mag(xi_iv);
    double ap = hypot_up(al, xi_hi);
    double k_hi = dmax(P.k.hi, P0.k.hi);
    Iv ch = iv_cosh(pt(mul_up(al, k_hi)));
    if (!is_valid(ch)) return qnan();
    double Bmax = add_up(mul_up(2.0, ch.hi), 2.0);
    // |d/dk (2 cosh(k p))| = |2 p sinh(k p)| <= 2 |p| cosh(al * k_hi)
    double dB = dmin(mul_up(mul_up(2.0, dk), mul_up(ap, ch.hi)), mul_up(4.0, ch.hi));
    double dd = abs_up(P.d - P0.d);
    double dN = add_up(dB, dd);
    double Nmax = add_up(Bmax, abs_up(P.d));
    double N0max = add_up(Bmax, abs_up(P0.d));
    double dL = abs_up(P.L - P0.L);
    double db = mag(P.b_inv - P0.b_inv);
    double y0 = sub_dn(xi_lo, mag(P0.L.im));
    double y1 = sub_dn(xi_lo, mag(P.L.im));
    if (!(y0 > 0.0 && y1 > 0.0)) return qnan();
    double D0_dn = sub_dn(mul_dn(y0, y0), mul_up(P0.b_inv.hi, N0max));
    double D1_dn = sub_dn(mul_dn(y1, y1), mul_up(P.b_inv.hi, Nmax));
    if (!(D0_dn > 0.0 && D1_dn > 0.0)) return qnan();
    double m0_up = div_up(N0max, D0_dn);
    double sum_Lp = add_up(add_up(abs_up(P.L), abs_up(P0.L)), mul_up(2.0, ap));
    double dD = add_up(mul_up(dL, sum_Lp),
                       add_up(mul_up(db, Nmax), mul_up(P0.b_inv.hi, dN)));
    return div_up(add_up(dN, mul_up(m0_up, dD)), D1_dn);
}

// (k cosh(k) - sinh(k)) / k^3 = sum_{j=1}^{10} 2j k^{2j-2} / (2j+1)!, |k| <= 1, |R| < 2^-64.
inline Iv kch_m_sh_k3_iv(Iv k) noexcept {
    if (!is_valid(k) || mag(k) > 1.0) return nan_iv();
    Iv u = sqr(k);
    Iv s = pt(20.0);
    for (int j = 9; j >= 1; --j) {
        double den = static_cast<double>((2 * j + 2) * (2 * j + 3));
        s = pt(static_cast<double>(2 * j)) + (u * s) / den;
    }
    return s / 6.0 + sym(0x1p-64);
}

// ============================================================================
// 3. Adaptive xi-scanners, fast norm filter, and BoxEnv
// ============================================================================

// Adaptive sup |m| on [a, b] (and certifies D != 0 on al_iv).
bool scan_sup_m(const ParamBox& P, Iv al, double a, double b, double& sup_out,
                int depth, int max_depth, double soft_cap) noexcept {
    double u = eval_m_abs_up(P, al, Iv{a, b});
    if (is_fin(u) && (u <= soft_cap || depth >= max_depth)) {
        sup_out = dmax(sup_out, u);
        return is_fin(sup_out);
    }
    if (depth >= max_depth) {
        if (is_fin(u)) { sup_out = dmax(sup_out, u); return is_fin(sup_out); }
        return false;
    }
    double m = split_mid(a, b);
    if (!is_fin(m)) return false;
    // Also split al if al is wide and xi is already narrow.
    if (sub_up(al.hi, al.lo) > sub_up(b, a) && sub_up(al.hi, al.lo) > 0x1p-6) {
        double am = split_mid(al.lo, al.hi);
        if (!is_fin(am)) return false;
        return scan_sup_m(P, Iv{al.lo, am}, a, b, sup_out, depth + 1, max_depth, soft_cap) &&
               scan_sup_m(P, Iv{am, al.hi}, a, b, sup_out, depth + 1, max_depth, soft_cap);
    }
    return scan_sup_m(P, al, a, m, sup_out, depth + 1, max_depth, soft_cap) &&
           scan_sup_m(P, al, m, b, sup_out, depth + 1, max_depth, soft_cap);
}

// Fast sup |m| on [a, b] for unscaled high-freq using |B| <= 2 cosh(al*k) + 2.
double eval_m_un_rough(const ParamBox& P, Iv al, double a, double b) noexcept {
    if (P.scaled) return qnan();
    double xlo = mig(Iv{a, b});
    double y = sub_dn(xlo, mag(P.L.im));
    if (!(y > 0.0)) return qnan();
    Iv ch = iv_cosh(pt(mul_up(al.hi, P.k.hi)));
    if (!is_valid(ch)) return qnan();
    double Bmax = add_up(add_up(mul_up(2.0, ch.hi), 2.0), abs_up(P.d));
    double den = sub_dn(mul_dn(y, y), mul_up(P.b_inv.hi, Bmax));
    if (!(den > 0.0)) return qnan();
    return div_up(Bmax, den);
}

bool scan_sup_m_full(const ParamBox& P, Iv al, double& sup_out,
                     double soft_cap, int max_depth = 12) noexcept {
    double ct = tail_const_up(P, al);
    if (!is_fin(ct)) return false;
    sup_out = div_up(ct, mul_dn(X_Q, X_Q));
    static constexpr double CUTS[9] = {-36.0, -8.0, -2.0, -0.5, 0.0, 0.5, 2.0, 8.0, 36.0};
    for (int i = 0; i < 8; ++i) {
        double a = CUTS[i], b = CUTS[i + 1];
        if (!P.scaled && (b <= -8.0 || a >= 8.0)) {
            double r = eval_m_un_rough(P, al, a, b);
            if (is_fin(r) && r <= soft_cap) { sup_out = dmax(sup_out, r); continue; }
        }
        if (!scan_sup_m(P, al, a, b, sup_out, 0, max_depth, soft_cap)) return false;
    }
    return is_fin(sup_out);
}

// Accumulate int_{a}^{b} |m|^2 * rN(xi) dxi on [a, b] subset [-X_0, X_0].
bool scan_elo(const Basis& B, const ParamBox& P, double al, int j0, int j1,
              int sgn, double& acc, int depth, double tol_piece) noexcept {
    double a = (sgn > 0) ? j0 * H0 : -(j1 * H0);
    double b = (sgn > 0) ? j1 * H0 : -(j0 * H0);
    double rmax = 0.0;
    if (j1 - j0 >= 16 && (j0 % 16 == 0) && (j1 % 16 == 0)) {
        for (int k = j0 / 16; k < j1 / 16; ++k) rmax = dmax(rmax, B.rN_blk16[k]);
    } else {
        for (int k = j0; k < j1; ++k) rmax = dmax(rmax, B.rN_hi[k]);
    }
    double u = eval_m_abs_up(P, pt(al), Iv{a, b});
    if (is_fin(u)) {
        double piece = mul_up(mul_up(sub_up(b, a), mul_up(u, u)), rmax);
        if (piece <= tol_piece || (j1 - j0 == 1 && depth >= 10)) {
            acc = add_up(acc, piece);
            return is_fin(acc);
        }
    }
    if (j1 - j0 > 1) {
        int jm = (j0 + j1) / 2;
        return scan_elo(B, P, al, j0, jm, sgn, acc, depth + 1, tol_piece) &&
               scan_elo(B, P, al, jm, j1, sgn, acc, depth + 1, tol_piece);
    }
    // Single h0 cell: subdivide xi via scan_sup_m.
    double su = 0.0;
    if (!scan_sup_m(P, pt(al), a, b, su, 0, 6, 4096.0)) return false;
    acc = add_up(acc, mul_up(mul_up(H0, mul_up(su, su)), rmax));
    return is_fin(acc);
}

// Accumulate sup |m|, sup |xi m|, sup xi^2 |m| on [a, b] subset [X_0, X_Q] or [-X_Q, -X_0].
bool scan_ehi(const ParamBox& P, double al, double a, double b,
              double& s0, double& s1, double& s2, int depth) noexcept {
    double xhi = mag(Iv{a, b});
    double u = eval_m_abs_up(P, pt(al), Iv{a, b});
    if (!P.scaled) {
        double r = eval_m_un_rough(P, pt(al), a, b);
        if (is_fin(r) && (!is_fin(u) || r < u)) u = r;
    }
    if (is_fin(u)) {
        double u2 = mul_up(mul_up(xhi, xhi), u);
        if (u2 <= dmax(s2, 24.0) || depth >= 7) {
            s0 = dmax(s0, u);
            s1 = dmax(s1, mul_up(xhi, u));
            s2 = dmax(s2, u2);
            return is_fin(s0) && is_fin(s1) && is_fin(s2);
        }
    }
    if (depth >= 7) return false;
    double m = split_mid(a, b);
    if (!is_fin(m)) return false;
    return scan_ehi(P, al, a, m, s0, s1, s2, depth + 1) &&
           scan_ehi(P, al, m, b, s0, s1, s2, depth + 1);
}

struct BoxEnv {
    bool ok = false;
    int stride = 0;
    double rho = 0.0;
    double eps = qnan();          // >= max(||Q_N K||, ||Q_N K^*||)
    double c_tail = qnan();       // >= sup_{|xi|>=X_Q} xi^2 |m(alpha)|
    double sup_hi_xq = qnan();    // >= sup_{|xi|>=X_Q} |m(alpha)|
    double eta_contour = qnan();  // 4/(e^{2pi rho/h}-1) * (sup_+ + sup_-)
    double eta_tail = qnan();     // sup_hi_xq * tau_trap_sum
    double eta_tail_mid = qnan(); // sup_hi_xq * sqrt(1 + c_h) * sqrt(tau_trap_sum)
    double eta_quad = qnan();     // eta_contour + eta_tail
};

BoxEnv compute_env(const Basis& B, const ParamBox& P, double al, double rho,
                   int stride, bool need_strip) noexcept {
    BoxEnv E;
    int si = stride_idx(stride);
    if (!P.ok || si < 0) return E;
    E.stride = stride;
    E.rho = rho;
    double ct = tail_const_up(P, pt(al));
    if (!is_fin(ct)) return E;
    E.c_tail = ct;
    E.sup_hi_xq = div_up(ct, mul_dn(X_Q, X_Q));

    // e_lo on [-X_0, X_0]
    double acc = 0.0;
    const double tol_piece = 0x1p-14;
    if (!scan_elo(B, P, al, 0, J_R0, +1, acc, 0, tol_piece)) return E;
    if (!scan_elo(B, P, al, 0, J_R0, -1, acc, 0, tol_piece)) return E;
    double e_lo = sqrt_up(div_up(acc, two_pi_lo()));

    // e_hi on |xi| >= X_0
    double s0 = E.sup_hi_xq;
    double s1 = div_up(ct, X_Q);
    double s2 = ct;
    if (!scan_ehi(P, al, X_0, X_Q, s0, s1, s2, 0)) return E;
    if (!scan_ehi(P, al, -X_Q, -X_0, s0, s1, s2, 0)) return E;
    double denom = static_cast<double>((N_B + 1) * (N_B + 2));
    double e_hi = div_up(mul_up(4.0, add_up(add_up(s0, s1), s2)), denom);
    E.eps = add_up(e_lo, e_hi);
    if (!(E.eps < 1.0)) return E;

    // Contour error at alpha +- rho (al, rho are exact dyadics, still use Iv)
    Iv al_p = pt(al) + pt(rho);
    Iv al_m = pt(al) - pt(rho);
    double sup_p = 0.0, sup_m = 0.0;
    if (!scan_sup_m_full(P, al_p, sup_p, 1024.0, 12)) return E;
    if (!scan_sup_m_full(P, al_m, sup_m, 1024.0, 12)) return E;
    if (need_strip) {
        double dummy = 0.0;
        if (!scan_sup_m_full(P, make(al_m.lo, al_p.hi), dummy, 0x1p30, 12)) return E;
    }
    double h = static_cast<double>(stride) * H0;
    double arg = div_dn(mul_dn(two_pi_lo(), rho), h);
    double eden = sub_dn(exp_dn(arg), 1.0);
    if (!(eden > 0.0)) return E;
    E.eta_contour = div_up(mul_up(4.0, add_up(sup_p, sup_m)), eden);
    E.eta_tail = mul_up(E.sup_hi_xq, B.tau_trap_sum[si]);
    E.eta_tail_mid = mul_up(E.sup_hi_xq,
                            mul_up(sqrt_up(add_up(1.0, B.c_h[si])),
                                   sqrt_up(B.tau_trap_sum[si])));
    E.eta_quad = add_up(E.eta_contour, E.eta_tail);
    E.ok = is_fin(E.eta_quad) && is_fin(E.eta_tail_mid);
    return E;
}

// Fast ||K||_op < 1 filter: min(sup |m|, ||m||_1 / pi, sqrt(2/(3 pi)) ||m||_2).
bool scan_norm_rec(const ParamBox& P, double al, double a, double b,
                   double& sup_m, double& l1, double& l2sq, int depth) noexcept {
    double u = eval_m_abs_up(P, pt(al), Iv{a, b});
    if (!P.scaled) {
        double r = eval_m_un_rough(P, pt(al), a, b);
        if (is_fin(r) && (!is_fin(u) || r < u)) u = r;
    }
    double w = sub_up(b, a);
    if (is_fin(u)) {
        if ((u < 0.875 && mul_up(u, w) < 0.25) || depth >= 6) {
            sup_m = dmax(sup_m, u);
            l1 = add_up(l1, mul_up(u, w));
            l2sq = add_up(l2sq, mul_up(mul_up(u, u), w));
            return true;
        }
    }
    if (depth >= 6) return false;
    double m = split_mid(a, b);
    if (!is_fin(m)) return false;
    return scan_norm_rec(P, al, a, m, sup_m, l1, l2sq, depth + 1) &&
           scan_norm_rec(P, al, m, b, sup_m, l1, l2sq, depth + 1);
}

bool try_norm_filter(const ParamBox& P, double al, double& margin_out) noexcept {
    // Quick bailout at xi = 0 midpoint if |m(0)| is huge (e.g. > 8).
    double ct = tail_const_up(P, pt(al));
    if (!is_fin(ct)) return false;
    double sup_m = div_up(ct, mul_dn(X_Q, X_Q));
    // int_{|xi|>=X_Q} ct/xi^2 = 2 ct / X_Q; int ct^2/xi^4 = 2 ct^2 / (3 X_Q^3)
    double l1 = div_up(mul_up(2.0, ct), X_Q);
    double l2sq = div_up(mul_up(2.0, mul_up(ct, ct)),
                         mul_dn(3.0, mul_dn(X_Q, mul_dn(X_Q, X_Q))));
    static constexpr double CUTS[9] = {-36.0, -8.0, -2.0, -0.5, 0.0, 0.5, 2.0, 8.0, 36.0};
    for (int i = 0; i < 8; ++i) {
        if (!scan_norm_rec(P, al, CUTS[i], CUTS[i + 1], sup_m, l1, l2sq, 0)) return false;
        if (sup_m >= 1.0 && l1 >= PI_LO && l2sq >= 5.0) return false;
    }
    double n1 = div_up(l1, PI_LO);
    double n2 = sqrt_up(div_up(mul_up(2.0, l2sq), mul_dn(3.0, PI_LO)));
    double best = dmin(sup_m, dmin(n1, n2));
    if (is_fin(best) && best < 1.0) {
        margin_out = sub_dn(1.0, best);
        return margin_out > 0.0;
    }
    return false;
}

// ============================================================================
// 4. Dense complex linear algebra (N=36, N+1=37) and Direct/Grushin certificates
// ============================================================================

struct Cpx { double r, i; };
inline Cpx cadd(Cpx a, Cpx b) noexcept { return {a.r + b.r, a.i + b.i}; }
inline Cpx csub(Cpx a, Cpx b) noexcept { return {a.r - b.r, a.i - b.i}; }
inline Cpx cmul(Cpx a, Cpx b) noexcept { return {a.r * b.r - a.i * b.i, a.r * b.i + a.i * b.r}; }
inline Cpx cconj(Cpx a) noexcept { return {a.r, -a.i}; }
inline double cn2(Cpx a) noexcept { return a.r * a.r + a.i * a.i; }

// Heuristic Gauss-Jordan inverse of n x n complex matrix (row-major).
// Output is strictly an uncertified guess; callers verify ||I - R G||_F < 1.
bool heur_inv(int n, const Cpx* A, Cpx* R) noexcept {
    constexpr int MAXN = 37;
    Cpx M[MAXN * MAXN];
    for (int i = 0; i < n * n; ++i) { M[i] = A[i]; R[i] = {0.0, 0.0}; }
    for (int i = 0; i < n; ++i) R[i * n + i] = {1.0, 0.0};
    for (int col = 0; col < n; ++col) {
        int piv = col;
        double best = cn2(M[col * n + col]);
        for (int r = col + 1; r < n; ++r) {
            double v = cn2(M[r * n + col]);
            if (v > best) { best = v; piv = r; }
        }
        if (!(best > 0x1p-200 && is_fin(best))) return false;
        if (piv != col) {
            for (int c = 0; c < n; ++c) {
                std::swap(M[col * n + c], M[piv * n + c]);
                std::swap(R[col * n + c], R[piv * n + c]);
            }
        }
        Cpx pv = M[col * n + col];
        double inv_n = 1.0 / cn2(pv);
        Cpx inv_p{pv.r * inv_n, -pv.i * inv_n};
        for (int c = col; c < n; ++c) M[col * n + c] = cmul(M[col * n + c], inv_p);
        for (int c = 0; c < n; ++c) R[col * n + c] = cmul(R[col * n + c], inv_p);
        for (int r = 0; r < n; ++r) {
            if (r == col) continue;
            Cpx f = M[r * n + col];
            if (f.r == 0.0 && f.i == 0.0) continue;
            for (int c = col + 1; c < n; ++c) {
                M[r * n + c] = csub(M[r * n + c], cmul(f, M[col * n + c]));
            }
            for (int c = 0; c < n; ++c) {
                R[r * n + c] = csub(R[r * n + c], cmul(f, R[col * n + c]));
            }
        }
    }
    for (int i = 0; i < n * n; ++i) {
        if (!is_fin(R[i].r) || !is_fin(R[i].i)) return false;
    }
    return true;
}

// Certified Frobenius norm of exact finite n x n complex matrix.
double frob_up(int n, const Cpx* A) noexcept {
    double s = 0.0;
    for (int i = 0; i < n * n; ++i) {
        if (!is_fin(A[i].r) || !is_fin(A[i].i)) return qnan();
        s = add_up(s, add_up(mul_up(A[i].r, A[i].r), mul_up(A[i].i, A[i].i)));
    }
    return sqrt_up(s);
}

// Certified ||I - R * G||_F for exact finite n x n complex matrices R, G.
// Also optionally stores heuristic midpoint Z = I - R * G for refinement.
double cert_res_frob(int n, const Cpx* R, const Cpx* G, Cpx* Z_out = nullptr) noexcept {
    double s = 0.0;
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) {
            double rnlo = (i == j) ? -1.0 : 0.0;
            double rhi = (i == j) ? 1.0 : 0.0;
            double inlo = 0.0, ihi = 0.0;
            for (int k = 0; k < n; ++k) {
                Cpx a = R[i * n + k], b = G[k * n + j];
                // Subtract (a.r*b.r - a.i*b.i) + i*(a.r*b.i + a.i*b.r)
                fma_pt_fin(rnlo, rhi, -a.r, b.r);
                fma_pt_fin(rnlo, rhi, a.i, b.i);
                fma_pt_fin(inlo, ihi, -a.r, b.i);
                fma_pt_fin(inlo, ihi, -a.i, b.r);
            }
            Iv zr = make(-rnlo, rhi), zi = make(-inlo, ihi);
            if (!is_valid(zr) || !is_valid(zi)) return qnan();
            if (Z_out) Z_out[i * n + j] = {mid(zr), mid(zi)};
            double mr = mag(zr), mi = mag(zi);
            s = add_up(s, add_up(mul_up(mr, mr), mul_up(mi, mi)));
        }
    }
    return sqrt_up(s);
}

// Certified upper bound on ||E||_2 for exact finite N_B x N_B matrix E using
// a heuristic Cholesky witness L of gamma0^2 I - E^* E:
//   x^* E^* E x = gamma0^2 - ||L^* x||^2 - x^* Delta x <= gamma0^2 + ||Delta||_F.
double cert_spec_norm_up(const Cpx* E) noexcept {
    constexpr int n = N_B;
    double fn = frob_up(n, E);
    if (!is_fin(fn)) return qnan();
    if (fn == 0.0) return 0.0;

    // Heuristic G = E^* E (lower/full)
    Cpx G[n * n];
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j <= i; ++j) {
            double sr = 0.0, si = 0.0;
            for (int k = 0; k < n; ++k) {
                Cpx a = E[k * n + i], b = E[k * n + j];
                sr += a.r * b.r + a.i * b.i;
                si += a.r * b.i - a.i * b.r;
            }
            if (i == j) si = 0.0;
            G[i * n + j] = {sr, si};
            G[j * n + i] = {sr, -si};
        }
    }
    // Heuristic power iteration (18 steps)
    Cpx v[n], w[n];
    for (int i = 0; i < n; ++i) v[i] = {1.0, (i & 1) ? 0.25 : -0.25};
    double lam = 1.0;
    for (int it = 0; it < 18; ++it) {
        double n2 = 0.0;
        for (int i = 0; i < n; ++i) {
            double sr = 0.0, si = 0.0;
            for (int j = 0; j < n; ++j) {
                Cpx g = G[i * n + j];
                sr += g.r * v[j].r - g.i * v[j].i;
                si += g.r * v[j].i + g.i * v[j].r;
            }
            w[i] = {sr, si};
            n2 += sr * sr + si * si;
        }
        double nm = std::sqrt(n2);
        if (!(nm > 0.0 && is_fin(nm))) return fn;
        lam = nm;
        double inv = 1.0 / nm;
        for (int i = 0; i < n; ++i) v[i] = {w[i].r * inv, w[i].i * inv};
    }
    double g2 = lam * 1.015625 + 0x1p-20;
    if (std::sqrt(g2) >= fn * 0.9375) return fn;

    Cpx L[n * n];
    for (int tries = 0; tries < 4; ++tries) {
        if (!(is_fin(g2) && g2 > 0.0)) return fn;
        bool ok = true;
        for (int i = 0; i < n && ok; ++i) {
            for (int j = 0; j <= i; ++j) {
                double sr = (i == j ? g2 : 0.0) - G[i * n + j].r;
                double si = (i == j ? 0.0 : -G[i * n + j].i);
                for (int k = 0; k < j; ++k) {
                    Cpx a = L[i * n + k], b = L[j * n + k];
                    sr -= a.r * b.r + a.i * b.i;
                    si -= a.i * b.r - a.r * b.i;
                }
                if (i == j) {
                    if (!(sr > 0.0 && is_fin(sr))) { ok = false; break; }
                    L[i * n + i] = {std::sqrt(sr), 0.0};
                } else {
                    double d = L[j * n + j].r;
                    L[i * n + j] = {sr / d, si / d};
                    if (!is_fin(L[i * n + j].r) || !is_fin(L[i * n + j].i)) {
                        ok = false; break;
                    }
                }
            }
        }
        if (!ok) { g2 = g2 * 1.125 + 0x1p-16; continue; }
        // Certify ||g2 I - E^* E - L L^*||_F (Hermitian, compute j <= i).
        double dsq = 0.0;
        for (int i = 0; i < n && ok; ++i) {
            for (int j = 0; j <= i; ++j) {
                double rnlo = (i == j) ? -g2 : 0.0;
                double rhi = (i == j) ? g2 : 0.0;
                double inlo = 0.0, ihi = 0.0;
                for (int k = 0; k < n; ++k) {
                    Cpx a = E[k * n + i], b = E[k * n + j];
                    fma_pt_fin(rnlo, rhi, -a.r, b.r);
                    fma_pt_fin(rnlo, rhi, -a.i, b.i);
                    if (i != j) {
                        fma_pt_fin(inlo, ihi, -a.r, b.i);
                        fma_pt_fin(inlo, ihi, a.i, b.r);
                    }
                }
                for (int k = 0; k <= j; ++k) {
                    Cpx a = L[i * n + k], b = L[j * n + k];
                    fma_pt_fin(rnlo, rhi, -a.r, b.r);
                    fma_pt_fin(rnlo, rhi, -a.i, b.i);
                    if (i != j) {
                        fma_pt_fin(inlo, ihi, -a.i, b.r);
                        fma_pt_fin(inlo, ihi, a.r, b.i);
                    }
                }
                Iv dr = make(-rnlo, rhi), di = make(-inlo, ihi);
                if (!is_valid(dr) || !is_valid(di)) { ok = false; break; }
                double mr = mag(dr), mi = mag(di);
                double t = add_up(mul_up(mr, mr), mul_up(mi, mi));
                dsq = add_up(dsq, (i == j) ? t : mul_up(2.0, t));
            }
        }
        if (ok && is_fin(dsq)) {
            double out = sqrt_up(add_up(g2, sqrt_up(dsq)));
            if (is_fin(out)) return dmin(out, fn);
        }
        g2 = g2 * 1.125 + 0x1p-16;
    }
    return fn;
}

// Heuristic smallest singular vectors of A = I - K0:
// u0 ~ left singular vector (A^* u0 ~ 0), v0 ~ right singular vector (A v0 ~ 0).
bool heur_sing_vecs(const Cpx* K0, bool force_real, Cpx* u0, Cpx* v0) noexcept {
    constexpr int n = N_B;
    Cpx A[n * n], R[n * n];
    for (int i = 0; i < n * n; ++i) A[i] = {-K0[i].r, force_real ? 0.0 : -K0[i].i};
    for (int i = 0; i < n; ++i) A[i * n + i].r += 1.0 + 0x1p-30;
    if (!heur_inv(n, A, R)) {
        for (int i = 0; i < n; ++i) A[i * n + i].r += 0x1p-20;
        if (!heur_inv(n, A, R)) return false;
    }
    for (int i = 0; i < n; ++i) u0[i] = {(i == 1) ? 1.0 : 0.0625, 0.0};
    auto norm_vec = [&](Cpx* x) {
        double s = 0.0;
        for (int i = 0; i < n; ++i) {
            if (force_real) x[i].i = 0.0;
            s += cn2(x[i]);
        }
        double nm = std::sqrt(s);
        if (!(nm > 0.0 && is_fin(nm))) return false;
        double inv = 1.0 / nm;
        for (int i = 0; i < n; ++i) { x[i].r *= inv; x[i].i *= inv; }
        return true;
    };
    if (!norm_vec(u0)) return false;
    for (int it = 0; it < 12; ++it) {
        // v0 = R * u0
        for (int i = 0; i < n; ++i) {
            Cpx s{0.0, 0.0};
            for (int j = 0; j < n; ++j) s = cadd(s, cmul(R[i * n + j], u0[j]));
            v0[i] = s;
        }
        if (!norm_vec(v0)) return false;
        // u0 = R^* * v0
        for (int i = 0; i < n; ++i) {
            Cpx s{0.0, 0.0};
            for (int j = 0; j < n; ++j) s = cadd(s, cmul(cconj(R[j * n + i]), v0[j]));
            u0[i] = s;
        }
        if (!norm_vec(u0)) return false;
    }
    return true;
}

// Cached point-level linearization data at xi = +-j*h (|j| <= Jcut) for Cert.
struct LinPt {
    Civ N0, D0, dN_k, dD_k, dD_L;
};

// Accumulate one complex symmetric-parity matrix K_{ab} = (h/2pi) i^{a-b} sum m(jh) td_a td_b
// from exact Cpx midpoint arrays mp, mm over j = 0..Jmax.
bool assemble_mat_from_m(const Basis& B, int stride, int Jmax,
                         const Cpx* mp, const Cpx* mm,
                         Cpx* K, double& eta) noexcept {
    constexpr int n = N_B;
    const double h = static_cast<double>(stride) * H0;
    double sum_abs = 0.0;
    double rnlo[n * n] = {}, rhi[n * n] = {}, inlo[n * n] = {}, ihi[n * n] = {};
    double rer_e[n] = {}, rei_e[n] = {}, rer_o[n] = {}, rei_o[n] = {};
    for (int j = 0; j <= Jmax; ++j) {
        Cpx cp = mp[j];
        sum_abs = add_up(sum_abs, hypot_up(cp.r, cp.i));
        Iv wpr, wpi, wmr, wmi;
        if (j == 0) {
            wpr = pt(cp.r); wpi = pt(cp.i);
            wmr = pt(0.0);  wmi = pt(0.0);
        } else {
            Cpx cm = mm[j];
            sum_abs = add_up(sum_abs, hypot_up(cm.r, cm.i));
            wpr = pt(cp.r) + pt(cm.r);
            wpi = pt(cp.i) + pt(cm.i);
            wmr = pt(cp.r) - pt(cm.r);
            wmi = pt(cp.i) - pt(cm.i);
        }
        const double* d = &B.D_p[static_cast<std::size_t>(j * stride) * n];
        for (int a = 0; a < n; ++a) {
            double da = d[a];
            Iv apr = wpr * da, api = wpi * da;
            Iv amr = wmr * da, ami = wmi * da;
            double apr0 = apr.hi, api0 = api.hi, amr0 = amr.hi, ami0 = ami.hi;
            rer_e[a] = add_up(rer_e[a], sub_up(apr.hi, apr.lo));
            rei_e[a] = add_up(rei_e[a], sub_up(api.hi, api.lo));
            rer_o[a] = add_up(rer_o[a], sub_up(amr.hi, amr.lo));
            rei_o[a] = add_up(rei_o[a], sub_up(ami.hi, ami.lo));
            int row = a * n;
            for (int b = a; b < n; b += 2) {
                double db = d[b];
                fma_pt_fin(rnlo[row + b], rhi[row + b], apr0, db);
                fma_pt_fin(inlo[row + b], ihi[row + b], api0, db);
            }
            for (int b = a + 1; b < n; b += 2) {
                double db = d[b];
                fma_pt_fin(rnlo[row + b], rhi[row + b], amr0, db);
                fma_pt_fin(inlo[row + b], ihi[row + b], ami0, db);
            }
        }
    }
    Iv fac = make(div_dn(h, two_pi_hi()), div_up(h, two_pi_lo()));
    double rsq = 0.0;
    for (int a = 0; a < n; ++a) {
        double ere = mul_up(2.0, rer_e[a]), eie = mul_up(2.0, rei_e[a]);
        double ero = mul_up(2.0, rer_o[a]), eio = mul_up(2.0, rei_o[a]);
        for (int b = a; b < n; ++b) {
            int idx = a * n + b;
            double er = ((b - a) & 1) ? ero : ere;
            double ei = ((b - a) & 1) ? eio : eie;
            Iv sr = (make(-rnlo[idx], rhi[idx]) + sym(er)) * fac;
            Iv si = (make(-inlo[idx], ihi[idx]) + sym(ei)) * fac;
            if (!is_valid(sr) || !is_valid(si)) return false;
            int mod = ((a - b) % 4 + 4) % 4;
            Civ kab;
            if (mod == 0) kab = {sr, si};
            else if (mod == 1) kab = {-si, sr};
            else if (mod == 2) kab = {-sr, -si};
            else kab = {si, -sr};
            double kr = mid(kab.re), ki = mid(kab.im);
            K[a * n + b] = {kr, ki};
            double rr = iv_rad_from(kab.re, kr), ri = iv_rad_from(kab.im, ki);
            double t = add_up(mul_up(rr, rr), mul_up(ri, ri));
            if (a == b) {
                rsq = add_up(rsq, t);
            } else {
                if ((b - a) & 1) K[b * n + a] = {-kr, -ki};
                else K[b * n + a] = {kr, ki};
                rsq = add_up(rsq, mul_up(2.0, t));
            }
        }
    }
    double err_D = mul_up(fac.hi, mul_up(sum_abs, B.d_pair_err));
    eta = add_up(sqrt_up(rsq), err_D);
    return is_fin(eta);
}

// Assemble K_0 (exact double midpoint of K_trap at p0) and m0 arrays (used for initial u0, v0).
bool assemble_K_trap(const Basis& B, const ParamBox& P0, double al, int stride,
                     Cpx* K0, double& eta0,
                     std::vector<Cpx>& m0p, std::vector<Cpx>& m0m,
                     double& max_rm0) noexcept {
    const int Js = J_B / stride;
    const double h = static_cast<double>(stride) * H0;
    m0p.resize(Js + 1);
    m0m.resize(Js + 1);
    max_rm0 = 0.0;
    for (int j = 0; j <= Js; ++j) {
        double xi = static_cast<double>(j) * h;
        Civ mp = eval_m_civ(P0, pt(al), pt(xi));
        if (!is_valid(mp)) return false;
        m0p[j] = {mid(mp.re), mid(mp.im)};
        max_rm0 = dmax(max_rm0, civ_rad_from(mp, m0p[j].r, m0p[j].i));
        if (j == 0) {
            m0m[0] = m0p[0];
        } else {
            Civ mm = eval_m_civ(P0, pt(al), pt(-xi));
            if (!is_valid(mm)) return false;
            m0m[j] = {mid(mm.re), mid(mm.im)};
            max_rm0 = dmax(max_rm0, civ_rad_from(mm, m0m[j].r, m0m[j].i));
        }
    }
    return is_fin(max_rm0) && assemble_mat_from_m(B, stride, Js, m0p.data(), m0m.data(), K0, eta0);
}

// Compute D_hat(+-xi)^* v (if conj_d=true) or row * D_hat(+-xi) (if conj_d=false)
// for a single grid index j_full (in [0, J_COLS)).
// Here w_a is pre-multiplied by (-i)^a (for D^* v) or (+i)^a (for row * D).
inline void eval_h_pair(const double* d, const Cpx* w, Civ& hp, Civ& hm) noexcept {
    double ern = 0.0, erh = 0.0, ein = 0.0, eih = 0.0;
    double orn = 0.0, orh = 0.0, oin = 0.0, oih = 0.0;
    for (int a = 0; a < N_B; a += 2) {
        double da = d[a];
        fma_pt_fin(ern, erh, w[a].r, da);
        fma_pt_fin(ein, eih, w[a].i, da);
        double db = d[a + 1];
        fma_pt_fin(orn, orh, w[a + 1].r, db);
        fma_pt_fin(oin, oih, w[a + 1].i, db);
    }
    Civ ev{make(-ern, erh), make(-ein, eih)};
    Civ od{make(-orn, orh), make(-oin, oih)};
    hp = ev + od;
    hm = ev - od;
}

inline Cpx mul_ipow(Cpx z, int k) noexcept {
    int m = ((k % 4) + 4) % 4;
    if (m == 0) return z;
    if (m == 1) return {-z.i, z.r};
    if (m == 2) return {-z.r, -z.i};
    return {z.i, -z.r};
}

double vec_norm_up(int n, const Cpx* v) noexcept {
    double s = 0.0;
    for (int i = 0; i < n; ++i) {
        if (!is_fin(v[i].r) || !is_fin(v[i].i)) return qnan();
        s = add_up(s, add_up(mul_up(v[i].r, v[i].r), mul_up(v[i].i, v[i].i)));
    }
    return sqrt_up(s);
}

struct Cert {
    bool ok = false;
    bool grushin = false;
    ParamBox P0;
    double al = 0.0;
    int stride = 1;
    int Js = 0;
    int Jcut = 0;
    int Jlin = 0;                    // Js if !scaled; max j<=Jcut with |k0*p|<=3.5 if scaled
    int Jlin_ld = 0;                 // assembly cutoff for K_L, K_d (<= Jlin; >= Jcut if !scaled)
    double eta0 = qnan();
    double max_rm0 = qnan();
    double max_rm[3] = {0.0, 0.0, 0.0};  // (k, L, d) midpoint radii of m_a(P0)
    double err_R = qnan();
    double E_norm = qnan();
    double ek_norm[3] = {0.0, 0.0, 0.0}; // >= ||E_0 K_{a,trap}||_2
    Iv b0p = pt(0.0);                    // unscaled b'(k0)
    Iv sc0 = pt(0.0), s2k2_0 = pt(0.0);  // scaled sinhc(k0), sinhc(k0)^2 * k0^2
    std::vector<Cpx> m0p, m0m;
    std::vector<Cpx> map[3], mam[3];     // [0..Jlin]
    std::vector<LinPt> lp_p, lp_m;       // [0..min(Jcut, Jlin)]
    std::vector<double> ed_p, ed_m;      // [0..Jcut], >= ||E_0 D(+-j h)||_2
    // Grushin-only fields:
    Cpx ep_hat[N_B] = {};
    Cpx em_hat[N_B] = {};                // e_- = conj(R_0[N, :])
    double ep_hat_norm = 0.0, em_hat_norm = 0.0;
    double ep_norm = 0.0, em_norm = 0.0;
    Civ g0 = nan_civ();
    Civ g_a[3] = {};                     // encloses e_{-,0}^* K_{a,trap} e_{+,0}
    double ep_a[3] = {0.0, 0.0, 0.0};    // >= ||E_0 K_{a,trap} e_{+,0}||_2
    double em_a[3] = {0.0, 0.0, 0.0};    // >= ||e_{-,0}^* K_{a,trap}||_2
    std::vector<double> hp_ap, hp_am, hm_ap, hm_am;
    double hp_hi_l2 = 0.0, hm_hi_l2 = 0.0;  // sqrt((h/2pi) sum_{|j|>Jcut} |h|^2)
};

// Certified ||A * B||_F for exact finite N_B x N_B complex matrices A, B.
double cert_mul_frob(const Cpx* A, const Cpx* B) noexcept {
    constexpr int n = N_B;
    double s = 0.0;
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) {
            double rn = 0.0, rh = 0.0, in = 0.0, ih = 0.0;
            for (int k = 0; k < n; ++k) {
                Cpx a = A[i * n + k], b = B[k * n + j];
                fma_pt_fin(rn, rh, a.r, b.r);
                fma_pt_fin(rn, rh, -a.i, b.i);
                fma_pt_fin(in, ih, a.r, b.i);
                fma_pt_fin(in, ih, a.i, b.r);
            }
            Iv zr = make(-rn, rh), zi = make(-in, ih);
            if (!is_valid(zr) || !is_valid(zi)) return qnan();
            double mr = mag(zr), mi = mag(zi);
            s = add_up(s, add_up(mul_up(mr, mr), mul_up(mi, mi)));
        }
    }
    return sqrt_up(s);
}

// mode: 0 = direct only, 1 = grushin with given (u0, v0), 2 = auto (direct if ||R||_F <= 6.5 else grushin)
bool build_cert(const Basis& B, const ParamBox& P0, double al, int stride,
                int mode, const Cpx* u0_in, const Cpx* v0_in,
                double x_cut, Cert& C) noexcept {
    constexpr int n = N_B;
    C = Cert{};
    if (!P0.ok) return false;
    C.P0 = P0;
    C.al = al;
    C.stride = stride;
    C.Js = J_B / stride;
    double h = static_cast<double>(stride) * H0;
    C.Jcut = std::min(C.Js, static_cast<int>(x_cut / h));
    if (!P0.scaled) {
        C.Jlin = C.Js;
        double x_ld = (mag(P0.L.im) > 4.0) ? 16.0 : 8.0;
        C.Jlin_ld = std::min(C.Js, std::max(C.Jcut, static_cast<int>(x_ld / h)));
    } else {
        C.Jlin = 0;
        for (int j = 0; j <= C.Jcut; ++j) {
            double xi = static_cast<double>(j) * h;
            if (mul_up(P0.k.hi, hypot_up(al, xi)) <= 3.5) C.Jlin = j;
            else break;
        }
        C.Jlin_ld = C.Jlin;
    }
    const int Jcache = std::min(C.Jcut, C.Jlin);
    C.m0p.resize(C.Js + 1);
    C.m0m.resize(C.Js + 1);
    for (int q = 0; q < 3; ++q) {
        C.map[q].resize(C.Jlin + 1);
        C.mam[q].resize(C.Jlin + 1);
    }
    C.lp_p.resize(Jcache + 1);
    C.lp_m.resize(Jcache + 1);
    C.max_rm0 = 0.0;

    auto store_c = [](Civ v, Cpx& dst, double& rmax) noexcept -> bool {
        if (!is_valid(v)) return false;
        dst = {mid(v.re), mid(v.im)};
        rmax = dmax(rmax, civ_rad_from(v, dst.r, dst.i));
        return true;
    };

    if (!P0.scaled) {
        Iv ka = P0.k * al;
        Iv ch_ka = iv_cosh(ka), sh_ka = iv_sinh(ka);
        Iv th0, s20;
        iv_tanh_sech2(P0.k, th0, s20);
        Iv b0 = P0.b_inv;
        C.b0p = (-2.0) * (b0 / th0);
        if (!is_valid(ch_ka) || !is_valid(sh_ka) || !is_valid(C.b0p)) return false;
        for (int j = 0; j <= C.Js; ++j) {
            double xi = static_cast<double>(j) * h;
            Iv sy, cy;
            iv_sincos(P0.k * xi, sy, cy);
            int ns = (j == 0) ? 1 : 2;
            for (int s = 0; s < ns; ++s) {
                double xs = (s == 0) ? xi : -xi;
                Iv sys = (s == 0) ? sy : -sy;
                Civ p{pt(-al), pt(xs)};
                // cosh(-ka + i k xs) = ch_ka cos - i sh_ka sin
                // sinh(-ka + i k xs) = -sh_ka cos + i ch_ka sin
                Civ B0{2.0 * (ch_ka * cy) - 2.0, (-2.0) * (sh_ka * sys)};
                Civ shz{-(sh_ka * cy), ch_ka * sys};
                Civ B1 = 2.0 * (p * shz);
                Civ N0 = B0 - P0.d;
                Civ D0 = sqr(P0.L - p) - b0 * N0;
                Civ invD0 = cpt(1.0) / D0;
                if (!is_valid(invD0)) return false;
                Civ mex = N0 * invD0;
                Civ dDk = -(C.b0p * N0 + b0 * B1);
                Civ dDL = 2.0 * (P0.L - p);
                Civ mk = (B1 - mex * dDk) * invD0;
                Civ mL = (-(mex * dDL)) * invD0;
                Civ md = (cpt(-1.0) - mex * b0) * invD0;
                Cpx& m0d = (s == 0) ? C.m0p[j] : C.m0m[j];
                if (!store_c(mex, m0d, C.max_rm0) ||
                    !store_c(mk, (s == 0 ? C.map[0][j] : C.mam[0][j]), C.max_rm[0]) ||
                    !store_c(mL, (s == 0 ? C.map[1][j] : C.mam[1][j]), C.max_rm[1]) ||
                    !store_c(md, (s == 0 ? C.map[2][j] : C.mam[2][j]), C.max_rm[2])) {
                    return false;
                }
                if (j <= Jcache) {
                    (s == 0 ? C.lp_p[j] : C.lp_m[j]) = {N0, D0, B1, dDk, dDL};
                }
            }
            if (j == 0) {
                C.m0m[0] = C.m0p[0];
                for (int q = 0; q < 3; ++q) C.mam[q][0] = C.map[q][0];
                C.lp_m[0] = C.lp_p[0];
            }
        }
    } else {
        RJ2 kj0 = rj_var(P0.k);
        RJ2 sc_j0 = sinhc_j2(P0.k);
        RJ2 sc2_j0 = sc_j0 * sc_j0;
        RJ2 sig2_j0 = sigma2_j2(P0.k);
        RJ2 s2k2_j0 = sc2_j0 * (kj0 * kj0);
        C.sc0 = sc_j0.c0;
        C.s2k2_0 = s2k2_j0.c0;
        for (int j = 0; j <= C.Jlin; ++j) {
            double xi = static_cast<double>(j) * h;
            Civ pp{pt(-al), pt(xi)};
            Civ p2p = sqr(pp), p4p = sqr(p2p);
            CJ2 p4ch = chi4_j2(P0.k, pp) * p4p;
            CJ2 Nap = sc2_j0 * p2p + cj_from_r(s2k2_j0) * p4ch;
            CJ2 Dap = sig2_j0 * p2p - p4ch;
            int ns = (j == 0) ? 1 : 2;
            for (int s = 0; s < ns; ++s) {
                Civ p = (s == 0) ? pp : conj(pp);
                Civ Na0 = (s == 0) ? Nap.c0 : conj(Nap.c0);
                Civ Na1 = (s == 0) ? Nap.c1 : conj(Nap.c1);
                Civ Da0 = (s == 0) ? Dap.c0 : conj(Dap.c0);
                Civ Da1 = (s == 0) ? Dap.c1 : conj(Dap.c1);
                Civ N0 = Na0 - C.s2k2_0 * P0.d;
                Civ D0 = Da0 - (2.0 * C.sc0) * (P0.L * p) + P0.k2 * sqr(P0.L) + P0.d;
                Civ invD0 = cpt(1.0) / D0;
                if (!is_valid(invD0)) return false;
                Civ mex = N0 * invD0;
                Civ dNk = Na1 - s2k2_j0.c1 * P0.d;
                Civ dDk = Da1 - (2.0 * sc_j0.c1) * (P0.L * p) + (2.0 * P0.k) * sqr(P0.L);
                Civ dDL = (-2.0 * C.sc0) * p + (2.0 * P0.k2) * P0.L;
                Civ mk = (dNk - mex * dDk) * invD0;
                Civ mL = (-(mex * dDL)) * invD0;
                Civ md = (cfrom_re(-C.s2k2_0) - mex) * invD0;
                Cpx& m0d = (s == 0) ? C.m0p[j] : C.m0m[j];
                if (!store_c(mex, m0d, C.max_rm0) ||
                    !store_c(mk, (s == 0 ? C.map[0][j] : C.mam[0][j]), C.max_rm[0]) ||
                    !store_c(mL, (s == 0 ? C.map[1][j] : C.mam[1][j]), C.max_rm[1]) ||
                    !store_c(md, (s == 0 ? C.map[2][j] : C.mam[2][j]), C.max_rm[2])) {
                    return false;
                }
                (s == 0 ? C.lp_p[j] : C.lp_m[j]) = {N0, D0, dNk, dDk, dDL};
            }
            if (j == 0) {
                C.m0m[0] = C.m0p[0];
                for (int q = 0; q < 3; ++q) C.mam[q][0] = C.map[q][0];
                C.lp_m[0] = C.lp_p[0];
            }
        }
        for (int j = C.Jlin + 1; j <= C.Js; ++j) {
            double xi = static_cast<double>(j) * h;
            if (!store_c(eval_m_civ(P0, pt(al), pt(xi)), C.m0p[j], C.max_rm0) ||
                !store_c(eval_m_civ(P0, pt(al), pt(-xi)), C.m0m[j], C.max_rm0)) {
                return false;
            }
        }
    }
    if (!is_fin(C.max_rm0) || !is_fin(C.max_rm[0]) ||
        !is_fin(C.max_rm[1]) || !is_fin(C.max_rm[2])) return false;

    Cpx K0[n * n];
    if (!assemble_mat_from_m(B, stride, C.Js, C.m0p.data(), C.m0m.data(), K0, C.eta0)) {
        return false;
    }

    Cpx u0[n], v0[n];
    bool use_gru = (mode == 1);
    if (mode == 1) {
        for (int i = 0; i < n; ++i) { u0[i] = u0_in[i]; v0[i] = v0_in[i]; }
    }

    Cpx G[37 * 37], R[37 * 37], Z[37 * 37], R2[37 * 37];
    int m = n;
    double delta = qnan();
    auto invert_and_cert = [&](int dim) -> bool {
        if (!heur_inv(dim, G, R)) return false;
        delta = cert_res_frob(dim, R, G, Z);
        if (!(delta < 0x1p-30) && is_fin(delta) && delta < 0.25) {
            for (int i = 0; i < dim; ++i) {
                for (int j = 0; j < dim; ++j) {
                    Cpx s = R[i * dim + j];
                    for (int k = 0; k < dim; ++k) s = cadd(s, cmul(Z[i * dim + k], R[k * dim + j]));
                    R2[i * dim + j] = s;
                }
            }
            double d2 = cert_res_frob(dim, R2, G, nullptr);
            if (is_fin(d2) && d2 < delta) {
                for (int i = 0; i < dim * dim; ++i) R[i] = R2[i];
                delta = d2;
            }
        }
        return is_fin(delta) && delta < 0.125;
    };

    if (!use_gru) {
        for (int i = 0; i < n * n; ++i) G[i] = {-K0[i].r, -K0[i].i};
        // Absorb rounding of 1 - K0[i, i] into eta0 so G is an exact matrix.
        double diag_err_sq = 0.0;
        for (int i = 0; i < n; ++i) {
            Iv d = pt(1.0) - pt(K0[i * n + i].r);
            double dm = mid(d);
            G[i * n + i].r = dm;
            double r = iv_rad_from(d, dm);
            diag_err_sq = add_up(diag_err_sq, mul_up(r, r));
        }
        bool ok_d = invert_and_cert(n);
        double rf = ok_d ? frob_up(n, R) : qnan();
        if (mode == 2 && (!ok_d || !(rf <= 6.5))) {
            use_gru = true;
            if (!heur_sing_vecs(K0, false, u0, v0)) return false;
        } else if (!ok_d) {
            return false;
        } else {
            C.eta0 = add_up(C.eta0, sqrt_up(diag_err_sq));
            m = n;
        }
    }

    if (use_gru) {
        m = n + 1;
        double diag_err_sq = 0.0;
        for (int i = 0; i < n; ++i) {
            for (int j = 0; j < n; ++j) {
                if (i == j) {
                    Iv d = pt(1.0) - pt(K0[i * n + i].r);
                    double dm = mid(d);
                    G[i * m + j] = {dm, -K0[i * n + i].i};
                    double r = iv_rad_from(d, dm);
                    diag_err_sq = add_up(diag_err_sq, mul_up(r, r));
                } else {
                    G[i * m + j] = {-K0[i * n + j].r, -K0[i * n + j].i};
                }
            }
            G[i * m + n] = u0[i];
            G[n * m + i] = cconj(v0[i]);
        }
        G[n * m + n] = {0.0, 0.0};
        if (!invert_and_cert(m)) return false;
        C.eta0 = add_up(C.eta0, sqrt_up(diag_err_sq));
    }

    C.grushin = use_gru;
    double R_frob = frob_up(m, R);
    C.err_R = mul_up(div_up(delta, sub_dn(1.0, delta)), R_frob);
    if (!is_fin(C.err_R)) return false;

    Cpx Ehat[n * n];
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) Ehat[i * n + j] = R[i * m + j];
    }
    double Eh_norm = cert_spec_norm_up(Ehat);
    C.E_norm = add_up(Eh_norm, C.err_R);
    if (!is_fin(C.E_norm)) return false;

    // Precompute E_hat * diag(i^b) for fast ||E_0 D(+-j h)||_2 on j = 0..Jcut.
    Cpx Ei[n * n];
    for (int i = 0; i < n; ++i) {
        for (int b = 0; b < n; ++b) Ei[i * n + b] = mul_ipow(Ehat[i * n + b], b);
    }
    double ed_add = add_up(mul_up(Eh_norm, B.sqrtN_dD), mul_up(C.err_R, B.sqrt2_up));
    C.ed_p.resize(C.Jcut + 1);
    C.ed_m.resize(C.Jcut + 1);
    for (int j = 0; j <= C.Jcut; ++j) {
        const double* d = &B.D_p[static_cast<std::size_t>(j * stride) * n];
        double sp = 0.0, sm = 0.0;
        for (int i = 0; i < n; ++i) {
            Civ vp, vm;
            eval_h_pair(d, &Ei[i * n], vp, vm);
            if (!is_valid(vp) || !is_valid(vm)) return false;
            double pr = mag(vp.re), pi = mag(vp.im);
            double mr = mag(vm.re), mi = mag(vm.im);
            sp = add_up(sp, add_up(mul_up(pr, pr), mul_up(pi, pi)));
            sm = add_up(sm, add_up(mul_up(mr, mr), mul_up(mi, mi)));
        }
        C.ed_p[j] = add_up(sqrt_up(sp), ed_add);
        C.ed_m[j] = add_up(sqrt_up(sm), ed_add);
        if (!is_fin(C.ed_p[j]) || !is_fin(C.ed_m[j])) return false;
    }

    if (use_gru) {
        Cpx wp[n], wm[n];
        for (int a = 0; a < n; ++a) {
            C.ep_hat[a] = R[a * m + n];
            Cpx row_a = R[n * m + a];
            C.em_hat[a] = cconj(row_a);
            wp[a] = mul_ipow(C.ep_hat[a], -a);  // (-i)^a * e_+[a]
            wm[a] = mul_ipow(row_a, a);         // (+i)^a * (e_-^*)[a]
        }
        C.ep_hat_norm = vec_norm_up(n, C.ep_hat);
        C.em_hat_norm = vec_norm_up(n, C.em_hat);
        C.ep_norm = add_up(C.ep_hat_norm, C.err_R);
        C.em_norm = add_up(C.em_hat_norm, C.err_R);
        C.g0 = cpt(R[n * m + n].r, R[n * m + n].i) + csym(C.err_R);

        double hp_add = add_up(mul_up(C.ep_hat_norm, B.sqrtN_dD), mul_up(C.err_R, B.sqrt2_up));
        double hm_add = add_up(mul_up(C.em_hat_norm, B.sqrtN_dD), mul_up(C.err_R, B.sqrt2_up));
        C.hp_ap.resize(C.Jcut + 1); C.hp_am.resize(C.Jcut + 1);
        C.hm_ap.resize(C.Jcut + 1); C.hm_am.resize(C.Jcut + 1);
        double shp = 0.0, shm = 0.0;
        for (int j = 0; j <= C.Js; ++j) {
            const double* d = &B.D_p[static_cast<std::size_t>(j * stride) * n];
            Civ a, b, c, e;
            eval_h_pair(d, wp, a, b);
            eval_h_pair(d, wm, c, e);
            double ap = add_up(abs_up(a), hp_add);
            double am = add_up(abs_up(b), hp_add);
            double cp = add_up(abs_up(c), hm_add);
            double cm = add_up(abs_up(e), hm_add);
            if (j <= C.Jcut) {
                C.hp_ap[j] = ap; C.hp_am[j] = am;
                C.hm_ap[j] = cp; C.hm_am[j] = cm;
            } else {
                shp = add_up(shp, add_up(mul_up(ap, ap), mul_up(am, am)));
                shm = add_up(shm, add_up(mul_up(cp, cp), mul_up(cm, cm)));
            }
        }
        double fac_hi = div_up(h, two_pi_lo());
        C.hp_hi_l2 = sqrt_up(mul_up(fac_hi, shp));
        C.hm_hi_l2 = sqrt_up(mul_up(fac_hi, shm));
        if (!is_fin(C.hp_hi_l2) || !is_fin(C.hm_hi_l2) || !is_valid(C.g0)) return false;
    }

    // Assemble 1st-order derivative matrices K_k (|j| <= Jlin) and K_L, K_d (|j| <= Jlin_ld)
    // and certify ||E_0 K_a||_2 (and, for Grushin, g_a, ||E_0 K_a e_{+,0}||_2, ||e_{-,0}^* K_a||_2).
    Cpx Ka[n * n];
    for (int q = 0; q < 3; ++q) {
        double eta_a = qnan();
        int Jq = (q == 0) ? C.Jlin : C.Jlin_ld;
        if (!assemble_mat_from_m(B, stride, Jq, C.map[q].data(), C.mam[q].data(), Ka, eta_a)) {
            return false;
        }
        double kf = frob_up(n, Ka);
        double ekf = cert_mul_frob(Ehat, Ka);
        double err_kf = mul_up(C.err_R, kf);
        C.ek_norm[q] = add_up(ekf, add_up(err_kf, mul_up(C.E_norm, eta_a)));
        if (!is_fin(C.ek_norm[q])) return false;
        if (use_gru) {
            Civ wa[n];
            for (int i = 0; i < n; ++i) {
                double rn = 0.0, rh = 0.0, in = 0.0, ih = 0.0;
                for (int k = 0; k < n; ++k) {
                    Cpx a = Ka[i * n + k], b = C.ep_hat[k];
                    fma_pt_fin(rn, rh, a.r, b.r);
                    fma_pt_fin(rn, rh, -a.i, b.i);
                    fma_pt_fin(in, ih, a.r, b.i);
                    fma_pt_fin(in, ih, a.i, b.r);
                }
                wa[i] = Civ{make(-rn, rh), make(-in, ih)};
                if (!is_valid(wa[i])) return false;
            }
            Civ ga = cpt(0.0);
            for (int i = 0; i < n; ++i) {
                Cpx row_i = R[n * m + i];  // (e_{-,hat}^*)[i]
                ga = ga + cpt(row_i.r, row_i.i) * wa[i];
            }
            double g_err = add_up(mul_up(err_kf, add_up(C.em_hat_norm, C.ep_norm)),
                                  mul_up(eta_a, mul_up(C.em_norm, C.ep_norm)));
            C.g_a[q] = ga + csym(g_err);

            double epsq = 0.0;
            for (int i = 0; i < n; ++i) {
                double rn = 0.0, rh = 0.0, in = 0.0, ih = 0.0;
                for (int k = 0; k < n; ++k) {
                    Cpx a = Ehat[i * n + k];
                    mul_add_s_fin(rn, rh, wa[k].re, a.r);
                    mul_add_s_fin(rn, rh, wa[k].im, -a.i);
                    mul_add_s_fin(in, ih, wa[k].im, a.r);
                    mul_add_s_fin(in, ih, wa[k].re, a.i);
                }
                Iv zr = make(-rn, rh), zi = make(-in, ih);
                if (!is_valid(zr) || !is_valid(zi)) return false;
                double mr = mag(zr), mi = mag(zi);
                epsq = add_up(epsq, add_up(mul_up(mr, mr), mul_up(mi, mi)));
            }
            C.ep_a[q] = add_up(sqrt_up(epsq),
                               add_up(mul_up(err_kf, add_up(Eh_norm, C.ep_norm)),
                                      mul_up(C.E_norm, mul_up(eta_a, C.ep_norm))));

            double emsq = 0.0;
            for (int j = 0; j < n; ++j) {
                double rn = 0.0, rh = 0.0, in = 0.0, ih = 0.0;
                for (int i = 0; i < n; ++i) {
                    Cpx a = R[n * m + i], b = Ka[i * n + j];
                    fma_pt_fin(rn, rh, a.r, b.r);
                    fma_pt_fin(rn, rh, -a.i, b.i);
                    fma_pt_fin(in, ih, a.r, b.i);
                    fma_pt_fin(in, ih, a.i, b.r);
                }
                Iv zr = make(-rn, rh), zi = make(-in, ih);
                if (!is_valid(zr) || !is_valid(zi)) return false;
                double mr = mag(zr), mi = mag(zi);
                emsq = add_up(emsq, add_up(mul_up(mr, mr), mul_up(mi, mi)));
            }
            C.em_a[q] = add_up(sqrt_up(emsq),
                               add_up(err_kf, mul_up(eta_a, C.em_norm)));
            if (!is_valid(C.g_a[q]) || !is_fin(C.ep_a[q]) || !is_fin(C.em_a[q])) return false;
        }
    }
    C.ok = is_fin(C.eta0);
    return C.ok;
}

// Certified ||Q_N K(P) v||_2 (or K^* if is_adj) for ||v - v_hat||_2 <= v_err,
// using N2 = 120 middle block + r_{N2} on [-X_2, X_2] + H^2 tail on |xi| >= X_2.
double vec_tail_N2(const Basis& B, const Cpx* v_hat, double v_hat_norm,
                   double v_err, const ParamBox& P, double al, int stride,
                   const BoxEnv& env, bool is_adj) noexcept {
    if (!env.ok || env.stride != stride || !P.ok) return qnan();
    constexpr int n = N_B;
    const int Js = J_B / stride;
    const double h = static_cast<double>(stride) * H0;
    Cpx w[n];
    for (int a = 0; a < n; ++a) w[a] = mul_ipow(v_hat[a], -a);

    // 1. Evaluate h_hat(+-k * H0) = D_hat(+-k * H0)^* v_hat for k = 0..J_B+2.
    double h_add = mul_up(v_hat_norm, B.sqrtN_dD);
    double hap[J_COLS], ham[J_COLS];
    Civ hcp_s[J_B + 1], hcm_s[J_B + 1];
    for (int k = 0; k < J_COLS; ++k) {
        Civ hp, hm;
        eval_h_pair(&B.D_p[static_cast<std::size_t>(k) * n], w, hp, hm);
        if (!is_valid(hp) || !is_valid(hm)) return qnan();
        hap[k] = add_up(abs_up(hp), h_add);
        ham[k] = add_up(abs_up(hm), h_add);
        if (k <= J_B && (k % stride == 0)) {
            int j = k / stride;
            hcp_s[j] = hp;
            hcm_s[j] = hm;
        }
    }

    // 2. Middle block ||(P_{N2} - P_N) K v_hat||_2 via trapezoidal rule.
    double rnlo[NMID] = {}, rhi[NMID] = {}, inlo[NMID] = {}, ihi[NMID] = {};
    double sum_abs_m = 0.0;
    Iv ch_ka = nan_iv(), sh_ka = nan_iv();
    if (!P.scaled) {
        Iv ka = P.k * al;
        ch_ka = iv_cosh(ka);
        sh_ka = iv_sinh(ka);
        if (!is_valid(ch_ka) || !is_valid(sh_ka)) return qnan();
    }
    for (int j = 0; j <= Js; ++j) {
        double xi = static_cast<double>(j) * h;
        Civ mp, mm;
        if (!P.scaled && !(P.k.hi <= 1.0 && P.k.lo < P.k.hi &&
                           mul_up(P.k.hi, hypot_up(al, xi)) <= 4.0)) {
            Iv sy, cy;
            iv_sincos(P.k * xi, sy, cy);
            Iv br = 2.0 * (ch_ka * cy) - 2.0;
            Iv bi = (-2.0) * (sh_ka * sy);
            Civ Np = Civ{br, bi} - P.d;
            Civ Dp = sqr(P.L - Civ{pt(-al), pt(xi)}) - P.b_inv * Np;
            mp = Np / Dp;
            if (j > 0) {
                Civ Nm = Civ{br, -bi} - P.d;
                Civ Dm = sqr(P.L - Civ{pt(-al), pt(-xi)}) - P.b_inv * Nm;
                mm = Nm / Dm;
            }
        } else {
            mp = eval_m_civ(P, pt(al), pt(xi));
            if (j > 0) mm = eval_m_civ(P, pt(al), pt(-xi));
        }
        if (!is_valid(mp)) return qnan();
        if (is_adj) mp = conj(mp);
        sum_abs_m = add_up(sum_abs_m, abs_up(mp));
        Civ fp = mp * hcp_s[j];
        Civ wev, wod;
        if (j == 0) {
            wev = fp;
            wod = cpt(0.0);
        } else {
            if (!is_valid(mm)) return qnan();
            if (is_adj) mm = conj(mm);
            sum_abs_m = add_up(sum_abs_m, abs_up(mm));
            Civ fm = mm * hcm_s[j];
            wev = fp + fm;
            wod = fp - fm;
        }
        const double* dm = &B.D_m[static_cast<std::size_t>(j * stride) * NMID];
        // Note N_B = 36 is even, so (N_B + b) has the same parity as b.
        // The factor i^{N_B + b} has modulus 1 and does not affect ||.||_2!
        for (int b = 0; b < NMID; b += 2) {
            double d0 = dm[b], d1 = dm[b + 1];
            mul_add_s_fin(rnlo[b], rhi[b], wev.re, d0);
            mul_add_s_fin(inlo[b], ihi[b], wev.im, d0);
            mul_add_s_fin(rnlo[b + 1], rhi[b + 1], wod.re, d1);
            mul_add_s_fin(inlo[b + 1], ihi[b + 1], wod.im, d1);
        }
    }
    double fac_hi = div_up(h, two_pi_lo());
    double mid_sq = 0.0;
    for (int b = 0; b < NMID; ++b) {
        Iv vr = make(-rnlo[b], rhi[b]), vi = make(-inlo[b], ihi[b]);
        if (!is_valid(vr) || !is_valid(vi)) return qnan();
        double mr = mag(vr), mi = mag(vi);
        mid_sq = add_up(mid_sq, add_up(mul_up(mr, mr), mul_up(mi, mi)));
    }
    double mid_norm = mul_up(fac_hi, sqrt_up(mid_sq));
    double mid_d_err = mul_up(fac_hi, mul_up(sum_abs_m, mul_up(B.d_mid_pair_err, v_hat_norm)));
    mid_norm = add_up(mid_norm, add_up(mid_d_err,
                      mul_up(add_up(env.eta_contour, env.eta_tail_mid), v_hat_norm)));

    // 3. 4-pt Lagrange bound on |h_hat(xi)| for each cell [k*H0, (k+1)*H0].
    //    36 * H0^4 = 36 * 2^-24.
    double lag_err = mul_up(mul_up(36.0, 0x1p-24), v_hat_norm);
    auto h_cell_up = [&](int k, int sgn) noexcept -> double {
        auto at = [&](int idx) noexcept -> double {
            int s = sgn * idx;
            return (s >= 0) ? hap[s] : ham[-s];
        };
        double mx = dmax(dmax(at(k - 1), at(k)), dmax(at(k + 1), at(k + 2)));
        return add_up(mul_up(1.25, mx), lag_err);
    };

    // cp_lo on [-X_2, X_2] (group in blocks of 8 cells for |xi| >= 2, 2 cells for |xi| < 2)
    double lo_acc = 0.0;
    for (int k0 = 0; k0 < J_R; ) {
        int blk = (k0 < 128) ? 2 : 8;
        int k1 = std::min(J_R, k0 + blk);
        double a = k0 * H0, b = k1 * H0;
        for (int sgn : {+1, -1}) {
            double xa = (sgn > 0) ? a : -b;
            double xb = (sgn > 0) ? b : -a;
            double mu = eval_m_abs_up(P, pt(al), Iv{xa, xb});
            if (!is_fin(mu)) {
                mu = 0.0;
                if (!scan_sup_m(P, pt(al), xa, xb, mu, 0, 6, 4096.0)) return qnan();
            }
            double sh = 0.0;
            for (int k = k0; k < k1; ++k) {
                sh = add_up(sh, mul_up(B.sqrt_rN2[k], h_cell_up(k, sgn)));
            }
            lo_acc = add_up(lo_acc, mul_up(mu, sh));
        }
        k0 = k1;
    }
    double cp_lo = mul_up(div_up(H0, two_pi_lo()), lo_acc);

    // cp_hi on |xi| >= X_2 (group in blocks of 16 cells = 0.25 for |m|)
    double g0sq = 0.0, g1sq = 0.0, g2sq = 0.0;
    for (int k0 = J_R; k0 < J_B; k0 += 16) {
        int k1 = k0 + 16;
        double a = k0 * H0, b = k1 * H0;
        double b2 = mul_up(b, b), b4 = mul_up(b2, b2);
        for (int sgn : {+1, -1}) {
            double xa = (sgn > 0) ? a : -b;
            double xb = (sgn > 0) ? b : -a;
            double mu = eval_m_abs_up(P, pt(al), Iv{xa, xb});
            if (!P.scaled) {
                double r = eval_m_un_rough(P, pt(al), xa, xb);
                if (is_fin(r) && (!is_fin(mu) || r < mu)) mu = r;
            }
            if (!is_fin(mu)) {
                mu = 0.0;
                if (!scan_sup_m(P, pt(al), xa, xb, mu, 0, 5, 1024.0)) return qnan();
            }
            double hsq = 0.0;
            for (int k = k0; k < k1; ++k) {
                double hc = h_cell_up(k, sgn);
                hsq = add_up(hsq, mul_up(hc, hc));
            }
            double term = mul_up(mul_up(mu, mu), hsq);
            g0sq = add_up(g0sq, term);
            g1sq = add_up(g1sq, mul_up(b2, term));
            g2sq = add_up(g2sq, mul_up(b4, term));
        }
    }
    double f0 = div_up(H0, two_pi_lo());
    double tail_h = mul_up(B.tau_cont_sum, mul_up(v_hat_norm, v_hat_norm));
    double c0 = env.sup_hi_xq, c1 = div_up(env.c_tail, X_Q), c2 = env.c_tail;
    double g0 = sqrt_up(add_up(mul_up(f0, g0sq), mul_up(mul_up(c0, c0), tail_h)));
    double g1 = sqrt_up(add_up(mul_up(f0, g1sq), mul_up(mul_up(c1, c1), tail_h)));
    double g2 = sqrt_up(add_up(mul_up(f0, g2sq), mul_up(mul_up(c2, c2), tail_h)));
    double cp_hi = div_up(mul_up(4.0, add_up(add_up(g0, g1), g2)),
                          static_cast<double>((N2_B + 1) * (N2_B + 2)));

    double v_tail = hypot_up(mid_norm, add_up(cp_lo, cp_hi));
    double total = add_up(v_tail, mul_up(env.eps, v_err));
    // Also never worse than the crude bound eps * (v_hat_norm + v_err).
    double crude = mul_up(env.eps, add_up(v_hat_norm, v_err));
    return is_fin(total) ? dmin(total, crude) : crude;
}

// Compute perturbation of Cert C over box P using 1st-order K_k, K_L, K_d + 2nd-order r_2.
struct PertRes {
    bool ok = false;
    double rho_E = qnan();
    double rho_W = qnan();
    double mu_W = qnan();
    Civ gP = nan_civ();      // Grushin: encloses g_0 + g_k*dk + g_L*dL + g_d*dd
    double gP_rad = qnan();  // extra disk radius around g_0 + g_k*dk + g_L*dL + g_d*dd
    double ep_err = qnan();  // ||e_+' - e_{+,0}||_2
    double em_err = qnan();  // ||e_-' - e_{-,0}||_2
};

// Fast upper bound on sup_{|xi| in [a, b]} |m(P, xi) - m(P0, xi) - lin_ex(xi)| (unscaled),
// plus |dL * m_L(P0) + dd * m_d(P0)| when drop_ld is true (|j| > Jlin_ld).
double eval_r2_un_hi(const ParamBox& P, const ParamBox& P0, double al,
                     double a, double b, double dk_m, double dL_m, double dd_m,
                     double ch_hi, double b0p_m, double rb_up, double db_m,
                     bool drop_ld) noexcept {
    double ap = hypot_up(al, b);
    double Bmax = add_up(mul_up(2.0, ch_hi), 2.0);
    double N0max = add_up(Bmax, abs_up(P0.d));
    double Nmax = add_up(Bmax, abs_up(P.d));
    double y0 = sub_dn(a, mag(P0.L.im));
    double y1 = sub_dn(a, mag(P.L.im));
    if (!(y0 > 0.0 && y1 > 0.0)) return qnan();
    double b0h = P0.b_inv.hi;
    double D0_dn = sub_dn(mul_dn(y0, y0), mul_up(b0h, N0max));
    double D1_dn = sub_dn(mul_dn(y1, y1), mul_up(P.b_inv.hi, Nmax));
    if (!(D0_dn > 0.0 && D1_dn > 0.0)) return qnan();
    double m0_up = div_up(N0max, D0_dn);
    double B1_up = mul_up(2.0, mul_up(ap, ch_hi));
    double rB_up = mul_up(mul_up(dk_m, dk_m), mul_up(mul_up(ap, ap), ch_hi));
    double dN1_up = add_up(mul_up(dk_m, B1_up), dd_m);
    double dN_up = add_up(dN1_up, rB_up);
    double dD1_up = add_up(add_up(mul_up(dk_m, add_up(mul_up(b0p_m, N0max), mul_up(b0h, B1_up))),
                                  mul_up(dL_m, mul_up(2.0, add_up(abs_up(P0.L), ap)))),
                           mul_up(dd_m, b0h));
    double rD_up = add_up(add_up(mul_up(dL_m, dL_m), mul_up(rb_up, N0max)),
                          add_up(mul_up(db_m, dN_up), mul_up(b0h, rB_up)));
    double dD_up = add_up(dD1_up, rD_up);
    double lin_up = div_up(add_up(dN1_up, mul_up(m0_up, dD1_up)), D0_dn);
    double r2 = div_up(add_up(add_up(rB_up, mul_up(m0_up, rD_up)), mul_up(lin_up, dD_up)), D1_dn);
    if (!drop_ld) return r2;
    double ld_num = add_up(
        mul_up(dL_m, mul_up(m0_up, mul_up(2.0, add_up(abs_up(P0.L), ap)))),
        mul_up(dd_m, add_up(1.0, mul_up(m0_up, b0h))));
    return add_up(r2, div_up(ld_num, D0_dn));
}

PertRes eval_pert(const Basis& B, const Cert& C, const ParamBox& P,
                  const BoxEnv& env, bool /*need_g_civ*/) noexcept {
    PertRes R;
    if (!C.ok || !env.ok || !P.ok || P.scaled != C.P0.scaled || env.stride != C.stride) return R;
    int si = stride_idx(C.stride);
    double h = static_cast<double>(C.stride) * H0;
    double fac_hi = div_up(h, two_pi_lo());
    double one_ch = add_up(1.0, B.c_h[si]);
    double sq_ch = sqrt_up(one_ch);

    const ParamBox& P0 = C.P0;
    Iv dk = P.k - P0.k;
    Civ dL = P.L - P0.L;
    Civ dd = P.d - P0.d;
    double dk_m = mag(dk), dL_m = abs_up(dL), dd_m = abs_up(dd);
    double dk_sq = mul_up(dk_m, dk_m);

    double rho_lin = add_up(add_up(mul_up(dk_m, C.ek_norm[0]),
                                   mul_up(dL_m, C.ek_norm[1])),
                            mul_up(dd_m, C.ek_norm[2]));
    double rm_lin = add_up(add_up(mul_up(dk_m, C.max_rm[0]),
                                  mul_up(dL_m, C.max_rm[1])),
                           mul_up(dd_m, C.max_rm[2]));
    double rm_tot = add_up(C.max_rm0, rm_lin);
    double eta_rem = add_up(add_up(env.eta_quad, C.eta0), mul_up(rm_tot, one_ch));
    double rho_base = add_up(rho_lin, mul_up(C.E_norm, eta_rem));
    if (!(rho_base < 1.0)) return R;

    Iv k_hull = hull(P.k, P0.k);
    double ch_hi = 0.0, rb_up = 0.0, b0p_m = 0.0, db_m = 0.0;
    Iv db_un = pt(0.0);
    RJ2 sc_jb{}, sc2_jb{}, sig2_jb{}, s2k2_jb{};
    Iv r_sc = pt(0.0), r_s2k2 = pt(0.0), ds2k2 = pt(0.0), dsc = pt(0.0), dk2 = pt(0.0);
    if (!P.scaled) {
        Iv chv = iv_cosh(pt(mul_up(C.al, k_hull.hi)));
        if (!is_valid(chv)) return R;
        ch_hi = chv.hi;
        b0p_m = mag(C.b0p);
        db_un = P.b_inv - P0.b_inv;
        db_m = mag(db_un);
        if (dk_m > 0.0) {
            Iv thl, s2l;
            iv_tanh_sech2(pt(k_hull.lo), thl, s2l);
            Iv cothl = 1.0 / thl;
            Iv b_lo = 1.0 / sqr(iv_sinh(pt(k_hull.lo)));
            Iv b2_bd = b_lo * (3.0 * sqr(cothl) - 1.0);
            if (!is_valid(b2_bd)) return R;
            rb_up = mul_up(dk_sq, b2_bd.hi);
        }
    } else {
        ds2k2 = P.sc2 * P.k2 - C.s2k2_0;
        dsc = P.sc - C.sc0;
        dk2 = P.k2 - P0.k2;
        if (dk_m > 0.0) {
            RJ2 kjb = rj_var(k_hull);
            sc_jb = sinhc_j2(k_hull); sc2_jb = sc_jb * sc_jb;
            sig2_jb = sigma2_j2(k_hull); s2k2_jb = sc2_jb * (kjb * kjb);
            r_sc = sym(mul_up(dk_sq, mag(sc_jb.c2)));
            r_s2k2 = sym(mul_up(dk_sq, mag(s2k2_jb.c2)));
        }
    }

    auto lin_ex_up = [&](int j, int s) noexcept -> double {
        Cpx ck = (s == 0) ? C.map[0][j] : C.mam[0][j];
        Cpx cL = (s == 0) ? C.map[1][j] : C.mam[1][j];
        Cpx cd = (s == 0) ? C.map[2][j] : C.mam[2][j];
        double l0 = add_up(add_up(mul_up(dk_m, hypot_up(ck.r, ck.i)),
                                  mul_up(dL_m, hypot_up(cL.r, cL.i))),
                           mul_up(dd_m, hypot_up(cd.r, cd.i)));
        return add_up(l0, rm_lin);
    };

    double sum_ed = 0.0, sum_ed2 = 0.0, sup_lo = 0.0;
    double sum_em = 0.0, sum_em2 = 0.0, sum_ep = 0.0, dg_abs = 0.0;
    const Civ dL_sq = sqr(dL);
    const Civ sc_rD_c = P.scaled
        ? (sqr(dk) * sqr(P0.L) + dk2 * (dL * (P.L + P0.L)) + P0.k2 * dL_sq)
        : cpt(0.0);
    const Civ sc_rN_c = P.scaled ? (-(r_s2k2 * P0.d + ds2k2 * dd)) : cpt(0.0);
    const Iv rb_iv = sym(rb_up);

    for (int j = 0; j <= C.Jcut; ++j) {
        double xip = static_cast<double>(j) * h;
        double rBu_j = 0.0;
        bool sc_lin_ok = false;
        Civ rNa = cpt(0.0), rDa = cpt(0.0);
        if (!P.scaled) {
            if (dk_m > 0.0) {
                double ap2 = add_up(mul_up(C.al, C.al), mul_up(xip, xip));
                rBu_j = mul_up(dk_sq, mul_up(ap2, ch_hi));
            }
        } else if (j <= C.Jlin && abs_up(k_hull * Civ{pt(-C.al), pt(xip)}) <= 4.0) {
            sc_lin_ok = true;
            if (dk_m > 0.0) {
                Civ pp{pt(-C.al), pt(xip)};
                Civ p2 = sqr(pp), p4 = sqr(p2);
                CJ2 p4chb = chi4_j2(k_hull, pp) * p4;
                CJ2 Nab = sc2_jb * p2 + cj_from_r(s2k2_jb) * p4chb;
                CJ2 Dab = sig2_jb * p2 - p4chb;
                rNa = csym(mul_up(dk_sq, abs_up(Nab.c2)));
                rDa = csym(mul_up(dk_sq, abs_up(Dab.c2)));
            }
        }
        int ns = (j == 0) ? 1 : 2;
        for (int s = 0; s < ns; ++s) {
            double xi = (s == 0) ? xip : -xip;
            Cpx m0 = (s == 0) ? C.m0p[j] : C.m0m[j];
            double ru = 0.0;
            if (!P.scaled) {
                const LinPt& lp = (s == 0) ? C.lp_p[j] : C.lp_m[j];
                Iv b0 = P0.b_inv;
                Civ rB = csym(rBu_j);
                Civ dN = dk * lp.dN_k - dd + rB;
                Civ dD1 = dk * lp.dD_k + dL * lp.dD_L + dd * b0;
                Civ rD = dL_sq - rb_iv * lp.N0 - db_un * dN - b0 * rB;
                Civ dD = dD1 + rD;
                double dn = abs_dn(lp.D0 + dD);
                if (!(dn > 0.0)) return R;
                double m_up = add_up(hypot_up(m0.r, m0.i), C.max_rm0);
                double lu = lin_ex_up(j, s);
                ru = div_up(add_up(add_up(rBu_j, mul_up(m_up, abs_up(rD))),
                                   mul_up(lu, abs_up(dD))), dn);
                if (!is_fin(ru)) return R;
            } else if (sc_lin_ok) {
                const LinPt& lp = (s == 0) ? C.lp_p[j] : C.lp_m[j];
                Civ p{pt(-C.al), pt(xi)};
                Civ rN = rNa + sc_rN_c;
                Civ rD = rDa - (2.0 * r_sc) * (P0.L * p) - (2.0 * dsc) * (dL * p) + sc_rD_c;
                Civ dD = dk * lp.dD_k + dL * lp.dD_L + dd + rD;
                double dn = abs_dn(lp.D0 + dD);
                if (!(dn > 0.0)) return R;
                double m_up = add_up(hypot_up(m0.r, m0.i), C.max_rm0);
                double lu = lin_ex_up(j, s);
                ru = div_up(add_up(add_up(abs_up(rN), mul_up(m_up, abs_up(rD))),
                                   mul_up(lu, abs_up(dD))), dn);
                if (!is_fin(ru)) return R;
            } else {
                double du = 0.0;
                if (!eval_dm_pt(P, P0, C.al, xi, m0.r, m0.i, du, nullptr)) return R;
                ru = (j <= C.Jlin) ? add_up(du, lin_ex_up(j, s)) : du;
                if (!is_fin(ru)) return R;
            }
            sup_lo = dmax(sup_lo, ru);
            double ed = (s == 0) ? C.ed_p[j] : C.ed_m[j];
            double ru_ed = mul_up(ru, ed);
            sum_ed = add_up(sum_ed, ru_ed);
            sum_ed2 = add_up(sum_ed2, mul_up(ru_ed, ru_ed));
            if (C.grushin) {
                double hpa = (s == 0) ? C.hp_ap[j] : C.hp_am[j];
                double hma = (s == 0) ? C.hm_ap[j] : C.hm_am[j];
                double ru_hm = mul_up(ru, hma);
                sum_em = add_up(sum_em, ru_hm);
                sum_em2 = add_up(sum_em2, mul_up(ru_hm, ru_hm));
                sum_ep = add_up(sum_ep, mul_up(ru_ed, hpa));
                dg_abs = add_up(dg_abs, mul_up(ru_hm, hpa));
            }
        }
    }
    double ed_l1 = mul_up(fac_hi, mul_up(sum_ed, B.sqrt2_up));
    double ed_l2 = mul_up(sqrt_up(mul_up(fac_hi, sum_ed2)), sq_ch);
    double ed_lo = dmin(dmin(ed_l1, ed_l2), mul_up(C.E_norm, mul_up(sup_lo, one_ch)));
    double rho_lo = add_up(rho_base, ed_lo);
    if (!(rho_lo < 1.0)) return R;
    double e_ch = mul_up(C.E_norm, one_ch);

    // High part |j| in (Jcut, Js]: sup |r_j(+-j h)|.
    double sup_hi = 0.0;
    if (!P.scaled) {
        int blk = std::max(1, static_cast<int>(2.0 / h));
        for (int j0 = C.Jcut + 1; j0 <= C.Js; j0 += blk) {
            int j1 = std::min(C.Js, j0 + blk - 1);
            double a = j0 * h, b = j1 * h;
            double ru = eval_r2_un_hi(P, P0, C.al, a, b, dk_m, dL_m, dd_m,
                                      ch_hi, b0p_m, rb_up, db_m, j1 > C.Jlin_ld);
            if (is_fin(ru) && (ru <= 0.0625 || a >= 16.0)) {
                sup_hi = dmax(sup_hi, ru);
                if (!(add_up(rho_lo, mul_up(e_ch, sup_hi)) < 1.0)) return R;
            } else {
                Iv b0 = P0.b_inv;
                for (int j = j0; j <= j1; ++j) {
                    double xip = static_cast<double>(j) * h;
                    double rBu = (dk_m > 0.0)
                        ? mul_up(dk_sq, mul_up(add_up(mul_up(C.al, C.al), mul_up(xip, xip)), ch_hi))
                        : 0.0;
                    Civ rB = csym(rBu);
                    for (int s = 0; s < 2; ++s) {
                        double xi = (s == 0) ? xip : -xip;
                        Civ p{pt(-C.al), pt(xi)};
                        Civ B0 = 2.0 * civ_cosh(P0.k * p) - 2.0;
                        Civ B1 = (dk_m > 0.0) ? (2.0 * (p * civ_sinh(P0.k * p))) : cpt(0.0);
                        Civ N0 = B0 - P0.d;
                        Civ D0 = sqr(P0.L - p) - b0 * N0;
                        Civ dDk = (dk_m > 0.0) ? -(C.b0p * N0 + b0 * B1) : cpt(0.0);
                        Civ dN = dk * B1 - dd + rB;
                        Civ dD1 = dk * dDk + dL * (2.0 * (P0.L - p)) + dd * b0;
                        Civ rD = dL_sq - rb_iv * N0 - db_un * dN - b0 * rB;
                        Civ dD = dD1 + rD;
                        double dn = abs_dn(D0 + dD);
                        if (!(dn > 0.0)) return R;
                        Cpx m0 = (s == 0) ? C.m0p[j] : C.m0m[j];
                        double m_up = add_up(hypot_up(m0.r, m0.i), C.max_rm0);
                        double rj = div_up(add_up(add_up(rBu, mul_up(m_up, abs_up(rD))),
                                                  mul_up(lin_ex_up(j, s), abs_up(dD))), dn);
                        if (j > C.Jlin_ld) {
                            Cpx cL = (s == 0) ? C.map[1][j] : C.mam[1][j];
                            Cpx cd = (s == 0) ? C.map[2][j] : C.mam[2][j];
                            double ld_u = add_up(
                                mul_up(dL_m, add_up(hypot_up(cL.r, cL.i), C.max_rm[1])),
                                mul_up(dd_m, add_up(hypot_up(cd.r, cd.i), C.max_rm[2])));
                            rj = add_up(rj, ld_u);
                        }
                        if (!is_fin(rj)) return R;
                        sup_hi = dmax(sup_hi, rj);
                        if (!(add_up(rho_lo, mul_up(e_ch, sup_hi)) < 1.0)) return R;
                    }
                }
            }
        }
    } else {
        // Scaled: Jlin <= Jcut, so m_a = 0 on |j| > Jcut. Use fast unscaled block bound
        // only when k.lo * a >= 4 (no p^2 - b*B cancellation), else pointwise eval_dm_pt.
        ParamBox Pu, Pu0;
        bool have_pu = false;
        if (P.k.lo > 0.0 && P0.k.lo > 0.0) {
            Pu = ParamBox::make_box(false, P.k, (P.k2 / P.sc) * P.L, sqr(P.k2) * P.d);
            Pu0 = ParamBox::make_box(false, P0.k, (P0.k2 / P0.sc) * P0.L, sqr(P0.k2) * P0.d);
            have_pu = Pu.ok && Pu0.ok;
        }
        int blk = std::max(1, static_cast<int>(2.0 / h));
        for (int j0 = C.Jcut + 1; j0 <= C.Js; j0 += blk) {
            int j1 = std::min(C.Js, j0 + blk - 1);
            double a = j0 * h, b = j1 * h;
            double ru = qnan();
            if (have_pu && mul_dn(P.k.lo, a) >= 4.0) {
                ru = eval_dm_un_hi(Pu, Pu0, C.al, Iv{a, b});
            }
            if (is_fin(ru) && (ru <= 0.0625 || a >= 16.0)) {
                sup_hi = dmax(sup_hi, ru);
                if (!(add_up(rho_lo, mul_up(e_ch, sup_hi)) < 1.0)) return R;
            } else {
                for (int j = j0; j <= j1; ++j) {
                    double du1 = 0.0, du2 = 0.0;
                    if (!eval_dm_pt(P, P0, C.al, j * h, C.m0p[j].r, C.m0p[j].i, du1, nullptr)) return R;
                    if (!eval_dm_pt(P, P0, C.al, -(j * h), C.m0m[j].r, C.m0m[j].i, du2, nullptr)) return R;
                    sup_hi = dmax(sup_hi, dmax(du1, du2));
                    if (!(add_up(rho_lo, mul_up(e_ch, sup_hi)) < 1.0)) return R;
                }
            }
        }
    }

    double ed_hi = mul_up(C.E_norm, mul_up(sup_hi, one_ch));
    R.rho_E = add_up(add_up(rho_base, ed_lo), ed_hi);
    if (!(R.rho_E < 1.0)) return R;
    double inv_E = div_up(1.0, sub_dn(1.0, R.rho_E));
    double Ep_norm = mul_up(C.E_norm, inv_E);
    R.rho_W = add_up(env.eps, mul_up(mul_up(env.eps, env.eps), Ep_norm));
    if (!(R.rho_W < 1.0)) return R;
    R.mu_W = div_up(1.0, sub_dn(1.0, R.rho_W));

    if (C.grushin) {
        double em_lin = add_up(add_up(mul_up(dk_m, C.em_a[0]),
                                      mul_up(dL_m, C.em_a[1])),
                               mul_up(dd_m, C.em_a[2]));
        double ep_lin = add_up(add_up(mul_up(dk_m, C.ep_a[0]),
                                      mul_up(dL_m, C.ep_a[1])),
                               mul_up(dd_m, C.ep_a[2]));
        double em_lo = dmin(mul_up(fac_hi, mul_up(sum_em, B.sqrt2_up)),
                            mul_up(sqrt_up(mul_up(fac_hi, sum_em2)), sq_ch));
        double v_em = add_up(add_up(em_lin, em_lo),
                             add_up(mul_up(sup_hi, mul_up(sq_ch, C.hm_hi_l2)),
                                    mul_up(eta_rem, C.em_norm)));
        double v_ep = add_up(add_up(ep_lin, mul_up(fac_hi, sum_ep)),
                             add_up(mul_up(C.E_norm, mul_up(sup_hi, mul_up(sq_ch, C.hp_hi_l2))),
                                    mul_up(C.E_norm, mul_up(eta_rem, C.ep_norm))));
        double dg_hi = add_up(mul_up(sup_hi, mul_up(C.hm_hi_l2, C.hp_hi_l2)),
                              mul_up(eta_rem, mul_up(C.em_norm, C.ep_norm)));
        double dg_q = mul_up(mul_up(v_em, v_ep), inv_E);
        R.gP = C.g0 + C.g_a[0] * dk + C.g_a[1] * dL + C.g_a[2] * dd;
        R.gP_rad = add_up(mul_up(fac_hi, dg_abs), add_up(dg_hi, dg_q));
        R.ep_err = mul_up(v_ep, inv_E);
        R.em_err = mul_up(mul_up(v_em, C.E_norm), inv_E);
        if (!is_valid(R.gP) || !is_fin(R.gP_rad) || !is_fin(R.ep_err) || !is_fin(R.em_err)) {
            return R;
        }
    }
    R.ok = true;
    return R;
}

// ============================================================================
// 5. Parallel deterministic task runner
// ============================================================================

template <typename Fn>
bool run_parallel(int n_tasks, int n_threads, Fn&& fn, std::string& err_out) {
    if (n_tasks <= 0) return true;
    int nt = std::max(1, std::min(n_threads, n_tasks));
    std::atomic<int> next_idx{0};
    std::atomic<bool> any_fail{false};
    std::vector<std::string> errs(n_tasks);
    auto worker = [&]() {
        if (!iv::set_round_up_and_check()) {
            any_fail.store(true);
            return;
        }
        while (!any_fail.load(std::memory_order_relaxed)) {
            int i = next_idx.fetch_add(1, std::memory_order_relaxed);
            if (i >= n_tasks) break;
            if (!fn(i, any_fail, errs[i])) {
                any_fail.store(true);
                break;
            }
        }
    };
    if (nt == 1) {
        worker();
    } else {
        std::vector<std::thread> pool;
        pool.reserve(nt);
        for (int t = 0; t < nt; ++t) pool.emplace_back(worker);
        for (auto& th : pool) th.join();
    }
    if (any_fail.load()) {
        for (const auto& e : errs) {
            if (!e.empty()) { err_out = e; return false; }
        }
        err_out = "worker failed (rounding check or aborted)";
        return false;
    }
    return true;
}

// ============================================================================
// 6. Part A0: |m_sc| < 1 on [0, 3/8] x [0, 16] x [4, 40] x [-5, 5]
// ============================================================================

bool a0_rec(double k0, double k1, double d0, double d1,
            double w0, double w1, double x0, double x1,
            int depth, std::atomic<bool>& stop, std::string& out,
            std::string& err) {
    if (stop.load(std::memory_order_relaxed)) return false;
    ParamBox P = ParamBox::make_box(true, Iv{k0, k1}, Civ{pt(0.0), Iv{w0, w1}},
                                    cfrom_re(Iv{d0, d1}));
    double u = eval_m_abs_up(P, pt(1.0), Iv{x0, x1});
    if (is_fin(u) && u < 1.0) {
        out += "A0 " + fmt_hex(k0) + " " + fmt_hex(k1) + " " +
               fmt_hex(d0) + " " + fmt_hex(d1) + " " +
               fmt_hex(w0) + " " + fmt_hex(w1) + " " +
               fmt_hex(x0) + " " + fmt_hex(x1) + " " + fmt_hex(u) + "\n";
        return true;
    }
    if (depth >= 40) {
        err = "A0 max depth at k=" + fmt_hex(k0) + " d=" + fmt_hex(d0) +
              " w=" + fmt_hex(w0) + " xi=" + fmt_hex(x0) + " u=" + fmt_hex(u);
        return false;
    }
    // Normalized widths (xi is most sensitive, then w, d, k).
    double s[4] = {
        (k1 - k0) * 2.0,
        (d1 - d0) * 0.25,
        (w1 - w0) * 1.0,
        (x1 - x0) * 4.0
    };
    int ax = 0;
    for (int i = 1; i < 4; ++i) if (s[i] > s[ax]) ax = i;
    if (ax == 0) {
        double m = split_mid(k0, k1); if (!is_fin(m)) return false;
        return a0_rec(k0, m, d0, d1, w0, w1, x0, x1, depth + 1, stop, out, err) &&
               a0_rec(m, k1, d0, d1, w0, w1, x0, x1, depth + 1, stop, out, err);
    } else if (ax == 1) {
        double m = split_mid(d0, d1); if (!is_fin(m)) return false;
        return a0_rec(k0, k1, d0, m, w0, w1, x0, x1, depth + 1, stop, out, err) &&
               a0_rec(k0, k1, m, d1, w0, w1, x0, x1, depth + 1, stop, out, err);
    } else if (ax == 2) {
        double m = split_mid(w0, w1); if (!is_fin(m)) return false;
        return a0_rec(k0, k1, d0, d1, w0, m, x0, x1, depth + 1, stop, out, err) &&
               a0_rec(k0, k1, d0, d1, m, w1, x0, x1, depth + 1, stop, out, err);
    } else {
        double m = split_mid(x0, x1); if (!is_fin(m)) return false;
        return a0_rec(k0, k1, d0, d1, w0, w1, x0, m, depth + 1, stop, out, err) &&
               a0_rec(k0, k1, d0, d1, w0, w1, m, x1, depth + 1, stop, out, err);
    }
}

bool run_A0(int n_threads, std::ostream& dump, std::string& err) {
    // Split xi in [-5, 5] into 8 equal dyadic slices (width 1.25) for parallelism.
    constexpr int NT = 8;
    std::vector<std::string> outs(NT);
    bool ok = run_parallel(NT, n_threads, [&](int i, std::atomic<bool>& stop, std::string& e) {
        double x0 = -5.0 + i * 1.25;
        double x1 = -5.0 + (i + 1) * 1.25;
        return a0_rec(0.0, 0.375, 0.0, 16.0, 4.0, 40.0, x0, x1, 0, stop, outs[i], e);
    }, err);
    if (!ok) return false;
    for (const auto& s : outs) dump << s;
    return true;
}

// ============================================================================
// 7. Part A1: 1D Grushin parabolic-ray Cauchy strips
// ============================================================================
//
// For each k > 0, the exact Jordan pair and dual-pairing lemma give:
//   c_{00} = c_{10} = 0,  c_{01} = b_k^2 c_{20},  c_{11} - b_k^2 c_{30} = 2 a_k c_{20}.
// For (w, d) in [0, w0] x (0, d0] with w0 = s0 * RL, d0 = s0^2 * Rd, set
//   s = max(w / RL, sqrt(d / Rd)) in (0, s0],  a = w / s,  b = d / s^2,
// so (a, b) lies on Segment A (a = RL, b in [0, Rd]) or Segment B (a in [0, RL], b = Rd).
// The slice h(z) = g_full(i z a, z^2 b) satisfies h(-conj(z)) = conj(h(z)),
// has real even coefficients and purely imaginary odd coefficients, and h_0 = h_1 = 0.
// Certifying G_full invertible on {|z| <= 1, Re z >= 0} and |h(e^{i th})| <= M_seg
// on th in [-pi/2, pi/2] gives |h_n| <= M_seg for all n by Cauchy's inequality.

struct SlabA1 {
    int id;
    bool scaled;
    double k0, k1;
    double al, rho;
    int stride;
    double RL, Rd, s0;
    double d0, w0;
    int n_outer;
};

constexpr SlabA1 SLABS_A1[6] = {
    {0, true,  0.0, 1.0,  1.0,    0.09375, 2, 0.0625,  0.03125, 0.25, 0x1p-9, 0.015625,  16},
    {1, false, 1.0, 1.5,  1.0,    0.09375, 2, 0.0625,  0.03125, 0.25, 0x1p-9, 0.015625,  16},
    {2, false, 1.5, 2.5,  0.75,   0.09375, 2, 0.09375, 0.09375, 0.25, 0x3p-9, 0.0234375, 8},
    {3, false, 2.5, 4.5,  0.5,    0.125,   2, 0.125,   0.25,    0.25, 0x1p-6, 0.03125,   16},
    {4, false, 4.5, 7.0,  0.3125, 0.09375, 2, 0.125,   0.3125,  0.25, 0x5p-8, 0.03125,   20},
    {5, false, 7.0, 10.0, 0.25,   0.09375, 2, 0.09375, 0.25,    0.25, 0x1p-6, 0.0234375, 24},
};

inline void exact_b2_2a(bool scaled, Iv k_iv, Iv& b2, Iv& two_a) noexcept {
    if (scaled) {
        Iv sc = sinhc_iv(k_iv);
        Iv g3 = kch_m_sh_k3_iv(k_iv);
        b2 = (sc * g3) / 3.0;
        two_a = (2.0 * iv_cosh(k_iv)) / 3.0;
    } else {
        Iv th, s2;
        iv_tanh_sech2(k_iv, th, s2);
        Iv coth = 1.0 / th;
        b2 = (k_iv * coth - 1.0) / (3.0 * sqr(k_iv));
        two_a = (2.0 * coth) / (3.0 * k_iv);
    }
}

inline void ray_Ld(Civ z, Iv a_iv, Iv b_iv, Civ& L, Civ& d) noexcept {
    // L = i * z * a, d = z^2 * b
    L = Civ{-(z.im * a_iv), z.re * a_iv};
    d = sqr(z) * b_iv;
}

// Certify G_full invertible on {|z| <= 1, Re z >= 0} for (a, b) in a_iv x b_iv.
bool disk_inv_rec(const Basis& B, const SlabA1& S, Iv k_iv,
                  const Cpx* u0, const Cpx* v0,
                  Iv a_iv, Iv b_iv, Iv xr, Iv yi,
                  const BoxEnv* penv, const Cert* pcert,
                  int& n_boxes, int depth, int max_boxes,
                  std::atomic<bool>& stop) {
    if (stop.load(std::memory_order_relaxed)) return false;
    Civ z{xr, yi};
    if (abs_dn(z) > 1.0) return true;
    if (n_boxes > max_boxes) return false;

    Civ L, d;
    ray_Ld(z, a_iv, b_iv, L, d);
    ParamBox P = ParamBox::make_box(S.scaled, k_iv, L, d);
    BoxEnv local_env;
    const BoxEnv* env = penv;
    if (!env || !env->ok) {
        local_env = compute_env(B, P, S.al, S.rho, S.stride, true);
        if (local_env.ok) env = &local_env;
    }

    if (env && pcert) {
        PertRes pr = eval_pert(B, *pcert, P, *env, false);
        if (pr.ok) { ++n_boxes; return true; }
    }

    Cert local_cert;
    const Cert* cur_cert = pcert;
    bool want_d = !pcert;
    if (pcert && (depth % 2 == 0)) {
        double rh = 0.5 * (sub_up(k_iv.hi, k_iv.lo) * pcert->ek_norm[0] +
                           hypot_up(sub_up(L.re.hi, L.re.lo), sub_up(L.im.hi, L.im.lo)) * pcert->ek_norm[1] +
                           hypot_up(sub_up(d.re.hi, d.re.lo), sub_up(d.im.hi, d.im.lo)) * pcert->ek_norm[2]);
        want_d = (rh <= 0.875) || (depth % 4 == 0);
    }
    if (env && want_d) {
        ParamBox P0 = ParamBox::make_box(S.scaled, pt(mid(k_iv)),
                                         cpt(mid(L.re), mid(L.im)),
                                         cpt(mid(d.re), mid(d.im)));
        if (build_cert(B, P0, S.al, S.stride, 1, u0, v0, S.scaled ? 8.0 : 4.0, local_cert)) {
            cur_cert = &local_cert;
            PertRes pr = eval_pert(B, local_cert, P, *env, false);
            if (pr.ok) { ++n_boxes; return true; }
            if (env == penv && env->eps > 0.125) {
                local_env = compute_env(B, P, S.al, S.rho, S.stride, true);
                if (local_env.ok) {
                    env = &local_env;
                    if (eval_pert(B, local_cert, P, *env, false).ok) { ++n_boxes; return true; }
                }
            }
        }
    }

    if (depth >= 16) return false;
    double wx = sub_up(xr.hi, xr.lo);
    double wy = sub_up(yi.hi, yi.lo);
    double wa = sub_up(a_iv.hi, a_iv.lo) / S.RL;
    double wb = (sub_up(b_iv.hi, b_iv.lo) / S.Rd) * 0.5;
    double ws[4] = {wx, wy, wa, wb};
    int ax = 0;
    for (int i = 1; i < 4; ++i) if (ws[i] > ws[ax]) ax = i;
    if (ax == 0) {
        double m = split_mid(xr.lo, xr.hi); if (!is_fin(m)) return false;
        return disk_inv_rec(B, S, k_iv, u0, v0, a_iv, b_iv, Iv{xr.lo, m}, yi, env, cur_cert, n_boxes, depth + 1, max_boxes, stop) &&
               disk_inv_rec(B, S, k_iv, u0, v0, a_iv, b_iv, Iv{m, xr.hi}, yi, env, cur_cert, n_boxes, depth + 1, max_boxes, stop);
    } else if (ax == 1) {
        double m = split_mid(yi.lo, yi.hi); if (!is_fin(m)) return false;
        return disk_inv_rec(B, S, k_iv, u0, v0, a_iv, b_iv, xr, Iv{yi.lo, m}, env, cur_cert, n_boxes, depth + 1, max_boxes, stop) &&
               disk_inv_rec(B, S, k_iv, u0, v0, a_iv, b_iv, xr, Iv{m, yi.hi}, env, cur_cert, n_boxes, depth + 1, max_boxes, stop);
    } else if (ax == 2) {
        double m = split_mid(a_iv.lo, a_iv.hi); if (!is_fin(m)) return false;
        return disk_inv_rec(B, S, k_iv, u0, v0, Iv{a_iv.lo, m}, b_iv, xr, yi, env, cur_cert, n_boxes, depth + 1, max_boxes, stop) &&
               disk_inv_rec(B, S, k_iv, u0, v0, Iv{m, a_iv.hi}, b_iv, xr, yi, env, cur_cert, n_boxes, depth + 1, max_boxes, stop);
    } else {
        double m = split_mid(b_iv.lo, b_iv.hi); if (!is_fin(m)) return false;
        return disk_inv_rec(B, S, k_iv, u0, v0, a_iv, Iv{b_iv.lo, m}, xr, yi, env, cur_cert, n_boxes, depth + 1, max_boxes, stop) &&
               disk_inv_rec(B, S, k_iv, u0, v0, a_iv, Iv{m, b_iv.hi}, xr, yi, env, cur_cert, n_boxes, depth + 1, max_boxes, stop);
    }
}

// Enclose g_full(k_iv, L, d) in g_out + disk(rad_out).
bool eval_g_box(const Basis& B, const SlabA1& S, Iv k_iv, Civ L, Civ d,
                const Cpx* u0, const Cpx* v0, bool use_n2,
                Civ& g_out, double& rad_out) {
    ParamBox P = ParamBox::make_box(S.scaled, k_iv, L, d);
    BoxEnv env = compute_env(B, P, S.al, S.rho, S.stride, true);
    if (!env.ok) return false;
    ParamBox P0 = ParamBox::make_box(S.scaled, pt(mid(k_iv)),
                                     cpt(mid(L.re), mid(L.im)),
                                     cpt(mid(d.re), mid(d.im)));
    Cert C;
    if (!build_cert(B, P0, S.al, S.stride, 1, u0, v0, S.scaled ? 8.0 : 4.0, C)) return false;
    PertRes pr = eval_pert(B, C, P, env, true);
    if (!pr.ok) return false;
    double cp, cm;
    if (use_n2) {
        cp = vec_tail_N2(B, C.ep_hat, C.ep_hat_norm, add_up(C.err_R, pr.ep_err),
                         P, S.al, S.stride, env, false);
        cm = vec_tail_N2(B, C.em_hat, C.em_hat_norm, add_up(C.err_R, pr.em_err),
                         P, S.al, S.stride, env, true);
    } else {
        cp = mul_up(env.eps, add_up(C.ep_norm, pr.ep_err));
        cm = mul_up(env.eps, add_up(C.em_norm, pr.em_err));
    }
    if (!is_fin(cp) || !is_fin(cm)) return false;
    g_out = pr.gP;
    rad_out = add_up(pr.gP_rad, mul_up(pr.mu_W, mul_up(cp, cm)));
    return is_valid(g_out) && is_fin(rad_out);
}

// Bound sup_{th in [th0, th1]} |g_full(i e^{i th} a, e^{2 i th} b)| <= M_out.
// Splits th until g_up <= target_M (if target_M > 0) or rel-tight (if target_M == 0).
bool circle_sup_rec(const Basis& B, const SlabA1& S, Iv k_iv,
                    const Cpx* u0, const Cpx* v0,
                    Iv a_iv, Iv b_iv, double th0, double th1,
                    double target_M, bool strict_cap, bool allow_n2,
                    const BoxEnv* penv, const Cert* pcert,
                    double& M_out, int& n_boxes, int depth, int max_depth,
                    std::atomic<bool>& stop) {
    if (stop.load(std::memory_order_relaxed)) return false;
    Iv th{th0, th1};
    Iv s1, c1, s2, c2;
    iv_sincos(th, s1, c1);
    iv_sincos(2.0 * th, s2, c2);
    // L = i * (c1 + i s1) * a = (-s1 + i c1) * a; d = (c2 + i s2) * b
    Civ L{-(s1 * a_iv), c1 * a_iv};
    Civ d{c2 * b_iv, s2 * b_iv};
    ParamBox P = ParamBox::make_box(S.scaled, k_iv, L, d);
    BoxEnv local_env;
    const BoxEnv* env = penv;
    if (!env || !env->ok) {
        local_env = compute_env(B, P, S.al, S.rho, S.stride, true);
        if (local_env.ok) env = &local_env;
    }

    // Correlated (L, d) expansion around (thm, am, bm) to cancel O(dth) near resonance.
    double thm = mid(th), am = mid(a_iv), bm = mid(b_iv);
    Iv dth = th - thm;
    double dth_m = mag(dth), dth2 = mul_up(dth_m, dth_m);
    double da_m = mag(a_iv - am), db_m = mag(b_iv - bm);
    Iv sm1, cm1, sm2, cm2;
    iv_sincos(pt(thm), sm1, cm1);
    iv_sincos(2.0 * pt(thm), sm2, cm2);
    Civ e1{cm1, sm1}, ie1{-sm1, cm1}, e2{cm2, sm2}, i2e2{(-2.0) * sm2, 2.0 * cm2};
    Civ Lm = ie1 * am, dm_c = e2 * bm;

    auto check_c = [&](const Cert& C, const BoxEnv& E, bool try_n2, double& g_up, bool& accept) -> bool {
        PertRes pr = eval_pert(B, C, P, E, true);
        if (!pr.ok) return false;
        Civ g_corr = C.g0 + C.g_a[0] * (k_iv - C.P0.k)
                     + C.g_a[1] * (Lm - C.P0.L) + C.g_a[2] * (dm_c - C.P0.d)
                     + (C.g_a[2] * (i2e2 * bm) - C.g_a[1] * (e1 * am)) * dth;
        double corr_rem = add_up(
            mul_up(abs_up(C.g_a[1]), add_up(mul_up(am, mul_up(0.5, dth2)), da_m)),
            mul_up(abs_up(C.g_a[2]), add_up(mul_up(bm, mul_up(2.0, dth2)), db_m)));
        double glin_up = dmin(abs_up(pr.gP), add_up(abs_up(g_corr), corr_rem));
        double base = add_up(glin_up, pr.gP_rad);
        double cp = mul_up(E.eps, add_up(C.ep_norm, pr.ep_err));
        double cm = mul_up(E.eps, add_up(C.em_norm, pr.em_err));
        g_up = add_up(base, mul_up(pr.mu_W, mul_up(cp, cm)));
        if (target_M > 0.0) {
            if (g_up <= target_M) { accept = true; return true; }
            double ep_e = add_up(C.err_R, pr.ep_err);
            double em_e = add_up(C.err_R, pr.em_err);
            double gt_floor = mul_dn(pr.mu_W, mul_dn(mul_dn(E.eps, ep_e), mul_dn(E.eps, em_e)));
            if (try_n2 && add_dn(base, gt_floor) < target_M) {
                double cp2 = vec_tail_N2(B, C.ep_hat, C.ep_hat_norm, ep_e,
                                         P, S.al, S.stride, E, false);
                double cm2_v = vec_tail_N2(B, C.em_hat, C.em_hat_norm, em_e,
                                           P, S.al, S.stride, E, true);
                if (is_fin(cp2) && is_fin(cm2_v)) {
                    g_up = add_up(base, mul_up(pr.mu_W, mul_up(cp2, cm2_v)));
                    if (g_up <= target_M) { accept = true; return true; }
                }
            }
            accept = false;
            return true;
        }
        // target_M == 0: stop when pr.rho_E <= 0.25 and g_up <= 1.5 * |g0| + 0.015625
        double g0a = abs_up(C.g0);
        accept = (pr.rho_E <= 0.25 && g_up <= 1.5 * g0a + 0.015625);
        return true;
    };

    double g_up = qnan();
    bool acc = false;
    if (env && pcert && check_c(*pcert, *env, allow_n2, g_up, acc) && acc) {
        M_out = dmax(M_out, g_up);
        ++n_boxes;
        return is_fin(M_out);
    }

    Cert local_cert;
    const Cert* cur_cert = pcert;
    bool have_g = false;
    bool want_c = !pcert;
    if (pcert) {
        double rh = 0.5 * (sub_up(k_iv.hi, k_iv.lo) * pcert->ek_norm[0] +
                           hypot_up(sub_up(L.re.hi, L.re.lo), sub_up(L.im.hi, L.im.lo)) * pcert->ek_norm[1] +
                           hypot_up(sub_up(d.re.hi, d.re.lo), sub_up(d.im.hi, d.im.lo)) * pcert->ek_norm[2]);
        want_c = (rh <= 0.875) || (depth % 4 == 0) || (depth >= max_depth && !strict_cap);
    }
    if (env && want_c) {
        ParamBox P0 = ParamBox::make_box(S.scaled, pt(mid(k_iv)),
                                         cpt(mid(Lm.re), mid(Lm.im)),
                                         cpt(mid(dm_c.re), mid(dm_c.im)));
        if (build_cert(B, P0, S.al, S.stride, 1, u0, v0, S.scaled ? 8.0 : 4.0, local_cert)) {
            cur_cert = &local_cert;
            if (check_c(local_cert, *env, allow_n2, g_up, acc)) {
                have_g = true;
                if (acc) { M_out = dmax(M_out, g_up); ++n_boxes; return is_fin(M_out); }
                // Early exit if even the center |g0| (on the arc) already exceeds target_M.
                if (strict_cap && abs_dn(local_cert.g0) > target_M + 0.00390625) return false;
            }
        }
    }

    if (depth >= max_depth) {
        if (!strict_cap && have_g && is_fin(g_up)) {
            M_out = dmax(M_out, g_up);
            ++n_boxes;
            return is_fin(M_out);
        }
        return false;
    }
    double wk = sub_up(k_iv.hi, k_iv.lo);
    double wth = sub_up(th1, th0);
    if (wk > 0.00390625 && wth <= wk * 2.0) {
        double km = split_mid(k_iv.lo, k_iv.hi);
        if (!is_fin(km)) return false;
        return circle_sup_rec(B, S, Iv{k_iv.lo, km}, u0, v0, a_iv, b_iv, th0, th1, target_M, strict_cap, allow_n2, env, cur_cert, M_out, n_boxes, depth + 1, max_depth, stop) &&
               circle_sup_rec(B, S, Iv{km, k_iv.hi}, u0, v0, a_iv, b_iv, th0, th1, target_M, strict_cap, allow_n2, env, cur_cert, M_out, n_boxes, depth + 1, max_depth, stop);
    }
    double tm = split_mid(th0, th1);
    if (!is_fin(tm)) return false;
    // Visit [tm, th1] first (Re L = -a sin th < 0 is the tighter half, so failures exit early).
    return circle_sup_rec(B, S, k_iv, u0, v0, a_iv, b_iv, tm, th1, target_M, strict_cap, allow_n2, env, cur_cert, M_out, n_boxes, depth + 1, max_depth, stop) &&
           circle_sup_rec(B, S, k_iv, u0, v0, a_iv, b_iv, th0, tm, target_M, strict_cap, allow_n2, env, cur_cert, M_out, n_boxes, depth + 1, max_depth, stop);
}

bool a1_seg_rec(const Basis& B, const SlabA1& S, Iv k_iv,
                const Cpx* u0, const Cpx* v0,
                Iv a_iv, Iv b_iv, bool split_b,
                Iv b2_iv, Iv two_a_iv, double c20_lo, double c30_up, double q_s,
                double& min_margin, double& M_max, int& n_boxes,
                int depth, std::atomic<bool>& stop, std::string& diag) {
    if (stop.load(std::memory_order_relaxed)) return false;
    double gap = mig(b2_iv * b_iv - sqr(a_iv));
    double h2_lo = mul_dn(c20_lo, gap);
    double lhs = mul_dn(mul_dn(two_a_iv.lo, c20_lo), mul_dn(a_iv.lo, b_iv.lo));
    double coef = mul_up(add_up(div_up(mul_up(a_iv.hi, c30_up), c20_lo), 1.0), q_s);
    double M_re_lim = (h2_lo > 0.0) ? div_dn(h2_lo, q_s) : 0.0;
    double M_im_lim = (lhs > 0.0 && coef > 0.0) ? div_dn(lhs, coef) : 0.0;
    double M_lim = dmax(M_re_lim, M_im_lim);
    if (M_lim > 0.0 && (depth >= 1 || M_lim > 0.0625)) {
        double target = mul_dn(0.9375, M_lim);
        double M_seg = 0.0;
        double hpi = mul_up(0.5, PI_HI);
        bool allow_n2 = (target < 0.125);
        int md = (depth < 2) ? 5 : ((depth < 4) ? 7 : 9);
        if (circle_sup_rec(B, S, k_iv, u0, v0, a_iv, b_iv, -hpi, hpi,
                           target, true, allow_n2, nullptr, nullptr,
                           M_seg, n_boxes, 0, md, stop)) {
            double m_re = sub_dn(h2_lo, mul_up(M_seg, q_s));
            double m_im = sub_dn(lhs, mul_up(coef, M_seg));
            double mg = dmax(m_re, m_im);
            if (mg > 0.0) {
                min_margin = dmin(min_margin, mg);
                M_max = dmax(M_max, M_seg);
                return true;
            }
        }
    }
    if (depth >= 5) {
        std::ostringstream os;
        os << "seg fail a=[" << a_iv.lo << "," << a_iv.hi << "] b=[" << b_iv.lo << "," << b_iv.hi
           << "] M_re=" << M_re_lim << " M_im=" << M_im_lim << " c20=" << c20_lo << " c30=" << c30_up;
        diag = os.str();
        return false;
    }
    if (split_b) {
        double m = split_mid(b_iv.lo, b_iv.hi); if (!is_fin(m)) return false;
        return a1_seg_rec(B, S, k_iv, u0, v0, a_iv, Iv{b_iv.lo, m}, true, b2_iv, two_a_iv, c20_lo, c30_up, q_s, min_margin, M_max, n_boxes, depth + 1, stop, diag) &&
               a1_seg_rec(B, S, k_iv, u0, v0, a_iv, Iv{m, b_iv.hi}, true, b2_iv, two_a_iv, c20_lo, c30_up, q_s, min_margin, M_max, n_boxes, depth + 1, stop, diag);
    }
    double m = split_mid(a_iv.lo, a_iv.hi); if (!is_fin(m)) return false;
    return a1_seg_rec(B, S, k_iv, u0, v0, Iv{a_iv.lo, m}, b_iv, false, b2_iv, two_a_iv, c20_lo, c30_up, q_s, min_margin, M_max, n_boxes, depth + 1, stop, diag) &&
           a1_seg_rec(B, S, k_iv, u0, v0, Iv{m, a_iv.hi}, b_iv, false, b2_iv, two_a_iv, c20_lo, c30_up, q_s, min_margin, M_max, n_boxes, depth + 1, stop, diag);
}

// Adaptive lower bound on min_{k in [k0, k1]} |Re(g(0, rd) - g(0, -rd))|.
bool eval_c01_diff_rec(const Basis& B, const SlabA1& S, double k0, double k1,
                       double rd, const Cpx* u0, const Cpx* v0,
                       double& diff_lo, int& n_sub, int depth) {
    Iv k_iv{k0, k1};
    Civ gp, gm;
    double rp = 0.0, rm = 0.0;
    bool ok = eval_g_box(B, S, k_iv, cpt(0.0), cpt(rd), u0, v0, true, gp, rp) &&
              eval_g_box(B, S, k_iv, cpt(0.0), cpt(-rd), u0, v0, true, gm, rm);
    if (ok) {
        Iv raw = gp.re - gm.re;
        double rsum = add_up(rp, rm);
        Iv diff = raw + sym(rsum);
        double dlo = mig(diff);
        if (dlo > 0.0 && (rsum <= 0.125 * dlo || depth >= 4 || k0 == k1)) {
            diff_lo = dmin(diff_lo, dlo);
            ++n_sub;
            return true;
        }
    }
    if (depth >= 4 || k0 == k1) return false;
    double km = split_mid(k0, k1);
    if (!is_fin(km)) return false;
    return eval_c01_diff_rec(B, S, k0, km, rd, u0, v0, diff_lo, n_sub, depth + 1) &&
           eval_c01_diff_rec(B, S, km, k1, rd, u0, v0, diff_lo, n_sub, depth + 1);
}

// Adaptive upper bound on max_{k in [k0, k1]} |Im g(i rl, 0)|.
bool eval_c30_im_rec(const Basis& B, const SlabA1& S, double k0, double k1,
                     double rl, const Cpx* u0, const Cpx* v0,
                     double& im_up, int& n_sub, int depth) {
    Civ gi;
    double ri = 0.0;
    if (eval_g_box(B, S, Iv{k0, k1}, cpt(0.0, rl), cpt(0.0), u0, v0, true, gi, ri)) {
        double iu = add_up(mag(gi.im), ri);
        if (ri <= 0.25 * mag(gi.im) + 0x1p-11 || depth >= 3 || k0 == k1) {
            im_up = dmax(im_up, iu);
            ++n_sub;
            return is_fin(im_up);
        }
    }
    if (depth >= 3 || k0 == k1) return false;
    double km = split_mid(k0, k1);
    if (!is_fin(km)) return false;
    return eval_c30_im_rec(B, S, k0, km, rl, u0, v0, im_up, n_sub, depth + 1) &&
           eval_c30_im_rec(B, S, km, k1, rl, u0, v0, im_up, n_sub, depth + 1);
}

bool a1_inner_rec(const Basis& B, const SlabA1& S, double k0, double k1,
                  const Cpx* u0, const Cpx* v0, int n_disk,
                  int depth, std::atomic<bool>& stop, std::string& out,
                  std::string& err) {
    if (stop.load(std::memory_order_relaxed)) return false;
    Iv k_iv{k0, k1};
    Iv b2_iv, two_a_iv;
    exact_b2_2a(S.scaled, k_iv, b2_iv, two_a_iv);
    double hpi = mul_up(0.5, PI_HI);
    int n_sub = n_disk;
    std::string diag;
    bool ok = strictly_pos(b2_iv) && strictly_pos(two_a_iv);
    double M0 = 0.0, Md = 0.0, c01_lo = 0.0, c20_lo = 0.0, c30_up = 0.0;

    if (ok) {
        // M_d on |z| = 1 for g(0, z^2 Rd) (th in [0, pi/2] covers Im(z^2) >= 0)
        ok = circle_sup_rec(B, S, k_iv, u0, v0, pt(0.0), pt(S.Rd), 0.0, hpi,
                            0.0, false, false, nullptr, nullptr, Md, n_sub, 0, 6, stop);
        if (!ok) diag = "Md fail";
    }
    if (ok) {
        // M_0 on |z| = 1 for g(i z RL, 0)
        ok = circle_sup_rec(B, S, k_iv, u0, v0, pt(S.RL), pt(0.0), -hpi, hpi,
                            0.0, false, false, nullptr, nullptr, M0, n_sub, 0, 6, stop);
        if (!ok) diag = "M0 fail";
    }
    if (ok) {
        // c01_lo from g(0, +- r Rd), r = 1/4:
        //   |c01| Rd >= |g(0, r Rd) - g(0, -r Rd)| / (2 r) - Md * r^2 / (1 - r^2).
        constexpr double r = 0.25;
        double rd = mul_up(r, S.Rd);  // exact dyadic (r = 1/4, Rd dyadic)
        double diff_lo = 0x1p100;
        if (!eval_c01_diff_rec(B, S, k0, k1, rd, u0, v0, diff_lo, n_sub, 0)) {
            ok = false; diag = "g(+-rd) fail";
        } else {
            double tail = div_up(Md, 15.0);  // (1/4)^2 / (1 - (1/4)^2) = 1/15
            double c01_Rd_lo = sub_dn(div_dn(diff_lo, 0.5), tail);
            c01_lo = div_dn(c01_Rd_lo, S.Rd);
            c20_lo = div_dn(c01_lo, b2_iv.hi);
            if (!(c01_lo > 0.0 && c20_lo > 0.0)) {
                ok = false;
                std::ostringstream os;
                os << "c01 fail diff_lo=" << diff_lo << " Md=" << Md;
                diag = os.str();
            }
        }
    }
    if (ok) {
        // c30_up from min(M0, |Im g(i r RL, 0)| / r^3 + M0 * r^2 / (1 - r^2)) / RL^3, r = 1/2.
        double rl = mul_up(0.5, S.RL);  // exact dyadic
        double c30_RL3 = M0;
        double im_up = 0.0;
        if (eval_c30_im_rec(B, S, k0, k1, rl, u0, v0, im_up, n_sub, 0)) {
            double cand = add_up(mul_up(8.0, im_up), div_up(M0, 3.0));
            c30_RL3 = dmin(c30_RL3, cand);
        }
        double RL3_dn = mul_dn(mul_dn(S.RL, S.RL), S.RL);
        c30_up = div_up(c30_RL3, RL3_dn);
        if (!is_fin(c30_up)) { ok = false; diag = "c30 fail"; }
    }
    double min_mg = 0x1p100, M_max = dmax(M0, Md);
    if (ok) {
        double s2 = mul_up(S.s0, S.s0);
        double q_s = div_up(s2, sub_dn(1.0, s2));
        ok = a1_seg_rec(B, S, k_iv, u0, v0, pt(S.RL), Iv{0.0, S.Rd}, true,
                        b2_iv, two_a_iv, c20_lo, c30_up, q_s, min_mg, M_max, n_sub, 0, stop, diag) &&
             a1_seg_rec(B, S, k_iv, u0, v0, Iv{0.0, S.RL}, pt(S.Rd), false,
                        b2_iv, two_a_iv, c20_lo, c30_up, q_s, min_mg, M_max, n_sub, 0, stop, diag);
    }
    if (ok && min_mg > 0.0 && is_fin(M_max)) {
        out += "A1 " + std::to_string(S.id) + " " + fmt_hex(k0) + " " + fmt_hex(k1) + " " +
               fmt_hex(S.d0) + " " + fmt_hex(S.w0) + " " +
               fmt_hex(c01_lo) + " " + fmt_hex(c20_lo) + " " + fmt_hex(min_mg) + " " +
               fmt_hex(M_max) + " " + fmt_hex(M0) + " " + std::to_string(n_sub) + "\n";
        return true;
    }
    if (depth >= 7) {
        err = "A1 slab " + std::to_string(S.id) + " inner fail k=[" +
              fmt_hex(k0) + "," + fmt_hex(k1) + "]: " + diag;
        return false;
    }
    double km = split_mid(k0, k1);
    if (!is_fin(km)) return false;
    return a1_inner_rec(B, S, k0, km, u0, v0, n_disk, depth + 1, stop, out, err) &&
           a1_inner_rec(B, S, km, k1, u0, v0, n_disk, depth + 1, stop, out, err);
}

bool a1_outer_rec(const Basis& B, const SlabA1& S, double k0, double k1,
                  int depth, std::atomic<bool>& stop, std::string& out,
                  std::string& err) {
    if (stop.load(std::memory_order_relaxed)) return false;
    double km = mid(Iv{k0, k1});
    ParamBox P0 = ParamBox::make_box(S.scaled, pt(km), cpt(0.0), cpt(0.0));
    Cpx K0[N_B * N_B];
    double eta0 = 0.0, max_rm0 = 0.0;
    std::vector<Cpx> m0p, m0m;
    Cpx u0[N_B], v0[N_B];
    if (!assemble_K_trap(B, P0, S.al, S.stride, K0, eta0, m0p, m0m, max_rm0) ||
        !heur_sing_vecs(K0, true, u0, v0)) {
        err = "A1 slab " + std::to_string(S.id) + " sing_vecs failed";
        return false;
    }
    int nd = 0;
    bool okA = disk_inv_rec(B, S, Iv{k0, k1}, u0, v0,
                            pt(S.RL), Iv{0.0, S.Rd}, Iv{0.0, 1.0}, Iv{-1.0, 1.0},
                            nullptr, nullptr, nd, 0, 1024, stop);
    bool okB = okA && disk_inv_rec(B, S, Iv{k0, k1}, u0, v0,
                                   Iv{0.0, S.RL}, pt(S.Rd), Iv{0.0, 1.0}, Iv{-1.0, 1.0},
                                   nullptr, nullptr, nd, 0, 2048, stop);
    if (okB) {
        return a1_inner_rec(B, S, k0, k1, u0, v0, nd, 0, stop, out, err);
    }
    if (depth >= 4) {
        err = "A1 slab " + std::to_string(S.id) + " disk fail k=[" +
              fmt_hex(k0) + "," + fmt_hex(k1) + "] okA=" + std::to_string(okA) +
              " nd=" + std::to_string(nd);
        return false;
    }
    double m = split_mid(k0, k1);
    if (!is_fin(m)) return false;
    return a1_outer_rec(B, S, k0, m, depth + 1, stop, out, err) &&
           a1_outer_rec(B, S, m, k1, depth + 1, stop, out, err);
}

bool run_A1(const Basis& B, int only_slab, int n_threads, std::ostream& dump, std::string& err) {
    bool matched = false;
    for (const auto& S : SLABS_A1) {
        if (only_slab >= 0 && S.id != only_slab) continue;
        matched = true;
        // Runtime check that d0 == s0^2 * Rd and w0 == s0 * RL exactly.
        if (!(mul_dn(S.s0, S.RL) == S.w0 && mul_up(S.s0, S.RL) == S.w0 &&
              mul_dn(mul_dn(S.s0, S.s0), S.Rd) == S.d0 &&
              mul_up(mul_up(S.s0, S.s0), S.Rd) == S.d0)) {
            err = "A1 slab d0/w0 mismatch";
            return false;
        }
        int nt = S.n_outer;
        std::vector<std::string> outs(nt);
        double step = (S.k1 - S.k0) / static_cast<double>(nt);
        bool ok = run_parallel(nt, n_threads, [&](int i, std::atomic<bool>& stop, std::string& e) {
            double a = (i == 0) ? S.k0 : S.k0 + i * step;
            double b = (i + 1 == nt) ? S.k1 : S.k0 + (i + 1) * step;
            return a1_outer_rec(B, S, a, b, 0, stop, outs[i], e);
        }, err);
        if (!ok) return false;
        for (const auto& s : outs) dump << s;
    }
    if (!matched) { err = "unknown A1 slab"; return false; }
    return true;
}

// ============================================================================
// 8. Part A2: 3D adaptive Birman-Schwinger scan
// ============================================================================

struct SlabA2 {
    const char* name;
    bool scaled;
    int skip_kind;  // 0: scaled A1[0], 1: 0e (skip 0d), 2: unscaled A1[a1_idx]
    int a1_idx;
    double k0, k1, d0, d1, w0, w1;  // for unscaled: d = ell, w = u_theta in [0, 1]
    double al, rho;
    int stride;
    int nk, nd, nw;  // top-level grid (powers of 2 or exact dyadic steps)
};

constexpr SlabA2 SLABS_A2[8] = {
    {"0c", true,  0, 0, 0.0,   0.375, 0.0, 16.0, 0.0, 4.0, 1.0,    0.25,  4, 2, 4, 4},
    {"0d", true,  0, 0, 0.375, 1.0,   0.0, 1.0,  0.0, 1.0, 1.0,    0.25,  4, 4, 2, 2},
    {"0e", false, 1, 0, 0.375, 1.0,   0.0, 4.0,  0.0, 1.0, 1.0,    0.25,  4, 4, 4, 2},
    {"1",  false, 2, 1, 1.0,   1.5,   0.0, 4.0,  0.0, 1.0, 1.0,    0.25,  4, 2, 4, 2},
    {"2",  false, 2, 2, 1.5,   2.5,   0.0, 4.0,  0.0, 1.0, 0.75,   0.25,  4, 4, 4, 2},
    {"3",  false, 2, 3, 2.5,   4.5,   0.0, 4.0,  0.0, 1.0, 0.5,    0.25,  4, 4, 4, 2},
    {"4",  false, 2, 4, 4.5,   7.0,   0.0, 4.0,  0.0, 1.0, 0.3125, 0.125, 2, 4, 4, 2},
    {"5",  false, 2, 5, 7.0,   10.0,  0.0, 4.0,  0.0, 1.0, 0.25,   0.125, 2, 4, 4, 2},
};

bool a2_can_skip(const SlabA2& S, double k0, double d1, double w1) noexcept {
    if (S.skip_kind == 0) {
        return d1 <= SLABS_A1[0].d0 && w1 <= SLABS_A1[0].w0;
    }
    if (S.skip_kind == 1) {
        double k2 = mul_dn(k0, k0);
        double k4 = mul_dn(k2, k2);
        return d1 <= k4 && w1 <= mul_dn(0.25, k4);
    }
    const SlabA1& A = SLABS_A1[S.a1_idx];
    return d1 <= A.d0 && div_up(mul_up(PI_HI, w1), k0) <= A.w0;
}

ParamBox a2_param(const SlabA2& S, Iv k, Iv d, Iv w) noexcept {
    if (S.scaled) {
        return ParamBox::make_box(true, k, Civ{pt(0.0), w}, cfrom_re(d));
    }
    Iv lt = (PI_IV * w) / k;
    return ParamBox::make_box(false, k, Civ{pt(0.0), lt}, cfrom_re(d));
}

bool a2_rec(const Basis& B, const SlabA2& S,
            double k0, double k1, double d0, double d1, double w0, double w1,
            const BoxEnv* penv, const Cert* pcert, bool try_norm,
            int depth, std::atomic<bool>& stop, std::string& out,
            std::string& err) {
    if (stop.load(std::memory_order_relaxed)) return false;
    auto emit = [&](const char* tag, double margin) {
        out += "A2 ";
        out += S.name;
        out += " ";
        out += tag;
        out += " " + fmt_hex(k0) + " " + fmt_hex(k1) + " " +
               fmt_hex(d0) + " " + fmt_hex(d1) + " " +
               fmt_hex(w0) + " " + fmt_hex(w1) + " " + fmt_hex(margin) + "\n";
    };

    if (a2_can_skip(S, k0, d1, w1)) {
        emit("SKIP", 0.0);
        return true;
    }

    ParamBox P = a2_param(S, Iv{k0, k1}, Iv{d0, d1}, Iv{w0, w1});
    if (try_norm) {
        double nm = 0.0;
        if (try_norm_filter(P, S.al, nm)) {
            emit("NORM", nm);
            return true;
        }
    }

    // If box is very wide in d or w (e.g. 0c), split before building expensive cert.
    double wk = sub_up(k1, k0), wd = sub_up(d1, d0), ww = sub_up(w1, w0);
    bool keep_norm = try_norm && (S.scaled ? (d1 >= 2.0 || w1 >= 1.0) : (k0 < 1.5 && (d1 >= 1.0 || w1 >= 0.25)));

    // Optional coarser stride with wider analyticity strip (still in (0, 2)) away from d = 0.
    int cand_st = S.stride;
    double cand_rho = S.rho, cand_cap = 0.0, cand_wd = 0.0;
    if (S.stride == 2 && d0 >= 0.0625) {
        cand_st = 4;
        cand_rho = 0.1875;
        cand_cap = (d0 >= 0.25) ? 0x1p-10 : 0x1p-14;
        cand_wd = 0.0625;
    } else if (!S.scaled && S.stride == 4 && S.al >= 0.5 && d0 >= 0.25) {
        cand_st = 8;
        cand_rho = 0.375;
        cand_cap = 0x1p-10;
        cand_wd = 0.25;
    }

    BoxEnv local_env;
    const BoxEnv* env = penv;
    if (!env || !env->ok) {
        if (cand_st > S.stride) {
            local_env = compute_env(B, P, S.al, cand_rho, cand_st, false);
            if (local_env.ok && local_env.eta_quad <= cand_cap) {
                env = &local_env;
                pcert = nullptr;
            }
        }
        if (!env || !env->ok) {
            local_env = compute_env(B, P, S.al, S.rho, S.stride, false);
            if (local_env.ok) env = &local_env;
        }
    }
    if (env && pcert && pcert->stride != env->stride) pcert = nullptr;

    auto try_cert = [&](const Cert& C, const BoxEnv& E, bool allow_n2, PertRes* pr_out) -> bool {
        PertRes pr = eval_pert(B, C, P, E, true);
        if (pr_out) *pr_out = pr;
        if (!pr.ok) return false;
        if (!C.grushin) {
            double mg = dmin(sub_dn(1.0, pr.rho_E), sub_dn(1.0, pr.rho_W));
            if (mg > 0.0) { emit("DIR", mg); return true; }
            return false;
        }
        double g_dn = sub_dn(abs_dn(pr.gP), pr.gP_rad);
        if (!(g_dn > 0.0)) return false;
        double cp = mul_up(E.eps, add_up(C.ep_norm, pr.ep_err));
        double cm = mul_up(E.eps, add_up(C.em_norm, pr.em_err));
        double gt = mul_up(pr.mu_W, mul_up(cp, cm));
        double mg = sub_dn(g_dn, gt);
        if (mg > 0.0) { emit("GRU", mg); return true; }
        double ep_e = add_up(C.err_R, pr.ep_err);
        double em_e = add_up(C.err_R, pr.em_err);
        double gt_floor = mul_dn(pr.mu_W, mul_dn(mul_dn(E.eps, ep_e), mul_dn(E.eps, em_e)));
        if (allow_n2 && g_dn < 0.0625 && g_dn > gt_floor) {
            double cp2 = vec_tail_N2(B, C.ep_hat, C.ep_hat_norm, ep_e,
                                     P, S.al, C.stride, E, false);
            double cm2 = vec_tail_N2(B, C.em_hat, C.em_hat_norm, em_e,
                                     P, S.al, C.stride, E, true);
            if (is_fin(cp2) && is_fin(cm2)) {
                double gt2 = mul_up(pr.mu_W, mul_up(cp2, cm2));
                double mg2 = sub_dn(g_dn, gt2);
                if (mg2 > 0.0) { emit("GRU", mg2); return true; }
            }
        }
        return false;
    };

    bool hits_origin = (d0 == 0.0 && w0 == 0.0);
    PertRes ppr;
    bool tried_p = false;
    if (env && pcert && !hits_origin) {
        tried_p = true;
        if (try_cert(*pcert, *env, true, &ppr)) return true;
    }

    // Upgrade once to coarser stride when entering a wide d0 >= threshold tile.
    if (env && env->stride < cand_st && wd >= cand_wd && !hits_origin) {
        BoxEnv ce = compute_env(B, P, S.al, cand_rho, cand_st, false);
        if (ce.ok && ce.eta_quad <= cand_cap) {
            local_env = ce;
            env = &local_env;
            pcert = nullptr;
            tried_p = false;
            ppr = PertRes{};
        }
    }

    double km = mid(Iv{k0, k1}), dm = mid(Iv{d0, d1}), wm = mid(Iv{w0, w1});
    double dL_w = S.scaled ? ww : (PI_HI * ww / km);
    double dL_k = S.scaled ? 0.0 : (PI_HI * wm * wk / (km * km));
    double hk = 0.5 * wk, hL = 0.5 * (dL_w + dL_k), hd = 0.5 * wd;
    const double xc = S.scaled ? 8.0 : 4.0;

    Cert local_cert;
    const Cert* cur_cert = pcert;
    PertRes cur_pr = ppr;
    bool want_new = !pcert;
    if (tried_p) {
        double rho_half = hk * pcert->ek_norm[0] + hL * pcert->ek_norm[1] + hd * pcert->ek_norm[2];
        if (!ppr.ok) {
            want_new = (depth % 2 == 0) && (rho_half <= 0.875 || (depth % 6 == 0));
        } else if (pcert->grushin) {
            // Rebuild only when quadratic remainder, tail, or distance from p0 dominates gP.
            double g_up = abs_up(ppr.gP), g_dn0 = abs_dn(ppr.gP);
            want_new = (ppr.rho_E > 0.5) || (ppr.gP_rad > 0.25 * g_up) ||
                       (g_dn0 > 0.0 && (ppr.gP_rad > 0.5 * g_dn0 || (depth % 2 == 0)));
        }
    }
    if (env && !hits_origin && want_new) {
        ParamBox P0_iv = a2_param(S, pt(km), pt(dm), pt(wm));
        ParamBox P0 = ParamBox::make_box(S.scaled, pt(km),
                                         cpt(0.0, mid(P0_iv.L.im)), cpt(dm));
        if (build_cert(B, P0, S.al, env->stride, 2, nullptr, nullptr, xc, local_cert)) {
            cur_cert = &local_cert;
            if (try_cert(local_cert, *env, true, &cur_pr)) return true;
            if (local_cert.grushin && env->stride > S.stride &&
                env->eta_quad > 0.125 * abs_up(local_cert.g0)) {
                BoxEnv fe = compute_env(B, P, S.al, S.rho, S.stride, false);
                if (fe.ok) {
                    local_env = fe;
                    env = &local_env;
                    cur_cert = nullptr;
                    cur_pr = PertRes{};
                    if (build_cert(B, P0, S.al, env->stride, 2, nullptr, nullptr, xc, local_cert)) {
                        cur_cert = &local_cert;
                        if (try_cert(local_cert, *env, true, &cur_pr)) return true;
                    }
                }
            } else if (env == penv && env->eps > 0.125) {
                BoxEnv re = compute_env(B, P, S.al, env->rho, env->stride, false);
                if (re.ok) {
                    local_env = re;
                    env = &local_env;
                    if (try_cert(local_cert, *env, true, &cur_pr)) return true;
                }
            }
        }
    }

    if (depth >= 48) {
        err = std::string("A2 ") + S.name + " max depth k=[" + fmt_hex(k0) + "," + fmt_hex(k1) +
              "] d=[" + fmt_hex(d0) + "," + fmt_hex(d1) +
              "] w=[" + fmt_hex(w0) + "," + fmt_hex(w1) + "]";
        return false;
    }

    // Choose split axis: carve out SKIP cleanly at origin; otherwise use Cert sensitivities.
    if (hits_origin) {
        double d_lim, w_lim;
        if (S.skip_kind == 0) { d_lim = SLABS_A1[0].d0; w_lim = SLABS_A1[0].w0; }
        else if (S.skip_kind == 1) {
            double k4 = mul_dn(mul_dn(k0, k0), mul_dn(k0, k0));
            d_lim = k4; w_lim = mul_dn(0.25, k4);
        } else {
            const SlabA1& A = SLABS_A1[S.a1_idx];
            d_lim = A.d0;
            w_lim = div_dn(mul_dn(A.w0, k0), PI_HI);
            while (w_lim > 0.0 && div_up(mul_up(PI_HI, w_lim), k0) > A.w0) {
                w_lim = iv::next_dn(w_lim);
            }
        }
        if (d1 > d_lim && d_lim > d0 && (w1 <= w_lim || d1 / d_lim >= w1 / w_lim)) {
            double m = (d1 <= 4.0 * d_lim) ? d_lim : split_mid(d0, d1);
            if (!is_fin(m)) return false;
            return a2_rec(B, S, k0, k1, d0, m, w0, w1, env, cur_cert, keep_norm, depth + 1, stop, out, err) &&
                   a2_rec(B, S, k0, k1, m, d1, w0, w1, env, cur_cert, keep_norm, depth + 1, stop, out, err);
        }
        if (w1 > w_lim && w_lim > w0) {
            double m = (w1 <= 4.0 * w_lim) ? w_lim : split_mid(w0, w1);
            if (!is_fin(m)) return false;
            return a2_rec(B, S, k0, k1, d0, d1, w0, m, env, cur_cert, keep_norm, depth + 1, stop, out, err) &&
                   a2_rec(B, S, k0, k1, d0, d1, m, w1, env, cur_cert, keep_norm, depth + 1, stop, out, err);
        }
    }
    double sk, sd, sw;
    if (cur_cert && cur_cert->ok && env) {
        double k_r2 = S.scaled ? 2.0 : (km < 0.75 ? 16.0 : 4.0);
        double ck = cur_cert->ek_norm[0] + (S.scaled ? 1.0 : (km < 0.75 ? 16.0 : 2.0)) + 4.0 * hk * k_r2;
        double cL = cur_cert->ek_norm[1] + 0.5;
        double cd = cur_cert->ek_norm[2] + 0.25;
        if (cur_cert->grushin && cur_pr.ok) {
            double gr = mid(cur_pr.gP.re), gi = mid(cur_pr.gP.im);
            double gscale = dmax(hypot_up(gr, gi), 0x1p-16);
            double inv_g = dmin(1.0 / gscale, 16384.0);
            double ep0 = cur_cert->ep_a[0], ep1 = cur_cert->ep_a[1], ep2 = cur_cert->ep_a[2];
            double em0 = cur_cert->em_a[0], em1 = cur_cert->em_a[1], em2 = cur_cert->em_a[2];
            double vem = hk * em0 + hL * em1 + hd * em2;
            double vep = hk * ep0 + hL * ep1 + hd * ep2;
            double rk_base = em0 * vep + ep0 * vem + hk * k_r2;
            if (S.scaled && cur_cert->Jlin < cur_cert->Jcut) rk_base += 0.015625;
            double rL_base = 2.0 * (em1 * vep + ep1 * vem) + 2.0 * hL;
            double rd_base = (em2 * vep + ep2 * vem) + 0.5 * hd;
            ck = dmax(ck, rk_base * inv_g);
            cL = dmax(cL, rL_base * inv_g);
            cd = dmax(cd, rd_base * inv_g);
            double gdn = abs_dn(cur_pr.gP);
            if (gdn < 0.25 * gscale) {
                // dL = i * dw, so Re(g_L * dL) = -Im(g_L) * dw and Im(g_L * dL) = Re(g_L) * dw.
                bool dom_re = ((gr < 0.0 ? -gr : gr) >= (gi < 0.0 ? -gi : gi));
                double gk = dom_re ? mag(cur_cert->g_a[0].re) : mag(cur_cert->g_a[0].im);
                double gL = dom_re ? mag(cur_cert->g_a[1].im) : mag(cur_cert->g_a[1].re);
                double gd = dom_re ? mag(cur_cert->g_a[2].re) : mag(cur_cert->g_a[2].im);
                if (gdn == 0.0) {
                    gk += 0.25 * abs_up(cur_cert->g_a[0]);
                    gL += 0.25 * abs_up(cur_cert->g_a[1]);
                    gd += 0.25 * abs_up(cur_cert->g_a[2]);
                }
                ck = dmax(ck, gk * inv_g);
                cL = dmax(cL, gL * inv_g);
                cd = dmax(cd, gd * inv_g);
            }
        }
        sk = wk * ck + dL_k * cL;
        sd = wd * cd;
        sw = dL_w * cL;
    } else if (S.scaled) {
        sk = wk * 8.0;
        sd = wd * (d0 < 0.0625 ? 8.0 : (d0 < 1.0 ? 2.0 : 0.25));
        sw = ww * (w0 < 0.125 ? 16.0 : (w0 < 0.5 ? 4.0 : 1.0));
    } else {
        sk = wk * 8.0;
        sd = wd * (d0 < 0.125 ? 4.0 : 1.0);
        sw = ww * (w0 < 0.125 ? 16.0 : 8.0);
    }
    int ax = (sd >= sk && sd >= sw) ? 1 : ((sw >= sk) ? 2 : 0);
    if (ax == 0) {
        double m = split_mid(k0, k1); if (!is_fin(m)) return false;
        return a2_rec(B, S, k0, m, d0, d1, w0, w1, env, cur_cert, keep_norm, depth + 1, stop, out, err) &&
               a2_rec(B, S, m, k1, d0, d1, w0, w1, env, cur_cert, keep_norm, depth + 1, stop, out, err);
    } else if (ax == 1) {
        double m = split_mid(d0, d1); if (!is_fin(m)) return false;
        return a2_rec(B, S, k0, k1, d0, m, w0, w1, env, cur_cert, keep_norm, depth + 1, stop, out, err) &&
               a2_rec(B, S, k0, k1, m, d1, w0, w1, env, cur_cert, keep_norm, depth + 1, stop, out, err);
    } else {
        double m = split_mid(w0, w1); if (!is_fin(m)) return false;
        return a2_rec(B, S, k0, k1, d0, d1, w0, m, env, cur_cert, keep_norm, depth + 1, stop, out, err) &&
               a2_rec(B, S, k0, k1, d0, d1, m, w1, env, cur_cert, keep_norm, depth + 1, stop, out, err);
    }
}

bool run_A2(const Basis& B, const std::string& only_name, int n_threads,
            std::ostream& dump, std::string& err) {
    bool matched = false;
    for (const auto& S : SLABS_A2) {
        if (!only_name.empty() && only_name != S.name) continue;
        matched = true;
        int nt = S.nk * S.nd * S.nw;
        std::vector<std::string> outs(nt);
        // Lexicographic (ik, id, iw) so stack-merge collapses w, then d, then k!
        double hk = (S.k1 - S.k0) / static_cast<double>(S.nk);
        double hd = (S.d1 - S.d0) / static_cast<double>(S.nd);
        double hw = (S.w1 - S.w0) / static_cast<double>(S.nw);
        bool ok = run_parallel(nt, n_threads, [&](int idx, std::atomic<bool>& stop, std::string& e) {
            int iw = idx % S.nw;
            int id = (idx / S.nw) % S.nd;
            int ik = idx / (S.nw * S.nd);
            double k0 = (ik == 0) ? S.k0 : S.k0 + ik * hk;
            double k1 = (ik + 1 == S.nk) ? S.k1 : S.k0 + (ik + 1) * hk;
            double d0 = (id == 0) ? S.d0 : S.d0 + id * hd;
            double d1 = (id + 1 == S.nd) ? S.d1 : S.d0 + (id + 1) * hd;
            double w0 = (iw == 0) ? S.w0 : S.w0 + iw * hw;
            double w1 = (iw + 1 == S.nw) ? S.w1 : S.w0 + (iw + 1) * hw;
            bool tn = S.scaled || (S.k0 < 1.5);
            return a2_rec(B, S, k0, k1, d0, d1, w0, w1, nullptr, nullptr, tn, 0, stop, outs[idx], e);
        }, err);
        if (!ok) return false;
        for (const auto& s : outs) dump << s;
    }
    if (!matched) { err = "unknown A2 slab: " + only_name; return false; }
    return true;
}

// ============================================================================
// 9. Part B: 3-site 2nd-order (k, ell)-jet ODE on [10, 26] x [0, 4]
// ============================================================================

// J2: c = (f, f_k, f_l, f_kk/2, f_kl, f_ll/2).
struct J2 {
    Iv c[6];
};

inline J2 j2_zero() noexcept {
    Iv z = pt(0.0);
    return {{z, z, z, z, z, z}};
}
inline J2 j2_const(Iv a) noexcept {
    Iv z = pt(0.0);
    return {{a, z, z, z, z, z}};
}
inline bool is_valid(const J2& a) noexcept {
    for (int i = 0; i < 6; ++i) if (!is_valid(a.c[i])) return false;
    return true;
}
inline J2 operator+(const J2& a, const J2& b) noexcept {
    J2 r;
    for (int i = 0; i < 6; ++i) r.c[i] = a.c[i] + b.c[i];
    return r;
}
inline J2 operator-(const J2& a, const J2& b) noexcept {
    J2 r;
    for (int i = 0; i < 6; ++i) r.c[i] = a.c[i] - b.c[i];
    return r;
}
inline J2 operator*(const J2& a, Iv s) noexcept {
    J2 r;
    for (int i = 0; i < 6; ++i) r.c[i] = a.c[i] * s;
    return r;
}
inline J2 operator*(const J2& a, double s) noexcept {
    J2 r;
    for (int i = 0; i < 6; ++i) r.c[i] = a.c[i] * s;
    return r;
}
inline J2 operator*(const J2& a, const J2& b) noexcept {
    J2 r;
    r.c[0] = a.c[0] * b.c[0];
    r.c[1] = a.c[0] * b.c[1] + a.c[1] * b.c[0];
    r.c[2] = a.c[0] * b.c[2] + a.c[2] * b.c[0];
    r.c[3] = a.c[0] * b.c[3] + a.c[1] * b.c[1] + a.c[3] * b.c[0];
    r.c[4] = a.c[0] * b.c[4] + a.c[1] * b.c[2] + a.c[2] * b.c[1] + a.c[4] * b.c[0];
    r.c[5] = a.c[0] * b.c[5] + a.c[2] * b.c[2] + a.c[5] * b.c[0];
    return r;
}
inline J2 operator/(const J2& a, const J2& b) noexcept {
    J2 r;
    r.c[0] = a.c[0] / b.c[0];
    r.c[1] = (a.c[1] - r.c[0] * b.c[1]) / b.c[0];
    r.c[2] = (a.c[2] - r.c[0] * b.c[2]) / b.c[0];
    r.c[3] = (a.c[3] - r.c[1] * b.c[1] - r.c[0] * b.c[3]) / b.c[0];
    r.c[4] = (a.c[4] - r.c[1] * b.c[2] - r.c[2] * b.c[1] - r.c[0] * b.c[4]) / b.c[0];
    r.c[5] = (a.c[5] - r.c[2] * b.c[2] - r.c[0] * b.c[5]) / b.c[0];
    return r;
}

// Branchless accumulator for verified-finite J2 inputs.
struct J2Acc {
    double nlo[6] = {};
    double hi[6] = {};
    inline void add_mul(const J2& a, const J2& b) noexcept {
        mul_add_fin(nlo[0], hi[0], a.c[0], b.c[0]);
        mul_add_fin(nlo[1], hi[1], a.c[0], b.c[1]);
        mul_add_fin(nlo[1], hi[1], a.c[1], b.c[0]);
        mul_add_fin(nlo[2], hi[2], a.c[0], b.c[2]);
        mul_add_fin(nlo[2], hi[2], a.c[2], b.c[0]);
        mul_add_fin(nlo[3], hi[3], a.c[0], b.c[3]);
        mul_add_fin(nlo[3], hi[3], a.c[1], b.c[1]);
        mul_add_fin(nlo[3], hi[3], a.c[3], b.c[0]);
        mul_add_fin(nlo[4], hi[4], a.c[0], b.c[4]);
        mul_add_fin(nlo[4], hi[4], a.c[1], b.c[2]);
        mul_add_fin(nlo[4], hi[4], a.c[2], b.c[1]);
        mul_add_fin(nlo[4], hi[4], a.c[4], b.c[0]);
        mul_add_fin(nlo[5], hi[5], a.c[0], b.c[5]);
        mul_add_fin(nlo[5], hi[5], a.c[2], b.c[2]);
        mul_add_fin(nlo[5], hi[5], a.c[5], b.c[0]);
    }
    // Specialized for k-only a (a.c[2] == a.c[4] == a.c[5] == 0).
    inline void add_mul_k(const J2& a, const J2& b) noexcept {
        mul_add_fin(nlo[0], hi[0], a.c[0], b.c[0]);
        mul_add_fin(nlo[1], hi[1], a.c[0], b.c[1]);
        mul_add_fin(nlo[1], hi[1], a.c[1], b.c[0]);
        mul_add_fin(nlo[2], hi[2], a.c[0], b.c[2]);
        mul_add_fin(nlo[3], hi[3], a.c[0], b.c[3]);
        mul_add_fin(nlo[3], hi[3], a.c[1], b.c[1]);
        mul_add_fin(nlo[3], hi[3], a.c[3], b.c[0]);
        mul_add_fin(nlo[4], hi[4], a.c[0], b.c[4]);
        mul_add_fin(nlo[4], hi[4], a.c[1], b.c[2]);
        mul_add_fin(nlo[5], hi[5], a.c[0], b.c[5]);
    }
    inline void add_mul_iv(const J2& a, Iv s) noexcept {
        for (int q = 0; q < 6; ++q) mul_add_fin(nlo[q], hi[q], a.c[q], s);
    }
    inline J2 finish() const noexcept {
        J2 r;
        for (int q = 0; q < 6; ++q) r.c[q] = make(-nlo[q], hi[q]);
        return r;
    }
};

// Multiply f by d = {d0, 0, 1, 0, 0, 0}.
inline J2 mul_d(Iv d0, const J2& f) noexcept {
    J2 r;
    r.c[0] = d0 * f.c[0];
    r.c[1] = d0 * f.c[1];
    r.c[2] = d0 * f.c[2] + f.c[0];
    r.c[3] = d0 * f.c[3];
    r.c[4] = d0 * f.c[4] + f.c[1];
    r.c[5] = d0 * f.c[5] + f.c[2];
    return r;
}

// b(k) = csch^2(k): b' = -2 b coth(k), b''/2 = b (3 coth^2(k) - 1).
inline J2 j2_csch2(Iv k_iv) noexcept {
    Iv sh = iv_sinh(k_iv);
    Iv b = 1.0 / sqr(sh);
    Iv th, s2;
    iv_tanh_sech2(k_iv, th, s2);
    Iv coth = 1.0 / th;
    Iv z = pt(0.0);
    return {{b, (-2.0) * (b * coth), z, b * (3.0 * sqr(coth) - 1.0), z, z}};
}

// (tanh(x), sech^2(x)) for x = x0 + x1 * (k - k_ref) (affine in k, indep. of l).
inline void j2_tanh_sech2_k(Iv x0, Iv x1, J2& th_j, J2& s2_j) noexcept {
    Iv th, s2;
    iv_tanh_sech2(x0, th, s2);
    Iv x1sq = sqr(x1);
    Iv z = pt(0.0);
    th_j = {{th, x1 * s2, z, -(x1sq * th * s2), z, z}};
    s2_j = {{s2, (-2.0) * (x1 * th * s2), z, x1sq * s2 * (2.0 * sqr(th) - s2), z, z}};
}

constexpr double SIG_B = 4.0;
constexpr double INV_SIG_B = 0.25;
constexpr int P_ODE = 12;

bool sech2_taylor(Iv x0, Iv x1, const J2& dtau, const J2& b_j, int ord, J2* a_out) noexcept {
    J2 th[P_ODE + 1], s2[P_ODE + 1];
    j2_tanh_sech2_k(x0, x1, th[0], s2[0]);
    if (!is_valid(th[0]) || !is_valid(s2[0])) return false;
    for (int m = 0; m < ord; ++m) {
        Iv inv = iv::INV_N[m];
        th[m + 1] = (dtau * s2[m]) * inv;
        J2Acc sum;
        for (int i = 0; i <= m; ++i) sum.add_mul_k(th[i], s2[m - i]);
        s2[m + 1] = (dtau * sum.finish()) * (inv * (-2.0));
        if (!is_valid(th[m + 1]) || !is_valid(s2[m + 1])) return false;
    }
    a_out[0] = s2[0] + b_j;
    for (int m = 1; m <= ord; ++m) a_out[m] = s2[m];
    return is_valid(a_out[0]);
}

bool ode_step_3site(Iv k_iv, Iv d0, const J2& b_j,
                    Iv t0, Iv t1, Iv dt0, Iv dt1, int ord,
                    J2 S[8][8]) noexcept {
    Iv z = pt(0.0);
    J2 dtau{{dt0, dt1, z, z, z, z}};
    J2 dt_inv = dtau * INV_SIG_B;
    J2 dt_sig = dtau * SIG_B;
    if (!is_valid(dtau) || !is_valid(d0) || !is_valid(b_j)) return false;

    Iv u01{0.0, 1.0};
    Iv te0 = t0 + u01 * dt0;
    Iv te1 = t1 + u01 * dt1;
    J2 ae[3][P_ODE + 1];
    for (int s = 0; s < 3; ++s) {
        int nn = s - 1;
        J2 th_tmp;
        j2_tanh_sech2_k(te0 - k_iv * static_cast<double>(nn),
                        te1 - pt(static_cast<double>(nn)), th_tmp, ae[s][0]);
        ae[s][0] = ae[s][0] + b_j;
        if (!is_valid(ae[s][0])) return false;
    }
    J2 qm = dt_sig * ae[0][0];
    J2 q0 = dt_sig * ae[1][0];
    J2 qp = dt_sig * ae[2][0];
    bool dt_const = (dt1.lo == 0.0 && dt1.hi == 0.0);
    Iv dti0 = dt0 * INV_SIG_B;

    J2 Yenc[8][6], GY[8][6];
    for (int r = 0; r < 8; ++r)
        for (int c = 0; c < 6; ++c)
            Yenc[r][c] = (r == c) ? j2_const(pt(1.0)) : j2_zero();

    bool pic_ok = false;
    for (int it = 0; it < 20; ++it) {
        for (int c = 0; c < 6; ++c) {
            if (dt_const) {
                GY[0][c] = Yenc[1][c] * dti0;
                GY[2][c] = Yenc[3][c] * dti0;
                GY[4][c] = Yenc[5][c] * dti0;
                GY[6][c] = Yenc[7][c] * dti0;
            } else {
                GY[0][c] = dt_inv * Yenc[1][c];
                GY[2][c] = dt_inv * Yenc[3][c];
                GY[4][c] = dt_inv * Yenc[5][c];
                GY[6][c] = dt_inv * Yenc[7][c];
            }
            J2Acc am, a0_, ap;
            am.add_mul_k(qm, Yenc[0][c]);
            a0_.add_mul_k(q0, Yenc[2][c]);
            ap.add_mul_k(qp, Yenc[4][c]);
            J2 fm = am.finish(), f0 = a0_.finish(), fp = ap.finish();
            GY[1][c] = f0 - mul_d(d0, fm);
            GY[3][c] = fm - mul_d(d0, f0) + fp;
            GY[5][c] = f0 - mul_d(d0, fp);
            GY[7][c] = fp;
        }
        bool all_in = true;
        for (int r = 0; r < 8; ++r) {
            for (int c = 0; c < 6; ++c) {
                for (int q = 0; q < 6; ++q) {
                    Iv rhs = u01 * GY[r][c].c[q];
                    if (r == c && q == 0) rhs = rhs + 1.0;
                    if (!is_valid(rhs)) return false;
                    if (!strict_in(rhs, Yenc[r][c].c[q])) {
                        all_in = false;
                        Iv h = hull(rhs, Yenc[r][c].c[q]);
                        double w = sub_up(h.hi, h.lo);
                        double pad = add_up(mul_up(0.25, w), 0x1p-40);
                        Yenc[r][c].c[q] = make(sub_dn(h.lo, pad), add_up(h.hi, pad));
                        if (!is_valid(Yenc[r][c].c[q])) return false;
                    }
                }
            }
        }
        if (all_in) { pic_ok = true; break; }
    }
    if (!pic_ok) return false;

    auto run_taylor = [&](const J2 a_arr[3][P_ODE + 1], int max_m,
                          J2 Y[P_ODE + 2][8][6]) -> bool {
        J2 qa[3][P_ODE + 1];
        for (int s = 0; s < 3; ++s)
            for (int m = 0; m < max_m; ++m) {
                qa[s][m] = dt_sig * a_arr[s][m];
                if (!is_valid(qa[s][m])) return false;
            }
        for (int m = 0; m < max_m; ++m) {
            Iv inv = iv::INV_N[m];
            Iv dti_m = dti0 * inv;
            for (int c = 0; c < 6; ++c) {
                if (dt_const) {
                    Y[m + 1][0][c] = Y[m][1][c] * dti_m;
                    Y[m + 1][2][c] = Y[m][3][c] * dti_m;
                    Y[m + 1][4][c] = Y[m][5][c] * dti_m;
                    Y[m + 1][6][c] = Y[m][7][c] * dti_m;
                } else {
                    Y[m + 1][0][c] = (dt_inv * Y[m][1][c]) * inv;
                    Y[m + 1][2][c] = (dt_inv * Y[m][3][c]) * inv;
                    Y[m + 1][4][c] = (dt_inv * Y[m][5][c]) * inv;
                    Y[m + 1][6][c] = (dt_inv * Y[m][7][c]) * inv;
                }
                J2Acc am, a0_, ap;
                for (int i = 0; i <= m; ++i) {
                    am.add_mul_k(qa[0][i], Y[m - i][0][c]);
                    a0_.add_mul_k(qa[1][i], Y[m - i][2][c]);
                    ap.add_mul_k(qa[2][i], Y[m - i][4][c]);
                }
                J2 fm = am.finish(), f0 = a0_.finish(), fp = ap.finish();
                Y[m + 1][1][c] = (f0 - mul_d(d0, fm)) * inv;
                Y[m + 1][3][c] = (fm - mul_d(d0, f0) + fp) * inv;
                Y[m + 1][5][c] = (f0 - mul_d(d0, fp)) * inv;
                Y[m + 1][7][c] = fp * inv;
                for (int r = 0; r < 8; ++r) {
                    if (!is_valid(Y[m + 1][r][c])) return false;
                }
            }
        }
        return true;
    };

    for (int s = 0; s < 3; ++s) {
        int nn = s - 1;
        if (!sech2_taylor(te0 - k_iv * static_cast<double>(nn),
                          te1 - pt(static_cast<double>(nn)), dtau, b_j, ord, ae[s]))
            return false;
    }
    J2 Yr[P_ODE + 2][8][6];
    for (int r = 0; r < 8; ++r)
        for (int c = 0; c < 6; ++c)
            Yr[0][r][c] = Yenc[r][c];
    if (!run_taylor(ae, ord + 1, Yr)) return false;

    J2 a0[3][P_ODE + 1];
    for (int s = 0; s < 3; ++s) {
        int nn = s - 1;
        if (!sech2_taylor(t0 - k_iv * static_cast<double>(nn),
                          t1 - pt(static_cast<double>(nn)), dtau, b_j, ord - 1, a0[s]))
            return false;
    }
    J2 Y0[P_ODE + 2][8][6];
    for (int r = 0; r < 8; ++r)
        for (int c = 0; c < 6; ++c)
            Y0[0][r][c] = (r == c) ? j2_const(pt(1.0)) : j2_zero();
    if (!run_taylor(a0, ord, Y0)) return false;

    for (int r = 0; r < 8; ++r) {
        for (int c = 0; c < 6; ++c) {
            J2 acc = Yr[ord + 1][r][c];
            for (int m = ord; m >= 0; --m) acc = acc + Y0[m][r][c];
            if (!is_valid(acc)) return false;
            S[r][c] = acc;
        }
        S[r][6] = j2_zero();
        S[r][7] = j2_zero();
    }
    S[6][6] = j2_const(pt(1.0));
    S[6][7] = dt_inv;
    S[7][7] = j2_const(pt(1.0));
    return true;
}

bool cert_inv8(const double U[8][8], Iv V_iv[8][8]) noexcept {
    double M[8][8], V[8][8];
    for (int i = 0; i < 8; ++i)
        for (int j = 0; j < 8; ++j) {
            if (!is_fin(U[i][j])) return false;
            M[i][j] = U[i][j];
            V[i][j] = (i == j) ? 1.0 : 0.0;
        }
    for (int col = 0; col < 8; ++col) {
        int piv = col;
        double best = M[col][col] < 0.0 ? -M[col][col] : M[col][col];
        for (int r = col + 1; r < 8; ++r) {
            double v = M[r][col] < 0.0 ? -M[r][col] : M[r][col];
            if (v > best) { best = v; piv = r; }
        }
        if (!(best > 0x1p-100)) return false;
        if (piv != col) {
            for (int c = 0; c < 8; ++c) {
                std::swap(M[col][c], M[piv][c]);
                std::swap(V[col][c], V[piv][c]);
            }
        }
        double inv = 1.0 / M[col][col];
        for (int c = col; c < 8; ++c) M[col][c] *= inv;
        for (int c = 0; c < 8; ++c) V[col][c] *= inv;
        for (int r = 0; r < 8; ++r) {
            if (r == col) continue;
            double f = M[r][col];
            for (int c = col + 1; c < 8; ++c) M[r][c] -= f * M[col][c];
            for (int c = 0; c < 8; ++c) V[r][c] -= f * V[col][c];
        }
    }
    for (int i = 0; i < 8; ++i)
        for (int j = 0; j < 8; ++j)
            if (!is_fin(V[i][j])) return false;
    double r_inf = 0.0, v_inf = 0.0;
    for (int i = 0; i < 8; ++i) {
        double rs = 0.0, vs = 0.0;
        for (int j = 0; j < 8; ++j) {
            if (!is_fin(V[i][j])) return false;
            vs = add_up(vs, V[i][j] < 0.0 ? -V[i][j] : V[i][j]);
            double nlo = (i == j) ? -1.0 : 0.0;
            double hi = (i == j) ? 1.0 : 0.0;
            for (int k = 0; k < 8; ++k) fma_pt_fin(nlo, hi, -V[i][k], U[k][j]);
            Iv z = make(-nlo, hi);
            if (!is_valid(z)) return false;
            rs = add_up(rs, mag(z));
        }
        r_inf = dmax(r_inf, rs);
        v_inf = dmax(v_inf, vs);
    }
    if (!(r_inf < 0.125)) return false;
    double err = mul_up(div_up(r_inf, sub_dn(1.0, r_inf)), v_inf);
    Iv e = sym(err);
    for (int i = 0; i < 8; ++i)
        for (int j = 0; j < 8; ++j)
            V_iv[i][j] = pt(V[i][j]) + e;
    return is_fin(err);
}

bool lohner_advance(const J2 S[8][8], double U[8][8], J2 Z[8][6]) noexcept {
    J2 SU[8][8];
    double U_new[8][8];
    for (int i = 0; i < 8; ++i) {
        int kmax = (i < 6) ? 6 : 8;
        for (int j = 0; j < 8; ++j) {
            J2Acc acc;
            for (int k = 0; k < kmax; ++k) {
                double u = U[k][j];
                if (u != 0.0) acc.add_mul_iv(S[i][k], pt(u));
            }
            SU[i][j] = acc.finish();
            if (!is_valid(SU[i][j])) return false;
            U_new[i][j] = mid(SU[i][j].c[0]);
        }
    }
    Iv V[8][8];
    if (!cert_inv8(U_new, V)) return false;
    J2 D[8][8];
    for (int i = 0; i < 8; ++i) {
        for (int j = 0; j < 8; ++j) {
            J2Acc acc;
            for (int k = 0; k < 8; ++k) acc.add_mul_iv(SU[k][j], V[i][k]);
            D[i][j] = acc.finish();
            if (!is_valid(D[i][j])) return false;
        }
    }
    J2 Zn[8][6];
    for (int i = 0; i < 8; ++i) {
        for (int j = 0; j < 6; ++j) {
            J2Acc acc;
            for (int k = 0; k < 8; ++k) acc.add_mul(D[i][k], Z[k][j]);
            Zn[i][j] = acc.finish();
            if (!is_valid(Zn[i][j])) return false;
        }
    }
    for (int i = 0; i < 8; ++i) {
        for (int j = 0; j < 8; ++j) U[i][j] = U_new[i][j];
        for (int j = 0; j < 6; ++j) Z[i][j] = Zn[i][j];
    }
    return true;
}

bool inv4_j2(const J2 A[4][4], J2 R[4][4]) noexcept {
    J2 M[4][4];
    for (int i = 0; i < 4; ++i)
        for (int j = 0; j < 4; ++j) {
            M[i][j] = A[i][j];
            R[i][j] = (i == j) ? j2_const(pt(1.0)) : j2_zero();
        }
    for (int col = 0; col < 4; ++col) {
        if (!iv::nonzero(M[col][col].c[0])) return false;
        J2 inv = j2_const(pt(1.0)) / M[col][col];
        for (int c = col; c < 4; ++c) M[col][c] = M[col][c] * inv;
        for (int c = 0; c < 4; ++c) R[col][c] = R[col][c] * inv;
        for (int r = 0; r < 4; ++r) {
            if (r == col) continue;
            J2 f = M[r][col];
            for (int c = col + 1; c < 4; ++c) M[r][c] = M[r][c] - f * M[col][c];
            for (int c = 0; c < 4; ++c) R[r][c] = R[r][c] - f * R[col][c];
        }
    }
    for (int i = 0; i < 4; ++i)
        for (int j = 0; j < 4; ++j)
            if (!is_valid(R[i][j])) return false;
    return true;
}

template <int R, int C>
double mat_inf_comp(const J2 M[R][C], int q) noexcept {
    double mx = 0.0;
    for (int i = 0; i < R; ++i) {
        double s = 0.0;
        for (int j = 0; j < C; ++j) s = add_up(s, mag(M[i][j].c[q]));
        mx = dmax(mx, s);
    }
    return mx;
}

struct Res3 {
    bool ok = false;
    J2 t3, p3, F3;
    double q3_up = qnan();
    double dq3_up = qnan();
    double Bo_up = qnan();
};

Res3 finish_from_X(const J2 X[8][6], const J2* t3_in = nullptr, const J2* p3_in = nullptr) noexcept {
    Res3 out;
    // Shifted rows m = -1, 0, 1 correspond to i = 0, 1, 2 -> rows 2..7.
    static constexpr int CI[2] = {2, 3};
    static constexpr int OI[4] = {0, 1, 4, 5};
    J2 C3[2][2], P3[2][4], R3[4][2], Bo[4][4];
    for (int i = 0; i < 2; ++i)
        for (int j = 0; j < 2; ++j) C3[i][j] = X[CI[i] + 2][CI[j]];
    for (int i = 0; i < 2; ++i)
        for (int j = 0; j < 4; ++j) P3[i][j] = X[CI[i] + 2][OI[j]];
    for (int i = 0; i < 4; ++i)
        for (int j = 0; j < 2; ++j) R3[i][j] = X[OI[i] + 2][CI[j]];
    for (int i = 0; i < 4; ++i)
        for (int j = 0; j < 4; ++j) Bo[i][j] = X[OI[i] + 2][OI[j]];

    out.t3 = t3_in ? *t3_in : (C3[0][0] + C3[1][1]);
    out.p3 = p3_in ? *p3_in : (C3[0][0] * C3[1][1] - C3[0][1] * C3[1][0]);

    // Q(z) = PR + z PBR + z^2 (PB) (I - z Bo)^{-1} (BR)
    J2 PR[2][2], PB[2][4], BR[4][2], PBR[2][2];
    for (int i = 0; i < 2; ++i)
        for (int j = 0; j < 2; ++j) {
            J2 s = j2_zero();
            for (int k = 0; k < 4; ++k) s = s + P3[i][k] * R3[k][j];
            PR[i][j] = s;
        }
    for (int i = 0; i < 2; ++i)
        for (int j = 0; j < 4; ++j) {
            J2 s = j2_zero();
            for (int k = 0; k < 4; ++k) s = s + P3[i][k] * Bo[k][j];
            PB[i][j] = s;
        }
    for (int i = 0; i < 4; ++i)
        for (int j = 0; j < 2; ++j) {
            J2 s = j2_zero();
            for (int k = 0; k < 4; ++k) s = s + Bo[i][k] * R3[k][j];
            BR[i][j] = s;
        }
    for (int i = 0; i < 2; ++i)
        for (int j = 0; j < 2; ++j) {
            J2 s = j2_zero();
            for (int k = 0; k < 4; ++k) s = s + PB[i][k] * R3[k][j];
            PBR[i][j] = s;
        }

    double nC = mat_inf_comp<2, 2>(C3, 0), dC = mat_inf_comp<2, 2>(C3, 2);
    double nB = mat_inf_comp<4, 4>(Bo, 0), dB = mat_inf_comp<4, 4>(Bo, 2);
    double nPR = mat_inf_comp<2, 2>(PR, 0), dPR = mat_inf_comp<2, 2>(PR, 2);
    double nPB = mat_inf_comp<2, 4>(PB, 0), dPB = mat_inf_comp<2, 4>(PB, 2);
    double nBR = mat_inf_comp<4, 2>(BR, 0), dBR = mat_inf_comp<4, 2>(BR, 2);
    double nPBR = mat_inf_comp<2, 2>(PBR, 0), dPBR = mat_inf_comp<2, 2>(PBR, 2);
    out.Bo_up = nB;
    if (!(nB < 0.25)) return out;
    double res = div_up(1.0, sub_dn(1.0, mul_up(2.0, nB)));
    // Split Q(z) = PR + Qr(z), Qr(z) = z PBR + z^2 (PB) (I - z Bo)^{-1} (BR).
    // det(I - z C3 - z^2 PR) - det(I - z C3) = -z^2 c2 + z^3 c3 + z^4 c4.
    J2 c2 = PR[0][0] + PR[1][1];
    J2 c3 = C3[0][0] * PR[1][1] + C3[1][1] * PR[0][0]
            - C3[0][1] * PR[1][0] - C3[1][0] * PR[0][1];
    J2 c4 = PR[0][0] * PR[1][1] - PR[0][1] * PR[1][0];
    double poly_q = add_up(add_up(mul_up(4.0, mag(c2.c[0])), mul_up(8.0, mag(c3.c[0]))),
                           mul_up(16.0, mag(c4.c[0])));
    double poly_dq = add_up(add_up(mul_up(4.0, mag(c2.c[2])), mul_up(8.0, mag(c3.c[2]))),
                            mul_up(16.0, mag(c4.c[2])));
    double nQr = add_up(mul_up(2.0, nPBR),
                        mul_up(4.0, mul_up(mul_up(nPB, res), nBR)));
    double d_res = mul_up(2.0, mul_up(mul_up(res, dB), res));
    double dQr = add_up(mul_up(2.0, dPBR),
                        mul_up(4.0, add_up(add_up(mul_up(mul_up(dPB, res), nBR),
                                                  mul_up(mul_up(nPB, d_res), nBR)),
                                           mul_up(mul_up(nPB, res), dBR))));
    double nA1 = add_up(add_up(1.0, mul_up(2.0, nC)), mul_up(4.0, nPR));
    double dA1 = add_up(mul_up(2.0, dC), mul_up(4.0, dPR));
    double nWr = mul_up(4.0, nQr);
    double dWr = mul_up(4.0, dQr);
    out.q3_up = add_up(poly_q, mul_up(nWr, add_up(mul_up(2.0, nA1), nWr)));
    out.dq3_up = add_up(poly_dq, mul_up(2.0, add_up(add_up(mul_up(dA1, nWr), mul_up(nA1, dWr)),
                                                    mul_up(nWr, dWr))));

    J2 IpB[4][4], invB[4][4];
    for (int i = 0; i < 4; ++i)
        for (int j = 0; j < 4; ++j)
            IpB[i][j] = (i == j) ? (Bo[i][j] + j2_const(pt(1.0))) : Bo[i][j];
    if (!inv4_j2(IpB, invB)) return out;
    J2 Qm[2][2];
    for (int i = 0; i < 2; ++i) {
        for (int j = 0; j < 2; ++j) {
            J2 qij = j2_zero();
            for (int a = 0; a < 4; ++a)
                for (int b = 0; b < 4; ++b)
                    qij = qij + P3[i][a] * invB[a][b] * R3[b][j];
            Qm[i][j] = qij;
        }
    }
    // det(I + C3 - Qm) = (1 + t3 + p3) - tr(Qm) - (C00 Q11 + C11 Q00 - C01 Q10 - C10 Q01) + det(Qm).
    out.F3 = j2_const(pt(1.0)) + out.t3 + out.p3
             - (Qm[0][0] + Qm[1][1])
             - (C3[0][0] * Qm[1][1] + C3[1][1] * Qm[0][0]
                - C3[0][1] * Qm[1][0] - C3[1][0] * Qm[0][1])
             + (Qm[0][0] * Qm[1][1] - Qm[0][1] * Qm[1][0]);
    out.ok = is_valid(out.t3) && is_valid(out.p3) && is_valid(out.F3) &&
             is_fin(out.q3_up) && is_fin(out.dq3_up);
    return out;
}

// High-accuracy full 3-site integrator (used for BP points).
Res3 eval_3site_exact(Iv k_iv, Iv l_iv) noexcept {
    Res3 out;
    if (!is_valid(k_iv) || !is_valid(l_iv) || k_iv.lo < 10.0 || k_iv.hi > 32.0) return out;
    Iv z = pt(0.0), d0 = l_iv + 2.0;
    J2 b_j = j2_csch2(k_iv);
    double U[8][8] = {};
    J2 Z[8][6];
    for (int i = 0; i < 8; ++i) {
        U[i][i] = 1.0;
        for (int j = 0; j < 6; ++j) Z[i][j] = (i == j) ? j2_const(pt(1.0)) : j2_zero();
    }
    Iv L1 = 0.5 * k_iv - 5.0;
    int n_out = std::max(1, static_cast<int>(L1.hi * 4.0) + 1);
    int n1 = 1;
    while (n1 < n_out) n1 *= 2;
    double h1 = 1.0 / static_cast<double>(n1);
    Iv dt0_1 = L1 * h1, dt1_1 = pt(0.5 * h1);
    J2 S[8][8];
    for (int s = 0; s < n1; ++s) {
        double ss = static_cast<double>(s) * h1;
        double c_k = -0.5 * (1.0 - ss);
        if (!ode_step_3site(k_iv, d0, b_j, c_k * k_iv - 5.0 * ss, pt(c_k), dt0_1, dt1_1, 10, S) ||
            !lohner_advance(S, U, Z)) return out;
    }
    constexpr int n2 = 128;
    constexpr double h2 = 10.0 * 0x1p-7;
    for (int s = 0; s < n2; ++s) {
        double t0 = -5.0 + static_cast<double>(s) * h2;
        if (!ode_step_3site(k_iv, d0, b_j, pt(t0), z, pt(h2), z, 12, S) ||
            !lohner_advance(S, U, Z)) return out;
    }
    for (int s = 0; s < n1; ++s) {
        double ss = static_cast<double>(s) * h1;
        if (!ode_step_3site(k_iv, d0, b_j, 5.0 + L1 * ss, pt(0.5 * ss), dt0_1, dt1_1, 10, S) ||
            !lohner_advance(S, U, Z)) return out;
    }
    J2 X[8][6];
    for (int r = 0; r < 8; ++r)
        for (int c = 0; c < 6; ++c) {
            J2Acc acc;
            for (int k = 0; k < 8; ++k) acc.add_mul_iv(Z[k][c], pt(U[r][k]));
            X[r][c] = acc.finish();
        }
    return finish_from_X(X);
}

// Middle segment [-T0, T0] transfer (8x6 block; cols 6,7 are exact [[1, 2*T0/4], [0, 1]]).
bool eval_mid_3site(Iv k_iv, Iv l_iv, double T0, int n2, int ord, J2 X2[8][6]) noexcept {
    Iv z = pt(0.0), d0 = l_iv + 2.0;
    J2 b_j = j2_csch2(k_iv);
    double U[8][8] = {};
    J2 Z[8][6];
    for (int i = 0; i < 8; ++i) {
        U[i][i] = 1.0;
        for (int j = 0; j < 6; ++j) Z[i][j] = (i == j) ? j2_const(pt(1.0)) : j2_zero();
    }
    double h2 = (2.0 * T0) / static_cast<double>(n2);  // exact dyadic (n2 power of 2)
    J2 S[8][8];
    for (int s = 0; s < n2; ++s) {
        double t0 = -T0 + static_cast<double>(s) * h2;
        if (!ode_step_3site(k_iv, d0, b_j, pt(t0), z, pt(h2), z, ord, S) ||
            !lohner_advance(S, U, Z)) return false;
    }
    for (int r = 0; r < 8; ++r)
        for (int c = 0; c < 6; ++c) {
            J2Acc acc;
            for (int k = 0; k < 8; ++k) acc.add_mul_iv(Z[k][c], pt(U[r][k]));
            X2[r][c] = acc.finish();
            if (!is_valid(X2[r][c])) return false;
        }
    return true;
}

// Multiply block-lower-triangular A (8x6 plus [[1, a67], [0, 1]] in cols 6,7) by B (8x6).
bool mul_blt(const J2 A[8][6], const J2& a67, const J2 B[8][6], J2 out[8][6]) noexcept {
    for (int r = 0; r < 8; ++r) {
        for (int c = 0; c < 6; ++c) {
            J2Acc acc;
            for (int k = 0; k < 6; ++k) acc.add_mul(A[r][k], B[k][c]);
            J2 v = acc.finish();
            if (r == 6) v = v + B[6][c] + a67 * B[7][c];
            else if (r == 7) v = v + B[7][c];
            if (!is_valid(v)) return false;
            out[r][c] = v;
        }
    }
    return true;
}

// Apply diag_4(F(L)) on the left of X (8x6): row 2s += (L/SIG_B) * row (2s+1).
void apply_free_left(const J2& L_div_sig, J2 X[8][6]) noexcept {
    for (int s = 0; s < 4; ++s)
        for (int c = 0; c < 6; ++c)
            X[2 * s][c] = X[2 * s][c] + L_div_sig * X[2 * s + 1][c];
}

// Wing transfer W on [-k/2, -T0] (is_right=false) or [T0, k/2] (is_right=true)
// in the global free-flight frame Y(u) = F(u * L1) W(u), so X_wing = F(L1) * W.
// Cols 6, 7 of W are exact I_2.
bool eval_wing_picard(Iv k_iv, Iv l_iv, double T0, bool is_right, J2 W[8][6]) noexcept {
    Iv z = pt(0.0), d0 = l_iv + 2.0;
    J2 b_j = j2_csch2(k_iv);
    Iv L1 = 0.5 * k_iv - T0;
    if (!(L1.lo >= 0.0)) return false;
    int n_need = std::max(1, static_cast<int>(L1.hi * 2.0) + 1);
    int n1 = 1;
    while (n1 < n_need) n1 *= 2;
    double h = 1.0 / static_cast<double>(n1);
    J2 dtau{{L1 * h, pt(0.5 * h), z, z, z, z}};
    J2 dt_sig = dtau * SIG_B;
    Iv u01{0.0, 1.0};
    J2 zero_j = j2_zero();

    for (int r = 0; r < 8; ++r)
        for (int c = 0; c < 6; ++c)
            W[r][c] = (r == c) ? j2_const(pt(1.0)) : zero_j;

    for (int s = 0; s < n1; ++s) {
        double u0 = static_cast<double>(s) * h, u1 = static_cast<double>(s + 1) * h;
        Iv u_iv{u0, u1};
        Iv tau1 = (!is_right) ? ((-0.5) * (1.0 - u_iv)) : (0.5 * u_iv);
        // tau(u, k) - n*k is bilinear in (u, k), so its range is the hull of the 4 corners.
        auto x_corner = [&](double u, double k, int nn) noexcept -> Iv {
            Iv ku = pt(k);
            Iv tau = (!is_right) ? (pt(-0.5 * (1.0 - u)) * ku - pt(T0 * u))
                                 : (pt(0.5 * u) * ku + pt(T0 * (1.0 - u)));
            return tau - ku * static_cast<double>(nn);
        };
        J2 t_inv{{(u_iv * L1) * INV_SIG_B, u_iv * (0.5 * INV_SIG_B), z, z, z, z}};
        J2 qa[3];
        for (int j = 0; j < 3; ++j) {
            int nn = j - 1;
            Iv x0 = hull(hull(x_corner(u0, k_iv.lo, nn), x_corner(u0, k_iv.hi, nn)),
                         hull(x_corner(u1, k_iv.lo, nn), x_corner(u1, k_iv.hi, nn)));
            J2 th_tmp, s2_tmp;
            j2_tanh_sech2_k(x0, tau1 - pt(static_cast<double>(nn)), th_tmp, s2_tmp);
            qa[j] = dt_sig * (s2_tmp + b_j);
            if (!is_valid(qa[j])) return false;
        }
        J2 Ws[8][6], QW[8][6];
        for (int r = 0; r < 8; ++r)
            for (int c = 0; c < 6; ++c)
                Ws[r][c] = (r == c) ? j2_const(pt(1.0)) : zero_j;
        bool ok = false;
        for (int it = 0; it < 16; ++it) {
            for (int c = 0; c < 6; ++c) {
                J2 qm = Ws[0][c] + t_inv * Ws[1][c];
                J2 q0 = Ws[2][c] + t_inv * Ws[3][c];
                J2 qp = Ws[4][c] + t_inv * Ws[5][c];
                J2 fm = qa[0] * qm;
                J2 f0 = qa[1] * q0;
                J2 fp = qa[2] * qp;
                J2 g0 = f0 - mul_d(d0, fm);
                J2 g1 = fm - mul_d(d0, f0) + fp;
                J2 g2 = f0 - mul_d(d0, fp);
                J2 g3 = fp;
                QW[0][c] = (t_inv * g0) * (-1.0); QW[1][c] = g0;
                QW[2][c] = (t_inv * g1) * (-1.0); QW[3][c] = g1;
                QW[4][c] = (t_inv * g2) * (-1.0); QW[5][c] = g2;
                QW[6][c] = (t_inv * g3) * (-1.0); QW[7][c] = g3;
            }
            bool all_in = true;
            for (int r = 0; r < 8; ++r)
                for (int c = 0; c < 6; ++c)
                    for (int q = 0; q < 6; ++q) {
                        Iv rhs = u01 * QW[r][c].c[q];
                        if (r == c && q == 0) rhs = rhs + 1.0;
                        if (!is_valid(rhs)) return false;
                        if (!strict_in(rhs, Ws[r][c].c[q])) {
                            all_in = false;
                            Iv hl = hull(rhs, Ws[r][c].c[q]);
                            double pad = add_up(mul_up(0.25, sub_up(hl.hi, hl.lo)), 0x1p-40);
                            Ws[r][c].c[q] = make(sub_dn(hl.lo, pad), add_up(hl.hi, pad));
                            if (!is_valid(Ws[r][c].c[q])) return false;
                        }
                    }
            if (all_in) { ok = true; break; }
        }
        if (!ok) return false;
        J2 Wn[8][6];
        if (!mul_blt(Ws, zero_j, W, Wn)) return false;
        for (int r = 0; r < 8; ++r)
            for (int c = 0; c < 6; ++c) W[r][c] = Wn[r][c];
    }
    return true;
}

// Apply diag_3(F(L)) on the right of X (8x6): col (2s+1) += (L/SIG_B) * col 2s.
void apply_free_right(const J2& L_div_sig, J2 X[8][6]) noexcept {
    for (int r = 0; r < 8; ++r)
        for (int s = 0; s < 3; ++s)
            X[r][2 * s + 1] = X[r][2 * s + 1] + X[r][2 * s] * L_div_sig;
}

Res3 eval_3site_with_mid(Iv k_iv, Iv l_iv, double T0, const J2 X2[8][6]) noexcept {
    Res3 bad;
    J2 W1[8][6], W3[8][6], T1[8][6], M[8][6];
    if (!eval_wing_picard(k_iv, l_iv, T0, false, W1)) return bad;
    if (!eval_wing_picard(k_iv, l_iv, T0, true, W3)) return bad;
    Iv z = pt(0.0);
    J2 L1_s{{(0.5 * k_iv - T0) * INV_SIG_B, pt(0.5 * INV_SIG_B), z, z, z, z}};
    // Factor F(L1) * W1 = W1_t * F(L1), W1_t = I + F(L1) * (W1 - I) * F(-L1),
    // so X = F(L1) * M * F(L1) with M = W3 * X2 * W1_t, avoiding L1 wrapping in t3, p3.
    for (int i = 0; i < 6; ++i) W1[i][i] = W1[i][i] - j2_const(pt(1.0));
    apply_free_left(L1_s, W1);
    apply_free_right(L1_s * (-1.0), W1);
    for (int i = 0; i < 6; ++i) W1[i][i] = W1[i][i] + j2_const(pt(1.0));
    J2 x2_67 = j2_const(pt(2.0 * T0 * INV_SIG_B));
    if (!mul_blt(X2, x2_67, W1, T1)) return bad;
    if (!mul_blt(W3, j2_zero(), T1, M)) return bad;
    // C3 = F(L1) * M[4..5, 2..3] * F(L1): tr = m00 + m11 + 2*L1_s*m10, det = det(M_10).
    J2 t3 = M[4][2] + M[5][3] + (L1_s * 2.0) * M[5][2];
    J2 p3 = M[4][2] * M[5][3] - M[4][3] * M[5][2];
    apply_free_left(L1_s, M);
    apply_free_right(L1_s, M);
    return finish_from_X(M, &t3, &p3);
}

inline void app_iv(std::string& s, Iv x) {
    s += " " + fmt_hex(x.lo) + " " + fmt_hex(x.hi);
}

bool b_k_rec(double k0, double k1, double l0, double l1, double T0,
             const J2 X2[8][6], const J2 X2m[8][6],
             std::atomic<bool>& stop, std::string& out) {
    if (stop.load(std::memory_order_relaxed)) return false;
    double wk = sub_up(k1, k0), wl = sub_up(l1, l0);
    Res3 rb = eval_3site_with_mid(Iv{k0, k1}, Iv{l0, l1}, T0, X2);
    bool good = false;
    if (rb.ok) {
        double hk = 0.5 * wk, hl = 0.5 * wl;
        auto wid = [](Iv x) { return sub_up(x.hi, x.lo); };
        double wt = hk * wid(rb.t3.c[1]) + hl * wid(rb.t3.c[2]);
        double wp = hk * wid(rb.p3.c[1]) + hl * wid(rb.p3.c[2]);
        double tol_tp = (l0 < 0.25) ? 0x1p-8 : 0x1p-7;
        double tol_q3 = (l0 == 0.0) ? 0.015625 : ((l0 < 0.25) ? 0.03125 : 0.0625);
        good = (wt <= tol_tp && wp <= tol_tp && rb.q3_up <= tol_q3);
        if (good && l0 < 0.25) {
            double wdt = hk * wid(rb.t3.c[4]) + hl * 2.0 * wid(rb.t3.c[5]);
            double wdp = hk * wid(rb.p3.c[4]) + hl * 2.0 * wid(rb.p3.c[5]);
            if (wdt > 0.03125 || wdp > 0.03125 || rb.dq3_up > 0.25) good = false;
        }
        if (good) {
            Iv F = rb.F3.c[0], Fk = rb.F3.c[1], Fl = rb.F3.c[2];
            Iv Fkk = 2.0 * rb.F3.c[3], Fkl = rb.F3.c[4], Fll = 2.0 * rb.F3.c[5];
            double pad = (k0 < 12.5) ? 0.015625 : 0x1p-10;
            if (k1 <= 12.5) {
                if (!(F.lo > pad)) good = false;
            } else if (F.lo <= pad && F.hi >= -pad) {
                if (!(Fk.hi < -0.015625)) good = false;
                if (l1 <= 1.5 && !(Fl.hi < -0.0625)) good = false;
                if (l0 >= 2.5 && !(Fl.lo > 0.0625)) good = false;
                if (l0 < 2.5 && l1 > 1.5) {
                    if (strictly_neg(Fk)) {
                        Iv Kp = (-Fl) / Fk;
                        Iv num = Fll + 2.0 * (Fkl * Kp) + Fkk * sqr(Kp);
                        if (!(num.lo > 0.125)) good = false;
                    } else {
                        good = false;
                    }
                }
            }
        }
    }
    if (good) {
        double km = mid(Iv{k0, k1}), lm = mid(Iv{l0, l1});
        Res3 r0 = eval_3site_with_mid(pt(km), pt(lm), T0, X2m);
        if (!r0.ok) return false;
        out += "B " + fmt_hex(k0) + " " + fmt_hex(k1) + " " +
               fmt_hex(l0) + " " + fmt_hex(l1) + " " +
               fmt_hex(km) + " " + fmt_hex(lm);
        app_iv(out, r0.t3.c[0]);
        app_iv(out, r0.p3.c[0]);
        app_iv(out, r0.t3.c[2]);
        app_iv(out, r0.p3.c[2]);
        app_iv(out, rb.t3.c[1]);
        app_iv(out, rb.t3.c[2]);
        app_iv(out, rb.t3.c[4]);
        app_iv(out, 2.0 * rb.t3.c[5]);
        app_iv(out, rb.p3.c[1]);
        app_iv(out, rb.p3.c[2]);
        app_iv(out, rb.p3.c[4]);
        app_iv(out, 2.0 * rb.p3.c[5]);
        out += " " + fmt_hex(rb.q3_up) + " " + fmt_hex(rb.dq3_up);
        app_iv(out, rb.F3.c[0]);
        app_iv(out, rb.F3.c[1]);
        app_iv(out, rb.F3.c[2]);
        app_iv(out, 2.0 * rb.F3.c[3]);
        app_iv(out, rb.F3.c[4]);
        app_iv(out, 2.0 * rb.F3.c[5]);
        out += " " + fmt_hex(rb.Bo_up) + "\n";
        return true;
    }
    if (wk <= 0.0625) return false;
    double km = split_mid(k0, k1);
    if (!is_fin(km)) return false;
    return b_k_rec(k0, km, l0, l1, T0, X2, X2m, stop, out) &&
           b_k_rec(km, k1, l0, l1, T0, X2, X2m, stop, out);
}

bool b_rec(double kb0, double kb1, double l0, double l1, int depth,
           std::atomic<bool>& stop, std::string& out, std::string& err) {
    if (stop.load(std::memory_order_relaxed)) return false;
    double wl = sub_up(l1, l0);
    double max_wl = (l0 < 0.25 || (kb0 >= 12.5 && kb1 <= 16.0 && l0 >= 1.5 && l1 <= 2.5))
                    ? 0.0078125 : 0.015625;
    if (wl > max_wl) {
        double lm = split_mid(l0, l1);
        return b_rec(kb0, kb1, l0, lm, depth + 1, stop, out, err) &&
               b_rec(kb0, kb1, lm, l1, depth + 1, stop, out, err);
    }
    double T0 = (kb0 >= 12.0)
                ? 6.0
                : static_cast<double>(static_cast<int>(mul_dn(kb0, 16.0))) * 0.03125;
    int n2 = 64, ord = 8;
    J2 X2[8][6], X2m[8][6];
    double lm = mid(Iv{l0, l1});
    if (eval_mid_3site(Iv{kb0, kb1}, Iv{l0, l1}, T0, n2, ord, X2) &&
        eval_mid_3site(Iv{kb0, kb1}, pt(lm), T0, n2, ord, X2m)) {
        std::string tmp;
        if (b_k_rec(kb0, kb1, l0, l1, T0, X2, X2m, stop, tmp)) {
            out += tmp;
            return true;
        }
    }
    if (depth >= 18) {
        err = "B max depth k=[" + fmt_hex(kb0) + "," + fmt_hex(kb1) +
              "] l=[" + fmt_hex(l0) + "," + fmt_hex(l1) + "]";
        return false;
    }
    // If l is already narrow and k-band is wide (near k = 10), split k-band instead.
    double min_kb = (l0 == 0.0 && kb0 < 10.5) ? 0.03125 : 0.0625;
    if (wl <= 0.00390625 && sub_up(kb1, kb0) > min_kb && kb0 < 12.5) {
        double km = split_mid(kb0, kb1);
        return b_rec(kb0, km, l0, l1, depth + 1, stop, out, err) &&
               b_rec(km, kb1, l0, l1, depth + 1, stop, out, err);
    }
    return b_rec(kb0, kb1, l0, lm, depth + 1, stop, out, err) &&
           b_rec(kb0, kb1, lm, l1, depth + 1, stop, out, err);
}

bool emit_bp(const char* name, Iv k_iv, Iv l_iv, std::ostream& dump, std::string& err) {
    Res3 r = eval_3site_exact(k_iv, l_iv);
    if (!r.ok) { err = std::string("BP failed: ") + name; return false; }
    std::string s = std::string("BP ") + name;
    app_iv(s, k_iv);
    app_iv(s, l_iv);
    app_iv(s, r.F3.c[0]);
    app_iv(s, r.F3.c[1]);
    app_iv(s, r.F3.c[2]);
    s += " " + fmt_hex(r.Bo_up) + "\n";
    dump << s;
    return true;
}

bool run_B(int n_threads, std::ostream& dump, std::string& err) {
    // 3 k-bands (aligned at 12.5) and 8 l-slices (aligned at 0.25, 1.5, 2.5).
    static constexpr double KC[4] = {10.0, 12.5, 16.0, 26.0};
    static constexpr double LC[9] = {0.0, 0.25, 0.5, 1.0, 1.5, 2.0, 2.5, 3.25, 4.0};
    constexpr int NK = 3, NL = 8, NT = NK * NL;
    std::vector<std::string> outs(NT);
    bool ok = run_parallel(NT, n_threads, [&](int idx, std::atomic<bool>& stop, std::string& e) {
        int il = idx % NL, ik = idx / NL;
        return b_rec(KC[ik], KC[ik + 1], LC[il], LC[il + 1], 0, stop, outs[idx], e);
    }, err);
    if (!ok) return false;
    for (const auto& s : outs) dump << s;

    // Refined bracket points (ell_*, K(ell_*), and ell = 2 checkpoints).
    Iv la = from_rat(199855, 100000);
    Iv lb = from_rat(199857, 100000);
    Iv lm = from_rat(199856, 100000);
    Iv lab = hull(la, lb);
    Iv k_lo = from_rat(12910387, 1000000);
    Iv k_hi = from_rat(12910394, 1000000);
    Iv k_box = hull(k_lo, k_hi);
    if (!emit_bp("l2_12910", from_rat(12910, 1000), pt(2.0), dump, err)) return false;
    if (!emit_bp("l2_12911", from_rat(12911, 1000), pt(2.0), dump, err)) return false;
    if (!emit_bp("l2_13", pt(13.0), pt(2.0), dump, err)) return false;
    if (!emit_bp("la_klo", k_lo, la, dump, err)) return false;
    if (!emit_bp("la_khi", k_hi, la, dump, err)) return false;
    if (!emit_bp("la_box", k_box, la, dump, err)) return false;
    if (!emit_bp("lb_klo", k_lo, lb, dump, err)) return false;
    if (!emit_bp("lb_khi", k_hi, lb, dump, err)) return false;
    if (!emit_bp("lb_box", k_box, lb, dump, err)) return false;
    if (!emit_bp("kstar_lo_m", k_lo, lm, dump, err)) return false;
    if (!emit_bp("kstar_lo", k_lo, lab, dump, err)) return false;
    if (!emit_bp("kstar_hi", k_hi, lm, dump, err)) return false;
    return true;
}

// ============================================================================
// 10. Probe modes (for independent cross-checks and -O0/-O3/ASan identity)
// ============================================================================

bool parse_hex_bits(const std::string& tok, double& out) {
    char* end = nullptr;
    out = std::strtod(tok.c_str(), &end);
    return end != tok.c_str() && *end == '\0';
}

int run_probe_iv() {
    std::string op, s1, s2;
    while (std::cin >> op >> s1) {
        double a = 0.0, b = 0.0;
        if (!parse_hex_bits(s1, a)) return 2;
        if (op == "exp" || op == "sinh" || op == "cosh" || op == "sqrt") {
            if (!(std::cin >> s2) || !parse_hex_bits(s2, b)) return 2;
            Iv x = make(a, b), r = nan_iv();
            if (op == "exp") r = iv::iv_exp(x);
            else if (op == "sinh") r = iv_sinh(x);
            else if (op == "cosh") r = iv_cosh(x);
            else r = iv_sqrt(x);
            std::cout << fmt_hex(r.lo) << " " << fmt_hex(r.hi) << "\n";
        } else if (op == "sincos" || op == "th_s2") {
            if (!(std::cin >> s2) || !parse_hex_bits(s2, b)) return 2;
            Iv x = make(a, b), r1, r2;
            if (op == "sincos") iv_sincos(x, r1, r2);
            else iv_tanh_sech2(x, r1, r2);
            std::cout << fmt_hex(r1.lo) << " " << fmt_hex(r1.hi) << " "
                      << fmt_hex(r2.lo) << " " << fmt_hex(r2.hi) << "\n";
        } else if (op == "sinhc" || op == "sigma2" || op == "kch_m_sh_k3") {
            if (!(std::cin >> s2) || !parse_hex_bits(s2, b)) return 2;
            Iv x = make(a, b);
            Iv r = (op == "sinhc") ? sinhc_iv(x)
                 : ((op == "sigma2") ? sigma2_iv(x) : kch_m_sh_k3_iv(x));
            std::cout << fmt_hex(r.lo) << " " << fmt_hex(r.hi) << "\n";
        } else if (op == "chi4") {
            std::string s3, s4;
            double c = 0.0, d = 0.0;
            if (!(std::cin >> s2 >> s3 >> s4) ||
                !parse_hex_bits(s2, b) || !parse_hex_bits(s3, c) || !parse_hex_bits(s4, d)) return 2;
            Civ r = chi4_civ(Civ{make(a, b), make(c, d)});
            std::cout << fmt_hex(r.re.lo) << " " << fmt_hex(r.re.hi) << " "
                      << fmt_hex(r.im.lo) << " " << fmt_hex(r.im.hi) << "\n";
        } else {
            return 2;
        }
    }
    return 0;
}

int run_probe(const Basis& B) {
    std::atomic<bool> stop{false};
    std::string out, err;
    if (!a0_rec(0.0, 0.375, 0.0, 4.0, 4.0, 6.0, 0.0, 2.5, 0, stop, out, err)) {
        std::cerr << err << "\n"; return 1;
    }
    std::cout << "PROBE_A0_BYTES " << out.size() << " "
              << fnv1a_64(reinterpret_cast<const unsigned char*>(out.data()), out.size()) << "\n";
    // One A1 box at the top of each slab (width 1/16)
    for (const auto& S : SLABS_A1) {
        out.clear();
        double a = S.k1 - 0.0625, b = S.k1;
        if (!a1_outer_rec(B, S, a, b, 0, stop, out, err)) {
            std::cerr << "PROBE_A1_FAIL " << S.id << ": " << err << "\n";
            return 1;
        }
        std::cout << out;
    }
    // One A2 box per slab
    for (const auto& S : SLABS_A2) {
        out.clear();
        double k0 = S.k1 - 0.0625, k1 = S.k1;
        double d0 = 0.25, d1 = 0.5;
        double w0 = 0.25, w1 = 0.5;
        if (!a2_rec(B, S, k0, k1, d0, d1, w0, w1, nullptr, nullptr, true, 0, stop, out, err)) {
            std::cerr << "PROBE_A2_FAIL " << S.name << ": " << err << "\n";
            return 1;
        }
        std::cout << out;
    }
    // B probe
    out.clear();
    if (!b_rec(12.5, 13.0, 1.984375, 2.0, 0, stop, out, err)) {
        std::cerr << "PROBE_B_FAIL: " << err << "\n"; return 1;
    }
    std::cout << out;
    if (!emit_bp("l2_12910", from_rat(12910, 1000), pt(2.0), std::cout, err)) return 1;
    if (!emit_bp("l2_12911", from_rat(12911, 1000), pt(2.0), std::cout, err)) return 1;
    if (!emit_bp("l2_13", pt(13.0), pt(2.0), std::cout, err)) return 1;
    return 0;
}

}  // namespace

int main(int argc, char** argv) {
    if (!iv::set_round_up_and_check()) {
        std::cerr << "ERROR: FE_UPWARD self-check failed\n";
        return 1;
    }
    std::string basis_path, dump_path, part = "all";
    int n_threads = 1;
    bool probe_iv = false, probe = false;
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        if (a == "--basis" && i + 1 < argc) basis_path = argv[++i];
        else if (a == "--dump" && i + 1 < argc) dump_path = argv[++i];
        else if (a == "--part" && i + 1 < argc) part = argv[++i];
        else if (a == "--threads" && i + 1 < argc) {
            n_threads = std::atoi(argv[++i]);
            if (n_threads < 1 || n_threads > 16) {
                std::cerr << "ERROR: --threads must be in 1..16\n";
                return 2;
            }
        } else if (a == "--probe-iv") probe_iv = true;
        else if (a == "--probe") probe = true;
        else {
            std::cerr << "ERROR: bad argument: " << a << "\n";
            return 2;
        }
    }
    if (probe_iv) return run_probe_iv();

    Basis B;
    std::string err;
    bool need_basis = probe || (part != "A0" && part != "B");
    if (need_basis) {
        if (basis_path.empty()) { std::cerr << "ERROR: --basis required\n"; return 2; }
        if (!load_basis(basis_path, B, err)) {
            std::cerr << "ERROR: " << err << "\n";
            return 1;
        }
    }
    if (probe) return run_probe(B);

    if (dump_path.empty()) { std::cerr << "ERROR: --dump required\n"; return 2; }
    std::ofstream dump(dump_path, std::ios::binary | std::ios::trunc);
    if (!dump) { std::cerr << "ERROR: cannot open dump file\n"; return 1; }

    bool ok = true;
    if (part == "all" || part == "A0") ok = ok && run_A0(n_threads, dump, err);
    if (part == "all" || part == "A1") ok = ok && run_A1(B, -1, n_threads, dump, err);
    else if (part.rfind("A1:", 0) == 0) {
        int s = std::atoi(part.c_str() + 3);
        ok = ok && run_A1(B, s, n_threads, dump, err);
    }
    if (part == "all" || part == "A2") ok = ok && run_A2(B, "", n_threads, dump, err);
    else if (part.rfind("A2:", 0) == 0) {
        ok = ok && run_A2(B, part.substr(3), n_threads, dump, err);
    }
    if (part == "all" || part == "B") ok = ok && run_B(n_threads, dump, err);
    if (part != "all" && part != "A0" && part != "A1" && part != "A2" && part != "B" &&
        part.rfind("A1:", 0) != 0 && part.rfind("A2:", 0) != 0) {
        std::cerr << "ERROR: unknown --part " << part << "\n";
        return 2;
    }

    dump.flush();
    if (!ok || !dump) {
        std::cerr << "ERROR: " << (err.empty() ? "dump write failed" : err) << "\n";
        return 1;
    }
    if (!iv::check_round_up()) {
        std::cerr << "ERROR: FE_UPWARD check failed at exit\n";
        return 1;
    }
    std::cout << "CORE_OK part=" << part << " basis_ck=" << B.checksum << "\n";
    return 0;
}
