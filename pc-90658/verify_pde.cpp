// Standalone C++17 directed-rounding verifier for the 3D elliptic supersolution
// inequalities (positivity, boundary conditions, and PDE residual) in PC-90658.
//
// Fixed geometry: H = 2, w(z) = (1 - (z - 1)^4)^2, Phi(z) = t - t^5/5 + 4/5
// (t = z - 1, Phi(0) = 0, Phi'(0) = Phi'(2) = 0, Phi(2) = 8/5), and
// lam_G = lamG_num / lamG_den (checked in (0, 1/4] so 2*sqrt(lam_G) <= 1).
//
// Reads the exact integer-only certificate file directly (no floating-point
// literals are parsed from the file). Every coefficient is a dyadic rational
// m * 2^{-shift} with |m| < 2^53 and 0 <= shift <= 900.
//
// Usage:
//   verify_pde <certificate.txt> --rtab <rtab.txt> [--threads 1..16]
//              [--max-boxes N] [--r-cut-num P --r-cut-den Q]
//              [--dump-tight <path>] [--verbose] [--keep-going]
//   verify_pde --self-test

#include "iv.hpp"

#include <algorithm>
#include <atomic>
#include <cctype>
#include <cerrno>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <thread>
#include <vector>

using iv::Iv;
using iv::Jet3;

namespace {

constexpr int R_ND = 256;
constexpr int R_NC = 256;
constexpr int MAX_DEPTH = 48;  // bounds recursion depth; push_split also checks a < m < b
constexpr std::int64_t INT53_LIM = (1LL << 53) - 1;

bool parse_strict_i64(const std::string& tok, std::int64_t& out) {
    if (tok.empty()) return false;
    std::size_t i = 0;
    bool neg = false;
    if (tok[0] == '-') {
        neg = true;
        i = 1;
        if (tok.size() == 1) return false;
    }
    if (tok[i] == '0' && tok.size() > i + 1) return false;  // no leading zeros
    if (neg && tok == "-0") return false;
    std::uint64_t val = 0;
    for (; i < tok.size(); ++i) {
        char ch = tok[i];
        if (ch < '0' || ch > '9') return false;
        std::uint64_t d = static_cast<std::uint64_t>(ch - '0');
        if (val > (static_cast<std::uint64_t>(INT53_LIM) - d) / 10ULL) return false;
        val = val * 10ULL + d;
    }
    out = neg ? -static_cast<std::int64_t>(val) : static_cast<std::int64_t>(val);
    return true;
}

struct TokenReader {
    std::vector<std::string> toks;
    std::size_t pos = 0;
    std::string err;

    bool load(const std::string& path) {
        std::ifstream in(path, std::ios::binary);
        if (!in) { err = "cannot open " + path; return false; }
        std::string line;
        while (std::getline(in, line)) {
            if (!line.empty() && line.back() == '\r') line.pop_back();
            // Skip blank lines and '#' comment lines.
            std::size_t p = 0;
            while (p < line.size() && (line[p] == ' ' || line[p] == '\t')) ++p;
            if (p == line.size() || line[p] == '#') continue;
            std::istringstream iss(line);
            std::string t;
            while (iss >> t) toks.push_back(t);
        }
        return true;
    }
    bool next_str(std::string& s) {
        if (pos >= toks.size()) { err = "unexpected EOF"; return false; }
        s = toks[pos++];
        return true;
    }
    bool expect(const char* kw) {
        std::string s;
        if (!next_str(s)) return false;
        if (s != kw) { err = std::string("expected '") + kw + "', got '" + s + "'"; return false; }
        return true;
    }
    bool next_i64(std::int64_t& v) {
        std::string s;
        if (!next_str(s)) return false;
        if (!parse_strict_i64(s, v)) { err = "invalid int53 token '" + s + "'"; return false; }
        return true;
    }
    bool next_int(int& v, int lo, int hi) {
        std::int64_t x = 0;
        if (!next_i64(x)) return false;
        if (x < lo || x > hi) { err = "int out of range: " + std::to_string(x); return false; }
        v = static_cast<int>(x);
        return true;
    }
    bool eof() const { return pos == toks.size(); }
};

struct Rat {
    std::int64_t p = 0, q = 1;
    Iv to_iv() const { return iv::from_rat(p, q); }
};

struct PlummerTerm {
    int kind;  // 0: zc=0, 1: zc=z0, 2: zc=2
    Rat a;
    std::int64_t cL, cR;  // >= 0, scaled by 2^{-shift_loc}
};

struct SuperSol {
    bool is_v = true;
    Rat z0_a, z0_b;
    Rat g_wkb, s_g;
    int L_F = 0;
    int shift_main = 0;
    int shift_loc = 0;
    std::vector<int> kz_l;
    // For each l: main coeffs (1 + kz_l[l] + 1) scaled by 2^{-shift_main},
    // plus for l <= 1: 2 opp coeffs scaled by 2^{-shift_loc}.
    std::vector<std::vector<std::int64_t>> f0_main, f1_main;
    std::vector<std::vector<std::int64_t>> f0_opp, f1_opp;
    std::vector<Rat> b;
    std::vector<std::vector<std::int64_t>> A;  // [m][3], scaled by 2^{-shift_loc}
    std::vector<std::vector<std::int64_t>> B;  // [m][2]
    std::vector<std::vector<std::int64_t>> C;  // [m][2]
    std::vector<PlummerTerm> pl;
};

struct ABPoint {
    Rat alpha, beta;
    std::vector<SuperSol> sols_v;
    std::vector<SuperSol> sols_w;
};

struct Cert {
    int H = 2;
    Rat lamG;
    Rat s_exp;
    Rat xi_claim;
    int gamma_max = 0;
    std::vector<ABPoint> pts;
};

bool read_rat(TokenReader& r, Rat& out) {
    if (!r.next_i64(out.p) || !r.next_i64(out.q)) return false;
    if (out.q <= 0) { r.err = "nonpositive denominator"; return false; }
    return true;
}

bool rat_eq(Rat a, Rat b) {
    return static_cast<__int128>(a.p) * b.q == static_cast<__int128>(b.p) * a.q;
}
bool rat_lt(Rat a, Rat b) {
    return static_cast<__int128>(a.p) * b.q < static_cast<__int128>(b.p) * a.q;
}
bool is_pow2(std::int64_t q) { return q > 0 && (q & (q - 1)) == 0; }

bool read_supersol(TokenReader& r, SuperSol& s, bool expect_v) {
    if (!r.expect("SOL")) return false;
    std::string wh;
    if (!r.next_str(wh)) return false;
    if (wh != (expect_v ? "v" : "w")) { r.err = "unexpected SOL kind " + wh; return false; }
    s.is_v = expect_v;
    if (!read_rat(r, s.z0_a) || !read_rat(r, s.z0_b)) return false;
    if (!is_pow2(s.z0_a.q) || !is_pow2(s.z0_b.q) || s.z0_a.q > 1024 || s.z0_b.q > 1024) {
        r.err = "z0 endpoints must be dyadic with denom <= 1024"; return false;
    }
    if (!rat_lt(s.z0_a, s.z0_b)) { r.err = "z0_a >= z0_b"; return false; }
    if (!read_rat(r, s.g_wkb) || !read_rat(r, s.s_g)) return false;
    if (s.g_wkb.p < 0) { r.err = "negative g_wkb"; return false; }
    if (!r.next_int(s.L_F, 0, 3)) return false;
    if (!r.next_int(s.shift_main, 0, 900)) return false;
    if (!r.next_int(s.shift_loc, 0, 900)) return false;
    s.kz_l.resize(s.L_F + 1);
    s.f0_main.resize(s.L_F + 1); s.f1_main.resize(s.L_F + 1);
    s.f0_opp.resize(s.L_F + 1);  s.f1_opp.resize(s.L_F + 1);
    for (int l = 0; l <= s.L_F; ++l) {
        if (!r.expect("FL")) return false;
        int li = -1;
        if (!r.next_int(li, l, l)) return false;
        if (!r.next_int(s.kz_l[l], 0, 12)) return false;
        int nm = s.kz_l[l] + 2;
        s.f0_main[l].resize(nm); s.f1_main[l].resize(nm);
        for (int k = 0; k < nm; ++k) if (!r.next_i64(s.f0_main[l][k])) return false;
        for (int k = 0; k < nm; ++k) if (!r.next_i64(s.f1_main[l][k])) return false;
        if (l <= 1) {
            s.f0_opp[l].resize(2); s.f1_opp[l].resize(2);
            for (int k = 0; k < 2; ++k) if (!r.next_i64(s.f0_opp[l][k])) return false;
            for (int k = 0; k < 2; ++k) if (!r.next_i64(s.f1_opp[l][k])) return false;
        }
    }
    if (!r.expect("CUSPS")) return false;
    int m = 0;
    if (!r.next_int(m, 1, 16)) return false;
    s.b.resize(m);
    s.A.assign(m, std::vector<std::int64_t>(3));
    s.B.assign(m, std::vector<std::int64_t>(2));
    s.C.assign(m, std::vector<std::int64_t>(2));
    for (int j = 0; j < m; ++j) {
        if (!read_rat(r, s.b[j]) || s.b[j].p <= 0) { r.err = "invalid cusp b"; return false; }
        for (int k = 0; k < 3; ++k) if (!r.next_i64(s.A[j][k])) return false;
        for (int k = 0; k < 2; ++k) if (!r.next_i64(s.B[j][k])) return false;
        for (int k = 0; k < 2; ++k) if (!r.next_i64(s.C[j][k])) return false;
    }
    if (!r.expect("PLUMMER")) return false;
    int np = 0;
    if (!r.next_int(np, 0, 32)) return false;
    s.pl.resize(np);
    for (int j = 0; j < np; ++j) {
        if (!r.next_int(s.pl[j].kind, 0, 2)) return false;
        if (!read_rat(r, s.pl[j].a) || s.pl[j].a.p <= 0) { r.err = "invalid plummer a"; return false; }
        if (!r.next_i64(s.pl[j].cL) || !r.next_i64(s.pl[j].cR)) return false;
        if (s.pl[j].cL < 0 || s.pl[j].cR < 0) { r.err = "negative plummer coeff"; return false; }
    }
    return true;
}

bool read_cert(const std::string& path, Cert& c, std::string& err) {
    TokenReader r;
    if (!r.load(path)) { err = r.err; return false; }
    if (!r.expect("PC90658_CERT_V1")) { err = r.err; return false; }
    if (!r.expect("H") || !r.next_int(c.H, 2, 2)) { err = r.err; return false; }
    if (!r.expect("LAM_G") || !read_rat(r, c.lamG)) { err = r.err; return false; }
    // Require 0 < lam_G <= 1/4 so 2*sqrt(lam_G) <= 1 (and lam_G <= 1 for R tail).
    if (c.lamG.p <= 0 || static_cast<__int128>(c.lamG.p) * 4 > c.lamG.q) {
        err = "lam_G must lie in (0, 1/4]"; return false;
    }
    if (!r.expect("S_EXP") || !read_rat(r, c.s_exp)) { err = r.err; return false; }
    if (!rat_lt(Rat{2, 1}, c.s_exp)) { err = "s_exp must be > 2"; return false; }
    if (!r.expect("XI_CLAIM") || !read_rat(r, c.xi_claim)) { err = r.err; return false; }
    if (!rat_lt(Rat{0, 1}, c.xi_claim) || !rat_lt(c.xi_claim, Rat{1, 1})) {
        err = "xi_claim must lie in (0, 1)"; return false;
    }
    if (!r.expect("GAMMA_MAX") || !r.next_int(c.gamma_max, 1, 100000)) { err = r.err; return false; }
    int npts = 0;
    if (!r.expect("NPTS") || !r.next_int(npts, 1, 100)) { err = r.err; return false; }
    c.pts.resize(npts);
    for (int i = 0; i < npts; ++i) {
        ABPoint& pt = c.pts[i];
        if (!r.expect("POINT") || !read_rat(r, pt.alpha) || !read_rat(r, pt.beta)) {
            err = r.err; return false;
        }
        if (pt.alpha.p <= 0 || pt.beta.p < 0) { err = "alpha must be > 0, beta >= 0"; return false; }
        int nseg = 0;
        if (!r.next_int(nseg, 1, 128)) { err = r.err; return false; }
        pt.sols_v.resize(nseg);
        pt.sols_w.resize(nseg);
        for (int k = 0; k < nseg; ++k) {
            if (!read_supersol(r, pt.sols_v[k], true)) { err = r.err; return false; }
            if (!read_supersol(r, pt.sols_w[k], false)) { err = r.err; return false; }
            if (!rat_eq(pt.sols_v[k].z0_a, pt.sols_w[k].z0_a) ||
                !rat_eq(pt.sols_v[k].z0_b, pt.sols_w[k].z0_b)) {
                err = "v/w z0 interval mismatch"; return false;
            }
            if (k == 0 && !rat_eq(pt.sols_v[k].z0_a, Rat{0, 1})) {
                err = "z0 partition must start at 0"; return false;
            }
            if (k > 0 && !rat_eq(pt.sols_v[k].z0_a, pt.sols_v[k - 1].z0_b)) {
                err = "z0 partition gap or overlap"; return false;
            }
            if (k == nseg - 1 && !rat_eq(pt.sols_v[k].z0_b, Rat{2, 1})) {
                err = "z0 partition must end at 2"; return false;
            }
        }
    }
    if (!r.expect("END") || !r.eof()) {
        err = r.err.empty() ? "trailing tokens after END" : r.err;
        return false;
    }
    return true;
}

// ---------------------------------------------------------------------------
// Pre-certified 2D upper-bound table for R(d, c) on [0, 4] x [-1, 1]
// ---------------------------------------------------------------------------
struct RTable {
    // t0: 256 x 256, t1: 64 x 64, t2: 16 x 16, t3: 4 x 4
    std::vector<double> t0, t1, t2, t3;
    double gmax = 0.0;
    int lcut = 0;

    void build_hierarchy() {
        auto coarsen = [](const std::vector<double>& src, int n) {
            int m = n / 4;
            std::vector<double> dst(m * m);
            for (int i = 0; i < m; ++i) {
                for (int j = 0; j < m; ++j) {
                    double mx = src[(4 * i) * n + (4 * j)];
                    for (int di = 0; di < 4; ++di)
                        for (int dj = 0; dj < 4; ++dj)
                            mx = std::max(mx, src[(4 * i + di) * n + (4 * j + dj)]);
                    dst[i * m + j] = mx;
                }
            }
            return dst;
        };
        t1 = coarsen(t0, 256);
        t2 = coarsen(t1, 64);
        t3 = coarsen(t2, 16);
        gmax = *std::max_element(t3.begin(), t3.end());
    }

    // Load 256x256 exact dyadic upper bounds m * 2^{-50} (certified in 160-bit arb by verify.py).
    bool load_dyadic(const std::string& path, Rat lamG_expected, std::string& err) {
        TokenReader r;
        if (!r.load(path)) { err = r.err; return false; }
        int nd = 0, nc = 0, sh = 0, lc = 0;
        Rat lg;
        if (!r.expect("PC90658_RTAB_V1") || !read_rat(r, lg) ||
            !r.next_int(nd, R_ND, R_ND) || !r.next_int(nc, R_NC, R_NC) ||
            !r.next_int(lc, 1, 1000) || !r.next_int(sh, 50, 50)) {
            err = r.err; return false;
        }
        if (!rat_eq(lg, lamG_expected)) { err = "rtab lam_G mismatch"; return false; }
        t0.resize(R_ND * R_NC);
        for (int i = 0; i < R_ND * R_NC; ++i) {
            std::int64_t m = 0;
            if (!r.next_i64(m)) { err = r.err; return false; }
            Iv v = iv::from_dyadic(m, 50);
            if (!iv::is_valid(v)) { err = "invalid rtab entry"; return false; }
            t0[i] = v.hi;
        }
        if (!r.expect("END") || !r.eof()) { err = "rtab trailing tokens"; return false; }
        lcut = lc;
        build_hierarchy();
        return true;
    }

    // Rigorous upper bound on R(d, c) for all d in d_iv subset [0, 4], c in c_iv subset [-1, 1].
    // Uses exact power-of-2 bin edges: d_i = i / 64, c_j = -1 + j / 128.
    double lookup_ub(Iv d_iv, Iv c_iv) const noexcept {
        if (!iv::is_valid(d_iv) || !iv::is_valid(c_iv)) return iv::qnan();
        // d_iv.lo * 64 and d_iv.hi * 64 are exact (power of 2, no overflow for [0, 4]).
        double dl = d_iv.lo <= 0.0 ? 0.0 : (d_iv.lo >= 4.0 ? 4.0 : d_iv.lo);
        double dh = d_iv.hi <= 0.0 ? 0.0 : (d_iv.hi >= 4.0 ? 4.0 : d_iv.hi);
        double cl = c_iv.lo <= -1.0 ? -1.0 : (c_iv.lo >= 1.0 ? 1.0 : c_iv.lo);
        double ch = c_iv.hi <= -1.0 ? -1.0 : (c_iv.hi >= 1.0 ? 1.0 : c_iv.hi);
        int i0 = static_cast<int>(iv::mul_dn(dl, 64.0));
        int i1 = static_cast<int>(iv::mul_up(dh, 64.0));
        if (i0 < 0) i0 = 0;
        if (i0 > 255) i0 = 255;
        if (i1 < 0) i1 = 0;
        if (i1 > 255) i1 = 255;
        while (i0 > 0 && dl < i0 * 0x1p-6) --i0;
        while (i1 < 255 && dh > (i1 + 1) * 0x1p-6) ++i1;

        int j0 = static_cast<int>(iv::mul_dn(iv::add_dn(cl, 1.0), 128.0));
        int j1 = static_cast<int>(iv::mul_up(iv::add_up(ch, 1.0), 128.0));
        if (j0 < 0) j0 = 0;
        if (j0 > 255) j0 = 255;
        if (j1 < 0) j1 = 0;
        if (j1 > 255) j1 = 255;
        // -1 + j / 128 is exact in binary64 for all 0 <= j <= 256.
        while (j0 > 0 && cl < (-1.0 + j0 * 0x1p-7)) --j0;
        while (j1 < 255 && ch > (-1.0 + (j1 + 1) * 0x1p-7)) ++j1;

        int area = (i1 - i0 + 1) * (j1 - j0 + 1);
        if (area <= 16) {
            double mx = t0[i0 * 256 + j0];
            for (int i = i0; i <= i1; ++i)
                for (int j = j0; j <= j1; ++j)
                    if (t0[i * 256 + j] > mx) mx = t0[i * 256 + j];
            return mx;
        }
        int a0 = i0 >> 2, a1 = i1 >> 2, b0 = j0 >> 2, b1 = j1 >> 2;
        if ((a1 - a0 + 1) * (b1 - b0 + 1) <= 16) {
            double mx = t1[a0 * 64 + b0];
            for (int i = a0; i <= a1; ++i)
                for (int j = b0; j <= b1; ++j)
                    if (t1[i * 64 + j] > mx) mx = t1[i * 64 + j];
            return mx;
        }
        a0 >>= 2; a1 >>= 2; b0 >>= 2; b1 >>= 2;
        if ((a1 - a0 + 1) * (b1 - b0 + 1) <= 16) {
            double mx = t2[a0 * 16 + b0];
            for (int i = a0; i <= a1; ++i)
                for (int j = b0; j <= b1; ++j)
                    if (t2[i * 16 + j] > mx) mx = t2[i * 16 + j];
            return mx;
        }
        a0 >>= 2; a1 >>= 2; b0 >>= 2; b1 >>= 2;
        double mx = t3[a0 * 4 + b0];
        for (int i = a0; i <= a1; ++i)
            for (int j = b0; j <= b1; ++j)
                if (t3[i * 4 + j] > mx) mx = t3[i * 4 + j];
        return mx;
    }
};

// ---------------------------------------------------------------------------
// Dense interval polynomial in t = z - 1
// ---------------------------------------------------------------------------
struct Poly {
    std::vector<Iv> c;  // c[k] * t^k
    static Poly zero() { return Poly{{iv::pt(0.0)}}; }
    static Poly constant(Iv v) { return Poly{{v}}; }
    Iv eval(Iv t) const noexcept {
        if (c.empty()) return iv::pt(0.0);
        Iv s = c.back();
        for (int k = static_cast<int>(c.size()) - 2; k >= 0; --k) {
            s = s * t + c[k];
        }
        return s;
    }
    Poly deriv() const {
        if (c.size() <= 1) return zero();
        Poly r;
        r.c.resize(c.size() - 1);
        for (std::size_t k = 1; k < c.size(); ++k)
            r.c[k - 1] = c[k] * static_cast<double>(k);
        return r;
    }
};

Poly p_add(const Poly& a, const Poly& b) {
    Poly r;
    std::size_t n = std::max(a.c.size(), b.c.size());
    r.c.assign(n, iv::pt(0.0));
    for (std::size_t i = 0; i < a.c.size(); ++i) r.c[i] = r.c[i] + a.c[i];
    for (std::size_t i = 0; i < b.c.size(); ++i) r.c[i] = r.c[i] + b.c[i];
    return r;
}
Poly p_scale(const Poly& a, Iv s) {
    Poly r; r.c.resize(a.c.size());
    for (std::size_t i = 0; i < a.c.size(); ++i) r.c[i] = a.c[i] * s;
    return r;
}
Poly p_mul(const Poly& a, const Poly& b) {
    Poly r;
    r.c.assign(a.c.size() + b.c.size() - 1, iv::pt(0.0));
    for (std::size_t i = 0; i < a.c.size(); ++i)
        for (std::size_t j = 0; j < b.c.size(); ++j)
            r.c[i + j] = r.c[i + j] + a.c[i] * b.c[j];
    return r;
}
Poly cheb_poly(int k) {
    if (k == 0) return Poly{{iv::pt(1.0)}};
    if (k == 1) return Poly{{iv::pt(0.0), iv::pt(1.0)}};
    Poly pm2{{iv::pt(1.0)}}, pm1{{iv::pt(0.0), iv::pt(1.0)}};
    Poly two_t{{iv::pt(0.0), iv::pt(2.0)}};
    for (int i = 2; i <= k; ++i) {
        Poly p = p_add(p_mul(two_t, pm1), p_scale(pm2, iv::pt(-1.0)));
        pm2 = pm1; pm1 = p;
    }
    return pm1;
}

struct Poly3 {
    Poly p, dp, ddp;
    void init(const Poly& p_) { p = p_; dp = p.deriv(); ddp = dp.deriv(); }
    Iv eval_pt(Iv t) const noexcept { return p.eval(t); }
    // Centered-form enclosure of p(t) and p'(t) on t.v!
    Jet3 eval_jet(const Jet3& t) const noexcept {
        double tm, h;
        if (!iv::mid_rad(t.v.lo, t.v.hi, tm, h)) {
            return Jet3{iv::nan_iv(), iv::nan_iv(), iv::nan_iv(), iv::nan_iv()};
        }
        Iv tmi = iv::pt(tm);
        if (h == 0.0) {
            Iv pv = p.eval(tmi), dpv = dp.eval(tmi);
            return Jet3{pv, dpv * t.d0, dpv * t.d1, dpv * t.d2};
        }
        Iv dt = iv::make(-h, h);
        Iv dpv = dp.eval(tmi) + ddp.eval(t.v) * dt;
        Iv pv = p.eval(tmi) + dpv * dt;
        return Jet3{pv, dpv * t.d0, dpv * t.d1, dpv * t.d2};
    }
};

struct ModePolys {
    Poly3 q, M;
    bool has_opp = false;
    Poly3 qo, Mo;
};

struct TightBox {
    int pt_idx = 0, seg_idx = 0;
    bool is_v = true;
    int region = 0;  // 0=near, 1=far
    double a0 = 0, b0 = 0, a1 = 0, b1 = 0, a2 = 0, b2 = 0;
    double slack = 1e300;
};

struct SolResult {
    bool ok = false;
    std::string msg;
    std::uint64_t n_near = 0, n_far = 0, n_bc = 0;
    int max_depth_used = 0;
    double min_u_lo = 1e300;
    double min_near_rel = 1e300;
    double min_far_rel = 1e300;
    TightBox tight_near, tight_far;
};

struct Box {
    double a0, b0, a1, b1, a2, b2;
    int depth;
};

struct Verifier {
    const RTable& rtab;
    Iv alpha, beta, lamG, kk, kk_sin, inv_lH, pH;
    bool is_v;
    double za_d, zb_d;
    Iv z0m, inv_z0h, gw, sg, ge, go;
    int L_F;
    Poly3 P_phi, P_w, P_wp, P_wpp;
    std::vector<ModePolys> fp0, fp1;
    std::vector<Iv> bs, b2s;
    std::vector<Iv> A0, A1, A2, B0, B1, C0, C1;
    struct PlIv { int kind; Iv a2, cL, cR; };
    std::vector<PlIv> pls;

    Verifier(const RTable& rt, Rat a_r, Rat b_r, Rat lg_r, const SuperSol& s)
        : rtab(rt), is_v(s.is_v), L_F(s.L_F) {
        alpha = a_r.to_iv();
        beta = b_r.to_iv();
        lamG = lg_r.to_iv();
        kk = iv::iv_sqrt(lamG);
        kk_sin = kk * iv::iv_sin_unit(kk * 2.0);
        inv_lH = iv::pt(1.0) / (lamG * 2.0);
        pH = iv::from_rat(8, 5);

        // z0_a, z0_b are exact dyadics with denom <= 1024.
        Iv zai = s.z0_a.to_iv(), zbi = s.z0_b.to_iv();
        za_d = zai.lo; zb_d = zbi.hi;  // exact (lo == hi)
        z0m = (zai + zbi) * 0.5;
        inv_z0h = iv::pt(2.0) / (zbi - zai);
        gw = s.g_wkb.to_iv();
        sg = s.s_g.to_iv();
        ge = is_v ? gw : -gw;
        go = -ge;

        Poly pz{{iv::pt(1.0), iv::pt(1.0)}};
        Poly ps2 = p_scale(p_mul(pz, pz), iv::pt(0.25));
        Poly p_pp{{iv::pt(1.0), iv::pt(0.0), iv::pt(0.0), iv::pt(0.0), iv::pt(-1.0)}};
        Poly p_ppp{{iv::pt(0.0), iv::pt(0.0), iv::pt(0.0), iv::pt(-4.0)}};
        Poly p_phi{{iv::from_rat(4, 5), iv::pt(1.0), iv::pt(0.0), iv::pt(0.0), iv::pt(0.0), iv::from_rat(-1, 5)}};
        Poly p_w = p_mul(p_pp, p_pp);
        P_phi.init(p_phi);
        P_w.init(p_w);
        P_wp.init(p_w.deriv());
        P_wpp.init(p_w.deriv().deriv());

        Iv dbeta = beta - iv::sqr(gw) * 0.5;  // exact WKB cancellation!
        auto build_mode = [&](const std::vector<std::int64_t>& cm,
                              const std::vector<std::int64_t>& co,
                              int l, bool add_inh) {
            ModePolys mp;
            Iv mu = iv::pt(static_cast<double>(2 * l + 1)) * 0.5;
            Poly lin = p_add(Poly::constant(iv::pt(1.0)), p_scale(pz, mu));
            Poly q = p_scale(lin, iv::from_dyadic(cm[0], s.shift_main));
            if (add_inh) q = p_add(q, p_scale(pz, iv::pt(-2.0)));
            for (int k = 0; k <= s.kz_l[l]; ++k) {
                if (cm[1 + k] != 0) {
                    Iv ck = iv::from_dyadic(cm[1 + k], s.shift_main);
                    q = p_add(q, p_scale(p_mul(ps2, cheb_poly(k)), ck));
                }
            }
            Poly qp = q.deriv(), qpp = qp.deriv();
            Iv ll = iv::pt(static_cast<double>(l * (l + 1))) * 0.5 + 0.125;
            Poly pot = p_add(p_add(p_scale(p_w, dbeta), p_scale(p_ppp, ge * (-0.5))), Poly::constant(ll));
            Poly M = p_add(p_add(p_scale(qpp, iv::pt(-0.5)), p_scale(p_mul(p_pp, qp), -ge)), p_mul(pot, q));
            mp.q.init(q);
            mp.M.init(M);
            if (l <= 1) {
                mp.has_opp = true;
                Poly qo = p_add(p_scale(lin, iv::from_dyadic(co[0], s.shift_loc)),
                                p_scale(ps2, iv::from_dyadic(co[1], s.shift_loc)));
                Poly qop = qo.deriv(), qopp = qop.deriv();
                Poly poto = p_add(p_add(p_scale(p_w, dbeta), p_scale(p_ppp, go * (-0.5))), Poly::constant(ll));
                Poly Mo = p_add(p_add(p_scale(qopp, iv::pt(-0.5)), p_scale(p_mul(p_pp, qop), -go)), p_mul(poto, qo));
                mp.qo.init(qo);
                mp.Mo.init(Mo);
            }
            return mp;
        };
        fp0.resize(L_F + 1); fp1.resize(L_F + 1);
        for (int l = 0; l <= L_F; ++l) {
            fp0[l] = build_mode(s.f0_main[l], s.f0_opp[l], l, (!is_v) && l == 0);
            fp1[l] = build_mode(s.f1_main[l], s.f1_opp[l], l, false);
        }
        std::size_t m = s.b.size();
        bs.resize(m); b2s.resize(m);
        A0.resize(m); A1.resize(m); A2.resize(m);
        B0.resize(m); B1.resize(m); C0.resize(m); C1.resize(m);
        for (std::size_t j = 0; j < m; ++j) {
            bs[j] = s.b[j].to_iv();
            b2s[j] = iv::sqr(bs[j]);
            A0[j] = iv::from_dyadic(s.A[j][0], s.shift_loc);
            A1[j] = iv::from_dyadic(s.A[j][1], s.shift_loc);
            A2[j] = iv::from_dyadic(s.A[j][2], s.shift_loc);
            B0[j] = iv::from_dyadic(s.B[j][0], s.shift_loc);
            B1[j] = iv::from_dyadic(s.B[j][1], s.shift_loc);
            C0[j] = iv::from_dyadic(s.C[j][0], s.shift_loc);
            C1[j] = iv::from_dyadic(s.C[j][1], s.shift_loc);
        }
        for (const auto& p : s.pl) {
            if (p.cL > 0 || p.cR > 0) {
                pls.push_back(PlIv{
                    p.kind,
                    iv::sqr(p.a.to_iv()),
                    iv::from_dyadic(p.cL, s.shift_loc),
                    iv::from_dyadic(p.cR, s.shift_loc),
                });
            }
        }
    }

    struct KSpec {
        double K_const = 0.0;  // constant upper bound on R-sum (+ any non-smooth terms)
        double w_ex = 0.0;     // >= 0, upper bound on w/r2 (if !in_r2) + w/r3 (if !in_r3)
        bool in_r2 = false;    // 1/r2 evaluated smoothly inside Jet3 (r2 > 1/16 on FULL box)
        bool in_r3 = false;    // 1/r3 evaluated smoothly inside Jet3 (r3 > 1/16 on FULL box)
        bool in_g0 = false;    // g0 - e^{-d1/2} + 1/r4 - e^{-d4/2} evaluated smoothly inside Jet3
        int u_sign = 0;        // +1 if u >= 0 on full box, -1 if u <= 0 on full box
    };

    // Rigorous decomposition of w(z) * (K(z, c; z0) - 1/r1) on a box B:
    //   z_raw encloses z on the FULL box B (for near-pole, may slightly leave [0, 2]);
    //   z_iv = z_raw cap [0, 2] (since we only assert the inequality for z in (0, 2)).
    // Always puts -e^{-d2/2} - e^{-d3/2} inside Jet3 (C^inf on all of R^3!).
    // Puts 1/r2 (resp. 1/r3) inside Jet3 iff r2 > 1/16 (resp. r3 > 1/16) on z_raw (so C^inf on B!).
    // Puts g0 - e^{-d1/2} + 1/r4 - e^{-d4/2} inside Jet3 iff z_raw subset [0, 2] and u_sign != 0!
    bool build_kspec(Iv z_raw, Iv z_iv, Iv c_iv, Iv z0_iv, Iv d1_iv, Iv omc_iv,
                     int u_sign, KSpec& ks_out) const noexcept {
        Iv d1c = iv::intersect(d1_iv, Iv{0.0, 2.0});
        Iv d2c = iv::intersect(z_iv + z0_iv, Iv{0.0, 4.0});
        Iv d3c = iv::intersect(iv::pt(4.0) - d2c, Iv{0.0, 4.0});
        Iv d4c = iv::intersect(iv::pt(4.0) - d1c, Iv{2.0, 4.0});
        Iv omc = iv::intersect(omc_iv, Iv{0.0, 2.0});
        if (!iv::is_valid(d1c) || !iv::is_valid(d2c) ||
            !iv::is_valid(d3c) || !iv::is_valid(d4c) || !iv::is_valid(omc)) return false;

        double kc = rtab.lookup_ub(d1c, c_iv);
        kc = iv::add_up(kc, rtab.lookup_ub(d2c, c_iv));
        kc = iv::add_up(kc, rtab.lookup_ub(d3c, c_iv));
        kc = iv::add_up(kc, rtab.lookup_ub(d4c, c_iv));

        KSpec ks;
        ks.u_sign = u_sign;
        if (u_sign != 0 && z_raw.lo >= 0.0 && z_raw.hi <= 2.0) {
            ks.in_g0 = true;
        } else {
            ks.in_g0 = false;
            Iv zg = iv::iv_max(z_iv, z0_iv);
            Iv zl = iv::iv_min(z_iv, z0_iv);
            Iv g0 = -(iv::iv_cos_unit(kk * (iv::pt(2.0) - zg)) * iv::iv_cos_unit(kk * zl)) / kk_sin + inv_lH;
            if (!iv::is_valid(g0)) return false;
            double e1_lo = iv::exp_dn(iv::mul_dn(-0.5, d1c.hi));
            double e4_lo = iv::exp_dn(iv::mul_dn(-0.5, d4c.hi));
            double sh4l = iv::sinh_dn(iv::mul_dn(0.5, d4c.lo));
            if (!iv::is_fin(sh4l) || sh4l < 0.0) return false;
            double r4_lo = iv::sqrt_dn(iv::add_dn(iv::mul_dn(4.0, iv::mul_dn(sh4l, sh4l)),
                                                  iv::mul_dn(2.0, omc.lo)));
            if (!iv::is_fin(r4_lo) || r4_lo <= 0.0) return false;
            kc = iv::add_up(kc, g0.hi);
            kc = iv::sub_up(kc, e1_lo);
            kc = iv::sub_up(kc, e4_lo);
            kc = iv::add_up(kc, iv::div_up(1.0, r4_lo));
        }

        // Check r2, r3 on FULL (unclamped) z_raw for smoothness on B!
        Iv d2r = z_raw + z0_iv;
        Iv d3r = iv::pt(4.0) - d2r;
        double d2r_min = iv::iv_abs(d2r).lo;
        double d3r_min = iv::iv_abs(d3r).lo;
        double sh2r = iv::sinh_dn(iv::mul_dn(0.5, d2r_min));
        double sh3r = iv::sinh_dn(iv::mul_dn(0.5, d3r_min));
        double r2r_lo = iv::sqrt_dn(iv::add_dn(iv::mul_dn(4.0, iv::mul_dn(sh2r, sh2r)),
                                               iv::mul_dn(2.0, omc.lo)));
        double r3r_lo = iv::sqrt_dn(iv::add_dn(iv::mul_dn(4.0, iv::mul_dn(sh3r, sh3r)),
                                               iv::mul_dn(2.0, omc.lo)));
        double we = 0.0;
        Iv t_iv = z_iv - 1.0;
        if (iv::is_fin(r2r_lo) && r2r_lo > 0.0625) {
            ks.in_r2 = true;
        } else {
            double sh2l = iv::sinh_dn(iv::mul_dn(0.5, d2c.lo));
            if (!iv::is_fin(sh2l)) return false;
            if (sh2l < 0.0) sh2l = 0.0;
            double r2_lo = iv::sqrt_dn(iv::add_dn(iv::mul_dn(4.0, iv::mul_dn(sh2l, sh2l)),
                                                  iv::mul_dn(2.0, omc.lo)));
            if (!iv::is_fin(r2_lo)) return false;
            if (r2_lo > 0.0625) {
                kc = iv::add_up(kc, iv::div_up(1.0, r2_lo));
            } else {
                Iv fac = z_iv * iv::sqr(iv::pt(2.0) - z_iv) * iv::sqr(iv::pt(1.0) + iv::sqr(t_iv));
                if (!iv::is_valid(fac)) return false;
                double rat = 1.0;
                if (r2_lo > 0.0) {
                    double q = iv::div_up(z_iv.hi, r2_lo);
                    if (q < rat) rat = q;
                }
                we = iv::add_up(we, iv::mul_up(fac.hi, rat));
            }
        }
        if (iv::is_fin(r3r_lo) && r3r_lo > 0.0625) {
            ks.in_r3 = true;
        } else {
            double sh3l = iv::sinh_dn(iv::mul_dn(0.5, d3c.lo));
            if (!iv::is_fin(sh3l)) return false;
            if (sh3l < 0.0) sh3l = 0.0;
            double r3_lo = iv::sqrt_dn(iv::add_dn(iv::mul_dn(4.0, iv::mul_dn(sh3l, sh3l)),
                                                  iv::mul_dn(2.0, omc.lo)));
            if (!iv::is_fin(r3_lo)) return false;
            if (r3_lo > 0.0625) {
                kc = iv::add_up(kc, iv::div_up(1.0, r3_lo));
            } else {
                Iv tmz = iv::pt(2.0) - z_iv;
                Iv fac = iv::sqr(z_iv) * tmz * iv::sqr(iv::pt(1.0) + iv::sqr(t_iv));
                if (!iv::is_valid(fac)) return false;
                double rat = 1.0;
                if (r3_lo > 0.0) {
                    double q = iv::div_up(tmz.hi, r3_lo);
                    if (q < rat) rat = q;
                }
                we = iv::add_up(we, iv::mul_up(fac.hi, rat));
            }
        }
        if (!iv::is_fin(kc) || !iv::is_fin(we) || we < 0.0) return false;
        ks.K_const = kc;
        ks.w_ex = we;
        ks_out = ks;
        return true;
    }

    Iv eval_Ksm_pt(Iv z, Iv z0, Iv u, Iv omc, const KSpec& ks) const noexcept {
        Iv d2 = z + z0, d3 = iv::pt(4.0) - d2;
        Iv K = iv::pt(ks.K_const) - iv::iv_exp(d2 * (-0.5)) - iv::iv_exp(d3 * (-0.5));
        if (ks.in_r2) {
            K = K + iv::pt(1.0) / iv::iv_sqrt(iv::sqr(iv::iv_sinh(d2 * 0.5)) * 4.0 + omc * 2.0);
        }
        if (ks.in_r3) {
            K = K + iv::pt(1.0) / iv::iv_sqrt(iv::sqr(iv::iv_sinh(d3 * 0.5)) * 4.0 + omc * 2.0);
        }
        if (ks.in_g0) {
            Iv d1 = (ks.u_sign > 0) ? u : -u;
            Iv d4 = iv::pt(4.0) - d1;
            Iv zg = (ks.u_sign > 0) ? z : z0;
            Iv zl = (ks.u_sign > 0) ? z0 : z;
            Iv g0 = -(iv::iv_cos_unit(kk * (iv::pt(2.0) - zg)) * iv::iv_cos_unit(kk * zl)) / kk_sin + inv_lH;
            K = K + g0 - iv::iv_exp(d1 * (-0.5)) - iv::iv_exp(d4 * (-0.5))
                  + iv::pt(1.0) / iv::iv_sqrt(iv::sqr(iv::iv_sinh(d4 * 0.5)) * 4.0 + omc * 2.0);
        }
        return K;
    }

    Jet3 eval_Ksm_jet(const Jet3& z, const Jet3& z0, const Jet3& u, const Jet3& omc,
                      const KSpec& ks) const noexcept {
        Jet3 d2 = z + z0, d3 = 4.0 - d2;
        Jet3 K = ks.K_const - iv::j_exp(d2 * (-0.5)) - iv::j_exp(d3 * (-0.5));
        if (ks.in_r2) {
            K = K + iv::j_inv_sqrt(iv::j_sqr(iv::j_sinh(d2 * 0.5)) * 4.0 + omc * 2.0);
        }
        if (ks.in_r3) {
            K = K + iv::j_inv_sqrt(iv::j_sqr(iv::j_sinh(d3 * 0.5)) * 4.0 + omc * 2.0);
        }
        if (ks.in_g0) {
            Jet3 d1 = (ks.u_sign > 0) ? u : -u;
            Jet3 d4 = 4.0 - d1;
            const Jet3& zg = (ks.u_sign > 0) ? z : z0;
            const Jet3& zl = (ks.u_sign > 0) ? z0 : z;
            Iv inv_kks = iv::pt(1.0) / kk_sin;
            Jet3 g0 = inv_lH - (iv::j_cos_unit((2.0 - zg) * kk) * iv::j_cos_unit(zl * kk)) * inv_kks;
            K = K + g0 - iv::j_exp(d1 * (-0.5)) - iv::j_exp(d4 * (-0.5))
                  + iv::j_inv_sqrt(iv::j_sqr(iv::j_sinh(d4 * 0.5)) * 4.0 + omc * 2.0);
        }
        return K;
    }

    // 1D-centered recursive-MVT evaluation of S_p(r) = sum_j c_j b_j^p e^{-b_j r} (p=0,1,2)
    // and derivatives S_p'(r) = -S_{p+1}(r) (using S_p(r) in S_p(rm) - S_{p+1}(r_iv)*[-hr, hr]).
    // Eliminates alternating-sign cancellation among cusp coefficients c_j!
    void eval_expsum3_jet(const std::vector<Iv>& c, const Iv* em, const Iv* eiv,
                          const Jet3& r, double hr, Jet3 out[3]) const noexcept {
        Iv sm[4] = {iv::pt(0.0), iv::pt(0.0), iv::pt(0.0), iv::pt(0.0)};
        Iv sd[5] = {iv::pt(0.0), iv::pt(0.0), iv::pt(0.0), iv::pt(0.0), iv::pt(0.0)};
        for (std::size_t j = 0; j < bs.size(); ++j) {
            Iv bj = bs[j];
            Iv tm = c[j] * em[j];
            Iv td = c[j] * eiv[j];
            sm[0] = sm[0] + tm; sd[0] = sd[0] + td;
            tm = tm * bj; td = td * bj;
            sm[1] = sm[1] + tm; sd[1] = sd[1] + td;
            tm = tm * bj; td = td * bj;
            sm[2] = sm[2] + tm; sd[2] = sd[2] + td;
            tm = tm * bj; td = td * bj;
            sm[3] = sm[3] + tm; sd[3] = sd[3] + td;
            td = td * bj;
            sd[4] = sd[4] + td;
        }
        Iv dr = iv::make(-hr, hr);
        Iv sv[4];
        sv[3] = iv::intersect(sd[3], sm[3] - sd[4] * dr);
        sv[2] = iv::intersect(sd[2], sm[2] - sv[3] * dr);
        sv[1] = iv::intersect(sd[1], sm[1] - sv[2] * dr);
        sv[0] = iv::intersect(sd[0], sm[0] - sv[1] * dr);
        for (int p = 0; p < 3; ++p) {
            Iv dp = -sv[p + 1];
            out[p] = Jet3{sv[p], dp * r.d0, dp * r.d1, dp * r.d2};
        }
    }

    bool check_bc(std::uint64_t& n_bc, std::string& err) const {
        Iv tH = is_v ? iv::exp_scalar(1.0) : iv::pt(0.0);
        for (int zs : {-1, 1}) {
            Iv zsi = iv::pt(static_cast<double>(zs));
            for (int top = 0; top <= 1; ++top) {
                Iv tv = iv::pt(top ? 1.0 : -1.0);
                Iv phi = top ? pH : iv::pt(0.0);
                Iv env = iv::iv_exp(is_v ? ge * (phi - pH) : ge * phi);
                Iv envo = iv::iv_exp(is_v ? go * phi : go * (phi - pH));
                Iv fl[4];
                for (int l = 0; l <= L_F; ++l) {
                    Iv v = (fp0[l].q.eval_pt(tv) + zsi * fp1[l].q.eval_pt(tv)) * env;
                    if (fp0[l].has_opp) {
                        v = v + (fp0[l].qo.eval_pt(tv) + zsi * fp1[l].qo.eval_pt(tv)) * envo;
                    }
                    fl[l] = v;
                }
                std::vector<std::pair<double, double>> st = {{-1.0, 1.0}};
                int cnt = 0;
                while (!st.empty()) {
                    auto [ca, cb] = st.back(); st.pop_back();
                    ++n_bc; ++cnt;
                    if (cnt > 16384) {
                        err = top ? "BC at z=2 failed" : "BC at z=0 failed";
                        return false;
                    }
                    Iv ci = iv::make(ca, cb);
                    Iv val = fl[0];
                    if (L_F >= 1) val = val + fl[1] * ci;
                    if (L_F >= 2) val = val + fl[2] * ((iv::sqr(ci) * 3.0 - 1.0) * 0.5);
                    if (L_F >= 3) val = val + fl[3] * ((ci * (iv::sqr(ci) * 5.0 - 3.0)) * 0.5);
                    bool pass = top ? iv::nonneg(val - tH) : iv::strictly_pos(val);
                    if (pass) continue;
                    double cm, h;
                    if (!iv::mid_rad(ca, cb, cm, h) || cm == ca || cm == cb) {
                        err = top ? "BC at z=2 failed (min width)" : "BC at z=0 failed (min width)";
                        return false;
                    }
                    st.push_back({ca, cm});
                    st.push_back({cm, cb});
                }
            }
        }
        return true;
    }

    // Near-pole core (divided by ef = exp(sg * (z0 - z0m))):
    // Point-interval version (for midpoint) and Jet3 version (for gradient on box).
    void eval_near_pt(Iv r, Iv xi, Iv z0, const KSpec& ks,
                      Iv& u_out, Iv& P_out, Iv& Lr_out, Iv& rL_out) const noexcept {
        Iv s = r * xi * 0.5;
        Iv u = iv::iv_asinh_small(s) * 2.0;
        Iv hs = iv::iv_asinh_over_s(s);
        Iv xi2 = iv::sqr(xi);
        Iv s2 = iv::sqr(s);
        Iv omc = iv::sqr(r) * (iv::pt(1.0) - xi2) * 0.5;
        Iv shu_r = xi * iv::iv_sqrt(iv::pt(1.0) + s2);
        Iv z = z0 + u, t = z - 1.0, c = iv::pt(1.0) - omc;
        Iv sig = xi * hs;
        Iv curv = r * (xi2 * 4.0 - 3.0) * 0.125;
        Iv chpc4 = (iv::pt(2.0) + s2 * 2.0 - omc) * 0.25;
        Iv dz0 = z0 - z0m;
        Iv zeta = dz0 * inv_z0h;

        Iv phi = P_phi.eval_pt(t);
        Iv w = P_w.eval_pt(t), wp = P_wp.eval_pt(t), wpp = P_wpp.eval_pt(t);
        Iv env_r = iv::iv_exp((is_v ? ge * (phi - pH) : ge * phi) - sg * dz0);
        Iv envo_r = iv::iv_exp((is_v ? go * phi : go * (phi - pH)) - sg * dz0);
        Iv Ksm = eval_Ksm_pt(z, z0, u, omc, ks);
        Iv q_sub = alpha * (w * Ksm + ks.w_ex);
        Iv q_eff = w * (beta - alpha * Ksm) - alpha * ks.w_ex;

        Iv P2 = (L_F >= 2) ? (iv::sqr(c) * 3.0 - 1.0) * 0.5 : iv::pt(0.0);
        Iv P3 = (L_F >= 3) ? (c * (iv::sqr(c) * 5.0 - 3.0)) * 0.5 : iv::pt(0.0);
        Iv Fe = iv::pt(0.0), Me = iv::pt(0.0), Fo = iv::pt(0.0), Mo = iv::pt(0.0);
        for (int l = 0; l <= L_F; ++l) {
            Iv ql = fp0[l].q.eval_pt(t) + zeta * fp1[l].q.eval_pt(t);
            Iv Ml = fp0[l].M.eval_pt(t) + zeta * fp1[l].M.eval_pt(t);
            Iv Pl = (l == 0) ? iv::pt(1.0) : (l == 1 ? c : (l == 2 ? P2 : P3));
            Fe = Fe + ql * Pl; Me = Me + Ml * Pl;
            if (fp0[l].has_opp) {
                Iv qol = fp0[l].qo.eval_pt(t) + zeta * fp1[l].qo.eval_pt(t);
                Iv Mol = fp0[l].Mo.eval_pt(t) + zeta * fp1[l].Mo.eval_pt(t);
                Fo = Fo + qol * Pl; Mo = Mo + Mol * Pl;
            }
        }
        Iv u_tot = Fe * env_r + Fo * envo_r;
        Iv L_rest = (Me - q_sub * Fe) * env_r + (Mo - q_sub * Fo) * envo_r;

        Iv wL = (iv::pt(1.0) - zeta) * 0.5, wR = (iv::pt(1.0) + zeta) * 0.5;
        bool pk_ok[3] = {false, false, false};
        Iv pk_euh[3], pk_eu2[3], pk_eur2[3];
        for (const auto& pl : pls) {
            int kd = pl.kind;
            if (!pk_ok[kd]) {
                Iv uc = (kd == 1) ? u : (kd == 0 ? z : (z - 2.0));
                Iv r2c = (kd == 1) ? iv::sqr(r) : (iv::sqr(iv::iv_sinh(uc * 0.5)) * 4.0 + omc * 2.0);
                Iv euh = iv::iv_exp(uc * 0.5);
                Iv eu = iv::sqr(euh);
                pk_euh[kd] = euh; pk_eu2[kd] = iv::sqr(eu); pk_eur2[kd] = eu * r2c;
                pk_ok[kd] = true;
            }
            Iv gk = pl.cL * wL + pl.cR * wR;
            Iv Dc = pk_eur2[kd] + pl.a2;
            Iv gp = gk * (pk_euh[kd] / iv::iv_sqrt(Dc));
            u_tot = u_tot + gp;
            L_rest = L_rest + gp * ((pl.a2 * 1.5) * pk_eu2[kd] / iv::sqr(Dc) + q_eff);
        }

        Iv pole_sum = iv::pt(0.0);
        for (std::size_t j = 0; j < bs.size(); ++j) {
            Iv bj = bs[j], b2j = b2s[j];
            Iv eb = iv::iv_exp((-bj) * r);
            Iv Aj = A0[j] + zeta * (A1[j] + zeta * A2[j]);
            Iv Bj = B0[j] + zeta * B1[j];
            Iv Cj = C0[j] + zeta * C1[j];
            Iv pu = Aj + u * (Bj + Cj * u);
            Iv pup = Bj + Cj * u * 2.0;
            Iv g = w * pu;
            Iv gp = wp * pu + w * pup;
            Iv gpp = wpp * pu + wp * pup * 2.0 + w * Cj * 2.0;
            u_tot = u_tot + g * eb;
            pole_sum = pole_sum + Aj * bj * eb;
            Iv coef = w * (Bj + Cj * u) * sig * bj
                    + g * (bj * curv - b2j * chpc4 + 0.125 + q_eff)
                    + gp * bj * shu_r - gpp * 0.5;
            L_rest = L_rest + coef * eb;
        }
        u_out = u_tot;
        P_out = pole_sum - alpha * u_tot;
        Lr_out = L_rest;
        rL_out = w * P_out + r * L_rest;
    }

    void eval_near_jet(const Jet3& r, const Jet3& xi, const Jet3& z0,
                       const KSpec& ks,
                       Jet3& u_out, Jet3& P_out, Jet3& Lr_out, Jet3& rL_out) const noexcept {
        Jet3 s = r * xi * 0.5;
        Jet3 u = iv::j_asinh_small(s) * 2.0;
        Jet3 hs = iv::j_asinh_over_s(s);
        Jet3 xi2 = iv::j_sqr(xi);
        Jet3 s2 = iv::j_sqr(s);
        Jet3 omc = iv::j_sqr(r) * (1.0 - xi2) * 0.5;
        if (iv::is_valid(omc.v) && omc.v.lo < 0.0 && omc.v.hi >= 0.0) omc.v.lo = 0.0;  // valid since |xi| <= 1
        Jet3 shu_r = xi * iv::j_sqrt(1.0 + s2);
        Jet3 z = z0 + u, t = z - 1.0, c = 1.0 - omc;
        Jet3 sig = xi * hs;
        Jet3 curv = r * (xi2 * 4.0 - 3.0) * 0.125;
        Jet3 chpc4 = (2.0 + s2 * 2.0 - omc) * 0.25;
        Jet3 dz0 = z0 - z0m;
        Jet3 zeta = dz0 * inv_z0h;

        Jet3 phi = P_phi.eval_jet(t);
        Jet3 w = P_w.eval_jet(t), wp = P_wp.eval_jet(t), wpp = P_wpp.eval_jet(t);
        if (iv::is_valid(w.v) && w.v.lo < 0.0 && w.v.hi >= 0.0) w.v.lo = 0.0;  // w = (1 - t^4)^2 >= 0 on all of R
        Jet3 env_r = iv::j_exp((is_v ? (phi - pH) * ge : phi * ge) - dz0 * sg);
        Jet3 envo_r = iv::j_exp((is_v ? phi * go : (phi - pH) * go) - dz0 * sg);
        Jet3 Ksm = eval_Ksm_jet(z, z0, u, omc, ks);
        Jet3 aK = Ksm * alpha;
        Iv aw = alpha * ks.w_ex;
        Jet3 q_sub = w * aK + aw;
        Jet3 q_eff = w * (beta - aK) - aw;

        Jet3 c2 = (L_F >= 2) ? iv::j_sqr(c) : iv::jconst(0.0);
        Jet3 P2 = (L_F >= 2) ? (c2 * 3.0 - 1.0) * 0.5 : iv::jconst(0.0);
        Jet3 P3 = (L_F >= 3) ? (c * (c2 * 5.0 - 3.0)) * 0.5 : iv::jconst(0.0);
        Jet3 Fe = iv::jconst(0.0), Me = iv::jconst(0.0);
        Jet3 Fo = iv::jconst(0.0), Mo = iv::jconst(0.0);
        for (int l = 0; l <= L_F; ++l) {
            Jet3 ql = fp0[l].q.eval_jet(t) + zeta * fp1[l].q.eval_jet(t);
            Jet3 Ml = fp0[l].M.eval_jet(t) + zeta * fp1[l].M.eval_jet(t);
            if (l == 0) { Fe = ql; Me = Ml; }
            else if (l == 1) { Fe = Fe + ql * c; Me = Me + Ml * c; }
            else if (l == 2) { Fe = Fe + ql * P2; Me = Me + Ml * P2; }
            else { Fe = Fe + ql * P3; Me = Me + Ml * P3; }
            if (fp0[l].has_opp) {
                Jet3 qol = fp0[l].qo.eval_jet(t) + zeta * fp1[l].qo.eval_jet(t);
                Jet3 Mol = fp0[l].Mo.eval_jet(t) + zeta * fp1[l].Mo.eval_jet(t);
                if (l == 0) { Fo = qol; Mo = Mol; }
                else { Fo = Fo + qol * c; Mo = Mo + Mol * c; }
            }
        }
        Jet3 u_tot = Fe * env_r + Fo * envo_r;
        Jet3 L_rest = (Me - q_sub * Fe) * env_r + (Mo - q_sub * Fo) * envo_r;

        Jet3 wL = (1.0 - zeta) * 0.5, wR = (1.0 + zeta) * 0.5;
        bool pk_ok[3] = {false, false, false};
        Jet3 pk_euh[3], pk_eu2[3], pk_eur2[3];
        for (const auto& pl : pls) {
            int kd = pl.kind;
            if (!pk_ok[kd]) {
                Jet3 uc = (kd == 1) ? u : (kd == 0 ? z : (z - 2.0));
                Jet3 r2c = (kd == 1) ? iv::j_sqr(r) : (iv::j_sqr(iv::j_sinh(uc * 0.5)) * 4.0 + omc * 2.0);
                Jet3 euh = iv::j_exp(uc * 0.5);
                Jet3 eu = iv::j_sqr(euh);
                pk_euh[kd] = euh; pk_eu2[kd] = iv::j_sqr(eu); pk_eur2[kd] = eu * r2c;
                pk_ok[kd] = true;
            }
            Jet3 gk = wL * pl.cL + wR * pl.cR;
            Jet3 Dc = pk_eur2[kd] + pl.a2;
            Jet3 gp = gk * (pk_euh[kd] * iv::j_inv_sqrt(Dc));
            u_tot = u_tot + gp;
            L_rest = L_rest + gp * ((pk_eu2[kd] * (pl.a2 * 1.5)) / iv::j_sqr(Dc) + q_eff);
        }

        double rm_c, hr_c;
        if (!iv::mid_rad(r.v.lo, r.v.hi, rm_c, hr_c)) {
            u_out = P_out = Lr_out = rL_out = iv::jconst(iv::nan_iv());
            return;
        }
        Iv em[16], eiv[16];
        for (std::size_t j = 0; j < bs.size(); ++j) {
            em[j] = iv::iv_exp((-bs[j]) * rm_c);
            eiv[j] = iv::iv_exp((-bs[j]) * r.v);
        }
        Jet3 sA0[3], sA1[3], sA2[3], sB0[3], sB1[3], sC0[3], sC1[3];
        eval_expsum3_jet(A0, em, eiv, r, hr_c, sA0);
        eval_expsum3_jet(A1, em, eiv, r, hr_c, sA1);
        eval_expsum3_jet(A2, em, eiv, r, hr_c, sA2);
        eval_expsum3_jet(B0, em, eiv, r, hr_c, sB0);
        eval_expsum3_jet(B1, em, eiv, r, hr_c, sB1);
        eval_expsum3_jet(C0, em, eiv, r, hr_c, sC0);
        eval_expsum3_jet(C1, em, eiv, r, hr_c, sC1);
        Jet3 SA[3], SB[3], SC[3], U[3];
        for (int p = 0; p < 3; ++p) {
            SA[p] = sA0[p] + zeta * (sA1[p] + zeta * sA2[p]);
            SB[p] = sB0[p] + zeta * sB1[p];
            SC[p] = sC0[p] + zeta * sC1[p];
            U[p] = SA[p] + u * (SB[p] + u * SC[p]);
        }
        Jet3 Up0 = SB[0] + u * SC[0] * 2.0;
        Jet3 Up1 = SB[1] + u * SC[1] * 2.0;
        u_tot = u_tot + w * U[0];
        Jet3 pole_sum = SA[1];
        L_rest = L_rest
               + w * ((SB[1] + u * SC[1]) * sig + curv * U[1] - chpc4 * U[2] + (q_eff + 0.125) * U[0])
               + (wp * U[1] + w * Up1) * shu_r
               - (wpp * U[0] + wp * Up0 * 2.0 + w * SC[0] * 2.0) * 0.5;
        u_out = u_tot;
        P_out = pole_sum - u_tot * alpha;
        Lr_out = L_rest;
        rL_out = w * P_out + r * L_rest;
    }

    // Far-region core (divided by env(z) > 0 if div_env else ef(z0) > 0), requires r2 > 0 on box.
    void eval_far_pt(Iv z, Iv c, Iv z0, const KSpec& ks, bool div_env,
                     Iv& u_out, Iv& L_out) const noexcept {
        Iv u = z - z0, t = z - 1.0, omc = iv::pt(1.0) - c;
        Iv r2 = iv::sqr(iv::iv_sinh(u * 0.5)) * 4.0 + omc * 2.0;
        Iv r = iv::iv_sqrt(r2);
        Iv inv_r = iv::pt(1.0) / r;
        Iv dz0 = z0 - z0m, zeta = dz0 * inv_z0h;
        Iv phi = P_phi.eval_pt(t);
        Iv w = P_w.eval_pt(t), wp = P_wp.eval_pt(t), wpp = P_wpp.eval_pt(t);
        Iv Ktot = inv_r + eval_Ksm_pt(z, z0, u, omc, ks);
        Iv q_sub = alpha * (w * Ktot + ks.w_ex);
        Iv q_eff = w * (beta - alpha * Ktot) - alpha * ks.w_ex;
        Iv log_env = is_v ? ge * (phi - pH) : ge * phi;
        Iv log_envo = is_v ? go * phi : go * (phi - pH);
        Iv log_ef = sg * dz0;
        Iv env_r = div_env ? iv::pt(1.0) : iv::iv_exp(log_env - log_ef);
        Iv envo_r = iv::iv_exp(log_envo - (div_env ? log_env : log_ef));
        Iv ef_r = div_env ? iv::iv_exp(log_ef - log_env) : iv::pt(1.0);

        Iv P2 = (L_F >= 2) ? (iv::sqr(c) * 3.0 - 1.0) * 0.5 : iv::pt(0.0);
        Iv P3 = (L_F >= 3) ? (c * (iv::sqr(c) * 5.0 - 3.0)) * 0.5 : iv::pt(0.0);
        Iv Fe = iv::pt(0.0), Me = iv::pt(0.0), Fo = iv::pt(0.0), Mo = iv::pt(0.0);
        for (int l = 0; l <= L_F; ++l) {
            Iv ql = fp0[l].q.eval_pt(t) + zeta * fp1[l].q.eval_pt(t);
            Iv Ml = fp0[l].M.eval_pt(t) + zeta * fp1[l].M.eval_pt(t);
            Iv Pl = (l == 0) ? iv::pt(1.0) : (l == 1 ? c : (l == 2 ? P2 : P3));
            Fe = Fe + ql * Pl; Me = Me + Ml * Pl;
            if (fp0[l].has_opp) {
                Iv qol = fp0[l].qo.eval_pt(t) + zeta * fp1[l].qo.eval_pt(t);
                Iv Mol = fp0[l].Mo.eval_pt(t) + zeta * fp1[l].Mo.eval_pt(t);
                Fo = Fo + qol * Pl; Mo = Mo + Mol * Pl;
            }
        }
        Iv u_tot = Fe * env_r + Fo * envo_r;
        Iv L_tot = (Me - q_sub * Fe) * env_r + (Mo - q_sub * Fo) * envo_r;

        Iv wL = (iv::pt(1.0) - zeta) * 0.5, wR = (iv::pt(1.0) + zeta) * 0.5;
        Iv up = iv::pt(0.0), lp = iv::pt(0.0);
        bool pk_ok[3] = {false, false, false};
        Iv pk_euh[3], pk_eu2[3], pk_eur2[3];
        for (const auto& pl : pls) {
            int kd = pl.kind;
            if (!pk_ok[kd]) {
                Iv uc = (kd == 1) ? u : (kd == 0 ? z : (z - 2.0));
                Iv r2c = (kd == 1) ? r2 : (iv::sqr(iv::iv_sinh(uc * 0.5)) * 4.0 + omc * 2.0);
                Iv euh = iv::iv_exp(uc * 0.5);
                Iv eu = iv::sqr(euh);
                pk_euh[kd] = euh; pk_eu2[kd] = iv::sqr(eu); pk_eur2[kd] = eu * r2c;
                pk_ok[kd] = true;
            }
            Iv gk = pl.cL * wL + pl.cR * wR;
            Iv Dc = pk_eur2[kd] + pl.a2;
            Iv gp = gk * (pk_euh[kd] / iv::iv_sqrt(Dc));
            up = up + gp;
            lp = lp + gp * ((pl.a2 * 1.5) * pk_eu2[kd] / iv::sqr(Dc) + q_eff);
        }
        Iv chu = iv::iv_cosh(u), shu = iv::iv_sinh(u);
        Iv c3 = (chu + c * 3.0) * 0.25 * inv_r;
        Iv c1 = (chu + c) * 0.25;
        Iv sr = shu * inv_r;
        Iv ucs = iv::pt(0.0), lcs = iv::pt(0.0);
        for (std::size_t j = 0; j < bs.size(); ++j) {
            Iv bj = bs[j], b2j = b2s[j];
            Iv eb = iv::iv_exp((-bj) * r);
            Iv Aj = A0[j] + zeta * (A1[j] + zeta * A2[j]);
            Iv Bj = B0[j] + zeta * B1[j];
            Iv Cj = C0[j] + zeta * C1[j];
            Iv pu = Aj + u * (Bj + Cj * u);
            Iv pup = Bj + Cj * u * 2.0;
            Iv g = w * pu, gp = wp * pu + w * pup, gpp = wpp * pu + wp * pup * 2.0 + w * Cj * 2.0;
            ucs = ucs + g * eb;
            lcs = lcs + (g * (bj * c3 - b2j * c1 + 0.125 + q_eff) + gp * bj * sr - gpp * 0.5) * eb;
        }
        u_out = u_tot + ef_r * (up + ucs);
        L_out = L_tot + ef_r * (lp + lcs);
    }

    void eval_far_jet(const Jet3& z, const Jet3& c, const Jet3& z0,
                      const KSpec& ks, bool div_env,
                      Jet3& u_out, Jet3& L_out) const noexcept {
        Jet3 u = z - z0, t = z - 1.0, omc = 1.0 - c;
        if (iv::is_valid(omc.v) && omc.v.lo < 0.0 && omc.v.hi >= 0.0) omc.v.lo = 0.0;  // c <= 1
        Jet3 r2 = iv::j_sqr(iv::j_sinh(u * 0.5)) * 4.0 + omc * 2.0;
        Jet3 r = iv::j_sqrt(r2);
        Jet3 inv_r = iv::j_inv_sqrt(r2);
        Jet3 dz0 = z0 - z0m, zeta = dz0 * inv_z0h;
        Jet3 phi = P_phi.eval_jet(t);
        Jet3 w = P_w.eval_jet(t), wp = P_wp.eval_jet(t), wpp = P_wpp.eval_jet(t);
        if (iv::is_valid(w.v) && w.v.lo < 0.0 && w.v.hi >= 0.0) w.v.lo = 0.0;
        Jet3 aK = (inv_r + eval_Ksm_jet(z, z0, u, omc, ks)) * alpha;
        Iv aw = alpha * ks.w_ex;
        Jet3 q_sub = w * aK + aw;
        Jet3 q_eff = w * (beta - aK) - aw;
        Jet3 log_env = is_v ? (phi - pH) * ge : phi * ge;
        Jet3 log_envo = is_v ? phi * go : (phi - pH) * go;
        Jet3 log_ef = dz0 * sg;
        Jet3 env_r = div_env ? iv::jconst(1.0) : iv::j_exp(log_env - log_ef);
        Jet3 envo_r = iv::j_exp(log_envo - (div_env ? log_env : log_ef));
        Jet3 ef_r = div_env ? iv::j_exp(log_ef - log_env) : iv::jconst(1.0);

        Jet3 c2 = (L_F >= 2) ? iv::j_sqr(c) : iv::jconst(0.0);
        Jet3 P2 = (L_F >= 2) ? (c2 * 3.0 - 1.0) * 0.5 : iv::jconst(0.0);
        Jet3 P3 = (L_F >= 3) ? (c * (c2 * 5.0 - 3.0)) * 0.5 : iv::jconst(0.0);
        Jet3 Fe = iv::jconst(0.0), Me = iv::jconst(0.0);
        Jet3 Fo = iv::jconst(0.0), Mo = iv::jconst(0.0);
        for (int l = 0; l <= L_F; ++l) {
            Jet3 ql = fp0[l].q.eval_jet(t) + zeta * fp1[l].q.eval_jet(t);
            Jet3 Ml = fp0[l].M.eval_jet(t) + zeta * fp1[l].M.eval_jet(t);
            if (l == 0) { Fe = ql; Me = Ml; }
            else if (l == 1) { Fe = Fe + ql * c; Me = Me + Ml * c; }
            else if (l == 2) { Fe = Fe + ql * P2; Me = Me + Ml * P2; }
            else { Fe = Fe + ql * P3; Me = Me + Ml * P3; }
            if (fp0[l].has_opp) {
                Jet3 qol = fp0[l].qo.eval_jet(t) + zeta * fp1[l].qo.eval_jet(t);
                Jet3 Mol = fp0[l].Mo.eval_jet(t) + zeta * fp1[l].Mo.eval_jet(t);
                if (l == 0) { Fo = qol; Mo = Mol; }
                else { Fo = Fo + qol * c; Mo = Mo + Mol * c; }
            }
        }
        Jet3 u_tot = div_env ? (Fe + Fo * envo_r) : (Fe * env_r + Fo * envo_r);
        Jet3 L_tot = div_env ? ((Me - q_sub * Fe) + (Mo - q_sub * Fo) * envo_r)
                             : ((Me - q_sub * Fe) * env_r + (Mo - q_sub * Fo) * envo_r);

        Jet3 wL = (1.0 - zeta) * 0.5, wR = (1.0 + zeta) * 0.5;
        Jet3 up = iv::jconst(0.0), lp = iv::jconst(0.0);
        bool pk_ok[3] = {false, false, false};
        Jet3 pk_euh[3], pk_eu2[3], pk_eur2[3];
        for (const auto& pl : pls) {
            int kd = pl.kind;
            if (!pk_ok[kd]) {
                Jet3 uc = (kd == 1) ? u : (kd == 0 ? z : (z - 2.0));
                Jet3 r2c = (kd == 1) ? r2 : (iv::j_sqr(iv::j_sinh(uc * 0.5)) * 4.0 + omc * 2.0);
                Jet3 euh = iv::j_exp(uc * 0.5);
                Jet3 eu = iv::j_sqr(euh);
                pk_euh[kd] = euh; pk_eu2[kd] = iv::j_sqr(eu); pk_eur2[kd] = eu * r2c;
                pk_ok[kd] = true;
            }
            Jet3 gk = wL * pl.cL + wR * pl.cR;
            Jet3 Dc = pk_eur2[kd] + pl.a2;
            Jet3 gp = gk * (pk_euh[kd] * iv::j_inv_sqrt(Dc));
            up = up + gp;
            lp = lp + gp * ((pk_eu2[kd] * (pl.a2 * 1.5)) / iv::j_sqr(Dc) + q_eff);
        }
        Jet3 chu = iv::j_cosh(u), shu = iv::j_sinh(u);
        Jet3 c3 = (chu + c * 3.0) * 0.25 * inv_r;
        Jet3 c1 = (chu + c) * 0.25;
        Jet3 sr = shu * inv_r;
        double rm_c, hr_c;
        if (!iv::mid_rad(r.v.lo, r.v.hi, rm_c, hr_c)) {
            u_out = L_out = iv::jconst(iv::nan_iv());
            return;
        }
        Iv em[16], eiv[16];
        for (std::size_t j = 0; j < bs.size(); ++j) {
            em[j] = iv::iv_exp((-bs[j]) * rm_c);
            eiv[j] = iv::iv_exp((-bs[j]) * r.v);
        }
        Jet3 sA0[3], sA1[3], sA2[3], sB0[3], sB1[3], sC0[3], sC1[3];
        eval_expsum3_jet(A0, em, eiv, r, hr_c, sA0);
        eval_expsum3_jet(A1, em, eiv, r, hr_c, sA1);
        eval_expsum3_jet(A2, em, eiv, r, hr_c, sA2);
        eval_expsum3_jet(B0, em, eiv, r, hr_c, sB0);
        eval_expsum3_jet(B1, em, eiv, r, hr_c, sB1);
        eval_expsum3_jet(C0, em, eiv, r, hr_c, sC0);
        eval_expsum3_jet(C1, em, eiv, r, hr_c, sC1);
        Jet3 SA[3], SB[3], SC[3], U[3];
        for (int p = 0; p < 3; ++p) {
            SA[p] = sA0[p] + zeta * (sA1[p] + zeta * sA2[p]);
            SB[p] = sB0[p] + zeta * sB1[p];
            SC[p] = sC0[p] + zeta * sC1[p];
            U[p] = SA[p] + u * (SB[p] + u * SC[p]);
        }
        Jet3 Up0 = SB[0] + u * SC[0] * 2.0;
        Jet3 Up1 = SB[1] + u * SC[1] * 2.0;
        Jet3 ucs = w * U[0];
        Jet3 lcs = w * (c3 * U[1] - c1 * U[2] + (q_eff + 0.125) * U[0])
                 + (wp * U[1] + w * Up1) * sr
                 - (wpp * U[0] + wp * Up0 * 2.0 + w * SC[0] * 2.0) * 0.5;
        u_out = u_tot + ef_r * (up + ucs);
        L_out = L_tot + ef_r * (lp + lcs);
    }

    SolResult run(int pt_idx, int seg_idx, double r_cut, std::uint64_t max_boxes) const {
        SolResult res;
        res.tight_near = TightBox{pt_idx, seg_idx, is_v, 0, 0, 0, 0, 0, 0, 0, 1e300};
        res.tight_far  = TightBox{pt_idx, seg_idx, is_v, 1, 0, 0, 0, 0, 0, 0, 1e300};
        if (!iv::is_valid(kk_sin) || kk_sin.lo <= 0.0 || !iv::is_valid(inv_lH)) {
            res.msg = "invalid kernel constants"; return res;
        }
        if (!check_bc(res.n_bc, res.msg)) return res;

        // Exact lower bound on r_cut^2 (used only to skip far boxes strictly inside near region).
        double r_cut2_dn = iv::mul_dn(r_cut, r_cut);
        double r_cut2_q = iv::mul_dn(r_cut2_dn, 0.25);

        auto push_split = [&](std::vector<Box>& st, const Box& bx, int axis,
                              double m0, double m1, double m2) -> bool {
            if (bx.depth >= MAX_DEPTH) return false;
            int nd = bx.depth + 1;
            if (axis == 0 && m0 > bx.a0 && m0 < bx.b0) {
                st.push_back({bx.a0, m0, bx.a1, bx.b1, bx.a2, bx.b2, nd});
                st.push_back({m0, bx.b0, bx.a1, bx.b1, bx.a2, bx.b2, nd});
                return true;
            }
            if (axis == 1 && m1 > bx.a1 && m1 < bx.b1) {
                st.push_back({bx.a0, bx.b0, bx.a1, m1, bx.a2, bx.b2, nd});
                st.push_back({bx.a0, bx.b0, m1, bx.b1, bx.a2, bx.b2, nd});
                return true;
            }
            if (m2 > bx.a2 && m2 < bx.b2) {
                st.push_back({bx.a0, bx.b0, bx.a1, bx.b1, bx.a2, m2, nd});
                st.push_back({bx.a0, bx.b0, bx.a1, bx.b1, m2, bx.b2, nd});
                return true;
            }
            // Fallback to any splittable axis.
            if (m0 > bx.a0 && m0 < bx.b0) {
                st.push_back({bx.a0, m0, bx.a1, bx.b1, bx.a2, bx.b2, nd});
                st.push_back({m0, bx.b0, bx.a1, bx.b1, bx.a2, bx.b2, nd});
                return true;
            }
            if (m1 > bx.a1 && m1 < bx.b1) {
                st.push_back({bx.a0, bx.b0, bx.a1, m1, bx.a2, bx.b2, nd});
                st.push_back({bx.a0, bx.b0, m1, bx.b1, bx.a2, bx.b2, nd});
                return true;
            }
            return false;
        };

        auto fmt_box = [](const char* tag, const Box& bx) {
            char buf[256];
            std::snprintf(buf, sizeof(buf), "%s d=%d [%.6g,%.6g]x[%.6g,%.6g]x[%.6g,%.6g]",
                          tag, bx.depth, bx.a0, bx.b0, bx.a1, bx.b1, bx.a2, bx.b2);
            return std::string(buf);
        };

        // 1) Near-pole region: (r, xi, z0) in [0, r_cut] x [-1, 1] x [za, zb] (covers 0 < r <= r_cut).
        std::vector<Box> st;
        st.reserve(256);
        // Split xi at 0 initially so u = 2 asinh(r xi / 2) has fixed sign on every near box!
        st.push_back({0.0, r_cut, -1.0, 0.0, za_d, zb_d, 1});
        st.push_back({0.0, r_cut, 0.0, 1.0, za_d, zb_d, 1});
        while (!st.empty()) {
            Box bx = st.back(); st.pop_back();
            ++res.n_near;
            if (bx.depth > res.max_depth_used) res.max_depth_used = bx.depth;
            if (res.n_near > max_boxes) { res.msg = fmt_box("near max_boxes", bx); return res; }

            Iv r_iv = iv::make(bx.a0, bx.b0);
            Iv x_iv = iv::make(bx.a1, bx.b1);
            Iv z0_iv = iv::make(bx.a2, bx.b2);
            Iv s_iv = r_iv * x_iv * 0.5;
            Iv u_iv = iv::iv_asinh_small(s_iv) * 2.0;
            Iv zr = z0_iv + u_iv;
            if (!iv::is_valid(zr)) { res.msg = fmt_box("near invalid zr", bx); return res; }
            if (zr.hi <= 0.0 || zr.lo >= 2.0) continue;  // disjoint from z in (0, 2)

            Iv zc = iv::intersect(zr, Iv{0.0, 2.0});
            Iv xi2 = iv::intersect(iv::sqr(x_iv), Iv{0.0, 1.0});
            Iv omc = iv::intersect(iv::sqr(r_iv) * (iv::pt(1.0) - xi2) * 0.5, Iv{0.0, 2.0});
            Iv c_iv = iv::intersect(iv::pt(1.0) - omc, Iv{-1.0, 1.0});
            int u_sign = (bx.a1 >= 0.0) ? 1 : ((bx.b1 <= 0.0) ? -1 : 0);
            KSpec ks;
            if (!build_kspec(zr, zc, c_iv, z0_iv, iv::iv_abs(u_iv), omc, u_sign, ks)) {
                res.msg = fmt_box("near invalid K", bx); return res;
            }
            double rm, hr, xm, hx, zm, hz;
            if (!iv::mid_rad(bx.a0, bx.b0, rm, hr) ||
                !iv::mid_rad(bx.a1, bx.b1, xm, hx) ||
                !iv::mid_rad(bx.a2, bx.b2, zm, hz)) {
                res.msg = fmt_box("near mid_rad", bx); return res;
            }
            Iv um, Pm, Lrm, rLm;
            eval_near_pt(iv::pt(rm), iv::pt(xm), iv::pt(zm), ks, um, Pm, Lrm, rLm);
            int axis = 0;
            if (iv::strictly_pos(um) && iv::strictly_pos(rLm)) {
                Jet3 uj, Pj, Lrj, rLj;
                eval_near_jet(Jet3{r_iv, iv::pt(1.0), iv::pt(0.0), iv::pt(0.0)},
                              Jet3{x_iv, iv::pt(0.0), iv::pt(1.0), iv::pt(0.0)},
                              Jet3{z0_iv, iv::pt(0.0), iv::pt(0.0), iv::pt(1.0)},
                              ks, uj, Pj, Lrj, rLj);
                double wu0, wu1, wu2, wr0, wr1, wr2;
                Iv u_enc = iv::mvt_enclose(um, uj, hr, hx, hz, wu0, wu1, wu2);
                Iv rL_enc = iv::mvt_enclose(rLm, rLj, hr, hx, hz, wr0, wr1, wr2);
                if (iv::strictly_pos(u_enc)) {
                    bool pass = false;
                    double sl_val = 0.0;
                    if (iv::strictly_pos(rL_enc)) {
                        pass = true;
                        sl_val = iv::div_dn(rL_enc.lo, iv::mul_up(bx.b0, u_enc.hi));
                    } else if (iv::is_valid(rLj) &&
                               (rLj.d0.lo >= 0.0 || rLj.d0.hi <= 0.0 ||
                                rLj.d1.lo >= 0.0 || rLj.d1.hi <= 0.0 ||
                                rLj.d2.lo >= 0.0 || rLj.d2.hi <= 0.0)) {
                        // Monotone-face MVT: f(x) - f(x*) = sum_i d_i f(xi) (x_i - x*_i).
                        // Choosing x*_i = a_i if d_i >= 0, b_i if d_i <= 0, else m_i makes
                        // every monotone-axis term >= 0!
                        double rs = (rLj.d0.lo >= 0.0) ? bx.a0 : (rLj.d0.hi <= 0.0 ? bx.b0 : rm);
                        double xs = (rLj.d1.lo >= 0.0) ? bx.a1 : (rLj.d1.hi <= 0.0 ? bx.b1 : xm);
                        double zs = (rLj.d2.lo >= 0.0) ? bx.a2 : (rLj.d2.hi <= 0.0 ? bx.b2 : zm);
                        double rem = 0.0;
                        if (rLj.d0.lo < 0.0 && rLj.d0.hi > 0.0) rem = iv::add_up(rem, wr0);
                        if (rLj.d1.lo < 0.0 && rLj.d1.hi > 0.0) rem = iv::add_up(rem, wr1);
                        if (rLj.d2.lo < 0.0 && rLj.d2.hi > 0.0) rem = iv::add_up(rem, wr2);
                        Iv us, Ps, Lrs, rLs;
                        eval_near_pt(iv::pt(rs), iv::pt(xs), iv::pt(zs), ks, us, Ps, Lrs, rLs);
                        double lb = iv::is_valid(rLs) ? iv::sub_dn(rLs.lo, rem) : iv::qnan();
                        if (iv::is_fin(lb) && lb > 0.0) {
                            pass = true;
                            sl_val = iv::div_dn(lb, iv::mul_up(bx.b0, u_enc.hi));
                        }
                    }
                    if (!pass) {
                        double wp0, wp1, wp2, wl0, wl1, wl2;
                        Iv P_enc = iv::mvt_enclose(Pm, Pj, hr, hx, hz, wp0, wp1, wp2);
                        Iv Lr_enc = iv::mvt_enclose(Lrm, Lrj, hr, hx, hz, wl0, wl1, wl2);
                        Iv tc2 = iv::intersect(iv::sqr(zc - 1.0), Iv{0.0, 1.0});
                        Iv w_zc = iv::sqr(iv::pt(1.0) - iv::sqr(tc2));
                        if (iv::nonneg(P_enc) && iv::is_valid(Lr_enc) && iv::is_valid(w_zc) && bx.b0 > 0.0) {
                            // For all r in (0, rb], w(z) >= w_zc.lo >= 0 and P >= P_enc.lo >= 0.
                            double term = iv::div_dn(iv::mul_dn(w_zc.lo, P_enc.lo), bx.b0);
                            double lb = iv::add_dn(term, Lr_enc.lo);
                            if (iv::is_fin(lb) && lb > 0.0) {
                                pass = true;
                                sl_val = iv::div_dn(lb, u_enc.hi);
                            }
                        } else if (iv::is_valid(P_enc) && P_enc.lo < 0.0 && bx.a0 > 0.0 &&
                                   iv::is_valid(Lr_enc) && iv::is_valid(w_zc)) {
                            // P_enc.lo < 0, 0 <= w(z) <= w_zc.hi, r >= ra > 0 => w*P/r >= w_hi*P_lo/ra.
                            double term = iv::div_dn(iv::mul_dn(w_zc.hi, P_enc.lo), bx.a0);
                            double lb = iv::add_dn(term, Lr_enc.lo);
                            if (iv::is_fin(lb) && lb > 0.0) {
                                pass = true;
                                sl_val = iv::div_dn(lb, u_enc.hi);
                            }
                        }
                        // Near z=0/2 where w is tiny, guide split by L_rest if P >= 0.
                        if (!pass && iv::nonneg(P_enc) && iv::is_fin(wl0)) {
                            wr0 = wl0; wr1 = wl1; wr2 = wl2;
                        }
                    }
                    if (pass) {
                        if (u_enc.lo < res.min_u_lo) res.min_u_lo = u_enc.lo;
                        if (sl_val < res.min_near_rel) {
                            res.min_near_rel = sl_val;
                            res.tight_near = TightBox{pt_idx, seg_idx, is_v, 0,
                                                      bx.a0, bx.b0, bx.a1, bx.b1, bx.a2, bx.b2, sl_val};
                        }
                        continue;
                    }
                    if (iv::is_fin(wr0) && iv::is_fin(wr1) && iv::is_fin(wr2)) {
                        axis = (wr0 >= wr1 && wr0 >= wr2) ? 0 : (wr1 >= wr2 ? 1 : 2);
                    } else {
                        axis = (hr >= hx && hr >= hz) ? 0 : (hx >= hz ? 1 : 2);
                    }
                } else {
                    if (iv::is_fin(wu0) && iv::is_fin(wu1) && iv::is_fin(wu2)) {
                        axis = (wu0 >= wu1 && wu0 >= wu2) ? 0 : (wu1 >= wu2 ? 1 : 2);
                    } else {
                        axis = (hr >= hx && hr >= hz) ? 0 : (hx >= hz ? 1 : 2);
                    }
                }
            } else {
                double s0 = hr * 4.0, s1 = hx * (0.5 + 2.0 * bx.b0), s2 = hz * 2.0;
                axis = (s0 >= s1 && s0 >= s2) ? 0 : (s1 >= s2 ? 1 : 2);
            }
            if (!push_split(st, bx, axis, rm, xm, zm)) {
                res.msg = fmt_box("near max_depth", bx); return res;
            }
        }

        // 2) Far region: (z, c, z0) in [0, 2] x [-1, 1] x [za, zb], skipping r1^2 <= r_cut^2.
        st.push_back({0.0, 2.0, -1.0, 1.0, za_d, zb_d, 0});
        while (!st.empty()) {
            Box bx = st.back(); st.pop_back();
            ++res.n_far;
            if (bx.depth > res.max_depth_used) res.max_depth_used = bx.depth;
            if (res.n_near + res.n_far > max_boxes) {
                res.msg = fmt_box("far max_boxes", bx); return res;
            }
            Iv z_iv = iv::make(bx.a0, bx.b0);
            Iv c_iv = iv::make(bx.a1, bx.b1);
            Iv z0_iv = iv::make(bx.a2, bx.b2);
            Iv u_iv = z_iv - z0_iv;
            Iv omc = iv::intersect(iv::pt(1.0) - c_iv, Iv{0.0, 2.0});
            Iv r2_iv = iv::sqr(iv::iv_sinh(u_iv * 0.5)) * 4.0 + omc * 2.0;
            if (!iv::is_valid(r2_iv)) { res.msg = fmt_box("far invalid r2", bx); return res; }
            if (r2_iv.hi <= r_cut2_dn) continue;  // entirely inside near-pole region

            double zm, hz, cm, hc, z0m_, hz0;
            if (!iv::mid_rad(bx.a0, bx.b0, zm, hz) ||
                !iv::mid_rad(bx.a1, bx.b1, cm, hc) ||
                !iv::mid_rad(bx.a2, bx.b2, z0m_, hz0)) {
                res.msg = fmt_box("far mid_rad", bx); return res;
            }
            int axis = 0;
            if (r2_iv.lo > r_cut2_q) {
                int u_sign = (bx.a0 >= bx.b2) ? 1 : ((bx.b0 <= bx.a2) ? -1 : 0);
                KSpec ks;
                if (!build_kspec(z_iv, z_iv, c_iv, z0_iv, iv::iv_abs(u_iv), omc, u_sign, ks)) {
                    res.msg = fmt_box("far invalid K", bx); return res;
                }
                // Divide by env(z) where F dominates, and by ef(z0) on the tail side where Plummer dominates.
                bool div_env = is_v ? (zm >= z0m_) : (zm <= z0m_);
                Iv um, Lm;
                eval_far_pt(iv::pt(zm), iv::pt(cm), iv::pt(z0m_), ks, div_env, um, Lm);
                if (iv::strictly_pos(um) && iv::strictly_pos(Lm)) {
                    Jet3 uj, Lj;
                    eval_far_jet(Jet3{z_iv, iv::pt(1.0), iv::pt(0.0), iv::pt(0.0)},
                                 Jet3{c_iv, iv::pt(0.0), iv::pt(1.0), iv::pt(0.0)},
                                 Jet3{z0_iv, iv::pt(0.0), iv::pt(0.0), iv::pt(1.0)},
                                 ks, div_env, uj, Lj);
                    double wu0, wu1, wu2, wl0, wl1, wl2;
                    Iv u_enc = iv::mvt_enclose(um, uj, hz, hc, hz0, wu0, wu1, wu2);
                    Iv L_enc = iv::mvt_enclose(Lm, Lj, hz, hc, hz0, wl0, wl1, wl2);
                    double L_lb = iv::is_valid(L_enc) ? L_enc.lo : iv::qnan();
                    if (iv::strictly_pos(u_enc) && !(L_lb > 0.0) && iv::is_valid(Lj) &&
                        (Lj.d0.lo >= 0.0 || Lj.d0.hi <= 0.0 ||
                         Lj.d1.lo >= 0.0 || Lj.d1.hi <= 0.0 ||
                         Lj.d2.lo >= 0.0 || Lj.d2.hi <= 0.0)) {
                        double zs = (Lj.d0.lo >= 0.0) ? bx.a0 : (Lj.d0.hi <= 0.0 ? bx.b0 : zm);
                        double cs = (Lj.d1.lo >= 0.0) ? bx.a1 : (Lj.d1.hi <= 0.0 ? bx.b1 : cm);
                        double z0s = (Lj.d2.lo >= 0.0) ? bx.a2 : (Lj.d2.hi <= 0.0 ? bx.b2 : z0m_);
                        double rem = 0.0;
                        if (Lj.d0.lo < 0.0 && Lj.d0.hi > 0.0) rem = iv::add_up(rem, wl0);
                        if (Lj.d1.lo < 0.0 && Lj.d1.hi > 0.0) rem = iv::add_up(rem, wl1);
                        if (Lj.d2.lo < 0.0 && Lj.d2.hi > 0.0) rem = iv::add_up(rem, wl2);
                        Iv us, Ls;
                        eval_far_pt(iv::pt(zs), iv::pt(cs), iv::pt(z0s), ks, div_env, us, Ls);
                        if (iv::is_valid(Ls)) L_lb = iv::sub_dn(Ls.lo, rem);
                    }
                    if (iv::strictly_pos(u_enc) && iv::is_fin(L_lb) && L_lb > 0.0) {
                        double sl_val = iv::div_dn(L_lb, u_enc.hi);
                        if (u_enc.lo < res.min_u_lo) res.min_u_lo = u_enc.lo;
                        if (sl_val < res.min_far_rel) {
                            res.min_far_rel = sl_val;
                            res.tight_far = TightBox{pt_idx, seg_idx, is_v, 1,
                                                     bx.a0, bx.b0, bx.a1, bx.b1, bx.a2, bx.b2, sl_val};
                        }
                        continue;
                    }
                    double w0 = iv::strictly_pos(u_enc) ? wl0 : wu0;
                    double w1 = iv::strictly_pos(u_enc) ? wl1 : wu1;
                    double w2 = iv::strictly_pos(u_enc) ? wl2 : wu2;
                    if (iv::is_fin(w0) && iv::is_fin(w1) && iv::is_fin(w2)) {
                        axis = (w0 >= w1 && w0 >= w2) ? 0 : (w1 >= w2 ? 1 : 2);
                    } else {
                        axis = (hz >= hc && hz >= hz0) ? 0 : (hc >= hz0 ? 1 : 2);
                    }
                } else {
                    double s0 = hz * 2.0, s1 = hc, s2 = hz0 * 2.0;
                    axis = (s0 >= s1 && s0 >= s2) ? 0 : (s1 >= s2 ? 1 : 2);
                }
            } else {
                axis = (hz >= hc && hz >= hz0) ? 0 : (hc >= hz0 ? 1 : 2);
            }
            if (!push_split(st, bx, axis, zm, cm, z0m_)) {
                res.msg = fmt_box("far max_depth", bx); return res;
            }
        }
        if (!(res.min_near_rel < 1e299 && res.min_far_rel < 1e299)) {
            res.msg = "empty accepted leaf set";
            return res;
        }
        res.ok = true;
        return res;
    }
};

bool run_self_test() {
    if (!iv::set_round_up_and_check()) return false;
    // Emit hex-float enclosures of elementary functions for external arb audit.
    const double xs_exp[] = {-800.0, -700.0, -50.0, -0.5, -1e-12, 0.0, 1e-12, 0.5, 1.0, 20.0, 700.0};
    for (double x : xs_exp) {
        Iv e = iv::exp_scalar(x);
        if (!iv::is_valid(e)) return false;
        std::printf("SELFTEST exp %a %a %a\n", x, e.lo, e.hi);
    }
    if (iv::is_valid(iv::exp_scalar(701.0))) return false;
    const double xs_sh[] = {-10.0, -0.5, -1e-10, 0.0, 1e-10, 0.5, 10.0};
    for (double x : xs_sh) {
        Iv s = iv::sinh_scalar(x);
        Iv c = iv::iv_cosh(iv::pt(x));
        if (!iv::is_valid(s) || !iv::is_valid(c)) return false;
        std::printf("SELFTEST sinh %a %a %a\n", x, s.lo, s.hi);
        std::printf("SELFTEST cosh %a %a %a\n", x, c.lo, c.hi);
    }
    const double xs_as[] = {-0.75, -0.5, -0.1, -1e-12, 0.0, 1e-12, 0.1, 0.5, 0.75};
    for (double x : xs_as) {
        Iv a = iv::asinh_scalar_small(x);
        if (!iv::is_valid(a)) return false;
        std::printf("SELFTEST asinh %a %a %a\n", x, a.lo, a.hi);
    }
    const double xs_tr[] = {0.0, 1e-10, 0.25, 0.7745966692414834, 1.0};
    for (double x : xs_tr) {
        Iv co = iv::cos_scalar_unit(x);
        Iv si = iv::sin_scalar_unit(x);
        if (!iv::is_valid(co) || !iv::is_valid(si)) return false;
        std::printf("SELFTEST cos %a %a %a\n", x, co.lo, co.hi);
        std::printf("SELFTEST sin %a %a %a\n", x, si.lo, si.hi);
    }
    // NaN propagation checks.
    Iv bad = iv::nan_iv(), ok = iv::make(1.0, 2.0);
    if (iv::is_valid(iv::hull(bad, ok)) || iv::is_valid(iv::hull(ok, bad))) return false;
    if (iv::is_valid(iv::intersect(bad, ok)) || iv::is_valid(iv::intersect(ok, bad))) return false;
    if (iv::is_valid(bad + ok) || iv::is_valid(bad * ok) || iv::is_valid(ok / iv::make(-1.0, 1.0))) return false;
    if (iv::strictly_pos(bad) || iv::nonneg(bad)) return false;
    std::printf("SELFTEST OK\n");
    return true;
}

}  // namespace

int main(int argc, char** argv) {
    if (!iv::set_round_up_and_check()) {
        std::fprintf(stderr, "ERROR: FE_UPWARD rounding check failed\n");
        std::printf("PDE_NOT_VERIFIED\n");
        return 1;
    }
    std::string cert_path, rtab_path, dump_tight;
    int n_threads = 1;
    std::uint64_t max_boxes = 50000000ULL;
    std::int64_t rc_num = 1, rc_den = 2;
    bool self_test = false;
    bool verbose = false;
    bool keep_going = false;

    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        if (a == "--self-test") { self_test = true; }
        else if (a == "--verbose") { verbose = true; }
        else if (a == "--keep-going") { keep_going = true; }
        else if (a == "--threads" && i + 1 < argc) {
            std::int64_t v;
            if (!parse_strict_i64(argv[++i], v) || v < 1 || v > 16) {
                std::fprintf(stderr, "ERROR: invalid --threads\n");
                std::printf("PDE_NOT_VERIFIED\n"); return 1;
            }
            n_threads = static_cast<int>(v);
        } else if (a == "--max-boxes" && i + 1 < argc) {
            std::int64_t v;
            if (!parse_strict_i64(argv[++i], v) || v < 1) {
                std::fprintf(stderr, "ERROR: invalid --max-boxes\n");
                std::printf("PDE_NOT_VERIFIED\n"); return 1;
            }
            max_boxes = static_cast<std::uint64_t>(v);
        } else if (a == "--r-cut-num" && i + 1 < argc) {
            if (!parse_strict_i64(argv[++i], rc_num)) { std::printf("PDE_NOT_VERIFIED\n"); return 1; }
        } else if (a == "--r-cut-den" && i + 1 < argc) {
            if (!parse_strict_i64(argv[++i], rc_den)) { std::printf("PDE_NOT_VERIFIED\n"); return 1; }
        } else if (a == "--rtab" && i + 1 < argc) {
            rtab_path = argv[++i];
        } else if (a == "--dump-tight" && i + 1 < argc) {
            dump_tight = argv[++i];
        } else if (!a.empty() && a[0] != '-' && cert_path.empty()) {
            cert_path = a;
        } else {
            std::fprintf(stderr, "ERROR: unknown argument '%s'\n", a.c_str());
            std::printf("PDE_NOT_VERIFIED\n"); return 1;
        }
    }
    if (self_test) {
        return run_self_test() ? 0 : 1;
    }
    if (cert_path.empty()) {
        std::fprintf(stderr, "ERROR: missing certificate path\n");
        std::printf("PDE_NOT_VERIFIED\n"); return 1;
    }
    // Require exact dyadic r_cut in (0, 1] so |s| = r|xi|/2 <= 0.5.
    if (rc_num <= 0 || !is_pow2(rc_den) || rc_den > 64 || rc_num > rc_den) {
        std::fprintf(stderr, "ERROR: r_cut must be dyadic in (0, 1] with denom <= 64\n");
        std::printf("PDE_NOT_VERIFIED\n"); return 1;
    }
    double r_cut = static_cast<double>(rc_num) / static_cast<double>(rc_den);  // exact!

    Cert cert;
    std::string err;
    if (!read_cert(cert_path, cert, err)) {
        std::fprintf(stderr, "ERROR: parse failed: %s\n", err.c_str());
        std::printf("PDE_NOT_VERIFIED\n"); return 1;
    }

    if (rtab_path.empty()) {
        std::fprintf(stderr, "ERROR: missing required --rtab path\n");
        std::printf("PDE_NOT_VERIFIED\n"); return 1;
    }
    RTable rtab;
    if (!rtab.load_dyadic(rtab_path, cert.lamG, err)) {
        std::fprintf(stderr, "ERROR: RTable load failed: %s\n", err.c_str());
        std::printf("PDE_NOT_VERIFIED\n"); return 1;
    }

    struct Task { int pi, si; bool is_v; };
    std::vector<Task> tasks;
    for (int pi = 0; pi < static_cast<int>(cert.pts.size()); ++pi) {
        for (int si = 0; si < static_cast<int>(cert.pts[pi].sols_v.size()); ++si) {
            tasks.push_back({pi, si, true});
            tasks.push_back({pi, si, false});
        }
    }
    std::vector<SolResult> results(tasks.size());
    std::atomic<std::size_t> next_idx{0};
    std::atomic<bool> any_fail{false};

    auto worker = [&]() {
        if (!iv::set_round_up_and_check()) {
            any_fail.store(true);
            return;
        }
        while (true) {
            if (!keep_going && any_fail.load(std::memory_order_relaxed)) return;
            std::size_t idx = next_idx.fetch_add(1, std::memory_order_relaxed);
            if (idx >= tasks.size()) return;
            const Task& tk = tasks[idx];
            const ABPoint& pt = cert.pts[tk.pi];
            const SuperSol& sol = tk.is_v ? pt.sols_v[tk.si] : pt.sols_w[tk.si];
            Verifier vf(rtab, pt.alpha, pt.beta, cert.lamG, sol);
            results[idx] = vf.run(tk.pi, tk.si, r_cut, max_boxes);
            if (verbose) {
                const auto& rr = results[idx];
                std::fprintf(stderr, "  [sol %zu/%zu] pt=%d seg=%d %c ok=%d bc=%llu near=%llu far=%llu d=%d %s\n",
                             idx + 1, tasks.size(), tk.pi, tk.si, tk.is_v ? 'v' : 'w',
                             rr.ok ? 1 : 0, (unsigned long long)rr.n_bc,
                             (unsigned long long)rr.n_near, (unsigned long long)rr.n_far,
                             rr.max_depth_used, rr.msg.c_str());
                std::fflush(stderr);
            }
            if (std::fegetround() != FE_UPWARD) {
                results[idx].ok = false;
                results[idx].msg = "rounding mode drifted from FE_UPWARD";
            }
            if (!results[idx].ok) any_fail.store(true);
        }
    };

    if (n_threads == 1) {
        worker();
    } else {
        std::vector<std::thread> ths;
        for (int t = 0; t < n_threads; ++t) ths.emplace_back(worker);
        for (auto& th : ths) th.join();
    }

    std::uint64_t tot_near = 0, tot_far = 0, tot_bc = 0;
    int max_d = 0;
    double g_min_u = 1e300, g_min_near = 1e300, g_min_far = 1e300;
    bool all_ok = !any_fail.load();
    for (std::size_t i = 0; i < tasks.size(); ++i) {
        const auto& tk = tasks[i];
        const auto& r = results[i];
        if (!r.ok) {
            all_ok = false;
            if (!r.msg.empty()) {
                std::printf("FAIL pt=%d seg=%d %c: %s\n",
                            tk.pi, tk.si, tk.is_v ? 'v' : 'w', r.msg.c_str());
            }
        } else {
            tot_near += r.n_near; tot_far += r.n_far; tot_bc += r.n_bc;
            if (r.max_depth_used > max_d) max_d = r.max_depth_used;
            if (r.min_u_lo < g_min_u) g_min_u = r.min_u_lo;
            if (r.min_near_rel < g_min_near) g_min_near = r.min_near_rel;
            if (r.min_far_rel < g_min_far) g_min_far = r.min_far_rel;
        }
    }
    if (!all_ok) {
        std::printf("PDE_NOT_VERIFIED\n");
        return 1;
    }
    // %a is exact in every rounding mode; switch to FE_TONEAREST strictly after
    // all interval checks have succeeded, solely for human-readable %e/%f output.
    std::fesetround(FE_TONEAREST);
    std::printf("RTAB %dx%d Lcut=%d gmax=%.12f (%a)\n", R_ND, R_NC, rtab.lcut, rtab.gmax, rtab.gmax);
    for (int pi = 0; pi < static_cast<int>(cert.pts.size()); ++pi) {
        std::uint64_t pn = 0, pf = 0, pb = 0;
        int pd = 0;
        double pmn = 1e300, pmf = 1e300, pmu = 1e300;
        for (std::size_t i = 0; i < tasks.size(); ++i) {
            if (tasks[i].pi != pi) continue;
            const auto& r = results[i];
            pn += r.n_near; pf += r.n_far; pb += r.n_bc;
            pd = std::max(pd, r.max_depth_used);
            pmn = std::min(pmn, r.min_near_rel);
            pmf = std::min(pmf, r.min_far_rel);
            pmu = std::min(pmu, r.min_u_lo);
        }
        const auto& pt = cert.pts[pi];
        std::printf("POINT %d alpha=%lld/%lld beta=%lld/%lld nseg=%zu bc=%llu near=%llu far=%llu max_depth=%d min_u=%.6e min_near_rel=%.6e min_far_rel=%.6e\n",
                    pi, (long long)pt.alpha.p, (long long)pt.alpha.q,
                    (long long)pt.beta.p, (long long)pt.beta.q,
                    pt.sols_v.size(), (unsigned long long)pb,
                    (unsigned long long)pn, (unsigned long long)pf,
                    pd, pmu, pmn, pmf);
    }
    std::printf("TOTAL nsol=%zu bc=%llu near=%llu far=%llu boxes=%llu max_depth=%d min_u=%.6e min_near_rel=%.6e min_far_rel=%.6e\n",
                tasks.size(), (unsigned long long)tot_bc,
                (unsigned long long)tot_near, (unsigned long long)tot_far,
                (unsigned long long)(tot_near + tot_far),
                max_d, g_min_u, g_min_near, g_min_far);
    if (!dump_tight.empty()) {
        std::FILE* fp = std::fopen(dump_tight.c_str(), "wb");
        if (!fp) { std::printf("PDE_NOT_VERIFIED\n"); return 1; }
        for (const auto& r : results) {
            for (const TightBox* tb : {&r.tight_near, &r.tight_far}) {
                std::fprintf(fp, "%d %d %c %d %a %a %a %a %a %a %a\n",
                             tb->pt_idx, tb->seg_idx, tb->is_v ? 'v' : 'w', tb->region,
                             tb->a0, tb->b0, tb->a1, tb->b1, tb->a2, tb->b2, tb->slack);
            }
        }
        std::fclose(fp);
    }
    std::printf("PDE_VERIFIED\n");
    return 0;
}
