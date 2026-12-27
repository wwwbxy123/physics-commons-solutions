// Certified FE_UPWARD 3x3 sub-path box PSD verifier for the 2D Hubbard Mott gap.
// Compile (multi-TU, linked with untrusted hint_fast.o and exact-int gram_i64.o):
//   g++ -O2 -std=c++17 -fno-lto -Wall -Wextra -Werror -frounding-math -ffp-contract=off
//       -mno-fma -mfpmath=sse -msse2 -fno-tree-vectorize -c verify_box.cpp -o verify_box.o
//   g++ -fno-lto verify_box.o hint_fast.o gram_i64.o -o verify_box
//
// Hygiene:
//   - Zero <cmath>, zero <cassert>, zero strtod/atof, zero non-dyadic FP literals.
//   - Zero FP operations in main(); iv::init_upward() called before out-of-line worker.
//   - Never switches away from FE_UPWARD; all outputs are exact 16-hex IEEE-754 bit patterns.
//   - Reads strictly canonical int53 integers from stdin; writes zero files.

#include "iv.hpp"
#include "schur_cert.hpp"

#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <new>
#include <vector>

namespace {

using iv::Iv;

constexpr int RR[9] = {0,0,0, 1,1,1, 2,2,2};
constexpr int CC[9] = {0,1,2, 0,1,2, 0,1,2};
constexpr int DR[4] = {1,-1,0,0};
constexpr int DC[4] = {0,0,1,-1};
constexpr int EA[12] = {0,0,1,1,2,3,3,4,4,5,6,7};
constexpr int EB[12] = {1,3,2,4,5,4,6,5,7,8,7,8};
constexpr int NONE = 127;
constexpr int KA = 36, KB = 26, KD = 24;
constexpr int64_t MAX_I53 = (int64_t(1) << 53) - 1;

inline int iabs(int x) noexcept { return x < 0 ? -x : x; }
inline int imin(int a, int b) noexcept { return a < b ? a : b; }
inline int imax(int a, int b) noexcept { return a > b ? a : b; }
inline int imin3(int a, int b, int c) noexcept { return imin(a, imin(b, c)); }
inline int imax3(int a, int b, int c) noexcept { return imax(a, imax(b, c)); }
inline int imin4(int a, int b, int c, int d) noexcept { return imin(imin(a, b), imin(c, d)); }
inline int imax4(int a, int b, int c, int d) noexcept { return imax(imax(a, b), imax(c, d)); }
inline int popcnt(int x) noexcept { return __builtin_popcount(static_cast<unsigned>(x)); }
inline bool inC(int r, int c) noexcept { return r >= 0 && r <= 2 && c >= 0 && c <= 2; }
inline bool spans_3x3(int mask) noexcept {
    return (mask & 0x007) && (mask & 0x1c0) && (mask & 0x049) && (mask & 0x124);
}
inline int d1(int r1, int c1, int r2, int c2) noexcept { return iabs(r1 - r2) + iabs(c1 - c2); }
inline int m33_box(int r0, int r1, int c0, int c1) noexcept {
    int dr = r1 - r0, dc = c1 - c0;
    return (dr < 3 && dc < 3) ? (3 - dr) * (3 - dc) : 0;
}
inline bool is_20(int r1, int c1, int r2, int c2) noexcept {
    int dr = iabs(r1 - r2), dc = iabs(c1 - c2);
    return (dr == 2 && dc == 0) || (dr == 0 && dc == 2);
}
inline bool is_11(int r1, int c1, int r2, int c2) noexcept {
    return iabs(r1 - r2) == 1 && iabs(c1 - c2) == 1;
}
inline int in_key(int dr, int dc) noexcept {
    int mx = imax(dr, dc), mn = imin(dr, dc);
    if (mx == 1 && mn == 0) return 0;
    if (mx == 1 && mn == 1) return 1;
    if (mx == 2 && mn == 0) return 2;
    if (mx == 2 && mn == 1) return 3;
    return 4;
}
inline int clamp2(int v) noexcept { return v > 2 ? 2 : (v < -2 ? -2 : v); }

// merge_c7 = true: |y - u|_inf >= 4 (y != star) always maps to 8 (or 9, tied via eta[8]==eta[9], eta[14]==eta[53]).
inline int lend_cls(int ur, int uc, int yr, int yc) noexcept {
    if (yr == NONE) return (yc == 0) ? 10 : 8;
    int dr = iabs(yr - ur), dc = iabs(yc - uc);
    int mx = imax(dr, dc), mn = imin(dr, dc);
    if (mx <= 1 && mn == 0) return -1;
    if (mx == 1 && mn == 1) return 3;
    if (mx == 2 && mn == 0) return 0;
    if (mx == 2 && mn == 1) return 1;
    if (mx == 2 && mn == 2) return 2;
    if (mx == 3 && mn == 0) return 4;
    if (mx == 3 && mn == 1) return 5;
    if (mx == 3) return 6;
    return 8;
}

inline uint64_t dbl_bits(double x) noexcept {
    uint64_t u;
    std::memcpy(&u, &x, 8);
    return u;
}

// Exact 2^{-shift} for 0 <= shift <= 200 (zero FP arithmetic, normal binary64).
inline double pow2_neg(int shift) noexcept {
    uint64_t u = static_cast<uint64_t>(1023 - shift) << 52;
    double d;
    std::memcpy(&d, &u, 8);
    return d;
}

// Strict canonical token reader for stdin (no leading zeros except "0", no "+").
bool read_tok(char* buf, size_t cap) {
    int ch;
    do {
        ch = std::getchar();
        if (ch == EOF) return false;
    } while (ch == ' ' || ch == '\n' || ch == '\t' || ch == '\r');
    size_t n = 0;
    while (ch != EOF && ch != ' ' && ch != '\n' && ch != '\t' && ch != '\r') {
        if (n + 1 >= cap) return false;
        buf[n++] = static_cast<char>(ch);
        ch = std::getchar();
    }
    buf[n] = '\0';
    return n > 0;
}

bool parse_i53(const char* s, int64_t& out) {
    if (!s || s[0] == '\0') return false;
    bool neg = false;
    size_t i = 0;
    if (s[0] == '-') { neg = true; i = 1; if (s[1] == '\0' || s[1] == '0') return false; }
    if (s[i] == '0' && s[i + 1] != '\0') return false;
    int64_t acc = 0;
    for (; s[i] != '\0'; ++i) {
        if (s[i] < '0' || s[i] > '9') return false;
        int d = s[i] - '0';
        if (acc > (MAX_I53 - d) / 10) return false;
        acc = acc * 10 + d;
    }
    out = neg ? -acc : acc;
    return true;
}

bool read_i53(int64_t& out) {
    char buf[64];
    return read_tok(buf, sizeof(buf)) && parse_i53(buf, out);
}

bool read_iv_scaled(int shift, Iv& out) {
    if (shift < 0 || shift > 200) return false;
    int64_t lo, hi;
    if (!read_i53(lo) || !read_i53(hi) || lo > hi) return false;
    double sc = pow2_neg(shift);
    out = Iv(iv::mul_dn(static_cast<double>(lo), sc),
             iv::mul_up(static_cast<double>(hi), sc));
    return out.valid();
}

struct DH { int cnt; int kind; int j[2]; int kdir[2]; Iv frac[2]; };

struct Model {
    Iv inv_m[10]; // inv_m[m] = 1/m for m = 1..9
    Iv w_in_L0, w_bd_L0, w_in_b0, w_bd_b0, w_col_in, w_col_bd, w_dg0, w_dg1, w_dg2;
    Iv cv_e, half_cv, v_path, half_vp;
    Iv h_in[5], inv_h10_half, inv_h11_half, inv_h20_half;
    Iv hm[9][9], inv_hm[9][9];
    Iv pin_c[5]; // 0.5 * pin[k] / (h_in[k] * m2[k])
    Iv eta[88], ds[9], za[KA], zb[KB], zl[KD];
    bool eta_nz[88], ds_nz[9], za_nz[KA], zb_nz[KB], zl_nz[KD];
    bool any_zl;
    bool has_th0;
    Iv th0, dv2_cap, lam_cap;
    double sqrt2_up;
    int eid[9][9];
    DH dsh[9][5][5];

    bool init_consts() {
        inv_m[0] = Iv(0.0);
        for (int m = 1; m <= 9; ++m) inv_m[m] = iv::rat(1, m);
        w_in_L0 = Iv(0.25);
        w_bd_L0 = Iv(0x1p-3); // 1/8 = 0.125
        w_in_b0 = iv::rat(28, 100);
        w_bd_b0 = iv::rat(11, 100);
        w_col_in = iv::rat(56, 100);
        w_col_bd = iv::rat(22, 100);
        w_dg0 = iv::rat(36, 100);
        w_dg1 = Iv(0.25);
        w_dg2 = iv::rat(14, 100);
        if (!iv::sqrt_up_checked(2.0, sqrt2_up)) return false;
        for (int a = 0; a < 9; ++a)
            for (int b = 0; b < 9; ++b) eid[a][b] = -1;
        for (int e = 0; e < 12; ++e) { eid[EA[e]][EB[e]] = e; eid[EB[e]][EA[e]] = e; }
        return true;
    }

    bool init_derived(const Iv pin[5]) {
        for (int k = 0; k < 5; ++k) if (!h_in[k].valid() || !(h_in[k].lo > 0.0)) return false;
        if (!cv_e.valid() || cv_e.lo < 0.0 || !v_path.valid() || v_path.lo < 0.0) return false;
        half_cv = cv_e * 0.5;
        half_vp = v_path * 0.5;
        inv_h10_half = iv::div_pos(Iv(0.5), h_in[0]);
        inv_h11_half = iv::div_pos(Iv(0.5), h_in[1]);
        inv_h20_half = iv::div_pos(Iv(0.5), h_in[2]);
        static constexpr int M2[5] = {6, 4, 3, 2, 1};
        for (int k = 0; k < 5; ++k)
            pin_c[k] = iv::div_pos(pin[k] * 0.5, h_in[k]) * inv_m[M2[k]];
        for (int a = 0; a < 9; ++a) {
            for (int b = 0; b < 9; ++b) {
                if (a == b) { hm[a][b] = Iv(0.0); inv_hm[a][b] = Iv(0.0); }
                else {
                    int k = in_key(iabs(RR[a]-RR[b]), iabs(CC[a]-CC[b]));
                    hm[a][b] = h_in[k];
                    inv_hm[a][b] = iv::div_pos(Iv(1.0), h_in[k]);
                }
            }
        }
        // dsh: exact rational fractions for (1,1) -> 1/2, (2,0) -> 1, (2,1) -> h11/(h11+h20), h20/(h11+h20)
        Iv s12 = h_in[1] + h_in[2];
        Iv f11 = iv::div_pos(h_in[1], s12);
        Iv f20 = iv::div_pos(h_in[2], s12);
        for (int u = 0; u < 9; ++u) {
            for (int dr = -2; dr <= 2; ++dr) {
                for (int dc = -2; dc <= 2; ++dc) {
                    DH& d = dsh[u][dr+2][dc+2];
                    d.cnt = 0; d.kind = -1;
                    int mx = imax(iabs(dr), iabs(dc)), mn = imin(iabs(dr), iabs(dc));
                    if (mx == 1 && mn == 1) d.kind = 0;
                    else if (mx == 2 && mn == 0) d.kind = 1;
                    else if (mx == 2 && mn == 1) d.kind = 2;
                    if (d.kind < 0) continue;
                    int br = RR[u] + dr, bc = CC[u] + dc, dab = iabs(dr) + iabs(dc);
                    for (int k = 0; k < 4; ++k) {
                        int jr = RR[u] + DR[k], jc = CC[u] + DC[k];
                        if (d1(jr, jc, br, bc) == dab - 1 && inC(jr, jc)) {
                            int t = d.cnt++;
                            d.j[t] = jr * 3 + jc;
                            d.kdir[t] = k;
                            if (d.kind == 0) d.frac[t] = Iv(0.5);
                            else if (d.kind == 1) d.frac[t] = Iv(1.0);
                            else {
                                int jmx = imax(iabs(jr-br), iabs(jc-bc));
                                d.frac[t] = (jmx == 1) ? f11 : f20;
                            }
                        }
                    }
                }
            }
        }
        any_zl = false;
        for (int k = 0; k < KD; ++k) if (zl_nz[k]) any_zl = true;
        return true;
    }
};

inline Iv leaf_w(int sz, int r0, int r1, int c0, int c1,
                 int sr0, int sc0, int sr1, int sc1, int sr2, int sc2,
                 bool is_beta, const Model& M) noexcept {
    if (sz == 2) {
        bool hc = (sr0 == 1 && sc0 == 1) || (sr1 == 1 && sc1 == 1);
        return is_beta ? (hc ? M.w_in_b0 : M.w_bd_b0) : (hc ? M.w_in_L0 : M.w_bd_L0);
    }
    int m = (3 - (r1 - r0)) * (3 - (c1 - c0));
    if (sz == 3) {
        if (m == 3) {
            bool hc = (sr0==1&&sc0==1) || (sr1==1&&sc1==1) || (sr2==1&&sc2==1);
            return hc ? M.w_col_in : M.w_col_bd;
        }
        if (m == 4) {
            int jr, jc;
            if (d1(sr0,sc0,sr1,sc1)==1 && d1(sr0,sc0,sr2,sc2)==1) { jr=sr0; jc=sc0; }
            else if (d1(sr1,sc1,sr0,sc0)==1 && d1(sr1,sc1,sr2,sc2)==1) { jr=sr1; jc=sc1; }
            else { jr=sr2; jc=sc2; }
            if (jr == 1 && jc == 1) return M.w_dg0;
            if ((sr0==1&&sc0==1) || (sr1==1&&sc1==1) || (sr2==1&&sc2==1)) return M.w_dg1;
            return M.w_dg2;
        }
    }
    return M.inv_m[m];
}

// bmode in {0, 2, 3, 7, 9} (all with weighted leaf_w, matching beta_mode 20/22/23 and alpha_mode 13/17/19).
inline Iv grow_fn(const int* er, const int* ec, int n,
                  int s0r, int s0c, int s1r, int s1c,
                  int l0, int r0i, bool is_beta, int bmode, const Model& M) noexcept {
    int rmin = imin(s0r, s1r), rmax = imax(s0r, s1r);
    int cmin = imin(s0c, s1c), cmax = imax(s0c, s1c);
    int sz = 2, s2r = 0, s2c = 0;
    int l = l0, r = r0i;
    const bool is_alpha = !is_beta;
    while (true) {
        // Exact shortcut: once S already spans all of {0,1,2}^2, no outside site fits and m == 1.
        if (rmin == 0 && rmax == 2 && cmin == 0 && cmax == 2) return Iv(1.0);
        bool cl = false, cr = false;
        int zlr = 0, zlc = 0, zrr = 0, zrc = 0;
        if (l >= 0 && er[l] != NONE) {
            zlr = er[l]; zlc = ec[l];
            if (imax(rmax, zlr) - imin(rmin, zlr) < 3 && imax(cmax, zlc) - imin(cmin, zlc) < 3) {
                if (bmode == 0) cl = true;
                else if (bmode == 3) cl = (l == l0);
                else if (bmode == 2) cl = (l == l0 || d1(zlr, zlc, er[l+1], ec[l+1]) == 1);
                else if (bmode == 7) cl = (l >= l0 - 1 || d1(zlr, zlc, er[l+1], ec[l+1]) == 1);
                else if (bmode == 9) cl = (l == l0 || (l == l0 - 1 && d1(zlr, zlc, er[l+1], ec[l+1]) == 1));
            }
        }
        if (r < n && er[r] != NONE) {
            zrr = er[r]; zrc = ec[r];
            if (imax(rmax, zrr) - imin(rmin, zrr) < 3 && imax(cmax, zrc) - imin(cmin, zrc) < 3) {
                if (bmode == 0) cr = true;
                else if (bmode == 3) cr = (r == r0i);
                else if (bmode == 2) cr = (r == r0i || d1(zrr, zrc, er[r-1], ec[r-1]) == 1);
                else if (bmode == 7) cr = (r <= r0i + 1 || d1(zrr, zrc, er[r-1], ec[r-1]) == 1);
                else if (bmode == 9) cr = (r == r0i || (r == r0i + 1 && d1(zrr, zrc, er[r-1], ec[r-1]) == 1));
            }
        }
        if (cl && cr) {
            int dl = (is_alpha && l == l0) ? imin(d1(zlr,zlc,s0r,s0c), d1(zlr,zlc,s1r,s1c))
                                           : d1(zlr,zlc,er[l+1],ec[l+1]);
            int dr = (is_alpha && r == r0i) ? imin(d1(zrr,zrc,s0r,s0c), d1(zrr,zrc,s1r,s1c))
                                            : d1(zrr,zrc,er[r-1],ec[r-1]);
            if (dl < dr) {
                if (!inC(zlr, zlc)) return Iv(0.0);
                if (sz == 2) { s2r = zlr; s2c = zlc; }
                rmin = imin(rmin, zlr); rmax = imax(rmax, zlr);
                cmin = imin(cmin, zlc); cmax = imax(cmax, zlc);
                ++sz; --l;
            } else if (dr < dl) {
                if (!inC(zrr, zrc)) return Iv(0.0);
                if (sz == 2) { s2r = zrr; s2c = zrc; }
                rmin = imin(rmin, zrr); rmax = imax(rmax, zrr);
                cmin = imin(cmin, zrc); cmax = imax(cmax, zrc);
                ++sz; ++r;
            } else {
                int nr0 = imin3(rmin, zlr, zrr), nr1 = imax3(rmax, zlr, zrr);
                int nc0 = imin3(cmin, zlc, zrc), nc1 = imax3(cmax, zlc, zrc);
                if (nr1 - nr0 < 3 && nc1 - nc0 < 3) {
                    if (!inC(zlr, zlc) || !inC(zrr, zrc)) return Iv(0.0);
                    rmin = nr0; rmax = nr1; cmin = nc0; cmax = nc1; sz += 2; --l; ++r;
                } else {
                    Iv out(0.0);
                    if (inC(zlr, zlc))
                        out += leaf_w(sz+1, imin(rmin,zlr), imax(rmax,zlr), imin(cmin,zlc), imax(cmax,zlc),
                                      s0r,s0c,s1r,s1c, sz==2?zlr:s2r, sz==2?zlc:s2c, is_beta, M) * 0.5;
                    if (inC(zrr, zrc))
                        out += leaf_w(sz+1, imin(rmin,zrr), imax(rmax,zrr), imin(cmin,zrc), imax(cmax,zrc),
                                      s0r,s0c,s1r,s1c, sz==2?zrr:s2r, sz==2?zrc:s2c, is_beta, M) * 0.5;
                    return out;
                }
            }
        } else if (cl) {
            if (!inC(zlr, zlc)) return Iv(0.0);
            if (sz == 2) { s2r = zlr; s2c = zlc; }
            rmin = imin(rmin, zlr); rmax = imax(rmax, zlr);
            cmin = imin(cmin, zlc); cmax = imax(cmax, zlc);
            ++sz; --l;
        } else if (cr) {
            if (!inC(zrr, zrc)) return Iv(0.0);
            if (sz == 2) { s2r = zrr; s2c = zrc; }
            rmin = imin(rmin, zrr); rmax = imax(rmax, zrr);
            cmin = imin(cmin, zrc); cmax = imax(cmax, zrc);
            ++sz; ++r;
        } else {
            return leaf_w(sz, rmin, rmax, cmin, cmax, s0r, s0c, s1r, s1c, s2r, s2c, is_beta, M);
        }
    }
}

inline Iv rho_cout(int xr, int xc, int ur, int uc, const Model& M) noexcept {
    if (inC(xr, xc)) return Iv(0.0);
    return (ur == 1 || uc == 1) ? M.w_col_in : M.w_col_bd;
}

inline Iv lend_rho(int cls, int xr, int xc, int ur, int uc, int yr, int yc, const Model& M) noexcept {
    if (cls >= 8) return rho_cout(xr, xc, ur, uc, M);
    int tr = ur + clamp2(yr - ur), tc = uc + clamp2(yc - uc);
    if (!inC(tr, tc)) return Iv(0.0);
    int dr = iabs(tr - ur), dc = iabs(tc - uc);
    int mx = imax(dr, dc), mn = imin(dr, dc);
    if (mx == 2 && mn == 0) {
        int mr = (ur + tr) / 2, mc = (uc + tc) / 2;
        return (mr == 1 && mc == 1) ? M.w_col_in : M.w_col_bd;
    }
    if (mx == 2 && mn == 1) return Iv(0.5);
    if (mx == 2 && mn == 2) return Iv(1.0);
    if (mx == 1 && mn == 1) return Iv(0.25);
    return Iv(0.0);
}

struct CfgTable {
    int q_sec, r_top, ncfg;
    std::vector<int> dm, hm, cr;
    std::vector<int32_t> cid; // 512*512
    std::vector<int> by_r[10];
    std::vector<int32_t> hop_nb; // ncfg*12 -> partner cid or -1
    std::vector<int32_t> tp_lo;  // ncfg*12 -> r-2 cid or -1
    // Compact slot table for SpanCache: [0, ncfg) D_ann, [ncfg, +nhp) C_hop (c1<c2), [.., +ntp) C_tp, [.., +nhp) C_cv.
    int nhp, ntp, nslot;
    std::vector<int32_t> hop_cs, tp_cs;   // ncfg*12 -> compact slot or -1
    std::vector<int32_t> hop_raw, tp_raw; // compact -> raw ncfg*12 index

    void build(int qs, int rt) {
        q_sec = qs; r_top = rt;
        cid.assign(512 * 512, -1);
        for (int r = qs; r <= rt; r += 2) {
            int nd = (r + qs) / 2, nh = (r - qs) / 2;
            for (int d = 0; d < 512; ++d) {
                if (popcnt(d) != nd) continue;
                for (int h = 0; h < 512; ++h) {
                    if ((d & h) != 0 || popcnt(h) != nh) continue;
                    int id = static_cast<int>(dm.size());
                    dm.push_back(d); hm.push_back(h); cr.push_back(r);
                    cid[(d << 9) | h] = id;
                    by_r[r].push_back(id);
                }
            }
        }
        ncfg = static_cast<int>(dm.size());
        hop_nb.assign(static_cast<size_t>(ncfg) * 12, -1);
        tp_lo.assign(static_cast<size_t>(ncfg) * 12, -1);
        for (int i = 0; i < ncfg; ++i) {
            int d = dm[i], h = hm[i];
            for (int e = 0; e < 12; ++e) {
                int a = EA[e], b = EB[e];
                int da = (d >> a) & 1, db = (d >> b) & 1;
                int ha = (h >> a) & 1, hb = (h >> b) & 1;
                int sa = 1 - da - ha, sb = 1 - db - hb;
                if ((da && sb) || (db && sa))
                    hop_nb[i * 12 + e] = cid[((d ^ (1<<a) ^ (1<<b)) << 9) | h];
                else if ((ha && sb) || (hb && sa))
                    hop_nb[i * 12 + e] = cid[(d << 9) | (h ^ (1<<a) ^ (1<<b))];
                else if ((da && hb) || (db && ha))
                    tp_lo[i * 12 + e] = cid[((d & ~(1<<a) & ~(1<<b)) << 9) | (h & ~(1<<a) & ~(1<<b))];
            }
        }
        hop_cs.assign(static_cast<size_t>(ncfg) * 12, -1);
        tp_cs.assign(static_cast<size_t>(ncfg) * 12, -1);
        for (int i = 0; i < ncfg; ++i) {
            for (int e = 0; e < 12; ++e) {
                int j = hop_nb[i * 12 + e];
                if (j > i) {
                    hop_cs[i * 12 + e] = ncfg + static_cast<int32_t>(hop_raw.size());
                    hop_raw.push_back(i * 12 + e);
                }
            }
        }
        nhp = static_cast<int>(hop_raw.size());
        for (int i = 0; i < ncfg; ++i) {
            for (int e = 0; e < 12; ++e) {
                if (tp_lo[i * 12 + e] >= 0) {
                    tp_cs[i * 12 + e] = ncfg + nhp + static_cast<int32_t>(tp_raw.size());
                    tp_raw.push_back(i * 12 + e);
                }
            }
        }
        ntp = static_cast<int>(tp_raw.size());
        // [0, ncfg) D_ann, [ncfg, ncfg+nhp) C_hop (cp=1), [.., +ntp) C_tp, [.., +nhp) C_cv (cp0 - cp1).
        nslot = ncfg + nhp + ntp + nhp;
    }
};

// Build exact interval D_ann[ncfg], C_hop[ncfg*12], C_tp[ncfg*12] for all r <= CT.r_top.
// Note: D_ann does NOT yet include C_hop diagonal (added during Barta/Fock assembly).
// span_mode:
//   0 = all paths (direct, into D_ann/C_hop/C_tp; u < j for C_hop)
//   1 = non-spanning paths only (ls < 5 or !spans_3x3(dm|hm); 0.5*val on both u<j and u>j for ls >= 5)
//   2 = spanning paths only (ls >= 5 && spans_3x3(dm|hm); 0.5*val on both u<j and u>j),
//       accumulated into compact bin_out[bin * nslot + s]:
//       bin_mode == 1 -> bin = sig[ls-1] (9 bins); bin_mode == 2 -> bin = sig[0]*9 + sig[ls-1] (81 bins,
//       plus w_out[bin * ncfg + c1] += w_int if w_out != nullptr).
void build_box(const Model& M, const CfgTable& CT,
               int xpr, int xpc, int ypr, int ypc,
               const Iv pv[9], const Iv qv[9],
               const Iv ex9[9], const Iv ey9[9], const Iv& r0_iv,
               std::vector<Iv>& D_ann, std::vector<Iv>& C_hop, std::vector<Iv>& C_tp,
               int span_mode = 0, int bin_mode = 0,
               Iv* bin_out = nullptr, Iv* w_out = nullptr,
               std::vector<Iv>* C_cv = nullptr,
               std::vector<Iv>* W_cfg = nullptr) {
    const int qs = CT.q_sec, r_max = CT.r_top, ncfg = CT.ncfg;
    const size_t nh = static_cast<size_t>(ncfg) * 12;
    const size_t nslot = static_cast<size_t>(CT.nslot);
    const int cv_off = CT.nhp + CT.ntp; // hop_cs[hr] + cv_off is the C_cv compact slot
    if (span_mode != 2) {
        D_ann.assign(static_cast<size_t>(ncfg), Iv(0.0));
        C_hop.assign(nh, Iv(0.0));
        C_tp.assign(nh, Iv(0.0));
        if (C_cv) C_cv->assign(nh, Iv(0.0));
        if (W_cfg) W_cfg->assign(static_cast<size_t>(ncfg), Iv(0.0));
        if (qs == 0) D_ann[CT.cid[0]] = r0_iv * 0.5;
    }

    Iv inv_p[9], inv_q[9];
    for (int u = 0; u < 9; ++u) {
        inv_p[u] = iv::div_pos(Iv(1.0), pv[u]);
        inv_q[u] = iv::div_pos(Iv(1.0), qv[u]);
    }
    const Iv inv3 = M.inv_m[3], inv5 = M.inv_m[5], inv6 = M.inv_m[6];
    const int32_t* cid = CT.cid.data();

    int sig[9], pos[9], er[11], ec[11];
    for (int i = 0; i < 9; ++i) pos[i] = -1;

    auto process_sig = [&](int ls, int dm, int hm, const Iv& w_int) {
        const int c1 = cid[(dm << 9) | hm];
        const bool sym_hop = (span_mode != 0 && ls >= 5);
        const int bin = (span_mode == 2) ? ((bin_mode == 2) ? (sig[0] * 9 + sig[ls-1]) : sig[ls-1]) : 0;
        Iv* bp = (span_mode == 2) ? (bin_out + static_cast<size_t>(bin) * nslot) : nullptr;
        if (w_out != nullptr) w_out[static_cast<size_t>(bin) * static_cast<size_t>(ncfg) + c1] += w_int;
        const Iv ws = iv::mul_nn(iv::mul_nn(pv[sig[0]], qv[sig[ls-1]]), w_int);
        if (W_cfg != nullptr) (*W_cfg)[c1] += ws;
        Iv d_acc = (iv::mul_nn(qv[sig[ls-1]], w_int) * ex9[sig[0]]
                  + iv::mul_nn(pv[sig[0]], w_int) * ey9[sig[ls-1]]) * 0.5;
        const int en = ls + 2;
        er[0] = xpr; ec[0] = xpc;
        for (int a = 0; a < ls; ++a) { er[a+1] = RR[sig[a]]; ec[a+1] = CC[sig[a]]; }
        er[ls+1] = ypr; ec[ls+1] = ypc;

        // 1. Internal edges (pin, base beta_C, and zb[0..25], plus dl[32,33] and zl[12,13])
        Iv bw_nn[9];
        const Iv kh = iv::mul_nn(ws, M.inv_h10_half);
        for (int r = 1; r < ls; ++r) {
            int a = sig[r-1], b = sig[r];
            int ar = RR[a], ac = CC[a], br = RR[b], bc = CC[b];
            int dr_ = iabs(ar - br), dc_ = iabs(ac - bc);
            int ik = in_key(dr_, dc_);
            d_acc += ws * M.pin_c[ik];
            if (dr_ + dc_ == 1) {
                int l0 = r - 1, r0i = r + 2;
                int zlr = er[l0], zlc = ec[l0], zrr = er[r0i], zrc = ec[r0i];
                bool hc = (ar==1 && ac==1) || (br==1 && bc==1);
                Iv w0 = hc ? M.w_in_b0 : M.w_bd_b0;
                int dl = (zlr == NONE) ? 99 : d1(zlr, zlc, ar, ac);
                int dr = (zrr == NONE) ? 99 : d1(zrr, zrc, br, bc);
                bool l1 = (dl == 1), r1 = (dr == 1);
                Iv am = (r == 1) ? iv::mul_nn(pv[b], inv_p[a]) : iv::mul_nn(M.hm[sig[r-2]][b], M.inv_hm[sig[r-2]][a]);
                Iv ap = (r == ls-1) ? iv::mul_nn(qv[a], inv_q[b]) : iv::mul_nn(M.hm[a][sig[r+1]], M.inv_hm[b][sig[r+1]]);
                Iv vp_add = (!l1 && !r1) ? M.v_path : M.half_vp;
                Iv da_u = kh + ws * ((am + ap) * 0.5 - M.cv_e + vp_add);

                int m4 = 0;
                if (zlr != NONE && zrr != NONE)
                    m4 = m33_box(imin4(zlr,ar,br,zrr), imax4(zlr,ar,br,zrr),
                                 imin4(zlc,ac,bc,zrc), imax4(zlc,ac,bc,zrc));
                Iv wb(0.0), wbk(0.0);
                if (m4 > 0) {
                    Iv wm4 = (inC(zlr,zlc) && inC(zrr,zrc)) ? M.inv_m[m4] : Iv(0.0);
                    bw_nn[r] = wm4;
                    wb = wm4;
                    Iv df = w0 - wm4;
                    if (M.zb_nz[8]) wb += M.zb[8] * df;
                    if (l1 && r1 && M.zb_nz[24]) wb += M.zb[24] * df;
                } else {
                    int ml = (zlr == NONE) ? 0 : m33_box(imin3(zlr,ar,br), imax3(zlr,ar,br),
                                                         imin3(zlc,ac,bc), imax3(zlc,ac,bc));
                    int mr = (zrr == NONE) ? 0 : m33_box(imin3(zrr,ar,br), imax3(zrr,ar,br),
                                                         imin3(zrc,ac,bc), imax3(zrc,ac,bc));
                    if (ml == 0 && mr == 0) {
                        bw_nn[r] = w0;
                        wb = w0;
                        if (M.zb_nz[10]) wb += M.zb[10] * (hc ? 0.5 : -0.25);
                        if (M.zb_nz[25]) {
                            Iv ww = hc ? M.w_col_in : M.w_col_bd;
                            double sg = inC(2*br - ar, 2*bc - ac) ? 1.0 : -1.0;
                            wbk += M.zb[25] * ((ap - am) * (ww * sg));
                        }
                    } else {
                        Iv bg23 = grow_fn(er, ec, en, ar, ac, br, bc, l0, r0i, true, 3, M);
                        bw_nn[r] = bg23;
                        wb = bg23;
                        if (l1 || r1) {
                            bool lc = l1 && is_20(zlr, zlc, br, bc);
                            bool rc = r1 && is_20(zrr, zrc, ar, ac);
                            if (lc || rc) {
                                if (l1 && r1) {
                                    if (M.zb_nz[4]) wb += M.zb[4] * (w0 - bg23);
                                    if (M.zb_nz[17]) wb += M.zb[17] * (hc ? 0.5 : -0.25);
                                } else {
                                    int doth = l1 ? dr : dl;
                                    int zr = l1 ? zlr : zrr, zc = l1 ? zlc : zrc;
                                    bool iz = inC(zr, zc);
                                    Iv wo = iz ? Iv(0.0) : (hc ? M.w_col_in : M.w_col_bd);
                                    Iv rat = l1 ? ap : am;
                                    if (doth == 2) {
                                        if (M.zb_nz[3]) wb += M.zb[3] * (w0 - bg23);
                                        if (M.zb_nz[16]) wb += M.zb[16] * (wo - bg23);
                                    } else {
                                        if (M.zb_nz[1]) wb += M.zb[1] * (w0 - bg23);
                                        if (M.zb_nz[2]) wb += M.zb[2] * (wo - bg23);
                                        if (M.zb_nz[14]) wb += M.zb[14] * ((iz ? Iv(0.0) : inv3) - bg23);
                                        if (M.zb_nz[15]) wbk += M.zb[15] * (rat * (wo - bg23));
                                    }
                                    if (iz && ((l1 && mr == 0) || (r1 && ml == 0))) {
                                        int jr = l1 ? ar : br, jc = l1 ? ac : bc;
                                        double wm = (jr==1 && jc==1) ? 1.0 : -0.5;
                                        if (M.zb_nz[11]) wb += M.zb[11] * wm;
                                        if (doth >= 3 && M.zb_nz[18]) wbk += (M.zb[18] * wm) * rat;
                                    }
                                }
                            } else {
                                if (M.zb_nz[0]) wb += M.zb[0] * (w0 - bg23);
                                if ((l1 && mr == 0) || (r1 && ml == 0)) {
                                    int zr = l1 ? zlr : zrr, zc = l1 ? zlc : zrc;
                                    bool iz = inC(zr, zc);
                                    Iv wo_d = iz ? Iv(0.0) : Iv(0.5);
                                    if (M.zb_nz[19]) wb += M.zb[19] * (wo_d - bg23);
                                    if (M.zb_nz[20]) wbk += M.zb[20] * ((l1 ? ap : am) * (wo_d - bg23));
                                    if (iz) {
                                        int jr = l1 ? ar : br, jc = l1 ? ac : bc;
                                        int ir = l1 ? br : ar, ic = l1 ? bc : ac;
                                        bool jc_ = (jr==1 && jc==1);
                                        bool ec_ = (zr==1 && zc==1) || (ir==1 && ic==1);
                                        if (M.zb_nz[12]) wb += M.zb[12] * (jc_ ? 1.0 : (ec_ ? -0.5 : 0.0));
                                        if (M.zb_nz[13]) wb += M.zb[13] * (ec_ ? 0.5 : (jc_ ? 0.0 : -1.0));
                                    }
                                }
                            }
                            if (M.zb_nz[9]) {
                                Iv bg22 = grow_fn(er, ec, en, ar, ac, br, bc, l0, r0i, true, 2, M);
                                wb += M.zb[9] * (bg22 - bg23);
                            }
                            if (M.zb_nz[21]) {
                                Iv bg20 = grow_fn(er, ec, en, ar, ac, br, bc, l0, r0i, true, 0, M);
                                wb += M.zb[21] * (bg20 - bg23);
                            }
                        } else {
                            int md = imin(ml > 0 ? dl : 99, mr > 0 ? dr : 99);
                            if (md == 2) {
                                bool h11 = (ml > 0 && is_11(zlr,zlc,ar,ac)) || (mr > 0 && is_11(zrr,zrc,br,bc));
                                int c5 = h11 ? 5 : 6, c22 = h11 ? 22 : 23;
                                if (M.zb_nz[c5]) wb += M.zb[c5] * (w0 - bg23);
                                if (M.zb_nz[c22]) {
                                    Iv bg22 = grow_fn(er, ec, en, ar, ac, br, bc, l0, r0i, true, 2, M);
                                    wb += M.zb[c22] * (bg22 - bg23);
                                }
                            } else if (M.zb_nz[7]) {
                                wb += M.zb[7] * (w0 - bg23);
                            }
                        }
                    }
                }
                d_acc += wb * da_u + wbk * kh;
                int tr = c1 * 12 + M.eid[a][b];
                Iv tv = (wb + wbk) * kh;
                if (bp) bp[CT.tp_cs[tr]] += tv;
                else C_tp[tr] += tv;
            } else if (ik == 1) {
                if (M.eta_nz[32] || M.zl_nz[12]) {
                    double s = ((ar==1 && ac==1) || (br==1 && bc==1)) ? 0.5 : -0.5;
                    Iv co = M.eta[32];
                    if (M.zl_nz[12] && ((er[r-1]!=NONE && d1(er[r-1],ec[r-1],ar,ac)==1) ||
                                        (er[r+2]!=NONE && d1(er[r+2],ec[r+2],br,bc)==1)))
                        co += M.zl[12];
                    d_acc += (iv::mul_nn(ws, M.inv_h11_half) * s) * co;
                }
            } else if (ik == 2) {
                if (M.eta_nz[33] || M.zl_nz[13]) {
                    double s = (ar + br == 2 && ac + bc == 2) ? 1.0 : -0.5;
                    Iv co = M.eta[33];
                    if (M.zl_nz[13] && ((er[r-1]!=NONE && d1(er[r-1],ec[r-1],ar,ac)==1) ||
                                        (er[r+2]!=NONE && d1(er[r+2],ec[r+2],br,bc)==1)))
                        co += M.zl[13];
                    d_acc += (iv::mul_nn(ws, M.inv_h20_half) * s) * co;
                }
            }
        }

        // 2. Hops & blocked hops (cv_e strictly pinned to base wa17 >= 0, c_prime = 1)
        Iv wa_c[9][4];
        for (int m = 0; m < ls; ++m) {
            int u = sig[m], ur = RR[u], uc = CC[u];
            int zlr = er[m], zlc = ec[m], zrr = er[m+2], zrc = ec[m+2];
            Iv plu = (m == 0) ? pv[u] : M.hm[sig[m-1]][u];
            Iv qru = (m == ls-1) ? qv[u] : M.hm[u][sig[m+1]];
            Iv iplu = (m == 0) ? inv_p[u] : M.inv_hm[sig[m-1]][u];
            Iv iqru = (m == ls-1) ? inv_q[u] : M.inv_hm[u][sig[m+1]];
            Iv wr = iv::mul_nn(iv::mul_nn(ws, iplu), iqru);
            for (int k = 0; k < 4; ++k) {
                int jr = ur + DR[k], jc = uc + DC[k];
                if (!inC(jr, jc)) continue;
                int j = jr * 3 + jc;
                int pj = pos[j];
                if (pj >= 0 && (pj == m - 1 || pj == m + 1)) continue;
                Iv wa17 = grow_fn(er, ec, en, ur, uc, jr, jc, m, m + 2, false, 7, M);
                wa_c[m][k] = wa17;
                if (!sym_hop && pj < 0 && j < u) continue;
                bool hc = (ur==1 && uc==1) || (jr==1 && jc==1);
                Iv wea = hc ? M.w_in_L0 : M.w_bd_L0;
                double wib = hc ? 0.5 : -0.25;
                Iv plj = (m == 0) ? pv[j] : M.hm[sig[m-1]][j];
                Iv qrj = (m == ls-1) ? qv[j] : M.hm[j][sig[m+1]];
                Iv c1_p = iv::mul_nn(iv::mul_nn(wr, plu), qrj) * 0.5;
                Iv c2_p = iv::mul_nn(iv::mul_nn(wr, plj), qru) * 0.5;
                Iv cv_sub(0.0);
                if (!M.has_th0) {
                    cv_sub = (pj >= 0) ? iv::mul_nn(M.half_cv, ws)
                                       : iv::mul_nn(M.half_cv, ws + iv::mul_nn(iv::mul_nn(wr, plj), qrj));
                } else {
                    const bool pe2_u = (zlr == NONE || d1(zlr, zlc, ur, uc) >= 2) &&
                                       (zrr == NONE || d1(ur, uc, zrr, zrc) >= 2);
                    if (pj >= 0) {
                        Iv co_u = pe2_u ? (M.half_cv + M.dv2_cap) : M.half_cv;
                        cv_sub = iv::mul_nn(co_u, ws);
                    } else {
                        const bool pe2_j = (zlr == NONE || d1(zlr, zlc, jr, jc) >= 2) &&
                                           (zrr == NONE || d1(jr, jc, zrr, zrc) >= 2);
                        if (pe2_u && pe2_j) {
                            cv_sub = iv::mul_nn(M.th0, c1_p + c2_p);
                        } else {
                            Iv ws_j = iv::mul_nn(iv::mul_nn(wr, plj), qrj);
                            if (!pe2_u && !pe2_j) {
                                cv_sub = iv::mul_nn(M.half_cv, ws + ws_j);
                            } else {
                                // Cap th0 * r by lam_cap only when d_inf(z, s) <= 3 (so z lies in
                                // E_3 in all 6 boxes, never far), preserving box-independence,
                                // u <-> j symmetry, and exact linearity in far p, q.
                                auto cap_leg = [&](int zr, int zc, int sr, int sc,
                                                   const Iv& g_s, const Iv& g_t) -> Iv {
                                    Iv a = iv::mul_nn(M.th0, g_t);
                                    if (zr != NONE && imax(iabs(zr - sr), iabs(zc - sc)) <= 3) {
                                        Iv b = iv::mul_nn(M.lam_cap, g_s);
                                        return Iv(iv::dmin(a.lo, b.lo), iv::dmin(a.hi, b.hi));
                                    }
                                    return a;
                                };
                                if (pe2_u) {
                                    Iv fl = cap_leg(zlr, zlc, ur, uc, plu, plj);
                                    Iv fr = cap_leg(zrr, zrc, ur, uc, qru, qrj);
                                    Iv du = iv::mul_nn(wr, iv::mul_nn(fl, qru) + iv::mul_nn(plu, fr)) * 0.5;
                                    cv_sub = du + iv::mul_nn(M.half_cv, ws_j);
                                } else {
                                    Iv fl = cap_leg(zlr, zlc, jr, jc, plj, plu);
                                    Iv fr = cap_leg(zrr, zrc, jr, jc, qrj, qru);
                                    Iv dj = iv::mul_nn(wr, iv::mul_nn(fl, qrj) + iv::mul_nn(plj, fr)) * 0.5;
                                    cv_sub = dj + iv::mul_nn(M.half_cv, ws);
                                }
                            }
                        }
                    }
                }
                Iv cv_w = iv::mul_nn(cv_sub, wa17);
                Iv val = (c1_p + c2_p) * wa17 - cv_w;

                int n11 = 0, n20 = 0, z11r = 0, z11c = 0, z20r = 0, z20c = 0;
                if (zlr != NONE) {
                    int du = d1(zlr,zlc,ur,uc), dj = d1(zlr,zlc,jr,jc);
                    if ((du==1 && dj==2) || (dj==1 && du==2)) {
                        int fr = (du==2)?ur:jr, fc = (du==2)?uc:jc;
                        if (is_11(zlr,zlc,fr,fc)) { ++n11; z11r=zlr; z11c=zlc; }
                        else { ++n20; z20r=zlr; z20c=zlc; }
                    }
                }
                if (zrr != NONE) {
                    int du = d1(zrr,zrc,ur,uc), dj = d1(zrr,zrc,jr,jc);
                    if ((du==1 && dj==2) || (dj==1 && du==2)) {
                        int fr = (du==2)?ur:jr, fc = (du==2)?uc:jc;
                        if (is_11(zrr,zrc,fr,fc)) { ++n11; z11r=zrr; z11c=zrc; }
                        else { ++n20; z20r=zrr; z20c=zrc; }
                    }
                }
                if (n11 + n20 == 1) {
                    int zr_ = (n11 == 1) ? z11r : z20r, zc_ = (n11 == 1) ? z11c : z20c;
                    bool from_l = (zlr == zr_ && zlc == zc_);
                    bool u_near = (d1(zr_, zc_, ur, uc) == 1);
                    int nr = u_near ? ur : jr, nc = u_near ? uc : jc;
                    Iv cm = (from_l == u_near) ? c1_p : c2_p;
                    Iv cf = (from_l == u_near) ? c2_p : c1_p;
                    bool iz = inC(zr_, zc_);
                    Iv d_wea = wea - wa17;
                    Iv wm(0.0), wf(0.0);
                    if (M.za_nz[26] || M.za_nz[27]) {
                        bool hm4 = (zlr != NONE && zrr != NONE &&
                                    m33_box(imin4(zlr,ur,jr,zrr), imax4(zlr,ur,jr,zrr),
                                            imin4(zlc,uc,jc,zrc), imax4(zlc,uc,jc,zrc)) > 0);
                        if (hm4) {
                            if (M.za_nz[26]) { Iv t = M.za[26] * d_wea; wm += t; wf += t; }
                        } else if (M.za_nz[27]) {
                            int or_ = from_l ? zrr : zlr, oc_ = from_l ? zrc : zlc;
                            if (or_ != NONE && imin(d1(or_,oc_,ur,uc), d1(or_,oc_,jr,jc)) == 2)
                                wm += M.za[27] * d_wea;
                        }
                    }
                    if (n11 == 1) {
                        Iv d_wo = (iz ? Iv(0.0) : Iv(0.5)) - wa17;
                        if (M.za_nz[0]) wm += M.za[0] * d_wo;
                        if (M.za_nz[1]) wm += M.za[1] * d_wea;
                        if (M.za_nz[2]) wm += M.za[2] * (grow_fn(er,ec,en,ur,uc,jr,jc,m,m+2,false,3,M) - wa17);
                        if (M.za_nz[3]) wf += M.za[3] * d_wo;
                        if (M.za_nz[4]) wf += M.za[4] * d_wea;
                        if (M.za_nz[20] || M.za_nz[22]) {
                            Iv d_wiu = (iz ? Iv(0.25) : Iv(0.0)) - wa17;
                            if (M.za_nz[20]) wm += M.za[20] * d_wiu;
                            if (M.za_nz[22]) wf += M.za[22] * d_wiu;
                        }
                        if (iz && M.za_nz[21]) wm += M.za[21] * ((nr==1 && nc==1) ? 0.75 : -0.25);
                        if (M.za_nz[23]) wf += M.za[23] * wib;
                        if (M.za_nz[34]) wm += M.za[34] * (grow_fn(er,ec,en,ur,uc,jr,jc,m,m+2,false,9,M) - wa17);
                    } else {
                        Iv d_wo = (iz ? Iv(0.0) : (hc ? M.w_col_in : M.w_col_bd)) - wa17;
                        if (M.za_nz[5]) wm += M.za[5] * d_wo;
                        if (M.za_nz[6]) wm += M.za[6] * d_wea;
                        if (M.za_nz[7]) wm += M.za[7] * (grow_fn(er,ec,en,ur,uc,jr,jc,m,m+2,false,3,M) - wa17);
                        if (M.za_nz[8]) wf += M.za[8] * d_wo;
                        if (M.za_nz[9]) wf += M.za[9] * ((iz ? Iv(0.0) : inv3) - wa17);
                        if (M.za_nz[19]) wm += M.za[19] * ((iz ? inv3 : Iv(0.0)) - wa17);
                        if (M.za_nz[24]) wf += M.za[24] * d_wea;
                        if (iz && M.za_nz[25]) wm += M.za[25] * ((nr==1 && nc==1) ? 1.0 : -0.5);
                        if (M.za_nz[35]) wm += M.za[35] * (grow_fn(er,ec,en,ur,uc,jr,jc,m,m+2,false,9,M) - wa17);
                    }
                    val += cm * wm + cf * wf;
                } else if (n11 + n20 == 2) {
                    Iv wt(0.0);
                    if (M.za_nz[10]) wt += M.za[10] * (wea - wa17);
                    if (n20 == 2) { if (M.za_nz[28]) wt += M.za[28] * wib; }
                    else if (M.za_nz[29]) wt += M.za[29] * (wea - wa17);
                    val += (c1_p + c2_p) * wt;
                } else {
                    int ml = (zlr == NONE) ? 0 : m33_box(imin3(zlr,ur,jr), imax3(zlr,ur,jr),
                                                         imin3(zlc,uc,jc), imax3(zlc,uc,jc));
                    int mr = (zrr == NONE) ? 0 : m33_box(imin3(zrr,ur,jr), imax3(zrr,ur,jr),
                                                         imin3(zrc,uc,jc), imax3(zrc,uc,jc));
                    if (ml == 0 && mr == 0) {
                        if (M.za_nz[18]) val += (c1_p + c2_p) * (M.za[18] * wib);
                    } else {
                        int dl = (zlr == NONE) ? 99 : imin(d1(zlr,zlc,ur,uc), d1(zlr,zlc,jr,jc));
                        int dr = (zrr == NONE) ? 99 : imin(d1(zrr,zrc,ur,uc), d1(zrr,zrc,jr,jc));
                        int md = imin(ml > 0 ? dl : 99, mr > 0 ? dr : 99);
                        Iv d_wea = wea - wa17;
                        if (md == 2) {
                            bool l2 = (ml > 0 && dl == 2), r2 = (mr > 0 && dr == 2);
                            if (l2 != r2) {
                                int zr_ = l2 ? zlr : zrr, zc_ = l2 ? zlc : zrc;
                                int m3 = l2 ? ml : mr;
                                bool u_near = (d1(zr_, zc_, ur, uc) == 2);
                                int nr = u_near ? ur : jr, nc = u_near ? uc : jc;
                                Iv cm = (l2 == u_near) ? c1_p : c2_p;
                                Iv cf = (l2 == u_near) ? c2_p : c1_p;
                                bool b11 = is_11(zr_, zc_, nr, nc);
                                int i1 = b11 ? 11 : 13, i2 = b11 ? 12 : 14, i3 = b11 ? 30 : 31;
                                Iv wm(0.0), wf(0.0);
                                if (M.za_nz[i1]) wm += M.za[i1] * d_wea;
                                if (M.za_nz[i2]) wf += M.za[i2] * d_wea;
                                if (M.za_nz[i3]) wm += M.za[i3] * (grow_fn(er,ec,en,ur,uc,jr,jc,m,m+2,false,3,M) - wa17);
                                if (M.za_nz[32]) wf += M.za[32] * wib;
                                if (M.za_nz[15] && m3 > 0 && m3 < 6)
                                    wf += M.za[15] * ((inC(zr_,zc_) ? Iv(0.0) : M.inv_m[6 - m3]) - wa17);
                                val += cm * wm + cf * wf;
                            } else if (M.za_nz[10]) {
                                val += (c1_p + c2_p) * (M.za[10] * d_wea);
                            }
                        } else {
                            if (M.za_nz[16]) val += (c1_p + c2_p) * (M.za[16] * d_wea);
                            bool lf = (ml > 0 && mr == 0), rf = (mr > 0 && ml == 0);
                            if ((lf || rf) && (M.za_nz[17] || M.za_nz[33])) {
                                int zr_ = lf ? zlr : zrr, zc_ = lf ? zlc : zrc;
                                int m3 = lf ? ml : mr;
                                bool u_near = (d1(zr_, zc_, ur, uc) < d1(zr_, zc_, jr, jc));
                                Iv cf = (lf == u_near) ? c2_p : c1_p;
                                Iv wf(0.0);
                                if (M.za_nz[17]) wf += M.za[17] * d_wea;
                                if (M.za_nz[33] && m3 > 0 && m3 < 6)
                                    wf += M.za[33] * ((inC(zr_,zc_) ? Iv(0.0) : M.inv_m[6 - m3]) - wa17);
                                val += cf * wf;
                            }
                        }
                    }
                }
                if (pj >= 0) {
                    d_acc += val;
                } else {
                    int e = M.eid[u][j];
                    int c2 = CT.hop_nb[c1 * 12 + e];
                    int hr = imin(c1, c2) * 12 + e;
                    Iv hv = sym_hop ? (val * 0.5) : val;
                    Iv cw = sym_hop ? (cv_w * 0.5) : cv_w;
                    if (bp) {
                        int cs = CT.hop_cs[hr];
                        bp[cs] += hv;
                        bp[cs + cv_off] += cw;
                    } else {
                        C_hop[hr] += hv;
                        if (C_cv) (*C_cv)[hr] += cw;
                    }
                }
            }
        }

        // 3. ds halves (D_ds[0..8])
        for (int m = 0; m < ls; ++m) {
            int u = sig[m], ur = RR[u], uc = CC[u];
            int zlr = er[m], zlc = ec[m], zrr = er[m+2], zrc = ec[m+2];
            auto do_ds = [&](int zr, int zc, int or_, int oc_, bool to_right) {
                if (zr == NONE) return;
                int dr = zr - ur, dc = zc - uc;
                if (dr < -2 || dr > 2 || dc < -2 || dc > 2) return;
                const DH& d = M.dsh[u][dr+2][dc+2];
                if (d.kind < 0) return;
                Iv ihe = to_right ? ((m == ls-1) ? inv_q[u] : M.inv_hm[u][sig[m+1]])
                                  : ((m == 0) ? inv_p[u] : M.inv_hm[sig[m-1]][u]);
                Iv ubase = iv::mul_nn(ws, ihe) * 0.25;
                Iv wt(0.0);
                for (int t = 0; t < d.cnt; ++t) {
                    int j = d.j[t];
                    if (to_right && m >= 1 && j == sig[m-1]) wt += d.frac[t] * bw_nn[m];
                    else if (!to_right && m + 1 < ls && j == sig[m+1]) wt += d.frac[t] * bw_nn[m+1];
                    else wt += d.frac[t] * wa_c[m][d.kdir[t]];
                }
                Iv co = M.ds[d.kind] * wt;
                if (or_ != NONE && d1(or_, oc_, ur, uc) == 1) {
                    Iv bt = to_right ? ((m >= 1) ? bw_nn[m] : Iv(0.0))
                                     : ((m + 1 < ls) ? bw_nn[m+1] : Iv(0.0));
                    Iv dsc = M.ds[3 + d.kind];
                    if (M.ds_nz[6 + d.kind] &&
                        m33_box(imin3(or_,ur,zr), imax3(or_,ur,zr), imin3(oc_,uc,zc), imax3(oc_,uc,zc)) == 0)
                        dsc += M.ds[6 + d.kind];
                    co += dsc * (bt - wt);
                }
                d_acc += ubase * co;
            };
            do_ds(zrr, zrc, zlr, zlc, true);
            do_ds(zlr, zlc, zrr, zrc, false);
        }

        // 4. Zero-sum D_lend (eta[0..87] and zl[0..23])
        Iv kh_co(0.0);
        auto add_pair = [&](int xr, int xc, int ur, int uc, int yr, int yc, const Iv& bw_xu,
                            int zor, int zoc, bool y_is_right) {
            const int cls = lend_cls(ur, uc, yr, yc);
            const bool ix = inC(xr, xc);
            const int ui = ur * 3 + uc;
            auto h_y = [&](int si) -> Iv {
                if (yr != NONE && inC(yr, yc)) return M.hm[si][yr * 3 + yc];
                return y_is_right ? qv[si] : pv[si];
            };
            auto ih_y = [&](int si) -> Iv {
                if (yr != NONE && inC(yr, yc)) return M.inv_hm[si][yr * 3 + yc];
                return y_is_right ? inv_q[si] : inv_p[si];
            };
            const bool y1 = (yr != NONE && d1(ur, uc, yr, yc) == 1);
            const bool ycol = y1 && is_20(xr, xc, yr, yc);
            const bool ydg = y1 && is_11(xr, xc, yr, yc);
            if (cls >= 0) {
                Iv rh = lend_rho(cls, xr, xc, ur, uc, yr, yc, M);
                Iv drh = rh - bw_xu;
                if (M.eta_nz[cls]) kh_co += M.eta[cls] * drh;
                if (cls <= 2) {
                    if (M.eta_nz[11]) kh_co += M.eta[11] * (rho_cout(xr, xc, ur, uc, M) - bw_xu);
                } else if (cls >= 4 && cls <= 6) {
                    if (M.eta_nz[12]) kh_co += M.eta[12] * (rho_cout(xr, xc, ur, uc, M) - bw_xu);
                }
                if (cls == 8 && M.eta_nz[14]) kh_co += M.eta[14] * ((ix ? Iv(0.0) : inv3) - bw_xu);
                if (cls == 10 && M.eta_nz[54]) kh_co += M.eta[54] * ((ix ? Iv(0.0) : inv3) - bw_xu);
                if (cls == 0) {
                    if (yr - ur == 2*(ur - xr) && yc - uc == 2*(uc - xc)) {
                        if (M.eta_nz[20]) kh_co += M.eta[20] * drh;
                        if (M.eta_nz[61]) kh_co += M.eta[61] * ((inC(yr, yc) ? inv3 : Iv(0.0)) - bw_xu);
                        if (ix && M.eta_nz[62]) {
                            bool hc = (xr==1 && xc==1) || (ur==1 && uc==1);
                            Iv ww = hc ? M.w_col_in : M.w_col_bd;
                            kh_co += M.eta[62] * (inC(2*ur - xr, 2*uc - xc) ? ww : -ww);
                        }
                    } else if (M.eta_nz[45]) {
                        kh_co += M.eta[45] * drh;
                    }
                } else if (cls == 1 || cls == 2) {
                    int m3 = m33_box(imin3(xr,ur,yr), imax3(xr,ur,yr), imin3(xc,uc,yc), imax3(xc,uc,yc));
                    int ch = (m3 == 0) ? (cls == 1 ? 64 : 65) : (cls == 1 ? 66 : 67);
                    if (M.eta_nz[ch]) kh_co += M.eta[ch] * drh;
                } else if (cls == 3) {
                    if (M.eta_nz[44]) kh_co += M.eta[44] * (rho_cout(xr, xc, ur, uc, M) - bw_xu);
                } else if (cls == 4) {
                    if (M.eta_nz[21] && yr - ur == 3*(ur - xr) && yc - uc == 3*(uc - xc))
                        kh_co += M.eta[21] * drh;
                    if (M.eta_nz[68]) {
                        int tr = ur + clamp2(yr - ur), tc = uc + clamp2(yc - uc);
                        kh_co += M.eta[68] * ((inC(tr, tc) ? inv3 : Iv(0.0)) - bw_xu);
                    }
                } else if (cls == 5 || cls == 6) {
                    int ch = (cls == 5) ? 69 : 70;
                    if (M.eta_nz[ch]) {
                        int tr = ur + clamp2(yr - ur), tc = uc + clamp2(yc - uc);
                        if (m33_box(imin3(xr,ur,tr), imax3(xr,ur,tr), imin3(xc,uc,tc), imax3(xc,uc,tc)) == 0)
                            kh_co += M.eta[ch] * drh;
                    }
                }
                // Directional q(u+v) and q(u+v+vp) (eta[48..52], zl[9..11])
                int vr = ur - xr, vc = uc - xc;
                int wr_ = ur + vr, wc_ = uc + vc;
                if (inC(wr_, wc_)) {
                    double sgn = ix ? -1.0 : 1.0;
                    bool is_mid = ix ? (ur == 1 && uc == 1) : (ur == 1 || uc == 1);
                    Iv wc_w = is_mid ? M.w_col_in : M.w_col_bd;
                    if (cls == 8 && (M.eta_nz[48] || M.eta_nz[49] || M.eta_nz[50])) {
                        Iv ihyu = ih_y(ui);
                        Iv rw = iv::mul_nn(h_y(wr_*3 + wc_), ihyu) * sgn;
                        if (M.eta_nz[48]) kh_co += (M.eta[48] * wc_w) * rw;
                        if (M.eta_nz[49]) kh_co += (M.eta[49] * inv3) * rw;
                        if (M.eta_nz[50]) {
                            double wtp = ix ? -0.5 : (is_mid ? 0.0 : 1.0);
                            if (wtp != 0.0) {
                                for (int sp = -1; sp <= 1; sp += 2) {
                                    int wpr = wr_ + sp * vc, wpc = wc_ - sp * vr;
                                    if (inC(wpr, wpc))
                                        kh_co += (M.eta[50] * wtp) * iv::mul_nn(h_y(wpr*3 + wpc), ihyu);
                                }
                            }
                        }
                    } else if (cls >= 4 && cls <= 6 && (M.eta_nz[51] || M.zl_nz[9] || M.zl_nz[10])) {
                        Iv ihyu = ih_y(ui);
                        Iv rw = iv::mul_nn(h_y(wr_*3 + wc_), ihyu) * sgn;
                        if (M.eta_nz[51]) kh_co += (M.eta[51] * wc_w) * rw;
                        if (M.zl_nz[9]) kh_co += (M.zl[9] * inv3) * rw;
                        if (M.zl_nz[10]) {
                            double wtp = ix ? -0.5 : (is_mid ? 0.0 : 1.0);
                            if (wtp != 0.0) {
                                for (int sp = -1; sp <= 1; sp += 2) {
                                    int wpr = wr_ + sp * vc, wpc = wc_ - sp * vr;
                                    if (inC(wpr, wpc))
                                        kh_co += (M.zl[10] * wtp) * iv::mul_nn(h_y(wpr*3 + wpc), ihyu);
                                }
                            }
                        }
                    } else if (cls <= 2 && M.eta_nz[52]) {
                        Iv rw = iv::mul_nn(h_y(wr_*3 + wc_), ih_y(ui)) * sgn;
                        kh_co += (M.eta[52] * wc_w) * rw;
                    } else if (cls == 10 && M.zl_nz[11]) {
                        kh_co += (M.zl[11] * sgn) * wc_w;
                    }
                }
            } else if (y1) {
                if (M.eta_nz[15]) kh_co += M.eta[15] * (rho_cout(xr, xc, ur, uc, M) - bw_xu);
                if (ycol) {
                    if (M.zl_nz[17]) kh_co += M.zl[17] * (rho_cout(xr, xc, ur, uc, M) - bw_xu);
                    if (M.zl_nz[18]) kh_co += M.zl[18] * ((ix ? Iv(0.0) : inv3) - bw_xu);
                }
            }
            if (ix) {
                const bool hc = (xr==1 && xc==1) || (ur==1 && uc==1);
                const Iv d6 = inv6 - bw_xu;
                const int d1y = (yr == NONE) ? 99 : d1(ur, uc, yr, yc);
                const int d1o = (zor == NONE) ? 99 : d1(xr, xc, zor, zoc);
                const int diy = (yr == NONE) ? 99 : imax(iabs(yr - ur), iabs(yc - uc));
                const int dio = (zor == NONE) ? 99 : imax(iabs(zor - xr), iabs(zoc - xc));
                Iv c6(0.0);
                if (y1 && M.eta_nz[16]) c6 += M.eta[16];
                if (cls == 3 && M.eta_nz[17]) c6 += M.eta[17];
                else if (cls >= 0 && cls <= 2) {
                    if (M.eta_nz[18]) c6 += M.eta[18];
                    if (cls == 0 && M.eta_nz[23]) c6 += M.eta[23];
                } else if (cls >= 4) {
                    if (M.eta_nz[19]) c6 += M.eta[19];
                    if (dio >= 3 && M.eta_nz[59]) c6 += M.eta[59];
                    else if (dio == 1 && M.eta_nz[60]) c6 += M.eta[60];
                    else if (dio == 2 && M.eta_nz[80]) c6 += M.eta[80];
                }
                if (yr != NONE && zor != NONE) {
                    if (m33_box(imin4(zor,xr,ur,yr), imax4(zor,xr,ur,yr),
                                imin4(zoc,xc,uc,yc), imax4(zoc,xc,uc,yc)) > 0) {
                        if (M.eta_nz[72]) c6 += M.eta[72];
                        if (d1y == 1 && d1o == 1 && M.eta_nz[73]) c6 += M.eta[73];
                        else if (((d1y == 1 && d1o == 2) || (d1y == 2 && d1o == 1)) && M.eta_nz[74])
                            c6 += M.eta[74];
                    }
                    if (diy <= 2 && dio <= 2 && M.eta_nz[79]) c6 += M.eta[79];
                }
                if (d1y == 1 && d1o == 2 && M.eta_nz[85]) c6 += M.eta[85];
                if (d1y == 2 && dio >= 3 && M.eta_nz[86]) c6 += M.eta[86];
                if (ydg && d1o == 1 && M.eta_nz[87]) c6 += M.eta[87];
                kh_co += c6 * d6;

                if (cls >= 0 && cls <= 3) {
                    if (M.eta_nz[63]) kh_co += M.eta[63] * (hc ? 0.5 : -0.25);
                    int ch = (cls == 3) ? 25 : ((cls == 0) ? 26 : 27);
                    if (M.eta_nz[ch]) {
                        int m3 = m33_box(imin3(xr,ur,yr), imax3(xr,ur,yr), imin3(xc,uc,yc), imax3(xc,uc,yc));
                        if (m3 > 0 && m3 < 6)
                            kh_co += M.eta[ch] * ((inC(yr, yc) ? Iv(0.0) : M.inv_m[6 - m3]) - bw_xu);
                    }
                }
                if (ycol || ydg) {
                    bool iy = inC(yr, yc);
                    auto get_rat = [&]() -> Iv {
                        int xi = xr * 3 + xc;
                        if (zor != NONE && inC(zor, zoc)) {
                            int zi = zor * 3 + zoc;
                            return iv::mul_nn(M.hm[ui][zi], M.inv_hm[xi][zi]);
                        }
                        return y_is_right ? iv::mul_nn(pv[ui], inv_p[xi]) : iv::mul_nn(qv[ui], inv_q[xi]);
                    };
                    if (ycol) {
                        Iv ww = hc ? M.w_col_in : M.w_col_bd;
                        Iv dwc = (iy ? Iv(0.0) : ww) - bw_xu;
                        Iv cc(0.0);
                        if (M.eta_nz[22]) cc += M.eta[22];
                        if (dio >= 2 && M.eta_nz[46]) cc += M.eta[46];
                        if (dio == 2 && M.eta_nz[56]) cc += M.eta[56];
                        else if (dio == 3 && M.eta_nz[57]) cc += M.eta[57];
                        else if (zor == NONE && zoc == 0 && M.eta_nz[58]) cc += M.eta[58];
                        int vr = xr - ur, vc = xc - uc;
                        if (zor != NONE && zor - xr == 3*vr && zoc - xc == 3*vc) {
                            if (M.eta_nz[81]) cc += M.eta[81];
                        } else if (zor != NONE && zor - xr == 2*vr && zoc - xc == 2*vc) {
                            if (M.eta_nz[82]) cc += M.eta[82];
                        } else if (d1o == 1) {
                            if (M.eta_nz[83]) cc += M.eta[83];
                        } else if (d1o == 2) {
                            if (M.eta_nz[84]) cc += M.eta[84];
                        }
                        Iv dwu = (iy ? Iv(0.0) : inv3) - bw_xu;
                        if (M.eta_nz[47]) kh_co += M.eta[47] * dwu;
                        if (dio >= 2 && (M.eta_nz[55] || M.zl_nz[6] || M.zl_nz[7])) {
                            Iv rat = get_rat();
                            if (M.eta_nz[55]) cc += M.eta[55] * rat;
                            if ((dio == 2 || dio == 3) && M.zl_nz[7]) cc += M.zl[7] * rat;
                            if (M.zl_nz[6]) kh_co += (M.zl[6] * rat) * dwu;
                        }
                        kh_co += cc * dwc;
                        if (iy) { if (M.zl_nz[14]) kh_co += M.zl[14] * ((ur==1 && uc==1) ? 1.0 : -0.5); }
                        else if (M.zl_nz[19]) kh_co += M.zl[19] * (hc ? 1.0 : -0.5);
                    } else {
                        Iv dwd = (iy ? Iv(0.0) : Iv(0.5)) - bw_xu;
                        Iv cd(0.0);
                        if (M.eta_nz[24]) cd += M.eta[24];
                        if (dio >= 2 && M.eta_nz[71]) cd += M.eta[71];
                        if (dio >= 2 && M.zl_nz[8]) cd += M.zl[8] * get_rat();
                        kh_co += cd * dwd;
                        if (iy && M.zl_nz[15]) {
                            bool jc_ = (ur==1 && uc==1);
                            bool ec_ = (xr==1 && xc==1) || (yr==1 && yc==1);
                            kh_co += M.zl[15] * (jc_ ? 1.0 : (ec_ ? -0.5 : 0.0));
                        }
                    }
                }
                if (M.any_zl && cls >= 1) {
                    Iv ww = hc ? M.w_col_in : M.w_col_bd;
                    double sfb = inC(2*ur - xr, 2*uc - xc) ? 1.0 : -1.0;
                    if (cls >= 8) {
                        if (M.zl_nz[0]) kh_co += (M.zl[0] * sfb) * inv3;
                        if (M.zl_nz[1]) kh_co += (M.zl[1] * sfb) * ww;
                    } else if (cls >= 4) {
                        if (M.zl_nz[4]) kh_co += (M.zl[4] * sfb) * ww;
                    } else {
                        if (M.zl_nz[5]) kh_co += (M.zl[5] * sfb) * ww;
                    }
                    if (cls >= 4 && (M.zl_nz[2] || M.zl_nz[3] || M.zl_nz[16])) {
                        Iv ry = iv::mul_nn(h_y(xr*3 + xc), ih_y(ui));
                        if (M.zl_nz[2]) kh_co += ((M.zl[2] * sfb) * ww) * ry;
                        if (M.zl_nz[3]) kh_co += ((M.zl[3] * sfb) * inv3) * ry;
                        if (M.zl_nz[16]) kh_co += (M.zl[16] * (hc ? 0.5 : -0.25)) * ry;
                    }
                }
            }
        };

        auto add_d2 = [&](int xr, int xc, int ur, int uc, int yr, int yc) {
            bool b11 = is_11(xr, xc, ur, uc);
            int cls = lend_cls(ur, uc, yr, yc);
            if (cls < 0) return;
            int off = b11 ? 36 : 40;
            bool ix = inC(xr, xc);
            Iv src = ix ? (b11 ? Iv(0.25) : inv3) : Iv(0.0);
            Iv base = iv::mul_nn(ws, b11 ? M.inv_h11_half : M.inv_h20_half);
            if (cls <= 2) {
                if (M.eta_nz[off]) d_acc += base * (M.eta[off] * (lend_rho(cls,xr,xc,ur,uc,yr,yc,M) - src));
            } else if (cls == 3) {
                if (M.eta_nz[off+1]) {
                    if (b11) {
                        int m3 = m33_box(imin3(xr,ur,yr), imax3(xr,ur,yr), imin3(xc,uc,yc), imax3(xc,uc,yc));
                        if (m3 > 0) {
                            Iv rh = (ix && inC(yr, yc)) ? M.inv_m[m3] : Iv(0.0);
                            d_acc += base * (M.eta[off+1] * (rh - src));
                        }
                    } else {
                        d_acc += base * (M.eta[off+1] * (lend_rho(3,xr,xc,ur,uc,yr,yc,M) - src));
                    }
                }
            } else if (cls <= 6) {
                if (M.eta_nz[off+2]) d_acc += base * (M.eta[off+2] * (lend_rho(cls,xr,xc,ur,uc,yr,yc,M) - src));
            } else if (M.eta_nz[off+3]) {
                Iv ro = ix ? Iv(0.0) : (b11 ? inv5 : inv6);
                d_acc += base * (M.eta[off+3] * (ro - src));
            }
        };

        Iv ws_co(0.0);
        const bool any_dir = M.zl_nz[20] || M.zl_nz[21] || M.zl_nz[22] || M.zl_nz[23];
        for (int m = 0; m < ls; ++m) {
            int u = sig[m], ur = RR[u], uc = CC[u];
            int zlr = er[m], zlc = ec[m], zrr = er[m+2], zrc = ec[m+2];
            int d1l = (zlr == NONE) ? 99 : d1(zlr, zlc, ur, uc);
            int d1r = (zrr == NONE) ? 99 : d1(ur, uc, zrr, zrc);
            if (d1l == 1) {
                add_pair(zlr, zlc, ur, uc, zrr, zrc, (m >= 1) ? bw_nn[m] : Iv(0.0),
                         (m >= 1) ? er[m-1] : NONE, (m >= 1) ? ec[m-1] : 0, true);
            } else if (d1l == 2) {
                add_d2(zlr, zlc, ur, uc, zrr, zrc);
            }
            if (d1r == 1) {
                add_pair(zrr, zrc, ur, uc, zlr, zlc, (m + 1 < ls) ? bw_nn[m+1] : Iv(0.0),
                         (m + 1 < ls) ? er[m+3] : NONE, (m + 1 < ls) ? ec[m+3] : 0, false);
            } else if (d1r == 2) {
                add_d2(zrr, zrc, ur, uc, zlr, zlc);
            }
            bool is_ctr = (ur == 1 && uc == 1);
            bool is_cor = (ur != 1 && uc != 1);
            double vc = is_cor ? 1.0 : (is_ctr ? -4.0 : 0.0);
            double ve = (!is_cor && !is_ctr) ? 1.0 : (is_ctr ? -4.0 : 0.0);
            Iv cc = M.eta[30], ce = M.eta[31];
            int dil = (zlr == NONE) ? 99 : imax(iabs(zlr - ur), iabs(zlc - uc));
            int dir = (zrr == NONE) ? 99 : imax(iabs(zrr - ur), iabs(zrc - uc));
            if (dil >= 2 && dir >= 2) { cc += M.eta[34]; ce += M.eta[35]; }
            if (dil >= 3 && dir >= 3) { cc += M.eta[28]; ce += M.eta[29]; }
            if (d1l >= 2 && d1r >= 2) { cc += M.eta[75]; ce += M.eta[76]; }
            if (d1l == 1 && d1r == 1) { cc += M.eta[77]; ce += M.eta[78]; }
            ws_co += cc * vc + ce * ve;
            if (any_dir) {
                Iv iplu = (m == 0) ? inv_p[u] : M.inv_hm[sig[m-1]][u];
                Iv iqru = (m == ls-1) ? inv_q[u] : M.inv_hm[u][sig[m+1]];
                for (int k = 0; k < 4; ++k) {
                    int jr = ur + DR[k], jc = uc + DC[k];
                    if (!inC(jr, jc)) continue;
                    int j = jr * 3 + jc;
                    double wib = ((ur==1 && uc==1) || (jr==1 && jc==1)) ? 0.5 : -0.25;
                    Iv sfb = inC(2*jr - ur, 2*jc - uc) ? inv3 : -inv3;
                    if (!(zrr == jr && zrc == jc)) {
                        Iv qrj = (m == ls-1) ? qv[j] : M.hm[j][sig[m+1]];
                        Iv co = M.zl[20] * wib + M.zl[21] * sfb;
                        if (d1l == 1) co += M.zl[22] * wib + M.zl[23] * sfb;
                        ws_co += iv::mul_nn(qrj, iqru) * co;
                    }
                    if (!(zlr == jr && zlc == jc)) {
                        Iv plj = (m == 0) ? pv[j] : M.hm[sig[m-1]][j];
                        Iv co = M.zl[20] * wib + M.zl[21] * sfb;
                        if (d1r == 1) co += M.zl[22] * wib + M.zl[23] * sfb;
                        ws_co += iv::mul_nn(plj, iplu) * co;
                    }
                }
            }
        }
        Iv d_tot = d_acc + kh * kh_co + ws * ws_co;
        if (bp) bp[c1] += d_tot;
        else D_ann[c1] += d_tot;
    };

    struct DFS {
        decltype(process_sig)& fn;
        int* sig; int* pos; const Model& M; int qs; int r_max; int smode;
        void go(int ls, int dm, int hm, const Iv& w_int) {
            int used = dm | hm;
            if (smode == 1 && ls >= 5 && spans_3x3(used)) return;
            if (ls > 0 && (ls & 1) == qs) {
                if (smode != 2 || (ls >= 5 && spans_3x3(used))) fn(ls, dm, hm, w_int);
            }
            if (ls == r_max) return;
            if (smode == 1 && ls >= 4 && spans_3x3(used)) return;
            bool is_d = (qs == 1) ? ((ls & 1) == 0) : ((ls & 1) == 1);
            for (int u = 0; u < 9; ++u) {
                if ((used >> u) & 1) continue;
                sig[ls] = u; pos[u] = ls;
                Iv nw = (ls == 0) ? Iv(1.0) : iv::mul_nn(w_int, M.hm[sig[ls-1]][u]);
                go(ls + 1, is_d ? (dm | (1<<u)) : dm, is_d ? hm : (hm | (1<<u)), nw);
                pos[u] = -1;
            }
        }
    } dfs{process_sig, sig, pos, M, qs, r_max, span_mode};
    dfs.go(0, 0, 0, Iv(1.0));
}

// Exact spanning-path (ls >= 5, spans_3x3) separability cache.
// For every path sig with ls >= 5 whose vertex set spans {0,1,2}^2, grow_fn never inspects
// both er[0] and er[ls+1] in the same call, and every local term has index span <= 4 < ls+1,
// so f(sig; x, y) = p_a q_b f_0 + q_b f_L(x, p) + p_a f_R(y, q) + 0.5*(ex_a q_b + p_a ey_b)*w_int
// (a = sig[0], b = sig[ls-1]). With sym_hop = true (0.5 on both u<j and u>j), B and dL are
// strictly D4-equivariant and R(y, q) = PH(L(y, q)) (identity for Q1, dm<->hm for Q0).
struct SpanCache {
    bool init_done = false, has_base = false, has_star = false, has_far = false;
    int perm[8][9];
    std::vector<int32_t> sperm[8], ph_s;
    std::vector<Iv> B, W, L0, dL_star, dE; // B, dE: 81*nslot; W: 81*ncfg; L0, dL_star: 9*nslot
    struct NearEnt { int r0, c0; Iv p0[9]; std::vector<Iv> dL; };
    std::vector<NearEnt> near_ents;
    std::vector<Iv> acc_buf, dummy_d, dummy_h, dummy_t;

    static void d4_tf(int g, int r, int c, int& nr, int& nc) noexcept {
        int sx = (g & 1) ? -1 : 1, sy = (g & 2) ? -1 : 1;
        int a = r - 1, b = c - 1;
        if (g & 4) std::swap(a, b);
        nr = 1 + sx * a; nc = 1 + sy * b;
    }
    static bool iv_eq(const Iv& a, const Iv& b) noexcept {
        return a.lo == b.lo && a.hi == b.hi;
    }

    void init_tables(const Model& M, const CfgTable& CT) {
        if (init_done) return;
        const int nc = CT.ncfg, ns = CT.nslot;
        for (int g = 0; g < 8; ++g) {
            for (int u = 0; u < 9; ++u) {
                int nr, nc_; d4_tf(g, RR[u], CC[u], nr, nc_);
                perm[g][u] = nr * 3 + nc_;
            }
            auto map_mask = [&](int m) {
                int o = 0;
                for (int u = 0; u < 9; ++u) if ((m >> u) & 1) o |= 1 << perm[g][u];
                return o;
            };
            sperm[g].resize(static_cast<size_t>(ns));
            for (int c = 0; c < nc; ++c)
                sperm[g][c] = CT.cid[(map_mask(CT.dm[c]) << 9) | map_mask(CT.hm[c])];
            for (int k = 0; k < CT.nhp; ++k) {
                int raw = CT.hop_raw[k], c1 = raw / 12, e = raw % 12, c2 = CT.hop_nb[raw];
                int g1 = sperm[g][c1], g2 = sperm[g][c2];
                int ge = M.eid[perm[g][EA[e]]][perm[g][EB[e]]];
                int32_t gs = CT.hop_cs[imin(g1, g2) * 12 + ge];
                sperm[g][nc + k] = gs;
                sperm[g][nc + CT.nhp + CT.ntp + k] = gs + CT.nhp + CT.ntp;
            }
            for (int k = 0; k < CT.ntp; ++k) {
                int raw = CT.tp_raw[k], c1 = raw / 12, e = raw % 12;
                int ge = M.eid[perm[g][EA[e]]][perm[g][EB[e]]];
                sperm[g][nc + CT.nhp + k] = CT.tp_cs[sperm[g][c1] * 12 + ge];
            }
        }
        ph_s.resize(static_cast<size_t>(ns));
        if (CT.q_sec == 1) {
            for (int s = 0; s < ns; ++s) ph_s[s] = s;
        } else {
            for (int c = 0; c < nc; ++c) ph_s[c] = CT.cid[(CT.hm[c] << 9) | CT.dm[c]];
            for (int k = 0; k < CT.nhp; ++k) {
                int raw = CT.hop_raw[k], c1 = raw / 12, e = raw % 12, c2 = CT.hop_nb[raw];
                int p1 = ph_s[c1], p2 = ph_s[c2];
                int32_t ps = CT.hop_cs[imin(p1, p2) * 12 + e];
                ph_s[nc + k] = ps;
                ph_s[nc + CT.nhp + CT.ntp + k] = ps + CT.nhp + CT.ntp;
            }
            for (int k = 0; k < CT.ntp; ++k) {
                int raw = CT.tp_raw[k], c1 = raw / 12, e = raw % 12;
                ph_s[nc + CT.nhp + k] = CT.tp_cs[ph_s[c1] * 12 + e];
            }
        }
        acc_buf.resize(static_cast<size_t>(ns));
        init_done = true;
    }

    void ensure_base(const Model& M, const CfgTable& CT) {
        if (has_base) return;
        init_tables(M, CT);
        const size_t ns = static_cast<size_t>(CT.nslot), nc = static_cast<size_t>(CT.ncfg);
        Iv ones[9], zeros[9];
        for (int u = 0; u < 9; ++u) { ones[u] = Iv(1.0); zeros[u] = Iv(0.0); }
        B.assign(81 * ns, Iv(0.0));
        W.assign(81 * nc, Iv(0.0));
        build_box(M, CT, NONE, 1, NONE, 1, ones, ones, zeros, zeros, Iv(0.0),
                  dummy_d, dummy_h, dummy_t, 2, 2, B.data(), W.data());
        L0.assign(9 * ns, Iv(0.0));
        for (int a = 0; a < 9; ++a)
            for (int b = 0; b < 9; ++b) {
                if (a == b) continue;
                const Iv* src = B.data() + static_cast<size_t>(a * 9 + b) * ns;
                Iv* dst = L0.data() + static_cast<size_t>(b) * ns;
                for (size_t s = 0; s < ns; ++s) dst[s] += src[s];
            }
        has_base = true;
    }

    void ensure_star(const Model& M, const CfgTable& CT) {
        if (has_star) return;
        ensure_base(M, CT);
        const size_t ns = static_cast<size_t>(CT.nslot);
        Iv ones[9], zeros[9];
        for (int u = 0; u < 9; ++u) { ones[u] = Iv(1.0); zeros[u] = Iv(0.0); }
        dL_star.assign(9 * ns, Iv(0.0));
        build_box(M, CT, NONE, 0, NONE, 1, ones, ones, zeros, zeros, Iv(0.0),
                  dummy_d, dummy_h, dummy_t, 2, 1, dL_star.data(), nullptr);
        for (size_t i = 0; i < 9 * ns; ++i) dL_star[i] -= L0[i];
        has_star = true;
    }

    void ensure_far(const Model& M, const CfgTable& CT) {
        if (has_far) return;
        ensure_base(M, CT);
        const size_t ns = static_cast<size_t>(CT.nslot);
        Iv ones[9], zeros[9];
        for (int u = 0; u < 9; ++u) { ones[u] = Iv(1.0); zeros[u] = Iv(0.0); }
        dE.assign(81 * ns, Iv(0.0));
        static constexpr int REPS[3] = {0, 1, 4};
        std::vector<Iv> tmp(9 * ns);
        bool done[9] = {};
        for (int k0 : REPS) {
            Iv pk[9];
            for (int u = 0; u < 9; ++u) pk[u] = (u == k0) ? Iv(2.0) : Iv(1.0);
            std::fill(tmp.begin(), tmp.end(), Iv(0.0));
            build_box(M, CT, NONE, 1, NONE, 1, pk, ones, zeros, zeros, Iv(0.0),
                      dummy_d, dummy_h, dummy_t, 2, 1, tmp.data(), nullptr);
            for (size_t i = 0; i < 9 * ns; ++i) tmp[i] -= L0[i];
            for (int g = 0; g < 8; ++g) {
                int k = perm[g][k0];
                if (done[k]) continue;
                done[k] = true;
                const int32_t* sp = sperm[g].data();
                for (int b = 0; b < 9; ++b) {
                    int gb = perm[g][b];
                    const Iv* src = tmp.data() + static_cast<size_t>(b) * ns;
                    const Iv* bs = B.data() + static_cast<size_t>(k * 9 + gb) * ns;
                    Iv* dst = dE.data() + static_cast<size_t>(k * 9 + gb) * ns;
                    for (size_t s = 0; s < ns; ++s) {
                        int32_t gs = sp[s];
                        dst[gs] = src[s] - bs[gs];
                    }
                }
            }
        }
        has_far = true;
    }

    // Returns pointer to canonical dL (9*ns) and g such that d4_tf(g, r0, c0) == (r, c),
    // or nullptr if pv doesn't match an already-cached canonical entry with same (r0, c0).
    const Iv* get_near(const Model& M, const CfgTable& CT, int r, int c, const Iv pv[9], int& g_out) {
        ensure_base(M, CT);
        int r0 = 999, c0 = 999;
        for (int h = 0; h < 8; ++h) {
            int nr, nc_; d4_tf(h, r, c, nr, nc_);
            if (nr < r0 || (nr == r0 && nc_ < c0)) { r0 = nr; c0 = nc_; }
        }
        g_out = -1;
        for (int g = 0; g < 8; ++g) {
            int nr, nc_; d4_tf(g, r0, c0, nr, nc_);
            if (nr == r && nc_ == c) { g_out = g; break; }
        }
        if (g_out < 0) return nullptr;
        Iv p0[9];
        for (int u = 0; u < 9; ++u) p0[u] = pv[perm[g_out][u]];
        for (const auto& ent : near_ents) {
            if (ent.r0 == r0 && ent.c0 == c0) {
                for (int u = 0; u < 9; ++u) if (!iv_eq(ent.p0[u], p0[u])) return nullptr;
                return ent.dL.data();
            }
        }
        const size_t ns = static_cast<size_t>(CT.nslot);
        Iv ones[9], zeros[9];
        for (int u = 0; u < 9; ++u) { ones[u] = Iv(1.0); zeros[u] = Iv(0.0); }
        NearEnt ne; ne.r0 = r0; ne.c0 = c0;
        for (int u = 0; u < 9; ++u) ne.p0[u] = p0[u];
        ne.dL.assign(9 * ns, Iv(0.0));
        build_box(M, CT, r0, c0, NONE, 1, p0, ones, zeros, zeros, Iv(0.0),
                  dummy_d, dummy_h, dummy_t, 2, 1, ne.dL.data(), nullptr);
        for (int a = 0; a < 9; ++a) {
            Iv pa = p0[a];
            for (int b = 0; b < 9; ++b) {
                if (a == b) continue;
                const Iv* bs = B.data() + static_cast<size_t>(a * 9 + b) * ns;
                Iv* dst = ne.dL.data() + static_cast<size_t>(b) * ns;
                for (size_t s = 0; s < ns; ++s) dst[s] -= bs[s] * pa;
            }
        }
        near_ents.push_back(std::move(ne));
        return near_ents.back().dL.data();
    }

    bool add_side(const Model& M, const CfgTable& CT, int r, int c,
                  const Iv own[9], const Iv oth[9], bool is_right) {
        const size_t ns = static_cast<size_t>(CT.nslot);
        const int32_t* ph = ph_s.data();
        Iv* acc = acc_buf.data();
        if (r == NONE && c == 1) {
            ensure_far(M, CT);
            for (int k = 0; k < 9; ++k) {
                for (int b = 0; b < 9; ++b) {
                    Iv w = iv::mul_nn(own[k], oth[b]);
                    const Iv* src = dE.data() + static_cast<size_t>(k * 9 + b) * ns;
                    if (!is_right || CT.q_sec == 1) {
                        for (size_t s = 0; s < ns; ++s) acc[s] += src[s] * w;
                    } else {
                        for (size_t s = 0; s < ns; ++s) acc[ph[s]] += src[s] * w;
                    }
                }
            }
            return true;
        }
        const Iv* dL = nullptr;
        int g = 0;
        if (r == NONE && c == 0) {
            for (int u = 0; u < 9; ++u) if (!iv_eq(own[u], Iv(1.0))) return false;
            ensure_star(M, CT);
            dL = dL_star.data();
        } else {
            dL = get_near(M, CT, r, c, own, g);
            if (!dL) return false;
        }
        const int32_t* sp = sperm[g].data();
        for (int b = 0; b < 9; ++b) {
            Iv w = oth[perm[g][b]];
            const Iv* src = dL + static_cast<size_t>(b) * ns;
            if (!is_right || CT.q_sec == 1) {
                for (size_t s = 0; s < ns; ++s) acc[sp[s]] += src[s] * w;
            } else {
                for (size_t s = 0; s < ns; ++s) acc[ph[sp[s]]] += src[s] * w;
            }
        }
        return true;
    }

    void build(const Model& M, const CfgTable& CT,
               int xpr, int xpc, int ypr, int ypc,
               const Iv pv[9], const Iv qv[9],
               const Iv ex9[9], const Iv ey9[9], const Iv& r0_iv,
               std::vector<Iv>& D_ann, std::vector<Iv>& C_hop, std::vector<Iv>& C_tp,
               std::vector<Iv>* C_cv = nullptr,
               std::vector<Iv>* W_cfg = nullptr) {
        ensure_base(M, CT);
        const size_t ns = static_cast<size_t>(CT.nslot), nc = static_cast<size_t>(CT.ncfg);
        std::fill(acc_buf.begin(), acc_buf.end(), Iv(0.0));
        Iv* acc = acc_buf.data();
        for (int a = 0; a < 9; ++a) {
            for (int b = 0; b < 9; ++b) {
                if (a == b) continue;
                Iv pq = iv::mul_nn(pv[a], qv[b]);
                const Iv* bs = B.data() + static_cast<size_t>(a * 9 + b) * ns;
                for (size_t s = 0; s < ns; ++s) acc[s] += bs[s] * pq;
                Iv ew = (ex9[a] * qv[b] + pv[a] * ey9[b]) * 0.5;
                const Iv* ws = W.data() + static_cast<size_t>(a * 9 + b) * nc;
                for (size_t c = 0; c < nc; ++c) acc[c] += ws[c] * ew;
            }
        }
        if (!add_side(M, CT, xpr, xpc, pv, qv, false) ||
            !add_side(M, CT, ypr, ypc, qv, pv, true)) {
            build_box(M, CT, xpr, xpc, ypr, ypc, pv, qv, ex9, ey9, r0_iv, D_ann, C_hop, C_tp, 0, 0, nullptr, nullptr, C_cv, W_cfg);
            return;
        }
        build_box(M, CT, xpr, xpc, ypr, ypc, pv, qv, ex9, ey9, r0_iv, D_ann, C_hop, C_tp, 1, 0, nullptr, nullptr, C_cv, W_cfg);
        for (size_t c = 0; c < nc; ++c) D_ann[c] += acc[c];
        for (int k = 0; k < CT.nhp; ++k) C_hop[CT.hop_raw[k]] += acc[nc + static_cast<size_t>(k)];
        for (int k = 0; k < CT.ntp; ++k) C_tp[CT.tp_raw[k]] += acc[nc + static_cast<size_t>(CT.nhp + k)];
        if (C_cv) {
            const size_t base = nc + static_cast<size_t>(CT.nhp + CT.ntp);
            for (int k = 0; k < CT.nhp; ++k) (*C_cv)[CT.hop_raw[k]] += acc[base + static_cast<size_t>(k)];
        }
        if (W_cfg) {
            for (int a = 0; a < 9; ++a) {
                for (int b = 0; b < 9; ++b) {
                    if (a == b) continue;
                    Iv pq = iv::mul_nn(pv[a], qv[b]);
                    const Iv* ws = W.data() + static_cast<size_t>(a * 9 + b) * nc;
                    for (size_t c = 0; c < nc; ++c) (*W_cfg)[c] += iv::mul_nn(ws[c], pq);
                }
            }
        }
    }
};

// Untrusted Jacobi-PCG for symmetric M-matrix (diag(dg) - A) v = rhs, then certified by certify_barta.
bool solve_and_certify_barta(
    int m, const std::vector<double>& dg_lo,
    const std::vector<int32_t>& a_ptr, const std::vector<int32_t>& a_idx,
    const std::vector<double>& a_hi, const std::vector<double>& rhs,
    std::vector<double>& d_lo_out, int& worst_idx
) {
    worst_idx = -1;
    if (m == 0) { d_lo_out.clear(); return true; }
    for (int i = 0; i < m; ++i) {
        if (!iv::is_fin(dg_lo[i]) || !(dg_lo[i] > 0x1p-400) || !(dg_lo[i] < 0x1p400)) { worst_idx = i; return false; }
    }
    const size_t mm = static_cast<size_t>(m);
    std::vector<double> invd(mm), v(mm, 0.0), r(mm), z(mm), p(mm), ap(mm);
    double rz = 0.0, r0n = 0.0;
    for (int i = 0; i < m; ++i) {
        invd[i] = 1.0 / dg_lo[i];
        r[i] = rhs[i];
        z[i] = invd[i] * r[i];
        p[i] = z[i];
        rz += r[i] * z[i];
    }
    r0n = rz;
    for (int it = 0; it < 2000; ++it) {
        if (!(rz > 0.0) || !iv::is_fin(rz) || rz <= r0n * 0x1p-60) break;
        double pap = 0.0;
        for (int i = 0; i < m; ++i) {
            double s = dg_lo[i] * p[i];
            for (int32_t q = a_ptr[i]; q < a_ptr[i + 1]; ++q) s -= a_hi[q] * p[a_idx[q]];
            ap[i] = s;
            pap += p[i] * s;
        }
        if (!(pap > 0x1p-400) || !iv::is_fin(pap) || !(rz < 0x1p400) || pap <= rz * 0x1p-200) break;
        double al = rz / pap;
        double rzn = 0.0;
        for (int i = 0; i < m; ++i) {
            v[i] += al * p[i];
            r[i] -= al * ap[i];
            z[i] = invd[i] * r[i];
            rzn += r[i] * z[i];
        }
        if (!(rzn > 0.0) || !iv::is_fin(rzn) || !(rzn < 0x1p400) || rz <= rzn * 0x1p-200) break;
        double bt = rzn / rz;
        for (int i = 0; i < m; ++i) p[i] = z[i] + bt * p[i];
        rz = rzn;
    }
    if (cert::certify_barta(m, dg_lo, a_ptr, a_idx, a_hi, v, d_lo_out)) return true;
    // Fallback: positive Gauss-Seidel / Jacobi (also picks worst config for promotion if not an M-matrix)
    std::vector<double> u(mm), un(mm);
    for (int i = 0; i < m; ++i) u[i] = invd[i] * rhs[i];
    for (int it = 0; it < 400; ++it) {
        double mx = 0.0;
        for (int i = 0; i < m; ++i) {
            double s = rhs[i];
            for (int32_t q = a_ptr[i]; q < a_ptr[i + 1]; ++q) s += a_hi[q] * u[a_idx[q]];
            double nv = s * invd[i];
            if (!iv::is_fin(nv)) { nv = 1.0; }
            un[i] = nv;
            if (nv > mx) mx = nv;
        }
        if (mx > 0x1p40) {
            double sc = 1.0 / mx;
            for (int i = 0; i < m; ++i) un[i] *= sc;
        }
        u.swap(un);
    }
    if (cert::certify_barta(m, dg_lo, a_ptr, a_idx, a_hi, u, d_lo_out)) return true;
    // Pick config with largest D-weighted Perron component (u[i]^2 * dg_lo[i]) for promotion.
    double best_w = -1.0;
    for (int i = 0; i < m; ++i) {
        double off = 0.0;
        for (int32_t q = a_ptr[i]; q < a_ptr[i + 1]; ++q) off += a_hi[q] * u[a_idx[q]];
        double def = off - dg_lo[i] * u[i];
        double sc = (u[i] > 0.0 && def > 0.0 && u[i] < 0x1p100) ? (u[i] * def) : 0.0;
        if (sc > best_w) { best_w = sc; worst_idx = i; }
    }
    if (worst_idx < 0 || best_w <= 0.0) {
        double wr = 0x1p100;
        for (int i = 0; i < m; ++i) {
            double off = 0.0;
            for (int32_t q = a_ptr[i]; q < a_ptr[i + 1]; ++q) off += a_hi[q] * u[a_idx[q]];
            double du = (u[i] > 0x1p-300 && u[i] < 0x1p300) ? (dg_lo[i] * u[i]) : 0.0;
            double rat = (du > 0x1p-400 && iv::is_fin(off) && off < 0x1p400) ? ((du - off) / du) : -1.0;
            if (rat < wr) { wr = rat; worst_idx = i; }
        }
    }
    if (worst_idx < 0) worst_idx = 0;
    return false;
}

// Certified upper bound on ||sum_e w_e P_e^{sing}|| on the singlons of sing_mask (w_e[e] >= 0).
// By SU(2) invariance, it suffices to bound M = sum_e w_e P_e^{sing} on the S_z sector with
// k = (n + 1) / 2 up-spins (dim <= C(7, 4) = 35 for n <= 7), certifying lam*I - M > 0 via Barta.
double psing_norm_up(int sing_mask, const double w_e[12]) {
    int pos[9], n = 0;
    for (int u = 0; u < 9; ++u) {
        if ((sing_mask >> u) & 1) pos[u] = n++;
        else pos[u] = -1;
    }
    double sw = 0.0;
    int ne = 0, ea[12], eb[12];
    double hw[12];
    for (int e = 0; e < 12; ++e) {
        int ia = pos[EA[e]], ib = pos[EB[e]];
        if (ia >= 0 && ib >= 0 && w_e[e] > 0.0) {
            sw = iv::add_up(sw, w_e[e]);
            ea[ne] = ia; eb[ne] = ib; hw[ne] = iv::mul_up(0.5, w_e[e]);
            ++ne;
        }
    }
    if (ne <= 1 || n <= 2 || n > 7 || !iv::is_fin(sw) || !(sw > 0x1p-300) || !(sw < 0x1p300))
        return sw;
    const int k = (n + 1) / 2;
    int sts[35], sm[128], m = 0;
    for (int s = 0; s < (1 << n); ++s) {
        if (popcnt(s) == k) { sm[s] = m; sts[m++] = s; }
        else sm[s] = -1;
    }
    std::vector<double> md(static_cast<size_t>(m), 0.0), aval;
    std::vector<int32_t> aptr(static_cast<size_t>(m) + 1, 0), aidx;
    for (int i = 0; i < m; ++i) {
        int s = sts[i];
        double di = 0.0;
        for (int t = 0; t < ne; ++t) {
            int ia = ea[t], ib = eb[t];
            if (((s >> ia) & 1) != ((s >> ib) & 1)) {
                di = iv::add_up(di, hw[t]);
                aidx.push_back(sm[s ^ (1 << ia) ^ (1 << ib)]);
                aval.push_back(hw[t]);
            }
        }
        md[i] = di;
        aptr[i + 1] = static_cast<int32_t>(aidx.size());
    }
    // Untrusted power iteration on |M| + 0.5*sw*I to estimate spectral radius rho.
    double v[35], vn[35];
    for (int i = 0; i < m; ++i) v[i] = 1.0;
    const double sh = 0.5 * sw;
    for (int it = 0; it < 28; ++it) {
        double mx = 0.0;
        for (int i = 0; i < m; ++i) {
            double s = (md[i] + sh) * v[i];
            for (int32_t q = aptr[i]; q < aptr[i + 1]; ++q) s += aval[q] * v[aidx[q]];
            vn[i] = s;
            if (s > mx) mx = s;
        }
        if (!(mx > 0x1p-350) || !iv::is_fin(mx)) return sw;
        double inv = 1.0 / mx;
        for (int i = 0; i < m; ++i) v[i] = vn[i] * inv;
    }
    double num = 0.0, den = 0.0;
    for (int i = 0; i < m; ++i) {
        double s = md[i] * v[i];
        for (int32_t q = aptr[i]; q < aptr[i + 1]; ++q) s += aval[q] * v[aidx[q]];
        num += v[i] * s;
        den += v[i] * v[i];
    }
    if (!(den > 0.0) || !(num > 0.0) || !iv::is_fin(num)) return sw;
    double rho = num / den;
    static constexpr double BUMPS[4] = {0x1.01p0, 0x1.04p0, 0x1.1p0, 0x1.4p0}; // 1+1/256, 1+1/64, 1+1/16, 1.25
    std::vector<double> dg(static_cast<size_t>(m)), rhs(static_cast<size_t>(m), sw), dlo;
    int wi = -1;
    for (double bp : BUMPS) {
        double lam = iv::mul_up(rho, bp);
        if (!(lam < sw)) break;
        bool pos_d = true;
        for (int i = 0; i < m; ++i) {
            dg[i] = iv::sub_dn(lam, md[i]);
            if (!(dg[i] > 0.0)) { pos_d = false; break; }
        }
        if (pos_d && solve_and_certify_barta(m, dg, aptr, aidx, aval, rhs, dlo, wi))
            return lam;
    }
    return sw;
}

inline bool cfg_has_b(const CfgTable& CT, int ci, int bmask) noexcept {
    return bmask != 0 && ((CT.dm[ci] | CT.hm[ci]) & bmask) != 0;
}

// Compute certified Barta lower bound deff_out[k] on charge layer r restricted to
// configs avoiding blocked-site bitmask bmask (diagonal keeps ALL 12 edges of C,
// off-diagonal drops hops entering bmask, matching the principal submatrix P_B Q P_B).
bool barta_layer(const CfgTable& CT, int r, const std::vector<Iv>& D_ann,
                 const std::vector<Iv>& C_hop, const std::vector<Iv>& C_tp,
                 std::vector<int>& idxs_out,
                 std::vector<double>& deff_out, std::vector<double>& dg_out,
                 double rhs_eps = 0x1p-20, int bmask = 0) {
    idxs_out.clear();
    for (int ci : CT.by_r[r]) {
        if (!cfg_has_b(CT, ci, bmask)) idxs_out.push_back(ci);
    }
    const int m = static_cast<int>(idxs_out.size());
    std::vector<int> loc(static_cast<size_t>(CT.ncfg), -1);
    for (int k = 0; k < m; ++k) loc[idxs_out[k]] = k;
    dg_out.resize(m);
    std::vector<double> rhs(m);
    std::vector<int32_t> ptr(m + 1, 0), idx;
    std::vector<double> val;
    for (int k = 0; k < m; ++k) {
        int ci = idxs_out[k];
        if (!D_ann[ci].valid()) return false;
        double dl = D_ann[ci].lo;
        double ts = 0.0;
        for (int e = 0; e < 12; ++e) {
            int cj = CT.hop_nb[ci * 12 + e];
            if (cj >= 0) {
                const Iv& ch = C_hop[imin(ci, cj) * 12 + e];
                if (!ch.valid()) return false;
                dl = iv::add_dn(dl, ch.lo);
                if (loc[cj] >= 0) {
                    double mg = ch.mag();
                    if (mg > 0.0) { idx.push_back(loc[cj]); val.push_back(mg); }
                }
            }
            if (CT.tp_lo[ci * 12 + e] >= 0) {
                const Iv& ct = C_tp[ci * 12 + e];
                if (!ct.valid()) return false;
                ts = iv::add_up(ts, ct.mag());
            }
        }
        dg_out[k] = dl;
        rhs[k] = ts + rhs_eps * (dl > 0.0 ? dl : 1.0);
        ptr[k + 1] = static_cast<int32_t>(idx.size());
    }
    int wi = -1;
    return solve_and_certify_barta(m, dg_out, ptr, idx, val, rhs, deff_out, wi);
}

// Fold a single charge layer r down onto r - 2 via certified Barta + operator AM-GM +
// certified singlet-projector norm ||sum_e pen_e P_e^{sing}|| (since T_e^d T_e = 2 P_e^{sing}).
// If d_keep_out != nullptr, retains 1/64 of deff in (*d_keep_out)[ci] and uses 63/64 for folding.
constexpr double KEEP_FRAC = 0x1p-6;  // 1/64
constexpr double USE_FRAC = 0x3fp-6;  // 63/64
static_assert(KEEP_FRAC + USE_FRAC == 1.0, "exact dyadic split");

bool fold_layer(const CfgTable& CT, int r, std::vector<Iv>& D_ann,
                const std::vector<Iv>& C_hop, const std::vector<Iv>& C_tp,
                double& min_rat_out, int bmask = 0,
                std::vector<double>* d_keep_out = nullptr, double rhs_eps = 0x1p-20) {
    std::vector<int> idxs;
    std::vector<double> deff, dg_lo;
    if (!barta_layer(CT, r, D_ann, C_hop, C_tp, idxs, deff, dg_lo, rhs_eps, bmask)) return false;
    const int m = static_cast<int>(idxs.size());
    if (m == 0) return true;
    const int full = 511 ^ bmask;
    std::vector<double> pen_e(static_cast<size_t>(CT.ncfg) * 12, 0.0);
    for (int k = 0; k < m; ++k) {
        int ci = idxs[k];
        double du = deff[k];
        if (d_keep_out) {
            (*d_keep_out)[ci] = iv::mul_dn(deff[k], KEEP_FRAC);
            du = iv::mul_dn(deff[k], USE_FRAC);
            if (!(du > 0.0) || !((*d_keep_out)[ci] > 0.0)) return false;
        }
        double ts = 0.0;
        for (int e = 0; e < 12; ++e)
            if (CT.tp_lo[ci * 12 + e] >= 0) ts = iv::add_up(ts, C_tp[ci * 12 + e].mag());
        if (ts > 0.0) {
            double rt = iv::div_dn(deff[k], dg_lo[k]);
            if (rt < min_rat_out) min_rat_out = rt;
            for (int e = 0; e < 12; ++e) {
                int clo = CT.tp_lo[ci * 12 + e];
                if (clo < 0) continue;
                double cm = C_tp[ci * 12 + e].mag();
                if (cm <= 0.0) continue;
                double pen = iv::div_up(iv::mul_up(2.0, iv::mul_up(cm, ts)), du);
                if (!iv::is_fin(pen)) return false;
                pen_e[clo * 12 + e] = iv::add_up(pen_e[clo * 12 + e], pen);
            }
        }
    }
    for (int clo : CT.by_r[r - 2]) {
        if (cfg_has_b(CT, clo, bmask)) continue;
        double hp = psing_norm_up(full ^ (CT.dm[clo] | CT.hm[clo]), &pen_e[clo * 12]);
        if (!iv::is_fin(hp)) return false;
        if (hp > 0.0) {
            D_ann[clo] -= Iv(hp, hp);
            if (!D_ann[clo].valid()) return false;
        }
    }
    return true;
}

inline int sgn_hop_i(int s, int x, int y) noexcept {
    int lo = imin(x, y), hi = imax(x, y);
    int mask = ((1 << hi) - 1) ^ ((1 << (lo + 1)) - 1);
    return (popcnt(s & mask) & 1) ? -1 : 1;
}

// Precomputed Fock template on C \ B (bmask in [0, 510], ns = 9 - popcnt(bmask)).
// When Nu == Nd and rm < ns, par in {+1, -1} uses exact spin-flip parity on su < sd.
struct FockTpl {
    bool built = false;
    int dim = 0, r_max = 0, par = 0, bmask = 0;
    std::vector<int32_t> st_cid;
    std::vector<int32_t> ptr, idx, slot; // slot: [0, ncfg*12) hop, [ncfg*12, 2*ncfg*12) tp
    std::vector<int8_t> sgn;             // sign of -Off (i.e. Q = diag(d) + sum sgn * both[slot])

    bool build(const CfgTable& CT, int rm, int Nu, int parity, int bm = 0) {
        if (built) return true;
        if (bm < 0 || bm >= 511) return false;
        r_max = rm; par = parity; bmask = bm;
        const int ns = 9 - popcnt(bm);
        const int full = 511 ^ bm;
        const int Nd = ns + CT.q_sec - Nu;
        if (par != 0 && (Nu != Nd || rm >= ns)) return false;
        std::vector<int> sus, sds;
        std::vector<int32_t> sm(512 * 512, -1);
        for (int su = 0; su < 512; ++su) {
            if ((su & ~full) != 0 || popcnt(su) != Nu) continue;
            for (int sd = 0; sd < 512; ++sd) {
                if ((sd & ~full) != 0 || popcnt(sd) != Nd) continue;
                if (par != 0 && !(su < sd)) continue;
                int d = su & sd, h = full ^ (su | sd);
                if (popcnt(d) + popcnt(h) > rm) continue;
                int id = static_cast<int>(sus.size());
                sus.push_back(su); sds.push_back(sd);
                st_cid.push_back(CT.cid[(d << 9) | h]);
                sm[(su << 9) | sd] = id;
            }
        }
        dim = static_cast<int>(sus.size());
        const int32_t nh = CT.ncfg * 12;
        struct Edge { int32_t c; int32_t sl; int8_t sg; };
        std::vector<Edge> row;
        ptr.assign(static_cast<size_t>(dim) + 1, 0);
        for (int k = 0; k < dim; ++k) {
            row.clear();
            int su = sus[k], sd = sds[k], c1 = st_cid[k], nd1 = popcnt(CT.dm[c1]);
            for (int e = 0; e < 12; ++e) {
                int a = EA[e], b = EB[e];
                if (((bm >> a) & 1) || ((bm >> b) & 1)) continue;
                for (int dir = 0; dir < 2; ++dir) {
                    int x = dir ? b : a, y = dir ? a : b;
                    for (int sp = 0; sp < 2; ++sp) {
                        int s = sp ? sd : su;
                        if (!((s >> y) & 1) || ((s >> x) & 1)) continue;
                        int s_new = (s ^ (1 << y)) | (1 << x);
                        int nsu = sp ? su : s_new, nsd = sp ? s_new : sd;
                        int ps = 1;
                        if (par != 0) {
                            if (nsu == nsd) continue; // only possible at r = ns > rm
                            if (nsu > nsd) { std::swap(nsu, nsd); ps = par; }
                        }
                        int32_t r = sm[(nsu << 9) | nsd];
                        if (r < 0) continue;
                        int c2 = st_cid[r], nd2 = popcnt(CT.dm[c2]);
                        int32_t sl = (nd1 == nd2) ? (imin(c1, c2) * 12 + e)
                                                  : (nh + ((nd2 > nd1) ? c2 : c1) * 12 + e);
                        // Q = diag(d) - Off, so store -sgn_hop * ps.
                        int8_t sg = static_cast<int8_t>(-sgn_hop_i(s, x, y) * ps);
                        row.push_back({r, sl, sg});
                    }
                }
            }
            std::sort(row.begin(), row.end(), [](const Edge& u, const Edge& v) { return u.c < v.c; });
            for (size_t i = 0; i < row.size(); ++i) {
                if (row[i].c == k) return false;
                if (i > 0 && row[i].c == row[i-1].c) return false;
                idx.push_back(row[i].c); slot.push_back(row[i].sl); sgn.push_back(row[i].sg);
            }
            ptr[k + 1] = static_cast<int32_t>(idx.size());
        }
        // Verify exact structural and sign symmetry of the sorted CSR template.
        for (int k = 0; k < dim; ++k) {
            for (int32_t p = ptr[k]; p < ptr[k + 1]; ++p) {
                int32_t r = idx[p];
                auto it = std::lower_bound(idx.begin() + ptr[r], idx.begin() + ptr[r + 1], k);
                if (it == idx.begin() + ptr[r + 1] || *it != k) return false;
                size_t q = static_cast<size_t>(it - idx.begin());
                if (slot[q] != slot[p] || sgn[q] != sgn[p]) return false;
            }
        }
        built = true;
        return true;
    }
};

// Certify Q > 0 on one FockTpl given D_ann (already including Barta penalties from r > rm).
// Optional (D_alt, Ch_alt, alt_ok) tests a second r == qs block (sharing identical r > qs and
// T_+) in the same Schur solve; if Q_alt > 0, returns true with *alt_ok = true.
bool certify_fock(const CfgTable& CT, const FockTpl& F, const Model& M,
                  const std::vector<Iv>& D_ann, const std::vector<Iv>& C_hop,
                  const std::vector<Iv>& C_tp,
                  double& marg_out, double& err_out, int& n0_out, int& n1_out, int& pit_out,
                  const std::vector<Iv>* D_alt = nullptr,
                  const std::vector<Iv>* Ch_alt = nullptr,
                  bool* alt_ok = nullptr) {
    if (alt_ok) *alt_ok = false;
    const bool has_alt = (D_alt != nullptr && Ch_alt != nullptr);
    const int qs = CT.q_sec, rm = F.r_max, bb = F.bmask;
    const int full = 511 ^ bb;
    const int32_t nh = CT.ncfg * 12;
    // Full config diagonal (including ALL 12 C_hop edges, even those into bb) for r <= rm.
    std::vector<Iv> d_cfg(static_cast<size_t>(CT.ncfg), Iv(0.0));
    std::vector<uint8_t> is_q0(static_cast<size_t>(CT.ncfg), 0);
    for (int r = qs; r <= rm; r += 2) {
        for (int ci : CT.by_r[r]) {
            if (cfg_has_b(CT, ci, bb)) continue;
            Iv dc = D_ann[ci];
            for (int e = 0; e < 12; ++e) {
                int cj = CT.hop_nb[ci * 12 + e];
                if (cj >= 0) dc += C_hop[imin(ci, cj) * 12 + e];
            }
            if (!dc.valid() || !(dc.lo > 0.0)) return false;
            d_cfg[ci] = dc;
            if (r == qs) is_q0[ci] = 1;
        }
    }
    // Certify Q11 >= diag(d1_cfg) > 0, auto-promoting up to 40 r_lo configs into Q00 if needed.
    std::vector<double> d1_cfg(static_cast<size_t>(CT.ncfg), 0.0);
    std::vector<int> loc(static_cast<size_t>(CT.ncfg), -1);
    bool b_ok = false;
    if (rm == qs + 4 || rm == qs + 6) {
        // Multi-layer Barta with certified P_sing norm: keep 1/64 of each upper layer's
        // deff in d1_cfg and use 63/64 to absorb T_+ onto the layer below.
        std::vector<Iv> D_work;
        std::vector<int> ihi;
        std::vector<double> deff_hi, dg_hi;
        bool hi_ok = false;
        const double eps_try[2] = {
            (qs == 0) ? 0x1p-10 : 0x1p-3,
            (qs == 0) ? 0x1p-3 : 0x1p-10,
        };
        for (double reps : eps_try) {
            const std::vector<Iv>* D_hi_ptr = &D_ann;
            bool top_ok = true;
            if (rm == qs + 6) {
                D_work = D_ann;
                double dummy_br = 1.0;
                top_ok = fold_layer(CT, qs + 6, D_work, C_hop, C_tp, dummy_br, bb, &d1_cfg, reps);
                D_hi_ptr = &D_work;
            }
            if (top_ok && barta_layer(CT, qs + 4, *D_hi_ptr, C_hop, C_tp, ihi, deff_hi, dg_hi, reps, bb)) {
                hi_ok = true;
                break;
            }
        }
        if (hi_ok) {
            std::vector<int> ilo;
            for (int ci : CT.by_r[qs + 2]) if (!cfg_has_b(CT, ci, bb)) ilo.push_back(ci);
            const int mh = static_cast<int>(ihi.size());
            std::vector<double> d_use(mh), d_keep(mh);
            bool dk_ok = true;
            for (int k = 0; k < mh; ++k) {
                d_keep[k] = iv::mul_dn(deff_hi[k], KEEP_FRAC);
                d_use[k] = iv::mul_dn(deff_hi[k], USE_FRAC);
                if (!(d_keep[k] > 0.0) || !(d_use[k] > 0.0)) { dk_ok = false; break; }
            }
            std::vector<double> pen_e(static_cast<size_t>(CT.ncfg) * 12, 0.0);
            for (int prom = 0; dk_ok && prom <= 40; ++prom) {
                std::vector<int> q1l;
                for (int ci : ilo) {
                    if (!is_q0[ci]) { loc[ci] = static_cast<int>(q1l.size()); q1l.push_back(ci); }
                    else loc[ci] = -1;
                    for (int e = 0; e < 12; ++e) pen_e[ci * 12 + e] = 0.0;
                }
                bool fin_ok = true;
                for (int k = 0; k < mh; ++k) {
                    int ci = ihi[k];
                    double ts = 0.0;
                    for (int e = 0; e < 12; ++e) {
                        int clo = CT.tp_lo[ci * 12 + e];
                        if (clo >= 0 && !is_q0[clo]) ts = iv::add_up(ts, C_tp[ci * 12 + e].mag());
                    }
                    if (ts <= 0.0) continue;
                    for (int e = 0; e < 12; ++e) {
                        int clo = CT.tp_lo[ci * 12 + e];
                        if (clo < 0 || is_q0[clo]) continue;
                        double cm = C_tp[ci * 12 + e].mag();
                        if (cm <= 0.0) continue;
                        double pen = iv::div_up(iv::mul_up(2.0, iv::mul_up(cm, ts)), d_use[k]);
                        if (!iv::is_fin(pen)) { fin_ok = false; break; }
                        pen_e[clo * 12 + e] = iv::add_up(pen_e[clo * 12 + e], pen);
                    }
                    if (!fin_ok) break;
                }
                if (!fin_ok) break;
                int ml = static_cast<int>(q1l.size());
                std::vector<double> dg_lo(ml), rhs(ml);
                std::vector<int32_t> ap(ml + 1, 0), ai;
                std::vector<double> av;
                for (int k = 0; k < ml; ++k) {
                    int ci = q1l[k];
                    double hp = psing_norm_up(full ^ (CT.dm[ci] | CT.hm[ci]), &pen_e[ci * 12]);
                    dg_lo[k] = iv::sub_dn(d_cfg[ci].lo, hp);
                    rhs[k] = (dg_lo[k] > 0.0) ? dg_lo[k] : 1.0;
                    for (int e = 0; e < 12; ++e) {
                        int cj = CT.hop_nb[ci * 12 + e];
                        if (cj >= 0 && loc[cj] >= 0) {
                            double mg = C_hop[imin(ci, cj) * 12 + e].mag();
                            if (mg > 0.0) { ai.push_back(loc[cj]); av.push_back(mg); }
                        }
                    }
                    ap[k + 1] = static_cast<int32_t>(ai.size());
                }
                std::vector<double> dlo;
                int wi = -1;
                if (solve_and_certify_barta(ml, dg_lo, ap, ai, av, rhs, dlo, wi)) {
                    for (int k = 0; k < ml; ++k) d1_cfg[q1l[k]] = dlo[k];
                    for (int k = 0; k < mh; ++k) d1_cfg[ihi[k]] = d_keep[k];
                    b_ok = true;
                    break;
                }
                if (wi < 0 || wi >= ml) break;
                is_q0[q1l[wi]] = 1;
            }
            if (!b_ok) {
                for (int ci : ilo) is_q0[ci] = 0;
            }
        }
    }
    // Fallback (and rm == qs + 2): joint Barta on Q11 configs, auto-promoting up to 48 configs.
    for (int prom = 0; !b_ok && prom <= 48; ++prom) {
        std::vector<int> q1c;
        for (int r = qs + 2; r <= rm; r += 2)
            for (int ci : CT.by_r[r]) {
                if (!cfg_has_b(CT, ci, bb) && !is_q0[ci]) {
                    loc[ci] = static_cast<int>(q1c.size()); q1c.push_back(ci);
                } else loc[ci] = -1;
            }
        int m = static_cast<int>(q1c.size());
        std::vector<double> dg_lo(m), rhs(m);
        std::vector<std::vector<std::pair<int32_t, double>>> adj(m);
        for (int k = 0; k < m; ++k) {
            int ci = q1c[k];
            dg_lo[k] = d_cfg[ci].lo;
            double rh = dg_lo[k];
            for (int e = 0; e < 12; ++e) {
                int cj = CT.hop_nb[ci * 12 + e];
                if (cj >= 0 && loc[cj] >= 0) {
                    double mg = C_hop[imin(ci, cj) * 12 + e].mag();
                    if (mg > 0.0) adj[k].push_back({loc[cj], mg});
                }
                int clo = CT.tp_lo[ci * 12 + e];
                if (clo >= 0) {
                    double cm = C_tp[ci * 12 + e].mag();
                    if (cm > 0.0) {
                        if (is_q0[clo]) rh += cm;
                        else if (loc[clo] >= 0) {
                            double mg = iv::mul_up(M.sqrt2_up, cm);
                            adj[k].push_back({loc[clo], mg});
                            adj[loc[clo]].push_back({k, mg});
                        }
                    }
                }
            }
            rhs[k] = rh;
        }
        std::vector<int32_t> ap(m + 1, 0), ai;
        std::vector<double> av;
        for (int k = 0; k < m; ++k) {
            for (const auto& pr : adj[k]) { ai.push_back(pr.first); av.push_back(pr.second); }
            ap[k + 1] = static_cast<int32_t>(ai.size());
        }
        std::vector<double> dlo;
        int wi = -1;
        if (solve_and_certify_barta(m, dg_lo, ap, ai, av, rhs, dlo, wi)) {
            for (int k = 0; k < m; ++k) d1_cfg[q1c[k]] = dlo[k];
            b_ok = true;
            break;
        }
        if (wi < 0 || wi >= m) return false;
        is_q0[q1c[wi]] = 1;
    }
    if (!b_ok) return false;

    // Partition Fock states into Q00 and Q11.
    std::vector<int32_t> map0(F.dim, -1), map1(F.dim, -1);
    std::vector<int32_t> s0_list, s1_list;
    for (int k = 0; k < F.dim; ++k) {
        if (is_q0[F.st_cid[k]]) { map0[k] = static_cast<int32_t>(s0_list.size()); s0_list.push_back(k); }
        else { map1[k] = static_cast<int32_t>(s1_list.size()); s1_list.push_back(k); }
    }
    const int n0 = static_cast<int>(s0_list.size());
    const int n1 = static_cast<int>(s1_list.size());
    if (n0 > 1800) return false;
    auto get_val = [&](int32_t sl, int8_t sg) -> Iv {
        const Iv& v = (sl < nh) ? C_hop[sl] : C_tp[sl - nh];
        return (sg > 0) ? v : -v;
    };
    std::vector<Iv> Q00(static_cast<size_t>(n0) * n0, Iv(0.0));
    std::vector<Iv> Q00_alt;
    if (has_alt) Q00_alt.assign(static_cast<size_t>(n0) * n0, Iv(0.0));
    auto is_r_qs = [&](int ci) -> bool { return popcnt(CT.dm[ci] | CT.hm[ci]) == qs; };
    std::vector<int32_t> t_ptr(n0 + 1, 0), t_idx;
    std::vector<Iv> t_val;
    for (int j = 0; j < n0; ++j) {
        int k = s0_list[j];
        int cj = F.st_cid[k];
        bool j_qs = has_alt && is_r_qs(cj);
        Q00[static_cast<size_t>(j) * n0 + j] = d_cfg[cj];
        if (has_alt) {
            if (j_qs) {
                Iv da = (*D_alt)[cj];
                for (int e = 0; e < 12; ++e) {
                    int cn = CT.hop_nb[cj * 12 + e];
                    if (cn >= 0) da += (*Ch_alt)[imin(cj, cn) * 12 + e];
                }
                if (!da.valid()) return false;
                Q00_alt[static_cast<size_t>(j) * n0 + j] = da;
            } else {
                Q00_alt[static_cast<size_t>(j) * n0 + j] = d_cfg[cj];
            }
        }
        for (int32_t p = F.ptr[k]; p < F.ptr[k + 1]; ++p) {
            int r = F.idx[p];
            int32_t sl = F.slot[p];
            int8_t sg = F.sgn[p];
            Iv v = get_val(sl, sg);
            if (map0[r] >= 0) {
                size_t pos = static_cast<size_t>(map0[r]) * n0 + j;
                if (v.lo != 0.0 || v.hi != 0.0) Q00[pos] = v;
                if (has_alt) {
                    if (j_qs && sl < nh) {
                        const Iv& va = (*Ch_alt)[sl];
                        if (va.lo != 0.0 || va.hi != 0.0) Q00_alt[pos] = (sg > 0) ? va : -va;
                    } else if (v.lo != 0.0 || v.hi != 0.0) {
                        Q00_alt[pos] = v;
                    }
                }
            } else if (v.lo != 0.0 || v.hi != 0.0) {
                t_idx.push_back(map1[r]); t_val.push_back(v);
            }
        }
        t_ptr[j + 1] = static_cast<int32_t>(t_idx.size());
    }
    std::vector<Iv> q11_d(n1);
    std::vector<double> d1_lo(n1);
    std::vector<int32_t> q_ptr(n1 + 1, 0), q_idx;
    std::vector<Iv> q_val;
    for (int i = 0; i < n1; ++i) {
        int k = s1_list[i];
        q11_d[i] = d_cfg[F.st_cid[k]];
        d1_lo[i] = d1_cfg[F.st_cid[k]];
        for (int32_t p = F.ptr[k]; p < F.ptr[k + 1]; ++p) {
            int r = F.idx[p];
            if (map1[r] < 0) continue;
            Iv v = get_val(F.slot[p], F.sgn[p]);
            if (v.lo == 0.0 && v.hi == 0.0) continue;
            q_idx.push_back(map1[r]); q_val.push_back(v);
        }
        q_ptr[i + 1] = static_cast<int32_t>(q_idx.size());
    }
    n0_out = n0; n1_out = n1;
    // Adaptive PCG tolerance with within-block Y warm-start, retrying only if residual could matter.
    bool rw = false;
    std::vector<double> y_store;
    const double rtol0 = (bb != 0) ? (has_alt ? 0x1p-26 : 0x1p-20) : ((qs == 0) ? 0x1p-32 : 0x1p-28);
    const double rtol1 = (bb != 0) ? 0x1p-36 : ((qs == 0) ? 0x1p-44 : 0x1p-40);
    const double rtol2 = (bb != 0) ? 0x1p-54 : 0x1p-60;
    const std::vector<Iv>* qalt = has_alt ? &Q00_alt : nullptr;
    int p0 = 0, p1 = 0, p2 = 0;
    if (cert::certify_schur_spd(n0, n1, Q00, t_ptr, t_idx, t_val, q11_d, q_ptr, q_idx, q_val,
                                d1_lo, rtol0, 120, marg_out, err_out, p0, &rw, &y_store, qalt, alt_ok)) {
        pit_out = p0;
        return true;
    }
    if (!rw) return false;
    if (cert::certify_schur_spd(n0, n1, Q00, t_ptr, t_idx, t_val, q11_d, q_ptr, q_idx, q_val,
                                d1_lo, rtol1, 250, marg_out, err_out, p1, &rw, &y_store, qalt, alt_ok)) {
        pit_out = p0 + p1;
        return true;
    }
    if (!rw) return false;
    bool ok2 = cert::certify_schur_spd(n0, n1, Q00, t_ptr, t_idx, t_val, q11_d, q_ptr, q_idx, q_val,
                                       d1_lo, rtol2, 600, marg_out, err_out, p2, nullptr, &y_store, qalt, alt_ok);
    pit_out = p0 + p1 + p2;
    return ok2;
}

__attribute__((noinline)) int run_selftest() {
    if (!iv::check_fenv_clean()) return 1;
    // 1. Dense SPD + negative test
    std::vector<Iv> A = {Iv(2.0), Iv(-1.0), Iv(-1.0), Iv(2.0)};
    double m = 0.0, tau = 0.0;
    if (!cert::certify_dense_spd(2, A, m, tau) || !(m > 0.0)) return 1;
    std::vector<Iv> B = {Iv(1.0), Iv(1.0), Iv(1.0), Iv(1.0)};
    if (cert::certify_dense_spd(2, B, m, tau)) return 1;
    if (cert::certify_dense_spd(-1, A, m, tau)) return 1;
    // 2. Schur SPD: [[2, 1], [1, 1]] > 0, [[1, 1], [1, 1]] not > 0
    std::vector<Iv> q00 = {Iv(2.0)}, tv = {Iv(1.0)}, q11d = {Iv(1.0)}, qv;
    std::vector<int32_t> tp = {0, 1}, ti = {0}, qp = {0, 0}, qi;
    std::vector<double> d1 = {1.0};
    double ms = 0.0, es = 0.0; int pit = 0;
    if (!cert::certify_schur_spd(1, 1, q00, tp, ti, tv, q11d, qp, qi, qv, d1, 0x1p-40, 20, ms, es, pit)) return 1;
    q00[0] = Iv(1.0);
    double ms2 = 0.0, es2 = 0.0;
    if (cert::certify_schur_spd(1, 1, q00, tp, ti, tv, q11d, qp, qi, qv, d1, 0x1p-40, 20, ms2, es2, pit)) return 1;
    // 3. Barta: [[2, -1], [-1, 2]] with v = [1, 1] -> d_lo = [1, 1]
    std::vector<double> dg = {2.0, 2.0}, ah = {1.0, 1.0}, vv = {1.0, 1.0}, dlo;
    std::vector<int32_t> ap = {0, 1, 2}, ai = {1, 0};
    if (!cert::certify_barta(2, dg, ap, ai, ah, vv, dlo) || dlo[0] != 1.0 || dlo[1] != 1.0) return 1;
    Iv r13 = iv::rat(1, 3);
    {
        volatile double s0 = r13.lo, s1 = r13.hi, s2 = ms, s3 = es;
        (void)s0; (void)s1; (void)s2; (void)s3;
    }
    if (!iv::check_fenv_clean()) return 1;
    std::printf("SELFTEST OK %016llx %016llx %016llx %016llx\n",
                static_cast<unsigned long long>(dbl_bits(r13.lo)),
                static_cast<unsigned long long>(dbl_bits(r13.hi)),
                static_cast<unsigned long long>(dbl_bits(ms)),
                static_cast<unsigned long long>(dbl_bits(es)));
    return 0;
}

__attribute__((noinline)) int run_worker(int mode, bool use_cache) {
    // mode: 0 = certify, 1 = barta-only (prints r_stop penalties in hex), 2 = dump-box (first box)
    if (!iv::check_fenv_clean()) return 1;
    char hdr[64];
    if (!read_tok(hdr, sizeof(hdr)) || std::strcmp(hdr, "MOTT_V3") != 0) return 1;
    int64_t z_den, h_shift, n_boxes;
    if (!read_i53(z_den) || !read_i53(h_shift) || !read_i53(n_boxes)) return 1;
    if (z_den <= 0 || h_shift < 0 || h_shift > 200 || n_boxes < 0 || n_boxes > 100000) return 1;

    Model M{};
    if (!M.init_consts()) return 1;
    if (!read_iv_scaled(static_cast<int>(h_shift), M.cv_e)) return 1;
    if (!read_iv_scaled(static_cast<int>(h_shift), M.v_path)) return 1;
    for (int k = 0; k < 5; ++k)
        if (!read_iv_scaled(static_cast<int>(h_shift), M.h_in[k])) return 1;
    // Two-level blocked-hop boost parameters: 0 <= theta_0 <= theta <= 1, d2 >= 0,
    // and (when theta_0 > 0) dv2_cap >= 0, lam_cap >= theta_0 (both 0 when theta_0 == 0).
    int64_t th_num = 0, th_den = 1, th0_num = 0, th0_den = 1, d2_num = 0, d2_den = 1;
    int64_t dv2_num = 0, dv2_den = 1, lc_num = 0, lc_den = 1;
    if (!read_i53(th_num) || !read_i53(th_den) ||
        !read_i53(th0_num) || !read_i53(th0_den) ||
        !read_i53(d2_num) || !read_i53(d2_den) ||
        !read_i53(dv2_num) || !read_i53(dv2_den) ||
        !read_i53(lc_num) || !read_i53(lc_den)) return 1;
    if (th_den <= 0 || th_num < 0 || th_num > th_den) return 1;
    if (th0_den <= 0 || th0_num < 0 || th0_num > th0_den) return 1;
    __extension__ const __int128 lhs_th = static_cast<__int128>(th0_num) * th_den;
    __extension__ const __int128 rhs_th = static_cast<__int128>(th_num) * th0_den;
    if (lhs_th > rhs_th) return 1;
    if (d2_den <= 0 || d2_num < 0 || (th_num == 0 && d2_num != 0)) return 1;
    if (dv2_den <= 0 || dv2_num < 0 || (th0_num == 0 && dv2_num != 0)) return 1;
    if (lc_den <= 0 || lc_num < 0 || (th0_num == 0 && lc_num != 0)) return 1;
    if (th0_num > 0) {
        __extension__ const __int128 lhs_lc = static_cast<__int128>(lc_num) * th0_den;
        __extension__ const __int128 rhs_lc = static_cast<__int128>(th0_num) * lc_den;
        if (lhs_lc < rhs_lc) return 1;
    }
    const Iv theta_iv = iv::rat(th_num, th_den);
    const Iv om_theta_iv = iv::rat(th_den - th_num, th_den);
    M.has_th0 = (th0_num > 0);
    M.th0 = iv::rat(th0_num, th0_den);
    M.dv2_cap = iv::rat(dv2_num, dv2_den);
    M.lam_cap = iv::rat(lc_num, lc_den);
    const Iv d2_iv = iv::rat(d2_num, d2_den);

    int64_t eta_i[88], ds_i[9];
    for (int k = 0; k < 88; ++k) {
        if (!read_i53(eta_i[k])) return 1;
        M.eta[k] = iv::rat(eta_i[k], z_den); M.eta_nz[k] = (eta_i[k] != 0);
    }
    if (eta_i[7] != 0 || eta_i[13] != 0 || eta_i[8] != eta_i[9] || eta_i[14] != eta_i[53]) return 1;
    for (int k = 0; k < 9; ++k) {
        if (!read_i53(ds_i[k])) return 1;
        M.ds[k] = iv::rat(ds_i[k], z_den); M.ds_nz[k] = (ds_i[k] != 0);
    }
    if (ds_i[6] != 0) return 1;
    Iv pin[5];
    for (int k = 0; k < 5; ++k) { int64_t v; if (!read_i53(v)) return 1; pin[k] = iv::rat(v, z_den); }
    for (int k = 0; k < KA; ++k) { int64_t v; if (!read_i53(v)) return 1; M.za[k] = iv::rat(v, z_den); M.za_nz[k] = (v != 0); }
    for (int k = 0; k < KB; ++k) { int64_t v; if (!read_i53(v)) return 1; M.zb[k] = iv::rat(v, z_den); M.zb_nz[k] = (v != 0); }
    for (int k = 0; k < KD; ++k) { int64_t v; if (!read_i53(v)) return 1; M.zl[k] = iv::rat(v, z_den); M.zl_nz[k] = (v != 0); }
    if (!M.init_derived(pin)) return 1;

    CfgTable ct0, ct1;
    ct0.build(0, 8); ct1.build(1, 9);
    SpanCache sc0, sc1;
    FockTpl f0_4, f0_6, f1_5p, f1_5m;
    FockTpl f0_2_8p[9], f0_2_8m[9], f0_4_8p[9], f0_4_8m[9], f0_6_8p[9], f0_6_8m[9];
    std::vector<FockTpl> f1_3bp(512), f1_3bm(512), f1_5bp(512), f1_5bm(512);
    std::vector<FockTpl> f0_2bp(512), f0_2bm(512), f0_4bp(512), f0_4bm(512), f0_6bp(512), f0_6bm(512);
    int r1_cid[9], r1_sl[12];
    for (int u = 0; u < 9; ++u) r1_cid[u] = ct1.cid[1 << (u + 9)];
    for (int e = 0; e < 12; ++e) r1_sl[e] = imin(r1_cid[EA[e]], r1_cid[EB[e]]) * 12 + e;
    Iv w2_iv[9][9], w2_sum[9];
    for (int u = 0; u < 9; ++u) {
        w2_sum[u] = Iv(0.0);
        for (int b = 0; b < 9; ++b) {
            int dr = iabs(RR[u] - RR[b]), dc = iabs(CC[u] - CC[b]);
            w2_iv[u][b] = (dr + dc == 2) ? ((dr == 1) ? Iv(0.5) : M.inv_m[3]) : Iv(0.0);
            w2_sum[u] += w2_iv[u][b];
        }
    }
    int nbr_mask[9] = {};
    for (int e = 0; e < 12; ++e) {
        nbr_mask[EA[e]] |= 1 << EB[e];
        nbr_mask[EB[e]] |= 1 << EA[e];
    }
    // Any site adjacent to sp (which is always contained in S) cannot lie in S_el.
    Iv w2_int[512], w2_ext[512], w2_by_b[512][9];
    for (int sp = 0; sp < 512; ++sp) {
        w2_int[sp] = Iv(0.0);
        w2_ext[sp] = Iv(0.0);
        for (int b = 0; b < 9; ++b) {
            Iv s(0.0);
            if ((sp & nbr_mask[b]) == 0) {
                for (int u = 0; u < 9; ++u)
                    if (((sp >> u) & 1) && (sp & nbr_mask[u]) == 0 && w2_iv[u][b].hi > 0.0)
                        s += w2_iv[u][b];
            }
            if ((sp >> b) & 1) {
                w2_int[sp] += s;
                w2_by_b[sp][b] = Iv(0.0);
            } else {
                w2_by_b[sp][b] = s;
                w2_ext[sp] += s;
            }
        }
    }
    std::vector<int> bmasks_by_sz[9];
    for (int bm = 1; bm < 511; ++bm) bmasks_by_sz[popcnt(bm)].push_back(bm);
    auto cert_pair = [&](const CfgTable& CT, const FockTpl& fp, const FockTpl& fm,
                         const std::vector<Iv>& Da, const std::vector<Iv>& Ch,
                         const std::vector<Iv>& Ct,
                         double& mg, double& er, int& n0, int& n1, int& pit,
                         const std::vector<Iv>* D_alt = nullptr,
                         const std::vector<Iv>* Ch_alt = nullptr,
                         bool* alt_ok = nullptr) -> bool {
        if (alt_ok) *alt_ok = false;
        double mp = -1.0, mm = -1.0, ep = 0.0, em = 0.0;
        int n0p = 0, n1p = 0, pp = 0, n0m = 0, n1m = 0, pm = 0;
        bool ap = false, am = false;
        if (!certify_fock(CT, fp, M, Da, Ch, Ct, mp, ep, n0p, n1p, pp, D_alt, Ch_alt, &ap)) return false;
        if (!certify_fock(CT, fm, M, Da, Ch, Ct, mm, em, n0m, n1m, pm, D_alt, Ch_alt, &am)) return false;
        if (alt_ok) *alt_ok = (ap && am);
        mg = iv::dmin(mp, mm); er = iv::dmax(ep, em);
        n0 = imax(n0p, n0m); n1 = imax(n1p, n1m); pit = pp + pm;
        return true;
    };
    auto cert_q1_rm = [&](int bm, int rm, const std::vector<Iv>& Da,
                          const std::vector<Iv>& Ch, const std::vector<Iv>& Ct,
                          double& mg, double& er, int& n0, int& n1, int& pit,
                          const std::vector<Iv>* D_alt = nullptr,
                          const std::vector<Iv>* Ch_alt = nullptr,
                          bool* alt_ok = nullptr) -> bool {
        const int ns = 9 - popcnt(bm);
        const int Nu = (ns + 2) / 2, Nd = (ns + 1) / 2;
        FockTpl* tp = (rm == 3) ? &f1_3bp[bm] : &f1_5bp[bm];
        FockTpl* tm = (rm == 3) ? &f1_3bm[bm] : &f1_5bm[bm];
        if (Nu == Nd && rm < ns) {
            if (!tp->build(ct1, rm, Nu, +1, bm) || !tm->build(ct1, rm, Nu, -1, bm)) return false;
            return cert_pair(ct1, *tp, *tm, Da, Ch, Ct, mg, er, n0, n1, pit, D_alt, Ch_alt, alt_ok);
        }
        if (!tp->build(ct1, rm, Nu, 0, bm)) return false;
        return certify_fock(ct1, *tp, M, Da, Ch, Ct, mg, er, n0, n1, pit, D_alt, Ch_alt, alt_ok);
    };
    auto cert_q0_rm = [&](int bm, int rm, const std::vector<Iv>& Da,
                          const std::vector<Iv>& Ch, const std::vector<Iv>& Ct,
                          double& mg, double& er, int& n0, int& n1, int& pit) -> bool {
        const int ns = 9 - popcnt(bm);
        const int Nu = (ns + 1) / 2, Nd = ns / 2;
        FockTpl* tp = (rm == 2) ? &f0_2bp[bm] : ((rm == 4) ? &f0_4bp[bm] : &f0_6bp[bm]);
        FockTpl* tm = (rm == 2) ? &f0_2bm[bm] : ((rm == 4) ? &f0_4bm[bm] : &f0_6bm[bm]);
        if (Nu == Nd && rm < ns) {
            if (!tp->build(ct0, rm, Nu, +1, bm) || !tm->build(ct0, rm, Nu, -1, bm)) return false;
            return cert_pair(ct0, *tp, *tm, Da, Ch, Ct, mg, er, n0, n1, pit);
        }
        if (!tp->build(ct0, rm, Nu, 0, bm)) return false;
        return certify_fock(ct0, *tp, M, Da, Ch, Ct, mg, er, n0, n1, pit);
    };
    // Vertex-only Q^all hop reduction: chooses d >= max(0, th * c) so Q^ex(B') >= P_{B'} Q^all P_{B'}.
    auto mk_c_all = [](const Iv& c, const Iv& th, const Iv& om_th, Iv& out) -> bool {
        if (!c.valid()) return false;
        if (c.lo >= 0.0) {
            out = c * om_th;
        } else {
            Iv tc = th * c;
            if (!tc.valid()) return false;
            double dh = iv::dmax(0.0, tc.hi);
            if (!iv::is_fin(dh)) return false;
            out = c - Iv(dh, dh);
        }
        return out.valid();
    };
    auto build_d_ex = [&](const CfgTable& CT, int bm, const std::vector<Iv>& D_base,
                          const std::vector<Iv>& Ccv, const std::vector<Iv>& Wc,
                          std::vector<Iv>& D_out, int r_lim) -> bool {
        D_out = D_base;
        for (int r = CT.q_sec; r <= r_lim; r += 2) {
            if (r == 0) continue;
            for (int ci : CT.by_r[r]) {
                if (cfg_has_b(CT, ci, bm)) continue;
                Iv d = D_base[ci];
                for (int e = 0; e < 12; ++e) {
                    int cj = CT.hop_nb[ci * 12 + e];
                    if (cj >= 0 && cfg_has_b(CT, cj, bm))
                        d -= Ccv[imin(ci, cj) * 12 + e];
                }
                if (d2_num > 0) {
                    int sp = CT.dm[ci] | CT.hm[ci];
                    Iv s2(0.0);
                    for (int b = 0; b < 9; ++b)
                        if (((bm >> b) & 1) && w2_by_b[sp][b].hi > 0.0) s2 += w2_by_b[sp][b];
                    if (s2.hi > 0.0) d -= iv::mul_nn(d2_iv, iv::mul_nn(s2, Wc[ci]));
                }
                if (!d.valid()) return false;
                D_out[ci] = d;
            }
        }
        return true;
    };
    // r6_mode: 0 = r4 only, 1 = r4 then r6, 2 = r6 then r4.
    auto cert_one = [&](const CfgTable& CT, const std::vector<Iv>& D0,
                        const std::vector<Iv>& Ch, const std::vector<Iv>& Ct,
                        int bb, int r6_mode,
                        double& mg, double& er, double& br, int& n0, int& n1, int& pit,
                        bool& used_r6) -> bool {
        used_r6 = false;
        br = 1.0;
        const int bm = (bb < 0) ? 0 : (1 << bb);
        if (CT.q_sec == 1) {
            std::vector<Iv> D5 = D0;
            if (!fold_layer(CT, 9, D5, Ch, Ct, br, bm) ||
                !fold_layer(CT, 7, D5, Ch, Ct, br, bm)) return false;
            if (bb < 0) {
                if (!f1_5p.build(CT, 5, 5, +1) || !f1_5m.build(CT, 5, 5, -1)) return false;
                return cert_pair(CT, f1_5p, f1_5m, D5, Ch, Ct, mg, er, n0, n1, pit);
            }
            // Fast path on 8-site P_b: fold r=5 -> 3 first (larger margin on C \ {b}).
            std::vector<Iv> D3 = D5;
            double br3 = br;
            if (fold_layer(CT, 5, D3, Ch, Ct, br3, bm)) {
                if (cert_q1_rm(bm, 3, D3, Ch, Ct, mg, er, n0, n1, pit)) {
                    br = br3;
                    return true;
                }
            }
            return cert_q1_rm(bm, 5, D5, Ch, Ct, mg, er, n0, n1, pit);
        }
        std::vector<Iv> D6 = D0;
        if (!fold_layer(CT, 8, D6, Ch, Ct, br, bm)) return false;
        auto try_r4 = [&]() -> bool {
            std::vector<Iv> D4 = D6;
            double br4 = br;
            if (!fold_layer(CT, 6, D4, Ch, Ct, br4, bm)) return false;
            if (bb >= 0) {
                std::vector<Iv> D2 = D4;
                double br2 = br4;
                if (fold_layer(CT, 4, D2, Ch, Ct, br2, bm)) {
                    if (!f0_2_8p[bb].build(CT, 2, 4, +1, bm) || !f0_2_8m[bb].build(CT, 2, 4, -1, bm)) return false;
                    if (cert_pair(CT, f0_2_8p[bb], f0_2_8m[bb], D2, Ch, Ct, mg, er, n0, n1, pit)) {
                        br = br2; used_r6 = false; return true;
                    }
                }
                if (!f0_4_8p[bb].build(CT, 4, 4, +1, bm) || !f0_4_8m[bb].build(CT, 4, 4, -1, bm)) return false;
                if (cert_pair(CT, f0_4_8p[bb], f0_4_8m[bb], D4, Ch, Ct, mg, er, n0, n1, pit)) {
                    br = br4; used_r6 = false; return true;
                }
                return false;
            }
            if (!f0_4.build(CT, 4, 5, 0)) return false;
            if (certify_fock(CT, f0_4, M, D4, Ch, Ct, mg, er, n0, n1, pit)) {
                br = br4; used_r6 = false; return true;
            }
            return false;
        };
        auto try_r6 = [&]() -> bool {
            used_r6 = true;
            if (bb < 0) {
                if (!f0_6.build(CT, 6, 5, 0)) return false;
                return certify_fock(CT, f0_6, M, D6, Ch, Ct, mg, er, n0, n1, pit);
            }
            if (!f0_6_8p[bb].build(CT, 6, 4, +1, bm) || !f0_6_8m[bb].build(CT, 6, 4, -1, bm)) return false;
            return cert_pair(CT, f0_6_8p[bb], f0_6_8m[bb], D6, Ch, Ct, mg, er, n0, n1, pit);
        };
        if (r6_mode == 0) return try_r4();
        if (r6_mode == 2) return try_r6() || try_r4();
        return try_r4() || try_r6();
    };

    std::vector<Iv> D_ann, C_hop, C_tp, C_cv, C_hop0, W_cfg;
    bool all_ok = true;
    for (int64_t bi = 0; bi < n_boxes; ++bi) {
        int64_t id, qs, xpr, xpc, ypr, ypc, ps, qsh, exs, eys, r0s, hint;
        if (!read_i53(id) || !read_i53(qs) || !read_i53(xpr) || !read_i53(xpc) ||
            !read_i53(ypr) || !read_i53(ypc) || !read_i53(ps) || !read_i53(qsh) ||
            !read_i53(exs) || !read_i53(eys) || !read_i53(r0s) || !read_i53(hint)) return 1;
        if ((qs != 0 && qs != 1) || id < 0 || hint < 0 || hint > 3) return 1;
        if (ps < 0 || ps > 200 || qsh < 0 || qsh > 200 ||
            exs < 0 || exs > 200 || eys < 0 || eys > 200 || r0s < 0 || r0s > 200) return 1;
        auto valid_ep = [](int64_t r, int64_t c) -> bool {
            if (r == NONE) return c == 0 || c == 1;
            if (r < -3 || r > 5 || c < -3 || c > 5) return false;
            return !(r >= 0 && r <= 2 && c >= 0 && c <= 2);
        };
        if (!valid_ep(xpr, xpc) || !valid_ep(ypr, ypc)) return 1;
        if (xpr != NONE && ypr != NONE && xpr == ypr && xpc == ypc) return 1;
        if (qs == 0 && xpr == NONE && xpc == 0 && ypr == NONE && ypc == 0) return 1;
        Iv pv[9], qv[9], ex9[9], ey9[9], r0_iv;
        for (int u = 0; u < 9; ++u) if (!read_iv_scaled(static_cast<int>(ps), pv[u]) || !(pv[u].lo > 0.0)) return 1;
        for (int u = 0; u < 9; ++u) if (!read_iv_scaled(static_cast<int>(qsh), qv[u]) || !(qv[u].lo > 0.0)) return 1;
        for (int u = 0; u < 9; ++u) if (!read_iv_scaled(static_cast<int>(exs), ex9[u])) return 1;
        for (int u = 0; u < 9; ++u) if (!read_iv_scaled(static_cast<int>(eys), ey9[u])) return 1;
        if (!read_iv_scaled(static_cast<int>(r0s), r0_iv)) return 1;

        const CfgTable& CT = (qs == 1) ? ct1 : ct0;
        std::vector<Iv>* cvp = (mode == 0 || mode == 2) ? &C_cv : nullptr;
        std::vector<Iv>* wcp = (M.has_th0 && d2_num > 0) ? &W_cfg : nullptr;
        if (use_cache) {
            SpanCache& SC = (qs == 1) ? sc1 : sc0;
            SC.build(M, CT, static_cast<int>(xpr), static_cast<int>(xpc),
                     static_cast<int>(ypr), static_cast<int>(ypc),
                     pv, qv, ex9, ey9, r0_iv, D_ann, C_hop, C_tp, cvp, wcp);
        } else {
            build_box(M, CT, static_cast<int>(xpr), static_cast<int>(xpc),
                      static_cast<int>(ypr), static_cast<int>(ypc),
                      pv, qv, ex9, ey9, r0_iv, D_ann, C_hop, C_tp, 0, 0, nullptr, nullptr, cvp, wcp);
        }
        if (wcp != nullptr) {
            for (int c = 0; c < CT.ncfg; ++c) {
                if (!W_cfg[c].valid() || !(W_cfg[c].lo >= 0.0)) return 1;
                int sp = CT.dm[c] | CT.hm[c];
                if (w2_int[sp].hi > 0.0) {
                    D_ann[c] -= iv::mul_nn(d2_iv, iv::mul_nn(w2_int[sp], W_cfg[c]));
                    if (!D_ann[c].valid()) return 1;
                }
            }
        }

        if (mode == 2) {
            std::printf("DUMP %lld %d\n", static_cast<long long>(id), CT.ncfg);
            for (int c = 0; c < CT.ncfg; ++c) {
                std::printf("D %d %d %016llx %016llx\n", CT.dm[c], CT.hm[c],
                            static_cast<unsigned long long>(dbl_bits(D_ann[c].lo)),
                            static_cast<unsigned long long>(dbl_bits(D_ann[c].hi)));
                for (int e = 0; e < 12; ++e) {
                    const Iv& ch = C_hop[c*12+e]; const Iv& ct = C_tp[c*12+e]; const Iv& cv = C_cv[c*12+e];
                    if (ch.lo != 0.0 || ch.hi != 0.0)
                        std::printf("H %d %d %d %016llx %016llx\n", CT.dm[c], CT.hm[c], e,
                                    static_cast<unsigned long long>(dbl_bits(ch.lo)),
                                    static_cast<unsigned long long>(dbl_bits(ch.hi)));
                    if (ct.lo != 0.0 || ct.hi != 0.0)
                        std::printf("T %d %d %d %016llx %016llx\n", CT.dm[c], CT.hm[c], e,
                                    static_cast<unsigned long long>(dbl_bits(ct.lo)),
                                    static_cast<unsigned long long>(dbl_bits(ct.hi)));
                    if (cv.lo != 0.0 || cv.hi != 0.0)
                        std::printf("V %d %d %d %016llx %016llx\n", CT.dm[c], CT.hm[c], e,
                                    static_cast<unsigned long long>(dbl_bits(cv.lo)),
                                    static_cast<unsigned long long>(dbl_bits(cv.hi)));
                }
            }
            continue;
        }

        if (mode == 1) {
            double brat = 1.0;
            std::vector<Iv> D_pre = D_ann;
            bool ok = (qs == 1)
                ? (fold_layer(CT, 9, D_ann, C_hop, C_tp, brat) &&
                   fold_layer(CT, 7, D_ann, C_hop, C_tp, brat))
                : (fold_layer(CT, 8, D_ann, C_hop, C_tp, brat) &&
                   fold_layer(CT, 6, D_ann, C_hop, C_tp, brat));
            if (!ok) { std::printf("BARTA %lld FAIL\n", static_cast<long long>(id)); all_ok = false; continue; }
            int rs = (qs == 1) ? 5 : 4;
            std::printf("BARTA %lld OK %016llx %zu", static_cast<long long>(id),
                        static_cast<unsigned long long>(dbl_bits(brat)), CT.by_r[rs].size());
            for (int c : CT.by_r[rs]) {
                double pen = iv::sub_up(D_pre[c].lo, D_ann[c].lo);
                std::printf(" %d %016llx", (CT.dm[c] << 9) | CT.hm[c],
                            static_cast<unsigned long long>(dbl_bits(pen)));
            }
            std::printf("\n");
            continue;
        }

        // Certify admissibility (A): either single-shot cp=1 (Q' >= 0), or two-case B-reduction:
        //   (a) B_p = empty: certify Q^0 (C_hop0 = C_hop + C_cv) on C;
        //   (b) B_p != empty (including (*,*) for |q| >= 2): certify P_b Q' P_b for all b in 0..8.
        // Untrusted hint in [0, 3] (bit 0 = prefer B-split, bit 1 = prefer Q0 r=6) selects only
        // the order in which valid branches are attempted; kind records the branch that succeeded.
        double marg = -1.0, err = 0.0, brat = 1.0;
        int n0 = 0, n1 = 0, pit = 0, kind = 0, fail_bm = -1;
        const char* reason = "none";
        const bool both_star = (xpr == NONE && xpc == 0 && ypr == NONE && ypc == 0);
        auto try_cp1 = [&](int r6m) -> bool {
            bool ur6 = false;
            if (!cert_one(CT, D_ann, C_hop, C_tp, -1, r6m, marg, err, brat, n0, n1, pit, ur6))
                return false;
            kind = ur6 ? 2 : 0;
            return true;
        };
        auto try_split = [&](int r6m) -> bool {
            bool ur6 = false;
            C_hop0.resize(C_hop.size());
            for (size_t i = 0; i < C_hop.size(); ++i) {
                if (!C_cv[i].valid() || !(C_cv[i].lo >= 0.0)) { reason = "ccv_neg"; return false; }
                C_hop0[i] = C_hop[i] + C_cv[i];
            }
            if (!cert_one(CT, D_ann, C_hop0, C_tp, -1, r6m, marg, err, brat, n0, n1, pit, ur6)) {
                reason = "cp0";
                return false;
            }
            kind = 1 | (ur6 ? 2 : 0);
            // Always check all b in 0..8 (including (*,*) for |q| >= 2, where other paths lie in B_p).
            for (int b = 0; b < 9; ++b) {
                double mb = -1.0, eb = 0.0, brb = 1.0;
                int n0b = 0, n1b = 0, pb = 0;
                bool u6b = false;
                if (!cert_one(CT, D_ann, C_hop, C_tp, b, 1, mb, eb, brb, n0b, n1b, pb, u6b)) {
                    reason = "pb";
                    return false;
                }
                marg = iv::dmin(marg, mb);
                err = iv::dmax(err, eb);
                brat = iv::dmin(brat, brb);
                n0 = imax(n0, n0b);
                n1 = imax(n1, n1b);
                pit += pb;
                if (u6b) kind |= 2;
            }
            return true;
        };
        bool el[9] = {};
        bool any_el = false;
        if (qs == 1 && th_num > 0) {
            for (int u = 0; u < 9; ++u) {
                bool ex = (xpr == NONE) || (imax(iabs(RR[u] - static_cast<int>(xpr)),
                                                 iabs(CC[u] - static_cast<int>(xpc))) >= 3);
                bool ey = (ypr == NONE) || (imax(iabs(RR[u] - static_cast<int>(ypr)),
                                                 iabs(CC[u] - static_cast<int>(ypc))) >= 3);
                el[u] = ex && ey;
                if (el[u]) any_el = true;
            }
        }
        auto try_q0_theta = [&]() -> bool {
            bool ur6 = false;
            C_hop0.resize(C_hop.size());
            for (size_t i = 0; i < C_hop.size(); ++i) {
                if (!C_cv[i].valid() || !(C_cv[i].lo >= 0.0)) { reason = "ccv_neg"; return false; }
                C_hop0[i] = C_hop[i] + C_cv[i];
            }
            if (!cert_one(CT, D_ann, C_hop0, C_tp, -1, (hint & 2) ? 2 : 1,
                          marg, err, brat, n0, n1, pit, ur6)) {
                reason = "cp0";
                return false;
            }
            // Covers |B| = 8 and |B| = 9 (only r = 0 config cid[0] survives).
            if (!D_ann[CT.cid[0]].valid() || !(D_ann[CT.cid[0]].lo > 0.0)) {
                reason = "pb8";
                return false;
            }
            const std::vector<Iv>& C_all0 = C_hop;
            std::vector<Iv> D_all0 = D_ann;
            if (d2_num > 0) {
                for (int c = 0; c < CT.ncfg; ++c) {
                    int sp = CT.dm[c] | CT.hm[c];
                    if (w2_ext[sp].hi > 0.0)
                        D_all0[c] -= iv::mul_nn(d2_iv, iv::mul_nn(w2_ext[sp], W_cfg[c]));
                }
            }
            // Pre-fold Q_0^all at bmask = 0: 8 -> 6 -> 4 -> 2 (valid lower bound for all P_B).
            std::vector<Iv> D6_0 = D_all0, D4_0, D2_0;
            double br6_0 = 1.0, br4_0 = 1.0, br2_0 = 1.0;
            bool ok6_0 = fold_layer(CT, 8, D6_0, C_all0, C_tp, br6_0, 0);
            bool ok4_0 = false, ok2_0 = false;
            if (ok6_0) {
                D4_0 = D6_0; br4_0 = br6_0;
                ok4_0 = fold_layer(CT, 6, D4_0, C_all0, C_tp, br4_0, 0);
                if (ok4_0) {
                    D2_0 = D4_0; br2_0 = br4_0;
                    ok2_0 = fold_layer(CT, 4, D2_0, C_all0, C_tp, br2_0, 0);
                }
            }
            std::vector<int> pruned;
            pruned.reserve(64);
            std::vector<Iv> D_ex;
            for (int sz = 1; sz <= 7; ++sz) {
                const int ns = 9 - sz;
                for (int bm : bmasks_by_sz[sz]) {
                    bool skip = false;
                    for (int pm : pruned) if ((bm & pm) == pm) { skip = true; break; }
                    if (skip) continue;
                    double mb = -1.0, eb = 0.0, brb = 1.0;
                    int n0b = 0, n1b = 0, pb = 0;
                    bool bok = false, aok = false;
                    // 1. Try Q_0^all (prunes all B' supseteq bm on pass).
                    if (ns <= 3) {
                        if (cert_q0_rm(bm, 2, D_all0, C_all0, C_tp, mb, eb, n0b, n1b, pb)) {
                            bok = true; aok = true;
                        }
                    } else {
                        if (ok2_0 && cert_q0_rm(bm, 2, D2_0, C_all0, C_tp, mb, eb, n0b, n1b, pb)) {
                            bok = true; aok = true; brb = br2_0;
                        }
                        if (!bok) {
                            const std::vector<Iv>* d4p = nullptr;
                            double br4p = 1.0;
                            std::vector<Iv> D4_loc;
                            if (ns <= 5) {
                                d4p = &D_all0; br4p = 1.0;
                            } else if (ok4_0) {
                                d4p = &D4_0; br4p = br4_0;
                            } else {
                                D4_loc = D_all0;
                                if (((ns < 8) || fold_layer(CT, 8, D4_loc, C_all0, C_tp, br4p, bm)) &&
                                    fold_layer(CT, 6, D4_loc, C_all0, C_tp, br4p, bm)) {
                                    d4p = &D4_loc;
                                }
                            }
                            if (d4p != nullptr) {
                                if (!ok2_0) {
                                    std::vector<Iv> D2_loc = *d4p;
                                    double br2_loc = br4p;
                                    if (fold_layer(CT, 4, D2_loc, C_all0, C_tp, br2_loc, bm) &&
                                        cert_q0_rm(bm, 2, D2_loc, C_all0, C_tp, mb, eb, n0b, n1b, pb)) {
                                        bok = true; aok = true; brb = br2_loc;
                                    }
                                }
                                if (!bok && cert_q0_rm(bm, 4, *d4p, C_all0, C_tp, mb, eb, n0b, n1b, pb)) {
                                    bok = true; aok = true; brb = br4p;
                                }
                            }
                        }
                    }
                    // 2. Fallback: exact Q_0^ex(bm) (does not prune).
                    if (!bok) {
                        if (!build_d_ex(CT, bm, D_ann, C_cv, W_cfg, D_ex, ns)) {
                            reason = "dex_bad"; fail_bm = bm; return false;
                        }
                        if (ns <= 3) {
                            bok = cert_q0_rm(bm, 2, D_ex, C_hop0, C_tp, mb, eb, n0b, n1b, pb);
                        } else {
                            std::vector<Iv> D6 = D_ex;
                            double br6 = 1.0;
                            bool f6 = (ns < 8) || fold_layer(CT, 8, D6, C_hop0, C_tp, br6, bm);
                            if (f6) {
                                std::vector<Iv> D4 = D6;
                                double br4 = br6;
                                bool f4 = (ns < 6) || fold_layer(CT, 6, D4, C_hop0, C_tp, br4, bm);
                                if (f4) {
                                    std::vector<Iv> D2 = D4;
                                    double br2 = br4;
                                    if (fold_layer(CT, 4, D2, C_hop0, C_tp, br2, bm) &&
                                        cert_q0_rm(bm, 2, D2, C_hop0, C_tp, mb, eb, n0b, n1b, pb)) {
                                        bok = true; brb = br2;
                                    }
                                    if (!bok && cert_q0_rm(bm, 4, D4, C_hop0, C_tp, mb, eb, n0b, n1b, pb)) {
                                        bok = true; brb = br4;
                                    }
                                }
                                if (!bok && ns >= 6 &&
                                    cert_q0_rm(bm, 6, D6, C_hop0, C_tp, mb, eb, n0b, n1b, pb)) {
                                    bok = true; brb = br6; ur6 = true;
                                }
                            }
                        }
                    }
                    if (!bok || !(mb > 0.0)) { reason = "pb_th"; fail_bm = bm; return false; }
                    if (aok) pruned.push_back(bm);
                    marg = iv::dmin(marg, mb);
                    err = iv::dmax(err, eb);
                    brat = iv::dmin(brat, brb);
                    n0 = imax(n0, n0b);
                    n1 = imax(n1, n1b);
                    pit += pb;
                }
            }
            kind = ur6 ? 6 : 4;
            return true;
        };
        auto try_q1_theta = [&]() -> bool {
            bool ur6 = false;
            C_hop0.resize(C_hop.size());
            for (size_t i = 0; i < C_hop.size(); ++i) {
                if (!C_cv[i].valid() || !(C_cv[i].lo >= 0.0)) { reason = "ccv_neg"; return false; }
                C_hop0[i] = C_hop[i] + C_cv[i];
            }
            if (!cert_one(CT, D_ann, C_hop0, C_tp, -1, 1, marg, err, brat, n0, n1, pit, ur6)) {
                reason = "cp0";
                return false;
            }
            // Build C_all (Q_1^all <= Q_1^ex(B')) and C_r (C_hop0 on r=1, C_hop on r>=3).
            std::vector<Iv> C_all = C_hop;
            std::vector<Iv> C_r = C_all;
            Iv r1_th[12], r1_lo[12];
            for (int e = 0; e < 12; ++e) {
                int u = EA[e], v = EB[e], sl = r1_sl[e];
                C_r[sl] = C_hop0[sl];
                r1_th[e] = theta_iv * C_hop0[sl];
                r1_lo[e] = C_cv[sl];
                if (el[u] && el[v]) {
                    if (!mk_c_all(C_hop0[sl], theta_iv, om_theta_iv, C_all[sl])) {
                        reason = "dh_bad";
                        return false;
                    }
                } else if (el[u] || el[v]) {
                    if (!r1_th[e].valid()) { reason = "dh_bad"; return false; }
                    double dh = iv::dmax(0.0, iv::dmax(r1_th[e].hi, C_cv[sl].hi));
                    if (!iv::is_fin(dh)) { reason = "dh_bad"; return false; }
                    C_all[sl] = C_hop0[sl] - Iv(dh, dh);
                    if (!C_all[sl].valid()) { reason = "dh_bad"; return false; }
                }
            }
            std::vector<Iv> D_hi_all = D_ann;
            if (M.has_th0 && d2_num > 0) {
                for (int c = 0; c < CT.ncfg; ++c) {
                    int sp = CT.dm[c] | CT.hm[c];
                    if (w2_ext[sp].hi > 0.0)
                        D_hi_all[c] -= iv::mul_nn(d2_iv, iv::mul_nn(w2_ext[sp], W_cfg[c]));
                }
            }
            Iv pq_d2[9], d1_base[9], d1_all_full[9];
            std::vector<Iv> D_all_r1 = D_hi_all;
            for (int u = 0; u < 9; ++u) {
                d1_base[u] = D_ann[r1_cid[u]];
                bool d2_u = el[u] || M.has_th0;
                pq_d2[u] = d2_u ? iv::mul_nn(d2_iv, iv::mul_nn(pv[u], qv[u])) : Iv(0.0);
                D_all_r1[r1_cid[u]] = d2_u ? (d1_base[u] - iv::mul_nn(pq_d2[u], w2_sum[u])) : d1_base[u];
                Iv da = D_all_r1[r1_cid[u]];
                for (int e = 0; e < 12; ++e)
                    if (EA[e] == u || EB[e] == u) da += C_all[r1_sl[e]];
                d1_all_full[u] = da;
            }
            // Pre-fold r=9->7->5 and r=5->3 once at bmask=0 (valid lower bound for all P_B).
            std::vector<Iv> D5_0 = D_hi_all, D3_0, D_raw = D_hi_all, D_ex;
            double br5_0 = 1.0, br3_0 = 1.0;
            bool ok5_0 = fold_layer(CT, 9, D5_0, C_all, C_tp, br5_0, 0) &&
                         fold_layer(CT, 7, D5_0, C_all, C_tp, br5_0, 0);
            bool ok3_0 = false;
            if (ok5_0) {
                D3_0 = D5_0; br3_0 = br5_0;
                ok3_0 = fold_layer(CT, 5, D3_0, C_all, C_tp, br3_0, 0);
            }
            std::vector<int> pruned;
            pruned.reserve(64);
            auto set_r1 = [&](std::vector<Iv>& Dv, const Iv d_ex[9]) {
                for (int u = 0; u < 9; ++u) Dv[r1_cid[u]] = d_ex[u];
            };
            auto chk_2x2 = [](double du, double dv, double cm, double& mg_o) -> bool {
                if (!iv::is_fin(du) || !iv::is_fin(dv) || !(du > 0.0) || !(dv > 0.0)) return false;
                if (!iv::is_fin(cm) || !(cm >= 0.0)) return false;
                if (cm == 0.0) { mg_o = 1.0; return true; }
                double r1 = iv::div_up(cm, du), r2 = iv::div_up(cm, dv);
                double p = iv::mul_up(r1, r2);
                double g = iv::sub_dn(1.0, p);
                if (!iv::is_fin(g) || !(g > 0.0)) return false;
                // 1 - sqrt(p) = (1 - p) / (1 + sqrt(p)) >= 0.5 * (1 - p) for p in [0, 1).
                mg_o = iv::mul_dn(0.5, g);
                return mg_o > 0.0;
            };
            for (int sz = 1; sz <= 8; ++sz) {
                const int ns = 9 - sz;
                for (int bm : bmasks_by_sz[sz]) {
                    bool skip = false;
                    for (int pm : pruned) if ((bm & pm) == pm) { skip = true; break; }
                    if (skip) continue;
                    Iv d_ex[9];
                    for (int u = 0; u < 9; ++u) d_ex[u] = d1_base[u];
                    for (int e = 0; e < 12; ++e) {
                        int u = EA[e], v = EB[e];
                        int ub = (bm >> u) & 1, vb = (bm >> v) & 1;
                        if (ub == 0 && vb == 1) d_ex[u] -= el[u] ? r1_th[e] : r1_lo[e];
                        else if (ub == 1 && vb == 0) d_ex[v] -= el[v] ? r1_th[e] : r1_lo[e];
                    }
                    for (int u = 0; u < 9; ++u) {
                        if ((!el[u] && !M.has_th0) || ((bm >> u) & 1)) continue;
                        Iv s2(0.0);
                        for (int b = 0; b < 9; ++b)
                            if (((bm >> b) & 1) && w2_iv[u][b].hi > 0.0) s2 += w2_iv[u][b];
                        if (s2.hi > 0.0) d_ex[u] -= iv::mul_nn(pq_d2[u], s2);
                    }
                    auto full_ex = [&](int u) -> Iv {
                        Iv d = d_ex[u];
                        for (int e = 0; e < 12; ++e)
                            if (EA[e] == u || EB[e] == u) d += C_r[r1_sl[e]];
                        return d;
                    };
                    if (ns == 1) {
                        int u = __builtin_ctz(static_cast<unsigned>(511 ^ bm));
                        Iv du = full_ex(u);
                        if (!du.valid() || !(du.lo > 0.0)) { reason = "pb8"; fail_bm = bm; return false; }
                        continue;
                    }
                    if (ns == 2) {
                        unsigned rem = static_cast<unsigned>(511 ^ bm);
                        int u = __builtin_ctz(rem);
                        int v = __builtin_ctz(rem ^ (1u << u));
                        int e = M.eid[u][v];
                        double mb = 0.0;
                        bool ca_ok = d1_all_full[u].valid() && d1_all_full[v].valid() &&
                                     (e < 0 || C_all[r1_sl[e]].valid());
                        double ca = (e >= 0 && ca_ok) ? C_all[r1_sl[e]].mag() : 0.0;
                        if (ca_ok && chk_2x2(d1_all_full[u].lo, d1_all_full[v].lo, ca, mb)) {
                            pruned.push_back(bm);
                            marg = iv::dmin(marg, mb);
                            continue;
                        }
                        Iv du = full_ex(u), dv = full_ex(v);
                        bool ce_ok = du.valid() && dv.valid() &&
                                     (e < 0 || C_r[r1_sl[e]].valid());
                        double ce = (e >= 0 && ce_ok) ? C_r[r1_sl[e]].mag() : 0.0;
                        if (!ce_ok || !chk_2x2(du.lo, dv.lo, ce, mb)) {
                            reason = "pb7"; fail_bm = bm; return false;
                        }
                        marg = iv::dmin(marg, mb);
                        continue;
                    }
                    double mb = -1.0, eb = 0.0, brb = 1.0;
                    int n0b = 0, n1b = 0, pb = 0;
                    bool bok = false, aok = false;
                    if (ns <= 4) {
                        set_r1(D_raw, d_ex);
                        bok = cert_q1_rm(bm, 3, D_raw, C_r, C_tp, mb, eb, n0b, n1b, pb,
                                         &D_all_r1, &C_all, &aok);
                    } else {
                        if (ok3_0) {
                            set_r1(D3_0, d_ex);
                            if (cert_q1_rm(bm, 3, D3_0, C_r, C_tp, mb, eb, n0b, n1b, pb,
                                           &D_all_r1, &C_all, &aok)) {
                                bok = true; brb = br3_0;
                            }
                        }
                        if (!bok) {
                            std::vector<Iv> D5 = D_hi_all;
                            double br5 = 1.0;
                            bool f5 = (ns < 7) || fold_layer(CT, 7, D5, C_all, C_tp, br5, bm);
                            if (f5) {
                                std::vector<Iv> D3 = D5;
                                double br3 = br5;
                                if (fold_layer(CT, 5, D3, C_all, C_tp, br3, bm)) {
                                    set_r1(D3, d_ex);
                                    if (cert_q1_rm(bm, 3, D3, C_r, C_tp, mb, eb, n0b, n1b, pb,
                                                   &D_all_r1, &C_all, &aok)) {
                                        bok = true; brb = br3;
                                    }
                                }
                                if (!bok) {
                                    set_r1(D5, d_ex);
                                    if (cert_q1_rm(bm, 5, D5, C_r, C_tp, mb, eb, n0b, n1b, pb,
                                                   &D_all_r1, &C_all, &aok)) {
                                        bok = true; brb = br5;
                                    }
                                }
                            }
                        }
                    }
                    if (!bok && M.has_th0) {
                        // Fallback: full exact Q_1^ex(bm) on all layers r <= ns (does not prune).
                        if (!build_d_ex(CT, bm, D_ann, C_cv, W_cfg, D_ex, ns)) {
                            reason = "dex_bad"; fail_bm = bm; return false;
                        }
                        set_r1(D_ex, d_ex);
                        aok = false;
                        if (ns <= 4) {
                            bok = cert_q1_rm(bm, 3, D_ex, C_hop0, C_tp, mb, eb, n0b, n1b, pb);
                        } else {
                            double br5 = 1.0;
                            bool f5 = (ns < 7) || fold_layer(CT, 7, D_ex, C_hop0, C_tp, br5, bm);
                            if (f5) {
                                std::vector<Iv> D3 = D_ex;
                                double br3 = br5;
                                if (fold_layer(CT, 5, D3, C_hop0, C_tp, br3, bm) &&
                                    cert_q1_rm(bm, 3, D3, C_hop0, C_tp, mb, eb, n0b, n1b, pb)) {
                                    bok = true; brb = br3;
                                }
                                if (!bok && cert_q1_rm(bm, 5, D_ex, C_hop0, C_tp, mb, eb, n0b, n1b, pb)) {
                                    bok = true; brb = br5;
                                }
                            }
                        }
                    }
                    if (!bok || !(mb > 0.0)) { reason = "pb_th"; fail_bm = bm; return false; }
                    if (aok) pruned.push_back(bm);
                    marg = iv::dmin(marg, mb);
                    err = iv::dmax(err, eb);
                    brat = iv::dmin(brat, brb);
                    n0 = imax(n0, n0b);
                    n1 = imax(n1, n1b);
                    pit += pb;
                }
            }
            kind = 4;
            return true;
        };
        bool ok = false;
        if (qs == 1 && (any_el || M.has_th0)) {
            ok = try_q1_theta();
        } else if (qs == 0 && M.has_th0) {
            ok = try_q0_theta();
        } else if (both_star || (hint & 1)) {
            ok = try_split((hint & 2) ? 2 : 1);
            if (!ok) ok = try_cp1(1);
        } else {
            ok = try_cp1((hint & 2) ? 2 : 0);
            if (!ok) ok = try_split(1);
            if (!ok && qs == 0 && !(hint & 2)) ok = try_cp1(2);
        }
        bool pos_ok = false;
        if (!iv::is_fin(marg) || !iv::is_fin(err) || !iv::is_fin(brat)) {
            ok = false; reason = "fenv";
        } else {
            pos_ok = ok && (marg > 0.0);
        }
        {
            volatile double sm = marg, se = err, sb = brat;
            volatile bool sp = pos_ok;
            (void)sm; (void)se; (void)sb; (void)sp;
        }
        if (!iv::check_fenv_clean()) {
            pos_ok = false; reason = "fenv";
        }
        if (pos_ok) {
            std::printf("BOX %lld OK %016llx %016llx %016llx %d %d %d %d\n",
                        static_cast<long long>(id),
                        static_cast<unsigned long long>(dbl_bits(marg)),
                        static_cast<unsigned long long>(dbl_bits(err)),
                        static_cast<unsigned long long>(dbl_bits(brat)),
                        n0, n1, pit, kind);
        } else {
            if (fail_bm >= 0)
                std::printf("BOX %lld FAIL %s %d\n", static_cast<long long>(id), reason, fail_bm);
            else
                std::printf("BOX %lld FAIL %s\n", static_cast<long long>(id), reason);
            all_ok = false;
        }
        std::fflush(stdout);
    }
    // Reject any unexpected trailing non-whitespace bytes (even tokens >= 16 bytes).
    for (int ch = std::getchar(); ch != EOF; ch = std::getchar()) {
        if (ch != ' ' && ch != '\n' && ch != '\t' && ch != '\r') return 1;
    }
    if (std::ferror(stdin) || !iv::check_fenv_clean()) return 1;
    return all_ok ? 0 : 1;
}

} // namespace

int main(int argc, char** argv) {
    int mode = 0;
    bool selftest = false, use_cache = true;
    for (int i = 1; i < argc; ++i) {
        if (std::strcmp(argv[i], "--selftest") == 0) selftest = true;
        else if (std::strcmp(argv[i], "--barta") == 0 && mode == 0) mode = 1;
        else if (std::strcmp(argv[i], "--dump") == 0 && mode == 0) mode = 2;
        else if (std::strcmp(argv[i], "--no-cache") == 0) use_cache = false;
        else {
            std::fprintf(stderr, "usage: verify_box [--selftest|--barta|--dump] [--no-cache]\n");
            return 2;
        }
    }
    if (selftest && (mode != 0 || !use_cache)) {
        std::fprintf(stderr, "usage: verify_box [--selftest|--barta|--dump] [--no-cache]\n");
        return 2;
    }
    if (!iv::init_upward()) {
        std::fprintf(stderr, "init_upward failed\n");
        return 1;
    }
    try {
        return selftest ? run_selftest() : run_worker(mode, use_cache);
    } catch (const std::bad_alloc&) {
        std::fprintf(stderr, "out of memory\n");
        return 1;
    }
}
