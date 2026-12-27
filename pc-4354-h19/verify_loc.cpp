// verify_loc.cpp: Standalone certified IEEE-754 FE_UPWARD verifier for H19L certificates
// (real-space D4-symmetric pointwise piecewise-linear + TI-average bounds,
//  supporting fixed-Z affine and quadratic Bernstein mu-interval evaluation records).
//
// Compile:
//   g++ -O2 -std=c++17 -frounding-math -ffp-contract=off -mno-fma -mfpmath=sse -msse2
//       -fno-tree-vectorize -fno-tree-slp-vectorize -fno-lto -Wall -Wextra
//       verify_loc.cpp -o verify_loc
//
// For each eval record, proves (for every D4-averaged local GS family omega_x with
// V^{-1} sum_x omega_x = omega_0, omega_0(n_0) = n, and every q of order J >= J0):
//   r(q) <= B_J0 + lam_e * omega_0(h_0)
// (stored as claim_b = B_J0, i.e., verifies B_J0_hi <= claim_b_lo, and also verifies
//  each individual node C_j_hi + base_hi so fixed-Z affine / Bernstein records combine
//  cleanly in exact rational arithmetic in verify.py).
// Note: PSD factors V are stored as int32 * 2^{exp} (4 bytes, up to 30-bit precision,
// exact in binary64), so X = V V^T >= 0 by construction with zero external proposer.
//
// Exit codes: 0 = VERIFIED, 1 = NOT VERIFIED, 2 = invalid CLI args.

#include "h19_common.hpp"

using namespace h19;

namespace {

PolyOp read_poly(FILE* fc, int& s_max) {
    int32_t nt = 0;
    fread_exact(fc, &nt, 4, "short nt");
    req(nt >= 1 && nt <= 512, "invalid nt");
    PolyOp op;
    op.terms.resize(nt);
    for (int m = 0; m < nt; ++m) {
        int64_t cn; int32_t cs, nL; int8_t yx, yy;
        fread_exact(fc, &cn, 8, "short cn");
        fread_exact(fc, &cs, 4, "short cs");
        fread_exact(fc, &yx, 1, "short yx");
        fread_exact(fc, &yy, 1, "short yy");
        fread_exact(fc, &nL, 4, "short nL");
        req(cs >= 0 && cs <= 20 && cn != 0 && cn > -(1LL << 24) && cn < (1LL << 24), "invalid term coef");
        req(nL >= 0 && nL <= (MAXA - 1) / 2, "invalid nL");
        req(std::abs(static_cast<int>(yx)) <= 16 && std::abs(static_cast<int>(yy)) <= 16, "y0 range");
        s_max = std::max(s_max, std::max(std::abs(static_cast<int>(yx)), std::abs(static_cast<int>(yy))));
        Term& t = op.terms[m];
        t.c_num = cn * (1LL << (20 - cs));
        t.c_iv = iv_from_i64(cn) * pow2_exact(-cs);
        t.y0 = {yx, yy};
        t.L.resize(nL);
        for (int j = 0; j < nL; ++j) {
            int8_t c4[4];
            fread_exact(fc, c4, 4, "short arrow");
            for (int q = 0; q < 4; ++q) {
                req(std::abs(static_cast<int>(c4[q])) <= 16, "arrow range");
                s_max = std::max(s_max, std::abs(static_cast<int>(c4[q])));
            }
            t.L[j] = {{c4[0], c4[1]}, {c4[2], c4[3]}};
        }
        std::sort(t.L.begin(), t.L.end());
    }
    return op;
}

// Read quantized PSD factor V (n x rk, int32 * 2^{exp}) and compute upper triangle of V V^T.
// Accumulates exact int32*int32 products into signed __int128 (zero overflow for rk <= 1024).
void read_psd_i32_upper(FILE* fc, int n, std::vector<Iv>& out_tri) {
    int32_t rk = 0, exp_v = 0;
    fread_exact(fc, &rk, 4, "short rk");
    fread_exact(fc, &exp_v, 4, "short exp_v");
    req(rk >= 0 && rk <= n && exp_v >= -400 && exp_v <= 100, "invalid psd rk/exp");
    std::size_t nt = static_cast<std::size_t>(n) * (n + 1) / 2;
    out_tri.assign(nt, Iv(0.0));
    if (rk == 0) return;
    std::vector<int32_t> V(static_cast<std::size_t>(n) * rk);
    fread_exact(fc, V.data(), V.size() * 4, "short V i32");
    double sc = pow2_exact(2 * exp_v);
    std::size_t pos = 0;
    for (int i = 0; i < n; ++i) {
        const int32_t* vi = V.data() + static_cast<std::size_t>(i) * rk;
        for (int j = i; j < n; ++j) {
            const int32_t* vj = V.data() + static_cast<std::size_t>(j) * rk;
            __int128 s = 0;
            for (int m = 0; m < rk; ++m) {
                s += static_cast<int64_t>(vi[m]) * static_cast<int64_t>(vj[m]);
            }
            out_tri[pos++] = iv_from_i128(s) * sc;
        }
    }
}

// Read Z = V V^T + K_skew (n x n, float64 V and upper-tri skew) into full n x n Iv.
std::vector<Iv> read_z_f64(FILE* fc, int n) {
    std::vector<Iv> Z(static_cast<std::size_t>(n) * n, Iv(0.0));
    if (n == 0) return Z;
    int32_t rk = 0;
    fread_exact(fc, &rk, 4, "short Z rk");
    req(rk >= 0 && rk <= n, "invalid Z rk");
    std::vector<double> V(static_cast<std::size_t>(n) * rk);
    fread_exact(fc, V.data(), V.size() * 8, "short Z V");
    for (double x : V) req(iv::is_fin(x) && iv::dabs(x) < 1e50, "invalid Z V");
    std::size_t nsk = static_cast<std::size_t>(n) * (n - 1) / 2;
    std::vector<double> sk(nsk);
    fread_exact(fc, sk.data(), nsk * 8, "short Z sk");
    for (double x : sk) req(iv::is_fin(x) && iv::dabs(x) < 1e50, "invalid Z sk");
    std::size_t sp = 0;
    for (int i = 0; i < n; ++i) {
        for (int j = i; j < n; ++j) {
            double lo = 0.0, hi = 0.0;
            for (int m = 0; m < rk; ++m) {
                double a = V[static_cast<std::size_t>(i) * rk + m];
                double b = V[static_cast<std::size_t>(j) * rk + m];
                lo = iv::add_dn(lo, iv::mul_dn(a, b));
                hi = iv::add_up(hi, iv::mul_up(a, b));
            }
            Iv sy(lo, hi);
            if (i == j) Z[i * n + j] = sy;
            else {
                Iv kv(sk[sp++]);
                Z[i * n + j] = sy + kv;
                Z[j * n + i] = sy - kv;
            }
        }
    }
    return Z;
}

struct LocBlk {
    std::vector<std::pair<int, int>> H;
    int nP = 0, nG = 0;
    std::vector<PolyOp> O, HO;
};

struct LocZRec {
    // [j * nb + b] -> full (nG x nG) Zp, Zh (unscaled, in raw (1/|H|)-normalized K_p, K_h coords)
    std::vector<std::vector<Iv>> Zp, Zh;
};

// Precomputed certified sparse map from each (block, kind, i, j) entry to (oid, vk) in J=0 D4 basis.
struct SpRow {
    std::vector<std::pair<int32_t, Iv>> terms;
};

struct BasisInfo {
    int a = 0, ns = 0, nt = 0;
    bool dbl_s = false, dbl_t = false;
    Pt rep_s{0, 0}, rep_t{0, 0};
    Pt ds[MAXA]{}, dt[MAXA]{};
    Arrow diag[MAXA]{};
};

// Certified upper bound on C_pwl(s) for s in [s_iv.lo, s_iv.hi] clamped to [-1, 1].
double eval_pwl_hi(const std::vector<Iv>& nodes, const std::vector<double>& C_hi,
                   const std::vector<Iv>& slopes, Iv s_iv) {
    double sl = iv::dmax(-1.0, s_iv.lo);
    double sh = iv::dmin(1.0, s_iv.hi);
    req(sl <= sh, "eval_pwl_hi empty interval");
    int K = static_cast<int>(nodes.size());
    double best = -1e300;
    for (int j = 0; j < K - 1; ++j) {
        if (sh < nodes[j].lo || sl > nodes[j + 1].hi) continue;
        double a = iv::dmax(sl, nodes[j].lo);
        double b = iv::dmin(sh, nodes[j + 1].hi);
        Iv seg(a, b);
        Iv val = Iv(C_hi[j]) + slopes[j] * (seg - nodes[j]);
        best = iv::dmax(best, val.hi);
    }
    req(best > -1e299, "eval_pwl_hi no segment hit");
    return best;
}

// Certified upper bound on sup_{J >= J0, alpha in R} (1/J) sum_{r=0}^{J-1} C_pwl(cos(2pi r/J - alpha)).
double certify_max_J_sum(const std::vector<Iv>& nodes, const std::vector<double>& C_hi,
                         int J0, Iv pi, double& I_hi_out, double& Vgp_out) {
    int K = static_cast<int>(nodes.size());
    req(K >= 2 && J0 >= 2, "invalid K/J0");
    std::vector<Iv> slopes(K - 1);
    double max_m = 0.0;
    for (int j = 0; j < K - 1; ++j) {
        Iv dx = nodes[j + 1] - nodes[j];
        req(dx.lo > 0.0, "nodes not strictly increasing");
        slopes[j] = iv::div_pos(Iv(C_hi[j + 1]) - Iv(C_hi[j]), dx);
        max_m = iv::dmax(max_m, slopes[j].mag());
    }
    // V(g') <= 4 * max_j |m_j| + 2 * sum_{j=1}^{K-2} |m_j - m_{j-1}|.
    double Vgp = iv::mul_up(4.0, max_m);
    for (int j = 1; j < K - 1; ++j) {
        Vgp = iv::add_up(Vgp, iv::mul_up(2.0, (slopes[j] - slopes[j - 1]).mag()));
    }
    Vgp_out = Vgp;
    // Integral I_g = (1/(2pi)) int_0^{2pi} g(theta) dtheta via midpoint rule at Nq = 16384.
    const int Nq = 16384;
    std::vector<Iv> ct, st;
    build_trig_table(Nq, pi, ct, st);
    double sum_q = 0.0;
    for (int r = 0; r < Nq; ++r) {
        sum_q = iv::add_up(sum_q, eval_pwl_hi(nodes, C_hi, slopes, ct[r]));
    }
    double c_err = iv::mul_up(iv::mul_up(0.25, pi.hi), Vgp);  // (pi / 4) * V(g')
    double I_hi = iv::add_up(iv::div_up(sum_q, static_cast<double>(Nq)),
                             iv::div_up(c_err, static_cast<double>(1LL * Nq * Nq)));
    I_hi_out = I_hi;

    // Tail for J > J1 = 400: I_hi + c_err / (J1 + 1)^2.
    const int J1 = 400;
    double best = iv::add_up(I_hi, iv::div_up(c_err, static_cast<double>((J1 + 1) * (J1 + 1))));
    // Also scan J = J0..J1, skipping any J whose midpoint tail bound is already <= best.
    for (int J = J0; J <= J1; ++J) {
        double tail_J = iv::add_up(I_hi, iv::div_up(c_err, static_cast<double>(1LL * J * J)));
        if (tail_J <= best) continue;
        // G_J(alpha) is even and 2pi/J-periodic; sample [0, pi/J] at Ma midpoints:
        // alpha_k = (2k + 1) * pi / (2 J Ma) = 2pi * (2k + 1) / (4 J Ma).
        int Ma = std::max(8, 20000 / J);
        int MT = 4 * J * Ma;
        build_trig_table(MT, pi, ct, st);
        double lip = iv::div_up(iv::mul_up(max_m, pi.hi), static_cast<double>(2 * J * Ma));
        double j_best = -1e300;
        for (int k = 0; k < Ma; ++k) {
            int a_idx = 2 * k + 1;
            double s = 0.0;
            for (int r = 0; r < J; ++r) {
                int idx = imod(4 * Ma * r - a_idx, MT);
                s = iv::add_up(s, eval_pwl_hi(nodes, C_hi, slopes, ct[idx]));
            }
            j_best = iv::dmax(j_best, iv::div_up(s, static_cast<double>(J)));
        }
        j_best = iv::add_up(j_best, lip);
        best = iv::dmax(best, iv::dmin(j_best, tail_J));
    }
    return best;
}

Pt canon_d4_pt(Pt p) {
    int x = std::abs(static_cast<int>(p.x));
    int y = std::abs(static_cast<int>(p.y));
    if (x < y) std::swap(x, y);
    return {static_cast<int8_t>(x), static_cast<int8_t>(y)};
}

struct EvalOut {
    int idx, zi1, zi2, J0;
    int64_t mu1n, mu1d, mu2n, mu2d, len, led, cbn, cbd;
    double B_hi, I_hi, r0_max, r1_tot, d_coef_hi;
    bool ok;
};

}  // namespace

int main(int argc, char** argv) try {
    if (argc != 2) {
        std::fprintf(stderr, "Usage: verify_loc <cert.h19l>\n");
        return 2;
    }
    req(iv::init_upward(), "FE_UPWARD init failed");
#if defined(__GNUC__) || defined(__clang__)
    asm volatile("" ::: "memory");
#endif
    Iv pi = compute_pi();

    FILE* fc = std::fopen(argv[1], "rb");
    req(fc != nullptr, "cannot open certificate");

    int64_t hdr[6];
    fread_exact(fc, hdr, sizeof(hdr), "short header");
    req(hdr[0] == 0x4831394C && hdr[1] == 1, "bad H19L magic/version");
    int64_t U_num = hdr[2], U_den = hdr[3], n_num = hdr[4], n_den = hdr[5];
    req(U_den > 0 && U_den < (1LL << 20) && U_num > -(1LL << 20) && U_num < (1LL << 20), "invalid U");
    req(n_den > 0 && n_num >= 0 && static_cast<__int128>(n_num) <= 2 * static_cast<__int128>(n_den),
        "invalid n");
    Iv U_iv = iv_rat_i64(U_num, U_den);
    Iv n_iv = iv_rat_i64(n_num, n_den);

    int32_t K = 0, J0 = 0, nb = 0;
    fread_exact(fc, &K, 4, "short K");
    fread_exact(fc, &J0, 4, "short J0");
    fread_exact(fc, &nb, 4, "short nb");
    req(K >= 2 && K <= 32 && J0 >= 2 && J0 <= 64 && nb >= 1 && nb <= 16, "invalid K/J0/nb");

    std::vector<int64_t> sn(K), sd(K);
    std::vector<Iv> nodes(K);
    std::vector<double> pw(K);
    for (int j = 0; j < K; ++j) {
        fread_exact(fc, &sn[j], 8, "short sn");
        fread_exact(fc, &sd[j], 8, "short sd");
        req(sd[j] > 0, "invalid sd");
        nodes[j] = iv_rat_i64(sn[j], sd[j]);
        if (j > 0) req(static_cast<__int128>(sn[j]) * sd[j - 1] >
                       static_cast<__int128>(sn[j - 1]) * sd[j], "nodes not increasing");
    }
    req(sn[0] == -sd[0] && sn[K - 1] == sd[K - 1], "nodes must span [-1, 1]");
    // Untrusted hint weights pw[j] used only to pick exact double Theta_m (any Theta_m is sound).
    fread_exact(fc, pw.data(), static_cast<std::size_t>(K) * 8, "short pw");
    for (int j = 0; j < K; ++j) req(iv::is_fin(pw[j]) && pw[j] >= 0.0 && pw[j] <= 1.0, "bad pw");

    // Read D4 irrep blocks and verify subgroup + character + [H, O_i] == HO_i in exact FPoly.
    std::vector<LocBlk> blks(nb);
    int s_max = 0;
    for (int b = 0; b < nb; ++b) {
        int32_t ng = 0, nP = 0, nG = 0;
        fread_exact(fc, &ng, 4, "short ng");
        req(ng >= 1 && ng <= 8 && (8 % ng == 0), "invalid ng");
        blks[b].H.resize(ng);
        int ch_map[8] = {0, 0, 0, 0, 0, 0, 0, 0};
        for (int i = 0; i < ng; ++i) {
            int32_t g, ch;
            fread_exact(fc, &g, 4, "short g");
            fread_exact(fc, &ch, 4, "short ch");
            req(g >= 0 && g < 8 && (ch == 1 || ch == -1) && ch_map[g] == 0, "invalid H elem");
            ch_map[g] = ch;
            blks[b].H[i] = {g, ch};
        }
        req(ch_map[0] == 1, "H missing identity");
        for (auto [g1, c1] : blks[b].H) {
            for (auto [g2, c2] : blks[b].H) {
                auto [a1, b1] = d4_int(1, 2, g2);
                auto [a2, b2] = d4_int(a1, b1, g1);
                int g12 = -1;
                for (int g = 0; g < 8; ++g) {
                    auto [x, y] = d4_int(1, 2, g);
                    if (x == a2 && y == b2) { g12 = g; break; }
                }
                req(g12 >= 0 && ch_map[g12] == c1 * c2, "H/chi not a subgroup homomorphism");
            }
        }
        fread_exact(fc, &nP, 4, "short nP");
        fread_exact(fc, &nG, 4, "short nG");
        req(nP >= 1 && nP <= 1024 && nG >= 0 && nG <= nP, "invalid nP/nG");
        blks[b].nP = nP; blks[b].nG = nG;
        blks[b].O.resize(nP);
        for (int i = 0; i < nP; ++i) blks[b].O[i] = read_poly(fc, s_max);
        blks[b].HO.resize(nG);
        for (int i = 0; i < nG; ++i) {
            blks[b].HO[i] = read_poly(fc, s_max);
            FPoly po, diff;
            polyop_to_fpoly(blks[b].O[i], 0, 0, 1, po);
            comm_H_fpoly(po, U_num, U_den, diff);
            polyop_to_fpoly(blks[b].HO[i], 0, 0, -static_cast<__int128>(U_den), diff);
            req(fpoly_is_zero(diff), "[H, O_i] != HO_i in loc block");
        }
    }
    int64_t L0 = std::max<int64_t>(3, 2 * static_cast<int64_t>(s_max) + 3);

    int32_t n_Z = 0, n_eval = 0;
    fread_exact(fc, &n_Z, 4, "short n_Z");
    fread_exact(fc, &n_eval, 4, "short n_eval");
    req(n_Z >= 0 && n_Z <= 128 && n_eval >= 1 && n_eval <= 256, "invalid n_Z/n_eval");
    std::vector<LocZRec> zrecs(n_Z);
    for (int zi = 0; zi < n_Z; ++zi) {
        zrecs[zi].Zp.resize(static_cast<std::size_t>(K) * nb);
        zrecs[zi].Zh.resize(static_cast<std::size_t>(K) * nb);
        for (int j = 0; j < K; ++j) {
            for (int b = 0; b < nb; ++b) {
                zrecs[zi].Zp[j * nb + b] = read_z_f64(fc, blks[b].nG);
                zrecs[zi].Zh[j * nb + b] = read_z_f64(fc, blks[b].nG);
            }
        }
    }

    // Precompute certified sparse rows (Gp, Gh, Kp, Kh) in a single canonical J=0 D4
    // reduced basis (zero RREF, exact Iv coefficients, shared across all eval records).
    ResidualAcc proto;
    proto.init(0, 0, 0, 255);
    std::map<std::pair<int, uint64_t>, int32_t> ov2gid;
    std::vector<BasisInfo> binfo;
    auto get_gid = [&](int oid, uint64_t vk) -> int32_t {
        auto it = ov2gid.find({oid, vk});
        if (it != ov2gid.end()) return it->second;
        req(binfo.size() < static_cast<std::size_t>(INT32_MAX), "binfo size overflow");
        int32_t id = static_cast<int32_t>(binfo.size());
        const OrbitAcc& o = proto.orbs[oid];
        BasisInfo bi;
        bi.a = o.a; bi.ns = o.ns; bi.nt = o.nt;
        bi.dbl_s = o.dbl_s; bi.dbl_t = o.dbl_t;
        bi.rep_s = o.rep_s; bi.rep_t = o.rep_t;
        for (int i = 0; i < o.ns; ++i) bi.ds[i] = o.ds[i];
        for (int i = 0; i < o.nt; ++i) bi.dt[i] = o.dt[i];
        for (int i = 0; i < o.a; ++i) {
            uint8_t vi = static_cast<uint8_t>((vk >> (4 * i)) & 15);
            bi.diag[i] = {o.ds[o.u[i]], o.dt[vi]};
        }
        binfo.push_back(bi);
        ov2gid[{oid, vk}] = id;
        return id;
    };

    // Per-orbit cache mapping raw (oid, vk) to reduced (gid, Iv) terms.
    struct RawMap {
        std::vector<std::unordered_map<uint64_t, std::vector<std::pair<int32_t, Iv>>>> cache;
    } rm;
    auto add_diag_to_vec = [&](const Arrow* d, int a, Iv coef, std::vector<std::pair<int32_t, Iv>>& out) {
        if (coef.lo == 0.0 && coef.hi == 0.0) return;
        // Reuse proto.add into a single-entry tracking: actually record raw in proto?
        // Faster: canonicalize via proto's exact logic (J=0, D4).
        if (a == 0) {
            if (proto.orbs.empty()) proto.add(nullptr, 0, Iv(1.0));
            int32_t g0 = get_gid(0, 0);
            out.push_back({g0, coef});
            return;
        }
        Pt sS[MAXA]{}, sT[MAXA]{};
        for (int i = 0; i < a; ++i) { sS[i] = d[i].s; sT[i] = d[i].t; }
        isort(sS, a); isort(sT, a);
        for (int i = 0; i + 2 < a; ++i) if (sS[i] == sS[i + 2] || sT[i] == sT[i + 2]) return;
        STKey best{}, cand{}; bool have = false; int brv = 0, bg = 0;
        Pt bS[MAXA]{}, bT[MAXA]{}, cS[MAXA]{}, cT[MAXA]{};
        for (int rv = 0; rv < 2; ++rv) {
            const Pt* src = rv ? sT : sS; const Pt* tgt = rv ? sS : sT;
            for (int g = 0; g < 8; ++g) {
                for (int i = 0; i < a; ++i) { cS[i] = d4_act(src[i], g); cT[i] = d4_act(tgt[i], g); }
                isort(cS, a); isort(cT, a);
                ResidualAcc::make_key(cS, cT, a, 0, cand);
                if (!have || ResidualAcc::key_lt(cand, best, a)) {
                    have = true; best = cand; brv = rv; bg = g;
                    for (int i = 0; i < a; ++i) { bS[i] = cS[i]; bT[i] = cT[i]; }
                }
            }
        }
        auto it = proto.st_map.find(best);
        int oid;
        if (it == proto.st_map.end()) {
            oid = static_cast<int>(proto.orbs.size());
            OrbitAcc o; o.a = a;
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
            proto.orbs.push_back(std::move(o));
            proto.st_map[best] = oid;
        } else oid = it->second;
        if (rm.cache.size() <= static_cast<std::size_t>(oid)) rm.cache.resize(oid + 1);
        OrbitAcc& o = proto.orbs[oid];
        std::pair<uint8_t, uint8_t> pr[MAXA];
        for (int i = 0; i < a; ++i) {
            Pt ps = d4_act(brv ? d[i].t : d[i].s, bg);
            Pt pt = d4_act(brv ? d[i].s : d[i].t, bg);
            auto is = std::lower_bound(o.ds, o.ds + o.ns, ps);
            auto jt = std::lower_bound(o.dt, o.dt + o.nt, pt);
            req(is != o.ds + o.ns && *is == ps && jt != o.dt + o.nt && *jt == pt, "loc lookup");
            pr[i] = {static_cast<uint8_t>(is - o.ds), static_cast<uint8_t>(jt - o.dt)};
        }
        isort(pr, a);
        uint8_t v[MAXA]{};
        for (int i = 0; i < a; ++i) v[i] = pr[i].second;
        uint64_t vk = pack_vec(v, a);
        auto cit = rm.cache[oid].find(vk);
        if (cit == rm.cache[oid].end()) {
            o.raw.clear(); o.raw[vk] = Iv(1.0);
            auto red = proto.reduce_orbit(o);
            o.raw.clear();
            std::vector<std::pair<int32_t, Iv>> vec;
            for (const auto& kv : red) {
                if (kv.second.lo != 0.0 || kv.second.hi != 0.0)
                    vec.push_back({get_gid(oid, kv.first), kv.second});
            }
            cit = rm.cache[oid].emplace(vk, std::move(vec)).first;
        }
        for (const auto& kv : cit->second) out.push_back({kv.first, coef * kv.second});
    };
    // Ensure gid 0 is identity.
    { std::vector<std::pair<int32_t, Iv>> tmp; add_diag_to_vec(nullptr, 0, Iv(1.0), tmp); req(tmp[0].first == 0, "gid0"); }
    // Ensure n_0 is registered.
    std::vector<std::pair<int32_t, Iv>> n0_vec;
    { Arrow an{{0, 0}, {0, 0}}; add_diag_to_vec(&an, 1, Iv(1.0), n0_vec); }

    auto compact_iv = [](std::vector<std::pair<int32_t, Iv>>& v) {
        std::sort(v.begin(), v.end(), [](const auto& x, const auto& y) { return x.first < y.first; });
        std::size_t w = 0;
        for (std::size_t i = 0; i < v.size(); ) {
            int32_t id = v[i].first; Iv s(0.0);
            while (i < v.size() && v[i].first == id) { s += v[i].second; ++i; }
            if (s.lo != 0.0 || s.hi != 0.0) v[w++] = {id, s};
        }
        v.resize(w);
    };

    // Precompute CSR rows for Gp, Gh (upper tri, with factor 2 on i < j for Tr(X G)), and Kp, Kh (full nG x nG).
    std::vector<std::vector<SpRow>> Gp_r(nb), Gh_r(nb), Kp_r(nb), Kh_r(nb);
    Arrow M_sh[MAXA], acc[MAXA];
    for (int b = 0; b < nb; ++b) {
        const auto& bk = blks[b];
        Iv h_inv = iv::rat(1, static_cast<int64_t>(bk.H.size()));
        auto make_row = [&](const PolyOp& A, const PolyOp& B, bool is_p1, Iv sc_all) -> SpRow {
            SpRow sr;
            auto fn = [&](const Arrow* d, int nd, Iv c) { add_diag_to_vec(d, nd, c, sr.terms); };
            for (auto [g, ch] : bk.H) {
                Iv hc = (ch > 0) ? sc_all : (-sc_all);
                for (const auto& ta : A.terms) {
                    int nL = static_cast<int>(ta.L.size());
                    for (const auto& tb : B.terms) {
                        int nM = static_cast<int>(tb.L.size());
                        Iv c = hc * ta.c_iv * tb.c_iv;
                        Pt z0 = d4_act(tb.y0, g);
                        for (int k = 0; k < nM; ++k)
                            M_sh[k] = {d4_act(tb.L[k].s, g), d4_act(tb.L[k].t, g)};
                        if (!is_p1)
                            emit_P0({ta.y0, z0}, ta.L.data(), 0, nL, M_sh, nM, 0, acc, 0, false, c, fn);
                        else
                            emit_P1(ta.y0, z0, ta.L.data(), 0, nL, M_sh, nM, 0, acc, 0, false, c, fn);
                    }
                }
            }
            compact_iv(sr.terms);
            return sr;
        };
        std::size_t nt = static_cast<std::size_t>(bk.nP) * (bk.nP + 1) / 2;
        Gp_r[b].reserve(nt); Gh_r[b].reserve(nt);
        for (int i = 0; i < bk.nP; ++i) {
            for (int j = i; j < bk.nP; ++j) {
                Iv fac = (i == j) ? h_inv : (2.0 * h_inv);
                Gp_r[b].push_back(make_row(bk.O[i], bk.O[j], false, fac));
                Gh_r[b].push_back(make_row(bk.O[i], bk.O[j], true, fac));
            }
        }
        Kp_r[b].reserve(static_cast<std::size_t>(bk.nG) * bk.nG);
        Kh_r[b].reserve(static_cast<std::size_t>(bk.nG) * bk.nG);
        for (int i = 0; i < bk.nG; ++i) {
            for (int j = 0; j < bk.nG; ++j) {
                Kp_r[b].push_back(make_row(bk.O[i], bk.HO[j], false, h_inv));
                Kh_r[b].push_back(make_row(bk.O[i], bk.HO[j], true, -h_inv));
            }
        }
    }
    const std::size_t nM0 = binfo.size();

    // Map each basis element's D4-canonical sites for per-site D_y accumulation.
    std::map<Pt, int> site_map;
    auto get_sid = [&](Pt p) -> int {
        Pt cp = canon_d4_pt(p);
        auto it = site_map.find(cp);
        if (it != site_map.end()) return it->second;
        int id = static_cast<int>(site_map.size());
        site_map[cp] = id;
        return id;
    };
    struct DBnd { double w0; std::vector<std::pair<int, double>> dw; };
    std::vector<DBnd> dbnd(nM0);
    for (std::size_t m = 1; m < nM0; ++m) {
        const auto& bi = binfo[m];
        double ws = 0.5, wt = 0.5;
        const double wd = (bi.a >= 4) ? 1.0 : 2.0;
        const double wn = (bi.a >= 4) ? 0.25 : 0.125;
        if (bi.dbl_s && !bi.dbl_t) { ws = wd; wt = wn; }
        else if (!bi.dbl_s && bi.dbl_t) { ws = wn; wt = wd; }
        double w0 = 0.0;
        auto add_s = [&](bool dbl, Pt rep, const Pt* ds, int ns, double wside) {
            if (dbl) {
                dbnd[m].dw.push_back({get_sid(rep), iv::mul_up(wside, static_cast<double>(1 << ns))});
            } else {
                w0 = iv::add_up(w0, wside);
                for (int i = 0; i < bi.a; ++i)
                    dbnd[m].dw.push_back({get_sid(ds[i]), iv::mul_up(wside, static_cast<double>(1 << i))});
            }
        };
        add_s(bi.dbl_s, bi.rep_s, bi.ds, bi.ns, ws);
        add_s(bi.dbl_t, bi.rep_t, bi.dt, bi.nt, wt);
        dbnd[m].w0 = w0;
    }
    const std::size_t nSites = site_map.size();

    std::vector<EvalOut> outs;
    bool all_ok = true;
    std::vector<Iv> tri_buf;
    for (int ei = 0; ei < n_eval; ++ei) {
        int32_t zi1 = -1, zi2 = -1;
        fread_exact(fc, &zi1, 4, "short zi1");
        fread_exact(fc, &zi2, 4, "short zi2");
        req(zi1 >= -1 && zi1 < n_Z && zi2 >= -1 && zi2 < n_Z, "invalid zi");
        if (zi2 >= 0) req(zi1 >= 0, "zi2 without zi1");
        int64_t rats[10];
        fread_exact(fc, rats, sizeof(rats), "short eval rats");
        int64_t mu1n = rats[0], mu1d = rats[1], mu2n = rats[2], mu2d = rats[3];
        int64_t len = rats[4], led = rats[5], nun = rats[6], nud = rats[7];
        int64_t cbn = rats[8], cbd = rats[9];
        req(mu1d > 0 && mu2d > 0 && led > 0 && nud > 0 && cbd > 0 && len >= 0, "invalid eval rats");
        Iv mu1_iv = iv_rat_i64(mu1n, mu1d), mu2_iv = iv_rat_i64(mu2n, mu2d);
        Iv lam_e = iv_rat_i64(len, led), nu_n = iv_rat_i64(nun, nud), claim_b = iv_rat_i64(cbn, cbd);

        std::vector<std::vector<Iv>> Rj(K, std::vector<Iv>(nM0, Iv(0.0)));
        for (int j = 0; j < K; ++j) {
            for (const auto& kv : n0_vec) Rj[j][kv.first] += nodes[j] * kv.second;
            for (int b = 0; b < nb; ++b) {
                int nP = blks[b].nP, nG = blks[b].nG;
                read_psd_i32_upper(fc, nP, tri_buf);
                for (std::size_t p = 0; p < tri_buf.size(); ++p) {
                    Iv w = tri_buf[p];
                    if (w.lo == 0.0 && w.hi == 0.0) continue;
                    for (const auto& kv : Gp_r[b][p].terms) Rj[j][kv.first] += w * kv.second;
                }
                read_psd_i32_upper(fc, nP, tri_buf);
                for (std::size_t p = 0; p < tri_buf.size(); ++p) {
                    Iv w = tri_buf[p];
                    if (w.lo == 0.0 && w.hi == 0.0) continue;
                    for (const auto& kv : Gh_r[b][p].terms) Rj[j][kv.first] += w * kv.second;
                }
                if (nG == 0 || zi1 < 0) continue;
                auto add_z = [&](const LocZRec& zr, Iv mu_iv, double wt) {
                    const auto& Zp = zr.Zp[j * nb + b];
                    const auto& Zh = zr.Zh[j * nb + b];
                    Iv muw = mu_iv * wt;
                    for (int u = 0; u < nG; ++u) {
                        for (int v = 0; v < nG; ++v) {
                            std::size_t uv = static_cast<std::size_t>(u) * nG + v;
                            Iv wp = Zp[uv] * wt, wh = Zh[uv] * wt;
                            if (wp.lo != 0.0 || wp.hi != 0.0)
                                for (const auto& kv : Kp_r[b][uv].terms) Rj[j][kv.first] += wp * kv.second;
                            if (wh.lo != 0.0 || wh.hi != 0.0)
                                for (const auto& kv : Kh_r[b][uv].terms) Rj[j][kv.first] += wh * kv.second;
                        }
                        // +mu * Tr(Sym(Zp) Gp) - mu * Tr(Sym(Zh) Gh) (Gp_r/Gh_r include 2 on u < v).
                        for (int v = u; v < nG; ++v) {
                            std::size_t tp = static_cast<std::size_t>(u * nP - (u * (u - 1)) / 2 + (v - u));
                            Iv sp_ = (u == v) ? Zp[u * nG + u] : (0.5 * (Zp[u * nG + v] + Zp[v * nG + u]));
                            Iv sh_ = (u == v) ? Zh[u * nG + u] : (0.5 * (Zh[u * nG + v] + Zh[v * nG + u]));
                            Iv wp = sp_ * muw, wh = -(sh_ * muw);
                            if (wp.lo != 0.0 || wp.hi != 0.0)
                                for (const auto& kv : Gp_r[b][tp].terms) Rj[j][kv.first] += wp * kv.second;
                            if (wh.lo != 0.0 || wh.hi != 0.0)
                                for (const auto& kv : Gh_r[b][tp].terms) Rj[j][kv.first] += wh * kv.second;
                        }
                    }
                };
                if (zi2 < 0) add_z(zrecs[zi1], mu1_iv, 1.0);
                else { add_z(zrecs[zi1], mu2_iv, 0.5); add_z(zrecs[zi2], mu1_iv, 0.5); }
            }
        }

        // Choose exact double Theta_m (m >= 1), bound dR_{j,m} = R_{j,m} - Theta_m per node & site.
        std::vector<double> C_hi(K);
        for (int j = 0; j < K; ++j) {
            req(Rj[j][0].valid(), "invalid C_j");
            C_hi[j] = Rj[j][0].hi;
        }
        std::vector<double> r0_j(K, 0.0);
        std::vector<double> c_site(static_cast<std::size_t>(K) * nSites, 0.0);
        ResidualAcc ra_ti;
        ra_ti.init(1, 0, 0, 255);
        for (std::size_t m = 1; m < nM0; ++m) {
            double th = 0.0;
            for (int j = 0; j < K; ++j) th += pw[j] * Rj[j][m].mid_approx();
            req(iv::is_fin(th), "non-finite Theta_m");
            if (th != 0.0) ra_ti.add(binfo[m].diag, binfo[m].a, Iv(th));
            const auto& db = dbnd[m];
            for (int j = 0; j < K; ++j) {
                Iv dr = Rj[j][m] - Iv(th);
                req(dr.valid(), "invalid dR");
                double mag = dr.mag();
                if (mag == 0.0) continue;
                if (db.w0 > 0.0) r0_j[j] = iv::add_up(r0_j[j], iv::mul_up(mag, db.w0));
                double* cs = c_site.data() + static_cast<std::size_t>(j) * nSites;
                for (const auto& [sid, w] : db.dw) cs[sid] = iv::add_up(cs[sid], iv::mul_up(mag, w));
            }
        }
        double r0_max = 0.0;
        for (int j = 0; j < K; ++j) {
            C_hi[j] = iv::add_up(C_hi[j], r0_j[j]);
            r0_max = iv::dmax(r0_max, r0_j[j]);
        }
        double r1_loc = 0.0;
        for (std::size_t s = 0; s < nSites; ++s) {
            double mx = 0.0;
            for (int j = 0; j < K; ++j) mx = iv::dmax(mx, c_site[static_cast<std::size_t>(j) * nSites + s]);
            r1_loc = iv::add_up(r1_loc, mx);
        }

        // Bound omega_0(Theta - lam_e h_0 - nu_n n_0) from above.
        {
            Arrow an{{0, 0}, {0, 0}}, ah{{0, 0}, {1, 0}};
            Arrow ad[2] = {{{0, 0}, {0, 0}}, {{0, 0}, {0, 0}}};
            ra_ti.add(&an, 1, -nu_n);
            if (len > 0) {
                ra_ti.add(&ah, 1, 4.0 * lam_e);
                ra_ti.add(ad, 2, (-0.5) * U_iv * lam_e);
            }
        }
        Iv rem_1; std::vector<Iv> rem_2D; double r0_ti = 0.0; std::vector<double> r1_ti;
        std::size_t nb_ti = 0;
        ra_ti.finalize_per(rem_1, rem_2D, r0_ti, r1_ti, nb_ti);
        req(rem_1.valid() && rem_2D[0].valid() && iv::is_fin(r0_ti) &&
            iv::is_fin(r1_ti[0]) && iv::is_fin(r1_loc) && iv::is_fin(r0_max),
            "invalid finalized residual");
        double r1_tot = iv::add_up(r1_loc, r1_ti[0]);
        double d_coef_hi = iv::add_up(iv::mul_up(2.0, rem_2D[0].hi), r1_tot);
        req(iv::is_fin(r1_tot) && iv::is_fin(d_coef_hi), "non-finite D coefficient");
        Iv base_iv = rem_1 + nu_n * n_iv;
        double base_hi = iv::add_up(base_iv.hi, r0_ti);
        if (d_coef_hi > 0.0) {
            // 0 <= omega_0(D_0) <= n / 2.
            base_hi = iv::add_up(base_hi, iv::mul_up(d_coef_hi, iv::mul_up(0.5, n_iv.hi)));
        }

        double I_hi = 0.0, Vgp = 0.0;
        double J_hi = certify_max_J_sum(nodes, C_hi, J0, pi, I_hi, Vgp);
        double B_hi = iv::add_up(J_hi, base_hi);
        double I_tot = iv::add_up(I_hi, base_hi);
        double r0_tot = iv::add_up(r0_max, r0_ti);
        req(iv::is_fin(B_hi) && iv::is_fin(I_tot) && iv::is_fin(r0_tot) && claim_b.valid(),
            "non-finite B_hi");
        volatile double B_v = B_hi, I_v = I_tot, r0_v = r0_tot, r1_v = r1_tot, dc_v = d_coef_hi;
        volatile bool ok_v = (B_v <= claim_b.lo);
        bool ok = ok_v;
        if (!ok) all_ok = false;
        outs.push_back({ei, zi1, zi2, J0, mu1n, mu1d, mu2n, mu2d, len, led, cbn, cbd,
                        B_v, I_v, r0_v, r1_v, dc_v, ok});
    }

    uint8_t extra = 0;
    req(std::fread(&extra, 1, 1, fc) == 0 && std::feof(fc) && !std::ferror(fc),
        "trailing bytes or read error in certificate");
    std::fclose(fc);
    volatile bool all_ok_v = all_ok;
#if defined(__GNUC__) || defined(__clang__)
    asm volatile("" ::: "memory");
#endif
    req(iv::check_fenv_clean(), "FP exception, FTZ/DAZ, or rounding-mode corruption");
#if defined(__GNUC__) || defined(__clang__)
    asm volatile("" ::: "memory");
#endif

    std::fesetround(FE_TONEAREST);
    std::printf("H19L U=%lld/%lld n=%lld/%lld K=%d J0=%d nb=%d nM0=%zu nZ=%d nEval=%d L0=%lld\n",
                static_cast<long long>(U_num), static_cast<long long>(U_den),
                static_cast<long long>(n_num), static_cast<long long>(n_den),
                K, J0, nb, nM0, n_Z, n_eval, static_cast<long long>(L0));
    for (const auto& o : outs) {
        std::printf("EVAL %d z=(%d,%d) mu1=%lld/%lld mu2=%lld/%lld lam_e=%lld/%lld claim_b=%lld/%lld "
                    "B_hi=%.17g I_hi=%.17g r0=%.4e r1=%.4e dc=%.4e %s\n",
                    o.idx, o.zi1, o.zi2,
                    static_cast<long long>(o.mu1n), static_cast<long long>(o.mu1d),
                    static_cast<long long>(o.mu2n), static_cast<long long>(o.mu2d),
                    static_cast<long long>(o.len), static_cast<long long>(o.led),
                    static_cast<long long>(o.cbn), static_cast<long long>(o.cbd),
                    o.B_hi, o.I_hi, o.r0_max, o.r1_tot, o.d_coef_hi,
                    o.ok ? "OK" : "FAIL");
    }
    const bool final_ok = all_ok_v;
    std::printf("%s\n", final_ok ? "VERIFIED" : "NOT VERIFIED");
    return final_ok ? 0 : 1;
} catch (const std::exception& e) {
    fail(e.what());
} catch (...) {
    fail("unexpected exception");
}
