// verify_sd_gs.cpp: Standalone certified IEEE-754 FE_UPWARD verifier for H19P certificates
// (J-periodic plane-wave (S, D) + windowed ground-state K_p, K_h >= 0 SOS bounds
//  on the 2D square-lattice Hubbard model, supporting fixed-Z affine and quadratic
//  Bernstein mu-interval evaluation records).
//
// Compile:
//   g++ -O3 -std=c++17 -fwrapv -fno-lto -Wall -Wextra -c gram_i64.cpp -o gram_i64.o
//   g++ -O2 -std=c++17 -frounding-math -ffp-contract=off -mno-fma -mfpmath=sse -msse2
//       -fno-tree-vectorize -fno-tree-slp-vectorize -fno-lto -Wall -Wextra
//       verify_sd_gs.cpp gram_i64.o -o verify_sd_gs
//
// Usage: verify_sd_gs <cert.h19p> < <untrusted_factors_stream>
//   For each eval record and each k in IBZ(M_fine), reads from stdin:
//     int32 rp, int32 rm, int32 exp_shared, int64[D * rp], int64[D * rm]
//   with |u| <= 2^49, exp_shared in [-400, 100]. Computes P_+ = U_+ U_+^T and
//   P_- = U_- U_-^T via exact 2-limb int64 (including P_ll), subtracts P_+ - P_-
//   in exact __int128 before converting to Iv, and closes R = D_tilde - (P_+ - P_-)
//   via diagonal Gershgorin D_R = diag(sum_j |R_ij|) (so D_R +- R >= 0).
//
// Exit codes: 0 = VERIFIED, 1 = NOT VERIFIED, 2 = invalid CLI args.

#include "h19_common.hpp"

using namespace h19;

namespace {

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
        req(s > -(static_cast<__int128>(1) << 60) && s < (static_cast<__int128>(1) << 60),
            "poly coef overflow");
        int64_t s64 = static_cast<int64_t>(s);
        if (s64 != 0) {
            out += k;
            char buf[8]; std::memcpy(buf, &s64, 8); out.append(buf, 8);
        }
    }
    return out;
}

inline uint64_t pack_sabr(int sig, int a, int b, int rx, int ry) {
    return (static_cast<uint64_t>(static_cast<uint16_t>(a)) << 44) |
           (static_cast<uint64_t>(static_cast<uint16_t>(b)) << 30) |
           (static_cast<uint64_t>(static_cast<uint8_t>(sig)) << 22) |
           (static_cast<uint64_t>(static_cast<uint8_t>(rx + 128)) << 8) |
           static_cast<uint64_t>(static_cast<uint8_t>(ry + 128));
}

struct Entry { int16_t sig, a, b, rx, ry; int32_t mult; };
struct SpItem { int32_t ri, ab, eid; int8_t sg; };
struct IbzPt { int j1, j2, w; };
struct LTerm { int c, dx, dy; int64_t l_num; Iv l_iv; };  // l_num / 2^20

std::vector<IbzPt> build_ibz_per(int M, int J, int c1, int c2, const std::vector<int>& gs) {
    req(M >= 2 && M <= MAX_M, "invalid IBZ M");
    if (J > 1) req((c1 * M) % J == 0 && (c2 * M) % J == 0, "q not on M x M grid");
    int qx = (J > 1) ? imod((c1 * M) / J, M) : 0;
    int qy = (J > 1) ? imod((c2 * M) / J, M) : 0;
    std::vector<uint8_t> cov(static_cast<std::size_t>(M) * M, 0);
    std::vector<IbzPt> out;
    int64_t tot = 0;
    std::vector<std::pair<int, int>> orb;
    for (int j1 = 0; j1 < M; ++j1) {
        for (int j2 = 0; j2 < M; ++j2) {
            if (cov[static_cast<std::size_t>(j1) * M + j2]) continue;
            orb.clear();
            for (int g : gs) {
                auto [gx, gy] = d4_int(j1, j2, g);
                for (int m = 0; m < J; ++m) {
                    int x = imod(gx + m * qx, M);
                    int y = imod(gy + m * qy, M);
                    std::size_t ci = static_cast<std::size_t>(x) * M + y;
                    if (!cov[ci]) {
                        cov[ci] = 1;
                        orb.push_back({x, y});
                    }
                }
            }
            req(!orb.empty() && ((static_cast<int>(gs.size()) * J) % static_cast<int>(orb.size()) == 0),
                "invalid IBZ orbit size");
            out.push_back({j1, j2, static_cast<int>(orb.size())});
            tot += static_cast<int64_t>(orb.size());
        }
    }
    req(tot == static_cast<int64_t>(M) * M, "IBZ weight sum mismatch");
    return out;
}

std::vector<Iv> read_window_F1(FILE* fc, int w) {
    req(w >= 1 && w <= MAX_M, "invalid window width");
    std::vector<int64_t> v_int(static_cast<std::size_t>(w));
    fread_exact(fc, v_int.data(), static_cast<std::size_t>(w) * 8, "short v_int");
    unsigned __int128 F0_u = 0;
    for (int i = 0; i < w; ++i) {
        req(v_int[i] >= 0 && v_int[i] <= (1LL << 30), "v_int out of range");
        req(v_int[i] == v_int[w - 1 - i], "v_int not symmetric");
        F0_u += static_cast<unsigned __int128>(v_int[i]) * static_cast<unsigned __int128>(v_int[i]);
    }
    req(F0_u > 0, "zero window");
    Iv F0_iv = iv_from_u128(F0_u);
    std::vector<Iv> F1(static_cast<std::size_t>(w) + 1, Iv(0.0));
    for (int r = 0; r < w; ++r) {
        unsigned __int128 num = 0;
        for (int i = 0; i < w - r; ++i) {
            num += static_cast<unsigned __int128>(v_int[i]) * static_cast<unsigned __int128>(v_int[i + r]);
        }
        F1[r] = iv::div_pos(iv_from_u128(num), F0_iv);
    }
    return F1;
}

// In-place orthogonal involution R on reordered basis [fix_p, pa, fix_m, pb]
// (with pb already sign-flipped by pb_s): pairs (nfp + j) with (ne + nfm + j).
void to_eo_iv(std::vector<Iv>& M, int D, int nfp, int nfm, int np, Iv is2) {
    if (np == 0) return;
    const int p0 = nfp;
    const int p1 = nfp + np + nfm;
    for (int i = 0; i < D; ++i) {
        Iv* r = M.data() + static_cast<std::size_t>(i) * D;
        for (int j = 0; j < np; ++j) {
            Iv x = r[p0 + j], y = r[p1 + j];
            r[p0 + j] = (x + y) * is2;
            r[p1 + j] = (x - y) * is2;
        }
    }
    for (int i = 0; i < np; ++i) {
        Iv* ra = M.data() + static_cast<std::size_t>(p0 + i) * D;
        Iv* rb = M.data() + static_cast<std::size_t>(p1 + i) * D;
        for (int j = 0; j < D; ++j) {
            Iv x = ra[j], y = rb[j];
            ra[j] = (x + y) * is2;
            rb[j] = (x - y) * is2;
        }
    }
}

struct ZRec {
    int w_Z = 0;
    int R = 0;  // w_Z - 1
    int S = 0;  // 2*R + 1
    // Raw unscaled (S, S, DG, DG): zS = 0.5*(zp - zh), zD = 0.5*(zp + zh), already F_Z-windowed.
    std::vector<Iv> zS, zD;
};

struct EvalOut {
    int idx, zi1, zi2;
    int64_t mu1n, mu1d, mu2n, mu2d, len, led, cn, cd;
    double lb_lo, r0_hi, max_eta;
    int64_t L0;
    bool ok;
};

}  // namespace

int main(int argc, char** argv) try {
    if (argc != 2) {
        std::fprintf(stderr, "Usage: verify_sd_gs <cert.h19p>\n");
        return 2;
    }
    req(iv::init_upward(), "FE_UPWARD initialization failed");
#if defined(__GNUC__) || defined(__clang__)
    asm volatile("" ::: "memory");
#endif
    Iv pi = compute_pi();
    Iv is2 = inv_sqrt2_iv();

    FILE* fc = std::fopen(argv[1], "rb");
    req(fc != nullptr, "cannot open certificate file");
    int64_t file_sz = -1;
    if (std::fseek(fc, 0, SEEK_END) == 0) {
        long sz = std::ftell(fc);
        if (sz >= 0) file_sz = static_cast<int64_t>(sz);
        req(std::fseek(fc, 0, SEEK_SET) == 0, "cannot rewind certificate file");
    }

    int64_t hdr[6];
    fread_exact(fc, hdr, sizeof(hdr), "short header");
    req(hdr[0] == 0x48313950 && hdr[1] == 1, "bad H19P magic/version");
    int64_t U_num = hdr[2], U_den = hdr[3], n_num = hdr[4], n_den = hdr[5];
    req(U_den > 0 && U_den < (1LL << 20) && U_num > -(1LL << 20) && U_num < (1LL << 20), "invalid U");
    req(n_den > 0 && n_num >= 0 && static_cast<__int128>(n_num) <= 2 * static_cast<__int128>(n_den),
        "invalid n");
    Iv U_iv = iv_rat_i64(U_num, U_den);
    Iv n_iv = iv_rat_i64(n_num, n_den);

    int32_t jh[12];
    fread_exact(fc, jh, sizeof(jh), "short J header");
    const int J = jh[0], c1 = jh[1], c2 = jh[2], gmask = jh[3];
    int psh[8];
    for (int g = 0; g < 8; ++g) psh[g] = jh[4 + g];
    req(J >= 1 && J <= MAX_J, "invalid J");
    req((gmask >> 3) & 1, "gmask must contain inversion g=3");
    if (J > 1) {
        req(c1 >= 0 && c1 < J && c2 >= 0 && c2 < J, "c1,c2 out of range");
        for (int g = 0; g < 8; ++g) req(psh[g] >= 0 && psh[g] < J, "psh out of range");
        // Verify gcd(c1, c2, J) == 1 so q has exact order J and every sublattice is hit.
        int g0 = J;
        auto igcd = [](int a, int b) { while (b) { int t = a % b; a = b; b = t; } return a; };
        g0 = igcd(g0, igcd(c1, c2));
        req(g0 == 1, "gcd(c1, c2, J) must be 1");
    } else {
        req(c1 == 0 && c2 == 0, "J=1 requires c1=c2=0");
        for (int g = 0; g < 8; ++g) req(psh[g] == 0, "J=1 requires psh=0");
    }

    ResidualAcc sym_chk;
    sym_chk.init(J, c1, c2, gmask, psh);
    const std::vector<int>& gs = sym_chk.gs;
    auto chi = [&](int x, int y) { return sym_chk.chi(x, y); };
    auto g_phi = [&](int g, int s) { return sym_chk.g_phi(g, s); };

    // Objective: sum_{s=0}^{J-1} (obj_wn[s]/obj_wd[s]) * n_s, must be G-invariant.
    std::vector<int64_t> obj_wn(J), obj_wd(J);
    std::vector<Iv> obj_w(J);
    for (int s = 0; s < J; ++s) {
        fread_exact(fc, &obj_wn[s], 8, "short obj_wn");
        fread_exact(fc, &obj_wd[s], 8, "short obj_wd");
        req(obj_wd[s] > 0, "invalid obj_wd");
        obj_w[s] = iv_rat_i64(obj_wn[s], obj_wd[s]);
    }
    for (int g : gs) {
        for (int s = 0; s < J; ++s) {
            int t = g_phi(g, s);
            req(static_cast<__int128>(obj_wn[s]) * obj_wd[t] ==
                static_cast<__int128>(obj_wn[t]) * obj_wd[s],
                "objective not invariant under gmask/psh");
        }
    }

    int32_t N = 0, nG = 0;
    fread_exact(fc, &N, 4, "short N");
    fread_exact(fc, &nG, 4, "short nG");
    req(N >= 1 && nG >= 0 && nG <= N && static_cast<int64_t>(N) * J <= MAX_D, "invalid N/nG");
    const int D = N * J, DG = nG * J;
    const std::size_t DD = static_cast<std::size_t>(D) * D;

    // Read operators.
    std::vector<PolyOp> ops(N);
    std::unordered_map<std::string, int> op_idx;
    int s_max = 0;
    for (int i = 0; i < N; ++i) {
        int32_t nt = 0;
        fread_exact(fc, &nt, 4, "short nt");
        req(nt >= 1 && nt <= 256, "invalid nt");
        ops[i].terms.resize(nt);
        for (int m = 0; m < nt; ++m) {
            int64_t cn; int32_t cs, nL; int8_t yx, yy;
            fread_exact(fc, &cn, 8, "short cn");
            fread_exact(fc, &cs, 4, "short cs");
            fread_exact(fc, &yx, 1, "short yx");
            fread_exact(fc, &yy, 1, "short yy");
            fread_exact(fc, &nL, 4, "short nL");
            req(cs >= 0 && cs <= 20, "invalid cs");
            req(cn != 0 && cn > -(1LL << 24) && cn < (1LL << 24), "invalid cn");
            req(nL >= 0 && nL <= (MAXA - 1) / 2, "invalid nL");
            req(std::abs(static_cast<int>(yx)) <= 16 && std::abs(static_cast<int>(yy)) <= 16,
                "y0 out of range");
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
        for (int m1 = 0; m1 < nt; ++m1)
            for (int m2 = m1 + 1; m2 < nt; ++m2)
                req(!(ops[i].terms[m1].y0 == ops[i].terms[m2].y0 &&
                      ops[i].terms[m1].L == ops[i].terms[m2].L), "duplicate op term");
        auto uniq = [](std::vector<Pt>& v) {
            std::sort(v.begin(), v.end()); v.erase(std::unique(v.begin(), v.end()), v.end());
        };
        uniq(ops[i].srcs); uniq(ops[i].tgts);
        std::string kp = poly_key_exact(ops[i].terms, 1);
        std::string km = poly_key_exact(ops[i].terms, -1);
        req(!kp.empty() && !op_idx.count(kp) && !op_idx.count(km), "zero or duplicate op");
        op_idx[kp] = i;
    }

    // Verify signed G-closure of ops and ops[:nG].
    std::vector<std::array<int, 8>> perm(N), dperm(D);
    std::vector<std::array<int8_t, 8>> sgn(N), dsgn(D);
    for (int i = 0; i < N; ++i) {
        perm[i].fill(-1); sgn[i].fill(0);
        for (int g : gs) {
            std::vector<Term> gt = ops[i].terms;
            for (auto& t : gt) {
                t.y0 = d4_act(t.y0, g);
                for (auto& a : t.L) a = {d4_act(a.s, g), d4_act(a.t, g)};
            }
            auto itp = op_idx.find(poly_key_exact(gt, 1));
            if (itp != op_idx.end()) { perm[i][g] = itp->second; sgn[i][g] = 1; }
            else {
                auto itm = op_idx.find(poly_key_exact(gt, -1));
                req(itm != op_idx.end(), "ops not signed-G-closed");
                perm[i][g] = itm->second; sgn[i][g] = -1;
            }
            if (i < nG) req(perm[i][g] < nG, "G subspace not G-closed");
            for (int s = 0; s < J; ++s) {
                dperm[i * J + s][g] = perm[i][g] * J + g_phi(g, s);
                dsgn[i * J + s][g] = sgn[i][g];
            }
        }
    }

    // Read L_H and verify [H, O_b] == sum L_{bc}(d) T_d O_c in exact __int128 fermion monomials.
    std::vector<std::vector<LTerm>> L_H(nG);
    int r_L = 0;
    for (int b = 0; b < nG; ++b) {
        int32_t nl = 0;
        fread_exact(fc, &nl, 4, "short nl");
        req(nl >= 0 && nl <= 4096, "invalid nl");
        L_H[b].resize(nl);
        for (int k = 0; k < nl; ++k) {
            int32_t c, ls; int8_t dx, dy; int64_t ln;
            fread_exact(fc, &c, 4, "short L c");
            fread_exact(fc, &dx, 1, "short L dx");
            fread_exact(fc, &dy, 1, "short L dy");
            fread_exact(fc, &ln, 8, "short L ln");
            fread_exact(fc, &ls, 4, "short L ls");
            req(c >= 0 && c < N, "L c out of range");
            req(std::abs(static_cast<int>(dx)) <= 8 && std::abs(static_cast<int>(dy)) <= 8, "L d out of range");
            req(ls >= 0 && ls <= 20 && ln > -(1LL << 24) && ln < (1LL << 24), "invalid L coef");
            L_H[b][k] = {c, dx, dy, ln * (1LL << (20 - ls)), iv_from_i64(ln) * pow2_exact(-ls)};
            r_L = std::max(r_L, std::max(std::abs(static_cast<int>(dx)), std::abs(static_cast<int>(dy))));
        }
        // Common scale: 2^40 * U_den.
        FPoly pb, diff;
        polyop_to_fpoly(ops[b], 0, 0, static_cast<__int128>(1) << 20, pb);
        comm_H_fpoly(pb, U_num, U_den, diff);
        constexpr __int128 TLIM = static_cast<__int128>(1) << 100;
        constexpr __int128 DLIM = static_cast<__int128>(1) << 120;
        for (const auto& lt : L_H[b]) {
            // |l_num| < 2^44, U_den < 2^20: expand with -l_num then multiply by U_den with overflow guard.
            FPoly tmp;
            polyop_to_fpoly(ops[lt.c], lt.dx, lt.dy, -static_cast<__int128>(lt.l_num), tmp);
            for (const auto& kv : tmp) {
                if (kv.second == 0) continue;
                req(kv.second > -TLIM && kv.second < TLIM, "L_H term overflow");
                __int128& dst = diff[kv.first];
                dst += kv.second * static_cast<__int128>(U_den);
                req(dst > -DLIM && dst < DLIM, "L_H diff overflow");
            }
        }
        req(fpoly_is_zero(diff), "[H, O_b] != sum L_{bc}(d) T_d O_c");
    }

    // Inversion-adapted ordering [fix_p, pa, fix_m, pb] (inversion g = 3).
    std::vector<int> fp, fm, pa, pb;
    std::vector<int8_t> pb_s;
    for (int i = 0; i < D; ++i) {
        int j = dperm[i][3]; int8_t sa = dsgn[i][3];
        req(dperm[j][3] == i && dsgn[j][3] == sa, "inversion not involution");
        if (i == j) (sa > 0 ? fp : fm).push_back(i);
        else if (i < j) { pa.push_back(i); pb.push_back(j); pb_s.push_back(sa); }
    }
    const int nfp = static_cast<int>(fp.size()), nfm = static_cast<int>(fm.size()), np = static_cast<int>(pa.size());
    const int ne = nfp + np, no = nfm + np;
    const bool has_im = (ne > 0 && no > 0);
    req(ne + no == D, "eo count mismatch");
    std::vector<int> order, inv_order(D);
    std::vector<int8_t> bsgn_orig(D);
    for (int x : fp) { inv_order[x] = static_cast<int>(order.size()); order.push_back(x); bsgn_orig[x] = 1; }
    for (int x : pa) { inv_order[x] = static_cast<int>(order.size()); order.push_back(x); bsgn_orig[x] = 1; }
    for (int x : fm) { inv_order[x] = static_cast<int>(order.size()); order.push_back(x); bsgn_orig[x] = 1; }
    for (int k = 0; k < np; ++k) {
        int x = pb[k];
        inv_order[x] = static_cast<int>(order.size()); order.push_back(x); bsgn_orig[x] = pb_s[k];
    }

    // G-subspace eo indices ([0..ne) even, [ne..D) odd).
    std::vector<int> g_idx;
    int neG = 0;
    for (int e = 0; e < D; ++e) {
        if (order[e] < DG) {
            if (e < ne) ++neG;
            g_idx.push_back(e);
        }
    }
    req(static_cast<int>(g_idx.size()) == DG, "g_idx size mismatch");
    // Build exact real orthogonal R_G (DG x DG) in Iv: row m = eo col g_idx[m], col i = raw G index.
    std::vector<Iv> RG(static_cast<std::size_t>(DG) * DG, Iv(0.0));
    for (int m = 0; m < DG; ++m) {
        int e = g_idx[m];
        if (e < nfp) RG[m * DG + fp[e]] = Iv(1.0);
        else if (e < ne) {
            int k = e - nfp;
            RG[m * DG + pa[k]] = is2;
            RG[m * DG + pb[k]] = (pb_s[k] > 0) ? is2 : (-is2);
        } else if (e < ne + nfm) RG[m * DG + fm[e - ne]] = Iv(1.0);
        else {
            int k = e - ne - nfm;
            RG[m * DG + pa[k]] = is2;
            RG[m * DG + pb[k]] = (pb_s[k] > 0) ? (-is2) : is2;
        }
    }

    // Canonical orbit multiplicity for (sig, a, b, rx, ry) under G x {id, adjoint}.
    const int ngs2 = 2 * static_cast<int>(gs.size());
    auto canon_mult = [&](int sig, int a, int b, int rx, int ry) -> int {
        uint64_t self = pack_sabr(sig, a, b, rx, ry);
        int eq = 0; bool zero = false;
        for (int g : gs) {
            int ga = perm[a][g], gb = perm[b][g];
            int sg = static_cast<int>(sgn[a][g]) * static_cast<int>(sgn[b][g]);
            int gsig = g_phi(g, sig);
            auto [gx, gy] = d4_int(rx, ry, g);
            int gtau = (J > 1) ? imod(gsig + chi(gx, gy), J) : 0;
            uint64_t k1 = pack_sabr(gsig, ga, gb, gx, gy);
            if (k1 < self) return 0;
            if (k1 == self) { ++eq; if (sg < 0) zero = true; }
            uint64_t k2 = pack_sabr(gtau, gb, ga, -gx, -gy);
            if (k2 < self) return 0;
            if (k2 == self) { ++eq; if (sg < 0) zero = true; }
        }
        return zero ? -1 : (ngs2 / eq);
    };

    // Independently enumerate ALL potentially nonzero canonical A-orbits (srcs or tgts overlap).
    std::vector<int> a_min(N);
    for (int i = 0; i < N; ++i) {
        int mn = i;
        for (int g : gs) mn = std::min(mn, perm[i][g]);
        a_min[i] = mn;
    }
    std::vector<Entry> A_ent;
    std::vector<Pt> cand_r;
    int max_A_r = 0;
    for (int a = 0; a < N; ++a) {
        if (a_min[a] != a) continue;
        for (int b = 0; b < N; ++b) {
            if (a_min[b] < a) continue;
            cand_r.clear();
            for (Pt p : ops[a].srcs) for (Pt q : ops[b].srcs)
                cand_r.push_back({static_cast<int8_t>(p.x - q.x), static_cast<int8_t>(p.y - q.y)});
            for (Pt p : ops[a].tgts) for (Pt q : ops[b].tgts)
                cand_r.push_back({static_cast<int8_t>(p.x - q.x), static_cast<int8_t>(p.y - q.y)});
            std::sort(cand_r.begin(), cand_r.end());
            cand_r.erase(std::unique(cand_r.begin(), cand_r.end()), cand_r.end());
            for (Pt r : cand_r) {
                for (int sig = 0; sig < J; ++sig) {
                    int mult = canon_mult(sig, a, b, r.x, r.y);
                    if (mult <= 0) continue;
                    A_ent.push_back({static_cast<int16_t>(sig), static_cast<int16_t>(a),
                                     static_cast<int16_t>(b), r.x, r.y, mult});
                    max_A_r = std::max(max_A_r, std::max(std::abs(static_cast<int>(r.x)),
                                                         std::abs(static_cast<int>(r.y))));
                }
            }
        }
    }

    // Read Z-records and build exact F_Z-windowed, G-averaged (zS, zD) in raw unscaled coords.
    int32_t n_Z = 0, n_eval = 0;
    fread_exact(fc, &n_Z, 4, "short n_Z");
    fread_exact(fc, &n_eval, 4, "short n_eval");
    req(n_Z >= 0 && n_Z <= 128 && n_eval >= 1 && n_eval <= 256, "invalid n_Z/n_eval");
    std::vector<ZRec> zrecs(n_Z);
    const std::size_t DG2 = static_cast<std::size_t>(DG) * DG;
    for (int zi = 0; zi < n_Z; ++zi) {
        req(DG > 0, "Z record with nG == 0");
        int32_t MZ = 0, wZ = 0;
        fread_exact(fc, &MZ, 4, "short M_Z");
        fread_exact(fc, &wZ, 4, "short w_Z");
        req(MZ >= 2 && MZ <= MAX_M && wZ >= 1 && wZ <= 48, "invalid M_Z/w_Z");
        std::vector<Iv> FZ = read_window_F1(fc, wZ);
        std::vector<Iv> ctZ, stZ;
        build_trig_table(MZ, pi, ctZ, stZ);
        auto ibzZ = build_ibz_per(MZ, J, c1, c2, gs);
        const int R = wZ - 1, S = 2 * R + 1;
        const std::size_t SZ2 = static_cast<std::size_t>(S) * S;
        std::vector<Iv> zp0(SZ2 * DG2, Iv(0.0)), zh0(SZ2 * DG2, Iv(0.0));

        auto read_and_acc_Z = [&](const IbzPt& kp, std::vector<Iv>& z0) {
            int32_t rk = 0;
            fread_exact(fc, &rk, 4, "short Z rk");
            req(rk >= 0 && rk <= DG, "invalid Z rk");
            std::vector<double> V(static_cast<std::size_t>(DG) * rk);
            fread_exact(fc, V.data(), V.size() * 8, "short Z V");
            for (double x : V) req(iv::is_fin(x) && iv::dabs(x) < 1e50, "invalid Z V");
            const std::size_t nsk = static_cast<std::size_t>(DG) * (DG - 1) / 2;
            std::vector<double> sk(nsk);
            fread_exact(fc, sk.data(), nsk * 8, "short Z skew");
            for (double x : sk) req(iv::is_fin(x) && iv::dabs(x) < 1e50, "invalid Z skew");
            // Z_eo = V V^T + K_skew (Sym(Z_eo) >= 0, Skew(Z_eo) = -Skew(Z_eo)^T by construction).
            std::vector<Iv> Zeo(DG2, Iv(0.0));
            std::size_t sp = 0;
            for (int i = 0; i < DG; ++i) {
                for (int j = i; j < DG; ++j) {
                    double lo = 0.0, hi = 0.0;
                    for (int m = 0; m < rk; ++m) {
                        double a = V[static_cast<std::size_t>(i) * rk + m];
                        double b = V[static_cast<std::size_t>(j) * rk + m];
                        lo = iv::add_dn(lo, iv::mul_dn(a, b));
                        hi = iv::add_up(hi, iv::mul_up(a, b));
                    }
                    Iv sy(lo, hi);
                    if (i == j) Zeo[i * DG + j] = sy;
                    else {
                        Iv kv(sk[sp++]);
                        Zeo[i * DG + j] = sy + kv;
                        Zeo[j * DG + i] = sy - kv;
                    }
                }
            }
            // Z_c = U_G Z_eo U_G^H:
            //   Re(Z_c) = RG^T [[Z_ee, 0], [0, Z_oo]] RG
            //   Im(Z_c) = RG^T [[0, -Z_eo], [Z_oe, 0]] RG
            std::vector<Iv> tR(DG2, Iv(0.0)), tI(DG2, Iv(0.0));
            std::vector<Iv> ZcR(DG2, Iv(0.0)), ZcI(DG2, Iv(0.0));
            for (int m = 0; m < DG; ++m) {
                for (int n = 0; n < DG; ++n) {
                    Iv z = Zeo[m * DG + n];
                    if (z.lo == 0.0 && z.hi == 0.0) continue;
                    bool me = (m < neG), ne_ = (n < neG);
                    if (me == ne_) {
                        for (int j = 0; j < DG; ++j) {
                            Iv r = RG[n * DG + j];
                            if (r.lo != 0.0 || r.hi != 0.0) tR[m * DG + j] += z * r;
                        }
                    } else {
                        Iv zs = me ? (-z) : z;
                        for (int j = 0; j < DG; ++j) {
                            Iv r = RG[n * DG + j];
                            if (r.lo != 0.0 || r.hi != 0.0) tI[m * DG + j] += zs * r;
                        }
                    }
                }
            }
            for (int m = 0; m < DG; ++m) {
                for (int i = 0; i < DG; ++i) {
                    Iv r = RG[m * DG + i];
                    if (r.lo == 0.0 && r.hi == 0.0) continue;
                    for (int j = 0; j < DG; ++j) {
                        ZcR[i * DG + j] += r * tR[m * DG + j];
                        ZcI[i * DG + j] += r * tI[m * DG + j];
                    }
                }
            }
            Iv wk = iv::rat(kp.w, static_cast<int64_t>(MZ) * MZ);
            for (int rx = -R; rx <= R; ++rx) {
                for (int ry = -R; ry <= R; ++ry) {
                    int idx = imod(kp.j1 * rx + kp.j2 * ry, MZ);
                    Iv cw = ctZ[idx] * wk, sw = stZ[idx] * wk;
                    int cr = chi(rx, ry);
                    Iv* dst = z0.data() + (static_cast<std::size_t>(rx + R) * S + (ry + R)) * DG2;
                    for (int i = 0; i < DG; ++i) {
                        int si = i % J;
                        for (int j = 0; j < DG; ++j) {
                            if (J > 1 && imod((j % J) - si, J) != cr) continue;
                            int ij = i * DG + j;
                            dst[ij] += ZcR[ij] * cw + ZcI[ij] * sw;
                        }
                    }
                }
            }
        };

        for (const auto& kp : ibzZ) {
            read_and_acc_Z(kp, zp0);
            read_and_acc_Z(kp, zh0);
        }

        ZRec zr; zr.w_Z = wZ; zr.R = R; zr.S = S;
        zr.zS.assign(SZ2 * DG2, Iv(0.0));
        zr.zD.assign(SZ2 * DG2, Iv(0.0));
        Iv inv_2g = iv::rat(1, 2LL * static_cast<int64_t>(gs.size()));
        for (int g : gs) {
            for (int rx = -R; rx <= R; ++rx) {
                for (int ry = -R; ry <= R; ++ry) {
                    auto [gx, gy] = d4_int(rx, ry, g);
                    std::size_t so = (static_cast<std::size_t>(rx + R) * S + (ry + R)) * DG2;
                    std::size_t do_ = (static_cast<std::size_t>(gx + R) * S + (gy + R)) * DG2;
                    Iv fz = FZ[std::abs(rx)] * FZ[std::abs(ry)] * inv_2g;
                    for (int i = 0; i < DG; ++i) {
                        int gi = dperm[i][g]; int8_t si = dsgn[i][g];
                        for (int j = 0; j < DG; ++j) {
                            int gj = dperm[j][g];
                            Iv fs = (si * dsgn[j][g] > 0) ? fz : (-fz);
                            Iv p = zp0[so + i * DG + j], h = zh0[so + i * DG + j];
                            zr.zS[do_ + gi * DG + gj] += (p - h) * fs;
                            zr.zD[do_ + gi * DG + gj] += (p + h) * fs;
                        }
                    }
                }
            }
        }
        zrecs[zi] = std::move(zr);
    }

    // Reusable buffers across eval records.
    std::vector<Iv> Re(DD), Im(has_im ? DD : 1), S_eo(DD);
    std::vector<int64_t> u_buf, Pp_hh(DD), Pp_hl(DD), Pp_ll(DD), Pm_hh(DD), Pm_hl(DD), Pm_ll(DD), scr(DD);
    std::vector<int32_t> hi_buf, lo_buf;
    std::vector<double> row_sum(D);
    std::vector<EvalOut> outs;
    bool all_ok = true;
    int64_t L0_global = 3;

    // Precompute A_ent lookup by (rx, ry, raw_i, raw_j) for unwindowed CS_strip accumulation.
    req(A_ent.size() <= static_cast<std::size_t>(INT32_MAX), "A_ent size overflow");
    std::unordered_map<uint64_t, std::pair<int32_t, int8_t>> A_raw_map;
    for (std::size_t e = 0; e < A_ent.size(); ++e) {
        const Entry& en = A_ent[e];
        for (int g : gs) {
            int ga = perm[en.a][g], gb = perm[en.b][g];
            int8_t sg = static_cast<int8_t>(sgn[en.a][g] * sgn[en.b][g]);
            int gsig = g_phi(g, en.sig);
            auto [gx, gy] = d4_int(en.rx, en.ry, g);
            int gtau = (J > 1) ? imod(gsig + chi(gx, gy), J) : 0;
            A_raw_map[pack_sabr(gsig, ga, gb, gx, gy)] = {static_cast<int32_t>(e), sg};
            A_raw_map[pack_sabr(gtau, gb, ga, -gx, -gy)] = {static_cast<int32_t>(e), sg};
        }
    }

    for (int ei = 0; ei < n_eval; ++ei) {
        int32_t zi1 = -1, zi2 = -1;
        fread_exact(fc, &zi1, 4, "short zi1");
        fread_exact(fc, &zi2, 4, "short zi2");
        req(zi1 >= -1 && zi1 < n_Z && zi2 >= -1 && zi2 < n_Z, "invalid zi");
        if (zi2 >= 0) req(zi1 >= 0, "zi2 set without zi1");
        int64_t rats[10];
        fread_exact(fc, rats, sizeof(rats), "short eval rats");
        int64_t mu1n = rats[0], mu1d = rats[1], mu2n = rats[2], mu2d = rats[3];
        int64_t len = rats[4], led = rats[5], nun = rats[6], nud = rats[7];
        int64_t cln = rats[8], cld = rats[9];
        req(mu1d > 0 && mu2d > 0 && led > 0 && nud > 0 && cld > 0, "invalid eval denom");
        req(len >= 0, "lam_e must be non-negative");
        Iv mu1_iv = iv_rat_i64(mu1n, mu1d);
        Iv mu2_iv = iv_rat_i64(mu2n, mu2d);
        Iv lam_e = iv_rat_i64(len, led);
        Iv nu_n = iv_rat_i64(nun, nud);
        Iv claim_c = iv_rat_i64(cln, cld);

        int64_t bh[9];
        fread_exact(fc, bh, sizeof(bh), "short eval header");
        int64_t rho_D = bh[0], M_fine = bh[1], w = bh[2], d_shift = bh[3], sc_shift = bh[4];
        int64_t nD = bh[5], nA_hint = bh[6], M_E = bh[7], flags = bh[8];
        req(rho_D >= 0 && rho_D <= 32, "invalid rho_D");
        req(M_fine >= 4 && M_fine <= MAX_M, "invalid M_fine");
        req(d_shift >= 0 && d_shift <= 60 && sc_shift >= 0 && sc_shift <= 60, "invalid shift");
        req(nD >= 0 && nD <= 20000000 && nA_hint >= 0 && nA_hint <= 20000000, "invalid nD/nA_hint");
        req(M_E == 0 || (M_E >= 2 && M_E <= MAX_M), "invalid M_E");
        req(flags == 0 || flags == 1, "unsupported eval flags");

        int rho_Z = 0;
        if (zi1 >= 0) rho_Z = std::max(rho_Z, zrecs[zi1].R + r_L);
        if (zi2 >= 0) rho_Z = std::max(rho_Z, zrecs[zi2].R + r_L);
        int64_t rho_eff = std::max<int64_t>(rho_D, rho_Z);
        req(rho_eff <= MAX_R, "rho_eff exceeds MAX_R");
        req(w > rho_eff && w <= M_fine - rho_eff, "invalid w (need rho_eff < w <= M_fine - rho_eff)");
        req(max_A_r < w && M_fine > 2 * std::max<int64_t>(rho_eff, max_A_r), "M_fine too small");
        int64_t L0 = std::max<int64_t>({
            3,
            w + 2 * static_cast<int64_t>(s_max) + 2,
            2 * static_cast<int64_t>(s_max + r_L) + 1,
        });
        L0_global = std::max(L0_global, L0);

        std::vector<Iv> F1 = read_window_F1(fc, static_cast<int>(w));
        for (int r = 0; r <= rho_Z; ++r) req(F1[r].lo > 0.0, "F1(r) not strictly positive on rho_Z");

        // Operator scalings (length D, G-invariant).
        std::vector<int64_t> sc_int(D);
        fread_exact(fc, sc_int.data(), static_cast<std::size_t>(D) * 8, "short sc_int");
        double sc_pow = pow2_exact(-static_cast<int>(sc_shift));
        std::vector<Iv> sc(D);
        for (int i = 0; i < D; ++i) {
            req(sc_int[i] > 0, "non-positive sc_int");
            for (int g : gs) req(sc_int[dperm[i][g]] == sc_int[i], "sc not G-invariant");
            sc[i] = iv_from_i64(sc_int[i]) * sc_pow;
        }

        // Read D_ent (sig, a, b, rx, ry as int16[5], d_int as int64).
        if (file_sz >= 0) {
            long cur = std::ftell(fc);
            req(cur >= 0 && static_cast<int64_t>(cur) <= file_sz, "ftell failed");
            uint64_t need = static_cast<uint64_t>(nD) * 18ULL + 8ULL +
                            static_cast<uint64_t>(nA_hint) * 18ULL;
            req(need <= static_cast<uint64_t>(file_sz - static_cast<int64_t>(cur)),
                "nD/nA_hint exceeds remaining certificate size");
        }
        std::vector<Entry> D_ent(static_cast<std::size_t>(nD));
        std::vector<Iv> d_orb(static_cast<std::size_t>(nD));
        double d_pow = pow2_exact(-static_cast<int>(d_shift));
        std::vector<uint64_t> d_keys(static_cast<std::size_t>(nD));
        for (int64_t i = 0; i < nD; ++i) {
            int16_t h5[5]; int64_t dv;
            fread_exact(fc, h5, 10, "short D_ent");
            fread_exact(fc, &dv, 8, "short d_int");
            int sig = h5[0], a = h5[1], b = h5[2], rx = h5[3], ry = h5[4];
            req(sig >= 0 && sig < J && a >= 0 && a < N && b >= 0 && b < N, "D_ent out of range");
            req(std::abs(rx) <= rho_D && std::abs(ry) <= rho_D, "D_ent r exceeds rho_D");
            int mult = canon_mult(sig, a, b, rx, ry);
            req(mult > 0, "D_ent not canonical or self-cancelling");
            D_ent[i] = {h5[0], h5[1], h5[2], h5[3], h5[4], mult};
            d_orb[i] = iv_from_i64(dv) * d_pow;
            d_keys[i] = pack_sabr(sig, a, b, rx, ry);
        }
        std::sort(d_keys.begin(), d_keys.end());
        for (std::size_t i = 1; i < d_keys.size(); ++i) req(d_keys[i] != d_keys[i - 1], "dup D_ent");
        d_keys.clear(); d_keys.shrink_to_fit();

        // Skip untrusted A hint: float64 eps_w + nA_hint * (int16[5] + float64 = 18 bytes).
        {
            uint64_t rem_b = 8ULL + static_cast<uint64_t>(nA_hint) * 18ULL;
            uint8_t buf[4096];
            while (rem_b > 0) {
                std::size_t ch = static_cast<std::size_t>(std::min<uint64_t>(rem_b, sizeof(buf)));
                fread_exact(fc, buf, ch, "short A hint");
                rem_b -= ch;
            }
        }

        // Build rlist and expanded A_sp, D_sp in reordered basis.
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
            req(ents.size() <= static_cast<std::size_t>(INT32_MAX), "ents size overflow");
            std::vector<SpItem> out;
            for (std::size_t e = 0; e < ents.size(); ++e) {
                const Entry& en = ents[e];
                uint64_t seen[16]; int8_t seen_s[16]; int ns = 0;
                auto push = [&](int ii, int jj, int gx, int gy, int8_t sg) {
                    int ir = inv_order[ii], jr = inv_order[jj];
                    int8_t sgt = static_cast<int8_t>(sg * bsgn_orig[ii] * bsgn_orig[jj]);
                    uint64_t key = (static_cast<uint64_t>(ir) << 40) |
                                   (static_cast<uint64_t>(jr) << 24) |
                                   (static_cast<uint64_t>(static_cast<uint8_t>(gx + 128)) << 8) |
                                   static_cast<uint64_t>(static_cast<uint8_t>(gy + 128));
                    for (int k = 0; k < ns; ++k) {
                        if (seen[k] == key) { req(seen_s[k] == sgt, "orbit sign conflict"); return; }
                    }
                    seen[ns] = key; seen_s[ns] = sgt; ++ns;
                    out.push_back({get_ri(gx, gy), ir * D + jr, static_cast<int32_t>(e), sgt});
                };
                for (int g : gs) {
                    int ga = perm[en.a][g], gb = perm[en.b][g];
                    int8_t sg = static_cast<int8_t>(sgn[en.a][g] * sgn[en.b][g]);
                    int gsig = g_phi(g, en.sig);
                    auto [gx, gy] = d4_int(en.rx, en.ry, g);
                    int gtau = (J > 1) ? imod(gsig + chi(gx, gy), J) : 0;
                    int ii = ga * J + gsig, jj = gb * J + gtau;
                    push(ii, jj, gx, gy, sg);
                    push(jj, ii, -gx, -gy, sg);
                }
                req(ns == en.mult, "orbit mult mismatch");
            }
            std::sort(out.begin(), out.end(), [](const SpItem& x, const SpItem& y) { return x.ab < y.ab; });
            return out;
        };
        std::vector<SpItem> A_sp = expand(A_ent);
        std::vector<SpItem> D_sp = expand(D_ent);
        const int nR = static_cast<int>(rlist.size());
        std::vector<Iv> cr(nR), sr(nR);
        std::vector<Iv> acc_A(A_ent.size(), Iv(0.0));     // scaled, windowed by F
        std::vector<Iv> acc_A_cs(A_ent.size(), Iv(0.0));  // unscaled, unwindowed (from C_S)

        // Build CS_strip (accumulated directly into acc_A_cs) and G-averaged scaled CD_sc / F(r').
        const bool has_gs = (zi1 >= 0);
        const int SZ = has_gs ? (2 * rho_Z + 1) : 0;
        const std::size_t DGD = static_cast<std::size_t>(DG) * D;
        std::vector<Iv> CD_sc;
        if (has_gs) {
            const std::size_t SZ2 = static_cast<std::size_t>(SZ) * SZ;
            std::vector<Iv> CD_raw(SZ2 * DGD, Iv(0.0));
            auto add_z_contrib = [&](const ZRec& zr, Iv mu_iv, double wt) {
                int R = zr.R, S = zr.S;
                auto add_cs = [&](int rx, int ry, int i, int cp, Iv val) {
                    if (std::abs(rx) > max_A_r || std::abs(ry) > max_A_r) return;
                    if (val.lo == 0.0 && val.hi == 0.0) return;
                    int a = i / J, sig = i % J, c = cp / J;
                    if (J > 1) req(imod((cp % J) - sig, J) == chi(rx, ry), "CS sublattice mismatch");
                    auto it = A_raw_map.find(pack_sabr(sig, a, c, rx, ry));
                    if (it == A_raw_map.end()) return;  // zero or self-cancelling A-orbit
                    if (it->second.second > 0) acc_A_cs[it->second.first] += val;
                    else acc_A_cs[it->second.first] -= val;
                };
                Iv muw = mu_iv * wt;
                for (int rx = -R; rx <= R; ++rx) {
                    for (int ry = -R; ry <= R; ++ry) {
                        std::size_t so = (static_cast<std::size_t>(rx + R) * S + (ry + R)) * DG2;
                        std::size_t do0 = (static_cast<std::size_t>(rx + rho_Z) * SZ + (ry + rho_Z)) * DGD;
                        for (int i = 0; i < DG; ++i) {
                            for (int j = 0; j < DG; ++j) {
                                Iv zs = zr.zS[so + i * DG + j];
                                Iv zd = zr.zD[so + i * DG + j];
                                if (zs.lo != 0.0 || zs.hi != 0.0) add_cs(rx, ry, i, j, zs * muw);
                                if (zd.lo != 0.0 || zd.hi != 0.0) CD_raw[do0 + i * D + j] += zd * muw;
                            }
                        }
                        for (int b = 0; b < nG; ++b) {
                            for (const auto& lt : L_H[b]) {
                                int rpx = rx + lt.dx, rpy = ry + lt.dy;
                                std::size_t dop = (static_cast<std::size_t>(rpx + rho_Z) * SZ + (rpy + rho_Z)) * DGD;
                                int cd = chi(lt.dx, lt.dy);
                                Iv cw = lt.l_iv * wt;
                                for (int tau = 0; tau < J; ++tau) {
                                    int j = b * J + tau;
                                    int cp = lt.c * J + ((J > 1) ? imod(tau + cd, J) : 0);
                                    for (int i = 0; i < DG; ++i) {
                                        Iv zs = zr.zS[so + i * DG + j];
                                        Iv zd = zr.zD[so + i * DG + j];
                                        if (zs.lo != 0.0 || zs.hi != 0.0) add_cs(rpx, rpy, i, cp, zs * cw);
                                        if (zd.lo != 0.0 || zd.hi != 0.0) CD_raw[dop + i * D + cp] += zd * cw;
                                    }
                                }
                            }
                        }
                    }
                }
            };
            if (zi2 < 0) {
                add_z_contrib(zrecs[zi1], mu1_iv, 1.0);
            } else {
                // Exact Bernstein midpoint: 0.5 * (C(Z_1, mu_2) + C(Z_2, mu_1)).
                add_z_contrib(zrecs[zi1], mu2_iv, 0.5);
                add_z_contrib(zrecs[zi2], mu1_iv, 0.5);
            }
            // Average CD_raw over G (guarantees exact G- and I-equivariance even if L_H is non-unique),
            // divide by 2 * F(r') * sc[i] * sc[j] (includes the 0.5 symmetrization factor).
            CD_sc.assign(SZ2 * DGD, Iv(0.0));
            Iv inv_2g = iv::rat(1, 2LL * static_cast<int64_t>(gs.size()));
            for (int g : gs) {
                for (int rx = -rho_Z; rx <= rho_Z; ++rx) {
                    for (int ry = -rho_Z; ry <= rho_Z; ++ry) {
                        auto [gx, gy] = d4_int(rx, ry, g);
                        std::size_t so = (static_cast<std::size_t>(rx + rho_Z) * SZ + (ry + rho_Z)) * DGD;
                        std::size_t do_ = (static_cast<std::size_t>(gx + rho_Z) * SZ + (gy + rho_Z)) * DGD;
                        Iv Fr = iv::mul_nn(F1[std::abs(rx)], F1[std::abs(ry)]);
                        Iv fac = iv::div_pos(inv_2g, Fr);
                        for (int i = 0; i < DG; ++i) {
                            int gi = dperm[i][g]; int8_t si = dsgn[i][g];
                            for (int j = 0; j < D; ++j) {
                                Iv v = CD_raw[so + i * D + j];
                                if (v.lo == 0.0 && v.hi == 0.0) continue;
                                int gj = dperm[j][g];
                                Iv fv = (si * dsgn[j][g] > 0) ? (v * fac) : (-(v * fac));
                                CD_sc[do_ + gi * D + gj] += fv;
                            }
                        }
                    }
                }
            }
            for (int rx = -rho_Z; rx <= rho_Z; ++rx) {
                for (int ry = -rho_Z; ry <= rho_Z; ++ry) {
                    Iv* p = CD_sc.data() + (static_cast<std::size_t>(rx + rho_Z) * SZ + (ry + rho_Z)) * DGD;
                    for (int i = 0; i < DG; ++i) {
                        for (int j = 0; j < D; ++j) {
                            Iv& v = p[i * D + j];
                            if (v.lo == 0.0 && v.hi == 0.0) continue;
                            v = iv::div_pos(v, iv::mul_nn(sc[i], sc[j]));
                            // Also apply reordered-basis sign bsgn_orig[i] * bsgn_orig[j] once here.
                            if (bsgn_orig[i] * bsgn_orig[j] < 0) v = -v;
                        }
                    }
                }
            }
        }

        // Helper: transform symmetric S_eo back to reordered (Re, Im) and accumulate into acc_A.
        auto acc_S_to_A = [&](int j1, int j2, int M, Iv wk,
                              const std::vector<Iv>& ct, const std::vector<Iv>& st) {
            std::fill(Re.begin(), Re.end(), Iv(0.0));
            if (has_im) std::fill(Im.begin(), Im.end(), Iv(0.0));
            for (int i = 0; i < ne; ++i) {
                for (int j = 0; j < ne; ++j) Re[i * D + j] = S_eo[i * D + j];
                for (int j = ne; j < D; ++j) {
                    Iv v = S_eo[i * D + j];
                    Im[i * D + j] = -v;
                    Im[j * D + i] = v;
                }
            }
            for (int i = ne; i < D; ++i)
                for (int j = ne; j < D; ++j) Re[i * D + j] = S_eo[i * D + j];
            to_eo_iv(Re, D, nfp, nfm, np, is2);
            if (has_im) to_eo_iv(Im, D, nfp, nfm, np, is2);
            for (int ri = 0; ri < nR; ++ri) {
                int idx = imod(j1 * rlist[ri].x + j2 * rlist[ri].y, M);
                cr[ri] = ct[idx] * wk;
                sr[ri] = st[idx] * wk;
            }
            for (const auto& it : A_sp) {
                Iv val = cr[it.ri] * Re[it.ab];
                if (has_im) val += sr[it.ri] * Im[it.ab];
                if (it.sg > 0) acc_A[it.eid] += val;
                else acc_A[it.eid] -= val;
            }
        };

        // Optional E_coarse on IBZ(M_E) (same window F).
        if (M_E > 0) {
            int ME = static_cast<int>(M_E);
            std::vector<Iv> ctE, stE;
            build_trig_table(ME, pi, ctE, stE);
            auto ibzE = build_ibz_per(ME, J, c1, c2, gs);
            for (const auto& kp : ibzE) {
                int32_t rk = 0;
                fread_exact(fc, &rk, 4, "short E rk");
                req(rk >= 0 && rk <= D, "invalid E rk");
                if (rk == 0) continue;
                std::size_t nr = static_cast<std::size_t>(D) * rk;
                std::vector<double> Vk(nr);
                if (flags & 1) {
                    std::vector<uint32_t> vf(nr);
                    fread_exact(fc, vf.data(), nr * 4, "short E vf");
                    for (std::size_t t = 0; t < nr; ++t) {
                        req((vf[t] & 0x7f800000u) != 0x7f800000u, "non-finite E vf");
                        float fv;
                        std::memcpy(&fv, &vf[t], 4);
                        Vk[t] = static_cast<double>(fv);
                    }
                } else {
                    fread_exact(fc, Vk.data(), nr * 8, "short E Vk");
                }
                for (double x : Vk) req(iv::is_fin(x) && iv::dabs(x) < 1e100, "invalid E Vk");
                for (int i = 0; i < D; ++i) {
                    const double* vi = Vk.data() + static_cast<std::size_t>(i) * rk;
                    for (int j = i; j < D; ++j) {
                        const double* vj = Vk.data() + static_cast<std::size_t>(j) * rk;
                        double lo = 0.0, hi = 0.0;
                        for (int m = 0; m < rk; ++m) {
                            lo = iv::add_dn(lo, iv::mul_dn(vi[m], vj[m]));
                            hi = iv::add_up(hi, iv::mul_up(vi[m], vj[m]));
                        }
                        Iv eij(lo, hi);
                        S_eo[i * D + j] = eij;
                        S_eo[j * D + i] = eij;
                    }
                }
                acc_S_to_A(kp.j1, kp.j2, ME, iv::rat(kp.w, static_cast<int64_t>(ME) * ME), ctE, stE);
            }
        }

        // Stream over IBZ(M_fine) with 1D-separable cached CD_x(j1, ry, i, j).
        const int MF = static_cast<int>(M_fine);
        std::vector<Iv> ctF, stF;
        build_trig_table(MF, pi, ctF, stF);
        auto ibzF = build_ibz_per(MF, J, c1, c2, gs);
        int cached_j1 = -1;
        std::vector<Iv> CDxR, CDxI;
        if (has_gs) {
            CDxR.resize(static_cast<std::size_t>(SZ) * DGD);
            CDxI.resize(static_cast<std::size_t>(SZ) * DGD);
        }
        double max_eta = 0.0;

        auto read_one_gram = [&](int r, std::vector<int64_t>& hh,
                                 std::vector<int64_t>& hl, std::vector<int64_t>& ll) {
            std::size_t nr = static_cast<std::size_t>(D) * static_cast<std::size_t>(r);
            u_buf.resize(nr); hi_buf.resize(nr); lo_buf.resize(nr);
            fread_exact(stdin, u_buf.data(), nr * 8, "short factor data");
            split_u_2limb(u_buf.data(), nr, hi_buf.data(), lo_buf.data());
            req(gram_2limb_exact_upper(D, r, hi_buf.data(), lo_buf.data(),
                                       hh.data(), hl.data(), ll.data(), scr.data()),
                "gram_2limb_exact_upper failed");
        };

        for (const auto& kp : ibzF) {
            for (int ri = 0; ri < nR; ++ri) {
                int idx = imod(kp.j1 * rlist[ri].x + kp.j2 * rlist[ri].y, MF);
                cr[ri] = ctF[idx];
                sr[ri] = stF[idx];
            }
            std::fill(Re.begin(), Re.end(), Iv(0.0));
            if (has_im) std::fill(Im.begin(), Im.end(), Iv(0.0));
            for (const auto& it : D_sp) {
                Iv dv = (it.sg > 0) ? d_orb[it.eid] : (-d_orb[it.eid]);
                Re[it.ab] += dv * cr[it.ri];
                if (has_im) Im[it.ab] += dv * sr[it.ri];
            }
            if (has_gs) {
                if (kp.j1 != cached_j1) {
                    cached_j1 = kp.j1;
                    std::fill(CDxR.begin(), CDxR.end(), Iv(0.0));
                    std::fill(CDxI.begin(), CDxI.end(), Iv(0.0));
                    for (int rx = -rho_Z; rx <= rho_Z; ++rx) {
                        int ix = imod(kp.j1 * rx, MF);
                        Iv cx = ctF[ix], sx = stF[ix];
                        const Iv* src = CD_sc.data() + static_cast<std::size_t>(rx + rho_Z) * SZ * DGD;
                        for (std::size_t t = 0; t < static_cast<std::size_t>(SZ) * DGD; ++t) {
                            Iv v = src[t];
                            if (v.lo == 0.0 && v.hi == 0.0) continue;
                            CDxR[t] += v * cx;
                            CDxI[t] += v * sx;
                        }
                    }
                }
                for (int ry = -rho_Z; ry <= rho_Z; ++ry) {
                    int iy = imod(kp.j2 * ry, MF);
                    Iv cy = ctF[iy], sy = stF[iy];
                    const Iv* pR = CDxR.data() + static_cast<std::size_t>(ry + rho_Z) * DGD;
                    const Iv* pI = CDxI.data() + static_cast<std::size_t>(ry + rho_Z) * DGD;
                    for (int i = 0; i < DG; ++i) {
                        int ir = inv_order[i];
                        for (int j = 0; j < D; ++j) {
                            std::size_t t = static_cast<std::size_t>(i) * D + j;
                            Iv ar = pR[t], ai = pI[t];
                            if (ar.lo == 0.0 && ar.hi == 0.0 && ai.lo == 0.0 && ai.hi == 0.0) continue;
                            int jr = inv_order[j];
                            Iv vr = ar * cy - ai * sy;
                            Re[ir * D + jr] -= vr;
                            Re[jr * D + ir] -= vr;
                            if (has_im) {
                                Iv vi = ar * sy + ai * cy;
                                Im[ir * D + jr] -= vi;
                                Im[jr * D + ir] += vi;
                            }
                        }
                    }
                }
            }
            to_eo_iv(Re, D, nfp, nfm, np, is2);
            if (has_im) to_eo_iv(Im, D, nfp, nfm, np, is2);

            int32_t fh[3];
            fread_exact(stdin, fh, 12, "short factor header");
            int rp = fh[0], rm = fh[1], exp_s = fh[2];
            req(rp >= 0 && rp <= MAX_D && rm >= 0 && rm <= MAX_D, "invalid factor rank");
            req(exp_s >= -400 && exp_s <= 100, "invalid factor exp");
            read_one_gram(rp, Pp_hh, Pp_hl, Pp_ll);
            read_one_gram(rm, Pm_hh, Pm_hl, Pm_ll);
            double sc_p = pow2_exact(2 * exp_s);

            std::fill(row_sum.begin(), row_sum.end(), 0.0);
            for (int i = 0; i < D; ++i) {
                for (int j = i; j < D; ++j) {
                    std::size_t ij = static_cast<std::size_t>(i) * D + j;
                    __int128 pp = combine_gram_i128(Pp_hh[ij], Pp_hl[ij], Pp_ll[ij]);
                    __int128 pm = combine_gram_i128(Pm_hh[ij], Pm_hl[ij], Pm_ll[ij]);
                    Iv diff_iv = iv_from_i128(pp - pm) * sc_p;
                    Iv sum_iv = iv_from_i128(pp + pm) * sc_p;
                    Iv dij = (i < ne && j >= ne) ? (-Im[ij]) : Re[ij];
                    if (has_im) {
                        Iv zpart = (i < ne && j >= ne) ? Re[ij] : Im[ij];
                        req(zpart.lo <= 0.0 && zpart.hi >= 0.0, "D_eo imaginary part nonzero");
                    }
                    Iv rij = dij - diff_iv;
                    req(rij.valid(), "invalid R_ij");
                    double mag = rij.mag();
                    row_sum[i] = iv::add_up(row_sum[i], mag);
                    if (j != i) row_sum[j] = iv::add_up(row_sum[j], mag);
                    S_eo[ij] = sum_iv;
                    S_eo[static_cast<std::size_t>(j) * D + i] = sum_iv;
                }
            }
            double eta = 0.0;
            for (int i = 0; i < D; ++i) eta = iv::dmax(eta, row_sum[i]);
            req(iv::is_fin(eta) && eta >= 0.0, "invalid eta");
            max_eta = iv::dmax(max_eta, eta);
            for (int i = 0; i < D; ++i) S_eo[i * D + i] += Iv(row_sum[i]);

            acc_S_to_A(kp.j1, kp.j2, MF, iv::rat(kp.w, static_cast<int64_t>(MF) * MF), ctF, stF);
        }

        // Accumulate rem = obj_op + lam_e * h_0 - nu_n * n_avg - coeff_SOS.
        ResidualAcc ra;
        ra.init(J, c1, c2, gmask, psh);
        Iv inv_J = iv::rat(1, J);
        Arrow a_n{{0, 0}, {0, 0}}, a_hx{{0, 0}, {1, 0}}, a_hy{{0, 0}, {0, 1}};
        Arrow a_d[2] = {{{0, 0}, {0, 0}}, {{0, 0}, {0, 0}}};
        for (int s = 0; s < J; ++s) {
            ra.add(&a_n, 1, obj_w[s] - nu_n * inv_J, s);
            if (len > 0) {
                Iv leJ = lam_e * inv_J;
                ra.add(&a_hx, 1, (-2.0) * leJ, s);
                ra.add(&a_hy, 1, (-2.0) * leJ, s);
                ra.add(a_d, 2, 0.5 * U_iv * leJ, s);
            }
        }
        Arrow M_sh[MAXA], acc[MAXA];
        for (std::size_t e = 0; e < A_ent.size(); ++e) {
            const Entry& en = A_ent[e];
            int tau = (J > 1) ? imod(en.sig + chi(en.rx, en.ry), J) : 0;
            Iv Fr = iv::mul_nn(F1[std::abs(en.rx)], F1[std::abs(en.ry)]);
            Iv wt = -(acc_A[e] * Fr * sc[en.a * J + en.sig] * sc[en.b * J + tau] + acc_A_cs[e]);
            if (wt.lo == 0.0 && wt.hi == 0.0) continue;
            Pt r{static_cast<int8_t>(en.rx), static_cast<int8_t>(en.ry)};
            auto fn = [&](const Arrow* d, int nd, Iv c) { ra.add(d, nd, c, en.sig); };
            for (const auto& ta : ops[en.a].terms) {
                for (const auto& tb : ops[en.b].terms) {
                    Iv c = wt * ta.c_iv * tb.c_iv;
                    Pt z0 = add_pt(tb.y0, r);
                    int nM = static_cast<int>(tb.L.size());
                    req(nM <= MAXA, "M_sh overflow");
                    for (int j = 0; j < nM; ++j) M_sh[j] = {add_pt(tb.L[j].s, r), add_pt(tb.L[j].t, r)};
                    emit_P0({ta.y0, z0}, ta.L.data(), 0, static_cast<int>(ta.L.size()), M_sh, nM, 0, acc, 0, true, c, fn);
                    emit_P1(ta.y0, z0, ta.L.data(), 0, static_cast<int>(ta.L.size()), M_sh, nM, 0, acc, 0, true, c, fn);
                }
            }
        }
        for (std::size_t e = 0; e < D_ent.size(); ++e) {
            const Entry& en = D_ent[e];
            int tau = (J > 1) ? imod(en.sig + chi(en.rx, en.ry), J) : 0;
            Iv Fr = iv::mul_nn(F1[std::abs(en.rx)], F1[std::abs(en.ry)]);
            Iv wt = -(d_orb[e] * static_cast<double>(en.mult) * Fr * sc[en.a * J + en.sig] * sc[en.b * J + tau]);
            if (wt.lo == 0.0 && wt.hi == 0.0) continue;
            Pt r{static_cast<int8_t>(en.rx), static_cast<int8_t>(en.ry)};
            auto fn = [&](const Arrow* d, int nd, Iv c) { ra.add(d, nd, c, en.sig); };
            for (const auto& ta : ops[en.a].terms) {
                for (const auto& tb : ops[en.b].terms) {
                    Iv c = wt * ta.c_iv * tb.c_iv;
                    Pt z0 = add_pt(tb.y0, r);
                    int nM = static_cast<int>(tb.L.size());
                    req(nM <= MAXA, "M_sh overflow");
                    for (int j = 0; j < nM; ++j) M_sh[j] = {add_pt(tb.L[j].s, r), add_pt(tb.L[j].t, r)};
                    emit_P0({ta.y0, z0}, ta.L.data(), 0, static_cast<int>(ta.L.size()), M_sh, nM, 0, acc, 0, false, c, fn);
                    emit_P1(ta.y0, z0, ta.L.data(), 0, static_cast<int>(ta.L.size()), M_sh, nM, 0, acc, 0, false, -c, fn);
                }
            }
        }

        Iv rem_1;
        std::vector<Iv> rem_2D;
        double r0_hi = 0.0;
        std::vector<double> r1_hi;
        std::size_t n_basis = 0;
        ra.finalize_per(rem_1, rem_2D, r0_hi, r1_hi, n_basis);
        req(rem_1.valid() && iv::is_fin(r0_hi), "invalid finalized residual");

        // obj_op + lam_e * h_0 >= rem_1 + nu_n * n - r0_hi + sum_cp (2*rem_2D[cp] - r1_hi[cp]) * D_cp.
        // Using 0 <= D_cp <= 1 for every sublattice orbit cp:
        Iv base = rem_1 + nu_n * n_iv;
        double lb_lo = iv::sub_dn(base.lo, r0_hi);
        for (int cp = 0; cp < J; ++cp) {
            req(rem_2D[cp].valid() && iv::is_fin(r1_hi[cp]), "invalid D residual");
            double dc = iv::sub_dn(iv::mul_dn(2.0, rem_2D[cp].lo), r1_hi[cp]);
            req(iv::is_fin(dc), "non-finite D coefficient");
            if (dc < 0.0) lb_lo = iv::add_dn(lb_lo, dc);
        }
        req(iv::is_fin(lb_lo) && iv::is_fin(max_eta) && claim_c.valid(), "non-finite lb_lo");
        volatile double lb_v = lb_lo, r0_v = r0_hi, eta_v = max_eta;
        volatile bool ok_v = (lb_v >= claim_c.hi);
        bool ok = ok_v;
        if (!ok) all_ok = false;
        outs.push_back({ei, zi1, zi2, mu1n, mu1d, mu2n, mu2d, len, led, cln, cld, lb_v, r0_v, eta_v, L0, ok});
    }

    uint8_t extra = 0;
    req(std::fread(&extra, 1, 1, fc) == 0 && std::feof(fc) && !std::ferror(fc),
        "trailing bytes or read error in certificate");
    std::fclose(fc);
    req(std::fread(&extra, 1, 1, stdin) == 0 && std::feof(stdin) && !std::ferror(stdin),
        "trailing bytes or read error in factor stream");
    volatile bool all_ok_v = all_ok;
#if defined(__GNUC__) || defined(__clang__)
    asm volatile("" ::: "memory");
#endif
    req(iv::check_fenv_clean(), "FP exception, FTZ/DAZ, or rounding-mode corruption");
#if defined(__GNUC__) || defined(__clang__)
    asm volatile("" ::: "memory");
#endif

    std::fesetround(FE_TONEAREST);
    std::printf("H19P U=%lld/%lld n=%lld/%lld J=%d c=(%d,%d) gmask=%d N=%d nG=%d nA=%zu nZ=%d nEval=%d L0=%lld\n",
                static_cast<long long>(U_num), static_cast<long long>(U_den),
                static_cast<long long>(n_num), static_cast<long long>(n_den),
                J, c1, c2, gmask, N, nG, A_ent.size(), n_Z, n_eval, static_cast<long long>(L0_global));
    for (const auto& o : outs) {
        std::printf("EVAL %d z=(%d,%d) mu1=%lld/%lld mu2=%lld/%lld lam_e=%lld/%lld claim=%lld/%lld "
                    "lb_lo=%.17g r0=%.4e eta=%.4e L0=%lld %s\n",
                    o.idx, o.zi1, o.zi2,
                    static_cast<long long>(o.mu1n), static_cast<long long>(o.mu1d),
                    static_cast<long long>(o.mu2n), static_cast<long long>(o.mu2d),
                    static_cast<long long>(o.len), static_cast<long long>(o.led),
                    static_cast<long long>(o.cn), static_cast<long long>(o.cd),
                    o.lb_lo, o.r0_hi, o.max_eta, static_cast<long long>(o.L0),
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
