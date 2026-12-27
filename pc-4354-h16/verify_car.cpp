// Certified FE_UPWARD exact CAR-bath verifier for the K_{1,4}(lambda) vacancy bound
// (2D square-lattice half-filled Fermi-Hubbard model, L = 4 and L >= 5).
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
#include <utility>
#include <vector>

namespace {

using iv::Iv;
constexpr int64_t MAX_I53 = (int64_t(1) << 53) - 1;
constexpr int NIN = 256;   // 4 neighbor sites (1..4)
constexpr int NOUT = 1024; // 5 sites (0 = vacancy, 1..4 = neighbors)

inline int popcnt(int x) noexcept { return __builtin_popcount(static_cast<unsigned>(x)); }

inline uint64_t dbl_bits(double x) noexcept {
    uint64_t u = 0;
    std::memcpy(&u, &x, 8);
    return u;
}

inline Iv hull(Iv a, Iv b) noexcept {
    return Iv(iv::dmin(a.lo, b.lo), iv::dmax(a.hi, b.hi));
}

inline bool is_zero(Iv a) noexcept { return a.lo == 0.0 && a.hi == 0.0; }

bool sqrt_iv_pos(Iv x, Iv& out) noexcept {
    if (!x.valid() || !(x.lo > 0.0)) return false;
    double hi = 0.0;
    if (!iv::sqrt_up_checked(x.hi, hi) || !(hi > 0.0)) return false;
    double lo = iv::div_dn(x.lo, hi);
    if (!iv::is_fin(lo) || !(lo > 0.0) || !(lo <= hi)) return false;
    // Since hi >= sqrt(x.hi) >= sqrt(x.lo), lo <= x.lo / hi <= sqrt(x.lo).
    if (!(iv::mul_up(lo, lo) <= x.lo)) {
        for (int it = 0; it < 8 && !(iv::mul_up(lo, lo) <= x.lo); ++it) {
            uint64_t u = 0; std::memcpy(&u, &lo, 8);
            if (u == 0) return false;
            --u;
            std::memcpy(&lo, &u, 8);
        }
    }
    if (!(lo > 0.0) || !(lo <= hi) || !(iv::mul_up(lo, lo) <= x.lo) ||
        !(iv::mul_dn(hi, hi) >= x.hi)) return false;
    out = Iv(lo, hi);
    return true;
}

bool read_tok(char* buf, size_t cap) {
    int ch = std::getchar();
    while (ch == ' ' || ch == '\n' || ch == '\t' || ch == '\r') ch = std::getchar();
    if (ch == EOF) return false;
    size_t n = 0;
    while (ch != EOF && ch != ' ' && ch != '\n' && ch != '\t' && ch != '\r') {
        if (n + 1 >= cap) return false;
        buf[n++] = static_cast<char>(ch);
        ch = std::getchar();
    }
    buf[n] = '\0';
    return n > 0;
}

bool read_i53(int64_t& out) {
    char buf[32];
    if (!read_tok(buf, sizeof(buf))) return false;
    size_t i = 0;
    bool neg = false;
    if (buf[0] == '-') { neg = true; i = 1; }
    if (buf[i] == '\0') return false;
    if (buf[i] == '0') {
        if (neg || buf[i + 1] != '\0') return false;
        out = 0;
        return true;
    }
    int64_t v = 0;
    for (; buf[i] != '\0'; ++i) {
        if (buf[i] < '0' || buf[i] > '9') return false;
        int d = buf[i] - '0';
        if (v > (MAX_I53 - d) / 10) return false;
        v = v * 10 + d;
    }
    out = neg ? -v : v;
    return true;
}

bool read_rat(Iv& out, int64_t* num_out = nullptr, bool nonneg = false, bool pos = false) {
    int64_t p = 0, q = 0;
    if (!read_i53(p) || !read_i53(q) || q <= 0) return false;
    if (nonneg && p < 0) return false;
    if (pos && p <= 0) return false;
    out = iv::rat(p, q);
    if (!out.valid()) return false;
    if (num_out) *num_out = p;
    return true;
}

// Sparse real-exact operator on 5-site (or 4-site) Fock space, stored by column.
struct SpEntry { int r; double v; };
using SpMat = std::vector<std::vector<SpEntry>>;

SpMat make_c(int V, int site, int spin, bool dag) {
    const int dim = 1 << (2 * V);
    const int m = 2 * site + spin;
    const int bit = 1 << m;
    const int mask = bit - 1;
    SpMat A(dim);
    for (int st = 0; st < dim; ++st) {
        bool has = (st & bit) != 0;
        if (dag ? !has : has) {
            double sgn = (popcnt(st & mask) & 1) ? -1.0 : 1.0;
            A[st].push_back({st ^ bit, sgn});
        }
    }
    return A;
}

// Add S_a . S_b (exact dyadic entries +-0.25, +-0.5) to A (stored by column).
// In interleaved bit order (2*i, 2*i+1), S_a^+ = c_{a,0}^d c_{a,1} has sign +1
// (since bit 2*a < 2*a+1 and bit 2*a is empty when a is spin-down, and parity below 2*a cancels).
// Verify: on |dn_a> (bit 2a=0, 2a+1=1), c_{a,1} gives (-1)^p, c_{a,0}^d gives (-1)^p -> +1.
// On |up_a> (bit 2a=1, 2a+1=0), c_{a,0} gives (-1)^p, c_{a,1}^d gives (-1)^p -> +1.
// And S_a^\pm is even, so S_a^+ S_b^- has sign +1 identically with zero JW string.
void add_sdot(SpMat& A, int V, int a, int b, double scale) {
    const int dim = 1 << (2 * V);
    for (int st = 0; st < dim; ++st) {
        int oa = (st >> (2 * a)) & 3;
        int ob = (st >> (2 * b)) & 3;
        if ((oa != 1 && oa != 2) || (ob != 1 && ob != 2)) continue;
        if (oa == ob) {
            A[st].push_back({st, 0.25 * scale});
        } else {
            A[st].push_back({st, -0.25 * scale});
            int dst = st ^ (3 << (2 * a)) ^ (3 << (2 * b));
            A[st].push_back({dst, 0.5 * scale});
        }
    }
}

void compress_col(std::vector<SpEntry>& col) {
    std::sort(col.begin(), col.end(), [](const SpEntry& x, const SpEntry& y) { return x.r < y.r; });
    size_t w = 0;
    for (size_t i = 0; i < col.size(); ++i) {
        if (w > 0 && col[w - 1].r == col[i].r) col[w - 1].v += col[i].v;
        else col[w++] = col[i];
    }
    col.resize(w);
    col.erase(std::remove_if(col.begin(), col.end(), [](const SpEntry& x) { return x.v == 0.0; }), col.end());
}

// Add - (c_{a,s}^d c_{b,s} + c_{b,s}^d c_{a,s}) for s in {0, 1} (exact +-1 entries).
void add_neg_hop(SpMat& A, int V, int a, int b) {
    const int dim = 1 << (2 * V);
    for (int s = 0; s < 2; ++s) {
        int ma = 2 * a + s, mb = 2 * b + s;
        int lo = (ma < mb) ? ma : mb, hi = (ma < mb) ? mb : ma;
        int mid = ((1 << hi) - 1) ^ ((1 << (lo + 1)) - 1);
        for (int st = 0; st < dim; ++st) {
            int ha = (st >> ma) & 1, hb = (st >> mb) & 1;
            if (ha == hb) continue;
            double sgn = (popcnt(st & mid) & 1) ? -1.0 : 1.0;
            A[st].push_back({st ^ (1 << ma) ^ (1 << mb), -sgn});
        }
    }
}

struct IvEntry { int r; Iv v; };

void compress_iv(std::vector<IvEntry>& col) {
    std::sort(col.begin(), col.end(), [](const IvEntry& x, const IvEntry& y) { return x.r < y.r; });
    size_t w = 0;
    for (size_t i = 0; i < col.size(); ++i) {
        if (w > 0 && col[w - 1].r == col[i].r) col[w - 1].v += col[i].v;
        else col[w++] = col[i];
    }
    col.resize(w);
    col.erase(std::remove_if(col.begin(), col.end(), [](const IvEntry& x) { return is_zero(x.v); }), col.end());
}

// Apply exact sparse A to sparse Iv vector x, adding coef * (A x) into dst.
void add_sp_mul(const SpMat& A, const std::vector<IvEntry>& x, Iv coef, std::vector<IvEntry>& dst) {
    if (is_zero(coef)) return;
    for (const auto& xe : x) {
        Iv cx = coef * xe.v;
        for (const auto& ae : A[xe.r]) {
            dst.push_back({ae.r, cx * ae.v});
        }
    }
}

// Precomputed 5-site K_{1,4} operators and 4-site N metadata.
struct K14Geom {
    int ndh5[NOUT];
    int cj5[4][NOUT];
    int nu_n[NIN], nd_n[NIN], r_in[NIN], cj_n[4][NIN];
    std::vector<int> nblk[5][5]; // (uk, dk) -> k in 0..255
    SpMat Sd, T, T0, Tp;
    SpMat cd5[8]; // s*4 + j: c_{j+1, s}^d on 5 sites
    SpMat f4[8];  // s*4 + m: f_{m, s} on 4 bath sites
    double Oz[NIN * NIN]; // exact dyadic 2 * sum_{1<=a<b<=4} S_a . S_b

    void init() {
        for (int st = 0; st < NOUT; ++st) {
            int nd = 0;
            for (int i = 0; i < 5; ++i) {
                int ni = ((st >> (2 * i)) & 1) + ((st >> (2 * i + 1)) & 1);
                int c = (ni == 1) ? 0 : 1;
                nd += c;
                if (i >= 1) cj5[i - 1][st] = c;
            }
            ndh5[st] = nd;
        }
        for (int k = 0; k < NIN; ++k) {
            int u = 0, d = 0, r = 0;
            for (int j = 0; j < 4; ++j) {
                int uj = (k >> (2 * j)) & 1, dj = (k >> (2 * j + 1)) & 1;
                u += uj; d += dj;
                int c = (uj + dj == 1) ? 0 : 1;
                cj_n[j][k] = c; r += c;
            }
            nu_n[k] = u; nd_n[k] = d; r_in[k] = r;
            nblk[u][d].push_back(k);
        }
        Sd.assign(NOUT, {});
        T.assign(NOUT, {});
        for (int j = 1; j <= 4; ++j) {
            add_sdot(Sd, 5, 0, j, 1.0);
            add_neg_hop(T, 5, 0, j);
        }
        T0.assign(NOUT, {});
        Tp.assign(NOUT, {});
        for (int st = 0; st < NOUT; ++st) {
            compress_col(Sd[st]); // exact: sum of <= 4 multiples of 0.25 in [-1, 1]
            compress_col(T[st]);  // exact: distinct targets, +-1
            for (const auto& e : T[st]) {
                if (ndh5[e.r] == ndh5[st]) T0[st].push_back(e);
                else Tp[st].push_back(e);
            }
        }
        for (int s = 0; s < 2; ++s) {
            for (int j = 0; j < 4; ++j) {
                cd5[s * 4 + j] = make_c(5, j + 1, s, true);
                f4[s * 4 + j] = make_c(4, j, s, false);
            }
        }
        SpMat oz_sp(NIN);
        for (int a = 0; a < 4; ++a)
            for (int b = a + 1; b < 4; ++b)
                add_sdot(oz_sp, 4, a, b, 2.0);
        std::memset(Oz, 0, sizeof(Oz));
        for (int k = 0; k < NIN; ++k) {
            compress_col(oz_sp[k]); // exact: sum of <= 6 multiples of 0.5 in [-3, 3]
            for (const auto& e : oz_sp[k]) Oz[e.r * NIN + k] = e.v;
        }
    }
};

// Accumulate K^T * (op * K) into 256x256 Iv matrix out.
void accum_kt_op_k(const std::vector<std::vector<IvEntry>>& K,
                   const SpMat* op, const int* diag_op,
                   std::vector<Iv>& out) {
    // Build row-indexed view of K for fast sparse inner product.
    std::vector<std::vector<IvEntry>> Krow(NOUT);
    for (int k = 0; k < NIN; ++k)
        for (const auto& e : K[k]) Krow[e.r].push_back({k, e.v});
    std::vector<IvEntry> col;
    for (int k2 = 0; k2 < NIN; ++k2) {
        col.clear();
        if (op) {
            add_sp_mul(*op, K[k2], Iv(1.0), col);
            compress_iv(col);
        } else if (diag_op) {
            for (const auto& e : K[k2]) {
                int dv = diag_op[e.r];
                if (dv != 0) col.push_back({e.r, e.v * static_cast<double>(dv)});
            }
        } else {
            col = K[k2];
        }
        for (const auto& ce : col) {
            for (const auto& re : Krow[ce.r]) {
                out[re.r * NIN + k2] += re.v * ce.v;
            }
        }
    }
}

void sym_hull(std::vector<Iv>& M, int n) {
    for (int i = 0; i < n; ++i) {
        for (int j = i + 1; j < n; ++j) {
            Iv h = hull(M[i * n + j], M[j * n + i]);
            M[i * n + j] = h;
            M[j * n + i] = h;
        }
    }
}

// Verify 256x256 symmetric M is strictly block-diagonal in (nu_n, nd_n) and M > 0 on every block.
bool check_n_spd(const K14Geom& gm, const std::vector<Iv>& M, double& min_marg) {
    for (int i = 0; i < NIN; ++i) {
        for (int j = 0; j < NIN; ++j) {
            if (!M[i * NIN + j].valid()) return false;
            if ((gm.nu_n[i] != gm.nu_n[j] || gm.nd_n[i] != gm.nd_n[j]) && !is_zero(M[i * NIN + j]))
                return false;
        }
    }
    min_marg = 1.0;
    bool first = true;
    std::vector<Iv> blk;
    for (int u = 0; u <= 4; ++u) {
        for (int d = 0; d <= 4; ++d) {
            const auto& ks = gm.nblk[u][d];
            int n = static_cast<int>(ks.size());
            blk.resize(static_cast<size_t>(n) * n);
            for (int i = 0; i < n; ++i)
                for (int j = 0; j < n; ++j)
                    blk[i * n + j] = M[ks[i] * NIN + ks[j]];
            sym_hull(blk, n);
            double mg = 0.0, tau = 0.0;
            if (!cert::certify_dense_spd(n, blk, mg, tau) || !(mg > 0.0)) return false;
            if (first || mg < min_marg) { min_marg = mg; first = false; }
        }
    }
    return true;
}

// Certified lower bound m_lo on lambda_min(M restricted to r_in == r) via (uk, dk) blocks.
bool cert_min_eig_r(const K14Geom& gm, const std::vector<Iv>& M, int r, double& m_lo) {
    m_lo = 0.0;
    bool first = true;
    std::vector<int> ks;
    std::vector<Iv> blk, sh;
    for (int u = 0; u <= 4; ++u) {
        for (int d = 0; d <= 4; ++d) {
            ks.clear();
            for (int k : gm.nblk[u][d]) if (gm.r_in[k] == r) ks.push_back(k);
            int n = static_cast<int>(ks.size());
            if (n == 0) continue;
            blk.resize(static_cast<size_t>(n) * n);
            for (int i = 0; i < n; ++i)
                for (int j = 0; j < n; ++j)
                    blk[i * n + j] = M[ks[i] * NIN + ks[j]];
            sym_hull(blk, n);
            double mg = 0.0, tau = 0.0;
            if (!cert::certify_dense_spd(n, blk, mg, tau)) return false;
            double lo = mg;
            double hi = blk[0].hi;
            for (int i = 1; i < n; ++i) hi = iv::dmin(hi, blk[i * n + i].hi);
            if (hi < lo) hi = lo;
            sh.resize(blk.size());
            for (int it = 0; it < 14; ++it) {
                double mid = 0.5 * lo + 0.5 * hi;
                if (!(mid > lo && mid < hi)) break;
                sh = blk;
                for (int i = 0; i < n; ++i) sh[i * n + i] -= Iv(mid);
                if (cert::certify_dense_spd(n, sh, mg, tau) && mg > 0.0) {
                    lo = iv::add_dn(mid, mg);
                } else {
                    hi = mid;
                }
            }
            if (first || lo < m_lo) { m_lo = lo; first = false; }
        }
    }
    return !first && m_lo > 0.0;
}

// Certified upper bound on ||X||_2 for X: (uk, dk, r1) -> (uk+du, dk+dd, r2).
bool cert_op_norm_rr(const K14Geom& gm, const std::vector<Iv>& X,
                     int du, int dd, int r2, int r1, double& s_hi) {
    s_hi = 0.0;
    std::vector<int> k1, k2;
    std::vector<Iv> G, sh;
    for (int u = 0; u <= 4; ++u) {
        for (int d = 0; d <= 4; ++d) {
            int u2 = u + du, d2 = d + dd;
            if (u2 < 0 || u2 > 4 || d2 < 0 || d2 > 4) continue;
            k1.clear(); k2.clear();
            for (int k : gm.nblk[u][d]) if (gm.r_in[k] == r1) k1.push_back(k);
            for (int k : gm.nblk[u2][d2]) if (gm.r_in[k] == r2) k2.push_back(k);
            int n1 = static_cast<int>(k1.size()), n2 = static_cast<int>(k2.size());
            if (n1 == 0 || n2 == 0) continue;
            // Frobenius upper bound on ||X_blk||_2^2
            double f2 = 0.0;
            for (int i = 0; i < n2; ++i) {
                for (int j = 0; j < n1; ++j) {
                    const Iv& xij = X[k2[i] * NIN + k1[j]];
                    if (!xij.valid()) return false;
                    double mg = xij.mag();
                    if (mg > 0.0) f2 = iv::add_up(f2, iv::mul_up(mg, mg));
                }
            }
            if (!iv::is_fin(f2) || !(f2 >= 0.0)) return false;
            if (f2 == 0.0) continue;
            // Form smaller of X^T X (n1 x n1) and X X^T (n2 x n2)
            bool use_xtx = (n1 <= n2);
            int n = use_xtx ? n1 : n2;
            G.assign(static_cast<size_t>(n) * n, Iv(0.0));
            if (use_xtx) {
                for (int i = 0; i < n1; ++i)
                    for (int j = i; j < n1; ++j) {
                        Iv acc(0.0);
                        for (int p = 0; p < n2; ++p)
                            acc += X[k2[p] * NIN + k1[i]] * X[k2[p] * NIN + k1[j]];
                        G[i * n + j] = acc; G[j * n + i] = acc;
                    }
            } else {
                for (int i = 0; i < n2; ++i)
                    for (int j = i; j < n2; ++j) {
                        Iv acc(0.0);
                        for (int p = 0; p < n1; ++p)
                            acc += X[k2[i] * NIN + k1[p]] * X[k2[j] * NIN + k1[p]];
                        G[i * n + j] = acc; G[j * n + i] = acc;
                    }
            }
            double lo = 0.0, hi = f2;
            sh.resize(G.size());
            for (int it = 0; it < 12; ++it) {
                double mid = 0.5 * lo + 0.5 * hi;
                if (!(mid > lo && mid < hi)) break;
                for (size_t t = 0; t < G.size(); ++t) sh[t] = -G[t];
                for (int i = 0; i < n; ++i) sh[i * n + i] += Iv(mid);
                double mg = 0.0, tau = 0.0;
                if (cert::certify_dense_spd(n, sh, mg, tau) && mg > 0.0) hi = mid;
                else lo = mid;
            }
            double s = 0.0;
            if (!iv::sqrt_up_checked(hi, s)) return false;
            if (s > s_hi) s_hi = s;
        }
    }
    return true;
}

// Build exact closed-form L (4x4) with L L^T = G_0 (g_id=0: G_L5, g_id=1: G_L4).
bool build_L(int g_id, Iv L[4][4]) {
    Iv s0, s1, s2;
    if (g_id == 0) {
        // G_L5: eigs 5, 1, 3, 3 -> sqrt(5/4), 1/2, sqrt(3/2)
        if (!sqrt_iv_pos(Iv(1.25), s0) || !sqrt_iv_pos(Iv(1.5), s2)) return false;
        s1 = Iv(0.5);
    } else if (g_id == 1) {
        // G_L4: eigs 6, 2, 2, 2 -> sqrt(3/2), sqrt(1/2), 1
        if (!sqrt_iv_pos(Iv(1.5), s0) || !sqrt_iv_pos(Iv(0.5), s1)) return false;
        s2 = Iv(1.0);
    } else {
        return false;
    }
    const double u1[4] = {1.0, -1.0, 1.0, -1.0};
    const double u2[4] = {1.0, 0.0, -1.0, 0.0};
    const double u3[4] = {0.0, 1.0, 0.0, -1.0};
    for (int j = 0; j < 4; ++j) {
        L[j][0] = s0;
        L[j][1] = s1 * u1[j];
        L[j][2] = s2 * u2[j];
        L[j][3] = s2 * u3[j];
    }
    // Verify L L^T encloses exact integer G_0.
    for (int i = 0; i < 4; ++i) {
        for (int j = 0; j < 4; ++j) {
            Iv acc(0.0);
            for (int m = 0; m < 4; ++m) acc += L[i][m] * L[j][m];
            double gij = (i == j) ? 3.0 : ((g_id == 1 || ((i - j) & 1)) ? 1.0 : 0.0);
            if (!(acc.lo <= gij && gij <= acc.hi)) return false;
        }
    }
    return true;
}

// Certify Op = M_N (x) I_f - sum_{m,s} (F_{m,s} f_{m,s} + f_{m,s}^d F_{m,s}^d) > 0
// on a single (Nu, Nd) sector, using precomputed r-layer Barta d1_r[5] for r > r_cut.
bool cert_sector(const K14Geom& gm, const std::vector<Iv>& MN,
                 const std::vector<Iv> Fs[8],
                 int Nu, int Nd, int r_cut, const double d1_r[5],
                 double& marg_out, double& err_out, int& n0_out, int& pit_out) {
    // Enumerate (k, b) states in (Nu, Nd)
    std::vector<int> st_k, st_b;
    std::vector<int> idx_map(NIN * NIN, -1);
    for (int uk = 0; uk <= 4; ++uk) {
        int ub = Nu - uk;
        if (ub < 0 || ub > 4) continue;
        for (int dk = 0; dk <= 4; ++dk) {
            int db = Nd - dk;
            if (db < 0 || db > 4) continue;
            for (int k : gm.nblk[uk][dk]) {
                for (int b : gm.nblk[ub][db]) {
                    idx_map[k * NIN + b] = static_cast<int>(st_k.size());
                    st_k.push_back(k);
                    st_b.push_back(b);
                }
            }
        }
    }
    const int dim = static_cast<int>(st_k.size());
    if (dim == 0) { marg_out = 1.0; err_out = 0.0; n0_out = 0; pit_out = 0; return true; }

    // Partition into Q00 (r_in <= r_cut) and Q11 (r_in > r_cut).
    // If dim <= 300 or r_cut >= 4, put everything in Q00 (dense SPD).
    const int rc = (dim <= 300) ? 4 : r_cut;
    std::vector<int> is0(dim, 0), loc(dim, -1);
    int n0 = 0, n1 = 0;
    for (int p = 0; p < dim; ++p) {
        if (gm.r_in[st_k[p]] <= rc) { is0[p] = 1; loc[p] = n0++; }
        else { is0[p] = 0; loc[p] = n1++; }
    }
    if (n0 == 0) {
        // Entire sector lies in r_in > r_cut, already certified >= min d1_r > 0.
        double mn = d1_r[rc + 1];
        for (int p = 0; p < dim; ++p) mn = iv::dmin(mn, d1_r[gm.r_in[st_k[p]]]);
        if (!(mn > 0.0)) return false;
        marg_out = mn; err_out = 0.0; n0_out = 0; pit_out = 0;
        return true;
    }

    if (n0 > 2000) return false;

    std::vector<Iv> Q00(static_cast<size_t>(n0) * n0, Iv(0.0));
    std::vector<Iv> q11_d(n1, Iv(0.0));
    std::vector<std::vector<IvEntry>> q11_rows(n1);
    std::vector<std::vector<IvEntry>> t_cols(n0);
    std::vector<double> d1_lo(n1, 0.0);
    for (int p = 0; p < dim; ++p) {
        if (!is0[p]) d1_lo[loc[p]] = d1_r[gm.r_in[st_k[p]]];
    }

    auto add_sym = [&](int p, int q, Iv v) {
        if (is_zero(v)) return;
        if (p == q) {
            if (is0[p]) Q00[static_cast<size_t>(loc[p]) * n0 + loc[p]] += v;
            else q11_d[loc[p]] += v;
            return;
        }
        int a = is0[p], b = is0[q], lp = loc[p], lq = loc[q];
        if (a && b) {
            Q00[static_cast<size_t>(lp) * n0 + lq] += v;
            Q00[static_cast<size_t>(lq) * n0 + lp] += v;
        } else if (!a && !b) {
            q11_rows[lp].push_back({lq, v});
            q11_rows[lq].push_back({lp, v});
        } else if (!a && b) {
            t_cols[lq].push_back({lp, v});
        } else {
            t_cols[lp].push_back({lq, v});
        }
    };

    // 1. M_N (x) I_f (upper triangle k1 <= k2 within each (uk, dk) block)
    for (int uk = 0; uk <= 4; ++uk) {
        int ub = Nu - uk;
        if (ub < 0 || ub > 4) continue;
        for (int dk = 0; dk <= 4; ++dk) {
            int db = Nd - dk;
            if (db < 0 || db > 4) continue;
            const auto& ks = gm.nblk[uk][dk];
            const auto& bs = gm.nblk[ub][db];
            for (size_t i = 0; i < ks.size(); ++i) {
                int k1 = ks[i];
                for (size_t j = i; j < ks.size(); ++j) {
                    int k2 = ks[j];
                    Iv v = MN[k1 * NIN + k2];
                    if (is_zero(v)) continue;
                    for (int b : bs) {
                        add_sym(idx_map[k1 * NIN + b], idx_map[k2 * NIN + b], v);
                    }
                }
            }
        }
    }

    // 2. - sum_{s, m} (F_{m, s} f_{m, s} + f_{m, s}^d F_{m, s}^d)
    // f_{m, s} maps (k, b) -> (k, b') with sign (-1)^{uk+dk} * f_sgn (since bath bits are 8..15 > N bits 0..7).
    // F_{m, s} maps (uk, dk) -> (uk + 1 - s, dk + s), strictly distinct from (uk, dk), so p != q always.
    for (int uk = 0; uk <= 4; ++uk) {
        int ub = Nu - uk;
        if (ub < 0 || ub > 4) continue;
        for (int dk = 0; dk <= 4; ++dk) {
            int db = Nd - dk;
            if (db < 0 || db > 4) continue;
            const double par = ((uk + dk) & 1) ? -1.0 : 1.0;
            const auto& ks = gm.nblk[uk][dk];
            const auto& bs = gm.nblk[ub][db];
            for (int s = 0; s < 2; ++s) {
                int uk2 = uk + (1 - s), dk2 = dk + s;
                int ub2 = ub - (1 - s), db2 = db - s;
                if (uk2 > 4 || dk2 > 4 || ub2 < 0 || db2 < 0) continue;
                const auto& ks2 = gm.nblk[uk2][dk2];
                for (int m = 0; m < 4; ++m) {
                    const auto& Fm = Fs[s * 4 + m];
                    const auto& fm = gm.f4[s * 4 + m];
                    for (int k : ks) {
                        for (int k2 : ks2) {
                            Iv fv = Fm[k2 * NIN + k];
                            if (is_zero(fv)) continue;
                            Iv nfv = fv * (-par);
                            for (int b : bs) {
                                for (const auto& fe : fm[b]) {
                                    int p = idx_map[k * NIN + b];
                                    int q = idx_map[k2 * NIN + fe.r];
                                    add_sym(q, p, nfv * fe.v);
                                }
                            }
                        }
                    }
                }
            }
        }
    }

    sym_hull(Q00, n0);
    n0_out = n0;
    if (n1 == 0) {
        double tau = 0.0;
        err_out = 0.0; pit_out = 0;
        return cert::certify_dense_spd(n0, Q00, marg_out, tau) && marg_out > 0.0;
    }

    std::vector<int32_t> t_ptr(n0 + 1, 0), t_idx;
    std::vector<Iv> t_val;
    for (int j = 0; j < n0; ++j) {
        compress_iv(t_cols[j]);
        for (const auto& e : t_cols[j]) { t_idx.push_back(e.r); t_val.push_back(e.v); }
        t_ptr[j + 1] = static_cast<int32_t>(t_idx.size());
    }
    std::vector<int32_t> q_ptr(n1 + 1, 0), q_idx;
    std::vector<Iv> q_val;
    for (int i = 0; i < n1; ++i) {
        compress_iv(q11_rows[i]);
        for (const auto& e : q11_rows[i]) { q_idx.push_back(e.r); q_val.push_back(e.v); }
        q_ptr[i + 1] = static_cast<int32_t>(q_idx.size());
    }

    bool rw = false;
    std::vector<double> y_store;
    int p0 = 0, p1 = 0, p2 = 0;
    if (cert::certify_schur_spd(n0, n1, Q00, t_ptr, t_idx, t_val, q11_d, q_ptr, q_idx, q_val,
                                d1_lo, 0x1p-28, 120, marg_out, err_out, p0, &rw, &y_store)) {
        pit_out = p0; return true;
    }
    if (!rw) return false;
    if (cert::certify_schur_spd(n0, n1, Q00, t_ptr, t_idx, t_val, q11_d, q_ptr, q_idx, q_val,
                                d1_lo, 0x1p-42, 250, marg_out, err_out, p1, &rw, &y_store)) {
        pit_out = p0 + p1; return true;
    }
    if (!rw) return false;
    bool ok = cert::certify_schur_spd(n0, n1, Q00, t_ptr, t_idx, t_val, q11_d, q_ptr, q_idx, q_val,
                                      d1_lo, 0x1p-56, 500, marg_out, err_out, p2, nullptr, &y_store);
    pit_out = p0 + p1 + p2;
    return ok;
}

__attribute__((noinline)) int run_selftest() {
    if (!iv::check_fenv_clean()) return 1;
    Iv L0[4][4], L1[4][4];
    if (!build_L(0, L0) || !build_L(1, L1)) return 1;
    // Check certify_dense_spd accepts [[1, 1/2], [1/2, 1]] and rejects [[1, 1], [1, 1]].
    {
        double mg = 0.0, tau = 0.0;
        std::vector<Iv> a_ok = {Iv(1.0), Iv(0.5), Iv(0.5), Iv(1.0)};
        std::vector<Iv> a_bad = {Iv(1.0), Iv(1.0), Iv(1.0), Iv(1.0)};
        if (!cert::certify_dense_spd(2, a_ok, mg, tau) || !(mg > 0.0)) return 1;
        if (cert::certify_dense_spd(2, a_bad, mg, tau)) return 1;
    }
    // Check add_sdot matches explicit c_ops on all 16 states of 2 sites (0, 1):
    // S_0 . S_1 = Sz0 Sz1 + 0.5 (c0u^d c0d c1d^d c1u + c0d^d c0u c1u^d c1d).
    SpMat sd(16); add_sdot(sd, 2, 0, 1, 1.0);
    SpMat c0u = make_c(2, 0, 0, false), c0d = make_c(2, 0, 1, false);
    SpMat c1u = make_c(2, 1, 0, false), c1d = make_c(2, 1, 1, false);
    SpMat c0ud = make_c(2, 0, 0, true), c0dd = make_c(2, 0, 1, true);
    SpMat c1ud = make_c(2, 1, 0, true), c1dd = make_c(2, 1, 1, true);
    auto app = [](const SpMat& A, const std::vector<IvEntry>& v) {
        std::vector<IvEntry> o;
        add_sp_mul(A, v, Iv(1.0), o);
        compress_iv(o);
        return o;
    };
    for (int st = 0; st < 16; ++st) {
        std::vector<IvEntry> e0 = {{st, Iv(1.0)}}, ref;
        int sz0 = (st & 1) - ((st >> 1) & 1);
        int sz1 = ((st >> 2) & 1) - ((st >> 3) & 1);
        if (sz0 != 0 && sz1 != 0) ref.push_back({st, Iv(0.25 * static_cast<double>(sz0 * sz1))});
        for (const auto& x : app(c0ud, app(c0d, app(c1dd, app(c1u, e0))))) ref.push_back({x.r, x.v * 0.5});
        for (const auto& x : app(c0dd, app(c0u, app(c1ud, app(c1d, e0))))) ref.push_back({x.r, x.v * 0.5});
        compress_iv(ref);
        compress_col(sd[st]);
        if (ref.size() != sd[st].size()) return 1;
        for (size_t i = 0; i < ref.size(); ++i) {
            if (ref[i].r != sd[st][i].r || ref[i].v.lo != sd[st][i].v || ref[i].v.hi != sd[st][i].v) return 1;
        }
    }
    {
        volatile double s0 = L0[0][0].lo, s1 = L0[0][0].hi;
        (void)s0; (void)s1;
    }
    if (!iv::check_fenv_clean()) return 1;
    std::printf("CAR_SELFTEST OK %016llx %016llx\n",
                static_cast<unsigned long long>(dbl_bits(L0[0][0].lo)),
                static_cast<unsigned long long>(dbl_bits(L0[0][0].hi)));
    return 0;
}

__attribute__((noinline)) int run_worker(bool all_n) {
    if (!iv::check_fenv_clean()) return 1;
    char hdr[64];
    if (!read_tok(hdr, sizeof(hdr)) || std::strcmp(hdr, "MOTT_CAR_V1") != 0) return 1;
    int64_t n_cases = 0;
    if (!read_i53(n_cases) || n_cases < 0 || n_cases > 200) return 1;

    K14Geom gm;
    gm.init();
    bool all_ok = true;
    const int n_max = all_n ? 16 : 8;

    for (int64_t ci = 0; ci < n_cases; ++ci) {
        int64_t id = 0, w_den = 0, lam_den = 0, g_mode = 0;
        Iv U, w[6], lam[4], kap, v_cl, cu, ku, cj;
        if (!read_i53(id) || id < 0) return 1;
        if (!read_rat(U, nullptr, false, true)) return 1;
        if (!read_i53(w_den) || w_den <= 0) return 1;
        for (int i = 0; i < 6; ++i) {
            int64_t wi = 0; if (!read_i53(wi)) return 1;
            w[i] = iv::rat(wi, w_den);
        }
        if (!read_i53(lam_den) || lam_den <= 0) return 1;
        for (int j = 0; j < 4; ++j) {
            int64_t li = 0; if (!read_i53(li) || li < 0) return 1;
            lam[j] = iv::rat(li, lam_den);
        }
        if (!read_rat(kap, nullptr, true, false)) return 1;
        if (!read_rat(v_cl, nullptr, false, false)) return 1;
        if (!read_rat(cu, nullptr, true, false)) return 1;
        if (!read_rat(ku, nullptr, true, false)) return 1;
        if (!read_rat(cj, nullptr, true, false)) return 1;
        if (!read_i53(g_mode) || g_mode != 2) return 1;

        // Build 256x256 Kraus matrices from K_t = (w0 + w1 Sd + w2 Tp + w3 Tp Sd + w4 T0 + w5 T0 Sd) c_{0,t}^d
        std::vector<Iv> G(NIN * NIN), TN(NIN * NIN), TT(NIN * NIN);
        std::vector<Iv> TCJ[4], TC[8];
        for (int j = 0; j < 4; ++j) TCJ[j].assign(NIN * NIN, Iv(0.0));
        for (int t = 0; t < 8; ++t) TC[t].assign(NIN * NIN, Iv(0.0));

        for (int t = 0; t < 2; ++t) {
            std::vector<std::vector<IvEntry>> Kt(NIN);
            for (int k = 0; k < NIN; ++k) {
                // c_{0, t}^d |0_0, k> = |(k << 2) | (1 << t)> with sign +1 (bits 0, 1 are both 0).
                std::vector<IvEntry> x0 = {{(k << 2) | (1 << t), Iv(1.0)}};
                std::vector<IvEntry> sx;
                add_sp_mul(gm.Sd, x0, Iv(1.0), sx);
                compress_iv(sx);
                auto& col = Kt[k];
                if (!is_zero(w[0])) col.push_back({x0[0].r, w[0]});
                if (!is_zero(w[1])) for (const auto& e : sx) col.push_back({e.r, w[1] * e.v});
                add_sp_mul(gm.Tp, x0, w[2], col);
                add_sp_mul(gm.Tp, sx, w[3], col);
                add_sp_mul(gm.T0, x0, w[4], col);
                add_sp_mul(gm.T0, sx, w[5], col);
                compress_iv(col);
            }
            accum_kt_op_k(Kt, nullptr, nullptr, G);
            accum_kt_op_k(Kt, nullptr, gm.ndh5, TN);
            accum_kt_op_k(Kt, &gm.T, nullptr, TT);
            for (int j = 0; j < 4; ++j) accum_kt_op_k(Kt, nullptr, gm.cj5[j], TCJ[j]);
            for (int q = 0; q < 8; ++q) accum_kt_op_k(Kt, &gm.cd5[q], nullptr, TC[q]);
        }
        sym_hull(G, NIN); sym_hull(TN, NIN); sym_hull(TT, NIN);
        for (int j = 0; j < 4; ++j) sym_hull(TCJ[j], NIN);

        const char* reason = "none";
        bool ok = true;
        double min_mg = 1.0, max_er = 0.0, mg_tmp = 0.0;
        int max_n0 = 0, tot_pit = 0, max_rc = 0;

        // 1. Check G > 0
        {
            if (!check_n_spd(gm, G, mg_tmp)) { ok = false; reason = "G_spd"; }
            else min_mg = iv::dmin(min_mg, mg_tmp);
        }
        // 2. Check U-slope: cu * G - (0.5 * TN - 0.25 * {G, r_in} - ku * Oz) > 0
        if (ok) {
            std::vector<Iv> S(NIN * NIN);
            for (int i = 0; i < NIN; ++i)
                for (int j = 0; j < NIN; ++j) {
                    int p = i * NIN + j;
                    Iv dU = TN[p] * 0.5 - G[p] * (0.25 * static_cast<double>(gm.r_in[i] + gm.r_in[j]));
                    S[p] = cu * G[p] - dU + ku * gm.Oz[p];
                }
            if (!check_n_spd(gm, S, mg_tmp)) { ok = false; reason = "cu_spd"; }
            else min_mg = iv::dmin(min_mg, mg_tmp);
        }
        // 3. Check u_ext slope: cj * G - (TCJ[j] - 0.5 * {G, c_j}) > 0 for j = 0..3
        for (int j = 0; ok && j < 4; ++j) {
            std::vector<Iv> S(NIN * NIN);
            for (int a = 0; a < NIN; ++a)
                for (int b = 0; b < NIN; ++b) {
                    int p = a * NIN + b;
                    Iv dj = TCJ[j][p] - G[p] * (0.5 * static_cast<double>(gm.cj_n[j][a] + gm.cj_n[j][b]));
                    S[p] = cj * G[p] - dj;
                }
            if (!check_n_spd(gm, S, mg_tmp)) { ok = false; reason = "cj_spd"; }
            else min_mg = iv::dmin(min_mg, mg_tmp);
        }
        // 4. Build M_N = 0.5*{G, hd} - (0.5*U*TN + TT) - kap*Oz - v_cl*G
        //    and D_{j,s} = 0.5*{G, c_{j,s}^d} + TC_{j,s}.
        std::vector<Iv> MN(NIN * NIN);
        std::vector<Iv> Ds[8];
        if (ok) {
            Iv hd[NIN];
            for (int k = 0; k < NIN; ++k) {
                hd[k] = U * (0.5 * static_cast<double>(gm.r_in[k]));
                for (int j = 0; j < 4; ++j) if (gm.cj_n[j][k]) hd[k] += lam[j];
            }
            for (int i = 0; i < NIN; ++i) {
                for (int j = 0; j < NIN; ++j) {
                    int p = i * NIN + j;
                    MN[p] = G[p] * ((hd[i] + hd[j]) * 0.5 - v_cl)
                          - TN[p] * (U * 0.5) - TT[p] - kap * gm.Oz[p];
                    if ((gm.nu_n[i] != gm.nu_n[j] || gm.nd_n[i] != gm.nd_n[j]) && !is_zero(MN[p])) {
                        ok = false; reason = "MN_blk";
                    }
                }
            }
            sym_hull(MN, NIN);
            for (int s = 0; s < 2; ++s) {
                for (int j = 0; j < 4; ++j) {
                    int q = s * 4 + j;
                    Ds[q] = TC[q];
                    for (int k = 0; k < NIN; ++k) {
                        for (const auto& e : gm.cd5[q][k << 2]) {
                            int kp = e.r >> 2;
                            double hv = 0.5 * e.v;
                            // 0.5 * (G * c^d)[i, k] += 0.5 * G[i, kp] * e.v
                            for (int i = 0; i < NIN; ++i)
                                if (!is_zero(G[i * NIN + kp])) Ds[q][i * NIN + k] += G[i * NIN + kp] * hv;
                            // 0.5 * (c^d * G)[kp, i] += 0.5 * e.v * G[k, i]
                            for (int i = 0; i < NIN; ++i)
                                if (!is_zero(G[k * NIN + i])) Ds[q][kp * NIN + i] += G[k * NIN + i] * hv;
                        }
                    }
                    // Verify exact (nu, nd) selection rule
                    for (int i = 0; i < NIN; ++i)
                        for (int k = 0; k < NIN; ++k)
                            if (!is_zero(Ds[q][i * NIN + k]) &&
                                (gm.nu_n[i] != gm.nu_n[k] + (1 - s) || gm.nd_n[i] != gm.nd_n[k] + s)) {
                                ok = false; reason = "D_blk";
                            }
                }
            }
        }

        // 5. Certify for both G_0 in {G_L5, G_L4} (g_mode == 2).
        for (int gid = 0; ok && gid < 2; ++gid) {
            Iv L[4][4];
            if (!build_L(gid, L)) { ok = false; reason = "build_L"; break; }
            std::vector<Iv> Fs[8];
            for (int s = 0; s < 2; ++s) {
                for (int m = 0; m < 4; ++m) {
                    Fs[s * 4 + m].assign(NIN * NIN, Iv(0.0));
                    for (int j = 0; j < 4; ++j) {
                        if (is_zero(L[j][m])) continue;
                        for (int p = 0; p < NIN * NIN; ++p)
                            if (!is_zero(Ds[s * 4 + j][p]))
                                Fs[s * 4 + m][p] += L[j][m] * Ds[s * 4 + j][p];
                    }
                }
            }
            // Compute r-layer lower bounds m_r and coupling upper bounds a_{r, r'} for r in 1..4
            double mr[5] = {0, 0, 0, 0, 0};
            bool mr_ok[5] = {false, false, false, false, false};
            for (int r = 1; r <= 4; ++r) mr_ok[r] = cert_min_eig_r(gm, MN, r, mr[r]);
            double arr[5][5] = {};
            for (int r = 1; ok && r <= 4; ++r) {
                for (int rp = r; ok && rp <= 4; ++rp) {
                    double acc = 0.0;
                    if (r != rp) {
                        double sm = 0.0;
                        if (!cert_op_norm_rr(gm, MN, 0, 0, r, rp, sm)) { ok = false; reason = "norm"; break; }
                        acc = iv::add_up(acc, sm);
                    }
                    for (int s = 0; s < 2; ++s) {
                        for (int m = 0; m < 4; ++m) {
                            double s1 = 0.0, s2 = 0.0;
                            if (!cert_op_norm_rr(gm, Fs[s * 4 + m], 1 - s, s, r, rp, s1) ||
                                !cert_op_norm_rr(gm, Fs[s * 4 + m], 1 - s, s, rp, r, s2)) {
                                ok = false; reason = "norm"; break;
                            }
                            // For A f + f^d C^d = A f - C^d f^d with f^2 = 0, {f, f^d} = I:
                            //   (A f - C^d f^d)^d (A f - C^d f^d) = A^d A f^d f + C C^d f f^d
                            //   <= max(||A||_2, ||C||_2)^2 I.
                            acc = iv::add_up(acc, iv::dmax(s1, s2));
                        }
                    }
                    arr[r][rp] = acc; arr[rp][r] = acc;
                }
            }
            if (!ok) break;
            // Find smallest r_cut in {0, 1, 2, 3} with strictly positive block Barta on r > r_cut.
            int r_cut = 4;
            double d1_r[5] = {0, 0, 0, 0, 0};
            for (int rc = 0; rc <= 3; ++rc) {
                int k = 4 - rc;
                bool pos = true;
                std::vector<double> dg(k), vv(k, 1.0), ah, dlo;
                std::vector<int32_t> ap(k + 1, 0), ai;
                for (int i = 0; i < k; ++i) {
                    int r = rc + 1 + i;
                    if (!mr_ok[r]) { pos = false; break; }
                    dg[i] = iv::sub_dn(mr[r], arr[r][r]);
                    if (!(dg[i] > 0.0)) { pos = false; break; }
                    double sr = 0.0;
                    if (!iv::sqrt_up_checked(dg[i], sr) || !(sr > 0.0)) { pos = false; break; }
                    vv[i] = iv::div_up(1.0, sr);
                    for (int j = 0; j < k; ++j) {
                        if (j == i) continue;
                        ai.push_back(j);
                        ah.push_back(arr[r][rc + 1 + j]);
                    }
                    ap[i + 1] = static_cast<int32_t>(ai.size());
                }
                if (pos && cert::certify_barta(k, dg, ap, ai, ah, vv, dlo)) {
                    bool allp = true;
                    for (int i = 0; i < k; ++i) if (!(dlo[i] > 0.0)) allp = false;
                    if (allp) {
                        r_cut = rc;
                        for (int i = 0; i < k; ++i) d1_r[rc + 1 + i] = dlo[i];
                        break;
                    }
                }
            }
            if (r_cut > max_rc) max_rc = r_cut;
            for (int Ntot = 0; Ntot <= n_max; ++Ntot) {
                int Nu = (Ntot + 1) / 2, Nd = Ntot / 2;
                double mg = 0.0, er = 0.0; int n0 = 0, pit = 0;
                if (!cert_sector(gm, MN, Fs, Nu, Nd, r_cut, d1_r, mg, er, n0, pit) || !(mg > 0.0)) {
                    ok = false; reason = "sec_spd"; break;
                }
                min_mg = iv::dmin(min_mg, mg);
                max_er = iv::dmax(max_er, er);
                if (n0 > max_n0) max_n0 = n0;
                tot_pit += pit;
            }
        }

        bool pos_ok = false;
        if (!iv::is_fin(min_mg) || !iv::is_fin(max_er)) {
            ok = false; reason = "fenv";
        } else {
            pos_ok = ok && (min_mg > 0.0);
        }
        {
            volatile double sm = min_mg, se = max_er;
            volatile bool sp = pos_ok;
            (void)sm; (void)se; (void)sp;
        }
        if (!iv::check_fenv_clean()) {
            pos_ok = false; reason = "fenv";
        }
        if (pos_ok) {
            std::printf("CAR %lld OK %016llx %016llx %d %d %d\n",
                        static_cast<long long>(id),
                        static_cast<unsigned long long>(dbl_bits(min_mg)),
                        static_cast<unsigned long long>(dbl_bits(max_er)),
                        max_rc, max_n0, tot_pit);
        } else {
            std::printf("CAR %lld FAIL %s\n", static_cast<long long>(id), reason);
            all_ok = false;
        }
        std::fflush(stdout);
    }
    for (int ch = std::getchar(); ch != EOF; ch = std::getchar()) {
        if (ch != ' ' && ch != '\n' && ch != '\t' && ch != '\r') return 1;
    }
    if (std::ferror(stdin) || !iv::check_fenv_clean()) return 1;
    return all_ok ? 0 : 1;
}

} // namespace

int main(int argc, char** argv) {
    bool selftest = false, all_n = false;
    for (int i = 1; i < argc; ++i) {
        if (std::strcmp(argv[i], "--selftest") == 0) selftest = true;
        else if (std::strcmp(argv[i], "--all-n") == 0) all_n = true;
        else {
            std::fprintf(stderr, "usage: verify_car [--selftest|--all-n]\n");
            return 2;
        }
    }
    if (selftest && all_n) {
        std::fprintf(stderr, "usage: verify_car [--selftest|--all-n]\n");
        return 2;
    }
    if (!iv::init_upward()) {
        std::fprintf(stderr, "init_upward failed\n");
        return 1;
    }
    try {
        return selftest ? run_selftest() : run_worker(all_n);
    } catch (const std::bad_alloc&) {
        std::fprintf(stderr, "out of memory\n");
        return 1;
    }
}
