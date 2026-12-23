// Certified broken-profile transfer-matrix verifier for PC-90642.
// Computes rigorous IEEE-754 binary64 directed-rounding bounds (FE_UPWARD or
// FE_DOWNWARD) for:
//   1. Z_in(W, H; [x0, x1] x [y0, y1]; z)   (mode "core")
//   2. M_1(W, H; z)                          (mode "m1")
//   3. All entries of M_1(W, H; z) by tau    (mode "m1_all", for small-W tests)
//   4. Z_in(W, H; all; z) (no core filter)   (mode "all", for small-W tests)
//
// Input z = num / den MUST be an exact dyadic rational (den a power of 2) such
// that both z and z^2 are represented without rounding in IEEE-754 binary64.
// Every arithmetic operation inside the DP is addition or multiplication of
// non-negative finite doubles (no subtractions, no divisions, no libm calls).
//
// Compile (GCC / Clang):
//   g++ -O2 -std=c++20 -frounding-math -ffp-contract=off -fno-fast-math verify_tm.cpp -o verify_tm
// (On x86/x86_64, also pass -mfpmath=sse; it is the default on x86_64.)

#include <algorithm>
#include <cassert>
#include <cfenv>
#include <cfloat>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <limits>
#include <string>
#include <vector>

#if defined(__clang__)
#pragma STDC FENV_ACCESS ON
#endif

static_assert(std::numeric_limits<double>::is_iec559,
              "IEEE-754 binary64 double is required.");
static_assert(std::numeric_limits<double>::radix == 2 &&
                  std::numeric_limits<double>::digits == 53,
              "53-bit binary64 significand is required.");
static_assert(FLT_EVAL_METHOD == 0,
              "FLT_EVAL_METHOD == 0 required (no implicit extended precision).");

// Non-inlined scaled-add helper so the runtime self-test exercises the exact
// compiled machine code (including any SIMD vectorization) used by the DP.
#if defined(__GNUC__) || defined(__clang__)
__attribute__((noinline))
#endif
static void add_scaled(double* __restrict__ dst,
                       const double* __restrict__ src,
                       int n,
                       double m) {
    if (m == 1.0) {
        for (int i = 0; i < n; ++i) {
            dst[i] = dst[i] + src[i];
        }
    } else {
        for (int i = 0; i < n; ++i) {
            dst[i] = dst[i] + src[i] * m;
        }
    }
}

static void check_rounding(int expected_mode, double z) {
    if (std::fegetround() != expected_mode) {
        std::fprintf(stderr, "ERROR: fegetround() mismatch\n");
        std::exit(2);
    }
    volatile double one = 1.0;
    volatile double tiny = 0x1p-100;
    volatile double sub = std::numeric_limits<double>::denorm_min();  // 2^-1074
    volatile double half = 0.5;
    volatile double a = 1.0 + 0x1p-52;
    double s = one + tiny;
    double p_sub = sub * half;
    double p_sq = a * a;  // exact: 1 + 2^-51 + 2^-104

    // Also test the compiled add_scaled loop on 16 elements.
    double dst1[16], src1[16], dst2[16], src2[16], dst3[16], src3[16];
    for (int i = 0; i < 16; ++i) {
        dst1[i] = 1.0;
        src1[i] = 0x1p-100;
        dst2[i] = 0.0;
        src2[i] = std::numeric_limits<double>::denorm_min();
        dst3[i] = 1.0;
        src3[i] = 0x1p-100;
    }
    add_scaled(dst1, src1, 16, 1.0);
    add_scaled(dst2, src2, 16, z);
    add_scaled(dst3, src3, 16, z);

    const double dmin = std::numeric_limits<double>::denorm_min();
    if (expected_mode == FE_UPWARD) {
        if (!(s == 1.0 + 0x1p-52 && p_sub == dmin && p_sq == 1.0 + 3.0 * 0x1p-52)) {
            std::fprintf(stderr, "ERROR: FE_UPWARD scalar self-test failed\n");
            std::exit(2);
        }
        for (int i = 0; i < 16; ++i) {
            if (!(dst1[i] == 1.0 + 0x1p-52)) {
                std::fprintf(stderr, "ERROR: FE_UPWARD add_scaled(1) failed\n");
                std::exit(2);
            }
            if (z > 0.0 && z < 1.0 && !(dst2[i] == dmin && dst3[i] == 1.0 + 0x1p-52)) {
                std::fprintf(stderr, "ERROR: FE_UPWARD add_scaled(z) failed (check FTZ/DAZ)\n");
                std::exit(2);
            }
        }
    } else if (expected_mode == FE_DOWNWARD) {
        if (!(s == 1.0 && p_sub == 0.0 && p_sq == 1.0 + 2.0 * 0x1p-52)) {
            std::fprintf(stderr, "ERROR: FE_DOWNWARD scalar self-test failed\n");
            std::exit(2);
        }
        for (int i = 0; i < 16; ++i) {
            if (!(dst1[i] == 1.0)) {
                std::fprintf(stderr, "ERROR: FE_DOWNWARD add_scaled(1) failed\n");
                std::exit(2);
            }
            if (z > 0.0 && z < 1.0 && !(dst2[i] == 0.0 && dst3[i] == 1.0)) {
                std::fprintf(stderr, "ERROR: FE_DOWNWARD add_scaled(z) failed\n");
                std::exit(2);
            }
        }
    } else {
        std::fprintf(stderr, "ERROR: unsupported rounding mode\n");
        std::exit(2);
    }
}

// Lexicographic indexing of Sigma_k = {w in {0,1,2}^k : no 00, 02, or 20}.
// For k >= 1:
//   [0, o1[k])      : '0' + u, u in [t0_lo[k], t0_hi[k])
//   [o1[k], o2[k])  : '1' + u, u in [0, sz[k-1])
//   [o2[k], sz[k])  : '2' + u, u in [t2_lo[k], sz[k-1])
struct SliceTM {
    static constexpr int MAX_W = 20;
    int W;
    int sz[MAX_W + 1], o1[MAX_W + 1], o2[MAX_W + 1];
    int t0_lo[MAX_W + 1], t0_hi[MAX_W + 1], t2_lo[MAX_W + 1];
    std::vector<int> rev_map;
    std::size_t max_bp;

    explicit SliceTM(int W_) : W(W_) {
        if (W < 3 || W > MAX_W) {
            std::fprintf(stderr, "ERROR: W=%d out of range [3, %d]\n", W, MAX_W);
            std::exit(2);
        }
        sz[0] = 1;
        o1[0] = 0;
        o2[0] = 0;
        t0_lo[0] = t0_hi[0] = t2_lo[0] = 0;
        for (int k = 1; k <= W; ++k) {
            if (k == 1) {
                t0_lo[k] = 0;
                t0_hi[k] = 1;
                t2_lo[k] = 0;
            } else {
                t0_lo[k] = o1[k - 1];
                t0_hi[k] = o2[k - 1];
                t2_lo[k] = o1[k - 1];
            }
            int n0 = t0_hi[k] - t0_lo[k];
            int n1 = sz[k - 1];
            int n2 = sz[k - 1] - t2_lo[k];
            o1[k] = n0;
            o2[k] = n0 + n1;
            sz[k] = n0 + n1 + n2;
        }
        max_bp = 0;
        for (int x = 0; x <= W; ++x) {
            max_bp = std::max(max_bp, static_cast<std::size_t>(sz[x]) *
                                          static_cast<std::size_t>(sz[W - x]));
        }
        rev_map.resize(static_cast<std::size_t>(sz[W]));
        for (int r = 0; r < sz[W]; ++r) {
            int cur = r;
            int rr = 0;
            for (int k = W; k >= 1; --k) {
                int c = 0;
                if (cur < o1[k]) {
                    c = 0;
                    cur = cur + t0_lo[k];
                } else if (cur < o2[k]) {
                    c = 1;
                    cur = cur - o1[k];
                } else {
                    c = 2;
                    cur = (cur - o2[k]) + t2_lo[k];
                }
                rr = prep(W - k + 1, c, rr);
            }
            rev_map[static_cast<std::size_t>(r)] = rr;
        }
        // Verify rev_map is an involution.
        for (int r = 0; r < sz[W]; ++r) {
            if (rev_map[static_cast<std::size_t>(rev_map[static_cast<std::size_t>(r)])] != r) {
                std::fprintf(stderr, "ERROR: rev_map not an involution\n");
                std::exit(2);
            }
        }
    }

    inline int prep(int k_new, int c, int r) const {
        if (c == 0) return r - t0_lo[k_new];
        if (c == 1) return o1[k_new] + r;
        return o2[k_new] + (r - t2_lo[k_new]);
    }

    // True iff row word r in Sigma_W has no two adjacent '2's in positions 1..W-2.
    bool top_ok(int r) const {
        int cur = r;
        int prev_undom = 0;
        for (int x = 0; x < W; ++x) {
            int k = W - x;
            int c = 0;
            if (cur < o1[k]) {
                c = 0;
                cur = cur + t0_lo[k];
            } else if (cur < o2[k]) {
                c = 1;
                cur = cur - o1[k];
            } else {
                c = 2;
                cur = (cur - o2[k]) + t2_lo[k];
            }
            if (x >= 1 && x <= W - 2) {
                if (c == 2) {
                    if (prev_undom) return false;
                    prev_undom = 1;
                } else {
                    prev_undom = 0;
                }
            }
        }
        return true;
    }

    std::string decode(int r) const {
        std::string s(static_cast<std::size_t>(W), '0');
        int cur = r;
        for (int x = 0; x < W; ++x) {
            int k = W - x;
            if (cur < o1[k]) {
                s[static_cast<std::size_t>(x)] = '0';
                cur = cur + t0_lo[k];
            } else if (cur < o2[k]) {
                s[static_cast<std::size_t>(x)] = '1';
                cur = cur - o1[k];
            } else {
                s[static_cast<std::size_t>(x)] = '2';
                cur = (cur - o2[k]) + t2_lo[k];
            }
        }
        return s;
    }

    // Forward step deciding site (x, y) given frontier (reversed prefix of
    // length x in row y, suffix of length W-x in row y-1).
    // Layout: plane f at offset f * (sp * ss), entry (rp, rs) at rp * ss + rs.
    // Flag bits: bit 0 = rb, bit 1 = lb, bit 2 = bp (if is_y1) or seen (if track_seen).
    // Requires !(is_y1 && track_seen).
    void step_col_fwd(const double* cur, double* nxt, int x, double z, double z2,
                      bool is_y1, bool bsi,
                      bool cur_c, bool left_c, bool bel_c, bool track_seen) const {
        assert(!(is_y1 && track_seen));
        assert(track_seen || (!cur_c && !left_c && !bel_c));
        const int sp = sz[x], ss = sz[W - x];
        const int nsp = sz[x + 1], nss = sz[W - x - 1];
        const std::size_t in_p = static_cast<std::size_t>(sp) * ss;
        const std::size_t out_p = static_cast<std::size_t>(nsp) * nss;
        const int ks = W - x;
        const int b_rs[3] = {0, o1[ks], o2[ks]};
        const int b_nrs[3] = {t0_lo[ks], 0, t2_lo[ks]};
        const int b_len[3] = {o1[ks], o2[ks] - o1[ks], ss - o2[ks]};

        const int nf = (is_y1 || track_seen) ? 8 : 4;
        const bool below_is_bdry = is_y1 || (x == 0) || (x == W - 1);
        const bool bli = (x == 0 && bsi);
        const bool bri = (x == W - 1 && bsi);
        const bool bbi = (is_y1 && x >= 1 && x <= W - 2);

        for (int f = 0; f < nf; ++f) {
            const int lb = (f >> 1) & 1;
            const int rb = f & 1;
            const int bp = is_y1 ? ((f >> 2) & 1) : 0;
            const int sn = track_seen ? (f & 4) : 0;
            const int nlb0 = (x == 0) ? 0 : lb;
            const int nrb0 = (x == W - 1) ? 0 : rb;
            const int f_base = sn | (nlb0 << 1) | nrb0;

            bool ok_v2 = below_is_bdry;
            int nlb2 = nlb0, nrb2 = nrb0, nbp2 = 0;
            if (ok_v2) {
                if (bli) {
                    if (lb) ok_v2 = false;
                    else nlb2 = 1;
                }
                if (bri) {
                    if (rb) ok_v2 = false;
                    else nrb2 = 1;
                }
                if (bbi) {
                    if (bp) ok_v2 = false;
                    else nbp2 = 1;
                }
            }
            const int f_v2 = sn | (nbp2 << 2) | (nlb2 << 1) | nrb2;

            const double* src_f = cur + static_cast<std::size_t>(f) * in_p;
            for (int rp = 0; rp < sp; ++rp) {
                const int left = (x == 0) ? 1 : (rp < o1[x] ? 0 : (rp < o2[x] ? 1 : 2));
                const double* srow = src_f + static_cast<std::size_t>(rp) * ss;

                // Option A: (x, y) occupied (state 0).
                if (left != 0) {
                    int nrp_occ = 0;
                    bool lz = false;
                    int hl = 0;
                    if (x == 0) {
                        nrp_occ = prep(1, 0, 0);
                    } else if (left == 1) {
                        nrp_occ = prep(x + 1, 0, rp);
                        lz = true;
                        if (left_c) hl = 4;
                    } else {
                        const int rpf = o1[x] + (rp - o2[x] + t2_lo[x]);
                        nrp_occ = prep(x + 1, 0, rpf);
                    }
                    // below == 1
                    {
                        const int nf_o = f_base | hl | (bel_c ? 4 : 0);
                        const double m = lz ? z2 : z;
                        add_scaled(nxt + static_cast<std::size_t>(nf_o) * out_p +
                                       static_cast<std::size_t>(nrp_occ) * nss + b_nrs[1],
                                   srow + b_rs[1], b_len[1], m);
                    }
                    // below == 2
                    {
                        const int nf_o = f_base | hl;
                        const double m = lz ? z : 1.0;
                        add_scaled(nxt + static_cast<std::size_t>(nf_o) * out_p +
                                       static_cast<std::size_t>(nrp_occ) * nss + b_nrs[2],
                                   srow + b_rs[2], b_len[2], m);
                    }
                }

                // Option B: (x, y) vacant (state 1 or 2).
                const int nrp_v1 = prep(x + 1, 1, rp);
                const int nrp_v2 = (left == 0) ? -1 : prep(x + 1, 2, rp);
                // below == 0
                if (left == 0) {
                    const int nf_v = f_base | (cur_c ? 4 : 0);
                    add_scaled(nxt + static_cast<std::size_t>(nf_v) * out_p +
                                   static_cast<std::size_t>(nrp_v1) * nss + b_nrs[0],
                               srow + b_rs[0], b_len[0], z);
                } else {
                    add_scaled(nxt + static_cast<std::size_t>(f_base) * out_p +
                                   static_cast<std::size_t>(nrp_v1) * nss + b_nrs[0],
                               srow + b_rs[0], b_len[0], 1.0);
                }
                // below == 1
                {
                    const int nrp_v = (left == 0) ? nrp_v1 : nrp_v2;
                    add_scaled(nxt + static_cast<std::size_t>(f_base) * out_p +
                                   static_cast<std::size_t>(nrp_v) * nss + b_nrs[1],
                               srow + b_rs[1], b_len[1], 1.0);
                }
                // below == 2
                if (ok_v2) {
                    const int nrp_v = (left == 0) ? nrp_v1 : nrp_v2;
                    add_scaled(nxt + static_cast<std::size_t>(f_v2) * out_p +
                                   static_cast<std::size_t>(nrp_v) * nss + b_nrs[2],
                               srow + b_rs[2], b_len[2], 1.0);
                }
            }
        }
    }

    // Exact transpose of step_col_fwd with is_y1=false, bsi=true, track_seen=false.
    void step_col_bwd(const double* cur, double* prv, int x, double z, double z2) const {
        const int sp = sz[x], ss = sz[W - x];
        const int nsp = sz[x + 1], nss = sz[W - x - 1];
        const std::size_t in_p = static_cast<std::size_t>(sp) * ss;
        const std::size_t out_p = static_cast<std::size_t>(nsp) * nss;
        const int ks = W - x;
        const int b_rs[3] = {0, o1[ks], o2[ks]};
        const int b_nrs[3] = {t0_lo[ks], 0, t2_lo[ks]};
        const int b_len[3] = {o1[ks], o2[ks] - o1[ks], ss - o2[ks]};

        const bool bli = (x == 0);
        const bool bri = (x == W - 1);
        const bool below_is_bdry = bli || bri;

        for (int f = 0; f < 4; ++f) {
            const int lb = (f >> 1) & 1;
            const int rb = f & 1;
            const int nlb0 = (x == 0) ? 0 : lb;
            const int nrb0 = (x == W - 1) ? 0 : rb;
            const int f_base = (nlb0 << 1) | nrb0;

            bool ok_v2 = below_is_bdry;
            int nlb2 = nlb0, nrb2 = nrb0;
            if (ok_v2) {
                if (bli) {
                    if (lb) ok_v2 = false;
                    else nlb2 = 1;
                }
                if (bri) {
                    if (rb) ok_v2 = false;
                    else nrb2 = 1;
                }
            }
            const int f_v2 = (nlb2 << 1) | nrb2;

            double* dst_f = prv + static_cast<std::size_t>(f) * in_p;
            for (int rp = 0; rp < sp; ++rp) {
                const int left = (x == 0) ? 1 : (rp < o1[x] ? 0 : (rp < o2[x] ? 1 : 2));
                double* drow = dst_f + static_cast<std::size_t>(rp) * ss;

                if (left != 0) {
                    int nrp_occ = 0;
                    bool lz = false;
                    if (x == 0) {
                        nrp_occ = prep(1, 0, 0);
                    } else if (left == 1) {
                        nrp_occ = prep(x + 1, 0, rp);
                        lz = true;
                    } else {
                        const int rpf = o1[x] + (rp - o2[x] + t2_lo[x]);
                        nrp_occ = prep(x + 1, 0, rpf);
                    }
                    add_scaled(drow + b_rs[1],
                               cur + static_cast<std::size_t>(f_base) * out_p +
                                   static_cast<std::size_t>(nrp_occ) * nss + b_nrs[1],
                               b_len[1], lz ? z2 : z);
                    add_scaled(drow + b_rs[2],
                               cur + static_cast<std::size_t>(f_base) * out_p +
                                   static_cast<std::size_t>(nrp_occ) * nss + b_nrs[2],
                               b_len[2], lz ? z : 1.0);
                }

                const int nrp_v1 = prep(x + 1, 1, rp);
                const int nrp_v2 = (left == 0) ? -1 : prep(x + 1, 2, rp);
                add_scaled(drow + b_rs[0],
                           cur + static_cast<std::size_t>(f_base) * out_p +
                               static_cast<std::size_t>(nrp_v1) * nss + b_nrs[0],
                           b_len[0], (left == 0) ? z : 1.0);
                const int nrp_v = (left == 0) ? nrp_v1 : nrp_v2;
                add_scaled(drow + b_rs[1],
                           cur + static_cast<std::size_t>(f_base) * out_p +
                               static_cast<std::size_t>(nrp_v) * nss + b_nrs[1],
                           b_len[1], 1.0);
                if (ok_v2) {
                    add_scaled(drow + b_rs[2],
                               cur + static_cast<std::size_t>(f_v2) * out_p +
                                   static_cast<std::size_t>(nrp_v) * nss + b_nrs[2],
                               b_len[2], 1.0);
                }
            }
        }
    }

    // Computes Z_in(W, H; [cx0, cx1] x [cy0, cy1]; z) if use_core is true
    // (requires 1 <= cx0 <= cx1 <= W-2 and 2 <= cy0 <= cy1 <= H-2),
    // or sum_{Y in A(W, H)} z^{E_in(Y)} if use_core is false (requires H >= 3).
    double compute_zin(int H, double z, double z2, bool use_core,
                       int cx0, int cx1, int cy0, int cy1) const {
        if (H < 3) {
            std::fprintf(stderr, "ERROR: H=%d < 3\n", H);
            std::exit(2);
        }
        if (use_core && !(1 <= cx0 && cx0 <= cx1 && cx1 <= W - 2 &&
                          2 <= cy0 && cy0 <= cy1 && cy1 <= H - 2)) {
            std::fprintf(stderr, "ERROR: invalid core [%d,%d]x[%d,%d] for %dx%d\n",
                         cx0, cx1, cy0, cy1, W, H);
            std::exit(2);
        }
        std::vector<double> bufA(max_bp * 8, 0.0), bufB(max_bp * 8, 0.0);

        // Row y = 0 (no row below).
        std::vector<double> dp(1, 1.0), ndp;
        for (int x = 0; x < W; ++x) {
            ndp.assign(static_cast<std::size_t>(sz[x + 1]), 0.0);
            for (int rp = 0; rp < sz[x]; ++rp) {
                const double w = dp[static_cast<std::size_t>(rp)];
                const int left = (x == 0) ? 1 : (rp < o1[x] ? 0 : (rp < o2[x] ? 1 : 2));
                if (left != 0) {
                    if (x == 0) {
                        int idx = prep(1, 0, 0);
                        ndp[idx] = ndp[idx] + w;
                    } else if (left == 1) {
                        int idx = prep(x + 1, 0, rp);
                        ndp[idx] = ndp[idx] + w * z;
                    } else {
                        int idx = prep(x + 1, 0, o1[x] + (rp - o2[x] + t2_lo[x]));
                        ndp[idx] = ndp[idx] + w;
                    }
                }
                int idx_v = prep(x + 1, (left == 0) ? 1 : 2, rp);
                ndp[idx_v] = ndp[idx_v] + w;
            }
            dp.swap(ndp);
        }

        double* cur = bufA.data();
        double* nxt = bufB.data();
        const std::size_t sW = static_cast<std::size_t>(sz[W]);
        std::fill(cur, cur + sW * 8, 0.0);
        for (int r = 0; r < sz[W]; ++r) {
            cur[rev_map[static_cast<std::size_t>(r)]] = dp[static_cast<std::size_t>(r)];
        }

        for (int y = 1; y < H; ++y) {
            const bool is_y1 = (y == 1);
            const bool track_seen = use_core && (y >= cy0 && y <= cy1 + 1);
            const int nf = (is_y1 || track_seen) ? 8 : 4;
            if (use_core && y == cy0) {
                std::fill(cur + sW * 4, cur + sW * 8, 0.0);
            }
            if (use_core && y == cy1 + 2) {
                // Core is completely finalized after row cy1 + 1; retain only seen == 1.
                std::memcpy(cur, cur + sW * 4, sW * 4 * sizeof(double));
            }
            const bool cy_cur = use_core && (y >= cy0 && y <= cy1);
            const bool cy_bel = use_core && (y - 1 >= cy0 && y - 1 <= cy1);
            const bool bsi = (y - 1 >= 1 && y - 1 <= H - 2);
            for (int x = 0; x < W; ++x) {
                const std::size_t out_p =
                    static_cast<std::size_t>(sz[x + 1]) * sz[W - x - 1];
                std::fill(nxt, nxt + out_p * static_cast<std::size_t>(nf), 0.0);
                const bool cur_c = cy_cur && (x >= cx0 && x <= cx1);
                const bool left_c = cy_cur && (x > 0) && (x - 1 >= cx0 && x - 1 <= cx1);
                const bool bel_c = cy_bel && (x >= cx0 && x <= cx1);
                step_col_fwd(cur, nxt, x, z, z2, is_y1, bsi,
                             cur_c, left_c, bel_c, track_seen);
                std::swap(cur, nxt);
            }
            // Reverse row y from (W-1..0) to (0..W-1); collapse bp bit after y == 1.
            const int out_nf = track_seen ? 8 : 4;
            std::fill(nxt, nxt + sW * static_cast<std::size_t>(out_nf), 0.0);
            for (int f = 0; f < nf; ++f) {
                const int of = is_y1 ? (f & 3) : f;
                const double* sf = cur + static_cast<std::size_t>(f) * sW;
                double* df = nxt + static_cast<std::size_t>(of) * sW;
                for (int r = 0; r < sz[W]; ++r) {
                    const int rr = rev_map[static_cast<std::size_t>(r)];
                    df[rr] = df[rr] + sf[r];
                }
            }
            std::swap(cur, nxt);
        }

        const int base_f = (use_core && (H - 1 < cy1 + 2)) ? 4 : 0;
        double ans = 0.0;
        for (int r = 0; r < sz[W]; ++r) {
            if (!top_ok(r)) continue;
            for (int f = 0; f < 4; ++f) {
                ans = ans + cur[static_cast<std::size_t>(base_f + f) * sW +
                                static_cast<std::size_t>(r)];
            }
        }
        return ans;
    }

    // Returns vector v of length sz[W] where v[r] = sum_{Y in A_1(W, H; tau_r)} z^{Delta E(Y; tau_r)}.
    std::vector<double> compute_m1_vec(int H, double z, double z2) const {
        if (H < 1) {
            std::fprintf(stderr, "ERROR: H=%d < 1\n", H);
            std::exit(2);
        }
        std::vector<double> bufA(max_bp * 4, 0.0), bufB(max_bp * 4, 0.0);
        double* cur = bufA.data();
        double* prv = bufB.data();
        const std::size_t sW = static_cast<std::size_t>(sz[W]);
        for (int r = 0; r < sz[W]; ++r) {
            if (!top_ok(r)) continue;
            for (int f = 0; f < 4; ++f) {
                cur[static_cast<std::size_t>(f) * sW + static_cast<std::size_t>(r)] = 1.0;
            }
        }
        for (int y = H - 1; y >= 0; --y) {
            for (int f = 0; f < 4; ++f) {
                const double* sf = cur + static_cast<std::size_t>(f) * sW;
                double* df = prv + static_cast<std::size_t>(f) * sW;
                for (int r = 0; r < sz[W]; ++r) {
                    df[r] = sf[rev_map[static_cast<std::size_t>(r)]];
                }
            }
            std::swap(cur, prv);
            for (int x = W - 1; x >= 0; --x) {
                const std::size_t in_p =
                    static_cast<std::size_t>(sz[x]) * sz[W - x];
                std::fill(prv, prv + in_p * 4, 0.0);
                step_col_bwd(cur, prv, x, z, z2);
                std::swap(cur, prv);
            }
        }
        return std::vector<double>(cur, cur + sW);  // plane f = 0 (lb = rb = 0)
    }
};

static bool is_pow2(std::uint64_t d) {
    return d > 0 && (d & (d - 1)) == 0;
}

int main(int argc, char** argv) {
    if (argc < 6) {
        std::fprintf(stderr,
                     "Usage: %s <up|down> <num> <den> <mode> <W> <H> [cx0 cx1 cy0 cy1]\n",
                     argv[0]);
        return 2;
    }
    const std::string rmode_s = argv[1];
    const int rmode = (rmode_s == "up") ? FE_UPWARD
                    : (rmode_s == "down") ? FE_DOWNWARD : -1;
    if (rmode < 0) {
        std::fprintf(stderr, "ERROR: rounding mode must be 'up' or 'down'\n");
        return 2;
    }
    const std::uint64_t num = std::strtoull(argv[2], nullptr, 10);
    const std::uint64_t den = std::strtoull(argv[3], nullptr, 10);
    if (!is_pow2(den) || num >= (1ULL << 26) || den > (1ULL << 30)) {
        std::fprintf(stderr, "ERROR: require den power of 2 (<= 2^30) and num < 2^26\n");
        return 2;
    }
    const std::string mode = argv[4];
    const int W = std::atoi(argv[5]);
    const int H = (argc >= 7) ? std::atoi(argv[6]) : W;

    // Construct z and z^2 strictly exactly as IEEE-754 binary64 dyadic rationals.
    if (std::fesetround(FE_TONEAREST) != 0) {
        std::fprintf(stderr, "ERROR: fesetround(FE_TONEAREST) failed\n");
        return 2;
    }
    std::feclearexcept(FE_ALL_EXCEPT);
    const double z = static_cast<double>(num) / static_cast<double>(den);
    const double z2 = static_cast<double>(num * num) /
                      (static_cast<double>(den) * static_cast<double>(den));
    if (std::fetestexcept(FE_INEXACT | FE_OVERFLOW | FE_UNDERFLOW | FE_INVALID) ||
        z * static_cast<double>(den) != static_cast<double>(num) ||
        z2 != z * z) {
        std::fprintf(stderr, "ERROR: z or z^2 is not exact in binary64\n");
        return 2;
    }

    SliceTM tm(W);

    if (std::fesetround(rmode) != 0) {
        std::fprintf(stderr, "ERROR: fesetround(%s) failed\n", rmode_s.c_str());
        return 2;
    }
    check_rounding(rmode, z);
    std::feclearexcept(FE_ALL_EXCEPT);

    if (mode == "core" || mode == "all") {
        bool use_core = (mode == "core");
        int cx0 = 0, cx1 = 0, cy0 = 0, cy1 = 0;
        if (use_core) {
            if (argc != 11) {
                std::fprintf(stderr, "ERROR: core mode requires cx0 cx1 cy0 cy1\n");
                return 2;
            }
            cx0 = std::atoi(argv[7]);
            cx1 = std::atoi(argv[8]);
            cy0 = std::atoi(argv[9]);
            cy1 = std::atoi(argv[10]);
        }
        const double ans = tm.compute_zin(H, z, z2, use_core, cx0, cx1, cy0, cy1);
        const int exc = std::fetestexcept(FE_OVERFLOW | FE_INVALID | FE_DIVBYZERO);
        check_rounding(rmode, z);
        std::fesetround(FE_TONEAREST);
        if (exc || !std::isfinite(ans) || ans < 0.0) {
            std::fprintf(stderr, "ERROR: invalid FP result/exception (exc=%d)\n", exc);
            return 2;
        }
        std::printf("RESULT %s %s %a %.17e\n", mode.c_str(), rmode_s.c_str(), ans, ans);
    } else if (mode == "m1" || mode == "m1_all") {
        const std::vector<double> vec = tm.compute_m1_vec(H, z, z2);
        const int exc = std::fetestexcept(FE_OVERFLOW | FE_INVALID | FE_DIVBYZERO);
        check_rounding(rmode, z);
        std::fesetround(FE_TONEAREST);
        if (exc) {
            std::fprintf(stderr, "ERROR: invalid FP exception (exc=%d)\n", exc);
            return 2;
        }
        double mx = 0.0;
        int argmx = 0;
        for (int r = 0; r < tm.sz[W]; ++r) {
            const double v = vec[static_cast<std::size_t>(r)];
            if (!std::isfinite(v) || v < 0.0) {
                std::fprintf(stderr, "ERROR: non-finite entry at r=%d\n", r);
                return 2;
            }
            if (v > mx) {
                mx = v;
                argmx = r;
            }
            if (mode == "m1_all") {
                std::printf("ENTRY %s %a\n", tm.decode(r).c_str(), v);
            }
        }
        std::printf("RESULT m1 %s %a %.17e argmax=%s\n",
                    rmode_s.c_str(), mx, mx, tm.decode(argmx).c_str());
    } else {
        std::fprintf(stderr, "ERROR: unknown mode '%s'\n", mode.c_str());
        return 2;
    }
    return 0;
}
