// Certified broken-profile transfer-matrix verifier for PC-90642 (release_v2).
//
// Computes rigorous IEEE-754 binary64 directed-rounding bounds (FE_UPWARD or
// FE_DOWNWARD) for vertical-strip bad-run partition sums of maximal independent
// sets on Z^2, together with entrywise Collatz-Wielandt tail certificates:
//
//   1. free_strip <up|down> <W> <B> <Rs> <Rb> <den> <z_0> ... <z_{W-1}> [rho_num rho_den]
//      (and free_strip_allq, which runs qb in 0..9 instead of 0..4 for tests):
//      - Forward DP for qb in 0..4 (or 0..9), r = 1..Rs: outputs
//          WMAT <qb> <r> <qt> <hexfloat>   (qt in 0..9).
//      - If Rb > 0: backward DP h_0 = c (summed over all 10 q_top; y-independent),
//        h_j = (T_bad^T h_{j-1})_rmode for j = 1..Rb; outputs
//          WTOT0 <qb> <hexfloat>           (<h_0, u_Rs(qb)>, cross-check)
//          WTOT <qb> <Rs+j> <hexfloat>     (<h_j, u_Rs(qb)>, j = 1..Rb).
//      - If Rb > 0, rmode == up, and rho_num rho_den are given: checks under
//        FE_DOWNWARD that h_{Rb}[i] <= fl_down(rho * h_{Rb-1}[i]) for EVERY
//        state i (no division, no underflow hazard), printing
//          CW_MAX <hexfloat> <zeros>       (diagnostic upper bound under FE_UPWARD)
//          CW_CERT PASS <rho_num>/<rho_den>
//        (or CW_CERT FAIL <bad> and exits 2).
//
//   2. semi_fixed <up|down> <Wsub> <x_off> <fixL:0|1> <fixR:0|1> <B> <Rmax> <qb>
//                 <den> <zfL> <z_0> ... <z_{Wsub-1}> <zfR>
//      Runs the 8-plane forward DP on columns [x_off, x_off + Wsub - 1] with
//      optional fixed X^{(qb)} boundary on x <= x_off - 1 (fixL=1, defect weight
//      zfL/den at x_off - 1) and/or x >= x_off + Wsub (fixR=1, defect weight
//      zfR/den at x_off + Wsub), closed against qt = qb. Outputs:
//          WFIX <r> <hexfloat>             (r = 1..Rmax).
//
//   3. fixed2 <up|down> <Wsub> <x_off> <B> <Rs> <Rb> <q> <num> <den> [rho_num rho_den]
//      Fast 2-plane (4 on slab-boundary rows) DP on [x_off, x_off + Wsub - 1]
//      with X^{(q)} fixed on BOTH sides and uniform defect weight z = num/den
//      on [x_off - 1, x_off + Wsub]. Outputs:
//          WF2 <r> <hexfloat>              (r = 1..Rs+Rb).
//      When Rb > 0, requires B % 5 == 0 (so X^{(q)} is B-periodic in y and the
//      single-slab operator T_{fix,q} and closing vector c_{fix,q} are strictly
//      independent of the slab index), and optionally certifies
//      h_{Rb}[i] <= fl_down(rho * h_{Rb-1}[i]) for all i under FE_DOWNWARD.
//
// Exactness of inputs:
//   Every weight argument is an integer numerator divided by a power-of-2
//   denominator den (1 <= den <= 2^20), with 0 <= num < 2^17. Because
//   num < 2^17 < 2^53 and (2^17)^3 = 2^51 < 2^53 (and den^3 <= 2^60 << 2^1022),
//   every input weight z_x and every product of up to 3 input weights is an
//   exact normal (or zero) IEEE-754 binary64 number. Similarly rho = rho_num /
//   rho_den requires rho_den a power of 2 (<= 2^30) and 0 <= rho_num < 2^26,
//   so rho is exact in binary64. In addition, all DP operations (including
//   products of weights) are strictly non-negative additions and multiplications
//   executed inside non-inlined functions while the requested rounding mode is
//   active (no subtractions, no divisions, and no libm calls inside the DP or
//   Collatz-Wielandt check; std::ldexp is used only to construct exact dyadic
//   inputs by binary-exponent scaling).
//
// Compile (GCC / Clang on x86_64):
//   g++ -O2 -std=c++20 -Wall -Wextra -Werror -frounding-math -ffp-contract=off
//       -fno-fast-math -mfpmath=sse verify_tm.cpp -o verify_tm

#include <algorithm>
#include <array>
#include <atomic>
#include <cerrno>
#include <cfenv>
#include <cfloat>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <string>
#include <vector>

#if defined(__clang__)
#pragma STDC FENV_ACCESS ON
#endif

#if defined(__GNUC__) || defined(__clang__)
#define TM_NOINLINE __attribute__((noinline))
#define TM_BARRIER() asm volatile("" ::: "memory")
#else
#define TM_NOINLINE
#define TM_BARRIER() std::atomic_signal_fence(std::memory_order_seq_cst)
#endif

static_assert(std::numeric_limits<double>::is_iec559,
              "IEEE-754 binary64 double is required.");
static_assert(std::numeric_limits<double>::radix == 2 &&
                  std::numeric_limits<double>::digits == 53,
              "53-bit binary64 significand is required.");
static_assert(FLT_EVAL_METHOD == 0,
              "FLT_EVAL_METHOD == 0 required (no implicit extended precision).");

[[noreturn]] static void die(const char* msg) {
    std::fprintf(stderr, "ERROR: %s\n", msg);
    std::exit(2);
}

static bool is_pow2(std::uint64_t d) {
    return d > 0 && (d & (d - 1)) == 0;
}

static std::uint64_t parse_u64(const char* s, std::uint64_t max_val, const char* name) {
    if (s == nullptr || s[0] == '\0') {
        std::fprintf(stderr, "ERROR: empty integer for %s\n", name);
        std::exit(2);
    }
    for (const char* p = s; *p != '\0'; ++p) {
        if (*p < '0' || *p > '9') {
            std::fprintf(stderr, "ERROR: invalid unsigned integer '%s' for %s\n", s, name);
            std::exit(2);
        }
    }
    errno = 0;
    char* end = nullptr;
    const unsigned long long v = std::strtoull(s, &end, 10);
    if (errno != 0 || end == s || *end != '\0' || v > max_val) {
        std::fprintf(stderr, "ERROR: integer '%s' out of range for %s\n", s, name);
        std::exit(2);
    }
    return static_cast<std::uint64_t>(v);
}

static int parse_int_range(const char* s, int lo, int hi, const char* name) {
    if (s == nullptr || s[0] == '\0') {
        std::fprintf(stderr, "ERROR: empty integer for %s\n", name);
        std::exit(2);
    }
    const char* p = s;
    if (*p == '-') {
        ++p;
        if (*p == '\0') {
            std::fprintf(stderr, "ERROR: invalid integer '%s' for %s\n", s, name);
            std::exit(2);
        }
    }
    for (; *p != '\0'; ++p) {
        if (*p < '0' || *p > '9') {
            std::fprintf(stderr, "ERROR: invalid integer '%s' for %s\n", s, name);
            std::exit(2);
        }
    }
    errno = 0;
    char* end = nullptr;
    const long long v = std::strtoll(s, &end, 10);
    if (errno != 0 || end == s || *end != '\0' || v < lo || v > hi) {
        std::fprintf(stderr, "ERROR: integer '%s' out of range [%d, %d] for %s\n",
                     s, lo, hi, name);
        std::exit(2);
    }
    return static_cast<int>(v);
}

// Construct exact dyadic rational num / den using std::ldexp (exact for num < 2^53,
// den = 2^k with 0 <= k <= 30) and verify round-trip equality.
TM_NOINLINE static double make_dyadic(std::uint64_t num, std::uint64_t den) {
    int k = 0;
    std::uint64_t d = den;
    while (d > 1) {
        d >>= 1;
        ++k;
    }
    const double val = std::ldexp(static_cast<double>(num), -k);
    if (!std::isfinite(val) || val < 0.0 ||
        std::ldexp(val, k) != static_cast<double>(num)) {
        die("dyadic conversion failed exactness check");
    }
    return val;
}

// Non-inlined scaled-add helper so check_rounding exercises the exact compiled
// machine code (both SIMD body and scalar tail) used throughout the DP.
TM_NOINLINE static void add_scaled(double* __restrict__ dst,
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

TM_NOINLINE static double dot_vec(const double* __restrict__ a,
                                  const double* __restrict__ b,
                                  std::size_t n) {
    double s = 0.0;
    for (std::size_t i = 0; i < n; ++i) {
        s = s + a[i] * b[i];
    }
    return s;
}

// Certified Collatz-Wielandt check, invoked ONLY while FE_DOWNWARD is active.
// Returns the number of indices i where g[i] <= fl_down(rho * h[i]) fails
// (or where h[i] or g[i] is negative or non-finite).
TM_NOINLINE static std::size_t count_cw_violations_down(
    const double* __restrict__ h,
    const double* __restrict__ g,
    std::size_t n,
    double rho) {
    std::size_t bad = 0;
    for (std::size_t i = 0; i < n; ++i) {
        const double hi = h[i];
        const double gi = g[i];
        if (!std::isfinite(hi) || !std::isfinite(gi) || hi < 0.0 || gi < 0.0) {
            ++bad;
            continue;
        }
        const double rhs = rho * hi;  // rounded DOWN toward -inf (hence <= rho * hi)
        if (!(gi <= rhs)) {
            ++bad;
        }
    }
    return bad;
}

// Diagnostic-only max ratio under FE_UPWARD (never used for pass/fail).
TM_NOINLINE static void diag_cw_max_up(const double* __restrict__ h,
                                       const double* __restrict__ g,
                                       std::size_t n,
                                       double* out_max,
                                       std::size_t* out_zeros) {
    double mx = 0.0;
    std::size_t zeros = 0;
    for (std::size_t i = 0; i < n; ++i) {
        if (h[i] > 0.0) {
            const double q = g[i] / h[i];
            if (q > mx) mx = q;
        } else if (g[i] > 0.0) {
            ++zeros;
        }
    }
    *out_max = mx;
    *out_zeros = zeros;
}

TM_NOINLINE static void check_rounding(int expected_mode, double z_probe) {
    TM_BARRIER();
    if (std::fegetround() != expected_mode) {
        die("fegetround() mismatch");
    }
    volatile double one = 1.0;
    volatile double tiny = 0x1p-100;
    volatile double sub = std::numeric_limits<double>::denorm_min();  // 2^-1074
    volatile double half = 0.5;
    volatile double a = 1.0 + 0x1p-52;
    const double s = one + tiny;
    const double p_sub = sub * half;
    const double p_sq = a * a;  // exact: 1 + 2^-51 + 2^-104

    // Odd length 17 exercises both vectorized loop iterations and scalar tail.
    constexpr int N = 17;
    double dst1[N], src1[N], dst2[N], src2[N], dst3[N], src3[N];
    double da[N], db[N];
    const double dmin = std::numeric_limits<double>::denorm_min();
    const double zp = (z_probe > 0.0 && z_probe < 1.0) ? z_probe : 0.25;
    for (int i = 0; i < N; ++i) {
        dst1[i] = 1.0;
        src1[i] = 0x1p-100;
        dst2[i] = 0.0;
        src2[i] = dmin;
        dst3[i] = 1.0;
        src3[i] = 0x1p-100;
        da[i] = (i == 0) ? 1.0 : 0x1p-100;
        db[i] = (i == 0) ? 1.0 : 1.0;
    }
    add_scaled(dst1, src1, N, 1.0);
    add_scaled(dst2, src2, N, zp);
    add_scaled(dst3, src3, N, zp);
    const double dv = dot_vec(da, db, N);

    if (expected_mode == FE_UPWARD) {
        if (!(s == 1.0 + 0x1p-52 && p_sub == dmin && p_sq == 1.0 + 3.0 * 0x1p-52)) {
            die("FE_UPWARD scalar self-test failed");
        }
        for (int i = 0; i < N; ++i) {
            if (!(dst1[i] == 1.0 + 0x1p-52 && dst2[i] == dmin && dst3[i] == 1.0 + 0x1p-52)) {
                die("FE_UPWARD add_scaled self-test failed (check FTZ/DAZ)");
            }
        }
        if (!(dv >= 1.0 + 0x1p-52)) {
            die("FE_UPWARD dot_vec self-test failed");
        }
    } else if (expected_mode == FE_DOWNWARD) {
        if (!(s == 1.0 && p_sub == 0.0 && p_sq == 1.0 + 2.0 * 0x1p-52)) {
            die("FE_DOWNWARD scalar self-test failed");
        }
        for (int i = 0; i < N; ++i) {
            if (!(dst1[i] == 1.0 && dst2[i] == 0.0 && dst3[i] == 1.0)) {
                die("FE_DOWNWARD add_scaled self-test failed");
            }
        }
        if (!(dv == 1.0)) {
            die("FE_DOWNWARD dot_vec self-test failed");
        }
        // Also test count_cw_violations_down on odd length N=17 (both any
        // vectorized body and scalar tail) with inexact and subnormal products:
        // (1 + 2^-52) * (1 + 2^-52) = 1 + 2^-51 + 2^-104 rounds down to 1 + 2^-51,
        // so g = 1 + 3*2^-52 MUST be flagged, and g = dmin with rho = 0.5, h = dmin
        // MUST be flagged (since fl_down(0.5 * dmin) == 0).
        double ht1[N], gt1_bad[N], gt1_ok[N], ht2[N], gt2_bad[N];
        for (int i = 0; i < N; ++i) {
            ht1[i] = 1.0 + 0x1p-52;
            gt1_bad[i] = 1.0 + 3.0 * 0x1p-52;
            gt1_ok[i] = 1.0 + 2.0 * 0x1p-52;
            ht2[i] = dmin;
            gt2_bad[i] = dmin;
        }
        if (count_cw_violations_down(ht1, gt1_bad, N, 1.0 + 0x1p-52) != N ||
            count_cw_violations_down(ht2, gt2_bad, N, 0.5) != N) {
            die("FE_DOWNWARD count_cw_violations_down self-test failed");
        }
        if (count_cw_violations_down(ht1, gt1_ok, N, 1.0 + 0x1p-52) != 0) {
            die("FE_DOWNWARD count_cw_violations_down ok-case failed");
        }
    } else {
        die("unsupported rounding mode");
    }
    TM_BARRIER();
}

static void set_and_check_round(int mode, double z_probe) {
    TM_BARRIER();
    if (std::fesetround(mode) != 0) {
        die("fesetround() failed");
    }
    TM_BARRIER();
    check_rounding(mode, z_probe);
    std::feclearexcept(FE_ALL_EXCEPT);
    TM_BARRIER();
}

static void check_no_bad_except(const char* where) {
    TM_BARRIER();
    const int exc = std::fetestexcept(FE_OVERFLOW | FE_INVALID | FE_DIVBYZERO);
    TM_BARRIER();
    if (exc != 0) {
        std::fprintf(stderr, "ERROR: FP exception %d in %s\n", exc, where);
        std::exit(2);
    }
}

static void require_nonneg_finite(double v, const char* where) {
    if (!std::isfinite(v) || v < 0.0) {
        std::fprintf(stderr, "ERROR: non-finite or negative value in %s\n", where);
        std::exit(2);
    }
}

static inline bool gs(int q, int x, int y) {
    const int s = (q < 5) ? 1 : -1;
    const int r = q % 5;
    const int v = (x - 2 * s * y) % 5;
    return ((v < 0) ? (v + 5) : v) == r;
}

// Lexicographic indexing of Sigma_k = {w in {0,1,2}^k : no 00, 02, or 20}.
struct SliceTM {
    static constexpr int MAX_W = 20;
    int W;
    int sz[MAX_W + 1], o1[MAX_W + 1], o2[MAX_W + 1];
    int t0_lo[MAX_W + 1], t0_hi[MAX_W + 1], t2_lo[MAX_W + 1];
    std::vector<int> rev_map;
    std::size_t max_bp;

    explicit SliceTM(int W_) : W(W_) {
        if (W < 1 || W > MAX_W) {
            die("W out of range [1, 20]");
        }
        sz[0] = 1;
        o1[0] = o2[0] = 0;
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
            const int n0 = t0_hi[k] - t0_lo[k];
            const int n1 = sz[k - 1];
            const int n2 = sz[k - 1] - t2_lo[k];
            o1[k] = n0;
            o2[k] = n0 + n1;
            sz[k] = n0 + n1 + n2;
        }
        max_bp = 0;
        for (int x = 0; x <= W; ++x) {
            const std::size_t bp =
                static_cast<std::size_t>(sz[x]) * static_cast<std::size_t>(sz[W - x]);
            if (bp > max_bp) max_bp = bp;
        }
        rev_map.resize(static_cast<std::size_t>(sz[W]));
        for (int r = 0; r < sz[W]; ++r) {
            int cur = r;
            int rr = 0;
            for (int k = W; k >= 1; --k) {
                int c;
                if (cur < o1[k]) {
                    c = 0;
                    cur += t0_lo[k];
                } else if (cur < o2[k]) {
                    c = 1;
                    cur -= o1[k];
                } else {
                    c = 2;
                    cur = cur - o2[k] + t2_lo[k];
                }
                rr = prep(W - k + 1, c, rr);
            }
            rev_map[static_cast<std::size_t>(r)] = rr;
        }
    }

    inline int prep(int kn, int c, int r) const {
        if (c == 0) return r - t0_lo[kn];
        if (c == 1) return o1[kn] + r;
        return o2[kn] + (r - t2_lo[kn]);
    }

    // 8-plane forward row step (16 planes during boundary_row).
    // Flag bits: bit 0 = rb (u_R(y-2) before x=W-1, u_R(y-1) after),
    //            bit 1 = lb (u_L(y-2) before x=0, u_L(y-1) after),
    //            bit 2 = seen_cur, bit 3 = seen_prev (boundary_row only).
    TM_NOINLINE void step_row_fwd(std::vector<double>& state,
                                  const std::vector<double>& zc,
                                  const std::vector<double>& zb,
                                  bool first_row,
                                  bool boundary_row,
                                  std::vector<double>& bA,
                                  std::vector<double>& bB,
                                  int fixL_q,
                                  double z_fixL,
                                  int fixR_q,
                                  double z_fixR,
                                  int x_off,
                                  int y_abs) const {
        const std::size_t sW = static_cast<std::size_t>(sz[W]);
        const int nf = boundary_row ? 16 : 8;
        if (boundary_row) {
            std::fill(bA.data(), bA.data() + sW * 16, 0.0);
            for (int f = 0; f < 4; ++f) {
                std::memcpy(bA.data() + static_cast<std::size_t>(f) * sW,
                            state.data() + static_cast<std::size_t>(f) * sW,
                            sW * sizeof(double));
                std::memcpy(bA.data() + static_cast<std::size_t>(f + 8) * sW,
                            state.data() + static_cast<std::size_t>(f + 4) * sW,
                            sW * sizeof(double));
            }
        } else {
            std::memcpy(bA.data(), state.data(), sW * 8 * sizeof(double));
        }
        double* c = bA.data();
        double* nx = bB.data();
        const int bel_bit = first_row ? 0 : (boundary_row ? 8 : 4);
        for (int x = 0; x < W; ++x) {
            const int sp = sz[x];
            const int ss = sz[W - x];
            const int nsp = sz[x + 1];
            const int nss = sz[W - x - 1];
            const std::size_t ip = static_cast<std::size_t>(sp) * ss;
            const std::size_t op = static_cast<std::size_t>(nsp) * nss;
            std::fill(nx, nx + op * static_cast<std::size_t>(nf), 0.0);
            const int ks = W - x;
            const int br[3] = {0, o1[ks], o2[ks]};
            const int bn[3] = {t0_lo[ks], 0, t2_lo[ks]};
            const int bl[3] = {o1[ks], o2[ks] - o1[ks], ss - o2[ks]};
            const double z_c = zc[static_cast<std::size_t>(x)];
            const double z_l = (x > 0) ? zc[static_cast<std::size_t>(x - 1)] : 1.0;
            const double z_b = zb[static_cast<std::size_t>(x)];

            bool allow_occ = true;
            bool allow_vac = true;
            double occ_ext_m = 1.0;
            int occ_ext_h = 0;
            int ext_dom = 0;
            const bool freeL = (x == 0 && fixL_q < 0);
            const bool freeR = (x == W - 1 && fixR_q < 0);
            if (x == 0 && fixL_q >= 0) {
                const int rx = x_off;
                if (gs(fixL_q, rx - 1, y_abs)) {
                    allow_occ = false;
                    ++ext_dom;
                } else if (gs(fixL_q, rx, y_abs)) {
                    allow_vac = false;
                } else {
                    occ_ext_m = occ_ext_m * z_fixL;
                    occ_ext_h = 4;
                }
            }
            if (x == W - 1 && fixR_q >= 0) {
                const int rx = x_off + W - 1;
                if (gs(fixR_q, rx + 1, y_abs)) {
                    allow_occ = false;
                    ++ext_dom;
                } else if (gs(fixR_q, rx, y_abs)) {
                    allow_vac = false;
                } else {
                    occ_ext_m = occ_ext_m * z_fixR;
                    occ_ext_h = 4;
                }
            }
            if (occ_ext_m == 0.0) allow_occ = false;

            for (int f = 0; f < nf; ++f) {
                const int lb = (f >> 1) & 1;
                const int rb = f & 1;
                const int hi = f & ~3;
                const int nlb0 = (x == 0) ? 0 : lb;
                const int nrb0 = (x == W - 1) ? 0 : rb;
                const int fb = hi | (nlb0 << 1) | nrb0;
                bool ok2 = (freeL || freeR);
                int nlb2 = nlb0;
                int nrb2 = nrb0;
                if (freeL) {
                    if (lb) ok2 = false;
                    else nlb2 = 1;
                }
                if (freeR) {
                    if (rb) ok2 = false;
                    else nrb2 = 1;
                }
                const int fv2 = hi | (nlb2 << 1) | nrb2;
                const double* sf = c + static_cast<std::size_t>(f) * ip;
                for (int rp = 0; rp < sp; ++rp) {
                    const int left = (x == 0) ? 1 : (rp < o1[x] ? 0 : (rp < o2[x] ? 1 : 2));
                    const double* sr = sf + static_cast<std::size_t>(rp) * ss;
                    if (allow_occ && left != 0) {
                        int no;
                        double ml = occ_ext_m;
                        int hl = occ_ext_h;
                        if (x == 0) {
                            no = prep(1, 0, 0);
                        } else if (left == 1) {
                            no = prep(x + 1, 0, rp);
                            ml = ml * z_l;
                            hl |= 4;
                        } else {
                            no = prep(x + 1, 0, o1[x] + (rp - o2[x] + t2_lo[x]));
                        }
                        if (ml != 0.0) {
                            if (z_b != 0.0) {
                                const double mlb = ml * z_b;
                                add_scaled(nx + static_cast<std::size_t>(fb | hl | bel_bit) * op +
                                               static_cast<std::size_t>(no) * nss + bn[1],
                                           sr + br[1], bl[1], mlb);
                            }
                            add_scaled(nx + static_cast<std::size_t>(fb | hl) * op +
                                           static_cast<std::size_t>(no) * nss + bn[2],
                                       sr + br[2], bl[2], ml);
                        }
                    }
                    if (allow_vac) {
                        const int nv1 = prep(x + 1, 1, rp);
                        const int nv2 = (left == 0) ? -1 : prep(x + 1, 2, rp);
                        const int db = (left == 0 ? 1 : 0) + ext_dom;
                        {
                            const int d = db + 1;
                            double mv = 1.0;
                            int hv = 0;
                            for (int t = 1; t < d; ++t) {
                                mv = mv * z_c;
                                hv = 4;
                            }
                            if (mv != 0.0) {
                                add_scaled(nx + static_cast<std::size_t>(fb | hv) * op +
                                               static_cast<std::size_t>(nv1) * nss + bn[0],
                                           sr + br[0], bl[0], mv);
                            }
                        }
                        {
                            const int nv = (db >= 1) ? nv1 : nv2;
                            double mv = 1.0;
                            int hv = 0;
                            for (int t = 1; t < db; ++t) {
                                mv = mv * z_c;
                                hv = 4;
                            }
                            if (mv != 0.0) {
                                add_scaled(nx + static_cast<std::size_t>(fb | hv) * op +
                                               static_cast<std::size_t>(nv) * nss + bn[1],
                                           sr + br[1], bl[1], mv);
                                if (ok2) {
                                    add_scaled(nx + static_cast<std::size_t>(fv2 | hv) * op +
                                                   static_cast<std::size_t>(nv) * nss + bn[2],
                                               sr + br[2], bl[2], mv);
                                }
                            }
                        }
                    }
                }
            }
            std::swap(c, nx);
        }
        const int f_off = boundary_row ? 8 : 0;
        for (int f = 0; f < 8; ++f) {
            const double* sf = c + static_cast<std::size_t>(f + f_off) * sW;
            double* df = state.data() + static_cast<std::size_t>(f) * sW;
            for (int r = 0; r < sz[W]; ++r) {
                df[rev_map[static_cast<std::size_t>(r)]] = sf[r];
            }
        }
    }

    // Exact transpose of step_row_fwd for free sides (fixL_q = fixR_q = -1,
    // first_row = false, W >= 2).
    TM_NOINLINE void step_row_bwd(std::vector<double>& state,
                                  const std::vector<double>& zv,
                                  bool boundary_row,
                                  std::vector<double>& bA,
                                  std::vector<double>& bB) const {
        const std::size_t sW = static_cast<std::size_t>(sz[W]);
        const int nf = boundary_row ? 16 : 8;
        std::fill(bA.data(), bA.data() + sW * static_cast<std::size_t>(nf), 0.0);
        const int f_off = boundary_row ? 8 : 0;
        for (int f = 0; f < 8; ++f) {
            const double* sf = state.data() + static_cast<std::size_t>(f) * sW;
            double* df = bA.data() + static_cast<std::size_t>(f + f_off) * sW;
            for (int r = 0; r < sz[W]; ++r) {
                df[r] = sf[rev_map[static_cast<std::size_t>(r)]];
            }
        }
        double* nx = bA.data();
        double* c = bB.data();
        const int bel_bit = boundary_row ? 8 : 4;
        for (int x = W - 1; x >= 0; --x) {
            const int sp = sz[x];
            const int ss = sz[W - x];
            const int nsp = sz[x + 1];
            const int nss = sz[W - x - 1];
            const std::size_t ip = static_cast<std::size_t>(sp) * ss;
            const std::size_t op = static_cast<std::size_t>(nsp) * nss;
            std::fill(c, c + ip * static_cast<std::size_t>(nf), 0.0);
            const int ks = W - x;
            const int br[3] = {0, o1[ks], o2[ks]};
            const int bn[3] = {t0_lo[ks], 0, t2_lo[ks]};
            const int bl[3] = {o1[ks], o2[ks] - o1[ks], ss - o2[ks]};
            const double z_c = zv[static_cast<std::size_t>(x)];
            const double z_l = (x > 0) ? zv[static_cast<std::size_t>(x - 1)] : 1.0;
            const double z_b = z_c;
            for (int f = 0; f < nf; ++f) {
                const int lb = (f >> 1) & 1;
                const int rb = f & 1;
                const int hi = f & ~3;
                const int nlb0 = (x == 0) ? 0 : lb;
                const int nrb0 = (x == W - 1) ? 0 : rb;
                const int fb = hi | (nlb0 << 1) | nrb0;
                bool ok2 = (x == 0 || x == W - 1);
                int nlb2 = nlb0;
                int nrb2 = nrb0;
                if (x == 0) {
                    if (lb) ok2 = false;
                    else nlb2 = 1;
                }
                if (x == W - 1) {
                    if (rb) ok2 = false;
                    else nrb2 = 1;
                }
                const int fv2 = hi | (nlb2 << 1) | nrb2;
                double* df = c + static_cast<std::size_t>(f) * ip;
                for (int rp = 0; rp < sp; ++rp) {
                    const int left = (x == 0) ? 1 : (rp < o1[x] ? 0 : (rp < o2[x] ? 1 : 2));
                    double* dr = df + static_cast<std::size_t>(rp) * ss;
                    if (left != 0) {
                        int no;
                        double ml = 1.0;
                        int hl = 0;
                        if (x == 0) {
                            no = prep(1, 0, 0);
                        } else if (left == 1) {
                            no = prep(x + 1, 0, rp);
                            ml = z_l;
                            hl = 4;
                        } else {
                            no = prep(x + 1, 0, o1[x] + (rp - o2[x] + t2_lo[x]));
                        }
                        if (ml != 0.0) {
                            if (z_b != 0.0) {
                                const double mlb = ml * z_b;
                                add_scaled(dr + br[1],
                                           nx + static_cast<std::size_t>(fb | hl | bel_bit) * op +
                                               static_cast<std::size_t>(no) * nss + bn[1],
                                           bl[1], mlb);
                            }
                            add_scaled(dr + br[2],
                                       nx + static_cast<std::size_t>(fb | hl) * op +
                                           static_cast<std::size_t>(no) * nss + bn[2],
                                       bl[2], ml);
                        }
                    }
                    const int nv1 = prep(x + 1, 1, rp);
                    const int nv2 = (left == 0) ? -1 : prep(x + 1, 2, rp);
                    if (left == 0) {
                        if (z_c != 0.0) {
                            add_scaled(dr + br[0],
                                       nx + static_cast<std::size_t>(fb | 4) * op +
                                           static_cast<std::size_t>(nv1) * nss + bn[0],
                                       bl[0], z_c);
                        }
                    } else {
                        add_scaled(dr + br[0],
                                   nx + static_cast<std::size_t>(fb) * op +
                                       static_cast<std::size_t>(nv1) * nss + bn[0],
                                   bl[0], 1.0);
                    }
                    const int nv = (left == 0) ? nv1 : nv2;
                    add_scaled(dr + br[1],
                               nx + static_cast<std::size_t>(fb) * op +
                                   static_cast<std::size_t>(nv) * nss + bn[1],
                               bl[1], 1.0);
                    if (ok2) {
                        add_scaled(dr + br[2],
                                   nx + static_cast<std::size_t>(fv2) * op +
                                       static_cast<std::size_t>(nv) * nss + bn[2],
                                   bl[2], 1.0);
                    }
                }
            }
            std::swap(c, nx);
        }
        if (boundary_row) {
            for (int f = 0; f < 4; ++f) {
                std::memcpy(state.data() + static_cast<std::size_t>(f) * sW,
                            nx + static_cast<std::size_t>(f) * sW,
                            sW * sizeof(double));
                std::memcpy(state.data() + static_cast<std::size_t>(f + 4) * sW,
                            nx + static_cast<std::size_t>(f + 8) * sW,
                            sW * sizeof(double));
            }
        } else {
            std::memcpy(state.data(), nx, sW * 8 * sizeof(double));
        }
    }

    // 2-plane forward row step (4 planes on boundary_row) for BOTH sides fixed to X^{(q)}.
    TM_NOINLINE void step_fixed2_fwd(std::vector<double>& st,
                                     double z,
                                     bool first_row,
                                     bool boundary_row,
                                     int q,
                                     int x_off,
                                     int y_abs,
                                     std::vector<double>& bA,
                                     std::vector<double>& bB) const {
        const std::size_t sW = static_cast<std::size_t>(sz[W]);
        const int nf = boundary_row ? 4 : 2;
        if (boundary_row) {
            std::fill(bA.data(), bA.data() + sW * 4, 0.0);
            std::memcpy(bA.data(), st.data(), sW * sizeof(double));
            std::memcpy(bA.data() + 2 * sW, st.data() + sW, sW * sizeof(double));
        } else {
            std::memcpy(bA.data(), st.data(), sW * 2 * sizeof(double));
        }
        double* c = bA.data();
        double* nx = bB.data();
        const int bel_bit = first_row ? 0 : (boundary_row ? 2 : 1);
        const double z_b = first_row ? 0.0 : z;
        for (int x = 0; x < W; ++x) {
            const int sp = sz[x];
            const int ss = sz[W - x];
            const int nsp = sz[x + 1];
            const int nss = sz[W - x - 1];
            const std::size_t ip = static_cast<std::size_t>(sp) * ss;
            const std::size_t op = static_cast<std::size_t>(nsp) * nss;
            std::fill(nx, nx + op * static_cast<std::size_t>(nf), 0.0);
            const int ks = W - x;
            const int br[3] = {0, o1[ks], o2[ks]};
            const int bn[3] = {t0_lo[ks], 0, t2_lo[ks]};
            const int bl[3] = {o1[ks], o2[ks] - o1[ks], ss - o2[ks]};
            bool allow_occ = true;
            bool allow_vac = true;
            double occ_m = 1.0;
            int occ_h = 0;
            int ext_dom = 0;
            if (x == 0) {
                if (gs(q, x_off - 1, y_abs)) {
                    allow_occ = false;
                    ++ext_dom;
                } else if (gs(q, x_off, y_abs)) {
                    allow_vac = false;
                } else {
                    occ_m = occ_m * z;
                    occ_h = 1;
                }
            }
            if (x == W - 1) {
                const int rx = x_off + W - 1;
                if (gs(q, rx + 1, y_abs)) {
                    allow_occ = false;
                    ++ext_dom;
                } else if (gs(q, rx, y_abs)) {
                    allow_vac = false;
                } else {
                    occ_m = occ_m * z;
                    occ_h = 1;
                }
            }
            if (occ_m == 0.0) allow_occ = false;
            for (int f = 0; f < nf; ++f) {
                const double* sf = c + static_cast<std::size_t>(f) * ip;
                for (int rp = 0; rp < sp; ++rp) {
                    const int left = (x == 0) ? 1 : (rp < o1[x] ? 0 : (rp < o2[x] ? 1 : 2));
                    const double* sr = sf + static_cast<std::size_t>(rp) * ss;
                    if (allow_occ && left != 0) {
                        int no;
                        double ml = occ_m;
                        int hl = occ_h;
                        if (x == 0) {
                            no = prep(1, 0, 0);
                        } else if (left == 1) {
                            no = prep(x + 1, 0, rp);
                            ml = ml * z;
                            hl = 1;
                        } else {
                            no = prep(x + 1, 0, o1[x] + (rp - o2[x] + t2_lo[x]));
                        }
                        if (ml != 0.0) {
                            if (z_b != 0.0) {
                                add_scaled(nx + static_cast<std::size_t>(f | hl | bel_bit) * op +
                                               static_cast<std::size_t>(no) * nss + bn[1],
                                           sr + br[1], bl[1], ml * z_b);
                            }
                            add_scaled(nx + static_cast<std::size_t>(f | hl) * op +
                                           static_cast<std::size_t>(no) * nss + bn[2],
                                       sr + br[2], bl[2], ml);
                        }
                    }
                    if (allow_vac) {
                        const int nv1 = prep(x + 1, 1, rp);
                        const int nv2 = (left == 0) ? -1 : prep(x + 1, 2, rp);
                        const int db = (left == 0 ? 1 : 0) + ext_dom;
                        {
                            const int d = db + 1;
                            double mv = 1.0;
                            int hv = 0;
                            for (int t = 1; t < d; ++t) {
                                mv = mv * z;
                                hv = 1;
                            }
                            if (mv != 0.0) {
                                add_scaled(nx + static_cast<std::size_t>(f | hv) * op +
                                               static_cast<std::size_t>(nv1) * nss + bn[0],
                                           sr + br[0], bl[0], mv);
                            }
                        }
                        {
                            const int nv = (db >= 1) ? nv1 : nv2;
                            double mv = 1.0;
                            int hv = 0;
                            for (int t = 1; t < db; ++t) {
                                mv = mv * z;
                                hv = 1;
                            }
                            if (mv != 0.0) {
                                add_scaled(nx + static_cast<std::size_t>(f | hv) * op +
                                               static_cast<std::size_t>(nv) * nss + bn[1],
                                           sr + br[1], bl[1], mv);
                            }
                        }
                    }
                }
            }
            std::swap(c, nx);
        }
        const int fo = boundary_row ? 2 : 0;
        for (int f = 0; f < 2; ++f) {
            const double* sf = c + static_cast<std::size_t>(f + fo) * sW;
            double* df = st.data() + static_cast<std::size_t>(f) * sW;
            for (int r = 0; r < sz[W]; ++r) {
                df[rev_map[static_cast<std::size_t>(r)]] = sf[r];
            }
        }
    }

    // Exact transpose of step_fixed2_fwd (with first_row = false).
    TM_NOINLINE void step_fixed2_bwd(std::vector<double>& st,
                                     double z,
                                     bool boundary_row,
                                     int q,
                                     int x_off,
                                     int y_abs,
                                     std::vector<double>& bA,
                                     std::vector<double>& bB) const {
        const std::size_t sW = static_cast<std::size_t>(sz[W]);
        const int nf = boundary_row ? 4 : 2;
        std::fill(bA.data(), bA.data() + sW * static_cast<std::size_t>(nf), 0.0);
        const int fo = boundary_row ? 2 : 0;
        for (int f = 0; f < 2; ++f) {
            const double* sf = st.data() + static_cast<std::size_t>(f) * sW;
            double* df = bA.data() + static_cast<std::size_t>(f + fo) * sW;
            for (int r = 0; r < sz[W]; ++r) {
                df[r] = sf[rev_map[static_cast<std::size_t>(r)]];
            }
        }
        double* nx = bA.data();
        double* c = bB.data();
        const int bel_bit = boundary_row ? 2 : 1;
        for (int x = W - 1; x >= 0; --x) {
            const int sp = sz[x];
            const int ss = sz[W - x];
            const int nsp = sz[x + 1];
            const int nss = sz[W - x - 1];
            const std::size_t ip = static_cast<std::size_t>(sp) * ss;
            const std::size_t op = static_cast<std::size_t>(nsp) * nss;
            std::fill(c, c + ip * static_cast<std::size_t>(nf), 0.0);
            const int ks = W - x;
            const int br[3] = {0, o1[ks], o2[ks]};
            const int bn[3] = {t0_lo[ks], 0, t2_lo[ks]};
            const int bl[3] = {o1[ks], o2[ks] - o1[ks], ss - o2[ks]};
            bool allow_occ = true;
            bool allow_vac = true;
            double occ_m = 1.0;
            int occ_h = 0;
            int ext_dom = 0;
            if (x == 0) {
                if (gs(q, x_off - 1, y_abs)) {
                    allow_occ = false;
                    ++ext_dom;
                } else if (gs(q, x_off, y_abs)) {
                    allow_vac = false;
                } else {
                    occ_m = occ_m * z;
                    occ_h = 1;
                }
            }
            if (x == W - 1) {
                const int rx = x_off + W - 1;
                if (gs(q, rx + 1, y_abs)) {
                    allow_occ = false;
                    ++ext_dom;
                } else if (gs(q, rx, y_abs)) {
                    allow_vac = false;
                } else {
                    occ_m = occ_m * z;
                    occ_h = 1;
                }
            }
            if (occ_m == 0.0) allow_occ = false;
            for (int f = 0; f < nf; ++f) {
                double* df = c + static_cast<std::size_t>(f) * ip;
                for (int rp = 0; rp < sp; ++rp) {
                    const int left = (x == 0) ? 1 : (rp < o1[x] ? 0 : (rp < o2[x] ? 1 : 2));
                    double* dr = df + static_cast<std::size_t>(rp) * ss;
                    if (allow_occ && left != 0) {
                        int no;
                        double ml = occ_m;
                        int hl = occ_h;
                        if (x == 0) {
                            no = prep(1, 0, 0);
                        } else if (left == 1) {
                            no = prep(x + 1, 0, rp);
                            ml = ml * z;
                            hl = 1;
                        } else {
                            no = prep(x + 1, 0, o1[x] + (rp - o2[x] + t2_lo[x]));
                        }
                        if (ml != 0.0) {
                            if (z != 0.0) {
                                add_scaled(dr + br[1],
                                           nx + static_cast<std::size_t>(f | hl | bel_bit) * op +
                                               static_cast<std::size_t>(no) * nss + bn[1],
                                           bl[1], ml * z);
                            }
                            add_scaled(dr + br[2],
                                       nx + static_cast<std::size_t>(f | hl) * op +
                                           static_cast<std::size_t>(no) * nss + bn[2],
                                       bl[2], ml);
                        }
                    }
                    if (allow_vac) {
                        const int nv1 = prep(x + 1, 1, rp);
                        const int nv2 = (left == 0) ? -1 : prep(x + 1, 2, rp);
                        const int db = (left == 0 ? 1 : 0) + ext_dom;
                        {
                            const int d = db + 1;
                            double mv = 1.0;
                            int hv = 0;
                            for (int t = 1; t < d; ++t) {
                                mv = mv * z;
                                hv = 1;
                            }
                            if (mv != 0.0) {
                                add_scaled(dr + br[0],
                                           nx + static_cast<std::size_t>(f | hv) * op +
                                               static_cast<std::size_t>(nv1) * nss + bn[0],
                                           bl[0], mv);
                            }
                        }
                        {
                            const int nv = (db >= 1) ? nv1 : nv2;
                            double mv = 1.0;
                            int hv = 0;
                            for (int t = 1; t < db; ++t) {
                                mv = mv * z;
                                hv = 1;
                            }
                            if (mv != 0.0) {
                                add_scaled(dr + br[1],
                                           nx + static_cast<std::size_t>(f | hv) * op +
                                               static_cast<std::size_t>(nv) * nss + bn[1],
                                           bl[1], mv);
                            }
                        }
                    }
                }
            }
            std::swap(c, nx);
        }
        if (boundary_row) {
            std::memcpy(st.data(), nx, sW * sizeof(double));
            std::memcpy(st.data() + sW, nx + 2 * sW, sW * sizeof(double));
        } else {
            std::memcpy(st.data(), nx, sW * 2 * sizeof(double));
        }
    }

    struct CloseCtx {
        int g0[MAX_W];
        int gdom[MAX_W];
        bool uLp;
        bool uRp;
        int fixL_q;
        int fixR_q;
        const double* zv;
        const double* st;
        double* out_cv;
        double acc;
    };

    void close_rec(CloseCtx& ctx, int x, int nc, int r, double m,
                   bool tr, bool nl, bool nr) const {
        if (x < 0) {
            const std::size_t sW = static_cast<std::size_t>(sz[W]);
            for (int f = 0; f < 8; ++f) {
                if (!((f >> 2) & 1) && !tr) continue;
                if (nl && ((f >> 1) & 1)) continue;
                if (nr && (f & 1)) continue;
                const std::size_t idx = static_cast<std::size_t>(f) * sW +
                                        static_cast<std::size_t>(r);
                if (ctx.out_cv != nullptr) {
                    ctx.out_cv[idx] = ctx.out_cv[idx] + m;
                } else {
                    ctx.acc = ctx.acc + ctx.st[idx] * m;
                }
            }
            return;
        }
        const bool freeL = (x == 0 && ctx.fixL_q < 0);
        const bool freeR = (x == W - 1 && ctx.fixR_q < 0);
        for (int c = 0; c < 3; ++c) {
            if (x < W - 1 && ((c == 0 && nc != 1) || (c == 2 && nc == 0))) continue;
            double nm = m;
            bool nt = tr;
            bool nnl = nl;
            bool nnr = nr;
            if (ctx.g0[x]) {
                if (c == 0) continue;
                if (c == 1) {
                    if (ctx.zv[x] == 0.0) continue;
                    nm = nm * ctx.zv[x];
                    nt = true;
                }
            } else if (c == 0) {
                if (ctx.gdom[x]) continue;
            } else if (!freeL && !freeR) {
                if (c == 2 || !ctx.gdom[x]) continue;
            } else if (freeL) {
                const bool um = (c == 2);
                const bool u0 = !ctx.gdom[0];
                if ((um && u0) || (u0 && ctx.uLp)) continue;
                if (um) nnl = true;
            } else {
                const bool um = (c == 2);
                const bool u0 = !ctx.gdom[W - 1];
                if ((um && u0) || (u0 && ctx.uRp)) continue;
                if (um) nnr = true;
            }
            close_rec(ctx, x - 1, c, prep(W - x, c, r), nm, nt, nnl, nnr);
        }
    }

    TM_NOINLINE std::array<double, 10> close_all(const double* st,
                                                 const std::vector<double>& zv,
                                                 int y_top,
                                                 int only_qt,
                                                 int fixL_q,
                                                 int fixR_q,
                                                 int x_off,
                                                 double* out_cv) const {
        std::array<double, 10> out{};
        const int q0 = (only_qt >= 0) ? only_qt : 0;
        const int q1 = (only_qt >= 0) ? only_qt : 9;
        for (int qt = q0; qt <= q1; ++qt) {
            CloseCtx ctx{};
            ctx.fixL_q = fixL_q;
            ctx.fixR_q = fixR_q;
            ctx.zv = zv.data();
            ctx.st = st;
            ctx.out_cv = out_cv;
            ctx.acc = 0.0;
            for (int x = 0; x < W; ++x) {
                const int rx = x_off + x;
                ctx.g0[x] = gs(qt, rx, y_top) ? 1 : 0;
                const bool mL = (x == 0 && fixL_q < 0 && gs(qt, rx - 1, y_top));
                const bool mR = (x == W - 1 && fixR_q < 0 && gs(qt, rx + 1, y_top));
                ctx.gdom[x] = (!gs(qt, rx, y_top - 1) && !mL && !mR) ? 1 : 0;
            }
            ctx.uLp = (fixL_q < 0) && gs(qt, x_off - 1, y_top + 1);
            ctx.uRp = (fixR_q < 0) && gs(qt, x_off + W, y_top + 1);
            close_rec(ctx, W - 1, -1, 0, 1.0, false, false, false);
            out[static_cast<std::size_t>(qt)] = ctx.acc;
        }
        return out;
    }

    void close_fixed2_rec(const int* g0, const int* gdom, double z,
                          const double* st, double* out_cv, double& acc,
                          int x, int nc, int r, double m, bool tr) const {
        if (x < 0) {
            const std::size_t sW = static_cast<std::size_t>(sz[W]);
            const std::size_t ri = static_cast<std::size_t>(r);
            if (out_cv != nullptr) {
                if (tr) out_cv[ri] = out_cv[ri] + m;
                out_cv[sW + ri] = out_cv[sW + ri] + m;
            } else {
                if (tr) acc = acc + (st[ri] + st[sW + ri]) * m;
                else acc = acc + st[sW + ri] * m;
            }
            return;
        }
        for (int c = 0; c < 3; ++c) {
            if (x < W - 1 && ((c == 0 && nc != 1) || (c == 2 && nc == 0))) continue;
            if (g0[x]) {
                if (c == 0) continue;
                if (c == 1) {
                    if (z == 0.0) continue;
                    close_fixed2_rec(g0, gdom, z, st, out_cv, acc,
                                     x - 1, c, prep(W - x, c, r), m * z, true);
                } else {
                    close_fixed2_rec(g0, gdom, z, st, out_cv, acc,
                                     x - 1, c, prep(W - x, c, r), m, tr);
                }
            } else {
                if (c == 0 && !gdom[x]) {
                    close_fixed2_rec(g0, gdom, z, st, out_cv, acc,
                                     x - 1, c, prep(W - x, c, r), m, tr);
                } else if (c == 1 && gdom[x]) {
                    close_fixed2_rec(g0, gdom, z, st, out_cv, acc,
                                     x - 1, c, prep(W - x, c, r), m, tr);
                }
            }
        }
    }

    TM_NOINLINE double close_fixed2(const double* st, double z, int q,
                                    int x_off, int y_top, double* out_cv) const {
        int g0[MAX_W];
        int gdom[MAX_W];
        for (int x = 0; x < W; ++x) {
            const int rx = x_off + x;
            g0[x] = gs(q, rx, y_top) ? 1 : 0;
            gdom[x] = !gs(q, rx, y_top - 1) ? 1 : 0;
        }
        double acc = 0.0;
        close_fixed2_rec(g0, gdom, z, st, out_cv, acc, W - 1, -1, 0, 1.0, false);
        return acc;
    }

    std::vector<double> init_state8(int qb, int fixL_q, int fixR_q, int x_off) const {
        const std::size_t sW = static_cast<std::size_t>(sz[W]);
        int r0 = 0;
        for (int x = W - 1; x >= 0; --x) {
            const int rx = x_off + x;
            int c;
            if (gs(qb, rx, -1)) {
                c = 0;
            } else {
                const bool mL = (x == 0 && fixL_q < 0 && gs(qb, rx - 1, -1));
                const bool mR = (x == W - 1 && fixR_q < 0 && gs(qb, rx + 1, -1));
                c = (!gs(qb, rx, 0) && !mL && !mR) ? 1 : 2;
            }
            r0 = prep(W - x, c, r0);
        }
        const int lb0 = (fixL_q < 0 && gs(qb, x_off - 1, -2)) ? 1 : 0;
        const int rb0 = (fixR_q < 0 && gs(qb, x_off + W, -2)) ? 1 : 0;
        std::vector<double> st(sW * 8, 0.0);
        st[static_cast<std::size_t>((lb0 << 1) | rb0) * sW + static_cast<std::size_t>(r0)] = 1.0;
        return st;
    }

    std::vector<double> init_state2(int q, int x_off) const {
        const std::size_t sW = static_cast<std::size_t>(sz[W]);
        int r0 = 0;
        for (int x = W - 1; x >= 0; --x) {
            const int rx = x_off + x;
            const int c = gs(q, rx, -1) ? 0 : (gs(q, rx, 0) ? 2 : 1);
            r0 = prep(W - x, c, r0);
        }
        std::vector<double> st(sW * 2, 0.0);
        st[static_cast<std::size_t>(r0)] = 1.0;
        return st;
    }
};

static int parse_rmode(const char* s) {
    const std::string rs(s);
    if (rs == "up") return FE_UPWARD;
    if (rs == "down") return FE_DOWNWARD;
    die("rounding mode must be 'up' or 'down'");
}

static void run_cw_check(const std::vector<double>& h_hat,
                         const std::vector<double>& g_hat,
                         std::uint64_t rho_num,
                         std::uint64_t rho_den,
                         double z_probe) {
    if (!is_pow2(rho_den) || rho_den > (1ULL << 30) || rho_num >= (1ULL << 26)) {
        die("rho requires power-of-2 rho_den <= 2^30 and rho_num < 2^26");
    }
    const double rho = make_dyadic(rho_num, rho_den);

    // Diagnostic max ratio (under FE_UPWARD, isolated from certified check).
    set_and_check_round(FE_UPWARD, z_probe);
    double cw_max = 0.0;
    std::size_t cw_zeros = 0;
    diag_cw_max_up(h_hat.data(), g_hat.data(), h_hat.size(), &cw_max, &cw_zeros);
    std::feclearexcept(FE_ALL_EXCEPT);

    // Certified check: g_hat[i] <= fl_down(rho * h_hat[i]) for every i.
    set_and_check_round(FE_DOWNWARD, z_probe);
    const std::size_t bad =
        count_cw_violations_down(h_hat.data(), g_hat.data(), h_hat.size(), rho);
    check_no_bad_except("count_cw_violations_down");
    check_rounding(FE_DOWNWARD, z_probe);
    std::fesetround(FE_TONEAREST);
    TM_BARRIER();

    std::printf("CW_MAX %a %zu\n", cw_max, cw_zeros);
    if (bad != 0) {
        std::printf("CW_CERT FAIL %zu\n", bad);
        std::exit(2);
    }
    std::printf("CW_CERT PASS %llu/%llu\n",
                static_cast<unsigned long long>(rho_num),
                static_cast<unsigned long long>(rho_den));
}

int main(int argc, char** argv) {
    if (argc < 3) {
        die("insufficient arguments");
    }
    const std::string mode(argv[1]);
    const int rmode = parse_rmode(argv[2]);
    constexpr std::uint64_t MAX_NUM = (1ULL << 17) - 1;
    constexpr std::uint64_t MAX_DEN = (1ULL << 20);

    if (mode == "free_strip" || mode == "free_strip_allq") {
        if (argc < 8) die("free_strip: insufficient arguments");
        const int W = parse_int_range(argv[3], 2, SliceTM::MAX_W, "W");
        const int B = parse_int_range(argv[4], 1, 20, "B");
        const int Rs = parse_int_range(argv[5], 1, 30, "Rs");
        const int Rb = parse_int_range(argv[6], 0, 30, "Rb");
        const std::uint64_t den = parse_u64(argv[7], MAX_DEN, "den");
        if (!is_pow2(den)) die("den must be a power of 2");
        const int base_argc = 8 + W;
        const bool has_rho = (argc == base_argc + 2);
        if (argc != base_argc && !has_rho) die("free_strip: wrong argument count");
        if (has_rho && (Rb == 0 || rmode != FE_UPWARD)) {
            die("free_strip: rho requires Rb > 0 and rounding mode 'up'");
        }
        std::vector<double> zv(static_cast<std::size_t>(W), 0.0);
        double z_probe = 0.25;
        for (int x = 0; x < W; ++x) {
            const std::uint64_t num = parse_u64(argv[8 + x], MAX_NUM, "z_x");
            zv[static_cast<std::size_t>(x)] = make_dyadic(num, den);
            if (zv[static_cast<std::size_t>(x)] > 0.0 && zv[static_cast<std::size_t>(x)] < 1.0) {
                z_probe = zv[static_cast<std::size_t>(x)];
            }
        }
        std::uint64_t rho_num = 0, rho_den = 1;
        if (has_rho) {
            rho_num = parse_u64(argv[base_argc], (1ULL << 26) - 1, "rho_num");
            rho_den = parse_u64(argv[base_argc + 1], (1ULL << 30), "rho_den");
            if (!is_pow2(rho_den)) die("rho_den must be a power of 2");
        }
        const int nq = (mode == "free_strip_allq") ? 10 : 5;
        SliceTM tm(W);
        std::vector<double> bA(tm.max_bp * 16, 0.0);
        std::vector<double> bB(tm.max_bp * 16, 0.0);
        const std::vector<double> zz(static_cast<std::size_t>(W), 0.0);
        std::vector<std::vector<double>> uRs(static_cast<std::size_t>(nq));
        std::vector<std::vector<std::array<double, 10>>> wmat(
            static_cast<std::size_t>(nq),
            std::vector<std::array<double, 10>>(static_cast<std::size_t>(Rs + 1)));

        set_and_check_round(rmode, z_probe);
        for (int q = 0; q < nq; ++q) {
            std::vector<double> st = tm.init_state8(q, -1, -1, 0);
            for (int r = 1; r <= Rs; ++r) {
                for (int b = 0; b < B; ++b) {
                    const int y = (r - 1) * B + b;
                    tm.step_row_fwd(st, zv, (y == 0) ? zz : zv, y == 0,
                                    (r >= 2 && b == 0), bA, bB, -1, 0.0, -1, 0.0, 0, y);
                }
                wmat[static_cast<std::size_t>(q)][static_cast<std::size_t>(r)] =
                    tm.close_all(st.data(), zv, r * B, -1, -1, -1, 0, nullptr);
            }
            if (Rb > 0) uRs[static_cast<std::size_t>(q)] = std::move(st);
        }

        std::vector<std::vector<double>> wtot(
            static_cast<std::size_t>(nq),
            std::vector<double>(static_cast<std::size_t>(Rb + 1), 0.0));
        std::vector<double> h, h_prev;
        if (Rb > 0) {
            h.assign(static_cast<std::size_t>(tm.sz[W]) * 8, 0.0);
            tm.close_all(nullptr, zv, 0, -1, -1, -1, 0, h.data());
            for (int q = 0; q < nq; ++q) {
                wtot[static_cast<std::size_t>(q)][0] =
                    dot_vec(h.data(), uRs[static_cast<std::size_t>(q)].data(), h.size());
            }
            for (int j = 1; j <= Rb; ++j) {
                if (has_rho && j == Rb) h_prev = h;
                for (int b = B - 1; b >= 0; --b) {
                    tm.step_row_bwd(h, zv, (b == 0), bA, bB);
                }
                for (int q = 0; q < nq; ++q) {
                    wtot[static_cast<std::size_t>(q)][static_cast<std::size_t>(j)] =
                        dot_vec(h.data(), uRs[static_cast<std::size_t>(q)].data(), h.size());
                }
            }
        }
        check_no_bad_except("free_strip");
        check_rounding(rmode, z_probe);
        std::fesetround(FE_TONEAREST);
        TM_BARRIER();

        for (int q = 0; q < nq; ++q) {
            for (int r = 1; r <= Rs; ++r) {
                for (int qt = 0; qt < 10; ++qt) {
                    const double v = wmat[static_cast<std::size_t>(q)]
                                         [static_cast<std::size_t>(r)]
                                         [static_cast<std::size_t>(qt)];
                    require_nonneg_finite(v, "WMAT");
                    std::printf("WMAT %d %d %d %a\n", q, r, qt, v);
                }
            }
            if (Rb > 0) {
                const double v0 = wtot[static_cast<std::size_t>(q)][0];
                require_nonneg_finite(v0, "WTOT0");
                std::printf("WTOT0 %d %a\n", q, v0);
                for (int j = 1; j <= Rb; ++j) {
                    const double v = wtot[static_cast<std::size_t>(q)][static_cast<std::size_t>(j)];
                    require_nonneg_finite(v, "WTOT");
                    std::printf("WTOT %d %d %a\n", q, Rs + j, v);
                }
            }
        }
        if (has_rho) {
            // Free large scratch buffers before CW check.
            std::vector<double>().swap(bA);
            std::vector<double>().swap(bB);
            run_cw_check(h_prev, h, rho_num, rho_den, z_probe);
        }
        return 0;
    }

    if (mode == "semi_fixed") {
        if (argc < 12) die("semi_fixed: insufficient arguments");
        const int Wsub = parse_int_range(argv[3], 1, SliceTM::MAX_W, "Wsub");
        const int x_off = parse_int_range(argv[4], -100, 100, "x_off");
        const int fixL = parse_int_range(argv[5], 0, 1, "fixL");
        const int fixR = parse_int_range(argv[6], 0, 1, "fixR");
        if (Wsub == 1 && fixL == 0 && fixR == 0) {
            die("semi_fixed: Wsub=1 requires at least one fixed side");
        }
        const int B = parse_int_range(argv[7], 1, 20, "B");
        const int Rmax = parse_int_range(argv[8], 1, 30, "Rmax");
        const int qb = parse_int_range(argv[9], 0, 9, "qb");
        const std::uint64_t den = parse_u64(argv[10], MAX_DEN, "den");
        if (!is_pow2(den)) die("den must be a power of 2");
        if (argc != 13 + Wsub) die("semi_fixed: wrong argument count");
        const double zfL = make_dyadic(parse_u64(argv[11], MAX_NUM, "zfL"), den);
        std::vector<double> zv(static_cast<std::size_t>(Wsub), 0.0);
        double z_probe = 0.25;
        for (int x = 0; x < Wsub; ++x) {
            zv[static_cast<std::size_t>(x)] =
                make_dyadic(parse_u64(argv[12 + x], MAX_NUM, "z_x"), den);
            if (zv[static_cast<std::size_t>(x)] > 0.0 && zv[static_cast<std::size_t>(x)] < 1.0) {
                z_probe = zv[static_cast<std::size_t>(x)];
            }
        }
        const double zfR = make_dyadic(parse_u64(argv[12 + Wsub], MAX_NUM, "zfR"), den);
        const int fL = fixL ? qb : -1;
        const int fR = fixR ? qb : -1;

        SliceTM tm(Wsub);
        std::vector<double> bA(tm.max_bp * 16, 0.0);
        std::vector<double> bB(tm.max_bp * 16, 0.0);
        const std::vector<double> zz(static_cast<std::size_t>(Wsub), 0.0);
        std::vector<double> out(static_cast<std::size_t>(Rmax + 1), 0.0);

        set_and_check_round(rmode, z_probe);
        std::vector<double> st = tm.init_state8(qb, fL, fR, x_off);
        for (int r = 1; r <= Rmax; ++r) {
            for (int b = 0; b < B; ++b) {
                const int y = (r - 1) * B + b;
                tm.step_row_fwd(st, zv, (y == 0) ? zz : zv, y == 0,
                                (r >= 2 && b == 0), bA, bB, fL, zfL, fR, zfR, x_off, y);
            }
            out[static_cast<std::size_t>(r)] =
                tm.close_all(st.data(), zv, r * B, qb, fL, fR, x_off, nullptr)
                    [static_cast<std::size_t>(qb)];
        }
        check_no_bad_except("semi_fixed");
        check_rounding(rmode, z_probe);
        std::fesetround(FE_TONEAREST);
        TM_BARRIER();

        for (int r = 1; r <= Rmax; ++r) {
            const double v = out[static_cast<std::size_t>(r)];
            require_nonneg_finite(v, "WFIX");
            std::printf("WFIX %d %a\n", r, v);
        }
        return 0;
    }

    if (mode == "fixed2") {
        if (argc != 11 && argc != 13) die("fixed2: wrong argument count");
        const int Wsub = parse_int_range(argv[3], 1, SliceTM::MAX_W, "Wsub");
        const int x_off = parse_int_range(argv[4], -100, 100, "x_off");
        const int B = parse_int_range(argv[5], 1, 20, "B");
        const int Rs = parse_int_range(argv[6], 1, 30, "Rs");
        const int Rb = parse_int_range(argv[7], 0, 30, "Rb");
        const int q = parse_int_range(argv[8], 0, 9, "q");
        const std::uint64_t num = parse_u64(argv[9], MAX_NUM, "num");
        const std::uint64_t den = parse_u64(argv[10], MAX_DEN, "den");
        if (!is_pow2(den)) die("den must be a power of 2");
        if (Rb > 0 && (B % 5) != 0) die("fixed2: Rb > 0 requires B divisible by 5");
        const bool has_rho = (argc == 13);
        if (has_rho && (Rb == 0 || rmode != FE_UPWARD)) {
            die("fixed2: rho requires Rb > 0 and rounding mode 'up'");
        }
        std::uint64_t rho_num = 0, rho_den = 1;
        if (has_rho) {
            rho_num = parse_u64(argv[11], (1ULL << 26) - 1, "rho_num");
            rho_den = parse_u64(argv[12], (1ULL << 30), "rho_den");
            if (!is_pow2(rho_den)) die("rho_den must be a power of 2");
        }
        const double z = make_dyadic(num, den);

        SliceTM tm(Wsub);
        std::vector<double> bA(tm.max_bp * 4, 0.0);
        std::vector<double> bB(tm.max_bp * 4, 0.0);
        std::vector<double> out(static_cast<std::size_t>(Rs + Rb + 1), 0.0);
        std::vector<double> h, h_prev;

        set_and_check_round(rmode, z);
        std::vector<double> st = tm.init_state2(q, x_off);
        for (int r = 1; r <= Rs; ++r) {
            for (int b = 0; b < B; ++b) {
                const int y = (r - 1) * B + b;
                tm.step_fixed2_fwd(st, z, y == 0, (r >= 2 && b == 0), q, x_off, y, bA, bB);
            }
            out[static_cast<std::size_t>(r)] =
                tm.close_fixed2(st.data(), z, q, x_off, r * B, nullptr);
        }
        if (Rb > 0) {
            h.assign(static_cast<std::size_t>(tm.sz[Wsub]) * 2, 0.0);
            tm.close_fixed2(nullptr, z, q, x_off, 0, h.data());
            for (int j = 1; j <= Rb; ++j) {
                if (has_rho && j == Rb) h_prev = h;
                for (int b = B - 1; b >= 0; --b) {
                    tm.step_fixed2_bwd(h, z, (b == 0), q, x_off, b, bA, bB);
                }
                out[static_cast<std::size_t>(Rs + j)] = dot_vec(h.data(), st.data(), h.size());
            }
        }
        check_no_bad_except("fixed2");
        check_rounding(rmode, z);
        std::fesetround(FE_TONEAREST);
        TM_BARRIER();

        for (int r = 1; r <= Rs + Rb; ++r) {
            const double v = out[static_cast<std::size_t>(r)];
            require_nonneg_finite(v, "WF2");
            std::printf("WF2 %d %a\n", r, v);
        }
        if (has_rho) {
            run_cw_check(h_prev, h, rho_num, rho_den, z);
        }
        return 0;
    }

    die("unknown mode");
}
