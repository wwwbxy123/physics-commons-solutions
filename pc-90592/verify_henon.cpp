// Rigorous computer-assisted verifier for PC-90592:
//   h_top(H|_Lambda) = h_top(F|_Lambda) = h_top(F|_{K_R}) <= U = u_num / u_den
// for the classical Henon map in conjugate form
//   F(x, y) = (7/5 + (3/10) y - x^2, x)
// on Henon's trapping quadrilateral S (CCW vertices v_0, v_1, v_2, v_3).
//
// Zero external data files: builds the forward-invariant dyadic cover U_cov of
// F^{N_0}(S) on [-2, 2]^2 directly from S, builds the two-state (Y, G)
// transition system in strict IEEE-754 binary64 FE_UPWARD interval arithmetic,
// finds a candidate positive weight vector (VN, VL, VG) by heuristic damped
// power iteration (FE_TONEAREST), and certifies every single discounted
// Collatz-Wielandt inequality strictly in FE_UPWARD arithmetic.
//
// Output is bit-identical across --threads values (deterministic batch merge).
// Every floating-point literal in this file is an exact binary64 dyadic value.
// No runtime assert(), no strtod/atof, no libm log/exp/pow/trig/floor/ceil.

#include "iv.hpp"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <condition_variable>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <functional>
#include <limits>
#include <mutex>
#include <string>
#include <thread>
#include <utility>
#include <vector>

using namespace rig;

namespace {

// ---------------------------------------------------------------------------
// Strict integer CLI parsing (ASCII digits only, no strtod/atof/atoi).
// ---------------------------------------------------------------------------
bool parse_i64(const char* s, int64_t lo, int64_t hi, int64_t& out) {
    if (!s || *s == '\0') return false;
    bool neg = false;
    size_t i = 0;
    if (s[0] == '-') {
        neg = true;
        i = 1;
        if (s[1] == '\0') return false;
    }
    uint64_t acc = 0;
    const uint64_t cap = neg ? (uint64_t(INT64_MAX) + 1u) : uint64_t(INT64_MAX);
    for (; s[i] != '\0'; ++i) {
        unsigned char c = (unsigned char)s[i];
        if (c < '0' || c > '9') return false;
        uint64_t d = uint64_t(c - '0');
        if (acc > (cap - d) / 10u) return false;
        acc = acc * 10u + d;
    }
    int64_t v = neg ? (acc == uint64_t(INT64_MAX) + 1u ? INT64_MIN : -int64_t(acc))
                    : int64_t(acc);
    if (v < lo || v > hi) return false;
    out = v;
    return true;
}

// ---------------------------------------------------------------------------
// Persistent thread pool enforcing rounding mode before every task.
// ---------------------------------------------------------------------------
class ThreadPool {
public:
    explicit ThreadPool(int n_threads) : n_(n_threads) {
        if (n_ < 1) fail("ThreadPool n_threads < 1");
        workers_.reserve(size_t(n_ - 1));
        for (int t = 1; t < n_; ++t) {
            workers_.emplace_back(&ThreadPool::worker_entry, this, t);
        }
    }
    ~ThreadPool() {
        {
            std::lock_guard<std::mutex> lk(mu_);
            stop_ = true;
            ++gen_;
        }
        cv_start_.notify_all();
        for (auto& th : workers_) {
            if (th.joinable()) th.join();
        }
    }
    ThreadPool(const ThreadPool&) = delete;
    ThreadPool& operator=(const ThreadPool&) = delete;

    int size() const noexcept { return n_; }

    // Runs fn(tid) for tid in [0, n_). If upward is true, every thread
    // enters and exits fn in FE_UPWARD; otherwise in FE_TONEAREST (and the
    // caller's rounding mode is restored to FE_UPWARD on return).
    void run(bool upward, const std::function<void(int)>& fn) {
        if (n_ == 1) {
            if (upward) set_round_up();
            else set_round_nearest();
            fn(0);
            if (upward) assert_round_up();
            else set_round_up();
            return;
        }
        {
            std::lock_guard<std::mutex> lk(mu_);
            fn_ = &fn;
            upward_ = upward;
            pending_ = n_ - 1;
            ++gen_;
        }
        cv_start_.notify_all();
        if (upward) set_round_up();
        else set_round_nearest();
        fn(0);
        if (upward) assert_round_up();
        else set_round_up();
        {
            std::unique_lock<std::mutex> lk(mu_);
            cv_done_.wait(lk, [this]() { return pending_ == 0; });
            fn_ = nullptr;
        }
        assert_round_up();
    }

private:
    RIG_NOINLINE static void worker_entry(ThreadPool* self, int tid) {
        set_round_up();
        uint64_t seen = 0;
        for (;;) {
            const std::function<void(int)>* fn = nullptr;
            bool up = true;
            {
                std::unique_lock<std::mutex> lk(self->mu_);
                self->cv_start_.wait(lk, [&]() { return self->gen_ != seen; });
                seen = self->gen_;
                if (self->stop_) return;
                fn = self->fn_;
                up = self->upward_;
            }
            if (up) set_round_up();
            else set_round_nearest();
            (*fn)(tid);
            if (up) assert_round_up();
            else set_round_up();
            {
                std::lock_guard<std::mutex> lk(self->mu_);
                if (--self->pending_ == 0) self->cv_done_.notify_one();
            }
        }
    }

    int n_;
    std::mutex mu_;
    std::condition_variable cv_start_, cv_done_;
    const std::function<void(int)>* fn_ = nullptr;
    bool upward_ = true;
    bool stop_ = false;
    int pending_ = 0;
    uint64_t gen_ = 0;
    std::vector<std::thread> workers_;
};

// ---------------------------------------------------------------------------
// Open-addressing hash map uint64_t -> uint32_t (sentinel UINT64_MAX).
// Valid gkeys always have bits 62 and 63 equal to 0.
// ---------------------------------------------------------------------------
class GKeyMap {
public:
    static constexpr uint64_t EMPTY = UINT64_MAX;

    explicit GKeyMap(size_t init_cap = 65536) {
        size_t cap = 16;
        while (cap < init_cap) cap <<= 1;
        keys_.assign(cap, EMPTY);
        vals_.assign(cap, 0);
        mask_ = cap - 1;
    }

    static uint64_t mix(uint64_t x) noexcept {
        x += 0x9e3779b97f4a7c15ULL;
        x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
        x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
        return x ^ (x >> 31);
    }

    // Returns (id, inserted).
    std::pair<uint32_t, bool> get_or_insert(uint64_t k, uint32_t next_id) {
        if (k == EMPTY) fail("GKeyMap sentinel key");
        if ((sz_ + 1) * 2 > keys_.size()) rehash(keys_.size() * 2);
        size_t p = size_t(mix(k)) & mask_;
        for (;;) {
            uint64_t cur = keys_[p];
            if (cur == k) return {vals_[p], false};
            if (cur == EMPTY) {
                keys_[p] = k;
                vals_[p] = next_id;
                ++sz_;
                return {next_id, true};
            }
            p = (p + 1) & mask_;
        }
    }

private:
    void rehash(size_t ncap) {
        std::vector<uint64_t> nk(ncap, EMPTY);
        std::vector<uint32_t> nv(ncap, 0);
        size_t nm = ncap - 1;
        for (size_t i = 0; i < keys_.size(); ++i) {
            uint64_t k = keys_[i];
            if (k == EMPTY) continue;
            size_t p = size_t(mix(k)) & nm;
            while (nk[p] != EMPTY) p = (p + 1) & nm;
            nk[p] = k;
            nv[p] = vals_[i];
        }
        keys_.swap(nk);
        vals_.swap(nv);
        mask_ = nm;
    }

    std::vector<uint64_t> keys_;
    std::vector<uint32_t> vals_;
    size_t mask_ = 0;
    size_t sz_ = 0;
};

// ---------------------------------------------------------------------------
// Explicit little-endian buffered binary writer (no struct-padding leaks).
// ---------------------------------------------------------------------------
class LeWriter {
public:
    explicit LeWriter(const std::string& path) {
        fp_ = std::fopen(path.c_str(), "wb");
        if (!fp_) fail("cannot open output binary file");
        buf_.reserve(1u << 20);
    }
    ~LeWriter() {
        if (fp_) {
            flush();
            std::fclose(fp_);
        }
    }
    LeWriter(const LeWriter&) = delete;
    LeWriter& operator=(const LeWriter&) = delete;

    void bytes(const void* p, size_t n) {
        const auto* b = static_cast<const uint8_t*>(p);
        if (buf_.size() + n > buf_.capacity()) flush();
        if (n > buf_.capacity()) {
            if (std::fwrite(b, 1, n, fp_) != n) fail("binary write error");
        } else {
            buf_.insert(buf_.end(), b, b + n);
        }
    }
    void u8(uint8_t v) { bytes(&v, 1); }
    void u16(uint16_t v) {
        uint8_t b[2] = {uint8_t(v & 0xffu), uint8_t((v >> 8) & 0xffu)};
        bytes(b, 2);
    }
    void u32(uint32_t v) {
        uint8_t b[4] = {uint8_t(v & 0xffu), uint8_t((v >> 8) & 0xffu),
                        uint8_t((v >> 16) & 0xffu), uint8_t((v >> 24) & 0xffu)};
        bytes(b, 4);
    }
    void u64(uint64_t v) {
        uint8_t b[8];
        for (int i = 0; i < 8; ++i) b[i] = uint8_t((v >> (8 * i)) & 0xffu);
        bytes(b, 8);
    }
    void f64(double v) {
        uint64_t bits = 0;
        std::memcpy(&bits, &v, 8);
        u64(bits);
    }
    void close() {
        if (!fp_) return;
        flush();
        if (std::fclose(fp_) != 0) { fp_ = nullptr; fail("binary close error"); }
        fp_ = nullptr;
    }

private:
    void flush() {
        if (!buf_.empty()) {
            if (std::fwrite(buf_.data(), 1, buf_.size(), fp_) != buf_.size())
                fail("binary flush error");
            buf_.clear();
        }
    }
    std::FILE* fp_ = nullptr;
    std::vector<uint8_t> buf_;
};

// ---------------------------------------------------------------------------
// Henon parameters, 2D affine form, Riccati tangent, and 2-jet enclosures.
// ---------------------------------------------------------------------------
struct P2 {
    IV a, b;       // exact enclosures of 7/5 and 3/10
    double am, bm; // heuristic midpoints (used only for non-rigorous guides)
    static P2 make() {
        assert_round_up();
        IV a = IV(7.0) / 5.0;
        IV b = IV(3.0) / 10.0;
        a.check("P.a");
        b.check("P.b");
        return {a, b, a.mid(), b.mid()};
    }
};

// Non-rigorous approximate unit top eigenvector of symmetric [[p, r], [r, q]].
// Soundness never depends on exactness; callers verify ||u|| rigorously.
inline void sym2_top_eig(double p, double q, double r, double& ux, double& uy) noexcept {
    double sc = std::fabs(p);
    if (std::fabs(q) > sc) sc = std::fabs(q);
    if (std::fabs(r) > sc) sc = std::fabs(r);
    if (!(sc > 0.0) || !std::isfinite(sc) ||
        !std::isfinite(p) || !std::isfinite(q) || !std::isfinite(r)) {
        ux = 1.0; uy = 0.0; return;
    }
    p /= sc; q /= sc; r /= sc;
    double diff = p - q;
    double rad2 = diff * diff + 4.0 * r * r;
    if (!(rad2 >= 0.0) || !std::isfinite(rad2)) { ux = 1.0; uy = 0.0; return; }
    double disc = std::sqrt(rad2);
    double vx, vy;
    if (diff >= 0.0) { vx = 0.5 * (diff + disc); vy = r; }
    else             { vx = r; vy = 0.5 * (disc - diff); }
    double n2 = vx * vx + vy * vy;
    if (!(n2 > 0.0) || !std::isfinite(n2)) { ux = 1.0; uy = 0.0; return; }
    double n = std::sqrt(n2);
    if (!(n > 0.0) || !std::isfinite(n)) { ux = 1.0; uy = 0.0; return; }
    ux = vx / n; uy = vy / n;
    if (!std::isfinite(ux) || !std::isfinite(uy)) { ux = 1.0; uy = 0.0; }
}

inline void approx_unit(double vx, double vy, double& ux, double& uy) noexcept {
    if (!std::isfinite(vx) || !std::isfinite(vy)) { ux = 1.0; uy = 0.0; return; }
    double sc = (std::fabs(vx) >= std::fabs(vy)) ? std::fabs(vx) : std::fabs(vy);
    if (!(sc > 0.0) || !std::isfinite(sc)) { ux = 1.0; uy = 0.0; return; }
    vx /= sc; vy /= sc;
    double n2 = vx * vx + vy * vy;
    if (!(n2 > 0.0) || !std::isfinite(n2)) { ux = 1.0; uy = 0.0; return; }
    double n = std::sqrt(n2);
    if (!(n > 0.0) || !std::isfinite(n)) { ux = 1.0; uy = 0.0; return; }
    ux = vx / n; uy = vy / n;
    if (!std::isfinite(ux) || !std::isfinite(uy)) { ux = 1.0; uy = 0.0; }
}

// 2D affine form with 2 linear generators and a 2D rotated remainder:
//   p = (cx, cy) + q1*(a1, b1) + q2*(a2, b2)
//       + q3*ru*(ux, uy) + q4*rv*(-uy, ux),
//   q1, q2, q3, q4 in [-1, 1], ru >= 0, rv >= 0.
struct Aff2 {
    double cx, cy, a1, b1, a2, b2;
    double ux, uy, ru, rv;

    static Aff2 make(double cx, double cy, double a1, double b1, double a2, double b2,
                     double rx = 0.0, double ry = 0.0) noexcept {
        return {cx, cy, a1, b1, a2, b2, 1.0, 0.0, rx, ry};
    }
    double x_rad() const noexcept {
        double e = add_up(std::fabs(a1), std::fabs(a2));
        if (ru != 0.0) e = add_up(e, mul_up(ru, std::fabs(ux)));
        if (rv != 0.0) e = add_up(e, mul_up(rv, std::fabs(uy)));
        return e;
    }
    double y_rad() const noexcept {
        double e = add_up(std::fabs(b1), std::fabs(b2));
        if (ru != 0.0) e = add_up(e, mul_up(ru, std::fabs(uy)));
        if (rv != 0.0) e = add_up(e, mul_up(rv, std::fabs(ux)));
        return e;
    }
    IV x_hull() const noexcept {
        double e = x_rad();
        return IV(sub_dn(cx, e), add_up(cx, e));
    }
    IV y_hull() const noexcept {
        double e = y_rad();
        return IV(sub_dn(cy, e), add_up(cy, e));
    }
    // Upper bound on |wx*(x - cx) + wy*(y - cy)| over all p in Aff2.
    double lin_rad(double wx, double wy) const noexcept {
        double e = add_up((IV(wx) * a1 + IV(wy) * b1).mag(),
                          (IV(wx) * a2 + IV(wy) * b2).mag());
        if (ru != 0.0) e = add_up(e, mul_up(ru, (IV(wx) * ux + IV(wy) * uy).mag()));
        if (rv != 0.0) e = add_up(e, mul_up(rv, (IV(wx) * (-uy) + IV(wy) * ux).mag()));
        return e;
    }
};

inline Aff2 step_aff(const P2& P, const Aff2& s) noexcept {
    double ex = s.x_rad();
    double ex2 = mul_up(ex, ex);
    IV m2c = IV(-2.0) * s.cx;
    IV c_iv = P.a + P.b * s.cy - sqr(IV(s.cx)) - IV(0.0, ex2);
    IV g1 = P.b * s.b1 + m2c * s.a1;
    IV g2 = P.b * s.b2 + m2c * s.a2;
    double ncx = c_iv.mid(), na1 = g1.mid(), na2 = g2.mid();
    double erx = add_up((c_iv - ncx).mag(),
                        add_up((g1 - na1).mag(), (g2 - na2).mag()));
    double l1 = na1 * na1 + s.a1 * s.a1;
    double l2 = na2 * na2 + s.a2 * s.a2;
    double nux, nuy;
    if (l1 >= l2) approx_unit(na1, s.a1, nux, nuy);
    else          approx_unit(na2, s.a2, nux, nuy);
    double un2_lo = (sqr(IV(nux)) + sqr(IV(nuy))).lo;
    if (!(un2_lo > 0.25) || !std::isfinite(un2_lo)) {
        nux = 1.0; nuy = 0.0; un2_lo = 1.0;
    }
    double su = mul_up(erx, std::fabs(nux));
    double sv = mul_up(erx, std::fabs(nuy));
    if (s.ru != 0.0) {
        IV hx = P.b * s.uy + m2c * s.ux;
        IV hy(s.ux);
        su = add_up(su, mul_up(s.ru, (hx * nux + hy * nuy).mag()));
        sv = add_up(sv, mul_up(s.ru, (hx * (-nuy) + hy * nux).mag()));
    }
    if (s.rv != 0.0) {
        IV hx = P.b * s.ux - m2c * s.uy;
        IV hy(-s.uy);
        su = add_up(su, mul_up(s.rv, (hx * nux + hy * nuy).mag()));
        sv = add_up(sv, mul_up(s.rv, (hx * (-nuy) + hy * nux).mag()));
    }
    return {ncx, s.cx, na1, s.a1, na2, s.a2, nux, nuy,
            div_up(su, un2_lo), div_up(sv, un2_lo)};
}

// Forward projective (Riccati) tangent + normalized curvature:
//   v = sgn * rho * u,  sgn in {+1, -1},  rho >= rho_lo > 0,
//   u = (1, s) if ax == 0 else (s, 1),  |w| / rho^3 <= tw.
struct TanState {
    int ax;
    int sgn;
    IV s;
    double rho_lo;
    double tw;
};

inline bool step_tan(const P2& P, const IV& xh, TanState& T,
                     bool need_tw, double* fac_out = nullptr) {
    if (!xh.is_valid() || !T.s.is_valid()) return false;
    IV m2x = -2.0 * xh;
    double fac_lo = 1.0;
    if (T.ax == 0) {
        IV g = m2x + P.b * T.s;
        if (!g.is_valid()) return false;
        double gm = g.mig();
        if (gm >= 1.0) {
            T.sgn = (g.lo > 0.0) ? T.sgn : -T.sgn;
            T.s = IV(1.0) / g;
            fac_lo = gm;
            T.rho_lo = mul_dn(T.rho_lo, gm);
            if (need_tw) {
                double f3 = mul_dn(gm, mul_dn(gm, gm));
                if (!(f3 > 0.0)) return false;
                T.tw = div_up(add_up(mul_up(P.b.hi, T.tw), 2.0), f3);
            }
        } else {
            T.ax = 1;
            T.s = g;
            fac_lo = 1.0;
            if (need_tw) T.tw = add_up(mul_up(P.b.hi, T.tw), 2.0);
        }
    } else {
        IV g = m2x * T.s + P.b;
        if (!g.is_valid()) return false;
        double gm = g.mig(), sm = T.s.mig();
        double uxm = T.s.mag();
        if (gm >= sm && gm > 0.0) {
            // For fixed c in m2x and b > 0, s -> s / (c*s + b) has derivative
            // b / (c*s + b)^2 > 0, and c*s + b in g never vanishes on T.s.
            IV d0 = m2x * T.s.lo + P.b;
            IV d1 = m2x * T.s.hi + P.b;
            if (!d0.strictly_nonzero() || !d1.strictly_nonzero()) return false;
            T.ax = 0;
            T.sgn = (g.lo > 0.0) ? T.sgn : -T.sgn;
            T.s = hull(IV(T.s.lo) / d0, IV(T.s.hi) / d1);
            fac_lo = gm;
        } else if (sm > 0.0) {
            T.sgn = (T.s.lo > 0.0) ? T.sgn : -T.sgn;
            T.s = m2x + P.b / T.s;
            fac_lo = sm;
        } else {
            return false;
        }
        T.rho_lo = mul_dn(T.rho_lo, fac_lo);
        if (need_tw) {
            double f3 = mul_dn(fac_lo, mul_dn(fac_lo, fac_lo));
            if (!(f3 > 0.0)) return false;
            double u3 = mul_up(uxm, mul_up(uxm, uxm));
            T.tw = div_up(add_up(mul_up(P.b.hi, T.tw), mul_up(2.0, u3)), f3);
        }
    }
    if (fac_out) *fac_out = fac_lo;
    return T.s.is_valid() && std::isfinite(T.rho_lo) && T.rho_lo > 0.0 &&
           std::isfinite(fac_lo) && fac_lo > 0.0 &&
           (!need_tw || (std::isfinite(T.tw) && T.tw >= 0.0));
}

// Non-rigorous midpoint Jacobian of F^m for choosing heuristic v1 and ns.
inline void mid_jac(const P2& P, double x, double y, int m,
                    double& j00, double& j01, double& j10, double& j11) noexcept {
    j00 = 1.0; j01 = 0.0; j10 = 0.0; j11 = 1.0;
    for (int t = 0; t < m; ++t) {
        double m2x = -2.0 * x;
        double n00 = m2x * j00 + P.bm * j10;
        double n01 = m2x * j01 + P.bm * j11;
        j10 = j00; j11 = j01; j00 = n00; j01 = n01;
        double xn = P.am + P.bm * y - x * x;
        y = x; x = xn;
    }
}

struct Jet2 { double L1, L2; };

// Rigorous upper bounds L1 >= sup ||DF^m||_2 and L2 >= sup ||D^2 F^m|| on s.
inline Jet2 eval_l1l2(const P2& P, Aff2 s, int m) {
    IV j00(1.0), j01(0.0), j10(0.0), j11(1.0);
    IV h0_00(0.0), h0_01(0.0), h0_11(0.0);
    IV h1_00(0.0), h1_01(0.0), h1_11(0.0);
    for (int t = 0; t < m; ++t) {
        IV xh = s.x_hull();
        xh.check("eval_l1l2 xh");
        IV m2x = -2.0 * xh;
        IV n00 = m2x * h0_00 + P.b * h1_00 - 2.0 * sqr(j00);
        IV n01 = m2x * h0_01 + P.b * h1_01 - 2.0 * (j00 * j01);
        IV n11 = m2x * h0_11 + P.b * h1_11 - 2.0 * sqr(j01);
        h1_00 = h0_00; h1_01 = h0_01; h1_11 = h0_11;
        h0_00 = n00; h0_01 = n01; h0_11 = n11;
        IV nj00 = m2x * j00 + P.b * j10;
        IV nj01 = m2x * j01 + P.b * j11;
        j10 = j00; j11 = j01; j00 = nj00; j01 = nj01;
        s = step_aff(P, s);
    }
    IV j2 = sqr(j00) + sqr(j01) + sqr(j10) + sqr(j11);
    IV h2 = sqr(h0_00) + 2.0 * sqr(h0_01) + sqr(h0_11)
          + sqr(h1_00) + 2.0 * sqr(h1_01) + sqr(h1_11);
    j2.check("eval_l1l2 j2");
    h2.check("eval_l1l2 h2");
    return {sqrt_up(j2.hi), sqrt_up(h2.hi)};
}

// Propagate s for m steps and compute:
//  (1) exact-determinant fast cone:
//        |e_m x (DF^m v)| / (||e_m|| ||DF^m v||) <= b^m ||u_0|| / (||e_m|| vmin),
//  (2) exact-determinant curvature bound kap_out <= K_0 on fast pieces via
//        w_m = (-b)^m w_0 + 2 sum_{t=0}^{m-1} (-b)^{m-1-t} (x_t')^3.
inline bool eval_sub_cone(const P2& P, Aff2 s, int m, const double* bpow,
                          double v1x, double v1y, double vmin, double eps_Y, double K_0,
                          Aff2& pos_out, int& ax_out, IV& m_out, double& kap_out) {
    kap_out = K_0;
    TanState T;
    if (std::fabs(v1x) >= std::fabs(v1y) && std::fabs(v1x) > 0.0) {
        double s0 = v1y / v1x;
        if (!std::isfinite(s0)) s0 = 0.0;
        T = {0, 1, IV(s0), 1.0, 0.0};
    } else if (std::fabs(v1y) > 0.0) {
        double s0 = v1x / v1y;
        if (!std::isfinite(s0)) s0 = 0.0;
        T = {1, 1, IV(s0), 1.0, 0.0};
    } else {
        T = {0, 1, IV(0.0), 1.0, 0.0};
    }
    double u0_hi = sqrt_up(add_up(1.0, mul_up(T.s.mag(), T.s.mag())));
    IV m2xs[24];
    double uxm[24], e_lo_arr[24], fac_arr[24], fwd_norm[24];
    IV f00(1.0), f01(0.0), f10(0.0), f11(1.0);
    bool tok = true;
    for (int t = 0; t < m; ++t) {
        IV xh = s.x_hull();
        xh.check("eval_sub_cone xh");
        m2xs[t] = -2.0 * xh;
        if (tok) {
            uxm[t] = (T.ax == 0) ? 1.0 : T.s.mag();
            double sm = T.s.mig();
            e_lo_arr[t] = mul_dn(T.rho_lo, sqrt_dn(add_dn(1.0, mul_dn(sm, sm))));
            if (t == 0) {
                fwd_norm[t] = 1.0; // ||I||_2 = 1
            } else {
                IV fn2 = sqr(f00) + sqr(f01) + sqr(f10) + sqr(f11);
                if (!fn2.is_valid()) tok = false;
                else fwd_norm[t] = sqrt_up(fn2.hi);
            }
            if (tok) tok = step_tan(P, xh, T, false, &fac_arr[t]);
            IV nf00 = m2xs[t] * f00 + P.b * f10;
            IV nf01 = m2xs[t] * f01 + P.b * f11;
            f10 = f00; f11 = f01; f00 = nf00; f01 = nf01;
        }
        s = step_aff(P, s);
    }
    pos_out = s;
    if (!tok) return false;
    double smig = T.s.mig();
    double un_m_lo = sqrt_dn(add_dn(1.0, mul_dn(smig, smig)));
    double e_m_lo = mul_dn(T.rho_lo, un_m_lo);
    double denom = mul_dn(e_m_lo, vmin);
    if (!(denom > 0.0) || !std::isfinite(denom)) return false;
    double sa = div_up(mul_up(bpow[m], u0_hi), denom);
    if (!(sa >= 0.0 && sa < 0.25)) return false;
    double ca2_lo = sub_dn(1.0, mul_up(sa, sa));
    if (!(ca2_lo > 0.0)) return false;
    double ca_lo = sqrt_dn(ca2_lo);
    double ta = div_up(sa, ca_lo);
    if (!std::isfinite(ta) || !(ta >= 0.0)) return false;
    int ax = T.ax;
    IV sl = T.s;
    if (std::fabs(sl.mid()) > 1.0 && sl.strictly_nonzero()) {
        ax = 1 - ax;
        sl = IV(1.0) / sl;
    }
    if (!sl.is_valid() || !(mul_up(sl.mag(), ta) < 0.875)) return false;
    IV d_lo = IV(1.0) + IV(sl.lo) * ta;
    IV d_hi = IV(1.0) - IV(sl.hi) * ta;
    if (!d_lo.strictly_nonzero() || !d_hi.strictly_nonzero()) return false;
    IV lo_iv = (IV(sl.lo) - ta) / d_lo;
    IV hi_iv = (IV(sl.hi) + ta) / d_hi;
    if (!lo_iv.is_valid() || !hi_iv.is_valid()) return false;
    ax_out = ax;
    m_out = IV(lo_iv.lo, hi_iv.hi);
    if (!m_out.is_valid()) return false;

    // Curvature bound (falls back safely to K_0 on any overflow/nonfinite).
    double vm3 = mul_dn(vmin, mul_dn(vmin, vmin));
    double vm3e = mul_dn(vm3, eps_Y);
    if (!(vm3e > 0.0) || !std::isfinite(vm3e)) return true;
    double kap = div_up(bpow[m], vm3e);
    IV b00(1.0), b01(0.0), b10(0.0), b11(1.0); // B_t = DF^{m-t}(F^t(p))
    double prod_fac = 1.0;                      // prod_{j=t}^{m-1} fac_lo[j]
    bool kok = std::isfinite(kap);
    for (int t = m - 1; t >= 0 && kok; --t) {
        IV nb00 = b00 * m2xs[t] + b01;
        IV nb01 = b00 * P.b;
        IV nb10 = b10 * m2xs[t] + b11;
        IV nb11 = b10 * P.b;
        b00 = nb00; b01 = nb01; b10 = nb10; b11 = nb11;
        prod_fac = mul_dn(prod_fac, fac_arr[t]);
        double r_dir = div_up(fwd_norm[t], vmin);
        if (!std::isfinite(r_dir) || !(r_dir >= 0.0)) { kok = false; break; }
        double rt = r_dir;
        IV bn2 = sqr(b00) + sqr(b01) + sqr(b10) + sqr(b11);
        double pf_den = mul_dn(un_m_lo, prod_fac);
        if (bn2.is_valid() && pf_den > 0.0 && e_lo_arr[t] > 0.0) {
            double bnorm = sqrt_up(bn2.hi);
            double t1 = div_up(uxm[t], pf_den);
            double t2 = mul_up(div_up(mul_up(bpow[t], u0_hi), vmin),
                               add_up(div_up(bnorm, e_m_lo), div_up(1.0, e_lo_arr[t])));
            double r_det = add_up(t1, t2);
            if (std::isfinite(r_det) && r_det >= 0.0 && r_det < rt) rt = r_det;
        }
        if (t == m - 1 && rt > 1.0) rt = 1.0; // v_{m-1, x} = v_{m, y}
        double r3 = mul_up(rt, mul_up(rt, rt));
        kap = add_up(kap, mul_up(2.0, mul_up(bpow[m - 1 - t], r3)));
        if (!std::isfinite(kap)) kok = false;
    }
    if (kok && kap >= 0.0 && kap < K_0) kap_out = kap;
    return true;
}

// ---------------------------------------------------------------------------
// Grid keys, exact dyadic indexing, trapping check, and cover construction.
// ---------------------------------------------------------------------------
inline uint64_t ykey(int ix, int iy) noexcept {
    return (uint64_t(uint32_t(ix)) << 32) | uint32_t(iy);
}
// Bits: [63:62]=0, [61]=tier, [60]=ax, [59:44]=ix, [43:32]=ic, [31:0]=ib (int32).
inline uint64_t gkey(int tier, int ax, int ix, int ic, int ib) noexcept {
    return (uint64_t(tier & 1) << 61) | (uint64_t(ax & 1) << 60)
         | (uint64_t(uint32_t(ix) & 0xffffu) << 44)
         | (uint64_t(uint32_t(ic) & 0xfffu) << 32)
         | uint64_t(uint32_t(ib));
}
inline void unpack_g(uint64_t k, int& tier, int& ax, int& ix, int& ic, int& ib) noexcept {
    tier = int((k >> 61) & 1);
    ax = int((k >> 60) & 1);
    ix = int((k >> 44) & 0xffffu);
    ic = int((k >> 32) & 0xfffu);
    ib = int(int32_t(uint32_t(k & 0xffffffffu)));
}

// Exact dyadic coordinate -2 + i * h (for L <= 40, i in [0, 2^{L+2}]).
inline double grid_pt(int i, double h) {
    double lo = add_dn(-2.0, mul_dn(double(i), h));
    double hi = add_up(-2.0, mul_up(double(i), h));
    if (lo != hi) fail("grid_pt not exact dyadic");
    return lo;
}

// Conservative lower/upper grid index on [-2, 2] with G = 2^{L+2} cells of
// width h = 2^{-L} (inv_h = 2^L). Includes left cell on exact boundary.
// Returns -1 if <= -2 (for lo) or < -2 (for hi), and G if >= 2 (for hi).
inline int idx_lo_clamp(double x, double inv_h, int G) {
    if (!std::isfinite(x)) fail("idx_lo nonfinite");
    double z = mul_dn(add_dn(x, 2.0), inv_h);
    if (z <= 0.0) return -1;
    if (z >= double(G + 1)) return G;
    int64_t i = floor_i64(z);
    if (double(i) == z) --i;
    return (int)i;
}
inline int idx_hi_clamp(double x, double inv_h, int G) {
    if (!std::isfinite(x)) fail("idx_hi nonfinite");
    double z = mul_up(add_up(x, 2.0), inv_h);
    if (z < 0.0) return -1;
    if (z >= double(G)) return G;
    return (int)floor_i64(z);
}

// Heuristic clamped ceil(x) in [lo, hi] (never used for soundness).
inline int ceil_clamp(double x, int lo, int hi) noexcept {
    if (!std::isfinite(x) || x >= double(hi)) return hi;
    if (x <= double(lo)) return lo;
    int i = (int)x;
    if (double(i) < x) ++i;
    if (i < lo) return lo;
    if (i > hi) return hi;
    return i;
}

// Rigorous upper bound on floor(x) + 1 for finite x >= 0.
inline double floor_plus_one_up(double x) {
    if (!std::isfinite(x) || !(x >= 0.0)) fail("floor_plus_one_up domain");
    if (x < 0x1p52) {
        int64_t k = floor_i64(x);
        return double(k + 1); // exact: k + 1 <= 2^52 < 2^53
    }
    return add_up(x, 1.0);
}

// Verify strict convexity of S and F(S) subset int(S) cap (-2, 2)^2 in IV.
double check_trapping_iv(const P2& P, IV vx[4], IV vy[4]) {
    assert_round_up();
    // CCW vertices: A, D, C, B in conjugate coordinates.
    vx[0] = IV(-931.0) / 500.0;  vy[0] = IV(49.0) / 25.0;
    vx[1] = IV(-371.0) / 250.0;  vy[1] = IV(-7.0) / 3.0;
    vx[2] = IV(1743.0) / 1000.0; vy[2] = IV(-49.0) / 75.0;
    vx[3] = IV(231.0) / 125.0;   vy[3] = IV(931.0) / 1500.0;
    for (int k = 0; k < 4; ++k) {
        if (!(vx[k].lo > -2.0 && vx[k].hi < 2.0)) fail("S x not in (-2, 2)");
        if (!(vy[k].lo > -3.0 && vy[k].hi < 3.0)) fail("S y not in (-3, 3)");
    }
    double min_lo = 1024.0;
    for (int e = 0; e < 4; ++e) {
        int f = (e + 1) & 3;
        IV dx = vx[f] - vx[e], dy = vy[f] - vy[e];
        IV c_off = dy * vx[e] - dx * vy[e];
        for (int off : {2, 3}) {
            int k = (e + off) & 3;
            IV val = (-dy) * vx[k] + dx * vy[k] + c_off;
            if (!val.is_valid() || !(val.lo > 0.0)) fail("S not strictly convex CCW");
        }
        for (int k = 0; k < 4; ++k) {
            int k1 = (k + 1) & 3;
            IV px = vx[k], py = vy[k];
            IV ux = vx[k1] - px, uy = vy[k1] - py;
            IV X0 = P.a + P.b * py - sqr(px);
            IV X1 = P.b * uy - 2.0 * px * ux;
            IV X2 = -sqr(ux);
            IV c0 = (-dy) * X0 + dx * px + c_off;
            IV c1 = (-dy) * X1 + dx * ux;
            IV c2 = (-dy) * X2;
            IV q1 = c0 + c1 + c2;
            c0.check("trap c0"); q1.check("trap q1"); c2.check("trap c2");
            double m = fmin_checked(c0.lo, q1.lo);
            if (c2.hi > 0.0) {
                if (!(c2.lo > 0.0)) fail("trap c2 straddles 0");
                IV tv = (-c1) / (2.0 * c2);
                if (tv.hi > 0.0 && tv.lo < 1.0) {
                    IV qv = c0 - sqr(c1) / (4.0 * c2);
                    qv.check("trap qv");
                    m = fmin_checked(m, qv.lo);
                }
            }
            if (!(m > 0.0)) fail("F(S) not in int(S)");
            min_lo = fmin_checked(min_lo, m);
        }
    }
    return min_lo;
}

// Build forward-invariant dyadic cover U_cov of F^{N_0}(S) on [-2, 2]^2.
std::vector<uint64_t> build_cover(const P2& P, const IV vx[4], const IV vy[4],
                                  int L_Y, int& n0_out, int& close_iters_out) {
    assert_round_up();
    auto meets_S = [&](const IV& x, const IV& y) {
        for (int e = 0; e < 4; ++e) {
            int f = (e + 1) & 3;
            IV cr = (vx[f] - vx[e]) * (y - vy[e]) - (vy[f] - vy[e]) * (x - vx[e]);
            cr.check("meets_S");
            if (cr.hi < 0.0) return false;
        }
        return true;
    };
    auto step_img = [&](const std::vector<uint64_t>& cur, int L, bool clip_S, bool& oob) {
        int G = 1 << (L + 2);
        double h = std::ldexp(1.0, -L), ih = std::ldexp(1.0, L);
        std::vector<uint64_t> nxt;
        nxt.reserve(cur.size() * 4);
        oob = false;
        for (uint64_t k : cur) {
            int ix = int(k >> 32), iy = int(k & 0xffffffffu);
            IV x(add_dn(-2.0, mul_dn(double(ix), h)), add_up(-2.0, mul_up(double(ix + 1), h)));
            IV y(add_dn(-2.0, mul_dn(double(iy), h)), add_up(-2.0, mul_up(double(iy + 1), h)));
            IV xn = P.a + P.b * y - sqr(x);
            xn.check("step_img xn");
            int j0 = idx_lo_clamp(xn.lo, ih, G), j1 = idx_hi_clamp(xn.hi, ih, G);
            if (!clip_S && (j0 < 0 || j1 >= G)) oob = true;
            if (j0 < 0) j0 = 0;
            if (j1 >= G) j1 = G - 1;
            for (int j = j0; j <= j1; ++j) {
                if (!clip_S || meets_S(IV(add_dn(-2.0, mul_dn(double(j), h)),
                                          add_up(-2.0, mul_up(double(j + 1), h))), x)) {
                    nxt.push_back(ykey(j, ix));
                }
            }
        }
        std::sort(nxt.begin(), nxt.end());
        nxt.erase(std::unique(nxt.begin(), nxt.end()), nxt.end());
        return nxt;
    };

    int L = 7;
    int G0 = 1 << (L + 2);
    double h0 = std::ldexp(1.0, -L);
    std::vector<uint64_t> boxes;
    for (int ix = 0; ix < G0; ++ix) {
        IV x(grid_pt(ix, h0), grid_pt(ix + 1, h0));
        for (int iy = 0; iy < G0; ++iy) {
            IV y(grid_pt(iy, h0), grid_pt(iy + 1, h0));
            if (meets_S(x, y)) boxes.push_back(ykey(ix, iy));
        }
    }
    int n0 = 1; // F(S) subset int(S) cap [-2, 2]^2
    bool oob = false;
    for (int it = 0; it < 20; ++it) { boxes = step_img(boxes, L, true, oob); ++n0; }
    while (L < L_Y) {
        std::vector<uint64_t> sub;
        sub.reserve(boxes.size() * 4);
        for (uint64_t k : boxes) {
            int ix = int(k >> 32), iy = int(k & 0xffffffffu);
            sub.push_back(ykey(2 * ix, 2 * iy));
            sub.push_back(ykey(2 * ix + 1, 2 * iy));
            sub.push_back(ykey(2 * ix, 2 * iy + 1));
            sub.push_back(ykey(2 * ix + 1, 2 * iy + 1));
        }
        boxes.swap(sub);
        ++L;
        int n_it = (L == L_Y) ? 16 : 10;
        for (int it = 0; it < n_it; ++it) { boxes = step_img(boxes, L, true, oob); ++n0; }
    }
    int close_it = 0;
    bool inv_ok = false;
    for (int it = 0; it < 16; ++it) {
        auto img = step_img(boxes, L_Y, false, oob);
        if (oob) fail("cover image left (-2, 2)^2");
        if (std::includes(boxes.begin(), boxes.end(), img.begin(), img.end())) {
            inv_ok = true;
            close_it = it;
            break;
        }
        boxes.insert(boxes.end(), img.begin(), img.end());
        std::sort(boxes.begin(), boxes.end());
        boxes.erase(std::unique(boxes.begin(), boxes.end()), boxes.end());
    }
    if (!inv_ok || boxes.empty()) fail("cover not forward invariant");
    n0_out = n0;
    close_iters_out = close_it;
    return boxes;
}

// ---------------------------------------------------------------------------
// Data structures for the (Y, G) transition system.
// ---------------------------------------------------------------------------
struct ColGrp {
    uint32_t off; // if len == 1: direct gid; if len > 1: offset into pool
    uint16_t len; // >= 1
    uint8_t tag;  // Y: 1 = new g_ax col, 0 = continuation; G: step k in [1, k_max]
    uint8_t pad;  // 0
};

struct YNode {
    double L1 = 0.0, L2 = 0.0, lam = 1.0;
    uint32_t y_off = 0, y_len = 0;
    uint32_t c_off = 0, c_len = 0;
    uint8_t all_slow = 0;
};

struct BadRun {
    double y_n = 0.0, y_l = 0.0;
    uint32_t y_off = 0, y_len = 0;
    uint8_t t = 0;
};

struct GNode {
    uint32_t c_off = 0, c_len = 0;
    uint32_t b_off = 0;
    uint16_t b_len = 0;
    uint8_t k_C = 0;
    uint8_t flags = 0; // bit0: bad t=0, bit1: bad t>0, bit2: k_fb, bit3: ic_split
};

struct PendGrp {
    int tier, ax, col, ic, b0, b1;
    uint8_t tag;
};

struct YBuildOut {
    double L1 = 0.0, L2 = 0.0, lam = 1.0;
    uint8_t all_slow = 0;
    uint8_t is_fb = 0;
    uint8_t has_cross = 0;
    uint8_t has_split = 0;
    uint8_t has_t0 = 0;
    uint32_t n_cross = 0, n_split = 0;
    std::vector<uint32_t> yh;
    std::vector<PendGrp> grps;
};

struct GBuildBad {
    uint8_t t = 0;
    double y_n = 0.0, y_l = 0.0;
    std::vector<uint32_t> yh;
};

struct GBuildOut {
    uint8_t k_C = 0;
    uint8_t flags = 0;
    uint8_t is_empty = 0;
    uint32_t n_runs = 0, n_k_fb = 0, n_ic_split = 0, n_oax_split = 0;
    std::vector<PendGrp> grps;
    std::vector<GBuildBad> bads;
};

inline void check_u32_add(size_t cur, size_t add, const char* ctx) {
    if (add > size_t(UINT32_MAX) || cur > size_t(UINT32_MAX) - add) fail(ctx);
}

// ---------------------------------------------------------------------------
// Optional deterministic unit-test hook (--selftest-dump) for -O3 vs -O0 check.
// ---------------------------------------------------------------------------
int run_selftest_dump(const P2& P) {
    assert_round_up();
    double bpow[24];
    bpow[0] = 1.0;
    for (int t = 1; t <= 12; ++t) bpow[t] = mul_up(bpow[t - 1], P.b.hi);
    const double pts[6][2] = {
        {0.875, 0.875}, {1.75, -0.125}, {-1.75, 1.75},
        {0.0, 0.5}, {-0.75, 1.25}, {1.5, 0.375}
    };
    const double rad = 0x1p-11;
    const double eps_Y = 0x1p-10;
    const double K_0 = 4096.0;
    for (int i = 0; i < 6; ++i) {
        Aff2 s = Aff2::make(pts[i][0], pts[i][1], rad, 0.0, 0.0, rad);
        Jet2 J = eval_l1l2(P, s, 6);
        double j00, j01, j10, j11, v1x, v1y;
        mid_jac(P, pts[i][0], pts[i][1], 6, j00, j01, j10, j11);
        sym2_top_eig(j00 * j00 + j10 * j10, j01 * j01 + j11 * j11,
                     j00 * j01 + j10 * j11, v1x, v1y);
        Aff2 pos; int ax = 0; IV m; double kap = K_0;
        bool ok = eval_sub_cone(P, s, 6, bpow, v1x, v1y, 1.5, eps_Y, K_0, pos, ax, m, kap);
        IV xh = pos.x_hull(), yh = pos.y_hull();
        TanState T{0, 1, IV(-0.5, -0.5 + 0x1p-6), 1.0, 16.0};
        Aff2 q = s;
        bool tok = true;
        for (int t = 0; t < 6 && tok; ++t) {
            tok = step_tan(P, q.x_hull(), T, true);
            q = step_aff(P, q);
        }
        NearestGuard ng;
        std::printf("ST %d L1=%a L2=%a ok=%d ax=%d m=[%a,%a] kap=%a x=[%a,%a] y=[%a,%a] tok=%d tax=%d tsgn=%d ts=[%a,%a] rho=%a tw=%a\n",
                    i, J.L1, J.L2, int(ok), ax, m.lo, m.hi, kap,
                    xh.lo, xh.hi, yh.lo, yh.hi,
                    int(tok), T.ax, T.sgn, T.s.lo, T.s.hi, T.rho_lo, T.tw);
    }
    return 0;
}

} // namespace

int main(int argc, char** argv) {
    // Must execute before any floating-point operation.
    self_test();

    // Parse CLI (all numeric arguments are exact integers or integer ratios).
    int64_t u_num = 117, u_den = 250;
    int64_t L_Y = 11, L_H = 10, L_d = 6, L_eps = 10, m_Y = 6;
    int64_t k_min = 4, k_max = 18, k_fb_min = -1;
    int64_t lstop_n = 1, lstop_d = 2;
    int64_t lcap_n = 10, lcap_d = 1;
    int64_t rsp_n = 1, rsp_d = 4;
    int64_t K1_int = 16, t_drop = 12, min_du_shift = 9, ugen_fac = 2;
    int64_t n_threads = 2, max_iter = 250, max_ng = 1000000;
    bool fb_t1_only = false;
    bool selftest_dump = false;
    std::string cert_path, state_path, graph_path;

    auto bad_cli = [](const char* msg) -> int {
        std::fesetround(FE_TONEAREST);
        std::fprintf(stderr, "CLI error: %s\n", msg);
        std::printf("NOT VERIFIED\n");
        return 1;
    };
    auto need = [&](int i, int k) { return i + k < argc; };

    for (int i = 1; i < argc; ++i) {
        const char* a = argv[i];
        if (std::strcmp(a, "--U") == 0) {
            if (!need(i, 2) || !parse_i64(argv[i + 1], 1, 1000000000000LL, u_num) ||
                !parse_i64(argv[i + 2], 1, 1000000000000LL, u_den))
                return bad_cli("--U NUM DEN (1 <= NUM, DEN <= 10^12)");
            i += 2;
        } else if (std::strcmp(a, "--L-Y") == 0) {
            if (!need(i, 1) || !parse_i64(argv[++i], 7, 16, L_Y)) return bad_cli("--L-Y");
        } else if (std::strcmp(a, "--L-H") == 0) {
            if (!need(i, 1) || !parse_i64(argv[++i], 4, 13, L_H)) return bad_cli("--L-H");
        } else if (std::strcmp(a, "--L-d") == 0) {
            if (!need(i, 1) || !parse_i64(argv[++i], 2, 10, L_d)) return bad_cli("--L-d");
        } else if (std::strcmp(a, "--L-eps") == 0) {
            if (!need(i, 1) || !parse_i64(argv[++i], 4, 24, L_eps)) return bad_cli("--L-eps");
        } else if (std::strcmp(a, "--m-Y") == 0) {
            if (!need(i, 1) || !parse_i64(argv[++i], 1, 20, m_Y)) return bad_cli("--m-Y");
        } else if (std::strcmp(a, "--k-min") == 0) {
            if (!need(i, 1) || !parse_i64(argv[++i], 1, 60, k_min)) return bad_cli("--k-min");
        } else if (std::strcmp(a, "--k-max") == 0) {
            if (!need(i, 1) || !parse_i64(argv[++i], 1, 60, k_max)) return bad_cli("--k-max");
        } else if (std::strcmp(a, "--k-fb-min") == 0) {
            if (!need(i, 1) || !parse_i64(argv[++i], 1, 100, k_fb_min)) return bad_cli("--k-fb-min");
        } else if (std::strcmp(a, "--L-stop") == 0) {
            if (!need(i, 2) || !parse_i64(argv[i + 1], 1, 1000000, lstop_n) ||
                !parse_i64(argv[i + 2], 1, 1000000, lstop_d))
                return bad_cli("--L-stop NUM DEN");
            i += 2;
        } else if (std::strcmp(a, "--lam-cap") == 0) {
            if (!need(i, 2) || !parse_i64(argv[i + 1], 0, 1000000, lcap_n) ||
                !parse_i64(argv[i + 2], 1, 1000000, lcap_d))
                return bad_cli("--lam-cap NUM DEN");
            i += 2;
        } else if (std::strcmp(a, "--rsp-fac") == 0) {
            if (!need(i, 2) || !parse_i64(argv[i + 1], 1, 1000000, rsp_n) ||
                !parse_i64(argv[i + 2], 1, 1000000, rsp_d))
                return bad_cli("--rsp-fac NUM DEN");
            i += 2;
        } else if (std::strcmp(a, "--K1") == 0) {
            if (!need(i, 1) || !parse_i64(argv[++i], 1, 1000000, K1_int)) return bad_cli("--K1");
        } else if (std::strcmp(a, "--t-drop") == 0) {
            if (!need(i, 1) || !parse_i64(argv[++i], 0, 60, t_drop)) return bad_cli("--t-drop");
        } else if (std::strcmp(a, "--min-du-shift") == 0) {
            if (!need(i, 1) || !parse_i64(argv[++i], 4, 16, min_du_shift)) return bad_cli("--min-du-shift");
        } else if (std::strcmp(a, "--ugen-fac") == 0) {
            if (!need(i, 1) || !parse_i64(argv[++i], 1, 8, ugen_fac)) return bad_cli("--ugen-fac");
        } else if (std::strcmp(a, "--fb-t1-only") == 0) {
            fb_t1_only = true;
        } else if (std::strcmp(a, "--threads") == 0) {
            if (!need(i, 1) || !parse_i64(argv[++i], 1, 64, n_threads)) return bad_cli("--threads");
        } else if (std::strcmp(a, "--max-iter") == 0) {
            if (!need(i, 1) || !parse_i64(argv[++i], 1, 5000, max_iter)) return bad_cli("--max-iter");
        } else if (std::strcmp(a, "--max-ng") == 0) {
            if (!need(i, 1) || !parse_i64(argv[++i], 100, 10000000, max_ng)) return bad_cli("--max-ng");
        } else if (std::strcmp(a, "--dump-cert") == 0) {
            if (!need(i, 1)) return bad_cli("--dump-cert");
            cert_path = argv[++i];
        } else if (std::strcmp(a, "--dump-state") == 0) {
            if (!need(i, 1)) return bad_cli("--dump-state");
            state_path = argv[++i];
        } else if (std::strcmp(a, "--dump-graph") == 0) {
            if (!need(i, 1)) return bad_cli("--dump-graph");
            graph_path = argv[++i];
        } else if (std::strcmp(a, "--selftest-dump") == 0) {
            selftest_dump = true;
        } else {
            return bad_cli(a);
        }
    }
    if (k_min > k_max) return bad_cli("k_min > k_max");
    if (k_fb_min < 0) k_fb_min = k_min;
    if (L_H + L_d > 24) return bad_cli("L_H + L_d > 24");
    // Ensure U <= 10 so -k*U stays well inside [-700, 0] for k <= 60.
    if (u_num > 10 * u_den) return bad_cli("U > 10");

    const P2 P = P2::make();
    if (selftest_dump) return run_selftest_dump(P);

    const double c_min = 0.5;
    const double h_Y = std::ldexp(1.0, -int(L_Y)), ih_Y = std::ldexp(1.0, int(L_Y));
    const int G_Y = 1 << (int(L_Y) + 2);
    const double H = std::ldexp(1.0, -int(L_H)), ih_H = std::ldexp(1.0, int(L_H));
    const int G_H = 1 << (int(L_H) + 2);
    const double delta = std::ldexp(1.0, -int(L_d)), idelta = std::ldexp(1.0, int(L_d));
    const int M_s = 1 << (int(L_d) + 1);
    const double h_y = std::ldexp(1.0, -int(L_H + L_d));
    const double ih_y = std::ldexp(1.0, int(L_H + L_d));
    if (mul_dn(delta, H) != h_y || mul_up(delta, H) != h_y) fail("h_y != delta*H");
    const double eps_Y = std::ldexp(1.0, -int(L_eps));
    const double K_0 = std::ldexp(1.0, int(L_eps) + 2); // exact 1 / (0.5^2 * eps_Y)
    if (div_up(1.0, mul_dn(mul_dn(c_min, c_min), eps_Y)) != K_0) fail("K_0 inexact");
    const double K_1 = double(K1_int);
    if (!(K_1 <= K_0)) return bad_cli("K1 > K0");
    const double min_du = std::ldexp(1.0, -int(L_H + min_du_shift));
    const double ugen_lim = double(ugen_fac) * H;
    const double L_stop = div_up(double(lstop_n), double(lstop_d));
    const double lam_cap = div_up(double(lcap_n), double(lcap_d));
    const double rsp_fac = div_up(double(rsp_n), double(rsp_d));
    const double Y_SLOPE_MAX = 4.0;
    const int K_ALL = int(std::max(k_max, t_drop));

    double bpow[24];
    bpow[0] = 1.0;
    for (int t = 1; t <= int(m_Y); ++t) bpow[t] = mul_up(bpow[t - 1], P.b.hi);

    // Exact interval enclosure of U and rigorous upper bounds on discount factors.
    const IV Uiv = IV(double(u_num)) / double(u_den);
    Uiv.check("Uiv");
    const double dY_up = exp_up_safe((-double(m_Y) * Uiv).hi);
    std::vector<double> dK_up(size_t(K_ALL + 1));
    dK_up[0] = 1.0;
    for (int k = 1; k <= K_ALL; ++k) dK_up[k] = exp_up_safe((-double(k) * Uiv).hi);

    const auto t_start = std::chrono::steady_clock::now();
    auto elapsed = [&]() -> double {
        return std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count();
    };

    // Step 1: Trapping region check and forward-invariant dyadic cover U_cov.
    IV vx[4], vy[4];
    const double trap_min_lo = check_trapping_iv(P, vx, vy);
    int n0 = 0, close_it = 0;
    const std::vector<uint64_t> yboxes = build_cover(P, vx, vy, int(L_Y), n0, close_it);
    const size_t NY = yboxes.size();
    check_u32_add(0, NY, "NY u32");

    std::vector<uint32_t> ycol_off(size_t(G_Y + 1), 0);
    std::vector<int> ycol_iy(NY);
    for (size_t i = 0; i < NY; ++i) {
        if (i > 0 && !(yboxes[i - 1] < yboxes[i])) fail("yboxes unsorted");
        int ix = int(yboxes[i] >> 32), iy = int(yboxes[i] & 0xffffffffu);
        if (ix < 0 || ix >= G_Y || iy < 0 || iy >= G_Y) fail("ybox oob");
        ycol_iy[i] = iy;
        ycol_off[size_t(ix + 1)] = uint32_t(i + 1);
    }
    for (int ix = 0; ix < G_Y; ++ix) {
        if (ycol_off[size_t(ix + 1)] < ycol_off[size_t(ix)])
            ycol_off[size_t(ix + 1)] = ycol_off[size_t(ix)];
    }

    // Locate Y-box containing q+ = (-7 + sqrt(609)) / 20 for reporting/crosscheck.
    int64_t sample_y_qp = -1;
    {
        IV qp = (IV(-7.0) + iv_sqrt(IV(609.0))) / 20.0;
        int qx = idx_lo_clamp(qp.lo, ih_Y, G_Y);
        int qx1 = idx_hi_clamp(qp.hi, ih_Y, G_Y);
        for (int ix = std::max(0, qx); ix <= std::min(G_Y - 1, qx1) && sample_y_qp < 0; ++ix) {
            auto it = std::lower_bound(yboxes.begin(), yboxes.end(), ykey(ix, ix));
            if (it != yboxes.end() && *it == ykey(ix, ix))
                sample_y_qp = int64_t(it - yboxes.begin());
        }
        if (sample_y_qp < 0) fail("q+ not in cover");
    }

    {
        NearestGuard ng;
        std::printf("[Step 1] PASS: F(S) subset int(S) cap (-2,2)^2 (min_lo=%.12e); "
                    "cover L_Y=%lld NY=%zu N0=%d close_iters=%d q+_y=%lld (%.2fs)\n",
                    trap_min_lo, (long long)L_Y, NY, n0, close_it,
                    (long long)sample_y_qp, elapsed());
        std::fflush(stdout);
    }

    // Read-only cover query helpers (thread-safe).
    auto add_y_hits = [&](const IV& xh, const IV& yh, std::vector<uint32_t>& out) {
        xh.check("add_y_hits xh"); yh.check("add_y_hits yh");
        int x0 = std::max(0, idx_lo_clamp(xh.lo, ih_Y, G_Y));
        int x1 = std::min(G_Y - 1, idx_hi_clamp(xh.hi, ih_Y, G_Y));
        int y0 = std::max(0, idx_lo_clamp(yh.lo, ih_Y, G_Y));
        int y1 = std::min(G_Y - 1, idx_hi_clamp(yh.hi, ih_Y, G_Y));
        for (int ix = x0; ix <= x1; ++ix) {
            uint32_t a = ycol_off[size_t(ix)], b = ycol_off[size_t(ix + 1)];
            if (a == b) continue;
            auto it = std::lower_bound(ycol_iy.begin() + a, ycol_iy.begin() + b, y0);
            while (it != ycol_iy.begin() + b && *it <= y1) {
                out.push_back(uint32_t(it - ycol_iy.begin()));
                ++it;
            }
        }
    };
    auto meets_U = [&](const IV& xh, const IV& yh) -> bool {
        xh.check("meets_U xh"); yh.check("meets_U yh");
        int x0 = std::max(0, idx_lo_clamp(xh.lo, ih_Y, G_Y));
        int x1 = std::min(G_Y - 1, idx_hi_clamp(xh.hi, ih_Y, G_Y));
        int y0 = std::max(0, idx_lo_clamp(yh.lo, ih_Y, G_Y));
        int y1 = std::min(G_Y - 1, idx_hi_clamp(yh.hi, ih_Y, G_Y));
        for (int ix = x0; ix <= x1; ++ix) {
            uint32_t a = ycol_off[size_t(ix)], b = ycol_off[size_t(ix + 1)];
            if (a == b) continue;
            auto it = std::lower_bound(ycol_iy.begin() + a, ycol_iy.begin() + b, y0);
            if (it != ycol_iy.begin() + b && *it <= y1) return true;
        }
        return false;
    };
    auto pick_ic = [&](const IV& m_iv) -> int {
        if (!m_iv.is_valid()) return -1;
        double mm = m_iv.mid();
        if (!(std::fabs(mm) <= 2.0)) return -1;
        int64_t ic0 = floor_i64((mm + 1.0) * idelta + 0.5);
        int ic = (ic0 < 0) ? 0 : (ic0 > M_s ? M_s : int(ic0));
        for (int d : {0, -1, 1}) {
            int c = ic + d;
            if (c < 0 || c > M_s) continue;
            IV mc = IV(-1.0) + IV(double(c)) * delta;
            if (m_iv.lo >= sub_up(mc.hi, delta) && m_iv.hi <= add_dn(mc.lo, delta))
                return c;
        }
        return -1;
    };
    auto r_in_col = [&](const Aff2& p, int ax_e, double mc, double um,
                        double col_a, double col_b, IV& out) -> bool {
        IV uh = (ax_e == 0) ? p.x_hull() : p.y_hull();
        uh.check("r_in_col uh");
        double ulo = fmax_checked(uh.lo, col_a);
        double uhi = fmin_checked(uh.hi, col_b);
        if (ulo > uhi) return false;
        double l1 = p.a1 * p.a1 + p.b1 * p.b1;
        double l2 = p.a2 * p.a2 + p.b2 * p.b2;
        double gu = (l1 >= l2) ? (ax_e == 0 ? p.a1 : p.b1) : (ax_e == 0 ? p.a2 : p.b2);
        double gv = (l1 >= l2) ? (ax_e == 0 ? p.b1 : p.a1) : (ax_e == 0 ? p.b2 : p.a2);
        double ml = (std::fabs(gu) > 0x1p-100) ? (gv / gu) : mc;
        if (!std::isfinite(ml) || !(std::fabs(ml - mc) <= 4.0 * delta)) ml = mc;
        double cu = (ax_e == 0) ? p.cx : p.cy;
        double cv = (ax_e == 0) ? p.cy : p.cx;
        double er = (ax_e == 0) ? p.lin_rad(-ml, 1.0) : p.lin_rad(1.0, -ml);
        if (!std::isfinite(er) || !(er >= 0.0)) fail("r_in_col er");
        IV base = IV(cv) - IV(ml) * (IV(cu) - um) + IV(-er, er);
        IV du(sub_dn(ulo, um), sub_up(uhi, um));
        out = base + (IV(ml) - mc) * du;
        out.check("r_in_col out");
        return true;
    };
    auto ib_range = [&](const IV& r, int& b0, int& b1) -> bool {
        if (!r.is_valid() || !(r.mag() <= 16.0)) return false;
        // Since L_H + L_d <= 24, 16 * ih_y <= 2^28 << INT32_MAX.
        int64_t bm = floor_i64(r.mid() * ih_y + 0.5);
        if (bm < -(1LL << 29) || bm > (1LL << 29)) return false;
        IV rb = IV(double(bm)) * h_y;
        if (r.lo >= sub_up(rb.hi, h_y) && r.hi <= add_dn(rb.lo, h_y)) {
            b0 = b1 = int(bm);
            return true;
        }
        int64_t lo = floor_i64(add_dn(mul_dn(r.lo, ih_y), 0.5));
        int64_t hi = floor_i64(add_up(mul_up(r.hi, ih_y), 0.5));
        while (mul_up(sub_up(double(lo), 0.5), h_y) > r.lo) --lo;
        while (mul_dn(add_dn(double(hi), 0.5), h_y) < r.hi) ++hi;
        if (lo < -(1LL << 29) || hi > (1LL << 29) || lo > hi) return false;
        b0 = int(lo);
        b1 = int(hi);
        return true;
    };

    // Main-thread G-state registry.
    GKeyMap gmap(262144);
    std::vector<uint64_t> gkeys;
    size_t n_g_t0 = 0;
    auto get_gid = [&](int tier, int ax, int ix, int ic, int ib) -> uint32_t {
        if ((tier != 0 && tier != 1) || (ax != 0 && ax != 1) ||
            ix < 0 || ix >= G_H || ic < 0 || ic > M_s)
            fail("get_gid out of range");
        uint64_t k = gkey(tier, ax, ix, ic, ib);
        auto [id, ins] = gmap.get_or_insert(k, uint32_t(gkeys.size()));
        if (ins) {
            if (gkeys.size() >= size_t(max_ng)) fail("NG exceeded --max-ng");
            gkeys.push_back(k);
            if (tier == 0) ++n_g_t0;
        }
        return id;
    };
    auto append_grp = [&](const PendGrp& pg, std::vector<ColGrp>& cols,
                          std::vector<uint32_t>& pool, uint64_t& total_refs) {
        int len = pg.b1 - pg.b0 + 1;
        if (len < 1 || len > 256) fail("append_grp len");
        check_u32_add(cols.size(), 1, "cols u32");
        if (len == 1) {
            uint32_t id = get_gid(pg.tier, pg.ax, pg.col, pg.ic, pg.b0);
            cols.push_back({id, 1, pg.tag, 0});
        } else {
            check_u32_add(pool.size(), size_t(len), "pool u32");
            uint32_t off = uint32_t(pool.size());
            for (int ib = pg.b0; ib <= pg.b1; ++ib)
                pool.push_back(get_gid(pg.tier, pg.ax, pg.col, pg.ic, ib));
            cols.push_back({off, uint16_t(len), pg.tag, 0});
        }
        total_refs += uint64_t(len);
    };

    ThreadPool pool(static_cast<int>(n_threads));

    // -----------------------------------------------------------------------
    // Step 2: Build Y-node transitions (batched, deterministic merge).
    // -----------------------------------------------------------------------
    const double y_rad = add_up(0.5 * h_Y, 0.5 * eps_Y);
    const double y_step_tgt = fmin_checked(0.5 * H, fmax_checked(h_Y, 0.25 * delta));
    const double y_l_span = 0.015625; // 1/64 (exact dyadic)

    auto build_one_y = [&](size_t i, YBuildOut& out) {
        out = YBuildOut{};
        int ix = int(yboxes[i] >> 32), iy = int(yboxes[i] & 0xffffffffu);
        double cx = add_up(grid_pt(ix, h_Y), 0.5 * h_Y);
        double cy = add_up(grid_pt(iy, h_Y), 0.5 * h_Y);
        if (add_dn(grid_pt(ix, h_Y), 0.5 * h_Y) != cx ||
            add_dn(grid_pt(iy, h_Y), 0.5 * h_Y) != cy)
            fail("Y center not exact dyadic");

        double j00, j01, j10, j11;
        mid_jac(P, cx, cy, int(m_Y), j00, j01, j10, j11);
        double v1x, v1y;
        sym2_top_eig(j00 * j00 + j10 * j10, j01 * j01 + j11 * j11,
                     j00 * j01 + j10 * j11, v1x, v1y);
        double vn2_lo = (sqr(IV(v1x)) + sqr(IV(v1y))).lo;
        if (!(vn2_lo > 0.25) || !std::isfinite(vn2_lo)) {
            v1x = 1.0; v1y = 0.0; vn2_lo = 1.0;
        }
        double r1 = div_up(mul_up(y_rad, add_up(std::fabs(v1x), std::fabs(v1y))), vn2_lo);
        if (!std::isfinite(r1) || !(r1 > 0.0)) fail("Y r1 invalid");

        auto make_Q = [&](double a, double b) -> Aff2 {
            if (!(a <= b)) fail("make_Q a > b");
            double tm = IV(a, b).mid();
            double th = fmax_checked(sub_up(tm, a), sub_up(b, tm));
            IV qcx = IV(cx) + IV(tm) * v1x, qcy = IV(cy) + IV(tm) * v1y;
            IV qa1 = IV(th) * v1x, qb1 = IV(th) * v1y;
            IV qa2 = IV(-r1) * v1y, qb2 = IV(r1) * v1x;
            double cxm = qcx.mid(), cym = qcy.mid();
            double a1m = qa1.mid(), b1m = qb1.mid();
            double a2m = qa2.mid(), b2m = qb2.mid();
            double rx = add_up((qcx - cxm).mag(), add_up((qa1 - a1m).mag(), (qa2 - a2m).mag()));
            double ry = add_up((qcy - cym).mag(), add_up((qb1 - b1m).mag(), (qb2 - b2m).mag()));
            return Aff2::make(cxm, cym, a1m, b1m, a2m, b2m, rx, ry);
        };

        double s1_sq = j00 * j00 + j01 * j01 + j10 * j10 + j11 * j11;
        double s1_est = (std::isfinite(s1_sq) && s1_sq > 1.0) ? std::sqrt(s1_sq) : 1.0;
        int ns = ceil_clamp(2.0 * r1 * s1_est / y_step_tgt, 1, 512);

        double L1 = 0.0, L2 = 0.0;
        if (m_Y <= 6 && 2.0 * r1 * s1_est <= y_l_span) {
            Jet2 J = eval_l1l2(P, Aff2::make(cx, cy, y_rad, 0.0, 0.0, y_rad), int(m_Y));
            L1 = J.L1; L2 = J.L2;
        } else {
            int nl = ceil_clamp(2.0 * r1 * s1_est / y_l_span, 1, 32);
            double st = div_up(mul_up(2.0, r1), double(nl));
            double prev_b = -r1;
            for (int s = 0; s < nl; ++s) {
                double a = (s == 0) ? -r1 : sub_dn(mul_dn(double(s), st), r1);
                double b = (s + 1 == nl) ? r1 : sub_up(mul_up(double(s + 1), st), r1);
                if (a > r1) a = r1;
                if (b > r1) b = r1;
                if (!(a <= prev_b)) fail("Y L1L2 cover gap");
                if (b > prev_b) prev_b = b;
                Jet2 J = eval_l1l2(P, make_Q(a, b), int(m_Y));
                L1 = fmax_checked(L1, J.L1);
                L2 = fmax_checked(L2, J.L2);
            }
            if (!(prev_b >= r1)) fail("Y L1L2 cover end");
        }
        double lam0 = sqrt_up(add_up(L1, mul_up(L2, eps_Y)));
        double lam = fmax_checked(1.0, lam0);
        if (L1 <= lam_cap && lam < L1) lam = L1;
        bool all_slow = (L1 <= lam);

        double vmin = mul_dn(c_min, lam);
        struct SubInfo { Aff2 pos; IV xh, yh; int ax; IV m; double kap; bool ok; };
        std::vector<SubInfo> subs;
        if (!all_slow) subs.reserve(size_t(ns));

        double st = div_up(mul_up(2.0, r1), double(ns));
        double prev_b = -r1;
        struct QSeg { double a, b; int d; };
        std::vector<QSeg> qstk;
        for (int s = 0; s < ns; ++s) {
            double a = (s == 0) ? -r1 : sub_dn(mul_dn(double(s), st), r1);
            double b = (s + 1 == ns) ? r1 : sub_up(mul_up(double(s + 1), st), r1);
            if (a > r1) a = r1;
            if (b > r1) b = r1;
            if (!(a <= prev_b)) fail("Y sub cover gap");
            if (b > prev_b) prev_b = b;
            qstk.push_back({a, b, 0});
            while (!qstk.empty()) {
                QSeg q = qstk.back(); qstk.pop_back();
                Aff2 Q = make_Q(q.a, q.b);
                if (!meets_U(Q.x_hull(), Q.y_hull())) continue;
                if (all_slow) {
                    Aff2 p = Q;
                    for (int t = 0; t < int(m_Y); ++t) p = step_aff(P, p);
                    add_y_hits(p.x_hull(), p.y_hull(), out.yh);
                } else {
                    Aff2 p; int aq = 0; IV mq; double kap = K_0;
                    bool ok = eval_sub_cone(P, Q, int(m_Y), bpow, v1x, v1y,
                                            vmin, eps_Y, K_0, p, aq, mq, kap);
                    if ((!ok || mq.width() > 0.5 * delta) && q.d < 4 && subs.size() < 1024) {
                        double mid = IV(q.a, q.b).mid();
                        if (mid > q.a && mid < q.b) {
                            qstk.push_back({mid, q.b, q.d + 1});
                            qstk.push_back({q.a, mid, q.d + 1});
                            continue;
                        }
                    }
                    IV xh = p.x_hull(), yhh = p.y_hull();
                    add_y_hits(xh, yhh, out.yh);
                    subs.push_back({p, xh, yhh, aq, mq, kap, ok});
                }
            }
        }
        if (!(prev_b >= r1)) fail("Y sub cover end");
        std::sort(out.yh.begin(), out.yh.end());
        out.yh.erase(std::unique(out.yh.begin(), out.yh.end()), out.yh.end());
        if (out.yh.empty()) fail("empty Y target list");

        out.L1 = L1; out.L2 = L2; out.lam = lam;
        if (all_slow) { out.all_slow = 1; return; }

        int g_ax = -1;
        double best_mag = Y_SLOPE_MAX + 1.0;
        std::vector<IV> mg_best;
        for (int cand = 0; cand < 2; ++cand) {
            bool ok = true;
            double mm = 0.0;
            std::vector<IV> mg(subs.size());
            for (size_t s = 0; s < subs.size(); ++s) {
                if (!subs[s].ok) { ok = false; break; }
                IV m = subs[s].m;
                if (subs[s].ax != cand) {
                    if (!m.strictly_nonzero()) { ok = false; break; }
                    m = IV(1.0) / m;
                }
                if (!m.is_valid() || !(m.mag() <= Y_SLOPE_MAX)) { ok = false; break; }
                mg[s] = m;
                mm = fmax_checked(mm, m.mag());
            }
            if (ok && mm < best_mag) { best_mag = mm; g_ax = cand; mg_best.swap(mg); }
        }
        if (g_ax < 0) {
            out.all_slow = 1;
            out.is_fb = 1;
            out.lam = fmax_checked(lam, L1);
            return;
        }

        int cmin = G_H, cmax = -1;
        std::vector<std::pair<int, int>> cr(subs.size());
        for (size_t s = 0; s < subs.size(); ++s) {
            const IV& uh = (g_ax == 0) ? subs[s].xh : subs[s].yh;
            int a0 = std::max(0, idx_lo_clamp(uh.lo, ih_H, G_H));
            int a1 = std::min(G_H - 1, idx_hi_clamp(uh.hi, ih_H, G_H));
            cr[s] = {a0, a1};
            if (a0 <= a1) {
                cmin = std::min(cmin, a0);
                cmax = std::max(cmax, a1);
            }
        }
        if (cmin > cmax) fail("Y fast node has no columns in [-2, 2]");

        std::vector<std::vector<uint32_t>> bkt(size_t(cmax - cmin + 1));
        for (size_t s = 0; s < subs.size(); ++s)
            for (int c = cr[s].first; c <= cr[s].second; ++c)
                bkt[size_t(c - cmin)].push_back(uint32_t(s));

        std::vector<PendGrp> pend;
        for (int col = cmin; col <= cmax; ++col) {
            const auto& idxs = bkt[size_t(col - cmin)];
            if (idxs.empty()) continue;
            pend.clear();
            auto emit_grp = [&](int ax_e, int col_e, int ic_e,
                                const std::vector<uint32_t>& list) -> bool {
                IV mc_iv = IV(-1.0) + IV(double(ic_e)) * delta;
                if (mc_iv.lo != mc_iv.hi) fail("mc inexact");
                double mc = mc_iv.lo;
                double ca = grid_pt(col_e, H), cb = grid_pt(col_e + 1, H);
                double um = add_up(ca, 0.5 * H);
                if (add_dn(ca, 0.5 * H) != um) fail("um inexact");
                IV rh; bool ra = false; double kmax = 0.0;
                for (uint32_t s : list) {
                    IV r;
                    if (!r_in_col(subs[s].pos, ax_e, mc, um, ca, cb, r)) continue;
                    rh = ra ? hull(rh, r) : r;
                    ra = true;
                    kmax = fmax_checked(kmax, subs[s].kap);
                }
                if (!ra) return true;
                int b0 = 0, b1 = 0;
                if (!ib_range(rh, b0, b1) || b1 - b0 + 1 > 64) return false;
                int tier = (kmax <= K_1) ? 1 : 0;
                pend.push_back({tier, ax_e, col_e, ic_e, b0, b1, 0});
                return true;
            };
            std::function<bool(double, double, int, const std::vector<uint32_t>&)> emit_sub =
                [&](double ua, double ub, int depth, const std::vector<uint32_t>& list) -> bool {
                IV mh; bool any = false;
                std::vector<uint32_t> hit;
                for (uint32_t s : list) {
                    const IV& uh = (g_ax == 0) ? subs[s].xh : subs[s].yh;
                    if (uh.hi < ua || uh.lo > ub) continue;
                    mh = any ? hull(mh, mg_best[s]) : mg_best[s];
                    any = true;
                    hit.push_back(s);
                }
                if (!any) return true;
                int ic = pick_ic(mh);
                if (ic >= 0 && emit_grp(g_ax, col, ic, hit)) return true;
                if (mh.strictly_nonzero()) {
                    IV imh = IV(1.0) / mh;
                    int ic2 = pick_ic(imh);
                    if (ic2 >= 0) {
                        int oax = 1 - g_ax;
                        int v0 = G_H, v1 = -1;
                        for (uint32_t s : hit) {
                            const IV& vh = (oax == 0) ? subs[s].xh : subs[s].yh;
                            int a0 = std::max(0, idx_lo_clamp(vh.lo, ih_H, G_H));
                            int a1 = std::min(G_H - 1, idx_hi_clamp(vh.hi, ih_H, G_H));
                            if (a0 <= a1) { v0 = std::min(v0, a0); v1 = std::max(v1, a1); }
                        }
                        if (v1 - v0 + 1 <= 8) {
                            size_t sp = pend.size();
                            bool ok = true;
                            for (int vc = v0; vc <= v1; ++vc) {
                                if (!emit_grp(oax, vc, ic2, hit)) { ok = false; break; }
                            }
                            if (ok) { ++out.n_cross; out.has_cross = 1; return true; }
                            pend.resize(sp);
                        }
                    }
                }
                if (depth < 6 && hit.size() > 1) {
                    double um = IV(ua, ub).mid();
                    if (um > ua && um < ub) {
                        size_t sp = pend.size();
                        uint32_t sc = out.n_cross, ss = out.n_split;
                        uint8_t hc = out.has_cross, hs = out.has_split;
                        if (emit_sub(ua, um, depth + 1, hit) &&
                            emit_sub(um, ub, depth + 1, hit)) {
                            ++out.n_split;
                            out.has_split = 1;
                            return true;
                        }
                        pend.resize(sp);
                        out.n_cross = sc; out.n_split = ss;
                        out.has_cross = hc; out.has_split = hs;
                    }
                }
                return false;
            };
            double ua = grid_pt(col, H), ub = grid_pt(col + 1, H);
            if (!emit_sub(ua, ub, 0, idxs)) {
                // Safe fallback: treat the entire Y-node as all-slow with lam = max(lam, L1).
                out.grps.clear();
                out.all_slow = 1;
                out.is_fb = 1;
                out.lam = fmax_checked(lam, L1);
                out.has_cross = out.has_split = out.has_t0 = 0;
                out.n_cross = out.n_split = 0;
                return;
            }
            for (size_t p = 0; p < pend.size(); ++p) {
                PendGrp pg = pend[p];
                pg.tag = uint8_t(p == 0 ? 1 : 0);
                if (pg.tier == 0) out.has_t0 = 1;
                out.grps.push_back(pg);
            }
        }
    };

    std::vector<YNode> ynodes(NY);
    std::vector<uint32_t> y_pool, yg_pool;
    std::vector<ColGrp> y_cols;
    size_t n_yslow = 0, n_yfb = 0, n_yt0 = 0, n_yt1 = 0;
    uint64_t n_ycross = 0, n_ysplit = 0, yg_refs = 0;
    double max_L1 = 0.0, max_L2 = 0.0, max_lam = 0.0, max_lam_fb = 0.0;
    int64_t sample_y_t0 = -1, sample_y_cross = -1, sample_y_split = -1, sample_y_fb = -1;

    constexpr size_t Y_BATCH = 4096;
    std::vector<YBuildOut> ybuf(Y_BATCH);
    for (size_t base = 0; base < NY; base += Y_BATCH) {
        size_t cnt = std::min(Y_BATCH, NY - base);
        std::atomic<size_t> next{0};
        pool.run(true, [&](int) {
            for (;;) {
                size_t k = next.fetch_add(16, std::memory_order_relaxed);
                if (k >= cnt) break;
                size_t ke = std::min(cnt, k + 16);
                for (size_t j = k; j < ke; ++j) build_one_y(base + j, ybuf[j]);
            }
        });
        for (size_t j = 0; j < cnt; ++j) {
            size_t i = base + j;
            const YBuildOut& o = ybuf[j];
            YNode& yn = ynodes[i];
            yn.L1 = o.L1; yn.L2 = o.L2; yn.lam = o.lam; yn.all_slow = o.all_slow;
            max_L1 = fmax_checked(max_L1, o.L1);
            max_L2 = fmax_checked(max_L2, o.L2);
            if (o.is_fb) {
                ++n_yfb;
                max_lam_fb = fmax_checked(max_lam_fb, o.lam);
                if (sample_y_fb < 0) sample_y_fb = int64_t(i);
            } else {
                max_lam = fmax_checked(max_lam, o.lam);
                if (o.all_slow) ++n_yslow;
            }
            check_u32_add(y_pool.size(), o.yh.size(), "y_pool u32");
            yn.y_off = uint32_t(y_pool.size());
            yn.y_len = uint32_t(o.yh.size());
            y_pool.insert(y_pool.end(), o.yh.begin(), o.yh.end());
            yn.c_off = uint32_t(y_cols.size());
            for (const PendGrp& pg : o.grps) {
                if (pg.tier == 1) ++n_yt1; else ++n_yt0;
                append_grp(pg, y_cols, yg_pool, yg_refs);
            }
            yn.c_len = uint32_t(y_cols.size()) - yn.c_off;
            n_ycross += o.n_cross;
            n_ysplit += o.n_split;
            if (o.has_t0 && sample_y_t0 < 0) sample_y_t0 = int64_t(i);
            if (o.has_cross && sample_y_cross < 0) sample_y_cross = int64_t(i);
            if (o.has_split && sample_y_split < 0) sample_y_split = int64_t(i);
        }
    }
    std::vector<YBuildOut>().swap(ybuf);
    const size_t seed_NG = gkeys.size(), seed_t0 = n_g_t0;
    const double log_lam_over_m = (max_lam > 0.0)
        ? div_up(iv_log_point(max_lam).hi, double(m_Y)) : 0.0;
    {
        NearestGuard ng;
        std::printf("[Step 2] PASS: Y built: slow=%zu fb=%zu (max_lam_fb=%.4f) "
                    "yt1=%zu yt0=%zu cross=%llu split=%llu max_L1=%.6f max_L2=%.3f "
                    "max_lam=%.6f (log/m<=%.6f) seed_NG=%zu (t0=%zu) y_cols=%zu (%.2fs)\n",
                    n_yslow, n_yfb, max_lam_fb, n_yt1, n_yt0,
                    (unsigned long long)n_ycross, (unsigned long long)n_ysplit,
                    max_L1, max_L2, max_lam, log_lam_over_m,
                    seed_NG, seed_t0, y_cols.size(), elapsed());
        std::fflush(stdout);
    }

    // -----------------------------------------------------------------------
    // Step 3: Build G-node transitions by deterministic batched BFS.
    // -----------------------------------------------------------------------
    // Heuristic discount weights for selecting delayed drop step t (fixed, independent of U).
    std::vector<double> disc_h(size_t(t_drop + 1));
    {
        const IV uh = IV(47.0) / 100.0;
        for (int t = 0; t <= int(t_drop); ++t)
            disc_h[size_t(t)] = (t == 0) ? 1.0 : exp_up_safe((-double(t) * uh).hi);
    }

    auto build_one_g = [&](uint64_t gk, GBuildOut& out,
                           std::vector<std::vector<uint32_t>>& gbkt) {
        out = GBuildOut{};
        int tier, ax, ix, ic, ib;
        unpack_g(gk, tier, ax, ix, ic, ib);
        const double K_in = (tier == 1) ? K_1 : K_0;
        const double ua = grid_pt(ix, H), ub = grid_pt(ix + 1, H);
        const double umid = add_up(ua, 0.5 * H);
        if (add_dn(ua, 0.5 * H) != umid) fail("G umid inexact");
        IV mc_iv = IV(-1.0) + IV(double(ic)) * delta;
        if (mc_iv.lo != mc_iv.hi) fail("G mc inexact");
        const double mc = mc_iv.lo;
        const IV m0(sub_dn(mc, delta), add_up(mc, delta));
        IV rb_iv = IV(double(ib)) * h_y;
        if (rb_iv.lo != rb_iv.hi) fail("G rb inexact");
        const double rb = rb_iv.lo;
        const double v0_hi = sqrt_up(add_up(1.0, mul_up(m0.mag(), m0.mag())));
        const double A0 = mul_up(K_in, mul_up(v0_hi, mul_up(v0_hi, v0_hi)));

        // Heuristic target step count k_C from midpoint expansion and r-spread.
        int k_C = int(k_min);
        {
            double x = (ax == 0) ? umid : rb, y = (ax == 0) ? rb : umid;
            double vxh = (ax == 0) ? 1.0 : mc, vyh = (ax == 0) ? mc : 1.0;
            double rxh = (ax == 0) ? 0.0 : 1.0, ryh = (ax == 0) ? 1.0 : 0.0;
            for (int t = 1; t <= int(k_max); ++t) {
                double m2x = -2.0 * x;
                double nvx = m2x * vxh + P.bm * vyh; vyh = vxh; vxh = nvx;
                double nrx = m2x * rxh + P.bm * ryh; ryh = rxh; rxh = nrx;
                double xn = P.am + P.bm * y - x * x; y = x; x = xn;
                double v2 = vxh * vxh + vyh * vyh;
                double r2 = rxh * rxh + ryh * ryh;
                if (!std::isfinite(v2) || !std::isfinite(r2)) break;
                double len_est = H * std::sqrt(v2);
                double rsp_est = 2.0 * h_y * std::sqrt(r2);
                if (t >= int(k_min)) {
                    if (len_est <= L_stop && rsp_est <= rsp_fac * delta) k_C = t;
                    else if (t > int(k_min)) break;
                }
            }
        }
        out.k_C = uint8_t(k_C);

        struct Leaf {
            bool good;
            int k, ax, sgn;
            Aff2 pos;
            IV m;
            double kap, u0, u1;
        };
        std::vector<Leaf> leaves;
        std::vector<std::pair<double, double>> stk;
        stk.push_back({ua, ub});
        double covered_u = ua;
        while (!stk.empty()) {
            auto [s0, s1] = stk.back();
            stk.pop_back();
            if (s0 != covered_u || !(s0 < s1)) fail("G leaf order");
            double sm = IV(s0, s1).mid();
            double sh = fmax_checked(sub_up(sm, s0), sub_up(s1, sm));
            double du = sub_up(s1, s0);
            IV vc = IV(rb) + IV(mc) * (IV(sm) - umid);
            double vcm = vc.mid();
            IV msh = IV(mc) * sh;
            double mshm = msh.mid();
            double ev = add_up((vc - vcm).mag(), (msh - mshm).mag());
            Aff2 Q = (ax == 0) ? Aff2::make(sm, vcm, sh, mshm, 0.0, h_y, 0.0, ev)
                               : Aff2::make(vcm, sm, mshm, sh, h_y, 0.0, ev, 0.0);
            if (!meets_U(Q.x_hull(), Q.y_hull())) {
                covered_u = s1;
                continue;
            }

            Aff2 p = Q;
            TanState T{ax, 1, m0, 1.0, A0};
            bool ok = false;
            int best_k = -1, best_ax = 0, best_sgn = 0;
            Aff2 best_p = Q;
            IV best_m;
            double best_kap = K_0;
            bool can_split = (du > min_du) && (sm > s0) && (sm < s1);
            for (int t = 1; t <= k_C; ++t) {
                IV xh = p.x_hull();
                if (!xh.is_valid() || !(xh.width() <= 0.25)) break;
                if (!step_tan(P, xh, T, true)) break;
                p = step_aff(P, p);
                if (t < k_C && (can_split || t < int(k_fb_min))) continue;
                IV px = p.x_hull(), py = p.y_hull();
                if (!px.is_valid() || !py.is_valid()) break;
                double smig = T.s.mig();
                double un_lo = sqrt_dn(add_dn(1.0, mul_dn(smig, smig)));
                double un3 = mul_dn(un_lo, mul_dn(un_lo, un_lo));
                if (!(un3 > 0.0)) continue;
                double kap = div_up(T.tw, un3);
                double kap_lim = (t < k_C && fb_t1_only) ? K_1 : K_0;
                if (!std::isfinite(kap) || !(kap <= kap_lim)) continue;
                int oax = T.ax, osgn = T.sgn;
                IV om = T.s;
                int pref = (!leaves.empty() && leaves.back().good &&
                            leaves.back().u1 == s0 && leaves.back().k == t)
                           ? leaves.back().ax : -1;
                if (pref >= 0 && pref != oax && om.strictly_nonzero()) {
                    IV inv = IV(1.0) / om;
                    if (inv.is_valid() && inv.mag() <= 1.0 + 0.75 * delta &&
                        inv.width() <= 0.75 * delta) {
                        osgn = (om.lo > 0.0) ? osgn : -osgn;
                        oax = pref;
                        om = inv;
                    }
                }
                if (om.mag() > 1.0 + 0.75 * delta && om.strictly_nonzero()) {
                    osgn = (om.lo > 0.0) ? osgn : -osgn;
                    oax = 1 - oax;
                    om = IV(1.0) / om;
                }
                if (om.is_valid() && om.width() <= 0.75 * delta &&
                    om.mag() <= 1.0 + 0.875 * delta) {
                    double u_gen = fmax_checked(std::fabs(p.a1), std::fabs(p.b1));
                    if (t == k_C && can_split && 2.0 * u_gen > ugen_lim) {
                        // Continue subdividing for tight quadratic remainder.
                    } else {
                        best_k = t; best_ax = oax; best_sgn = osgn;
                        best_p = p; best_m = om; best_kap = kap;
                        if (t == k_C) ok = true;
                    }
                }
            }
            if (ok) {
                leaves.push_back({true, best_k, best_ax, best_sgn, best_p, best_m, best_kap, s0, s1});
                covered_u = s1;
            } else if (can_split) {
                stk.push_back({sm, s1});
                stk.push_back({s0, sm});
            } else if (best_k >= int(k_fb_min)) {
                leaves.push_back({true, best_k, best_ax, best_sgn, best_p, best_m, best_kap, s0, s1});
                ++out.n_k_fb;
                out.flags |= 4u;
                covered_u = s1;
            } else {
                leaves.push_back({false, 0, 0, 0, Q, IV(0.0), K_in, s0, s1});
                covered_u = s1;
            }
        }
        if (covered_u != ub) fail("G [ua, ub] not fully tiled");
        if (leaves.empty()) { out.is_empty = 1; return; }

        size_t pos = 0;
        while (pos < leaves.size()) {
            if (!leaves[pos].good) {
                size_t b0_idx = pos;
                double bu0 = leaves[pos].u0, bu1 = leaves[pos].u1;
                ++pos;
                while (pos < leaves.size() && !leaves[pos].good && leaves[pos].u0 == bu1) {
                    bu1 = leaves[pos].u1;
                    ++pos;
                }
                double bdu = sub_up(bu1, bu0);
                // t = 0: constant-speed arc-length reparametrization with
                // speed c = 1 / inv_c <= min(eps_Y, sqrt(eps_Y / K_in)).
                double inv_c = fmax_checked(div_up(1.0, eps_Y), sqrt_up(div_up(K_in, eps_Y)));
                double li0 = mul_up(mul_up(v0_hi, bdu), inv_c);
                double yn0 = floor_plus_one_up(li0);
                int best_t = 0;
                double best_yn = yn0, best_yl = li0;
                double best_score = 0.25 * yn0 + li0;
                std::vector<uint32_t> best_yh;
                for (size_t q = b0_idx; q < pos; ++q)
                    add_y_hits(leaves[q].pos.x_hull(), leaves[q].pos.y_hull(), best_yh);

                // Delayed F^t drop (t = 1..t_drop) with factored (e_t, f_t, c_t).
                if (t_drop > 0) {
                    struct BSt { Aff2 p; IV ex, ey, fx, fy, cx, cy; };
                    std::vector<BSt> bs;
                    bs.reserve(pos - b0_idx);
                    IV ex0 = (ax == 0) ? IV(1.0) : IV(mc);
                    IV ey0 = (ax == 0) ? IV(mc) : IV(1.0);
                    IV fx0 = (ax == 0) ? IV(0.0) : IV(1.0);
                    IV fy0 = (ax == 0) ? IV(1.0) : IV(0.0);
                    for (size_t q = b0_idx; q < pos; ++q)
                        bs.push_back({leaves[q].pos, ex0, ey0, fx0, fy0, IV(0.0), IV(0.0)});
                    IV qm(-delta, delta), qa(-A0, A0);
                    for (int t = 1; t <= int(t_drop); ++t) {
                        bool tok = true;
                        double M1 = 0.0, M2 = 0.0;
                        for (auto& st : bs) {
                            IV xh = st.p.x_hull();
                            if (!xh.is_valid() || !(xh.width() <= 0.0625)) { tok = false; break; }
                            IV m2x = -2.0 * xh;
                            IV vxi = st.ex + qm * st.fx;
                            IV nex = m2x * st.ex + P.b * st.ey;
                            IV nfx = m2x * st.fx + P.b * st.fy;
                            IV ncx = m2x * st.cx + P.b * st.cy - 2.0 * sqr(vxi);
                            st.ey = st.ex; st.ex = nex;
                            st.fy = st.fx; st.fx = nfx;
                            st.cy = st.cx; st.cx = ncx;
                            st.p = step_aff(P, st.p);
                            IV px = st.p.x_hull(), py = st.p.y_hull();
                            if (!px.is_valid() || !py.is_valid() ||
                                !(px.width() <= 0.0625) || !(py.width() <= 0.0625)) {
                                tok = false; break;
                            }
                            IV nvx = st.ex + qm * st.fx, nvy = st.ey + qm * st.fy;
                            IV nax = qa * st.fx + st.cx, nay = qa * st.fy + st.cy;
                            if (!nvx.is_valid() || !nvy.is_valid() ||
                                !nax.is_valid() || !nay.is_valid()) {
                                tok = false; break;
                            }
                            double m1_sq = add_up(mul_up(nvx.mag(), nvx.mag()),
                                                  mul_up(nvy.mag(), nvy.mag()));
                            double m2_sq = add_up(mul_up(nax.mag(), nax.mag()),
                                                  mul_up(nay.mag(), nay.mag()));
                            if (!std::isfinite(m1_sq) || !std::isfinite(m2_sq)) {
                                tok = false; break;
                            }
                            M1 = fmax_checked(M1, sqrt_up(m1_sq));
                            M2 = fmax_checked(M2, sqrt_up(m2_sq));
                        }
                        if (!tok) break;
                        double mu = fmax_checked(1.0,
                            fmax_checked(div_up(M1, eps_Y), sqrt_up(div_up(M2, eps_Y))));
                        double lit = mul_up(mu, bdu);
                        if (!std::isfinite(lit)) break;
                        double ynt = floor_plus_one_up(lit);
                        double sc = disc_h[size_t(t)] * (0.25 * ynt + lit);
                        if (std::isfinite(sc) && sc < best_score) {
                            std::vector<uint32_t> tyh;
                            for (const auto& st : bs)
                                add_y_hits(st.p.x_hull(), st.p.y_hull(), tyh);
                            best_score = sc;
                            best_t = t; best_yn = ynt; best_yl = lit;
                            best_yh.swap(tyh);
                        }
                    }
                }
                std::sort(best_yh.begin(), best_yh.end());
                best_yh.erase(std::unique(best_yh.begin(), best_yh.end()), best_yh.end());
                if (!best_yh.empty()) {
                    out.flags |= (best_t == 0) ? 1u : 2u;
                    out.bads.push_back({uint8_t(best_t), best_yn, best_yl, std::move(best_yh)});
                }
                continue;
            }

            int ok_k = leaves[pos].k, oax = leaves[pos].ax, osgn = leaves[pos].sgn;
            if (pos > 0 && leaves[pos - 1].good && leaves[pos - 1].u1 == leaves[pos].u0 &&
                leaves[pos - 1].k == ok_k && leaves[pos - 1].ax != oax) {
                ++out.n_oax_split;
            }
            size_t end = pos + 1;
            while (end < leaves.size() && leaves[end].good &&
                   leaves[end].u0 == leaves[end - 1].u1 &&
                   leaves[end].k == ok_k && leaves[end].ax == oax &&
                   leaves[end].sgn == osgn) {
                ++end;
            }
            ++out.n_runs;

            int cmin = G_H, cmax = -1;
            for (size_t q = pos; q < end; ++q) {
                IV uh = (oax == 0) ? leaves[q].pos.x_hull() : leaves[q].pos.y_hull();
                int a0 = std::max(0, idx_lo_clamp(uh.lo, ih_H, G_H));
                int a1 = std::min(G_H - 1, idx_hi_clamp(uh.hi, ih_H, G_H));
                if (a0 <= a1) { cmin = std::min(cmin, a0); cmax = std::max(cmax, a1); }
            }
            if (cmin <= cmax) {
                size_t nc = size_t(cmax - cmin + 1);
                if (gbkt.size() < nc) gbkt.resize(nc);
                for (size_t c = 0; c < nc; ++c) gbkt[c].clear();
                for (size_t q = pos; q < end; ++q) {
                    IV uh = (oax == 0) ? leaves[q].pos.x_hull() : leaves[q].pos.y_hull();
                    int a0 = std::max(0, idx_lo_clamp(uh.lo, ih_H, G_H));
                    int a1 = std::min(G_H - 1, idx_hi_clamp(uh.hi, ih_H, G_H));
                    for (int c = a0; c <= a1; ++c) gbkt[size_t(c - cmin)].push_back(uint32_t(q));
                }
                std::vector<uint32_t> grp;
                for (int col = cmin; col <= cmax; ++col) {
                    const auto& list = gbkt[size_t(col - cmin)];
                    if (list.empty()) continue;
                    double ca = grid_pt(col, H), cb = grid_pt(col + 1, H);
                    double um = add_up(ca, 0.5 * H);
                    if (add_dn(ca, 0.5 * H) != um) fail("G col um inexact");
                    bool active = false;
                    IV mh;
                    int cur_ic = -1;
                    int flushes = 0;
                    grp.clear();
                    auto flush = [&]() {
                        if (!active) return;
                        if (cur_ic < 0) fail("G cur_ic < 0");
                        IV mc2_iv = IV(-1.0) + IV(double(cur_ic)) * delta;
                        if (mc2_iv.lo != mc2_iv.hi) fail("G mc2 inexact");
                        double mc2 = mc2_iv.lo;
                        IV rh; bool ra = false; double kmax = 0.0;
                        for (uint32_t q : grp) {
                            IV r;
                            if (!r_in_col(leaves[q].pos, oax, mc2, um, ca, cb, r)) continue;
                            rh = ra ? hull(rh, r) : r;
                            ra = true;
                            kmax = fmax_checked(kmax, leaves[q].kap);
                        }
                        if (ra) {
                            int b0 = 0, b1 = 0;
                            if (!ib_range(rh, b0, b1) || b1 - b0 + 1 > 256)
                                fail("G column ib span > 256");
                            int ot = (kmax <= K_1) ? 1 : 0;
                            out.grps.push_back({ot, oax, col, cur_ic, b0, b1, uint8_t(ok_k)});
                            ++flushes;
                        }
                        active = false;
                        grp.clear();
                    };
                    for (uint32_t q : list) {
                        if (!active) {
                            mh = leaves[q].m;
                            cur_ic = pick_ic(mh);
                            active = true;
                            grp.push_back(q);
                        } else {
                            IV nm = hull(mh, leaves[q].m);
                            int nic = pick_ic(nm);
                            if (nic >= 0) {
                                mh = nm; cur_ic = nic; grp.push_back(q);
                            } else {
                                flush();
                                mh = leaves[q].m;
                                cur_ic = pick_ic(mh);
                                active = true;
                                grp.push_back(q);
                            }
                        }
                    }
                    flush();
                    if (flushes > 1) {
                        out.n_ic_split += uint32_t(flushes - 1);
                        out.flags |= 8u;
                    }
                }
            }
            pos = end;
        }
    };

    std::vector<GNode> gnodes;
    std::vector<ColGrp> g_cols;
    std::vector<BadRun> g_bads;
    std::vector<uint32_t> gg_pool, gy_pool;
    size_t n_g_bad = 0, n_g_empty = 0;
    uint64_t gg_refs = 0, sum_k = 0, sum_bt = 0;
    uint64_t tot_runs = 0, tot_k_fb = 0, tot_ic_split = 0, tot_oax_split = 0;
    double sum_eff_yl = 0.0;
    int64_t sample_g_t0 = -1, sample_g_bad0 = -1, sample_g_badp = -1;
    int64_t sample_g_kfb = -1, sample_g_ics = -1, sample_g_empty = -1;

    constexpr size_t G_BATCH = 2048;
    std::vector<GBuildOut> gbuf(G_BATCH);
    std::vector<std::vector<std::vector<uint32_t>>> gbkts(static_cast<size_t>(n_threads));
    size_t gi = 0;
    while (gi < gkeys.size()) {
        size_t cnt = std::min(G_BATCH, gkeys.size() - gi);
        std::atomic<size_t> next{0};
        pool.run(true, [&](int tid) {
            auto& bkt = gbkts[size_t(tid)];
            for (;;) {
                size_t k = next.fetch_add(8, std::memory_order_relaxed);
                if (k >= cnt) break;
                size_t ke = std::min(cnt, k + 8);
                for (size_t j = k; j < ke; ++j) build_one_g(gkeys[gi + j], gbuf[j], bkt);
            }
        });
        for (size_t j = 0; j < cnt; ++j) {
            size_t idx = gi + j;
            const GBuildOut& o = gbuf[j];
            GNode gn;
            gn.k_C = o.k_C;
            gn.flags = o.flags;
            gn.c_off = uint32_t(g_cols.size());
            for (const PendGrp& pg : o.grps) append_grp(pg, g_cols, gg_pool, gg_refs);
            gn.c_len = uint32_t(g_cols.size()) - gn.c_off;
            if (o.bads.size() > size_t(UINT16_MAX)) fail("G b_len overflow");
            check_u32_add(g_bads.size(), o.bads.size(), "g_bads u32");
            gn.b_off = uint32_t(g_bads.size());
            gn.b_len = uint16_t(o.bads.size());
            for (const GBuildBad& bb : o.bads) {
                check_u32_add(gy_pool.size(), bb.yh.size(), "gy_pool u32");
                uint32_t yo = uint32_t(gy_pool.size());
                gy_pool.insert(gy_pool.end(), bb.yh.begin(), bb.yh.end());
                g_bads.push_back({bb.y_n, bb.y_l, yo, uint32_t(bb.yh.size()), bb.t});
                sum_bt += bb.t;
                sum_eff_yl += disc_h[bb.t] * bb.y_l;
            }
            gnodes.push_back(gn);
            sum_k += o.k_C;
            tot_runs += o.n_runs;
            tot_k_fb += o.n_k_fb;
            tot_ic_split += o.n_ic_split;
            tot_oax_split += o.n_oax_split;
            if (o.is_empty) { ++n_g_empty; if (sample_g_empty < 0) sample_g_empty = int64_t(idx); }
            if (gn.b_len > 0) ++n_g_bad;
            if (((gkeys[idx] >> 61) & 1u) == 0 && sample_g_t0 < 0) sample_g_t0 = int64_t(idx);
            if ((o.flags & 1u) && sample_g_bad0 < 0) sample_g_bad0 = int64_t(idx);
            if ((o.flags & 2u) && sample_g_badp < 0) sample_g_badp = int64_t(idx);
            if ((o.flags & 4u) && sample_g_kfb < 0) sample_g_kfb = int64_t(idx);
            if ((o.flags & 8u) && sample_g_ics < 0) sample_g_ics = int64_t(idx);
        }
        gi += cnt;
    }
    std::vector<GBuildOut>().swap(gbuf);
    std::vector<std::vector<std::vector<uint32_t>>>().swap(gbkts);
    const size_t NG = gnodes.size();
    if (NG != gkeys.size() || NG == 0) fail("G BFS incomplete");
    {
        NearestGuard ng;
        std::printf("[Step 3] PASS: G built: NG=%zu (t0=%zu empty=%zu) avg_k=%.2f "
                    "g_bad=%zu bad_runs=%zu avg_bt=%.2f avg_eff_yl=%.4f "
                    "g_cols=%zu (avg %.1f) gg/gc=%.3f runs=%llu k_fb=%llu "
                    "ic_split=%llu oax_split=%llu (%.2fs)\n",
                    NG, n_g_t0, n_g_empty, double(sum_k) / double(NG),
                    n_g_bad, g_bads.size(),
                    g_bads.empty() ? 0.0 : double(sum_bt) / double(g_bads.size()),
                    g_bads.empty() ? 0.0 : sum_eff_yl / double(g_bads.size()),
                    g_cols.size(), double(g_cols.size()) / double(NG),
                    double(gg_refs) / double(std::max<size_t>(1, g_cols.size())),
                    (unsigned long long)tot_runs, (unsigned long long)tot_k_fb,
                    (unsigned long long)tot_ic_split, (unsigned long long)tot_oax_split,
                    elapsed());
        std::fflush(stdout);
    }

    // -----------------------------------------------------------------------
    // Step 4: Heuristic damped power iteration (FE_TONEAREST, deterministic).
    // -----------------------------------------------------------------------
    std::vector<double> VG(NG, 1.0), VN(NY, 1.0), VL(NY, 1.0);
    std::vector<double> nVG(NG, 0.0), nVN(NY, 0.0), nVL(NY, 0.0);
    std::vector<double> t_rmax(static_cast<size_t>(n_threads), 0.0), t_nmx(static_cast<size_t>(n_threads), 0.0);
    const double eps_over_H_up = div_up(eps_Y, H);
    const double one_m_c_dn = sub_dn(1.0, c_min);
    const double v_floor = 0x1p-40;
    int it_used = 0;
    double h_rho = 0.0, h_rmax = 0.0;

    for (int it = 0; it < int(max_iter); ++it) {
        it_used = it + 1;
        pool.run(false, [&](int tid) {
            double lr = 0.0;
            std::vector<double> vcs;
            size_t y0 = (NY * size_t(tid)) / size_t(n_threads);
            size_t y1 = (NY * size_t(tid + 1)) / size_t(n_threads);
            for (size_t i = y0; i < y1; ++i) {
                const YNode& yn = ynodes[i];
                double mVN = 0.0, mVL = 0.0;
                for (uint32_t q = 0; q < yn.y_len; ++q) {
                    uint32_t j = y_pool[yn.y_off + q];
                    if (VN[j] > mVN) mVN = VN[j];
                    if (VL[j] > mVL) mVL = VL[j];
                }
                double sV = mVL + mVN;
                double cL_slow = yn.lam * sV;
                if (yn.all_slow) {
                    nVN[i] = dY_up * mVN;
                    nVL[i] = dY_up * cL_slow;
                } else {
                    vcs.clear();
                    double SG = 0.0;
                    for (uint32_t q = 0; q < yn.c_len; ++q) {
                        const ColGrp& cg = y_cols[yn.c_off + q];
                        double vc = 0.0;
                        if (cg.len == 1) {
                            vc = VG[cg.off];
                        } else {
                            for (uint16_t r = 0; r < cg.len; ++r) {
                                double v = VG[yg_pool[cg.off + r]];
                                if (v > vc) vc = v;
                            }
                        }
                        if (cg.tag == 1 || vcs.empty()) vcs.push_back(vc);
                        else vcs.back() += vc;
                        SG += vc;
                    }
                    double fac = yn.lam / one_m_c_dn;
                    double slope_c = yn.L1 * eps_over_H_up;
                    double best_B = SG;
                    double best_f = fac * std::max(0.5 * (mVN + SG), SG);
                    double k_est = 2.0 + slope_c / fac;
                    if (std::isfinite(k_est) && k_est < double(vcs.size())) {
                        size_t k1 = size_t(ceil_clamp(k_est, 0, int(vcs.size())));
                        if (k1 < vcs.size()) {
                            std::nth_element(vcs.begin(), vcs.begin() + std::ptrdiff_t(k1),
                                             vcs.end(), std::greater<double>());
                            double vb = vcs[k1];
                            double ex = 0.0;
                            for (size_t j = 0; j < k1; ++j) ex += (vcs[j] - vb);
                            double B = std::min(SG, 2.0 * vb + ex);
                            double f = fac * std::max(0.5 * (mVN + B), B) + slope_c * vb;
                            if (f < best_f || (f == best_f && B < best_B)) {
                                best_f = f; best_B = B;
                            }
                        }
                    }
                    double f_L = std::max(cL_slow, best_f);
                    double all_L = std::max(yn.lam, yn.L1) * sV;
                    if (all_L <= f_L) {
                        nVN[i] = dY_up * mVN;
                        nVL[i] = dY_up * all_L;
                    } else {
                        nVN[i] = dY_up * std::max(mVN, best_B);
                        nVL[i] = dY_up * f_L;
                    }
                }
                double rn = nVN[i] / VN[i], rl = nVL[i] / VL[i];
                if (rn > lr) lr = rn;
                if (rl > lr) lr = rl;
            }
            size_t g0 = (NG * size_t(tid)) / size_t(n_threads);
            size_t g1 = (NG * size_t(tid + 1)) / size_t(n_threads);
            for (size_t i = g0; i < g1; ++i) {
                const GNode& gn = gnodes[i];
                double val = 0.0;
                for (uint32_t q = 0; q < gn.c_len; ++q) {
                    const ColGrp& cg = g_cols[gn.c_off + q];
                    double vc = 0.0;
                    if (cg.len == 1) {
                        vc = VG[cg.off];
                    } else {
                        for (uint16_t r = 0; r < cg.len; ++r) {
                            double v = VG[gg_pool[cg.off + r]];
                            if (v > vc) vc = v;
                        }
                    }
                    val += dK_up[cg.tag] * vc;
                }
                for (uint16_t q = 0; q < gn.b_len; ++q) {
                    const BadRun& br = g_bads[gn.b_off + q];
                    double mVN = 0.0, mVL = 0.0;
                    for (uint32_t r = 0; r < br.y_len; ++r) {
                        uint32_t j = gy_pool[br.y_off + r];
                        if (VN[j] > mVN) mVN = VN[j];
                        if (VL[j] > mVL) mVL = VL[j];
                    }
                    val += dK_up[br.t] * (br.y_n * mVN + br.y_l * mVL);
                }
                nVG[i] = val;
                double rg = val / VG[i];
                if (rg > lr) lr = rg;
            }
            t_rmax[size_t(tid)] = lr;
        });
        h_rmax = 0.0;
        for (double v : t_rmax) if (v > h_rmax) h_rmax = v;
        if (it >= 20 && h_rmax < 0x1.ffep-1 && std::fabs(h_rmax - h_rho) < 0x1p-14) break;
        if (it >= 40 && h_rmax > 1.0 + 0x1p-10 && std::fabs(h_rmax - h_rho) < 0x1p-14) break;

        pool.run(false, [&](int tid) {
            double lm = 0.0;
            size_t y0 = (NY * size_t(tid)) / size_t(n_threads);
            size_t y1 = (NY * size_t(tid + 1)) / size_t(n_threads);
            for (size_t i = y0; i < y1; ++i) {
                VN[i] = 0.25 * VN[i] + 0.75 * nVN[i] + v_floor;
                VL[i] = 0.25 * VL[i] + 0.75 * nVL[i] + v_floor;
                if (VN[i] > lm) lm = VN[i];
                if (VL[i] > lm) lm = VL[i];
            }
            size_t g0 = (NG * size_t(tid)) / size_t(n_threads);
            size_t g1 = (NG * size_t(tid + 1)) / size_t(n_threads);
            for (size_t i = g0; i < g1; ++i) {
                VG[i] = 0.25 * VG[i] + 0.75 * nVG[i] + v_floor;
                if (VG[i] > lm) lm = VG[i];
            }
            t_nmx[size_t(tid)] = lm;
        });
        double nmx = 0.0;
        for (double v : t_nmx) if (v > nmx) nmx = v;
        if (!(nmx > 0.0) || !std::isfinite(nmx)) fail("power iter nmx invalid");
        {
            NearestGuard ng;
            h_rho = (nmx - 0.25) / 0.75;
        }
        pool.run(false, [&](int tid) {
            size_t y0 = (NY * size_t(tid)) / size_t(n_threads);
            size_t y1 = (NY * size_t(tid + 1)) / size_t(n_threads);
            for (size_t i = y0; i < y1; ++i) { VN[i] /= nmx; VL[i] /= nmx; }
            size_t g0 = (NG * size_t(tid)) / size_t(n_threads);
            size_t g1 = (NG * size_t(tid + 1)) / size_t(n_threads);
            for (size_t i = g0; i < g1; ++i) VG[i] /= nmx;
        });
    }
    std::vector<double>().swap(nVG);
    std::vector<double>().swap(nVN);
    std::vector<double>().swap(nVL);
    {
        NearestGuard ng;
        std::printf("[Step 4] Heuristic power iteration: U=%lld/%lld iters=%d "
                    "rho=%.8f rmax=%.8f (%.2fs)\n",
                    (long long)u_num, (long long)u_den, it_used, h_rho, h_rmax, elapsed());
        std::fflush(stdout);
    }

    // -----------------------------------------------------------------------
    // Step 5: Rigorous FE_UPWARD Collatz-Wielandt certification.
    // -----------------------------------------------------------------------
    assert_round_up();
    double min_VN = std::numeric_limits<double>::infinity(), max_VN = 0.0;
    double min_VL = std::numeric_limits<double>::infinity(), max_VL = 0.0;
    double min_VG = std::numeric_limits<double>::infinity(), max_VG = 0.0;
    for (size_t i = 0; i < NY; ++i) {
        if (!std::isfinite(VN[i]) || !(VN[i] > 0.0)) fail("VN not positive finite");
        if (!std::isfinite(VL[i]) || !(VL[i] > 0.0)) fail("VL not positive finite");
        if (VN[i] < min_VN) min_VN = VN[i];
        if (VN[i] > max_VN) max_VN = VN[i];
        if (VL[i] < min_VL) min_VL = VL[i];
        if (VL[i] > max_VL) max_VL = VL[i];
    }
    for (size_t i = 0; i < NG; ++i) {
        if (!std::isfinite(VG[i]) || !(VG[i] > 0.0)) fail("VG not positive finite");
        if (VG[i] < min_VG) min_VG = VG[i];
        if (VG[i] > max_VG) max_VG = VG[i];
    }

    std::vector<uint8_t> y_mode(NY, 0); // 0=all_slow, 1=dyn_slow, 2=fast_SG, 3=fast_Vb
    std::vector<double> y_vb(NY, 0.0);
    struct CwStat {
        double rho_yn = -1.0, rho_yl = -1.0, rho_g = -1.0;
        size_t idx_yn = 0, idx_yl = 0, idx_g = 0;
        uint64_t fail_cnt = 0;
        uint64_t n_mode[4] = {0, 0, 0, 0};
    };
    std::vector<CwStat> stats(static_cast<size_t>(n_threads));

    pool.run(true, [&](int tid) {
        assert_round_up();
        CwStat st;
        std::vector<double> vcs, tmp;
        size_t y0 = (NY * size_t(tid)) / size_t(n_threads);
        size_t y1 = (NY * size_t(tid + 1)) / size_t(n_threads);
        for (size_t i = y0; i < y1; ++i) {
            const YNode& yn = ynodes[i];
            if (!std::isfinite(yn.L1) || !std::isfinite(yn.L2) || !std::isfinite(yn.lam) ||
                !(yn.L1 >= 0.0) || !(yn.L2 >= 0.0) || !(yn.lam >= 1.0))
                fail("CW invalid YNode");
            if (!(mul_dn(yn.lam, yn.lam) >= add_up(yn.L1, mul_up(yn.L2, eps_Y))))
                fail("CW lam^2 < L1 + L2*eps_Y");
            if (yn.y_len == 0) fail("CW empty y_targets");
            double mVN = 0.0, mVL = 0.0;
            for (uint32_t q = 0; q < yn.y_len; ++q) {
                uint32_t j = y_pool[yn.y_off + q];
                if (j >= NY) fail("CW y_pool oob");
                mVN = fmax_checked(mVN, VN[j]);
                mVL = fmax_checked(mVL, VL[j]);
            }
            double sV = add_up(mVL, mVN);
            double cL_slow = mul_up(yn.lam, sV);
            double rN = 0.0, rL = 0.0, vb_used = 0.0;
            uint8_t mode = 0;
            if (yn.all_slow) {
                if (!(yn.L1 <= yn.lam)) fail("CW all_slow L1 > lam");
                rN = mul_up(dY_up, mVN);
                rL = mul_up(dY_up, cL_slow);
                mode = 0;
            } else {
                vcs.clear();
                for (uint32_t q = 0; q < yn.c_len; ++q) {
                    const ColGrp& cg = y_cols[yn.c_off + q];
                    if (cg.len == 0) fail("CW Y empty ColGrp");
                    if (cg.tag > 1 || (q == 0 && cg.tag != 1)) fail("CW Y bad tag");
                    double vc = 0.0;
                    if (cg.len == 1) {
                        if (cg.off >= NG) fail("CW Y gid oob");
                        vc = VG[cg.off];
                    } else {
                        for (uint16_t r = 0; r < cg.len; ++r) {
                            uint32_t id = yg_pool[cg.off + r];
                            if (id >= NG) fail("CW yg_pool oob");
                            vc = fmax_checked(vc, VG[id]);
                        }
                    }
                    if (cg.tag == 1) vcs.push_back(vc);
                    else vcs.back() = add_up(vcs.back(), vc);
                }
                double SG = 0.0;
                for (double v : vcs) SG = add_up(SG, v);
                double fac = div_up(yn.lam, one_m_c_dn);
                double slope_c = mul_up(yn.L1, eps_over_H_up);
                double best_B = SG;
                double best_f = mul_up(fac, fmax_checked(mul_up(0.5, add_up(mVN, SG)), SG));
                mode = 2;
                double k_est = 2.0 + slope_c / fac;
                if (std::isfinite(k_est) && k_est < double(vcs.size())) {
                    size_t k1 = size_t(ceil_clamp(k_est, 0, int(vcs.size())));
                    if (k1 < vcs.size()) {
                        tmp = vcs;
                        std::nth_element(tmp.begin(), tmp.begin() + std::ptrdiff_t(k1),
                                         tmp.end(), std::greater<double>());
                        double vb = tmp[k1];
                        if (std::isfinite(vb) && vb >= 0.0) {
                            // Sum over ALL columns in vcs (does not trust nth_element).
                            double ex = 0.0;
                            for (double v : vcs) {
                                if (v > vb) ex = add_up(ex, sub_up(v, vb));
                            }
                            double B = fmin_checked(SG, add_up(mul_up(2.0, vb), ex));
                            double f = add_up(
                                mul_up(fac, fmax_checked(mul_up(0.5, add_up(mVN, B)), B)),
                                mul_up(slope_c, vb));
                            if (std::isfinite(f) && (f < best_f || (f == best_f && B < best_B))) {
                                best_f = f; best_B = B; mode = 3; vb_used = vb;
                            }
                        }
                    }
                }
                double f_L = fmax_checked(cL_slow, best_f);
                double lam_all = fmax_checked(yn.lam, yn.L1);
                double all_L = mul_up(lam_all, sV);
                if (all_L <= f_L) {
                    rN = mul_up(dY_up, mVN);
                    rL = mul_up(dY_up, all_L);
                    mode = 1;
                    vb_used = 0.0;
                } else {
                    rN = mul_up(dY_up, fmax_checked(mVN, best_B));
                    rL = mul_up(dY_up, f_L);
                }
            }
            if (!std::isfinite(rN) || !std::isfinite(rL)) fail("CW Y nonfinite rhs");
            double qn = div_up(rN, VN[i]);
            double ql = div_up(rL, VL[i]);
            if (!std::isfinite(qn) || !std::isfinite(ql)) fail("CW Y nonfinite ratio");
            if (!(rN < VN[i] && qn < 1.0)) ++st.fail_cnt;
            if (!(rL < VL[i] && ql < 1.0)) ++st.fail_cnt;
            if (qn > st.rho_yn || (qn == st.rho_yn && i < st.idx_yn)) { st.rho_yn = qn; st.idx_yn = i; }
            if (ql > st.rho_yl || (ql == st.rho_yl && i < st.idx_yl)) { st.rho_yl = ql; st.idx_yl = i; }
            y_mode[i] = mode;
            y_vb[i] = vb_used;
            ++st.n_mode[mode];
        }

        size_t g0 = (NG * size_t(tid)) / size_t(n_threads);
        size_t g1 = (NG * size_t(tid + 1)) / size_t(n_threads);
        for (size_t i = g0; i < g1; ++i) {
            const GNode& gn = gnodes[i];
            double val = 0.0;
            for (uint32_t q = 0; q < gn.c_len; ++q) {
                const ColGrp& cg = g_cols[gn.c_off + q];
                if (cg.len == 0 || cg.tag < 1 || cg.tag > k_max) fail("CW G bad ColGrp");
                double vc = 0.0;
                if (cg.len == 1) {
                    if (cg.off >= NG) fail("CW G gid oob");
                    vc = VG[cg.off];
                } else {
                    for (uint16_t r = 0; r < cg.len; ++r) {
                        uint32_t id = gg_pool[cg.off + r];
                        if (id >= NG) fail("CW gg_pool oob");
                        vc = fmax_checked(vc, VG[id]);
                    }
                }
                val = add_up(val, mul_up(dK_up[cg.tag], vc));
            }
            for (uint16_t q = 0; q < gn.b_len; ++q) {
                const BadRun& br = g_bads[gn.b_off + q];
                if (br.t > t_drop || br.y_len == 0) fail("CW G bad BadRun");
                double mVN = 0.0, mVL = 0.0;
                for (uint32_t r = 0; r < br.y_len; ++r) {
                    uint32_t j = gy_pool[br.y_off + r];
                    if (j >= NY) fail("CW gy_pool oob");
                    mVN = fmax_checked(mVN, VN[j]);
                    mVL = fmax_checked(mVL, VL[j]);
                }
                double bc = add_up(mul_up(br.y_n, mVN), mul_up(br.y_l, mVL));
                val = add_up(val, mul_up(dK_up[br.t], bc));
            }
            if (!std::isfinite(val)) fail("CW G nonfinite rhs");
            double qg = div_up(val, VG[i]);
            if (!std::isfinite(qg)) fail("CW G nonfinite ratio");
            if (!(val < VG[i] && qg < 1.0)) ++st.fail_cnt;
            if (qg > st.rho_g || (qg == st.rho_g && i < st.idx_g)) { st.rho_g = qg; st.idx_g = i; }
        }
        stats[size_t(tid)] = st;
    });

    CwStat tot;
    for (const CwStat& st : stats) {
        if (st.rho_yn > tot.rho_yn || (st.rho_yn == tot.rho_yn && st.idx_yn < tot.idx_yn)) {
            tot.rho_yn = st.rho_yn; tot.idx_yn = st.idx_yn;
        }
        if (st.rho_yl > tot.rho_yl || (st.rho_yl == tot.rho_yl && st.idx_yl < tot.idx_yl)) {
            tot.rho_yl = st.rho_yl; tot.idx_yl = st.idx_yl;
        }
        if (st.rho_g > tot.rho_g || (st.rho_g == tot.rho_g && st.idx_g < tot.idx_g)) {
            tot.rho_g = st.rho_g; tot.idx_g = st.idx_g;
        }
        tot.fail_cnt += st.fail_cnt;
        for (int m = 0; m < 4; ++m) tot.n_mode[m] += st.n_mode[m];
    }
    const double rho_hi = fmax_checked(tot.rho_g, fmax_checked(tot.rho_yn, tot.rho_yl));
    const bool ok = (tot.fail_cnt == 0) && std::isfinite(rho_hi) && (rho_hi < 1.0);

    {
        NearestGuard ng;
        std::printf("[Step 5] %s: FE_UPWARD CW: rho_hi=%.12f (%a) "
                    "[YN=%.12f@%zu YL=%.12f@%zu G=%.12f@%zu] "
                    "modes=(slow=%llu dyn=%llu SG=%llu Vb=%llu) fails=%llu (%.2fs)\n",
                    ok ? "PASS" : "FAIL", rho_hi, rho_hi,
                    tot.rho_yn, tot.idx_yn, tot.rho_yl, tot.idx_yl, tot.rho_g, tot.idx_g,
                    (unsigned long long)tot.n_mode[0], (unsigned long long)tot.n_mode[1],
                    (unsigned long long)tot.n_mode[2], (unsigned long long)tot.n_mode[3],
                    (unsigned long long)tot.fail_cnt, elapsed());
        std::printf("[Weights] VN in [%.6e, %.6e] VL in [%.6e, %.6e] VG in [%.6e, %.6e]\n",
                    min_VN, max_VN, min_VL, max_VL, min_VG, max_VG);
        std::fflush(stdout);
    }

    if (!ok) {
        NearestGuard ng;
        std::printf("NOT VERIFIED\n");
        return 1;
    }

    // Write certificate and optional binary dumps only AFTER strict certification.
    if (!cert_path.empty()) {
        int64_t sample_y_mode[4] = {-1, -1, -1, -1};
        for (size_t i = 0; i < NY; ++i)
            if (sample_y_mode[y_mode[i]] < 0) sample_y_mode[y_mode[i]] = int64_t(i);
        NearestGuard ng;
        std::FILE* fp = std::fopen(cert_path.c_str(), "wb");
        if (!fp) fail("cannot open cert_path");
        std::fprintf(fp, "HENON_CERT_V1\n");
        std::fprintf(fp, "U %lld %lld\n", (long long)u_num, (long long)u_den);
        std::fprintf(fp, "PARAMS %lld %lld %lld %lld %lld %lld %lld %lld %lld %lld %lld %lld %d\n",
                     (long long)L_Y, (long long)L_H, (long long)L_d, (long long)L_eps,
                     (long long)m_Y, (long long)k_min, (long long)k_max, (long long)k_fb_min,
                     (long long)K1_int, (long long)t_drop, (long long)min_du_shift,
                     (long long)ugen_fac, fb_t1_only ? 1 : 0);
        std::fprintf(fp, "GUIDES %lld %lld %lld %lld %lld %lld\n",
                     (long long)lstop_n, (long long)lstop_d,
                     (long long)lcap_n, (long long)lcap_d,
                     (long long)rsp_n, (long long)rsp_d);
        std::fprintf(fp, "COVER %d %d %zu %a\n", n0, close_it, NY, trap_min_lo);
        std::fprintf(fp, "YSTATS %zu %zu %zu %zu %llu %llu %zu %llu %zu %zu\n",
                     n_yslow, n_yfb, n_yt1, n_yt0,
                     (unsigned long long)n_ycross, (unsigned long long)n_ysplit,
                     y_cols.size(), (unsigned long long)yg_refs, seed_NG, seed_t0);
        std::fprintf(fp, "YBOUNDS %a %a %a %a %a\n",
                     max_L1, max_L2, max_lam, max_lam_fb, log_lam_over_m);
        std::fprintf(fp, "GSTATS %zu %zu %zu %zu %zu %zu %llu %llu %llu %llu %llu\n",
                     NG, n_g_t0, n_g_empty, n_g_bad, g_bads.size(),
                     g_cols.size(), (unsigned long long)gg_refs,
                     (unsigned long long)tot_runs, (unsigned long long)tot_k_fb,
                     (unsigned long long)tot_ic_split, (unsigned long long)tot_oax_split);
        std::fprintf(fp, "MODES %llu %llu %llu %llu %d\n",
                     (unsigned long long)tot.n_mode[0], (unsigned long long)tot.n_mode[1],
                     (unsigned long long)tot.n_mode[2], (unsigned long long)tot.n_mode[3],
                     it_used);
        std::fprintf(fp, "WEIGHTS %a %a %a %a %a %a\n",
                     min_VN, max_VN, min_VL, max_VL, min_VG, max_VG);
        std::fprintf(fp, "RHO %a %a %zu %a %zu %a %zu\n",
                     rho_hi, tot.rho_yn, tot.idx_yn, tot.rho_yl, tot.idx_yl,
                     tot.rho_g, tot.idx_g);
        std::fprintf(fp, "DY %a\n", dY_up);
        std::fprintf(fp, "DK %d", K_ALL + 1);
        for (int k = 0; k <= K_ALL; ++k) std::fprintf(fp, " %a", dK_up[size_t(k)]);
        std::fprintf(fp, "\n");
        std::fprintf(fp, "SAMPLES_Y %lld %lld %lld %lld %lld %lld %lld %lld %lld\n",
                     (long long)sample_y_qp, (long long)sample_y_t0,
                     (long long)sample_y_cross, (long long)sample_y_split,
                     (long long)sample_y_fb,
                     (long long)sample_y_mode[0], (long long)sample_y_mode[1],
                     (long long)sample_y_mode[2], (long long)sample_y_mode[3]);
        std::fprintf(fp, "SAMPLES_G %lld %lld %lld %lld %lld %lld\n",
                     (long long)sample_g_t0, (long long)sample_g_bad0,
                     (long long)sample_g_badp, (long long)sample_g_kfb,
                     (long long)sample_g_ics, (long long)sample_g_empty);
        if (std::ferror(fp) || std::fclose(fp) != 0) fail("cert write error");
    }

    if (!state_path.empty()) {
        LeWriter w(state_path);
        w.bytes("HNST0001", 8);
        w.u64(uint64_t(NY));
        w.u64(uint64_t(NG));
        w.u32(uint32_t(L_Y)); w.u32(uint32_t(L_H));
        w.u32(uint32_t(L_d)); w.u32(uint32_t(L_eps));
        w.u32(uint32_t(m_Y)); w.u32(uint32_t(k_min));
        w.u32(uint32_t(k_max)); w.u32(uint32_t(t_drop));
        w.u32(uint32_t(K1_int)); w.u32(uint32_t(n0));
        w.u64(uint64_t(u_num)); w.u64(uint64_t(u_den));
        for (size_t i = 0; i < NY; ++i) {
            w.u64(yboxes[i]);
            w.f64(VN[i]); w.f64(VL[i]);
            w.f64(ynodes[i].L1); w.f64(ynodes[i].L2); w.f64(ynodes[i].lam);
            w.f64(y_vb[i]);
            w.u8(y_mode[i]);
        }
        for (size_t i = 0; i < NG; ++i) {
            w.u64(gkeys[i]);
            w.f64(VG[i]);
            w.u8(gnodes[i].k_C);
            w.u16(gnodes[i].b_len);
            w.u8(gnodes[i].flags);
        }
        w.close();
    }

    if (!graph_path.empty()) {
        LeWriter w(graph_path);
        w.bytes("HNGR0001", 8);
        w.u64(NY); w.u64(NG);
        w.u64(y_pool.size()); w.u64(y_cols.size()); w.u64(yg_pool.size());
        w.u64(g_cols.size()); w.u64(gg_pool.size());
        w.u64(g_bads.size()); w.u64(gy_pool.size());
        for (const YNode& yn : ynodes) {
            w.u32(yn.y_off); w.u32(yn.y_len);
            w.u32(yn.c_off); w.u32(yn.c_len);
            w.u8(yn.all_slow);
        }
        for (uint32_t v : y_pool) w.u32(v);
        for (const ColGrp& c : y_cols) { w.u32(c.off); w.u16(c.len); w.u8(c.tag); }
        for (uint32_t v : yg_pool) w.u32(v);
        for (const GNode& gn : gnodes) {
            w.u32(gn.c_off); w.u32(gn.c_len);
            w.u32(gn.b_off); w.u16(gn.b_len);
        }
        for (const ColGrp& c : g_cols) { w.u32(c.off); w.u16(c.len); w.u8(c.tag); }
        for (uint32_t v : gg_pool) w.u32(v);
        for (const BadRun& br : g_bads) {
            w.f64(br.y_n); w.f64(br.y_l);
            w.u32(br.y_off); w.u32(br.y_len);
            w.u8(br.t);
        }
        for (uint32_t v : gy_pool) w.u32(v);
        w.close();
    }

    {
        NearestGuard ng;
        std::printf("VERIFIED: h_top(F|_Lambda) <= %lld/%lld\n",
                    (long long)u_num, (long long)u_den);
        std::fflush(stdout);
    }
    return 0;
}
