// Certified FE_UPWARD Schur-complement + Cholesky-Gershgorin PSD verifier.
// Requires iv::init_upward() to have been called strictly before any function here.
// Zero libm math calls, zero inexact decimal FP literals, zero FE_TONEAREST switches.
//
// Proves Q = [[Q00, T^T], [T, Q11]] > 0 (for every real symmetric Q in the interval
// enclosure) given a certified vector d1_lo > 0 such that Q11 >= diag(d1_lo).
//
// Note on symmetry: caller supplies Q00 with Q00[i*n0+j] == Q00[j*n0+i],
// Q11 as symmetric CSR (q11_d + off-diagonal q11_ptr/idx/val), and T as CSC
// (n1 x n0, t_ptr/idx/val).

#ifndef MOTT_SCHUR_CERT_HPP
#define MOTT_SCHUR_CERT_HPP

#include "iv.hpp"
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <vector>

// Strictly untrusted witness generators (hint_fast.cpp, compiled without -ffast-math).
extern "C" int hint_pcg_blk16(
    int n1,
    const double* md,
    const double* inv_md,
    const double* inv_d1,
    const int32_t* q_ptr,
    const int32_t* q_idx,
    const double* mv,
    double* y,
    double* r,
    double* pv,
    double* ap,
    const uint8_t* act_in,
    double rtol2,
    int maxit
);
extern "C" bool hint_chol_lower(int n, const double* M, double tau, double* L);

// Pure-integer, zero-FP, exact 2-limb Gram kernel (gram_i64.cpp).
extern "C" bool gram_2limb_exact_lower_tri(
    int N,
    const int32_t* hi,
    const int32_t* lo,
    __int128* P_out
);

namespace cert {

using iv::Iv;

inline double exact_pow2(int exp) noexcept {
    // Caller guarantees -1022 <= exp <= 1023 (exact normal IEEE-754 power of two).
    uint64_t u = static_cast<uint64_t>(exp + 1023) << 52;
    double d = 0.0;
    std::memcpy(&d, &u, 8);
    return d;
}

// Certified check that every real symmetric n x n matrix M in A satisfies
// M >= margin_out * I with margin_out > 0.
// Computes an untrusted lower-triangular L ~ chol(mid(A) - tau * I) (under FE_UPWARD),
// then verifies A - L L^T is strictly diagonally dominant (Gershgorin) in FE_UPWARD.
inline bool certify_dense_spd(int n, const std::vector<Iv>& A,
                              double& margin_out, double& tau_used) {
    margin_out = -1.0;
    tau_used = 0.0;
    if (n < 0) return false;
    if (n == 0) { margin_out = 1.0; return true; }
    const size_t nn = static_cast<size_t>(n);
    if (A.size() != nn * nn) return false;
    for (size_t k = 0; k < nn * nn; ++k) {
        if (!A[k].valid()) return false;
    }

    // Exact-power-of-two tau candidates (descending from 2^-8 ~ 3.9e-3 to 2^-26 ~ 1.5e-8).
    static constexpr double TAUS[10] = {
        0x1p-8, 0x1p-10, 0x1p-12, 0x1p-14, 0x1p-16,
        0x1p-18, 0x1p-20, 0x1p-22, 0x1p-24, 0x1p-26
    };
    std::vector<double> L(nn * nn, 0.0);
    std::vector<double> M(nn * nn, 0.0);
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j <= i; ++j) {
            M[static_cast<size_t>(i) * nn + j] = A[static_cast<size_t>(i) * nn + j].mid_approx();
        }
    }

    auto try_chol = [&](double tau) -> bool {
        bool ok = hint_chol_lower(n, M.data(), tau, L.data());
        if (!iv::check_fenv_clean()) return false;
        if (!ok) return false;
        for (int i = 0; i < n; ++i) {
            const double* Li = L.data() + static_cast<size_t>(i) * nn;
            for (int j = 0; j <= i; ++j) {
                if (!iv::is_fin(Li[j]) || iv::dabs(Li[j]) > 0x1p200) return false;
            }
        }
        return true;
    };

    for (int ti = 0; ti < 10; ++ti) {
        const double tau = TAUS[ti];
        if (!try_chol(tau)) {
            // Fast-fail when even the smallest shift is not SPD.
            if (ti == 0 && !try_chol(TAUS[9])) return false;
            continue;
        }

        // Certified Gershgorin on E = A - L_hat L_hat^T (symmetric).
        // For 256 <= n <= 4096 with moderate scale, quantize L to exact dyadic
        // L_hat = U * 2^{-s} (|U| < 2^51), compute U U^T bit-exactly via pure-integer
        // gram_2limb_exact_lower_tri, and convert each 128-bit entry via three exact
        // 40-bit unsigned chunks (avoiding __int128 -> double) in FE_UPWARD.
        // Otherwise compute [p_lo, p_hi] enclosing sum_{k=0}^j L[i,k]*L[j,k] directly.
        std::vector<double> off_up(nn, 0.0);
        std::vector<double> diag_lo(nn, 0.0);
        bool fin_ok = true;
        bool used_int = false;
        if (n >= 256 && n <= 4096) {
            double lmax = 0.0;
            for (int i = 0; i < n; ++i) {
                const double* Li = L.data() + static_cast<size_t>(i) * nn;
                for (int j = 0; j <= i; ++j) {
                    double a = iv::dabs(Li[j]);
                    if (a > lmax) lmax = a;
                }
            }
            if (lmax >= 0x1p-100 && lmax <= 0x1p100) {
                uint64_t lu = 0;
                std::memcpy(&lu, &lmax, 8);
                int e_max = static_cast<int>((lu >> 52) & 0x7ff) - 1023;  // lmax < 2^{e_max+1}
                int s = 50 - e_max;  // in [-50, 150]; |L| * 2^s < 2^51
                if (s >= -160 && s <= 160) {
                    const double sc = exact_pow2(s);
                    const double s0 = exact_pow2(-2 * s);
                    const double s1 = exact_pow2(40 - 2 * s);
                    const double s2 = exact_pow2(80 - 2 * s);
                    constexpr int64_t ULIM = 1LL << 51;
                    constexpr int64_t B26 = 1LL << 26;
                    constexpr uint64_t M26 = (1ULL << 26) - 1ULL;
                    std::vector<int32_t> hi_v(nn * nn, 0), lo_v(nn * nn, 0);
                    bool q_ok = true;
                    for (int i = 0; i < n && q_ok; ++i) {
                        const size_t row = static_cast<size_t>(i) * nn;
                        for (int j = 0; j <= i; ++j) {
                            double sv = L[row + j] * sc;
                            if (!iv::is_fin(sv) || !(sv > -0x1p51 && sv < 0x1p51)) { q_ok = false; break; }
                            int64_t uv = static_cast<int64_t>(sv);
                            if (uv <= -ULIM || uv >= ULIM) { q_ok = false; break; }
                            int32_t lv = static_cast<int32_t>(static_cast<uint64_t>(uv) & M26);
                            int64_t hv = (uv - static_cast<int64_t>(lv)) / B26;
                            if (hv <= -B26 || hv >= B26 || hv * B26 + lv != uv) { q_ok = false; break; }
                            hi_v[row + j] = static_cast<int32_t>(hv);
                            lo_v[row + j] = lv;
                        }
                    }
                    std::vector<__int128> P;
                    if (q_ok) {
                        P.resize(nn * nn);
                        q_ok = gram_2limb_exact_lower_tri(n, hi_v.data(), lo_v.data(), P.data());
                    }
                    if (q_ok) {
                        used_int = true;
                        constexpr unsigned __int128 M40 = (static_cast<unsigned __int128>(1) << 40) - 1;
                        auto i128_to_iv = [&](__int128 pv, double& plo, double& phi) -> bool {
                            bool neg = (pv < 0);
                            // |pv| < 4096 * 2^104 = 2^116 < 2^127, so negation cannot overflow.
                            unsigned __int128 ap = neg ? (static_cast<unsigned __int128>(0) - static_cast<unsigned __int128>(pv))
                                                       : static_cast<unsigned __int128>(pv);
                            uint64_t c0 = static_cast<uint64_t>(ap & M40);
                            uint64_t c1 = static_cast<uint64_t>((ap >> 40) & M40);
                            unsigned __int128 c2w = ap >> 80;
                            if (c2w > M40) return false;
                            uint64_t c2 = static_cast<uint64_t>(c2w);
                            // Each 40-bit integer is exact in IEEE-754 binary64 (53-bit significand).
                            double d0 = static_cast<double>(c0);
                            double d1 = static_cast<double>(c1);
                            double d2 = static_cast<double>(c2);
                            double ahi = iv::add_up(iv::add_up(iv::mul_up(d2, s2), iv::mul_up(d1, s1)), iv::mul_up(d0, s0));
                            double alo = iv::add_dn(iv::add_dn(iv::mul_dn(d2, s2), iv::mul_dn(d1, s1)), iv::mul_dn(d0, s0));
                            if (neg) { plo = -ahi; phi = -alo; }
                            else { plo = alo; phi = ahi; }
                            return iv::is_fin(plo) && iv::is_fin(phi) && plo <= phi;
                        };
                        for (int i = 0; i < n && fin_ok; ++i) {
                            const size_t row = static_cast<size_t>(i) * nn;
                            double d_lo = 0.0, d_hi = 0.0;
                            if (!i128_to_iv(P[row + i], d_lo, d_hi)) { fin_ok = false; break; }
                            diag_lo[i] = iv::sub_dn(A[row + i].lo, d_hi);
                            if (!iv::is_fin(diag_lo[i])) { fin_ok = false; break; }
                            for (int j = i + 1; j < n; ++j) {
                                double p_lo = 0.0, p_hi = 0.0;
                                if (!i128_to_iv(P[row + j], p_lo, p_hi)) { fin_ok = false; break; }
                                const Iv& aij = A[row + j];
                                const Iv& aji = A[static_cast<size_t>(j) * nn + i];
                                double alo = iv::dmin(aij.lo, aji.lo);
                                double ahi = iv::dmax(aij.hi, aji.hi);
                                double e_hi = iv::sub_up(ahi, p_lo);
                                double e_lo = iv::sub_dn(alo, p_hi);
                                double mag = iv::dmax(iv::dabs(e_lo), iv::dabs(e_hi));
                                off_up[i] = iv::add_up(off_up[i], mag);
                                off_up[j] = iv::add_up(off_up[j], mag);
                                if (!iv::is_fin(mag)) { fin_ok = false; break; }
                            }
                        }
                    }
                }
            }
        }
        if (!used_int) {
            for (int i = 0; i < n; ++i) {
                const double* Li = L.data() + static_cast<size_t>(i) * nn;
                for (int j = 0; j < i; ++j) {
                    const double* Lj = L.data() + static_cast<size_t>(j) * nn;
                    double p_hi = 0.0, np_lo = 0.0;  // np_lo = -p_lo, rounded UP
                    for (int k = 0; k <= j; ++k) {
                        double a = Li[k], b = Lj[k];
                        p_hi = iv::add_up(p_hi, iv::mul_up(a, b));
                        np_lo = iv::add_up(np_lo, iv::mul_up(-a, b));
                    }
                    double p_lo = -np_lo;
                    // Enclose A[i,j] - [p_lo, p_hi] (hull with A[j,i]).
                    const Iv& aij = A[static_cast<size_t>(i) * nn + j];
                    const Iv& aji = A[static_cast<size_t>(j) * nn + i];
                    double alo = iv::dmin(aij.lo, aji.lo);
                    double ahi = iv::dmax(aij.hi, aji.hi);
                    double e_hi = iv::sub_up(ahi, p_lo);
                    double e_lo = iv::sub_dn(alo, p_hi);
                    double mag = iv::dmax(iv::dabs(e_lo), iv::dabs(e_hi));
                    off_up[i] = iv::add_up(off_up[i], mag);
                    off_up[j] = iv::add_up(off_up[j], mag);
                    if (!iv::is_fin(mag)) { fin_ok = false; break; }
                }
                if (!fin_ok) break;
                double p_hi = 0.0;
                for (int k = 0; k <= i; ++k) {
                    double a = Li[k];
                    p_hi = iv::add_up(p_hi, iv::mul_up(a, a));
                }
                const Iv& aii = A[static_cast<size_t>(i) * nn + i];
                diag_lo[i] = iv::sub_dn(aii.lo, p_hi);
                if (!iv::is_fin(diag_lo[i])) { fin_ok = false; break; }
            }
        }
        if (!fin_ok) continue;

        double mmin = 0.0;
        for (int i = 0; i < n; ++i) {
            double g = iv::sub_dn(diag_lo[i], off_up[i]);
            if (!iv::is_fin(g)) { fin_ok = false; break; }
            if (i == 0 || g < mmin) mmin = g;
        }
        if (fin_ok && mmin > 0.0) {
            margin_out = mmin;
            tau_used = tau;
            return true;
        }
        // Continue in case tau sat very close to lambda_min(M) and inflated Cholesky rounding.
        continue;
    }
    return false;
}

// Certified Schur complement of Q = [[Q00, T^T], [T, Q11]] with Q11 >= diag(d1_lo) > 0.
// Q00 is supplied as n0 x n0 dense Iv (only modified on a local scaled copy).
// Q11 is supplied as diagonal q11_d[n1] + off-diagonal CSR (q11_ptr, q11_idx, q11_val).
// T is supplied as CSC (n1 x n0): t_ptr[n0+1], t_idx, t_val.
// pcg_rtol2 is target ||D1^{-1/2} r_j||^2 per column (e.g. 0x1p-48 ~ 3.5e-15).
inline bool certify_schur_spd(
    int n0, int n1,
    const std::vector<Iv>& Q00,
    const std::vector<int32_t>& t_ptr,
    const std::vector<int32_t>& t_idx,
    const std::vector<Iv>& t_val,
    const std::vector<Iv>& q11_d,
    const std::vector<int32_t>& q11_ptr,
    const std::vector<int32_t>& q11_idx,
    const std::vector<Iv>& q11_val,
    const std::vector<double>& d1_lo,
    double pcg_rtol2, int pcg_maxit,
    double& margin_out, double& err_out, int& total_pcg_it,
    bool* retry_worth = nullptr,
    std::vector<double>* y_store = nullptr,
    const std::vector<Iv>* Q00_alt = nullptr,
    bool* alt_ok = nullptr
) {
    margin_out = -1.0;
    err_out = 0.0;
    total_pcg_it = 0;
    if (retry_worth) *retry_worth = false;
    if (alt_ok) *alt_ok = false;
    if (n0 < 0 || n1 < 0) return false;
    const size_t nn0 = static_cast<size_t>(n0);
    const size_t nn1 = static_cast<size_t>(n1);
    if (Q00.size() != nn0 * nn0) return false;
    if (Q00_alt && Q00_alt->size() != nn0 * nn0) return false;
    if (q11_d.size() != nn1 || d1_lo.size() != nn1) return false;
    if (t_ptr.size() != nn0 + 1 || q11_ptr.size() != nn1 + 1) return false;
    if (t_idx.size() != t_val.size() || q11_idx.size() != q11_val.size()) return false;
    if (t_ptr[0] != 0 || q11_ptr[0] != 0) return false;
    for (int j = 0; j < n0; ++j) {
        if (t_ptr[j + 1] < t_ptr[j]) return false;
    }
    if (static_cast<size_t>(t_ptr[nn0]) != t_val.size()) return false;
    for (size_t p = 0; p < t_idx.size(); ++p) {
        if (t_idx[p] < 0 || t_idx[p] >= n1) return false;
    }
    for (int i = 0; i < n1; ++i) {
        if (q11_ptr[i + 1] < q11_ptr[i]) return false;
    }
    if (static_cast<size_t>(q11_ptr[nn1]) != q11_val.size()) return false;
    for (int i = 0; i < n1; ++i) {
        for (int32_t q = q11_ptr[i]; q < q11_ptr[i + 1]; ++q) {
            if (q11_idx[q] < 0 || q11_idx[q] >= n1 || q11_idx[q] == i) return false;
        }
    }

    for (int i = 0; i < n1; ++i) {
        if (!q11_d[i].valid() || !(q11_d[i].lo > 0.0)) return false;
        if (!iv::is_fin(d1_lo[i]) || !(d1_lo[i] > 0.0)) return false;
    }
    if (n0 == 0) { if (alt_ok && Q00_alt) *alt_ok = true; margin_out = 1.0; return true; }

    // Exact positive scaling s0[j] ~ 1 / sqrt(Q00[j, j]).
    std::vector<double> s0(nn0, 0.0);
    for (int j = 0; j < n0; ++j) {
        const Iv& d = Q00[static_cast<size_t>(j) * nn0 + j];
        if (!d.valid() || !(d.lo > 0.0)) return false;
        double rt = 0.0;
        if (!iv::sqrt_up_checked(d.mid_approx(), rt) || !(rt > 0.0)) return false;
        double sv = 1.0 / rt;
        if (!iv::is_fin(sv) || !(sv > 0.0)) return false;
        s0[j] = sv;
    }

    // A = S0 * Q00 * S0 (certified Iv); optionally A_alt = S0 * Q00_alt * S0 sharing (T, Q11).
    std::vector<Iv> A(nn0 * nn0);
    std::vector<Iv> A_alt;
    if (Q00_alt) A_alt.resize(nn0 * nn0);
    for (int i = 0; i < n0; ++i) {
        double si = s0[i];
        for (int j = 0; j < n0; ++j) {
            const size_t p = static_cast<size_t>(i) * nn0 + j;
            const Iv& q = Q00[p];
            if (!q.valid()) return false;
            A[p] = (q * si) * s0[j];
            if (Q00_alt) {
                const Iv& qa = (*Q00_alt)[p];
                if (!qa.valid()) return false;
                A_alt[p] = (qa * si) * s0[j];
            }
        }
    }

    if (n1 > 0) {
        // Precompute scaled T_s = T * S0 (certified Iv) and midpoint Q11 for untrusted PCG.
        const size_t tnnz = t_val.size();
        std::vector<Iv> ts_val(tnnz);
        std::vector<double> ts_mid(tnnz);
        for (int j = 0; j < n0; ++j) {
            double sj = s0[j];
            for (int32_t p = t_ptr[j]; p < t_ptr[j + 1]; ++p) {
                if (!t_val[p].valid()) return false;
                Iv v = t_val[p] * sj;
                ts_val[p] = v;
                ts_mid[p] = v.mid_approx();
            }
        }
        std::vector<double> md(nn1), inv_md(nn1), inv_d1(nn1);
        for (int i = 0; i < n1; ++i) {
            md[i] = q11_d[i].mid_approx();
            if (!(md[i] > 0x1p-400) || !(md[i] < 0x1p400)) return false;
            if (!(d1_lo[i] > 0x1p-400) || !(d1_lo[i] < 0x1p400)) return false;
            inv_md[i] = 1.0 / md[i];
            // Certified upper bound on 1 / d1_lo[i] under FE_UPWARD.
            inv_d1[i] = iv::div_up(1.0, d1_lo[i]);
            if (!iv::is_fin(inv_md[i]) || !iv::is_fin(inv_d1[i]) || !(inv_d1[i] > 0.0)) return false;
        }
        const size_t qnnz = q11_val.size();
        // Certified midpoint-radius enclosure: |w - mv[p]| <= rv[p] for all w in q11_val[p].
        std::vector<double> mv(qnnz), rv(qnnz);
        for (size_t p = 0; p < qnnz; ++p) {
            const Iv& qv = q11_val[p];
            if (!qv.valid()) return false;
            double m = qv.mid_approx();
            double rad = iv::dmax(iv::sub_up(qv.hi, m), iv::sub_up(m, qv.lo));
            if (!iv::is_fin(m) || !iv::is_fin(rad) || !(rad >= 0.0)) return false;
            mv[p] = m;
            rv[p] = rad;
        }

        // Batched (BLK = 16) untrusted Jacobi-PCG (hint_fast.cpp) + certified FE_UPWARD residual.
        constexpr int BLK = 16;
        const size_t nblk = (nn0 + BLK - 1) / BLK;
        const size_t bstride = nn1 * BLK;
        const bool fit_warm = (y_store != nullptr && nblk <= 8000000ULL / bstride);
        const size_t y_need = fit_warm ? (nblk * bstride) : 0;
        const bool use_warm = (fit_warm && y_store->size() == y_need);
        const bool save_warm = (fit_warm && retry_worth != nullptr);
        if (save_warm && !use_warm) y_store->assign(y_need, 0.0);

        std::vector<double> y(bstride), r(bstride), pv(bstride), ap(bstride);
        std::vector<Iv> rhs_iv(bstride, Iv(0.0, 0.0));
        std::vector<Iv> MY(nn0 * nn0, Iv(0.0, 0.0));
        double yn2_up = 0.0, rn2_up = 0.0;

        for (int j0 = 0; j0 < n0; j0 += BLK) {
            const int nb = (j0 + BLK <= n0) ? BLK : (n0 - j0);
            const size_t boff = static_cast<size_t>(j0 / BLK) * bstride;
            uint8_t act[BLK] = {};
            bool any_act = false;
            for (int c = 0; c < nb; ++c) {
                int j = j0 + c;
                if (t_ptr[j] < t_ptr[j + 1]) { act[c] = 1; any_act = true; }
            }
            if (!any_act) continue;

            if (use_warm) {
                std::memcpy(y.data(), y_store->data() + boff, bstride * sizeof(double));
                for (int i = 0; i < n1; ++i) {
                    double mdi = md[i];
                    size_t base = static_cast<size_t>(i) * BLK;
                    for (int c = nb; c < BLK; ++c) y[base + c] = 0.0;
                    double s_[BLK];
                    for (int c = 0; c < BLK; ++c) s_[c] = mdi * y[base + c];
                    const int32_t q0 = q11_ptr[i], q1 = q11_ptr[i + 1];
                    for (int32_t q = q0; q < q1; ++q) {
                        double w = mv[q];
                        const double* yk = y.data() + static_cast<size_t>(q11_idx[q]) * BLK;
                        for (int c = 0; c < BLK; ++c) s_[c] += w * yk[c];
                    }
                    for (int c = 0; c < BLK; ++c) r[base + c] = -s_[c];
                }
            } else {
                for (size_t idx = 0; idx < bstride; ++idx) { y[idx] = 0.0; r[idx] = 0.0; }
            }
            for (int c = 0; c < nb; ++c) {
                if (!act[c]) continue;
                int j = j0 + c;
                for (int32_t p = t_ptr[j]; p < t_ptr[j + 1]; ++p)
                    r[static_cast<size_t>(t_idx[p]) * BLK + c] += ts_mid[p];
            }
            total_pcg_it += hint_pcg_blk16(
                n1, md.data(), inv_md.data(), inv_d1.data(),
                q11_ptr.data(), q11_idx.data(), mv.data(),
                y.data(), r.data(), pv.data(), ap.data(),
                act, pcg_rtol2, pcg_maxit);
            if (!iv::check_fenv_clean()) return false;

            // Certified residual r_j = Q11 * y_j - t_j (exact y_j, FE_UPWARD midpoint-radius).
            // For each entry w in [lo, hi], |w - mv| <= rv, so with -l <= acc0 + sum mv*y <= h
            // and rad >= sum rv*|y|, we have |r_{i,j}| <= max(|h|, |l|) + rad.
            for (int i = 0; i < n1; ++i) {
                size_t base = static_cast<size_t>(i) * BLK;
                for (int c = 0; c < nb; ++c) {
                    if (!iv::is_fin(y[base + c])) return false;
                }
                for (int c = nb; c < BLK; ++c) y[base + c] = 0.0;
            }
            if (save_warm) {
                std::memcpy(y_store->data() + boff, y.data(), bstride * sizeof(double));
            }
            for (int c = 0; c < nb; ++c) {
                int j = j0 + c;
                for (int32_t p = t_ptr[j]; p < t_ptr[j + 1]; ++p)
                    rhs_iv[static_cast<size_t>(t_idx[p]) * BLK + c] += ts_val[p];
            }
            const double* y_d = y.data();
            for (int i = 0; i < n1; ++i) {
                size_t base = static_cast<size_t>(i) * BLK;
                const Iv& qd = q11_d[i];
                const int32_t q0 = q11_ptr[i], q1 = q11_ptr[i + 1];
                const double d1i = d1_lo[i], id1i = inv_d1[i];
                for (int c0 = 0; c0 < nb; c0 += 4) {
                    const int nc = (c0 + 4 <= nb) ? 4 : (nb - c0);
                    Iv a0 = qd * y_d[base + c0 + 0] - rhs_iv[base + c0 + 0];
                    Iv a1 = qd * y_d[base + c0 + 1] - rhs_iv[base + c0 + 1];
                    Iv a2 = qd * y_d[base + c0 + 2] - rhs_iv[base + c0 + 2];
                    Iv a3 = qd * y_d[base + c0 + 3] - rhs_iv[base + c0 + 3];
                    double h0 = a0.hi, h1 = a1.hi, h2 = a2.hi, h3 = a3.hi;
                    double l0 = -a0.lo, l1 = -a1.lo, l2 = -a2.lo, l3 = -a3.lo;
                    double r0 = 0.0, r1 = 0.0, r2 = 0.0, r3 = 0.0;
                    for (int32_t q = q0; q < q1; ++q) {
                        const double w = mv[q], nw = -w, wr = rv[q];
                        const double* yk = y_d + static_cast<size_t>(q11_idx[q]) * BLK + c0;
                        const double v0 = yk[0], v1 = yk[1], v2 = yk[2], v3 = yk[3];
                        h0 = iv::add_up(h0, iv::mul_up(w, v0));
                        l0 = iv::add_up(l0, iv::mul_up(nw, v0));
                        r0 = iv::add_up(r0, iv::mul_up(wr, iv::dabs(v0)));
                        h1 = iv::add_up(h1, iv::mul_up(w, v1));
                        l1 = iv::add_up(l1, iv::mul_up(nw, v1));
                        r1 = iv::add_up(r1, iv::mul_up(wr, iv::dabs(v1)));
                        h2 = iv::add_up(h2, iv::mul_up(w, v2));
                        l2 = iv::add_up(l2, iv::mul_up(nw, v2));
                        r2 = iv::add_up(r2, iv::mul_up(wr, iv::dabs(v2)));
                        h3 = iv::add_up(h3, iv::mul_up(w, v3));
                        l3 = iv::add_up(l3, iv::mul_up(nw, v3));
                        r3 = iv::add_up(r3, iv::mul_up(wr, iv::dabs(v3)));
                    }
                    const double hs[4] = {h0, h1, h2, h3};
                    const double ls[4] = {l0, l1, l2, l3};
                    const double rs[4] = {r0, r1, r2, r3};
                    for (int t = 0; t < nc; ++t) {
                        if (!iv::is_fin(hs[t]) || !iv::is_fin(ls[t]) || !iv::is_fin(rs[t]) ||
                            !(-ls[t] <= hs[t]) || !(rs[t] >= 0.0)) return false;
                        double rm = iv::add_up(iv::dmax(iv::dabs(hs[t]), iv::dabs(ls[t])), rs[t]);
                        double rm2 = iv::mul_up(rm, rm);
                        rn2_up = iv::add_up(rn2_up, iv::mul_up(rm2, id1i));
                        double yi = y_d[base + c0 + t];
                        double yi2 = iv::mul_up(yi, yi);
                        yn2_up = iv::add_up(yn2_up, iv::mul_up(d1i, yi2));
                    }
                }
            }
            for (int c = 0; c < nb; ++c) {
                int j = j0 + c;
                for (int32_t p = t_ptr[j]; p < t_ptr[j + 1]; ++p)
                    rhs_iv[static_cast<size_t>(t_idx[p]) * BLK + c] = Iv(0.0, 0.0);
            }
            if (!iv::is_fin(yn2_up) || !iv::is_fin(rn2_up)) return false;

            // Certified MY += 0.5 * (Y^T T_s + T_s^T Y) for rows j0..j0+nb-1 of Y^T T_s.
            for (int k = 0; k < n0; ++k) {
                const int32_t kp0 = t_ptr[k], kp1 = t_ptr[k + 1];
                if (kp0 == kp1) continue;
                Iv u[BLK];
                for (int32_t p = kp0; p < kp1; ++p) {
                    const Iv& tv = ts_val[p];
                    const double* yi = y.data() + static_cast<size_t>(t_idx[p]) * BLK;
                    for (int c = 0; c < nb; ++c) {
                        double v = yi[c];
                        if (v != 0.0) u[c] += tv * v;
                    }
                }
                for (int c = 0; c < nb; ++c) {
                    int j = j0 + c;
                    if (k == j) {
                        MY[static_cast<size_t>(j) * nn0 + j] += u[c];
                    } else {
                        Iv hu = u[c] * 0.5;
                        MY[static_cast<size_t>(j) * nn0 + k] += hu;
                        MY[static_cast<size_t>(k) * nn0 + j] += hu;
                    }
                }
            }
        }

        // Gershgorin upper bound mu_Y >= max(0, lambda_max(MY)), and A -= MY.
        double mu_y = 0.0;
        for (int i = 0; i < n0; ++i) {
            const Iv& mii = MY[static_cast<size_t>(i) * nn0 + i];
            if (!mii.valid()) return false;
            double row_up = mii.hi;
            for (int j = 0; j < n0; ++j) {
                const Iv& mij = MY[static_cast<size_t>(i) * nn0 + j];
                if (!mij.valid()) return false;
                if (j != i) row_up = iv::add_up(row_up, mij.mag());
                A[static_cast<size_t>(i) * nn0 + j] -= mij;
                if (Q00_alt) A_alt[static_cast<size_t>(i) * nn0 + j] -= mij;
            }
            if (!iv::is_fin(row_up)) return false;
            if (row_up > mu_y) mu_y = row_up;
        }

        double yn_up = 0.0, rn_up = 0.0, smu_up = 0.0;
        if (!iv::sqrt_up_checked(yn2_up, yn_up)) return false;
        if (!iv::sqrt_up_checked(rn2_up, rn_up)) return false;
        if (!iv::sqrt_up_checked(mu_y, smu_up)) return false;
        // For ||x||=1, a = ||D1^{1/2} Y x|| satisfies a^2 <= x^T MY x + a*rn <= mu_y + a*rn,
        // hence a <= sqrt(mu_y) + rn; take the tighter of this and the Frobenius bound yn_up.
        double yn_eff = iv::dmin(yn_up, iv::add_up(smu_up, rn_up));
        double err_up = iv::add_up(iv::mul_up(yn_eff, rn_up), rn2_up);
        if (!iv::is_fin(err_up) || err_up < 0.0) return false;
        err_out = err_up;
        for (int j = 0; j < n0; ++j) {
            A[static_cast<size_t>(j) * nn0 + j] -= Iv(err_up, err_up);
            if (Q00_alt) A_alt[static_cast<size_t>(j) * nn0 + j] -= Iv(err_up, err_up);
        }
    }

    if (Q00_alt) {
        double ma = 0.0, ta = 0.0;
        if (certify_dense_spd(n0, A_alt, ma, ta)) {
            if (alt_ok) *alt_ok = true;
            margin_out = ma;
            return true;
        }
    }
    double tau_used = 0.0;
    if (certify_dense_spd(n0, A, margin_out, tau_used)) return true;
    if (retry_worth && n1 > 0 && err_out > 0x1p-30) {
        // Untrusted heuristic: only retry tighter PCG if mid(A + 2*err*I) + 2^-16*I looks SPD.
        double lift = 2.0 * err_out + 0x1p-16;
        if (iv::is_fin(lift) && lift < 0x1p100) {
            std::vector<double> M0(nn0 * nn0, 0.0), L(nn0 * nn0, 0.0);
            for (int i = 0; i < n0; ++i) {
                for (int j = 0; j <= i; ++j)
                    M0[static_cast<size_t>(i) * nn0 + j] = A[static_cast<size_t>(i) * nn0 + j].mid_approx();
            }
            bool ok = hint_chol_lower(n0, M0.data(), -lift, L.data());
            if (!iv::check_fenv_clean()) return false;
            *retry_worth = ok;
        }
    }
    return false;
}

// Certified charge-space M-matrix Barta check:
// Given a symmetric block matrix with m blocks, where block c has diagonal >= dg_lo[c]
// and off-diagonal block (c, c') has operator norm <= a_val[p] (a_val[p] >= 0, symmetric CSR),
// and an untrusted positive vector v[c] > 0, proves the full block matrix >= diag(d_lo[c] * I_c)
// with d_lo[c] = (dg_lo[c] * v[c] - sum_{c'} a_{c,c'} * v[c']) / v[c] > 0 (by AM-GM:
//   2 ||B_{cc'}|| ||x_c|| ||x_{c'}|| <= ||B_{cc'}|| ( (v_{c'}/v_c) ||x_c||^2 + (v_c/v_{c'}) ||x_{c'}||^2 )).
inline bool certify_barta(
    int m,
    const std::vector<double>& dg_lo,
    const std::vector<int32_t>& a_ptr,
    const std::vector<int32_t>& a_idx,
    const std::vector<double>& a_hi,
    const std::vector<double>& v,
    std::vector<double>& d_lo_out
) {
    if (m < 0) return false;
    const size_t mm = static_cast<size_t>(m);
    if (dg_lo.size() != mm || v.size() != mm || a_ptr.size() != mm + 1) return false;
    if (a_idx.size() != a_hi.size() || a_ptr[0] != 0) return false;
    for (int i = 0; i < m; ++i) {
        if (a_ptr[i + 1] < a_ptr[i]) return false;
    }
    if (static_cast<size_t>(a_ptr[mm]) != a_hi.size()) return false;
    for (int i = 0; i < m; ++i) {
        for (int32_t p = a_ptr[i]; p < a_ptr[i + 1]; ++p) {
            if (a_idx[p] < 0 || a_idx[p] >= m || a_idx[p] == i) return false;
        }
    }
    d_lo_out.assign(mm, 0.0);
    for (int i = 0; i < m; ++i) {
        if (!iv::is_fin(v[i]) || !(v[i] > 0x1p-400) || !(v[i] < 0x1p400)) return false;
        if (!iv::is_fin(dg_lo[i]) || !(dg_lo[i] > 0.0) || !(dg_lo[i] < 0x1p400)) return false;
    }
    for (int i = 0; i < m; ++i) {
        double off_up = 0.0;
        for (int32_t p = a_ptr[i]; p < a_ptr[i + 1]; ++p) {
            double w = a_hi[p];
            if (!iv::is_fin(w) || w < 0.0 || !(w < 0x1p400)) return false;
            off_up = iv::add_up(off_up, iv::mul_up(w, v[a_idx[p]]));
            if (!iv::is_fin(off_up) || !(off_up < 0x1p600)) return false;
        }
        double sub = iv::div_up(off_up, v[i]);
        double dl = iv::sub_dn(dg_lo[i], sub);
        if (!iv::is_fin(dl) || !(dl > 0.0)) return false;
        d_lo_out[i] = dl;
    }
    return true;
}

} // namespace cert

#endif
