#!/usr/bin/env python3
"""Exact rational / upward-rounded dyadic verifier for PC-90643 (Toom's NEC rule).

Uses only the Python 3 standard library. No floating-point arithmetic is used in
any verification decision (floats appear only when formatting human-readable
summary decimals after every exact check has been performed).

Every nonnegative quantity in the span-resolved majorant operator is stored as a
nonnegative integer k representing the exact dyadic rational k / 2^B (default
B = 128). Every arithmetic operation rounds strictly toward +infinity (or is
exact):
  - addition: exact integer addition;
  - multiplication: ceil(x * y / 2^B) = (x * y + (2^B - 1)) >> B;
  - conversion from a nonnegative Fraction f = u/v (v > 0):
        ceil(u * 2^B / v) = (u * 2^B + v - 1) // v.
All expressions involving subtraction or division (1 - u, the generating-function
denominator, 1 - y, 1 - rho^3, the geometric-series tails, and the final strict
inequalities against the candidate rational certificate) are evaluated in exact
fractions.Fraction arithmetic. Because every step of the operator is monotone
nondecreasing in its nonnegative inputs (and the two denominators 1 - u and
denom are strictly decreasing in the upper bounds u, w_r, w_rp1), a passing run
rigorously certifies that the exact operator maps the certificate strictly below
itself in every coordinate.
"""

from fractions import Fraction
import json
import os
import sys
import time


class DyadicCtx:
    """Upward-rounded nonnegative dyadic rationals k / 2^B."""

    def __init__(self, bits: int = 128):
        if bits < 32:
            raise ValueError("bits must be >= 32")
        self.bits = bits
        self.one = 1 << bits
        self.mask = self.one - 1

    def from_frac_up(self, f: Fraction) -> int:
        if f < 0:
            raise ValueError(f"Expected nonnegative Fraction, got {f}")
        num = f.numerator << self.bits
        den = f.denominator  # always > 0 in Fraction
        return (num + den - 1) // den

    def to_frac(self, k: int) -> Fraction:
        return Fraction(k, self.one)

    def mul_up(self, x: int, y: int) -> int:
        if x < 0 or y < 0:
            raise ValueError("Expected nonnegative dyadic integers")
        return (x * y + self.mask) >> self.bits

    def shift_div_up(self, x: int) -> int:
        """Return ceil(x / 2^B) for an exact integer x >= 0 (representing x / 2^(2B))."""
        if x < 0:
            raise ValueError("Expected nonnegative integer")
        return (x + self.mask) >> self.bits


class SpanMaj:
    """Majorant (a, r) on Z with explicit window [-M, M] and remainder bound r.

    Represents the set of nonnegative sequences f: Z -> [0, inf) satisfying
        f(m) <= a[m + M] + rem(m)   for all m in Z
    (with a[m + M] := 0 for |m| > M), for some rem: Z -> [0, inf) with
        sum_{m in Z} rem(m) <= r.
    All entries of a and r are nonnegative integers interpreted via ctx (k / 2^B).
    """

    __slots__ = ("ctx", "M", "a", "r")

    def __init__(self, ctx: DyadicCtx, M: int, a=None, r: int = 0):
        self.ctx = ctx
        self.M = M
        self.a = [0] * (2 * M + 1) if a is None else a
        self.r = r

    def copy(self) -> "SpanMaj":
        return SpanMaj(self.ctx, self.M, list(self.a), self.r)

    def total(self) -> int:
        return sum(self.a) + self.r

    def add(self, other: "SpanMaj") -> "SpanMaj":
        return SpanMaj(
            self.ctx,
            self.M,
            [x + y for x, y in zip(self.a, other.a)],
            self.r + other.r,
        )

    def scale_int(self, c: int) -> "SpanMaj":
        if c < 0:
            raise ValueError("Negative integer scale")
        return SpanMaj(self.ctx, self.M, [x * c for x in self.a], self.r * c)

    def scale(self, c: int) -> "SpanMaj":
        """Multiply by dyadic rational c / 2^B, rounding up."""
        mul_up = self.ctx.mul_up
        return SpanMaj(
            self.ctx,
            self.M,
            [mul_up(x, c) for x in self.a],
            mul_up(self.r, c),
        )

    def shift(self, s: int) -> "SpanMaj":
        """Majorant for g(m) = f(m - s) (adds s to the index)."""
        M = self.M
        n = 2 * M + 1
        out = [0] * n
        r = self.r
        for i, v in enumerate(self.a):
            if v == 0:
                continue
            j = i + s
            if 0 <= j < n:
                out[j] = v
            else:
                r += v
        return SpanMaj(self.ctx, M, out, r)

    def restrict_ge(self, m0: int) -> "SpanMaj":
        """Majorant for g(m) = f(m) * 1_{m >= m0}."""
        M = self.M
        out = [v if (i - M) >= m0 else 0 for i, v in enumerate(self.a)]
        return SpanMaj(self.ctx, M, out, self.r)

    def shift_restrict_ge(self, s: int, m0: int) -> "SpanMaj":
        """Majorant for g(m) = f(m - s) * 1_{m >= m0}.

        Restricting first to original index m' = m - s >= m0 - s discards
        entries with m' + s < m0 before shifting, avoiding spurious overflow
        into the remainder.
        """
        return self.restrict_ge(m0 - s).shift(s)

    def conv(self, other: "SpanMaj") -> "SpanMaj":
        """Majorant for the discrete convolution (f * g)(m) = sum_k f(k) g(m - k)."""
        M = self.M
        n = 2 * M + 1
        # Accumulate exact integer products (scaled by 2^(2B)), then round up once.
        raw = [0] * (4 * M + 1)
        aa = self.a
        bb = other.a
        for i, x in enumerate(aa):
            if x == 0:
                continue
            for j, y in enumerate(bb):
                if y:
                    raw[i + j] += x * y
        div_up = self.ctx.shift_div_up
        out = [div_up(raw[k]) for k in range(M, 3 * M + 1)]
        overflow_raw = sum(raw[:M]) + sum(raw[3 * M + 1 :])
        sa = sum(aa)
        sb = sum(bb)
        rem_raw = overflow_raw + sa * other.r + self.r * sb + self.r * other.r
        return SpanMaj(self.ctx, M, out, div_up(rem_raw))

    def geom(self, K: int):
        """Majorant for sum_{k >= 0} f^{*k}, provided total(self) < 1."""
        ctx = self.ctx
        t_frac = ctx.to_frac(self.total())
        if t_frac >= 1:
            return None, t_frac
        M = self.M
        one = SpanMaj(ctx, M)
        one.a[M] = ctx.one
        acc = one.copy()
        cur = one
        for _ in range(K):
            cur = cur.conv(self)
            acc = acc.add(cur)
        # sum_{k > K} ||f||_1^k = ||f^{*K}||_1 * ||f||_1 / (1 - ||f||_1)
        # <= cur.total() * t_frac / (1 - t_frac), since t -> t/(1-t) increases on [0, 1).
        tail_frac = ctx.to_frac(cur.total()) * t_frac / (1 - t_frac)
        acc.r += ctx.from_frac_up(tail_frac)
        return acc, t_frac


def verify_certificate(name: str, cert: dict, bits: int = 128) -> bool:
    t_start = time.monotonic()
    ctx = DyadicCtx(bits)

    def req_int(val, label: str) -> int:
        if type(val) is not int:
            raise ValueError(f"{label} must be an exact JSON integer, got {val!r}")
        return val

    p_pair = cert["p"]
    q_pair = cert["q"]
    rho_pair = cert["rho"]
    if not (isinstance(p_pair, list) and len(p_pair) == 2
            and isinstance(q_pair, list) and len(q_pair) == 2
            and isinstance(rho_pair, list) and len(rho_pair) == 2):
        print("  FAIL: p, q, rho must be [numerator, denominator] lists")
        return False
    p_num, p_den = req_int(p_pair[0], "p[0]"), req_int(p_pair[1], "p[1]")
    q_num, q_den = req_int(q_pair[0], "q[0]"), req_int(q_pair[1], "q[1]")
    r_num_p, r_den_p = req_int(rho_pair[0], "rho[0]"), req_int(rho_pair[1], "rho[1]")
    if p_den <= 0 or q_den <= 0 or r_den_p <= 0:
        print("  FAIL: nonpositive denominator in p, q, or rho")
        return False
    p = Fraction(p_num, p_den)
    q = Fraction(q_num, q_den)
    rho = Fraction(r_num_p, r_den_p)
    M = req_int(cert["M"], "M")
    T0 = req_int(cert["T0"], "T0")
    T1 = req_int(cert["T1"], "T1")
    K_geom = req_int(cert["K_geom"], "K_geom")
    denom_pow10 = req_int(cert["denom_pow10"], "denom_pow10")
    if denom_pow10 < 0:
        print("  FAIL: denom_pow10 must be >= 0")
        return False
    denom_scale = 10 ** denom_pow10

    A1_star = Fraction(req_int(cert["A1_num"], "A1_num"), denom_scale)
    a_star = [Fraction(req_int(v, f"a_num[{i}]"), denom_scale) for i, v in enumerate(cert["a_num"])]
    r_star = Fraction(req_int(cert["r_num"], "r_num"), denom_scale)

    print(f"=== Certificate: {name} (p = {p}, q = {q}, rho = {rho}, M = {M}, T0 = {T0}, T1 = {T1}, K_geom = {K_geom}, B = {bits}) ===")

    # 0. Parameter and base-case (N = 0) checks in exact rational arithmetic.
    if not (0 < p < 1 and 0 < q < rho < 1):
        print("  FAIL: invalid (p, q, rho) domain")
        return False
    if not (M >= 1 and 1 <= T0 <= T1 and K_geom >= 1 and len(a_star) == M):
        print("  FAIL: invalid integer parameters or certificate length")
        return False
    if not (p <= A1_star < 1 and all(v >= 0 for v in a_star) and r_star >= 0):
        print("  FAIL: base case N = 0 or nonnegativity failed")
        return False

    z = q ** 3
    q_d = ctx.from_frac_up(q)
    q2_d = ctx.from_frac_up(q * q)

    # Convert candidate A1* upward to a dyadic rational.
    A1 = ctx.from_frac_up(A1_star)

    # 1. Symmetrization: build full A2 from (a_star, r_star) (supported on m >= 1).
    #    Use exact Fraction for (a_star, r_star) -> A2 and f_adj, then round up.
    A2 = SpanMaj(ctx, M)
    a0_frac = z * r_star
    for m in range(1, M + 1):
        vm = a_star[m - 1]
        A2.a[M + m] = ctx.from_frac_up(vm)
        A2.a[M - m] = ctx.from_frac_up(vm * (z ** (2 * m)))
        a0_frac += vm * (z ** m)
    A2.a[M] = ctx.from_frac_up(a0_frac)
    A2.r = ctx.from_frac_up((1 + z * z) * r_star)

    fa_frac = (a_star[0] + r_star) / 2  # upper bound on z^{-1} * f_adj
    f_adj_frac = z * fa_frac
    fa_d = ctx.from_frac_up(fa_frac)

    # 2. Fork, B2, and branch majorants.
    Phi = SpanMaj(ctx, M)
    Phi.a[M + 1] = ctx.from_frac_up(Fraction(2, 1) / z)
    Phi.a[M] = ctx.from_frac_up(Fraction(2, 1))
    Phi.a[M - 1] = ctx.from_frac_up(2 * z)

    B2 = A2.copy()
    B2.a[M] += A1

    U = Phi.conv(B2)
    G, u_frac = U.geom(K_geom)
    if G is None:
        print(f"  FAIL: ||U||_1 upper bound {float(u_frac):.6f} >= 1")
        return False
    Gm1 = U.conv(G)

    wc_frac = 2 * A1_star / z
    wc_d = ctx.from_frac_up(wc_frac)
    Wc = SpanMaj(ctx, M)
    Wc.a[M + 1] = wc_d

    Wrd = Wc.conv(Gm1)
    Wr = Wc.add(Wrd)

    C0 = A2.copy()
    C0.a[M] += ctx.from_frac_up(4 * f_adj_frac + 4 * A1_star * A1_star)
    Wrp = C0.conv(Phi).conv(G)
    Wd = Wrd.add(Wrp)

    # 3. Two-stage rigorous tail bound K_tail >= sum_{T > T0} p_T * pf_T^2.
    wr_frac = ctx.to_frac(Wr.total())
    wrp_frac = ctx.to_frac(Wrp.total())
    y = q / rho  # exact, in (0, 1)
    denom = (1 - y) ** 2 - wr_frac * y - wrp_frac * y * (2 - y)
    if denom <= 0:
        print(f"  FAIL: generating-function denominator at 1/rho is <= 0 ({float(denom):.6e})")
        return False
    P_rho = Fraction(1, 1) / denom
    Pf_rho = (1 + (wr_frac + wrp_frac) * y * P_rho) / (1 - y)

    # Scalar recurrence for 1 <= t <= T1 using upward-rounded dyadic integers.
    wr_d = Wr.total()
    wrp_d = Wrp.total()
    wsum_d = wr_d + wrp_d
    ps = [0] * (T1 + 1)
    pfs = [0] * (T1 + 1)
    ps[0] = ctx.one
    pfs[0] = ctx.one
    s1 = 0
    sr = 0
    q_pow = Fraction(1, 1)
    for t in range(1, T1 + 1):
        q_pow *= q
        s1 = ctx.mul_up(q_d, ps[t - 1] + s1)
        sr = s1 + ctx.mul_up(q_d, sr)
        ps[t] = (
            ctx.from_frac_up((t + 1) * q_pow)
            + ctx.mul_up(wr_d, sr)
            + ctx.mul_up(wrp_d, sr + s1)
        )
        pfs[t] = ctx.from_frac_up(q_pow) + ctx.mul_up(wsum_d, s1)

    kt_mid = 0
    for t in range(T0 + 1, T1 + 1):
        kt_mid += ctx.mul_up(ps[t], ctx.mul_up(pfs[t], pfs[t]))
    kt_far_frac = P_rho * Pf_rho * Pf_rho * (rho ** (3 * (T1 + 1))) / (1 - rho ** 3)
    Kt_d = kt_mid + ctx.from_frac_up(kt_far_frac)

    # 4. Positive span-resolved pole-trajectory recurrences for 0 <= t <= T0.
    P0 = [None] * (T0 + 1)
    PC = [None] * (T0 + 1)
    PD = [None] * (T0 + 1)
    Pa = [None] * (T0 + 1)
    f0 = [None] * (T0 + 1)
    fC = [None] * (T0 + 1)
    fD = [None] * (T0 + 1)
    fad = [None] * (T0 + 1)

    P0[0] = SpanMaj(ctx, M); P0[0].a[M] = ctx.one
    PC[0] = SpanMaj(ctx, M)
    PD[0] = SpanMaj(ctx, M)
    Pa[0] = P0[0].copy()
    f0[0] = SpanMaj(ctx, M); f0[0].a[M] = ctx.one
    fC[0] = SpanMaj(ctx, M)
    fD[0] = SpanMaj(ctx, M)
    fad[0] = f0[0].copy()

    S1_0c = SpanMaj(ctx, M); Sr_0c = SpanMaj(ctx, M)
    S1_d = SpanMaj(ctx, M);  Sr_d = SpanMaj(ctx, M)
    S1_a = SpanMaj(ctx, M);  Sr_a = SpanMaj(ctx, M)

    q_pow = Fraction(1, 1)
    for t in range(1, T0 + 1):
        q_pow *= q
        S1_0c = P0[t - 1].add(PC[t - 1]).add(S1_0c).scale(q_d)
        Sr_0c = S1_0c.add(Sr_0c.scale(q_d))
        S1_d = PD[t - 1].add(S1_d).scale(q_d)
        Sr_d = S1_d.add(Sr_d.scale(q_d))
        S1_a = Pa[t - 1].add(S1_a).scale(q_d)
        Sr_a = S1_a.add(Sr_a.scale(q_d))

        P0[t] = SpanMaj(ctx, M); P0[t].a[M] = ctx.from_frac_up((t + 1) * q_pow)
        f0[t] = SpanMaj(ctx, M); f0[t].a[M] = ctx.from_frac_up(q_pow)
        PC[t] = Sr_0c.scale(wc_d).shift(1)
        fC[t] = S1_0c.scale(wc_d).shift(1)
        PD[t] = (
            Sr_d.scale(wc_d).shift(1)
            .add(Wrd.conv(Sr_a))
            .add(Wrp.conv(Sr_a.add(S1_a)))
        )
        fD[t] = S1_d.scale(wc_d).shift(1).add(Wd.conv(S1_a))
        Pa[t] = P0[t].add(PC[t]).add(PD[t])
        fad[t] = f0[t].add(fC[t]).add(fD[t])

    # 5. Three-pole spine majorants A3a (general d), A3ap_P and A3ap_f (d >= 1).
    Fe = SpanMaj(ctx, M)
    Fe.a[M + 1] = ctx.from_frac_up(Fraction(1, 1) / z)
    Fe.a[M] = ctx.one
    T3c = Wc.conv(B2).conv(Fe).conv(B2).scale_int(2)

    A3a = SpanMaj(ctx, M)
    A3ap_P = SpanMaj(ctx, M)
    A3ap_f = SpanMaj(ctx, M)

    for t in range(1, T0 + 1):
        fD2 = fD[t].conv(fD[t])
        f23 = fC[t].conv(fC[t]).add(f0[t].add(fC[t]).conv(fD[t]).scale_int(2)).add(fD2)
        fall = fad[t].conv(fad[t])
        fD_fa = fD[t].conv(fad[t])

        if t == 1:
            # At T = 1, v_2 + e_2 = v_3 + e_3, so B_2 = B_3 and a 3-cycle is impossible.
            c3_P = SpanMaj(ctx, M)
            c3_f = SpanMaj(ctx, M)
        else:
            c3_P = Pa[t - 1].conv(fad[t - 1]).conv(fad[t]).scale(q2_d).conv(T3c)
            c3_f = fad[t - 1].conv(fad[t - 1]).conv(fad[t]).scale(q2_d).conv(T3c)

        tot_gen = (
            Pa[t].conv(f23).conv(B2)
            .add(Pa[t].conv(fall).conv(A2).scale_int(2))
            .add(c3_P)
        )
        A3a = A3a.add(tot_gen.shift(-(t + 1)))

        for is_P, x0, xc, xd, xa, c3 in (
            (True, P0[t], PC[t], PD[t], Pa[t], c3_P),
            (False, f0[t], fC[t], fD[t], fad[t], c3_f),
        ):
            xcd = xc.add(xd)
            k123 = xcd.conv(f23).add(x0.conv(fD2))
            k12 = xcd.conv(fall).add(x0.conv(fD_fa))
            tot_pos = (
                k123.scale(A1)
                .add(xa.conv(f23).conv(A2))
                .add(k12.conv(A2).scale_int(2))
                .add(c3)
            )
            if is_P:
                A3ap_P = A3ap_P.add(tot_pos.shift_restrict_ge(-(t + 1), 1))
            else:
                A3ap_f = A3ap_f.add(tot_pos.shift_restrict_ge(-(t + 1), 1))

    # Tail T > T0: add K_tail * (A1 + 3 * ||A2||_1 + ||T3c||_1) to remainders.
    tail_mult = A1 + 3 * A2.total() + T3c.total()
    spine_tail = ctx.mul_up(Kt_d, tail_mult)
    A3a.r += spine_tail
    A3ap_P.r += spine_tail
    A3ap_f.r += spine_tail

    # 6. Two-pole recursion (Cases 2a, 2b-i, 2b-ii, 2b-iii) for k = w_1 >= 1.
    A3af = A3a.copy()
    A3af.a[M] += 2 * fa_d

    U2ar = Wr.conv(B2)
    U2arp = Wrp.conv(B2)
    U2br = Wr.conv(A3af).add(Wr.conv(B2).scale(wc_d))
    U2brp = Wrp.conv(A3af).add(A2.add(Wrp.conv(B2)).scale(wc_d))

    nA2p = SpanMaj(ctx, M)
    z_pow = Fraction(1, 1)
    for t in range(1, M + 1):
        z_pow *= z
        zt_d = ctx.from_frac_up(z_pow)
        t_zt_d = ctx.from_frac_up(t * z_pow)
        tp1_zt_d = ctx.from_frac_up((t + 1) * z_pow)

        term_2a = U2ar.scale(t_zt_d).add(U2arp.scale(tp1_zt_d)).shift_restrict_ge(-t, 1)
        term_2b_other = U2br.scale(t_zt_d).add(U2brp.scale(tp1_zt_d)).shift_restrict_ge(-(t - 1), 1)
        term_2b_i = A3ap_P.scale(zt_d).add(A3ap_f.scale(t_zt_d)).shift_restrict_ge(-(t - 1), 1)
        nA2p = nA2p.add(term_2a).add(term_2b_other).add(term_2b_i)

    # Tail t >= M + 1: every explicit entry in [-M, M] shifts to <= 0 and drops;
    # only the remainders contribute.
    m0 = M + 1
    s1_tail = (z ** m0) / (1 - z)
    sr_tail = (z ** m0) * (m0 - (m0 - 1) * z) / ((1 - z) ** 2)
    srp_tail = sr_tail + s1_tail
    s1_td = ctx.from_frac_up(s1_tail)
    sr_td = ctx.from_frac_up(sr_tail)
    srp_td = ctx.from_frac_up(srp_tail)
    nA2p.r += (
        ctx.mul_up(sr_td, U2ar.r + U2br.r)
        + ctx.mul_up(srp_td, U2arp.r + U2brp.r)
        + ctx.mul_up(s1_td, A3ap_P.r)
        + ctx.mul_up(sr_td, A3ap_f.r)
    )

    # 7. One-pole recursion (exact Fraction).
    nA1_frac = p + (1 - p) * (3 * A1_star * A1_star + 3 * f_adj_frac)

    # 8. Exact rational verification of strict supersolution inequalities.
    ok = True
    if any(nA2p.a[i] != 0 for i in range(M + 1)):
        print("  FAIL: nA2p has nonzero entry at index <= 0")
        ok = False

    slack_A1 = A1_star - nA1_frac
    if slack_A1 <= 0:
        print(f"  FAIL: A1 slack <= 0 ({float(slack_A1):.6e})")
        ok = False

    min_abs_slack = slack_A1
    min_abs_label = "A1"
    min_rel_slack = slack_A1 / A1_star
    min_rel_label = "A1"

    for m in range(1, M + 1):
        out_m = ctx.to_frac(nA2p.a[M + m])
        sl = a_star[m - 1] - out_m
        if sl <= 0:
            print(f"  FAIL: a[{m}] slack <= 0 ({float(sl):.6e})")
            ok = False
        else:
            if sl < min_abs_slack:
                min_abs_slack = sl
                min_abs_label = f"a[{m}]"
            rel = sl / a_star[m - 1]
            if rel < min_rel_slack:
                min_rel_slack = rel
                min_rel_label = f"a[{m}]"

    out_r = ctx.to_frac(nA2p.r)
    slack_r = r_star - out_r
    if slack_r <= 0:
        print(f"  FAIL: r slack <= 0 ({float(slack_r):.6e})")
        ok = False
    else:
        if slack_r < min_abs_slack:
            min_abs_slack = slack_r
            min_abs_label = "r"
        rel_r = slack_r / r_star
        if rel_r < min_rel_slack:
            min_rel_slack = rel_r
            min_rel_label = "r"

    elapsed = time.monotonic() - t_start
    print(f"  ||U||_1 upper bound      ~ {float(u_frac):.10f}  (< 1, exact)")
    print(f"  ||W_r||_1 upper bound    ~ {float(wr_frac):.10f}")
    print(f"  ||W_rp||_1 upper bound   ~ {float(wrp_frac):.10f}")
    print(f"  denom(1/rho) lower bound ~ {float(denom):.10f}  (> 0, exact)")
    print(f"  K_tail upper bound       ~ {float(ctx.to_frac(Kt_d)):.6e}  (far tail T>{T1}: ~ {float(kt_far_frac):.6e})")
    print(f"  A1*                      = {A1_star}  (~ {float(A1_star):.12f})")
    print(f"  nA1 (exact)              = {nA1_frac}  (~ {float(nA1_frac):.12f})")
    print(f"  A1* - nA1 (exact)        = {slack_A1}  (~ {float(slack_A1):.6e})")
    print(f"  1 - A1* (rho(p) >=)      = {1 - A1_star}  (~ {float(1 - A1_star):.12f})")
    print(f"  r*                       = {r_star}  (~ {float(r_star):.6e}),  r* - nr ~ {float(slack_r):.6e}")
    print(f"  min abs slack (all {M+2} coords) ~ {float(min_abs_slack):.6e}  (at {min_abs_label})")
    print(f"  min rel slack (all {M+2} coords) ~ {float(min_rel_slack):.6e}  (at {min_rel_label})")
    print(f"  status: {'PASS' if ok else 'FAIL'}  ({elapsed:.2f} s)")
    return ok


def main() -> int:
    here = os.path.dirname(os.path.abspath(__file__))
    cert_path = os.path.join(here, "certificates.json")
    bits = 128
    args = sys.argv[1:]
    if len(args) >= 1:
        cert_path = args[0]
    if len(args) >= 2:
        bits = int(args[1])

    with open(cert_path, "r", encoding="utf-8") as fh:
        certs = json.load(fh)

    all_ok = True
    for name in ("p_1_100", "p_1_98"):
        if name not in certs:
            print(f"FAIL: missing certificate {name}")
            all_ok = False
            continue
        if not verify_certificate(name, certs[name], bits=bits):
            all_ok = False

    # Also verify the exact p values, stated decimal density lower bounds, and 1/98 > 1/100 in exact Fraction.
    if all_ok:
        p_100 = Fraction(certs["p_1_100"]["p"][0], certs["p_1_100"]["p"][1])
        p_98 = Fraction(certs["p_1_98"]["p"][0], certs["p_1_98"]["p"][1])
        a1_100 = Fraction(certs["p_1_100"]["A1_num"], 10 ** certs["p_1_100"]["denom_pow10"])
        a1_98 = Fraction(certs["p_1_98"]["A1_num"], 10 ** certs["p_1_98"]["denom_pow10"])
        target_100 = Fraction(989608881, 10 ** 9)
        target_98 = Fraction(197883829551, 2 * 10 ** 11)
        if not (
            p_100 == Fraction(1, 100)
            and p_98 == Fraction(1, 98)
            and 1 - a1_100 >= target_100
            and target_100 > Fraction(9896, 10000)
            and 1 - a1_98 >= target_98
            and target_98 > Fraction(9894, 10000)
            and p_98 > p_100
        ):
            print("FAIL: stated summary inequalities failed")
            all_ok = False
        else:
            print(
                f"Summary bounds (exact): rho(1/100) >= {target_100} > 9896/10000 = 0.9896, "
                f"rho(1/98) >= {target_98} > 9894/10000 = 0.9894, p_c >= 1/98 > 1/100."
            )

    print("VERIFIED" if all_ok else "NOT VERIFIED")
    return 0 if all_ok else 1


if __name__ == "__main__":
    sys.exit(main())
