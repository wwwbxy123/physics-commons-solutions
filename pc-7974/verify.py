#!/usr/bin/env python3
"""Standalone exact verification script for PC-7974:
Four-graviton double copy on sandwich plane waves.

Uses only exact integer, rational, Gaussian-rational, and symbolic polynomial /
rational-function arithmetic (Python stdlib fractions/itertools/sys, sympy, and
python-flint). Zero floating-point arithmetic, zero network access, zero
randomness, and zero assert statements (every check calls require(), raising
RuntimeError on violation).
"""

from __future__ import annotations

from fractions import Fraction as Fr
import itertools
import sys

from flint import fmpq, fmpq_mpoly_ctx
import sympy as sp
from sympy.polys.domains import QQ
from sympy.polys.fields import field

I = sp.I
R = sp.Rational
S0 = sp.Integer(0)
S1 = sp.Integer(1)
CHECKS = 0


def require(cond: bool, msg: str) -> None:
    global CHECKS
    if not cond:
        raise RuntimeError(f"Check violated: {msg}")
    CHECKS += 1


def require_exact_sp(expr: object, msg: str) -> None:
    if isinstance(expr, sp.Basic):
        require(not expr.has(sp.Float), f"unexpected Float in {msg}")
    elif isinstance(expr, (int, Fr, fmpq)):
        require(True, msg)
    else:
        raise RuntimeError(f"unexpected type {type(expr).__name__} in {msg}")


def require_sp_zero(expr: sp.Expr, msg: str) -> None:
    require_exact_sp(expr, msg)
    require(expr == 0, f"{msg}: got {expr}")


def require_sp_nonzero(expr: sp.Expr, msg: str) -> None:
    require_exact_sp(expr, msg)
    require(expr != 0, f"{msg}: unexpectedly zero")


def lcg_ints(seed: int):
    """Deterministic 64-bit LCG yielding small integers in [-3, 3]."""
    state = seed
    mask = (1 << 64) - 1
    while True:
        state = (6364136223846793005 * state + 1442695040888963407) & mask
        yield ((state >> 33) % 7) - 3


def fr_inv(mat: list[list[Fr]]) -> list[list[Fr]]:
    n = len(mat)
    aug = [row[:] + [Fr(1 if i == j else 0) for j in range(n)] for i, row in enumerate(mat)]
    for col in range(n):
        piv = next(r for r in range(col, n) if aug[r][col] != 0)
        aug[col], aug[piv] = aug[piv], aug[col]
        pv = aug[col][col]
        aug[col] = [x / pv for x in aug[col]]
        for r in range(n):
            if r != col and aug[r][col] != 0:
                fac = aug[r][col]
                aug[r] = [aug[r][k] - fac * aug[col][k] for k in range(2 * n)]
    return [row[n:] for row in aug]


def fr_mm(a: list[list[Fr]], b: list[list[Fr]]) -> list[list[Fr]]:
    n = len(a)
    return [[sum((a[i][k] * b[k][j] for k in range(n)), Fr(0)) for j in range(n)] for i in range(n)]


def fr_tr(a: list[list[Fr]]) -> Fr:
    return sum((a[i][i] for i in range(len(a))), Fr(0))


# Shared spinor-helicity and kinematic helpers (4D, (+,-,-,-) / (2,2))
ETA_ZZ = sp.Matrix([[0, 0, 0, 1], [0, 0, -1, 0], [0, -1, 0, 0], [1, 0, 0, 0]])
ETA_R = sp.Matrix([[0, 0, 0, 1], [0, -1, 0, 0], [0, 0, -1, 0], [1, 0, 0, 0]])


def ang(a, b):
    return a[1] * b[0] - a[0] * b[1]


def sq(a, b):
    return a[1] * b[0] - a[0] * b[1]


def dot4_zz(u, v):
    return u[0] * v[3] + u[3] * v[0] - u[1] * v[2] - u[2] * v[1]


def pol_zz(lam, tlam, hel: str):
    return (tlam[0] / lam[0], S0) if hel == "+" else (S0, lam[0] / tlam[0])


def k_ym_zz(kp, kz, kzt, e, az, azt):
    kz_d = kz + e * az
    kzt_d = kzt + e * azt
    return [kp, kz_d, kzt_d, kz_d * kzt_d / kp]


def eps_ym_zz(kp, kz, kzt, e, az, azt, ez, ezt):
    kz_d = kz + e * az
    kzt_d = kzt + e * azt
    return [S0, ez, ezt, (ez * kzt_d + ezt * kz_d) / kp]


def p_mat_zz(kp, vz, vzt):
    vsq = 2 * vz * vzt
    return sp.Matrix([
        [S1, S0, S0, S0],
        [vz / kp, S1, S0, S0],
        [vzt / kp, S0, S1, S0],
        [vsq / (2 * kp * kp), vzt / kp, vz / kp, S1],
    ])


def p_mat_r(kp, v):
    vsq = v[0] * v[0] + v[1] * v[1]
    return sp.Matrix([
        [S1, S0, S0, S0],
        [v[0] / kp, S1, S0, S0],
        [v[1] / kp, S0, S1, S0],
        [vsq / (2 * kp * kp), v[0] / kp, v[1] / kp, S1],
    ])


def hodges_mhv(ls, ts, neg=(0, 1)):
    n = len(ls)
    i1, i2 = neg
    pos = [k for k in range(n) if k not in (i1, i2)]
    m = len(pos)
    hmat = sp.zeros(m, m)
    for a in range(m):
        pa = pos[a]
        acc = S0
        for b in range(m):
            if a == b:
                continue
            pb = pos[b]
            val = sq(ts[pa], ts[pb]) / ang(ls[pa], ls[pb])
            hmat[a, b] = val
            acc -= val * ang(ls[i1], ls[pb]) * ang(ls[i2], ls[pb]) / (
                ang(ls[i1], ls[pa]) * ang(ls[i2], ls[pa])
            )
        hmat[a, a] = acc
    r0 = pos[0]
    return sp.simplify(
        hmat[1:, 1:].det()
        * ang(ls[i1], ls[i2]) ** 6
        / (ang(ls[i1], ls[r0]) ** 2 * ang(ls[i2], ls[r0]) ** 2)
    )


def pt_mhv(ls, order, neg):
    i1, i2 = neg
    num = ang(ls[i1], ls[i2]) ** 4
    den = S1
    m = len(order)
    for k in range(m):
        den *= ang(ls[order[k]], ls[order[(k + 1) % m]])
    return num / den


def make_sdpw_kin(seed: int):
    data = {
        1: ((1, 2), (3, 1), (2, -1), (2, 5), (1, 3), (-2, 2)),
        2: ((2, 1), (1, 3), (1, -3), (5, -1), (3, 2), (-1, 2)),
        3: ((1, 1), (5, -2), (3, -2), (2, 1), (2, 5), (-2, 1)),
    }[seed]
    l1, t1, l2, t2, l3, t3 = [(R(a), R(b)) for a, b in data]
    ls = [l1, l2, l3]
    ts = [t1, t2, t3]
    k4p = -sum((l[0] * t[0] for l, t in zip(ls, ts)), S0)
    k4z = -sum((l[1] * t[0] for l, t in zip(ls, ts)), S0)
    k4zt = -sum((l[0] * t[1] for l, t in zip(ls, ts)), S0)
    ls.append((S1, k4z / k4p))
    ts.append((k4p, k4zt))
    qm = -sum((l[1] * t[1] for l, t in zip(ls, ts)), S0)
    l5 = (S0, S1)
    t5 = (S0, qm)
    return ls + [l5], ts + [t5], qm


def td_r(u, v):
    return sum((x * y for x, y in zip(u, v)), S0)


def ed_r(u, v):
    return -td_r(u, v)


def c_tensor(ka, kb, ea, eb):
    dim = len(ea)
    kc = -(ka + kb)
    eab = ed_r(ea, eb)
    return [
        [-eb[i] * ea[m] / ka - ea[i] * eb[m] / kb + (eab / kc if i == m else S0) for m in range(dim)]
        for i in range(dim)
    ]


def n_chan_zz(ls, ts, hel, es, idx, ax, ay, fx_gr=S0, fy_gr=S0, use_gr_d=S0, alpha_cont=R(1, 2)):
    a, b, c, d = idx

    def get_ke(r, av, fg):
        l, t = ls[r], ts[r]
        kp = l[0] * t[0]
        kz = l[1] * t[0]
        kzt = l[0] * t[1] + kz * fg
        ez, ezt = pol_zz(l, t, hel[r])
        return (
            k_ym_zz(kp, kz, kzt, es[r], av[0], av[1]),
            eps_ym_zz(kp, kz, kzt, es[r], av[0], av[1], ez, ezt),
        )

    ka, ea = get_ke(a, ax, fx_gr)
    kb, eb = get_ke(b, ax, fx_gr)
    kc, ec = get_ke(c, ay, fy_gr)
    kd, ed_ = get_ke(d, ay, fy_gr)
    eab = dot4_zz(ea, eb)
    ecd = dot4_zz(ec, ed_)
    vab = [eab * (ka[m] - kb[m]) + 2 * dot4_zz(ea, kb) * eb[m] - 2 * dot4_zz(eb, ka) * ea[m] for m in range(4)]
    vdc = [ecd * (kd[m] - kc[m]) - 2 * dot4_zz(ec, kd) * ed_[m] + 2 * dot4_zz(ed_, kc) * ec[m] for m in range(4)]
    kp_ab = ka[0] + kb[0]
    kz_ab = ka[1] + kb[1]
    e_ab = es[a] + es[b]
    dmat = (
        p_mat_zz(kp_ab, e_ab * ax[0], e_ab * ax[1] + use_gr_d * kz_ab * fx_gr)
        * ETA_ZZ
        * p_mat_zz(kp_ab, e_ab * ay[0], e_ab * ay[1] + use_gr_d * kz_ab * fy_gr).T
    )
    exch = ((ETA_ZZ * sp.Matrix(vab)).T * dmat * (ETA_ZZ * sp.Matrix(vdc)))[0]
    cont = -(dot4_zz(ea, ec) * dot4_zz(eb, ed_) - dot4_zz(ea, ed_) * dot4_zz(eb, ec)) * (
        2 * alpha_cont * dot4_zz(ka, kb) + 2 * (S1 - alpha_cont) * dot4_zz(kc, kd)
    )
    return sp.expand(exch + cont)


def make_rf_class(ctx):
    one = ctx.constant(1)
    zero = ctx.constant(0)

    class RF:
        __slots__ = ("n", "d")

        def __init__(self, n, d=one):
            if isinstance(n, int):
                n = ctx.constant(n)
            if isinstance(d, int):
                d = ctx.constant(d)
            if d == zero:
                raise RuntimeError("RF division by zero")
            if n == zero:
                self.n, self.d = zero, one
                return
            g = n.gcd(d)
            if g != one:
                n = n // g
                d = d // g
            self.n, self.d = n, d

        def __add__(self, o):
            if not isinstance(o, RF):
                o = RF(o)
            return RF(self.n * o.d + o.n * self.d, self.d * o.d)

        def __radd__(self, o):
            return self + o

        def __sub__(self, o):
            if not isinstance(o, RF):
                o = RF(o)
            return RF(self.n * o.d - o.n * self.d, self.d * o.d)

        def __neg__(self):
            return RF(-self.n, self.d)

        def __mul__(self, o):
            if not isinstance(o, RF):
                o = RF(o)
            return RF(self.n * o.n, self.d * o.d)

        def __rmul__(self, o):
            return self * o

        def __truediv__(self, o):
            if not isinstance(o, RF):
                o = RF(o)
            return RF(self.n * o.d, self.d * o.n)

        def __rtruediv__(self, o):
            return RF(o) / self

        def diff(self, idx: int):
            return RF(
                self.n.derivative(idx) * self.d - self.n * self.d.derivative(idx),
                self.d * self.d,
            )

        def is_zero(self) -> bool:
            return self.n == zero

    return RF


# ---------------------------------------------------------------------------
# Section 1: Replacement matrix M_{rs} and 1706.08925 3-point sign check
# ---------------------------------------------------------------------------
def section1_replacement_and_3pt() -> None:
    print("[1] Replacement matrix M_{rs} and 3-point graviton sign (1706.08925)")
    k1, k2, k3 = sp.symbols("k1 k2 k3")
    k4 = -(k1 + k2 + k3)
    ks4 = [k1, k2, k3, k4]
    m4 = sp.Matrix([[ks4[r] if r == s else ks4[r] + ks4[s] for s in range(4)] for r in range(4)])
    et = sp.Matrix([S1, S1, S1, S1])
    require_sp_zero(sp.expand((et.T * m4 * et)[0]), "M(E_tot, E_tot)")
    for a, b, c, d in ((0, 1, 2, 3), (0, 2, 1, 3), (0, 3, 1, 2)):
        qab = sp.zeros(4, 1)
        qab[a] = -ks4[b]
        qab[b] = ks4[a]
        qcd = sp.zeros(4, 1)
        qcd[c] = -ks4[d]
        qcd[d] = ks4[c]
        require_sp_zero(
            sp.expand((qab.T * m4 * qab)[0] + ks4[a] * ks4[b] * (ks4[a] + ks4[b])),
            f"M(q_{a}{b}, q_{a}{b})",
        )
        require_sp_zero(
            sp.expand((qcd.T * m4 * qcd)[0] + ks4[c] * ks4[d] * (ks4[c] + ks4[d])),
            f"M(q_{c}{d}, q_{c}{d})",
        )
        require_sp_zero(sp.expand((qab.T * m4 * qcd)[0]), f"M(q_{a}{b}, q_{c}{d})")
        require_sp_zero(sp.expand((et.T * m4 * qab)[0]), f"M(E_tot, q_{a}{b})")
        require_sp_zero(sp.expand((et.T * m4 * qcd)[0]), f"M(E_tot, q_{c}{d})")

    # 3-point C^2 identity (1706.08925 eq. 6.8) and nullness C.C = 0 in all D
    ks3 = [k1, k2, -(k1 + k2)]
    m3 = sp.Matrix([[ks3[r] if r == s else ks3[r] + ks3[s] for s in range(3)] for r in range(3)])
    q12 = sp.Matrix([-ks3[1], ks3[0], S0])
    q23 = sp.Matrix([S0, -ks3[2], ks3[1]])
    q31 = sp.Matrix([ks3[2], S0, -ks3[0]])
    for qa in (q12, q23, q31):
        for qb in (q12, q23, q31):
            require_sp_zero(
                sp.expand((qa.T * m3 * qb)[0] - ks3[0] * ks3[1] * ks3[2]),
                "3-pt M(q_ab, q_cd) = k1 k2 k3",
            )
    e12, e23, e13 = sp.symbols("e12 e23 e13")
    cc_all_d = -2 * e12 * e23 * e13 * (S1 / (ks3[0] * ks3[1]) + S1 / (ks3[1] * ks3[2]) + S1 / (ks3[2] * ks3[0]))
    require_sp_zero(sp.cancel(cc_all_d), "C.C = 0 in all D")

    # Direct evaluation of 1706.08925 eq. (4.20) in D=3 with arbitrary symmetric sigma and x
    x1, x2, x3 = sp.symbols("x1 x2 x3")
    xs3 = [x1, x2, x3]
    s11, s12, s13, s22, s23, s33 = sp.symbols("s11 s12 s13 s22 s23 s33")
    sig3 = [[s11, s12, s13], [s12, s22, s23], [s13, s23, s33]]
    kv = [R(2), R(3), R(-5)]
    pv = [[R(1), R(2), R(-1)], [R(-3), R(1), R(4)], [R(2), R(-3), R(-3)]]
    ev = [[S1, I, S0], [S0, S1, I], [I, S0, S1]]
    for r in range(3):
        require_sp_zero(sp.expand(td_r(ev[r], ev[r])), f"null e_{r}")

    def make_h(r):
        k = kv[r]
        p = pv[r]
        e = ev[r]
        ka = [p[a] + k * sum((sig3[a][b] * xs3[b] for b in range(3)), S0) for a in range(3)]
        eps_u = sum((e[a] * ka[a] for a in range(3)), S0) / k
        esige = sum((e[a] * sig3[a][b] * e[b] for a in range(3) for b in range(3)), S0)
        hd = [[S0] * 5 for _ in range(5)]
        hd[0][0] = eps_u ** 2 - (I / k) * esige
        for a in range(3):
            hd[0][2 + a] = hd[2 + a][0] = eps_u * e[a]
            for b in range(3):
                hd[2 + a][2 + b] = e[a] * e[b]
        hu = [[S0] * 5 for _ in range(5)]
        hu[1][1] = hd[0][0]
        for a in range(3):
            hu[1][2 + a] = hu[2 + a][1] = -hd[0][2 + a]
            for b in range(3):
                hu[2 + a][2 + b] = hd[2 + a][2 + b]
        for nu in range(5):
            div = I * k * hu[1][nu] + sum(
                (sp.diff(hu[2 + a][nu], xs3[a]) + I * ka[a] * hu[2 + a][nu] for a in range(3)),
                S0,
            )
            require_sp_zero(sp.expand(div), f"div h_{r}^{nu}")

        def d_of(tens, mu, i, j):
            if mu == 1:
                return I * k * tens[i][j]
            a = mu - 2
            return sp.diff(tens[i][j], xs3[a]) + I * ka[a] * tens[i][j]

        return hd, hu, d_of, ka, eps_u

    hs = [make_h(r) for r in range(3)]

    def term_420(i1, i2, i3):
        _, h1u, _, _, _ = hs[i1]
        h2d, _, d2, _, _ = hs[i2]
        _, h3u, d3, _, _ = hs[i3]
        acc = S0
        for mu in range(1, 5):
            for nu in range(1, 5):
                if h1u[mu][nu] == 0:
                    continue
                for r in range(2, 5):
                    for s in range(2, 5):
                        acc += h1u[mu][nu] * d2(h2d, mu, r, s) * d3(h3u, nu, r, s)
        for r in range(2, 5):
            for nu in range(1, 5):
                if h1u[r][nu] == 0:
                    continue
                for mu in range(1, 5):
                    for s in range(2, 5):
                        acc -= 2 * h1u[r][nu] * d2(h2d, mu, r, s) * d3(h3u, nu, mu, s)
        return sp.expand(acc)

    def ek3(i, j):
        return sp.expand(hs[i][4] * kv[j] - sum((ev[i][a] * hs[j][3][a] for a in range(3)), S0))

    def sig_ee(i, j):
        return sum((ev[i][a] * sig3[a][b] * ev[j][b] for a in range(3) for b in range(3)), S0)

    t123 = term_420(0, 1, 2)
    flat_421 = (
        2 * ek3(2, 1) * ek3(0, 2) * ed_r(ev[0], ev[1])
        - ek3(0, 1) * ek3(0, 2) * ed_r(ev[1], ev[2])
    ) * ed_r(ev[1], ev[2])
    diag_421 = (kv[1] * kv[2] / kv[0]) * ed_r(ev[1], ev[2]) ** 2 * sig_ee(0, 0)
    cross_421 = 2 * kv[1] * ed_r(ev[1], ev[2]) * ed_r(ev[0], ev[1]) * sig_ee(0, 2)
    require_sp_zero(sp.expand(t123 - (flat_421 + I * diag_421 + I * cross_421)), "eq (4.20) exact")
    require_sp_nonzero(sp.expand(t123 - (flat_421 - I * diag_421 + I * cross_421)), "eq (4.21) diag slip")
    sum6 = sp.expand(sum((term_420(*p) for p in itertools.permutations((0, 1, 2))), S0))
    f3 = ed_r(ev[0], ev[2]) * ek3(1, 0) + ed_r(ev[0], ev[1]) * ek3(2, 1) + ed_r(ev[1], ev[2]) * ek3(0, 2)
    ca = [
        ed_r(ev[1], ev[2]) * ev[0][a] / kv[0]
        + ed_r(ev[0], ev[2]) * ev[1][a] / kv[1]
        + ed_r(ev[0], ev[1]) * ev[2][a] / kv[2]
        for a in range(3)
    ]
    sig_cc = sum((sig3[a][b] * ca[a] * ca[b] for a in range(3) for b in range(3)), S0)
    require_sp_zero(sp.expand(sum6 / 4 - (f3 ** 2 + I * kv[0] * kv[1] * kv[2] * sig_cc) / 2), "eq (4.22) +i")
    require_sp_zero(sp.expand(td_r(ca, ca)), "D=3 C.C = 0")

    # 3-pt GR on SDPW at O(f) vs 4-pt flat-space Hodges (f = eps e^{i qm u}, sigma^{ZZ} = i qm eps)
    l1, t1 = (R(1), R(2)), (R(3), R(1))
    l2, t2 = (R(2), R(-1)), (R(2), R(5))
    k3p = -(l1[0] * t1[0] + l2[0] * t2[0])
    k3z = -(l1[1] * t1[0] + l2[1] * t2[0])
    k3zt = -(l1[0] * t1[1] + l2[0] * t2[1])
    l3, t3 = (S1, k3z / k3p), (k3p, k3zt)
    ls3, ts3 = [l1, l2, l3], [t1, t2, t3]
    qm3 = -sum((l[1] * t[1] for l, t in zip(ls3, ts3)), S0)
    require_sp_nonzero(qm3, "qm3 != 0")
    fs = sp.Symbol("f")
    kps3 = [l[0] * t[0] for l, t in zip(ls3, ts3)]
    kzs3 = [l[1] * t[0] for l, t in zip(ls3, ts3)]
    kzts3 = [l[0] * t[1] for l, t in zip(ls3, ts3)]
    df3 = sum((kzs3[r] ** 2 / kps3[r] for r in range(3)), S0) / qm3  # i * int dF3' = dF3' / qm3

    def m3_o1(hel: str, c_s_val):
        # F^2 - c_s * i k1 k2 k3 sigma^{ZZ} C_Z^2  (c_s=+1 literal 1706, c_s=-1 sign-corrected)
        ets = [pol_zz(ls3[r], ts3[r], hel[r]) for r in range(3)]
        edz = lambda i, j: -(ets[i][0] * ets[j][1] + ets[i][1] * ets[j][0])
        cz = edz(1, 2) * ets[0][0] / kps3[0] + edz(0, 2) * ets[1][0] / kps3[1] + edz(0, 1) * ets[2][0] / kps3[2]
        czt = edz(1, 2) * ets[0][1] / kps3[0] + edz(0, 2) * ets[1][1] / kps3[1] + edz(0, 1) * ets[2][1] / kps3[2]
        q12_z = kps3[0] * kzs3[1] - kps3[1] * kzs3[0]
        q12_zt = kps3[0] * (kzts3[1] + kzs3[1] * fs) - kps3[1] * (kzts3[0] + kzs3[0] * fs)
        ff = cz * q12_zt + czt * q12_z
        f0 = ff.subs(fs, S0)
        f1 = sp.diff(ff, fs).subs(fs, S0)
        tail = -c_s_val * I * kps3[0] * kps3[1] * kps3[2] * (I * qm3) * cz ** 2
        return sp.expand(2 * f0 * f1 + f0 ** 2 * df3 + tail)

    h4_mmp = hodges_mhv(ls3 + [(S0, S1)], ts3 + [(S0, qm3)], (0, 1)) / (qm3 ** 2)
    ratio_mmp = sp.simplify(m3_o1("--+", -S1) / h4_mmp)
    require_sp_zero(ratio_mmp + S1, "3-pt --+ / (H4/qm^2) = -1")
    require_sp_zero(m3_o1("++-", -S1), "3-pt ++- (c_s=-1) = 0")
    ppm_lit = m3_o1("++-", S1)
    require_sp_nonzero(ppm_lit, "3-pt ++- (c_s=+1) nonzero")
    print(f"  PASS: M_rs, C.C=0, eq.(4.20) +i; 3-pt SDPW O(f) (qm={qm3}): --+/H4={ratio_mmp}, ++-(c_s=-1)=0, ++-(c_s=+1)={ppm_lit}")


# ---------------------------------------------------------------------------
# Section 2: 1810.05115 null-rotation reduction, flat limit, and O(A) 4-gluon YM
# ---------------------------------------------------------------------------
def section2_ym_reduction_and_checks() -> None:
    print("[2] 4-gluon null-rotation reduction, flat limit, and O(A) YM (1810.05115)")
    kp, e, ax1, ax2, ay1, ay2, q1, q2, qm = sp.symbols("kp e ax1 ax2 ay1 ay2 q1 q2 qm")
    px = p_mat_r(kp, [e * ax1, e * ax2])
    py = p_mat_r(kp, [e * ay1, e * ay2])
    # Group law and Lorentz invariance
    require(sp.simplify(px * py - p_mat_r(kp, [e * (ax1 + ay1), e * (ax2 + ay2)])) == sp.zeros(4, 4), "P group law")
    require(sp.simplify(px * ETA_R * px.T - ETA_R) == sp.zeros(4, 4), "P eta P^T = eta")
    da1, da2 = ax1 - ay1, ax2 - ay2
    d_calc = px * ETA_R * py.T
    d_228 = sp.Matrix([
        [S0, S0, S0, S1],
        [S0, -S1, S0, e * da1 / kp],
        [S0, S0, -S1, e * da2 / kp],
        [S1, -e * da1 / kp, -e * da2 / kp, e ** 2 * (da1 ** 2 + da2 ** 2) / (2 * kp ** 2)],
    ])
    require(sp.simplify(d_calc - d_228) == sp.zeros(4, 4), "D_{mu nu} matches eq. (2.28)/(3.10)")
    kx = sp.Matrix([kp, q1 + e * ax1, q2 + e * ax2, qm + (2 * e * (q1 * ax1 + q2 * ax2) + e ** 2 * (ax1 ** 2 + ax2 ** 2)) / (2 * kp)])
    ky = sp.Matrix([kp, q1 + e * ay1, q2 + e * ay2, qm + (2 * e * (q1 * ay1 + q2 * ay2) + e ** 2 * (ay1 ** 2 + ay2 ** 2)) / (2 * kp)])
    require(sp.simplify(d_calc * ETA_R * ky - kx) == sp.zeros(4, 1), "D K(y) = K(x) eq. (2.36)")

    # All-D rest-frame scalar coefficients and C^T C = C C^T = (e_ab^2 / k_ab^2) I
    k1, k2, k3 = sp.symbols("k1 k2 k3")
    k12 = k1 + k2
    require_sp_zero(sp.cancel(k1 / (2 * k2 * k12 ** 2) + k2 / (2 * k1 * k12 ** 2) + S1 / k12 ** 2 - S1 / (2 * k1 * k2)), "K1.K2")
    require_sp_zero(sp.cancel(2 * (-S1 / k1) * (S1 / (k2 * k12)) - 2 * (S1 / k2) * (-S1 / (k1 * k12))), "V12_- cross")
    require_sp_zero(sp.cancel((S1 / k1 - S1 / k2) / (2 * k12 ** 2) + (k1 - k2) / (2 * k1 * k2 * k12 ** 2)), "V12_- Q^2")
    # C = -e_b (x) e_a / k1 - e_a (x) e_b / k2 + (e_a.e_b) / k12 * I (with e_a^2 = e_b^2 = 0).
    # In C^T C and C C^T, the e_a(x)e_b and e_b(x)e_a coefficients are
    # (e_a.e_b) * (1/(k1 k2) - 1/(k1 k12) - 1/(k2 k12)) = 0, leaving (e_a.e_b)^2 / k12^2 * I.
    require_sp_zero(sp.cancel(S1 / (k1 * k2) - S1 / (k1 * k12) - S1 / (k2 * k12)), "C^T C = C C^T off-diag")
    # Explicit D=3 check of C^T C and C C^T with non-orthogonal null vectors
    ea3, eb3 = [S1, I, S0], [S0, S1, I]
    cm = sp.Matrix(c_tensor(k1, k2, ea3, eb3))
    target = (ed_r(ea3, eb3) ** 2 / k12 ** 2) * sp.eye(3)
    require(sp.simplify(cm.T * cm - target) == sp.zeros(3, 3), "D=3 C^T C")
    require(sp.simplify(cm * cm.T - target) == sp.zeros(3, 3), "D=3 C C^T")

    # Symbolic check of n_s(x, y) == 4 (C12 Q12).(C34 Q34) + L_s (s12 + s34) in D=2 with free A(x), A(y), e1..e3
    e1, e2, e3, e4 = sp.symbols("e1 e2 e3 e4")
    kps = [R(3), R(4), R(-2), R(-5)]
    ps = [[R(1), R(2)], [R(-3), R(5)], [R(4), R(-1)], [R(-2), R(-6)]]
    es_sym = [e1, e2, e3, -(e1 + e2 + e3)]
    ep_p, ep_m = [S1, I], [S1, -I]
    for hel in ("--++", "+++-", "-+-+"):
        epss = [ep_p if h == "+" else ep_m for h in hel]
        for a, b, c, d in ((0, 1, 2, 3), (0, 2, 1, 3), (0, 3, 1, 2)):
            def ke_r(r, av):
                kr = kps[r]
                pr = [ps[r][0] + es_sym[r] * av[0], ps[r][1] + es_sym[r] * av[1]]
                er = epss[r]
                return (
                    sp.Matrix([kr, pr[0], pr[1], (pr[0] ** 2 + pr[1] ** 2) / (2 * kr)]),
                    sp.Matrix([S0, er[0], er[1], (er[0] * pr[0] + er[1] * pr[1]) / kr]),
                )

            d4 = lambda u, v: (u.T * ETA_R * v)[0]
            ka_v, ea_v = ke_r(a, [ax1, ax2])
            kb_v, eb_v = ke_r(b, [ax1, ax2])
            kc_v, ec_v = ke_r(c, [ay1, ay2])
            kd_v, ed_v = ke_r(d, [ay1, ay2])
            vab = d4(ea_v, eb_v) * (ka_v - kb_v) + 2 * d4(ea_v, kb_v) * eb_v - 2 * d4(eb_v, ka_v) * ea_v
            vdc = d4(ec_v, ed_v) * (kd_v - kc_v) - 2 * d4(ec_v, kd_v) * ed_v + 2 * d4(ed_v, kc_v) * ec_v
            kab = kps[a] + kps[b]
            eab_q = es_sym[a] + es_sym[b]
            dm = p_mat_r(kab, [eab_q * ax1, eab_q * ax2]) * ETA_R * p_mat_r(kab, [eab_q * ay1, eab_q * ay2]).T
            n_lit = ((ETA_R * vab).T * dm * (ETA_R * vdc))[0] - (
                d4(ea_v, ec_v) * d4(eb_v, ed_v) - d4(ea_v, ed_v) * d4(eb_v, ec_v)
            ) * (d4(ka_v, kb_v) + d4(kc_v, kd_v))
            qab = [kps[a] * ps[b][m] - kps[b] * ps[a][m] + (kps[a] * es_sym[b] - kps[b] * es_sym[a]) * [ax1, ax2][m] for m in range(2)]
            qcd = [kps[c] * ps[d][m] - kps[d] * ps[c][m] + (kps[c] * es_sym[d] - kps[d] * es_sym[c]) * [ay1, ay2][m] for m in range(2)]
            cab = c_tensor(kps[a], kps[b], epss[a], epss[b])
            ccd = c_tensor(kps[c], kps[d], epss[c], epss[d])
            va = [cab[i][0] * qab[0] + cab[i][1] * qab[1] for i in range(2)]
            vc = [ccd[i][0] * qcd[0] + ccd[i][1] * qcd[1] for i in range(2)]
            ll = R(1, 2) * (
                ed_r(epss[a], epss[b]) * ed_r(epss[c], epss[d]) * (kps[a] - kps[b]) * (kps[c] - kps[d]) / kab ** 2
                - (ed_r(epss[a], epss[c]) * ed_r(epss[b], epss[d]) - ed_r(epss[a], epss[d]) * ed_r(epss[b], epss[c]))
            )
            n_rf = 4 * td_r(va, vc) + ll * (td_r(qab, qab) / (kps[a] * kps[b]) + td_r(qcd, qcd) / (kps[c] * kps[d]))
            require_sp_zero(sp.expand(n_lit - n_rf), f"n_rf match {hel} ({a},{b}|{c},{d})")

    # Flat-space 4-pt YM and GR (all 6 helicities)
    l1, t1 = (R(1), R(2)), (R(3), R(1))
    l2, t2 = (R(2), R(-1)), (R(2), R(5))
    l3 = (R(1), R(3))
    xs = sp.Symbol("x")
    t3s = (R(-2), xs)
    k4p = -(l1[0] * t1[0] + l2[0] * t2[0] + l3[0] * t3s[0])
    k4z = -(l1[1] * t1[0] + l2[1] * t2[0] + l3[1] * t3s[0])
    k4zt = -(l1[0] * t1[1] + l2[0] * t2[1] + l3[0] * t3s[1])
    l4 = (S1, k4z / k4p)
    x_sol = sp.solve(l1[1] * t1[1] + l2[1] * t2[1] + l3[1] * xs + l4[1] * k4zt, xs)[0]
    lsf = [l1, l2, l3, l4]
    tsf = [t1, t2, (R(-2), x_sol), (k4p, k4zt.subs(xs, x_sol))]
    s12 = 2 * ang(lsf[0], lsf[1]) * sq(tsf[0], tsf[1])
    s13 = 2 * ang(lsf[0], lsf[2]) * sq(tsf[0], tsf[2])
    s14 = 2 * ang(lsf[0], lsf[3]) * sq(tsf[0], tsf[3])
    zz = (S0, S0)
    for hel in ("++++", "+++-", "--++", "-+-+", "---+", "----"):
        ns = n_chan_zz(lsf, tsf, hel, [S0] * 4, (0, 1, 2, 3), zz, zz)
        nt = n_chan_zz(lsf, tsf, hel, [S0] * 4, (0, 2, 1, 3), zz, zz)
        nu = n_chan_zz(lsf, tsf, hel, [S0] * 4, (0, 3, 1, 2), zz, zz)
        require_sp_zero(sp.expand(ns - nt + nu), f"flat jac {hel}")
        a1234 = sp.simplify(ns / s12 - nu / s14)
        m4 = sp.simplify(ns ** 2 / s12 + nt ** 2 / s13 + nu ** 2 / s14)
        if hel in ("--++", "-+-+"):
            neg = (0, 1) if hel == "--++" else (0, 2)
            require_sp_zero(sp.simplify(a1234 / pt_mhv(lsf, [0, 1, 2, 3], neg) + 2), f"flat A/PT {hel}")
            require_sp_zero(sp.simplify(m4 / hodges_mhv(lsf, tsf, neg) + 8), f"flat M/H {hel}")
        else:
            require_sp_zero(a1234, f"flat A=0 {hel}")
            require_sp_zero(m4, f"flat M=0 {hel}")

    # O(A) 4-gluon YM on SDPW (seed 1)
    ls, ts, qm1 = make_sdpw_kin(1)
    fx, fy = sp.symbols("fx fy")
    for hel in ("++++", "+++-", "--++", "---+", "----"):
        res = {}
        for name, idx in (("s", (0, 1, 2, 3)), ("u", (0, 3, 1, 2))):
            a, b, c, d = idx
            ne = n_chan_zz(ls, ts, hel, es_sym, idx, (S0, fx), (S0, fy))
            n0 = ne.subs({fx: S0, fy: S0})
            nx = sp.diff(ne, fx).subs({fx: S0, fy: S0})
            ny = sp.diff(ne, fy).subs({fx: S0, fy: S0})

            def spair(i, j, fv):
                ki = k_ym_zz(ls[i][0] * ts[i][0], ls[i][1] * ts[i][0], ls[i][0] * ts[i][1], es_sym[i], S0, fv)
                kj = k_ym_zz(ls[j][0] * ts[j][0], ls[j][1] * ts[j][0], ls[j][0] * ts[j][1], es_sym[j], S0, fv)
                return sp.expand(2 * dot4_zz(ki, kj))

            sab = spair(a, b, fx)
            scd = spair(c, d, fy)
            kab = ls[a][0] * ts[a][0] + ls[b][0] * ts[b][0]
            cx = nx + n0 * sp.diff(sab, fx).subs(fx, S0) / (2 * kab * qm1)
            cy = ny + n0 * sp.diff(scd, fy).subs(fy, S0) / (-2 * kab * qm1)
            res[name] = sp.expand(cx / scd.subs(fy, S0) + cy / sab.subs(fx, S0))
        a1234 = sp.expand(res["s"] - res["u"])
        if hel == "--++":
            df4 = sum((es_sym[r] * ls[r][1] / ls[r][0] for r in range(4)), S0) / qm1
            ref = pt_mhv(ls[:4], [0, 1, 2, 3], (0, 1)) * df4
            require_sp_zero(sp.expand(a1234 + 2 * ref), "O(A) YM --++")
        elif hel == "---+":
            apt = lambda order: pt_mhv(ts, order, (3, 4))
            ref = (e1 * apt([0, 4, 1, 2, 3]) + (e1 + e2) * apt([0, 1, 4, 2, 3]) + (e1 + e2 + e3) * apt([0, 1, 2, 4, 3])) / qm1
            require_sp_zero(sp.expand(a1234 - 2 * ref), "O(A) YM ---+")
        else:
            require_sp_zero(a1234, f"O(A) YM {hel} = 0")

    # Verify e_4 free vs e_4 = -(e1+e2+e3) gives identical rho on n_1^2 (SDPW, c_D=0)
    kps1 = [ls[r][0] * ts[r][0] for r in range(4)]
    ax, ay = sp.symbols("ax ay")
    for hel in ("+++-", "--++"):
        for idx in ((0, 1, 2, 3), (0, 2, 1, 3), (0, 3, 1, 2)):
            outs = []
            for es_use in ([e1, e2, e3, e4], es_sym):
                ne = n_chan_zz(ls, ts, hel, es_use, idx, (S0, ax), (S0, ay))
                tt = sp.Symbol("tt")
                n1 = sp.expand(ne.subs({ax: tt * ax, ay: tt * ay})).coeff(tt, 1)
                poly = sp.Poly(sp.expand(n1 ** 2), e1, e2, e3, e4, ax, ay)
                acc = {k: S0 for k in ((2, 0), (1, 1), (0, 2))}
                for mon, co in poly.terms():
                    idxs = [i for i, m in enumerate(mon[:4]) for _ in range(m)]
                    r, s = idxs
                    mrs = kps1[r] if r == s else kps1[r] + kps1[s]
                    acc[(mon[4], mon[5])] += mrs * co
                outs.append(acc)
            for key in ((2, 0), (1, 1), (0, 2)):
                require_sp_zero(sp.expand(outs[0][key] - outs[1][key]), f"e4 free vs elim {hel} {idx} {key}")
            require_sp_zero(sp.expand(outs[0][(1, 1)]), f"A(x)A(y) vanishes {hel} {idx}")
    print("  PASS: D_{mu nu}, n_rf, C^T C = C C^T, e_4-invariance, flat (A/PT=-2, M/H=-8), O(A) YM (5 helicities)")


# ---------------------------------------------------------------------------
# Section 3: Exact 2+D Gaussian-null Einstein-Hilbert identity, Koszul, R_GG
# ---------------------------------------------------------------------------
def _verify_2plusd_symbolic_flint(dim: int) -> int:
    n = dim + 2
    vnames: list[str] = []

    def addv(name: str) -> int:
        vnames.append(name)
        return len(vnames) - 1

    idx_dg = {(a, i, j): addv(f"dG_{a}_{i}_{j}") for a in range(n) for i in range(dim) for j in range(i, dim)}
    idx_ddg = {
        (a, b, i, j): addv(f"ddG_{a}_{b}_{i}_{j}")
        for a in range(n) for b in range(a, n) for i in range(dim) for j in range(i, dim)
    }
    idx_b = [addv(f"B_{i}") for i in range(dim)]
    idx_db = {(i, a): addv(f"dB_{i}_{a}") for i in range(dim) for a in range(n)}
    idx_ddb = {(i, a, b): addv(f"ddB_{i}_{a}_{b}") for i in range(dim) for a in range(n) for b in range(a, n)}
    idx_n = addv("N")
    idx_dn = [addv(f"dN_{a}") for a in range(n)]
    idx_ddn = {(a, b): addv(f"ddN_{a}_{b}") for a in range(n) for b in range(a, n)}
    ctx = fmpq_mpoly_ctx.get(vnames, "lex")
    gs = ctx.gens()
    z = ctx.constant(0)
    o = ctx.constant(1)
    half = ctx.constant(fmpq(1, 2))
    quart = ctx.constant(fmpq(1, 4))

    jc = lambda v: (v, [z] * n, [[z] * n for _ in range(n)])
    jadd = lambda x, y: (
        x[0] + y[0],
        [x[1][a] + y[1][a] for a in range(n)],
        [[x[2][a][b] + y[2][a][b] for b in range(n)] for a in range(n)],
    )
    jsub = lambda x, y: (
        x[0] - y[0],
        [x[1][a] - y[1][a] for a in range(n)],
        [[x[2][a][b] - y[2][a][b] for b in range(n)] for a in range(n)],
    )
    jmul = lambda x, y: (
        x[0] * y[0],
        [x[1][a] * y[0] + x[0] * y[1][a] for a in range(n)],
        [
            [x[2][a][b] * y[0] + x[1][a] * y[1][b] + x[1][b] * y[1][a] + x[0] * y[2][a][b] for b in range(n)]
            for a in range(n)
        ],
    )

    gj = [
        [
            (
                o if i == j else z,
                [gs[idx_dg[(a, min(i, j), max(i, j))]] for a in range(n)],
                [[gs[idx_ddg[(min(a, b), max(a, b), min(i, j), max(i, j))]] for b in range(n)] for a in range(n)],
            )
            for j in range(dim)
        ]
        for i in range(dim)
    ]
    bu = [
        (
            gs[idx_b[i]],
            [gs[idx_db[(i, a)]] for a in range(n)],
            [[gs[idx_ddb[(i, min(a, b), max(a, b))]] for b in range(n)] for a in range(n)],
        )
        for i in range(dim)
    ]
    nj = (
        gs[idx_n],
        [gs[idx_dn[a]] for a in range(n)],
        [[gs[idx_ddn[(min(a, b), max(a, b))]] for b in range(n)] for a in range(n)],
    )
    bd = []
    for i in range(dim):
        acc = jc(z)
        for j in range(dim):
            acc = jadd(acc, jmul(gj[i][j], bu[j]))
        bd.append(acc)
    b2j = jc(z)
    for i in range(dim):
        b2j = jadd(b2j, jmul(bd[i], bu[i]))
    gm = [[jc(z) for _ in range(n)] for _ in range(n)]
    gm[0][0] = jsub(nj, b2j)
    gm[0][1] = gm[1][0] = jc(o)
    for i in range(dim):
        gm[0][2 + i] = gm[2 + i][0] = bd[i]
        for j in range(dim):
            gm[2 + i][2 + j] = jsub(jc(z), gj[i][j])
    g0 = [[gm[i][j][0] for j in range(n)] for i in range(n)]
    dg = [[[gm[i][j][1][a] for j in range(n)] for i in range(n)] for a in range(n)]
    ddg = [[[[gm[i][j][2][a][b] for j in range(n)] for i in range(n)] for b in range(n)] for a in range(n)]
    gi = [[z] * n for _ in range(n)]
    gi[0][1] = gi[1][0] = o
    gi[1][1] = -nj[0]
    for i in range(dim):
        gi[1][2 + i] = gi[2 + i][1] = bu[i][0]
        gi[2 + i][2 + i] = -o
    mm = lambda a, b: [
        [sum((a[i][k] * b[k][j] for k in range(len(a))), z) for j in range(len(a))]
        for i in range(len(a))
    ]
    tr = lambda a: sum((a[i][i] for i in range(len(a))), z)
    chk = mm(g0, gi)
    for i in range(n):
        for j in range(n):
            require(chk[i][j] == (o if i == j else z), f"g0*gi D={dim} ({i},{j})")
    dgi = [[[-v for v in row] for row in mm(mm(gi, dg[a]), gi)] for a in range(n)]
    gam = [
        [
            [half * sum((gi[r][s] * (dg[m][s][nu] + dg[nu][s][m] - dg[s][m][nu]) for s in range(n)), z) for nu in range(n)]
            for m in range(n)
        ]
        for r in range(n)
    ]
    dgam = [
        [
            [
                [
                    half * sum(
                        (
                            dgi[a][r][s] * (dg[m][s][nu] + dg[nu][s][m] - dg[s][m][nu])
                            + gi[r][s] * (ddg[a][m][s][nu] + ddg[a][nu][s][m] - ddg[a][s][m][nu])
                            for s in range(n)
                        ),
                        z,
                    )
                    for nu in range(n)
                ]
                for m in range(n)
            ]
            for r in range(n)
        ]
        for a in range(n)
    ]
    ric = [
        [
            sum((dgam[r][r][m][nu] - dgam[nu][r][m][r] for r in range(n)), z)
            + sum((gam[r][r][s] * gam[s][m][nu] - gam[r][nu][s] * gam[s][m][r] for r in range(n) for s in range(n)), z)
            for nu in range(n)
        ]
        for m in range(n)
    ]
    dgt = [[[gj[i][j][1][a] for j in range(dim)] for i in range(dim)] for a in range(n)]
    ddgt = [[[[gj[i][j][2][a][b] for j in range(dim)] for i in range(dim)] for b in range(n)] for a in range(n)]
    tg = [
        [[half * (dgt[2 + m][r][nu] + dgt[2 + nu][r][m] - dgt[2 + r][m][nu]) for nu in range(dim)] for m in range(dim)]
        for r in range(dim)
    ]
    dtg = [
        [
            [
                [
                    half * (
                        -sum((dgt[2 + a][r][s] * (dgt[2 + m][s][nu] + dgt[2 + nu][s][m] - dgt[2 + s][m][nu]) for s in range(dim)), z)
                        + ddgt[2 + a][2 + m][r][nu] + ddgt[2 + a][2 + nu][r][m] - ddgt[2 + a][2 + r][m][nu]
                    )
                    for nu in range(dim)
                ]
                for m in range(dim)
            ]
            for r in range(dim)
        ]
        for a in range(dim)
    ]
    rg = sum(
        (
            sum((dtg[r][r][m][m] - dtg[m][r][m][r] for r in range(dim)), z)
            + sum((tg[r][r][s] * tg[s][m][m] - tg[r][m][s] * tg[s][m][r] for r in range(dim) for s in range(dim)), z)
            for m in range(dim)
        ),
        z,
    )
    # Also verify 4-term R_GG and exact total divergence symbolically at G(p)=I
    rgg = sum((tg[r][m][s] * tg[s][m][r] - tg[r][m][m] * tg[s][r][s] for m in range(dim) for r in range(dim) for s in range(dim)), z)
    ta = [tr(dgt[2 + a]) for a in range(dim)]
    i1 = -sum((dgt[2 + a][c][d] * dgt[2 + a][c][d] for a in range(dim) for c in range(dim) for d in range(dim)), z)
    i2 = sum((ta[a] * ta[a] for a in range(dim)), z)
    i3 = sum((dgt[2 + a][c][b] * dgt[2 + b][c][a] for a in range(dim) for b in range(dim) for c in range(dim)), z)
    i4 = -sum((dgt[2 + a][a][b] * ta[b] for a in range(dim) for b in range(dim)), z)
    require(rgg == quart * i1 + quart * i2 + half * i3 + half * i4, f"R_GG 4-term D={dim}")
    va = [sum((tg[a][b][b] - tg[b][a][b] for b in range(dim)), z) for a in range(dim)]
    div_v = sum(
        (
            half * ta[a] * va[a]
            + sum((-dgt[2 + a][b][c] * tg[a][b][c] + dgt[2 + a][a][b] * tg[c][b][c] for b in range(dim) for c in range(dim)), z)
            + sum((dtg[a][a][b][b] - dtg[a][b][a][b] for b in range(dim)), z)
            for a in range(dim)
        ),
        z,
    )
    require(rg - rgg == div_v, f"R_G - R_GG = div V D={dim}")

    ku = dgt[1]
    kv = tr(ku)
    dvk = -tr(mm(dgt[1], dgt[1])) + tr(ddgt[1][1])
    duk = -tr(mm(dgt[0], dgt[1])) + tr(ddgt[0][1])
    dik = [-tr(mm(dgt[2 + i], dgt[1])) + tr(ddgt[2 + i][1]) for i in range(dim)]
    e0k = duk + sum((bu[i][0] * dik[i] for i in range(dim)), z)
    m0 = [
        [dgt[0][i][j] + sum((bu[l][0] * dgt[2 + l][i][j] for l in range(dim)), z) + bu[j][1][2 + i] + bu[i][1][2 + j] for j in range(dim)]
        for i in range(dim)
    ]
    dvm_mat = [
        [
            ddgt[1][0][i][j]
            + sum(
                (
                    bu[l][1][1] * dgt[2 + l][i][j] + bu[l][0] * ddgt[1][2 + l][i][j]
                    + dgt[1][l][j] * bu[l][1][2 + i] + dgt[1][i][l] * bu[l][1][2 + j]
                    for l in range(dim)
                ),
                z,
            )
            + bu[j][2][1][2 + i] + bu[i][2][1][2 + j]
            for j in range(dim)
        ]
        for i in range(dim)
    ]
    mv = tr(m0)
    dvm = -tr(mm(dgt[1], m0)) + tr(dvm_mat)
    km = tr(mm(ku, m0))
    k2 = tr(mm(ku, ku))
    divb = sum((bu[i][2][2 + i][1] + half * ta[i] * bu[i][1][1] for i in range(dim)), z)
    b2 = sum((bu[i][1][1] * bu[i][1][1] for i in range(dim)), z)
    r11_p = -half * dvk - quart * k2
    r01_p = half * nj[2][1][1] + quart * kv * nj[1][1] - half * e0k - half * divb - quart * km - half * b2
    trr_p = rg + half * dvm + half * e0k + half * kv * mv - half * (nj[1][1] * kv + nj[0] * dvk) - quart * nj[0] * kv * kv - half * b2
    r01 = ric[0][1] + sum((bu[i][0] * ric[2 + i][1] for i in range(dim)), z)
    trr = sum((ric[2 + i][2 + i] for i in range(dim)), z)
    rsc = sum((gi[a][b] * ric[a][b] for a in range(n) for b in range(n)), z)
    div_j = (
        -(dvm + half * kv * mv)
        - (e0k + half * mv * kv)
        + half * (nj[1][1] * kv + nj[0] * dvk + half * nj[0] * kv * kv)
        + (nj[2][1][1] + half * kv * nj[1][1])
    )
    rsc_p = -rg - half * km + half * kv * mv - half * b2 - nj[0] * r11_p + div_j
    require(ric[1][1] == r11_p, f"2+D R11 D={dim}")
    require(r01 == r01_p, f"2+D R01 D={dim}")
    require(trr == trr_p, f"2+D trRij D={dim}")
    require(rsc == rsc_p, f"2+D Rsc D={dim}")
    require(dvm - e0k == 2 * divb, f"2+D dVm-e0k D={dim}")
    # Also verify (1/s) (d_U(s k) + d_i(s B^i k)) == e0k + (1/2) m k
    div_uk = duk + half * tr(dgt[0]) * kv + sum(
        (bu[i][1][2 + i] * kv + bu[i][0] * dik[i] + half * ta[i] * bu[i][0] * kv for i in range(dim)),
        z,
    )
    require(div_uk == e0k + half * mv * kv, f"2+D div_uk D={dim}")
    return len(vnames)


def section3_lc_eh_identity() -> None:
    print("[3] 2+D Gaussian-null Einstein-Hilbert identity, Koszul table, and R_GG")
    nvars = [_verify_2plusd_symbolic_flint(dim) for dim in (2, 3, 4)]

    # Non-identity G(p) exact Fraction check of all n^3 Koszul coefficients in D=2, 3, 4
    gen = lcg_ints(20261223)
    for dim in (2, 3, 4):
        n = dim + 2
        for trial in range(3):
            g0 = [[Fr(0)] * dim for _ in range(dim)]
            dg = [[[Fr(0)] * dim for _ in range(dim)] for _ in range(n)]
            for i in range(dim):
                for j in range(i, dim):
                    g0[i][j] = g0[j][i] = Fr(13 if i == j else next(gen))
                    for a in range(n):
                        dg[a][i][j] = dg[a][j][i] = Fr(next(gen))
            gi = fr_inv(g0)
            b0 = [Fr(next(gen)) for _ in range(dim)]
            db = [[Fr(next(gen)) for _ in range(n)] for _ in range(dim)]
            n0 = Fr(next(gen))
            dn = [Fr(next(gen)) for _ in range(n)]
            gf = [[Fr(0)] * n for _ in range(n)]
            gf[0][0] = n0
            gf[0][1] = gf[1][0] = Fr(1)
            for i in range(dim):
                for j in range(dim):
                    gf[2 + i][2 + j] = -g0[i][j]
            gfi = fr_inv(gf)
            e_of = lambda a, dv: dv[0] + sum((b0[l] * dv[2 + l] for l in range(dim)), Fr(0)) if a == 0 else dv[a]
            dgf = [[[Fr(0)] * n for _ in range(n)] for _ in range(n)]
            for a in range(n):
                dgf[a][0][0] = e_of(a, dn)
                for i in range(dim):
                    for j in range(dim):
                        dgf[a][2 + i][2 + j] = -e_of(a, [dg[c][i][j] for c in range(n)])
            cc = [[[Fr(0)] * n for _ in range(n)] for _ in range(n)]
            for i in range(dim):
                cc[1][0][2 + i] = db[i][1]
                cc[0][1][2 + i] = -db[i][1]
                for j in range(dim):
                    cc[2 + i][0][2 + j] = db[j][2 + i]
                    cc[0][2 + i][2 + j] = -db[j][2 + i]
            om = [[[Fr(0)] * n for _ in range(n)] for _ in range(n)]
            for a in range(n):
                for b in range(n):
                    low = [
                        Fr(1, 2) * (
                            dgf[a][b][c] + dgf[b][a][c] - dgf[c][a][b]
                            + sum((cc[a][b][e] * gf[e][c] - cc[b][c][e] * gf[e][a] + cc[c][a][e] * gf[e][b] for e in range(n)), Fr(0))
                        )
                        for c in range(n)
                    ]
                    for c in range(n):
                        om[a][b][c] = sum((gfi[c][e] * low[e] for e in range(n)), Fr(0))
            km = dg[1]
            ku = fr_mm(gi, km)
            mm_ = [
                [
                    dg[0][i][j] + sum((b0[l] * dg[2 + l][i][j] + g0[l][j] * db[l][2 + i] + g0[i][l] * db[l][2 + j] for l in range(dim)), Fr(0))
                    for j in range(dim)
                ]
                for i in range(dim)
            ]
            mu = fr_mm(gi, mm_)
            bu = [db[i][1] for i in range(dim)]
            bd = [sum((g0[i][j] * bu[j] for j in range(dim)), Fr(0)) for i in range(dim)]
            tg = [
                [
                    [Fr(1, 2) * sum((gi[l][s] * (dg[2 + i][s][j] + dg[2 + j][s][i] - dg[2 + s][i][j]) for s in range(dim)), Fr(0)) for j in range(dim)]
                    for i in range(dim)
                ]
                for l in range(dim)
            ]
            pred = [[[Fr(0)] * n for _ in range(n)] for _ in range(n)]
            pred[1][0][1] = Fr(1, 2) * dn[1]
            pred[0][1][1] = Fr(1, 2) * dn[1]
            for i in range(dim):
                pred[1][0][2 + i] = Fr(1, 2) * bu[i]
                pred[0][1][2 + i] = -Fr(1, 2) * bu[i]
                pred[1][2 + i][1] = pred[2 + i][1][1] = Fr(1, 2) * bd[i]
                for j in range(dim):
                    pred[1][2 + i][2 + j] = pred[2 + i][1][2 + j] = Fr(1, 2) * ku[j][i]
            pred[0][0][0] = -Fr(1, 2) * dn[1]
            pred[0][0][1] = Fr(1, 2) * (e_of(0, dn) + n0 * dn[1])
            for i in range(dim):
                pred[0][0][2 + i] = Fr(1, 2) * sum((gi[i][j] * dn[2 + j] for j in range(dim)), Fr(0))
                pred[2 + i][0][0] = pred[0][2 + i][0] = -Fr(1, 2) * bd[i]
                pred[2 + i][0][1] = pred[0][2 + i][1] = Fr(1, 2) * (dn[2 + i] + n0 * bd[i])
                for j in range(dim):
                    pred[2 + i][0][2 + j] = Fr(1, 2) * mu[j][i]
                    pred[0][2 + i][2 + j] = Fr(1, 2) * mu[j][i] - db[j][2 + i]
            for i in range(dim):
                for j in range(dim):
                    pred[2 + i][2 + j][0] = Fr(1, 2) * km[i][j]
                    pred[2 + i][2 + j][1] = Fr(1, 2) * (mm_[i][j] - n0 * km[i][j])
                    for l in range(dim):
                        pred[2 + i][2 + j][2 + l] = tg[l][i][j]
            for a in range(n):
                for b in range(n):
                    for c in range(n):
                        require(om[a][b][c] == pred[a][b][c], f"Koszul D={dim} t={trial} ({a},{b},{c})")
            # Also check 4-term R_GG at non-identity G(p)
            dgi = [[[-x for x in row] for row in fr_mm(fr_mm(gi, dg[2 + a]), gi)] for a in range(dim)]
            ta = [fr_tr(fr_mm(gi, dg[2 + a])) for a in range(dim)]
            rgg = sum(
                (
                    gi[m][nu] * (tg[r][m][s] * tg[s][nu][r] - tg[r][m][nu] * tg[s][r][s])
                    for m in range(dim) for nu in range(dim) for r in range(dim) for s in range(dim)
                ),
                Fr(0),
            )
            i1 = sum((gi[a][b] * dg[2 + a][c][d] * dgi[b][c][d] for a in range(dim) for b in range(dim) for c in range(dim) for d in range(dim)), Fr(0))
            i2 = sum((gi[a][b] * ta[a] * ta[b] for a in range(dim) for b in range(dim)), Fr(0))
            i3 = sum((g0[c][d] * dgi[a][c][b] * dgi[b][d][a] for a in range(dim) for b in range(dim) for c in range(dim) for d in range(dim)), Fr(0))
            i4 = sum((dgi[a][a][b] * ta[b] for a in range(dim) for b in range(dim)), Fr(0))
            require(rgg == Fr(1, 4) * i1 + Fr(1, 4) * i2 + Fr(1, 2) * i3 + Fr(1, 2) * i4, f"R_GG non-id D={dim}")

    # Linearized N_1 coefficient in all D and Brinkmann L_U|_H + s N_0 R_vv = (1/2) H d_v(s k)
    ds = sp.Symbol("D")
    require_sp_zero(sp.expand(-(ds - 1) + (ds - 2) / 2 + ds / 2), "N_1 coeff in all D")
    hs, ss, kv, k2, dvk = sp.symbols("H s k k2 dvk")
    lu_h = R(1, 2) * ss * (-R(1, 2) * hs * (k2 - kv ** 2))
    n0_rvv = ss * (-hs) * (-R(1, 2) * dvk - R(1, 4) * k2)
    dv_sk = R(1, 2) * ss * kv ** 2 + ss * dvk
    require_sp_zero(sp.expand(lu_h + n0_rvv - R(1, 2) * hs * dv_sk), "Brinkmann H cancellation")
    print(f"  PASS: FLINT symbolic 2+D & R_GG for D=2,3,4 (vars={nvars}), Koszul table (D=2,3,4), N_1, H-cancellation")


# ---------------------------------------------------------------------------
# Section 4: Index-free all-D symbolic proof of V_2, V_3, V_4, and GGT
# ---------------------------------------------------------------------------
def _run_all_d(n: int) -> tuple[int, int]:
    if n == 2:
        fld, ds, x0 = field("D, k0", QQ)
        kps = [x0, -x0]
    elif n == 3:
        fld, ds, x0, x1 = field("D, k0, k1", QQ)
        kps = [x0, x1, -(x0 + x1)]
    else:
        fld, ds, x0, x1, x2 = field("D, k0, k1, k2", QQ)
        kps = [x0, x1, x2, -(x0 + x1 + x2)]
    full = (1 << n) - 1
    ks = [sum((kps[r] for r in range(n) if (m >> r) & 1), fld.zero) for m in range(1 << n)]

    p_vecs = [{n + r: fld.one} for r in range(n - 1)]
    p_vecs.append({n + r: -fld.one for r in range(n - 1)})
    ps = []
    for m in range(1 << n):
        d = {}
        for r in range(n):
            if (m >> r) & 1:
                for u, c in p_vecs[r].items():
                    nv = d.get(u, fld.zero) + c
                    if nv:
                        d[u] = nv
                    else:
                        d.pop(u, None)
        ps.append(d)

    def sc_const(c):
        return {(): c} if c else {}

    def sc_atom(u, v):
        if u == v and u < n:
            return {}
        if u > v:
            u, v = v, u
        return {((u, v),): fld.one}

    def sc_iadd(out, b, s=None):
        if s is None:
            for m, c in b.items():
                nc = out.get(m, fld.zero) + c
                if nc:
                    out[m] = nc
                else:
                    out.pop(m, None)
        elif s:
            for m, c in b.items():
                nc = out.get(m, fld.zero) + c * s
                if nc:
                    out[m] = nc
                else:
                    out.pop(m, None)

    def sc_add(a, b):
        out = dict(a)
        sc_iadd(out, b)
        return out

    def sc_scale(s, a):
        if not s or not a:
            return {}
        return {m: c * s for m, c in a.items()}

    def sc_mul(a, b):
        if not a or not b:
            return {}
        out = {}
        for m1, c1 in a.items():
            for m2, c2 in b.items():
                m = tuple(sorted(m1 + m2))
                nc = out.get(m, fld.zero) + c1 * c2
                if nc:
                    out[m] = nc
                else:
                    out.pop(m, None)
        return out

    def v_from_p(pv):
        return {u: sc_const(c) for u, c in pv.items()}

    def v_iadd(out, b, s=None):
        for u, sc in b.items():
            if u not in out:
                out[u] = {}
            sc_iadd(out[u], sc, s)
            if not out[u]:
                del out[u]

    def v_smul(sc, vec):
        if not sc or not vec:
            return {}
        out = {}
        for u, sv in vec.items():
            p = sc_mul(sc, sv)
            if p:
                out[u] = p
        return out

    def v_dot(u_vec, v_vec):
        out = {}
        for u, su in u_vec.items():
            for v, sv in v_vec.items():
                at = sc_atom(u, v)
                if at:
                    sc_iadd(out, sc_mul(sc_mul(su, sv), at))
        return out

    def mat_iadd(out, b, s=None):
        for k, sc in b.items():
            if k not in out:
                out[k] = {}
            sc_iadd(out[k], sc, s)
            if not out[k]:
                del out[k]

    def mat_smul(sc, mat):
        if not sc or not mat:
            return {}
        out = {}
        for k, sm in mat.items():
            p = sc_mul(sc, sm)
            if p:
                out[k] = p
        return out

    def mat_scale(s, mat):
        if not s or not mat:
            return {}
        return {k: sc_scale(s, sm) for k, sm in mat.items()}

    def mat_mul(a, b):
        out = {}
        for k1, s1 in a.items():
            for k2, s2 in b.items():
                if k1 is None:
                    nk = k2
                    p = sc_mul(s1, s2)
                elif k2 is None:
                    nk = k1
                    p = sc_mul(s1, s2)
                else:
                    at = sc_atom(k1[1], k2[0])
                    if not at:
                        continue
                    nk = (k1[0], k2[1])
                    p = sc_mul(sc_mul(s1, s2), at)
                if p:
                    if nk not in out:
                        out[nk] = {}
                    sc_iadd(out[nk], p)
                    if not out[nk]:
                        del out[nk]
        return out

    def mat_tr(mat):
        out = {}
        for k, sm in mat.items():
            if k is None:
                sc_iadd(out, sm, ds)
            else:
                at = sc_atom(k[0], k[1])
                if at:
                    sc_iadd(out, sc_mul(sm, at))
        return out

    def mat_tr_sig(mat):
        out = {}
        for k, sm in mat.items():
            if k is None:
                at = {((99, 99),): fld.one}
            else:
                u, v = k
                if u > v:
                    u, v = v, u
                at = {((100 + u, 100 + v),): fld.one}
            sc_iadd(out, sc_mul(sm, at))
        return out

    def mat_vec(mat, vec):
        out = {}
        for k, sm in mat.items():
            if k is None:
                v_iadd(out, v_smul(sm, vec))
            else:
                u, v = k
                acc = {}
                for w, sw in vec.items():
                    at = sc_atom(v, w)
                    if at:
                        sc_iadd(acc, sc_mul(sm, sc_mul(sw, at)))
                if acc:
                    if u not in out:
                        out[u] = {}
                    sc_iadd(out[u], acc)
                    if not out[u]:
                        del out[u]
        return out

    def vec_mat(vec, mat):
        out = {}
        for k, sm in mat.items():
            if k is None:
                v_iadd(out, v_smul(sm, vec))
            else:
                u, v = k
                acc = {}
                for w, sw in vec.items():
                    at = sc_atom(w, u)
                    if at:
                        sc_iadd(acc, sc_mul(sm, sc_mul(sw, at)))
                if acc:
                    if v not in out:
                        out[v] = {}
                    sc_iadd(out[v], acc)
                    if not out[v]:
                        del out[v]
        return out

    def mat_t(mat):
        return {(None if k is None else (k[1], k[0])): dict(sm) for k, sm in mat.items()}

    def mat_frob(a, b):
        return mat_tr(mat_mul(a, mat_t(b)))

    def ms_mul(a, b, mul_fn, iadd_fn):
        out = {}
        for m1, v1 in a.items():
            for m2, v2 in b.items():
                if (m1 & m2) == 0:
                    m = m1 | m2
                    p = mul_fn(v1, v2)
                    if p:
                        if m not in out:
                            out[m] = {}
                        iadd_fn(out[m], p)
                        if not out[m]:
                            del out[m]
        return out

    def ms_iadd(out, b, iadd_fn, s=None):
        for m, v in b.items():
            if m not in out:
                out[m] = {}
            iadd_fn(out[m], v, s)
            if not out[m]:
                del out[m]

    pv_list = [v_from_p(p_vecs[r]) for r in range(n)]
    psv = [v_from_p(ps[m]) for m in range(1 << n)]
    # For n=2 and n=3, use arbitrary independent off-shell d_U frequencies w_r (atoms (200+r, 200+r)).
    if n in (2, 3):
        kms = [{((200 + r, 200 + r),): fld.one} for r in range(n)]
    else:
        kms = [sc_scale(fld.one / (2 * kps[r]), v_dot(pv_list[r], pv_list[r])) for r in range(n)]
    kms_mask = []
    for m in range(1 << n):
        acc = {}
        for r in range(n):
            if (m >> r) & 1:
                sc_iadd(acc, kms[r])
        kms_mask.append(acc)

    h = {1 << r: {(r, r): sc_const(fld.one)} for r in range(n)}
    gh = {0: {None: sc_const(fld.one)}}
    ghi = {0: {None: sc_const(fld.one)}}
    hp = {0: {None: sc_const(fld.one)}}
    fc = 1
    for deg in range(1, n + 1):
        hp = ms_mul(hp, h, mat_mul, mat_iadd)
        fc *= deg
        ms_iadd(gh, hp, mat_iadd, fld(QQ(1, fc)))
        ms_iadd(ghi, hp, mat_iadd, fld(QQ((-1) ** deg, fc)))

    dv_gh = {m: mat_scale(ks[m], mat) for m, mat in gh.items() if m and ks[m]}
    du_gh = {m: mat_smul(kms_mask[m], mat) for m, mat in gh.items() if m}
    jp = ms_mul(ghi, dv_gh, mat_mul, mat_iadd)
    jm = ms_mul(ghi, du_gh, mat_mul, mat_iadd)
    for m, mat in jp.items():
        require(len(mat_tr(mat)) == 0, f"n={n} tr(J_+) = 0 at mask {m}")

    jp2 = ms_mul(jp, jp, mat_mul, mat_iadd)
    tr_jp2 = {m: v for m, mat in jp2.items() if (v := mat_tr(mat))}
    phi = {}
    for m, v in tr_jp2.items():
        if m.bit_count() == 3:
            raise RuntimeError(f"n={n}: tr(J_+^2) nonzero at degree 3 mask {m}")
        if m != full:
            phi[m] = sc_scale(-fld.one / (2 * ds * ks[m] ** 2), v)

    def s_exp(a, c):
        out = {0: sc_const(fld.one)}
        ap = {0: sc_const(fld.one)}
        fc_ = 1
        for deg in range(1, n + 1):
            ap = ms_mul(ap, a, sc_mul, sc_iadd)
            if not ap:
                break
            fc_ *= deg
            ms_iadd(out, ap, sc_iadd, c ** deg * fld(QQ(1, fc_)))
        return out

    sg = s_exp(phi, ds * fld(QQ(1, 2)))
    sgi = s_exp(phi, -ds * fld(QQ(1, 2)))
    gt = ms_mul(s_exp(phi, fld.one), gh, mat_smul, mat_iadd)
    gti = ms_mul(s_exp(phi, -fld.one), ghi, mat_smul, mat_iadd)
    dv_phi = {m: sc_scale(ks[m], v) for m, v in phi.items() if ks[m]}
    du_phi = {m: sc_mul(kms_mask[m], v) for m, v in phi.items()}

    kt = {m: dict(mat) for m, mat in jp.items()}
    for m, v in dv_phi.items():
        if m not in kt:
            kt[m] = {}
        mat_iadd(kt[m], {None: v})
    tr_kt = {m: sc_scale(ds, v) for m, v in dv_phi.items()}

    # Verify R_vv = 0 for all proper masks (with i^2 = -1 stripped: -(1/2) d_v k - (1/4) tr(K^2))
    kt2 = ms_mul(kt, kt, mat_mul, mat_iadd)
    tr_kt2 = {m: mat_tr(mat) for m, mat in kt2.items()}
    rvv_stripped = {}
    for m, v in tr_kt.items():
        if ks[m]:
            ms_iadd(rvv_stripped, {m: sc_scale(ks[m], v)}, sc_iadd, fld(QQ(-1, 2)))
    ms_iadd(rvv_stripped, tr_kt2, sc_iadd, fld(QQ(-1, 4)))
    for m in range(1, full):
        require(len(rvv_stripped.get(m, {})) == 0, f"n={n} R_vv = 0 at mask {m}")

    # Verify Brinkmann H-part cancellation: L_U|_H + sG * (-H) * R_vv == 0 at full mask.
    # With i^2 = -1: real L_U|_H / H = +(1/4) sG (tr(K^2) - k^2), real (-sG R_vv) = +sG rvv_stripped
    k_sq = ms_mul(tr_kt, tr_kt, sc_mul, sc_iadd)
    h_full = {}
    for m1, s1 in sg.items():
        m2 = full ^ m1
        if m2 in tr_kt2:
            sc_iadd(h_full, sc_mul(s1, tr_kt2[m2]), fld(QQ(1, 4)))
        if m2 in k_sq:
            sc_iadd(h_full, sc_mul(s1, k_sq[m2]), fld(QQ(-1, 4)))
        if m2 in rvv_stripped:
            sc_iadd(h_full, sc_mul(s1, rvv_stripped[m2]), fld.one)
    require(len(h_full) == 0, f"n={n} Brinkmann H-part cancellation at full mask")

    # L_B
    kt_gti = ms_mul(kt, gti, mat_mul, mat_iadd)
    tr_kt_gti = ms_mul(tr_kt, gti, mat_smul, mat_iadd)
    tmp = {}
    ms_iadd(tmp, kt_gti, mat_iadd, fld(QQ(1, 2)))
    ms_iadd(tmp, tr_kt_gti, mat_iadd, fld(QQ(-1, 2)))
    p_mat = ms_mul(sg, tmp, mat_smul, mat_iadd)

    tmp2 = {}
    ms_iadd(tmp2, kt, mat_iadd, fld(QQ(1, 2)))
    for m, v in tr_kt.items():
        if m not in tmp2:
            tmp2[m] = {}
        mat_iadd(tmp2[m], {None: v}, fld(QQ(-1, 2)))
    pg = ms_mul(sg, tmp2, mat_smul, mat_iadd)

    j_cur = {}
    for m1, pm in p_mat.items():
        for m2, gm in gt.items():
            if m2 == 0 or (m1 & m2) != 0 or (m1 | m2) == full:
                continue
            fr = mat_frob(pm, gm)
            if fr:
                m = m1 | m2
                if m not in j_cur:
                    j_cur[m] = {}
                v_iadd(j_cur[m], v_smul(fr, psv[m2]))
    for m, pgm in pg.items():
        if m == 0 or m == full:
            continue
        if m not in j_cur:
            j_cur[m] = {}
        v_iadd(j_cur[m], vec_mat(psv[m], pgm), fld(-2))
    w_cur = {m: {u: sc_scale(fld.one / ks[m], sc) for u, sc in vec.items()} for m, vec in j_cur.items() if vec}
    qinv = ms_mul(sgi, gti, mat_smul, mat_iadd)
    lb_full = {}
    for m1, qm_ in qinv.items():
        for m2, w2 in w_cur.items():
            if (m1 & m2) != 0:
                continue
            w3 = w_cur.get(full ^ (m1 | m2))
            if w3:
                sc_iadd(lb_full, v_dot(w2, mat_vec(qm_, w3)), fld(QQ(1, 2)))

    # L_R = sG * R_GG (factor -1 from i^2)
    sgti = ms_mul(sg, gti, mat_smul, mat_iadd)
    sgt = ms_mul(sg, gt, mat_smul, mat_iadd)
    lr_full = {}
    for m1, m_1 in sgti.items():
        for m2, m_2 in gt.items():
            if m2 == 0 or (m1 & m2) != 0:
                continue
            m3 = full ^ (m1 | m2)
            if m3 == 0 or m3 not in gti:
                continue
            pp = v_dot(psv[m2], mat_vec(m_1, psv[m3]))
            if pp:
                fr = mat_frob(m_2, gti[m3])
                if fr:
                    sc_iadd(lr_full, sc_mul(pp, fr), fld(QQ(-1, 4)))
        for m2, f2 in phi.items():
            if (m1 & m2) != 0:
                continue
            f3 = phi.get(full ^ (m1 | m2))
            if f3:
                pp = v_dot(psv[m2], mat_vec(m_1, psv[full ^ (m1 | m2)]))
                if pp:
                    sc_iadd(lr_full, sc_mul(pp, sc_mul(f2, f3)), -ds ** 2 * fld(QQ(1, 4)))
    for m1, m_1 in sgt.items():
        for m2, m_2 in gti.items():
            if m2 == 0 or (m1 & m2) != 0:
                continue
            m3 = full ^ (m1 | m2)
            if m3 == 0 or m3 not in gti:
                continue
            u2 = mat_vec(m_2, psv[m3])
            u3 = mat_vec(gti[m3], psv[m2])
            if u2 and u3:
                sc_iadd(lr_full, v_dot(u2, mat_vec(m_1, u3)), fld(QQ(-1, 2)))
    for m1, s1 in sg.items():
        for m2, m_2 in gti.items():
            if m2 == 0 or (m1 & m2) != 0:
                continue
            m3 = full ^ (m1 | m2)
            f3 = phi.get(m3)
            if f3:
                pp = v_dot(psv[m2], mat_vec(m_2, psv[m3]))
                if pp:
                    sc_iadd(lr_full, sc_mul(s1, sc_mul(pp, f3)), -ds * fld(QQ(1, 2)))

    # L_U (non-sigma, theta=0; factor -1 from i^2)
    lu_full = {}
    for m1, s1 in sg.items():
        for m2, a2 in dv_phi.items():
            if (m1 & m2) != 0:
                continue
            a3 = du_phi.get(full ^ (m1 | m2))
            if a3:
                sc_iadd(lu_full, sc_mul(s1, sc_mul(a2, a3)), ds * (ds - 1) * fld(QQ(1, 2)))
        for m2, m_2 in jp.items():
            if (m1 & m2) != 0:
                continue
            m_3 = jm.get(full ^ (m1 | m2))
            if m_3:
                sc_iadd(lu_full, sc_mul(s1, mat_tr(mat_mul(m_2, m_3))), fld(QQ(-1, 2)))

    # ER sigma part of L_U (divided by i)
    lu_sig = {}
    for m1, s1 in sg.items():
        m2 = full ^ m1
        if m2 in jp:
            sc_iadd(lu_sig, sc_mul(s1, mat_tr_sig(jp[m2])), -fld.one)
        if m2 in dv_phi:
            sc_iadd(lu_sig, sc_mul(sc_mul(s1, dv_phi[m2]), {((99, 99),): fld.one}), ds - 1)

    # ER theta part of L_U from d_U h_r = (theta/2) h_r (divided by i * theta)
    du_gh_th = {m: mat_scale(fld(QQ(m.bit_count(), 2)), mat) for m, mat in gh.items() if m}
    jm_th = ms_mul(ghi, du_gh_th, mat_mul, mat_iadd)
    lu_th = {}
    for m1, s1 in sg.items():
        for m2, a2 in dv_phi.items():
            if (m1 & m2) != 0:
                continue
            m3 = full ^ (m1 | m2)
            if m3 in phi:
                sc_iadd(lu_th, sc_mul(s1, sc_mul(a2, phi[m3])), -ds * (ds - 1) * fld(QQ(m3.bit_count(), 4)))
        for m2, m_2 in jp.items():
            if (m1 & m2) != 0:
                continue
            m_3 = jm_th.get(full ^ (m1 | m2))
            if m_3:
                sc_iadd(lu_th, sc_mul(s1, mat_tr(mat_mul(m_2, m_3))), fld(QQ(1, 2)))

    v_p = {}
    sc_iadd(v_p, lu_full)
    sc_iadd(v_p, lb_full)
    sc_iadd(v_p, lr_full)

    ed = lambda a, b: sc_scale(-fld.one, sc_atom(a, b))
    ep_dot = lambda a, vec: v_dot({a: sc_const(fld.one)}, vec)

    def q_vec(a, b):
        out = {}
        v_iadd(out, pv_list[b], kps[a])
        v_iadd(out, pv_list[a], -kps[b])
        return out

    if n == 2:
        # Multilinear L_2(h_0, h_1) = (e0.e1)^2 * [ -(1/2)(k0 w1 + k1 w0) - (1/2) p0^2 ]
        e01_sq = sc_mul(sc_atom(0, 1), sc_atom(0, 1))
        kin = {}
        sc_iadd(kin, kms[1], -kps[0] * fld(QQ(1, 2)))
        sc_iadd(kin, kms[0], -kps[1] * fld(QQ(1, 2)))
        sc_iadd(kin, v_dot(pv_list[0], pv_list[0]), fld(QQ(-1, 2)))
        diff2 = dict(v_p)
        sc_iadd(diff2, sc_mul(e01_sq, kin), -fld.one)
        require(len(diff2) == 0, "n=2 L_2 exact")
        require(len(lu_sig) == 0 and len(lu_th) == 0, "n=2 L_U sigma/theta = 0")
        return len(v_p), 0

    if n == 3:
        require(len(lu_full) == 0, "n=3 L_U = 0 for arbitrary off-shell w_0, w_1, w_2")
        require(len(rvv_stripped.get(full, {})) == 0, "n=3 R_vv(full) = 0")
        q01 = q_vec(0, 1)
        c_vec = {a: sc_scale(fld.one / kps[a], ed(b, c)) for a, b, c in ((0, 1, 2), (1, 2, 0), (2, 0, 1))}
        f3 = v_dot(c_vec, q01)
        diff_p = dict(v_p)
        sc_iadd(diff_p, sc_mul(f3, f3), fld(QQ(-1, 2)))
        require(len(diff_p) == 0, "n=3 V_p = (1/2) F_3^2")
        ref_sig = {}
        for u, su in c_vec.items():
            for v, sv in c_vec.items():
                uu, vv = (u, v) if u <= v else (v, u)
                sc_iadd(ref_sig, sc_mul(sc_mul(su, sv), {((100 + uu, 100 + vv),): fld.one}), kps[0] * kps[1] * kps[2] * fld(QQ(1, 2)))
        diff_sig = dict(lu_sig)
        sc_iadd(diff_sig, ref_sig, -fld.one)
        require(len(diff_sig) == 0, "n=3 LU_sig = (i/2) k0 k1 k2 sigma(C,C)")
        require(len(lu_th) == 0, "n=3 LU_th = 0")
        require(len(v_dot(c_vec, c_vec)) == 0, "n=3 C.C = 0")
        return len(v_p), len(ref_sig)

    # n == 4
    c_op = {}
    k_over_i = {}
    jac_uu = {}
    ssum_uu = {}
    for sgn, (a, b, c, d) in ((1, (0, 1, 2, 3)), (-1, (0, 2, 1, 3)), (1, (0, 3, 1, 2))):
        ka, kb, kc, kd = kps[a], kps[b], kps[c], kps[d]
        kab = ka + kb
        kcd = kc + kd
        qab = q_vec(a, b)
        qcd = q_vec(c, d)
        sab = sc_scale(fld.one / (ka * kb), v_dot(qab, qab))
        scd = sc_scale(fld.one / (kc * kd), v_dot(qcd, qcd))
        savg = sc_scale(fld(QQ(1, 2)), sc_add(sab, scd))
        eab, ecd = ed(a, b), ed(c, d)
        eac, ebd = ed(a, c), ed(b, d)
        ead, ebc = ed(a, d), ed(b, c)

        def v_c(i, j, ki, kj, kij, qv, eij):
            out = {}
            v_iadd(out, {j: sc_scale(-fld.one / ki, ep_dot(i, qv))})
            v_iadd(out, {i: sc_scale(-fld.one / kj, ep_dot(j, qv))})
            v_iadd(out, v_smul(sc_scale(-fld.one / kij, eij), qv))
            return out

        va = v_c(a, b, ka, kb, kab, qab, eab)
        vc = v_c(c, d, kc, kd, kcd, qcd, ecd)
        ll = {}
        sc_iadd(ll, sc_mul(eab, ecd), (ka - kb) * (kc - kd) / (2 * kab ** 2))
        sc_iadd(ll, sc_mul(eac, ebd), fld(QQ(-1, 2)))
        sc_iadd(ll, sc_mul(ead, ebc), fld(QQ(1, 2)))
        e4 = sc_mul(sc_mul(eab, eab), sc_mul(ecd, ecd))
        sc_iadd(c_op, sc_mul(e4, savg), fld(16) * ka * kb * kc * kd / (ds * kab ** 4))
        sc_iadd(c_op, sc_mul(ll, v_dot(va, vc)), fld(16))
        sc_iadd(c_op, sc_mul(sc_mul(ll, ll), savg), fld(4))
        sc_iadd(k_over_i, e4, fld(-4) * (ka * kb - kc * kd) / kab)
        # Coincident-point Jacobi and sum of s_avg (for all-D GGT invariance)
        sc_iadd(jac_uu, v_dot(va, vc), fld(4 * sgn))
        sc_iadd(jac_uu, sc_mul(ll, savg), fld(2 * sgn))
        sc_iadd(ssum_uu, savg, fld.one)
        # Also verify s_ab - s_cd = 2 k_ab F_4'
        ds_chk = dict(sab)
        sc_iadd(ds_chk, scd, -fld.one)
        sc_iadd(ds_chk, kms_mask[full], -2 * kab)
        require(len(ds_chk) == 0, f"s_ab - s_cd = 2 k_ab F_4' ({a},{b}|{c},{d})")

    diff_p = sc_scale(fld(-32), v_p)
    sc_iadd(diff_p, c_op, -fld.one)
    sc_iadd(diff_p, sc_mul(k_over_i, kms_mask[full]), fld.one)
    diff_th = sc_scale(fld(-32), lu_th)
    sc_iadd(diff_th, k_over_i, -fld.one)
    require(len(diff_p) == 0, "n=4 -32 V_p - c_op + (K/i) F_4' = 0")
    require(len(diff_th) == 0, "n=4 -32 LU_th/i - K/i = 0")
    require(len(lu_sig) == 0, "n=4 LU_sig = 0")
    require(len(jac_uu) == 0, "all-D n_s(u,u) - n_t(u,u) + n_u(u,u) = 0")
    require(len(ssum_uu) == 0, "all-D sum_l s_avg = 0")
    return len(v_p), len(c_op)


def section4_all_d_proof() -> None:
    print("[4] Index-free all-D symbolic proof over QQ(D, k_+) (V_2, V_3, V_4, GGT)")
    _run_all_d(2)
    m3_p, m3_s = _run_all_d(3)
    m4_p, m4_c = _run_all_d(4)
    print(f"  PASS: V_2, off-shell V_3 ({m3_p} p-mon, {m3_s} sig-mon), V_4 ({m4_p} V_p-mon, {m4_c} c_op-mon), phi_3=0, H-cancel, all-D GGT")


# ---------------------------------------------------------------------------
# Section 5: Field-redefinition and ABKR-gauge cross-checks (D=2, free sigma)
# ---------------------------------------------------------------------------
def _c_op_val(kps, ps, epss):
    dim = len(ps[0])
    tot = S0
    for a, b, c, d in ((0, 1, 2, 3), (0, 2, 1, 3), (0, 3, 1, 2)):
        ka, kb, kc, kd = kps[a], kps[b], kps[c], kps[d]
        kab, kcd = ka + kb, kc + kd
        ea, eb, ec, ed_ = epss[a], epss[b], epss[c], epss[d]
        qab = [ka * ps[b][m] - kb * ps[a][m] for m in range(dim)]
        qcd = [kc * ps[d][m] - kd * ps[c][m] for m in range(dim)]
        savg = (td_r(qab, qab) / (ka * kb) + td_r(qcd, qcd) / (kc * kd)) / 2
        cab = c_tensor(ka, kb, ea, eb)
        ccd = c_tensor(kc, kd, ec, ed_)
        va = [sum((cab[i][m] * qab[m] for m in range(dim)), S0) for i in range(dim)]
        vc = [sum((ccd[i][m] * qcd[m] for m in range(dim)), S0) for i in range(dim)]
        ll = R(1, 2) * (
            ed_r(ea, eb) * ed_r(ec, ed_) * (ka - kb) * (kc - kd) / kab ** 2
            - (ed_r(ea, ec) * ed_r(eb, ed_) - ed_r(ea, ed_) * ed_r(eb, ec))
        )
        tot += R(16, dim) * ed_r(ea, eb) ** 2 * ed_r(ec, ed_) ** 2 * (ka * kb * kc * kd / kab ** 4) * savg
        tot += 16 * ll * td_r(va, vc) + 4 * ll ** 2 * savg
    return sp.expand(tot)


def _d2_vertex_alt(kps, ps, ws, h_mats, sigma, gauge: str):
    n = len(kps)
    full = (1 << n) - 1
    ks = [sum((kps[r] for r in range(n) if (m >> r) & 1), S0) for m in range(1 << n)]
    ps_m = [[sum((ps[r][a] for r in range(n) if (m >> r) & 1), S0) for a in range(2)] for m in range(1 << n)]
    ws_m = [sum((ws[r] for r in range(n) if (m >> r) & 1), S0) for m in range(1 << n)]

    def s_add(a, b):
        out = dict(a)
        for m, v in b.items():
            nv = out.get(m, S0) + v
            if nv == 0:
                out.pop(m, None)
            else:
                out[m] = nv
        return out

    def s_sub(a, b):
        out = dict(a)
        for m, v in b.items():
            nv = out.get(m, S0) - v
            if nv == 0:
                out.pop(m, None)
            else:
                out[m] = nv
        return out

    def s_sc(c, a):
        return {} if c == 0 else {m: c * v for m, v in a.items()}

    def s_mul(a, b):
        out = {}
        for m1, v1 in a.items():
            for m2, v2 in b.items():
                if (m1 & m2) == 0:
                    m = m1 | m2
                    out[m] = out.get(m, S0) + v1 * v2
        return {m: ev for m, v in out.items() if (ev := sp.expand(v)) != 0}

    s_dv = lambda a: {m: sp.expand(I * ks[m] * v) for m, v in a.items() if m != 0 and ks[m] != 0}
    s_dvi = lambda a: {m: sp.expand(v / (I * ks[m])) for m, v in a.items() if m != 0 and m != full}
    s_da = lambda a, idx: {m: sp.expand(I * ps_m[m][idx] * v) for m, v in a.items() if m != 0 and ps_m[m][idx] != 0}
    s_du = lambda a: {m: sp.expand(ws_m[m] * v) for m, v in a.items() if m != 0}

    def s_pow1(a, alpha):
        x = {m: v for m, v in a.items() if m != 0}
        out = {0: S1}
        xp = {0: S1}
        coeff = S1
        for deg in range(1, n + 1):
            xp = s_mul(xp, x)
            if not xp:
                break
            coeff = coeff * (alpha - deg + 1) / deg
            out = s_add(out, s_sc(coeff, xp))
        return out

    m_eye = lambda: [[({0: S1} if i == j else {}) for j in range(2)] for i in range(2)]
    m_add = lambda a, b: [[s_add(a[i][j], b[i][j]) for j in range(2)] for i in range(2)]
    m_sub = lambda a, b: [[s_sub(a[i][j], b[i][j]) for j in range(2)] for i in range(2)]
    m_sc = lambda c, a: [[s_sc(c, a[i][j]) for j in range(2)] for i in range(2)]
    m_sm = lambda s, a: [[s_mul(s, a[i][j]) for j in range(2)] for i in range(2)]
    m_mul = lambda a, b: [[s_add(s_mul(a[i][0], b[0][j]), s_mul(a[i][1], b[1][j])) for j in range(2)] for i in range(2)]
    m_tr = lambda a: s_add(a[0][0], a[1][1])
    m_map = lambda fn, a: [[fn(a[i][j]) for j in range(2)] for i in range(2)]
    sig_m = [[({0: sigma[i][j]} if sigma[i][j] != 0 else {}) for j in range(2)] for i in range(2)]

    h = [[{} for _ in range(2)] for _ in range(2)]
    for r in range(n):
        for i in range(2):
            for j in range(2):
                if h_mats[r][i][j] != 0:
                    h[i][j][1 << r] = h_mats[r][i][j]

    if gauge == "ABKR":
        gh, ghi, hp, fc = m_eye(), m_eye(), m_eye(), 1
        for deg in range(1, n + 1):
            hp = m_mul(hp, h)
            fc *= deg
            gh = m_add(gh, m_sc(R(1, fc), hp))
            ghi = m_add(ghi, m_sc(R((-1) ** deg, fc), hp))
        jp = m_mul(ghi, m_map(s_dv, gh))
        jm = m_mul(ghi, m_map(s_du, gh))
        tr_jp2 = m_tr(m_mul(jp, jp))
        psi = {}
        for deg in range(1, n):
            dvp = s_dv(psi)
            rhs = s_sub(s_sc(R(1, 2), s_mul(dvp, dvp)), s_sc(R(1, 4), tr_jp2))
            for m, v in rhs.items():
                if m.bit_count() == deg and (ev := sp.expand(v)) != 0:
                    psi[m] = sp.expand(ev / (I * ks[m]) ** 2)
        epsi = s_add({0: S1}, s_add(psi, s_sc(R(1, 2), s_mul(psi, psi))))
        empsi = s_add({0: S1}, s_add(s_sc(-S1, psi), s_sc(R(1, 2), s_mul(psi, psi))))
        dvp, dup = s_dv(psi), s_du(psi)
        da_gh = [m_map(lambda a, idx=idx: s_da(a, idx), gh) for idx in range(2)]
        pm = m_sm(epsi, m_sc(R(1, 2), m_mul(jp, ghi)))
        pg = m_sm(epsi, m_sc(R(1, 2), jp))
        jc = []
        for c in range(2):
            acc = {}
            for a in range(2):
                for b in range(2):
                    acc = s_add(acc, s_mul(pm[a][b], da_gh[c][a][b]))
                acc = s_sub(acc, s_sc(2, s_da(pg[a][c], a)))
            acc = s_add(acc, s_sc(2, s_da(s_mul(epsi, dvp), c)))
            acc = s_sub(acc, s_sc(3, s_mul(epsi, s_mul(s_da(psi, c), dvp))))
            jc.append(acc)
        wc = [s_dvi(jc[c]) for c in range(2)]
        qinv = m_sm(empsi, ghi)
        lb = {}
        for a in range(2):
            for c in range(2):
                lb = s_sub(lb, s_sc(R(1, 2), s_mul(qinv[a][c], s_mul(wc[a], wc[c]))))
        mpu = m_sub(jm, m_add(sig_m, m_mul(m_mul(ghi, sig_m), gh)))
        lu = s_mul(epsi, s_sub(s_sc(R(1, 2), m_tr(m_mul(jp, mpu))), s_sc(3, s_mul(dup, dvp))))
        gam = [[[{} for _ in range(2)] for _ in range(2)] for _ in range(2)]
        for r in range(2):
            for a in range(2):
                for b in range(a, 2):
                    acc = {}
                    for s in range(2):
                        acc = s_add(acc, s_mul(ghi[r][s], s_sub(s_add(da_gh[a][s][b], da_gh[b][s][a]), da_gh[s][a][b])))
                    gam[r][a][b] = gam[r][b][a] = s_sc(R(1, 2), acc)
        rg = {}
        for a in range(2):
            for b in range(2):
                rab = {}
                for r in range(2):
                    rab = s_add(rab, s_da(gam[r][a][b], r))
                    for s in range(2):
                        rab = s_sub(rab, s_mul(gam[r][b][s], gam[s][a][r]))
                rg = s_add(rg, s_mul(ghi[a][b], rab))
        lr = s_mul(epsi, rg)
        for a in range(2):
            for b in range(2):
                lr = s_add(lr, s_sc(R(3, 2), s_mul(epsi, s_mul(ghi[a][b], s_mul(s_da(psi, a), s_da(psi, b))))))
        return sp.expand(lu.get(full, S0) + lb.get(full, S0) + lr.get(full, S0))

    def build_gt(phi_):
        base = m_add(m_eye(), h)
        if gauge == "quad":
            base = m_add(base, m_sc(3, m_mul(h, h)))
        elif gauge == "cubic":
            base = m_add(base, m_sc(2, m_mul(m_mul(h, h), h)))
        return m_add(base, m_sm(phi_, m_eye()))

    def m_inv2(a):
        det = s_sub(s_mul(a[0][0], a[1][1]), s_mul(a[0][1], a[1][0]))
        di = s_pow1(det, -S1)
        return m_sm(di, [[a[1][1], s_sc(-S1, a[0][1])], [s_sc(-S1, a[1][0]), a[0][0]]]), det

    phi = {}
    for deg in range(1, n):
        gt = build_gt(phi)
        gti, _ = m_inv2(gt)
        kt = m_mul(gti, m_map(s_dv, gt))
        rvv = s_sub(s_sc(R(-1, 2), s_dv(m_tr(kt))), s_sc(R(1, 4), m_tr(m_mul(kt, kt))))
        for m, v in rvv.items():
            if m.bit_count() == deg and (ev := sp.expand(v)) != 0:
                phi[m] = sp.expand(ev / (I * ks[m]) ** 2)
    gt = build_gt(phi)
    gti, det_gt = m_inv2(gt)
    sg, sgi = s_pow1(det_gt, R(1, 2)), s_pow1(det_gt, R(-1, 2))
    kt = m_mul(gti, m_map(s_dv, gt))
    tr_kt = m_tr(kt)
    rvv = s_sub(s_sc(R(-1, 2), s_dv(tr_kt)), s_sc(R(1, 4), m_tr(m_mul(kt, kt))))
    for m, v in rvv.items():
        if m != full:
            require_sp_zero(sp.expand(v), f"{gauge} R_vv mask {m}")
    pm = m_sm(sg, m_sc(R(1, 2), m_sub(m_mul(kt, gti), m_sm(tr_kt, gti))))
    pg = m_sm(sg, m_sc(R(1, 2), m_sub(kt, m_sm(tr_kt, m_eye()))))
    da_gt = [m_map(lambda a, idx=idx: s_da(a, idx), gt) for idx in range(2)]
    jc = []
    for c in range(2):
        acc = {}
        for a in range(2):
            for b in range(2):
                acc = s_add(acc, s_mul(pm[a][b], da_gt[c][a][b]))
            acc = s_sub(acc, s_sc(2, s_da(pg[a][c], a)))
        jc.append(acc)
    wc = [s_dvi(jc[c]) for c in range(2)]
    qinv = m_sm(sgi, gti)
    lb = {}
    for a in range(2):
        for c in range(2):
            lb = s_sub(lb, s_sc(R(1, 2), s_mul(qinv[a][c], s_mul(wc[a], wc[c]))))
    mtu = m_sub(m_mul(gti, m_map(s_du, gt)), m_add(sig_m, m_mul(m_mul(gti, sig_m), gt)))
    lu = s_mul(sg, s_sc(R(1, 2), s_sub(m_tr(m_mul(kt, mtu)), s_mul(tr_kt, m_tr(mtu)))))
    return sp.expand(lu.get(full, S0) + lb.get(full, S0))


def section5_gauge_crosschecks() -> None:
    print("[5] Field-redefinition and ABKR-gauge cross-checks (D=2, free sigma)")
    s11, s12, s22 = sp.symbols("s11 s12 s22")
    sig2 = [[s11, s12], [s12, s22]]
    theta = s11 + s22
    ep_p, ep_m = [S1, I], [S1, -I]
    hm = lambda e: [[e[i] * e[j] for j in range(2)] for i in range(2)]
    kps3 = [R(3), R(2), R(-5)]
    ps3 = [[R(1), R(4)], [R(-3), R(2)], [R(2), R(-6)]]
    v3_ref = _d2_vertex_alt(kps3, ps3, [S0, S0, S0], [hm(ep_p), hm(ep_p), hm(ep_m)], sig2, "linear")
    kps4 = [R(3), R(4), R(-2), R(-5)]
    epss = [ep_m, ep_m, ep_p, ep_p]
    ps_a = [[R(1), R(2)], [R(-3), R(5)], [R(4), R(-1)], [R(-2), R(-6)]]
    ps_b = [[R(2), R(-7)], [R(5), R(1)], [R(-3), R(4)], [R(-4), R(2)]]
    expected_k = {"linear": 1120 * I, "quad": 1120 * I, "cubic": 1120 * I, "ABKR": -1120 * I}
    for gname, k_exp in expected_k.items():
        v3 = _d2_vertex_alt(kps3, ps3, [S0, S0, S0], [hm(ep_p), hm(ep_p), hm(ep_m)], sig2, gname)
        require_sp_zero(sp.expand(v3 - v3_ref), f"{gname} V_3 match")
        for tag, ps in (("a", ps_a), ("b", ps_b)):
            kms = [td_r(ps[r], ps[r]) / (2 * kps4[r]) for r in range(4)]
            f4p = sum(kms, S0)
            v4 = _d2_vertex_alt(kps4, ps, [I * km + theta / 2 for km in kms], [hm(e) for e in epss], sig2, gname)
            cop = _c_op_val(kps4, ps, epss)
            require_sp_zero(sp.expand(-32 * v4 - cop - k_exp * (I * f4p + theta)), f"{gname} V_4 kin {tag}")
    print("  PASS: linear/quad/cubic (K=+1120*I) and ABKR (K=-1120*I) match V_3 and V_4 mod (i F_4' + theta)")


# ---------------------------------------------------------------------------
# Section 6: Independent 4D covariant generalized-harmonic (Goldberg) O(e1 e2)
# ---------------------------------------------------------------------------
class CQ:
    """Exact Gaussian rational Q[i] backed by flint.fmpq."""
    __slots__ = ("r", "i")

    def __init__(self, r=0, i=0):
        self.r = r if isinstance(r, fmpq) else fmpq(r)
        self.i = i if isinstance(i, fmpq) else fmpq(i)

    def __add__(self, o):
        return CQ(self.r + o.r, self.i + o.i)

    def __sub__(self, o):
        return CQ(self.r - o.r, self.i - o.i)

    def __mul__(self, o):
        if isinstance(o, CQ):
            return CQ(self.r * o.r - self.i * o.i, self.r * o.i + self.i * o.r)
        return CQ(self.r * o, self.i * o)

    def __truediv__(self, o):
        return CQ(self.r / o, self.i / o)

    def __bool__(self):
        return bool(self.r) or bool(self.i)

    def to_sympy(self):
        return R(int(self.r.numerator), int(self.r.denominator)) + I * R(int(self.i.numerator), int(self.i.denominator))


def section6_covariant_goldberg() -> None:
    print("[6] 4D covariant generalized-harmonic (Goldberg) perturbiner at O(eps1 eps2)")
    eta = [[0, 1, 0, 0], [1, 0, 0, 0], [0, 0, -1, 0], [0, 0, 0, -1]]

    # Verify 3-term Goldberg identity (-1/4, -1/8, -1/2) symbolically at g(p) = eta (40 free dg vars)
    vnames = [f"dg_{a}_{i}_{j}" for a in range(4) for i in range(4) for j in range(i, 4)]
    ctx = fmpq_mpoly_ctx.get(vnames, "lex")
    gs = ctx.gens()
    z_p = ctx.constant(0)
    half_p = ctx.constant(fmpq(1, 2))
    vmap = {}
    pos = 0
    for a in range(4):
        for i in range(4):
            for j in range(i, 4):
                vmap[(a, i, j)] = gs[pos]
                pos += 1
    dg_s = [[[vmap[(a, min(i, j), max(i, j))] for j in range(4)] for i in range(4)] for a in range(4)]
    gam_s = [
        [
            [half_p * sum((eta[r][s] * (dg_s[m][s][nu] + dg_s[nu][s][m] - dg_s[s][m][nu]) for s in range(4) if eta[r][s]), z_p) for nu in range(4)]
            for m in range(4)
        ]
        for r in range(4)
    ]
    lgg_s = -sum(
        (
            eta[m][n] * (gam_s[r][m][s] * gam_s[s][n][r] - gam_s[r][m][n] * gam_s[s][r][s])
            for m in range(4) for n in range(4) if eta[m][n] for r in range(4) for s in range(4)
        ),
        z_p,
    )
    dgt_s, df_s, tau_s = [], [], []
    for a in range(4):
        tr_a = sum((eta[i][j] * dg_s[a][i][j] for i in range(4) for j in range(4) if eta[i][j]), z_p)
        dgi_a = [
            [-sum((eta[i][p] * dg_s[a][p][q] * eta[q][j] for p in range(4) for q in range(4) if eta[i][p] and eta[q][j]), z_p) for j in range(4)]
            for i in range(4)
        ]
        dgt_a = [[dgi_a[i][j] + (half_p * tr_a * eta[i][j] if eta[i][j] else z_p) for j in range(4)] for i in range(4)]
        df_a = [[dg_s[a][i][j] - (half_p * tr_a * eta[i][j] if eta[i][j] else z_p) for j in range(4)] for i in range(4)]
        dgt_s.append(dgt_a)
        df_s.append(df_a)
        tau_s.append(sum((eta[i][j] * dgt_a[i][j] for i in range(4) for j in range(4) if eta[i][j]), z_p))
    t1_s = sum((eta[m][n] * dgt_s[m][a][b] * df_s[n][a][b] for m in range(4) for n in range(4) if eta[m][n] for a in range(4) for b in range(4)), z_p)
    t2_s = sum((eta[m][n] * tau_s[m] * tau_s[n] for m in range(4) for n in range(4) if eta[m][n]), z_p)
    t3_s = sum((eta[a][b] * dgt_s[m][a][n] * dgt_s[n][b][m] for a in range(4) for b in range(4) if eta[a][b] for m in range(4) for n in range(4)), z_p)
    require(
        lgg_s == ctx.constant(fmpq(-1, 4)) * t1_s + ctx.constant(fmpq(-1, 8)) * t2_s + ctx.constant(fmpq(-1, 2)) * t3_s,
        "Goldberg 3-term symbolic identity (GL(4)-covariant, g(p)=eta)",
    )

    # Also verify on 3 non-eta exact Fraction 1-jets
    gen = lcg_ints(77)
    for _ in range(3):
        g = [[Fr(0)] * 4 for _ in range(4)]
        for i in range(4):
            for j in range(i, 4):
                g[i][j] = g[j][i] = Fr(eta[i][j] * 15 + next(gen))
        dg = [[[Fr(0)] * 4 for _ in range(4)] for _ in range(4)]
        for a in range(4):
            for i in range(4):
                for j in range(i, 4):
                    dg[a][i][j] = dg[a][j][i] = Fr(next(gen))
        gi = fr_inv(g)
        gam = [[[Fr(1, 2) * sum((gi[r][s] * (dg[m][s][n] + dg[n][s][m] - dg[s][m][n]) for s in range(4)), Fr(0)) for n in range(4)] for m in range(4)] for r in range(4)]
        lgg = -sum((gi[m][n] * (gam[r][m][s] * gam[s][n][r] - gam[r][m][n] * gam[s][r][s]) for m in range(4) for n in range(4) for r in range(4) for s in range(4)), Fr(0))
        dgt, df, tau = [], [], []
        for a in range(4):
            tr_a = fr_tr(fr_mm(gi, dg[a]))
            dgi = fr_mm(fr_mm(gi, dg[a]), gi)
            dgt_a = [[-dgi[i][j] + Fr(1, 2) * tr_a * gi[i][j] for j in range(4)] for i in range(4)]
            df_a = [[dg[a][i][j] - Fr(1, 2) * tr_a * g[i][j] for j in range(4)] for i in range(4)]
            dgt.append(dgt_a)
            df.append(df_a)
            tau.append(sum((g[i][j] * dgt_a[i][j] for i in range(4) for j in range(4)), Fr(0)))
        t1 = sum((gi[m][n] * dgt[m][a][b] * df[n][a][b] for m in range(4) for n in range(4) for a in range(4) for b in range(4)), Fr(0))
        t2 = sum((gi[m][n] * tau[m] * tau[n] for m in range(4) for n in range(4)), Fr(0))
        t3 = sum((g[a][b] * dgt[m][a][n] * dgt[n][b][m] for a in range(4) for b in range(4) for m in range(4) for n in range(4)), Fr(0))
        require(lgg == Fr(-1, 4) * t1 + Fr(-1, 8) * t2 + Fr(-1, 2) * t3, "Goldberg non-eta")

    # Covariant perturbiner at O(eps1 eps2) on E = I + e1 E1 e^{i q1 U} + e2 E2 e^{i q2 U} + e1 e2 c12 I e^{i qm U}
    z, one, ii = CQ(0), CQ(1), CQ(0, 1)
    kps_f = [fmpq(3), fmpq(4), fmpq(-2), fmpq(-5)]
    ps_f = [[fmpq(1), fmpq(2)], [fmpq(-3), fmpq(5)], [fmpq(4), fmpq(-1)], [fmpq(-2), fmpq(-6)]]
    kms_f = [(ps_f[r][0] ** 2 + ps_f[r][1] ** 2) / (2 * kps_f[r]) for r in range(4)]
    qm_f = -sum(kms_f, fmpq(0))
    q1_f = fmpq(1)
    q2_f = qm_f - q1_f
    ks6 = [[kms_f[r], kps_f[r], ps_f[r][0], ps_f[r][1]] for r in range(4)] + [
        [q1_f, fmpq(0), fmpq(0), fmpq(0)],
        [q2_f, fmpq(0), fmpq(0), fmpq(0)],
    ]
    ks_m = [[sum((ks6[r][a] for r in range(6) if (m >> r) & 1), fmpq(0)) for a in range(4)] for m in range(64)]
    k2_m = [2 * k[0] * k[1] - k[2] * k[2] - k[3] * k[3] for k in ks_m]
    iks_m = [[CQ(0, ks_m[m][a]) for a in range(4)] for m in range(64)]
    for m in range(1, 64):
        ext = (m & 15).bit_count()
        if (ext == 1 and (m >> 4) != 0) or ext == 2:
            require(k2_m[m] != 0, f"off-shell mask {m}")

    c1, c2, c3 = fmpq(-1, 4), fmpq(-1, 8), fmpq(-1, 2)

    def s_iadd(out, b, sc=None):
        if sc is None:
            for m, v in b.items():
                if m in out:
                    nv = out[m] + v
                    if nv:
                        out[m] = nv
                    else:
                        del out[m]
                elif v:
                    out[m] = v
        else:
            for m, v in b.items():
                sv = v * sc
                if m in out:
                    nv = out[m] + sv
                    if nv:
                        out[m] = nv
                    else:
                        del out[m]
                elif sv:
                    out[m] = sv

    def s_mul(a, b, max_ext):
        out = {}
        for m1, v1 in a.items():
            for m2, v2 in b.items():
                if (m1 & m2) == 0:
                    m = m1 | m2
                    if max_ext < 4 and (m & 15).bit_count() > max_ext:
                        continue
                    pv = v1 * v2
                    if m in out:
                        nv = out[m] + pv
                        if nv:
                            out[m] = nv
                        else:
                            del out[m]
                    elif pv:
                        out[m] = pv
        return out

    s_da = lambda a, idx: {m: v * iks_m[m][idx] for m, v in a.items() if m and ks_m[m][idx]}
    m_zero = lambda: [[{} for _ in range(4)] for _ in range(4)]
    m_eta = lambda: [[({0: CQ(eta[i][j])} if eta[i][j] else {}) for j in range(4)] for i in range(4)]

    def m_mul(a, b, max_ext):
        out = m_zero()
        for i in range(4):
            for j in range(4):
                acc = {}
                for k in range(4):
                    if a[i][k] and b[k][j]:
                        s_iadd(acc, s_mul(a[i][k], b[k][j], max_ext))
                out[i][j] = acc
        return out

    def m_inv_eta(gmat, max_ext):
        fmat = m_eta()
        for deg in range(1, 7):
            for m in range(1, 64):
                if m.bit_count() != deg or (max_ext < 4 and (m & 15).bit_count() > max_ext):
                    continue
                acc = [[z] * 4 for _ in range(4)]
                sub = m
                while sub:
                    m2 = m ^ sub
                    for i in range(4):
                        for k in range(4):
                            gv = gmat[i][k].get(sub)
                            if gv:
                                for j in range(4):
                                    fv = fmat[k][j].get(m2)
                                    if fv:
                                        acc[i][j] = acc[i][j] + gv * fv
                    sub = (sub - 1) & m
                for i in range(4):
                    for j in range(4):
                        val = z
                        for k in range(4):
                            if eta[i][k] and acc[k][j]:
                                val = val - acc[k][j] * eta[i][k]
                        if val:
                            fmat[i][j][m] = val
        return fmat

    def compute_l_or_e(gmat, max_ext, need_l63=False):
        fmat = m_inv_eta(gmat, max_ext)
        dg = [[[s_da(gmat[i][j], a) for j in range(4)] for i in range(4)] for a in range(4)]
        df = [[[s_da(fmat[i][j], a) for j in range(4)] for i in range(4)] for a in range(4)]
        tau = [{} for _ in range(4)]
        for m in range(4):
            for a in range(4):
                for b in range(4):
                    if fmat[a][b] and dg[m][a][b]:
                        s_iadd(tau[m], s_mul(fmat[a][b], dg[m][a][b], max_ext))
        hvec = [{} for _ in range(4)]
        for r in range(4):
            for m in range(4):
                diff = {mk: v for mk, v in gmat[m][r].items() if (mk & 15) != 0}
                s_iadd(hvec[r], s_da(diff, m))
        if need_l63:
            def dot63(a, b):
                s = z
                for m, v in a.items():
                    w = b.get(63 ^ m)
                    if w:
                        s = s + v * w
                return s

            l63 = z
            for m in range(4):
                for n in range(4):
                    if not gmat[m][n]:
                        continue
                    pp = {}
                    for a in range(4):
                        for b in range(4):
                            if dg[m][a][b] and df[n][a][b]:
                                s_iadd(pp, s_mul(dg[m][a][b], df[n][a][b], 4))
                    l63 = l63 + dot63(gmat[m][n], pp) * c1
                    if tau[m] and tau[n]:
                        l63 = l63 + dot63(gmat[m][n], s_mul(tau[m], tau[n], 4)) * c2
            for a in range(4):
                for b in range(4):
                    if not fmat[a][b]:
                        continue
                    qq = {}
                    for m in range(4):
                        for n in range(4):
                            if dg[m][a][n] and dg[n][b][m]:
                                s_iadd(qq, s_mul(dg[m][a][n], dg[n][b][m], 4))
                    l63 = l63 + dot63(fmat[a][b], qq) * c3
            for r in range(4):
                for s in range(4):
                    if eta[r][s]:
                        l63 = l63 + dot63(hvec[r], hvec[s]) * fmpq(eta[r][s], 2)
            return l63

        eg, ef = m_zero(), m_zero()
        for m in range(4):
            for n in range(4):
                for a in range(4):
                    for b in range(4):
                        if dg[m][a][b] and df[n][a][b]:
                            s_iadd(eg[m][n], s_mul(dg[m][a][b], df[n][a][b], max_ext), c1)
                        if gmat[m][n] and df[n][a][b]:
                            s_iadd(eg[a][b], s_da(s_mul(gmat[m][n], df[n][a][b], max_ext), m), -c1)
                        if gmat[m][n] and dg[m][a][b]:
                            s_iadd(ef[a][b], s_da(s_mul(gmat[m][n], dg[m][a][b], max_ext), n), -c1)
        uvec = [{} for _ in range(4)]
        for m in range(4):
            for n in range(4):
                if tau[m] and tau[n]:
                    s_iadd(eg[m][n], s_mul(tau[m], tau[n], max_ext), c2)
                if gmat[m][n] and tau[n]:
                    s_iadd(uvec[m], s_mul(gmat[m][n], tau[n], max_ext), 2 * c2)
        for m in range(4):
            if not uvec[m]:
                continue
            for a in range(4):
                for b in range(4):
                    if dg[m][a][b]:
                        s_iadd(ef[a][b], s_mul(uvec[m], dg[m][a][b], max_ext))
                    if fmat[a][b]:
                        s_iadd(eg[a][b], s_da(s_mul(uvec[m], fmat[a][b], max_ext), m), -1)
        for m in range(4):
            for n in range(4):
                for a in range(4):
                    for b in range(4):
                        if dg[m][a][n] and dg[n][b][m]:
                            s_iadd(ef[a][b], s_mul(dg[m][a][n], dg[n][b][m], max_ext), c3)
                        if fmat[a][b] and dg[n][b][m]:
                            s_iadd(eg[a][n], s_da(s_mul(fmat[a][b], dg[n][b][m], max_ext), m), -2 * c3)
        for m in range(4):
            for r in range(4):
                for s in range(4):
                    if eta[r][s] and hvec[s]:
                        s_iadd(eg[m][r], s_da(hvec[s], m), -eta[r][s])
        feff = m_mul(m_mul(fmat, ef, max_ext), fmat, max_ext)
        eom = m_zero()
        for i in range(4):
            for j in range(4):
                acc = {}
                s_iadd(acc, eg[i][j], fmpq(1, 2))
                s_iadd(acc, eg[j][i], fmpq(1, 2))
                s_iadd(acc, feff[i][j], fmpq(-1, 2))
                s_iadd(acc, feff[j][i], fmpq(-1, 2))
                eom[i][j] = acc
        return eom

    c12_f = (q1_f * q1_f + q2_f * q2_f) / (qm_f * qm_f)
    gmat = m_eta()
    gmat[0][1][48] = gmat[1][0][48] = CQ(2 * c12_f - 2)
    gmat[2][2][16] = CQ(2)
    gmat[2][2][32] = CQ(2)
    gmat[2][2][48] = CQ(-4)
    gmat[3][3][16] = CQ(-2)
    gmat[3][3][32] = CQ(-2)
    gmat[3][3][48] = CQ(-4)
    epss_f = [[one, CQ(0, -1)], [one, CQ(0, -1)], [one, ii], [one, ii]]
    for r in range(4):
        ep = epss_f[r]
        eu = [z, (ep[0] * ps_f[r][0] + ep[1] * ps_f[r][1]) / kps_f[r], ep[0] * (-1), ep[1] * (-1)]
        for i in range(4):
            for j in range(4):
                val = eu[i] * eu[j]
                if val:
                    gmat[i][j][1 << r] = val

    for deg in range(1, 5):
        eom = compute_l_or_e(gmat, 2, need_l63=False)
        for m in range(1, 64):
            if m.bit_count() != deg:
                continue
            ext = (m & 15).bit_count()
            if ext > 2:
                continue
            em = [[eom[i][j].get(m, z) for j in range(4)] for i in range(4)]
            if ext == 0 or (ext == 1 and (m >> 4) == 0):
                require(not any(em[i][j] for i in range(4) for j in range(4)), f"seed/bg EOM mask {m}")
            else:
                tr_e = sum((em[i][j] * eta[i][j] for i in range(4) for j in range(4) if eta[i][j]), z)
                fac = fmpq(-2, 1) / k2_m[m]
                for i in range(4):
                    for j in range(4):
                        eu_ij = sum(
                            (em[a][b] * (eta[i][a] * eta[b][j]) for a in range(4) for b in range(4) if eta[i][a] and eta[b][j]),
                            z,
                        )
                        du = (eu_ij - (tr_e * fmpq(eta[i][j], 2) if eta[i][j] else z)) * fac
                        if du:
                            gmat[i][j][m] = gmat[i][j].get(m, z) + du

    eom = compute_l_or_e(gmat, 2, need_l63=False)
    for m in range(1, 64):
        if (m & 15).bit_count() <= 2:
            require(not any(eom[i][j].get(m, z) for i in range(4) for j in range(4)), f"residual EOM mask {m}")
    m4_cov_32 = (compute_l_or_e(gmat, 4, need_l63=True) * (-32)).to_sympy()

    # Compare against LC-EH, M_4^{Wick}, and M_4^{flip} at O(eps1 eps2)
    kps = [R(3), R(4), R(-2), R(-5)]
    ps = [[R(1), R(2)], [R(-3), R(5)], [R(4), R(-1)], [R(-2), R(-6)]]
    qm = R(19, 6)
    q1, q2 = S1, R(13, 6)
    c12 = (q1 ** 2 + q2 ** 2) / qm ** 2
    qs = {0: S0, 1: q1, 2: q2, 3: qm}
    bmul = lambda a, b: {
        k: sp.expand(sum((a[m1] * b[m2] for m1 in range(4) for m2 in range(4) if (m1 & m2) == 0 and (m1 | m2) == k), S0))
        for k in range(4)
    }
    badd = lambda a, b: {k: sp.expand(a[k] + b[k]) for k in range(4)}
    bsub = lambda a, b: {k: sp.expand(a[k] - b[k]) for k in range(4)}
    bsc = lambda c, a: {k: sp.expand(c * a[k]) for k in range(4)}
    bdiff = lambda a: {k: sp.expand(I * qs[k] * a[k]) for k in range(4)}
    bint = lambda a: {0: S0, 1: sp.expand(a[1] / (I * q1)), 2: sp.expand(a[2] / (I * q2)), 3: sp.expand(a[3] / (I * qm))}
    bexp = lambda a: {0: S1, 1: a[1], 2: a[2], 3: sp.expand(a[3] + a[1] * a[2])}
    binv = lambda a: {0: S1, 1: -a[1], 2: -a[2], 3: sp.expand(-a[3] + 2 * a[1] * a[2])}

    e1s = {0: S1, 1: S1, 2: S1, 3: c12}
    e2s = {0: S1, 1: -S1, 2: -S1, 3: c12}
    e1i, e2i = binv(e1s), binv(e2s)
    sig1, sig2 = bmul(e1s, bdiff(e1i)), bmul(e2s, bdiff(e2i))
    theta = badd(sig1, sig2)
    tr_sig2 = badd(bmul(sig1, sig1), bmul(sig2, sig2))
    for k in range(4):
        require_sp_zero(sp.expand(bdiff(theta)[k] - tr_sig2[k]), f"Raychaudhuri O2 k={k}")
    om = {0: S1, 1: S0, 2: S0, 3: sp.expand(-R(1, 2) * bmul(e1s, e2s)[3])}
    require_sp_zero(theta[3] - R(52, 19) * I, "theta[3]")
    require_sp_zero(om[3] - R(156, 361), "Om[3]")
    require_sp_zero(tr_sig2[3] + R(26, 3), "tr_sig2[3]")

    def int_dbl(fx, fy, sab0, scd0, kab):
        acc = S0
        for mx in range(4):
            my = 3 ^ mx
            den = sab0 + 2 * kab * qs[mx]
            require_sp_zero(sp.expand(den - (scd0 - 2 * kab * qs[my])), "O2 den")
            acc += fx[mx] * fy[my] / den
        return sp.expand(acc)

    epss = [[S1, -I], [S1, -I], [S1, I], [S1, I]]

    def eval_o2(mode: str):
        tot = S0
        for a, b, c, d in ((0, 1, 2, 3), (0, 2, 1, 3), (0, 3, 1, 2)):
            ka, kb, kc, kd = kps[a], kps[b], kps[c], kps[d]
            kab, kcd = ka + kb, kc + kd
            ea, eb, ec, ed_ = epss[a], epss[b], epss[c], epss[d]
            qab0 = [ka * ps[b][m] - kb * ps[a][m] for m in range(2)]
            qcd0 = [kc * ps[d][m] - kd * ps[c][m] for m in range(2)]
            px = [bsc(qab0[0], e1i), bsc(qab0[1], e2i)]
            py = [bsc(qcd0[0], e1i), bsc(qcd0[1], e2i)]
            sx = bsc(S1 / (ka * kb), badd(bmul(px[0], px[0]), bmul(px[1], px[1])))
            sy = bsc(S1 / (kc * kd), badd(bmul(py[0], py[0]), bmul(py[1], py[1])))
            wx = bmul(om, bexp(bsc(I / (2 * kab), bint(sx))))
            wy = bmul(om, bexp(bsc(I / (2 * kcd), bint(sy))))
            cab, ccd = c_tensor(ka, kb, ea, eb), c_tensor(kc, kd, ec, ed_)
            vx = [badd(bsc(cab[i][0], px[0]), bsc(cab[i][1], px[1])) for i in range(2)]
            vy = [badd(bsc(ccd[i][0], py[0]), bsc(ccd[i][1], py[1])) for i in range(2)]
            ll = R(1, 2) * (
                ed_r(ea, eb) * ed_r(ec, ed_) * (ka - kb) * (kc - kd) / kab ** 2
                - (ed_r(ea, ec) * ed_r(eb, ed_) - ed_r(ea, ed_) * ed_r(eb, ec))
            )

            def tmat(vv, cm, k1_, k2_, k12_):
                return [
                    [
                        bsub(
                            bmul(vv[i], vv[j]),
                            bsc(I * k1_ * k2_ * k12_, badd(bsc(cm[i][0] * cm[j][0], sig1), bsc(cm[i][1] * cm[j][1], sig2))),
                        )
                        for j in range(2)
                    ]
                    for i in range(2)
                ]

            tx, ty = tmat(vx, cab, ka, kb, kab), tmat(vy, ccd, kc, kd, kcd)
            for i in range(2):
                for j in range(2):
                    tot += 16 * int_dbl(bmul(wx, tx[i][j]), bmul(wy, ty[i][j]), sx[0], sy[0], kab)
            if mode == "lc_eh":
                tr_tx, tr_ty = badd(tx[0][0], tx[1][1]), badd(ty[0][0], ty[1][1])
                tot -= 8 * int_dbl(bmul(wx, tr_tx), bmul(wy, tr_ty), sx[0], sy[0], kab)
                wxy = bmul(wx, wy)
                savg = bsc(R(1, 2), badd(sx, sy))
                c_dil = bsc(R(8) * ed_r(ea, eb) ** 2 * ed_r(ec, ed_) ** 2 * (ka * kb * kc * kd / kab ** 4), savg)
                c_xc = bsc(16 * ll, badd(bmul(vx[0], vy[0]), bmul(vx[1], vy[1])))
                c_cc = bsc(4 * ll ** 2, savg)
                tot += bmul(wxy, badd(badd(c_dil, c_xc), c_cc))[3]
            else:
                c2v = -S1 if mode in ("wick", "wick_c4s0") else S1
                c4sv = S0 if mode == "wick_c4s0" else S1
                for i in range(2):
                    cspx = badd(bsc(cab[i][0], bmul(sig1, px[0])), bsc(cab[i][1], bmul(sig2, px[1])))
                    cspy = badd(bsc(ccd[i][0], bmul(sig1, py[0])), bsc(ccd[i][1], bmul(sig2, py[1])))
                    axi = badd(bsub(bmul(sx, vx[i]), bsc(2 * I * kab, cspx)), bsc(c2v * I * kab, bmul(theta, vx[i])))
                    ayi = badd(bsub(bmul(sy, vy[i]), bsc(2 * I * kcd, cspy)), bsc(c2v * I * kcd, bmul(theta, vy[i])))
                    tot += 8 * ll * int_dbl(bmul(wx, axi), bmul(wy, vy[i]), sx[0], sy[0], kab)
                    tot += 8 * ll * int_dbl(bmul(wx, vx[i]), bmul(wy, ayi), sx[0], sy[0], kab)
                pspx = bsc(S1 / (ka * kb), badd(bmul(sig1, bmul(px[0], px[0])), bmul(sig2, bmul(px[1], px[1]))))
                pspy = bsc(S1 / (kc * kd), badd(bmul(sig1, bmul(py[0], py[0])), bmul(sig2, bmul(py[1], py[1]))))
                s2x = bsub(
                    badd(bsub(bmul(sx, sx), bsc(4 * I * kab, pspx)), bsc(2 * c2v * I * kab, bmul(theta, sx))),
                    bsc(kab ** 2, badd(bmul(theta, theta), bsc(2 * c4sv, tr_sig2))),
                )
                s2y = bsub(
                    badd(bsub(bmul(sy, sy), bsc(4 * I * kcd, pspy)), bsc(2 * c2v * I * kcd, bmul(theta, sy))),
                    bsc(kcd ** 2, badd(bmul(theta, theta), bsc(2 * c4sv, tr_sig2))),
                )
                sxb = badd(sx, bsc(c2v * I * kab, theta))
                syb = badd(sy, bsc(c2v * I * kcd, theta))
                tot += ll ** 2 * int_dbl(bmul(wx, s2x), wy, sx[0], sy[0], kab)
                tot += ll ** 2 * int_dbl(wx, bmul(wy, s2y), sx[0], sy[0], kab)
                tot += 2 * ll ** 2 * int_dbl(bmul(wx, sxb), bmul(wy, syb), sx[0], sy[0], kab)
        return sp.expand(tot)

    m_lc = eval_o2("lc_eh")
    m_wk = eval_o2("wick")
    m_fl = eval_o2("flip")
    m_c4s0 = eval_o2("wick_c4s0")
    require_sp_zero(sp.expand(m4_cov_32 - m_lc), "covariant == LC-EH")
    require_sp_zero(sp.expand(m4_cov_32 - m_wk), "covariant == Wick")
    diff_fl = sp.expand(m_fl - m4_cov_32)
    diff_fl_th = sp.expand(diff_fl / theta[3])
    diff_c4s0 = sp.expand(m_c4s0 - m4_cov_32)
    require_sp_nonzero(diff_fl, "flip != covariant")
    require_sp_nonzero(diff_c4s0, "wick_c4s0 != covariant")
    print(f"  PASS: -32*M4_cov == -32*M4_LC_EH == M4_Wick = {m4_cov_32}")
    print(f"  M4_flip - (-32*M4_cov) = {diff_fl}")
    print(f"  (M4_flip - M4_Wick) / theta_12 = {diff_fl_th}")
    print(f"  M4_Wick(c_4s=0) - (-32*M4_cov) = {diff_c4s0}")


# ---------------------------------------------------------------------------
# Section 7: Brinkmann CM/relative, Gaussian-Wick, Raychaudhuri, Galilean boost
# ---------------------------------------------------------------------------
def section7_wick_and_brinkmann() -> None:
    print("[7] Brinkmann CM/relative, Gaussian-Wick, Raychaudhuri, and Galilean boost")
    ka, kb, xc, y, hv, sig, pa, pb = sp.symbols("ka kb X y H sig pa pb")
    kab = ka + kb
    xa = xc - (kb / kab) * y
    xb = xc + (ka / kab) * y
    require_sp_zero(sp.cancel(kab * (ka * hv * xa ** 2 + kb * hv * xb ** 2) - kab ** 2 * hv * xc ** 2 - ka * kb * hv * y ** 2), "CM H")
    require_sp_zero(sp.cancel((ka / 2) * sig * xa ** 2 + (kb / 2) * sig * xb ** 2 - (kab / 2) * sig * xc ** 2 - (ka * kb / (2 * kab)) * sig * y ** 2), "CM sig")
    require_sp_zero(sp.cancel(pa * xa + pb * xb - (pa + pb) * xc - (ka * pb - kb * pa) / kab * y), "CM p")

    # 2D generating-function check of Gaussian-Wick for P = 1, D_m, D_m D_n, D_m D^2, (D^2)^2
    z1, z2, p1, p2, s11, s12, s22, h11, h12, h22 = sp.symbols("z1 z2 p1 p2 s11 s12 s22 h11 h12 h22")
    gen = sp.exp(I * (p1 * z1 + p2 * z2) + (I / 2) * ka * kb * kab * (s11 * z1 ** 2 + 2 * s12 * z1 * z2 + s22 * z2 ** 2))
    d1 = lambda f: -I * sp.diff(f, z1)
    d2 = lambda f: -I * sp.diff(f, z2)
    dsq = lambda f: d1(d1(f)) + d2(d2(f))
    ev0 = lambda f: sp.expand(f.subs({z1: S0, z2: S0}))
    th = s11 + s22
    tr_s2 = s11 ** 2 + 2 * s12 ** 2 + s22 ** 2
    sab = (p1 ** 2 + p2 ** 2) / (ka * kb)
    psp = (s11 * p1 ** 2 + 2 * s12 * p1 * p2 + s22 * p2 ** 2) / (ka * kb)
    require_sp_zero(sp.expand(ev0(dsq(gen)) / (ka * kb) - (sab - I * kab * th)), "Wick s_ab")
    require_sp_zero(sp.expand(ev0(d1(dsq(gen))) / (ka * kb) - ((sab - I * kab * th) * p1 - 2 * I * kab * (s11 * p1 + s12 * p2))), "Wick D_1 s_ab")
    wick_s2 = sp.expand(ev0(dsq(dsq(gen))) / (ka * kb) ** 2)
    # D_x[S_ab] = S_ab^2 - 2 i kab (dot(s_ab) - i kab dot(theta)), with dot(s_ab) = 2 psp, dot(theta) = tr_s2 - tr(H)
    tr_h = h11 + h22
    dx_sab = (sab - I * kab * th) ** 2 - 2 * I * kab * (2 * psp - I * kab * (tr_s2 - tr_h))
    require_sp_zero(sp.expand(dx_sab - wick_s2 - 2 * kab ** 2 * tr_h), "D_x[S_ab] - Wick(s^2) = 2 kab^2 tr(H)")

    # Check charge-flipped n*ntilde vs unflipped n^2 on (P+a)^2 (P-a)^2 and (P+a)_m (P-a)^2 + (P-a)_m (P+a)^2
    a1, a2, c_tr, ds = sp.symbols("a1 a2 c_tr D")
    # In general D, with <a_m a_n>_flip = i ka kb kab (sig_tf + c_tr (th/D) delta):
    # X*s_x quadratic piece: -2 a_m (P.a) + c_2 P_m a^2 -> theta coeff (-2/D + c_2) c_tr vs exact -(2/D + 1)
    c2s = sp.Symbol("c2")
    diff_th_coeff = (-2 / ds + c2s) * c_tr + (2 / ds + S1)
    require_sp_zero(sp.expand(diff_th_coeff.subs({ds: 2, c2s: 1}) - 2), "D=2 c_2=1 independent of c_tr")
    require_sp_zero(sp.expand(diff_th_coeff.subs({c_tr: 1, c2s: 1}) - 2), "all-D c_2=1 c_tr=1 diff = 2")
    require_sp_zero(sp.cancel(diff_th_coeff.subs({c2s: 0, c_tr: S1 + ds / 2})), "c_2=0 needs c_tr = 1 + D/2")
    # Direct D=2 check that (-4(P.a)^2 + 2 P^2 a^2) and (-2 a_m (P.a) + P_m a^2) are trace-free in a_m a_n
    q_ss = sp.expand(-4 * (p1 * a1 + p2 * a2) ** 2 + 2 * (p1 ** 2 + p2 ** 2) * (a1 ** 2 + a2 ** 2))
    require_sp_zero(sp.expand(q_ss.coeff(a1, 2) + q_ss.coeff(a2, 2)), "D=2 s*stilde trace-free")
    for pm, am in ((p1, a1), (p2, a2)):
        q_xs = sp.expand(-2 * am * (p1 * a1 + p2 * a2) + pm * (a1 ** 2 + a2 ** 2))
        require_sp_zero(sp.expand(q_xs.coeff(a1, 2) + q_xs.coeff(a2, 2)), "D=2 X*stilde trace-free")

    # Galilean boost J_r = x - (i u / k_r) d_x and conjugation identity
    ks, us, xs = sp.symbols("k u x")
    psi = sp.Function("psi")(us, xs)
    box_f = lambda f: 2 * I * ks * sp.diff(f, us) - sp.diff(f, xs, 2)
    j_f = lambda f: xs * f - (I * us / ks) * sp.diff(f, xs)
    require_sp_zero(sp.simplify(box_f(j_f(psi)) - j_f(box_f(psi))), "[Box, J] = 0")
    conj_id = sp.exp(-I * ks * xs ** 2 / (2 * us)) * (-I * us / ks) * sp.diff(sp.exp(I * ks * xs ** 2 / (2 * us)) * psi, xs)
    require_sp_zero(sp.simplify(conj_id - j_f(psi)), "J conjugation")
    ka_j, kb_j, xa_j, xb_j, xcm_j, yr_j = sp.symbols("ka_j kb_j xa_j xb_j xcm_j yr_j")
    kab_j = ka_j + kb_j
    fa_j, fb_j = sp.Function("fa_j")(xa_j), sp.Function("fb_j")(xb_j)
    sub_cm = {xa_j: xcm_j - kb_j * yr_j / kab_j, xb_j: xcm_j + ka_j * yr_j / kab_j}
    j_sum = (ka_j / kab_j) * (xa_j * fa_j * fb_j - (I * us / ka_j) * sp.diff(fa_j * fb_j, xa_j)) + (
        kb_j / kab_j
    ) * (xb_j * fa_j * fb_j - (I * us / kb_j) * sp.diff(fa_j * fb_j, xb_j))
    f_cm = (fa_j * fb_j).subs(sub_cm)
    j_cm = xcm_j * f_cm - (I * us / kab_j) * sp.diff(f_cm, xcm_j)
    require_sp_zero(sp.simplify(j_sum.subs(sub_cm) - j_cm), "J_ab CM identity")
    # Also check Feynman propagator: (-2 i k d_y + i eta) G_F = delta and flat-space 1/(s + i eta)
    eta_s, s_s = sp.symbols("eta s", positive=True)
    require_sp_zero(sp.simplify((-I / (2 * ks)) * (-2 * ks / (I * (s_s + I * eta_s))) - S1 / (s_s + I * eta_s)), "G_F flat")
    print("  PASS: CM/relative, Wick(1, D, D^2, D^3, D^4), D_x[S]-Wick=2 kab^2 tr(H), trace-free D=2, [Box,J]=0")


# ---------------------------------------------------------------------------
# Section 8: 4D SDPW exact finite-f (all 9 vars) and O(f)/O(f^2) refutations
# ---------------------------------------------------------------------------
def section8_sdpw() -> None:
    print("[8] 4D SDPW exact finite-f proof (9 free vars) and O(f)/O(f^2) variant tests")
    ctx = fmpq_mpoly_ctx.get(["k1", "k2", "k3", "z1", "z2", "z3", "w1", "w2", "w3"], "lex")
    k1, k2, k3, z1, z2, z3, w1, w2, w3 = ctx.gens()
    RF = make_rf_class(ctx)
    ks = [RF(k1), RF(k2), RF(k3), RF(-(k1 + k2 + k3))]
    zs = [RF(z1), RF(z2), RF(z3), RF(-(k1 * z1 + k2 * z2 + k3 * z3), -(k1 + k2 + k3))]
    ws = [RF(w1), RF(w2), RF(w3), RF(-(w1 + w2 + w3))]
    td = lambda u, v: u[0] * v[1] + u[1] * v[0]
    ed = lambda u, v: -td(u, v)
    ang_s = lambda i, j: zs[i] - zs[j]

    def v_ab(ka, kb, ea, eb, qv):
        kab = ka + kb
        eab = ed(ea, eb)
        eaq, ebq = td(ea, qv), td(eb, qv)
        return (
            -eb[0] * eaq / ka - ea[0] * ebq / kb - eab * qv[0] / kab,
            -eb[1] * eaq / ka - ea[1] * ebq / kb - eab * qv[1] / kab,
        )

    def n_rf(ets, idx, sx_v, sy_v):
        a, b, c, d = idx
        ka, kb, kc, kd = ks[a], ks[b], ks[c], ks[d]
        kab = ka + kb
        ea, eb, ec, ed_ = ets[a], ets[b], ets[c], ets[d]
        qab = (ka * kb * (zs[b] - zs[a]), sx_v / (2 * (zs[b] - zs[a])))
        qcd = (kc * kd * (zs[d] - zs[c]), sy_v / (2 * (zs[d] - zs[c])))
        va = v_ab(ka, kb, ea, eb, qab)
        vc = v_ab(kc, kd, ec, ed_, qcd)
        ll = (ed(ea, eb) * ed(ec, ed_) * (ka - kb) * (kc - kd) / (kab * kab) - (ed(ea, ec) * ed(eb, ed_) - ed(ea, ed_) * ed(eb, ec))) / 2
        return 4 * td(va, vc) + ll * (sx_v + sy_v)

    f4p0 = sum((zs[r] * ws[r] for r in range(4)), RF(0))

    # --++: matches 2003.13501 eq. (20) (n=4) and 2203.02238 eq. (B.26) modulo const * F_4'
    ets_m = [(RF(0), 1 / ks[0]), (RF(0), 1 / ks[1]), (ks[2], RF(0)), (ks[3], RF(0))]
    tot_m = RF(0)
    for idx in ((0, 1, 2, 3), (0, 2, 1, 3), (0, 3, 1, 2)):
        a, b, _, _ = idx
        n00 = n_rf(ets_m, idx, RF(0), RF(0))
        al = n_rf(ets_m, idx, RF(1), RF(0))
        bl = n_rf(ets_m, idx, RF(0), RF(1))
        n11 = n_rf(ets_m, idx, RF(1), RF(1))
        require(n00.is_zero() and (n11 - al - bl).is_zero(), f"SDPW --++ linear {idx}")
        sab = 2 * (zs[b] - zs[a]) * (ks[a] * ws[b] - ks[b] * ws[a])
        tot_m = tot_m + (al + bl) * (al + bl) * sab
    a01 = ang_s(0, 1)
    sq34 = ws[2] * ks[3] - ks[2] * ws[3]
    ref_b26 = 8 * (a01 * a01 * a01 * a01 * a01 * a01) * sq34 / (
        ang_s(0, 2) * ang_s(0, 3) * ang_s(1, 2) * ang_s(1, 3) * ang_s(2, 3)
    )
    # Also check 2003.13501 eq. (20) at n=4 directly (t=0):
    h34 = sq34 / ang_s(2, 3)
    h33 = -h34 * ang_s(0, 3) * ang_s(1, 3) / (ang_s(0, 2) * ang_s(1, 2))
    h44 = -h34 * ang_s(0, 2) * ang_s(1, 2) / (ang_s(0, 3) * ang_s(1, 3))
    a01_5 = a01 * a01 * a01 * a01 * a01
    eq20 = (
        h44 * a01_5 * ks[2] / (ang_s(2, 0) * ang_s(2, 1) * ang_s(2, 1) * ks[1])
        + h33 * a01_5 * ks[3] / (ang_s(3, 0) * ang_s(3, 1) * ang_s(3, 1) * ks[1])
    )
    require((ref_b26 + 8 * eq20).is_zero(), "2003.13501 eq.(20) n=4 == -(1/8) ref_B26")
    diff_m = tot_m - ref_b26
    r1 = diff_m.diff(6) / f4p0.diff(6)
    r2 = diff_m.diff(7) / f4p0.diff(7)
    r3 = diff_m.diff(8) / f4p0.diff(8)
    require((r1 - r2).is_zero() and (r1 - r3).is_zero(), "SDPW --++ diff = C * F_4'")
    require((diff_m - r1 * f4p0).is_zero(), "SDPW --++ exact diff = r1 * F_4'")
    require((r1.is_zero() or r1.n.degrees()[6:] == (0, 0, 0)) and r1.d.degrees()[6:] == (0, 0, 0), "SDPW --++ C indep of w")
    k4_5 = ks[3] * ks[3] * ks[3] * ks[3] * ks[3]
    a12, a13, a23 = ang_s(1, 2), ang_s(1, 3), ang_s(2, 3)
    den_c = ks[0] * ks[1] * ks[1] * k4_5 * ang_s(0, 2) * ang_s(0, 3) * a12 * a12 * a13 * a13 * a23 * a23
    require((r1 * den_c).d.is_constant(), "SDPW --++ C denominator factors")

    # +++-: exact total derivative d_u(G e^{i F_4}) with c_4x = 1, all 9 vars free
    ets_p = [(ks[0], RF(0)), (ks[1], RF(0)), (ks[2], RF(0)), (RF(0), 1 / ks[3])]
    s_cub, s_fd = RF(0), RF(0)
    for idx in ((0, 1, 2, 3), (0, 2, 1, 3), (0, 3, 1, 2)):
        a, b, c, d = idx
        require(
            n_rf(ets_p, idx, RF(0), RF(0)).is_zero()
            and n_rf(ets_p, idx, RF(1), RF(0)).is_zero()
            and n_rf(ets_p, idx, RF(0), RF(1)).is_zero(),
            f"SDPW +++- pure sx*sy {idx}",
        )
        cl = n_rf(ets_p, idx, RF(1), RF(1))
        require((cl * cl - 1 / (ang_s(a, b) * ang_s(a, b) * ang_s(c, d) * ang_s(c, d))).is_zero(), f"C_l^2 {idx}")
        sab = 2 * (zs[b] - zs[a]) * (ks[a] * ws[b] - ks[b] * ws[a])
        scd = 2 * (zs[d] - zs[c]) * (ks[c] * ws[d] - ks[d] * ws[c])
        dscd = 2 * ks[c] * ks[d] * (zs[d] - zs[c]) * (zs[d] - zs[c])
        s_cub = s_cub + cl * cl * sab * scd * scd
        s_fd = s_fd - 2 * cl * cl * (ks[c] + ks[d]) * sab * dscd
    g_over_i = -s_cub / f4p0
    require(g_over_i.d.degrees()[6:] == (0, 0, 0), "SDPW +++- G polynomial in w")
    den_g = ks[3] * ang_s(0, 1) * ang_s(0, 2) * ang_s(0, 3)
    require((g_over_i * den_g).d.is_constant(), "SDPW +++- G denominator factors")
    dg = g_over_i.diff(6) * ks[0] * zs[0] + g_over_i.diff(7) * ks[1] * zs[1] + g_over_i.diff(8) * ks[2] * zs[2]
    require((dg - s_fd).is_zero(), "SDPW +++- dG/df == S_fd")

    # ---+ independent of (sx, sy); ++++ and ---- identically 0
    ets_am = [(RF(0), 1 / ks[0]), (RF(0), 1 / ks[1]), (RF(0), 1 / ks[2]), (ks[3], RF(0))]
    ets_ap = [(ks[r], RF(0)) for r in range(4)]
    ets_an = [(RF(0), 1 / ks[r]) for r in range(4)]
    for idx in ((0, 1, 2, 3), (0, 2, 1, 3), (0, 3, 1, 2)):
        n00 = n_rf(ets_am, idx, RF(0), RF(0))
        require(n_rf(ets_ap, idx, RF(0), RF(0)).is_zero(), f"SDPW ++++ (0,0) = 0 {idx}")
        require(n_rf(ets_an, idx, RF(0), RF(0)).is_zero(), f"SDPW ---- (0,0) = 0 {idx}")
        for sv in ((1, 0), (0, 1), (1, 1)):
            require((n_rf(ets_am, idx, RF(sv[0]), RF(sv[1])) - n00).is_zero(), f"SDPW ---+ const {idx}")
            require(n_rf(ets_ap, idx, RF(sv[0]), RF(sv[1])).is_zero(), f"SDPW ++++ = 0 {idx}")
            require(n_rf(ets_an, idx, RF(sv[0]), RF(sv[1])).is_zero(), f"SDPW ---- = 0 {idx}")

    # O(f) tests on seeds 1, 2, 3 (check all k_+, k_ab, s_ij, q_- nonzero)
    e1, e2, e3, e4, ax, ay, fx, fy, tt = sp.symbols("e1 e2 e3 e4 ax ay fx fy tt")
    c_d, c_xx, c_yy, c_xyx, c_xyy, c_2 = sp.symbols("c_D c_xx c_yy c_xyx c_xyy c_2")
    es4 = [e1, e2, e3, e4]

    def sdpw_o1(ls, ts, qm, hel: str):
        kps = [ls[r][0] * ts[r][0] for r in range(4)]
        kzs = [ls[r][1] * ts[r][0] for r in range(4)]
        kzts = [ls[r][0] * ts[r][1] for r in range(4)]
        tot = S0
        for idx in ((0, 1, 2, 3), (0, 2, 1, 3), (0, 3, 1, 2)):
            a, b, c, d = idx
            ne = n_chan_zz(ls, ts, hel, es4, idx, (S0, ax), (S0, ay), fx_gr=fx, fy_gr=fy, use_gr_d=c_d)
            nt = sp.expand(ne.subs({ax: tt * ax, ay: tt * ay}))
            n0 = nt.coeff(tt, 0)
            n1 = nt.coeff(tt, 1).subs({fx: S0, fy: S0})
            n2 = nt.coeff(tt, 2).subs({fx: S0, fy: S0})
            n0_0 = n0.subs({fx: S0, fy: S0})
            n0_x = sp.diff(n0, fx).subs({fx: S0, fy: S0})
            n0_y = sp.diff(n0, fy).subs({fx: S0, fy: S0})
            aa = sp.expand(-n1 ** 2 + 2 * c_2 * n0_0 * n2)
            rx, ry = S0, S0
            if aa != 0:
                poly = sp.Poly(aa, e1, e2, e3, e4, ax, ay)
                for mon, co in poly.terms():
                    idxs = [i for i, m in enumerate(mon[:4]) for _ in range(m)]
                    r, s = idxs
                    mrs = kps[r] if r == s else kps[r] + kps[s]
                    fac = -qm * mrs * co
                    if (mon[4], mon[5]) == (2, 0):
                        rx += c_xx * fac
                    elif (mon[4], mon[5]) == (0, 2):
                        ry += c_yy * fac
                    else:
                        rx += c_xyx * fac
                        ry += c_xyy * fac
            spg = lambda i, j, fv: sp.expand(2 * dot4_zz(k_ym_zz(kps[i], kzs[i], kzts[i] + kzs[i] * fv, S0, S0, S0), k_ym_zz(kps[j], kzs[j], kzts[j] + kzs[j] * fv, S0, S0, S0)))
            sab, scd = spg(a, b, fx), spg(c, d, fy)
            kab = kps[a] + kps[b]
            cx = 2 * n0_0 * n0_x + rx + n0_0 ** 2 * sp.diff(sab, fx).subs(fx, S0) / (2 * kab * qm)
            cy = 2 * n0_0 * n0_y + ry + n0_0 ** 2 * sp.diff(scd, fy).subs(fy, S0) / (-2 * kab * qm)
            tot += cx / scd.subs(fy, S0) + cy / sab.subs(fx, S0)
        return sp.expand(tot)

    eqs_cd0 = []
    for seed in (1, 2, 3):
        ls, ts, qm = make_sdpw_kin(seed)
        require_sp_nonzero(qm, f"seed {seed} qm")
        kps = [ls[r][0] * ts[r][0] for r in range(4)]
        for r in range(4):
            require_sp_nonzero(kps[r], f"seed {seed} k_{r}")
        for i in range(4):
            for j in range(i + 1, 4):
                require_sp_nonzero(kps[i] + kps[j], f"seed {seed} k_{i}{j}")
                require_sp_nonzero(2 * ang(ls[i], ls[j]) * sq(ts[i], ts[j]), f"seed {seed} s_{i}{j}")
        tp = sdpw_o1(ls, ts, qm, "+++-")
        require(c_xyx not in tp.free_symbols and c_xyy not in tp.free_symbols and c_2 not in tp.free_symbols, f"seed {seed} no xy/c2")
        require_sp_zero(tp.subs({c_d: S1, c_xx: -S1, c_yy: -S1}), f"seed {seed} +++- V4 = 0")
        eqs_cd0.append(sp.expand(tp.subs(c_d, S0)))
        if seed == 1:
            v1_p = tp.subs({c_d: S0, c_xx: S1, c_yy: S1})
            v2_p = tp.subs({c_d: S0, c_xx: -S1, c_yy: -S1})
            v3_p = tp.subs({c_d: S1, c_xx: S1, c_yy: S1})
            v0_p = tp.subs({c_d: S1, c_xx: S0, c_yy: S0})
            for lbl, val in (("V1", v1_p), ("V2", v2_p), ("V3", v3_p), ("psi(c_s=0)", v0_p)):
                require_sp_nonzero(val, f"seed 1 +++- {lbl}")
            # --++ and ---+ vs 5-pt Hodges
            tm = sdpw_o1(ls, ts, qm, "--++")
            ref_m = hodges_mhv(ls, ts, (0, 1)) / (qm ** 2)
            require_sp_zero(sp.simplify(tm.subs({c_d: S1, c_xx: -S1, c_yy: -S1}) - 8 * ref_m), "seed 1 --++ = 8 H5/qm^2")
            ta = sdpw_o1(ls, ts, qm, "---+")
            ref_a = hodges_mhv(ts, ls, (3, 4)) / (qm ** 2)
            require_sp_zero(sp.simplify(ta.subs({c_d: S1, c_xx: -S1, c_yy: -S1}) - 8 * ref_a), "seed 1 ---+ = 8 H5/qm^2")
            # Heisenberg shift k_{r,z} -> k_{r,z} + k_{r,+} * lam (i.e. l_r[1] -> l_r[1] + l_r[0] * lam)
            lam = sp.Symbol("lam")
            ls_sh = [(ls[r][0], ls[r][1] + ls[r][0] * lam) for r in range(4)] + [ls[4]]
            tp_sh = sdpw_o1(ls_sh, ts, qm, "+++-")
            heis_slope = sp.expand(sp.diff(tp_sh.subs(c_d, S0), lam))
            require_sp_nonzero(heis_slope, "c_D=0 breaks Heisenberg symmetry")
            require_sp_zero(sp.expand(sp.diff(tp_sh.subs(c_d, S1), lam)), "c_D=1 preserves Heisenberg symmetry")
            print(f"  seed 1 (qm={qm}) +++- O(f): V1={v1_p}, V2={v2_p}, V3={v3_p}, c_s=0:{v0_p}, d/dlam(c_D=0)={heis_slope}")
    require(sp.linsolve(eqs_cd0, (c_xx, c_yy)) == sp.EmptySet, "c_D=0 +++- no (c_xx, c_yy)")

    # Literal x<->y symmetrization of n_l on SDPW (+++-, O(f), free c_xy) and c_4x != 1 at O(f^2)
    c_xy = sp.Symbol("c_xy")
    sym_eqs = []
    for sd in (1, 2):
        ls_s, ts_s, qm_s = make_sdpw_kin(sd)
        kps_s = [ls_s[r][0] * ts_s[r][0] for r in range(4)]
        kzs_s = [ls_s[r][1] * ts_s[r][0] for r in range(4)]
        kzts_s = [ls_s[r][0] * ts_s[r][1] for r in range(4)]
        lg_fac = ls_s[3][0] ** 3 / (ls_s[0][0] * ls_s[1][0] * ls_s[2][0])
        d_sym = S0
        if sd == 1:
            d1_sp, d2_sp, d_c4x_1, d_c4x_h = S0, S0, S0, S0
            q1, q2, qh = S1, qm_s - S1, qm_s / 2
        for a, b, c, d in ((0, 1, 2, 3), (0, 2, 1, 3), (0, 3, 1, 2)):
            ka, kb, kc, kd = kps_s[a], kps_s[b], kps_s[c], kps_s[d]
            kab, kcd = ka + kb, kc + kd
            qab_z = ka * kzs_s[b] - kb * kzs_s[a]
            qcd_z = kc * kzs_s[d] - kd * kzs_s[c]
            qab_zt0 = ka * kzts_s[b] - kb * kzts_s[a]
            qcd_zt0 = kc * kzts_s[d] - kd * kzts_s[c]
            cl2 = (lg_fac / (ang(ls_s[a], ls_s[b]) * ang(ls_s[c], ls_s[d]))) ** 2
            sab0 = 2 * qab_z * qab_zt0 / (ka * kb)
            scd0 = 2 * qcd_z * qcd_zt0 / (kc * kd)
            n_flat = n_chan_zz(ls_s, ts_s, "+++-", [S0] * 4, (a, b, c, d), (S0, S0), (S0, S0))
            require_sp_zero(sp.expand(n_flat ** 2 - cl2 * sab0 ** 2 * scd0 ** 2), f"C_l^2 LG seed {sd} ({a},{b})")
            dsab = 2 * qab_z ** 2 / (ka * kb)
            dscd = 2 * qcd_z ** 2 / (kc * kd)
            mx = cl2 * scd0 ** 2 * (2 * sab0 + 2 * kab * qm_s) * dsab
            my = cl2 * sab0 ** 2 * (2 * scd0 + 2 * kcd * qm_s) * dscd
            # Under A(x)A(y) -> c_xy * (sigma(x) + sigma(y)), (a(x)+a(y))^2/4 -> ((1+2*c_xy)/4)*(sigma(x)+sigma(y))
            mxc = cl2 * scd0 ** 2 * (2 * sab0 + (S1 + 2 * c_xy) * kab * qm_s) * dsab
            myc = cl2 * sab0 ** 2 * (2 * scd0 + (S1 + 2 * c_xy) * kcd * qm_s) * dscd
            d_sym += ((mxc + myc) / 2 - mx) / scd0 + ((mxc + myc) / 2 - my) / sab0
            if sd == 1:
                wx, wy = sab0 / (2 * kab), scd0 / (2 * kcd)
                a_om, b_om = (wx, wy) if kab > 0 else (wy, wx)
                pref = (-I / (2 * abs(kab))) * 4 * kab ** 2 * cl2 * dsab * dscd
                d1_sp += pref * (-I / 2) * (a_om - b_om)
                d2_sp += pref * (-a_om * b_om) * R(1, 2)
                d_c4x_1 += cl2 * 4 * kab ** 2 * dsab * dscd * (-q1 * q2) * (S1 / (sab0 + 2 * kab * q1) + S1 / (sab0 + 2 * kab * q2))
                d_c4x_h += cl2 * 4 * kab ** 2 * dsab * dscd * (-qh ** 2) / (sab0 + 2 * kab * qh)
        sym_eqs.append(sp.expand(d_sym))
    d_sym_half = sp.expand(sym_eqs[0].subs(c_xy, R(1, 2)))
    d_sym_zero = sp.expand(sym_eqs[0].subs(c_xy, S0))
    require_sp_nonzero(d_sym_half, "x<->y sym c_xy=1/2")
    require_sp_nonzero(d_sym_zero, "x<->y sym c_xy=0")
    sym_sol = sp.linsolve(sym_eqs, (c_xy,))
    require_sp_zero(sp.expand(d1_sp), "c_4x short-pulse d1 = 0")
    require_sp_nonzero(sp.expand(d2_sp), "c_4x short-pulse d2 != 0")
    require_sp_nonzero(sp.expand(d_c4x_1), "c_4x O(f^2) q1=1")
    require_sp_nonzero(sp.expand(d_c4x_h), "c_4x O(f^2) q1=qm/2")
    # Verify short-pulse IBP identity on f0 = s^2 (1-s)^2
    s_, t_ = sp.symbols("s t")
    f0 = s_ ** 2 * (S1 - s_) ** 2
    lhs_ibp = sp.integrate(sp.integrate(sp.exp(2 * I * s_ + 3 * I * t_) * sp.diff(f0, s_) * sp.diff(f0.subs(s_, t_), t_), (t_, 0, s_)), (s_, 0, 1))
    rhs_ibp = -I * (R(2) - R(3)) / 2 * sp.integrate(sp.exp(5 * I * s_) * f0 ** 2, (s_, 0, 1)) - 6 * sp.integrate(
        sp.integrate(sp.exp(2 * I * s_ + 3 * I * t_) * f0 * f0.subs(s_, t_), (t_, 0, s_)), (s_, 0, 1)
    )
    require_sp_zero(sp.simplify(lhs_ibp - rhs_ibp), "short-pulse IBP")
    print(f"  x<->y sym O(f): c_xy=1/2:{d_sym_half}, c_xy=0:{d_sym_zero}, solve(c_xy)={sym_sol}")
    print(f"  c_4x!=1 O(f^2): d1=0, d2={sp.expand(d2_sp)}, two-mode(q1=1)={sp.expand(d_c4x_1)}, (q1=qm/2)={sp.expand(d_c4x_h)}")
    print("  PASS: SDPW 9-var --++/+++-/---+/++++/----, 5-pt Hodges ratio=8, c_D=0 EmptySet, all O(f)/O(f^2) checks")


# ---------------------------------------------------------------------------
# Section 9: Real Lorentzian 4D sandwich wave, caustic, and finite-eps checks
# ---------------------------------------------------------------------------
def section9_real_lorentzian() -> None:
    print("[9] Real Lorentzian sandwich wave, caustic continuation, and variant refutations")
    # 9a. Exact vacuum family e_1 = r e^psi, e_2 = r e^{-psi}, r'' = -(psi')^2 r
    u = sp.Symbol("u")
    rf = sp.Function("r")(u)
    psif = sp.Function("psi")(u)
    e1f, e2f = rf * sp.exp(psif), rf * sp.exp(-psif)
    sub_r = {sp.diff(rf, u, 2): -sp.diff(psif, u) ** 2 * rf}
    h1 = sp.simplify((sp.diff(e1f, u, 2) / e1f).subs(sub_r))
    h2 = sp.simplify((sp.diff(e2f, u, 2) / e2f).subs(sub_r))
    h_exp = sp.diff(psif, u, 2) + 2 * (sp.diff(rf, u) / rf) * sp.diff(psif, u)
    require_sp_zero(sp.simplify(h1 - h_exp), "H_11 = h")
    require_sp_zero(sp.simplify(h2 + h_exp), "H_22 = -h")
    s1f = sp.simplify(-sp.diff(e1f, u) / e1f)
    s2f = sp.simplify(-sp.diff(e2f, u) / e2f)
    thf = sp.simplify(s1f + s2f)
    require_sp_zero(sp.simplify(thf + 2 * sp.diff(rf, u) / rf), "theta = -2 r'/r")
    require_sp_zero(sp.simplify(sp.diff(thf, u).subs(sub_r) - (s1f ** 2 + s2f ** 2)), "dot(theta) = tr(sigma^2)")

    # 9b. 2D Fresnel continuation of Phi_k^- and G_F across u_f, plus Mobius map w
    tx, ty, b, c, kp, xx, yy, kk = sp.symbols("tx ty b c kp xx yy kk", real=True)
    rx, ry = -b * tx, -b * ty
    a_fr = -kp / (2 * (tx - ty)) - kp / (2 * ty)
    b_fr = kp * xx / (tx - ty) + kk / ry
    c_fr = -kp * xx ** 2 / (2 * (tx - ty)) - kk ** 2 / (2 * kp * b ** 2 * ty)
    require_sp_zero(sp.simplify((I * kp / (2 * sp.pi * (tx - ty))) * (S1 / ry) * (I * sp.pi / a_fr) - S1 / rx), "Fresnel pref 1/r")
    require_sp_zero(sp.simplify(c_fr - b_fr ** 2 / (4 * a_fr) - (-kp * xx ** 2 / (2 * tx) + kk * xx / rx - kk ** 2 / (2 * kp * b ** 2 * tx))), "Fresnel phase")
    a_gf = (S1 / (2 * kp)) * (-S1 / (b ** 2 * tx) + S1 / (b ** 2 * ty))
    b_gf = xx / rx - yy / ry
    require_sp_zero(sp.simplify((S1 / (rx * ry)) * (I / (4 * sp.pi * a_gf)) - I * kp / (2 * sp.pi * (tx - ty))), "G_F pref")
    require_sp_zero(sp.simplify(-kp * xx ** 2 / (2 * tx) + kp * yy ** 2 / (2 * ty) - b_gf ** 2 / (4 * a_gf) + kp * (xx - yy) ** 2 / (2 * (tx - ty))), "G_F phase")
    require_sp_zero(sp.simplify((c / b + tx) / (c * rx) - (-S1 / (b * c) - S1 / (b ** 2 * tx))), "Mobius w")

    # 9c. w-coordinate IBP, Fubini, and 9-region O(1), O(eps), O(b) (s_c in {1, -1, 0})
    w, wx, wy, sc = sp.symbols("w wx wy sc")
    winf = -S1 / (b * c)

    def poly_anti(poly, om):
        poly = sp.expand(poly)
        if poly == 0:
            return S0
        deg = sp.Poly(poly, w).degree()
        q = S0
        cur = poly
        for k in range(deg + 1):
            q += (-1) ** k * cur / (I * om) ** (k + 1)
            cur = sp.diff(cur, w)
        return sp.expand(q)

    def osc_int(poly, om, lo, hi):
        q = poly_anti(poly, om)
        ev = lambda pt: S0 if pt in ("-oo", "+oo") else q.subs(w, pt) * sp.exp(I * om * pt)
        return ev(hi) - ev(lo)

    def osc_out(poly, om, sc_):
        return osc_int(poly, om, S0, "+oo") + sc_ * osc_int(poly, om, "-oo", winf)

    def osc_dbl(px, py, wx_, wy_, sc_):
        qy = poly_anti(py, wy_)
        return (
            osc_int(px * qy, wx_ + wy_, S0, "+oo")
            - qy.subs(w, S0) * osc_int(px, wx_, S0, "+oo")
            + sc_ ** 2 * osc_int(px * qy, wx_ + wy_, "-oo", winf)
            + sc_ * osc_int(px, wx_, "-oo", winf) * osc_int(py, wy_, S0, "+oo")
        )

    g0, g1, p0, p1 = sp.symbols("g0 g1 p0 p1")
    gf = (S1 + b * c * w) * (g0 + g1 * w)
    require_sp_zero(
        sp.simplify(osc_dbl(sp.diff(gf, w) + I * wx * gf, p0 + p1 * w, wx, wy, S1) + osc_out(gf * (p0 + p1 * w), wx + wy, S1)),
        "w-IBP in x",
    )
    qx = poly_anti(g0 + g1 * w, wx)
    dbl_xf = (
        -osc_int(qx * (p0 + p1 * w), wx + wy, S0, "+oo")
        + qx.subs(w, winf) * sp.exp(I * wx * winf) * osc_int(p0 + p1 * w, wy, "-oo", winf)
        - osc_int(qx * (p0 + p1 * w), wx + wy, "-oo", winf)
        + osc_int(g0 + g1 * w, wx, "-oo", winf) * osc_int(p0 + p1 * w, wy, S0, "+oo")
    )
    require_sp_zero(sp.simplify(osc_dbl(g0 + g1 * w, p0 + p1 * w, wx, wy, S1) - dbl_xf), "w-Fubini")

    # 9-region O(1) and O(eps) with g = u^2 (1-u)^2 (int g = 1/30 != 0)
    gp_fn = u ** 2 * (S1 - u) ** 2
    gg_fn = sp.integrate(gp_fn, (u, 0, u))
    wx0, wy0 = R(-3, 2), R(1, 2)
    qm0 = -(wx0 + wy0)
    o0 = (
        S1 / (I * wy0 * I * (wx0 + wy0))
        + (sp.exp(I * wx0) - S1) / (I * wx0 * I * wy0)
        + sp.integrate(sp.exp(I * wx0 * u) * (sp.exp(I * wy0 * u) - S1) / (I * wy0), (u, 0, 1))
        - sp.exp(I * wx0) / (I * wx0 * I * wy0)
        - sp.exp(I * wx0) * (sp.exp(I * wy0) - S1) / (I * wx0 * I * wy0)
        + (-sp.exp(I * (wx0 + wy0)) / (I * (wx0 + wy0)) + sp.exp(I * (wx0 + wy0)) / (I * wx0)) / (I * wy0)
    )
    require_sp_zero(sp.simplify(o0), "9-reg O(1) = 0")
    ax_s, bx_s, cx_s = sp.symbols("ax bx cx")
    dfx = ax_s * gp_fn + bx_s * sp.diff(gp_fn, u) + cx_s * gg_fn
    ghat = sp.integrate(gp_fn * sp.exp(-I * qm0 * u), (u, 0, 1))
    ix = (sp.integrate(dfx * sp.exp(-I * qm0 * u), (u, 0, 1)) + cx_s * gg_fn.subs(u, 1) * sp.exp(-I * qm0) / (I * qm0)) / (I * wy0)
    require_sp_zero(sp.simplify(ix - ghat * (ax_s + I * qm0 * bx_s + cx_s / (I * qm0)) / (I * wy0)), "9-reg O(eps)")

    # 9-region O(b) I_1, I_2 with theta_0(u) = 2 b (3 u^2 - 2 u^3) (fast polynomial integration via poly_anti)
    def int_01(poly_u, om):
        q = poly_anti(poly_u.subs(u, w), om)
        return q.subs(w, S1) * sp.exp(I * om) - q.subs(w, S0)

    wxv, wyv = R(-197, 48), R(53, 16)
    qmv = -(wxv + wyv)
    th0 = 2 * b * (3 * u ** 2 - 2 * u ** 3)
    th0p = sp.diff(th0, u)
    ig = lambda om: int_01(th0p, om)
    i1 = (
        int_01(th0, wxv + wyv) / (I * wyv)
        + (sp.exp(I * (wxv + wyv)) / (I * wyv)) * osc_out(2 * b * (S1 + b * w), wxv, sc).subs(c, S1)
        + sp.exp(I * (wxv + wyv)) * osc_dbl(2 * b * (S1 + b * w), S1, wxv, wyv, sc).subs(c, S1)
    )
    i2 = (
        (sp.exp(I * wxv) * int_01(th0, wyv) - int_01(th0, wxv + wyv)) / (I * wxv)
        + int_01(th0, wyv) * sp.exp(I * wxv) * osc_out(S1, wxv, sc).subs(c, S1)
        + sp.exp(I * (wxv + wyv)) * osc_dbl(S1, 2 * b * (S1 + b * w), wxv, wyv, sc).subs(c, S1)
    )
    ex, ey = sp.symbols("Ex Ey")
    clean_e = lambda expr: sp.expand(
        expr.subs({
            sp.exp(-I * wxv / b): ex, sp.exp(-I * wyv / b): ey, sp.exp(-I * (wxv + wyv) / b): ex * ey,
            sp.exp(I * wxv / b): S1 / ex, sp.exp(I * wyv / b): S1 / ey, sp.exp(I * (wxv + wyv) / b): S1 / (ex * ey),
        })
    )
    i1c, i2c = clean_e(i1), clean_e(i2)
    i1_exp = (ig(-qmv) / (I * qmv)) / (I * wyv)
    i2_exp = (ig(-qmv) / (I * qmv)) / (-I * wxv) + sc * (sp.exp(I * wxv) * ex / (I * wxv)) * (ig(wyv) / (-I * wyv))
    require_sp_zero(sp.expand(i1c.coeff(b, 1) * b - i1_exp), "I_1 O(b)")
    require_sp_zero(sp.expand(i2c.coeff(b, 1) * b - i2_exp), "I_2 O(b)")
    require(sc not in sp.expand(i1c.subs({ex: S0, ey: S0})).free_symbols, "I_1 no sc at Ex=Ey=0")
    require(sc not in sp.expand(i2c.subs({ex: S0, ey: S0})).free_symbols, "I_2 no sc at Ex=Ey=0")
    # p_Om = 0, 2, 3 O(b) check with r(u) = 1 - (b/2) u^2 on [0, 1]
    for p_val in (0, 2, 3):
        d_wave = int_01((p_val - 1) * (b / 2) * u ** 2, -qmv)
        d_out = sp.exp(-I * qmv) * (
            -poly_anti((S1 + b * w) ** p_val, -qmv).subs(w, S0) * (S1 + p_val * b / 2)
            + poly_anti(S1 + b * w, -qmv).subs(w, S0) * (S1 + b / 2)
        )
        om_hat = int_01(2 * b, -qmv) / (2 * (I * qmv) ** 2)
        require_sp_zero(sp.expand(sp.expand(d_wave + d_out).coeff(b, 1) * b - (p_val - 1) * om_hat), f"p_Om={p_val} O(b)")

    # 9d. Real Lorentzian kinematics ps_a, ps_h = ps_a/2, ps_q = ps_a/4
    ep_p, ep_m = [S1, I], [S1, -I]
    kps4 = [R(3), R(4), R(-2), R(-5)]
    ps_a = [[R(1), R(2)], [R(-3), R(5)], [R(4), R(-1)], [R(-2), R(-6)]]
    ps_h = [[p[0] / 2, p[1] / 2] for p in ps_a]
    ps_q = [[p[0] / 4, p[1] / 4] for p in ps_a]
    refl = lambda ps: [[p[0], -p[1]] for p in ps]
    rot90 = lambda ps: [[-p[1], p[0]] for p in ps]

    # O(eps) M_4^{GR} and Delta_O1(c_D, c_s) on real PW E = I + eps diag(1,-1) e^{i qm u}
    c_d, c_s, fx, fy = sp.symbols("c_D c_s fx fy")

    def real_o1(ps, hel: str):
        epsh = [ep_p if h == "+" else ep_m for h in hel]
        qm = -sum((td_r(ps[r], ps[r]) / (2 * kps4[r]) for r in range(4)), S0)
        m_gr = S0
        d_o1 = S0
        for a, b_, c_, d in ((0, 1, 2, 3), (0, 2, 1, 3), (0, 3, 1, 2)):
            ka, kb, kc, kd = kps4[a], kps4[b_], kps4[c_], kps4[d]
            kab, kcd = ka + kb, kc + kd
            ea, eb, ec, ed_ = epsh[a], epsh[b_], epsh[c_], epsh[d]

            def get_v(i, j, fg):
                def ke(r):
                    kr = kps4[r]
                    pr = [ps[r][0] * (S1 - fg), ps[r][1] * (S1 + fg)]
                    er = epsh[r]
                    return sp.Matrix([kr, pr[0], pr[1], (pr[0] ** 2 + pr[1] ** 2) / (2 * kr)]), sp.Matrix([S0, er[0], er[1], (er[0] * pr[0] + er[1] * pr[1]) / kr])

                ki, ei = ke(i)
                kj, ej = ke(j)
                d4 = lambda u_, v_: (u_.T * ETA_R * v_)[0]
                return d4(ei, ej) * (ki - kj) + 2 * d4(ei, kj) * ej - 2 * d4(ej, ki) * ei, d4(ki, kj)

            vab, kab_d = get_v(a, b_, fx)
            vcd, kcd_d = get_v(c_, d, fy)
            pab_x = [(ps[a][0] + ps[b_][0]) * (S1 - fx), (ps[a][1] + ps[b_][1]) * (S1 + fx)]
            pab_y = [(ps[a][0] + ps[b_][0]) * (S1 - fy), (ps[a][1] + ps[b_][1]) * (S1 + fy)]
            ex_gr = -((ETA_R * vab).T * (p_mat_r(kab, pab_x) * ETA_R * p_mat_r(kab, pab_y).T) * (ETA_R * vcd))[0]
            ex_0 = -((ETA_R * vab).T * ETA_R * (ETA_R * vcd))[0]
            cont = -(ed_r(ea, ec) * ed_r(eb, ed_) - ed_r(ea, ed_) * ed_r(eb, ec)) * (kab_d + kcd_d)
            n_gr = sp.expand(ex_gr + cont)
            n0_0 = n_gr.subs({fx: S0, fy: S0})
            dn_d = sp.expand(ex_gr - ex_0)
            qab = [ka * ps[b_][m] - kb * ps[a][m] for m in range(2)]
            qcd = [kc * ps[d][m] - kd * ps[c_][m] for m in range(2)]
            dqab, dqcd = [-qab[0], qab[1]], [-qcd[0], qcd[1]]
            sab, scd = td_r(qab, qab) / (ka * kb), td_r(qcd, qcd) / (kc * kd)
            dsab, dscd = 2 * td_r(qab, dqab) / (ka * kb), 2 * td_r(qcd, dqcd) / (kc * kd)
            cab, ccd = c_tensor(ka, kb, ea, eb), c_tensor(kc, kd, ec, ed_)
            va = [cab[i][0] * qab[0] + cab[i][1] * qab[1] for i in range(2)]
            vc = [ccd[i][0] * qcd[0] + ccd[i][1] * qcd[1] for i in range(2)]
            ll = R(1, 2) * (ed_r(ea, eb) * ed_r(ec, ed_) * (ka - kb) * (kc - kd) / kab ** 2 - (ed_r(ea, ec) * ed_r(eb, ed_) - ed_r(ea, ed_) * ed_r(eb, ec)))
            ux = [4 * (cab[0][m] * vc[0] + cab[1][m] * vc[1]) + 2 * ll * qab[m] / (ka * kb) for m in range(2)]
            uy = [4 * (ccd[0][m] * va[0] + ccd[1][m] * va[1]) + 2 * ll * qcd[m] / (kc * kd) for m in range(2)]
            sig = [-I * qm, I * qm]
            rx_w = -I * ka * kb * kab * (ux[0] ** 2 * sig[0] + ux[1] ** 2 * sig[1])
            ry_w = -I * kc * kd * kcd * (uy[0] ** 2 * sig[0] + uy[1] ** 2 * sig[1])
            m_gr += (2 * n0_0 * sp.diff(n_gr, fx).subs({fx: S0, fy: S0}) + rx_w + n0_0 ** 2 * dsab / (2 * kab * qm)) / scd
            m_gr += (2 * n0_0 * sp.diff(n_gr, fy).subs({fx: S0, fy: S0}) + ry_w + n0_0 ** 2 * dscd / (2 * kcd * qm)) / sab
            ds_x = -(c_s + S1) * rx_w
            ds_y = -(c_s + S1) * ry_w
            d_o1 += (2 * (c_d - S1) * n0_0 * sp.diff(dn_d, fx).subs({fx: S0, fy: S0}) + ds_x) / scd
            d_o1 += (2 * (c_d - S1) * n0_0 * sp.diff(dn_d, fy).subs({fx: S0, fy: S0}) + ds_y) / sab
        return sp.expand(m_gr), sp.expand(d_o1)

    m1_pppm, d1_pppm = real_o1(ps_h, "+++-")
    m1_mmpp, d1_mmpp = real_o1(ps_h, "--++")
    require(sp.linsolve([d1_pppm, d1_mmpp], (c_d, c_s)) == sp.FiniteSet((S1, -S1)), "real PW O(eps) unique (1,-1)")
    # Heisenberg shift p_r -> p_r + k_r * (1, 0) on +++- at ps_h: kills c_D=0 for all c_s and lambda(eps).
    ps_h_sh = [[ps_h[r][0] + kps4[r], ps_h[r][1]] for r in range(4)]
    m1_pppm_sh, d1_pppm_sh = real_o1(ps_h_sh, "+++-")
    require_sp_zero(sp.expand(m1_pppm_sh - m1_pppm), "real PW M_GR Heisenberg inv")
    heis_real = sp.expand((d1_pppm_sh - d1_pppm).subs(c_d, S0))
    require(c_s not in heis_real.free_symbols, "real PW Heisenberg shift indep of c_s")
    require_sp_nonzero(heis_real, "real PW c_D=0 Heisenberg shift != 0")
    cs_slope_pppm = sp.expand(sp.diff(d1_pppm, c_s))
    require_sp_nonzero(cs_slope_pppm, "real PW +++- c_s slope != 0")
    # Also check c_D=1, c_s != -1 cannot be absorbed by lambda(eps) at O(eps): compare ratio with ps_b/2.
    ps_bh = [[R(1), R(-7, 2)], [R(5, 2), R(1, 2)], [R(-3, 2), R(2)], [R(-2), R(1)]]
    qm_bh = -sum((td_r(ps_bh[r], ps_bh[r]) / (2 * kps4[r]) for r in range(4)), S0)
    require_sp_nonzero(qm_bh, "qm_bh != 0")
    for i in range(4):
        for j in range(i + 1, 4):
            qij = [kps4[i] * ps_bh[j][m] - kps4[j] * ps_bh[i][m] for m in range(2)]
            require_sp_nonzero(td_r(qij, qij), f"ps_bh s_{i}{j} != 0")
    m1_pppm_b, d1_pppm_b = real_o1(ps_bh, "+++-")
    cs_slope_b = sp.expand(sp.diff(d1_pppm_b, c_s))
    require_sp_nonzero(m1_pppm_b, "ps_bh M1 != 0")
    require_sp_nonzero(sp.expand(cs_slope_pppm * m1_pppm_b - cs_slope_b * m1_pppm), "real PW c_s not rescaling")
    # Also check c_D=0 +++- out-region scaling on E = r I: all three ++ pairs have k_{++} > 0,
    # and in (ux = 1/r_x, uy = 1/r_y), every term of rho_flip(n_l ntilde_l) has (deg_x >= 1, deg_y >= 1)
    # or (deg_y == 0, deg_x >= 3), so after multiplying by r_x r_y = 1/(ux uy), deg_y >= 0 or (deg_y=-1, deg_x>=2).
    ux_s, uy_s, ax1_s, ax2_s, ay1_s, ay2_s = sp.symbols("ux uy ax1 ax2 ay1 ay2")
    eps_pppm_s = [ep_p, ep_p, ep_p, ep_m]
    for a, b_, c_, d in ((0, 1, 2, 3), (0, 2, 1, 3), (1, 2, 0, 3)):
        ka, kb, kc, kd = kps4[a], kps4[b_], kps4[c_], kps4[d]
        kab, kcd = ka + kb, kc + kd
        require(kab > 0, f"k_{a}{b_} > 0")
        cab = c_tensor(ka, kb, eps_pppm_s[a], eps_pppm_s[b_])
        ccd = c_tensor(kc, kd, eps_pppm_s[c_], eps_pppm_s[d])
        qab = [(ka * ps_h[b_][m] - kb * ps_h[a][m]) * ux_s + [ax1_s, ax2_s][m] for m in range(2)]
        qcd = [(kc * ps_h[d][m] - kd * ps_h[c_][m]) * uy_s + [ay1_s, ay2_s][m] for m in range(2)]
        va = [cab[i][0] * qab[0] + cab[i][1] * qab[1] for i in range(2)]
        vc = [ccd[i][0] * qcd[0] + ccd[i][1] * qcd[1] for i in range(2)]
        dp = [(ps_h[a][m] + ps_h[b_][m]) * (ux_s - uy_s) for m in range(2)]
        vab_rf = sp.Matrix([S0, 2 * va[0], 2 * va[1], S0])
        ecd_v = ed_r(eps_pppm_s[c_], eps_pppm_s[d])
        scd_v = td_r(qcd, qcd) / (kc * kd)
        vcd_rf = sp.Matrix([ecd_v * (kc - kd), 2 * vc[0], 2 * vc[1], -ecd_v * (kc - kd) * scd_v / (2 * kcd ** 2)])
        nl = sp.expand(-((p_mat_r(kab, dp) * vab_rf).T * ETA_R * vcd_rf)[0])
        nlt = nl.subs({ax1_s: -ax1_s, ax2_s: -ax2_s, ay1_s: -ay1_s, ay2_s: -ay2_s})
        prod_p = sp.Poly(sp.expand(nl * nlt), ux_s, uy_s, ax1_s, ax2_s, ay1_s, ay2_s)
        for mon in prod_p.monoms():
            dx_u, dy_u, a1x, a2x, a1y, a2y = mon
            # On u >= 1, sigma = (b/r) I, so each pair of a_x gives ux^1 and each pair of a_y gives uy^1
            if (a1x + a2x) % 2 == 0 and (a1y + a2y) % 2 == 0:
                ex_x = dx_u + (a1x + a2x) // 2
                ex_y = dy_u + (a1y + a2y) // 2
                require((ex_x >= 1 and ex_y >= 1) or (ex_y == 0 and ex_x >= 3), f"c_D=0 scaling {mon}")
    # Check x^2-odd and rot90 on --++ at ps_h
    m1_r, _ = real_o1(refl(ps_h), "--++")
    m1_rot, _ = real_o1(rot90(ps_h), "--++")
    m1_rot_r, _ = real_o1(refl(rot90(ps_h)), "--++")
    m1_odd = sp.expand((m1_mmpp - m1_r) / 2)
    m1_rot_odd = sp.expand((m1_rot - m1_rot_r) / 2)
    require_sp_nonzero(m1_odd, "M1_odd(ps_h) != 0")
    require_sp_nonzero(m1_mmpp, "M1_mmpp(ps_h) != 0")
    require_sp_zero(sp.expand(m1_mmpp + m1_rot), "M1_mmpp anti-inv under rot90")
    require_sp_zero(sp.expand(m1_odd + m1_rot_odd), "M1_odd anti-inv under rot90")
    m1_pppm_rot, _ = real_o1(rot90(ps_h), "+++-")
    require_sp_zero(sp.expand(m1_pppm + m1_pppm_rot), "+++- M1 anti-inv under rot90")
    require_sp_nonzero(m1_pppm, "+++- M1(ps_h) != 0")

    # 9e. O(eps^2) x^2-odd sector, 2 L_t + 2 L_u, 4 residues, p_Om, c_4s, A_log, c_2=0
    eps_m = [ep_m, ep_m, ep_p, ep_p]
    c_tr, c_4s, p_om, as_, at_, au_, ggt = sp.symbols("c_tr c_4s p_Om as_ at_ au_ ggt")

    def delta_o2(ps, c2v):
        qm = -sum((td_r(ps[r], ps[r]) / (2 * kps4[r]) for r in range(4)), S0)
        tot = S0
        for sgn, alp, (a, b_, c_, d) in ((1, as_, (0, 1, 2, 3)), (-1, at_, (0, 2, 1, 3)), (1, au_, (0, 3, 1, 2))):
            ka, kb, kc, kd = kps4[a], kps4[b_], kps4[c_], kps4[d]
            kab, kcd = ka + kb, kc + kd
            ea, eb, ec, ed_ = eps_m[a], eps_m[b_], eps_m[c_], eps_m[d]
            qab = [ka * ps[b_][m] - kb * ps[a][m] for m in range(2)]
            qcd = [kc * ps[d][m] - kd * ps[c_][m] for m in range(2)]
            sab, scd = td_r(qab, qab) / (ka * kb), td_r(qcd, qcd) / (kc * kd)
            cab, ccd = c_tensor(ka, kb, ea, eb), c_tensor(kc, kd, ec, ed_)
            va = [cab[i][0] * qab[0] + cab[i][1] * qab[1] for i in range(2)]
            vc = [ccd[i][0] * qcd[0] + ccd[i][1] * qcd[1] for i in range(2)]
            x0 = 4 * td_r(va, vc)
            dxx_x = -8 * (c_tr - S1) * I * ka * kb * kab * (ed_r(ea, eb) ** 2 / kab ** 2) * td_r(vc, vc)
            dxx_y = -8 * (c_tr - S1) * I * kc * kd * kcd * (ed_r(ec, ed_) ** 2 / kcd ** 2) * td_r(va, va)
            l_ex = R(1, 2) * ed_r(ea, eb) * ed_r(ec, ed_) * (ka - kb) * (kc - kd) / kab ** 2
            l_ct = -(ed_r(ea, ec) * ed_r(eb, ed_) - ed_r(ea, ed_) * ed_r(eb, ec)) + 2 * sgn * ggt
            lx, ly = l_ex + alp * l_ct, l_ex + (S1 - alp) * l_ct
            n0 = x0 + lx * sab + ly * scd
            dx = (
                dxx_x + 8 * lx * ((c2v - S1) * c_tr + 2) * I * kab * td_r(va, vc)
                + lx ** 2 * (2 * (c2v - S1) * c_tr + 4) * I * kab * sab
                + 2 * lx * ly * (c2v * c_tr + S1) * I * kab * scd
                + (c_4s - S1) * lx ** 2 * (-2 * kab ** 2 * I * qm)
                + (p_om - S1) * n0 ** 2 / (2 * I * qm)
            )
            dy = (
                dxx_y + 8 * ly * ((c2v - S1) * c_tr + 2) * I * kcd * td_r(va, vc)
                + ly ** 2 * (2 * (c2v - S1) * c_tr + 4) * I * kcd * scd
                + 2 * lx * ly * (c2v * c_tr + S1) * I * kcd * sab
                + (c_4s - S1) * ly ** 2 * (-2 * kcd ** 2 * I * qm)
                + (p_om - S1) * n0 ** 2 / (2 * I * qm)
            )
            tot += dx / scd + dy / sab
        return sp.expand(tot)

    require_sp_zero(delta_o2(ps_h, -S1).subs({c_tr: S1, c_4s: S1, p_om: S1}), "Wick delta_O2 = 0")
    d_odd_gen = sp.expand((delta_o2(ps_h, S1) - delta_o2(refl(ps_h), S1)) / 2)
    require(c_tr not in d_odd_gen.free_symbols and c_4s not in d_odd_gen.free_symbols, "D_odd indep of c_tr, c_4s")
    d_odd_rot = sp.expand((delta_o2(rot90(ps_h), S1) - delta_o2(refl(rot90(ps_h)), S1)) / 2)
    require_sp_zero(sp.expand(d_odd_gen - d_odd_rot), "D_odd inv under rot90")
    d_odd_h = d_odd_gen.subs({p_om: S1, as_: R(1, 2), at_: R(1, 2), au_: R(1, 2), ggt: S0})
    require_sp_zero(d_odd_h + R(7983200512, 532491), "D_odd(ps_h)")
    # Also check D_odd for c_2 = 0, c_tr = 1 is exactly half.
    d_odd_c20 = sp.expand((delta_o2(ps_h, S0) - delta_o2(refl(ps_h), S0)) / 2).subs(
        {c_tr: S1, p_om: S1, as_: R(1, 2), at_: R(1, 2), au_: R(1, 2), ggt: S0}
    )
    require_sp_zero(d_odd_c20 - d_odd_h / 2, "c_2=0 c_tr=1 is half D_odd")

    # Solve (c_tr, c_4s, p_Om) over 4 real points for c_2 = 1 and c_2 = 0
    ps_4 = [
        ps_a,
        [[R(2), R(-7)], [R(5), R(1)], [R(-3), R(4)], [R(-4), R(2)]],
        [[R(-1), R(3)], [R(2), R(4)], [R(1), R(-5)], [R(-2), R(-2)]],
        [[R(5), R(1)], [R(-2), R(-3)], [R(-1), R(6)], [R(-2), R(-4)]],
    ]
    sub0 = {as_: R(1, 2), at_: R(1, 2), au_: R(1, 2), ggt: S0}
    require(sp.linsolve([delta_o2(p, S1).subs(sub0) for p in ps_4], (c_tr, c_4s, p_om)) == sp.EmptySet, "c_2=1 EmptySet")
    require(sp.linsolve([delta_o2(p, S0).subs(sub0) for p in ps_4], (c_tr, c_4s, p_om)) == sp.FiniteSet((R(2), S1, S1)), "c_2=0 unique (2,1,1)")

    # Symbolic 2 L_t, 2 L_u and all 4 complexified residues of D_odd
    sk1, sk2, sk3 = sp.symbols("k1 k2 k3")
    sk4 = -(sk1 + sk2 + sk3)
    require_sp_zero(sp.cancel((sk1 - sk3) * (sk2 - sk4) / (sk1 + sk3) ** 2 + S1 + 2 * (sk1 * sk4 + sk2 * sk3) / (sk1 + sk3) ** 2), "2 L_t")
    require_sp_zero(sp.cancel((sk1 - sk4) * (sk2 - sk3) / (sk1 + sk4) ** 2 + S1 + 2 * (sk1 * sk3 + sk2 * sk4) / (sk1 + sk4) ** 2), "2 L_u")
    l2t = -8 * (kps4[0] * kps4[3] + kps4[1] * kps4[2]) / (kps4[0] + kps4[2]) ** 2
    l2u = -8 * (kps4[0] * kps4[2] + kps4[1] * kps4[3]) / (kps4[0] + kps4[3]) ** 2
    require(l2t == 184 and l2u == 52 and l2t + l2u == 236, "2 L_t = 184, 2 L_u = 52")

    ts = sp.Symbol("t")
    for lbl, (a, b_, c_, d), exp_x, exp_x2 in (
        ("s24", (0, 2, 1, 3), R(-161, 15), R(93058, 225)),
        ("s13", (1, 3, 0, 2), R(161, 15), R(-93058, 225)),
        ("s23", (0, 3, 1, 2), R(91, 15), R(-19838, 225)),
        ("s14", (1, 2, 0, 3), R(-91, 15), R(19838, 225)),
    ):
        kab, kcd = kps4[a] + kps4[b_], kps4[c_] + kps4[d]
        qab, qcd = [S1, S0], [ts, I * ts]
        pt = [None] * 4
        pt[a] = [-qab[m] / kab for m in range(2)]
        pt[b_] = [qab[m] / kab for m in range(2)]
        pt[c_] = [-qcd[m] / kcd for m in range(2)]
        pt[d] = [qcd[m] / kcd for m in range(2)]
        for i, j in ((0, 1), (2, 3), (0, 2), (1, 3), (0, 3), (1, 2)):
            qij = [kps4[i] * pt[j][m] - kps4[j] * pt[i][m] for m in range(2)]
            sij = sp.expand(td_r(qij, qij) / (kps4[i] * kps4[j]))
            if (i, j) == (min(c_, d), max(c_, d)):
                require_sp_zero(sij, f"{lbl} vanishes")
            else:
                require_sp_nonzero(sij, f"{lbl} other s_{i}{j} != 0")
        qm_t = sp.expand(-sum((td_r(pt[r], pt[r]) / (2 * kps4[r]) for r in range(4)), S0))
        require_sp_nonzero(qm_t, f"{lbl} qm != 0")
        cab, ccd = c_tensor(kps4[a], kps4[b_], eps_m[a], eps_m[b_]), c_tensor(kps4[c_], kps4[d], eps_m[c_], eps_m[d])
        va = [cab[i][0] * qab[0] + cab[i][1] * qab[1] for i in range(2)]
        vc = [ccd[i][0] * qcd[0] + ccd[i][1] * qcd[1] for i in range(2)]
        vcr = [ccd[i][0] * qcd[0] - ccd[i][1] * qcd[1] for i in range(2)]
        x0, x0r = sp.expand(4 * td_r(va, vc)), sp.expand(4 * td_r(va, vcr))
        require_sp_zero(sp.expand((x0 - x0r) / 2 - exp_x * ts), f"{lbl} X0_odd")
        require_sp_zero(sp.expand((x0 ** 2 - x0r ** 2) / 2 - exp_x2 * ts ** 2), f"{lbl} X02_odd")

    # p_Om != 1 on +++- at ps_h (L_l = 0, rot90-invariant)
    eps_p = [ep_p, ep_p, ep_p, ep_m]

    def pom_pppm(ps):
        acc = S0
        for a, b_, c_, d in ((0, 1, 2, 3), (0, 2, 1, 3), (0, 3, 1, 2)):
            ka, kb, kc, kd = kps4[a], kps4[b_], kps4[c_], kps4[d]
            ea, eb, ec, ed_ = eps_p[a], eps_p[b_], eps_p[c_], eps_p[d]
            ll = R(1, 2) * (ed_r(ea, eb) * ed_r(ec, ed_) * (ka - kb) * (kc - kd) / (ka + kb) ** 2 - (ed_r(ea, ec) * ed_r(eb, ed_) - ed_r(ea, ed_) * ed_r(eb, ec)))
            require_sp_zero(ll, "+++- L_l = 0")
            qab = [ka * ps[b_][m] - kb * ps[a][m] for m in range(2)]
            qcd = [kc * ps[d][m] - kd * ps[c_][m] for m in range(2)]
            sab, scd = td_r(qab, qab) / (ka * kb), td_r(qcd, qcd) / (kc * kd)
            cab, ccd = c_tensor(ka, kb, ea, eb), c_tensor(kc, kd, ec, ed_)
            va = [cab[i][0] * qab[0] + cab[i][1] * qab[1] for i in range(2)]
            vc = [ccd[i][0] * qcd[0] + ccd[i][1] * qcd[1] for i in range(2)]
            acc += (4 * td_r(va, vc)) ** 2 * (S1 / scd + S1 / sab)
        return sp.expand(acc)

    dp_h = pom_pppm(ps_h)
    require_sp_nonzero(dp_h, "+++- p_Om coeff != 0")
    require_sp_zero(sp.expand(dp_h - pom_pppm(rot90(ps_h))), "+++- p_Om rot90 inv")

    # c_4s != 1 and A_log at ps_h and ps_q = ps_a/4
    qm_h = -sum((td_r(ps_h[r], ps_h[r]) / (2 * kps4[r]) for r in range(4)), S0)
    qm_q = -sum((td_r(ps_q[r], ps_q[r]) / (2 * kps4[r]) for r in range(4)), S0)
    require(qm_h == R(19, 24) and qm_q == R(19, 96), "qm_h, qm_q")
    d_c4s_h = S0
    for a, b_, c_, d in ((0, 1, 2, 3), (0, 2, 1, 3), (0, 3, 1, 2)):
        ka, kb, kc, kd = kps4[a], kps4[b_], kps4[c_], kps4[d]
        kab = ka + kb
        ea, eb, ec, ed_ = eps_m[a], eps_m[b_], eps_m[c_], eps_m[d]
        qab = [ka * ps_h[b_][m] - kb * ps_h[a][m] for m in range(2)]
        qcd = [kc * ps_h[d][m] - kd * ps_h[c_][m] for m in range(2)]
        sab, scd = td_r(qab, qab) / (ka * kb), td_r(qcd, qcd) / (kc * kd)
        require_sp_nonzero(sab, "ps_h sab")
        require_sp_nonzero(scd, "ps_h scd")
        ll = R(1, 2) * (ed_r(ea, eb) * ed_r(ec, ed_) * (ka - kb) * (kc - kd) / kab ** 2 - (ed_r(ea, ec) * ed_r(eb, ed_) - ed_r(ea, ed_) * ed_r(eb, ec)))
        d_c4s_h += ll ** 2 * (-2 * kab ** 2) * (S1 / scd + S1 / sab)
    require_sp_zero(d_c4s_h - R(1931510784, 177497), "d_c4s_h")
    # Check ps_q frequencies: |wy_t| = 53/64 < 1, Q_23 != 0
    q24_q = [kps4[1] * ps_q[3][m] - kps4[3] * ps_q[1][m] for m in range(2)]
    wy_t_q = td_r(q24_q, q24_q) / (2 * kps4[1] * kps4[3] * (kps4[1] + kps4[3]))
    q23_q = [kps4[1] * ps_q[2][m] - kps4[2] * ps_q[1][m] for m in range(2)]
    require(wy_t_q == R(53, 64) and td_r(q23_q, q23_q) > 0, "ps_q wy_t and Q23")
    q14_q = [kps4[0] * ps_q[3][m] - kps4[3] * ps_q[0][m] for m in range(2)]
    wy_u_q = td_r(q14_q, q14_q) / (2 * kps4[0] * kps4[3] * (kps4[0] + kps4[3]))
    require(wy_u_q == R(13, 192), "ps_q wy_u")
    # Verify Q_23 = (k_2 Q_13 - k_3 Q_24) / k_13
    q13_q = [kps4[0] * ps_q[2][m] - kps4[2] * ps_q[0][m] for m in range(2)]
    for m in range(2):
        require_sp_zero(q23_q[m] - (kps4[1] * q13_q[m] - kps4[2] * q24_q[m]) / (kps4[0] + kps4[2]), f"Q23 id {m}")
    # Verify A_log t-channel and u-channel coefficients and c_2=0, c_tr=2 O(eps^4) theta(x)theta(y)
    lt, lu = R(92), R(26)
    k_pos = sp.Symbol("k_pos", positive=True)
    require_sp_zero(sp.expand((-I / (2 * k_pos)) * (4 * I * (-k_pos)) * (2 * I * (-k_pos)) * (-S1) + 4 * I * k_pos), "A_log flip sign")
    require_sp_zero(sp.expand((-I / (2 * k_pos)) * (-2 * (-k_pos) ** 2) * (-S1) + I * k_pos), "A_log c4s sign")
    require(-4 * I * 1 * lt ** 2 == -33856 * I and -I * 1 * lt ** 2 == -8464 * I, "A_log t")
    require(-4 * I * 2 * lu ** 2 == -5408 * I and -I * 2 * lu ** 2 == -1352 * I, "A_log u")
    require(1 * lt ** 2 - 2 * (2 * lu ** 2) == 5760, "A_log triangle margin")
    sxs, sys_, thx, thy, kabs, c4ss = sp.symbols("Sx Sy thx thy kab c4ss")
    kcds = -kabs
    sx_, sy_ = sxs + I * kabs * thx, sys_ + I * kcds * thy
    xx_d = sp.expand((sx_ - 2 * I * kabs * thx) * (sy_ - 2 * I * kcds * thy) - sxs * sys_)
    ss_d = sp.expand(sx_ * sy_ + 4 * c4ss * (I * kabs) * (I * kcds) * thx * thy - sxs * sys_)
    require_sp_zero(sp.expand(xx_d - (I * sxs * kabs * thy - I * sys_ * kabs * thx + kabs ** 2 * thx * thy)), "c_2=0 XX_diff")
    require_sp_zero(sp.expand(ss_d - (-I * sxs * kabs * thy + I * sys_ * kabs * thx + (1 + 4 * c4ss) * kabs ** 2 * thx * thy)), "c_2=0 SS_diff")
    cxx_t = 8 * kps4[0] * kps4[2] * kps4[1] * kps4[3] * 16 / (kps4[0] + kps4[2]) ** 2
    css_t = 2 * lt ** 2 * (kps4[0] + kps4[2]) ** 2
    cxx_u = 8 * kps4[0] * kps4[3] * kps4[1] * kps4[2] * 16 / (kps4[0] + kps4[3]) ** 2
    css_u = 2 * lu ** 2 * (kps4[0] + kps4[3]) ** 2
    require(cxx_t == 15360 and css_t == 16928 and cxx_u == 3840 and css_u == 5408, "c_XX, c_SS")

    print(f"  ps_h (qm={qm_h}): D_odd={d_odd_h}, M1_odd={m1_odd}")
    print(f"  ps_h +++- O(eps): M1={m1_pppm}, d(Delta)/dc_s={cs_slope_pppm}, Heis(c_D=0)={heis_real}")
    print(f"  ps_bh (qm={qm_bh}) +++- O(eps): M1={m1_pppm_b}, d(Delta)/dc_s={cs_slope_b}")
    print(f"  ps_h +++- p_Om coeff={dp_h}; --++ c_4s coeff={d_c4s_h}")
    print(f"  c_2=0, c_tr=2 O(eps^4) th_x*th_y: t=(c_XX={cxx_t}, c_SS={css_t}), u=(c_XX={cxx_u}, c_SS={css_u})")
    print("  PASS: vacuum ODE, Fresnel/G_F 1/r, w-IBP/Fubini, 9-reg O(1)/O(eps)/O(b), 4 residues, rot90, all variants")


def main() -> int:
    section1_replacement_and_3pt()
    section2_ym_reduction_and_checks()
    section3_lc_eh_identity()
    section4_all_d_proof()
    section5_gauge_crosschecks()
    section6_covariant_goldberg()
    section7_wick_and_brinkmann()
    section8_sdpw()
    section9_real_lorentzian()
    print(f"ALL CHECKS PASSED ({CHECKS} exact checks).")
    return 0


if __name__ == "__main__":
    sys.exit(main())
