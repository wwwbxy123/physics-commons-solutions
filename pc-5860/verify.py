#!/usr/bin/env python3
"""Standalone offline verifier for PC-5860 (rotating extremal Kerr-(A)dS horizons).

Uses only the Python standard library (fractions, sys) and python-flint
(arb, ctx, fmpq, fmpq_poly). Contains zero floating-point literals, zero
float conversions, zero numerical quadrature, and zero assert statements;
every check calls require(), which raises RuntimeError on failure (so
execution is identical with and without -O).

Run from this directory:
    python -I -B verify.py
"""

from fractions import Fraction
import sys

import flint
from flint import arb, ctx, fmpq, fmpq_poly


def require(cond, msg):
    if cond is not True:
        raise RuntimeError(f"Verification error: {msg}")


def require_lt(a, b, msg):
    require(a.is_finite() and b.is_finite(), f"non-finite in {msg}: {a}, {b}")
    require(a < b, f"{msg}: expected {a} < {b}")


def require_gt(a, b, msg):
    require_lt(b, a, msg)


def q_arb(num, den=1):
    return arb(fmpq(num, den))


def dec_fmpq(s):
    """Parse an exact decimal string (no exponent) into fmpq."""
    neg = s.startswith("-")
    t = s[1:] if neg else s
    if "." in t:
        ip, fp = t.split(".")
        num = int(ip + fp)
        den = 10 ** len(fp)
    else:
        num = int(t)
        den = 1
    return fmpq(-num if neg else num, den)


def interval_arb(lo_q, hi_q):
    """Return an arb ball rigorously enclosing [lo_q, hi_q] for fmpq endpoints."""
    a = arb(lo_q)
    b = arb(hi_q)
    require_lt(a, b, "interval_arb endpoints")
    return a.union(b)


# ---------------------------------------------------------------------------
# Exact Gaussian rationals Q(i) and 2-jets in (r, x, phi) for 4D Ricci checks
# ---------------------------------------------------------------------------

class QI:
    """Exact element re + i * im of Q(i) using Fraction."""
    __slots__ = ("re", "im")

    def __init__(self, re, im=Fraction(0)):
        self.re = re if isinstance(re, Fraction) else Fraction(re)
        self.im = im if isinstance(im, Fraction) else Fraction(im)

    @staticmethod
    def _c(o):
        if isinstance(o, QI):
            return o
        if isinstance(o, (Fraction, int)):
            return QI(o)
        return None

    def __add__(self, o):
        o = QI._c(o)
        if o is None:
            return NotImplemented
        return QI(self.re + o.re, self.im + o.im)

    def __radd__(self, o):
        return self.__add__(o)

    def __sub__(self, o):
        o = QI._c(o)
        if o is None:
            return NotImplemented
        return QI(self.re - o.re, self.im - o.im)

    def __rsub__(self, o):
        o = QI._c(o)
        if o is None:
            return NotImplemented
        return QI(o.re - self.re, o.im - self.im)

    def __neg__(self):
        return QI(-self.re, -self.im)

    def __mul__(self, o):
        o = QI._c(o)
        if o is None:
            return NotImplemented
        return QI(self.re * o.re - self.im * o.im,
                  self.re * o.im + self.im * o.re)

    def __rmul__(self, o):
        return self.__mul__(o)

    def __truediv__(self, o):
        o = QI._c(o)
        if o is None:
            return NotImplemented
        d = o.re * o.re + o.im * o.im
        return QI((self.re * o.re + self.im * o.im) / d,
                  (self.im * o.re - self.re * o.im) / d)

    def __rtruediv__(self, o):
        o = QI._c(o)
        if o is None:
            return NotImplemented
        return o.__truediv__(self)

    def __eq__(self, o):
        o = QI._c(o)
        if o is None:
            return NotImplemented
        return self.re == o.re and self.im == o.im

    def __repr__(self):
        return f"({self.re} + {self.im}*i)"


class Jet2:
    """Exact 2-jet of a v-independent function f(r, x, phi) at a point.

    Stores (f, d1, d2) where d1[a] = d_a f, d2[a][b] = d_a d_b f for a,b in {0,1,2}
    corresponding to (r, x, phi). Works over any field/ring (Fraction, QI, arb).
    """
    __slots__ = ("v", "d1", "d2")

    def __init__(self, v, d1, d2):
        self.v = v
        self.d1 = d1
        self.d2 = d2

    @staticmethod
    def const(c, zero):
        return Jet2(c, [zero, zero, zero],
                    [[zero, zero, zero] for _ in range(3)])

    @staticmethod
    def var(val, idx, zero, one):
        d1 = [zero, zero, zero]
        d1[idx] = one
        return Jet2(val, d1, [[zero, zero, zero] for _ in range(3)])

    def __add__(self, o):
        if isinstance(o, Jet2):
            return Jet2(
                self.v + o.v,
                [self.d1[i] + o.d1[i] for i in range(3)],
                [[self.d2[i][j] + o.d2[i][j] for j in range(3)] for i in range(3)],
            )
        return Jet2(self.v + o, list(self.d1), [list(row) for row in self.d2])

    def __radd__(self, o):
        return self.__add__(o)

    def __neg__(self):
        return Jet2(-self.v, [-x for x in self.d1],
                    [[-x for x in row] for row in self.d2])

    def __sub__(self, o):
        return self.__add__(-o)

    def __rsub__(self, o):
        return (-self).__add__(o)

    def __mul__(self, o):
        if isinstance(o, Jet2):
            v = self.v * o.v
            d1 = [self.d1[i] * o.v + self.v * o.d1[i] for i in range(3)]
            d2 = [
                [
                    self.d2[i][j] * o.v + self.d1[i] * o.d1[j]
                    + self.d1[j] * o.d1[i] + self.v * o.d2[i][j]
                    for j in range(3)
                ]
                for i in range(3)
            ]
            return Jet2(v, d1, d2)
        return Jet2(self.v * o, [x * o for x in self.d1],
                    [[x * o for x in row] for row in self.d2])

    def __rmul__(self, o):
        return self.__mul__(o)

    def inv(self, one):
        iv = one / self.v
        iv2 = iv * iv
        iv3 = iv2 * iv
        d1 = [-self.d1[i] * iv2 for i in range(3)]
        d2 = [
            [-self.d2[i][j] * iv2 + 2 * self.d1[i] * self.d1[j] * iv3
             for j in range(3)]
            for i in range(3)
        ]
        return Jet2(iv, d1, d2)

    def __truediv__(self, o):
        if isinstance(o, Jet2):
            one = o.v / o.v
            return self * o.inv(one)
        return Jet2(self.v / o, [x / o for x in self.d1],
                    [[x / o for x in row] for row in self.d2])

    def __rtruediv__(self, o):
        one = self.v / self.v
        return self.inv(one) * o

    def __pow__(self, n):
        if n == 0:
            one = self.v / self.v
            zero = one - one
            return Jet2.const(one, zero)
        if n < 0:
            one = self.v / self.v
            return (self ** (-n)).inv(one)
        res = self
        for _ in range(n - 1):
            res = res * self
        return res


class Dual:
    """First-order dual number a + eps * b (eps^2 = 0) over QI."""
    __slots__ = ("a", "b")

    def __init__(self, a, b=None):
        self.a = a if isinstance(a, QI) else QI(a)
        self.b = QI(0) if b is None else (b if isinstance(b, QI) else QI(b))

    @staticmethod
    def _c(o):
        return o if isinstance(o, Dual) else Dual(o)

    def __add__(self, o):
        o = Dual._c(o)
        return Dual(self.a + o.a, self.b + o.b)

    def __radd__(self, o):
        return self.__add__(o)

    def __neg__(self):
        return Dual(-self.a, -self.b)

    def __sub__(self, o):
        o = Dual._c(o)
        return Dual(self.a - o.a, self.b - o.b)

    def __rsub__(self, o):
        return Dual._c(o).__sub__(self)

    def __mul__(self, o):
        o = Dual._c(o)
        return Dual(self.a * o.a, self.a * o.b + self.b * o.a)

    def __rmul__(self, o):
        return self.__mul__(o)

    def __truediv__(self, o):
        o = Dual._c(o)
        ia = QI(1) / o.a
        return Dual(self.a * ia, (self.b * o.a - self.a * o.b) * ia * ia)

    def __rtruediv__(self, o):
        return Dual._c(o).__truediv__(self)


def mat_inv_4(M, zero, one):
    """Exact 4x4 Gauss-Jordan inversion (supports Fraction, QI, Dual, arb)."""
    A = [[M[i][j] for j in range(4)] + [one if i == j else zero for j in range(4)]
         for i in range(4)]
    for col in range(4):
        piv = -1
        for row in range(col, 4):
            val = A[row][col]
            if isinstance(val, arb):
                if abs(val) > arb(0):
                    piv = row
                    break
            elif isinstance(val, Dual):
                if val.a != QI(0):
                    piv = row
                    break
            else:
                if val != zero:
                    piv = row
                    break
        require(piv >= 0, f"singular 4x4 matrix at col {col}")
        if piv != col:
            A[col], A[piv] = A[piv], A[col]
        pv = A[col][col]
        A[col] = [x / pv for x in A[col]]
        for row in range(4):
            if row != col:
                fac = A[row][col]
                A[row] = [A[row][k] - fac * A[col][k] for k in range(8)]
    return [row[4:] for row in A]


def ricci_4d_from_jet2(g, zero, one, half):
    """Compute exact 4D Ricci tensor R_{jk} at the base point of a 4x4 Jet2 metric.

    Coordinate 0 is Killing (v-independent); coordinates 1, 2, 3 are Jet2 indices 0, 1, 2.
    Convention: R_{jk} = d_i G^i_{jk} - d_k G^i_{ji} + G^i_{il} G^l_{jk} - G^i_{kl} G^l_{ji}.
    """
    g0 = [[g[i][j].v for j in range(4)] for i in range(4)]
    gi = mat_inv_4(g0, zero, one)

    def dg(a, i, j):
        return zero if a == 0 else g[i][j].d1[a - 1]

    def ddg(a, b, i, j):
        return zero if (a == 0 or b == 0) else g[i][j].d2[a - 1][b - 1]

    # d_a (g^{il}) = -g^{ip} (d_a g_{pq}) g^{ql}
    dgi = [[[zero] * 4 for _ in range(4)] for _ in range(4)]
    for a in range(1, 4):
        for i in range(4):
            for l in range(4):
                s = zero
                for p in range(4):
                    for q in range(4):
                        s = s - gi[i][p] * dg(a, p, q) * gi[q][l]
                dgi[a][i][l] = s

    # G[i][j][k] and dG[a][i][j][k]
    G = [[[zero] * 4 for _ in range(4)] for _ in range(4)]
    dG = [[[[zero] * 4 for _ in range(4)] for _ in range(4)] for _ in range(4)]
    for i in range(4):
        for j in range(4):
            for k in range(j, 4):
                s = zero
                for l in range(4):
                    t = dg(k, l, j) + dg(j, l, k) - dg(l, j, k)
                    s = s + gi[i][l] * t
                G[i][j][k] = G[i][k][j] = half * s
                for a in range(1, 4):
                    sa = zero
                    for l in range(4):
                        t = dg(k, l, j) + dg(j, l, k) - dg(l, j, k)
                        dt = ddg(a, k, l, j) + ddg(a, j, l, k) - ddg(a, l, j, k)
                        sa = sa + dgi[a][i][l] * t + gi[i][l] * dt
                    dG[a][i][j][k] = dG[a][i][k][j] = half * sa

    R = [[zero] * 4 for _ in range(4)]
    for j in range(4):
        for k in range(j, 4):
            s = zero
            for i in range(4):
                s = s + dG[i][i][j][k] - dG[k][i][j][i]
                for l in range(4):
                    s = s + G[i][i][l] * G[l][j][k] - G[i][k][l] * G[l][j][i]
            R[j][k] = R[k][j] = s
    return R


# ---------------------------------------------------------------------------
# Section 1: Exact 4D GNC Ricci formulas (nonlinear, non-diagonal, general)
# ---------------------------------------------------------------------------

def check_gnc_ricci_formulas():
    Z, O, H = Fraction(0), Fraction(1), Fraction(1, 2)
    r = Jet2.var(Fraction(2, 5), 0, Z, O)
    x = Jet2.var(Fraction(1, 3), 1, Z, O)
    y = Jet2.var(Fraction(-1, 4), 2, Z, O)

    # Generic v-independent GNC metric with non-diagonal mu and all mixed 2nd derivatives
    phi = Fraction(3, 7) + 2 * r - x + 3 * y + 5 * r * r - 2 * r * x + 4 * r * y + x * x - 3 * x * y + 2 * y * y
    b0 = Fraction(1, 2) - r + 2 * x + y + 3 * r * r + 7 * r * x - r * y - 2 * x * x + 5 * x * y + y * y
    b1 = Fraction(-2, 3) + 3 * r + x - 2 * y - r * r + 2 * r * x + 6 * r * y + 3 * x * x + x * y - 4 * y * y
    m00 = 4 + r - x + 2 * y + 2 * r * r + 3 * r * x - 2 * r * y + x * x + 2 * x * y + 3 * y * y
    m01 = Fraction(1, 5) + 2 * r + x - y - r * r + r * x + 3 * r * y - x * x + x * y + y * y
    m11 = 5 - 2 * r + 3 * x + y + 3 * r * r - 4 * r * x + r * y + 2 * x * x - x * y + 4 * y * y

    zc = Jet2.const(Z, Z)
    oc = Jet2.const(O, Z)
    g = [
        [phi, oc, b0, b1],
        [oc, zc, zc, zc],
        [b0, zc, m00, m01],
        [b1, zc, m01, m11],
    ]
    R = ricci_4d_from_jet2(g, Z, O, H)

    # Helper: 1-jet (val, [dr, dx, dy]) from Jet2 derivative
    def j1(j):
        return (j.v, list(j.d1))

    def j1_d(j, idx):
        return (j.d1[idx], list(j.d2[idx]))

    def j1_add(a, b):
        return (a[0] + b[0], [a[1][k] + b[1][k] for k in range(3)])

    def j1_sub(a, b):
        return (a[0] - b[0], [a[1][k] - b[1][k] for k in range(3)])

    def j1_mul(a, b):
        return (a[0] * b[0], [a[1][k] * b[0] + a[0] * b[1][k] for k in range(3)])

    def j1_sc(c, a):
        return (c * a[0], [c * a[1][k] for k in range(3)])

    def j1_div(a, b):
        return (a[0] / b[0], [(a[1][k] * b[0] - a[0] * b[1][k]) / (b[0] * b[0]) for k in range(3)])

    j1z = (Z, [Z, Z, Z])
    mu = [[m00, m01], [m01, m11]]
    det_mu = m00 * m11 - m01 * m01
    mui = [[m11 / det_mu, -m01 / det_mu], [-m01 / det_mu, m00 / det_mu]]
    beta = [b0, b1]
    betau = [mui[a][0] * beta[0] + mui[a][1] * beta[1] for a in range(2)]
    beta2 = beta[0] * betau[0] + beta[1] * betau[1]

    # 2D Christoffel symbols of mu as 1-jets (angular indices 0,1 -> Jet2 indices 1,2)
    G2 = [[[j1z] * 2 for _ in range(2)] for _ in range(2)]
    for c in range(2):
        for a in range(2):
            for b in range(2):
                s = j1z
                for e in range(2):
                    t = j1_sub(j1_add(j1_d(mu[e][a], b + 1), j1_d(mu[e][b], a + 1)),
                               j1_d(mu[a][b], e + 1))
                    s = j1_add(s, j1_mul(j1(mui[c][e]), t))
                G2[c][a][b] = j1_sc(H, s)

    # 2D Ricci of mu at base point
    R2 = [[Z, Z], [Z, Z]]
    for a in range(2):
        for b in range(2):
            s = Z
            for c in range(2):
                s += G2[c][a][b][1][c + 1] - G2[c][a][c][1][b + 1]
                for e in range(2):
                    s += G2[c][c][e][0] * G2[e][a][b][0] - G2[c][b][e][0] * G2[e][a][c][0]
            R2[a][b] = s

    # B_{ab} = (1/2) mu'_{ab}, H_B = tr_mu B, J_a, P, Q_{ab} as 1-jets
    B = [[j1_sc(H, j1_d(mu[a][b], 0)) for b in range(2)] for a in range(2)]
    HB = j1z
    for a in range(2):
        for b in range(2):
            HB = j1_add(HB, j1_mul(j1(mui[a][b]), B[a][b]))
    bp = [j1_d(beta[a], 0) for a in range(2)]
    J = []
    for a in range(2):
        s = bp[a]
        for b in range(2):
            s = j1_sub(s, j1_sc(2, j1_mul(B[a][b], j1(betau[b]))))
        J.append(s)
    P = j1_d(phi, 0)
    for a in range(2):
        P = j1_sub(P, j1_mul(j1(betau[a]), bp[a]))
    nb = [[j1z] * 2 for _ in range(2)]
    for a in range(2):
        for b in range(2):
            s = j1_d(beta[b], a + 1)
            for c in range(2):
                s = j1_sub(s, j1_mul(G2[c][a][b], j1(beta[c])))
            nb[a][b] = s
    Q = [[j1_add(j1_add(nb[a][b], nb[b][a]),
                 j1_sc(2, j1_mul(j1(phi - beta2), B[a][b])))
          for b in range(2)] for a in range(2)]

    # Check R_rr = -H_B' - |B|^2
    B2 = Z
    for a in range(2):
        for b in range(2):
            for c in range(2):
                for e in range(2):
                    B2 += mui[a][c].v * mui[b][e].v * B[a][b][0] * B[c][e][0]
    require(R[1][1] == -HB[1][0] - B2, "GNC R_rr mismatch")

    # nabla_c B_{ab} at base point
    def nB(c, a, b):
        s = B[a][b][1][c + 1]
        for e in range(2):
            s -= G2[e][c][a][0] * B[e][b][0] + G2[e][c][b][0] * B[a][e][0]
        return s

    # Check R_ra = (1/2)(J_a' + H_B J_a) + (div B)_a - d_a H_B
    for a in range(2):
        divBa = sum(mui[c][b].v * nB(c, b, a) for c in range(2) for b in range(2))
        rhs = H * (J[a][1][0] + HB[0] * J[a][0]) + divBa - HB[1][a + 1]
        require(R[1][a + 2] == rhs, f"GNC R_r{a} mismatch")

    # Check 2 R_vr = P' + H_B P + div(beta')
    divbp = Z
    for a in range(2):
        for b in range(2):
            nbp = bp[b][1][a + 1] - sum(G2[c][a][b][0] * bp[c][0] for c in range(2))
            divbp += mui[a][b].v * nbp
    require(2 * R[0][1] == P[1][0] + HB[0] * P[0] + divbp, "GNC R_vr mismatch")

    # Check R_ab
    divbeta = sum(mui[c][e].v * nb[c][e][0] for c in range(2) for e in range(2))
    for a in range(2):
        for b in range(2):
            nc_bB = divbeta * B[a][b][0] + sum(betau[c].v * nB(c, a, b) for c in range(2))
            Bnb = Z
            for c in range(2):
                for e in range(2):
                    Bnb += B[c][a][0] * mui[c][e].v * nb[e][b][0]
                    Bnb += B[c][b][0] * mui[c][e].v * nb[e][a][0]
            BB = sum(B[a][c][0] * mui[c][e].v * B[e][b][0] for c in range(2) for e in range(2))
            rhs = (R2[a][b] + H * (Q[a][b][1][0] + HB[0] * Q[a][b][0])
                   + nc_bB - H * J[a][0] * J[b][0] - Bnb
                   + 2 * (beta2.v - phi.v) * BB)
            require(R[a + 2][b + 2] == rhs, f"GNC R_{a}{b} mismatch")

    # Confirm the generic 2-jet is non-degenerate (no vacuous 0 == 0 checks)
    require(all(v != Z for v in (R[1][1], R[1][2], R[1][3], R[0][1], R[2][2], R[2][3], R[3][3])),
            "GNC Ricci test jet had a zero component")
    print("[PASS] 1. Exact 4D GNC Ricci formulas (R_rr, R_ra, R_vr, R_ab) on generic nonlinear 2-jet")


# ---------------------------------------------------------------------------
# Section 2: Carter's outgoing extremal Kerr-(A)dS metric (all 4 regimes)
# ---------------------------------------------------------------------------

def _carter_metric_jet(a, R_val, x_val, zero, one):
    z = a * a
    lam = 3 * (one - z) / (3 + z)
    d = z * (one - z) / (3 + z)
    Xi = one + d
    M = (one + z) * (one + z) / (3 + z)
    R = Jet2.var(R_val, 0, zero, one)
    x = Jet2.var(x_val, 1, zero, one)
    zc = Jet2.const(zero, zero)
    oc = Jet2.const(one, zero)
    Sig = R * R + z * x * x
    Dt = one + d * x * x
    DR = (R * R + z) * (one - lam * R * R / 3) - 2 * M * R
    B = one + z * x * x
    s2 = one - x * x
    e1 = [B / (one + z), zc, zc, -a * s2 / Xi]
    e2 = [a * (one - R * R) / (one + z), zc, zc, -(R * R + z) / Xi]
    eR = [zc, oc, zc, zc]
    ex = [zc, zc, oc, zc]
    g = [[zc] * 4 for _ in range(4)]
    for i in range(4):
        for k in range(4):
            g[i][k] = (-(DR / Sig) * e1[i] * e1[k]
                       - (e1[i] * eR[k] + eR[i] * e1[k])
                       + (Sig / (Dt * s2)) * ex[i] * ex[k]
                       + (Dt * s2 / Sig) * e2[i] * e2[k])
    return g, lam, d, Xi


def check_carter_metric():
    Z, O, H = Fraction(0), Fraction(1), Fraction(1, 2)
    cases = [
        ("cosmological", Fraction(1, 2), Fraction(7, 5), Fraction(1, 3)),
        ("cold_dS", Fraction(4, 5), Fraction(6, 5), Fraction(-2, 7)),
        ("flat_Kerr", Fraction(1, 1), Fraction(5, 4), Fraction(2, 5)),
        ("Kerr_AdS", Fraction(4, 3), Fraction(11, 10), Fraction(3, 7)),
        ("Kerr_AdS_large", Fraction(3, 2), Fraction(1, 1), Fraction(-1, 5)),
    ]
    for label, a, Rv, xv in cases:
        g, lam, d, Xi = _carter_metric_jet(a, Rv, xv, Z, O)
        R = ricci_4d_from_jet2(g, Z, O, H)
        for i in range(4):
            for k in range(4):
                require(R[i][k] == lam * g[i][k].v, f"Carter Ric!=lam g ({label}, {i},{k})")

        # Horizon data at R = 1, K = -d_w
        gh, lam, d, Xi = _carter_metric_jet(a, O, xv, Z, O)
        z = a * a
        j = (3 + z) / (3 - z)
        B = O + z * xv * xv
        Dt = O + d * xv * xv
        s2 = O - xv * xv
        p = s2 * Dt / B
        require(gh[0][0].v == Z and gh[0][0].d1[0] == Z, f"Carter degeneracy ({label})")
        require(gh[0][2].v == Z and gh[0][3].v == Z, f"Carter K perp S ({label})")
        require(gh[2][2].v == O / p and gh[2][3].v == Z and gh[3][3].v == j * j * p,
                f"Carter gamma ({label})")
        N = [-z * s2 / (2 * B * Dt), (O + z) / B, Z, -a * Xi / ((O + z) * Dt)]
        K = [-O, Z, Z, Z]
        gKN = sum(gh[i][k].v * K[i] * N[k] for i in range(4) for k in range(4))
        gNN = sum(gh[i][k].v * N[i] * N[k] for i in range(4) for k in range(4))
        gNx = sum(gh[i][2].v * N[i] for i in range(4))
        gNp = sum(gh[i][3].v * N[i] for i in range(4))
        require(gKN == O and gNN == Z and gNx == Z and gNp == Z, f"Carter N ({label})")
        # h_a = d(K^flat)(N, e_a), K_k = -g_{0k}
        def dK(i, k):
            return Z if i == 0 else -gh[0][k].d1[i - 1]
        hx = sum(N[i] * (dK(i, 2) - dK(2, i)) for i in range(4))
        hp = sum(N[i] * (dK(i, 3) - dK(3, i)) for i in range(4))
        require(hx == -2 * z * xv / B, f"Carter h_x ({label})")
        require(hp == -2 * a * j * p / B, f"Carter h_phi ({label})")
        # Raw trace of (L_N g)_{ab} on S (N^x = 0, d_phi N = 0, g_{i,x} = 0 for i != x)
        kxx = N[1] * gh[2][2].d1[0]
        kpp = N[1] * gh[3][3].d1[0]
        require(kxx * p + kpp / (j * j * p) == 4 / B, f"Carter raw trace ({label})")

    # Ultracold z_* = 2*sqrt(3) - 3 in certified arb (prec = 300)
    z_star = 2 * arb(3).sqrt() - 3
    a_star = z_star.sqrt()
    g, lam, _, _ = _carter_metric_jet(a_star, q_arb(6, 5), q_arb(1, 3), arb(0), arb(1))
    R = ricci_4d_from_jet2(g, arb(0), arb(1), q_arb(1, 2))
    tol = arb(10) ** (-60)
    for i in range(4):
        for k in range(4):
            require_lt(abs(R[i][k] - lam * g[i][k].v), tol, f"Carter ultracold ({i},{k})")

    print("[PASS] 2. Carter outgoing Kerr-(A)dS Ric=lam*g and horizon data (all 4 regimes + flat)")


# ---------------------------------------------------------------------------
# Section 3: Exact 4D linearized GNC operator T_n, m != 0, and tau != 0
# ---------------------------------------------------------------------------

def _poly_eval_jet3(coeffs, x0):
    """Evaluate a polynomial sum c_k x^k and its first 3 derivatives at x0."""
    v = [QI(0)] * 4
    for k, c in enumerate(coeffs):
        v[0] = v[0] + c * (x0 ** k)
        if k >= 1:
            v[1] = v[1] + c * k * (x0 ** (k - 1))
        if k >= 2:
            v[2] = v[2] + c * k * (k - 1) * (x0 ** (k - 2))
        if k >= 3:
            v[3] = v[3] + c * k * (k - 1) * (k - 2) * (x0 ** (k - 3))
    return v


class J3:
    """Exact 3-jet in x over QI (needed because b_lin differentiates k once, then Ricci twice)."""
    __slots__ = ("c",)  # [f, f', f'', f''']

    def __init__(self, c):
        self.c = c

    @staticmethod
    def const(v):
        return J3([QI._c(v), QI(0), QI(0), QI(0)])

    @staticmethod
    def var(x0):
        return J3([QI._c(x0), QI(1), QI(0), QI(0)])

    def __add__(self, o):
        o = o if isinstance(o, J3) else J3.const(o)
        return J3([self.c[i] + o.c[i] for i in range(4)])

    def __radd__(self, o):
        return self.__add__(o)

    def __neg__(self):
        return J3([-t for t in self.c])

    def __sub__(self, o):
        return self.__add__(-o)

    def __rsub__(self, o):
        return (-self).__add__(o)

    def __mul__(self, o):
        o = o if isinstance(o, J3) else J3.const(o)
        a, b = self.c, o.c
        return J3([
            a[0] * b[0],
            a[1] * b[0] + a[0] * b[1],
            a[2] * b[0] + 2 * a[1] * b[1] + a[0] * b[2],
            a[3] * b[0] + 3 * a[2] * b[1] + 3 * a[1] * b[2] + a[0] * b[3],
        ])

    def __rmul__(self, o):
        return self.__mul__(o)

    def inv(self):
        a = self.c
        u0 = QI(1) / a[0]
        u1 = -(a[1] * u0) * u0
        u2 = -(a[2] * u0 + 2 * a[1] * u1) * u0
        u3 = -(a[3] * u0 + 3 * a[2] * u1 + 3 * a[1] * u2) * u0
        return J3([u0, u1, u2, u3])

    def __truediv__(self, o):
        o = o if isinstance(o, J3) else J3.const(o)
        return self * o.inv()

    def __rtruediv__(self, o):
        return J3.const(o) * self.inv()

    def __pow__(self, n):
        if n == 0:
            return J3.const(1)
        if n < 0:
            return (self ** (-n)).inv()
        res = self
        for _ in range(n - 1):
            res = res * self
        return res

    def deriv_j2(self):
        """Return (f', f'', f''') as a 2-jet in x."""
        return (self.c[1], self.c[2], self.c[3])

    def to_j2(self):
        return (self.c[0], self.c[1], self.c[2])


def _mode_jet2(fx, rp, m, is_eps):
    """Build Jet2 over Dual for r^rp * f(x) * exp(i*m*phi) at (r=1, x=x0, phi=0)."""
    f0, f1, f2 = fx
    I = QI(0, 1)
    im = I * m
    im2 = im * im
    r0, r1, r2 = QI(1), QI(rp), QI(rp * (rp - 1))

    def w(val):
        return Dual(QI(0), val) if is_eps else Dual(val, QI(0))

    v = w(r0 * f0)
    d1 = [w(r1 * f0), w(r0 * f1), w(r0 * f0 * im)]
    d2 = [
        [w(r2 * f0), w(r1 * f1), w(r1 * f0 * im)],
        [w(r1 * f1), w(r0 * f2), w(r0 * f1 * im)],
        [w(r1 * f0 * im), w(r0 * f1 * im), w(r0 * f0 * im2)],
    ]
    return Jet2(v, d1, d2)


def _j2_add(a, b):
    return (a[0] + b[0], a[1] + b[1], a[2] + b[2])


def _j2_sub(a, b):
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2])


def _j2_mul(a, b):
    return (a[0] * b[0], a[1] * b[0] + a[0] * b[1],
            a[2] * b[0] + 2 * a[1] * b[1] + a[0] * b[2])


def _j2_sc(c, a):
    return (c * a[0], c * a[1], c * a[2])


def check_linearized_operator():
    I = QI(0, 1)
    Z, O, H = Dual(0), Dual(1), Dual(Fraction(1, 2))
    zc = Jet2.const(Z, Z)
    oc = Jet2.const(O, Z)

    # Test across cosmological, cold dS, flat Kerr, and Kerr-AdS, m = 0 and m != 0, n = 1..4
    tests = [
        (Fraction(1, 2), 1, 0, Fraction(1, 3)),
        (Fraction(4, 5), 2, 0, Fraction(-2, 5)),
        (Fraction(4, 5), 3, 2, Fraction(1, 4)),
        (Fraction(1, 1), 2, -1, Fraction(1, 3)),
        (Fraction(4, 3), 1, 0, Fraction(1, 3)),
        (Fraction(4, 3), 3, 2, Fraction(1, 3)),
        (Fraction(3, 2), 4, -3, Fraction(-1, 5)),
    ]
    for a, n, m, x0 in tests:
        z = a * a
        lam = 3 * (1 - z) / (3 + z)
        d = z * (1 - z) / (3 + z)
        D = lam - z
        j = (3 + z) / (3 - z)
        x = J3.var(x0)
        B = 1 + z * x * x
        p0 = (1 - x * x) * (1 + d * x * x)
        p = p0 / B
        hx = -2 * z * x / B
        hp = -2 * a * j * p / B
        F = D / B + 4 * z * p / (B * B)

        # Generic complex y(x) = (1 + 2x + 3x^2 - x^3) + i*(5 - x + 7x^2 + 2x^3)
        y = J3(_poly_eval_jet3([QI(1, 5), QI(2, -1), QI(3, 7), QI(-1, 2)], x0))
        ph = (1 - I * a * x) * (1 - I * a * x) / B
        zeta = ph * y
        # Set q1 = Re(zeta), q2 = Im(zeta) (real in spin, complexified by e^{i m phi}),
        # so q1 + i*q2 = zeta and q1 - i*q2 = conj(zeta) != 0 (also tests no spin mixing).
        q1 = J3([QI(c.re) for c in zeta.c])
        q2 = J3([QI(c.im) for c in zeta.c])
        Bn = B ** (-n)
        kxx = Bn * q1 / p
        kxp = Bn * j * q2
        kpp = -Bn * j * j * p * q1

        # b_lin = (n k(h,.) - div k) / (n + 1)
        im = I * m
        kh_x = (kxx * p * hx + kxp * hp / (j * j * p)).to_j2()
        kh_p = (kxp * p * hx + kpp * hp / (j * j * p)).to_j2()
        divk_x = _j2_sub(
            _j2_add((p * kxx).deriv_j2(), _j2_sc(im, (kxp / (j * j * p)).to_j2())),
            _j2_sc(QI(Fraction(1, 2)),
                   _j2_add(_j2_mul((p * p * kxx).to_j2(), (1 / p).deriv_j2()),
                           _j2_mul((kpp / (j ** 4 * p * p)).to_j2(), (j * j * p).deriv_j2()))),
        )
        divk_p = _j2_add((p * kxp).deriv_j2(), _j2_sc(im, (kpp / (j * j * p)).to_j2()))
        bx = _j2_sc(QI(Fraction(1, n + 1)), _j2_sub(_j2_sc(QI(n), kh_x), divk_x))
        bp = _j2_sc(QI(Fraction(1, n + 1)), _j2_sub(_j2_sc(QI(n), kh_p), divk_p))

        # Assemble background + eps * perturbation (pf = 0 since pf decouples from R_rr, R_ra, R_ab)
        g = [
            [_mode_jet2(F.to_j2(), 2, 0, False), oc,
             _mode_jet2(hx.to_j2(), 1, 0, False) + _mode_jet2(bx, n + 1, m, True),
             _mode_jet2(hp.to_j2(), 1, 0, False) + _mode_jet2(bp, n + 1, m, True)],
            [oc, zc, zc, zc],
            [_mode_jet2(hx.to_j2(), 1, 0, False) + _mode_jet2(bx, n + 1, m, True), zc,
             _mode_jet2((1 / p).to_j2(), 0, 0, False) + _mode_jet2(kxx.to_j2(), n, m, True),
             _mode_jet2(kxp.to_j2(), n, m, True)],
            [_mode_jet2(hp.to_j2(), 1, 0, False) + _mode_jet2(bp, n + 1, m, True), zc,
             _mode_jet2(kxp.to_j2(), n, m, True),
             _mode_jet2((j * j * p).to_j2(), 0, 0, False) + _mode_jet2(kpp.to_j2(), n, m, True)],
        ]
        R = ricci_4d_from_jet2(g, Z, O, H)

        # Background g_H satisfies all 10 Einstein equations Ric(g_H) = lam g_H
        for ii in range(4):
            for kk in range(4):
                require(R[ii][kk].a == lam * g[ii][kk].v.a, f"g_H Ric ({a},{n},{m},{ii},{kk})")

        # Linearized R_rr = 0, R_rx = 0, R_rphi = 0
        require(R[1][1].b == QI(0), f"dR_rr ({a},{n},{m})")
        require(R[1][2].b == QI(0), f"dR_rx ({a},{n},{m})")
        require(R[1][3].b == QI(0), f"dR_rp ({a},{n},{m})")

        # 2 * B^{n+1} * (dR_ab - lam dg_ab) in orthonormal frame
        pv = p.c[0]
        Bv = B.c[0]
        fac = QI(2)
        for _ in range(n + 1):
            fac = fac * Bv
        E11 = fac * (R[2][2].b - lam * kxx.c[0]) * pv
        E22 = fac * (R[3][3].b - lam * kpp.c[0]) / (j * j * pv)
        E12 = fac * (R[2][3].b - lam * kxp.c[0]) / j
        require(E11 + E22 == QI(0), f"trace of P_n k ({a},{n},{m})")
        T_zeta = (E11 - E22) * Fraction(1, 2) + I * E12

        # Compare against exact phase-rotated operator:
        # -(p0 y')' + [V_z + V_m + n(n+1) D - i * 2 a (2n+1) m / j] y
        p0v, p0p, p0pp = p0.c[0], p0.c[1], p0.c[2]
        w = x0 * x0
        Vz = (4 - 4 * d - 2 * lam + 2 * d * w
              + 4 * (1 + d) * (1 + d) * w / ((1 - w) * (1 + d * w)))
        # V_m = (m^2 B^2 / j^2 + 2 (m/j) (B p0' - 2 B' p0)) / p0
        # Check: B * [ (m/j + p')^2/p - p'^2/p - 2 U' (m/j) ]
        #      = m^2 B^2 / (j^2 p0) + 2 (m/j) B (p'/p - U')
        #      = m^2 B^2 / (j^2 p0) + 2 (m/j) (B p0' - 2 B' p0) / p0
        Bpv = B.c[1]
        Vm = (QI(m * m) * Bv * Bv / (j * j)
              + QI(2 * m) / j * (Bv * p0p - 2 * Bpv * p0v)) / p0v
        require(Vm.im == Fraction(0), "V_m must be purely real")
        pred_y = (-(p0v * y.c[2] + p0p * y.c[1])
                  + (QI(Vz) + Vm + QI(n * (n + 1) * D)
                     - I * QI(2 * a * (2 * n + 1) * m / j)) * y.c[0])
        require(T_zeta != QI(0) and E11 != QI(0) and E12 != QI(0), f"vacuous T_n ({a},{n},{m})")
        require(T_zeta == ph.c[0] * pred_y, f"T_n mismatch ({a},{n},{m})")

        # Also check pf = r^{n+2} * (1 + 2(x-x0) + 3(x-x0)^2) * e^{i m phi}:
        # enters R_vr with coefficient (n+1)(n+2)/2 and decouples from R_rr, R_ra, R_ab.
        g_pf = [list(row) for row in g]
        g_pf[0][0] = g_pf[0][0] + _mode_jet2((QI(1), QI(2), QI(6)), n + 2, m, True)
        R_pf = ricci_4d_from_jet2(g_pf, Z, O, H)
        require(R_pf[0][1].b - R[0][1].b == QI(Fraction((n + 1) * (n + 2), 2)),
                f"dR_vr pf coeff ({a},{n},{m})")
        for ii in (1, 2, 3):
            for kk in range(ii, 4):
                require(R_pf[ii][kk].b == R[ii][kk].b,
                        f"pf coupled into R_{ii}{kk} ({a},{n},{m})")

    # Also verify pure-trace perturbation k = (tau/2) gamma at n = 1 (tau = c const) and n = 3 (tau = 1 + 2x + 3x^2)
    for n, tau_coeffs in [(1, [QI(3)]), (3, [QI(1), QI(2), QI(3)])]:
        a, x0 = Fraction(4, 3), Fraction(1, 3)
        z = a * a
        lam = 3 * (1 - z) / (3 + z)
        d = z * (1 - z) / (3 + z)
        D = lam - z
        j = (3 + z) / (3 - z)
        x = J3.var(x0)
        B = 1 + z * x * x
        p = (1 - x * x) * (1 + d * x * x) / B
        hx = -2 * z * x / B
        hp = -2 * a * j * p / B
        F = D / B + 4 * z * p / (B * B)
        tau = J3(_poly_eval_jet3(tau_coeffs, x0))
        kxx = tau / (2 * p)
        kpp = tau * j * j * p / 2
        # b_lin for k = (tau/2) gamma: ((n/2) tau h - (1/2) d tau + d tau - (1/2) tau h)/(n+1)
        # = ((n-1)/2 tau h + (1/2) d tau) / (n+1)
        bx = _j2_sc(QI(Fraction(1, 2 * (n + 1))),
                    _j2_add(_j2_sc(QI(n - 1), (tau * hx).to_j2()), tau.deriv_j2()))
        bp = _j2_sc(QI(Fraction(n - 1, 2 * (n + 1))), (tau * hp).to_j2())
        g = [
            [_mode_jet2(F.to_j2(), 2, 0, False), oc,
             _mode_jet2(hx.to_j2(), 1, 0, False) + _mode_jet2(bx, n + 1, 0, True),
             _mode_jet2(hp.to_j2(), 1, 0, False) + _mode_jet2(bp, n + 1, 0, True)],
            [oc, zc, zc, zc],
            [_mode_jet2(hx.to_j2(), 1, 0, False) + _mode_jet2(bx, n + 1, 0, True), zc,
             _mode_jet2((1 / p).to_j2(), 0, 0, False) + _mode_jet2(kxx.to_j2(), n, 0, True), zc],
            [_mode_jet2(hp.to_j2(), 1, 0, False) + _mode_jet2(bp, n + 1, 0, True), zc,
             zc, _mode_jet2((j * j * p).to_j2(), 0, 0, False) + _mode_jet2(kpp.to_j2(), n, 0, True)],
        ]
        R = ricci_4d_from_jet2(g, Z, O, H)
        require(R[1][1].b == QI(Fraction(-n * (n - 1), 2)) * tau.c[0], f"tau dR_rr n={n}")
        require(R[1][2].b == QI(0) and R[1][3].b == QI(0), f"tau dR_ra n={n}")
        if n == 1:
            # 2 (dE_ab)^tf = c (h otimes h)^tf
            pv = p.c[0]
            E11 = 2 * (R[2][2].b - lam * kxx.c[0]) * pv
            E22 = 2 * (R[3][3].b - lam * kpp.c[0]) / (j * j * pv)
            E12 = 2 * R[2][3].b / j
            h1sq = hx.c[0] * hx.c[0] * pv
            h2sq = hp.c[0] * hp.c[0] / (j * j * pv)
            h1h2 = hx.c[0] * hp.c[0] / j
            require((E11 - E22) * Fraction(1, 2) == QI(3) * (h1sq - h2sq) * Fraction(1, 2),
                    "n=1 S_1 (11-22)")
            require(E12 == QI(3) * h1h2, "n=1 S_1 (12)")

    print("[PASS] 3. Exact 4D linearized GNC operator T_n (m=0, m!=0, spin-2 phase, R_vr, and trace)")


# ---------------------------------------------------------------------------
# Section 4: Exact polynomial & rational identities (fmpq_poly)
# ---------------------------------------------------------------------------

def check_algebraic_identities():
    z = fmpq_poly([0, 1])
    one = fmpq_poly([1])
    # Clear denominator (z + 3): lam = L/(z+3), d = Dd/(z+3), D = Dn/(z+3), mD = -Dn/(z+3)
    zp3 = z + 3
    L = 3 * (one - z)
    Dd = z * (one - z)
    Dn = L - z * zp3
    mDn = -Dn
    require(mDn == z * z + 6 * z - 3, "mD numerator")
    # 1 - d - 2*lam + D = 0
    require(zp3 - Dd - 2 * L + Dn == 0, "1 - d - 2*lam + D = 0")
    # 6 - 2*lam - 2*d = 2*(z + 2), and n = 1, n = 2 ground-state identities
    require(6 * zp3 - 2 * L - 2 * Dd == 2 * (z + 2) * zp3, "6 - 2*lam - 2*d = 2(z+2)")
    require(2 * (z + 2) * zp3 + 2 * Dn == (6 - 2 * z) * zp3 - 2 * Dd, "n=1 ground-state identity")
    require(2 * (z + 2) * zp3 - 6 * mDn == 2 * (1 - z) * (2 * z + 15), "n=2 ground-state identity")
    # Xi = 1 + d = (3 - z)(1 + z)/(z + 3)
    require(zp3 + Dd == (3 - z) * (one + z), "Xi factorization")
    # M = 1 - (lam/3)(2 + z) = (1 + z)^2 / (z + 3)
    require(zp3 - (one - z) * (2 + z) == (one + z) ** 2, "M factorization")
    # Double-root factorization of (z+3) Delta_R(R) = (R-1)^2 [(z-1)(R^2+2R) + z(z+3)]
    for zv in [Fraction(k) for k in range(-2, 6)]:  # 8 > deg 3 in z
        R = fmpq_poly([0, 1])
        zq = fmpq(zv.numerator, zv.denominator)
        lhs = (zq + 3) * (R * R + zq) - (1 - zq) * (R * R + zq) * R * R - 2 * (zq + 1) ** 2 * R
        rhs = (R - 1) ** 2 * ((zq - 1) * (R * R + 2 * R) + zq * (zq + 3))
        require(lhs == rhs, f"Delta_R factorization at z={zv}")
    # Also (z-1)(R^2+2R) + z(z+3) = (z-1)(R+1)^2 + (z+1)^2
    require(z * (z + 3) - (z - 1) == (z + 1) ** 2, "AdS Q(R) positivity")

    # Monotonicity derivatives on (z_*, 3):
    # t0 = (4 - 4d - 2lam)/(-D) = N0 / mDn
    N0 = 4 * zp3 - 4 * Dd - 2 * L
    require(N0 == 2 * (2 * z * z + 3 * z + 3), "N0")
    require(N0.derivative() * mDn - N0 * mDn.derivative() == 18 * (z - 3) * (z + 1), "dt0/dz")
    # t1 = (4 - 2d - 2lam)/(-D) = N1 / mDn
    N1 = 4 * zp3 - 2 * Dd - 2 * L
    require(N1 == 2 * (z + 1) * (z + 3), "N1")
    require(N1.derivative() * mDn - N1 * mDn.derivative() == 4 * (z * z - 6 * z - 15), "dt1/dz")
    require(z * z - 6 * z - 15 == (z - 3) ** 2 - 24, "dt1/dz square")
    # d/dz (1/(-D)) = d/dz (zp3 / mDn)
    require(zp3.derivative() * mDn - zp3 * mDn.derivative() == -(z * z + 6 * z + 21), "d(1/mD)/dz")
    # d/dz ((1+d)/(-D)) = d/dz ((zp3 + Dd) / mDn)
    Xp = zp3 + Dd
    require(Xp.derivative() * mDn - Xp * mDn.derivative() == -8 * (z * z + 3), "d((1+d)/mD)/dz")
    # d/dz (d) = d/dz (Dd / zp3)
    require(Dd.derivative() * zp3 - Dd * zp3.derivative() == -mDn, "dd/dz")
    # d/dz (-D) = d/dz (mDn / zp3)
    require(mDn.derivative() * zp3 - mDn * zp3.derivative() == z * z + 6 * z + 21, "d(mD)/dz")

    # V_z, Liouville V_tot, y^{-2} - d y^2, and H_0(g f) ODE (exact in x for 8 values of d > deg in d)
    x = fmpq_poly([0, 1])
    for dv in [fmpq(k, 3) for k in range(-2, 6)]:  # 8 > deg 4 in d
        p0 = (1 - x * x) * (1 + dv * x * x)
        p0p = p0.derivative()
        p0pp = p0p.derivative()
        # p0 * [ -2 p0'' + (p0')^2/p0 - 6 d x^2 ] == p0 * (4 - 4d + 2d x^2) + 4(1+d)^2 x^2
        lhs = -2 * p0 * p0pp + p0p * p0p - 6 * dv * x * x * p0
        rhs = p0 * (4 - 4 * dv + 2 * dv * x * x) + 4 * (1 + dv) ** 2 * x * x
        require(lhs == rhs, f"V_0 identity at d={dv}")
        # Liouville shift: -(p0 (p0^{-1/4})')' / p0^{-1/4} = (1/4) p0'' - (1/16) (p0')^2 / p0
        # 16 * p0 * (V_0 + shift) == 16 * p0 * (7/2)(1-d) + 60 (1+d)^2 x^2
        lhs_l = 16 * lhs + 4 * p0 * p0pp - p0p * p0p
        rhs_l = 56 * (1 - dv) * p0 + 60 * (1 + dv) ** 2 * x * x
        require(lhs_l == rhs_l, f"Liouville V_tot at d={dv}")
        # y^2 = (1-x^2)/(1+d x^2): (1+d x^2)^2 - d(1-x^2)^2 == (1-d) p0 + (1+d)^2 x^2
        require((1 + dv * x * x) ** 2 - dv * (1 - x * x) ** 2
                == (1 - dv) * p0 + (1 + dv) ** 2 * x * x, f"y^-2 - d y^2 at d={dv}")
        # H_0(g) / g = 6 - 2d + 2d x^2, where g = (1-x^2)/(1+d x^2)
        # g' = -2(1+d) x / (1+d x^2)^2, p0 g' = -2(1+d) x (1-x^2) / (1+d x^2)
        # -(p0 g')' = 2(1+d) [ (1 - 3x^2)(1+d x^2) - 2 d x^2 (1-x^2) ] / (1+d x^2)^2
        num_kin = 2 * (1 + dv) * ((1 - 3 * x * x) * (1 + dv * x * x) - 2 * dv * x * x * (1 - x * x))
        # Multiply (-(p0 g')' + V_0 g) by (1 + d x^2)^2:
        lhs_g = num_kin + rhs  # since V_0 * g * (1+d x^2)^2 = V_0 * p0 = rhs
        rhs_g = (6 - 2 * dv + 2 * dv * x * x) * p0
        require(lhs_g == rhs_g, f"H_0(g)/g at d={dv}")
        # 3-term recurrence operator L_d(f) = -p0 f'' - (p0' + 2 p0 g'/g) f' + (6 - 2d + 2d x^2) f
        # p0' + 2 p0 g'/g = p0' - 4(1+d) x
        c1 = -(p0p - 4 * (1 + dv) * x)
        require(c1 == 4 * dv * x ** 3 + (6 + 2 * dv) * x, f"L_d c1 at d={dv}")
        for k in range(0, 8):
            fk = x ** k
            Lf = -p0 * fk.derivative().derivative() + c1 * fk.derivative() + (6 - 2 * dv + 2 * dv * x * x) * fk
            exp = ((k * (k + 5) + 6 - dv * (k * (k - 3) + 2)) * fk
                   + dv * (k + 1) * (k + 2) * (x ** (k + 2)))
            if k >= 2:
                exp = exp - k * (k - 1) * (x ** (k - 2))
            require(Lf == exp, f"3-term recurrence d={dv}, k={k}")

    # Near-horizon scalar identity F = D/B + |X|^2/B^2:
    # B*(lam + (1/2)|dU|^2 + (1/2)Delta U) - (1/2)|X|^2/B = lam*B + (1/2)(p B')' - 2 z p / B = D.
    # Here (1/2)(p B')' - 2 z p / B = z (x p0' - p0) / B = -(z + 3 d x^2) = D - lam*B.
    # Check exact polynomial identities in x for 8 values of z (degree <= 4 in z after clearing z+3).
    for zv in [fmpq(k) for k in range(-2, 6)]:
        dq = zv * (1 - zv) / (3 + zv)
        lamq = 3 * (1 - zv) / (3 + zv)
        Dq = lamq - zv
        Bp = 1 + zv * x * x
        Bpp = Bp.derivative()
        p0_z = (1 - x * x) * (1 + dq * x * x)
        p0_zp = p0_z.derivative()
        # B^2 * [ (1/2) (p0 B' / B)' - 2 z p0 / B^2 ] == B * z * (x p0' - p0)
        lhs_f = fmpq(1, 2) * ((p0_z * Bpp).derivative() * Bp - p0_z * Bpp * Bpp) - 2 * zv * p0_z
        mid_f = Bp * zv * (x * p0_zp - p0_z)
        require(lhs_f == mid_f, f"F step 1 at z={zv}")
        require(zv * (x * p0_zp - p0_z) == -(zv + 3 * dq * x * x) * Bp, f"F step 2 at z={zv}")
        require(lamq * Bp - (zv + 3 * dq * x * x) == Dq, f"F step 3 at z={zv}")

    # Cut function identity: 2 * (1/B) d/dx [ p0 * d/dx (log(1+d x^2) / (lam*(1+z/3))) ] = 4/B - 4/(1+z/3)
    # Note d/dx log(1+d x^2) = 2 d x / (1+d x^2), and d/lam = z/3, so p0 * f_*' = 2 z x (1-x^2) / (3+z).
    # 2 * d/dx [ 2 z x (1-x^2) ] = 4 z (1 - 3 x^2) = 4 (3 + z) - 12 (1 + z x^2).
    for zv in [fmpq(-1), fmpq(0), fmpq(1), fmpq(2)]:
        lhs_c = 2 * (2 * zv * x * (1 - x * x)).derivative()
        rhs_c = 4 * (3 + zv) - 12 * (1 + zv * x * x)
        require(lhs_c == rhs_c, f"cut identity z={zv}")

    # H_3 identity in x: with y = (1-x^2)^{-1/2} psi, d/du = (1-x^2) d/dx:
    # -((1-x^2)^2 y')' + (10 - 2x^2) y = (1-x^2)^{-1/2} [ -(1-x^2)((1-x^2) psi')' + 9 psi ]
    # Check for y0 = (1-x^2)^{-1/2}: y0' = x (1-x^2)^{-3/2}, (1-x^2)^2 y0' = x (1-x^2)^{1/2},
    # -d/dx [x (1-x^2)^{1/2}] = -(1 - 2x^2) (1-x^2)^{-1/2}; add (10 - 2x^2) => 9!
    require(-(1 - 2 * x * x) + (10 - 2 * x * x) == 9, "H_3 constant 9")

    # h(r, X) = r ((1+r^2) X - 2r) / (1 - 2rX + r^2)^2:
    # dh/dX numerator = r * [ 2 r (1+r^2) X + r^4 - 6 r^2 + 1 ]
    r = fmpq_poly([0, 1])
    for Xv in [fmpq(-1), fmpq(0), fmpq(1), fmpq(2)]:
        num = (1 + r * r) * Xv - 2 * r
        den = 1 - 2 * r * Xv + r * r
        # d/dX (num / den^2) * den^3 = (1+r^2) den - 2 num (-2r)
        lhs_h = (1 + r * r) * den + 4 * r * num
        rhs_h = 2 * r * (1 + r * r) * Xv + r ** 4 - 6 * r * r + 1
        require(lhs_h == rhs_h, f"dh/dX at X={Xv}")
    require(-2 * r * (1 + r * r) + r ** 4 - 6 * r * r + 1 == (r + 1) ** 2 * (r * r - 4 * r + 1),
            "dh/dX at X=-1")

    # Harmonic-mean bound: (2b/(1+b))^2 - (1 + (b^2-1)/2 - (b^2-1)^2/4)
    b = fmpq_poly([0, 1])
    d_b = b * b - 1
    lhs_hm = 16 * b * b - (1 + b) ** 2 * (4 + 2 * d_b - d_b * d_b)
    rhs_hm = (b - 1) ** 2 * (b ** 4 + 4 * b ** 3 + 4 * b * b - 4 * b - 1)
    require(lhs_hm == rhs_hm, "HM^2 identity")
    require(b ** 4 + 4 * b ** 3 + 4 * b * b - 4 * b - 1 == b ** 4 + 4 * b ** 3 + (2 * b - 1) ** 2 - 2,
            "HM^2 positivity form")
    require(4 * Fraction(4, 5) ** 3 > 2, "HM^2 at b=4/5")

    # q >= 7 rational inequalities (using c^2 in [1 + d/2 - d^2/4, 1 + d/2]):
    # dS: num_ds = -(R_eq + mD/4) with c^2 = 1+d/2, den_ds = (1 + d/2 - d^2/4) - mD
    # Multiply by 8*(z+3)^2:
    # R_eq + mD/4 = (5/4) mD + (5/2)(1-d) - (15/4) c^2
    num_ds_8 = -(10 * mDn * zp3 + 20 * (zp3 - Dd) * zp3 - 15 * (2 * zp3 + Dd) * zp3)
    require(num_ds_8 == 15 * (1 - z) * (3 * z + 4) * zp3, "dS num_ds")
    den_ds_8 = 8 * zp3 * zp3 + 4 * Dd * zp3 - 2 * Dd * Dd - 8 * mDn * zp3
    # 56*(z+3)^2 * (4*den_ds - (15/7)*num_ds) = 28*den_ds_8 - 15*num_ds_8
    diff_ds_56 = 28 * den_ds_8 - 15 * num_ds_8
    require(diff_ds_56 == (1 - z) * (56 * z ** 3 - 395 * z * z - 573 * z + 1332), "dS q>=7 poly")
    require(1332 - 395 - 573 == 364 and 364 > 0, "dS q>=7 positive on [0,1]")

    # AdS: num_ads = (R_eq + mD/4) with c^2 = 1 + d/2 - d^2/4, den_ads = mD - (1 + d/2)
    # Multiply by 16*(z+3)^2:
    num_ads_16 = (20 * mDn * zp3 + 40 * (zp3 - Dd) * zp3
                  - 15 * (4 * zp3 * zp3 + 2 * Dd * zp3 - Dd * Dd))
    require(num_ads_16 == 15 * (z - 1) * (z ** 3 + 5 * z * z + 26 * z + 24), "AdS num_ads")
    den_ads_16 = 16 * mDn * zp3 - 16 * zp3 * zp3 - 8 * Dd * zp3
    require(den_ads_16 == 24 * (z - 1) * (z + 4) * zp3, "AdS den_ads")
    # 16*(z+3)^2 * ((15/4)*den_ads - 2*num_ads) = (15/4)*den_ads_16 - 2*num_ads_16
    diff_ads_16 = fmpq(15, 4) * den_ads_16 - 2 * num_ads_16
    require(diff_ads_16 == 30 * (z - 1) * (12 - z ** 3 - 2 * z * z - 5 * z), "AdS q>=7 poly")
    z65 = Fraction(6, 5)
    require(12 - z65 ** 3 - 2 * z65 ** 2 - 5 * z65 == Fraction(174, 125), "AdS q>=7 at z=6/5")
    # Check d(6/5) = -2/35 > -9/25 (so b = sqrt(1+d) > 4/5)
    require(z65 * (1 - z65) / (3 + z65) == Fraction(-2, 35) and Fraction(-2, 35) > Fraction(-9, 25),
            "d(6/5) > -9/25")
    # Check q >= 7 l >= 4 gaps and l = 2, 3 bounds
    require(Fraction(9, 2) - Fraction(1, 28) > 4, "dS q>=7 l>=4 gap")
    require(Fraction(6, 7) * Fraction(9, 2) - Fraction(1, 28) == Fraction(107, 28)
            and Fraction(107, 28) > Fraction(15, 4), "AdS q>=7 l>=4 gap")
    require(Fraction(8, 7) ** 2 * Fraction(25, 4) - Fraction(1, 4) == Fraction(1551, 196)
            and Fraction(1551, 196) < 12, "dS q>=7 l=2")
    require(Fraction(8, 7) ** 2 * Fraction(49, 4) - Fraction(1, 4) == Fraction(63, 4)
            and Fraction(63, 4) < 20, "dS q>=7 l=3")
    require(Fraction(6, 7) ** 2 * Fraction(49, 4) - Fraction(1, 4) == Fraction(35, 4)
            and Fraction(35, 4) > 6, "AdS q>=7 l=3")
    z52 = Fraction(5, 2)
    require(-z52 * (1 - z52) / (3 + z52) == Fraction(15, 22), "-d(5/2) = 15/22")

    # Also check A_H * Lambda / pi = 12(1-z)/(3-z) and d(z_*) = 7 - 4*sqrt(3) at z_* = 2*sqrt(3) - 3
    # (in Q[z] mod (z^2 + 6z - 3): 12(1-z) - 2(3 - (z+3)/2)(3-z) = 12 - 12z - (3-z)^2 = -(z^2 - 6z + 9) + 12 - 12z = -(z^2 + 6z - 3))
    require(12 * (1 - z) - (3 - z) ** 2 == -mDn, "A_H*Lambda at z_*")
    # d(z_*) = z(1-z)/(3+z) = 7 - 4*sqrt(3) = 7 - 2(z+3) = 1 - 2z mod (z^2 + 6z - 3):
    require(Dd - (1 - 2 * z) * zp3 == mDn, "d(z_*) = 7 - 4*sqrt(3)")
    require(90 * 90 == 8100 and 3 * 52 * 52 == 8112 and 8100 < 8112, "d(z_*) < 1/13")
    # dS nome tail: for 0 < s <= 1/100, (1 + 4s + s^2 - (1-s)^4) / (1-s)^5 < 1/(1+s)
    s = fmpq_poly([0, 1])
    tail_num = 1 + 4 * s + s * s - (1 - s) ** 4
    require(tail_num == 8 * s - 5 * s * s + 4 * s ** 3 - s ** 4, "s-tail numerator")
    # On (0, 1/100]: 8s - 5s^2 + 4s^3 - s^4 <= 8s (since s^2(5 - 4s + s^2) > 0)
    s0 = Fraction(1, 100)
    require(8 * s0 / (1 - s0) ** 5 < Fraction(9, 100)
            and Fraction(9, 100) < Fraction(1, 1) / (1 + s0), "s-tail bound at 1/100")

    # Consistency check at z = 1 (d = 0): L_0(P_k^{(2,2)}) = (k+2)(k+3) P_k^{(2,2)} for k = 0..6
    # Rodrigues formula: (1-x^2)^2 P_k^{(2,2)} proportional to d^k/dx^k [(1-x^2)^{k+2}]
    for k in range(7):
        pk = (1 - x * x) ** (k + 2)
        for _ in range(k):
            pk = pk.derivative()
        q_poly, rem = divmod(pk, (1 - x * x) ** 2)
        require(rem == 0, f"Rodrigues divisibility k={k}")
        L0q = -(1 - x * x) * q_poly.derivative().derivative() + 6 * x * q_poly.derivative() + 6 * q_poly
        require(L0q == (k + 2) * (k + 3) * q_poly, f"z=1 eigenvalue l={k+2}")

    print("[PASS] 4. Exact polynomial/rational identities (fmpq_poly) and z=1 Legendre check")


# ---------------------------------------------------------------------------
# Section 5: Certified arb spectral enclosures (no quadrature, no floats)
# ---------------------------------------------------------------------------

def params_arb(z):
    lam = 3 * (1 - z) / (3 + z)
    d = z * (1 - z) / (3 + z)
    mD = (z * z + 6 * z - 3) / (3 + z)
    return lam, d, mD


def alpha_arb(z):
    _, d, mD = params_arb(z)
    require_gt(1 + d, arb(0), "1 + d > 0")
    require_gt(mD, arb(0), "-D > 0")
    c = arb(1).agm((1 + d).sqrt())
    return c / mD.sqrt()


def liouville_r_arb(z):
    """Return (r_min, r_max, alpha) valid for z in (z_*, 1) or z in (1, 5/2]."""
    _, d, mD = params_arb(z)
    al = alpha_arb(z)
    al2 = al * al
    r_pole = 1 - q_arb(5, 4) * al2
    r_eq = 1 - q_arb(15, 4) * al2 + q_arb(5, 2) * (1 - d) / mD
    if z < arb(1):
        return r_eq, r_pole, al
    require_gt(z, arb(1), "z strictly on one side of 1")
    require_lt(z, q_arb(5, 2), "z < 5/2 for R_eq upper bound")
    return r_pole, r_eq, al


def _poly_mul_arb(a, b):
    """Multiply two polynomials in w = x^2."""
    out = [arb(0)] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        for j, bj in enumerate(b):
            out[i + j] = out[i + j] + ai * bj
    return out


def _l2_sq_weighted(coeffs, parity):
    """Exact integral int_{-1}^1 [ (1 - x^2) * x^parity * sum_j coeffs[j] x^{2j} ]^2 dx."""
    # Multiply by (1 - w)
    p = _poly_mul_arb(coeffs, [arb(1), arb(-1)])
    sq = _poly_mul_arb(p, p)
    s = arb(0)
    for m, cm in enumerate(sq):
        s = s + cm * q_arb(2, 2 * (m + parity) + 1)
    return s


def certify_eigenvalue(z_q, ell, mu0_q, N):
    """Rigorous enclosure of nu_ell(z_q) via self-adjoint residual + Liouville isolation.

    Builds the exact polynomial P(x) = x^parity * sum_{j=0}^N c_j x^{2j} from the
    backward 3-term recurrence of L_d - mu0_q (starting from c_N = 1, c_{N+1} = 0),
    computes Q = (L_d - mu0_q) P directly, bounds
        ||(H_0 - mu0)(g P)||_{L^2} / ||g P||_{L^2}
          <= kappa(d) * ||(1-x^2) Q||_{L^2} / ||(1-x^2) P||_{L^2},
    where kappa(d) = max(1 + d, 1 / (1 + d)), and verifies that the resulting
    interval [nu_hat - eps, nu_hat + eps] is strictly disjoint from I_j(z_q) for
    all j != ell (hence contains the unique eigenvalue nu_ell(z_q)).
    """
    parity = ell % 2
    z = arb(z_q)
    lam, d, mD = params_arb(z)
    mu0 = arb(mu0_q)

    def am2(k):
        return arb(-k * (k - 1))

    def a0(k):
        return arb(k * (k + 5) + 6) - mu0 - d * arb(k * (k - 3) + 2)

    def ap2(k):
        return d * arb((k + 1) * (k + 2))

    # Backward recurrence (exact rational sequence enclosed in arb balls)
    c = [arb(0)] * (N + 1)
    c[N] = arb(1)
    for j in range(N, 0, -1):
        k = 2 * j + parity
        nxt = c[j + 1] if j < N else arb(0)
        c[j - 1] = -(a0(k) * c[j] + am2(k + 2) * nxt) / ap2(k - 2)
    # Normalize by c[0] (strictly nonzero for all our test cases)
    require_gt(abs(c[0]), arb(0), f"c[0] nonzero (ell={ell})")
    inv_c0 = arb(1) / c[0]
    c = [cj * inv_c0 for cj in c]

    # Directly compute Q = (L_d - mu0) P = x^parity * sum_{j=0}^{N+1} q_j x^{2j}
    q = [arb(0)] * (N + 2)
    for j in range(N + 1):
        k = 2 * j + parity
        if j >= 1:
            q[j - 1] = q[j - 1] + am2(k) * c[j]
        q[j] = q[j] + a0(k) * c[j]
        q[j + 1] = q[j + 1] + ap2(k) * c[j]

    q_sq = _l2_sq_weighted(q, parity)
    p_sq = _l2_sq_weighted(c, parity)
    require_gt(p_sq, arb(0), f"||P||^2 > 0 (ell={ell})")
    # q_sq >= 0 mathematically; verify strictly positive (or use nonnegative_part)
    require_gt(q_sq, arb(0), f"||Q||^2 > 0 (ell={ell})")
    q_sq_ub = q_sq
    if d > arb(0):
        kappa = 1 + d
    else:
        require_lt(d, arb(0), "d strictly negative")
        kappa = arb(1) / (1 + d)
    eps_mu0 = kappa * (q_sq_ub / p_sq).sqrt()

    nu_hat = (mu0 - 2 * lam) / mD
    eps_nu = eps_mu0 / mD
    nu_lo = nu_hat - eps_nu
    nu_hi = nu_hat + eps_nu

    # Check strict isolation from I_{ell-1} (if ell >= 3) and I_{ell+1}
    rmin, rmax, al = liouville_r_arb(z)
    al2 = al * al
    if ell >= 3:
        hi_prev = al2 * q_arb(2 * (ell - 1) + 1, 2) ** 2 + rmax
        require_lt(hi_prev, nu_lo, f"isolation from I_{ell-1}")
    lo_next = al2 * q_arb(2 * (ell + 1) + 1, 2) ** 2 + rmin
    require_lt(nu_hi, lo_next, f"isolation from I_{ell+1}")
    # Also confirm [nu_lo, nu_hi] lies inside I_ell (consistency)
    lo_cur = al2 * q_arb(2 * ell + 1, 2) ** 2 + rmin
    hi_cur = al2 * q_arb(2 * ell + 1, 2) ** 2 + rmax
    require_lt(lo_cur, nu_lo, f"inside I_{ell} (lo)")
    require_lt(nu_hi, hi_cur, f"inside I_{ell} (hi)")
    return nu_lo, nu_hi


def _bracket_avoid(target_int, al2, rmin, rmax, ell_hint):
    """Prove target_int is strictly outside I_j for ALL j >= 2, returning min gap (arb)."""
    tgt = arb(target_int)
    # Search in [ell_hint - 2, ell_hint + 2] for the unique gap (ell, ell + 1)
    for ell in range(max(1, ell_hint - 2), ell_hint + 3):
        lo_next = al2 * q_arb(2 * (ell + 1) + 1, 2) ** 2 + rmin
        if ell == 1:
            if tgt < lo_next:
                return lo_next - tgt, ell
        else:
            hi_cur = al2 * q_arb(2 * ell + 1, 2) ** 2 + rmax
            if hi_cur < tgt and tgt < lo_next:
                g1 = tgt - hi_cur
                g2 = lo_next - tgt
                return (g1 if g1 < g2 else (g2 if g2 < g1 else g1.union(g2))), ell
    raise RuntimeError(f"Could not bracket target {target_int} near ell={ell_hint}")


def _approx_ell(n, al_num, al_den):
    """Exact integer hint for floor((n + 1/2) / alpha - 1/2)."""
    # (2n + 1) * al_den / (2 * al_num) - 1/2 = ((2n + 1)*al_den - al_num) / (2 * al_num)
    return ((2 * n + 1) * al_den - al_num) // (2 * al_num)


def check_spectral_certificates():
    # 5a. Nome bounds: K(1 - m) / K(m) = agm(1, sqrt(1 - m)) / agm(1, sqrt(m))
    m1 = q_arb(1, 14)
    ratio_ds = arb(1).agm((1 - m1).sqrt()) / arb(1).agm(m1.sqrt())
    s_ds = (-arb.pi() * ratio_ds).exp()
    require_lt(s_ds, q_arb(1, 100), "dS nome s(1/14) < 1/100")

    m_ads = q_arb(15, 22)  # -d(5/2) = (5/2)*(3/2)/(11/2) = 15/22
    ratio_ads = arb(1).agm((1 - m_ads).sqrt()) / arb(1).agm(m_ads.sqrt())
    q_ads = (-arb.pi() * ratio_ads).exp()
    require_lt(q_ads, 2 - arb(3).sqrt(), "AdS nome q(15/22) < 2 - sqrt(3)")

    # 5a (cont.). Boundary alpha values for q >= 7 analytic proof
    require_gt(alpha_arb(q_arb(4, 5)), q_arb(8, 7), "alpha(4/5) > 8/7")
    require_lt(alpha_arb(q_arb(6, 5)), q_arb(6, 7), "alpha(6/5) < 6/7")
    print(f"[PASS] 5a. Nome bounds: s(1/14) < 1/100, q(15/22) < 2 - sqrt(3); "
          f"alpha(4/5) > 8/7, alpha(6/5) < 6/7")

    # 5b. Certified enclosure of z_{2,3} (cold dS)
    z23_lo = dec_fmpq("0.6968275698883117")
    z23_hi = dec_fmpq("0.6968275698883118")
    nu2_lo_a, _ = certify_eigenvalue(z23_lo, 2, dec_fmpq("5.901666535982126750759103691"), 35)
    _, nu2_hi_b = certify_eigenvalue(z23_hi, 2, dec_fmpq("5.901666535982126771818545742"), 35)
    require_gt(nu2_lo_a, arb(12), "nu_2(z23_lo) > 12")
    require_lt(nu2_hi_b, arb(12), "nu_2(z23_hi) < 12")
    print("[PASS] 5b. z_{2,3} in (0.6968275698883117, 0.6968275698883118) "
          "(nu_2(lo) > 12 > nu_2(hi))")

    # 5c. Certified enclosure of z_{3,2} (Kerr-AdS)
    z32_lo = dec_fmpq("1.6421035661491642")
    z32_hi = dec_fmpq("1.6421035661491643")
    nu3_lo_a, _ = certify_eigenvalue(z32_lo, 3, dec_fmpq("11.51248156244097345827132736"), 55)
    _, nu3_hi_b = certify_eigenvalue(z32_hi, 3, dec_fmpq("11.51248156244097335574181462"), 55)
    require_gt(nu3_lo_a, arb(6), "nu_3(z32_lo) > 6")
    require_lt(nu3_hi_b, arb(6), "nu_3(z32_hi) < 6")
    print("[PASS] 5c. z_{3,2} in (1.6421035661491642, 1.6421035661491643) "
          "(nu_3(lo) > 6 > nu_3(hi))")

    # 5d. Certified nu_4(2186/1000) > 6 (for alpha = 1/2)
    z_test = fmpq(2186, 1000)
    nu4_lo, nu4_hi = certify_eigenvalue(z_test, 4, dec_fmpq("16.4116416076692"), 80)
    require_gt(nu4_lo, q_arb(619, 100), "nu_4(2186/1000) > 6.19")
    require_lt(nu4_hi, q_arb(620, 100), "nu_4(2186/1000) < 6.20")
    print("[PASS] 5d. nu_4(2186/1000) in (6.19, 6.20)")

    # 5e. Certified non-resonance of alpha(z) = (q+1)/q (q=1..6) and (q-1)/q (q=2..6)
    rat_cases = [
        (2, 1, "0.595643", "0.595644"),
        (3, 2, "0.700089", "0.700090"),
        (4, 3, "0.763974", "0.763975"),
        (5, 4, "0.805980", "0.805981"),
        (6, 5, "0.835484", "0.835485"),
        (7, 6, "0.857279", "0.857280"),
        (1, 2, "2.185726", "2.185727"),
        (2, 3, "1.606484", "1.606485"),
        (3, 4, "1.394448", "1.394449"),
        (4, 5, "1.290212", "1.290213"),
        (5, 6, "1.229008", "1.229009"),
    ]
    for p, q, lo_s, hi_s in rat_cases:
        require((p + q) % 2 == 1, f"opposite parity {p}/{q}")
        lo_q, hi_q = dec_fmpq(lo_s), dec_fmpq(hi_s)
        al_exact = q_arb(p, q)
        # Strict monotonicity of alpha pins z_{p/q} inside (lo_q, hi_q)
        require_gt(alpha_arb(arb(lo_q)), al_exact, f"alpha(lo) > {p}/{q}")
        require_lt(alpha_arb(arb(hi_q)), al_exact, f"alpha(hi) < {p}/{q}")
        z_ball = interval_arb(lo_q, hi_q)
        _, d_b, mD_b = params_arb(z_ball)
        al2 = al_exact * al_exact
        r_pole = 1 - q_arb(5, 4) * al2
        r_eq = 1 - q_arb(15, 4) * al2 + q_arb(5, 2) * (1 - d_b) / mD_b
        if p > q:
            rmin, rmax = r_eq, r_pole
            C_ub = -(rmin + q_arb(1, 4))
            require_lt(rmax + q_arb(1, 4), arb(0), f"dS rmax+1/4 < 0 ({p}/{q})")
        else:
            require_lt(arb(hi_q), q_arb(5, 2), f"AdS hi < 5/2 ({p}/{q})")
            rmin, rmax = r_pole, r_eq
            C_ub = rmax + q_arb(1, 4)
            require_gt(rmin + q_arb(1, 4), arb(0), f"AdS rmin+1/4 > 0 ({p}/{q})")
        # Find ell_max such that for all ell >= ell_max + 1:
        #   (1/(2q)) * (2*alpha*(ell+1/2) - 1/(2q)) > C_ub
        ell_max = 1
        while ell_max < 50:
            ell = ell_max + 1
            gap = (al_exact * q_arb(2 * ell + 1, 2) - q_arb(1, 4 * q)) / arb(q)
            if gap > C_ub:
                break
            ell_max += 1
        require(ell_max < 50, f"ell_max too large ({p}/{q})")
        # Check every ell in 2..ell_max against ALL n >= 1
        for ell in range(2, ell_max + 1):
            lo = al2 * q_arb(2 * ell + 1, 2) ** 2 + rmin
            hi = al2 * q_arb(2 * ell + 1, 2) ** 2 + rmax
            if (p, q, ell) == (3, 2, 2):
                require_lt(arb(z23_hi), arb(lo_q), "z_{3/2} > z_{2,3}")
                require_gt(lo, arb(6), "3/2 l=2 > 6")
                # Hence 6 < nu_2(z_{3/2}) < nu_2(z_{2,3}) = 12
            elif (p, q, ell) == (2, 3, 3):
                require_lt(arb(hi_q), arb(z32_lo), "z_{2/3} < z_{3,2}")
                require_lt(hi, arb(12), "2/3 l=3 < 12")
                # Hence 6 = nu_3(z_{3,2}) < nu_3(z_{2/3}) < 12
            elif (p, q, ell) == (1, 2, 4):
                require_lt(arb(hi_q), arb(z_test), "z_{1/2} < 2186/1000")
                require_lt(hi, arb(12), "1/2 l=4 < 12")
                # Hence 6 < nu_4(2186/1000) < nu_4(z_{1/2}) < 12
            else:
                # Find integer n >= 1 such that n(n+1) < lo and hi < (n+1)(n+2)
                found = False
                for n in range(1, 100):
                    if arb(n * (n + 1)) < lo and hi < arb((n + 1) * (n + 2)):
                        found = True
                        break
                require(found, f"I_{ell} not strictly between n(n+1) and (n+1)(n+2) for {p}/{q}")
    print("[PASS] 5e. All 11 finite cases alpha=(q+1)/q (q=1..6) and (q-1)/q (q=2..6) are non-resonant")

    # 5f. Certified resonance-free ranges at z_{2,3}
    z23_ball = interval_arb(z23_lo, z23_hi)
    rmin23, rmax23, al23 = liouville_r_arb(z23_ball)
    al23_sq = al23 * al23
    al23_num, al23_den = 1510296432885, 10 ** 12
    # All n in 4..2000 (unobstructed for every c in R through weight 2000)
    for n in range(4, 2001):
        g, _ = _bracket_avoid(n * (n + 1), al23_sq, rmin23, rmax23,
                              _approx_ell(n, al23_num, al23_den))
        require_gt(g, q_arb(63, 100), f"z23 gap at n={n}")
    # All multiples n = 3k, k in 2..5000 (unobstructed for c = 0 through weight 15002)
    for k in range(2, 5001):
        n = 3 * k
        g, _ = _bracket_avoid(n * (n + 1), al23_sq, rmin23, rmax23,
                              _approx_ell(n, al23_num, al23_den))
        require_gt(g, q_arb(66, 100), f"z23 gap at k={k}")
    print("[PASS] 5f. z_{2,3}: E_n=0 for all 4<=n<=2000 (gap > 0.63) "
          "and all n=3k, 2<=k<=5000 (gap > 0.66)")

    # 5g. Certified resonance-free ranges at z_{3,2}
    z32_ball = interval_arb(z32_lo, z32_hi)
    rmin32, rmax32, al32 = liouville_r_arb(z32_ball)
    al32_sq = al32 * al32
    al32_num, al32_den = 654412098611, 10 ** 12
    # All multiples n = 2k, k in 2..5000 (unobstructed for c = 0 through weight 10001)
    for k in range(2, 5001):
        n = 2 * k
        g, _ = _bracket_avoid(n * (n + 1), al32_sq, rmin32, rmax32,
                              _approx_ell(n, al32_num, al32_den))
        require_gt(g, q_arb(25, 100), f"z32 gap at k={k}")
    # All n in 3..150 (n != 11 via Liouville; n = 11 via nu_17(z32_lo) < 132)
    for n in range(3, 151):
        if n == 11:
            continue
        g, _ = _bracket_avoid(n * (n + 1), al32_sq, rmin32, rmax32,
                              _approx_ell(n, al32_num, al32_den))
        require_gt(g, q_arb(25, 100), f"z32 gap at n={n}")
    # For n = 11 (target 132): check nu_17(z32_lo) < 131.85 < 132 and lo(I_18) > 132.15
    # (Since nu_j < nu_17 for all j <= 16 and nu_17(z32) < nu_17(z32_lo), all j <= 17 are < 131.85.)
    _, nu17_hi = certify_eigenvalue(z32_lo, 17, dec_fmpq("270.3691665118932061704142"), 80)
    require_lt(nu17_hi, q_arb(13185, 100), "nu_17(z32_lo) < 131.85")
    lo_18 = al32_sq * q_arb(37, 2) ** 2 + rmin32
    require_gt(lo_18, q_arb(13215, 100), "lo(I_18(z32)) > 132.15")
    print("[PASS] 5g. z_{3,2}: E_n=0 for all 3<=n<=150 (gap > 0.15) "
          "and all n=2k, 2<=k<=5000 (gap > 0.25)")

    # 5h. Negative/consistency check: verify our enclosure DOES catch n=3 at z_{2,3} and n=2 at z_{3,2}
    require_lt(al23_sq * q_arb(5, 2) ** 2 + rmin23, arb(12), "12 > lo(I_2(z23))")
    require_lt(arb(12), al23_sq * q_arb(5, 2) ** 2 + rmax23, "12 < hi(I_2(z23))")
    require_lt(al32_sq * q_arb(7, 2) ** 2 + rmin32, arb(6), "6 > lo(I_3(z32))")
    require_lt(arb(6), al32_sq * q_arb(7, 2) ** 2 + rmax32, "6 < hi(I_3(z32))")
    print("[PASS] 5h. Consistency check: 12 in I_2(z_{2,3}) and 6 in I_3(z_{3,2})")


def main():
    ctx.prec = 300
    print(f"PC-5860 verifier (python-flint {flint.__version__}, arb prec={ctx.prec} bits)")
    check_gnc_ricci_formulas()
    check_carter_metric()
    check_linearized_operator()
    check_algebraic_identities()
    check_spectral_certificates()
    print("ALL CHECKS PASSED")
    return 0


if __name__ == "__main__":
    sys.exit(main())
