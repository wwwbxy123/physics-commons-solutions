"""Standalone exact symbolic and rational verification for PC-12667.

Uses only Python's fractions.Fraction and SymPy exact arithmetic.
Every check calls require*(), raising RuntimeError on failure (no assert
statements, no floating-point or complex arithmetic, no network or file I/O).

Suites:
  1. General-D (D = n + 3 >= 5) extremal RN-(A)dS marginal shift (Theorem 1),
     all 6 time-even scalar-type EOM, Noether/Bianchi identities, field-
     redefinition invariance, literature cross-checks, and pure-F^4 negativity.
  2. 5D minimal N = 2 gauged supergravity on extremal RN-AdS_5 (Theorem 2),
     CRT/LS/BDRV action equivalence, full-bulk 1D solution, thermodynamics,
     all 22 monotone fixing schemes + S_Wald/E, F-theory/BBBW scaling,
     AdS_2 BF bounds (including vector+CS SOS), and STU vector multiplets.
  3. General-D two-derivative EMD + H model (Theorem 3), exact rank-1 Schur
     complement, marginal locus, finite-M and EFT shifts, and D = 5 check.
  4. 5D flat extremal equal-spin Myers-Perry, ell = 2 (Theorem 4a), exact
     polynomial-in-x (S2Poly) covariant 5D EOM for GB, cc, and finite-m sGB,
     10 simple roots of det M_0(gamma), Riem^3 = 0, quartic invariants, and
     ingoing Eddington-Finkelstein smoothness.
  5. 5D extremal equal-spin Myers-Perry-AdS_5, ell = 3, varsigma = 3/5
     (Theorem 4b), exact S2Poly over Q(sqrt(22)) covariant 5D GB EOM,
     Sen = Jacobson-Myers = CRT thermodynamics, and all 9 fixing schemes.
  6. One-loop D = 4, 5 QED and scalar QED (Proposition 5), Vassilevich a_4/a_6
     reduction, S^2 monopole Euler-Maclaurin + S^2 x S^2, Schwinger a_8,
     D-dimensional 3-point h-gamma-gamma Feynman integral, and D = 5 shifts.
"""
from __future__ import annotations

from fractions import Fraction
import sympy as sp

I = sp.Integer
R = sp.Rational
F = Fraction

CHECKS = 0


def _no_float(expr: object, msg: str) -> None:
    if isinstance(expr, (float, complex)):
        raise RuntimeError(f"float/complex detected in {msg}: {expr!r}")
    if isinstance(expr, sp.Basic) and expr.has(sp.Float):
        raise RuntimeError(f"sympy.Float detected in {msg}: {expr!r}")


def require(cond: object, msg: str) -> None:
    global CHECKS
    if cond is not True:
        raise RuntimeError(f"CHECK FAILED: {msg} (got {cond!r})")
    CHECKS += 1


def require_zero(expr: object, msg: str) -> None:
    _no_float(expr, msg)
    if isinstance(expr, (int, Fraction)):
        require(expr == 0, f"{msg}: {expr}")
        return
    c = sp.cancel(expr)
    _no_float(c, msg)
    if c != 0:
        c = sp.cancel(sp.expand(sp.expand_power_exp(c)))
        _no_float(c, msg)
    if c != 0:
        c = sp.cancel(sp.expand(sp.radsimp(c)))
        _no_float(c, msg)
    require(c == 0, f"{msg}: {c}")


def require_eq(lhs: object, rhs: object, msg: str) -> None:
    require_zero(lhs - rhs, msg)


def to_frac(val: object, msg: str) -> Fraction:
    _no_float(val, msg)
    if isinstance(val, Fraction):
        return val
    if isinstance(val, int) and type(val) is int:
        return F(val)
    if isinstance(val, sp.Basic):
        c = sp.cancel(val)
        _no_float(c, msg)
        if isinstance(c, sp.Integer):
            return F(int(c))
        if isinstance(c, sp.Rational):
            return F(int(c.p), int(c.q))
    raise RuntimeError(f"expected exact rational in {msg}, got {type(val)}: {val!r}")


def require_pos_rat(val: object, msg: str) -> None:
    fv = to_frac(val, msg)
    require(fv > 0, f"{msg}: {fv} <= 0")


def require_neg_rat(val: object, msg: str) -> None:
    fv = to_frac(val, msg)
    require(fv < 0, f"{msg}: {fv} >= 0")


def require_pos_poly(expr: sp.Expr, gens: list[sp.Symbol], msg: str,
                     strict_const: bool = True) -> None:
    """Verify expr is a polynomial over QQ with all coeffs >= 0 and
    (if strict_const) strictly positive constant term (else some coeff > 0)."""
    _no_float(expr, msg)
    p = sp.Poly(sp.expand(expr), *gens, domain="QQ")
    terms = p.terms()
    require(len(terms) > 0, f"{msg}: zero polynomial")
    zero_mon = (0,) * len(gens)
    has_pos = False
    const_pos = False
    for mon, cf in terms:
        fv = F(int(cf.numerator), int(cf.denominator))
        require(fv >= 0, f"{msg}: negative coeff {fv} at {mon}")
        if fv > 0:
            has_pos = True
            if mon == zero_mon:
                const_pos = True
    if strict_const:
        require(const_pos, f"{msg}: constant term not strictly positive")
    else:
        require(has_pos, f"{msg}: no positive coefficient")


def rat_limit_inf(expr: sp.Expr, var: sp.Symbol) -> sp.Expr:
    """Exact limit of a rational function as var -> +infinity via var = 1/u."""
    u_inf = sp.Dummy("u_inf")
    c = sp.cancel(expr.subs(var, I(1) / u_inf))
    num, den = sp.fraction(c)
    d0 = sp.cancel(den.subs(u_inf, I(0)))
    require(d0 != 0, f"rat_limit_inf pole for {expr}")
    return sp.cancel(num.subs(u_inf, I(0)) / d0)


def int_laurent(expr: sp.Expr, var: sp.Symbol) -> sp.Expr:
    """Exact term-by-term antiderivative of a Laurent polynomial in var (no 1/var)."""
    e = sp.expand(sp.cancel(expr))
    return sum((sp.integrate(t, var) for t in sp.Add.make_args(e)), I(0))


def exact_inv(mat: sp.Matrix, msg: str, det_method: str = "domain-ge") -> sp.Matrix:
    """Exact matrix inverse via adjugate / det (no Matrix.inv precheck)."""
    dt = sp.cancel(mat.det(method=det_method))
    _no_float(dt, f"{msg} det")
    require(dt != 0, f"{msg}: singular matrix (det = 0)")
    adj = mat.adjugate(method="berkowitz")
    inv = (adj / dt).applyfunc(sp.cancel)
    sz = mat.rows
    prod = (mat * inv - sp.eye(sz)).applyfunc(sp.cancel)
    for i in range(sz):
        for j in range(sz):
            _no_float(inv[i, j], f"{msg} inv[{i},{j}]")
            require_zero(prod[i, j], f"{msg} M*inv[{i},{j}]")
    return inv


# =========================================================================
# Exact algebraic helpers: Q(sqrt(d)), Dual numbers, and S2Poly = P(x)/(1-x^2)^k
# =========================================================================

def make_quad(disc: int):
    class Quad:
        __slots__ = ("a", "b")

        def __init__(self, a: Fraction | int, b: Fraction | int = F(0)) -> None:
            self.a = F(a)
            self.b = F(b)

        def __add__(self, o: object) -> Quad:
            q = o if isinstance(o, Quad) else Quad(o)
            return Quad(self.a + q.a, self.b + q.b)

        def __radd__(self, o: object) -> Quad:
            return self + o

        def __sub__(self, o: object) -> Quad:
            q = o if isinstance(o, Quad) else Quad(o)
            return Quad(self.a - q.a, self.b - q.b)

        def __rsub__(self, o: object) -> Quad:
            return Quad(o) - self

        def __neg__(self) -> Quad:
            return Quad(-self.a, -self.b)

        def __mul__(self, o: object) -> Quad:
            q = o if isinstance(o, Quad) else Quad(o)
            return Quad(self.a * q.a + disc * self.b * q.b,
                        self.a * q.b + self.b * q.a)

        def __rmul__(self, o: object) -> Quad:
            return self * o

        def __truediv__(self, o: object) -> Quad:
            q = o if isinstance(o, Quad) else Quad(o)
            nm = q.a * q.a - disc * q.b * q.b
            return Quad((self.a * q.a - disc * self.b * q.b) / nm,
                        (self.b * q.a - self.a * q.b) / nm)

        def __rtruediv__(self, o: object) -> Quad:
            return Quad(o) / self

        def __eq__(self, o: object) -> bool:
            q = o if isinstance(o, Quad) else Quad(o)
            return self.a == q.a and self.b == q.b

        def to_sp(self) -> sp.Expr:
            return R(self.a.numerator, self.a.denominator) + (
                R(self.b.numerator, self.b.denominator) * sp.sqrt(I(disc))
            )

    def mk(a: object, b: int | None = None) -> Quad:
        if b is None:
            return a if isinstance(a, Quad) else Quad(F(a))
        return Quad(F(a, b))

    return Quad, mk


def make_dual(base_mk):
    class Dual:
        __slots__ = ("a", "b")

        def __init__(self, a: object, b: object = None) -> None:
            if isinstance(a, Dual):
                self.a, self.b = a.a, a.b
            else:
                self.a = a
                self.b = base_mk(0) if b is None else b

        def __add__(self, o: object) -> Dual:
            d = o if isinstance(o, Dual) else Dual(base_mk(o))
            return Dual(self.a + d.a, self.b + d.b)

        def __radd__(self, o: object) -> Dual:
            return self + o

        def __sub__(self, o: object) -> Dual:
            d = o if isinstance(o, Dual) else Dual(base_mk(o))
            return Dual(self.a - d.a, self.b - d.b)

        def __rsub__(self, o: object) -> Dual:
            return Dual(base_mk(o)) - self

        def __neg__(self) -> Dual:
            return Dual(-self.a, -self.b)

        def __mul__(self, o: object) -> Dual:
            d = o if isinstance(o, Dual) else Dual(base_mk(o))
            return Dual(self.a * d.a, self.a * d.b + self.b * d.a)

        def __rmul__(self, o: object) -> Dual:
            return self * o

        def __truediv__(self, o: object) -> Dual:
            d = o if isinstance(o, Dual) else Dual(base_mk(o))
            return Dual(self.a / d.a, (self.b * d.a - self.a * d.b) / (d.a * d.a))

        def __rtruediv__(self, o: object) -> Dual:
            return Dual(base_mk(o)) / self

        def __eq__(self, o: object) -> bool:
            d = o if isinstance(o, Dual) else Dual(base_mk(o))
            return self.a == d.a and self.b == d.b

    def mk(a: object, b: int | None = None) -> Dual:
        if b is None:
            return a if isinstance(a, Dual) else Dual(base_mk(a))
        return Dual(base_mk(a, b))

    return Dual, mk


def make_s2poly(zero, one):
    """Exact ring K[x, (1 - x^2)^{-1}] with automatic cancellation of (1 - x^2).
    Elements are (coeffs_tuple, k) representing (sum c_i x^i) / (1 - x^2)^k, k >= 0.
    """
    def trim(cs: list) -> tuple:
        while cs and cs[-1] == zero:
            cs.pop()
        return tuple(cs)

    def div_s2_if_exact(cs: tuple) -> tuple | None:
        # P(x) divisible by (1 - x^2) iff P(1) == 0 and P(-1) == 0,
        # i.e. sum of even coeffs == 0 and sum of odd coeffs == 0.
        if len(cs) < 3:
            return None
        ev = zero
        od = zero
        for i, c in enumerate(cs):
            if i & 1:
                od = od + c
            else:
                ev = ev + c
        if ev != zero or od != zero:
            return None
        # P(x) = (1 - x^2) Q(x) => q_0 = c_0, q_1 = c_1, q_i = c_i + q_{i-2}
        q = [zero] * (len(cs) - 2)
        for i in range(len(cs) - 2):
            q[i] = cs[i] if i < 2 else cs[i] + q[i - 2]
        return trim(q)

    def norm(cs: list | tuple, k: int) -> tuple[tuple, int]:
        t = trim(list(cs)) if isinstance(cs, list) else cs
        if len(t) == 0:
            return ((), 0)
        while k > 0:
            q = div_s2_if_exact(t)
            if q is None:
                break
            t = q
            k -= 1
        return (t, k)

    def mul_s2_pow(cs: tuple, m: int) -> tuple:
        cur = list(cs)
        for _ in range(m):
            if len(cur) == 0:
                return ()
            nxt = [zero] * (len(cur) + 2)
            for i, c in enumerate(cur):
                nxt[i] = nxt[i] + c
                nxt[i + 2] = nxt[i + 2] - c
            cur = nxt
        return trim(cur)

    def padd(a: tuple, b: tuple) -> tuple:
        if len(a[0]) == 0:
            return b
        if len(b[0]) == 0:
            return a
        ca, ka = a
        cb, kb = b
        if ka < kb:
            ca = mul_s2_pow(ca, kb - ka)
            k = kb
        elif kb < ka:
            cb = mul_s2_pow(cb, ka - kb)
            k = ka
        else:
            k = ka
        n = max(len(ca), len(cb))
        out = [zero] * n
        for i, c in enumerate(ca):
            out[i] = c
        for i, c in enumerate(cb):
            out[i] = out[i] + c
        return norm(out, k)

    def pneg(a: tuple) -> tuple:
        return (tuple(-c for c in a[0]), a[1])

    def psub(a: tuple, b: tuple) -> tuple:
        return padd(a, pneg(b))

    def psc(s, a: tuple) -> tuple:
        if s == zero or len(a[0]) == 0:
            return ((), 0)
        return norm([s * c for c in a[0]], a[1])

    def pmul(a: tuple, b: tuple) -> tuple:
        ca, ka = a
        cb, kb = b
        if len(ca) == 0 or len(cb) == 0:
            return ((), 0)
        out = [zero] * (len(ca) + len(cb) - 1)
        for i, x in enumerate(ca):
            if x == zero:
                continue
            for j, y in enumerate(cb):
                if y != zero:
                    out[i + j] = out[i + j] + x * y
        return norm(out, ka + kb)

    def pdiv_unit(a: tuple) -> tuple:
        """Invert c * (1 - x^2)^m (the only units needed for background metrics)."""
        ca, ka = a
        m = 0
        cur = ca
        while len(cur) >= 3:
            q = div_s2_if_exact(cur)
            if q is None:
                break
            cur = q
            m += 1
        if len(cur) != 1:
            raise RuntimeError(f"S2Poly non-unit inversion: {a}")
        inv_c = one / cur[0]
        if ka >= m:
            return (mul_s2_pow((inv_c,), ka - m), 0)
        return ((inv_c,), m - ka)

    def pdx(a: tuple) -> tuple:
        ca, ka = a
        if len(ca) == 0:
            return ((), 0)
        dp = [ca[i] * i for i in range(1, len(ca))]
        if ka == 0:
            return (trim(dp), 0)
        # d/dx (P / (1-x^2)^k) = (P' (1-x^2) + 2 k x P) / (1-x^2)^{k+1}
        t1 = list(mul_s2_pow(trim(dp), 1))
        n = max(len(t1), len(ca) + 1)
        out = [zero] * n
        for i, c in enumerate(t1):
            out[i] = c
        twok = 2 * ka
        for i, c in enumerate(ca):
            out[i + 1] = out[i + 1] + c * twok
        return norm(out, ka + 1)

    def pconst(c) -> tuple:
        return ((), 0) if c == zero else ((c,), 0)

    return pconst, padd, psub, pneg, psc, pmul, pdiv_unit, pdx


def solve_linear_exact(mat: list[list], rhs: list, zero, one) -> list:
    """Exact RREF solver over any field; checks full column rank and all rows."""
    m = len(mat)
    nc = len(mat[0])
    aug = [list(mat[i]) + [rhs[i]] for i in range(m)]
    r = 0
    for c in range(nc):
        piv = None
        for i in range(r, m):
            if aug[i][c] != zero:
                piv = i
                break
        if piv is None:
            raise RuntimeError(f"singular column {c} in exact RREF")
        aug[r], aug[piv] = aug[piv], aug[r]
        inv = one / aug[r][c]
        aug[r] = [v * inv for v in aug[r]]
        for i in range(m):
            if i != r and aug[i][c] != zero:
                fac = aug[i][c]
                aug[i] = [aug[i][k] - fac * aug[r][k] for k in range(nc + 1)]
        r += 1
    for i in range(nc, m):
        if aug[i][nc] != zero:
            raise RuntimeError(f"inconsistent row {i} in exact RREF: {aug[i][nc]}")
    return [aug[i][nc] for i in range(nc)]


def rank_exact(mat: list[list], zero, one) -> int:
    m = len(mat)
    nc = len(mat[0])
    a = [list(row) for row in mat]
    r = 0
    for c in range(nc):
        piv = None
        for i in range(r, m):
            if a[i][c] != zero:
                piv = i
                break
        if piv is None:
            continue
        a[r], a[piv] = a[piv], a[r]
        inv = one / a[r][c]
        a[r] = [v * inv for v in a[r]]
        for i in range(r + 1, m):
            if a[i][c] != zero:
                fac = a[i][c]
                a[i] = [a[i][k] - fac * a[r][k] for k in range(nc)]
        r += 1
    return r


# =========================================================================
# Suite 1: General-D RN-(A)dS (Theorem 1)
# =========================================================================

def rn_6x4_general_D(n, k2, u_vec, v_vec, L2s, E2, g1, do_4d: bool,
                     return_raw: bool = False):
    """Exact bilinear pairing on AdS_2 x S^{n+1} (r_H = 1) in (t, z, theta) x S^n.
    Right mode (weight g1): (u0, u1, u2, a0) in longitudinal gauge (f_z = H_T = 0).
    Left test mode (weight g2 = -1 - g1): (v0, v1, v2, b0, v_fz, v_HT).
    """
    Z0 = I(0)
    Z = (Z0, Z0, Z0, Z0)
    g2 = -I(1) - g1
    s0, s1, ct = sp.symbols("s0 s1 ct")

    def jadd(a, b):
        return (a[0] + b[0], a[1] + b[1], a[2] + b[2], a[3] + b[3])

    def jsub(a, b):
        return (a[0] - b[0], a[1] - b[1], a[2] - b[2], a[3] - b[3])

    def jneg(a):
        return (-a[0], -a[1], -a[2], -a[3])

    def jmul(a, b):
        return (
            a[0] * b[0],
            a[0] * b[1] + a[1] * b[0],
            a[0] * b[2] + a[2] * b[0],
            a[0] * b[3] + a[1] * b[2] + a[2] * b[1] + a[3] * b[0],
        )

    def jsc(s, a):
        return (s * a[0], s * a[1], s * a[2], s * a[3])

    def jinv(a):
        i0 = I(1) / a[0]
        i02 = i0 * i0
        return (i0, -a[1] * i02, -a[2] * i02,
                -a[3] * i02 + 2 * a[1] * a[2] * i02 * i0)

    def jpow(a, p):
        x1, x2, x12 = a[1] / a[0], a[2] / a[0], a[3] / a[0]
        b0 = a[0] ** p
        return (b0, b0 * p * x1, b0 * p * x2,
                b0 * (p * x12 + p * (p - 1) * x1 * x2))

    def dth_expr(e):
        if e == 0:
            return Z0
        return (sp.diff(e, s0) * s1
                + sp.diff(e, s1) * (-k2 * s0 - n * ct * s1)
                + sp.diff(e, ct) * (-(I(1) + ct ** 2)))

    def dth(a):
        return (dth_expr(a[0]), dth_expr(a[1]), dth_expr(a[2]), dth_expr(a[3]))

    def wt(i: int) -> int:
        return 1 if i == 0 else 0

    def dz(a, w0: int):
        return (w0 * a[0], (w0 + g1) * a[1], (w0 + g2) * a[2],
                (w0 + g1 + g2) * a[3])

    u0, u1, u2, a0 = u_vec
    v0, v1, v2, b0, vfz, vht = v_vec
    Tp = k2 * s0 / (n + 1) + ct * s1
    Tth = -n * Tp

    g = [[Z] * 3 for _ in range(3)]
    g[0][0] = (-L2s, -L2s * u0 * s0, -L2s * v0 * s0, Z0)
    g[1][1] = (L2s, L2s * u1 * s0, L2s * v1 * s0, Z0)
    g[2][2] = (I(1), u2 * s0, v2 * s0 + vht * Tth, Z0)
    g[1][2] = g[2][1] = (Z0, Z0, vfz * s1, Z0)

    gi = [[Z] * 3 for _ in range(3)]
    gi[0][0] = jinv(g[0][0])
    gi[1][1] = jinv(g[1][1])
    gi[2][2] = jinv(g[2][2])
    gi[1][2] = gi[2][1] = jneg(jmul(g[1][2], jmul(gi[1][1], gi[2][2])))

    w2 = (I(1), u2 * s0, v2 * s0 + vht * Tp, Z0)
    iw2 = jinv(w2)
    LW = [
        Z,
        jsc(R(1, 2), jmul(dz(w2, 0), iw2)),
        jadd((ct, Z0, Z0, Z0), jsc(R(1, 2), jmul(dth(w2), iw2))),
    ]

    dg = {}
    for a in range(3):
        for b in range(a, 3):
            if g[a][b] != Z:
                dg[(a, b, 1)] = dg[(b, a, 1)] = dz(g[a][b], wt(a) + wt(b))
                dg[(a, b, 2)] = dg[(b, a, 2)] = dth(g[a][b])

    G = [[[Z] * 3 for _ in range(3)] for _ in range(3)]
    for a in range(3):
        for b in range(3):
            for c in range(b, 3):
                t = Z
                for d_i in range(3):
                    if gi[a][d_i] == Z:
                        continue
                    s = jsub(jadd(dg.get((d_i, c, b), Z), dg.get((d_i, b, c), Z)),
                             dg.get((b, c, d_i), Z))
                    if s != Z:
                        t = jadd(t, jmul(gi[a][d_i], s))
                if t != Z:
                    G[a][b][c] = G[a][c][b] = tuple(sp.expand(R(1, 2) * x) for x in t)

    def dG(a, b, c, d_i):
        v = G[a][b][c]
        if v == Z:
            return Z
        if d_i == 1:
            return dz(v, -wt(a) + wt(b) + wt(c))
        if d_i == 2:
            return dth(v)
        return Z

    def R3(a, b, c, d_i):
        val = Z
        for e in range(3):
            if g[a][e] == Z:
                continue
            ru = jsub(dG(e, b, d_i, c), dG(e, b, c, d_i))
            for f_i in range(3):
                if G[e][c][f_i] != Z and G[f_i][b][d_i] != Z:
                    ru = jadd(ru, jmul(G[e][c][f_i], G[f_i][b][d_i]))
                if G[e][d_i][f_i] != Z and G[f_i][b][c] != Z:
                    ru = jsub(ru, jmul(G[e][d_i][f_i], G[f_i][b][c]))
            val = jadd(val, jmul(g[a][e], ru))
        return tuple(sp.expand(x) for x in val)

    bivs = [(0, 1), (0, 2), (1, 2)]
    Rb = [[Z] * 3 for _ in range(3)]
    for i, (a, b) in enumerate(bivs):
        for j in range(i, 3):
            c, d_i = bivs[j]
            if (a == 0) != (c == 0):
                continue
            Rb[i][j] = Rb[j][i] = R3(a, b, c, d_i)

    def getR(a, b, c, d_i):
        if a == b or c == d_i:
            return Z
        sg = 1
        if a > b:
            a, b, sg = b, a, -sg
        if c > d_i:
            c, d_i, sg = d_i, c, -sg
        return jsc(sg, Rb[bivs.index((a, b))][bivs.index((c, d_i))])

    M = [[Z] * 3 for _ in range(3)]
    for a in range(3):
        for b in range(a, 3):
            if (a == 0) != (b == 0):
                continue
            dl = Z if a == 0 else (dz(LW[b], 0) if a == 1 else dth(LW[b]))
            t = jadd(dl, jmul(LW[a], LW[b]))
            for c in (1, 2):
                if G[c][a][b] != Z:
                    t = jsub(t, jmul(G[c][a][b], LW[c]))
            M[a][b] = M[b][a] = tuple(sp.expand(-x) for x in t)

    gLL = Z
    for a in (1, 2):
        for b in (1, 2):
            if gi[a][b] != Z:
                gLL = jadd(gLL, jmul(gi[a][b], jmul(LW[a], LW[b])))
    K = tuple(sp.expand(x) for x in jsub(jsc(I(1) + ct ** 2, iw2), gLL))

    Ric = [[Z] * 3 for _ in range(3)]
    for a in range(3):
        for b in range(a, 3):
            if (a == 0) != (b == 0):
                continue
            t = jsc(n, M[a][b])
            for c in range(3):
                for d_i in range(3):
                    if gi[c][d_i] != Z:
                        rv = getR(c, a, d_i, b)
                        if rv != Z:
                            t = jadd(t, jmul(gi[c][d_i], rv))
            Ric[a][b] = Ric[b][a] = tuple(sp.expand(x) for x in t)

    trM = Z
    for a in range(3):
        for b in range(3):
            if gi[a][b] != Z and M[a][b] != Z:
                trM = jadd(trM, jmul(gi[a][b], M[a][b]))
    Rp = tuple(sp.expand(x) for x in jadd(trM, jsc(n - 1, K)))

    Rsc = jsc(n, Rp)
    for a in range(3):
        for b in range(3):
            if gi[a][b] != Z and Ric[a][b] != Z:
                Rsc = jadd(Rsc, jmul(gi[a][b], Ric[a][b]))
    Rsc = tuple(sp.expand(x) for x in Rsc)

    At = (-L2s, L2s * a0 * s0, L2s * b0 * s0, Z0)
    F0 = [Z, jneg(dz(At, 1)), jneg(dth(At))]
    qF = Z
    for a in (1, 2):
        for b in (1, 2):
            if gi[a][b] != Z:
                qF = jadd(qF, jmul(gi[a][b], jmul(F0[a], F0[b])))
    F2 = jsc(2 * E2, jmul(gi[0][0], qF))

    f0 = (I(1), u0 * s0, v0 * s0, Z0)
    f1 = (I(1), u1 * s0, v1 * s0, Z0)
    vol = jsc(L2s, jmul(jmul(jpow(f0, R(1, 2)), jpow(f1, R(1, 2))),
                        jmul(jpow(g[2][2], R(1, 2)), jpow(w2, n * R(1, 2)))))

    ops = {"1": (I(1), Z0, Z0, Z0), "R": Rsc, "F2": F2}
    if do_4d:
        def sq_sym(T):
            s = Z
            for a in range(3):
                for b in range(3):
                    if T[a][b] == Z:
                        continue
                    for c in range(3):
                        if gi[a][c] == Z:
                            continue
                        for d_i in range(3):
                            if gi[b][d_i] == Z or T[c][d_i] == Z:
                                continue
                            s = jadd(s, jmul(jmul(gi[a][c], gi[b][d_i]),
                                             jmul(T[a][b], T[c][d_i])))
            return s

        Ric2 = jadd(jsc(n, jmul(Rp, Rp)), sq_sym(Ric))
        R3sq = jmul(jmul(gi[1][1], gi[2][2]),
                    jmul(jmul(gi[1][1], gi[2][2]), jmul(Rb[2][2], Rb[2][2])))
        g00sq = jmul(gi[0][0], gi[0][0])
        for a in (1, 2):
            for b in (1, 2):
                for c in (1, 2):
                    if gi[a][c] == Z:
                        continue
                    for d_i in (1, 2):
                        if gi[b][d_i] == Z:
                            continue
                        R3sq = jadd(R3sq, jmul(
                            g00sq,
                            jmul(jmul(gi[a][c], gi[b][d_i]),
                                 jmul(Rb[a - 1][b - 1], Rb[c - 1][d_i - 1])),
                        ))
        Riem2 = jadd(jadd(jsc(4, R3sq), jsc(4 * n, sq_sym(M))),
                     jsc(2 * n * (n - 1), jmul(K, K)))
        Fu = [
            Z,
            jadd(jmul(gi[1][1], F0[1]), jmul(gi[1][2], F0[2])),
            jadd(jmul(gi[2][1], F0[1]), jmul(gi[2][2], F0[2])),
        ]
        rf = jmul(g00sq, jmul(Ric[0][0], qF))
        rmf = Z
        for a in (1, 2):
            for b in (1, 2):
                rf = jadd(rf, jmul(gi[0][0], jmul(Ric[a][b], jmul(Fu[a], Fu[b]))))
                rmf = jadd(rmf, jmul(g00sq, jmul(Rb[a - 1][b - 1],
                                                 jmul(Fu[a], Fu[b]))))
        RicF2 = jsc(E2, rf)
        RiemF2 = jsc(4 * E2, rmf)
        F2sq = jmul(F2, F2)
        F4 = jsc(R(1, 2), F2sq)
        ops.update({
            "c1": jmul(Rsc, Rsc), "c2": Ric2, "c3": Riem2,
            "c4": jmul(Rsc, F2), "c5": RicF2, "c6": RiemF2,
            "c7": F2sq, "c8": F4,
        })

    def integ_symbolic(expr, name: str):
        e = sp.expand(expr)
        if e == 0:
            return Z0
        p = sp.Poly(e, s0, s1, ct)
        max_ct = max(m[2] for m in p.monoms()) if p.monoms() else 0
        require(max_ct <= 4, f"{name}: max_ct={max_ct} exceeds 4")
        Q = Z0
        cur = e
        for deg in range(max_ct, 0, -1):
            pc = sp.Poly(cur, s0, s1, ct)
            c2 = sp.cancel(pc.coeff_monomial(s1 ** 2 * ct ** deg))
            if c2 != 0:
                rv = deg - 1
                q = (c2 / (n + rv)) * ct ** rv * s1 ** 2
                Q += q
                cur = sp.expand(cur + (n * ct * q + dth_expr(q)))
                pc = sp.Poly(cur, s0, s1, ct)
            c1 = sp.cancel(pc.coeff_monomial(s0 * s1 * ct ** deg))
            if c1 != 0:
                require(deg > 1, f"{name}: leftover ct*s0*s1 = {c1}")
                rv = deg - 1
                q = (c1 / I(rv)) * ct ** rv * s0 * s1
                Q += q
                cur = sp.expand(cur + (n * ct * q + dth_expr(q)))
                pc = sp.Poly(cur, s0, s1, ct)
            c0 = sp.cancel(pc.coeff_monomial(s0 ** 2 * ct ** deg))
            if c0 != 0:
                rv = deg - 1
                require(rv < 2, f"{name}: c0 division by (n - {rv}) for n >= 2")
                q = (-c0 / (n - rv)) * ct ** rv * s0 ** 2
                Q += q
                cur = sp.expand(cur + (n * ct * q + dth_expr(q)))
        if Q != 0:
            # Verify Q is O(theta) at theta -> 0 (and odd under (s1, ct) -> (-s1, -ct),
            # hence O(pi - theta) at theta -> pi) so sin^n(theta) Q vanishes at both poles.
            require_zero(Q.subs({s1: -s1, ct: -ct}) + Q, f"{name}: Q parity")
            th = sp.symbols("th")
            a2 = -k2 / (2 * (n + 1))
            a4 = (R(2, 3) * n - k2) * a2 / (4 * (n + 3))
            Qs = sp.expand(Q.subs({
                s0: I(1) + a2 * th ** 2 + a4 * th ** 4,
                s1: 2 * a2 * th + 4 * a4 * th ** 3,
                ct: I(1) / th - th / I(3) - th ** 3 / I(45),
            }) * th ** max_ct)
            pq = sp.Poly(Qs, th)
            for pw in range(0, max_ct + 1):
                require_zero(pq.coeff_monomial(th ** pw),
                             f"{name}: Q pole th^{pw - max_ct}")
        pc = sp.Poly(cur, s0, s1, ct)
        require(
            set(pc.as_dict().keys()).issubset({(2, 0, 0), (0, 2, 0)}),
            f"{name}: unexpected leftover monomials {sorted(pc.as_dict().keys())}",
        )
        require_zero(pc.coeff_monomial(s0 * s1), f"{name}: leftover s0*s1")
        return sp.expand(pc.coeff_monomial(s0 ** 2) + k2 * pc.coeff_monomial(s1 ** 2))

    res = {}
    raw = {}
    for key, op in ops.items():
        vop = jmul(vol, op)
        res[key] = (sp.cancel(vop[0]), integ_symbolic(vop[3], key))
        if return_raw:
            raw[key] = sp.expand(vop[3])
    if return_raw:
        return res, raw, (s0, s1, ct), F2[1]
    return res


def suite1_rn_general_d():
    n, k2, L2s, E2, gam, sig = sp.symbols("n k2 L2s E2 gam sig")
    u_syms = sp.symbols("u0 u1 u2 a0")
    v_syms = sp.symbols("v0 v1 v2 b0 vfz vht")
    d = n + 1
    D = n + 3
    P1 = (n + 1) * k2 - 4 * n ** 2
    P2 = (3 * n - 1) * k2 - 4 * n ** 2

    res0 = rn_6x4_general_D(n, k2, u_syms, v_syms, L2s, E2, gam, do_4d=False)
    Lam_cc = -R(1, 2) * n ** 2 * (sig - 1)
    L0_bil = sp.expand(
        R(1, 2) * (res0["R"][1] - 2 * Lam_cc * res0["1"][1]) - R(1, 4) * res0["F2"][1]
    )
    M0_6x4 = sp.Matrix([
        [sp.cancel(sp.diff(L0_bil, v_syms[i], u_syms[j])) for j in range(4)]
        for i in range(6)
    ])

    sig_m = P1 / (2 * (n - 1) * n ** 2)
    vs_m = (k2 - 2 * n ** 2) / (2 * (n - 1) * (n + 2))
    require_eq(I(1) + (D - 1) * (D - 2) * vs_m / (D - 3) ** 2, sig_m, "sig_m vs vs_m")
    L2s_0 = I(1) / (n ** 2 * sig)
    E2_0 = n * (n * sig + 1)

    def at_bg(expr, gval=I(0), use_sigm: bool = True):
        e = expr.subs(L2s, L2s_0).subs(E2, E2_0).subs(gam, gval)
        if use_sigm:
            e = e.subs(sig, sig_m)
        return sp.cancel(e)

    vR = sp.Matrix([-(n - 1) / I(2), -(n - 1) / I(2), I(1), I(0)])
    vL = sp.Matrix([
        -2 * (k2 * (n ** 2 + 1) - 2 * n ** 2 * (n + 1)) / (n * P1),
        4 * (k2 - n * (n + 1)) / P1,
        2 * k2 * (n - 1) / (n * P1),
        I(1),
    ])
    M0_m = M0_6x4.applyfunc(lambda e: at_bg(e, I(0)))
    M0_m1 = M0_6x4.applyfunc(lambda e: at_bg(e, I(-1)))
    for i in range(6):
        require_zero((M0_m * vR)[i], f"M0(0)*vR[{i}]")
        require_zero((M0_m1 * vL)[i], f"M0(-1)*vL[{i}]")
    for j in range(4):
        require_zero((vL.T * M0_m[:4, :])[j], f"vL^T*M0(0)[{j}]")

    # Determinant and match to CdRT Eq. (E.3)
    M0_4 = M0_6x4[:4, :].applyfunc(lambda e: at_bg(e, gam, use_sigm=False))
    det_M0 = sp.cancel(M0_4.det(method="domain-ge"))
    z_g = gam * (gam + 1)
    q_cdrt = (
        (n + 1) * (n ** 2 * sig * z_g - k2) ** 2
        - 2 * (n + 1) * n ** 4 * sig ** 2 * z_g
        - 2 * k2 * n ** 2 * ((n - 1) * sig + 2)
    )
    det_exp = k2 * (n * sig + 1) * (k2 - n - 1) * q_cdrt / (64 * n ** 8 * sig ** 5)
    require_eq(det_M0, det_exp, "det M0 general (n, sig, k2, gam)")
    # Check q_cdrt matches CdRT (E.3): (z - 1 - k2/(n^2 sig))^2 = 1 + 4 k2 (1 + n sig)/(n^2 (n+1) sig^2)
    e3_poly = (
        (z_g - 1 - k2 / (n ** 2 * sig)) ** 2
        - (I(1) + 4 * k2 * (1 + n * sig) / (n ** 2 * (n + 1) * sig ** 2))
    )
    require_eq(q_cdrt, (n + 1) * n ** 4 * sig ** 2 * e3_poly, "CdRT (E.3) quadratic")
    det_m_exp = (
        z_g * k2 * n * (k2 - 2 * n) * (n - 1) ** 2 * (n + 1) ** 2
        * (k2 - n - 1) * (P1 * z_g - 2 * P2) / (16 * P1 ** 4)
    )
    require_eq(det_M0.subs(sig, sig_m), det_m_exp, "det M0 at sig_m")
    # D = 5 low scalar multipoles (used in §4.5 BF completeness):
    # ell = 1 (k2 = 3, T_AB = 0): gauge f_y = u_2 = 0 ((v_2, v_fy) minor = 2 L_2^2)
    M0_d5_l1 = M0_4.subs({n: I(2), k2: I(3)}).extract([0, 1, 3], [0, 1, 3])
    require_eq(
        M0_d5_l1.det(method="domain-ge"),
        9 * (2 * sig + 1) * (4 * sig * z_g - 8 * sig - 7) / (2048 * sig ** 4),
        "D=5 scalar ell=1 det (u2=0 gauge)",
    )
    for j in range(4):
        require_zero(
            at_bg(M0_6x4[5, j], gam, False).subs({n: I(2), k2: I(3)}),
            f"D=5 scalar ell=1 row5[{j}] = 0",
        )
    # ell = 0 (k2 = 0, D_A S = T_AB = 0): gauge u_0 = 0 (xi_y gives v_0 = 2)
    M0_d5_l0 = M0_4.subs({n: I(2), k2: I(0)}).extract([1, 2, 3], [1, 2, 3])
    require_eq(
        M0_d5_l0.det(method="domain-ge"),
        -9 * z_g * (z_g - 2) * (2 * sig + 1) / (32 * sig),
        "D=5 scalar ell=0 det (u0=0 gauge)",
    )
    for i in (4, 5):
        for j in range(4):
            require_zero(
                at_bg(M0_6x4[i, j], gam, False).subs({n: I(2), k2: I(0)}),
                f"D=5 scalar ell=0 row{i}[{j}] = 0",
            )

    # d(gamma_{S-})/d(sigma) at sig_m
    z_s = sp.symbols("z_s")
    qz = (
        (n + 1) * (n ** 2 * sig * z_s - k2) ** 2
        - 2 * (n + 1) * n ** 4 * sig ** 2 * z_s
        - 2 * k2 * n ** 2 * ((n - 1) * sig + 2)
    )
    dgam_dsig = -4 * k2 * n ** 2 * (n - 1) ** 3 / ((n + 1) * P1 * P2)
    require_eq(
        (-sp.diff(qz, sig) / sp.diff(qz, z_s)).subs({z_s: I(0), sig: sig_m}),
        dgam_dsig,
        "dgam_dsig at sig_m",
    )

    # Noether/Bianchi identities for all gam, sig, n, k2
    g2_s = -I(1) - gam
    xi_z_vec = sp.Matrix([I(2), 2 * g2_s, I(0), I(-1), L2s, I(0)])
    xi_th_vec = sp.Matrix([I(0), I(0), -2 * k2 / (n + 1), I(0), g2_s, I(2)])
    for j in range(4):
        require_zero(at_bg((xi_z_vec.T * M0_6x4)[j], gam, False), f"Bianchi z[{j}]")
        require_zero(at_bg((xi_th_vec.T * M0_6x4)[j], gam, False), f"Bianchi th[{j}]")
    require_eq(sp.Matrix([[L2s, I(0)], [g2_s, I(2)]]).det(), 2 * L2s, "Bianchi block det")

    # All 8 four-derivative operators, 6-component EOM
    L2s_m = sp.cancel(L2s_0.subs(sig, sig_m))
    E2_m = sp.cancel(E2_0.subs(sig, sig_m))
    res4, raw4, (s0, s1, ct), dF2_vR = rn_6x4_general_D(
        n, k2, list(vR), v_syms, L2s, E2, I(0), do_4d=True, return_raw=True
    )
    require_eq(dF2_vR, -2 * (n - 1) * E2 * s0, "delta(F^2)[vR] gauge-invariant")

    # Direct Gegenbauer S^3 (n = 2, ell = 3, k2 = 15) cross-check of c3, c6, c7
    # Using S(theta) = sin(4 theta) / sin(theta) = 4 cos(theta)(2 cos^2(theta) - 1)
    # normalized by int_0^pi S^2 sin^2(theta) dtheta = pi/2.
    th = sp.symbols("th")
    S_g = 4 * sp.cos(th) * (2 * sp.cos(th) ** 2 - 1)
    norm_g = sp.integrate(S_g ** 2 * sp.sin(th) ** 2, (th, I(0), sp.pi))
    require_eq(norm_g, sp.pi / I(2), "Gegenbauer S^3 ell=3 norm")
    v_test = {v_syms[0]: I(1), v_syms[1]: I(-2), v_syms[2]: I(3),
              v_syms[3]: I(5), v_syms[4]: I(7), v_syms[5]: I(11)}
    for nm in ("c3", "c6", "c7"):
        expr_th = raw4[nm].subs({n: I(2), k2: I(15), L2s: R(2, 29), E2: R(33, 2)}).subs(v_test)
        # Express in x = cos(th): s1 = -sin(th) S'(x), ct = x/sin(th), so sin(th) cancels cleanly
        x_g = sp.symbols("x_g")
        Sx = 4 * x_g * (2 * x_g ** 2 - 1)
        Spx = sp.diff(Sx, x_g)
        sn = sp.symbols("sn")
        ex_x = sp.cancel(
            expr_th.subs({s0: Sx, s1: -sn * Spx, ct: x_g / sn}) * sn ** 2
        )
        # Replace sn^2 = 1 - x_g^2 (even in sn)
        ex_x = sp.cancel(sp.expand(ex_x).subs(sn ** 2, 1 - x_g ** 2))
        require(ex_x.has(sn) is False, f"Gegenbauer {nm} even in sin")
        px = sp.Poly(sp.expand(ex_x), x_g, domain="QQ")
        # int_0^pi cos^{2m}(th) dth / (pi/2) = 2 * (2m)! / (4^m (m!)^2)
        val_g = I(0)
        for (pw,), cf in px.terms():
            if pw % 2 == 0:
                mm = pw // 2
                val_g += R(int(cf.numerator), int(cf.denominator)) * 2 * (
                    sp.factorial(2 * mm) / (I(4) ** mm * sp.factorial(mm) ** 2)
                )
        val_sym = res4[nm][1].subs({n: I(2), k2: I(15), L2s: R(2, 29), E2: R(33, 2)}).subs(v_test)
        require_eq(val_g, val_sym, f"Gegenbauer S^3 ell=3 match {nm}")

    # Background EOM (Sen entropy function at fixed e_s, r_H = 1, fixed Lam_cc)
    rH, e_s = sp.symbols("rH e_s")
    K01 = -I(1) / L2s
    Kij = I(1) / rH ** 2
    R0 = K01
    Ri = n * Kij
    Rb = 2 * K01 + d * Ri
    Ric2b = 2 * R0 ** 2 + d * Ri ** 2
    Riem2b = 4 * (K01 ** 2 + d * n * Kij ** 2 / I(2))
    Eb2 = e_s ** 2 / L2s ** 2
    F2b = -2 * Eb2
    bg_ops = {
        "c1": Rb ** 2, "c2": Ric2b, "c3": Riem2b,
        "c4": Rb * F2b, "c5": -2 * R0 * Eb2, "c6": -4 * K01 * Eb2,
        "c7": 4 * Eb2 ** 2, "c8": 2 * Eb2 ** 2,
    }
    L0_bg = L2s * rH ** d * (R(1, 2) * (Rb - 2 * Lam_cc) - R(1, 4) * F2b)
    eq0_LE = [
        sp.cancel(sp.diff(L0_bg, w).subs({rH: I(1), e_s ** 2: E2 * L2s ** 2}))
        for w in (L2s, rH)
    ]
    for i in range(2):
        require_zero(at_bg(eq0_LE[i], I(0), False), f"RN bg0 EOM[{i}]")
    J_bg = sp.Matrix([[sp.diff(eq, w) for w in (L2s, E2)] for eq in eq0_LE])
    J_bg_sig = J_bg.applyfunc(lambda e: at_bg(e, I(0), False))
    J_inv_sig = exact_inv(J_bg_sig, "J_bg_sig")

    dM0_dg = M0_6x4.applyfunc(lambda e: at_bg(sp.diff(e, gam), I(0)))
    dM0_dL = M0_6x4.applyfunc(lambda e: at_bg(sp.diff(e, L2s), I(0)))
    dM0_dE = M0_6x4.applyfunc(lambda e: at_bg(sp.diff(e, E2), I(0)))
    denom = sp.cancel((vL.T * dM0_dg[:4, :] * vR)[0])
    require_eq(denom, (n - 1) * (n + 1) * P2 / (4 * n * P1), "RN denom")

    A_sys = sp.Matrix.hstack(M0_m[:4, 0], M0_m[:4, 1], M0_m[:4, 3], dM0_dg[:4, :] * vR)
    A_full = sp.Matrix.hstack(M0_m[:, 0], M0_m[:, 1], M0_m[:, 3], dM0_dg * vR)
    det_A = sp.cancel(A_sys.det(method="domain-ge"))
    require_eq(
        det_A,
        k2 * n * (k2 - 2 * n) * (n - 1) ** 2 * (n + 1) ** 2 * (k2 - n - 1) * P2
        / (8 * P1 ** 4),
        "det(A_sys)",
    )
    A_inv = exact_inv(A_sys, "A_sys")

    hg_all = {}
    sh_d5 = {}
    for name in ("c1", "c2", "c3", "c4", "c5", "c6", "c7", "c8"):
        require_eq(
            (L2s * bg_ops[name]).subs({rH: I(1), e_s ** 2: E2 * L2s ** 2}),
            res4[name][0],
            f"bg op {name}",
        )
        L4_bg = L2s * rH ** d * bg_ops[name]
        grad4_sig = sp.Matrix([
            at_bg(sp.diff(L4_bg, w).subs({rH: I(1), e_s ** 2: E2 * L2s ** 2}),
                  I(0), False)
            for w in (L2s, rH)
        ])
        sh_sig = (-J_inv_sig * grad4_sig).applyfunc(sp.cancel)
        sh_d5[name] = (sp.cancel(sh_sig[0].subs(n, I(2))),
                       sp.cancel(sh_sig[1].subs(n, I(2))))
        sh = sh_sig.applyfunc(lambda e: sp.cancel(e.subs(sig, sig_m)))
        m4v = sp.Matrix([
            sp.cancel(sp.diff(res4[name][1], v_syms[i]).subs({L2s: L2s_m, E2: E2_m}))
            for i in range(6)
        ])
        src = (m4v + sh[0] * (dM0_dL * vR) + sh[1] * (dM0_dE * vR)).applyfunc(sp.cancel)
        hg_pair = sp.cancel(-(vL.T * src[:4, :])[0] / denom)
        sol = (-A_inv * src[:4, :]).applyfunc(sp.cancel)
        for i in range(6):
            require_zero((A_full * sol + src)[i], f"{name} EOM[{i}]")
        require_eq(sol[3], hg_pair, f"{name} hg pair vs solve")
        require_eq(sol[0] - sol[1], hg_pair * (n + 1) * P1 / (2 * k2 * (n - 1)),
                   f"{name} dv0 - dv1 ratio")
        hg_all[name] = hg_pair

    # Check exact closed-form Table 1 formulas for all 8 operators
    table1 = {
        "c1": -8 * k2 * (n - 1) ** 3 * (
            k2 ** 2 - (n ** 2 + 5 * n) * k2 + n ** 4 + 4 * n ** 3 + 3 * n ** 2
        ) / ((n + 1) * P1 * P2),
        "c2": -4 * k2 * (n - 1) * (
            (3 * n ** 2 + 1) * k2 ** 2 - (10 * n ** 3 + 6 * n) * k2
            + 2 * n ** 5 + 2 * n ** 4 + 6 * n ** 3 + 6 * n ** 2
        ) / ((n + 1) * P1 * P2),
        "c3": -8 * k2 * (n - 1) * (
            (3 * n ** 2 + 1) * k2 ** 2 - (6 * n ** 3 + 10 * n) * k2
            + 2 * n ** 4 + 2 * n ** 3 + 6 * n ** 2 + 6 * n
        ) / ((n + 1) * P1 * P2),
        "c4": -4 * k2 * (k2 - 2 * n) * (n - 1) * (
            (3 * n - 5) * k2 - 2 * n ** 2 + 6 * n
        ) / (P1 * P2),
        "c5": -4 * k2 * (k2 - 2 * n) * (n - 1) / P1,
        "c6": -4 * k2 * (k2 - 2 * n) * (n - 1) * (
            (3 * n + 1) * k2 - 8 * n ** 2
        ) / (P1 * P2),
        "c7": -24 * k2 * (k2 - 2 * n) ** 2 * (n - 1) * (n + 1) / (P1 * P2),
        "c8": -12 * k2 * (k2 - 2 * n) ** 2 * (n - 1) * (n + 1) / (P1 * P2),
    }
    for nm, expr_t1 in table1.items():
        require_eq(hg_all[nm], expr_t1, f"Table 1 {nm}")

    # Check exact closed-form Weyl-basis formulas (Theorem 1a)
    hg_C2 = sp.cancel(hg_all["c3"] - 4 * hg_all["c2"] / d + 2 * hg_all["c1"] / (d * (d + 1)))
    hg_CF2 = sp.cancel(hg_all["c6"] - 4 * hg_all["c5"] / d + 2 * hg_all["c4"] / (d * (d + 1)))
    require_eq(
        hg_C2,
        -24 * k2 * n * (n - 1) ** 2 * (k2 ** 2 - 2 * (n - 1) * k2 - 4) / ((n + 2) * P1 * P2),
        "Weyl hg_C2",
    )
    require_eq(
        hg_CF2,
        -4 * k2 * n * (n - 1) * (k2 - 2 * n) * ((3 * n - 5) * k2 - 8 * n ** 2 + 12)
        / ((n + 2) * P1 * P2),
        "Weyl hg_CF2",
    )
    require_eq(hg_all["c7"], -24 * k2 * (n - 1) * (n + 1) * (k2 - 2 * n) ** 2 / (P1 * P2),
               "Weyl hg_c7")
    require_eq(hg_all["c8"], hg_all["c7"] / I(2), "Weyl hg_c8")

    # Check HKRS (2303.07358v3) Eqs. (17)-(18) at ell = n (k2 = 2 n^2) in general D
    cs = sp.symbols("c1 c2 c3 c4 c5 c6 c7 c8")
    c1, c2, c3, c4, c5, c6, c7, c8 = cs
    d0_hkrs = (
        R(1, 4) * (D - 3) * (D - 4) ** 2 * c1
        + R(1, 4) * (D - 3) * (2 * D ** 2 - 11 * D + 16) * c2
        + R(1, 2) * (2 * D ** 3 - 16 * D ** 2 + 45 * D - 44) * c3
        + R(1, 2) * (D - 3) * (D - 2) * (D - 4) * c4
        + R(1, 2) * (D - 2) * (D - 3) ** 2 * (c5 + c6)
        + R(1, 2) * (D - 2) ** 2 * (D - 3) * (2 * c7 + c8)
    )
    pref_hkrs = -8 * (D - 4) * n * (n + D - 3) / ((D - 2) * (D - 3) ** 2 * (2 * n - D + 3))
    hg_flat = sum(cs[i] * hg_all[f"c{i + 1}"].subs(k2, 2 * n ** 2) for i in range(8))
    require_eq(hg_flat, pref_hkrs * d0_hkrs, "HKRS Eqs. (17)-(18) general D")

    # Check CdRT (2408.05549v2) Eqs. (6.2), (6.6)-(6.9), (6.11) at D = 5 (n = 2)
    c0_cdrt = (R(1, 2) * c1 + R(11, 2) * c2 + R(31, 2) * c3 + 3 * c4
               + 6 * (c5 + c6) + 9 * (2 * c7 + c8))
    require_eq(d0_hkrs.subs(n, I(2)), c0_cdrt, "CdRT Eq. (6.2)")
    tc7_cdrt = (c7 + R(1, 36) * c1 - R(7, 36) * c2 - R(19, 72) * c3
                + R(1, 6) * c4 - R(1, 6) * c5 - R(1, 4) * c6)
    tc8_cdrt = c8 + c2 + R(4, 3) * c3 + c5 + R(4, 3) * c6
    c0_weyl = R(33, 4) * c3 - R(3, 2) * c6 + 9 * (2 * tc7_cdrt + tc8_cdrt)
    require_eq(c0_weyl, c0_cdrt, "c0 in Weyl basis via (6.6)-(6.7)")
    tc0_cdrt = (
        R(1, 16) * (k2 - 4) ** 2 * c0_weyl
        + R(1, 64) * (k2 - 8) * ((72 - 21 * k2) * c3 + 8 * (k2 - 4) * c6)
    )
    hg_cdrt_68 = -64 * k2 * tc0_cdrt / (256 - 128 * k2 + 15 * k2 ** 2)
    hg_weyl_5 = (
        c3 * hg_C2 + c6 * hg_CF2 + tc7_cdrt * hg_all["c7"] + tc8_cdrt * hg_all["c8"]
    ).subs(n, I(2))
    require_eq(hg_weyl_5, hg_cdrt_68, "CdRT Eqs. (6.8)-(6.9)")
    require_eq(rat_limit_inf(tc0_cdrt / k2 ** 2, k2),
               R(1, 64) * (4 * c0_weyl - 21 * c3 + 8 * c6), "CdRT Eq. (6.11)")

    # Check CdRT Eq. (E.8)-(E.9) background (B_NH = 1/L2s, E^2 = B_NH F_NH^2 / A_NH)
    dB_over_4 = sum(cs[i] * (-sh_d5[f"c{i + 1}"][0] * 4 * sig ** 2) for i in range(8))
    dB_e9 = (
        2 * (3 - 4 * sig) * c1 + 2 * (c2 + c3) + 4 * (1 - 4 * sig ** 2) * c4
        - 4 * sig * (1 + 2 * sig) * (c5 + 2 * c6)
        - 4 * (1 + 2 * sig) ** 2 * (2 * c7 + c8)
    )
    require_eq(dB_over_4, dB_e9, "CdRT Eq. (E.9) B_NH")
    # A_NH / (2 F_NH^2 / (1+2 sig)) = sig * (1 + dln(B_NH) - dln(E^2))
    dA_br = sum(
        cs[i] * sig * (-sh_d5[f"c{i + 1}"][0] * 4 * sig
                       - sh_d5[f"c{i + 1}"][1] / (2 * (1 + 2 * sig)))
        for i in range(8)
    )
    dA_e8 = (
        2 * (-3 + 4 * sig) * (-1 + 4 * sig + 8 * sig ** 2) * c1
        + 2 * (1 - 4 * sig + 16 * sig ** 3) * c2
        + 2 * (1 - 4 * sig + 32 * sig ** 3) * c3
        + 4 * (1 - 4 * sig + 24 * sig ** 3) * c4
        + 4 * sig * (1 + 2 * sig) * (-1 + 6 * sig) * (c5 + 2 * c6)
        + 4 * (1 + 2 * sig) ** 2 * (-1 + 4 * sig) * (2 * c7 + c8)
    ) / (2 * (1 + 2 * sig))
    # CdRT Eq. (E.8) prints 1/(2(1+2 sig)) instead of 1/(1+2 sig); verify dA_br == 2 * dA_e8
    # for all 8 operators, and confirm the factor of 2 against CdRT Eq. (E.14b) at c7 = 1/32.
    require_eq(dA_br, 2 * dA_e8, "CdRT Eq. (E.8) A_NH (factor of 2)")
    vs_chk = sp.symbols("vs_chk")
    sub_c7 = {c: I(0) for c in cs}
    sub_c7[c7] = R(1, 32)
    require_eq(
        (2 / (1 + 2 * sig) * dA_br.subs(sub_c7)).subs(sig, 1 + 3 * vs_chk),
        R(3, 2) * (1 + 4 * vs_chk),
        "CdRT Eq. (E.14b) A_NH at c7=1/32",
    )
    require_eq(
        (4 * dB_over_4.subs(sub_c7)).subs(sig, 1 + 3 * vs_chk),
        -9 * (1 + 2 * vs_chk) ** 2,
        "CdRT Eq. (E.14c) B_NH at c7=1/32",
    )

    # Check CdRT Eqs. (E.11a)-(E.11h) and (E.12) at gamma_GR = 0 (z = 0), D = 5
    sm5 = (3 * k2 - 16) / I(8)
    Delta0 = R(2, 3) / (192 * sm5 ** 2 + 8 * k2 * (3 * sm5 - 6) + 9 * k2 ** 2)
    dg_e11 = {
        "c1": -16 * k2 * (-20 * sm5 + 5) - 16 * k2 ** 2 * (1 + 2 * sm5),
        "c2": -16 * k2 * (48 * sm5 ** 2 + 80 * sm5 + 31) + 40 * k2 ** 2 * (1 + 2 * sm5),
        "c3": 16 * k2 * (-144 * sm5 ** 2 - 280 * sm5 - 47) + 64 * k2 ** 2 * (-1 + 7 * sm5),
        "c4": 96 * k2 * (1 + 2 * sm5) * (2 * sm5 + 3) - 96 * k2 ** 2 * (1 + 2 * sm5),
        "c5": (-48 * k2 * (-4 * (sm5 ** 2 + 6 * sm5 + 2))
               - 36 * k2 ** 2 * (8 * sm5 + 2) - 9 * k2 ** 3),
        "c6": (-192 * k2 * (-7 * sm5 ** 2 - 19 * sm5 - 2)
               + 48 * k2 ** 2 * (-14 * sm5 + 2) - 36 * k2 ** 3),
        "c7": 192 * k2 * (1 + 2 * sm5) * (2 * sm5 + 13) - 576 * k2 ** 2 * (1 + 2 * sm5),
    }
    dg_e11["c8"] = dg_e11["c7"] / I(2)
    for nm in ("c1", "c2", "c3", "c4", "c5", "c7", "c8"):
        require_eq(Delta0 * dg_e11[nm], hg_all[nm].subs(n, I(2)), f"CdRT (E.11) {nm}")
    # (E.11f) has -7 instead of -6 in -192 k_S^2 (9 z^2 - 32 z - 7) sigma^2
    require_eq(
        Delta0 * dg_e11["c6"] - hg_all["c6"].subs(n, I(2)),
        2 * k2 * (3 * k2 - 16) / (3 * (5 * k2 - 16)),
        "CdRT (E.11f) typo diff",
    )
    require_eq(
        Delta0 * (dg_e11["c6"] - 192 * k2 * sm5 ** 2),
        hg_all["c6"].subs(n, I(2)),
        "CdRT (E.11f) fixed -6",
    )
    require_eq((Delta0 * dg_e11["c6"]).subs(k2, I(8)), R(-128, 9), "CdRT (E.11f) k2=8")
    require_eq(hg_all["c6"].subs({n: I(2), k2: I(8)}), I(-16), "exact hg_c6 k2=8")

    # General-D field-redefinition invariance (r1, r2, r3, r4) and Kats-Petrov (2.7)
    r1, r2, r3, r4 = sp.symbols("r1 r2 r3 r4")
    dc = {
        "c1": -R(1, 2) * (r1 * (1 - D / I(2)) - r2 / I(2)),
        "c2": -R(1, 2) * r2,
        "c3": I(0),
        "c4": -R(1, 2) * (r1 * (D / I(4) - 1) + r2 / I(4)
                          + r3 * (1 - D / I(2)) - r4 / I(2)),
        "c5": -R(1, 2) * (-r2 + r4),
        "c6": I(0),
        "c7": -R(1, 2) * (r3 * (D / I(4) - 1) + r4 / I(4)),
        "c8": -R(1, 2) * (-r4),
    }
    Lam_m = sp.cancel(Lam_cc.subs(sig, sig_m))
    s_NH = r1 * (-2 / L2s_m + d * n) + r2 * n + r3 * (-2 * E2_m)
    dsig_Lam = -2 / n ** 2 * (D * r1 + r2) * Lam_m ** 2
    dsig_rH = (sig_m - 1) * s_NH
    require_eq(
        sum(dc[k] * hg_all[k] for k in dc) + dgam_dsig * dsig_Lam,
        dgam_dsig * dsig_rH,
        "general-D field-redef invariance",
    )
    vs_s = sp.symbols("vs_s")
    Lam_s = -(D - 1) * (D - 2) * vs_s / I(2)
    dln_invL2_kp = (
        (D * r1 + r2) * Lam_s
        + 2 * (D - 4) / (D - 2) * vs_s * (D - 1) * (D * dc["c1"] + dc["c2"])
    )
    s_AdS = -(D - 1) * vs_s * (D * r1 + r2)
    require_eq(dln_invL2_kp, s_AdS, "Kats-Petrov (2.7) L_eff shift")

    # Theorem 1(b): General-D pure-F^4 (c_eff = tc7 + tc8/2) in all 5 ensembles
    # 1D action: int dr N r^d [ 1/2 (R - 2 Lam) + 1/2 (Psi'/N)^2 + 4 eps (Psi'/N)^4 ]
    # f0(r) = 1 + vs r^2 - 2 M / r^n + Q^2 / r^{2n}, where E0 = q / r^d,
    # q^2 = n d Q^2, Psi0 = q / (n r^n).
    # EL_f: dN = 0. EL_Psi: r^d (E + 16 eps E^3) = q => dE = -16 q^3 / r^{3d}.
    # EL_N: -d/2 d/dr(r^n df) - r^d E0 dE + 4 r^d E0^4 = 0? Check:
    #   L = N r^d [ ... + 1/2 Psi'^2/N^2 + 4 eps Psi'^4/N^4 ]
    #   dL/dN = d/2 (n r^{n-1}(1-f) - r^n f') + d(d+1)/2 vs r^d - 1/2 r^d E^2 - 12 eps r^d E^4
    #   At O(eps): -d/2 d/dr(r^n df) - r^d E0 (-16 E0^3) - 12 r^d E0^4 = 0
    #   => d/dr(r^n df) = (8/d) q^4 r^{-3d} => r^n df = -8 q^4 / (d (3d - 1)) r^{1 - 3d}
    #   => df = -8 q^4 / (d (3n + 2)) r^{-(4n + 2)}.
    r = sp.symbols("r", positive=True)
    Q_s, vs = sp.symbols("Q_s vs")
    q_sq = n * d * Q_s ** 2
    df_f4 = -8 * q_sq ** 2 / (d * (3 * n + 2)) * r ** (-(4 * n + 2))
    # Verify ODE -d/2 d/dr(r^n df) + 4 r^d (q^2/r^{2d})^2 = 0
    require_zero(
        -d * sp.diff(r ** n * df_f4, r) / I(2) + 4 * q_sq ** 2 * r ** (-3 * d),
        "pure-F^4 general-D df ODE",
    )
    # Check D = 5: df = -12 Q^4 / r^10
    require_eq(df_f4.subs(n, I(2)), -12 * Q_s ** 4 / r ** 10, "pure-F^4 D=5 df")
    # Extremality at r_H = 1: f0(1) = 0, f0'(1) = 0
    # 1 + vs - 2 M0 + Q0^2 = 0, 2 vs + 2 n M0 - 2 n Q0^2 = 0
    Q0_sq = I(1) + (n + 2) * vs / n
    M0_d = I(1) + (n + 1) * vs / n
    require_zero(I(1) + vs - 2 * M0_d + Q0_sq, "RN_D f0(1)=0")
    require_zero(2 * vs + 2 * n * M0_d - 2 * n * Q0_sq, "RN_D f0'(1)=0")
    # Check f0''(1)/2 = n^2 sig and q0^2 = n(n sig + 1)
    sig_d = I(1) + (n + 1) * (n + 2) * vs / n ** 2
    require_eq(vs - n * (n + 1) * M0_d + n * (2 * n + 1) * Q0_sq, n ** 2 * sig_d,
               "RN_D f0''(1)/2")
    require_eq(n * d * Q0_sq, n * (n * sig_d + 1), "RN_D E0^2")
    # At O(eps), fixed r_H = 1: -2 dM + dQ2 + df(1) = 0, 2 n dM - 2 n dQ2 + df'(1) = 0
    df1 = df_f4.subs({r: I(1), Q_s ** 2: Q0_sq})
    dfp1 = (-(4 * n + 2) * df1)
    dQ2_f4 = sp.cancel(df1 + dfp1 / n)
    dM_f4 = sp.cancel(df1 + dfp1 / (2 * n))
    # Check dM_fixedQ = dM - dQ2/2 matches Reall-Santos: -(1/d) int_1^oo 4 r^d E0^4 dr
    dM_rs_f4 = -4 * (n * d * Q0_sq) ** 2 / (d * (3 * n + 2))
    require_eq(dM_f4 - dQ2_f4 / I(2), dM_rs_f4, "pure-F^4 Reall-Santos")
    # Check dB_NH matches NH c7 shift
    dfpp1 = (4 * n + 2) * (4 * n + 3) * df1
    dB_f4 = -n * (n + 1) * dM_f4 + n * (2 * n + 1) * dQ2_f4 + dfpp1 / I(2)
    require_eq(
        dB_f4.subs(n, I(2)),
        -4 * (1 + 2 * sig_d.subs(n, I(2))) ** 2 * 2 * 4,
        "pure-F^4 D=5 dB_NH",
    )
    # dPsi(1)/Psi0(1) = dQ2/(2 Q0^2) + (int_1^oo dE dr) / (q0 / n)
    # int_1^oo (-16 q^3 r^{-3d}) dr = -16 q^3 / (3n + 2)
    dlnPhi_f4 = sp.cancel(dQ2_f4 / (2 * Q0_sq) - 16 * n * (n * d * Q0_sq) / (3 * n + 2))
    # Check T = 0 first law: M_phys = d M, Q_phys = q = sqrt(n d) Q, Phi = q / (n r_H^n)
    # At r_H = 1, fixed Q: d(d M_ext)/d(q) = Phi => d(d * dM_rs)/d(r_H) = dPhi_fixQ * dq0/dr_H
    rH_s = sp.symbols("rH_s")
    Q0_r = rH_s ** (2 * n) + (n + 2) * vs * rH_s ** (2 * n + 2) / n
    M0_r = rH_s ** n + (n + 1) * vs * rH_s ** (n + 2) / n
    dQ0_dr = sp.cancel(sp.diff(Q0_r, rH_s).subs(rH_s, I(1)))
    dM0_dr = sp.cancel(sp.diff(M0_r, rH_s).subs(rH_s, I(1)))
    dlnPhi0_dr = sp.cancel(sp.diff(Q0_r / rH_s ** (2 * n), rH_s).subs(rH_s, I(1)) / (2 * Q0_sq))
    dM_rs_r = -4 * (n * d * Q0_r) ** 2 / (d * (3 * n + 2)) * rH_s ** (-(3 * n + 2))
    drH_Q_f4 = -dQ2_f4 / dQ0_dr
    dlnPhi_fixQ = dlnPhi_f4 + dlnPhi0_dr * drH_Q_f4
    # d * d(dM_rs_r)/drH = (q0/n) * dlnPhi_fixQ * (n d dQ0_dr / (2 q0)) = (d/2) dQ0_dr dlnPhi_fixQ
    require_eq(
        sp.diff(dM_rs_r, rH_s).subs(rH_s, I(1)),
        dQ0_dr * dlnPhi_fixQ / I(2),
        "pure-F^4 T=0 first law",
    )
    # Ensemble shifts of hat_gamma at sig_m
    dgam_drH = dgam_dsig * 2 * (sig_m - 1)
    hg_f4_rH = hg_all["c7"]
    hg_f4_Q = sp.cancel(hg_f4_rH + dgam_drH * drH_Q_f4.subs(vs, vs_m))
    hg_f4_M = sp.cancel(hg_f4_rH + dgam_drH * (-dM_f4 / dM0_dr).subs(vs, vs_m))
    hg_f4_Phi = sp.cancel(hg_f4_rH + dgam_drH * (-dlnPhi_f4 / dlnPhi0_dr).subs(vs, vs_m))
    require_eq(
        hg_f4_Q,
        -8 * k2 * (k2 - 2 * n) ** 2 * (n - 1) * (n + 1)
        * ((3 * n + 2) * k2 - 10 * n ** 2) / (P1 ** 2 * P2),
        "pure-F^4 hg_Q",
    )
    require_eq(
        hg_f4_M,
        -8 * k2 * (k2 - 2 * n) ** 2 * (n - 1) * (n + 1)
        * ((9 * n ** 2 + 13 * n + 4) * k2 - 32 * n ** 3 - 20 * n ** 2)
        / ((3 * n + 2) * P1 ** 2 * P2),
        "pure-F^4 hg_M",
    )
    require_eq(
        hg_f4_Phi,
        -16 * k2 * (k2 - 2 * n) ** 2 * (n - 1) * (n + 1) * (5 * n + 2)
        / ((3 * n + 2) * P1 * P2),
        "pure-F^4 hg_Phi",
    )
    require_eq(dlnPhi_f4.subs(n, I(2)), I(0), "pure-F^4 D=5 dPhi|_rH = 0")
    # Strict negativity via shifted positive-coefficient polynomials:
    # m = n - 2 >= 0, u > 0 (k2 = 4 n^2/(n+1) + u for sigma_m > 0; k2 = 2 n^2 + u for vs_m >= 0)
    m_p, u_p = sp.symbols("m_p u_p")
    nn = 2 + m_p
    k_ds = 4 * nn ** 2 / (nn + 1) + u_p
    k_ads = 2 * nn ** 2 + u_p
    require_pos_poly(sp.cancel((k_ds - 2 * nn) * (nn + 1)), [m_p, u_p], "k2 - 2n > 0 on sig_m>0")
    require_pos_poly(sp.cancel(P2.subs({n: nn, k2: k_ds}) * (nn + 1)), [m_p, u_p], "P2 > 0 on sig_m>0")
    require_pos_poly(
        sp.cancel(((3 * nn + 2) * k_ds - 10 * nn ** 2) * (nn + 1)),
        [m_p, u_p],
        "pure-F^4 Q num > 0 on sig_m>0",
    )
    require_pos_poly(
        (9 * nn ** 2 + 13 * nn + 4) * k_ads - 32 * nn ** 3 - 20 * nn ** 2,
        [m_p, u_p],
        "pure-F^4 M num > 0 on vs_m>=0",
    )
    # Also check D = 5 pure-F^4 formulas
    require_eq(hg_f4_Q.subs(n, I(2)),
               -192 * k2 * (k2 - 5) * (k2 - 4) ** 2 / ((3 * k2 - 16) ** 2 * (5 * k2 - 16)),
               "pure-F^4 D=5 hg_Q")
    require_eq(hg_f4_M.subs(n, I(2)),
               -18 * k2 * (k2 - 4) ** 2 * (11 * k2 - 56) / ((3 * k2 - 16) ** 2 * (5 * k2 - 16)),
               "pure-F^4 D=5 hg_M")
    # Also check frozen-dilaton heterotic string (KMP 2.13) on flat RN_D (D = 5..10)
    for Dv in range(5, 11):
        nv = I(Dv - 3)
        hg_het = (
            4 * (hg_all["c1"] - 4 * hg_all["c2"] + hg_all["c3"])
            - 3 * hg_all["c7"] + 12 * hg_all["c8"]
        ).subs({n: nv, k2: 2 * nv ** 2})
        require_neg_rat(hg_het, f"heterotic flat RN D={Dv} < 0")

    return M0_6x4, hg_all, sh_d5, (n, k2, L2s, E2, gam, sig)


# =========================================================================
# Suite 2: 5D minimal N = 2 gauged supergravity (Theorem 2)
# =========================================================================

def suite2_sugra_rn_ads5(hg_all, sh_d5, syms):
    n, k2, _, _, _, sig = syms
    g2, l1, l2 = sp.symbols("g2 l1 l2")

    # Helper: map D = 5 16piG Lagrangian
    #   (1 + dR) R + 12 g2 (1 + dL) - (1 + dF)/4 F_CRT^2
    #   + a1 R^2 + a2 Ric^2 + a3 Riem^2 + a4 R F^2 + a5 Ric F^2 + a6 Riem F^2
    #   + a7 (F^2)^2 + a8 F^4
    # to Weyl basis using 2-deriv EOM (F_CRT = sqrt(2) Fhat):
    #   R_{mn} = -4 g2 g_{mn} + 1/2 F^2_{mn} - 1/12 g_{mn} F^2, R = -20 g2 + 1/12 F^2
    #   (equivalently, exact O(eps) metric field redefinition g -> g + dg;
    #    note substituting EOM into L_4 leaves 2-deriv L_0 unchanged!).
    def to_weyl_crt(dR, dL, dF, a):
        a1, a2, a3, a4, a5, a6, a7, a8 = a
        # Riem^2 = C^2 + 4/3 Ric^2 - 1/6 R^2; RiemF2 = CF2 + 4/3 RicF2 - 1/6 R F^2
        b1 = a1 - a3 / I(6)
        b2 = a2 + R(4, 3) * a3
        b4 = a4 - a6 / I(6)
        b5 = a5 + R(4, 3) * a6
        # R^2   = 400 g2^2 - 10/3 g2 F^2 + 1/144 (F^2)^2
        # Ric^2 = 80 g2^2 - 2/3 g2 F^2 - 7/144 (F^2)^2 + 1/4 F^4
        # R F^2 = -20 g2 F^2 + 1/12 (F^2)^2
        # RicF2 = -4 g2 F^2 - 1/12 (F^2)^2 + 1/2 F^4
        dL_w = dL + (400 * b1 + 80 * b2) * g2 / I(12)
        dF_w = dF - 4 * (-R(10, 3) * b1 - R(2, 3) * b2 - 20 * b4 - 4 * b5) * g2
        a7_w = a7 + b1 / I(144) - R(7, 144) * b2 + b4 / I(12) - b5 / I(12)
        a8_w = a8 + b2 / I(4) + b5 / I(2)
        # Constant Weyl rescaling g_{mn} = (1 + s) g_W_{mn} so dL_final == dR_final (L_W = 1/g):
        # sqrt(-g) R -> 1 + 3/2 s, sqrt(-g) 12 g2 -> 1 + 5/2 s, sqrt(-g) F^2 -> 1 + 1/2 s
        s = dR - dL_w
        dR_f = sp.cancel(dR + R(3, 2) * s)
        dL_f = sp.cancel(dL_w + R(5, 2) * s)
        dF_f = sp.cancel(dF_w + R(1, 2) * s)
        require_eq(dR_f, dL_f, "Weyl rescaling L_W = 1/g")
        # Convert to CdRT (kappa = 8 pi G, F_CRT = sqrt(2) Fhat):
        # c3 = a3/2, c6 = a6, tc7 = 2 a7_w, tc8 = 2 a8_w
        return (dR_f, dF_f, sp.cancel(a3 / I(2)), sp.cancel(a6),
                sp.cancel(2 * a7_w), sp.cancel(2 * a8_w))

    # CRT (3.5)-(3.6) Riemann basis
    w_riem = to_weyl_crt(
        4 * l2 * g2, (-R(10, 3) * l1 + 4 * l2) * g2, (R(32, 3) * l1 + 4 * l2) * g2,
        (I(0), I(0), l1, I(0), I(0), -l1 / I(2), R(5, 36) * l1, -R(13, 24) * l1),
    )
    # CRT (3.7)-(3.8) GB basis (same 4-deriv coeffs as LS (1.6)-(1.8)):
    # -1/2 C F^2 = -1/2 (Riem F^2 - 4/3 Ric F^2 + 1/6 R F^2)
    w_gb = to_weyl_crt(
        4 * l2 * g2, (-10 * l1 + 4 * l2) * g2, (4 * l1 + 4 * l2) * g2,
        (l1, -4 * l1, l1, -l1 / I(12), R(2, 3) * l1, -l1 / I(2), I(0), l1 / I(8)),
    )
    mu = l1 / I(2)
    w_exp = (4 * l2 * g2, (8 * l1 + 4 * l2) * g2,
             mu, -mu, R(13, 24) * mu, -R(13, 6) * mu)
    for i in range(6):
        require_eq(w_riem[i], w_exp[i], f"CRT (3.5) -> Weyl [{i}]")
        require_eq(w_gb[i], w_exp[i], f"CRT (3.7)/LS (1.8) -> Weyl [{i}]")
    # Also check CRT (3.7) matches LS (1.8): c1 = -2 c2 = 8 c4, c3 = 0
    # and BDRV (2207.10671v2) Eq. (18) (kappa_BDRV^2 = 16 pi G_5 = 1, L_L = -L_E,
    # dropping F ^ F and parity-odd terms which vanish identically for F = dt ^ E):
    #   (nabla_a F_{bc})(nabla^{[a} F^{b]c}) = 1/4 (nabla F)^2
    #     = 1/4 (-2 RicF2 + RiemF2) + 1/2 (nabla.F)^2 + total deriv.
    #   In L_L = -L_E, the term is -(sqrt(3) bc1 / 2) * (1/4) * (-2 RicF2 + RiemF2).
    bc1, bc2 = sp.symbols("bc1 bc2")
    s3 = sp.sqrt(I(3))
    w_bdrv = to_weyl_crt(
        (5 * bc1 + 24 * bc2) * g2 / (2 * s3),
        (25 * bc1 + 156 * bc2) * g2 / (12 * s3),
        7 * (5 * bc1 - 12 * bc2) * g2 / (6 * s3),
        (
            (bc1 + 6 * bc2) / (8 * s3),
            -bc1 / (2 * s3),
            s3 * bc1 / I(8),
            (2 * bc1 - 3 * bc2) / (24 * s3),
            -5 * bc1 / (4 * s3) + s3 * bc1 / I(4),
            s3 * bc1 / I(16) - s3 * bc1 / I(8),
            -(61 * bc1 - 6 * bc2) / (1152 * s3),
            5 * s3 * bc1 / I(64),
        ),
    )
    # Identify l1 = sqrt(3) bc1 / 8, l2 = -9 sqrt(3) bc2 / 4 from BDRV Eq. (12):
    # BDRV (12): Tr R = -32 sqrt(3) pi^2 L bc1; CRT (A.12): Tr R = -16 pi l1 / (G g).
    # With 16 pi G = 1: 1/G = 16 pi, so -256 pi^2 l1 = -32 sqrt(3) pi^2 bc1 => l1 = sqrt(3) bc1 / 8!
    # Tr R^3: 4 pi L^3 / (9 G) * (1 - 12 l1 g^2 + 4 l2 g^2) = 64 pi^2 L^3 / 9 - 32 sqrt(3) pi^2 L (bc1 + 6 bc2) / 3
    # => -12 l1 + 4 l2 = -3 sqrt(3)/2 (bc1 + 6 bc2) => 4 l2 = -9 sqrt(3) bc2!
    mu_b = s3 * bc1 / I(16)
    require_eq(w_bdrv[0], -9 * s3 * bc2 * g2, "BDRV dR_final = 4 l2 g^2")
    require_eq(w_bdrv[1] - w_bdrv[0], s3 * bc1 * g2, "BDRV dF - dR = 8 l1 g^2")
    require_eq(w_bdrv[2], mu_b, "BDRV c3")
    require_eq(w_bdrv[3], -mu_b, "BDRV c6")
    require_eq(w_bdrv[4], R(5, 24) * mu_b, "BDRV tc7 (mod F^F)")
    require_eq(w_bdrv[5], -R(3, 2) * mu_b, "BDRV tc8 (mod F^F)")
    require_eq(2 * w_bdrv[4] + w_bdrv[5], -R(13, 12) * mu_b, "BDRV 2 tc7 + tc8")
    require_eq(R(13, 24) - R(5, 24), R(1, 3), "BDRV-CRT tc7 diff")
    require_eq(-R(13, 6) - (-R(3, 2)), -R(2, 3), "BDRV-CRT tc8 diff")
    # Check c_0 = 0, tilde c_0, hat c_0
    require_zero(R(33, 4) - R(3, 2) * (-1) + 9 * (-R(13, 12)), "SUGRA c_0 = 0")
    tc0_sug = R(1, 64) * (k2 - 8) * ((72 - 21 * k2) - 8 * (k2 - 4))
    require_eq(tc0_sug, -R(1, 64) * (k2 - 8) * (29 * k2 - 104), "SUGRA tilde c_0")
    require_eq(rat_limit_inf(tc0_sug / k2 ** 2, k2), -R(29, 64), "SUGRA hat c_0")

    # Full-bulk 1D reduced action for D = 5 static spherically symmetric RN-AdS_5
    r = sp.symbols("r", positive=True)
    L, M, Q, eps = sp.symbols("L M Q eps")
    c3, c6, tc7, tc8 = sp.symbols("c3 c6 tc7 tc8")
    Nf = sp.Function("Nf")(r)
    ff = sp.Function("ff")(r)
    Pf = sp.Function("Pf")(r)
    A_m = Nf ** 2 * ff
    Ap, App = sp.diff(A_m, r), sp.diff(A_m, r, 2)
    Bp = sp.diff(ff, r)
    K01 = sp.cancel(-(ff * App / (2 * A_m) - ff * Ap ** 2 / (4 * A_m ** 2)
                      + Bp * Ap / (4 * A_m)))
    K0i = sp.cancel(-ff * Ap / (2 * r * A_m))
    K1i = -Bp / (2 * r)
    Kij = (I(1) - ff) / r ** 2
    R0 = K01 + 3 * K0i
    R1 = K01 + 3 * K1i
    Ri = K0i + K1i + 2 * Kij
    Rsc = R0 + R1 + 3 * Ri
    Ric2 = R0 ** 2 + R1 ** 2 + 3 * Ri ** 2
    Riem2 = 4 * (K01 ** 2 + 3 * K0i ** 2 + 3 * K1i ** 2 + 3 * Kij ** 2)
    Eh = sp.diff(Pf, r) / Nf
    F2 = -2 * Eh ** 2
    RicF2 = -(R0 + R1) * Eh ** 2
    RiemF2 = -4 * K01 * Eh ** 2
    C2 = Riem2 - R(4, 3) * Ric2 + R(1, 6) * Rsc ** 2
    CF2 = RiemF2 - R(4, 3) * RicF2 + R(1, 6) * Rsc * F2
    vol = Nf * r ** 3
    L0 = vol * (R(1, 2) * (Rsc + 12 / L ** 2) - R(1, 4) * F2)
    L4 = vol * (c3 * C2 + c6 * CF2 + tc7 * 4 * Eh ** 4 + tc8 * 2 * Eh ** 4)

    def el(lag, fn):
        return (sp.diff(lag, fn)
                - sp.diff(sp.diff(lag, sp.diff(fn, r)), r)
                + sp.diff(sp.diff(lag, sp.diff(fn, r, 2)), r, 2))

    f0 = I(1) + r ** 2 / L ** 2 - 2 * M / r ** 2 + Q ** 2 / r ** 4
    s32 = sp.sqrt(R(3, 2))
    Psi0 = s32 * Q / r ** 2
    subs0 = {Nf: I(1), ff: f0, Pf: Psi0}
    require_eq(C2.subs(subs0).doit(), 18 * (4 * M * r ** 2 - 5 * Q ** 2) ** 2 / r ** 12,
               "RN-AdS5 C^2")
    require_eq(CF2.subs(subs0).doit(), -36 * Q ** 2 * (4 * M * r ** 2 - 5 * Q ** 2) / r ** 12,
               "RN-AdS5 C F^2")
    EL_N0 = sp.cancel(el(L0, Nf))
    EL_f0 = sp.cancel(el(L0, ff))
    require_eq(EL_f0, R(3, 2) * r ** 2 * sp.diff(Nf, r), "EL_f0")
    require_zero(EL_N0.subs(subs0).doit(), "EL_N0 on RN-AdS5")

    # Verify the explicit O(eps) solution (dN, df, dPsi) directly in all 3 EL eqs!
    dN = (20 * c3 + 4 * c6) * Q ** 2 / r ** 6
    df = (
        c3 * ((16 * M ** 2 - 80 * Q ** 2) / r ** 6 - 120 * Q ** 2 / (L ** 2 * r ** 4)
              + 96 * M * Q ** 2 / r ** 8 - R(75, 2) * Q ** 4 / r ** 10)
        + c6 * (-24 * Q ** 2 / (L ** 2 * r ** 4) - 16 * Q ** 2 / r ** 6
                + 32 * M * Q ** 2 / r ** 8 - 15 * Q ** 4 / r ** 10)
        - 6 * (2 * tc7 + tc8) * Q ** 4 / r ** 10
    )
    dPsi = s32 * Q * (
        5 * c3 * Q ** 2 / r ** 8
        + 2 * c6 * (8 * M * r ** 2 - 7 * Q ** 2) / r ** 8
        - 12 * (2 * tc7 + tc8) * Q ** 2 / r ** 8
    )
    S_Psi = sp.cancel(sp.diff(L4, sp.diff(Pf, r)).subs(subs0).doit())
    S_N = sp.cancel(el(L4, Nf).subs(subs0).doit())
    S_f = sp.cancel(el(L4, ff).subs(subs0).doit())
    subs1 = {Nf: I(1) + eps * dN, ff: f0 + eps * df, Pf: Psi0 + eps * dPsi}
    require_zero(
        sp.diff(sp.diff(L0, sp.diff(Pf, r)).subs(subs1).doit(), eps).subs(eps, I(0)) + S_Psi,
        "bulk EL_Psi (fixed Q)",
    )
    require_zero(
        sp.diff(EL_f0.subs(subs1).doit(), eps).subs(eps, I(0)) + S_f,
        "bulk EL_f",
    )
    require_zero(
        sp.diff(EL_N0.subs(subs1).doit(), eps).subs(eps, I(0)) + S_N,
        "bulk EL_N",
    )

    # Extremality at r_H = 1, 1/L^2 = vs
    vs = sp.symbols("vs", positive=True)
    M0 = I(1) + R(3, 2) * vs
    Q0_sq = I(1) + 2 * vs
    sig_v = I(1) + 3 * vs

    def eval_ext(expr):
        e = sp.expand(expr.subs(r, I(1)).subs({L ** 2: I(1) / vs, M: M0}))
        return sp.cancel(e.subs(Q ** 2, Q0_sq))

    df1 = eval_ext(df)
    dfp1 = eval_ext(sp.diff(df, r))
    dfpp1 = eval_ext(sp.diff(df, r, 2))
    dQ2 = sp.cancel(df1 + dfp1 / I(2))
    dM_W = sp.cancel(df1 + dfp1 / I(4))
    dM_ADT = sp.cancel(dM_W + 16 * c3 * vs * M0)
    require_eq(
        dQ2,
        -2 * c3 * (4 * vs + 1) * (12 * vs + 5) - 4 * c6 * (2 * vs + 1)
        + 24 * (2 * tc7 + tc8) * (2 * vs + 1) ** 2,
        "dQ2 Weyl",
    )
    require_eq(
        dM_W,
        -R(1, 4) * c3 * (324 * vs ** 2 + 220 * vs + 31)
        - R(3, 2) * c6 * (2 * vs + 1) ** 2
        + 9 * (2 * tc7 + tc8) * (2 * vs + 1) ** 2,
        "dM_W Weyl",
    )
    require_eq(
        dM_ADT,
        -R(1, 4) * c3 * (228 * vs ** 2 + 156 * vs + 31)
        - R(3, 2) * c6 * (2 * vs + 1) ** 2
        + 9 * (2 * tc7 + tc8) * (2 * vs + 1) ** 2,
        "dM_ADT Weyl",
    )
    # Match near-horizon B_NH and E_NH^2 to Suite 1 NH shifts!
    dB_bulk = R(1, 2) * (-12 * dM_W + 20 * dQ2 + dfpp1)
    dL2_weyl = (
        c3 * (sh_d5["c3"][0] - R(4, 3) * sh_d5["c2"][0] + R(1, 6) * sh_d5["c1"][0])
        + c6 * (sh_d5["c6"][0] - R(4, 3) * sh_d5["c5"][0] + R(1, 6) * sh_d5["c4"][0])
        + tc7 * sh_d5["c7"][0] + tc8 * sh_d5["c8"][0]
    ).subs(sig, sig_v)
    dE2_weyl = (
        c3 * (sh_d5["c3"][1] - R(4, 3) * sh_d5["c2"][1] + R(1, 6) * sh_d5["c1"][1])
        + c6 * (sh_d5["c6"][1] - R(4, 3) * sh_d5["c5"][1] + R(1, 6) * sh_d5["c4"][1])
        + tc7 * sh_d5["c7"][1] + tc8 * sh_d5["c8"][1]
    ).subs(sig, sig_v)
    require_eq(dB_bulk, -16 * sig_v ** 2 * dL2_weyl, "bulk dB_NH == NH")
    # E_hat(1) = -Psi'(1)/N(1); E0^2 = 6 Q0^2
    dlnE_bulk = dQ2 / (2 * Q0_sq) + eval_ext(sp.diff(dPsi, r) / sp.diff(Psi0, r) - dN)
    require_eq(2 * 6 * Q0_sq * dlnE_bulk, dE2_weyl, "bulk dE_NH^2 == NH")

    # Reall-Santos, CRT I_4, T = 0 first law, Sen = Wald entropy
    L4_0 = sp.expand(L4.subs(subs0).doit())
    I4 = -int_laurent(L4_0, r).subs(r, I(1))
    dM_RS = eval_ext(-I4 / I(3))
    drH_QW = -dQ2 / (4 * (1 + 3 * vs))
    require_eq(dM_ADT + 2 * (1 + 3 * vs) * drH_QW, dM_RS, "M_ADT == Reall-Santos")
    dlnPhi_W = sp.cancel(dQ2 / (2 * Q0_sq) + eval_ext(dPsi / (s32 * Q)))
    require_eq(dlnPhi_W, -4 * c3 * vs * (7 * vs + 3) / (2 * vs + 1) - 4 * c6 * vs,
               "dPhi_W / Phi0")
    # T = 0 first law: dM_RS(r_H) = r_H^0 * dM_RS(vs * r_H^2) (since M ~ r_H^2, eps/r_H^2)
    rH_s = sp.symbols("rH_s")
    dM_RS_r = dM_RS.subs(vs, vs * rH_s ** 2)
    dlnPhi_fixQ = dlnPhi_W + (2 * vs / (1 + 2 * vs)) * drH_QW
    require_eq(
        sp.diff(dM_RS_r, rH_s).subs(rH_s, I(1)),
        2 * (1 + 3 * vs) * dlnPhi_fixQ,
        "RN-AdS5 Weyl T=0 first law",
    )
    # Wald vs Sen entropy
    K01_s = sp.symbols("K01_s")
    E0_sq = 6 * (1 + 2 * vs)
    R_s = 2 * K01_s + 6
    C2_s = 4 * (K01_s ** 2 + 3) - R(4, 3) * (2 * K01_s ** 2 + 12) + R(1, 6) * R_s ** 2
    CF2_s = (-4 * K01_s * E0_sq - R(4, 3) * (-2 * K01_s * E0_sq)
             + R(1, 6) * R_s * (-2 * E0_sq))
    dS_wald = sp.cancel(sp.diff(c3 * C2_s + c6 * CF2_s, K01_s).subs(K01_s, -4 * sig_v))
    Lbg4_0 = (c3 * C2_s + c6 * CF2_s + (2 * tc7 + tc8) * 2 * E0_sq ** 2).subs(
        K01_s, -4 * sig_v
    ) / (4 * sig_v)
    dS_sen = sp.cancel(-Lbg4_0 - 3 * drH_QW)
    require_eq(dS_wald, -12 * c3 * (4 * vs + 1) - 12 * c6 * (2 * vs + 1), "dS_wald")
    require_eq(dS_sen, dS_wald, "Sen == Wald RN-AdS5")

    # SUGRA specialization & CRT Eq. (4.23) at a = 0, g = 1
    sugra = {c3: I(1), c6: I(-1), tc7: R(13, 24), tc8: -R(13, 6)}
    require_eq(dQ2.subs(sugra), -8 * (5 * vs + 2) ** 2, "SUGRA dQ2")
    require_eq(dM_W.subs(sugra), -2 * (57 * vs ** 2 + 44 * vs + 8), "SUGRA dM_W")
    require_eq(dM_ADT.subs(sugra), -2 * (45 * vs ** 2 + 36 * vs + 8), "SUGRA dM_ADT")
    require_eq(dM_RS.subs(sugra), 2 * vs * (5 * vs + 4), "SUGRA dM_ADT|_QW")
    require_eq(dS_wald.subs(sugra), -24 * vs, "SUGRA dS/S0")
    require_eq(dlnPhi_W.subs(sugra), -4 * vs * (5 * vs + 2) / (2 * vs + 1), "SUGRA dPhi_W")
    require_eq(
        -I4.subs(sugra) / I(8) - 3 * Q ** 2 / L ** 2,
        -3 * Q ** 2 / L ** 2 - 9 * M ** 2 + 12 * M * Q ** 2 - 3 * Q ** 4,
        "CRT (4.23) a=0 from bulk I_4",
    )

    # Independent thermodynamics from CRT (4.23) at a = 0, g = 1 (units of a_CFT = 1)
    rp, qc = sp.symbols("rp qc", positive=True)
    mc = (rp ** 4 * (1 + rp ** 2) + qc ** 2) / (2 * rp ** 2)
    Tc = (rp ** 4 * (1 + 2 * rp ** 2) - qc ** 2) / (2 * sp.pi * rp ** 5)
    Phic = s3 * qc / rp ** 2
    W0c = 2 * (mc - rp ** 4 - qc ** 2 / rp ** 2)
    W1c = (-3 * qc ** 2 / rp ** 2 - 9 * mc ** 2 / rp ** 4
           + 12 * mc * qc ** 2 / rp ** 6 - 3 * qc ** 4 / rp ** 8)
    Wc = W0c + eps * W1c
    JT = sp.Matrix([[sp.diff(Tc, rp), sp.diff(Tc, qc)],
                    [sp.diff(Phic, rp), sp.diff(Phic, qc)]])
    dWc = sp.Matrix([sp.diff(Wc, rp), sp.diff(Wc, qc)])
    SQ = -(exact_inv(JT.T, "CRT RN JT.T", det_method="berkowitz") * dWc)
    q_ext = rp ** 2 * sp.sqrt(1 + 2 * rp ** 2)
    W_ext = sp.cancel(Wc.subs(qc, q_ext))
    S_ext = sp.cancel(SQ[0].subs(qc, q_ext))
    Q_ext = sp.cancel(SQ[1].subs(qc, q_ext))
    E_ext = sp.cancel(W_ext + Phic.subs(qc, q_ext) * Q_ext)
    require_eq(W_ext, -3 * rp ** 4 * (1 + R(3, 4) * eps), "CRT W_ext/a")
    require_eq(S_ext, 4 * sp.pi * rp ** 3 + eps * R(3, 2) * sp.pi * rp * (5 * rp ** 2 + 4),
               "CRT S_ext/a")
    require_eq(Q_ext, 2 * s3 * rp ** 2 * sp.sqrt(1 + 2 * rp ** 2) * (1 + R(3, 4) * eps),
               "CRT Q_ext/a")
    require_eq(E_ext, 3 * rp ** 2 * (2 + 3 * rp ** 2) * (1 + R(3, 4) * eps),
               "CRT E_ext/a")
    # Check d(E/Q)|_{Phi_R} = 0 and dln(S/a)|_{Q_R/a} > 0
    dlnS_Phi = sp.cancel(sp.diff(S_ext, eps) / S_ext.subs(eps, I(0))).subs(rp ** 2, vs)
    dlnQ_Phi = R(3, 4)
    dlnE_Phi = R(3, 4)
    dlnW_Phi = R(3, 4)
    dlnS0_dlnr = I(3)
    dlnQ0_dlnr = 2 * (1 + 3 * vs) / (1 + 2 * vs)
    dlnE0_dlnr = 4 * (1 + 3 * vs) / (2 + 3 * vs)
    dlnW0_dlnr = I(4)
    dlnS_fixQa = sp.cancel(dlnS_Phi - dlnS0_dlnr * dlnQ_Phi / dlnQ0_dlnr)
    require_eq(dlnS_fixQa, 3 * (9 * vs ** 2 + 14 * vs + 4) / (8 * vs * (3 * vs + 1)),
               "CRT dln(S/a)|_{Q_R/a}")

    # Cross-check CRT vs 1D ODE (eps = 16 mu vs => mu/r_H^2 = eps/(16 vs))
    drH_PhiR_ode = sp.cancel(
        -(dlnPhi_W.subs(sugra) - 8 * vs) * (1 + 2 * vs) / (2 * vs) / (16 * vs)
    )
    require_eq(drH_PhiR_ode, (9 * vs + 4) / (8 * vs), "drH_PhiR = (9 vs + 4)/(8 vs)")
    require_eq(dS_wald.subs(sugra) / (16 * vs) + 3 * drH_PhiR_ode, dlnS_Phi,
               "ODE vs CRT dlnS|_PhiR")
    require_eq(
        (dQ2.subs(sugra) / (2 * Q0_sq) + 8 * vs) / (16 * vs) + dlnQ0_dlnr * drH_PhiR_ode,
        dlnQ_Phi,
        "ODE vs CRT dlnQ|_PhiR",
    )
    require_eq(
        (dM_ADT.subs(sugra) / M0) / (16 * vs) + dlnE0_dlnr * drH_PhiR_ode,
        dlnE_Phi,
        "ODE vs CRT dlnE|_PhiR",
    )

    # All 22 strictly monotone schemes + non-monotone S_Wald/E
    P1 = 3 * k2 - 16
    P2 = 5 * k2 - 16
    vs_m = (k2 - 8) / I(8)
    dgam_dsig5 = -16 * k2 / (3 * P1 * P2)
    dgam_drH5 = dgam_dsig5 * 6 * vs_m
    hg_rH_w = (
        c3 * (-12 * k2 * (k2 ** 2 - 2 * k2 - 4))
        + c6 * (-2 * k2 * (k2 - 20) * (k2 - 4))
        + (2 * tc7 + tc8) * (-36 * k2 * (k2 - 4) ** 2)
    ) / (P1 * P2)
    K_rH_W = sp.cancel(hg_rH_w.subs(sugra) / (16 * vs_m))
    K_PhiR = sp.cancel(K_rH_W + dgam_drH5 * drH_PhiR_ode.subs(vs, vs_m))

    def K_from_Phi(dlnX_Phi, dlnX0_dlnr):
        return sp.cancel(K_PhiR - dgam_drH5 * (dlnX_Phi / dlnX0_dlnr).subs(vs, vs_m))

    # Note: c/a = 1 + eps (t = 1); Tr R^3 / a = (32/9)(1 - 3/2 eps) (t = -3/2);
    # F-theory: a = (Delta/4) N^2 (1 + 2 eps) => N^2 / a ~ 1 - 2 eps (t = -2).
    # E_tot = E + (3/4) a => d(E_tot/c)|_Phi = (3/4 - 1) E0 - 3/4, d(E_tot0)/dlnr = E0 dlnE0_dlnr.
    E0_v = 3 * vs * (2 + 3 * vs)
    d5 = {f"c{i}": sp.cancel(hg_all[f"c{i}"].subs(n, I(2))) for i in range(1, 9)}

    def K_basis(cv):
        hg_b = (sum(cv[i] * d5[f"c{i + 1}"] for i in range(8))
                + dgam_dsig5 * (-4 * (10 * cv[0] + 2 * cv[1] + cv[2]) * vs_m ** 2))
        return sp.cancel(hg_b / (16 * vs_m))

    K_GB = K_basis((I(1), I(-4), I(1), -R(1, 6), R(4, 3), I(-1), I(0), R(1, 2)))
    K_Riem = K_basis((I(0), I(0), I(1), I(0), I(0), I(-1), R(5, 9), -R(13, 6)))
    # Also verify K_GB and K_Riem via field-redef s_NH - s_AdS from Weyl!
    # g_W = g_B + eps (r1 R g + r2 R_{mn} + r3 F^2 g + r4 F^2_{mn})
    # In D = 5: dc1 = 3/4 r1 + 1/4 r2, dc2 = -1/2 r2,
    #   dc4 = -1/8 r1 - 1/8 r2 + 3/4 r3 + 1/4 r4, dc5 = 1/2 r2 - 1/2 r4.
    for bname, (b1, b2, b4, b5), K_ref in (
        ("GB", (R(5, 6), -R(8, 3), I(0), I(0)), K_GB),
        ("Riem", (-R(1, 6), R(4, 3), R(1, 6), -R(4, 3)), K_Riem),
    ):
        rr2 = -2 * b2
        rr1 = R(4, 3) * (b1 - rr2 / I(4))
        rr4 = rr2 - 2 * b5
        rr3 = R(4, 3) * (b4 + rr1 / I(8) + rr2 / I(8) - rr4 / I(4))
        sm = 1 + 3 * vs_m
        s_nh = rr1 * (-8 * sm + 6) + rr2 * 2 + rr3 * (-12 * (1 + 2 * vs_m))
        s_ads = -4 * vs_m * (5 * rr1 + rr2)
        # rH_W / L_W = (rH_B / L_B) * (1 + (s_nh - s_ads)/2)
        require_eq(K_rH_W + dgam_drH5 * (s_nh - s_ads) / (32 * vs_m), K_ref,
                   f"{bname} s_NH - s_AdS")

    expected_22 = [
        ("r_H/L (Weyl)", K_rH_W, k2 * (29 * k2 - 104) / (2 * P1 * P2), R(4965, 3422), R(29, 30)),
        ("r_H/L_eff (GB)", K_GB, k2 * (17 * k2 - 56) / (2 * P1 * P2), R(2985, 3422), R(17, 30)),
        ("r_H/L_eff (Riem)", K_Riem, k2 * (95 * k2 - 344) / (6 * P1 * P2), R(5405, 3422), R(19, 18)),
        ("Phi_R", K_PhiR, 2 * k2 / P1, R(30, 29), R(2, 3)),
        ("E/(g Q_R)", K_from_Phi(dlnE_Phi - dlnQ_Phi, dlnE0_dlnr - dlnQ0_dlnr),
         2 * k2 / P1, R(30, 29), R(2, 3)),
        ("Phi_W", K_from_Phi(R(1, 2), 2 * vs / (1 + 2 * vs)),
         4 * k2 * (3 * k2 - 10) / (P1 * P2), R(2100, 1711), R(4, 5)),
        ("S_Wald/a", K_from_Phi(dlnS_Phi, dlnS0_dlnr),
         k2 * (25 * k2 - 72) / (2 * P1 * P2), R(4545, 3422), R(5, 6)),
        ("S_Wald/c", K_from_Phi(dlnS_Phi - 1, dlnS0_dlnr),
         k2 * (67 * k2 - 152) / (6 * P1 * P2), R(4265, 3422), R(67, 90)),
        ("S_Wald/N^2", K_from_Phi(dlnS_Phi + 2, dlnS0_dlnr),
         k2 * (91 * k2 - 344) / (6 * P1 * P2), R(5105, 3422), R(91, 90)),
        ("Q_R/a", K_from_Phi(dlnQ_Phi, dlnQ0_dlnr),
         k2 * (33 * k2 ** 2 - 292 * k2 + 608) / (P1 ** 2 * P2), R(54795, 49619), R(11, 15)),
        ("Q_R/c", K_from_Phi(dlnQ_Phi - 1, dlnQ0_dlnr),
         k2 * (29 * k2 ** 2 - 244 * k2 + 480) / (P1 ** 2 * P2), R(50175, 49619), R(29, 45)),
        ("Q_W/L^2", K_from_Phi(dlnQ_Phi - R(1, 2), dlnQ0_dlnr),
         k2 * (31 * k2 ** 2 - 268 * k2 + 544) / (P1 ** 2 * P2), R(52485, 49619), R(31, 45)),
        ("Q_R/TrR^3", K_from_Phi(dlnQ_Phi + R(3, 2), dlnQ0_dlnr),
         k2 * (39 * k2 ** 2 - 364 * k2 + 800) / (P1 ** 2 * P2), R(61725, 49619), R(13, 15)),
        ("Q_R/N^2", K_from_Phi(dlnQ_Phi + 2, dlnQ0_dlnr),
         k2 * (41 * k2 ** 2 - 388 * k2 + 864) / (P1 ** 2 * P2), R(64035, 49619), R(41, 45)),
        ("E/a", K_from_Phi(dlnE_Phi, dlnE0_dlnr),
         k2 * (129 * k2 ** 2 - 1120 * k2 + 2240) / (4 * P1 ** 2 * P2),
         R(216975, 198476), R(43, 60)),
        ("E/c", K_from_Phi(dlnE_Phi - 1, dlnE0_dlnr),
         k2 * (117 * k2 ** 2 - 992 * k2 + 1984) / (4 * P1 ** 2 * P2),
         R(201435, 198476), R(13, 20)),
        ("E_tot/c", K_from_Phi(-R(1, 4) * E0_v - R(3, 4), E0_v * dlnE0_dlnr),
         k2 * (117 * k2 ** 2 - 992 * k2 + 1920) / (4 * P1 ** 2 * P2),
         R(200475, 198476), R(13, 20)),
        ("E/TrR^3", K_from_Phi(dlnE_Phi + R(3, 2), dlnE0_dlnr),
         k2 * (147 * k2 ** 2 - 1312 * k2 + 2624) / (4 * P1 ** 2 * P2),
         R(240285, 198476), R(49, 60)),
        ("E/N^2", K_from_Phi(dlnE_Phi + 2, dlnE0_dlnr),
         k2 * (153 * k2 ** 2 - 1376 * k2 + 2752) / (4 * P1 ** 2 * P2),
         R(248055, 198476), R(17, 20)),
        ("W_ext/a", K_from_Phi(dlnW_Phi, dlnW0_dlnr),
         k2 * (43 * k2 - 152) / (4 * P1 * P2), R(255, 236), R(43, 60)),
        ("W_ext/c", K_from_Phi(dlnW_Phi - 1, dlnW0_dlnr),
         3 * k2 * (13 * k2 - 40) / (4 * P1 * P2), R(6975, 6844), R(13, 20)),
        ("S_Wald/Q_R", K_from_Phi(dlnS_Phi - dlnQ_Phi, dlnS0_dlnr - dlnQ0_dlnr),
         k2 * (9 * k2 ** 2 + 68 * k2 - 352) / (8 * P1 * P2), R(40395, 13688), None),
    ]
    require(len(expected_22) == 22, "22 monotone schemes")
    u_p = sp.symbols("u_p")
    # Also verify strict monotonicity of E/(g Q_R) and S_Wald/Q_R for all vs > 0
    require_eq(dlnE0_dlnr - dlnQ0_dlnr, 2 * vs * (1 + 3 * vs) / ((1 + 2 * vs) * (2 + 3 * vs)),
               "E/Q monotone")
    require_eq(dlnS0_dlnr - dlnQ0_dlnr, I(1) / (1 + 2 * vs), "S/Q monotone")
    for nm, K_val, K_exp, v15, vinf in expected_22:
        require_eq(K_val, K_exp, f"K_{nm} formula")
        require_eq(K_exp.subs(k2, I(15)), v15, f"K_{nm}(ell=3)")
        require_pos_rat(v15, f"K_{nm}(ell=3) > 0")
        num, den = sp.fraction(sp.cancel(K_exp.subs(k2, 15 + u_p)))
        require_pos_poly(num, [u_p], f"K_{nm} num > 0 for k2>=15")
        require_pos_poly(den, [u_p], f"K_{nm} den > 0 for k2>=15")
        if vinf is not None:
            require_eq(rat_limit_inf(K_exp, k2), vinf, f"K_{nm}(inf)")
            require_pos_rat(vinf, f"K_{nm}(inf) > 0")
        else:
            require_eq(rat_limit_inf(K_exp / k2, k2), R(3, 40), "K_{S/Q}/k2 -> 3/40")

    # General normalization thresholds X / (a (1 + t eps))
    t_s = sp.symbols("t_s")
    tE = (129 * k2 ** 2 - 1120 * k2 + 2240) / (4 * (k2 - 8) * (3 * k2 - 8))
    tQ = (33 * k2 ** 2 - 292 * k2 + 608) / (4 * (k2 - 8) * (k2 - 4))
    require_zero(K_from_Phi(dlnE_Phi - t_s, dlnE0_dlnr).subs(t_s, tE), "t_*(E)")
    require_zero(K_from_Phi(dlnQ_Phi - t_s, dlnQ0_dlnr).subs(t_s, tQ), "t_*(Q)")
    require_eq(tE.subs(k2, I(15)), R(14465, 1036), "t_*(E) ell=3")
    require_eq(rat_limit_inf(tE, k2), R(43, 4), "t_*(E) inf")
    require_eq(tQ.subs(k2, I(15)), R(3653, 308), "t_*(Q) ell=3")
    require_eq(rat_limit_inf(tQ, k2), R(33, 4), "t_*(Q) inf")
    # Verify t_*(E) > 43/4 and t_*(Q) > 33/4 for all k2 >= 15
    for nm, diff_t in (("tE", tE - R(43, 4)), ("tQ", tQ - R(33, 4))):
        num, den = sp.fraction(sp.cancel(diff_t.subs(k2, 15 + u_p)))
        require_pos_poly(num, [u_p], f"{nm} > inf num")
        require_pos_poly(den, [u_p], f"{nm} > inf den")

    # Non-monotone S_Wald / E (turns over at vs = 2/3, k2 = 40/3)
    require_eq(dlnS0_dlnr - dlnE0_dlnr, (2 - 3 * vs) / (2 + 3 * vs), "S/E turnover")
    K_SE = K_from_Phi(dlnS_Phi - dlnE_Phi, dlnS0_dlnr - dlnE0_dlnr)
    K_SE_exp = k2 * (33 * k2 ** 2 - 992 * k2 + 2752) / (2 * (3 * k2 - 40) * P1 * P2)
    require_eq(K_SE, K_SE_exp, "K_{S/E}")
    require_eq(K_SE_exp.subs(k2, I(15)), R(-14109, 3422), "K_{S/E}(ell=3)")
    require_eq(K_SE_exp.subs(k2, I(24)), R(-12, 91), "K_{S/E}(ell=4)")
    require_eq(K_SE_exp.subs(k2, I(35)), R(19733, 122642), "K_{S/E}(ell=5)")
    require_neg_rat(K_SE_exp.subs(k2, I(15)), "K_{S/E}(ell=3) < 0")
    require_neg_rat(K_SE_exp.subs(k2, I(24)), "K_{S/E}(ell=4) < 0")
    num_se, den_se = sp.fraction(sp.cancel(K_SE_exp.subs(k2, 35 + u_p)))
    require_pos_poly(num_se, [u_p], "K_{S/E} num > 0 for ell>=5")
    require_pos_poly(den_se, [u_p], "K_{S/E} den > 0 for ell>=5")
    require_eq(rat_limit_inf(K_SE_exp, k2), R(11, 30), "K_{S/E}(inf)")

    # F-theory central charges (AT Eq. 5.1, BDRV Eq. 13) and D_4 scaling exponents
    N_s = sp.symbols("N_s")
    for n7, Del in ((2, R(6, 5)), (3, R(4, 3)), (4, R(3, 2)), (6, I(2)),
                    (8, I(3)), (9, I(4)), (10, I(6))):
        require_eq(R(12, 12 - n7), Del, f"Delta(n7={n7})")
        a_f = Del * N_s ** 2 / I(4) + (Del - 1) * N_s / I(2) - R(1, 24)
        c_f = Del * N_s ** 2 / I(4) + 3 * (Del - 1) * N_s / I(4) - R(1, 12)
        require_eq(R(16, 9) * (5 * a_f - 3 * c_f),
                   8 * Del * N_s ** 2 / I(9) + 4 * (Del - 1) * N_s / I(9) + R(2, 27),
                   f"F-th TrR^3 n7={n7}")
        require_eq(16 * (a_f - c_f), 4 * (1 - Del) * N_s + R(2, 3), f"F-th TrR n7={n7}")
        require_eq(rat_limit_inf(N_s * (c_f - a_f) / c_f, N_s), (Del - 1) / Del,
                   f"F-th eps*N n7={n7}")
        # Check a / ((Delta/4) N^2) = 1 + 2 eps + O(N^{-2})
        require_eq(rat_limit_inf(N_s * (a_f / (Del * N_s ** 2 / I(4)) - 1), N_s),
                   2 * (Del - 1) / Del, f"F-th a/N^2 t=-2 n7={n7}")
    # D_4: L^4 = 8 pi g_s N l_s^4 from 16 pi G_10 = (2 pi)^7 g_s^2 l_s^8, Vol(S^5/Z_2) = pi^3/2
    gs, ls = sp.symbols("gs ls")
    G10 = (2 * sp.pi) ** 7 * gs ** 2 * ls ** 8 / (16 * sp.pi)
    L4_d4 = 8 * sp.pi * gs * N_s * ls ** 4
    require_eq(sp.pi * L4_d4 ** 2 * (sp.pi ** 3 / I(2)) / (8 * G10), N_s ** 2 / I(2),
               "D_4 L^4 = 8 pi g_s N l_s^4")
    # Scaling exponents of N at g_s = N^{-1/6}, lambda = N^{5/6}
    e_gs, e_lam = F(-1, 6), F(5, 6)
    e_Ms = e_lam / 4  # M_s L = lambda^{1/4} = N^{5/24}
    e_Mpl5 = F(2, 3)  # kappa_5 / L^3 ~ N^{-2} => M_Pl,5 L ~ N^{2/3}
    e_Mpl10 = F(1, 4)  # kappa_10 / L^8 ~ N^{-2} => M_Pl,10 L ~ N^{1/4}
    for nm, val, exp_v in (
        ("bulk tree R^4", -F(3, 2) * e_lam, F(-5, 4)),
        ("bulk 1-loop R^4", F(1, 2) * e_lam - 2, F(-19, 12)),
        ("brane alpha'^3", -1 - F(1, 2) * e_lam, F(-17, 12)),
        ("brane alpha'^4", -1 - e_lam, F(-11, 6)),
        ("brane 1-loop alpha'^2", e_gs - 1, F(-7, 6)),
        ("D=5 bound at M_Pl,5", -2 + e_Mpl5, F(-4, 3)),
        ("D=5 bound at M_s", -2 + e_Ms, F(-43, 24)),
        ("D=5 bound at 1/L", F(-2), F(-2)),
    ):
        require_eq(val, exp_v, f"D_4 exp {nm}")
        require(val < F(-1), f"D_4 exp {nm} < -1")
    require_eq(-2 + 6 * e_Mpl10, F(-1, 2), "D=10 bound at M_Pl,10")
    require_eq(-2 + 6 * e_Ms, F(-3, 4), "D=10 bound at M_s")
    require_eq(F(3, 2) * e_gs - F(1, 2), F(-3, 4), "D=10 g_s^{3/2} N^{-1/2}")
    # BBBW sign of a - c ~ (4 - sqrt(1 + 3 z^2))
    require_pos_rat(16 - (1 + 3 * 1 ** 2), "BBBW z=1: a > c")
    require_zero(16 - (1 + 3 * 5), "BBBW z^2=5: a = c")
    require_neg_rat(16 - (1 + 3 * 3 ** 2), "BBBW z=3: c > a")

    # AdS_2 BF bounds in 5D minimal gauged SUGRA (RN-AdS_5)
    t_sig, z_s = sp.symbols("t_sig z_s")
    # Eq. (3.8) bracket at n = 2 (D = 5), normalized by (n+1) n^4 sig^2 = 48 sig^2
    br_38_d5 = (
        3 * (4 * sig * z_s - k2) ** 2
        - 96 * sig ** 2 * z_s
        - 8 * k2 * (sig + 2)
    ) / (48 * sig ** 2)
    require_eq(
        br_38_d5,
        (z_s - 1 - k2 / (4 * sig)) ** 2 - (I(1) + k2 * (1 + 2 * sig) / (3 * sig ** 2)),
        "D=5 scalar Eq. (3.8) == CdRT (E.3)",
    )
    s_bf = (5 + k2 / sig) ** 2 - 16 * (I(1) + k2 * (1 + 2 * sig) / (3 * sig ** 2))
    require_eq(s_bf, 16 * br_38_d5.subs(z_s, -R(1, 4)), "D=5 scalar BF == 16*Eq(3.8)(-1/4)")
    require_eq(s_bf, (3 * k2 ** 2 - (2 * sig + 16) * k2 + 27 * sig ** 2) / (3 * sig ** 2),
               "D=5 scalar BF")
    require_eq(
        s_bf,
        ((3 * k2 - sig - 8) ** 2 + 16 * (sig - 1) * (5 * sig + 4)) / (9 * sig ** 2),
        "D=5 scalar BF completed square",
    )
    require_pos_poly(
        (16 * (sig - 1) * (5 * sig + 4)).subs(sig, 1 + t_sig),
        [t_sig],
        "D=5 scalar BF remainder > 0 for sig > 1",
        strict_const=False,
    )
    require_eq(s_bf.subs(sig, I(1)), (k2 - 3) ** 2, "D=5 scalar BF at sig=1")
    require_zero(s_bf.subs({sig: I(1), k2: I(3)}), "D=5 scalar BF vanishes at sig=1, k2=3")
    require_pos_poly(
        s_bf.subs({sig: I(1), k2: 8 + u_p}),
        [u_p],
        "D=5 scalar BF at sig=1 > 0 for k2 >= 8",
    )
    require_eq(s_bf.subs({sig: I(1), k2: I(8)}), I(25), "D=5 scalar BF sig=1, k2=8 = 25")
    # Flat marginal check: z_{S-} = 0 (1 + 4 z_{S-} = 1) at sig = 1, k2 = 8
    require_eq(br_38_d5.subs({sig: I(1), k2: I(8)}), z_s * (z_s - 6),
               "D=5 scalar flat ell=2 roots 0, 6")
    require_eq(
        (5 + k2 / sig - 4 * sp.sqrt(I(1) + k2 * (1 + 2 * sig) / (3 * sig ** 2))).subs(
            {sig: I(1), k2: I(8)}
        ),
        I(1),
        "D=5 scalar 1+4 z_{S-} = 1 at sig=1, k2=8",
    )
    # Lower multipole ell' = 2 (k2 = 8) at vs_m = 7/8 (sig = 29/8): z_{S-} in (-1/4, 0)
    z_sm_l2 = (I(45) - sp.sqrt(I(2249))) / I(29)
    require_zero(br_38_d5.subs({sig: R(29, 8), k2: I(8), z_s: z_sm_l2}),
                 "D=5 scalar ell'=2 z_{S-} at vs=7/8")
    require_eq(
        (I(1) + 4 * z_sm_l2),
        (5 + k2 / sig - 4 * sp.sqrt(I(1) + k2 * (1 + 2 * sig) / (3 * sig ** 2))).subs(
            {sig: R(29, 8), k2: I(8)}
        ),
        "D=5 scalar ell'=2 1+4 z_{S-} branch",
    )
    require_pos_rat(2249 - 45 ** 2, "D=5 scalar ell'=2 z_{S-} < 0")
    require_pos_rat(209 ** 2 - 16 * 2249, "D=5 scalar ell'=2 z_{S-} > -1/4")
    # Low scalar multipole ell = 1 physical root z = (8 sig + 7) / (4 sig)
    z_l1 = (8 * sig + 7) / (4 * sig)
    require_zero(br_38_d5.subs({k2: I(3), z_s: z_l1}), "D=5 scalar ell=1 S_+ root")
    require_eq(z_l1.subs(sig, I(1)), R(15, 4), "D=5 scalar ell=1 z(sig=1)")
    require_eq(z_l1.subs(sig, R(29, 8)), R(72, 29), "D=5 scalar ell=1 z(sig=29/8)")
    # Vector + CS (NOP) 2x2: u = sqrt((2 sig + 1)/3) >= 1, sig = (3 u^2 - 1)/2
    qv, u_v = sp.symbols("qv u_v")
    sig_u = (3 * u_v ** 2 - 1) / I(2)
    L2_u = I(1) / (4 * sig_u)
    E2_u = 12 * u_v ** 2
    p_vec_0 = (z_s - qv ** 2 / (4 * sig)) * (z_s - (qv ** 2 - 4) / (4 * sig)) - (2 * sig + 1) * z_s / sig
    p_cdrt_v = (z_s - 1 - qv ** 2 / (4 * sig)) ** 2 - (I(1) + qv ** 2 * (1 + 2 * sig) / (4 * sig ** 2))
    require_eq(p_vec_0, p_cdrt_v, "S^3 vector (no CS) == CdRT (E.2)")
    p_vec_cs = (
        (z_s - L2_u * (qv ** 2 - 4 * u_v * qv)) * (z_s - L2_u * (qv ** 2 - 4))
        - L2_u * E2_u * z_s
    )
    sos_bf = (
        (2 * qv ** 2 - 4 * qv * u_v - 3 * u_v ** 2 - 3) ** 2
        + 8 * (u_v ** 2 - 1) * (qv - 3 * u_v) ** 2
    ) / (16 * (3 * u_v ** 2 - 1) ** 2)
    require_eq(p_vec_cs.subs(z_s, -R(1, 4)), sos_bf, "S^3 vector+CS BF SOS")
    require_eq((2 * qv ** 2 - 4 * qv * u_v - 3 * u_v ** 2 - 3).subs(qv, 3 * u_v),
               3 * (u_v ** 2 - 1), "SOS no common zero for u > 1")
    require_eq(sos_bf.subs(u_v, I(1)), (qv - 3) ** 2 * (qv + 1) ** 2 / I(16),
               "SOS flat u=1")
    require_eq(p_vec_cs.subs(qv, I(2)),
               z_s * (z_s - 2 * (3 * u_v ** 2 - 2 * u_v + 1) / (3 * u_v ** 2 - 1)),
               "vector+CS q=+2")
    require_eq(p_vec_cs.subs(qv, I(-2)),
               z_s * (z_s - 2 * (3 * u_v ** 2 + 2 * u_v + 1) / (3 * u_v ** 2 - 1)),
               "vector+CS q=-2")

    # 5D STU neutral vector multiplets (both phi_1 and phi_2)
    p1, p2 = sp.symbols("p1 p2")
    Xs = [
        sp.exp(-p1 / sp.sqrt(I(6)) - p2 / sp.sqrt(I(2))),
        sp.exp(-p1 / sp.sqrt(I(6)) + p2 / sp.sqrt(I(2))),
        sp.exp(2 * p1 / sp.sqrt(I(6))),
    ]
    V_stu = -4 * vs * sum(I(1) / x for x in Xs)
    require_eq(V_stu.subs({p1: I(0), p2: I(0)}), -12 * vs, "STU V0")
    require_eq(sp.diff(V_stu, p1, 2).subs({p1: I(0), p2: I(0)}), -4 * vs, "STU V11")
    require_eq(sp.diff(V_stu, p2, 2).subs({p1: I(0), p2: I(0)}), -4 * vs, "STU V22")
    require_zero(sp.diff(V_stu, p1, p2).subs({p1: I(0), p2: I(0)}), "STU V12")
    u1_v = [sp.diff(sp.log(x), p1).subs({p1: I(0), p2: I(0)}) for x in Xs]
    u2_v = [sp.diff(sp.log(x), p2).subs({p1: I(0), p2: I(0)}) for x in Xs]
    require_eq(sum(a * a for a in u1_v), I(1), "STU |u1|^2")
    require_eq(sum(a * a for a in u2_v), I(1), "STU |u2|^2")
    require_zero(sum(a * b for a, b in zip(u1_v, u2_v)), "STU u1.u2")
    require_zero(sum(u1_v), "STU sum u1")
    require_zero(sum(u2_v), "STU sum u2")
    L2_v = I(1) / (4 * (1 + 3 * vs))
    EI2 = 4 * (1 + 2 * vs)
    det_stu = (z_s / L2_v - k2 + 4 * vs + 2 * EI2) * (L2_v * k2 - z_s) + 4 * EI2 * z_s
    require_eq(det_stu.subs(k2, I(0)), -4 * z_s * ((3 * vs + 1) * z_s - (3 * vs + 2)),
               "STU k2=0")
    require_eq(det_stu.subs({z_s: I(0), vs: vs_m}), 3 * k2 * (k2 - 8) / P1,
               "STU det(z=0, vs_m)")
    # At vs = 7/8 (ell = 3), ell' = 2 (k2 = 8): det_stu(-1/4) = 115/928 > 0 while
    # leading coeff of z_s^2 is -29/2 < 0, so z_- < -1/4 (exact: (69 - sqrt(7001))/58)
    require_eq(det_stu.subs({vs: R(7, 8), k2: I(8), z_s: -R(1, 4)}), R(115, 928),
               "STU ell'=2 at vs=7/8 BF")
    require_zero(det_stu.subs({vs: R(7, 8), k2: I(8),
                               z_s: (69 - sp.sqrt(I(7001))) / I(58)}),
                 "STU ell'=2 root")
    # (69 - sqrt(7001))/58 < -1/4 <=> 167^2 < 4 * 7001 (27889 < 28004)
    require_pos_rat(4 * 7001 - 167 ** 2, "STU ell'=2 z_- < -1/4")
    # At vs = 7/8, ell = 3 (k2 = 15): det_stu(-1/4) = -2013/928 < 0, det_stu(0) > 0 => -1/4 < z_- < 0
    require_eq(det_stu.subs({vs: R(7, 8), k2: I(15), z_s: -R(1, 4)}), R(-2013, 928),
               "STU ell=3 at vs=7/8 BF")

    # Return Weyl-basis ensemble formulas for Suite 6 (1-loop)
    weyl_ens = {
        "r_H": hg_rH_w,
        "S_Wald": sp.cancel(hg_rH_w + dgam_drH5 * (-dS_wald / I(3)).subs(vs, vs_m)),
        "Q_W": sp.cancel(hg_rH_w + dgam_drH5 * drH_QW.subs(vs, vs_m)),
        "M_ADT": sp.cancel(hg_rH_w + dgam_drH5 * (-dM_ADT / (2 * (1 + 3 * vs))).subs(vs, vs_m)),
        "Phi_W": sp.cancel(hg_rH_w + dgam_drH5 * (-dlnPhi_W * (1 + 2 * vs) / (2 * vs)).subs(vs, vs_m)),
    }
    return weyl_ens, (c3, c6, tc7, tc8)


# =========================================================================
# Suite 3: General-D two-derivative EMD + H (Theorem 3)
# =========================================================================

def suite3_emd_h(M0_6x4, syms):
    n, k2, L2s, E2, gam, sig = syms
    al, be, et, m2, M2, Zp, se, z_s = sp.symbols("al be et m2 M2 Zp se z_s")
    L2_e = I(1) / (n ** 2 * se)
    E2_e = n * (n * se + 1)
    M_uu = M0_6x4[:4, :].applyfunc(
        lambda e: sp.cancel(e.subs({L2s: L2_e, E2: E2_e, sig: se}))
    )
    c_R = sp.Matrix([2 * E2_e, 2 * E2_e, I(0), 4 * E2_e * (gam + 1)]) * (-L2_e / I(4))
    c_L = sp.Matrix([2 * E2_e, 2 * E2_e, I(0), 4 * E2_e * (-gam)]) * (-L2_e / I(4))

    # Bianchi identities for the scalar-coupling column (8x6 system)
    g2_s = -I(1) - gam
    require_zero((sp.Matrix([I(2), 2 * g2_s, I(0), I(-1)]).T * c_L)[0], "EMD Bianchi z")
    require_zero((sp.Matrix([I(0), I(0), -2 * k2 / (n + 1), I(0)]).T * c_L)[0], "EMD Bianchi th")

    # Exact rank-1 Schur complement:
    # det(M_emd) = L2_e^2 Dp DH [ det_uu - (q_uu / L2_e) (al^2/Dp + be^2/DH) ]
    det_uu = sp.cancel(M_uu.det(method="domain-ge"))
    adj_uu = M_uu.adjugate()
    prod_chk = (M_uu * adj_uu - det_uu * sp.eye(4)).applyfunc(sp.cancel)
    require(prod_chk == sp.zeros(4), "EMD M_uu * adj == det * I")
    q_over_L2 = sp.cancel((L2_e * E2_e * det_uu / I(2) - (c_R.T * adj_uu * c_L)[0]) / L2_e)

    z_g = gam * (gam + 1)
    q_exp = (
        k2 * (n * se + 1) ** 2 * (k2 - n - 1)
        * ((n + 1) * k2 ** 2 + 2 * k2 * n * ((n - 1) * n * se - 2)
           - (n + 1) * n ** 4 * se ** 2 * z_g * (z_g - 2))
        / (128 * n ** 7 * se ** 5)
    )
    require_eq(q_over_L2, q_exp, "EMD q_uu/L2_e general (n, k2, se, gam)")

    # Cross-check against direct 6x6 determinant at 3 generic rational tuples
    Dp = m2 + Zp * (k2 - z_g * n ** 2 * se)
    DH = M2 + (k2 - z_g * n ** 2 * se)
    M_emd = sp.BlockMatrix([
        [M_uu, al * c_L, be * c_L],
        [al * c_R.T, sp.Matrix([[L2_e * (-Dp + al ** 2 * E2_e / I(2))]]),
         sp.Matrix([[L2_e * al * be * E2_e / I(2)]])],
        [be * c_R.T, sp.Matrix([[L2_e * al * be * E2_e / I(2)]]),
         sp.Matrix([[L2_e * (-DH + be ** 2 * E2_e / I(2))]])],
    ]).as_explicit()
    schur = L2_e ** 2 * Dp * DH * (det_uu - q_exp * (al ** 2 / Dp + be ** 2 / DH))
    for nv, kv, gv in ((2, 8, R(1, 3)), (3, 18, R(-2, 5)), (4, 32, I(0))):
        sub_t = {n: I(nv), k2: I(kv), se: R(3, 2), al: I(1), be: I(2),
                 m2: I(5), M2: I(7), Zp: I(11), gam: gv}
        require_eq(M_emd.subs(sub_t).det(), schur.subs(sub_t),
                   f"EMD 6x6 == Schur n={nv}")

    # Exact A(z), B(z) at k2 = 2 n^2 (ell = n, asymptotically flat)
    Az = ((n + 1) * se * z_s * (se * z_s - 2 * se - 4) - 4 * (n - 1) * (se - 1)) / (2 * (n - 1))
    Bz = (n * se + 1) * (
        n * (n + 1) * se ** 2 * z_s * (z_s - 2) - 4 * (n - 1) * (n * se + n + 2)
    ) / (4 * (n - 1))
    pref = (n - 1) ** 2 * (2 * n + 1) * (n * se + 1) / (16 * n ** 2 * se ** 5)
    require_eq(det_uu.subs(k2, 2 * n ** 2), pref * Az.subs(z_s, z_g), "EMD A(z)")
    require_eq(-q_exp.subs(k2, 2 * n ** 2), pref * Bz.subs(z_s, z_g), "EMD B(z)")
    require_eq(Az.subs(z_s, I(0)), -2 * (se - 1), "EMD A(0)")
    require_eq(Bz.subs(z_s, I(0)), -(n * se + 1) * (n * se + n + 2), "EMD B(0)")

    # Exact marginal IR locus and O(alpha^2) match to CdRT Eq. (4.19)
    dF_dz0 = sp.cancel(sp.diff(Az, z_s).subs({z_s: I(0), se: I(1)}))
    require_eq(dF_dz0, -3 * (n + 1) / (n - 1), "EMD dF/dz|_0")
    F0_ir2 = (n + 1) ** 2 * (I(1) / (2 * m2) - 2 / (m2 + 2 * n ** 2))
    gam_ir2 = sp.cancel(-F0_ir2 / dF_dz0)
    require_eq(gam_ir2, -(3 * m2 - 2 * n ** 2) * (n ** 2 - 1) / (6 * m2 * (m2 + 2 * n ** 2)),
               "EMD gamma_IR / alpha^2")
    require_eq(rat_limit_inf(gam_ir2 * m2, m2), -(n ** 2 - 1) / I(2),
               "EMD m->inf matches c7 = alpha^2/32")
    m2_0 = R(2, 3) * n ** 2
    require_zero(gam_ir2.subs(m2, m2_0), "EMD m2_0 = 2 n^2 / 3")
    dgam_dlnr = sp.cancel(2 * m2_0 * sp.diff(gam_ir2, m2).subs(m2, m2_0))
    require_eq(dgam_dlnr, -3 * (n ** 2 - 1) / (8 * n ** 2), "EMD dgam_IR/dln(r_H)")
    require_eq(dgam_dlnr.subs(n, I(2)), R(-9, 32), "EMD D=5 dgam_IR/dln(r_H)")

    # Exact background + F(0) expansion with alpha = ep, beta = ep^3, Z_phi = exp(eta H_0)
    ep = sp.symbols("ep")
    m2_2 = -n * (n + 1) / I(6)
    s2 = -(n + 1) ** 2 / (4 * m2_0)
    # Solve se = 1 - 1/4 (al^2/m2 + be^2/M2) (n se + 1)^2 to O(ep^6)
    m2_4 = sp.symbols("m2_4")
    m2_ir = m2_0 + m2_2 * ep ** 2 + m2_4 * ep ** 4
    s4 = sp.cancel(
        -R(1, 4) * (-(n + 1) ** 2 * m2_2 / m2_0 ** 2 + 2 * n * (n + 1) * s2 / m2_0)
    )
    se_ir = I(1) + s2 * ep ** 2 + s4 * ep ** 4
    bg_res_ir = sp.series(
        se_ir - (I(1) - ep ** 2 * (n * se_ir + 1) ** 2 / (4 * m2_ir)), ep, I(0), 6
    ).removeO()
    require_zero(bg_res_ir, "EMD bg se_ir to O(ep^5)")
    eq_ir = -R(1, 2) * (n * se_ir + 1) / m2_ir + (n * se_ir + n + 2) / (m2_ir + 2 * n ** 2)
    eq_ir_s = sp.series(eq_ir, ep, I(0), 6).removeO()
    require_zero(sp.expand(eq_ir_s).subs(ep, I(0)), "EMD IR marginal O(1)")
    require_zero(sp.expand(eq_ir_s).coeff(ep, 2), "EMD IR marginal O(ep^2)")
    c4_ir = sp.expand(eq_ir_s).coeff(ep, 4)
    c4_a = sp.cancel(sp.diff(c4_ir, m2_4))
    require(c4_a != 0, "EMD IR marginal O(ep^4) linear coeff != 0")
    require(c4_a.has(m2_4) is False, "EMD IR marginal O(ep^4) linear in m2_4")
    m2_4_sol = sp.cancel(-c4_ir.subs(m2_4, I(0)) / c4_a)
    require_zero(c4_ir.subs(m2_4, m2_4_sol), "EMD IR marginal O(ep^4)")
    m2_ir_f = m2_ir.subs(m2_4, m2_4_sol)
    # Check UV - IR at O(ep^0..ep^6) for arbitrary finite M2 > 0!
    se_uv = se_ir - ep ** 6 * (n + 1) ** 2 / (4 * M2)
    H0_uv = ep ** 3 * n * (n * se_uv + 1) / (2 * M2)
    Zp_uv = I(1) + et * H0_uv + (et * H0_uv) ** 2 / I(2)
    F0_fn = lambda s_v, z_v, b_v: (
        -2 * (s_v - 1)
        - (n * s_v + 1) * (n * s_v + n + 2)
        * (ep ** 2 / (m2_ir_f + 2 * n ** 2 * z_v) + b_v ** 2 / (M2 + 2 * n ** 2))
    )
    dF0 = sp.expand(sp.series(
        F0_fn(se_uv, Zp_uv, ep ** 3) - F0_fn(se_ir, I(1), I(0)), ep, I(0), 7
    ).removeO())
    for pw in range(5):
        require_zero(dF0.coeff(ep, pw), f"EMD dF0 O(ep^{pw}) == 0")
    # Note dF/dz = dF_dz0 + O(ep^2), so O(ep^5) and O(ep^6) of gamma use dF_dz0 only
    hg5 = sp.cancel(-dF0.coeff(ep, 5) / dF_dz0)
    hg6 = sp.cancel(-dF0.coeff(ep, 6) / dF_dz0)
    require_eq(hg5, 3 * et * (n - 1) * (n + 1) ** 2 / (32 * n * M2), "EMD hg_5")
    require_eq(hg5.subs({n: I(2), et: I(1)}), R(27, 64) / M2, "EMD D=5 hg_5")
    require_eq(hg6, (2 * n ** 2 - 3 * M2) * (n ** 2 - 1) / (6 * M2 * (M2 + 2 * n ** 2)),
               "EMD hg_6")
    require_eq(rat_limit_inf(hg6 * M2, M2), -(n ** 2 - 1) / I(2), "EMD hg_6 M->inf")

    # Exact O(1/M^2) EFT derivative at arbitrary (se, m2) on the IR marginal curve:
    # Check Q_el^2 = exp(al phi_0 + be H_0) * n (n se + 1) shifts only at O(be^2 / M^2)
    muH = sp.symbols("muH")
    # Exact 4-deriv EFT: L_4 = (muH/2) * (be/4 e^{al phi} F^2 + et/2 (d phi)^2)^2
    # On AdS_2 x S^d (d phi_0 = 0):
    #   Z_phi_EFT = 1 - muH * (be et / 4) * (-2 E_eff^2) = 1 + muH * be et E_eff^2 / 2
    #   c_7_EFT   = muH * be^2 / 32 => d(se) = -muH be^2 (n se + 1)^2 / (4 (1 + ...))
    # Verify exact match of d(F0)/d(muH)|_{muH=0} with finite-M formula as M2 = 1/muH!
    F0_mu = (
        -2 * (se - 1)
        - (n * se + 1) * (n * se + n + 2)
        * (al ** 2 / (m2 + 2 * n ** 2 * (1 + et * muH * be * n * (n * se + 1) / I(2)))
           + be ** 2 * muH / (1 + 2 * n ** 2 * muH))
    )
    dse_dmu = -be ** 2 * (n * se + 1) ** 2 / (
        4 * (1 + al ** 2 * n * (n * se + 1) / (2 * m2))
    )
    dF0_dmu = sp.cancel(
        (sp.diff(F0_mu, muH) + sp.diff(F0_mu, se) * dse_dmu).subs(muH, I(0))
    )
    # Note: for fixed se, on the IR marginal curve, m2 = 2 n^2 (n se + 1) / (n se + 2 n + 3)
    m2_of_se = 2 * n ** 2 * (n * se + 1) / (n * se + 2 * n + 3)
    require_zero(
        (-R(1, 2) * (n * se + 1) / m2_of_se
         + (n * se + n + 2) / (m2_of_se + 2 * n ** 2)),
        "EMD exact m2(se) marginal curve",
    )
    # And al^2(se) = 4 m2(se) (1 - se) / (n se + 1)^2 = 8 n^2 (1 - se) / ((n se + 1)(n se + 2n + 3))!
    al2_of_se = 8 * n ** 2 * (1 - se) / ((n * se + 1) * (n * se + 2 * n + 3))
    require_zero(se - (I(1) - al2_of_se * (n * se + 1) ** 2 / (4 * m2_of_se)),
                 "EMD exact al^2(se)")
    # Explicit exact rational instance in D = 5: choose se = 999/1000, eta = 1, beta = 1/10000
    se_v = R(999, 1000)
    m2_v = m2_of_se.subs({n: I(2), se: se_v})
    al2_v = al2_of_se.subs({n: I(2), se: se_v})
    be_v = R(1, 10000)
    dF0_v = dF0_dmu.subs({n: I(2), se: se_v, m2: m2_v, al ** 2: al2_v, be: be_v, et: I(1)})
    Sw_ir = al2_v / (m2_v + 8 - 4 * se_v * z_s)
    dFdz_v = sp.diff((Az + Bz * Sw_ir).subs({n: I(2), se: se_v}), z_s).subs(z_s, I(0))
    hg_inst = sp.cancel(-dF0_v / dFdz_v)
    require_pos_rat(al2_v, "EMD D=5 instance al^2 > 0")
    require_pos_rat(hg_inst, "EMD D=5 instance d(gamma)/d(1/M^2) > 0")
    # Also check fixed-Q_el shift at the same exact rational instance!
    # d(ln Q_el^2)/d(muH) at fixed r_H = d(2 n (1-se)/(n se+1) + ln(n se + 1))/d(se) * dse_dmu
    # (al phi_0 + be H_0 = (al^2/(2 m2) + be^2/(2 M2)) n (n se + 1) = 2 n (1 - se) / (n se + 1).)
    lnQ2_se = 2 * n * (1 - se) / (n * se + 1) + sp.log(n * se + 1)
    dlnQ2_dse = sp.cancel(sp.diff(lnQ2_se, se))
    dse_dm2 = al ** 2 * (n * se + 1) ** 2 / (
        4 * m2 ** 2 * (1 + al ** 2 * n * (n * se + 1) / (2 * m2))
    )
    # Q_el^2(r_H) = r_H^{2n} * exp(2 n (1-se)/(n se+1)) * n (n se + 1)
    dlnQ2_dlnr = 2 * n + 2 * m2 * dlnQ2_dse * dse_dm2
    dlnr_Q = -(dlnQ2_dse * dse_dmu) / dlnQ2_dlnr
    dF0_dm2_ir = sp.diff(F0_mu.subs(muH, I(0)), m2) + sp.diff(F0_mu.subs(muH, I(0)), se) * dse_dm2
    dF0_Q_v = (dF0_dmu + 2 * m2 * dF0_dm2_ir * dlnr_Q).subs(
        {n: I(2), se: se_v, m2: m2_v, al ** 2: al2_v, be: be_v, et: I(1)}
    )
    require_pos_rat(-dF0_Q_v / dFdz_v, "EMD D=5 instance fixed-Q d(gamma)/d(1/M^2) > 0")
    # Also check bulk scalar radial exponent gamma_phi: z_phi = m2_0 / n^2 = 2/3 => 1 + 4 z = 11/3
    require_eq(I(1) + 4 * (m2_0 / n ** 2), R(11, 3), "EMD gamma_phi discriminant 11/3")
    # Check other roots at alpha = 0, k2 = 2 n^2: z_{S+} = 6, z_phi = 8/3
    require_zero(Az.subs({se: I(1), z_s: I(6)}), "EMD z_{S+} = 6")
    require_eq((m2_0 + 2 * n ** 2) / n ** 2, R(8, 3), "EMD z_phi(ell=n) = 8/3")


# =========================================================================
# Suites 4 & 5: 5D extremal Myers-Perry (flat ell=2 and AdS_5 ell=3)
# =========================================================================

def mp5_s2poly_eom(L2sq, Bsq, R2sq, Om, g1, u_vec, ell: int, mk,
                   need_gb: bool = True):
    """Exact 1st-order covariant 5D curvature and Lanczos-Lovelock GB tensor
    in K[x, (1 - x^2)^{-1}] (valid identically for ALL x in (-1, 1))."""
    zero, one, half = mk(0), mk(1), mk(1, 2)
    pconst, padd, psub, pneg, psc, pmul, pdiv_unit, pdx = make_s2poly(zero, one)
    PZ = ((), 0)
    PO = (one,), 0
    JZ = (PZ, PZ)

    def jadd(a, b):
        return (padd(a[0], b[0]), padd(a[1], b[1]))

    def jsub(a, b):
        return (psub(a[0], b[0]), psub(a[1], b[1]))

    def jmul(a, b):
        return (pmul(a[0], b[0]), padd(pmul(a[0], b[1]), pmul(a[1], b[0])))

    def jsc(s, a):
        return (psc(s, a[0]), psc(s, a[1]))

    def jinv(a):
        i0 = pdiv_unit(a[0])
        return (i0, pneg(pmul(a[1], pmul(i0, i0))))

    def jdx(a):
        return (pdx(a[0]), pdx(a[1]))

    xp = ((zero, one), 0)
    s2p = ((one, zero, -one), 0)
    p0, p1 = PO, xp
    for k in range(2, ell + 1):
        pk = psc(mk(1, k), psub(psc(mk(2 * k - 1), pmul(xp, p1)),
                                psc(mk(k - 1), p0)))
        p0, p1 = p1, pk
    S = p1
    V = pmul(s2p, pdx(S))
    s2j = (s2p, PZ)

    u0, u1, u2, us, uat, uap, utp = u_vec

    def wt(i: int) -> int:
        return 1 if i == 0 else 0

    def dz(a, w0: int):
        return (psc(mk(w0), a[0]), psc(mk(w0) + g1, a[1]))

    f0 = (PO, psc(u0, S))
    f1 = (PO, psc(u1, S))
    f2 = (PO, psc(u2, S))
    fs = (PO, psc(us, S))
    At = (pconst(-Om), psc(uat, S))
    Ap = (psc(-half, xp), psc(uap, V))
    htp = (PZ, psc(utp, V))

    W2 = jsc(Bsq, fs)
    b00 = jsc(-L2sq, f0)
    b11 = jmul(jsc(R2sq, s2j), f2)
    idetb = jinv(jmul(b00, b11))
    bi = [
        [jmul(b11, idetb), jsc(-one, jmul(htp, idetb))],
        [jsc(-one, jmul(htp, idetb)), jmul(b00, idetb)],
    ]
    Av = [At, Ap]
    iW2 = jinv(W2)
    Au = [jadd(jmul(bi[i][0], Av[0]), jmul(bi[i][1], Av[1])) for i in range(2)]

    g = [[JZ] * 5 for _ in range(5)]
    gi = [[JZ] * 5 for _ in range(5)]
    g[0][0] = jadd(b00, jmul(W2, jmul(At, At)))
    g[0][1] = g[1][0] = jadd(htp, jmul(W2, jmul(At, Ap)))
    g[0][2] = g[2][0] = jmul(W2, At)
    g[1][1] = jadd(b11, jmul(W2, jmul(Ap, Ap)))
    g[1][2] = g[2][1] = jmul(W2, Ap)
    g[2][2] = W2
    g[3][3] = jsc(L2sq, f1)
    g[4][4] = jmul(jsc(R2sq, jinv(s2j)), f2)
    for i in range(2):
        for j in range(2):
            gi[i][j] = bi[i][j]
        gi[i][2] = gi[2][i] = jsc(-one, Au[i])
    gi[2][2] = jadd(iW2, jadd(jmul(Av[0], Au[0]), jmul(Av[1], Au[1])))
    gi[3][3] = jinv(g[3][3])
    gi[4][4] = jinv(g[4][4])

    dg = {}
    for a in range(5):
        for b in range(a, 5):
            if g[a][b] != JZ:
                dg[(a, b, 3)] = dg[(b, a, 3)] = dz(g[a][b], wt(a) + wt(b))
                dg[(a, b, 4)] = dg[(b, a, 4)] = jdx(g[a][b])

    G = [[[JZ] * 5 for _ in range(5)] for _ in range(5)]
    for a in range(5):
        for b in range(5):
            for c in range(b, 5):
                t = JZ
                for d_i in range(5):
                    if gi[a][d_i] == JZ:
                        continue
                    s = jsub(jadd(dg.get((d_i, c, b), JZ), dg.get((d_i, b, c), JZ)),
                             dg.get((b, c, d_i), JZ))
                    if s != JZ:
                        t = jadd(t, jmul(gi[a][d_i], s))
                if t != JZ:
                    G[a][b][c] = G[a][c][b] = jsc(half, t)

    def dG(a, b, c, d_i):
        v = G[a][b][c]
        if v == JZ:
            return JZ
        if d_i == 3:
            return dz(v, -wt(a) + wt(b) + wt(c))
        if d_i == 4:
            return jdx(v)
        return JZ

    Rdn = [[[[JZ] * 5 for _ in range(5)] for _ in range(5)] for _ in range(5)]
    bivs = [(a, b) for a in range(5) for b in range(a + 1, 5)]
    for i, (a, b) in enumerate(bivs):
        for j in range(i, len(bivs)):
            c, d_i = bivs[j]
            val = JZ
            for e in range(5):
                if g[a][e] == JZ:
                    continue
                ru = jsub(dG(e, b, d_i, c), dG(e, b, c, d_i))
                for f_i in range(5):
                    if G[e][c][f_i] != JZ and G[f_i][b][d_i] != JZ:
                        ru = jadd(ru, jmul(G[e][c][f_i], G[f_i][b][d_i]))
                    if G[e][d_i][f_i] != JZ and G[f_i][b][c] != JZ:
                        ru = jsub(ru, jmul(G[e][d_i][f_i], G[f_i][b][c]))
                if ru != JZ:
                    val = jadd(val, jmul(g[a][e], ru))
            if val != JZ:
                nv = jsc(-one, val)
                Rdn[a][b][c][d_i] = val
                Rdn[b][a][c][d_i] = nv
                Rdn[a][b][d_i][c] = nv
                Rdn[b][a][d_i][c] = val
                Rdn[c][d_i][a][b] = val
                Rdn[d_i][c][a][b] = nv
                Rdn[c][d_i][b][a] = nv
                Rdn[d_i][c][b][a] = val

    Ric = [[JZ] * 5 for _ in range(5)]
    for b in range(5):
        for d_i in range(b, 5):
            s = JZ
            for a in range(5):
                for c in range(5):
                    if gi[a][c] != JZ and Rdn[a][b][c][d_i] != JZ:
                        s = jadd(s, jmul(gi[a][c], Rdn[a][b][c][d_i]))
            Ric[b][d_i] = Ric[d_i][b] = s
    Rsc = JZ
    for a in range(5):
        for b in range(5):
            if gi[a][b] != JZ and Ric[a][b] != JZ:
                Rsc = jadd(Rsc, jmul(gi[a][b], Ric[a][b]))
    Ein = [[JZ] * 5 for _ in range(5)]
    for a in range(5):
        for b in range(a, 5):
            Ein[a][b] = Ein[b][a] = jsub(Ric[a][b], jsc(half, jmul(Rsc, g[a][b])))

    if need_gb is False:
        return g, gi, G, Rdn, Ein, None, None, S, (padd, psub, psc, pmul, pdx)

    def raise_idx(T, axis: int):
        out = [[[[JZ] * 5 for _ in range(5)] for _ in range(5)] for _ in range(5)]
        for a in range(5):
            for b in range(5):
                for c in range(5):
                    for d_i in range(5):
                        v = T[a][b][c][d_i]
                        if v == JZ:
                            continue
                        idx = [a, b, c, d_i]
                        k = idx[axis]
                        for m in range(5):
                            gm = gi[m][k]
                            if gm != JZ:
                                idx[axis] = m
                                out[idx[0]][idx[1]][idx[2]][idx[3]] = jadd(
                                    out[idx[0]][idx[1]][idx[2]][idx[3]], jmul(gm, v)
                                )
        return out

    R_duuu = raise_idx(raise_idx(raise_idx(Rdn, 1), 2), 3)
    Rsq_ab = [[JZ] * 5 for _ in range(5)]
    for a in range(5):
        for b in range(a, 5):
            s = JZ
            for c in range(5):
                for d_i, e in bivs:
                    if Rdn[a][c][d_i][e] != JZ and R_duuu[b][c][d_i][e] != JZ:
                        s = jadd(s, jsc(mk(2), jmul(Rdn[a][c][d_i][e],
                                                    R_duuu[b][c][d_i][e])))
            Rsq_ab[a][b] = Rsq_ab[b][a] = s
    Riem2 = JZ
    for a in range(5):
        for b in range(5):
            if gi[a][b] != JZ and Rsq_ab[a][b] != JZ:
                Riem2 = jadd(Riem2, jmul(gi[a][b], Rsq_ab[a][b]))
    Ric_up = [[JZ] * 5 for _ in range(5)]
    for a in range(5):
        for b in range(5):
            s = JZ
            for c in range(5):
                if gi[a][c] == JZ:
                    continue
                for d_i in range(5):
                    if gi[b][d_i] != JZ and Ric[c][d_i] != JZ:
                        s = jadd(s, jmul(jmul(gi[a][c], gi[b][d_i]), Ric[c][d_i]))
            Ric_up[a][b] = s
    Ric2 = JZ
    for a in range(5):
        for b in range(5):
            if Ric[a][b] != JZ and Ric_up[a][b] != JZ:
                Ric2 = jadd(Ric2, jmul(Ric[a][b], Ric_up[a][b]))
    XGB = jadd(jsub(Riem2, jsc(mk(4), Ric2)), jmul(Rsc, Rsc))
    HGB = [[JZ] * 5 for _ in range(5)]
    for a in range(5):
        for b in range(a, 5):
            t = jadd(jmul(Rsc, Ric[a][b]), Rsq_ab[a][b])
            for c in range(5):
                for d_i in range(5):
                    if gi[c][d_i] != JZ and Ric[a][c] != JZ and Ric[d_i][b] != JZ:
                        t = jsub(t, jsc(mk(2), jmul(gi[c][d_i],
                                                    jmul(Ric[a][c], Ric[d_i][b]))))
                    if Ric_up[c][d_i] != JZ and Rdn[a][c][b][d_i] != JZ:
                        t = jsub(t, jsc(mk(2), jmul(Ric_up[c][d_i],
                                                    Rdn[a][c][b][d_i])))
            HGB[a][b] = HGB[b][a] = jsub(jsc(mk(2), t), jsc(half, jmul(g[a][b], XGB)))
    return g, gi, G, Rdn, Ein, HGB, XGB, S, (padd, psub, psc, pmul, pdx)


def mp5_s2poly_bilinear(L2sq, Bsq, R2sq, Om, g1, u_vec, v_vec, mk,
                        do_hd: bool = False, do_w4: bool = False):
    """Exact bilinear pairing on 5D MP (ell = 2) in K[x, (1 - x^2)^{-1}].
    Returns (sqrt(-g)/sqrt(Bsq)) * op as 4-jets of S2Poly."""
    zero, one, half = mk(0), mk(1), mk(1, 2)
    pconst, padd, psub, pneg, psc, pmul, pdiv_unit, pdx = make_s2poly(zero, one)
    PZ = ((), 0)
    PO = ((one,), 0)
    JZ = (PZ, PZ, PZ, PZ)
    g2 = -one - g1

    def jadd(a, b):
        return (padd(a[0], b[0]), padd(a[1], b[1]),
                padd(a[2], b[2]), padd(a[3], b[3]))

    def jsub(a, b):
        return (psub(a[0], b[0]), psub(a[1], b[1]),
                psub(a[2], b[2]), psub(a[3], b[3]))

    def jmul(a, b):
        return (
            pmul(a[0], b[0]),
            padd(pmul(a[0], b[1]), pmul(a[1], b[0])),
            padd(pmul(a[0], b[2]), pmul(a[2], b[0])),
            padd(padd(pmul(a[0], b[3]), pmul(a[3], b[0])),
                 padd(pmul(a[1], b[2]), pmul(a[2], b[1]))),
        )

    def jsc(s, a):
        return (psc(s, a[0]), psc(s, a[1]), psc(s, a[2]), psc(s, a[3]))

    def jinv(a):
        i0 = pdiv_unit(a[0])
        i02 = pmul(i0, i0)
        i03 = pmul(i02, i0)
        return (
            i0,
            pneg(pmul(a[1], i02)),
            pneg(pmul(a[2], i02)),
            padd(pneg(pmul(a[3], i02)), psc(mk(2), pmul(pmul(a[1], a[2]), i03))),
        )

    def jdx(a):
        return (pdx(a[0]), pdx(a[1]), pdx(a[2]), pdx(a[3]))

    def wt(i: int) -> int:
        return 1 if i == 0 else 0

    def dz(a, w0: int):
        return (psc(mk(w0), a[0]), psc(mk(w0) + g1, a[1]),
                psc(mk(w0) + g2, a[2]), psc(mk(w0) + g1 + g2, a[3]))

    xp = ((zero, one), 0)
    s2p = ((one, zero, -one), 0)
    S = ((-half, zero, mk(3, 2)), 0)
    V = ((zero, mk(3), zero, mk(-3)), 0)
    s2j = (s2p, PZ, PZ, PZ)
    u0, u1, u2, us, uat, uap, utp = u_vec
    v0, v1, v2, vs_, vat, vap, vtp = v_vec

    f0 = (PO, psc(u0, S), psc(v0, S), PZ)
    f1 = (PO, psc(u1, S), psc(v1, S), PZ)
    f2 = (PO, psc(u2, S), psc(v2, S), PZ)
    fs = (PO, psc(us, S), psc(vs_, S), PZ)
    At = (pconst(-Om), psc(uat, S), psc(vat, S), PZ)
    Ap = (psc(-half, xp), psc(uap, V), psc(vap, V), PZ)
    htp = (PZ, psc(utp, V), psc(vtp, V), PZ)

    W2 = jsc(Bsq, fs)
    b00 = jsc(-L2sq, f0)
    b11 = jmul(jsc(R2sq, s2j), f2)
    detb = jsub(jmul(b00, b11), jmul(htp, htp))
    idetb = jinv(detb)
    bi = [
        [jmul(b11, idetb), jsc(-one, jmul(htp, idetb))],
        [jsc(-one, jmul(htp, idetb)), jmul(b00, idetb)],
    ]
    Av = [At, Ap]
    iW2 = jinv(W2)
    Au = [jadd(jmul(bi[i][0], Av[0]), jmul(bi[i][1], Av[1])) for i in range(2)]

    g = [[JZ] * 5 for _ in range(5)]
    gi = [[JZ] * 5 for _ in range(5)]
    g[0][0] = jadd(b00, jmul(W2, jmul(At, At)))
    g[0][1] = g[1][0] = jadd(htp, jmul(W2, jmul(At, Ap)))
    g[0][2] = g[2][0] = jmul(W2, At)
    g[1][1] = jadd(b11, jmul(W2, jmul(Ap, Ap)))
    g[1][2] = g[2][1] = jmul(W2, Ap)
    g[2][2] = W2
    g[3][3] = jsc(L2sq, f1)
    g[4][4] = jmul(jsc(R2sq, jinv(s2j)), f2)
    for i in range(2):
        for j in range(2):
            gi[i][j] = bi[i][j]
        gi[i][2] = gi[2][i] = jsc(-one, Au[i])
    gi[2][2] = jadd(iW2, jadd(jmul(Av[0], Au[0]), jmul(Av[1], Au[1])))
    gi[3][3] = jinv(g[3][3])
    gi[4][4] = jinv(g[4][4])

    dg = {}
    for a in range(5):
        for b in range(a, 5):
            if g[a][b] != JZ:
                dg[(a, b, 3)] = dg[(b, a, 3)] = dz(g[a][b], wt(a) + wt(b))
                dg[(a, b, 4)] = dg[(b, a, 4)] = jdx(g[a][b])

    G = [[[JZ] * 5 for _ in range(5)] for _ in range(5)]
    for a in range(5):
        for b in range(5):
            for c in range(b, 5):
                t = JZ
                for d_i in range(5):
                    if gi[a][d_i] == JZ:
                        continue
                    s = jsub(jadd(dg.get((d_i, c, b), JZ), dg.get((d_i, b, c), JZ)),
                             dg.get((b, c, d_i), JZ))
                    if s != JZ:
                        t = jadd(t, jmul(gi[a][d_i], s))
                if t != JZ:
                    G[a][b][c] = G[a][c][b] = jsc(half, t)

    def dG(a, b, c, d_i):
        v = G[a][b][c]
        if v == JZ:
            return JZ
        if d_i == 3:
            return dz(v, -wt(a) + wt(b) + wt(c))
        if d_i == 4:
            return jdx(v)
        return JZ

    Rdn = [[[[JZ] * 5 for _ in range(5)] for _ in range(5)] for _ in range(5)]
    bivs = [(a, b) for a in range(5) for b in range(a + 1, 5)]
    for i, (a, b) in enumerate(bivs):
        for j in range(i, len(bivs)):
            c, d_i = bivs[j]
            if ((a < 3) ^ (b < 3)) != ((c < 3) ^ (d_i < 3)):
                continue
            val = JZ
            for e in range(5):
                if g[a][e] == JZ:
                    continue
                ru = jsub(dG(e, b, d_i, c), dG(e, b, c, d_i))
                for f_i in range(5):
                    if G[e][c][f_i] != JZ and G[f_i][b][d_i] != JZ:
                        ru = jadd(ru, jmul(G[e][c][f_i], G[f_i][b][d_i]))
                    if G[e][d_i][f_i] != JZ and G[f_i][b][c] != JZ:
                        ru = jsub(ru, jmul(G[e][d_i][f_i], G[f_i][b][c]))
                if ru != JZ:
                    val = jadd(val, jmul(g[a][e], ru))
            if val != JZ:
                nv = jsc(-one, val)
                Rdn[a][b][c][d_i] = val
                Rdn[b][a][c][d_i] = nv
                Rdn[a][b][d_i][c] = nv
                Rdn[b][a][d_i][c] = val
                Rdn[c][d_i][a][b] = val
                Rdn[d_i][c][a][b] = nv
                Rdn[c][d_i][b][a] = nv
                Rdn[d_i][c][b][a] = val

    def raise_idx(T, axis: int):
        out = [[[[JZ] * 5 for _ in range(5)] for _ in range(5)] for _ in range(5)]
        for a in range(5):
            for b in range(5):
                for c in range(5):
                    for d_i in range(5):
                        v = T[a][b][c][d_i]
                        if v == JZ:
                            continue
                        idx = [a, b, c, d_i]
                        k = idx[axis]
                        for m in range(5):
                            gm = gi[m][k]
                            if gm != JZ:
                                idx[axis] = m
                                out[idx[0]][idx[1]][idx[2]][idx[3]] = jadd(
                                    out[idx[0]][idx[1]][idx[2]][idx[3]], jmul(gm, v)
                                )
        return out

    R_uddd = raise_idx(Rdn, 0)
    Rsc = JZ
    for b in range(5):
        for d_i in range(5):
            if gi[b][d_i] == JZ:
                continue
            ric = JZ
            for a in range(5):
                ric = jadd(ric, R_uddd[a][b][a][d_i])
            Rsc = jadd(Rsc, jmul(gi[b][d_i], ric))

    nd = jmul(jmul(jsc(-one, detb), W2), jmul(g[3][3], g[4][4]))
    ivf0 = one / (L2sq * L2sq * R2sq * R2sq * Bsq)
    x1, x2, x12 = psc(ivf0, nd[1]), psc(ivf0, nd[2]), psc(ivf0, nd[3])
    vol = jsc(L2sq * R2sq, (PO, psc(half, x1), psc(half, x2),
                            psub(psc(half, x12), psc(mk(1, 4), pmul(x1, x2)))))
    out = {"R": jmul(vol, Rsc)}
    if do_hd is False:
        return out

    R_uudd = raise_idx(R_uddd, 1)
    # Bivector matrix M^I_J = R^{ab}_{cd} (I=(a<b), J=(c<d))
    Mb = [[R_uudd[a][b][c][d_i] for (c, d_i) in bivs] for (a, b) in bivs]
    t2 = JZ
    t3 = JZ
    for i in range(10):
        for j in range(10):
            if Mb[i][j] == JZ:
                continue
            if Mb[j][i] != JZ:
                t2 = jadd(t2, jmul(Mb[i][j], Mb[j][i]))
            for k in range(10):
                if Mb[j][k] != JZ and Mb[k][i] != JZ:
                    t3 = jadd(t3, jmul(jmul(Mb[i][j], Mb[j][k]), Mb[k][i]))
    Riem2 = jsc(mk(4), t2)
    Riem3 = jsc(mk(8), t3)
    # Second cubic invariant: R_a^c_b^d R_c^e_d^f R_e^a_f^b (check 5D Schouten!)
    R_dudu = raise_idx(raise_idx(Rdn, 1), 3)
    pairs = [(a, b) for a in range(5) for b in range(5)]
    # N[(a,b)][(c,d)] = R_a^c_b^d; sparse trace of N^3
    N_row = [[] for _ in range(25)]
    N_map = {}
    for pi, (a, b) in enumerate(pairs):
        for pj, (c, d_i) in enumerate(pairs):
            v = R_dudu[a][c][b][d_i]
            if v != JZ:
                N_row[pi].append((pj, v))
                N_map[(pi, pj)] = v
    Riem3_b = JZ
    for pi in range(25):
        for pj, v1 in N_row[pi]:
            for pk, v2 in N_row[pj]:
                v3 = N_map.get((pk, pi))
                if v3 is not None:
                    Riem3_b = jadd(Riem3_b, jmul(jmul(v1, v2), v3))
    out["Riem2"] = jmul(vol, Riem2)
    out["Riem2_sq"] = jmul(vol, jmul(Riem2, Riem2))
    out["Riem3"] = jmul(vol, Riem3)
    out["Riem3_b"] = jmul(vol, Riem3_b)

    if do_w4:
        R_uuud = raise_idx(R_uudd, 2)
        Rup = raise_idx(R_uuud, 3)
        P1m = {}
        P2m = {}
        for m in range(5):
            for nn in range(5):
                nzu = [(h, k, Rup[h][m][nn][k]) for h in range(5) for k in range(5)
                       if Rup[h][m][nn][k] != JZ]
                nzd = [(p, q, Rdn[p][m][nn][q]) for p in range(5) for q in range(5)
                       if Rdn[p][m][nn][q] != JZ]
                for h, k, vu in nzu:
                    for p, q, vd in nzd:
                        key = (h, k, p, q)
                        P1m[key] = jadd(P1m.get(key, JZ), jmul(vu, vd))
                if m < nn:
                    nzu2 = [(h, k, Rup[h][k][m][nn]) for h in range(5) for k in range(5)
                            if Rup[h][k][m][nn] != JZ]
                    nzd2 = [(p, q, Rdn[p][q][m][nn]) for p in range(5) for q in range(5)
                            if Rdn[p][q][m][nn] != JZ]
                    for h, k, vu in nzu2:
                        for p, q, vd in nzd2:
                            key = (h, k, p, q)
                            P2m[key] = jadd(P2m.get(key, JZ), jsc(mk(2), jmul(vu, vd)))
        W1 = JZ
        W2 = JZ
        for rv in range(5):
            for sv in range(5):
                nza = [(h, p, jsc(-one, R_uuud[sv][p][rv][h]))
                       for h in range(5) for p in range(5) if R_uuud[sv][p][rv][h] != JZ]
                nzb = [(q, k, R_uddd[q][rv][sv][k])
                       for q in range(5) for k in range(5) if R_uddd[q][rv][sv][k] != JZ]
                for h, p, va in nza:
                    for q, k, vb in nzb:
                        key = (h, k, p, q)
                        p1v = P1m.get(key)
                        p2v = P2m.get(key)
                        if p1v is not None or p2v is not None:
                            qv = jmul(va, vb)
                            if p1v is not None:
                                W1 = jadd(W1, jmul(p1v, qv))
                            if p2v is not None:
                                W2 = jadd(W2, jmul(p2v, qv))
        out["W1"] = jmul(vol, W1)
        out["W2"] = jmul(vol, W2)
        out["W_II"] = jmul(vol, jadd(W1, jsc(half, W2)))
    return out


def s2_int(poly: tuple, mk, msg: str):
    """Exact integral of an S2Poly over [-1, 1], requiring zero pole (k == 0)."""
    cs, k = poly
    require(k == 0, f"{msg}: nonzero (1-x^2)^{{-{k}}} pole")
    tot = mk(0)
    for i in range(0, len(cs), 2):
        tot = tot + cs[i] * mk(2, i + 1)
    return tot


def s2_eval(poly: tuple, x0, zero, one):
    cs, k = poly
    val = zero
    for c in reversed(cs):
        val = val * x0 + c
    if k > 0:
        s2 = one - x0 * x0
        den = one
        for _ in range(k):
            den = den * s2
        val = val / den
    return val


def s2_dual_part(poly: tuple, zero):
    """Extract the .b (derivative) part of an S2Poly over Dual(K)."""
    cs, k = poly
    bs = [c.b for c in cs]
    while bs and bs[-1] == zero:
        bs.pop()
    return ((), 0) if len(bs) == 0 else (tuple(bs), k)


def s2_const(poly: tuple, zero, msg: str):
    cs, k = poly
    require(k == 0 and len(cs) <= 1, f"{msg}: not constant in x: {poly}")
    return zero if len(cs) == 0 else cs[0]


def suite4_mp5_flat():
    Dual, DF = make_dual(F)
    L0, B0, R0, O0 = F(1, 4), F(2), F(1, 4), F(1, 2)
    vR = [F(c) for c in (4, 4, 4, -8, 0, 1, 0)]
    vL = [F(c) for c in (8, 8, 8, -16, -4, 2, 1)]
    PZ = ((), 0)

    # 1. Exact S2Poly check of bg, vR (gam=0), and vL (gam=-1): ALL 15 components!
    g0, gi0, G0, Rdn, Ein0, HGB, XGB, S, (padd, psub, psc, pmul, pdx) = mp5_s2poly_eom(
        L0, B0, R0, O0, F(0), vR, 2, F, need_gb=True
    )
    require_eq(s2_const(XGB[0], F(0), "MP5 XGB_0"), F(-96), "MP5 XGB_0 = -96")
    require(psub(XGB[1], psc(F(-1536), S)) == PZ, "MP5 dXGB[vR] = -1536 P_2(x)")
    for a in range(5):
        for b in range(a, 5):
            require(Ein0[a][b][0] == PZ, f"MP5 bg Ein[{a},{b}] == 0")
            require(Ein0[a][b][1] == PZ, f"MP5 vR Ein[{a},{b}] == 0")
            if (a < 3) != (b < 3):
                require(HGB[a][b][0] == PZ and HGB[a][b][1] == PZ,
                        f"MP5 non-circular HGB[{a},{b}] == 0")
    _, _, _, _, EinL, _, XGBL, _, _ = mp5_s2poly_eom(
        L0, B0, R0, O0, F(-1), vL, 2, F, need_gb=True
    )
    require(psub(XGBL[1], psc(F(-3072), S)) == PZ, "MP5 dXGB[vL] = -3072 P_2(x)")
    for a in range(5):
        for b in range(a, 5):
            require(EinL[a][b][1] == PZ, f"MP5 vL Ein[{a},{b}] == 0")

    # 2. Verify explicit (sh, dv, hg) for GB, cc, and sGB_dphi identically in x (ALL 15 comps!)
    dS = pdx(S)
    ddS = pdx(dS)
    hess = [[PZ] * 5 for _ in range(5)]
    for c in range(5):
        for d_i in range(5):
            hess[c][d_i] = psub(ddS if (c == 4 and d_i == 4) else PZ,
                                pmul(G0[4][c][d_i][0], dS))
    boxS = PZ
    hess_up = [[PZ] * 5 for _ in range(5)]
    for c in range(5):
        for d_i in range(5):
            boxS = padd(boxS, pmul(gi0[c][d_i][0], hess[c][d_i]))
            s = PZ
            for p in range(5):
                for q in range(5):
                    s = padd(s, pmul(pmul(gi0[c][p][0], gi0[d_i][q][0]), hess[p][q]))
            hess_up[c][d_i] = s
    require(psub(boxS, psc(F(-24), S)) == PZ, "MP5 Box P_2 = -24 P_2")

    def check_mp5_sol(name, sh, dv, hg, src0_fn, src1_fn):
        # Single Dual evaluation of Ein(L0+e dL, B0+e dB, R0, O0+e dO, e hg, vR+e dv)!
        _, _, _, _, Ein_d, _, _, _, _ = mp5_s2poly_eom(
            Dual(L0, sh[0]), Dual(B0, sh[1]), Dual(R0, F(0)), Dual(O0, sh[2]),
            Dual(F(0), hg), [Dual(vR[i], dv[i]) for i in range(7)],
            2, DF, need_gb=False,
        )
        for a in range(5):
            for b in range(a, 5):
                r0 = padd(s2_dual_part(Ein_d[a][b][0], F(0)), src0_fn(a, b))
                r1 = padd(s2_dual_part(Ein_d[a][b][1], F(0)), src1_fn(a, b))
                require(r0 == PZ, f"MP5 {name} bg EOM[{a},{b}] != 0: {r0}")
                require(r1 == PZ, f"MP5 {name} lin EOM[{a},{b}] != 0: {r1}")
        # Check EF-gauge proportionality
        require_eq(dv[0], dv[1], f"MP5 {name} dv0 == dv1")
        require_eq(dv[4], 2 * hg, f"MP5 {name} dv_at == 2 hg")
        require_eq(dv[6], -hg / 2, f"MP5 {name} dv_tp == -hg/2")

    check_mp5_sol(
        "GB",
        (F(-2), F(-16), F(2)),
        [F(688, 15), F(688, 15), F(-1952, 15), F(544, 15), F(-224, 5), F(0), F(56, 5)],
        F(-112, 5),
        lambda a, b: HGB[a][b][0],
        lambda a, b: HGB[a][b][1],
    )
    check_mp5_sol(
        "cc",
        (F(-1, 16), F(1, 6), F(-5, 48)),
        [F(7, 18), F(7, 18), F(-1, 9), F(-7, 9), F(-1, 3), F(0), F(1, 12)],
        F(-1, 6),
        lambda a, b: psc(F(-1, 2), g0[a][b][0]),
        lambda a, b: psc(F(-1, 2), g0[a][b][1]),
    )
    fc = F(-3072)  # 2 * (-1536)

    def sgb_src1(a, b):
        rh = PZ
        for c in range(5):
            for d_i in range(5):
                rh = padd(rh, pmul(Rdn[a][c][b][d_i][0], hess_up[c][d_i]))
        t = padd(pmul(S, padd(HGB[a][b][0], psc(F(1, 2), pmul(XGB[0], g0[a][b][0])))),
                 psc(F(4), rh))
        return psc(fc, t)

    check_mp5_sol(
        "sGB_dphi",
        (F(0), F(0), F(0)),
        [F(-335872, 5), F(-335872, 5), F(278528, 5), F(425984, 5),
         F(-49152, 5), F(0), F(12288, 5)],
        F(-24576, 5),
        lambda a, b: PZ,
        sgb_src1,
    )
    # Combined finite-m sGB: phi_0 = -96 alpha / m^2,
    # 2 alpha phi_0 * GB - m^2 phi_0^2 * cc + alpha^2/(m^2 + 24) * sGB_dphi
    m2_s = sp.symbols("m2_s")
    hg_sgb_bg = 2 * (-96) * R(-112, 5) + (-(96 ** 2)) * R(-1, 6)
    require_eq(hg_sgb_bg, R(29184, 5), "sGB bg coeff 29184/5")
    hg_sgb = hg_sgb_bg / m2_s + R(-24576, 5) / (m2_s + 24)
    require_eq(hg_sgb, R(4608, 5) * (m2_s + 152) / (m2_s * (m2_s + 24)), "sGB finite-m")
    require_eq(rat_limit_inf(hg_sgb * m2_s, m2_s), R(4608, 5), "sGB m->inf")
    require_eq(R(-112, 5) * R(1, 8), R(-14, 5), "heterotic MP5 GB")

    # 3. Verify 7x7 bilinear matrix M_0(gamma) has EXACTLY 10 simple roots {-5,...,4}
    # (Each entry of M_0(gamma) is quadratic in gamma: compute directly by pairing
    #  delta_1 Ein_{ab} with delta_2 g^{ab} at 3 values gamma = 0, 1, -1!)
    # Use mp5_s2poly_eom to build the 7x7 matrix M_0(gam) = int_{-1}^1 (-vol * Ein_1^{ab} * dg2_{ab}) dx
    # (since delta(sqrt(-g) R) = -sqrt(-g) G^{ab} delta g_{ab} on Ricci-flat bg, and vol = L0*R0 = 1/16).
    dg_basis = []
    for j in range(7):
        ej = [F(0)] * 7
        ej[j] = F(1)
        gj, _, _, _, _, _, _, _, _ = mp5_s2poly_eom(L0, B0, R0, O0, F(0), ej, 2, F, need_gb=False)
        dg_basis.append([[gj[a][b][1] for b in range(5)] for a in range(5)])
    M_at = {}
    for gv in (F(0), F(1), F(-1)):
        mat = [[F(0)] * 7 for _ in range(7)]
        for j in range(7):
            ej = [F(0)] * 7
            ej[j] = F(1)
            _, _, _, _, Ej, _, _, _, _ = mp5_s2poly_eom(L0, B0, R0, O0, gv, ej, 2, F, need_gb=False)
            # Raise Ej[a][b][1] with gi0[0]
            Eup = [[PZ] * 5 for _ in range(5)]
            for a in range(5):
                for b in range(5):
                    s = PZ
                    for c in range(5):
                        if gi0[a][c][0] == PZ:
                            continue
                        for d_i in range(5):
                            if gi0[b][d_i][0] != PZ and Ej[c][d_i][1] != PZ:
                                s = padd(s, pmul(pmul(gi0[a][c][0], gi0[b][d_i][0]),
                                                 Ej[c][d_i][1]))
                    Eup[a][b] = s
            for i in range(7):
                acc = PZ
                for a in range(5):
                    for b in range(5):
                        if Eup[a][b] != PZ and dg_basis[i][a][b] != PZ:
                            acc = padd(acc, pmul(Eup[a][b], dg_basis[i][a][b]))
                mat[i][j] = -L0 * R0 * s2_int(acc, F, f"MP5 M0({gv})[{i},{j}]")
        M_at[gv] = mat
    gam = sp.symbols("gam")
    M0_mp = sp.Matrix([
        [
            R(M_at[F(0)][i][j])
            + R(M_at[F(1)][i][j] - M_at[F(-1)][i][j]) * gam / I(2)
            + R(M_at[F(1)][i][j] + M_at[F(-1)][i][j] - 2 * M_at[F(0)][i][j]) * gam ** 2 / I(2)
            for j in range(7)
        ]
        for i in range(7)
    ])
    # Verify M0_mp(gam)^T == M0_mp(-1 - gam) (self-adjointness of pairing!)
    require((M0_mp.T - M0_mp.subs(gam, -1 - gam)).applyfunc(sp.expand) == sp.zeros(7),
            "MP5 M0(gam)^T == M0(-1-gam)")
    # Verify det(M0_mp) = c * prod_{k=-5}^4 (gam - k) (exact 10 simple roots!)
    det_mp = sp.expand(M0_mp.det(method="domain-ge"))
    prod10 = I(1)
    for kv in range(-5, 5):
        prod10 *= (gam - kv)
    lc = sp.Poly(det_mp, gam).LC()
    require(lc != 0, "MP5 det M0 nonzero")
    require_eq(det_mp, lc * prod10, "MP5 det M0 has exact 10 simple roots {-5..4}")
    # Also check denom = vL^T M0'(0) vR = 48 (in units of sqrt(2))
    vR_sp = sp.Matrix([I(int(c)) for c in vR])
    vL_sp = sp.Matrix([I(int(c)) for c in vL])
    require_eq((vL_sp.T * M0_mp.diff(gam).subs(gam, I(0)) * vR_sp)[0], I(48),
               "MP5 denom = 48 sqrt(2)")
    # Cross-check M0_mp(2) * vR against direct bilinear pairing <vL, R(2) vR>
    r2_bil = s2_int(
        mp5_s2poly_bilinear(L0, B0, R0, O0, F(2), vR, vL, F)["R"][3],
        F, "MP5 <vL, R(2) vR>",
    )
    require_eq(R(r2_bil), (vL_sp.T * M0_mp.subs(gam, I(2)) * vR_sp)[0],
               "MP5 M0(2) == bilinear R(2)")

    # 4. Exact S2Poly bilinear pairing for Riem2, Riem2_sq, Riem3, Riem3_b, W1, W2, W_II
    L2s, Bs, R2s, Om_s = sp.symbols("L2s Bs R2s Om_s", positive=True)
    R_bg = -(Bs * L2s ** 2 - 4 * Bs * Om_s ** 2 * R2s ** 2
             - 16 * L2s ** 2 * R2s + 16 * L2s * R2s ** 2) / (8 * L2s ** 2 * R2s ** 2)
    L0_bg = sp.sqrt(Bs / I(2)) * L2s * R2s * R_bg
    grad0 = [sp.diff(L0_bg, v) for v in (L2s, Bs, R2s)]
    bg0_sub = {L2s: R(1, 4), Bs: I(2), R2s: R(1, 4), Om_s: R(1, 2)}
    J_mp = sp.Matrix([
        [sp.cancel(sp.diff(gr, w).subs(bg0_sub)) for w in (L2s, Bs, Om_s)]
        for gr in grad0
    ])
    bg_grad = {}
    for idx in range(3):
        args = [Dual(L0), Dual(B0), Dual(R0), Dual(O0)]
        args[idx] = Dual(args[idx].a, F(1))
        rb = mp5_s2poly_bilinear(*args, Dual(F(0)), [Dual(F(0))] * 7,
                                 [Dual(F(0))] * 7, DF, do_hd=True, do_w4=True)
        for key, jet in rb.items():
            cv = s2_const(jet[0], Dual(F(0)), f"MP5 bg {key}")
            gv = cv.b + (cv.a * F(1, 4) if idx == 1 else F(0))
            bg_grad.setdefault(key, []).append(R(gv))
    dR_bil = []
    for idx in (0, 1, 3):
        args = [Dual(L0), Dual(B0), Dual(R0), Dual(O0)]
        args[idx] = Dual(args[idx].a, F(1))
        rb = mp5_s2poly_bilinear(*args, Dual(F(0)), [Dual(c) for c in vR],
                                 [Dual(c) for c in vL], DF, do_hd=False)
        iv = s2_int(rb["R"][3], DF, f"MP5 dR_bil[{idx}]")
        dR_bil.append(R(iv.b + (iv.a * F(1, 4) if idx == 1 else F(0))))
    hd_res = mp5_s2poly_bilinear(L0, B0, R0, O0, F(0), vR, vL, F,
                                 do_hd=True, do_w4=True)
    # Verify both cubic Riemann invariants give hat_gamma = 0 (consistent with
    # the 5D Schouten identity relating the two cubic Weyl contractions).
    for key, exp_hg in (
        ("Riem2", R(-112, 5)),
        ("Riem2_sq", R(4608, 5)),
        ("Riem3", I(0)),
        ("Riem3_b", I(0)),
        ("W1", R(-34848, 5)),
        ("W2", R(26496, 5)),
        ("W_II", I(-4320)),
    ):
        sh = -exact_inv(J_mp, "J_mp") * sp.Matrix(bg_grad[key])
        hd_i = R(s2_int(hd_res[key][3], F, f"MP5 <vL, {key} vR>"))
        hg = sp.cancel(-(hd_i + sum(dR_bil[i] * sh[i] for i in range(3))) / I(48))
        require_eq(hg, exp_hg, f"MP5 bilinear {key}")
    # Also check bg W_II = 2880 (vol = 1/16) and t_8 t_8 C^4 / 768 = W_II on
    # 4D Schw (72), 5D Schw-AdS (180), and 5D MP5 bg (2880)
    require_eq(s2_const(hd_res["W_II"][0], F(0), "W_II bg") * 16, F(2880), "MP5 W_II bg")
    for dim, k_fn, exp_w, nm in (
        (4, lambda a, b: -2 if (a, b) in ((0, 1), (2, 3)) else 1, 72, "4D Schw"),
        (5, lambda a, b: -3 if (a, b) == (0, 1) else (1 if a in (0, 1) else -1), 180, "5D Schw-AdS"),
    ):
        bivs = [(a, b) for a in range(dim) for b in range(a + 1, dim)]
        ks = [k_fn(a, b) for a, b in bivs]
        nb = len(bivs)

        def tr4(p, q, rv, sv):
            def step(idx, u):
                a, b = bivs[idx]
                return (b, 1) if u == a else ((a, -1) if u == b else None)
            tot = 0
            for u0 in bivs[p]:
                r1 = step(p, u0)
                r2 = step(q, r1[0])
                if r2 is None:
                    continue
                r3 = step(rv, r2[0])
                if r3 is None:
                    continue
                r4 = step(sv, r3[0])
                if r4 is not None and r4[0] == u0:
                    tot += r1[1] * r2[1] * r3[1] * r4[1]
            return tot

        t8_sum = 0
        for i1 in range(nb):
            for i2 in range(nb):
                for i3 in range(nb):
                    for i4 in range(nb):
                        t2p = (
                            (4 if i1 == i2 and i3 == i4 else 0)
                            + (4 if i1 == i3 and i2 == i4 else 0)
                            + (4 if i1 == i4 and i2 == i3 else 0)
                        )
                        tv = 8 * (tr4(i1, i2, i3, i4) + tr4(i1, i3, i2, i4)
                                  + tr4(i1, i3, i4, i2)) - 2 * t2p
                        if tv:
                            t8_sum += tv * tv * ks[i1] * ks[i2] * ks[i3] * ks[i4]
        require_eq(F(t8_sum, 768), F(exp_w), f"t8t8/768 {nm}")
        # Also verify W = W_1 + W_2 / 2 directly on the same diagonal Weyl tensor
        def cw(a, b, c, d_i):
            if a == b or c == d_i:
                return 0
            kv = k_fn(a, b) if a < b else k_fn(b, a)
            if a == c and b == d_i:
                return kv
            if a == d_i and b == c:
                return -kv
            return 0
        p1_d: dict[tuple[int, int, int, int], int] = {}
        p2_d: dict[tuple[int, int, int, int], int] = {}
        for m_i in range(dim):
            for n_i in range(dim):
                nz1 = [(h, k, cw(h, m_i, n_i, k))
                       for h in range(dim) for k in range(dim) if cw(h, m_i, n_i, k)]
                for h, k, va in nz1:
                    for p, q, vb in nz1:
                        key = (h, k, p, q)
                        p1_d[key] = p1_d.get(key, 0) + va * vb
                if m_i != n_i:
                    nz2 = [(m_i, n_i, cw(m_i, n_i, m_i, n_i)),
                           (n_i, m_i, cw(n_i, m_i, m_i, n_i))]
                    for h, k, va in nz2:
                        for p, q, vb in nz2:
                            key = (h, k, p, q)
                            p2_d[key] = p2_d.get(key, 0) + va * vb
        w1_d = sum(v * p1_d.get((h, p, q, k), 0) for (h, k, p, q), v in p1_d.items())
        w2_d = sum(v * p1_d.get((h, p, q, k), 0) for (h, k, p, q), v in p2_d.items())
        require_eq(F(w1_d) + F(w2_d, 2), F(exp_w), f"W1+W2/2 {nm}")

    # Also verify t_8 t_8 C^4 / 768 = 2880 directly on the 5D flat MP5 background
    # in the Lorentzian orthonormal frame at (y, x) = (0, 0), eta = diag(-1,1,1,1,1).
    def ev0_p(poly: tuple) -> Fraction:
        return poly[0][0] if poly[0] else F(0)

    s2_mp = sp.sqrt(I(2))
    e_fr = [
        [I(2), I(0), I(1), I(0), I(0)],
        [I(0), I(2), I(0), I(0), I(0)],
        [I(0), I(0), I(1) / s2_mp, I(0), I(0)],
        [I(0), I(0), I(0), I(2), I(0)],
        [I(0), I(0), I(0), I(0), I(2)],
    ]
    eta5 = [-1, 1, 1, 1, 1]
    for a in range(5):
        for b in range(5):
            gab = sp.expand(sum(
                e_fr[a][m_i] * e_fr[b][n_i] * R(ev0_p(g0[m_i][n_i][0]))
                for m_i in range(5) if e_fr[a][m_i] != 0
                for n_i in range(5) if e_fr[b][n_i] != 0
            ))
            require_eq(gab, I(eta5[a] if a == b else 0), f"MP5 frame eta[{a},{b}]")
    bivs5 = [(a, b) for a in range(5) for b in range(a + 1, 5)]
    adj_r: list[list[tuple[int, int]]] = [[] for _ in range(10)]
    for i1, (a, b) in enumerate(bivs5):
        for i2 in range(i1, 10):
            c, d_i = bivs5[i2]
            rv_on = sp.expand(sum(
                e_fr[a][m_i] * e_fr[b][n_i] * e_fr[c][p] * e_fr[d_i][q]
                * R(ev0_p(Rdn[m_i][n_i][p][q][0]))
                for m_i in range(5) if e_fr[a][m_i] != 0
                for n_i in range(5) if e_fr[b][n_i] != 0
                for p in range(5) if e_fr[c][p] != 0
                for q in range(5) if e_fr[d_i][q] != 0
            ))
            if rv_on != 0:
                iv_on = int(to_frac(rv_on, f"MP5 R_on[{a},{b},{c},{d_i}]"))
                require_eq(rv_on, I(iv_on), f"MP5 R_on int [{a},{b},{c},{d_i}]")
                adj_r[i1].append((i2, iv_on))
                if i2 != i1:
                    adj_r[i2].append((i1, iv_on))

    def tr4_eta(p, q, rv, sv):
        def step(idx, u):
            a, b = bivs5[idx]
            if u == a:
                return (b, eta5[a])
            if u == b:
                return (a, -eta5[b])
            return None
        tot = 0
        for u0 in bivs5[p]:
            r1 = step(p, u0)
            r2 = step(q, r1[0])
            if r2 is None:
                continue
            r3 = step(rv, r2[0])
            if r3 is None:
                continue
            r4 = step(sv, r3[0])
            if r4 is not None and r4[0] == u0:
                tot += r1[1] * r2[1] * r3[1] * r4[1]
        return tot

    tr2_5 = [-2 * eta5[a] * eta5[b] for a, b in bivs5]
    t8_nz: dict[tuple[int, int, int, int], int] = {}
    for i1 in range(10):
        for i2 in range(10):
            for i3 in range(10):
                for i4 in range(10):
                    t2p = (
                        (tr2_5[i1] * tr2_5[i3] if i1 == i2 and i3 == i4 else 0)
                        + (tr2_5[i1] * tr2_5[i2] if i1 == i3 and i2 == i4 else 0)
                        + (tr2_5[i1] * tr2_5[i2] if i1 == i4 and i2 == i3 else 0)
                    )
                    tv = 8 * (tr4_eta(i1, i2, i3, i4) + tr4_eta(i1, i3, i2, i4)
                              + tr4_eta(i1, i3, i4, i2)) - 2 * t2p
                    if tv:
                        t8_nz[(i1, i2, i3, i4)] = tv
    t8_mp = 0
    for (i1, i2, i3, i4), tv1 in t8_nz.items():
        for j1, v1 in adj_r[i1]:
            for j2, v2 in adj_r[i2]:
                for j3, v3 in adj_r[i3]:
                    for j4, v4 in adj_r[i4]:
                        tv2 = t8_nz.get((j1, j2, j3, j4), 0)
                        if tv2:
                            t8_mp += tv1 * tv2 * v1 * v2 * v3 * v4
    require_eq(F(t8_mp, 768), F(2880), "t8t8/768 5D MP5 bg")

    # 5. Verify ingoing EF gauge smoothness of MP5 ell=2 (vR and O(eps) shift)
    # dv = dt + drho/rho^2, dpsi_EF = dpsi + Om drho/rho (with Om_eps at O(eps)).
    # For h_tp = utp V rho dt dphi, dA_t = uat S rho dt, with utp = -hg/2, uat = 2 hg:
    #   dt = dv - drho/rho^2 induces (at O(rho^{gam-1})):
    #     -2 utp V (drho/rho) dphi = +hg * 3 x (1-x^2) (drho/rho) dphi
    #     -2 B^2 uat S (drho/rho) e^psi = -2 B^2 (2 hg) S (drho/rho) e^psi.
    #   Under xi = rho^gam (xi^phi d_phi + xi^psi d_psi):
    #     L_xi g_{rho, phi} (base) = R2^2 (1-x^2) gam xi^phi rho^{gam-1}
    #     L_xi g_{rho, psi} (fiber) = B^2 gam (xi^psi - (x/2) xi^phi) rho^{gam-1}.
    #   With phi = phi_2 - phi_1, psi = (phi_1 + phi_2)/2 (so dpsi - x/2 dphi = cos^2(th/2) dphi_1 + sin^2(th/2) dphi_2):
    #     xi^phi = -6 x, xi^psi = 2 S + (x/2)(-6 x) = (3 x^2 - 1) - 3 x^2 = -1!
    #     => xi^{phi_1} = xi^psi - xi^phi/2 = 3 x - 1, xi^{phi_2} = xi^psi + xi^phi/2 = -3 x - 1!
    x_s = sp.symbols("x_s")
    dv_s, drho_s, rho_s, dphi_s, dpsi_ef, Om_e = sp.symbols(
        "dv_s drho_s rho_s dphi_s dpsi_ef Om_e"
    )
    e_psi_ef = (
        (dpsi_ef - Om_e * drho_s / rho_s)
        - x_s * dphi_s / I(2)
        - Om_e * rho_s * (dv_s - drho_s / rho_s ** 2)
    )
    require_zero(sp.expand(e_psi_ef).coeff(drho_s), "EF e^psi drho coeff = 0")
    require_eq(e_psi_ef, dpsi_ef - x_s * dphi_s / I(2) - Om_e * rho_s * dv_s,
               "EF e^psi regular")
    S_x = (3 * x_s ** 2 - 1) / I(2)
    V_x = 3 * x_s * (1 - x_s ** 2)
    xi_phi = -6 * x_s
    xi_psi = I(-1)
    require_zero(R(1, 4) * (1 - x_s ** 2) * xi_phi - (-R(1, 2)) * V_x, "EF xi_phi cancels g_{rho,phi}")
    require_zero((xi_psi - x_s * xi_phi / I(2)) - 2 * S_x, "EF xi_psi cancels g_{rho,psi}")
    require_eq(xi_psi - xi_phi / I(2), 3 * x_s - 1, "EF xi^{phi_1}")
    require_eq(xi_psi + xi_phi / I(2), -3 * x_s - 1, "EF xi^{phi_2}")
    # Note: also check d(X_GB) orthonormal-frame Riemann of MP5 bg at x = 0:
    # R_{0134}=-2, R_{0202}=2, R_{0303}=-2, R_{0314}=-4, R_{0413}=-2,
    # R_{1212}=2, R_{1414}=-2, R_{2323}=-2, R_{2424}=2 => Riem^2 = -96.
    require_eq(4 * (2 * (-4) + 4 + 4 + 2 * (-16) + 2 * (-4) + 4 + 4 + 4 + 4), -96,
               "MP5 orthonormal Riem^2")


def suite5_mp5_ads():
    Q22, QF = make_quad(22)
    D22, DF22 = make_dual(QF)
    vs3 = QF(3, 5)
    L3, B3, R3 = QF(5, 56), QF(16, 5), QF(1, 4)
    O3 = Q22(0, F(5, 112))
    vR3 = [QF(100, 11), QF(100, 11), QF(64, 11), QF(-200, 11), QF(0), QF(1), QF(0)]
    PZ = ((), 0)
    comps = [(0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2), (3, 3), (3, 4), (4, 4)]

    # 1. Exact S2Poly over Q(sqrt(22)) for bg and vR3 (ALL 15 components!)
    g0, _, _, _, Ein0, HGB, XGB, S, (padd, psub, psc, pmul, _) = mp5_s2poly_eom(
        L3, B3, R3, O3, QF(0), vR3, 3, QF, need_gb=True
    )
    for a in range(5):
        for b in range(a, 5):
            require(psub(Ein0[a][b][0], psc(6 * vs3, g0[a][b][0])) == PZ,
                    f"MP-AdS5 bg EOM[{a},{b}]")
            require(psub(Ein0[a][b][1], psc(6 * vs3, g0[a][b][1])) == PZ,
                    f"MP-AdS5 vR3 EOM[{a},{b}]")
    require(XGB[1] != PZ, "MP-AdS5 dXGB[vR3] != 0 (not pure gauge)")

    # 2. Verify dim ker = 1 at gam = 0 and solve for (dv, hg) with dv[5] = 0,
    #    then verify ALL 15 components identically in x via S2Poly!
    basis_E = []
    for j in range(7):
        ej = [QF(0)] * 7
        ej[j] = QF(1)
        gj, _, _, _, Ej, _, _, _, _ = mp5_s2poly_eom(
            L3, B3, R3, O3, QF(0), ej, 3, QF, need_gb=False
        )
        basis_E.append([psub(Ej[a][b][1], psc(6 * vs3, gj[a][b][1])) for a, b in comps])
    xs = [QF(1, 5), QF(2, 5), QF(3, 5), QF(4, 5)]
    M_ker = []
    for x0 in xs:
        for ri in range(9):
            M_ker.append([s2_eval(basis_E[j][ri], x0, QF(0), QF(1)) for j in range(7)])
    require(rank_exact(M_ker, QF(0), QF(1)) == 6, "MP-AdS5 dim ker == 1")

    gg, _, _, _, Eg, _, _, _, _ = mp5_s2poly_eom(
        D22(L3), D22(B3), D22(R3), D22(O3), D22(QF(0), QF(1)),
        [D22(c) for c in vR3], 3, DF22, need_gb=False,
    )
    dE_g = [
        psub(s2_dual_part(Eg[a][b][1], QF(0)),
             psc(6 * vs3, s2_dual_part(gg[a][b][1], QF(0))))
        for a, b in comps
    ]
    sh3_GB = (QF(-361, 392), QF(-916, 25), Q22(0, F(31673, 68992)))
    # Exact d(L3, B3, O3)/d(vs) at vs = 3/5:
    # L2^2 = 1/(4(1+3 vs)), B^2 = 2(1+vs), Om = sqrt((1+2 vs)/(1+vs))/(2(1+3 vs))
    vs_s = sp.symbols("vs_s", positive=True)
    dOm_vs = sp.expand(sp.diff(
        sp.sqrt((1 + 2 * vs_s) / (1 + vs_s)) / (2 * (1 + 3 * vs_s)), vs_s
    ).subs(vs_s, R(3, 5)))
    dOm_c = to_frac(dOm_vs / sp.sqrt(I(22)), "dOm_vs")
    sh3_vs = (QF(-75, 784), QF(2), Q22(0, dOm_c))

    cols = [0, 1, 2, 3, 4, 6]
    A_mat = []
    for x0 in xs:
        for ri in range(9):
            A_mat.append(
                [s2_eval(basis_E[j][ri], x0, QF(0), QF(1)) for j in cols]
                + [s2_eval(dE_g[ri], x0, QF(0), QF(1))]
            )

    def solve_and_verify_s2(name, sh, src0_fn, src1_fn, exp_hg):
        gb, _, _, _, Eb, _, _, _, _ = mp5_s2poly_eom(
            D22(L3, sh[0]), D22(B3, sh[1]), D22(R3, QF(0)), D22(O3, sh[2]),
            D22(QF(0)), [D22(c) for c in vR3], 3, DF22, need_gb=False,
        )
        rhs = []
        for x0 in xs:
            for a, b in comps:
                s_ab = padd(
                    psub(s2_dual_part(Eb[a][b][1], QF(0)),
                         psc(6 * vs3, s2_dual_part(gb[a][b][1], QF(0)))),
                    src1_fn(a, b),
                )
                rhs.append(-s2_eval(s_ab, x0, QF(0), QF(1)))
        sol = solve_linear_exact(A_mat, rhs, QF(0), QF(1))
        hg = sol[6]
        require(hg == exp_hg, f"MP-AdS5 {name} hg = {hg.to_sp()} != {exp_hg.to_sp()}")
        dv = [sol[0], sol[1], sol[2], sol[3], sol[4], QF(0), sol[5]]
        # Full S2Poly verification of ALL 15 components identically in x!
        gd, _, _, _, Ed, _, _, _, _ = mp5_s2poly_eom(
            D22(L3, sh[0]), D22(B3, sh[1]), D22(R3, QF(0)), D22(O3, sh[2]),
            D22(QF(0), hg), [D22(vR3[i], dv[i]) for i in range(7)],
            3, DF22, need_gb=False,
        )
        for a in range(5):
            for b in range(a, 5):
                r0 = padd(
                    psub(s2_dual_part(Ed[a][b][0], QF(0)),
                         psc(6 * vs3, s2_dual_part(gd[a][b][0], QF(0)))),
                    src0_fn(a, b),
                )
                r1 = padd(
                    psub(s2_dual_part(Ed[a][b][1], QF(0)),
                         psc(6 * vs3, s2_dual_part(gd[a][b][1], QF(0)))),
                    src1_fn(a, b),
                )
                require(r0 == PZ, f"MP-AdS5 {name} bg EOM[{a},{b}]")
                require(r1 == PZ, f"MP-AdS5 {name} lin EOM[{a},{b}]")

    solve_and_verify_s2(
        "GB", sh3_GB,
        lambda a, b: padd(HGB[a][b][0], psc(12 * vs3 * vs3, g0[a][b][0])),
        lambda a, b: padd(HGB[a][b][1], psc(12 * vs3 * vs3, g0[a][b][1])),
        QF(-15650, 543),
    )
    solve_and_verify_s2(
        "vs", sh3_vs,
        lambda a, b: psc(QF(-6), g0[a][b][0]),
        lambda a, b: psc(QF(-6), g0[a][b][1]),
        QF(-3125, 3801),
    )

    # 3. Sen entropy == Jacobson-Myers == CRT Eq. (4.23) at q = 0, xi = 0
    L2s, Bs, R2s, Om_s, eps = sp.symbols("L2s Bs R2s Om_s eps", positive=True)
    R_bg = -(Bs * L2s ** 2 - 4 * Bs * Om_s ** 2 * R2s ** 2
             - 16 * L2s ** 2 * R2s + 16 * L2s * R2s ** 2) / (8 * L2s ** 2 * R2s ** 2)
    GB_bg = -(3 * Bs ** 2 * Om_s ** 2 - 4 * Bs * L2s - 16 * Bs * Om_s ** 2 * R2s
              + 64 * L2s * R2s) / (8 * L2s ** 2 * R2s ** 2)
    bg3 = {L2s: R(5, 56), Bs: R(16, 5), R2s: R(1, 4), Om_s: 5 * sp.sqrt(I(22)) / I(112)}
    require_eq(GB_bg.subs(bg3), s2_const(XGB[0], QF(0), "MP-AdS5 XGB_0").to_sp(),
               "MP-AdS5 GB_bg matches S2Poly")
    f0_s = sp.sqrt(Bs) * L2s * R2s * (R_bg + 12 * vs_s)
    f1_s = sp.sqrt(Bs) * L2s * R2s * (GB_bg - 24 * vs_s ** 2)
    bg_s = {
        L2s: I(1) / (4 * (1 + 3 * vs_s)),
        Bs: 2 * (1 + vs_s),
        R2s: R(1, 4),
        Om_s: sp.sqrt((1 + 2 * vs_s) / (1 + vs_s)) / (2 * (1 + 3 * vs_s)),
    }
    S0_sen = sp.cancel((Om_s * sp.diff(f0_s, Om_s) - f0_s).subs(bg_s))
    dS_j_sen = sp.cancel(-f1_s.subs(bg_s) / S0_sen)
    S0_v = 4 * sp.pi * vs_s ** R(3, 2) * sp.sqrt(2 * (1 + vs_s))
    twoJ0_v = 4 * sp.sqrt(I(2)) * vs_s ** R(3, 2) * (1 + vs_s) * sp.sqrt(1 + 2 * vs_s)
    dlnS0_s = sp.cancel(sp.diff(S0_v, vs_s) / S0_v)
    dlnJ0_s = sp.cancel(sp.diff(twoJ0_v, vs_s) / twoJ0_v)
    dlnS_Ja_sen = sp.cancel(dS_j_sen + 12 * vs_s * (1 - dlnS0_s / dlnJ0_s))
    require_eq(dlnS_Ja_sen, 3 * (vs_s + 2) * (5 * vs_s + 2) / (3 * vs_s + 1),
               "MP-AdS5 Sen dln(S/a)|_{J/a}")
    # Also check dlnS_a_rH: Sen == Jacobson-Myers = 187/40 at vs = 3/5
    v3 = R(3, 5)
    j_tot = sp.diff((f0_s + eps * f1_s).subs(vs_s, v3), Om_s)
    j0 = sp.cancel(j_tot.subs(eps, I(0)).subs(bg3))
    dj_rH = sp.cancel(sp.diff(j_tot.subs({
        L2s: bg3[L2s] + eps * sh3_GB[0].to_sp(),
        Bs: bg3[Bs] + eps * sh3_GB[1].to_sp(),
        R2s: R(1, 4),
        Om_s: bg3[Om_s] + eps * sh3_GB[2].to_sp(),
    }), eps).subs(eps, I(0)))
    dlnS_a_sen = sp.cancel(
        (-f1_s.subs(vs_s, v3).subs(bg3) + bg3[Om_s] * dj_rH) / S0_sen.subs(vs_s, v3)
        + 12 * v3
    )
    dlnS_a_jm = sp.cancel(sh3_GB[1].to_sp() / (2 * R(16, 5)) + 2 * (8 - 2 * R(16, 5)) + 12 * v3)
    require_eq(dlnS_a_jm, R(187, 40), "MP-AdS5 JM 187/40")
    require_eq(dlnS_a_sen, dlnS_a_jm, "MP-AdS5 Sen == JM")
    require_eq(dj_rH / j0 + 12 * v3, R(-2591, 220), "MP-AdS5 dlnJ_a_rH")

    # CRT Eq. (4.23) at q = 0, xi = 0, g = 1, a_CFT = 1
    rp, ac = sp.symbols("rp ac", positive=True)
    R2c = rp ** 2 + ac ** 2
    Xi = I(1) - ac ** 2
    mc = R2c ** 2 * (1 + rp ** 2) / (2 * rp ** 2)
    Vp = sp.diff(R2c ** 2 * (1 + rp ** 2) / rp ** 2, rp)
    Tc = sp.cancel(Vp * rp ** 2 / (4 * sp.pi * R2c ** 2))
    Omc = ac * (1 + rp ** 2) / R2c
    W0c = 2 * (mc - R2c ** 2) / Xi ** 2
    W1c = (-9 * mc ** 2 / R2c ** 2 + 32 * ac ** 2 * mc ** 2 / R2c ** 3
           - 24 * ac ** 4 * mc ** 2 / R2c ** 4) / Xi ** 2
    Wc = W0c + eps * W1c
    JT = sp.Matrix([[sp.diff(Tc, rp), sp.diff(Tc, ac)],
                    [sp.diff(Omc, rp), sp.diff(Omc, ac)]])
    dWc = sp.Matrix([sp.diff(Wc, rp), sp.diff(Wc, ac)])
    rp_s = sp.sqrt(vs_s / (2 * (1 + vs_s)))
    ac_s = sp.sqrt(vs_s * (1 + 2 * vs_s) / (2 * (1 + vs_s) ** 2))
    require_zero(Tc.subs({rp: rp_s, ac: ac_s}), "CCLP T=0")
    require_eq(R2c.subs({rp: rp_s, ac: ac_s}) / Xi.subs(ac, ac_s), vs_s, "CCLP r_DR^2 = vs")
    Om0_v = sp.sqrt(1 + 2 * vs_s) / sp.sqrt(2 * vs_s)
    E0_v = vs_s * (8 * vs_s ** 2 + 13 * vs_s + 6)
    require_eq(W0c.subs({rp: rp_s, ac: ac_s}), vs_s * (vs_s + 2), "CCLP W0")
    require_eq(Omc.subs({rp: rp_s, ac: ac_s}) ** 2, Om0_v ** 2, "CCLP Om0")
    require_eq(vs_s * (vs_s + 2) + Om0_v * twoJ0_v, E0_v, "CCLP E0")
    # Evaluate CRT at vs = 3/5 (and check symbolic/exact match to Sen!)
    rp_v, ac_v = sp.sqrt(R(3, 16)), sp.sqrt(R(33, 128))
    JT_v = JT.subs({rp: rp_v, ac: ac_v}).T
    SJ = -(exact_inv(JT_v, "CRT MP JT.T", det_method="berkowitz")
           * dWc.subs({rp: rp_v, ac: ac_v}))
    Sc, twoJc = sp.cancel(SJ[0]), sp.cancel(SJ[1])
    Ec = sp.cancel(Wc.subs({rp: rp_v, ac: ac_v}) + Omc.subs({rp: rp_v, ac: ac_v}) * twoJc)
    require_eq(Sc.subs(eps, I(0)), S0_v.subs(vs_s, v3), "CCLP S0(3/5)")
    require_eq(twoJc.subs(eps, I(0)), twoJ0_v.subs(vs_s, v3), "CCLP 2J0(3/5)")
    require_eq(Ec.subs(eps, I(0)), E0_v.subs(vs_s, v3), "CCLP E0(3/5)")
    dlnS_Om = sp.cancel(sp.diff(Sc, eps) / Sc.subs(eps, I(0)))
    dlnJ_Om = sp.cancel(sp.diff(twoJc, eps) / twoJc.subs(eps, I(0)))
    dlnE_Om = sp.cancel(sp.diff(Ec, eps) / Ec.subs(eps, I(0)))
    dlnS0 = sp.cancel(dlnS0_s.subs(vs_s, v3))
    dlnJ0 = sp.cancel(dlnJ0_s.subs(vs_s, v3))
    dlnE0 = sp.cancel((sp.diff(E0_v, vs_s) / E0_v).subs(vs_s, v3))
    fac = R(5, 24)  # eps_GB = eps / (8 * 3/5)
    require_eq(dlnS_Om - dlnS0 * dlnJ_Om / dlnJ0, R(325, 112), "CRT dlnS|_Ja 325/112")
    require_eq(dlnS_Ja_sen.subs(vs_s, v3) * fac, R(325, 112), "Sen == CRT dlnS|_Ja")

    hg_r3 = R(-15650, 543)
    dg_dvs3 = R(-3125, 3801)
    K_r = hg_r3 * fac
    K_Sa = (hg_r3 - dg_dvs3 * dlnS_a_jm / dlnS0) * fac
    K_Om = K_Sa + dg_dvs3 * dlnS_Om / dlnS0
    mp_schemes = [
        ("r_+/L", K_r, R(-39125, 6516)),
        ("S/a", K_Sa, R(-587000, 102627)),
        ("S/c", K_Om - dg_dvs3 * (dlnS_Om - 1) / dlnS0, R(-617000, 102627)),
        ("J/a", K_Om - dg_dvs3 * dlnJ_Om / dlnJ0, R(-4718375, 718389)),
        ("J/c", K_Om - dg_dvs3 * (dlnJ_Om - 1) / dlnJ0, R(-697625, 102627)),
        ("E/a", K_Om - dg_dvs3 * dlnE_Om / dlnE0, R(-24607375, 3831408)),
        ("E/c", K_Om - dg_dvs3 * (dlnE_Om - 1) / dlnE0, R(-25649875, 3831408)),
        ("Omega_H", K_Om, R(-2976125, 410508)),
        ("E/(gJ)", K_Om - dg_dvs3 * (dlnE_Om - dlnJ_Om) / (dlnE0 - dlnJ0),
         R(-22898375, 3113019)),
    ]
    for nm, kv, exp_k in mp_schemes:
        require_eq(kv, exp_k, f"MP-AdS5 K_{nm}")
        require_neg_rat(exp_k, f"MP-AdS5 K_{nm} < 0")
    # Also verify K_{J/a} directly from Sen dlnJ_a_rH
    require_eq((hg_r3 - dg_dvs3 * R(-2591, 220) / dlnJ0) * fac, R(-4718375, 718389),
               "MP-AdS5 K_{J/a} Sen direct")
    # Verify strict monotonicity of E/(gJ) at vs = 3/5 (and all vs > 0: dlnE0 - dlnJ0 < 0!)
    require_neg_rat(dlnE0 - dlnJ0, "MP-AdS5 dln(E/J)/dvs < 0 at 3/5")
    num_ej, den_ej = sp.fraction(sp.cancel(dlnJ0_s - sp.diff(E0_v, vs_s) / E0_v))
    require_pos_poly(num_ej, [vs_s], "MP-AdS5 E/J strictly decreasing num")
    require_pos_poly(den_ej, [vs_s], "MP-AdS5 E/J strictly decreasing den",
                     strict_const=False)

    # 4. 5D Maxwell non-degeneracy on MP-AdS_5 (for A ^ R ^ R decoupling in Corollary 4.1)
    # A_5 = a + chi (dpsi + A_KK), m = 0, C-even (a_t, a_phi, chi), lam = ell(ell+1).
    lam_m, gam_m = sp.symbols("lam_m gam_m")
    Ek = Om_s / L2s
    Bk = I(1) / (2 * R2s)
    gm2 = -I(1) - gam_m
    M_max = sp.Matrix([
        [(gam_m + 1) * (gm2 + 1) + L2s * lam_m / R2s, I(0), -(gm2 + 1) * Ek],
        [I(0), -lam_m * gam_m * gm2 / (L2s * R2s) - lam_m ** 2 / R2s ** 2,
         -lam_m * Bk / R2s],
        [-(gam_m + 1) * Ek, -lam_m * Bk / R2s,
         Ek ** 2 - Bk ** 2 - (gam_m * gm2 / L2s + lam_m / R2s) / Bs],
    ])
    det_max_0 = sp.cancel(M_max.subs(gam_m, I(0)).det())
    require_eq(
        det_max_0,
        lam_m ** 3 * (L2s ** 2 * lam_m - Bs * Om_s ** 2 * R2s) / (Bs * L2s * R2s ** 4),
        "MP-AdS5 Maxwell det(gam=0)",
    )
    require_eq(det_max_0.subs(bg3).subs(lam_m, I(12)), R(656640, 7),
               "MP-AdS5 Maxwell ell=3 det(0) != 0")
    require_eq((Bs * Ek ** 2 * R2s).subs(bg3), R(22, 5), "MP-AdS5 Maxwell B^2 Ek^2 R2^2")
    det_max_l0 = sp.cancel(M_max.extract([0, 2], [0, 2]).subs(lam_m, I(0)).det())
    zm = gam_m * (gam_m + 1)
    require_eq(det_max_l0, zm * (Bs * L2s - 4 * R2s ** 2 * zm) / (4 * Bs * L2s * R2s ** 2),
               "MP-AdS5 Maxwell ell=0 det")
    require_eq((Bs * L2s / (4 * R2s ** 2)).subs(bg3), R(8, 7), "MP-AdS5 Maxwell z_chi = 8/7")
    require_eq((Bk ** 2 - Ek ** 2).subs(bg3), R(-3, 2), "MP-AdS5 Maxwell Bk^2 - Ek^2 = -3/2")


# =========================================================================
# Suite 6: One-loop D = 4, 5 QED and scalar QED (Proposition 5)
# =========================================================================

def suite6_oneloop(weyl_ens, w_syms, k2):
    c3, c6, tc7, tc8 = w_syms
    xi, dg = sp.symbols("xi dg")

    # 1. Vassilevich (hep-th/0306138v3) Eqs. (4.28)-(4.29) in MTW conventions
    # (R^{Vass}_{ijkl} = -R^{MTW}_{ijkl}, Ric^{Vass} = Ric^{MTW}, R^{Vass} = R^{MTW}).
    # Using IBP + Bianchi + on-shell Maxwell (nabla_a F^{ab} = 0):
    #   (nabla_k F_{ij})^2 = -2 RicF2 + RiemF2 + total deriv,
    #   F_{ij} Box F_{ij}  = -(nabla_k F_{ij})^2 + total deriv.
    # Complex scalar: E = -xi R, Omega_{ij} = i e F_{ij} (Omega^2 = -e^2 F^2).
    # 360 a_4 (pure R^2): [R^2, Ric^2, Riem^2]
    a4_s = [5 - 60 * xi + 180 * xi ** 2, I(-2), I(2)]
    # 360 a_6 / e^2 (R F^2 terms, [R F^2, RicF2, RiemF2]):
    #   (8 - 12) * (-1) * (nabla F)^2 = +4 (-2 RicF2 + RiemF2) = [0, -8, 4]
    #   -6 (-R^{MTW}) (-F F) = -6 RiemF2
    #   -4 Ric (-F F) = +4 RicF2
    #   +5 R (-F^2) = -5 R F^2
    #   +30 (-xi R) (-F^2) = +30 xi R F^2
    a6_s = [30 * xi - 5, -8 + 4, 4 - 6]
    require_eq(a6_s[0], 30 * xi - 5, "a6_s R F^2")
    require_eq(a6_s[1], I(-4), "a6_s RicF2")
    require_eq(a6_s[2], I(-2), "a6_s RiemF2")

    # Dirac (parity-even, factor -1/2, tr(1) = dg):
    #   E = -R/4 + E_F, E_F = (i e / 2) gamma^{ab} F_{ab},
    #   tr(gamma^{ab} gamma^{cd}) = -dg (d^{ac} d^{bd} - d^{ad} d^{bc}),
    #   => tr(E_F^2) = (-e^2/4) * (-2 dg) F^2 = +(dg/2) e^2 F^2.
    #   Omega_{ij} = i e F_{ij} + Omega^R_{ij}, Omega^R_{ij} = (1/4) R^{MTW}_{ijab} gamma^{ab},
    #   tr(Omega^R_{ij} Omega^R_{ij}) = (1/16)(-2 dg) Riem^2 = -(dg/8) Riem^2.
    # 360 a_4 (incl. -1/2):
    a4_f = [
        -R(1, 2) * dg * (5 + 60 * (-R(1, 4)) + 180 * R(1, 16)),
        -R(1, 2) * dg * (-2),
        -R(1, 2) * dg * (2 + 30 * (-R(1, 8))),
    ]
    require_eq(a4_f[0].subs(dg, I(4)) / I(360), -R(1, 144), "Dirac a4 R^2")
    require_eq(a4_f[1].subs(dg, I(4)) / I(360), R(1, 90), "Dirac a4 Ric^2")
    require_eq(a4_f[2].subs(dg, I(4)) / I(360), R(7, 720), "Dirac a4 Riem^2")
    # 360 a_6 / (dg e^2) BEFORE -1/2:
    #   From scalar-like part (xi = 1/4): [30/4 - 5, -4, -2] = [5/2, -4, -2]
    #   From (60 E E_{;ii} + 30 E_{;i}^2) = -30 E_{;i}^2 -> -30 * (1/2) (nabla F)^2 = [0, +30, -15]
    #   From 60 E^3: 60 * 3 * (-R/4) * tr(E_F^2)/dg = -45/2 R F^2
    #   From 30 E^2 R: 30 * (1/2) R F^2 = +15 R F^2
    #   From 30 E Omega_{ij} Omega_{ij}: cross term 30 * 2 * (i e F_{ij}) * tr(E_F Omega^R_{ij})/dg
    #     = 60 * (i e) * (i e / 2) * (1/4) * (-2) RiemF2 = +15 RiemF2!
    #   (Note: -12 Omega^3 has tr(Omega^R) = 0, and 10 R E_{;kk}, 4 R_{jk} E_{;jk} have tr(E_F) = 0!)
    a6_f_raw = [R(5, 2) - R(45, 2) + 15, -4 + 30, -2 - 15 + 15]
    a6_f = [-R(1, 2) * dg * v for v in a6_f_raw]
    require_eq(a6_f[0].subs(dg, I(4)), I(10), "a6_f R F^2")
    require_eq(a6_f[1].subs(dg, I(4)), I(-52), "a6_f RicF2")
    require_eq(a6_f[2].subs(dg, I(4)), I(4), "a6_f RiemF2")

    # 2. Independent check via exact S^2 monopole heat kernel (Euler-Maclaurin)
    # Unit S^2 (R = 2, Vol = 4 pi, (4 pi t)^{-1} Vol = 1/t) with constant e F_{12} = B (q_m = B >= 0,
    # F^2 = 2 B^2, R F^2 = 4 B^2, RicF2 = 2 B^2, RiemF2 = 4 B^2).
    # Scalar (xi = 0): j = B + k (k >= 0), deg = 2j + 1, lam = j(j+1) - B^2 = (k + B + 1/2)^2 - B^2 - 1/4.
    #   sum_{k>=0} 2(k + a) exp(-t (k + a)^2) via Euler-Maclaurin:
    #   int_0^oo + (1/2) f(0) - sum_{r>=1} B_{2r}/(2r)! f^{(2r-1)}(0)!
    t_s, B_s, x_s = sp.symbols("t_s B_s x_s")

    def em_sum(a_shift, max_order: int = 4):
        fx = 2 * (x_s + a_shift) * sp.exp(-t_s * (x_s + a_shift) ** 2)
        # int_0^oo 2(x+a) e^{-t(x+a)^2} dx = e^{-t a^2} / t
        res = sp.exp(-t_s * a_shift ** 2) / t_s + R(1, 2) * fx.subs(x_s, I(0))
        # f^{(2r-1)}(0) starts at O(t^r) (except r=1 starts at O(1)); r = 1..max_order suffices for t^{max_order-1}
        cur = fx
        for rv in range(1, max_order + 1):
            cur = sp.diff(cur, x_s) if rv == 1 else sp.diff(cur, x_s, 2)
            res -= sp.bernoulli(2 * rv) / sp.factorial(2 * rv) * cur.subs(x_s, I(0))
        return res

    # t * K_s(t) = sum_{k=0}^4 a_{2k, S^2} t^k
    Ks = sp.series(
        t_s * sp.exp(t_s * (B_s ** 2 + R(1, 4) - 2 * xi)) * em_sum(B_s + R(1, 2), 4),
        t_s, I(0), 5,
    ).removeO()
    Ks = sp.expand(Ks)
    require_eq(Ks.subs(t_s, I(0)), I(1), "S^2 scalar a0")
    require_eq(Ks.coeff(t_s, 1), R(1, 3) - 2 * xi, "S^2 scalar a2")
    # a4 on S^2: (4 a4_0 + 2 a4_1 + 4 a4_2)/360 - (1/12) * 2 B^2
    require_eq(
        Ks.coeff(t_s, 2),
        (4 * a4_s[0] + 2 * a4_s[1] + 4 * a4_s[2]) / I(360) - B_s ** 2 / I(6),
        "S^2 scalar a4",
    )
    # a6 B^2 coeff on S^2: (4 a6_0 + 2 a6_1 + 4 a6_2) / 360
    require_eq(
        sp.expand(Ks.coeff(t_s, 3)).coeff(B_s, 2),
        (4 * a6_s[0] + 2 * a6_s[1] + 4 * a6_s[2]) / I(360),
        "S^2 scalar a6 B^2",
    )
    # a8 B^4 coeff on S^2: 7/360
    require_eq(sp.expand(Ks.coeff(t_s, 4)).coeff(B_s, 4), R(7, 360), "S^2 scalar a8 B^4")
    # S^2(B) x S^2(0) factorization fixes a6_0 = R F^2 coeff: a2(R_2) * a4(F_1^2)
    require_eq(360 * (R(1, 6) - xi) * (-R(1, 12)), a6_s[0], "S^2xS^2 scalar a6_0")

    # Dirac on unit S^2 (d_gamma = 2): 2 B zero modes + for k >= 1, deg = 2 * 2(B + k),
    # lam = (B + k)^2 - B^2 (Camporesi-Higuchi / monopole Dirac spectrum).
    # Note: 2 B + 2 * sum_{k>=1} 2(B+k) e^{-t((B+k)^2 - B^2)} = 2 e^{t B^2} em_sum(B) - 2 B!
    Kf = sp.series(
        -R(1, 2) * t_s * (2 * sp.exp(t_s * B_s ** 2) * em_sum(B_s, 4) - 2 * B_s),
        t_s, I(0), 5,
    ).removeO()
    Kf = sp.expand(Kf)
    require_eq(Kf.subs(t_s, I(0)), I(-1), "S^2 Dirac a0")
    require_eq(Kf.coeff(t_s, 1), R(1, 6), "S^2 Dirac a2")
    require_eq(
        Kf.coeff(t_s, 2),
        ((4 * a4_f[0] + 2 * a4_f[1] + 4 * a4_f[2]) / I(360)).subs(dg, I(2)) - B_s ** 2 / I(3),
        "S^2 Dirac a4",
    )
    require_eq(
        sp.expand(Kf.coeff(t_s, 3)).coeff(B_s, 2),
        ((4 * a6_f[0] + 2 * a6_f[1] + 4 * a6_f[2]) / I(360)).subs(dg, I(2)),
        "S^2 Dirac a6 B^2",
    )
    require_eq(sp.expand(Kf.coeff(t_s, 4)).coeff(B_s, 4), R(1, 45), "S^2 Dirac a8 B^4")
    # S^2 x S^2 factorization (before -1/2: a2 = (1/6 - 1/4) R = -R/12, a4 = (+1/6) F^2)
    require_eq(360 * (-R(1, 2)) * 4 * (-R(1, 12)) * R(1, 6), a6_f[0].subs(dg, I(4)),
               "S^2xS^2 Dirac a6_0")

    # 3. Independent D-dim 1-loop h-gamma-gamma 3-point Feynman integral (fixes a6_2 = c_6!)
    xf, yf = sp.symbols("xf yf")
    zf = I(1) - xf - yf
    dots = {
        ("e3", "k1"): 1, ("k1", "e3"): 1, ("e3", "k2"): -1, ("k2", "e3"): -1,
        ("e1", "k2"): 1, ("k2", "e1"): 1, ("e1", "k3"): -1, ("k3", "e1"): -1,
        ("e2", "k1"): 1, ("k1", "e2"): 1, ("e2", "k3"): -1, ("k3", "e2"): -1,
    }

    def cliff_tr(seq: list[str]) -> int:
        if len(seq) == 0:
            return 1
        v0 = seq[0]
        tot = 0
        for i in range(1, len(seq)):
            dv = dots.get((v0, seq[i]), 0)
            if dv:
                tot += ((-1) ** (i - 1)) * dv * cliff_tr(seq[1:i] + seq[i + 1:])
        return tot

    def simp_int(expr):
        return sp.integrate(sp.integrate(expr, (yf, I(0), I(1) - xf)), (xf, I(0), I(1)))

    I_s = simp_int(4 * xf * yf ** 2 * zf)
    require_eq(360 * (-I_s / I(2)), a6_s[2], "3-pt Feynman scalar c6")
    tr_12 = cliff_tr(["k1", "e1", "k2", "e2"])
    tr_h1 = cliff_tr(["k3", "e3", "k1", "e1"])
    tr_h2 = cliff_tr(["k3", "e3", "k2", "e2"])
    tr_h21 = cliff_tr(["k3", "e3", "k2", "e2", "k1", "e1"])
    I_f = simp_int(
        4 * xf * yf ** 2 * zf - yf ** 2 * tr_12
        + xf * yf * tr_h1 - yf * zf * tr_h2 + R(1, 2) * yf * tr_h21
    )
    require_eq(360 * (I_f / I(4)), I(1), "3-pt Feynman Dirac c6/dg")
    require_eq(4 * 360 * (I_f / I(4)), a6_f[2].subs(dg, I(4)), "3-pt Feynman Dirac c6")

    # 4. D = 4 cross-check vs HMRV (2203.08164v2) hat g_2, hat g_2', hat f_2, hat f_2' (M = 2m)
    # In D = 4, Schwinger proper-time with two orthogonal Euclidean fields (B1, B2)
    # (Wick-rotated from Lorentzian B1 = B, B2 = i E):
    #   F^2 = 2(B1^2 + B2^2), (F Ftilde)_L^2 = -(F Ftilde)_E^2 = -16 B1^2 B2^2
    #   (with Ftilde_{ab} = 1/2 eps_{abcd} F^{cd}, so (F Ftilde)_L^2 = 16 E^2 B^2).
    #   Gamma(4 - 2) = 1, (4 pi)^2 = 16 pi^2, e^2 = 4 pi alpha => e^4 / (16 pi^2) = alpha^2.
    #   In D = 4, R = 0, R_{mn} = kappa (F^2_{mn} - 1/4 g_{mn} F^2),
    #   RiemF2 = CF2 + 2 RicF2 - 1/3 R F^2, and F^4 - 1/4 (F^2)^2 = 1/4 [(F^2)^2 + (F Ftilde)_L^2].
    B1, B2 = sp.symbols("B1 B2")
    require_eq(
        2 * (B1 ** 4 + B2 ** 4) - R(1, 4) * 4 * (B1 ** 2 + B2 ** 2) ** 2,
        R(1, 4) * (4 * (B1 ** 2 + B2 ** 2) ** 2 - 16 * B1 ** 2 * B2 ** 2),
        "D=4 F^4 vs (F Ftilde)_L^2",
    )
    sw_s = sp.expand(sp.series(
        (t_s * B1 / sp.sinh(t_s * B1)) * (t_s * B2 / sp.sinh(t_s * B2)), t_s, I(0), 5
    ).removeO()).coeff(t_s, 4)
    sw_f = sp.expand(sp.series(
        -2 * (t_s * B1 / sp.tanh(t_s * B1)) * (t_s * B2 / sp.tanh(t_s * B2)), t_s, I(0), 5
    ).removeO()).coeff(t_s, 4)
    for nm, sw, a6v, hg2, hg2p, hf2 in (
        ("QED", sw_f, [I(10), I(-52), I(4)], R(176, 45), R(-22, 45), R(-16, 15)),
        ("sQED", sw_s, [I(-5), I(-4), I(-2)], R(32, 45), R(-4, 45), R(8, 15)),
    ):
        al1 = sw.coeff(B1, 4) / I(4)
        al2 = -(sw.coeff(B1 ** 2 * B2 ** 2) - 8 * al1) / I(16)
        require_eq(sw, al1 * 4 * (B1 ** 2 + B2 ** 2) ** 2 - al2 * 16 * B1 ** 2 * B2 ** 2,
                   f"D=4 {nm} Schwinger a8")
        # M = 2 m => 1/m^4 = 16/M^4, g_2 = 8(al1 + al2), f_2 = 8(al1 - al2)
        require_eq(8 * (al1 + al2) * 16, hg2, f"HMRV {nm} hat g_2")
        require_eq(8 * (al1 - al2) * 16, hf2, f"HMRV {nm} hat f_2")
        # From a_6: (a6_1 + 2 a6_2)/360 * (e^2 / (16 pi^2 m^2)) * (1/4) [(F^2)^2 + (F Ftilde)^2]
        # e^2 / (16 pi^2 m^2) = (alpha / (4 pi)) * (4 / M^2) = alpha / (pi M^2)
        al1p = (a6v[1] + 2 * a6v[2]) / I(360) * R(1, 4)
        require_eq(8 * (2 * al1p), hg2p, f"HMRV {nm} hat g_2' * pi")

    # 5. D = 5 one-loop Weyl coefficients (units of N_f kappa m^3 / (32 pi^2), Lambda = m)
    # Gamma(k - 5/2) / sqrt(pi): k=2 -> -2 (parametrized by s4), k=3 -> 1, k=4 -> 1/2.
    require_eq(sp.gamma(R(-1, 2)) / sp.sqrt(sp.pi), I(-2), "Gamma(-1/2)/sqrt(pi)")
    require_eq(sp.gamma(R(1, 2)) / sp.sqrt(sp.pi), I(1), "Gamma(1/2)/sqrt(pi)")
    require_eq(sp.gamma(R(3, 2)) / sp.sqrt(sp.pi), R(1, 2), "Gamma(3/2)/sqrt(pi)")
    q, s4 = sp.symbols("q s4")

    def weyl_d5_from_a(a4v, a6v, a8_b4):
        cc1, cc2, cc3 = [s4 * v / I(360) for v in a4v]
        cc4, cc5, cc6 = [q * v / I(360) for v in a6v]
        # Rank-2 F: F^2 = 2 B^2 => c7_eff = (1/2) * (a8_b4 / 4) * q^2
        cc7 = R(1, 2) * (a8_b4 / I(4)) * q ** 2
        t7 = (cc7 + R(1, 36) * cc1 - R(7, 36) * cc2 - R(19, 72) * cc3
              + R(1, 6) * cc4 - R(1, 6) * cc5 - R(1, 4) * cc6)
        t8 = cc2 + R(4, 3) * cc3 + cc5 + R(4, 3) * cc6
        return sp.cancel(cc3), sp.cancel(cc6), sp.cancel(2 * t7 + t8)

    # Dirac (d_gamma = 4, so a8_b4 = 2 * (1/45) = 2/45)
    c3_f, c6_f, ce_f = weyl_d5_from_a(
        [v.subs(dg, I(4)) for v in a4_f],
        [v.subs(dg, I(4)) for v in a6_f],
        R(2, 45),
    )
    require_eq(c3_f, R(7, 720) * s4, "D=5 Dirac c3")
    require_eq(c6_f, q / I(90), "D=5 Dirac c6")
    require_eq(ce_f, q ** 2 / I(90) - R(7, 90) * q + R(41, 2880) * s4,
               "D=5 Dirac 2 tc7 + tc8")
    # Zero a_6 F^2 kinetic shift on AdS_5 for Dirac!
    require_zero(4 * (20 * 10 + 4 * (-52) + 2 * 4), "D=5 Dirac a6 d(ln Z_F) = 0")

    sub_f = {c3: c3_f, c6: c6_f, tc7: ce_f / I(2), tc8: I(0)}
    hg_f_flat = sp.cancel(weyl_ens["r_H"].subs(k2, I(8)).subs(sub_f))
    require_eq(hg_f_flat, -R(4, 15) * q ** 2 + R(86, 45) * q - R(5, 9) * s4,
               "D=5 Dirac flat ell=2")
    require_zero(hg_f_flat.subs({s4: I(0), q: R(43, 6)}), "Dirac flat root 43/6")
    require_zero(sp.diff(hg_f_flat, q).subs(q, R(43, 12)), "Dirac flat argmax 43/12")
    require_eq(hg_f_flat.subs({s4: I(0), q: R(43, 12)}), R(1849, 540), "Dirac flat max s4=0")
    require_eq(hg_f_flat.subs({s4: I(0), q: R(2, 3)}), R(52, 45), "Dirac flat WGC q=2/3")
    require_eq(hg_f_flat.subs({s4: I(-2), q: R(43, 12)}), R(2449, 540), "Dirac flat max s4=-2")
    require_zero(hg_f_flat.subs({s4: I(-2), q: (43 + sp.sqrt(I(2449))) / I(12)}),
                 "Dirac flat root s4=-2")

    # RN-AdS_5 ell -> inf: hat_gamma * m^2 L^2 = 8 * lim_{k2->inf} (hat_gamma * m^2 r_H^2) / k2
    dirac_inf = [
        ("r_H", -R(16, 75) * q ** 2 + R(40, 27) * q - R(151, 450) * s4, R(568, 225)),
        ("S_Wald", -R(16, 75) * q ** 2 + R(328, 225) * q - R(509, 1350) * s4, R(184, 75)),
        ("Q_W", -R(128, 675) * q ** 2 + R(296, 225) * q - R(44, 135) * s4, R(56, 25)),
        ("M_ADT", -R(44, 225) * q ** 2 + R(914, 675) * q - R(911, 2700) * s4, R(518, 225)),
        ("Phi_W", -R(16, 75) * q ** 2 + R(992, 675) * q - R(251, 675) * s4, R(112, 45)),
    ]
    for nm, exp_l, val_q3 in dirac_inf:
        lim_v = rat_limit_inf(8 * weyl_ens[nm].subs(sub_f) / k2, k2)
        require_eq(lim_v, exp_l, f"Dirac inf {nm}")
        require_eq(exp_l.subs({s4: I(0), q: I(3)}), val_q3, f"Dirac inf {nm} q=3")
        require_pos_rat(val_q3, f"Dirac inf {nm} q=3 > 0")
    require_zero(sp.diff(dirac_inf[0][1], q).subs(q, R(125, 36)), "Dirac inf r_H argmax")
    require_eq(dirac_inf[0][1].subs({s4: I(0), q: R(125, 36)}), R(625, 243),
               "Dirac inf r_H max")

    # Complex scalar (arbitrary xi)
    c3_s, c6_s, ce_s = weyl_d5_from_a(a4_s, a6_s, R(7, 360))
    require_eq(c3_s, s4 / I(180), "D=5 scalar c3")
    require_eq(c6_s, -q / I(180), "D=5 scalar c6")
    require_eq(
        ce_s,
        R(7, 1440) * q ** 2 + q * xi / I(36) - q / I(60)
        + s4 * (xi ** 2 / I(36) - xi / I(108) + R(1, 540)),
        "D=5 scalar 2 tc7 + tc8",
    )
    sub_s = {c3: c3_s, c6: c6_s, tc7: ce_s / I(2), tc8: I(0)}
    hg_s_flat = sp.cancel(weyl_ens["r_H"].subs(k2, I(8)).subs(sub_s))
    require_eq(
        hg_s_flat,
        -R(7, 60) * q ** 2 - R(2, 3) * q * xi + R(17, 45) * q
        - s4 * (R(2, 3) * xi ** 2 - R(2, 9) * xi + R(1, 6)),
        "D=5 scalar flat ell=2",
    )
    require_zero(hg_s_flat.subs({xi: I(0), s4: I(0), q: R(68, 21)}), "scalar flat root 68/21")
    require_zero(sp.diff(hg_s_flat.subs(xi, I(0)), q).subs(q, R(34, 21)), "scalar flat argmax")
    require_eq(hg_s_flat.subs({xi: I(0), s4: I(0), q: R(34, 21)}), R(289, 945),
               "scalar flat max s4=0")
    require_eq(hg_s_flat.subs({xi: I(0), s4: I(0), q: R(2, 3)}), R(1, 5),
               "scalar flat WGC q=2/3")
    # General-D WGC threshold: Q_phys^2 / (kappa M_phys^2) = n (n+1) / (n+1)^2 = (D-3)/(D-2)
    n_w = sp.symbols("n_w")
    require_eq((n_w * (n_w + 1) / (n_w + 1) ** 2).subs(n_w, I(2)), R(2, 3),
               "5D WGC threshold")


def main() -> None:
    def run_suite(label: str, fn):
        before = CHECKS
        out = fn()
        print(f"[PASS] {label}: {CHECKS - before} exact checks")
        return out

    M0_6x4, hg_all, sh_d5, syms = run_suite(
        "Suite 1 (Theorem 1: general-D RN-(A)dS & pure-F^4)",
        suite1_rn_general_d,
    )
    weyl_ens, w_syms = run_suite(
        "Suite 2 (Theorem 2: 5D minimal gauged SUGRA, RN-AdS_5)",
        lambda: suite2_sugra_rn_ads5(hg_all, sh_d5, syms),
    )
    run_suite(
        "Suite 3 (Theorem 3: general-D two-derivative EMD + H)",
        lambda: suite3_emd_h(M0_6x4, syms),
    )
    run_suite(
        "Suite 4 (Theorem 4a: 5D flat extremal Myers-Perry, ell=2)",
        suite4_mp5_flat,
    )
    run_suite(
        "Suite 5 (Theorem 4b: 5D extremal Myers-Perry-AdS_5, ell=3)",
        suite5_mp5_ads,
    )
    run_suite(
        "Suite 6 (Proposition 5: one-loop D=4,5 QED and scalar QED)",
        lambda: suite6_oneloop(weyl_ens, w_syms, syms[1]),
    )
    print(f"ALL CHECKS PASSED ({CHECKS} exact checks)")


if __name__ == "__main__":
    main()
