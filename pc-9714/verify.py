#!/usr/bin/env python3
"""Standalone offline exact-arithmetic verifier for PC-9714.

Scope note:
  PC-9714 is an analytical/expert-verified problem in symplectic topology and
  Hamiltonian dynamics; the full mathematical proof is in proof.md. This script
  does NOT replace the Floer-theoretic or dynamical-systems arguments. It
  independently verifies, using strictly exact integer and rational arithmetic
  (plus a self-contained exact multivariate polynomial ring over Q and exact
  linear algebra over Q, F_2, and F_3; zero floating-point arithmetic), every
  algebraic, combinatorial, sign, homotopy-endpoint, filtered-complex, and
  inequality step used in Theorems A, B, and C, together with sharpness and
  negative/consistency tests.
"""

from fractions import Fraction
from itertools import combinations_with_replacement
import sys


def require(cond, msg):
    """Strict boolean check (remains active under python -O)."""
    if type(cond) is not bool or not cond:
        raise RuntimeError(f"VERIFICATION FAILED: {msg}")


def igcd(a, b):
    a, b = abs(a), abs(b)
    while b:
        a, b = b, a % b
    return a


def egcd(a, b):
    """Return (g, u, v) with g = gcd(a, b) >= 0 and u*a + v*b = g."""
    old_r, r = a, b
    old_s, s = 1, 0
    old_t, t = 0, 1
    while r != 0:
        q = old_r // r
        old_r, r = r, old_r - q * r
        old_s, s = s, old_s - q * s
        old_t, t = t, old_t - q * t
    if old_r < 0:
        return -old_r, -old_s, -old_t
    return old_r, old_s, old_t


def v_p(n, p):
    require(n > 0 and p >= 2, "v_p requires n > 0 and p >= 2")
    c = 0
    while n % p == 0:
        n //= p
        c += 1
    return c


class Poly:
    """Exact sparse multivariate polynomial over Q.

    Monomials are sorted tuples of (var_name, positive_int_exp).
    """

    __slots__ = ("terms",)

    def __init__(self, terms=None):
        clean = {}
        if terms:
            for m, c in terms.items():
                cf = c if isinstance(c, Fraction) else Fraction(c)
                if cf != 0:
                    clean[m] = cf
        self.terms = clean

    @staticmethod
    def const(c):
        cf = c if isinstance(c, Fraction) else Fraction(c)
        return Poly({(): cf}) if cf != 0 else Poly()

    @staticmethod
    def var(name):
        return Poly({((name, 1),): Fraction(1)})

    @staticmethod
    def _coerce(other):
        if isinstance(other, Poly):
            return other
        if isinstance(other, (int, Fraction)):
            return Poly.const(other)
        raise TypeError(f"Unsupported operand type: {type(other)}")

    def __add__(self, other):
        o = Poly._coerce(other)
        out = dict(self.terms)
        for m, c in o.terms.items():
            v = out.get(m, Fraction(0)) + c
            if v == 0:
                out.pop(m, None)
            else:
                out[m] = v
        return Poly(out)

    def __radd__(self, other):
        return self + other

    def __neg__(self):
        return Poly({m: -c for m, c in self.terms.items()})

    def __sub__(self, other):
        return self + (-Poly._coerce(other))

    def __rsub__(self, other):
        return Poly._coerce(other) - self

    @staticmethod
    def _mul_mon(m1, m2):
        if not m1:
            return m2
        if not m2:
            return m1
        d = dict(m1)
        for k, e in m2:
            d[k] = d.get(k, 0) + e
        return tuple(sorted(d.items()))

    def __mul__(self, other):
        o = Poly._coerce(other)
        out = {}
        for m1, c1 in self.terms.items():
            for m2, c2 in o.terms.items():
                mm = Poly._mul_mon(m1, m2)
                v = out.get(mm, Fraction(0)) + c1 * c2
                if v == 0:
                    out.pop(mm, None)
                else:
                    out[mm] = v
        return Poly(out)

    def __rmul__(self, other):
        return self * other

    def __pow__(self, n):
        require(type(n) is int and n >= 0, "Poly exponent must be nonneg int")
        res = Poly.const(1)
        base = self
        e = n
        while e > 0:
            if e & 1:
                res = res * base
            base = base * base
            e >>= 1
        return res

    def __eq__(self, other):
        return self.terms == Poly._coerce(other).terms

    def is_zero(self):
        return len(self.terms) == 0

    def diff(self, name):
        out = {}
        for m, c in self.terms.items():
            d = dict(m)
            e = d.get(name, 0)
            if e > 0:
                if e == 1:
                    del d[name]
                else:
                    d[name] = e - 1
                out[tuple(sorted(d.items()))] = c * e
        return Poly(out)

    def integrate(self, name, lo, hi):
        """Exact definite integral with respect to variable `name`."""
        lo_p = Poly._coerce(lo)
        hi_p = Poly._coerce(hi)
        res = Poly()
        for m, c in self.terms.items():
            d = dict(m)
            e = d.pop(name, 0)
            rest = Poly({tuple(sorted(d.items())): c / (e + 1)})
            res = res + rest * (hi_p ** (e + 1) - lo_p ** (e + 1))
        return res

    def subs(self, mapping):
        res = Poly()
        for m, c in self.terms.items():
            term = Poly.const(c)
            for k, e in m:
                val = Poly._coerce(mapping[k]) if k in mapping else Poly.var(k)
                term = term * (val ** e)
            res = res + term
        return res

    def reduce_trig(self, c_name="c", s_name="s"):
        """Reduce modulo c^2 + s^2 = 1 by replacing s^2 -> 1 - c^2."""
        c_var = Poly.var(c_name)
        s_var = Poly.var(s_name)
        one_minus_c2 = Poly.const(1) - c_var * c_var
        res = Poly()
        for m, coef in self.terms.items():
            d = dict(m)
            es = d.pop(s_name, 0)
            rest = Poly({tuple(sorted(d.items())): coef})
            q, r = divmod(es, 2)
            res = res + rest * (one_minus_c2 ** q) * (s_var ** r)
        return res


# ---------------------------------------------------------------------------
# Exact linear algebra over Q (mod=0) or F_p (mod=p prime)
# ---------------------------------------------------------------------------

def f_zero(mod):
    return Fraction(0) if mod == 0 else 0


def f_one(mod):
    return Fraction(1) if mod == 0 else 1


def f_val(x, mod):
    if mod == 0:
        return x if isinstance(x, Fraction) else Fraction(x)
    return int(x) % mod


def f_inv(x, mod):
    if mod == 0:
        require(x != 0, "division by zero in Q")
        return Fraction(1) / x
    xm = x % mod
    require(xm != 0, "division by zero in F_p")
    return pow(xm, mod - 2, mod)


def rref(rows, ncols, mod=0):
    """Return (reduced_rows, pivot_cols) for a matrix over Q or F_p."""
    mat = [[f_val(x, mod) for x in row] for row in rows]
    nrows = len(mat)
    pivots = []
    r = 0
    for c in range(ncols):
        piv = None
        for i in range(r, nrows):
            if mat[i][c] != 0:
                piv = i
                break
        if piv is None:
            continue
        mat[r], mat[piv] = mat[piv], mat[r]
        inv = f_inv(mat[r][c], mod)
        if mod == 0:
            mat[r] = [v * inv for v in mat[r]]
        else:
            mat[r] = [(v * inv) % mod for v in mat[r]]
        for i in range(nrows):
            if i != r and mat[i][c] != 0:
                fac = mat[i][c]
                if mod == 0:
                    mat[i] = [mat[i][j] - fac * mat[r][j] for j in range(ncols)]
                else:
                    mat[i] = [(mat[i][j] - fac * mat[r][j]) % mod for j in range(ncols)]
        pivots.append(c)
        r += 1
    return mat[:r], pivots


def mat_rank(rows, ncols, mod=0):
    if ncols == 0 or not rows:
        return 0
    _, piv = rref(rows, ncols, mod)
    return len(piv)


def nullspace(rows, ncols, mod=0):
    """Return a basis (list of vectors of length ncols) for ker(M)."""
    if ncols == 0:
        return []
    red, piv = rref(rows, ncols, mod)
    piv_set = set(piv)
    free = [c for c in range(ncols) if c not in piv_set]
    basis = []
    for fc in free:
        vec = [f_zero(mod)] * ncols
        vec[fc] = f_one(mod)
        for ri, pc in enumerate(piv):
            vec[pc] = -red[ri][fc] if mod == 0 else (-red[ri][fc]) % mod
        basis.append(vec)
    return basis


def mat_mul(a, b, mod=0):
    if not a:
        return []
    k = len(a[0])
    m = len(b[0]) if b else 0
    out = []
    for row in a:
        orow = []
        for j in range(m):
            s = f_zero(mod)
            for t in range(k):
                s = s + row[t] * b[t][j]
            orow.append(s if mod == 0 else s % mod)
        out.append(orow)
    return out


def in_col_span(cols, vec, mod=0):
    """Check whether vec lies in the span of `cols` (list of vectors)."""
    n = len(vec)
    if n == 0:
        return True
    r0 = mat_rank(cols, n, mod)
    r1 = mat_rank(cols + [vec], n, mod)
    return r0 == r1


# ---------------------------------------------------------------------------
# Check 1: Stabilization potential and Bezout / p-adic stabilization
# ---------------------------------------------------------------------------

def check_stabilization():
    # Per-component inequality for B in [1..12], d in [0..24]
    for b in range(1, 13):
        base = b + 1
        require(0 < base ** 0, "d=0 strict inequality")
        for d in range(1, 25):
            require(b * (base ** (d - 1)) < base ** d, f"B={b}, d={d}")
            # Also check exact gap is (B+1)^(d-1) >= 1
            require(base ** d - b * (base ** (d - 1)) == base ** (d - 1), "exact gap")

    # Exhaustive check of all valid inclusion configurations (F_k subset F_m)
    # for (n, B) in {(1, 2), (1, 3), (2, 3), (2, 4)}.
    # Each component D of F_m has dim d in [0..2n] and either:
    #   - equals a single component C of F_k of dim d (unchanged), or
    #   - contains a multiset of r >= 0 components of F_k each of dim <= d - 1 (strict).
    total_configs = 0
    strict_configs = 0
    equal_configs = 0
    for n, b in ((1, 2), (1, 3), (2, 3), (2, 4)):
        base = b + 1
        max_d = 2 * n
        # Enumerate all single-component transitions (d, is_strict, sub_count, sub_phi)
        # keeping exact distinct (d, is_strict, sub_dims) tuples.
        atoms = []
        for d in range(max_d + 1):
            atoms.append((d, False, 1, base ** d))
            for r in range(0, b + 1):
                if d == 0 and r > 0:
                    continue
                for sub in combinations_with_replacement(range(d), r):
                    atoms.append((d, True, r, sum(base ** c for c in sub)))
        # Combine 0..b atoms with total sub_count <= b.
        # For (2, 4), deduplicate by (d, is_strict, sub_count, sub_phi) — already exact!
        def rec(start, left_m, left_k, phi_k, phi_m, any_strict):
            nonlocal total_configs, strict_configs, equal_configs
            total_configs += 1
            require(0 <= phi_k <= b * (base ** max_d), "phi_k bound")
            require(0 <= phi_m <= b * (base ** max_d), "phi_m bound")
            if any_strict:
                strict_configs += 1
                require(phi_m > phi_k, f"strict failed n={n} B={b}")
            else:
                equal_configs += 1
                require(phi_m == phi_k, f"equal failed n={n} B={b}")
            if left_m == 0:
                return
            for idx in range(start, len(atoms)):
                d, st, sc, sp = atoms[idx]
                if sc <= left_k:
                    rec(idx, left_m - 1, left_k - sc, phi_k + sp, phi_m + base ** d, any_strict or st)

        rec(0, b, b, 0, 0, False)

    # Negative test: base = B fails when B components of dim d-1 merge into dim d!
    for b in range(2, 6):
        require(b * (b ** 0) == b ** 1, "base B is not strictly increasing (sharpness)")

    # Bezout identity and p-adic stabilization gcd(k * p^(a+r), M) == gcd(k * p^a, M)
    bezout_count = 0
    for m in range(1, 61):
        for k in range(1, 61):
            g, u, v = egcd(k, m)
            require(u * k + v * m == g and g == igcd(k, m), "Bezout failed")
            # For every divisor d of m (possible minimal period of x in F_m):
            # d | k iff d | gcd(k, m).
            for d in range(1, m + 1):
                if m % d == 0:
                    require((k % d == 0) == (g % d == 0), "period-gcd equivalence")
            for p in (2, 3, 5, 7):
                a = v_p(m, p)
                g0 = igcd(k * (p ** a), m)
                for r in range(7):
                    require(igcd(k * (p ** (a + r)), m) == g0, "p-adic stabilization")
            bezout_count += 1

    print(
        f"[PASS] Check 1 (stabilization & Bezout): "
        f"configs={total_configs} (strict={strict_configs}, equal={equal_configs}), "
        f"bezout_pairs={bezout_count}"
    )


# ---------------------------------------------------------------------------
# Check 2: CP^n loop K, quantum product, spectral-norm formula, cluster jump
# ---------------------------------------------------------------------------

def check_cpn_spectral():
    # Symbolic check of i_{X_K} ((lam/pi) dx0 ^ dy0) = -d(lam (x0^2 + y0^2))
    # Work with omega = lam * (dx0 ^ dy0) and pi factored out:
    # X_K = (-2*pi*y0, 2*pi*x0), so (1/pi) * (X_x dy - X_y dx) = -2*y0 dy - 2*x0 dx.
    lam, x0, y0 = Poly.var("lam"), Poly.var("x0"), Poly.var("y0")
    k_poly = lam * (x0 * x0 + y0 * y0)
    # X_K / pi = (vx, vy)
    vx, vy = -2 * y0, 2 * x0
    # i_X (lam dx ^ dy) = lam * (vx dy - vy dx)
    require(-lam * vy == -k_poly.diff("x0"), "X_K dx0 component")
    require(lam * vx == -k_poly.diff("y0"), "X_K dy0 component")
    # Also X_K preserves |z_0|^2 = x0^2 + y0^2
    require((vx * (2 * x0) + vy * (2 * y0)).is_zero(), "X_K preserves |z_0|^2")

    # Morse indices of Q_{s, eta} and SU(n+1) lift for n = 1..8
    for n in range(1, 9):
        # a_0 = s*lam, a_j = j*eta for j=1..n with 0 < n*eta < s*lam
        vals = [Fraction(n + 1)] + [Fraction(j) for j in range(1, n + 1)]
        morse_inds = [2 * sum(1 for i in range(n + 1) if vals[i] < vals[j]) for j in range(n + 1)]
        require(morse_inds[0] == 2 * n, "e_0 is max of index 2n")
        for j in range(1, n + 1):
            require(morse_inds[j] == 2 * (j - 1), f"e_{j} Morse index")
        # In CF_*(Q_{s,eta}), degree 2i has a unique capped critical point:
        for i in range(n + 1):
            hits = [
                (j, r)
                for j in range(n + 1)
                for r in range(-3, 4)
                if morse_inds[j] - 2 * (n + 1) * r == 2 * i
            ]
            require(len(hits) == 1 and hits[0][1] == 0, "unique generator in CF_{2i}")
        # SU(n+1) lift: diag(exp(-2*pi*i*n*t), exp(2*pi*i*t), ..., exp(2*pi*i*t))
        exps = [-n] + [1] * n
        require(sum(exps) == 0, "det A(t) = 1")
        require([e - 1 for e in exps] == [-(n + 1)] + [0] * n, "projective lift of (-K)^(n+1)")

        # Quantum product alpha_{n+a} * alpha_{n+b} = alpha_{n+a+b}:
        # represent alpha_ell = q^(-r) [CP^i] where ell = i + r*(n+1), 0 <= i <= n.
        for a in range(-2 * n - 2, 2 * n + 3):
            for b in range(-2 * n - 2, 2 * n + 3):
                l1, l2, l3 = n + a, n + b, n + a + b
                require(2 * l1 + 2 * l2 - 2 * n == 2 * l3, "QH product degree")
                r1, i1 = divmod(l1, n + 1)
                r2, i2 = divmod(l2, n + 1)
                r3, i3 = divmod(l3, n + 1)
                # [CP^i1] * [CP^i2] = [CP^{i1+i2-n}] if i1+i2 >= n else q [CP^{i1+i2+1}]
                if i1 + i2 >= n:
                    require(i3 == i1 + i2 - n and r3 == r1 + r2, "QH classical product")
                else:
                    require(i3 == i1 + i2 + 1 and r3 == r1 + r2 - 1, "QH quantum product")

    # Exact spectral-norm formula vs l(phi_G) = inf_t diam(Spec^ess cap (t - lam, t])
    formula_cases = 0
    for n, denom in ((1, 6), (2, 5), (3, 4), (4, 3)):
        lam_f = Fraction(7, 3)
        grid = [Fraction(k, denom) * lam_f for k in range(denom + 1)]
        for c_base in combinations_with_replacement(grid, n + 1):
            # c_0 <= ... <= c_n <= c_0 + lam_f
            c = list(c_base) + [c_base[0] + lam_f]
            require(all(c[i] <= c[i + 1] for i in range(n + 1)), "monotone c")

            def c_ell(ell):
                r, i = divmod(ell, n + 1)
                return c_base[i] + r * lam_f

            shifts = [c_ell(n - j) - c_ell(-j) for j in range(n + 1)]
            gaps = [c[i + 1] - c[i] for i in range(n + 1)]
            for j in range(n + 1):
                require(shifts[j] == lam_f - gaps[n - j], "shift = lam - gap")
            min_shift = min(shifts)
            require(min_shift == lam_f - max(gaps), "min shift identity")
            require(Fraction(0) <= min_shift <= Fraction(n, n + 1) * lam_f, "n/(n+1) bound")

            # Check l(H, Gamma_t) across all cuts t = c_i, midpoints, and c_i +- tiny
            spec = [c_ell(ell) for ell in range(-2 * (n + 1), 3 * (n + 1))]
            tiny = lam_f / (10 * denom)
            cuts = []
            for i in range(n + 1):
                cuts.extend([c[i], c[i] - tiny, c[i] + tiny, (c[i] + c[i + 1]) / 2])
            diams = []
            for t in cuts:
                pts = [x for x in spec if t - lam_f < x <= t]
                require(len(pts) == n + 1, "exact n+1 elements in (t-lam, t]")
                diams.append(max(pts) - min(pts))
            require(min(diams) == min_shift, "l(phi_G) == min_shift")
            formula_cases += 1

    # Cluster-jump lemma check (Lemma 3.4)
    cluster_cases = 0
    for lam_f in (Fraction(1), Fraction(7, 3)):
        eps = Fraction(2, 5) * lam_f  # strictly < lam/2
        require(eps < lam_f / 2, "eps < lam/2")
        offsets = [-Fraction(3, 16) * lam_f, Fraction(0), Fraction(1, 10) * lam_f, Fraction(3, 16) * lam_f]
        require(all(abs(o) < eps / 2 for o in offsets), "offsets in (-eps/2, eps/2)")
        for n in (1, 2, 3, 4):
            for q0 in (-2, 0, 2):
                for m_true in range(1, n + 2):
                    for o_lo in combinations_with_replacement(offsets, m_true):
                        o0 = o_lo[0]
                        hi_opts = [o for o in offsets if o <= o0]
                        for o_hi in combinations_with_replacement(hi_opts, n + 1 - m_true):
                            c = [q0 * lam_f + o for o in o_lo] + [(q0 + 1) * lam_f + o for o in o_hi]
                            c.append(c[0] + lam_f)
                            require(all(c[i] <= c[i + 1] for i in range(n + 1)), "cluster monotone")
                            # Unique jump index m in {1..n+1}
                            jumps = [
                                m for m in range(1, n + 2)
                                if abs(c[m - 1] - q0 * lam_f) < eps / 2
                                and abs(c[m] - (q0 + 1) * lam_f) < eps / 2
                            ]
                            require(jumps == [m_true], "unique jump index")
                            j = n + 1 - m_true
                            require(0 <= j <= n, "j in [0..n]")
                            bound = c[m_true - 1] + lam_f - c[m_true]
                            require(Fraction(0) <= bound < eps, "cluster jump < eps")
                            require((n + 1) * bound < (n + 1) * eps, "lifted bound")
                            cluster_cases += 1

    # Sharpness of gamma(G^(n+1)) <= (n+1) gamma(phi_G) on CP^1 (lam = 1)
    # G = K: c_0 = 0, c_1 = 1, c_2 = 1 -> gamma(K) = 1, gamma(phi_K) = 0, gamma(K^2) = 0
    c_k = [Fraction(0), Fraction(1), Fraction(1)]
    require(c_k[1] - c_k[0] == 1 and 1 - max(c_k[1] - c_k[0], c_k[2] - c_k[1]) == 0, "G=K")
    # G = (1/2) K: c_0 = 0, c_1 = 1/2, c_2 = 1 -> gamma(phi_G) = 1/2, gamma(G^2) = gamma(K) = 1
    c_half = [Fraction(0), Fraction(1, 2), Fraction(1)]
    g_half = 1 - max(c_half[1] - c_half[0], c_half[2] - c_half[1])
    require(g_half == Fraction(1, 2) and (c_k[1] - c_k[0]) == 2 * g_half, "G=K/2 sharp")

    # Homotopy endpoint checks (symbolic)
    s, t, r, big_t = Poly.var("s"), Poly.var("t"), Poly.var("r"), Poly.var("T")
    # H_bar ~ H_inv: phi_G^{p1(s,t)} o (phi_G^{p2(s,t)})^{-1}
    p1 = (1 - s) * (1 - t)
    p2 = 1 - s + s * t
    require(p1.subs({"s": 0}) == 1 - t and p2.subs({"s": 0}) == 1, "s=0 gives H_bar flow")
    require(p1.subs({"s": 1}) == 0 and p2.subs({"s": 1}) == t, "s=1 gives H_inv flow")
    require(p1.subs({"t": 0}) == p2.subs({"t": 0}), "t=0 gives id")
    require(p1.subs({"t": 1}) == 0 and p2.subs({"t": 1}) == 1, "t=1 gives phi_G^{-1}")
    # Also p2 - p1 = t >= 0 and 1 - p2 = s*(1-t) >= 0, so 0 <= p1 <= p2 <= 1 on [0,1]^2!
    require(p2 - p1 == t and 1 - p2 == s * (1 - t), "p1, p2 in [0,1]")

    # zeta ~ beta: beta(q1(r,s))^{-1} o beta(q2(r,s))
    q1 = (1 - r) * (big_t - s)
    q2 = (1 - r) * big_t + r * s
    require(q1.subs({"r": 0}) == big_t - s and q2.subs({"r": 0}) == big_t, "r=0 gives zeta")
    require(q1.subs({"r": 1}) == 0 and q2.subs({"r": 1}) == s, "r=1 gives beta")
    require(q1.subs({"s": 0}) == q2.subs({"s": 0}), "s=0 gives id")
    require(q1.subs({"s": big_t}) == 0 and q2.subs({"s": big_t}) == big_t, "s=T gives beta(T)")
    require(q2 - q1 == s and big_t - q2 == r * (big_t - s), "q1, q2 in [0,T]")

    # Explicit Morse-Bott torus rotations on CP^2, CP^3:
    # For Q = sum a_i |z_i|^2 (lam=1), Fix(phi^k) is union of CP^{m_c - 1} over
    # equivalence classes of k*a_i mod 1; sum dim H_*(CP^{m_c - 1}) = sum m_c = n + 1.
    for weights in (
        (Fraction(0), Fraction(0), Fraction(1, 3)),
        (Fraction(0), Fraction(1, 2), Fraction(1, 5)),
        (Fraction(0), Fraction(0), Fraction(1, 2), Fraction(1, 6)),
    ):
        n = len(weights) - 1
        for k in range(1, 31):
            classes = {}
            for w in weights:
                kw = k * w
                frac = kw - (kw.numerator // kw.denominator)
                classes[frac] = classes.get(frac, 0) + 1
            require(sum(classes.values()) == n + 1, "torus rotation total Betti = n+1")

    print(
        f"[PASS] Check 2 (CP^n spectral shift & cluster jump): "
        f"formula_cases={formula_cases}, cluster_cases={cluster_cases}"
    )


# ---------------------------------------------------------------------------
# Check 3: Theorem B UCT, torsion-freeness, and grading checks
# ---------------------------------------------------------------------------

def check_theorem_b_algebra():
    # UCT: H_i(X; F_p) = (H_i(X; Z) otimes F_p) oplus Tor_1(H_{i-1}(X; Z), F_p)
    # Check sum_i dim H_i(X; F_p) = sum_i b_i + 2 * sum_i t_{i,p}
    profiles = 0
    for n in (1, 2, 3):
        # Minimal Maslov number of diagonal in CP^n x (CP^n)^-
        require(2 * (n + 1) >= 4 and 2 * (n + 1) >= 3, "N >= 3 for Schmaschke (M)")
        # Test small rank/torsion vectors of length 2n+1 (with t_{2n} = 0 for closed mfd,
        # and even allowing arbitrary t_i >= 0 in degrees 0..2n).
        for b_sum in range(0, n + 3):
            for t2 in (0, 1, 2):
                for t3 in (0, 1, 2):
                    for t5 in (0, 1):
                        # Assume p = 7 is larger than all torsion orders (t7 = 0)
                        dims = {
                            2: b_sum + 2 * t2,
                            3: b_sum + 2 * t3,
                            5: b_sum + 2 * t5,
                            7: b_sum,
                        }
                        all_eq = all(v == n + 1 for v in dims.values())
                        require(
                            all_eq == (b_sum == n + 1 and t2 == 0 and t3 == 0 and t5 == 0),
                            "UCT torsion-freeness equivalence",
                        )
                        if b_sum == n + 1 and (t2 > 0 or t3 > 0 or t5 > 0):
                            require(max(dims.values()) >= n + 3, "torsion jumps by >= 2")
                        profiles += 1

    # Check CF_*(f_M) on S^2 (n=1): critical points of Morse index 0 and 2, 2c_1 = 4
    for deg, expected in ((0, 1), (1, 0), (2, 1), (3, 0), (4, 1), (-1, 0), (-2, 1)):
        gens = [
            (ind, k)
            for ind in (0, 2)
            for k in range(-5, 6)
            if ind - 4 * k == deg
        ]
        require(len(gens) == expected, f"CF_{deg}(f_M) dim on S^2")

    # Check Shelukhin (2022) normalization kappa=2: [omega] = 2 c_1 => lam = 2(n+1),
    # so 2n = (n/(n+1)) * lam and gamma + 2n <= (2n/(n+1)) * lam < 2 * lam.
    for n in range(1, 20):
        lam_norm = Fraction(2 * (n + 1))
        require(Fraction(2 * n) / lam_norm == Fraction(n, n + 1), "HZ96 scaling")
        require(Fraction(2 * n, n + 1) < 2, "2n/(n+1) < 2")

    print(f"[PASS] Check 3 (Theorem B UCT & gradings): profiles={profiles}")


# ---------------------------------------------------------------------------
# Check 4: Filtered-complex window-shift lemma sigma_s (exact over Q, F_2, F_3)
# ---------------------------------------------------------------------------

def boundary_depth_map(d_mat, act_dom, act_cod, mod=0):
    """Exact boundary depth of a single filtered differential d: C_dom -> C_cod.

    d_mat has shape (len(act_cod), len(act_dom)).
    Returns max over nonzero b in im(d) of (inf{A(w): dw = b} - A(b)), or 0 if im(d)=0.
    """
    n_cod = len(act_cod)
    n_dom = len(act_dom)
    # Verify d is strictly action-decreasing (or non-increasing)
    for i in range(n_cod):
        for j in range(n_dom):
            if f_val(d_mat[i][j], mod) != 0:
                require(act_dom[j] >= act_cod[i], "d must not increase action")
    if n_cod == 0 or n_dom == 0:
        return Fraction(0)
    levels_cod = sorted(set(act_cod))
    levels_dom = sorted(set(act_dom))
    # For each t in levels_cod, find im(d) cap C_cod^{<= t}, and smallest T in levels_dom
    # such that im(d) cap C_cod^{<= t} subset d(C_dom^{<= T}).
    # Indeed, beta = max_t (min T - t) over t where im(d) cap C_cod^{<= t} != 0.
    all_cols = [[f_val(d_mat[i][j], mod) for i in range(n_cod)] for j in range(n_dom)]
    bd = Fraction(0)
    for t in levels_cod:
        # w in C_dom with (dw)_i = 0 for all i with act_cod[i] > t
        hi_rows = [
            [f_val(d_mat[i][j], mod) for j in range(n_dom)]
            for i in range(n_cod)
            if act_cod[i] > t
        ]
        ws = nullspace(hi_rows, n_dom, mod)
        b_vecs = []
        for w in ws:
            bv = [
                f_val(sum(f_val(d_mat[i][j], mod) * w[j] for j in range(n_dom)), mod)
                for i in range(n_cod)
            ]
            if any(x != 0 for x in bv):
                b_vecs.append(bv)
        if not b_vecs:
            continue
        found = None
        for big_t in levels_dom:
            if big_t < t:
                continue
            sub_cols = [all_cols[j] for j in range(n_dom) if act_dom[j] <= big_t]
            if all(in_col_span(sub_cols, bv, mod) for bv in b_vecs):
                found = big_t
                break
        require(found is not None, "boundary must have preimage")
        if found - t > bd:
            bd = found - t
    return bd


def sigma_rank(d_hi, d_lo, a_hi, a_mid, a_lo, u, v, s, mod=0):
    """Exact rank of sigma_s: H_r(C^{[u, v)}) -> H_r(C^{[u+s, v+s)}).

    C_{r+1} --d_hi--> C_r --d_lo--> C_{r-1}.
    """
    # Check d_lo * d_hi == 0
    if a_lo and a_mid and a_hi:
        prod_m = mat_mul(
            [[f_val(x, mod) for x in row] for row in d_lo],
            [[f_val(x, mod) for x in row] for row in d_hi],
            mod,
        )
        require(all(x == 0 for row in prod_m for x in row), "d^2 != 0")

    idx_m1 = [j for j, a in enumerate(a_mid) if u <= a < v]
    idx_l1 = [i for i, a in enumerate(a_lo) if u <= a < v]
    idx_m2 = [j for j, a in enumerate(a_mid) if u + s <= a < v + s]
    idx_h2 = [k for k, a in enumerate(a_hi) if u + s <= a < v + s]

    # Z_1 = ker(d_lo|_{[u, v)})
    d_lo_1 = [[f_val(d_lo[i][j], mod) for j in idx_m1] for i in idx_l1]
    z1 = nullspace(d_lo_1, len(idx_m1), mod)

    # Map Z_1 into C_r^{[u+s, v+s)} by keeping coords in idx_m1 cap idx_m2
    pos_m2 = {j: p for p, j in enumerate(idx_m2)}
    im_z1 = []
    for vec in z1:
        out = [f_zero(mod)] * len(idx_m2)
        for p1, j in enumerate(idx_m1):
            if j in pos_m2:
                out[pos_m2[j]] = vec[p1]
        im_z1.append(out)

    # B_2 = im(d_hi|_{[u+s, v+s)})
    b2 = [
        [f_val(d_hi[j][k], mod) for j in idx_m2]
        for k in idx_h2
    ]
    r_b2 = mat_rank(b2, len(idx_m2), mod)
    r_sum = mat_rank(b2 + im_z1, len(idx_m2), mod)
    return r_sum - r_b2


def check_window_shift():
    u = Fraction(0)
    s = Fraction(2)
    v = Fraction(3)  # u + s = 2 < v = 3 < v + s = 5
    # Grid containing every boundary point and interior/exterior points
    pts = [Fraction(k, 2) for k in range(-4, 15)]  # -2, -3/2, ..., 7

    fin_killed = 0
    fin_survive_long = 0
    for a in pts:
        for b in pts:
            if b <= a:
                continue
            # Finite bar in (r+1 -> r): y in C_{r+1} at b, z in C_r at a, d_hi(y) = z
            rk_up = sigma_rank([[1]], [], [b], [a], [], u, v, s, mod=0)
            # Finite bar in (r -> r-1): y in C_r at b, z in C_{r-1} at a, d_lo(y) = z
            rk_dn = sigma_rank([[]], [[1]], [], [b], [a], u, v, s, mod=0)
            if b - a <= s:
                require(rk_up == 0 and rk_dn == 0, f"short bar survived a={a}, b={b}")
                fin_killed += 2
            else:
                if rk_up > 0:
                    fin_survive_long += 1
                if rk_dn > 0:
                    fin_survive_long += 1
    require(fin_survive_long > 0, "expected long bars (b-a > s) to survive")
    # Explicit sharpness at b - a = s + 1/2
    require(
        sigma_rank([[1]], [], [Fraction(5)], [Fraction(5, 2)], [], u, v, s, mod=0) == 1,
        "sharpness upper bar (a=5/2, b=5)",
    )
    require(
        sigma_rank([[]], [[1]], [], [Fraction(2)], [Fraction(-1, 2)], u, v, s, mod=0) == 1,
        "sharpness lower bar (a=-1/2, b=2)",
    )

    # Infinite bar in degree r at c_star (including exact endpoints c_star = u+s, v)
    inf_cases = 0
    for c_star in pts:
        rk = sigma_rank([[]], [], [], [c_star], [], u, v, s, mod=0)
        expected = 1 if (u + s <= c_star < v) else 0
        require(rk == expected, f"infinite bar mismatch at c_star={c_star}")
        inf_cases += 1

    # Coupled non-diagonal filtered complexes over Q, F_2, F_3:
    # C_{r+1} has 2 gens (y1, y2), C_r has 5 gens (x0, x1, x2, x3, x4), C_{r-1} has 2 gens (z1, z2).
    # Construct via filtered upper-triangular mixing of:
    #   d_hi(y1) = x1 + 3*x0 (with a(x0) <= a(x1) <= a(y1))
    #   d_hi(y2) = 2*x2 - x1 (note factor 2: 2-torsion test!)
    #   d_lo(x3) = z1, d_lo(x4) = z2 + 2*z1
    #   x0 is the unique cycle representing H_r over Q (and F_3); over F_2, x2 is also a cycle!
    coupled_cases = 0
    for c0 in (Fraction(-1), Fraction(1), Fraction(2), Fraction(5, 2), Fraction(3), Fraction(4)):
        a_lo = [Fraction(-1, 2), Fraction(1, 2)]
        a_mid = [c0, max(c0, Fraction(2)), max(c0, Fraction(5, 2)), Fraction(3, 2), Fraction(2)]
        a_hi = [a_mid[1] + Fraction(3, 2), a_mid[2] + Fraction(2)]
        d_hi = [
            [3, 0],
            [1, -1],
            [0, 2],
            [0, 0],
            [0, 0],
        ]
        d_lo = [
            [0, 0, 0, 1, 2],
            [0, 0, 0, 0, 1],
        ]
        for mod in (0, 3):
            bd_hi = boundary_depth_map(d_hi, a_hi, a_mid, mod)
            bd_lo = boundary_depth_map(d_lo, a_mid, a_lo, mod)
            require(max(bd_hi, bd_lo) <= s, f"coupled bd > s: {bd_hi}, {bd_lo}")
            rk = sigma_rank(d_hi, d_lo, a_hi, a_mid, a_lo, u, v, s, mod)
            expected = 1 if (u + s <= c0 < v) else 0
            require(rk == expected, f"coupled mismatch mod={mod}, c0={c0}, rk={rk}")
            coupled_cases += 1
        # Over F_2, d_hi(y2) = x1 (mod 2) and d_hi(y1) = x1 + x0 (mod 2), so x0 = d(y1+y2)
        # is killed while x2 becomes the surviving cycle of birth a_mid[2]!
        bd_hi_2 = boundary_depth_map(d_hi, a_hi, a_mid, 2)
        bd_lo_2 = boundary_depth_map(d_lo, a_mid, a_lo, 2)
        if c0 == Fraction(-1):
            # Over F_2, x0 (at -1) is killed by y1+y2 (at 9/2), so bd_F2 = 11/2 > bd_Q = 2!
            require(bd_hi_2 == Fraction(11, 2) and bd_lo_2 == Fraction(2), "F_2 torsion jump")
        # Also verify the converse: d(y) = 2*x has bd_Q = 5 > bd_F2 = 0 (why Q-coefficients
        # cannot be deduced blindly from F_2!).
    require(
        boundary_depth_map([[2]], [Fraction(5)], [Fraction(0)], 0) == Fraction(5)
        and boundary_depth_map([[2]], [Fraction(5)], [Fraction(0)], 2) == Fraction(0),
        "bd_Q can exceed bd_F2",
    )

    print(
        f"[PASS] Check 4 (window shift sigma_s): "
        f"short_bars_killed={fin_killed}, long_bars_surviving={fin_survive_long}, "
        f"inf_bar_cases={inf_cases}, coupled_cases={coupled_cases}"
    )


# ---------------------------------------------------------------------------
# Check 5: Action windows, energy bounds, and breaking containments
# ---------------------------------------------------------------------------

def check_action_windows():
    # Symbolic exact identities for window lengths and max energies (with sigma_s)
    cp, cm, s, d = Poly.var("cp"), Poly.var("cm"), Poly.var("s"), Poly.var("d")
    gam = cp + cm
    i0_lo, i0_hi = -gam - s - 4 * d, 4 * d
    j1_lo, j1_hi = -cm - s - 3 * d, cp + 5 * d
    j2_lo, j2_hi = -cm - 3 * d, cp + s + 5 * d
    i1_lo, i1_hi = -2 * d, gam + s + 6 * d
    i2_lo, i2_hi = -d, gam + s + 7 * d

    # J2 = J1 + s
    require(j2_lo - j1_lo == s and j2_hi - j1_hi == s, "J2 = J1 + s")
    # J1 cap J2 = [-cm - 3d, cp + 5d)
    require(j1_hi - j2_lo == gam + 8 * d, "J1 cap J2 length")
    # All 5 window lengths equal gam + s + 8d
    for lo, hi in ((i0_lo, i0_hi), (j1_lo, j1_hi), (j2_lo, j2_hi), (i1_lo, i1_hi), (i2_lo, i2_hi)):
        require(hi - lo == gam + s + 8 * d, "window length")
    # Union lengths
    require(j2_hi - j1_lo == gam + 2 * s + 8 * d, "J1 U J2 length")
    require(i2_hi - i0_lo == 2 * gam + 2 * s + 11 * d, "I0 U I2 length")

    # Map shift checks (curvature bound d on R_{11:10}, 2d on R_{11:20})
    require(i0_lo + cp + d == j1_lo and i0_hi + cp + d == j1_hi, "mu_{1:1}(x) shifts")
    require(j2_lo + cm + d == i1_lo and j2_hi + cm + d == i1_hi, "mu_{1:1}(y) shifts")

    # Max energies
    e_x = i0_hi + cp - j1_lo + d
    e_y = j2_hi + cm - i1_lo + d
    e_12 = i0_hi + cp + cm - i1_lo + 2 * d
    require(e_x == gam + s + 8 * d, "E(mu_x)")
    require(e_y == gam + s + 8 * d, "E(mu_y)")
    require(e_12 == gam + 8 * d, "E(mu_{1:2})")

    # Rational grid verification including boundary-near values
    # Hypotheses: 0 < eta0 < 1/4, 0 < 10*s < eta0, 0 < 10*d < s, 0 <= cp + cm < s,
    # |A(z)| < d/4, |cp - c_ell| < d, |h_nu - h_ell| < d.
    cases = 0
    for eta0 in (Fraction(1, 100), Fraction(1, 10), Fraction(1, 5), Fraction(24, 100)):
        for s_frac in (Fraction(1, 100), Fraction(1, 20), Fraction(99, 1000)):
            sv = s_frac * eta0
            require(10 * sv < eta0, "10s < eta0")
            for d_frac in (Fraction(1, 100), Fraction(1, 20), Fraction(99, 1000)):
                dv = d_frac * sv
                require(10 * dv < sv, "10d < s")
                for g_frac in (Fraction(0), Fraction(1, 2), Fraction(99, 100)):
                    gv = g_frac * sv
                    for cpv in (Fraction(-7, 3), Fraction(0), Fraction(11, 4)):
                        cmv = gv - cpv
                        require(gv + sv + 8 * dv < 3 * sv, "window < 3s")
                        require(gv + 2 * sv + 8 * dv < 4 * sv < eta0, "J1 U J2 < 4s < eta0")
                        require(
                            2 * gv + 2 * sv + 11 * dv < 6 * sv < 9 * sv < eta0 - sv < eta0 - dv,
                            "I0 U I2 < 6s < eta0 - d",
                        )
                        require(gv + 8 * dv < 2 * sv < eta0, "E(mu_12) < 2s")
                        # Pair-of-pants and unit-disk energies (|A(z)| <= d/4)
                        require(gv + dv / 4 + dv < 2 * sv < eta0, "E(u1) < 2s")
                        require(dv / 4 + 4 * dv + 2 * dv + dv < 8 * dv < sv < eta0, "E(u2) < s")
                        # Unitality homotopy energy (curvature < 2d)
                        require(4 * dv + dv + 2 * dv == 7 * dv < sv < eta0, "E(unit) < s")
                        # mu_{1:1}(z) maps I0 into I1 (shift <= 5d/4)
                        require((-gv - sv - 4 * dv) + Fraction(5, 4) * dv < -2 * dv, "z lo")
                        require(4 * dv + Fraction(5, 4) * dv < gv + sv + 6 * dv, "z hi")
                        # Unitality homotopy breaking in I0 and I2 (shift <= 2d)
                        require(-dv - 2 * dv > -gv - sv - 4 * dv, "unit break in I0")
                        require(4 * dv + 2 * dv < gv + sv + 7 * dv, "unit break in I2")
                        # Associator breaking in I0, J1 cap J2, I1
                        require(-2 * dv - gv - 2 * dv >= -gv - sv - 4 * dv, "assoc in I0")
                        require(4 * dv + gv + 2 * dv <= gv + sv + 6 * dv, "assoc in I1")
                        # Distance bound for c_star in [-cm - 3d, cp + 5d)
                        # Worst-case |c_star - cp| <= max(gv + 3d, 5d)
                        # Plus |cp - c_ell| < d and |h_nu - h_ell| < d => < gv + 5d or 7d < 2s
                        require(max(gv + 3 * dv, 5 * dv) + 2 * dv < 2 * sv, "dist < 2s")
                        # Since 1 - 2a >= 2*eta0, check 2s < (1/4)*(2*eta0) = eta0/2
                        require(2 * sv < Fraction(1, 4) * (2 * eta0), "2s < (1-2a)/4")
                        # H_0 generators in (-d/4, d/4) subset I0 cap I2 = [-d, 4d)
                        require(-dv < -dv / 4 and dv / 4 < 4 * dv, "H_0 in I0 cap I2")
                        cases += 1

    print(f"[PASS] Check 5 (action windows & energies): cases={cases}")


# ---------------------------------------------------------------------------
# Check 6: Symbolic symplectic, action, and isotopy-Hamiltonian identities
# ---------------------------------------------------------------------------

def d_theta_trig(p):
    """Differentiate p(I, th, c, s, ...) w.r.t. th where c=cos(2pi*th), s=sin(2pi*th).

    Uses formal symbol twopi = 2*pi so dc/dth = -twopi*s, ds/dth = twopi*c.
    """
    twopi = Poly.var("twopi")
    c, s = Poly.var("c"), Poly.var("s")
    return (p.diff("th") - twopi * s * p.diff("c") + twopi * c * p.diff("s")).reduce_trig()


def check_symplectic_identities():
    # 6a. Primitive lambda_P = (x1 dx2 - x2 dx1) / (4*pi*(1 - x3)) on S^2
    x1, x2, x3 = Poly.var("x1"), Poly.var("x2"), Poly.var("x3")
    # (1 + x3)*(1 - x3) - (x1^2 + x2^2) = 1 - (x1^2 + x2^2 + x3^2)
    require(
        (1 + x3) * (1 - x3) - (x1 * x1 + x2 * x2) == 1 - (x1 * x1 + x2 * x2 + x3 * x3),
        "z = (x1^2+x2^2)/(2(1-x3)) on S^2",
    )
    # In polar/cylindrical coordinates: x1 = r*c, x2 = r*s, r^2 = 1 - x3^2,
    # x1 dx2 - x2 dx1 = r^2 * twopi * dth, so (x1 dx2 - x2 dx1)/(2*twopi*(1-x3)) = ((1+x3)/2) dth.
    # Also check d(lambda_P) in (x1, x2) chart on lower hemisphere where x3^2 = 1 - x1^2 - x2^2:
    # dx3 = -(x1 dx1 + x2 dx2)/x3. Multiply d((x1 dx2 - x2 dx1)/(1-x3)) by x3*(1-x3)^2:
    # d(x1/(1-x3))/dx1 - d(-x2/(1-x3))/dx2
    #   = 2/(1-x3) + (x1*dx3/dx1 + x2*dx3/dx2)/(1-x3)^2
    #   = (2*x3*(1-x3) - (x1^2 + x2^2)) / (x3*(1-x3)^2).
    # Modulo x1^2 + x2^2 = 1 - x3^2: 2*x3*(1-x3) - (1-x3)*(1+x3) = -(1-x3)^2!
    # So d(lambda_P) = -1/(4*pi*x3) dx1 ^ dx2 (which is +1/(4*pi) dx1 ^ dx2 at x3 = -1!).
    num = 2 * x3 * (1 - x3) - (1 - x3 * x3)
    require(num == -((1 - x3) ** 2), "d(lambda_P) = -dx1^dx2/(4*pi*x3)")

    # 6b. General Jacobian identity for M_u = T_{-(u-a1)}(psi(L_u))
    iu, ith, tu, tth = Poly.var("Iu"), Poly.var("Ith"), Poly.var("Tu"), Poly.var("Tth")
    jac = iu * tth - ith * tu
    # omega(d_u x_u, d_th x_u) with d_u x_u = (Iu - 1, Tu), d_th x_u = (Ith, Tth)
    om_val = (iu - 1) * tth - ith * tu
    require(-om_val == (tth - 1) - (jac - 1), "exact Lagrangian isotopy Hamiltonian")

    # 6c. General action-primitive derivative identity along y(u) = x_u(th(u))
    ip, u, th, tp, thdot = (
        Poly.var("Ip"), Poly.var("u"), Poly.var("th"), Poly.var("Tp"), Poly.var("thdot")
    )
    # dS_G = Ip dTp - u dth => d_u S = Ip*Tu, d_th S = Ip*Tth - u
    du_g = -ip * tu + (tp - th) + u * tu
    dth_g = -(ip * tth - u) + u * (tth - 1)
    require(dth_g == -(ip - u) * tth, "dg = -psi^*((I-a) dth)")
    lam_ydot = (ip - u) * (tu + tth * thdot)
    require(du_g + dth_g * thdot == (tp - th) - lam_ydot, "d/du g_u(th(u)) = F_u - lam(ydot)")

    # 6d. Concrete non-integrable exact symplectomorphism psi = psi_2 o psi_1 on T^* S^1:
    #   psi_1(I, th) = (I + V'(th), th) with V(th) = a_c * c + a_s * s
    #     (generated by H_1 = -V(th): i_{X_{H1}}(dI^dth) = -dH_1 = V' dth => X_{H1} = V' d_I)
    #   psi_2(I, th) = (I, th + f(I)) with f(I) = I^2 + 3*I
    #     (generated by H_2 = I^3/3 + 3*I^2/2: X_{H2} = f(I) d_th)
    iv, c, s, twopi = Poly.var("I"), Poly.var("c"), Poly.var("s"), Poly.var("twopi")
    ac, as_ = Fraction(1, 5), Fraction(-1, 7)
    v_th = ac * c + as_ * s
    vp_th = d_theta_trig(v_th)
    i1 = iv + vp_th
    f_i1 = i1 * i1 + 3 * i1
    h2_i1 = Fraction(1, 3) * (i1 ** 3) + Fraction(3, 2) * (i1 ** 2)
    i_prime = i1.reduce_trig()
    th_prime = (th + f_i1).reduce_trig()

    # Check symplecticity det D(psi) = 1
    det_psi = (
        i_prime.diff("I") * d_theta_trig(th_prime)
        - d_theta_trig(i_prime) * th_prime.diff("I")
    ).reduce_trig()
    require(det_psi == 1, "psi is symplectic")

    # Compute S_G = int_0^1 (lam(X_H) - H) dt for H_1 followed by H_2 (lam = I dth):
    # Along H_1: X_{H1} = V' d_I => lam(X_{H1}) = 0, H_1 = -V(th) => S_1 = V(th).
    # Along H_2 (starting at (i1, th)): lam(X_{H2}) = i1 * f(i1), H_2 = h2(i1) => S_2 = i1*f(i1) - h2(i1).
    s_g = (v_th + i1 * f_i1 - h2_i1).reduce_trig()
    # Verify dS_G = i_prime * d(th_prime) - I * dth
    require((s_g.diff("I") - i_prime * th_prime.diff("I")).reduce_trig().is_zero(), "dS_G dI")
    require(
        (d_theta_trig(s_g) - (i_prime * d_theta_trig(th_prime) - iv)).reduce_trig().is_zero(),
        "dS_G dth",
    )

    # Check P_u(y) = Q_u(Phi_u(y)) = th'(I + u - a1, th) - th and i_{dot x} omega = -dQ_u
    # For Phi_u(I, th) = (I'(I + sh, th) - sh, th'(I + sh, th)) where sh = u - a1:
    # Pull back i_{dot x} omega = -dQ_u by Phi_u:
    #   (Phi_u^* (i_{X_Q} omega)) = i_{(D Phi_u)^{-1} dot x} omega = -d(Q_u o Phi_u) = -dP_u.
    sh = Poly.var("sh")
    phi_i = i_prime.subs({"I": iv + sh}) - sh
    phi_th = th_prime.subs({"I": iv + sh})
    dot_i = phi_i.diff("sh")
    dot_th = phi_th.diff("sh")
    # Evaluate omega(dot x, D Phi_u(d_I)) and omega(dot x, D Phi_u(d_th))
    om_di = (dot_i * phi_th.diff("I") - dot_th * phi_i.diff("I")).reduce_trig()
    om_dth = (dot_i * d_theta_trig(phi_th) - dot_th * d_theta_trig(phi_i)).reduce_trig()
    p_u = (phi_th - th).reduce_trig()
    require((om_di + p_u.diff("I")).reduce_trig().is_zero(), "i_{dot x} omega = -dQ_u (dI)")
    require((om_dth + d_theta_trig(p_u)).reduce_trig().is_zero(), "i_{dot x} omega = -dQ_u (dth)")

    # 6e. Exact zero-mean check of Q_u for a compactly-supported-style polynomial bump
    # G(I) = I^2 * (1 - I)^2 * (1 + 2*I) on [0, 1] (G(0)=G(1)=G'(0)=G'(1)=0),
    # and also for a 2D Hamiltonian G(I, th) = b(I) * (1 + c) via d_u G_u - d_t Q_{u,t} + {G_u, Q_{u,t}} = 0
    # verified at t=0: Q_{u,t} = t * d_I G_u + O(t^2), and int_0^1 d_I G_u dI = 0.
    bump = (iv ** 2) * ((1 - iv) ** 2) * (1 + 2 * iv)
    require(bump.subs({"I": 0}) == 0 and bump.subs({"I": 1}) == 0, "bump vanishes at 0,1")
    require(bump.diff("I").integrate("I", 0, 1).is_zero(), "int Q_u dI = 0")

    # 6f. Verify the curvature/compatibility sign for alpha(u, t) = phi_{G_u}^t:
    # For a quadratic-in-I,th Hamiltonian G(I, th) = 2*I^2 + 3*I*th + th^2,
    # test exact flow of G_1(I) = I^3/3: phi^t(I, th) = (I, th + t*I^2),
    # G_u(I, th) = (I + sh)^3/3, Q_{u,t}(I, th) = t*(I + sh)^2.
    t = Poly.var("t")
    g_u = Fraction(1, 3) * ((iv + sh) ** 3)
    q_ut = t * ((iv + sh) ** 2)
    require((g_u.diff("sh") - q_ut.diff("t")).is_zero(), "d_u G_u = d_t Q_{u,t} (twist)")

    # Also test a non-commuting exact 2-parameter polynomial flow
    # (G_t = H_1 on [0, 1], H_2 on [1, 2], where Q_{u,t} depends on both I and th):
    # On [0, 1], phi^t(I, th) = (I, th + t*I^2) => Q_{u,1}(I, th) = (I + sh)^2.
    # On [1, 2], compose with psi_2^s(I, th) = (I + s*th^2, th), generated by H_2 = -th^3/3:
    #   alpha(u, 1+s)(I, th) = (I + s*(th + (I+sh)^2)^2, th + (I+sh)^2).
    #   Inverse of psi_2^s o psi_1 at (x_I + sh, x_th):
    #     y_I = x_I + sh - s*x_th^2, y_th = x_th - y_I^2.
    #   So Q(x_I, x_th) = x_th - y_th = (x_I + sh - s*x_th^2)^2!
    #   H_{2,u}(x_I, x_th) = -x_th^3 / 3 (independent of sh).
    #   With i_{X_F}(dI^dth) = -dF: X_F = (-d_th F) d_I + (d_I F) d_th.
    #   {F, K} := omega(X_F, X_K) = -d_th F * d_I K + d_I F * d_th K = dK(X_F).
    #   Check d_t Q + dQ(X_H) = d_u H!
    sv, xi, xth = Poly.var("sv"), Poly.var("xi"), Poly.var("xth")
    h2u = -Fraction(1, 3) * (xth ** 3)
    q_s = (xi + sh - sv * xth * xth) ** 2
    xh_i, xh_th = -h2u.diff("xth"), h2u.diff("xi")
    dq_xh = q_s.diff("xi") * xh_i + q_s.diff("xth") * xh_th
    require((q_s.diff("sv") + dq_xh - h2u.diff("sh")).is_zero(), "d_t Q + dQ(X_H) = d_u H")
    # Also verify on G(I, th) = I^3/3 (where H depends on sh):
    require(
        (q_ut.diff("t") + q_ut.diff("I") * (-g_u.diff("th")) + q_ut.diff("th") * g_u.diff("I") - g_u.diff("sh")).is_zero(),
        "d_t Q + dQ(X_H) = d_u H (H depends on u)",
    )
    # Also verify with both dQ(X_H) and d_u H nonzero:
    #   H_1 = I^3/3 (phi_1(I, th) = (I, th + I^2)), then H_2 = (I + th)^3/3.
    #   X_{H_2} = (-(I+th)^2, (I+th)^2), preserving w = I + th.
    #   So phi_2^s(I, th) = (I - s*w^2, th + s*w^2), inverse is (I + s*w^2, th - s*w^2).
    w = xi + sh + xth
    h2b = Fraction(1, 3) * (w ** 3)
    # At (xi + sh, xth), phi_2^{-s} gives (xi + sh + s*w^2, xth - s*w^2),
    # then phi_1^{-1} (with phi_1(I, th) = (I, th + I^2)) gives y_th = xth - s*w^2 - (xi + sh + s*w^2)^2.
    q_b = sv * (w ** 2) + (xi + sh + sv * (w ** 2)) ** 2
    xhb_i, xhb_th = -h2b.diff("xth"), h2b.diff("xi")
    dqb_xhb = q_b.diff("xi") * xhb_i + q_b.diff("xth") * xhb_th
    require((q_b.diff("sv") + dqb_xhb - h2b.diff("sh")).is_zero(), "d_t Q + dQ(X_H) = d_u H (general)")
    # And confirm omega(X_H, X_Q) = dQ(X_H) (since i_{X_Q} omega = -dQ => omega(X_H, X_Q) = dQ(X_H))
    xqb_i, xqb_th = -q_b.diff("xth"), q_b.diff("xi")
    require(xhb_i * xqb_th - xhb_th * xqb_i == dqb_xhb, "omega(X_H, X_Q) = dQ(X_H)")

    # 6g. pi_2(S^2, L_a) lattice check
    for mm in range(-5, 6):
        for mp in range(-5, 6):
            mu = 2 * (mm + mp)
            # In degree r = 1, C_1 = CF_{1 + mu}(G_hat : L_a); HF_q != 0 iff q in {0, 1}.
            require(((1 + mu) in (0, 1)) == (mm + mp == 0), "only m_- + m_+ = 0 hits HF_1")
    a_var, k_var = Poly.var("a"), Poly.var("k")
    # For (m_-, m_+) = (k, -k), -m_- * a - m_+ * (1 - a) = k * (1 - 2a)
    require(-k_var * a_var - (-k_var) * (1 - a_var) == k_var * (1 - 2 * a_var), "action shift")
    # Check a = 1/3: (-2, 1) has omega = 0 and mu = -2 (distinct sheet, degree 2 from q_0)
    a_third = Fraction(1, 3)
    require(-2 * a_third + 1 * (1 - a_third) == 0 and 0 - 2 * (-2 + 1) == 2, "a=1/3 sheet")

    print("[PASS] Check 6 (symbolic symplectic, action, & pi_2 identities): all exact")


# ---------------------------------------------------------------------------
# Check 7: Final contradiction inequality, sign cases, models, & subdivision
# ---------------------------------------------------------------------------

def check_contradiction_and_models():
    # 7a. Symbolic telescoping identity
    h1, h2, k1, k2, a1, a2 = (
        Poly.var("h1"), Poly.var("h2"), Poly.var("k1"),
        Poly.var("k2"), Poly.var("a1"), Poly.var("a2"),
    )
    lhs = (h2 - h1) + k2 * (1 - 2 * a2) - k1 * (1 - 2 * a1)
    rhs = ((h2 - h1) - 2 * k1 * (a2 - a1)) + Fraction(1, 2) * (2 * k2 - 2 * k1) * (1 - 2 * a2)
    require(lhs == rhs, "telescoping identity")

    # 7b. All 4 sign cases (sigma, eps) in {+1, -1}^2 and m0 in {-3, 0, 2}
    c0, c1 = Fraction(1, 7), Fraction(5, 7)
    delta = Fraction(1, 100)
    for sigma in (-1, 1):
        # tau_{f_c} intervals on A1, A2, U''
        i_u = (c0, c1)
        i_a1 = (c0, c0 + delta) if sigma == 1 else (c1 - delta, c1)
        i_a2 = (c1 - delta, c1) if sigma == 1 else (c0, c0 + delta)
        for eps in (-1, 1):
            for m0 in (-3, 0, 2):
                flip = -1 if eps * sigma == -1 else 1
                # Final map on tau_{f_c}: t -> flip * (eps * t + m0)
                def img(iv):
                    x = flip * (eps * iv[0] + m0)
                    y = flip * (eps * iv[1] + m0)
                    return (min(x, y), max(x, y))

                c0p, c1p = img(i_u)
                require(c1p - c0p == c1 - c0, "gap preserved")
                require(img(i_a1) == (c0p, c0p + delta), f"A1 sign ({sigma},{eps})")
                require(img(i_a2) == (c1p - delta, c1p), f"A2 sign ({sigma},{eps})")

    # 7c. Parameter grid for contradiction inequality (both (0, 1/2) and (1/2, 1) via swap)
    grid_cases = 0
    for au_lo, au_hi in (
        (Fraction(1, 20), Fraction(2, 5)),
        (Fraction(1, 10), Fraction(3, 10)),
        (Fraction(1, 5), Fraction(1, 4)),
        (Fraction(3, 5), Fraction(9, 10)),   # (1/2, 1) branch
        (Fraction(11, 20), Fraction(19, 20)),  # (1/2, 1) branch
    ):
        if au_lo > Fraction(1, 2):
            lo, hi = 1 - au_hi, 1 - au_lo
        else:
            lo, hi = au_lo, au_hi
        require(Fraction(0) < lo < hi < Fraction(1, 2), "in (0, 1/2)")
        eta0 = min(lo, Fraction(1, 2) - hi)
        require(Fraction(0) < eta0 < Fraction(1, 4), "0 < eta0 < 1/4")
        span = hi - lo
        a10 = lo + span * Fraction(1, 10)
        a11 = lo + span * Fraction(2, 10)
        a20 = lo + span * Fraction(8, 10)
        a21 = lo + span * Fraction(9, 10)
        for gap in (Fraction(1, 100), Fraction(1, 3), Fraction(4, 5)):
            for base in (Fraction(-3), Fraction(0), Fraction(2, 7)):
                cc0, cc1 = base, base + gap
                dlt = Fraction(1, 6) * gap * eta0
                require(cc0 + dlt < cc1 - dlt, "c0 + delta < c1 - delta")
                require(gap - 4 * dlt > 0, "gap - 4*delta > 0")
                # Check worst-case (h20-h10)/ell, 2k1/ell, 2k2/ell for finite ell
                sv = eta0 / 20
                ell = 10 ** 6
                e1 = 4 * sv / (ell * (a11 - a10))
                e2 = 4 * sv / (ell * (a21 - a20))
                # Check exact bound at worst-case endpoints
                dh = (cc0 - dlt) * (a20 - a10)
                r1 = cc0 + 2 * dlt + e1
                r2 = cc1 - 2 * dlt - e2
                val = dh + (r2 / 2) * (1 - 2 * a20) - (r1 / 2) * (1 - 2 * a10)
                err_bound = e1 * (a20 - a10) + Fraction(1, 2) * (e1 + e2) * (1 - 2 * a20)
                require(err_bound <= e1 + e2, "error bound <= E1 + E2")
                require(val >= gap * eta0 - Fraction(5, 2) * dlt - (e1 + e2), "5/2 delta bound")
                require(
                    gap * eta0 - Fraction(5, 2) * dlt > Fraction(1, 2) * gap * eta0,
                    "strictly > (1/2)*gap*eta0",
                )
                require(val > 4 * sv / ell, "contradiction holds for large ell")
                grid_cases += 1

    # 7d. Exact model checks on S^2:
    # (i) Affine h(z) = theta0 * z + b: F(a) := h(a) + (1/2)*h'(a)*(1-2a) = theta0/2 + b (constant!)
    z, th0, b = Poly.var("z"), Poly.var("th0"), Poly.var("b")
    h_aff = th0 * z + b
    f_aff = h_aff + Fraction(1, 2) * h_aff.diff("z") * (1 - 2 * z)
    require(f_aff == Fraction(1, 2) * th0 + b, "affine F(a) constant")
    require(f_aff == h_aff.integrate("z", 0, 1), "affine F(a) = mean(h)")
    # For G(z) = 2k*z, c = k, h(a) = 2k*a, c - h(a) = k*(1 - 2a) in (1-2a)*Z
    for k in (-3, -1, 0, 1, 2, 5):
        for a in (Fraction(1, 8), Fraction(1, 4), Fraction(1, 3)):
            require(k - 2 * k * a == k * (1 - 2 * a), "G=2kz in lattice")
    # (ii) Seidel-twist check G(z) = z (not squared!): c = 1, h(a) = a
    a_q = Fraction(1, 4)
    ratio = (1 - a_q) / (1 - 2 * a_q)
    require(ratio == Fraction(3, 2) and ratio.denominator != 1, "G=z NOT in (1-2a)Z")
    # (iii) Non-affine h(z) = z^2, -z^2, z^3 - (1/2) z^2
    h_sq = z * z
    f_sq = h_sq + Fraction(1, 2) * h_sq.diff("z") * (1 - 2 * z)
    require(f_sq == z - z * z, "h=z^2 gives F(a) = a - a^2")
    require(f_sq.subs({"z": Fraction(1, 4)}) - f_sq.subs({"z": Fraction(1, 8)}) == Fraction(5, 64), "5/64")
    # Under (z', th') = (1 - z, -th), h(1 - z') on (0, 1/2) has strictly increasing derivative
    h_sq_swap = h_sq.subs({"z": 1 - z})
    require(h_sq_swap.diff("z").diff("z") == 2, "swap preserves h'' > 0")
    # h(z) = -z^2: F(1/4) - F(1/8) = -5/64 (flipped to +5/64 under phi -> phi^{-1})
    h_nsq = -z * z
    f_nsq = h_nsq + Fraction(1, 2) * h_nsq.diff("z") * (1 - 2 * z)
    require(f_nsq.subs({"z": Fraction(1, 4)}) - f_nsq.subs({"z": Fraction(1, 8)}) == Fraction(-5, 64), "-5/64")
    # Non-monotone h'(z) for h(z) = z^3 - (1/2) z^2: h'(z) = 3z^2 - z, min at z = 1/6.
    # On [1/6, 1/3], h' increases from -1/12 to 0.
    h_cub = z ** 3 - Fraction(1, 2) * (z ** 2)
    f_cub = h_cub + Fraction(1, 2) * h_cub.diff("z") * (1 - 2 * z)
    diff_cub = (f_cub.subs({"z": Fraction(1, 3)}) - f_cub.subs({"z": Fraction(1, 6)})).terms[()]
    require(diff_cub > 0 and diff_cub == Fraction(1, 54), "cubic F(1/3)-F(1/6) = 1/54")

    # 7e. 5-annulus area dichotomy
    dich_cases = 0
    for pts in combinations_with_replacement([Fraction(k, 8) for k in range(1, 8)], 4):
        a2_lo, a2_hi, a4_lo, a4_hi = pts
        if a2_lo < a2_hi < a4_lo < a4_hi:
            in_left = Fraction(0) < a2_lo and a2_hi < Fraction(1, 2)
            in_right = Fraction(1, 2) < a4_lo and a4_hi < Fraction(1)
            require(in_left or in_right, "5-annulus dichotomy")
            dich_cases += 1

    # 7f. Last-exit / first-entry subdivision on non-monotone discrete paths
    # (step size in {-1, 0, +1}, representing continuous g with g(0)=0, g(L)=M, 0 < g < M inside)
    paths = [
        [0, 1, 2, 1, 2, 3, 2, 1, 2, 3, 4, 3, 4, 5],
        [0, 1, 1, 2, 3, 4, 3, 2, 1, 2, 3, 4, 4, 5],
        [0, 1, 2, 3, 2, 3, 2, 3, 4, 3, 2, 3, 4, 5],
    ]
    for g in paths:
        m_top = g[-1]
        require(g[0] == 0 and all(0 < x < m_top for x in g[1:-1]), "valid path")
        require(all(abs(g[i + 1] - g[i]) <= 1 for i in range(len(g) - 1)), "unit steps")
        prev_v = 0
        for j in range(1, m_top + 1):
            vj = min(idx for idx, val in enumerate(g) if val == j)
            vj_minus = max(idx for idx in range(prev_v, vj + 1) if g[idx] == j - 1)
            require(prev_v <= vj_minus < vj, "ordered endpoints")
            require(all(g[idx] < j for idx in range(0, vj)), "first entry < t_j")
            require(all(j - 1 < g[idx] < j for idx in range(vj_minus + 1, vj)), "strict interior")
            if j >= 2:
                # g[0..prev_v] hits j-1 only at prev_v
                require(all(g[idx] < j - 1 for idx in range(0, prev_v)), "disjoint from C_{j-1}")
            prev_v = vj

    print(
        f"[PASS] Check 7 (contradiction, signs, models, & subdivision): "
        f"grid_cases={grid_cases}, dichotomy_cases={dich_cases}, paths={len(paths)}"
    )


def main():
    require(sys.version_info >= (3, 9), "Python >= 3.9 required")
    check_stabilization()
    check_cpn_spectral()
    check_theorem_b_algebra()
    check_window_shift()
    check_action_windows()
    check_symplectic_identities()
    check_contradiction_and_models()
    print("ALL 7 EXACT CHECKS PASSED")


if __name__ == "__main__":
    main()
