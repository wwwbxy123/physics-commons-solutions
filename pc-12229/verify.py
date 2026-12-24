#!/usr/bin/env python3
"""Standalone exact-arithmetic verification script for PC-12229.

Uses only Python standard-library exact integers and fractions.Fraction
(no floating-point arithmetic, no external packages, no network access,
no assert statements). All checks report via require(), which verifies
type(cond) is bool and raises RuntimeError on any failure.
"""

from __future__ import annotations

from fractions import Fraction
import itertools
import sys

CHECK_COUNT = 0


def require(cond: object, msg: str) -> None:
    """Strict boolean check (never stripped by python -O)."""
    global CHECK_COUNT
    if type(cond) is not bool:
        raise RuntimeError(f"Non-bool condition ({type(cond).__name__}): {msg}")
    if cond is False:
        raise RuntimeError(f"Check violated: {msg}")
    CHECK_COUNT += 1


def icomb(n: int, k: int) -> int:
    if k < 0 or k > n:
        return 0
    k = min(k, n - k)
    num = 1
    den = 1
    for i in range(1, k + 1):
        num *= n - k + i
        den *= i
    return num // den


def ifact(n: int) -> int:
    res = 1
    for i in range(2, n + 1):
        res *= i
    return res


# ---------------------------------------------------------------------------
# Exact matrix helpers over Fraction (or int)
# ---------------------------------------------------------------------------

def mat_zero(n: int) -> list[list[Fraction]]:
    z = Fraction(0)
    return [[z for _ in range(n)] for _ in range(n)]


def mat_eye(n: int) -> list[list[Fraction]]:
    m = mat_zero(n)
    for i in range(n):
        m[i][i] = Fraction(1)
    return m


def mat_add(a: list[list[Fraction]], b: list[list[Fraction]]) -> list[list[Fraction]]:
    n = len(a)
    return [[a[i][j] + b[i][j] for j in range(n)] for i in range(n)]


def mat_mul(a: list[list[Fraction]], b: list[list[Fraction]]) -> list[list[Fraction]]:
    n = len(a)
    out = mat_zero(n)
    for i in range(n):
        ai = a[i]
        oi = out[i]
        for k in range(n):
            aik = ai[k]
            if aik == 0:
                continue
            bk = b[k]
            for j in range(n):
                if bk[j] != 0:
                    oi[j] += aik * bk[j]
    return out


def mat_pow(a: list[list[Fraction]], e: int) -> list[list[Fraction]]:
    res = mat_eye(len(a))
    base = a
    while e > 0:
        if e & 1:
            res = mat_mul(res, base)
        e >>= 1
        if e > 0:
            base = mat_mul(base, base)
    return res


def mat_is_zero(a: list[list[Fraction]]) -> bool:
    return all(v == 0 for row in a for v in row)


# ---------------------------------------------------------------------------
# Sparse noncommutative algebra over Fraction:
#   - R-algebra: generators (k, alpha) with k in 1..d-1, X_{i,a} X_{j,b} = 0 if i >= j
#   - S-algebra: adds Y = (0, 0), X_i Y^r X_j = 0 if i >= j, total degree < d
#   - Free truncated algebra: arbitrary words of length < max_deg_plus_1
# ---------------------------------------------------------------------------

def alg_clean(d: dict) -> dict:
    return {k: v for k, v in d.items() if v != 0}


def alg_add(a: dict, b: dict, scale: Fraction = Fraction(1)) -> dict:
    out = dict(a)
    for k, v in b.items():
        nv = out.get(k, Fraction(0)) + scale * v
        if nv == 0:
            out.pop(k, None)
        else:
            out[k] = nv
    return out


def alg_mul_r(a: dict, b: dict) -> dict:
    """Multiply in R (words are strictly increasing tuples of (k, alpha) in k)."""
    out: dict = {}
    for w1, c1 in a.items():
        for w2, c2 in b.items():
            if w1 and w2 and w1[-1][0] >= w2[0][0]:
                continue
            w = w1 + w2
            nv = out.get(w, Fraction(0)) + c1 * c2
            if nv == 0:
                out.pop(w, None)
            else:
                out[w] = nv
    return out


def alg_mul_s(a: dict, b: dict, d_cap: int) -> dict:
    """Multiply in S_{d-1}: Y is 0, X_k is k >= 1; X_i Y^r X_j = 0 for i >= j; deg < d_cap."""
    out: dict = {}
    for w1, c1 in a.items():
        last_x = 0
        for g in reversed(w1):
            if g > 0:
                last_x = g
                break
        for w2, c2 in b.items():
            if len(w1) + len(w2) >= d_cap:
                continue
            if last_x > 0:
                first_x = 0
                for g in w2:
                    if g > 0:
                        first_x = g
                        break
                if first_x > 0 and last_x >= first_x:
                    continue
            w = w1 + w2
            nv = out.get(w, Fraction(0)) + c1 * c2
            if nv == 0:
                out.pop(w, None)
            else:
                out[w] = nv
    return out


def alg_mul_free(a: dict, b: dict, d_cap: int) -> dict:
    """Multiply in truncated free algebra (words of length < d_cap)."""
    out: dict = {}
    for w1, c1 in a.items():
        l1 = len(w1)
        for w2, c2 in b.items():
            if l1 + len(w2) >= d_cap:
                continue
            w = w1 + w2
            nv = out.get(w, Fraction(0)) + c1 * c2
            if nv == 0:
                out.pop(w, None)
            else:
                out[w] = nv
    return out


def alg_inv(x: dict, mul_fn, d_cap: int) -> dict:
    """Exact inverse of 1 + u in a nilpotent-ideal algebra (u^{d_cap} = 0)."""
    require(x.get((), Fraction(0)) == 1, "alg_inv requires constant term 1")
    u = {k: v for k, v in x.items() if k != ()}
    res = {(): Fraction(1)}
    term = {(): Fraction(1)}
    for step in range(1, d_cap):
        term = mul_fn(term, u)
        if not term:
            break
        sign = Fraction(-1 if (step & 1) else 1)
        res = alg_add(res, term, sign)
    return res


def alg_pow(x: dict, e: int, mul_fn, d_cap: int) -> dict:
    if e < 0:
        x = alg_inv(x, mul_fn, d_cap)
        e = -e
    res = {(): Fraction(1)}
    base = x
    while e > 0:
        if e & 1:
            res = mul_fn(res, base)
        e >>= 1
        if e > 0:
            base = mul_fn(base, base)
    return res


def alg_comm(x: dict, y: dict, mul_fn, d_cap: int) -> dict:
    """Group commutator [x, y] = x y x^{-1} y^{-1}."""
    xi = alg_inv(x, mul_fn, d_cap)
    yi = alg_inv(y, mul_fn, d_cap)
    return mul_fn(mul_fn(mul_fn(x, y), xi), yi)


def check_algebras() -> None:
    print("[1] Checking R and S_{d-1} algebra homomorphisms, tau automorphism, and centrality...")
    # Deterministic nonzero rational coefficients (no randomness).
    for d in range(2, 7):
        # Multi-tube configurations: (a) sizes [2, 1, 3, ...], (b) one empty I_k
        configs = [
            [1 + (k % 3) for k in range(1, d)],
            [0 if k == 1 else 2 for k in range(1, d)],
        ]
        for sizes in configs:
            psi_x: dict[tuple[int, int], list[list[Fraction]]] = {}
            weights: dict[tuple[int, int], Fraction] = {}
            for k in range(1, d):
                for al in range(sizes[k - 1]):
                    m = mat_zero(d)
                    w = Fraction(k + 2 * al + 1, al + 3)
                    weights[(k, al)] = w
                    for a in range(0, k):
                        for b in range(k, d):
                            if a == k - 1 and b == k:
                                m[a][b] = w
                            else:
                                m[a][b] = Fraction(3 * a - 5 * b + 7 * k + 11 * al + 2, 5)
                    psi_x[(k, al)] = m
            # Verify all defining relations X_{i,a} X_{j,b} = 0 for i >= j
            keys = sorted(psi_x.keys())
            for g1 in keys:
                for g2 in keys:
                    if g1[0] >= g2[0]:
                        require(mat_is_zero(mat_mul(psi_x[g1], psi_x[g2])),
                                f"R relation violated d={d} {g1} {g2}")
            # Verify top-degree product and weighted sum when all I_k nonempty
            if all(s > 0 for s in sizes):
                total = mat_zero(d)
                expected_sum = Fraction(1)
                for k in range(1, d):
                    expected_sum *= sum(weights[(k, al)] for al in range(sizes[k - 1]))
                for choice in itertools.product(*(range(s) for s in sizes)):
                    prod = mat_eye(d)
                    wp = Fraction(1)
                    for k, al in enumerate(choice, 1):
                        prod = mat_mul(prod, psi_x[(k, al)])
                        wp *= weights[(k, al)]
                    exp_m = mat_zero(d)
                    exp_m[0][d - 1] = wp
                    require(prod == exp_m, f"Top product mismatch d={d} choice={choice}")
                    total = mat_add(total, prod)
                exp_tot = mat_zero(d)
                exp_tot[0][d - 1] = expected_sum
                require(total == exp_tot, f"Weighted sum mismatch d={d}")

        # Verify centrality of I + c E_{0, d-1} in U_d(Q)
        g = mat_eye(d)
        for a in range(d):
            for b in range(a + 1, d):
                g[a][b] = Fraction(2 * a + 3 * b + 1, b + 1)
        z = mat_eye(d)
        z[0][d - 1] = Fraction(17, 7)
        require(mat_mul(g, z) == mat_mul(z, g), f"Centrality violated d={d}")

        # Verify tau automorphism on single-tube R_{d-1}
        tau_gen: dict[int, dict] = {}
        for k in range(1, d):
            elem: dict = {((k, 0),): Fraction(1)}
            others = [j for j in range(1, d) if j != k]
            for r in range(1, len(others) + 1):
                for sub in itertools.combinations(others, r):
                    s = tuple((j, 0) for j in sorted(sub + (k,)))
                    elem[s] = Fraction(k + sum(sub) + 1, r + 2)
            tau_gen[k] = elem
        for i in range(1, d):
            for j in range(1, i + 1):
                require(alg_mul_r(tau_gen[i], tau_gen[j]) == {},
                        f"tau hom violated d={d} i={i} j={j}")

        def apply_hom(img: dict[int, dict], x: dict) -> dict:
            out: dict = {}
            for w, c in x.items():
                p = {(): c}
                for (k, _) in w:
                    p = alg_mul_r(p, img[k])
                out = alg_add(out, p)
            return out

        top_w = tuple((k, 0) for k in range(1, d))
        require(apply_hom(tau_gen, {top_w: Fraction(1)}) == {top_w: Fraction(1)},
                f"tau top word mismatch d={d}")
        # Construct tau^{-1} inductively by degree of S and check tau(tau^{-1}(X_k)) = X_k
        inv_gen = {k: {((k, 0),): Fraction(1)} for k in range(1, d)}
        for deg in range(2, d):
            for k in range(1, d):
                cur = apply_hom(tau_gen, inv_gen[k])
                corr = {w: -c for w, c in cur.items() if len(w) == deg}
                inv_gen[k] = alg_add(inv_gen[k], corr)
        for k in range(1, d):
            require(apply_hom(tau_gen, inv_gen[k]) == {((k, 0),): Fraction(1)},
                    f"tau inverse mismatch d={d} k={k}")
            require(apply_hom(inv_gen, tau_gen[k]) == {((k, 0),): Fraction(1)},
                    f"tau left inverse mismatch d={d} k={k}")

        # Verify S_{d-1} relations (b_1 = 1 extension)
        psi_y = mat_zero(d)
        for a in range(d):
            for b in range(a + 1, d):
                psi_y[a][b] = Fraction(5 * a + 7 * b + 3, a + 2)
        px = {}
        for k in range(1, d):
            m = mat_zero(d)
            for a in range(0, k):
                for b in range(k, d):
                    m[a][b] = Fraction(1) if (a == k - 1 and b == k) else Fraction(a + 2 * b + k + 1, 3)
            px[k] = m
        for i in range(1, d):
            for j in range(1, i + 1):
                for r in range(0, d):
                    prod = mat_mul(mat_mul(px[i], mat_pow(psi_y, r)), px[j])
                    require(mat_is_zero(prod), f"S relation violated d={d} i={i} j={j} r={r}")
        # Support-index check: Y^r1 X_k Y^r2 only has entries (a, b) with a <= k-1 and b >= k
        for k in range(1, d):
            for r1 in range(0, d):
                for r2 in range(0, d):
                    prod = mat_mul(mat_mul(mat_pow(psi_y, r1), px[k]), mat_pow(psi_y, r2))
                    for a in range(d):
                        for b in range(d):
                            if prod[a][b] != 0:
                                require(a <= k - 1 and b >= k,
                                        f"S support violated d={d} k={k} ({a},{b})")
        # Check e^{-uY} (1 + mu X_1...X_{d-1}) e^{uY} = 1 + mu X_1...X_{d-1}
        u_val = Fraction(11, 4)
        mu_val = Fraction(-13, 3)
        exp_p = {(0,) * r: (u_val ** r) / ifact(r) for r in range(d)}
        exp_m = {(0,) * r: ((-u_val) ** r) / ifact(r) for r in range(d)}
        mul_s = lambda x, y, dc=d: alg_mul_s(x, y, dc)
        require(mul_s(exp_m, exp_p) == {(): Fraction(1)}, f"exp(-uY)exp(uY)!=1 d={d}")
        hol = {(): Fraction(1), tuple(range(1, d)): mu_val}
        require(mul_s(mul_s(exp_m, hol), exp_p) == hol, f"S holonomy conj mismatch d={d}")
    print("    OK: R, tau, and S_{d-1} verified for d = 2..6.")


# ---------------------------------------------------------------------------
# Free graded-commutative differential algebra over Q (for exact sign checks)
# ---------------------------------------------------------------------------

class CDGA:
    """Free graded-commutative algebra over Q with a user-supplied derivation d."""

    def __init__(self) -> None:
        self.deg: dict[str, int] = {}
        self.diff: dict[str, dict[tuple[str, ...], Fraction]] = {}
        self.order: dict[str, int] = {}

    def gen(self, name: str, degree: int) -> dict[tuple[str, ...], Fraction]:
        require(name not in self.deg, f"Duplicate generator {name}")
        self.order[name] = len(self.order)
        self.deg[name] = degree
        self.diff[name] = {}
        return {(name,): Fraction(1)}

    def set_d(self, name: str, val: dict[tuple[str, ...], Fraction]) -> None:
        self.diff[name] = alg_clean(val)

    def one(self) -> dict[tuple[str, ...], Fraction]:
        return {(): Fraction(1)}

    def zero(self) -> dict[tuple[str, ...], Fraction]:
        return {}

    def add(self, a: dict, b: dict, s: Fraction = Fraction(1)) -> dict:
        return alg_add(a, b, s)

    def sub(self, a: dict, b: dict) -> dict:
        return alg_add(a, b, Fraction(-1))

    def _mul_mon(self, m1: tuple[str, ...], m2: tuple[str, ...]) -> tuple[int, tuple[str, ...]]:
        arr = list(m1) + list(m2)
        sign = 1
        # Insertion sort (monomials are very short, length <= 8).
        for i in range(len(m1), len(arr)):
            x = arr[i]
            ox = self.order[x]
            dx = self.deg[x]
            j = i - 1
            while j >= 0 and self.order[arr[j]] > ox:
                if (dx & 1) and (self.deg[arr[j]] & 1):
                    sign = -sign
                arr[j + 1] = arr[j]
                j -= 1
            if j >= 0 and arr[j] == x and (dx & 1):
                return 0, ()
            arr[j + 1] = x
        return sign, tuple(arr)

    def mul(self, a: dict, b: dict) -> dict:
        out: dict = {}
        for m1, c1 in a.items():
            for m2, c2 in b.items():
                sgn, m = self._mul_mon(m1, m2)
                if sgn == 0:
                    continue
                nv = out.get(m, Fraction(0)) + (c1 * c2 if sgn == 1 else -c1 * c2)
                if nv == 0:
                    out.pop(m, None)
                else:
                    out[m] = nv
        return out

    def d(self, a: dict) -> dict:
        out: dict = {}
        for m, c in a.items():
            pref_deg = 0
            for i, g in enumerate(m):
                dg = self.diff[g]
                if dg:
                    left = {m[:i]: c if (pref_deg & 1) == 0 else -c}
                    right = {m[i + 1:]: Fraction(1)}
                    term = self.mul(self.mul(left, dg), right)
                    out = alg_add(out, term)
                pref_deg += self.deg[g]
        return out

    def reduce_rel(self, a: dict, kill_pairs: set[tuple[str, str]]) -> dict:
        """Quotient by monomials containing a pair (e, xi) representing e ^ xi = 0."""
        out: dict = {}
        for m, c in a.items():
            ms = set(m)
            killed = False
            for x, y in kill_pairs:
                if x in ms and y in ms:
                    killed = True
                    break
            if killed is False:
                out[m] = c
        return out


def check_form_identities() -> None:
    print("[2] Checking exact symbolic CDGA identities (Bianchi, cyclic, Stokes, d=3, Thm B)...")
    # (a) Bianchi identity and (b) cyclic symmetry for d = 2..5,
    # INCLUDING nonzero transverse remainder 1-forms eu, ev killed ONLY when wedged with xi_k!
    for d in range(2, 6):
        alg = CDGA()
        xi = {k: alg.gen(f"xi_{k}", 2) for k in range(1, d + 1)}
        A: dict[tuple[int, int], dict] = {}
        for a in range(0, d + 1):
            for b in range(a + 1, d + 1):
                if b - a <= d - 1:
                    A[(a, b)] = alg.gen(f"A_{a}_{b}", 1)
        u: dict[tuple[int, int], dict] = {}
        v: dict[tuple[int, int], dict] = {}
        kill: set[tuple[str, str]] = set()
        for k in range(1, d + 1):
            u[(k, k - 1)] = alg.one()
            for a in range(k - 2, max(0, k - (d - 1)) - 1, -1):
                u[(k, a)] = alg.gen(f"u_{k}_{a}", 0)
                eu = alg.gen(f"eu_{k}_{a}", 1)
                kill.add((f"eu_{k}_{a}", f"xi_{k}"))
                # du_{k,a} = -sum_{r=a+1}^{k-1} A_{a,r} u_{k,r} + eu (where eu ^ xi_k = 0)
                rhs = eu
                for r in range(a + 1, k):
                    rhs = alg.sub(rhs, alg.mul(A[(a, r)], u[(k, r)]))
                alg.set_d(f"u_{k}_{a}", rhs)
            v[(k, k)] = alg.one()
            for b in range(k + 1, min(d, k + (d - 2)) + 1):
                v[(k, b)] = alg.gen(f"v_{k}_{b}", 0)
                ev = alg.gen(f"ev_{k}_{b}", 1)
                kill.add((f"ev_{k}_{b}", f"xi_{k}"))
                rhs = ev
                for r in range(k, b):
                    rhs = alg.add(rhs, alg.mul(v[(k, r)], A[(r, b)]))
                alg.set_d(f"v_{k}_{b}", rhs)

        # Build Theta_{a,b} inductively and check d(Theta_{a,b}) = 0 mod (eu^xi, ev^xi)
        for length in range(1, d):
            for a in range(0, d + 1 - length):
                b = a + length
                theta = alg.zero()
                for r in range(a + 1, b):
                    theta = alg.sub(theta, alg.mul(A[(a, r)], A[(r, b)]))
                for k in range(a + 1, b + 1):
                    term = alg.mul(alg.mul(u[(k, a)], xi[k]), v[(k, b)])
                    theta = alg.add(theta, term)
                dtheta = alg.reduce_rel(alg.d(theta), kill)
                require(dtheta == {}, f"Bianchi violated d={d} ({a},{b})")
                alg.set_d(f"A_{a}_{b}", theta)

        # Cyclic symmetry identity: d(sum_{r=1}^{d-1} A_{0,r} ^ A_{r,d})
        lhs_form = alg.zero()
        for r in range(1, d):
            lhs_form = alg.add(lhs_form, alg.mul(A[(0, r)], A[(r, d)]))
        lhs = alg.reduce_rel(alg.d(lhs_form), kill)

        rhs = alg.zero()
        # k = 1 term: + xi_1 ^ sum_{r=1}^{d-1} v_{1,r} A_{r,d}
        for r in range(1, d):
            rhs = alg.add(rhs, alg.mul(xi[1], alg.mul(v[(1, r)], A[(r, d)])))
        # 2 <= k <= d-1: + d(u_{k,0} v_{k,d} xi_k)
        for k in range(2, d):
            rhs = alg.add(rhs, alg.d(alg.mul(alg.mul(u[(k, 0)], v[(k, d)]), xi[k])))
        # k = d term: - (sum_{r=1}^{d-1} A_{0,r} u_{d,r}) ^ xi_d
        for r in range(1, d):
            rhs = alg.sub(rhs, alg.mul(alg.mul(A[(0, r)], u[(d, r)]), xi[d]))
        rhs = alg.reduce_rel(rhs, kill)
        require(lhs == rhs, f"Cyclic symmetry identity violated d={d}")

    # (c) b_1 = 1 Stokes identity
    alg = CDGA()
    B = alg.gen("B", 1)
    dB = alg.gen("dB", 2)
    u0 = alg.gen("u", 0)
    du0 = alg.gen("du", 1)
    alg.set_d("B", dB)
    alg.set_d("u", du0)
    require(alg.d(alg.mul(B, du0)) == alg.mul(dB, du0), "d(B^alpha) mismatch")
    require(alg.d(alg.mul(u0, dB)) == alg.mul(dB, du0), "d(u Theta) mismatch")
    bdy = alg.add(alg.sub(alg.zero(), alg.mul(B, du0)), alg.mul(u0, dB))
    require(bdy == alg.d(alg.mul(u0, B)), "b_1=1 boundary d(uB) mismatch")

    # (d) Theorem D(b) d = 3 symmetric trilinear I identities
    alg = CDGA()
    w1, w2, w3 = alg.gen("w1", 1), alg.gen("w2", 1), alg.gen("w3", 1)
    x1, x2, x3 = alg.gen("x1", 2), alg.gen("x2", 2), alg.gen("x3", 2)
    alg.set_d("w1", x1); alg.set_d("w2", x2); alg.set_d("w3", x3)
    f21, f12, f32, f13 = alg.gen("f21", 0), alg.gen("f12", 0), alg.gen("f32", 0), alg.gen("f13", 0)
    alg.set_d("f21", w2); alg.set_d("f12", w1); alg.set_d("f32", w3); alg.set_d("f13", w1)
    A02 = alg.gen("A02", 1)
    # dA02 = -w1^w2 + x1*f21 - f12*x2 (since v_{1,2} = f21, u_{2,0} = -f12)
    alg.set_d("A02", alg.sub(alg.add(alg.sub(alg.zero(), alg.mul(w1, w2)),
                                     alg.mul(x1, f21)),
                             alg.mul(f12, x2)))
    mu_integrand = alg.mul(alg.add(A02, alg.mul(f13, w2)), x3)
    I_integrand = alg.mul(alg.mul(w1, w2), w3)
    I_integrand = alg.sub(I_integrand, alg.mul(alg.mul(f21, w3), x1))
    I_integrand = alg.sub(I_integrand, alg.mul(alg.mul(f32, w1), x2))
    I_integrand = alg.sub(I_integrand, alg.mul(alg.mul(f13, w2), x3))
    # mu_integrand + I_integrand should equal -d(A02 ^ w3) - d(f12 f32 x2)
    exact_diff = alg.sub(alg.sub(alg.zero(), alg.d(alg.mul(A02, w3))),
                         alg.d(alg.mul(alg.mul(f12, f32), x2)))
    require(alg.add(mu_integrand, I_integrand) == exact_diff, "mu_123 = -I(w^0) sign mismatch")

    # Vanishing of I(dg1, w2, a3) pointwise as an exact 3-form (with da3 = z3)
    g1 = alg.gen("g1", 0)
    dg1 = alg.gen("dg1", 1)
    alg.set_d("g1", dg1)
    I_eta = alg.mul(alg.mul(dg1, w2), w3)
    I_eta = alg.sub(I_eta, alg.mul(alg.mul(f32, dg1), x2))
    I_eta = alg.sub(I_eta, alg.mul(alg.mul(g1, w2), x3))
    exact_eta = alg.sub(alg.d(alg.mul(alg.mul(g1, w2), w3)),
                        alg.d(alg.mul(alg.mul(g1, f32), x2)))
    require(I_eta == exact_eta, "I(eta1, w2^0, a3) exactness mismatch")

    # Pairing w_i^0 ^ dg_p ^ a_q = g_p a_q ^ xi_i - d(g_p w_i^0 ^ a_q)
    aq = alg.gen("aq", 1)  # closed: d(aq) = 0
    pair_lhs = alg.mul(alg.mul(w1, dg1), aq)
    pair_rhs = alg.sub(alg.mul(alg.mul(g1, aq), x1),
                       alg.d(alg.mul(alg.mul(g1, w1), aq)))
    require(pair_lhs == pair_rhs, "Triple-cup pairing Stokes sign mismatch")

    # 8-term expansion of I(w^0 - eta) assuming cyclic symmetry and I(eta, w^0, *) = 0
    # Check sign of (-eta1, -eta2, -eta3) = -1 and that all 6 mixed terms have >=1 eta and >=1 w^0
    # and therefore (by cyclic shift of length 3) an adjacent pair (eta, w^0)!
    mixed_count = 0
    for triple in itertools.product((0, 1), repeat=3):  # 0 = w^0, 1 = eta
        if triple in ((0, 0, 0), (1, 1, 1)):
            continue
        mixed_count += 1
        has_adj = any(triple[i] == 1 and triple[(i + 1) % 3] == 0 for i in range(3))
        require(has_adj, f"Mixed triple {triple} lacks adjacent (eta, w^0)")
    require(mixed_count == 6, "Expected 6 mixed triples")

    # (e) Gauge transform d(A^g) + A^g ^ A^g = g^{-1}(dA + A^A)g for 3x3 U_3
    alg = CDGA()
    def fmat_zero(n: int):
        return [[alg.zero() for _ in range(n)] for _ in range(n)]
    def fmat_eye(n: int):
        m = fmat_zero(n)
        for i in range(n):
            m[i][i] = alg.one()
        return m
    def fmat_mul(X, Y):
        n = len(X)
        out = fmat_zero(n)
        for i in range(n):
            for k in range(n):
                if not X[i][k]:
                    continue
                for j in range(n):
                    if Y[k][j]:
                        out[i][j] = alg.add(out[i][j], alg.mul(X[i][k], Y[k][j]))
        return out
    def fmat_add(X, Y, s=Fraction(1)):
        n = len(X)
        return [[alg.add(X[i][j], Y[i][j], s) for j in range(n)] for i in range(n)]
    def fmat_d(X):
        n = len(X)
        return [[alg.d(X[i][j]) for j in range(n)] for i in range(n)]

    Am = fmat_zero(3)
    gm = fmat_eye(3)
    for i in range(3):
        for j in range(i + 1, 3):
            Am[i][j] = alg.gen(f"a{i}{j}", 1)
            alg.set_d(f"a{i}{j}", alg.gen(f"da{i}{j}", 2))
            gm[i][j] = alg.gen(f"g{i}{j}", 0)
            alg.set_d(f"g{i}{j}", alg.gen(f"dg{i}{j}", 1))
    # g^{-1} = I - N + N^2 for 3x3 unitriangular g = I + N
    Nm = fmat_add(gm, fmat_eye(3), Fraction(-1))
    gi = fmat_add(fmat_add(fmat_eye(3), Nm, Fraction(-1)), fmat_mul(Nm, Nm))
    require(fmat_mul(gi, gm) == fmat_eye(3), "g^{-1} g != I")
    Ag = fmat_add(fmat_mul(fmat_mul(gi, Am), gm), fmat_mul(gi, fmat_d(gm)))
    Fg = fmat_add(fmat_d(Ag), fmat_mul(Ag, Ag))
    Fm = fmat_add(fmat_d(Am), fmat_mul(Am, Am))
    require(Fg == fmat_mul(fmat_mul(gi, Fm), gm), "Gauge curvature identity violated")

    # (f) Theorem B form identities
    alg = CDGA()
    dt, dth, dI = alg.gen("dt", 1), alg.gen("dth", 1), alg.gen("dI", 1)
    psi, H, Hth, HI, dpsi = (alg.gen("psi", 0), alg.gen("H", 0),
                             alg.gen("Hth", 0), alg.gen("HI", 0), alg.gen("dpsi", 0))
    alg.set_d("psi", alg.mul(dpsi, dt))
    alg.set_d("H", alg.add(alg.mul(Hth, dth), alg.mul(HI, dI)))
    lhs_b = alg.add(alg.mul(dth, dI), alg.d(alg.mul(alg.mul(psi, H), dt)))
    rhs_b = alg.mul(alg.sub(dth, alg.mul(alg.mul(psi, HI), dt)),
                    alg.add(dI, alg.mul(alg.mul(psi, Hth), dt)))
    require(lhs_b == rhs_b, "Thm B Hamiltonian 2-form mismatch")
    # iota_{partial_t + psi HI partial_th - psi Hth partial_I}(dt ^ dth ^ dI)
    iota_b = alg.add(alg.mul(dth, dI),
                     alg.sub(alg.sub(alg.zero(), alg.mul(alg.mul(psi, HI), alg.mul(dt, dI))),
                             alg.mul(alg.mul(psi, Hth), alg.mul(dt, dth))))
    require(iota_b == lhs_b, "Thm B interior product mismatch")
    # Contact form eta_pm = chi (dx3 +- x1 dx2)
    dx1, dx2, dx3 = alg.gen("dx1", 1), alg.gen("dx2", 1), alg.gen("dx3", 1)
    cx1, chi, dchi = alg.gen("cx1", 0), alg.gen("chi", 0), alg.gen("dchi", 1)
    alg.set_d("cx1", dx1); alg.set_d("chi", dchi)
    vol = alg.mul(alg.mul(dx1, dx2), dx3)
    for sgn in (1, -1):
        eta = alg.mul(chi, alg.add(dx3, alg.mul(cx1, dx2), Fraction(sgn)))
        require(alg.mul(eta, alg.d(eta)) == alg.mul(alg.mul(chi, chi), {k: v * sgn for k, v in vol.items()}),
                f"Contact form sign mismatch sgn={sgn}")
    # Boundary chart 1-forms A1 = x3 dx2, A2 = x3 dx1, A3 = x3 (x1 dx2 - x2 dx1)
    cx2, cx3 = alg.gen("cx2", 0), alg.gen("cx3", 0)
    alg.set_d("cx2", dx2); alg.set_d("cx3", dx3)
    require(alg.d(alg.mul(cx3, dx2)) == alg.sub(alg.zero(), alg.mul(dx2, dx3)), "dA1 mismatch")
    require(alg.d(alg.mul(cx3, dx1)) == alg.mul(dx3, dx1), "dA2 mismatch")
    a3 = alg.mul(cx3, alg.sub(alg.mul(cx1, dx2), alg.mul(cx2, dx1)))
    da3_exp = alg.add(
        alg.sub(alg.sub(alg.zero(), alg.mul(cx1, alg.mul(dx2, dx3))),
                alg.mul(cx2, alg.mul(dx3, dx1))),
        alg.mul(cx3, alg.mul(dx1, dx2)), Fraction(2))
    require(alg.d(a3) == da3_exp, "dA3 mismatch")
    # 3-form identity: dK ^ iota_w iota_v mu = - (iota_w iota_kappa mu)(v) mu
    # Using (iota_w iota_v mu)(X) = det(v, w, X) and (iota_kappa mu) = k1 dx23 + k2 dx31 + k3 dx12
    def det3(p, q, r):
        return (p[0] * (q[1] * r[2] - q[2] * r[1])
                - p[1] * (q[0] * r[2] - q[2] * r[0])
                + p[2] * (q[0] * r[1] - q[1] * r[0]))
    basis = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]
    for v_vec in basis:
        for w_vec in basis:
            for k_vec in basis:
                # alpha = iota_w iota_v mu has alpha_i = det(v, w, e_i)
                # (iota_kappa mu) ^ alpha = (sum k_i alpha_i) vol
                lhs_s = sum(k_vec[i] * det3(v_vec, w_vec, basis[i]) for i in range(3))
                # (iota_w iota_kappa mu)(v) = det(kappa, w, v)
                rhs_s = -det3(k_vec, w_vec, v_vec)
                require(lhs_s == rhs_s, "3-form det sign mismatch")
    # Poincare matrix M = [[1, a], [0, 1]] [[1, 0], [b, 1]] with a*b > 0
    for a_val, b_val in [(Fraction(3, 5), Fraction(1, 7)), (Fraction(-2, 3), Fraction(-1, 11))]:
        M1 = [[Fraction(1), a_val], [Fraction(0), Fraction(1)]]
        M2 = [[Fraction(1), Fraction(0)], [b_val, Fraction(1)]]
        M = mat_mul(M1, M2)
        det_m = M[0][0] * M[1][1] - M[0][1] * M[1][0]
        tr_m = M[0][0] + M[1][1]
        require(det_m == 1, "det(M) != 1")
        require(tr_m == 2 + a_val * b_val and tr_m > 2, "tr(M) mismatch")
        for q in range(1, 9):
            Mq = mat_pow(M, q)
            det_mq = Mq[0][0] * Mq[1][1] - Mq[0][1] * Mq[1][0]
            det_mq_minus_i = (Mq[0][0] - 1) * (Mq[1][1] - 1) - Mq[0][1] * Mq[1][0]
            require(det_mq == 1 and det_mq_minus_i < 0, f"M^{q} not hyperbolic")
    print("    OK: all symbolic CDGA, gauge, Stokes, d=3, and Theorem B identities verified.")


# ---------------------------------------------------------------------------
# Check 3: Magnus expansions, q^{-(2r-1)} rationality, and closed-braid links
# ---------------------------------------------------------------------------

def word_inv(w: list[tuple[int, int]]) -> list[tuple[int, int]]:
    return [(g, -e) for g, e in reversed(w)]


def word_reduce(w: list[tuple[int, int]]) -> list[tuple[int, int]]:
    out: list[tuple[int, int]] = []
    for g, e in w:
        if e == 0:
            continue
        if out and out[-1][0] == g:
            ne = out[-1][1] + e
            if ne == 0:
                out.pop()
            else:
                out[-1] = (g, ne)
        else:
            out.append((g, e))
    return out


def iterated_comm_word(d: int, n: int) -> list[tuple[int, int]]:
    """w_{d,n} = [a_1^n, [a_2^n, ..., [a_{d-2}^n, a_{d-1}^n]...]] as (gen, exp) syllables."""
    w = [(d - 1, n)]
    for i in range(d - 2, 0, -1):
        a = [(i, n)]
        w = a + w + word_inv(a) + word_inv(w)
    return w


def eval_word(w: list[tuple[int, int]], gens: dict[int, dict], mul_fn, d_cap: int) -> dict:
    res = {(): Fraction(1)}
    for g, e in w:
        res = mul_fn(res, alg_pow(gens[g], e, mul_fn, d_cap))
    return res


def braid_artin_step(
    meridians: list[list[tuple[int, int]]],
    longs: list[list[tuple[int, int]]],
    labels: list[int],
    gen: int,
) -> tuple[int, int, int]:
    """Apply one braid crossing (strands oriented downward, +z toward viewer, +x right, +y up).

    Right-hand-rule Wirtinger convention:
    Strands run along -y (top to bottom) at positions x_1 < x_2 < ... < x_k, viewer at +z.
    At a crossing gen = +i (1-indexed, i in 1..k-1):
      strand at pos i (moving down-right, tangent (+1, -1, 0)) crosses OVER
      strand at pos i+1 (moving down-left, tangent (-1, -1, 0)).
      Check crossing sign: det(t_over, t_under, e_z) = (+1)(-1) - (-1)(-1) = -2 < 0,
      so for a POSITIVE crossing (+1), strand at pos i+1 (down-left) crosses OVER
      strand at pos i (down-right): det((-1,-1), (+1,-1)) = +1 - (-1) = +2 > 0!
    Right-hand-rule meridian of a downward strand (tangent -e_y):
      thumb along -e_y => fingers go from +x (right) over +z (front) to -x (left),
      and from -x behind (-z) to +x (right). With basepoint at +z (in front):
      loop goes down to -x (left of strand), behind strand (-z) to +x (right), back to +z.
      Check orientation: (t_strand = -e_y, e_1 = +e_x, e_2 = +e_z): det(-e_y, e_x, e_z) = +1.
      Counterclockwise in (e_1, e_2) = (x, z): +z -> -x -> -z -> +x -> +z! Exact!
    Now follow the under-strand across a POSITIVE crossing (pos i+1 = o OVER pos i = u):
      u goes from top-left (x < o) to bottom-right (x > o) behind o (-z),
      so u's blackboard longitude crosses under o from left to right: picks up m_o^{+1}!
      And u's meridian before crossing (m_u_top, at top-left) and after (m_u_bot, at bottom-right):
      sliding the loop m_u_bot (at right of o) back to top-left passes under o:
      m_u_bot = m_o^{-1} m_u_top m_o!
      Check product invariance: (m_u_top)(m_o) -> (m_o)(m_o^{-1} m_u_top m_o) = m_u_top m_o!
    At a NEGATIVE crossing gen = -i (pos i = o OVER pos i+1 = u):
      u goes from top-right (x > o) to bottom-left (x < o) behind o (-z):
      u's longitude picks up m_o^{-1}!
      m_u_bot = m_o m_u_top m_o^{-1}!
      Check product invariance: (m_o)(m_u_top) -> (m_o m_u_top m_o^{-1})(m_o) = m_o m_u_top!
    Returns (label_over, label_under, sign).
    """
    i = abs(gen) - 1
    if gen > 0:
        # pos i+1 (over) moves to i; pos i (under) moves to i+1
        m_u, m_o = meridians[i], meridians[i + 1]
        l_u, l_o = labels[i], labels[i + 1]
        longs[l_u] = word_reduce(longs[l_u] + m_o)
        meridians[i] = m_o
        meridians[i + 1] = word_reduce(word_inv(m_o) + m_u + m_o)
        labels[i], labels[i + 1] = l_o, l_u
        return l_o, l_u, 1
    else:
        # pos i (over) moves to i+1; pos i+1 (under) moves to i
        m_o, m_u = meridians[i], meridians[i + 1]
        l_o, l_u = labels[i], labels[i + 1]
        longs[l_u] = word_reduce(longs[l_u] + word_inv(m_o))
        meridians[i] = word_reduce(m_o + m_u + word_inv(m_o))
        meridians[i + 1] = m_o
        labels[i], labels[i + 1] = l_u, l_o
        return l_o, l_u, -1


def analyze_closed_braid(n_strands: int, braid: list[int]):
    """Return components, strand->comp, end meridians, strand longitudes, crossings."""
    meridians = [[(s + 1, 1)] for s in range(n_strands)]
    longs: list[list[tuple[int, int]]] = [[] for _ in range(n_strands)]
    labels = list(range(n_strands))
    crossings = []
    for g in braid:
        crossings.append(braid_artin_step(meridians, longs, labels, g))
    # Verify boundary invariant m_1 ... m_n = x_1 ... x_n in F_n
    prod: list[tuple[int, int]] = []
    for m in meridians:
        prod = word_reduce(prod + m)
    require(prod == [(s + 1, 1) for s in range(n_strands)], "Artin product invariant violated")
    # Verify m_bot[end_pos(s)] == l_s^{-1} x_{s+1} l_s for every strand s
    end_pos = [0] * n_strands
    for pos, s in enumerate(labels):
        end_pos[s] = pos
        expected = word_reduce(word_inv(longs[s]) + [(s + 1, 1)] + longs[s])
        require(meridians[pos] == expected, f"Wirtinger conjugation mismatch strand {s}")
    # Partition strands into oriented component cycles (s -> end_pos[s])
    seen = [False] * n_strands
    comps: list[list[int]] = []
    s2c = [-1] * n_strands
    for s in range(n_strands):
        if seen[s]:
            continue
        cyc = []
        cur = s
        while seen[cur] is False:
            seen[cur] = True
            s2c[cur] = len(comps)
            cyc.append(cur)
            cur = end_pos[cur]
        comps.append(cyc)
    return comps, s2c, meridians, longs, crossings


def compute_braid_mu(n_strands: int, braid: list[int], order: tuple[int, ...]) -> dict:
    """Compute rho([K_{order[-1]}]) in R_{d-1} for the closed braid sublink `order`.

    Deletes all components not in order[:-1] (setting their meridians to 1),
    fixes the first strand of order[k-1] to 1 + X_k, solves the remaining
    Wirtinger/Artin relations x_{end_pos(s)} = l_s^{-1} x_s l_s by exact
    nilpotent fixed-point iteration in R_{d-1}, verifies ALL n_strands relations
    hold identically, and evaluates the component longitude of order[-1].
    """
    comps, s2c, meridians, longs, _ = analyze_closed_braid(n_strands, braid)
    d = len(order)
    role = {c: idx + 1 for idx, c in enumerate(order[:-1])}  # comp -> 1..d-1
    # Initial assignment: every strand of order[k-1] gets 1 + X_k; others get 1
    vals: dict[int, dict] = {}
    for s in range(n_strands):
        c = s2c[s]
        if c in role:
            vals[s + 1] = {(): Fraction(1), ((role[c], 0),): Fraction(1)}
        else:
            vals[s + 1] = {(): Fraction(1)}
    # Iterate degree-by-degree (at most d + 2 passes since R_{d-1} is nilpotent of step d-1)
    for _ in range(d + 2):
        new_vals = dict(vals)
        for c, k in role.items():
            cyc = comps[c]
            # Keep base strand cyc[0] pinned to 1 + X_k
            new_vals[cyc[0] + 1] = {(): Fraction(1), ((k, 0),): Fraction(1)}
            for idx in range(len(cyc) - 1):
                s = cyc[idx]
                nxt = cyc[idx + 1]
                ls = eval_word(longs[s], vals, alg_mul_r, d)
                new_vals[nxt + 1] = alg_mul_r(
                    alg_mul_r(alg_inv(ls, alg_mul_r, d), new_vals[s + 1]), ls
                )
        vals = new_vals
    # Verify ALL n_strands Artin/Wirtinger relations x_pos == meridians[pos] in R_{d-1}
    for pos in range(n_strands):
        rhs = eval_word(meridians[pos], vals, alg_mul_r, d)
        require(vals[pos + 1] == rhs,
                f"Artin relation violated at pos {pos + 1} for order={order}")
    # Evaluate longitude of the last component order[-1] (its own meridians are 1!)
    last_cyc = comps[order[-1]]
    full_long: list[tuple[int, int]] = []
    for s in last_cyc:
        full_long = word_reduce(full_long + longs[s])
    return eval_word(full_long, vals, alg_mul_r, d)


def cable_braid_2(braid: list[int]) -> list[int]:
    """Blackboard 2-parallel cable of an n-braid into a 2n-braid."""
    out: list[int] = []
    for g in braid:
        i = abs(g)
        a = 2 * i - 1  # strands (a, a+1) and (a+2, a+3)
        if g > 0:
            # (a+2, a+3) both cross OVER (a, a+1) preserving internal order
            out.extend([a + 1, a, a + 2, a + 1])
        else:
            out.extend([-(a + 1), -(a + 2), -a, -(a + 1)])
    return out


def check_magnus_and_links() -> None:
    print("[3] Checking Magnus expansions, q^{-(2r-1)} rationality, and closed-braid links...")
    # (a) Iterated commutator w_{d,n}
    for d in range(3, 7):
        for n in (1, 2, 3, 4, 9, 16):
            w = iterated_comm_word(d, n)
            require(len(w) == 3 * (2 ** (d - 2)) - 2, f"Syllable count mismatch d={d}")
            gens_r = {k: {(): Fraction(1), ((k, 0),): Fraction(1)} for k in range(1, d)}
            val = eval_word(w, gens_r, alg_mul_r, d)
            top = tuple((k, 0) for k in range(1, d))
            require(val == {(): Fraction(1), top: Fraction(n ** (d - 1))},
                    f"Magnus R mismatch d={d} n={n}: {val}")
    # Also in the FULL truncated free algebra (no X_i X_j = 0 quotient)
    for d, n in ((3, 1), (3, 2), (3, 4), (4, 1), (4, 2), (5, 1), (5, 2)):
        w = iterated_comm_word(d, n)
        gens_f = {k: {(): Fraction(1), (k,): Fraction(1)} for k in range(1, d)}
        mul_f = lambda x, y, dc=d: alg_mul_free(x, y, dc)
        val = eval_word(w, gens_f, mul_f, d)
        for mon, coeff in val.items():
            if mon != ():
                require(len(mon) == d - 1, f"Lower-degree term in full Magnus d={d} n={n}: {mon}")
                require(sorted(mon) == list(range(1, d)), f"Non-multilinear term {mon}")
        require(val.get(tuple(range(1, d)), Fraction(0)) == Fraction(n ** (d - 1)),
                f"Full Magnus top coeff mismatch d={d} n={n}")
        # Check [a, b^{-1}] vs [a, b]
        if d == 3 and n == 1:
            val_inv = eval_word([(1, 1), (2, -1), (1, -1), (2, 1)], gens_f, mul_f, 3)
            require(val_inv[(1, 2)] == Fraction(-1), "[a, b^{-1}] coeff mismatch")

    # (b) q^{-(2r-1)} rationality: composition inequality + exact q-th roots with commutators
    for r in range(2, 11):
        for cuts in itertools.product((0, 1), repeat=r - 1):
            parts = []
            cur = 1
            for c in cuts:
                if c == 1:
                    parts.append(cur)
                    cur = 1
                else:
                    cur += 1
            parts.append(cur)
            if len(parts) >= 2:
                require(sum(2 * s - 1 for s in parts) == 2 * r - len(parts) <= 2 * r - 2,
                        f"Composition bound violated r={r} {parts}")
    for d in range(2, 6):
        for q in (2, 3, 5):
            # Solve g^q = h * [x, y] in 1 + R_{d-1} with x, y satisfying q^{2s-1} x_s in Z
            x = {(): Fraction(1)}
            y = {(): Fraction(1)}
            h = {(): Fraction(1)}
            for r in range(1, d):
                for sub in itertools.combinations(range(1, d), r):
                    mon = tuple((k, 0) for k in sub)
                    x[mon] = Fraction(1 + sum(sub), q ** (2 * r - 1))
                    y[mon] = Fraction(-1 if (r & 1) else 2, q ** (2 * r - 1))
                    h[mon] = Fraction(r + sub[0])
            # Also verify commutator identity [1+u, 1+v] - 1 = (uv - vu)(1+u)^{-1}(1+v)^{-1}
            u = {k: v for k, v in x.items() if k != ()}
            v = {k: v for k, v in y.items() if k != ()}
            comm_xy = alg_comm(x, y, alg_mul_r, d)
            comm_rhs = alg_mul_r(
                alg_add(alg_mul_r(u, v), alg_mul_r(v, u), Fraction(-1)),
                alg_mul_r(alg_inv(x, alg_mul_r, d), alg_inv(y, alg_mul_r, d)),
            )
            require(alg_add(comm_xy, {(): Fraction(-1)}) == comm_rhs, "Commutator identity violated")
            target = alg_mul_r(h, comm_xy)
            g = {(): Fraction(1)}
            for r in range(1, d):
                gq = alg_pow(g, q, alg_mul_r, d)
                diff = alg_add(target, gq, Fraction(-1))
                for mon, c in diff.items():
                    if len(mon) == r:
                        g[mon] = c / q
            require(alg_pow(g, q, alg_mul_r, d) == target, f"q-th root mismatch d={d} q={q}")
            for mon, c in g.items():
                if mon:
                    r = len(mon)
                    require((c * (q ** (2 * r - 1))).denominator == 1,
                            f"Denominator bound violated d={d} q={q} mon={mon} c={c}")

    # (c) Verify Artin braid relations on B_4
    def artin_img(n_s: int, br: list[int]):
        _, _, mers, _, _ = analyze_closed_braid(n_s, br)
        return mers
    for i in (1, 2):
        require(artin_img(4, [i, i + 1, i]) == artin_img(4, [i + 1, i, i + 1]),
                f"Braid relation violated i={i}")
    require(artin_img(4, [1, 3]) == artin_img(4, [3, 1]), "Far commutativity violated")
    for i in (1, 2, 3):
        require(artin_img(4, [i, -i]) == artin_img(4, []), f"Braid inverse violated i={i}")

    # (d) (n, 1)-torus knot: sigma_1 ... sigma_{n-1}, writhe = n-1, 2-cable lk = n-1
    for n in range(1, 6):
        br = list(range(1, n))
        comps, s2c, _, _, crs = analyze_closed_braid(n, br)
        require(len(comps) == 1, f"(n,1) knot not 1 component n={n}")
        writhe = sum(sgn for _, _, sgn in crs)
        require(writhe == n - 1, f"(n,1) writhe mismatch n={n}")
        cab = cable_braid_2(br)
        c_comps, _, _, _, _ = analyze_closed_braid(2 * n, cab)
        require(len(c_comps) == 2, f"(n,1) 2-cable not 2 components n={n}")
        lk_raw = compute_braid_mu(2 * n, cab, (0, 1)).get(((1, 0),), Fraction(0))
        require(lk_raw == Fraction(n - 1), f"(n,1) 2-cable lk={lk_raw} != {n-1}")
        # Add -(n-1) full twists (each full twist on pair (1,2) is sigma_1^{-2})
        cab0 = cab + [-1, -1] * (n - 1)
        lk_0 = compute_braid_mu(2 * n, cab0, (0, 1)).get(((1, 0),), Fraction(0))
        require(lk_0 == Fraction(0), f"(n,1) untwisted lk={lk_0} != 0")

    # (e) Borromean rings: (sigma_1 sigma_2^{-1})^3
    bor = [1, -2, 1, -2, 1, -2]
    b_comps, _, _, b_longs, _ = analyze_closed_braid(3, bor)
    require(len(b_comps) == 3, "Borromean not 3 components")
    # Deleting strand 3 (x_3 = 1) gives l_3 = b^{-1} a^{-1} b a
    l3_red = word_reduce([(g, e) for g, e in b_longs[2] if g != 3])
    require(l3_red == [(2, -1), (1, -1), (2, 1), (1, 1)], f"Borromean l_3 mismatch: {l3_red}")
    for i, j in itertools.permutations(range(3), 2):
        require(compute_braid_mu(3, bor, (i, j)) == {(): Fraction(1)}, f"Borromean lk({i},{j})!=0")
    bor_mu = {}
    for perm in itertools.permutations(range(3), 3):
        hol = compute_braid_mu(3, bor, perm)
        top = ((1, 0), (2, 0))
        require(set(hol.keys()) <= {(), top}, f"Borromean lower term {perm}: {hol}")
        bor_mu[perm] = hol.get(top, Fraction(0))
    require(abs(bor_mu[(0, 1, 2)]) == 1, f"Borromean |mu_123| != 1: {bor_mu}")
    require(bor_mu[(0, 1, 2)] == bor_mu[(1, 2, 0)] == bor_mu[(2, 0, 1)], "Borromean cyclic mismatch")
    require(bor_mu[(0, 2, 1)] == -bor_mu[(0, 1, 2)], "Borromean antisymmetry mismatch")
    print(f"    Borromean (sigma_1 sigma_2^-1)^3: mu_123 = {bor_mu[(0, 1, 2)]}, mu_132 = {bor_mu[(0, 2, 1)]}")

    # (f) Whitehead link: sigma_1 sigma_2^{-1} sigma_1 sigma_2^{-2}
    wh = [1, -2, 1, -2, -2]
    w_comps, w_s2c, w_mers, w_longs, w_crs = analyze_closed_braid(3, wh)
    require(w_comps == [[0, 2], [1]], f"Unexpected Whitehead components: {w_comps}")
    # Verify exact 3-braid elimination: x_1 = b^{-1} a b x_3 b^{-1} a^{-1} b
    # => x_3 = b^{-1} a^{-1} b a b^{-1} a b, and substituting into l_2 gives [b, a][b, a^{-1}]
    require(w_mers[0] == [(2, -1), (1, 1), (2, 1), (3, 1), (2, -1), (1, -1), (2, 1)],
            "Whitehead pos-1 meridian mismatch")
    x3_sub = [(2, -1), (1, -1), (2, 1), (1, 1), (2, -1), (1, 1), (2, 1)]
    l2_sub: list[tuple[int, int]] = []
    for g, e in w_longs[1]:
        if g == 3:
            piece = x3_sub if e > 0 else word_inv(x3_sub)
            for _ in range(abs(e)):
                l2_sub.extend(piece)
        else:
            l2_sub.append((g, e))
    l2_sub = word_reduce(l2_sub)
    wh_comm = [(2, 1), (1, 1), (2, -1), (1, -1), (2, 1), (1, -1), (2, -1), (1, 1)]
    require(l2_sub == wh_comm, f"Whitehead l_2 != [b,a][b,a^-1]: {l2_sub}")
    # Component 0 is strands {0, 2} (writhe -1); component 1 is strand {1} (writhe 0)
    wr0 = sum(s for a, b, s in w_crs if w_s2c[a] == 0 and w_s2c[b] == 0)
    wr1 = sum(s for a, b, s in w_crs if w_s2c[a] == 1 and w_s2c[b] == 1)
    require(wr0 == -1 and wr1 == 0, f"Whitehead writhes: {wr0}, {wr1}")
    require(compute_braid_mu(3, wh, (0, 1)) == {(): Fraction(1)}, "Whitehead lk(0,1)!=0")
    require(compute_braid_mu(3, wh, (1, 0)) == {(): Fraction(1)}, "Whitehead lk(1,0)!=0")
    # 0-framed 2-cable (6-braid): add +1 full twist (sigma_1^2) on strands (1, 2) of comp 0
    wh6 = cable_braid_2(wh) + [1, 1]
    w6_comps, _, _, _, _ = analyze_closed_braid(6, wh6)
    require(w6_comps == [[0, 4], [1, 5], [2], [3]], f"Unexpected wh6 comps: {w6_comps}")
    # All 12 ordered pairs have mu = 0
    for perm in itertools.permutations(range(4), 2):
        require(compute_braid_mu(6, wh6, perm) == {(): Fraction(1)}, f"wh6 lk{perm}!=0")
    # All 24 ordered triples have mu = 0
    for perm in itertools.permutations(range(4), 3):
        require(compute_braid_mu(6, wh6, perm) == {(): Fraction(1)}, f"wh6 mu{perm}!=0")
    # All 24 ordered quadruples: 0,1 = (1a, 1b); 2,3 = (2a, 2b)
    wh_mu = {}
    top4 = ((1, 0), (2, 0), (3, 0))
    for perm in itertools.permutations(range(4), 4):
        hol = compute_braid_mu(6, wh6, perm)
        require(set(hol.keys()) <= {(), top4}, f"wh6 lower term {perm}: {hol}")
        wh_mu[perm] = hol.get(top4, Fraction(0))
    for perm in itertools.permutations(range(4), 4):
        cyc = perm[1:] + perm[:1]
        require(wh_mu[perm] == wh_mu[cyc], f"wh6 cyclic mismatch {perm} vs {cyc}")
    m1122 = wh_mu[(0, 1, 2, 3)]
    m1212 = wh_mu[(0, 2, 1, 3)]
    require(abs(m1122) == 1 and m1212 == -2 * m1122,
            f"Whitehead mu mismatch: mu_1122={m1122}, mu_1212={m1212}")
    print(f"    Whitehead 0-framed 6-braid: mu(1a,1b,2a,2b) = {m1122}, mu(1a,2a,1b,2b) = {m1212}")
    print("    OK: Magnus, rationality, braid relations, (n,1)-framing, Borromean, Whitehead verified.")


# ---------------------------------------------------------------------------
# Check 4: Comb Hamiltonian cycle, Thm A geometry/scaling, Thm C & D constants
# ---------------------------------------------------------------------------

def comb_cycle(m: int) -> list[tuple[int, int]]:
    """Counterclockwise Hamiltonian cycle on {-(m-1),...,0} x {0,...,m-1} for even m >= 2."""
    require(m >= 2 and m % 2 == 0, "m must be even >= 2")
    pts: list[tuple[int, int]] = []
    # Right wall up: (0, 0) -> (0, m-1)
    for y in range(0, m):
        pts.append((0, y))
    # Zigzag down rows y = m-1, m-2, ..., 0 inside x in [-(m-1), -1]
    for y in range(m - 1, -1, -1):
        if y % 2 == 1:
            # Odd row: go left from -1 to -(m-1)
            for x in range(-1, -m, -1):
                pts.append((x, y))
        else:
            # Even row: go right from -(m-1) to -1
            for x in range(-(m - 1), 0):
                pts.append((x, y))
    return pts


def min_seg_sq_dist_to_origin(a: tuple[int, int], b: tuple[int, int]) -> Fraction:
    """Exact min_{tau in [0,1]} |(1-tau) a + tau b|^2 as a Fraction."""
    dx = b[0] - a[0]
    dy = b[1] - a[1]
    dd = dx * dx + dy * dy
    aa = a[0] * a[0] + a[1] * a[1]
    bb = b[0] * b[0] + b[1] * b[1]
    if dd == 0:
        return Fraction(aa)
    # Minimize aa + 2 tau (a.d) + tau^2 dd
    ad = a[0] * dx + a[1] * dy
    if -ad <= 0:
        return Fraction(aa)
    if -ad >= dd:
        return Fraction(bb)
    # At tau = -ad/dd: (aa*dd - ad^2)/dd = det(a, b)^2 / dd
    det = a[0] * b[1] - a[1] * b[0]
    return Fraction(det * det, dd)


def check_geometry_and_constants() -> None:
    print("[4] Checking Theorem A comb geometry/scaling, Theorem C recursion, and Theorem D constants...")
    # (a) Comb Hamiltonian cycle for even m = 2, 4, 6, 8, 10
    for m in (2, 4, 6, 8, 10):
        pts = comb_cycle(m)
        n = m * m
        require(len(pts) == n, f"Comb length mismatch m={m}")
        expected_set = {(x, y) for x in range(-(m - 1), 1) for y in range(0, m)}
        require(set(pts) == expected_set, f"Comb not Hamiltonian m={m}")
        # Unit steps, signed area (2*Area > 0 => CCW), and quarter-turn sum = +4
        area2 = 0
        qturns = 0
        for j in range(n):
            p0 = pts[(j - 1) % n]
            p1 = pts[j]
            p2 = pts[(j + 1) % n]
            u1 = (p1[0] - p0[0], p1[1] - p0[1])
            u2 = (p2[0] - p1[0], p2[1] - p1[1])
            require(u2[0] * u2[0] + u2[1] * u2[1] == 1, f"Non-unit step m={m} j={j}")
            require(u2 != (-u1[0], -u1[1]), f"Backtrack m={m} j={j}")
            area2 += p1[0] * p2[1] - p2[0] * p1[1]
            qturns += u1[0] * u2[1] - u1[1] * u2[0]
        require(area2 > 0 and qturns == 4, f"Comb not CCW m={m}: area2={area2}, qturns={qturns}")
        # Check exact boundary vertices for the 3-piece isotopy:
        # v_0 = (0,0), v_{m-1} = (0, m-1), v_m = (-1, m-1), v_{n-1} = (-1, 0)
        require(pts[0] == (0, 0) and pts[1] == (0, 1), f"Gate edge mismatch m={m}")
        require(pts[m - 1] == (0, m - 1) and pts[m] == (-1, m - 1), f"Top edge mismatch m={m}")
        require(pts[n - 1] == (-1, 0), f"Bottom edge mismatch m={m}")
        # Right wall: j = 0..m-1 has x = 0, y strictly increasing
        for j in range(m - 1):
            require(pts[j][0] == 0 and pts[j + 1][1] == pts[j][1] + 1, f"Right wall m={m}")
        # Left zigzag: j = m..n-1 has x <= -1 and y non-increasing
        for j in range(m, n):
            require(pts[j][0] <= -1, f"Left zigzag x > -1 m={m} j={j}")
        for j in range(m, n - 1):
            require(pts[j + 1][1] <= pts[j][1], f"Left zigzag y increased m={m} j={j}")
        # Exact pairwise minimum squared distance of P(j + tau) - P(j' + tau) >= 1/2
        if m <= 8:
            min_sq = Fraction(n * n)
            for j in range(n):
                vj, vj1 = pts[j], pts[(j + 1) % n]
                for jp in range(j + 1, n):
                    vp, vp1 = pts[jp], pts[(jp + 1) % n]
                    a = (vj[0] - vp[0], vj[1] - vp[1])
                    b = (vj1[0] - vp1[0], vj1[1] - vp1[1])
                    dsq = min_seg_sq_dist_to_origin(a, b)
                    if dsq < min_sq:
                        min_sq = dsq
            require(min_sq == Fraction(1, 2), f"Comb min_sq={min_sq} != 1/2 for m={m}")

    # Corner-smoothing & separation inequality: (3*sqrt(2)/8)^2 = 9/32 > 1/4 = (1/2)^2
    require(Fraction(9 * 2, 64) == Fraction(9, 32) > Fraction(1, 4), "3*sqrt(2)/8 <= 1/2")
    # Gate/collar clearance inequalities (in units of rho_0 = 1, h = 1/(3m), m >= 2, r = h/4)
    # |h Gamma_m|^2 <= 2 * (1/3)^2 = 2/9 < 1/4 = (1/2)^2
    require(Fraction(2, 9) < Fraction(1, 4), "Grid outside rho_0/2")
    # For m >= 2: r <= 1/24, so |h Gamma_m + z| < 1/2 + 1/24 = 13/24 < 1
    require(Fraction(1, 2) + Fraction(1, 24) == Fraction(13, 24) < 1, "Tube outside C_i")
    # Flared collar: y_1 in [1/2 - 1/16, 1/2 + 1/16] = [7/16, 9/16], other strands y_1 <= 1/24
    require(Fraction(7, 16) - Fraction(1, 24) == Fraction(19, 48) > Fraction(3, 8), "Collar gap")
    # On |theta| <= 3*pi/16, u in [1/8, 3/8], h*u <= (1/6)*(3/8) = 1/16, + delta_0 = 1/16 => |y_2| <= 1/8
    require(Fraction(1, 6) * Fraction(3, 8) + Fraction(1, 16) == Fraction(1, 8), "Collar y2")
    require(Fraction(9, 16) ** 2 + Fraction(1, 8) ** 2 < 1, "Flared collar outside C_i")
    # Distance between T_i (major 1/2, minor 1/16) and C_i (major 2, minor rho_0 = 1/4)
    # Using |x - 10i| <= 1/16: sqrt((r_p - 2)^2 + z_p^2) >= 7/16 - 1/16 = 3/8, minus 1/4 = 1/8
    require(Fraction(7, 16) - Fraction(1, 16) - Fraction(1, 4) == Fraction(1, 8) > 0, "T_i-C_i gap")
    require(Fraction(41, 16) ** 2 + Fraction(1, 16) ** 2 < Fraction(11, 4) ** 2, "T_i in B_i")
    require(2 + Fraction(11, 16) < Fraction(11, 4), "Scaled ball in B_i")
    require(4 * 12 * 12 == 576, "576 Jacobian denominator")
    require(2 * Fraction(1, 3) ** 6 == Fraction(2, 729), "Whitehead H_4 example")
    require(Fraction(2, 3) * Fraction(1, 3) ** 2 == Fraction(2, 27), "Whitehead H_4^sat example")
    # Also check orientation of C_i parametrization:
    # (theta, y1, y2) -> ((2+y1) cos th, (2+y1) sin th, -y2) at th = 0:
    # d_th = (0, 2+y1, 0), d_y1 = (1, 0, 0), d_y2 = (0, 0, -1) => det = +(2+y1) > 0
    det_ci = 0 - 2 * (1 * (-1) - 0) + 0
    require(det_ci == 2 > 0, "C_i orientation sign mismatch")
    # Also check Theorem A scaling exponents for d = 3..8
    for d in range(3, 9):
        require(d - 2 >= 1, "d-2 < 1")
        require(2 * (d - 1) < d * (d - 1), "Monomial sum check")
        # Asymmetric: Phi = (1,...,1,1/n), |mu| = n^{d-1} => Phi_min^{d-2} |M| = 1
        n = 16
        phi_min = Fraction(1, n)
        m_raw = phi_min * (n ** (d - 1))
        require(m_raw == Fraction(n ** (d - 2)), "Asymmetric M mismatch")
        require((phi_min ** (d - 2)) * m_raw == Fraction(1), "Asymmetric weighted mismatch")
        # Equal-flux: Phi = (1/n,...,1/n), |mu| = n^{2(d-1)} => Phi_min^{d-2} |M| = 1
        m_eq = (phi_min ** d) * (n ** (2 * (d - 1)))
        require(m_eq == Fraction(n ** (d - 2)), "Equal-flux M mismatch")
        require((phi_min ** (d - 2)) * m_eq == Fraction(1), "Equal-flux weighted mismatch")

    # (b) Theorem C: Hedberg + Vitali-Marcinkiewicz constant on R^3 (using only pi > 3)
    # Weak (1,1): 3^3 = 27; Marcinkiewicz at p=3/2: (3/2) * (2*27) * 2*sqrt(2) = 162*sqrt(2)
    require(Fraction(3, 2) * 54 * 2 == 162, "Marcinkiewicz factor mismatch")
    require(162 * 162 * 2 == 52488, "162^2 * 2 mismatch")
    require(Fraction(52488, 48) == Fraction(2187, 2), "52488/48 mismatch")
    # (2 * (2187 / (2 pi^2))^{1/6})^6 = 69984 / pi^2 < 69984 / 9 = 7776 < 5^6 = 15625
    require(64 * Fraction(2187, 2) == 69984, "69984 mismatch")
    require(Fraction(69984, 9) == 7776 < 5 ** 6, "C_1 = 5 bound violated")
    require(Fraction(1, 4) ** 3 * Fraction(4, 3) == Fraction(1, 48), "48 pi^2 factor mismatch")
    C1 = 5

    # (c) Theorem C: exact majorant recursion constants w_l, m_l and multivariate polynomial check
    def p_add(a: dict, b: dict, s: int = 1) -> dict:
        out = dict(a)
        for k, v in b.items():
            nv = out.get(k, 0) + s * v
            if nv == 0:
                out.pop(k, None)
            else:
                out[k] = nv
        return out

    def p_mul(a: dict, b: dict) -> dict:
        out: dict = {}
        for e1, c1 in a.items():
            for e2, c2 in b.items():
                e = tuple(x + y for x, y in zip(e1, e2))
                nv = out.get(e, 0) + c1 * c2
                if nv == 0:
                    out.pop(e, None)
                else:
                    out[e] = nv
        return out

    def p_pow(a: dict, e: int, d: int) -> dict:
        res = {(0,) * d: 1}
        for _ in range(e):
            res = p_mul(res, a)
        return res

    def p_leq_coeffwise(a: dict, b: dict) -> bool:
        return all(b.get(k, 0) >= a.get(k, 0) for k in set(a) | set(b))

    for d in range(2, 9):
        Nd = icomb(d, 2) + 1
        # Markov remaining flux fraction: 1 - (Nd - 1)/(2 Nd) = 1/2 + 1/(2 Nd) > 1/2
        rem = Fraction(1) - Fraction(Nd - 1, 2 * Nd)
        require(rem == Fraction(1, 2) + Fraction(1, 2 * Nd) > Fraction(1, 2), "Markov mismatch")
        # Disjoint-tube Holder/AM-GM exponent: -2d/3 + (d-2)/3 = -(d+2)/3 < 0
        require(Fraction(-2 * d, 3) + Fraction(d - 2, 3) == Fraction(-(d + 2), 3) < 0,
                "Disjoint-tube exponent mismatch")
        w = [0] * d
        mc = [0] * d
        mc[0] = 1
        for ell in range(1, d):
            w[ell] = C1 * (
                sum(w[t] * w[ell - t] for t in range(1, ell))
                + 2 * sum(mc[s1] * mc[ell - 1 - s1] for s1 in range(0, ell))
            )
            mc[ell] = 2 * Nd * sum(w[t] * mc[ell - t] for t in range(1, ell + 1))
        if d <= 5:
            # Verify coefficientwise polynomial domination in x_1, ..., x_d >= 0!
            zero_e = (0,) * d
            one_p = {zero_e: 1}
            xv = {i: {tuple(1 if j == i - 1 else 0 for j in range(d)): 1} for i in range(1, d + 1)}
            one_plus_s = dict(one_p)
            for i in range(1, d + 1):
                one_plus_s = p_add(one_plus_s, xv[i])
            Wp: dict[tuple[int, int], dict] = {}
            Mlp: dict[tuple[int, int], dict] = {(k, k - 1): one_p for k in range(1, d + 1)}
            Mrp: dict[tuple[int, int], dict] = {(k, k): one_p for k in range(1, d + 1)}
            for ell in range(1, d):
                for a in range(0, d - ell):
                    b = a + ell
                    acc: dict = {}
                    for r in range(a + 1, b):
                        acc = p_add(acc, p_mul(Wp[(a, r)], Wp[(r, b)]))
                    for k in range(a + 1, b + 1):
                        acc = p_add(acc, p_mul(p_mul(Mlp[(k, a)], Mrp[(k, b)]), xv[k]), 2)
                    Wp[(a, b)] = p_add({}, acc, C1)
                    Xab = one_p
                    for i in range(a + 1, b + 1):
                        Xab = p_mul(Xab, xv[i])
                    bound = p_add({}, p_mul(Xab, p_pow(one_plus_s, ell - 1, d)), w[ell])
                    require(p_leq_coeffwise(Wp[(a, b)], bound), f"W bound violated d={d} ({a},{b})")
                for k in range(1, d + 1):
                    a = k - 1 - ell
                    if a >= 0:
                        acc = {}
                        for r in range(a + 1, k):
                            J = p_add({}, p_mul(xv[k], Wp[(a, r)]), 2 * Nd)
                            acc = p_add(acc, p_mul(J, Mlp[(k, r)]))
                        Mlp[(k, a)] = acc
                        Xak = one_p
                        for i in range(a + 1, k + 1):
                            Xak = p_mul(Xak, xv[i])
                        bound = p_add({}, p_mul(Xak, p_pow(one_plus_s, ell - 1, d)), mc[ell])
                        require(p_leq_coeffwise(Mlp[(k, a)], bound), f"Ml bound violated d={d} ({k},{a})")
                    b = k + ell
                    if b <= d - 1:
                        acc = {}
                        for r in range(k, b):
                            J = p_add({}, p_mul(xv[k], Wp[(r, b)]), 2 * Nd)
                            acc = p_add(acc, p_mul(Mrp[(k, r)], J))
                        Mrp[(k, b)] = acc
                        Xkb = one_p
                        for i in range(k, b + 1):
                            Xkb = p_mul(Xkb, xv[i])
                        bound = p_add({}, p_mul(Xkb, p_pow(one_plus_s, ell - 1, d)), mc[ell])
                        require(p_leq_coeffwise(Mrp[(k, b)], bound), f"Mr bound violated d={d} ({k},{b})")
            print(f"    d={d}: N_d={Nd}, w_{d-1}={w[d-1]}, m_{d-1}={mc[d-1]} (coeffwise verified)")
        else:
            print(f"    d={d}: N_d={Nd}, w_{d-1}={w[d-1]}, m_{d-1}={mc[d-1]}")

    # Also verify closed-form integer upper bound on C'_{d, R^3} for d = 2, 3, 4 (q = 1)
    # For d = 3: K_3 = m_2, s_0 = 3 / (2 * K_3)^{1/3}, check K_3 * (1 + s_0^{-1}) * 3^{-5/3}
    # Verify exact integer values: d=2 -> C_1 = 5 (no pruning); d=3 -> N_3=4, w_1=10, m_1=80,
    # w_2 = 5*(100 + 2*(80+80)) = 2100, m_2 = 8*(10*80 + 2100) = 23200.
    K3 = 23200
    require(5 * (100 + 2 * 160) == 2100 and 8 * (800 + 2100) == K3, "K3 arithmetic mismatch")
    # 2 * K3 = 46400 < 36^3 = 46656, so s_0 = 3 / (46400)^{1/3} > 3/36 = 1/12, 1 + s_0^{-1} < 13
    require(2 * K3 == 46400 < 36 ** 3, "36^3 bound mismatch")
    # 3^5 = 243 > 6^3 = 216, so 3^{-5/3} < 1/6; K3 * 13 / 6 = 301600 / 6 < 50267
    require(3 ** 5 == 243 > 6 ** 3 and Fraction(K3 * 13, 6) < 50267, "C'_3 bound mismatch")
    print(f"    Explicit R^3 constants: C_1 = 5, d=3: K_3 = {K3}, C'_3 <= 50267")

    # (d) Theorem D constants
    # Case 1: r_0 <= (4/Phi_min) mu(M)^{1/2} ||B||_2 => E_g = (1/2) ||B||_2^2 >= r_0^2 / (32 mu(M)) Phi_min^2
    require(Fraction(1, 2) * Fraction(1, 16) == Fraction(1, 32), "Case 1 1/32 mismatch")
    # Inscribed round disk radius (49/100) h: area/h^2 = pi * (49/100)^2 > 3 * 2401/10000 = 7203/10000 > 7/10
    require(3 * Fraction(49, 100) ** 2 == Fraction(7203, 10000) > Fraction(7, 10), "Disk area fraction")
    require(Fraction(29, 40) < Fraction(3, 4), "29/40 >= 3/4")
    require(Fraction(29, 40) * Fraction(7, 10) == Fraction(203, 400) > Fraction(1, 2), "Disk flux fraction")
    # d = 3 Theorem D(b): Markov with N = 4 (3 conditions): 1 - 3/8 = 5/8 > 1/2
    require(Fraction(1) - Fraction(3, 8) == Fraction(5, 8) > Fraction(1, 2), "Thm D(b) Markov")
    # d = 3 Holder/AM-GM for x_1 x_2 x_3 S^3: 3^{-2} * 3^{1} = 1/3 <= 1
    require(Fraction(-6, 3) + Fraction(3, 3) == Fraction(-1) < 0, "Thm D(b) AM-GM exponent")
    # Metric-comparison exponent for 2-form L^{3/2}: (Lambda^1)^{3/2} * Lambda^{3/2} = Lambda^3
    require(Fraction(3, 2) + Fraction(3, 2) == 3, "Lambda^3 mismatch")
    # Conformal invariance of 2-form L^{3/2} in 3D: (-2)*(3/2) + 3 = 0
    require(Fraction(-2) * Fraction(3, 2) + 3 == 0, "Conformal invariance exponent mismatch")
    # Holder L^{3/2} -> L^2: 1/(4/3) + 1/4 = 1, (3/2)*(4/3) = 2, (1/4)*(2/3) = 1/6
    require(Fraction(3, 4) + Fraction(1, 4) == 1 and Fraction(1, 4) * Fraction(2, 3) == Fraction(1, 6),
            "Holder L^{3/2}->L^2 mismatch")
    print("    OK: all comb geometry, scaling, recursion, and Theorem C/D constants verified.")


def main() -> int:
    print("PC-12229 exact-arithmetic verification (Python stdlib int/Fraction only)")
    check_algebras()
    check_form_identities()
    check_magnus_and_links()
    check_geometry_and_constants()
    print(f"ALL CHECKS PASSED ({CHECK_COUNT} exact require() checks).")
    return 0


if __name__ == "__main__":
    sys.exit(main())
