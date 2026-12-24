"""Deterministic symbolic and numerical verification for PC-90753 (PROOF.md).

Checks every algebraic identity, matrix identity, inequality constant, and
combinatorial lemma in PROOF.md, plus exact small-n stationary measures and a
small fixed-seed Monte Carlo illustration of the sign discrepancy (explicitly
labeled as non-proof numerical evidence). Exits 2 on extra CLI arguments.
"""

import os
import sys

if len(sys.argv) != 1:
    sys.stderr.write("Usage: verify.py (takes no arguments)\n")
    sys.exit(2)

os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

from bisect import bisect_left
from fractions import Fraction
import math
import numpy as np
from scipy.integrate import quad
from scipy.linalg import expm
from scipy.special import airy
import sympy as sp


def require(cond, msg):
    if not cond:
        sys.stderr.write(f"NOT VERIFIED: {msg}\n")
        sys.exit(1)


def check_constants_and_hj_sign():
    lam = sp.Symbol("lam", positive=True)
    s = sp.sqrt(lam)
    mu = sp.Symbol("mu")
    J = 2 * (lam * (1 + mu) / (1 - mu) - (1 - mu) / (1 + mu))
    p0 = 1 / (1 + s)
    q0 = s / (1 + s)
    mu0 = (1 - s) / (1 + s)
    v = 2 * (1 + s) ** 2
    G = (1 + s) ** 3 * (1 - s) / s
    A = 4 * s / (1 + s) ** 2
    At = 8 * s
    Gamt = 8 * s * (1 - s) / (1 + s) ** 3

    require(sp.simplify(2 * p0 - 1 - mu0) == 0, "mu0 = 2p0 - 1")
    require(sp.simplify(lam * p0 / q0 - s) == 0, "lam p0/q0 = sqrt(lam)")
    require(sp.simplify(q0 / p0 - s) == 0, "q0/p0 = sqrt(lam)")
    require(sp.simplify(lam / q0**2 - v / 2) == 0, "lam/q0^2 = v/2")
    require(sp.simplify(1 / p0**2 - v / 2) == 0, "1/p0^2 = v/2")
    require(sp.simplify(J.subs(mu, mu0)) == 0, "J(mu0) = 0")
    require(sp.simplify(sp.diff(J, mu).subs(mu, mu0) - v) == 0, "J'(mu0) = v")
    require(sp.simplify(sp.diff(J, mu, 2).subs(mu, mu0) - G) == 0, "J''(mu0) = G")
    require(sp.simplify(1 - mu0**2 - A) == 0, "A = 1 - mu0^2")
    require(sp.simplify(A * v - At) == 0, "At = A*v")
    require(sp.simplify((G / v**3) * At**2 - Gamt) == 0, "Gamt = (G/v^3) At^2")

    # Check (6.4): J(mu0 + u) + w = 0 for u = -w/v - (G/(2 v^3)) w^2 + O(w^3)
    w = sp.Symbol("w")
    u_corr = -w / v - G * w**2 / (2 * v**3)
    ser_corr = sp.series(J.subs(mu, mu0 + u_corr) + w, w, 0, 3).removeO()
    require(sp.simplify(ser_corr) == 0, "HJ inversion (6.4)")
    u_wrong = -w / v + G * w**2 / (2 * v**3)
    ser_wrong = sp.series(J.subs(mu, mu0 + u_wrong) + w, w, 0, 3).removeO()
    require(sp.simplify(ser_wrong - G * w**2 / v**2) == 0, "HJ wrong sign residual")

    # Check (6.3): exact rescaling identity
    n_sym, N_sym = sp.symbols("n N", positive=True)
    L_sym = n_sym * s
    lhs = (n_sym - 2 * N_sym - mu0 * n_sym) / (2 * L_sym ** sp.Rational(1, 3) * (1 - s) ** sp.Rational(1, 3) / (1 + s))
    rhs = -((1 + s) / (1 - s) ** sp.Rational(1, 3)) * (N_sym - L_sym) / L_sym ** sp.Rational(1, 3) - (
        L_sym ** sp.Rational(2, 3) * s / (1 - s) ** sp.Rational(1, 3)
    )
    require(sp.simplify(lhs - rhs) == 0, "rescaling identity (6.3)")
    print("[PASS] 1. Constants (1.1)-(1.4), rescaling (6.3), and HJ inversion (6.4)")


def direct_tilted_Q(n, lam, alpha, beta, zp, zm):
    """Build Q_n(zp, zm) directly from the update rules in basis (+1, -1)^n.

    Index k in 0..2^n-1 encodes (eta_1, ..., eta_n) in big-endian tensor order:
    bit 0 (MSB) = 0 means +1, bit = 1 means -1.
    """
    dim = 1 << n
    Q = np.zeros((dim, dim), dtype=float)

    def get_spin(st, i):
        # i in 0..n-1; returns +1 if bit is 0 else -1
        return -1 if ((st >> (n - 1 - i)) & 1) else 1

    def flip(st, i):
        return st ^ (1 << (n - 1 - i))

    def add(st, nst, rate, w):
        Q[st, st] -= rate
        Q[st, nst] += rate * w

    for st in range(dim):
        # J_0^+
        if alpha > 0:
            jstar = next((j for j in range(n) if get_spin(st, j) == -1), n)
            if jstar < n:
                add(st, flip(st, jstar), alpha, 1.0)
            else:
                add(st, st, alpha, zp)
        # J_0^-
        if beta > 0:
            jstar = next((j for j in range(n) if get_spin(st, j) == 1), n)
            if jstar < n:
                add(st, flip(st, jstar), beta, 1.0)
            else:
                add(st, st, beta, zm)
        # Bulk clocks
        for i in range(n):
            si = get_spin(st, i)
            rate = lam if si == 1 else 1.0
            w_out = zp if si == 1 else zm
            jstar = next((j for j in range(i + 1, n) if get_spin(st, j) == -si), n)
            if jstar < n:
                add(st, flip(flip(st, i), jstar), rate, 1.0)
            else:
                add(st, flip(st, i), rate, w_out)
    return Q


def check_burke():
    # Symbolic n=1 and n=2 check of (2.1)-(2.3)
    lam, p, zp, zm = sp.symbols("lam p zp zm")
    q = 1 - p
    alpha = lam * p / q
    beta = q / p
    Tp = sp.Matrix([[zp, 0], [1, 0]])
    Tm = sp.Matrix([[0, 1], [0, zm]])
    Qclk = sp.Matrix([[-lam, lam * zp], [zm, -1]])
    Q1 = -(alpha + beta) * sp.eye(2) + alpha * Tp + beta * Tm + Qclk
    pi1 = sp.Matrix([[p, q]])
    eig = alpha * (zp - 1) + beta * (zm - 1)
    require(sp.simplify(pi1 * Q1 - eig * pi1) == sp.zeros(1, 2), "symbolic Burke n=1")
    Q1_0 = Q1.subs({zp: 0, zm: 0})
    Q1_p = sp.expand(Q1.subs({zp: 1, zm: 0}) - Q1_0)
    Q1_m = sp.expand(Q1.subs({zp: 0, zm: 1}) - Q1_0)
    Q2 = (
        sp.kronecker_product(Q1_0, sp.eye(2))
        + sp.kronecker_product(Q1_p, Tp)
        + sp.kronecker_product(Q1_m, Tm)
        + sp.kronecker_product(sp.eye(2), Qclk)
    )
    pi2 = sp.kronecker_product(pi1, pi1)
    require(sp.simplify(pi2 * Q2 - eig * pi2) == sp.zeros(1, 4), "symbolic Burke n=2")

    # Numerical check of (2.2) tensor recursion vs direct_tilted_Q and (2.3) for n=1..5
    max_err_rec = 0.0
    max_err_eig = 0.0
    max_err_pgf = 0.0
    for lam_v, p_v in [(0.125, 1.0 / (1.0 + math.sqrt(0.125))), (0.3, 0.4), (1.0, 0.5), (1.7, 0.65)]:
        q_v = 1.0 - p_v
        a_v = lam_v * p_v / q_v
        b_v = q_v / p_v
        pi_1 = np.array([p_v, q_v])
        pi_n = pi_1.copy()
        for n in range(1, 6):
            zp_v, zm_v = 0.37, 0.81
            Qd = direct_tilted_Q(n, lam_v, a_v, b_v, zp_v, zm_v)
            if n >= 2:
                Q0 = direct_tilted_Q(n - 1, lam_v, a_v, b_v, 0.0, 0.0)
                Qp = direct_tilted_Q(n - 1, lam_v, a_v, b_v, 1.0, 0.0) - Q0
                Qm = direct_tilted_Q(n - 1, lam_v, a_v, b_v, 0.0, 1.0) - Q0
                Tp_v = np.array([[zp_v, 0.0], [1.0, 0.0]])
                Tm_v = np.array([[0.0, 1.0], [0.0, zm_v]])
                Qc_v = np.array([[-lam_v, lam_v * zp_v], [zm_v, -1.0]])
                Qr = (
                    np.kron(Q0, np.eye(2))
                    + np.kron(Qp, Tp_v)
                    + np.kron(Qm, Tm_v)
                    + np.kron(np.eye(1 << (n - 1)), Qc_v)
                )
                max_err_rec = max(max_err_rec, float(np.max(np.abs(Qd - Qr))))
            ev = a_v * (zp_v - 1.0) + b_v * (zm_v - 1.0)
            max_err_eig = max(max_err_eig, float(np.max(np.abs(pi_n @ Qd - ev * pi_n))))
            if n == 4:
                # Two-interval PGF + independence of eta(t)
                Q_a = direct_tilted_Q(n, lam_v, a_v, b_v, 0.3, 0.7)
                Q_b = direct_tilted_Q(n, lam_v, a_v, b_v, 0.9, 0.2)
                vec = pi_n @ expm(0.4 * Q_a) @ expm(0.9 * Q_b)
                fac = math.exp(0.4 * (a_v * (-0.7) + b_v * (-0.3)) + 0.9 * (a_v * (-0.1) + b_v * (-0.8)))
                max_err_pgf = max(max_err_pgf, float(np.max(np.abs(vec - fac * pi_n))))
            pi_n = np.kron(pi_n, pi_1)
    require(max_err_rec < 1e-14, f"Burke recursion err {max_err_rec}")
    require(max_err_eig < 1e-14, f"Burke eigen err {max_err_eig}")
    require(max_err_pgf < 1e-14, f"Burke PGF err {max_err_pgf}")
    print("[PASS] 2. Theorem 1 (Burke property): symbolic n=1,2, recursion/eigen/PGF n=1..5 (<1e-14)")


def check_minmax_and_reflection():
    # Exhaustive check of (3.1)-(3.4) for all 2^n configs, n=1..7
    for n in range(1, 8):
        for st in range(1 << n):
            spins = [1 if ((st >> i) & 1) else -1 for i in range(n)]
            b0 = 4
            h = [b0]
            for sp_i in spins:
                h.append(h[-1] + sp_i)
            # Bulk N_{i, +} and N_{i, -} (1-indexed i)
            for i in range(1, n + 1):
                for sgn in (1, -1):
                    ns = list(spins)
                    if ns[i - 1] == sgn:
                        ns[i - 1] = -sgn
                        for j in range(i, n):
                            if ns[j] == -sgn:
                                ns[j] = sgn
                                break
                    nh = [b0]
                    for sp_i in ns:
                        nh.append(nh[-1] + sp_i)
                    for x in range(n + 1):
                        if x < i:
                            exp = h[x]
                        elif sgn == 1:
                            exp = min(h[x], h[i - 1] + x - i - 1)
                        else:
                            exp = max(h[x], h[i - 1] - x + i + 1)
                        require(nh[x] == exp, f"minmax bulk n={n} i={i} sgn={sgn} x={x}")
            # Boundary J_0^+, J_0^-
            for sgn in (1, -1):
                ns = list(spins)
                nb = b0 - 2 * sgn
                for j in range(n):
                    if ns[j] == -sgn:
                        ns[j] = sgn
                        break
                nh = [nb]
                for sp_i in ns:
                    nh.append(nh[-1] + sp_i)
                for x in range(n + 1):
                    exp = min(h[x], nb + x) if sgn == 1 else max(h[x], nb - x)
                    require(nh[x] == exp, f"minmax bdy n={n} sgn={sgn} x={x}")

    # Exact reflection principle for k=0..12 and binomial lower bound for k=0..500
    for k in range(13):
        good = 0
        for mask in range(1 << k):
            pos = 0
            ok = True
            for j in range(k):
                pos += 1 if ((mask >> j) & 1) else -1
                if pos < 0:
                    ok = False
                    break
            if ok:
                good += 1
        require(good == math.comb(k, k // 2), f"reflection k={k}")
    for k in range(501):
        # Check (2^{-k} C(k, k//2))^2 >= 1 / (4 (k + 1)) in exact integer arithmetic
        c = math.comb(k, k // 2)
        require(4 * (k + 1) * c * c >= (1 << (2 * k)), f"binom lb k={k}")
    require(2.0 * math.exp(-2.0) < math.exp(-1.0), "forgetting constant 2/e^2 < 1/e")
    print("[PASS] 3. Lemma 3.1 (exhaustive n=1..7), Lemma 3.2, and Prop 3.3 reflection/binomial (k<=500)")


def check_section4_identities():
    # (4.2) palindromic transposition identity for r=1..10
    for r in range(1, 11):
        arr = list(range(r + 1))
        seq = list(range(r)) + list(range(r - 2, -1, -1))
        require(len(seq) == 2 * r - 1, "palindrome length")
        for z in seq:
            arr[z], arr[z + 1] = arr[z + 1], arr[z]
        exp = list(range(r + 1))
        exp[0], exp[r] = exp[r], exp[0]
        require(arr == exp, f"palindrome r={r}")

    # (4.4) Dirichlet form comparison on n=4, 5
    rng = np.random.default_rng(12345)
    for lam_v, p_v in [(0.125, 1.0 / (1.0 + math.sqrt(0.125))), (0.5, 0.3), (1.0, 0.5)]:
        q_v = 1.0 - p_v
        for n in (4, 5):
            L = direct_tilted_Q(n, lam_v, lam_v * p_v / q_v, q_v / p_v, 1.0, 1.0)
            pi = np.array([1.0])
            for _ in range(n):
                pi = np.kron(pi, np.array([p_v, q_v]))
            for _ in range(5):
                g = rng.standard_normal(1 << n)
                lhs = -float(np.sum(pi * g * (L @ g)))
                diff = g[None, :] - g[:, None]
                L_off = L.copy()
                np.fill_diagonal(L_off, 0.0)
                mid = 0.5 * float(np.sum(pi[:, None] * L_off * diff * diff))
                E = 0.0
                for z in range(n - 1):
                    b0 = n - 1 - z
                    b1 = n - 2 - z
                    for st in range(1 << n):
                        if ((st >> b0) & 1) != ((st >> b1) & 1):
                            nst = st ^ (1 << b0) ^ (1 << b1)
                            E += pi[st] * (g[nst] - g[st]) ** 2
                require(abs(lhs - mid) < 1e-12, "Dirichlet equality (4.4)")
                require(lhs >= (1.0 + lam_v) / 4.0 * E - 1e-12, "Dirichlet lb (4.4)")

    # (4.6) and (4.7) tent kernel identities in exact rational arithmetic
    for W in (2, 3, 5, 7):
        def phi(z):
            return max(Fraction(0), Fraction(W) - abs(z)) / Fraction(W * W)

        for m in (-2, 0, 3):
            for th in (Fraction(0), Fraction(1, 5), Fraction(1, 2), Fraction(7, 9)):
                z = Fraction(m) + th
                tot = sum(phi(Fraction(y) - z) for y in range(m - W - 2, m + W + 3))
                require(tot == 1, f"tent sum W={W} z={z}")
                if th > 0:
                    # arbitrary centered height increments
                    inc = {x: Fraction((3 * x + 1) % 7 - 3) for x in range(m - W - 2, m + W + 3)}
                    th_h = {m - W - 2: Fraction(5)}
                    for x in range(m - W - 1, m + W + 3):
                        th_h[x] = th_h[x - 1] + inc[x]
                    lhs = Fraction(0)
                    for y in range(m - W + 1, m + 1):
                        lhs -= th_h[y] / Fraction(W * W)
                    for y in range(m + 1, m + W + 1):
                        lhs += th_h[y] / Fraction(W * W)
                    rhs = sum(phi(Fraction(x - m - 1)) * inc[x] for x in range(m - W - 1, m + W + 3))
                    require(lhs == rhs, f"tent deriv W={W} m={m} th={th}")

    # (4.9), (4.10), (4.11), and (4.19) current decomposition in exact arithmetic
    for lam_f, s_f in [(Fraction(1, 4), Fraction(1, 2)), (Fraction(1, 9), Fraction(1, 3)), (Fraction(1, 1), Fraction(1, 1))]:
        p0 = Fraction(1) / (1 + s_f)
        q0 = 1 - p0
        mu0 = 2 * p0 - 1
        v = 2 * (1 + s_f) ** 2
        W = 3
        R = 4
        z = Fraction(13, 5)

        def phi(val):
            return max(Fraction(0), Fraction(W) - abs(val)) / Fraction(W * W)

        c0 = 2 * s_f * (q0**R - p0**R)
        ar = [lam_f / q0 * (p0**r - p0**R) + (q0**r - q0**R) / p0 for r in range(R)]
        eps_R = v - sum(ar)
        require(0 <= eps_R <= v * (1 + R) * p0**R, "eps_R bound")
        for r in range(R):
            require(0 <= ar[r] <= v * p0**r / 2, "a_r bound")

        for trial in range(10):
            xi = {i: Fraction(int(rng.integers(0, 2))) for i in range(-15, 20)}
            xb = {i: xi[i] - p0 for i in xi}
            lhs = Fraction(0)
            for y in range(-5, 10):
                py = phi(Fraction(y) - z)
                if py == 0:
                    continue
                rp = sum(math.prod(xi[i] for i in range(y - k + 1, y + 1)) for k in range(1, R + 1))
                rm = sum(math.prod(1 - xi[i] for i in range(y - k + 1, y + 1)) for k in range(1, R + 1))
                lhs += py * (2 * lam_f * rp - 2 * rm)
            rhs = c0
            for y in range(-5, 10):
                py = phi(Fraction(y) - z)
                if py == 0:
                    continue
                for r in range(R):
                    rhs += py * ar[r] * (2 * xi[y - r] - 1 - mu0)
            for d in range(1, R):
                for u in range(-10, 10):
                    cp = 2 * lam_f * sum(
                        phi(Fraction(y) - z)
                        * p0 ** (y - u - d)
                        * sum(p0 ** (k - 1 - (y - u)) for k in range(y - u + 1, R + 1))
                        for y in range(u + d, u + R)
                    )
                    cm = 2 * sum(
                        phi(Fraction(y) - z)
                        * q0 ** (y - u - d)
                        * sum(q0 ** (k - 1 - (y - u)) for k in range(y - u + 1, R + 1))
                        for y in range(u + d, u + R)
                    )
                    require(0 <= cp <= v / W and 0 <= cm <= v / W, "c_{u,d} bound")
                    mp = math.prod(xi[i] for i in range(u + 1, u + d))
                    mm = math.prod(1 - xi[i] for i in range(u + 1, u + d))
                    if lam_f == 1:
                        require(cp == cm, "c+ == c- at lam=1")
                        tel = 2 * sum(
                            math.prod(xi[i] for i in range(u + 1, u + r))
                            * math.prod(1 - xi[i] for i in range(u + r + 1, u + d))
                            * xb[u + r]
                            for r in range(1, d)
                        )
                        require(mp - mm == tel, "telescoping (4.19)")
                    rhs += cp * xb[u] * mp * xb[u + d] - cm * xb[u] * mm * xb[u + d]
            require(lhs == rhs, f"current decomp lam={lam_f} trial={trial}")

    # (4.16) and (4.20) telescoping & disjointness checks for J=3
    J = 3
    u = 0
    for d in (1, 2, 3, 4):
        xi = {i: Fraction(int(rng.integers(0, 2))) for i in range(-40, 40)}
        xb = {i: xi[i] - Fraction(2, 3) for i in xi}

        def avg16(S):
            return sum(xb[i] for i in S) / Fraction(len(S))

        m_supp = set(range(u + 1, u + d))
        acc16 = Fraction(0)
        for m in range(J):
            lm = 1 << m
            Lm = list(range(u - lm + 1, u + 1))
            Lm1 = list(range(u - 2 * lm + 1, u + 1))
            Rm = list(range(u + d, u + d + lm))
            Rm1 = list(range(u + d, u + d + 2 * lm))
            require(set(Lm1).isdisjoint(m_supp | set(Rm)), "(4.16) L disj")
            require(set(Rm1).isdisjoint(set(Lm1) | m_supp), "(4.16) R disj")
            dL = sum(xi[u - j] - xi[u - j - lm] for j in range(lm)) / Fraction(2 * lm)
            dR = sum(xi[u + d + j] - xi[u + d + j + lm] for j in range(lm)) / Fraction(2 * lm)
            require(dL == avg16(Lm) - avg16(Lm1), "(4.16) dL formula")
            require(dR == avg16(Rm) - avg16(Rm1), "(4.16) dR formula")
            acc16 += dL * avg16(Rm) + avg16(Lm1) * dR
        ell = 1 << J
        acc16 += avg16(range(u - ell + 1, u + 1)) * avg16(range(u + d, u + d + ell))
        require(acc16 == xb[u] * xb[u + d], "telescoping (4.16)")

    for d in (2, 3, 4):
        for r in range(1, d):
            xi = {i: Fraction(int(rng.integers(0, 2))) for i in range(-40, 40)}
            xb = {i: xi[i] - Fraction(1, 2) for i in xi}

            def avg(S):
                return sum(xb[i] for i in S) / Fraction(len(S))

            p_supp = set(range(u + 1, u + d)) - {u + r}
            require({u - 2, u}.isdisjoint(set(range(u + 1, u + d + 1))), "init1 disj")
            require({u - 1, u + r}.isdisjoint({u - 2, u + d} | p_supp), "init2 disj")
            acc = (xi[u] - xi[u - 2]) * xb[u + r] * xb[u + d] + (xi[u + r] - xi[u - 1]) * xb[u - 2] * xb[u + d]
            for m in range(J):
                lm = 1 << m
                Lm = list(range(u - 2 * lm, u - lm))
                Lm1 = list(range(u - 4 * lm, u - 2 * lm))
                Cm = list(range(u - lm, u))
                Cm1 = list(range(u - 2 * lm, u))
                Rm = list(range(u + d, u + d + lm))
                Rm1 = list(range(u + d, u + d + 2 * lm))
                require(set(Lm + Lm1).isdisjoint(set(Cm) | p_supp | set(Rm)), "L disj")
                require(set(Cm + Cm1).isdisjoint(set(Lm1) | p_supp | set(Rm)), "C disj")
                require(set(Rm + Rm1).isdisjoint(set(Lm1) | set(Cm1) | p_supp), "R disj")
                dL = sum(
                    (xi[u - lm - 1 - j] - xi[u - 2 * lm - 1 - j])
                    + (xi[u - lm - 1 - j] - xi[u - 3 * lm - 1 - j])
                    for j in range(lm)
                ) / Fraction(2 * lm)
                require(dL == avg(Lm) - avg(Lm1), "dL formula")
                dC = sum(xi[u - 1 - j] - xi[u - 1 - j - lm] for j in range(lm)) / Fraction(2 * lm)
                require(dC == avg(Cm) - avg(Cm1), "dC formula")
                dR = sum(xi[u + d + j] - xi[u + d + j + lm] for j in range(lm)) / Fraction(2 * lm)
                require(dR == avg(Rm) - avg(Rm1), "dR formula")
                acc += dL * avg(Cm) * avg(Rm) + dC * avg(Lm1) * avg(Rm) + dR * avg(Lm1) * avg(Cm1)
            ell = 1 << J
            acc += avg(range(u - 2 * ell, u - ell)) * avg(range(u - ell, u)) * avg(range(u + d, u + d + ell))
            require(acc == xb[u] * xb[u + r] * xb[u + d], "telescoping (4.20)")

    # Exact rational checks of Section 4, 5, and 6 numerical constants and exponents
    require(Fraction(4) * 3 * Fraction(1, 4) == 3, "Sec 4.4 dyadic const 3")
    require(2 * 3 * 2 * 2 == 24, "(4.17) const 24")
    require(Fraction(12, 2**17) < 1, "Sec 4.4 12 * 2^{-27} < 2^{-10}")
    require(Fraction(2) * 9 * Fraction(1, 16) <= 2, "Sec 4.4 18/16 <= 2")
    require(3 * 2 == 6 and 2 * 6 == 12 and 2 * 12 == 24, "(4.18) consts")
    require(Fraction(4, 8) * 4 * 3 * 256 == 1536, "Sec 4.5 const 1536")
    require(Fraction(4, 8) * 3 * 256 == 384, "Sec 4.5 const 384")
    require(Fraction(4, 8) * 3 * 64 == 96, "Sec 4.5 const 96")
    require(Fraction(256, 4**3) == 4, "Sec 4.5 const 4")
    require(Fraction(4, 8) * 16 == 8 and 2 * 8 == 16, "Sec 4.5 theta_max consts")
    require(Fraction(2) * Fraction(1, 4) * 4 == 2, "Sec 4.5 top-level var const 2")
    require(Fraction(1, 2) * (1 + Fraction(1, 2) - Fraction(3, 4)) == Fraction(3, 8), "Sec 4.4 n exp")
    require(Fraction(1, 2) * (Fraction(-3, 2) - Fraction(3, 4)) + 2 == Fraction(7, 8), "Sec 4.4 log exp")
    require(Fraction(1, 2) - Fraction(1, 2) * (Fraction(3, 4) - Fraction(3, 2)) == Fraction(7, 8), "Sec 4.4 top log exp")
    require(Fraction(9, 2) - 2 == Fraction(5, 2), "Sec 4.5 log exp")
    require(Fraction(1, 2) - 6 == Fraction(-11, 2), "Sec 4.5 (4.15) log exp")
    require(Fraction(7, 2) * (Fraction(1, 2) - Fraction(9, 16)) + Fraction(1, 4) == Fraction(1, 32), "Thm 4 9/16 exp")
    require(Fraction(27, 10) ** 3 > 16, "e^3 > 2.7^3 > 16")
    require(Fraction(17, 10) ** 2 < 3 and 6 * Fraction(17, 10) * 3 > 25, "6 sqrt(3) pi > 25")
    require(Fraction(1, 6) + Fraction(5, 8) * Fraction(1, 25) == Fraction(23, 120) < Fraction(1, 5), "23/120 < 1/5")
    print("[PASS] 4. Section 4 identities & exact constants: (4.2), (4.4), (4.6)-(4.7), (4.9)-(4.11), (4.16), (4.19)-(4.20)")


def stationary_anchored(n, lam):
    Q = direct_tilted_Q(n, lam, 0.0, 0.0, 1.0, 1.0)
    A = Q.T.copy()
    A[-1, :] = 1.0
    b = np.zeros(1 << n)
    b[-1] = 1.0
    nu = np.linalg.solve(A, b)
    require(float(np.max(np.abs(nu @ Q))) < 1e-12, f"stationary residual n={n}")
    require(float(np.min(nu)) > 0.0, f"stationary positivity n={n}")
    return Q, nu


def check_theorem3_and_small_n():
    for lam in (0.125, 0.25, 1.0):
        sl = math.sqrt(lam)
        p0 = 1.0 / (1.0 + sl)
        q0 = 1.0 - p0
        prev_d = []
        for n in range(1, 9):
            Q, nu = stationary_anchored(n, lam)
            pi = np.array([1.0])
            for _ in range(n):
                pi = np.kron(pi, np.array([p0, q0]))
            f = nu / pi
            sf = np.sqrt(f)
            # Check (5.2)
            lstar1 = (pi @ Q) / pi
            form = np.zeros(1 << n)
            for st in range(1 << n):
                lp = 0
                for i in range(n):
                    if ((st >> (n - 1 - i)) & 1) == 0:
                        lp += 1
                    else:
                        break
                lm = 0
                for i in range(n):
                    if ((st >> (n - 1 - i)) & 1) == 1:
                        lm += 1
                    else:
                        break
                form[st] = sl * (lp < n) + sl * (lm < n) - lam * lp - lm
            require(float(np.max(np.abs(lstar1 - form))) < 1e-13, f"(5.2) lam={lam} n={n}")
            # Check (5.1) and (1.9) and monotonicity d_i(n) >= d_i(n-1)
            Q_off = Q.copy()
            np.fill_diagonal(Q_off, 0.0)
            diff = sf[None, :] - sf[:, None]
            two_D = float(np.sum(pi[:, None] * Q_off * diff * diff))
            require(two_D <= float(nu @ lstar1) + 1e-13, f"(5.1) lam={lam} n={n}")
            di = []
            for i in range(n - 1):
                b0 = n - 1 - i
                b1 = n - 2 - i
                val = 0.0
                for st in range(1 << n):
                    if ((st >> b0) & 1) != ((st >> b1) & 1):
                        nst = st ^ (1 << b0) ^ (1 << b1)
                        val += pi[st] * (sf[nst] - sf[st]) ** 2
                di.append(val)
            require(0.5 * (1.0 + lam) * sum(di) <= two_D + 1e-13, "adj <= two_D")
            require(sum(di) <= 4.0 * sl / (1.0 + lam) + 1e-13, "(1.9)")
            for i in range(len(prev_d)):
                require(di[i] >= prev_d[i] - 1e-14, f"d_i monotone lam={lam} n={n} i={i}")
            prev_d = di

            # Check (5.5) and (5.6) for n = 8, k = 5, ell = 3
            if n == 8:
                k, ell = 5, 3
                D_kl = sum(di[k - ell : k + ell - 1])
                mk = np.array([k - 2 * sum((st >> (n - 1 - i)) & 1 for i in range(k)) for st in range(1 << n)], dtype=float)
                var_mk = float(nu @ (mk**2) - (nu @ mk) ** 2)
                S_arr = np.array([sum(1 - ((st >> (n - 1 - i)) & 1) for i in range(k - ell, k + ell)) for st in range(1 << n)], dtype=float)
                lb_55 = float(nu @ (S_arr * (2 * ell - S_arr))) / (4 * ell) - 0.5 - 2 * ell**3 * D_kl
                require(var_mk >= lb_55 - 1e-12, f"(5.5) lam={lam}")
                min_pair = min(
                    float(sum(nu[st] for st in range(1 << n) if ((st >> (n - 1 - x)) & 1) == 0 and ((st >> (n - 2 - x)) & 1) == 1))
                    for x in range(k - ell, k + ell - 1)
                )
                lb_56 = (ell - 1) * min_pair - ell * math.sqrt(8 * ell * D_kl) - 0.5 - 2 * ell**3 * D_kl
                require(var_mk >= lb_56 - 1e-12, f"(5.6) lam={lam}")

    # Check exact bipartite identity in (5.4)
    for ell in range(1, 10):
        for kl in range(ell + 1):
            for kr in range(ell + 1):
                S = kl + kr
                lhs = 2 * (kl * (ell - kr) + (ell - kl) * kr)
                rhs = S * (2 * ell - S) + (2 * kl - S) ** 2
                require(lhs == rhs, "bipartite identity")

    print("[PASS] 5. Theorem 3: (1.9), (5.1)-(5.2), d_i monotonicity (n=1..8), (5.4)-(5.6)")

    # Print exact small-n moments at lambda = 1/8
    lam = 0.125
    sl = math.sqrt(lam)
    mu0 = (1.0 - sl) / (1.0 + sl)
    gam = 8.0 * sl * (1.0 - sl) / (1.0 + sl) ** 3
    print("Exact stationary moments at lambda = 1/8 (mu0 = {:.6f}, Gamma_tilde = {:.6f}):".format(mu0, gam))
    prev_shift = 0.0
    for n in range(1, 11):
        _, nu = stationary_anchored(n, lam)
        # bit 1 is -1, so M_n = n - 2 * popcount(st)
        ms = np.array([n - 2 * st.bit_count() for st in range(1 << n)], dtype=float)
        mean = float(nu @ ms)
        shift = mean - mu0 * n
        var = float(nu @ ((ms - mean) ** 2))
        skew = float(nu @ ((ms - mean) ** 3)) / (var**1.5)
        p_le0 = float(np.sum(nu[ms <= mu0 * n]))
        require(shift > prev_shift and skew < 0.0, f"small-n sign/monotonicity n={n}")
        prev_shift = shift
        print(
            f"  n={n:2d}: E[M_n]-mu0*n={shift:+.6f}, Var={var:.6f}, "
            f"skew={skew:+.6f}, P(M_n<=mu0*n)={p_le0:.6f}"
        )


def lis_length(seq):
    tails = []
    for y in seq:
        idx = bisect_left(tails, y)
        if idx == len(tails):
            tails.append(y)
        else:
            tails[idx] = y
    return len(tails)


def check_theorem4_and_airy():
    # Check D_k(pi) = 2 * L_k on 300 random fixed-point-free involutions (k=1..30)
    rng = np.random.default_rng(2026)
    for k in (1, 2, 5, 10, 20, 30):
        for _ in range(50):
            U = rng.random(2 * k)
            pairs = [(min(U[2 * j], U[2 * j + 1]), max(U[2 * j], U[2 * j + 1])) for j in range(k)]
            # L_k: points (u_j, -w_j) sorted by increasing v = -w_j, LIS of u_j
            pts = sorted(((u, -w) for w, u in pairs), key=lambda t: t[1])
            Lk = lis_length([u for u, _ in pts])
            # Also check sorting by u_j, LIS of v_j
            pts2 = sorted(((u, -w) for w, u in pairs), key=lambda t: t[0])
            require(Lk == lis_length([v for _, v in pts2]), "LIS symmetry")
            # Involution pi
            order = np.argsort(U)
            rank = np.empty(2 * k, dtype=int)
            rank[order] = np.arange(2 * k)
            pi = [0] * (2 * k)
            for j in range(k):
                a, b = int(rank[2 * j]), int(rank[2 * j + 1])
                pi[a] = b
                pi[b] = a
            # LDS of pi = LIS of -pi
            Dk = lis_length([-x for x in pi])
            require(Dk == 2 * Lk, f"D_k != 2 L_k for k={k}")

    # Check exact Airy antiderivative symbolically
    x = sp.Symbol("x")
    y = sp.Function("y")(x)
    expr = x**2 * y**2 - x * sp.diff(y, x) ** 2 + y * sp.diff(y, x)
    deriv = sp.simplify(sp.diff(expr, x).subs(sp.diff(y, x, 2), x * y))
    require(deriv == 3 * x * y**2, "Airy antiderivative")

    # Check Tr(K_0) = 1/6, ||K_0||_HS^2 = 1/(6 sqrt(3) pi), and F_1(0) > e^{-1/5} > 4/5
    tr, _ = quad(lambda u: float(airy(2.0 * u)[0]), 0.0, 25.0)
    hs2, _ = quad(lambda t: t * float(airy(t)[0]) ** 2, 0.0, 25.0)
    hs2_exact = 1.0 / (6.0 * math.sqrt(3.0) * math.pi)
    require(abs(tr - 1.0 / 6.0) < 1e-12, f"Tr(K_0)={tr}")
    require(abs(hs2 - hs2_exact) < 1e-12, f"HS^2={hs2} vs {hs2_exact}")
    require(hs2_exact < 1.0 / 25.0, "HS^2 < 1/25")
    # Check ||V||_HS^2 finite
    v_hs2, _ = quad(lambda t: t * math.exp(t) * float(airy(t)[1]) ** 2, 0.0, 25.0)
    require(math.isfinite(v_hs2) and v_hs2 < 1.0, f"V HS^2={v_hs2}")
    # Check F_1(0) via Gauss-Legendre quadrature of det(1 - K_0)
    nodes, weights = np.polynomial.legendre.leggauss(120)
    u = 10.0 * (nodes + 1.0)
    sw = np.sqrt(10.0 * weights)
    K0 = airy(u[:, None] + u[None, :])[0] * (sw[:, None] * sw[None, :])
    f1_0 = float(np.linalg.det(np.eye(len(u)) - K0))
    lb = math.exp(-0.2)
    require(f1_0 > lb > 0.8, f"F_1(0)={f1_0}")
    # Also evaluate moments of Y with P(Y <= s) = F_1(2s) via tail integration (for Sec 6.2 remark)
    def f1_2s(s_val):
        hi = 18.0
        half = 0.5 * (hi - s_val)
        uu = s_val + half * (nodes + 1.0)
        sww = np.sqrt(half * weights)
        Km = airy(uu[:, None] + uu[None, :])[0] * (sww[:, None] * sww[None, :])
        return float(np.linalg.det(np.eye(len(uu)) - Km))

    sn, sw_s = np.polynomial.legendre.leggauss(80)
    # Integrate on [-6, 0] (using F(s)) and [0, 6] (using 1 - F(s))
    s_neg = 3.0 * (sn - 1.0)
    w_neg = 3.0 * sw_s
    s_pos = 3.0 * (sn + 1.0)
    w_pos = 3.0 * sw_s
    F_neg = np.array([f1_2s(float(sv)) for sv in s_neg])
    S_pos = np.array([1.0 - f1_2s(float(sv)) for sv in s_pos])
    # E[Y^k] = k * int_0^inf s^{k-1} (1 - F(s)) ds - k * int_{-inf}^0 s^{k-1} F(s) ds
    m1 = float(np.sum(w_pos * S_pos) - np.sum(w_neg * F_neg))
    m2 = float(2.0 * np.sum(w_pos * s_pos * S_pos) - 2.0 * np.sum(w_neg * s_neg * F_neg))
    m3 = float(3.0 * np.sum(w_pos * s_pos**2 * S_pos) - 3.0 * np.sum(w_neg * s_neg**2 * F_neg))
    var_y = m2 - m1 * m1
    skew_y = (m3 - 3.0 * m1 * m2 + 2.0 * m1**3) / (var_y**1.5)
    require(abs(m1 - (-0.60327)) < 1e-4 and abs(var_y - 0.40195) < 1e-4 and abs(skew_y - 0.2935) < 1e-3, "F_1 moments")
    print(
        f"[PASS] 6. Theorem 4: D_k=2*L_k (300 trials), Airy antiderivative, "
        f"Tr=1/6, HS^2={hs2_exact:.8f}<0.04, F_1(0)={f1_0:.6f} > e^(-1/5)={lb:.6f} > 0.8"
    )
    print(
        f"  [INFO] Quadrature of Y ~ F_1(2s): mean={m1:+.5f}, var={var_y:.5f}, "
        f"skew={skew_y:+.4f}, 1-F_1(0)={1.0 - f1_0:.6f}"
    )


def check_mc_illustration():
    """Small fixed-seed multispin Monte Carlo at lambda=1/8, n=100 (non-proof illustration)."""
    n = 100
    lam = 0.125
    sl = math.sqrt(lam)
    mu0 = (1.0 - sl) / (1.0 + sl)
    gam = 8.0 * sl * (1.0 - sl) / (1.0 + sl) ** 3
    scale = (gam * n) ** (1.0 / 3.0)
    rng = np.random.default_rng(90753)
    # 64 parallel chains via Python ints masked to 64 bits; bit 0 = +1 (rate 1/8), bit 1 = -1 (rate 1)
    mask64 = (1 << 64) - 1
    spin = [0] * n

    def run_steps(num_steps):
        sites = rng.integers(0, n, size=num_steps).tolist()
        # Generate full 64-bit random words with bit density 1/8 (little-endian for determinism)
        raw = np.frombuffer(rng.bytes(num_steps * 24), dtype="<u8").reshape(num_steps, 3)
        rws = (raw[:, 0] & raw[:, 1] & raw[:, 2]).tolist()
        for idx, rw in zip(sites, rws):
            first = spin[idx]
            todo = rw | first
            if not todo:
                continue
            spin[idx] = first ^ todo
            j = idx + 1
            while j < n and todo:
                sj = spin[j]
                fl = todo & (first ^ sj)
                if fl:
                    spin[j] = sj ^ fl
                    todo &= mask64 ^ fl
                j += 1

    run_steps(6 * n * n)  # burn-in: 6n time units
    samples = []
    for _ in range(80):
        run_steps(n * n)  # stride: n time units
        for b in range(64):
            n_minus = sum((w >> b) & 1 for w in spin)
            samples.append(n - 2 * n_minus)
    arr = np.array(samples, dtype=float)
    x = (arr - mu0 * n) / scale
    mean_x = float(x.mean())
    var_x = float(x.var())
    skew_x = float(((x - mean_x) ** 3).mean() / (var_x**1.5))
    p_le0 = float((arr <= mu0 * n).mean())
    require(mean_x > 0.2 and p_le0 < 0.35, "MC sign check at n=100")
    print(
        f"[INFO] 7. Non-proof MC illustration (lambda=1/8, n=100, 64 lanes x 80 snapshots = {len(samples)} samples): "
        f"mean_resc={mean_x:+.4f}, var_resc={var_x:.4f}, skew={skew_x:+.4f}, P(M_n<=mu0*n)={p_le0:.4f}"
    )


def main():
    check_constants_and_hj_sign()
    check_burke()
    check_minmax_and_reflection()
    check_section4_identities()
    check_theorem3_and_small_n()
    check_theorem4_and_airy()
    check_mc_illustration()
    print("VERIFIED")


if __name__ == "__main__":
    main()
