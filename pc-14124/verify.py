#!/usr/bin/env python3
"""Standalone exact companion checks for PC-14124 (proof.md).

Uses only the Python standard library (fractions, sys) with exact rational
arithmetic over Q (no floating-point literals or float operations).
This script checks the algebraic, tensor, 2-jet/3-jet differential, exponent,
ADM cylinder-flux, and counterexample identities used in proof.md; it is a
companion consistency check and not a formalization of the analytic PDE or
topological arguments.
"""

from fractions import Fraction
import sys

ZERO = Fraction(0)
ONE = Fraction(1)
TWO = Fraction(2)
HALF = Fraction(1, 2)
QUARTER = Fraction(1, 4)

CHECK_COUNT = 0


def require(cond, msg):
    """Strict boolean guard; avoids assert so -O never strips checks."""
    global CHECK_COUNT
    if type(cond) is not bool:
        raise RuntimeError(f"require expected bool, got {type(cond).__name__}: {msg}")
    if not cond:
        raise RuntimeError(f"check violation: {msg}")
    CHECK_COUNT += 1


def require_eq(lhs, rhs, msg):
    require(lhs == rhs, f"{msg}: {lhs} != {rhs}")


# ---------------------------------------------------------------------------
# Minimal exact sparse multivariate polynomial ring over Q
# ---------------------------------------------------------------------------

def p_const(c):
    c = Fraction(c)
    return {(): c} if c != ZERO else {}


def p_var(name):
    return {((name, 1),): ONE}


def p_add(a, b):
    out = dict(a)
    for m, c in b.items():
        v = out.get(m, ZERO) + c
        if v == ZERO:
            out.pop(m, None)
        else:
            out[m] = v
    return out


def p_sub(a, b):
    out = dict(a)
    for m, c in b.items():
        v = out.get(m, ZERO) - c
        if v == ZERO:
            out.pop(m, None)
        else:
            out[m] = v
    return out


def p_scale(a, s):
    s = Fraction(s)
    if s == ZERO:
        return {}
    return {m: c * s for m, c in a.items()}


def _mul_mono(m1, m2):
    if not m1:
        return m2
    if not m2:
        return m1
    d = dict(m1)
    for k, e in m2:
        d[k] = d.get(k, 0) + e
    return tuple(sorted(d.items()))


def p_mul(a, b):
    if not a or not b:
        return {}
    out = {}
    for m1, c1 in a.items():
        for m2, c2 in b.items():
            m = _mul_mono(m1, m2)
            v = out.get(m, ZERO) + c1 * c2
            if v == ZERO:
                out.pop(m, None)
            else:
                out[m] = v
    return out


def p_pow(a, k):
    res = p_const(1)
    for _ in range(k):
        res = p_mul(res, a)
    return res


def p_sum(items):
    out = {}
    for it in items:
        for m, c in it.items():
            v = out.get(m, ZERO) + c
            if v == ZERO:
                out.pop(m, None)
            else:
                out[m] = v
    return out


def p_diff(a, name):
    out = {}
    for m, c in a.items():
        for idx, (k, e) in enumerate(m):
            if k == name:
                if e == 1:
                    nm = m[:idx] + m[idx + 1:]
                else:
                    nm = m[:idx] + ((k, e - 1),) + m[idx + 1:]
                out[nm] = c * e
                break
    return out


def p_is_zero(a):
    return len(a) == 0


# ---------------------------------------------------------------------------
# Deterministic integer LCG and exact rational matrix helpers
# ---------------------------------------------------------------------------

class DetLCG:
    """Deterministic 64-bit linear congruential generator (no stdlib RNG)."""

    def __init__(self, seed):
        self.state = (int(seed) * 6364136223846793005 + 1442695040888963407) & ((1 << 64) - 1)

    def next_int(self, lo, hi):
        self.state = (self.state * 6364136223846793005 + 1442695040888963407) & ((1 << 64) - 1)
        span = hi - lo + 1
        return lo + ((self.state >> 33) % span)

    def small_frac(self, bound=2, denom=2):
        return Fraction(self.next_int(-bound, bound), denom)


def mat_inv(mat):
    """Exact Gauss-Jordan inverse over Q."""
    d = len(mat)
    aug = [[Fraction(mat[i][j]) for j in range(d)] +
           [ONE if i == j else ZERO for j in range(d)] for i in range(d)]
    for col in range(d):
        piv = -1
        for r in range(col, d):
            if aug[r][col] != ZERO:
                piv = r
                break
        require(piv >= 0, "singular matrix in mat_inv")
        if piv != col:
            aug[col], aug[piv] = aug[piv], aug[col]
        pv = aug[col][col]
        row = aug[col]
        for j in range(col, 2 * d):
            row[j] = row[j] / pv
        for r in range(d):
            if r != col and aug[r][col] != ZERO:
                fac = aug[r][col]
                rr = aug[r]
                for j in range(col, 2 * d):
                    rr[j] = rr[j] - fac * row[j]
    return [aug[i][d:] for i in range(d)]


def mat_mul(a, b):
    r = len(a)
    m = len(b)
    c = len(b[0])
    return [[sum((a[i][k] * b[k][j] for k in range(m)), ZERO) for j in range(c)]
            for i in range(r)]


def mat_eye(d):
    return [[ONE if i == j else ZERO for j in range(d)] for i in range(d)]


def metric_2jet_geom(g, dg, d2g):
    """Given d x d metric 2-jet (g[a][b], dg[c][a][b]=d_c g_ab,
    d2g[c][e][a][b]=d_c d_e g_ab) at a point, return (ginv, dginv, gam, dgam, ric, rscal).
    """
    d = len(g)
    ginv = mat_inv(g)
    dginv = [[[ZERO] * d for _ in range(d)] for _ in range(d)]
    for c in range(d):
        for a in range(d):
            for b in range(d):
                s = ZERO
                for p in range(d):
                    gap = ginv[a][p]
                    if gap == ZERO:
                        continue
                    for q in range(d):
                        s += gap * dg[c][p][q] * ginv[q][b]
                dginv[c][a][b] = -s
    gam = [[[ZERO] * d for _ in range(d)] for _ in range(d)]
    for a in range(d):
        for b in range(d):
            for c in range(b, d):
                s = ZERO
                for m in range(d):
                    gam_m = ginv[a][m]
                    if gam_m != ZERO:
                        s += gam_m * (dg[b][c][m] + dg[c][b][m] - dg[m][b][c])
                val = HALF * s
                gam[a][b][c] = val
                gam[a][c][b] = val
    # dgam[e][a][b][c] = d_e Gamma^a_{bc}
    dgam = [[[[ZERO] * d for _ in range(d)] for _ in range(d)] for _ in range(d)]
    for e in range(d):
        for a in range(d):
            for b in range(d):
                for c in range(b, d):
                    s = ZERO
                    for m in range(d):
                        dgm = dginv[e][a][m]
                        if dgm != ZERO:
                            s += dgm * (dg[b][c][m] + dg[c][b][m] - dg[m][b][c])
                        gm = ginv[a][m]
                        if gm != ZERO:
                            s += gm * (d2g[e][b][c][m] + d2g[e][c][b][m] - d2g[e][m][b][c])
                    val = HALF * s
                    dgam[e][a][b][c] = val
                    dgam[e][a][c][b] = val
    ric = [[ZERO] * d for _ in range(d)]
    for b in range(d):
        for c in range(b, d):
            s = ZERO
            for a in range(d):
                s += dgam[a][a][b][c] - dgam[c][a][a][b]
                for m in range(d):
                    s += gam[a][a][m] * gam[m][b][c] - gam[a][c][m] * gam[m][a][b]
            ric[b][c] = s
            ric[c][b] = s
    rscal = ZERO
    for a in range(d):
        for b in range(d):
            rscal += ginv[a][b] * ric[a][b]
    return ginv, dginv, gam, dgam, ric, rscal


# ---------------------------------------------------------------------------
# Section 1: Exact symbolic polynomial identities (DEC cone, Papapetrou, null dust)
# ---------------------------------------------------------------------------

def check_symbolic_dec_and_null_dust():
    """Exact polynomial identities over Q for Section 3 and Section 4."""
    # (A + s/(2A))^2 - (A^2 + s) = s^2 / (4 A^2), cleared by 4 A^2.
    a_var = p_var("A")
    s_var = p_var("s")
    lhs = p_sub(p_pow(p_add(p_scale(p_pow(a_var, 2), 2), s_var), 2),
                p_mul(p_scale(p_pow(a_var, 2), 4), p_add(p_pow(a_var, 2), s_var)))
    require(p_is_zero(p_sub(lhs, p_pow(s_var, 2))), "sqrt upper bound identity")

    # Lower bound (1 + lam)(1 - lam/2)^2 - 25/32 = (lam + 1/2)(...) for |lam| <= 1/2.
    lam = p_var("lam")
    poly_l = p_mul(p_add(p_const(1), lam), p_pow(p_sub(p_const(1), p_scale(lam, HALF)), 2))
    # Also check 1 - (1+lam)(1-lam/2)^2 = (1/4) lam^2 (3 - lam).
    diff_u = p_sub(p_const(1), poly_l)
    exp_u = p_mul(p_scale(p_pow(lam, 2), QUARTER), p_sub(p_const(3), lam))
    require(p_is_zero(p_sub(diff_u, exp_u)), "eigenvalue DEC identity")
    # At lam in [-1/2, 1/2], 1 - (3/4 + 1/8)*(1/4) = 25/32 > 3/4.
    require_eq(ONE - (Fraction(3, 4) + Fraction(1, 8)) * QUARTER, Fraction(25, 32), "25/32 bound")
    require(Fraction(25, 32) > Fraction(3, 4), "25/32 > 3/4")

    # In a g-orthonormal frame (g = I), verify |J_0|_{g+h}^2 and (g+h)(J_0, W) for n=3,5,6.
    for n in (3, 5, 6):
        j_vec = [p_var(f"J{i}") for i in range(n)]
        w_vec = [p_var(f"W{i}") for i in range(n)]
        h = [[p_var(f"h{min(i, j)}_{max(i, j)}") for j in range(n)] for i in range(n)]
        hj = [p_sum(p_mul(h[i][k], j_vec[k]) for k in range(n)) for i in range(n)]
        j0 = [p_sub(j_vec[i], p_scale(hj[i], HALF)) for i in range(n)]

        def gh_pair(u, v):
            terms = [p_mul(u[i], v[i]) for i in range(n)]
            for i in range(n):
                for k in range(n):
                    terms.append(p_mul(h[i][k], p_mul(u[i], v[k])))
            return p_sum(terms)

        j2 = p_sum(p_mul(j_vec[i], j_vec[i]) for i in range(n))
        hj2 = p_sum(p_mul(hj[i], hj[i]) for i in range(n))
        h_hj_hj = p_sum(p_mul(h[i][k], p_mul(hj[i], hj[k]))
                        for i in range(n) for k in range(n))
        rhs_norm = p_add(p_sub(j2, p_scale(hj2, Fraction(3, 4))), p_scale(h_hj_hj, QUARTER))
        require(p_is_zero(p_sub(gh_pair(j0, j0), rhs_norm)), f"DEC norm identity n={n}")

        jw = p_sum(p_mul(j_vec[i], w_vec[i]) for i in range(n))
        h_jw = p_sum(p_mul(h[i][k], p_mul(j_vec[i], w_vec[k]))
                     for i in range(n) for k in range(n))
        h_hjw = p_sum(p_mul(h[i][k], p_mul(hj[i], w_vec[k]))
                      for i in range(n) for k in range(n))
        rhs_pair = p_scale(p_sub(h_jw, h_hjw), HALF)
        require(p_is_zero(p_sub(p_sub(gh_pair(j0, w_vec), jw), rhs_pair)),
                f"DEC cross-pair identity n={n}")

        # Null-dust Einstein tensor G_{ab} = (mJ / N^2) Y_a Y_b in (n, e_1, ..., e_n) frame:
        # Y = N n + X, Y_0 = -N, Y_i = X_i, |X|^2 = N^2 (so set X_n^2 = N^2 - sum_{a<n} X_a^2),
        # N J_i = -mJ X_i, mu = mJ. Verify N^2 G_{ab} components, trace, and G(Y, .).
        n_var = p_var("N")
        mj = p_var("mJ")
        x_vec = [p_var(f"X{i}") for i in range(n)]
        x2 = p_sum(p_mul(x_vec[i], x_vec[i]) for i in range(n))
        eta_p = p_sub(p_pow(n_var, 2), x2)
        y_cov = [p_scale(n_var, -1)] + x_vec
        y_con = [n_var] + x_vec
        # N^2 * G_{ab} = mJ * Y_a * Y_b
        g_nn = p_mul(mj, p_mul(y_cov[0], y_cov[0]))
        require(p_is_zero(p_sub(g_nn, p_mul(mj, p_pow(n_var, 2)))), f"G_nn n={n}")
        for i in range(n):
            g_ni = p_mul(mj, p_mul(y_cov[0], y_cov[i + 1]))
            # N^2 * J_i = -N * mJ * X_i
            require(p_is_zero(p_sub(g_ni, p_scale(p_mul(n_var, p_mul(mj, x_vec[i])), -1))),
                    f"G_ni n={n} i={i}")
        # Trace of N^2 G is mJ * (-N^2 + |X|^2) = -mJ * eta (vanishes when eta = 0).
        tr_g = p_add(p_scale(g_nn, -1),
                     p_sum(p_mul(mj, p_mul(x_vec[i], x_vec[i])) for i in range(n)))
        require(p_is_zero(p_add(tr_g, p_mul(mj, eta_p))), f"tr(G) = -mJ*eta/N^2 n={n}")
        # Contraction (N^2 G_{ab}) Y^b = -mJ * eta * Y_a (vanishes when eta = 0).
        for a in range(n + 1):
            gy = p_sum(p_mul(mj, p_mul(y_cov[a], p_mul(y_cov[b], y_con[b])))
                       for b in range(n + 1))
            require(p_is_zero(p_add(gy, p_mul(mj, p_mul(eta_p, y_cov[a])))),
                    f"G(Y,.) n={n} a={a}")


def check_symbolic_papapetrou():
    """Exact polynomial verification of g*g^{-1}=I, Q^i, Papapetrou algebraic
    identity, and adapted-frame PSD decomposition for n = 3, 5, 6.
    Done in a g-orthonormal spatial frame (g_ij = delta_ij) with denominators
    cleared by powers of N (so completely polynomial over Q).
    """
    for n in (3, 5, 6):
        d = n + 1
        nv = p_var("N")
        n2 = p_pow(nv, 2)
        n3 = p_pow(nv, 3)
        xv = [p_var(f"X{i}") for i in range(n)]
        de = [p_var(f"e{i}") for i in range(n)]
        x2 = p_sum(p_mul(xv[i], xv[i]) for i in range(n))
        # g_ab
        g = [[{} for _ in range(d)] for _ in range(d)]
        g[0][0] = p_sub(x2, n2)
        for i in range(n):
            g[0][i + 1] = xv[i]
            g[i + 1][0] = xv[i]
            g[i + 1][i + 1] = p_const(1)
        # gi_s = N^2 * g^{ab}
        gi_s = [[{} for _ in range(d)] for _ in range(d)]
        gi_s[0][0] = p_const(-1)
        for i in range(n):
            gi_s[0][i + 1] = xv[i]
            gi_s[i + 1][0] = xv[i]
            for j in range(n):
                gi_s[i + 1][j + 1] = p_sub(n2 if i == j else {}, p_mul(xv[i], xv[j]))
        for a in range(d):
            for b in range(d):
                prod = p_sum(p_mul(g[a][c], gi_s[c][b]) for c in range(d))
                exp = n2 if a == b else {}
                require(p_is_zero(p_sub(prod, exp)), f"ADM g*ginv n={n} ({a},{b})")

        # F_{ab}: F_{0i} = d_i eta, F_{i0} = -d_i eta, F_{ij} antisymmetric
        f_cov = [[{} for _ in range(d)] for _ in range(d)]
        for i in range(n):
            f_cov[0][i + 1] = de[i]
            f_cov[i + 1][0] = p_scale(de[i], -1)
            for j in range(i + 1, n):
                v = p_var(f"F{i}_{j}")
                f_cov[i + 1][j + 1] = v
                f_cov[j + 1][i + 1] = p_scale(v, -1)

        # N^4 * F^{ab} = sum gi_s[a][c] gi_s[b][e] F_{ce}
        # First compute N^2 * F^a_e = sum gi_s[a][c] F_{ce}
        f_mix = [[p_sum(p_mul(gi_s[a][c], f_cov[c][e]) for c in range(d))
                  for e in range(d)] for a in range(d)]
        # Q^i = N F^{i0} => N^3 Q^i = N^4 F^{i0}
        q_s = [p_sum(p_mul(f_mix[i + 1][e], gi_s[0][e]) for e in range(d)) for i in range(n)]
        for i in range(n):
            # Expected: N^3 * (N^{-1} de_i - N^{-1} X_k F_{ki}) = N^2 (de_i - sum_k X_k F_{ki})
            exp_q = p_mul(n2, p_sub(de[i], p_sum(p_mul(xv[k], f_cov[k + 1][i + 1])
                                                 for k in range(n))))
            require(p_is_zero(p_sub(q_s[i], exp_q)), f"Q^i formula n={n} i={i}")

        # B^{ij} = N F^{ij} => N^3 B^{ij} = N^4 F^{ij}
        b_s = [[p_sum(p_mul(f_mix[i + 1][e], gi_s[j + 1][e]) for e in range(d))
                for j in range(n)] for i in range(n)]
        # Check N^3 * (Q . d_eta + (1/2) B^{ij} F_{ij})
        lhs = p_add(
            p_sum(p_mul(q_s[i], de[i]) for i in range(n)),
            p_scale(p_sum(p_mul(b_s[i][j], f_cov[i + 1][j + 1])
                          for i in range(n) for j in range(n)), HALF),
        )
        # Expected: N^2 |d_eta|^2 + (1/2) (N^2 g^{ik})(N^2 g^{jl}) F_{kl} F_{ij}
        # Note N^3 * (N/2) g^{ik} g^{jl} = (1/2) N^4 g^{ik} g^{jl} = (1/2) gi_s[i][k] gi_s[j][l].
        sp_mix = [[p_sum(p_mul(gi_s[i + 1][k + 1], f_cov[k + 1][l + 1]) for k in range(n))
                   for l in range(n)] for i in range(n)]
        quad = p_sum(
            p_mul(p_sum(p_mul(sp_mix[i][l], gi_s[j + 1][l + 1]) for l in range(n)),
                  f_cov[i + 1][j + 1])
            for i in range(n) for j in range(n)
        )
        rhs = p_add(p_mul(n2, p_sum(p_mul(de[i], de[i]) for i in range(n))),
                    p_scale(quad, HALF))
        require(p_is_zero(p_sub(lhs, rhs)), f"Papapetrou algebraic identity n={n}")

        # Adapted frame: X_hat = (0, ..., 0, c), g^{ij} = diag(1, ..., 1, 1 - c^2).
        cv = p_var("c")
        diag = [p_const(1)] * (n - 1) + [p_sub(p_const(1), p_pow(cv, 2))]
        q_ad = p_sum(p_mul(p_mul(diag[i], diag[j]), p_pow(f_cov[i + 1][j + 1], 2))
                     for i in range(n) for j in range(n))
        q_exp = p_add(
            p_sum(p_pow(f_cov[a + 1][b + 1], 2) for a in range(n - 1) for b in range(n - 1)),
            p_scale(p_mul(p_sub(p_const(1), p_pow(cv, 2)),
                          p_sum(p_pow(f_cov[n][a + 1], 2) for a in range(n - 1))), 2),
        )
        require(p_is_zero(p_sub(q_ad, q_exp)), f"Papapetrou PSD decomposition n={n}")
        # Also verify explicit B^{ij} = Xhat^i de^j - Xhat^j de^i + N g^{ik} g^{jl} F_{kl}
        for i in range(n):
            for j in range(n):
                b_exp = p_add(
                    p_mul(n2, p_sub(p_mul(xv[i], de[j]), p_mul(xv[j], de[i]))),
                    p_sum(p_mul(sp_mix[i][l], gi_s[j + 1][l + 1]) for l in range(n)),
                )
                require(p_is_zero(p_sub(b_s[i][j], b_exp)), f"B^ij formula n={n} ({i},{j})")
        # Unused-check guard: verify N^3 = N * N^2
        require(p_is_zero(p_sub(n3, p_mul(nv, n2))), f"N^3 sanity n={n}")


# ---------------------------------------------------------------------------
# Section 2: Exact rational 2-jet checks (Killing dev, adjoint, Papapetrou, LLU)
# ---------------------------------------------------------------------------

def _rand_sym_2jet(rng, n, diag_shift=0):
    t = [[ZERO] * n for _ in range(n)]
    for i in range(n):
        for j in range(i, n):
            v = rng.small_frac(1, 2) if i != j else Fraction(diag_shift) + rng.small_frac(1, 2)
            t[i][j] = v
            t[j][i] = v
    dt = [[[ZERO] * n for _ in range(n)] for _ in range(n)]
    for k in range(n):
        for i in range(n):
            for j in range(i, n):
                v = rng.small_frac(2, 2)
                dt[k][i][j] = v
                dt[k][j][i] = v
    d2t = [[[[ZERO] * n for _ in range(n)] for _ in range(n)] for _ in range(n)]
    for k in range(n):
        for l in range(k, n):
            for i in range(n):
                for j in range(i, n):
                    v = rng.small_frac(2, 2)
                    d2t[k][l][i][j] = v
                    d2t[k][l][j][i] = v
                    d2t[l][k][i][j] = v
                    d2t[l][k][j][i] = v
    return t, dt, d2t


def _rand_vec_2jet(rng, n):
    v = [rng.small_frac(2, 2) for _ in range(n)]
    dv = [[rng.small_frac(2, 2) for _ in range(n)] for _ in range(n)]
    d2v = [[[ZERO] * n for _ in range(n)] for _ in range(n)]
    for k in range(n):
        for l in range(k, n):
            for i in range(n):
                val = rng.small_frac(2, 2)
                d2v[k][l][i] = val
                d2v[l][k][i] = val
    return v, dv, d2v


def _rand_scal_2jet(rng, n, base=0):
    s = Fraction(base) + rng.small_frac(1, 2)
    ds = [rng.small_frac(2, 2) for _ in range(n)]
    d2s = [[ZERO] * n for _ in range(n)]
    for k in range(n):
        for l in range(k, n):
            val = rng.small_frac(2, 2)
            d2s[k][l] = val
            d2s[l][k] = val
    return s, ds, d2s


def _make_spd_metric_2jet(rng, n):
    # Strictly diagonally dominant SPD metric with small integer/half entries;
    # for n >= 7 use sparse off-diagonals to keep exact Fraction denominators small.
    g, dg, d2g = _rand_sym_2jet(rng, n, diag_shift=n + 2)
    if n >= 7:
        for i in range(n):
            for j in range(n):
                if abs(i - j) > 1:
                    g[i][j] = ZERO
            g[i][i] = Fraction(2 + (i % 2))
    # Verify strict diagonal dominance -> SPD.
    for i in range(n):
        off = sum((abs(g[i][j]) for j in range(n) if j != i), ZERO)
        require(g[i][i] > off, f"metric not strictly diag dominant n={n} i={i}")
    return g, dg, d2g


def _compute_adjoint(n, g, ginv, gam, ric, pi_u, dpi_u, f, df, d2f, x_u, dx_u):
    """Return (mu, j_u, j_l, adj_h, adj_w) for (DPhi_{(g,pi)})*(f, X) at the origin."""
    # Covariant derivative of pi^{ij}: cpi[k][i][j] = nabla_k pi^{ij}
    cpi = [[[ZERO] * n for _ in range(n)] for _ in range(n)]
    for k in range(n):
        for i in range(n):
            for j in range(n):
                s = dpi_u[k][i][j]
                for m in range(n):
                    s += gam[i][k][m] * pi_u[m][j] + gam[j][k][m] * pi_u[i][m]
                cpi[k][i][j] = s
    j_u = [sum((cpi[k][i][k] for k in range(n)), ZERO) for i in range(n)]
    j_l = [sum((g[i][k] * j_u[k] for k in range(n)), ZERO) for i in range(n)]
    x_l = [sum((g[i][k] * x_u[k] for k in range(n)), ZERO) for i in range(n)]

    pi_l = [[sum((g[i][a] * g[j][b] * pi_u[a][b] for a in range(n) for b in range(n)), ZERO)
             for j in range(n)] for i in range(n)]
    pi_m = [[sum((g[i][a] * pi_u[a][j] for a in range(n)), ZERO) for j in range(n)]
            for i in range(n)]  # pi_i^j
    tr_pi = sum((pi_m[i][i] for i in range(n)), ZERO)
    pi_sq = sum((pi_l[i][j] * pi_u[i][j] for i in range(n) for j in range(n)), ZERO)
    rscal = sum((ginv[i][j] * ric[i][j] for i in range(n) for j in range(n)), ZERO)
    inv_nm1 = Fraction(1, n - 1)
    mu = HALF * (rscal + inv_nm1 * tr_pi * tr_pi - pi_sq)

    # Hessian and Laplacian of f
    hess_f = [[d2f[i][j] - sum((gam[m][i][j] * df[m] for m in range(n)), ZERO)
               for j in range(n)] for i in range(n)]
    lap_f = sum((ginv[i][j] * hess_f[i][j] for i in range(n) for j in range(n)), ZERO)

    # Covariant derivative of X^i: cx_u[k][i] = nabla_k X^i
    cx_u = [[dx_u[k][i] + sum((gam[i][k][m] * x_u[m] for m in range(n)), ZERO)
             for i in range(n)] for k in range(n)]
    cx_l = [[sum((g[i][m] * cx_u[k][m] for m in range(n)), ZERO)
             for i in range(n)] for k in range(n)]  # cx_l[k][i] = nabla_k X_i
    div_x = sum((cx_u[k][k] for k in range(n)), ZERO)

    # (L_X pi)^{ij} = X^k nabla_k pi^{ij} - pi^{kj} nabla_k X^i - pi^{ik} nabla_k X^j
    lx_pi_u = [[sum((x_u[k] * cpi[k][i][j] - pi_u[k][j] * cx_u[k][i] - pi_u[i][k] * cx_u[k][j]
                     for k in range(n)), ZERO) for j in range(n)] for i in range(n)]
    lx_pi_l = [[sum((g[i][a] * g[j][b] * lx_pi_u[a][b] for a in range(n) for b in range(n)), ZERO)
                for j in range(n)] for i in range(n)]
    x_pi = sum((cx_l[m][k] * pi_u[k][m] for k in range(n) for m in range(n)), ZERO)
    xj = sum((x_l[k] * j_u[k] for k in range(n)), ZERO)

    adj_h = [[ZERO] * n for _ in range(n)]
    adj_w = [[ZERO] * n for _ in range(n)]
    for i in range(n):
        for j in range(n):
            lstar = -lap_f * g[i][j] + hess_f[i][j] - f * ric[i][j]
            pi2_ij = sum((pi_l[i][k] * pi_m[j][k] for k in range(n)), ZERO)
            x_odot_j = HALF * (x_l[i] * j_l[j] + x_l[j] * j_l[i])
            adj_h[i][j] = (
                lstar
                + (TWO * inv_nm1 * tr_pi * pi_l[i][j] - TWO * pi2_ij) * f
                + HALF * (lx_pi_l[i][j] + div_x * pi_l[i][j] - x_pi * g[i][j] - xj * g[i][j])
                - HALF * x_odot_j
            )
            lx_g_u = sum((ginv[i][a] * cx_u[a][j] + ginv[j][a] * cx_u[a][i]
                          for a in range(n)), ZERO)
            adj_w[i][j] = -HALF * lx_g_u + (TWO * inv_nm1 * tr_pi * ginv[i][j] - TWO * pi_u[i][j]) * f
    return mu, j_u, j_l, adj_h, adj_w


def check_killing_dev_and_papapetrou_2jet():
    """Exact rational 2-jet checks of Killing development & Papapetrou for n=3,5,6,7,8."""
    for n in (3, 5, 6, 7, 8):
        rng = DetLCG(1000 + n)
        g, dg, d2g = _make_spd_metric_2jet(rng, n)
        f, df, d2f = _rand_scal_2jet(rng, n, base=2)
        require(f > ZERO, f"f > 0 n={n}")
        x_u, dx_u, d2x_u = _rand_vec_2jet(rng, n)
        _, dpsi, d2psi = _rand_scal_2jet(rng, n, base=0)

        # N = 2 f
        nv = TWO * f
        dn = [TWO * df[k] for k in range(n)]
        d2n = [[TWO * d2f[k][l] for l in range(n)] for k in range(n)]

        # X_i = g_{ij} X^j and its 1st, 2nd derivatives
        x_l = [sum((g[i][j] * x_u[j] for j in range(n)), ZERO) for i in range(n)]
        dx_l = [[sum((dg[k][i][j] * x_u[j] + g[i][j] * dx_u[k][j] for j in range(n)), ZERO)
                 for i in range(n)] for k in range(n)]
        d2x_l = [[[sum((d2g[k][l][i][j] * x_u[j] + dg[k][i][j] * dx_u[l][j]
                        + dg[l][i][j] * dx_u[k][j] + g[i][j] * d2x_u[k][l][j]
                        for j in range(n)), ZERO)
                   for i in range(n)] for l in range(n)] for k in range(n)]

        # eta = N^2 - X_i X^i and its 1st, 2nd derivatives
        eta = nv * nv - sum((x_l[i] * x_u[i] for i in range(n)), ZERO)
        deta = [TWO * nv * dn[k] - sum((dx_l[k][i] * x_u[i] + x_l[i] * dx_u[k][i]
                                        for i in range(n)), ZERO) for k in range(n)]
        d2eta = [[TWO * (dn[k] * dn[l] + nv * d2n[k][l])
                  - sum((d2x_l[k][l][i] * x_u[i] + dx_l[k][i] * dx_u[l][i]
                         + dx_l[l][i] * dx_u[k][i] + x_l[i] * d2x_u[k][l][i]
                         for i in range(n)), ZERO)
                  for l in range(n)] for k in range(n)]

        # Spacetime metric G_{ab} (index 0 = t, 1..n = x^i), independent of t.
        d = n + 1
        G = [[ZERO] * d for _ in range(d)]
        dG = [[[ZERO] * d for _ in range(d)] for _ in range(d)]
        d2G = [[[[ZERO] * d for _ in range(d)] for _ in range(d)] for _ in range(d)]
        G[0][0] = -eta
        for i in range(n):
            G[0][i + 1] = G[i + 1][0] = x_l[i]
            for j in range(n):
                G[i + 1][j + 1] = g[i][j]
        for k in range(n):
            dG[k + 1][0][0] = -deta[k]
            for i in range(n):
                dG[k + 1][0][i + 1] = dG[k + 1][i + 1][0] = dx_l[k][i]
                for j in range(n):
                    dG[k + 1][i + 1][j + 1] = dg[k][i][j]
            for l in range(n):
                d2G[k + 1][l + 1][0][0] = -d2eta[k][l]
                for i in range(n):
                    d2G[k + 1][l + 1][0][i + 1] = d2G[k + 1][l + 1][i + 1][0] = d2x_l[k][l][i]
                    for j in range(n):
                        d2G[k + 1][l + 1][i + 1][j + 1] = d2g[k][l][i][j]

        ginv, dginv, gam, _, ric, _ = metric_2jet_geom(g, dg, d2g)
        Ginv, dGinv, Ggam, _, Gric, Grscal = metric_2jet_geom(G, dG, d2G)
        Ein = [[Gric[a][b] - HALF * Grscal * G[a][b] for b in range(d)] for a in range(d)]

        # K_{ij} = -(1/(2N)) (L_X g)_{ij}, with (L_X g)_{ij} = X^m d_m g_ij + g_mj d_i X^m + g_im d_j X^m
        lxg = [[sum((x_u[m] * dg[m][i][j] + g[m][j] * dx_u[i][m] + g[i][m] * dx_u[j][m]
                     for m in range(n)), ZERO) for j in range(n)] for i in range(n)]
        dlxg = [[[sum((dx_u[k][m] * dg[m][i][j] + x_u[m] * d2g[k][m][i][j]
                       + dg[k][m][j] * dx_u[i][m] + g[m][j] * d2x_u[k][i][m]
                       + dg[k][i][m] * dx_u[j][m] + g[i][m] * d2x_u[k][j][m]
                       for m in range(n)), ZERO)
                  for j in range(n)] for i in range(n)] for k in range(n)]
        inv2n = ONE / (TWO * nv)
        K = [[-inv2n * lxg[i][j] for j in range(n)] for i in range(n)]
        dK = [[[-inv2n * dlxg[k][i][j] + (dn[k] / (TWO * nv * nv)) * lxg[i][j]
                for j in range(n)] for i in range(n)] for k in range(n)]

        # Geometric second fundamental form: n_vec = N^{-1}(d_t - X), K_geom = G(nabla_i n, d_j)
        nvec = [ONE / nv] + [-x_u[i] / nv for i in range(n)]
        for i in range(n):
            dn_i = [-dn[i] / (nv * nv)] + [-dx_u[i][m] / nv + x_u[m] * dn[i] / (nv * nv)
                                           for m in range(n)]
            cov_n = [dn_i[a] + sum((Ggam[a][i + 1][b] * nvec[b] for b in range(d)), ZERO)
                     for a in range(d)]
            for j in range(n):
                k_geom = sum((G[a][j + 1] * cov_n[a] for a in range(d)), ZERO)
                require_eq(K[i][j], k_geom, f"K == K_geom n={n} ({i},{j})")

        # pi^{ij} and d_k pi^{ij}
        trK = sum((ginv[a][b] * K[a][b] for a in range(n) for b in range(n)), ZERO)
        dtrK = [sum((dginv[k][a][b] * K[a][b] + ginv[a][b] * dK[k][a][b]
                     for a in range(n) for b in range(n)), ZERO) for k in range(n)]
        pi_u = [[sum((ginv[i][a] * ginv[j][b] * K[a][b] for a in range(n) for b in range(n)), ZERO)
                 - trK * ginv[i][j] for j in range(n)] for i in range(n)]
        dpi_u = [[[sum(((dginv[k][i][a] * ginv[j][b] + ginv[i][a] * dginv[k][j][b]) * K[a][b]
                        + ginv[i][a] * ginv[j][b] * dK[k][a][b]
                        for a in range(n) for b in range(n)), ZERO)
                   - dtrK[k] * ginv[i][j] - trK * dginv[k][i][j]
                   for j in range(n)] for i in range(n)] for k in range(n)]

        mu, j_u, j_l, adj_h, adj_w = _compute_adjoint(
            n, g, ginv, gam, ric, pi_u, dpi_u, f, df, d2f, x_u, dx_u
        )
        # Gauss-Codazzi: G(n, n) = mu, G(n, d_i) = J_i, adj_w = 0, adj_h identity
        g_nn = sum((Ein[a][b] * nvec[a] * nvec[b] for a in range(d) for b in range(d)), ZERO)
        require_eq(g_nn, mu, f"G(n,n) == mu n={n}")
        xj = sum((x_l[i] * j_u[i] for i in range(n)), ZERO)
        for i in range(n):
            g_ni = sum((Ein[a][i + 1] * nvec[a] for a in range(d)), ZERO)
            require_eq(g_ni, j_l[i], f"G(n,d_i) == J_i n={n} i={i}")
            for j in range(n):
                require_eq(adj_w[i][j], ZERO, f"adj_w == 0 n={n} ({i},{j})")
                x_odot_j = HALF * (x_l[i] * j_l[j] + x_l[j] * j_l[i])
                exp_adj = -f * Ein[i + 1][j + 1] - (f * mu + HALF * xj) * g[i][j] - HALF * x_odot_j
                require_eq(adj_h[i][j], exp_adj, f"adj_h vs G_ij n={n} ({i},{j})")

        # Papapetrou: F_{ab} = d_a G_{b0} - d_b G_{a0}, nabla_a F^{ab} = -2 Ric^b_0
        Fc = [[dG[a][b][0] - dG[b][a][0] for b in range(d)] for a in range(d)]
        dFc = [[[d2G[c][a][b][0] - d2G[c][b][a][0] for b in range(d)]
                for a in range(d)] for c in range(d)]
        Fu = [[sum((Ginv[a][p] * Ginv[b][q] * Fc[p][q] for p in range(d) for q in range(d)), ZERO)
               for b in range(d)] for a in range(d)]
        dFu = [[[ZERO] * d for _ in range(d)] for _ in range(d)]
        for c in range(1, d):
            for a in range(d):
                for b in range(d):
                    s = ZERO
                    for p in range(d):
                        for q in range(d):
                            s += ((dGinv[c][a][p] * Ginv[b][q] + Ginv[a][p] * dGinv[c][b][q]) * Fc[p][q]
                                  + Ginv[a][p] * Ginv[b][q] * dFc[c][p][q])
                    dFu[c][a][b] = s
        Gtr = [sum((Ggam[a][a][m] for a in range(d)), ZERO) for m in range(d)]
        divF = [sum((dFu[a][a][b] + Gtr[a] * Fu[a][b] for a in range(d)), ZERO) for b in range(d)]
        ric0_up = [sum((Ginv[b][c] * Gric[c][0] for c in range(d)), ZERO) for b in range(d)]
        for b in range(d):
            require_eq(divF[b], -TWO * ric0_up[b], f"divF == -2 Ric^b_0 n={n} b={b}")

        # Q^i = N F^{i0}, B^{ij} = N F^{ij}, S^i = eta Q^i + B^{ij}(X_j - d_j psi)
        gtr = [sum((gam[a][a][m] for a in range(n)), ZERO) for m in range(n)]
        Q = [nv * Fu[i + 1][0] for i in range(n)]
        dQ = [[dn[k] * Fu[i + 1][0] + nv * dFu[k + 1][i + 1][0] for i in range(n)] for k in range(n)]
        divQ = sum((dQ[i][i] + gtr[i] * Q[i] for i in range(n)), ZERO)
        require_eq(divQ, nv * divF[0], f"divQ == N divF^0 n={n}")
        B = [[nv * Fu[i + 1][j + 1] for j in range(n)] for i in range(n)]
        dB = [[[dn[k] * Fu[i + 1][j + 1] + nv * dFu[k + 1][i + 1][j + 1]
                for j in range(n)] for i in range(n)] for k in range(n)]
        divB = [sum((dB[i][i][j] + gtr[i] * B[i][j] for i in range(n)), ZERO) for j in range(n)]
        for j in range(n):
            require_eq(divB[j], nv * divF[j + 1], f"divB == N divF^j n={n} j={j}")

        al = [x_l[j] - dpsi[j] for j in range(n)]
        dal = [[dx_l[k][j] - d2psi[k][j] for j in range(n)] for k in range(n)]
        S = [eta * Q[i] + sum((B[i][j] * al[j] for j in range(n)), ZERO) for i in range(n)]
        divS = sum((deta[i] * Q[i] + eta * dQ[i][i]
                    + sum((dB[i][i][j] * al[j] + B[i][j] * dal[i][j] for j in range(n)), ZERO)
                    + gtr[i] * S[i] for i in range(n)), ZERO)
        deta_sq = sum((ginv[i][j] * deta[i] * deta[j] for i in range(n) for j in range(n)), ZERO)
        f_quad = sum((Ginv[i + 1][k + 1] * Ginv[j + 1][l + 1] * Fc[k + 1][l + 1] * Fc[i + 1][j + 1]
                      for i in range(n) for j in range(n) for k in range(n) for l in range(n)), ZERO)
        pos = deta_sq / nv + HALF * nv * f_quad
        ric_term = -TWO * nv * (eta * ric0_up[0] + sum((ric0_up[j + 1] * al[j] for j in range(n)), ZERO))
        require_eq(divS, pos + ric_term, f"divS identity n={n}")


def check_formal_adjoint_and_llu_2jet():
    """Exact 2-jet check of the formal L^2(dmu_g) adjoint divergence identity
    DPhi_{(g,pi)}(h,w).(f,X) - (h,w).(DPhi_{(g,pi)})*(f,X) = div_g P,
    and of the flat-background conformal constraint formulas [LLU22, (2.9)].
    """
    for n in (3, 5, 6, 7, 8):
        rng = DetLCG(2000 + n)
        g, dg, d2g = _make_spd_metric_2jet(rng, n)
        pi_u, dpi_u, _ = _rand_sym_2jet(rng, n, diag_shift=0)
        h, dh, d2h = _rand_sym_2jet(rng, n, diag_shift=0)
        w, dw, _ = _rand_sym_2jet(rng, n, diag_shift=0)
        f, df, d2f = _rand_scal_2jet(rng, n, base=1)
        x_u, dx_u, _ = _rand_vec_2jet(rng, n)

        ginv, dginv, gam, dgam, ric, _ = metric_2jet_geom(g, dg, d2g)
        _, j_u, _, adj_h, adj_w = _compute_adjoint(
            n, g, ginv, gam, ric, pi_u, dpi_u, f, df, d2f, x_u, dx_u
        )
        # Covariant 1st and 2nd derivatives of h_{ij}: ch[k][i][j] = h_{ij;k}
        ch = [[[dh[k][i][j] - sum((gam[m][k][i] * h[m][j] + gam[m][k][j] * h[i][m]
                                   for m in range(n)), ZERO)
                for j in range(n)] for i in range(n)] for k in range(n)]
        # dch[l][k][i][j] = d_l (h_{ij;k})
        dch = [[[[d2h[l][k][i][j]
                  - sum((dgam[l][m][k][i] * h[m][j] + gam[m][k][i] * dh[l][m][j]
                         + dgam[l][m][k][j] * h[i][m] + gam[m][k][j] * dh[l][i][m]
                         for m in range(n)), ZERO)
                  for j in range(n)] for i in range(n)] for k in range(n)] for l in range(n)]
        # c2h[l][k][i][j] = h_{ij;kl} = nabla_l (nabla_k h_{ij})
        c2h = [[[[dch[l][k][i][j]
                  - sum((gam[m][l][k] * ch[m][i][j] + gam[m][l][i] * ch[k][m][j]
                         + gam[m][l][j] * ch[k][i][m] for m in range(n)), ZERO)
                  for j in range(n)] for i in range(n)] for k in range(n)] for l in range(n)]

        # Also check R(g + eps h) first variation agrees with L_g h, and build DPhi(h, w).
        tr_h = sum((ginv[i][j] * h[i][j] for i in range(n) for j in range(n)), ZERO)
        dtr_h = [sum((ginv[i][j] * ch[k][i][j] for i in range(n) for j in range(n)), ZERO)
                 for k in range(n)]
        lap_tr_h = sum((ginv[k][l] * ginv[i][j] * c2h[l][k][i][j]
                        for k in range(n) for l in range(n)
                        for i in range(n) for j in range(n)), ZERO)
        divdiv_h = sum((ginv[i][k] * ginv[j][l] * c2h[l][k][i][j]
                        for k in range(n) for l in range(n)
                        for i in range(n) for j in range(n)), ZERO)
        h_u = [[sum((ginv[i][a] * ginv[j][b] * h[a][b] for a in range(n) for b in range(n)), ZERO)
                for j in range(n)] for i in range(n)]
        h_ric = sum((h_u[i][j] * ric[i][j] for i in range(n) for j in range(n)), ZERO)
        lg_h = -lap_tr_h + divdiv_h - h_ric

        # Check coordinate formula for R_g second-derivative part at g:
        # R_g = g^{ij} g^{kl}(d_i d_k g_{jl} - d_i d_j g_{kl}) + (dg)^2 (tested when dg=0 below).
        pi_m = [[sum((g[i][a] * pi_u[a][j] for a in range(n)), ZERO) for j in range(n)]
                for i in range(n)]
        pi_l = [[sum((g[i][a] * g[j][b] * pi_u[a][b] for a in range(n) for b in range(n)), ZERO)
                 for j in range(n)] for i in range(n)]
        tr_pi = sum((pi_m[i][i] for i in range(n)), ZERO)
        tr_w = sum((g[i][j] * w[i][j] for i in range(n) for j in range(n)), ZERO)
        h_pi = sum((h[i][j] * pi_u[i][j] for i in range(n) for j in range(n)), ZERO)
        h_pi2 = sum((h[i][j] * pi_m[l][i] * pi_u[j][l]
                     for i in range(n) for j in range(n) for l in range(n)), ZERO)
        pi_w = sum((pi_l[j][k] * w[j][k] for j in range(n) for k in range(n)), ZERO)
        dphi_0 = lg_h - TWO * h_pi2 - TWO * pi_w + Fraction(2, n - 1) * tr_pi * (h_pi + tr_w)

        div_w = [sum((dw[j][i][j] + sum((gam[i][j][m] * w[m][j] + gam[j][j][m] * w[i][m]
                                         for m in range(n)), ZERO)
                      for j in range(n)), ZERO) for i in range(n)]
        dphi_1 = [ZERO] * n
        for i in range(n):
            t1 = -HALF * sum((pi_u[j][k] * ch[l][j][k] * ginv[l][i]
                              for j in range(n) for k in range(n) for l in range(n)), ZERO)
            t2 = sum((pi_u[j][k] * ginv[i][a] * ch[k][a][j]
                      for j in range(n) for k in range(n) for a in range(n)), ZERO)
            t3 = HALF * sum((pi_u[i][j] * dtr_h[j] for j in range(n)), ZERO)
            t4 = HALF * sum((ginv[i][j] * h[j][k] * j_u[k]
                             for j in range(n) for k in range(n)), ZERO)
            dphi_1[i] = div_w[i] + t1 + t2 + t3 + t4

        x_l = [sum((g[i][m] * x_u[m] for m in range(n)), ZERO) for i in range(n)]
        dx_l = [[sum((dg[k][i][m] * x_u[m] + g[i][m] * dx_u[k][m] for m in range(n)), ZERO)
                 for i in range(n)] for k in range(n)]
        w_l = [[sum((g[i][a] * g[j][b] * w[a][b] for a in range(n) for b in range(n)), ZERO)
                for j in range(n)] for i in range(n)]
        lhs = (f * dphi_0 + sum((x_l[i] * dphi_1[i] for i in range(n)), ZERO)
               - sum((h_u[i][j] * adj_h[i][j] + w_l[i][j] * adj_w[i][j]
                      for i in range(n) for j in range(n)), ZERO))

        # Compute div_g P = sum_k (d_k P^k + Gamma^m_{mk} P^k) directly from 1-jet of P^k.
        # U^k = g^{ja} g^{kb} h_{ab;j} - g^{kb} g^{ij} h_{ij;b}
        gtr = [sum((gam[m][m][k] for m in range(n)), ZERO) for k in range(n)]
        # Build P^k and d_k P^k term by term using 1-jets (val, d_k val).
        div_p = ZERO
        for k in range(n):
            u_k = ZERO
            du_k = ZERO
            for a in range(n):
                for b in range(n):
                    for j in range(n):
                        c1 = ginv[j][a] * ginv[k][b] - ginv[k][j] * ginv[a][b]
                        dc1 = (dginv[k][j][a] * ginv[k][b] + ginv[j][a] * dginv[k][k][b]
                               - dginv[k][k][j] * ginv[a][b] - ginv[k][j] * dginv[k][a][b])
                        u_k += c1 * ch[j][a][b]
                        du_k += dc1 * ch[j][a][b] + c1 * dch[k][j][a][b]
            # -f_{,j} h^{jk} + f^{,k} tr_h
            fh_k = ZERO
            dfh_k = ZERO
            for j in range(n):
                for a in range(n):
                    for b in range(n):
                        c2 = ginv[k][j] * ginv[a][b] - ginv[j][a] * ginv[k][b]
                        dc2 = (dginv[k][k][j] * ginv[a][b] + ginv[k][j] * dginv[k][a][b]
                               - dginv[k][j][a] * ginv[k][b] - ginv[j][a] * dginv[k][k][b])
                        fh_k += df[j] * c2 * h[a][b]
                        dfh_k += (d2f[k][j] * c2 * h[a][b] + df[j] * dc2 * h[a][b]
                                  + df[j] * c2 * dh[k][a][b])
            # X_i w^{ik}
            xw_k = sum((x_l[i] * w[i][k] for i in range(n)), ZERO)
            dxw_k = sum((dx_l[k][i] * w[i][k] + x_l[i] * dw[k][i][k] for i in range(n)), ZERO)
            # -(1/2) X^k (pi^{ij} h_{ij}) + X^i pi^{jk} h_{ij} + (1/2) X_i pi^{ik} tr_h
            dh_pi = sum((dpi_u[k][i][j] * h[i][j] + pi_u[i][j] * dh[k][i][j]
                         for i in range(n) for j in range(n)), ZERO)
            d_trh = sum((dginv[k][i][j] * h[i][j] + ginv[i][j] * dh[k][i][j]
                         for i in range(n) for j in range(n)), ZERO)
            xp1 = -HALF * x_u[k] * h_pi
            dxp1 = -HALF * (dx_u[k][k] * h_pi + x_u[k] * dh_pi)
            xp2 = sum((x_u[i] * pi_u[j][k] * h[i][j] for i in range(n) for j in range(n)), ZERO)
            dxp2 = sum((dx_u[k][i] * pi_u[j][k] * h[i][j]
                        + x_u[i] * dpi_u[k][j][k] * h[i][j]
                        + x_u[i] * pi_u[j][k] * dh[k][i][j]
                        for i in range(n) for j in range(n)), ZERO)
            xpi_k = sum((x_l[i] * pi_u[i][k] for i in range(n)), ZERO)
            dxpi_k = sum((dx_l[k][i] * pi_u[i][k] + x_l[i] * dpi_u[k][i][k]
                          for i in range(n)), ZERO)
            xp3 = HALF * xpi_k * tr_h
            dxp3 = HALF * (dxpi_k * tr_h + xpi_k * d_trh)

            pk = f * u_k + fh_k + xw_k + xp1 + xp2 + xp3
            dpk = df[k] * u_k + f * du_k + dfh_k + dxw_k + dxp1 + dxp2 + dxp3
            div_p += dpk + gtr[k] * pk
        require_eq(lhs, div_p, f"formal adjoint divergence identity n={n}")

        # Flat-background LLU22 (2.9) check at u = u0^{n-2} (u0 = 2) so u^s = 16, u^{-3s/2} = 1/64.
        s_exp = Fraction(4, n - 2)
        u0 = Fraction(2)
        u_val = u0 ** (n - 2)
        us = u0 ** 4           # u^s
        u_m3s2 = ONE / (u0 ** 6)  # u^{-3s/2}
        _, du, d2u = _rand_scal_2jet(rng, n, base=0)
        _, dy, d2y = _rand_vec_2jet(rng, n)
        # d_k (u^s) = s u^s (du_k / u), d_k d_l (u^s) = s u^s [d2u/u + (s-1) du_k du_l / u^2]
        dus = [s_exp * us * du[k] / u_val for k in range(n)]
        d2us = [[s_exp * us * (d2u[k][l] / u_val
                               + (s_exp - ONE) * du[k] * du[l] / (u_val * u_val))
                 for l in range(n)] for k in range(n)]
        tg = [[us if i == j else ZERO for j in range(n)] for i in range(n)]
        dtg = [[[dus[k] if i == j else ZERO for j in range(n)] for i in range(n)]
               for k in range(n)]
        d2tg = [[[[d2us[k][l] if i == j else ZERO for j in range(n)] for i in range(n)]
                 for l in range(n)] for k in range(n)]
        _, _, tgam, _, _, trscal = metric_2jet_geom(tg, dtg, d2tg)
        div_y = sum((dy[k][k] for k in range(n)), ZERO)
        ddiv_y = [sum((d2y[m][k][k] for k in range(n)), ZERO) for m in range(n)]
        ly = [[dy[i][j] + dy[j][i] - (div_y if i == j else ZERO) for j in range(n)]
              for i in range(n)]
        dly = [[[d2y[m][i][j] + d2y[m][j][i] - (ddiv_y[m] if i == j else ZERO)
                 for j in range(n)] for i in range(n)] for m in range(n)]
        tpi = [[u_m3s2 * ly[i][j] for j in range(n)] for i in range(n)]
        dtpi = [[[u_m3s2 * (dly[m][i][j] - Fraction(3, 2) * s_exp * (du[m] / u_val) * ly[i][j])
                  for j in range(n)] for i in range(n)] for m in range(n)]
        tr_tpi = sum((us * tpi[i][i] for i in range(n)), ZERO)
        tpi_sq = sum((us * us * tpi[i][j] * tpi[i][j] for i in range(n) for j in range(n)), ZERO)
        two_mu = trscal + Fraction(1, n - 1) * tr_tpi * tr_tpi - tpi_sq
        lap_u = sum((d2u[k][k] for k in range(n)), ZERO)
        tr_ly = sum((ly[i][i] for i in range(n)), ZERO)
        ly_sq = sum((ly[i][j] * ly[i][j] for i in range(n) for j in range(n)), ZERO)
        exp_two_mu = (-(n - 1) * s_exp * lap_u / (us * u_val)
                      + (Fraction(1, n - 1) * tr_ly * tr_ly - ly_sq) / us)
        require_eq(two_mu, exp_two_mu, f"LLU22 2mu flat n={n}")
        for i in range(n):
            tj_i = sum((dtpi[j][i][j] + sum((tgam[i][j][m] * tpi[m][j]
                                             + tgam[j][j][m] * tpi[i][m]
                                             for m in range(n)), ZERO)
                        for j in range(n)), ZERO)
            lap_yi = sum((d2y[k][k][i] for k in range(n)), ZERO)
            exp_ji = u_m3s2 * (
                lap_yi
                + HALF * s_exp * (n - 1) * sum((ly[i][j] * du[j] for j in range(n)), ZERO) / u_val
                - HALF * s_exp * tr_ly * du[i] / u_val
            )
            require_eq(tj_i, exp_ji, f"LLU22 J^i flat n={n} i={i}")

        # Also check R_g second-derivative principal-part formula (with dg = 0).
        z_dg = [[[ZERO] * n for _ in range(n)] for _ in range(n)]
        _, _, _, _, _, r_pp = metric_2jet_geom(g, z_dg, d2g)
        exp_pp = sum((ginv[i][j] * ginv[k][l] * (d2g[i][k][j][l] - d2g[i][j][k][l])
                      for i in range(n) for j in range(n)
                      for k in range(n) for l in range(n)), ZERO)
        require_eq(r_pp, exp_pp, f"R_g principal part n={n}")


# ---------------------------------------------------------------------------
# Section 3: Exact 2-jet/3-jet checks for Sections 5 and 6 (foliation & pp-wave)
# ---------------------------------------------------------------------------

def _rand_scal_3jet(rng, n):
    """Return (v, d1, d2, d3) of a polynomial of degree <= 3 at the origin."""
    v = rng.small_frac(2, 2)
    d1 = [rng.small_frac(2, 2) for _ in range(n)]
    d2 = [[ZERO] * n for _ in range(n)]
    for i in range(n):
        for j in range(i, n):
            val = rng.small_frac(2, 2)
            d2[i][j] = d2[j][i] = val
    d3 = [[[ZERO] * n for _ in range(n)] for _ in range(n)]
    for i in range(n):
        for j in range(i, n):
            for k in range(j, n):
                val = rng.small_frac(2, 2)
                for a, b, c in ((i, j, k), (i, k, j), (j, i, k), (j, k, i), (k, i, j), (k, j, i)):
                    d3[a][b][c] = val
    return v, d1, d2, d3


def _foliation_metric_2jet(n, nv, dn, d2n, y, dy, d2y):
    """Build 2-jet of g = (N^{-2} + |Y|^2) du^2 + 2 Y_a du dy_a + sum dy_a^2
    in coordinates (y_0, ..., y_{n-2}, u = index n-1).
    """
    m = n - 1
    u = m
    # S = N^{-2}: dS = -2 N^{-3} dN, d2S = -2 N^{-3} d2N + 6 N^{-4} dN dN
    n2, n3, n4 = nv * nv, nv ** 3, nv ** 4
    s0 = ONE / n2
    ds = [-TWO * dn[k] / n3 for k in range(n)]
    d2s = [[-TWO * d2n[k][l] / n3 + Fraction(6) * dn[k] * dn[l] / n4
            for l in range(n)] for k in range(n)]
    guu = s0 + sum((y[a] * y[a] for a in range(m)), ZERO)
    dguu = [ds[k] + TWO * sum((y[a] * dy[k][a] for a in range(m)), ZERO) for k in range(n)]
    d2guu = [[d2s[k][l] + TWO * sum((dy[k][a] * dy[l][a] + y[a] * d2y[k][l][a]
                                     for a in range(m)), ZERO)
              for l in range(n)] for k in range(n)]
    g = [[ZERO] * n for _ in range(n)]
    dg = [[[ZERO] * n for _ in range(n)] for _ in range(n)]
    d2g = [[[[ZERO] * n for _ in range(n)] for _ in range(n)] for _ in range(n)]
    for a in range(m):
        g[a][a] = ONE
        g[u][a] = g[a][u] = y[a]
    g[u][u] = guu
    for k in range(n):
        dg[k][u][u] = dguu[k]
        for a in range(m):
            dg[k][u][a] = dg[k][a][u] = dy[k][a]
        for l in range(n):
            d2g[k][l][u][u] = d2guu[k][l]
            for a in range(m):
                d2g[k][l][u][a] = d2g[k][l][a][u] = d2y[k][l][a]
    return g, dg, d2g


def _foliation_K_and_A(n, nv, dn, g, dg, d2g):
    """For X^flat = du (so X_i = delta_{i, u}), nabla_i X_j = -Gamma^u_{ij},
    hence K_{ij} = -N^{-1} nabla_i X_j = N^{-1} Gamma^u_{ij}.
    Compute ginv, gam, rscal, K, cK, A_{ijk} = nabla_i K_{jk} - nabla_j K_{ik}, mu, J_l.
    """
    u = n - 1
    ginv, _, gam, dgam, _, rscal = metric_2jet_geom(g, dg, d2g)
    K = [[gam[u][i][j] / nv for j in range(n)] for i in range(n)]
    dK = [[[dgam[k][u][i][j] / nv - (dn[k] / (nv * nv)) * gam[u][i][j]
            for j in range(n)] for i in range(n)] for k in range(n)]
    cK = [[[dK[k][i][j] - sum((gam[p][k][i] * K[p][j] + gam[p][k][j] * K[i][p]
                               for p in range(n)), ZERO)
            for j in range(n)] for i in range(n)] for k in range(n)]
    A = [[[cK[i][j][k] - cK[j][i][k] for k in range(n)]
          for j in range(n)] for i in range(n)]
    trK = sum((ginv[i][j] * K[i][j] for i in range(n) for j in range(n)), ZERO)
    K_sq = sum((ginv[i][a] * ginv[j][b] * K[i][j] * K[a][b]
                for i in range(n) for j in range(n)
                for a in range(n) for b in range(n)), ZERO)
    mu = HALF * (rscal + trK * trK - K_sq)
    # J_i = g^{jk} (nabla_j K_{ik} - nabla_i K_{jk}) = g^{jk} A_{jik}
    j_l = [sum((ginv[j][k] * A[j][i][k] for j in range(n) for k in range(n)), ZERO)
           for i in range(n)]
    return ginv, gam, K, A, mu, j_l


def check_step4_and_step5():
    """Exact checks for Section 5 (dX^flat = beta ^ X^flat, Frobenius) and
    Section 6 (Omega_ab, F, H_ab, mu, J, Minkowski embedding) for n = 3, 5, 6.
    """
    for n in (3, 5, 6):
        m = n - 1
        u = m
        rng = DetLCG(3000 + n)

        # (a) Section 5: take X^flat = N (ds + alpha_a dx'^a) in adapted coords where
        # d_a alpha_b - d_b alpha_a = alpha_a d_s alpha_b - alpha_b d_s alpha_a,
        # e.g. X^flat = e^phi * d(s + h(x', s)) modeled by X^flat = lam * d(psi) with lam = N/|dpsi|.
        # Build symbolic 2-form check in orthonormal frame (e_1..e_{n-1}, e_n = Xhat):
        # eta = 0, F_{ab} = 0, Q_i = -Xhat^k F_{ki} = F_{in}, beta = Q / N.
        nv_p = p_var("N")
        qa = [p_var(f"Q{a}") for a in range(m)]
        # F_{an} = Q_a, F_{na} = -Q_a, F_{ab} = 0, F_{nn} = 0; X_i = N delta_{in}.
        for i in range(n):
            for j in range(n):
                f_ij = qa[i] if (i < m and j == m) else (p_scale(qa[j], -1) if (i == m and j < m) else {})
                # N * (beta ^ X^flat)_{ij} = Q_i X_j - Q_j X_i
                qi = qa[i] if i < m else {}
                qj = qa[j] if j < m else {}
                xi = nv_p if i == m else {}
                xj = nv_p if j == m else {}
                rhs = p_sub(p_mul(qi, xj), p_mul(qj, xi))
                require(p_is_zero(p_sub(p_mul(nv_p, f_ij), rhs)), f"dX=beta^X n={n} ({i},{j})")

        # Also check Psi^* X^flat = ds + alpha_a dx'^a with d_s alpha_a = -tbeta_a and
        # d(Psi^* X^flat) = tbeta ^ (ds + alpha_b dx'^b) symbolically.
        al = [p_var(f"a{a}") for a in range(m)]
        tb = [p_var(f"b{a}") for a in range(m)]
        dsa = [p_scale(tb[a], -1) for a in range(m)]
        for a in range(m):
            for b in range(m):
                # (tbeta ^ alpha)_{ab} = tb_a al_b - tb_b al_a == al_a d_s al_b - al_b d_s al_a
                lhs_ab = p_sub(p_mul(tb[a], al[b]), p_mul(tb[b], al[a]))
                rhs_ab = p_sub(p_mul(al[a], dsa[b]), p_mul(al[b], dsa[a]))
                require(p_is_zero(p_sub(lhs_ab, rhs_ab)), f"Frobenius sign n={n} ({a},{b})")

        # (b) Section 6, general NON-CLOSED Y_a (2-jet of N and Y_a):
        nv, dn, d2n = _rand_scal_2jet(rng, n, base=2)
        require(nv > ZERO, f"N > 0 n={n}")
        y = [ZERO] * m
        dy = [[ZERO] * m for _ in range(n)]
        d2y = [[[ZERO] * m for _ in range(n)] for _ in range(n)]
        for a in range(m):
            ya, dya, d2ya = _rand_scal_2jet(rng, n, base=0)
            y[a] = ya
            for k in range(n):
                dy[k][a] = dya[k]
                for l in range(n):
                    d2y[k][l][a] = d2ya[k][l]
        g, dg, d2g = _foliation_metric_2jet(n, nv, dn, d2n, y, dy, d2y)
        ginv, gam, K, A, _, j_l = _foliation_K_and_A(n, nv, dn, g, dg, d2g)
        # Check X^i = g^{iu} = N^2 Z^i where Z = d_u - Y^a d_{y_a}, and |X|_g^2 = N^2.
        z_vec = [-y[a] for a in range(m)] + [ONE]
        nhat = [nv * z_vec[i] for i in range(n)]
        for i in range(n):
            require_eq(ginv[i][u], nv * nv * z_vec[i], f"X = N^2 Z n={n} i={i}")
        require_eq(ginv[u][u], nv * nv, f"|X|^2 = N^2 n={n}")
        # Check d_b Y_a = N^{-1} K_{ab} + g(nabla_Z e_b, e_a) and f_{ab} = (1/2)(Y_{a,b} + Y_{b,a}).
        for a in range(m):
            for b in range(m):
                # nabla_Z e_b = sum_k z_vec[k] Gamma^p_{kb} d_p; g(., e_a) = sum_p g_{pa} (...)
                g_nz = sum((g[p][a] * z_vec[k] * gam[p][k][b]
                            for p in range(n) for k in range(n)), ZERO)
                require_eq(dy[b][a], K[a][b] / nv + g_nz, f"d_b Y_a n={n} ({a},{b})")
                require_eq(K[a][b] / nv, HALF * (dy[b][a] + dy[a][b]), f"f_ab n={n} ({a},{b})")
        # Check d_i N = -K_{ij} X^j
        for i in range(n):
            kx = sum((K[i][j] * nv * nv * z_vec[j] for j in range(n)), ZERO)
            require_eq(dn[i], -kx, f"d_i N = -K_ij X^j n={n} i={i}")
        # Check A_{b nhat nhat} = 0 and d_c Omega_{ab} = 2(d_b f_{ac} - d_a f_{bc}) = 2 N^{-1} A_{bac}
        for b in range(m):
            abnn = sum((A[b][i][j] * nhat[i] * nhat[j] for i in range(n) for j in range(n)), ZERO)
            require_eq(abnn, ZERO, f"A_{{b n n}} = 0 n={n} b={b}")
        for a in range(m):
            for b in range(m):
                for c in range(m):
                    # Omega_{ab} = dy[b][a] - dy[a][b]; d_c Omega_{ab} = d2y[c][b][a] - d2y[c][a][b]
                    dc_om = d2y[c][b][a] - d2y[c][a][b]
                    db_fac = HALF * (d2y[b][c][a] + d2y[b][a][c])
                    da_fbc = HALF * (d2y[a][c][b] + d2y[a][b][c])
                    require_eq(dc_om, TWO * (db_fac - da_fbc), f"d_c Omega vs df n={n}")
                    require_eq(db_fac - da_fbc, A[b][a][c] / nv, f"df vs A_bac n={n} ({a},{b},{c})")
                    # Cyclic sum d_c Omega_{ab} + d_a Omega_{bc} + d_b Omega_{ca} = 0
                    cyc = ((d2y[c][b][a] - d2y[c][a][b])
                           + (d2y[a][c][b] - d2y[a][b][c])
                           + (d2y[b][a][c] - d2y[b][c][a]))
                    require_eq(cyc, ZERO, f"cyclic dOmega n={n}")
        for b in range(m):
            div_om = sum((d2y[a][b][a] - d2y[a][a][b] for a in range(m)), ZERO)
            require_eq(div_om, -TWO * j_l[b] / nv, f"div Omega = -2 J_b / N n={n} b={b}")

        # (c) Section 6, CLOSED Y_a = d_a ell (from 3-jet of ell):
        nv, dn, d2n = _rand_scal_2jet(rng, n, base=2)
        _, dl, d2l, d3l = _rand_scal_3jet(rng, n)
        yc = [dl[a] for a in range(m)]
        dyc = [[d2l[k][a] for a in range(m)] for k in range(n)]
        d2yc = [[[d3l[k][l][a] for a in range(m)] for l in range(n)] for k in range(n)]
        g, dg, d2g = _foliation_metric_2jet(n, nv, dn, d2n, yc, dyc, d2yc)
        ginv, gam, K, A, mu, j_l = _foliation_K_and_A(n, nv, dn, g, dg, d2g)
        z_vec = [-yc[a] for a in range(m)] + [ONE]
        nhat = [nv * z_vec[i] for i in range(n)]
        # Verify explicit K_{ab}, K_{ua}, K_{uu}
        for a in range(m):
            for b in range(m):
                require_eq(K[a][b], nv * d2l[a][b], f"K_ab n={n} ({a},{b})")
            exp_kua = -dn[a] / (nv * nv) + nv * sum((yc[c] * d2l[c][a] for c in range(m)), ZERO)
            require_eq(K[u][a], exp_kua, f"K_ua n={n} a={a}")
        exp_kuu = (-dn[u] / (nv * nv)
                   - sum((yc[a] * dn[a] for a in range(m)), ZERO) / (nv * nv)
                   + nv * sum((yc[a] * yc[b] * d2l[a][b] for a in range(m) for b in range(m)), ZERO))
        require_eq(K[u][u], exp_kuu, f"K_uu n={n}")
        # Verify nabla_i e_a = K_{ia} nhat (all i, a)
        for i in range(n):
            for a in range(m):
                for p in range(n):
                    require_eq(gam[p][i][a], K[i][a] * nhat[p], f"nabla e_a n={n} ({i},{a},{p})")
        # Verify F = g_{uu} - 2 ell_u: d_a d_b F = -2 N^{-2} A_{nhat a b}, A_{abc} = 0, mu, J
        lap_f = ZERO
        for a in range(m):
            for b in range(m):
                d2f_ab = d2g[a][b][u][u] - TWO * d3l[a][b][u]
                if a == b:
                    lap_f += d2f_ab
                a_nab = sum((nhat[i] * A[i][a][b] for i in range(n)), ZERO)
                require_eq(d2f_ab, -TWO * a_nab / (nv * nv), f"d_a d_b F n={n} ({a},{b})")
                for c in range(m):
                    require_eq(A[a][b][c], ZERO, f"A_abc = 0 n={n} ({a},{b},{c})")
        mu_exp = -HALF * nv * nv * lap_f
        require_eq(mu, mu_exp, f"mu = -(1/2) N^2 Delta_y F n={n}")
        # nhat_i = N^{-1} X_i = N^{-1} delta_{i, u}
        for i in range(n):
            nhat_l = (ONE / nv) if i == u else ZERO
            require_eq(j_l[i], -mu_exp * nhat_l, f"J = -mu nhat n={n} i={i}")

        # (d) Minkowski embedding iota = (ell, y_0, ..., y_{m-1}, u + ell) when F == 1:
        # Set 1-jet of ell_u from 2 ell_u = g_{uu} - 1 (consistent with d_a ell_u = d2l[a][u]).
        # Specifically choose d2l[a][u] = (1/2) d_a g_{uu} (note g_{uu} = N^{-2} + |Y|^2,
        # so d_a g_{uu} uses only d_a N, Y_c, d_a Y_c, independent of d2l[a][u]!).
        dl_m = list(dl)
        d2l_m = [list(row) for row in d2l]
        dl_m[u] = HALF * (g[u][u] - ONE)
        for a in range(m):
            val = HALF * dg[a][u][u]
            d2l_m[a][u] = d2l_m[u][a] = val
            dyc[u][a] = val
        # Rebuild g with updated dyc[u][a], then set d2l_m[u][u] = (1/2) d_u g_{uu}.
        gm, dgm, d2gm = _foliation_metric_2jet(n, nv, dn, d2n, yc, dyc, d2yc)
        d2l_m[u][u] = HALF * dgm[u][u][u]
        _, gamm, Km, _, _, _ = _foliation_K_and_A(n, nv, dn, gm, dgm, d2gm)
        # diota[i][alpha], d2iota[i][j][alpha], alpha in 0..n (0 = X^0, 1..m = X^a, n = X^n)
        di = [[ZERO] * (n + 1) for _ in range(n)]
        for i in range(n):
            di[i][0] = dl_m[i]
            for a in range(m):
                di[i][a + 1] = ONE if i == a else ZERO
            di[i][n] = (ONE if i == u else ZERO) + dl_m[i]
        d2i = [[[d2l_m[i][j] if (al_i == 0 or al_i == n) else ZERO
                 for al_i in range(n + 1)] for j in range(n)] for i in range(n)]

        def mink(v1, v2):
            return -v1[0] * v2[0] + sum((v1[k] * v2[k] for k in range(1, n + 1)), ZERO)

        for i in range(n):
            for j in range(n):
                require_eq(mink(di[i], di[j]), gm[i][j], f"iota^* eta = g n={n} ({i},{j})")
        y0 = [ONE] + [ZERO] * m + [ONE]
        x_vec = [nv * nv * z_vec[i] for i in range(n)]
        n_mink = [(y0[al_i] - sum((x_vec[i] * di[i][al_i] for i in range(n)), ZERO)) / nv
                  for al_i in range(n + 1)]
        require_eq(mink(n_mink, n_mink), -ONE, f"eta(n, n) = -1 n={n}")
        y2 = sum((yc[a] * yc[a] for a in range(m)), ZERO)
        require_eq(n_mink[0], (ONE + nv * nv + nv * nv * y2) / (TWO * nv), f"n^0 formula n={n}")
        require(n_mink[0] > ZERO, f"n future-directed n={n}")
        for i in range(n):
            require_eq(mink(n_mink, di[i]), ZERO, f"n perp d_i iota n={n} i={i}")
            for j in range(n):
                # Gauss formula: d_i d_j iota = Gamma^k_{ij} d_k iota + K_{ij} n
                for al_i in range(n + 1):
                    rhs_g = (sum((gamm[k][i][j] * di[k][al_i] for k in range(n)), ZERO)
                             + Km[i][j] * n_mink[al_i])
                    require_eq(d2i[i][j][al_i], rhs_g, f"Gauss formula n={n} ({i},{j},{al_i})")
                # Second fundamental form: eta(d_i n, d_j iota) = -eta(n, d_i d_j iota) = K_{ij}
                require_eq(-mink(n_mink, d2i[i][j]), Km[i][j], f"Mink K_ij n={n} ({i},{j})")


# ---------------------------------------------------------------------------
# Section 4: Sharpness example (Section 7) and [HH25, Thm 4] counterexample
# ---------------------------------------------------------------------------

def _poly1_mul(a, b):
    out = [ZERO] * (len(a) + len(b) - 1)
    for i, ca in enumerate(a):
        for j, cb in enumerate(b):
            out[i + j] += ca * cb
    return out


def _poly1_eval(a, x):
    acc = ZERO
    for c in reversed(a):
        acc = acc * x + c
    return acc


def _poly1_int(a):
    """Antiderivative vanishing at 0."""
    return [ZERO] + [c / Fraction(i + 1) for i, c in enumerate(a)]


def _poly1_diff(a):
    return [a[i] * Fraction(i) for i in range(1, len(a))] if len(a) > 1 else [ZERO]


def check_step6_sharpness():
    """Exact checks for Section 7: pp-wave Ricci tensor, pullback metric & K,
    K_{ua}/K_{uu} simplifications, exponent table, and exact ADM cylinder flux
    on an explicit even polynomial bump chi(s) = (1 - s^2)^4 on [-1, 1].
    """
    # (a) pp-wave spacetime g = -2 dt du + F(u, y) du^2 + dy^2: Ric = -(1/2)(Delta_y F) du^2.
    for n in (3, 5, 6):
        m = n - 1
        d = n + 1  # 0 = t, 1..m = y_a, n = u
        rng = DetLCG(4000 + n)
        fv, df, d2f = _rand_scal_2jet(rng, n, base=1)  # indices 0..m-1 = y, m = u
        G = [[ZERO] * d for _ in range(d)]
        dG = [[[ZERO] * d for _ in range(d)] for _ in range(d)]
        d2G = [[[[ZERO] * d for _ in range(d)] for _ in range(d)] for _ in range(d)]
        G[0][n] = G[n][0] = -ONE
        G[n][n] = fv
        for a in range(m):
            G[a + 1][a + 1] = ONE
        for k in range(n):
            dG[k + 1][n][n] = df[k]
            for l in range(n):
                d2G[k + 1][l + 1][n][n] = d2f[k][l]
        _, _, _, _, Gric, Grscal = metric_2jet_geom(G, dG, d2G)
        require_eq(Grscal, ZERO, f"pp-wave R = 0 n={n}")
        lap_f = sum((d2f[a][a] for a in range(m)), ZERO)
        for a in range(d):
            for b in range(d):
                exp = -HALF * lap_f if (a == n and b == n) else ZERO
                require_eq(Gric[a][b], exp, f"pp-wave Ric n={n} ({a},{b})")

        # (b) Verify K_{ua} = (1/2) N d_a G and K_{uu} = (1/2) N (d_u G - 2 l_a l_{ua} + l_a d_a G)
        # and pullback metric/K under tilde_y = y + grad_y L, tilde_u = u.
        nv, dn, d2n = _rand_scal_2jet(rng, n, base=2)
        _, dl, d2l, d3l = _rand_scal_3jet(rng, n)
        yc = [dl[a] for a in range(m)]
        dyc = [[d2l[k][a] for a in range(m)] for k in range(n)]
        d2yc = [[[d3l[k][l][a] for a in range(m)] for l in range(n)] for k in range(n)]
        g, dg, d2g = _foliation_metric_2jet(n, nv, dn, d2n, yc, dyc, d2yc)
        _, _, K, _, _, _ = _foliation_K_and_A(n, nv, dn, g, dg, d2g)
        u = m
        for a in range(m):
            require_eq(K[u][a], HALF * nv * dg[a][u][u], f"K_ua = (1/2) N d_a G n={n} a={a}")
        exp_kuu = HALF * nv * (
            dg[u][u][u]
            - TWO * sum((dl[a] * d2l[u][a] for a in range(m)), ZERO)
            + sum((dl[a] * dg[a][u][u] for a in range(m)), ZERO)
        )
        require_eq(K[u][u], exp_kuu, f"K_uu via G n={n}")

        # Symmetric A = D^2_y L with small entries so I + A is invertible.
        A = [[ZERO] * m for _ in range(m)]
        for a in range(m):
            for b in range(a, m):
                val = rng.small_frac(1, 8)
                A[a][b] = A[b][a] = val
        eye_m = mat_eye(m)
        ipA = [[eye_m[a][b] + A[a][b] for b in range(m)] for a in range(m)]
        M = mat_inv(ipA)
        M2 = mat_mul(M, M)
        v = [-sum((M[a][b] * dl[b] for b in range(m)), ZERO) for a in range(m)]
        # Jacobian J_inv = d(y, u) / d(tilde_y, tilde_u)
        J_fwd = [[ZERO] * n for _ in range(n)]
        for a in range(m):
            for b in range(m):
                J_fwd[a][b] = ipA[a][b]
            J_fwd[a][u] = dl[a]
        J_fwd[u][u] = ONE
        J_inv = [[ZERO] * n for _ in range(n)]
        for a in range(m):
            for b in range(m):
                J_inv[a][b] = M[a][b]
            J_inv[a][u] = v[a]
        J_inv[u][u] = ONE
        require_eq(mat_mul(J_fwd, J_inv), mat_eye(n), f"Psi Jacobian inverse n={n}")

        # Pullback g_tilde = J_inv^T g J_inv and K_tilde = J_inv^T K J_inv
        J_t = [[J_inv[j][i] for j in range(n)] for i in range(n)]
        gt = mat_mul(J_t, mat_mul(g, J_inv))
        Kt = mat_mul(J_t, mat_mul(K, J_inv))
        im_m = [[M[a][b] - M2[a][b] for b in range(m)] for a in range(m)]
        for a in range(m):
            for b in range(m):
                require_eq(gt[a][b], M2[a][b], f"g_tilde_ab n={n} ({a},{b})")
                exp_kab = sum((M[c][a] * K[c][e] * M[e][b]
                               for c in range(m) for e in range(m)), ZERO)
                require_eq(Kt[a][b], exp_kab, f"K_tilde_ab n={n} ({a},{b})")
            exp_gua = sum((dl[c] * im_m[c][a] for c in range(m)), ZERO)
            require_eq(gt[u][a], exp_gua, f"g_tilde_ua n={n} a={a}")
            exp_kua = sum(((K[u][c] + sum((v[e] * K[e][c] for e in range(m)), ZERO)) * M[c][a]
                           for c in range(m)), ZERO)
            require_eq(Kt[u][a], exp_kua, f"K_tilde_ua n={n} a={a}")
        exp_guu = g[u][u] - sum((dl[a] * (TWO * M[a][b] - M2[a][b]) * dl[b]
                                 for a in range(m) for b in range(m)), ZERO)
        require_eq(gt[u][u], exp_guu, f"g_tilde_uu n={n}")
        exp_ktuu = (K[u][u]
                    + TWO * sum((K[u][a] * v[a] for a in range(m)), ZERO)
                    + sum((v[a] * K[a][b] * v[b] for a in range(m) for b in range(m)), ZERO))
        require_eq(Kt[u][u], exp_ktuu, f"K_tilde_uu n={n}")

    # (c) Exponent-table inequalities for n = 5..10 and sample rational alpha in (0, 1).
    alphas = [Fraction(1, 100), Fraction(1, 4), Fraction(49, 100),
              Fraction(1, 2), Fraction(51, 100), Fraction(3, 4), Fraction(99, 100)]
    for n in range(5, 11):
        adm = Fraction(n - 2, 2)
        require(adm > ONE, f"ADM > 1 n={n}")
        require(n - 3 >= 2, f"n - 3 >= 2 n={n}")
        require(4 - 2 * n <= 1 - n, f"4-2n <= 1-n n={n}")
        require(3 - 2 * n + (n - 1) < 0, f"3-2n+(n-1) < 0 n={n}")
        require(4 - 2 * n + (n - 1) < 0, f"4-2n+(n-1) < 0 n={n}")
        require(3 - 2 * n + n < 0, f"3-2n+n < 0 n={n}")
        require(5 - 3 * n <= 3 - 2 * n, f"5-3n <= 3-2n n={n}")
        for al in alphas:
            q_crit = Fraction(n - 3) - al
            require_eq(q_crit + 2 + al, Fraction(n - 1), f"q+2+alpha=n-1 n={n}")
            require_eq((q_crit + 1) + 1 + al, Fraction(n - 1), f"(q+1)+1+alpha=n-1 n={n}")
            require(Fraction(2 - n) <= -q_crit, f"g decay n={n}")
            require(Fraction(1 - n) <= -q_crit - 1, f"dg decay n={n}")
            require(Fraction(1 - n) <= -q_crit - 2, f"d2g decay n={n}")
            require(adm + 1 - al > ZERO, f"2q+3 > q+2+alpha n={n}")
            if n == 5:
                require_eq(q_crit > adm, al < HALF, f"n=5 threshold alpha={al}")
            else:
                require(q_crit > adm, f"n>=6 threshold n={n} alpha={al}")
    # Also check n=5, alpha=1/2 exact equality: n - 3 - alpha == (n-2)/2 == 3/2.
    require_eq(Fraction(5 - 3) - HALF, Fraction(5 - 2, 2), "n=5 alpha=1/2 boundary")

    # (d) Exact polynomial bump chi(s) = (1 - s^2)^4 on [-1, 1]:
    # verify Theta_1(1) = I, Theta_2(1) = I (hence Theta_2(s) = I*s for s >= 1),
    # and direct integration of -d_rho [2 rho^{2-n} chi(u/rho)] du over [-R, R].
    base = [ONE, ZERO, -ONE]
    chi = [ONE]
    for _ in range(4):
        chi = _poly1_mul(chi, base)
    # Check chi is even and vanishes to order 4 at +-1.
    for k in range(1, len(chi), 2):
        require_eq(chi[k], ZERO, f"chi even k={k}")
    ant1 = _poly1_int(chi)
    theta1 = [ant1[0] - _poly1_eval(ant1, -ONE)] + ant1[1:]
    I_val = _poly1_eval(theta1, ONE)
    require_eq(I_val, Fraction(256, 315), "int_{-1}^1 (1-s^2)^4 = 256/315")
    ant2 = _poly1_int(theta1)
    theta2 = [ant2[0] - _poly1_eval(ant2, -ONE)] + ant2[1:]
    require_eq(_poly1_eval(theta2, -ONE), ZERO, "Theta_2(-1) = 0")
    require_eq(_poly1_eval(theta2, ONE), I_val, "Theta_2(1) = I")
    # For s >= 1, Theta_2(s) = Theta_2(1) + I*(s - 1) = I*s.
    # Direct d_rho G(u, rho) = 2 (2-n) rho^{1-n} chi(s) - 2 rho^{1-n} s chi'(s), s = u/rho, du = rho ds.
    dchi = _poly1_diff(chi)
    s_dchi = [ZERO] + dchi
    for n in range(5, 11):
        # Integrand of R^{n-2} * int_{-R}^R (-d_rho G) du = int_{-1}^1 [2(n-2) chi(s) + 2 s chi'(s)] ds
        deg = max(len(chi), len(s_dchi))
        integ = [
            TWO * Fraction(n - 2) * (chi[k] if k < len(chi) else ZERO)
            + TWO * (s_dchi[k] if k < len(s_dchi) else ZERO)
            for k in range(deg)
        ]
        ai = _poly1_int(integ)
        flux_e = _poly1_eval(ai, ONE) - _poly1_eval(ai, -ONE)
        require_eq(flux_e, TWO * Fraction(n - 3) * I_val, f"E radial flux n={n}")
        # E / (omega_{n-2}/omega_{n-1}) = flux_e / (2(n-1)) = ((n-3)/(n-1)) * I
        e_coeff = flux_e / (TWO * Fraction(n - 1))
        # P_u / (omega_{n-2}/omega_{n-1}) = (-flux_e / 2) / (n-1) = -((n-3)/(n-1)) * I
        pu_coeff = (-HALF * flux_e) / Fraction(n - 1)
        exp_coeff = Fraction(n - 3, n - 1) * I_val
        require_eq(e_coeff, exp_coeff, f"E coeff n={n}")
        require_eq(pu_coeff, -exp_coeff, f"P_u coeff n={n}")
        require(e_coeff > ZERO, f"E > 0 n={n}")


def check_hh25_thm4_counterexample():
    """Exact polynomial and 2-jet verification of Remark 4.3:
    g = -eta dt^2 + 2 dt dx + dx^2 + sum_{a=1}^{n-1} dy_a^2, eta = x^2 (1 - |y|^2).
    """
    # (a) Exact polynomial identity for arbitrary n (with r2 = |y|^2):
    # 2(1+eta)[eta eta_xx + (1+eta) Delta_y eta] - eta eta_x^2 - (1+eta)|grad_y eta|^2
    # == 4(1+eta) x^2 [(1-r2)^2 - (n-1)(1+eta)] - eta eta_x^2 - (1+eta)|grad_y eta|^2.
    xv, r2, nv = p_var("x"), p_var("r2"), p_var("n")
    omr = p_sub(p_const(1), r2)
    eta_p = p_mul(p_pow(xv, 2), omr)
    ope = p_add(p_const(1), eta_p)
    eta_xx = p_scale(omr, 2)
    lap_y = p_scale(p_mul(p_sub(nv, p_const(1)), p_pow(xv, 2)), -2)
    eta_x = p_scale(p_mul(xv, omr), 2)
    grad_y_sq = p_scale(p_mul(p_pow(xv, 4), r2), 4)
    lhs = p_sub(
        p_sub(
            p_scale(p_mul(ope, p_add(p_mul(eta_p, eta_xx), p_mul(ope, lap_y))), 2),
            p_mul(eta_p, p_pow(eta_x, 2)),
        ),
        p_mul(ope, grad_y_sq),
    )
    rhs = p_sub(
        p_sub(
            p_scale(p_mul(p_mul(ope, p_pow(xv, 2)),
                          p_sub(p_pow(omr, 2), p_mul(p_sub(nv, p_const(1)), ope))), 4),
            p_mul(eta_p, p_pow(eta_x, 2)),
        ),
        p_mul(ope, grad_y_sq),
    )
    require(p_is_zero(p_sub(lhs, rhs)), "HH25 Thm 4 general-n polynomial identity")

    # (b) Exact polynomial verification directly from metric_2jet_geom at rational points
    # AND symbolic Christoffel/Ricci for n = 3, 5, 6.
    for n in (3, 5, 6):
        m = n - 1
        d = n + 1  # 0 = t, 1 = x, 2..n = y_a
        # Build symbolic polynomial eta(x, y_1, ..., y_m) and compute 4(1+eta)^2 Ric_{00}
        # directly from G, G^{-1} (note (1+eta) G^{-1} is polynomial!).
        vars_y = [p_var(f"y{a}") for a in range(m)]
        names = ["t", "x"] + [f"y{a}" for a in range(m)]
        ysq = p_sum(p_pow(v, 2) for v in vars_y)
        ep = p_mul(p_pow(xv, 2), p_sub(p_const(1), ysq))
        op = p_add(p_const(1), ep)
        # G_inv * (1+eta): [[-1, 1], [1, eta]] on (t, x), (1+eta) on y_a.
        # Gamma^a_{b0} = (1/2) G^{ac} (d_b G_{c0} - d_c G_{b0}); only G_{00} = -eta varies.
        # So 2(1+eta) Gamma^a_{b0} is polynomial! Let H[a][b] = 2(1+eta) Gamma^a_{b0}.
        gi = [[{} for _ in range(d)] for _ in range(d)]
        gi[0][0] = p_const(-1)
        gi[0][1] = gi[1][0] = p_const(1)
        gi[1][1] = ep
        for a in range(m):
            gi[a + 2][a + 2] = op
        # Verify G * gi = (1+eta) I.
        Gm = [[{} for _ in range(d)] for _ in range(d)]
        Gm[0][0] = p_scale(ep, -1)
        Gm[0][1] = Gm[1][0] = Gm[1][1] = p_const(1)
        for a in range(m):
            Gm[a + 2][a + 2] = p_const(1)
        for a in range(d):
            for b in range(d):
                pr = p_sum(p_mul(Gm[a][c], gi[c][b]) for c in range(d))
                require(p_is_zero(p_sub(pr, op if a == b else {})), f"HH25 G*gi n={n}")
        # d_b G_{c0} - d_c G_{b0}: nonzero only for c=0 (-d_b eta) or b=0 (+d_c eta).
        de = [p_diff(ep, nm) for nm in names]
        H = [[{} for _ in range(d)] for _ in range(d)]
        for a in range(d):
            for b in range(d):
                if b == 0:
                    H[a][0] = p_sum(p_mul(gi[a][c], de[c]) for c in range(1, d))
                else:
                    H[a][b] = p_scale(p_mul(gi[a][0], de[b]), -1)
        # Gamma^a_{a c} = (1/2) d_c log(1+eta) = de[c] / (2(1+eta)), so 2(1+eta) Gamma^a_{ac} = de[c].
        # Ric_{00} = d_a Gamma^a_{00} + Gamma^a_{ac} Gamma^c_{00} - Gamma^a_{0c} Gamma^c_{a0}.
        # Multiply by 4(1+eta)^2:
        # 4(1+eta)^2 d_a (H[a][0]/(2 op)) = 2 (op d_a H[a][0] - de[a] H[a][0]).
        ric_s = p_sum(
            [p_scale(p_sub(p_mul(op, p_diff(H[a][0], names[a])), p_mul(de[a], H[a][0])), 2)
             for a in range(d)]
            + [p_mul(de[c], H[c][0]) for c in range(d)]
            + [p_scale(p_mul(H[a][c], H[c][a]), -1) for a in range(d) for c in range(d)]
        )
        om = p_sub(p_const(1), ysq)
        exp_s = p_sub(
            p_sub(
                p_scale(p_mul(p_mul(op, p_pow(xv, 2)),
                              p_sub(p_pow(om, 2), p_scale(op, n - 1))), 4),
                p_mul(ep, p_pow(de[1], 2)),
            ),
            p_mul(op, p_sum(p_pow(de[a + 2], 2) for a in range(m))),
        )
        require(p_is_zero(p_sub(ric_s, exp_s)), f"HH25 symbolic Ric_00 n={n}")

        # Independent rational 2-jet check via metric_2jet_geom at 3 points in B_{1/2}(0).
        pts = [
            (ZERO, [ZERO] * m),
            (Fraction(1, 10), [ZERO] * m),
            (Fraction(1, 5), [Fraction(1, 10) if a % 2 == 0 else Fraction(-1, 12) for a in range(m)]),
        ]
        for x0, y0 in pts:
            r2v = sum((v * v for v in y0), ZERO)
            require(x0 * x0 + r2v < QUARTER, f"pt in B_{{1/2}} n={n}")
            ev = x0 * x0 * (ONE - r2v)
            dev = [ZERO, TWO * x0 * (ONE - r2v)] + [-TWO * x0 * x0 * v for v in y0]
            d2ev = [[ZERO] * d for _ in range(d)]
            d2ev[1][1] = TWO * (ONE - r2v)
            for a in range(m):
                d2ev[1][a + 2] = d2ev[a + 2][1] = -Fraction(4) * x0 * y0[a]
                d2ev[a + 2][a + 2] = -TWO * x0 * x0
            Gr = [[ZERO] * d for _ in range(d)]
            dGr = [[[ZERO] * d for _ in range(d)] for _ in range(d)]
            d2Gr = [[[[ZERO] * d for _ in range(d)] for _ in range(d)] for _ in range(d)]
            Gr[0][0] = -ev
            Gr[0][1] = Gr[1][0] = Gr[1][1] = ONE
            for a in range(m):
                Gr[a + 2][a + 2] = ONE
            for c in range(d):
                dGr[c][0][0] = -dev[c]
                for e in range(d):
                    d2Gr[c][e][0][0] = -d2ev[c][e]
            _, _, _, _, Gric, _ = metric_2jet_geom(Gr, dGr, d2Gr)
            opv = ONE + ev
            gy2 = sum((dev[a + 2] ** 2 for a in range(m)), ZERO)
            exp_num = (Fraction(4) * opv * x0 * x0 * ((ONE - r2v) ** 2 - (n - 1) * opv)
                       - ev * dev[1] ** 2 - opv * gy2)
            require_eq(Fraction(4) * opv * opv * Gric[0][0], exp_num, f"HH25 2-jet n={n}")
            require(Gric[0][0] <= ZERO, f"HH25 Ric_00 <= 0 n={n}")
            if x0 != ZERO:
                require(Gric[0][0] < ZERO, f"HH25 Ric_00 < 0 n={n}")
            if n == 3 and x0 == Fraction(1, 10) and r2v == ZERO:
                require_eq(Gric[0][0], Fraction(-5201, 510050), "HH25 n=3 (1/10,0,0)")


def main():
    stages = [
        ("symbolic_dec_and_null_dust", check_symbolic_dec_and_null_dust),
        ("symbolic_papapetrou", check_symbolic_papapetrou),
        ("killing_dev_and_papapetrou_2jet", check_killing_dev_and_papapetrou_2jet),
        ("formal_adjoint_and_llu_2jet", check_formal_adjoint_and_llu_2jet),
        ("step4_and_step5_foliation_ppwave", check_step4_and_step5),
        ("step6_sharpness_and_adm_flux", check_step6_sharpness),
        ("hh25_thm4_counterexample", check_hh25_thm4_counterexample),
    ]
    for name, fn in stages:
        before = CHECK_COUNT
        fn()
        print(f"PASS {name}: {CHECK_COUNT - before} exact checks")
    print(f"ALL PASS: {CHECK_COUNT} exact checks (Python {sys.version_info.major}.{sys.version_info.minor}.{sys.version_info.micro})")


if __name__ == "__main__":
    main()
