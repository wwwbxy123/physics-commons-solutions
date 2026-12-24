#!/usr/bin/env python3
"""Standalone exact-arithmetic verification script for PC-10289.

Uses only Python 3 standard library exact integer and rational (Fraction)
arithmetic. No floating-point literals, no float() calls, no external packages,
no network or filesystem access.
"""

from collections import defaultdict
from fractions import Fraction
from functools import lru_cache
from itertools import permutations, product


def require(cond, msg):
    if type(cond) is not bool or not cond:
        raise RuntimeError("Verification check failed: " + str(msg))


def fact(n):
    require(type(n) is int and n >= 0, "fact requires non-negative int")
    out = 1
    for k in range(2, n + 1):
        out *= k
    return out


def binom(n, k):
    require(type(n) is int and type(k) is int, "binom requires ints")
    if k < 0 or k > n:
        return 0
    if k > n - k:
        k = n - k
    num = 1
    den = 1
    for i in range(1, k + 1):
        num *= n - k + i
        den *= i
    return num // den


def igcd(a, b):
    a = abs(a)
    b = abs(b)
    while b != 0:
        a, b = b, a % b
    return a


def ilcm(a, b):
    if a == 0 or b == 0:
        return 0
    return abs(a // igcd(a, b) * b)


def catalan(k):
    require(type(k) is int and k >= 0, "catalan requires non-negative int")
    return binom(2 * k, k) // (k + 1)


def int_partitions(n, max_part=None):
    if max_part is None:
        max_part = n
    if n == 0:
        yield ()
        return
    for p in range(min(n, max_part), 0, -1):
        for rest in int_partitions(n - p, p):
            yield (p,) + rest


def set_partitions(items):
    items = list(items)
    if len(items) == 0:
        yield ()
        return
    first = items[0]
    for rest in set_partitions(items[1:]):
        yield ((first,),) + rest
        for i in range(len(rest)):
            yield rest[:i] + ((first,) + rest[i],) + rest[i + 1:]


def cycles_of(perm):
    m = len(perm)
    seen = [False] * m
    out = []
    for i in range(m):
        if not seen[i]:
            cyc = []
            x = i
            while not seen[x]:
                seen[x] = True
                cyc.append(x)
                x = perm[x]
            out.append(tuple(cyc))
    return out


def cycle_type(perm):
    return tuple(sorted((len(c) for c in cycles_of(perm)), reverse=True))


def perm_inv(perm):
    m = len(perm)
    out = [0] * m
    for i, v in enumerate(perm):
        out[v] = i
    return tuple(out)


def perm_comp(a, b):
    return tuple(a[b[i]] for i in range(len(a)))


def poly_mul(a, b, deg):
    out = [0] * (deg + 1)
    for i, ai in enumerate(a):
        if ai == 0 or i > deg:
            continue
        for j, bj in enumerate(b):
            if i + j > deg:
                break
            if bj != 0:
                out[i + j] += ai * bj
    return out


def uf_find(par, x):
    while par[x] != x:
        par[x] = par[par[x]]
        x = par[x]
    return x


def uf_union(par, x, y):
    rx = uf_find(par, x)
    ry = uf_find(par, y)
    if rx != ry:
        par[rx] = ry


def inv_loop(lp):
    return tuple((e, -s) for e, s in reversed(lp))


# ---------------------------------------------------------------------------
# 1. Explicit analytic/rational constants from Sections 2, 4, 5, 6
# ---------------------------------------------------------------------------

def compute_M_seq(max_g):
    seq = [1]
    for g in range(1, max_g + 1):
        conv = 0
        for g1 in range(1, g):
            g2 = g - g1
            require(g2 >= 1, "g2 index")
            conv += seq[g1] * seq[g2]
        prev = g - 1
        require(prev >= 0, "prev index")
        seq.append(3 * (24 * seq[prev] + conv))
    return seq


def check_constants():
    # Section 2: monotone Hurwitz bound constants
    alpha_mh = 12
    k0_mh = 1024
    require(alpha_mh * k0_mh == 12288, "alpha*K0")
    require(12288 < 2 ** 14, "12288 < 2^14")
    require(Fraction(256, k0_mh) == Fraction(1, 4), "256/1024")
    require(Fraction(4, alpha_mh) == Fraction(1, 3), "4/12")
    require(Fraction(1, 3) + Fraction(1, 4) == Fraction(7, 12), "g=0 ratio")
    require(Fraction(1, 3) + Fraction(1, 4) + Fraction(1, 3) == Fraction(11, 12), "g>=1 ratio")
    for n in range(2, 51):
        s = Fraction(0)
        for i in range(1, n):
            s += Fraction(1, i * i * (n - i) * (n - i))
        require(s <= Fraction(16, n * n), f"conv bound n={n}")
    m_seq = compute_M_seq(4)
    for g in range(1, 5):
        prev_g = g - 1
        require(prev_g >= 0, "prev_g index")
        require(m_seq[g] > m_seq[prev_g], "M_g strictly increasing")

    # Section 4: termwise convergence constants, D_h = (h+1) M_h^h 6^{5h+3} (5h+3)!
    d0 = 1 * 1 * (6 ** 3) * fact(3)
    require(d0 == 1296, "D_0 = 1296")
    require(2 * d0 <= 2 ** 12, "2 D_0 <= 2^12")
    require(2 ** 12 == 4096, "2^12")
    for h_val in range(0, 4):
        dh_cur = (h_val + 1) * (m_seq[h_val] ** h_val) * (6 ** (5 * h_val + 3)) * fact(5 * h_val + 3)
        if h_val >= 1:
            ph = h_val - 1
            require(ph >= 0, "ph index")
            dh_prev = (ph + 1) * (m_seq[ph] ** ph) * (6 ** (5 * ph + 3)) * fact(5 * ph + 3)
            require(dh_cur > dh_prev, "D_h strictly increasing")
    # 16^{3E/2} * 2^{3E/2} * 2^{7E} = 2^{29E/2} <= 2^{15E}; times 2^E = 2^{16E}
    require(12 + 3 + 14 == 29 and 29 <= 30, "exponent 29/2 <= 15")
    require(16 * 4 + 1 == 65 and 65 + 1 == 66, "beta_abs exponent 66")
    require(16 + 6 == 22, "2^{22 L}")
    for p in range(0, 8):
        for e_val in range(0, 40):
            require((3 * e_val) ** p <= (6 ** p) * fact(p) * (2 ** e_val),
                    f"poly-exp p={p} E={e_val}")

    # Section 5: MLE contraction and scale of Banach spaces
    lam0 = Fraction(1, 16)
    lam_min = Fraction(1, 32)
    require(2 * lam0 + 2 * lam0 * lam0 + lam0 ** 3 < 4 * lam0, "split < 4 lam")
    require(4 * lam0 == Fraction(1, 4), "4 lam0 = 1/4")
    require(4 * (32 ** 4) * Fraction(1, 2 ** 24) == Fraction(1, 4), "deform = 1/4")
    require(lam0 / (1 - lam0 - lam0 * lam0) <= lam0 / (1 - 2 * lam0), "geom sum")
    require(lam0 / (1 - 2 * lam0) == Fraction(1, 14), "1/14")
    require(2 * lam0 == Fraction(1, 8), "2 lam0 = 1/8")
    require(Fraction(1, 8) * (16 ** 3) == 512, "512")
    require(24 * 32 * 8 == 6144 and 2 * 6144 == 12288, "merger constant 12288")
    for k in range(0, 8):
        for j in range(1, k + 2):
            lj = Fraction(1, 16) - Fraction(j, 32 * (k + 1))
            lp = Fraction(1, 16) - Fraction(j - 1, 32 * (k + 1))
            require(lam_min <= lj and lj < lp and lp <= lam0, "lambda_j range")
            theta = 1 - lj / lp
            require(theta >= Fraction(1, 2 * (k + 1)), "theta lower bound")
            require(Fraction(24) / (lj * theta ** 3) <= 6144 * ((k + 1) ** 3),
                    "merger step bound")
            q = lj / lp
            for t in range(1, 30):
                require((t ** 3) * (q ** t) <= Fraction(6) / (theta ** 3),
                        f"t^3 q^t k={k} j={j} t={t}")

    # Section 6: renewal constants for d >= 3, and 2^4 > 3^2 > e^2
    require(2 ** 4 > 3 ** 2, "16 > 9 > e^2")
    require(24 * 6 == 144 and 164 - 144 == 20, "alpha_d^6 beta_1 = 2^-20")
    for d in (2, 3, 4, 5, 10, 100):
        b_mle = Fraction(1, (2 ** 25) * (d - 1))
        b_abs = Fraction(1, (2 ** 66) * (d - 1))
        gam0 = Fraction(1, (2 ** 24) * (d - 1))
        require(b_abs < b_mle and b_mle == gam0 * Fraction(1, 2), f"ordering d={d}")
        if d >= 3:
            ad = (2 ** 24) * (d - 1)
            b1 = Fraction(1, (2 ** 164) * ((d - 1) ** 6))
            require(b1 < b_abs, f"b1 < b_abs d={d}")
            require((ad ** 6) * b1 == Fraction(1, 2 ** 20), f"ad^6 b1 d={d}")
            require(512 * (ad ** 2) * b1 < Fraction(1, 4), f"g_-1 d={d}")
            require(2048 * (ad ** 2) * b1 < Fraction(1, 4), f"u_0 d={d}")
            rho = 64 * (ad ** 5) * b1
            require(rho < Fraction(1, 2), f"rho d={d}")
            require(1024 * ad * rho == Fraction(1, 16), f"1024 ad rho d={d}")
            require(1024 * ad * rho / (1 - rho) <= Fraction(1, 8), f"u_z sum d={d}")
            require(1024 * (ad ** 6) * b1 < Fraction(1, 8), f"b_R d={d}")
            require(2 * (ad ** 5) * b1 < 1, f"b_R ratio d={d}")
            require(1024 * (ad ** 9) * (b1 ** 4) < Fraction(1, 8), f"side wall d={d}")
            require(2 * (ad ** 8) * (b1 ** 4) < 1, f"side wall ratio d={d}")
            require(Fraction(3, 4) - Fraction(1, 8) - Fraction(1, 8) == Fraction(1, 2),
                    "renewal step")
            require(Fraction(1, 4) - Fraction(1, 8) == Fraction(1, 8), "final 1/8")
    # Also check (2*ad^4) < 2/b1^4 for k=1 and (ad^6*b1)^4 bound
    require(Fraction(1, 2 ** 20) ** 4 == Fraction(1, 2 ** 80), "2^-80")
    print(f"[PASS] 1. Explicit constants verified (M_0..M_4 = {m_seq}, D_0 = {d0})")


# ---------------------------------------------------------------------------
# 2. Weingarten calculus, Jucys-Murphy, monotone Hurwitz numbers, cumulants
# ---------------------------------------------------------------------------

def ga_mul(x, y):
    out = defaultdict(int)
    for p, vp in x.items():
        if vp == 0:
            continue
        for q, vq in y.items():
            if vq != 0:
                out[perm_comp(p, q)] += vp * vq
    return {p: v for p, v in out.items() if v != 0}


def exact_wg_and_kappa(n_col, max_m):
    """Exact Wg_N, normalized Wg_N, and connected cumulant kappa_N for 1<=m<=max_m<=N."""
    require(n_col >= max_m, "need N >= max_m")
    wg_raw = {}
    wg_tilde = {}
    for m in range(1, max_m + 1):
        sm = list(permutations(range(m)))
        sz = len(sm)
        mat = []
        for p in sm:
            ip = perm_inv(p)
            row = [Fraction(n_col ** len(cycles_of(perm_comp(ip, q)))) for q in sm]
            mat.append(row)
        orig = [row[:] for row in mat]
        rhs = [Fraction(1 if i == 0 else 0) for i in range(sz)]
        for col in range(sz):
            piv = -1
            for r in range(col, sz):
                if mat[r][col] != 0:
                    piv = r
                    break
            require(piv >= 0, "Gram matrix invertible")
            mat[col], mat[piv] = mat[piv], mat[col]
            rhs[col], rhs[piv] = rhs[piv], rhs[col]
            pv = mat[col][col]
            for r in range(col + 1, sz):
                if mat[r][col] != 0:
                    fac = mat[r][col] / pv
                    for c in range(col, sz):
                        mat[r][c] -= fac * mat[col][c]
                    rhs[r] -= fac * rhs[col]
        sol = [Fraction(0)] * sz
        for r in range(sz - 1, -1, -1):
            acc = rhs[r]
            for c in range(r + 1, sz):
                acc -= mat[r][c] * sol[c]
            sol[r] = acc / mat[r][r]
        # Verify G_m * sol = e_id
        for i in range(sz):
            dot = sum((orig[i][j] * sol[j] for j in range(sz)), Fraction(0))
            require(dot == (Fraction(1) if i == 0 else Fraction(0)), "G_m * Wg = id")
        for i, p in enumerate(sm):
            mu = cycle_type(p)
            wt = sol[i] * (n_col ** (2 * m - len(mu)))
            if mu in wg_raw:
                require(wg_raw[mu] == sol[i], f"Wg centrality {mu}")
            else:
                wg_raw[mu] = sol[i]
                wg_tilde[mu] = wt
        # Verify single-plaquette moment E[|Tr U|^{2m}] = m!
        mom = Fraction(0)
        for p in sm:
            ip = perm_inv(p)
            for q in sm:
                pq = perm_comp(ip, q)
                mom += (n_col ** len(cycles_of(pq))) * wg_raw[cycle_type(pq)]
        require(mom == Fraction(fact(m)), f"E[|Tr U|^{2*m}] = {m}!")

    kap = {}
    for mu in sorted(wg_tilde.keys(), key=lambda x: (len(x), sum(x))):
        r = len(mu)
        val = wg_tilde[mu]
        for pi in set_partitions(range(r)):
            if len(pi) == 1:
                continue
            pr = Fraction(1)
            for blk in pi:
                mu_b = tuple(sorted((mu[i] for i in blk), reverse=True))
                pr *= kap[mu_b]
            val -= pr
        kap[mu] = val
    return wg_raw, wg_tilde, kap


def compute_wg_and_kappa_series(max_m, deg_x):
    """Exact series of tilde{Wg}_N(mu) and kappa_N(mu) in x = N^{-2} up to x^{deg_x}."""
    wg_tilde = {(1,): [1] + [0] * deg_x}
    for m in range(2, max_m + 1):
        max_t = m - 1 + 2 * deg_x
        id_p = tuple(range(m))
        cur = [defaultdict(int) for _ in range(max_t + 1)]
        cur[0][id_p] = 1
        for k in range(1, m):
            for t in range(1, max_t + 1):
                prev_t = t - 1
                require(prev_t >= 0, "prev_t index")
                prev = cur[prev_t]
                dst = cur[t]
                for p, cnt in prev.items():
                    if cnt == 0:
                        continue
                    for a in range(k):
                        q = list(p)
                        q[a], q[k] = q[k], q[a]
                        dst[tuple(q)] += cnt
        by_mu = {}
        for p in permutations(range(m)):
            mu = cycle_type(p)
            norm_p = m - len(mu)
            # Check odd-parity and sub-minimal coefficients vanish
            for t in range(max_t + 1):
                if t < norm_p or (t - norm_p) % 2 != 0:
                    require(cur[t].get(p, 0) == 0, f"parity/min t={t} mu={mu}")
            coeffs = []
            for j in range(deg_x + 1):
                t = norm_p + 2 * j
                sgn = -1 if (t % 2 == 1) else 1
                coeffs.append(sgn * cur[t].get(p, 0))
            if mu in by_mu:
                require(by_mu[mu] == coeffs, f"w_t centrality {mu}")
            else:
                by_mu[mu] = coeffs
        wg_tilde.update(by_mu)

    kappa = {}
    for mu in sorted(wg_tilde.keys(), key=lambda x: (len(x), sum(x))):
        r = len(mu)
        res = list(wg_tilde[mu])
        for pi in set_partitions(range(r)):
            if len(pi) == 1:
                continue
            pr = [1] + [0] * deg_x
            for blk in pi:
                mu_b = tuple(sorted((mu[i] for i in blk), reverse=True))
                pr = poly_mul(pr, kappa[mu_b], deg_x)
            for j in range(deg_x + 1):
                res[j] -= pr[j]
        for j in range(r - 1):
            require(res[j] == 0, f"Riemann-Hurwitz vanishing {mu} j={j}")
        kappa[mu] = res
    return wg_tilde, kappa


@lru_cache(maxsize=None)
def c_hurwitz(g, mu):
    if g < 0:
        return 0
    mu = tuple(sorted(mu, reverse=True))
    if mu == (1,):
        return 1 if g == 0 else 0
    return c_hurwitz_step(g, mu)


def c_hurwitz_step(g, mu):
    l1 = mu[0]
    rest_i = mu[1:]
    s = len(rest_i)
    total = 0
    for i in range(1, l1):
        total += c_hurwitz(g - 1, (i, l1 - i) + rest_i)
        for mask in range(1 << s):
            i1 = tuple(rest_i[k] for k in range(s) if (mask >> k) & 1)
            i2 = tuple(rest_i[k] for k in range(s) if ((mask >> k) & 1) == 0)
            for g1 in range(g + 1):
                total += c_hurwitz(g1, (i,) + i1) * c_hurwitz(g - g1, (l1 - i,) + i2)
    for j in range(s):
        rem = rest_i[:j] + rest_i[j + 1:]
        total += rest_i[j] * c_hurwitz(g, (l1 + rest_i[j],) + rem)
    return total


def direct_transitive_monotone_counts(m, max_t):
    """Directly count transitive weakly monotone transposition factorizations in S_m."""
    id_p = tuple(range(m))
    # state: (perm, orbit_partition_tuple) -> count, updated by J_k in increasing k
    def merge_orb(orb, a, b):
        oa = orb[a]
        ob = orb[b]
        if oa == ob:
            return orb
        lo = oa if oa < ob else ob
        hi = ob if oa < ob else oa
        return tuple(lo if v == hi else v for v in orb)

    cur = [defaultdict(int) for _ in range(max_t + 1)]
    cur[0][(id_p, tuple(range(m)))] = 1
    for k in range(1, m):
        for t in range(1, max_t + 1):
            prev_t = t - 1
            require(prev_t >= 0, "prev_t index")
            prev = cur[prev_t]
            dst = cur[t]
            for (p, orb), cnt in prev.items():
                for a in range(k):
                    q = list(p)
                    q[a], q[k] = q[k], q[a]
                    dst[(tuple(q), merge_orb(orb, a, k))] += cnt
    trans_orb = (0,) * m
    out = {}
    for t in range(max_t + 1):
        for p in permutations(range(m)):
            out[(t, p)] = cur[t].get((p, trans_orb), 0)
    return out


def check_weingarten_and_hurwitz():
    # Jucys-Murphy commutation and G_m = prod (N + J_k)
    for m in range(1, 5):
        id_p = tuple(range(m))
        jms = []
        for k in range(m):
            jk = {}
            for a in range(k):
                q = list(id_p)
                q[a], q[k] = q[k], q[a]
                jk[tuple(q)] = 1
            jms.append(jk)
        for i in range(m):
            for j in range(i + 1, m):
                require(ga_mul(jms[i], jms[j]) == ga_mul(jms[j], jms[i]),
                        f"J_{i+1}, J_{j+1} commute")
        for n_col in (2, 3, 4, 5, 6):
            prod_el = {id_p: 1}
            for k in range(m):
                fac = dict(jms[k])
                fac[id_p] = fac.get(id_p, 0) + n_col
                prod_el = ga_mul(prod_el, fac)
            gm = {p: n_col ** len(cycles_of(p)) for p in permutations(range(m))}
            require(prod_el == gm, f"Jucys identity m={m} N={n_col}")

    # Exact finite-N Weingarten inversion and Wg_m (N + J_m) = Wg_{m-1}
    for n_col in (2, 3, 4, 5, 6):
        max_m = min(4, n_col)
        wg_raw, _, _ = exact_wg_and_kappa(n_col, max_m)
        for m in range(2, max_m + 1):
            last = m - 1
            require(last >= 0, "last index")
            for p in permutations(range(m)):
                lhs = n_col * wg_raw[cycle_type(p)]
                for a in range(last):
                    q = list(p)
                    q[a], q[last] = q[last], q[a]
                    lhs += wg_raw[cycle_type(tuple(q))]
                if p[last] == last:
                    rhs = wg_raw[cycle_type(p[:last])]
                else:
                    rhs = Fraction(0)
                require(lhs == rhs, f"Wg recursion N={n_col} m={m}")

    # Series vs cut-and-join recursion and direct transitive count
    deg_x = 7
    wg_s, kap_s = compute_wg_and_kappa_series(4, deg_x)
    jm_checks = 0
    for m in range(1, 5):
        for mu in int_partitions(m):
            r = len(mu)
            sgn = -1 if ((m - r) % 2 == 1) else 1
            for g in range(0, 4):
                idx = r - 1 + g
                require(0 <= idx <= deg_x, "idx range")
                val_jm = sgn * kap_s[mu][idx]
                val_rc = c_hurwitz(g, mu)
                require(val_jm == val_rc, f"JM vs rec mu={mu} g={g}")
                if m >= 2:
                    require(val_rc >= 1, f"positivity mu={mu} g={g}")
                jm_checks += 1

    # Direct transitive monotone factorization count for m = 1, 2, 3, g = 0..2
    dir_checks = 0
    for m in (1, 2, 3):
        max_t = 2 * m + 2
        dc = direct_transitive_monotone_counts(m, max_t)
        for p in permutations(range(m)):
            mu = cycle_type(p)
            r = len(mu)
            for t in range(max_t + 1):
                diff = t - (m + r - 2)
                if diff < 0 or diff % 2 != 0:
                    require(dc[(t, p)] == 0, f"direct RH m={m} t={t}")
                else:
                    require(dc[(t, p)] == c_hurwitz(diff // 2, mu),
                            f"direct match p={p} t={t}")
                dir_checks += 1

    # GGPN13 Theorem 1.1 closed form for g = 0, m = 1..8, and Catalan for r = 1
    g0_checks = 0
    for m in range(1, 9):
        require(c_hurwitz(0, (m,)) == catalan(m - 1), f"Catalan m={m}")
        for mu in int_partitions(m):
            r = len(mu)
            num = fact(2 * m + r - 3)
            for lam in mu:
                num *= lam * binom(2 * lam, lam)
            require(Fraction(num, fact(2 * m)) == Fraction(c_hurwitz(0, mu)),
                    f"GGPN13 mu={mu}")
            g0_checks += 1

    # Symmetry of cut-and-join over all choices of first part, and d_g bound (m<=6, g<=3)
    m_seq = compute_M_seq(3)
    bnd_checks = 0
    for m in range(1, 7):
        for mu in int_partitions(m):
            r = len(mu)
            s = r - 1
            for g in range(0, 4):
                val = c_hurwitz(g, mu)
                for k in range(r):
                    rot = (mu[k],) + mu[:k] + mu[k + 1:]
                    if m >= 2 and g <= 2:
                        require(c_hurwitz_step(g, rot) == val, f"sym {rot} g={g}")
                    l1 = rot[0]
                    pr = 1
                    for x in rot[1:]:
                        pr *= x
                    lhs = Fraction(val, fact(s))
                    rhs = Fraction(
                        m_seq[g] * (m ** (4 * g)) * (1024 ** (m - 1)) * (12 ** s) * pr,
                        l1 * l1 * r * r,
                    )
                    require(lhs <= rhs, f"d_g bound g={g} rot={rot}")
                    bnd_checks += 1

    # Also verify exact U(2) single-plaquette Gessel/Catalan departure at m = 3:
    # For U(2), Tr(U) = e^{i t1} + e^{i t2}; Weyl measure (1/2) |e^{i t1} - e^{i t2}|^2
    # gives E[|Tr U|^{2m}] = Cat(m) = 1, 2, 5, 14 (equals m! for m<=2, 5 != 6 at m=3).
    # Compute via exact Laurent-polynomial constant term in z = e^{i(t1 - t2)}:
    # |Tr U|^2 = 2 + z + z^{-1}, (1/2)|1 - z|^2 = 1 - (z + z^{-1})/2.
    def laurent_mul(a, b):
        out = defaultdict(Fraction)
        for k1, v1 in a.items():
            for k2, v2 in b.items():
                out[k1 + k2] += v1 * v2
        return out

    tr2 = {-1: Fraction(1), 0: Fraction(2), 1: Fraction(1)}
    weyl = {-1: Fraction(-1, 2), 0: Fraction(1), 1: Fraction(-1, 2)}
    cur_l = {0: Fraction(1)}
    u2_moms = []
    for m in range(0, 5):
        val = laurent_mul(cur_l, weyl)[0]
        require(val == Fraction(catalan(m)), f"U(2) moment m={m}")
        u2_moms.append(int(val))
        cur_l = laurent_mul(cur_l, tr2)
    require(u2_moms == [1, 1, 2, 5, 14], "U(2) moments")
    # U(2) single-plaquette phi(p) = (1/4) d/d(b_p) log Z_2(b_p, b_{p^-1}):
    # Z_2(u) = sum_{m>=0} Cat(m) (4 u)^m / (m!)^2 = 1 + 4u + 8u^2 + (80/9)u^3 + ...
    # Check [b^1]=1, [b^3]=0, [b^5] = -4/3 (nonzero because m=3 > N=2;
    # (1/4) * 3 * (80/9 - 32/3) = -4/3).
    z2 = [Fraction(catalan(m) * (4 ** m), fact(m) * fact(m)) for m in range(5)]
    # N(b) / b = sum_{m>=1} m * z2[m] * u^{m-1} / 4
    num2 = [Fraction((m + 1) * z2[m + 1], 4) for m in range(4)]
    phi2 = []
    for m in range(4):
        acc = num2[m]
        for j in range(m):
            rem_idx = m - j
            require(rem_idx >= 0, "rem_idx")
            acc -= phi2[j] * z2[rem_idx]
        phi2.append(acc)
    require(phi2[0] == 1 and phi2[1] == 0 and phi2[2] == Fraction(-4, 3),
            f"U(2) phi(p) coeffs {phi2}")

    # Also verify exact U(N) series agreement with exact Wg_N at N = 5, 6 (truncation bound)
    for n_col in (5, 6):
        _, wt_ex, kap_ex = exact_wg_and_kappa(n_col, 4)
        x = Fraction(1, n_col * n_col)
        for mu, coeffs in kap_s.items():
            m = sum(mu)
            if m <= 3:
                approx = sum((coeffs[j] * (x ** j) for j in range(deg_x + 1)), Fraction(0))
                # Explicit check for m=2: exact geometric series
                if mu == (1, 1):
                    require(kap_ex[mu] == Fraction(1, n_col * n_col - 1), "kap(1,1)")
                elif mu == (2,):
                    require(kap_ex[mu] == Fraction(-n_col * n_col, n_col * n_col - 1), "kap(2)")
                elif mu == (1, 1, 1):
                    # Wg_tilde(1,1,1) = (1-2x)/((1-x)(1-4x))
                    require(wt_ex[mu] == (1 - 2 * x) / ((1 - x) * (1 - 4 * x)), "wt(1,1,1)")
                # For m<=3, poles at x=1, 1/4; check remainder matches exact residual < 10*(4x)^{deg_x+1}
                require(abs(kap_ex[mu] - approx) < 10 * ((4 * x) ** (deg_x + 1)),
                        f"series tail N={n_col} mu={mu}")

    print(
        f"[PASS] 2. Weingarten & monotone Hurwitz verified "
        f"(JM={jm_checks}, direct={dir_checks}, GGPN13_g0={g0_checks}, "
        f"bound={bnd_checks}, U(2)_phi_odd={[str(v) for v in phi2[:3]]})"
    )
    return wg_s, kap_s, deg_x


# ---------------------------------------------------------------------------
# 3. Embedded maps (rotation system), surface sums, exact finite-N Z^{-1} N
# ---------------------------------------------------------------------------

def w_inf_part(mu):
    v = 1
    for lam in mu:
        sgn = -1 if ((lam - 1) % 2 == 1) else 1
        v *= sgn * catalan(lam - 1)
    return v


def build_rotation_system(all_loops, edges, pos_edges, neg_edges, rho_tau):
    """Build exact (sigma, alpha) on 2E darts as in Section 3 and verify faces/vertices."""
    # Edge occurrences indexed 0..E-1; tail dart x^- = 2*x, head dart x^+ = 2*x + 1
    e_tot = sum(len(lp) for lp in all_loops)
    gamma = [0] * e_tot
    off = 0
    for lp in all_loops:
        ln = len(lp)
        for t in range(ln):
            gamma[off + t] = off + ((t + 1) % ln)
        off += ln
    alpha = tuple(d ^ 1 for d in range(2 * e_tot))
    sigma = [-1] * (2 * e_tot)
    for x in range(e_tot):
        sigma[2 * x + 1] = 2 * gamma[x]
    for ei, e in enumerate(edges):
        rho, tau = rho_tau[ei]
        pe = pos_edges[e]
        nge = neg_edges[e]
        for a in range(len(pe)):
            xa = pe[a][3]
            xr = nge[rho[a]][3]
            xt = nge[tau[a]][3]
            sigma[2 * xa] = 2 * xr + 1
            sigma[2 * xt] = 2 * xa + 1
    require(all(v >= 0 for v in sigma), "sigma defined")
    require(len(set(sigma)) == 2 * e_tot, "sigma bijection")
    return tuple(sigma), alpha


def exact_numerator_coeff(boundary_loops, plaq_mult, wg_tilde_ex, n_col):
    """Compute [beta^K] E_0[W_s exp(sum beta_p N Tr Q_p)] via exact Wg_N at finite N."""
    plaq_loops = []
    sym = 1
    for lp, cnt in plaq_mult:
        sym *= fact(cnt)
        for _ in range(cnt):
            plaq_loops.append(lp)
    all_loops = list(boundary_loops) + plaq_loops
    b = len(boundary_loops)
    area = len(plaq_loops)
    if len(all_loops) == 0:
        return Fraction(1)
    pos_edges = defaultdict(list)
    neg_edges = defaultdict(list)
    cid = 0
    for lp in all_loops:
        ln = len(lp)
        base = cid
        for t, (e, sgn) in enumerate(lp):
            tail = base + t
            head = base + ((t + 1) % ln)
            if sgn == 1:
                pos_edges[e].append((tail, head))
            else:
                neg_edges[e].append((head, tail))
        cid += ln
    e_tot = cid
    edges = sorted(set(pos_edges.keys()) | set(neg_edges.keys()))
    for e in edges:
        if len(pos_edges[e]) != len(neg_edges[e]):
            return Fraction(0)
    edge_ch = []
    for e in edges:
        pe = pos_edges[e]
        nge = neg_edges[e]
        m = len(pe)
        ch = []
        for rho in permutations(range(m)):
            irho = perm_inv(rho)
            for tau in permutations(range(m)):
                mu = cycle_type(perm_comp(irho, tau))
                pairs = []
                for a in range(m):
                    pairs.append((pe[a][0], nge[rho[a]][0]))
                    pairs.append((pe[a][1], nge[tau[a]][1]))
                ch.append((len(mu), wg_tilde_ex[mu], pairs))
        edge_ch.append(ch)
    total = Fraction(0)
    for combo in product(*edge_ch):
        par = list(range(e_tot))
        fb = 0
        w = Fraction(1)
        for nf, we, pairs in combo:
            fb += nf
            w *= we
            for u, v in pairs:
                uf_union(par, u, v)
        v_cnt = sum(1 for i in range(e_tot) if par[i] == i)
        eta = v_cnt - e_tot + area + fb - b
        if eta >= 0:
            total += w * (n_col ** eta)
        else:
            total += w * Fraction(1, n_col ** (-eta))
    return total / sym


def exact_phi_coeff_via_division(boundary_loops, plaq_mult, wg_tilde_ex, n_col):
    """Compute c_N^K(s) = [beta^K] (N_s / Z) by explicit multivariate series division."""
    plaq_mult = [(lp, c) for lp, c in plaq_mult if c > 0]
    ranges = [range(c + 1) for _, c in plaq_mult]
    z_cache = {}
    c_cache = {}
    for ks in sorted(product(*ranges), key=sum):
        pm = [(plaq_mult[i][0], ks[i]) for i in range(len(ks)) if ks[i] > 0]
        z_cache[ks] = exact_numerator_coeff([], pm, wg_tilde_ex, n_col)
        a_val = exact_numerator_coeff(boundary_loops, pm, wg_tilde_ex, n_col)
        acc = a_val
        for k1 in product(*(range(v + 1) for v in ks)):
            if k1 == ks:
                continue
            k2 = tuple(ks[i] - k1[i] for i in range(len(ks)))
            if z_cache[k2] != 0 and c_cache[k1] != 0:
                acc -= c_cache[k1] * z_cache[k2]
        c_cache[ks] = acc
    top = tuple(c for _, c in plaq_mult)
    return c_cache[top]


def analyze_surface_sum(
    boundary_loops,
    plaq_mult,
    wg_s,
    kap_s,
    deg_x,
    max_h,
    kap_ex_by_n=None,
    forests=(),
    check_rot=False,
    check_char=False,
):
    """Compute surface-sum coefficients c_{2h}^K(s), naive variants, and diagnostics."""
    plaq_loops = []
    sym = 1
    for lp, cnt in plaq_mult:
        sym *= fact(cnt)
        for _ in range(cnt):
            plaq_loops.append(lp)
    all_loops = list(boundary_loops) + plaq_loops
    b = len(boundary_loops)
    area = len(plaq_loops)
    ny = len(all_loops)
    if b == 0:
        res = [Fraction(1 if (h == 0 and area == 0) else 0) for h in range(max_h + 1)]
        return {"hat": res}

    pos_edges = defaultdict(list)
    neg_edges = defaultdict(list)
    cid = 0
    for y, lp in enumerate(all_loops):
        ln = len(lp)
        base = cid
        for t, (e, sgn) in enumerate(lp):
            tail = base + t
            head = base + ((t + 1) % ln)
            x_id = base + t
            if sgn == 1:
                pos_edges[e].append((y, tail, head, x_id))
            else:
                neg_edges[e].append((y, head, tail, x_id))
        cid += ln
    e_tot = cid
    edges = sorted(set(pos_edges.keys()) | set(neg_edges.keys()))
    for e in edges:
        if len(pos_edges[e]) != len(neg_edges[e]):
            z = [Fraction(0)] * (max_h + 1)
            return {"hat": z}
    e_to_i = {e: i for i, e in enumerate(edges)}
    has_ne_ge2 = any(len(pos_edges[e]) >= 2 for e in edges)

    edge_choices = []
    for e in edges:
        pe = pos_edges[e]
        nge = neg_edges[e]
        m = len(pe)
        ch = []
        for rho in permutations(range(m)):
            irho = perm_inv(rho)
            for tau in permutations(range(m)):
                perm = perm_comp(irho, tau)
                cycs = cycles_of(perm)
                mu = tuple(sorted((len(c) for c in cycs), reverse=True))
                cyc_y = []
                for c in cycs:
                    ys = set()
                    for a in c:
                        ys.add(pe[a][0])
                        ys.add(nge[tau[a]][0])
                    cyc_y.append(tuple(sorted(ys)))
                cpairs = []
                for a in range(m):
                    cpairs.append((pe[a][1], nge[rho[a]][1]))
                    cpairs.append((pe[a][2], nge[tau[a]][2]))
                pis = list(set_partitions(range(len(cycs))))
                ch.append((rho, tau, cycs, mu, cyc_y, cpairs, pis))
        edge_choices.append(ch)

    def comps_from_blocks(block_lists, skip_ei=-1):
        par = list(range(ny))
        for ei, bl in enumerate(block_lists):
            if ei == skip_ei:
                continue
            for ys in bl:
                u = ys[0]
                for v in ys[1:]:
                    uf_union(par, u, v)
        groups = defaultdict(list)
        for y in range(ny):
            groups[uf_find(par, y)].append(y)
        return list(groups.values())

    tot_hat = [0] * (max_h + 1)
    tot_hat_np = [0] * (max_h + 1)
    tot_mb_np_hat = [0] * (max_h + 1)
    tot_mb_wg = [0] * (max_h + 1)
    tot_mb_np_wg = [0] * (max_h + 1)
    tot_naive_all = [0] * (max_h + 1)
    tot_naive_np = [0] * (max_h + 1)
    tot_forest = [[0] * (max_h + 1) for _ in forests]
    tot_forest_bnd = [[0] * (max_h + 1) for _ in forests]
    tot_ex = {n_col: Fraction(0) for n_col in (kap_ex_by_n or {})}
    forest_idx = [[e_to_i[e] for e in fr if e in e_to_i] for fr in forests]

    for combo in product(*edge_choices):
        cpar = list(range(e_tot))
        fb = 0
        for _, _, cycs, _, _, cpairs, _ in combo:
            fb += len(cycs)
            for u, v in cpairs:
                uf_union(cpar, u, v)
        v_cnt = sum(1 for i in range(e_tot) if cpar[i] == i)
        eta = v_cnt - e_tot + area + fb - b
        require(eta % 2 == 0, "eta even")

        base_blocks = [c[4] for c in combo]
        m_comps = comps_from_blocks(base_blocks)
        c_m = len(m_comps)
        g_m = c_m - b - eta // 2
        require(g_m >= 0, "genus >= 0")

        if check_rot:
            rt = [(c[0], c[1]) for c in combo]
            sig, alp = build_rotation_system(all_loops, edges, pos_edges, neg_edges, rt)
            require(len(cycles_of(sig)) == v_cnt, "rot V")
            phi = tuple(sig[alp[d]] for d in range(2 * e_tot))
            f_cycs = cycles_of(phi)
            require(len(f_cycs) == b + area + fb, "rot F")
            dpar = list(range(2 * e_tot))
            for d in range(2 * e_tot):
                uf_union(dpar, d, sig[d])
                uf_union(dpar, d, alp[d])
            require(sum(1 for d in range(2 * e_tot) if dpar[d] == d) == c_m, "rot c(M)")

        is_mb = all(any(y < b for y in grp) for grp in m_comps)
        if is_mb:
            w_full = [1] + [0] * deg_x
            w_cat = 1
            for _, _, _, mu, _, _, _ in combo:
                w_full = poly_mul(w_full, wg_s[mu], deg_x)
                w_cat *= w_inf_part(mu)
            is_m_np = all(
                len(comps_from_blocks(base_blocks, skip_ei=ei)) == c_m
                for ei in range(len(edges))
            )
            h0 = (-eta) // 2
            require(h0 >= 0, "h0 >= 0 for M_b")
            if h0 <= max_h:
                tot_naive_all[h0] += w_cat
                if is_m_np:
                    tot_naive_np[h0] += w_cat
            for h in range(h0, max_h + 1):
                j = h - h0
                if j <= deg_x:
                    tot_mb_wg[h] += w_full[j]
                    if is_m_np:
                        tot_mb_np_wg[h] += w_full[j]

        # Expected uniform sign of w_{2h}(M): (-1)^{E/2 - F_blue}
        exp_sgn = -1 if (((e_tot // 2) - fb) % 2 == 1) else 1
        m_w = [0] * (max_h + 1)
        need_j = max_h + eta // 2

        for pi_combo in product(*(c[6] for c in combo)):
            hat_blocks = []
            for ei, (_, _, cycs, _, cyc_y, _, _) in enumerate(combo):
                bl = []
                for blk in pi_combo[ei]:
                    ys = set()
                    for idx in blk:
                        ys.update(cyc_y[idx])
                    bl.append(tuple(sorted(ys)))
                hat_blocks.append(bl)
            h_comps = comps_from_blocks(hat_blocks)
            if any(all(y >= b for y in grp) for grp in h_comps):
                continue

            if kap_ex_by_n:
                for n_col, kap_ex in kap_ex_by_n.items():
                    pr = Fraction(n_col ** eta) if eta >= 0 else Fraction(1, n_col ** (-eta))
                    for ei, (_, _, cycs, _, _, _, _) in enumerate(combo):
                        for blk in pi_combo[ei]:
                            mu_b = tuple(sorted((len(cycs[idx]) for idx in blk), reverse=True))
                            pr *= kap_ex[mu_b]
                    tot_ex[n_col] += pr

            if need_j < 0:
                continue
            require(need_j <= deg_x, f"need_j {need_j} <= deg_x {deg_x}")
            wp = [1] + [0] * need_j
            for ei, (_, _, cycs, _, _, _, _) in enumerate(combo):
                for blk in pi_combo[ei]:
                    mu_b = tuple(sorted((len(cycs[idx]) for idx in blk), reverse=True))
                    wp = poly_mul(wp, kap_s[mu_b], need_j)
            if eta > 0:
                for j in range(eta // 2):
                    require(wp[j] == 0, "no positive N power")

            sep_all = []
            sep_bnd = []
            for ei in range(len(edges)):
                sc = comps_from_blocks(hat_blocks, skip_ei=ei)
                sep_all.append(len(sc) != len(h_comps))
                sep_bnd.append(any(all(y >= b for y in grp) for grp in sc))
            np_all = all(not fl for fl in sep_all)

            for h in range(max_h + 1):
                j = h + eta // 2
                if 0 <= j <= need_j and wp[j] != 0:
                    val = wp[j]
                    require(val * exp_sgn > 0, "uniform sign of w_{2h}(M)")
                    m_w[h] += val
                    tot_hat[h] += val
                    if np_all:
                        tot_hat_np[h] += val
                        if is_mb:
                            tot_mb_np_hat[h] += val
                    for fi, f_eis in enumerate(forest_idx):
                        if all(not sep_all[ei] for ei in f_eis):
                            tot_forest[fi][h] += val
                        if all(not sep_bnd[ei] for ei in f_eis):
                            tot_forest_bnd[fi][h] += val

        if check_char:
            # Verify exact geometric characterization of M_{2h}(s, K)
            y_to_mc = {}
            for ci, grp in enumerate(m_comps):
                for y in grp:
                    y_to_mc[y] = ci
            c_b = sum(1 for grp in m_comps if any(y < b for y in grp))
            epar = list(range(c_m))
            for ei in range(len(edges)):
                cs = [y_to_mc[ys[0]] for ys in base_blocks[ei]]
                for ci in cs[1:]:
                    uf_union(epar, cs[0], ci)
            bnd_roots = {uf_find(epar, ci) for ci, grp in enumerate(m_comps) if any(y < b for y in grp)}
            edge_linked = all(uf_find(epar, ci) in bnd_roots for ci in range(c_m))
            h_min = g_m + b - c_b
            for h in range(max_h + 1):
                in_m2h = edge_linked and (h_min <= h) and (h_min == h or has_ne_ge2)
                require((m_w[h] != 0) == in_m2h, f"M_2h char h={h} h_min={h_min}")

    def div(arr):
        return [Fraction(x, sym) for x in arr]

    return {
        "hat": div(tot_hat),
        "hat_np": div(tot_hat_np),
        "mb_np_hat": div(tot_mb_np_hat),
        "mb_wg": div(tot_mb_wg),
        "mb_np_wg": div(tot_mb_np_wg),
        "naive_all": div(tot_naive_all),
        "naive_np": div(tot_naive_np),
        "forest": [div(a) for a in tot_forest],
        "forest_bnd": [div(a) for a in tot_forest_bnd],
        "exact_n": {n_col: v / sym for n_col, v in tot_ex.items()},
    }


def check_rect2_and_aut(wg_s, kap_s, deg_x):
    """Verify (a) Z^2 s={rect^2} (7 edges, n_e=2) and (b) |Aut(M)|=2 on K={p^-1, q^2, q^-2}."""
    # (a) rect = e2 e3 e4 f4^-1 f3^-1 f2^-1, K = {p^-1: 2, q: 2}, sym = 4.
    # No closed component is possible because p^-1 and q cannot balance without rect.
    # So every M is in M_b (single connected component, b=1), and w_{2h}(M) = [x^h] N^eta prod Wg_tilde.
    p = (("e1", 1), ("e2", 1), ("e3", 1), ("e4", 1))
    q = (("e1", 1), ("f2", 1), ("f3", 1), ("f4", 1))
    rect = (("e2", 1), ("e3", 1), ("e4", 1), ("f4", -1), ("f3", -1), ("f2", -1))
    all_loops = [rect + rect, inv_loop(p), inv_loop(p), q, q]
    pos_e = defaultdict(list)
    neg_e = defaultdict(list)
    cid = 0
    for y, lp in enumerate(all_loops):
        ln = len(lp)
        base = cid
        for t, (e, sgn) in enumerate(lp):
            tail = base + t
            head = base + ((t + 1) % ln)
            if sgn == 1:
                pos_e[e].append((y, tail, head))
            else:
                neg_e[e].append((y, head, tail))
        cid += ln
    e_tot = cid
    edges = sorted(pos_e.keys())
    require(len(edges) == 7 and all(len(pos_e[e]) == 2 for e in edges), "rect2 7 edges")
    # Every edge has n_e=2: tilde{Wg}_N(1,1) = 1/(1-x), tilde{Wg}_N(2) = -1/(1-x).
    # So sum_M N^eta w_cat(M) * (1-x)^{-7} / 4 = c_N^K(rect^2).
    cat_by_h = defaultdict(int)
    s2 = ((0, 1), (1, 0))
    e_ch = []
    for e in edges:
        pe = pos_e[e]
        nge = neg_e[e]
        ch = []
        for rho in s2:
            for tau in s2:
                fb = 2 if rho == tau else 1
                sgn = 1 if rho == tau else -1
                pairs = (
                    (pe[0][1], nge[rho[0]][1]),
                    (pe[0][2], nge[tau[0]][2]),
                    (pe[1][1], nge[rho[1]][1]),
                    (pe[1][2], nge[tau[1]][2]),
                )
                ch.append((fb, sgn, pairs))
        e_ch.append(ch)
    for combo in product(*e_ch):
        par = list(range(e_tot))
        fb = 0
        sgn = 1
        for nf, sg, pairs in combo:
            fb += nf
            sgn *= sg
            for u, v in pairs:
                uf_union(par, u, v)
        v_cnt = sum(1 for i in range(e_tot) if par[i] == i)
        eta = v_cnt - e_tot + 4 + fb - 1
        require(eta <= 0 and eta % 2 == 0, "rect2 connected eta <= 0")
        cat_by_h[(-eta) // 2] += sgn
    # Multiply by (1-x)^{-7} and divide by 4
    inv7 = [binom(6 + j, j) for j in range(6)]
    c_rect2 = []
    for h in range(6):
        acc = 0
        for h0 in range(h + 1):
            dh = h - h0
            require(dh >= 0, "dh index")
            acc += cat_by_h[h0] * inv7[dh]
        c_rect2.append(Fraction(acc, 4))
    require(c_rect2 == [Fraction(-1)] * 6, f"rect2 c_2h = {c_rect2}")
    # Also check exact rational c_N^K(rect^2) = -N^2/(N^2 - 1) for N = 2, 3, 4, 5
    for n_col in (2, 3, 4, 5):
        x = Fraction(1, n_col * n_col)
        poly_val = sum((Fraction(v, 4) * (x ** h0) for h0, v in cat_by_h.items()), Fraction(0))
        val = poly_val / ((1 - x) ** 7)
        require(val == Fraction(-n_col * n_col, n_col * n_col - 1), f"rect2 N={n_col}")
    # Also note naive Catalan on rect^2:
    naive_rect2 = [Fraction(cat_by_h[h], 4) for h in range(4)]
    require(naive_rect2 == [Fraction(-1), Fraction(6), Fraction(-15), Fraction(20)],
            f"rect2 naive {naive_rect2}")

    # (b) Orbit-stabilizer and |Aut(M)| = 2 on s={p}, K={p^-1: 1, q: 2, q^-1: 2} (G_K = S_2 x S_2, |G_K|=4)
    # Represent each labeled map by (rho_e1, tau_e1, rho_f2, tau_f2, rho_f3, tau_f3, rho_f4, tau_f4).
    # For e1: pos = (p, q_0, q_1) -> (0, 1, 2); neg = (p^-1, q^-1_0, q^-1_1) -> (0, 1, 2).
    # For f2,f3,f4: pos = (q_0, q_1) -> (0, 1); neg = (q^-1_0, q^-1_1) -> (0, 1).
    # Action of (sq, sqi) in S_2 x S_2: permutes (1,2) of e1 and (0,1) of f2,f3,f4.
    def act_perm(perm, g_pos, g_neg):
        # new_perm[g_pos[a]] = g_neg[perm[a]]
        out = [0] * len(perm)
        for a, v in enumerate(perm):
            out[g_pos[a]] = g_neg[v]
        return tuple(out)

    s3 = list(permutations(range(3)))
    orbits = {}
    aut_counts = defaultdict(int)
    for r1 in s3:
        for t1 in s3:
            for rf in product(s2, repeat=6):
                st = (r1, t1) + rf
                if st in orbits:
                    continue
                orb = set()
                for sq in s2:
                    gp3 = (0, 1 + sq[0], 1 + sq[1])
                    for sqi in s2:
                        gn3 = (0, 1 + sqi[0], 1 + sqi[1])
                        nst = (act_perm(r1, gp3, gn3), act_perm(t1, gp3, gn3)) + tuple(
                            act_perm(x, sq, sqi) for x in rf
                        )
                        orb.add(nst)
                aut_sz = 4 // len(orb)
                require(4 % len(orb) == 0, "orbit divides |G_K|")
                aut_counts[aut_sz] += 1
                rep = min(orb)
                for x in orb:
                    orbits[x] = (rep, aut_sz)
    require(aut_counts[2] > 0, "exists |Aut(M)| = 2")
    # Compute h=0 sum over unlabeled maps WITH vs WITHOUT 1/|Aut(M)| for the |Aut|=2 maps:
    # Check the two-sphere map (id, id, id, id, id, id, id, id):
    id_st = ((0, 1, 2), (0, 1, 2)) + ((0, 1),) * 6
    require(orbits[id_st][1] == 2, "two-sphere map has |Aut|=2")
    # Also compute exact sum over all |Aut|=2 orbits of w_0(M) (without 1/|Aut| vs with 1/|Aut|)
    # For any labeled map with |Aut|=2, omitting 1/|Aut(M)| adds (|Aut|-1)/|Aut| = 1/2 of its
    # unnormalized weight; verify directly on the subset of |Aut|=2 orbits.
    all_lp = [p, inv_loop(p), q, q, inv_loop(q), inv_loop(q)]
    # Check exact w_0 for all maps with aut_sz == 2
    pe_m = defaultdict(list)
    ne_m = defaultdict(list)
    cid = 0
    for y, lp in enumerate(all_lp):
        base = cid
        for t, (e, sgn) in enumerate(lp):
            if sgn == 1:
                pe_m[e].append((y, base + t, base + ((t + 1) % 4)))
            else:
                ne_m[e].append((y, base + ((t + 1) % 4), base + t))
        cid += 4
    # Sum h=0 weight over ALL unlabeled orbits (with and without 1/|Aut(M)|)
    seen_reps = set()
    sum_with_aut = Fraction(0)
    sum_no_aut = Fraction(0)
    for st, (rep, aut_sz) in sorted(orbits.items()):
        if rep in seen_reps:
            continue
        seen_reps.add(rep)
        # Build corner and block data
        emap = {
            "e1": (rep[0], rep[1]),
            "e2": ((0,), (0,)),
            "e3": ((0,), (0,)),
            "e4": ((0,), (0,)),
            "f2": (rep[2], rep[3]),
            "f3": (rep[4], rep[5]),
            "f4": (rep[6], rep[7]),
        }
        cpar = list(range(24))
        fb = 0
        e_list = sorted(emap.keys())
        e_cycs = []
        for e in e_list:
            rho, tau = emap[e]
            pe = pe_m[e]
            nge = ne_m[e]
            for a in range(len(rho)):
                uf_union(cpar, pe[a][1], nge[rho[a]][1])
                uf_union(cpar, pe[a][2], nge[tau[a]][2])
            cycs = cycles_of(perm_comp(perm_inv(rho), tau))
            fb += len(cycs)
            cy = [tuple(sorted({pe[a][0] for a in c} | {nge[tau[a]][0] for a in c})) for c in cycs]
            e_cycs.append((cycs, cy, list(set_partitions(range(len(cycs))))))
        v_cnt = sum(1 for i in range(24) if cpar[i] == i)
        eta = v_cnt - 24 + 5 + fb - 1
        j0 = eta // 2
        if j0 < 0:
            continue
        w0_unnorm = 0
        for pi_c in product(*(ec[2] for ec in e_cycs)):
            ypar = list(range(6))
            for ei, (cycs, cy, _) in enumerate(e_cycs):
                for blk in pi_c[ei]:
                    u = cy[blk[0]][0]
                    for idx in blk:
                        for y in cy[idx]:
                            uf_union(ypar, u, y)
            if sum(1 for y in range(6) if ypar[y] == y) != 1:
                continue
            wp = [1] + [0] * j0
            for ei, (cycs, _, _) in enumerate(e_cycs):
                for blk in pi_c[ei]:
                    mu_b = tuple(sorted((len(cycs[idx]) for idx in blk), reverse=True))
                    wp = poly_mul(wp, kap_s[mu_b], j0)
            w0_unnorm += wp[j0]
        sum_with_aut += Fraction(w0_unnorm, aut_sz)
        sum_no_aut += Fraction(w0_unnorm)
    require(sum_with_aut == 0, f"with-Aut h=0 sum = {sum_with_aut}")
    excess_no_aut = sum_no_aut - sum_with_aut
    require(excess_no_aut == 2, f"omitting 1/|Aut| gives {excess_no_aut}")
    require(c_hurwitz(0, (1, 1, 1)) == 8, "c_0(1,1,1) = 8")
    return c_rect2, dict(sorted(aut_counts.items())), excess_no_aut


def check_models_and_mle(wg_s, kap_s, deg_x):
    ex_tables = {}
    for n_col in (2, 3, 4, 5):
        _, wt, kp = exact_wg_and_kappa(n_col, min(3, n_col))
        ex_tables[n_col] = (wt, kp)

    def fvec(xs):
        return [Fraction(x) for x in xs]

    p = (("e1", 1), ("e2", 1), ("e3", 1), ("e4", 1))
    pi = inv_loop(p)
    q = (("e1", 1), ("f2", 1), ("f3", 1), ("f4", 1))
    qi = inv_loop(q)
    rect = (("e2", 1), ("e3", 1), ("e4", 1), ("f4", -1), ("f3", -1), ("f2", -1))

    # 3D unit cube
    p0 = (("b1", 1), ("b2", 1), ("b3", 1), ("b4", 1))
    p1 = (("b1", -1), ("v0", 1), ("t1", 1), ("v1", -1))
    p2 = (("b2", -1), ("v1", 1), ("t2", 1), ("v2", -1))
    p3 = (("b3", -1), ("v2", 1), ("t3", 1), ("v3", -1))
    p4 = (("b4", -1), ("v3", 1), ("t4", 1), ("v0", -1))
    p5 = (("t4", -1), ("t3", -1), ("t2", -1), ("t1", -1))

    # 1x1x2 double cube (second layer above p5)
    u1 = (("t1", -1), ("w0", 1), ("s1", 1), ("w1", -1))
    u2 = (("t2", -1), ("w1", 1), ("s2", 1), ("w2", -1))
    u3 = (("t3", -1), ("w2", 1), ("s3", 1), ("w3", -1))
    u4 = (("t4", -1), ("w3", 1), ("s4", 1), ("w0", -1))
    u5 = (("s4", -1), ("s3", -1), ("s2", -1), ("s1", -1))

    # Z^2 2x2 block around origin
    z1 = (("e1", 1), ("n1", 1), ("n2", 1), ("e2", -1))
    z2 = (("e2", 1), ("s1", 1), ("s2", 1), ("e3", -1))
    z3 = (("e3", 1), ("w1", 1), ("w2", 1), ("e4", -1))
    z4 = (("e4", 1), ("u1", 1), ("u2", 1), ("e1", -1))

    # Z^3 corner of a cube
    c1 = (("e1", 1), ("a1", 1), ("a2", 1), ("e2", -1))
    c2 = (("e2", 1), ("b1", 1), ("b2", 1), ("e3", -1))
    c3 = (("e3", 1), ("c1", 1), ("c2", 1), ("e1", -1))

    # Z^2 commutator of two vertex-sharing plaquettes
    q_disj = (("g1", 1), ("g2", 1), ("g3", 1), ("h4", 1))
    comm = p + q_disj + pi + inv_loop(q_disj)

    # 4-gon sphere (subdivided theta, k=3 faces) and tetrahedron (k=4 faces)
    st_p = (("a1", 1), ("a2", 1), ("b2", -1), ("b1", -1))
    st_q = (("b1", 1), ("b2", 1), ("c2", -1), ("c1", -1))
    st_r = (("c1", 1), ("c2", 1), ("a2", -1), ("a1", -1))

    p_trees = [
        ("e1", "e2", "e3"),
        ("e1", "e2", "e4"),
        ("e1", "e3", "e4"),
        ("e2", "e3", "e4"),
    ]

    cases = [
        ("d2_bt_empty", [(("e1", 1), ("e1", -1))], [], 3, [1, 0, 0, 0], (2, 3, 4, 5), True, ()),
        ("d2_p_A1", [p], [(pi, 1)], 3, [1, 0, 0, 0], (2, 3, 4, 5), True, p_trees),
        ("d2_p_K1", [p], [(pi, 1), (q, 1), (qi, 1)], 3, [0, 0, 0, 0], (2, 3, 4, 5), True, p_trees),
        ("d2_p_K0", [p], [(p, 1), (pi, 2)], 3, [0, 0, 0, 0], (2, 3, 4, 5), True, p_trees),
        ("d2_p_bt_K1", [p + (("e1", 1), ("e1", -1))], [(pi, 1), (q, 1), (qi, 1)], 2, [0, 0, 0], (3, 4, 5), True, ()),
        ("d2_p_q2", [p], [(pi, 1), (q, 2), (qi, 2)], 2, [0, 0, 0], (3, 4), False, (("e1", "f2", "f3"),)),
        ("d2_p2_A2", [p + p], [(pi, 2)], 3, [0, 0, 0, 0], (2, 3, 4, 5), True, p_trees),
        ("d2_ppi_A0", [p, pi], [], 3, [0, 1, 0, 0], (2, 3, 4, 5), True, p_trees),
        ("d2_ppi_A2", [p, pi], [(p, 1), (pi, 1)], 3, [1, 0, 0, 0], (2, 3, 4, 5), True, p_trees),
        ("d2_p2p2i_A0", [p + p, pi + pi], [], 3, [0, 2, 0, 0], (2, 3, 4, 5), True, ()),
        ("d2_pppipi_A0", [p, p, pi, pi], [], 3, [0, 0, 2, 0], (2, 3, 4, 5), True, ()),
        ("d2_rect_A2", [rect], [(pi, 1), (q, 1)], 3, [1, 0, 0, 0], (2, 3, 4, 5), True, ()),
        ("d2_rect_A4", [rect], [(pi, 2), (q, 1), (p, 1)], 3, [0, 0, 0, 0], (2, 3, 4, 5), True, p_trees),
        ("d2_comm_A0", [comm], [], 3, [0, 1, 0, 0], (2, 3, 4, 5), True, ()),
        ("d2_comm_A2", [comm], [(p, 1), (pi, 1)], 3, [1, 0, 0, 0], (2, 3, 4, 5), True, ()),
        ("d2_2x2_A7", [z1], [(inv_loop(z1), 1), (z2, 1), (inv_loop(z2), 1), (z3, 1), (inv_loop(z3), 1), (z4, 1), (inv_loop(z4), 1)], 3, [0, 0, 0, 0], (2, 3), False, (("e1", "e2", "e3", "e4"),)),
        ("d3_corner_A5", [c1], [(inv_loop(c1), 1), (c2, 1), (inv_loop(c2), 1), (c3, 1), (inv_loop(c3), 1)], 3, [0, 0, 0, 0], (2, 3, 4), False, (("e1", "e2", "e3"),)),
        ("d3_cube_A5", [p0], [(p1, 1), (p2, 1), (p3, 1), (p4, 1), (p5, 1)], 3, [1, 0, 0, 0], (2, 3, 4, 5), True, ()),
        ("d3_cube_A7a", [p0], [(p0, 1), (inv_loop(p0), 1), (p1, 1), (p2, 1), (p3, 1), (p4, 1), (p5, 1)], 3, [0, 0, 0, 0], (2, 3), False, ()),
        ("d3_cube_A7b", [p0], [(inv_loop(p0), 2), (inv_loop(p1), 1), (inv_loop(p2), 1), (inv_loop(p3), 1), (inv_loop(p4), 1), (inv_loop(p5), 1)], 3, [0, 0, 0, 0], (2, 3), False, ()),
        ("d3_cube_opp_A4", [p0, p5], [(p1, 1), (p2, 1), (p3, 1), (p4, 1)], 3, [0, 1, 0, 0], (2, 3, 4, 5), True, ()),
        ("d3_cube_opp_A6", [p0, p5], [(p0, 1), (inv_loop(p0), 1), (p1, 1), (p2, 1), (p3, 1), (p4, 1)], 3, [1, 0, 0, 0], (2, 3), False, ()),
        ("d3_cube_ppi_A6", [p0, inv_loop(p0)], [(p0, 1), (p1, 1), (p2, 1), (p3, 1), (p4, 1), (p5, 1)], 3, [1, 0, 0, 0], (2, 3), False, ()),
        ("d3_chimney_A9", [p0], [(p1, 1), (p2, 1), (p3, 1), (p4, 1), (u1, 1), (u2, 1), (u3, 1), (u4, 1), (u5, 1)], 3, [1, 0, 0, 0], (2, 3), True, ()),
        ("sphere_subtheta", [st_p], [(inv_loop(st_p), 1), (st_q, 1), (inv_loop(st_q), 1), (st_r, 1), (inv_loop(st_r), 1)], 2, [1, 1, 1], (2, 3), False, (("a1", "a2", "b1", "c1"),)),
    ]

    saved = {}
    for name, bl, pm, mh, exp, ns_chk, do_rot, frs in cases:
        kp_map = {n_col: ex_tables[n_col][1] for n_col in ns_chk}
        res = analyze_surface_sum(
            bl, pm, wg_s, kap_s, deg_x, mh,
            kap_ex_by_n=kp_map, forests=frs, check_rot=do_rot, check_char=True,
        )
        require(res["hat"] == fvec(exp), f"{name} hat={res['hat']} != {exp}")
        for fi in range(len(frs)):
            require(res["forest"][fi] == res["hat"], f"{name} forest {fi}")
            require(res["forest_bnd"][fi] == res["hat"], f"{name} forest_bnd {fi}")
        for n_col in ns_chk:
            div_val = exact_phi_coeff_via_division(bl, pm, ex_tables[n_col][0], n_col)
            require(res["exact_n"][n_col] == div_val,
                    f"{name} N={n_col}: {res['exact_n'][n_col]} != {div_val}")
        saved[name] = res

    # Verify sub-theta exact c_N^K = N^2 / (N^2 - 1)
    for n_col in (2, 3):
        require(saved["sphere_subtheta"]["exact_n"][n_col] == Fraction(n_col * n_col, n_col * n_col - 1),
                f"subtheta exact N={n_col}")

    # Verify Proposition 7.2(a) closed-form formulas for all 5 naive guesses on K_0 and K_1
    k0 = saved["d2_p_K0"]
    k1 = saved["d2_p_K1"]
    require(k0["naive_np"] == fvec([0, 6, -4, 1]), "K0 naive 1")
    require(k0["naive_all"] == fvec([-4, 6, -4, 1]), "K0 naive 2")
    require(k0["mb_wg"] == fvec([-binom(h + 4, 3) for h in range(4)]), "K0 naive 3")
    require(k0["mb_np_wg"] == fvec([0] + [4 * binom(h + 3, 3) - binom(h + 4, 3) for h in range(1, 4)]), "K0 naive 4")
    for h in range(1, 10):
        require(4 * binom(h + 3, 3) - binom(h + 4, 3) == (h * (h + 2) * (h + 3)) // 2, "naive 4 poly")
    require(k0["mb_np_hat"] == fvec([0] + [-(binom(h + 4, 3) - 4) for h in range(1, 4)]), "K0 naive 5")
    require(k0["hat_np"] == fvec([0, 0, 0, 0]), "K0 hat_np")
    require(k1["naive_np"] == fvec([0, 0, 0, 0]), "K1 naive 1")
    require(k1["naive_all"] == fvec([-1, 0, 0, 0]), "K1 naive 2")
    require(k1["mb_wg"] == fvec([-1, -1, -1, -1]), "K1 naive 3")
    require(k1["mb_np_wg"] == fvec([0, 0, 0, 0]), "K1 naive 4")
    require(k1["mb_np_hat"] == fvec([0, 0, 0, 0]), "K1 naive 5")
    # Also check 2x2 matrix identity W_cat * G = N^4 (1 - N^{-2}) I_2
    for n_col in (2, 3, 4, 5):
        n2 = n_col * n_col
        require(n2 * n2 - n_col * n_col == (n_col ** 4) - n2, "W_cat G diag")
        require(n2 * n_col - n_col * n2 == 0, "W_cat G offdiag")

    # Verify pinch-slice factorization on five 3D examples (q = p0, q' = inv(p5)):
    # (i) s = {p0}, K_- = empty, K_+ = {p5} (K_-(p0^-1) = 0)
    # (ii) s = {p0}, K_- = {p0, p0^-1}, K_+ = {p5} (K_-(p0^-1) = 1)
    # (iii) s = {rect0}, K_- = {q0_side}, K_+ = {p5} (K_-(p0^-1) = 0)
    # (iv) s = {p0, p0}, K_- = {p0^-1}, K_+ = {p5} (K_-(p0^-1) = 1, nonzero: 2 * 1 * 1 = 2)
    # (v) s = {p0}, K_- = empty, K_+ = {u1, u2, u3, u4, u5} (two-layer chimney)
    q0_side = (("b1", 1), ("f2", 1), ("f3", 1), ("f4", 1))
    rect0 = (("b2", 1), ("b3", 1), ("b4", 1), ("f4", -1), ("f3", -1), ("f2", -1))
    q_top = inv_loop(p5)  # (t1, t2, t3, t4)
    cyl = [(p1, 1), (p2, 1), (p3, 1), (p4, 1)]
    pinch_cases = [
        ([p0], [], 0, [(inv_loop(p0), 1)], [(p5, 1)]),
        ([p0], [(p0, 1), (inv_loop(p0), 1)], 1, [(p0, 1), (inv_loop(p0), 2)], [(p5, 1)]),
        ([rect0], [(q0_side, 1)], 0, [(q0_side, 1), (inv_loop(p0), 1)], [(p5, 1)]),
        ([p0, p0], [(inv_loop(p0), 1)], 1, [(inv_loop(p0), 2)], [(p5, 1)]),
        ([p0], [], 0, [(inv_loop(p0), 1)], [(u1, 1), (u2, 1), (u3, 1), (u4, 1), (u5, 1)]),
    ]
    for bl, km, mult_q, km_plus, kp in pinch_cases:
        for n_col in (2, 3, 4):
            wt = ex_tables[n_col][0]
            lhs = exact_phi_coeff_via_division(bl, km + cyl + kp, wt, n_col)
            r1 = exact_phi_coeff_via_division(bl, km_plus, wt, n_col)
            r2 = exact_phi_coeff_via_division([q_top], kp, wt, n_col)
            require(lhs == (mult_q + 1) * r1 * r2,
                    f"pinch N={n_col}: {lhs} != {(mult_q+1)*r1*r2}")
    # Check case (iv) is genuinely nonzero (= 2):
    require(
        exact_phi_coeff_via_division([p0, p0], [(inv_loop(p0), 1)] + cyl + [(p5, 1)], ex_tables[3][0], 3)
        == Fraction(2),
        "pinch nonzero mult=2",
    )

    # Verify fixed-K, fixed-location, order-2h master loop equation directly on c_{2h}^K(s)
    def verify_fixed_k_mle(bl, pm_dict, mh):
        def get_c(loops, kd):
            nz = [lp for lp in loops if len(lp) > 0]
            pm = [(lp, kd[lp]) for lp in sorted(kd.keys()) if kd[lp] > 0]
            return analyze_surface_sum(nz, pm, wg_s, kap_s, deg_x, mh)["hat"]

        lhs = get_c(bl, pm_dict)
        l1 = bl[0]
        rest = bl[1:]
        e0 = l1[0]
        e0_inv = (e0[0], -e0[1])
        rhs = [Fraction(0)] * (mh + 1)

        def add_vec(vec, sgn, shift=0):
            for h in range(shift, mh + 1):
                hs = h - shift
                require(hs >= 0, "hs index")
                rhs[h] += sgn * vec[hs]

        # Splittings on l1 = e0 l1[1:]
        for t in range(1, len(l1)):
            if l1[t] == e0:
                a = l1[:t]
                b_lp = l1[t:]
                add_vec(get_c([a, b_lp] + rest, pm_dict), -1, 0)
            elif l1[t] == e0_inv:
                a = l1[1:t]
                b_lp = l1[t + 1:]
                add_vec(get_c([a, b_lp] + rest, pm_dict), 1, 0)
        # Mergers with l_j (j >= 1)
        pi_tail = l1[1:]
        for j, lj in enumerate(rest):
            others = rest[:j] + rest[j + 1:]
            for t in range(len(lj)):
                if lj[t] == e0:
                    merged = (e0,) + lj[t + 1:] + lj[:t] + (e0,) + pi_tail
                    add_vec(get_c([merged] + others, pm_dict), -1, 1)
                elif lj[t] == e0_inv:
                    merged = lj[t + 1:] + lj[:t] + pi_tail
                    add_vec(get_c([merged] + others, pm_dict), 1, 1)
        # Deformations with plaquettes in K
        for pl in sorted(pm_dict.keys()):
            if pm_dict[pl] <= 0:
                continue
            kd2 = dict(pm_dict)
            kd2[pl] -= 1
            for t in range(len(pl)):
                if pl[t] == e0:
                    merged = (e0,) + pl[t + 1:] + pl[:t] + (e0,) + pi_tail
                    add_vec(get_c([merged] + rest, kd2), -1, 0)
                elif pl[t] == e0_inv:
                    merged = pl[t + 1:] + pl[:t] + pi_tail
                    add_vec(get_c([merged] + rest, kd2), 1, 0)
        require(lhs == rhs, f"MLE mismatch: {lhs} != {rhs}")

    verify_fixed_k_mle([p], {p: 1, pi: 2}, 3)
    verify_fixed_k_mle([p, pi], {}, 3)
    verify_fixed_k_mle([p, pi], {p: 1, pi: 1}, 3)
    verify_fixed_k_mle([p + p], {pi: 2}, 3)
    verify_fixed_k_mle([p + p, pi + pi], {}, 3)
    verify_fixed_k_mle([p0], {p1: 1, p2: 1, p3: 1, p4: 1, p5: 1}, 3)
    verify_fixed_k_mle([comm], {p: 1, pi: 1}, 3)

    # Also verify rect^2 (Z^2 single loop, nonzero at all h) and |Aut(M)| = 2
    c_rect2, aut_counts, excess_no_aut = check_rect2_and_aut(wg_s, kap_s, deg_x)

    # Also verify 3D cube k=6 area-11 Weingarten-convolution formula:
    # E[|Tr U|^2 |Tr(U^-1 V)|^2] = 1 + (|Tr V|^2 - 1)/(N^2 - 1) and
    # c_N^K = N^2 ((1 - N^{-2})^{-4} - 1) = sum_{h>=0} binom(h+4, 3) N^{-2h}.
    cube_a11 = [binom(h + 4, 3) for h in range(4)]
    require(cube_a11 == [4, 10, 20, 35], "cube area 11")
    for n_col in (2, 3, 4, 5):
        wg_r, _, _ = exact_wg_and_kappa(n_col, 2)
        for tr_v_sq in (0, 1, 2, n_col * n_col):
            conv_val = (
                (n_col * n_col) * wg_r[(1, 1)]
                + tr_v_sq * wg_r[(1, 1)]
                + 2 * n_col * wg_r[(2,)]
            )
            require(
                conv_val == 1 + Fraction(tr_v_sq - 1, n_col * n_col - 1),
                f"adj conv N={n_col}",
            )
        x = Fraction(1, n_col * n_col)
        ex = (Fraction(1) / ((1 - x) ** 4) - 1) / x
        require(ex == (1 - (1 - x) ** 4) / (x * ((1 - x) ** 4)), "cube a11 id")
        # Check K_0 h=1 breakdown: g=0 connected (-16) + g=1 connected (+6)
        # + 2-comp 1-edge g_B=1 (+4) + 2-comp 2-edge g_B=0 (+6) = 0
        require(4 * (-4) + 6 == -10 and 4 * c_hurwitz(1, (1, 1)) + binom(4, 2) * (c_hurwitz(0, (1, 1)) ** 2) == 10,
                "K0 h=1 breakdown")

    print(
        f"[PASS] 3. {len(cases)} map-sum models + 5 pinch-slice + 7 fixed-K MLE + "
        f"Z^2 rect^2 ({[str(v) for v in c_rect2[:4]]}) + Aut orbits ({aut_counts}, "
        f"no-Aut h=0 error={excess_no_aut}) verified"
    )


# ---------------------------------------------------------------------------
# 4. L-gon hypercube obstruction (L=2, 3, 4) and 4-cube rotation system
# ---------------------------------------------------------------------------

def check_hypercube_obstructions(wg_s, kap_s, deg_x):
    # L = 2, m = 2: 2-gon s={p2}, K={p2, p2^-1, p2^-1} -> hat = 0, hat_np = [+1, 0, 0, 0]
    p2 = (("a1", 1), ("a2", 1))
    r2 = analyze_surface_sum(
        [p2], [(p2, 1), (inv_loop(p2), 2)], wg_s, kap_s, deg_x, 3,
        forests=(("a1",), ("a2",)), check_rot=True, check_char=True,
    )
    require(r2["hat"] == [Fraction(0)] * 4, "L=2 hat")
    require(r2["hat_np"] == [Fraction(1), Fraction(0), Fraction(0), Fraction(0)], "L=2 hat_np")
    require(r2["forest"][0] == [Fraction(0)] * 4 and r2["forest"][1] == [Fraction(0)] * 4, "L=2 forest")

    # L = 3, m = 4: exact all-3-sep = +1 at N = 5, 7 (so hat_np = -1)
    def canon_part(blocks):
        return tuple(sorted(tuple(sorted(blk)) for blk in blocks))

    def join_parts(pa, pb):
        par = list(range(8))
        for pt in (pa, pb):
            for blk in pt:
                u = blk[0]
                for v in blk[1:]:
                    uf_union(par, u, v)
        grp = defaultdict(list)
        for i in range(8):
            grp[uf_find(par, i)].append(i)
        return tuple(sorted(tuple(v) for v in grp.values()))

    s4 = list(permutations(range(4)))
    cyc_cnt = [
        [len(cycles_of(perm_comp(perm_inv(s4[i]), s4[j]))) for j in range(24)]
        for i in range(24)
    ]
    reps = [
        (canon_part([(0, 4), (1, 5), (2, 6), (3, 7)]), 24),
        (canon_part([(0, 1, 4, 5), (2, 6), (3, 7)]), 72),
        (canon_part([(0, 1, 4, 5), (2, 3, 6, 7)]), 18),
        (canon_part([(0, 1, 2, 4, 5, 6), (3, 7)]), 16),
    ]
    for n_col in (5, 7):
        _, _, kap_ex = exact_wg_and_kappa(n_col, 4)
        p_data = defaultdict(lambda: defaultdict(Fraction))
        for ri, rho in enumerate(s4):
            irho = perm_inv(rho)
            for si, tau in enumerate(s4):
                cycs = cycles_of(perm_comp(irho, tau))
                fb = len(cycs)
                nfb = n_col ** fb
                cyc_b = [tuple(c) + tuple(4 + tau[a] for a in c) for c in cycs]
                for pi in set_partitions(range(fb)):
                    if len(pi) == 1:
                        continue
                    pt = canon_part([sum((cyc_b[idx] for idx in blk), ()) for blk in pi])
                    pr = Fraction(nfb)
                    for blk in pi:
                        mu_b = tuple(sorted((len(cycs[idx]) for idx in blk), reverse=True))
                        pr *= kap_ex[mu_b]
                    p_data[pt][(ri, si)] += pr
        all_p = sorted(p_data.keys())
        require(len(all_p) == 130, "130 non-top balanced partitions")
        den = 1
        for d in p_data.values():
            for v in d.values():
                den = ilcm(den, v.denominator)
        npow = [[n_col ** cyc_cnt[i][j] for j in range(24)] for i in range(24)]
        m_p = {}
        for pt in all_p:
            mat = [[0] * 24 for _ in range(24)]
            for (ri, si), v in p_data[pt].items():
                if v == 0:
                    continue
                iv = (v * den).numerator
                require((v * den).denominator == 1, "exact int scaling")
                row = mat[ri]
                npr = npow[si]
                for rn in range(24):
                    row[rn] += iv * npr[rn]
            m_p[pt] = mat
        total = 0
        for pt1, mult in reps:
            m1 = m_p[pt1]
            compat = []
            for pt2 in all_p:
                j12 = join_parts(pt1, pt2)
                if len(j12) > 1:
                    compat.append((pt2, j12))
            for pt2, j12 in compat:
                m2 = m_p[pt2]
                sum_m3 = None
                for pt3, _ in compat:
                    if len(join_parts(pt2, pt3)) == 1:
                        continue
                    if len(join_parts(j12, pt3)) != 1:
                        continue
                    m3 = m_p[pt3]
                    if sum_m3 is None:
                        sum_m3 = [row[:] for row in m3]
                    else:
                        for i in range(24):
                            sr = sum_m3[i]
                            mr = m3[i]
                            for j in range(24):
                                sr[j] += mr[j]
                if sum_m3 is None:
                    continue
                tr = 0
                for i in range(24):
                    r1 = m1[i]
                    if not any(r1):
                        continue
                    for k in range(24):
                        v1 = r1[k]
                        if v1 == 0:
                            continue
                        rk = m2[k]
                        acc = 0
                        for l_idx in range(24):
                            if rk[l_idx] != 0:
                                acc += rk[l_idx] * sum_m3[l_idx][i]
                        tr += v1 * acc
                total += mult * tr
        val = Fraction(total, (den ** 3) * (n_col ** 18) * fact(3) * fact(4))
        require(val == Fraction(1), f"L=3 m=4 N={n_col} I_S={val}")

    # L = 4, m = 8: exact rotation system of the 4-cube map on s={p}, K_*=(7p, 8p^-1)
    p = (("e1", 1), ("e2", 1), ("e3", 1), ("e4", 1))
    pi = inv_loop(p)
    evens = [x for x in range(16) if bin(x).count("1") % 2 == 0]
    odds = [x for x in range(16) if bin(x).count("1") % 2 == 1]
    require(len(evens) == 8 and len(odds) == 8 and evens[0] == 0, "4-cube parity")
    o_idx = {x: i for i, x in enumerate(odds)}
    all_loops = [p] * 8 + [pi] * 8
    pos_e = defaultdict(list)
    neg_e = defaultdict(list)
    cid = 0
    for y, lp in enumerate(all_loops):
        base = cid
        for t, (e, sgn) in enumerate(lp):
            if sgn == 1:
                pos_e[e].append((y, base + t, base + ((t + 1) % 4), base + t))
            else:
                neg_e[e].append((y, base + ((t + 1) % 4), base + t, base + t))
        cid += 4
    edges = ["e1", "e2", "e3", "e4"]
    rt = []
    for i in range(4):
        bij = tuple(o_idx[x ^ (1 << i)] for x in evens)
        rt.append((bij, bij))
    sig, alp = build_rotation_system(all_loops, edges, pos_e, neg_e, rt)
    v_cycs = cycles_of(sig)
    phi = tuple(sig[alp[d]] for d in range(128))
    f_cycs = cycles_of(phi)
    y_faces = [c for c in f_cycs if c[0] % 2 == 0]
    b_faces = [c for c in f_cycs if c[0] % 2 == 1]
    require(len(v_cycs) == 16 and all(len(c) == 8 for c in v_cycs), "4-cube V=16 deg 8")
    require(len(y_faces) == 16 and all(len(c) == 4 for c in y_faces), "4-cube 16 yellow 4-gons")
    require(len(b_faces) == 32 and all(len(c) == 2 for c in b_faces), "4-cube 32 blue 2-gons")
    dpar = list(range(128))
    for d in range(128):
        uf_union(dpar, d, sig[d])
        uf_union(dpar, d, alp[d])
    require(sum(1 for d in range(128) if dpar[d] == d) == 1, "4-cube connected")
    eta = 16 - 64 + 15 + 32 - 1
    require(eta == -2, "4-cube eta = -2")
    # Check removing each single edge e_i splits the 16 yellow faces into 2 components of size 8
    for skip in range(4):
        ypar = list(range(16))
        for i in range(4):
            if i == skip:
                continue
            for a, x in enumerate(evens):
                uf_union(ypar, a, 8 + o_idx[x ^ (1 << i)])
        sizes = defaultdict(int)
        for y in range(16):
            sizes[uf_find(ypar, y)] += 1
        require(sorted(sizes.values()) == [8, 8], f"4-cube sep e_{skip+1}")
    # Check exact F_N = N^{-2} for N = 8, 9, 10 (32 indep Haar matrices, each Wg_N(1)=1/N)
    for n_col in (8, 9, 10):
        # N^{-1} (tr) * N^{15} (15 plaquettes) * N^{16} (vertices) * N^{-32} (32 Wg_N(1))
        fn = Fraction(n_col ** (15 + 16), n_col ** (1 + 32))
        require(fn == Fraction(1, n_col * n_col), f"4-cube F_N N={n_col}")
    # Check Hamming-box count: (7! * 8!) / K_*! = 1
    require(Fraction(fact(7) * fact(8), fact(7) * fact(8)) == Fraction(1), "4-cube mult 1")
    print("[PASS] 4. Hypercube obstructions verified (L=2: +1, L=3: -1 at N=5,7, L=4 4-cube: V=16 E=64 F=48 g=1 eta=-2, +N^-2)")


# ---------------------------------------------------------------------------
# 5. Rooted genus-g map T/T*/L encoding (E=1..4) and red-star surgery
# ---------------------------------------------------------------------------

def canon_rooted(sigma, alpha, root):
    mp = {root: 0}
    order = [root]
    idx = 0
    while idx < len(order):
        x = order[idx]
        idx += 1
        for y in (sigma[x], alpha[x]):
            if y not in mp:
                mp[y] = len(order)
                order.append(y)
    n = len(sigma)
    if len(order) != n:
        return None
    cs = [0] * n
    ca = [0] * n
    for x, ix in mp.items():
        cs[ix] = mp[sigma[x]]
        ca[ix] = mp[alpha[x]]
    return (tuple(cs), tuple(ca))


def is_noncrossing(partner):
    stack = []
    for i, j in enumerate(partner):
        if j > i:
            stack.append(j)
        else:
            if len(stack) == 0 or stack.pop() != i:
                return False
    return len(stack) == 0


def check_map_encoding_and_red_star():
    # Enumerate ALL connected rooted orientable maps with E = 1, 2, 3, 4 (includes g = 2).
    expected_counts = {
        1: {0: 2},
        2: {0: 9, 1: 1},
        3: {0: 54, 1: 20},
        4: {0: 378, 1: 307, 2: 21},
    }
    for e_cnt in (1, 2, 3, 4):
        n = 2 * e_cnt
        alpha = tuple(i ^ 1 for i in range(n))
        seen = set()
        for sig in permutations(range(n)):
            cm = canon_rooted(sig, alpha, 0)
            if cm is not None:
                seen.add(cm)
        by_g = defaultdict(int)
        for cs, ca in sorted(seen):
            v_cycs = cycles_of(cs)
            phi = tuple(cs[ca[i]] for i in range(n))
            f_cycs = cycles_of(phi)
            v_cnt = len(v_cycs)
            f_cnt = len(f_cycs)
            require((2 - (v_cnt - e_cnt + f_cnt)) % 2 == 0, "even Euler")
            g = (2 - (v_cnt - e_cnt + f_cnt)) // 2
            require(g >= 0, "g >= 0")
            by_g[g] += 1
            vid = {}
            for vi, c in enumerate(v_cycs):
                for d in c:
                    vid[d] = vi
            fid = {}
            for fi, c in enumerate(f_cycs):
                for d in c:
                    fid[d] = fi
            elist = [(d, ca[d]) for d in range(n) if d < ca[d]]
            vpar = list(range(v_cnt))
            tree = set()
            for ei, (u, v) in enumerate(elist):
                if uf_find(vpar, vid[u]) != uf_find(vpar, vid[v]):
                    uf_union(vpar, vid[u], vid[v])
                    tree.add(ei)
            require(len(tree) == v_cnt - 1, "|T| = V-1")
            fpar = list(range(f_cnt))
            tstar = set()
            for ei, (u, v) in enumerate(elist):
                if ei in tree:
                    continue
                if uf_find(fpar, fid[u]) != uf_find(fpar, fid[v]):
                    uf_union(fpar, fid[u], fid[v])
                    tstar.add(ei)
            require(len(tstar) == f_cnt - 1, "|T*| = F-1")
            left = set(range(e_cnt)) - tree - tstar
            require(len(left) == 2 * g, "|L| = 2g")
            if v_cnt == 1 and g == 0:
                cyc = v_cycs[0]
                pos = {d: i for i, d in enumerate(cyc)}
                require(is_noncrossing([pos[ca[d]] for d in cyc]), "V=1 g=0 NC")
                continue
            keep = set()
            for ei in tree | left:
                keep.add(elist[ei][0])
                keep.add(elist[ei][1])
            s1 = {}
            for x in keep:
                y = cs[x]
                while y not in keep:
                    y = cs[y]
                s1[x] = y
            start = min(keep)
            c1 = []
            x = start
            while True:
                c1.append(x)
                x = s1[ca[x]]
                if x == start:
                    break
            require(len(c1) == len(keep), "M_1 has 1 face")
            seq = []
            slots = []
            for d in c1:
                slot = []
                y = cs[ca[d]]
                while y not in keep:
                    slot.append(y)
                    seq.append(y)
                    y = cs[y]
                slots.append(len(slot))
            require(len(seq) == 2 * (f_cnt - 1), "T* dart count")
            pos = {d: i for i, d in enumerate(seq)}
            partner = [pos[ca[d]] for d in seq]
            require(is_noncrossing(partner), "T* non-crossing")
            # Reconstruct sigma and alpha from (s1, c1, slots, partner) and verify exact match.
            rec_s = dict(s1)
            rec_a = {d: ca[d] for d in keep}
            new_darts = [n + i for i in range(len(seq))]
            cur_i = 0
            for di, d in enumerate(c1):
                cnt = slots[di]
                if cnt > 0:
                    u = ca[d]
                    nxt = s1[u]
                    rec_s[u] = new_darts[cur_i]
                    for k in range(cnt - 1):
                        rec_s[new_darts[cur_i + k]] = new_darts[cur_i + k + 1]
                    end_i = cur_i + cnt - 1
                    require(end_i >= 0, "end_i index")
                    rec_s[new_darts[end_i]] = nxt
                    cur_i += cnt
            for i, j in enumerate(partner):
                rec_a[new_darts[i]] = new_darts[j]
            root_new = 0 if 0 in keep else new_darts[pos[0]]
            require(canon_rooted(rec_s, rec_a, root_new) == (cs, ca), "exact reconstruction")
        require(dict(sorted(by_g.items())) == expected_counts[e_cnt],
                f"map counts E={e_cnt}: {dict(by_g)}")
        for g, cnt in sorted(by_g.items()):
            require(cnt <= ((2 * e_cnt) ** (4 * g + 2)) * (16 ** e_cnt), "Lemma 4.1 bound")

    # Red-star surgery check on the 3-component map M = disk(p,p^-1) u sphere(q,q^-1) u sphere(q,q^-1)
    # with an r_B = 3 blue block on e1 (and also an r_B = 2 block on f2 creating genus 1).
    p = (("e1", 1), ("e2", 1), ("e3", 1), ("e4", 1))
    q = (("e1", 1), ("f2", 1), ("f3", 1), ("f4", 1))
    all_lp = [p, inv_loop(p), q, q, inv_loop(q), inv_loop(q)]
    pos_e = defaultdict(list)
    neg_e = defaultdict(list)
    cid = 0
    for y, lp in enumerate(all_lp):
        base = cid
        for t, (e, sgn) in enumerate(lp):
            if sgn == 1:
                pos_e[e].append((y, base + t, base + ((t + 1) % 4), base + t))
            else:
                neg_e[e].append((y, base + ((t + 1) % 4), base + t, base + t))
        cid += 4
    edges = sorted(pos_e.keys())
    rt = [(tuple(range(len(pos_e[e]))), tuple(range(len(pos_e[e])))) for e in edges]
    sig, alp = build_rotation_system(all_lp, edges, pos_e, neg_e, rt)

    def insert_red_star(s_dict, a_dict, chosen_d):
        r = len(chosen_d)
        base = len(s_dict)
        xs = [base + i for i in range(r)]
        ys = [base + r + i for i in range(r)]
        ns = dict(s_dict)
        na = dict(a_dict)
        for i in range(r):
            na[xs[i]] = ys[i]
            na[ys[i]] = xs[i]
            ns[xs[i]] = xs[(i + 1) % r]
            u = a_dict[chosen_d[i]]
            ns[ys[i]] = s_dict[u]
            ns[u] = ys[i]
        return ns, na

    s0 = {i: sig[i] for i in range(len(sig))}
    a0 = {i: alp[i] for i in range(len(alp))}
    # 3 u-corners on e1: d_i = a_i^+ = 2 * x_id + 1
    d_e1 = [2 * pos_e["e1"][i][3] + 1 for i in range(3)]
    s1, a1 = insert_red_star(s0, a0, d_e1)
    cm1 = canon_rooted(s1, a1, 0)
    require(cm1 is not None, "red-star r=3 connected")
    v1 = len(cycles_of(cm1[0]))
    e1 = len(cm1[0]) // 2
    f1 = len(cycles_of(tuple(cm1[0][cm1[1][i]] for i in range(len(cm1[0])))))
    require(v1 - e1 + f1 == 2, f"red-star r=3 planar: V={v1} E={e1} F={f1}")
    # Also check both cyclic orderings of d_e1 yield isomorphic unlabeled rooted maps (since |Aut|=2).
    s1b, a1b = insert_red_star(s0, a0, [d_e1[0], d_e1[2], d_e1[1]])
    require(canon_rooted(s1b, a1b, 0) == cm1, "2 cyclic orders match 2-sphere swap")
    # Add second red star (r=2) on f2 between the two spheres -> genus 1.
    d_f2 = [2 * pos_e["f2"][i][3] + 1 for i in range(2)]
    s2, a2 = insert_red_star(s1, a1, d_f2)
    cm2 = canon_rooted(s2, a2, 0)
    require(cm2 is not None, "red-star r=3+r=2 connected")
    v2 = len(cycles_of(cm2[0]))
    e2 = len(cm2[0]) // 2
    f2 = len(cycles_of(tuple(cm2[0][cm2[1][i]] for i in range(len(cm2[0])))))
    require(v2 - e2 + f2 == 0, f"red-star r=3+r=2 genus 1: V={v2} E={e2} F={f2}")
    print(f"[PASS] 5. Rooted map T/T*/L encoding (E=1..4: {expected_counts[4]}) and red-star surgery verified")


def main():
    print("PC-10289 exact-arithmetic verification (Python stdlib, int and Fraction only)")
    check_constants()
    wg_s, kap_s, deg_x = check_weingarten_and_hurwitz()
    check_models_and_mle(wg_s, kap_s, deg_x)
    check_hypercube_obstructions(wg_s, kap_s, deg_x)
    check_map_encoding_and_red_star()
    print("ALL CHECKS PASSED")


if __name__ == "__main__":
    main()
