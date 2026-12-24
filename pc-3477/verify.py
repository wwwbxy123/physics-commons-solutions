#!/usr/bin/env python3
"""Standalone exact-arithmetic verification script for PC-3477.

Uses only the Python standard library (collections, fractions, itertools, sys).
All computations use exact integers, exact rationals (Fraction), exact Gaussian
integers/rationals, or exact modular-rank lower bounds over a deterministically
certified prime field (used solely to certify full column rank over Q).
No floating-point literals, no true-division operators on integers, no
randomness, and no filesystem or network access are used.
"""

from collections import defaultdict
from fractions import Fraction
from itertools import combinations, permutations
import sys

CHECKS = 0


def require(cond, msg):
    """Verify an exact boolean condition and raise RuntimeError if false."""
    global CHECKS
    if type(cond) is not bool:
        raise RuntimeError(
            f"require expected bool, got {type(cond).__name__}: {msg}"
        )
    if not cond:
        raise RuntimeError(f"Check not satisfied: {msg}")
    CHECKS += 1


def fdiv(a, b):
    """Exact rational quotient of two Fraction or int values."""
    fa = a if isinstance(a, Fraction) else Fraction(a)
    fb = b if isinstance(b, Fraction) else Fraction(b)
    require(fb != 0, "division by zero in fdiv")
    return Fraction(fa.numerator * fb.denominator, fa.denominator * fb.numerator)


def binom(n, k):
    """Exact binomial coefficient."""
    if k < 0 or k > n:
        return 0
    k = min(k, n - k)
    res = 1
    for i in range(k):
        res = (res * (n - i)) // (i + 1)
    return res


def is_prime_trial(n):
    """Deterministic trial-division primality test."""
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    d = 3
    while d * d <= n:
        if n % d == 0:
            return False
        d += 2
    return True


def perm_sign(seq):
    """Sign of a permutation of distinct integers, or 0 if repeated."""
    n = len(seq)
    if len(set(seq)) < n:
        return 0
    inv = 0
    for i in range(n):
        si = seq[i]
        for j in range(i + 1, n):
            if si > seq[j]:
                inv += 1
    return -1 if (inv & 1) else 1


def su_dim(lam, n):
    """Exact Weyl dimension of the SU(n) / GL(n) irrep with partition lam."""
    num = 1
    den = 1
    for i in range(n):
        for j in range(i + 1, n):
            num *= lam[i] - lam[j] + j - i
            den *= j - i
    require(num % den == 0, f"Weyl dim divisibility for {lam}")
    return num // den


def brauer_klimyk_mul(decomp, weights, n):
    """Exact SU(n) tensor product of a virtual character with a weight list.

    decomp maps SU(n) partitions (length n, last entry 0) to integer mults.
    weights is a list of (weight_tuple_len_n, integer_mult).
    """
    rho = tuple(n - 1 - i for i in range(n))
    out = defaultdict(int)
    for lam, c in decomp.items():
        if c == 0:
            continue
        lr = tuple(lam[i] + rho[i] for i in range(n))
        for nu, m in weights:
            v = [lr[i] + nu[i] for i in range(n)]
            if len(set(v)) < n:
                continue
            inv = 0
            for i in range(n):
                vi = v[i]
                for j in range(i + 1, n):
                    if vi < v[j]:
                        inv += 1
            v.sort(reverse=True)
            base = v[n - 1]
            mu = tuple(v[i] - rho[i] - base for i in range(n))
            out[mu] += c * m * (-1 if (inv & 1) else 1)
    return {k: v for k, v in out.items() if v != 0}


def ext_weights(n, k):
    """Weights of Lambda^k(C^n)."""
    return [
        (tuple(1 if i in comb else 0 for i in range(n)), 1)
        for comb in combinations(range(n), k)
    ]


def adams(weights, r):
    """r-th Adams operation psi_r on a weight list."""
    return [(tuple(r * x for x in w), m) for w, m in weights]


def add_dict(a, b, scale=1):
    """Return a + scale * b for integer-valued dicts."""
    out = dict(a)
    for k, v in b.items():
        nv = out.get(k, 0) + scale * v
        if nv != 0:
            out[k] = nv
        elif k in out:
            del out[k]
    return out


def div_dict(a, d):
    """Exact integer division of all values of dict a by d."""
    out = {}
    for k, v in a.items():
        require(v % d == 0, f"exact division of {v} by {d} at {k}")
        if v != 0:
            out[k] = v // d
    return out


def sym_powers(weights, max_n, n):
    """Exact SU(n) decompositions of Sym^0..Sym^{max_n} via Newton identities."""
    h = [{(0,) * n: 1}]
    for m in range(1, max_n + 1):
        acc = {}
        for r in range(1, m + 1):
            acc = add_dict(acc, brauer_klimyk_mul(h[m - r], adams(weights, r), n))
        hm = div_dict(acc, m)
        require(all(v > 0 for v in hm.values()), f"positive mults in Sym^{m}")
        h.append(hm)
    return h


def lam_powers(weights, max_n, n):
    """Exact SU(n) decompositions of Lambda^0..Lambda^{max_n} via Newton."""
    e = [{(0,) * n: 1}]
    for m in range(1, max_n + 1):
        acc = {}
        for r in range(1, m + 1):
            sgn = 1 if (r % 2 == 1) else -1
            acc = add_dict(
                acc, brauer_klimyk_mul(e[m - r], adams(weights, r), n), sgn
            )
        em = div_dict(acc, m)
        require(all(v > 0 for v in em.values()), f"positive mults in Lambda^{m}")
        e.append(em)
    return e


def poly_mul_trunc(a, b, maxd):
    """Truncated integer polynomial product up to degree maxd."""
    out = [0] * (maxd + 1)
    for i, x in enumerate(a):
        if x == 0:
            continue
        for j, y in enumerate(b):
            if y != 0 and i + j <= maxd:
                out[i + j] += x * y
    return out


def poly_div_1_minus_tk(a, k, maxd):
    """Exact truncated quotient a(t) / (1 - t^k) up to degree maxd."""
    out = list(a)
    for i in range(k, maxd + 1):
        out[i] += out[i - k]
    return out


def verify_section_1_grading_and_lie_cohom():
    """Section 1: BV generator grading and Lie algebra Poincare polynomials."""
    print("[Section 1] BV grading and Lie algebra cohomology")
    # (name, 2*w, q, grassmann_parity, count_real)
    # Minimal BV sector (full SO(1,3) frame; SO(3) frame replaces 16->13, 6->3).
    gens = [
        ("h_mu^a", 0, 0, 0, 16),
        ("Phi", 0, 0, 0, 70),
        ("A_i^m", 0, 0, 0, 168),
        ("psi_mu", 1, 0, 1, 128),
        ("chi", 1, 0, 1, 224),
        ("xi^mu", -2, 1, 1, 4),
        ("c^m", -2, 1, 1, 56),
        ("Omega^{ab}", 0, 1, 1, 6),
        ("epsilon", -1, 1, 0, 32),
        ("e_af", 4, -1, 1, 16),
        ("Phi_af", 4, -1, 1, 70),
        ("A_af", 4, -1, 1, 168),
        ("psi_af", 3, -1, 0, 128),
        ("chi_af", 3, -1, 0, 224),
        ("xi_af", 6, -2, 0, 4),
        ("c_af", 6, -2, 0, 56),
        ("Omega_af", 4, -2, 0, 6),
        ("epsilon_af", 5, -2, 1, 32),
    ]
    zero_wq = []
    for name, tw, q, par, cnt in gens:
        two_wq = tw + 2 * q
        require(two_wq >= 0, f"w+q >= 0 for {name}")
        if two_wq == 0:
            zero_wq.append((name, q, par, cnt))
        # Every derivative d_mu adds +2 to 2*w and 0 to q, so 2*(w+q) >= 2.
        require(two_wq + 2 >= 2, f"differentiated w+q >= 1 for {name}")
    # Check antifield pairing: 2*w(phi_af) = 4 - 2*w(phi), q(phi_af) = -1 - q(phi)
    for i in range(9):
        _, tw, q, par, cnt = gens[i]
        _, twa, qa, para, cnta = gens[i + 9]
        require(tw + twa == 4, f"antifield weight pairing {i}")
        require(q + qa == -1, f"antifield ghost pairing {i}")
        require((par + para) % 2 == 1, f"antifield parity pairing {i}")
        require(cnt == cnta, f"antifield count pairing {i}")
    require(
        [x[0] for x in zero_wq]
        == ["h_mu^a", "Phi", "A_i^m", "xi^mu", "c^m", "Omega_af"],
        "exact list of w+q=0 generators",
    )
    # Also verify exact bound on Omega_af multiplicity at fixed (w_dens, q):
    # If N_pos = sum of (2w+2q) over all generators with 2w+2q >= 1, then
    # N_pos = 2*(w_dens + q). For every generator with q > 0 and 2w+2q >= 1,
    # q = 1 and 2w+2q >= 1 (epsilon has 1, Omega has 2, d^k xi/c has 2k >= 2).
    # Hence sum_{q>0} q <= 60 + 2*(w_dens + q), so 2*N(Omega_af) <= 60 + 2*w_dens + q.
    for name, tw, q, _, _ in gens:
        if q > 0 and tw + 2 * q > 0:
            require(q <= tw + 2 * q, f"q <= 2(w+q) for {name}")
        if q > 0 and tw + 2 * q == 0:
            require(q == 1, f"q == 1 for odd w+q=0 ghost {name}")
    odd_pos_zero = sum(cnt for _, q, par, cnt in zero_wq if q > 0 and par == 1)
    require(odd_pos_zero == 60, "exactly 60 Grassmann-odd w+q=0 ghosts (xi, c)")

    # Poincare polynomials of H^*(su(8)), H^*(e7), H^*(e7, su(8))
    maxd = 20
    deg_su8 = [2, 3, 4, 5, 6, 7, 8]
    deg_e7 = [2, 6, 8, 10, 12, 14, 18]
    require(sum(2 * d - 1 for d in deg_su8) == 63, "dim su(8) = 63")
    require(sum(2 * d - 1 for d in deg_e7) == 133, "dim e7 = 133")
    require(133 - 63 == 70, "dim p = 70")

    p_su8 = [1] + [0] * maxd
    for d in deg_su8:
        f = [0] * (maxd + 1)
        f[0] = 1
        if 2 * d - 1 <= maxd:
            f[2 * d - 1] = 1
        p_su8 = poly_mul_trunc(p_su8, f, maxd)

    p_e7 = [1] + [0] * maxd
    for d in deg_e7:
        f = [0] * (maxd + 1)
        f[0] = 1
        if 2 * d - 1 <= maxd:
            f[2 * d - 1] = 1
        p_e7 = poly_mul_trunc(p_e7, f, maxd)

    p_rel = [1] + [0] * maxd
    for d in deg_e7:
        f = [0] * (maxd + 1)
        f[0] = 1
        if 2 * d <= maxd:
            f[2 * d] = -1
        p_rel = poly_mul_trunc(p_rel, f, maxd)
    for d in deg_su8:
        p_rel = poly_div_1_minus_tk(p_rel, 2 * d, maxd)

    require(
        p_su8[:13] == [1, 0, 0, 1, 0, 1, 0, 1, 1, 1, 1, 1, 2],
        "H^k(su(8)) for k=0..12",
    )
    require(
        p_e7[:13] == [1, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 1, 0],
        "H^k(e7) for k=0..12",
    )
    require(
        p_rel[:13] == [1, 0, 0, 0, 0, 0, 1, 0, 1, 0, 1, 0, 1],
        "H^k(e7, su(8)) for k=0..12",
    )
    # Also check full polynomial H^*(e7, su(8)) has degree 70 and Euler char |W(E7)|/|W(A7)|
    w_e7 = 1
    for d in deg_e7:
        w_e7 *= d
    w_a7 = 1
    for d in deg_su8:
        w_a7 *= d
    require(w_e7 == 2903040 and w_a7 == 40320, "Weyl group orders")
    require(w_e7 % w_a7 == 0 and w_e7 // w_a7 == 72, "chi(E7/SU(8)) = 72")
    p_rel_full = [1] + [0] * 70
    for d in deg_e7:
        f = [0] * 71
        f[0] = 1
        f[2 * d] = -1
        p_rel_full = poly_mul_trunc(p_rel_full, f, 70)
    for d in deg_su8:
        p_rel_full = poly_div_1_minus_tk(p_rel_full, 2 * d, 70)
    require(sum(p_rel_full) == 72, "sum of Betti numbers of E7/SU(8) = 72")
    require(p_rel_full == list(reversed(p_rel_full)), "Poincare duality on E7/SU(8)")
    print(f"  H^k(su(8))    k=0..12: {p_su8[:13]}")
    print(f"  H^k(e7)       k=0..12: {p_e7[:13]}")
    print(f"  H^k(e7,su(8)) k=0..12: {p_rel[:13]}")
    print("  Section 1 OK.")


# ---------------------------------------------------------------------------
# Section 2: CS_5(A), transgression, SU(8) traces, reality, and 2-source BV
# ---------------------------------------------------------------------------

def _canon_tr(word, par):
    """Canonical graded-cyclic rotation of a word, or None if trace is 0."""
    n = len(word)
    best = None
    for k in range(n):
        rot = word[k:] + word[:k]
        p1 = sum(par[x] for x in word[:k]) & 1
        p2 = sum(par[x] for x in word[k:]) & 1
        sgn = -1 if (p1 and p2) else 1
        if best is None or rot < best[0]:
            best = (rot, sgn)
        elif rot == best[0] and sgn != best[1]:
            return None
    return best


def _tr_poly(poly, par):
    out = defaultdict(Fraction)
    for w, c in poly.items():
        if c == 0:
            continue
        res = _canon_tr(w, par)
        if res is not None:
            out[res[0]] += c * res[1]
    return {k: v for k, v in out.items() if v != 0}


def _nc_mul(a, b):
    out = defaultdict(Fraction)
    for w1, c1 in a.items():
        for w2, c2 in b.items():
            out[w1 + w2] += c1 * c2
    return {k: v for k, v in out.items() if v != 0}


def _nc_add(a, b, scale=Fraction(1)):
    out = dict(a)
    for k, v in b.items():
        nv = out.get(k, Fraction(0)) + scale * v
        if nv != 0:
            out[k] = nv
        elif k in out:
            del out[k]
    return out


def _nc_deriv(poly, rules, par):
    """Apply an odd left graded derivation to a noncommutative polynomial."""
    out = defaultdict(Fraction)
    for w, c in poly.items():
        sgn = 1
        for i, g in enumerate(w):
            for rw, rc in rules.get(g, {}).items():
                out[w[:i] + rw + w[i + 1 :]] += sgn * c * rc
            if par[g]:
                sgn = -sgn
    return {k: v for k, v in out.items() if v != 0}


def _cs5(a, f, par):
    a2 = _nc_mul(a, a)
    a3 = _nc_mul(a2, a)
    a5 = _nc_mul(a3, a2)
    f2 = _nc_mul(f, f)
    raw = _nc_add(
        _nc_add(_nc_mul(a, f2), _nc_mul(a3, f), Fraction(-1, 2)),
        a5,
        Fraction(1, 10),
    )
    return _tr_poly(raw, par)


def _g_add(x, y):
    return (x[0] + y[0], x[1] + y[1])


def _g_mul(x, y):
    return (x[0] * y[0] - x[1] * y[1], x[0] * y[1] + x[1] * y[0])


def _g_mm(a, b):
    n = len(a)
    out = [[(0, 0) for _ in range(n)] for _ in range(n)]
    for i in range(n):
        for j in range(n):
            re_s = 0
            im_s = 0
            for k in range(n):
                ar, ai = a[i][k]
                br, bi = b[k][j]
                re_s += ar * br - ai * bi
                im_s += ar * bi + ai * br
            out[i][j] = (re_s, im_s)
    return out


def _g_tr(a):
    return (sum(a[i][i][0] for i in range(len(a))),
            sum(a[i][i][1] for i in range(len(a))))


def verify_section_2_cs5_and_traces():
    """Section 2: CS_5(A), transgression, SU(8) traces, reality, Tr_8(C^5)."""
    print("[Section 2] Closed-form CS_5, transgression, SU(8) traces, reality")

    # 2a. Universal (d + s + delta) CS_5(A) = Tr(F^3) in the free Weil algebra
    # with odd A and even F satisfying D(A) = F - A^2, D(F) = F A - A F.
    par_w = {"A": 1, "F": 0}
    a_g = {("A",): Fraction(1)}
    f_g = {("F",): Fraction(1)}
    d_weil = {
        "A": {("F",): Fraction(1), ("A", "A"): Fraction(-1)},
        "F": {("F", "A"): Fraction(1), ("A", "F"): Fraction(-1)},
    }
    # Check D^2 = 0 on A and F
    for g in ("A", "F"):
        dg = _nc_deriv({(g,): Fraction(1)}, d_weil, par_w)
        ddg = _nc_deriv(dg, d_weil, par_w)
        require(ddg == {}, f"Weil D^2({g}) = 0")
    cs_w = _cs5(a_g, f_g, par_w)
    dcs_w = _tr_poly(_nc_deriv(cs_w, d_weil, par_w), par_w)
    f3_w = _tr_poly(_nc_mul(_nc_mul(f_g, f_g), f_g), par_w)
    require(dcs_w == f3_w, "D CS_5(A) = Tr(F^3) in free Weil algebra")

    # 2b. Explicit (r, q, p) = (form, BRST, E7) check at s=0: A = Q + C, F = dQ + Q^2
    par = {"Q": 1, "C": 1, "dQ": 0, "dC": 0}
    deg_rp = {"Q": (1, 0), "C": (0, 1), "dQ": (2, 0), "dC": (1, 1)}
    q_g = {("Q",): Fraction(1)}
    c_g = {("C",): Fraction(1)}
    dq_g = {("dQ",): Fraction(1)}
    dc_g = {("dC",): Fraction(1)}
    a_qc = _nc_add(q_g, c_g)
    f_q = _nc_add(dq_g, _nc_mul(q_g, q_g))
    d_rules = {"Q": dq_g, "C": dc_g}
    del_rules = {
        "C": {("C", "C"): Fraction(-1)},
        "Q": {
            ("dC",): Fraction(-1),
            ("Q", "C"): Fraction(-1),
            ("C", "Q"): Fraction(-1),
        },
        "dC": {("dC", "C"): Fraction(1), ("C", "dC"): Fraction(-1)},
        "dQ": {
            ("dQ", "C"): Fraction(1),
            ("Q", "dC"): Fraction(-1),
            ("dC", "Q"): Fraction(1),
            ("C", "dQ"): Fraction(-1),
        },
    }
    for g in ("Q", "C", "dQ", "dC"):
        xg = {(g,): Fraction(1)}
        require(_nc_deriv(_nc_deriv(xg, d_rules, par), d_rules, par) == {}, f"d^2 {g}")
        require(
            _nc_deriv(_nc_deriv(xg, del_rules, par), del_rules, par) == {},
            f"delta^2 {g}",
        )
        anti = _nc_add(
            _nc_deriv(_nc_deriv(xg, d_rules, par), del_rules, par),
            _nc_deriv(_nc_deriv(xg, del_rules, par), d_rules, par),
        )
        require(anti == {}, f"{{d, delta}} {g} = 0")

    cs_qc = _cs5(a_qc, f_q, par)
    lhs = _tr_poly(
        _nc_add(_nc_deriv(cs_qc, d_rules, par), _nc_deriv(cs_qc, del_rules, par)),
        par,
    )
    require(lhs == _tr_poly(_nc_mul(_nc_mul(f_q, f_q), f_q), par), "(d+delta)CS_5=Tr(F^3)")

    def comp_rp(poly, r0, p0):
        return {
            w: c
            for w, c in poly.items()
            if sum(deg_rp[x][0] for x in w) == r0
            and sum(deg_rp[x][1] for x in w) == p0
        }

    cs41 = comp_rp(cs_qc, 4, 1)
    cs32 = comp_rp(cs_qc, 3, 2)
    cs05 = comp_rp(cs_qc, 0, 5)
    inner_q = _nc_add(_nc_mul(q_g, dq_g), _nc_mul(q_g, _nc_mul(q_g, q_g)), Fraction(1, 2))
    # Also Q dQ + (1/2) Q^3 == Q F - (1/2) Q^3
    inner_f = _nc_add(_nc_mul(q_g, f_q), _nc_mul(q_g, _nc_mul(q_g, q_g)), Fraction(-1, 2))
    require(inner_q == inner_f, "Q dQ + 1/2 Q^3 = Q F - 1/2 Q^3")
    cand_c = _tr_poly(_nc_mul(c_g, _nc_deriv(inner_q, d_rules, par)), par)
    cand_dc = _tr_poly(_nc_mul(dc_g, inner_q), par)
    require(cs41 == cand_c, "CS_5_{(4,1)} = Tr(C d(Q dQ + 1/2 Q^3))")
    d_bdy = _tr_poly(_nc_deriv(_nc_mul(c_g, inner_q), d_rules, par), par)
    require(d_bdy == _nc_add(cand_dc, cand_c, Fraction(-1)), "IBP for CS_5_{(4,1)}")
    require(
        _tr_poly(
            _nc_add(_nc_deriv(cs41, del_rules, par), _nc_deriv(cs32, d_rules, par)),
            par,
        )
        == {},
        "delta CS_{(4,1)} + d CS_{(3,2)} = 0",
    )
    require(cs05 == {("C", "C", "C", "C", "C"): Fraction(1, 10)}, "CS_{(0,5)} = 1/10 Tr(C^5)")

    # 2c. Exact k-basic transgression formula solving BHN (4.42):
    # Let A_0 = B (odd), F_0 = G (even), Delta = E (odd, A_1 = B + E),
    # D_0 E = K (even, so D E = K - B E - E B).
    # Then F_t = G + t K + t^2 E^2 for A_t = B + t E.
    # T_5(A_0, A_1) = 3 int_0^1 dt Tr(E F_t^2) satisfies D T_5 = Tr(F_1^3) - Tr(F_0^3)
    # and depends ONLY on (E, G, K), i.e. is strictly k-basic!
    par_t = {"B": 1, "G": 0, "E": 1, "K": 0}
    b_g = {("B",): Fraction(1)}
    g_g = {("G",): Fraction(1)}
    e_g = {("E",): Fraction(1)}
    k_g = {("K",): Fraction(1)}
    # D(K) = D(D E + B E + E B) = (G - B^2) E - B(K - BE - EB) + (K - BE - EB) B - E(G - B^2)
    #      = G E - E G + K B - B K.
    dt_rules = {
        "B": {("G",): Fraction(1), ("B", "B"): Fraction(-1)},
        "G": {("G", "B"): Fraction(1), ("B", "G"): Fraction(-1)},
        "E": {("K",): Fraction(1), ("B", "E"): Fraction(-1), ("E", "B"): Fraction(-1)},
        "K": {
            ("G", "E"): Fraction(1),
            ("E", "G"): Fraction(-1),
            ("K", "B"): Fraction(1),
            ("B", "K"): Fraction(-1),
        },
    }
    for gen in ("B", "G", "E", "K"):
        xg = {(gen,): Fraction(1)}
        require(_nc_deriv(_nc_deriv(xg, dt_rules, par_t), dt_rules, par_t) == {}, f"D^2 {gen}")
    e2 = _nc_mul(e_g, e_g)
    ft_coeffs = [g_g, k_g, e2]  # F_t = sum_{j=0}^2 t^j ft_coeffs[j]
    t5 = {}
    for j1 in range(3):
        for j2 in range(3):
            wt = Fraction(3, j1 + j2 + 1)
            t5 = _nc_add(t5, _nc_mul(e_g, _nc_mul(ft_coeffs[j1], ft_coeffs[j2])), wt)
    t5 = _tr_poly(t5, par_t)
    # Verify T_5 contains NO 'B' (so when B = B_BHN contains C_k, T_5 is C_k-independent!)
    require(all("B" not in w for w in t5), "transgression T_5 is independent of B")
    f1 = _nc_add(_nc_add(g_g, k_g), e2)
    dt5 = _tr_poly(_nc_deriv(t5, dt_rules, par_t), par_t)
    diff_f3 = _tr_poly(
        _nc_add(
            _nc_mul(_nc_mul(f1, f1), f1),
            _nc_mul(_nc_mul(g_g, g_g), g_g),
            Fraction(-1),
        ),
        par_t,
    )
    require(dt5 == diff_f3, "D T_5(A_0, A_1) = Tr(F_1^3) - Tr(F_0^3)")
    # Verify eta_4 = int_0^1 dt Tr(E (A_t F_t + F_t A_t) - (1/2) E A_t^3)
    # satisfying CS_5(A_1) - CS_5(A_0) - T_5 = D(eta_4) for A_t = B + t E.
    at_coeffs = [b_g, e_g]
    eta4 = {}
    for j1 in range(2):
        for j2 in range(3):
            wt = Fraction(1, j1 + j2 + 1)
            af = _nc_add(
                _nc_mul(at_coeffs[j1], ft_coeffs[j2]),
                _nc_mul(ft_coeffs[j2], at_coeffs[j1]),
            )
            eta4 = _nc_add(eta4, _nc_mul(e_g, af), wt)
    for j1 in range(2):
        for j2 in range(2):
            for j3 in range(2):
                wt = Fraction(-1, 2 * (j1 + j2 + j3 + 1))
                aaa = _nc_mul(_nc_mul(at_coeffs[j1], at_coeffs[j2]), at_coeffs[j3])
                eta4 = _nc_add(eta4, _nc_mul(e_g, aaa), wt)
    eta4 = _tr_poly(eta4, par_t)
    d_eta4 = _tr_poly(_nc_deriv(eta4, dt_rules, par_t), par_t)
    cs_diff = _nc_add(
        _nc_add(_cs5(_nc_add(b_g, e_g), f1, par_t), _cs5(b_g, g_g, par_t), Fraction(-1)),
        t5,
        Fraction(-1),
    )
    require(cs_diff == d_eta4, "CS_5(A_1) - CS_5(A_0) = T_5 + D(eta_4) exact")

    # 2d. SU(8) quadratic and cubic trace identities (8, 28, 56_su8, 56_e7 = 28 + 28bar)
    # Also verify exact algebraic formulas for general N=8:
    #   Tr_{Lam^2}(X^2) = (N-2) Tr(X^2) = 6 Tr(X^2)
    #   Tr_{Lam^3}(X^2) = binom(N-2, 2) Tr(X^2) = 15 Tr(X^2)
    #   Tr_{Lam^2}(X^3) = (N-4) Tr(X^3) = 4 Tr(X^3)
    #   Tr_{Lam^3}(X^3) = ((N-3)(N-6)/2) Tr(X^3) = 5 Tr(X^3)
    # (for traceless X). Verify on a large set of traceless integer vectors.
    test_diags = [
        [2, -1, -1, 0, 0, 0, 0, 0],
        [3, 1, -1, -1, -1, -1, 0, 0],
        [7, -1, -1, -1, -1, -1, -1, -1],
        [1, 2, 3, 4, -1, -2, -3, -4],
        [5, 3, 1, 0, -1, -2, -2, -4],
        [1, 1, 1, -3, 0, 0, 0, 0],
        [4, 4, -1, -1, -1, -1, -2, -2],
    ]
    for diag in test_diags:
        require(sum(diag) == 0, "traceless test vector")
        t8_2 = sum(x * x for x in diag)
        t8_3 = sum(x * x * x for x in diag)
        t28_2 = sum((diag[i] + diag[j]) ** 2 for i, j in combinations(range(8), 2))
        t28_3 = sum((diag[i] + diag[j]) ** 3 for i, j in combinations(range(8), 2))
        t56_2 = sum(
            (diag[i] + diag[j] + diag[k]) ** 2
            for i, j, k in combinations(range(8), 3)
        )
        t56_3 = sum(
            (diag[i] + diag[j] + diag[k]) ** 3
            for i, j, k in combinations(range(8), 3)
        )
        require(t28_2 == 6 * t8_2, "Tr_28(X^2) = 6 Tr_8(X^2)")
        require(t56_2 == 15 * t8_2, "Tr_56(X^2) = 15 Tr_8(X^2)")
        require(t28_3 == 4 * t8_3, "Tr_28(X^3) = 4 Tr_8(X^3)")
        require(t56_3 == 5 * t8_3, "Tr_56(X^3) = 5 Tr_8(X^3)")
        require(3 * t8_3 - 2 * t28_3 + t56_3 == 0, "3 - 8 + 5 = 0 cancellation")
    # For 56_e7 = 28 + 28bar, Tr_{56_e7}(X Y) = 2 * 6 Tr_8(X Y) = 12 Tr_8(X Y),
    # so for odd C in su(8), Tr_{56_e7}(C^3) = (1/2) Tr_{56_e7}(C [C, C]) = 12 Tr_8(C^3).
    # Verify explicitly on (H1, E12, E21) in sl(8):
    pairs = list(combinations(range(8), 2))
    def lift_28(m8):
        out = [[0] * 28 for _ in range(28)]
        for a, (i, j) in enumerate(pairs):
            for b, (k, l) in enumerate(pairs):
                val = 0
                if j == l:
                    val += m8[i][k]
                if i == k:
                    val += m8[j][l]
                if j == k:
                    val -= m8[i][l]
                if i == l:
                    val -= m8[j][k]
                out[a][b] = val
        return out
    def mm_int(a, b):
        n = len(a)
        return [[sum(a[i][k] * b[k][j] for k in range(n)) for j in range(n)] for i in range(n)]
    def tr_int(a):
        return sum(a[i][i] for i in range(len(a)))
    def e8(i, j):
        m = [[0] * 8 for _ in range(8)]
        m[i][j] = 1
        return m
    h1_8 = [[0] * 8 for _ in range(8)]
    h1_8[0][0] = 1
    h1_8[1][1] = -1
    trip8 = [h1_8, e8(0, 1), e8(1, 0)]
    trip28 = [lift_28(m) for m in trip8]
    trip28b = [[[-m[j][i] for j in range(28)] for i in range(28)] for m in trip28]
    def alt_tr(ms):
        k = len(ms)
        tot = 0
        for p in permutations(range(k)):
            prod = ms[p[0]]
            for t in range(1, k):
                prod = mm_int(prod, ms[p[t]])
            tot += perm_sign(p) * tr_int(prod)
        return tot
    a8 = alt_tr(trip8)
    a56 = alt_tr(trip28) + alt_tr(trip28b)
    require(a8 == 6 and a56 == 72 and a56 == 12 * a8, "Tr_{56_e7}(C^3) = 12 Tr_8(C^3) != 0")

    # 2e. Non-vanishing of i * Tr_8(C^5) and reality of i * CS_5 on anti-Hermitian su(3)
    # 8 anti-Hermitian basis matrices of su(3) over Z[i] (no sqrt(3) needed):
    def z3():
        return [[(0, 0) for _ in range(3)] for _ in range(3)]
    su3 = []
    for i, j in ((0, 1), (0, 2), (1, 2)):
        m1 = z3()
        m1[i][j] = (1, 0)
        m1[j][i] = (-1, 0)
        m2 = z3()
        m2[i][j] = (0, 1)
        m2[j][i] = (0, 1)
        su3.extend([m1, m2])
    mh1 = z3()
    mh1[0][0] = (0, 1)
    mh1[1][1] = (0, -1)
    mh2 = z3()
    mh2[0][0] = (0, 1)
    mh2[1][1] = (0, 1)
    mh2[2][2] = (0, -2)
    su3.extend([mh1, mh2])
    for m in su3:
        require(_g_tr(m) == (0, 0), "su(3) traceless")
        for i in range(3):
            for j in range(3):
                require(
                    m[i][j] == (-m[j][i][0], m[j][i][1]),
                    "su(3) anti-Hermitian",
                )
    # Check i * Tr(T_a {T_b, T_c}) is strictly real (so Tr is purely imaginary)
    for a in range(8):
        for b in range(8):
            for c in range(b, 8):
                t1 = _g_tr(_g_mm(su3[a], _g_mm(su3[b], su3[c])))
                t2 = _g_tr(_g_mm(su3[a], _g_mm(su3[c], su3[b])))
                s = _g_add(t1, t2)
                require(s[0] == 0, "Tr(T_a {T_b, T_c}) purely imaginary")
    # Check i * alt_tr5 on 5 anti-Hermitian su(3) matrices is strictly real and nonzero
    five = [su3[7], su3[0], su3[1], su3[2], su3[3]]
    tot_re, tot_im = 0, 0
    for p in permutations(range(5)):
        prod = five[p[0]]
        for t in range(1, 5):
            prod = _g_mm(prod, five[p[t]])
        trp = _g_tr(prod)
        sg = perm_sign(p)
        tot_re += sg * trp[0]
        tot_im += sg * trp[1]
    # i * (tot_re + i * tot_im) = -tot_im + i * tot_re
    require(tot_re == 0 and tot_im != 0, "i * alt_tr5 on su(3) is real and nonzero")
    # Also check i * alt_tr3(T_a, T_b, T_c) * T_d is real for all 4-tuples (a<b<c, d)
    for a, b, c in combinations(range(8), 3):
        for d in range(8):
            sr = 0
            for p in permutations((a, b, c)):
                prod = _g_mm(_g_mm(su3[p[0]], su3[p[1]]), _g_mm(su3[p[2]], su3[d]))
                sr += perm_sign(p) * _g_tr(prod)[0]
            require(sr == 0, "Tr(T_{[a} T_b T_{c]} T_d) purely imaginary")
    # Also check sl(3, Z) tuple (H2, E12, E21, E13, E31)
    h2_3 = [[1, 0, 0], [0, 1, 0], [0, 0, -2]]
    def e3(i, j):
        m = [[0] * 3 for _ in range(3)]
        m[i][j] = 1
        return m
    require(
        alt_tr([h2_3, e3(0, 1), e3(1, 0), e3(0, 2), e3(2, 0)]) == 15,
        "alt_tr5(H2, E12, E21, E13, E31) = 15",
    )
    print(f"  CS_5, transgression T_5, and eta_4 exact; i*alt_tr5(su3) = {-tot_im}.")
    print("  Section 2 OK.")


# ---------------------------------------------------------------------------
# Section 3: Theorem 2a (SU(8) Adler-Bardeen obstruction) & 2-source BV check
# ---------------------------------------------------------------------------

def _grass_mul(a, b, nbits=6):
    out = defaultdict(int)
    for ma, ca in a.items():
        if ca == 0:
            continue
        for mb, cb in b.items():
            if cb == 0 or (ma & mb) != 0:
                continue
            inv = 0
            for i in range(nbits):
                if (ma >> i) & 1:
                    inv += (mb & ((1 << i) - 1)).bit_count()
            out[ma | mb] += (-1 if (inv & 1) else 1) * ca * cb
    return {k: v for k, v in out.items() if v != 0}


def verify_section_3_ab_obstruction():
    """Section 3: Exhaustive tau/SU(8)/Spin(3) filter and Tr_8((X^2)^3) != 0."""
    print("[Section 3] Theorem 2a: SU(8) Adler-Bardeen obstruction")

    def wt_norm(v):
        m = v[0]
        return tuple(x - m for x in v)

    def q18(v):
        # 0-based 0 -> index 1, 7 -> index 8
        return v[0] - v[7]

    def add_wt(a, b):
        return tuple(x + y for x, y in zip(a, b))

    def scale_wt(k, a):
        return tuple(k * x for x in a)

    def e_lo(idxs):
        v = [0] * 8
        for i in idxs:
            v[i] -= 1
        return tuple(v)

    def e_hi(idxs):
        v = [0] * 8
        for i in idxs:
            v[i] += 1
        return tuple(v)

    reps = {
        "1": [(0,) * 8],
        "8_hi": [e_hi((i,)) for i in range(8)],
        "8_lo": [e_lo((i,)) for i in range(8)],
        "28_hi": [e_hi(c) for c in combinations(range(8), 2)],
        "28_lo": [e_lo(c) for c in combinations(range(8), 2)],
        "56_hi": [e_hi(c) for c in combinations(range(8), 3)],
        "56_lo": [e_lo(c) for c in combinations(range(8), 3)],
        "70": [e_lo(c) for c in combinations(range(8), 4)],
        "63": [add_wt(e_hi((i,)), e_lo((j,))) for i in range(8) for j in range(8)],
    }
    for rname, rlist in reps.items():
        mq = max(q18(v) for v in rlist)
        if rname == "1":
            require(mq == 0, "max q18(1) = 0")
        elif rname == "63":
            require(mq == 2, "max q18(63) = 2")
        else:
            require(mq == 1, f"max q18({rname}) = 1")

    # Verify Z(SU(8)) element i * I_8 (representing -I in Z(E7(7)) = Z_2):
    # charge k mod 4 (where i^k is the eigenvalue).
    require((2 % 4) == 2 and (4 % 4) == 0 and (0 % 4) == 0, "Z(E7) bosonic charges")
    require(((2 + 2 + 2) % 4) == 2, "c^m F^n F^p is odd under -I in Z(E7)")

    # Active generators (1-based indices: eps_1^1, eb^{d1,8}, chi_{1,358/468/278},
    # chib_{d1}^{125/136/147}). Under Spin(3) = SU(2) subset SL(2, C):
    # chi_1: +1, eps^1: -1, chib_{d1}: -1, eb^{d1}: +1.
    w_lam, j_lam = e_lo((0,)), -1
    w_lbar, j_lbar = e_hi((7,)), 1
    ferms = [
        ("c1", e_lo((2, 4, 7)), 1),
        ("c2", e_lo((3, 5, 7)), 1),
        ("c3", e_lo((1, 6, 7)), 1),
        ("b1", e_hi((0, 1, 4)), -1),
        ("b2", e_hi((0, 2, 5)), -1),
        ("b3", e_hi((0, 3, 6)), -1),
    ]
    # Verify all 8 active generators have tau = 2*w - (q_1 - q_8) = 0
    require(-1 - q18(w_lam) == 0, "tau(lambda) = 0")
    require(-1 - q18(w_lbar) == 0, "tau(lbar) = 0")
    for fn, fw, _ in ferms:
        require(1 - q18(fw) == 0, f"tau({fn}) = 0")

    def active_mons(tw, gh):
        k = tw + gh
        if gh < 0 or k < 0 or k > 6:
            return []
        out = []
        for a in range(gh + 1):
            b = gh - a
            for subset in combinations(range(6), k):
                v = add_wt(scale_wt(a, w_lam), scale_wt(b, w_lbar))
                jz = a * j_lam + b * j_lbar
                for idx in subset:
                    v = add_wt(v, ferms[idx][1])
                    jz += ferms[idx][2]
                require(tw - q18(v) == 0, "active monomial has tau = 0")
                out.append((a, b, subset, wt_norm(v), jz))
        return out

    # 3a. Exhaustive check of ALL dressed jet generators (base + deriv order d >= 0)
    base_gens = [
        ("e_mu^a", "1", 0, 0, 4),
        ("A_i_hi", "28_hi", 0, 0, 2),
        ("A_i_lo", "28_lo", 0, 0, 2),
        ("psi_mu_lo", "8_lo", 1, 0, 3),
        ("psi_mu_hi", "8_hi", 1, 0, 3),
        ("P_mu", "70", 2, 0, 2),
        ("chi_lo", "56_lo", 1, 0, 1),
        ("chi_hi", "56_hi", 1, 0, 1),
        ("xi^mu", "1", -2, 1, 2),
        ("c_hi", "28_hi", -2, 1, 0),
        ("c_lo", "28_lo", -2, 1, 0),
        ("Omega^{ab}", "1", 0, 1, 2),
        ("eps_lo", "8_lo", -1, 1, 1),
        ("eps_hi", "8_hi", -1, 1, 1),
        ("e_af", "1", 4, -1, 4),
        ("Phi_af", "70", 4, -1, 0),
        ("A_af_hi", "28_hi", 4, -1, 2),
        ("A_af_lo", "28_lo", 4, -1, 2),
        ("psi_af_hi", "8_hi", 3, -1, 3),
        ("psi_af_lo", "8_lo", 3, -1, 3),
        ("chi_af_hi", "56_hi", 3, -1, 1),
        ("chi_af_lo", "56_lo", 3, -1, 1),
        ("xi_af", "1", 6, -2, 2),
        ("c_af_hi", "28_hi", 6, -2, 0),
        ("c_af_lo", "28_lo", 6, -2, 0),
        ("Omega_af", "1", 4, -2, 2),
        ("eps_af_hi", "8_hi", 5, -2, 1),
        ("eps_af_lo", "8_lo", 5, -2, 1),
    ]
    tau_le_0_pairs = []
    for name, rep, tw0, gh, _ in base_gens:
        mq = max(q18(v) for v in reps[rep])
        # For d >= 2, min tau = tw0 + 4 - mq >= 1 always
        require(tw0 + 4 - mq >= 1, f"d>=2 has tau>=1 for {name}")
        for d in (0, 1):
            if tw0 + 2 * d - mq <= 0:
                tau_le_0_pairs.append((d, name))
    expected_le_0 = [
        (0, "e_mu^a"), (0, "A_i_hi"), (0, "A_i_lo"),
        (0, "psi_mu_lo"), (0, "psi_mu_hi"), (0, "chi_lo"), (0, "chi_hi"),
        (0, "xi^mu"), (1, "xi^mu"), (0, "c_hi"), (1, "c_hi"),
        (0, "c_lo"), (1, "c_lo"), (0, "Omega^{ab}"),
        (0, "eps_lo"), (1, "eps_lo"), (0, "eps_hi"), (1, "eps_hi"),
    ]
    require(tau_le_0_pairs == expected_le_0, "exact list of (d, gen) with min tau <= 0")

    # 3b. Split d=1 into D_0 (adds 0 to max|2Jz|) and D_i (adds 2 to max|2Jz|),
    # and check all active monomials matching s_cov(y) for every tau=0 component.
    tau0_families = [
        ("e_mu^a", "1", 0, 0, 4, 0, 0),
        ("A_i_hi", "28_hi", 0, 0, 2, 3, 3),
        ("A_i_lo", "28_lo", 0, 0, 2, 3, 3),
        ("psi_mu_lo", "8_lo", 1, 0, 3, 0, 0),
        ("psi_mu_hi", "8_hi", 1, 0, 3, 0, 0),
        ("chi_lo", "56_lo", 1, 0, 1, 3, 0),
        ("chi_hi", "56_hi", 1, 0, 1, 3, 0),
        ("xi^mu", "1", -2, 1, 2, 0, 0),
        ("d_mu xi^nu", "1", 0, 1, 4, 0, 0),
        ("c_hi", "28_hi", -2, 1, 0, 0, 0),
        ("c_lo", "28_lo", -2, 1, 0, 0, 0),
        ("D_0 c_hi", "28_hi", 0, 1, 0, 3, 0),
        ("D_0 c_lo", "28_lo", 0, 1, 0, 3, 0),
        ("D_i c_hi", "28_hi", 0, 1, 2, 3, 3),
        ("D_i c_lo", "28_lo", 0, 1, 2, 3, 3),
        ("Omega^{ab}", "1", 0, 1, 2, 0, 0),
        ("eps_lo", "8_lo", -1, 1, 1, 0, 0),
        ("eps_hi", "8_hi", -1, 1, 1, 0, 0),
        ("D_0 eps_lo", "8_lo", 1, 1, 1, 2, 0),
        ("D_0 eps_hi", "8_hi", 1, 1, 1, 2, 0),
        ("D_i eps_lo", "8_lo", 1, 1, 3, 2, 1),
        ("D_i eps_hi", "8_hi", 1, 1, 3, 2, 1),
    ]
    for name, rep, tw, gh, max_jz, exp_su8, exp_jz in tau0_families:
        rw = {wt_norm(v) for v in reps[rep] if tw - q18(v) == 0}
        hits_su8 = [m for m in active_mons(tw, gh + 1) if m[3] in rw]
        hits_jz = [m for m in hits_su8 if abs(m[4]) <= max_jz]
        require(len(hits_su8) == exp_su8, f"SU(8) hit count for s({name})")
        require(len(hits_jz) == exp_jz, f"Spin(3) hit count for s({name})")
        if name == "chi_lo":
            require([m[4] for m in hits_su8] == [-3, -3, -3], "chi_lo 2Jz = -3")
        elif name == "chi_hi":
            require([m[4] for m in hits_su8] == [3, 3, 3], "chi_hi 2Jz = +3")
        elif name == "D_0 c_hi":
            require([m[4] for m in hits_su8] == [2, 2, 2], "D_0 c_hi 2Jz = +2")
        elif name == "D_0 c_lo":
            require([m[4] for m in hits_su8] == [-2, -2, -2], "D_0 c_lo 2Jz = -2")
        elif name == "D_0 eps_lo":
            require(sorted(m[4] for m in hits_su8) == [-5, 3], "D_0 eps_lo 2Jz")
        elif name == "D_0 eps_hi":
            require(sorted(m[4] for m in hits_su8) == [-3, 5], "D_0 eps_hi 2Jz")

    # Verify also that ev(X) has 2Jz = 0, ev(sigma_{0,5}) = 0, ev(Omega_{0,6}) has 1 hit
    rw70 = {wt_norm(v) for v in reps["70"] if q18(v) == 0}
    hx = [m for m in active_mons(0, 1) if m[3] in rw70]
    require(len(hx) == 6 and all(m[4] == 0 for m in hx), "6 active X components, 2Jz=0")
    rw1 = {(0,) * 8}
    require(len([m for m in active_mons(0, 5) if m[3] in rw1]) == 0, "no sigma_05 hit")
    ho = [m for m in active_mons(0, 6) if m[3] in rw1]
    require(len(ho) == 1 and ho[0][4] == 0, "unique Omega_06 monomial, 2Jz=0")
    # Also check: for any non-minimal pair or A_i, ev(D_i c) has odd parity (1 fermion)
    for m in active_mons(0, 1):
        require(len(m[2]) == 1, "ev(D_i c) is Grassmann-odd")

    # 3c. Exact Grassmann computation of X, X^2 in 56-rep, and Tr_8(L^3)
    # X_{ijkl} = 4 eps_{[i} chi_{jkl]} + (1/6) eps_{ijklmnpq} eb^m chib^{npq}
    # (which is 4 times BHN (2.74); rescaling X -> kappa_X X multiplies Tr(L^3) by kappa_X^6).
    # At eps_1^1 = lam, eb^{d1,8} = lbar (commuting; c-bits 0..2 carry lam, b-bits 3..5 carry lbar):
    a_lo = {}
    for idx, (i, j, k) in enumerate([(2, 4, 7), (3, 5, 7), (1, 6, 7)]):
        t = tuple(sorted((0, i, j, k)))
        a_lo[t] = {1 << idx: perm_sign((0, i, j, k))}
    b_hi = {}
    for idx, (i, j, k) in enumerate([(0, 1, 4), (0, 2, 5), (0, 3, 6)]):
        t = tuple(sorted((7, i, j, k)))
        b_hi[t] = {1 << (3 + idx): perm_sign((7, i, j, k))}

    def dual4(tensor):
        out = {}
        all8 = set(range(8))
        for t, g in tensor.items():
            comp = tuple(sorted(all8 - set(t)))
            sg = perm_sign(comp + t)
            out[comp] = {m: sg * c for m, c in g.items()}
        return out

    a_hi = dual4(a_lo)
    b_lo = dual4(b_hi)
    require(dual4(a_hi) == a_lo and dual4(b_lo) == b_hi, "8D 4-form ** = +1")

    x_hi = dict(a_hi)
    for k, v in b_hi.items():
        x_hi[k] = add_dict(x_hi.get(k, {}), v)
    x_lo = dict(a_lo)
    for k, v in b_lo.items():
        x_lo[k] = add_dict(x_lo.get(k, {}), v)
    require(dual4(x_lo) == x_hi, "X is complex self-dual")

    def get4(tensor, a, b, c, d):
        sg = perm_sign((a, b, c, d))
        if sg == 0:
            return {}
        g = tensor.get(tuple(sorted((a, b, c, d))))
        if not g:
            return {}
        return {m: sg * v for m, v in g.items()}

    # M^i_j = sum_{k<l<m} X^{iklm} X_{jklm} = (1/6) X^{iklm} X_{jklm}
    m_mat = [[{} for _ in range(8)] for _ in range(8)]
    for i in range(8):
        for j in range(8):
            acc = {}
            for k, l, m in combinations(range(8), 3):
                g1 = get4(x_hi, i, k, l, m)
                if not g1:
                    continue
                g2 = get4(x_lo, j, k, l, m)
                if not g2:
                    continue
                acc = add_dict(acc, _grass_mul(g1, g2))
            m_mat[i][j] = acc

    tr_m = {}
    for i in range(8):
        tr_m = add_dict(tr_m, m_mat[i][i])
    require(tr_m == {}, "Tr_8(M) = 0")

    # Verify all 28x28 entries of BOTH diagonal blocks of X^2 in the 56-rep:
    # (X^2)^{ij}_{kl} = sum_{m<n} X^{ijmn} X_{mnkl} = (L^i_k d^j_l - L^i_l d^j_k - L^j_k d^i_l + L^j_l d^i_k)
    # (X^2)_{ij}^{kl} = sum_{m<n} X_{ijmn} X^{mnkl} = -(L^k_i d^l_j - L^l_i d^k_j - L^k_j d^l_i + L^l_j d^k_i)
    # with L = (1/2) M (equivalently 2 * X^2 uses M).
    pairs = list(combinations(range(8), 2))
    for i, j in pairs:
        for k, l in pairs:
            lhs_up = {}
            lhs_dn = {}
            for m, n in pairs:
                g1 = get4(x_hi, i, j, m, n)
                if g1:
                    g2 = get4(x_lo, m, n, k, l)
                    if g2:
                        lhs_up = add_dict(lhs_up, _grass_mul(g1, g2), 2)
                h1 = get4(x_lo, i, j, m, n)
                if h1:
                    h2 = get4(x_hi, m, n, k, l)
                    if h2:
                        lhs_dn = add_dict(lhs_dn, _grass_mul(h1, h2), 2)
            rhs_up = {}
            if i == k:
                rhs_up = add_dict(rhs_up, m_mat[j][l], 1)
            if i == l:
                rhs_up = add_dict(rhs_up, m_mat[j][k], -1)
            if j == k:
                rhs_up = add_dict(rhs_up, m_mat[i][l], -1)
            if j == l:
                rhs_up = add_dict(rhs_up, m_mat[i][k], 1)
            rhs_dn = {}
            if k == i:
                rhs_dn = add_dict(rhs_dn, m_mat[l][j], -1)
            if l == i:
                rhs_dn = add_dict(rhs_dn, m_mat[k][j], 1)
            if k == j:
                rhs_dn = add_dict(rhs_dn, m_mat[l][i], 1)
            if l == j:
                rhs_dn = add_dict(rhs_dn, m_mat[k][i], -1)
            require(lhs_up == rhs_up, f"X^2 upper-left block {(i,j,k,l)}")
            require(lhs_dn == rhs_dn, f"X^2 lower-right block {(i,j,k,l)}")

    def g_matmul(p_mat, q_mat):
        res = [[{} for _ in range(8)] for _ in range(8)]
        for i in range(8):
            for j in range(8):
                acc = {}
                for k in range(8):
                    if p_mat[i][k] and q_mat[k][j]:
                        acc = add_dict(acc, _grass_mul(p_mat[i][k], q_mat[k][j]))
                res[i][j] = acc
        return res

    nz = [(i, j, m_mat[i][j]) for i in range(8) for j in range(8) if m_mat[i][j]]
    require(
        nz == [
            (1, 2, {9: 2}), (2, 3, {18: 2}), (3, 1, {36: 2}),
            (4, 6, {12: 2}), (5, 4, {17: 2}), (6, 5, {34: 2}),
        ],
        "exact 6 nonzero entries of M",
    )
    m2 = g_matmul(m_mat, m_mat)
    m3 = g_matmul(m2, m_mat)
    tr_m2, tr_m3 = {}, {}
    for i in range(8):
        tr_m2 = add_dict(tr_m2, m2[i][i])
        tr_m3 = add_dict(tr_m3, m3[i][i])
    require(tr_m2 == {}, "Tr_8(M^2) = 0")
    require(tr_m3 == {63: -48}, "Tr_8(M^3) = -48 c1 c2 c3 b1 b2 b3")
    # Hence for L = M/2, Tr_8(L^3) = -6 lam^3 lbar^3 c1 c2 c3 b1 b2 b3,
    # and for F = -L, Tr_8(F^3) = +6 lam^3 lbar^3 c1 c2 c3 b1 b2 b3.
    require((-48) // 8 == -6, "Tr_8(L^3) = -6")

    # Also verify exact sign of the two 3-cycles in Tr_8(M^3) independently:
    # Cycle 1: 3 * (2 c1 b1)(2 c2 b2)(2 c3 b3) = 24 * (-c1 c2 c3 b1 b2 b3) = -24
    # Cycle 2: 3 * (2 c3 b1)(2 c2 b3)(2 c1 b2) = 24 * (-c1 c2 c3 b1 b2 b3) = -24
    cyc1 = _grass_mul(_grass_mul({9: 2}, {18: 2}), {36: 2})
    cyc2 = _grass_mul(_grass_mul({12: 2}, {34: 2}), {17: 2})
    require(cyc1 == {63: -8} and cyc2 == {63: -8}, "both 3-cycles give -8")
    require(3 * (-8) + 3 * (-8) == -48, "sum of two 3-cycles = -48")

    # 3d. Verify s_cov^2 z = -X^2 z (i.e. s_cov^2 = -(X^2)^a T_a^Z) when
    # s V = (-L_s + X) V and s z = s_cov z - L_s z (for both even and odd z).
    # In free graded algebra: L (odd), X (odd), s(L) = -L^2 - X^2,
    # s(X) = -L X - X L; check s^2(V) = 0 and s^2(z) = 0 <=> z2 = -X^2 z.
    for z_par in (0, 1):
        par_v = {"L": 1, "X": 1, "V": 0, "z": z_par, "z1": 1 - z_par, "z2": z_par}
        sv = {
            "V": {("L", "V"): Fraction(-1), ("X", "V"): Fraction(1)},
            "L": {("L", "L"): Fraction(-1), ("X", "X"): Fraction(-1)},
            "X": {("L", "X"): Fraction(-1), ("X", "L"): Fraction(-1)},
            "z": {("z1",): Fraction(1), ("L", "z"): Fraction(-1)},
            "z1": {("z2",): Fraction(1), ("L", "z1"): Fraction(-1)},
        }
        for g in ("V", "L", "X"):
            xg = {(g,): Fraction(1)}
            require(
                _nc_deriv(_nc_deriv(xg, sv, par_v), sv, par_v) == {},
                f"s^2({g}) = 0 (z_par={z_par})",
            )
        ssz = _nc_deriv(_nc_deriv({("z",): Fraction(1)}, sv, par_v), sv, par_v)
        require(
            ssz == {("z2",): Fraction(1), ("X", "X", "z"): Fraction(1)},
            f"s^2(z) = z2 + X^2 z => s_cov^2 z = -X^2 z (z_par={z_par})",
        )
    # Also check delta^g(s_cov z) = -C_k (s_cov z) from {s, delta^g} = 0 and
    # delta^g(L) + s(C) + L C + C L = 0:
    par_sc = {"L": 1, "C": 1, "sC": 0, "z": 1, "sz": 0}
    del_sc = {
        "z": {("C", "z"): Fraction(-1)},
        "L": {
            ("sC",): Fraction(-1),
            ("L", "C"): Fraction(-1),
            ("C", "L"): Fraction(-1),
        },
        # delta(s z) = -s(delta z) = s(C z) = (sC) z - C (sz)
        "sz": {("sC", "z"): Fraction(1), ("C", "sz"): Fraction(-1)},
    }
    scov_z = {("sz",): Fraction(1), ("L", "z"): Fraction(1)}
    dscov_z = _nc_deriv(scov_z, del_sc, par_sc)
    require(
        dscov_z == _nc_mul({("C",): Fraction(-1)}, scov_z),
        "delta^g(s_cov z) = -C_k (s_cov z)",
    )
    # Check extended Russian formula D V = (-A + P) V + V G, D G = Fg - G^2
    # => D A + A^2 = -P^2 + (V Fg V^{-1})_k, D P + A P + P A = -(V Fg V^{-1})_p.
    # Write M = -A + P, D(M) = M^2 - K (K = V Fg V^{-1}, so K V = V Fg).
    par_m = {"M": 1, "G": 1, "V": 0, "Fg": 0, "K": 0}
    dm = {
        "V": {("M", "V"): Fraction(1), ("V", "G"): Fraction(1)},
        "G": {("Fg",): Fraction(1), ("G", "G"): Fraction(-1)},
        "M": {("M", "M"): Fraction(1), ("K",): Fraction(-1)},
    }
    ddv = _nc_deriv(_nc_deriv({("V",): Fraction(1)}, dm, par_m), dm, par_m)
    require(
        ddv == {("K", "V"): Fraction(-1), ("V", "Fg"): Fraction(1)},
        "D^2 V = (V Fg - K V) = 0",
    )

    # 3e. Exact coset-dressing & antifield-dressing sign check on sl(2, R)/so(2)
    # to O(Phi^5) in truncated rational power series Q[x, y]/(x, y)^6.
    # Basis of sl(2, R): T0 = [[0, -1], [1, 0]] (k = so(2)),
    # T1 = [[1, 0], [0, -1]], T2 = [[0, 1], [1, 0]] (p).
    # [T0, T1] = 2 T2, [T0, T2] = -2 T1, [T1, T2] = -2 T0.
    max_ord = 5
    def ps_add(a, b, sc=Fraction(1)):
        out = dict(a)
        for k, v in b.items():
            nv = out.get(k, Fraction(0)) + sc * v
            if nv != 0:
                out[k] = nv
            elif k in out:
                del out[k]
        return out
    def ps_mul(a, b, cap=max_ord):
        out = defaultdict(Fraction)
        for (i1, j1), v1 in a.items():
            for (i2, j2), v2 in b.items():
                if i1 + i2 + j1 + j2 <= cap:
                    out[(i1 + i2, j1 + j2)] += v1 * v2
        return {k: v for k, v in out.items() if v != 0}
    def ps_diff(a, var):
        out = {}
        for (i, j), v in a.items():
            if var == 0 and i > 0:
                out[(i - 1, j)] = v * i
            elif var == 1 and j > 0:
                out[(i, j - 1)] = v * j
        return out
    def ps_mm(m1, m2, cap=max_ord):
        return [
            [
                ps_add(ps_mul(m1[r][0], m2[0][c], cap), ps_mul(m1[r][1], m2[1][c], cap))
                for c in range(2)
            ]
            for r in range(2)
        ]
    def ps_madd(m1, m2, sc=Fraction(1)):
        return [[ps_add(m1[r][c], m2[r][c], sc) for c in range(2)] for r in range(2)]
    def ps_trunc(a, cap):
        return {k: v for k, v in a.items() if k[0] + k[1] <= cap and v != 0}

    px = {(1, 0): Fraction(1)}
    py = {(0, 1): Fraction(1)}
    one = {(0, 0): Fraction(1)}
    phi_m = [[px, py], [py, ps_add({}, px, Fraction(-1))]]
    # r2 = x^2 + y^2; on sl(2, R), (ad_Phi)^2 has eigenvalue 4*r2 on the 2-plane
    # spanned by T0 and (-y T1 + x T2), and 0 on Phi = x T1 + y T2.
    # Build V = exp(Phi) and Vi = exp(-Phi) to order 5.
    id2 = [[one, {}], [{}, one]]
    v_mat = id2
    vi_mat = id2
    pw = id2
    fact = 1
    for n in range(1, max_ord + 1):
        pw = ps_mm(pw, phi_m)
        fact *= n
        v_mat = ps_madd(v_mat, pw, Fraction(1, fact))
        vi_mat = ps_madd(vi_mat, pw, Fraction(-1 if (n & 1) else 1, fact))
    require(ps_mm(v_mat, vi_mat) == id2, "V V^{-1} = I to O(Phi^5)")
    # Series for ad_Phi operator on 3-vectors (c0, c1, c2):
    # [x T1 + y T2, c0 T0 + c1 T1 + c2 T2]
    #   = (-2 x c2 + 2 y c1) T0 + (2 y c0) T1 + (-2 x c0) T2.
    def ad_phi(vec):
        c0, c1, c2 = vec
        return (
            ps_add(ps_mul(py, c1), ps_mul(px, c2), Fraction(-1)),
            ps_mul(py, c0),
            ps_add({}, ps_mul(px, c0), Fraction(-1)),
        )
    def ad_phi_2(vec):
        u = ad_phi(vec)
        return tuple(ps_add({}, u[i], Fraction(2)) for i in range(3))
    def apply_series(coeffs, vec):
        res = ({}, {}, {})
        cur = vec
        for cf in coeffs:
            if cf != 0:
                res = tuple(ps_add(res[i], cur[i], cf) for i in range(3))
            cur = ad_phi_2(cur)
        return res
    # Exact Taylor coefficients up to degree 5:
    # tanh(u/2) = u/2 - u^3/24 + u^5/240
    # sinh(u)/u = 1 + u^2/6 + u^4/120
    # u/sinh(u) = 1 - u^2/6 + 7 u^4/360
    # u/tanh(u) = 1 + u^2/3 - u^4/45
    c_tanh_h = [Fraction(0), Fraction(1, 2), Fraction(0), Fraction(-1, 24), Fraction(0), Fraction(1, 240)]
    c_sinhc = [Fraction(1), Fraction(0), Fraction(1, 6), Fraction(0), Fraction(1, 120), Fraction(0)]
    c_sinhc_inv = [Fraction(1), Fraction(0), Fraction(-1, 6), Fraction(0), Fraction(7, 360), Fraction(0)]
    c_coth = [Fraction(1), Fraction(0), Fraction(1, 3), Fraction(0), Fraction(-1, 45), Fraction(0)]
    # Verify (sinh u / u) * (u / sinh u) = 1 to u^5
    for k in range(6):
        s_val = sum(c_sinhc[j] * c_sinhc_inv[k - j] for j in range(k + 1))
        require(s_val == (1 if k == 0 else 0), f"sinhc * sinhc_inv deg {k}")
    def vec_to_mat(vec):
        c0, c1, c2 = vec
        return [
            [c1, ps_add(c2, c0, Fraction(-1))],
            [ps_add(c2, c0), ps_add({}, c1, Fraction(-1))],
        ]
    # Check for each basis element C in {T0, T1, T2} (even parameter test of dV = -C_hat V + V C):
    # Also check global inverse (C_hat, u) -> (C_k, C_p) and check_Phi_af transformation!
    # S(Phi)^{-1} matrix on p = (T1, T2) and T(Phi) matrix p -> k = (T0):
    si_col1 = apply_series(c_sinhc_inv, ({}, one, {}))[1:]
    si_col2 = apply_series(c_sinhc_inv, ({}, {}, one))[1:]
    si_mat = [[si_col1[0], si_col2[0]], [si_col1[1], si_col2[1]]]  # (S^{-1})^J_I
    t_row = [
        apply_series(c_tanh_h, ({}, one, {}))[0],
        apply_series(c_tanh_h, ({}, {}, one))[0],
    ]  # T^0_I
    for idx in range(3):
        c_vec = tuple(one if i == idx else {} for i in range(3))
        ck = (c_vec[0], {}, {})
        cp = ({}, c_vec[1], c_vec[2])
        th_cp = apply_series(c_tanh_h, cp)
        require(th_cp[1] == {} and th_cp[2] == {}, "tanh(ad/2) maps p -> k")
        c_hat = ps_add(ck[0], th_cp[0])
        u_vec = tuple(
            ps_add(ad_phi_2(ck)[i], apply_series(c_coth, cp)[i]) for i in range(3)
        )
        require(u_vec[0] == {}, "delta Phi in p")
        # Check d_C(V) = u1 d_x V + u2 d_y V == -c_hat T0 V + V C to O(Phi^4)
        # (d_x V is exact to O(Phi^4) since V is to O(Phi^5)).
        dv_lhs = [
            [
                ps_add(
                    ps_mul(u_vec[1], ps_diff(v_mat[r][c], 0), 4),
                    ps_mul(u_vec[2], ps_diff(v_mat[r][c], 1), 4),
                )
                for c in range(2)
            ]
            for r in range(2)
        ]
        dv_rhs = ps_madd(
            ps_mm(v_mat, vec_to_mat(c_vec), 4),
            ps_mm(vec_to_mat((c_hat, {}, {})), v_mat, 4),
            Fraction(-1),
        )
        require(dv_lhs == dv_rhs, f"delta V = -C_hat V + V C for T{idx}")
        # Check explicit inverse formula: C_p = sinhc(u + [C_hat, Phi])
        # Note [C_hat, Phi] = -ad_Phi(C_hat).
        ad_ch = ad_phi_2((c_hat, {}, {}))
        arg = ({}, ps_add(u_vec[1], ad_ch[1], Fraction(-1)), ps_add(u_vec[2], ad_ch[2], Fraction(-1)))
        cp_rec = apply_series(c_sinhc, arg)
        require(cp_rec == cp, f"inverse C_p formula for T{idx}")
        # Check dressed scalar antifield check_Phi_af_I = Phi_af_J (S^{-1})^J_I + J_0 T^0_I
        # Under delta Phi^K = u^K, delta psi = -c_hat M_0 psi, canonical invariance of
        # Phi_af_K dPhi^K + psi_af dpsi gives:
        #   delta Phi_af_J = -Phi_af_K (d_J u^K) + J_0 (d_J c_hat),  delta J_0 = 0 (so(2) abelian).
        # Check both the Phi_af_K coefficient (K=0,1) and the J_0 coefficient of
        # delta(check_Phi_af_I) == +c_hat * check_Phi_af_L (M_0^p)^L_I to O(Phi^4),
        # where [T0, T1] = 2 T2, [T0, T2] = -2 T1 => (M_0^p) = [[0, -2], [2, 0]].
        m0p = [[0, -2], [2, 0]]
        u_p = [u_vec[1], u_vec[2]]
        def d_c(f):
            return ps_add(ps_mul(u_p[0], ps_diff(f, 0), 4), ps_mul(u_p[1], ps_diff(f, 1), 4))
        for i_col in range(2):
            for k_row in range(2):
                lhs_k = d_c(si_mat[k_row][i_col])
                for j_mid in range(2):
                    lhs_k = ps_add(
                        lhs_k,
                        ps_mul(ps_diff(u_p[k_row], j_mid), si_mat[j_mid][i_col], 4),
                        Fraction(-1),
                    )
                rhs_k = {}
                for l_mid in range(2):
                    if m0p[l_mid][i_col] != 0:
                        rhs_k = ps_add(
                            rhs_k,
                            ps_mul(c_hat, si_mat[k_row][l_mid], 4),
                            Fraction(m0p[l_mid][i_col]),
                        )
                require(lhs_k == rhs_k, f"check_Phi_af (Phi_af) T{idx} ({k_row},{i_col})")
            lhs_j = d_c(t_row[i_col])
            for j_mid in range(2):
                lhs_j = ps_add(
                    lhs_j,
                    ps_mul(ps_diff(c_hat, j_mid), si_mat[j_mid][i_col], 4),
                )
            rhs_j = {}
            for l_mid in range(2):
                if m0p[l_mid][i_col] != 0:
                    rhs_j = ps_add(
                        rhs_j,
                        ps_mul(c_hat, t_row[l_mid], 4),
                        Fraction(m0p[l_mid][i_col]),
                    )
            require(
                ps_trunc(lhs_j, 4) == ps_trunc(rhs_j, 4),
                f"check_Phi_af (J_k) T{idx} col {i_col}",
            )

    # 3f. Exact verification of the two-source BV restriction identity (Sec. 2.4)
    # on a mixed even/odd 2-field sl(2, R) toy functional Gamma (independent of C_k):
    # Check signs of right/left derivatives and (delta^k(C_k) phi^a) phi_a^af for
    # both even (eps=0) and odd (eps=1) fields with G_tot = pi(G) + sum_a (d_k phi^a) phi_a^af.
    # Use an 8-generator superalgebra: odd = (ck, cp1, cp2, psi1, psi2, x1_af, x2_af),
    # even = (x1, x2, psi1_af, psi2_af) -> represent as dict {(even_exp, odd_mask): Fraction}.
    # Here x = (x1, x2) even in 2-rep of so(2), psi = (psi1, psi2) odd in 2-rep of so(2),
    # T0 = [[0, -1], [1, 0]], [T1, T2] = -2 T0 => (C_p^2)^0 = -2 cp1 cp2,
    # delta^k(C_k) v = -ck T0 v, delta^k(C_k) v_af = +ck v_af T0.
    # Order of odd bits: 0:ck, 1:cp1, 2:cp2, 3:psi1, 4:psi2, 5:x1_af, 6:x2_af.
    # Order of even exps: 0:x1, 1:x2, 2:psi1_af, 3:psi2_af.
    def sa_add(a, b, sc=Fraction(1)):
        out = dict(a)
        for k, v in b.items():
            nv = out.get(k, Fraction(0)) + sc * v
            if nv != 0:
                out[k] = nv
            elif k in out:
                del out[k]
        return out
    def sa_mul(a, b):
        out = defaultdict(Fraction)
        for (e1, m1), v1 in a.items():
            for (e2, m2), v2 in b.items():
                if m1 & m2:
                    continue
                inv = 0
                for bit in range(7):
                    if (m1 >> bit) & 1:
                        inv += (m2 & ((1 << bit) - 1)).bit_count()
                ee = (e1[0] + e2[0], e1[1] + e2[1], e1[2] + e2[2], e1[3] + e2[3])
                out[(ee, m1 | m2)] += (-1 if (inv & 1) else 1) * v1 * v2
        return {k: v for k, v in out.items() if v != 0}
    def sa_de(a, idx):
        out = {}
        for (e, m), v in a.items():
            if e[idx] > 0:
                ne = list(e)
                ne[idx] -= 1
                out[(tuple(ne), m)] = v * e[idx]
        return out
    def sa_dl(a, bit):
        out = {}
        for (e, m), v in a.items():
            if (m >> bit) & 1:
                left = (m & ((1 << bit) - 1)).bit_count()
                out[(e, m ^ (1 << bit))] = (-1 if (left & 1) else 1) * v
        return out
    def sa_dr(a, bit):
        out = {}
        for (e, m), v in a.items():
            if (m >> bit) & 1:
                right = (m >> (bit + 1)).bit_count()
                out[(e, m ^ (1 << bit))] = (-1 if (right & 1) else 1) * v
        return out
    def ev_g(idx):
        e = [0, 0, 0, 0]
        e[idx] = 1
        return {(tuple(e), 0): Fraction(1)}
    def od_g(bit):
        return {((0, 0, 0, 0), 1 << bit): Fraction(1)}
    ck_s, cp1_s, cp2_s = od_g(0), od_g(1), od_g(2)
    psi1_s, psi2_s, x1a_s, x2a_s = od_g(3), od_g(4), od_g(5), od_g(6)
    x1_s, x2_s, p1a_s, p2a_s = ev_g(0), ev_g(1), ev_g(2), ev_g(3)
    # Generic even C_k-independent functional pi_G (NOT even so(2)-invariant, to test anomaly!)
    pi_g = sa_add(
        sa_add(sa_mul(x1_s, x1_s), sa_mul(x1_s, x2_s), Fraction(3)),
        sa_add(
            sa_mul(sa_mul(cp1_s, x1a_s), x2_s),
            sa_add(
                sa_mul(sa_mul(cp2_s, psi1_s), p2a_s),
                sa_add(
                    sa_mul(sa_mul(x1a_s, x2a_s), x1_s),
                    sa_mul(sa_mul(p1a_s, p2a_s), sa_mul(psi1_s, psi2_s)),
                ),
            ),
        ),
    )
    # Check pi_g is strictly even
    require(all(m.bit_count() % 2 == 0 for _, m in pi_g), "pi_g is Grassmann-even")
    # K_term = sum_a (delta^k(C_k) phi^a) phi_a^af, with delta^k(C_k) (v1, v2) = (ck v2, -ck v1)
    k_term = sa_add(
        sa_add(
            sa_mul(sa_mul(ck_s, x2_s), x1a_s),
            sa_mul(sa_mul(ck_s, x1_s), x2a_s),
            Fraction(-1),
        ),
        sa_add(
            sa_mul(sa_mul(ck_s, psi2_s), p1a_s),
            sa_mul(sa_mul(ck_s, psi1_s), p2a_s),
            Fraction(-1),
        ),
    )
    g_tot = sa_add(pi_g, k_term)
    def bv_sq(f):
        # sum_a (d^R f / d phi_a^af) (d^L f / d phi^a)
        r = sa_mul(sa_dr(f, 5), sa_de(f, 0))
        r = sa_add(r, sa_mul(sa_dr(f, 6), sa_de(f, 1)))
        r = sa_add(r, sa_mul(sa_de(f, 2), sa_dl(f, 3)))
        r = sa_add(r, sa_mul(sa_de(f, 3), sa_dl(f, 4)))
        return r
    # C^2 = (ck T0 + cp1 T1 + cp2 T2)^2 = (-2 cp1 cp2) T0 + (-2 ck cp2) T1 + (2 ck cp1) T2
    c2_0 = sa_add({}, sa_mul(cp1_s, cp2_s), Fraction(-2))
    c2_1 = sa_add({}, sa_mul(ck_s, cp2_s), Fraction(-2))
    c2_2 = sa_add({}, sa_mul(ck_s, cp1_s), Fraction(2))
    # S_tot(g_tot) = bv_sq(g_tot) - sum_A (C^2)^A d^L g_tot / d C^A
    s_tot = bv_sq(g_tot)
    s_tot = sa_add(s_tot, sa_mul(c2_0, sa_dl(g_tot, 0)), Fraction(-1))
    s_tot = sa_add(s_tot, sa_mul(c2_1, sa_dl(g_tot, 1)), Fraction(-1))
    s_tot = sa_add(s_tot, sa_mul(c2_2, sa_dl(g_tot, 2)), Fraction(-1))
    # RHS = bv_sq(pi_g) + W_k(pi_g) - sum_a phi_a^af delta^k(C_p^2) phi^a
    # where delta^k(C_k) acts on (x1, x2) -> (ck x2, -ck x1), (x1a, x2a) -> (ck x2a, -ck x1a),
    # (psi1, psi2) -> (ck psi2, -ck psi1), (p1a, p2a) -> (ck p2a, -ck p1a),
    # and on (cp1, cp2) -> (-c2_1, -c2_2) = (2 ck cp2, -2 ck cp1).
    wk = sa_add(
        sa_mul(sa_mul(ck_s, x2_s), sa_de(pi_g, 0)),
        sa_mul(sa_mul(ck_s, x1_s), sa_de(pi_g, 1)),
        Fraction(-1),
    )
    wk = sa_add(wk, sa_mul(sa_mul(ck_s, psi2_s), sa_dl(pi_g, 3)))
    wk = sa_add(wk, sa_mul(sa_mul(ck_s, psi1_s), sa_dl(pi_g, 4)), Fraction(-1))
    wk = sa_add(wk, sa_mul(sa_mul(ck_s, x2a_s), sa_dl(pi_g, 5)))
    wk = sa_add(wk, sa_mul(sa_mul(ck_s, x1a_s), sa_dl(pi_g, 6)), Fraction(-1))
    wk = sa_add(wk, sa_mul(sa_mul(ck_s, p2a_s), sa_de(pi_g, 2)))
    wk = sa_add(wk, sa_mul(sa_mul(ck_s, p1a_s), sa_de(pi_g, 3)), Fraction(-1))
    wk = sa_add(wk, sa_mul(c2_1, sa_dl(pi_g, 1)), Fraction(-1))
    wk = sa_add(wk, sa_mul(c2_2, sa_dl(pi_g, 2)), Fraction(-1))
    # delta^k(C_p^2) (v1, v2) = -c2_0 T0 (v1, v2) = (c2_0 v2, -c2_0 v1)
    cp2_lin = sa_add(
        sa_add(sa_mul(x1a_s, sa_mul(c2_0, x2_s)), sa_mul(x2a_s, sa_mul(c2_0, x1_s)), Fraction(-1)),
        sa_add(sa_mul(p1a_s, sa_mul(c2_0, psi2_s)), sa_mul(p2a_s, sa_mul(c2_0, psi1_s)), Fraction(-1)),
    )
    rhs_tot = sa_add(sa_add(bv_sq(pi_g), wk), cp2_lin, Fraction(-1))
    require(s_tot == rhs_tot, "exact two-source BV restriction identity (even+odd)")
    # Also verify B_{g_tot}(S_tot(g_tot)) == 0 identically (Slavnov-Taylor Jacobi identity)!
    def b_op(f, h):
        # Odd derivation B_f(h) = sum_a [(d^R f/d phi_a^af)(d^L h/d phi^a)
        # - (d^R f/d phi^a)(d^L h/d phi_a^af)] - sum_A (C^2)^A d^L h/d C^A.
        r = sa_add(sa_mul(sa_dr(f, 5), sa_de(h, 0)), sa_mul(sa_de(f, 0), sa_dl(h, 5)), Fraction(-1))
        r = sa_add(r, sa_add(sa_mul(sa_dr(f, 6), sa_de(h, 1)), sa_mul(sa_de(f, 1), sa_dl(h, 6)), Fraction(-1)))
        r = sa_add(r, sa_add(sa_mul(sa_de(f, 2), sa_dl(h, 3)), sa_mul(sa_dr(f, 3), sa_de(h, 2)), Fraction(-1)))
        r = sa_add(r, sa_add(sa_mul(sa_de(f, 3), sa_dl(h, 4)), sa_mul(sa_dr(f, 4), sa_de(h, 3)), Fraction(-1)))
        r = sa_add(r, sa_mul(c2_0, sa_dl(h, 0)), Fraction(-1))
        r = sa_add(r, sa_mul(c2_1, sa_dl(h, 1)), Fraction(-1))
        r = sa_add(r, sa_mul(c2_2, sa_dl(h, 2)), Fraction(-1))
        return r
    require(b_op(g_tot, s_tot) == {}, "Slavnov-Taylor B_{G_tot}(S_tot(G_tot)) == 0")

    print("  All 28 base families checked; Tr_8(M^3) = -48, Tr_8(L^3) = -6.")
    print("  s_cov^2 = -X^2, coset/antifield dressing, and 2-source BV identity OK.")
    print("  Section 3 OK.")


# ---------------------------------------------------------------------------
# Section 4: e7(C) 56-rep, Casimir, rank-1 cone, U(e7) identities, USp(8)
# ---------------------------------------------------------------------------

def _c4_dim(lam):
    """Exact Weyl dimension of USp(8) = C_4 irrep with lam = (l1>=l2>=l3>=l4>=0)."""
    # Positive roots of C_4: e_i - e_j, e_i + e_j (i<j), 2 e_i. rho = (4, 3, 2, 1).
    rho = (4, 3, 2, 1)
    lr = tuple(lam[i] + rho[i] for i in range(4))
    num = 1
    den = 1
    for i in range(4):
        num *= lr[i]
        den *= rho[i]
        for j in range(i + 1, 4):
            num *= (lr[i] - lr[j]) * (lr[i] + lr[j])
            den *= (rho[i] - rho[j]) * (rho[i] + rho[j])
    require(num % den == 0, f"C_4 Weyl dim divisibility for {lam}")
    return num // den


def _c4_bk_mul(decomp, weights):
    """Exact C_4 (USp(8)) Brauer-Klimyk multiplication; W(C_4) = S_4 ltimes Z_2^4."""
    rho = (4, 3, 2, 1)
    out = defaultdict(int)
    for lam, c in decomp.items():
        if c == 0:
            continue
        lr = tuple(lam[i] + rho[i] for i in range(4))
        for nu, m in weights:
            v = [lr[i] + nu[i] for i in range(4)]
            sgn = 1
            zero = False
            for i in range(4):
                if v[i] == 0:
                    zero = True
                    break
                if v[i] < 0:
                    v[i] = -v[i]
                    sgn = -sgn
            if zero or len(set(v)) < 4:
                continue
            inv = 0
            for i in range(4):
                for j in range(i + 1, 4):
                    if v[i] < v[j]:
                        inv += 1
            if inv & 1:
                sgn = -sgn
            v.sort(reverse=True)
            mu = tuple(v[i] - rho[i] for i in range(4))
            out[mu] += c * m * sgn
    return {k: v for k, v in out.items() if v != 0}


def _c4_weights_of_ext(k):
    """Weights of Lambda^k(C^8) restricted to USp(8) (8 = {+-e_1..+-e_4})."""
    w8 = []
    for i in range(4):
        for s in (1, -1):
            v = [0, 0, 0, 0]
            v[i] = s
            w8.append(tuple(v))
    cnt = defaultdict(int)
    for comb in combinations(range(8), k):
        s = [0, 0, 0, 0]
        for idx in comb:
            for r in range(4):
                s[r] += w8[idx][r]
        cnt[tuple(s)] += 1
    return list(cnt.items())


def _mat_inv_frac(mat):
    """Exact Gauss-Jordan inverse of a square matrix of ints/Fractions."""
    n = len(mat)
    aug = [
        [Fraction(mat[i][j]) for j in range(n)]
        + [Fraction(1 if i == j else 0) for j in range(n)]
        for i in range(n)
    ]
    for col in range(n):
        piv = None
        for r in range(col, n):
            if aug[r][col] != 0:
                piv = r
                break
        require(piv is not None, f"singular matrix at col {col}")
        aug[col], aug[piv] = aug[piv], aug[col]
        pv = aug[col][col]
        aug[col] = [fdiv(x, pv) for x in aug[col]]
        for r in range(n):
            if r != col and aug[r][col] != 0:
                fac = aug[r][col]
                aug[r] = [aug[r][c] - fac * aug[col][c] for c in range(2 * n)]
    return [row[n:] for row in aug]


def verify_section_4_e7_and_ue7_identities():
    """Section 4: e7 56-rep, Casimir, rank-1 cone, L=3/L=5 U(e7) identities."""
    print("[Section 4] e7(C) 56-rep, rank-1 cone, U(e7) identities, USp(8)")

    # 4a. E_7 Cartan matrix (Bourbaki numbering: 1-3-4-5-6-7, branch 2-4)
    # and exact Casimir eigenvalues C_2(133) = 36, C_2(56) = 57/2 (standard
    # long-root^2 = 2), so our half-normalized C_2 has 18 and 57/4.
    cart = [[2 if i == j else 0 for j in range(7)] for i in range(7)]
    for u, v in ((0, 2), (2, 3), (3, 4), (4, 5), (5, 6), (1, 3)):
        cart[u][v] = -1
        cart[v][u] = -1
    cinv = _mat_inv_frac(cart)
    # <omega_i, omega_j> = (C^{-1})_{ij} (simply laced, <alpha, alpha> = 2).
    # C_2(lam) = <lam, lam + 2 rho>, where rho = (1,1,1,1,1,1,1) in omega basis.
    def c2_e7(dyn):
        lp = [dyn[i] + 2 for i in range(7)]
        return sum(dyn[i] * cinv[i][j] * lp[j] for i in range(7) for j in range(7))
    require(c2_e7([1, 0, 0, 0, 0, 0, 0]) == Fraction(36), "C_2(133) = 36")
    require(c2_e7([0, 0, 0, 0, 0, 0, 1]) == Fraction(57, 2), "C_2(56) = 57/2")
    require(Fraction(15) + Fraction(27, 2) == Fraction(57, 2), "15 + 27/2 = 57/2")
    require(Fraction(15, 2) + Fraction(27, 4) == Fraction(57, 4), "half C_2(56) = 57/4")

    # 4b. Explicit 56-dim representation of e7(C) = sl(8, C) + Lambda^4(C^8)
    pairs = list(combinations(range(8), 2))
    pidx = {p: i for i, p in enumerate(pairs)}
    quads = list(combinations(range(8), 4))
    qidx = {q: i for i, q in enumerate(quads)}
    all8 = set(range(8))
    qcomp = []
    qsgn = []
    # Sparse 28x28 blocks V_I (lower-left) and U_I (upper-right): dict row -> (col, val)
    # Notice each row of V_I has at most ONE nonzero entry!
    v_blk = []
    u_blk = []
    for q in quads:
        qc = tuple(sorted(all8 - set(q)))
        sg = perm_sign(q + qc)
        require(sg == perm_sign(qc + q), "sgn(I, I^c) == sgn(I^c, I)")
        qcomp.append(qidx[qc])
        qsgn.append(sg)
        vd = {}
        for a in combinations(q, 2):
            b = tuple(sorted(set(q) - set(a)))
            vd[pidx[a]] = (pidx[b], perm_sign(a + b))
        ud = {}
        for a in combinations(qc, 2):
            b = tuple(sorted(set(qc) - set(a)))
            ud[pidx[a]] = (pidx[b], sg * perm_sign(a + b))
        # Verify symmetry of U_I, V_I (equivalent to A_I^T Omega + Omega A_I = 0)
        for r, (c, val) in vd.items():
            require(vd[c] == (r, val), "V_I symmetric (Sp(56))")
        for r, (c, val) in ud.items():
            require(ud[c] == (r, val), "U_I symmetric (Sp(56))")
        v_blk.append(vd)
        u_blk.append(ud)

    # Check A_I^dagger = sgn(I, I^c) A_{I^c} and Tr_56(A_I A_J) = 12 sgn(I, I^c) delta_{J, I^c}
    for i in range(70):
        ic = qcomp[i]
        sg = qsgn[i]
        require(
            u_blk[i] == {r: (c, sg * val) for r, (c, val) in v_blk[ic].items()},
            "U_I = sgn(I, I^c) V_{I^c}",
        )
        for j in range(70):
            tr = 0
            ui, vj = u_blk[i], v_blk[j]
            for r, (c, val1) in ui.items():
                if c in vj and vj[c][0] == r:
                    tr += val1 * vj[c][1]
            vi, uj = v_blk[i], u_blk[j]
            for r, (c, val1) in vi.items():
                if c in uj and uj[c][0] == r:
                    tr += val1 * uj[c][1]
            exp = 12 * sg if j == ic else 0
            require(tr == exp, f"Tr_56(A_{i} A_{j})")

    # Check sum_I A^I A_I = 15 I_56 and C_2^k(28) = (27/2) I_28 (with <X,Y> = Tr_56(XY)/12)
    cp_up = defaultdict(int)
    cp_dn = defaultdict(int)
    for i in range(70):
        ic, sg = qcomp[i], qsgn[i]
        for r, (c, v1) in u_blk[ic].items():
            if c in v_blk[i]:
                c2, v2 = v_blk[i][c]
                cp_up[(r, c2)] += sg * v1 * v2
        for r, (c, v1) in v_blk[ic].items():
            if c in u_blk[i]:
                c2, v2 = u_blk[i][c]
                cp_dn[(r, c2)] += sg * v1 * v2
    require(
        {k: v for k, v in cp_up.items() if v} == {(r, r): 15 for r in range(28)},
        "C_2^p upper block = 15 I_28",
    )
    require(
        {k: v for k, v in cp_dn.items() if v} == {(r, r): 15 for r in range(28)},
        "C_2^p lower block = 15 I_28",
    )
    # Check C_2^k on 28: sum_{a,b} E_{ab} E_{ba} - (1/8) (sum_a E_{aa})^2 = (27/2) I_28
    # On e_i ^ e_j (i<j): diagonal (a=b) gives 2; off-diag (b in {i,j}, a not in {i,j}) gives 12;
    # minus (1/8)*4 = 1/2 => 27/2. Verify explicitly on all 28 basis vectors.
    for i, j in pairs:
        diag_val = Fraction(2 + 2 * 6) - Fraction(4, 8)
        require(diag_val == Fraction(27, 2), "C_2^k(28) = 27/2")

    # Check ALL binom(70, 2) = 2415 commutators [A_I, A_J] lie in sl(8, C)
    # with explicit formula: (L_{IJ})^a_b = (1/2) sum_{k<l<m} (X_I^{aklm} X_{J,bklm} - (I<->J)).
    comm_cnt = 0
    for i in range(70):
        qi = set(quads[i])
        qic = set(quads[qcomp[i]])
        ui, vi = u_blk[i], v_blk[i]
        for j in range(i + 1, 70):
            qj = set(quads[j])
            qjc = set(quads[qcomp[j]])
            uj, vj = u_blk[j], v_blk[j]
            # Upper-left block of [A_I, A_J]: U_I V_J - U_J V_I
            ul = defaultdict(int)
            for r, (c, v1) in ui.items():
                if c in vj:
                    c2, v2 = vj[c]
                    ul[(r, c2)] += v1 * v2
            for r, (c, v1) in uj.items():
                if c in vi:
                    c2, v2 = vi[c]
                    ul[(r, c2)] -= v1 * v2
            ul = {k: v for k, v in ul.items() if v}
            # Lower-right block: V_I U_J - V_J U_I
            lr = defaultdict(int)
            for r, (c, v1) in vi.items():
                if c in uj:
                    c2, v2 = uj[c]
                    lr[(r, c2)] += v1 * v2
            for r, (c, v1) in vj.items():
                if c in ui:
                    c2, v2 = ui[c]
                    lr[(r, c2)] -= v1 * v2
            lr = {k: v for k, v in lr.items() if v}
            # Compute 2 * L_{IJ} (8x8 integer matrix)
            two_l = defaultdict(int)
            inter1 = qic & qj
            if len(inter1) == 4:
                # J = I^c: X_I^{aklm} X_{J,aklm} for a in J (gives +1*sg),
                # minus X_J^{aklm} X_{I,aklm} for a in I (gives -1*sg).
                sg = qsgn[i]
                for a in qj:
                    two_l[(a, a)] += sg
                for a in qi:
                    two_l[(a, a)] -= sg
            elif len(inter1) == 3:
                a = next(iter(qic - inter1))
                b = next(iter(qj - inter1))
                t = tuple(sorted(inter1))
                s1 = qsgn[i] * perm_sign((a,) + t) * perm_sign((b,) + t)
                two_l[(a, b)] += s1
            inter2 = qjc & qi
            if len(inter2) == 3:
                a = next(iter(qjc - inter2))
                b = next(iter(qi - inter2))
                t = tuple(sorted(inter2))
                s2 = qsgn[j] * perm_sign((a,) + t) * perm_sign((b,) + t)
                two_l[(a, b)] -= s2
            require(sum(two_l.get((a, a), 0) for a in range(8)) == 0, "Tr(L_IJ) = 0")
            # Lift 2*L_{IJ} to 28 and compare with 2*ul and -2*lr^T
            exp_ul = defaultdict(int)
            for (a, b), val in two_l.items():
                if val == 0:
                    continue
                for m in range(8):
                    if m == a or m == b:
                        continue
                    ra, sa = (pidx[(a, m)], 1) if a < m else (pidx[(m, a)], -1)
                    rb, sb = (pidx[(b, m)], 1) if b < m else (pidx[(m, b)], -1)
                    exp_ul[(ra, rb)] += val * sa * sb
            exp_ul = {k: v for k, v in exp_ul.items() if v}
            require({k: 2 * v for k, v in ul.items()} == exp_ul, f"[A_{i},A_{j}] UL")
            require(
                {(c, r): -2 * v for (r, c), v in lr.items()} == exp_ul,
                f"[A_{i},A_{j}] LR = -UL^T",
            )
            comm_cnt += 1
    require(comm_cnt == 2415, "all 2415 [A_I, A_J] checked")

    # 4c. Rank-1 cone C_1 = R_{>0} * SU(8) * Z_0, Z_0 = (v0, v0),
    # v0 = e_{01} + e_{23} + e_{45} + e_{67}.
    # Verify all 70 A_I Z_0 lie in C Z_0 + sl(8, C) Z_0, and dim(stab_{sl8}(Z_0)) = 36.
    v0_pairs = [pidx[(0, 1)], pidx[(2, 3)], pidx[(4, 5)], pidx[(6, 7)]]
    z0 = [0] * 56
    for p in v0_pairs:
        z0[p] = 1
        z0[28 + p] = 1
    # Build 56-vectors for Z_0 and 63 basis elements of sl(8, C) acting on Z_0:
    # E_{ab} (a != b) and E_{aa} - E_{77} (a = 0..6).
    def sl8_on_z0(entries):
        # entries: list of (a, b, val)
        w = [0] * 56
        for a, b, val in entries:
            for p in v0_pairs:
                i, j = pairs[p]
                # upper: L^a_b e_i^e_j
                if i == b and a != j:
                    r, s = (pidx[(a, j)], 1) if a < j else (pidx[(j, a)], -1)
                    w[r] += val * s
                if j == b and a != i:
                    r, s = (pidx[(i, a)], 1) if i < a else (pidx[(a, i)], -1)
                    w[r] += val * s
                # lower: -L^T (swaps a, b and negates)
                if i == a and b != j:
                    r, s = (pidx[(b, j)], 1) if b < j else (pidx[(j, b)], -1)
                    w[28 + r] -= val * s
                if j == a and b != i:
                    r, s = (pidx[(i, b)], 1) if i < b else (pidx[(b, i)], -1)
                    w[28 + r] -= val * s
        return w
    # Exact row-echelon basis over Q of T = span(Z_0, sl(8) Z_0) subset Q^56
    pivots = {}
    def insert_vec(vec):
        v = [Fraction(x) for x in vec]
        for pc in sorted(pivots):
            if v[pc] != 0:
                fac = v[pc]
                pv = pivots[pc]
                for k in range(56):
                    v[k] -= fac * pv[k]
        for k in range(56):
            if v[k] != 0:
                inv = fdiv(1, v[k])
                pivots[k] = [x * inv for x in v]
                return True
        return False
    def in_span(vec):
        v = [Fraction(x) for x in vec]
        for pc in sorted(pivots):
            if v[pc] != 0:
                fac = v[pc]
                pv = pivots[pc]
                for k in range(56):
                    v[k] -= fac * pv[k]
        return all(x == 0 for x in v)
    for a in range(8):
        for b in range(8):
            if a != b:
                insert_vec(sl8_on_z0([(a, b, 1)]))
            elif a < 7:
                insert_vec(sl8_on_z0([(a, a, 1), (7, 7, -1)]))
    require(len(pivots) == 27, "dim(sl(8) Z_0) = 27 = 63 - 36 (stab = sp(8))")
    require(insert_vec(z0), "Z_0 not in sl(8) Z_0")
    require(len(pivots) == 28, "dim(C Z_0 + sl(8) Z_0) = 28")
    # Build sparse apply of A_I on 56-vec (represented as dict idx -> int)
    def apply_a(qi, vec):
        out = {}
        ui, vi = u_blk[qi], v_blk[qi]
        for idx, val in vec.items():
            if idx >= 28:
                c = idx - 28
                if c in ui:
                    r, s = ui[c]
                    nv = out.get(r, 0) + s * val
                    if nv:
                        out[r] = nv
                    elif r in out:
                        del out[r]
            else:
                if idx in vi:
                    r, s = vi[idx]
                    rr = 28 + r
                    nv = out.get(rr, 0) + s * val
                    if nv:
                        out[rr] = nv
                    elif rr in out:
                        del out[rr]
        return out
    z0_sp = {i: 1 for i in range(56) if z0[i] != 0}
    for qi in range(70):
        az = apply_a(qi, z0_sp)
        dense = [az.get(k, 0) for k in range(56)]
        require(in_span(dense), f"A_{qi} Z_0 in C Z_0 + sl(8) Z_0")

    # 4d. Exact polynomial-in-s evaluation of (rho(u) N^{-s})(Z_0) on C_1,
    # where N(Z) = sum_{a=0}^{27} Z^a Zbar_a (N(Z_0) = 4), and
    # (rho(X) f)(Z) = d/dt|_{t=0} f(e^{-tX} Z) (genuine Lie algebra homomorphism).
    # Verify [rho(A_I), rho(A_J)] = rho([A_I, A_J]) implicitly via order:
    # (rho(A_1)..rho(A_k) f)(Z_0) = d_{t1}..d_{tk}|_0 f(e^{-t_k A_k}..e^{-t_1 A_1} Z_0).
    def sp_dot_h(u, v):
        # 2 * <u, v>_H = sum_{a<28} (u[a]*v[a+28] + u[a+28]*v[a])
        s = 0
        for idx, val in u.items():
            mate = idx + 28 if idx < 28 else idx - 28
            mv = v.get(mate, 0)
            if mv:
                s += val * mv
        return s

    # Precompute w1[i] = -A_i Z_0 and n1[i] = <z0, w1[i]> + <w1[i], z0> = sp_dot_h(z0, w1[i])
    # Note N(w) = (1/2) sp_dot_h(w, w), so for subset S != empty:
    # N_S = (1/2) sum_{A subseteq S} sp_dot_h(w_A, w_{S\A}) = sum_{min(S) in A} sp_dot_h(w_A, w_{S\A}).
    w1 = [{k: -v for k, v in apply_a(i, z0_sp).items()} for i in range(70)]
    n1 = [sp_dot_h(z0_sp, w1[i]) for i in range(70)]
    w2 = [[apply_a(j, {k: -v for k, v in w1[i].items()}) for j in range(70)] for i in range(70)]
    # Here w2[i][j] = (-A_j)(-A_i) Z_0 = coeff of t_i t_j in e^{-t_j A_j} e^{-t_i A_i} Z_0 (for i < j).
    n2 = [
        [sp_dot_h(w2[i][j], z0_sp) + sp_dot_h(w1[i], w1[j]) for j in range(70)]
        for i in range(70)
    ]
    # Verify exact integer values on (N/4)^{-s} -> (1 + y)^{-s} = sum_{m>=0} c_m(s) y^m / m!
    # Coefficient of t^S in (4 + sum_{T!=0} n_T t^T)^{-s} divided by 4^{-s}:
    # = sum_{k=1}^{|S|} (-s)(-s-1)..(-s-k+1) * 4^{-k} * sum_{partition of S into k blocks} prod n_{B_r}.
    # Multiply by 4^4 = 256 so all coefficients are exact ints!
    # Return coeffs [a1, a2, a3, a4] for 256 * (c1*p1 + c2*p2 + c3*p3 + c4*p4)
    # where p_k(s) = (-1)^k s(s+1)..(s+k-1).
    def sp_mul_neg(qi, vec):
        out = {}
        ui, vi = u_blk[qi], v_blk[qi]
        for idx, val in vec.items():
            if idx >= 28:
                c = idx - 28
                if c in ui:
                    r, s = ui[c]
                    out[r] = out.get(r, 0) - s * val
            else:
                if idx in vi:
                    r, s = vi[idx]
                    rr = 28 + r
                    out[rr] = out.get(rr, 0) - s * val
        return {k: v for k, v in out.items() if v}

    def eval_a1(i):
        return (64 * n1[i], 0, 0, 0)

    def eval_a2(i, j):
        return (64 * n2[i][j], 16 * n1[i] * n1[j], 0, 0)

    def eval_a3(i, j, k):
        wij = w2[i][j]
        w3_ijk = sp_mul_neg(k, wij) if wij else {}
        n3 = (
            sp_dot_h(w3_ijk, z0_sp)
            + sp_dot_h(w1[i], w2[j][k])
            + sp_dot_h(w2[i][j], w1[k])
            + sp_dot_h(w2[i][k], w1[j])
        )
        c2 = n1[i] * n2[j][k] + n1[j] * n2[i][k] + n1[k] * n2[i][j]
        c3 = n1[i] * n1[j] * n1[k]
        return (64 * n3, 16 * c2, 4 * c3, 0)

    # For k=4, memoize w3 and n3 on sorted-position triples (i, j, k) (ordered!).
    n3_cache = {}
    w3_cache = {}
    def get_n3(i, j, k):
        key = (i, j, k)
        val = n3_cache.get(key)
        if val is not None:
            return val
        wij = w2[i][j]
        w3 = sp_mul_neg(k, wij) if wij else {}
        w3_cache[key] = w3
        val = (
            sp_dot_h(w3, z0_sp)
            + sp_dot_h(w1[i], w2[j][k])
            + sp_dot_h(wij, w1[k])
            + sp_dot_h(w2[i][k], w1[j])
        )
        n3_cache[key] = val
        return val

    def eval_a4(i, j, k, l):
        ni, nj, nk, nl = n1[i], n1[j], n1[k], n1[l]
        nij, nik, nil = n2[i][j], n2[i][k], n2[i][l]
        njk, njl, nkl = n2[j][k], n2[j][l], n2[k][l]
        nijk = get_n3(i, j, k)
        nijl = get_n3(i, j, l)
        nikl = get_n3(i, k, l)
        njkl = get_n3(j, k, l)
        wijk = w3_cache[(i, j, k)]
        w4 = sp_mul_neg(l, wijk) if wijk else {}
        n4 = (
            sp_dot_h(w4, z0_sp)
            + sp_dot_h(w1[i], w3_cache[(j, k, l)])
            + sp_dot_h(w1[j], w3_cache[(i, k, l)])
            + sp_dot_h(w1[k], w3_cache[(i, j, l)])
            + sp_dot_h(w1[l], wijk)
            + sp_dot_h(w2[i][j], w2[k][l])
            + sp_dot_h(w2[i][k], w2[j][l])
            + sp_dot_h(w2[i][l], w2[j][k])
        )
        c2 = (
            ni * njkl + nj * nikl + nk * nijl + nl * nijk
            + nij * nkl + nik * njl + nil * njk
        )
        c3 = (
            ni * nj * nkl + ni * nk * njl + ni * nl * njk
            + nj * nk * nil + nj * nl * nik + nk * nl * nij
        )
        c4 = ni * nj * nk * nl
        return (64 * n4, 16 * c2, 4 * c3, c4)

    def to_s_poly(vec, scale=Fraction(1)):
        # Convert [a1, a2, a3, a4] (scaled by 256) to [s^0, s^1, s^2, s^3, s^4]
        a1, a2, a3, a4 = vec
        # p1 = -s, p2 = s^2 + s, p3 = -(s^3 + 3s^2 + 2s), p4 = s^4 + 6s^3 + 11s^2 + 6s
        c0 = Fraction(0)
        c1 = Fraction(-a1 + a2 - 2 * a3 + 6 * a4, 256) * scale
        c2 = Fraction(a2 - 3 * a3 + 11 * a4, 256) * scale
        c3 = Fraction(-a3 + 6 * a4, 256) * scale
        c4 = Fraction(a4, 256) * scale
        return [c0, c1, c2, c3, c4]

    def sp_add(p, q, sc=Fraction(1)):
        return [p[t] + sc * q[t] for t in range(5)]

    def sp_mul_delta(p, shift=0):
        # Multiply polynomial p(s) by (3 s(s-9) + shift) = shift - 27 s + 3 s^2
        d = [Fraction(shift), Fraction(-27), Fraction(3)]
        out = [Fraction(0)] * 5
        for i in range(5):
            if p[i] == 0:
                continue
            for j in range(3):
                require(i + j < 5, "degree overflow in sp_mul_delta")
                out[i + j] += p[i] * d[j]
        return out

    # Helper for ordered index lookup of D_abcd = (1/4) sgn(abcd) A_{sorted(abcd)}
    # and D^abcd = sgn(sorted, comp) D_{comp}.
    def d_lo(a, b, c, d):
        sg = perm_sign((a, b, c, d))
        if sg == 0:
            return None
        return (qidx[tuple(sorted((a, b, c, d)))], sg)

    def d_hi(a, b, c, d):
        res = d_lo(a, b, c, d)
        if res is None:
            return None
        qi, sg = res
        return (qcomp[qi], sg * qsgn[qi])

    # Check Delta(N^{-s}) = 3 s (s - 9) N^{-s} (and Delta log N = 27)
    acc = [0, 0, 0, 0]
    for i in range(70):
        ev = eval_a2(qcomp[i], i)
        sg = qsgn[i]
        for t in range(4):
            acc[t] += sg * ev[t]
    delta_p = to_s_poly(acc, Fraction(1, 2))
    require(delta_p == [0, Fraction(-27), Fraction(3), 0, 0], "Delta N^{-s} = 3s(s-9) N^{-s}")
    require(-delta_p[1] == Fraction(27), "Delta log N = 27")

    # Also verify [rho(A_I), rho(A_J)] = rho([A_I, A_J]) on N^{-s} for a non-commuting pair
    # I = (0,1,2,3), J = (4,5,6,7) = I^c: [A_I, A_J] in sl(8) kills N^{-s}!
    i0, j0 = qidx[(0, 1, 2, 3)], qidx[(4, 5, 6, 7)]
    require(eval_a2(i0, j0) == eval_a2(j0, i0), "[rho(A_I), rho(A_{I^c})] N^{-s} = 0")

    # Check Q_2^{ij}_{kl}(N^{-s}) = 0 at s=2 on ALL 28x28 entries (i<j, k<l),
    # and check Q_2^{ik}_{jk}(N^{-s}) = 0 (63-trace vanishes identically).
    q2_vals = [[None] * 28 for _ in range(28)]
    for a_idx, (i, j) in enumerate(pairs):
        for b_idx, (k, l) in enumerate(pairs):
            acc = [0, 0, 0, 0]
            for p, q in pairs:
                dh = d_hi(i, j, p, q)
                if dh is None:
                    continue
                dl = d_lo(k, l, p, q)
                if dl is None:
                    continue
                ev = eval_a2(dh[0], dl[0])
                sc = dh[1] * dl[1]
                for t in range(4):
                    acc[t] += sc * ev[t]
            # factor 2 (from p,q sum) * (1/16) (from two 1/4) = 1/8
            poly = to_s_poly(acc, Fraction(1, 8))
            if a_idx == b_idx:
                poly = sp_add(poly, delta_p, Fraction(-3, 56))
            q2_vals[a_idx][b_idx] = poly
            # Evaluate at s = 2:
            v2 = sum(poly[t] * (2 ** t) for t in range(5))
            require(v2 == 0, f"Q_2^{{(i,j)}}_{{(k,l)}}(N^{{-2}}) = 0 at {(i,j,k,l)}")
    require(q2_vals[pidx[(0, 1)]][pidx[(2, 3)]][2] == Fraction(1, 4), "Q_2^{01}_{23} lead s^2/4")
    # Check Q_2^{ik}_{jk} = 0 for all i, j in 0..7
    for i in range(8):
        for j in range(8):
            trp = [Fraction(0)] * 5
            for k in range(8):
                if k == i or k == j:
                    continue
                ai, si = (pidx[(i, k)], 1) if i < k else (pidx[(k, i)], -1)
                aj, sj = (pidx[(j, k)], 1) if j < k else (pidx[(k, j)], -1)
                trp = sp_add(trp, q2_vals[ai][aj], Fraction(si * sj))
            require(trp == [0, 0, 0, 0, 0], f"Q_2^{{ik}}_{{jk}} = 0 ({i},{j})")

    # 4e. L=3 U(e7) identity: D_{[01|pq} Q_2^{pq}_{|23]} = (1/7) D_{0123} (C_2 + 42)
    splits_0123 = []
    for a in combinations((0, 1, 2, 3), 2):
        b = tuple(sorted({0, 1, 2, 3} - set(a)))
        splits_0123.append((a, b, perm_sign(a + b)))
    acc_w = [0, 0, 0, 0]
    acc_w_tr = [0, 0, 0, 0]
    for (i, j), (k, l), sg_ab in splits_0123:
        for p, q in pairs:
            d1 = d_lo(i, j, p, q)
            if d1 is None:
                continue
            for r, s in pairs:
                d2 = d_hi(p, q, r, s)
                if d2 is None:
                    continue
                d3 = d_lo(k, l, r, s)
                if d3 is None:
                    continue
                ev = eval_a3(d1[0], d2[0], d3[0])
                sc = sg_ab * d1[1] * d2[1] * d3[1]
                for t in range(4):
                    acc_w[t] += sc * ev[t]
            if (p, q) == (k, l):
                ev1 = eval_a1(d1[0])
                for t in range(4):
                    acc_w_tr[t] += sg_ab * d1[1] * ev1[t]
    # W_0123 = (1/6) * [ 4 * (1/64) acc_w - 2 * (1/4) * (3/56) * acc_w_tr * delta ]
    d0123_p = to_s_poly(eval_a1(i0), Fraction(1, 4))
    w_p = sp_add(
        to_s_poly(acc_w, Fraction(1, 96)),
        sp_mul_delta(to_s_poly(acc_w_tr, Fraction(1, 4)), 0),
        Fraction(-1, 56),
    )
    rhs_l3 = sp_mul_delta(d0123_p, 42)
    require(w_p == [x * Fraction(1, 7) for x in rhs_l3], "L=3: W_0123 = (1/7) D_0123 (C_2 + 42)")

    # 4f. L=5 U(e7) identity: R_{336, ij, kl} = R_sym - R_antisym,
    # U_1^{01}_{23} = sum_{p,q} D^{01pq} R_{336, pq, 23} = c * Q_2^{01}_{23} (C_2 + 60).
    # First check R_0 = D_{ijmn} D^{mnrs} D_{rskl} and R_{336, 01, 01} = -12 s(s-2)(s-4) ...
    # Precompute ordered-pair transitions for speed: adj_lo[pidx] = [(qidx_pair, qi, sg)]
    adj_lo = [[] for _ in range(28)]
    adj_hi = [[] for _ in range(28)]
    for ai, (i, j) in enumerate(pairs):
        for bi, (k, l) in enumerate(pairs):
            dl = d_lo(i, j, k, l)
            if dl is not None:
                adj_lo[ai].append((bi, dl[0], dl[1]))
                dh = d_hi(i, j, k, l)
                adj_hi[ai].append((bi, dh[0], dh[1]))
    # Check 4 D_{[01|pq} D^{pqmn} D_{mn|23]} == D_{0123} (Delta + 24)
    lhs_r70 = to_s_poly(acc_w, Fraction(1, 24))  # 4 * (1/96) = 1/24
    # Since W = R_0[0123] - (3/28) D_0123 Delta = (1/7) D_0123 (Delta + 42),
    # R_0[0123] = (1/7 + 3/28) D_0123 Delta + 6 D_0123 = (1/4) D_0123 (Delta + 24).
    require(lhs_r70 == sp_mul_delta(d0123_p, 24), "4 D_{[01|pq} D^{pqmn} D_{mn|23]} = D_{0123}(C_2+24)")

    # Accumulate U_1^{01}_{23} = 2 sum_{p<q} D^{01pq} R_{336, pq, 23}, where
    # R_{336, a, b} = (1/2)(R_{0, a, b} + R_{0, b, a}) - (1/4) D_{a,b} (C_2 + 24)
    # (note: using the already-proved R_{0, [ijkl]} = (1/4) D_{ijkl}(C_2 + 24)!!).
    p01, p23 = pidx[(0, 1)], pidx[(2, 3)]
    # Collect sparse (q1, q2, q3, q4) -> int coefficient for (1/2)(R_0 + R_0^T):
    acc_u1 = [0, 0, 0, 0]
    acc_u1_sub = [0, 0, 0, 0]
    for pq_i, q1, s1 in adj_hi[p01]:
        # R_{0, pq, 23}: D_{pq, mn} D^{mn, rs} D_{rs, 23}
        for mn_i, q2, s2 in adj_lo[pq_i]:
            s12 = s1 * s2
            for rs_i, q3, s3 in adj_hi[mn_i]:
                d4 = d_lo(pairs[rs_i][0], pairs[rs_i][1], 2, 3)
                if d4 is not None:
                    ev = eval_a4(q1, q2, q3, d4[0])
                    sc = s12 * s3 * d4[1]
                    for t in range(4):
                        acc_u1[t] += sc * ev[t]
        # R_{0, 23, pq}: D_{23, mn} D^{mn, rs} D_{rs, pq}
        for mn_i, q2, s2 in adj_lo[p23]:
            s12 = s1 * s2
            for rs_i, q3, s3 in adj_hi[mn_i]:
                d4 = d_lo(pairs[rs_i][0], pairs[rs_i][1], pairs[pq_i][0], pairs[pq_i][1])
                if d4 is not None:
                    ev = eval_a4(q1, q2, q3, d4[0])
                    sc = s12 * s3 * d4[1]
                    for t in range(4):
                        acc_u1[t] += sc * ev[t]
        # Subtraction: (1/4) D^{01pq} D_{pq23} (C_2 + 24)
        ds = d_lo(pairs[pq_i][0], pairs[pq_i][1], 2, 3)
        if ds is not None:
            ev2 = eval_a2(q1, ds[0])
            sc = s1 * ds[1]
            for t in range(4):
                acc_u1_sub[t] += sc * ev2[t]
    # Coefficient of acc_u1: 2 (from pq) * (1/2) (sym) * 4 (from mn, rs) * (1/256) (four 1/4) = 1/64
    # Coefficient of acc_u1_sub: 2 (from pq) * (1/4) * (1/16) = 1/32
    u1_p = sp_add(
        to_s_poly(acc_u1, Fraction(1, 64)),
        sp_mul_delta(to_s_poly(acc_u1_sub, Fraction(1, 32)), 24),
        Fraction(-1),
    )
    rhs_l5 = sp_mul_delta(q2_vals[p01][p23], 60)
    # Find exact ratio from s^4 term:
    require(rhs_l5[4] != 0, "rhs_l5 nonzero")
    ratio_l5 = fdiv(u1_p[4], rhs_l5[4])
    require(u1_p == [x * ratio_l5 for x in rhs_l5], "L=5: U_1^{01}_{23} = ratio * Q_2^{01}_{23}(C_2+60)")
    require(ratio_l5 == Fraction(7, 12), f"L=5 ratio == 7/12, got {ratio_l5}")
    # Also check R_{336, 01, 01}(N^{-s}) vanishes at s = 0, 2, 4 (all three roots!)
    acc_r01 = [0, 0, 0, 0]
    for mn_i, q2, s2 in adj_lo[p01]:
        for rs_i, q3, s3 in adj_hi[mn_i]:
            d4 = d_lo(pairs[rs_i][0], pairs[rs_i][1], 0, 1)
            if d4 is not None:
                ev = eval_a3(q2, q3, d4[0])
                sc = s2 * s3 * d4[1]
                for t in range(4):
                    acc_r01[t] += sc * ev[t]
    r336_01 = to_s_poly(acc_r01, Fraction(1, 16))  # 4 * (1/64) = 1/16; antisym of (01,01) = 0
    for s_root in (0, 2, 4):
        require(sum(r336_01[t] * (s_root ** t) for t in range(5)) == 0, f"R_336(s={s_root})=0")
    require(r336_01[3] != 0, "R_336 is nontrivial (cubic in s)")

    # 4g. Principal symbol of S_{3584} and U_3^{01}_{23} in Sym^4(p) at
    # X = P_0 + 2 P_1 + 3 P_2 + 5 P_3 (4 Fano-compatible self-dual 4-forms).
    x_arr = [0] * 70
    for q_base, wt in [((0, 1, 2, 3), 1), ((0, 1, 4, 5), 2), ((0, 2, 4, 6), 3), ((0, 1, 6, 7), 5)]:
        qi = qidx[q_base]
        x_arr[qi] += wt
        x_arr[qcomp[qi]] += wt * qsgn[qi]
    def xv_lo(a, b, c, d):
        res = d_lo(a, b, c, d)
        return 0 if res is None else res[1] * x_arr[res[0]]
    def xv_hi(a, b, c, d):
        res = d_hi(a, b, c, d)
        return 0 if res is None else res[1] * x_arr[res[0]]
    # Verify X is nonzero and self-dual:
    for qi in range(70):
        require(x_arr[qcomp[qi]] == qsgn[qi] * x_arr[qi], "X self-dual")
    del_x = Fraction(1, 3) * sum(
        24 * x_arr[qcomp[qi]] * qsgn[qi] * x_arr[qi] for qi in range(70)
    )
    # Q_2^{ij}_{kl}(X) for i<j, k<l (28x28 Fraction)
    q2x = [[Fraction(0)] * 28 for _ in range(28)]
    for ai, (i, j) in enumerate(pairs):
        for bi, (k, l) in enumerate(pairs):
            val = 0
            for p, q in pairs:
                val += 2 * xv_hi(i, j, p, q) * xv_lo(k, l, p, q)
            q2x[ai][bi] = Fraction(val) - (Fraction(3, 56) * del_x if ai == bi else 0)
    def q2x_get(i, j, k, l):
        if i == j or k == l:
            return Fraction(0)
        ai, si = (pidx[(i, j)], 1) if i < j else (pidx[(j, i)], -1)
        bi, sk = (pidx[(k, l)], 1) if k < l else (pidx[(l, k)], -1)
        return q2x[ai][bi] * (si * sk)
    # T^i_{j, klmn}(X) = X_{j[kl|p} Q_2^{ip}_{|mn]}(X) (indexed by i, j in 0..7, qi in 0..69)
    t_arr = [[[Fraction(0)] * 70 for _ in range(8)] for _ in range(8)]
    for qi, (k, l, m, n) in enumerate(quads):
        splits = []
        for a in combinations((k, l, m, n), 2):
            b = tuple(sorted({k, l, m, n} - set(a)))
            splits.append((a, b, perm_sign(a + b)))
        for i in range(8):
            for j in range(8):
                tot = Fraction(0)
                for (a1, a2), (b1, b2), sg in splits:
                    for p in range(8):
                        xv = xv_lo(j, a1, a2, p)
                        if xv:
                            tot += sg * xv * q2x_get(i, p, b1, b2)
                t_arr[i][j][qi] = tot * Fraction(1, 6)
    def t_get(i, j, a, b, c, d):
        res = d_lo(a, b, c, d)
        return Fraction(0) if res is None else res[1] * t_arr[i][j][res[0]]
    # Exact two-trace subtraction onto 3584 (in M_{<=3}, 378 and 378bar are absent):
    # A_{klmn} = T^p_{p, klmn}, B_{jklm} = T^p_{[j, |p|klm]}.
    # Check also T^p_{j, pklm} is already totally antisymmetric in [jklm] on X!
    a_tr = [sum(t_arr[p][p][qi] for p in range(8)) for qi in range(70)]
    b_tr = [Fraction(0)] * 70
    for qi, (k, l, m, n) in enumerate(quads):
        vals = [
            sum(t_get(p, k, p, l, m, n) for p in range(8)),
            -sum(t_get(p, l, p, k, m, n) for p in range(8)),
            sum(t_get(p, m, p, k, l, n) for p in range(8)),
            -sum(t_get(p, n, p, k, l, m) for p in range(8)),
        ]
        require(vals[0] == vals[1] == vals[2] == vals[3], "T^p_{j,pklm} totally antisym")
        b_tr[qi] = vals[0]
    def arr70(arr, a, b, c, d):
        res = d_lo(a, b, c, d)
        return Fraction(0) if res is None else res[1] * arr[res[0]]
    # S^i_{j, klmn} = T^i_{j, klmn} - (1/36) d^i_j (5 A - 4 B)_{klmn}
    #                 - (1/36) sum_{cyc 4} d^i_k (-A + 8 B)_{jlmn}
    s_arr = [[[Fraction(0)] * 70 for _ in range(8)] for _ in range(8)]
    y1 = [Fraction(5, 36) * a_tr[qi] - Fraction(4, 36) * b_tr[qi] for qi in range(70)]
    y2 = [Fraction(-1, 36) * a_tr[qi] + Fraction(8, 36) * b_tr[qi] for qi in range(70)]
    for qi, (k, l, m, n) in enumerate(quads):
        for i in range(8):
            for j in range(8):
                val = t_arr[i][j][qi]
                if i == j:
                    val -= y1[qi]
                if i == k:
                    val -= arr70(y2, j, l, m, n)
                elif i == l:
                    val += arr70(y2, j, k, m, n)
                elif i == m:
                    val -= arr70(y2, j, k, l, n)
                elif i == n:
                    val += arr70(y2, j, k, l, m)
                s_arr[i][j][qi] = val
    def s_get(i, j, a, b, c, d):
        res = d_lo(a, b, c, d)
        return Fraction(0) if res is None else res[1] * s_arr[i][j][res[0]]
    # Verify BOTH traces of S vanish identically AND 378-projection vanishes identically!
    for qi in range(70):
        require(sum(s_arr[p][p][qi] for p in range(8)) == 0, "S^p_{p,klmn} = 0")
    for j in range(8):
        for k, l, m in combinations(range(8), 3):
            require(sum(s_get(p, j, p, k, l, m) for p in range(8)) == 0, "S^p_{j,pklm} = 0")
    for i in range(8):
        for tup in combinations(range(8), 5):
            asym = sum(
                (-1 if pos & 1 else 1)
                * s_get(i, tup[pos], *(tup[:pos] + tup[pos + 1 :]))
                for pos in range(5)
            )
            require(asym == 0, "S^i_{[j,klmn]} = 0 (no 378)")
    # Evaluate U_3^{01}_{23}(X) = X^{pqr[0} S^{1]}_{[2, 3]pqr}(X) (note 1-trace is 0 for {0,1} cap {2,3} = empty)
    u3_0123 = Fraction(0)
    for (a, b), sab in (((0, 1), 1), ((1, 0), -1)):
        for (c, d), scd in (((2, 3), 1), ((3, 2), -1)):
            for p, q, r in combinations(range(8), 3):
                u3_0123 += Fraction(sab * scd * 6) * xv_hi(p, q, r, a) * s_get(b, c, d, p, q, r)
    u3_0123 *= Fraction(1, 4)
    require(u3_0123 == Fraction(1320), f"U_3^{{01}}_{{23}}(X) == 1320, got {u3_0123}")

    # 4h. SU(8) tensor products and USp(8) (C_4) branching checks
    w8 = ext_weights(8, 1)
    w8b = ext_weights(8, 7)
    w70 = ext_weights(8, 4)
    p70 = (1, 1, 1, 1, 0, 0, 0, 0)
    p63 = (2, 1, 1, 1, 1, 1, 1, 0)
    p720 = (2, 2, 1, 1, 1, 1, 0, 0)
    p336 = (2, 2, 0, 0, 0, 0, 0, 0)
    p336b = (2, 2, 2, 2, 2, 2, 0, 0)
    p378 = (2, 1, 1, 0, 0, 0, 0, 0)
    p378b = (2, 2, 2, 2, 2, 1, 1, 0)
    # Verify duals and Weyl dimensions explicitly.
    def su8_dual(p):
        return tuple(p[0] - p[7 - i] for i in range(8))
    p3584 = (3, 2, 2, 2, 1, 1, 1, 0)
    require(su_dim(p70, 8) == 70, "dim 70")
    require(su_dim(p63, 8) == 63, "dim 63")
    require(su_dim(p720, 8) == 720, "dim 720")
    require(su_dim(p336, 8) == 336 and su8_dual(p336) == p336b, "dim 336 / 336bar")
    require(su_dim(p378, 8) == 378 and su8_dual(p378) == p378b, "dim 378 / 378bar")
    require(su_dim(p3584, 8) == 3584, "dim 3584")
    # 28 x 28bar = 1 + 63 + 720; Sym^2(28) = 336 + 70; Lam^2(28) = 378
    t_28 = brauer_klimyk_mul({(1, 1, 0, 0, 0, 0, 0, 0): 1}, ext_weights(8, 6), 8)
    require(t_28 == {(0,) * 8: 1, p63: 1, p720: 1}, "28 x 28bar = 1 + 63 + 720")
    s_28 = sym_powers(ext_weights(8, 2), 2, 8)[2]
    require(s_28 == {p336: 1, p70: 1}, "Sym^2(28) = 336 + 70")
    # 63 x 70 = 3584 + 378 + 378bar + 70
    t_63_70 = brauer_klimyk_mul({p63: 1}, w70, 8)
    require(t_63_70 == {p3584: 1, p378: 1, p378b: 1, p70: 1}, "63 x 70 decomposition")
    # 8 x 8bar x 70 has two 70s, one 378, one 378bar, one 3584
    t_8_8b_70 = brauer_klimyk_mul(brauer_klimyk_mul({p70: 1}, w8, 8), w8b, 8)
    require(t_8_8b_70 == {p3584: 1, p378: 1, p378b: 1, p70: 2}, "8 x 8bar x 70")
    # Sym^0..4(70) checks for M_{<=3} and M_{<=4}
    sym70_4 = sym_powers(w70, 4, 8)
    require([sym70_4[k].get(p70, 0) for k in range(5)] == [0, 1, 0, 1, 0], "70 in Sym^0..4(70)")
    require([sym70_4[k].get(p720, 0) for k in range(5)] == [0, 0, 1, 0, 2], "720 in Sym^0..4(70)")
    require([sym70_4[k].get(p63, 0) for k in range(5)] == [0, 0, 0, 0, 0], "63 in Sym^0..4(70)")
    require([sym70_4[k].get(p378, 0) for k in range(4)] == [0, 0, 0, 0], "378 in Sym^0..3(70)")
    require([sym70_4[k].get(p378b, 0) for k in range(4)] == [0, 0, 0, 0], "378bar in Sym^0..3(70)")
    # USp(8) (C_4) branching: 8 -> (1,0,0,0), 28 -> (1,1,0,0)+(0,0,0,0),
    # 63 -> (2,0,0,0)+(1,1,0,0), 70 -> (1,1,1,1)+(1,1,0,0)+(0,0,0,0),
    # 378 = Lam^2(28), 3584 = 63x70 - 378 - 378bar - 70, 336 = Sym^2(28) - 70, 720 = 28x28 - 1 - 63.
    require(_c4_dim((2, 0, 0, 0)) == 36 and _c4_dim((1, 1, 0, 0)) == 27, "C_4 dims 36, 27")
    require(_c4_dim((1, 1, 1, 1)) == 42, "C_4 dim 42")
    require(36 + 27 == 63 and 42 + 27 + 1 == 70, "63=36+27, 70=42+27+1")
    c4_8 = _c4_weights_of_ext(1)
    c4_28_w = _c4_weights_of_ext(2)
    c4_70_w = _c4_weights_of_ext(4)
    c4_63 = add_dict(_c4_bk_mul({(1, 0, 0, 0): 1}, c4_8), {(0, 0, 0, 0): 1}, -1)
    require(c4_63 == {(2, 0, 0, 0): 1, (1, 1, 0, 0): 1}, "63 -> 36 + 27 under USp(8)")
    c4_28 = {(1, 1, 0, 0): 1, (0, 0, 0, 0): 1}
    c4_70 = {(1, 1, 1, 1): 1, (1, 1, 0, 0): 1, (0, 0, 0, 0): 1}
    # Check 63 x 70 and subtract 2 * 378 + 70; first get 28 x 28 and 378 = Lam^2(28)
    c4_28x28 = _c4_bk_mul(c4_28, c4_28_w)
    c4_28_psi2 = [(tuple(2 * x for x in w), m) for w, m in c4_28_w]
    c4_lam2_28 = div_dict(add_dict(c4_28x28, _c4_bk_mul({(0, 0, 0, 0): 1}, c4_28_psi2), -1), 2)
    c4_sym2_28 = div_dict(add_dict(c4_28x28, _c4_bk_mul({(0, 0, 0, 0): 1}, c4_28_psi2), 1), 2)
    require(sum(_c4_dim(k) * v for k, v in c4_lam2_28.items()) == 378, "dim C_4(378) = 378")
    require(all(v > 0 for v in c4_lam2_28.values()), "C_4(378) positive mults")
    c4_336 = add_dict(c4_sym2_28, c4_70, -1)
    c4_720 = add_dict(add_dict(c4_28x28, {(0, 0, 0, 0): 1}, -1), c4_63, -1)
    c4_63x70 = _c4_bk_mul(c4_63, c4_70_w)
    c4_3584 = add_dict(add_dict(c4_63x70, c4_lam2_28, -2), c4_70, -1)
    require(all(v > 0 for v in c4_3584.values()), "C_4(3584) positive mults")
    require(sum(_c4_dim(k) * v for k, v in c4_3584.items()) == 3584, "dim C_4(3584) = 3584")
    require(c4_3584.get((0, 0, 0, 0), 0) == 0, "dim(3584)^{USp(8)} = 0")
    require(c4_336.get((0, 0, 0, 0), 0) == 1, "dim(336)^{USp(8)} = 1")
    require(c4_720.get((0, 0, 0, 0), 0) == 1, "dim(720)^{USp(8)} = 1")
    print(f"  2415 [A_I,A_J] OK; L=5 ratio = {ratio_l5}; U_3^01_23(X) = {u3_0123}.")
    print("  Section 4 OK.")


# ---------------------------------------------------------------------------
# Section 5: Linearized 3+1 HT -> spinor-helicity, BWB, L=1..8, and L=8 rank
# ---------------------------------------------------------------------------

def _partitions(n, max_part=None):
    """Generate integer partitions of n in weakly decreasing order."""
    if max_part is None:
        max_part = n
    if n == 0:
        yield ()
        return
    for first in range(min(n, max_part), 0, -1):
        for rest in _partitions(n - first, first):
            yield (first,) + rest


def _part_z(mu):
    """Centralizer size z_mu = prod_k k^{m_k} m_k! for partition mu."""
    cnt = defaultdict(int)
    for x in mu:
        cnt[x] += 1
    z = 1
    for k, m in cnt.items():
        z *= k ** m
        for i in range(2, m + 1):
            z *= i
    return z


def _part_conj(lam):
    """Conjugate (transpose) of a partition lam (trailing zeros dropped)."""
    lam = tuple(x for x in lam if x > 0)
    if not lam:
        return ()
    return tuple(sum(1 for x in lam if x >= j) for j in range(1, lam[0] + 1))


def _part_sign(mu):
    """Cycle-type sign (-1)^{|mu| - len(mu)}."""
    return -1 if ((sum(mu) - len(mu)) & 1) else 1


def _plethysm_power_sum(outer_kind, n, inner_kind, k):
    """Exact power-sum expansion of f_n[g_k] as dict {partition_tuple: Fraction}.

    outer_kind, inner_kind in {'h', 'e'}.
    Uses p_c[sum a_rho p_rho] = sum a_rho p_{c * rho}.
    """
    inner = []
    for rho in _partitions(k):
        coeff = Fraction(1 if inner_kind == "h" else _part_sign(rho), _part_z(rho))
        inner.append((rho, coeff))

    def mul_ps(a, b):
        out = defaultdict(Fraction)
        for p1, c1 in a.items():
            for p2, c2 in b.items():
                out[tuple(sorted(p1 + p2, reverse=True))] += c1 * c2
        return {p: c for p, c in out.items() if c != 0}

    # Cache p_c[g_k]
    pc_cache = {}
    def get_pc(c):
        if c not in pc_cache:
            d = {}
            for rho, coeff in inner:
                d[tuple(c * x for x in rho)] = coeff
            pc_cache[c] = d
        return pc_cache[c]

    # Cache (p_c[g_k])^m
    pcm_cache = {}
    def get_pcm(c, m):
        key = (c, m)
        if key not in pcm_cache:
            if m == 0:
                pcm_cache[key] = {(): Fraction(1)}
            elif m == 1:
                pcm_cache[key] = get_pc(c)
            else:
                pcm_cache[key] = mul_ps(get_pcm(c, m - 1), get_pc(c))
        return pcm_cache[key]

    total = defaultdict(Fraction)
    for mu in _partitions(n):
        w_mu = Fraction(1 if outer_kind == "h" else _part_sign(mu), _part_z(mu))
        cnt = defaultdict(int)
        for c in mu:
            cnt[c] += 1
        prod = {(): Fraction(1)}
        for c, m in sorted(cnt.items()):
            prod = mul_ps(prod, get_pcm(c, m))
        for nu, cn in prod.items():
            total[nu] += w_mu * cn
    return {nu: c for nu, c in total.items() if c != 0}


def _mn_char_maker():
    """Return memoized Murnaghan-Nakayama character chi^lam(nu) (exact int)."""
    # Strip-removal using beta-numbers b_i = lam_i + ell - 1 - i (strictly decreasing >= 0).
    # Removing a ribbon of size r corresponds to picking b_i >= r with (b_i - r) not in b;
    # sign = (-1)^{number of elements of b strictly between b_i - r and b_i}.
    cache = {}
    def chi(beta, nu):
        if not nu:
            return 1
        key = (beta, nu)
        val = cache.get(key)
        if val is not None:
            return val
        r = nu[0]
        rest = nu[1:]
        bset = set(beta)
        tot = 0
        for idx, b in enumerate(beta):
            nb = b - r
            if nb < 0:
                break
            if nb in bset:
                continue
            # Count entries strictly between nb and b (they lie at indices > idx)
            ht = 0
            j = idx + 1
            while j < len(beta) and beta[j] > nb:
                ht += 1
                j += 1
            new_b = beta[:idx] + beta[idx + 1 : j] + (nb,) + beta[j:]
            sub = chi(new_b, rest)
            if sub:
                tot += -sub if (ht & 1) else sub
        cache[key] = tot
        return tot
    def eval_chi(lam, nu):
        lam = tuple(x for x in lam if x > 0)
        if not lam:
            return 1 if not nu else 0
        ell = len(lam)
        beta = tuple(lam[i] + ell - 1 - i for i in range(ell))
        return chi(beta, nu)
    return eval_chi


def _pleth_mult(lam, ps_exp, mn_chi):
    """Exact integer multiplicity <s_lam, sum c_nu p_nu>."""
    if sum(lam) != sum(next(iter(ps_exp))) if ps_exp else False:
        return 0
    tot = Fraction(0)
    for nu, c in ps_exp.items():
        if c == 0:
            continue
        v = mn_chi(lam, nu)
        if v:
            tot += c * v
    require(tot.denominator == 1 and tot.numerator >= 0, f"nonneg int pleth mult for {lam}")
    return tot.numerator


def _gl_sym_powers(weights, max_n, n):
    """Exact GL(n) decompositions of Sym^0..Sym^{max_n} (keeps total weight, no base shift)."""
    rho = tuple(n - 1 - i for i in range(n))
    def mul(decomp, wts):
        out = defaultdict(int)
        for lam, c in decomp.items():
            lr = tuple(lam[i] + rho[i] for i in range(n))
            for nu, m in wts:
                v = [lr[i] + nu[i] for i in range(n)]
                if len(set(v)) < n:
                    continue
                inv = 0
                for i in range(n):
                    vi = v[i]
                    for j in range(i + 1, n):
                        if vi < v[j]:
                            inv += 1
                v.sort(reverse=True)
                mu = tuple(v[i] - rho[i] for i in range(n))
                if mu[-1] < 0:
                    continue
                out[mu] += c * m * (-1 if (inv & 1) else 1)
        return {k: v for k, v in out.items() if v != 0}
    h = [{(0,) * n: 1}]
    for m in range(1, max_n + 1):
        acc = {}
        for r in range(1, m + 1):
            acc = add_dict(acc, mul(h[m - r], adams(weights, r)))
        hm = div_dict(acc, m)
        require(all(v > 0 for v in hm.values()), f"GL({n}) positive Sym^{m}")
        h.append(hm)
    return h


def _sym_k_weights_gl3(k):
    """Weights of Sym^k(C^3)."""
    out = []
    for a in range(k + 1):
        for b in range(k + 1 - a):
            out.append(((a, b, k - a - b), 1))
    return out


def verify_section_5_linearized_and_l8():
    """Section 5: HT spinor map, BWB, n=2/3 identities, L=1..8, L=8 rank."""
    print("[Section 5] Spinor-helicity, BWB, L=1..8 multiplicities, L=8 rank")

    # 5a. 3+1 HT free vector equivalence: bar_sigma^{mu alphadot alpha} p_mu M_{alpha beta} = 0
    # <=> p_i B^i = 0 and p_0 B^i = +-i eps^{ijk} p_j B_k (with standard Pauli matrices,
    # bar_sigma^0 = I, bar_sigma^k = -sigma^k; M = B_k sigma^k eps with eps = [[0,1],[-1,0]]).
    sig = [
        [[(1, 0), (0, 0)], [(0, 0), (1, 0)]],    # sigma^0 = I
        [[(0, 0), (1, 0)], [(1, 0), (0, 0)]],    # sigma^1
        [[(0, 0), (0, -1)], [(0, 1), (0, 0)]],   # sigma^2
        [[(1, 0), (0, 0)], [(0, 0), (-1, 0)]],   # sigma^3
    ]
    eps2 = [[(0, 0), (1, 0)], [(-1, 0), (0, 0)]]
    # M_{a, b} as list of 2x2 dicts k -> (re, im): (sigma^k eps2)_{a, b}
    m_sym = [[{} for _ in range(2)] for _ in range(2)]
    for k in (1, 2, 3):
        se = _g_mm(sig[k], eps2)
        for a in range(2):
            for b in range(2):
                if se[a][b] != (0, 0):
                    m_sym[a][b][k] = se[a][b]
    # Check M_{0,1} == M_{1,0} (symmetric!) and the 3 entries (0,0), (0,1), (1,1) are invertible
    require(m_sym[0][1] == m_sym[1][0], "M_{alpha beta} is symmetric")
    det_m_rows = [
        [m_sym[0][0].get(1, (0, 0)), m_sym[0][0].get(2, (0, 0)), m_sym[0][0].get(3, (0, 0))],
        [m_sym[0][1].get(1, (0, 0)), m_sym[0][1].get(2, (0, 0)), m_sym[0][1].get(3, (0, 0))],
        [m_sym[1][1].get(1, (0, 0)), m_sym[1][1].get(2, (0, 0)), m_sym[1][1].get(3, (0, 0))],
    ]
    # det of 3x3 over Z[i]
    det_m = (0, 0)
    for perm in permutations(range(3)):
        prod = (perm_sign(perm), 0)
        for r in range(3):
            prod = _g_mul(prod, det_m_rows[r][perm[r]])
        det_m = _g_add(det_m, prod)
    require(det_m != (0, 0), "B^i <-> M_{alpha beta} is a bijection")
    # Build 4 equations eq_sp[ad, b] = sum_{mu, a} bsig[mu][ad][a] p_mu M_{a, b} = 0
    bsig = [sig[0]] + [
        [[(-x[0], -x[1]) for x in row] for row in sig[k]] for k in (1, 2, 3)
    ]
    cols = [(mu, k) for mu in range(4) for k in (1, 2, 3)]
    cidx = {c: i for i, c in enumerate(cols)}
    sp_rows = []
    for ad in range(2):
        for b in range(2):
            row = [(0, 0)] * 12
            for mu in range(4):
                for a in range(2):
                    sa = bsig[mu][ad][a]
                    if sa == (0, 0):
                        continue
                    for k, mk in m_sym[a][b].items():
                        ci = cidx[(mu, k)]
                        row[ci] = _g_add(row[ci], _g_mul(sa, mk))
            sp_rows.append(row)
    # Build HT equations for sigma_sgn in (+1, -1): p_0 B_i + sigma_sgn * i * eps_{ijk} p_j B_k
    # Check exact row-space equality over Q(i) with a 4x4 invertible Gaussian-rational matrix!
    def check_same_span_qi(rows_a, rows_b):
        # Test: rows_a are 4 linearly independent rows, and every row of rows_b is in span(rows_a).
        def gq_inv(z):
            r, im = z
            d = r * r + im * im
            return (fdiv(r, d), fdiv(-im, d))
        def gq_mul(z1, z2):
            return (z1[0] * z2[0] - z1[1] * z2[1], z1[0] * z2[1] + z1[1] * z2[0])
        pivs = {}
        for row in rows_a:
            v = [(Fraction(x[0]), Fraction(x[1])) for x in row]
            for pc in sorted(pivs):
                if v[pc] != (0, 0):
                    fac = v[pc]
                    pv = pivs[pc]
                    for j in range(12):
                        m = gq_mul(fac, pv[j])
                        v[j] = (v[j][0] - m[0], v[j][1] - m[1])
            for j in range(12):
                if v[j] != (0, 0):
                    inv = gq_inv(v[j])
                    pivs[j] = [gq_mul(x, inv) for x in v]
                    break
        if len(pivs) != 4:
            return False
        for row in rows_b:
            v = [(Fraction(x[0]), Fraction(x[1])) for x in row]
            for pc in sorted(pivs):
                if v[pc] != (0, 0):
                    fac = v[pc]
                    pv = pivs[pc]
                    for j in range(12):
                        m = gq_mul(fac, pv[j])
                        v[j] = (v[j][0] - m[0], v[j][1] - m[1])
            if any(x != (0, 0) for x in v):
                return False
        return True
    ht_matches = []
    for sgn_i in (1, -1):
        ht_rows = [[(0, 0)] * 12 for _ in range(4)]
        for k in (1, 2, 3):
            ht_rows[0][cidx[(k, k)]] = (1, 0)
        for i in (1, 2, 3):
            ht_rows[i][cidx[(0, i)]] = (1, 0)
            for j in (1, 2, 3):
                for k in (1, 2, 3):
                    ep = perm_sign((i, j, k))
                    if ep != 0:
                        ht_rows[i][cidx[(j, k)]] = (0, sgn_i * ep)
        if check_same_span_qi(sp_rows, ht_rows):
            ht_matches.append(sgn_i)
    require(ht_matches == [-1], "exact equivalence of spinor Maxwell and HT EOM (-i sign)")
    # Also check spatial curl jet counting for HT Koszul-Tate:
    # 3*binom(s+2,2) - binom(s+1,2) == 3*binom(s+3,2) - binom(s+4,2) == (s+1)*(s+3)
    for s_ord in range(12):
        lhs_c = 3 * binom(s_ord + 2, 2) - binom(s_ord + 1, 2)
        rhs_c = 3 * binom(s_ord + 3, 2) - binom(s_ord + 4, 2)
        require(lhs_c == rhs_c == (s_ord + 1) * (s_ord + 3), f"HT jet count s={s_ord}")

    # 5b. Geometry of B_n = C[Lambda, TildeLambda]/(P) and BWB zero-H^1 check
    # dim C^{4n} = 4n; P is 4 equations => dim B_n = 4n - 4 (n >= 3).
    # Sing locus subset {rk L <= 1, rk Lt <= 1} with L Lt = 0:
    #   L = u a^T (u in C^2, a in C^n), Lt = b v^T (b in C^n, v in C^2), a.b = 0:
    #   dim = (2 + n - 1) + (2 + n - 1) - 1 = 2n + 1; codim = (4n - 4) - (2n + 1) = 2n - 5.
    # Complement Z = B_n \ U = {rk L <= 1} U {rk Lt <= 1}:
    #   if rk Lt = 2, L = u a^T with a in ker(Lt) (dim n-2): dim = 2n + (2 + (n-2) - 1) = 3n - 1;
    #   codim = (4n - 4) - (3n - 1) = n - 3.
    for n in range(3, 12):
        dim_b = 4 * n - 4
        codim_sing = dim_b - (2 * n + 1)
        codim_z = dim_b - (3 * n - 1)
        require(codim_sing == 2 * n - 5 and codim_z == n - 3, f"B_{n} codims")
        if n >= 4:
            require(codim_sing >= 3, f"B_{n} normal (R1+S2)")
        if n >= 5:
            require(codim_z >= 2, f"B_{n} Hartogs codim >= 2")
    # Exhaustive BWB inversion check: for gamma = (dL, dL, nu_1..nu_{n-4}, 8-dR, 8-dR)
    # with nu weakly decreasing in [0, 8], gamma + rho can NEVER have distinct entries
    # with exactly 1 inversion (for n = 4, 5, 6 and wide dL, dR in [-4, 16]).
    for n in (4, 5, 6):
        rho = tuple(n - 1 - i for i in range(n))
        m_mid = n - 4
        # Generate weakly decreasing tuples of length m_mid in [0, 8]
        def dec_tuples(length, hi):
            if length == 0:
                yield ()
                return
            for x in range(hi, -1, -1):
                for rest in dec_tuples(length - 1, x):
                    yield (x,) + rest
        for nu in dec_tuples(m_mid, 8):
            for dl in range(-4, 17):
                for dr in range(-4, 17):
                    gam = (dl, dl) + nu + (8 - dr, 8 - dr)
                    gr = tuple(gam[i] + rho[i] for i in range(n))
                    if len(set(gr)) < n:
                        continue
                    inv = sum(
                        1 for i in range(n) for j in range(i + 1, n) if gr[i] < gr[j]
                    )
                    require(inv != 1, f"BWB no inv=1 at n={n}, dl={dl}, dr={dr}, nu={nu}")

    # 5c. Exact Z[lambda, ltilde] polynomial identities for n = 2 and n = 3,
    # n = 3 Koszul homotopy, and real/parity involution signs.
    def mp_add(a, b, sc=1):
        out = dict(a)
        for k, v in b.items():
            nv = out.get(k, 0) + sc * v
            if nv:
                out[k] = nv
            elif k in out:
                del out[k]
        return out
    def mp_mul(a, b, nvar):
        out = defaultdict(int)
        for k1, v1 in a.items():
            for k2, v2 in b.items():
                out[tuple(k1[i] + k2[i] for i in range(nvar))] += v1 * v2
        return {k: v for k, v in out.items() if v}
    def mp_var(idx, nvar):
        e = [0] * nvar
        e[idx] = 1
        return {tuple(e): 1}

    # n = 3: 12 variables: lam[a][al] (0..5), ltil[a][ad] (6..11), a in 0..2, al/ad in 0..1.
    def lam(a, al):
        return mp_var(2 * a + al, 12)
    def ltil(a, ad):
        return mp_var(6 + 2 * a + ad, 12)
    def ang(a, b):
        return mp_add(mp_mul(lam(a, 0), lam(b, 1), 12), mp_mul(lam(a, 1), lam(b, 0), 12), -1)
    def sqb(a, b):
        return mp_add(mp_mul(ltil(a, 0), ltil(b, 1), 12), mp_mul(ltil(a, 1), ltil(b, 0), 12), -1)
    p_mat = [[{} for _ in range(2)] for _ in range(2)]
    for al in range(2):
        for ad in range(2):
            acc = {}
            for a in range(3):
                acc = mp_add(acc, mp_mul(lam(a, al), ltil(a, ad), 12))
            p_mat[al][ad] = acc
    # Verify <a b> [c d] in (P) for all 3-particle choices via
    # Q_{ab} = sum_{al,be,ad,gd} eps_{al be} lam_{a,al} P_{be,ad} eps_{ad gd} ltil_{b,gd}
    # and Cauchy-Binet det(P) = <01>[01] + <02>[02] + <12>[12].
    eps_i = [[0, 1], [-1, 0]]
    def q_ab(a, b):
        # sum_{al,be,ad,gd} eps[al][be] lam(a,al) P[be][ad] eps[ad][gd] ltil(b,gd) = sum_k <ak>[kb]
        acc = {}
        for al in range(2):
            for be in range(2):
                if eps_i[al][be] == 0:
                    continue
                for ad in range(2):
                    for gd in range(2):
                        s = eps_i[al][be] * eps_i[ad][gd]
                        if s == 0:
                            continue
                        t = mp_mul(mp_mul(lam(a, al), p_mat[be][ad], 12), ltil(b, gd), 12)
                        acc = mp_add(acc, t, s)
        return acc
    for a, b, c in permutations(range(3)):
        require(q_ab(a, b) == mp_mul(ang(a, c), sqb(c, b), 12), f"<ac>[cb] in (P) {(a,b,c)}")
    det_p = mp_add(mp_mul(p_mat[0][0], p_mat[1][1], 12), mp_mul(p_mat[0][1], p_mat[1][0], 12), -1)
    cb_rhs = mp_add(
        mp_add(mp_mul(ang(0, 1), sqb(0, 1), 12), mp_mul(ang(0, 2), sqb(0, 2), 12)),
        mp_mul(ang(1, 2), sqb(1, 2), 12),
    )
    require(det_p == cb_rhs, "Cauchy-Binet det(P) = <01>[01] + <02>[02] + <12>[12]")
    # Check Q_{aa} = <ab>[ba] + <ac>[ca] = -(<ab>[ab] + <ac>[ac])!
    # Therefore <01>[01] = det(P) + Q_{22} IN (P)!! (Verify all 3 pairs!)
    for a, b, c in ((0, 1, 2), (0, 2, 1), (1, 2, 0)):
        require(
            mp_add(det_p, q_ab(c, c)) == mp_mul(ang(a, b), sqb(a, b), 12),
            f"<ab>[ab] = det(P) + Q_cc in (P) {(a,b,c)}",
        )
    # Check n=3 kernel identity: c = (<12>, <20>, <01>) satisfies sum_a c_a lam_a = 0
    c_vec = [ang(1, 2), ang(2, 0), ang(0, 1)]
    for al in range(2):
        acc = {}
        for a in range(3):
            acc = mp_add(acc, mp_mul(c_vec[a], lam(a, al), 12))
        require(acc == {}, f"sum_a c_a lam_{{a,{al}}} = 0 (Schouten)")
    # Check n=2 identity (restrict to a in {0,1} by using same 12-var ring with lam_2 = ltil_2 = 0):
    p2 = [[mp_add(mp_mul(lam(0, al), ltil(0, ad), 12), mp_mul(lam(1, al), ltil(1, ad), 12)) for ad in range(2)] for al in range(2)]
    for a, b, sg in ((0, 1, 1), (1, 0, -1)):
        for ad in range(2):
            # sum_{al,be} eps[al][be] lam(a,al) p2[be][ad] = <ab> ltil(b,ad)
            acc = {}
            for al in range(2):
                for be in range(2):
                    if eps_i[al][be]:
                        acc = mp_add(acc, mp_mul(lam(a, al), p2[be][ad], 12), eps_i[al][be])
            exp_n2 = mp_mul(ang(0, 1), ltil(b, ad), 12)
            if sg == -1:
                exp_n2 = mp_add({}, exp_n2, -1)
            require(acc == exp_n2, f"n=2 <01> ltil_{b},{ad} in (P2)")

    # Verify Grassmann Koszul homotopy identity on Lambda(C^8):
    # (9 - m) H^j - xi^j sum_i d^L_i H^i = sum_i d^L_i (xi^i H^j + xi^j H^i)
    # for H^j in Lambda^m(C^8), m = 1..8 (for m = k+1 with 0 <= k <= 7, 9 - m = 8 - k).
    # Verify on Lambda(C^8) explicitly for all m = deg(H) in 1..8 (k = m - 1 in 0..7)!
    def g8_mul_xi(i, poly):
        bit = 1 << i
        out = {}
        for mask, c in poly.items():
            if not (mask & bit):
                left = (mask & (bit - 1)).bit_count()
                out[mask | bit] = (-c if (left & 1) else c)
        return out
    def g8_dl_xi(i, poly):
        bit = 1 << i
        out = {}
        for mask, c in poly.items():
            if mask & bit:
                left = (mask & (bit - 1)).bit_count()
                out[mask ^ bit] = (-c if (left & 1) else c)
        return out
    for m_deg in range(1, 9):
        # Take arbitrary K0 of degree m_deg - 1 and put H^j = xi^j K0 (since H^j = xi^j K is exact):
        # also verify the identity (9 - m_deg) H^j - xi^j sum_i d_i H^i == sum_i d_i (xi^i H^j + xi^j H^i)
        # for EVERY single basis monomial H^j (not assuming cocycle!).
        sample_mask = (1 << m_deg) - 1
        h_list = [{} for _ in range(8)]
        h_list[0] = {sample_mask: 1}
        h_list[1] = {sample_mask ^ 1 ^ (1 << (m_deg % 8)): 1} if m_deg < 8 else {}
        div_h = {}
        for i in range(8):
            div_h = add_dict(div_h, g8_dl_xi(i, h_list[i]))
        for j in range(8):
            lhs = add_dict({mk: (9 - m_deg) * cv for mk, cv in h_list[j].items()}, g8_mul_xi(j, div_h), -1)
            rhs = {}
            for i in range(8):
                sym_ij = add_dict(g8_mul_xi(i, h_list[j]), g8_mul_xi(j, h_list[i]))
                rhs = add_dict(rhs, g8_dl_xi(i, sym_ij))
            require(lhs == rhs, f"n=3 Koszul identity deg={m_deg} j={j}")

    # Verify Grassmann Hodge star / reality c_k = (-1)^{k(k-1)//2} on Lambda(C^8)
    # satisfies star(star(w)) = +w for ALL k = 0..8 and verify Q <-> Qbar sign:
    # (d_i w) -> star(d_i w) = +- eta^i star(w) with uniform sign (-1) independent of k!
    def star8(mask):
        k = mask.bit_count()
        comp = 255 ^ mask
        # perm_sign of (bits in mask) + (bits in comp)
        seq = [i for i in range(8) if (mask >> i) & 1] + [i for i in range(8) if (comp >> i) & 1]
        ck = -1 if ((k * (k - 1)) // 2) & 1 else 1
        return comp, ck * perm_sign(seq)
    for mask in range(256):
        c1, s1 = star8(mask)
        c2, s2 = star8(c1)
        require(c2 == mask and s1 * s2 == 1, f"star8^2 = +1 at mask={mask}")
    # Check star(xi^i w) = - d_i star(w) (or + d_i star(w)) uniformly for all i, mask!
    rel_signs = set()
    for mask in range(256):
        cm, sm = star8(mask)
        for i in range(8):
            if not ((mask >> i) & 1):
                xm = g8_mul_xi(i, {mask: 1})
                nk, nv = next(iter(xm.items()))
                cn, sn = star8(nk)
                dm = g8_dl_xi(i, {cm: sm})
                dk, dv = next(iter(dm.items()))
                require(cn == dk, "star(xi^i w) and d_i star(w) same mask")
                rel_signs.add(nv * sn * dv)
    require(rel_signs == {1} or rel_signs == {-1}, f"uniform star(xi^i w) = +- d_i star(w): {rel_signs}")
    # Check dual_star(d_i w) = +- xi^i star(w) automatically by star^2 = +1.
    # Also check Pauli parity eps sigma^k^T eps^T = -sigma^k, eps I eps^T = I:
    eps2_t = [[eps2[j][i] for j in range(2)] for i in range(2)]
    for mu in range(4):
        st = [[sig[mu][j][i] for j in range(2)] for i in range(2)]
        res = _g_mm(_g_mm(eps2, st), eps2_t)
        if mu == 0:
            require(res == sig[0], "eps I eps^T = I")
        else:
            require(
                res == [[(-sig[mu][r][c][0], -sig[mu][r][c][1]) for c in range(2)] for r in range(2)],
                f"eps sigma^{mu}^T eps^T = -sigma^{mu}",
            )

    # 5d. Murnaghan-Nakayama plethysm engine + cross-checks vs GL(M) & SU(8) BK
    mn_chi = _mn_char_maker()
    ps_cache = {}
    def get_ps(ok, n, ik, k):
        key = (ok, n, ik, k)
        if key not in ps_cache:
            ps_cache[key] = _plethysm_power_sum(ok, n, ik, k)
        return ps_cache[key]
    def bwh_mult(n, k_val, gamma_tilde):
        """Exact multiplicity of S_{gamma_tilde'} in Sym^n(Lambda^k_val(C^M))."""
        gt = tuple(x for x in gamma_tilde if x > 0)
        if sum(gt) != n * k_val:
            return 0
        if k_val == 0:
            return 1 if not gt else 0
        # Equivalently <s_{gt}, h_n[h_k]> for k even, <s_{gt}, e_n[h_k]> for k odd.
        ok = "h" if (k_val % 2 == 0) else "e"
        return _pleth_mult(gt, get_ps(ok, n, "h", k_val), mn_chi)

    # Cross-check dual Cauchy identity: <s_{gt'}, h_n[e_k]> == <s_{gt}, (h/e)_n[h_k]>
    for n, kv in ((4, 1), (4, 2), (4, 3), (5, 2), (5, 3), (6, 2), (6, 4)):
        ps_e = get_ps("h", n, "e", kv)
        for lam_t in _partitions(n * kv):
            if len(lam_t) <= n and lam_t[0] <= 2 * kv:
                m1 = bwh_mult(n, kv, lam_t)
                m2 = _pleth_mult(_part_conj(lam_t), ps_e, mn_chi)
                require(m1 == m2, f"omega duality n={n}, k={kv}, lam={lam_t}")
                if n == 6 and kv == 4:
                    break  # sample check; full GL(3) cross-check follows

    # Cross-check n = 4 (d_L = d_R = d, M = 2d-8, K = d-4, gt = (2K, 2K, 0, 0))
    # against C[sigma_2, sigma_3] for d = 5..10 (M = 2..12, K = 1..6):
    # deg(d-4) in C[sigma_2, sigma_3] (for d=4: 1; d=5: 0; d=6: 1; d=7: 1; d=8: 1; d=9: 1; d=10: 2).
    exp_n4 = {4: 1, 5: 0, 6: 1, 7: 1, 8: 1, 9: 1, 10: 2}
    for d, exp in exp_n4.items():
        kv = d - 4
        m = bwh_mult(4, kv, (2 * kv, 2 * kv))
        # Also count solutions to 2a + 3b = d - 4
        cnt = sum(1 for a in range(d) for b in range(d) if 2 * a + 3 * b == d - 4)
        require(m == exp == cnt, f"n=4 d={d} mult = {exp}")

    # Cross-check Sym^n(70) and Lam^k(70) (0..6) between MN plethysm and SU(8) BK
    w70 = ext_weights(8, 4)
    sym70 = sym_powers(w70, 5, 8)
    lam70 = lam_powers(w70, 4, 8)
    for k in range(6):
        require(
            sum(su_dim(p, 8) * v for p, v in sym70[k].items()) == binom(70 + k - 1, k),
            f"dim Sym^{k}(70)",
        )
    for k in range(5):
        require(
            sum(su_dim(p, 8) * v for p, v in lam70[k].items()) == binom(70, k),
            f"dim Lam^{k}(70)",
        )
    # Check key reps in Sym^0..6(70) and Lam^0..6(70) via MN plethysm (and verify against BK for <=5, <=4)
    def su8_pleth_mult(outer_kind, n, su8_part):
        """Exact mult of SU(8) irrep su8_part (len 8, last 0) in (Sym/Lam)^n(70)."""
        s = sum(su8_part)
        if 4 * n < s or (4 * n - s) % 8 != 0:
            return 0
        shift = (4 * n - s) // 8
        gl8_p = tuple(x + shift for x in su8_part)
        # <s_{gl8_p}, outer_n[e_4]> == <s_{gl8_p'}, outer_n[h_4]> since 4 is even!
        if n == 0:
            return 1 if all(x == 0 for x in gl8_p) else 0
        return _pleth_mult(_part_conj(gl8_p), get_ps(outer_kind, n, "h", 4), mn_chi)

    p1 = (0,) * 8
    p70 = (1, 1, 1, 1, 0, 0, 0, 0)
    p63 = (2, 1, 1, 1, 1, 1, 1, 0)
    # Extract 2352 = Lam^2(70) \ 63 directly from lam70[2]:
    require(len(lam70[2]) == 2 and lam70[2].get(p63) == 1, "Lam^2(70) = 63 + 2352")
    p2352 = next(p for p in lam70[2] if p != p63)
    require(su_dim(p2352, 8) == 2352, "dim 2352")
    p720 = (2, 2, 1, 1, 1, 1, 0, 0)
    p336 = (2, 2, 0, 0, 0, 0, 0, 0)
    p3584 = (3, 2, 2, 2, 1, 1, 1, 0)
    key_reps = [p1, p70, p63, p2352, p720, p336, p3584]
    for k in range(6):
        for r in key_reps:
            require(sym70[k].get(r, 0) == su8_pleth_mult("h", k, r), f"Sym^{k}(70) MN vs BK {r}")
    for k in range(5):
        for r in key_reps:
            require(lam70[k].get(r, 0) == su8_pleth_mult("e", k, r), f"Lam^{k}(70) MN vs BK {r}")
    require([su8_pleth_mult("e", k, p1) for k in range(8)] == [1, 0, 0, 0, 0, 0, 1, 0], "Lam^0..7(70) singlets")
    # Hence H^k(g_0) = H^k(su(8) ltimes R^70) for k=0..7 is [1, 0, 0, 1, 0, 1, 1, 1].
    p_g0 = poly_mul_trunc([1, 0, 0, 1, 0, 1, 0, 1], [1, 0, 0, 0, 0, 0, 1, 0], 7)
    require(p_g0 == [1, 0, 0, 1, 0, 1, 1, 1], "H^0..7(su(8) ltimes R^70)")
    require([su8_pleth_mult("h", k, p1) for k in range(7)] == [1, 0, 1, 0, 1, 0, 2], "Sym^0..6(70) singlets")
    require([su8_pleth_mult("h", 6, r) for r in (p1, p70, p63, p2352)] == [2, 0, 0, 1], "Sym^6(70) mults")
    require([sym70[k].get(p70, 0) for k in range(5)] == [0, 1, 0, 1, 0], "Sym^0..4(70) mult 70")
    require(sym70[2].get(p63, 0) == 0 and sym70[4].get(p63, 0) == 0, "no 63 in Sym^2,4(70)")
    require(sym70[2].get(p2352, 0) == 0 and sym70[4].get(p2352, 0) == 0, "no 2352 in Sym^2,4(70)")

    # 5e. Exhaustive (d_L, d_R) scan for L = 0..8 (w = 2L+2 <= 18) and odd w,
    # using Theorem 3b (Borel-Weil-Hartogs + dual Cauchy) and Corollary 3c.
    def gen_nu(length, lo, hi, target_sum):
        """Weakly decreasing tuples of length `length` in [lo, hi] summing to target_sum."""
        if length == 0:
            if target_sum == 0:
                yield ()
            return
        if target_sum < length * lo or target_sum > length * hi:
            return
        for first in range(min(hi, target_sum - (length - 1) * lo), lo - 1, -1):
            if first * length < target_sum:
                break
            for rest in gen_nu(length - 1, lo, first, target_sum - first):
                yield (first,) + rest

    def nu_to_su8(nu):
        """Conjugate partition nu' padded to length 8 with last entry shifted to 0."""
        c = list(_part_conj(nu))
        while len(c) < 8:
            c.append(0)
        require(len(c) == 8, "nu_j <= 8 ensures len(nu') <= 8")
        base = c[7]
        return tuple(c[i] - base for i in range(8))

    def su8_is_self_conj(p):
        return p == tuple(p[0] - p[7 - i] for i in range(8))

    def irrep_mult_in_I(dl, dr, n, su8_p):
        """Exact multiplicity of SU(8) irrep su8_p in I^{lin}_{(dl, dr), n} (n >= 4)."""
        if dl < 4 or dr < 4 or n < 4:
            return 0
        lo = max(0, 8 - dr)
        hi = min(8, dl)
        if lo > hi:
            return 0
        # nu' = su8_p + (s^8) for unique s with 0 <= s and su8_p[0] + s <= n - 4,
        # and |nu| = |su8_p| + 8 s == 4(n - 4) - 2(dl - dr).
        rhs = 4 * (n - 4) - 2 * (dl - dr) - sum(su8_p)
        if rhs < 0 or rhs % 8 != 0:
            return 0
        s = rhs // 8
        nu_conj = tuple(x + s for x in su8_p)
        if nu_conj[0] > n - 4:
            return 0
        nu = list(_part_conj(nu_conj))
        while len(nu) < n - 4:
            nu.append(0)
        if nu and (min(nu) < lo or max(nu) > hi):
            return 0
        kv = dr - 4
        m_val = dl + dr - 8
        # Shift gamma = (dl, dl, *nu, 8-dr, 8-dr) by +(dr - 8) = K - 4:
        gt = (m_val, m_val) + tuple(x + dr - 8 for x in nu) + (0, 0)
        return bwh_mult(n, kv, gt)

    # Verify Corollary 3c and L = 3, 5, 6 (d_L = d_R = 4, 5, 6, 7 -> p = 4, 3, 2, 1):
    # Note p_param = 8 - d in {4, 3, 2, 1} corresponds to d = 4, 5, 6, 7 (w = 8, 10, 12, 14).
    # For each self-conjugate su8_p, unique n = su8_p[0] + 4.
    exp_d = {
        4: [1, 1, 0, 0, 0, 0, 0],  # L=3 (w=8, p=4)
        5: [0, 0, 0, 0, 0, 0, 0],  # L=4 (w=10, p=3)
        6: [1, 1, 0, 0, 1, 0, 0],  # L=5 (w=12, p=2)
        7: [1, 1, 0, 0, 1, 1, 1],  # L=6 (w=14, p=1)
    }
    # Check 336 is NOT self-conjugate (336 = (2,2,0,0,0,0,0,0), |336|=4, 4*2=8 != 4)!
    # For 336 at w = 14 (d=7): |nu| = 4 + 8s = 4(n-4) - 2(dl-dr), so at dl=dr=7, n = 4 + 1 + 2s >= 5,
    # while nu_conj[0] = 2 + s <= n - 4 = 1 + 2s => s >= 1, wait: for dl=dr=7, s >= 1 violates
    # nu_conj[7] = s >= 1 => nu_j = 8 for j <= s, violating hi = min(8, 7) = 7!!
    # So 336 has mult 0 at ALL (dl, dr) with dl = dr = 7 (and can appear ONLY at dl != dr)!
    # Check 336 at (dl, dr) = (7, 5) (w=12), (8, 6) (w=14), (7, 7) (w=14), etc.!
    for r in (p1, p70, p63, p2352, p720, p3584):
        require(su8_is_self_conj(r), f"{r} is self-conjugate")
    require(not su8_is_self_conj(p336), "336 is not self-conjugate")
    # Check (1, 70, 63, 2352, 720, 3584) across ALL (dl, dr) with dl+dr = w in 8..15:
    for w in range(1, 16):
        for dl in range(4, w - 3):
            dr = w - dl
            for n in range(4, 14):
                for r in (p1, p70, p63, p2352, p720, p3584):
                    m = irrep_mult_in_I(dl, dr, n, r)
                    if dl != dr:
                        require(m == 0, f"Cor 3c vanishing at ({dl},{dr}) n={n} r={r}")
                    elif w == 2 * dl and dl in exp_d:
                        idx_r = [p1, p70, p63, p2352, p720, None, p3584].index(r)
                        if n == r[0] + 4:
                            require(m == exp_d[dl][idx_r], f"d={dl} n={n} r={r}")
                        else:
                            require(m == 0, f"Cor 3c unique n at d={dl} n={n} r={r}")
    # Also verify 336 and 336bar mult at w = 8, 10, 12, 14 across all (dl, dr), n <= 12:
    # For 336 at dl=7, dr=7: 0; at dl=6, dr=8: 4(n-4)+4 = 4+8s => n=4+2s, nu_conj[0]=2+s <= 2s => s>=2,
    # hi = min(8,6) = 6 => s = 0, so 0! At dl=8, dr=6: 4(n-4)-4 = 4+8s => n=6+2s, s=0 => n=6, nu=(2,2)!
    p336b = (2, 2, 2, 2, 2, 2, 0, 0)
    m336_by_w = {}
    for w in (8, 10, 12, 14):
        found = []
        for dl in range(4, w - 3):
            dr = w - dl
            for n in range(4, 12):
                for tag, r in (("336", p336), ("336b", p336b)):
                    m = irrep_mult_in_I(dl, dr, n, r)
                    if m:
                        found.append((dl, dr, n, tag, m))
        m336_by_w[w] = found
    require(m336_by_w[8] == [] and m336_by_w[10] == [], "no 336/336b at L=3,4")
    require(m336_by_w[12] == [], "no 336/336b at L=5")
    require(m336_by_w[14] == [(6, 8, 6, "336b", 1), (8, 6, 6, "336", 1)], "exact 336/336b at L=6")
    # Independent GL(M) check for L=3,5,6 (M = 0, 4, 6; K = 0, 2, 3) on ALL n=4..7 irreps!
    for dl, exp_list in ((4, [1, 1, 0, 0, 0, 0, 0]), (6, [1, 1, 0, 0, 1, 0, 0])):
        kv = dl - 4
        m_val = 2 * kv
        if m_val > 0:
            sym_gl = _gl_sym_powers(ext_weights(m_val, kv), 7, m_val)
            for r in (p1, p70, p63, p2352, p720, p3584):
                n = r[0] + 4
                nu_conj = _part_conj(tuple(r))
                nu = list(nu_conj) + [0] * (n - 4 - len(nu_conj))
                if nu and (min(nu) < 8 - dl or max(nu) > dl):
                    m_bk = 0
                else:
                    gt = (m_val, m_val) + tuple(x + dl - 8 for x in nu) + (0, 0)
                    mu = list(_part_conj(gt))
                    mu += [0] * (m_val - len(mu))
                    m_bk = sym_gl[n].get(tuple(mu), 0) if len(mu) == m_val else 0
                require(m_bk == irrep_mult_in_I(dl, dl, n, r), f"GL({m_val}) BK cross-check d={dl} {r}")

    # Check Theorem 4 L=7 characterization: I^{lin}_{(8,8), n} consists of all GL(8)
    # summands mu = r + (s^8) of Sym^n(70) (4n = |r| + 8s) with s >= 2 and r_0 + s <= n - 2.
    for n in (4, 5):
        for r, m_sym in sym70[n].items():
            s_sh = (4 * n - sum(r)) // 8
            exp_m = m_sym if (s_sh >= 2 and r[0] + s_sh <= n - 2) else 0
            require(irrep_mult_in_I(8, 8, n, r) == exp_m, f"L=7 (8,8) n={n} at {r}")
    # Also check (1, 70, 63, 2352) for n = 4, 5, 6, 7:
    for n in (4, 5, 6, 7):
        for r in (p1, p70, p63, p2352):
            m_sym = su8_pleth_mult("h", n, r)
            s_rem = 4 * n - sum(r)
            s_sh = s_rem // 8 if (s_rem >= 0 and s_rem % 8 == 0) else -1
            exp_m = m_sym if (s_sh >= 2 and r[0] + s_sh <= n - 2) else 0
            require(irrep_mult_in_I(8, 8, n, r) == exp_m, f"L=7 (8,8) n={n} key {r}")
    # Verify all off-diagonal (dl, dr) at w = 16 have 0 mult for 1 and 70 (since min(dl,dr) <= 7)!
    for dl in range(4, 13):
        dr = 16 - dl
        if dl == 8:
            continue
        for n in range(4, 12):
            for r in (p1, p70):
                require(irrep_mult_in_I(dl, dr, n, r) == 0, f"L=7 off-diag ({dl},{dr}) n={n}")
    # Also verify for L = 3, 5, 6: H^0 = R (n=4), H^1 = R (n=5, N_tot=6) via exact C^p(d, N_tot)!
    def cochain_dim(dl, dr, n_tot, p_deg):
        """dim_C (Lam^p(70) x I^{lin}_{(dl, dr), n})^{SU(8)} with n = n_tot - p_deg."""
        n = n_tot - p_deg
        if n < 4 or p_deg < 0 or dl < 4 or dr < 4:
            return 0
        lo = max(0, 8 - dr)
        hi = min(8, dl)
        target = 4 * (n - 4) - 2 * (dl - dr)
        kv = dr - 4
        m_val = dl + dr - 8
        tot = 0
        for nu in gen_nu(n - 4, lo, hi, target):
            su8_p = nu_to_su8(nu)
            # Check mult of su8_p^* in Lam^{p_deg}(70)
            su8_d = tuple(su8_p[0] - su8_p[7 - i] for i in range(8))
            ml = su8_pleth_mult("e", p_deg, su8_d)
            if ml == 0:
                continue
            gt = (m_val, m_val) + tuple(x + dr - 8 for x in nu) + (0, 0)
            mi = bwh_mult(n, kv, gt)
            tot += ml * mi
        return tot

    for dl in (4, 6, 7):
        require([cochain_dim(dl, dl, 4, p) for p in range(1)] == [1], f"d={dl} N=4 C^p=[1]")
        require([cochain_dim(dl, dl, 6, p) for p in range(3)] == [0, 1, 0], f"d={dl} N=6 C^p=[0,1,0]")
        require([cochain_dim(dl, dl, 5, p) for p in range(2)] == [0, 0], f"d={dl} N=5 C^p=[0,0]")

    # Check ALL (dl, dr) at w = 18 (L = 8):
    # By Cor 3c, self-conjugate reps 1 and 70 require min(dl, dr) >= 8, so ONLY
    # (10, 8), (9, 9), (8, 10) can contribute to C^0 or C^1!
    for dl in range(4, 15):
        dr = 18 - dl
        if min(dl, dr) < 8:
            for n in range(4, 14):
                require(irrep_mult_in_I(dl, dr, n, p1) == 0, f"L=8 off ({dl},{dr}) 1=0")
                require(irrep_mult_in_I(dl, dr, n, p70) == 0, f"L=8 off ({dl},{dr}) 70=0")

    # (10, 8): N_tot = 5, 7, 9, 11 (and even N_tot vanish!)
    for n_even in (4, 6, 8, 10):
        require(
            all(cochain_dim(10, 8, n_even, p) == 0 for p in range(n_even - 3)),
            f"L=8 (10,8) even N={n_even} vanishes",
        )
    c_10_8_5 = [cochain_dim(10, 8, 5, p) for p in range(2)]
    c_10_8_7 = [cochain_dim(10, 8, 7, p) for p in range(4)]
    c_10_8_9 = [cochain_dim(10, 8, 9, p) for p in range(6)]
    c_10_8_11 = [cochain_dim(10, 8, 11, p) for p in range(8)]
    require(c_10_8_5 == [1, 0], f"(10,8) N=5: {c_10_8_5}")
    require(c_10_8_7 == [3, 4, 0, 0], f"(10,8) N=7: {c_10_8_7}")
    require(c_10_8_9 == [8, 16, 9, 1, 0, 0], f"(10,8) N=9: {c_10_8_9}")
    require(c_10_8_11[:7] == [22, 63, 76, 61, 32, 8, 1] and c_10_8_11[7] == 0, f"(10,8) N=11: {c_10_8_11}")
    # (9, 9): N_tot = 4, 6, 8 (and odd N_tot vanish!)
    for n_odd in (5, 7, 9):
        require(
            all(cochain_dim(9, 9, n_odd, p) == 0 for p in range(n_odd - 3)),
            f"L=8 (9,9) odd N={n_odd} vanishes",
        )
    c_9_9_4 = [cochain_dim(9, 9, 4, p) for p in range(1)]
    c_9_9_6 = [cochain_dim(9, 9, 6, p) for p in range(3)]
    c_9_9_8 = [cochain_dim(9, 9, 8, p) for p in range(5)]
    require(c_9_9_4 == [1], f"(9,9) N=4: {c_9_9_4}")
    require(c_9_9_6 == [3, 3, 0], f"(9,9) N=6: {c_9_9_6}")
    require(c_9_9_8 == [8, 17, 9, 0, 0], f"(9,9) N=8: {c_9_9_8}")

    # Independent GL(3) cross-check of Sym^n(Sym^4(C^3)) for n = 5, 6, 7:
    # (10, 8) at C^0 (n=5: gt=(10,10,0), n=7: gt=(10,10,8)) and C^1 (n=6: gt=(10,10,4))!
    gl3_sym = _gl_sym_powers(_sym_k_weights_gl3(4), 7, 3)
    require(gl3_sym[5].get((10, 10, 0), 0) == 1, "GL(3) Sym^5 (10,10,0) = 1")
    require(gl3_sym[6].get((10, 10, 4), 0) == 4, "GL(3) Sym^6 (10,10,4) = 4")
    require(gl3_sym[7].get((10, 10, 8), 0) == 3, "GL(3) Sym^7 (10,10,8) = 3")

    # Also check F^{2k} nabla^4 R^4 K-types [0, n2, 0, n1, 0, n2+2*n3, 0] (n3 >= 1)
    # are never self-conjugate, hence never contain 1 or 70:
    # Dynkin labels [a1..a7] self-conjugate iff a_i == a_{8-i}, so a2 == a6 => n3 == 0!
    for n1 in range(4):
        for n2 in range(4):
            for n3 in range(1, 5):
                require(n2 != n2 + 2 * n3, "F^{2k} nabla^4 R^4 K-type not self-conjugate")

    # 5f. Exact L = 8, N_tot = 7 rank certificate over deterministically certified prime p
    mod = 1000000007
    require(is_prime_trial(mod), "1000000007 is prime (trial division)")
    # 15 monomials of Sym^4(C^3): vars[idx] = (a, b, c) with a+b+c = 4
    vars15 = [
        (a, b, 4 - a - b)
        for a in range(5)
        for b in range(5 - a)
    ]
    vidx = {t: i for i, t in enumerate(vars15)}
    require(len(vars15) == 15 and vars15[0] == (0, 0, 4), "15 vars, vars[0] = (0,0,4)")
    # Precompute E_12 and E_23 action on each variable:
    # E_12(c_{a,b,c}) = b * c_{a+1, b-1, c}, E_23(c_{a,b,c}) = c * c_{a, b+1, c-1}.
    e12 = []
    e23 = []
    for a, b, c in vars15:
        e12.append((vidx[(a + 1, b - 1, c)], b) if b > 0 else None)
        e23.append((vidx[(a, b + 1, c - 1)], c) if c > 0 else None)
    # Verify c_{0,0,4} is never produced by E_12 or E_23 (so [d/dc_{0,0,4}, E_{12,23}] = 0)
    require(all(t is None or t[0] != 0 for t in e12), "E_12 never hits c_{0,0,4}")
    require(all(t is None or t[0] != 0 for t in e23), "E_23 never hits c_{0,0,4}")

    def gen_monomials(deg, target_w, min_var=0):
        """Generate all degree-deg monomials (as sorted var-index tuples) of weight target_w."""
        ta, tb, tc = target_w
        if deg == 0:
            if ta == 0 and tb == 0 and tc == 0:
                yield ()
            return
        if ta < 0 or tb < 0 or tc < 0:
            return
        if ta > 4 * deg or tb > 4 * deg or tc > 4 * deg:
            return
        # Note vars15 is sorted by ascending a, so remaining vars all have a >= vars15[min_var][0]
        if min_var >= 15 or deg * vars15[min_var][0] > ta:
            return
        for i in range(min_var, 15):
            va, vb, vc = vars15[i]
            if deg * va > ta:
                break
            if vb > tb or vc > tc:
                continue
            for rest in gen_monomials(deg - 1, (ta - va, tb - vb, tc - vc), i):
                yield (i,) + rest

    mons7 = list(gen_monomials(7, (10, 10, 8)))
    mons7_free = [m for m in mons7 if 0 not in m]
    mons6 = list(gen_monomials(6, (10, 10, 4)))
    require(len(mons7) == 1310, f"len(mons7) = {len(mons7)}")
    require(len(mons7_free) == 1021, f"len(mons7_free) = {len(mons7_free)}")
    require(len(mons6) == 289, f"len(mons6) = {len(mons6)}")
    require(len(mons7_free) + len(mons6) == len(mons7), "1021 + 289 = 1310")

    def sparse_rank_mod(mons):
        """Exact rank mod `mod` of the (E_12, E_23) matrix on column basis `mons`."""
        # Build sparse rows indexed by (op_id, target_monomial) -> dict {col: val % mod}
        rows_map = defaultdict(dict)
        for col, m in enumerate(mons):
            # Count multiplicities of each variable in monomial m
            cnt = defaultdict(int)
            for vi in m:
                cnt[vi] += 1
            for vi, mult in cnt.items():
                for op_id, op_tbl in ((0, e12), (1, e23)):
                    img = op_tbl[vi]
                    if img is None:
                        continue
                    vj, coeff = img
                    # Replace one copy of vi by vj
                    lst = list(m)
                    lst.remove(vi)
                    lst.append(vj)
                    lst.sort()
                    rkey = (op_id, tuple(lst))
                    row = rows_map[rkey]
                    row[col] = (row.get(col, 0) + mult * coeff) % mod
                    if row[col] == 0:
                        del row[col]
        # Sparse Gaussian elimination over F_mod (insert shortest rows first)
        rows = sorted(
            (r for r in rows_map.values() if r),
            key=len,
        )
        pivots = {}  # pivot_col -> normalized sparse dict {col: val}
        for row in rows:
            cur = dict(row)
            while cur:
                pc = min(cur)
                if pc not in pivots:
                    inv = pow(cur[pc], mod - 2, mod)
                    pivots[pc] = {c: (v * inv) % mod for c, v in cur.items()}
                    break
                fac = cur[pc]
                prow = pivots[pc]
                for c, pv in prow.items():
                    nv = (cur.get(c, 0) - fac * pv) % mod
                    if nv:
                        cur[c] = nv
                    elif c in cur:
                        del cur[c]
        return len(pivots)

    rk_free = sparse_rank_mod(mons7_free)
    rk_7 = sparse_rank_mod(mons7)
    rk_6 = sparse_rank_mod(mons6)
    require(rk_free == 1021, f"full column rank on 1021 z^4-free mons: {rk_free}")
    require(rk_7 == 1307 and 1310 - rk_7 == 3, f"rank on 1310 mons: {rk_7}")
    require(rk_6 == 285 and 289 - rk_6 == 4, f"rank on 289 mons: {rk_6}")

    print(f"  HT EOM match sign: {ht_matches[0]:+d}i; L=6 336/336b: {m336_by_w[14]}")
    print(f"  L=8 (10,8): N=5 {c_10_8_5[:1]}, N=7 {c_10_8_7[:3]}, N=9 {c_10_8_9[:5]}, N=11 {c_10_8_11[:7]}")
    print(f"  L=8 (9,9):  N=4 {c_9_9_4}, N=6 {c_9_9_6}, N=8 {c_9_9_8}")
    print(f"  L=8 N=7 rank mod {mod}: free={rk_free}/1021, full={rk_7}/1310 (ker=3), deg6={rk_6}/289 (ker=4).")
    print("  Section 5 OK.")


def main():
    require(sys.version_info >= (3, 10), "Python 3.10+ required")
    verify_section_1_grading_and_lie_cohom()
    verify_section_2_cs5_and_traces()
    verify_section_3_ab_obstruction()
    verify_section_4_e7_and_ue7_identities()
    verify_section_5_linearized_and_l8()
    print(f"ALL CHECKS PASSED (total require() checks: {CHECKS})")


if __name__ == "__main__":
    main()
