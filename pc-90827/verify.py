#!/usr/bin/env python3
"""Exact-arithmetic verifier for PC-90827 (issue #6391) partial-result package.

Uses only the Python standard library and exact integer / Fraction / Q(i)
arithmetic (no floating-point arithmetic).
"""

from fractions import Fraction
import hashlib
import json
from pathlib import Path
import sys

ZERO = Fraction(0)
ONE = Fraction(1)
HALF = Fraction(1, 2)
QUARTER = Fraction(1, 4)


def fail(msg):
    print(f"FAIL: {msg}")
    print("NOT VERIFIED")
    sys.exit(1)


def require(cond, msg):
    if not cond:
        fail(msg)


# ---- Exact Gaussian rational Q(i) helpers: represented as (re, im) of Fraction ----

def q_add(a, b):
    return (a[0] + b[0], a[1] + b[1])


def q_sub(a, b):
    return (a[0] - b[0], a[1] - b[1])


def q_mul(a, b):
    return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])


def q_conj(a):
    return (a[0], -a[1])


def q_is_zero(a):
    return a[0] == 0 and a[1] == 0


def qm_zero(r, c):
    z = (ZERO, ZERO)
    return [[z for _ in range(c)] for _ in range(r)]


def qm_eye(n):
    m = qm_zero(n, n)
    for k in range(n):
        m[k][k] = (ONE, ZERO)
    return m


def qm_add(a, b):
    return [[q_add(a[i][j], b[i][j]) for j in range(len(a[0]))] for i in range(len(a))]


def qm_sub(a, b):
    return [[q_sub(a[i][j], b[i][j]) for j in range(len(a[0]))] for i in range(len(a))]


def qm_scale(s, a):
    return [[q_mul(s, a[i][j]) for j in range(len(a[0]))] for i in range(len(a))]


def qm_dag(a):
    r, c = len(a), len(a[0])
    return [[q_conj(a[i][j]) for i in range(r)] for j in range(c)]


def qm_T(a):
    r, c = len(a), len(a[0])
    return [[a[i][j] for i in range(r)] for j in range(c)]


def qm_mul(a, b):
    r, k, c = len(a), len(a[0]), len(b[0])
    out = qm_zero(r, c)
    for i in range(r):
        ai = a[i]
        oi = out[i]
        for t in range(k):
            ait = ai[t]
            if q_is_zero(ait):
                continue
            bt = b[t]
            for j in range(c):
                if not q_is_zero(bt[j]):
                    oi[j] = q_add(oi[j], q_mul(ait, bt[j]))
    return out


def qm_eq(a, b):
    if len(a) != len(b) or len(a[0]) != len(b[0]):
        return False
    for i in range(len(a)):
        for j in range(len(a[0])):
            if a[i][j] != b[i][j]:
                return False
    return True


def build_fermions_sparse(n_modes):
    """Return list of annihilation ops as dicts col -> list of (row, int_val)."""
    dim = 1 << n_modes
    ops = []
    for k in range(n_modes):
        mask_below = (1 << k) - 1
        bit = 1 << k
        d = {}
        for s in range(dim):
            if s & bit:
                sgn = -1 if ((s & mask_below).bit_count() & 1) else 1
                d[s] = [(s ^ bit, sgn)]
        ops.append(d)
    return ops


def sparse_to_qm(d, dim):
    m = qm_zero(dim, dim)
    for col, lst in d.items():
        for row, val in lst:
            m[row][col] = (Fraction(val), ZERO)
    return m


def check_theorem1_and_theorem2():
    """Exact Q(i) checks for Theorem 1 (rung algebra, Lemma 2.1, constants) and Theorem 2 (Lemma 3.1, BdG)."""
    checks = 0
    # 1. Exact rational inequalities in Theorem 1(4)
    require(Fraction(64, 129) < HALF, "64/129 < 1/2")
    require(Fraction(512) < Fraction(129, 4) * Fraction(129, 4), "512 < (129/4)^2")
    require(Fraction(128, 3) < Fraction(43), "128/3 < 43")
    checks += 3

    # 2. Single-rung 4-mode Fock space (dim 16): modes (c1u, c1d, c2u, c2d)
    sp4 = build_fermions_sparse(4)
    c1u, c1d, c2u, c2d = [sparse_to_qm(d, 16) for d in sp4]
    I16 = qm_eye(16)
    Z16 = qm_zero(16, 16)
    c1ud, c1dd, c2ud, c2dd = qm_dag(c1u), qm_dag(c1d), qm_dag(c2u), qm_dag(c2d)

    def spin_ops(cu, cd):
        cud, cdd = qm_dag(cu), qm_dag(cd)
        sx = qm_scale((HALF, ZERO), qm_add(qm_mul(cud, cd), qm_mul(cdd, cu)))
        sy = qm_scale((ZERO, -HALF), qm_sub(qm_mul(cud, cd), qm_mul(cdd, cu)))
        sz = qm_scale((HALF, ZERO), qm_sub(qm_mul(cud, cu), qm_mul(cdd, cd)))
        return sx, sy, sz

    s1 = spin_ops(c1u, c1d)
    s2 = spin_ops(c2u, c2d)
    H_SS = qm_add(qm_add(qm_mul(s1[0], s2[0]), qm_mul(s1[1], s2[1])), qm_mul(s1[2], s2[2]))
    n_tot = qm_add(
        qm_add(qm_mul(c1ud, c1u), qm_mul(c1dd, c1d)),
        qm_add(qm_mul(c2ud, c2u), qm_mul(c2dd, c2d)),
    )
    D_i = qm_add(H_SS, qm_scale((Fraction(3, 8), ZERO), n_tot))

    # Rotated layer-2 operators: tc2u = c2d, tc2d = -c2u
    tc2u = c2d
    tc2d = qm_scale((-ONE, ZERO), c2u)
    ts2 = spin_ops(tc2u, tc2d)
    require(qm_eq(s2[0], qm_scale((-ONE, ZERO), ts2[0])), "S2x = -tS2x")
    require(qm_eq(s2[1], ts2[1]), "S2y = +tS2y")
    require(qm_eq(s2[2], qm_scale((-ONE, ZERO), ts2[2])), "S2z = -tS2z")
    checks += 3

    # Exact spectrum of D_i via explicit orthogonal eigenbasis of all 16 states:
    # 12 states with n1 != 1 or n2 != 1 are diagonal in Fock basis; (1,1) splits into
    # |u,u>, |d,d> (eig 1), |u,d>+|d,u> (eig 1), |u,d>-|d,u> (eig 0).
    # Verify D_i * v = lam * v on all 16 mutually orthogonal nonzero vectors!
    def evec(idx):
        v = qm_zero(16, 1)
        v[idx][0] = (ONE, ZERO)
        return v

    # Bit order: 0=c1u, 1=c1d, 2=c2u, 3=c2d
    # c1u^d c2d^d |0> = |1 + 8> = |9> (since c2d^d|0>=|8>, c1u^d|8>=+|9>)
    # c1d^d c2u^d |0> = |2 + 4> = |6> (since c2u^d|0>=|4>, c1d^d|4>=+|6>)
    basis_eigs = []
    for s in range(16):
        n1 = (s & 1) + ((s >> 1) & 1)
        n2 = ((s >> 2) & 1) + ((s >> 3) & 1)
        if n1 == 1 and n2 == 1 and s in (6, 9):
            continue
        if n1 == 1 and n2 == 1:
            basis_eigs.append((evec(s), ONE))
        else:
            basis_eigs.append((evec(s), Fraction(3 * (n1 + n2), 8)))
    v_sing = qm_sub(evec(9), evec(6))
    v_trip0 = qm_add(evec(9), evec(6))
    basis_eigs.append((v_sing, ZERO))
    basis_eigs.append((v_trip0, ONE))
    require(len(basis_eigs) == 16, "16 rung eigenvectors")
    mults = {}
    for v, lam in basis_eigs:
        require(qm_eq(qm_mul(D_i, v), qm_scale((lam, ZERO), v)), f"D_i eig {lam}")
        mults[lam] = mults.get(lam, 0) + 1
    expected_mults = {
        ZERO: 2,
        Fraction(3, 8): 4,
        Fraction(3, 4): 2,
        ONE: 3,
        Fraction(9, 8): 4,
        Fraction(3, 2): 1,
    }
    require(mults == expected_mults, f"D_i multiplicities {mults}")
    checks += 2

    # Pairing operators and ||Phi||^2 = 2, ||X|| = 2
    Phi_u = qm_mul(c1u, c2d)
    Phi_d = qm_scale((-ONE, ZERO), qm_mul(c1d, c2u))
    Phi = qm_add(Phi_u, Phi_d)
    Phid = qm_dag(Phi)
    X_op = qm_add(Phi, Phid)
    require(qm_eq(Phi, qm_add(qm_mul(c1u, tc2u), qm_mul(c1d, tc2d))), "Phi in rotated basis")
    # Check Phi^d |0> = -(c1u^d c2d^d - c1d^d c2u^d)|0> = -v_sing (norm^2 = 2)
    phid_0 = qm_mul(Phid, evec(0))
    require(qm_eq(phid_0, qm_scale((-ONE, ZERO), v_sing)), "Phi^d|0> = -v_sing")
    # Check Phi^d Phi spectrum via diagonalization on Fock basis (only 6,9 mix)
    PdP = qm_mul(Phid, Phi)
    pdp_eigs = set()
    for v, _ in basis_eigs:
        pv = qm_mul(PdP, v)
        # find eigenvalue
        found = False
        for cand in (ZERO, ONE, Fraction(2)):
            if qm_eq(pv, qm_scale((cand, ZERO), v)):
                pdp_eigs.add(cand)
                found = True
                break
        require(found, "Phi^d Phi eigenvector")
    require(pdp_eigs == {ZERO, ONE, Fraction(2)}, f"Phi^d Phi spec {pdp_eigs}")
    # Also check Phi |0> = 0, Phi (Phi^d |0>) = 2 |0>
    require(qm_eq(qm_mul(Phi, evec(0)), qm_zero(16, 1)), "Phi|0>=0")
    require(qm_eq(qm_mul(Phi, phid_0), qm_scale((Fraction(2), ZERO), evec(0))), "Phi Phi^d|0>=2|0>")
    # Check X_op is Hermitian with X(X^2 - I)(X^2 - 4I) = 0 and X(X^2 - I) != 0 => ||X|| = 2
    require(qm_eq(X_op, qm_dag(X_op)), "X Hermitian")
    X2 = qm_mul(X_op, X_op)
    X_m1 = qm_mul(X_op, qm_sub(X2, I16))
    require(not qm_eq(X_m1, Z16), "X has eigenvalue +-2")
    require(qm_eq(qm_mul(X_m1, qm_sub(X2, qm_scale((Fraction(4), ZERO), I16))), Z16), "spec(X) in {-2,-1,0,1,2}")
    checks += 8

    # 3. Scaled b-modes: tb_k = sqrt(2) * b_k (stays in exact Q(i)!)
    tb = [
        qm_add(c1u, qm_dag(tc2u)),
        qm_sub(c1ud, tc2u),
        qm_add(c1d, qm_dag(tc2d)),
        qm_sub(c1dd, tc2d),
    ]
    tbd = [qm_dag(x) for x in tb]
    # Check CAR: {tb_a, tb_b} = 0, {tb_a, tb_b^d} = 2 delta_{ab} I
    for a in range(4):
        for b in range(4):
            ac1 = qm_add(qm_mul(tb[a], tb[b]), qm_mul(tb[b], tb[a]))
            require(qm_eq(ac1, Z16), f"{{b_{a}, b_{b}}}=0")
            ac2 = qm_add(qm_mul(tb[a], tbd[b]), qm_mul(tbd[b], tb[a]))
            want = qm_scale((Fraction(2), ZERO), I16) if a == b else Z16
            require(qm_eq(ac2, want), f"{{b_{a}, b_{b}^d}}=delta")
    checks += 32

    mhat = [qm_scale((HALF, ZERO), qm_mul(tbd[a], tb[a])) for a in range(4)]
    sum_m = qm_add(qm_add(mhat[0], mhat[1]), qm_add(mhat[2], mhat[3]))
    require(
        qm_eq(qm_sub(sum_m, qm_scale((Fraction(2), ZERO), I16)), qm_scale((-ONE, ZERO), X_op)),
        "sum(mhat - 1/2) = -X",
    )
    # n_i - 2I = (b0^d b1^d + b2^d b3^d) + h.c.
    pair_n = qm_scale((HALF, ZERO), qm_add(qm_mul(tbd[0], tbd[1]), qm_mul(tbd[2], tbd[3])))
    require(
        qm_eq(qm_sub(n_tot, qm_scale((Fraction(2), ZERO), I16)), qm_add(pair_n, qm_dag(pair_n))),
        "n_i - 2I pure pairing",
    )
    checks += 2

    def q_op(v, w, sgn):
        # v, w: length-4 lists of Q(i)
        tbv = qm_zero(16, 16)
        tbw = qm_zero(16, 16)
        for k in range(4):
            if not q_is_zero(v[k]):
                tbv = qm_add(tbv, qm_scale(q_conj(v[k]), tb[k]))
            if not q_is_zero(w[k]):
                tbw = qm_add(tbw, qm_scale(q_conj(w[k]), tb[k]))
        tbvd, tbwd = qm_dag(tbv), qm_dag(tbw)
        mv = qm_scale((HALF, ZERO), qm_mul(tbvd, tbv))
        mw = qm_scale((HALF, ZERO), qm_mul(tbwd, tbw))
        p_diff = qm_scale((HALF, ZERO), qm_sub(qm_mul(tbvd, tbwd), qm_mul(tbw, tbv)))
        part1 = qm_scale((HALF, ZERO), qm_sub(qm_sub(I16, mv), mw))
        part2 = qm_scale((Fraction(sgn, 2), ZERO), p_diff)
        return qm_add(part1, part2)

    def eb(k, im=False):
        out = [(ZERO, ZERO)] * 4
        out[k] = (ZERO, ONE) if im else (ONE, ZERO)
        return out

    e0, e1, e2, e3 = eb(0), eb(1), eb(2), eb(3)
    ie2, ie3 = eb(2, True), eb(3, True)

    require(qm_eq(q_op(e0, e1, 1), qm_dag(Phi_u)), "q(e0,e1,+) = Phi_u^d")
    require(qm_eq(q_op(e0, e1, -1), Phi_u), "q(e0,e1,-) = Phi_u")
    require(qm_eq(q_op(e2, e3, 1), qm_dag(Phi_d)), "q(e2,e3,+) = Phi_d^d")
    require(qm_eq(q_op(e2, e3, -1), Phi_d), "q(e2,e3,-) = Phi_d")
    checks += 4

    pairs = [
        (q_op(e0, e1, 1), q_op(e2, e3, -1)),
        (q_op(e0, e3, 1), q_op(e1, e2, -1)),
        (q_op(e0, ie3, 1), q_op(e1, ie2, 1)),
    ]
    rhs = qm_zero(16, 16)
    for idx, (u, v) in enumerate(pairs, 1):
        require(qm_eq(qm_mul(u, u), Z16), f"u_{idx}^2 = 0")
        require(qm_eq(qm_mul(v, v), Z16), f"v_{idx}^2 = 0")
        require(qm_eq(qm_mul(u, v), qm_mul(v, u)), f"[u_{idx}, v_{idx}] = 0")
        uv = qm_mul(u, v)
        rhs = qm_add(rhs, qm_add(uv, qm_dag(uv)))
        checks += 3
    rhs = qm_scale((-QUARTER, ZERO), rhs)
    require(qm_eq(H_SS, rhs), "Exact 3-term RMZT identity for S1.S2")
    checks += 1

    # 4. BdG 8x8 matrix identities for all q-operators used
    tpsi = tb + tbd
    tpsid = tbd + tb
    Gam = qm_zero(8, 8)
    Sigx = qm_zero(8, 8)
    for k in range(4):
        Gam[k][k] = (ONE, ZERO)
        Gam[4 + k][4 + k] = (-ONE, ZERO)
        Sigx[k][4 + k] = (ONE, ZERO)
        Sigx[4 + k][k] = (ONE, ZERO)
    Z8 = qm_zero(8, 8)
    Z2 = qm_zero(2, 2)
    for (v, w, sgn) in [
        (e0, e1, 1), (e0, e1, -1), (e2, e3, 1), (e2, e3, -1),
        (e0, e3, 1), (e1, e2, -1), (e0, ie3, 1), (e1, ie2, 1),
    ]:
        Q = qm_zero(8, 8)
        sc = (Fraction(sgn, 2), ZERO)
        h = (HALF, ZERO)
        mh = (-HALF, ZERO)
        for a in range(4):
            for b in range(4):
                Q[a][b] = q_mul(mh, q_add(q_mul(v[a], q_conj(v[b])), q_mul(w[a], q_conj(w[b]))))
                Q[a][4 + b] = q_mul(sc, q_sub(q_mul(v[a], w[b]), q_mul(w[a], v[b])))
                Q[4 + a][b] = q_mul(sc, q_sub(q_mul(q_conj(v[a]), q_conj(w[b])), q_mul(q_conj(w[a]), q_conj(v[b]))))
                Q[4 + a][4 + b] = q_mul(h, q_add(q_mul(q_conj(v[a]), v[b]), q_mul(q_conj(w[a]), w[b])))
        # Q in g: Sigx Q^T Sigx = -Q
        require(qm_eq(qm_mul(qm_mul(Sigx, qm_T(Q)), Sigx), qm_scale((-ONE, ZERO), Q)), "Q in g")
        require(qm_eq(qm_mul(Q, Q), Z8), "Q^2 = 0")
        R = qm_zero(8, 2)
        for a in range(4):
            R[a][0] = v[a]
            R[a][1] = w[a]
            R[4 + a][0] = q_mul((Fraction(-sgn), ZERO), q_conj(w[a]))
            R[4 + a][1] = q_mul((Fraction(sgn), ZERO), q_conj(v[a]))
        GQ = qm_mul(Gam, Q)
        QdG = qm_mul(qm_dag(Q), Gam)
        mRR = qm_scale(mh, qm_mul(R, qm_dag(R)))
        require(qm_eq(GQ, QdG) and qm_eq(GQ, mRR), "Gamma Q = Q^d Gamma = -RR^d/2")
        require(qm_eq(qm_mul(qm_mul(qm_dag(R), Gam), R), Z2), "R^d Gamma R = 0")
        # rho(Q) = (1/2) psi^d Q psi = (1/4) tpsi^d Q tpsi == q_op(v, w, sgn)
        rhoQ = qm_zero(16, 16)
        for a in range(8):
            for b in range(8):
                if not q_is_zero(Q[a][b]):
                    rhoQ = qm_add(rhoQ, qm_scale(q_mul((QUARTER, ZERO), Q[a][b]), qm_mul(tpsid[a], tpsi[b])))
        require(qm_eq(rhoQ, q_op(v, w, sgn)), "rho(Q) = q_op")
        checks += 5

    # 5. Two-site single-spin hopping identity (4 modes: ci1, tci2, cj1, tcj2; dim 16)
    ci1, tci2, cj1, tcj2 = [sparse_to_qm(d, 16) for d in sp4]
    tbi0 = qm_add(ci1, qm_dag(tci2))
    tbi1 = qm_sub(qm_dag(ci1), tci2)
    tbj0 = qm_add(cj1, qm_dag(tcj2))
    tbj1 = qm_sub(qm_dag(cj1), tcj2)
    hop_c = qm_add(
        qm_add(qm_mul(qm_dag(ci1), cj1), qm_mul(qm_dag(cj1), ci1)),
        qm_add(qm_mul(qm_dag(tci2), tcj2), qm_mul(qm_dag(tcj2), tci2)),
    )
    hop_bp = qm_scale((HALF, ZERO), qm_add(qm_mul(qm_dag(tbi0), qm_dag(tbj1)), qm_mul(qm_dag(tbj0), qm_dag(tbi1))))
    require(qm_eq(hop_c, qm_add(hop_bp, qm_dag(hop_bp))), "2-site hopping pure pairing")
    checks += 1

    # 6. Lemma 2.1 CAR checks on 2-site single-layer (4 modes: ciu, cid, cju, cjd; eps_i=+1, eps_j=-1)
    ciu, cid, cju, cjd = ci1, tci2, cj1, tcj2
    ciud, cidd, cjud, cjdd = qm_dag(ciu), qm_dag(cid), qm_dag(cju), qm_dag(cjd)
    Kij = qm_scale(
        (-ONE, ZERO),
        qm_add(
            qm_add(qm_mul(ciud, cju), qm_mul(cjud, ciu)),
            qm_add(qm_mul(cidd, cjd), qm_mul(cjdd, cid)),
        ),
    )
    pi_d = qm_mul(ciud, cidd)
    pj_d = qm_scale((-ONE, ZERO), qm_mul(cjud, cjdd))
    eta_p = qm_add(pi_d, pj_d)
    require(qm_eq(qm_mul(eta_p, Kij), qm_mul(Kij, eta_p)), "[eta+, Kij] = 0")
    vac = evec(0)
    require(
        qm_eq(qm_mul(Kij, qm_mul(ciud, qm_mul(pj_d, vac))), qm_scale((-ONE, ZERO), qm_mul(cjud, qm_mul(pi_d, vac)))),
        "Lemma 2.1 swap up",
    )
    require(
        qm_eq(qm_mul(Kij, qm_mul(cidd, qm_mul(pj_d, vac))), qm_scale((-ONE, ZERO), qm_mul(cjdd, qm_mul(pi_d, vac)))),
        "Lemma 2.1 swap down",
    )
    xi_d = qm_sub(qm_mul(ciud, cjdd), qm_mul(cidd, cjud))
    require(qm_eq(qm_mul(Kij, qm_mul(pi_d, vac)), qm_scale((-ONE, ZERO), qm_mul(xi_d, vac))), "Lemma 2.1 break i")
    require(qm_eq(qm_mul(Kij, qm_mul(pj_d, vac)), qm_mul(xi_d, vac)), "Lemma 2.1 break j")
    require(qm_eq(qm_mul(Kij, qm_mul(pi_d, qm_mul(pj_d, vac))), qm_zero(16, 1)), "Lemma 2.1 break dd=0")
    checks += 6

    return checks


def check_two_rung_sw_and_xxz():
    """Exact Fraction checks of Lemma 5.1 (2-rung h_e^eff) and 2-spin XXZ identities."""
    checks = 0
    # 8 modes: rung i = (0:c1u, 1:c1d, 2:c2u, 3:c2d), rung j = (4:c1u, 5:c1d, 6:c2u, 7:c2d)
    def apply_cd(vec, k):
        bit = 1 << k
        mask = bit - 1
        out = {}
        for s, val in vec.items():
            if not (s & bit):
                sgn = -1 if ((s & mask).bit_count() & 1) else 1
                ns = s | bit
                nv = out.get(ns, ZERO) + val * sgn
                if nv != 0:
                    out[ns] = nv
                elif ns in out:
                    del out[ns]
        return out

    def apply_c(vec, k):
        bit = 1 << k
        mask = bit - 1
        out = {}
        for s, val in vec.items():
            if s & bit:
                sgn = -1 if ((s & mask).bit_count() & 1) else 1
                ns = s ^ bit
                nv = out.get(ns, ZERO) + val * sgn
                if nv != 0:
                    out[ns] = nv
                elif ns in out:
                    del out[ns]
        return out

    def v_add(a, b, sc=ONE):
        out = dict(a)
        for s, val in b.items():
            nv = out.get(s, ZERO) + sc * val
            if nv != 0:
                out[s] = nv
            elif s in out:
                del out[s]
        return out

    def v_dot(a, b):
        return sum((val * b[s] for s, val in a.items() if s in b), ZERO)

    def apply_phid(vec, off):
        # Phi^d = c2d^d c1u^d - c2u^d c1d^d
        t1 = apply_cd(apply_cd(vec, off + 0), off + 3)
        t2 = apply_cd(apply_cd(vec, off + 1), off + 2)
        return v_add(t1, t2, -ONE)

    def apply_Te(vec):
        out = {}
        for f in range(4):
            out = v_add(out, apply_cd(apply_c(vec, 4 + f), f), -ONE)
            out = v_add(out, apply_cd(apply_c(vec, f), 4 + f), -ONE)
        return out

    # Unnormalized basis states (avoid sqrt(2)): |00> (norm^2=1), sqrt(2)|s0> (2), sqrt(2)|0s> (2), 2|ss> (4)
    v00 = {0: ONE}
    vs0 = apply_phid(v00, 0)
    v0s = apply_phid(v00, 4)
    vss = apply_phid(vs0, 4)
    require(v_dot(vs0, vs0) == 2 and v_dot(v0s, v0s) == 2 and v_dot(vss, vss) == 4, "2-rung norms")
    # Apply T_e and verify every resulting state has odd n_i and odd n_j (so S1.S2 = 0 on both rungs!)
    # and compute D_e^{-1} T_e |a>
    def apply_Dinv_Te(vec):
        tv = apply_Te(vec)
        out = {}
        for s, val in tv.items():
            ni = (s & 15).bit_count()
            nj = (s >> 4).bit_count()
            require(ni in (1, 3) and nj in (1, 3), f"Intermediate occupation ({ni},{nj}) odd")
            de = Fraction(3 * (ni + nj), 8)
            out[s] = val / de
        return tv, out

    vs = [v00, vs0, v0s, vss]
    tvs = [apply_Dinv_Te(v) for v in vs]
    # Check P_{0,e} T_e P_{0,e} = 0 and compute -<a| T_e D_e^{-1} T_e |b>
    # Normalized matrix elements (note (1,2) has sqrt(2)*sqrt(2) = 2 in denom; cross-sector elements are 0!)
    norm2 = [1, 2, 2, 4]
    want = [
        [ZERO, ZERO, ZERO, ZERO],
        [ZERO, Fraction(-8, 3), Fraction(-8, 3), ZERO],
        [ZERO, Fraction(-8, 3), Fraction(-8, 3), ZERO],
        [ZERO, ZERO, ZERO, Fraction(-4, 3)],
    ]
    for a in range(4):
        for b in range(4):
            require(v_dot(vs[a], tvs[b][0]) == 0, f"P0 Te P0 [{a},{b}] = 0")
            raw = -v_dot(tvs[a][0], tvs[b][1])
            if norm2[a] != norm2[b]:
                require(raw == 0, f"h_eff cross [{a},{b}] = 0")
            else:
                require(raw / norm2[a] == want[a][b], f"h_eff [{a},{b}] = {raw/norm2[a]}")
    checks += 17

    # Check formula -(8/3)(b_i^d b_j + b_j^d b_i) + 4 n_i n_j - (8/3)(n_i + n_j) and XXZ constant
    for ni in (0, 1):
        for nj in (0, 1):
            idx = 2 * nj + ni  # 00->0, 10->1, 01->2, 11->3
            diag = Fraction(4) * ni * nj - Fraction(8, 3) * (ni + nj)
            require(diag == want[idx][idx], f"h_eff diag ({ni},{nj})")
            # Per-edge check of H_eff + t_tilde * sum n_i = 2 t_tilde H_XXZ - (3/4) t_tilde L^2
            # (with 2L^2 edges, -3/4 L^2 = -3/8 per edge, and -3 sum n_i = -3/4 (n_i+n_j) per edge)
            szi, szj = Fraction(ni) - HALF, Fraction(nj) - HALF
            lhs = Fraction(3, 2) * ni * nj - Fraction(3, 4) * (ni + nj)
            rhs = Fraction(3, 2) * szi * szj - Fraction(3, 8)
            require(lhs == rhs, f"XXZ edge diag ({ni},{nj})")
    require(Fraction(3, 8) * 2 == Fraction(3, 4), "XXZ constant 3/4")
    require(Fraction(8, 3) * HALF == Fraction(4, 3), "mu_0 shift 4/3")
    require(2 * Fraction(7, 2) + 1 == 8, "Lipschitz constant 8")
    require(8 * Fraction(8, 3) * 2 == Fraction(128, 3), "128/3 constant")
    checks += 12

    # 2-spin exact checks (dim 4): m_1 double commutator, [h^FM, s_i^+ + s_j^+], and k_{xy} rotation
    def qm_kron(a, b):
        ra, ca, rb, cb = len(a), len(a[0]), len(b), len(b[0])
        out = qm_zero(ra * rb, ca * cb)
        for i in range(ra):
            for j in range(ca):
                for p in range(rb):
                    for q in range(cb):
                        out[i * rb + p][j * cb + q] = q_mul(a[i][j], b[p][q])
        return out

    I2 = qm_eye(2)
    px = [[(ZERO, ZERO), (ONE, ZERO)], [(ONE, ZERO), (ZERO, ZERO)]]
    py = [[(ZERO, ZERO), (ZERO, -ONE)], [(ZERO, ONE), (ZERO, ZERO)]]
    pz = [[(ONE, ZERO), (ZERO, ZERO)], [(ZERO, ZERO), (-ONE, ZERO)]]
    ey = [[(ZERO, ZERO), (ONE, ZERO)], [(-ONE, ZERO), (ZERO, ZERO)]]  # i * sigma^y
    sp = [[(ZERO, ZERO), (ONE, ZERO)], [(ZERO, ZERO), (ZERO, ZERO)]]
    sm = [[(ZERO, ZERO), (ZERO, ZERO)], [(ONE, ZERO), (ZERO, ZERO)]]
    require(qm_eq(ey, qm_scale((ZERO, ONE), py)), "eta^y = i sigma^y")
    require(qm_eq(qm_mul(qm_mul(ey, px), qm_T(ey)), qm_scale((-ONE, ZERO), px)), "ey px ey^T = -px")
    require(qm_eq(qm_mul(qm_mul(ey, py), qm_T(ey)), py), "ey py ey^T = +py")
    require(qm_eq(qm_mul(qm_mul(ey, pz), qm_T(ey)), qm_scale((-ONE, ZERO), pz)), "ey pz ey^T = -pz")
    require(qm_eq(qm_kron(ey, ey), qm_scale((-ONE, ZERO), qm_kron(py, py))), "ey x ey = -py x py")
    checks += 5

    def comm(a, b):
        return qm_sub(qm_mul(a, b), qm_mul(b, a))

    sx1, sx2 = qm_scale((HALF, ZERO), qm_kron(px, I2)), qm_scale((HALF, ZERO), qm_kron(I2, px))
    sy1, sy2 = qm_scale((HALF, ZERO), qm_kron(py, I2)), qm_scale((HALF, ZERO), qm_kron(I2, py))
    sz1, sz2 = qm_scale((HALF, ZERO), qm_kron(pz, I2)), qm_scale((HALF, ZERO), qm_kron(I2, pz))
    sp1, sp2 = qm_kron(sp, I2), qm_kron(I2, sp)
    sm1, sm2 = qm_kron(sm, I2), qm_kron(I2, sm)
    for delta in (ZERO, Fraction(3, 4), ONE, Fraction(5, 3)):
        dc = (delta, ZERO)
        h_afm = qm_add(qm_add(qm_mul(sx1, sx2), qm_mul(sy1, sy2)), qm_scale(dc, qm_mul(sz1, sz2)))
        dc11 = comm(sx1, comm(h_afm, sx1))
        w11 = qm_sub(qm_scale((-ONE, ZERO), qm_mul(sy1, sy2)), qm_scale(dc, qm_mul(sz1, sz2)))
        require(qm_eq(dc11, w11), f"m1 dc11 delta={delta}")
        dc12 = comm(sx1, comm(h_afm, sx2))
        w12 = qm_add(qm_scale(dc, qm_mul(sy1, sy2)), qm_mul(sz1, sz2))
        require(qm_eq(dc12, w12), f"m1 dc12 delta={delta}")
        h_fm = qm_add(
            qm_scale((-HALF, ZERO), qm_add(qm_mul(sp1, sm2), qm_mul(sm1, sp2))),
            qm_scale(dc, qm_mul(sz1, sz2)),
        )
        lhs_c = comm(h_fm, qm_add(sp1, sp2))
        rhs_c = qm_scale((ONE + delta, ZERO), qm_add(qm_mul(sp1, sz2), qm_mul(sz1, sp2)))
        require(qm_eq(lhs_c, rhs_c), f"[h_FM, S+] delta={delta}")
        # Check sublattice-B rotation by ey after (x,y,z)->(z,y,-x) gives k_xy
        h_rot = qm_add(qm_add(qm_scale(dc, qm_mul(sx1, sx2)), qm_mul(sy1, sy2)), qm_mul(sz1, sz2))
        U_B = qm_kron(I2, ey)
        mh_rot = qm_scale((-ONE, ZERO), qm_mul(qm_mul(U_B, h_rot), qm_T(U_B)))
        k_xy = qm_scale(
            (QUARTER, ZERO),
            qm_add(
                qm_add(qm_scale(dc, qm_kron(px, px)), qm_kron(ey, ey)),
                qm_kron(pz, pz),
            ),
        )
        require(qm_eq(mh_rot, k_xy), f"k_xy rotation delta={delta}")
        checks += 4
    return checks


def exact_ldlt_is_pd(mat):
    """Exact Fraction LDL^T factorization of a real symmetric matrix; returns pivots if strictly PD."""
    n = len(mat)
    for i in range(n):
        require(len(mat[i]) == n, "LDL^T matrix not square")
        for j in range(i + 1, n):
            require(mat[i][j] == mat[j][i], "LDL^T matrix not symmetric")
    L = [[ONE if i == j else ZERO for j in range(n)] for i in range(n)]
    d = [ZERO] * n
    for j in range(n):
        s = mat[j][j]
        for k in range(j):
            s -= L[j][k] * L[j][k] * d[k]
        if s <= 0:
            return None
        d[j] = s
        for i in range(j + 1, n):
            t = mat[i][j]
            for k in range(j):
                t -= L[i][k] * L[j][k] * d[k]
            L[i][j] = t / s
    # Verify exact reconstruction L diag(d) L^T == mat
    for i in range(n):
        for j in range(i, n):
            acc = ZERO
            for k in range(min(i, j) + 1):
                acc += L[i][k] * d[k] * L[j][k]
            require(acc == mat[i][j], f"LDL^T reconstruction mismatch at ({i},{j})")
    return d


def no_dup_pairs(pairs):
    d = {}
    for k, v in pairs:
        require(k not in d, f"Duplicate JSON key: {k}")
        d[k] = v
    return d


def reject_const(val):
    fail(f"Invalid JSON constant: {val}")


def reject_float(val):
    fail(f"Unexpected JSON float: {val}")


def apply_perm(s, perm):
    out = 0
    for i, j in enumerate(perm):
        if (s >> i) & 1:
            out |= 1 << j
    return out


def build_2x2_orbits():
    rx = [1, 0, 3, 2, 6, 7, 4, 5, 9, 8, 11, 10]
    ry = [2, 3, 0, 1, 5, 4, 7, 6, 10, 11, 8, 9]
    rd = [0, 2, 1, 3, 8, 9, 10, 11, 4, 5, 6, 7]
    states = [s for s in range(1 << 12) if (s.bit_count() & 1) == 0]
    seen = set()
    orbs = []
    for s in states:
        if s in seen:
            continue
        orb = {s}
        stack = [s]
        while stack:
            u = stack.pop()
            for p in (rx, ry, rd):
                v = apply_perm(u, p)
                if v not in orb:
                    orb.add(v)
                    stack.append(v)
        ol = sorted(orb)
        orbs.append(ol)
        seen.update(ol)
    require(len(states) == 2048 and len(seen) == 2048 and len(orbs) == 298, "2x2 orbit partition")
    return states, orbs


def check_var_cert(cert_path):
    """Certify Theorem 3(2) in 100% exact integer and Fraction arithmetic."""
    raw = cert_path.read_bytes()
    require(b"\r" not in raw, "CR byte in var_cert.json")
    sha = hashlib.sha256(raw).hexdigest()
    data = json.loads(
        raw.decode("utf-8"),
        object_pairs_hook=no_dup_pairs,
        parse_constant=reject_const,
        parse_float=reject_float,
    )
    require(set(data.keys()) == {"xxz_3_4", "heis_1"}, "Unexpected keys in var_cert.json")

    states, orbs = build_2x2_orbits()
    faces = [(0, 2, 4, 5), (1, 3, 6, 7), (0, 1, 8, 9), (2, 3, 10, 11)]
    int_bonds = [(0, 1), (0, 2), (1, 3), (2, 3)]
    swap_idx = [0, 2, 1, 3]

    def swap_conj(M):
        return [[M[swap_idx[i]][swap_idx[j]] for j in range(4)] for i in range(4)]

    def is_sym(M):
        return all(M[i][j] == M[j][i] for i in range(4) for j in range(4))

    def is_skew(M):
        return all(M[i][j] == -M[j][i] for i in range(4) for j in range(4))

    # Basis matrices (integer 4x4) in |b1 b2> = 00, 01, 10, 11 (index 2*b1 + b2)
    def ikron2(a, b):
        return [[a[i >> 1][j >> 1] * b[i & 1][j & 1] for j in range(4)] for i in range(4)]

    sx = [[0, 1], [1, 0]]
    ey = [[0, 1], [-1, 0]]
    sz = [[1, 0], [0, -1]]
    p0 = [[1, 0], [0, 0]]
    p1 = [[0, 0], [0, 1]]
    Bx = [ikron2(sx, p0), ikron2(sx, p1), ikron2(p0, sx), ikron2(p1, sx)]
    By = [ikron2(ey, p0), ikron2(ey, p1), ikron2(p0, ey), ikron2(p1, ey)]
    E03 = [[0, 0, 0, 1], [0, 0, 0, 0], [0, 0, 0, 0], [1, 0, 0, 0]]
    E12 = [[0, 0, 0, 0], [0, 0, 1, 0], [0, 1, 0, 0], [0, 0, 0, 0]]
    Bz = [
        [[1 if (i == j == k) else 0 for j in range(4)] for i in range(4)]
        for k in range(4)
    ] + [E03, E12]
    Bd = [
        [[0, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 0]],
        [[0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 1]],
        E03,
        E12,
    ]

    def lin_int(coeffs, basis):
        out = [[0] * 4 for _ in range(4)]
        for c, B in zip(coeffs, basis):
            for i in range(4):
                for j in range(4):
                    out[i][j] += c * B[i][j]
        return out

    targets = {
        "xxz_3_4": ([3, 4, 4], 4, Fraction(-6258, 10000)),
        "heis_1": ([1, 1, 1], 1, Fraction(-6621, 10000)),
    }
    results = {}
    for key in ("xxz_3_4", "heis_1"):
        rec = data[key]
        want_gn, want_gd, target = targets[key]
        require(
            set(rec.keys()) == {"g_num", "g_den", "param_scale", "params", "lam_bb_num", "lam_bb_den", "orbit_coeffs"},
            f"Bad keys in {key}",
        )
        require(rec["g_num"] == want_gn and rec["g_den"] == want_gd, f"Bad g in {key}")
        ps = rec["param_scale"]
        params = rec["params"]
        lnum, lden = rec["lam_bb_num"], rec["lam_bb_den"]
        oc = rec["orbit_coeffs"]
        require(type(ps) is int and ps > 0 and type(lnum) is int and type(lden) is int and lden > 0, f"Bad scales in {key}")
        require(isinstance(params, list) and len(params) == 18 and all(type(v) is int for v in params), f"Bad params in {key}")
        require(isinstance(oc, list) and len(oc) == 298 and all(type(v) is int for v in oc), f"Bad orbit_coeffs in {key}")

        gxn, gyn, gzn = want_gn
        gd = want_gd
        # Integer-scaled 4x4 matrices: A_true = A_int / ps, D_true = D_int / ps
        A1x = lin_int(params[0:4], Bx)
        A1y = lin_int(params[4:8], By)
        A1z = lin_int(params[8:14], Bz)
        D = lin_int(params[14:18], Bd)
        A2x, A2y, A2z = swap_conj(A1x), swap_conj(A1y), swap_conj(A1z)
        require(is_sym(A1x) and is_sym(A2x), f"{key}: Ax symmetric")
        require(is_skew(A1y) and is_skew(A2y), f"{key}: Ay skew-symmetric")
        require(is_sym(A1z) and is_sym(A2z), f"{key}: Az symmetric")
        require(is_sym(D) and swap_conj(D) == D, f"{key}: D symmetric and SWAP-invariant")

        # 1. Exact Fraction 16x16 matrix M = lam_bb * I_16 - K_BB
        lam_bb = Fraction(lnum, lden)
        gx, gy, gz = Fraction(gxn, gd), Fraction(gyn, gd), Fraction(gzn, gd)
        ps2 = ps * ps
        M = [[ZERO] * 16 for _ in range(16)]
        for i1 in range(4):
            for i2 in range(4):
                r = 4 * i1 + i2
                for j1 in range(4):
                    for j2 in range(4):
                        c = 4 * j1 + j2
                        kbb = (
                            gx * Fraction(A1x[i1][j1] * A1x[i2][j2] + A2x[i1][j1] * A2x[i2][j2], 4 * ps2)
                            + gy * Fraction(A1y[i1][j1] * A1y[i2][j2] + A2y[i1][j1] * A2y[i2][j2], 4 * ps2)
                            + gz * Fraction(A1z[i1][j1] * A1z[i2][j2] + A2z[i1][j1] * A2z[i2][j2], 4 * ps2)
                        )
                        if i2 == j2:
                            kbb -= Fraction(D[i1][j1], ps)
                        if i1 == j1:
                            kbb -= Fraction(D[i2][j2], ps)
                        M[r][c] = (lam_bb if r == c else ZERO) - kbb
        pivots = exact_ldlt_is_pd(M)
        require(pivots is not None and len(pivots) == 16 and all(p > 0 for p in pivots), f"{key}: lam_bb I - K_BB not PD")
        min_piv = min(pivots)

        # 2. Exact integer Rayleigh quotient directly on the full 4096-dim 12-qubit space
        #    (psi is supported on the 2048 even-parity states; verify K_graft keeps parity even!).
        #    Multiply K_graft by W = 4 * gd * ps so every matrix entry is an exact integer!
        psi = [0] * 4096
        for a, orb in enumerate(orbs):
            ca = oc[a]
            for s in orb:
                psi[s] = ca
        denom_psi = sum(v * v for v in psi)
        require(denom_psi > 0, f"{key}: nonzero trial vector")

        W = 4 * gd * ps
        # Precompute nonzero entries of 4x4 bath matrices
        def nz4(mat):
            return [[(r, mat[r][c]) for r in range(4) if mat[r][c] != 0] for c in range(4)]

        nz_A1x, nz_A1y, nz_A1z = nz4(A1x), nz4(A1y), nz4(A1z)
        nz_A2x, nz_A2y, nz_A2z = nz4(A2x), nz4(A2y), nz4(A2z)
        nz_D = nz4(D)

        num_int = 0
        for s in states:
            ps_val = psi[s]
            if ps_val == 0:
                continue
            acc = 0
            # Internal bonds: W * (1/4) * (g_x sx sx + g_y ey ey + g_z sz sz)
            for (i, j) in int_bonds:
                bi = (s >> i) & 1
                bj = (s >> j) & 1
                same = (bi == bj)
                acc += (gzn * ps if same else -gzn * ps) * ps_val
                fv = (gxn + (gyn if same else -gyn)) * ps
                if fv:
                    sn = s ^ (1 << i) ^ (1 << j)
                    require((sn.bit_count() & 1) == 0, "parity check int")
                    acc += fv * psi[sn]
            # Four faces
            for (p_1, p_2, b_1, b_2) in faces:
                bi = (((s >> b_1) & 1) << 1) | ((s >> b_2) & 1)
                sc = s & ~(1 << b_1) & ~(1 << b_2)
                for (pp, nx, ny, nz) in ((p_1, nz_A1x, nz_A1y, nz_A1z), (p_2, nz_A2x, nz_A2y, nz_A2z)):
                    pi = (s >> pp) & 1
                    s_flip = sc ^ (1 << pp)
                    # sx: flips pp with +1
                    for bj, mv in nx[bi]:
                        sn = s_flip | (((bj >> 1) & 1) << b_1) | ((bj & 1) << b_2)
                        require((sn.bit_count() & 1) == 0, "parity check x")
                        acc += gxn * mv * psi[sn]
                    # ey = [[0,1],[-1,0]]: |0> -> -|1>, |1> -> +|0>
                    ey_sgn = -1 if pi == 0 else 1
                    for bj, mv in ny[bi]:
                        sn = s_flip | (((bj >> 1) & 1) << b_1) | ((bj & 1) << b_2)
                        require((sn.bit_count() & 1) == 0, "parity check y")
                        acc += gyn * ey_sgn * mv * psi[sn]
                    # sz: |0> -> +|0>, |1> -> -|1>
                    sz_sgn = 1 if pi == 0 else -1
                    for bj, mv in nz[bi]:
                        sn = sc | (((bj >> 1) & 1) << b_1) | ((bj & 1) << b_2)
                        require((sn.bit_count() & 1) == 0, "parity check z")
                        acc += gzn * sz_sgn * mv * psi[sn]
                # -D on (b_1, b_2): scaled by -4 * gd
                for bj, dv in nz_D[bi]:
                    sn = sc | (((bj >> 1) & 1) << b_1) | ((bj & 1) << b_2)
                    require((sn.bit_count() & 1) == 0, "parity check D")
                    acc -= 4 * gd * dv * psi[sn]
            num_int += ps_val * acc

        rq = Fraction(num_int, W * denom_psi)
        bound = -(rq - 2 * lam_bb) / 4
        require(bound <= target, f"{key}: bound {bound} > target {target}")
        # Exact decimal upper bound rounded toward +inf at 10^-8 (pure integer arithmetic)
        scale8 = 10**8
        # ceil(bound * 10^8) = -((-num * 10^8) // den)
        ub8 = -((-bound.numerator * scale8) // bound.denominator)
        # Also floor(min_piv * 10^12)
        mp12 = (min_piv.numerator * 10**12) // min_piv.denominator
        results[key] = (bound, ub8, target, lam_bb, mp12, denom_psi)
    return sha, len(raw), results


def fmt_scaled_int(val, digits):
    neg = val < 0
    av = -val if neg else val
    base = 10**digits
    q, r = divmod(av, base)
    return f"{'-' if neg else ''}{q}.{r:0{digits}d}"


def main():
    if len(sys.argv) != 1:
        sys.stderr.write("Usage: verify.py (accepts no arguments)\n")
        sys.exit(2)

    here = Path(__file__).resolve().parent
    cert_path = here / "var_cert.json"
    require(cert_path.is_file(), "Missing var_cert.json")

    c12 = check_theorem1_and_theorem2()
    print(f"[1] Theorem 1 & Theorem 2 exact Q(i) checks: {c12} passed")

    c4 = check_two_rung_sw_and_xxz()
    print(f"[2] Theorem 3/4 two-rung SW & two-spin XXZ exact checks: {c4} passed")

    sha, nbytes, res = check_var_cert(cert_path)
    print(f"[3] var_cert.json: {nbytes} bytes, sha256={sha}")
    for key in ("xxz_3_4", "heis_1"):
        bound, ub8, target, lam_bb, mp12, dpsi = res[key]
        print(
            f"    {key}: 16/16 LDL^T pivots > 0 (min_pivot >= {fmt_scaled_int(mp12, 12)}), "
            f"lam_bb={lam_bb}, ||psi||^2={dpsi}, "
            f"e_* <= {fmt_scaled_int(ub8, 8)} <= {target} "
            f"(exact margin = {target - bound})"
        )
    print("VERIFIED")


if __name__ == "__main__":
    main()
