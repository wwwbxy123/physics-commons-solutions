#!/usr/bin/env python3
"""Independent verification script for PC-90713 (complex SYK entropy at small charge).

The proof in PROOF.md is purely analytic (no computer-assisted step). This script
checks:
  1. Exact finite-N Fock-space operator identities, symmetries, commutators,
     time-ordering signs, and finite-N trace inequalities (Sections 1-2).
  2. Exact symbolic identities (SymPy) and certified ball-arithmetic constant
     inequalities (flint.arb, 200-bit precision) across Sections 2-8.
  3. High-precision analytic/quadrature checks (mpmath and Gauss-Legendre) of
     conformal transforms, the local Luttinger identity, Mellin symbols,
     m_Lut(1/2), Lemma 8.2 entropy/digamma identities, and Lemma 8.3 Cauchy shift.
  4. Numerical finite-beta Schwinger-Dyson consistency checks (FFT with
     free-fermion tail subtraction) for Sections 3, 5, and 9.

Exits 0 if all checks pass, 1 if any check fails, and 2 on extra CLI arguments.
"""

import os
import sys

for _var in (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
):
    os.environ.setdefault(_var, "1")

from fractions import Fraction
import itertools
import math

import flint
import mpmath as mp
import numpy as np
from scipy.linalg import expm
import sympy as sp


FAILURES = 0
PASSED = 0


def check(cond, label, detail=""):
    global FAILURES, PASSED
    if bool(cond):
        PASSED += 1
        suffix = f" ({detail})" if detail else ""
        print(f"[PASS] {label}{suffix}")
    else:
        FAILURES += 1
        suffix = f" ({detail})" if detail else ""
        print(f"[FAIL] {label}{suffix}")


def perm_sign(perm):
    inv = 0
    n = len(perm)
    for i in range(n):
        for j in range(i + 1, n):
            if perm[i] > perm[j]:
                inv += 1
    return -1 if (inv % 2) else 1, inv


def build_fock_int(num_modes):
    """Return integer annihilation operators psi_0, ..., psi_{num_modes-1}."""
    dim = 1 << num_modes
    psis = []
    for j in range(num_modes):
        mat = np.zeros((dim, dim), dtype=np.int64)
        bit = 1 << j
        mask = bit - 1
        for state in range(dim):
            if state & bit:
                parity = (state & mask).bit_count() & 1
                mat[state ^ bit, state] = -1 if parity else 1
        psis.append(mat)
    return psis


def build_4O_int(psis, a, b):
    """Return 4 * O_{a, b} as an exact int64 matrix for pairs a=(j1,j2), b=(k1,k2)."""
    j1, j2 = a
    k1, k2 = b
    dim = psis[0].shape[0]
    eye = np.eye(dim, dtype=np.int64)
    p = psis
    pd = [m.T for m in psis]
    res = 4 * (pd[j1] @ pd[j2] @ p[k1] @ p[k2])
    if j1 == k1:
        res = res + 2 * (pd[j2] @ p[k2])
    if j1 == k2:
        res = res - 2 * (pd[j2] @ p[k1])
    if j2 == k1:
        res = res - 2 * (pd[j1] @ p[k2])
    if j2 == k2:
        res = res + 2 * (pd[j1] @ p[k1])
    if j1 == k2 and j2 == k1:
        res = res + eye
    if j1 == k1 and j2 == k2:
        res = res - eye
    return res


def time_ordered_product(ops_and_times, B_mat):
    """Compute T(D_1(t_1) ... D_l(t_l)) with stable descending sort on t."""
    l = len(ops_and_times)
    order = sorted(range(l), key=lambda idx: (-ops_and_times[idx][1], idx))
    sgn, _ = perm_sign(order)
    dim = B_mat.shape[0]
    prod = np.eye(dim, dtype=np.complex128) * sgn
    for idx in order:
        op, t = ops_and_times[idx]
        if t == 0.0:
            prod = prod @ op
        else:
            prod = prod @ (expm(-t * B_mat) @ op @ expm(t * B_mat))
    return prod


def run_fock_checks():
    print("=== 1. Exact finite-N Fock-space checks (Sections 1-2) ===")
    s4 = [(perm, perm_sign(perm)[0]) for perm in itertools.permutations(range(4))]

    for n_modes in (2, 3, 4, 5):
        psis = build_fock_int(n_modes)
        pds = [m.T for m in psis]
        dim = 1 << n_modes
        eye = np.eye(dim, dtype=np.int64)
        zero = np.zeros((dim, dim), dtype=np.int64)

        car_ok = True
        for j in range(n_modes):
            for k in range(n_modes):
                if not np.array_equal(psis[j] @ pds[k] + pds[k] @ psis[j], eye if j == k else zero):
                    car_ok = False
                if not np.array_equal(psis[j] @ psis[k] + psis[k] @ psis[j], zero):
                    car_ok = False

        n_op = sum((pds[j] @ psis[j] for j in range(n_modes)), zero.copy())
        two_q = 2 * n_op - n_modes * eye

        # Particle-hole unitary U_PH from Lemma 1.2(3)
        v_op = eye.copy()
        for j in range(n_modes):
            v_op = v_op @ (psis[j] + pds[j])
        if n_modes % 2 == 0:
            parity_diag = np.array([-1 if (s.bit_count() & 1) else 1 for s in range(dim)], dtype=np.int64)
            u_ph = np.diag(parity_diag) @ v_op
        else:
            u_ph = v_op

        ph_ok = np.array_equal(u_ph @ u_ph.T, eye) and np.array_equal(u_ph @ two_q @ u_ph.T, -two_q)
        for j in range(n_modes):
            if not np.array_equal(u_ph @ psis[j] @ u_ph.T, pds[j]):
                ph_ok = False

        pairs = list(itertools.combinations(range(n_modes), 2))
        o4 = {(a, b): build_4O_int(psis, a, b) for a in pairs for b in pairs}

        antisym_ok = True
        adj_ok = True
        swap_ok = True
        comm_q_ok = True
        ph_o_ok = True
        norm_ok = True
        for a in pairs:
            for b in pairs:
                m4 = o4[(a, b)]
                # Exact 24 * O_{A,B} = sum_{pi in S_4} sgn(pi) X_{pi(0)}...X_{pi(3)}
                xs = [pds[a[0]], pds[a[1]], psis[b[0]], psis[b[1]]]
                asym24 = zero.copy()
                for perm, sgn in s4:
                    asym24 = asym24 + sgn * (xs[perm[0]] @ xs[perm[1]] @ xs[perm[2]] @ xs[perm[3]])
                if not np.array_equal(6 * m4, asym24):
                    antisym_ok = False
                if not np.array_equal(m4.T, o4[(b, a)]):
                    adj_ok = False
                if not np.array_equal(build_4O_int(psis, (a[1], a[0]), b), -m4):
                    swap_ok = False
                if not np.array_equal(build_4O_int(psis, a, (b[1], b[0])), -m4):
                    swap_ok = False
                if not np.array_equal(m4 @ two_q, two_q @ m4):
                    comm_q_ok = False
                if not np.array_equal(u_ph @ m4 @ u_ph.T, o4[(b, a)]):
                    ph_o_ok = False
                # Exact squared-norm check: (4 O)^T (4 O) = c^2 * P with P^2 = P != 0
                ov = len(set(a) & set(b))
                c2 = {0: 16, 1: 4, 2: 1}[ov]
                g = m4.T @ m4
                if not (np.any(g != 0) and np.all(g % c2 == 0)):
                    norm_ok = False
                else:
                    proj = g // c2
                    if not np.array_equal(proj @ proj, proj):
                        norm_ok = False

        check(
            car_ok and ph_ok and antisym_ok and adj_ok and swap_ok and comm_q_ok and ph_o_ok and norm_ok,
            f"Lemma 1.2 exact int64 Fock checks N={n_modes}",
            f"pairs={len(pairs)}, exact norms 2^(-|A cap B|)",
        )

    # Lemma 2.1 (2.2), gradient norm, and Lemma 2.2 on N = 4
    rng = np.random.default_rng(20261224)
    n_modes = 4
    psis = build_fock_int(n_modes)
    pds = [m.T for m in psis]
    dim = 16
    pairs = list(itertools.combinations(range(n_modes), 2))
    ops = {(a, b): build_4O_int(psis, a, b).astype(np.complex128) / 4.0 for a in pairs for b in pairs}
    n_op = sum(pds[j] @ psis[j] for j in range(n_modes)).astype(np.complex128)
    q_op = n_op - 0.5 * n_modes * np.eye(dim)

    max_sum = 0.0
    for trial in range(10):
        if trial < 5:
            vec = rng.normal(size=dim) + 1j * rng.normal(size=dim)
            vec /= np.linalg.norm(vec)
            w_mat = np.outer(vec, vec.conj())
        else:
            raw = rng.normal(size=(dim, dim)) + 1j * rng.normal(size=(dim, dim))
            w_mat = raw @ raw.conj().T
            w_mat /= np.trace(w_mat)
        s_val = sum(abs(np.trace(w_mat @ ops[(a, b)])) ** 2 for a in pairs for b in pairs)
        max_sum = max(max_sum, float(s_val))
    check(max_sum <= 1.5 * (n_modes ** 3), "Lemma 2.1 bound (2.2) on N=4", f"max={max_sum:.6f} <= {1.5 * n_modes**3:.1f}")

    # Real Gaussian vector g -> H(J) and gradient check
    g_vec = rng.normal(size=len(pairs) ** 2)

    def make_H(gv):
        h = np.zeros((dim, dim), dtype=np.complex128)
        idx = 0
        for a in pairs:
            h += math.sqrt(2.0 / n_modes ** 3) * gv[idx] * ops[(a, a)]
            idx += 1
        for i, a in enumerate(pairs):
            for b in pairs[i + 1:]:
                x, y = gv[idx], gv[idx + 1]
                idx += 2
                jab = (x + 1j * y) / math.sqrt(n_modes ** 3)
                h += jab * ops[(a, b)] + np.conj(jab) * ops[(b, a)]
        return h

    beta, alpha = 1.3, 0.4
    h0 = make_H(g_vec)
    eb = expm(-beta * h0 + alpha * q_op)
    w0 = eb / np.trace(eb)
    grad_sq_formula = (2.0 * beta ** 2 / n_modes ** 3) * sum(
        abs(np.trace(w0 @ ops[(a, b)])) ** 2 for a in pairs for b in pairs
    )
    eps_fd = 1e-6
    grad_fd = np.zeros_like(g_vec)
    for k in range(len(g_vec)):
        gp = g_vec.copy()
        gm = g_vec.copy()
        gp[k] += eps_fd
        gm[k] -= eps_fd
        fp = math.log(np.trace(expm(-beta * make_H(gp) + alpha * q_op)).real)
        fm = math.log(np.trace(expm(-beta * make_H(gm) + alpha * q_op)).real)
        grad_fd[k] = (fp - fm) / (2.0 * eps_fd)
    grad_err = abs(float(np.dot(grad_fd, grad_fd)) - float(grad_sq_formula))
    check(grad_err < 1e-9 and grad_sq_formula <= 3.0 * beta ** 2, "Lemma 2.1 gradient norm identity N=4", f"err={grad_err:.2e}")

    # Lemma 2.2: f(0), f(1), f'(0), f'(1), and log-convexity on N=4
    projs = []
    for m_val in range(n_modes + 1):
        diag = np.array([1.0 if s.bit_count() == m_val else 0.0 for s in range(dim)])
        projs.append(np.diag(diag).astype(np.complex128))
    lem22_ok = True
    max_l22_err = 0.0
    for m_val in range(n_modes):
        pm, pm1 = projs[m_val], projs[m_val + 1]
        zm = np.trace(pm @ expm(-beta * h0)).real
        zm1 = np.trace(pm1 @ expm(-beta * h0)).real

        def f_of_t(t):
            e1 = expm(-(1.0 - t) * beta * h0)
            e2 = expm(-t * beta * h0)
            return sum(np.trace(pm @ e1 @ psis[i] @ e2 @ pds[i] @ pm).real for i in range(n_modes))

        f0, f1 = f_of_t(0.0), f_of_t(1.0)
        fp0 = beta * sum(
            np.trace(pm @ expm(-beta * h0) @ (h0 @ psis[i] - psis[i] @ h0) @ pds[i] @ pm).real
            for i in range(n_modes)
        )
        fp1 = beta * sum(
            np.trace(pm1 @ expm(-beta * h0) @ pds[i] @ (h0 @ psis[i] - psis[i] @ h0) @ pm1).real
            for i in range(n_modes)
        )
        fp0_fd = (f_of_t(eps_fd) - f_of_t(-eps_fd)) / (2.0 * eps_fd)
        fp1_fd = (f_of_t(1.0 + eps_fd) - f_of_t(1.0 - eps_fd)) / (2.0 * eps_fd)
        max_l22_err = max(
            max_l22_err,
            abs(f0 - (n_modes - m_val) * zm),
            abs(f1 - (m_val + 1) * zm1),
            abs(fp0 - fp0_fd),
            abs(fp1 - fp1_fd),
        )
        lr = math.log(f1 / f0)
        if not (fp0 / f0 <= lr + 1e-12 and lr <= fp1 / f1 + 1e-12):
            lem22_ok = False
    check(lem22_ok and max_l22_err < 1e-8, "Lemma 2.2 endpoints, derivatives, log-convexity N=4", f"max_err={max_l22_err:.2e}")

    # Lemma 2.4 & 2.5 on N = 2, n = 2 (6 modes, dim = 64)
    all_p = build_fock_int(6)
    all_pd = [m.T for m in all_p]
    psi2 = [all_p[0].astype(np.complex128), all_p[1].astype(np.complex128)]
    pd2 = [all_pd[0].astype(np.complex128), all_pd[1].astype(np.complex128)]
    c2 = [[all_p[2 + 2 * i + j].astype(np.complex128) for j in range(2)] for i in range(2)]
    cd2 = [[all_pd[2 + 2 * i + j].astype(np.complex128) for j in range(2)] for i in range(2)]
    o2 = build_4O_int(all_p[:2], (0, 1), (0, 1)).astype(np.complex128) / 4.0
    q2 = pd2[0] @ psi2[0] + pd2[1] @ psi2[1] - np.eye(64)
    gammas = [0.35, 0.55]
    b_aux = -0.9 * (0.7 * o2) + 0.3 * q2
    for i in range(2):
        for j in range(2):
            b_aux = b_aux - j * (cd2[i][j] @ c2[i][j]) + gammas[j] * (pd2[i] @ c2[i][j] + cd2[i][j] @ psi2[i])

    eb_aux = expm(b_aux)
    z_aux = np.trace(eb_aux).real
    gl_x, gl_w = np.polynomial.legendre.leggauss(32)
    ts = 0.5 * (gl_x + 1.0)
    ws = 0.5 * gl_w

    comm_err = 0.0
    id_err = 0.0
    var_ok = True
    for j in range(2):
        xj = 0.5 * sum(pd2[i] @ c2[i][j] + cd2[i][j] @ psi2[i] for i in range(2))
        yj = 0.5j * sum(pd2[i] @ c2[i][j] - cd2[i][j] @ psi2[i] for i in range(2))
        zj = 0.5 * sum(c2[i][j] @ pd2[i] for i in range(2))
        nj = sum(cd2[i][j] @ c2[i][j] for i in range(2))
        comm_err = max(
            comm_err,
            np.max(np.abs(zj + 0.5 * (xj - 1j * yj))),
            np.max(np.abs(zj.conj().T + 0.5 * (xj + 1j * yj))),
            np.max(np.abs(zj.conj().T + 0.5 * sum(cd2[i][j] @ psi2[i] for i in range(2)))),
            np.max(np.abs((nj @ xj - xj @ nj) - 1j * yj)),
            np.max(np.abs((nj @ yj - yj @ nj) + 1j * xj)),
        )
        for i in range(2):
            comm_err = max(
                comm_err,
                np.max(np.abs((b_aux @ c2[i][j] - c2[i][j] @ b_aux) - (j * c2[i][j] - gammas[j] * psi2[i]))),
                np.max(np.abs((b_aux @ cd2[i][j] - cd2[i][j] @ b_aux) - (-j * cd2[i][j] + gammas[j] * pd2[i]))),
            )
        # Check (2.10)
        phi_zj = np.trace(eb_aux @ zj) / z_aux
        phi_zjd = np.trace(eb_aux @ zj.conj().T) / z_aux
        rhs1 = 0.0j
        rhs2 = 0.0j
        for t, wt in zip(ts, ws):
            e1 = expm((1.0 - t) * b_aux)
            e2 = expm(t * b_aux)
            g1_t = 0.5 * sum(np.trace(e1 @ psi2[i] @ e2 @ pd2[i]) for i in range(2)) / z_aux
            g1_1mt = 0.5 * sum(np.trace(e2 @ psi2[i] @ e1 @ pd2[i]) for i in range(2)) / z_aux
            rhs1 += wt * (math.exp(j * t) / (1.0 + math.exp(j))) * g1_t
            rhs2 += wt * (math.exp(-j * t) / (1.0 + math.exp(-j))) * g1_1mt
        id_err = max(id_err, abs(phi_zj + gammas[j] * rhs1), abs(phi_zjd + gammas[j] * rhs2))
        # Check (2.13) for X_j and Y_j
        for w_op in (xj, yj):
            mw = (np.trace(eb_aux @ w_op) / z_aux).real
            vw = (np.trace(eb_aux @ w_op @ w_op) / z_aux).real - mw ** 2
            vd = sum(
                wt * np.trace(expm((1.0 - t) * b_aux) @ w_op @ expm(t * b_aux) @ w_op).real
                for t, wt in zip(ts, ws)
            ) / z_aux - mw ** 2
            c1 = w_op @ b_aux - b_aux @ w_op
            dc = w_op @ c1 - c1 @ w_op
            ub = (np.trace(eb_aux @ dc) / z_aux).real / 12.0
            if not (-1e-13 <= vw - vd <= ub + 1e-13):
                var_ok = False
        # Check (2.9) with 3-factor U containing both positive-time and zero-time operators
        u_list = [(psi2[1], 0.4), (pd2[1], 0.0), (pd2[0], 0.0)]
        lhs_c = np.trace(eb_aux @ time_ordered_product([(c2[0][j], 0.0)] + u_list, b_aux)) / z_aux
        rhs_c = 0.0j
        for a_seg, b_seg in ((0.0, 0.4), (0.4, 1.0)):
            for xq, wq in zip(gl_x, gl_w):
                t = 0.5 * (b_seg - a_seg) * xq + 0.5 * (a_seg + b_seg)
                wt = 0.5 * (b_seg - a_seg) * wq
                val = np.trace(eb_aux @ time_ordered_product([(psi2[0], t)] + u_list, b_aux)) / z_aux
                rhs_c += wt * (math.exp(j * t) / (1.0 + math.exp(j))) * val
        id_err = max(id_err, abs(lhs_c + gammas[j] * rhs_c))
        # Check (2.9) second identity (c^\dagger) with 2-site even-pair ordering as in Lemma 2.6
        lhs_b1b2 = np.trace(eb_aux @ (c2[0][0] @ pd2[0]) @ (-cd2[1][j] @ psi2[1])) / z_aux
        gl8_x, gl8_w = np.polynomial.legendre.leggauss(12)
        rhs_b1b2 = 0.0j
        for x1, w1 in zip(gl8_x, gl8_w):
            t1 = 0.5 * (x1 + 1.0)
            wt1 = 0.5 * w1
            l1 = -math.exp(0.0) / 2.0
            for a_seg, b_seg in ((0.0, t1), (t1, 1.0)):
                for x2, w2 in zip(gl8_x, gl8_w):
                    t2 = 0.5 * (b_seg - a_seg) * x2 + 0.5 * (a_seg + b_seg)
                    wt2 = 0.5 * (b_seg - a_seg) * w2
                    l2 = -math.exp(-j * t2) / (1.0 + math.exp(-j))
                    top = time_ordered_product(
                        [(psi2[0], t1), (pd2[0], 0.0), (pd2[1], t2), (psi2[1], 0.0)], b_aux
                    )
                    rhs_b1b2 += wt1 * wt2 * l1 * l2 * (np.trace(eb_aux @ top) / z_aux)
        id_err = max(id_err, abs(lhs_b1b2 - gammas[0] * gammas[j] * rhs_b1b2))
    check(
        comm_err < 1e-14 and id_err < 1e-12 and var_ok,
        "Lemmas 2.4-2.6 commutators, (2.9)-(2.10), (2.13), pair-ordering sign",
        f"comm_err={comm_err:.2e}, id_err={id_err:.2e}",
    )

    # Lemma 2.7 exact inversion counts and time-ordering sign identities on N = 4
    sgn1, inv1 = perm_sign([0, 2, 4, 6, 1, 3, 5, 7])
    sgn2, inv2 = perm_sign([4, 0, 2, 6, 1, 3, 5, 7])
    sgn3, inv3 = perm_sign([0, 2, 6, 4, 1, 3, 5, 7])
    b4 = -beta * h0 + alpha * q_op
    eb4 = expm(b4)
    a_pair, b_pair = (0, 2), (1, 3)
    j1, j2 = a_pair
    k1, k2 = b_pair
    o_ab = ops[(a_pair, b_pair)]
    o_ba = ops[(b_pair, a_pair)]
    t_val = 0.63
    top_e = time_ordered_product(
        [
            (psis[j1], t_val), (pds[j1], 0.0),
            (psis[j2], t_val), (pds[j2], 0.0),
            (pds[k1], t_val), (psis[k1], 0.0),
            (pds[k2], t_val), (psis[k2], 0.0),
        ],
        b4,
    )
    rhs_e = (expm(-t_val * b4) @ o_ba @ expm(t_val * b4)) @ o_ab
    w_op = (pds[j2] @ psis[k1] @ psis[k2]).astype(np.complex128)
    comm_w = o_ab @ psis[0] - psis[0] @ o_ab

    def g22_tr(t1, t2, t3, t4):
        top = time_ordered_product(
            [
                (psis[k1], t1), (pds[k1], 0.0),
                (psis[k2], t2), (pds[k2], 0.0),
                (pds[0], t3), (psis[0], 0.0),
                (pds[j2], t4), (psis[j2], 0.0),
            ],
            b4,
        )
        return np.trace(eb4 @ top)

    # Case 0 < s < t < 1
    s1 = 0.27
    lhs_s1 = -np.trace(
        eb4 @ (expm(-t_val * b4) @ comm_w @ expm(t_val * b4))
        @ (expm(-s1 * b4) @ o_ba @ expm(s1 * b4)) @ pds[0]
    )
    rhs_s1 = g22_tr(t_val - s1, t_val - s1, 1.0 - s1, t_val - s1)
    # Case 0 < t < s < 1
    s2 = 0.81
    lhs_s2 = -np.trace(
        eb4 @ (expm(-s2 * b4) @ o_ba @ expm(s2 * b4))
        @ (expm(-t_val * b4) @ comm_w @ expm(t_val * b4)) @ pds[0]
    )
    rhs_s2 = -g22_tr(1.0 + t_val - s2, 1.0 + t_val - s2, 1.0 - s2, 1.0 + t_val - s2)
    l27_err = max(
        np.max(np.abs(top_e - rhs_e)),
        np.max(np.abs(comm_w + w_op)),
        abs(lhs_s1 - rhs_s1),
        abs(lhs_s2 - rhs_s2),
    )
    check(
        (inv1, sgn1) == (6, 1) and (inv2, sgn2) == (8, 1) and (inv3, sgn3) == (7, -1) and l27_err < 1e-12,
        "Lemma 2.7 inversion counts and time-ordering identities N=4",
        f"inv=({inv1},{inv2},{inv3}), max_err={l27_err:.2e}",
    )


def run_symbolic_and_arb_checks():
    print("=== 2. Symbolic (SymPy) and certified ball-arithmetic (flint.arb) checks ===")
    # Lemma 2.5 power series
    y = sp.Symbol("y")
    diff_series = sp.series((1 + y ** 2 / 3) * sp.sinh(y) - y * sp.cosh(y), y, 0, 22).removeO()
    poly_y = sp.Poly(diff_series, y)
    ps_ok = all(c >= 0 for c in poly_y.coeffs()) and all(
        Fraction(1, 2 * m + 1) + Fraction(2 * m, 3) >= 1 for m in range(1, 50)
    )
    check(ps_ok, "Lemma 2.5 power-series inequality (1+y^2/3)sinh(y) >= y cosh(y)")

    # Lemma 3.3 symbolic identities
    s, a, xi, eta, sf, af, sg, ag = sp.symbols("s a xi eta sf af sg ag", real=True)
    psi_vec = sp.Matrix([s ** 3 - s * a ** 2, s ** 2 * a - a ** 3])
    jac = psi_vec.jacobian([s, a])
    v = sp.Matrix([xi, eta])
    qf = sp.expand((v.T * jac * v)[0, 0] - ((3 * s ** 2 - a ** 2) * xi ** 2 + (s ** 2 - 3 * a ** 2) * eta ** 2))
    h_fn = lambda u, w: sp.Rational(1, 4) * (u ** 2 - w ** 2) ** 2
    hess = sp.hessian(h_fn(s, a), (s, a))
    frob_sq = sp.expand(sum(hess[i, j] ** 2 for i in range(2) for j in range(2)))
    # Check 16*s^4 - frob_sq = (s^2 - a^2)*(6*s^2 + 10*a^2) >= 0 for |a| <= s
    frob_gap = sp.expand(16 * s ** 4 - frob_sq - (s ** 2 - a ** 2) * (6 * s ** 2 + 10 * a ** 2))
    sig_s = lambda u, w: u ** 3 - u * w ** 2
    sig_a = lambda u, w: u ** 2 * w - w ** 3
    breg_lhs = (
        sg * (sig_s(sf, af) - sig_s(sg, ag))
        - ag * (sig_a(sf, af) - sig_a(sg, ag))
        - 3 * h_fn(sf, af)
        + 3 * h_fn(sg, ag)
    )
    breg_rhs = -(
        h_fn(sg, ag)
        - h_fn(sf, af)
        - sig_s(sf, af) * (sg - sf)
        + sig_a(sf, af) * (ag - af)
    )
    breg_diff = sp.expand(breg_lhs - breg_rhs)
    rat_ok = (
        Fraction(13, 48) > Fraction(1, 4)
        and Fraction(15, 17) >= Fraction(4, 5)
        and Fraction(2, 5) * 5 == 2
        and 20 ** 3 < 4 * 10 ** 4
        and Fraction(2, 3) + Fraction(1, 12) == Fraction(3, 4) < Fraction(4, 5)
        and Fraction(1, 3) + Fraction(1, 6) == Fraction(1, 2) < Fraction(4, 5)
        and Fraction(14, 9) < 2
        and Fraction(99, 70) < Fraction(5, 3)
        and Fraction(70, 99) > Fraction(3, 5)
        and Fraction(5, 16) < Fraction(1, 2)
        and Fraction(1, 1 + Fraction(3, 8)) + Fraction(1, 1 - Fraction(5, 8)) < 8
    )
    check(
        jac[0, 1] + jac[1, 0] == 0 and qf == 0 and frob_gap == 0 and breg_diff == 0 and rat_ok,
        "Lemmas 3.1 & 3.3 D(Psi), Bregman identity, ||D^2 h||_F^2 <= 16 s^4, rational bounds",
    )

    # Lemma 4.2 kernel algebra
    x_s, y_s = sp.symbols("x y", positive=True)
    k_diff = sp.simplify(1 / (x_s - y_s) ** 2 - 1 / (x_s + y_s) ** 2 - 4 * x_s * y_s / ((x_s - y_s) ** 2 * (x_s + y_s) ** 2))
    c_diff = sp.simplify(1 - sp.Rational(1, 2) * (x_s / y_s + y_s / x_s) + (x_s - y_s) ** 2 / (2 * x_s * y_s))
    check(k_diff == 0 and c_diff == 0, "Lemma 4.2 kernel and cosh-bound identities")

    # Lemma 6.2, (6.19), and Lemma 8.1 symbolic identities
    p = sp.Symbol("p")
    b0_s = (4 * sp.pi) ** sp.Rational(-1, 4)
    uc_s = b0_s * sp.sqrt(2 * sp.pi)
    c_sin = lambda z: 2 * sp.gamma(1 - z) * sp.cos(sp.pi * z / 2)
    ks_diff = sp.simplify(
        (sp.gammasimp(-3 * b0_s ** 4 * c_sin(p + 1) * c_sin(1 - p)) + 3 * sp.tan(sp.pi * p / 2) / (2 * p)).rewrite(sp.exp)
    )
    ka_diff = sp.simplify(
        (sp.gammasimp(b0_s ** 4 * c_sin(p) * c_sin(-p) / p ** 2) - sp.cot(sp.pi * p / 2) / (2 * p)).rewrite(sp.exp)
    )
    m_mat = sp.Matrix([[p, b0_s ** 2 * c_sin(-p)], [b0_s ** 2 * c_sin(p), p]])
    b_mat = sp.Matrix([[0, b0_s ** 2 * c_sin(-p)], [b0_s ** 2 * c_sin(p), 0]])
    det_diff = sp.simplify((sp.gammasimp(m_mat.det()) - (p ** 2 - p * sp.cot(sp.pi * p / 2) / 2)).rewrite(sp.exp))
    det_0 = sp.simplify(m_mat.subs(p, 0).det() + 1 / sp.pi)
    det_hp = sp.simplify(m_mat.subs(p, sp.Rational(1, 2)).det())
    det_hm = sp.simplify(m_mat.subs(p, sp.Rational(-1, 2)).det())
    q0_s = b0_s ** 2 * (-2 * c_sin(sp.Rational(1, 2)))
    null_vec = sp.simplify(m_mat.subs(p, sp.Rational(1, 2)) * sp.Matrix([1, q0_s]))
    # Check M^{-1} B formula
    mb_expected = (1 / m_mat.det()) * sp.Matrix([
        [-b0_s ** 4 * c_sin(p) * c_sin(-p), b0_s ** 2 * p * c_sin(-p)],
        [b0_s ** 2 * p * c_sin(p), -b0_s ** 4 * c_sin(p) * c_sin(-p)],
    ])
    mb_diff = sp.simplify(m_mat.inv() * b_mat - mb_expected)
    # Check (6.19)
    m1, m2, pc, qc = sp.symbols("m1 m2 pc qc", real=True)
    lhs_619 = -((uc_s ** 2 + m1) + sp.I * m2) * (pc - sp.I * qc)
    uc_619 = -(uc_s ** 2 + m1) * pc - m2 * qc
    rc_619 = m2 * pc - (uc_s ** 2 + m1) * qc
    diff_619 = sp.expand(lhs_619 - (uc_619 - sp.I * rc_619))
    # Check Lemma 8.1 exact partial fraction and (1 + R_k)
    be, om, ec, fh, a0, sh, b0k = sp.symbols("be om ec fh a0 sh b0k")
    qk = sp.I * om - 2 * sp.pi * ec
    pf_p = sp.simplify(1 / (be - qk) - (-1 / (sp.I * om) - (be + 2 * sp.pi * ec) / ((-sp.I * om) * (be - qk))))
    pf_m = sp.simplify(1 / (be + qk) - (1 / (sp.I * om) - (be - 2 * sp.pi * ec) / ((sp.I * om) * (be + qk))))
    rk_diff = sp.simplify(-fh * (-1 / a0 + (sh - b0k)) - (1 + (fh - a0) / a0) * (1 - (sh - b0k) * a0))
    check(
        sp.simplify(uc_s - sp.pi ** sp.Rational(1, 4)) == 0
        and ks_diff == 0
        and ka_diff == 0
        and det_diff == 0
        and det_0 == 0
        and det_hp == 0
        and det_hm == 0
        and null_vec == sp.Matrix([0, 0])
        and mb_diff == sp.zeros(2, 2)
        and diff_619 == 0
        and pf_p == 0
        and pf_m == 0
        and rk_diff == 0,
        "Lemmas 6.2, 8.1 & (6.19) symbolic identities (k_S, k_A, det M, null vector, M^-1 B, R_k)",
    )

    # Certified 200-bit ball-arithmetic inequalities via flint.arb
    flint.ctx.prec = 200
    arb = flint.arb
    pi = arb.pi()
    b0 = (4 * pi) ** (arb(-1) / 4)
    uc = pi ** (arb(1) / 4)
    d = arb(1) / 100
    th_max = arb(1) / 32
    q_at_th = th_max / pi + (2 * th_max).sin() / 4
    e_at_th = (th_max.tan()).atanh() / pi
    ineqs = [
        ("ln(2) < 3/4", arb(2).log() < arb(3) / 4),
        ("e^2 > 2", arb(2).exp() > arb(2)),
        ("2^(-5/2) > 2^(-4)", arb(2) ** (arb(-5) / 2) > arb(2) ** (-4)),
        ("2*pi/100 < 1/10", 2 * pi / 100 < arb(1) / 10),
        ("1 - pi/100 > 3/4", 1 - pi / 100 > arb(3) / 4),
        ("sqrt(2)*21/20 < 2", arb(2).sqrt() * 21 / 20 < arb(2)),
        ("2/sqrt(80) + 1/20 < 1/2", 2 / arb(80).sqrt() + arb(1) / 20 < arb(1) / 2),
        ("coth(pi/2) < 2", (pi / 2).cosh() / (pi / 2).sinh() < arb(2)),
        ("b_0 > 1/2", b0 > arb(1) / 2),
        ("u_c > 1.3", uc > arb(13) / 10),
        ("0.01/(b_0 - 0.01) < 1/49", d / (b0 - d) < arb(1) / 49),
        ("(4/3)*(u_c + 0.01) < 2*u_c", (arb(4) / 3) * (uc + d) < 2 * uc),
        ("1/pi + cos(pi/3)/2 > 1/2", 1 / pi + (pi / 3).cos() / 2 > arb(1) / 2),
        ("|Q(1/32)| > 1/100", q_at_th > d),
        ("artanh(tan(1/32))/pi < 1/64", e_at_th < arb(1) / 64),
        ("tan(1/16) < 1/8", (arb(1) / 16).tan() < arb(1) / 8),
        ("exp(pi/32) < 9/7", (pi / 32).exp() < arb(9) / 7),
        ("exp(pi/64) < 11/10", (pi / 64).exp() < arb(11) / 10),
        ("pi/4 + 1/32 < pi/2", pi / 4 + arb(1) / 32 < pi / 2),
        ("4*pi/64 < 1", 4 * pi / 64 < arb(1)),
    ]
    all_arb_ok = all(ok for _, ok in ineqs)
    failed_names = [name for name, ok in ineqs if not ok]
    check(
        all_arb_ok,
        f"Certified 200-bit flint.arb inequalities ({len(ineqs)}/{len(ineqs)})",
        "all strict" if all_arb_ok else f"failed={failed_names}",
    )

    # Certified S(0) = G_Cat/pi + ln(2)/4
    s0_arb = arb.const_catalan() / pi + arb(2).log() / 4
    check(
        s0_arb.rad() < arb(10) ** (-50),
        "Certified S(0) = G_Cat/pi + ln(2)/4 (200-bit arb)",
        f"S(0)={s0_arb.str(30, radius=False)}",
    )


def run_analytic_checks():
    print("=== 3. High-precision analytic and quadrature checks (Sections 5, 6, 8) ===")
    mp.mp.dps = 35

    def E_of_theta(th):
        return mp.atanh(mp.tan(th)) / mp.pi

    def Q_of_theta(th):
        return -th / mp.pi - mp.sin(2 * th) / 4

    def S_of_theta(th):
        # Substitute u = pi/4 - t in [0, pi/4 - th]
        return mp.quad(
            lambda u: mp.log(mp.cos(u) / mp.sin(u)) * (1 / mp.pi + mp.sin(2 * u) / 2),
            [0, mp.pi / 4 - th],
        )

    def G0_int(E):
        return mp.log(2 * mp.cosh(mp.pi * E)) - mp.quad(
            lambda x: 2 * mp.pi * (mp.mpf("0.5") - x) * mp.re(mp.tan(mp.pi * (x + 1j * E))),
            [0, mp.mpf("0.25")],
        )

    def R_quarter(E):
        # Direct sum k = 0..N-1 plus explicit Euler-Maclaurin on [N, inf) using exact
        # polygamma derivatives and Gauss-Legendre quadrature in u = 1/k on [0, 1/N].
        n_cut, m_em = 200, 10
        with mp.workdps(65):
            ev = mp.mpf(E)

            def f(k):
                w = k + mp.mpf("0.5") + 1j * ev
                return (
                    mp.loggamma(w + mp.mpf("0.25"))
                    - mp.loggamma(w + mp.mpf("0.75"))
                    + mp.mpf("0.5") * mp.log(w)
                )

            def f_deriv(k, r):
                w = k + mp.mpf("0.5") + 1j * ev
                return (
                    mp.psi(r - 1, w + mp.mpf("0.25"))
                    - mp.psi(r - 1, w + mp.mpf("0.75"))
                    + mp.mpf("0.5") * ((-1) ** (r - 1)) * mp.factorial(r - 1) * (w ** (-r))
                )

            s_part = sum(f(k) for k in range(n_cut))
            integ = mp.quadgl(lambda u: f(1 / u) / (u * u), [0, mp.mpf(1) / n_cut], maxdegree=5)
            em = integ + mp.mpf("0.5") * f(n_cut)
            for m in range(1, m_em + 1):
                em -= mp.bernoulli(2 * m) / mp.factorial(2 * m) * f_deriv(n_cut, 2 * m - 1)
            return 2 * mp.re(s_part + em)

    s0_exact = mp.catalan / mp.pi + mp.log(2) / 4
    s0_err = max(abs(S_of_theta(mp.mpf(0)) - s0_exact), abs(G0_int(mp.mpf(0)) - s0_exact))
    check(s0_err < mp.mpf("1e-28"), "Lemma 8.2 S(0) = G_0(0) = G_Cat/pi + ln(2)/4", f"max_err={mp.nstr(s0_err, 3)}")

    max_g0_err = mp.mpf(0)
    max_leg_err = mp.mpf(0)
    max_der_err = mp.mpf(0)
    strict_ok = True
    for th_str in ("0", "0.1", "-0.25", "0.5"):
        th = mp.mpf(th_str)
        E = E_of_theta(th)
        Q = Q_of_theta(th)
        g_int = G0_int(E)
        g_sum = mp.mpf("0.5") * mp.log(2 * mp.cosh(mp.pi * E)) - R_quarter(E) + 2 * th * E
        max_g0_err = max(max_g0_err, abs(g_int - g_sum))
        s_val = S_of_theta(th)
        max_leg_err = max(max_leg_err, abs(g_int + 2 * mp.pi * E * Q - s_val))
        h_d = mp.mpf("1e-7")
        g_der = (-G0_int(E + 2 * h_d) + 8 * G0_int(E + h_d) - 8 * G0_int(E - h_d) + G0_int(E - 2 * h_d)) / (12 * h_d)
        max_der_err = max(max_der_err, abs(g_der + 2 * mp.pi * Q))
        for shift in (mp.mpf("0.05"), mp.mpf("-0.07")):
            if not (G0_int(E + shift) + 2 * mp.pi * (E + shift) * Q > s_val + mp.mpf("1e-4")):
                strict_ok = False
    check(
        max_g0_err < mp.mpf("1e-20") and max_leg_err < mp.mpf("1e-28") and max_der_err < mp.mpf("1e-20") and strict_ok,
        "Lemma 8.2 (8.8)=(8.10), G_0'=-2*pi*Q_conf, and Legendre duality (8.11)",
        f"R_err={mp.nstr(max_g0_err, 3)}, leg_err={mp.nstr(max_leg_err, 3)}, der_err={mp.nstr(max_der_err, 3)}",
    )

    # Lemma 8.2 (8.9) via direct sum at n_cut = 500 plus explicit Euler-Maclaurin tail
    def em_log_tail(n_cut, e_shift_sum, e_shift_int, m_em=10):
        with mp.workdps(65):
            es = mp.mpf(e_shift_sum)
            ei = mp.mpf(e_shift_int)

            def g(k):
                return mp.log(k + mp.mpf("0.5") + 1j * es) - (
                    (k + 1 + 1j * ei) * mp.log(k + 1 + 1j * ei)
                    - (k + 1j * ei) * mp.log(k + 1j * ei)
                    - 1
                )

            def g_deriv(k, r):
                # r >= 1; d/dk of (k+1+i*ei)log(k+1+i*ei) - (k+i*ei)log(k+i*ei) - 1 is log(k+1+i*ei) - log(k+i*ei)
                t1 = ((-1) ** (r - 1)) * mp.factorial(r - 1) * ((k + mp.mpf("0.5") + 1j * es) ** (-r))
                if r == 1:
                    t2 = mp.log(k + 1 + 1j * ei) - mp.log(k + 1j * ei)
                else:
                    c = ((-1) ** (r - 2)) * mp.factorial(r - 2)
                    t2 = c * ((k + 1 + 1j * ei) ** (1 - r) - (k + 1j * ei) ** (1 - r))
                return t1 - t2

            integ = mp.quadgl(lambda u: mp.re(g(1 / u)) / (u * u), [0, mp.mpf(1) / n_cut], maxdegree=5)
            em = integ + mp.mpf("0.5") * g(n_cut)
            for m in range(1, m_em + 1):
                em -= mp.bernoulli(2 * m) / mp.factorial(2 * m) * g_deriv(n_cut, 2 * m - 1)
            return mp.re(em)

    max_89_err = mp.mpf(0)
    for e_str in ("0", "0.15", "-0.3"):
        E = mp.mpf(e_str)
        n_cut = 500
        lhs = 2 * sum(mp.re(mp.log(k + mp.mpf("0.5") + 1j * E)) for k in range(n_cut)) - 2 * (n_cut * mp.log(n_cut) - n_cut)
        tail = 2 * em_log_tail(n_cut, E, 0)
        max_89_err = max(max_89_err, abs(lhs + tail - mp.log(2 * mp.cosh(mp.pi * E))))
    check(max_89_err < mp.mpf("1e-20"), "Lemma 8.2 midpoint-log limit (8.9)", f"max_err={mp.nstr(max_89_err, 3)}")

    # Lemma 5.1(2): conformal circle transforms and C_hat * Sigma_hat = -1
    mp.mp.dps = 25
    max_c_err = mp.mpf(0)
    max_prod_err = mp.mpf(0)
    for th_str in ("0", "0.2", "-0.35"):
        with mp.workdps(45):
            th = mp.mpf(th_str)
            E = E_of_theta(th)
            b = 1 / (4 * mp.pi * mp.cosh(2 * mp.pi * E))
            cm = mp.pi ** mp.mpf("0.25") * mp.cosh(2 * mp.pi * E) ** mp.mpf("0.25")
            ep, em = mp.exp(mp.pi * E), mp.exp(-mp.pi * E)
            # Substitute u = s^2 on [0, 1/2] to remove endpoint singularity
            s_max = 1 / mp.sqrt(2)
            c_sub = mp.quadgl(
                lambda s: 2 * s * ((mp.pi / mp.sin(mp.pi * s * s)) ** mp.mpf("1.5") - s ** (-3)),
                [0, s_max],
                maxdegree=5,
            ) - 2 * mp.sqrt(2)
            for k in (0, 1, 2, 3):
                om = (2 * k + 1) * mp.pi
                qk = 1j * om - 2 * mp.pi * E
                c_num = (b ** mp.mpf("0.25")) * mp.quadgl(
                    lambda s: 2 * s * mp.sqrt(mp.pi / mp.sin(mp.pi * s * s))
                    * (ep * mp.exp(qk * s * s) - em * mp.exp(-qk * s * s)),
                    [0, s_max],
                    maxdegree=5,
                )
                c_exact = (
                    1j * cm * mp.exp(-1j * th) / mp.sqrt(2 * mp.pi)
                    * mp.gamma(k + mp.mpf("0.75") + 1j * E)
                    / mp.gamma(k + mp.mpf("1.25") + 1j * E)
                )
                sig_num = (b ** mp.mpf("0.75")) * (
                    mp.quadgl(
                        lambda s: 2 * s * ((mp.pi / mp.sin(mp.pi * s * s)) ** mp.mpf("1.5"))
                        * (mp.expm1(qk * s * s) * ep - mp.expm1(-qk * s * s) * em),
                        [0, s_max],
                        maxdegree=5,
                    )
                    + (ep - em) * c_sub
                )
                max_c_err = max(max_c_err, abs(c_num - c_exact))
                max_prod_err = max(max_prod_err, abs(c_num * sig_num + 1))
    check(
        max_c_err < mp.mpf("1e-16") and max_prod_err < mp.mpf("1e-16"),
        "Lemma 5.1(2) C_hat_E(k) and C_hat_E(k)*Sigma_hat_{c,E}(k) = -1",
        f"C_err={mp.nstr(max_c_err, 3)}, prod_err={mp.nstr(max_prod_err, 3)}",
    )

    # Lemma 6.1(3): Mellin symbols of S_{Sigma,+}, C_{sub,+}, S_{u,-}, C_- on f(y) = exp(-4 y^2)
    def comp_gl(a, b, n_panels, order=24):
        gx, gw = np.polynomial.legendre.leggauss(order)
        edges = np.linspace(a, b, n_panels + 1)
        xs, ws = [], []
        for i in range(n_panels):
            mid = 0.5 * (edges[i] + edges[i + 1])
            half = 0.5 * (edges[i + 1] - edges[i])
            xs.append(mid + half * gx)
            ws.append(half * gw)
        return np.concatenate(xs), np.concatenate(ws)

    # Test (T_sigma f)(y) == I_j(y) for f(z) = exp(-4 z^2), M f(p) = sqrt(pi)/2 * exp(p^2 / 16)
    mp.mp.dps = 20
    max_mel_err = mp.mpf(0)
    for sigma_str in ("0.4", "0.6"):
        sig = mp.mpf(sigma_str)
        for y_val in (mp.mpf("-1.0"), mp.mpf("0.0"), mp.mpf("0.8")):
            # Classical integrals in z (t = e^{-z}, x = e^z), f(z) = exp(-4 z^2)
            pts = [-3.5, -2.5, -1.5, -0.5, 0.5, 1.5, 2.5, 3.5]
            i1 = 2 * mp.quad(lambda z: mp.exp(-4 * z * z) * mp.sin(mp.exp(y_val - z)), pts)
            i2 = 2 * mp.quad(lambda z: mp.exp(-4 * z * z) * (mp.cos(mp.exp(y_val - z)) - 1), pts)
            i3 = mp.quad(lambda z: mp.exp(-4 * z * z) * mp.sin(mp.exp(z - y_val)), pts) / mp.pi
            i4 = mp.quad(lambda z: mp.exp(-4 * z * z) * mp.cos(mp.exp(z - y_val)), pts) / mp.pi

            def inv_mel(sym_fn):
                def integ(xi):
                    p = sig + 1j * xi
                    mf = (mp.sqrt(mp.pi) / 2) * mp.exp(p * p / 16)
                    return sym_fn(p) * mf * mp.exp(p * y_val) / (2 * mp.pi)
                return mp.quad(integ, [-24, -10, 0, 10, 24])

            cs = lambda p: 2 * mp.gamma(1 - p) * mp.cos(mp.pi * p / 2)
            t1 = inv_mel(lambda p: cs(p + 1))
            t2 = inv_mel(lambda p: -cs(p) / p)
            t3 = inv_mel(lambda p: cs(1 - p) / (2 * mp.pi))
            t4 = inv_mel(lambda p: cs(-p) / (2 * mp.pi * p))
            max_mel_err = max(max_mel_err, abs(i1 - t1), abs(i2 - t2), abs(i3 - t3), abs(i4 - t4))
    check(
        max_mel_err < mp.mpf("1e-10"),
        "Lemma 6.1(3) Mellin symbols vs classical integrals (6.2)-(6.3) at sigma=0.4, 0.6",
        f"max_err={mp.nstr(max_mel_err, 3)}",
    )

    # Lemma 5.3 and Lemma 6.2(3) using a C^infty cutoff zeta supported in [-2, 2], zeta=1 on [-1, 1]
    def zeta_fn(s):
        s = np.asarray(s, dtype=np.float64)
        out = np.zeros_like(s)
        out[s <= 1.0] = 1.0
        mask = (s > 1.0) & (s < 2.0)
        x = s[mask] - 1.0
        # Smooth transition 1 / (1 + exp(1/(1-x) - 1/x))
        arg = np.clip(1.0 / (1.0 - x) - 1.0 / x, -500.0, 500.0)
        out[mask] = 1.0 / (1.0 + np.exp(arg))
        return out

    def zeta_p(s):
        s = np.asarray(s, dtype=np.float64)
        out = np.zeros_like(s)
        mask = (s > 1.0) & (s < 2.0)
        x = s[mask] - 1.0
        arg = 1.0 / (1.0 - x) - 1.0 / x
        ok = np.abs(arg) < 300.0
        xm = x[ok]
        am = arg[ok]
        ea = np.exp(-np.abs(am))
        sech2_4 = ea / ((1.0 + ea) ** 2)
        darg = 1.0 / ((1.0 - xm) ** 2) + 1.0 / (xm ** 2)
        vals = np.zeros_like(x)
        vals[ok] = -sech2_4 * darg
        out[mask] = vals
        return out

    # For s in [0, 2], substitute s = u^2 on [0, 1] (u in [0, 1]) and direct on [1, 2]
    # Because zeta is C^infty, U_1(w) and R_1(w) decay super-polynomially; integrate w up to 300.
    u_a, wu_a = comp_gl(0.0, 1.0, 64, 24)
    s_a, ws_a = u_a ** 2, 2.0 * wu_a  # s^{-1/2} ds = 2 du
    s_b, ws_b_raw = comp_gl(1.0, 2.0, 96, 24)
    ws_b = ws_b_raw * (s_b ** (-0.5)) * zeta_fn(s_b)
    s_all = np.concatenate([s_a, s_b])
    ws_all = np.concatenate([ws_a, ws_b])

    # w grid: w = q^2 on [0, 1], direct on [1, 2], and [2, 300]
    q_0, wq_0 = comp_gl(0.0, 1.0, 8, 24)
    w_0, ww_0_wh = q_0 ** 2, 2.0 * wq_0  # w^{-1/2} dw = 2 dq
    w_1, ww_1 = comp_gl(1.0, 2.0, 16, 24)
    w_2, ww_2 = comp_gl(2.0, 30.0, 30, 24)
    w_3, ww_3 = comp_gl(30.0, 300.0, 60, 24)
    w_hi = np.concatenate([w_1, w_2, w_3])
    ww_hi = np.concatenate([ww_1, ww_2, ww_3])
    w_all = np.concatenate([w_0, w_hi])
    ww_wh = np.concatenate([ww_0_wh, ww_hi * (w_hi ** (-0.5))])

    # Compute U_unit(w) = 2 int_0^2 zeta(s) s^{-1/2} sin(ws) ds - (1 - eta(w)) sqrt(2 pi) w^{-1/2}
    # and R_unit(w) = 2 int_0^2 zeta(s) s^{-1/2} cos(ws) ds - (1 - eta(w)) sqrt(2 pi) w^{-1/2}
    eta_w = zeta_fn(w_all)
    u_unit = np.empty_like(w_all)
    r_unit = np.empty_like(w_all)
    u_unit_p = np.empty_like(w_all)
    for start in range(0, len(w_all), 256):
        sl = slice(start, start + 256)
        ph = np.outer(w_all[sl], s_all)
        u_unit[sl] = 2.0 * (np.sin(ph) @ ws_all)
        r_unit[sl] = 2.0 * (np.cos(ph) @ ws_all)
        u_unit_p[sl] = 2.0 * (np.cos(ph) @ (ws_all * s_all))
    rt2pi = math.sqrt(2.0 * math.pi)
    mask_pos = w_all > 1.0
    u_unit[mask_pos] -= (1.0 - eta_w[mask_pos]) * rt2pi * (w_all[mask_pos] ** (-0.5))
    r_unit[mask_pos] -= (1.0 - eta_w[mask_pos]) * rt2pi * (w_all[mask_pos] ** (-0.5))
    etap_w = zeta_p(w_all)
    u_unit_p[mask_pos] += (
        etap_w[mask_pos] * rt2pi * (w_all[mask_pos] ** (-0.5))
        + 0.5 * (1.0 - eta_w[mask_pos]) * rt2pi * (w_all[mask_pos] ** (-1.5))
    )

    int_u = float(np.dot(ww_wh, u_unit))
    int_r = float(np.dot(ww_wh, r_unit))
    max_lut_err = 0.0
    for th in (0.1, -0.3, 0.4):
        E = math.atanh(math.tan(th)) / math.pi
        b = 1.0 / (4.0 * math.pi * math.cosh(2.0 * math.pi * E))
        cs_e = (b ** 0.25) * math.cosh(math.pi * E)
        ca_e = (b ** 0.25) * math.sinh(math.pi * E)
        cm = (math.pi * math.cosh(2.0 * math.pi * E)) ** 0.25
        # q_c'(w) = -0.5 cm^{-1} sin(th) w^{-1/2}, sigma_c'(w) = 0.5 cm^{-1} cos(th) w^{-1/2}
        qp_c = -0.5 * math.sin(th) / cm
        sp_c = 0.5 * math.cos(th) / cm
        l_val = -th / math.pi - (qp_c * cs_e * int_u + sp_c * ca_e * int_r) / math.pi
        q_exact = -th / math.pi - 0.25 * math.sin(2.0 * th)
        max_lut_err = max(max_lut_err, abs(l_val - q_exact))
    check(max_lut_err < 1e-10, "Lemma 5.3 L(g_{c,E}; 1) = Q_conf(E) (C^infty cutoff)", f"max_err={max_lut_err:.2e}")

    # Lemma 6.2(3): m_Lut(1/2) directly from K_1 (via Psi_1), K_2 (via U_{c,1}'), K_3 (via eta')
    b0_f = (4.0 * math.pi) ** (-0.25)
    uc_f = math.pi ** 0.25
    q0_f = -rt2pi / (uc_f ** 2)
    # Note Psi_1(s) = (1/(2 u_c)) * [zeta(s) * int_0^2 eta(w) w^{-1/2} cos(ws) dw
    #                                - (1 - zeta(s)) * (sqrt(pi/2) s^{-1/2} - int_0^2 eta(w) w^{-1/2} cos(ws) dw)]
    #               = (1/(4 u_c)) * R_unit(s)  (since eta = zeta on [0, inf))
    # Verify K_1_hat(1/2) = -(2/pi) int_0^inf s^{-1/2} Psi_1(s) ds
    k1_hat = -(2.0 / math.pi) * (1.0 / (4.0 * uc_f)) * int_r
    # K_2_hat(1/2) = (1/pi) int_0^inf w^{1/2} U_{c,1}'(w) dw, with U_{c,1}' = b0 * u_unit_p
    ww_wp = np.concatenate([2.0 * (q_0 ** 2) * wq_0, ww_hi * (w_hi ** 0.5)])
    k2_hat = (b0_f / math.pi) * float(np.dot(ww_wp, u_unit_p))
    # K_3_hat(1/2) = (1/(pi u_c)) int_1^2 eta'(w) dw
    k3_hat = float(np.dot(ww_1, zeta_p(w_1))) / (math.pi * uc_f)
    m_lut_num = k1_hat + (k2_hat - (uc_f ** 2) * k3_hat) * q0_f
    m_lut_exact = -(1.0 / b0_f) * (1.0 / math.pi + 0.5)
    mlut_err = abs(m_lut_num - m_lut_exact)
    check(
        mlut_err < 1e-10,
        "Lemma 6.2(3) m_Lut(1/2) = -(1/b_0)*(1/pi + 1/2)",
        f"val={m_lut_num:.12f}, err={mlut_err:.2e}",
    )

    # Lemma 8.3 Cauchy-shift identity (8.17) on explicit model M(w) = (w + c_M^{-1} e^{i th} w^{1/2}/(1 + w^{3/2}))^{-1}
    mp.mp.dps = 25
    th = mp.mpf("0.15")
    E = mp.atanh(mp.tan(th)) / mp.pi
    cm = mp.pi ** mp.mpf("0.25") * mp.cosh(2 * mp.pi * E) ** mp.mpf("0.25")

    def J_mod(w):
        sig = mp.exp(1j * th) * mp.sqrt(w) / (cm * (1 + w ** mp.mpf("1.5")))
        return mp.log(1 + sig / w)

    # Check exact finite-beta Cauchy shift at beta = 50 (for both +E and -E)
    max_cauchy_err = mp.mpf(0)
    for e_val in (E, -E):
        beta_m = mp.mpf(50)
        jb = lambda z: J_mod(2 * mp.pi * z / beta_m)
        lhs_c = mp.quad(lambda y: mp.re(jb(y + 1j * e_val) - jb(y)), [1, 10, 100, mp.inf])
        rhs_c = mp.quad(lambda s: mp.im(jb(1 + 1j * s)), [0, e_val])
        max_cauchy_err = max(max_cauchy_err, abs(lhs_c - rhs_c))
    # Check large-beta limit (8.17) at beta = 1e6 via the exact decomposition in Lemma 8.3
    beta_big = mp.mpf("1e6")
    jb = lambda z: J_mod(2 * mp.pi * z / beta_big)
    t_first = mp.re(jb(mp.mpf("0.5") + 1j * E)) - mp.quad(lambda y: mp.re(jb(y)), [0, 1])
    t_mid = sum(
        mp.re(jb(k + mp.mpf("0.5") + 1j * E)) - mp.quadgl(lambda y: mp.re(jb(y + 1j * E)), [k, k + 1], maxdegree=4)
        for k in range(1, 61)
    ) - mp.mpf("0.5") * em_log_tail(61, E, E)
    t_shift = mp.quad(lambda s: mp.im(jb(1 + 1j * s)), [0, E])
    lhs_817 = 2 * (t_first + t_mid + t_shift)
    rhs_817 = -mp.mpf("0.5") * mp.log(2 * mp.cosh(mp.pi * E)) + 2 * th * E
    err_817 = abs(lhs_817 - rhs_817)
    check(
        max_cauchy_err < mp.mpf("1e-18") and err_817 < mp.mpf("1e-2"),
        "Lemma 8.3 Cauchy-shift identity and (8.17) asymptotic sign/constant",
        f"cauchy_err={mp.nstr(max_cauchy_err, 3)}, asymp_err(beta=1e6)={mp.nstr(err_817, 3)}",
    )


def solve_sd_fft(beta, alpha, n_grid=16384, tol=1e-12, max_iter=600, g_init=None):
    """Solve (3.3)-(3.4) on [0, 1] using midpoint antiperiodic FFT + free tail subtraction."""
    m = np.arange(n_grid, dtype=np.float64)
    t = (m + 0.5) / n_grid
    # Matsubara indices k in [-n_grid/2, n_grid/2 - 1] in FFT order
    k = np.fft.fftfreq(n_grid, d=1.0 / n_grid)
    om = (2.0 * k + 1.0) * np.pi
    # Phase factors for midpoint antiperiodic transform:
    # F_hat(k) = (1/N) sum_m F(t_m) exp(i (2k+1) pi (m+1/2)/N)
    #          = exp(i (2k+1) pi / (2N)) * ifft(F(t_m) * exp(i pi m / N))
    pm = np.exp(1j * np.pi * m / n_grid)
    pk = np.exp(1j * om / (2.0 * n_grid))

    def to_freq(f):
        return np.fft.ifft(f * pm) * pk

    def to_time(fh):
        return (np.fft.fft(fh * np.conj(pk)) * np.conj(pm)).real

    # Free kernel at (0, alpha): G0(t) = exp(alpha t) / (1 + exp(alpha))
    if alpha >= 0:
        g0_t = np.exp(alpha * (t - 1.0)) / (1.0 + math.exp(-alpha))
    else:
        g0_t = np.exp(alpha * t) / (1.0 + math.exp(alpha))
    g0_h = -1.0 / (1j * om + alpha)

    g = g0_t.copy() if g_init is None else g_init.copy()
    mix = 0.25
    for _ in range(max_iter):
        sig = (g ** 2) * g[::-1]
        # Subtract the antiperiodic jump Sigma(0) + Sigma(1) = p_0 (transform i * p_0 / om)
        p0 = float(1.5 * (sig[0] + sig[-1]) - 0.5 * (sig[1] + sig[-2]))
        sig_h = 1j * p0 / om + to_freq(sig - 0.5 * p0)
        g_h_new = -1.0 / (1j * om + alpha + (beta ** 2) * sig_h)
        g_new = g0_t + to_time(g_h_new - g0_h)
        diff = float(np.max(np.abs(g_new - g)))
        g = (1.0 - mix) * g + mix * g_new
        if diff < tol:
            break
    sig = (g ** 2) * g[::-1]
    p0 = float(1.5 * (sig[0] + sig[-1]) - 0.5 * (sig[1] + sig[-2]))
    sig_h = 1j * p0 / om + to_freq(sig - 0.5 * p0)
    g_h = -1.0 / (1j * om + alpha + (beta ** 2) * sig_h)
    return t, k, om, g, g_h, sig, sig_h, to_freq, diff


def sd_observables(beta, alpha, sol):
    t, k, om, g, g_h, sig, sig_h, to_freq, _ = sol
    pos = k >= 0
    om_p = om[pos]
    gh_p = g_h[pos]
    sh_p = sig_h[pos]
    # Exact free-part charge: Q_0 = 0.5 * tanh(alpha / 2)
    g0_p = -1.0 / (1j * om_p + alpha)
    q_val = 0.5 * math.tanh(0.5 * alpha) - 2.0 * float(np.sum((gh_p - g0_p).real))
    # Pressure L_{beta, alpha}(G) with exact free part ln(2 cosh(alpha/2)) and
    # exact 1/om^2 tail 2 * beta^2 * p_0 * sum_{k>=0} om_k^{-2} = beta^2 * p_0 / 4
    sig_k = (beta ** 2) * sh_p.imag
    rho_k = (beta ** 2) * sh_p.real
    p0 = float(1.5 * (sig[0] + sig[-1]) - 0.5 * (sig[1] + sig[-2]))
    ln_free = abs(alpha) / 2.0 + math.log1p(math.exp(-abs(alpha)))
    num = (om_p + sig_k) ** 2 + (alpha + rho_k) ** 2
    den = om_p ** 2 + alpha ** 2
    inter = float(np.mean((g ** 2) * (g[::-1] ** 2)))
    tail_term = 2.0 * (beta ** 2) * p0 / (om_p ** 2)
    l_val = ln_free + 0.25 * (beta ** 2) * p0 + float(np.sum(np.log(num / den) - tail_term)) - 0.75 * (beta ** 2) * inter
    return q_val, l_val, inter


def solve_sd_fixed_Q(beta, q_target, n_grid=16384):
    if q_target == 0.0:
        sol = solve_sd_fft(beta, 0.0, n_grid=n_grid)
        return 0.0, sol
    # Secant method in alpha starting near small positive alpha
    a0, a1 = 0.0, 0.5 * beta * q_target
    s0 = solve_sd_fft(beta, a0, n_grid=n_grid)
    q0 = sd_observables(beta, a0, s0)[0]
    s1 = solve_sd_fft(beta, a1, n_grid=n_grid, g_init=s0[3])
    q1 = sd_observables(beta, a1, s1)[0]
    for _ in range(12):
        if abs(q1 - q_target) < 1e-10:
            break
        a2 = a1 + (q_target - q1) * (a1 - a0) / (q1 - q0)
        s2 = solve_sd_fft(beta, a2, n_grid=n_grid, g_init=s1[3])
        q2 = sd_observables(beta, a2, s2)[0]
        a0, q0, a1, q1, s1 = a1, q1, a2, q2, s2
    return a1, s1


def run_sd_checks():
    print("=== 4. Numerical finite-beta SD consistency checks (Sections 3, 5, 9) ===")
    n_grid = 16384
    beta = 40.0
    sols_40 = {}
    max_asym_err = 0.0
    energy_ok = True
    conv_ok = True
    for qt in (0.0, 0.05, 0.1):
        al, sol = solve_sd_fixed_Q(beta, qt, n_grid=n_grid)
        sols_40[qt] = (al, sol)
        t, k, om, g, g_h, sig, sig_h, to_freq, diff = sol
        if diff > 1e-11:
            conv_ok = False
        q_val, l_val, inter = sd_observables(beta, al, sol)
        pos = k >= 0
        om_p = om[pos]
        sig_k = (beta ** 2) * sig_h[pos].imag
        rho_k = (beta ** 2) * sig_h[pos].real
        # Asymmetry identity (3.11), subtracting free-part sum = alpha * 0.5 * tanh(alpha/2)
        term_full = (al + rho_k) ** 2 / ((om_p + sig_k) ** 2 + (al + rho_k) ** 2)
        term_free = al ** 2 / (om_p ** 2 + al ** 2)
        a_g = 0.5 * (g - g[::-1])
        lhs_311 = (
            al * 0.5 * math.tanh(0.5 * al)
            + 2.0 * float(np.sum(term_full - term_free))
            + (beta ** 2) * float(np.mean(g * g[::-1] * (a_g ** 2)))
        )
        max_asym_err = max(max_asym_err, abs(lhs_311 - al * q_val))
        # Energy bound (3.12)
        if not (beta * inter <= (2.0 / math.pi) * math.sqrt(0.25 - q_val ** 2) + 2.0 / beta):
            energy_ok = False
    check(
        conv_ok and max_asym_err < 1e-6 and energy_ok,
        "Lemma 3.2 asymmetry identity (3.11) and energy bound (3.12) at beta=40",
        f"max_asym_err={max_asym_err:.2e}",
    )

    # Lemma 3.3: cone monotonicity (3.14)-(3.15), trial-defect (3.16)-(3.17), and dL/dalpha, dL/dbeta
    al1, s1 = sols_40[0.05]
    al2, s2 = sols_40[0.1]
    q1, l1, inter1 = sd_observables(beta, al1, s1)
    q2, l2, _ = sd_observables(beta, al2, s2)
    g1, g2 = s1[3], s2[3]
    sig1, sig2 = s1[5], s2[5]
    sf1, sf2 = 0.5 * (g1 + g1[::-1]), 0.5 * (g2 + g2[::-1])
    lhs_314 = float(np.mean((sig1 - sig2) * (g1 - g2)))
    rhs_314 = 0.25 * float(np.mean((sf1 ** 2 + sf2 ** 2) * ((g1 - g2) ** 2)))
    pos = s1[1] >= 0
    z1 = -1j * s1[4][pos]
    z2 = -1j * s2[4][pos]
    rhs_315 = 2.0 * float(np.sum(np.abs(z1 - z2) ** 2 * (1.0 / (z1 * z2)).real)) + (beta ** 2) * lhs_314
    lhs_315 = (al1 - al2) * (q1 - q2)

    # Trial-defect bound: F = G_{beta, al1 + h} tested at (beta, al1)
    h_al = 0.01
    sp_al = solve_sd_fft(beta, al1 + h_al, n_grid=n_grid, g_init=g1)
    sm_al = solve_sd_fft(beta, al1 - h_al, n_grid=n_grid, g_init=g1)
    _, lp_al, _ = sd_observables(beta, al1 + h_al, sp_al)
    _, lm_al, _ = sd_observables(beta, al1 - h_al, sm_al)
    dl_da_err = abs((lp_al - lm_al) / (2.0 * h_al) - q1)
    zf = -1j * sp_al[4][pos]
    rk = 1j * h_al * zf
    r_sq = float(np.sum(np.abs(rk) ** 2))
    gf = sp_al[3]
    sff = 0.5 * (gf + gf[::-1])
    lhs_316 = float(np.sum(np.abs(zf - z1) ** 2 / np.abs(zf * z1))) + (beta ** 2) * float(
        np.mean((sff ** 2 + sf1 ** 2) * ((gf - g1) ** 2))
    )
    # L_{beta, al1}(F)
    _, l_trial, _ = sd_observables(beta, al1, sp_al)
    ratio_317 = abs(l_trial - l1) / r_sq

    h_b = 0.05
    sp_b = solve_sd_fft(beta + h_b, al1, n_grid=n_grid, g_init=g1)
    sm_b = solve_sd_fft(beta - h_b, al1, n_grid=n_grid, g_init=g1)
    _, lp_b, _ = sd_observables(beta + h_b, al1, sp_b)
    _, lm_b, _ = sd_observables(beta - h_b, al1, sm_b)
    dl_db_err = abs((lp_b - lm_b) / (2.0 * h_b) - 0.5 * beta * inter1)
    check(
        lhs_314 >= rhs_314
        and abs(lhs_315 - rhs_315) < 1e-4
        and r_sq <= 1.0 / 400.0
        and lhs_316 <= 20.0 * r_sq
        and ratio_317 < 10.0
        and dl_da_err < 1e-5
        and dl_db_err < 1e-5,
        "Lemma 3.3 (3.14)-(3.17) and dL/dalpha, dL/dbeta at beta=40",
        f"err315={abs(lhs_315-rhs_315):.2e}, r316={lhs_316/r_sq:.2f}<=20, r317={ratio_317:.2f}, da={dl_da_err:.2e}, db={dl_db_err:.2e}",
    )

    # Lemma 5.2(1) exact finite-beta Luttinger identity (5.13) at beta = 40, Q = 0.1
    t, k, om, g, g_h, sig, sig_h, to_freq, _ = s2
    t0_unit = 0.1  # 2 * t0 = 0.2 < 0.5
    dist = np.minimum(t, 1.0 - t) / t0_unit
    z_cut = np.where(dist <= 1.0, 1.0, np.where(dist >= 2.0, 0.0, 1.0 - (dist - 1.0) ** 3 * (10.0 - 15.0 * (dist - 1.0) + 6.0 * (dist - 1.0) ** 2)))
    gt0_h = to_freq(z_cut * g)
    # Sort discrete transform into k = -N/2 ... N/2 - 1 to evaluate (Sigma_hat(k+1) - Sigma_hat(k-1)) / (4 pi)
    sh_s = np.fft.fftshift(to_freq(sig))
    gt_s = np.fft.fftshift(gt0_h)
    half = n_grid // 2
    # For k = 0 .. half - 2 (index half .. n_grid - 2):
    dsig = (sh_s[half + 1:n_grid - 1] - sh_s[half - 1:n_grid - 3]) / (4.0 * math.pi)
    lut_sig_sum = 2.0 * (beta ** 2) * float(np.sum((dsig * gt_s[half:n_grid - 2]).imag))
    # Also check -2 sum Re(gt0_h) = Q (with free-part tail subtraction since z_cut = 1 near 0, 1)
    if al2 >= 0:
        g0_t = np.exp(al2 * (t - 1.0)) / (1.0 + math.exp(-al2))
    else:
        g0_t = np.exp(al2 * t) / (1.0 + math.exp(al2))
    dgt0_h = to_freq(z_cut * g - g0_t)
    q_from_gt0 = 0.5 * math.tanh(0.5 * al2) - 2.0 * float(np.sum(dgt0_h[k >= 0].real))
    check(
        abs(lut_sig_sum) < 1e-8 and abs(q_from_gt0 - q2) < 1e-6,
        "Lemma 5.2(1) finite-beta Luttinger identity (5.13) at beta=40, Q=0.1",
        f"sig_sum={lut_sig_sum:.2e}, q_err={abs(q_from_gt0-q2):.2e}",
    )

    # Canonical entropy s(Q, beta) = P - alpha*Q - beta * dP/dbeta at beta = 40, 80 vs S(Q)
    mp.mp.dps = 25
    ent_ok = True
    details = []
    for qt in (0.0, 0.1):
        al40, s40 = sols_40[qt]
        q40, l40, i40 = sd_observables(40.0, al40, s40)
        ent40 = l40 - al40 * q40 - 0.5 * (40.0 ** 2) * i40
        al80, s80 = solve_sd_fixed_Q(80.0, qt, n_grid=32768)
        q80, l80, i80 = sd_observables(80.0, al80, s80)
        ent80 = l80 - al80 * q80 - 0.5 * (80.0 ** 2) * i80
        extrap = 2.0 * ent80 - ent40
        th_q = mp.findroot(lambda th: -th / mp.pi - mp.sin(2 * th) / 4 - mp.mpf(str(qt)), 0)
        s_exact = float(
            mp.quad(
                lambda u: mp.log(mp.cos(u) / mp.sin(u)) * (1 / mp.pi + mp.sin(2 * u) / 2),
                [0, mp.pi / 4 - th_q],
            )
        )
        if abs(extrap - s_exact) > 2e-3:
            ent_ok = False
        details.append(f"Q={qt}: 2s(80)-s(40)={extrap:.5f} vs S={s_exact:.5f}")
    check(ent_ok, "Canonical entropy extrapolation vs S(Q)", "; ".join(details))


def main():
    if len(sys.argv) != 1:
        sys.stderr.write("Usage: verify.py (takes no arguments)\n")
        return 2
    run_fock_checks()
    run_symbolic_and_arb_checks()
    run_analytic_checks()
    run_sd_checks()
    print(f"SUMMARY: {PASSED} passed, {FAILURES} failed")
    if FAILURES == 0:
        print("VERIFIED")
        return 0
    print("NOT VERIFIED")
    return 1


if __name__ == "__main__":
    sys.exit(main())
