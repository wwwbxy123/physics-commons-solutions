"""Rigorous computer-assisted verifier for PC-90591 (Kuramoto-Sivashinsky, L = 22).

Verifies all three milestones for the periodic, real, mean-zero
Kuramoto-Sivashinsky PDE

    u_t + u u_x + u_xx + u_xxxx = 0,   u(t, x + 22) = u(t, x),

using python-flint arbitrary-precision ball arithmetic (arb / arb_mat):
  - Milestone 1: a certified relative periodic orbit (1D-unstable covering
    relation, tightened enclosures of T and ell, and minimal O(2)-relative period).
  - Milestones 2 and 3: a homoclinic chain of 1D-unstable covering relations
    H_0 => N_0 and H_1 => N_1 => ... => N_m => N_0 (with disjoint sub-strips
    H_0, H_1 subset N_0) for O(2)-reduced Poincare maps, O(2) reflection
    separation on N_0 and its incoming crossing windows, and the explicit
    topological-entropy lower bound exp(-c T_0^+) + exp(-c T_1^+) > 1, giving
    h_top(phi_1|_K) >= c on a compact strictly flow-invariant set K subset L^2_0.

All floating-point computation is isolated in oracle.py, which supplies only
untrusted candidate Chebyshev polynomial coefficients. Every witness value is
converted to an exact finite arb number; all PDE defects, substep jumps,
section-basis inverses, tail bounds, Poincare-section crossings, covering
inequalities, separation bounds, and entropy inequalities are verified in arb.
"""
import argparse
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
import hashlib
import importlib.util
import json
import math
import os
import re
import sys
import time

import flint
from flint import arb, arb_mat, ctx


class VerificationError(Exception):
    """Raised whenever any input check or rigorous inequality fails."""


def require(cond, msg):
    if not cond:
        raise VerificationError(msg)


def _load_oracle():
    here = os.path.dirname(os.path.abspath(__file__))
    path = os.path.join(here, "oracle.py")
    require(os.path.isfile(path), "missing oracle.py beside verify.py")
    with open(path, "rb") as f:
        sha = hashlib.sha256(f.read()).hexdigest()
    spec = importlib.util.spec_from_file_location("ks22_oracle", path)
    require(spec is not None and spec.loader is not None, "cannot load oracle.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod, sha


_INT_RE = re.compile(r"^(0|-?[1-9][0-9]*)$")


def _parse_int(val, name):
    if isinstance(val, bool):
        raise VerificationError(f"{name} must be an integer, not bool")
    if isinstance(val, int):
        return val
    if isinstance(val, str) and _INT_RE.match(val):
        return int(val)
    raise VerificationError(f"{name} is not a strict integer")


def _parse_rat(val, name):
    require(isinstance(val, list) and len(val) == 2, f"{name} must be [num, den]")
    num = _parse_int(val[0], f"{name}[0]")
    den = _parse_int(val[1], f"{name}[1]")
    require(den > 0, f"{name} denominator must be positive")
    return Fraction(num, den)


def _reject_json_num(tok):
    raise VerificationError(f"non-integer numeric literal forbidden in certificate: {tok}")


def _reject_dup_keys(pairs):
    d = {}
    for k, v in pairs:
        if k in d:
            raise VerificationError(f"duplicate JSON key: {k}")
        d[k] = v
    return d


def _check_keys(obj, expected, name):
    require(isinstance(obj, dict), f"{name} must be a JSON object")
    require(
        set(obj.keys()) == expected,
        f"{name} key mismatch: missing={sorted(expected - set(obj.keys()))}, "
        f"extra={sorted(set(obj.keys()) - expected)}",
    )


def arb_rat(fr):
    return arb(fr.numerator) / arb(fr.denominator)


def sym_ball(r):
    ru = r.upper()
    require(ru.is_finite() and ru >= 0, "sym_ball requires finite nonnegative radius")
    return (-ru).union(ru)


def abs_ub(x):
    u = abs(x).upper()
    require(u.is_finite(), "non-finite arb in abs_ub")
    return u


def require_mat_finite(mat, msg):
    nr, nc = mat.nrows(), mat.ncols()
    for i in range(nr):
        for j in range(nc):
            if not mat[i, j].is_finite():
                raise VerificationError(msg)


def exact_arb_mat(rows, nr, nc):
    require(isinstance(rows, list) and len(rows) == nr, "witness matrix row count mismatch")
    isfin = math.isfinite
    for row in rows:
        require(isinstance(row, list) and len(row) == nc, "witness matrix col count mismatch")
        for v in row:
            tv = type(v)
            if tv.__module__ != "builtins" or tv.__name__ not in ("int", "float") or not isfin(v):
                raise VerificationError("witness matrix contains invalid or non-finite entry")
    return arb_mat(rows)


def arb_to_str(x):
    return x.mid().str(20, radius=False)


def cheb_deriv_mat(p):
    rows = [[arb(0)] * (p + 1) for _ in range(p + 1)]
    for l in range(1, p + 1):
        b = [0] * (p + 2)
        for r in range(l - 1, 0, -1):
            b[r] = b[r + 2] + (2 * (r + 1) if r + 1 == l else 0)
        require(b[2] % 2 == 0, "internal parity error in cheb_deriv_mat")
        rows[0][l] = arb(b[2] // 2 + (1 if l == 1 else 0))
        for r in range(1, p):
            rows[r][l] = arb(b[r])
    return arb_mat(rows)


def cheb_gauss_eval_mat(Nc, p):
    den = arb(2 * Nc)
    rows = []
    for m in range(Nc):
        tm = 2 * m + 1
        row = [arb(1)]
        for j in range(1, p + 1):
            row.append((arb(j * tm) / den).cos_pi())
        rows.append(row)
    return arb_mat(rows)


class KSContext:
    """Precomputed rigorous constants and Chebyshev/grid tables for KS at L = 22."""

    def __init__(self, K, M, M_psi, nu_fr):
        require(6 <= K <= M_psi <= M, "require 6 <= K <= M_psi <= M")
        require(nu_fr > 1, "require nu > 1")
        require(Fraction(K + 2, K + 1) <= nu_fr, "require (K+2)/(K+1) <= nu")
        self.L = 22
        self.K = K
        self.M = M
        self.M_psi = M_psi
        self.nu_fr = nu_fr
        self.nu = arb_rat(nu_fr)
        self.pi = arb.pi()
        self.sqrt2 = arb(2).sqrt()
        self.inv_sqrt2 = arb(1) / self.sqrt2
        self.q1 = self.pi / arb(11)

        kmax = 2 * M
        self.q = [arb(0)] + [self.q1 * arb(k) for k in range(1, kmax + 1)]
        self.lam = [arb(0)] + [self.q[k] ** 2 - self.q[k] ** 4 for k in range(1, kmax + 1)]
        self.abs_lam = [arb(0)] + [(-self.lam[k]) if k >= 4 else abs(self.lam[k]) for k in range(1, kmax + 1)]
        for k in range(K + 1, kmax + 1):
            require(self.lam[k] < 0, f"expected lam[{k}] < 0")
        self.nu_pow = [arb(1)]
        for _ in range(kmax):
            self.nu_pow.append(self.nu_pow[-1] * self.nu)
        self.nu_inv_kp1 = arb(1) / self.nu_pow[K + 1]

        s = arb(0)
        for k in range(1, K + 1):
            s += self.nu_pow[k] ** 2
        self.C_L_nu = (arb(2) * s).sqrt().upper()
        self.Cp_H_nu = (self.q[K + 1] * self.nu_inv_kp1).upper()

        self.q_star = self.q[K + 1]
        require(self.q_star > 1, "require q_{K+1} > 1")
        self.gamma = arb(1) - arb(1) / (self.q_star ** 2)
        self.gamma_half = self.gamma / arb(2)
        self.abs_lam_star = self.abs_lam[K + 1]
        self.mu_H = self.abs_lam_star / arb(2)
        self.c_IK = (arb(4) / arb(3)) * (arb(-1) / arb(4)).exp()

        self.Nx = 128
        self.half_dx = arb(self.L) / arb(2 * self.Nx)
        gu_rows = []
        gux_rows = []
        den = arb(self.Nx)
        for j in range(self.Nx):
            ru = [arb(0)] * (2 * M)
            rux = [arb(0)] * (2 * M)
            for k in range(1, M + 1):
                arg = arb(2 * k * j) / den
                cs = arg.cos_pi()
                sn = arg.sin_pi()
                ru[k - 1] = arb(2) * cs
                ru[M + k - 1] = -arb(2) * sn
                tq = arb(2) * self.q[k]
                rux[k - 1] = -tq * sn
                rux[M + k - 1] = -tq * cs
            gu_rows.append(ru)
            gux_rows.append(rux)
        self.G_u = arb_mat(gu_rows)
        self.G_ux = arb_mat(gux_rows)

        self._cheb_cache = {}
        self._dmat_cache = {}
        self._end_cache = {}

    def I_K(self, h, half=False):
        gam = self.gamma_half if half else self.gamma
        q3 = self.q_star ** 3
        q4 = self.q_star ** 4
        tau_star = arb(1) / (arb(4) * gam * q4)
        if h <= tau_star:
            val = self.c_IK * ((arb(4) * gam) ** (arb(-1) / arb(4))) * (h ** (arb(3) / arb(4)))
        elif h >= tau_star:
            val = (self.c_IK - (-gam * q4 * h).exp()) / (gam * q3)
        else:
            hu = h.upper()
            v1 = self.c_IK * ((arb(4) * gam) ** (arb(-1) / arb(4))) * (hu ** (arb(3) / arb(4)))
            v2 = (self.c_IK - (-gam * q4 * hu).exp()) / (gam * q3)
            val = v1.max(v2)
        u = val.upper()
        require(u.is_finite() and u > 0, "invalid I_K bound")
        return u

    def dmat(self, p):
        if p not in self._dmat_cache:
            self._dmat_cache[p] = cheb_deriv_mat(p)
        return self._dmat_cache[p]

    def eval_pair(self, Nc, p):
        key = (Nc, p)
        if key not in self._cheb_cache:
            T = cheb_gauss_eval_mat(Nc, p)
            Td = T * self.dmat(p)
            self._cheb_cache[key] = (T, Td)
        return self._cheb_cache[key]

    def end_vecs(self, p):
        if p not in self._end_cache:
            em = arb_mat([[arb(1 if j % 2 == 0 else -1) for j in range(p + 1)]])
            ep = arb_mat([[arb(1) for _ in range(p + 1)]])
            self._end_cache[p] = (em, ep)
        return self._end_cache[p]


def build_conv_mat_arb(kc, ar, ai, M_psi):
    M = len(ar)
    zero = arb(0)
    fr = [zero] * (2 * M + 1)
    fi = [zero] * (2 * M + 1)
    for j in range(1, M + 1):
        rj = ar[j - 1]
        ij = ai[j - 1]
        fr[M + j] = rj
        fi[M + j] = ij
        fr[M - j] = rj
        fi[M - j] = -ij
    q = kc.q
    n2 = 2 * M_psi
    rows = [None] * n2
    for k in range(1, M_psi + 1):
        qk = q[k]
        mqk = -qk
        rr = [zero] * n2
        ri = [zero] * n2
        km = k + M
        for m in range(1, M_psi + 1):
            im = km - m
            ip = km + m
            alr = fr[im]
            ali = fi[im]
            if ip <= 2 * M:
                ber = fr[ip]
                bei = fi[ip]
                rr[m - 1] = mqk * (ali + bei)
                rr[M_psi + m - 1] = mqk * (alr - ber)
                ri[m - 1] = qk * (alr + ber)
                ri[M_psi + m - 1] = qk * (bei - ali)
            else:
                rr[m - 1] = mqk * ali
                rr[M_psi + m - 1] = mqk * alr
                ri[m - 1] = qk * alr
                ri[M_psi + m - 1] = -qk * ali
        rows[k - 1] = rr
        rows[M_psi + k - 1] = ri
    return arb_mat(rows)


def build_B_minus_L_arb(kc, ar, ai, M_psi):
    B = build_conv_mat_arb(kc, ar, ai, M_psi)
    lam = kc.lam
    for k in range(1, M_psi + 1):
        lk = lam[k]
        B[k - 1, k - 1] = B[k - 1, k - 1] - lk
        B[M_psi + k - 1, M_psi + k - 1] = B[M_psi + k - 1, M_psi + k - 1] - lk
    return B


def verify_substep(kc, h_fr, cu_re_w, cu_im_w, cpsi_w,
                   u_prev_re, u_prev_im, psi_prev_mat,
                   zeta, eps_L, rho_2, rho_nu, need_window=False):
    K, M, Mp = kc.K, kc.M, kc.M_psi
    d = 2 * K
    h = arb_rat(h_fr)
    require(h > 0, "substep h must be positive")
    two_over_h = arb(2) / h

    require(isinstance(cu_re_w, list) and len(cu_re_w) >= 2, "invalid cu_re witness")
    p_u = len(cu_re_w) - 1
    Cu_re = exact_arb_mat(cu_re_w, p_u + 1, M)
    Cu_im = exact_arb_mat(cu_im_w, p_u + 1, M)
    Cu = exact_arb_mat([cu_re_w[j] + cu_im_w[j] for j in range(p_u + 1)], p_u + 1, 2 * M)

    require(isinstance(cpsi_w, list) and len(cpsi_w) >= 2, "invalid cpsi witness")
    p_p = len(cpsi_w) - 1
    two_Mp = 2 * Mp
    n_flat = two_Mp * d
    flat_rows = []
    for j in range(p_p + 1):
        sl = cpsi_w[j]
        require(isinstance(sl, list) and len(sl) == two_Mp, "cpsi shape mismatch (rows)")
        fr = []
        for row in sl:
            require(isinstance(row, list) and len(row) == d, "cpsi shape mismatch (cols)")
            fr.extend(row)
        flat_rows.append(fr)
    Cpsi_flat = exact_arb_mat(flat_rows, p_p + 1, n_flat)

    em_u, ep_u = kc.end_vecs(p_u)
    u0_mat = em_u * Cu
    u1_mat = ep_u * Cu
    u0_re = [u0_mat[0, k] for k in range(M)]
    u0_im = [u0_mat[0, M + k] for k in range(M)]
    u1_re = [u1_mat[0, k] for k in range(M)]
    u1_im = [u1_mat[0, M + k] for k in range(M)]

    em_p, ep_p = kc.end_vecs(p_p)
    psi0_mat = arb_mat(two_Mp, d, (em_p * Cpsi_flat).entries())
    psi1_mat = arb_mat(two_Mp, d, (ep_p * Cpsi_flat).entries())

    zero = arb(0)
    ju_L2 = zero
    ju_H2 = zero
    ju_Hnu = zero
    for k in range(1, M + 1):
        dr = abs_ub(u_prev_re[k - 1] - u0_re[k - 1])
        di = abs_ub(u_prev_im[k - 1] - u0_im[k - 1])
        d2 = dr * dr + di * di
        if k <= K:
            ju_L2 += d2
        else:
            ju_H2 += d2
            ju_Hnu += kc.nu_pow[k] * d2.sqrt()
    eps_L_in = (eps_L + (arb(2) * ju_L2).sqrt()).upper()
    rho_2_in = (rho_2 + (arb(2) * ju_H2).sqrt()).upper()
    rho_nu_in = (rho_nu + arb(2) * ju_Hnu).upper()

    jp_L = zero
    jp_H2 = zero
    jp_Hnu = zero
    for r in range(d):
        zr = zeta[r]
        if zr == 0:
            continue
        sL = zero
        sH = zero
        sN = zero
        for k in range(1, Mp + 1):
            dr = abs_ub(psi_prev_mat[k - 1, r] - psi0_mat[k - 1, r])
            di = abs_ub(psi_prev_mat[Mp + k - 1, r] - psi0_mat[Mp + k - 1, r])
            d2 = dr * dr + di * di
            if k <= K:
                sL += d2
            else:
                sH += d2
                sN += kc.nu_pow[k] * d2.sqrt()
        jp_L += zr * (arb(2) * sL).sqrt()
        jp_H2 += zr * (arb(2) * sH).sqrt()
        jp_Hnu += zr * arb(2) * sN
    eps_L_in = (eps_L_in + jp_L).upper()
    rho_2_in = (rho_2_in + jp_H2).upper()
    rho_nu_in = (rho_nu_in + jp_Hnu).upper()

    Ub = [zero] * (M + 1)
    Uvar = [zero] * (M + 1)
    for k in range(1, M + 1):
        c0r = abs_ub(Cu_re[0, k - 1])
        c0i = abs_ub(Cu_im[0, k - 1])
        s0 = (c0r * c0r + c0i * c0i).sqrt()
        sv = zero
        for j in range(1, p_u + 1):
            cr = abs_ub(Cu_re[j, k - 1])
            ci = abs_ub(Cu_im[j, k - 1])
            sv += (cr * cr + ci * ci).sqrt()
        Uvar[k] = sv.upper()
        Ub[k] = (s0 + sv).upper()

    cpsi_ent = Cpsi_flat.entries()
    Vb = [zero] * (Mp + 1)
    for k in range(Mp):
        ir = k * d
        ii = (Mp + k) * d
        vk = zero
        for r in range(d):
            zr = zeta[r]
            if zr == 0:
                continue
            sr = zero
            si = zero
            for j in range(p_p + 1):
                off = j * n_flat
                sr += abs(cpsi_ent[off + ir + r])
                si += abs(cpsi_ent[off + ii + r])
            vk += zr * (sr * sr + si * si).upper().sqrt()
        vku = vk.upper()
        require(vku.is_finite() and vku >= 0, "invalid Vb")
        Vb[k + 1] = vku

    # Defect d_u (degree <= 2*p_u)
    Pu = 2 * p_u
    Ncu = Pu + 1
    Tu, Tdu = kc.eval_pair(Ncu, p_u)
    Un = Tu * Cu
    Udn = (Tdu * Cu) * two_over_h
    du_acc = [zero] * (M + 1)
    q = kc.q
    lam = kc.lam
    half = arb(1) / arb(2)
    for m in range(Ncu):
        fr = [zero] * (2 * M + 1)
        fi = [zero] * (2 * M + 1)
        for k in range(1, M + 1):
            rk = Un[m, k - 1]
            ik = Un[m, M + k - 1]
            fr[M + k] = rk
            fi[M + k] = ik
            fr[M - k] = rk
            fi[M - k] = -ik
        for k in range(1, M + 1):
            cr = zero
            ci = zero
            top = k + 2 * M
            for idx in range(k, 2 * M + 1):
                jdx = top - idx
                ar1, ai1 = fr[idx], fi[idx]
                ar2, ai2 = fr[jdx], fi[jdx]
                cr += ar1 * ar2 - ai1 * ai2
                ci += ar1 * ai2 + ai1 * ar2
            hq = half * q[k]
            lk = lam[k]
            dr = Udn[m, k - 1] - lk * fr[M + k] - hq * ci
            di = Udn[m, M + k - 1] - lk * fi[M + k] + hq * cr
            du_acc[k] += dr * dr + di * di
    fac_u = arb(2 * Pu + 1) / arb(Pu + 1)
    du_2_sq = zero
    du_H_nu = zero
    for k in range(1, M + 1):
        dk2 = (fac_u * du_acc[k]).upper()
        require(dk2.is_finite() and dk2 >= 0, "invalid du_acc")
        du_2_sq += dk2
        if k > K:
            du_H_nu += kc.nu_pow[k] * dk2.sqrt() / kc.abs_lam[k]
    for k in range(M + 1, 2 * M + 1):
        s = zero
        for m in range(k - M, M + 1):
            s += Ub[k - m] * Ub[m]
        dk = half * q[k] * s
        du_2_sq += dk * dk
        du_H_nu += kc.nu_pow[k] * dk / kc.abs_lam[k]
    du_2 = (arb(2) * du_2_sq).sqrt().upper()
    du_H = (arb(2) * du_H_nu).upper()

    # Defect d_psi (degree <= p_u + p_p)
    Pp = p_u + p_p
    Ncp = Pp + 1
    Tu_p, _ = kc.eval_pair(Ncp, p_u)
    Tp, Tdp = kc.eval_pair(Ncp, p_p)
    Un_p = Tu_p * Cu
    psin_ent = (Tp * Cpsi_flat).entries()
    psidn_ent = ((Tdp * Cpsi_flat) * two_over_h).entries()
    dp_acc = [[zero] * d for _ in range(Mp)]
    for m in range(Ncp):
        ar = [Un_p[m, k] for k in range(M)]
        ai = [Un_p[m, M + k] for k in range(M)]
        Bm = build_B_minus_L_arb(kc, ar, ai, Mp)
        off = m * n_flat
        Pm = arb_mat(two_Mp, d, psin_ent[off:off + n_flat])
        Pdm = arb_mat(two_Mp, d, psidn_ent[off:off + n_flat])
        Dm_ent = (Pdm + Bm * Pm).entries()
        for k in range(Mp):
            row_acc = dp_acc[k]
            br = k * d
            bi = (Mp + k) * d
            for r in range(d):
                dr = Dm_ent[br + r]
                di = Dm_ent[bi + r]
                row_acc[r] += dr * dr + di * di
    fac_p = arb(2 * Pp + 1) / arb(Pp + 1)
    dp_2_in = zero
    dp_H_in = zero
    for r in range(d):
        zr = zeta[r]
        if zr == 0:
            continue
        s2 = zero
        sH = zero
        for k in range(1, Mp + 1):
            dk2 = (fac_p * dp_acc[k - 1][r]).upper()
            require(dk2.is_finite() and dk2 >= 0, "invalid dp_acc")
            s2 += dk2
            if k > K:
                sH += kc.nu_pow[k] * dk2.sqrt() / kc.abs_lam[k]
        dp_2_in += zr * (arb(2) * s2).sqrt()
        dp_H_in += zr * arb(2) * sH
    dp_tail_2_sq = zero
    dp_tail_H = zero
    for k in range(Mp + 1, M + Mp + 1):
        s = zero
        for m in range(1, Mp + 1):
            km = k - m
            if km <= M:
                w = Ub[km]
                if k + m <= M:
                    w += Ub[k + m]
                s += w * Vb[m]
        dk = q[k] * s
        dp_tail_2_sq += dk * dk
        dp_tail_H += kc.nu_pow[k] * dk / kc.abs_lam[k]
    dp_2 = (dp_2_in + (arb(2) * dp_tail_2_sq).sqrt()).upper()
    dp_H = (dp_H_in + arb(2) * dp_tail_H).upper()

    # Norms of v_bar and u_tilde
    V_inf = zero
    Vx_inf = zero
    Vx_2_sq = zero
    V_nu = zero
    for k in range(1, Mp + 1):
        vk = Vb[k]
        V_inf += vk
        Vx_inf += q[k] * vk
        Vx_2_sq += (q[k] * vk) ** 2
        V_nu += kc.nu_pow[k] * vk
    V_inf = (arb(2) * V_inf).upper()
    Vx_inf = (arb(2) * Vx_inf).upper()
    Vx_2 = (arb(2) * Vx_2_sq).sqrt().upper()
    V_nu = (arb(2) * V_nu).upper()

    c0_col = arb_mat([[Cu[0, i]] for i in range(2 * M)])
    u0_grid = kc.G_u * c0_col
    ux0_grid = kc.G_ux * c0_col
    g_u_max = zero
    g_ux_max = zero
    g_ux_neg = zero
    for j in range(kc.Nx):
        g_u_max = g_u_max.max(abs_ub(u0_grid[j, 0]))
        g_ux_max = g_ux_max.max(abs_ub(ux0_grid[j, 0]))
        g_ux_neg = g_ux_neg.max((-ux0_grid[j, 0]).upper())
    u0x_lip = zero
    u0xx_lip = zero
    u_tvar = zero
    ux_tvar = zero
    U_nu = zero
    for k in range(1, M + 1):
        c0k = (abs_ub(Cu_re[0, k - 1]) ** 2 + abs_ub(Cu_im[0, k - 1]) ** 2).sqrt()
        u0x_lip += q[k] * c0k
        u0xx_lip += (q[k] ** 2) * c0k
        u_tvar += Uvar[k]
        ux_tvar += q[k] * Uvar[k]
        U_nu += kc.nu_pow[k] * Ub[k]
    U_inf = (g_u_max + kc.half_dx * arb(2) * u0x_lip + arb(2) * u_tvar + V_inf).upper()
    Ux_inf = (g_ux_max + kc.half_dx * arb(2) * u0xx_lip + arb(2) * ux_tvar + Vx_inf).upper()
    Ux_neg = (g_ux_neg + kc.half_dx * arb(2) * u0xx_lip + arb(2) * ux_tvar + Vx_inf).upper()
    U_tilde_nu = (arb(2) * U_nu + V_nu).upper()

    # Estimate A (L^2)
    IK0 = kc.I_K(h, half=False)
    IKm = kc.I_K(h, half=True)
    delta_2 = (du_2 + dp_2 + V_inf * Vx_2).upper()
    delta_H = (du_H + dp_H + half * IK0 * V_nu * V_nu).upper()

    mu_0 = (arb(1) / arb(4) + half * (Ux_neg + kc.Cp_H_nu * rho_nu_in)).upper()
    require(mu_0 > 0, "expected mu_0 > 0")
    emu = (mu_0 * h).exp()
    expm1_over_mu = (mu_0 * h).expm1() / mu_0
    e_lam = (-kc.abs_lam_star * h).exp()
    free_fac = Ux_inf * (arb(1) - e_lam) / kc.abs_lam_star + (U_inf + kc.nu_inv_kp1 * rho_nu_in) * IK0
    E_tilde = (emu * eps_L_in + expm1_over_mu * delta_2 + emu * free_fac * rho_2_in).upper()
    require(E_tilde.is_finite() and E_tilde >= 0, "non-finite E_tilde")

    # Estimate B (X_nu tail bootstrap)
    kappa_0 = (IK0 * U_tilde_nu).upper()
    kappa_m = (IKm * U_tilde_nu).upper()
    require(kappa_m < 1, f"tail contraction failed: kappa_mu = {kappa_m}")
    require(kappa_0 < 1, f"tail contraction failed: kappa_0 = {kappa_0}")
    A_H = ((rho_nu_in / (arb(1) - kappa_m)) * (arb(1) + arb(1) / (arb(10) ** 12))
           + arb(1) / (arb(10) ** 40)).upper()
    require(rho_nu_in + kappa_m * A_H <= A_H, "A_H rounding check failed")
    c_wL = (kc.C_L_nu * E_tilde).upper()
    lin_H = (delta_H + kappa_0 * c_wL).upper()
    denom_0 = arb(1) - kappa_0
    B_cand = (lin_H + half * IK0 * (c_wL + A_H) ** 2) / denom_0
    for _ in range(4):
        B_cand = (lin_H + half * IK0 * (c_wL + A_H + B_cand) ** 2) / denom_0
    B_H = (B_cand * (arb(101) / arb(100)) + arb(1) / (arb(10) ** 30)).upper()
    require(B_H.is_finite() and B_H > 0, "B_H not finite/positive")
    rhs_B = lin_H + kappa_0 * B_H + half * IK0 * (c_wL + A_H + B_H) ** 2
    require(rhs_B < B_H, f"tail bootstrap failed: rhs_B={rhs_B} >= B_H={B_H}")

    rho_nu_out = (A_H * (-kc.mu_H * h).exp() + B_H).upper()
    rho_2_out = (e_lam * rho_2_in + E_tilde).min(kc.inv_sqrt2 * kc.nu_inv_kp1 * rho_nu_out).upper()

    w_mode_ub = (E_tilde * kc.inv_sqrt2).upper()
    a_iv_6 = []
    for k in range(1, 7):
        rad = (Uvar[k] + Vb[k] + w_mode_ub).upper()
        c0_abs = (Cu_re[0, k - 1] ** 2 + Cu_im[0, k - 1] ** 2).sqrt()
        a_iv_6.append(((c0_abs - rad).lower().max(zero), (c0_abs + rad).upper()))

    out = {
        "u1_re": u1_re, "u1_im": u1_im, "psi1": psi1_mat,
        "eps_L": E_tilde, "rho_2": rho_2_out, "rho_nu": rho_nu_out,
        "kappa_m": kappa_m, "mu_0": mu_0,
        "du_2": du_2, "dp_2": dp_2, "a_iv_6": a_iv_6,
        "E_tilde": E_tilde,
        "E_H_nu": (A_H + B_H).upper(),
        "E_H_2": (rho_2_in + E_tilde).min(kc.inv_sqrt2 * kc.nu_inv_kp1 * (A_H + B_H)).upper(),
    }
    if need_window:
        out.update({
            "h": h, "p_u": p_u, "p_p": p_p,
            "Cu": Cu, "Cpsi_flat": Cpsi_flat,
            "u0_re": u0_re, "u0_im": u0_im, "psi0": psi0_mat,
            "Uvar": Uvar, "Vb": Vb,
        })
    return out


def make_macro_substeps(H_fr, tail_tau_fr=None, is_first=False):
    pu0 = 10 if is_first else 6
    pu1 = 10 if is_first else 8
    graded = [
        (Fraction(1, 500), pu0, 14),
        (Fraction(3, 500), pu0, 14),
        (Fraction(3, 200), pu1, 14),
        (Fraction(7, 200), pu1, 14),
        (Fraction(9, 125), 10, 14),
    ]
    g_sum = sum(x[0] for x in graded)
    target = H_fr if tail_tau_fr is None else (H_fr - tail_tau_fr)
    require(target > g_sum, "macro step too short for graded substeps")
    rem = target - g_sum
    h_max = Fraction(9, 50)
    n_rem = (rem.numerator * h_max.denominator + rem.denominator * h_max.numerator - 1) // (
        rem.denominator * h_max.numerator
    )
    require(n_rem >= 1 and rem <= h_max * n_rem, "invalid n_rem")
    h_each = rem / n_rem
    steps = list(graded) + [(h_each, 12, 14)] * n_rem
    if tail_tau_fr is not None:
        if tail_tau_fr <= Fraction(1, 10000):
            deg = (4, 4)
        elif tail_tau_fr <= Fraction(1, 200):
            deg = (6, 8)
        else:
            deg = (10, 12)
        steps.append((tail_tau_fr, deg[0], deg[1]))
        steps.append((tail_tau_fr, deg[0], deg[1]))
        require(sum(x[0] for x in steps) == H_fr + tail_tau_fr, "final substep sum mismatch")
    else:
        require(sum(x[0] for x in steps) == H_fr, "substep sum mismatch")
    return steps


def row_l2_ub(mat, i):
    s = arb(0)
    nc = mat.ncols()
    for j in range(nc):
        u = abs_ub(mat[i, j])
        s += u * u
    return s.sqrt().upper()


def balls_row_ub(op_mat, balls):
    nr = op_mat.nrows()
    out = [arb(0)] * nr
    for A_mat, sig in balls:
        if sig == 0:
            continue
        MA = op_mat * A_mat
        for i in range(nr):
            out[i] += row_l2_ub(MA, i) * sig
    return [v.upper() for v in out]


def pad_I_to_psi(K, Mp):
    d = 2 * K
    zero = arb(0)
    rows = [[zero] * d for _ in range(2 * Mp)]
    for k in range(K):
        rows[k][k] = arb(1)
        rows[Mp + k][K + k] = arb(1)
    return arb_mat(rows)


def extract_low_psi(psi_mat, K, Mp):
    d = 2 * K
    rows = [[psi_mat[k, r] for r in range(d)] for k in range(K)]
    rows += [[psi_mat[Mp + k, r] for r in range(d)] for k in range(K)]
    return arb_mat(rows)


def rot_sym_mat(K, theta0, refl):
    zero = arb(0)
    rows = [[zero] * (2 * K) for _ in range(2 * K)]
    sr = arb(-1) if refl == 1 else arb(1)
    for k in range(1, K + 1):
        ang = arb(k) * theta0
        cs = ang.cos()
        sn = ang.sin()
        rows[k - 1][k - 1] = cs * sr
        rows[k - 1][K + k - 1] = -sn
        rows[K + k - 1][k - 1] = sn * sr
        rows[K + k - 1][K + k - 1] = cs
    return arb_mat(rows)


def rot_sym_vec(ar, ai, theta0, refl):
    br, bi = [], []
    sr = arb(-1) if refl == 1 else arb(1)
    for k in range(1, len(ar) + 1):
        ang = arb(k) * theta0
        cs = ang.cos()
        sn = ang.sin()
        xr = sr * ar[k - 1]
        xi = ai[k - 1]
        br.append(cs * xr - sn * xi)
        bi.append(sn * xr + cs * xi)
    return br, bi


def rhs_low_enclosure(kc, a_re_iv, a_im_iv, dH_nu, k_top):
    K, M = kc.K, kc.M
    zero = arb(0)
    fr = [zero] * (2 * M + 1)
    fi = [zero] * (2 * M + 1)
    ab = [zero] * (M + 1)
    for j in range(1, M + 1):
        fr[M + j] = a_re_iv[j - 1]
        fi[M + j] = a_im_iv[j - 1]
        fr[M - j] = a_re_iv[j - 1]
        fi[M - j] = -a_im_iv[j - 1]
        ab[j] = (abs_ub(a_re_iv[j - 1]) ** 2 + abs_ub(a_im_iv[j - 1]) ** 2).sqrt().upper()
    half = arb(1) / arb(2)
    f_re, f_im = [], []
    wH_l1 = (kc.nu_inv_kp1 * dH_nu).upper()
    for k in range(1, k_top + 1):
        cr = zero
        ci = zero
        top = k + 2 * M
        for idx in range(k, 2 * M + 1):
            jdx = top - idx
            cr += fr[idx] * fr[jdx] - fi[idx] * fi[jdx]
            ci += fr[idx] * fi[jdx] + fi[idx] * fr[jdx]
        cmax = zero
        for j in range(1, M + 1):
            if abs(k - j) > K or abs(k + j) > K:
                cmax = cmax.max(ab[j])
        hq = half * kc.q[k]
        eb = sym_ball((hq * (arb(2) * cmax * wH_l1 + wH_l1 * wH_l1)).upper())
        lk = kc.lam[k]
        # f_k = lam_k a_k - (i q_k / 2) (cr + i ci)
        f_re.append(lk * a_re_iv[k - 1] + hq * ci + eb)
        f_im.append(lk * a_im_iv[k - 1] - hq * cr + eb)
    return f_re, f_im


def substep_base_enclosure(kc, win):
    K, M, Mp = kc.K, kc.M, kc.M_psi
    Cu = win["Cu"]
    Uvar = win["Uvar"]
    Vb = win["Vb"]
    wL_ub = (win["E_tilde"] * kc.inv_sqrt2).upper()
    ar, ai = [], []
    for k in range(1, M + 1):
        rad = Uvar[k]
        if k <= Mp:
            rad = rad + Vb[k]
        if k <= K:
            rad = rad + wL_ub
        b = sym_ball(rad)
        ar.append(Cu[0, k - 1] + b)
        ai.append(Cu[0, M + k - 1] + b)
    return ar, ai


def parse_box(obj, K, M, name):
    _check_keys(obj, {"p_scale", "p_re", "p_im", "n_den", "n_num", "V_den", "V_num",
                      "r_u", "r_s", "rho2", "rhonu"}, name)
    d = 2 * K
    ds = d - 2
    p_scale = _parse_int(obj["p_scale"], f"{name}.p_scale")
    require(p_scale > 0, f"{name}.p_scale must be positive")
    require(isinstance(obj["p_re"], list) and isinstance(obj["p_im"], list), f"{name}.p must be lists")
    require(len(obj["p_re"]) == M and len(obj["p_im"]) == M, f"{name}.p length mismatch")
    p_re = [_parse_int(v, f"{name}.p_re") for v in obj["p_re"]]
    p_im = [_parse_int(v, f"{name}.p_im") for v in obj["p_im"]]
    require(p_im[0] == 0 and p_re[0] > 0, f"{name}.p must satisfy Im(a1)=0, Re(a1)>0")
    n_den = _parse_int(obj["n_den"], f"{name}.n_den")
    require(n_den > 0 and isinstance(obj["n_num"], list) and len(obj["n_num"]) == d, f"invalid {name}.n")
    n_int = [_parse_int(v, f"{name}.n_num") for v in obj["n_num"]]
    require(n_int[K] == 0 and any(v != 0 for v in n_int), f"invalid {name}.n (n[K]=0, nonzero)")
    V_den = _parse_int(obj["V_den"], f"{name}.V_den")
    require(V_den > 0 and isinstance(obj["V_num"], list) and len(obj["V_num"]) == d, f"invalid {name}.V")
    V_int = []
    for row in obj["V_num"]:
        require(isinstance(row, list) and len(row) == ds, f"invalid {name}.V col count")
        V_int.append([_parse_int(v, f"{name}.V_num") for v in row])
    for j in range(ds):
        require(V_int[K][j] == 0, f"{name}.V[K, {j}] != 0")
        require(sum(n_int[i] * V_int[i][j] for i in range(d)) == 0, f"{name}.n^T V[:, {j}] != 0")
    r_u = _parse_rat(obj["r_u"], f"{name}.r_u")
    r_s = _parse_rat(obj["r_s"], f"{name}.r_s")
    rho2 = _parse_rat(obj["rho2"], f"{name}.rho2")
    rhonu = _parse_rat(obj["rhonu"], f"{name}.rhonu")
    require(r_u > 0 and r_s > 0 and rho2 > 0 and rhonu > 0, f"{name} radii must be positive")
    return {
        "p_scale": p_scale, "p_re": p_re, "p_im": p_im,
        "n_den": n_den, "n_int": n_int, "V_den": V_den, "V_int": V_int,
        "r_u": r_u, "r_s": r_s, "rho2": rho2, "rhonu": rhonu,
    }


def build_box_arb(b, K, M, name):
    d = 2 * K
    ds = d - 2
    ps = arb(b["p_scale"])
    p_re = [arb(v) / ps for v in b["p_re"]]
    p_im = [arb(v) / ps for v in b["p_im"]]
    p_L = p_re[:K] + p_im[:K]
    nd = arb(b["n_den"])
    n_vec = [arb(v) / nd for v in b["n_int"]]
    vd = arb(b["V_den"])
    V_mat = arb_mat([[arb(b["V_int"][i][j]) / vd for j in range(ds)] for i in range(d)])
    vhat_rows = [
        [V_mat[i, j] for j in range(ds)] + [arb(1) if i == K else arb(0), n_vec[i]]
        for i in range(d)
    ]
    try:
        Vhat_inv = arb_mat(vhat_rows).inv()
    except Exception as exc:
        raise VerificationError(f"{name} V_hat not invertible: {exc}") from exc
    require_mat_finite(Vhat_inv, f"{name} V_hat^-1 non-finite")
    W_mat = arb_mat([[Vhat_inv[i, j] for j in range(d)] for i in range(ds)])
    r_u = arb_rat(b["r_u"])
    r_s = arb_rat(b["r_s"])
    z_full = [r_u.upper()] + [r_s.upper()] * (ds - 1)
    # Check Re(a_1) > 0 on entire box and compute r_L2 >= sup ||P_L(u - p)||_2
    rad_sq = arb(0)
    for i in range(d):
        ri = sum((abs_ub(V_mat[i, j]) * z_full[j] for j in range(ds)), arb(0))
        if i == 0:
            require(p_re[0] - ri > 0, f"{name}: Re(a_1) not strictly positive on box")
        rad_sq += ri * ri
    r_L2 = (arb(2) * rad_sq).sqrt().upper()
    return {
        "raw": b, "p_re": p_re, "p_im": p_im, "p_L": p_L,
        "n_int": b["n_int"], "n_vec": n_vec, "V": V_mat, "W": W_mat,
        "r_u": r_u, "r_s": r_s, "r_L2": r_L2,
    }


def parse_transition(obj, name):
    _check_keys(obj, {"src", "dst", "c_u", "h_u", "refl", "T0", "theta0", "tau_max", "n_macro"}, name)
    src = _parse_int(obj["src"], f"{name}.src")
    dst = _parse_int(obj["dst"], f"{name}.dst")
    c_u = _parse_rat(obj["c_u"], f"{name}.c_u")
    h_u = _parse_rat(obj["h_u"], f"{name}.h_u")
    refl = _parse_int(obj["refl"], f"{name}.refl")
    require(refl in (0, 1), f"{name}.refl must be 0 or 1")
    T0 = _parse_rat(obj["T0"], f"{name}.T0")
    theta0 = _parse_rat(obj["theta0"], f"{name}.theta0")
    tau_max = _parse_rat(obj["tau_max"], f"{name}.tau_max")
    n_macro = _parse_int(obj["n_macro"], f"{name}.n_macro")
    require(h_u > 0 and T0 > 0 and tau_max > 0 and T0 > tau_max and 2 <= n_macro <= 10000, f"invalid {name} params")
    return {
        "src": src, "dst": dst, "c_u": c_u, "h_u": h_u, "refl": refl,
        "T0": T0, "theta0": theta0, "tau_max": tau_max, "n_macro": n_macro,
    }


def verify_transition(kc, oracle, b_in_raw, b_out_raw, tr, label, rpo_claims=None):
    """Verify one 1D-unstable covering transition from sub-strip [c_u-h_u, c_u+h_u] of b_in to b_out."""
    t0_wall = time.monotonic()
    K, M, Mp = kc.K, kc.M, kc.M_psi
    d = 2 * K
    ds = d - 2
    b_in = build_box_arb(b_in_raw, K, M, f"{label}.in")
    b_out = build_box_arb(b_out_raw, K, M, f"{label}.out")

    c_u_fr = tr["c_u"]
    h_u_fr = tr["h_u"]
    require(c_u_fr - h_u_fr >= -b_in_raw["r_u"] and c_u_fr + h_u_fr <= b_in_raw["r_u"],
            f"{label}: sub-strip not contained in [-r_u, r_u]")
    refl = tr["refl"]
    T0_fr = tr["T0"]
    th0_fr = tr["theta0"]
    tau_fr = tr["tau_max"]
    n_macro = tr["n_macro"]
    H_fr = T0_fr / n_macro
    require(H_fr * n_macro == T0_fr, f"{label}: macro partition mismatch")

    c_u = arb_rat(c_u_fr)
    h_u = arb_rat(h_u_fr)
    V_in = b_in["V"]
    zeta0 = [h_u.upper()] + [b_in["r_s"].upper()] * (ds - 1)
    # Initial reference: p_in + c_u * V_in[:, 0]
    u_re = list(b_in["p_re"])
    u_im = list(b_in["p_im"])
    if c_u_fr != 0:
        for k in range(K):
            u_re[k] = u_re[k] + c_u * V_in[k, 0]
            u_im[k] = u_im[k] + c_u * V_in[K + k, 0]

    a0_iv_6 = None
    if rpo_claims is not None:
        require(refl == 0 and c_u_fr == 0 and h_u_fr == b_in_raw["r_u"], f"{label}: invalid RPO spec")
        a0_iv_6 = []
        for k in range(1, 7):
            rr = sum((abs_ub(V_in[k - 1, j]) * zeta0[j] for j in range(ds)), arb(0))
            ri = sum((abs_ub(V_in[K + k - 1, j]) * zeta0[j] for j in range(ds)), arb(0))
            rad = (rr * rr + ri * ri).sqrt().upper()
            c0 = (u_re[k - 1] ** 2 + u_im[k - 1] ** 2).sqrt()
            a0_iv_6.append(((c0 - rad).lower().max(arb(0)), (c0 + rad).upper()))

    I_d = arb_mat([[arb(1 if i == j else 0) for j in range(d)] for i in range(d)])
    psi_I = pad_I_to_psi(K, Mp)
    C = V_in
    balls = []
    rho_2 = arb_rat(b_in_raw["rho2"]).upper()
    rho_nu = arb_rat(b_in_raw["rhonu"]).upper()

    max_kappa_m = arb(0)
    max_mu_0 = arb(0)
    max_du_2 = arb(0)
    max_dp_2 = arb(0)
    total_sub = 0
    t_cur = Fraction(0)
    t_edge = Fraction(1, 5)
    sub_records = []
    win_minus = win_plus = None
    last_C = last_balls = last_zeta = None

    for jm in range(n_macro):
        is_last = (jm == n_macro - 1)
        steps = make_macro_substeps(H_fr, tail_tau_fr=(tau_fr if is_last else None), is_first=(jm == 0))
        b_ub = [arb(0)] * d
        for A_mat, sig in balls:
            if sig == 0:
                continue
            for r in range(d):
                b_ub[r] += row_l2_ub(A_mat, r) * sig
        zeta = [
            (b_ub[r] + sum((abs_ub(C[r, m]) * zeta0[m] for m in range(ds)), arb(0))).upper()
            for r in range(d)
        ]
        psi_prev = psi_I
        eps_L = arb(0)
        for js, (h_fr, p_u, p_p) in enumerate(steps):
            t_next = t_cur + h_fr
            is_wm = is_last and (js == len(steps) - 2)
            is_wp = is_last and (js == len(steps) - 1)
            near_edge = (rpo_claims is not None) and ((t_cur < t_edge) or (t_next > T0_fr - t_edge))
            need_win = is_wm or is_wp or near_edge

            a0_re_s = [arb_to_str(x) for x in u_re]
            a0_im_s = [arb_to_str(x) for x in u_im]
            psi0_s = [[arb_to_str(psi_prev[i, r]) for r in range(d)] for i in range(2 * Mp)]
            cu_re_w, cu_im_w, cpsi_w = oracle.make_substep_witness(
                a0_re_s, a0_im_s, psi0_s, h_fr.numerator, h_fr.denominator, p_u, p_p, M, Mp
            )
            res = verify_substep(
                kc, h_fr, cu_re_w, cu_im_w, cpsi_w,
                u_re, u_im, psi_prev, zeta, eps_L, rho_2, rho_nu,
                need_window=need_win,
            )
            u_re, u_im, psi_prev = res["u1_re"], res["u1_im"], res["psi1"]
            eps_L, rho_2, rho_nu = res["eps_L"], res["rho_2"], res["rho_nu"]
            max_kappa_m = max_kappa_m.max(res["kappa_m"])
            max_mu_0 = max_mu_0.max(res["mu_0"])
            max_du_2 = max_du_2.max(res["du_2"])
            max_dp_2 = max_dp_2.max(res["dp_2"])
            total_sub += 1
            if is_wm:
                require(t_next == T0_fr, f"{label}: win_minus end mismatch")
                win_minus = res
            if is_wp:
                require(t_next == T0_fr + tau_fr, f"{label}: win_plus end mismatch")
                win_plus = res
            if rpo_claims is not None:
                deriv_6 = None
                if near_edge:
                    ar_iv, ai_iv = substep_base_enclosure(kc, res)
                    fr_iv, fi_iv = rhs_low_enclosure(kc, ar_iv, ai_iv, res["E_H_nu"], 6)
                    deriv_6 = [arb(2) * (ar_iv[k] * fr_iv[k] + ai_iv[k] * fi_iv[k]) for k in range(6)]
                sub_records.append((t_cur, t_next, res["a_iv_6"], deriv_6))
            t_cur = t_next

        if is_last:
            last_C, last_balls, last_zeta = C, balls, zeta
            break

        G = extract_low_psi(psi_prev, K, Mp)
        C = G * C
        require_mat_finite(C, f"{label}: C non-finite at macro {jm}")
        new_balls = []
        for A_mat, sig in balls:
            GA = G * A_mat
            require_mat_finite(GA, f"{label}: GA non-finite at macro {jm}")
            new_balls.append((GA, sig))
        new_balls.append((I_d, (eps_L * kc.inv_sqrt2).upper()))
        balls = new_balls

        ph2 = arb(0)
        phnu = arb(0)
        for r in range(d):
            zr = zeta[r]
            if zr == 0:
                continue
            s2 = arb(0)
            sN = arb(0)
            for k in range(K + 1, Mp + 1):
                pr = abs_ub(psi_prev[k - 1, r])
                pi_ = abs_ub(psi_prev[Mp + k - 1, r])
                p2 = pr * pr + pi_ * pi_
                s2 += p2
                sN += kc.nu_pow[k] * p2.sqrt()
            ph2 += zr * (arb(2) * s2).sqrt()
            phnu += zr * arb(2) * sN
        rho_nu = (rho_nu + phnu).upper()
        rho_2 = (rho_2 + ph2).min(kc.inv_sqrt2 * kc.nu_inv_kp1 * rho_nu).upper()

    require(t_cur == T0_fr + tau_fr, f"{label}: total time mismatch")
    T0 = arb_rat(T0_fr)
    theta0 = arb_rat(th0_fr)
    tau_max = arb_rat(tau_fr)

    u0_re, u0_im, psi0 = win_minus["u1_re"], win_minus["u1_im"], win_minus["psi1"]
    G_end = extract_low_psi(psi0, K, Mp)
    C_end = G_end * last_C

    def u_derivs(win):
        Dm = kc.dmat(win["p_u"])
        sc = arb(2) / win["h"]
        C1 = (Dm * win["Cu"]) * sc
        C2 = (Dm * C1) * sc
        return C1, C2

    C1m, C2m = u_derivs(win_minus)
    C1p, C2p = u_derivs(win_plus)
    _, ep_m = kc.end_vecs(win_minus["p_u"])
    em_p, _ = kc.end_vecs(win_plus["p_u"])
    ud0_m = ep_m * C1m
    ud0_p = em_p * C1p
    ud0_re = [ud0_m[0, k] for k in range(M)]
    ud0_im = [ud0_m[0, M + k] for k in range(M)]

    def psi_deriv_var(win):
        pp = win["p_p"]
        C1 = (kc.dmat(pp) * win["Cpsi_flat"]) * (arb(2) / win["h"])
        out = [arb(0)] * (2 * Mp)
        for i in range(2 * Mp):
            base = i * d
            si = arb(0)
            for r in range(d):
                zr = last_zeta[r]
                if zr == 0:
                    continue
                sr = sum((abs_ub(C1[j, base + r]) for j in range(pp + 1)), arb(0))
                si += zr * sr
            out[i] = si.upper()
        return out

    pdv_m = psi_deriv_var(win_minus)
    pdv_p = psi_deriv_var(win_plus)

    wL_win_x = (win_minus["E_tilde"].max(win_plus["E_tilde"]) * kc.inv_sqrt2).upper()
    end_balls = [(G_end * A_mat, sig) for (A_mat, sig) in last_balls] + [(I_d, wL_win_x)]

    R_mat = rot_sym_mat(K, theta0, refl)
    b0_re, b0_im = rot_sym_vec(u0_re, u0_im, theta0, refl)
    f0_re, f0_im = rot_sym_vec(ud0_re, ud0_im, theta0, refl)
    b0_L = b0_re[:K] + b0_im[:K]
    f0_L = f0_re[:K] + f0_im[:K]
    x10, y10 = b0_re[0], b0_im[0]
    require(x10 > 0, f"{label}: Re(b0_1) must be positive")
    RC = R_mat * C_end
    r_ball_ub = balls_row_ub(R_mat, end_balls)

    n_int = b_out["n_int"]
    n_vec = b_out["n_vec"]
    p_out_L = b_out["p_L"]

    # Strict transversality on I_tau = I_- union I_+
    gdot_min = None
    for win in (win_minus, win_plus):
        ar_iv, ai_iv = substep_base_enclosure(kc, win)
        fr_iv, fi_iv = rhs_low_enclosure(kc, ar_iv, ai_iv, win["E_H_nu"], K)
        br_iv, bi_iv = rot_sym_vec(ar_iv[:K], ai_iv[:K], theta0, refl)
        bpr_iv, bpi_iv = rot_sym_vec(fr_iv, fi_iv, theta0, refl)
        require(br_iv[0] > 0, f"{label}: Re(b_tilde_1) <= 0 in transversality")
        dth_w = -(bi_iv[0] / br_iv[0]).atan()
        dth_dot = -(br_iv[0] * bpi_iv[0] - bi_iv[0] * bpr_iv[0]) / (br_iv[0] ** 2 + bi_iv[0] ** 2)
        gdot = arb(0)
        for k in range(1, K + 1):
            if n_int[k - 1] == 0 and n_int[K + k - 1] == 0:
                continue
            ang = arb(k) * dth_w
            cs, sn = ang.cos(), ang.sin()
            vr = bpr_iv[k - 1] - arb(k) * dth_dot * bi_iv[k - 1]
            vi = bpi_iv[k - 1] + arb(k) * dth_dot * br_iv[k - 1]
            gdot += n_vec[k - 1] * (cs * vr - sn * vi) + n_vec[K + k - 1] * (sn * vr + cs * vi)
        require(gdot > 0, f"{label}: transversality failed: gdot={gdot}")
        gdot_min = gdot.lower() if gdot_min is None else gdot_min.min(gdot.lower())

    t0_vec = [-arb(k) * b0_im[k - 1] for k in range(1, K + 1)] + [arb(k) * b0_re[k - 1] for k in range(1, K + 1)]
    S_lin = arb_mat([
        [(arb(1) if i == j else arb(0)) - (t0_vec[i] / x10 if j == K else arb(0)) for j in range(d)]
        for i in range(d)
    ])
    fs_col = S_lin * arb_mat([[f0_L[i]] for i in range(d)])
    fs = [fs_col[i, 0] for i in range(d)]
    alpha = sum((n_vec[i] * fs[i] for i in range(d)), arb(0))
    require(alpha > 0, f"{label}: alpha not positive: {alpha}")
    c0_vec = [(b0_L[i] - p_out_L[i]) - (y10 / x10) * t0_vec[i] for i in range(d)]
    c0_col = arb_mat([[c0_vec[i]] for i in range(d)])

    n_row = arb_mat([n_vec])
    nS = n_row * S_lin
    nSRC = nS * RC
    g_ball_ub = balls_row_ub(nS * R_mat, end_balls)[0]
    nc0 = (n_row * c0_col)[0, 0]
    nt0 = sum((n_vec[i] * t0_vec[i] for i in range(d)), arb(0))
    g_xi_ub = sum((abs_ub(nSRC[0, m]) * zeta0[m] for m in range(ds)), arb(0))

    def window_remainders(tb):
        ht2 = (tb * tb) / arb(2)
        rt_comp = [arb(0)] * d
        for is_im in (0, 1):
            for k in range(K):
                iu, ip, il = is_im * M + k, is_im * Mp + k, is_im * K + k
                c2m = sum((abs_ub(C2m[j, iu]) for j in range(win_minus["p_u"] + 1)), arb(0))
                c2p = sum((abs_ub(C2p[j, iu]) for j in range(win_plus["p_u"] + 1)), arb(0))
                rm = ht2 * c2m + tb * pdv_m[ip]
                uj = abs_ub((win_plus["u0_im"][k] - u0_im[k]) if is_im else (win_plus["u0_re"][k] - u0_re[k]))
                udj = abs_ub(ud0_p[0, iu] - ud0_m[0, iu])
                pj = sum((last_zeta[r] * abs_ub(win_plus["psi0"][ip, r] - psi0[ip, r]) for r in range(d)), arb(0))
                rp = uj + tb * udj + ht2 * c2p + pj + tb * pdv_p[ip]
                rt_comp[il] = rm.max(rp).upper()
        rt_rot = [sum((abs_ub(R_mat[i, j]) * rt_comp[j] for j in range(d)), arb(0)).upper() for i in range(d)]
        db = [
            (sum((abs_ub(RC[i, m]) * zeta0[m] for m in range(ds)), arb(0))
             + r_ball_ub[i] + tb * abs_ub(f0_L[i]) + rt_rot[i]).upper()
            for i in range(d)
        ]
        x1_iv = x10 + sym_ball(db[0])
        y1_iv = y10 + sym_ball(db[K])
        require(x1_iv > 0, f"{label}: Re(b_tilde_1) not > 0 on window")
        x1_lo = x1_iv.lower()
        y1_ub = abs_ub(y1_iv)
        dth_ub = abs_ub(-(y1_iv / x1_iv).atan())
        r_th = (y1_ub * db[0] / (x10 * x1_lo) + (y1_ub ** 3) / (arb(3) * (x1_lo ** 3))).upper()
        r_rot = [arb(0)] * d
        for k in range(1, K + 1):
            b0k = (abs_ub(b0_re[k - 1]) ** 2 + abs_ub(b0_im[k - 1]) ** 2).sqrt()
            dbk = (db[k - 1] ** 2 + db[K + k - 1] ** 2).sqrt()
            rk = (arb(k * k) * dth_ub * dth_ub * b0k / arb(2) + arb(k) * dth_ub * dbk).upper()
            r_rot[k - 1] = rk
            r_rot[K + k - 1] = rk
        g_err = (
            g_ball_ub
            + sum((abs_ub(nS[0, i]) * rt_rot[i] for i in range(d)), arb(0))
            + abs_ub(nt0) * r_th
            + sum((abs_ub(n_vec[i]) * r_rot[i] for i in range(d)), arb(0))
        ).upper()
        return rt_rot, db, dth_ub, r_th, r_rot, g_err

    # Pass 0 on full [-tau_max, tau_max]: verify bracket and compute r_win
    rt_rot, db0, dth0_ub, r_th, r_rot, g_err = window_remainders(tau_max)
    g_base = nc0 + sym_ball(g_xi_ub + g_err)
    require(g_base - tau_max * alpha < 0,
            f"{label}: g(T0-tau_max) not < 0: {g_base - tau_max * alpha} (g_xi={g_xi_ub.str(5)}, g_err={g_err.str(5)}, alpha={alpha.str(5)})")
    require(g_base + tau_max * alpha > 0,
            f"{label}: g(T0+tau_max) not > 0: {g_base + tau_max * alpha} (g_xi={g_xi_ub.str(5)}, g_err={g_err.str(5)}, alpha={alpha.str(5)})")
    tau_iv = -(g_base / alpha)
    require(tau_iv > -tau_max and tau_iv < tau_max, f"{label}: tau_iv not inside (-tau_max, tau_max)")

    # Uniform bound r_win >= sup_{t in I_tau} ||P_L(S_refl(u(t)) - p_out)||_2
    r_win_sq = arb(0)
    for k in range(1, K + 1):
        b0k = (abs_ub(b0_re[k - 1]) ** 2 + abs_ub(b0_im[k - 1]) ** 2).sqrt()
        dbk = (db0[k - 1] ** 2 + db0[K + k - 1] ** 2).sqrt()
        dr = abs_ub(b0_re[k - 1] - b_out["p_re"][k - 1])
        di = abs_ub(b0_im[k - 1] - b_out["p_im"][k - 1])
        dk = dbk + (dr * dr + di * di).sqrt() + arb(k) * dth0_ub * b0k
        r_win_sq += dk * dk
    r_win = (arb(2) * r_win_sq).sqrt().upper()

    # Pass 1: tighten remainders on [-tau_cross_ub, tau_cross_ub] (already proved to contain tau(u_0))
    tau_cross_ub = abs_ub(tau_iv)
    rt_rot, _, _, r_th, r_rot, g_err = window_remainders(tau_cross_ub)
    tau_iv = -((nc0 + sym_ball(g_xi_ub + g_err)) / alpha)
    require(tau_iv > -tau_max and tau_iv < tau_max, f"{label}: refined tau_iv out of window")
    tau_cross_ub = abs_ub(tau_iv).min(tau_cross_ub)
    mu_win = (tau_iv.lower() + tau_max).min(tau_max - tau_iv.upper()).lower()
    require(mu_win > 0, f"{label}: mu_win not positive")

    y1_xi_ub = sum((abs_ub(RC[K, m]) * zeta0[m] for m in range(ds)), arb(0))
    y1_cross = y10 + tau_iv * f0_L[K] + sym_ball(y1_xi_ub + r_ball_ub[K] + rt_rot[K])
    dth_cross_ub = abs_ub(-(y1_cross / x10) + sym_ball(r_th))

    # Affine enclosure in b_out coordinates
    Pi = arb_mat([
        [(arb(1) if i == j else arb(0)) - fs[i] * n_vec[j] / alpha for j in range(d)]
        for i in range(d)
    ])
    WPi = b_out["W"] * Pi
    WPiS = WPi * S_lin
    M_P = WPiS * RC
    y_ball_ub = balls_row_ub(WPiS * R_mat, end_balls)
    y_c = WPi * c0_col
    WPi_t0 = WPi * arb_mat([[t0_vec[i]] for i in range(d)])
    y_err = [
        (y_ball_ub[i]
         + sum((abs_ub(WPiS[i, j]) * rt_rot[j] for j in range(d)), arb(0))
         + abs_ub(WPi_t0[i, 0]) * r_th
         + sum((abs_ub(WPi[i, j]) * r_rot[j] for j in range(d)), arb(0))).upper()
        for i in range(ds)
    ]

    ru_out = b_out["r_u"]
    rs_out = b_out["r_s"]
    yu_s_ub = sum((abs_ub(M_P[0, m]) * zeta0[m] for m in range(1, ds)), arb(0))
    yu_plus = y_c[0, 0] + M_P[0, 0] * h_u + sym_ball(yu_s_ub + y_err[0])
    yu_minus = y_c[0, 0] - M_P[0, 0] * h_u + sym_ball(yu_s_ub + y_err[0])
    if M_P[0, 0] > 0:
        require(yu_plus > ru_out and yu_minus < -ru_out,
                f"{label}: unstable covering (+) failed: yu-={yu_minus}, yu+={yu_plus}, ru_out={ru_out}, yerr0={y_err[0].str(5)}, yus={yu_s_ub.str(5)}")
        orient = 1
        u_margin = (yu_plus / ru_out).min((-yu_minus) / ru_out).lower()
    elif M_P[0, 0] < 0:
        require(yu_plus < -ru_out and yu_minus > ru_out,
                f"{label}: unstable covering (-) failed: yu-={yu_minus}, yu+={yu_plus}, ru_out={ru_out}, yerr0={y_err[0].str(5)}, yus={yu_s_ub.str(5)}")
        orient = -1
        u_margin = ((-yu_plus) / ru_out).min(yu_minus / ru_out).lower()
    else:
        raise VerificationError(f"{label}: M_P[0,0] sign undecided")

    max_ys_ratio = arb(0)
    for i in range(1, ds):
        yi_ub = (abs_ub(y_c[i, 0])
                 + sum((abs_ub(M_P[i, m]) * zeta0[m] for m in range(ds)), arb(0))
                 + y_err[i]).upper()
        require(yi_ub < rs_out, f"{label}: stable covering failed at i={i}: {yi_ub} >= {rs_out} (yc={abs_ub(y_c[i,0]).str(5)}, yerr={y_err[i].str(5)})")
        max_ys_ratio = max_ys_ratio.max((yi_ub / rs_out).upper())

    def win_tail_diff(win, C1, is_plus):
        pu = win["p_u"]
        su2 = arb(0)
        suN = arb(0)
        for k in range(K + 1, M + 1):
            d1r = sum((abs_ub(C1[j, k - 1]) for j in range(pu + 1)), arb(0))
            d1i = sum((abs_ub(C1[j, M + k - 1]) for j in range(pu + 1)), arb(0))
            dk = tau_cross_ub * (d1r * d1r + d1i * d1i).sqrt()
            if is_plus:
                jr = abs_ub(win["u0_re"][k - 1] - u0_re[k - 1])
                ji = abs_ub(win["u0_im"][k - 1] - u0_im[k - 1])
                dk += (jr * jr + ji * ji).sqrt()
            if k <= Mp:
                dk += win["Vb"][k]
            su2 += dk * dk
            suN += kc.nu_pow[k] * dk
        return ((arb(2) * su2).sqrt() + win["E_H_2"]).upper(), (arb(2) * suN + win["E_H_nu"]).upper()

    tm2, tmN = win_tail_diff(win_minus, C1m, False)
    tp2, tpN = win_tail_diff(win_plus, C1p, True)
    duH_2, duH_nu = tm2.max(tp2), tmN.max(tpN)
    sb2 = arb(0)
    sbN = arb(0)
    for k in range(K + 1, M + 1):
        b0k = (abs_ub(b0_re[k - 1]) ** 2 + abs_ub(b0_im[k - 1]) ** 2).sqrt()
        dr = abs_ub(b0_re[k - 1] - b_out["p_re"][k - 1])
        di = abs_ub(b0_im[k - 1] - b_out["p_im"][k - 1])
        dk = (dr * dr + di * di).sqrt() + arb(k) * dth_cross_ub * b0k
        sb2 += dk * dk
        sbN += kc.nu_pow[k] * dk
    tail_nu_out = (duH_nu + arb(2) * sbN).upper()
    tail_2_out = (duH_2 + (arb(2) * sb2).sqrt()).min(kc.inv_sqrt2 * kc.nu_inv_kp1 * tail_nu_out).upper()
    rho2_out = arb_rat(b_out_raw["rho2"])
    rhonu_out = arb_rat(b_out_raw["rhonu"])
    require(tail_2_out < rho2_out, f"{label}: tail L2 failed: {tail_2_out} >= {b_out_raw['rho2']}")
    require(tail_nu_out < rhonu_out, f"{label}: tail X_nu failed: {tail_nu_out} >= {b_out_raw['rhonu']}")

    dt_wall = time.monotonic() - t0_wall
    lines = [
        f"[{label}] OK ({dt_wall:.2f}s) | sub={total_sub} refl={refl} orient={orient:+d} "
        f"kappa_mu<={max_kappa_m.str(5)} mu0<={max_mu_0.str(5)} "
        f"du2<={max_du_2.str(4)} dp2<={max_dp_2.str(4)} gdot>={gdot_min.str(6)} "
        f"M00={M_P[0,0].str(7)} u_ratio>={u_margin.str(5)} s_ratio<={max_ys_ratio.str(5)} "
        f"t2_ratio<={(tail_2_out/rho2_out).upper().str(5)} tnu_ratio<={(tail_nu_out/rhonu_out).upper().str(5)} "
        f"tau_ub={tau_cross_ub.str(5)} mu_win>={mu_win.str(5)} r_win<={r_win.str(5)}"
    ]

    if rpo_claims is not None:
        T_claim, ell_claim = rpo_claims
        zeta_fp = list(zeta0)
        mp00_m1 = abs(M_P[0, 0] - arb(1))
        require(mp00_m1 > 0, f"{label}: |M_P[0,0]-1| not > 0")
        for _ in range(8):
            s_u = sum((abs_ub(M_P[0, m]) * zeta_fp[m] for m in range(1, ds)), arb(0))
            zu_new = ((abs_ub(y_c[0, 0]) + s_u + y_err[0]) / mp00_m1).upper().min(zeta_fp[0])
            new_fp = [zu_new]
            for i in range(1, ds):
                si = (abs_ub(y_c[i, 0])
                      + sum((abs_ub(M_P[i, m]) * zeta_fp[m] for m in range(ds)), arb(0))
                      + y_err[i]).upper().min(zeta_fp[i])
                new_fp.append(si)
            zeta_fp = new_fp
        g_xi_fp = sum((abs_ub(nSRC[0, m]) * zeta_fp[m] for m in range(ds)), arb(0))
        tau_fp = -((nc0 + sym_ball(g_xi_fp + g_err)) / alpha)
        y1_xi_fp = sum((abs_ub(RC[K, m]) * zeta_fp[m] for m in range(ds)), arb(0))
        y1_fp = y10 + tau_fp * f0_L[K] + sym_ball(y1_xi_fp + r_ball_ub[K] + rt_rot[K])
        dth_fp = -(y1_fp / x10) + sym_ball(r_th)
        T_iv = T0 + tau_fp
        ell_iv = (arb(11) / kc.pi) * (theta0 + dth_fp)
        require(T_iv >= arb_rat(T_claim[0]) and T_iv <= arb_rat(T_claim[1]),
                f"{label}: T_iv {T_iv} outside [{T_claim[0]}, {T_claim[1]}]")
        require(ell_iv >= arb_rat(ell_claim[0]) and ell_iv <= arb_rat(ell_claim[1]),
                f"{label}: ell_iv {ell_iv} outside [{ell_claim[0]}, {ell_claim[1]}]")
        prime_info = None
        for k_star in range(6):
            d0 = sub_records[0][3][k_star]
            if d0 > 0:
                sgn = 1
            elif d0 < 0:
                sgn = -1
            else:
                continue
            ia = 0
            while ia < len(sub_records) and sub_records[ia][3] is not None:
                dk = sub_records[ia][3][k_star]
                if (sgn == 1 and dk > 0) or (sgn == -1 and dk < 0):
                    ia += 1
                else:
                    break
            ib = len(sub_records) - 1
            while ib >= 0 and sub_records[ib][3] is not None:
                dk = sub_records[ib][3][k_star]
                if (sgn == 1 and dk > 0) or (sgn == -1 and dk < 0):
                    ib -= 1
                else:
                    break
            if ia == 0 or ib == len(sub_records) - 1:
                continue
            t_a, t_b = sub_records[ia - 1][1], sub_records[ib + 1][0]
            if t_a >= t_b or t_b >= T0_fr - tau_fr:
                continue
            min_gap = None
            max_gap = arb(0)
            ok = True
            for idx in range(ia, ib + 1):
                aiv = sub_records[idx][2]
                best = arb(0)
                for k in range(6):
                    lo, hi = aiv[k]
                    lo0, hi0 = a0_iv_6[k]
                    if lo > hi0:
                        best = best.max((lo - hi0).lower())
                    elif hi < lo0:
                        best = best.max((lo0 - hi).lower())
                if not (best > 0):
                    ok = False
                    break
                max_gap = max_gap.max(best)
                min_gap = best if min_gap is None else min_gap.min(best)
            if ok and min_gap is not None and min_gap > 0:
                prime_info = (k_star + 1, sgn, t_a, t_b, min_gap, max_gap)
                break
        require(prime_info is not None, f"{label}: prime-period check failed")
        ks_p, sgn_p, t_a, t_b, min_gap, max_gap = prime_info
        lines.append(f"    T   in [{T_iv.lower().str(18)}, {T_iv.upper().str(18)}] subset [{T_claim[0]}, {T_claim[1]}]")
        lines.append(f"    ell in [{ell_iv.lower().str(18)}, {ell_iv.upper().str(18)}] subset [{ell_claim[0]}, {ell_claim[1]}]")
        lines.append(
            f"    prime O(2)-period OK: k*={ks_p} (sign={sgn_p:+d}), "
            f"t_a={arb_rat(t_a).str(6)}, t_b={arb_rat(t_b).str(8)}, "
            f"min_gap>={min_gap.str(6)}, max_gap>={max_gap.str(6)}"
        )

    # Serialize r_win as exact upper rational (scaled by 10^18, rounded up) for safe IPC
    sc18 = 10 ** 18
    r_win_c = (r_win * arb(sc18)).upper().ceil()
    r_win_fmpz = r_win_c.unique_fmpz()
    require(r_win_fmpz is not None, f"{label}: r_win too large to serialize at current prec")
    r_win_int = int(r_win_fmpz)
    require(r_win <= arb(r_win_int) / arb(sc18), f"{label}: r_win rounding error")
    return {"label": label, "lines": lines, "r_win_fr": Fraction(r_win_int, sc18), "sub": total_sub}


def _worker(args):
    prec, K, M, Mp, nu_fr, b_in, b_out, tr, label, rpo_claims, expected_sha = args
    ctx.prec = prec
    oracle, sha = _load_oracle()
    require(sha == expected_sha, "oracle.py changed during verification")
    kc = KSContext(K, M, Mp, nu_fr)
    return verify_transition(kc, oracle, b_in, b_out, tr, label, rpo_claims=rpo_claims)


def verify_certificate(cert_path, prec=128, threads=1):
    t_start = time.monotonic()
    require(isinstance(prec, int) and not isinstance(prec, bool) and 64 <= prec <= 4096, "prec must be in [64, 4096]")
    require(isinstance(threads, int) and not isinstance(threads, bool) and 1 <= threads <= 16, "threads must be in [1, 16]")
    ctx.prec = prec
    oracle, oracle_sha = _load_oracle()

    with open(cert_path, "rb") as f:
        raw = f.read()
    cert_sha = hashlib.sha256(raw).hexdigest()
    cert = json.loads(
        raw.decode("utf-8"),
        parse_float=_reject_json_num,
        parse_constant=_reject_json_num,
        object_pairs_hook=_reject_dup_keys,
    )
    _check_keys(cert, {"format", "L", "K", "M", "M_psi", "nu", "rpo", "chaos"}, "cert")
    require(cert["format"] == "KS22_CHAOS_CERT_V2", "unexpected certificate format")
    require(_parse_int(cert["L"], "L") == 22, "L must equal 22")
    K = _parse_int(cert["K"], "K")
    M = _parse_int(cert["M"], "M")
    Mp = _parse_int(cert["M_psi"], "M_psi")
    require(6 <= K <= Mp <= M and M <= 200, "invalid K, M_psi, M")
    nu_fr = _parse_rat(cert["nu"], "nu")
    kc = KSContext(K, M, Mp, nu_fr)

    # Parse M1 RPO
    rpo = cert["rpo"]
    _check_keys(rpo, {"box", "transition", "T_claim", "ell_claim"}, "rpo")
    rpo_box = parse_box(rpo["box"], K, M, "rpo.box")
    rpo_tr = parse_transition(rpo["transition"], "rpo.transition")
    require(rpo_tr["src"] == 0 and rpo_tr["dst"] == 0 and rpo_tr["refl"] == 0, "invalid rpo.transition")
    require(rpo_tr["c_u"] == 0 and rpo_tr["h_u"] == rpo_box["r_u"], "rpo must use full box")
    require(isinstance(rpo["T_claim"], list) and len(rpo["T_claim"]) == 2, "invalid T_claim")
    T_claim = (_parse_rat(rpo["T_claim"][0], "T_lo"), _parse_rat(rpo["T_claim"][1], "T_hi"))
    require(0 < T_claim[0] < T_claim[1], "require 0 < T_lo < T_hi")
    require(isinstance(rpo["ell_claim"], list) and len(rpo["ell_claim"]) == 2, "invalid ell_claim")
    ell_claim = (_parse_rat(rpo["ell_claim"][0], "ell_lo"), _parse_rat(rpo["ell_claim"][1], "ell_hi"))
    require(0 < ell_claim[0] < ell_claim[1] < 22, "require 0 < ell_lo < ell_hi < 22")
    build_box_arb(rpo_box, K, M, "rpo.box")

    # Parse M2/M3 chaos chain
    ch = cert["chaos"]
    _check_keys(ch, {"boxes", "transitions", "h_claim"}, "chaos")
    require(isinstance(ch["boxes"], list) and len(ch["boxes"]) >= 2, "need >= 2 chaos boxes")
    m = len(ch["boxes"]) - 1
    boxes = [parse_box(b, K, M, f"N_{i}") for i, b in enumerate(ch["boxes"])]
    boxes_arb = [build_box_arb(b, K, M, f"N_{i}") for i, b in enumerate(boxes)]
    require(isinstance(ch["transitions"], list) and len(ch["transitions"]) == m + 2,
            "need exactly m + 2 chaos transitions")
    trs = [parse_transition(t, f"e_{i}") for i, t in enumerate(ch["transitions"])]
    # Enforce exact graph topology: e_0: H_0->N_0, e_1: H_1->N_1, e_2: N_1->N_2, ..., e_{m+1}: N_m->N_0
    require(trs[0]["src"] == 0 and trs[0]["dst"] == 0, "e_0 must be 0 -> 0")
    require(trs[1]["src"] == 0 and trs[1]["dst"] == 1, "e_1 must be 0 -> 1")
    for i in range(2, m + 1):
        require(trs[i]["src"] == i - 1 and trs[i]["dst"] == i, f"e_{i} must be {i-1} -> {i}")
        require(trs[i]["c_u"] == 0 and trs[i]["h_u"] == boxes[i - 1]["r_u"], f"e_{i} must cover full N_{i-1}")
    require(trs[m + 1]["src"] == m and trs[m + 1]["dst"] == 0, f"e_{m+1} must be {m} -> 0")
    require(trs[m + 1]["c_u"] == 0 and trs[m + 1]["h_u"] == boxes[m]["r_u"], f"e_{m+1} must cover full N_{m}")

    # Check H_0, H_1 strictly disjoint subsets of [-r_{u,0}, r_{u,0}]
    ru0 = boxes[0]["r_u"]
    a0, b0 = trs[0]["c_u"] - trs[0]["h_u"], trs[0]["c_u"] + trs[0]["h_u"]
    a1, b1 = trs[1]["c_u"] - trs[1]["h_u"], trs[1]["c_u"] + trs[1]["h_u"]
    require(-ru0 <= a0 < b0 <= ru0 and -ru0 <= a1 < b1 <= ru0, "H_0 or H_1 outside N_0")
    if b0 < a1:
        gap_u = a1 - b0
    elif b1 < a0:
        gap_u = a0 - b1
    else:
        raise VerificationError("H_0 and H_1 are not strictly disjoint")

    h_claim = _parse_rat(ch["h_claim"], "h_claim")
    require(h_claim > 0, "h_claim must be positive")
    # Pre-check entropy inequality and substep lengths before running PDE integrations
    T0_plus = trs[0]["T0"] + trs[0]["tau_max"]
    T1_plus = sum((trs[i]["T0"] + trs[i]["tau_max"] for i in range(1, m + 2)), Fraction(0))
    for i, t in enumerate([rpo_tr] + trs):
        make_macro_substeps(t["T0"] / t["n_macro"], tail_tau_fr=t["tau_max"], is_first=True)
    hc_a = arb_rat(h_claim)
    t0p_a = arb_rat(T0_plus)
    t1p_a = arb_rat(T1_plus)
    ent_sum = (-hc_a * t0p_a).exp() + (-hc_a * t1p_a).exp()
    require(ent_sum > 1, f"entropy claim failed: exp(-c T0+) + exp(-c T1+) = {ent_sum} <= 1")

    # Pre-check O(2) reflection separation of N_0 and H_0/H_1 L^2 separation
    b0_a = boxes_arb[0]
    p0_re, p0_im = b0_a["p_re"], b0_a["p_im"]
    # On the slice Im(a1)=0, Re(a1)>0, (S_1 u)_k = (-1)^{k+1} conj(a_k)
    d_sq = arb(0)
    for k in range(1, K + 1):
        sgn = arb(1) if k % 2 == 1 else arb(-1)
        dr = p0_re[k - 1] - sgn * p0_re[k - 1]
        di = p0_im[k - 1] - (-sgn * p0_im[k - 1])
        d_sq += dr * dr + di * di
    require(d_sq > 0, f"p_0 not separated from its S_1 reflection: d_sq={d_sq}")
    d_p0_refl = (arb(2) * d_sq).sqrt().lower()
    r_N0 = b0_a["r_L2"]
    sep_N0 = (d_p0_refl - arb(2) * r_N0).lower()
    require(sep_N0 > 0, f"N_0 not separated from its S_1 reflection: sep_N0={sep_N0}")
    d_H01 = (kc.sqrt2 * arb_rat(gap_u) / row_l2_ub(b0_a["W"], 0)).lower()
    require(d_H01 > 0, "H_0/H_1 L^2 separation not positive")

    print(f"PC-90591 verifier (M1+M2+M3) | python-flint {flint.__version__} | prec={prec} threads={threads} | "
          f"L=22 K={K} M={M} M_psi={Mp} nu={nu_fr} chain_m={m}")
    print(f"cert_sha256={cert_sha}")
    print(f"oracle_sha256={oracle_sha}", flush=True)

    jobs = [(prec, K, M, Mp, nu_fr, rpo_box, rpo_box, rpo_tr, "M1-RPO", (T_claim, ell_claim), oracle_sha)]
    for i, t in enumerate(trs):
        jobs.append((prec, K, M, Mp, nu_fr, boxes[t["src"]], boxes[t["dst"]], t, f"e_{i}", None, oracle_sha))

    by_label = {}
    tot_sub = 0
    if threads == 1:
        for j in jobs:
            r = verify_transition(kc, oracle, j[5], j[6], j[7], j[8], rpo_claims=j[9])
            by_label[r["label"]] = r
            tot_sub += r["sub"]
            for ln in r["lines"]:
                print(ln, flush=True)
    else:
        import multiprocessing
        mp_ctx = multiprocessing.get_context("fork") if "fork" in multiprocessing.get_all_start_methods() else None
        ex = ProcessPoolExecutor(max_workers=threads, mp_context=mp_ctx)
        try:
            for r in ex.map(_worker, jobs):
                by_label[r["label"]] = r
                tot_sub += r["sub"]
                for ln in r["lines"]:
                    print(ln, flush=True)
        finally:
            ex.shutdown(wait=True, cancel_futures=True)

    # O(2) reflection separation on incoming crossing windows of e_0 and e_{m+1}
    r_w0 = arb_rat(by_label["e_0"]["r_win_fr"])
    r_wm = arb_rat(by_label[f"e_{m+1}"]["r_win_fr"])
    sep_w0 = (d_p0_refl - r_N0 - r_w0).lower()
    sep_wm = (d_p0_refl - r_N0 - r_wm).lower()
    require(sep_N0 > 0 and sep_w0 > 0 and sep_wm > 0,
            f"O(2) reflection separation failed: {sep_N0}, {sep_w0}, {sep_wm}")

    # Bisect rigorous enclosure of h_* (root of exp(-h T0+) + exp(-h T1+) = 1)
    h_lo, h_hi = h_claim, Fraction(1, 1)
    require((-arb_rat(h_hi) * t0p_a).exp() + (-arb_rat(h_hi) * t1p_a).exp() < 1, "h_hi bracket failed")
    for _ in range(50):
        hm = (h_lo + h_hi) / 2
        val = (-arb_rat(hm) * t0p_a).exp() + (-arb_rat(hm) * t1p_a).exp()
        if val > 1:
            h_lo = hm
        elif val < 1:
            h_hi = hm
        else:
            break

    print(f"[SEP] OK: gap_u={gap_u}, d_L2(H0,H1)>={d_H01.str(6)}, d(p0,S1(p0))>={d_p0_refl.str(6)}, "
          f"r_N0<={r_N0.str(5)}, min_refl_sep>={sep_N0.min(sep_w0).min(sep_wm).str(6)}")
    print(f"[ENT] OK: T0+={t0p_a.str(10)}, T1+={t1p_a.str(10)}, "
          f"h_* in [{arb_rat(h_lo).lower().str(12)}, {arb_rat(h_hi).upper().str(12)}], "
          f"h_claim={h_claim}, sum(h_claim)={ent_sum.str(10)} > 1")
    print(f"Total substeps: {tot_sub} | Total time: {time.monotonic() - t_start:.2f}s")
    print("VERIFIED")


class _StrictParser(argparse.ArgumentParser):
    def error(self, message):
        raise VerificationError(f"CLI error: {message}")


def main():
    ap = _StrictParser(description="Verify PC-90591 KS (L=22) M1+M2+M3 certificate.", allow_abbrev=False)
    here = os.path.dirname(os.path.abspath(__file__))
    ap.add_argument("--cert", default=os.path.join(here, "certificate.json"))
    ap.add_argument("--prec", default="128")
    ap.add_argument("--threads", default="1")
    try:
        args = ap.parse_args()
        prec = _parse_int(args.prec, "--prec")
        threads = _parse_int(args.threads, "--threads")
        verify_certificate(args.cert, prec=prec, threads=threads)
    except VerificationError as exc:
        print(f"ERROR: {exc}")
        print("NOT VERIFIED")
        sys.exit(1)
    except Exception as exc:
        print(f"ERROR: {type(exc).__name__}: {exc}")
        print("NOT VERIFIED")
        sys.exit(1)


if __name__ == "__main__":
    main()
