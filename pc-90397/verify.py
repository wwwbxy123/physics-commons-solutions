#!/usr/bin/env python3
"""Self-contained certified verifier for PC-90397 (global optimality of the single turn).

Certifies:
  Part 1: Schwarz-Christoffel maps of Omega_P (height 2*pi), Omega_in (2*pi - 1/64),
          and Omega_out (2*pi + 1/64, shifted down by 1/64) via Brouwer's fixed-point
          theorem, plus the reference enclosure D(P) in (0.0908092928, 0.0908092930).
  Part 2: Effective local optimality D(P) - D(p) >= c_* * d^{4/3} > 0 for all
          admissible p with p(2) >= 0 and d = 1 - p(2) in (0, 1/64].
  Part 3: Global exclusion D(p) < 0.09080000 < D(P) for all admissible p with
          d = 1 - |p(2)| in [1/64, 1], using the 261-leaf exact rational partition
          (data/partA_tree.json, data/paths.txt) and exact integer-nodal DtN bounds.

All certified inequalities use python-flint (Arb) ball arithmetic, exact Python
integers, or exact Fractions. Floating-point NumPy/SciPy routines are used solely to
propose uncertified initial guesses (Newton seeds in Part 2 and sparse-FEM nodal
vectors rounded to Z / 2^36 in Part 3); every claimed bound is verified independently
without relying on their accuracy.

Uses zero assert statements so execution under `python -W error -I -B -O` performs
the identical verification.
"""

import argparse
from fractions import Fraction
from functools import lru_cache
import json
import math
import os
import sys
import time

sys.dont_write_bytecode = True

from flint import acb, arb, arb_mat, ctx
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import spsolve


class VerificationError(RuntimeError):
    """Raised when any certified check fails."""


def require(cond, msg):
    if not bool(cond):
        raise VerificationError(msg)


def frac_to_arb(q):
    q = Fraction(q)
    return arb(q.numerator) / arb(q.denominator)


def dec_to_arb(s):
    return frac_to_arb(Fraction(s))


def arb_lo(x):
    return x.lower()


def arb_hi(x):
    return x.upper()


def _pt_max(xs):
    it = iter(xs)
    best = next(it)
    require(best.is_finite() and best.rad() == 0, f"_pt_max non-exact {best}")
    for x in it:
        require(x.is_finite() and x.rad() == 0, f"_pt_max non-exact {x}")
        if x > best:
            best = x
    return best


def _pt_min(xs):
    it = iter(xs)
    best = next(it)
    require(best.is_finite() and best.rad() == 0, f"_pt_min non-exact {best}")
    for x in it:
        require(x.is_finite() and x.rad() == 0, f"_pt_min non-exact {x}")
        if x < best:
            best = x
    return best


def amax_lo(*xs):
    return _pt_max(arb(x).lower() for x in xs)


def amax_hi(*xs):
    return _pt_max(arb(x).upper() for x in xs)


def amin_lo(*xs):
    return _pt_min(arb(x).lower() for x in xs)


def amin_hi(*xs):
    return _pt_min(arb(x).upper() for x in xs)


def amax(*xs):
    return amax_lo(*xs).union(amax_hi(*xs))


def amin(*xs):
    return amin_lo(*xs).union(amin_hi(*xs))


# ---------------------------------------------------------------------------
# Uncertified float64 quadrature grid (only for generating Newton seeds)
# ---------------------------------------------------------------------------
_GL_X, _GL_W = np.polynomial.legendre.leggauss(64)
_GL_U = 0.5 * (_GL_X + 1.0)
_GL_WU = 0.5 * _GL_W

EXP_4 = (-2, -1, 2, -3, -1, -2, 1)
EXP_F = tuple(v / 4.0 for v in EXP_4)

# 36-digit Schwarz-Christoffel centers (g1..g5, K) with g0 = 1
SC_CENTERS = {
    "P": (
        "16.8441802166240319915093181030711617",
        [
            "8.51608153589762415284091013936261518",
            "3.91715897366676413677303156707509398",
            "392.439496714491269266079160894125384",
            "113.067578602446656708541840091158296",
            "576.088620722102284949711832452125625",
        ],
    ),
    "IN": (
        "16.7050184518218003526030637802483333",
        [
            "8.51425701642146862984883329019913136",
            "3.91521610738701504073415696375898099",
            "385.856132468346394488742277755034079",
            "111.206763520967292909069126687731190",
            "566.608483988469975842682413000658137",
        ],
    ),
    "OUT": (
        "16.9844698138578499552072652611178103",
        [
            "8.51787685029590852941015018248546904",
            "3.91907127530688472611194739260239333",
            "399.131586948707749089518934171959526",
            "114.959095760156607259815150797500721",
            "585.725186658764037346862069531506219",
        ],
    ),
}

# Exact harmonic-measure majorant W(w) = sum_j M_j * omega(w; t_knots[j], t_knots[j+1])
W_KNOTS_FRAC = [
    Fraction(813, 2), Fraction(408), Fraction(412), Fraction(418),
    Fraction(428), Fraction(444), Fraction(464), Fraction(486),
    Fraction(505), Fraction(514), Fraction(518), Fraction(520),
    Fraction(524), Fraction(534), Fraction(552), Fraction(585),
    Fraction(635), Fraction(705), Fraction(795), Fraction(895),
    Fraction(990), Fraction(1050), Fraction(1078),
]
W_M_STR = [
    "0.0027506", "0.0005698", "0.0007433", "0.0008432",
    "0.0008975", "0.0008966", "0.0008383", "0.0006794",
    "0.0004332", "0.0002381", "0.0000769", "0.0002410",
    "0.0004746", "0.0007583", "0.0011711", "0.0017092",
    "0.0024118", "0.0033039", "0.0043384", "0.0038889",
    "0.0704918", "0.0010244",
]


# ---------------------------------------------------------------------------
# Part 1: Schwarz-Christoffel certification & certified evaluator/inverter
# ---------------------------------------------------------------------------
def _sc_part_center(gap, scale, k, j, frac_f, mode="length", b=0, tol="1e-35"):
    require(j in (k, k + 1) and mode in ("length", "mass"), "invalid sc_part args")
    pi = arb.pi()
    s2 = arb(2).sqrt()
    sgn = 1 if j == k else -1
    h = gap[k] * frac_f
    tol_a = arb(tol)

    def integrand(u, analytic):
        disp = sgn * h * u**4
        out = acb(scale)
        der = acb(1 if k == b else 0)
        t0_val = None
        for i, v in enumerate(EXP_4):
            if i == j:
                d = acb(h)
                dd = d if k == b else acb(0)
            else:
                sig = 1 if i <= k else -1
                d = sum(gap[min(i, j):max(i, j)], arb(0)) + sig * disp
                dd = (gap[b] if (min(i, j) <= b < max(i, j)) else arb(0))
                if k == b:
                    dd = dd + sig * disp
            out *= d.pow(arb(v) / 4, analytic=analytic)
            if b:
                der += (arb(v) / 4) * dd / d
            if i == 0:
                t0_val = d
        if mode == "mass":
            return 4 * h * u**(3 - EXP_4[j]) / (s2 * pi * pi * t0_val * t0_val * out)
        return 4 * h * u**(3 + EXP_4[j]) * out * (der if b else 1)

    ans = acb.integral(integrand, 0, 1, rel_tol=tol_a, abs_tol=tol_a)
    require(ans.is_finite() and (arb(0) in ans.imag), f"sc_part failed ({k},{j},{mode})")
    return ans.real


class SCMap:
    """Certified Schwarz-Christoffel map of the shifted single-turn polygon."""

    def __init__(self, name, H_arb, shift_arb, R_str="1e-24"):
        self.name = name
        self.H = H_arb
        self.shift = shift_arb
        self.pi = arb.pi()
        self.s2 = arb(2).sqrt()
        self.R = arb(R_str)

        K_str, g_strs = SC_CENTERS[name]
        gap0 = [arb(1)] + [dec_to_arb(s) for s in g_strs]
        scale0 = dec_to_arb(K_str)
        L = [arb(1), self.s2, self.s2, H_arb, self.s2, self.s2]

        def side0(k, b=0):
            return (
                _sc_part_center(gap0, scale0, k, k, arb(1) / 2, "length", b)
                + _sc_part_center(gap0, scale0, k, k + 1, arb(1) / 2, "length", b)
            )

        Y = [side0(k) / L[k] for k in range(6)]
        J = arb_mat([[side0(k, b) / L[k] for b in range(1, 6)] + [Y[k]] for k in range(6)])
        inv = J.inv()
        err = amax(*(arb_hi(abs(y - 1)) for y in Y))
        norm = amax(*(arb_hi(sum((abs(inv[i, j]) for j in range(6)), arb(0))) for i in range(6)))
        require(err < arb("1e-30"), f"{name}: center residual {err} >= 1e-30")
        require(norm < arb(64), f"{name}: inv Jacobian norm {norm} >= 64")
        # For ||v||_inf <= R, |F(v) - F(0) - Jv|_inf <= 0.5 * 30 * R^2 * (1-R)^(-7) * (1+err) < 32 * R^2
        require(norm * (err + 32 * self.R**2) < self.R, f"{name}: Brouwer check failed")
        self.err = err
        self.norm = norm

        # Enclose the certified Brouwer root in parameter balls
        ball = arb(1, self.R)
        self.gap0 = gap0
        self.scale0 = scale0
        self.gap = [arb(1)] + [g * ball for g in gap0[1:]]
        self.scale = scale0 * ball
        self.t = [arb(0)]
        for g in self.gap:
            self.t.append(self.t[-1] + g)
        for i in range(6):
            require(self.t[i] < self.t[i + 1], f"{name}: non-increasing t[{i}]")

        # Exact polygon vertices (exact at the true root v* in the Brouwer cube)
        sh = shift_arb
        self.v = [
            acb(0, sh),
            acb(1, sh),
            acb(2, 1 + sh),
            acb(3, sh),
            acb(3, H_arb + sh),
            acb(2, H_arb + 1 + sh),
            acb(1, H_arb + sh),
        ]
        self.v_inf = acb(0, H_arb + sh)

        # Precompute branch-rotation factors
        self.beta = [arb(v) / 4 for v in EXP_4]
        self.exp_ipib = [acb(0, self.pi * b).exp() for b in self.beta]
        self.exp_ipib2 = [acb(0, self.pi * b / 2).exp() for b in self.beta]

        # Float64 midpoints for uncertified seed finding only
        self._tf = [float(ti.mid()) for ti in self.t]
        self._kf = float(scale0.mid())
        self._vf = [complex(float(vi.real.mid()), float(vi.imag.mid())) for vi in self.v]
        self._Hf = float(H_arb.mid())
        self._shf = float(shift_arb.mid())

    # ---- Certified evaluation ----
    def zp(self, w, cut="uhp", analytic=False):
        """Enclose z'(w; v*) on acb box w.

        cut='uhp': requires Im(w) > 0; branch cut along negative imaginary axis.
        cut=k (int 0..6): analytic continuation across (t_k, t_{k+1}), t_7 = +inf.
        """
        if not analytic and (w.real.rad() > 0 or w.imag.rad() > 0):
            wm = acb(w.real.mid(), w.imag.mid())
            dw = w - wm
            deltas = [dw / (wm - self.t[i]) for i in range(7)]
            if all(abs(d) < arb("0.8") for d in deltas):
                zp_m = self.zp(wm, cut=cut, analytic=False)
                acc = sum((self.beta[i] * (1 + deltas[i]).log() for i in range(7)), acb(0))
                res = zp_m * acc.exp()
                if res.is_finite():
                    return res
        out = acb(-self.scale)
        if cut == "uhp":
            for i in range(7):
                zeta = acb(w.imag, -(w.real - self.t[i]))  # -i * (w - t_i)
                out *= self.exp_ipib2[i] * zeta.pow(self.beta[i], analytic=analytic)
        else:
            k = int(cut)
            for i in range(7):
                if i <= k:
                    out *= (w - self.t[i]).pow(self.beta[i], analytic=analytic)
                else:
                    out *= self.exp_ipib[i] * (self.t[i] - w).pow(self.beta[i], analytic=analytic)
        return out

    def z_from_vertex(self, w, j, tol="1e-15"):
        """Enclose z(w; v*) by integrating from vertex t_j to w (Im(w) > 0 or on adjoining side)."""
        dw = w - self.t[j]
        ej = EXP_4[j]
        p = arb(4 + ej) / 4
        # Determine rotated factor for dw^p matching the upper-half-plane branch
        if dw.imag > 0:
            zeta_dw = acb(dw.imag, -dw.real)
            dw_p = acb(0, self.pi * p / 2).exp() * zeta_dw.pow(p)
        elif dw.real > 0:
            dw_p = dw.pow(p)
        else:
            require(dw.real < 0, f"{self.name}: ambiguous dw={dw} at v{j}")
            dw_p = acb(0, self.pi * p).exp() * (-dw).pow(p)
        pref = acb(-self.scale) * dw_p * 4
        tol_a = arb(tol)

        def integrand(u, analytic):
            u4 = u**4
            xi = self.t[j] + dw * u4
            out = acb(u**(3 + ej))
            for i in range(7):
                if i == j:
                    continue
                if i < j:
                    out *= (xi - self.t[i]).pow(self.beta[i], analytic=analytic)
                else:
                    out *= self.exp_ipib[i] * (self.t[i] - xi).pow(self.beta[i], analytic=analytic)
            return out

        ans = acb.integral(integrand, 0, 1, rel_tol=tol_a, abs_tol=tol_a)
        res = self.v[j] + pref * ans
        require(res.is_finite(), f"{self.name}: z_from_vertex({j}) non-finite at w={w}")
        return res

    def z_from_inf(self, w, tol="1e-15"):
        """Enclose z(w; v*) by integrating from w to +inf (|w| > t_6)."""
        # z'(w/s^2) * 2 w s^{-3} = -2 K w^{-1/2} prod_i (1 - t_i s^2 / w)^{beta_i}
        if w.imag > 0:
            zeta_w = acb(w.imag, -w.real)
            w_mh = acb(0, -self.pi / 4).exp() * zeta_w.pow(arb(-1) / 2)
        else:
            require(w.real > self.t[6], f"{self.name}: z_from_inf invalid w={w}")
            w_mh = w.pow(arb(-1) / 2)
        pref = acb(2 * self.scale) * w_mh
        inv_w = 1 / w
        tol_a = arb(tol)

        def integrand(s, analytic):
            s2 = s * s
            out = acb(1)
            for i in range(7):
                out *= (1 - self.t[i] * s2 * inv_w).pow(self.beta[i], analytic=analytic)
            return out

        ans = acb.integral(integrand, 0, 1, rel_tol=tol_a, abs_tol=tol_a)
        res = self.v_inf + pref * ans
        require(res.is_finite(), f"{self.name}: z_from_inf non-finite at w={w}")
        return res

    def z_step(self, w0, z0, w1, cut="uhp", tol="1e-13"):
        """Enclose z(w1; v*) given z(w0; v*) in z0 along segment [w0, w1]."""
        dw = w1 - w0
        tol_a = arb(tol)

        def integrand(s, analytic):
            return self.zp(w0 + dw * s, cut=cut, analytic=analytic)

        ans = acb.integral(integrand, 0, 1, rel_tol=tol_a, abs_tol=tol_a)
        res = z0 + dw * ans
        require(res.is_finite(), f"{self.name}: z_step non-finite")
        return res

    def z_anchor(self, w, cut="uhp", tol="1e-15"):
        """Evaluate z(w; v*) directly from infinity or the nearest vertex."""
        wr = float(w.real.mid())
        wi = float(w.imag.mid())
        if math.hypot(wr, wi) > 1.8 * self._tf[6] and (wi > 0 or wr > 1.8 * self._tf[6]):
            return self.z_from_inf(w, tol=tol)
        if cut != "uhp":
            k = int(cut)
            if k == 6:
                if wr > 1.8 * self._tf[6]:
                    return self.z_from_inf(w, tol=tol)
                return self.z_from_vertex(w, 6, tol=tol)
            j = k if abs(wr - self._tf[k]) <= abs(wr - self._tf[k + 1]) else k + 1
            return self.z_from_vertex(w, j, tol=tol)
        j = min(range(7), key=lambda i: abs(self._tf[i] - wr))
        return self.z_from_vertex(w, j, tol=tol)

    def mass_side(self, k):
        """Certified upper/lower enclosure of mu_*^side on sloping side k in (1, 2, 4, 5)."""
        # Exact integral over [t_k, t_{k+1}] using ball-valued gap, scale directly
        tot = arb(0)
        for j in (k, k + 1):
            tot += _sc_part_center(self.gap, self.scale, k, j, arb(1) / 2, "mass", 0, tol="1e-15")
        return tot

    def mass_subarc(self, k, j, t_end):
        """Certified enclosure of mass on sloping side k from vertex t_j to t_end in (t_k, t_{k+1})."""
        frac_f = (t_end - self.t[j]) / self.gap[k] if j == k else (self.t[j] - t_end) / self.gap[k]
        require(frac_f > 0 and frac_f < 1, f"{self.name}: bad subarc frac {frac_f}")
        return _sc_part_center(self.gap, self.scale, k, j, frac_f, "mass", 0, tol="1e-15")

    # ---- Uncertified float64 helpers for Newton seeds ----
    def _zp_f(self, w, cut="uhp"):
        out = -self._kf
        if cut == "uhp":
            for ti, b in zip(self._tf, EXP_F):
                z = -1j * (w - ti)
                out *= np.exp(1j * math.pi * b / 2.0) * (z**b)
        else:
            k = int(cut)
            for i, (ti, b) in enumerate(zip(self._tf, EXP_F)):
                if i <= k:
                    out *= (w - ti) ** b
                else:
                    out *= np.exp(1j * math.pi * b) * ((ti - w) ** b)
        return complex(out)

    def _z_f(self, w, cut="uhp"):
        w = complex(w)
        if abs(w) > 1.8 * self._tf[6] and (w.imag > 0 or w.real > 1.8 * self._tf[6]):
            s = _GL_U
            if w.imag > 0:
                wmh = np.exp(-1j * math.pi / 4.0) * ((-1j * w) ** (-0.5))
            else:
                wmh = w ** (-0.5)
            val = 2.0 * self._kf * wmh * np.ones_like(s, dtype=np.complex128)
            for ti, b in zip(self._tf, EXP_F):
                val *= (1.0 - ti * s * s / w) ** b
            return complex(0, self._Hf + self._shf) + complex(np.sum(val * _GL_WU))
        if cut != "uhp":
            k = int(cut)
            j = 6 if k == 6 else (k if abs(w.real - self._tf[k]) <= abs(w.real - self._tf[k + 1]) else k + 1)
        else:
            j = min(range(7), key=lambda i: abs(self._tf[i] - w.real))
        dw = w - self._tf[j]
        if abs(dw) == 0.0:
            return self._vf[j]
        ej = EXP_4[j]
        p = 1.0 + ej / 4.0
        if dw.imag > 0:
            dwp = np.exp(1j * math.pi * p / 2.0) * ((-1j * dw) ** p)
        elif dw.real > 0:
            dwp = dw**p
        else:
            dwp = np.exp(1j * math.pi * p) * ((-dw) ** p)
        pts = self._tf[j] + dw * (_GL_U**4)
        val = (_GL_U ** (3 + ej)).astype(np.complex128)
        for i, (ti, b) in enumerate(zip(self._tf, EXP_F)):
            if i == j:
                continue
            if i < j:
                val *= (pts - ti) ** b
            else:
                val *= np.exp(1j * math.pi * b) * ((ti - pts) ** b)
        return self._vf[j] - 4.0 * self._kf * dwp * complex(np.sum(val * _GL_WU))

    def seed_near_vertex(self, j, z0):
        z0 = complex(z0)
        cj = self._kf * math.prod(abs(self._tf[j] - self._tf[i]) ** EXP_F[i] for i in range(7) if i != j)
        dirs = (0.0, 45.0, -45.0, 90.0, 135.0, -135.0, 180.0)
        p = 1.0 + EXP_4[j] / 4.0
        dz = z0 - self._vf[j]
        ang = (math.atan2(dz.imag, dz.real) - math.radians(dirs[j])) % (2.0 * math.pi)
        if ang > 2.0 * math.pi - 0.15:
            ang -= 2.0 * math.pi
        th = max(1e-4, min(math.pi - 1e-4, ang / p))
        rw = (p * abs(dz) / cj) ** (1.0 / p)
        return self._tf[j] + rw * np.exp(1j * th)

    def guess_w(self, zt, w0, cut="uhp"):
        zt = complex(zt)
        wc = complex(w0)
        for _ in range(40):
            if cut == "uhp" and wc.imag <= 0.0:
                wc = complex(wc.real, max(abs(wc.imag), 1e-10))
            dz = self._z_f(wc, cut) - zt
            if abs(dz) < 1e-14 * max(1.0, abs(zt)):
                break
            zp = self._zp_f(wc, cut)
            if abs(zp) == 0.0:
                break
            st = dz / zp
            al = 1.0
            cur = abs(dz)
            moved = False
            while al > 1e-9:
                wn = wc - al * st
                ok = True
                if cut == "uhp" and wn.imag <= 0.0:
                    ok = False
                elif cut != "uhp":
                    k = int(cut)
                    if wn.real <= self._tf[k] or (k < 6 and wn.real >= self._tf[k + 1]):
                        ok = False
                if ok and abs(self._z_f(wn, cut) - zt) < cur:
                    wc = wn
                    moved = True
                    break
                al *= 0.5
            if not moved:
                break
        return wc

    def march_guess(self, z_start, z_end, w_start, n_steps=16):
        wc = complex(w_start)
        for i in range(1, n_steps + 1):
            s = i / n_steps
            zt = (1.0 - s) * complex(z_start) + s * complex(z_end)
            wc = self.guess_w(zt, wc, cut="uhp")
        return wc

    # ---- Certified Banach-contraction box inversion ----
    def invert_box(self, Z_box, w_guess, cut="uhp", prev=None, force_anchor=False):
        """Try to enclose w(z; v*) for all z in Z_box in a complex square box W_sq.

        Returns (W_sq, w_mid, z_mid) if Banach contraction succeeds, else None.
        """
        zm_f = complex(float(Z_box.real.mid()), float(Z_box.imag.mid()))
        wf = self.guess_w(zm_f, w_guess, cut=cut)
        if cut == "uhp" and wf.imag <= 0.0:
            return None
        w_mid = acb(arb(wf.real), arb(wf.imag))
        try:
            if prev is not None and not force_anchor:
                w_prev, z_prev = prev
                z_mid = self.z_step(w_prev, z_prev, w_mid, cut=cut, tol="1e-13")
                if z_mid.real.rad() > arb("1e-11") or z_mid.imag.rad() > arb("1e-11"):
                    z_mid = self.z_anchor(w_mid, cut=cut, tol="1e-15")
            else:
                z_mid = self.z_anchor(w_mid, cut=cut, tol="1e-15")
            zp_mid = self.zp(w_mid, cut=cut)
            A = (1 / zp_mid).mid()
        except Exception:
            return None
        if not (z_mid.is_finite() and A.is_finite()):
            return None
        eps0 = arb_hi(abs(A * (z_mid - Z_box)))
        if not eps0.is_finite():
            return None
        # Choose candidate disk radius r_w
        r_w = amax_hi(eps0 * arb("1.6"), arb("1e-12") * amax(arb(1), arb_hi(abs(w_mid))))
        for _ in range(4):
            require(w_mid.real.rad() == 0 and w_mid.imag.rad() == 0, 'w_mid nonzero rad')
            W_sq = acb(arb(w_mid.real, r_w), arb(w_mid.imag, r_w))
            if cut == "uhp":
                if not (W_sq.imag > 0):
                    return None
            else:
                k = int(cut)
                if not (W_sq.real > self.t[k]):
                    return None
                if k < 6 and not (W_sq.real < self.t[k + 1]):
                    return None
            try:
                zp_box = self.zp(W_sq, cut=cut)
            except Exception:
                return None
            if not zp_box.is_finite():
                return None
            q = arb_hi(abs(1 - A * zp_box))
            if q < arb("0.5") and eps0 + q * r_w < r_w:
                return W_sq, w_mid, z_mid
            if q >= arb("0.5"):
                return None
            r_w = eps0 / (1 - q) * arb("1.15")
        return None


def eval_u_box(W_box):
    """Enclose arg(w)/pi for w in W_box with Im(w) >= 0 (clips tiny negative Im from side_k)."""
    if W_box.imag > 0:
        return W_box.arg() / arb.pi()
    lo_y = amax_lo(arb(0), arb_lo(W_box.imag))
    hi_y = arb_hi(W_box.imag)
    require(hi_y >= 0, "eval_u_box: entirely in lower half-plane")
    w_clip = acb(W_box.real, make_interval(lo_y, hi_y))
    # Require W_box away from 0
    if w_clip.real > 0:
        return (w_clip.imag / w_clip.real).atan() / arb.pi()
    if w_clip.real < 0:
        return 1 - (w_clip.imag / (-w_clip.real)).atan() / arb.pi()
    raise VerificationError(f"eval_u_box crosses 0: {W_box}")


def eval_f_box(sc, W_box, cut="uhp"):
    """Enclose f(z) = u_x - i u_y = 1 / (i * pi * w * z'(w))."""
    res = 1 / (acb(0, sc.pi) * W_box * sc.zp(W_box, cut=cut))
    require(res.is_finite(), f"{sc.name}: eval_f_box non-finite")
    return res


def eval_fp_box(sc, W_box, cut="uhp"):
    """Enclose f'(z) = -(f(z) / z'(w)) * (1/w + sum_i beta_i / (w - t_i))."""
    f = eval_f_box(sc, W_box, cut=cut)
    zp = sc.zp(W_box, cut=cut)
    logd = 1 / W_box + sum((sc.beta[i] / (W_box - sc.t[i]) for i in range(7)), acb(0))
    res = -f / zp * logd
    require(res.is_finite(), f"{sc.name}: eval_fp_box non-finite")
    return res


def eval_W_signed(w, knots, M_arbs):
    """Harmonic continuation of W(w) = (1/pi) Im sum_j M_j log((w - b_j)/(w - a_j)) off union [a_j, b_j]."""
    pi = arb.pi()
    x, y = w.real, w.imag
    tot = arb(0)
    for j, mj in enumerate(M_arbs):
        if mj == 0:
            continue
        a, b = knots[j], knots[j + 1]
        if x > b:
            om = (y * (b - a) / ((x - a) * (x - b) + y * y)).atan() / pi
        elif x < a:
            om = (y * (b - a) / ((a - x) * (b - x) + y * y)).atan() / pi
        else:
            require(y > 0, f"eval_W_signed hits support [{a},{b}]")
            om = ((w - b).arg() - (w - a).arg()) / pi
        tot += mj * om
    return tot


def eval_hWp_box(W_box, knots, M_arbs):
    """Derivative h_W'(w) = (1/pi) sum_j M_j (1/(w - b_j) - 1/(w - a_j))."""
    pi = arb.pi()
    tot = acb(0)
    for j, mj in enumerate(M_arbs):
        if mj == 0:
            continue
        a, b = knots[j], knots[j + 1]
        if W_box.real > b or W_box.real < a:
            tot += mj * (b - a) / ((W_box - a) * (W_box - b))
        else:
            tot += mj * (1 / (W_box - b) - 1 / (W_box - a))
    return tot / pi


def eval_W_centered(W_box, knots, M_arbs):
    """Centered-form enclosure of W(w) on W_box (with Im(w) >= 0 clipped for endpoints)."""
    wm = W_box.mid()
    dw = W_box - wm
    return eval_W_signed(wm, knots, M_arbs) + (eval_hWp_box(W_box, knots, M_arbs) * dw).imag


def eval_W_minus_u_centered(W_box, knots, M_arbs):
    """Centered-form enclosure of W(w) - u_P(w) on convex W_box in the upper half-plane."""
    pi = arb.pi()
    require(W_box.imag > 0, "eval_W_minus_u_centered requires Im > 0")
    wm = W_box.mid()
    dw = W_box - wm
    val_m = eval_W_signed(wm, knots, M_arbs) - wm.arg() / pi
    der = eval_hWp_box(W_box, knots, M_arbs) - 1 / (pi * W_box)
    return val_m + (der * dw).imag


def _acb_contains(outer, inner):
    return (
        arb_lo(inner.real) >= arb_lo(outer.real)
        and arb_hi(inner.real) <= arb_hi(outer.real)
        and arb_lo(inner.imag) >= arb_lo(outer.imag)
        and arb_hi(inner.imag) <= arb_hi(outer.imag)
    )


def eval_pair_centered(scP, scO, Z_pad, WP, WO, wPm, zPm, wOm, zOm, cut="uhp"):
    """Centered-form upper bounds on |f_O(z) - f_P(z)| and u_O(z) - u_P(z) for all z in Z_pad,
    plus midpoint reference |f_O(z_Om) - f_P(z_Pm)| and f_P(w_Pm)."""
    require(_acb_contains(Z_pad, zPm) and _acb_contains(Z_pad, zOm), "midpoints outside Z_pad")
    require((WP.imag > 0 or WP.real > 0) and (WO.imag > 0 or WO.real > 0), "pair crosses arg cut")
    r_Z = arb_hi(abs(Z_pad - zPm))
    d_m = arb_hi(abs(zOm - zPm))
    fPm = eval_f_box(scP, wPm, cut=cut)
    fOm = eval_f_box(scO, wOm, cut=cut)
    fpP = eval_fp_box(scP, WP, cut=cut)
    fpO = eval_fp_box(scO, WO, cut=cut)
    fP_ub = arb_hi(abs(fPm) + abs(fpP) * r_Z)
    fO_box = eval_f_box(scO, WO, cut=cut)
    df_m = abs(fOm - fPm)
    df_ub = arb_hi(df_m + abs(fpO - fpP) * r_Z + abs(fpO) * d_m)
    du_m = (wOm.arg() - wPm.arg()) / scP.pi
    du_ub = arb_hi(du_m + (df_ub + abs(fpO) * d_m) * r_Z + abs(fO_box) * d_m)
    return df_ub, du_ub, df_m, du_m, fP_ub, fPm


def eval_W_box(W_box, knots, M_arbs):
    """Enclose W(w) = sum_j M_j * (arg(w - b_j) - arg(w - a_j)) / pi for Im(w) >= 0."""
    pi = arb.pi()
    lo_y = amax_lo(arb(0), arb_lo(W_box.imag))
    hi_y = arb_hi(W_box.imag)
    y = make_interval(lo_y, hi_y)
    x = W_box.real
    wc = acb(x, y)
    tot = arb(0)
    for j, mj in enumerate(M_arbs):
        if mj == 0:
            continue
        a, b = knots[j], knots[j + 1]
        if y == 0 and (x > b or x < a):
            continue
        if x > b:
            # atan(y/(x-b)) - atan(y/(x-a)) = atan(y*(b-a)/((x-a)(x-b)+y^2))
            om = (y * (b - a) / ((x - a) * (x - b) + y * y)).atan() / pi
        elif x < a:
            om = (y * (b - a) / ((a - x) * (b - x) + y * y)).atan() / pi
        else:
            # Use exact arg difference (requires y > 0 since x overlaps [a, b])
            require(y > 0, f"eval_W_box hits support [{a},{b}] at y=0")
            om = ((wc - b).arg() - (wc - a).arg()) / pi
        tot += mj * om
    return tot


def make_interval(a, b):
    return arb(a).union(arb(b))


def cover_1d(sc, z_box_fn, s0, s1, w_seed_fn, cut="uhp", n_init=8,
             check_fn=None, max_depth=28, anchor_every=40):
    """Cover [s0, s1] with certified W_box enclosures, optionally checking check_fn(sa, sb, Z, W).

    check_fn(sa, sb, Z, W) returns (ok, payload). If ok is False, the interval is bisected.
    """
    results = []
    # Work stack of (sa, sb, depth) processed left-to-right
    pts = [s0 if i == 0 else (s1 if i == n_init else (s0 + (s1 - s0) * i / n_init).mid()) for i in range(n_init + 1)]
    stack = [(pts[i], pts[i + 1], 0) for i in range(n_init - 1, -1, -1)]
    prev = None
    w_cur = complex(w_seed_fn(float(s0.mid())))
    since_anchor = 0
    while stack:
        sa, sb, depth = stack.pop()
        Z = z_box_fn(sa, sb)
        force = (since_anchor >= anchor_every) or (prev is None)
        res = sc.invert_box(Z, w_cur, cut=cut, prev=prev, force_anchor=force)
        if res is None and not force:
            res = sc.invert_box(Z, w_seed_fn(float(((sa + sb) / 2).mid())), cut=cut, force_anchor=True)
            force = True
        if res is not None:
            W_sq, w_mid, z_mid = res
            if check_fn is None:
                ok, payload = True, (sa, sb, Z, W_sq)
            else:
                ok, payload = check_fn(sa, sb, Z, W_sq)
            if ok:
                results.append(payload)
                prev = (w_mid, z_mid)
                w_cur = complex(float(w_mid.real.mid()), float(w_mid.imag.mid()))
                since_anchor = 0 if force else since_anchor + 1
                continue
        if depth >= max_depth:
            raise VerificationError(
                f"{sc.name}: cover_1d exceeded max_depth at [{float(sa):.8g}, {float(sb):.8g}] cut={cut}"
            )
        sm = ((sa + sb) / 2).mid()
        stack.append((sm, sb, depth + 1))
        stack.append((sa, sm, depth + 1))
    return results


def cover_1d_pair(scP, scO, z_box_fn, s0, s1, wP_seed, wO_seed, cut="uhp", n_init=12,
                  check_fn=None, max_depth=28, anchor_every=40):
    """Simultaneously cover [s0, s1] in both Omega_P and Omega_out with padded convex Z_pad."""
    results = []
    pts = [s0 if i == 0 else (s1 if i == n_init else (s0 + (s1 - s0) * i / n_init).mid()) for i in range(n_init + 1)]
    stack = [(pts[i], pts[i + 1], 0) for i in range(n_init - 1, -1, -1)]
    prevP = prevO = None
    wPc = complex(wP_seed)
    wOc = complex(wO_seed)
    sa_cnt = 0
    pad = arb("1e-7")
    while stack:
        sa, sb, depth = stack.pop()
        Z = z_box_fn(sa, sb)
        Z_pad = acb(arb(Z.real.mid(), arb_hi(Z.real.rad() + pad)), arb(Z.imag.mid(), arb_hi(Z.imag.rad() + pad)))
        force = (sa_cnt >= anchor_every) or (prevP is None)
        rP = scP.invert_box(Z_pad, wPc, cut=cut, prev=prevP, force_anchor=force)
        if rP is None and not force:
            rP = scP.invert_box(Z_pad, wPc, cut=cut, force_anchor=True)
            force = True
        rO = None
        if rP is not None:
            rO = scO.invert_box(Z_pad, wOc, cut=cut, prev=prevO, force_anchor=force)
            if rO is None and not force:
                rO = scO.invert_box(Z_pad, wOc, cut=cut, force_anchor=True)
                force = True
        if rP is not None and rO is not None:
            WP, wPm, zPm = rP
            WO, wOm, zOm = rO
            if not (_acb_contains(Z_pad, zPm) and _acb_contains(Z_pad, zOm)) and not force:
                rP = scP.invert_box(Z_pad, wPc, cut=cut, force_anchor=True)
                rO = scO.invert_box(Z_pad, wOc, cut=cut, force_anchor=True) if rP is not None else None
                force = True
                if rP is not None and rO is not None:
                    WP, wPm, zPm = rP
                    WO, wOm, zOm = rO
            if rP is not None and rO is not None and _acb_contains(Z_pad, zPm) and _acb_contains(Z_pad, zOm):
                info = (sa, sb, Z, Z_pad, WP, WO, wPm, zPm, wOm, zOm)
                if check_fn is None:
                    ok, payload = True, info
                else:
                    ok, payload = check_fn(*info)
                if ok:
                    results.append(payload)
                    prevP = (wPm, zPm)
                    prevO = (wOm, zOm)
                    wPc = complex(float(wPm.real.mid()), float(wPm.imag.mid()))
                    wOc = complex(float(wOm.real.mid()), float(wOm.imag.mid()))
                    sa_cnt = 0 if force else sa_cnt + 1
                    continue
        if depth >= max_depth:
            raise VerificationError(
                f"cover_1d_pair exceeded max_depth at [{float(sa):.8g}, {float(sb):.8g}] Z={Z} cut={cut} rP={rP is not None} rO={rO is not None}"
            )
        sm = ((sa + sb) / 2).mid()
        stack.append((sm, sb, depth + 1))
        stack.append((sa, sm, depth + 1))
    return results


def certify_part1():
    t0 = time.monotonic()
    pi = arb.pi()
    H = 2 * pi
    d0 = arb(1) / 64

    scP = SCMap("P", H, arb(0))
    scI = SCMap("IN", H - d0, arb(0))
    scO = SCMap("OUT", H + d0, -d0)

    # Reference D(P) = (2/pi)*log(A/16) - (16/pi)*sum_{j odd >= 1} 1/(j*(e^{3j} - 1))
    A = 4 * scP.scale**2
    for i in range(1, 7):
        A *= scP.t[i] ** scP.beta[i]
    q = arb(-3).exp()
    c_sum = sum((q**j / (j * (1 - q**j)) for j in range(1, 30, 2)), arb(0))
    c_sum += arb(0, 2 * q**31 / (1 - q))
    DP = (2 / pi) * (A / 16).log() - (16 / pi) * c_sum
    require(arb("0.0908092928") < DP and DP < arb("0.0908092930"), f"D(P) out of range: {DP}")

    mUL = scP.mass_side(5)
    mUR = scP.mass_side(4)
    print(f"[Part 1] Certified 3 SC maps in {time.monotonic() - t0:.2f}s (R_SC={scP.R})")
    for sc in (scP, scI, scO):
        print(f"  Omega_{sc.name}: max_rel_res={sc.err}, inv_J_norm={sc.norm}")
    print(f"  D(P) = {DP.str(20)}  (in (0.0908092928, 0.0908092930))")
    print(f"  B(P) = {(pi * DP / 2).str(20)}")
    print(f"  m_P^U([1,2]) = {mUL.str(14)},  m_P^U([2,3]) = {mUR.str(14)}")
    return scP, scI, scO, DP, mUL, mUR


# ---------------------------------------------------------------------------
# Part 2: Effective local optimality on 0 < d <= 1/64
# ---------------------------------------------------------------------------
def _kside_bounds(L, HR, sv):
    """Certified (lower, upper) bounds on K_side(sv) = d_su phi(0, sv) for sv in (0, HR]."""
    pi = arb.pi()
    # 1/sinh(pi*s/L) - 1/sinh(pi*(2*HR-s)/L) is strictly decreasing on (0, HR], vanishing at HR.
    s_lo = arb_lo(sv)
    s_hi = amin_hi(arb_hi(sv), arb_hi(HR))
    b_lo = pi * s_lo / L
    b_hi = pi * s_hi / L
    c_hi = pi * (2 * HR - s_hi) / L
    hi = 2 / (L * b_lo.sinh())
    lo = 2 / (L * b_hi.sinh()) - 2 / (L * c_hi.sinh())
    return amax_lo(arb(0), lo), arb_hi(hi)


def _ktop_factor(L, HR):
    """Certified ball enclosing C_top such that K_top(su) = (4/L) * sin(pi*su/L) * C_top."""
    pi = arb.pi()
    al = pi * HR / L
    q = (-al).exp()
    q2 = q * q
    # sum_{m >= 3 odd} m / sinh(m*al) <= 2*q^3*(3 - q^2) / ((1 - q^6)*(1 - q^2)^2)
    tail = 2 * q**3 * (3 - q2) / ((1 - q2**3) * (1 - q2) ** 2)
    return 1 / al.sinh() + arb(0, arb_hi(tail))


def _integrate_phi_pair(L, HR, U0, U1, Ht, b1, b2, r0):
    """Certified lower bound on F_min = (b1 * F1 - b2 * r0^{2/3} * F2)_+ on (U0, U1) x (-U0, Ht)."""
    pi = arb.pi()
    ctop = _ktop_factor(L, HR)
    F1_lo = arb(0)
    F2_hi = arb(0)

    # Top edge V = Ht, U in [U0, U1]
    Nu = 48
    for i in range(Nu):
        ua = U0 + L * i / Nu
        ub = U0 + L * (i + 1) / Nu
        U = make_interval(ua, ub)
        R2 = U * U + Ht * Ht
        th = (Ht / U).atan()
        g1 = (R2 ** (arb(1) / 3)) * (2 * th / 3).sin()
        g2 = (R2 ** (arb(2) / 3)) * (4 * th / 3).sin()
        kt = (4 / L) * (pi * (U - U0) / L).sin() * ctop
        F1_lo += amax_lo(arb(0), arb_lo(g1 * kt)) * arb_lo(ub - ua)
        F2_hi += amax_hi(arb(0), arb_hi(g2 * kt)) * arb_hi(ub - ua)

    # Two side edges U in {U0, U1}, V in [0, Ht] with graded mesh near V = 0
    Nv = 160
    for i in range(Nv):
        t0 = arb(i) / Nv
        t1 = arb(i + 1) / Nv
        va = Ht * t0**3
        vb = Ht * t1**3
        V = make_interval(va, vb)
        dv = vb - va
        klo, khi = _kside_bounds(L, HR, V + U0)
        require(klo >= 0, "kside_lo negative")
        for Uf in (U0, U1):
            R2 = Uf * Uf + V * V
            th = (V / Uf).atan()
            g1 = (R2 ** (arb(1) / 3)) * (2 * th / 3).sin()
            g2 = (R2 ** (arb(2) / 3)) * (4 * th / 3).sin()
            F1_lo += amax_lo(arb(0), arb_lo(g1)) * klo * arb_lo(dv)
            F2_hi += amax_hi(arb(0), arb_hi(g2)) * khi * arb_hi(dv)
    return F1_lo, F2_hi


def _certify_arc_u2_integral(scO, center, R2, phi0, phi1, cut0, cut1, tol_rad='2e-5'):
    """Certified upper bound on int_{phi0}^{phi1} u_out(center + R2 * e^{i*phi})^2 dphi."""
    eps = arb(1) / 200

    def z_arc(a, b):
        ph = make_interval(a, b)
        return center + R2 * acb(ph.cos(), ph.sin())

    def seed_fn(ph_f):
        z = complex(float(center.real.mid()), float(center.imag.mid())) + float(R2.mid()) * np.exp(1j * ph_f)
        return scO.guess_w(z, scO.seed_near_vertex(5, 2.0 + 1j * (scO._Hf + scO._shf + 0.5)), cut="uhp")

    # Build a reliable marching seed at phi_mid
    pm_f = float(((phi0 + phi1) / 2).mid())
    zm_f = complex(float(center.real.mid()), float(center.imag.mid())) + float(R2.mid()) * np.exp(1j * pm_f)
    z_ref = 2.0 + 1j * (scO._Hf + scO._shf + 0.5)
    w_ref = scO.guess_w(z_ref, scO.seed_near_vertex(5, z_ref), cut="uhp")
    w_mid = scO.march_guess(z_ref, zm_f, w_ref, n_steps=20)
    # March from phi_mid down to phi0 + eps and phi0
    z_p0 = complex(float(center.real.mid()), float(center.imag.mid())) + float(R2.mid()) * np.exp(1j * float(phi0.mid()))
    w_p0 = w_mid
    for k in range(1, 25):
        ph = pm_f + (float(phi0.mid()) - pm_f) * (k / 24.0)
        z = complex(float(center.real.mid()), float(center.imag.mid())) + float(R2.mid()) * np.exp(1j * ph)
        w_p0 = scO.guess_w(z, w_p0, cut="uhp" if k < 24 else cut0)
    w_p1 = w_mid
    for k in range(1, 25):
        ph = pm_f + (float(phi1.mid()) - pm_f) * (k / 24.0)
        z = complex(float(center.real.mid()), float(center.imag.mid())) + float(R2.mid()) * np.exp(1j * ph)
        w_p1 = scO.guess_w(z, w_p1, cut="uhp" if k < 24 else cut1)

    def chk(a, b, Z, W):
        u = eval_u_box(W)
        # require modest box width on u^2 so integral stays tight
        u2 = u * u
        return (u2.rad() < arb(tol_rad) or u2.rad() < arb('0.03') * amax_lo(arb(0), u2) or (b - a) < arb(1) / 512), arb_hi(u2) * arb_hi(b - a)

    # Note: phi0 + eps seed from phi0
    w_in0 = scO.guess_w(
        complex(float(center.real.mid()), float(center.imag.mid()))
        + float(R2.mid()) * np.exp(1j * float((phi0 + eps).mid())),
        complex(w_p0.real, max(w_p0.imag, 1e-4)),
        cut="uhp",
    )
    w_e1 = scO.guess_w(
        complex(float(center.real.mid()), float(center.imag.mid()))
        + float(R2.mid()) * np.exp(1j * float((phi1 - eps).mid())),
        complex(w_p1.real, max(w_p1.imag, 1e-4)),
        cut=cut1,
    )
    s_a = sum(cover_1d(scO, z_arc, phi0, phi0 + eps, lambda _: w_p0, cut=cut0, n_init=2, check_fn=chk), arb(0))
    s_b = sum(cover_1d(scO, z_arc, phi0 + eps, phi1 - eps, lambda _: w_in0, cut="uhp", n_init=24, check_fn=chk), arb(0))
    s_c = sum(cover_1d(scO, z_arc, phi1 - eps, phi1, lambda _: w_e1, cut=cut1, n_init=2, check_fn=chk), arb(0))
    return arb_hi(s_a + s_b + s_c)


def _seg_dist_lb(x, y, ax, ay, bx, by):
    """Certified lower bound on Euclidean distance from box (x, y) to segment [(ax, ay), (bx, by)]."""
    vx, vy = bx - ax, by - ay
    v2 = vx * vx + vy * vy
    t = ((x - ax) * vx + (y - ay) * vy) / v2
    t = amin(arb(1), amax(arb(0), t))
    dx = x - (ax + t * vx)
    dy = y - (ay + t * vy)
    dx_min = amax_lo(arb(0), arb_lo(dx), arb_lo(-dx))
    dy_min = amax_lo(arb(0), arb_lo(dy), arb_lo(-dy))
    return arb_lo((dx_min * dx_min + dy_min * dy_min).sqrt())


def _dist_to_upper_lip_lb(x, y, H, d0, s2):
    """Certified lower bound on distance from box (x, y) (inside Omega_q cap Omega_P)
    to the upper boundary (on or above y = H + q_min) and lower boundary (y <= 1)."""
    kL = 1 + d0 / 2
    kR = 3 - d0 / 2
    y_k = H - d0 / 2
    y_ap = H + 1 - d0
    # 5 segments of the lower envelope of Gamma_q^U on [0, 3]
    d1 = _seg_dist_lb(x, y, arb(0), H, arb(1), H)
    d2 = _seg_dist_lb(x, y, arb(1), H, kL, y_k)
    d3 = _seg_dist_lb(x, y, kL, y_k, arb(2), y_ap)
    d4 = _seg_dist_lb(x, y, arb(2), y_ap, kR, y_k)
    d5 = _seg_dist_lb(x, y, kR, y_k, arb(3), H)
    d_low = arb_lo(y - 1)
    # Also ensure (x, y) actually lies strictly below the envelope (if x in [0, 3])
    # (for x overlapping [1, 3], q_min_lb <= H + q_min)
    if x < 1:
        env_lb = H
    elif x > 1 and x < 3:
        env_lb = H + amax(1 - abs(x - 2) - d0, -(x - 1), -(3 - x))
    else:
        env_lb = H - d0 / 2
    require(y < env_lb, f"box ({x}, {y}) not strictly below upper envelope {env_lb}")
    return amin_lo(d1, d2, d3, d4, d5, d_low)


def certify_part2(scP, scI, scO, mUL, mUR):
    t0 = time.monotonic()
    pi = arb.pi()
    s2 = arb(2).sqrt()
    H = 2 * pi
    d0 = arb(1) / 64

    # -----------------------------------------------------------------------
    # 2A. Lower-sector 2-term harmonic barrier on S_L(R_L) for Omega_in
    # -----------------------------------------------------------------------
    RL = frac_to_arb(Fraction(1, 5))
    b1 = frac_to_arb(Fraction(258, 1000))
    b2 = frac_to_arb(Fraction(183, 1000))
    th_eps = frac_to_arb(Fraction(1, 20))

    def z_low_arc(a, b):
        th = make_interval(a, b)
        ang = -pi / 4 + th
        return scI.v[2] + RL * acb(ang.cos(), ang.sin())

    z_lm = 2.0 + 1j * (1.0 + 0.2)
    w_lm = scI.guess_w(z_lm, scI.seed_near_vertex(2, z_lm), cut="uhp")
    # March to th = 0 and th = 3*pi/2
    def march_low(th_target, cut_end):
        wc = w_lm
        th_start = 3.0 * math.pi / 4.0
        for k in range(1, 21):
            th = th_start + (th_target - th_start) * (k / 20.0)
            z = (2.0 + 1.0j) + 0.2 * np.exp(1j * (-math.pi / 4.0 + th))
            wc = scI.guess_w(z, wc, cut="uhp" if k < 20 else cut_end)
        return wc

    w_l0 = march_low(0.0, 2)
    w_l1 = march_low(1.5 * math.pi, 1)

    def chk_low_d0(a, b, Z, W):
        th = make_interval(a, b)
        ang = -pi / 4 + th
        gp = acb(0, RL) * acb(ang.cos(), ang.sin())
        du = (gp / (pi * W * scI.zp(W, cut=2))).imag
        dh = (arb(2) / 3) * b1 * (RL ** (arb(2) / 3)) * (2 * th / 3).cos() - (arb(4) / 3) * b2 * (RL ** (arb(4) / 3)) * (4 * th / 3).cos()
        return (du > dh), None

    def chk_low_d1(a, b, Z, W):
        th = make_interval(a, b)
        ang = -pi / 4 + th
        gp = acb(0, RL) * acb(ang.cos(), ang.sin())
        du = (gp / (pi * W * scI.zp(W, cut=1))).imag
        dh = (arb(2) / 3) * b1 * (RL ** (arb(2) / 3)) * (2 * th / 3).cos() - (arb(4) / 3) * b2 * (RL ** (arb(4) / 3)) * (4 * th / 3).cos()
        return (du < dh), None

    def chk_low_int(a, b, Z, W):
        th = make_interval(a, b)
        u = eval_u_box(W)
        h = b1 * (RL ** (arb(2) / 3)) * (2 * th / 3).sin() - b2 * (RL ** (arb(4) / 3)) * (4 * th / 3).sin()
        return (u > h), None

    w_le0 = scI.guess_w((2.0 + 1j) + 0.2 * np.exp(1j * (-math.pi / 4 + 0.05)), complex(w_l0.real, 1e-4), cut="uhp")
    w_le1 = scI.guess_w((2.0 + 1j) + 0.2 * np.exp(1j * (1.25 * math.pi - 0.05)), complex(w_l1.real, 1e-4), cut=1)
    n_l0 = len(cover_1d(scI, z_low_arc, arb(0), th_eps, lambda _: w_l0, cut=2, n_init=2, check_fn=chk_low_d0))
    n_lm = len(cover_1d(scI, z_low_arc, th_eps, 3 * pi / 2 - th_eps, lambda _: w_le0, cut="uhp", n_init=32, check_fn=chk_low_int))
    n_l1 = len(cover_1d(scI, z_low_arc, 3 * pi / 2 - th_eps, 3 * pi / 2, lambda _: w_le1, cut=1, n_init=2, check_fn=chk_low_d1))
    print(f"[Part 2A] Lower sector barrier RL=0.20 (b1=0.258, b2=0.183) certified ({n_l0}+{n_lm}+{n_l1} boxes)")

    # -----------------------------------------------------------------------
    # 2B. Upper-sector barrier A_0(R_U = 0.40) and direct arc integrals I_U(R_2)
    # -----------------------------------------------------------------------
    RU = frac_to_arb(Fraction(2, 5))
    A0 = frac_to_arb(Fraction(68, 1000))
    ph_eps = frac_to_arb(Fraction(1, 40))

    def z_up_arc(a, b):
        ph = make_interval(a, b)
        ang = -3 * pi / 4 + ph
        return scO.v[5] + RU * acb(ang.cos(), ang.sin())

    z_um = 2.0 + 1j * (scO._Hf + scO._shf + 1.0 - 0.4)
    w_um = scO.guess_w(z_um, scO.seed_near_vertex(5, z_um), cut="uhp")

    def march_up(ph_target, cut_end):
        wc = w_um
        for k in range(1, 17):
            ph = math.pi / 4.0 + (ph_target - math.pi / 4.0) * (k / 16.0)
            z = (2.0 + 1j * (scO._Hf + scO._shf + 1.0)) + 0.4 * np.exp(1j * (-0.75 * math.pi + ph))
            wc = scO.guess_w(z, wc, cut="uhp" if k < 16 else cut_end)
        return wc

    w_u0 = march_up(0.0, 5)
    w_u1 = march_up(0.5 * math.pi, 4)

    def chk_up_d0(a, b, Z, W):
        ph = make_interval(a, b)
        ang = -3 * pi / 4 + ph
        gp = acb(0, RU) * acb(ang.cos(), ang.sin())
        du = (gp / (pi * W * scO.zp(W, cut=5))).imag
        dh = 2 * A0 * RU * RU * (2 * ph).cos()
        return (du < dh), None

    def chk_up_d1(a, b, Z, W):
        ph = make_interval(a, b)
        ang = -3 * pi / 4 + ph
        gp = acb(0, RU) * acb(ang.cos(), ang.sin())
        du = (gp / (pi * W * scO.zp(W, cut=4))).imag
        dh = 2 * A0 * RU * RU * (2 * ph).cos()
        return (du > dh), None

    def chk_up_int(a, b, Z, W):
        ph = make_interval(a, b)
        u = eval_u_box(W)
        h = A0 * RU * RU * (2 * ph).sin()
        return (u < h), None

    w_ue0 = scO.guess_w((2.0 + 1j * (scO._Hf + scO._shf + 1.0)) + 0.4 * np.exp(1j * (-0.75 * math.pi + 0.025)), complex(w_u0.real, 1e-4), cut="uhp")
    w_ue1 = scO.guess_w((2.0 + 1j * (scO._Hf + scO._shf + 1.0)) + 0.4 * np.exp(1j * (-0.25 * math.pi - 0.025)), complex(w_u1.real, 1e-4), cut=4)
    n_u0 = len(cover_1d(scO, z_up_arc, arb(0), ph_eps, lambda _: w_u0, cut=5, n_init=2, check_fn=chk_up_d0))
    n_um = len(cover_1d(scO, z_up_arc, ph_eps, pi / 2 - ph_eps, lambda _: w_ue0, cut="uhp", n_init=16, check_fn=chk_up_int))
    n_u1 = len(cover_1d(scO, z_up_arc, pi / 2 - ph_eps, pi / 2, lambda _: w_ue1, cut=4, n_init=2, check_fn=chk_up_d1))

    e_val = arb(1).exp()
    CU = arb_hi(2 * pi * e_val * e_val * A0 * A0)
    R_small_max = arb_lo(RU * (arb(-1) / 2).exp())
    print(f"[Part 2B] Upper sector barrier RU=0.40 (A0=0.068) certified ({n_u0}+{n_um}+{n_u1} boxes), C_U <= {CU.str(10)}, valid R <= {R_small_max.str(8)}")

    IU = {}
    for num, den in [(45, 100), (60, 100)]:
        R2 = frac_to_arb(Fraction(num, den))
        require(R2 < s2, "R2 >= sqrt(2)")
        IU[(num, den)] = _certify_arc_u2_integral(scO, scO.v[5], R2, -3 * pi / 4, -pi / 4, 5, 4, tol_rad='3e-6')
        print(f"  I_U({num}/{den}) <= {IU[(num, den)].str(10)}")

    def muU_sector_ub(r_arb, R2_key=None):
        R = (r_arb * r_arb + (r_arb + d0) ** 2).sqrt()
        if R2_key is None:
            require(R <= R_small_max, f"R={R} > R_small_max")
            return arb_hi(CU * R**3)
        R2 = frac_to_arb(Fraction(*R2_key))
        require(R < R2, f"R={R} >= R2")
        return arb_hi(2 * IU[R2_key] / (R * (R2 / R).log() ** 2))

    # -----------------------------------------------------------------------
    # 2C. Small-scale c(k_j) via rotated rectangles at r0 = 0.05
    # -----------------------------------------------------------------------
    r0 = frac_to_arb(Fraction(1, 20))
    Ht_sc = frac_to_arb(Fraction(3, 2))
    # Verify scaled rectangle stays inside S_L(RL)
    require(r0 * (arb(2) + Ht_sc * Ht_sc).sqrt() < RL, "scaled rectangle leaves S_L(RL)")
    k_fracs = [Fraction(2), Fraction(5, 2), Fraction(3), Fraction(4), Fraction(5),
               Fraction(7), Fraction(10), Fraction(15), Fraction(25), Fraction(50), Fraction(100)]
    c_nets = []
    for kf in k_fracs:
        ka = frac_to_arb(kf)
        U0 = 1 / (ka * s2)
        U1 = s2
        L_sc = U1 - U0
        HR_sc = Ht_sc + U0
        F1_lo, F2_hi = _integrate_phi_pair(L_sc, HR_sc, U0, U1, Ht_sc, b1, b2, r0)
        Fmin = arb_lo(b1 * F1_lo - b2 * (r0 ** (arb(2) / 3)) * F2_hi)
        require(Fmin > 0, f"Fmin <= 0 at k={kf}")
        ck = arb_lo(Fmin * Fmin / 2)
        # Check R <= R_small_max for r <= r0, delta <= r/k
        fac = (1 + (1 + 1 / ka) ** 2).sqrt()
        require(r0 * fac <= R_small_max, f"R exceeds R_small_max at k={kf}")
        c_net = arb_lo(ck - CU * fac**3 * (r0 ** (arb(8) / 3)))
        require(c_net > 0, f"c_net <= 0 at k={kf}")
        c_nets.append((ka, c_net))
    print(f"[Part 2C] Small-scale c_net(k) certified on {len(k_fracs)} knots (r0=0.05): min={c_nets[0][1].str(8)}, max={c_nets[-1][1].str(8)}")

    # -----------------------------------------------------------------------
    # 2D. Macroscopic mu_q^L lower bounds (u0 = d0 / sqrt(2))
    # -----------------------------------------------------------------------
    u0 = d0 / s2
    w_I_ref_z = 2.0 + 1.08j
    w_I_ref = scI.guess_w(w_I_ref_z, scI.seed_near_vertex(2, w_I_ref_z), cut="uhp")

    def muL_lb(r_frac, ht_frac, side):
        r = frac_to_arb(r_frac)
        ht = frac_to_arb(ht_frac)
        u1 = s2 * r
        L = u1 - u0
        HR = ht + u0
        require(L > 0, "L <= 0")
        if side == "R":
            require(u1 + ht < s2, "right rect crosses x=3")
        else:
            require(u1 + ht < 2 * s2 and r <= 1, "left rect leaves Omega_in")
        require(1 + ht / s2 < H - d0, "rect hits top lip")

        def to_z(u_box, v_box):
            if side == "R":
                return acb(2 + (u_box + v_box) / s2, 1 + (v_box - u_box) / s2)
            return acb(2 - (u_box + v_box) / s2, 1 + (v_box - u_box) / s2)

        def to_zf(uf, vf):
            if side == "R":
                return complex(2.0 + (uf + vf) / math.sqrt(2.0), 1.0 + (vf - uf) / math.sqrt(2.0))
            return complex(2.0 - (uf + vf) / math.sqrt(2.0), 1.0 + (vf - uf) / math.sqrt(2.0))

        F_lo = arb(0)
        # Top edge v = ht, u in [u0, u1]
        ctop = _ktop_factor(L, HR)
        if arb_hi(ctop) > arb("1e-9"):
            zt0 = to_zf(float(u0.mid()), float(ht.mid()))
            wt0 = scI.march_guess(w_I_ref_z, zt0, w_I_ref, n_steps=16)

            def chk_top(a, b, Z, W):
                ub = make_interval(a, b)
                u = eval_u_box(W)
                kt = (4 / L) * (pi * (ub - u0) / L).sin() * ctop
                val = u * kt
                return (val.rad() < arb("5e-4") * amax(arb(1), abs(val)) or (b - a) < L / 64), amax_lo(arb(0), arb_lo(val)) * arb_lo(b - a)

            F_lo += sum(cover_1d(scI, lambda a, b: to_z(make_interval(a, b), ht), u0, u1, lambda _: wt0, cut="uhp", n_init=12, check_fn=chk_top), arb(0))

        # Side edges u in {u0, u1}, v in [v_min, ht] (v_min = 1/5000 drops only a nonnegative contribution)
        v_min = frac_to_arb(Fraction(1, 5000))
        require(v_min < ht, "v_min >= ht")
        for uf_arb in (u0, u1):
            # Parameterize s in [0, 1] -> v = v_min + (ht - v_min) * s^3 (graded near v_min)
            # Start from top (s = 1) or bottom (s = 0); march seed from w_I_ref to v_min via (uf, ht)
            z_top_s = to_zf(float(uf_arb.mid()), float(ht.mid()))
            w_top_s = scI.march_guess(w_I_ref_z, z_top_s, w_I_ref, n_steps=16)
            z_bot_s = to_zf(float(uf_arb.mid()), float(v_min.mid()))
            w_bot_s = scI.march_guess(z_top_s, z_bot_s, w_top_s, n_steps=20)
            dv_tot = ht - v_min

            def z_side(sa, sb):
                s = make_interval(sa, sb)
                v = v_min + dv_tot * s**3
                return to_z(uf_arb, v)

            def chk_side(sa, sb, Z, W):
                va = v_min + dv_tot * sa**3
                vb = v_min + dv_tot * sb**3
                v = make_interval(va, vb)
                u = eval_u_box(W)
                klo, khi = _kside_bounds(L, HR, v + u0)
                if klo <= 0:
                    return True, arb(0)
                # Ensure tight kernel and u interval relative to contribution
                tight_r = (side == "R" and r_frac >= Fraction(1, 5)) or (side == "L" and r_frac >= Fraction(3, 5))
                k_tol = arb("0.012") if tight_r else arb("0.025")
                u_tol = arb("0.010") if tight_r else arb("0.02")
                min_ds = arb(1) / 512 if tight_r else arb(1) / 256
                if (khi - klo) > k_tol * khi and (sb - sa) > min_ds:
                    return False, None
                if u.rad() > u_tol * amax(arb_lo(u), arb("1e-6")) and (sb - sa) > min_ds:
                    return False, None
                return True, amax_lo(arb(0), arb_lo(u)) * klo * arb_lo(vb - va)

            F_lo += sum(cover_1d(scI, z_side, arb(0), arb(1), lambda _: w_bot_s, cut="uhp", n_init=32, check_fn=chk_side), arb(0))
        return arb_lo(F_lo * F_lo / (2 * r))

    muL_R = {}
    for rf, hf in [(Fraction(1, 20), Fraction(1, 5)), (Fraction(2, 25), Fraction(3, 10)),
                   (Fraction(3, 25), Fraction(2, 5)), (Fraction(4, 25), Fraction(1, 2)),
                   (Fraction(1, 5), Fraction(3, 5))]:
        muL_R[rf] = muL_lb(rf, hf, "R")
    muL_L = {}
    for rf, hf in [(Fraction(1, 20), Fraction(1, 5)), (Fraction(7, 50), Fraction(11, 20)),
                   (Fraction(7, 25), Fraction(1, 1)), (Fraction(3, 5), Fraction(3, 2))]:
        muL_L[rf] = muL_lb(rf, hf, "L")
    print("[Part 2D] Macroscopic mu_q^L lower bounds certified:")
    for rf, val in muL_R.items():
        print(f"  RIGHT r={rf} ({float(rf):.2f}): mu_q^L >= {val.str(10)}")
    for rf, val in muL_L.items():
        print(f"  LEFT  r={rf} ({float(rf):.2f}): mu_q^L >= {val.str(10)}")

    # -----------------------------------------------------------------------
    # 2E. Harmonic-measure majorant W(w) >= u_P(w) on q_min
    # -----------------------------------------------------------------------
    knots = [frac_to_arb(q) for q in W_KNOTS_FRAC]
    M_arbs = [dec_to_arb(s) for s in W_M_STR]
    require(len(M_arbs) == len(knots) - 1, "W length mismatch")
    require(all(m >= 0 for m in M_arbs), "negative M_j")
    require(scP.t[4] < knots[0] and knots[-1] < scP.t[6], "W knots outside (t4, t6)")
    for j in range(len(knots) - 1):
        require(knots[j] < knots[j + 1], "W knots not strictly increasing")

    def check_corner_halfdisk(j_vert, delta_f, x_cov_f):
        delta = frac_to_arb(delta_f)
        tv = scP.t[j_vert]
        # Verify W(w)/tau > u_P(w)/tau on [tv - delta, tv + delta] x (0, delta]
        for ix in range(16):
            xs_a = arb_lo(tv - delta); xs_b = arb_hi(tv + delta); xs = make_interval(xs_a + (xs_b - xs_a) * ix / 16, xs_a + (xs_b - xs_a) * (ix + 1) / 16)
            for iy in range(4):
                tau = make_interval(delta * iy / 4, delta * (iy + 1) / 4)
                lhs = arb(0)
                for j, mj in enumerate(M_arbs):
                    if mj == 0:
                        continue
                    a, b = knots[j], knots[j + 1]
                    den = (xs - a) * (xs - b) + tau * tau
                    require(den > 0, f"corner v{j_vert} overlaps [{a},{b}]")
                    uj = tau * (b - a) / den
                    # atan(u)/u >= 1 - u^2/3 for u >= 0
                    lhs += mj * ((b - a) / den) * (1 - uj * uj / 3)
                require(lhs > 1 / xs, f"corner v{j_vert} ratio check failed: {lhs} vs {1/xs}")
        # Verify min_{|w - tv| = delta, Im(w) >= 0} |z_P(w) - z_v| > sqrt(2) * x_cov
        x_cov = frac_to_arb(x_cov_f)
        thresh = s2 * x_cov
        N_sc = 24
        for k in range(N_sc):
            th = make_interval(pi * k / N_sc, pi * (k + 1) / N_sc)
            # Enclose |z'(xi)| on segment [tv, tv + delta e^{i th}] or directly integrate at midpoint + radius
            th_m = pi * (k + arb(1) / 2) / N_sc
            rad_w = arb_hi(delta * (pi / (2 * N_sc)))
            wm = acb(tv + delta * th_m.cos(), delta * th_m.sin())
            # Integrate from tv to wm using u^4
            # Note at k=0 (near +real) and k=N_sc-1 (near -real), th_m is strictly in (0, pi) so wm.imag > 0!
            zm = scP.z_from_vertex(wm, j_vert, tol="1e-13")
            # Bound |z'(w)| on box around wm of radius rad_w (cut along adjoining side if near real axis)
            W_arc = acb(arb(wm.real.mid(), wm.real.rad() + rad_w), arb(wm.imag.mid(), wm.imag.rad() + rad_w))
            if W_arc.imag > 0:
                zp_b = scP.zp(W_arc, cut="uhp")
            elif k < N_sc // 2:
                require(W_arc.real > scP.t[j_vert] and (j_vert == 6 or W_arc.real < scP.t[j_vert + 1]), 'corner arc cut+')
                zp_b = scP.zp(W_arc, cut=j_vert)
            else:
                require(W_arc.real < scP.t[j_vert] and W_arc.real > scP.t[j_vert - 1], 'corner arc cut-')
                zp_b = scP.zp(W_arc, cut=j_vert - 1)
            dist_lb = abs(zm - scP.v[j_vert]) - abs(zp_b) * (s2 * rad_w)
            require(dist_lb > thresh, f"corner v{j_vert} arc k={k}: dist_lb={dist_lb} <= {thresh}")

    x6 = Fraction(1, 40000)
    x4 = Fraction(1, 1000)
    check_corner_halfdisk(6, Fraction(1, 2), x6)
    check_corner_halfdisk(4, Fraction(1, 20), x4)

    def chk_W_gt_u(a, b, Z, W):
        return (eval_W_minus_u_centered(W, knots, M_arbs) > 0), None

    # 4 straight segments of q_min
    z_q_mid = 2.0 + 1j * (scP._Hf + 1.0 - 1.0 / 64.0)
    w_q_mid = scP.guess_w(z_q_mid, scP.seed_near_vertex(5, z_q_mid), cut="uhp")
    z_q_kL = (1.0 + 1.0 / 128.0) + 1j * (scP._Hf - 1.0 / 128.0)
    z_q_kR = (3.0 - 1.0 / 128.0) + 1j * (scP._Hf - 1.0 / 128.0)
    w_q_kL = scP.march_guess(z_q_mid, z_q_kL, w_q_mid, n_steps=40)
    w_q_kR = scP.march_guess(z_q_mid, z_q_kR, w_q_mid, n_steps=40)
    # Near x=1: use log-spacing s in [0, 1] -> x = 1 + x6 * (d0/(2*x6))^s, or direct power s^3
    x6_a = frac_to_arb(x6)
    x4_a = frac_to_arb(x4)
    kL_a = 1 + d0 / 2
    kR_a = 3 - d0 / 2

    z_q_1e = (1.0 + float(x6)) + 1j * (scP._Hf - float(x6))
    w_q_1e = w_q_kL
    for i in range(1, 25):
        dx = (1.0 / 128.0) * (float(x6) * 128.0) ** (i / 24.0)
        w_q_1e = scP.guess_w((1.0 + dx) + 1j * (scP._Hf - dx), w_q_1e, cut="uhp")

    def z_q_seg1(sa, sb):
        # s in [0, 1] -> dx = x6 * exp(s * log(d0/(2*x6)))
        s = make_interval(sa, sb)
        dx = x6_a * (s * (d0 / (2 * x6_a)).log()).exp()
        return acb(1 + dx, H - dx)

    def z_q_seg2(sa, sb):
        x = make_interval(sa, sb)
        return acb(x, H + (x - 1) - d0)

    def z_q_seg3(sa, sb):
        x = make_interval(sa, sb)
        return acb(x, H + (3 - x) - d0)

    def z_q_seg4(sa, sb):
        s = make_interval(sa, sb)
        dx = (d0 / 2) * (s * (2 * x4_a / d0).log()).exp()
        return acb(3 - dx, H - dx)

    n_q1 = len(cover_1d(scP, z_q_seg1, arb(0), arb(1), lambda _: w_q_1e, cut="uhp", n_init=24, check_fn=chk_W_gt_u))
    n_q2 = len(cover_1d(scP, z_q_seg2, kL_a, arb(2), lambda _: w_q_kL, cut="uhp", n_init=80, check_fn=chk_W_gt_u))
    n_q3 = len(cover_1d(scP, z_q_seg3, arb(2), kR_a, lambda _: w_q_mid, cut="uhp", n_init=80, check_fn=chk_W_gt_u))
    n_q4 = len(cover_1d(scP, z_q_seg4, arb(0), arb(1), lambda _: w_q_kR, cut="uhp", n_init=20, check_fn=chk_W_gt_u))
    print(f"[Part 2E] Harmonic majorant W > u_P on q_min certified ({n_q1}+{n_q2}+{n_q3}+{n_q4} boxes + 2 corner disks)")

    # -----------------------------------------------------------------------
    # 2F. Three Cauchy-Rellich upper bounds on mu_q^U
    # -----------------------------------------------------------------------
    y0 = H - frac_to_arb(Fraction(1, 1))
    y0_f = float(y0.mid())
    yco = frac_to_arb(Fraction(3, 50))  # 0.06
    eta = frac_to_arb(Fraction(1, 40))  # 0.025
    y_top_c = H + 1 - yco

    # Shared seed at (2, y_top_c) and (2, y0)
    z_ct = 2.0 + 1j * (scP._Hf + 1.0 - 0.06)
    z_cb = 2.0 + 1j * y0_f
    wP_ct = scP.guess_w(z_ct, scP.seed_near_vertex(5, z_ct), cut="uhp")
    wO_ct = scO.guess_w(z_ct, scO.seed_near_vertex(5, z_ct), cut="uhp")
    wP_cb = scP.march_guess(z_ct, z_cb, wP_ct, n_steps=20)
    wO_cb = scO.march_guess(z_ct, z_cb, wO_ct, n_steps=20)

    def max_Phi_edge(z0_a, z1_a, wP0, wO0, cut="uhp", n_init=16):
        dz = z1_a - z0_a

        def zb(a, b):
            s = make_interval(a, b)
            return z0_a + dz * s

        def chk(a, b, Z, Z_pad, WP, WO, wPm, zPm, wOm, zOm):
            df_ub, du_ub, df_m, du_m, _, _ = eval_pair_centered(scP, scO, Z_pad, WP, WO, wPm, zPm, wOm, zOm, cut=cut)
            Wc = eval_W_centered(WP, knots, M_arbs)
            Wm = eval_W_signed(wPm, knots, M_arbs)
            if not (Wc.is_finite() and Wm.is_finite() and du_ub.is_finite() and du_m.is_finite()):
                return False, None
            phi_ub = arb_hi(Wc + du_ub)
            phi_m = arb_lo(Wm + du_m)
            if (phi_ub - phi_m) > arb("1e-4") and (b - a) > arb(1) / 256:
                return False, None
            return True, phi_ub

        return amax_hi(*cover_1d_pair(scP, scO, zb, arb(0), arb(1), wP0, wO0, cut=cut, n_init=n_init, check_fn=chk))

    def integrate_seg_err(z0_a, z1_a, wP0, wO0, dg_fn, cut="uhp", n_init=24, tol_gap="3e-4"):
        dz = z1_a - z0_a
        seg_len = abs(dz)
        tg = arb(tol_gap)

        def zb(a, b):
            s = make_interval(a, b)
            return z0_a + dz * s

        def chk(a, b, Z, Z_pad, WP, WO, wPm, zPm, wOm, zOm):
            df_ub, du_ub, df_m, du_m, fP_ub, fPm = eval_pair_centered(
                scP, scO, Z_pad, WP, WO, wPm, zPm, wOm, zOm, cut=cut
            )
            if not (df_ub.is_finite() and du_ub.is_finite() and fP_ub.is_finite()):
                return False, None
            res_dg = dg_fn(Z, WP, wPm, df_ub, du_ub, df_m, du_m)
            if res_dg is None:
                return False, None
            dg_ub, dg_m = res_dg
            val_ub = arb_hi(dg_ub * (2 * fP_ub + dg_ub))
            val_m = arb_lo(dg_m * (2 * abs(fPm) + dg_m))
            if (val_ub - val_m) > tg and (b - a) > arb(1) / 512:
                return False, None
            return True, arb_hi(val_ub * arb_hi(seg_len) * arb_hi(b - a))

        return arb_hi(sum(cover_1d_pair(scP, scO, zb, arb(0), arb(1), wP0, wO0, cut=cut, n_init=n_init, check_fn=chk), arb(0)))

    def dg_interior(Z, WP, wPm, df_ub, du_ub, df_m, du_m):
        rho = amin_lo(
            _dist_to_upper_lip_lb(Z.real, Z.imag, H, d0, s2),
            arb_lo(Z.real),
            arb_lo(3 - Z.real),
        )
        if not (rho > 0):
            return None
        Wc = eval_W_centered(WP, knots, M_arbs)
        Wm = eval_W_signed(wPm, knots, M_arbs)
        if not (Wc.is_finite() and Wm.is_finite() and du_m.is_finite() and df_m.is_finite()):
            return None
        phi_ub = amax_hi(arb(0), arb_hi(Wc + du_ub))
        phi_m = amax_lo(arb(0), arb_lo(Wm + du_m))
        return arb_hi(df_ub + 2 * phi_ub / rho), arb_lo(df_m + 2 * phi_m / rho)

    # Center segment x = 2, y in [y0, y_top_c]
    err_c = integrate_seg_err(acb(2, y0), acb(2, y_top_c), wP_cb, wO_cb, dg_interior, n_init=48, tol_gap="1e-4")

    # Apex notch at x = 2
    R1_2 = (eta**2 + yco**2).sqrt()
    R2_2 = R1_2 * (arb(1) / 4).exp()
    require(R2_2 <= RU, "R2_2 > RU")
    bulk2 = arb_hi((pi * e_val / 2) * A0**2 * R1_2**4 / eta)
    tailP_2 = arb_hi((arb(8) / 3) * A0**2 * yco**3)

    def shelf_ub(x_start, x_end, y_val, wP0, wO0, n_init=12):
        def zb(a, b):
            return acb(make_interval(a, b), y_val)

        def chk(a, b, Z, Z_pad, WP, WO, wPm, zPm, wOm, zOm):
            df_ub, du_ub, df_m, du_m, fP_ub, fPm = eval_pair_centered(
                scP, scO, Z_pad, WP, WO, wPm, zPm, wOm, zOm, cut="uhp"
            )
            if not (df_ub.is_finite() and du_ub.is_finite() and fP_ub.is_finite()):
                return False, None
            res_dg = dg_interior(Z, WP, wPm, df_ub, du_ub, df_m, du_m)
            if res_dg is None:
                return False, None
            dg_ub, dg_m = res_dg
            fq_ub = fP_ub + dg_ub
            fq_m = arb_lo(abs(fPm)) + dg_m
            if (fq_ub * fq_ub - fq_m * fq_m) > arb("2e-3") and (b - a) > (x_end - x_start) / 128:
                return False, None
            return True, arb_hi(fq_ub * fq_ub * arb_hi(b - a))

        return arb_hi(sum(cover_1d_pair(scP, scO, zb, x_start, x_end, wP0, wO0, n_init=n_init, check_fn=chk), arb(0)))

    shelfR = shelf_ub(arb(2), 2 + eta, y_top_c, wP_ct, wO_ct)
    z_shL = (2.0 - 0.025) + 1j * (scP._Hf + 1.0 - 0.06)
    wP_shL = scP.guess_w(z_shL, wP_ct)
    wO_shL = scO.guess_w(z_shL, wO_ct)
    shelfL = shelf_ub(2 - eta, arb(2), y_top_c, wP_shL, wO_shL)
    print(f"[Part 2F] Apex x=2: err_c={err_c.str(8)}, bulk2={bulk2.str(8)}, shelfR={shelfR.str(8)}, shelfL={shelfL.str(8)}, tailP_2={tailP_2.str(8)}")

    # --- Contour 1: [2, 3] ---
    def march_pair(z_from, z_to, wP0, wO0, n_st=16):
        return scP.march_guess(z_from, z_to, wP0, n_st), scO.march_guess(z_from, z_to, wO0, n_st)

    def box_Phi_right(x_min, r_ref):
        # Rectangle [x_min, 3] x [y0 - r_ref, y0 + r_ref]; Phi = 0 on x = 3
        y_lo = y0 - r_ref
        y_hi = y0 + r_ref
        require(y_hi < H - d0 and y_lo > 1, "right refl box leaves domain")
        x_sf = float(x_min.mid())
        wP_a, wO_a = march_pair(z_cb, x_sf + 1j * float(y_lo.mid()), wP_cb, wO_cb)
        wP_b, wO_b = march_pair(x_sf + 1j * float(y_lo.mid()), x_sf + 1j * float(y_hi.mid()), wP_a, wO_a)
        m1 = max_Phi_edge(acb(x_min, y_lo), acb(x_min, y_hi), wP_a, wO_a, cut="uhp", n_init=12)
        # Top edge [x_min, 2.95] uhp + [2.95, 3.0] side_3
        x_sw = frac_to_arb(Fraction(59, 20))
        wP_t1, wO_t1 = march_pair(x_sf + 1j * float(y_hi.mid()), 2.95 + 1j * float(y_hi.mid()), wP_b, wO_b)
        m2a = max_Phi_edge(acb(x_min, y_hi), acb(x_sw, y_hi), wP_b, wO_b, cut="uhp", n_init=12)
        m2b = max_Phi_edge(acb(x_sw, y_hi), acb(3, y_hi), wP_t1, wO_t1, cut=3, n_init=4)
        wP_b1, wO_b1 = march_pair(x_sf + 1j * float(y_lo.mid()), 2.95 + 1j * float(y_lo.mid()), wP_a, wO_a)
        m3a = max_Phi_edge(acb(x_min, y_lo), acb(x_sw, y_lo), wP_a, wO_a, cut="uhp", n_init=12)
        m3b = max_Phi_edge(acb(x_sw, y_lo), acb(3, y_lo), wP_b1, wO_b1, cut=3, n_init=4)
        return amax_hi(m1, m2a, m2b, m3a, m3b)

    x_b1 = frac_to_arb(Fraction(27, 10))  # 2.7
    x_b3 = frac_to_arb(Fraction(59, 20))  # 2.95
    wP_b1, wO_b1 = march_pair(z_cb, 2.7 + 1j * y0_f, wP_cb, wO_cb, 12)
    wP_b3, wO_b3 = march_pair(2.7 + 1j * y0_f, 2.95 + 1j * y0_f, wP_b1, wO_b1, 8)

    def make_dg_refl(Phi_max, r_ref):
        c_ref = arb_hi(4 * Phi_max / (pi * r_ref))
        return lambda Z, WP, wPm, df_ub, du_ub, df_m, du_m: (arb_hi(df_ub + c_ref), arb_lo(df_m + c_ref))

    err_br1 = integrate_seg_err(acb(2, y0), acb(x_b1, y0), wP_cb, wO_cb, dg_interior, n_init=24, tol_gap="1e-4")
    r_br3 = frac_to_arb(Fraction(4, 5))   # 0.80
    Phi_br3 = box_Phi_right(x_b1 - r_br3, r_br3)
    dg_br3 = make_dg_refl(Phi_br3, r_br3)
    err_br3a = integrate_seg_err(acb(x_b1, y0), acb(x_b3, y0), wP_b1, wO_b1, dg_br3, n_init=12, tol_gap="1e-4")
    err_br3b = integrate_seg_err(acb(x_b3, y0), acb(3, y0), wP_b3, wO_b3, dg_br3, cut=3, n_init=6, tol_gap="1e-4")
    err_br = arb_hi(err_br1 + err_br3a + err_br3b)
    muU_23 = arb_hi(mUR + err_c + bulk2 + shelfL + tailP_2 + err_br)
    print(f"  [2, 3]: err_br={err_br.str(8)} (br1={err_br1.str(7)}, Phi3={Phi_br3.str(7)}) => mu_q^U([2,3]) <= {muU_23.str(10)}")

    # --- Contour 2: [1.40, 2] ---
    a_cut = frac_to_arb(Fraction(7, 5))
    y_a = H + (a_cut - 1)
    ycoL = frac_to_arb(Fraction(3, 50))   # 0.06
    etaL = frac_to_arb(Fraction(3, 100))  # 0.03
    R2L = frac_to_arb(Fraction(7, 50))    # 0.14
    R1L = (etaL**2 + ycoL**2).sqrt()
    require(R1L < R2L and R2L < (a_cut - 1) * s2 and R2L < (2 - a_cut) * s2, "L-notch disk invalid")
    require(y_a - ycoL < H + (a_cut - etaL - 1) - d0, "L-notch shelf hits Gamma_q^U")

    I_notch = _certify_arc_u2_integral(scO, acb(a_cut, y_a), R2L, -3 * pi / 4, pi / 4, 5, 5, tol_rad='2e-5')
    bulkL = arb_hi(I_notch / (2 * etaL * (R2L / R1L).log()))

    # Enclose t_a on side 5 with z_P(t_a) = (1.40, y_a)
    z_af = 1.40 + 1j * (scP._Hf + 0.40)
    z_ab_f = 1.40 + 1j * y0_f
    z_at_f = 1.40 + 1j * (scP._Hf + 0.40 - 0.06)
    wP_ab, wO_ab = march_pair(z_cb, z_ab_f, wP_cb, wO_cb, 16)
    wP_at, wO_at = march_pair(z_ab_f, z_at_f, wP_ab, wO_ab, 20)
    # March up to z_af on side 5 for scP
    wP_top = scP.march_guess(z_at_f, 1.40 + 1j * (scP._Hf + 0.399), wP_at, n_steps=10)
    wP_ta = scP.guess_w(z_af, complex(wP_top.real, 0.0), cut=5)
    res_ta = scP.invert_box(acb(a_cut, y_a), wP_ta, cut=5)
    require(res_ta is not None, "failed to invert t_a")
    ta_hi = arb_hi(res_ta[0].real)
    require(scP.t[5] < ta_hi and ta_hi < scP.t[6], f"ta_hi={ta_hi} out of (t5, t6)")
    mP_a2 = scP.mass_subarc(5, 5, ta_hi)

    err_bm = integrate_seg_err(acb(a_cut, y0), acb(2, y0), wP_ab, wO_ab, dg_interior, n_init=12, tol_gap="2e-4")
    err_a = integrate_seg_err(acb(a_cut, y0), acb(a_cut, y_a - ycoL), wP_ab, wO_ab, dg_interior, n_init=40, tol_gap="2e-4")
    z_asL = 1.37 + 1j * (scP._Hf + 0.34)
    wP_asL, wO_asL = march_pair(z_at_f, z_asL, wP_at, wO_at, 6)
    shelf_a = shelf_ub(a_cut - etaL, a_cut, y_a - ycoL, wP_asL, wO_asL, n_init=16)

    # tailP_a = int_{y_a - ycoL}^{y_a} |f_P(a_cut, y)|^2 dy (on side 5, analytic across boundary)
    def chk_tail_a(a, b, Z, W):
        f2 = abs(eval_f_box(scP, W, cut=5)) ** 2
        if f2.rad() > arb("2e-3") and (b - a) > ycoL / 128:
            return False, None
        return True, arb_hi(f2) * (b - a)

    wP_at_c = complex(wP_at.real, wP_at.imag)
    tailP_a = arb_hi(sum(cover_1d(scP, lambda a, b: acb(a_cut, make_interval(a, b)), y_a - ycoL, y_a, lambda _: wP_at_c, cut=5, n_init=12, check_fn=chk_tail_a), arb(0)))
    muU_a2 = arb_hi(mP_a2 + err_bm + err_a + bulkL + shelf_a + tailP_a + err_c + bulk2 + shelfR + tailP_2)
    print(f"  [1.40, 2]: mP={arb_hi(mP_a2).str(8)}, bulkL={bulkL.str(8)}, err_a={err_a.str(8)}, shelf_a={shelf_a.str(8)}, tailP_a={tailP_a.str(8)} => mu_q^U([1.4,2]) <= {muU_a2.str(10)}")

    # --- Contour 3: [1, 2] via xL = 0.50 ---
    xL = frac_to_arb(Fraction(1, 2))
    r_refl = frac_to_arb(Fraction(2, 5))  # 0.40
    z_lb_f = 0.50 + 1j * y0_f
    wP_lb, wO_lb = march_pair(z_ab_f, z_lb_f, wP_ab, wO_ab, 20)
    err_bl_1 = integrate_seg_err(acb(xL, y0), acb(a_cut, y0), wP_lb, wO_lb, dg_interior, n_init=20, tol_gap="2e-4")
    err_bl = arb_hi(err_bl_1 + err_bm)

    # Box [0.10, 0.90] x [H - 0.80, H]; Phi = 0 on y = H
    x_tl = xL - r_refl  # 0.10
    x_tr = xL + r_refl  # 0.90
    y_tb = H - 2 * r_refl  # H - 0.80
    y_sw = H - frac_to_arb(Fraction(1, 200))
    wP_tl0, wO_tl0 = march_pair(z_lb_f, 0.10 + 1j * float(y_tb.mid()), wP_lb, wO_lb, 24)
    wP_tr0, wO_tr0 = march_pair(z_lb_f, 0.90 + 1j * float(y_tb.mid()), wP_lb, wO_lb, 20)
    m_bot = max_Phi_edge(acb(x_tl, y_tb), acb(x_tr, y_tb), wP_tl0, wO_tl0, cut="uhp", n_init=20)
    wP_tl1, wO_tl1 = march_pair(0.10 + 1j * float(y_tb.mid()), 0.10 + 1j * float(y_sw.mid()), wP_tl0, wO_tl0, 24)
    m_l1 = max_Phi_edge(acb(x_tl, y_tb), acb(x_tl, y_sw), wP_tl0, wO_tl0, cut="uhp", n_init=20)
    m_l2 = max_Phi_edge(acb(x_tl, y_sw), acb(x_tl, H), wP_tl1, wO_tl1, cut=6, n_init=4)
    wP_tr1, wO_tr1 = march_pair(0.90 + 1j * float(y_tb.mid()), 0.90 + 1j * float(y_sw.mid()), wP_tr0, wO_tr0, 24)
    m_r1 = max_Phi_edge(acb(x_tr, y_tb), acb(x_tr, y_sw), wP_tr0, wO_tr0, cut="uhp", n_init=20)
    m_r2 = max_Phi_edge(acb(x_tr, y_sw), acb(x_tr, H), wP_tr1, wO_tr1, cut=6, n_init=4)
    Phi_top = amax_hi(m_bot, m_l1, m_l2, m_r1, m_r2)

    y_refl_sw = H - r_refl
    y_l_cut = H - frac_to_arb(Fraction(1, 20))
    err_l_lo = integrate_seg_err(acb(xL, y0), acb(xL, y_refl_sw), wP_lb, wO_lb, dg_interior, n_init=24, tol_gap="3e-4")
    wP_lr, wO_lr = march_pair(z_lb_f, 0.50 + 1j * float(y_refl_sw.mid()), wP_lb, wO_lb, 16)
    wP_lc, wO_lc = march_pair(0.50 + 1j * float(y_refl_sw.mid()), 0.50 + 1j * float(y_l_cut.mid()), wP_lr, wO_lr, 16)
    dg_l_hi = make_dg_refl(Phi_top, r_refl)
    err_l_hi1 = integrate_seg_err(acb(xL, y_refl_sw), acb(xL, y_l_cut), wP_lr, wO_lr, dg_l_hi, cut="uhp", n_init=12, tol_gap="4e-4")
    err_l_hi2 = integrate_seg_err(acb(xL, y_l_cut), acb(xL, H), wP_lc, wO_lc, dg_l_hi, cut=6, n_init=4, tol_gap="4e-4")
    err_l = arb_hi(err_l_lo + err_l_hi1 + err_l_hi2)

    # Flat subtraction on [0.50, 1] x {H}: enclose t_{xL} with z_P(t_{xL}) = (0.50, H)
    wP_lh = scP.march_guess(0.50 + 1j * float(y_refl_sw.mid()), 0.50 + 1j * (scP._Hf - 0.001), wP_lr, n_steps=12)
    wP_txL = scP.guess_w(0.50 + 1j * scP._Hf, complex(wP_lh.real, 0.0), cut=6)
    res_txL = scP.invert_box(acb(xL, H), wP_txL, cut=6)
    require(res_txL is not None, "failed to invert t_{xL}")
    txL_hi = arb_hi(res_txL[0].real)
    require(txL_hi > scP.t[6], "txL_hi <= t6")

    # Integrate int_{t6}^{txL_hi} [du^2 - max(du - dW, 0)^2] / |z_P'(t)| dt via t = t6 + h * u^4
    h_f = txL_hi - scP.t[6]
    # Note (t - t6)^{-1/4} * 4 h u^3 = 4 h^{3/4} u^2 (smooth at u = 0!)
    flat_diff = arb(0)
    N_f = 256
    for i in range(N_f):
        u = make_interval(arb(i) / N_f, arb(i + 1) / N_f)
        dt = h_f * u**4
        t = scP.t[6] + dt
        du = 1 / (pi * t)
        dW = arb(0)
        for j, mj in enumerate(M_arbs):
            if mj == 0:
                continue
            a, b = knots[j], knots[j + 1]
            dW += mj * (b - a) / (pi * (t - a) * (t - b))
        rem = amax_lo(arb(0), arb_lo(du - dW))
        num = du * du - rem * rem
        zp_rest = scP.scale
        for idx in range(6):
            zp_rest *= (t - scP.t[idx]) ** scP.beta[idx]
        val = 4 * (h_f ** (arb(3) / 4)) * u * u * num / zp_rest
        flat_diff += arb_hi(val) / N_f
    flat_diff = arb_hi(flat_diff)
    muU_12 = arb_hi(mUL + err_bl + err_l + flat_diff + err_c + bulk2 + shelfR + tailP_2)
    print(f"  [1, 2]: Phi_top={Phi_top.str(7)}, bl={err_bl.str(8)}, l={err_l.str(8)}, flat={flat_diff.str(8)} => mu_q^U([1,2]) <= {muU_12.str(10)}")

    # -----------------------------------------------------------------------
    # 2G. Overlap chain on [0.05, 1.00] and final layer integration
    # -----------------------------------------------------------------------
    M_min = frac_to_arb(Fraction(3, 10000))  # 0.0003

    def check_step(label, r_lo_f, r_hi_f, muL_val, muU_val):
        gap = arb_lo(muL_val - muU_val)
        print(f"  {label} [{float(r_lo_f):.2f}, {float(r_hi_f):.2f}]: muL>={muL_val.str(9)}, muU<={muU_val.str(9)}, diff>={gap.str(8)}")
        require(gap >= M_min, f"{label} [{r_lo_f},{r_hi_f}]: diff {gap} < M_min={M_min}")

    print("[Part 2G] Macroscopic overlap chain on [0.05, 1.00] (target diff >= 0.0003):")
    # Right chain: [0.05, 0.08], [0.08, 0.12], [0.12, 0.16], [0.16, 0.20], [0.20, 1.00]
    check_step("R", Fraction(1, 20), Fraction(2, 25), muL_R[Fraction(1, 20)], muU_sector_ub(frac_to_arb(Fraction(2, 25)), None))
    check_step("R", Fraction(2, 25), Fraction(3, 25), muL_R[Fraction(2, 25)], muU_sector_ub(frac_to_arb(Fraction(3, 25)), None))
    check_step("R", Fraction(3, 25), Fraction(4, 25), muL_R[Fraction(3, 25)], muU_sector_ub(frac_to_arb(Fraction(4, 25)), None))
    check_step("R", Fraction(4, 25), Fraction(1, 5), muL_R[Fraction(4, 25)], muU_sector_ub(frac_to_arb(Fraction(1, 5)), (45, 100)))
    check_step("R", Fraction(1, 5), Fraction(1, 1), muL_R[Fraction(1, 5)], muU_23)

    # Left chain: [0.05, 0.14], [0.14, 0.28], [0.28, 0.60], [0.60, 1.00]
    check_step("L", Fraction(1, 20), Fraction(7, 50), muL_L[Fraction(1, 20)], muU_sector_ub(frac_to_arb(Fraction(7, 50)), None))
    check_step("L", Fraction(7, 50), Fraction(7, 25), muL_L[Fraction(7, 50)], muU_sector_ub(frac_to_arb(Fraction(7, 25)), (60, 100)))
    check_step("L", Fraction(7, 25), Fraction(3, 5), muL_L[Fraction(7, 25)], muU_a2)
    check_step("L", Fraction(3, 5), Fraction(1, 1), muL_L[Fraction(3, 5)], muU_12)

    # Layer integration on (0, d0]
    cap = arb_lo(M_min / ((d0 / 2) ** (arb(1) / 3)))
    c_caps = [amin_lo(cn, cap) for _, cn in c_nets]
    pos_sum = arb(0)
    for i, (ka, _) in enumerate(c_nets):
        inv_hi = arb(0) if i == len(c_nets) - 1 else 1 / c_nets[i + 1][0]
        pos_sum += c_caps[i] * (1 / ka - inv_hi)
    A_pos = arb_lo((arb(3) / 14) * (arb(2) ** (arb(-1) / 3)) * pos_sum)
    k_start = c_nets[0][0]
    require(2 * k_start >= 1, "2*k_start < 1")
    neg_fac = (k_start**2 + (k_start + 1) ** 2).sqrt()
    require(neg_fac * d0 <= R_small_max, "negative region exceeds R_small_max")
    A_neg = arb_hi((CU / 4) * neg_fac**3)
    c_star = arb_lo(2 * (A_pos - A_neg * (d0 ** (arb(8) / 3))))
    require(c_star > 0, f"c_star <= 0: A_pos={A_pos}, A_neg*d0^(8/3)={A_neg * (d0 ** (arb(8)/3))}")
    ratio = A_pos / (A_neg * (d0 ** (arb(8) / 3)))
    print(f"  A_pos >= {A_pos.str(10)}, A_neg * d0^(8/3) <= {(A_neg * (d0 ** (arb(8)/3))).str(10)}, ratio >= {arb_lo(ratio).str(6)}x")
    print(f"  c_* >= {c_star.str(10)} > 0  (D(P) - D(p) >= c_* * d^(4/3) for all d in (0, 1/64])")
    print(f"[Part 2] Completed in {time.monotonic() - t0:.2f}s")
    return c_star


# ---------------------------------------------------------------------------
# Part 3: Global exclusion on d in [1/64, 1] (261 exact rational leaves)
# ---------------------------------------------------------------------------
NODES_L = (Fraction(1), Fraction(42, 32), Fraction(52, 32), Fraction(59, 32), Fraction(2))
NODES_R = (Fraction(2), Fraction(74, 32), Fraction(3))
ALL_KNOTS = NODES_L + NODES_R[1:]
DX_L = tuple(NODES_L[i + 1] - NODES_L[i] for i in range(4))
DX_R = tuple(NODES_R[i + 1] - NODES_R[i] for i in range(2))


def tighten_exact(box):
    a1, b1 = box[0]
    a2, b2 = box[1]
    a3, b3 = box[2]
    ad, bd = box[3]
    aR, bR = box[4]
    L1, L2, L3, L4 = (2 * dx for dx in DX_L)
    R1, R2 = (2 * dx for dx in DX_R)
    for _ in range(5):
        a1 = max(a1, Fraction(0))
        b1 = min(b1, L1)
        a2 = max(a2, a1)
        b2 = min(b2, b1 + L2)
        a1 = max(a1, a2 - L2)
        b1 = min(b1, b2)
        a3 = max(a3, a2)
        b3 = min(b3, b2 + L3)
        a2 = max(a2, a3 - L3)
        b2 = min(b2, b3)
        ad = max(ad, a3)
        bd = min(bd, b3 + L4)
        a3 = max(a3, ad - L4)
        b3 = min(b3, bd)
        aR = max(aR, Fraction(0), ad - R1)
        bR = min(bR, bd, R2)
        ad = max(ad, aR)
        bd = min(bd, bR + R1)
    if a1 > b1 or a2 > b2 or a3 > b3 or ad > bd or aR > bR:
        return None
    return [(a1, b1), (a2, b2), (a3, b3), (ad, bd), (aR, bR)]


def build_walls(box, n):
    ranges = [(Fraction(0), Fraction(0))] + list(box) + [(Fraction(0), Fraction(0))]
    points = set(ALL_KNOTS)
    points.update(Fraction(1) + Fraction(2 * i, n) for i in range(n + 1))
    for i, (x, y) in enumerate(zip(ALL_KNOTS, ALL_KNOTS[1:])):
        (l, u), (r, v) = ranges[i:i + 2]
        if y <= 2:
            pair = (y - (r - l) / 2, x + (v - u) / 2)
        else:
            pair = (x + (l - r) / 2, y - (u - v) / 2)
        points.update(z for z in pair if x < z < y)
    for i in range(10):
        for c in (1, 2, 3):
            for sgn in (1, -1):
                z = c + sgn * Fraction(1, 32 * (2**i))
                if 1 < z < 3:
                    points.add(z)
    X = sorted(points)
    L, U = [], []
    for z in X:
        i = next(idx for idx in range(6) if ALL_KNOTS[idx] <= z <= ALL_KNOTS[idx + 1])
        x, y = ALL_KNOTS[i:i + 2]
        (l, u), (r, v) = ranges[i:i + 2]
        if y <= 2:
            lo = max(l, r - 2 * (y - z))
            hi = min(v, u + 2 * (z - x))
        else:
            lo = max(r, l - 2 * (z - x))
            hi = min(u, v + 2 * (y - z))
        require(0 <= lo <= hi, f"invalid wall ordering at z={z}: {lo} > {hi}")
        P_val = 1 - abs(z - 2)
        L.append(P_val - lo)
        U.append(P_val - hi)
    require(L[0] == U[0] == L[-1] == U[-1] == 0, "wall endpoints not zero")
    require(X[0] == 1 and X[-1] == 3, "X endpoints wrong")
    return X, L, U


def s_grid(n):
    require(n % 2 == 0 and n >= 64, f"invalid n={n}")
    m = n // 2
    return (
        [Fraction(i * i, 2 * m * m) for i in range(m)]
        + [1 - Fraction(i * i, 2 * m * m) for i in range(m, -1, -1)]
    )


def propose_trial(X, L, U, n):
    """Uncertified sparse-FEM proposal for the narrowed domain; immediately quantized later."""
    nx = len(X) - 1
    ny = n
    ss = 2.0 * np.pi * np.array([float(v) for v in s_grid(ny)], dtype=float)
    ds = np.diff(ss)[None, :]
    mx = nx
    my = ny - 1
    ntot = mx * my
    k_max = 3 * ny
    ks = np.arange(1, k_max + 1, dtype=float)
    a_k = ks / 2.0
    d_k = a_k / np.tanh(a_k)
    l_k = np.where((ks.astype(int) % 2) == 1, 2.0 / (np.pi * np.sinh(a_k)), 0.0)
    sn = np.sin(a_k[:, None] * ss[None, :])
    sn[:, [0, -1]] = 0.0
    M_f = -np.diff(np.diff(sn, axis=1) / ds, axis=1) / (np.pi * a_k[:, None] ** 2)
    K_dtn = np.pi * (M_f.T @ (d_k[:, None] * M_f))
    rhs_0 = np.pi * (M_f.T @ l_k)

    gp = (-1.0 / math.sqrt(3.0), 1.0 / math.sqrt(3.0))
    gpts = [(0.5 * (1.0 + a), 0.5 * (1.0 + b)) for a in gp for b in gp]
    ix_g, iy_g = np.meshgrid(np.arange(nx), np.arange(ny), indexing="ij")
    node_ix = (ix_g, ix_g + 1, ix_g, ix_g + 1)
    node_iy = (iy_g, iy_g, iy_g + 1, iy_g + 1)
    node_id = [
        np.where((node_ix[a] < nx) & (node_iy[a] >= 1) & (node_iy[a] <= ny - 1),
                 node_ix[a] * my + (node_iy[a] - 1), -1)
        for a in range(4)
    ]
    masks = [[(node_id[a] >= 0) & (node_id[b] >= 0) for b in range(4)] for a in range(4)]
    R_base = [node_id[a][masks[a][b]] for a in range(4) for b in range(4)]
    C_base = [node_id[b][masks[a][b]] for a in range(4) for b in range(4)]
    r0_i, c0_i = np.meshgrid(np.arange(my), np.arange(my), indexing="ij")
    R_all = np.concatenate(R_base + [r0_i.ravel()])
    C_all = np.concatenate(C_base + [c0_i.ravel()])
    rhs = np.zeros(ntot)
    rhs[:my] = rhs_0

    dx = np.diff(np.array([float(v) for v in X], dtype=float))[:, None]
    pL_arr = np.array([float(v) for v in L], dtype=float)
    pU_arr = np.array([float(v) for v in U], dtype=float)
    pL0, pL1 = pL_arr[:-1, None], pL_arr[1:, None]
    pU0, pU1 = pU_arr[:-1, None], pU_arr[1:, None]
    dpL = (pL1 - pL0) / dx
    dpU = (pU1 - pU0) / dx
    s0 = ss[:-1][None, :]
    K_loc = np.zeros((nx, ny, 4, 4))
    for xi, eta in gpts:
        pL = (1.0 - xi) * pL0 + xi * pL1
        pU = (1.0 - xi) * pU0 + xi * pU1
        s = s0 + eta * ds
        H_loc = 2.0 * np.pi + pU - pL
        J = H_loc / (2.0 * np.pi)
        yx = dpL + (dpU - dpL) * (s / (2.0 * np.pi))
        a11 = J
        a12 = -yx
        a22 = (yx * yx + 1.0) / J
        dNx = np.array([-(1.0 - eta), (1.0 - eta), -eta, eta]) / dx[:, :, None]
        dNs = np.array([-(1.0 - xi), -xi, (1.0 - xi), xi]) / ds[:, :, None]
        for a in range(4):
            for b in range(4):
                K_loc[:, :, a, b] += (dx * ds / 4.0) * (
                    a11 * dNx[:, :, a] * dNx[:, :, b]
                    + a12 * (dNx[:, :, a] * dNs[:, :, b] + dNs[:, :, a] * dNx[:, :, b])
                    + a22 * dNs[:, :, a] * dNs[:, :, b]
                )
    V_all = np.concatenate(
        [K_loc[:, :, a, b][masks[a][b]] for a in range(4) for b in range(4)] + [K_dtn.ravel()]
    )
    K_sp = csr_matrix((V_all, (R_all, C_all)), shape=(ntot, ntot))
    u = spsolve(K_sp, rhs)
    A = np.zeros((nx + 1, ny + 1))
    A[:-1, 1:-1] = u.reshape(nx, ny - 1)
    return A


S_SCALE = 1 << 36
T_SCALE = 1 << 88


def _dtn_constant():
    pi = arb.pi()
    tot = arb(0)
    for k in range(1, 81, 2):
        r1 = arb(-k).exp()
        r3 = arb(-3 * k).exp()
        tot += (8 / (pi * k)) * ((1 + r1) / (1 - r1) - (1 + r3) / (1 - r3))
    # Tail for odd k >= 81: <= (8/(pi*81)) * 2*e^{-81} / ((1 - e^{-81})*(1 - e^{-2})) < 1e-30
    tail_c = (8 / (pi * 81)) * 2 * arb(-81).exp() / ((1 - arb(-81).exp()) * (1 - arb(-2).exp()))
    require(tail_c < dec_to_arb('1e-30'), 'dtn constant tail')
    return tot + dec_to_arb('1e-30')


@lru_cache(maxsize=None)
def _sine_int(idx, M):
    x = (arb.pi() * idx / M).sin() * T_SCALE
    a_fmpz = arb_lo(x).floor().unique_fmpz()
    require(a_fmpz is not None, f"sine_int non-unique floor at {idx}/{M}")
    a = int(a_fmpz)
    require(arb(a - 2) <= x and x <= arb(a + 2), f"sine_int tolerance failed at {idx}/{M}")
    return a


@lru_cache(maxsize=None)
def _dtn_weights(k):
    pi = arb.pi()
    r = arb(-k).exp()
    dk = k * (1 + r) / (2 * (1 - r))
    lk = 4 * (arb(-k) / 2).exp() / (pi * (1 - r)) if (k % 2 == 1) else arb(0)
    return dk, lk


def _boundary_energy(u_int, Y, M):
    pi = arb.pi()
    n = len(u_int) - 1
    q = [u_int[j + 1] - u_int[j] for j in range(n)]
    denom = [y2 - y1 for y1, y2 in zip(Y, Y[1:])]
    require(all(d >= 1 for d in denom), "non-positive Y step")
    parse = sum((arb(v * v) / arb(h) for v, h in zip(q, denom)), arb(0)) * M / (2 * pi * pi * arb(S_SCALE) ** 2)
    part = arb(0)
    total = arb(0)
    K = 3 * n
    require(K >= 192, f"K={K} < 192")
    err_int = 4 * sum(abs(v) for v in q) + n
    pref = arb(2 * M) / (arb(T_SCALE) * arb(S_SCALE) * pi * pi)
    for k in range(1, K + 1):
        a = 0
        last = 0
        two_M = 2 * M
        for j in range(n):
            idx = (k * Y[j + 1]) % two_M
            sn = _sine_int(idx, M) if idx <= M else -_sine_int(two_M - idx, M)
            a += (q[j] * (sn - last)) // denom[j]
            last = sn
        fk = arb(a, err_int) * pref / arb(k * k)
        dk, lk = _dtn_weights(k)
        total += dk * fk * fk - 2 * lk * fk
        part += arb(k * k) * fk * fk / 4
    require(arb_hi(parse - part) >= 0, 'parse < part')
    rem = amax_hi(arb(0), arb_hi(parse - part))
    # For k >= 193, coth(k/2) < 1.000001; linear tail < 1e-30 since |u| <= 2
    return pi * (total + dec_to_arb("2.000002") / K * rem) + dec_to_arb("1e-30")


def certified_leaf_energy(X, L, U, A_prop, n, c_star_dtn):
    pi = arb.pi()
    V = [[round(float(v) * S_SCALE) for v in row] for row in A_prop]
    require(len(V) == len(X), "V row count mismatch")
    require(all(len(row) == n + 1 for row in V), "V col count mismatch")
    require(all(row[0] == 0 and row[-1] == 0 for row in V), "top/bottom BC violated")
    require(all(v == 0 for v in V[-1]), "x=3 BC violated")
    require(all(max(abs(v) for v in row) <= 2 * S_SCALE for row in V), "|u| > 2")

    M = n * n // 2
    sg = s_grid(n)
    Y = [int(v * M) for v in sg]
    require([Fraction(y, M) for y in Y] == sg, "Y grid not exact")
    H_cols = [2 * pi + frac_to_arb(u - l) for l, u in zip(L, U)]
    require(all(h > 5 for h in H_cols), "narrowed height <= 5")

    E = c_star_dtn + _boundary_energy(V[0], Y, M)
    denom_col = arb(6 * M * S_SCALE * S_SCALE)
    for i in range(len(X) - 1):
        r_row = V[i]
        s_row = V[i + 1]
        dx = X[i + 1] - X[i]
        require(dx > 0, "non-positive dx")
        sl = (L[i + 1] - L[i]) / dx
        su = (U[i + 1] - U[i]) / dx
        require(sl in (-1, 1) and su in (-1, 1), f"non-unit wall slope ({sl}, {su})")
        li, ui = int(sl), int(su)
        e1 = e2 = e3 = e4 = 0
        for j in range(n):
            y0_i, y1_i = Y[j], Y[j + 1]
            step = y1_i - y0_i
            a = s_row[j] - r_row[j]
            b = r_row[j + 1] - r_row[j]
            t = s_row[j + 1] - r_row[j + 1] - a
            c = M * li + (ui - li) * y0_i
            f = (ui - li) * step
            e1 += step * (3 * a * a + 3 * a * t + t * t)
            e2 += (6 * c * a + 3 * c * t + 3 * f * a + 2 * f * t) * (2 * b + t)
            w = 3 * M * M + 3 * c * c + 3 * c * f + f * f
            e3 += (w * (6 * b * b + 4 * b * t + t * t) + step - 1) // step
            e4 += (w * (6 * b * b + 8 * b * t + 3 * t * t) + step - 1) // step
        p_h, q_h = H_cols[i], H_cols[i + 1]
        dx_a = frac_to_arb(dx)
        E += ((p_h + q_h) * arb(e1) / dx_a - arb(e2) + dx_a * (arb(e3) / p_h + arb(e4) / q_h) / 6) / denom_col
    return E


def iter_refined_leaves(data_dir):
    with open(os.path.join(data_dir, "partA_tree.json"), encoding="utf-8") as f:
        tree = json.load(f)
    with open(os.path.join(data_dir, "paths.txt"), encoding="utf-8") as f:
        paths = [line.split() for line in f if line.strip()]

    def walk_tree(node, B):
        if B is None:
            return
        if node["leaf"]:
            yield B
            return
        dim = int(node["dim"])
        require(0 <= dim < 5, f"bad dim {dim}")
        mid = Fraction(int(node["mid"][0]), int(node["mid"][1]))
        a, b = B[dim]
        require(a < mid < b, f"mid {mid} not strictly inside ({a}, {b})")
        for side, iv in (("left", (a, mid)), ("right", (mid, b))):
            child = tighten_exact(B[:dim] + [iv] + B[dim + 1:])
            if child is not None:
                yield from walk_tree(node[side], child)

    def refine(n, j, B, pref):
        if B is None:
            return
        require(bool(paths) and paths[0][:2] == [str(n), str(j)], f"paths mismatch at ({n},{j},{pref})")
        path = paths[0][2].replace("-", "")
        require(path.startswith(pref), f"path {path} does not start with {pref}")
        if path == pref:
            k = int(paths.pop(0)[3])
            require(k in (64, 128, 192, 256, 320), f"unexpected k={k}")
            yield B, k, pref
            return
        code = int(path[len(pref)])
        dim = code // 2
        require(0 <= dim < 5, f"bad path code {code}")
        a, b = B[dim]
        require(a < b, f"degenerate box at ({n},{j},{pref})")
        mid = (a + b) / 2
        for side, cut in enumerate(((a, mid), (mid, b))):
            child = tighten_exact(B[:dim] + [cut] + B[dim + 1:])
            yield from refine(n, j, child, pref + str(2 * dim + side))

    for n, lo, hi, key in (
        (64, Fraction(3, 64), Fraction(1), "slice1_64"),
        (128, Fraction(1, 64), Fraction(3, 64), "slice2_128"),
    ):
        root = [(Fraction(0), hi)] * 5
        root[3] = (lo, hi)
        root_t = tighten_exact(root)
        require(root_t is not None, f"empty root {key}")
        for j, B in enumerate(walk_tree(tree[key], root_t)):
            for b_leaf, k, pref in refine(n, j, B, ""):
                yield n, j, pref, b_leaf, k
    require(len(paths) == 0, f"{len(paths)} unconsumed entries in paths.txt")


def certify_part3(data_dir, threshold=None, verbose=False):
    t0 = time.monotonic()
    if threshold is None:
        threshold = frac_to_arb(Fraction(908, 10000))  # 0.09080000
    c_star_dtn = _dtn_constant()
    count = 0
    max_hi = arb(0)
    worst = ""
    counts_by_k = {}
    for n, j, pref, box, k in iter_refined_leaves(data_dir):
        X, L, U = build_walls(box, k)
        A = propose_trial(X, L, U, k)
        E = certified_leaf_energy(X, L, U, A, k, c_star_dtn)
        hi = arb_hi(E)
        tag = f"{n} {j} {pref or '-'} k={k}"
        if verbose:
            print(f"  leaf {count:3d} ({tag}): {E.str(18)}", flush=True)
        require(hi < threshold, f"leaf {tag}: upper bound {hi} >= {threshold}")
        if not (hi <= max_hi):
            max_hi = hi
            worst = tag
        counts_by_k[k] = counts_by_k.get(k, 0) + 1
        count += 1
    require(count == 261, f"expected 261 leaves, got {count}")
    print(f"[Part 3] Certified all {count} leaves covering d in [1/64, 1] in {time.monotonic() - t0:.2f}s")
    print(f"  counts by k: {sorted(counts_by_k.items())}")
    print(f"  max certified upper bound: {max_hi.str(20)} < {threshold.str(12)}  (worst: {worst})")
    return max_hi


def main(argv=None):
    parser = argparse.ArgumentParser(description="Certified verifier for PC-90397.")
    parser.add_argument("--prec", type=int, default=140, help="Arb working precision in bits (default: 140).")
    parser.add_argument("--local-only", action="store_true", help="Run only Parts 1 and 2.")
    parser.add_argument("--global-only", action="store_true", help="Run only Part 3.")
    parser.add_argument("--data-dir", type=str, default=None, help="Directory holding partA_tree.json and paths.txt.")
    parser.add_argument("--verbose-leaves", action="store_true", help="Print every Part 3 leaf enclosure.")
    args = parser.parse_args(argv)

    if args.prec < 128:
        print("NOT VERIFIED: --prec must be at least 128", file=sys.stderr)
        return 1
    if args.local_only and args.global_only:
        print("NOT VERIFIED: --local-only and --global-only are mutually exclusive", file=sys.stderr)
        return 1

    ctx.prec = args.prec
    script_dir = os.path.dirname(os.path.abspath(__file__))
    data_dir = args.data_dir or os.path.join(script_dir, "data")
    t_start = time.monotonic()

    try:
        DP = None
        c_star = None
        max_global = None
        if not args.global_only:
            scP, scI, scO, DP, mUL, mUR = certify_part1()
            c_star = certify_part2(scP, scI, scO, mUL, mUR)
        if not args.local_only:
            thresh = frac_to_arb(Fraction(908, 10000))
            if DP is not None:
                require(thresh < DP, "threshold >= D(P)")
            max_global = certify_part3(data_dir, threshold=thresh, verbose=args.verbose_leaves)
            if DP is not None:
                require(max_global < DP, "max_global >= D(P)")
        elapsed = time.monotonic() - t_start
        if not args.local_only and not args.global_only:
            print(
                f"VERIFIED (prec={args.prec}, elapsed={elapsed:.2f}s, "
                f"c_*>={c_star.str(8)}, max_global<={max_global.str(14)}, D(P)>={arb_lo(DP).str(14)})"
            )
        else:
            mode = "local-only" if args.local_only else "global-only"
            print(f"VERIFIED [{mode}] (prec={args.prec}, elapsed={elapsed:.2f}s)")
        return 0
    except VerificationError as exc:
        print(f"NOT VERIFIED: {exc}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
