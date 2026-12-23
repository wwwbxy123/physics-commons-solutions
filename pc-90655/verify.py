#!/usr/bin/env python3
"""Certified verifier for the double-matching IMS charge-gap bound on the
periodic L x L square-lattice Hubbard model (all integers L >= 4).

Uses ONLY exact integer arithmetic (Python int, flint.fmpz_poly) and
certified arbitrary-precision ball arithmetic (flint.arb, 192-bit precision).
No IEEE-754 floating-point arithmetic is used in any verification step.

Usage:
    python3 verify.py [certificate.json]
"""

import json
import os
import sys
import time
from flint import arb, fmpz_poly, ctx

DIRS = ((1, 0), (-1, 0), (0, 1), (0, -1))


def arb_ceil_nonneg_int(x: arb) -> int:
    """Return an exact integer k >= 0 rigorously satisfying arb(k) >= x."""
    if x <= arb(0):
        return 0
    u = x.upper()
    c = u.ceil().unique_fmpz()
    if c is None:
        # u straddles an integer; since rad(u) << 1/2, shifting by 1/2 avoids integers.
        c = (u + arb(1) / arb(2)).ceil().unique_fmpz()
    if c is None:
        raise RuntimeError(f"Ball too wide to extract integer ceiling: {x}")
    k = int(c)
    if k < 0:
        k = 0
    while not (arb(k) >= x):
        k += 1
    while k > 0 and (arb(k - 1) >= x):
        k -= 1
    if not (arb(k) >= x and k >= 0):
        raise RuntimeError(f"Failed to certify integer ceiling for {x}")
    return k


def conv2d_exact(A, wx_a, wy_a, B, wx_b, wy_b):
    """Exact 2D linear convolution of nonnegative integer grids A (wx_a x wy_a)
    and B (wx_b x wy_b), stored as flat lists indexed by ix * wy + iy.

    Returns (C, wx_c, wy_c) where C[(ix_a+ix_b)*wy_c + (iy_a+iy_b)] equals
    sum A[ix_a, iy_a] * B[ix_b, iy_b], computed by Kronecker substitution
    using exact integer polynomial multiplication (flint.fmpz_poly).
    """
    wx_c = wx_a + wx_b - 1
    wy_c = wy_a + wy_b - 1
    stride = wy_c  # Since 0 <= iy_a + iy_b <= wy_c - 1 < stride, rows never overlap.
    pa = [0] * (wx_a * stride)
    for ix in range(wx_a):
        base_in = ix * wy_a
        base_out = ix * stride
        pa[base_out:base_out + wy_a] = A[base_in:base_in + wy_a]
    pb = [0] * (wx_b * stride)
    for ix in range(wx_b):
        base_in = ix * wy_b
        base_out = ix * stride
        pb[base_out:base_out + wy_b] = B[base_in:base_in + wy_b]
    prod = fmpz_poly(pa) * fmpz_poly(pb)
    # Extract coefficients as Python ints (length may be < wx_c * stride if trailing zeros).
    coeffs = [int(c) for c in prod.coeffs()]
    need = wx_c * stride
    if len(coeffs) < need:
        coeffs.extend([0] * (need - len(coeffs)))
    return coeffs, wx_c, wy_c


def self_test_conv2d():
    """Sanity check of conv2d_exact against direct summation on a small asymmetric grid."""
    wx_a, wy_a = 4, 5
    wx_b, wy_b = 3, 6
    A = [(i * 17 + 3) % 29 for i in range(wx_a * wy_a)]
    B = [(i * 13 + 7) % 31 for i in range(wx_b * wy_b)]
    C, wx_c, wy_c = conv2d_exact(A, wx_a, wy_a, B, wx_b, wy_b)
    for x in range(wx_c):
        for y in range(wy_c):
            s = 0
            for xa in range(wx_a):
                xb = x - xa
                if 0 <= xb < wx_b:
                    for ya in range(wy_a):
                        yb = y - ya
                        if 0 <= yb < wy_b:
                            s += A[xa * wy_a + ya] * B[xb * wy_b + yb]
            if C[x * wy_c + y] != s:
                raise AssertionError("conv2d_exact self-test failed")


def mu_arb(r2_int: int, R0_int: int) -> arb:
    """mu(alpha) = (alpha + sqrt(alpha^2 + 4)) / 2 for alpha = sqrt(r2) / R0."""
    alpha = arb(r2_int).sqrt() / arb(R0_int)
    return (alpha + (alpha * alpha + arb(4)).sqrt()) / arb(2)


def verify(cert_path: str) -> bool:
    t_start = time.time()
    ctx.prec = 192
    self_test_conv2d()

    with open(cert_path, "r", encoding="utf-8") as f:
        data = json.load(f)

    def req_int(key: str) -> int:
        val = data[key]
        if not isinstance(val, int) or isinstance(val, bool):
            raise ValueError(f"Field {key} must be an exact JSON integer")
        return val

    U_num = req_int("U_num")
    U_den = req_int("U_den")
    R = req_int("R")
    R0 = req_int("R0")
    n_shells = req_int("n_shells")
    scale_bits = req_int("scale_bits")
    eps_num = req_int("eps_num")
    eps_den = req_int("eps_den")
    gap_claim_num = req_int("gap_claim_num")
    gap_claim_den = req_int("gap_claim_den")
    slope_claim_num = req_int("slope_claim_num")
    slope_claim_den = req_int("slope_claim_den")
    octant = data["h0_octant"]

    if not (U_num > 0 and U_den > 0 and R >= 4 and R0 >= 1):
        print("FAIL: invalid U, R, or R0")
        return False
    if not (n_shells == 4 and scale_bits >= 32 and eps_num > 0 and eps_den > 0):
        print("FAIL: invalid n_shells, scale_bits, or eps")
        return False
    if not (gap_claim_den > 0 and slope_claim_den > 0):
        print("FAIL: nonpositive claim denominator")
        return False
    if not isinstance(octant, list) or len(octant) != R + 1:
        print("FAIL: invalid h0_octant length")
        return False
    for x in range(R + 1):
        if not isinstance(octant[x], list) or len(octant[x]) != x + 1:
            print(f"FAIL: invalid h0_octant row {x}")
            return False
        for y in range(x + 1):
            v = octant[x][y]
            if not isinstance(v, int) or isinstance(v, bool) or v < 0:
                print(f"FAIL: invalid h0_octant[{x}][{y}]")
                return False
    if octant[0][0] != 0:
        print("FAIL: h0_octant[0][0] must be 0")
        return False

    S_int = 1 << scale_bits
    S_arb = arb(S_int)
    S2_arb = arb(S_int * S_int)
    # Verify exactness of S_arb and S2_arb at 192-bit precision.
    if not (S_arb.is_exact() and S2_arb.is_exact()):
        print("FAIL: scale factors are not exact in arb")
        return False

    U0 = arb(U_num) / arb(U_den)
    eps = arb(eps_num) / arb(eps_den)
    gap_claim = arb(gap_claim_num) / arb(gap_claim_den)
    slope_claim = arb(slope_claim_num) / arb(slope_claim_den)
    R0_sq = R0 * R0

    def psi_tilde(x: int, y: int) -> arb:
        # (1 + (x^2 + y^2) / R0^2)^{-2} = (R0^2 / (R0^2 + x^2 + y^2))^2
        q = arb(R0_sq) / arb(R0_sq + x * x + y * y)
        return q * q

    def H0_at(x: int, y: int) -> int:
        ax, ay = abs(x), abs(y)
        if ax > R or ay > R:
            return 0
        if ay > ax:
            ax, ay = ay, ax
        return octant[ax][ay]

    def h0_at(x: int, y: int) -> arb:
        return arb(H0_at(x, y)) / S_arb

    def h_at(x: int, y: int) -> arb:
        if x == 0 and y == 0:
            return arb(0)
        return h0_at(x, y) + eps * psi_tilde(x, y)

    # 1. Vacancy constant c_*(U0) = (sqrt((U0 + sqrt(6))^2 + 16) - (U0 + sqrt(6))) / 8
    #    = 2 / (sqrt((U0 + sqrt(6))^2 + 16) + (U0 + sqrt(6)))
    A_vac = U0 + arb(6).sqrt()
    c_star = arb(2) / ((A_vac * A_vac + arb(16)).sqrt() + A_vac)
    U_tot = U0 + arb(8) * c_star
    # Check monotonicity prerequisite: 8 / (U0 + sqrt(6))^2 < 1
    if not (arb(8) < A_vac * A_vac):
        print("FAIL: monotonicity condition 8 < (U0 + sqrt(6))^2")
        return False
    # Check c_star < 1
    if not (c_star > arb(0) and c_star < arb(1)):
        print("FAIL: 0 < c_star < 1")
        return False

    # 2. Tail constants for psi_tilde
    Lam1 = mu_arb(1, R0) ** 4
    rho_psi = arb(1) / Lam1
    # mu(1 / (sqrt(2) * R0))^4: alpha = 1 / (sqrt(2) * R0)
    alpha_half = arb(1) / (arb(2).sqrt() * arb(R0))
    mu_half = (alpha_half + (alpha_half * alpha_half + arb(4)).sqrt()) / arb(2)
    B1 = arb.pi() * arb(R0_sq) * (mu_half ** 4)

    # 3. Check h_1 = h(1, 0) and A_phi = 1 - 2 * h_1 * c_star > 0
    h1 = h_at(1, 0)
    A_phi = arb(1) - arb(2) * h1 * c_star
    if not (h1 > arb(0) and A_phi > arb(0)):
        print("FAIL: A_phi = 1 - 2*h1*c_star <= 0")
        return False

    # 4. Check neighbor-ratio condition h(a - v) >= c_star * h(a) for all a != 0, v.
    #    For |a|_inf >= R + 1, h0(a) = 0, so h(a - v) / h(a) >= psi_tilde(a-v)/psi_tilde(a) >= rho_psi.
    if not (rho_psi >= c_star):
        print("FAIL: rho_psi < c_star")
        return False
    #    For |a|_inf <= R, by D4 symmetry check 0 <= y <= x <= R, (x, y) != (0, 0), all 4 v in DIRS.
    min_ratio_lb = rho_psi
    for x in range(R + 1):
        for y in range(x + 1):
            if x == 0 and y == 0:
                continue
            ha = h_at(x, y)
            for vx, vy in DIRS:
                nx, ny = x - vx, y - vy
                if nx == 0 and ny == 0:
                    continue
                hn = h_at(nx, ny)
                if not (hn >= c_star * ha):
                    print(f"FAIL: ratio at a=({x},{y}), v=({vx},{vy}): {hn/ha} < {c_star}")
                    return False
                min_ratio_lb = min_ratio_lb.min(hn / ha)

    # 5. Compute certified integer upper bounds F_v[a] = ceil(f_v^{(0)}(a) * 2^{scale_bits})
    #    for |a|_inf <= R (grid size W = 2*R + 1, index (x+R)*W + (y+R)).
    #    Also compute S_f0_Lam and S_t0 in arb (using D4 symmetry on the octant).
    W = 2 * R + 1
    # First compute on the full W x W grid for the 4 directions.
    # By D4 symmetry we compute f_v^{(0)}(a) for 0 <= y <= x <= R and all 4 v,
    # then populate all 8 D4 images and check consistency on symmetry lines.
    F = [[-1] * (W * W) for _ in range(4)]
    dir_idx = {d: k for k, d in enumerate(DIRS)}
    two_h1 = arb(2) * h1
    four_h1 = arb(4) * h1
    A_psi = arb(1) + h1 * (arb(1) - arb(2) * c_star)
    if not (A_psi > arb(0)):
        print("FAIL: A_psi <= 0")
        return False

    S_f0_Lam = arb(0)
    S_t0 = arb(0)
    sum_h0 = arb(0)

    for x in range(R + 1):
        for y in range(x + 1):
            if x == 0 and y == 0:
                continue
            H_val = octant[x][y]
            if H_val == 0:
                for sx in (1, -1):
                    for sy in (1, -1):
                        for swap in (False, True):
                            gx, gy = (sy * y, sx * x) if swap else (sx * x, sy * y)
                            pos = (gx + R) * W + (gy + R)
                            for gk in range(4):
                                F[gk][pos] = 0
                continue
            # Orbit size in D4
            if y == 0 or y == x:
                mult = 4
            else:
                mult = 8
            ha = arb(H_val) / S_arb
            sum_h0 += arb(mult) * ha
            fv_vals = []
            tv_vals = []
            fv_ints = []
            for vx, vy in DIRS:
                nx, ny = x - vx, y - vy
                if nx == 0 and ny == 0:
                    fv_vals.append(arb(0))
                    tv_vals.append(arb(0))
                    fv_ints.append(0)
                    continue
                hn = h0_at(nx, ny)
                ratio = hn / ha
                is_d2 = (abs(nx) + abs(ny) == 1)
                if is_d2:
                    fv = ha / (A_phi + four_h1 * ratio).sqrt()
                    tv = ha / (A_psi + two_h1 * ratio)
                else:
                    fv = ha / (A_phi + two_h1 * ratio).sqrt()
                    tv = ha / (A_psi + h1 * ratio)
                fv_vals.append(fv)
                tv_vals.append(tv)
                fv_ints.append(arb_ceil_nonneg_int(fv * S_arb))

            # Certified upper bound on max_v fv_vals and max_v tv_vals using arb.max
            f_sum = fv_vals[0] + fv_vals[1] + fv_vals[2] + fv_vals[3]
            f_max = fv_vals[0].max(fv_vals[1]).max(fv_vals[2]).max(fv_vals[3])
            Lam_a = mu_arb(x * x + y * y, R0) ** 4
            S_f0_Lam += arb(mult) * (f_sum + f_max) * Lam_a

            t_sum = tv_vals[0] + tv_vals[1] + tv_vals[2] + tv_vals[3]
            t_max = tv_vals[0].max(tv_vals[1]).max(tv_vals[2]).max(tv_vals[3])
            S_t0 += arb(mult) * (t_sum + t_max)

            # Populate all D4 images (g(x,y), g(v))
            for sx in (1, -1):
                for sy in (1, -1):
                    for swap in (False, True):
                        gx, gy = (sy * y, sx * x) if swap else (sx * x, sy * y)
                        pos = (gx + R) * W + (gy + R)
                        for k, (vx, vy) in enumerate(DIRS):
                            gvx, gvy = (sy * vy, sx * vx) if swap else (sx * vx, sy * vy)
                            gk = dir_idx[(gvx, gvy)]
                            prev = F[gk][pos]
                            if prev != -1 and prev != fv_ints[k]:
                                raise AssertionError(f"D4 inconsistency at ({gx},{gy}), dir {gk}")
                            F[gk][pos] = fv_ints[k]
    # Origin (0, 0) has F_v(0) = 0; confirm every grid entry is populated and F_v(v) = 0.
    origin_pos = R * W + R
    for gk, (vx, vy) in enumerate(DIRS):
        F[gk][origin_pos] = 0
        if F[gk][(vx + R) * W + (vy + R)] != 0 or min(F[gk]) < 0:
            raise RuntimeError(f"Invalid F grid for direction {gk}")

    # 6. Tail contraction constants
    gam_psi = arb(1) / (A_phi + two_h1 * rho_psi).sqrt()
    gam_psi_t = arb(1) / (A_psi + h1 * rho_psi)
    C_lin = arb(8) * Lam1 + arb(2) * gam_psi * Lam1 * S_f0_Lam
    C_quad = arb(160) * gam_psi * gam_psi * Lam1 * B1
    eta = U_tot - C_lin - eps * C_quad
    if not (eta > arb(0)):
        print(f"FAIL: tail margin eta <= 0: U_tot={U_tot}, C_lin={C_lin}, eps*C_quad={eps*C_quad}")
        return False

    # 7. Compute exact integer upper bound M0_int[u] (scaled by 2^{2*scale_bits})
    #    on the D4 octant 0 <= uy <= ux <= 2R+1 (stored in a WM x WM grid, offset OM = 2R+1).
    OM = 2 * R + 1
    WM = 2 * OM + 1
    M0_int = [0] * (WM * WM)

    # 7a. Sum term: sum_{v in DIRS} sum_{a+b = u+v} F_v(a) F_v(b), evaluated for all 4 directions.
    for k, (vx, vy) in enumerate(DIRS):
        C, wc, _ = conv2d_exact(F[k], W, W, F[k], W, W)
        # C[(ax+R + bx+R)*wc + (ay+R + by+R)] = (F_k * F_k)(sx, sy) with sx = ix - 2R, sy = iy - 2R.
        # Here u = s - v, so ux = sx - vx, uy = sy - vy, index (ux + OM)*WM + (uy + OM).
        # Since OM = 2R + 1, ux + OM = ix + 1 - vx, uy + OM = iy + 1 - vy.
        if wc != 4 * R + 1:
            raise RuntimeError(f"Unexpected convolution width {wc}")
        ox = 1 - vx
        oy = 1 - vy
        for ix in range(wc):
            ux = ix - 2 * R - vx
            if ux < 0:
                continue  # Only the octant 0 <= uy <= ux <= OM is needed by D4 symmetry.
            row_c = ix * wc
            row_m = (ix + ox) * WM
            iy_lo = max(0, 2 * R + vy)
            iy_hi = min(wc - 1, 2 * R + vy + ux)
            for iy in range(iy_lo, iy_hi + 1):
                M0_int[row_m + iy + oy] += C[row_c + iy]

    # 7b. Max term (4-shell 2-sided star monogamy):
    #     Shells: s=0: |x|_1 == 1; s=1: |x|_1 == 2; s=2: |x|_1 == 3; s=3: |x|_1 >= 4.
    #     For s in {0, 1, 2}: masks r_min = s+1 (Part A: |a|_1 >= s+1) and r_min = s+2 (Part B: |b|_1 >= s+2).
    #     For s == 3: mask r_min = 4 (Part A only).
    #     For s in {0, 1}: exact sum over b in shell s of max_v [ F_v(b) * F_{v, >=r_min}(u - b + v) ].
    #     For s in {2, 3}: upper bound (Fmax_s * Gmax_{>=r_min})(u), where
    #       Fmax_s(b) = 1_{b in shell s} * max_v F_v(b)  (on [-R, R]^2, size W),
    #       Gmax_{>=r_min}(c) = max_v F_{v, >=r_min}(c + v)  (on [-R-1, R+1]^2, size WG = 2R+3).
    for si in (0, 1):
        shell_r = si + 1
        pts = [(bx, by) for bx in range(-shell_r, shell_r + 1)
               for by in range(-shell_r, shell_r + 1) if abs(bx) + abs(by) == shell_r]
        for r_min in (si + 1, si + 2):
            for ux in range(OM + 1):
                row_m = (ux + OM) * WM
                for uy in range(ux + 1):
                    if ux == 0 and uy == 0:
                        continue
                    acc = 0
                    for bx, by in pts:
                        bpos = (bx + R) * W + (by + R)
                        mx = 0
                        for k, (vx, vy) in enumerate(DIRS):
                            fb = F[k][bpos]
                            if fb == 0:
                                continue
                            ax = ux - bx + vx
                            ay = uy - by + vy
                            if -R <= ax <= R and -R <= ay <= R and abs(ax) + abs(ay) >= r_min:
                                val = fb * F[k][(ax + R) * W + (ay + R)]
                                if val > mx:
                                    mx = val
                        acc += mx
                    M0_int[row_m + uy + OM] += acc

    WG = 2 * R + 3
    OG = R + 1
    for si in (2, 3):
        Fmax_s = [0] * (W * W)
        for bx in range(-R, R + 1):
            for by in range(-R, R + 1):
                r1 = abs(bx) + abs(by)
                in_s = (r1 == 3) if si == 2 else (r1 >= 4)
                if in_s:
                    pos = (bx + R) * W + (by + R)
                    Fmax_s[pos] = max(F[0][pos], F[1][pos], F[2][pos], F[3][pos])
        r_mins = (3, 4) if si == 2 else (4,)
        for r_min in r_mins:
            Gmax = [0] * (WG * WG)
            for cx in range(-OG, OG + 1):
                for cy in range(-OG, OG + 1):
                    mx = 0
                    for k, (vx, vy) in enumerate(DIRS):
                        ax, ay = cx + vx, cy + vy
                        if -R <= ax <= R and -R <= ay <= R and abs(ax) + abs(ay) >= r_min:
                            val = F[k][(ax + R) * W + (ay + R)]
                            if val > mx:
                                mx = val
                    Gmax[(cx + OG) * WG + (cy + OG)] = mx
            C, wc, _ = conv2d_exact(Fmax_s, W, W, Gmax, WG, WG)
            # Offset of C is R + OG = 2R + 1 = OM, and wc = W + WG - 1 = 4R + 3 = WM.
            if wc != WM:
                raise RuntimeError(f"Unexpected shell convolution width {wc}")
            for ux in range(OM + 1):
                row = (ux + OM) * WM
                for uy in range(ux + 1):
                    M0_int[row + uy + OM] += C[row + uy + OM]

    # 8. Check the pointwise Riccati inequality on the entire octant 0 <= uy <= ux <= 2R+1, u != (0,0):
    #      2 * (K h0)(u) + K(u) + M0(u) <= U_tot * h0(u) + eta * eps * psi_tilde(u)
    min_slack = None
    min_slack_u = None
    min_rel_slack = None
    min_rel_u = None
    n_checked = 0
    for ux in range(OM + 1):
        row_m = (ux + OM) * WM
        for uy in range(ux + 1):
            if ux == 0 and uy == 0:
                continue
            n_checked += 1
            Kh0_int = H0_at(ux - 1, uy) + H0_at(ux + 1, uy) + H0_at(ux, uy - 1) + H0_at(ux, uy + 1)
            Ku_int = 1 if (ux == 1 and uy == 0) else 0
            lhs = (arb(2 * Kh0_int) / S_arb) + arb(Ku_int) + (arb(M0_int[row_m + uy + OM]) / S2_arb)
            tail_budget = eta * eps * psi_tilde(ux, uy)
            rhs = U_tot * (arb(H0_at(ux, uy)) / S_arb) + tail_budget
            slack = rhs - lhs
            if not (slack > arb(0)):
                print(f"FAIL: Riccati inequality at u=({ux},{uy}): lhs={lhs}, rhs={rhs}, slack={slack}")
                return False
            if min_slack is None:
                min_slack = slack
                min_slack_u = (ux, uy)
            else:
                if slack.lower() < min_slack.lower():
                    min_slack_u = (ux, uy)
                min_slack = min_slack.min(slack)
            rel = slack / tail_budget
            if min_rel_slack is None:
                min_rel_slack = rel
                min_rel_u = (ux, uy)
            else:
                if rel.lower() < min_rel_slack.lower():
                    min_rel_u = (ux, uy)
                min_rel_slack = min_rel_slack.min(rel)

    # 9. Compute certified lower bound on the charge gap at U = U0:
    #      Delta_0 = U_tot / 2 - 4 - (S_t0 + 5 * eps * gam_psi_t * B1)
    S_h_ub = S_t0 + arb(5) * eps * gam_psi_t * B1
    Delta0 = U_tot / arb(2) - arb(4) - S_h_ub
    if not (Delta0 >= gap_claim):
        print(f"FAIL: Delta0={Delta0} < claimed {gap_claim}")
        return False

    # Also check the linear-in-U slope bound for all U >= U0:
    #   d/dU (U/2 + 4 c_*(U)) = 1/2 + 4 c_*'(U) >= 1/2 - 4 / (U0 + sqrt(6))^2
    slope_lb = arb(1) / arb(2) - arb(4) / (A_vac * A_vac)
    if not (slope_lb >= slope_claim and slope_claim > arb(0)):
        print(f"FAIL: slope_lb={slope_lb} < claimed {slope_claim}")
        return False

    elapsed = time.time() - t_start
    print(f"Certificate: {os.path.basename(cert_path)}")
    print(f"Parameters: U0 = {U_num}/{U_den}, R = {R}, R0 = {R0}, n_shells = {n_shells}, "
          f"scale_bits = {scale_bits}, eps = {eps_num}/{eps_den}, prec = {ctx.prec} bits")
    print(f"c_*(U0)          = {c_star.str(15)}")
    print(f"U_tot            = {U_tot.str(15)}")
    print(f"h_1 = h(1,0)     = {h1.str(15)}")
    print(f"||h_0||_1        = {sum_h0.str(15)}")
    print(f"min h(a-v)/h(a) >= {min_ratio_lb.str(12)}  (required >= c_*(U0))")
    print(f"Lambda_1         = {Lam1.str(15)}")
    print(f"B_1 (>= ||psi||) = {B1.str(15)}")
    print(f"gamma_psi        = {gam_psi.str(15)}")
    print(f"C_lin            = {C_lin.str(15)}")
    print(f"eps * C_quad     = {(eps * C_quad).str(15)}")
    print(f"eta (tail margin)= {eta.str(15)}  (> 0)")
    print(f"Octant sites checked (0 < |u|_inf <= {OM}): {n_checked} "
          f"(covering all {WM*WM - 1} nonzero sites in [-{OM}, {OM}]^2 by D4 symmetry)")
    print(f"Min absolute slack (rhs - lhs) = {min_slack.str(10)} at u = {min_slack_u}")
    print(f"Min slack / (eta*eps*psi)      = {min_rel_slack.str(10)} at u = {min_rel_u}")
    print(f"S_t0             = {S_t0.str(15)}")
    print(f"S_h upper bound  = {S_h_ub.str(15)}")
    print(f"Delta_0          = {Delta0.str(15)}")
    print(f"Claimed gap      = {gap_claim_num}/{gap_claim_den} = {gap_claim.str(10)}  (Delta_0 >= claimed: True)")
    print(f"Slope d/dU(U/2 + 4 c_*(U)) >= {slope_lb.str(12)} for all U >= U0 "
          f"(claimed >= {slope_claim_num}/{slope_claim_den}: True)")
    print(f"Elapsed time: {elapsed:.2f} s")
    return True


def main():
    default_cert = os.path.join(os.path.dirname(os.path.abspath(__file__)), "certificate.json")
    cert_path = sys.argv[1] if len(sys.argv) > 1 else default_cert
    try:
        ok = verify(cert_path)
    except (KeyError, TypeError, ValueError, RuntimeError, OSError) as exc:
        print(f"FAIL: {exc}")
        ok = False
    print("VERIFIED" if ok else "NOT VERIFIED")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
