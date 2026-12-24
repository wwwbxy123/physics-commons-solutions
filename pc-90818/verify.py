#!/usr/bin/env python3
"""Certified verification script for PC-90818 (2D toric code in a parallel field).

Every bound used in the proofs is verified in exact integer/rational arithmetic
or in certified FLINT/Arb real ball arithmetic (python-flint). Floating-point
routines are used solely to propose candidate variational parameters,
approximate preconditioners/eigenvectors, and the reference 3x3 sanity table.
"""

import math
import sys
from fractions import Fraction
from itertools import combinations

import numpy as np
from flint import arb, arb_mat, ctx
from scipy.sparse.linalg import LinearOperator, eigsh


if len(sys.argv) != 1:
    sys.stderr.write("Usage: verify.py\n")
    sys.exit(2)


def require(cond, msg):
    if not cond:
        sys.stdout.write(f"NOT VERIFIED: {msg}\n")
        sys.exit(1)


def is_gt(a, b):
    return bool(a.is_finite() and b.is_finite() and (a > b))


def is_ge(a, b):
    return bool(a.is_finite() and b.is_finite() and (a >= b))


def is_lt(a, b):
    return bool(a.is_finite() and b.is_finite() and (a < b))


def is_le(a, b):
    return bool(a.is_finite() and b.is_finite() and (a <= b))


def arb_q(p, q=1):
    return arb(int(p)) / arb(int(q))


def arb_max_upper(a, b):
    return a.max(b).upper()


def fmt_lo(x, digits=6):
    """Outward-rounded (downward) decimal lower bound with `digits` decimals."""
    require(x.is_finite(), "fmt_lo received non-finite ball")
    scale = 10 ** digits
    val = (x.lower() * arb(scale)).floor()
    # If ball straddles an integer, step down conservatively using another check.
    lo_int = None
    if val.is_integer():
        lo_int = int(val.unique_fmpz())
    else:
        est = int(math.floor(float(x.lower()) * scale))
        while not is_le(arb(est), x.lower() * arb(scale)):
            est -= 1
        lo_int = est
    require(is_le(arb(lo_int), x * arb(scale)), "fmt_lo check failed")
    sign = "-" if lo_int < 0 else ""
    a = abs(lo_int)
    return f"{sign}{a // scale}.{a % scale:0{digits}d}"


def fmt_hi(x, digits=6):
    """Outward-rounded (upward) decimal upper bound with `digits` decimals."""
    require(x.is_finite(), "fmt_hi received non-finite ball")
    scale = 10 ** digits
    val = (x.upper() * arb(scale)).ceil()
    if val.is_integer():
        hi_int = int(val.unique_fmpz())
    else:
        est = int(math.ceil(float(x.upper()) * scale))
        while not is_ge(arb(est), x.upper() * arb(scale)):
            est += 1
        hi_int = est
    require(is_ge(arb(hi_int), x * arb(scale)), "fmt_hi check failed")
    sign = "-" if hi_int < 0 else ""
    a = abs(hi_int)
    return f"{sign}{a // scale}.{a % scale:0{digits}d}"


def fmt_sci_pow10_hi(x):
    """Return smallest integer k such that x <= 10^k (for finite x > 0), certified."""
    require(is_gt(x, arb(0)), "fmt_sci_pow10_hi requires strictly positive finite ball")
    k = int(math.ceil(float((x.upper().log() / arb(10).log()).mid())))
    while not is_le(x, arb(10) ** k):
        k += 1
    while is_le(x, arb(10) ** (k - 1)):
        k -= 1
    require(is_le(x, arb(10) ** k), "fmt_sci_pow10_hi check failed")
    return f"10^({k})"


def edge_h(L, x, y):
    return (x % L) * L + (y % L)


def edge_v(L, x, y):
    return L * L + (x % L) * L + (y % L)


def certify_psd_real(M_arb, label):
    """Certify real symmetric arb_mat M_arb is strictly positive definite."""
    n = M_arb.nrows()
    require(n == M_arb.ncols(), f"{label}: non-square matrix")
    # Build float64 midpoint for Cholesky preconditioner.
    M_fl = np.empty((n, n), dtype=np.float64)
    for i in range(n):
        for j in range(i, n):
            v = float(M_arb[i, j].mid())
            M_fl[i, j] = v
            M_fl[j, i] = v
            # Confirm symmetry of M_arb (overlaps transpose; we symmetrize explicitly).
            require(bool(M_arb[i, j].overlaps(M_arb[j, i])), f"{label}: asymmetric")
    Ms = (M_arb + M_arb.transpose()) * arb_q(1, 2)
    try:
        Lf = np.linalg.cholesky(M_fl)
        Rf = np.linalg.inv(Lf)
    except np.linalg.LinAlgError:
        require(False, f"{label}: float Cholesky failed (min eig {np.linalg.eigvalsh(M_fl)[0]:.3e})")
    R = arb_mat([[arb(float(Rf[i, j])) for j in range(n)] for i in range(n)])
    C = R * Ms * R.transpose()
    for i in range(n):
        diag = C[i, i]
        off = arb(0)
        for j in range(n):
            if i != j:
                off += abs(C[i, j])
        require(is_gt(diag, off), f"{label}: row {i} not strictly diagonally dominant")


def certify_psd_hermitian(Mre, Mim, label):
    """Certify Hermitian Mre + i Mim is strictly positive definite via 2n x 2n real block."""
    n = Mre.nrows()
    B = arb_mat(2 * n, 2 * n)
    for i in range(n):
        for j in range(n):
            B[i, j] = Mre[i, j]
            B[n + i, n + j] = Mre[i, j]
            B[i, n + j] = -Mim[i, j]
            B[n + i, j] = Mim[i, j]
    certify_psd_real(B, label)


def mat_inf_norm_upper(A):
    mx = arb(0)
    nr, nc = A.nrows(), A.ncols()
    for i in range(nr):
        s = arb(0)
        for j in range(nc):
            s += abs(A[i, j])
        mx = mx.max(s).upper()
    return mx


# =============================================================================
# Part 1: Normalization, duality D, and 3x3 reference table
# =============================================================================
def part1_normalization():
    ctx.prec = 80
    # 1a. Combinatorial check of D on L = 2, 3, 4, 5.
    for L in (2, 3, 4, 5):
        N = 2 * L * L
        perm = [0] * N
        for x in range(L):
            for y in range(L):
                # h(x,y) midpoint (x+1/2, y) -> (x+1, y+1/2) = v(x+1, y)
                perm[edge_h(L, x, y)] = edge_v(L, x + 1, y)
                # v(x,y) midpoint (x, y+1/2) -> (x+1/2, y+1) = h(x, y+1)
                perm[edge_v(L, x, y)] = edge_h(L, x, y + 1)
        require(sorted(perm) == list(range(N)), f"D not bijection on L={L}")
        for x in range(L):
            for y in range(L):
                require(perm[perm[edge_h(L, x, y)]] == edge_h(L, x + 1, y + 1), "D^2 != T_(1,1)")
                require(perm[perm[edge_v(L, x, y)]] == edge_v(L, x + 1, y + 1), "D^2 != T_(1,1)")
                star = {edge_h(L, x, y), edge_h(L, x - 1, y), edge_v(L, x, y), edge_v(L, x, y - 1)}
                plaq = {edge_h(L, x, y), edge_h(L, x, y + 1), edge_v(L, x, y), edge_v(L, x + 1, y)}
                img_star = {perm[e] for e in star}
                require(img_star == plaq, f"D(A_v) != B_p on L={L}")
                img_plaq = {perm[e] for e in plaq}
                star_shift = {edge_h(L, x + 1, y + 1), edge_h(L, x, y + 1),
                              edge_v(L, x + 1, y + 1), edge_v(L, x + 1, y)}
                require(img_plaq == star_shift, f"D(B_p) != A_v' on L={L}")

    # 1b. Exact matrix check D H_2(3/10, 7/10) D^T = H_2(7/10, 3/10) in arb_mat.
    L = 2
    N = 8
    dim = 1 << N
    perm2 = [0] * N
    for x in range(L):
        for y in range(L):
            perm2[edge_h(L, x, y)] = edge_v(L, x + 1, y)
            perm2[edge_v(L, x, y)] = edge_h(L, x, y + 1)

    def build_10H2_arb(hx_10, hz_10):
        # Returns exact 10 * H_2(hx_10/10, hz_10/10) with integer entries (dyadic-exact against Dmat).
        H = arb_mat(dim, dim)
        for z in range(dim):
            diag = arb(0)
            for b in range(N):
                diag -= hz_10 * (arb(1) if ((z >> b) & 1) == 0 else arb(-1))
                H[z ^ (1 << b), z] = H[z ^ (1 << b), z] - hx_10
            for x in range(L):
                for y in range(L):
                    sm = ((1 << edge_h(L, x, y)) ^ (1 << edge_h(L, x - 1, y)) ^
                          (1 << edge_v(L, x, y)) ^ (1 << edge_v(L, x, y - 1)))
                    pm = ((1 << edge_h(L, x, y)) ^ (1 << edge_h(L, x, y + 1)) ^
                          (1 << edge_v(L, x, y)) ^ (1 << edge_v(L, x + 1, y)))
                    diag -= arb(10) if (z & pm).bit_count() % 2 == 0 else arb(-10)
                    H[z ^ sm, z] = H[z ^ sm, z] - arb(10)
            H[z, z] = H[z, z] + diag
        return H

    # Build D = P_perm * H^{\otimes 8}
    inv16 = arb_q(1, 16)
    Dmat = arb_mat(dim, dim)
    p_idx = [0] * dim
    for z in range(dim):
        out = 0
        for b in range(N):
            if (z >> b) & 1:
                out |= 1 << perm2[b]
        p_idx[z] = out
    for a in range(dim):
        row = p_idx[a]
        for b in range(dim):
            Dmat[row, b] = inv16 if (a & b).bit_count() % 2 == 0 else -inv16
    I256 = arb_mat(dim, dim)
    for i in range(dim):
        I256[i, i] = arb(1)
    require(is_le(mat_inf_norm_upper(Dmat * Dmat.transpose() - I256), arb(0)), "D2 not orthogonal")
    Ha = build_10H2_arb(arb(3), arb(7))
    Hb = build_10H2_arb(arb(7), arb(3))
    require(is_le(mat_inf_norm_upper(Dmat * Ha - Hb * Dmat), arb(0)), "D duality failed on L=2")

    # 1c. Exact 3x3 reference table via sparse Lanczos (deterministic v0) + residual check.
    L = 3
    N = 18
    dim3 = 1 << N
    idx = np.arange(dim3, dtype=np.int32)
    pop = np.zeros(dim3, dtype=np.int8)
    for b in range(N):
        pop += ((idx >> b) & 1).astype(np.int8)
    stars = [(1 << edge_h(L, x, y)) ^ (1 << edge_h(L, x - 1, y)) ^
             (1 << edge_v(L, x, y)) ^ (1 << edge_v(L, x, y - 1))
             for x in range(L) for y in range(L)]
    plaqs = [(1 << edge_h(L, x, y)) ^ (1 << edge_h(L, x, y + 1)) ^
             (1 << edge_v(L, x, y)) ^ (1 << edge_v(L, x + 1, y))
             for x in range(L) for y in range(L)]
    Bd = np.zeros(dim3, dtype=np.float64)
    for p in plaqs:
        Bd += 1.0 - 2.0 * (pop[idx & p] & 1)
    Zd = (N - 2 * pop).astype(np.float64)
    # Deterministic asymmetric starting vector with nonzero projection on all sectors.
    rng = np.random.default_rng(20261224)
    v0 = rng.standard_normal(dim3)
    expected = [
        (0.05, -1.001275, [0.0004, 0.0004, 0.0008, 3.639]),
        (0.10, -1.005231, [0.0034, 0.0034, 0.0067, 3.272]),
        (0.20, -1.022512, [0.0315, 0.0332, 0.0616, 2.546]),
        (0.30, -1.056859, [0.1357, 0.1572, 0.2584, 1.948]),
    ]
    sys.stdout.write("[OK] Part 1a-b: Duality D bijection/D^2=T_(1,1) (L=2..5) and exact L=2 matrix identity.\n")
    for h, e_ref, g_ref in expected:
        diag = -Bd - h * Zd

        def mv(v, diag=diag, h=h):
            out = diag * v
            for st in stars:
                out -= v[idx ^ st]
            for b in range(N):
                out -= h * v[idx ^ (1 << b)]
            return out

        vals, vecs = eigsh(LinearOperator((dim3, dim3), matvec=mv, dtype=np.float64),
                           k=5, which="SA", v0=v0, tol=1e-11)
        order = np.argsort(vals)
        vals = vals[order]
        vecs = vecs[:, order]
        max_res = max(float(np.linalg.norm(mv(vecs[:, j]) - vals[j] * vecs[:, j])) for j in range(5))
        require(max_res < 1e-8, f"3x3 Lanczos residual too large at h={h}")
        e0 = vals[0] / N
        gaps = [vals[j] - vals[0] for j in range(1, 5)]
        require(abs(round(e0, 6) - e_ref) <= 1e-6, f"3x3 e0 mismatch at h={h}")
        for j in range(3):
            require(abs(round(gaps[j], 4) - g_ref[j]) <= 1.1e-4, f"3x3 gap mismatch at h={h}")
        require(abs(round(gaps[3], 3) - g_ref[3]) <= 1.1e-3, f"3x3 gap4 mismatch at h={h}")
        sys.stdout.write(
            f"[OK] Part 1c (3x3 h={h:.2f}): e0={e0:.6f}, gaps=["
            f"{gaps[0]:.4f}, {gaps[1]:.4f}, {gaps[2]:.4f}, {gaps[3]:.3f}]\n"
        )
    return idx, pop, stars, plaqs, Bd, Zd


# =============================================================================
# Part 2: Finite-size sanity checks for Theorem 1 (Trotter, PSD, GKS)
# =============================================================================
def part2_theorem1_checks():
    ctx.prec = 80
    # 2a. Exact Trotter transfer matrix T_x on L_x = 1, 2, 3, L_y = 2, M = 1 (with L_y=2: 2 vertices/col,
    #     so plane state (v_0, v_1, tau_0, tau_1, phi_0, phi_1) has 2^6 = 64 states).
    Je = arb_q(1, 1)
    Jm = arb_q(9, 10)
    hx = arb_q(7, 10)
    hz = arb_q(1, 2)
    eps = arb_q(4, 10)
    t_ins = arb_q(3, 10)
    Ks = eps * Jm
    Js = eps * hz
    Kt = -arb_q(1, 2) * (eps * hx).tanh().log()
    Jt = -arb_q(1, 2) * (eps * Je).tanh().log()
    c1 = (arb_q(1, 2) * (arb(2) * eps * Je).sinh()).sqrt() * (arb_q(1, 2) * (arb(2) * eps * hx).sinh())

    def build_Tx_Ly2_M1(add_Z0=arb(0), add_B0=arb(0)):
        # 6 bits: v0, v1 (bits 0,1), tau0, tau1 (bits 2,3), phi0, phi1 (bits 4,5).
        # At M=1, m+1 = m, so tau_v^2 = 1 and sigma^{(m)} sigma^{(m+1)} = 1.
        # Intra-plane (Ly=2):
        #   - 2 v-edges: v0 connects (phi0, phi1), v1 connects (phi1, phi0). Coupling Js (+ add_Z0 on v0).
        #   - 2 temporal plaquettes on v: v0^2 tau0 tau1 = tau0 tau1, v1^2 tau1 tau0 = tau0 tau1. Coupling Kt each.
        #   - 2 temporal Higgs links: tau0 phi0^2 = tau0, tau1 phi1^2 = tau1. Coupling Jt each.
        S = 64
        Win_s = [arb(0)] * S
        for s in range(S):
            v0 = 1 if ((s >> 0) & 1) == 0 else -1
            v1 = 1 if ((s >> 1) & 1) == 0 else -1
            t0 = 1 if ((s >> 2) & 1) == 0 else -1
            t1 = 1 if ((s >> 3) & 1) == 0 else -1
            p0 = 1 if ((s >> 4) & 1) == 0 else -1
            p1 = 1 if ((s >> 5) & 1) == 0 else -1
            w = ((Js + add_Z0) * arb(v0 * p0 * p1) + Js * arb(v1 * p1 * p0) +
                 arb(2) * Kt * arb(t0 * t1) + Jt * arb(t0 + t1))
            Win_s[s] = (arb_q(1, 2) * w).exp()
        # Crossing kernel K_0 (6 diagonal 2x2 Ising kernels on v0, v1, tau0, tau1, phi0, phi1):
        #   v0: Ks + add_B0, v1: Ks, tau0: Kt, tau1: Kt, phi0: Js, phi1: Js.
        # Apply gauge average over h = (h0, h1) in {+1, -1}^2 on right state s2:
        #   v0 -> v0 h0 h1, v1 -> v1 h0 h1, tau0 -> tau0 h0^2 = tau0, tau1 -> tau1, phi0 -> phi0 h0, phi1 -> phi1 h1.
        Kvec = [Ks + add_B0, Ks, Kt, Kt, Js, Js]
        # K_slab = sum_h K_0(s1, U_h s2)
        Tx = arb_mat(S, S)
        for s1 in range(S):
            for s2 in range(S):
                acc = arb(0)
                for hmask in range(4):
                    h0 = (hmask >> 0) & 1
                    h1 = (hmask >> 1) & 1
                    hp = h0 ^ h1
                    s2g = s2 ^ (hp << 0) ^ (hp << 1) ^ (h0 << 4) ^ (h1 << 5)
                    ex = arb(0)
                    for b in range(6):
                        same = ((s1 ^ s2g) >> b) & 1 == 0
                        ex += Kvec[b] if same else -Kvec[b]
                    acc += ex.exp()
                Tx[s1, s2] = Win_s[s1] * acc * Win_s[s2]
        return Tx, Win_s

    Tx0, Win0 = build_Tx_Ly2_M1()
    TxZ, WinZ = build_Tx_Ly2_M1(add_Z0=t_ins)
    TxB, WinB = build_Tx_Ly2_M1(add_B0=t_ins)
    # Certify exact PSD (zero shift) via the 16-dimensional gauge-invariant subspace of K_slab = Win^{-1} Tx Win^{-1}.
    h_orbs = []
    h_seen = [-1] * 64
    for s in range(64):
        if h_seen[s] >= 0:
            continue
        oid = len(h_orbs)
        cur = []
        for hmask in range(4):
            h0, h1 = hmask & 1, (hmask >> 1) & 1
            hp = h0 ^ h1
            sg = s ^ (hp << 0) ^ (hp << 1) ^ (h0 << 4) ^ (h1 << 5)
            h_seen[sg] = oid
            cur.append(sg)
        require(len(set(cur)) == 4, "h-orbit size mismatch")
        h_orbs.append(sorted(cur))
    require(len(h_orbs) == 16, "Expected 16 h-orbits")
    for name, Tx, Win_s in (("Tx0", Tx0, Win0), ("TxZ", TxZ, WinZ), ("TxB", TxB, WinB)):
        # Recover K_slab = Win^{-1} Tx Win^{-1}; check h-orbit constancy and strict PD of 16x16 reduced matrix.
        Kred = arb_mat(16, 16)
        for i, oi in enumerate(h_orbs):
            for j, oj in enumerate(h_orbs):
                ref = Tx[oi[0], oj[0]] / (Win_s[oi[0]] * Win_s[oj[0]])
                for s1 in oi:
                    for s2 in oj:
                        val = Tx[s1, s2] / (Win_s[s1] * Win_s[s2])
                        require(bool(val.overlaps(ref)), f"{name}: K_slab not h-orbit invariant")
                Kred[i, j] = ref
        certify_psd_real(Kred, f"{name} reduced K_slab PD")
    # Also verify exact trace submultiplicativity tr(Tx0^3) <= tr(Tx0^2)^{3/2}.
    tr2 = (Tx0 * Tx0).trace()
    tr3 = (Tx0 * Tx0 * Tx0).trace()
    require(is_le(tr3 * tr3, tr2 * tr2 * tr2), "tr(Tx0^3) > tr(Tx0^2)^{3/2}")

    # Compare tr(Tx0^2) * c1^4 / 2^4 against direct quantum tr(e^{-eps H_diag} e^{-eps H_off}) on 2x2.
    # For intra-plane Z_{v(0,0)} insertion on plane x=0 only, use D_Z = diag(exp(t_ins * v0 * phi0 * phi1)).
    DZ = arb_mat(64, 64)
    for s in range(64):
        v0 = 1 if ((s >> 0) & 1) == 0 else -1
        p0 = 1 if ((s >> 4) & 1) == 0 else -1
        p1 = 1 if ((s >> 5) & 1) == 0 else -1
        DZ[s, s] = (t_ins * arb(v0 * p0 * p1)).exp()
    L = 2
    N = 8
    dim = 256
    # Compute tr(e^{-eps H_diag} e^{-eps H_off} e^{t A}) in the Z basis:
    # diagonal entry <z| e^{-eps H_off} |z> = sum_{m in {0,1}^4} cosh^{4-|m|} sinh^{|m|} * <z| prod A_v^{m_v} e^{eps hx sum X_e} |z>.
    st2 = [(1 << edge_h(2, x, y)) ^ (1 << edge_h(2, x - 1, y)) ^
           (1 << edge_v(2, x, y)) ^ (1 << edge_v(2, x, y - 1))
           for x in range(2) for y in range(2)]
    pl2 = [(1 << edge_h(2, x, y)) ^ (1 << edge_h(2, x, y + 1)) ^
           (1 << edge_v(2, x, y)) ^ (1 << edge_v(2, x + 1, y))
           for x in range(2) for y in range(2)]
    ce, se = (eps * Je).cosh(), (eps * Je).sinh()
    cx, sx = (eps * hx).cosh(), (eps * hx).sinh()
    off_diag = arb(0)
    for mk in range(16):
        fm = 0
        for v in range(4):
            if (mk >> v) & 1:
                fm ^= st2[v]
        mv = mk.bit_count()
        me = fm.bit_count()
        off_diag += (ce ** (4 - mv)) * (se ** mv) * (cx ** (N - me)) * (sx ** me)

    def q_trotter_22(add_Z0=arb(0), add_B0=arb(0)):
        v0e = edge_v(2, 0, 0)
        p0 = pl2[0]
        tot = arb(0)
        for z in range(dim):
            ex = arb(0)
            for b in range(N):
                sg = arb(1) if ((z >> b) & 1) == 0 else arb(-1)
                ex += (Js + (add_Z0 if b == v0e else arb(0))) * sg
            for idx_p, pm in enumerate(pl2):
                sg = arb(1) if (z & pm).bit_count() % 2 == 0 else arb(-1)
                ex += (Ks + (add_B0 if idx_p == 0 else arb(0))) * sg
            tot += ex.exp()
        return tot * off_diag

    pref = (c1 ** 4) * arb_q(1, 16)
    require(bool((pref * (Tx0 * Tx0).trace()).overlaps(q_trotter_22())), "Trotter Z(2,2) mismatch")
    require(bool((pref * (DZ * Tx0 * Tx0).trace()).overlaps(q_trotter_22(add_Z0=t_ins))), "Trotter Z_ins mismatch")
    require(bool((pref * (TxB * Tx0).trace()).overlaps(q_trotter_22(add_B0=t_ins))), "Trotter B_ins mismatch")

    # 2b. GKS & FTC sanity check on 2x2 (float64 with huge margin).
    def e22_fl(Je_, Jm_, hx_, hz_):
        idx = np.arange(256)
        pop = np.array([bin(i).count("1") for i in range(256)])
        Bd = sum(1.0 - 2.0 * (pop[idx & p] & 1) for p in pl2)
        Zd = (8 - 2 * pop).astype(float)
        H = np.diag(-Jm_ * Bd - hz_ * Zd)
        for st in st2:
            H[idx, idx ^ st] -= Je_
        for b in range(8):
            H[idx, idx ^ (1 << b)] -= hx_
        vals, vecs = np.linalg.eigh(H)
        v = vecs[:, 0]
        return (vals[0] / 8.0, float(np.dot(v, v[idx ^ 1])), float(np.dot(v**2, 1.0 - 2.0 * (idx & 1))),
                float(np.dot(v, v[idx ^ st2[0]])), float(np.dot(v**2, 1.0 - 2.0 * (pop[idx & pl2[0]] & 1))))

    e0, x0, z0, a0, b0 = e22_fl(1.0, 1.0, 0.4, 0.4)
    ep, xp, zp, ap, bp = e22_fl(1.0, 1.0, 0.45, 0.35)
    epp, xpp, _, _, _ = e22_fl(1.0, 1.0, 0.45, 0.45)
    emm, xmm, _, _, _ = e22_fl(1.0, 1.0, 0.35, 0.35)
    ex0, _, _, _, _ = e22_fl(1.0, 1.0, 0.4, 0.0)
    require(zp <= xmm + 1e-12 and xmm <= xpp + 1e-12 and xpp <= xp + 1e-12, "GKS chain failed")
    require(b0 >= z0**4 - 1e-12 and a0 >= x0**4 - 1e-12, "GKS B_p >= Z^4 failed")
    require(e0 >= 2.0 * ex0 + 1.0 - 1e-12, "GKS supermodularity failed")
    require(2.0 * e0 - epp - emm <= 2.0 * (e0 - ep) + 1e-12, "GKS FTC inequality failed")
    sys.stdout.write("[OK] Part 2: Exact Trotter map, exact PSD of Tx0/TxZ/TxB (2x2, M=1), and GKS checks passed.\n")


# =============================================================================
# Part 3: Certified high-field purity bootstrap for all h >= 7/2
# =============================================================================
def g_arb(p):
    """Exact 1-line purity update g(p) = 1 - (1 - p)^2 / (2 p^2) for p in (0, 1]."""
    require(is_gt(p, arb(0)) and is_le(p, arb(1)), "g_arb domain requires 0 < p <= 1")
    return arb(1) - ((arb(1) - p) ** 2) / (arb(2) * p * p)


def tfirst_steps_arb(qs, qt, max_steps=16):
    """Return smallest K >= 1 with min(t_K, sx_K, sy_K) >= 99/100, else None."""
    thr = arb_q(99, 100)
    if not (is_gt(qs, arb_q(1, 2)) and is_gt(qt, arb_q(1, 2))):
        return None
    t = g_arb(qt)
    sx = g_arb(t * qs * qs)
    sy = g_arb(sx * t * t * (qs ** 4))
    for K in range(1, max_steps + 1):
        if is_ge(t, thr) and is_ge(sx, thr) and is_ge(sy, thr):
            return K
        if not (is_gt(t, arb_q(1, 2)) and is_gt(sx, arb_q(1, 2)) and is_gt(sy, arb_q(1, 2))):
            return None
        t = g_arb((t ** 4) * sx * sx * sy)
        sx = g_arb((sx ** 4) * sy * sy * t)
        sy = g_arb((sy ** 4) * t * t * sx)
    return None


def exact_4vec_L4_and_L2_norms():
    """Exact rational coefficients of the 4-vector L=4 ansatz and L=2 ||u_m||^2."""
    L = 4
    terms = []
    for x in range(L):
        for y in range(L):
            terms.append(([edge_h(L, x, y), edge_h(L, x - 1, y),
                           edge_v(L, x, y), edge_v(L, x, y - 1)], 1))
            terms.append(([edge_h(L, x, y), edge_h(L, x, y + 1),
                           edge_v(L, x, y), edge_v(L, x + 1, y)], -1))
    v0 = {}
    for ed, sgn in terms:
        for mk in range(16):
            fm = 0
            c = 1
            for t, b in enumerate(ed):
                if (mk >> t) & 1:
                    fm ^= 1 << b
                    c *= sgn
            v0[fm] = v0.get(fm, 0) + c
    require(v0.pop(0) == 32, "L=4 <0|(-V)|0> != 8")
    u = {2: {}, 3: {}, 4: {}}
    for m, c in v0.items():
        if c != 0:
            w = m.bit_count()
            require(w in (2, 3, 4), f"Unexpected L=4 weight {w}")
            u[w][m] = Fraction(c, 4)
    basis = [{0: Fraction(1)}, u[2], u[3], u[4]]
    G = [sum(val * val for val in b.values()) for b in basis]
    Vm = [[Fraction(0)] * 4 for _ in range(4)]
    wmap = {0: 0, 2: 1, 3: 2, 4: 3}
    for i in range(4):
        for a, va in basis[i].items():
            for ed, sgn in terms:
                for mk in range(16):
                    fm = 0
                    sg = -1
                    for t, b in enumerate(ed):
                        if (mk >> t) & 1:
                            fm ^= 1 << b
                            sg *= sgn
                        elif (a >> b) & 1:
                            sg = -sg
                    bb = a ^ fm
                    w = bb.bit_count()
                    if w in wmap:
                        j = wmap[w]
                        vb = basis[j].get(bb)
                        if vb is not None:
                            Vm[j][i] += va * Fraction(sg, 4) * vb
    for i in range(4):
        for j in range(4):
            require(Vm[i][j] == Vm[j][i], "L=4 4-vec Vm not symmetric")
    require(G == [Fraction(1), Fraction(20), Fraction(8), Fraction(2)], "L=4 G mismatch")
    Vm_expected = [
        [Fraction(-8), Fraction(-20), Fraction(-8), Fraction(-2)],
        [Fraction(-20), Fraction(-109), Fraction(-14), Fraction(-9)],
        [Fraction(-8), Fraction(-14), Fraction(-50), Fraction(-4)],
        [Fraction(-2), Fraction(-9), Fraction(-4), Fraction(-12)],
    ]
    require(Vm == Vm_expected, "L=4 4-vec Vm mismatch")
    cs = [Fraction(1), Fraction(1, 4), Fraction(1, 6), Fraction(1, 8)]
    d2 = sum(G[i] * cs[i] ** 2 for i in range(1, 4))
    n0 = Vm[0][0]
    n1 = (2 * sum(m * G[i] * cs[i] ** 2 for i, m in [(1, 2), (2, 3), (3, 4)]) +
          2 * sum(Vm[0][i] * cs[i] for i in range(1, 4)))
    n2 = sum(Vm[i][j] * cs[i] * cs[j] for i in range(1, 4) for j in range(1, 4))
    require((n0, n1, n2, d2) == (Fraction(-8), Fraction(-79, 12), Fraction(-1481, 144), Fraction(433, 288)),
            "L=4 rational ansatz mismatch")

    # L = 2 ||u_m^{(2)}||^2
    terms2 = []
    for x in range(2):
        for y in range(2):
            terms2.append(([edge_h(2, x, y), edge_h(2, x - 1, y),
                            edge_v(2, x, y), edge_v(2, x, y - 1)], 1))
            terms2.append(([edge_h(2, x, y), edge_h(2, x, y + 1),
                            edge_v(2, x, y), edge_v(2, x + 1, y)], -1))
    w0 = {}
    for ed, sgn in terms2:
        for mk in range(16):
            fm = 0
            c = 1
            for k, b in enumerate(ed):
                if (mk >> k) & 1:
                    fm ^= 1 << b
                    c *= sgn
            w0[fm] = w0.get(fm, 0) + c
    require(w0.pop(0) == 8, "L=2 <0|(-V)|0> != 2")
    u2n = {m: sum(Fraction(c, 4) ** 2 for k, c in w0.items() if k.bit_count() == m) for m in (1, 2, 3, 4)}
    require(u2n == {1: Fraction(0), 2: Fraction(6), 3: Fraction(2), 4: Fraction(1, 2)}, "L=2 u2n mismatch")
    return G, Vm


def apply_perm_mask(mask, p):
    out = 0
    m = mask
    while m:
        lsb = m & -m
        out |= 1 << p[lsb.bit_length() - 1]
        m ^= lsb
    return out


def make_full_sym_perms(L):
    N = 2 * L * L
    perms = []
    for dx in range(L):
        for dy in range(L):
            for rot in range(4):
                for ref in range(2):
                    for dual in range(2):
                        p = [0] * N
                        for x in range(L):
                            for y in range(L):
                                for typ in range(2):
                                    mx = (2 * x + (1 if typ == 0 else 0)) % (2 * L)
                                    my = (2 * y + (0 if typ == 0 else 1)) % (2 * L)
                                    if dual:
                                        mx = (mx + 1) % (2 * L)
                                        my = (my + 1) % (2 * L)
                                    if ref:
                                        mx, my = my, mx
                                    for _ in range(rot):
                                        mx, my = (-my) % (2 * L), mx
                                    mx = (mx + 2 * dx) % (2 * L)
                                    my = (my + 2 * dy) % (2 * L)
                                    dst = (edge_h(L, (mx - 1) // 2, my // 2) if mx % 2 == 1
                                           else edge_v(L, mx // 2, (my - 1) // 2))
                                    p[edge_h(L, x, y) if typ == 0 else edge_v(L, x, y)] = dst
                        perms.append((tuple(p), dual))
    require(len(set(perms)) == 16 * L * L, f"Symmetry group size != 16 L^2 on L={L}")
    return perms


def build_trivial_sector_exact(L, kmax):
    """Exact arb_mat VPP and G_m (m=kmax+1..min(N, kmax+4)) in Z_L^2 x D_4 x D trivial sector (X' basis)."""
    N = 2 * L * L
    perms = make_full_sym_perms(L)
    reps = []
    sizes = []
    pops = []
    rep_id = {}
    sign_of = {}
    for k in range(kmax + 1):
        for bits in combinations(range(N), k):
            m = 0
            for b in bits:
                m |= 1 << b
            if m in rep_id:
                continue
            seen = {}
            ok = True
            for p, dual in perms:
                m2 = apply_perm_mask(m, p)
                sg = -1 if (dual and (k & 1)) else 1
                prev = seen.get(m2)
                if prev is None:
                    seen[m2] = sg
                elif prev != sg:
                    ok = False
            if not ok:
                for m2 in seen:
                    rep_id[m2] = -1
                continue
            oid = len(reps)
            reps.append(m)
            sizes.append(len(seen))
            pops.append(k)
            for m2, sg in seen.items():
                rep_id[m2] = oid
                sign_of[m2] = sg
    M = len(reps)
    terms = []
    for x in range(L):
        for y in range(L):
            terms.append(([edge_h(L, x, y), edge_h(L, x - 1, y),
                           edge_v(L, x, y), edge_v(L, x, y - 1)], 1))
            terms.append(([edge_h(L, x, y), edge_h(L, x, y + 1),
                           edge_v(L, x, y), edge_v(L, x + 1, y)], -1))
    # Store exact integer numerator c where entry = c / 4 * sqrt(size_i / size_j).
    v_int = [[0] * M for _ in range(M)]
    q_maps = {m: {} for m in range(kmax + 1, min(N, kmax + 4) + 1)}
    q_size = {}
    q_cache = {}

    def canon_q(mask):
        res = q_cache.get(mask)
        if res is not None:
            return res
        k = mask.bit_count()
        seen = {}
        best = mask
        best_sg = 1
        ok = True
        for p, dual in perms:
            m2 = apply_perm_mask(mask, p)
            sg = -1 if (dual and (k & 1)) else 1
            prev = seen.get(m2)
            if prev is None:
                seen[m2] = sg
                if m2 < best:
                    best = m2
                    best_sg = sg
            elif prev != sg:
                ok = False
                break
        if not ok:
            res = (-1, 0, 0)
        else:
            res = (best, best_sg, len(seen))
        q_cache[mask] = res
        return res

    for i, m in enumerate(reps):
        for ed, sgn in terms:
            for mk in range(16):
                fm = 0
                sg = -1
                for t, b in enumerate(ed):
                    if (mk >> t) & 1:
                        fm ^= 1 << b
                        sg *= sgn
                    elif (m >> b) & 1:
                        sg = -sg
                m2 = m ^ fm
                k2 = m2.bit_count()
                if k2 <= kmax:
                    j = rep_id[m2]
                    if j >= 0:
                        v_int[j][i] += sg * sign_of[m2]
                else:
                    best, bsg, sz = canon_q(m2)
                    if best >= 0:
                        d = q_maps[k2].setdefault(best, {})
                        d[i] = d.get(i, 0) + sg * bsg
                        q_size[best] = sz

    # Verify exact integer symmetry: v_int[j][i] * sizes[i] == v_int[i][j] * sizes[j].
    for i in range(M):
        for j in range(i + 1, M):
            require(v_int[j][i] * sizes[i] == v_int[i][j] * sizes[j], f"Trivial V asym L={L}")
    sq = [arb(s).sqrt() for s in sizes]
    sq_f = [math.sqrt(s) for s in sizes]
    inv4 = arb_q(1, 4)
    VPP = arb_mat(M, M)
    VPP_f = np.zeros((M, M), dtype=np.float64)
    for i in range(M):
        for j in range(M):
            c = v_int[j][i]
            if c:
                VPP[j, i] = arb(c) * inv4 * sq[i] / sq[j]
                VPP_f[j, i] = 0.25 * c * sq_f[i] / sq_f[j]
    # Assemble exact rational G_m = V_{P,m}^T V_{m,P}: entry (a, b) = sqrt(s_a s_b) / 16 * sum_q d[a]*d[b]/sz_q.
    # Since every sz_q divides |G| = 16 L^2, |G| / sz_q is an exact integer.
    g_ord = 16 * L * L
    Gs = {}
    Gs_f = {}
    inv16g = arb_q(1, 16 * g_ord)
    for k2, qdict in q_maps.items():
        if not qdict:
            continue
        g_int = [[0] * M for _ in range(M)]
        for best, d in qdict.items():
            sz = q_size[best]
            require(g_ord % sz == 0, "orbit size does not divide |G|")
            mult = g_ord // sz
            items = list(d.items())
            for a, va in items:
                for b, vb in items:
                    g_int[a][b] += mult * va * vb
        Ga = arb_mat(M, M)
        Gf = np.zeros((M, M), dtype=np.float64)
        for a in range(M):
            for b in range(M):
                c = g_int[a][b]
                if c:
                    Ga[a, b] = arb(c) * inv16g * sq[a] * sq[b]
                    Gf[a, b] = c * sq_f[a] * sq_f[b] / (16.0 * g_ord)
        Gs[k2] = Ga
        Gs_f[k2] = Gf
    return M, VPP, VPP_f, Gs, Gs_f, pops


def build_mom_sector_exact(L, kx, ky, kmax):
    """Exact arb_mat (Vre, Vim) and (Gre, Gim) for Z_L^2 momentum (kx, ky), L in {2, 3}."""
    require(L in (2, 3), "build_mom_sector_exact supports L in {2, 3}")
    N = 2 * L * L

    def shift_m(m, dx, dy):
        out = 0
        while m:
            lsb = m & -m
            b = lsb.bit_length() - 1
            m ^= lsb
            if b < L * L:
                out |= 1 << edge_h(L, b // L + dx, b % L + dy)
            else:
                bb = b - L * L
                out |= 1 << edge_v(L, bb // L + dx, bb % L + dy)
        return out

    reps = []
    sizes = []
    pops = []
    info = {}
    for k in range(kmax + 1):
        for bits in combinations(range(N), k):
            m = 0
            for b in bits:
                m |= 1 << b
            if m in info:
                continue
            orb = {}
            ok = True
            for dx in range(L):
                for dy in range(L):
                    m2 = shift_m(m, dx, dy)
                    if m2 not in orb:
                        orb[m2] = (dx, dy)
                    if m2 == m and (kx * dx + ky * dy) % L != 0:
                        ok = False
            if not ok:
                for m2 in orb:
                    info[m2] = None
                continue
            oid = len(reps)
            reps.append(m)
            sizes.append(len(orb))
            pops.append(k)
            for m2, (dx, dy) in orb.items():
                info[m2] = (oid, dx, dy)
    M = len(reps)
    terms = []
    for x in range(L):
        for y in range(L):
            terms.append(([edge_h(L, x, y), edge_h(L, x - 1, y),
                           edge_v(L, x, y), edge_v(L, x, y - 1)], 1))
            terms.append(([edge_h(L, x, y), edge_h(L, x, y + 1),
                           edge_v(L, x, y), edge_v(L, x + 1, y)], -1))

    # Represent w^{-r} as (p, q) meaning (p + q*i*sqrt(3)) / 2 for L=3, or (p, 0)/1 for L=2.
    def phase_int(r):
        rr = (-r) % L
        if L == 2:
            return (1 if rr == 0 else -1, 0)
        if rr == 0:
            return (2, 0)
        if rr == 1:
            return (-1, 1)
        return (-1, -1)

    is_real = (kx == 0 and ky == 0) or (L == 2)
    vr = [[0] * M for _ in range(M)]
    vi = [[0] * M for _ in range(M)]
    q_maps = {m: {} for m in range(kmax + 1, min(N, kmax + 4) + 1)}
    q_size = {}
    q_cache = {}

    def canon_q(mask):
        res = q_cache.get(mask)
        if res is not None:
            return res
        best = mask
        orb = {}
        ok = True
        for dx in range(L):
            for dy in range(L):
                m2 = shift_m(mask, dx, dy)
                if m2 < best:
                    best = m2
                if m2 not in orb:
                    orb[m2] = (dx, dy)
                if m2 == mask and (kx * dx + ky * dy) % L != 0:
                    ok = False
        if not ok:
            q_cache[mask] = (-1, 0, 0, 0)
            return q_cache[mask]
        d0 = None
        for dx in range(L):
            for dy in range(L):
                if shift_m(best, dx, dy) == mask:
                    d0 = (dx, dy)
                    break
            if d0 is not None:
                break
        q_cache[mask] = (best, d0[0], d0[1], len(orb))
        return q_cache[mask]

    for i, m in enumerate(reps):
        for ed, sgn in terms:
            for mk in range(16):
                fm = 0
                sg = -1
                for t, b in enumerate(ed):
                    if (mk >> t) & 1:
                        fm ^= 1 << b
                        sg *= sgn
                    elif (m >> b) & 1:
                        sg = -sg
                m2 = m ^ fm
                k2 = m2.bit_count()
                if k2 <= kmax:
                    inf = info[m2]
                    if inf is not None:
                        j, dx, dy = inf
                        pr, pi_ = phase_int(kx * dx + ky * dy)
                        vr[j][i] += sg * pr
                        vi[j][i] += sg * pi_
                else:
                    best, dx, dy, sz = canon_q(m2)
                    if best >= 0:
                        pr, pi_ = phase_int(kx * dx + ky * dy)
                        d = q_maps[k2].setdefault(best, {})
                        ar, ai = d.get(i, (0, 0))
                        d[i] = (ar + sg * pr, ai + sg * pi_)
                        q_size[best] = sz

    # Exact integer Hermiticity check: vr[j][i]*s_i == vr[i][j]*s_j, vi[j][i]*s_i == -vi[i][j]*s_j.
    for i in range(M):
        require(vi[i][i] == 0, "Mom V imag diag")
        for j in range(i + 1, M):
            require(vr[j][i] * sizes[i] == vr[i][j] * sizes[j], "Mom V re asym")
            require(vi[j][i] * sizes[i] == -vi[i][j] * sizes[j], "Mom V im asym")
    denom_ph = 2 if L == 3 else 1
    sq = [arb(s).sqrt() for s in sizes]
    sq_f = [math.sqrt(s) for s in sizes]
    sq3 = arb(3).sqrt()
    sq3_f = math.sqrt(3.0)
    Vre = arb_mat(M, M)
    Vim = arb_mat(M, M)
    V_f = np.zeros((M, M), dtype=np.float64 if is_real else np.complex128)
    inv_v = arb_q(1, 4 * denom_ph)
    for i in range(M):
        for j in range(M):
            cr, ci = vr[j][i], vi[j][i]
            if cr:
                Vre[j, i] = arb(cr) * inv_v * sq[i] / sq[j]
            if ci:
                Vim[j, i] = arb(ci) * sq3 * inv_v * sq[i] / sq[j]
            if cr or ci:
                if is_real:
                    V_f[j, i] = cr * sq_f[i] / (4.0 * denom_ph * sq_f[j])
                else:
                    V_f[j, i] = (cr + 1j * ci * sq3_f) * sq_f[i] / (4.0 * denom_ph * sq_f[j])
    g_ord = L * L
    Gre = {}
    Gim = {}
    G_f = {}
    inv_g = arb_q(1, 16 * denom_ph * denom_ph * g_ord)
    for k2, qdict in q_maps.items():
        if not qdict:
            continue
        gr = [[0] * M for _ in range(M)]
        gi = [[0] * M for _ in range(M)]
        for best, d in qdict.items():
            sz = q_size[best]
            require(g_ord % sz == 0, "mom orbit size mismatch")
            mult = g_ord // sz
            items = list(d.items())
            for a, (ar, ai) in items:
                for b, (br, bi) in items:
                    # conj(ar + i sq3 ai) * (br + i sq3 bi) = (ar br + 3 ai bi) + i sq3 (ar bi - ai br)
                    gr[a][b] += mult * (ar * br + 3 * ai * bi)
                    gi[a][b] += mult * (ar * bi - ai * br)
        Gra = arb_mat(M, M)
        Gia = arb_mat(M, M)
        Gf = np.zeros((M, M), dtype=np.float64 if is_real else np.complex128)
        for a in range(M):
            for b in range(M):
                cr, ci = gr[a][b], gi[a][b]
                if cr:
                    Gra[a, b] = arb(cr) * inv_g * sq[a] * sq[b]
                if ci:
                    Gia[a, b] = arb(ci) * sq3 * inv_g * sq[a] * sq[b]
                if cr or ci:
                    if is_real:
                        Gf[a, b] = cr * sq_f[a] * sq_f[b] / (16.0 * denom_ph * denom_ph * g_ord)
                    else:
                        Gf[a, b] = (cr + 1j * ci * sq3_f) * sq_f[a] * sq_f[b] / (16.0 * denom_ph * denom_ph * g_ord)
        Gre[k2] = Gra
        Gim[k2] = Gia
        G_f[k2] = Gf
    return M, is_real, Vre, Vim, V_f, Gre, Gim, G_f, pops


def certify_schur_eig_lb(N, h_arb, h_f, M, VPP, VPP_f, Gs, Gs_f, pops, kmax, mu_dict, target_rank, label,
                         Vim=None, Gim=None, margin=1e-4):
    """Certify E_{target_rank} > lam in exact arb_mat (target_rank in {0, 1})."""
    sq2 = arb(2).sqrt()
    sq2_f = math.sqrt(2.0)
    # Float estimate of Schur eigenvalue (monotone decreasing in lam, so fixed-point converges fast).
    pops_f = np.array(pops, dtype=np.float64)
    HP_f = VPP_f + np.diag(-sq2_f * h_f * N + 2.0 * sq2_f * h_f * pops_f)
    evals0 = np.linalg.eigvalsh(HP_f)
    lam_f = float(evals0[target_rank]) - margin
    for _ in range(8):
        Sf = HP_f.copy()
        for k2, Gf in Gs_f.items():
            mk_f = float(mu_dict[k2].lower())
            if mk_f <= lam_f + 1e-2:
                lam_f = mk_f - 1.0
                break
            Sf -= Gf / (mk_f - lam_f)
        else:
            ev_s = np.linalg.eigvalsh(Sf)
            nxt = float(ev_s[target_rank])
            if abs(nxt - lam_f) <= 0.1 * margin:
                lam_f = min(lam_f, nxt)
                break
            lam_f = nxt
    lam_f -= margin
    lam_a = arb(float(lam_f))
    # Build exact S(lam_a) in arb_mat; verify mu_m > lam_a for all m in {kmax + 1, ..., N}.
    require(0 <= kmax <= N and all(0 <= p <= kmax for p in pops), f"{label}: invalid kmax")
    require(all(kmax < k2 <= min(N, kmax + 4) for k2 in Gs), f"{label}: unexpected G_m key")
    for m in range(kmax + 1, N + 1):
        require(m in mu_dict and is_gt(mu_dict[m], lam_a), f"{label}: mu_{m} <= lam")
    Sre = arb_mat(VPP)
    for i in range(M):
        Sre[i, i] = Sre[i, i] - sq2 * h_arb * arb(N) + arb(2) * sq2 * h_arb * arb(pops[i]) - lam_a
    for k2, Ga in Gs.items():
        Sre = Sre - Ga * (arb(1) / (mu_dict[k2] - lam_a))
    if Vim is None:
        if target_rank == 1:
            # Add rank-1 c * v0 v0^T where v0 is float ground eigenvector of S(lam_a).
            Sf = HP_f - np.eye(M) * lam_f
            for k2, Gf in Gs_f.items():
                Sf -= Gf / (float(mu_dict[k2].lower()) - lam_f)
            evs, ecs = np.linalg.eigh(Sf)
            require(evs[1] > 0.0, f"{label}: float E1 <= lam ({evs[1]:.3e})")
            v0 = ecs[:, 0]
            c_shift = arb(float(max(1.0, abs(evs[0]) + 10.0)))
            v_a = arb_mat(M, 1, [arb(float(x)) for x in v0])
            Sre = Sre + (v_a * v_a.transpose()) * c_shift
        certify_psd_real(Sre, label)
    else:
        require(target_rank == 0, "Hermitian target_rank=1 not used")
        Sim = arb_mat(Vim)
        for k2, Gia in Gim.items():
            Sim = Sim - Gia * (arb(1) / (mu_dict[k2] - lam_a))
        certify_psd_hermitian(Sre, Sim, label)
    return lam_a


# =============================================================================
# Inf x 6 exact 3half Z'-Jastrow variational certifier (100% FLINT/Arb)
# =============================================================================
def setup_d6_orbs():
    L = 6
    K = 64
    S = K * K

    def rot_k(x, dy):
        return ((x << dy) | (x >> (L - dy))) & 63 if dy else x

    def ref_h(x):
        o = 0
        for y in range(L):
            if (x >> y) & 1:
                o |= 1 << ((-y) % L)
        return o

    def ref_v(x):
        o = 0
        for y in range(L):
            if (x >> y) & 1:
                o |= 1 << ((-y - 1) % L)
        return o

    rh = [ref_h(x) for x in range(K)]
    rv = [ref_v(x) for x in range(K)]
    rot_tbl = [[rot_k(x, dy) for x in range(K)] for dy in range(L)]
    orbs = []
    seen = [-1] * S
    for s in range(S):
        if seen[s] >= 0:
            continue
        oid = len(orbs)
        cur = set()
        hm, vm = s >> 6, s & 63
        for dy in range(L):
            h1, v1 = rot_tbl[dy][hm], rot_tbl[dy][vm]
            cur.add((h1 << 6) | v1)
            cur.add((rh[h1] << 6) | rv[v1])
        cur_s = sorted(cur)
        for u in cur_s:
            seen[u] = oid
        orbs.append(cur_s)
    return orbs, seen, rh, rv, rot_tbl


def propose_3half_templates(h_mid, idx3, pop3, stars3, Bd3, Zd3, cut=3e-5, scale_bits=30):
    """Heuristic float64 extractor for exact dyadic D- and y-reflection-symmetric 3half templates."""
    L = 3
    N = 18
    dim = 1 << N
    diag = -Bd3 - h_mid * Zd3

    def mv(v):
        out = diag * v
        for st in stars3:
            out -= v[idx3 ^ st]
        for b in range(N):
            out -= h_mid * v[idx3 ^ (1 << b)]
        return out

    v_init = np.ones(dim, dtype=np.float64)
    _, vecs = eigsh(LinearOperator((dim, dim), matvec=mv, dtype=np.float64),
                    k=1, which="SA", v0=v_init, tol=1e-11)
    psi = vecs[:, 0].copy()
    s8, c8 = math.sin(math.pi / 8.0), math.cos(math.pi / 8.0)
    for b in range(N):
        v = psi.reshape(-1, 2, 1 << b)
        v0 = v[:, 0, :].copy()
        v1 = v[:, 1, :].copy()
        v[:, 0, :] = s8 * v0 + c8 * v1
        v[:, 1, :] = c8 * v0 - s8 * v1
    if psi[0] < 0.0:
        psi = -psi
    a = np.log(psi).copy()
    for b in range(N):
        v = a.reshape(-1, 2, 1 << b)
        x = v[:, 0, :].copy()
        y = v[:, 1, :].copy()
        v[:, 0, :] = x + y
        v[:, 1, :] = x - y
    a /= dim

    acc = {}
    seen = set()

    def norm_A(rel):
        mn = min(ry for _, ry in rel)
        return tuple(sorted((rx, ry - mn) for rx, ry in rel))

    for m in range(1, dim):
        if abs(a[m]) < cut or m in seen:
            continue
        edges = []
        for b in range(N):
            if (m >> b) & 1:
                if b < 9:
                    edges.append((2 * (b // 3) + 1, 2 * (b % 3)))
                else:
                    edges.append((2 * ((b - 9) // 3), 2 * ((b - 9) % 3) + 1))
        xs = [e[0] for e in edges]
        ys = [e[1] for e in edges]
        best_sx = 99
        best_x0 = 0
        for x0 in range(6):
            vx = [(u - x0) % 6 for u in xs]
            sp = max(vx) - min(vx)
            if sp < best_sx:
                best_sx = sp
                best_x0 = (x0 + min(vx)) % 6
        if best_sx > 2:
            continue
        best_sy = 99
        best_y0 = 0
        for y0 in range(3):
            vy = [(u - 2 * y0) % 6 for u in ys]
            sp = max(vy) - min(vy)
            if sp < best_sy:
                best_sy = sp
                best_y0 = y0
        if best_sy > 3:
            continue
        for dx in range(3):
            for dy in range(3):
                m2 = 0
                for x2, y2 in edges:
                    xx = (x2 + 2 * dx) % 6
                    yy = (y2 + 2 * dy) % 6
                    m2 |= 1 << (edge_h(3, (xx - 1) // 2, yy // 2) if xx % 2 == 1
                                else edge_v(3, xx // 2, (yy - 1) // 2))
                seen.add(m2)
        coeff = float(a[m])
        if best_x0 % 2 == 1:
            dx = -((best_x0 - 1) // 2 + 1)
            rel = [((x2 + 2 * dx + 1) % 6, ((y2 - 2 * best_y0) % 6) // 2) for x2, y2 in edges]
            r0 = norm_A(rel)
            acc[r0] = acc.get(r0, 0.0) + 0.5 * coeff
        else:
            dx = -(best_x0 // 2)
            relB = [((x2 + 2 * dx) % 6, ((y2 - 2 * best_y0) % 6) // 2) for x2, y2 in edges]
            relA = [(rx, ry - 1 if rx == 1 else ry) for rx, ry in relB]
            sg = -1.0 if len(relA) % 2 == 1 else 1.0
            r0 = norm_A(relA)
            acc[r0] = acc.get(r0, 0.0) + 0.5 * sg * coeff

    scale = 1 << scale_bits
    intA = {}
    for rel, c in sorted(acc.items()):
        rref = norm_A([(rx, (-ry - 1) if rx == 1 else -ry) for rx, ry in rel])
        if rel <= rref:
            c_avg = c if rel == rref else 0.5 * (c + acc.get(rref, 0.0))
            ci = int(round(c_avg * scale))
            if ci != 0:
                intA[rel] = ci
                if rref != rel:
                    intA[rref] = ci
    intB = {}
    for rel, ci in sorted(intA.items()):
        rB = [(rx, ry + 1 if rx == 1 else ry) for rx, ry in rel]
        mn = min(ry for _, ry in rB)
        rB = tuple(sorted((rx, ry - mn) for rx, ry in rB))
        intB[rB] = -ci if len(rel) % 2 == 1 else ci
    return sorted(intA.items()), sorted(intB.items())


def certify_perron_krawczyk(T0, weights, label):
    """Certify unique positive Perron eigenpair (v, lam) of scaled T0 with sum_i w_i v_i = 1."""
    n = T0.nrows()
    T_fl = np.array([[float(T0[i, j].mid()) for j in range(n)] for i in range(n)], dtype=np.float64)
    w_fl = np.array(weights, dtype=np.float64)
    v = np.ones(n, dtype=np.float64) / np.sum(w_fl)
    for _ in range(40):
        v = T_fl @ v
        lam = float(np.dot(w_fl, v))
        v /= lam
    # Scale T0 by exact power of two so lam_s in [0.5, 2].
    shift = int(math.floor(math.log2(lam)))
    sc = arb(2) ** shift
    Ts = T0 * (arb(1) / sc)
    Ts_fl = T_fl / float(2.0 ** shift)
    lam_s = lam / float(2.0 ** shift)

    # Exact candidate (v, lam_s)
    v_a = arb_mat(n, 1, [arb(float(x)) for x in v])
    w_a = arb_mat(1, n, [arb(int(x)) for x in weights])
    lam_a = arb(float(lam_s))

    J_fl = np.zeros((n + 1, n + 1), dtype=np.float64)
    J_fl[:n, :n] = Ts_fl - lam_s * np.eye(n)
    J_fl[:n, n] = -v
    J_fl[n, :n] = w_fl
    R_fl = np.linalg.inv(J_fl)

    J = arb_mat(n + 1, n + 1)
    for i in range(n):
        for j in range(n):
            J[i, j] = Ts[i, j] - (lam_a if i == j else arb(0))
        J[i, n] = -v_a[i, 0]
        J[n, i] = w_a[0, i]
    R = arb_mat([[arb(float(R_fl[i, j])) for j in range(n + 1)] for i in range(n + 1)])
    Fr = Ts * v_a - v_a * lam_a
    Fn = (w_a * v_a)[0, 0] - arb(1)
    F = arb_mat(n + 1, 1)
    for i in range(n):
        F[i, 0] = Fr[i, 0]
    F[n, 0] = Fn
    I_np1 = arb_mat(n + 1, n + 1)
    for i in range(n + 1):
        I_np1[i, i] = arb(1)
    eps = mat_inf_norm_upper(R * F)
    th0 = mat_inf_norm_upper(I_np1 - R * J)
    Rinf = mat_inf_norm_upper(R)
    delta = arb_q(1, 1 << 34)
    kap = th0 + arb(2) * delta * Rinf
    require(is_lt(kap, arb_q(1, 2)), f"{label}: Krawczyk kappa >= 1/2")
    require(is_le(eps, delta * (arb(1) - kap)), f"{label}: Krawczyk residual too large")
    v_cert = [arb(v_a[i, 0].mid(), v_a[i, 0].rad() + delta) for i in range(n)]
    for i in range(n):
        require(is_gt(v_cert[i], arb(0)), f"{label}: non-positive eigenvector entry {i}")
    lam_cert = arb(lam_a.mid(), lam_a.rad() + delta) * sc
    require(is_gt(lam_cert, arb(0)), f"{label}: non-positive eigenvalue")
    return v_cert, lam_cert


def certify_inf_3half_L6(tplA_int, tplB_int, orbs_data, label, scale_bits=30):
    """Certify exact (M->inf) x 6 Perron expectations (ex_h, ex_v, ea, eb) in FLINT/Arb."""
    orbs, seen, rh, rv, rot_tbl = orbs_data
    L = 6
    K = 64
    scale = 1 << scale_bits
    arr = np.arange(K, dtype=np.int32)
    par = np.zeros(K, dtype=np.int8)
    for b in range(L):
        par ^= ((arr >> b) & 1).astype(np.int8)
    sg = (1 - 2 * par).astype(np.int64)

    # Exact int64 accumulation with overflow check.
    def build_F_int(tpl_int):
        max_abs = sum(abs(ci) for _, ci in tpl_int) * L
        require(max_abs < (1 << 60), f"{label}: int64 overflow risk")
        F = np.zeros((K, K, K), dtype=np.int64)
        for rel, ci in tpl_int:
            for dy in range(L):
                ml = mm = mr = 0
                for rx, ry in rel:
                    bit = 1 << ((ry + dy) % L)
                    if rx == 0:
                        ml |= bit
                    elif rx == 1:
                        mm |= bit
                    else:
                        mr |= bit
                F += ci * sg[arr & mm][:, None, None] * sg[arr & ml][None, :, None] * sg[arr & mr][None, None, :]
        return F

    FA_i = build_F_int(tplA_int)
    FB_i = build_F_int(tplB_int)
    # Exact D_6 (Z_6 semidirect Z_2) invariance check on all 262,144 entries.
    rh_a = np.array(rh, dtype=np.int32)
    rv_a = np.array(rv, dtype=np.int32)
    r1_a = np.array(rot_tbl[1], dtype=np.int32)
    require(bool(np.array_equal(FA_i, FA_i[np.ix_(rv_a, rh_a, rh_a)])), f"{label}: FA not y-ref sym")
    require(bool(np.array_equal(FB_i, FB_i[np.ix_(rh_a, rv_a, rv_a)])), f"{label}: FB not y-ref sym")
    require(bool(np.array_equal(FA_i, FA_i[np.ix_(r1_a, r1_a, r1_a)])), f"{label}: FA not y-trans sym")
    require(bool(np.array_equal(FB_i, FB_i[np.ix_(r1_a, r1_a, r1_a)])), f"{label}: FB not y-trans sym")

    inv_scale = arb_q(1, scale)
    uniq = sorted(set(FA_i.ravel().tolist()) | set(FB_i.ravel().tolist()))
    exp_map = {u: (arb(u) * inv_scale).exp() for u in uniq}
    sq_map = {u: exp_map[u] * exp_map[u] for u in uniq}

    FA_l = FA_i.tolist()
    FB_l = FB_i.tolist()
    EA = [[[exp_map[FA_l[v][h1][h2]] for h2 in range(K)] for h1 in range(K)] for v in range(K)]
    EB = [[[exp_map[FB_l[h][v1][v2]] for v2 in range(K)] for v1 in range(K)] for h in range(K)]
    TA_m = [arb_mat([[sq_map[FA_l[v][h1][h2]] for h2 in range(K)] for h1 in range(K)]) for v in range(K)]
    TB_m = [arb_mat([[sq_map[FB_l[h][v1][v2]] for v2 in range(K)] for v1 in range(K)]) for h in range(K)]

    # Build T0 (Mo x Mo) in D_6 (Z_6 semidirect Z_2) trivial sector:
    # T0[i, j] = sum_{(h', v') in orb_j} TA[v_i, h_i, h'] * TB[h', v_i, v'].
    Mo = len(orbs)
    ps = [len(o) for o in orbs]
    # Group orbit reps by v_i.
    reps_by_v = [[] for _ in range(K)]
    for i, o in enumerate(orbs):
        s = o[0]
        reps_by_v[s & 63].append((i, s >> 6))
    # Precompute for each (h', v') its orbit id (seen[(h'<<6)|v']).
    T0 = arb_mat(Mo, Mo)
    for v in range(K):
        rlist = reps_by_v[v]
        if not rlist:
            continue
        MB = arb_mat(K, Mo)
        for hp in range(K):
            row_hp = FB_l[hp][v]
            for vp in range(K):
                j = seen[(hp << 6) | vp]
                MB[hp, j] = MB[hp, j] + sq_map[row_hp[vp]]
        A_sub = arb_mat(len(rlist), K)
        for idx_r, (_, hi) in enumerate(rlist):
            row_hi = FA_l[v][hi]
            for hp in range(K):
                A_sub[idx_r, hp] = sq_map[row_hi[hp]]
        prod = A_sub * MB
        for idx_r, (i, _) in enumerate(rlist):
            for j in range(Mo):
                T0[i, j] = prod[idx_r, j]

    # Certify right Perron vector (T0 r = lam r, sum p_i r_i = 1) and left (T0^T w = lam w, sum w_i = 1, l_i = w_i / p_i).
    r_orb, lam_r = certify_perron_krawczyk(T0, ps, f"{label} right")
    w_orb, lam_l = certify_perron_krawczyk(T0.transpose(), [1] * Mo, f"{label} left")
    require(bool(lam_r.overlaps(lam_l)), f"{label}: left/right Perron eigenvalue disjoint")
    lam = lam_r.intersection(lam_l)
    l_orb = [w_orb[i] / arb(ps[i]) for i in range(Mo)]

    # Expand r, l to 64x64 lists of arb: l_mat[h][v], r_mat[h][v].
    l_hv = [[l_orb[seen[(h << 6) | v]] for v in range(K)] for h in range(K)]
    r_hv = [[r_orb[seen[(h << 6) | v]] for v in range(K)] for h in range(K)]
    nrm = arb(0)
    for i in range(Mo):
        nrm += w_orb[i] * r_orb[i]
    require(is_gt(nrm, arb(0)), f"{label}: l^T r <= 0")

    def apply_A(vec_hv, fv, fh1, fh2):
        # out[H][v] = sum_h vec[h][v] * EA[v][h][H] * EA[v^fv][h^fh1][H^fh2]
        out = [[None] * K for _ in range(K)]
        for v in range(K):
            row = arb_mat(1, K, [vec_hv[h][v] for h in range(K)])
            if fv == 0 and fh1 == 0 and fh2 == 0:
                res = row * TA_m[v]
            else:
                e1 = EA[v]
                e2 = EA[v ^ fv]
                M = arb_mat([[e1[h][H] * e2[h ^ fh1][H ^ fh2] for H in range(K)] for h in range(K)])
                res = row * M
            for H in range(K):
                out[H][v] = res[0, H]
        return out

    def apply_B(vec_hv, fh, fv1, fv2):
        # out[h][V] = sum_v vec[h][v] * EB[h][v][V] * EB[h^fh][v^fv1][V^fv2]
        out = []
        for h in range(K):
            row = arb_mat(1, K, vec_hv[h])
            if fh == 0 and fv1 == 0 and fv2 == 0:
                res = row * TB_m[h]
            else:
                e1 = EB[h]
                e2 = EB[h ^ fh]
                M = arb_mat([[e1[v][V] * e2[v ^ fv1][V ^ fv2] for V in range(K)] for v in range(K)])
                res = row * M
            out.append([res[0, V] for V in range(K)])
        return out

    def scale_h(vec_hv, svec):
        return [[vec_hv[h][v] if svec[h] == 1 else -vec_hv[h][v] for v in range(K)] for h in range(K)]

    def scale_v(vec_hv, svec):
        return [[vec_hv[h][v] if svec[v] == 1 else -vec_hv[h][v] for v in range(K)] for h in range(K)]

    def dot_r(vec_hv):
        s = arb(0)
        for h in range(K):
            rh_row = r_hv[h]
            vh_row = vec_hv[h]
            for v in range(K):
                s += vh_row[v] * rh_row[v]
        return s

    sg_b = [[1 if ((x >> b) & 1) == 0 else -1 for x in range(K)] for b in range(L)]

    # <X'_{h(0,0)}>
    u = apply_A(l_hv, 0, 0, 1)
    u = apply_B(u, 1, 0, 0)
    u = apply_A(u, 0, 1, 0)
    u = apply_B(u, 0, 0, 0)
    ex_h = dot_r(u) / (lam * lam * nrm)

    # <X'_{v(1,0)}>
    u = apply_A(l_hv, 0, 0, 0)
    u = apply_B(u, 0, 0, 1)
    u = apply_A(u, 1, 0, 0)
    u = apply_B(u, 0, 1, 0)
    ex_v = dot_r(u) / (lam * lam * nrm)

    # <A_{v(0,0)}>
    ea = arb(0)
    for km1 in (0, 1):
        v1 = apply_A(l_hv, 0, 0, km1)
        if km1 == 0:
            v1 = scale_h(v1, sg_b[0])
        for kv0 in range(4):
            fv0 = (kv0 & 1) | (((kv0 >> 1) & 1) << 5)
            v2 = apply_B(v1, km1, 0, fv0)
            if not (kv0 & 1):
                v2 = scale_v(v2, sg_b[0])
            if not ((kv0 >> 1) & 1):
                v2 = scale_v(v2, sg_b[5])
            for kh0 in (0, 1):
                v3 = apply_A(v2, fv0, km1, kh0)
                if kh0 == 0:
                    v3 = scale_h(v3, sg_b[0])
                v4 = apply_B(v3, kh0, fv0, 0)
                v5 = apply_A(v4, 0, kh0, 0)
                v6 = apply_B(v5, 0, 0, 0)
                ea += dot_r(v6)
    ea = ea * arb_q(1, 4) / ((lam ** 3) * nrm)

    # <B_{p(0,0)}> (note sign -1 on each Z' factor)
    l_A = apply_A(l_hv, 0, 0, 0)
    eb = arb(0)
    for kv0 in (0, 1):
        v1 = apply_B(l_A, 0, 0, kv0)
        if kv0 == 0:
            v1 = scale_v(v1, [-s for s in sg_b[0]])
        for kh0 in range(4):
            v2 = apply_A(v1, kv0, 0, kh0)
            if not (kh0 & 1):
                v2 = scale_h(v2, [-s for s in sg_b[0]])
            if not ((kh0 >> 1) & 1):
                v2 = scale_h(v2, [-s for s in sg_b[1]])
            for kv1 in (0, 1):
                v3 = apply_B(v2, kh0, kv0, kv1)
                if kv1 == 0:
                    v3 = scale_v(v3, [-s for s in sg_b[0]])
                v4 = apply_A(v3, kv1, kh0, 0)
                v5 = apply_B(v4, 0, kv1, 0)
                eb += dot_r(v5)
    eb = eb * arb_q(1, 4) / ((lam ** 3) * nrm)

    # Verify certified duality agreement ex_h == ex_v and ea == eb.
    require(bool(ex_h.overlaps(ex_v)), f"{label}: ex_h != ex_v")
    require(bool(ea.overlaps(eb)), f"{label}: ea != eb")
    return ex_h, ex_v, ea, eb


def part3_high_field(idx3, pop3, stars3, Bd3, Zd3):
    ctx.prec = 80
    sq2 = arb(2).sqrt()
    ln2 = arb(2).log()

    # 3a. Analytic tail [15, inf) via exact 4-vector L=4 ansatz and L=2 1-line Schur bound.
    G4, Vm4 = exact_4vec_L4_and_L2_norms()
    # At h >= 15, t = 1/(sqrt(2) h) <= t15 := 1/(15 sqrt(2)). Set beta = 5 t.
    t15 = arb(1) / (arb(15) * sq2)
    # Monotone upper bound on diff(t) = E_tr(4,4; h) - 4 E_{2,lb}(h):
    #   (-8 - 79/12 t - 1481/144 t^2) / (1 + 433/288 t^2) + 8
    #   = (-79/12 t + 251/144 t^2) since 8*433/288 - 1481/144 = (3464 - 2962)/288 = 251/144.
    c_num = 8 * Fraction(433, 288) - Fraction(1481, 144)
    require(c_num == Fraction(251, 144), "c_num mismatch")
    # Also (-79/12 t)/(1 + d2 t^2) = -79/12 t + (79/12)*d2 t^3 / (1 + d2 t^2) <= -79/12 t + (79/12)*d2 t^3.
    c_cub = Fraction(79, 12) * Fraction(433, 288)
    # L=2: 4 * (6t/(4-6t) + 2t/(6-6t) + (t/2)/(8-6t))
    #    = (6 + 4/3 + 1/4) t + 4 * t^2 * (36/(4*(4-6t)) + 12/(6*(6-6t)) + 3/(8*(8-6t)))
    require(Fraction(6) + Fraction(4, 3) + Fraction(1, 4) - Fraction(79, 12) == Fraction(1), "leading diff != t")
    diff_ub = (t15 + arb_q(c_num.numerator, c_num.denominator) * (t15 ** 2) +
               arb_q(c_cub.numerator, c_cub.denominator) * (t15 ** 3) +
               arb(4) * (t15 ** 2) * (arb(9) / (arb(4) - arb(6) * t15) +
                                      arb(2) / (arb(6) - arb(6) * t15) +
                                      arb_q(3, 8) / (arb(8) - arb(6) * t15)))
    # Verify t15 < 1/4 so 2m - 8t > 0 for all m >= 1.
    require(is_lt(t15, arb_q(1, 4)), "t15 >= 1/4")
    zb_ub = arb(1)
    for m in range(1, 9):
        zb_ub += arb(math.comb(8, m)) * (-arb(5) * (arb(2 * m) - arb(6) * t15)).exp()
    q15_lb = (-arb(10) * t15 * diff_ub).exp() / (zb_ub ** 8)
    K_tail = tfirst_steps_arb(q15_lb, q15_lb)
    require(K_tail is not None, "Analytic tail [15, inf) did not converge")
    # Uniform gap bound for all l >= 2 * 2^K_tail: log(2) / (2^{K_tail+1} * 5 * t) = (sqrt(2) log 2 / (5 * 2^{K_tail+1})) h.
    slope_tail = sq2 * ln2 / arb(5 * (1 << (K_tail + 1)))
    sys.stdout.write(
        f"[OK] Part 3a: Analytic tail [15, inf): Q_lb(2, 5t; 15) >= {fmt_lo(q15_lb, 6)}, "
        f"K={K_tail}, L0={2 << K_tail}, gap(l,h) >= {fmt_lo(slope_tail, 6)} * h.\n"
    )

    # Also verify the single-ratio recursion threshold (q = 93122/100000 converges) and contraction eta <= 1/64.
    require(tfirst_steps_arb(arb_q(93122, 100000), arb_q(93122, 100000), max_steps=30) is not None,
            "q=0.93122 failed")
    eta64 = Fraction(1, 64)
    require(2 * (1 - 7 * eta64) ** 2 > 1 and 49 * eta64 < 1, "eta<=1/64 contraction check failed")

    # 3b. Intermediate L = 2 region [8, 15] using exact 16x16 trivial sector + Z_2^2 kmax=2 sectors + 4-vec L=4.
    M2, V2, V2_f, G2, G2_f, p2 = build_trivial_sector_exact(2, 8)
    require(M2 == 16 and not G2, "L=2 trivial sector mismatch")
    sec2 = {key: build_mom_sector_exact(2, key[0], key[1], 2) for key in ((0, 0), (1, 0), (1, 1))}
    require(sum(1 for p in sec2[(0, 0)][8] if p < 2) == 3, "L=2 (0,0) k<2 count mismatch")
    require(sum(1 for p in sec2[(1, 0)][8] if p < 2) == 2, "L=2 (1,0) k<2 count mismatch")
    require(sum(1 for p in sec2[(1, 1)][8] if p < 2) == 2, "L=2 (1,1) k<2 count mismatch")
    # Verify L=2 exact trivial sector ground-state energy lower bounds at anchors (also used for L=3 mu_m).
    anchor_fracs = [(0, 1), (3, 5), (1, 1), (3, 2), (2, 1), (5, 2), (3, 1), (4, 1)]
    e2_anchors = []
    e2_anchor_map = {}
    for pn, qn in anchor_fracs:
        hq = Fraction(pn, qn)
        ha = arb_q(pn, qn)
        hf = pn / qn
        if pn == 0:
            e0_a = arb(-8)
        else:
            e0_a = certify_schur_eig_lb(8, ha, hf, M2, V2, V2_f, {}, {}, p2, 8, {}, 0,
                                        f"L2 anchor {pn}/{qn}", margin=1e-7)
        entry = (hq, ha, e0_a / arb(8))
        e2_anchors.append(entry)
        e2_anchor_map[(pn, qn)] = entry

    def make_single_anchor_mus(N_edges, h_q, ha, anchor_key, m_lo=1):
        hp_q, hpa, e2a = e2_anchor_map[anchor_key]
        require(hp_q <= h_q and is_le(hpa, ha), f"Anchor {anchor_key} > {h_q}")
        return {m: arb(N_edges) * e2a + sq2 * (ha - hpa) * arb(2 * m - N_edges) for m in range(m_lo, N_edges + 1)}

    def make_max_mus(N_edges, h_q, ha, m_lo=2):
        mus = {}
        for m in range(m_lo, N_edges + 1):
            best = None
            for hp_q, hpa, e2a in e2_anchors:
                if hp_q <= h_q:
                    require(is_le(hpa, ha), f"Anchor {hp_q} > {h_q} in arb")
                    val = arb(N_edges) * e2a + sq2 * (ha - hpa) * arb(2 * m - N_edges)
                    best = val if best is None else best.max(val)
            require(best is not None, f"No anchor <= {h_q}")
            mus[m] = best
        return mus

    # Convert G4, Vm4 to arb.
    G4_a = [arb_q(x.numerator, x.denominator) for x in G4]
    Vm4_a = [[arb_q(Vm4[i][j].numerator, Vm4[i][j].denominator) for j in range(4)] for i in range(4)]
    pops4 = [0, 2, 3, 4]

    def cert_Z2_ub(h_frac, b_a, tag):
        h_q = Fraction(*h_frac)
        ha = arb_q(*h_frac)
        hf = h_frac[0] / h_frac[1]
        E0_lb = certify_schur_eig_lb(8, ha, hf, M2, V2, V2_f, {}, {}, p2, 8, {}, 0, f"L2 E0 {tag}", margin=1e-7)
        # Single fixed anchor h' = 0 for Lemma 4.4(2) Schur bounds; pointwise max solely for Lemma 4.5.
        mus_0 = make_single_anchor_mus(8, h_q, ha, (0, 1))
        mus_max = make_max_mus(8, h_q, ha, m_lo=2)
        g00 = certify_schur_eig_lb(8, ha, hf, sec2[(0, 0)][0], sec2[(0, 0)][2], sec2[(0, 0)][4],
                                   sec2[(0, 0)][5], sec2[(0, 0)][7], sec2[(0, 0)][8], 2, mus_0, 1, f"L2 g00 {tag}")
        g10 = certify_schur_eig_lb(8, ha, hf, sec2[(1, 0)][0], sec2[(1, 0)][2], sec2[(1, 0)][4],
                                   sec2[(1, 0)][5], sec2[(1, 0)][7], sec2[(1, 0)][8], 2, mus_0, 0, f"L2 g10 {tag}")
        g11 = certify_schur_eig_lb(8, ha, hf, sec2[(1, 1)][0], sec2[(1, 1)][2], sec2[(1, 1)][4],
                                   sec2[(1, 1)][5], sec2[(1, 1)][7], sec2[(1, 1)][8], 2, mus_0, 0, f"L2 g11 {tag}")
        require(is_le(E0_lb, mus_max[2]) and is_le(g00, mus_max[2]) and is_le(g10, mus_max[2]) and is_le(g11, mus_max[2]),
                f"L2 {tag}: certified eigenvalue lb exceeded mu_2")
        # 1 state at E0, 2 at g00, 4 at g10 (from (1,0) and (0,1)), 2 at g11 (total 9 = 1 + 8).
        def eval_z(beta):
            t = (arb(1) + arb(2) * (-beta * (g00 - E0_lb)).exp() +
                 arb(4) * (-beta * (g10 - E0_lb)).exp() +
                 arb(2) * (-beta * (g11 - E0_lb)).exp())
            for m in range(2, 9):
                t += arb(math.comb(8, m)) * (-beta * (mus_max[m] - E0_lb)).exp()
            return t.upper()
        return E0_lb, eval_z(b_a), eval_z(arb(2) * b_a)

    l2_grid = [(8, 1), (9, 1), (10, 1), (23, 2), (13, 1), (15, 1)]
    l2_betas = [(1, 4), (9, 40), (1, 5), (7, 40), (4, 25)]
    for idx_i in range(len(l2_betas)):
        h1_f = l2_grid[idx_i][0] / l2_grid[idx_i][1]
        h2_f = l2_grid[idx_i + 1][0] / l2_grid[idx_i + 1][1]
        h1_a = arb_q(*l2_grid[idx_i])
        h2_a = arb_q(*l2_grid[idx_i + 1])
        b_a = arb_q(*l2_betas[idx_i])
        hm_a = (h1_a + h2_a) * arb_q(1, 2)
        tm_a = arb(1) / (sq2 * hm_a)
        cs = [arb(1), tm_a * arb_q(1, 4), tm_a * arb_q(1, 6), tm_a * arb_q(1, 8)]
        denom4 = sum(G4_a[i] * cs[i] * cs[i] for i in range(4))
        # Fixed-vector affine E_tr(4,4; h) = -A_c * sqrt(2) * h + B_c
        # where H_0 = sqrt(2) h (-32 + 2 N_flip), so A_c = sum (32 - 2 m) G_i c_i^2 / denom4, B_c = c^T Vm4 c / denom4.
        Ac = sum(arb(32 - 2 * pops4[i]) * G4_a[i] * cs[i] * cs[i] for i in range(4)) / denom4
        Bc = sum(cs[i] * Vm4_a[i][j] * cs[j] for i in range(4) for j in range(4)) / denom4
        qs_min = arb(1)
        qt_min = arb(1)
        for frac, ha, hf in ((l2_grid[idx_i], h1_a, h1_f), (l2_grid[idx_i + 1], h2_a, h2_f)):
            E0_lb, zb_rel, z2b_rel = cert_Z2_ub(frac, b_a, f"[{h1_f},{h2_f}]@{hf}")
            Etr = -Ac * sq2 * ha + Bc
            # qs = exp(-2 b Etr) / (exp(-8 b E0_lb) * z2b_rel^4) = exp(-2 b (Etr - 4 E0_lb)) / z2b_rel^4
            fac = (-arb(2) * b_a * (Etr - arb(4) * E0_lb)).exp()
            qs = fac / (z2b_rel ** 4)
            qt = fac / (zb_rel ** 8)
            qs_min = qs_min.min(qs)
            qt_min = qt_min.min(qt)
        K = tfirst_steps_arb(qs_min, qt_min)
        require(K is not None, f"L=2 interval [{h1_f}, {h2_f}] failed (qs={qs_min}, qt={qt_min})")
        gam = ln2 / (arb(1 << (K + 1)) * b_a)
        sys.stdout.write(
            f"[OK] Part 3b (L=2 [{l2_grid[idx_i][0]}/{l2_grid[idx_i][1]}, "
            f"{l2_grid[idx_i+1][0]}/{l2_grid[idx_i+1][1]}], b={l2_betas[idx_i][0]}/{l2_betas[idx_i][1]}): "
            f"qs>={fmt_lo(qs_min, 5)}, qt>={fmt_lo(qt_min, 5)}, K={K}, L0={2 << K}, gap>={fmt_lo(gam, 5)}\n"
        )

    # 3c. Main L = 3 region [7/2, 8] using exact kmax=6 (293x293) trivial sector + kmax=2 Z_3^2 sectors + inf x 6 3half.
    M3, V3, V3_f, G3, G3_f, p3 = build_trivial_sector_exact(3, 6)
    require(M3 == 293, f"Expected M3=293, got {M3}")
    sec3 = {key: build_mom_sector_exact(3, key[0], key[1], 2) for key in ((0, 0), (1, 0), (1, 1))}
    require((sec3[(0, 0)][0], sec3[(1, 0)][0], sec3[(1, 1)][0]) == (20, 19, 19), "L=3 kmax=2 dims mismatch")
    require(sum(1 for p in sec3[(0, 0)][8] if p < 2) == 3, "L=3 (0,0) k<2 count mismatch")
    require(sum(1 for p in sec3[(1, 0)][8] if p < 2) == 2, "L=3 (1,0) k<2 count mismatch")
    require(sum(1 for p in sec3[(1, 1)][8] if p < 2) == 2, "L=3 (1,1) k<2 count mismatch")

    e3_cache = {}

    def cert_E3_gap(h_frac):
        if h_frac in e3_cache:
            return e3_cache[h_frac]
        h_q = Fraction(*h_frac)
        ha = arb_q(*h_frac)
        hf = h_frac[0] / h_frac[1]
        # Single fixed anchors for Lemma 4.4(2) (h' = 0 for kmax = 6, h' = 3/5 for kmax = 2);
        # pointwise max mus_max solely for Lemma 4.5.
        mus_0 = make_single_anchor_mus(18, h_q, ha, (0, 1))
        mus_35 = make_single_anchor_mus(18, h_q, ha, (3, 5))
        mus_max = make_max_mus(18, h_q, ha, m_lo=2)
        tag = f"{h_frac[0]}/{h_frac[1]}"
        E0_lb = certify_schur_eig_lb(18, ha, hf, M3, V3, V3_f, G3, G3_f, p3, 6, mus_0, 0, f"L3 E0 {tag}", margin=1e-7)
        g00 = certify_schur_eig_lb(18, ha, hf, sec3[(0, 0)][0], sec3[(0, 0)][2], sec3[(0, 0)][4],
                                   sec3[(0, 0)][5], sec3[(0, 0)][7], sec3[(0, 0)][8], 2, mus_35, 1, f"L3 g00 {tag}")
        g10 = certify_schur_eig_lb(18, ha, hf, sec3[(1, 0)][0], sec3[(1, 0)][2], sec3[(1, 0)][4],
                                   sec3[(1, 0)][5], sec3[(1, 0)][7], sec3[(1, 0)][8], 2, mus_35, 0, f"L3 g10 {tag}",
                                   Vim=sec3[(1, 0)][3], Gim=sec3[(1, 0)][6])
        g11 = certify_schur_eig_lb(18, ha, hf, sec3[(1, 1)][0], sec3[(1, 1)][2], sec3[(1, 1)][4],
                                   sec3[(1, 1)][5], sec3[(1, 1)][7], sec3[(1, 1)][8], 2, mus_35, 0, f"L3 g11 {tag}",
                                   Vim=sec3[(1, 1)][3], Gim=sec3[(1, 1)][6])
        require(is_le(E0_lb, mus_max[2]) and is_le(g00, mus_max[2]) and is_le(g10, mus_max[2]) and is_le(g11, mus_max[2]),
                f"L3 {tag}: certified eigenvalue lb exceeded mu_2")
        e3_cache[h_frac] = (E0_lb, g00, g10, g11, mus_max)
        return e3_cache[h_frac]

    def rel_Z3_ub(data, beta):
        E0_lb, g00, g10, g11, mus = data
        t = (arb(1) + arb(2) * (-beta * (g00 - E0_lb)).exp() +
             arb(8) * (-beta * (g10 - E0_lb)).exp() +
             arb(8) * (-beta * (g11 - E0_lb)).exp())
        for m in range(2, 19):
            t += arb(math.comb(18, m)) * (-beta * (mus[m] - E0_lb)).exp()
        return t.upper()

    orbs6 = setup_d6_orbs()
    require(len(orbs6[0]) == 414, f"Expected 414 D_6 orbits, got {len(orbs6[0])}")
    l3_grid = [
        (7, 2), (71, 20), (18, 5), (37, 10), (39, 10),
        (41, 10), (22, 5), (24, 5), (53, 10), (6, 1), (7, 1), (8, 1),
    ]
    l3_betas = [
        (17, 20), (21, 25), (33, 40), (4, 5), (3, 4),
        (7, 10), (16, 25), (29, 50), (13, 25), (9, 20), (19, 50),
    ]
    for idx_i in range(len(l3_betas)):
        f1 = l3_grid[idx_i]
        f2 = l3_grid[idx_i + 1]
        h1_a, h2_a = arb_q(*f1), arb_q(*f2)
        h1_f, h2_f = f1[0] / f1[1], f2[0] / f2[1]
        hm_f = 0.5 * (h1_f + h2_f)
        b_a = arb_q(*l3_betas[idx_i])
        cut = 3e-5 if hm_f < 4.5 else 1e-4
        tA_i, tB_i = propose_3half_templates(hm_f, idx3, pop3, stars3, Bd3, Zd3, cut=cut)
        ex_h, ex_v, ea, eb = certify_inf_3half_L6(tA_i, tB_i, orbs6, f"[{f1[0]}/{f1[1]},{f2[0]}/{f2[1]}]")
        # Affine upper bound on e_{6,6}(h): -(ea + eb)/2 - (sqrt(2)/2) h (ex_h + ex_v).
        # E_tr(6, 6; h) = 72 * e_tr(h).
        qs_min = arb(1)
        qt_min = arb(1)
        for frac, ha in ((f1, h1_a), (f2, h2_a)):
            dat = cert_E3_gap(frac)
            E0_lb = dat[0]
            etr_66 = -arb(36) * (ea + eb) - arb(36) * sq2 * ha * (ex_h + ex_v)
            zb_rel = rel_Z3_ub(dat, b_a)
            z2b_rel = rel_Z3_ub(dat, arb(2) * b_a)
            fac = (-arb(2) * b_a * (etr_66 - arb(4) * E0_lb)).exp()
            qs = fac / (z2b_rel ** 4)
            qt = fac / (zb_rel ** 8)
            qs_min = qs_min.min(qs)
            qt_min = qt_min.min(qt)
        K = tfirst_steps_arb(qs_min, qt_min)
        require(K is not None, f"L=3 interval [{h1_f}, {h2_f}] failed (qs={qs_min}, qt={qt_min})")
        gam = ln2 / (arb(1 << (K + 1)) * b_a)
        sys.stdout.write(
            f"[OK] Part 3c (L=3 [{f1[0]}/{f1[1]}, {f2[0]}/{f2[1]}], b={l3_betas[idx_i][0]}/{l3_betas[idx_i][1]}, "
            f"|A|={len(tA_i)}): qs>={fmt_lo(qs_min, 5)}, qt>={fmt_lo(qt_min, 5)}, "
            f"K={K}, L0={3 << K}, gap>={fmt_lo(gam, 5)}\n"
        )


# =============================================================================
# Part 4: Certified small-field KAM lower bound h_lo = 5e-6 = 1/200000
# =============================================================================
def part4_small_field_kam():
    ctx.prec = 200
    e_c = arb(1).exp()

    # 4a. Check exact initial word split of X_e and Z_e on {v1, v2, p1, p2}.
    # For X_e: v1, v2 in {g, e}; p1, p2 in {+, -}.
    cnt_vp = cnt_vm = cnt_m = cnt_d = 0
    for v1 in ("g", "e"):
        for v2 in ("g", "e"):
            for p1 in ("+", "-"):
                for p2 in ("+", "-"):
                    lets = (v1, v2, p1, p2)
                    has_e = "e" in lets
                    has_p = "+" in lets
                    has_m = "-" in lets
                    if not has_e and not has_m and has_p:
                        cnt_vp += 1
                    elif not has_e and not has_p and has_m:
                        cnt_vm += 1
                    elif not has_e and not has_p and not has_m:
                        cnt_m += 1
                    else:
                        cnt_d += 1
    require((cnt_vp, cnt_vm, cnt_m, cnt_d) == (1, 1, 0, 14), "Initial word split count mismatch")

    def B_arb(d):
        x = (-d).exp()
        y = x ** 4
        return (x * (arb(1) - x ** 3) + y * ((arb(1) + y) ** 2) / ((arb(1) - y) ** 2)) / (arb(1) - x)

    # 4b. Sanity-check B(d) closed form vs direct sum + tail at d = 1/2 and d = 1.
    for d in (arb_q(1, 2), arb(1)):
        x = (-d).exp()
        s = arb(0)
        for r in range(1, 120):
            R = max(0, (r - 4) // 4)
            br = 2 * R * R + 2 * R + 1
            s += arb(br) * (x ** r)
        # Crude tail for r >= 120: br <= r^2, sum r^2 x^r <= x^120 * (120^2/(1-x) + 240/(1-x)^2 + 2/(1-x)^3)
        omx = arb(1) - x
        tail = (x ** 120) * (arb(14400) / omx + arb(240) / (omx ** 2) + arb(2) / (omx ** 3))
        diff = abs(B_arb(d) - s)
        require(is_le(diff, tail), "B(d) closed form mismatch")

    def K_ext_arb(d):
        return B_arb(d).max(arb(1) / (arb(2) * e_c * d))

    # 4c. Elementary polynomial upper bound B(d) <= 4 / d^3 for all d in (0, 1/2].
    # On (0, 1/2], e^{-d} <= 1/(1+d), so 1 - x >= d/(1+d) >= (2/3) d and 1 - x^4 >= 4d/(1+4d) >= (4/3) d.
    # Also x(1-x^3) <= 1 and y(1+y)^2 <= 4, so B(d) <= (1 + 4/((4/3)d)^2) / ((2/3)d)
    # = (3/2) d^{-1} + (27/8) d^{-3} <= ((3/2)*(1/4) + 27/8) d^{-3} = (15/4) d^{-3} < 4 d^{-3}.
    require(Fraction(3, 2) * Fraction(1, 4) + Fraction(27, 8) == Fraction(15, 4) < 4, "B(d) <= 4/d^3 check")
    for d in (arb_q(1, 1000), arb_q(1, 100), arb_q(1, 10), arb_q(1, 2)):
        require(is_lt(B_arb(d), arb(4) / (d ** 3)), "B(d) < 4/d^3 numeric check")

    # 4d. Exact KAM iteration for h_lo = 5e-6 = 1/200000 (|h_x| + |h_z| <= 1e-5).
    h_lo = arb_q(1, 200000)
    mu0 = arb_q(9, 10)
    mu_inf = arb_q(1, 2)
    q = arb_q(1, 2)
    d_base = (mu0 - mu_inf) * (arb(1) - q)  # = 1/5
    vp = arb(4) * h_lo * (arb(4) * mu0).exp()
    ds = arb(56) * h_lo * (arb(4) * mu0).exp()
    mm = arb(0)
    f_tot = arb(0)
    f_eff = arb(0)
    mu = mu0
    w_sum = arb(0)
    N0 = 12
    for n in range(N0):
        dn = d_base * (q ** n)
        rho = arb(2) * B_arb(mu)
        denom = arb(1) - rho * mm - arb(2) * (ds + f_eff)
        require(is_gt(denom, arb_q(1, 100)), f"KAM denom too small at n={n}")
        b = arb_q(1, 2) * vp / denom
        a = vp / denom
        r = arb(4) * a / dn
        require(is_lt(r, arb_q(9, 10)), f"KAM r >= 0.9 at n={n}")
        s1 = r / e_c + arb(2) * (r ** 2) / (e_c ** 2) + (r ** 3) / (arb(1) - r)
        s2 = arb(2) * (r ** 2) / (e_c ** 2) + (r ** 3) / (arb(1) - r)
        sh = arb(2) * vp * s1 + (mu.exp() + ds + f_tot + mm) * s2
        delta = arb_q(1, 2) * dn
        f_new = (arb(16) / (e_c * delta)) * mm * b + (arb(8) / (e_c * delta)) * f_tot * b
        f_tot_old = f_tot
        f_tot = f_tot + f_new
        f_eff = f_eff + K_ext_arb(delta) * f_new
        r2 = (arb(20) / ((e_c * dn) ** 2)) * mm * b
        lin_std = (arb(8) / (e_c * dn)) * (ds + f_tot_old) * b
        lin_m = (arb(4) / (e_c * dn)) * f_tot_old * b
        lin_err = (arb(4) / (e_c * dn)) * (ds + f_tot_old) * b
        # Total output norm bound w_n for words truncated into E^{(n+1)} (at scale >= mu_inf).
        w_n = lin_std + lin_m + lin_err + r2 + f_new + sh
        w_sum += w_n
        ds = ds + lin_std + r2 + sh
        mm = mm + lin_m + sh
        vp = sh
        mu = mu - dn
    require(bool(mu.overlaps(mu_inf + (mu0 - mu_inf) * (q ** N0))), "mu_N0 mismatch")

    # 4e. Verify analytic tail induction invariants for all n >= N0.
    slack = arb_q(1, 10**6)
    D_star = (ds + slack).upper()
    M_star = (mm + slack).upper()
    F_star = (f_tot + slack).upper()
    E_star = (f_eff + slack).upper()
    denom_min = arb(1) - arb(2) * B_arb(mu_inf) * M_star - arb(2) * (D_star + E_star)
    require(is_gt(denom_min, arb_q(1, 10)), f"Tail denom_min <= 0.1: {denom_min}")
    d_N0 = d_base * (q ** N0)
    v_N0 = vp.upper()
    # Inductively for k = N0 + t (t >= 0): v_k <= v_N0 * q^{5t}, ds <= D*, mm <= M*, f_tot <= F*, f_eff <= E*.
    r_max = arb(4) * v_N0 / (denom_min * d_N0)
    require(is_lt(r_max, arb_q(1, 2)), "Tail r_max >= 1/2")
    # For r in [0, 1/2]: s1(r) <= 2 r and s2(r) <= 2 r^2.
    require(is_le(arb(2) / (e_c ** 2) + arb(1), arb(2)), "s2 <= 2 r^2 check failed")
    require(is_le(arb(1) / e_c + arb(1), arb(2)), "s1 <= 2 r check failed")
    H_cap = mu0.exp() + D_star + F_star + M_star
    C_q = arb(16) * d_N0 / denom_min + arb(32) * H_cap / (denom_min ** 2)
    require(is_le(C_q * v_N0 / (d_N0 ** 2), q ** 5), "Tail q^5 contraction failed")
    require(is_le(d_N0, arb(1)), "d_N0 > 1")
    b0 = v_N0 / (arb(2) * denom_min)
    # With v_k <= v_N0 * q^{5t} and d_k = d_N0 * q^t:
    # f_new_k ~ q^{4t}, K_ext(delta_k) * f_new_k ~ q^t (using K_ext(d) <= 4/d^3 on (0, 1/2]),
    # r2_k ~ q^{3t}, lin_{std,m,err,k} ~ q^{4t}, sh_k ~ q^{8t}.
    C_f = (arb(32) * M_star + arb(16) * F_star) * b0 / (e_c * d_N0)
    sum_f = C_f / (arb(1) - q ** 4)
    sum_feff = (arb(32) / (d_N0 ** 3)) * C_f / (arb(1) - q)
    C_r2 = arb(20) * M_star * b0 / ((e_c * d_N0) ** 2)
    sum_r2 = C_r2 / (arb(1) - q ** 3)
    sum_lin_std = (arb(8) * (D_star + F_star) * b0 / (e_c * d_N0)) / (arb(1) - q ** 4)
    sum_lin_m = (arb(4) * F_star * b0 / (e_c * d_N0)) / (arb(1) - q ** 4)
    sum_lin_err = (arb(4) * (D_star + F_star) * b0 / (e_c * d_N0)) / (arb(1) - q ** 4)
    sum_sh = (C_q * (v_N0 / d_N0) ** 2) / (arb(1) - q ** 8)
    require(is_le(ds + sum_lin_std + sum_r2 + sum_sh, D_star), "D* cap failed")
    require(is_le(mm + sum_lin_m + sum_sh, M_star), "M* cap failed")
    require(is_le(f_tot + sum_f, F_star), "F* cap failed")
    require(is_le(f_eff + sum_feff, E_star), "E* cap failed")
    W_tot = w_sum + sum_lin_std + sum_lin_m + sum_lin_err + sum_r2 + sum_f + sum_sh
    C_rb = D_star + arb(2) * B_arb(mu_inf).sqrt() * F_star + arb(2) * B_arb(mu_inf) * M_star
    require(is_lt(C_rb, arb(1)), f"C_rb >= 1: {C_rb}")
    gap_lo = arb(2) * (arb(1) - C_rb)
    # Explicit L_0 >= 20 using the monotone bound d_* = floor(L/2) >= (L - 1)/2 (strictly decreasing for L >= 9).
    L0 = None
    for L in range(20, 200):
        delta_L = arb(2) * (W_tot + arb(1)) * arb(L * L) * (-mu_inf * arb(L - 1) * arb_q(1, 2)).exp()
        if is_le(arb(4) * delta_L, gap_lo):
            L0 = L
            break
    require(L0 is not None, "Could not find explicit L0 for KAM")
    sys.stdout.write(
        f"[OK] Part 4: KAM small-field h_lo = 1/200000 = 5e-6 (|hx|+|hz| <= 1e-5): "
        f"v_{N0}<={fmt_sci_pow10_hi(v_N0)}, D*<={fmt_hi(D_star, 4)}, M*<={fmt_hi(M_star, 6)}, "
        f"F*<={fmt_hi(F_star, 6)}, E*<={fmt_hi(E_star, 4)}, "
        f"C_rb<={fmt_hi(C_rb, 4)}, W_tot<={fmt_hi(W_tot, 6)}, gap>={fmt_lo(gap_lo, 4)} for all L>={L0}.\n"
    )


def main():
    idx3, pop3, stars3, _, Bd3, Zd3 = part1_normalization()
    part2_theorem1_checks()
    part3_high_field(idx3, pop3, stars3, Bd3, Zd3)
    part4_small_field_kam()
    sys.stdout.write("VERIFIED\n")


if __name__ == "__main__":
    main()
