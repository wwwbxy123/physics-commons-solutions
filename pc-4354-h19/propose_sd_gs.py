"""Untrusted factor proposer for H19P certificates (numpy-only, no scipy/flint).

Reads an H19P certificate and streams candidate integer-scaled factor matrices
(U_+, U_-) with a shared power-of-two exponent for each eval record and each
k in IBZ(M_fine) to stdout, to be piped into verify_sd_gs.
Nothing produced by this script is trusted by verify_sd_gs.
"""
import math
import os
import struct
import sys
import numpy as np


def require(cond, msg):
    if not cond:
        raise RuntimeError(msg)


def d4_int(x, y, g):
    if g == 0: return (x, y)
    if g == 1: return (-x, y)
    if g == 2: return (x, -y)
    if g == 3: return (-x, -y)
    if g == 4: return (y, x)
    if g == 5: return (-y, x)
    if g == 6: return (y, -x)
    if g == 7: return (-y, -x)
    raise RuntimeError("bad D4 element")


def read_exact(f, n):
    require(n >= 0, "negative read length")
    if n == 0:
        return b""
    b = f.read(n)
    require(len(b) == n, "unexpected EOF in certificate")
    return b


def build_ibz_per(M, J, c1, c2, gs):
    qx = ((c1 * M) // J) % M if J > 1 else 0
    qy = ((c2 * M) // J) % M if J > 1 else 0
    cov = bytearray(M * M)
    out = []
    for j1 in range(M):
        for j2 in range(M):
            if cov[j1 * M + j2]:
                continue
            cnt = 0
            for g in gs:
                gx, gy = d4_int(j1, j2, g)
                for m in range(J):
                    ci = ((gx + m * qx) % M) * M + ((gy + m * qy) % M)
                    if not cov[ci]:
                        cov[ci] = 1
                        cnt += 1
            out.append((j1, j2, cnt))
    return out


def read_window_F1(f, w):
    v = np.frombuffer(read_exact(f, w * 8), dtype="<i8").astype(np.float64)
    f0 = float(np.dot(v, v))
    require(f0 > 0.0, "zero window")
    F1 = np.zeros(w + 1, dtype=np.float64)
    for r in range(w):
        F1[r] = float(np.dot(v[:w - r], v[r:])) / f0
    return F1


def to_eo_batch(M, nfp, nfm, np_):
    """In-place orthogonal involution R on (..., D, D) in [fix_p, pa, fix_m, pb]."""
    if np_ == 0:
        return M
    s2 = math.sqrt(0.5)
    p0 = nfp; p1 = nfp + np_ + nfm
    x = M[..., :, p0:p0 + np_].copy()
    y = M[..., :, p1:p1 + np_].copy()
    M[..., :, p0:p0 + np_] = (x + y) * s2
    M[..., :, p1:p1 + np_] = (x - y) * s2
    x = M[..., p0:p0 + np_, :].copy()
    y = M[..., p1:p1 + np_, :].copy()
    M[..., p0:p0 + np_, :] = (x + y) * s2
    M[..., p1:p1 + np_, :] = (x - y) * s2
    return M


def quantize_pair(Up, Um):
    """Shared-exponent quantization with |u| <= 2^49 (49-bit precision)."""
    mx = 0.0
    for U in (Up, Um):
        if U.size:
            m = float(np.max(np.abs(U)))
            require(math.isfinite(m), "non-finite factor")
            if m > mx:
                mx = m
    if mx == 0.0:
        return 0, np.zeros(Up.shape, dtype="<i8"), np.zeros(Um.shape, dtype="<i8")
    _, e = math.frexp(mx)
    exp = max(-400, min(100, e - 49))
    lim = 1 << 49
    outs = []
    for U in (Up, Um):
        if U.size == 0:
            outs.append(np.zeros(U.shape, dtype="<i8"))
        else:
            sc = np.clip(np.rint(np.ldexp(U, -exp)), -lim, lim)
            outs.append(np.ascontiguousarray(sc, dtype="<i8"))
    return exp, outs[0], outs[1]


def main():
    if len(sys.argv) != 2:
        sys.stderr.write("Usage: propose_sd_gs.py <cert.h19p>\n")
        return 2
    out = sys.stdout.buffer
    with open(sys.argv[1], "rb") as f:
        fsize = os.fstat(f.fileno()).st_size
        hdr = struct.unpack("<6q", read_exact(f, 48))
        require(hdr[0] == 0x48313950 and hdr[1] == 1, "bad H19P magic/version")
        jh = struct.unpack("<12i", read_exact(f, 48))
        J, c1, c2, gmask = jh[:4]
        psh = [x % J if J > 1 else 0 for x in jh[4:]]
        require(1 <= J <= 16 and ((gmask >> 3) & 1), "invalid J/gmask")
        gs = [g for g in range(8) if (gmask >> g) & 1]
        def chi(x, y): return 0 if J == 1 else (c1 * x + c2 * y) % J
        eps_g = [1] * 8
        if J > 1:
            for g in gs:
                e1 = d4_int(1, 0, g); e2 = d4_int(0, 1, g)
                if chi(*e1) == c1 % J and chi(*e2) == c2 % J: eps_g[g] = 1
                else: eps_g[g] = -1
        def g_phi(g, s): return 0 if J == 1 else (eps_g[g] * s + psh[g]) % J
        read_exact(f, 16 * J)  # obj_w

        N, nG = struct.unpack("<2i", read_exact(f, 8))
        require(N >= 1 and 0 <= nG <= N and N * J <= 2048, "invalid N/nG")
        D = N * J; DG = nG * J
        ops = []; op_idx = {}
        def pkey(ts, sg):
            return tuple(sorted((y0, la, sg * cn) for cn, y0, la in ts))
        for i in range(N):
            (nt,) = struct.unpack("<i", read_exact(f, 4))
            require(1 <= nt <= 256, "invalid nt")
            ts = []
            for _ in range(nt):
                cn, cs, yx, yy, nL = struct.unpack("<qibbi", read_exact(f, 18))
                require(0 <= cs <= 20 and 0 <= nL <= 4, "invalid cs/nL")
                la = []
                for _ in range(nL):
                    sx, sy, tx, ty = struct.unpack("<4b", read_exact(f, 4))
                    la.append(((sx, sy), (tx, ty)))
                ts.append((cn << (20 - cs), (yx, yy), tuple(sorted(la))))
            ops.append(ts)
            op_idx[pkey(ts, 1)] = i

        perm = np.full((N, 8), -1, dtype=np.int32)
        sgn = np.zeros((N, 8), dtype=np.int8)
        dperm = np.zeros((D, 8), dtype=np.int32)
        dsgn = np.zeros((D, 8), dtype=np.int8)
        for i in range(N):
            for g in gs:
                gt = [(cn, d4_int(y0[0], y0[1], g),
                       tuple(sorted((d4_int(s[0], s[1], g), d4_int(t[0], t[1], g)) for s, t in la)))
                      for cn, y0, la in ops[i]]
                kp = pkey(gt, 1); km = pkey(gt, -1)
                if kp in op_idx: perm[i, g] = op_idx[kp]; sgn[i, g] = 1
                elif km in op_idx: perm[i, g] = op_idx[km]; sgn[i, g] = -1
                else: raise RuntimeError("ops not G-closed")
                for s in range(J):
                    dperm[i * J + s, g] = perm[i, g] * J + g_phi(g, s)
                    dsgn[i * J + s, g] = sgn[i, g]

        L_H = []; r_L = 0
        for _b in range(nG):
            (nl,) = struct.unpack("<i", read_exact(f, 4))
            require(0 <= nl <= 4096, "invalid nl")
            lst = []
            for _ in range(nl):
                c, dx, dy, ln, ls = struct.unpack("<ibbqi", read_exact(f, 18))
                require(0 <= c < N and 0 <= ls <= 20 and abs(dx) <= 8 and abs(dy) <= 8, "invalid L term")
                lst.append((c, dx, dy, math.ldexp(float(ln), -ls)))
                r_L = max(r_L, abs(dx), abs(dy))
            L_H.append(lst)

        fp, fm, pa, pb, pb_s = [], [], [], [], []
        for i in range(D):
            j = int(dperm[i, 3]); sa = int(dsgn[i, 3])
            if i == j: (fp if sa > 0 else fm).append(i)
            elif i < j: pa.append(i); pb.append(j); pb_s.append(sa)
        nfp, nfm, np_ = len(fp), len(fm), len(pa)
        ne = nfp + np_; no = nfm + np_
        order = fp + pa + fm + pb
        inv_order = np.empty(D, dtype=np.int32)
        bsgn = np.ones(D, dtype=np.float64)
        for idx, x in enumerate(order): inv_order[x] = idx
        for x, sa in zip(pb, pb_s): bsgn[x] = float(sa)

        g_idx = [e for e in range(D) if order[e] < DG]
        neG = sum(1 for e in g_idx if e < ne)
        RG = np.zeros((DG, DG), dtype=np.float64)
        s2 = math.sqrt(0.5)
        for m, e in enumerate(g_idx):
            if e < nfp: RG[m, fp[e]] = 1.0
            elif e < ne:
                k = e - nfp; RG[m, pa[k]] = s2; RG[m, pb[k]] = s2 * pb_s[k]
            elif e < ne + nfm: RG[m, fm[e - ne]] = 1.0
            else:
                k = e - ne - nfm; RG[m, pa[k]] = s2; RG[m, pb[k]] = -s2 * pb_s[k]
        UG = np.empty((DG, DG), dtype=np.complex128)
        UG[:, :neG] = RG[:neG].T
        UG[:, neG:] = 1j * RG[neG:].T
        UGh = UG.conj().T

        n_Z, n_eval = struct.unpack("<2i", read_exact(f, 8))
        require(0 <= n_Z <= 128 and 1 <= n_eval <= 256, "invalid n_Z/n_eval")
        zrecs = []
        nsk = DG * (DG - 1) // 2
        iu_sk, ju_sk = np.triu_indices(DG, k=1)
        for _zi in range(n_Z):
            MZ, wZ = struct.unpack("<2i", read_exact(f, 8))
            require(2 <= MZ <= 1024 and 1 <= wZ <= 48, "invalid MZ/wZ")
            FZ = read_window_F1(f, wZ)
            ibzZ = build_ibz_per(MZ, J, c1, c2, gs)
            KZ = len(ibzZ)
            Zd_eo = np.zeros((KZ, DG, DG), dtype=np.float64)
            for ki in range(KZ):
                for _which in range(2):
                    (rk,) = struct.unpack("<i", read_exact(f, 4))
                    require(0 <= rk <= DG, "invalid Z rk")
                    V = np.frombuffer(read_exact(f, DG * rk * 8), dtype="<f8").reshape(DG, rk)
                    sk = np.frombuffer(read_exact(f, nsk * 8), dtype="<f8")
                    if rk > 0: Zd_eo[ki] += V @ V.T
                    if nsk > 0:
                        Zd_eo[ki, iu_sk, ju_sk] += sk
                        Zd_eo[ki, ju_sk, iu_sk] -= sk
            # zD = 0.5 * (zp + zh)
            wkZ = np.array([w for _, _, w in ibzZ], dtype=np.float64) / (MZ * MZ)
            k1Z = (2.0 * math.pi / MZ) * np.array([x[0] for x in ibzZ], dtype=np.float64)
            k2Z = (2.0 * math.pi / MZ) * np.array([x[1] for x in ibzZ], dtype=np.float64)
            Zc = ((UG @ Zd_eo) @ UGh) * wkZ[:, None, None]
            R = wZ - 1; S = 2 * R + 1; rs = np.arange(-R, R + 1)
            E = (np.exp(-1j * k1Z[:, None] * rs[None, :])[:, :, None] *
                 np.exp(-1j * k2Z[:, None] * rs[None, :])[:, None, :]).reshape(KZ, S * S)
            z0 = (E.real.T @ Zc.real.reshape(KZ, DG * DG) -
                  E.imag.T @ Zc.imag.reshape(KZ, DG * DG)).reshape(S, S, DG, DG)
            if J > 1:
                rxg, ryg = np.meshgrid(rs, rs, indexing="ij")
                cr = (c1 * rxg + c2 * ryg) % J
                si = np.arange(DG) % J
                z0 *= (cr[:, :, None, None] == ((si[None, :] - si[:, None]) % J)[None, None, :, :])
            zD = np.zeros_like(z0)
            for g in gs:
                pg = dperm[:DG, g]; sg = dsgn[:DG, g].astype(np.float64)
                ss = sg[:, None] * sg[None, :]
                for ix, rx in enumerate(rs):
                    for iy, ry in enumerate(rs):
                        gx, gy = d4_int(int(rx), int(ry), g)
                        zD[gx + R, gy + R][np.ix_(pg, pg)] += ss * z0[ix, iy]
            fz1 = FZ[np.abs(rs)]
            zD *= (fz1[:, None] * fz1[None, :])[:, :, None, None] / (2.0 * len(gs))
            zrecs.append((R, S, zD))

        d_dt = np.dtype([("sig", "<i2"), ("a", "<i2"), ("b", "<i2"), ("rx", "<i2"), ("ry", "<i2"), ("v", "<i8")])
        a_dt = np.dtype([("sig", "<i2"), ("a", "<i2"), ("b", "<i2"), ("rx", "<i2"), ("ry", "<i2"), ("v", "<f8")])

        def fill_r(ents, vals, rmap, nR):
            arr = np.zeros((nR, D, D), dtype=np.float64)
            if len(ents) == 0:
                return arr
            sig = ents["sig"].astype(np.int64)
            a = ents["a"].astype(np.int64); b = ents["b"].astype(np.int64)
            require(bool(np.all((sig >= 0) & (sig < J) & (a >= 0) & (a < N) & (b >= 0) & (b < N))),
                    "entry index out of range")
            rx = ents["rx"].astype(np.int64); ry = ents["ry"].astype(np.int64)
            for g in gs:
                ga = perm[a, g]; gb = perm[b, g]
                sg = (sgn[a, g] * sgn[b, g]).astype(np.float64)
                gmap = np.array([g_phi(g, s) for s in range(J)], dtype=np.int64)
                gsig = gmap[sig]
                gx, gy = d4_int(rx, ry, g)
                gtau = (gsig + c1 * gx + c2 * gy) % J if J > 1 else np.zeros_like(gsig)
                ii = ga * J + gsig; jj = gb * J + gtau
                ir = inv_order[ii]; jr = inv_order[jj]
                vv = vals * sg * bsgn[ii] * bsgn[jj]
                ri = np.array([rmap[(int(x), int(y))] for x, y in zip(gx, gy)], dtype=np.int64)
                nri = np.array([rmap[(int(-x), int(-y))] for x, y in zip(gx, gy)], dtype=np.int64)
                arr[ri, ir, jr] = vv
                arr[nri, jr, ir] = vv
            return arr

        for _ei in range(n_eval):
            zi1, zi2 = struct.unpack("<2i", read_exact(f, 8))
            require(-1 <= zi1 < n_Z and -1 <= zi2 < n_Z, "invalid Z index")
            rats = struct.unpack("<10q", read_exact(f, 80))
            require(rats[1] > 0 and rats[3] > 0, "non-positive mu denominator")
            mu1 = rats[0] / rats[1]; mu2 = rats[2] / rats[3]
            rho_D, MF, w, d_shift, sc_shift, nD, nA_hint, ME, flags = struct.unpack("<9q", read_exact(f, 72))
            require(1 <= w <= 1024 and 2 <= MF <= 1024 and 0 <= d_shift <= 60 and 0 <= sc_shift <= 60,
                    "invalid eval dims/shifts")
            require(0 <= nD <= 20000000 and 0 <= nA_hint <= 20000000 and 0 <= ME <= 1024,
                    "invalid nD/nA_hint/ME")
            need_b = int(w) * 8 + D * 8 + int(nD) * 18 + 8 + int(nA_hint) * 18
            require(need_b <= fsize - f.tell(), "eval payload exceeds remaining file size")
            F1 = read_window_F1(f, int(w))
            sc = np.ldexp(np.frombuffer(read_exact(f, D * 8), dtype="<i8").astype(np.float64), -int(sc_shift))
            require(bool(np.all(np.isfinite(sc) & (sc > 0.0))), "invalid scaling")
            de = np.frombuffer(read_exact(f, int(nD) * 18), dtype=d_dt)
            dv = np.ldexp(de["v"].astype(np.float64), -int(d_shift))
            (eps_w,) = struct.unpack("<d", read_exact(f, 8))
            if not (math.isfinite(eps_w) and eps_w > 0.0): eps_w = 1e-4
            ae = np.frombuffer(read_exact(f, int(nA_hint) * 18), dtype=a_dt)
            av = ae["v"].astype(np.float64)
            require(bool(np.all(np.isfinite(av))), "non-finite A hint")
            if ME > 0:
                esz = 4 if (flags & 1) else 8
                for _ in build_ibz_per(int(ME), J, c1, c2, gs):
                    (rk,) = struct.unpack("<i", read_exact(f, 4))
                    require(0 <= rk <= D and D * rk * esz <= fsize - f.tell(), "invalid E rk")
                    read_exact(f, D * rk * esz)

            rset = {(0, 0)}
            for ent in (ae, de):
                for rx, ry in set(zip(ent["rx"].tolist(), ent["ry"].tolist())):
                    for g in gs:
                        gx, gy = d4_int(rx, ry, g)
                        rset.add((gx, gy)); rset.add((-gx, -gy))
            rlist = sorted(rset); nR = len(rlist)
            rmap = {r: i for i, r in enumerate(rlist)}
            rx_a = np.array([r[0] for r in rlist], dtype=np.float64)
            ry_a = np.array([r[1] for r in rlist], dtype=np.float64)
            Ae = to_eo_batch(fill_r(ae, av, rmap, nR), nfp, nfm, np_)
            De = to_eo_batch(fill_r(de, dv, rmap, nR), nfp, nfm, np_)

            has_gs = (zi1 >= 0)
            if has_gs:
                rho_Z = zrecs[zi1][0] + r_L
                if zi2 >= 0: rho_Z = max(rho_Z, zrecs[zi2][0] + r_L)
                SZ = 2 * rho_Z + 1
                CD_raw = np.zeros((SZ, SZ, DG, D), dtype=np.float64)
                def add_zc(zi, mu_v, wt):
                    R, _S, zD = zrecs[zi]
                    sl0 = slice(rho_Z - R, rho_Z + R + 1)
                    CD_raw[sl0, sl0, :, :DG] += (mu_v * wt) * zD
                    for b in range(nG):
                        for c_, dx, dy, co in L_H[b]:
                            slx = slice(rho_Z - R + dx, rho_Z + R + 1 + dx)
                            sly = slice(rho_Z - R + dy, rho_Z + R + 1 + dy)
                            cd = chi(dx, dy)
                            for tau in range(J):
                                CD_raw[slx, sly, :, c_ * J + ((tau + cd) % J)] += (co * wt) * zD[:, :, :, b * J + tau]
                if zi2 < 0: add_zc(zi1, mu1, 1.0)
                else: add_zc(zi1, mu2, 0.5); add_zc(zi2, mu1, 0.5)
                rsz = np.arange(-rho_Z, rho_Z + 1)
                CD_sc = np.zeros_like(CD_raw)
                for g in gs:
                    pg = dperm[:DG, g]; pd = dperm[:, g]
                    ss = dsgn[:DG, g].astype(np.float64)[:, None] * dsgn[:, g].astype(np.float64)[None, :]
                    for ix, rx in enumerate(rsz):
                        for iy, ry in enumerate(rsz):
                            gx, gy = d4_int(int(rx), int(ry), g)
                            CD_sc[gx + rho_Z, gy + rho_Z][np.ix_(pg, pd)] += ss * CD_raw[ix, iy]
                f1z = F1[np.abs(rsz)]
                CD_sc /= (2.0 * len(gs)) * (f1z[:, None] * f1z[None, :])[:, :, None, None]
                CD_sc /= (sc[:DG][None, None, :, None] * sc[None, None, None, :])
                # Transform directly to eo (DG x D) via U_G^H @ CD_sc @ U
                Rfull = np.zeros((D, D), dtype=np.float64)
                for k, x in enumerate(fp): Rfull[k, x] = 1.0
                for k, (x, y, sa) in enumerate(zip(pa, pb, pb_s)):
                    Rfull[nfp + k, x] = s2; Rfull[nfp + k, y] = s2 * sa
                for k, x in enumerate(fm): Rfull[ne + k, x] = 1.0
                for k, (x, y, sa) in enumerate(zip(pa, pb, pb_s)):
                    Rfull[ne + nfm + k, x] = s2; Rfull[ne + nfm + k, y] = -s2 * sa
                Uf = np.empty((D, D), dtype=np.complex128)
                Uf[:, :ne] = Rfull[:ne].T; Uf[:, ne:] = 1j * Rfull[ne:].T
                CD_eo = ((UGh @ CD_sc) @ Uf).reshape(SZ, SZ * DG * D)
                rsz_f = rsz.astype(np.float64)
                gi_arr = np.array(g_idx, dtype=np.int64)
                cached_j1 = -1; CDx = None

            ibzF = build_ibz_per(int(MF), J, c1, c2, gs)
            Kf = len(ibzF); chunk = 64
            j1a = np.array([x[0] for x in ibzF], dtype=np.float64)
            j2a = np.array([x[1] for x in ibzF], dtype=np.float64)
            for s0 in range(0, Kf, chunk):
                s1 = min(Kf, s0 + chunk); kc = s1 - s0
                ph = (2.0 * math.pi / MF) * (j1a[s0:s1, None] * rx_a[None, :] + j2a[s0:s1, None] * ry_a[None, :])
                C = np.cos(ph); S = np.sin(ph)
                Ak = np.empty((kc, D, D)); Dk = np.empty((kc, D, D))
                if ne:
                    Ak[:, :ne, :ne] = (C @ Ae[:, :ne, :ne].reshape(nR, ne * ne)).reshape(kc, ne, ne)
                    Dk[:, :ne, :ne] = (C @ De[:, :ne, :ne].reshape(nR, ne * ne)).reshape(kc, ne, ne)
                if no:
                    Ak[:, ne:, ne:] = (C @ Ae[:, ne:, ne:].reshape(nR, no * no)).reshape(kc, no, no)
                    Dk[:, ne:, ne:] = (C @ De[:, ne:, ne:].reshape(nR, no * no)).reshape(kc, no, no)
                    if ne:
                        meo = (-S @ Ae[:, :ne, ne:].reshape(nR, ne * no)).reshape(kc, ne, no)
                        Ak[:, :ne, ne:] = meo; Ak[:, ne:, :ne] = meo.swapaxes(1, 2)
                        deo = (-S @ De[:, :ne, ne:].reshape(nR, ne * no)).reshape(kc, ne, no)
                        Dk[:, :ne, ne:] = deo; Dk[:, ne:, :ne] = deo.swapaxes(1, 2)
                for i in range(kc):
                    if has_gs:
                        jj1 = ibzF[s0 + i][0]; jj2 = ibzF[s0 + i][1]
                        if jj1 != cached_j1:
                            cached_j1 = jj1
                            ex = np.exp(1j * (2.0 * math.pi / MF) * jj1 * rsz_f)
                            CDx = (ex @ CD_eo).reshape(SZ, DG * D)
                        ey = np.exp(1j * (2.0 * math.pi / MF) * jj2 * rsz_f)
                        sr = (ey @ CDx).real.reshape(DG, D)
                        Dk[i][gi_arr, :] -= sr
                        Dk[i][:, gi_arr] -= sr.T
                    ea, Qa = np.linalg.eigh(0.5 * (Ak[i] + Ak[i].T))
                    ea_c = np.maximum(ea, 0.0) + eps_w
                    sw = np.sqrt(ea_c); isw = 1.0 / sw
                    Y = (sw[:, None] * (Qa.T @ Dk[i] @ Qa)) * sw[None, :]
                    ey_, Qy = np.linalg.eigh(0.5 * (Y + Y.T))
                    V = (Qa * isw[None, :]) @ Qy
                    pm = ey_ > 0.0; mm = ey_ < 0.0
                    Up = V[:, pm] * np.sqrt(ey_[pm])[None, :]
                    Um = V[:, mm] * np.sqrt(-ey_[mm])[None, :]
                    exp_s, up_i, um_i = quantize_pair(Up, Um)
                    out.write(struct.pack("<3i", Up.shape[1], Um.shape[1], exp_s))
                    if up_i.size: out.write(up_i.tobytes())
                    if um_i.size: out.write(um_i.tobytes())
    out.flush()
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except BrokenPipeError:
        sys.exit(1)
