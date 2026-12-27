"""Untrusted factor proposer for HPS1 certificates (numpy-only, no scipy/flint required).

Reads an HPS1 certificate and streams candidate integer-scaled factor matrices
(U_1, U_2) = (U_-, U_+) for each block and each k in IBZ(M_fine, shifted_fine)
to stdout, to be piped into the standalone certified C++17 FE_UPWARD verifier
`verify_ps`. Nothing produced by this script is trusted by `verify_ps`.
"""
import math
import os
import stat
import struct
import sys
import numpy as np


def require(cond, msg):
    if not cond:
        raise RuntimeError(msg)


def d4_act(p, g):
    x, y = p
    if g >= 4:
        x = -x
    k = g & 3
    if k == 0:
        return (x, y)
    if k == 1:
        return (-y, x)
    if k == 2:
        return (-x, -y)
    return (y, -x)


def _file_size_if_regular(f):
    try:
        st = os.fstat(f.fileno())
        if stat.S_ISREG(st.st_mode) and f.seekable():
            return st.st_size
    except OSError:
        pass
    return None


def read_exact(f, n, fsize=None):
    require(n >= 0, "negative read length in certificate")
    if n == 0:
        return b""
    if fsize is not None:
        require(n <= fsize - f.tell(), "unexpected EOF in certificate")
        b = f.read(n)
        require(len(b) == n, "unexpected EOF in certificate")
        return b
    if n <= (1 << 20):
        b = f.read(n)
        require(len(b) == n, "unexpected EOF in certificate")
        return b
    chunks = []
    rem = n
    while rem > 0:
        chunk = f.read(min(rem, 1 << 20))
        require(len(chunk) > 0, "unexpected EOF in certificate")
        chunks.append(chunk)
        rem -= len(chunk)
    return b"".join(chunks)


def skip_exact(f, n, fsize=None):
    require(n >= 0, "negative skip length in certificate")
    if n == 0:
        return
    if fsize is not None:
        require(n <= fsize - f.tell(), "unexpected EOF in certificate")
        f.seek(n, os.SEEK_CUR)
        return
    rem = n
    while rem > 0:
        chunk = f.read(min(rem, 1 << 20))
        require(len(chunk) > 0, "unexpected EOF in certificate")
        rem -= len(chunk)


def build_ibz_any(M, shifted):
    """Return list of (h1, h2) with k = pi * h / M = 2*pi * h / (2*M), h in [0, M]."""
    hs = range(1 if shifted else 0, M + 1, 2)
    out = []
    for h1 in hs:
        for h2 in hs:
            if h2 > h1:
                break
            out.append((h1, h2))
    return out


def quantize_pair(U1, U2):
    """Quantize (U1, U2) with a shared exponent so verify_ps forms P_1 +- P_2
    in exact __int128, with |u| <= 2^51 < 2^52 - 2^26."""
    mx = 0.0
    for U in (U1, U2):
        if U.size:
            m = float(np.max(np.abs(U)))
            if not math.isfinite(m):
                raise RuntimeError("non-finite factor in proposer")
            if m > mx:
                mx = m
    if mx == 0.0:
        return 0, np.zeros(U1.shape, dtype="<i8"), np.zeros(U2.shape, dtype="<i8")
    _, e = math.frexp(mx)
    exp = max(-400, min(100, e - 51))
    lim = 1 << 51
    outs = []
    for U in (U1, U2):
        if U.size == 0:
            outs.append(np.zeros(U.shape, dtype="<i8"))
        else:
            scaled = np.clip(np.rint(np.ldexp(U, -exp)), -lim, lim)
            outs.append(np.ascontiguousarray(scaled, dtype="<i8"))
    return exp, outs[0], outs[1]


def main():
    shard = None
    perturb_arg = None
    if len(sys.argv) in (2, 3) and sys.argv[1] != "--shard":
        cert_path = sys.argv[1]
        if len(sys.argv) == 3:
            perturb_arg = sys.argv[2]
    elif len(sys.argv) in (6, 7) and sys.argv[1] == "--shard":
        cert_path = sys.argv[2]
        try:
            s_bi, s_k0, s_k1 = int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
        except ValueError:
            sys.stderr.write("invalid shard integer argument\n")
            return 2
        if s_bi < 0 or s_k0 < 0 or s_k1 <= s_k0:
            sys.stderr.write("invalid shard range\n")
            return 2
        shard = (s_bi, s_k0, s_k1)
        if len(sys.argv) == 7:
            perturb_arg = sys.argv[6]
    else:
        sys.stderr.write(
            "Usage: propose_ps.py <cert.hps1> [perturb_eps]\n"
            "       propose_ps.py --shard <cert.hps1> <bi> <k0> <k1> [perturb_eps]\n"
        )
        return 2
    perturb = 0.0
    if perturb_arg is not None:
        try:
            perturb = float(perturb_arg)
        except ValueError:
            sys.stderr.write("invalid perturb_eps argument\n")
            return 2
        if not math.isfinite(perturb) or perturb < 0.0:
            sys.stderr.write("invalid perturb_eps argument\n")
            return 2
    rng = np.random.default_rng(12345) if perturb > 0.0 else None
    out = sys.stdout.buffer
    with open(cert_path, "rb") as f:
        fsize = _file_size_if_regular(f)
        hdr = struct.unpack("<12q", read_exact(f, 96, fsize))
        magic, ver, mode = hdr[0], hdr[1], hdr[2]
        nb = hdr[11]
        require(magic == 0x48505331 and ver == 1 and mode in (1, 2), "bad HPS1 header")
        require(1 <= nb <= 16, "invalid n_blocks")
        if shard is not None:
            require(shard[0] < nb, "shard bi out of range")
        if mode == 1:
            (has_eup,) = struct.unpack("<q", read_exact(f, 8))
            require(has_eup == 0, "unsupported has_eup")
        else:
            R0, p_shift, L0_req, M_quad = struct.unpack("<4q", read_exact(f, 32))
            require(0 <= R0 <= 15 and 0 <= p_shift <= 50, "invalid R0/p_shift")
            side = 2 * R0 + 1
            skip_exact(f, side * side * 8, fsize)

        for _bi in range(nb):
            (kind, role, N, rho_D, M_fine, w, d_shift, sc_shift,
             nD, nA_hint, M_E, flags) = struct.unpack("<12q", read_exact(f, 96))
            require(kind in (0, 10) and role in (0, 1, 2), "invalid kind/role")
            require(1 <= N <= 4096 and 0 <= rho_D <= 32, "invalid N/rho_D")
            require(4 <= M_fine <= 1024 and 1 <= w <= M_fine, "invalid M_fine/w")
            require(M_E == 0 or (2 <= M_E <= 1024), "invalid M_E")
            require(0 <= d_shift <= 60 and 0 <= sc_shift <= 60, "invalid shift")
            require(0 <= nD <= 100000000 and 0 <= nA_hint <= 100000000, "invalid nD/nA_hint")
            require(0 <= flags <= 15, "invalid flags")
            e_fp32 = bool(flags & 1)
            sh_fine = bool(flags & 2)
            sh_E = bool(flags & 4)
            has_e2 = bool(flags & 8)
            if kind == 10:
                require(M_E == 0 and not e_fp32 and not sh_E and not has_e2,
                        "kind=10 forbids E_coarse/E_2")
            e_esz = 4 if e_fp32 else 8
            skip_exact(f, w * 8, fsize)
            skip_exact(f, N * 8, fsize)

            ops = []
            op_idx = {}
            def pkey(ts, sg):
                return tuple(sorted((y0, la, sg * cn) for cn, y0, la in ts))
            for i in range(N):
                (nt,) = struct.unpack("<i", read_exact(f, 4))
                require(1 <= nt <= 256, "invalid n_terms")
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

            perm = np.empty((N, 8), dtype=np.int32)
            sgn = np.empty((N, 8), dtype=np.int8)
            for i in range(N):
                for g in range(8):
                    gt = [(cn, d4_act(y0, g),
                           tuple(sorted((d4_act(s, g), d4_act(t, g)) for s, t in la)))
                          for cn, y0, la in ops[i]]
                    kp = pkey(gt, 1)
                    if kp in op_idx:
                        perm[i, g] = op_idx[kp]; sgn[i, g] = 1
                    else:
                        km = pkey(gt, -1)
                        require(km in op_idx, "not signed-D4-closed")
                        perm[i, g] = op_idx[km]; sgn[i, g] = -1

            fp, pa, pb, fm, pb_s = [], [], [], [], []
            for a in range(N):
                b = int(perm[a, 2]); sa = int(sgn[a, 2])
                if b == a:
                    (fp if sa > 0 else fm).append(a)
                elif a < b:
                    pa.append(a); pb.append(b); pb_s.append(sa)
            nfp, np_, nfm = len(fp), len(pa), len(fm)
            ne = nfp + np_; no = np_ + nfm
            has_im = (ne > 0 and no > 0)
            order = np.array(fp + pa + pb + fm, dtype=np.int32)
            require(len(order) == N, "invalid inversion permutation")
            inv_order = np.empty(N, dtype=np.int32)
            inv_order[order] = np.arange(N, dtype=np.int32)
            bsgn = np.array([1]*nfp + [1]*np_ + pb_s + [1]*nfm, dtype=np.int8)
            bsgn_orig = bsgn[inv_order]

            skip_blk = (shard is not None and _bi != shard[0])
            d_dt = np.dtype([("a", "<i2"), ("b", "<i2"), ("rx", "<i2"), ("ry", "<i2"), ("v", "<i8")])
            if skip_blk:
                skip_exact(f, nD * 16, fsize)
                d_raw = None; d_val = None
            else:
                d_raw = np.frombuffer(read_exact(f, nD * 16, fsize), dtype=d_dt)
                d_val = np.ldexp(d_raw["v"].astype(np.float64), -int(d_shift))

            if kind == 10:
                skip_exact(f, nD, fsize)  # D_u2
                (nA_u2,) = struct.unpack("<q", read_exact(f, 8, fsize))
                require(0 <= nA_u2 <= 100000000, "invalid nA_u2")
                skip_exact(f, nA_u2 * 8, fsize)

            (eps,) = struct.unpack("<d", read_exact(f, 8, fsize))
            a_dt = np.dtype([("a", "<i2"), ("b", "<i2"), ("rx", "<i2"), ("ry", "<i2"), ("v", "<f8")])
            if skip_blk:
                skip_exact(f, nA_hint * 16, fsize)
                a_raw = None; a_val = None
            else:
                a_raw = np.frombuffer(read_exact(f, nA_hint * 16, fsize), dtype=a_dt)
                a_val = a_raw["v"].astype(np.float64)

            if M_E > 0:
                for _ in build_ibz_any(int(M_E), sh_E):
                    (rk,) = struct.unpack("<i", read_exact(f, 4, fsize))
                    require(0 <= rk <= N, "invalid E rk")
                    if rk > 0:
                        skip_exact(f, N * rk * e_esz, fsize)

            M_E2 = 0
            e2_val = None
            if has_e2:
                (M_E2,) = struct.unpack("<q", read_exact(f, 8, fsize))
                require(2 <= M_E2 <= 1024 and M_E2 % 2 == 0, "invalid M_E2")
                if skip_blk:
                    skip_exact(f, nA_hint * 8, fsize)
                else:
                    e2_val = np.frombuffer(read_exact(f, nA_hint * 8, fsize), dtype="<f8").astype(np.float64)
                    require(bool(np.all(np.isfinite(e2_val))), "non-finite e2_orb")

            if skip_blk:
                continue
            ibz_f = build_ibz_any(int(M_fine), sh_fine)
            if shard is not None:
                require(shard[2] <= len(ibz_f), "shard k1 out of range")
                ibz_f = ibz_f[shard[1]:shard[2]]
                do_e2 = has_e2 and (shard[1] == 0)
            else:
                do_e2 = has_e2

            def expand_by_r(raw, vals):
                if len(raw) == 0:
                    return []
                a_all = raw["a"].astype(np.int32); b_all = raw["b"].astype(np.int32)
                rx_all = raw["rx"].astype(np.int32); ry_all = raw["ry"].astype(np.int32)
                require(bool(np.all((a_all >= 0) & (a_all < N) & (b_all >= 0) & (b_all < N)
                                    & (np.abs(rx_all) <= 63) & (np.abs(ry_all) <= 63))),
                        "orbit entry out of range")
                # Partition by D4-invariant shift orbit (min(|rx|,|ry|), max(|rx|,|ry|))
                # to bound peak temporary memory while keeping groups bit-identical.
                ax = np.abs(rx_all); ay = np.abs(ry_all)
                orb_id = np.minimum(ax, ay) * 64 + np.maximum(ax, ay)
                del ax, ay
                ord_o = np.argsort(orb_id, kind="stable")
                so = orb_id[ord_o]
                del orb_id
                _, o_starts = np.unique(so, return_index=True)
                o_ends = list(o_starts[1:]) + [len(so)]
                del so
                NN = N * N
                groups = []
                for os0, os1 in zip(o_starts, o_ends):
                    sel = ord_o[os0:os1]
                    a = a_all[sel]; b = b_all[sel]
                    rx = rx_all[sel]; ry = ry_all[sel]
                    vv = vals[sel]
                    keys, vs = [], []
                    for g in range(8):
                        ga = perm[a, g]; gb = perm[b, g]
                        gar = inv_order[ga].astype(np.int64); gbr = inv_order[gb].astype(np.int64)
                        sg = (sgn[a, g] * sgn[b, g] * bsgn_orig[ga] * bsgn_orig[gb]).astype(np.float64)
                        x = -rx if g >= 4 else rx; y = ry
                        gx, gy = [(x, y), (-y, x), (-x, -y), (y, -x)][g & 3]
                        sv = vv * sg
                        k1 = (((gx.astype(np.int64) + 64) * 128 + (gy.astype(np.int64) + 64)) * NN
                              + gar * N + gbr)
                        k2 = (((-gx.astype(np.int64) + 64) * 128 + (-gy.astype(np.int64) + 64)) * NN
                              + gbr * N + gar)
                        keys.extend([k1, k2]); vs.extend([sv, sv])
                    ak = np.concatenate(keys); del keys
                    av = np.concatenate(vs); del vs
                    uk, pos = np.unique(ak, return_index=True); del ak
                    uv = av[pos]; del av, pos
                    rc = uk // NN; ab = (uk % NN).astype(np.int32); del uk
                    urc, starts = np.unique(rc, return_index=True); del rc
                    ends = list(starts[1:]) + [len(ab)]
                    for code, s0, s1 in zip(urc, starts, ends):
                        groups.append((int(code // 128) - 64, int(code % 128) - 64,
                                       ab[s0:s1].copy(), uv[s0:s1].copy()))
                    del ab, uv
                groups.sort(key=lambda t: (t[0], t[1]))
                return groups

            A_grp = expand_by_r(a_raw, a_val)
            del a_val
            D_grp = expand_by_r(d_raw, d_val)
            del d_raw, d_val
            s2 = math.sqrt(0.5)

            def to_eo(M):
                if np_ == 0:
                    return M
                x = M[:, nfp:ne].copy(); y = M[:, ne:ne+np_].copy()
                M[:, nfp:ne] = s2 * (x + y); M[:, ne:ne+np_] = s2 * (x - y)
                x = M[nfp:ne, :].copy(); y = M[ne:ne+np_, :].copy()
                M[nfp:ne, :] = s2 * (x + y); M[ne:ne+np_, :] = s2 * (x - y)
                return M

            M2 = 2 * int(M_fine)
            ang = (2.0 * math.pi / M2) * np.arange(M2)
            ct = np.cos(ang); st = np.sin(ang)
            NN = N * N
            Re = np.empty(NN); Im = np.empty(NN)

            def eval_eo(grp, h1, h2, m2=M2, ct_=ct, st_=st):
                Re.fill(0.0)
                if has_im:
                    Im.fill(0.0)
                for rrx, rry, ab, uv in grp:
                    idx = (h1 * rrx + h2 * rry) % m2
                    cv = ct_[idx]
                    if cv != 0.0:
                        Re[ab] += cv * uv
                    if has_im:
                        sv = st_[idx]
                        if sv != 0.0:
                            Im[ab] += sv * uv
                Rm = to_eo(Re.reshape(N, N))
                if not has_im:
                    return 0.5 * (Rm + Rm.T)
                Im_m = to_eo(Im.reshape(N, N))
                M = Rm.copy()
                M[:ne, ne:] = -Im_m[:ne, ne:]
                M[ne:, :ne] = -Im_m[:ne, ne:].T
                return 0.5 * (M + M.T)

            if do_e2:
                E2_grp = expand_by_r(a_raw, e2_val)
                m2e = 2 * int(M_E2)
                ange = (2.0 * math.pi / m2e) * np.arange(m2e)
                cte = np.cos(ange); ste = np.sin(ange)
                empty_u = np.zeros((N, 0))
                for h1, h2 in build_ibz_any(int(M_E2), False):
                    Ek = eval_eo(E2_grp, h1, h2, m2e, cte, ste)
                    ee, Qe = np.linalg.eigh(Ek)
                    pos = ee > 0.0
                    Ue = Qe[:, pos] * np.sqrt(ee[pos])[None, :] if np.any(pos) else empty_u
                    if rng is not None and Ue.size:
                        Ue = Ue + perturb * rng.standard_normal(Ue.shape)
                    exp_e, uie, _ = quantize_pair(Ue, empty_u)
                    out.write(struct.pack("<2i", uie.shape[1], exp_e))
                    if uie.size:
                        out.write(uie.tobytes())
                del E2_grp, e2_val
            del a_raw

            def make_h1_eval(grp):
                """Separable h1-cached Fourier evaluator (exact BLAS dgemv when cache <= 256 MB)."""
                if not grp:
                    return lambda h1, h2: np.zeros((N, N))
                rys = sorted({rry for _, rry, _, _ in grp})
                nry = len(rys)
                if 2 * nry * NN * 8 > (256 << 20):
                    return lambda h1, h2: eval_eo(grp, h1, h2)
                ry_map = {ry: i for i, ry in enumerate(rys)}
                ry_arr = np.array(rys, dtype=np.int64)
                Rx = np.empty((nry, NN), dtype=np.float64)
                Ix = np.empty((nry, NN), dtype=np.float64)
                by_ry = [[] for _ in range(nry)]
                for rrx, rry, ab, uv in grp:
                    by_ry[ry_map[rry]].append((rrx, ab, uv))
                state = [-1]
                def _ev(h1, h2):
                    if h1 != state[0]:
                        Rx.fill(0.0); Ix.fill(0.0)
                        for iy, items in enumerate(by_ry):
                            rr = Rx[iy]; ii = Ix[iy]
                            for rrx, ab, uv in items:
                                idx = (h1 * rrx) % M2
                                cv = ct[idx]; sv = st[idx]
                                if cv != 0.0: rr[ab] += cv * uv
                                if sv != 0.0: ii[ab] += sv * uv
                        state[0] = h1
                    idx2 = (h2 * ry_arr) % M2
                    cy = ct[idx2]; sy = st[idx2]
                    Rm = to_eo((cy @ Rx - sy @ Ix).reshape(N, N))
                    if not has_im:
                        return 0.5 * (Rm + Rm.T)
                    Im_m = to_eo((cy @ Ix + sy @ Rx).reshape(N, N))
                    M = Rm
                    M[:ne, ne:] = -Im_m[:ne, ne:]
                    M[ne:, :ne] = -Im_m[:ne, ne:].T
                    return 0.5 * (M + M.T)
                return _ev

            eval_A = make_h1_eval(A_grp)
            eval_D = make_h1_eval(D_grp)
            for h1, h2 in ibz_f:
                Ak = eval_A(h1, h2)
                Dk = eval_D(h1, h2)
                if kind == 0:
                    # U1 U1^T - U2 U2^T = Dk, U1 U1^T + U2 U2^T = S_W(k)
                    As = Ak.copy()
                    As.flat[::N + 1] += eps
                    try:
                        L = np.linalg.cholesky(As)
                        Y = L.T @ Dk @ L
                        ey, Qy = np.linalg.eigh(0.5 * (Y + Y.T))
                        V = np.linalg.solve(L.T, Qy)
                    except np.linalg.LinAlgError:
                        ea, Qa = np.linalg.eigh(Ak)
                        sw = np.sqrt(np.maximum(ea, 0.0) + eps)
                        Y = (sw[:, None] * (Qa.T @ Dk @ Qa)) * sw[None, :]
                        ey, Qy = np.linalg.eigh(0.5 * (Y + Y.T))
                        V = (Qa / sw[None, :]) @ Qy
                    pos = ey > 0.0; neg = ey < 0.0
                    U1 = V[:, pos] * np.sqrt(ey[pos])[None, :] if np.any(pos) else np.zeros((N, 0))
                    U2 = V[:, neg] * np.sqrt(-ey[neg])[None, :] if np.any(neg) else np.zeros((N, 0))
                else:
                    # kind == 10: U1 U1^T + U2 U2^T = Dk (PSD), U1 U1^T - U2 U2^T = S^C(k)
                    ed, Qd = np.linalg.eigh(Dk)
                    pos = ed > 0.0
                    if not np.any(pos):
                        U1 = np.zeros((N, 0)); U2 = np.zeros((N, 0))
                    else:
                        L = Qd[:, pos] * np.sqrt(ed[pos])[None, :]
                        Mm = L.T @ Ak @ L
                        em, Qm = np.linalg.eigh(0.5 * (Mm + Mm.T))
                        if eps > 0.0:
                            y = -em / np.sqrt(em * em + eps * eps)
                        else:
                            y = np.where(em < 0.0, 1.0, -1.0)
                        y = np.clip(y, -1.0, 1.0)
                        V = L @ Qm
                        w1 = np.maximum(0.0, 0.5 * (1.0 + y))
                        w2 = np.maximum(0.0, 0.5 * (1.0 - y))
                        m1 = w1 > 0.0; m2 = w2 > 0.0
                        U1 = V[:, m1] * np.sqrt(w1[m1])[None, :] if np.any(m1) else np.zeros((N, 0))
                        U2 = V[:, m2] * np.sqrt(w2[m2])[None, :] if np.any(m2) else np.zeros((N, 0))
                if rng is not None:
                    if U1.size: U1 = U1 + perturb * rng.standard_normal(U1.shape)
                    if U2.size: U2 = U2 + perturb * rng.standard_normal(U2.shape)
                exp, ui1, ui2 = quantize_pair(U1, U2)
                for ui in (ui1, ui2):
                    out.write(struct.pack("<2i", ui.shape[1], exp))
                    if ui.size:
                        out.write(ui.tobytes())
    out.flush()
    return 0


if __name__ == "__main__":
    sys.exit(main())
