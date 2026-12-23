#!/usr/bin/env python3
"""Independent solution of the recursion of Lemmas 12-13 (PC-90643), without majorants and without the weights q, z.

The recursion for (F_1, g) is iterated from (p, 0) with plain sequences on a large window (z = q = 1, t and T up to a
cut-off).  Its limit is the least fixed point, so it has to lie below every supersolution, in particular below the two
certificates.  Uses the functions of simulation_test.py (written from the text of the lemmas).  Not part of the proof; needs numpy, scipy.
"""
import json
import sys
import numpy as np
import simulation_test as t9

t9.M = 70; t9.n = 2 * t9.M + 1
M = t9.M
cut = int(sys.argv[1]) if len(sys.argv) > 1 else 34
cert = json.load(open(sys.argv[2] if len(sys.argv) > 2 else "certificates.json"))


def sym(g):
    A = g.copy()
    A[:M] = g[:M:-1]
    A[M] = g[M + 1:].sum()
    return A


def step(p, F1, g):
    d = t9.derived(F1, sym(g), g[M + 1] / 2)
    f, out, *_ = t9.rhs(p, cut, d)
    out[:M + 1] = 0
    return f, out


for name, c in cert.items():
    p = c["p"][0] / c["p"][1]
    z = (c["q"][0] / c["q"][1]) ** 3
    D = 10 ** c["denom_pow10"]
    A1, a, r = c["A1_num"] / D, np.array(c["a_num"]) / D, c["r_num"] / D
    F1, g = p, np.zeros(t9.n)
    for it in range(400):
        f, h = step(p, F1, g)
        ch = max(abs(f - F1), np.abs(h - g).max())
        F1, g = f, h
        if it < 5 or it % 20 == 0:
            print(f"{name} iteration {it:3d}: F1 = {F1:.12f}   g(1)/z = {g[M + 1] / z:.6e}", flush=True)
        if ch < 1e-17:
            break
    w = np.array([g[M + m] * z ** (-m) for m in range(1, M + 1)])
    exc = np.maximum(w[:len(a)] - a, 0).sum() + w[len(a):].sum()
    print(f"{name}: least fixed point F1 = {F1:.12f}  (certificate {A1:.12f}),  weighted g(m), m = 1..8:")
    print("   ", " ".join(f"{v:.5e}" for v in w[:8]))
    print("   ", " ".join(f"{v:.5e}" for v in a[:8]), " (certificate)")
    print(f"    mass above the certificate window values: {exc:.3e} <= r* = {r:.3e}: {exc <= r};  F1 below: {F1 <= A1}")
