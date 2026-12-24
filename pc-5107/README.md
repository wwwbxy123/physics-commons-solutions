# PC-5107: Coleman–De Luccia Decompactification of KKLT de Sitter Vacua

- **Problem:** PC-5107 (`PC-005107`) — https://openrsi.foundation/openrsi-physics/#commons/p/PC-5107
- **Claim:** Partial result
- **Verification type:** Expert (no checking program for this problem)

## Summary of Results

We study four-dimensional Einstein–scalar effective field theories (EFTs) for KKLT de Sitter (dS) vacua with a nonsupersymmetric uplift and infinite-volume runaway $V \to 0$ (reduced Planck units $M_{\mathrm{Pl}} = (8\pi G)^{-1/2} = 1$). The complete proof is in `proof.md`.

- **Topology and fake superpotentials (Lemma 2.2, Proposition 1):** For any strictly positive potential $V > 0$, every complete regular $O(4)$-symmetric Euclidean saddle has universal cover $S^4$ (excluding $\mathbb{R}^4$, $S^1 \times S^3$, and $\mathbb{R} \times S^3$). The AdS weak-fake-superpotential inequality $V \ge 2|\nabla P|_G^2 - 3 P^2$ of arXiv:2611.21722v1 holds globally for $P \equiv 0$ (and on $\{W \ne 0\}$ for $P = e^{K/2}|W|$ when $V_{\mathrm{up}} \ge 0$), cannot satisfy the real AdS normalization $P(\Phi_0)^2 = -V(\Phi_0)/3$ at a dS vacuum, and does not forbid Coleman–De Luccia (CdL) bounces.
- **Bochner–Riccati rigidity (Theorem 1):** Exact divergence identities with dynamical gravity for (a) a single scalar on any closed Riemannian 4-manifold (no $O(4)$ symmetry or monotonicity assumed) with a $C^1$ weight $\psi(\phi)$, and (b) any multi-field Riemannian target and $O(4)$-symmetric saddle on $S^4$ with a $C^1$ vector field $\Psi$. Setting $\psi \equiv 0$ recovers the Balek–Demetrian necessary condition; setting $\psi(\phi) = q/(2(\phi - \phi_{\min}))$ ($0 \le q \le 8/3$) closes the grey zone for KKLT.
- **Existence and Lorentzian continuation (Theorem 2):** (a) Rigorous shooting proof of a $C^\infty$ strictly monotonic $O(4)$-symmetric CdL bounce on $S^4$ for any smooth $V > 0$ dS-to-runaway potential (or totally geodesic invariant ray) with bounded runaway slope and $V''(\phi_{\mathrm{top}}) < -\frac{4}{3}V(\phi_{\mathrm{top}})$, including $C^\infty$ matching across the null cone (Lemma 2.3) and global open-FLRW decompactification $\phi_L(t) \to +\infty$. (b) Multi-field Ważewski–Brouwer existence in a tight transversely convex product valley $G = d\phi^2 + h_{ab}(y)\,dy^a dy^b$ (uniform in arbitrarily heavy transverse masses), with open-FLRW continuation $\phi_L(t) \to +\infty$ under either a global negative-slope bound or a no-scale Lyapunov condition $V = V_0(\phi) + e^{-\gamma\phi} U(\phi, y)$ with $0 \le \gamma \le \sqrt{6}$.
- **Single-modulus KKLT, full complex $T = \tau + i b$ (Theorem 3):** For $K = -3\ln(T + \bar T)$, $W = W_0 + A e^{-aT}$ ($|A| > |W_0| > 0$, $x_0 = a\tau_0 > 0$), and $V_{\mathrm{up}} = D/\tau^p$ with $p \in \{2, 3\}$:
  - Exact dS window $0 < D_{\min} < D_4 < D_{\max}$ for all $x_0 > 0$, with $D_{\max}/D_{\min} \sim x_0/(2p)$ and $(D_{\max} - D_4)/D_{\max} \sim (p x_0)^{-2}$ as $x_0 \to \infty$.
  - On $(D_{\min}, D_4)$: a $C^\infty$ monotonic CdL decompactification bounce exists on $S^4$ with $\tau(t) \to +\infty$.
  - On $[D_4, D_{\max})$, real slice ($b \equiv 0$): no nonconstant saddle exists on any closed 4-manifold or complete regular $O(4)$-symmetric 4-manifold, for all $x_0 > 0$ (sharp if-and-only-if).
  - Full complex field space $(0, \infty) \times \mathbb{R}$ (or periodic $b$): for every $x_0 > 0$ there is a nonempty window $[D_*(x_0, p), D_{\max})$ with no nonconstant complete regular $O(4)$-symmetric saddle; and $D_*(x_0, p) = D_4$ (sharp if-and-only-if) for all $x_0 \ge 30$ ($p = 2$) and all $x_0 \ge 35$ ($p = 3$).
- **Multi-modulus no-scale KKLT (Theorem 4):** (a) Exact volume inequality $\Delta_g \phi = \partial_\phi V - \sqrt{2/3}|\nabla b|_G^2 \le \partial_\phi V$ for any degree-$3/2$ homogeneous $\mathcal{V}(\tau)$ and an explicit pocket-and-shell non-existence criterion. (b) For the $n$-modulus factorizable KKLT family ($c_i > 0$, $\sum c_i = 3$, including $K3$-fibered $(1, 2)$ and STU $(1, 1, 1)$, $p \in \{2, 3\}$): existence of a $C^\infty$ monotonic CdL bounce from the strict $2n$-dimensional dS minimum on $(Z_{\min}, Z_4)$ for all $x_0 \ge 2$, and a nonempty window $[Z_*, Z_{\max})$ with no nonconstant complete regular $O(4)$-symmetric saddle in the stretched Kähler cone $\{a_i \tau_i \ge 5\} \times \mathbb{R}^n$ for all $x_0 \ge 20$.

## Scope and Why This Is a Partial Result

These theorems establish both existence and non-existence at the four-dimensional EFT level, showing that no unconditional CdL existence theorem covers the entire 4D KKLT EFT class without bounding the uplift away from $D_{\max}$. They do **not** exhibit a ten-dimensionally controlled Calabi–Yau orientifold with quantized fluxes, all $2(h^{1,1} + h^{2,1} + 1)$ moduli, $\alpha'/g_s$ corrections, and all Kähler-cone flop phases proved to lie in the obstructed window, nor do they prove existence for general many-modulus Calabi–Yau threefolds without an invariant-ray or stabilized-valley hypothesis. Also, the constant Hawking–Moss saddle and ten-dimensional decay channels (such as brane/flux annihilation or bubbles of nothing) are not excluded; the axion-excursion interval $[D_4, D_*)$ remains open for $0 < x_0 < 30$ ($p = 2$) and $0 < x_0 < 35$ ($p = 3$); and fluctuation negative-mode counts are not computed.

## Files

- `proof.md` — Complete, self-contained proof, certificate summary, KKLT benchmark table, and references.
- `verify.py` — Standalone offline verification script (Python standard library, `sympy`, and `python-flint`). Uses exact rational/symbolic algebra in SymPy and 128-bit rigorous ball arithmetic (`arb`) with zero user-level floating-point literals or `float()` calls, and a strict `require()` guard (no `assert` statements). (We do not claim SymPy never invokes floating-point routines internally; all positivity/root-count checks use `domain="QQ"` polynomial coefficients and `count_roots`, and every `arb.mid()` call is used solely to select a split or bisection point, never to drop an enclosure radius.)
- `check_output.txt` — Exact output of `verify.py` (our standalone verifier; PC-5107 has no official checking program).
- `log.md` — Timestamped work log covering prior-art searches, failed attempts, proofs, and verification runs.
- `issue_draft.md` — Draft submission issue for `OpenRSI-Foundation/physics-commons`.

## Reproduction

Requires Python 3.13 (tested with 3.13.18), `sympy` 1.14.0, and `python-flint` 0.9.0. From a directory containing `verify.py`, run offline (single-threaded; typically ~2 minutes, well under 1.5 GB RAM):

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 python3 -W error -I -B verify.py
```

To verify determinism under `-O` and distinct hash seeds (note `-I` ignores `PYTHONHASHSEED`):

```bash
python3 -W error -I -B -O verify.py
PYTHONHASHSEED=11 python3 -W error -B -s -P -O verify.py
PYTHONHASHSEED=22 python3 -W error -B -s -P -O verify.py
```

All four commands produce output byte-identical to `check_output.txt`.

## Sources Used

See Section 7 of `proof.md` for full bibliographic details and access levels (all eight sources opened directly; Crossref `filter=updates:` returned 0 updates for all cited DOIs on 2026-12-24):

- https://arxiv.org/abs/2611.21722
- https://arxiv.org/abs/hep-th/0301240
- https://arxiv.org/abs/hep-th/0308055
- https://arxiv.org/abs/gr-qc/0311040
- https://arxiv.org/abs/hep-th/0410142
- https://doi.org/10.1103/PhysRevD.111.086015
- https://arxiv.org/abs/2612.06295
- https://doi.org/10.1007/JHEP12(2021)154
