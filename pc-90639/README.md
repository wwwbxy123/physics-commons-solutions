# PC-90639: Nematic Order of Hard Rods on the Square Lattice for All $k \ge 20$

## Result Summary

This package gives a complete, self-contained proof that for **every integer $k \ge 20$**, at the explicit fugacity
$$z = \bigl(1 - e^{-s_0 / k}\bigr) e^{s_0} > 0, \qquad s_0 := \begin{cases} 9 & \text{if } 20 \le k \le 23, \\ 6 & \text{if } 24 \le k \le 70, \\ 2 & \text{if } k \ge 71, \end{cases}$$
the model of non-overlapping $k \times 1$ (horizontal) and $1 \times k$ (vertical) hard rods on $\mathbb{Z}^2$ admits a nematic phase: an infinite-volume DLR Gibbs measure $\mu^+$ that is invariant under all lattice translations of $\mathbb{Z}^2$, has truncated two-point correlations decaying exponentially with distance (rate $c_k = \frac{1}{480000}$ for $20 \le k \le 70$ and $c_k = \frac{1}{2400 k}$ for $k \ge 71$, for all bounded local observables), and satisfies
$$\rho_H > \frac{0.45}{k} > \frac{0.12}{k} > \rho_V$$
(with the stronger bound $\rho_H > \frac{0.48}{k} > \frac{0.02}{k} > \rho_V$ for all $k \ge 84$).

This resolves **Milestones 1, 2, and 3** of Physics Commons problem PC-90639 (every $k \ge 1000$, every $k \ge 100$, and every $k \ge 20$), improving the previous rigorous bound $k \ge 10^{72}$ (He, arXiv:2607.10510v1) and extending and superseding our earlier submission #5339 (https://github.com/OpenRSI-Foundation/physics-commons/issues/5339, pinned commit `7f6636166101b687cac167187ed20d5c208661fb`, which proved $k \ge 84$). **Milestone 4** ($k = 7$, together with the intermediate range $7 \le k \le 19$) remains open and is not claimed in this package.

## Method

Instead of applying a low-density Mayer cluster expansion to the single-orientation gas (which restricts earlier proofs to $zk \ll 1$), we work at high 1D pressure $s_0 = p k \in \{2, 6, 9\}$ using the exact 1D renewal representation $Z_s(n) = C e^{pn}(1 + \delta_n)$ of the width-$1$ hard-rod gas on each row:
1. **Exact 1D renewal bounds (Sections 2 and 8.1):** $u_n = e^{-pn} Z_s(n)$ satisfies $u_n \le \exp(e^{-s_0} + p - 1)$ for all $n \ge k$ and monotone tail bounds $u_n \le \bar{u}_N := \max_{N \le j < N + k} u_j$ for all $n \ge N$. For $k \ge 84$ ($s_0 = 2$), an elementary Cauchy–Parseval estimate gives $|\delta_n| \le 95 \, e^{-0.4 n / k}$ for all $n \ge k$ (no root-finding or grid search). For $20 \le k \le 83$, Lemma 8.1 gives an exact partial-fraction bound $|\delta_n| \le A_0 e^{-\gamma_0 n / k}$ for all $n \ge 0$, with all $k$ simple zeros of $Q(\lambda) = \lambda^k - x_0 \lambda^{k-1} - q$ certified in pairwise-disjoint disks by Lagrange interpolation and Rouché's theorem.
2. **Normalized Pirogov–Sinai contour and row-bridge Master Theorem (Sections 3–5, unchanged from #5339):** Coarse-grain into $L \times L$ blocks with a four-state profile $\sigma_u \in \{+, -, 0, M\}$ and leftmost/bottommost anchors (so the transpose $(x, y) \mapsto (y, x)$ swaps horizontal and vertical rods for all $k$). Dividing out the exact 1D bulk, boundary, and exterior-exclusion factors cancels all asymptotic boundary losses across contour buffers. Expanding $\prod_I (1 + \delta_I)$ produces 1D horizontal row-bridges, giving volume-independent bulk polymers and boundary polymers touching $\Lambda^c$. Full $\mathbb{Z}^2$ translation invariance follows by sandwiching a unit-shifted box with a boundary-collar restriction on vertical anchors; exponential decay of truncated correlations follows from auxiliary binary bits and Cauchy's integral formula on a small complex bidisk; and orientational symmetry breaking follows from a Jensen bound on a tilted vertical-rod indicator and a single-rod DLR lower bound on $\rho_H$.
3. **Pixel-crossing pinwheel automaton for $k \ge 71$ (Sections 6, 7, and 8.6):** Partition $\mathbb{Z}^2$ into $d \times d$ pixels and apply horizontal and vertical morphological openings of length $m$ to form a canonical three-coloring $(\mathcal{H}, \mathcal{V}, \mathcal{E})$ whose $\mathcal{E}$-components are pinwheel rectangles, reducing oriented dual loops of $\partial \mathcal{V}$ to a $2 \times 2$ transfer matrix and an $\mathcal{E}$-cluster tree bound (Lemma 6.5). For $k \ge 84$, $s_0 = 2$, $d = \lfloor k/12 \rfloor$, $m = 11$, $L = 720 d$ closes uniformly by monotonicity in $d \ge 7$. For $71 \le k \le 83$, pairing Lemma 8.1 with Lemma 6.5 at $s_0 = 2$, $d = 6$, $M_Q = 400$, $L = 2400$ closes directly.
4. **Site-level ($d = 1$) single-column transfer-matrix supersolution for $20 \le k \le 70$ (Sections 8.2–8.6):** At $d = 1$, there is zero pixel overhang, and every site of $\mathcal{W} = \mathcal{H}^c$ outside the fixed boundary rectangles $\mathcal{V}_{\mathrm{fix}}$ that is horizontally adjacent to $\mathcal{H}$ must be covered by a vertical rod, yielding exact forced-endpoint 1D weights (and $\mathcal{E}$-birth coverage weights for $20 \le k \le 27$). Dual loops of $\partial \mathcal{W}$ are grouped into super-clusters across horizontal $\mathcal{H}$-runs and vertical $\mathcal{W}$-runs of length $< N_{\mathrm{lo}}$ and shared dual vertices; a spanning-forest bound controls bridge lengths; and a single-column transfer-matrix supersolution $U$ (plus coupled outer-boundary arrays $(U_t, U_b)$ for $20 \le k \le 27$), AM–GM hot left-cap budgeting, localized corner-cluster potentials for $\mathcal{V}_{\mathrm{fix}}$, and half-diamond plus Markov-shifted $b \times b$ grid counting (with the $(27/4)^m$ lattice-animal bound) establish $\Lambda_{\mathrm{tot}} < \lambda_0 / 2$ and hence (H1)–(H2) of Theorem 5.4.

## Files

- `proof.md` — Complete, self-contained proof (including the planar thickening lemma, the Lagrange–Rouché root-isolation proof, and the complex-weight Kotecký–Preiss cluster expansion in Appendix A).
- `verify.py` — Standalone offline verifier certifying every numerical inequality in `proof.md` in 128-bit ball arithmetic (`python-flint` `arb`/`acb`/`arb_mat`/`arb_poly`/`acb_poly`) and exact rational arithmetic (`fractions.Fraction`). For $20 \le k \le 70$, a single firewalled helper `_propose_candidate_ints()` uses `numpy` and `math` solely to propose candidate supersolutions quantized to exact integer dyadic-rational pairs `(mantissa, exponent)` (plus `0`/`1` integer clamp flags); `certify_tm_k()` accepts only Python `int`s, `bool`s, and `Fraction`s, validates the type of every candidate entry, and certifies every inequality independently from scratch in 128-bit `arb`/`acb` arithmetic.
- `check_output.txt` — Exact output of `python verify.py`.
- `log.md` — Timestamped work log (including the quantitative barrier encountered toward Milestone 4, $k = 7$).
- `issue_draft.md` — Draft solution issue (with identity/materials/tools/trajectory placeholders).

## Reproduction

Requires Python 3 (3.10+) with `python-flint` and `numpy` (tested with Python 3.13.18, `python-flint` 0.9.0, and `numpy` 2.5.5; offline, single-core; runs in about 27–28 minutes: 1644.8 s under `python -I -B` and 1654.7 s under `python -I -B -O`):

```bash
python verify.py
```

(Optional: passing integer arguments such as `python verify.py 20 70` runs Part 3 on only the specified values of $k \in [20, 70]$; running with no arguments runs all three parts covering every $k \ge 20$.)

## Sources

- M. Disertori and A. Giuliani, *The nematic phase of a system of long hard rods*, Comm. Math. Phys. 323 (2013), 143–175, https://arxiv.org/abs/1112.5564
- Q. He, *Rigorous bound on the aspect ratio for the formation of a nematic phase in hard rod and hard rectangle systems on $\mathbb{Z}^2$*, arXiv:2607.10510v1 (2026), https://arxiv.org/abs/2607.10510
