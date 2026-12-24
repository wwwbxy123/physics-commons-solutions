# PC-12993: Counterexamples to Global Hyperbolicity and One- and Two-Centre Causality Classification

- **Problem:** PC-12993 (`PC-012993`) — `https://openrsi.foundation/openrsi-physics/#commons/p/PC-12993`
- **Claim:** `negative result`
- **Official checking program:** none (`verification: expert`)

## Summary of Results

Under the standing hypotheses **(H)** = **(H1)–(H6)** of PC-12993 — the asymptotically flat five-dimensional ungauged minimal supergravity Gibbons–Hawking (GH) ansatz with $N \ge 1$ distinct centres, $4\pi$-periodic circle fibre preserving the Killing spinor, $\sum_i h_i = 1$, $m_\infty = -\frac{3}{2}\sum_i k_i$, bubble equations at all centres, fixed-point and horizon-centre conditions (matching Katona–Lucietti, `arXiv:2206.11782v3`, Theorem 3, eqs. (140)–(146)), at least one horizon centre, smooth fibre identifications, and $Q = K^2 + HL > 0$ everywhere on $U_0 = \mathbb{R}^3 \setminus \{a_1, \dots, a_N\}$ (with no assumption that $D > 0$ globally) — the answer to both questions is **no**, even when positive ADM mass $M_{\mathrm{ADM}} > 0$ ($G_5 = 1$) is added:

1. **Global regularity and DOC (Propositions 2.2–2.3):** Under **(H)** alone (without assuming $D > 0$), the exterior $\mathcal{M}_{\mathrm{ext}} = \mathbb{R}_t \times \Sigma$ is simply connected, real-analytic, asymptotically flat ($\tau = 2$), admits a two-sided real-analytic horizon-collar extension $\mathcal{M}$ with complete $V = \partial_t$, solves the 5D Einstein–Maxwell–Chern–Simons equations, and carries a globally defined, nowhere-vanishing, real-analytic symplectic-Majorana Killing spinor pair with $\mathcal{L}_W \epsilon^A = 0$. Moreover, $\mathcal{M}_{\mathrm{ext}} \subseteq \mathcal{M}_{\mathrm{DOC}}(\widetilde{\mathcal{M}})$ in every smooth time-oriented extension $\widetilde{\mathcal{M}}$ containing $\mathcal{M}_{\mathrm{ext}}$, and $\mathcal{M}_{\mathrm{DOC}}(\mathcal{M}) = \mathcal{M}_{\mathrm{ext}}$.
2. **Two- and three-centre counterexamples (Theorem 1):** For every integer $p \ge 2$ ($q = p - 1$) and real $s \ge 8$, the two-horizon pair $(p, 0, sp, 0)$ at $(0,0,0)$ and $(-q, q, -sq, \frac{3}{2}(s+1)q)$ at $(0,0,1)$ obeys **(H)** and $M_{\mathrm{ADM}} = 3\pi(q^2 + s) > 0$, yet has $D < 0$ at $(r_1, r_2) = (p/q, 1)$ on $\{H = 0\}$ and on a nonempty open neighbourhood meeting $\{H > 0\}$ and $\{H < 0\}$. For $p = 2, s = 11$, $M_{\mathrm{ADM}} = 36\pi$, $D(0,0,2) = -129/4$ ($g^{tt} = 129/4$), and $D(3/4, 0, 1) = -10135684/50625$ ($H = 4/15 > 0$, $g^{tt} = 2566321/35775$). Splitting the $h_1 = 2$ centre into two $(1, 0, 11, 0)$ centres at any two distinct points of $S^2$ around $(-1, 1, -11, 18)$ yields collinear and non-collinear three-centre all-$S^3$ counterexamples with $M_{\mathrm{ADM}} = 36\pi$ (the non-collinear case has no Killing field outside $\mathrm{span}_{\mathbb{R}}(V, W)$ commuting with both $V$ and $W$). In every smooth time-oriented extension containing $\mathcal{M}_{\mathrm{ext}}$, the closed $\psi$-orbits over $\{D < 0\}$ are closed timelike curves (CTCs) inside the DOC.
3. **Single connected horizon counterexample (Theorem 2):** An explicit exact-rational eight-centre configuration ($N = 8$: one $L(4,1)$ horizon and seven smooth fixed points) obeys **(H)** and $\frac{7458}{100} < M_{\mathrm{ADM}}/(3\pi) < \frac{7459}{100}$, with $Q > 0$ proved globally on $U_0$ in three regions (Ptolemy's inequality, completing the square, and far-field bounds), and has $-\frac{11243}{100} < D(x_*) < -\frac{11242}{100}$ and $\frac{14333}{100} < g^{tt}(x_*) < \frac{14334}{100}$ at $x_* = (0, 0, 20008995999/4001000000)$ (where $H(x_*) > \frac{1}{20}$), giving CTCs in the DOC of every smooth time-oriented extension containing $\mathcal{M}_{\mathrm{ext}}$.
4. **Conditional Cauchy-surface criterion (Theorem 3):** For all $N \ge 1$, assuming **(H)** together with $D > |\hat\omega|^2$ on $U_0$, $t$ is a smooth global temporal function on $\mathcal{M}_{\mathrm{ext}}$ and every $\{t = t_0\}$ is a smooth spacelike Cauchy surface of $\mathcal{M}_{\mathrm{ext}}$ (hence of $\mathcal{M}_{\mathrm{DOC}}(\mathcal{M})$ in the two-sided horizon-collar extension $\mathcal{M}$, or in any extension whose DOC equals $\mathcal{M}_{\mathrm{ext}}$).
5. **Complete $N = 1, 2$ classification (Theorem 4 and Corollary 4.1):** Under **(H)**, all $N = 1$ (BMPV), $N = 2$ $(1, 0)$ (single black ring and BMPV plus black ring), and $N = 2$ $(2, -1)$ one-fixed-point ($L(2,1)$ black lens, with $q_2 > 5$) solutions satisfy $g^{-1}(dt, dt) < -1$ everywhere on $\mathcal{M}_{\mathrm{ext}}$ and are globally hyperbolic. For $N = 2$ two-horizon $(p, 1-p)$ ($p \ge 2$, $q = p - 1$, $a = |a_1 - a_2|$) with $\kappa = |k_1/h_1 - k_2/h_2|$, $u = \sqrt{Q_1}/p$, $v = \sqrt{Q_2}/q$, and $\kappa_* = \frac{1}{2}(-(u+v) + \sqrt{9u^2 - 6uv + 9v^2})$, $\{0\} \cup [\kappa_*, u+v]$ is excluded; Branch I ($0 < \kappa < \kappa_*$) always has $D < 0$ and CTCs in the DOC; Branch II ($\kappa > u + v$) satisfies $\kappa^2 > u^2 + v^2 + 3a$, automatic $Q > 0$ (from **(H1)–(H5)**), $M_{\mathrm{ADM}} > 0$, and $g^{-1}(dt, dt) < -1$ everywhere on $\mathcal{M}_{\mathrm{ext}}$.

**Scope limits:** In all counterexamples, $W = \partial_\psi$ ceases to be spacelike on $\{D < 0\}$ (so the global spacelikeness of $W$ in the preamble of Katona–Lucietti Assumption 2 fails; it is not part of **(H)** or eqs. (140)–(146)). For $N \ge 3$, whether **(H)** plus global $D > 0$, or **(H)** plus $h_i \ge 0$ for all $i$, ensures global hyperbolicity remains open; single-horizon counterexamples for $3 \le N \le 7$ or with $S^3$ or $S^1 \times S^2$ horizon, the horizon-free soliton sector ($I_H = \emptyset$), and maximal extensions into the deep interior $r_i \ll 0$ are likewise not addressed.

## Method

All proofs are elementary and exact: a denominator-free rewriting of $\beta_{ij}$, an explicit Hopf-coordinate polynomial identity for fixed-point analyticity of $\omega$, a two-chart null-frame construction ($U_\pm = \{Q^{3/2} \pm P > 0\}$) for the global Killing spinor, completing the square and Ptolemy's inequality in $\mathbb{R}^3$ for global $Q > 0$, and short exact algebraic identities for $D - |\hat\omega|^2 - Q > 0$ in all positive $N = 1, 2$ regimes.

## Package Contents

- `proof.md` — complete, self-contained proof, prior-art comparison table, and 21-entry bibliography.
- `verify.py` — standalone offline exact verifier (imports only `fractions`, `itertools`, `sys`, `flint` [`fmpq`, `fmpz_mpoly_ctx`], and `sympy`; no floating-point arithmetic, no file I/O, no randomness, no network access).
- `check_output.txt` — exact stdout of `verify.py` (2447 exact checks passed, including full exact rational values for the eight-centre witness).
- `log.md` — timestamped (UTC) research and verification log.
- `issue_draft.md` — draft Physics Commons solution issue (with placeholder fields and unchecked consent boxes).
- `README.md` — this file.

## Reproduction

Tested with Python 3.13.18, SymPy 1.14.0, and python-flint 0.9.0 (single-threaded, ~25–30 s):

```bash
env -i PATH=/usr/bin:/bin OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  python3 -W error -I -B verify.py
```

Compare the output against `check_output.txt` (it is byte-identical across `-W error -I -B`, `-W error -I -B -O`, and `-W error -B -s -P -O` with `PYTHONHASHSEED=11` and `PYTHONHASHSEED=22`).

## Primary Sources

See the full 21-entry bibliography in `proof.md` (and `Sources used:` in `issue_draft.md`). Key sources: D. Katona and J. Lucietti, *Commun. Math. Phys.* 399 (2023) 1151–1201 (`arXiv:2206.11782v3`, DOI `10.1007/s00220-022-04576-7`); D. Katona, *Ann. Henri Poincaré* 25 (2024) 4713–4770 (`arXiv:2306.09933v2`, DOI `10.1007/s00023-024-01415-4`); V. Breunhölder and J. Lucietti, *Commun. Math. Phys.* 365 (2019) 471–513 (`arXiv:1712.07092v3`, DOI `10.1007/s00220-018-3215-8`); H. K. Kunduri and J. Lucietti, *Phys. Rev. Lett.* 113 (2014) 211101 (`arXiv:1408.6083v2`, DOI `10.1103/PhysRevLett.113.211101`); S. Tomizawa and T. Okuda, *Phys. Rev. D* 95 (2017) 064021 (`arXiv:1701.06402v1`, DOI `10.1103/PhysRevD.95.064021`).
