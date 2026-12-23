# PC-10252: Superhyperbolic Orbits Are Nowhere Dense for Spatial $N = 4$

**Problem:** PC-10252 — Measure and Baire category of superhyperbolic Newtonian orbits  
**Problem page:** https://openrsi.foundation/openrsi-physics/#commons/p/PC-10252  
**Claim:** `partial result`

## Result

For the spatial Newtonian four-body problem ($N = 4$ in $\mathbb{R}^3$), every choice of positive masses $m_1, m_2, m_3, m_4 > 0$, and every gravitational constant $G > 0$, we prove (Theorem 1.1 in `proof.md`) that:

1. For every $N \ge 2$, the $\lim$ and $\limsup$ definitions of forward superhyperbolic orbits coincide ($S = S_{\limsup}$), and both $\mathcal{U} = \{x \in P : \limsup_{t \nearrow T^+(x)} D_x(t)/t = \infty\}$ and $S = \mathcal{U} \cap \Omega_+$ are $G_\delta$ subsets of the full phase space $P = ((\mathbb{R}^3)^N \setminus \Delta) \times (\mathbb{R}^3)^N$.
2. For $N = 4$, $\mathcal{U}$—and therefore $S$—is **nowhere dense**, and hence **meagre**, in $P$ and in $(\mathbb{R}^3)^4 \times (\mathbb{R}^3)^4$. Likewise, $\mathcal{U} \cap P_{0,\mathrm{vel}}$ is nowhere dense in the center-of-mass phase space $P_{0,\mathrm{vel}}$, and $S$ is nowhere dense in $\Omega_+ = \{T^+ = \infty\}$.
3. For $N = 4$, $\mathcal{U} \cup \operatorname{Sing}$ (hence $S \cup \operatorname{Sing}$, including all orbits hitting a finite-time collision regardless of any collision regularization) is meagre and of Lebesgue measure zero in $P$ and in $(\mathbb{R}^3)^4 \times (\mathbb{R}^3)^4$.
4. For $N = 4$, $\mathcal{U} = \operatorname{NAV} = S \sqcup \operatorname{NC}$, so $\operatorname{NAV}$ and the set $\operatorname{NC}$ of non-collision singularities are also nowhere dense in $P$, and $\operatorname{NAV} \cup \operatorname{Sing}$ is meagre and of Lebesgue measure zero in $P$.

**What remains open:** Together with the published Lebesgue-measure-zero theorem of Knauf (2018), this settles both questions of PC-10252 for spatial $N = 4$. Both the Lebesgue-measure-zero question and the meagreness question remain open for all $N \ge 5$ (and the planar $d = 2$ case is not addressed).

## Method

Working in the normalized center-of-mass momentum phase space $P_0$ ($G = 1$, $\sum_{i=1}^4 m_i = 1$), the proof combines four ingredients:

- **Graf convexity (Lemma 3.1):** Expresses $\mathcal{U}_0 = \bigcap_{k=1}^\infty W_k$ with open sets $W_M$ such that every globally surviving $y \in W_M$ satisfies $\liminf_{t \to \infty} D_y(t)/t \ge M$.
- **Openness of small-cluster separation (Lemma 4.1, Corollary 4.2):** Any globally surviving orbit with asymptotic velocity splitting into $k \ge 2$ clusters of size at most $2$ ($1+1+1+1$, $2+1+1$, or $2+2$) lies in $\operatorname{int}(P_0 \setminus \mathcal{U}_0)$.
- **Helicity obstruction (Theorem 5.1):** Any sufficiently fast $3+1$ orbit $y$ with relative asymptotic velocity $u$ and nonzero helicity $L(y) \cdot \hat u \ne 0$ lies in $\operatorname{int}(P_0 \setminus \mathcal{U}_0)$. Choosing a late time $T$ gives an open neighborhood of $y$ in which any orbit $z \in \mathcal{U}_0$ would undergo infinitely many messenger exchanges with separation speeds $u_k$ growing by at least $(1 + \nu/2)^k$ (where $\nu = \min_i m_i$), separation axis locked near $(-1)^k \hat u$, and internal angular momenta bounded by $O(u_k^{-1}) \to 0$, contradicting conservation of $L(z)$.
- **Nullness of zero-helicity fast $3+1$ orbits (Proposition 6.1):** Using a self-contained $O(t^{2/3})$ escape barrier (Lemma 4.4, Corollary 4.5), Liouville's theorem, and sheared Jacobi coordinates, the set $Y$ of fast $3+1$ orbits with $L(y) \cdot u(y) = 0$ is shown to have $18$-dimensional Lebesgue outer measure zero via an $O(T^{-1/3} (\ln T)^3)$ volume bound as $T \to \infty$.

Combining these with $\operatorname{Leb}_{24}(\operatorname{NAV}) = 0$ (Knauf 2018) and $\operatorname{Leb}_{24}(\operatorname{Coll}) = 0$ (Fleischer–Knauf 2019) shows that every nonempty open set in $P_0$ meets $\operatorname{int}(P_0 \setminus \mathcal{U}_0)$.

## Files

- `proof.md` — complete proof of Theorem 1.1 with explicit constants and references.
- `verify.py` — standalone offline exact verifier (`fractions.Fraction` and SymPy; no floating-point literals or float calls in `verify.py`, zero `assert` statements; 865 exact checks) checking all algebraic identities, Jacobi determinants, definite integrals, $\pi < 22/7$, and explicit rational and $\nu$-dependent inequalities in `proof.md`. (It does not formally verify the topological, ODE-bootstrap, or measure-theoretic reasoning or the two cited external theorems.)
- `check_output.txt` — exact stdout of `verify.py` (this problem has no official checking program).
- `log.md` — UTC work log recording prior-art checks, failed attempts, proof development, and verification runs.
- `issue_draft.md` — draft submission issue text (with placeholders to be filled before posting).

## Sources Used

All three sources were inspected via their arXiv TeX sources (publisher PDFs were not opened); cited numbering follows those arXiv versions. Crossref `filter=updates:` returned 0 updates for both journal DOIs on 2026-12-23. No unrefereed preprint is used as a mathematical input.

- A. Knauf, *Asymptotic velocity for four celestial bodies*, *Phil. Trans. R. Soc. A* 376 (2018), no. 2131, 20170426 (`arXiv:1811.08266v1`): https://doi.org/10.1098/rsta.2017.0426 and https://arxiv.org/abs/1811.08266
- S. Fleischer and A. Knauf, *Improbability of Collisions in $n$-Body Systems*, *Arch. Ration. Mech. Anal.* 234 (2019), no. 3, 1007–1039 (`arXiv:1802.08564v1`): https://doi.org/10.1007/s00205-019-01406-4 and https://arxiv.org/abs/1802.08564
- G. Huang and J. Xue, *Super-hyperbolic orbits and non-collision singularities in a four-body problem*, preprint (2023, `arXiv:2302.12410v1`; context only, Section 1.3, paragraph before Conjecture 3): https://arxiv.org/abs/2302.12410

## Reproduction

Requires Python 3 (tested with Python 3.13.18) and SymPy (tested with SymPy 1.14.0). Run from the directory containing `verify.py` (or a clean copy containing only `verify.py`):

```bash
python3 -W error -I -B verify.py
python3 -W error -I -B -O verify.py
PYTHONHASHSEED=11 python3 -W error -B -s -P -O verify.py
PYTHONHASHSEED=22 python3 -W error -B -s -P -O verify.py
```

All four invocations exit with status 0 and produce output byte-identical to `check_output.txt`.
