# PC-4154: Hausdorff dimension of the thin gasket of CLE_kappa for kappa in (4, 8)

**Problem:** Physics Commons PC-4154 (PC-004154) — https://openrsi.foundation/openrsi-physics/#commons/p/PC-4154

**Claim:** `full solution` (whole problem; no catalog milestones; no official checking program; `verification: expert`)

## Result

We prove that for every $\kappa \in (4, 8)$, including the double-root parameter $\kappa_0 \in (16/3, 8)$ defined by $\tan(8\pi/\kappa_0) = 8\pi/\kappa_0$, the thin gasket $\mathcal{T} = D \setminus \bigcup_{\gamma \in \Gamma} \operatorname{int} H(\gamma)$ of a non-nested conformal loop ensemble $\mathrm{CLE}_\kappa$ in the open unit disk $D$ has Euclidean Hausdorff dimension
$$\dim_{\mathrm{H}}(\mathcal{T}) = 2 - \xi(\kappa) \qquad \text{almost surely,}$$
where $\xi(\kappa) \in (0, 1 - 2/\kappa)$ is the root of $u_\kappa(x)\sin(8\pi/\kappa) = \sin(8\pi u_\kappa(x)/\kappa)$ (with $u_\kappa(x) = \sqrt{(\kappa/4 - 1)^2 + \kappa x / 2}$) other than $1 - \kappa/8$, and $\xi(\kappa_0) = 1 - \kappa_0/8$ (Theorem 1.1 in `proof.md`). Replacing $D$ by $\overline{D}$ leaves the dimension unchanged because $\dim_{\mathrm{H}}(\partial D) = 1 < 5/4 < 1 + 2/\kappa < 2 - \xi(\kappa)$ (Remark 1.1).

Representative certified enclosures (from `verify.py` / `check_output.txt`):
- $\kappa_0 \in [5.593245277142, 5.593245277143]$, $\xi(\kappa_0) \in [0.300844340357, 0.300844340358]$, $2 - \xi(\kappa_0) \in [1.699155659642, 1.699155659643]$
- $\kappa = 6$: $\xi(6) \in [0.3566668367, 0.3566668368]$, $2 - \xi(6) \in [1.6433331632, 1.6433331633]$
- $\kappa = 16/3$: $\xi(16/3) \in [0.2678678166, 0.2678678167]$, $2 - \xi(16/3) \in [1.7321321833, 1.7321321834]$

## Method

1. **Exponent and killed-subordinator tail (Section 2):** Using the $\mathrm{SLE}_\kappa$ bubble-measure moment formula of Nolin–Qian–Sun–Zhuang [1, Theorem 1.4], we remove the $\Gamma(4(1-u)/\kappa)$ pole at $u = 1$ via $\Gamma(z) = \Gamma(z+1)/z$, prove uniqueness of $\xi(\kappa)$ and $\Lambda'(\xi), \Lambda''(\xi) \in (0, \infty)$ for all $\kappa \in (4, 8)$ including $\kappa_0$, and obtain the killed-subordinator moment bound and lower tail bound $\liminf_{b \to \infty} b^{-1}\log \mathbb{P}(S_{\tau^-} > b) \ge -\xi(\kappa)$ by exponential tilting and Chebyshev's inequality. This bypasses [1, Lemma 2.6] (whose proof states that a reciprocal Gamma prefactor is nonzero at $\lambda = -\xi(\kappa)$, which fails at $\kappa = \kappa_0$ where a simple zero cancels one factor of a double zero) and [1, Proposition 2.5].
2. **Jordan domains and exploration-tree boundary (Section 3):** Combining $\mathrm{SLE}$ duality [7], the chordal bubble decomposition [1, 8], and elementary planar-topology lemmas, we show that along a radial $\mathrm{SLE}_\kappa(\kappa-6)$ branch $\eta^z$, at every reset time $t$ ($\theta_t^z = 0$) strictly before the first single-excursion trapping time $T_{\mathrm{kill}}^z$, the complementary domain $U_t^z$ is a Jordan domain with $\partial U_t^z \cap D \subset \mathcal{T}$, and we connect $T_{\mathrm{kill}}$ to the bubble Poisson point process of [1, Description 2.1].
3. **Upper bound (Section 4):** Combining the killed-subordinator moment bound, [1, Lemma 2.7], the Koebe one-quarter theorem, and Möbius invariance of $\mathrm{CLE}_\kappa$ yields $\dim_{\mathrm{H}}(\mathcal{T}) \le 2 - \xi(\kappa)$ a.s. via dyadic-square coverings.
4. **Two-excursion closure and lower bound (Sections 5–6):** Adapting the multi-scale refinement of Miller–Sun–Wilson [4], we prove via self-contained Loewner tube and tube-and-hit lemmas (using Grönwall's inequality, a half-disk harmonic barrier, and Wolff's length-area inequality) that a two-excursion clockwise closure traps $0$ in a pocket of out-radius at most $7/32 < 1/4$ before $T_{\mathrm{kill}}$ with positive probability $p_0 > 0$. Stopping at the reset time $T_\beta = \inf\{t \ge \beta : \theta_t = 0\}$ avoids any uniform-in-angle estimate, since overshoot past $\beta$ only shrinks the out-radius. A Frostman energy estimate gives positive probability for a Borel-measurable rational-ball Hausdorff-content lower bound on $\mathcal{T} \cap [-1/2, 1/2]^2$, and infinitely many conditionally independent $\mathrm{CLE}_\kappa$ pockets to the right of a chordal $\mathrm{SLE}_\kappa(\kappa-6)$ branch upgrade the lower bound to probability $1$.

## Preprint-input disclosure

The proof relies on the defining **unrefereed preprint** [1] (arXiv:2309.05050v2): the upper bound (Theorem 4.1) uses [1, Theorem 1.4, Description 2.1, Lemma 2.7, and Lemma B.2] (where Lemma 2.7 in turn invokes the **unrefereed preprints** [2], arXiv:2302.13992v5, and [3], arXiv:2305.18266v2), and the lower bound (Theorem 6.5) uses [1, Theorem 1.4, Description 2.1, and Lemma B.2] (not Lemma 2.7 directly), together with the peer-reviewed published papers [4]–[8]. References [9]–[12] are background context only. All theorem and equation numbers were checked against the cited arXiv TeX or HTML versions; typeset journal PDFs were not separately opened.

## Files and reproduction

- `proof.md` — complete written proof of Theorem 1.1.
- `verify.py` — standalone offline script using only `fractions`, `sympy`, and `python-flint` (no floating-point literals, no `assert` statements; raises `RuntimeError` on failure).
- `check_output.txt` — exact stdout of `verify.py` (854 checks: 80 symbolic, 450 certified ball-arithmetic, 324 constants and planar geometry).
- `log.md` — UTC-timestamped research, prior-art, and verification log.
- `issue_draft.md` — draft Physics Commons submission issue (with placeholders for submission metadata).

To reproduce `check_output.txt` (requires Python 3.10+, `sympy`, and `python-flint`; tested with Python 3.13.18, `sympy` 1.14.0, `python-flint` 0.9.0):

```bash
python -I -B verify.py
python -I -B -O verify.py
```

**Scope of `verify.py`:** `verify.py` verifies the exact symbolic identities (Sections 2–6), certified 256-bit `arb` enclosures and 2-jet derivative signs of $\Lambda$ at $\kappa_0$ and across 12 rational values of $\kappa \in (4, 8)$, and all explicit numerical constants and planar geometric inclusions/disjointness bounds (including the 8-vertex polygon $\Omega_L$ in Lemma 5.2 and the 8-ray configuration and corridors in Proposition 5.3). It is *not* a formal proof assistant check of the probabilistic, topological, or measure-theoretic arguments in `proof.md`.

## Sources

- [1] P. Nolin, W. Qian, X. Sun, Z. Zhuang, *Backbone exponent for two-dimensional percolation*, unrefereed preprint, arXiv:2309.05050v2 (2024), https://arxiv.org/abs/2309.05050 — companion short letter (not used in proof; abstract/Crossref only): *Phys. Rev. Lett.* 134(11), 117101 (2025), DOI 10.1103/physrevlett.134.117101, https://arxiv.org/abs/2410.06419
- [2] D. Wu, *The SLE Bubble Measure via Conformal Welding of Quantum Surfaces*, unrefereed preprint, arXiv:2302.13992v5 (2026), https://arxiv.org/abs/2302.13992
- [3] M. Ang, G. Remy, X. Sun, T. Zhu, *Derivation of all structure constants for boundary Liouville CFT*, unrefereed preprint, arXiv:2305.18266v2 (2024), https://arxiv.org/abs/2305.18266
- [4] J. Miller, N. Sun, D. B. Wilson, *The Hausdorff dimension of the CLE gasket*, *Ann. Probab.* 42(4), 1644–1665 (2014), DOI 10.1214/12-AOP820, arXiv:1206.0725v2, https://arxiv.org/abs/1206.0725
- [5] S. Sheffield, *Exploration trees and conformal loop ensembles*, *Duke Math. J.* 147(1), 79–129 (2009), DOI 10.1215/00127094-2009-007, arXiv:math/0609167v2, https://arxiv.org/abs/math/0609167
- [6] S. Rohde, O. Schramm, *Basic properties of SLE*, *Ann. of Math.* 161(2), 883–924 (2005), DOI 10.4007/annals.2005.161.883, arXiv:math/0106036v4, https://arxiv.org/abs/math/0106036
- [7] J. Miller, S. Sheffield, *Imaginary geometry I: interacting SLEs*, *Probab. Theory Related Fields* 164(3–4), 553–705 (2016), DOI 10.1007/s00440-016-0698-0, arXiv:1201.1496v2, https://arxiv.org/abs/1201.1496
- [8] J. Miller, S. Sheffield, W. Werner, *CLE percolations*, *Forum Math. Pi* 5, e4 (2017), DOI 10.1017/fmp.2017.5, arXiv:1602.03884v4, https://arxiv.org/abs/1602.03884
- [9] E. Gwynne, N. Holden, J. Miller, *An almost sure KPZ relation for SLE and Brownian motion*, *Ann. Probab.* 48(2), 527–573 (2020), DOI 10.1214/19-AOP1385, arXiv:1512.01223v5, https://arxiv.org/abs/1512.01223
- [10] V. Ambrosio, J. Miller, Y. Yuan, *Tightness of approximations to metrics on non-simple conformal loop ensemble gaskets*, unrefereed preprint, arXiv:2507.15589v1 (2025), https://arxiv.org/abs/2507.15589
- [11] H. Liu, X. Sun, P. Yu, Z. Zhuang, *The bulk one-arm exponent for the CLE_{kappa'} percolations*, *Proc. London Math. Soc.* 133(1), e70176 (2026), DOI 10.1112/plms.70176, arXiv:2410.12724v2, https://arxiv.org/abs/2410.12724
- [12] J. Miller, W. Werner, *On the direct SLE-martingale approach to the integrability of Conformal Loop Ensembles*, unrefereed preprint, arXiv:2610.31648v1 (2026), https://arxiv.org/abs/2610.31648
