# PC-3685: New intrinsic-extremality classes and the planar gauge-theory question

- **Problem:** PC-3685 (`PC-003685`), https://openrsi.foundation/openrsi-physics/#commons/p/PC-3685
- **Claim:** `partial result`
- **Official checker:** none (`verification: expert`)

## Summary of results

We formalize uniform intrinsic extremality (UIE, Definition 2.3) for Gadde and Jain's [GJ] class $\mathcal{A}(m_\phi^2)$ of globally meromorphic, real-analytic, $s$-$t$ symmetric four-scalar amplitudes with infinitely many bounded-below simple real poles, polynomial residues strictly positive for $t > 4m_\phi^2$, and no constant zeros, and prove:

1. **Exact UIE pole-set classification and rigidity without EC (Proposition 1, Theorem A, Proposition 2(a)).** Without assuming enhanced crossing symmetry (EC) or any Regge bound, a subset $\mathcal{P} \subset \mathbb{R}$ is the pole set of a UIE amplitude in $\mathcal{A}(m_\phi^2)$ if and only if $\mathcal{P} = (a + b\mathbb{Z}_{\ge 0}) \setminus S$ with $b > 0$, $a \le 4m_\phi^2 + b$, and $S \subset (a, 4m_\phi^2] \cap (a + b\mathbb{Z}_{\ge 0})$ finite with every maximal contiguous block of even cardinality. For $m_1^2 \ge 4m_\phi^2$, poles are strictly equidistant. When sub-threshold poles are present, $M_{\text{gap}}$ ($m_\phi = 1$, poles $\{1, 4, 5, 6, \dots\}$) is both UIE and EC, showing [GJ, Lemma 4 and Theorem 3] implicitly exclude sub-threshold poles ($m_1^2 > 4m_\phi^2$ in [GJ, Proposition 3]; under UIE, $m_1^2 \ge 4m_\phi^2$ suffices for $S = \emptyset$). Under subexponential growth $\log^+|M(s,t)| = o(|s|)$ away from $\mathcal{P}$, UIE forces the exact linear Regge trajectory $j(t) = \alpha t + \beta$ and exponential softness in the physical $u$-channel fixed-angle regime. As a corollary, the Cheung–Remmen amplitude $-T_{\text{CR}}$ is not UIE for any real $r > -1$, $r \ne 0$ (Corollary 3.2).
2. **Classification of finite-sheeted UIE amplitudes (Theorem B, Lemma 4.3, Proposition 4.4).** Every UIE amplitude in $\mathcal{A}(m_\phi^2)$ whose moving-zero components are all finite-sheeted is equivalent (up to affine shift/rescaling and a symmetric nowhere-zero entire factor) to a finite Khuri sum ([HZ, Eq. (4.3)]). An explicit example $M_{\text{unit}}$ ($m_\phi = 0$, Regge $O(|s|^2)$ for $\operatorname{Re} t \le 0$, $t \ne 0$, Gegenbauer-positive on all massive poles $s = n \ge 1$ in $d \in \{4, 5, 6\}$) is shown to be an exact four-term Khuri sum.
3. **Transcendental, polynomial-free UIE family (Theorem C).** For $q = 10^{-14}$ and every sequence $c = (c_k)_{k \ge 0}$ with $c_0 = 1$, $b_k = c_{k+1}/c_k > 0$, $b_0 \le q$, and $b_{k+1}/b_k \le q^2$, the amplitude $M_c \in \mathcal{A}(m_\phi^2)$ is strictly NR, Regge-bounded ($O(|s|^{\operatorname{Re}(t) - 4m_\phi^2 - 1/2})$), square-free, and UIE with $(r_0, K_0, \gamma, C_0) = (3, 48, 1/2, 3)$, obeying $|f'(t)| \le 2 + \delta^{-1/2}$ outside $\delta$-disks around a countably infinite, closed discrete set of ordinary square-root branch points. Its zero locus contains no algebraic curve (every component is infinite-sheeted). The $M_c$ are pairwise inequivalent and inequivalent to all finite integer-shifted Veneziano sums, all $\pm T_{a_0, a_1, \lambda}$ ($\lambda \in \mathbb{C} \setminus [1, \infty)$), and all $\pm T_{\text{CR}}$ ($r \in \mathbb{C} \setminus \mathbb{Z}_{<0}$). (Explicitly, $M_c$ is a convergent infinite diagonal Khuri series and is not Gegenbauer-positive at $m_\phi = 0, n = 2$.) If the lower bound on $\mathcal{P}$ from [GJ, Definition 1(3)] is dropped, $M_{\cot}(s,t) = \pi(\cot(\pi s) + \cot(\pi t))$ is UIE with poles $\mathbb{Z}$ and lies outside all finite or locally uniformly convergent infinite Khuri series (Proposition 2(b)).
4. **Planar four-meson scattering (Theorem D, §7).** In $d = 2$, $\det(p_a \cdot p_b)_{1 \le a,b \le 3} = \frac{1}{4} stu = 0$ leaves no independent on-shell $(s,t)$ plane ($tu = 0$ for $s \ne 0$); spin-0 two-variable extensions in $\mathcal{A}(m_\phi^2)$ are ruled out by Proposition 1. In $d \ge 3$, five independent rigorous obstructions (O1)–(O5) conditionally rule out UIE from spin-parity alternation, exact unit spin-step, exact lattice spectrum / threshold gap, linear Regge trajectory, and fixed-angle $u$-channel exponential softness.

**What remains open:** UIE amplitudes in $\mathcal{A}(m_\phi^2)$ outside all convergent infinite Khuri series; simultaneous transcendental UIE and full Gegenbauer unitarity in $d \ge 4$ (including the UIE status of [HZ]'s $T_{a_0, a_1, \lambda}$); strictly non-uniform per-branch IE and accumulating-pole spectra; and proving any of (O1)–(O5) from first principles for continuum $d \ge 3$ confining large-$N$ gauge theory.

## Method

- Uniform bottleneck matching of zero multisets via two-segment path lifting avoiding the countable projection of the local ramification set $\Sigma$, combined with Rouché/IVT zero trapping, Montel–Liouville rigidity of a holomorphic regularized zero-counting sum $G(x, x_1; t)$, and Borel–Carathéodory on pole-avoiding circles.
- A four-corner sign-parity lemma around pole-grid rectangles (Antidiagonal Parity, Lemma 4.1) paired with elementary symmetric polynomials and a triangular Khuri-basis expansion.
- Super-exponential ratio-gap dominance ($q = 10^{-14}$), a two-zero discriminant lemma using a holomorphic square root of the nonvanishing cofactor, and an exhaustive three-regime Rouché covering of $\mathbb{C}^2$ (with a truncated holomorphic ratio $H = \sum_{j=0}^{j_1} f_j / f_k$ for large $|z|$).

## Files

- `proof.md` — complete statements, proofs, scope table, and references (self-contained using standard complex analysis, except that Proposition 4.4 cites published [AEHM] for $B_{n,j}^d \ge 0$ in $d \in \{4, 6\}$).
- `verify.py` — standalone offline verification script (exact `Fraction`, `sympy`, and 256-bit `python-flint` `arb`/`acb`; zero floating-point literals, zero `assert` statements).
- `check_output.txt` — exact output of `verify.py` (`ALL CHECKS PASSED (total require calls: 103457)`), verified byte-identical under `-W error -I -B` and `-W error -I -B -O`.
- `log.md` — UTC-timestamped research, prior-art, and verification log.
- `issue_draft.md` — draft Physics Commons solution issue (placeholders left for submission metadata and consent boxes unchecked).
- `README.md` — this file.

## Reproduction

Requires Python 3.10+ with `sympy` and `python-flint` (tested with Python 3.13.18, `sympy` 1.14.0, `python-flint` 0.9.0). No network access is used. From a directory containing `verify.py`:

```bash
python3 -W error -I -B verify.py
python3 -W error -I -B -O verify.py
```

Both commands should exit with status 0, produce empty stderr, and match `check_output.txt` byte-for-byte.

## Sources

- [GJ] A. Gadde and S. Jain, *JHEP* **05** (2026) 027, DOI `10.1007/JHEP05(2026)027`, https://arxiv.org/abs/2502.18033
- [HZ] K. Häring and A. Zhiboedov, *JHEP* **10** (2024) 075, DOI `10.1007/JHEP10(2024)075`, https://arxiv.org/abs/2311.13631
- [CKSZ] S. Caron-Huot, Z. Komargodski, A. Sever, and A. Zhiboedov, *JHEP* **10** (2017) 026, DOI `10.1007/JHEP10(2017)026`, https://arxiv.org/abs/1607.04253
- [AEHM] N. Arkani-Hamed, L. Eberhardt, Y.-t. Huang, and S. Mizera, *JHEP* **02** (2022) 197, DOI `10.1007/JHEP02(2022)197`, https://arxiv.org/abs/2201.11575
- [CR] C. Cheung and G. N. Remmen, *Phys. Rev. D* **108** (2023) 026011, DOI `10.1103/PhysRevD.108.026011`, https://arxiv.org/abs/2302.12263
- [PS] J. Polchinski and M. J. Strassler, *Phys. Rev. Lett.* **88** (2002) 031601, DOI `10.1103/PhysRevLett.88.031601`, https://arxiv.org/abs/hep-th/0109174
- [BF] S. J. Brodsky and G. R. Farrar, *Phys. Rev. Lett.* **31** (1973) 1153–1156, https://doi.org/10.1103/PhysRevLett.31.1153
- [tH] G. 't Hooft, *Nucl. Phys. B* **75** (1974) 461–470, https://doi.org/10.1016/0550-3213(74)90088-1
- [CCG] C. G. Callan, Jr., N. Coote, and D. J. Gross, *Phys. Rev. D* **13** (1976) 1649–1669, https://doi.org/10.1103/PhysRevD.13.1649
