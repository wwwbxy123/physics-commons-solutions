# PC-4735: Absence of Poles at Infinity on Cuts of Full-Color Four-Dimensional $\mathcal{N}=4$ Super-Yang–Mills Amplitudes

- **Problem:** PC-4735 (PC-004735) — https://openrsi.foundation/openrsi-physics/#commons/p/PC-4735
- **Claim:** `full solution` (with exact scope qualifications in `proof.md` Section 1.3 and `issue_draft.md`)
- **Official checking program:** none (`verification: expert`)

## Summary of the result

We prove that in four-dimensional full-color $\mathcal{N}=4$ super-Yang–Mills theory, for every loop order $L \ge 1$, every multiplicity $n \ge 4$, every helicity sector $K \in \mathbb{Z}$ (all $\mathrm{N}^k\mathrm{MHV}$ sectors and all external $\mathcal{N}=4$ supermultiplet states; vanishing for $K \notin [2, n-2]$), and every finite-dimensional gauge Lie algebra $\mathfrak{g}$ admitting a nondegenerate $\mathrm{ad}$-invariant symmetric bilinear form, there exists a single dense Zariski-open subset $\mathcal{U}_{n, L} \subset \mathrm{Fl}(2, n-2; n)$ of massless external kinematics (open, dense, and of full Lebesgue measure in real Lorentzian $(1, 3)$ kinematics with at least two incoming and two outgoing legs, and in split $(2, 2)$ kinematics) such that:

1. **Theorem 1 (single Kasteleyn graph / on-shell diagram):** On every connected component of the kinematic fiber $F_\Gamma = \Phi^{-1}(\mathcal{K}_{\lambda, \tilde\lambda})$, every Grassmann component of the Kasteleyn form $\Omega_\Gamma$ admits a smooth projective compactification $\overline{F}_c$ with a reduced simple normal crossings boundary $D_P + D_\infty$ (no shared components) such that $\Omega_\Gamma \in H^0(\overline{F}_c, \Omega^r(D_P))$ and all edge momenta $\ell_e^{\alpha\dot\alpha}$ are regular on $\overline{F}_c \setminus D_\infty$.
2. **Theorem 2 (full-color generalized unitarity cuts):** For every connected cut multigraph $G$ with $b_1(G) = L$ and $n_v \ge 3$, every non-degenerate transverse component $X_0 \subset X_G$, and every iterated Poincaré residue thereof (including composite, Jacobian, soft, and collinear residues), every Grassmann and color component of $\Omega_{G, K}$ (and each locally color-ordered DDM summand individually) satisfies $\mathrm{ord}_E \ge -1$ on every prime divisor $E$ of every smooth birational model, blow-up, or generically finite algebraic parametrization, and $\mathrm{ord}_E \ge 0$ whenever any loop momentum component has $\mathrm{ord}_E < 0$. Part (b) extends this to transverse singular, forward-limit, and snail cuts whose $\mathrm{SL}(n_v)$-bridge-regulated supersum has a direction-independent limit (and proves $\mathrm{ord}_{\epsilon = 0} \ge 0$ automatically).
3. **Proposition 3 (minimal-admissible contraction):** Every admissible cut multigraph $G$ (connected, loopless, $2$-edge-connected, no tadpoles or massless external-leg bubbles) contracts along multiplicity-$1$ edges to a minimal admissible $G_0$ whose blocks fall into two explicit types (Type I and Type II), with $n_v \ge 4$ and a nonempty smooth irreducible rational transverse open locus $X_{G_0}^\circ$ on which all vertex Mandelstam invariants $P_A^2$ ($2 \le |A| \le n_v - 2$) are generically nonzero.
4. **Corollary 4 (one-parameter $(4L-1)$-cuts):** On the smooth projective model $\overline{C}$ of any $(4L-1)$-cut (rational, elliptic, or higher genus), the cut $1$-form is holomorphic at every point where any loop momentum diverges, and the sum of its finite-momentum residues vanishes. Section 8.1 also resolves the $\alpha_k \to \infty$ question for the four-loop six-point NMHV elliptic cut $\Omega_{24}$ (arXiv:1607.01781, p. 14).

## Method

The proof is purely analytical and algebraic (not computer-assisted). It expresses each bipartite on-shell diagram as an exact holomorphic Gelfand–Leray form via its Kasteleyn matrix $M(x)$, where the bosonic Jacobians $(\det M_0)^{-4}$ cancel the $\mathcal{N}=4$ Berezin determinant $(\det M_0)^{+4}$. Every free-edge momentum equals a coordinate-free pairing of $\xi_f = d\Phi(t_f \partial_{t_f}) \in \Phi^* T G(K, n)$ with $(\lambda, \tilde\lambda)$, which is regular along every monomial valuation of $(\mathbb{C}^*)^d$. Hironaka principalization on $(\mathbb{P}^1)^d$, a self-contained log-SNC blow-up lemma (showing all $\mathrm{ord}_E(\omega_T) = -1$ divisors are monomial valuations and proving closure under sums and iterated residues), and incidence-variety transversality over $\mathrm{Fl}(2, n-2; n)$ yield Theorem 1. To pass from arbitrary cuts to Kasteleyn graphs without encountering BCFW spurious poles, each vertex of valence $n_v \ge 4$ is deformed by a dominant product of $N_{n_v} = n_v^2 + 3n_v - 4$ Kasteleyn BCFW bridges in $\mathrm{SL}(n_v, \mathbb{C})$, expanded via DDM and super-BCFW, and recovered by taking iterated Poincaré residues at $w = 0$.

## Scope limits

Strictly $D = 4$ (no $(-2\epsilon)$-dimensional $\mu$-terms); $n \ge 4$ and Zariski-generic external kinematics (the planar one-loop four-point box triple cut acquires a $dz/z$ pole at infinity at $\langle 13\rangle = 0$); tree-level-decomposing cuts $b_1(G) = L$ (no claim on partial cuts $b_1(G) < L$ or on term-by-term pole-free local integrand bases); and for singular forward-limit/snail cuts or isolated degenerate branches outside $\overline{X_{G_0}^\circ}$ (such as $k \ge 4$ bubble chains at $Q = 0$), we do not prove from Feynman rules that the $\mathrm{SL}(n_v)$-regulated $L$-fold forward limit is direction-independent and equals the Feynman-diagram $L$-fold single cut for general $L \ge 1$. See `proof.md` Section 1.3.

## Contents

- `proof.md` — complete self-contained proof, explicit examples, negative controls, and full bibliography (16 opened references, all with 0 Crossref updates on 2026-12-24).
- `verify.py` — standalone offline exact verification script (Python 3.10+ standard library only: `fractions`, `itertools`, `collections`, `sys`; zero floating-point operations; strict `require()` checks active under `-O`).
- `check_output.txt` — exact stdout of `verify.py` (verified byte-identical across four clean-directory replays).
- `log.md` — UTC-timestamped work log covering prior-art checks, proof development, and verification.
- `issue_draft.md` — draft Physics Commons solution issue.

## Reproduction

Requires Python 3.10 or newer (Python 3.11+ for the `-P` flag; tested with Python 3.13.18, no third-party packages, no network access):

```bash
python3 -W error -I -B verify.py
python3 -W error -I -B -O verify.py
PYTHONHASHSEED=11 python3 -W error -B -s -P -O verify.py
PYTHONHASHSEED=22 python3 -W error -B -s -P -O verify.py
```

Each run prints `ALL 34393 CHECKS PASSED.` and produces output byte-identical to `check_output.txt` (1,672 bytes; observed ~52–72 s wall time and ~30.3 MiB peak RSS on a single thread).

## Primary sources

- Z. Bern, E. Herrmann, S. Litsey, J. Stankowicz, J. Trnka, JHEP 06 (2016) 098 — https://doi.org/10.1007/JHEP06(2016)098 | https://arxiv.org/abs/1512.08591v1
- J. L. Bourjaily, E. Herrmann, J. Trnka, Phys. Rev. D 99, 066006 (2019) — https://doi.org/10.1103/PhysRevD.99.066006 | https://arxiv.org/abs/1812.11185v1
- J. L. Bourjaily, E. Herrmann, C. Langer, A. J. McLeod, J. Trnka, Phys. Rev. Lett. 124, 111603 (2020) — https://doi.org/10.1103/PhysRevLett.124.111603 | https://arxiv.org/abs/1911.09106v3
- T. V. Brown, U. Oktem, J. Trnka, JHEP 02 (2023) 003 — https://doi.org/10.1007/JHEP02(2023)003 | https://arxiv.org/abs/2212.06840v1

All 16 references (including edition/PDF disclosures) are listed in `proof.md`.
