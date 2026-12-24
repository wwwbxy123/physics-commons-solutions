# PC-3476: Partial Resolution of the Off-Shell 17-Supercharge Formulation of 4D N = 8 Supergravity

**Problem:** [PC-3476](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3476) — *Off-shell 17-supercharge formulation of four-dimensional maximal supergravity* (`gravitation / quantum-gravity`, `research_frontier`, `verification: expert`, no checking program).

**Claim:** `partial result`.

## Summary of Results

We establish six exact theorems covering the linearized four-dimensional $\mathcal{N}=8$ supergravity entry point (and hence any smooth interacting extension via linearization around Minkowski space $\mathbb{R}^{1,3}$, as well as toroidal reductions in $3 \le D \le 11$) and the three-loop half-BPS $R^4$ counterterm (full proofs in `proof.md`, exact offline verification in `verify.py`):

1. **Universal Clifford–signature bounds and minimum size (Theorem 1):** For any real, local, quadratic gauge-invariant extension of linearized 4D $\mathcal{N}=8$ supergravity (with the standard $8$ Majorana gravitini and $56$ Majorana spin-$1/2$ fields, fermion kinetic inertia $(288, 32)$, net $+256$) coupled to finitely many locally eliminable auxiliary bosons and fermions, with closure modulo gauge and arbitrary finite-order differential operators (no Lorentz covariance, $R$-symmetry, time-reversal, or scale invariance assumed):
   - Sharp ceiling $k \le 17$ on the real dimension of the off-shell supercharge subspace ($d_{\mathbb{R}}(17) = 512 \nmid 256$), ruling out $k \ge 18$ (including $(16, 2)$ and naive double copies of two $(8, 1)$ maximal super Yang–Mills multiplets).
   - Purely bosonic auxiliary obstruction ($m = 0$): $k \le 12$ unconditionally ($d_{\mathbb{R}}(12) = 128 \nmid 320$), tightening to $k \le 10$ whenever the induced $\mathrm{Cl}_{0,k-1}$ generators are real at $z = i p_0$ (e.g. canonical scaling dimensions; $d_{\mathbb{R}}(10) = 64 \nmid 32$), accompanied by an explicit $n = 2$ ($k = 3$), inertia-$(2, 2)$ real-Laurent example explaining the gap. Neither $k = 17$ nor $k = 16$ can be realized without auxiliary fermions.
   - At $k = 17$, $m = 256 q - 32$ ($q \ge 1$) and $\dim V_B = \dim V_F = (2q + 1)\cdot 256 \equiv 256 \pmod{512}$ ($512 + 512$ is impossible). The minimum size is **$768 + 768$** components modulo gauge: at least **$448$ auxiliary fermionic components** ($224$ pairs) and at least **$608$ auxiliary bosonic components** of inertia $(353, 255)$ in 4D Cremmer–Julia (**$593$** of inertia $(338, 255)$ in 11D CJS or undualized 4D $T^7$ reduction). An explicit 1D $768 + 768$ local $17$-supercharge action shows this bound is sharp at the level of 1D kinetic terms (without matching 4D on-shell variations). At $k = 16$, $d_{\mathbb{R}}(15) = 128$ yields $\ge 512 + 512$ ($m \ge 96$).

2. **Exact $k = 2$ purely bosonic Batalin–Vilkovisky obstruction (Theorem 2):** At $m = 0$, Theorem 1 forces $d = 160$ in linearized 4D Cremmer–Julia ($d = 145$ in 11D CJS). For fixed linearized physical variations and arbitrary locally eliminable purely bosonic auxiliaries (unimodular $K(\partial)$, arbitrary polynomial $V(\epsilon, \partial)$, closure modulo gauge), an exact minimal symmetric pencil factorization criterion shows that $14$ of the $15$ basis pairs $(e_0, e_j)$ in $W_+$ already fail at $k = 2$ on the $320 \times 320$ 4D Cremmer–Julia matrix $M_{\mathrm{CJ}, 320}$ (six pairs with $\mathrm{rank}\,B_1 = 36 < 40 = \mathrm{rank}[B_1 \mid R]$, eight with $46 < 58$; only the single-$\mathcal{N}=1$ partner $(e_0, e_3)$ gives $22 = 22$), and mixed pairs $(e_0, e_{17})$ ($134 < 152$) and $(e_0, e_{24})$ ($132 < 140$) also fail. Likewise, 11D CJS fails at $k = 2$ on $(e_0, e_8)$ ($61 < 75$) and $(e_1, e_{16})$ ($131 < 143$) and at $k = 3$ on $\mathfrak{s}_3 = \mathrm{span}(e_9, e_{10}, e_{16})$ on $M_{11, 352}$ (exact max defect $16/9$). Linearized 4D $\mathcal{N}=1$ $(2, 3/2)$ supergravity ($r = 6$, inertia $(3, 3)$) passes as an explicit exact four-supercharge positive control.

3. **Spacelike Clifford-signature selection rule (Theorem 3):** Every nondegenerate $k \in \mathbb{R}^{1,3}$ must give $g_k|_W$ signature $(r, s)$ with $s \equiv 0, 1 \pmod 4$, ruling out light-cone splits $(15, 2)$, $(14, 3)$, $(11, 6)$, and $(10, 7)$ (leaving $(16, 1)$, $(13, 4)$, $(12, 5)$, and $(9, 8)$) and constraining transverse singular values via $\sigma_2 = \sigma_3 = \sigma_4$ (and $\sigma_6 = \sigma_7 = \sigma_8$ for $(9, 8)$).

4. **Equivariant obstruction to $\mathrm{U}(1)_{\mathrm{diag}} \subset \mathrm{Spin}(2)_{12} \times \mathrm{SU}(8)$ (Theorem 4):** Any finite local $(16, 1)$ extension preserving the order-$12$ element $u = \pi/12$ of $\mathrm{U}(1)_{\mathrm{diag}}$ (or the order-$6$ element $(\theta = 2\pi/3;\, \phi = (2\pi/3, -\pi, 0^5, \pi/3)) \in \mathrm{Spin}(2)_{12} \times \mathrm{SU}(8)$) is obstructed because $\chi_{S_{256}}(\tilde g) = 0$ while $\mathrm{sig}_g(A_F^{\mathrm{phys}}) = +63$ (respectively $-24$), whereas locally eliminable auxiliary fermions contribute purely imaginary equivariant signature. (Note that $\mathrm{SU}(8)$ is broken to $\mathrm{SO}(8)$ in the Cremmer–Julia $28$-vector action; it acts on the fermion sector, on-shell equations, and manifestly $E_{7(7)}$-invariant duality-symmetric actions.) By contrast, $\mathrm{SU}(7)$ (at $\theta = 0$), $\mathrm{SO}(6) \times \mathrm{U}(1)_{\mathrm{diag}} \subset \mathrm{Spin}(2)_{12} \times \mathrm{SO}(8)$, 11D $\mathrm{Spin}(7)$, and 4D $\mathcal{N}=4$ super Yang–Mills all satisfy $\mathrm{sig}_g = \chi_S$ identically, and 4D $\mathcal{N}=4$ supergravity divides cleanly with quotient $q^{12} + q^{-12}$.

5. **Explicit 4D $256 + 256$ off-shell $(16, 1)$ light-cone realization (Theorem 5):** An explicit real local 4D free action and all $17$ off-shell transformations built from $16$ real $128 \times 128$ $\mathrm{Spin}(16)$ matrices $\Sigma^a$, reproducing linearized 4D $\mathcal{N}=8$ supergravity on shell for $p_+ \neq 0$ (via $\partial_+^{-1}$) and linearized 2D BHS (2009, Section 6.2) at $\partial_1 = \partial_2 = 0$, while explaining how $\partial_+^{-1}$ evades both the $768 + 768$ and $\mathrm{U}(1)_{\mathrm{diag}}$ obstructions.

6. **Three-loop $R^4$ locality dichotomy (Theorem 6):** Any local full $(16, 1)$ superspace integral of dimension $8$ built from physical fields (and derivatives) and locally eliminable auxiliaries (even of negative dimension) vanishes identically on shell ($[d^{17}\theta] = 17/2 > 8$, using strict $Q_A$-invariance of $\mathcal{I}_{\mathrm{EOM}}$; excluding bare negative-dimension non-auxiliary gauge prepotentials and $\partial_+^{-1}$). Conversely, once $\partial_+^{-1}$ is allowed, extending BHS (2009, eq. (4.23)) via $\{D_-^{\mathrm{ann}}, \Omega_7\} = 0$ rewrites the linearized half-BPS $R^4$ invariant as a genuine full $17$-theta integral (and $\mathcal{N}=4$ SYM $F^4$ as a full $9$-theta integral), showing that $17$-supercharge light-cone superspace alone does not exclude $R^4$.

## What Remains Open

Whether a **local** off-shell $(16, 1)$ (or $(13, 4)$, $(12, 5)$, $(9, 8)$) extension of linearized 4D $\mathcal{N}=8$ supergravity exists with $N_B = N_F = (2q + 1)\cdot 256 \ge 768$ components ($m \ge 224$ auxiliary fermion pairs) when $\mathrm{U}(1)_{\mathrm{diag}} \subset \mathrm{Spin}(2)_{12} \times \mathrm{SU}(8)$ is broken, and if so whether it extends nonlinearly to the full interacting 4D theory and excludes bare negative-dimension prepotential counterterms.

## Files

- `proof.md` — Complete self-contained proofs of Theorems 1–6, open regimes, and verified references.
- `verify.py` — Standalone offline verifier using Python stdlib (`fractions`, `itertools`) and `sympy` exact arithmetic (`ZZ`, `QQ`, exact symbolic identities; zero user-level floating-point literals; `require()` active under `-O`, zero `assert` statements).
- `check_output.txt` — Exact output of `verify.py` (byte-identical across isolated clean-directory replays).
- `log.md` — Chronological UTC work log, prior-art checks, and exact software versions.
- `issue_draft.md` — Ready-to-review draft solution issue text.

## Reproduction

Requires Python 3.13 (or 3.10+) and `sympy` (tested with Python 3.13.18 and `sympy` 1.14.0). From a directory containing `verify.py`:

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  python3 -W error -I -B verify.py
```

The script runs strictly offline with no external files or network access, finishes in under a minute, and prints `ALL CHECKS PASSED.` matching `check_output.txt` byte-for-byte. (Replays under `-W error -I -B -O` and `-W error -B -s -P -O` with `PYTHONHASHSEED=11` and `22` are also byte-identical.)

## Sources Used

All four published DOIs were checked via Crossref (zero updates/errata). For the four published works, the latest arXiv PDF was opened rather than the publisher-hosted PDF; `arXiv:2612.35896v1` is an unrefereed preprint with no journal DOI (only an arXiv DOI), and no proof depends on it (nor on `2503.01648v1`).

- G. Bossard, P. S. Howe, and K. S. Stelle, *Gen. Rel. Grav.* **41** (2009) 919–981 — https://doi.org/10.1007/s10714-009-0775-0 — opened `arXiv:0901.4661v2` at https://arxiv.org/abs/0901.4661
- G. Bossard and K. S. Stelle, in *Half a Century of Supergravity*, Cambridge University Press (2026) 97–104 — https://doi.org/10.1017/9781009575874.016 — opened `arXiv:2503.01648v1` at https://arxiv.org/abs/2503.01648
- L. Baulieu, N. Berkovits, G. Bossard, and A. Martin, *Phys. Lett. B* **658** (2008) 249–254 — https://doi.org/10.1016/j.physletb.2007.05.027 — opened `arXiv:0705.2002v3` at https://arxiv.org/abs/0705.2002
- N. Berkovits, *Phys. Lett. B* **318** (1993) 104–106 — https://doi.org/10.1016/0370-2693(93)91791-K — opened `arXiv:hep-th/9308128v3` at https://arxiv.org/abs/hep-th/9308128
- O. Hulík and P. A. Grassi, unrefereed preprint `arXiv:2612.35896v1` (2026; arXiv DOI `10.48550/arXiv.2612.35896`, no journal DOI) — https://arxiv.org/abs/2612.35896
