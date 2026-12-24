# PC-11026: Partial Classification, Rigidity, and Local Biaxiality of Rotating Higher-Dimensional Vacuum Near-Horizon Geometries

- **Problem:** PC-11026 — Classification of rotating higher-dimensional vacuum near-horizon geometries
- **Problem page:** https://openrsi.foundation/openrsi-physics/#commons/p/PC-11026
- **Claim:** `partial result`
- **Checker verdict:** `no checking program for this problem`

## Summary of Results

We study smooth, connected, closed (not necessarily orientable) manifolds $H$ of dimension $n = D - 2 \ge 3$ ($D \ge 5$, $\Lambda = 0$) carrying a rotating ($h$ not exact) solution $(\gamma, h)$ of the vacuum horizon equation
$$\mathrm{Ric}(\gamma)_{ab} = \frac{1}{2} h_a h_b - \frac{1}{2}(\nabla_a h_b + \nabla_b h_a),$$
without assuming any rotational isometries a priori. Five theorems are proved in `proof.md`:

1. **Theorem 1 (Splitting, maximal rank $k = D - 4$, and complete $D = 5$ topology / $|\pi_1| = \infty$ moduli).** The universal cover splits isometrically as $\mathbb{R}^k \times N$ ($0 \le k \le D - 4$) with $N$ closed and simply connected, and the data pull back from a rotating solution on $N$. When $k = D - 4$ (in particular when $b_1(H') = D - 4$ for a finite cover $H'$), $N$ is extremal Kerr $S^2$, giving a complete classification up to isometry via free crystallographic-type subgroups of $\mathrm{Isom}(\mathbb{R}^k) \times (\mathbb{Z}_2 \times SO(2))$ (for $S^2 \times T^{D-4}$, a moduli space of dimension $(D-2)(D-3)/2$). In $D = 5$, a closed connected $3$-manifold admits a rotating solution iff it is diffeomorphic to a spherical space form $S^3/G$ (every finite free $G \subset SO(4)$ is realized), $S^1 \times S^2$, $S^1 \tilde\times S^2$, $S^1 \times \mathbb{RP}^2$ (each with exact moduli $(a, L, \alpha) \in \mathbb{R}_{>0}^2 \times [0, \pi]$ and $\mathrm{Isom}_0 \cong U(1)^2$), or $\mathbb{RP}^3 \# \mathbb{RP}^3$ (exact moduli $(a, L) \in \mathbb{R}_{>0}^2$ and $\mathrm{Isom}_0 \cong U(1)$).
2. **Theorem 2 (Locally biaxial $D = 5$ solutions with $\dim \mathrm{Isom}_0 = 1$).** We compute the full isometry group $\mathrm{Isom}(S^3, \gamma, h)$ of every Kunduri–Lucietti (KL) $S^3$ solution and classify all closed $D = 5$ locally biaxial rotating solutions with $\dim \mathrm{Isom}_0 = 1$: (i) $\mathbb{RP}^3 \# \mathbb{RP}^3$; (ii) Berger quotients $S^3/G$ for all non-lens spherical $3$-manifolds; and (iii) inhomogeneous $c_1 = 0$ KL Case B quotients ($L > 0$, $t \in (-1, 1) \setminus \{0\}$) for finite free $G \subset N_{U(2)}(T^2)$ with $G \not\subset T^2$, realizing every prism/dihedral $S^3/G$ and the exact lens-space family $L(4k, 2k+1)$ ($k \ge 1$, one $N_{U(2)}(T^2)$-conjugacy class per $k$).
3. **Theorem 3 (Twist conservation, zero-set dichotomy, 2D reduction, and rigidity).** In all $D \ge 5$, $\nabla^a(\Gamma(K^\flat \wedge dK^\flat)_{abc}) = 0$, $K^\flat \wedge dK^\flat \equiv 0$ forces $\mathrm{Zero}(K) \ne \emptyset$, and $(\gamma, \Gamma, K, h)$ is real-analytic in harmonic coordinates. In $D = 5$, $c = \Gamma \star(K^\flat \wedge dK^\flat) = 0 \iff \mathrm{Zero}(K) \ne \emptyset$ (with $K$ periodic when $c = 0$). Using the 4D Einstein-frame 2D reduction (including an exact cubic-differential/Jacobian identity), $d\Gamma \wedge d|K|^2 \equiv 0$ on any nonempty open set forces local biaxiality (in particular, $\Gamma |K|$ constant forces Berger $S^3$; $|K|$ constant forces Berger $S^3$ or the $a_0 = 0$ KL Case B family with $c_0 > 2$). When $c = 0$, $K_2|_C = u_0''/u_0$ along each fixed circle $C$, and constant $\Gamma|_C$ (in particular $K_2|_C \ge 0$ or $K_2|_C \le 0$) forces a Kerr-string quotient.
4. **Theorem 4 ($D = 6$ rigidity).** If $K$ is nowhere vanishing, or if $dK^\flat \wedge dK^\flat \equiv 0$ and $K^\flat \wedge dK^\flat \not\equiv 0$, then $\tilde H = \mathbb{R} \times N^3$ with $N^3 \cong S^3$ and $c \ne 0$. Hence constant $|K|$ forces $N^3$ to be Berger $S^3$ or the $a_0 = 0$ KL Case B family, and constant $\Gamma |K|$ (or any of the equivalent conditions: $\Gamma$ constant, $\mathrm{div}\, h = 0$, $h^\sharp$ Killing, $R$ constant) forces $\tilde H = \mathbb{R} \times S^3_{\mathrm{Berger}, L}$.
5. **Theorem 5 (Frequency-locking and unconditional local biaxiality in $D = 5$).** Every KL $S^3$ solution with $\Gamma_0(\sigma_2)/\Gamma_0(\sigma_1) \notin \mathbb{Q}$ (dense and full Lebesgue measure in both Case A and Case B) is locally biaxial in $C^{4,\alpha}$. The homogeneous Berger $S^3$ is locally biaxial in $C^{6,\alpha}$: its 2D Hopf-reduced linearization has a $5$-dimensional $\ell = 2$ kernel $V_2$, and Lyapunov–Schmidt reduction gives $\mathcal{S}_{\mathrm{red}}(Q) = 2 - \frac{8}{15}(I_2(Q)^3 - 54 I_3(Q)^2) + O(|Q|^8)$, obstructing all triaxial modes at $O(\epsilon^5)$. Consequently, Berger quotients of tetrahedral, octahedral, and icosahedral type are strictly locally rigid up to scaling and isometry, and those of prism/dihedral type admit only quotients of the $c_1 = 0$ KL Case B family (including $t = 0$) nearby.

## Method

We combine the Dunajski–Lucietti Killing field and first integral with the Bakry–Émery splitting theorem (via $f = -\ln\Gamma$), properness of the projection to $\mathrm{Isom}(\mathbb{R}^k)$, a self-contained Sylow-$2$ embedding of free finite subgroups of $SO(4)$ into $U(2)$, Kaluza–Klein and 4D Einstein-frame 2D reduction, real-analyticity in harmonic coordinates with Nomizu extension and Fermi-series induction, a self-contained divergence-gauge slice and torus-averaging frequency-locking lemma, conformal-gauge and Möbius-balancing implicit-function-theorem reductions on $S^2$, and Wigner's $(2n+1)$ rule with $D_6$-equivariant polar analysis for the reduced action on $V_2$.

## What Remains Open

Global existence or nonexistence of non-biaxial rotating solutions on $S^3$ with periodic $K$ (both $c \ne 0$ and $c = 0$), local biaxiality near KL $S^3$ solutions with rational $\Gamma_0(\sigma_2)/\Gamma_0(\sigma_1)$ other than the Berger $S^3$, and the general classification of closed simply connected factors $N$ of dimension $\ge 4$ (with $\mathrm{Zero}(K_N) \ne \emptyset$ when $\dim N = 4$) remain open. Fixed-metric reconstruction of $h$ from $\gamma$ is not treated here. See Section 6.1 of `proof.md` for details.

## Files

- `proof.md` — complete statements, proofs, open cases, references, and disclosure of standard background theorems.
- `verify.py` — standalone offline verification script using only Python standard library (`fractions`, `sys`) and SymPy, with no user-level floating-point arithmetic (note that SymPy's own internal routines are not claimed to be float-free; every check reduces to exact symbolic zero or exact `Fraction` equality via `require()`).
- `check_output.txt` — exact stdout of `verify.py` (verified byte-identical across the four clean-directory replays below).
- `log.md` — chronological work log (prior-art/collision checks, derivations, dead ends, and verification).
- `issue_draft.md` — draft submission issue for `OpenRSI-Foundation/physics-commons`.

## Reproduction

Tested with Python 3.13.18 and SymPy 1.14.0 (offline, single-threaded). From a clean directory containing only `verify.py`, run:

```bash
python -W error -I -B verify.py
python -W error -I -B -O verify.py
PYTHONHASHSEED=11 python -W error -B -s -P -O verify.py
PYTHONHASHSEED=22 python -W error -B -s -P -O verify.py
```

All four commands exit with status 0 and produce output byte-identical to `check_output.txt` (`ALL CHECKS PASSED: 1888 exact checks.`).

## Sources Used

All listed papers were opened in their arXiv PDF versions (not publisher PDFs), with Crossref `filter=updates:` returning 0 on 2026-12-24 for every listed DOI (full bibliographic details and unopened standard background theorems are in Sections 6.2–6.3 of `proof.md`):

- Dunajski and Lucietti (2026), https://arxiv.org/abs/2306.17512v2
- Colling (2026), https://arxiv.org/abs/2512.10200v2
- Kunduri and Lucietti (2009), https://arxiv.org/abs/0806.2051v3
- Hollands and Ishibashi (2010), https://arxiv.org/abs/0909.3462v3
- Kunduri and Lucietti (2013), https://arxiv.org/abs/1306.2517v2
- Khuri, Woolgar, and Wylie (2019), https://arxiv.org/abs/1804.01220v3
- Colling and Liu (2026), https://arxiv.org/abs/2606.26263v3
- Bahuaud, Gunasekaran, Kunduri, and Woolgar (2024), https://arxiv.org/abs/2307.00738v1
- Bahuaud, Gunasekaran, Kunduri, and Woolgar (2025), https://arxiv.org/abs/2409.00910v2
- Cochran (2026), https://arxiv.org/abs/2511.21892v2
- Kamiński and Szereszewski (2026, unrefereed, not relied upon), https://arxiv.org/abs/2608.30759v1
- Kamiński and Lewandowski (2024, unrefereed, not relied upon), https://arxiv.org/abs/2406.20068v1
- Kayani (2026, unrefereed, supersymmetric gauged supergravity, not relied upon), https://arxiv.org/abs/2608.22509v2
