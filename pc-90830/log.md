# Work Log — PC-90830 (Issue #6416)

All timestamps are in UTC.

## 2026-12-25 05:42–05:52 UTC — Problem Analysis and Primary Literature Inspection

- Analyzed the infinite-volume $C^*$-algebraic formulation of PC-90830 (Hypotheses 1–4 on $\mathbb{Z}^2$, neutral GNS sector $\mathcal{H}_0$, joint energy-momentum spectrum $\Sigma$, subgroup $G = \{0\} \cup \{q : (0, q) \in \Sigma\}$, Milestone $G \neq \{0\}$, and Full Task $\{0\} \times \mathbb{T}^2 \subset \Sigma$).
- Retrieved and inspected ten primary arXiv source texts directly (exact source filenames, byte sizes, and SHA-256 digests):
  - `arXiv:math-ph/0506030v3` (Nachtergaele–Sims 2006, `paper.tex`, `34607` B, `51a538b9f75ffa8c448642ba4c573a86cfd1012f5efef77dad59633f7cb2e6cb`).
  - `arXiv:math-ph/0608046v2` (Nachtergaele–Sims 2007, `paper.tex`, `129857` B, `f3022506a0c07b4effe10b0170a2b00b2f3c81b3a2e09e366b775984c983f2bb`).
  - `arXiv:1412.2970v2` (Bachmann–Dybalski–Naaijkens 2016, `Scattering_spin-AHP1.tex`, `176657` B, `8d84a4ba97c62aa51a3d73a51a9f35d3014c2137e15f6afe8d172d725865504f`).
  - `arXiv:1609.09543v3` (Watanabe 2017, `manuscript.tex`, `25836` B, `4a112b764beb9d7715462572be2d2cea945c3e283c8ae220de00b2181eba0aa0`).
  - `arXiv:2001.06458v3` (Bachmann–Bols–De Roeck–Fraas 2021, `ARationalIndex_Resub_2.tex`, `91110` B, `500fdbafc548ee43e1f83735f017d49e3320d315f152ebed37b4fbf778723131`).
  - `arXiv:2006.14151v3` (Kapustin–Sopenko 2020, `paper.tex`, `136795` B, `15a681a6a112c63416290f1a92fc86e7af8a09bd7c37d7f9b5f3a01ea00b2b08`).
  - `arXiv:2007.07896v4` (Else–Thorngren–Senthil 2021, `paper.tex`, `199401` B, `e8849702c59efdc4ffcca01878f12a0cf401367089d96da9a2d77088a675d089`).
  - `arXiv:2106.15623v3` (Else–Senthil 2021, `criticaldrag.tex`, `112388` B, `168e2ecdcb7f08817af580a07093022dec6fe90ee0362c9d186d89e954075872`).
  - `arXiv:2406.06414v2` (Masaoka–Soejima–Watanabe 2024, `BG_PRB.tex`, `44731` B, `7e5500cb101cb14a7889e42067522f7a3f2210559cadbbcdd44e69ad740b0b97`).
  - `arXiv:2109.13267v2` (Sullivan–Dua–Cheng 2021, `layeredCS.tex`, `122089` B, `99448f07073946e33e134999074321e875e03f2b7ae6c3d25767ca2d940c80e2`).
- Note: an earlier miskeyed arXiv download (`2001.04515`) was discarded and replaced by the correct Kapustin–Sopenko source (`2006.14151v3`).

## 2026-12-25 05:52–06:06 UTC — Unsuccessful Approaches and Obstruction Analysis

Investigated both an unconditional proof of the Milestone ($G \neq \{0\}$) and a finite-range 2D counterexample, and isolated why four direct approaches fail:

1. **Thin-cylinder limit ($\mathcal{C}_W \to \mathbb{Z}^2$):** On a finite-circumference cylinder of width $W$, the 1D LSM twist gives zero-energy momentum-$2\pi\rho W$ states, but as $W \to \infty$ the twist energy scales as $O(W/L)$ and the limit fails to isolate a nonzero momentum in $\Sigma$ (indeed a 2D superfluid has identical cylinder twists while maintaining $G = \{0\}$).
2. **Local or dressed vortex-pair twists on $\mathbb{Z}^2$:** Moving a $2\pi$ flux by a lattice vector on the simply connected plane requires a vortex-antivortex dipole whose core gradient carries $O(1)$ energy; removing or dressing the core via quasi-adiabatic continuation requires a spectral gap, and no finite-range twist separates irrational $\rho$ from rational $\rho = p/q$ $\mathbb{Z}_q$ topological phases with arbitrarily large $q$.
3. **Neutral-subalgebra arguments (f-sum rule, neutral twists, density/current correlators alone):** Discovered that the restriction $\omega_0 = \omega_{\mathrm{SF}}|_{\mathcal{A}^{\mathrm{neutral}}}$ of a pure 2D superfluid ground state satisfies uniqueness, clustering, and identical $\Sigma$ on $\mathcal{A}^{\mathrm{neutral}}$ with $G = \{0\}$. Formalized this obstruction as Proposition 5.3.
4. **Deducing $(0, 0) \in \Sigma$ directly from Hypothesis 4 and Watanabe's variational inequality:** Found two distinct gaps in the naive argument: (a) a single neutral gap $\Delta_0 > 0$ does not rule out a jump in $E(\mu')$ under the $O(L^2)$-norm perturbation $\delta\mu Q_{\Gamma_L}$ without gap stability; and (b) thermodynamic compressibility $\chi_{\mathrm{thermo}}(0) = -f''(0) > 0$ can coexist with $\chi_{\mathrm{Kubo}} \equiv 0$. Constructed Model B (Proposition 5.2) to exhibit this exact separation rigorously, and proved the infinite-volume charge-sector gluing result (Theorem 4) directly from Hypothesis 4 instead.
5. **Frustration-free dispersion via the Detectability Lemma:** Open-boundary finite-volume gap bounds $O(L^{-2})$ do not transfer directly to infinite-volume periodic momentum dispersion without further assumptions (consistent with Masaoka–Soejima–Watanabe 2024).

## 2026-12-25 06:06–06:22 UTC — Proof Development and Corrections

Developed the self-contained infinite-volume framework and five theorems (`PROOF.md`), resolving several subtle technical points during derivation:

- **Graded dynamics and core proof (Lemma 2.1):** Built a self-contained graded Lieb–Robinson bound on spin + CAR algebras and proved $\mathcal{A}_{\mathrm{loc}}$ is a core for $\delta_\mu$ by splitting the boundary resolvent integral $\int_0^\infty e^{-\lambda t} [h_{\mu, z}, \alpha_t^\Lambda(B)]\,dt$ at $t_z = d_z / (2 v_{\mathrm{LR}})$ so the bound holds for all $\lambda > 0$.
- **Graded variational inequality (Lemma 2.2):** Proved automatic fermion-parity evenness of every $\omega \in \mathcal{S}_{\mathrm{TI}}$ and established $\omega(A^*[H_\mu, A]) \ge 0$ for all even and odd local $A$ via tiled completely positive unital maps $\Phi_\varepsilon(Y) = B_\varepsilon Y B_\varepsilon + \varepsilon^2 A^* Y A$.
- **Charge-sector additivity and purity (Theorem 1):** Proved $\Sigma_{Q_1} + \Sigma_{Q_2} \subset \Sigma_{Q_1+Q_2}$ without a gap, the exact linear-cone equivalences $K \ge c_m |\mathbf{1} - V(m)|$ and $K \ge c|P|$, and full purity $\pi(\mathcal{A})' = \mathbb{C}\mathbf{1}$ (correcting an initial Fourier-support sign in Case 4a to $\overline{f(t)}$ since $\widehat{\bar f}(E) = \overline{\hat f(-E)}$).
- **One-sided microlocal smoothness (Lemma 3.1 & Theorem 2):** Replaced an initial naive Lieb–Robinson bound on $B_{\chi, r}$ (which suffered a $d_0^{\frac{3}{2}r^2}$ volume prefactor) with a term-by-term bound on fixed-support translates $\tau_x(B^*)$ and $\tau_{y+w}(B)$, giving a constant prefactor $\|\hat\chi\|_{\ell^1}^2 C_B$. Obtained Corollaries 2.1–2.4 covering interacting singular-distribution phases, multi-band quasifree ground states, and superpolynomial decay of all charged correlators under a neutral gap.
- **Symmetrized f-sum rule and discrete continuity (Lemma 4.1 & Theorem 3):** Corrected an initial assumption $d\mu_n(E, p) = d\mu_n(E, -p)$ (which fails without inversion or time-reversal symmetry) by working with the symmetrized measure $d\mu_n^{\mathrm{sym}}(E, p) = \frac{1}{2}(d\mu_n(E, p) + d\mu_n(E, -p))$, preserving exact constants in the velocity-compressibility bound, sharp-box $O(L \log L)$ bound, IR sound-weight saturation, and super-linear / fast-clustering Full Task theorem.
- **Infinite-volume charge-sector gluing (Theorem 4):** Tightened the boundary count to $|\partial_R \Gamma_L| \le (L+2R)^2 - (L-2R)^2 = 8RL$ for $L > 2R$ and generalized the asymptotic limit to arbitrary charge-grid gcd $g_\pm = \gcd(S_\pm)$.
- **Sharp boundary models and coupled-wire dichotomy (Theorem 5):** Constructed Model A (2-orbital single-Dirac-cone lattice model with sharp $c_A = 2/\pi$ and $|\omega_T(n_0 n_x)| = O(|x|^{-4})$) and Model B ($\chi_{\mathrm{thermo}}(0) = \frac{1}{2\pi}$, $\chi_{\mathrm{Kubo}} \equiv 0$). Verified the coupled-wire commutation form against `layeredCS.tex` and corrected an initial antisymmetric sign to the symmetric $\sigma_x$-form $a(u^{-1})^T b'(u) + b(u^{-1})^T a'(u) = 0$, completing the PID proof over $\mathbb{Q}[u, u^{-1}]$ for arbitrary $n \ge 1$ channels per wire and the 3D UFD escape.

## 2026-12-25 06:22–06:35 UTC — Verification Script, Final Review, and Packaging

- Wrote `verify.py` using strictly exact integer, rational (`fractions.Fraction`), symbolic (`sympy`), and 30-digit certified ball (`flint.arb`) arithmetic (zero Python `float`s, zero `assert` statements, zero `__debug__`).
- Fixed SymPy structural expansion issues (`sp.expand` before comparison/substitution, explicit `sp.zeros(16, 16)` start in `sum(...)`) and added an explicit graded 2-site CAR matrix-unit Hilbert–Schmidt orthonormality check (bringing the total to 81 exact checks).
- Conducted a complete line-by-line review of `PROOF.md` and caught/corrected:
  - Lemma 2.1: relaxed $Y \subset \Lambda$ to arbitrary $Y \Subset \mathbb{Z}^2$ (required for the thermodynamic-limit and core steps), handled $t < 0$ via $h_\mu \mapsto -h_\mu$, tightened the core proof boundary distance to $d_z \ge L + 1 - 2R - \max_{w \in X}\|w\|_\infty$, and streamlined $\delta_\mu(A) = \delta_\mu^{\mathrm{loc}}(A)$ via integral limits.
  - Lemma 2.2: added explicit $0 \in \Lambda$ translation normalization so interior tiles strictly contain all interacting translates.
  - Lemma 3.1: replaced the Dirichlet-integral bound $\le 2$ with the elementary alternating-series bound $\le \pi$.
  - Theorem 2: replaced $|R_{y, r}(t)| \le 4\|B_\chi\|\|E_r\|$ with $|R_{y, r}(t)| \le 4\|B\|\|\hat\chi\|_{\ell^1}\|E_r\|$.
  - Corollary 2.4(2): replaced the two-charge proportionality shortcut with the full Bézout-identity proof using Corollary 2.1.
  - Theorem 4(2): included the explicit shifted-start Fekete step for $k \ge k_0$.
  - Propositions 5.1 & 5.2: added full uniqueness proofs (Hypothesis 1), explicit $P(k)^T$ convention in Model A, and direct verification of $f_B''(0) = -\frac{1}{2\pi}$ in Model B.
  - Section 7: verified all ten primary bibliographic references against arXiv API metadata, corrected the Bachmann–Bols–De Roeck–Fraas journal reference to *J. Math. Phys.* **62**, 011901 (2021) (`arXiv:2001.06458`), and synced per-section check counts (`12 + 22 + 11 + 12 + 7 + 17 = 81`).
- Replayed `verify.py` in a clean `env -i` environment (`-I -B -W error` and `-O`): both exited `0` with `0` bytes on stderr, produced byte-identical 83-line output (`81` `PASS:` lines, `ALL CHECKS PASSED`, `VERIFIED`), and `verify.py --extra` exited with status `2` and `0` bytes on stdout.
