# Parity-Odd Scalar Exclusion and Lattice Decay Bounds for the Critical 3D Ising Model (PC-90691, Block B5)

This package presents a **partial result** for Physics Commons problem **PC-90691** (3D Ising collection, block B5: *Properties assumed by the bootstrap*, https://openrsi.foundation/openrsi-physics/ising-3d/B5/; proposal issue https://github.com/OpenRSI-Foundation/physics-commons/issues/4790).

All proofs are self-contained with **zero unrefereed-preprint premises** and **zero Monte Carlo or numerical bootstrap inputs**. The sole external statistical-mechanics theorem invoked as a premise is Aizenman–Duminil-Copin–Sidoravicius [ADCS15, Theorem 1.2 and Corollary 1.5] (together with $\beta_c \in (1/6, \infty)$ recalled in Section 1.1; $\beta_c \ge 1/6$ is also re-proved in Lemma 2.2), establishing $m^*(\beta_c) = 0$ and uniqueness of the critical Gibbs state on $\mathbb{Z}^3$.

## Summary of Results

The submission is strictly separated into **pure-lattice theorems** on $\mathbb{Z}^3$ (assuming no scaling limit) and **explicitly conditional CFT reductions** (under Hypotheses (C) and, for Section 6 only, (M)). Both parts rest on a $\tau$-filtered $\mathbb{Z}_2^2$ signed Hadamard $H_4$ folding (Theorem 3.1) whose two-plane quadrant specialization preserves monomial positivity under $\rho_3$ and the diagonal swap $\rho_{12}$.

### Part I — Pure-lattice theorems on $\mathbb{Z}^3$ (no scaling-limit assumption)

- **Canonical-probe domination (Theorem 3.3):** For $\beta > 0$, fixed $s \ge 1$, $s' = \max(s, 2)$, and $R \ge 2s' + 2$, every pair of real observables $V, W$ supported in $Q_s = [-s, s]^3 \cap \mathbb{Z}^3$ of nonzero $(S, \rho_1, \rho_2)$-charge $q$ satisfies $\lvert\langle V \, \tau_{R e_3} W \rangle_\beta\rvert \le C(s, \beta) \lVert V \rVert_\infty \lVert W \rVert_\infty \langle u_q(p) \, \tau_{R e_3} u_q(p) \rangle_\beta$ at $p = (1, 1, 0)$, with explicit $C(s, \beta)$ (exponential in $s^3$).
- **$\mathbb{Z}_2$-odd decay (Theorem 4.2):** For all $\beta \ge 0$ and $R \ge 160$, $\langle u_3(p) \, \tau_{R e_3} u_3(p) \rangle_\beta \le 291600\, R^{-4} G_\beta(\lfloor R/25 \rfloor e_1)$; for $0 \le \beta \le \beta_c$, combining with the self-contained infrared bound $G_\beta(x) \le 66 / \lVert x \rVert_\infty$ for $x \ne 0$ (Lemma 2.3) gives $\le 558122400\, R^{-5}$. Thus for $s \ge 1$, $\beta > 0$, and $R \ge \max(160, 2s' + 2)$, fixed-support $\mathbb{Z}_2$-odd, $(\rho_1, \rho_2)$-odd probes $V, W$ in $Q_s$ decay axially (at $R e_3$) as $O_{s, \beta}(\lVert V \rVert_\infty \lVert W \rVert_\infty R^{-4} G_\beta(\lfloor R/25 \rfloor e_1))$ (and $O_{s, \beta}(\lVert V \rVert_\infty \lVert W \rVert_\infty R^{-5})$ for $0 < \beta \le \beta_c$), and in all directions when also odd under $\rho_3$ (including $A_{1u}$ and $A_{2u}$; for $\lVert x \rVert_\infty \ge \max(160, 2s' + 2)$, and $O_s(\lVert V \rVert_\infty \lVert W \rVert_\infty \lVert x \rVert_\infty^{-5})$ for all $x \ne 0$ at $\beta_c$). Charge $(0, 1, 0)$ obeys $45\, C(s, \beta) \lVert V \rVert_\infty \lVert W \rVert_\infty R^{-2} \mathrm{Cov}_\beta(F_2, \tau_{\lfloor R/5 \rfloor e_3} F_2)$ for $\beta > 0$ and $R \ge \max(32, 2s' + 2)$.
- **Opposite-sign RP angular rigidity and $\mathbb{Z}_2$-even decay (Theorem 4.3, Corollary 4.4):** For every $\varepsilon > 0$, there is a universal, non-explicit (from compactness) constant $C_\varepsilon < \infty$ (independent of $\beta$) such that every delayed $T_{2g}$ reflection-positive kernel satisfies $\lvert U_{\alpha, \alpha'}(x) \rvert \le C_\varepsilon \lVert x \rVert_\infty^{-5 + \varepsilon}$ for all $x \in \mathbb{Z}^3 \setminus \{0\}$; in particular this holds for $T_{12}^{\mathrm{lat}}$ at all $\beta \ge 0$. The exponent $5$ is sharp for this kernel class (Proposition 7.1(3)). Consequently, for $\beta > 0$ and $s \ge 1$, fixed-support $\mathbb{Z}_2$-even, $(\rho_1, \rho_2)$-odd probes $V, W$ in $Q_s$ obey $O_{s, \beta, \varepsilon}(\lVert V \rVert_\infty \lVert W \rVert_\infty R^{-5 + \varepsilon})$ axially (at $R e_3$) for all $R \ge 1$ (and in all directions for all $x \ne 0$ when also odd under $\rho_3$). For any fixed triply reflection-odd local observable $V$ of either $\mathbb{Z}_2$ parity, $\limsup_{R \to \infty} R^{2\Delta} \lvert\langle V \, \tau_{R e_3} V \rangle_{\beta_c}\rvert > 0$ implies $\Delta \ge 5/2$.

### Part II — Conditional CFT spectral exclusions (spin-generated radial Hilbert space $\mathcal{H}$)

- **Under Hypothesis (C)** (subsequential scaling limit of critical spin Schwinger functions $S_n$, continuous on $\mathrm{Conf}_n(\mathbb{R}^3)$, $S_2(x, y) = c_\sigma \lvert x - y \rvert^{-2\Delta_\sigma}$ with $c_\sigma, \Delta_\sigma > 0$, and Möbius-covariant; no discrete spectrum, Markov property, or smoothness of $S_n$ assumed):
  - **Proposition 5.1 & Lemma 5.2:** Construction of $\mathcal{H} = \mathcal{H}_+ \oplus \mathcal{H}_-$ and $D \ge 0$, $\Delta_\sigma \ge 1/2$, $\mathrm{spec}(D\rvert_{\mathcal{H}_-}) \subset [\Delta_\sigma, \infty)$, $\mathrm{spec}(D\rvert_{\mathcal{H}_+ \ominus \mathbb{R}\lvert\Omega\rangle}) \subset [2\Delta_\sigma, \infty)$, and continuous-spectrum 3D conformal unitarity on $\mathcal{D}_0$.
  - **Theorem 5.3:** $\mathrm{spec}(D\rvert_{\mathcal{H}_+^{--}}) \subset [3, \infty)$ and $\mathrm{spec}(D\rvert_{\mathcal{H}_-^{--}}) \subset [\min(\Delta_\sigma + 2, 3), \infty)$. In particular, $\mathcal{H}_+$ contains no $\mathbb{Z}_2$-even parity-odd $SO(3)$-scalar ($0^-$) or axial-vector ($1^+$) states with $\Delta < 3$ (matching the $(+, -, 0)$ gap $\Delta \ge 3$ of [CDE+25, Table 6] on $\mathcal{H}_+$), and every $\mathbb{Z}_2$-odd $0^-$ or $1^+$ state in $\mathcal{H}_-$ has $\Delta \ge \min(\Delta_\sigma + 2, 3) \ge 5/2$.
  - **Theorem 5.4:** $\mathrm{spec}(D\rvert_{\mathcal{H}_-^{\rho_1 = -1}}) \subset [\min(\Delta_\sigma + 1, 2), \infty)$ and $\mathrm{spec}(D\rvert_{\mathcal{H}_+^{\rho_1 = -1}}) \subset [\Delta_\sigma + \min(\Delta_\sigma + 1, 2), \infty)$ (so for $\Delta_\sigma > 1/2$, $\ker(D - 3) \cap \mathcal{H}_+^{--++}$ consists solely of conserved $2^+$ primaries); with $E = \inf \mathrm{spec}(D\rvert_{\mathcal{H}_+ \ominus \mathbb{R}\lvert\Omega\rangle})$, $2\Delta_\sigma \le E \le \inf \mathrm{spec}(D\rvert_{\mathcal{H}_{+, 0, +} \ominus \mathbb{R}\lvert\Omega\rangle}) \le 2\Delta_\sigma + 1$ and $\mathrm{spec}(D\rvert_{\mathcal{H}_- \ominus \mathbb{R}\lvert\sigma\rangle}) \subset [E - \Delta_\sigma, \infty)$.
- **Under Hypotheses (C) and (M)** (adding $\Delta_\sigma < 3/4$, uniform lattice two-point bound with exponent $b \in (0, 3/2)$, $S_4 \in C^\infty(\mathrm{Conf}_4(\mathbb{R}^3))$, random-field realization with sphere-germ Markov property and $I\rvert_{\mathcal{G}_1} = \mathrm{id}$, purely discrete spectrum of $D$, boundedness of $\Pi_1 e^{-t D} : \mathcal{H} \to L^\infty(\mathbb{P})$ for $t > 0$, and $E > 2\Delta_\sigma$):
  - **Theorem 6.1:** $\ker(D - (\Delta_\sigma + 2)) \cap \mathcal{H}_{-, 0, -} = \{0\}$, hence $\mathrm{spec}(D\rvert_{\mathcal{H}_{-, 0, -}}) \subset (\Delta_\sigma + 2, \infty)$.
- **Obstructions (Proposition 7.1, Remark 7.2):** Failure of three-plane signed Walsh–Hadamard $H_8$ positivity ($0/256$ sign vectors), exact rational failure of naive $H_4$ MMS monotonicity ($1/2 < 41/50$; charge $(1, 1, 1)$ difference $-19/85$), exact $R^{-5}$ sharpness of Theorem 4.3 via the 3D massless GFF, and the 3D GFF barrier for parity-even scalars.

## What Remains Open

This submission does **not** establish: (i) Hypothesis (C) or Hypothesis (M), renormalization of all local lattice observables, or that every renormalized local observable lies in the spin-generated Hilbert space $\mathcal{H}$; (ii) exclusion of a marginal $\mathbb{Z}_2$-even $0^-$ primary at $\Delta = 3$; (iii) exclusion of $\mathbb{Z}_2$-odd $0^-$ primaries in $[\Delta_\sigma + 2, 3)$ under Hypothesis (C) or $(\Delta_\sigma + 2, 3)$ under Hypotheses (C) and (M); (iv) uniqueness of relevant parity-even scalars ($\Delta_{\sigma'} \ge 3$ and $\Delta_{\varepsilon'} \ge 3$); or (v) a pure-lattice $O(R^{-6})$ bound for $T_{12}^{\mathrm{lat}}$ or bounds uniform over growing-support/subtracted sequences with diverging coefficients.

## Package Contents and Reproduction

| File | Description |
| --- | --- |
| `README.md` | Overview, scope, reproduction command, and attribution. |
| `proof.md` | Complete self-contained proof (16 numbered results, per-result prior-art table in Section 1.4, and 29 references). |
| `verify.py` | Standalone exact algebraic, combinatorial, and finite-box verifier (Python 3.10+ stdlib only, zero floats, zero `assert`, zero `/`). |
| `check_output.txt` | Exact captured stdout of `verify.py` (7/7 sections and 6/6 negative controls passed). |
| `log.md` | Timestamped UTC research log. |
| `issue_draft.md` | Draft Physics Commons solution issue body (with explicit placeholders). |

PC-90691 has no official checking program (expert review). To reproduce `check_output.txt` offline in a clean environment (runs in a few seconds on a single core; verified with Python 3.13.18 under `-I`, `-I -B`, `-I -B -O`, `-I -B -OO`, `-O`, and `-OO`):

```bash
env -i PATH=/usr/bin:/bin OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 python3 -I -B verify.py
```

Note that `verify.py` checks only the exact algebraic, combinatorial, and finite-box identities and rational constants; it does not certify the infinite-volume analytic steps in `proof.md`.

## Sources and Attribution

Full citations (29 entries) and the 16-row per-result classification table (8 `new`, 4 `generalization/refinement`, 4 `independent re-derivation / rigorous certification of known result`) appear in `proof.md` Section 1.4 and References. Earlier accepted Physics Commons submissions consulted (neither used as a premise; **zero code opened, copied, or adapted**):
- **#4763** (PC-10886, Grade C, 2026-12-22; Huai-Ming Yu on issue record, Huai-Ming Yu and Qingyun Qian in pinned manuscript), commit `18e809cec5cfed64abb17436cf27f32c587268c9` (opened `README.md`, `proof.md`): earlier $o(G)$ / $o(G^2)$ rank-one lattice bounds.
- **#5985** (PC-90688, Grade B, 2026-12-24; Jacob Damböck), commit `f4b58e2a997262d8b3e71a040c5e53e273aa93bf` (opened `README.md`, `proof.md`, `density.md`): Lemma 4.1 adapts the axial/diagonal second-difference method of `density.md` Section 1.1, (D5)–(D6) (also [Hua26, Section 14.5.2]); Theorem 4.3 adapts [Qiu26, Sections 3–4, Theorem 4.3] with a single subtraction (cf. `density.md` Section 3); Theorem 5.4(3) cites `proof.md` (VII) and `density.md` (D8).

Theorem 6.1 adapts the extreme-ray argument of Goel [Goe26b, Lemma 2.4] to $\tau$-filtered $H_4$ mirror overlaps, and Step 2 cites [Xu26b, Lemma 4.1 and Proposition 4.2] for the analogous overlap construction. Every adapted argument is re-proved in full in `proof.md`.
