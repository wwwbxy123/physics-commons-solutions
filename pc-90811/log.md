# Research and Verification Log — PC-90811

Date: 2026-12-24 (session started 2026-12-24T17:16:40Z; PDFs fetched 2026-12-24T17:17Z–17:22Z; metadata checked 2026-12-24T17:34Z–17:35Z; initial proofs and verification completed 2026-12-24T17:36Z–17:56Z; minor revisions applied and re-verified 2026-12-24T18:22Z–18:26Z).
Problem: PC-90811 (issue `#6368`), "The Meissner cusp of the ideal anyon gas: prove or disprove that at statistics $\theta = \pi(1 - 1/n)$ the ground-state energy rises at least linearly in a weak magnetic field of either sign."

## Opened Inputs and Sources

### Problem Statement
- `problem.md` (provided text of PC-90811 / issue `#6368`), SHA-256: `a0b18dcca57841c3b9340ac9ba1246c2a342e19c01308ad0bbf5fac8b2e04cc8`.

### Downloaded PDFs (all inspected via `pdftotext -layout`)
1. **Lundholm and Seiringer (2018)** — `https://arxiv.org/pdf/1712.06218.pdf` (`1712.06218.pdf`, version v1, 18 Dec 2017).
   - Metadata verified at `https://arxiv.org/abs/1712.06218`: *Lett. Math. Phys.* **108**, 2523–2541 (2018), doi:`10.1007/s11005-018-1091-y`.
   - SHA-256: `0e95c3be337dda90757b76ceb536acbfbf405e7b873f8498235d94a927ae09b0`.
   - Sections checked: Sec. 2 (units $\hbar = 2m = 1$, domain $\mathcal{D}_\alpha^N$, Theorem 2.1), Sec. 3 (Lemma 3.1, Proposition 3.3), Sec. 4 (Lemmas 4.3, 4.5, 4.8, 4.9, and eqs. (4.4), (4.7)–(4.10)).
2. **Ataei, Fournais, and Solovej (2026, unrefereed preprint)** — `https://arxiv.org/pdf/2612.39050v1.pdf` (`2612.39050v1.pdf`, 23 Dec 2026).
   - Metadata page checked: `https://arxiv.org/abs/2612.39050v1`.
   - SHA-256: `c4e254a2ad3f0404883c0c990d54a5425982c239e8c3343929e5bd176cacb273`.
   - Sections checked: Secs. 1–4.1 (Theorem 1.1, Lemma 2.1, Lemma 2.2, Lemma 2.3, Proposition 3.1, Remark 3.2, Lemma 3.3, Lemma 3.4, Proof of Theorem 1.1). Not used as a logical dependency; all needed arguments are proved directly in `PROOF.md`.
3. **Hosotani (1993)** — `https://arxiv.org/pdf/cond-mat/9302002.pdf` (`9302002.pdf`, 1 Feb 1993).
   - Metadata verified at `https://arxiv.org/abs/cond-mat/9302002`: doi:`10.1142/S0217979293002857`.
   - SHA-256: `0e68f916c909502eec6149937bc4af888cdd4531c5e847bcf73da48fe5e2c1a0`.
   - Sections checked: table of contents, Sec. 16 excerpts, Sec. 18 (eqs. (18.1)–(18.7)).
4. **Girardot (2020)** — `https://arxiv.org/pdf/1910.09310.pdf` (`1910.09310.pdf`, version v3, 28 May 2020).
   - Metadata verified at `https://arxiv.org/abs/1910.09310`: doi:`10.1063/1.5143205`.
   - SHA-256: `2f3b27a25b7c708c3e72fe365f8757d0585795c8ae8b808091799ecc105aa903`.
   - Sections checked: abstract and table of contents (context only).
5. **Du, Mehta, and Son (2021)** — `https://arxiv.org/pdf/2012.07991.pdf` (`2012.07991.pdf`, version v2, 28 Jan 2021).
   - Metadata verified at `https://arxiv.org/abs/2012.07991`: *J. High Energy Phys.* **2021**, 101 (2021), doi:`10.1007/JHEP03(2021)101`.
   - SHA-256: `39d36d529dd1e07d99df0cfb07352e54b1ede8f10cad7c36d2ac64b7d902ed8a`.
   - Sections checked: Secs. 1–3.1 and Sec. 7 excerpts (context only).
6. **Girardot and Rougerie (2021)** — `https://arxiv.org/pdf/2101.04457.pdf` (`2101.04457.pdf`, version v4, 5 Jul 2021).
   - Metadata verified at `https://arxiv.org/abs/2101.04457`: doi:`10.1007/s00220-021-04164-1`.
   - SHA-256: `96470bf279ce703f0652e8777b6278366bc5552ab4e9133b219e6a52e649b4c9`.
   - Sections checked: Sec. 1.1 intro (context only).
7. **Lundholm (2023/2024)** — `https://arxiv.org/pdf/2303.09544.pdf` (`2303.09544.pdf`, version v2, 19 Jun 2023).
   - Metadata verified at `https://arxiv.org/abs/2303.09544`: doi:`10.1016/B978-0-323-90800-9.00260-2`.
   - SHA-256: `8d6a11ec88729abba39586eaedb927825eca3058f287d193fb6e1e430683df9e`.
   - Sections checked: Sec. III.D, III.F, III.G excerpts (context only).
8. **Komargodski, Lou, Nagar, Orlando, Reffert, and Sever (2026, unrefereed preprint)** — `https://arxiv.org/pdf/2609.25249v1.pdf` (`2609.25249v1.pdf`, 21 Sep 2026).
   - SHA-256: `4c518f4c29e6bffb4b382f508849afe14fc3053ea1bdad453539447b98e0f9cc`.
   - Sections checked: abstract, Sec. 1 intro excerpts (context only).
9. **Khalifa and Chatterjee (2026, unrefereed preprint)** — `https://arxiv.org/pdf/2610.36567v2.pdf` (`2610.36567v2.pdf`, 4 Nov 2026).
   - SHA-256: `0497fad01174250a695053c05745a177ca27bcf1448136ffb6b25ebbedad2d7a`.
   - Sections checked: abstract and appendix excerpt (context only).
10. **Zhang (2026, unrefereed preprint)** — `https://arxiv.org/pdf/2610.40657v2.pdf` (`2610.40657v2.pdf`, 6 Nov 2026).
    - SHA-256: `7dd4d186be418c3a5bd8e240f02245f73a0a46d817467572892e67de3902c86e`.
    - Sections checked: abstract, Sec. 1 intro and model section (context only).

### Web Search Queries
- Literature searches conducted for `Ataei Fournais Solovej 2612.39050`, `anyon magnetic field Meissner cusp thermodynamic limit`, `Komargodski Anyon Crystallization by Statistics`, `ideal anyon magnetic field Lundholm Rougerie Girardot Correggi`, `site:arxiv.org ("anyon gas" OR "ideal anyons" OR "semion gas") ("2025" OR "2026")`, `almost-fermionic anyons Girardot Rougerie`, `Bose gas magnetic field Meissner thermodynamic limit`, `anyon gas upper bound vortex magnetic field log ln`.

### Unopened Sources
- Papers cited inside `problem.md` that were not downloaded directly (such as Chen–Wilczek–Witten–Halperin 1989, Laughlin 1988, Fetter–Hanna–Laughlin 1989, Hanna–Laughlin–Fetter 1989, Kitazawa–Murayama 1990, and Hu–Murthy–Rao–Jain 2021) are not cited directly in `PROOF.md`.

## Summary of Investigation and Proof Steps

1. Checked both proof and disproof routes for the Task (eq. (1)) and Milestones 1–2:
   - Verified mean-field slopes $\pm 1$ and the effective-theory coefficient $\frac{1}{2n}|B|\ln(1/|B|)$, and checked scaling/phase-separation convex envelopes, confirming no sign or convention error in `problem.md` and no elementary disproof.
   - Identified the main obstruction to proving (1) or Milestones 1–2: separating $\alpha_n = 1 - 1/n$ from ideal fermions $\alpha = 1$ and from non-superfluid fractions to precision $o(|B|)$ as $B \to 0$ (after $N \to \infty$) without knowing $e(\alpha_n, 0)$.
2. Developed and proved three unconditional results for the exact model:
   - **Theorem 1:** Extended the canonical thermodynamic limit to arbitrary uniform magnetic fields $B \in \mathbb{R}$ by introducing the single-particle phase $\omega(x_1, x_2) = \frac{B}{2} x_1 x_2 - B x_2 f_h(x_1) + \frac{B}{2} f_h(x_1) f_h(x_2)$ so the $B$-mismatch vanishes identically in the bulk $Q_{b'}$ and is controlled in the boundary strip via Neumann bracketing plus the explicit [LS18] exclusion bound ($\kappa_0 = 1/576$). Caught and proved the strict Neumann jump discontinuity at $\alpha \in 2\mathbb{Z}$ for $B \ne 0$ via the exact Gaussian edge-mode bound $\sqrt{1 - 2/\pi}\,|B| < |B|$ (which matches surface-localization of noninteracting bosons). Derived convexity of $u(\alpha, B; \rho)$ in $\rho$ and resulting local Lipschitzness, semiconvexity, and $\partial_B^- e \le \partial_B^+ e$ on $\mathbb{R} \setminus \{0\}$.
   - **Theorem 2 and Corollaries 2.1–2.2:** Designed a multi-puncture $C^\infty$ radial pushout $\phi$ with strict monotonicity $\langle \phi(x) - \phi(y), x - y \rangle > 0$ (requiring $R \ge 10\delta$ so inter-disk pairs satisfy $|x - y| \ge 6\delta > 4\delta$; corrected an initial $R \ge 6\delta$ draft constant to $R \ge 10\delta$ and updated thresholds accordingly). Combined it with pinned $p$-anyon disks, the exact pinned-mobile gauge phase $-\alpha\arg\frac{x_j - x_i}{x_j - z_a}$, integer vortex winding $k$ giving residual flux $\gamma = p\alpha - k$, the periodic Green's-function screening potential $a_{\mathrm{per}} = -\gamma \nabla^\perp G_R$, the $B_1$-annulus phase $\xi$, logarithmic puncture cutoff $\varepsilon \downarrow 0$, and $R\mathbb{Z}^2$-periodic shift averaging to annihilate the linear cross term identically. Evaluated Bézout pairs for $\alpha_n = 1 - 1/n$ (giving the sharp upper-bound coefficient $\frac{1}{2n}$ for both signs of $B$) and reduced rationals $r/q$, uniform $p = 0, k = \pm 1$ continuity, and continued-fraction/Diophantine bounds for irrational $\alpha$.
   - **Theorem 3:** Proved the exact strong-field LLL plateaus $e(\alpha, B) = |B|$ on $(-\infty, -2\pi\alpha] \cup [2\pi(2 - \alpha), \infty)$ ($\alpha \in (0, 1]$) via a self-contained subharmonic edge-confinement estimate (maximum modulus principle + area mean-value inequality for $|P|^{2\beta}$), Pauli identity, symmetry $e(\alpha, B) = e(2 - \alpha, -B)$, and constructive finite disk packing of $Q_1$.
3. Verified all symbolic identities, algebraic bounds, explicit $C^\infty$ bump profile constants, Ewald-summed periodic Green's function bounds, and Bézout/Diophantine inequalities in `verify.py`, replayed under isolated clean environment (`-I -B -W error`, normal and `-O`), and confirmed exit status `2` on extra arguments.
4. Applied minor revisions without altering any theorem statement or constant: required the Section 2 cutoff $\sigma$ to vanish on $(-\infty, 1/8]$ and equal $1$ on $[7/8, \infty)$ with $\|\sigma'\|_\infty \le 2$ (via a mollified slope-$3/2$ ramp) so supports stay strictly compact inside the stated open sets (updating the corresponding notes for $\theta_\varepsilon$, $\psi_b$, $h_\varepsilon$, and $\eta_{\mathrm{out}}$); fixed the sign typo $(D_{1, 1}^{0, B} - i\,\mathrm{sgn}(B) D_{1, 2}^{0, B})$ in Theorem 1 Case 2; corrected two endpoint strict-inequality typos in Lemma 4.1 and Corollary 2.2(c); added explicit proofs of $W_1 > 0$, $M_H > 0$, and $I_1 > 0$; tightened the dyadic-grid null-set and post-shrinking closure-disjointness wording in Lemma 6.2; made minor wording and attribution clarifications (upper Neumann $\limsup$ wording, $C_0 n(n - 1)$ in the summary, and notes on [AFS26, Proposition 3.1] in Lemma 4.2 and [Lun24, Sec. III.G]); updated `verify.py` to use the matching mollified-ramp $\sigma$ with explicit $\|\sigma'\|_\infty \le 2$, $W_1 > 0$, $M_H, I_1 > 0$, and Theorem 2 free-fermion checks plus cleaned comments; and re-verified under the isolated clean Python environment.
