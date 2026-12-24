# PC-12661: Partial Results on the Kerr–Newman Mass–Angular Momentum–Charge Bound with a Weakly Trapped Inner Boundary

- **Problem:** PC-12661 (`PC-012661`) — https://openrsi.foundation/openrsi-physics/#commons/p/PC-12661
- **Claim:** `partial result` (no milestones defined; `verification: expert`; no official checking program)
- **Full proof:** `proof.md`
- **Standalone verifier and captured output:** `verify.py`, `check_output.txt` (31,280 checks)
- **Work log and submission draft:** `log.md`, `issue_draft.md`

## Summary of Results

We study whether the Kerr–Newman inequality
$$m^2 \ge \frac{Q^2 + \sqrt{Q^4 + 4 J^2}}{2}, \qquad m_{\mathrm{KN}}(Q, J) := \sqrt{\frac{Q^2 + \sqrt{Q^4 + 4 J^2}}{2}},$$
holds in geometric units $G = c = 1$ for smooth, connected, orientable, three-dimensional, maximal ($\operatorname{tr}_g K = 0$) Einstein–Maxwell electrovacuum initial data $(M, g, K, E, B)$ with a global effective $U(1)$ isometric action of period $2\pi$ (hypothesis (H0)), a single asymptotically flat end with decay $g_{ij} - \delta_{ij} = O_k(r_x^{-q})$ ($q > 1/2$) and $K_{ij}, E^i, B^i = O_{k-1}(r_x^{-\lambda})$ ($\lambda > 3/2$) (hypothesis ($\mathrm{AF}_k$)), and a nonempty compact connected smooth inner boundary $S = \partial M$ satisfying $\theta_+ = H_S + \operatorname{tr}_S K \le 0$ for the unit normal $\nu$ pointing into $M$ (hypothesis (WT)), without assuming outer area minimization. Here $m$ is the ADM energy (nonzero ADM linear momentum $P$ is allowed), $Q = \sqrt{Q_E^2 + Q_B^2}$, and $J$ is the conserved total axial angular momentum including the electromagnetic flux term in the centered gauge of Lemma 2.1.

1. **Exact doubling identity, $H_S \le 0$, and $J = 0$ (Section 3).**
   - *Theorem 1* ((H0), ($\mathrm{AF}_6$), $\pi_1(M) = 1$, arbitrary $H_S$): proves $m = \mathcal{M}(\Psi_{\mathrm{dbl}}) + \mathcal{R}_0 - \frac{1}{4\pi}\int_S e^U H_S\, dA_g$ and $m \ge m_{\mathrm{KN}}(Q, J) + G(r_0, Q, J) + \mathcal{R}_0 - \frac{1}{4\pi}\int_S e^U H_S\, dA_g$, with explicit Hardy gap $G(r_0, Q, J) > G_{\mathrm{lb}}(r_0, Q, J) := r_0^2 / (8(r_0 + R_a)) \ge r_0^2 / (8(r_0 + 2 m_{\mathrm{KN}})) > 0$ (and $G(r_0, 0, 0) = \frac{\pi}{2} r_0$). Gives strict $m > m_{\mathrm{KN}}(Q, J)$ whenever $\frac{1}{4\pi}\int_S e^U H_S\, dA_g < \mathcal{R}_0 + G(r_0, Q, J)$.
   - *Corollary 1.1* ((H0), ($\mathrm{AF}_6$), $H_S \le 0$, $M \cong \mathbb{R}^3 \setminus \operatorname{int}(\mathcal{K})$ for a compact connected smooth 3-submanifold $\mathcal{K} \subset \mathbb{R}^3$ with $\partial \mathcal{K} = S$): proves strict $m > m_{\mathrm{KN}}(Q, J)$ without assuming the outermost minimal surface is connected.
   - *Proposition 3.1* ((H0), ($\mathrm{AF}_1$), (WT), no simple-connectivity hypothesis; restatement of Bartnik–Chruściel [15, Thm. 11.12]): gives $m \ge \sqrt{|P|^2 + Q^2}$, hence $m \ge m_{\mathrm{KN}}(Q, J)$ whenever $|P|^2 \ge (\sqrt{Q^4 + 4 J^2} - Q^2)/2$ (in particular at $J = 0$).
   - *Proposition 3.2* ((H0), ($\mathrm{AF}_6$), (WT), $\pi_1(M) = 1$, $dA = 0$, $g(E, \eta) = g(B, \eta) = 0$): gives a test-field momentum-constraint criterion, with flat-metric geometric benchmark $\mathcal{C}_V = 6\pi(4 - \pi) r_0$ ($\mathcal{C}_V / (4\pi r_0) = 1.2876110196\ldots < \pi / 2 = 1.5707963267\ldots$).

2. **Shift-free graph identities and strict explicit bound (Sections 4–5).**
   - *Proposition 4.1*: proves a shift-free axisymmetric twist cancellation on $\bar g = g + u^2 df^2$ (keeping the original twist 1-form $\omega$ without an auxiliary shift PDE), the $Y^\phi = 0$ Maxwell cancellation, a refined Jang square-completion, and the $H_0 \neq 0$ maximal-slice scalar curvature and boundary identity.
   - *Theorem 2* ((H0), ($\mathrm{AF}_7$), (WT), and either (i) $\pi_1(M) = 1$, (ii) $M \cong \mathbb{R}^3 \setminus \operatorname{int}(\mathcal{K})$, or (iii) simply connected outermost-MOTS exterior $M_{\mathrm{ext}}$ with at most one component carrying nonzero $(J(\Sigma_j), Q_E(\Sigma_j), Q_B(\Sigma_j))$): proves strictly
     $$m > \Phi_{3/4}(Q, J) := \max_{\kappa_1 \in [0, 3/4]} \left[\kappa_1^{3/4} m_{\mathrm{KN}}(Q, J) + \sqrt{\bigl(\tfrac{3}{4} - \kappa_1\bigr)\bigl(1 - \kappa_1^{1/2}\bigr)}\, Q\right] \ge \left(\frac{3}{4}\right)^{3/4} m_{\mathrm{KN}}(Q, J),$$
     with $(3/4)^{3/4} = 0.805927448867\ldots$ and $(3/4)^{3/2} = 3\sqrt{3}/8 = 0.649519052838\ldots$, with no sign restriction on $H_S$ and no outer area minimization. For $Q > 0$, $\Phi_{3/4}(Q, J) > Q$ if and only if $Q / m_{\mathrm{KN}}(Q, J) < x_* = 0.842136166232\ldots$, equivalently $|J| / Q^2 > 0.760392018327\ldots$ (versus $|J| / Q^2 > 0.911465661740\ldots$ for $(3/4)^{3/4} m_{\mathrm{KN}}$ alone).

3. **Conditional sharp reduction, radial-orbit-space theorem, and witnesses (Section 6).**
   - *Theorem 3* (conditional reduction; (H0), ($\mathrm{AF}_6$), (WT), $\pi_1(M) = 1$): assuming the existence of smooth axisymmetric solutions $(u_k, f_k)$ of the $(K, E, B, A)$-independent coupled system (E1)–(E2) with $f_k|_S = L_k > 0$, $u_k = 1 + o_6(r_x^{-1/2})$, $f_k = O_7(r_x^{-\gamma})$ ($\gamma > 0$), and $\int_S \frac{u_k}{W_k + s_{S, k}} (H_S)_+\, dA_g \to 0$ (in particular if $\bar r_{0, k} \to 0$), deduces $m \ge m_{\mathrm{KN}}(Q, J)$. *Proposition 6.1* establishes $L$-independent upper bounds on $\bar r_0$ and the bulk energy, a pointwise tilt-gradient bound, an integral relation between $L$ and $\bar r_0$, the $(\hat\tau, G)$ rewriting, and a flat-2D model Bochner identity for $\mathcal{Q} = u^2(2 + u^2 |\nabla f|^2)$.
   - *Theorem 4* ((H0), ($\mathrm{AF}_6$), (WT), $\pi_1(M) = 1$, $U = U(r)$ and $\alpha \equiv 0$ in pseudospherical coordinates; arbitrary $A, K, E, B, J, Q_E, Q_B, H_S$, no monotonicity of $r e^{-U(r)}$): solves (E1)–(E2) globally via a first-order ODE and proves $m \ge m_{\mathrm{KN}}(Q, J)$, strict whenever $J \neq 0$, $Q = J = 0$, or $\theta_+ \not\equiv 0$, with equality at $J = 0, Q > 0$ if and only if the data are isometric to a horizon-penetrating maximal slice of extreme Reissner–Nordström ($C > 0$). *Corollary 4.1* gives an explicit-deficit bound when $2U - \alpha = 2 U_0(r)$.
   - *Proposition 6.2*: constructs two closed-form smooth witnesses with $U = U(r)$, $\alpha = 0$, $H_S > 0$, $\theta_+ \equiv 0$, $P = 0$, and no closed minimal surfaces (both are outer area minimizing): `W1` ($Q_E = 3/5, Q_B = 4/5, J = 1/5, m = 803/750, m_{\mathrm{KN}} = 1.0190762879\ldots$, Theorem 1 $G_{\mathrm{lb}}$-based bound in $[0.8801, 0.8862] < Q$) and `W2` ($Q = 0, J = 1, m = 4/3, m_{\mathrm{KN}} = 1$, Theorem 1 $G_{\mathrm{lb}}$-based bound in $[0.4015, 0.4100] < (3/4)^{3/4}$).

4. **Sharpness with $H_S > 0$ (Section 7).**
   - *Proposition 7.1*: exhibits explicit horizon-penetrating maximal equality slices of extreme Reissner–Nordström ($J = 0$, $Q = m > 0$, $H_S = 2C / m^3 > 0$, $\theta_+ \equiv 0$) and proves via a weighted Hölder implicit function theorem in ingoing Kerr–Schild coordinates that for every $m, C > 0$ there exists $a_0(m, C) \in (0, m)$ such that for all $0 < |a| < a_0(m, C)$ and $Q_E^2 + Q_B^2 = m^2 - a^2$, extreme Kerr–Newman admits a smooth axisymmetric maximal slice with $\theta_+ \equiv 0$, $H_S > C / m^3 > 0$, $J = -ma$, and $m = m_{\mathrm{KN}}(Q, J)$.

## What Remains Open

The sharp constant $1$ for general anisotropic $(U, \alpha)$ with $H_S > 0$ and $J \neq 0$ (including global solvability and $\bar r_{0, k} \to 0$ for (E1)–(E2)), general non-simply-connected topologies with non-simply-connected $M_{\mathrm{ext}}$ or two or more charged/spinning outermost MOTS components, asymptotic falloff below ($\mathrm{AF}_6$)/($\mathrm{AF}_7$), non-orientable manifolds or merely local Killing fields, and extreme Kerr–Newman equality slices for general $|a| \le m$ (including extreme Kerr) remain open. See `proof.md` Section 1.3 for the per-theorem prior-art comparison table and Section 8 for full scope and limitations.

## Method and Sources

The proofs combine Chruściel–Nguyen pseudospherical coordinates and the $\Phi = 1 + r_0^2 / r^2$ Brill mass identity [5], commutator-free pullback smoothing and Schoen–Zhou $\mathbb{H}^2_{\mathbb{C}}$ geodesic convexity [6] with a 3D Hardy inequality and split-scaling of $\mathcal{M}_\kappa$, the shift-free graph identities of Proposition 4.1, the standard axisymmetric Jang equation (Andersson–Metzger [16], Metzger [17], Eichmair [18], Galloway [19], Galloway–Schoen [20]) truncated at Caccioppoli-selected heights with neutral-component capping and 2D harmonic barriers, the $Y = 0$ Cha–Khuri identity [11, 12] for (E1)–(E2), and the Banach implicit function theorem in ingoing Kerr–Schild coordinates.

All 29 directly opened primary sources ([1]–[27] and [33]–[34], with [23] context-only and [24]–[27], [33]–[34] unrefereed and never used as premises; [33]–[34] are Valency Hub preprints `10.83295/aunu-pp8m` and `10.83295/7cu9-3u78`, opened from the pinned PDFs linked in their DataCite `IsSupplementedBy` records) and 5 unopened classics ([28]–[32]) are listed with full bibliographic details, DOIs, and URLs in `proof.md` (References).

## Offline Reproduction

`verify.py` is standalone and offline (no network access, no external input files, no floating-point literals, no `float` conversions, and no `assert` statements). It uses only Python's standard library (`__future__`, `fractions`, `sys`), `sympy`, and `python-flint` (`fmpz_mpoly` and 256-bit `arb` ball arithmetic). Tested with Python 3.13.18, SymPy 1.14.0, and python-flint 0.9.0.

Run from an empty working directory (replace `python3` with the interpreter providing `sympy` and `python-flint`, and adjust the relative path to `verify.py` as needed):

```bash
env -i PATH=/usr/bin:/bin OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  python3 -W error -I -B ../verify.py > out.txt
diff -u ../check_output.txt out.txt
```

Expected runtime is under 30 seconds on a single CPU thread, exiting with status 0, empty stderr, and final line `ALL CHECKS PASSED (31280 checks)`.
