# Work Log — PC-90828 (Milestone)

All timestamps are in UTC (`2026-12-25`).

## 1. Opened References and Checksums

Only the following five peer-reviewed papers (retrieved via arXiv TeX source, spaced at least 15 s apart) were opened and cited:

| Citation | Journal / Status | Archive | Size (bytes) | SHA-256 |
| --- | --- | --- | --- | --- |
| Osterloh, Baig, Santos, Zoller, Lewenstein (2005) | *Phys. Rev. Lett.* **95**, 010403 | `cond-mat/0502251` | 248701 | `59173d2c8cdfa859f9f41c322f849bb0f4865c971c3d359c86a45f7c9ba4414c` |
| Goldstein and Schlag (2008) | *Geom. Funct. Anal.* **18**, 755--869 | `math-ph/0501005` | 94665 | `a4f65a9b5e346e24c87d4db2a97f53e9eed6cd19228f9b81ef47301aeb9a30ca` |
| Duarte and Klein (2019) | *J. Eur. Math. Soc.* **21**, 2051--2106 | `1603.06851` | 50314 | `8d3bb0d102e144f35ed166064cbc9dce0547092efe358aa8181fb237de3e359f` |
| Goldstein, Schlag, and Voda (2016/2024) | *Vietnam J. Math.* **52**, 915--966 | `1610.00380` | 51269 | `3320f95520be5af8e09361694bb369f488d1b8ee4aaab5200d284bebade4a689` |
| Goldstein, Schlag, and Voda (2019) | *Invent. Math.* **217**, 603--701 | `1708.09711` | 165735 | `970e43824e2cc84835079e9ca14d3e07f10b242965b9ea2fc252b7cdb386bc32` |

## 2. Chronological Summary and Dead Ends

- **2026-12-25 04:45Z — Problem intake and initial exploration.**
  Reviewed the problem statement and the generalized Harper reduction of Osterloh et al. (2005). Verified that even-shift translation covariance $h_{2k + [a, b]}(y) \cong h_{[a, b]}(y + k\omega)$ and exact reflection symmetry $R h_{[-L, L]}(y) R^{-1} = h_{[-L, L]}(-y)$ hold for the two-phase embedding $h_y$, fixing $\overline{x} = (0, 1/2)$ as an exact critical point for every symmetric interval $[-L, L]$.

- **2026-12-25 04:50Z — Dead end 1: Aubry duality / 2D Bethe--Sommerfeld route.**
  Investigated whether Aubry duality could convert $h_\nu$ into a weak-coupling periodic + perturbation 2D operator where Bethe--Sommerfeld gap closing applies. Rejected because the coupling strength ($2\cos$) is $O(1)$ (non-perturbative).

- **2026-12-25 04:55Z — Dead end 2: Direct numerical verification of GSV (2019) Theorem B/C at $N_0$.**
  Read Goldstein--Schlag--Voda (2019, Sections 2, 4, 5, 6, 8) and Goldstein--Schlag--Voda (2016/2024, Section 2). Identified the fundamental obstacle: Theorem C requires $N_0 \ge (B_0 + S_V + \gamma^{-1})^C$ with an ineffective large constant $C(a, b, \rho)$, so $N_0$ cannot be checked directly by finite-scale computation.

- **2026-12-25 05:00Z — Breakthrough: Deterministic M-matrix edge multiscale induction.**
  Designed a completely elementary, zero-LDT deterministic multiscale induction at the upper spectral edge using Stieltjes / M-matrix positivity and monotonicity, a variable-block weighted maximum principle, 1-bad-block resolvent gluing, exact quadratic Rayleigh-quotient eigenvalue convergence, and one-variable Cauchy--Taylor concavity transfer. Caught and resolved two early analytical pitfalls:
  1. *Shrinking spectral gap:* Near-returns at distance $\sim L_s$ force $\Delta_s$ to decay polynomially ($\Delta_s \sim L_s^{-2}$), not stay $O(1)$. Resolved by proving $\Delta_{s+1} \ge \delta_s / 2$ via Courant--Fischer (Lemma 3.5(2)) and tracking $M_{s+1}^{(3)} = O(\Delta_{s+1}^{-2})$ against the exponentially small shift $\eta_s \sim e^{-0.36 L_s}$.
  2. *Gap between $\epsilon_s \sim L_s^{-1.35}$ and GSV's $\exp(-L_s^{2\mathfrak{d}})$ in Condition $(\underline{D})$:* Resolved by a two-subcase bridge at $N_0 = L_s$ using the already-proved scale-$(s-1)$ concavity bound for $\exp(-L_s^{2\mathfrak{d}}) \le \lVert u \rVert_{\mathbb{T}^2} < \epsilon_s$, since $L_s^{4\mathfrak{d}} = O(L_{s-1}^{5.4\mathfrak{d}}) = o(L_{s-1})$.

- **2026-12-25 05:08Z — 2-sublattice verification of GSV (2019) Theorem C.**
  Opened Goldstein--Schlag (2008) and Duarte--Klein (2019). Derived:
  - A 6-line self-contained Herman lower bound $L(E) \ge \frac{1}{2}\operatorname{arccosh}(\lvert E \rvert / 2)$ by complexifying only $y_1$.
  - Matrix LDT on complex strips directly from Duarte--Klein (2019, Theorem 3.1).
  - A self-contained 10-line proof of the sharp rate of convergence $\lvert L_N(E) - L(E) \rvert \le C_0 (\log N)^{1/\sigma} / N$ from the matrix LDT and the Avalanche Principle.
  - Determinant LDT for all four endpoint parities of $[a, b]$ via an exact top-Fourier-mode bound $\sup_{\mathbb{T}^2} \lvert f_{[c, d]}(\cdot + i\eta, E) \rvert \ge 1$ feeding into Goldstein--Schlag (2008, Section 2) and Duarte--Klein (2019, Lemma 3.3).

- **2026-12-25 05:12Z — Parameter box selection and numerical tuning (dead ends 3--5).**
  - *Dead end 3 (box center $(0.185, 0.450)$):* Exact rational resonance $100 \cdot (2\alpha_1, 2\alpha_2) \in \mathbb{Z}^2$ broke Diophantine clearance at $j = 100$. Replaced by $(a_1^*, a_2^*) = (19422/10^5, 45455/10^5)$ with $\rho_0 = 8/10^5$, giving clearance $\ge 0.076120 > 2 r_{\mathrm{peak}} = 0.068$ for all $1 \le j \le 120$ and $\operatorname{mes}_2(\mathcal{E}) \ge 2.53905 \times 10^{-8}$.
  - *Dead end 4 (Hessian at $L = 18$ across $[-0.034, 0.034]^2$):* $\overline{E}_{18}(\overline{x} + u)$ dropped below $E_{\mathrm{cut}}$ near $\lVert u \rVert_\infty = 0.034$, blocking collar transfer at $E_{\mathrm{cut}}$. Replaced by splitting into the inner square $[-0.006, 0.006]^2$ (variational Hessian certification at $L_{\mathrm{small}} = 36$, $-\mathfrak{H}(\overline{E}_{36}) \succeq 24.2 I_2$, transferred to $L_0 = 100$) plus an outer annulus $([-0.034, 0.034]^2 \setminus (-0.006, 0.006)^2)$ certified directly at $L_0 = 100$ by M-matrix $LDL^T$.
  - *Dead end 5 (Check 3 odd-site boundary distance and Check 4c interval dependency):* Checking Check 3 caught that odd sites inside even-centered blocks $2m + [-L_{\mathrm{bulk}}, L_{\mathrm{bulk}}]$ sit at distance $L_{\mathrm{bulk}} - 1$ (not $L_{\mathrm{bulk}}$) from an interior boundary; updating to `l_bulk = 20` with distance threshold `l_bulk - 1 = 19` certified in 13 s at $\gamma_b = 0.68$. Checking Check 4c caught interval dependency between $v_{+1}$ and $v_{-1}$ along $u_2$ at the inner boundary $u_2 = 0.006$; switching to an adaptive k-d tree with margin $10^{-5} \gg 4\delta_0 \approx 1.3 \times 10^{-8}$ certified globally across $Q$ in 1.8 s.

- **2026-12-25 05:35Z — Initial verification pass.**
  Checked every constant in Lemma 3.4 (factor $16 M_s^2 G_{\max} e^{\gamma_{s+1}(w_{\mathrm{core}} + 2)}$), Lemma 3.5 (tail mass and Courant--Fischer gap preservation), Lemma 3.6 (variational Hessian with explicit orthogonality residual), and all eight closed-induction thresholds (A)--(H) for $\mathcal{J}(s)$ ($s \ge 3$, $L_3 = 1037852$, $\gamma_\infty \ge 0.22$, $\nu_\infty \ge 23.5$). Verified `verify.py` in clean-room normal and `-O` modes (0 B stderr, byte-identical stdout, exit code `2` on extra arguments, ending in `VERIFIED`).

- **2026-12-25 06:10Z — Proof tightening and technical corrections.**
  Tightened the proof in `PROOF.md` to eliminate all boundary omissions and minor technical slips:
  1. Sharpened Lemma 3.5(2) via a direct completing-the-square argument on $W_L^-, W_R^+$, proving $\lambda_2(h_{[-L', L']}) \le \lambda_2(h_{[-L, L]}) + 4\tau^2 \Gamma_{\mathrm{w}}$ without $\tau'$ and matching the $2\eta_s$ gap-preservation bound in Theorem 5.2 and `verify.py` directly.
  2. Added explicit no-core branches before invoking Lemma 3.4: in Theorem 5.2 Step 2 at $s = 0$ for $\lvert 2r_0 \rvert \in \{2002, \dots, 2010\}$ (plus the short-wing embedding $W_R \subset [2r_0 + 2, 2r_0 + 42]$ for $0 < L_1 - 2r_0 \le 40$), and in Section 6.3 Subcase 2a for $L_s + (c_{\mathfrak{T}} - 1)L_{s-1} < \lvert 2k_0 \rvert \le 1.1 L_s$, together with the parity verification of $C \neq \emptyset$ for $s \ge 1$.
  3. Replaced the literal odd-site assignment $J_{2k+1} := J_{2k}$ in Section 6.2 with an adjacent even center $2k(m) \in \{m - 1, m + 1\}$ staying strictly outside $\mathfrak{T}_s^{\mathrm{GSV}}$ and inside $[-N_{s+1}, N_{s+1}]$ (preventing collision at $m = \pm(3N_s/2 + 1)$ when $4 \mid N_s$), and noted explicitly that $\operatorname{dist}(m, \partial J_m) \ge N_s - N_s^{1/2} - 1$ leaves `prop:localization` intact.
  4. Corrected five technical details: included the $(\alpha_1 \leftrightarrow \alpha_2)$-swapped chain $\tilde{h}_\nu$ and its one-site shift unitary equivalence in Section 1 and Lemma 2.1(4); corrected the transfer-matrix identity $\widetilde{A}_m(y, \widetilde{E}) = A_m(y, -\widetilde{E})$ in Section 2.2 and introduced $\widetilde{M}_{[a, b]}(y, E) = M_{[a, b]}(y, -E)$ throughout Section 6.1; symmetrized the Loewner matrix in Lemma 3.6; made the auxiliary margin $\tilde{\delta}_{s+1} = \frac{\nu_s}{16}\epsilon_{s+1}^2$ and standard resolvent identity explicit in Theorem 5.2 Step 2; and tightened Section 6.1/6.3 notation (Diophantine conversion $\lvert k \rvert_1 \le 2\lvert k \rvert_\infty$, Duarte--Klein Theorem 1.2 + Dini uniformity of $m_0$, strip width $3\rho/4$, sign $+f_{[b+2, b+2j]} = e_2 \wedge \widetilde{M}_{[b+1, b+2j]} e_2$, Duarte--Klein Lemmas 3.1--3.2, and renaming the resonance index to $k_0$).
  5. Re-ran `verify.py` in clean-room normal, `-O`, and `--extra` modes and confirmed exact match with `check_output.txt`.
