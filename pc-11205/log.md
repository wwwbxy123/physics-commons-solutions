# Work Log — PC-11205

All timestamps are UTC. All paths are relative.

## 2026-12-23T13:48Z–14:02Z — Problem Reading and Prior-Art Search

- Read the authoritative statement of PC-11205 (PC-011205), "Weak existence for two-dimensional deep gravity water waves at scaling regularity" (`research_frontier`, E2, `verification: expert`, `status: open`, no milestones).
- Checked Physics Commons `commons_contributions.json` snapshot (3,015 accepted solutions): 0 hits for PC-11205; 3 hits for water/gravity waves, all on Stokes-wave instability (issues #2836 and #4254 for PC-13675; #4281 for PC-13674).
- Checked cached Physics Commons issue snapshots: 0 hits for PC-11205, `1806.08443`, `1910.05323`; 2 unrelated hits for rotating annular gravity waves (#1981 and its solution).
- Checked AIRR index (2,807 entries): 0 hits for `water wave`, `gravity wave`, `11205`, `alazard`, `ifrim`, `tataru`, `1806.08443`, `1910.05323`, `2010.09117`.
- Checked `mathpreprints.org` (cached author index, 2,219,301 bytes, and live `sitemap.xml`, 38,461 bytes): 0 relevant hits (3 unrelated `free-boundary` entries, 1 Koch–Tataru 3D Navier–Stokes entry, 0 sitemap hits).
- Queried Palomar full-registry API (`trust=all`, no `limit`) and `recent.json` (200 entries) at 2026-12-23T13:49:18Z:
  - `water waves`: 0; `gravity waves`: 0; `gravity wave`: 0; `Alazard`: 0; `Ifrim`: 0; `Tataru`: 0; `11205`: 0.
  - `water wave`: 1 unrelated (`PALOMAR-2026-12-19-000328`, broadband water-filling).
  - `free boundary Euler`: 3 unrelated (`PALOMAR-2026-12-23-000155`, `PALOMAR-2026-12-22-000127`, `PALOMAR-2026-12-20-000070`).
  - `recent.json`: 0 hits.
- Queried Zenodo API (2026-12-23T13:49Z–14:09Z):
  - `"1806.08443"`: 0; `"1910.05323"`: 0; `"PC-11205"`: 0; `"Alazard" AND "Ifrim" AND "Tataru"`: 0.
  - `"water waves" AND scaling AND (regularity OR Sobolev OR weak OR critical)`: 1 unrelated (24698367).
  - `"water waves" AND ("ill-posedness" OR "non-existence" OR "norm inflation")`: 0.
  - `"water waves" AND "weak solutions"`: 1 unrelated (21757749, Navier–Zakharov package).
  - `"gravity water waves" AND (overturning OR scaling OR "low regularity")`: 0.
  - `"2010.09117"` (and unquoted `2010.09117`): timed out on 3 attempts (read timeout).
- Queried Hexagon (`hexagonmath.org/search`): `water waves` 0 works; `gravity waves` 0 works.
- Queried LeftToSolve (`lefttosolve.com/api/problems`): `water waves` 3 unrelated (`arxiv-2001.10447`, `arxiv-2010.10766`, `mo-301154`); `gravity waves` 2 unrelated (same first two).
- Queried aiXiv (`aixiv.online/search`) for `water waves scaling regularity`, `gravity water waves weak existence`, `water waves ill-posedness`, `Alazard Ifrim Tataru`, `PC-11205`, and `water waves`: inspected top results (Stokes waves, Nekrasov equation, capillary self-similar waves `aiXiv:2611.02663`, obstacle scattering `aiXiv:2611.01131`, etc.); 0 relevant to 2D deep gravity water-wave weak existence or non-existence at scaling.
- Queried OpenAlex citing works (2026-12-23T13:50:30Z): `W2950851604` (`1806.08443`, 16), `W4404041322` (`1910.05323`, 32), `W3093237945` (`2010.09117`, 24); 63 unique citing works total. Inspected titles and relevant abstracts, including `2612.25542` (Wu), `2611.36584` (Ifrim–Pineau–Tataru, $n \ge 3$), `2610.03091`, `10.1215/00127094-2025-0063` (Córdoba–Enciso–Grubic, angle-crested), `2309.05625` (Ifrim–Pineau–Tataru–Taylor, enhanced uniqueness), `2503.22142` (Su–Wang), `2410.05201` (Wan, gravity-capillary), and `2301.04599` (Agrawal, uniform-in-gravity estimates). None resolves 2D deep gravity water-wave weak existence at scaling.
- Queried `arxiv.org/search` across queries covering ill-posedness, weak solutions, low regularity, good unknown, Alinhac, norm inflation, overturning, turning, non-existence, weak-strong uniqueness, relative energy, Craig–Sulem, and critical Muskat. No prior proof of weak non-existence for the stated class or of 2D scaling-critical weak existence was found.
- Opened and checked exact section/theorem numbers in source files:
  - `arXiv:1806.08443v1` (2018; *Amer. J. Math.* 2022, DOI `10.1353/ajm.2022.0013`): §1.2 eq. (1.4), §1.3 eqs. (1.5)–(1.6) and scaling, §1.4 opening remark and Alinhac good unknown, §1.5 control norm $X$, §1.6 Theorem 1.1 and Remark 1.4.
  - `arXiv:1910.05323v3` (2019; v3 2023; *Ann. Inst. H. Poincaré C* 2024, DOI `10.4171/aihpc/142`): §1.2, §1.4 Theorem 3.
  - `arXiv:2009.11513v2` (2020; v2 2021; *Ann. Inst. H. Poincaré C* 2022, DOI `10.4171/aihpc/21`): abstract/metadata.
  - `arXiv:2010.09117v2` (2020; v2 2021): §1, §3 Theorem 3.1.
  - `arXiv:1212.0626v2` (*Invent. Math.* 198 (2014), 71–163): §1.4 Theorem 1.2 (verified counter: Remark 1.1 shares the theorem counter).
  - `arXiv:2611.36584v1` (2026): abstract, §1.4–1.5.

## 2026-12-23T14:02Z–14:15Z — Exploration of Candidate Disproof Routes

- **Attempt 1 (vertical tangent + linear shear, rejected):** Tested $\eta_0(x) = \varepsilon \chi(x) x |\log|x||^{1/4}$ with $\varphi_0(x, y) = -M x y + O(|z|^3)$. Overturning at scale $r$ requires $t \sim (M \varepsilon |\log r|^{1/4})^{-1}$, so $h = \eta_0(r) \sim r |\log r|^{1/4} \ll g t^2$; gravitational pressure-gradient variation across the slightly curved nearly vertical wall scales like $g |\log h|^{-5/4}$ and flattens the interface with displacement $\sim g t^2 |\log h|^{-5/4} \gg M h t$, and the $C^{1/2}$ velocity oscillation $K h^{1/2}$ of a scaling-class weak solution also dominates $M h$.
- **Attempt 2 (vertical tangent + lacunary $C^{1/2}$ velocity at scale $h_k$):** Keeping $\psi_{0,k} \in \dot H^2_x$ along a wall of slope $L_k$ suppresses the velocity amplitude by $L_k^{-3/2}$ (because $\|\psi_0(\cdot / L_k)\|_{\dot H^2_y} = L_k^{-3/2} \|\psi_0\|_{\dot H^2_x}$), so without suppressing the local Taylor coefficient $-\partial_n P$ (e.g., via a gentle crest increasing $|Z'|$), the overturning time $S \sim \varepsilon^{-1} L_k^{1/2} h_k^{1/2}$ exceeds the local gravitational period $h_k^{1/2}$. Also noted that $\psi_0(x) = V_0 x$ gives constant $\nabla \varphi_0 = (V_0, 0)$ (no overturning). Recorded the gentle-crest + relative-energy route (using `arXiv:2301.04599v4`, accepted in *Analysis & PDE*) and the $\psi_0 = 0$ + relative-energy route as separate, more elaborate avenues that are not needed for the exact stated question.
- **Attempt 3 (Alinhac good-unknown mismatch, $\psi_0 = 0$ short-time test):** For $\psi_0 = 0$ and $\eta_0 = \eta_{\mathrm{low}} + \eta_{\mathrm{high}}$, $B(t) \sim b t$, so $\|b t P_N \eta_0\|_{\dot H^2} \sim b t N^{1/2} c_N$ requires $t \gg N^{-1/2}$, where a single-step short-time bound from $t = 0$ does not freeze $\eta(t)$ at frequency $N$.
- **Attempt 4 (Alinhac good-unknown mismatch, smooth $\psi_0$ with $\Phi_{0,y} > 0$, succeeded):** Taking $\eta_{0,k}(x) = a_k \chi(x - x_k)(\cos(N_k(x - x_k)) - 1) \le 0$ at $x_k = 2^{N_k}$ ($N_k = 2^k$, $a_k = \varepsilon N_k^{-38/25}$) and $\psi_0(x) = \sum_{j \ge 1} \varepsilon j^{-2} (1 + (x - x_j)^2)^{-1}$ yields $\partial_t \psi \approx -\Phi_{0,y}^2 N_k a_k \cos(N_k(x - x_k))$ already on the timescale $\tau_k = N_k^{-7/5} \ll N_k^{-1}$. To handle arbitrary (possibly non-Lipschitz, arbitrarily large $K$) weak solutions in $L^\infty_t(H^{3/2} \times (\dot H^{1/2} \cap \dot H^2))$:
  - Built an explicit $C^2$ quasiconformal flattening $\Phi = S_M \circ \tilde\Phi : \mathbb{H}_- \to \Omega_\eta$ of dilatation $Q = \frac{5}{3} M$ using $\kappa(u) = \frac{35}{32}(1 - u^2)^3 \mathbf{1}_{|u|<1}$ and vertical scaling $M \ge 100(1 + [\eta']_{\dot H^{1/2}})$ (no external quasiconformal theorem needed).
  - Derived uniform $H^{1/3}$ bounds on $G(\eta_n)\psi_n$ and $\mathcal{N}(\eta_n, \psi_n)$ via the conformal map $Z$, Poisson-kernel control at depth $H_0 = 4(1 + K')$, Hausdorff–Young exponential integrability, an even-integer M. Riesz bound, and the finite-difference exponent chain $1/2 \to 9/20 \to 17/40 \to 2/5 \to 3/8 \to 29/80 \to 7/20 > 1/3$.
  - Obtained $\|\eta(t) - \eta_0\|_{H^{1/2}} \le C t^{6/7}$, $\|\eta(t) - \eta_0\|_{L^\infty} \le C t^{57/70}$, $\|\eta(t) - \eta_0\|_{H^1} \le C t^{3/7}$, and $\|r(t)\|_{H^{1/2}} \le C t^{9/10}$, plus automatic identification $\tilde\eta(0) = \eta_0$ from the Euler momentum identity using $\zeta = f(x) y \rho(y)$ and isolated zeros of $\psi_0'$.
  - Compared $\varphi(t)$ directly with $U_k = \Phi_0 + u_k$ on $\Omega(t) \subset \{y < N_k^{-1}\}$ using boundary hole-filling ($\Lambda_Q = 16 \pi^2 Q^2$) for the far-field part (decoupling other bumps at distance $\ge 3 R_k = \frac{3}{4} 2^{N_k}$), giving $\|\nabla(\varphi(t) - U_k)\|_{L^2(\Omega(t) \cap B_1(x_k, 0))} \le C N_k^{-29/25}$.
  - All integrand errors are bounded by $C N_k^{-33/50}$ against signal $-\frac{9}{32} \varepsilon^3 k^{-4} N_k^{-13/25}$ (margin $+7/50$); integrating against $\theta_k(t) = \sigma(t/\tau_k)$ gives forcing $\ge \frac{1}{8} \varepsilon^3 k^{-4} N_k^{-48/25}$ vs. LHS $\le 2 K \|\chi_0\|_{L^2} N_k^{-2}$ (margin $+2/25$).

## 2026-12-23T14:15Z–14:40Z — Self-Audit, Fixes, and Exact Verification

- Caught and corrected during drafting/verification:
  1. Sign of the harmonic barrier for the upward vertical ray $\{x_0 + i y : y \ge \eta_n(x_0)\}$: changed $-i(z - z_0)$ to $+i(z - z_0)$ so $i(i t) = -t \in (-\infty, 0]$.
  2. Sign of $\Phi_*$: verified $\Re(-i / (z - i)) = (1 - y) / (x^2 + (1 - y)^2)$.
  3. Theorem counter in `arXiv:1212.0626v2`: Theorem 1.2 (not 1.1), since Remark 1.1 precedes it.
  4. Schwarz-reflection univalence in Lemma 3.2 Step 1: chose $L'$ so $|Z_0(\zeta)| > L + \|\eta\|_{L^\infty}$ for $|\zeta| > L'$, guaranteeing $\Im Z_0(\zeta) < 0$ on $\{|\zeta| > L'\} \cap \mathbb{H}_-$.
  5. Replaced structural SymPy equality checks in `verify.py` with `sp.simplify(a - b) == 0`, and replaced transcendental `pi` and `e` comparisons with exact Dalzell-integral ($\pi < 22/7$) and 8-term Leibniz ($\pi > 3$) rational checks plus $(4/3)^2 < 2 < e$.
  6. Clarified nontangential-trace wording, measurability of $\mathbf{1}_{\Omega(t)}$ and $\mathbf{1}_{\Omega(t)} \nabla \varphi$, $C^2(\overline{\Omega_\eta} \cap \operatorname{supp} w)$ in (3.1), mean-value-property convergence of $\varphi_n(z) \to \varphi(z)$, and monotonicity $D_{\gamma_1} \le D_{\gamma_2}$.
- At 2026-12-23T14:39:26Z, ran `python3 -I -B verify.py` and `python3 -I -B -O verify.py` from a clean temporary copy directory; verified exit code 0 and byte-identical output saved to `check_output.txt` (all 4 check groups passed, including both negative controls).
- At 2026-12-23T14:39Z, ran a single read-only GitHub issue search on `OpenRSI-Foundation/physics-commons` for `"PC-11205"`: `total_count = 0`.
