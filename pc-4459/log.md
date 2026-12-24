# Work Log — PC-4459

Problem: PC-4459 (PC-004459), *Large inner-binary eccentricity drift for arbitrary masses in the planar three-body problem*
URL: https://openrsi.foundation/openrsi-physics/#commons/p/PC-4459
Field: `nonlinear_dynamics / celestial-mechanics` | Type: `construction` | Tier: `research_frontier` | Evidence: `E2` | Verification: `expert` (no official checking program).
All timestamps are UTC. All paths are relative to the submission directory.

## 2026-12-23T23:38Z–23:43Z — Prior-Art and Collision Checks

- **2026-12-23T23:38:49Z — OpenRSI Physics Commons accepted solutions (`commons_contributions.json`):** HTTP HEAD returned `200`, `Content-Length: 14734703`, `Last-Modified: Wed, 23 Dec 2026 23:13:57 GMT`, `ETag: "6b2c55b5-e0d56f"` (3,306 solutions, matching an already-fetched snapshot of identical size and timestamp). Regex `\bPC-0*4459\b|2512\.02133|2302\.06973|2207\.14351|2612\.23487|2504\.09273|eccentricity drift`: 0 matches.
- **2026-12-23T23:38:49Z and 23:40:28Z — GitHub issues (`OpenRSI-Foundation/physics-commons`, `--state all`, read-only):**
  - `"PC-4459" OR "PC-004459"`: 0 hits.
  - `"2512.02133"`, `"2302.06973"`, `"2207.14351"`, `"2612.23487"`, `"2210.11311"`: 0 hits each.
  - `"eccentricity drift"`, `"planar three-body" eccentricity`, `"inner-binary" eccentricity`, `"three-body" "scattering map"`: 0 hits each.
  - `"Arnold diffusion" "three-body"`: 2 unrelated hits (`#5336` OPEN, `[New problem]` L4/L5 spatial CR3BP; `#5006` CLOSED, `[New problem]` Neptune–Triton–asteroid).
  - `"2504.09273"`: 1 unrelated hit (`#5006`).
  - `"Paradela"`: 2 unrelated hits (`#5728` OPEN, `[New problem]` Birkhoff 1927 escaping orbits; `#2730` CLOSED, `[Solution] PC-701` Lyapunov-unstable elliptic equilibrium).
  - `"three-body" "parabolic"`: 2 unrelated hits (`#5728`; `#5131` CLOSED, `[PC-7889]` Poynting balance).
  - No competing or unaccepted submission repository was opened.
- **2026-12-23T23:39Z — Zenodo API:**
  - Inspected all four 2026-12-15 records by Xijun Hu and Li Wu; all four treat the *restricted* three-body problem (massless third body, fixed primary eccentricity $e \in (0, 1)$), not inner-binary eccentricity drift in the full three-body problem:
    - `25247789` (DOI `10.5281/zenodo.25247789`, earlier version of arXiv:2612.23487v2): *Hyperbolic horseshoes in the planar elliptic restricted three-body problem for all positive primary masses and eccentricities $0 < e < 1$*.
    - `25247865` (DOI `10.5281/zenodo.25247865`): *Angular momentum growth, recurrence and positive metric entropy in the planar elliptic restricted three-body problem* (PDF downloaded and inspected).
    - `25247927` (DOI `10.5281/zenodo.25247927`): *Four-focus splitting and noncoplanar hyperbolic horseshoes in the spatial elliptic restricted three-body problem*.
    - `25247948` (DOI `10.5281/zenodo.25247948`): *Divergence of angular momentum along a noncoplanar orbit in the spatial elliptic restricted three-body problem*.
  - `("three-body" OR "3-body") AND eccentricity AND (diffusion OR drift OR parabolic)`: 20 total, all 20 titles checked (the 4 Hu–Wu records plus 16 unrelated, including `25578591` on the 3:1 Kirkwood gap).
  - `("three-body" OR "3-body") AND ("Arnold diffusion" OR "scattering map")`: 9 total, all unrelated.
  - `creators.name:"Hu, Xijun" AND ("three-body" OR "3-body")`: 4 (same 4). `creators.name:"Wu, Li" AND ("three-body" OR "3-body")`: 4 (same 4).
  - `"2512.02133" OR "2207.14351" OR "2302.06973" OR "2612.23487"`: 0. `creators.name:"Paradela, Jaime"`: 0. `"PC-4459" OR "PC-004459"`: 0.
- **2026-12-23T23:39Z — Palomar registry (`trust=all`, 4,099 results / 3,113 projects):** `Arnold diffusion` 0, `Paradela` 0, `Guardia` 0, `PC-4459` 0, `eccentricity three-body` 0, `three-body parabolic` 0, `three-body diffusion` 0, `eccentricity` 11 (all 11 checked; graph theory/blocks), `recent.json` (649,514 B) 0 matches.
- **2026-12-23T23:39Z — LeftToSolve:** `three-body` 21 (all 21 titles checked, unrelated), `eccentricity` 13 (all 13 checked, unrelated), `Arnold diffusion` 1 (`mo-69826`, unrelated), `Paradela` 0.
- **2026-12-23T23:39Z — AIRR index (7,832,717 B snapshot):** 7 keyword matches, all unrelated.
- **2026-12-23T23:39Z — mathpreprints.org:** 418 previously indexed IDs (2 unrelated Keplerian hits) diffed against live `sitemap.xml` (425 locs, 423 IDs; an initial regex omitted stripping relative URL prefixes and was corrected to match `\b[A-Z0-9]{5}\.[A-Z0-9]{5}\b`). The 5 new IDs (`DTJMF.RSSJK`, `FGCCZ.WNDZQ`, `MZHBT.JWKZG`, `QHGFB.WGTCC`, `WLWHW.CSJJW`) were fetched; 0 relevant hits.
- **2026-12-23T23:40Z — Hexagon and aiXiv:** Checked `robots.txt`, `sitemap.xml`, and domain-scoped web queries only (respecting `Disallow: /search` and not calling gated APIs). `hexagonmath.org/sitemap.xml` (6 sub-sitemaps; `2612-1.xml` has 1,725 numeric IDs up to `2612.06808v1`, 0 slug hits); `aixiv.online/sitemap.xml` (19,344 locs, 0 slug hits); web queries returned 0 relevant hits.
- **2026-12-23T23:39:26Z–23:42Z — arXiv (`arxiv.org/abs` and `arxiv.org/search`):** 20 queries covering Paradela, Xijun Hu, Li Wu, Guardia, Seara, Pau Martín, Kaloshin, Jinxin Xue, Capiński–Gidea, Féjoz–Guardia, Gorodetsky, Moeckel, and both `three-body` and `3-body` phrasing; 0 solutions of PC-4459. Additional abstracts checked: `2611.27429` (non-local ergodic measures), `2610.09966` (universal dynamics), `2610.25750` (Hausdorff dimension of oscillatory motions in Sitnikov/RPC3BP), and Dec 2026 Xijun Hu preprints (`2612.34775`, `2612.29027`, `2612.24429`, `2612.23487`, `2612.05960`). (Note: an automated web-query summary misattributed the authors of `2612.23487`; verified directly from `arxiv.org/abs/2612.23487` and its TeX source as Xijun Hu and Li Wu.)
- **2026-12-23T23:40Z — Semantic Scholar:** All 5 citing-paper queries (`2207.14351`, `2302.06973`, `2512.02133`, `2504.09273`, `2210.11311`) returned HTTP 429 (shared-IP rate limit; not bypassed). Coverage relied instead on arXiv, Crossref, Zenodo, and web queries.
- **2026-12-23T23:40Z–23:43Z — Crossref and primary-source inspection:**
  - `10.24033/asens.2632` (Guardia–Paradela–Seara, *Ann. Sci. Éc. Norm. Supér.*, issued 2025-12-18; arXiv:2302.06973v2): `filter=updates:` returned 0. arXiv TeX inspected; publisher PDF not opened.
  - `10.1007/s10240-024-00151-z` (Clarke–Féjoz–Guardia, *Publ. Math. IHÉS* 141, 1–98, issued 2025-06-07; arXiv:2210.11311v1): `filter=updates:` returned 0. arXiv abstract page inspected; publisher PDF not opened.
  - `10.1007/s00222-015-0591-y`: `filter=updates:` returned 0 (not cited in `proof.md`).
  - J. Paradela Díaz (2023) UPC dissertation PDF (2,553,628 B) inspected (title, §1.3.2, Ch. 6 §6.1–6.2, §6.5).
  - arXiv:2207.14351v1 (unrefereed; TeX inspected), arXiv:2512.02133v2 (unrefereed; TeX inspected, §1.2 and Theorem D), arXiv:2504.09273v3 (unrefereed; abstract inspected), arXiv:2612.23487v2 (unrefereed; TeX inspected), Zenodo `25247865` (unrefereed; PDF inspected, 537,700 B).

## 2026-12-23T23:45Z–2026-12-24T00:18Z — Exploratory Analysis and Abandoned Approaches

- **Abandoned approaches:**
  1. *Quadrupole/octupole Hansen-coefficient splitting:* Near the complex parabolic singularity $u \approx i$ with $1 - \operatorname{Im} u \sim J^{-1}$, one has $Y = O(1)$ while $Z \approx 2 M J^2$, so the multipole expansion diverges at $|Y| = |Q_j|$ and the true leading singularities are the two complex foci $y_j = -2 a_j e_+ e^{-i\alpha}$.
  2. *Fixing real $\vartheta_-$ in the inner region:* Causes $J y_j$ to jump by $O(J e^{-D})$ when $G_{2,-} - G_{2,+} = O(e^{-D})$ at the inner boundary. Replaced by Mode (C) fixing $\tilde\vartheta_- = \vartheta_- + i\log e(G_{1,-}/\mu_1)$.
  3. *Matching at $t = 0$ on a $(Y, Z, U)$ section:* Encounters $O(\log J)$ angular-momentum excursions in $b$ and $O(J^{-1})$ oscillations. Replaced by matching on the shifted radial-momentum section $w = \tau_0 + i v(y)$ at $Y \approx y + i T_0$.
  4. *Unbent $\psi$-contour near $\alpha = \pm\pi/2$:* Leaves $O(1/D)$ in $|Y - Q_j|^{-2}$ backreaction integrals. Replaced by $\psi = \xi + i\nu_{\mathrm{b}}\chi(t)\sin\xi$ (with $\nu_1 = \frac{1}{40}\mu e_{\min}$ in `proof.md`), bounding those terms by $O(J_0^{-1/4}(\log J_0)^3)$ in absolute value.
  5. *$O(1)$-strip secular interpolation:* Because full-three-body inner apsidal precession is $O(J^{-3})$, an $O(1)$ strip yields only $O(e^{-c J^3})$, which need not beat $e^{-M J^3/3}$. Replaced by wide-strip interpolation on $|\operatorname{Im}\alpha| \le \frac{1}{10}\log J_0$, giving $O(e^{-c_I J_0^3 \log J_0})$.
  6. *Real-time two-constants bound in $G_2$:* Because $G_1$ has only $O(1)$ analyticity radius, this reaches only $|G_2 - G_{2,0}| \le c/J^3$. Replaced by carrying $|G_2 - G_{2,0}| \le 1/J_0^2$ directly through the splitting upper bound and applying Montel's theorem.
- **Exploratory numerical sanity checks (not part of the proof; uncertified `DOP853` ODE integrations, $e = 0.6$, $T = 2.5$, 4-point DFT in $x_0$):**
  - Initial 8-ODE Levi-Civita run at $\mu = 0.5, m_2 = 3.0, D = 4, J = 160$ blew up (`max|arg| = 3.141`, branch-cut crossing) because $D = 4$ was too small ($D - (\eta + b_0) - 1.34 \approx 0.75$) and $\operatorname{Im}\psi$ grew in fictitious time $\sigma$. Resolved by taking $D$ sufficiently large and using $\psi$ as the independent variable (the 5-ODE).
  - $\mu = 0.5, m_2 = 1.0, \alpha = 0, D = 8$ ($2 a_0 \gamma_m F_0 \approx 0.6323$): $c_{\mathrm{num}}/c_{\mathrm{pred}}$ at $J = 80, 160, 320$ gave `0.83522+0.03335i`, `0.91268+0.01785i`, `0.95496+0.00920i`.
  - $\mu = 0.5, m_2 = 3.0, \alpha = 0, D = 10$ ($2 a_0 \gamma_m F_0 \approx 1.3413$): `0.75725+0.08320i`, `0.87148+0.04338i`, `0.93371+0.02232i`.
  - $\mu = 0.3, m_2 = 1.0, \alpha = 0, D = 8$ ($2 a_0 \gamma_m F_0 \approx 0.8298$): `0.73531+0.03073i`, `0.85211+0.01740i`, `0.92147+0.00922i`.
  - $\mu = 0.3, m_2 = 1.0, \alpha = \pi, D = 8$ ($2 a_1 \gamma_m F_1 \approx 0.5261$): `0.87192+0.04809i`, `0.93432+0.02518i`, `0.96666+0.01287i`.
  - 5-ODE bent contour ($\nu_1 = 0.05$; homotopy difference vs $\nu_1 = 0$ at $J = 80$: `1.17e-8`), $\alpha = \pi/2, D = 9, J = 160, 320, 640$:
    - $\mu = 0.3, m_2 = 1.0$: `|err|*e^D = 15.2641, 7.4939, 4.6240` (vs `|c_pred|*e^D = 79.6, 125.5, 122.1`); $J = 640$ ratio `0.98174-0.03317i`.
    - $\mu = 0.5, m_2 = 1.0$ (equal inner masses at transition angle): `|err|*e^D = 5.9779, 0.4640, 0.2828` (vs `29.0, 98.6, 95.7`); $J = 640$ ratio `1.00265-0.00131i`.

## 2026-12-24T00:18Z–01:12Z — Proof Drafting and Self-Audit Corrections

- Drafted `proof.md` (Sections 1–9, 781 lines, 92 numbered equations, 0 duplicate tags, 0 missing equation references, 0 unbalanced math delimiters).
- Key corrections made during drafting and self-audit:
  - Fixed $S_{\mathrm{Del}} = 2 L_1 e_{\mathrm{in}} \sin E$ (from missing factor of 2) and the sign $+S_{\mathrm{Del}}$ in $S_{\mathrm{tr}}$; added $\beta = -3/2$ and domain conditions in Lemma 2.2(1).
  - Unified $Y_0 \ge 100$ (and $Y_0 \ge 8 e^{2 C_{\mathrm{br}} + 1} + 100$ for the disk-gluing identification at $y = y_b$); clarified the $g_1$-weight $J_0 A + C_1 J_0^{-3}$ and explicit uniqueness ball in Proposition 3.2(3); renamed $Y_0, Z_0$ in Proposition 4.3 to $Y_{\mathrm{ref}}, Z_{\mathrm{ref}}$; avoided differentiating $d\ell/d\hat t$ in Lemma 4.2 averaging; added explicit $|H_2(r)| \le C\mathfrak{a}$ along $[r_-, r_+]$ in Lemma 3.4(2).
  - Derived the exact identity (5.14) for $dE_+^{\mathrm{reg}}/d\psi$ using $q_+' = E_+\sin\psi / \rho_\psi$ (canceling the $\Phi_0^2$ term identically); restricted the focal Poisson–Gaussian pass to $D \le d < J_0^{1/2}$ and defined active foci by $L - 2 p_j < J_0^{-1/3}$ so $|Y_{\mathrm{lin}}(t_k) - y_j| \le C J_0^{-1/4}$ holds uniformly for both active foci; raised the oscillatory-IBP derivative bound to $(\log J_0)^3$ to cover $((J_0 K_2)^2 E_+)'$.
  - Applied Schwarz reflection only after shifting Mode (C) to $w = 0$ and passing to the real-analytic Mode (R) splitting $h^{\mathrm{R}}$.
  - In Lemma 7.1(1), set $c_I = \frac{1}{64} c_R \log 4$ (so $2 c_I < \frac{1}{16} c_R \log 4$ absorbs polynomial factors) and bounded $r(z, p)/z^{N+1}$ via the maximum modulus principle. In Proposition 7.2, verified that the retention rule (7.9) uses zero-mean $\max f_0 \ge \frac{1}{2}|\widehat f_{0,1}|$ and $\min f_0 \le -\frac{1}{2}|\widehat f_{0,1}|$ (avoiding the $e^{3 Y_0 J_0}$ remainder in (4.5)), and recorded $|G' - G| = o(J_0^{-3}) \le 1/(2 J^2)$ in Step 3.
  - In Lemma 8.1(1), tightened the explicit $L_0 \ge 100$ inequalities ($w_{\mathrm{K}} < 1/10$, $b_{\mathrm{K}} > 89/100$, $r_{\mathrm{K}}''(0) > 79/100$); in Theorem 1.1, wrote $r = 1 + O(J_0^{-1} + L_{\min}^{-2/3}) \in [3/4, 5/4]$ and verified $e_2^2 - 1 = 2 \mathcal{H}_{\mathrm{K}} j^2$.
- 10-gram prose overlap check (excluding Section 9 References): 0 overlaps against arXiv:2612.23487v2, arXiv:2512.02133v2, arXiv:2207.14351v1, and Paradela (2023); 1 generic cross-sentence phrase overlap against Zenodo `25247865` (`arnold diffusion in the restricted planar elliptic three body problem`).

## 2026-12-24T01:13Z–01:17Z — Verification Replays and Final Collision Check

- **2026-12-24T01:13:31Z — Final live collision check:**
  - `commons_contributions.json` HTTP HEAD: `200`, `Content-Length: 14734703`, `Last-Modified: Wed, 23 Dec 2026 23:13:57 GMT`, `ETag: "6b2c55b5-e0d56f"` (unchanged from `2026-12-23T23:38:49Z`; 0 matches).
  - GitHub issues (`OpenRSI-Foundation/physics-commons`, `--state all`, read-only): `"PC-4459" OR "PC-004459"` returned `[]` (0 hits); `"2512.02133" OR "2612.23487" OR "eccentricity drift"` returned `[]` (0 hits).
- **2026-12-24T01:13:31Z — `verify.py` AST audit and first run:**
  - AST audit: 968 lines; imports `['flint', 'fractions', 'sympy', 'sys']`; 0 float/complex literals; 0 `assert` statements; 0 constant integer divisions or negative integer powers (replaced `rel_tol=2**(-100)` with `rel_tol=arb(2) ** (-100)` prior to running).
  - First run (17 s): sections `[01]`–`[07]` passed; section `[08]` raised `AttributeError` because `flint.acb` has no `indeterminate` attribute in `python-flint` 0.9.0. Replaced `acb.indeterminate()` with `acb("nan")` in `safe_sqrt` (keeping `z.sqrt(analytic=bool(analytic))`).
- **2026-12-24T01:15:42Z–01:16:58Z — Four sequential clean-directory replays (`env -i`, single-threaded, Python 3.13.18, SymPy 1.14.0, python-flint 0.9.0):**
  1. `python3 -W error -I -B verify.py` — exit 0, 17 s, stderr 0 B.
  2. `python3 -W error -I -B -O verify.py` — exit 0, 19 s, stderr 0 B.
  3. `PYTHONHASHSEED=11 python3 -W error -B -s -P -O verify.py` — exit 0, 20 s, stderr 0 B.
  4. `PYTHONHASHSEED=22 python3 -W error -B -s -P -O verify.py` — exit 0, 20 s, stderr 0 B.
  - All 4 outputs are byte-identical (`cmp` passed; SHA-256 `a875a44d288eb73e8b5a76c8eb5b17b6e5f14b4266135e8fed43338968cb9705`), saved verbatim to `check_output.txt`. Result: `ALL 203 CHECKS PASSED`.
  - Certified `2*a_j*gamma_m*F_j` enclosures (matching the exploratory values above):
    - `mu=1/2, m2=1, e=3/5, j=0`: `[0.632292604774 +/- 3.30e-13]`
    - `mu=1/2, m2=3, e=3/5, j=0`: `[1.34129516559 +/- 1.30e-12]`
    - `mu=3/10, m2=1, e=3/5, j=0`: `[0.829818689319 +/- 2.06e-13]`
    - `mu=3/10, m2=1, e=3/5, j=1`: `[0.526107628214 +/- 4.76e-13]`
- **Cross-reference and metadata check:** 24 theorem-like environments (0 missing references), 28 sections/subsections (0 missing references), 92 equation tags (0 duplicates, 0 missing references), 8 cited references (all cited in text), 0 trailing punctuation on bare URLs across all submission files, `issue_draft.md` `Result:` body 1,337 characters (1,345 full line), 4 explicit placeholders, and 2 verbatim unchecked consent boxes.

## 2026-12-24T02:15Z–02:29Z — Revision Pass and Re-Verification

- **2026-12-24T02:15:10Z — Refreshed live collision check (no `arxiv.org` requests were made during this revision; previously cached primary sources were used):**
  - `commons_contributions.json` HTTP HEAD: `200`, `Content-Length: 14908764`, `Last-Modified: Thu, 24 Dec 2026 01:19:14 GMT`, `ETag: "6b2c7312-e37d5c"`. Fetched snapshot (`14,908,764` B, `3,319` solutions, SHA-256 `0693c13235529e6fdec0cf58519a097a190d963d942f52f75a58384b3e1e564d`); case-insensitive regex `\bPC-0*4459\b|2512\.02133|2302\.06973|2207\.14351|2210\.11311|2504\.09273|2612\.23487|25247865|25247789|eccentricity drift|Xijun Hu`: 0 matches.
  - GitHub issues (`OpenRSI-Foundation/physics-commons`, `--state all`, read-only): `"PC-4459" OR "PC-004459"` returned `[]` (0 hits); `"2512.02133" OR "2612.23487" OR "25247865" OR "eccentricity drift"` returned `[]` (0 hits); `"Paradela"` returned 3 unrelated hits (`#5728` OPEN, Birkhoff 1927; `#5336` OPEN, L4/L5 spatial CR3BP; `#2730` CLOSED, `[Solution] PC-701`). No competing or unaccepted submission repository was opened.
- **Revisions following independent review (Theorem 1.1 and `Claim: full solution` unchanged):**
  - `proof.md` (now 782 lines, 92 numbered equations):
    - Corrected the second remainder in Lemma 7.1(3), eq. (7.5), from $O(J_0^4 \mathcal{M}^2)$ to $O(J_0^5 \mathcal{M}^2)$ (accounting for $|\tilde K_{G_2 G_2}||G_+ - G_0^+| = O(J_0^5 \mathcal{M}^2)$), and noted that $|I_\alpha| \le C J_0^{-2}$ absorbs $I_\alpha \cdot O(J_0^5 \mathcal{M}^2)$ into $O(J_0^3 \mathcal{M}^2)$ in eq. (7.6).
    - Added the missing branch-cut domain condition $\operatorname{Re} Y > 0$ or $|\operatorname{Im} Y| > 2 |E_{+,0}|$ before eq. (2.21), $\operatorname{Re} Y > 0$ or $|\operatorname{Im} Y| > |E_{+,0}| \max\{2, |\varphi(\psi)|\}$ (and $> 2 |E_{+,0}|$ for $F_{E_+}(Y)$) in Lemma 2.2(3), and $\operatorname{Re}\lambda > 0$ or $|\operatorname{Im}\lambda| > 2 |E_{+,*}|$ for $G_W(\lambda) = O(|\lambda|^{-5/2})$ in Lemma 4.2.
    - Moved $J_0 \ge 16$ from Lemma 5.2(2) into the preamble of Lemma 5.2.
    - Strengthened backward-induction condition (iii) in the proof of Theorem 1.1 to the strict inequality $|p_k^\infty(s_0^*, \dots, s_{j-1}^*, s_j, \dots, s_k) - p_k^*| < J_0^{-3}$ for all $k \in \{j, \dots, K\}$ and $(s_j, \dots, s_k) \in \prod_{i=j}^k [s_i^* - \varepsilon_i, s_i^* + \varepsilon_i]$, specifying the product distance on $\mathbb{T} \times \mathbb{R}$.
    - Replaced the off-center Cauchy-disk step in Proposition 3.2(1) with a segment-integrated Cauchy estimate at $\zeta = 0$ centered at $X_t = (1 - t) X_1 + t X_2$ for distinct $X_1, X_2$ and $t \in [0, 1]$ (with $M_0 = \max\{16 C_2, 1, \sqrt{2}/m_2\}$ so $|k| \le 2 M_0 \mathfrak{a}$), and referenced the same segment-integrated estimate in Proposition 3.2(3) and Proposition 8.2 Step 1 (with $M_0 = \max\{8 C_2, 1\}$).
    - Minor precision and formatting fixes: replaced all 18 occurrences of `\mathscr{E}` with `\mathcal{E}` for vanilla AMS-LaTeX compatibility; clarified the real-argument lift of $E$, the $H = H_0$ condition for $c_s$ in eq. (2.13), $b_{+,0} := (\Theta - m_2 J_0)/\mu_1$ and $|\delta G| \le 1/J_0^2$ in Lemma 4.2, the branch-safe closed form of $\Psi_W$, and the primitive vs. differential cancellation of $\pm E_{+,*}\langle\varphi^2\rangle \lambda^{-1/2}$; renamed the bootstrap endpoint in Proposition 5.3 to $t_{\mathrm{b}}$ (noting $2\pi$-periodicity of $F(t, \sigma)$ in $\sigma$), added $Y - a_j q_+ \neq 0$ and $|\arg(Y - a_j q_+)| \le 7\pi/8$ to eq. (5.16) (strictly improved to $|d_j| \ge c_{\mathrm{b}} D / J_0 > 0$ and $|\arg d_j| < 3\pi/4$), wrote $\nu_{\mathrm{b}}\chi \equiv \nu_{\mathrm{b}}\chi_j$, noted the $\nu_0$-dependence of $r_{\mathrm{br}}$ ($|\operatorname{Im}\ell(\psi)| \le 6\nu_0$ and $\mathcal{D}_{\mathrm{Del}}$ lift of $E$), and separated $C_e$ from $C_\theta$ in Section 6.1 and Proposition 6.1; removed trailing spaces on line 3, fixed $e(G_{1,-}/\mu_1)$ and noted $O(J^{-1/4}(\log J)^3)$ integration-by-parts remainders in Section 1.2, updated $T_0 = 8 Y_0 \ge 800$, disambiguated Fourier modes $H_n(v)$ from $H_0, H_1, H_2$, noted holomorphy of $F_z^j$ on $\operatorname{int} D(\frac{1}{2}\sigma_0 + \frac{1}{8}, \frac{1}{2}\rho_0 + \frac{1}{32}\rho_0)$ in Lemma 7.1(1), and intersected the $T$-interval in Proposition 8.2 Step 1 with $[2\Omega L_*, \infty)$; matched the UPC title-page spelling `T. M-Seara Alonso` in `[Par23]` and switched all 6 arXiv links to versioned `vN` URLs.
  - `verify.py` (now 1,034 lines, pure ASCII): simplified `require_zero` to `require(expr is sp.S.Zero, msg)` (adding negative self-tests on `0` and `sp.nan`); checked nonzero denominators modulo $\sin^2\psi + \cos^2\psi - 1$ in `mod_circle`; added $\dot q_\pm$ Delaunay velocity reconstruction checks, the branch-safe $\Psi_W$ derivative and $\Psi_W(0) = 0$ checks, Lemma 8.1's exact Wronskian $z_{\mathrm{K}} g_{\mathrm{K}}' - z_{\mathrm{K}}' g_{\mathrm{K}} = 1$ (with nonzero-denominator check), $J_0 \ge 16$ bounds, updated $\arctan(1/799) < 1/50$, and eqs. (7.5)–(7.7) remainder-exponent checks; changed `HK` to `real=True`; softened `"All explicit"` to `"Explicit"`; switched `safe_sqrt` to `acb("nan", "nan")`; added a certified `acb.integral` check of eq. (2.27) at both sample points; tightened the four `2*a_j*gamma_m*F_j` checks to 10-digit rational brackets; corrected the eq. (5.8) tail comment to describe the direct integral-test bound from `K_cut - 1`; and removed 30 redundant `bool()` wrappers (leaving only `bool(analytic)` at line 915).
  - `README.md` and `issue_draft.md`: documented Python 3.11+ (for `-P`), tested versions (Python 3.13.18, SymPy 1.14.0, `python-flint` 0.9.0), that line 2 of `check_output.txt` records those versions, and approximate runtime/RSS; switched all 6 arXiv links in both files to versioned `vN` URLs; replaced the em-dash on line 3 of `issue_draft.md` with ASCII `-` (now pure ASCII) and inserted `for some t_0 < t_1` in `Result:` (1,356 characters / 1,356 bytes; 1,364 full line).
- **2026-12-24T02:21:58Z–02:24:28Z — `verify.py` AST check and five sequential clean-directory replays (`env -i`, single-threaded, Python 3.13.18, SymPy 1.14.0, python-flint 0.9.0):**
  - AST check: parses under Python 3.10 and 3.13 grammars; 1,034 lines, pure ASCII; imports `['flint', 'fractions', 'sympy', 'sys']`; 0 float/complex literals; 0 `assert` statements; 0 constant integer divisions or negative integer powers; 1 `bool()` call (line 915, `bool(analytic)`).
  1. `python3 -W error -I -B verify.py` — exit 0, 25.35 s, max RSS 87,824 KB, stderr 0 B.
  2. `python3 -W error -I -B -O verify.py` — exit 0, 31.48 s, max RSS 92,528 KB, stderr 0 B.
  3. `python3 -W default -I -B -O verify.py` — exit 0, 32.25 s, max RSS 93,224 KB, stderr 0 B.
  4. `PYTHONHASHSEED=11 python3 -W error -B -s -P -O verify.py` — exit 0, 30.15 s, max RSS 93,016 KB, stderr 0 B.
  5. `PYTHONHASHSEED=22 python3 -W error -B -s -P -O verify.py` — exit 0, 29.97 s, max RSS 92,076 KB, stderr 0 B.
  - Each run left only `verify.py` in the clean directory. All 5 outputs are byte-identical (`cmp` passed; 15 lines, 1,059 B, SHA-256 `2aa607ff2e2e409da5cb879ac5655e450b146970012d40380cb1de125e43724d`), saved verbatim to `check_output.txt`. Result: `ALL 227 CHECKS PASSED`.
- **Structural, LaTeX, and 10-gram overlap checks:**
  - `proof.md`: 24 theorem-like environments (0 missing references), 28 sections/subsections (0 missing internal references; external section citations are `[Par23, §1.3.2]` and `[GP26, §1.2]`), 92 unique equation tags (0 duplicates, 0 missing references), 8 cited references (all cited in text), 0 `\mathscr` occurrences, 18 `\mathcal{E}` occurrences, 0 trailing whitespace, 0 unbalanced math spans (171 display, 4,154 inline).
  - Vanilla AMS-LaTeX `pdflatex` check (`amsmath`, `amssymb`, `amsthm` only, without `mathrsfs`) on all extracted math spans of `proof.md` (171 display, 4,154 inline), `README.md` (61 inline), and `issue_draft.md` (0): exit 0, 110 pages, 0 errors, 0 missing characters; on `log.md` (170 inline): exit 0, 4 pages, 0 errors, 0 missing characters.
  - Math-stripped 10-gram prose overlap of `proof.md` (excluding Section 9 References; 9,831 tokens, 9,815 unique 10-grams) against all 6 cached primary sources: 0 overlaps against arXiv:2612.23487v2, arXiv:2512.02133v2, arXiv:2302.06973v2, arXiv:2207.14351v1 (11 `.tex` files), and Paradela (2023); 1 generic cross-sentence phrase overlap against Zenodo `25247865` (`arnold diffusion in the restricted planar elliptic three body problem`).
