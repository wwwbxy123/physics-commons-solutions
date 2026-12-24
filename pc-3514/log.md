# Work Log — PC-3514 (PC-003514)

All timestamps are in UTC. All paths are relative to the submission package directory.

## 2026-12-23T23:46Z — Problem intake

- Reviewed the authoritative statement of PC-3514 ("Strong precompactness of generic finite-enstrophy 2D Euler orbits") at https://openrsi.foundation/openrsi-physics/#commons/p/PC-3514 — `conjecture`, `research_frontier`, `E2`, `open`, `verification: expert`, no milestones, no checking program.
- Noted the catalog entry point ("Adapt the known generic growth result for smoother data to show loss of strong compactness in a slightly stronger topology first") and the settled part pointing to Alazard–Rimah Said arXiv:2603.13079v2 (fetched directly from arXiv rather than the third-party mirror URL in the catalog).

## 2026-12-23T23:47Z – 2026-12-24T00:18Z — Prior-art and collision checks

- **Physics Commons contributions:** Checked `HEAD` on https://openrsi.foundation/openrsi-physics/data/commons_contributions.json (HTTP 200, 14,734,703 bytes, 3,306 solutions, last-modified 2026-12-23T23:13:53Z) and scanned the matching snapshot for `\bPC-0*3514\b|2604\.14100|2603\.13079|galeati|precompact`. Only hit: unrelated accepted solution `#1867` (PC-5422). Zero collisions on PC-3514.
- **GitHub (`OpenRSI-Foundation/physics-commons`, read-only `gh issue list --state all --limit 50`):**
  - `"PC-3514" OR "PC-003514"`: 0 hits.
  - `"2604.14100"`: 0 hits.
  - `"2603.13079"`: 0 hits.
  - `precompactness Euler`: 0 hits.
  - `enstrophy generic Euler`: 0 hits.
  - `Galeati Euler`: 1 unrelated hit (`#672`, PC-952).
  - `"finite-enstrophy" Euler`: 1 unrelated hit (`#5589`, PC-10079; not opened).
  - Also scanned a snapshot of 5,886 repository issues: 0 matches for PC-3514 / 2604.14100 / 2603.13079 / Galeati / precompact.
- **AIRR index:** Checked snapshots of 2,897 and 2,942 items: 0 hits.
- **mathpreprints.org:** Checked index snapshots (0 hits) and live sitemap https://mathpreprints.org/sitemap.xml (425 URLs). Fetched all 5 newly listed IDs (`WLWHW.CSJJW`, `QHGFB.WGTCC`, `MZHBT.JWKZG`, `DTJMF.RSSJK`, `FGCCZ.WNDZQ`; all HTTP 200): all unrelated.
- **Palomar registry:** Checked `recent.json` (200 entries, 0 hits) and queries `Euler+precompactness` (0), `Galeati` (0), `Euler+enstrophy` (0), `Euler+generic` (2 unrelated: `PALOMAR-2026-12-06-000052`, `PALOMAR-2026-12-05-000062`).
- **Zenodo:** `Euler AND precompactness` (1 unrelated: `20092201`), `Galeati AND Euler` (0), `Euler AND enstrophy AND generic` (0), `2604.14100` (0).
- **LeftToSolve:** `Galeati` (0), `enstrophy` (1 unrelated: `arxiv-2611.12862`, 3D Navier–Stokes), `Euler precompactness` (30 results, all unrelated).
- **Hexagon and aiXiv:** Checked public sitemaps (Hexagon index: 6 entries, December shards: 4,919 and 1,725 entries; aiXiv: 19,344 entries; 0 keyword hits) and domain-restricted web searches (respecting `robots.txt`; did not access `/search` or gated API endpoints): 0 overlaps.
- **OpenAlex citing-paper lists:**
  - `2604.14100` (`W7154568268`, 5 citers, all 2026): `2612.15191` (SQG), `2612.10078` (power-law vortex), `2608.29721` (vortex-wave uniqueness), `2608.05931` (random Hölder velocity), `2604.19732` (gSQG).
  - `2603.13079` (`W7136679804`, 7 citers, all 2026): `2611.11705` (double-exponential growth on $\mathbb{R}^2$), `2611.09444` (isolated unstable equilibria on annuli), `2608.16755` (3-fold scale-invariant), `2605.31541` (half-plane linear filamentation for nonnegative compactly supported data), `2604.14100`, `2604.08343` (water waves), `2603.20065` (infinite channel Yudovich).
- **arXiv web searches and Crossref:** Searched `precompact+Euler` (9), `Galeati+Euler` (9), `generic+2D+Euler` (25, top 12 inspected), `Sverak+Euler+vorticity` (6), `enstrophy+generic+Euler` (25, top 12 inspected), `Baire+Euler+vorticity` (2: `2612.23978`, `2307.04214`), `"inviscid damping"+torus+Euler` (4), `"2D Euler"+"ill-posedness"+Sobolev` (3: `2510.20773`, `2409.19418`, `1908.11043`), `2D+Euler+half-plane+vorticity+large+time` (1: `physics/0206094`), plus Crossref keyword queries (10 each, unrelated). Zero scoops.
- **Primary sources read:** Full LaTeX sources of arXiv:2604.14100v1 (1,136 lines + bibliography) and arXiv:2603.13079v2 (body and appendix), plus relevant sections of arXiv:2511.16254 and arXiv:physics/0206094.

## 2026-12-24T00:00Z – 2026-12-24T00:35Z — Mathematical exploration and discarded approaches

Approaches attempted and ruled out for the full conjecture:
1. **Globally uniform threshold $\|P_{>N}\omega_t\|_{L^2} > c\|\omega_0\|_{L^2}$ on $\mathbb{T}^2$:** False near nonzero first Laplacian eigenfunctions; conservation of $\|\omega\|_{L^2}^2 - \|u\|_{L^2}^2$ yields $\|P_{>1}\omega_t\|_{L^2} \le \sqrt{2}\,\|P_{>1}\omega_0\|_{L^2}$ (retained as Theorem 1(d)).
2. **Passive-scalar $L^2$ mixing from $\|u(t) - u_*\|_{H^1} < \varepsilon$ alone:** Ruled out; a kicked-rotor perturbation $\tilde\psi(t, x, y) = \tau^{-1} V(x) \sum_n \chi(t - n\tau)$ is $O(\tau^{-1})$ in $L^\infty_t C^k_x$ yet produces standard-map dynamics with elliptic islands.
3. **Finite-time ill-posedness perturbations for $H^1$ non-precompactness:** Blocked by quantitative $H^1$ weak–strong stability around smooth data (Lemma 2.1(3)–(4)), which forces $T \to +\infty$ as $\delta \downarrow 0$.
4. **Full-plane $\mathbb{R}^2$ Galilean boost $u_L(x) = (\delta/L) U(x/L)$:** Works in $\dot H^1_\sigma$, but in $H^1_\sigma(\mathbb{R}^2)$ finite energy gives $\|u_L\|_{L^2} \ge \sqrt{\pi}|V|L$, forcing $T \sim R L / \delta \to \infty$ so Grönwall does not close; moreover, the Chaplygin vortex with swirl stays stationary in an arbitrarily weak uniform stream $(-V, 0)$ (recorded in Section 6.2).
5. **Full-plane $\mathbb{R}^2$ Lamb-dipole open ball:** Obstructed by asymmetric perturbations breaking equal-and-opposite circulation; nonlinear stability results inspected ([ACJQ26], [CJY24]) rely on reflection symmetry.
6. **Full sign-changing $H^1_{\sigma, \mathrm{odd}}(\mathbb{R}^2)$ residuality via circulation/Casimirs alone:** Blocked because $\int_{\mathbb{R}^2_+} \omega\,dx$ is discontinuous in $H^1$ (an odd strip stream function $\psi_L = (\Gamma/L)\chi(x_1/L)g(x_2)$ has $\int_{\mathbb{R}^2_+} \Delta\psi_L = -\Gamma$ and $\|h_L\|_{H^1} = O(|\Gamma|L^{-1/2}) \to 0$).
7. **Transferring the $q$-fold shielded vortex to $\mathbb{T}^2$ or to $\beta \le 1/2$:** On $\mathbb{T}^2$ the background breaks $q$-fold symmetry and cannot be pushed to $L \to \infty$; on $\mathbb{R}^2$ the one-step $L^2$ bootstrap gives $\tau \sim \mu^{-1/2}$, stopping at $\exp((\log(e+r))^{1/2})$ (where the ratio tends to $e^{1/4}$). A naive Laplacian-power bound for the $W_1$ Fourier tail left a $(4q)^{2m}$ factor and was replaced by $(m+2)$-fold branch-cut-free non-stationary phase.

Retained rigorous `partial result` architecture (three theorems, zero unrefereed black boxes):
- **Theorem 1:** Self-contained $L^2$/$H^1$ weak–strong stability, canonical dense $G_\delta$ set $\mathcal{G}_{\max}(D)$ (using $A_T(\varphi) = (1 + M_T(\varphi)) e^{L_T(\varphi)}$), compatibility with Galeati's $\mathcal{F}(D)$ and $\mathcal{G}'$, nonzero-mean $\mathbb{T}^2$ equivalence, exact Baire dichotomy, and $\sqrt{2}$ first-eigenspace obstruction on $\mathbb{T}^2$.
- **Theorem 2:** (a) $\mathbb{T}^2$ for $\sup_{\Lambda>1}\limsup_{R\to\infty}\phi(\Lambda R)/\phi(R) = +\infty$ (reproving [ARS26, Theorem 5.1] with an elementary $C^{1/2}$ Biot–Savart bound); (b) $\mathbb{R}^2$ for $\limsup_{R\to\infty}\phi(R\min(\phi(R)^{1/2}, R))/\phi(R) = +\infty$ (eliminating the auxiliary constant $c_*$ to $c_* = 1$ via $\mu = \varepsilon_0/\phi(R)$ and $\tau = \min(3\phi(R)^{1/2}, 15q)$), covering $\exp((\log(e+r))^\beta)$ for $\beta \in (1/2, 1)$ and $\exp((\log(e+r))^{1/2}\log\log(e^e+r))$.
- **Theorem 3:** (a) Universal Cesàro wall-velocity decay on $\mathbb{R}^2_+$ for $H^1_{\sigma, \mathrm{odd}}(\mathbb{R}^2)$ weak solutions, with $\le \frac{6}{R}\limsup_t \|u_t\|_{L^2(\mathbb{R}^2\setminus B_R)}^2$ and finite-time rate $\le 27 E_0^{4/3} Z_0^{1/3} T^{-1/3}$ for all $T \ge R_0^3 Z_0 / E_0^2$ (absorbing $0 < s < 3$ into the trace bound); (b) logarithmic-cutoff Cesàro enstrophy escape $\ge 2m\,\mathcal{E}_m(\omega_0) > 0$ on $D_m$ sectors, modulo rigid motions $\ge 2(m-1)\mathcal{E}_m(\omega_0)$ for $m \ge 2$, and full Cesàro $H^1(B_R)$ decay for single-signed $S_m$; (c) dense $G_\delta$ in $H^1_{\sigma, D_m, +}(\mathbb{R}^2)$ (via Gaussian heat flow and $\beta_1(r) = r^4/(r^2+1)$ for $r < 0$) and in $Y_m$, density in $H^1_{\sigma, D_m}(\mathbb{R}^2)$, variational characterization of $\mathcal{E}_+$, and explicit stationary $(1-r^2)^5$ vortex array.

## 2026-12-24T00:36Z – 2026-12-24T00:46Z — Citation verification and overlap follow-up

- **Crossref `filter=updates` (completed 2026-12-24T00:36:24Z):** Returned `0` updates for all checked DOIs: `10.1007/s00220-011-1267-0`, `10.4171/emss/66`, `10.1007/s00222-014-0548-6`, `10.1215/00127094-2023-0052`, `10.1007/s00220-003-0843-3`, `10.1007/bf00251588`, `10.1017/cbo9780511613203`, `10.1007/bf01393835`, `10.1016/j.piutam.2013.03.018`, `10.1080/03605309908821480`. Noted that for `10.1215/00127094-2023-0052`, Crossref lists pages `1931-1971` whereas the arXiv journal-ref lists `1911-1951`; disclosed both in `proof.md`.
- **Additional arXiv inspections:**
  - Inspected LaTeX source of arXiv:2605.31541 (nonnegative compactly supported $L^1 \cap L^\infty$ half-plane filamentation; no overlap with Theorem 3).
  - Fetched and inspected arXiv:0912.1028v1 (BDLS 2011; confirmed Theorem 2 and Proposition 2 numbering) and arXiv:2203.17221v2 (Drivas–Elgindi; confirmed Šverák's conjecture is Conjecture 3).
  - Fetched abstracts of arXiv:1307.7090v1 (Bourgain–Li 2015), arXiv:2612.23978v1 (particle-trajectory non-analyticity, unrelated), and arXiv:2510.20773v1 (logarithmically refined critical $H^2$, unrelated to spaces just above $H^1$).
  - Removed two earlier mis-guessed arXiv downloads (`1002.4193`, `1302.5931`, unrelated astrophysics papers; never cited).
  - Fetched arXiv HTML of `2604.14100v1` and `2603.13079v2` to confirm exact numbering (e.g., [G26] Section 1.2, Definitions 3.3, 3.4, 5.1, Corollary 5.4, Remark 5.6, eq. (48); [ARS26] Theorems 1.1, 1.3, 5.1, Remark 1.2).
  - Ran targeted web searches for half-plane sign-changing/Cesàro boundary-velocity decay and for generic 2D Euler growth in slowly varying/logarithmic Sobolev spaces above $H^1$: no prior overlap found.

## 2026-12-24T00:50Z – 2026-12-24T01:07Z — Verification script and clean-directory replays

- Wrote standalone offline `verify.py` (Python `fractions.Fraction` + SymPy, strict `type(cond) is bool` in `require()`, zero `assert` statements, zero user-level float literals or `evalf` calls).
- First run (`2026-12-24T00:56:44Z`, `python3 -W error -I -B verify.py`, exit 1) caught two draft errors before writing Section 5 of `proof.md`:
  1. Sign in the Caccioppoli div–curl identity: $|Dw|_F^2 - (\nabla \cdot w)^2 - (\nabla^\perp \cdot w)^2 = -2\det Dw$ (not $+2\det Dw$).
  2. Single-disk enstrophy of $f(r) = (1 - r^2)^5$: $\|\omega\|_{L^2(B_1)}^2 = \frac{1600}{63}\pi$ (not $\frac{400}{63}\pi$).
  Fixed both in `verify.py`.
- Re-ran `verify.py` in a clean directory containing only `verify.py` (`2026-12-24T01:03:07Z` – `2026-12-24T01:07:28Z`, Python 3.13.18, SymPy 1.14.0, single-threaded):
  - `python3 -W error -I -B verify.py` -> exit 0, 1,273 bytes, sha256 `384e9f1cc8d41b843838b7c6c7be27491d8758580d6f55033a1d4e97c62a9a57`
  - `python3 -W error -I -B -O verify.py` -> exit 0, 1,273 bytes, sha256 `384e9f1cc8d41b843838b7c6c7be27491d8758580d6f55033a1d4e97c62a9a57`
  - `PYTHONHASHSEED=11 python3 -W error -B -s -P -O verify.py` -> exit 0, 1,273 bytes, sha256 `384e9f1cc8d41b843838b7c6c7be27491d8758580d6f55033a1d4e97c62a9a57`
  - `PYTHONHASHSEED=22 python3 -W error -B -s -P -O verify.py` -> exit 0, 1,273 bytes, sha256 `384e9f1cc8d41b843838b7c6c7be27491d8758580d6f55033a1d4e97c62a9a57`
  - All four outputs are byte-identical (`ALL 221 CHECKS PASSED.`), saved to `check_output.txt`.

## 2026-12-24T01:11Z — Drafting, self-audit, and final collision check

- Completed `proof.md`, `README.md`, `issue_draft.md`, and `log.md`. Self-audit edits applied to `proof.md`: corrected [G26] Section 1.2 reference; scoped the classical $H^s$ citation to [MB02] (plus [G26, Proposition 3.1], [ARS26, Section 9]); clarified separate energy/enstrophy conservation in Theorem 1(d), $U_m \cap W$ wording in Theorem 1(c), and $u^k_{s+\cdot}$ limit in Theorem 1(b); fixed Lemma 3.1(1) continuity estimate for $\varphi \in H^3_\sigma$ when $m \ge 3$; clarified zero-extension of $F_K, V$ in Theorem 2(a); changed strict `<` to `<=` in Lemma 4.1(5) for $\zeta \equiv 0$ and noted $I_n < \infty$ in Lemma 4.1(4); added slow-variation check in Corollary 4.3; added Taylor justification for differentiating $\int_{S_m} \beta_1(w(s))\,dx$ in Theorem 3(c)(1); clarified Remark 5.3 and the $D_m$ rotation sum in Section 6.2.
- Final collision check (`2026-12-24T01:11:45Z`):
  - `HEAD` https://openrsi.foundation/openrsi-physics/data/commons_contributions.json -> HTTP 200, `content-length: 14734703`, `last-modified: Wed, 23 Dec 2026 23:13:57 GMT` (unchanged size).
  - Read-only `gh issue list --repo OpenRSI-Foundation/physics-commons --state all --limit 50` for `"PC-3514" OR "PC-003514"`, `"2604.14100"`, and `"2603.13079"`: 0 matches each.
