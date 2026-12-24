# Work Log — PC-13661

All timestamps are in UTC. Problem: PC-13661 (`PC-013661`), *Supremum-norm Lyapunov stability of Arnold-stable planar Euler equilibria* — https://openrsi.foundation/openrsi-physics/#commons/p/PC-13661

## 2026-12-23T23:59Z — Problem intake

- Read the authoritative problem statement and metadata for PC-13661 (`fluid_dynamics / regularity-of-fluid-equations`, `conjecture`, `research_frontier`, `E3`, `verification: expert`, `status: partially_resolved`, `checked: 2026-12-05`, no milestones, no official checking program).
- Noted conventions: $\Delta \psi = \omega$, $\psi|_{\partial\Omega} = 0$, $u = \nabla^\perp \psi = (-\partial_2 \psi, \partial_1 \psi)$ (with exact involution for the opposite sign convention), and range of $\psi_*$ read as the compact interval $\psi_*(\bar\Omega) = [a, b]$.

## 2026-12-24T00:00Z–00:05Z — Prior-art and collision checks

- **Physics Commons accepted contributions** — https://openrsi.foundation/openrsi-physics/data/commons_contributions.json — HTTP HEAD at `2026-12-24T00:00:08Z` returned HTTP 200, `content-length: 14734703`, `last-modified: Wed, 23 Dec 2026 23:13:57 GMT` (3,306 solutions). Regex `\bPC-0*13661\b`: 0 matches. Only two tangential keyword matches: `#3365` (PC-10037, grade B, 2026-12-19, distinct problem) and `#2442` (PC-2442, grade A, 2026-12-19, Einstein–Vlasov).
- **GitHub issues** (read-only `gh issue list --repo OpenRSI-Foundation/physics-commons --state all --limit 30`):
  - `"PC-13661" OR "PC-013661"`: 0
  - `"2604.12962"`: 0
  - `"2511.16254"`: 0
  - `supremum Lyapunov Euler`: 0
  - `"Arnold-stable"`: 1 (`#3767`, `type:problem, not-accepted`, unrelated)
  - `energy-Casimir Euler`: 1 (`#3767`, unrelated)
- **AIRR index** (2,897 entries): 0 matching entries.
- **mathpreprints.org**: 418 previously indexed IDs checked (0 hits for `2604.12962`, `2511.16254`, `arnold.stable`, `yudovich`, `vorticity`, `casimir`, `13661`). Live `https://mathpreprints.org/sitemap.xml` (HTTP 200, 426 locs) yielded 6 new IDs (`ZQKPK.GLXHJ`, `WLWHW.CSJJW`, `QHGFB.WGTCC`, `MZHBT.JWKZG`, `DTJMF.RSSJK`, `FGCCZ.WNDZQ`); all 6 pages were fetched and had 0 keyword hits (all unrelated).
- **Palomar registry**: `recent.json` (649,514 bytes) had 0 relevant hits (13 unrelated `casimir` hits on Lie/Hopf-link Casimirs). API queries (`trust=all`, key `entries`) for `Arnold Euler`, `Yudovich Euler`, `vorticity stability Euler`, `energy Casimir Euler`, `2604.12962`, `2511.16254`, `PC-13661`, `Elgindi Euler`: 0 entries each.
- **LeftToSolve API**: `Arnold Euler` (6 unrelated), `Yudovich` (1 unrelated: `arxiv-2106.11556`), `vorticity` (13, top 10 unrelated), `2604.12962` (30 fuzzy, top 10 unrelated), `2511.16254` (30 fuzzy, top 10 unrelated).
- **Zenodo API** (`AND` queries): `Arnold AND Euler AND vorticity AND stability` (4 unrelated records: `25433052`, `25146229`, `21857936`, `17782312`); `Yudovich AND Euler AND stability AND Lyapunov`, `"2604.12962"`, `"2511.16254"`, `Arnold AND Euler AND "supremum"`, `"energy-Casimir" AND Euler AND vorticity`: 0 each.
- **Hexagon and aiXiv** (respecting `robots.txt`; no `/search` or gated API calls): `hexagonmath.org/sitemap.xml` (6 sub-sitemaps; `2612-0.xml` has 4,919 numeric-ID locs) and `aixiv.online/sitemap.xml` (19,344 locs, 0 URL keyword hits); domain-scoped web searches returned no matching paper (only unrelated `2610.00314v1` on vanishing viscosity).
- **arXiv searches and primary sources**: 12 initial `arxiv.org/search` queries (0 scoops; `2609.20674` checked and unrelated). Downloaded and inspected:
  - Yudovich (2003) PDF, Problem 6a on p. 723 — https://www.math.purdue.edu/~eremenko/Pdf/yudovich2.pdf
  - arXiv:2604.12962v2 TeX source (Elgindi–Huang, §1.3 Question 1.8, Remark 1.9, Remark 1.10, §2.4 Proposition 2.22).
  - arXiv:2511.16254v2 TeX source (Elgindi, §4.3).
  - arXiv:2203.17221v2 TeX source (Drivas–Elgindi, Theorems 2.11, 2.12, 3.5, 3.6, Remark 3.8, Open Question 2, Lemmas 3.20, 3.22).
  - arXiv:2612.33924v1 TeX source (Wang–Zhu–Zuo, square 2-torus first Laplacian eigenstates; distinct from PC-13661).
  - arXiv:2505.06807v2 TeX source (Wang–Wang–Zuo, Arnold's second stability theorem).
  - Abstract pages of `0904.2145`, `1712.06085`, `2505.17817`, `2603.20065v2`, `2605.06453`, `2611.09444`, `2107.00217v2`, and `1610.03479v1`. (A mistakenly guessed ID `2007.00105` was unrelated and discarded without citing.)
- **Crossref** (3 2023–2026 searches: 0 scoops): `filter=updates:` returned 0 updates for `10.17323/1609-4514-2003-3-2-711-737`, `10.4171/emss/66`, `10.1090/tran/8652`, `10.2140/apde.2018.11.1587`, `10.1007/bf00251588`, `10.1016/0041-5553(63)90247-7`, and `10.1007/s00220-021-04048-4`.

## 2026-12-24T00:05Z–00:51Z — Mathematical exploration and proof development

- **Non-uniform $F' < 0$ check:** Tested whether (1.3b) without pointwise $F' > -\lambda_1(\Omega)$ and with $F$ merely $C^1$ allows a breakdown of global $L^2$ stability. Ruled out: splitting $\tilde\omega$ at $|\tilde\omega| = \eta_0$ and using $H^1_0 \hookrightarrow L^4$ plus Chebyshev's inequality closes global Lipschitz $L^2$ stability with no restriction on $\|\omega_0\|_{L^\infty}$. Kept as Theorem 2(a).
- **Abandoned counterexample / strengthening routes:**
  - *Autoresonant chirp, kicked-rotor Orr pulses, overlapping cat's eyes, and $\beta$-drift:* each requires controlling strongly nonlinear 2D Euler over $T \gtrsim \delta^{-2}$ or nonlinear inviscid damping of $N \sim \delta^{-2}$ pulses; did not close.
  - *Saddle/separatrix on a dumbbell and boundary hyperbolic points:* stochastic-layer width is $O(\delta)$, and invariant symmetry lines have constant $\psi_*$.
  - *Anisotropic 1D-in-$x$ Rossby focusing for an $O(1)$ counterexample:* works on $\mathbb{T}_x \times \mathbb{R}_y$, but on a bounded planar domain is blocked by nonconstant $\beta$ and Kelvin–Helmholtz growth of the meridional jet (capping amplitude near $\sqrt{\delta}$).
  - *Power-series majorant for a globally isochronal flow at $r = 0$:* computed $f_1 = 48, f_2 = 576, f_3 = 15360, f_4 = 312000, \dots$ with $|f_m|^{1/m} \approx 21.96$ for $m \le 11$; bypassed in favor of a simpler, singularity-free Banach contraction on the annular interval $I = [1/16, 7/16]$ (Proposition 3.1).
  - *Pushing the nonlinear $L^\infty$ exponent from $\delta^{2/3} (\log(1/\delta))^{1/3}$ to $\delta^{1/2}$:* would require $\|u_R\|_{L^2} \le C \ell \|R\|_{L^2}$ over $t \sim \ell^{-2}$, obstructed by non-radial fast-time metric variation, low-frequency drift, and non-isochronality outside $\mathcal{A}$.
  - *Long-time positive survival $T \ge \delta^{-1-\gamma}$:* blocked by $\eta$-scale nonlinear shear of blobs of radius $\delta/\eta$ and vorticity $\eta$.
  - *Unit-disk $\delta \log(1/\delta)$ Hilbert-transform bound:* deferred because Theorem 1 gives a strictly stronger polynomial-in-$\delta$ amplification.
- **Working proof (Theorems 1 and 2):**
  - Constructed the locally isochronal equilibrium on $\Omega_\varepsilon = \{x \in B_{3/2}(0) : \frac{1}{2}|x|^2 + \varepsilon(x_1^3 - 3 x_1 x_2^2) < 1/2\}$ via the quadratic-in-$\tilde U$ flux remainder $Q_\psi(s)$ and a two-norm Banach contraction ($C^{k, 1/2}$ ball complete in $C^{k-1, 1/2}$), getting $Q_{\psi_0}(s)/(2\pi) = 24 \varepsilon^2 s^2 + 576 \varepsilon^4 s^3 + O(\varepsilon^6)$ and $24 \varepsilon^2 \le F_*' \le 72 \varepsilon^2$. (An initial SymPy trigonometric integration with $\sqrt{s}$ timed out after 60 s and was replaced by exact polynomial moments of $\cos^n(3\theta)$.)
  - Built the exact time-dependent Hamilton–Jacobi phase and order-$2$ WKB hierarchy on the isochronal band, with elementary 2D stationary phase (no Morse lemma) and a $T^* T$ $L^2$ bound.
  - Switched from backward-in-time evolution (which gave $\delta^{3/4}$) to forward Arnold-$L^2$ Grönwall with an $L^4$–$L^4$ estimate on $u_R \cdot \nabla \tilde\omega_{\mathrm{app}}$ and $\mu = \kappa \ell^2 \log(1/\ell)$, yielding $\delta^{2/3} (\log(1/\delta))^{1/3}$ in $L^\infty$, $\delta^{2/3 + 2/(3p)} (\log(1/\delta))^{(1 - 2/p)/3}$ for $p \in [2, \infty)$, $\delta^{3p/(2(p+1))} (\log(1/\delta))^{(2-p)/(2(p+1))}$ for $p \in [1, 2)$, and $\|e^{t\mathcal{L}}\|_{L^p \to L^p} \ge c_0 t^{|1/2 - 1/p|}$.

## 2026-12-24T00:58Z–01:22Z — Citation audit, targeted arXiv check, and drafting

- Verified exact shared-counter theorem numbers in arXiv:2203.17221v2 (Theorems 2.11, 2.12, 3.5, 3.6; Remark 3.8; Open Question 2; Lemmas 3.20, 3.22) and arXiv:2604.12962v2 (Question 1.8, Remarks 1.9–1.10, Proposition 2.22), and verified Crossref bibliographic metadata for the four cited journal DOIs (`10.4171/emss/66`, `10.1090/tran/8652`, `10.2140/apde.2018.11.1587`, `10.17323/1609-4514-2003-3-2-711-737`).
- Ran 6 additional `arxiv.org/search` queries targeting the exact mechanism (`isochronal Euler`: 5 unrelated; `Rossby focusing Euler vorticity`: 0; `linearized Euler L^infty instability Arnold`: 0; `beta-plane Euler instability L^infty`: 0; `isochronal steady Euler stability`: 0; `non-Lipschitz stability 2D Euler vorticity`: 1 unrelated, `2004.13512`).
- Refined three proof details while drafting `proof.md`:
  - Proved the inhomogeneous Arnold identity (Lemma 2.2) directly in $L^2(\Omega)$ via $g \in C^1(J; H^{-1}(\Omega))$ and the Lagrangian frame, avoiding $F''$ and $C^1$ regularity of $g(t)$.
  - Proved $\|\nabla \Delta_\Omega^{-1} f\|_{L^1} \le 2\,\mathrm{diam}(\Omega) \|f\|_{L^1}$ directly via the Newtonian potential and maximum principle.
  - Tightened the nested characteristic radii ($1/2 < 3/4 < 3/2 < 7/4 < 2 < 9/4 < 5/2 < 3 < 13/4 < 4$ in units of $\rho$) so $Y(s, z, \xi)$ stays strictly inside $B_{2\rho}(y_0)$ when integrating the WKB transport equations, and reused Lemma 2.1 to bound $\|u_R\|_{L^\infty}$ in Lemma 5.1.
- Re-checked collisions at `2026-12-24T01:22Z`: `commons_contributions.json` had updated (`last-modified: Thu, 24 Dec 2026 01:19:18 GMT`, `14908764` bytes, 3,319 solutions); downloaded and verified 0 matches for `\bPC-0*13661\b` (only prior unrelated `#3365` on PC-10037). Read-only `gh issue list` for `"PC-13661" OR "PC-013661"` returned 0 issues.

## 2026-12-24T01:22Z–01:25Z — Exact verification and final checks

- Initial runs of `verify.py` caught two purely symbolic-formatting issues (not mathematical errors): `expand_trig(cos(3*th))` required substituting `sin(th)^2 = 1 - cos(th)^2`, and `Poly` on the scaled `d_xx(q_1/|q|^2)` required `cancel` to factor `L^2` out of the denominator. Fixed both, and added checks for `d_u Psi_0 <= 103/100`, `1 + 2*sqrt(3) < 5`, and `d_xy(q_1/|q|^2)` scaling.
- Ran four offline clean-directory replays of `verify.py` (Python 3.13.18, SymPy 1.14.0, single-threaded, peak RSS 77,904 KB, 14.06 s for the first run):
  - `python3 -W error -I -B verify.py` — exit 0, stderr 0 bytes
  - `python3 -W error -I -B -O verify.py` — exit 0, stderr 0 bytes
  - `PYTHONHASHSEED=11 python3 -W error -B -s -P -O verify.py` — exit 0, stderr 0 bytes
  - `PYTHONHASHSEED=22 python3 -W error -B -s -P -O verify.py` — exit 0, stderr 0 bytes
- All four outputs were byte-identical (118 lines, 6,520 bytes, `ALL 109 CHECKS PASSED.`, SHA-256 `be31611b6397c2e800fda3bff3e21cae01b203d827cddbc2228c07680ace2d4e`) and saved to `check_output.txt`.
- AST check on `verify.py`: 0 `assert` statements, 0 float/complex literals, 0 literal `int/int` divisions.
- Checked `proof.md` equation tags/references (0 unresolved references), LaTeX delimiter/brace balance, and `issue_draft.md` formatting (`Result:` body 1,304 characters, 4 placeholders, 2 unchecked consent boxes).
