# Research and Verification Log — PC-2759

All timestamps are in UTC (`YYYY-MM-DDTHH:MMZ`).

---

## 2026-12-24T09:38Z — Problem Intake and Prior-Art / Collision Audit

- Verified authoritative problem statement (`PC-2759` / `PC-002759`, *Berg–Haack–Pajer conjecture for one-loop string corrections to Calabi–Yau Kähler potentials*, `expert` verification, no checking program).
- Checked prior-art and collision registries:
  - Live `commons_contributions.json` (816 problems, 3,528 solutions): 0 entries for `PC-2759` / `PC-002759`.
  - Repository issue search (`PC-2759`, `PC-002759`, `Berg Haack Pajer`): 0 matching submissions or challenges.
  - Palomar Registry (`recent.json` and API search), Zenodo (`"Berg-Haack-Pajer"`), and web searches across public math/physics solution indices: 0 collisions.
  - Note on rate limits: OpenAlex filtered queries and Semantic Scholar were skipped due to upstream HTTP 429 rate-limit windows; primary bibliographic verification was completed via INSPIRE-HEP and Crossref.

## 2026-12-24T09:42Z — Primary Literature Inspection and Errata Verification

- Retrieved and inspected 20 peer-reviewed journal publications via public arXiv PDFs (sequentially paced >= 16 s apart on `/pdf/` only) and local text extraction (`pdftotext` 26.07.0):
  - `hep-th/0105097` (GKP02), `hep-th/0204254` (BBHL02), `hep-th/0502058` (BBCQ05), `hep-th/0507131` (vGH05), `hep-th/0508043` (BHK05), `hep-th/0609014` (LRSS08), `0704.0737` (BHP07), `0708.1873` (CCQ08), `1312.1376` (GKSW16), `1407.0027` (BHKS14), `1506.06756` (MPS15), `1511.03957` (HK16), `1805.00817` (HK18), `1909.10525` (ACL20), `2204.06009` (GHSV22), `2403.04831` (BBCHK24), `2406.13751` (MMNS25), `2603.13470` (KMWW26), `2604.16281` (Cic26), and `2608.00376` (GLW26).
  - Also inspected `2603.26892` (4-point graviton amplitudes; out of scope and not cited as a premise).
  - All 20 cited papers are published in peer-reviewed journals; zero unrefereed preprints are relied upon.
- Ran INSPIRE-HEP errata queries and Crossref `filter=updates:` checks on all 20 journal DOIs (`2026-12-24T10:07Z`): **20/20 DOIs resolved cleanly with 0 errata and 0 retractions**.
- Identified and verified four published-literature subtleties/typos directly from the primary PDFs and symbolic algebra:
  1. In `hep-th/0609014` (LRSS08), Eq. (D.3) prints $E_{1,\beta\gamma} E_{2,\beta}^2 = E_{1,\beta\gamma} E_{3,\gamma}^2 = E_{1,\beta\gamma} E_{4,\beta}^2 = -1$ instead of $-2$ (uniquely fixed by the local Mori matrix Eq. (A.14) and integer Noether invariants); furthermore, local involution (3) of App. D.1.2 flips the bulk toric invariant $\widetilde U_1 \mapsto +\widetilde U_1$ and implies $\chi(\mathrm{Fix}) \ge 72 > 56 = \sum_k b_k(X_3)$, violating the Lefschetz fixed-point theorem.
  2. In `1909.10525` (ACL20), p. 6 prints $\pi^3/3$ inside $\xi$, a typo for $\pi^2/3$ (consistent with their Eq. (3.6)).
  3. In `0708.1873` (CCQ08), Eq. (4.31) retains only diagonal terms $\sum_i (\mathcal{C}_i^{\mathrm{KK}})^2 K^0_{ii}$, omitting nonzero off-diagonal cross-terms $2 C_a C_b H^{(0)}_{ab}$ on non-diagonal Calabi–Yau threefolds (e.g. cancelling $60\%$ of the $(3\tau_2-2\tau_1)^{-2}$ diagonal term in Model B).
  4. In `0704.0737` (BHP07), App. F.1 Eq. (135) detects an $\mathcal{O}(\tau_b^{-2})$ off-diagonal $(S,U)$ mixing contribution that arises from fixing $D_a W = 0$ rather than minimizing $V_F$; exact Schur-complement expansion including heavy-modulus shifts $Z^a = Z_0^a + \epsilon\,\delta Z^a$ shows the full $(S,U)$ contribution is $G_0^{a\bar b}[\Xi_a + (1-p)\delta K_a][\overline{\Xi_b} + (1-p)\delta K_{\bar b}] - p(p-1)(\delta Z^a\delta K_a + \overline{\delta Z^a}\,\delta K_{\bar a})$, which vanishes identically at $p=1$ ($\delta Z^a = 0 \implies \Xi_a = 0$).

## 2026-12-24T09:50Z — Exploratory Symbolic Derivations and Smooth-Model Construction

- Used exploratory Python 3.13.18 + SymPy 1.14.0 + python-flint 0.9.0 scripts (separate from the standalone `verify.py`) to develop and stress-test:
  - Theorem 1 (general-$\mathrm{CY}_3$ one-loop Kähler-integrability, Lie-derivative decomposition, GKSW pure coordinate-redefinition invariance, and reduction to HK18).
  - Theorem 2 and Propositions 2.1–2.2 (worldsheet-to-Einstein-frame scaling table, adjunction linearity for localized $R_8^2$ and $R_6$, and smooth holomorphic O7-disjointness leading to the local-tadpole/winding dichotomy).
  - Theorem 3 and Proposition 3.4 (logarithmic ENSS formula, translation identity $K_0(\tau) + C_a t^a/\mathcal{V} = K_0(\tau - C) - \frac{1}{2} C_a C_b H^{(0)}_{ab} + \mathcal{O}(C^3)$, multi-modulus $\delta V_2$ and two-loop sensitivity, exact $(S,U)$ perfect-square decoupling, and intrinsic $\mathcal{O}(\epsilon^2)$ Kähler scalar / $\mathcal{O}(\epsilon^1)$ mixed sectional curvature separation).
  - Two explicit smooth orientifolds: Model A (resolved $T^6/\mathbb{Z}_3/I_6$ with 21 O3-planes and 1 rigid O7-plane on $E_{111} \cong \mathbb{P}^2$) and Model B (smooth K3-fibred $\mathbb{P}^4_{[1,1,2,2,6]}[12]$ with $\sigma: z_5 \mapsto -z_5$, zero O3-planes, smooth toric base $B_3$, and smooth Weierstrass fourfold $Y_4$).
  - Caught and corrected an initial manual rounding error in $\frac{45}{512\pi^2}\mathrm{Cl}_2(\pi/3)$ and an arithmetic slip ($80 - 48 = 32$, not $16$) in Model B Eq. (16) via exact symbolic/interval verification.

## 2026-12-24T10:17Z — Final Standalone Verification and Document Validation

- **Tools used (complete inventory):**
  - Standalone verifier (`verify.py`): Python 3.13.18 (stdlib `fractions.Fraction`), SymPy 1.14.0, python-flint 0.9.0 (`arb` at 50 decimal digits of precision).
  - Exploratory symbolic checks, literature retrieval, and validation (not imported by `verify.py`): exploratory Python 3.13.18 scripts using SymPy 1.14.0, python-flint 0.9.0, and Python stdlib modules (`collections`, `datetime`, `json`, `pathlib`, `re`, `subprocess`, `sys`, `time`, `urllib.parse`, `urllib.request`), GitHub CLI `gh` (read-only issue search), Poppler `pdftotext` 26.07.0 (literature extraction), and `pdfTeX` 3.141592653-2.6-1.40.29 (`pdflatex`, LaTeX compilation of all math extracted from the Markdown deliverables).
- **Clean-environment replays of `verify.py`:** Executed 4 independent single-threaded clean-directory `env -i` replays (`-W error -I -B`, `-W error -I -B -O`, and `-W error -B -s -P -O` with `PYTHONHASHSEED=11` and `PYTHONHASHSEED=22`, virtual memory capped at 1.5 GiB). All 4 replays exited with status 0, 0 bytes on `stderr`, `196` exact boolean verifications passed across all 7 blocks, and byte-identical `stdout` (SHA-256 `d6ac716538266deaa167f69140ee4df809afd15a573622d83de11910b1f1c1f3`) stored in `check_output.txt`.
- **Negative-mutation sanity test:** Tested 7 targeted mathematical mutations against temporary copies of `verify.py` (perturbing the GKSW coefficient $1/96 \to 1/48$, O7-disjointness count, Model B off-diagonal $\delta V_2$ coefficient $32 \to 16$, $(S,U)$ decoupling degree $p = 1 \to 2$, Model A Lefschetz trace $24 \to 25$, Model B MPS shift $-36 \to -40$, and LRSS Eq. (D.3) $E_1 E_2^2 = -2 \to -1$); 7/7 mutations exited nonzero with `RuntimeError` raised by `require()`.
- **LaTeX math compilation check:** Extracted all 57 display and 994 inline math expressions across `README.md`, `proof.md`, `log.md`, and `issue_draft.md` and compiled with `pdflatex -interaction=nonstopmode -halt-on-error` (0 errors, 0 warnings).
- **Scope confirmation:** Retained `Claim: partial result` because direct worldsheet CFT determination of the complex-structure-dependent Wilson coefficients on generic smooth non-toroidal Calabi–Yau orientifolds remains open.

## 2026-12-24T10:45Z — Revision 2 Refinements and Re-Verification

- **Mathematical refinements in `proof.md` and `verify.py`:**
  - Theorem 3(3), Eq. (13): restored the exact $\mathcal{O}(\epsilon^2)$ linear shift term $-p(p-1)(\delta Z^a \delta K_a + \overline{\delta Z^a}\,\delta K_{\bar a})$ arising from expanding $Z^a = Z_0^a + \epsilon\,\delta Z^a$ inside $\epsilon\,\delta V_1(Z, \bar Z)$ (retaining strict $(S, U)$ decoupling at $p = 1$, where both $1-p$ and $p(p-1)$ vanish identically), noted the Kähler prefactor contribution $-p(p-1)(\delta K)^2$ for $p \neq 1$, and replaced the fixed-$Z_0$ check in `verify.py` Block 3 with a full-complex expansion of $V_F(T, S_0 + \epsilon\,\delta S, U_0 + \epsilon\,\delta U)$ to $\mathcal{O}(\epsilon^2)$ together with explicit stationary-point checks at $p \in \{1, 3/2, 2\}$.
  - Theorem 1(1) Step 1: corrected the Killing-vector rectification factor from $-1$ to $+i$ in $Z'^A = Z^A + i\epsilon\int^Z \sum_B f^A{}_B(\tilde Z)\,d\tilde Z^B$, noted abelian closure $\partial_{Z^B} f^A{}_C = \partial_{Z^C} f^A{}_B$ for local path-independence, and added an explicit symbolic check in `verify.py` Block 1.
  - Proposition 2.1: corrected the pointwise Kähler surface curvature identity to $R_{D_a}\frac{\omega^2}{2!} = 2\,\rho_{D_a}\wedge\omega$ (integrating via $[\rho_{D_a}] = 2\pi c_1(T_{D_a})$ to $4\pi\int_{D_a} c_1(T_{D_a})\wedge J_s$), restored explicit $\ell_s^2$ factors in Eqs. (6)–(7), and added an explicit $S^2(r_1)\times S^2(r_2)$ check in `verify.py` Block 2.
  - Proposition 3.4(1)–(2): weakened "iff" to "if" for the vanishing of $R_{\mathrm{scal}}^{(2)}$ under the two-loop translation completion, and stated the Riemann curvature sign convention $R_{I\bar J K\bar L} = +\partial_K\partial_{\bar L} G_{I\bar J} - G^{M\bar N}\partial_K G_{I\bar N}\partial_{\bar L} G_{M\bar J}$ explicitly.
  - Clarified Corollary 1.1 (unmodified $W$ in true chiral coordinates $Z^A$) and Proposition 2.2 (selection of 3 linearly independent eigen-functions from $\{w_i^\pm\}$).
- **Bibliographic precision check in `proof.md` Section 10:** Re-verified all 20/20 reference entries verbatim against cached PDFs, INSPIRE-HEP, and Crossref, correcting `[GHSV22]` (`V. Venken`), `[GLW26]` (`Z. Li` and `C. Wang`), and `[KMWW26]` (`L. Kaufmann` and full published title *Quantum obstructions for $\mathcal{N}=1$ infinite distance limits. II. Kähler obstructions*).
- **Re-verification:** Re-ran 4 clean-directory `env -i` single-threaded replays of the updated `verify.py` (`-W error -I -B`, `-I -B -O`, `-B -s -P -O` with `PYTHONHASHSEED=11, 22`, 1.5 GiB virtual-memory cap), plus 1 post-freeze replay: all replays passed `211` exact boolean checks across all 7 blocks with 0 bytes on `stderr` and byte-identical `stdout` (SHA-256 `83ce87487417fb275ab1dcf248205c6c4fa16aa0db3f2f418c7012a7d8d1396f`) stored in `check_output.txt`. Re-ran `pdflatex -interaction=nonstopmode -halt-on-error` on all 57 display and 1,084 inline math expressions across all 4 Markdown files (0 errors, 0 warnings).

## 2026-12-24T11:10Z — Revision 3 Refinements and Re-Verification

- **Refinements in `proof.md` and `verify.py`:**
  - Corrected the simultaneous 6D T-duality dilaton map under $v_i \mapsto 1/v_i$ from $e^{-\phi} \mapsto e^{-\phi}/(v_1 v_2 v_3)$ to $e^{-\phi} \mapsto e^{-\phi}\, v_1 v_2 v_3$ (equivalently $g_s \mapsto g_s/(v_1 v_2 v_3)$, preserving $e^{-2\Phi_4} = e^{-2\phi} v_1 v_2 v_3$) in `proof.md` Sections 2 and 8, updated `verify.py` Block 7 to pass `simultaneous=True` on all 6 T-duality substitutions plus 4 explicit $\mathbb{Z}_2$ involution checks, and verified that the reverted map fails with `RuntimeError` under `simultaneous=True`.
  - Added the in-text citation to `[BBCQ05]` in `proof.md` Section 1 so all 20/20 listed peer-reviewed references are cited in body prose.
  - Corrected two explanatory comments in `verify.py` (Block 2 Fubini–Study factor $g_a = 2 r_a^2/(1+|z_a|^2)^2$ on radius-$r_a$ $S^2$, and Block 3 comment describing the symbolic $\Xi_S, \Xi_U$ multi-modulus check at $p = 1$).
- **Re-verification:** Re-ran 4 clean-directory `env -i` single-threaded replays of `verify.py` (`-W error -I -B`, `-I -B -O`, `-B -s -P -O` with `PYTHONHASHSEED=11, 22`, 1.5 GiB virtual-memory cap): all 4 replays passed `215` exact boolean checks across all 7 blocks with 0 bytes on `stderr` and byte-identical `stdout` (SHA-256 `241793891f9e31d47830b854cf993df63104c74ffc45c8eae37033eddb3097b8`) stored in `check_output.txt`. Re-ran `pdflatex -interaction=nonstopmode -halt-on-error` on all extracted math across all 4 Markdown files (0 errors, 0 warnings).
