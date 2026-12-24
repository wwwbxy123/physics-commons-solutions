# PC-4186 Research and Verification Log

## Tools and Libraries Used

- **Exploratory analysis and prototyping (not imported by `verify.py`):** Python 3.13 with standard-library modules (`urllib.request`, `json`, `re`, `pathlib`, `subprocess`, `math`, `os`) and third-party libraries `numpy`, `scipy` (`scipy.optimize.linprog` with HiGHS backend), `sympy`, and `python-flint`.
- **Standalone final verifier (`verify.py`):** Python 3.13 standard library (`fractions`, `sys`) and `python-flint` (`arb`, `acb`, `ctx` at 60-digit precision); zero uncertified floats, zero `assert` statements, strictly offline.
- **CLI and document utilities:** Python `urllib.request` (INSPIRE-HEP, Crossref, SCOAP3, Palomar, Zenodo, LeftToSolve, `mathpreprints.org` sitemap diff, and two arXiv PDF downloads spaced over 6 minutes apart, respecting `Crawl-delay: 15`), `curl` (live `commons_contributions.json` HTTP HEAD/GET checks), `gh` (read-only GitHub issue check on `OpenRSI-Foundation/physics-commons`), `pdfinfo`, `pdftotext`, `pdflatex` (LaTeX math-block verification across all Markdown files), and standard POSIX utilities (`bash`, `cmp`, `sha256sum`, `stat`, `wc`).

## Chronological Log (UTC)

- **2026-12-24T08:42Z — Prior-art and catalog collision checks:**
  - Verified exact match of `PC-004186` against the founding catalog (5,893 entries).
  - Checked live `commons_contributions.json` via HTTP HEAD (`200`, 16,405,327 bytes; zero accepted solutions for PC-4186).
  - Checked `OpenRSI-Foundation/physics-commons` via `gh issue list --state all` for `PC-4186`, `PC-004186`, and `2605.06613`: zero relevant issues (one false-positive number match on an unrelated problem).
  - Queried INSPIRE-HEP for `arXiv:2605.06613` (control number 3152776; published as *Phys. Rev. Lett.* 137 (2026) 241602, DOI `10.1103/h98h-5fcr`) and inspected all 15 citing records: zero solutions to PC-4186.
  - Queried Crossref for `10.1103/h98h-5fcr` (`filter=updates:` count = 0; issued 2026-12-09).
  - Checked Palomar, Zenodo (explicit `AND` queries), LeftToSolve, AIRR index (2,980 entries), `mathpreprints.org` sitemap diff (1 new unrelated ID), and Hexagon/aiXiv records: zero superseding prior art.

- **2026-12-24T08:45Z — Primary literature inspection:**
  - Downloaded and visually inspected all 25 pages of `arXiv:2605.06613v1` and all 8 pages of the published SCOAP3 PDF (*Phys. Rev. Lett.* 137, 241602 (2026)).
  - Verified exact conventions ($m = 1$, $T = 32\pi \sum c_{n,m}\sigma^n\tau^m$, $S_\ell = 1 + i\sqrt{(s-4)/s}\,f_\ell$), Table I primal coordinates ($A = (0,0,0)$, $B \simeq (2.66, 0.0618, 0.0587)$, $C \simeq (-7.06, 0.930, -1.81)$, $D \simeq (-1.41, 0.034, -0.009)$ with $M_2 \approx 3.4$), and documented the missing $1/(32\pi)$ factor in `arXiv:2605.06613v1` Eqs. (11), (A13), (G1) (restored in Eq. (11) of the published PRL).
  - Downloaded and visually verified cited equations/tables in `arXiv:hep-ph/0007101` (Kaiser–Leutwyler Eqs. (10.5)–(10.6), (11.1), pp. 17–20), `arXiv:2106.00364` (Athenodorou–Teper Table 38, p. 78: $SU(\infty)$ $M_{G(0^{++})}/\sqrt{\sigma} = 3.072(14)$, $M_{G(2^{++})}/\sqrt{\sigma} = 4.599(14)$, $M_{G(4^{++})}/\sqrt{\sigma} = 7.182(71)$), and `arXiv:2302.10514` (Della Morte et al. Eq. (6.1), p. 12: $m_P/m_S = 0.356(54)$), plus SCOAP3 PDFs of `1708.06765`, `2011.02957`, `2106.10257`, `2207.12448`, `2210.01502`, and `2509.14170`.

- **2026-12-24T08:55Z — Exact dispersive sum rules and Theorem 1 (all-spin massive $N_4$ bounds):**
  - Derived the exact massive $N_4$ null constraint directly from the twice-subtracted fixed-$t$ dispersion relation around $t = 4/3$ and derived the zero-shift Legendre positive-basis identity.
  - Caught and corrected an early factor-of-2 slip in $2 V p_1 = 4 z_0 P'_\ell$ by cross-checking against symbolic `sympy` expansions.
  - Proved the exact all-spin upper bounds ($g_3 \le 9/8$, $c_{2,0}/c_{1,0} \le 9/128$), ungapped lower bound ($g_3 \ge -99/40$), exact single-$N_4$ ungapped barrier ($g_3 \ge -129/56$), and universal closed-form higher-spin gap bound ($g_3 \ge -12/(L^2 - 4/3)$ for all $L^2 > 4$) via exact positive rational polynomials and a 1-line SOS identity.
  - Used exploratory HiGHS LPs to locate near-optimal $(B, \tilde\nu_4)$ pairs at $L^2 \in \{6, 8, 9, 289/25, 16, 100\}$, caught a spin-truncation overshoot in naive $\ell \le 12$ LPs, and certified sharpened exact-rational all-spin bounds via exact `Fraction` cubic-discriminant Sturm sequences with zero spin truncation.

- **2026-12-24T09:05Z — Construction and zero-quadrature certification of analytic unitary primal families (Theorems 2–3):**
  - Rejected single-variable powers $g_\kappa^k$ ($k \ge 3$) after catching sign changes in $\operatorname{Im}(g_\kappa^k)$ (which violated the $g_3 \le 9/8$ theorem).
  - Constructed Family A ($(\sigma - \mu) h_M(s) h_M(t) h_M(u)$ and pure-$H_3$ limit), proving exact Clebsch–Gordan all-spin unitarity factorization and zero-quadrature `arb` certification (reaching $g_3 < -2.220$ and $c_{1,0}^{\max}(0) > 0.0104$).
  - Constructed Family B ($g_\kappa(s) + g_\kappa(t) + g_\kappa(u) + \frac{1}{2}\kappa(g_\kappa(s) g_\kappa(t) + \text{cyc})$), proving strict monotonicity of the $\ell = 0$ unitarity ratio in $A_{0,g}(s)$ and certifying $\varepsilon_0 = 12$ uniformly over the entire unbounded half-plane $(\kappa, s) \in [1, \infty) \times [4, \infty)$ via compact $[0, 1]^2$ triangular `arb` box covers, giving $\sup_{\kappa \ge 1} c_{1,0}(\kappa)/c_{0,0}(\kappa)^2 < 1/17$.
  - Constructed Family C (near-threshold resonance + pair term), certifying $g_3 > +1.089$.
  - Caught and fixed the `python-flint` `acb.integral` requirement to forward `analytic=analytic` to `.sqrt(analytic=analytic)` in all 80 independent partial-wave spot-checks ($|S_\ell(s)| < 1$, $\operatorname{Im} f_\ell > 0$).

- **2026-12-24T09:25Z — Large-$N_c$ $N_f = 1$ ChPT derivation, spectral tests, and final verification (Theorems 4–5):**
  - Derived the exact $N_f = 1$ Kaiser–Leutwyler $\delta$-expansion through $O(\delta^4)$ across Regimes I, II, and III, including exact $c_{0,0}/c_{1,0} = 4/3$ at $m_q = 0$, subleading $O(N_c^{-4})$ entry of $V_{0,4}$ and $V_{1,2}$, exact 1-loop domination of $c_{2,0}$ in Regime II, and exact unitarized threshold Breit–Wigner scaling $c_{1,0}^{\text{BW}} = O(N_c^{-1}) \to 0$ at $M_{0^{++}} = 2 m_{\eta'}$.
  - Corrected an initial $N_f = 3$ vs. $N_f = 1$ factor-of-$\sqrt{3}$ scale slip in the Witten–Veneziano benchmark ($m_0(3) = \sqrt{2\chi_{\text{YM}}}/F = 495.9\text{ MeV}$) and certified strict 3D interiority via explicit 4-vertex tetrahedra in `arb` for all 12 benchmarks ($N_c \in \{10, 20, 30, 100\}$, $\xi \in \{0, 1/4, 1/2\}$).
  - Abandoned an earlier draft argument claiming uniform smallness $\sup_{s,\ell} |f_\ell| = O(1/N_c)$ after catching that narrow below-inelastic resonances hit $|f_J(M_J^2)| = O(1)$ on peak; all interiority proofs rely strictly on the low-energy Taylor coefficients $(c_{0,0}, c_{1,0}, c_{0,1})$ and convexity of $\mathcal{I}_3$.
  - Executed `verify.py` under clean `env -i` replays (`-W error -I -B`, `-W error -I -B -O`, `-W error -B -s -P -O` with `PYTHONHASHSEED=11, 22`), verified byte-identical output in `check_output.txt`, validated all LaTeX math across all Markdown files with `pdflatex`, and completed static release audits.

- **2026-12-24T10:15Z — Text-only precision and scope revision (`verify.py` and `check_output.txt` unchanged):**
  - Recalibrated Regime III strict-interiority wording across `proof.md`, `README.md`, and `issue_draft.md` to separate the results proved across all of Regime III ($O(1)$ separation from $BC$/$BD$ via Theorem 3(1), decoupling from cusp $B$ via Eq. (5.8), and spectral obstructions in Theorem 5) from strict $\operatorname{int}(\mathcal{I}_3)$ membership (proved unconditionally under (H1)–(H3) in Regimes I–II and on the certified Regime III subsets $c_{0,0} \ge 0, g_3 \in (-2.219, +0.344)$ via Theorem 3(4) and $(x_0, g_3) \in [0, 2] \times [-0.15, +0.15]$ via Theorem 3(3)), explicitly recording $c_{0,0} < 0$ and $g_3 \in [+0.344, +9/8]$ (including $g_3^{\text{BW}} \to 9/8$ as $M_{0^{++}} \to 2 m_{\eta'}^+$) as open in Section 7.
  - Corrected the sign of the $\tilde\Lambda_2$ term in Eq. (5.3) to $-\frac{1}{2} F^2 \tilde\Lambda_2 M_0^2 \psi \sin\psi$ (matching Kaiser–Leutwyler `arXiv:hep-ph/0007101` Eq. (10.6), printed pp. 17–19 / PDF pp. 18–20), replaced `-300/255.67` with the exact rational `-900/767` in the Theorem 1 table, removed the exclamation point in Section 1.1, and renamed the dispersive variable $z_0 - 1 = 8/(3d)$ to $q$ in Eq. (1.5) and Section 2 to avoid reusing $y = \bar t$.
  - Added the explicit analytical derivation of the Family C $x \ge 10^5$ tail bounds ($R_2^{\text{tail}}, R_0^{\text{tail}}$) to Section 3.4 and noted explicitly in Section 5.3 that the 12 finite-$N_c$ benchmarks set $c_{0,1} = c_{0,1}^{\text{1-loop}}$ ($O(p^6)$ low-energy constants set to zero).
  - Updated tool attribution above to separate Python `urllib.request` fetches from `curl` (`commons_contributions.json`) and list routine stdlib/POSIX utilities; re-validated all Markdown math with `pdflatex`, re-ran both static release scanners, and verified byte-identity of `verify.py` and `check_output.txt`.
