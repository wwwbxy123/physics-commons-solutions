# PC-90833 Work Log (UTC)

All timestamps below are UTC on `2026-12-25`. Work was carried out by an AI agent on PC-90833 (`OpenRSI-Foundation/physics-commons#6876`).

---

## 1. Chronological Log

- **2026-12-25 04:43–04:50Z (Intake and literature check):** Read the problem statement (`#6876`) and checked existing issue filings for PC-90833 (zero competing solutions; `#6876` contained only automated intake comments). Downloaded four primary arXiv papers (PDFs converted to text via `pdftotext`, no page images used) covering weak-coupling Hubbard Hartree–Fock bounds and single-Van-Hove Stoner / supermetal physics; recorded exact byte sizes and SHA-256 digests in Section 3.
- **2026-12-25 04:50–05:00Z (Direction analysis and abandoned attempts):** Assessed both directions (disproof vs. upper bound) and ruled out several approaches (Section 2). Established the exact trigonometric + continuous layer-cake + Hardy–Littlewood rearrangement + Beta-integral proof of the global strip-measure bound $\nu_s(E_0, \Delta) \le C_{\mathrm{strip}} \Delta^{3/4}$ ($C_{\mathrm{strip}} = 4\sqrt{2}\Gamma(1/4)^2/\pi^{5/2}$), yielding global $3/4$-Hölder continuity of the IDOS, uniform kinetic convexity $c_K m^{7/3}$, and discrete-to-continuum quantile error $\le 5\pi/L$ (Lemma 1).
- **2026-12-25 05:00–05:18Z (First-order and second-order operator architecture):** Formulated the canonical particle-hole decomposition $n_{r\sigma} - \rho_\sigma = d_{r\sigma} + b^*_{r\sigma} + b_{r\sigma}$ relative to nested Fermi seas $F(N_\sigma)$, proved the weighted three-fermion anti-commutator bound $\{R_{p_1}, R_{p_1}^*\} \le 4 U^2 \max(\rho_A^{(w)}, \rho_B^{(w)}, \rho_C^{(w)})^2$ (Lemma 2), derived geometric-shell bounds for double and triple products ($r = 8$, Lemmas 3–4), constructed the Laplace-damped unitary Schrieffer–Wolff transformation $e^S$ with $\phi_\kappa(E) = \int_0^{\kappa^{-1}} e^{-\tau E}\,d\tau$ ($\kappa = U^{8/9}$), derived four uniform Gronwall bounds under $e^{tS}$ (Lemma 6), the $4+3+2+1$ contraction expansion of $[S, W_\kappa]$ (Lemma 7), and the finite-volume nested-Fermi-sea telescoping bound for $\widetilde{E}^{(2)}_\kappa$ (Lemma 8).
- **2026-12-25 05:18–05:26Z (Initial script and draft verification):** Built an initial verification script in `sympy` and `python-flint` (`arb`/`acb_mat`, zero float literals), replacing floating-point eigenvalue checks with certified interval Cholesky factorization (Sylvester's criterion) and fixing three early mistakes caught during testing: (i) Euler reflection $\Gamma(1/4)\Gamma(3/4) = \pi\sqrt{2}$ handled explicitly in the symbolic Beta-integral check; (ii) telescoping order corrected to $(1, 2, 4, 3)$ in Lemma 8 so both $\varepsilon(p_1) \ge \varepsilon(h_1)$ and $\varepsilon(p_2) \ge \varepsilon(h_2)$ hold pointwise in all four terms; (iii) core factor $r^2 = 64$ fixed in $C_{\mathrm{tr},0}$ (since $\Lambda_{K_L} < r \eta_L = 8\eta_L$).
- **2026-12-25 05:27–05:49Z (Line-by-line self-audit and structural upgrade):** Performed a complete line-by-line mathematical audit of the draft proof before freezing and identified three errors, all of which were resolved cleanly:
  1. *Monotonicity of the regularized denominator (Lemma 1b(3), Lemma 7(1), Lemma 8):* Noticed that $E \mapsto (1 - e^{-E/\kappa})^2 / E$ is not monotonically decreasing on $[0, \infty)$ (it vanishes at $E = 0$ and peaks near $E \approx 1.256 \kappa$), so passing from $E_I \ge E'$ to $(1 - e^{-E'/\kappa})^2/E'$ fails when $E' = 0 < E_I$. Fixed without changing $C_2$ by stating Lemma 1b(3) for the genuinely non-increasing Laplace function $\phi_\kappa(E) = \int_0^{\kappa^{-1}} e^{-\tau E}\,d\tau$ and using $(1 - e^{-E_I/\kappa})^2/E_I \le \phi_\kappa(E_I) \le \phi_\kappa(E')$.
  2. *Scaling bug in shell cross-term bound for $V_{\mathrm{cross}}$ (old Lemma 3b):* Caught a hidden $L^2$ factor in a momentum-space Cauchy–Schwarz step for off-diagonal shell terms $P^{(1)}_{i,i'}$ (which had passed on $2 \times 2$ only because $|S_{i'}| = 1$ there), and constructed an explicit coherent-state counterexample showing that $\pm V_{\mathrm{cross}} \le C_1 U \mathbb{T}^{(1/2)}_{>\Lambda_K} + C_2 U \Lambda_K^{5/4} L^2$ is in fact false as $\Lambda_K \to 0$. Replaced the broken bound with a cleaner, completely rigorous architecture: keep $V_{\mathrm{even}} = V_1 + V_2$ in Lemma 3(2); prove a one-line site-wise Cauchy–Schwarz + Lemma 4(1) bound for unconjugated $V_{\mathrm{cross}}$ (Lemma 4(2)); and write $e^S V_{\mathrm{cross}} e^{-S} = V_{\mathrm{cross}} + \int_0^1 e^{tS}[S, V_{\mathrm{cross}}] e^{-tS}\,dt$, bounding $[S, V_{\mathrm{cross}}]$ via its exact contraction expansion (Lemma 7b: zero 3-contractions by disjointness of $F_\sigma$ and $F_\sigma^c$, 2-contractions bounded by $O(U^{16/9} \mathcal{N} + U^{16/9} \mathbb{T}^{(1/2)}_{>\Lambda_K})$, 1-contractions in $[B, X^+]$ bounded by $O(U^{10/9}\mathbb{T} + U^{10/9}\mathbb{T}^{(1/2)}_{>\Lambda_K})$, and $[B^*, X^+]$ bounded by sharp $O(U \mathbb{T} + U^3 L^2)$ via a weighted $\tau$-integral $\gamma(\tau) \propto \min(1, (\tau/T_1)^{-9/8})$). This also tightened $C_{\mathrm{HF}}^*$ from $16\,044$ to $6\,863$ and $C_*$ from $6\,892\,060$ to $3\,518\,408$.
  3. *Arithmetic prefactor in Lemma 6(3):* Caught $2 \cdot 64 \cdot 2^{5/2} = 512\sqrt{2}$ (previously $256\sqrt{2}$) in $C_{\mathbb{T}_\kappa}$, and explicitly included $\Lambda_c$ and $\Lambda_{\mathcal{N}}$ in $L_1(U)$ and $L_2(U)$.
- **2026-12-25 05:40–05:50Z (Final certification and freeze):** Rewrote `verify.py` (1,429 lines, 421 certified checks) to certify every identity and operator inequality of the upgraded proof—including the unconjugated $V_{\mathrm{cross}}$ inequality for both particle and hole densities, the exact $K_-(\tau) = K_{-,2}(\tau) + K_{-,1}(\tau)$ contraction expansion and all six Parseval identities on the $2 \times 2$ torus, the nonzero $K_+(\tau)$ identity and its Cauchy–Schwarz inequality on a 4-site 1D ring in sector $(2, 2)$, and both Duhamel identities. Verified under isolated `env -i` execution in normal and `-O` modes, rewrote `PROOF.md` and `README.md`, linted formatting and 10-gram overlap, wrote `log.md`, and froze the release package with its SHA-256 manifest.

---

## 2. Failed and Abandoned Approaches

1. **Disproof via ferromagnetic lower bound ($m \ge c U^3$):** Proving spontaneous ferromagnetism at weak coupling requires upper-bounding a polarized trial state below a rigorous lower bound for the unpolarized sector by an $O(U^7)$ margin. At $U \to 0^+$, the dispersion has no flat band or Nagaoka/Lieb mechanism, and physics results [2, 3, 4] indicate avoided Stoner order rather than weak-coupling ferromagnetism. Abandoned.
2. **Single-mode spin-flip unitary $W$ swapping $(k,\uparrow) \leftrightarrow (k',\downarrow)$:** Attempting to compare $(N_\uparrow, N_\downarrow)$ and $(N_\uparrow - 1, N_\downarrow + 1)$ directly via a mode-swap unitary disrupts the $O(U^2)$ correlation energy per mode. Moreover, when $m \ll U^{6/7}$, the Fermi-surface smearing width $w \sim U^{8/7}$ allowed by $\langle \mathbb{T} \rangle \le C U^2 L^2$ exceeds the Fermi-level splitting $\Delta_\mu \sim m^{4/3}$, preventing $O(1)$ control of $f_\uparrow(k) - f_\downarrow(k')$. Abandoned.
3. **Un-expanded Cauchy–Schwarz on $V_{\mathrm{cross}}$ with a single cutoff before conjugation:** Applying $\pm U n_{r\sigma,\alpha}(b^*_{r,-\sigma} + b_{r,-\sigma}) \le \gamma \mathcal{N}_{\sigma,\alpha} + (U^2/\gamma) \sum_r n_{r\sigma,\alpha} n_{r,-\sigma,+} n_{r,-\sigma,-}$ *before* conjugating by $e^S$ and splitting $\mathcal{N}$ directly gives only an $O(U^{28/11}) L^2$ error (hence $m = O(U^{12/11})$). Attempting instead to bound $V_{\mathrm{cross}}$ by $C_1 U \mathbb{T}^{(1/2)}_{>\Lambda_K} + C_2 U \Lambda_K^{5/4} L^2$ via off-diagonal shell decomposition failed (as proved by the coherent-state counterexample above). Both were superseded by the exact Duhamel identity $e^S V_{\mathrm{cross}} e^{-S} = V_{\mathrm{cross}} + \int_0^1 e^{tS}[S, V_{\mathrm{cross}}] e^{-tS}\,dt$ (Lemmas 4(2) and 7b), which recovers sharp $O(U^3) L^2$ and $m = O(U^{9/7})$.
4. **Graf–Solovej correlation-inequality bootstrap (as in [1]):** Adapting Bach & Poelchau (1997, reviewed in [1]) to the $\lvert E \rvert^{-1/4}$ singularity yields only $O(U^{14/11})$ relative to unrestricted Hartree–Fock. Superseded by Theorems A and B ($O(U^2)$ and $O(U^3)$ relative to the uniform Fermi sea).
5. **Higher-order Schrieffer–Wolff ($e^{S_2}$) toward $O(U^4)$:** Eliminating the $O(U^3)$ remainder to reach $O(U^4)$ ($m = O(U^{12/7})$) would require cancelling six-body and mixed terms in $[S, V_{\mathrm{even}}]$ and $[S, V_{\mathrm{cross}}]$, re-engineering the one-contraction $O(U^{28/9})$ remainders, and bounding 12-dimensional $E^{(3)}$ sector differences, while still falling well short of the Milestone $O(U^3)$ ($O(U^7)$ energy precision). Deferred as future work.

---

## 3. Opened Sources (Verified Local Copies)

Only the four sources listed below were opened and inspected. Bach & Poelchau (1997) and Graf & Solovej (1994) are discussed solely via the secondary exposition in source [1].

| Ref | arXiv ID & publication status | PDF bytes | PDF SHA-256 | Extracted `.txt` bytes | Extracted `.txt` SHA-256 |
| :--- | :--- | :--- | :--- | :--- | :--- |
| [1] | `arXiv:2209.02361v1` (Wojtkiewicz & Chankowski, 2022; unrefereed arXiv preprint version of *Rep. Math. Phys.* 92, 227–241, 2023) | `197108` | `58ff194b9ce922b01240966f95e2faac373152ef2456ab3152219f9bcd290083` | `33862` | `f46a5b94f16ce8d5fa67c0ecd102c62f9ed56dc2ddd8b85f2448486f9753e012` |
| [2] | `arXiv:1905.05188v2` (Isobe & Fu, 2019; arXiv preprint version of *Phys. Rev. Research* 1, 033206, 2019) | `3552116` | `d6a5aeb00f3189803b86e7fd9eec510e67e4c188004afb61f5ac14fa152369fe` | `140618` | `8850253ec23f457f19842771ebc256d34378917fc75e85a6bff56ab8413805c2` |
| [3] | `arXiv:2408.05572v1` (Ojajärvi, Chubukov, Lee, Garst, Schmalian, 2024; arXiv preprint version of *npj Quantum Mater.* 9, 105, 2024) | `1156558` | `d74a13f6c928c8a95a91023f3abcf9ccc18aad80322a1bb45ea179181f94dc9d` | `77930` | `8981e5a7e0dda5996217f8e70d009be278ced289b5a99458bf066db034710a48` |
| [4] | `arXiv:2605.28761v1` (Tupitsyn, Currie, Chubukov, Svistunov, Kozik, Prokof'ev, 2026; arXiv preprint version of *Phys. Rev. Lett.* 137, 266502, 2026) | `7873290` | `78003c486a1e18764d03760fff5a0ef79906a58ec23592c4a40547aed1cd909e` | `32983` | `8fc5394577c8351a8c11588997b3ab990f140e431784a40939ee59a03e27922f` |

---

## 4. Verification Record

Final verification of `verify.py` (Python 3.13 with `sympy` and `python-flint`):
- **AST static audit:** `1429` lines, `0` `assert` statements, `0` `__debug__` references, `0` floating-point literals.
- **Isolated normal run:** `env -i PATH=/usr/bin:/bin OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -I -B -W error verify.py` (with the environment's Python 3.13 binary) — exit code `0`, `0` B stderr, `421` checks passed, ends with `VERIFIED`, elapsed `5.87s`, max RSS `97336 KB`.
- **Isolated `-O` run:** same command with `-O` — exit code `0`, `0` B stderr, stdout byte-identical to normal run and to `check_output.txt`, elapsed `4.91s`, max RSS `98340 KB`.
- **CLI rejection (`--extra`):** both normal and `-O` invocations with `--extra` exited with status `2` and `0` B stdout.
- **Formatting and source-overlap audit:** `PROOF.md` and `README.md` verified LF-only, single trailing LF, balanced inline and display math delimiters and braces, zero raw pipes in GFM table math, zero disallowed delimiters, zero bare HTML tags; 10-gram overlaps with extracted source texts consist solely of bibliographic author/title strings in the reference list.

---

## 5. Sibling File Digests (excluding `log.md`)

| File | Lines | Bytes | SHA-256 |
| :--- | :--- | :--- | :--- |
| `PROOF.md` | `655` | `100304` | `8ca0cf5b9abb6c0b2667f181e67a2214ef2a7b41572ea4c192e81f4f14371de1` |
| `README.md` | `46` | `7287` | `66d8286871913c92c24b867058271e86d4c3bb7873a3a998666b57e83225c7e1` |
| `verify.py` | `1429` | `65897` | `459e864321e50ac3860d017fb2f969e795f1399a845700b821a7ae7dc238e20b` |
| `check_output.txt` | `60` | `2915` | `24670dc83b95b06048d2a3c065364ea4f48745e30eb96f8f7abf3d0d7a8e2d90` |
