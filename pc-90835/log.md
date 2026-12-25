# Work and Verification Log — PC-90835

## 1. Timeline (UTC, 2026-12-25)

- **04:43–04:55 UTC:** Reviewed problem specification for PC-90835 (3D two-species nonreciprocal Ising model under continuous-time heat-bath Glauber dynamics). Confirmed zero competing submissions. Downloaded and converted background literature via `pdftotext` (spaced $\ge 15$ s between arXiv requests): Avni et al. PRL (2025), Avni et al. PRE (2025), and two Köppl (2026) unrefereed preprints.
- **04:55–05:06 UTC:** Assessed tractability of the full Main Task and full Related Question. Identified fundamental obstructions in the low-temperature swap/ordered regime (absence of Gibbs/reversibility structure and local-equation counterexamples on Bethe lattices). Pivoted to establishing a rigorous partial result characterizing an unbounded disorder regime strictly beyond $6\tanh J + \tanh K < 1$ plus a matching metastability barrier below $K = 6J$.
- **05:06–05:18 UTC:** Developed and tested four complementary rigorous methods:
  1. Four-state on-site optimal Markovian coupling with weighted distance $w_a$ ($a \in [1, 2]$) and weighted $\ell^\infty$ seminorm (Theorem 1), including the purely analytic proof of strict dominance over $\{6\tanh J + \tanh K \le 1\}$ via $a = 2 - \frac{1}{4}\tanh K$.
  2. $\ell^p$-hybrid Walsh–Fourier contraction on periodic tori $\Lambda_n$ retaining the exact skew-symmetric on-site rotation $b_0 R_x$ on $U_1$ and exact $b_0$ cancellation on $U_2$ (Theorem 2). Derived exact closed forms for $c_{4/3}$ and $c_{3/2}$, cancellation-free $D_m, E_m$ identities, and monotonic residual $\delta(u_w)$ enclosures certifying the entire unbounded wedge $K \ge 6J + 0.67$ and the uniform horizontal strip $(0, 0.126] \times (0, \infty)$.
  3. Subcritical 3D Ising log-Sobolev perturbation (Theorem 3) and constructive self-avoiding-walk bound up to $c_8(\mathbb{Z}^3) = 387966$ (Corollary 3.1). Downloaded and read peer-reviewed Bauerschmidt–Dagallier (2024) and Duminil-Copin–Tassion (2016) to verify exact normalizations.
  4. Thinned seed-flip plus self-avoiding-walk causal-chain metastability persistence bound below $K = 6J$ (Theorem 4).
- **05:18–05:43 UTC:** Built and refined `verify.py` using `sympy` exact algebra and 50-digit `python-flint` `arb` ball arithmetic (native `arb.union` interval enclosures, zero `assert`, zero `__debug__`, zero floating-point literals or casts). Resolved interval-wrapping width issues via cancellation-free $D_m, E_m$ and residual $\delta(u_w)$ forms and added $p = 11/8$ to certify the strip bridge $[0, 0.126] \times [0.35, 0.70]$. Prepared `PROOF.md`, `README.md`, and `log.md`, verifying bibliography titles against opened texts and checking 10-gram overlap (`0` non-bibliographic hits).
- **06:02–06:07 UTC:** Completed technical revision addressing six proof and verification items:
  1. Corrected the Theorem 1 asymptotic high-$K$ threshold from the invalid $\tanh c \to 1$ limit ($\frac{1}{2}\ln 11 \approx 1.19895$) to the exact quadratic root $c_{\mathrm{exact}} = \frac{1}{2}\ln\!\bigl(\frac{21 + \sqrt{577}}{4}\bigr) \approx 1.210415$ ($a^* = \frac{\sqrt{577} - 21}{2} \approx 1.510412$, solving $6d^2 - 25d + 2 = 0$) and explicit coarse uniform-in-$J$ bound root $c_{\mathrm{coarse}} = \frac{1}{2}\ln\!\bigl(\frac{11 + \sqrt{145}}{2}\bigr) \approx 1.222077$ (solving $6d^2 - 13d + 1 = 0$), certifying both symbolically and numerically in `verify.py`.
  2. Added the explicit 4-line bridge in Corollary 3.1 (Section 5.3) proving $J_{\mathrm{SAW}} \le J_c(\mathbb{Z}^3)$ via $\varphi_{\Lambda_r}(J) \to 0$ (Duminil-Copin–Tassion 2016) and $\chi(J) = \lim_{\Lambda \uparrow \mathbb{Z}^3} \chi_\Lambda^{\mathrm{free}}(J) \le \chi_{\mathrm{SAW}}(J)$ via FKG Gibbs uniqueness.
  3. Corrected the classical Dobrushin area from $\approx 0.168$ to $\approx 0.115950$ and certified it inside $[0.115949, 0.115950]$ in `verify.py`.
  4. Refined the uncertified-complement description in `PROOF.md` and `README.md` to include the intermediate subcritical gap between $\mathcal{D}_1 \cup \mathcal{D}_2$ and $\mathcal{D}_3$.
  5. Made the initial-agreement hypothesis $\sigma(0)|_{U^\circ} = \eta(0)|_{U^\circ}$, integer requirement $R \in \mathbb{Z}_{\ge 0}$, and infinite-$U$ almost-sure chain-termination proof explicit in Lemma 2.1, and made unordered nearest-neighbor edges $\{x, y\}$ explicit in Theorem 3.
  6. Replaced wide 50-digit `arb` ceiling balls for $T, R$ at $J \in \{0.20, 0.202\}$ in `verify.py` Section 4.5 with exact zero-radius dyadic integer witnesses $T \in \{2^{65}, 2^{78}, 2^{135}, 2^{578}, 2^{1830}\}$ ($R = 55 T$, $M = 2 R$), re-running full isolated verification (`155/155` checks passed, `VERIFIED`, `5.724 s`).

## 2. Opened Sources

Every external reference cited in `PROOF.md` and `README.md` was opened locally and read via `pdftotext` plain-text extraction. Exact file sizes and SHA-256 digests:

| Source | Status | Logical Role | File | Bytes | SHA-256 |
| :--- | :--- | :--- | :--- | ---: | :--- |
| Bauerschmidt & Dagallier, *Comm. Pure Appl. Math.* **77**, 2568–2576 (2024), arXiv:2202.02301v2 | Peer-reviewed | Invoked (Thm 3, Sec. 5.1: Thm 1.1, Eq. (1.7)) | `2202.02301.pdf` | 146,099 | `689cd13569a7207f82def9f81a5248247d4aa837e497557b57a9d20d0a1e048e` |
| — (plain text extraction) | — | — | `2202.02301.txt` | 21,512 | `3d54b17abbabf90726229ba55a82ece8f499e9408ae7e14087afbccdc12f1711` |
| Duminil-Copin & Tassion, *Comm. Math. Phys.* **343**, 725–745 (2016), arXiv:1502.03050v3 | Peer-reviewed | Invoked (Thm 3 & Cor. 3.1, Secs. 5.1, 5.3: Thm 2.1(2), Sec. 2.1, Griffiths' inequality) | `1502.03050.pdf` | 644,308 | `8c204312d67bfd156d09ac803316922bffa629c64c65f9c6a1121d95123aae04` |
| — (plain text extraction) | — | — | `1502.03050.txt` | 47,595 | `a48ab2701b632440ef441b53919562320237cf220ed77417f93d9c75ac78699e` |
| Avni, Fruchart, Martin, Seara & Vitelli, *Phys. Rev. Lett.* **134**, 117103 (2025), arXiv:2311.05471v3 | Peer-reviewed | Context only | `2311.05471v3.pdf` | 2,297,121 | `4470b999277b50582d7fc667f10521af2a1b34bb0b2a039dc3570a8144212f6d` |
| — (plain text extraction) | — | — | `2311.05471v3.txt` | 46,299 | `6bec2be9b5dcfb19185bc5c7b7a12ff3655f574deba88a33db1bca6492c5d70f` |
| Avni, Fruchart, Martin, Seara & Vitelli, *Phys. Rev. E* **111**, 034124 (2025), arXiv:2409.07481v2 | Peer-reviewed | Context only | `2409.07481v2.pdf` | 8,109,899 | `92b7f2e53ace25e692765e9e5c2eb1cdb0602837bdece59c435da54c716c7735` |
| — (plain text extraction) | — | — | `2409.07481v2.txt` | 189,272 | `4164245aff66cf7ad0fab30cd2e551dd7d8c93d12c7e2b94bbcce582c925baeb` |
| Köppl, arXiv:2602.22104v1 (25 Feb 2026) | Unrefereed preprint | Context only | `2602.22104v1.pdf` | 406,573 | `597064aee17b861aa352a12b3b6423c37f3ddb918449c6e17aca4c85b97eca4f` |
| — (plain text extraction) | — | — | `2602.22104v1.txt` | 47,121 | `13e930d586373a6061c059f54eb5dcb66f36a05abf825bca810ac5a50977f4c3` |
| Köppl, arXiv:2612.36902v1 (22 Dec 2026) | Unrefereed preprint | Context only | `2612.36902v1.pdf` | 394,403 | `4647dc3150be9bbdb793d103d1153a87aa3b879ded082ca6ed61f2c0da007c1a` |
| — (plain text extraction) | — | — | `2612.36902v1.txt` | 61,059 | `3b7cfa45077b5c0b72ade859942c35a30c9b59b9301714a396420982e33c7cba` |

## 3. Failed and Abandoned Approaches

- **Full Main Task (global oscillation existence/non-existence) and full Related Question (absence of static order for all $J, K > 0$):** Proving persistent oscillations for a continuous-time finite-range finite-state positive-rate interacting particle system on $\mathbb{Z}^3$ remains open, and ruling out static order globally is blocked by the absence of detailed balance/Gibbs structure in the low-temperature droplet regime (and the existence of static-order solutions to local equations on the degree-6 Bethe lattice).
- **2-site dimer block coupling LP:** Numerically explored a 16-state two-site block coupling; because worst-case neutral boundary conditions on an internal dimer leave the critical threshold at $1 - 3\tanh(2J)$, the gain over Theorem 1 was $< 0.001$ in $J$. Abandoned in favor of Theorems 2 and 3.
- **Finite-time decoupled Duhamel $P_T^{(0)}$ coupling:** Contracting over a fixed horizon $T$ by perturbing around the $J = 0$ single-site four-state chain gave an asymptotic wedge $K - 6J > 1.44$, strictly weaker than both Theorem 1 ($1.21042$) and Theorem 2 ($0.67$). Abandoned.
- **Polygonal (octagon) inner norms in $\mathbb{R}^2$ and pure $L^2(\mu_0)$:** Polygonal $\mathbb{R}^2$ norms yielded a $2.6\times$ larger wedge offset than smooth $\ell^p$ norms ($p \in [1, 2]$); pure $L^2(\mu_0)$ without an outer $\ell^1$ sum fails in infinite volume because $\|\delta_{+1}/\mu_0\|_{L^2}$ diverges exponentially with volume.
- **Earlier calculation errors caught and fixed:**
  - Initially omitted a factor of $2$ in the $d_H = 2$ off-site drift ($6\delta$ instead of $12\delta$); caught by comparing against the branching-number Green's function. An intermediate asymptotic simplification also took $\tanh c \to 1$ at finite $c$, giving $\frac{1}{2}\ln 11 \approx 1.19895$; this was replaced with the exact quadratic root $c_{\mathrm{exact}} = \frac{1}{2}\ln\!\bigl(\frac{21 + \sqrt{577}}{4}\bigr) \approx 1.210415$ ($a^* = \frac{\sqrt{577} - 21}{2} \approx 1.510412$) and coarse uniform-in-$J$ root $c_{\mathrm{coarse}} = \frac{1}{2}\ln\!\bigl(\frac{11 + \sqrt{145}}{2}\bigr) \approx 1.222077$.
  - Replaced naive $\frac{1}{2}|\tanh(E \pm K) - \tanh(E)| \le \frac{1}{2}\tanh K$ (false at $E = -K/2$) with the exact Mean Value Theorem bound $\frac{1}{2} K$ in Theorem 3.
  - Replaced an erroneously fetched arXiv ID (`1506.06630`, unrelated note) with the true Duminil-Copin–Tassion paper (`1502.03050`) and deleted the wrong file.
  - Replaced manual `arb(mid, rad)` wrapping and raw `>` ball comparisons with native `arb.union`, `arb.max`, and `arb.min`, and replaced wide `arb.ceil()` balls for $T, R$ at $J = 0.20, 0.202$ with exact zero-radius dyadic integer witnesses $T = 2^k$.

## 4. Verification Environment and Results

- **Environment:** Python `3.13.18`, `python-flint` `0.9.0`, `sympy` `1.14.0`, single-threaded (`OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1`, `nice -n 10`).
- **Normal isolated run (`-I -B -W error`):** exit code `0`, `0` bytes stderr, `155` checks passed, `0` failed, ends with `VERIFIED`, wall time `5.724 s` (`5.180 s` user, `0.541 s` sys).
- **Optimized isolated run (`-I -B -O -W error`):** exit code `0`, `0` bytes stderr, stdout byte-identical to `check_output.txt`.
- **Unexpected CLI argument (`--extra`, normal and `-O`):** exit code `2`, `0` bytes stdout.
- **AST audit of `verify.py`:** `0` `assert` statements, `0` `__debug__` references, `0` floating-point literals, `0` `float()` calls.
- **Formatting and overlap audit:** All files LF-only (`0` CR bytes) with single trailing LF; `PROOF.md`, `README.md`, and `log.md` have balanced `$`/`$$`/braces, `0` disallowed math delimiters, `0` raw `|` inside table math, `0` bare HTML-like tags, and `0` non-bibliographic 10-gram overlaps against all six opened source texts.

## 5. Sibling File Checksums (SHA-256)

| File | Lines | Bytes | SHA-256 |
| :--- | ---: | ---: | :--- |
| `PROOF.md` | 551 | 94,016 | `bc4e5ad6d451320a1134fe451759843ad2e6f384b5e622b0a2c1ad4e5781f6cc` |
| `README.md` | 58 | 6,782 | `1243265fbcea79b020e3387b7819c2d37675b4ee93fb7f2afbaef98503e1f46a` |
| `verify.py` | 746 | 34,692 | `8d1a3deffe3f66c4be29fec3c3cfc8b3924a596c56f8d6db84df15102e7ae907` |
| `check_output.txt` | 61 | 7,170 | `1dcf5cee760da984a0fde8394a4ad37644f859cce7723076e477449c237dcff7` |
