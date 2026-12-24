# Research and Verification Log — PC-90804

## 1. Problem Statement

- **File:** `problem.md` (PC-90804, issue `#5825`, *First-order melting of the vortex lattice in the three-dimensional lowest-Landau-level Ginzburg–Landau model*, 126 lines)
- **SHA-256:** `7a67bcb11bb749e1234c6c53be66615e447374bd566b9274147bed082704e772`
- **Action:** Read in full.

## 2. Downloaded and Inspected Literature (PDF to text via `pdftotext`)

Only sources in this section are cited in `PROOF.md` (except the discarded entry at the end).

1. **`[LR04]`** D. Li and B. Rosenstein, *Supercooled vortex liquid and quantitative theory of melting of the flux line lattice in type II superconductors*, arXiv:cond-mat/0305256v1 (12 May 2003); Phys. Rev. B 70, 144521 (2004).
   - **URL:** `https://arxiv.org/pdf/cond-mat/0305256v1`
   - **SHA-256:** `0fab34a64f0f791f6d2b539b18937f9182f5a27c2ab0561ee2403265233e3f8b`
   - **Verified content:** Extracted text lines 1–700 (and targeted grep for Eq. (17) and `2.848`); verified Eqs. (1)–(22), including $g_1^{\mathrm{sol}} = 2.848 |a_T|^{1/2}$ and the Gaussian free energy (Eqs. (18)–(19)), plus the 1.8% magnetization jump remark.

2. **`[RL10]`** B. Rosenstein and D. Li, *Ginzburg–Landau theory of type II superconductors in magnetic field*, arXiv:0905.4224v1 (26 May 2009); Rev. Mod. Phys. 82, 109–168 (2010).
   - **URL:** `https://arxiv.org/pdf/0905.4224v1`
   - **SHA-256:** `8ea07b8e4e902ea3b279a6f1d4a1a5b9f2203e9ef99d1365166428806c350d60`
   - **Verified content:** Header/abstract and targeted excerpts for Eq. (213) (four-loop series `4 a_T^{1/2} + 4/a_T - 17/(2 a_T^{5/2}) + 907/(24 a_T^4)`), Eq. (250) (`\Delta m / m_s = 0.018`), and Sec. III.E.3 (Gaussian upper bound on energy).

3. **`[AR94]`** A. Abdesselam and V. Rivasseau, *Trees, forests and jungles: a botanical garden for cluster expansions*, arXiv:hep-th/9409094v1 (16 Sep 1994).
   - **URL:** `https://arxiv.org/pdf/hep-th/9409094v1`
   - **SHA-256:** `6498535d584bd935cd3d57f565d9c662c4fccbba31f623850431d2de3b4d8bee`
   - **Verified content:** Header/abstract, Theorem II.1 (Brydges–Kennedy forest formula, p. 3), and Theorem III.1 (Taylor forest formula, p. 13).

4. **`[MR07]`** J. Magnen and V. Rivasseau, *Constructive $\phi^4$ field theory without tears*, arXiv:0706.2457v1 (18 Jun 2007).
   - **URL:** `https://arxiv.org/pdf/0706.2457v1`
   - **SHA-256:** `5a7d98b92932b2e628b924c61a32900ef6d6bea3713ac59388f0bf4bea7f9ffb`
   - **Verified content:** Extracted text lines 1–780 (Introduction, Sec. 2 loop vertex expansion, and Sec. 3 setup).

5. **`[Ch26]`** Q. Cheng, *The Abrikosov ratio in the lowest Landau level: sharp values, rigidity, and stability*, arXiv:2612.12459v1 (8 Dec 2026), unrefereed preprint.
   - **URL:** `https://arxiv.org/pdf/2612.12459v1`
   - **SHA-256:** `7a983c4439ea49ae1acb10ced4c24af49b34e22da39bf4fe674c5d8f0ba1e294`
   - **Verified content:** Extracted text lines 1–300, abstract, Theorem 1.1 (conditional on a planar Gaussian Fourier certificate `(G)`), and Secs. 2.2–2.3 overlap-measure and Gaussian-minorant formulation. Not used in any unconditional proof in `PROOF.md`; cited only for context in Lemma 5.1 and the final remark.

6. **`[DFS26]`** G. Di Fratta and V. V. Slastikov, *The triangular Abrikosov constant and the Thomas–Fermi $\Gamma$-limit of rotating Bose–Einstein condensates*, arXiv:2611.17543v1 (12 Nov 2026), unrefereed preprint.
   - **URL:** `https://arxiv.org/pdf/2611.17543v1`
   - **SHA-256:** `be2be58e96f665b581de55e7e863a33051e84a46f8aa97e03a86d12ed2b263b8`
   - **Verified content:** Extracted text lines 1–120, Theorem 8.1 excerpt (lines 3808–3827), and Sec. 8.2 weighted-Poisson lower-bound criterion heading/excerpt; confirmed that $\beta_* = b_\triangle$ is conditional on an external unrefereed sharp Gaussian-minorant theorem. Not used in any unconditional proof in `PROOF.md`; cited only for context in Lemma 5.1 and the final remark.

### Discarded / Wrong-ID Download (Not Cited)

- **URL:** `https://arxiv.org/pdf/0706.2455` (downloaded by typo when seeking `0706.2457`; unrelated paper on Hilbert–Blumenthal varieties).
- **SHA-256:** `fd2d75d1787727db7bd2e83df50822e19a387b2476f80760788ef998f786c7ad`
- **Action:** Verified irrelevant, removed from local reference directory, not cited.

## 3. Abstract-Only API Queries (Not Downloaded, Not Cited)

- Queried `https://export.arxiv.org/api/query` for prior rigorous results on 3D LLL Ginzburg–Landau melting, thermodynamic limits, loop vertex expansions, and the Abrikosov problem (including 2023–2026). Inspected metadata/abstracts only for `arXiv:2404.06085v2`, `arXiv:2612.37587v1`, `arXiv:cond-mat/0302282v2`, `arXiv:1010.2866v1`, `arXiv:1308.5446v2`, `arXiv:1406.7428v2`, `arXiv:1006.4617v1`, `arXiv:2305.08399v4`, and `arXiv:2606.03856v1`. None of these PDFs were opened and none are cited in `PROOF.md`.
- Also ran web searches confirming no published rigorous proof resolving (F) vs. (C), existence of $\lim_m g_m$, or high-temperature analyticity of the 3D LLL Ginzburg–Landau model.

## 4. Verification Runs

- **Initial draft run** of `verify.py` (Python 3.13.18, `numpy 2.5.5`, `mpmath 1.3.0`, `sympy 1.14.0`, flags `-I -B -W error`, `env -i PATH=/usr/bin:/bin`, single-threaded BLAS): 38/40 checks passed; 2 failed due to `phi_m1` truncation `P=8` (`err=5.367e-12` vs `1e-13`) and IEEE-754 rounding in `1.0 - 0.5 * 0.64` (`0.6799999999999999 < 0.68`).
- **Fixes applied:** Increased `P=8` to `P=14` in `phi_m1`; replaced float `1.0 - 0.5 * 0.64` with exact `sympy.Rational(17, 25)`; upgraded `tail_M5`, `tail_M7`, `rem12`, `tail_M2`, `ratio_far_lo`, and `lp_far_lo` to directed-rounding `mpmath.iv` arithmetic; added exact symbolic BKAR forest-formula verification for $n = 2, 3$, explicit $(2, 2)$-degree verification in Lemma 4.2 tests, and exact isomorphism-class tuple verification for the 5 connected order-3 vacuum diagrams.
- **Second verification run:** Passed 42/42 checks with exit code `0`, empty stderr, byte-identical normal and `-O` outputs, and exit code `2` on `--extra`.
- **Hardening revision:** Changed `iv_lo`/`iv_hi` from `rnd="d"`/`"u"` (toward/away from zero) to `strict=True, rnd="f"`/`"c"` (floor/ceiling); replaced all floating-point interval thresholds with exact `fractions.Fraction` comparisons on raw `_mpi_` endpoints; kept intermediate tail and bisection minima as exact interval endpoints; aligned `check()` thresholds with every intermediate bound stated in `PROOF.md` (`0.0221`, `8.86e-6`, `0.008022`, `0.001179`, `0.001182`); added exact outward-rounded decimal display helpers (`decimal.Decimal` `ROUND_FLOOR`/`ROUND_CEILING`); clamped the exact zero mode `lm[0] = 0` in the non-certified floating-point `c_1loop` quadrature; corrected minor comment typos.
- **Final verification run:** Executed `env -i PATH=/usr/bin:/bin <python3> -I -B -W error verify.py` (with `<python3>` pointing to the Python 3.13.18 interpreter carrying `numpy`, `mpmath`, and `sympy`) and the same command with `-O`; both exited `0` and matched `check_output.txt` byte-for-byte with zero stderr and all 42/42 checks passing. Executed with `--extra`; exited `2` with empty stdout. (Recorded timestamp: 2026-12-24 UTC.)
