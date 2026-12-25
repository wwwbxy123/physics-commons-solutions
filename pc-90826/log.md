# Work Log — PC-90826 (UTC)

All work was performed on 2026-12-25 (UTC) using an AI agent, with Python 3.13.18, `mpmath` 1.3.0, and `sympy` 1.14.0 for exploratory and final verification checks. The problem issue provides no external checker program.

## Timeline (2026-12-25, UTC)

- **00:45Z — Problem inspection.** Read the PC-90826 problem statement and queried `OpenRSI-Foundation/physics-commons#6381` metadata and comments via the GitHub API. Confirmed two automated intake/acceptance comments (accepted 2026-12-24T22:39:40Z; labels `type:problem`, `accepted`; no checker program). Verified that Milestone 2 uses the dressed/relaxed phonon Hamiltonian $h_0 = H_{\mathrm{ph}} + \sqrt{\lambda}\, q_0$ (mapping under Lang–Firsov to the bare product state $P_0 \otimes \rho_{\mathrm{ph}, L}$), and checked all factors of $2$ in $\omega_k$, $\epsilon_\kappa$, $w$, and $w/\theta$ as well as the order of limits ($L \to \infty$ along even $L \ge 4$ first, then $\lambda \to \infty$).
- **00:45:58Z — Existing-submission check.** Read-only listing of issues in `OpenRSI-Foundation/physics-commons` (all states) matching `90826 in:title` returned `0` issues.
- **00:46Z–02:07Z — Literature check, proof development, and exploratory checks.**
  - Ran three web searches for prior rigorous proofs of the Lang–Firsov/Holstein hopping random-walk limit or strong-coupling Kubo mobility; none was found.
  - Developed the self-contained proof of Theorem 1 (Milestone 2 in full, plus $\ell^1$ convergence on $s \in [0, (\log \lambda)^{1/4}]$ and existence of $P_\lambda(x, t)$) and Theorem 2 (coupled-limit Kubo–Mori mobility for $\eta_\lambda \in [\lambda^{-1}(\log \lambda)^{-1/8}, \lambda^{-3/4}]$). Left the full Task and Milestone 1 (iterated limit $\eta \to 0^+$ before $\lambda \to \infty$) explicitly open.
  - Ran exploratory inline Python checks (not part of the proof or final package):
    - SymPy single-mode Mehler-kernel check of $V_s^* \rho V_s = \rho^{1/2} e^{-s Z - \Gamma s^2/2} \rho^{1/2}$ (exponent difference `0`, squared prefactor ratio `1`).
    - Truncated Fock-space ($N = 45$) numerical check of single-mode Weyl-shift, imaginary-time Weyl trace ($a = 3$), and KMS identities. The first run exited `1` with `AttributeError: 'complex' object has no attribute 'conj'`; after replacing `.conj()` with `.conjugate()`, the rerun exited `0` with residuals `1.11e-16` ($V_s^* \rho V_s$), `7.06e-10` and `3.49e-9` (consistent with the $N = 45$ truncation tail $\approx 1.3 \times 10^{-9}$), `4.44e-16` / `2.22e-16` (imaginary-time Weyl trace and modulus), and `2.86e-17` (KMS identity).
    - SymPy exact coherent-state check of the $W_u$ intertwining, $W_{\beta/2}$ factorization, and imaginary-time Weyl trace ($a = 2$): all exact `0`.
    - Exact `Fraction` check of scaling exponents and an $L = 64$ numerical sanity check giving $\epsilon_1 \approx 0.119155$ and $\epsilon_{0.3} \approx 0.186488$, matching `0.11916` and `0.18649` in the issue table.
- **02:07Z–02:52Z — Source archival.** Fetched and hashed the five opened sources listed in the table below (arXiv requests spaced well above 15 seconds; abstract pages only, no PDFs fetched).
- **02:45Z–02:58Z — Drafting and polishing `PROOF.md` (Sections 1–9) and `verify.py`.** Wrote Sections 1–9 of `PROOF.md` and applied a cleanup pass (complex-valued fundamental theorem of calculus in Lemma 4.1(3), $\tau \le 4 e^{-2} < 1$ in Lemma 4.4, notation disambiguation such as $J \to I_0$ in Lemma 5.2(1), $M_1 \to M'$ in Lemma 5.3(2), $e_k \to \nu_k$ in Proposition 5.4, $\Sigma_{300}$ in Lemma 6.1(1), explicit $B_{M-n}$ induction and $D_L \to S_L$ in the proof of Theorem 1, renaming the Gibbs state to $\rho_L^{\mathrm{G}}$ to avoid clashing with $\sigma_L(\eta)$, and sharpening $n^2 \le 2^{n/2}$ for $n \ge 16$ in Section 9). First run of `verify.py` exited `1` with `AttributeError: 'MPIntervalContext' object has no attribute 'sinh'`; replaced `iv.sinh(1)` with `(iv.exp(1) - iv.exp(-1)) / 2`, removed unused symbols, and added 11 additional constant/rational checks.
- **03:04Z — Re-check of competing issues and second `verify.py` run.** Read-only listing for `90826 in:title` again returned `0` issues. Running `verify.py` under `-I -B -W error` (and `-O`) passed 35 elementary-constant checks and 59 rational-exponent checks with 0 B stderr, and exited `1` at `NOT VERIFIED: Lemma 4.4 Marcus/Holstein Gaussian integral` because SymPy 1.14.0 left an uncancelled pair of `erf` and `erfc` terms in `integrate(exp(-4*eps_k*th*v**2 - 4*I*eps_k*v), (v, -oo, oo))`. Fixed `verify.py` by applying `.rewrite(sp.erf)` and also verifying the `cos` and `sin` integrals separately, tightened `iv_lt` to check `(lhs < rhs) is not True` (since `mpmath.iv` returns `None` for overlapping or touching intervals), and clarified the module docstring.
- **03:11Z — Final verification and packaging.** Ran `verify.py` in a clean environment (`env -i`, single-threaded BLAS/OMP variables set to `1`) with both `-I -B -W error` and `-I -B -O -W error`: both exited `0` with 0 B stderr and byte-identical 410 B stdout (143 checks passed, ending with `VERIFIED`); `--extra` exited `2`. Copied the exact stdout to `check_output.txt`. Replaced the optional vertical-spacing bracket in the `cases` display of Lemma 9.1 with a plain line break, appended Section 10 to `PROOF.md`, and wrote `README.md` and `log.md`.

## Failed or superseded proof attempts

1. **Full-time Dyson series with Nazarov–Turán.** Truncating the full-time Dyson series at order $N \sim \log \lambda / \log \log \lambda$ and applying Nazarov–Turán to generalized exponential polynomials gave total degree $D \sim N^2$ after Chebyshev division of the 3D dispersion, yielding $C^{N^2} \gg \lambda$. Replaced by mesoscopic blocks of length $h = \lambda^{1/500}$ with fixed orders $n \in \{2, 3, 300\}$.
2. **Deterministic integration by parts over $[0, \lambda s]$.** Bounding the oscillatory ODE without averaging over the full hop timescale loses phase cancellation between crossings and yields $e^{J \sqrt{\lambda} s}$. Restricted instead to short blocks of length $h = \lambda^{1/500}$ combined with Cauchy's integral formula in the coupling parameter $z$.
3. **Pointwise bound on $\lVert K(u) A_z(u) \rVert$.** The naive bound $36 \lvert z \rvert^2 J^2 / (\Lambda \eta)$ loses a factor of $1/\eta$ across $[0, h]$. Replaced by a layer-cake estimate on $\int_{\lvert \Delta \rvert > \eta} \lvert \Delta \rvert^{-1}\, du$ with an $h' / t_0$ tail (Lemma 5.2).
4. **Un-cutoff Weyl shift $V_s$.** Without removing the eight critical points $\{0, \pi\}^3$ of $\omega_k$, phonon commutators decay only as $r^{-3/2}$, so $\int_R^\infty \lambda r^{-3/2}\, dr \sim \lambda R^{-1/2} \gg 1$. Replaced by a smooth fast-phonon cutoff $\eta_\varepsilon(k)$ giving $O_m((\varepsilon^2 r)^{-m})$ decay via non-stationary phase, with the $O(\varepsilon^3)$ slow-mode remnant bounded separately (Lemmas 4.1–4.3 and 8.1).
5. **Time-shifting the Gibbs state to insert a gap $[R, R + h]$.** Because $e^{-\beta \widetilde{H}_L^{(M)}}$ commutes with $e^{-i R \widetilde{H}_L^{(M)}}$ rather than $e^{-i R H_0}$, this does not produce a free-phonon gap. Replaced by the exact ungapped imaginary-time Weyl trace estimate (Lemmas 3.1 and 6.2), splitting $a \le 19$ (where $\lvert \Delta_{\mathrm{im}} \rvert \le 5800 / \theta$ and the imaginary-time path telescopes) from $a \ge 20$.
6. **Unsplit trace-norm bound on $V_s$.** Bounding the shifted state directly in trace norm discarded the past position weights $\sqrt{P(x_0^-) P(x_0^+)}$ needed for spatial localization. Replaced by the symmetric factorization $V_s^* \rho V_s = \rho^{1/2} e^{-s Z - \Gamma s^2/2} \rho^{1/2}$ (and its $A_0$ generalization in Lemma 3.3) with spectral cutoff $\lvert Z \rvert \le K = 20 \sqrt{\Gamma \log \lambda}$ and Gaussian averaging over $s$ (Lemma 3.4).
7. **Extending Theorem 2 to $S(\lambda) = \lambda^c$.** In the shell-localization recursion (Lemma 7.1), the amplification factor $e^{A S}$ has $A = C_* \sqrt{\log \lambda}$, which ceases to be sub-polynomial when $A S \gg \log \lambda$. Choosing $S(\lambda) = (\log \lambda)^{1/4}$ keeps $A S = C_* (\log \lambda)^{3/4} \ll \log \lambda$ and yields $\eta_\lambda \ge \lambda^{-1}(\log \lambda)^{-1/8}$.

## Opened sources

Only the five sources below were opened. None of the four arXiv entries is used as a mathematical input in `PROOF.md`; only their abstract pages were fetched.

| Source | URL | Fetched (UTC) | Bytes | SHA-256 | Scope and status |
|---|---|---|---:|---|---|
| PC-90826 (Issue #6381) | https://github.com/OpenRSI-Foundation/physics-commons/issues/6381 | 2026-12-25T02:07:42Z | 24733 | `cfbb2c37f788219719c901fececbed8f414b3a9e6e73018cb43b1a29be4b200e` | Full GitHub API issue JSON (comments also read via API) |
| arXiv:1107.4832 (De Roeck, Kupiainen, 2011) | https://arxiv.org/abs/1107.4832 | 2026-12-25T02:07:42Z | 38461 | `95fa65ec5b9a13257e406be2abeb16e8061ef6a57e6e15c26070bfaf224b53ba` | Abstract page only; no journal ref or DOI on page (unrefereed preprint record; #6381 cites *Commun. Math. Phys.* 323, 889–973 (2013), not opened) |
| arXiv:0810.4537 (De Roeck, Fröhlich, Pizzo, 2008) | https://arxiv.org/abs/0810.4537 | 2026-12-25T02:14:39Z | 40398 | `2f1163ea8e453a686f6f383cb8d4f619dde5d4169e240cf87007883f8b0d5df5` | Abstract page only; lists doi:10.1007/s00220-009-0924-z, no journal-ref string (#6381 cites *Commun. Math. Phys.* 293, 361–398 (2010), not opened) |
| arXiv:1512.08810 (Merkli et al., 2015) | https://arxiv.org/abs/1512.08810 | 2026-12-25T02:19:53Z | 40514 | `a26b3e78a21193e4ef661bfd3f30bb30f238e2ca30b9c005f2c1d5a5eee81952` | Abstract page only; lists report `LA-UR-15-29509`, no journal citation or DOI (unrefereed preprint record; #6381 cites *J. Math. Chem.* 54, 866–917 (2016), not opened) |
| arXiv:0904.3682 (Devreese, Alexandrov, 2009) | https://arxiv.org/abs/0904.3682 | 2026-12-25T02:52:34Z | 41786 | `3745028f65f956968eb52d2f967bf179e81ba424e51c74a35cc4131f3f04ad1c` | Abstract page only; lists *Rep. Prog. Phys.* 72 (2009) 066501, doi:10.1088/0034-4885/72/6/066501 |

## Final verification summary

Command (executed in an empty environment via `env -i` with `PATH` and `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1`, using Python 3.13.18, `mpmath` 1.3.0, `sympy` 1.14.0):

```bash
python3 -I -B -W error verify.py
python3 -I -B -O -W error verify.py
```

- Standard run: exit `0`, stdout `410` bytes, stderr `0` bytes.
- Optimized (`-O`) run: exit `0`, stdout `410` bytes (byte-identical to standard run), stderr `0` bytes.
- Extra-argument check (`verify.py --extra`): exit `2`.
- Output (`check_output.txt`): 35 elementary scalar constant checks, 59 exact rational scaling-exponent checks, 29 exact SymPy symbolic-identity checks, 20 noncommutative free-algebra expansion checks; `Total checks passed: 143`; final line `VERIFIED`.
