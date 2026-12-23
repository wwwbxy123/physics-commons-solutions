# PC-985: Generalized Second Law Beyond Leading Order for Geometric Horizon Cuts

Problem page: https://openrsi.foundation/openrsi-physics/#commons/p/PC-985

## Result

In the Faulkner–Speranza (FS) modular crossed-product framework (arXiv:2405.00847v2) for two smooth horizon cuts whose exterior QFT algebras form a proper half-sided modular inclusion (HSMI) $\mathcal{N} \subsetneq \mathcal{M}$ with cyclic and separating vacuum $\Omega$ (covering both the AdS §3.3 and asymptotically flat Schwarzschild Hartle–Hawking §4.2 constructions, with no free-field or finite-dimensional assumption), the answer is **no** uniformly over semiclassical states at fixed small $\varepsilon > 0$, and **yes** when the matter state $\Phi$ is held fixed and $\varepsilon \to 0^+$:

- **Theorem 1 (Gaussian $O(\varepsilon^2)$-controlled and exact counterexample):** For every $\varepsilon \in (0, 1/25]$ and the Gaussian charge wavefunction $f_\varepsilon(q) = (\varepsilon^2/(2\pi))^{1/4} e^{-\varepsilon^2(q-q_0)^2/4}$ (up to any Borel phase; $k_{g_\varepsilon} = \varepsilon^2$), there exist $b' \in \mathcal{M}'_{\mathrm{sa}}$ and $\eta_0 > 0$ such that for all $\eta \in (0, \eta_0]$, $\Phi_\eta = (1 + \eta b')^{1/2}\Omega$ obeys $\frac{3}{4}\omega \le \omega_{\Phi_\eta} \le \frac{5}{4}\omega$ on $\mathcal{M}$, has finite moments of all orders in $P$ and $h_{\mathcal{M}}$, and yields $\delta S_0 \ge \eta^2/(3\varepsilon^2) > 0$, $\delta S \le -\eta^2/(10\varepsilon^2) < 0$, and $\delta S_{\le 2} \le -\eta^2/(10\varepsilon^2) < 0$, while $|R_{>2}^{\mathcal{M}}| + |R_{>2}^{\mathcal{N}}| \le 200\varepsilon^2\eta^2 \le 2000\varepsilon^4 \min(|\delta S|, |\delta S_{\le 2}|) \le \frac{16}{3125}\min(|\delta S|, |\delta S_{\le 2}|) < \frac{1}{195}\min(|\delta S|, |\delta S_{\le 2}|)$. Appendix A (Proposition A.1) rigorously proves that FS's $S^{(2)}$ (Eq. (5.28)) equals the exact $\delta \to 0^+$ second-order coefficient of $\Delta S$ for both Gaussian and $\operatorname{sech}$ families.
- **Theorem 2 & Corollaries 2a–2c (Bochner–Stieltjes characterization and uniform $f'/f$):** Near-vacuum monotonicity $Q_{\widehat{\mathcal{M}}} \ge Q_{\widehat{\mathcal{N}}}$ on $H_{\mathcal{M}'}$ holds iff $C_g(\tau) = \widehat{M_g}(\tau)\cosh(\pi\tau)$ is positive definite on $\mathbb{R}$, iff $K_g(x) = \frac{1}{\pi}\int_{\mathbb{R}} \frac{e^{\lambda/2}}{x + e^\lambda}\,d\mu(\lambda)$ for a finite positive even Borel measure $\mu$. The exact GSL fails whenever $\int e^{\pm q} g(q)\,dq < \infty$ (all Gaussians of any $\varepsilon > 0$), and also for an explicit strictly positive $C^\infty$ smoothed-Laplace family obeying the strict uniform bounds $\sup_q |f_\varepsilon'/f_\varepsilon| = \varepsilon/2$ and $\sup_q |f_\varepsilon^{(m)}/f_\varepsilon| = C_m \varepsilon^m$ for all $m \ge 1$ and every $\varepsilon > 0$ (an all-orders violation). By contrast, for $g_a(q) = \frac{a}{\pi}\operatorname{sech}(aq)$, the Stieltjes representation and near-vacuum monotonicity hold for all $a \in (0, 1/2]$ and $a = 1$ ($K_{g_1}(x) = 2/(x+1)$), and fail for $a > 1$.
- **Theorem 3 (Fixed-$\Phi$ regime):** For any fixed faithful normal $\phi = \omega_\Phi$ with $S_{\mathrm{rel}}^{\mathcal{M}}(\Phi\|\Omega) = S_{\mathrm{rel}}^{\mathcal{N}}(\Phi\|\Omega) < \infty$, $S_{\mathrm{rel}}^{\widehat{\mathcal{M}}} = S_{\mathrm{rel}}^{\widehat{\mathcal{N}}}$ identically for all $f$ (so $\delta S = 0$ when finite, and $\delta S_{\le 2} = 0$ when defined), and the first-order $\eta$-derivative around $\phi$ vanishes to all orders in $\varepsilon$. When $S_{\mathrm{rel}}^{\mathcal{N}} < S_{\mathrm{rel}}^{\mathcal{M}} < \infty$, $S_{\mathrm{rel}}^{\widehat{\mathcal{M}}} > S_{\mathrm{rel}}^{\widehat{\mathcal{N}}}$ (and $\delta S > 0$ when finite) for all $0 < \varepsilon < \varepsilon_0(\Phi, f_0)$.

## Method

We prove the exact entropy–relative-entropy identity and modular operator $\Delta_{\widehat\Omega}$ without improper $|0_p\rangle$ states (Lemma 1), derive an exact resolvent representation and two-sided quadratic-form sandwich for commutant perturbations $\Phi_\eta = (1 + \eta b')^{1/2}\Omega$ along with a parallel-sum bound on FS's $S^{(2)}$ (Lemmas 2–3), and extract a canonical $\mathrm{Aff}_+(\mathbb{R})$ subspace $\mathcal{H}_1 \cong L^2(\mathbb{R}, ds) \subseteq (\ker P)^\perp$ via Borchers/Wiesbrock/Araki–Zsidó and Stone–von Neumann (Lemma 4). In Theorem 1, a wavepacket centered at $h_{\mathcal{M}} \approx 3/(2\varepsilon^2)$ and $2\pi P \approx 1/(2\varepsilon^2)$ shifts to $h_{\mathcal{N}} \approx 1/\varepsilon^2$, exploiting the decrease of $h - \frac{1}{2}\varepsilon^2 h^2$ on $(1/\varepsilon^2, 2/\varepsilon^2)$ while keeping all remainders strictly controlled by elementary MGF and Mellin-kernel bounds (Lemmas 5–6). Theorem 2 takes the infinitesimal null-translation derivative $t \to 0^+$ of boosted Gaussian test vectors in $\mathcal{H}_1$ and applies Bochner's theorem.

## Files

- `proof.md` — Complete self-contained proof, prior-art comparison, scope/open questions, Appendix A, and references.
- `verify.py` — Standalone offline verifier (Python stdlib `fractions`/`sys`, `sympy`, and `python-flint` `arb`/`acb`/`arb_mat`/`fmpq` at 256-bit precision; zero float literals and zero uncertified float operations in `verify.py` itself, though SymPy may internally use numeric evaluation for symbolic bookkeeping such as term ordering and constant comparisons; all checks enforced by `require()` raising `RuntimeError`).
- `check_output.txt` — Exact output of `verify.py` (164 checks passed), verified byte-identical under `-W error -I -B`, `-W error -I -B -O`, and `-W error -B -s -P -O` (with distinct `PYTHONHASHSEED`) in a clean directory.
- `log.md` — UTC-timestamped work log of prior-art searches, failed/abandoned attempts, checks, and results.
- `issue_draft.md` — Draft submission issue for `OpenRSI-Foundation/physics-commons`.

## Reproduction

PC-985 has `verification: expert` (no official checking program). To reproduce our standalone certified verifier `verify.py` (tested with Python 3.13.18, `sympy` 1.14.0, and `python-flint` 0.9.0; no network access required), run from a clean directory containing `verify.py`:

```bash
python3 -W error -I -B verify.py
python3 -W error -I -B -O verify.py
```

Both commands should exit with status 0 and match `check_output.txt` byte-for-byte.

## Main Sources

- T. Faulkner and A. J. Speranza, JHEP 11 (2024) 099, https://arxiv.org/abs/2405.00847 (DOI: `10.1007/JHEP11(2024)099`)
- V. Chandrasekaran, G. Penington, and E. Witten, JHEP 04 (2023) 009, https://arxiv.org/abs/2209.10454
- K. Jensen, J. Sorce, and A. J. Speranza, JHEP 12 (2023) 020, https://arxiv.org/abs/2306.01837
- R. Longo and E. Witten, Pure Appl. Math. Quart. 19 (2023) 2501–2523, https://arxiv.org/abs/2202.03357
- H. Araki and L. Zsidó, Rev. Math. Phys. 17 (2005) 491–543, https://arxiv.org/abs/math/0412061
- J. Kirklin, JHEP 07 (2025) 192, https://arxiv.org/abs/2412.01903
- F.-L. Lin and S. Mondal (2026), https://arxiv.org/abs/2611.29415
- M. Ali and V. Suneeta, Phys. Rev. D 111, 024015 (2025), https://arxiv.org/abs/2404.00718
- V. Chandrasekaran and É. É. Flanagan (2026), https://arxiv.org/abs/2601.07915
- Open Quantum Problems G8, https://open-quantum-problems.vercel.app/p/G8
- Adjacent unrefereed preprints (cited and distinguished, not relied upon): L. Eriksson, `ARR-2026-1ES13G55009BAS40`, <https://airr.science/papers/ARR-2026-1ES13G55009BAS40/> (`10.5281/zenodo.25276856`); Zenodo `24763739` / concept `24763738`, <https://zenodo.org/records/24763739>; `hexagon:2612.04908v1`, <https://hexagonmath.org/abs/2612.04908v1>.

See `proof.md` §9 for the complete reference list (including foundational operator-algebra citations and verification notes).
