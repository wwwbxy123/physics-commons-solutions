# PC-90767 (#5814): Two-Dimensional Solid-on-Solid Model — GFF Scaling Limit and Universal Lower Bound

## Summary of Scope

This package contains a complete, purely analytic proof of **part (a)** (Milestones 1 and 2) and the **lower-bound half of part (b)** for the two-dimensional integer-valued solid-on-solid (SOS) model on $Q_n = (-n, n)^2 \cap \mathbb{Z}^2$ with nearest-neighbour potential $V(a) = \beta |a|$ ($\beta > 0$) and zero boundary values outside $Q_n$:

- **Theorem 1.1:** For every $\beta > 0$, the free-square affine variance limit $\sigma^2(\beta) = \lim_{m \to \infty} s_m(\beta)$ exists in $[0, (2\sinh^2(\beta/2))^{-1}]$, and for every $f \in C_c^\infty(D)$ and $t \in \mathbb{R}$, $\lim_{n \to \infty} \log \mathbb{E}_{\mu_{n, \beta}}[e^{t H_n(f)}] = \frac{1}{2} t^2 \sigma^2(\beta) \mathcal{E}_D(f)$ (finite for all sufficiently large $n$), giving $H_n(f) \Rightarrow \mathcal{N}(0, \sigma^2(\beta)\mathcal{E}_D(f))$ in distribution and in all moments (and jointly for finitely many test functions). Moreover, $\sigma^2(\beta) > 0 \iff \beta \in R$, and $\sigma^2(\beta) \in [2/\pi, (2\sinh^2(\beta/2))^{-1}]$ for every $\beta \in R$. The rough set is $R = (0, \beta_R]$ with $(\log 2)/4 \le \beta_R \le 2\operatorname{arsinh}(\sqrt{\pi}/2)$, so $\beta_R \in R$, $\sigma^2(\beta_R) \ge 2/\pi$, and $\sigma^2(\beta) = 0$ for $\beta > \beta_R$.
- **Theorem 1.2:** $\sigma^2$ is nonincreasing, upper semicontinuous, and left-continuous on $(0, \infty)$; strictly decreasing on $(0, \beta_R]$ with $\sigma^2(\beta_2)^{-1} - \sigma^2(\beta_1)^{-1} \ge \beta_2(\beta_2 - \beta_1)^2 / (2\beta_2 - \beta_1) > (\beta_2 - \beta_1)^2 / 2$ (hence $\sigma^2(\beta) > 2/\pi$ for all $\beta \in (0, \beta_R)$); and obeys $\sigma^2(\beta) \ge k^2 \sigma^2(k\beta)$ ($k \in \mathbb{Z}_{\ge 1}$), so $\sigma^2(\beta) \ge \lfloor \beta_R / \beta \rfloor^2 (2/\pi) > \beta_R^2 / (2\pi \beta^2)$ on $(0, \beta_R]$ and $L_0 := \lim_{\beta \downarrow 0} \beta^2 \sigma^2(\beta) = \sup_{\beta > 0} \beta^2 \sigma^2(\beta) \in [\frac{2}{\pi}\beta_R^2, 2]$.
- **Theorem 1.3:** For every $\beta > 0$, the infinite-volume gradient limit $\nu_\beta^{\mathrm{grad}}$ of $\mu_{\Lambda_k, \beta}$ exists as $\Lambda_k \uparrow \mathbb{Z}^2$ (independent of the exhaustion, invariant under all lattice isometries and sign reversal), and its zero-integral smooth smearings converge in Laplace transform, distribution, and all moments to $\sigma(\beta)$ times the full-plane GFF.

**Open:** The reverse inequality $\sigma^2(\beta_R) \le 2/\pi$ (needed for part (b) and Milestone 3), Milestone 4 (general super-Gaussian potentials), analyticity of $\sigma^2$, and whether $L_0$ coincides with the continuous-SOS variance multiplier at $\beta = 1$.

**External dependency:** The proof is self-contained apart from standard analysis/probability and Lammers and Ott (arXiv:2101.05139v2, Definitions 2.1–2.4 and Theorems 2.5 and 2.7), used solely to establish $(0, (\log 2)/4] \subset R$. It adapts the structural-comparison and annular-exploration strategy of OpenAI's September 2026 unrefereed preprint *BKT universality for height and planar spin fields* (Sections 2–3.3) to the non-Gaussian SOS potential, proving every lemma from scratch with no logical dependence on any unrefereed preprint.

## Files

- `PROOF.md` — Full self-contained proof (Sections 1–6 and References).
- `verify.py` — Deterministic, single-threaded Python/NumPy sanity-check script verifying explicit constants, algebraic identities, finite-lattice inequalities, Poisson summation, discrete eigenbases, coarse-flow scaling, contour-tracing combinatorics, and discrete bond-splitting identities. (The proof itself is not computer-assisted.)
- `check_output.txt` — Exact stdout of `verify.py`.
- `log.md` — Record of all opened sources, URLs, SHA-256 digests, and web searches.
- `README.md` — This file.

## Running the Verification Script

With a Python 3 environment providing `numpy` (tested with Python 3.13.18 and NumPy 2.5.5; replace `python3` with the path to your environment's Python binary if `numpy` is installed in a virtual environment):

```bash
env -i PATH=/usr/bin:/bin python3 -I -B -W error verify.py
env -i PATH=/usr/bin:/bin python3 -O -I -B -W error verify.py
```

Both commands exit `0` with empty stderr and stdout matching `check_output.txt` byte-for-byte. Passing any extra command-line argument (e.g. `verify.py --extra`) prints `usage: verify.py` to stderr and exits `2`.

## Sources

References cited in `PROOF.md` (all opened in PDF form; SHA-256 digests and five additional uncited background PDFs are recorded in `log.md`):

1. P. Lammers, *A dichotomy theory for the height functions of the BKT transition*, arXiv:2211.14365v4 (2026; unrefereed preprint; context only).
2. P. Lammers and S. Ott, *Delocalisation and absolute-value-FKG in the solid-on-solid model*, *Probab. Theory Relat. Fields* 188, 63–87 (2024), doi:10.1007/s00440-023-01202-y, arXiv:2101.05139v2 (sole external theorems invoked logically: Definitions 2.1–2.4 and Theorems 2.5 and 2.7).
3. D. van Engelenburg and M. Lis, *On the duality between height functions and continuous spin models*, *Probab. Math. Phys.* 6, 1291–1325 (2025), doi:10.2140/pmp.2025.6.1291, arXiv:2303.08596v1 (context only).
4. R. Bauerschmidt, J. Park, and P.-F. Rodriguez, *The discrete Gaussian model, I. Renormalisation group flow at high temperature*, *Ann. Probab.* 52, 1253–1359 (2024), doi:10.1214/23-AOP1658, arXiv:2202.02286v2 (context only).
5. OpenAI, *BKT universality for height and planar spin fields*, `github.com/openai/math` (24 September 2026; unrefereed preprint; methodological attribution for Sections 2–3.3, not invoked logically).
6. S. Ott and F. Schweiger, *Quantitative delocalization for solid-on-solid models at high temperature and arbitrary tilt*, arXiv:2505.16804v2 (2025; preprint; context only).
7. S. Armstrong and W. Wu, *The scaling limit of the continuous solid-on-solid model*, arXiv:2310.13630v2 (2023; preprint; context only).
