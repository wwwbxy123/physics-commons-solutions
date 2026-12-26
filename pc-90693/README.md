# PC-90693 (3D Ising block P3): Explicit Critical Separation of Two Magnetic Ratios

## Result summary

For the zero-field nearest-neighbor ferromagnetic Ising model on the simple cubic lattice $\mathbb{Z}^3$ with spins $\sigma_x \in \{-1, +1\}$, unit coupling (each unordered nearest-neighbor bond counted once), and free-boundary infinite-volume pressure $p(\beta, h) = \lim_{L \to \infty} L^{-3} \log Z_L(\beta, h)$ ($0 < \beta < \beta_c$, thermodynamic limit $L \to \infty$ taken first at fixed $\beta$), let $\chi_j(\beta) = \partial_h^j p(\beta, h)|_{h=0^+}$ ($j = 2, 4, 6$) and let $\theta(\beta) > 0$ be the modulus of the first imaginary Lee–Yang zero of $p(\beta, \cdot)$ in the $h$-plane. With $\varepsilon_* := 10^{-3 \times 10^8}$, we prove (`proof.md`, Theorem 1.1):

$$
\liminf_{\beta \uparrow \beta_c} \frac{\chi_2(\beta)\,\chi_6(\beta)}{\chi_4(\beta)^2} \ge 4 + \varepsilon_* > 4,
\qquad
\limsup_{\beta \uparrow \beta_c} \frac{\theta(\beta)^2\,(-\chi_4(\beta))}{6\,\chi_2(\beta)} \le \frac{\pi^2}{12} - \varepsilon_* < \frac{\pi^2}{12}.
$$

More precisely, writing $A(\beta) := \chi_2 \chi_6 / \chi_4^2$, $B(\beta) := \theta^2(-\chi_4)/(6\chi_2)$, and $R(\beta) := (-\chi_4 / \chi_2^2)^{1/3}$, the proof establishes two modular results:

1. **Explicit subcritical box lemma (Theorem 1.2):** For every $\beta \in [1/6, \beta_c)$ with $\chi_2(\beta) > (2 r_0 + 1)^3 / \epsilon'$ (where $r_0 = 2^{11300000}$, $M = 2^{174}$, $\epsilon_0 = 10^{-5}/(8000 M^2)$, $\epsilon' = \epsilon_0 / 32000$) and every real $b \in (0, 1]$ with $b R(\beta) \ge 1$, the truncated susceptibility $X_{bR}(\beta) = \sum_{|x|_\infty \le bR} \langle \sigma_0 \sigma_x \rangle_{\beta, 0}$ satisfies $X_{bR}(\beta) / \chi_2(\beta) \ge c_{\mathrm{box}} b^2$ with $c_{\mathrm{box}} = 10^{-36200000}$; moreover $\lim_{\beta \uparrow \beta_c} R(\beta) = \infty$.
2. **Quantitative Lee–Yang stability (Theorem 1.3):** For any $\beta \in [0, \beta_c)$ and $c \in (0, 1]$, setting $b := c / 6000$, if $b R(\beta) \ge 100$ and $X_{bR}(\beta) / \chi_2(\beta) \ge c b^2$, then $A(\beta) - 4 > 10^{-23} c^7$ and $\pi^2/12 - B(\beta) > 10^{-23} c^7$.

Substituting $c = c_{\mathrm{box}}$ gives $10^{-23} c_{\mathrm{box}}^7 = 10^{-253400023} > 10^{-3 \times 10^8} = \varepsilon_*$ for all $\beta \in [\beta_0, \beta_c)$ for a threshold $\beta_0 \in [1/6, \beta_c)$ determined by an explicit finite lower bound on $\chi_2(\beta)$. Both parts of PC-90693 are proved jointly, with **no unrefereed preprint premises**, no scaling-limit or normal-families compactness arguments, no Monte Carlo inputs, and no numerical bootstrap inputs.

## Scope and limitations

- The constant $\varepsilon_*$ is strictly positive and explicit, but far from numerically optimal; Theorem 1.3 isolates the modular $10^{-23} c^7$ dependence so any future improvement to $c_{\mathrm{box}}$ directly improves the gap.
- Existence of the limits $\lim_{\beta \uparrow \beta_c} A(\beta)$ and $\lim_{\beta \uparrow \beta_c} B(\beta)$, their exact values, and construction of a continuum 3D Ising CFT are not proved.
- The proof covers the isotropic nearest-neighbor unit-coupling ferromagnetic Ising model on $\mathbb{Z}^3$ only, and has not been formalized in a proof assistant.

## Method and relation to prior work

This work builds on accepted Physics Commons submissions #4769 (Yu), #5656 (Qian), and #5929 (Damböck), and adapts and quantifies proof ideas from the unrefereed preprints of Camia–Jiang–Newman (`arXiv:2611.09151v1`), Huang (`hexagon:2612.01421v1`), Narwhal (`hexagon:2612.01832v1`), Shmalo (`doi:10.5281/zenodo.25190341`), and Cao–Xiao (`doi:10.5281/zenodo.25156008`). None of those unrefereed works is invoked as a premise; every needed lemma is proved in full in `proof.md`:

- **Section 2:** Random-current switching, GKS I/II (with ghost vertex and wired comparison), one-visit/four-mark/expected-loss/two-visit identities (all coincidences), pressure existence, $1/6 < \beta_c < 1/2$, $\chi(\beta) \uparrow \infty$, Asano-contraction proof of Lee–Yang and Euler-product factorization, full proof of even Ursell-function monotonicity (after `arXiv:2611.09151v1`), and full proof that the three definitions of $\theta(\beta)$ coincide (monotone limit of $\alpha_1(Q^{(L)}, \beta)$, analyticity radius with Pringsheim singularities at $\pm i\theta(\beta)$, and $\inf \operatorname{supp}(\mu_\beta)$).
- **Section 3:** Explicit two-point bound $g(n) \le \frac{3}{4} X_n/n^3$, bipartite spectral floor $\widehat{G}_\beta(k) > 1/204$, Gaussian-domination proof of $E(p)\widehat{G}_\beta(p) \le 1/\beta$, Cartesian and diagonal ($T T^* \succeq 0$) spectral representations, and a short Fejér-kernel proof of the explicit sliding-scale infrared bound ($C_{\mathrm{SS}} = 8000$ for integers, $32000$ for reals), correcting/bypassing the printed typos in Aizenman–Duminil-Copin (2021) Section 5.
- **Section 4:** Exact-prediction monotonicity via Ding–Song–Sun Corollary 1.3, explicit cube-boundary prediction bound $g(16R) \le C_P R^2 g(R)^2 / \Sigma_R$ ($C_P = 6 \times 10^{18}$), and quadratic iteration yielding explicit linear growth ($C_{\mathrm{lin}} = 2 \times 10^{23}$) and $g(32s) \ge 10^{-28} X_s / s^3$ whenever $X_R \le 10^{-5}\chi$.
- **Section 5:** Full proof of the four-colour pairing inequality (with exact factor $1/4$) and two-site transport inequality for $J = -U_4 / 2$.
- **Section 6:** Full explicit subcritical cut-and-restore comparison on $Q = \Lambda_r$, $V = \Lambda_{4r}$, $S = S_{h'}$, including bond-response identities, repeated-label cancellation, intact-cube reflection, endpoint-loss bound $\Omega_r$, and a new polynomial-in-$t$ component-erasure estimate ($10^{156} t^{11} \sqrt{\xi_r}$) using a dissipative Kolmogorov-forward ODE with $L_s \succeq 0$ in place of Grönwall's inequality.
- **Section 7:** Quantitative locality (without scaling-limit compactness) via a self-contained 1D Stieltjes reciprocal lemma (giving nonpositive Fourier coefficients $c_n(p_\perp) \le 0$ for $|n| \ge 2$), explicit 1D and anisotropic-box tail bounds, fixed-cutoff shell pigeonholing with 1-fold box smoothing, a 3-step 1D dilation yielding the slow-growth implication ($D = 2^{48}$, $\alpha = 25/16$, $\delta_* = 10^{-13547760}$, $r_0 = 2^{11300000}$), and scale propagation giving $D_4 \ge 10^{-54200000} s^3 X_s^2$ and Theorem 1.2.
- **Section 8:** Quantitative Lee–Yang kernel stability via the exact generating kernel $W_0 = \frac{1}{4\pi^2} \operatorname{sech}^2 * \operatorname{sech}^2$, shift bound $W_0(x - u) \le e^{2|x|} W_0(u)$, sharp pointwise bounds $W_4 \ge \frac{1}{5} W_0$ and $W_6 \ge \frac{8}{175} W_0$, the single-zero $K_0(d, x)$ bound $|K_0(d, x)| \le 24(x+5)e^{-2x} K_0(d, 0)$ ($x \ge 1$), and the real-field bound $p''(h) \ge X_r - |\Lambda_r| p'(h)^2$, proving Theorems 1.3 and 1.1.

## External published premises (only these five)

1. Duminil-Copin and Tassion, *Comm. Math. Phys.* 343 (2016), 725–745 (Correction: 359 (2018), 821–822); `arXiv:1502.03050v3` — Theorem 2.1(2)–(3), $\beta_c = \tilde{\beta}_c$, and $\beta_c(\mathbb{Z}^2) = \frac{1}{2}\log(1+\sqrt{2})$.
2. Aizenman and Duminil-Copin, *Ann. of Math.* 194 (2021), 163–235; `arXiv:1912.07973v4` — Propositions 5.1 and 5.2(1)–(3) only.
3. Ding, Song, and Sun, *Probab. Theory Relat. Fields* 186 (2023), 477–492; `arXiv:2107.09243v3` — Corollary 1.3.
4. Ott, *Comm. Math. Phys.* 377 (2020), 675–696; `arXiv:1905.12928v2` — Corollary 1.4.
5. Jiang and Newman, *Comm. Pure Appl. Math.* 77 (2024), 1224–1234; `arXiv:2210.03602v2` — Theorem 2 only (independent of Camia–Jiang–Newman 2023).

Full bibliographic details and a per-statement prior-art comparison table appear in `proof.md` (Section 1.4 and References).

## Files

- `proof.md` — complete, self-contained proof, prior-art comparison table, and bibliography.
- `verify.py` — standalone exact-arithmetic verification script (Python 3 standard library only: `fractions`, `itertools`; no floating-point literals, no `float()`, no `assert`).
- `check_output.txt` — exact captured output of `python3 -I -B verify.py` in a clean environment.
- `log.md` — UTC-timestamped work log of searches, audits, abandoned approaches, and checks.
- `issue_draft.md` — draft Physics Commons submission issue.

## Reproduction

Requires Python 3.10+ (tested on Python 3.13.18); no third-party packages and no network access. Run from the directory containing `verify.py`:

```sh
python3 -I -B verify.py
python3 -I -B -O verify.py
python3 -I -B -OO verify.py
```

Each run completes in a few seconds on a single CPU core, executes 1626 exact checks plus 5 failing negative controls, and produces byte-identical output matching `check_output.txt`. Compare with `check_output.txt`:

```sh
env -i PATH=/usr/bin:/bin python3 -I -B verify.py | diff -u check_output.txt -
```

**What `verify.py` does and does not certify:** It certifies in exact rational arithmetic (and exact `m * 10^e` scientific notation for large exponents) all transcendental enclosures, the polynomial/rational-function identities for $W_j, G_j, h_j$, the 4096-entry $\mathbb{F}_2^2$ sign algebra and three multigraph counts, exact finite-graph random-current and Ursell identities (on a 4-vertex 5-edge graph, 1-spin, 2-spin, and $2 \times 2 \times 2$ cube, plus the 1D length-4 infrared-bound normalization check), the $C^1$ cutoff and reflection-recurrence checks, every numerical inequality in the explicit constant chain, and 5 negative controls. It does not certify the analytic and probabilistic arguments in `proof.md`, which must be checked by reading the proof.
