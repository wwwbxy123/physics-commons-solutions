# PC-90797 (partial result): open Sinai billiard shot noise and scattering bounds

This package gives an unconditional **partial result** on PC-90797 (OpenRSI-Foundation/physics-commons#5818, "The shot-noise Fano factor 1/4 of a chaotic cavity: prove the random-matrix value for a fixed open Sinai billiard").

## Status and main results

The main Task (Milestone 3: proving or disproving $\lim_{K \to \infty} \bar F_K = 1/4$ for every $\alpha \in (0, 1)$), Milestone 1 ($\lim_{K \to \infty} \bar g_K / N_K = 1/2$), Milestone 2 (the Task for one $\alpha \in (0, 1)$), and Milestone 4(a) (the arcsine law) remain **open**.

The proved results in `PROOF.md` are:

- **Theorem 1 (uniform quantitative semiclassical limit, self-contained):** For every $W \in (0, 0.4)$, the classical transmission probability satisfies $\frac{500}{761\sqrt{761}}\, W \le p_{\mathrm{trans}}(W) \le 1 - \frac{3}{80}\, W$. For every $s \ge 0$ and all $W \in (0, 0.4)$, $N \ge 1$ with $k_- = N\pi/W \ge k_0(s)$, there is an open set $E_{W, N} \subset (\zeta_N, \zeta_{N+1})$ with $|E_{W, N}| \le k_-^{-s-1}$ outside which $|g(k)/N - p_{\mathrm{trans}}(W)| \le 500/(W \ln k)$, $p(k)/N \le 125/(W \ln k)$, and $W_1(\mu_k, \nu_W) \le 1000/(W \ln k)$, where $\nu_W = (1 - p_{\mathrm{trans}}(W))\delta_0 + p_{\mathrm{trans}}(W)\delta_1$. Every measurable window $I \subset (\zeta_N, \zeta_{N+1})$ with $|I| \ge k_-^{-s}$ satisfies the averaged bounds with constants $501$, $126$, and $1001$ (at $k_-$).
- **Corollary 1 (Milestone 4(b), self-contained):** For every fixed $W \in (0, 0.4)$, every $s \ge 0$, and every sequence of measurable windows $I_N \subset (N\pi/W, (N+1)\pi/W)$ with $|I_N| \ge (N\pi/W)^{-s}$ (including $[(N + \frac{1}{4})\pi/W, (N + \frac{3}{4})\pi/W]$ and $(N\pi/W, (N+1)\pi/W)$), we have $\bar g(I_N)/N \to p_{\mathrm{trans}}(W) \in (0, 1)$, $\bar F(I_N) = O_W(1/\ln N) \to 0$, and $\bar\mu_{I_N} \rightharpoonup \nu_W$ as $N \to \infty$, plus pointwise convergence outside a set of finite Lebesgue measure (for $s > 0$). Deviations on super-polynomially narrow subsets inside $E_{W, N}$ are not ruled out. Also $\bar F(I_m) \to 0$ whenever $W_m^2 \ln k_{-, m} \to \infty$ (with $|I_m| \ge k_{-, m}^{-s}$).
- **Theorem 2 and Corollary 2 (small-hole limit and Ehrenfest-dominated regime, using [6]):** $\lim_{W \to 0^+} p_{\mathrm{trans}}(W) = 1/2$ and $p_* := \inf_{W \in (0, 0.4)} p_{\mathrm{trans}}(W) > 0$. Consequently, whenever $W_m \to 0$ and $W_m \ln k_{-, m} \to \infty$ (with $|I_m| \ge k_{-, m}^{-s}$), we have $\bar g(I_m)/N_m \to 1/2$, $\bar F(I_m) \to 0$, and $\bar\mu_{I_m} \rightharpoonup \frac{1}{2}\delta_0 + \frac{1}{2}\delta_1$. Moreover, if $W_m \to 0$ and $\liminf W_m \ln k_{-, m} \ge A > 2010$, then $\limsup \bar F(I_m) \le 252/(A - 1002) < 1/4$.
- **Theorem 3 (shrinking-lead bounds in the Task's scaling, self-contained):**
  - (a) $(2N)^{-1} \|\bar S_{W, N}\|_{\mathrm{HS}}^2 \le C(N^{-1/6} + W^{1/2})$ uniformly for all $W \in (0, 0.4)$ and $N \ge 1$ on $I_{W, N} = [(N + \frac{1}{4})\pi/W, (N + \frac{3}{4})\pi/W]$. In the Task's scaling, for every $\alpha \in (0, 1)$, $(2N_K)^{-1} \|\bar S_K\|_{\mathrm{HS}}^2 = O_\alpha(K^{-\alpha/6} + K^{-(1-\alpha)/2}) \to 0$ and $(2N_K)^{-1} \operatorname{Tr}(I_{2N_K} - \bar S_K \bar S_K^\dagger) \to 1$.
  - (b) For every $\alpha \in (1/2, 1)$ and $s \ge 0$, outside a Borel set $E_K \subset I_K$ of measure at most $K^{-s-1}$, there are at least $(c_1 - o(1)) K^{2\alpha - 1}$ eigenvalues $T_n(k) \ge 1 - K^{-1/16}$ and at least $(c_0 - o(1)) K^{2\alpha - 1}$ eigenvalues $T_n(k) \le K^{-1/16}$, with $c_1 = \frac{4000\pi}{761\sqrt{761}}$ and $c_0 = \frac{375\pi}{52(26 - 3\sqrt{26})}$. This gives $\liminf \bar g_K / K^{2\alpha - 1} \ge c_1$, $\limsup (\bar p_K - \frac{1}{4} N_K)/K^{2\alpha - 1} \le -(c_1 + c_0)/4$, and $\limsup (\bar F_K - 1)/K^{\alpha - 1} \le -c_1$.

## Method

Section 2 proves waveguide scattering existence, unitarity, symmetry, holomorphy across embedded eigenvalues, a weak Green's identity, dissipative bounds in the upper half-plane, and an unconditional integrated local spectral-density bound $\int_{\zeta_N}^{\zeta_{N+1}} \Psi(k)^2\, dk \le 36 \zeta_N$ via a Dirichlet-to-Neumann reduction, Stone's formula, and Plancherel's theorem. Sections 3–5 unfold the square into the periodic plane of circular obstacles, bound long, near-grazing, and near-edge orbits via Kac's lemma, and propagate arbitrary-order caustic-free WKB quasimodes along windowed-Fourier Bessel packets up to Ehrenfest-scale times $L = \frac{1}{30} \ln k$; strict convexity of the disk makes the backward reflection maps contract uniformly, keeping wavefront derivatives bounded independently of bounce count, grazing cutoff, and flight length. Section 6 shifts the energy-averaging contour to $k + i\varepsilon/W$ and tests against a single damped plane-wave packet at each lead mouth. Section 7 proves $p_{\mathrm{trans}}(W) \to 1/2$ by combining the anisotropic transfer-operator spectral gap, growth lemma, and distributional bound of Demers and Zhang [6] for the rescaled four-disk Lorentz gas with a corridor lemma, a parallelogram foliation of the pushed-forward entry densities, and smoothed exit envelopes.

No proof step is computer-assisted.

## Files

- `PROOF.md` — complete proof, role of computation, relation to earlier work, and references.
- `verify.py` — standalone deterministic verification script (symbolic, exact integer/rational, certified ball arithmetic, and clearly labeled diagnostic sanity checks).
- `check_output.txt` — exact stdout produced by running `verify.py`.
- `README.md` — this overview.
- `log.md` — dated UTC work log with search records, opened sources and SHA-256 digests, failed/superseded attempts, and verification summary.

## How to run

Requires Python 3 (tested with Python 3.13.18) with `sympy` (1.14.0), `python-flint` (0.9.0), and `numpy` (2.5.5). From this directory, run:

```sh
env -i PATH=/usr/bin:/bin python3 -I -B -W error verify.py
```

The script sets single-threaded BLAS environment variables, takes no command-line arguments (exiting with status 2 and a usage message on stderr if given any), writes nothing to stderr on success, and ends with `VERIFIED` (matching `check_output.txt` byte-for-byte, including under `-O`).

## Sources

All arXiv identifiers give the exact PDF versions opened and checked; page and equation numbers in `PROOF.md` refer to those arXiv versions. Only [6] is used logically (in Section 7, for Theorem 2 and Corollary 2); [1–5, 7] are cited for context and attribution only.

1. C. W. J. Beenakker, "Random-matrix theory of quantum transport," *Rev. Mod. Phys.* **69**, 731–808 (1997), doi:10.1103/RevModPhys.69.731, arXiv:cond-mat/9612179v1.
2. O. Agam, I. Aleiner, and A. Larkin, "Shot noise in chaotic systems: 'classical' to quantum crossover," *Phys. Rev. Lett.* **85**, 3153–3156 (2000), doi:10.1103/PhysRevLett.85.3153, arXiv:cond-mat/9912086v3.
3. R. S. Whitney and Ph. Jacquod, "Shot noise in semiclassical chaotic cavities," *Phys. Rev. Lett.* **96**, 206804 (2006), doi:10.1103/PhysRevLett.96.206804, arXiv:cond-mat/0512516v3.
4. P. G. Silvestrov, M. C. Goorden, and C. W. J. Beenakker, "Noiseless scattering states in a chaotic cavity," *Phys. Rev. B* **67**, 241301 (2003), doi:10.1103/PhysRevB.67.241301, arXiv:cond-mat/0302204v2.
5. T. J. Christiansen and A. Uribe, "The semiclassical structure of the scattering matrix for a manifold with infinite cylindrical end," *Amer. J. Math.* **147**(5), 1285–1330 (2025), doi:10.1353/ajm.2025.a971092, arXiv:2112.12007v2.
6. M. F. Demers and H.-K. Zhang, "A functional analytic approach to perturbations of the Lorentz gas," *Comm. Math. Phys.* **324**(3), 767–830 (2013), doi:10.1007/s00220-013-1820-0, arXiv:1210.1261v1.
7. T. J. Christiansen and K. Datchev, "Wave asymptotics for waveguides and manifolds with infinite cylindrical ends," *Int. Math. Res. Not.* **2022**(24), 19431–19500 (2022), doi:10.1093/imrn/rnab254, arXiv:1705.08972v2.
