# Quantitative Rotational Invariance for Critical 3D Ising Energy (up to $\gamma = 9$, Near-Record Scales) and One- or Two-Energy Mixed Correlations on Angle/Cone Domains (Partial Result, PC-90688)

**Problem:** Physics Commons PC-90688 (3D Ising collection, block B3: Rotational invariance, https://openrsi.foundation/openrsi-physics/ising-3d/B3/; proposal #4789).
**Claim:** `partial result` (expert-reviewed problem; no official checking program).

## Summary of Results

We study the zero-field nearest-neighbor ferromagnetic Ising model on $\mathbb{Z}^3$ at $\beta_c$ (each unordered bond counted once), with $\phi_\sigma(x) = \sigma_x$, centered six-bond energy $\phi_\varepsilon(x) = \sum_{y : \|y - x\|_1 = 1} (\sigma_x \sigma_y - \langle \sigma_x \sigma_y \rangle_{\beta_c})$, axial normalizations $g_\sigma(R) = \langle \phi_\sigma(0)\phi_\sigma(R e_1) \rangle_{\beta_c}$ and $g_\varepsilon(R) = \langle \phi_\varepsilon(0)\phi_\varepsilon(R e_1) \rangle_{\beta_c}$ (integers $R \ge 4$), and coordinatewise floor rounding $x_i(R, O) = \lfloor R O u_i \rfloor$. Write $B_R^{(\gamma)} := \max_{4 \le m \le R} m^\gamma g_\varepsilon(m)$ and $\mathcal{E}_{\gamma, \tau} := \{R \in \mathbb{Z}_{\ge 4} : B_R^{(\gamma)} \le R^\tau R^\gamma g_\varepsilon(R)\}$.

1. **Two-point envelope bounds up to $\gamma = 9$ (Theorem 1.1):** For any delayed reflection-positive (delay-$2$) $O_h$-invariant kernel $G : \mathbb{Z}^3 \to \mathbb{R}$ and lattice points $x, y \in \mathbb{Z}^3$ with $c_1 R \le \|x\|_2, \|y\|_2 \le C_1 R$ and $\lvert \|x\|_2 - \|y\|_2 \rvert \le A_0$:
   - for $\gamma \in [5, 9)$ ($\epsilon := 9 - \gamma \in (0, 4]$) and $\|x\|_\infty, \|y\|_\infty \ge 4$, $\lvert G(x) - G(y) \rvert \le C R^{-\delta_{\mathrm{env}}(\epsilon)} R^{-\gamma} B_R^{(\gamma)}(G)$ with $\delta_{\mathrm{env}}(\epsilon) = \frac{23\epsilon}{500(8 + \epsilon)}$;
   - for $\gamma \in [0, 5)$ and every $0 < \delta < \min(1/6, (5 - \gamma)/12)$, $\lvert G(x) - G(y) \rvert \le C R^{-\delta} R^{-\gamma}(B_R^{(\gamma)}(G) + \|G\|_\infty)$.
   Both constants $C$ are independent of $G$, and both bounds apply to $G_\varepsilon$.
2. **Sharpness of $\gamma = 9$ for delayed-RP kernels (Proposition 1.2):** A mollified 3D continuum Gaussian free field construction (not the critical Ising model) gives a bounded, strictly positive, $O_h$-invariant, strictly positive-definite kernel $G_* : \mathbb{Z}^3 \to (0, \infty)$ that is reflection positive on strictly separated half-spaces $\{x \cdot v \ge 1\}$ across all axial/face-diagonal site mirrors $x \cdot v = 0$ and axial bond mirrors $x \cdot v = 1/2$ (sites on $x \cdot v = 0$ excluded), with $G_*(m e_1) = 9 m^{-9}$ ($m \ge 1$) and $(G_*(5k, 0, 0) - G_*(3k, 4k, 0)) / G_*(5k e_1) = 6048/78125$ for all integers $k \ge 1$.
3. **Critical spin and energy scale bounds and densities (Proposition 1.3, Theorem 1.4):** For all integers $1 \le r \le R$, $g_\sigma(R) \ge c R^{-3/2}$, $c R^3 g_\sigma(R) \le \chi_R \le C R^3 g_\sigma(R)$, and $c(r/R)^2 \le g_\sigma(R)/g_\sigma(r) \le C(r/R)$. For all integers $R \ge 4$, $c R^{-5} \le g_\varepsilon(R) \le C R^{-2}$, and $\limsup_{R \to \infty} R^4 (\log R)^2 g_\varepsilon(R) > 0$. Consequently, for every $\tau > 0$, $\mathcal{E}_{\gamma, \tau}$ has upper logarithmic density at least $(\gamma - 4)/(\gamma - 1)$ for $\gamma > 4$ and lower logarithmic density at least $(\gamma - 5)/(\gamma - 1)$ for $\gamma > 5$.
4. **Normalized $n = 2$ energy rotational invariance (Corollary 1.5):** Uniformly over $u \in K$ (nonempty compact, separated by $c_0 > 0$, bounded by $C_0$) and $O \in O(3)$ (in particular $SO(3)$):
   - on $\mathcal{E}_{\gamma, \tau_2(\epsilon)}$ with $\tau_2(\epsilon) = \frac{\epsilon}{2000(8 + \epsilon)}$ ($\gamma \in [5, 9)$), the $g_\varepsilon(R)$-normalized rotation error is $O(R^{-\delta_2(\epsilon)})$ with $\delta_2(\epsilon) = \frac{\epsilon}{22(8 + \epsilon)}$ (independent of $K$); for $\gamma \in (4, 5)$, every $0 < \delta < (5 - \gamma)/12$ holds on $\mathcal{E}_{\gamma, \tau}$ with $\tau = \frac{1}{2}(\frac{5 - \gamma}{12} - \delta)$;
   - *conditional reduction (b):* if $\liminf_{R \to \infty} g_\varepsilon(m R)/g_\varepsilon(R) > m^{-9}$ for some integer $m \ge 2$, the bound holds for all integers $R \ge 4$ (with exponent $\delta_{\mathrm{env}}(9 - \gamma)$ for $\gamma \in [5, 9)$ or any $\delta < \min(1/6, (5 - \gamma)/12)$ for $\gamma \in (0, 5)$ whenever $m^{-\gamma}$ lies below the $\liminf$);
   - *conditional reduction (c):* if $-\kappa := \lim_{R \to \infty} (\log g_\varepsilon(R))/\log R$ exists in $[-\infty, \infty]$, then $2 \le \kappa \le 4$ and the bound holds for all integers $R \ge 4$ with every $0 < \delta < \min(1/6, (5 - \kappa)/12)$, in particular every $0 < \delta < 1/12$.
5. **Higher-point energy-containing tuples (Theorem 1.6, Corollary 1.7):** Odd-$\sigma$ tuples vanish identically for all $R \ge 4$. For $n \ge 3$, $\nu \in \{1, 2\}$ energy labels and $2k = n - \nu$ spin labels ($k \ge 1$), $\gamma \in [5, 9)$, and compact $K \subset (\mathbb{R}^3)^n$ (separation $\ge c_0$, norm $\le C_0$) satisfying the $O(3)$-invariant margin-$\eta$ condition (i) $\nu = 1, n = 3$: cosine of angle at the energy $\ge -1/\sqrt{3} + \eta$ (angle strictly below $\arccos(-1/\sqrt{3})$), (ii) $\nu = 1, n \ge 5$: all spins in a cone from the energy with cosine $\ge 1/\sqrt{3} + \eta$ (half-angle strictly below $\arccos(1/\sqrt{3})$), or (iii) $\nu = 2, n \ge 4$: all spins in opposite cones from the two energies (up to swapping them) with cosine $\ge \sqrt{3}/2 + \eta$ (half-angle strictly below $\pi/6$), the rotation difference is bounded for all integers $R \ge 4$ by $C R^{-2\delta_n} (R^{-\gamma} B_R^{(\gamma)})^{\nu/2} g_\sigma(R)^k$, and the $\prod_i g_{\alpha_i}(R)^{1/2}$-normalized difference is bounded by $C R^{-\delta_n}$ on $\mathcal{E}_{\gamma, \delta_n}$, uniformly over $u \in K$ and $O \in O(3)$, with explicit (unoptimized, $K$-dependent) $\delta_n(\epsilon; c_0, C_0, \eta) = \epsilon \cdot 2^{-82 - 11n} \cdot 5^{-L}$, $L = \lceil 2^{130 n^3} \frac{\max(C_0, 1) + n}{\min(c_0, 1)\min(\eta, 1/10)} \rceil$. Corollary 1.7 gives the corresponding conditional all-scale ($R \ge 4$) bounds under either hypothesis of Corollary 1.5(b) (exponent $2\delta_n(9 - \gamma; c_0, C_0, \eta)$) or 1.5(c) (exponent $\delta_n(4; c_0, C_0, \eta)$).

### Representative $n = 2$ Values vs. Prior Accepted #5985

| Source / $\gamma$ | Exponent on $\mathcal{E}_{\gamma, \tau}$ | Lower log density bound | Upper log density bound |
| --- | --- | --- | --- |
| #5985 [Dam26], $\gamma = 15/2$ | $1/4000000$ | $49/143$ | $5/13$ |
| #5985 [Dam26], $\gamma \uparrow 8$ | $10^{-6}(8 - \gamma)^2 \to 0$ | $\to 8/21$ | $\to 3/7$ |
| This work, $\gamma = 9/2$ | any $\delta < 1/24$ (e.g. $1/25$) | none proved | $1/7$ |
| This work, $\gamma = 5$ | $1/66$ | $0$ (trivial) | $1/4$ |
| This work, $\gamma = 7$ | $1/110$ | $1/3$ | $1/2$ |
| This work, $\gamma = 15/2$ | $3/418$ | $5/13$ | $7/13$ |
| This work, $\gamma = 8$ | $1/198$ | $3/7$ | $4/7$ |
| This work, $\gamma = 17/2$ | $1/374$ | $7/15$ | $3/5$ |
| This work, $\gamma = 89/10$ | $1/1782$ | $39/79$ | $49/79$ |
| This work, $\gamma = 9 - \epsilon$ ($\epsilon \downarrow 0$) | $\epsilon / (22(8 + \epsilon))$ | $(4 - \epsilon)/(8 - \epsilon) \to 1/2$ | $(5 - \epsilon)/(8 - \epsilon) \to 5/8$ |

### What Remains Open

1. Removing the near-record scale restriction $R \in \mathcal{E}_{\gamma, \tau}$ without an extra hypothesis on $g_\varepsilon$ (proving $\liminf_{R \to \infty} g_\varepsilon(m R)/g_\varepsilon(R) > m^{-9}$ for one integer $m \ge 2$ suffices in our regimes).
2. Removing the angle/cone restrictions (i)–(iii) in Theorem 1.6(b) and the dependence of $\delta_n$ on $(c_0, C_0, \eta)$.
3. Treating tuples with $\nu \ge 3$ energy insertions and an even number of spins.

## Method

- **Scale bounds (Section 3):** Self-contained proofs of the sliding-scale infrared bound, boundary linear prediction, and $g_\sigma(R) \ge c R^{-3/2}$ plus a quadratic iteration yielding $\chi_R \asymp R^3 g_\sigma(R)$ and $c(r/R)^2 \le g_\sigma(R)/g_\sigma(r) \le C(r/R)$. Combined with the spin-to-energy bound from #5985 this gives $g_\varepsilon(R) \ge c R^{-5}$. Averaging the pointwise Aizenman–Graham inequality over a 1D segment $A = \{2R\} \times \{-R, \dots, R\} \times \{0\}$ at good bubble scales gives $\limsup R^4 (\log R)^2 g_\varepsilon(R) > 0$.
- **Two-point rotation (Sections 4–5):** Real cosine/sine $x_3$-smearing reduces 3D delayed-RP kernels to 2D while lowering the decay exponent from $\gamma$ to $\gamma - 1$, inverted by Fourier summation by parts at arbitrarily small power loss. For $\gamma \in [5, 9)$, two-step position-space complex-angle continuation eliminates $m = \pm 4$ via positivity at both $iH$ and $\pi/4 + iH$, and shifted 2D Bernstein-ellipse interpolation gives contour-shift height $h_0 = 7/20$. For $\gamma \in [0, 5)$, a 2D $K_0$ multiplier with fourth-order Chebyshev divided differences handles the subtracted structure factor.
- **Higher-point rotation (Section 6):** Infinite-volume symmetric slab operators with finite-order spectral truncation (Lemma 2.5) control interior spins and outer-energy reflected norms without finite-width cylinders or strict $\eta > 0$. Height-indexed branches, imaginary-axis splitting, and log-convexity induction yield a reference-ball bound, propagated across explicit collision-free paths in the three $B_3$-separated domains via one-energy OS Cauchy–Schwarz transfer (Lemma 4.3) and unimodular-basis lattice analyticity (Lemma 4.2).

## Premises, Sources, and Attribution

Every proof relies on only four peer-reviewed statistical-mechanics premises (plus standard textbook analysis), listed in `proof.md` Section 1.3:
- Aizenman, Duminil-Copin, and Sidoravicius (2015), `doi:10.1007/s00220-014-2093-y`, `arXiv:1311.1937v3` (Corollary 1.5, Proposition B.1).
- Duminil-Copin and Tassion (2016), `doi:10.1007/s00220-015-2480-z`, `arXiv:1502.03050v3` (Theorem 2.1, Section 2.2 item 4, Proposition 2.2; publisher correction `doi:10.1007/s00220-018-3118-8` disclosed, unopened).
- Ding, Song, and Sun (2023), `doi:10.1007/s00440-022-01132-1`, `arXiv:2107.09243v3` (Corollary 1.3, (1.4)).
- Duminil-Copin and Panis (2025), `doi:10.1007/s00220-025-05236-2`, `arXiv:2404.05700v2` (Section 1 (1.3), Theorem 1.2, (1.12)).

No unrefereed preprint, Monte Carlo estimate, or conformal-bootstrap input is used as a premise. All arguments adapted from accepted Physics Commons submissions and unrefereed preprints are re-proved in full and credited in `proof.md` Sections 1.4 and 7 (including Aizenman–Duminil-Copin 2021, `doi:10.4007/annals.2021.194.1.3`, with separate corrigendum `doi:10.4007/annals.2024.199.1.7` disclosed, and accepted submissions #5985 by Jacob Damböck at commit `f4b58e2a997262d8b3e71a040c5e53e273aa93bf`, text CC BY 4.0 / code Apache-2.0, and #4785 by Huai-Ming Yu at commit `aea57b40f9cae45b02cb906b08e5708d76044886`). In `verify.py`, all code is written from scratch with no code copied from #5985 or #4785 (the undelayed `det = -46` Hankel matrix in negative control NC1 is credited to #4785 Section 8, and the central-difference identity is credited to #5985 `density.md` Section 1.1).

## Files

- `README.md` — this overview and reproduction instructions.
- `proof.md` — complete self-contained proof (Sections 1–7, 30 numbered results, 34-row prior-art table, 29 references).
- `verify.py` — standalone exact-arithmetic verifier (Python 3 standard library only: `fractions`, `itertools`, `sys`; no floating-point operations, no true division, no `assert` statements; 6 check suites and 10 negative controls).
- `check_output.txt` — exact stdout captured from running `verify.py` in a clean directory (Python 3.13.18, 9 lines, 1000 bytes).
- `log.md` — timestamped UTC work log (prior-art sweep, source checks, proof development, audit fixes, and verification).
- `issue_draft.md` — draft Physics Commons submission issue (with placeholders for identity, tools, materials, and trajectory, and unchecked credit-consent boxes).

## Reproduction

Run offline from a directory containing `verify.py` (takes a few seconds, single-threaded, no third-party packages, no command-line arguments):

```bash
env -i PATH=/usr/bin:/bin OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 python3 -I -B verify.py
```

Compare stdout against `check_output.txt` (verified byte-identical with exit code 0 and empty stderr across `-I -B`, `-I -B -O`, `-I -B -OO`, `-I`, `-O`, and `-OO` on Python 3.13.18):

```bash
python3 -I -B verify.py | cmp - check_output.txt
```
