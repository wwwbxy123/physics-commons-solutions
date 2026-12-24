# PC-12227: Weak Enstrophy Loss for Incompressible Euler Orbits on Compact Oriented Real-Analytic Surfaces with an Isometric Circle Action

- **Problem:** PC-12227 (`PC-012227`), *Weak enstrophy loss for some Euler orbit on each analytic two-dimensional domain* (https://openrsi.foundation/openrsi-physics/#commons/p/PC-12227)
- **Claim:** `partial result` (no official checking program; expert verification; no catalog milestones)

## Result Summary and Exact Scope

We prove (Theorem 1.1 in `proof.md`) that every compact oriented real-analytic Riemannian surface $(M, g)$, with or without real-analytic boundary $\partial M$, admitting a nonzero smooth Killing vector field tangent to $\partial M$ (equivalently, a nontrivial smooth isometric $S^1$-action on at least one connected component $M_0$) has a stationary flow $u_* \in \mathcal{Y}(M)$ and an initial velocity $u_0 \in \mathcal{Y}(M)$ (divergence-free, tangent to $\partial M$, $\omega_0 = \operatorname{curl}_g u_0 \in L^\infty(M)$) whose unique global Yudovich Euler solution $u(t)$ satisfies $u(t) \to u_*$ strongly in $L^2(M; TM)$, $u(t) \rightharpoonup u_*$ weakly in $H^1(M; TM)$, and $\omega(t) \rightharpoonup \omega_*$ weakly in $L^2(M)$ as $t \to +\infty$, with exact strict enstrophy drop $\|\omega(t)\|_{L^2(M)}^2 - \|\omega_*\|_{L^2(M)}^2 = \mathcal{I}_\infty > 0$ for all $t \in \mathbb{R}$.

By Lemma 2.1, $M_0$ carries a warped-product metric $g = dr^2 + f(r)^2\, d\theta^2$ and splits into three quantitative cases (each yielding a one-parameter family of $k_0$-fold symmetric orbits for $\varepsilon \in (0, \varepsilon_0]$ with drop $\varepsilon^2 I_0 > 0$ and $\|u(s) - u_*\|_{L^2(M_0)} \le C \varepsilon t^{-1}$ for all $s \ge 0$, where $t = T_0 + s$ with $T_0 = 64$ in Cases I and III and $T_0 = 10^{40}$ in Case II):

1. **Case I (Theorem 1.2, $\partial M_0 \neq \emptyset$, $u \in C^\infty$):** All annuli of revolution (both flat cylinders $f \equiv f_0$ and annuli with $f' \not\equiv 0$, including flat planar annuli $\{r_1 \le r \le r_2\}$ and curved annuli) and all non-flat disks of revolution ($f(r) \not\equiv r$, such as spherical caps and hyperbolic disks), around a constant-vorticity steady flow ($\omega_* = 0$ when $M_0$ is an annulus with $f' \not\equiv 0$).
2. **Case II (Theorem 1.3, $\omega_0 \in L^\infty$ discontinuous, $u_0 \in \bigcap_{p < \infty} W^{1,p}$):** All flat closed disks $\mathbb{D}_R$ ($\partial M_0 \neq \emptyset$), all spheres of revolution ($\partial M_0 = \emptyset$, including $\mathbb{S}^2$ and asymmetric spheres), and all flat tori ($\partial M_0 = \emptyset$, $f \equiv f_0$, any twist $\alpha_0 \in \mathbb{T}$). The vorticity is a piecewise-constant vortex patch with one or two real-analytic closed jump curves plus a $C^\infty$ ring supported strictly away from the jump curves.
3. **Case III (Theorem 1.4, $\partial M_0 = \emptyset$, $u \in C^\infty$):** All non-flat $S^1$-invariant tori ($f' \not\equiv 0$, any twist $\alpha_0 \in \mathbb{T}$), around a harmonic steady flow $\Omega_* = \Gamma / f^2$ ($\omega_* \equiv 0$), with non-conserved meridional harmonic flux satisfying $|Q(s)| \le C \varepsilon^2 t^{-3}$.

Proposition 1.5 adds three general-surface structural properties (Radon–Riesz equivalence with strong $L^2$ non-precompactness, reflection permanence across a separating fixed-point geodesic locus disjoint from the boundary, and a Borel-coding necessary condition for generalized minimality), and Corollary 1.6 deduces equatorially symmetric spheres (including $\mathbb{S}^2$) and reflection-symmetric untwisted tori (including rectangular flat tori) directly from Theorem 1.2 and Proposition 1.5(b).

**Prior art and remaining open cases.** Flat cylinders ($f \equiv f_0$) already follow from Ionescu–Jia (2020, 2023) and Masmoudi–Zhao (2024), and rectangular flat tori follow from those results via odd reflection; see `proof.md` Section 1.3 for the full 24-statement classification table. The proof here is self-contained and uses no unrefereed preprint (nor the prior nonlinear inviscid damping theorems) as a premise. Surfaces admitting no nonzero smooth Killing field tangent to $\partial M$ (such as non-circular ellipses, generic planar domains, pairs of pants, and closed surfaces of genus $\ge 2$) remain open, as do open-set forward asymptotic stability, generic non-precompactness, and $C^\infty$ or real-analytic examples in the Case II geometries.

## Method

We solve a final-state problem backward from $T_n = T_0 + n$ to $T_0$ ($T_0 = 64$ in Cases I and III; $T_0 = 10^{40}$ in Case II) for a zero-mean Gevrey-$8/7$ asymptotic profile $F_\infty(z, y) = \varepsilon c_\chi \chi(y) \cos z$ localized to a $k_0$-fold symmetric interior ring of width $O(1/k_0)$ around a radius $r_*$ with $f(r_*)\Omega_*'(r_*) = 1$, then extract a diagonal limit as $T_n \to \infty$ and set $u_0 := u(T_0)$ (shifting time to $s = t - T_0 \ge 0$ in Theorems 1.2–1.4). Fixing the asymptotic shear removes dynamical coordinate changes; a closed-form integral imbalanced weight at Gevrey exponent $\sigma = 3/4$ (Lemma 3.3) closes the ring estimates; and the $k_0$-fold zoom-in plus a uniform conformal exterior scattering bound (Lemma 4.1) inverts the curved elliptic operator by a Neumann series (Lemma 4.2). In Case II, a flattened strip expansion (Lemma 6.2), a normal-form splitting $h = h^{\mathrm{inst}} + r$, and the exact Riemannian Reynolds-stress identity (Lemmas 2.2(b) and 6.3) control the vortex-patch core. In Case III, the leading $O(t^{-2})$ meridional-flux kernel $K(r) = f^5(f f'' - 2(f')^2)/(8 \Gamma^2 (f')^3)$ changes sign on every component of $\{f' > 0\}$ via $(f'/f^2)' = (f f'' - 2(f')^2)/f^3$, so an intermediate-value choice of $r_*$ sets $c_2 = 0$, while a two-term WKB expansion, even $z$-parity, and a matched terminal zero mode $T_n^{-2} \tilde{g}^{(2)}$ yield $|Q(t)| = O(\varepsilon^2 t^{-3})$.

## Package Contents

- `README.md` — this overview and reproduction instructions.
- `proof.md` — complete, self-contained proof (Sections 1–8, 24 numbered statements, 21 references).
- `verify.py` — standalone offline exact (`fractions.Fraction`, `sympy`) and 160-bit ball-arithmetic (`python-flint` `arb`/`acb`) verifier of all symbolic identities, numerical constants, and finite-grid sanity checks (zero floating-point literals, zero floating-point conversions, zero assertion statements).
- `check_output.txt` — exact output of `verify.py` (`ALL 39350 CHECKS PASSED`).
- `log.md` — UTC-timestamped research, literature-search, and verification log.
- `issue_draft.md` — draft Physics Commons submission issue with explicit placeholders and unchecked consent boxes.

## Reproduction

Requires Python 3.13 (tested with 3.13.18), `sympy` (1.14.0), and `python-flint` (0.9.0); no network access or external data files are used. From the directory containing `verify.py`:

```sh
env -i PATH=/usr/bin:/bin OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  python3 -W error -I -B verify.py > out.txt
cmp out.txt check_output.txt
```

(If `sympy` and `python-flint` are installed in a virtual environment, invoke that environment's `python3` executable.) Runtime is roughly 13–18 seconds on a single CPU core.

## Primary Sources

See `proof.md` Section 8.3 and `issue_draft.md` for the full bibliography of 15 directly opened arXiv PDFs (11 refereed, including Khesin–Misiołek–Shnirelman `arXiv:2205.01143v2`, Bedrossian–Masmoudi `arXiv:1306.5028v3`, Ionescu–Jia `arXiv:1808.04026v2`, `arXiv:1904.09170v1`, `arXiv:2001.03087v1`, Masmoudi–Zhao `arXiv:2001.08564v1`, Zillinger `arXiv:1605.05959v1`, Lin–Zeng `arXiv:1004.5149v1`, Elgindi–Murray–Said `arXiv:2211.08418v1`, Drivas–Elgindi–Jeong `arXiv:2305.09582v3`, and Elgindi `arXiv:2511.16254v2`; plus 4 unrefereed preprints cited for context only and never used as premises: `arXiv:2610.29975v1`, `arXiv:2603.20065v2`, `arXiv:2608.24840v2`, `arXiv:2611.09444v2`) and 6 classic/background references cited via metadata or bibliographies without opening full text.
