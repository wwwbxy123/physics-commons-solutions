# PC-8279: Persistence of Exterior Cat's Eyes on Smooth Rotating Euler Patch Branches

- **Problem:** PC-8279 (`PC-008279`), https://openrsi.foundation/openrsi-physics/#commons/p/PC-8279
- **Claim:** `full solution` (answer: **Yes**, for every integer $m \ge 2$ and every finite $s > 0$)
- **Official checker:** None (`verification: expert`)

## Result

We prove that for every integer $m \ge 2$ and every finite $s > 0$ along the global curve $\mathscr{C}$ of smooth $m$-fold symmetric rotating Euler vortex patches constructed by Hassainia, Masmoudi, and Wheeler (HMW, Conjecture 1.4), the co-rotating flow $\dot z = \nabla^\perp \Psi(z)$ on $\mathbb{C} \setminus \overline{D(s)}$ has the exact cat's-eye streamline portrait:

- $m$ nondegenerate (hyperbolic) saddle stagnation points $P_k = r_s e^{2\pi i k/m}$ ($r_s > R(0)$) and $m$ nondegenerate centers $Q_k = r_c e^{i(2k+1)\pi/m}$ ($R(\pi/m) < r_c < r_s$), and no other stagnation points in $\mathbb{C} \setminus D(s)$;
- for each cyclic pair $(P_k, P_{k+1})$ (indices mod $m$), two disjoint real-analytic heteroclinic separatrices $\Gamma_{\mathrm{in}, k}$ and $\Gamma_{\mathrm{out}, k}$ in the sector $(2\pi k/m, 2\pi(k+1)/m)$ bounding an open recirculation cell $E_k$ (for $m = 2$, two separatrices in the upper half-plane and two in the lower half-plane);
- each punctured cell $E_k \setminus \{Q_k\}$ is foliated by real-analytic closed periodic orbits, each a Jordan curve enclosing $Q_k$;
- every other orbit in $\mathbb{C} \setminus \overline{D(s)}$ (and $\partial D(s)$ itself, so the conclusion also holds on $\mathbb{C} \setminus D(s)$) is a closed periodic orbit given globally as a single-valued, real-analytic, even, $2\pi/m$-periodic polar graph $r = \tilde r(\theta)$.

## Method

1. **Reduction and outer flow (purely analytic):** Direct Biot–Savart formulas give $\Psi_\theta > 0$ on the open fundamental sector, $\Psi_{r\theta} < 0$ and $\partial_r(\Psi_r/r) < 0$ for $r > R(0)$, and the unique saddle $P_0$. Strict superharmonicity $\Delta(r\Psi_r) = -4\Omega < 0$ in the inner annulus reduces the full portrait to center uniqueness/nondegeneracy on $\theta = \pi/m$ and $\Psi_r > 0$ on the portion of the inner separatrix inside $\{r < R(0)\}$.
2. **Order $m = 2$ (purely analytic):** Local uniqueness and local real-analytic reparametrization (HMW Theorems 3.3 and 4.6) identify $\mathscr{C}$ with the Kirchhoff ellipse family $\phi_q(w) = w + q/w$, $\Omega_q = (1 - q^2)/4$, $q \in (0, 1)$. An exact calculation shows that $\Psi_r$ has a unique simple zero on every exterior polar ray. (We also note that HMW's stronger auxiliary inequality (5.3b) fails on $\partial D$ for $q \in (\sqrt{2} - 1, 1)$, e.g. $(r\partial_r)^2\Psi^-/\Omega = +1/6$ at $q = 1/2$, $w = i$.)
3. **Unique center for all $m \ge 3$ (purely analytic):** The harmonic directional derivative $h = \partial_X \Psi$ along $\theta = \pi/m$ partitions the boundary of a truncated sector $\Sigma_M$ into one positive and one negative open arc separated by $P_0$ and $P_1$. A maximum-principle nodal-line argument forces $\{h = 0\} \cap \overline{\Sigma_M}$ to be a single smooth reflection-symmetric arc crossing $\theta = \pi/m$ at a unique nondegenerate center $Q_0$.
4. **Inner separatrix and uniform branch bounds for $m \ge 3$ (analytic + certified finite inequalities):** In saddle-rescaled strip coordinates ($R_* = r_s$), $\Psi_r > 0$ holds unconditionally on the inner half $x \in [0, \pi/2]$, whenever $|D|/(\pi R(0)^2) \ge 1/2$, and on the outer half $x \in (\pi/2, \pi)$ whenever $\Omega \ge 1/4$. In $R(0)$-rescaled strip coordinates, we prove and independently certify $\Omega > 1/4$ for all $m \ge 4$ and $H < 19/5$, $\Omega > 1/6$ ($c < 1$) for $m = 3$ (1D series barriers for $m \ge 9$, Fourier speed bounds for $m = 3, \dots, 11$, and 394 integer-certified 1-cut and 2-cut column-prefix inequalities for $m = 3, \dots, 8$). For $m = 3$ when $|D|/(\pi R(0)^2) < 1/2$, $c < 1$ forces $z_0 = 3\log(r_s/R(0)) < 1$, and two certified adaptive Arb box partitions (using a refined Tonelli decomposition, a new layer-width endpoint lemma on $(z/2, z)$, and a $b(z)$-split deficit estimate) establish $\Psi_r > 0$ on the entire outer half.

Every lemma and finite inequality adapted from HTZ or from the sibling PC-966 submissions (#660, #662) is reproved in `proof.md` and independently certified in `verify.py`.

## Files

- `proof.md` — complete proof, soundness of all enclosures, certified summary tables, and references.
- `verify.py` — standalone offline verifier (embeds the 394 integer barrier cuts; uses only Python stdlib `bisect` and `fractions` plus `python-flint`; 128-bit Arb, exact `fmpz_mpoly`, exact `int`/`Fraction`; zero floats, zero `assert` statements, zero external files).
- `check_output.txt` — exact stdout of `verify.py` (byte-identical under `-W error -I -B` and `-W error -I -B -O`).
- `log.md` — UTC-timestamped research and verification log.
- `issue_draft.md` — draft Physics Commons submission issue.
- `README.md` — this file.

## Reproduction

Requires Python 3.10+ (tested on Python 3.13.18) and `python-flint` (tested on 0.9.0). From this directory (or a clean directory containing only `verify.py`):

```bash
python3 -W error -I -B verify.py > out.txt
python3 -W error -I -B -O verify.py > out_opt.txt
cmp out.txt out_opt.txt
cmp out.txt check_output.txt
```

Single-core runtime is approximately 50–56 seconds with peak RSS about 494 MB. No network access is used.

## Sources

- Z. Hassainia, N. Masmoudi, and M. H. Wheeler, *Global Bifurcation of Rotating Vortex Patches*, *Commun. Pure Appl. Math.* 73(9), 1933–1980 (2020), DOI `10.1002/cpa.21855`, `arXiv:1712.03085v1`, https://arxiv.org/abs/1712.03085.
- D. Huang, J. Tong, and X. Zheng, *Uniformly Rotating Vortex Patches with 90-Degree Corners*, `arXiv:2608.13134v2` (2026), https://arxiv.org/abs/2608.13134.
- D. Titov, Physics Commons PC-966, issue #660 (https://github.com/OpenRSI-Foundation/physics-commons/issues/660) and issue #662 (https://github.com/OpenRSI-Foundation/physics-commons/issues/662).
