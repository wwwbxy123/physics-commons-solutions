# PC-13704: AdS Continuation of Black-Hole Contributions to the No-Boundary State

**Problem:** PC-13704 (`PC-013704`) — *AdS continuation of black-hole contributions to the no-boundary state* (`https://openrsi.foundation/openrsi-physics/#commons/p/PC-13704`)

**Claim:** `partial result` (rigorous theorems strictly within three symmetry-reduced, classical/zero-mode Einstein-gravity sectors; full 2D Kerr--(A)dS intersection numbers, general-$(R_2, L)$ Model C homology, full infinite-dimensional gravitational path-integral cycle selection, and one-loop/observer pair-creation factors remain open).

**Checker:** No official checking program exists for this problem (`verification: expert`); all core symbolic, algebraic, and interval-arithmetic steps are certified offline by `verify.py` (with the elementary large-$R$ and $\mathrm{AdS}_4$ ray estimates of Section 7.1 proved directly in `proof.md`).

## Main Results

We analyze the analytic continuation $\Lambda(\alpha) = -(3/\ell^2)e^{is\alpha}$ ($\alpha: 0 \to \pi$, $s \in \{-1, +1\}$) of the 4D Euclidean $\mathrm{AdS}$ black-hole path integral with $S^1 \times S^2$ outer boundary across three reduced models and compare with Kontsevich--Segal--Witten (KSW) allowability and black-hole pair creation:

1. **Theorem 1 (Model A — Asymptotic 4D $SO(3)\times U(1)$ horizon-radius integral):**
   - **Prescription I** (fixed asymptotic aspect ratio $L = R_1/R_2 > 0$, $\beta(\alpha) = \ell L e^{-is\alpha/2}$): an exact rigid phase-rotation identity relates the off-shell action to $e^{-is\alpha} W_{\mathrm{AdS}}(u; y)$ ($y = L/L_c$, $L_c = 2\pi/\sqrt{3}$). For $y > 1$ ($s = -1$), continuing $\Gamma_{\mathrm{AdS}} = [0,\infty)$ crosses a unique active Stokes wall at $\alpha_{\mathrm{St}}(y) = \arctan(2(y^2-1)^{3/2}/(3y^2-2)) \in (0, \pi/2)$ and an anti-Stokes wall at $\alpha_{\mathrm{aSt}}(y) = \alpha_{\mathrm{St}}(y) + \pi/2$, landing at $\alpha = \pi$ on $\mathcal{C}_+$ ($\arg\rho_+ = \pi/6$) with $(n_0, |n_-|, n_+) = (1, 1, 0)$. The surviving black-hole saddle is the physical positive-mass expanding Nariai saddle $\rho_-(\pi) = (\sqrt{3L^2-4\pi^2} + 2\pi i)/(3L)$, matching Turiaci--Wu (2025) Eqs. (2.15) and (2.18) in real part and finite phase (background-subtracted), while the unphysical negative-mass saddle is excluded ($n_+(\pi) = 0$). For $0 < y < 1$, $(n_0, |n_-|, |n_+|) = (1, 1, 1)$ throughout $(0,\pi)$; across the $\mathrm{dS}$ Stokes ray $\alpha = \pi$, the small all-minus black hole $\rho_- = iu_-/\sqrt{3}$ persists and dominates while the large all-minus black hole jumps $1 \to 0$. (The merger point $y = 1$ is excluded.)
   - **Prescription II** (fixed real $\beta > 0$, $y = \sqrt{3}\beta/(2\pi\ell)$, $z = \sqrt{3}r_+/\ell$): fails to reproduce the $\mathrm{dS}$ no-boundary wave function ($n(z_-^{\mathrm{II}}) = 0$ for all $y > 0$ on the negative-radius saddle $z_-^{\mathrm{II}} < -1$; $|n(z_+^{\mathrm{II}})|$ jumps $0 \to 1$ across $\alpha = \pi$ onto the exponentially decaying real sub-Nariai saddle $z_+^{\mathrm{II}} \in (0, 1)$).
2. **Theorem 2 (General $d = q+2 \ge 4$ and 4D Kerr--(A)dS at fixed twist):** In the asymptotic $SO(q+1)\times U(1)$ horizon-radius model, continuous $\Lambda$-rotation at fixed $L = 2\pi/\varphi > 0$ rotates $\Gamma_{\mathrm{AdS}}$ onto $\mathcal{C}_+$ ($\arg\zeta = \omega_q = \pi/(2(q+1))$) for every $q \ge 2$; a quadratic derivative identity certifies $|n_{\zeta_+}| = 1$ at the single value $\varphi = \varphi_* = \sqrt{q^2-1}\sin\omega_q$ in every dimension $q \ge 2$; and a deformed convergent ray $\omega \in (\frac{\pi}{2q}, \frac{\pi}{q+1})$ yields a self-contained closed-form bound $C_q(\omega)/\varphi$ proving $n_{\mathrm{large}} = 0$ for $q \equiv 0 \pmod 4$ whenever $\varphi > q$ and $C_q(\omega)/\varphi < E_q^{\mathrm{dS}}(\zeta_{\mathrm{large}})$ (certified for $d = 6$, $\varphi \ge 5$ and $d = 10$, $\varphi \ge 10$; cf. unrefereed `arXiv:2610.23743v1` Sec. 3.3, not used as a premise). In 4D Kerr--(A)dS at fixed real boundary twist $\alpha_{\mathrm{rot}}$, an exact two-variable off-shell rigid phase-rotation identity holds, with 9 Krawczyk-certified saddles and candidate Stokes angles for $(L, \alpha_{\mathrm{rot}}) \in \{5, 10, 20\} \times \{0, \pi, 2\pi\}$; full 2D Picard--Lefschetz intersection numbers $n_\sigma$ are not computed here.
3. **Theorem 3 (Model B — Finite-cavity York $r_+$-integral on $[0, R]$):** For fixed real $(R_1, R)$ with $R > \ell$, the moving branch points stay bounded away from $[0, R]$ by $|Q(r_+) - 3/\Lambda(\alpha)| \ge R^2 - \ell^2 > 0$, so $Z_{\mathrm{York}}$ continues holomorphically on $[0, R]$, but at $\alpha = \pi$ the square root becomes purely imaginary and $\operatorname{Re}(-I_E^{\mathrm{York}}) = \pi r_+^2/G$ is exponentially dominated by the wall-touching endpoint $r_+ = R$. Hence $\lim_{R\to\infty}$ and $\Lambda$-continuation do not commute on $[0, R]$.
4. **Theorem 4 (Model C — Two-variable Kantowski--Sachs minisuperspace lapse integral):** In the $\omega \to \infty$ sector ($R_2 > \ell$), the lapse saddle continues smoothly to the pure-phase $\mathrm{dS}$ orbifold. In the $\omega = 1$ sector, an exact off-shell large-$R_2$ scaling expansion ($\ell = 1$) recovers both Turiaci--Wu's $i S_{\mathrm{div}}$ (Eq. (2.17)) and Model A's cubic action, while a gap-free Morse--Lefschetz exclusion and `arb` winding-number homology certificate at the single fixed benchmark $(R_2, L, \Lambda, \omega, G) = (10, 5, 3, 1, 1)$ proves $[\Gamma_{\mathrm{DHL}}^+(\pi)]_{s=-1} = -[\mathcal{J}_{S_1}] + [\mathcal{J}_{S_2}] + [\mathcal{J}_{S_4}]$ and $[\Gamma_{\mathrm{DHL}}^-(\pi)]_{s=-1} = +[\mathcal{J}_{S_0}] - [\mathcal{J}_{S_1}] + [\mathcal{J}_{S_2}]$ (and their $s = +1$ reflections). At this benchmark, every linear combination $c_+\Gamma^+|_{s=-1} + c_-\Gamma^-|_{s=-1}$ obeys the topological obstruction $|n(S_0)| + |n(S_4)| \ge |n(S_1)|$: equal-leading-weight negative-mass contamination cannot be eliminated on a fixed rotation branch.
5. **Theorem 5 (KSW allowability re-derivation and pair creation):** Within the 4D diagonal $SO(3)\times U(1)$-symmetric ansatz, we independently re-derive the known 4D Schwarzschild--$\mathrm{dS}$ KSW threshold $L > L_{\mathrm{KSW}} = 2\sqrt{2}\pi/\sqrt{3} = \sqrt{2} L_c \approx 5.1302$ previously established by Hertog, Janssen, and Karlsson (2025) [Phys. Rev. D **111**, 046008, `arXiv:2408.02652v1`, Sec. III and III A, as $\bar{\lambda} = \beta_{\mathrm{EAdS}} H/(2\pi) > \sqrt{2/3}$ for the $L^-$ branch, with $L = 2\pi\bar{\lambda}$]. The new part is the self-contained, exact-algebraic and interval-certified sufficiency argument along the constant-determinant contour $z(s)^3 = \rho_+^3 + s(R^3 - \rho_+^3)$ for the unshifted asymptotic saddle $\rho_+$ (exact $\operatorname{Im} f > 0$ identity, 102-positive-monomial $\mathbb{Q}(\sqrt{2})$ certificate for $\operatorname{Im}(z^4 f) > 0$, elementary large-$R$ proof, and adaptive `arb` covers on $[0, 1]$ at $(L, R) = (26/5, 10), (6, 10), (10, 10)$, with $\operatorname{Im} f(R) = O(R^{-1}) \to 0$; cf. also unrefereed `arXiv:2610.23743v1` App. B, not used as a premise). KSW allowability in this ansatz is neither necessary nor sufficient for AdS-cycle contribution (Corollary 5B). Model A (Prescription I) reproduces the known tree-level Nariai ratio $|\Psi(S^1_L\times S^2)|^2/|\Psi(S^3)|^2 \to e^{-S_{\mathrm{dS}}/3} = e^{-\pi/(G\Lambda)}$, whereas the one-loop $\Psi_{\mathrm{1\text{-}loop}} \propto L^{-3}$ prefactor (Schwarzian plus rotational modes, Turiaci--Wu 2025 Sec. 3.5) and observer-induced decay-rate phases (Shi--Turiaci--Wu 2026) lie outside fixed-boundary $\mathrm{AdS}$ continuation. A per-result prior-art comparison table is in `proof.md` Section 1.1.

## Files

- `proof.md` — Full self-contained mathematical derivations, theorems, proofs, and literature comparison.
- `verify.py` — Standalone offline exact symbolic and 50-digit `python-flint` (`arb`/`acb`) interval verification script (5,296 checks, zero floats, zero `assert`s).
- `check_output.txt` — Exact deterministic output of `verify.py` (byte-identical across 7 clean-directory `env -i` single-threaded replays with 0 B stderr: 6 initial plus 1 revision replay on the unchanged `verify.py`).
- `log.md` — Chronological UTC research, literature, errata, and verification log.
- `issue_draft.md` — Draft Physics Commons solution issue body.
- `README.md` — This overview and reproduction guide.

## Reproduction

Requires Python 3.13+ with `sympy` (tested 1.14.0) and `python-flint` (tested 0.9.0):

```bash
env -i PATH=/usr/bin:/bin OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
    python3 -W error -I -B verify.py > check_output_local.txt
diff -u check_output.txt check_output_local.txt
```

To verify flag and hash-seed invariance (`-O` and `PYTHONHASHSEED`):

```bash
env -i PATH=/usr/bin:/bin PYTHONHASHSEED=11 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
    python3 -W error -B -s -P -O verify.py | diff -u check_output.txt -
```

## Primary Sources

- J.-L. Lehners, Phys. Rev. D **104**, 063527 (2021), `arXiv:2105.12075v2`, DOI `10.1103/PhysRevD.104.063527` (read from arXiv v2 PDF; journal PDF paywalled).
- A. Di Tucci, M. P. Heller, and J.-L. Lehners, Phys. Rev. D **102**, 086011 (2020), `arXiv:2007.04872`, DOI `10.1103/PhysRevD.102.086011`.
- T. Hertog, O. Janssen, and J. Karlsson, Phys. Rev. D **111**, 046008 (2025), `arXiv:2408.02652v1`, DOI `10.1103/PhysRevD.111.046008` (read from arXiv v1 PDF; published PRD PDF not opened).
- G. J. Turiaci and C.-H. Wu, JHEP **07** (2025) 158, `arXiv:2503.14639`, DOI `10.1007/JHEP07(2025)158`.
- X. Shi, G. J. Turiaci, and C.-H. Wu, JHEP **08** (2026) 191, `arXiv:2605.03015`, DOI `10.1007/JHEP08(2026)191`.
- R. Mahajan and K. Singhi, JHEP **11** (2025) 164, `arXiv:2509.08883`, DOI `10.1007/JHEP11(2025)164`.
- M. Kolanowski and D. Marolf, JHEP **12** (2026) 087, `arXiv:2603.24681`, DOI `10.1007/JHEP12(2026)087`.
- J. Maldacena, G. J. Turiaci, and Z. Yang, JHEP **01** (2021) 139, `arXiv:1904.01911`, DOI `10.1007/JHEP01(2021)139`.
- G. Conti and T. Hertog, JHEP **06** (2015) 101, `arXiv:1412.3728`, DOI `10.1007/JHEP06(2015)101`.
- D. Marolf, JHEP **07** (2022) 108, `arXiv:2203.07421`, DOI `10.1007/JHEP07(2022)108`.
- K. Singhi, JHEP **02** (2026) 138, `arXiv:2510.01313`, DOI `10.1007/JHEP02(2026)138`.
- C. Jonas, J.-L. Lehners, and J. Quintin, JHEP **08** (2022) 284, `arXiv:2205.15332`, DOI `10.1007/JHEP08(2022)284`.
- M. Kontsevich and G. Segal, Quart. J. Math. Oxford Ser. **72**, 673 (2021), `arXiv:2105.10161v1`, DOI `10.1093/qmath/haab027` (read from arXiv v1 PDF; published journal PDF not opened).
- Full reference list (including unopened classic references verified via metadata and disclosed unrefereed preprints cited only for background/comparison) appears in `proof.md`.
