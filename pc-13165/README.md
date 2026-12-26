# PC-13165 (3D Ising Block C4): Curved Interface Fluctuations

Partial result for [Physics Commons PC-13165](https://openrsi.foundation/openrsi-physics/#commons/p/PC-13165), [3D Ising collection, block C4](https://openrsi.foundation/openrsi-physics/ising-3d/C4/) (*Fluctuation scale of curved interfaces imposed by boundary spins in the 3D Ising model*).

- **Claim:** `partial result` (the full typical one-point displacement scale, heuristically $\Theta(\sqrt{\log L})$, and any diverging $\omega(1)$ one-point lower bound remain open).
- **Model:** Exact zero-field, unit-coupling, nearest-neighbor ferromagnetic Ising model on $\mathbb{Z}^3$ with Gibbs weight proportional to $\exp(\beta \sum_{\{x,y\} \in E(V)} \sigma_x \sigma_y)$ (FK parameters $q = 2$, $p = 1 - e^{-2\beta}$) at a fixed finite inverse temperature $\beta > \beta_c(3)$. Surface tension $\tau_\beta$ follows the Cerf–Pisztora convention with no $1/\beta$ prefactor. No SOS/discrete Gaussian model, anisotropic $J \to \infty$ limit, growing-$\beta$ limit, Monte Carlo fit, or unrefereed preprint is used as a proof premise.
- **Builds on:** Accepted submissions [`#4726`](https://github.com/OpenRSI-Foundation/physics-commons/issues/4726) (Huai-Ming Yu, Grade B, 2026-12-22) and [`#5658`](https://github.com/OpenRSI-Foundation/physics-commons/issues/5658) (Xiao Huang, Grade C, 2026-12-24). All proofs and `verify.py` are written independently.

## Summary of Main Results

The full paper in `proof.md` contains 18 numbered results (4 theorems, 1 corollary, 13 lemmas), classified individually in `proof.md` §1.4 (6 `new`, 9 `generalization/refinement`, 2 `independent re-derivation / rigorous certification of known result`, 1 `restatement of known/textbook result`). Theorems 1–3 require no regularity, strict convexity, or ellipticity assumption on $\tau_\beta$; Theorem 4 is explicitly conditional.

| Result | Regime and key hypotheses | Main conclusion |
|---|---|---|
| Corollary 3.2 | Exact 3D Ising, $\beta \ge 2/3$ (and $\beta' = 199/300$) | $\beta_c(3) \le 199/300 < 2/3$; $\mu_\beta^-(0 \leftrightarrow_+ \partial_{\mathrm{in}} B_r(0)) \le C_{\mathrm{P}} e^{-c_{\mathrm{P}}' r}$ via Kraft contour bound $\frac{b}{12}(100/27)^b$; tilted-cut ratio $< 200/201$ at $\alpha_{\mathrm{raw}} = 1/400$. |
| Theorem 1 | Any fixed $\beta > \beta_c(3)$, any finite $V \subset \mathbb{Z}^3$, mixed $+$/$-$/free boundary, $R \ge R_0(\beta)$, $B_{2R}(y) \subset V^\circ$ | $\phi_V^{+-}(y \in C_+,\, k_0^3 \lvert G_+(B_{2R}(y)) \rvert \le \eta_0 R^3) \le C_1 e^{-c_1 R}$ and $d_{\mathrm{TV}}(\mu_V^\eta\rvert_{B_{\lfloor R/8 \rfloor}(y)}, \mu_\beta^-\rvert_{B_{\lfloor R/8 \rfloor}(y)}) \le \phi_V^{+-}(Q_-(y, R)) + C_1 e^{-c_1 R}$ (and symmetrically for $+$). |
| Theorem 2 | Any fixed $\beta > \beta_c(3)$, bounded open connected Lipschitz $\Omega \subset \mathbb{R}^3$, disjoint relatively open $\Gamma_+, \Gamma_-$ ($\Gamma_+ \cup \Gamma_-$ dense, $\mathcal{H}^2(\gamma) = 0$), Hypothesis (P) (unique minimizer $(\emptyset, A_*^-, A_*^+)$ and $C^2$ bulk patch $\Sigma_0$, half-length $a > 0$) | $O(e^{-cL})$ bulk pure-phase TV relaxation and bulk exclusion; for fixed $\epsilon \in (0, a')$, $c_2 e^{-C_2 \epsilon L} \le \mathbb{P}(H_L \ge \epsilon L, G_L) \le \mathbb{P}(\lvert H_L \rvert \ge \epsilon L) \le C_\epsilon e^{-c_\epsilon L}$ (upper tail for all $\epsilon \in (0, a)$); $H_L/L \to 0$ in all $L^p$ ($p > 0$); centered lower tails on $(0, aL/4)$; $\mathrm{Var}(H_L) \ge c_{\mathrm{v}} > 0$; $\Omega(\log L)$ patch-maximum on a positive-area coordinate rectangle (for $H_L^{\mathrm{FK}, \pm}, H_L^{(K)}, H_L^{\mathrm{raw}}$). |
| Theorem 3(a) | Any fixed $\beta > \beta_c(3)$, all real $M \ge 20$, all $n \in S^2$, $x_0 \in \mathbb{R}^3$, right-handed frame $\mathcal{R} = (e_1', e_2', n)$ | $\tau_\beta(n) - C/M \le \tau_M(x_0, \mathcal{R}) \le \tau_M^{\mathrm{spin}}(x_0, \mathcal{R}) \le \tau_\beta(n) + C ((\log\log M)/\log M)^{1/2}$, with $C = C(\beta)$. |
| Theorem 3(b)–(c) | Any fixed $\beta > \beta_c(3)$, bounded open convex $\Omega$, $\mathcal{L}^3(N_\rho(\gamma)) \le C_\gamma \rho^2$ ($\rho \in (0, 1]$); plus Hypothesis (P) for (c) | $\log \phi_L^\gamma(J_L) \ge -L^2 \mathcal{I}(E_*) - C_{\mathrm{err}} L^2 ((\log\log L)/\log L)^{1/2}$; LDP upper bound for $\delta \ge 2 C_{\mathrm{err}} ((\log\log L)/\log L)^{1/2}$ ($L^1$-smoothing tolerance $L^{-1/10}$); shrinking scale $h_*(L) = o(L)$ via $\underline\omega$ with uniform $\exp[-\Theta(h)]$ tails on $[h_*(L), a' L]$, $\mathbb{E}[\lvert H_L \rvert^p]^{1/p} \le 2^{1/p} h_*(L)$, and $\mathrm{Var}(H_L) \le 2 h_*(L)^2$. |
| Theorem 4(a) (conditional) | Theorem 3(c) plus $\mathcal{I}(E) - \mathcal{I}(E_*) \ge c_{\mathrm{st}} \mathcal{L}^3(E \Delta E_*)^q$ ($c_{\mathrm{st}}, q > 0$) | Theorem 3(c) holds with $h_*(L) = C L ((\log\log L)/\log L)^{1/(6q)}$. |
| Theorem 4(b) (conditional) | Any fixed $\beta > \beta_c(3)$, $n \in S^2$ with $z_n \in \mathbb{R}^3$, $c_0 > 0$: $z_n \cdot n = \tau_\beta(n)$ and $\tau_\beta(\nu) - z_n \cdot \nu \ge c_0 \lVert \nu - n \rVert_2^2$ on $S^2$ | For all real $M \ge 20$, $\tau_\beta(n) - C/M \le \tau_M(x_0, \mathcal{R}) \le \tau_M^{\mathrm{spin}}(x_0, \mathcal{R}) \le \tau_\beta(n) + C (\log\log M)/\log M$, with $C = C(\beta, c_0)$. |
| Theorem 4(c) (conditional) | Any fixed $\beta > \beta_c(3)$, $\Omega = (0, 1)^3$, $u \in C^2([0, 1]^2)$, $0 < c_u \le u \le 1 - c_u$, $F(p) = \tau_\beta(-p, 1) \in C^2(U)$ with $D^2 F \succeq \lambda I_2$ ($\lambda > 0$) on open $U \supset \nabla u([0, 1]^2)$ (allowing $\nabla u = 0$), $\mathrm{div}(DF(\nabla u)) = 0$ | Uniqueness of $E_* = \{z < u\}$; Caccioppoli stability $\ge c \mathcal{L}^3(E \Delta E_*)^2$ and $\ge c_\eta \rho^2 / \log(2/\rho)$ (for $\rho \in (0, 1/4]$, $\mathcal{B}(y, \rho) \subset \Omega$, $\mathcal{L}^3((E \Delta E_*) \cap \mathcal{B}(y, \rho)) \ge \eta \rho^3$); $\log \phi_L^\gamma(J_L) \ge -L^2 \mathcal{I}(E_*) - C_{\mathrm{lb}} L^2 (\log\log L)/\log L$; $L^1$ error $\le C ((\log\log L)/\log L)^{1/2}$ (failure $\le e^{-L^{3/2}}$); $h_*(L) = C L (\log\log L)/(\log L)^{1/2}$ with uniform $\exp[-\Theta(h)]$ tails on $[h_*(L), a' L]$, $L^p$/variance bounds, and Hausdorff localization outside $N_{h_*(L)/L}(\partial\Omega \cup \Sigma_*)$ (failure $\le C' e^{-c' h_*(L)}$). |

**Separator scope in Theorems 2, 3(c), and 4(a),(c):** (i) microscopic FK heights $H_L^{\mathrm{FK}, +}$, $-H_L^{\mathrm{FK}, -}$, and discrete FK Voronoi $H_L^{\mathrm{FK}}$ for all $\beta > \beta_c(3)$ (patch-maximum proved for $H_L^{\mathrm{FK}, \pm}$); (ii) fixed-finite-$K$ ($8 \mid K$) block-spin majority separator ($K \ge K_0(\beta)$ for bulk exclusion of $C_\pm^{(K)}$; $K \ge K_0(\beta, \Omega)$ plus boundary-tube Hypothesis (T) for hole-filled $P^{(K)}/M^{(K)}$ and $H_L^{(K)}$, with Hypothesis (T) automatic in Theorem 4(c)); and (iii) the raw-spin hole-filled separator $H_L^{\mathrm{raw}}$ of `#4726` assuming $\mu_\beta^-(0 \leftrightarrow_+ \partial_{\mathrm{in}} B_r(0)) \le C_0 e^{-c_0 r}$ (giving bulk exclusion of $P^{\mathrm{raw}}$ from $A_*^-$ and $C_-^{\mathrm{raw}}$ from $A_*^+$, plus full two-sided $P^{\mathrm{raw}}/M^{\mathrm{raw}}$ exclusion and $G_L^{\mathrm{raw}}$ for all $\beta \ge 2/3$; in Theorem 2(c), $o(1/r)$ decay suffices for $H_L^{\mathrm{raw}}/L \to 0$ in $L^p$, $\mathrm{Var}(H_L^{\mathrm{raw}}) \ge c_{\mathrm{v}} > 0$, and the patch-maximum without endpoint conditioning). Constants in Theorems 2–4 depend on the fixed data (and on $K$ in the block-spin bounds) and are independent of $h$ and $L$ in the uniform tail bounds; constants inherited from [CP01] and [DGR20] are non-explicit.

## Method

1. **Local FK amputation and TV relaxation (§§2–4):** Fixed-scale $k_0(\beta)$ concentric-cube amputation of $U_2$-fattened $\ell^1$-connected hulls with four-layer collar stepping and Loomis–Whitney isoperimetry, paired with a dual-edge-parity Kraft BFS contour bound $\frac{b}{12}(100/27)^b$ and ratio weak mixing from [DGR20, Corollary 1.4].
2. **Separators and lower bounds (§5):** Dead-end-hair FK surgery (including Voronoi closest-point surgery), FK line-hitting, Lipschitz boundary-slab percolation for jointly $K$-good blocks, and a tilted-cut ($\alpha_{\mathrm{raw}} = 1/400$) plus discrete cube Poincaré argument for $M^{\mathrm{raw}}$ at $\beta \ge 2/3$.
3. **Quantitative surface tension and LDP (§§6–7):** Thin-annulus ($W = \lceil M^{1/2} \rceil$) FK decoupling via sequential monotone coupling and single-marginal Hoeffding; tile-gluing and a two-step 1D sawtooth (handling overhanging normals) via conical Carathéodory; two-scale ($k_0$ fixed, $K \asymp (\log L)^2$) FK coarse-graining; a heat-semigroup quantitative De Giorgi decomposition over $J \asymp \log L / \log\log L$ scales with seam-annulus cutoff, rotated $3 S_0$ columns, and boundary-crossing FK certificates; doubly-exponential telescoping of $\tau_{L_k}^{\mathrm{conv}}$; and a radial-shrink Kuhn-triangulation coarea lower bound.
4. **Conditional calibration and Riccati bootstrap (§8):** Global quadratic support and a polar-coordinate 2D-capacity inequality for arbitrary Caccioppoli sets (allowing $\nabla u = 0$), combined with a localized calibrated heat-semigroup deficit bound, a discrete Riccati lemma, and an AM–GM telescoping bootstrap with $(101/100)^2 (8/9) = 10201/11250 < 1$.

## External Proof Premises and Sources

All statistical-mechanics proof premises come exclusively from four peer-reviewed papers (full 26-entry bibliography, distinguishing 14 directly opened sources from 12 unopened bibliographic-context-only references, is in `proof.md` §9.2):

- **[CP01]** R. Cerf and Á. Pisztora, *Ann. Inst. H. Poincaré Probab. Statist.* 37(6), 643–724 (2001), DOI `10.1016/S0246-0203(01)01083-4` (opened Numdam PDF: https://www.numdam.org/item/AIHPB_2001__37_6_643_0.pdf).
- **[Bod05]** T. Bodineau, *Probab. Theory Relat. Fields* 132(1), 83–118 (2005), DOI `10.1007/s00440-004-0391-6` (opened `arXiv:math/0309300v1`).
- **[Bod06]** T. Bodineau, *Probab. Theory Relat. Fields* 135(2), 153–168 (2006), DOI `10.1007/s00440-005-0457-0` (opened `hal-00003038v1`).
- **[DGR20]** H. Duminil-Copin, S. Goswami, and A. Raoufi, *Commun. Math. Phys.* 374(2), 891–921 (2020), DOI `10.1007/s00220-019-03633-y` (opened `arXiv:1808.00439v2`).

Closest context and comparison sources include Bodineau and Ioffe (2004, DOI `10.1007/s00023-004-0184-6`, opened `mp_arc 03-385`), Coquille (2015, DOI `10.1007/s10955-015-1211-3`, opened `arXiv:1411.3265v3`), Laslier and Lubetzky (`arXiv:2611.16943v2`, unrefereed preprint, context only, never a premise), and accepted submissions `#4726` and `#5658`.

## Limitations

The typical one-point displacement scale remains open: $O(L (\log\log L)/(\log L)^{1/2})$ is only logarithmically sublinear in $L$ (not polynomial $L^{1-\delta}$ and far from the heuristic $\Theta(\sqrt{\log L})$), and the one-point lower bound is $\mathrm{Var}(H_L) \ge c_{\mathrm{v}} > 0$ (no diverging $\omega(1)$ lower bound). Neither directional quadratic support nor local $C^2$ strict ellipticity of $\tau_\beta$ is proved here or in a refereed 3D Ising paper, so Theorem 4 is strictly conditional. Theorem 3 requires convexity of $\Omega$ and a 1D upper Minkowski seam. See `proof.md` §1.5 for the complete list of limitations.

## Files and Reproduction

- `proof.md` — complete self-contained proof, prior-art table (§1.4), verification summary (§9.1), and bibliography (§9.2).
- `verify.py` — standalone, offline, deterministic Python 3.10+ exact-arithmetic verifier (stdlib `collections`, `fractions`, `itertools`, `sys` only; zero floats, zero `/`, zero `assert`, zero network or filesystem I/O). Certifies the exact rational inequalities and scale-exponent relations and tests combinatorial and finite-graph lemmas on small deterministic instances, plus 12 negative controls (NC1–NC12); it performs no thermodynamic-limit inference.
- `check_output.txt` — exact stdout of `verify.py` (7 lines, ending in `ALL CHECKS PASSED`).
- `log.md` — UTC-timestamped research and verification log.
- `issue_draft.md` — draft Physics Commons submission issue.

PC-13165 has no official checking program (`verification: expert`). To reproduce `check_output.txt` (requires Python 3.10+; verified on Python 3.13.18, ~6 s CPU, ~20 MiB RSS):

```bash
python3 -I -B verify.py > out.txt
diff -u check_output.txt out.txt
python3 -I -OO -B verify.py | diff -u check_output.txt -
```
