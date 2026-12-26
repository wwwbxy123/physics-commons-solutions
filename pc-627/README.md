# PC-627 (3D Ising Collection, Block B6): Global and Sharpened Directional-Coupling Comparisons

Self-contained partial result for Physics Commons problem **PC-627** (3D Ising collection, block **B6**: Universality across couplings, `https://openrsi.foundation/openrsi-physics/ising-3d/B6/`).

## Summary of Results

Consider the ferromagnetic nearest-neighbor Ising model on the simple-cubic lattice $\mathbb{Z}^3$ (or torus $\mathbb{T}_L^3$), spins $\sigma_x \in \{-1, +1\}$, with positive dimensionless couplings $K_e = \beta J_e > 0$ on undirected edges $e$, $r_e = e^{2 K_e} > 1$, $p_e = 1 - e^{-2 K_e}$, and dimensionless external field $h \ge 0$ ($r_h = e^{2h} \ge 1$). Write $D_i = \sum_{e \parallel i} \partial_{K_e}$ for $i \in \{1, 2, 3\}$ and $\mathcal{B} = [K_L, K_H]^3$ with $K_L = \frac{1}{2}\log(3/2)$ and $K_H = \frac{1}{2}\log(8/5)$ ($r_e \in [3/2, 8/5]$). Prior accepted submissions on PC-627: `#4685` (`736/711555`, homogeneous $\mathcal{B}$, $L \ge 8$, $h = 0$) and `#5389` (`111127/20000000 > 1/180`, single-edge `4425/10^6`, inhomogeneous $\mathcal{B}$, $L \ge 8$, $h = 0$).

| Result | Observable class | Domain & field | Torus side | Certified bound (all $i \ne j$) | Comparison vs. prior accepted |
|---|---|---|---|---|---|
| Theorem 1(1)--(2) | Spin $\langle \sigma_x \sigma_y \rangle$ and $\langle \sigma_x \rangle$ | Any $1 < r_a^{\mathrm{lo}} \le r_a^{\mathrm{hi}}$, $K_e \in [K_{a(e)}^{\mathrm{lo}}, K_{a(e)}^{\mathrm{hi}}]$ (inh.), $h \in [0, h_0]$ | $L \ge 4$ | Explicit piecewise-rational $c_{\mathrm{spin}}(i, j; r^{\mathrm{lo}}, r^{\mathrm{hi}}; e^{2 h_0}) > 0$ | Explicit across all compact boxes at $h \ge 0$ and $L \ge 4$ |
| Theorem 1(3) inh. | Spin $\langle \sigma_x \sigma_y \rangle$ | $r_e \in [3/2, 8/5]$ (inh.), $h = 0$ | $L \ge 4$ | $149/5000 > 1/34$ (raw floor $0.029840058$) | Stated $> 5.363\times$ #5389, $> 28.810\times$ #4685 (raw $> 5.370\times$, $> 28.848\times$) |
| Theorem 1(3) hom. | Spin $\langle \sigma_x \sigma_y \rangle$ | $r_a \in [3/2, 8/5]$ (hom., 23 tiles), $h = 0$ | $L \ge 4$ | $2/59 > 1/30$ (raw floor $0.033923357$) | Stated $> 6.100\times$ #5389, $> 32.772\times$ #4685 (raw $> 6.105\times$, $> 32.796\times$) |
| Theorem 1(3) $h > 0$ | Spin $\langle \sigma_x \sigma_y \rangle$, $\langle \sigma_x \rangle$ | $r_e \in [3/2, 8/5]$ (inh.), $1 \le e^{2h} \le r_h$ | $L \ge 4$ | $> 1/41$ ($r_h = 10001/10000$), $> 1/42$ ($101/100$), $> 1/44$ ($11/10$), $> 1/56$ ($3/2$), $> 1/73$ ($2$) | Explicit $h > 0$ bounds on $\mathcal{B}$ |
| Theorem 2(1) | All increasing $q = 2$ FK $F$ | Any $1 < r_a^{\mathrm{lo}} \le r_a^{\mathrm{hi}}$, $K_e \in [K_{a(e)}^{\mathrm{lo}}, K_{a(e)}^{\mathrm{hi}}]$ (inh.), $h = 0$ | $L \ge 4$ | Closed-form piecewise-rational $c_{\mathrm{FK}}^{\mathrm{glob}}$; on $\mathcal{B}$: $250/107679 > 1/431$ ($> 0.002321715$) | Exact $> 2.244\times$ #4685 on $\mathcal{B}$, no computer evaluation |
| Theorem 2(2) | All increasing $q = 2$ FK $F$ | $r_e \in [3/2, 8/5]$ (inh.), $h = 0$ | $L \ge 8$ | Single-edge $D_f \ge (494/100000) D_e$ for adjacent perpendicular $e \parallel i, f \parallel j$ sharing one vertex (raw floor $0.004942279$) | Improves $4425/10^6$ in #5389 |
| Theorem 2(3) | All increasing $q = 2$ FK $F$ | $r_e \in [3/2, 8/5]$ (inh.), $h = 0$ | $L \ge 8$ | $207/20000 > 1/97$ (raw floor $0.010354868$) | Same class & inh. $\mathcal{B}$: stated $> 1.862\times$ #5389, $> 10.006\times$ #4685 (raw $> 1.863\times$, $> 10.010\times$) |
| Theorem 2(4) | All increasing $q = 2$ FK $F$ | $r_a \in [3/2, 8/5]$ (hom., 22 tiles), $h = 0$ | $L \ge 8$ | $1339/100000 > 1/75$ (raw floor $0.013399675$) | Hom. $\mathcal{B}$ (matching #4685) vs. #5389 inh. $\mathcal{B}$: stated $> 2.409\times$ #5389, $> 12.945\times$ #4685 (raw $> 2.411\times$, $> 12.954\times$) |

Note the observable-class distinction: Theorem 1 applies strictly to one- and two-point spin correlations and their nonnegative linear combinations or limits (including $m^+$, $m^{\mathrm{free}}$, $\chi$, and the Hessian of the finite-volume free-energy density; the correlation length $\xi_b$ is a monotone nonlinear functional of $G_K$ ordered via Theorem 3(1)), not to arbitrary increasing FK bond functions. Theorem 2 applies to all parameter-independent increasing $q = 2$ FK bond functions at $h = 0$.

Theorem 3 deduces: (1) infinite-volume ordering on every compact coordinate box $Q \subset (0, \infty)^3$ (for $m^{\#}, G^{\#}$ at $0 \le h \le h' \le h_0$, $\chi, \xi_b$ at $h = 0$, and free/wired local increasing $q = 2$ FK observables at $h = 0$); (2) global critical-surface shift bounds and almost-everywhere partial-derivative bounds on $\beta_c(J)$ (with $c^{-1} = 59/2 < 30$ on $\mathcal{B}$, compared with $20000000/111127 < 180$ in #5389); (3) equality of lower and upper logarithmic powers for $m^+, \chi, \xi_b$ and the centered pressure remainder $B(t v(t))$ (plus the scaled one-sided derivative sandwich and existing second-derivative exponent $\alpha \in [0, 1]$ for fixed $v$) along bounded strict-cone approaches terminating at the same interior critical point $K^* = \beta_c(J) J$, together with a pointwise joint $(K, h)$ magnetization sandwich for all $h(t) \in (0, h_0]$ and logarithmic-power equality under slow field variation ($\log(h(at)/h(t)) = o(\log(1/t))$ for fixed $a > 0$, or nondecreasing $h$ when $\varepsilon = +1$; and $\log(h(at)/h(t)) = o(\log(1/h(t)))$ when dividing by $\log(1/h(t))$); and (4) high-temperature asymptotic bounds showing both $c_{\mathrm{spin}}$ and $c_{\mathrm{FK}}^{\mathrm{glob}}$ achieve at least a factor of $1/2$ (within a factor of $2$) of the sharp optimum as $\lVert K \rVert_\infty \downarrow 0$ uniformly over coupling ratios.

## Explicit Scope (What Remains Open)

This is strictly a **partial result**. It does **not** prove existence of critical exponents, equality of exponents across distinct fixed coupling ratios $J / \lVert J \rVert \ne J' / \lVert J' \rVert$, equality of correlation-length exponents $\nu_1 = \nu_2 = \nu_3$ along the three lattice axes at a fixed $K^*$, or any off-critical level-width condition.

## Methods

- **Theorem 1:** Two-copy disagreement-set plaquette surgery combined with a self-contained single-source random-current switching bound (Lemma 3(2)), Simon's single-vertex inequality (Lemma 3(3)), and a two-site expansion with an optional shared ghost vertex (Lemma 4). All bounds are explicit piecewise-rational functions of $r_e$ and $r_h$ (continuous in $(r^{\mathrm{lo}}, r^{\mathrm{hi}})$ at fixed $r_h$, with a jump at $r_h = 1$ from $\mathbf{1}_{r_h > 1}$); bulk-buffer estimates (Theorem 1(2)) handle free and plus boundary conditions on $\Lambda_N$.
- **Theorem 2:** A multi-edge monotone-difference FKG inequality (Lemma 5) eliminating subtraction terms for arbitrary subsets $S$ with coordinatewise jump lower bounds, combined with a two-stage conditioning on the vertex-disjoint diagonal pair $S_0 = \{e_2, e_3\}$ (keeping the pinned set a single vertex $P = \{Y\}$ in both slices) followed by $S_1 = \{e_1, e_4\}$ ($P = \{Y, Z'\}$). Extending the punctured-lattice single-site bonus and affine pair-deficit majorant framework of #5389 (and #4685), exact upper moments are computed on the 63-site $\ell_1$-ball $B_3$ via a $z = 0$-plane separator kernel (reducing $2^{18}$ to $256 \times 16$), and exact lower two-point bounds are computed via a bit-rotated $4 \times 4 \times 7$ free transfer matrix and free $B_3$.

No unrefereed preprint is used as a premise; every correlation inequality and pressure-derivative step is proved self-containedly in `proof.md`.

## Files

- `proof.md` — complete, self-contained proof (Lemmas 1--5, Theorems 1--3), explicit scope, Section 1.5 per-theorem prior-art comparison table, 23-tile $c_{\mathrm{spin}}$ and 22-tile $c_{\mathrm{FK}}$ certificate tables, and verified bibliography.
- `verify.py` — standalone exact-arithmetic verifier (Python 3.10+ standard library only: `fractions`, `itertools`, `operator`; zero floating-point or complex literals, zero `float()` calls, zero `assert` statements).
- `check_output.txt` — exact captured stdout of `verify.py` (deterministic, byte-identical across clean-directory `env -i` replays under `-I -B` and `-I -OO -B`, with bytecode equivalence `opt=0 == opt=1` and `strip_doc opt=1 == opt=2` verified).
- `log.md` — timestamped UTC work log of searches, experiments, fixes, abandoned directions, and verification commands.
- `issue_draft.md` — draft Physics Commons submission body with placeholder metadata and unchecked consent boxes.

## Directly Opened Sources

- Physics Commons PC-627 / block B6 page: `https://openrsi.foundation/openrsi-physics/ising-3d/B6/`
- H.-M. Yu, Physics Commons accepted submission #4685 (2026-12-22): `https://github.com/hmyuuu/OP/tree/8bdff4f10e22a063d820ef467ec957f3a7aea78a/problems/PC-627`
- F.-Y. Kuang, Physics Commons accepted submission #5389 (2026-12-23): `https://github.com/fykuang02/PC-627/tree/465a412d89dd289be4a3969f1df768d729098a6f`
- M. Aizenman, H. Duminil-Copin, and V. Sidoravicius, *Commun. Math. Phys.* **334**, No. 2 (2015), 719--742, DOI `10.1007/s00220-014-2093-y` (author PDF: `https://www.ihes.fr/~duminil/publi/Ising3d.pdf`)
- M. Aizenman and G. Grimmett, *J. Stat. Phys.* **63**, Nos. 5/6 (1991), 817--835, DOI `10.1007/BF01029985` (author PDF: `https://www.statslab.cam.ac.uk/~grg1000/papers/jsp63-817.pdf`)
- C. E. Bezuidenhout, G. R. Grimmett, and H. Kesten, *Commun. Math. Phys.* **158**, No. 1 (1993), 1--16, DOI `10.1007/BF02097229` (author PDF: `https://www.statslab.cam.ac.uk/~grg/papers/potts.pdf`)
- H. Duminil-Copin and V. Tassion, *arXiv:1502.03050v3* (submitted 2018-01-21; PDF: `https://arxiv.org/pdf/1502.03050v3`; corresponding published journal version CMP **343** (2016), 725--745, and 2018 Correction CMP **359**, 821--822, were checked via Crossref metadata only — publisher PDFs not opened directly)
- G. Grimmett, *J. Stat. Phys.* **75**, Nos. 1/2 (1994), 67--121, DOI `10.1007/BF02186281` (author PDF: `https://www.statslab.cam.ac.uk/~grg1000/papers/USpotts2.pdf`)

Classic references (Aizenman 1982, DOI `10.1007/BF01205659`; Newman 1975, *Z. Wahrsch. Verw. Gebiete* **33**, 75--93, DOI `10.1007/BF00538350`) and the CMP 2016/2018 publisher PDFs of Duminil-Copin and Tassion (including Correction DOI `10.1007/s00220-018-3118-8`) were not opened directly; Aizenman (1982) and Newman (1975) are re-proved in full in Lemma 3 of `proof.md`.

## Reproduction

From a clean directory containing `verify.py` (Python 3.10+, no third-party packages, under 300 MB RAM):

```bash
python3 -I -B -OO verify.py > out.txt
diff -u check_output.txt out.txt
```

Expected exit code `0`, empty stderr, and final line `ALL CHECKS PASSED`.
