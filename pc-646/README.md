# PC-646 (3D Ising block C1): Translation-symmetry breaking for all $\beta \ge 2183/5000 = 0.4366$

**Claim:** `partial result` for [Physics Commons PC-646](https://openrsi.foundation/openrsi-physics/#commons/p/PC-646), [3D Ising collection, block C1: Roughening transition](https://openrsi.foundation/openrsi-physics/ising-3d/C1/).

## Summary of result

For the zero-field, unit-coupling, nearest-neighbor ferromagnetic Ising model on $\mathbb{Z}^3$ (spins $\pm 1$, each unordered edge counted once) with Dobrushin boundary condition $\eta^{\mathrm{Dob}}_{(x_1, x_2, z)} = +1$ for $z \ge 0$ and $-1$ for $z < 0$ on $\Lambda_n = ([-n, n]^2 \times [-n, n - 1]) \cap \mathbb{Z}^3$, we prove (Theorem 1.1 and Corollary 1.2 of `proof.md`) that there exists a constant $c_0 > 0$, independent of $\beta$ and $n$, such that for **every** real $\beta \ge \beta_0 := 2183/5000 = 0.4366$ and every integer $n \ge 18$,
$$
\langle \sigma_{(0, 0, 0)} \rangle^{\mathrm{Dob}}_{\Lambda_n, \beta}
= -\langle \sigma_{(0, 0, -1)} \rangle^{\mathrm{Dob}}_{\Lambda_n, \beta}
\ge c_0.
$$
Consequently, for every $\beta \ge 2183/5000$, at least one subsequential weak limit of $(\mu^{\mathrm{Dob}}_{\Lambda_n, \beta})_{n \ge 1}$ exists, and every such limit is a non-translation-invariant DLR Gibbs state (breaking invariance under vertical shift $\theta_{(0, 0, 1)}$). If the roughening threshold $\beta_R \in (\beta_c(3), \beta_c(2)]$ in PC-646 exists, then $\beta_R \le 2183/5000 = 0.4366$.

Comparison with prior rigorous thresholds (certified 96-bit enclosures in `check_output.txt`):
- van Beijeren (1975): $\beta > \beta_c(2) = \frac{1}{2}\log(1 + \sqrt{2}) \in [0.440686793509, 0.440686793510]$.
- Accepted submission `#4695` (Huai-Ming Yu, 2026-12-22): $\beta \ge \beta_{4695} = \frac{1}{2}\log(3011/1250) \in [0.439564349092, 0.439564349093]$ (gain $\beta_c(2) - \beta_{4695} \in [0.001122444417, 0.001122444418]$).
- This work: $\beta \ge \beta_0 = 2183/5000 = 0.4366$ (gain $\beta_c(2) - \beta_0 \in [0.004086793509, 0.004086793510]$, lowering `#4695` by $\beta_{4695} - \beta_0 \in [0.002964349092, 0.002964349093]$, a ratio of $[3.640976, 3.640977]$ times `#4695`'s gain below $\beta_c(2)$).

For non-rigorous context only, relative to the numerical estimate $T_{\mathrm{int}}^c \approx 2.454$ ($\beta \approx 0.4075$, `arXiv:2601.07829v1`, p. 2), this covers approximately $12.3\%$ of the gap below $\beta_c(2)$ (vs. approximately $3.4\%$ for `#4695`).

## Method and external inputs

The proof partitions $[\beta_0, \beta_1] = [2183/5000, 551/1250] = [0.4366, 0.4408]$ into 7 contiguous closed rational subintervals $I_0, \dots, I_6$ (with $[\beta_1, \infty)$ handled directly by the single-layer reduction since $\beta_1 > \beta_c(2)$):
1. **Three-layer slab reduction and hyperedge extraction:** FKG and van Beijeren's odd-slab monotonicity reduce $\Lambda_n$ to $B_n \times \{-1, 0, 1\}$, whose midplane marginal carries the even supermodular potential $F_{1, n, \beta}(s) = g_{B_n, \beta}(\beta(1 + s)) + g_{B_n, \beta}(\beta(1 - s))$ with nonnegative fields. On each $I_m = [\beta_a, \beta_b]$, GHS localization to finite boxes, a four-point difference-of-convex (DC) bound in $\beta$, a conflict-aware upper bound, and symmetry-reduced branch-and-bound trees certify supermodularity of $F_{1, n, \beta} - G_{m, n}$ for a nonnegative translation- and $D_4$-invariant combination of monochromaticity indicators $\phi_Q$ (within $4 \times 4$ bounding boxes). A new decimated hyperedge even-supermodular comparison (Proposition 4.3, via hypergraph Edwards–Sokal expansion, agreement-set FKG, GKS-II, and one-sided Holley heat-bath coupling) replaces $F_{1, n, \beta}$ by $G_{m, n}$.
2. **Walsh pruning and four-cone collar:** GKS-II lowers $\beta$ to $\beta_a$, prunes $G_{m, n}$ onto a tiling of $\Omega_K \subseteq [-(n - 9), n - 9]^2$ ($K = \lfloor (n - 12)/6 \rfloor$) by radius-3 $\ell_1$-diamonds $D_c$ (halving shared boundary-segment monomials), and retains pairwise vertex-disjoint outward axis-parallel rays of length at most $18$ in four cones, inducing boundary fields $h_{\mathrm{ray}}(v) \ge (\tanh \beta_a)^{18}$ on $\partial_{\mathrm{in}} \Omega_K \subseteq B'$.
3. **Diamond decimation to periodic $\mathbb{Z}^2$:** On $I_0, \dots, I_5$, summing out the 13 interior spins of $D_0$ and certifying $\Delta_i \Delta_j(\log W_G - \log W_0) > 0$ on all $67{,}584$ triples ($4{,}338$ unique $D_4 \times \mathbb{Z}_2$ 4-tuples of $298$ orbit representatives) lets Proposition 4.3 replace $W_G$ by a plain nearest-neighbor Ising model on $\mathbb{Z}^2$ with 6 positive $D_4$-orbit couplings $K^{(m)}$ and period lattice $\Lambda = \mathbb{Z}(3, 3) + \mathbb{Z}(3, -3)$. On the pure-nearest-neighbor interval $I_6$, $K^{(6)}_i \le \beta_a + c_{\mathrm{NN}}/2$ is verified directly by GKS-II.
4. **Twisted-boundary-condition CDC criterion and collar scaling:** On the 18-vertex, 36-edge torus $\mathbb{Z}^2 / \Lambda$, certifying $Z^{(0,0)} > Z^{(0,1)} + Z^{(1,0)} + Z^{(1,1)}$ (four 32-term sums over $W_0$) implies $\mu^+_{\mathbb{Z}^2, \mathbf{K}^{(m)}}(\tau_{(0,0)}) > 0$ via Cimasoni–Duminil-Copin (2013, Theorem 1.1). FKG and GHS concavity scale $h_{\mathrm{ray}}$ against the full $+$-boundary field ($\alpha_m \ge 0.000000083852$), and antisymmetry plus sequential compactness yield Corollary 1.2.

**Sole external statistical-mechanics premise:** Cimasoni and Duminil-Copin (2013), *Electron. J. Probab.* 18, no. 44, 1–18, DOI `10.1214/EJP.v18-2352`, `arXiv:1209.0951v1`, Theorem 1.1 (Eq. (2)). Holley, FKG, GKS-I/II, GHS, and van Beijeren's odd-slab monotonicity are all proved in full in `proof.md`. No unrefereed preprint, Monte Carlo estimate, effective height model, or floating-point arithmetic is used in the proof.

## Files

- `README.md` — this overview and reproduction instructions.
- `proof.md` — complete, self-contained proof (including per-result prior-art comparison table in Section 1.4 and grouped references).
- `verify.py` — standalone zero-float verifier using only the Python 3.10+ standard library (exact `int` and `fractions.Fraction`, directed-rounding 96-bit and 64-bit dyadic intervals; zero float literals, zero `float()` calls, zero `/` operators, zero `assert` statements; includes 7 consistency checks, uniform-$\beta_1$ CDC check, and 8 negative controls).
- `certificate.json` — compact integer-only offline certificate (919,957 bytes, SHA-256 `841689f1249b1fe20abe8b867debc5fe8f93e8a30cd5d78ac0b6756bba5ebce1`, 7 subintervals, 145,535 branch-and-bound leaves, 244,697 unique canonical masks).
- `check_output.txt` — exact stdout captured from a clean-directory single-threaded `env -i` run of `python3 -I verify.py`.
- `log.md` — sanitized UTC-timestamped work log (prior-art searches, failed/abandoned routes, certificate generation, and verification).
- `issue_draft.md` — submission issue draft for `OpenRSI-Foundation/physics-commons` (with identity/materials/tools/trajectory placeholders left unfilled and consent boxes unchecked).

## Reproduction

Requires Python 3.10 or later (uses `int.bit_count()`) and **no** third-party packages or network access. From this directory:

```sh
env -i PATH=/usr/bin:/bin OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 python3 -I verify.py
```

The output should match `check_output.txt` byte-for-byte, and `verify.py` also passes identically under `-I -B -O` and `-I -B -OO` (since all checks use `require()` raising `RuntimeError`, never `assert`). Expected single-core runtime on Python 3.13 is approximately 7.5 minutes of CPU time (448.68 s user + 8.41 s sys, ~467 MiB peak RSS; 679–793 s wall time under shared load).

## Limitations and Lean-package note

- **No Lean formalization:** PC-646 lists `verification: lean` (a gated Hugging Face task package). That gated package was **not** accessed, and no Lean verdict is claimed; the result is presented as a written proof plus an exact-arithmetic Python certificate verifier (as in accepted submission `#4695`).
- **Open parts remaining:** Existence of a sharp threshold $\beta_R$, the rough-phase inequality $\beta_R > \beta_c(3)$ (translation invariance of all Gibbs states on a nonempty interval above $\beta_c(3)$), monotonicity of $\langle \sigma_{(0,0,0)} \rangle^{\mathrm{Dob}}_{\Lambda_n, \beta}$ in $\beta$, uniqueness of the Dobrushin limit, and extremal-state classification remain open.
- **Non-explicit $c_0$:** Because $\mu^+_{\mathbb{Z}^2, \mathbf{K}^{(m)}}(\tau_{(0,0)}) > 0$ is obtained qualitatively from Cimasoni–Duminil-Copin Theorem 1.1, $c_0 > 0$ is uniform in $\beta \ge \beta_0$ and $n \ge 18$ but is not given an explicit numerical value (for $\beta \ge \beta_{4695}$, `#4695` retains the stronger explicit bound $> 1/4$ on each side).
- **Three-layer slab barrier:** Reducing to $B_n \times \{-1, 0, 1\}$ restricts the method to inverse temperatures at or above the three-layer odd-slab transition (exploratory estimate $\approx 0.4335$, not used in the proof); thicker odd slabs introduce mixed-sign fields on $z = 1$, preventing direct GHS localization.

## Primary sources opened

- D. Cimasoni and H. Duminil-Copin (2013), `https://arxiv.org/abs/1209.0951` (`v1`, DOI `10.1214/EJP.v18-2352`).
- H. van Beijeren (1975), `https://doi.org/10.1007/BF01614092`.
- H.-M. Yu (2026), Physics Commons `#4695`, `https://github.com/hmyuuu/OP/tree/8bdff4f10e22a063d820ef467ec957f3a7aea78a/problems/PC-646`.
- Context only (not premises): J. Ding, J. Song, R. Sun (`https://arxiv.org/abs/2107.09243`, `v3`, Remark 1.4); M. Aizenman (`https://arxiv.org/abs/2509.02850`, `v3`, Appendix F); J. Jiang, S. Lang (`https://arxiv.org/abs/2611.27805`, `v1`, unrefereed); A. Ueda, L. Burgelman, L. Tagliacozzo, L. Vanderstraeten (`https://arxiv.org/abs/2601.07829`, `v1`, unrefereed). See `proof.md` for the full bibliography, including classic papers whose metadata was verified via Crossref and whose inequalities are re-proved in full.
