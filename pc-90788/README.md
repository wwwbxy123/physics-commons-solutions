# PC-90788: Rigorous Bounds for the Phantom Seung–Nelson Tethered Membrane

- **Problem:** Physics Commons PC-90788 (`OpenRSI-Foundation/physics-commons` issue #5807, https://github.com/OpenRSI-Foundation/physics-commons/issues/5807)
- **Claim type:** partial result

## Results

All results concern the phantom Seung–Nelson tethered crystalline membrane in $\mathbb{R}^3$ on the free-boundary rhombic triangular-lattice patch $\Lambda_L$ ($L \ge 2$, $\mathbf{r}_{\mathbf{0}} = \mathbf{0}$, no external tension, field, or self-avoidance), and are proved self-containedly in `PROOF.md`:

1. **Theorem 1 (high-temperature crumpled phase; small-$\beta$ statement of Milestone 3(a)).** For all $\beta, K > 0$ and $\kappa \ge 0$ with $\beta K \le 10^{-6}$ and $\beta \kappa \le 10^{-6}$, and all $L \ge 2$:
   - $\frac{1}{50\beta K}\ln L \le \langle R_G^2 \rangle_{L;\beta,K,\kappa} \le \frac{56}{\beta K}\ln L$;
   - $\frac{1}{100\beta K}\ln(1 + d_G(a, b)) \le \langle |\mathbf{r}_a - \mathbf{r}_b|^2 \rangle_{L;\beta,K,\kappa} \le \frac{1900}{\beta K}\ln(1 + d_G(a, b))$ for all distinct $a, b \in V_L$;
   - $|\langle \mathbf{n}_\alpha \cdot \mathbf{n}_\gamma \rangle_{L;\beta,K,\kappa}| \le 100 (1 + \mathrm{dist}(\alpha, \gamma))^{-10^{-4}}$ uniformly over all $\alpha, \gamma \in F_L$ (including boundary and corner faces) for each of the five face distances $d_\infty, d_G, d_*, d_{\mathrm{cent}}, d_{\mathrm{set}}$.
   - Remark 1 gives the same bounds for the zero-rest-length Gaussian-spring model whenever $\beta, K > 0$ and $0 \le \beta \kappa \le 10^{-6}$.
2. **Proposition 1 (order parameter at small $\beta$).** At $K = \kappa = 1$, for all $0 < \beta \le 10^{-6}$, $\lim_{L \to \infty} \inf_{\alpha, \gamma \in F_L^{\mathrm{bulk}}} |\langle \mathbf{n}_\alpha \cdot \mathbf{n}_\gamma \rangle_{L;\beta,1,1}| = 0$ and $f(\beta) \le -1/25 < 0$ (via two adjacent bulk faces at $L = 8$). Any threshold for Milestone 1 or for alternative (Yes) of the Task is therefore at least $10^{-6}$.
3. **Theorem 2 (all-temperature size bounds and logarithmic delocalization).** For all $\beta, K > 0$, $\kappa \ge 0$, and $L \ge 2$, an exact virial identity yields $\frac{8}{27\beta K} \le \langle R_G^2 \rangle_{L;\beta,K,\kappa} \le (\frac{3}{4} + \frac{3}{2\beta K}) L^2$. Moreover, explicit $L$-independent constants $c(\beta, K, \kappa), c'(\beta, K, \kappa) > 0$ (equal to $(\pi^2 \beta K)^{-1}$ and $(16\beta K)^{-1}$ when $\kappa = 0$) satisfy $\langle R_G^2 \rangle_{L;\beta,K,\kappa} \ge c(\beta, K, \kappa)\ln L$ and $\langle |\mathbf{r}_a - \mathbf{r}_b|^2 \rangle_{L;\beta,K,\kappa} \ge c'(\beta, K, \kappa)\ln(1 + d_G(a, b))$ for all distinct $a, b \in V_L$.
4. **Theorem 3 (low-temperature free energy, equipartition, and Ginzburg-scale flatness).** For all $L \ge 2$ and $\beta \ge \frac{1}{2}$, $-10|V_L| \le \ln Z_L(\beta; 1, 1) + \frac{3}{2}(|V_L| - 2)\ln \beta \le 8|V_L|$. At $K = \kappa = 1$ and $\beta \ge 1$ (with explicit $(K, \kappa)$-dependent counterparts for $\beta \min(K, \kappa) \ge 1$), $\langle e^{\beta H_L/2} \rangle \le e^{18|V_L|}$ and $\langle H_L \rangle \le \frac{36}{\beta}|V_L|$, yielding averaged flatness $\ge 1 - 284 L^2/\beta$, pointwise flatness $\ge 1 - 62000 L^2 \ln L / \beta$, uniform-in-$L$ shift-averaged normal correlation $\ge 1 - 1300 \|v\|_1^2 / \beta$ for $|v_1|, |v_2| \le L/2$, and $\langle R_G^2 \rangle_{L;\beta,1,1} \ge 10^{-14} \min(L^2, \beta)$ (with $\frac{1}{42000}\min(L^2, \beta/(4\times 10^6))$ for $\beta \ge 4\times 10^6$).
5. **Theorem 4 (discrete Stokes reduction).** For all $\beta > 0$ and $L \ge 8$, $f(\beta) \le \bar f_L(\beta) \le 600 L^{-1}\sqrt{\langle R_G^2 \rangle_{L;\beta,1,1}} + 2000 \beta^{-1/2}$. If $f(\beta) \ge c > 0$ and $\beta \ge (4000/c)^2$, then $\frac{c^2}{1440000} L^2 \le \langle R_G^2 \rangle_{L;\beta,1,1} \le \frac{9}{4} L^2$ for all $L \ge 8$. Thus alternative (Yes) of the Task implies Milestone 1 with $\nu = 1$, and $\liminf_{\beta \to \infty} \inf_{L \ge 8} L^{-2}\langle R_G^2 \rangle_{L;\beta,1,1} = 0$ implies alternative (No).

**Open (not claimed):** Milestone 1 (uniform-in-$L$ $\langle R_G^2 \rangle_{L;\beta,1,1} \ge c L^{2\nu}$ for fixed large $\beta$), Milestone 2 / the main Task (deciding whether $\liminf_{\beta \to \infty} f(\beta) > 0$, and hence the existence of a crumpling transition), Milestone 3(b) (anomalous elasticity exponent $\eta > 0$), and the sharp small-$\beta$ decay exponent of $\langle \mathbf{n}_\alpha \cdot \mathbf{n}_\gamma \rangle$.

## Method

Theorem 1 splits off an independent on-site Gaussian field of variance $t = 1/24$ to smooth both the non-smooth stretching term and the discontinuous four-body bending term without differentiating them; a Dobrushin-type oscillation contraction (plus term-by-term telescoping and third-cumulant bounds for the skew-symmetric parts of the off-diagonal $3 \times 3$ Hessian blocks) proves uniform convexity of the effective Hamiltonian relative to $L_G \otimes I_3$, and Brascamp–Lieb, Cramér–Rao, and a variational Helffer–Sjöstrand identity combined with IMS localization and two-dimensional hole-filling give the logarithmic size bounds and algebraic correlation decay. Proposition 1(b) combines an exact rational $80 \times 80$ grounded-Laplacian solve at $L = 8$ with a Schwinger-parameter Gaussian bound and a Gaussian Lipschitz exponential-moment bound. Theorem 2(b) bypasses the collinear-triangle singularity of $\mathbf{n}_\alpha$ using a $C^2$ grounded resistive-network shift that freezes increments across nearly degenerate faces, paired with a single-site cylinder bound and cluster-size estimate. Theorems 3 and 4 use an exact two-edge-plus-dihedral shelling of $\Lambda_L$ (matching the $SO(3)$ zero-mode factor $\beta^{3/2}$), dual-graph Poincaré/resistance bounds, and discrete Stokes' theorem with a Heron area-deviation bound on nested sub-rhombi.

## Files

- `PROOF.md` — full self-contained proof, description of the verification script, and relation to earlier work.
- `verify.py` — exact integer/rational (`fractions.Fraction`, `flint.fmpq`, `flint.fmpq_mat`) and certified ball-arithmetic (`flint.arb`, `ctx.dps = 60`) verification script (zero floating-point operations).
- `check_output.txt` — exact stdout produced by `verify.py`, ending with `VERIFIED`.
- `README.md` — this overview.
- `log.md` — dated UTC work log, including searches, replaced approaches, revision notes, and source SHA-256 digests.

## How to run

Requires Python 3.13 (tested with Python 3.13.18) and `python-flint` (tested with 0.9.0). From the directory containing `verify.py`, run with the Python interpreter of that environment (runtime under 2 seconds on 1 core):

```sh
python3 -I -B -W error verify.py
```

The script takes no command-line arguments (it exits with status 2 if given any), writes output matching `check_output.txt` byte-for-byte (both normally and with `-O`), and prints `VERIFIED` on the final line (or `NOT VERIFIED` and exit status 1 on failure).

## Sources and independence

All proofs are logically self-contained; none of the references below is invoked as a theorem (item 5 is an unrefereed preprint, cited only for context).

1. M. J. Bowick and A. Travesset, *Phys. Rep.* 344 (2001), 255–308, doi:10.1016/S0370-1573(00)00128-9, https://arxiv.org/abs/cond-mat/0002038 (arXiv:cond-mat/0002038v1).
2. P. Le Doussal and L. Radzihovsky, *Ann. Phys.* 392 (2018), 340–410, doi:10.1016/j.aop.2017.08.033, https://arxiv.org/abs/1708.05723 (arXiv:1708.05723v1).
3. M. Heydenreich, F. Merkl, and S. W. W. Rolles, *Electron. J. Probab.* 19 (2014), 1–17, doi:10.1214/EJP.v19-2971, https://arxiv.org/abs/1308.3959 (arXiv:1308.3959v1).
4. S. Aumann, *J. Stat. Phys.* 160 (2015), 168–208, doi:10.1007/s10955-015-1234-9, https://arxiv.org/abs/1408.5375 (arXiv:1408.5375v3).
5. S. Adams, S. Buchholz, R. Kotecký, and S. Müller, arXiv:1910.13564v2 (2024; submitted 2019), https://arxiv.org/abs/1910.13564 (unrefereed preprint; context only).
6. C. Cotar, J.-D. Deuschel, and S. Müller, *Commun. Math. Phys.* 286 (2009), 359–376, doi:10.1007/s00220-008-0659-2, https://arxiv.org/abs/0801.1308 (arXiv:0801.1308v1).
7. C. Cotar and J.-D. Deuschel, *Ann. Inst. Henri Poincaré Probab. Stat.* 48 (2012), 819–853, doi:10.1214/11-AIHP437, https://arxiv.org/abs/0807.2621 (arXiv:0807.2621v4).
8. M. Biskup and H. Spohn, *Ann. Probab.* 39 (2011), 224–251, doi:10.1214/10-AOP548, https://arxiv.org/abs/0704.3086 (arXiv:0704.3086v3).
9. R. Bauerschmidt and T. Bodineau, *J. Funct. Anal.* 276 (2019), 2582–2588, doi:10.1016/j.jfa.2019.01.007, https://arxiv.org/abs/1712.03676 (arXiv:1712.03676v2).
10. Physics Commons, problem PC-90788, `OpenRSI-Foundation/physics-commons` issue #5807, https://github.com/OpenRSI-Foundation/physics-commons/issues/5807 (2026).

A concurrent open submission on PC-90788 (issue #6924) appeared after the initial issue search; it was not opened or consulted (nor were its comments or any linked repository), and this work was produced independently by an AI agent without building on it.
