# PC-13008: Inner-Horizon Metric Regularity on the Neutral-Scalar Extremal Threshold

- **Problem:** PC-13008 (ID `PC-013008`), *Sharp inner-horizon metric regularity on the neutral-scalar extremal threshold* (https://openrsi.foundation/openrsi-physics/#commons/p/PC-13008)
- **Claim:** `partial result`
- **Official checker:** None (`verification: expert`, no checking program for this problem)

## Result in brief

For the four-dimensional spherically symmetric Einstein–Maxwell–real massless neutral scalar field (EMSF) system on the extremal threshold $\mathfrak{M}_{\mathrm{stab}}^{+1,-1}$ of Angelopoulos–Kehle–Unger [1] (unrefereed defining preprint), `proof.md` proves four rigorous results and isolates one remaining open step:

1. **Theorem 1 (Unconditional nonlinear $C^{2,1/12}_{\mathrm{loc}}$ extendibility).** For every smooth seed data set on $\mathfrak{M}_{\mathrm{stab}}^{+1,-1}$ ([1, §5.1.1, Theorem 5.14], with $\varepsilon_0(M_0, \delta)$ as in §1.1) whose scalar field is compactly supported or rapidly decaying to all orders along $C_{\mathrm{out}}$, we prove $\partial_{\underline{v}}\psi|_{\mathcal{H}^+}(\underline{v}) = M^2 H_0[\phi]\,\underline{v}^{-2} + O(\underline{v}^{-9/4+\delta})$ and $|\partial_{\underline{v}}^2\psi|_{\mathcal{H}^+}(\underline{v})| = O(\underline{v}^{-3/2+3\delta/4})$ (supplying the pointwise $O(v^{-2})$ bound of [3, Theorem 5.2], left open in [2, Remark 3.8]). Across the ingoing Cauchy horizon $\mathcal{CH}^+$ near $i^+$, the metric and Maxwell field extend in $C^{2,1/12}_{\mathrm{loc}}$ and $\phi$ extends in $C^{1,1/12}_{\mathrm{loc}}$, upgrading the prior $C^{0,1/2}_{\mathrm{loc}} \cap W^{1,2}_{\mathrm{loc}}$ record and ruling out $C^2$ metric blowup. Across any bounded subsegment near $i^+$, there exists a one-parameter family of pairwise non-isometric (as extensions fixing the interior) spherically symmetric extensions in this class solving Einstein and Maxwell classically and $\Box_g\phi = 0$ weakly. When $H_0[\phi] \neq 0$, $\mathrm{Ric}_g(L, L)$ has a strictly positive finite limit on $\mathcal{CH}^+$ near $i^+$.
2. **Theorem 2 (GNC one-derivative lifting and coordinate-independent inextendibility).** Under the Gajic–Luk interior bounds, Gaussian null coordinates lift scalar regularity $C^{k,\alpha}_{\mathrm{loc}}$ (resp. $W^{m,p}_{\mathrm{loc}}$ with lower derivatives bounded) to metric regularity $C^{k+1,\alpha}_{\mathrm{loc}}$ (resp. $W^{m+1,p}_{\mathrm{loc}}$); the bare [3, Theorem 5.1] bounds already give $g \in C^1_{\mathrm{loc}} \cap W^{2,1}_{\mathrm{loc}}$. Conversely, when $L\phi|_{\mathcal{CH}^+} \neq 0$ and $L\phi(u, \cdot) \notin C^{k-1,1}((-\eta, 0))$, there is no $C^{k+1,1}_{\mathrm{loc}} = W^{k+2,\infty}_{\mathrm{loc}}$ (hence no $C^{k+2}_{\mathrm{loc}}$) Lorentzian extension across $\mathcal{CH}^+$ (without assuming spherical symmetry, field equations, or strong causality), and for $k = 3$ with $L^2\phi, L^3\phi$ continuous up to $\mathcal{CH}^+$, no $W^{6,1}_{\mathrm{loc}}$ extension either.
3. **Theorem 3 (Sharp linear ERN Cauchy-horizon regularity).** For every $M > 0$, $r_\circ > M$, $0 < r_{\mathrm{end}} < M$, and smooth spherically symmetric characteristic data for $\Box_{g_M}\phi = 0$ with $r\phi|_{C_{\mathrm{out}}}$ smooth in $\rho = M/(r - M)$ up to $\rho = 0$, in outgoing Eddington–Finkelstein coordinates $(u, r, \theta, \varphi)$,
   $$\phi(u, r) = \phi_{\mathrm{reg}}(u, r) - \big(24 H_0[\phi] - 36 I_0[\phi]\big) M^{-4} (r - M)^4 \log\!\left(\frac{M - r}{M}\right),$$
   with $\phi_{\mathrm{reg}} \in C^4$ up to $\mathcal{CH}^+ = \{r = M\}$. For compactly supported or rapidly decaying data along $C_{\mathrm{out}}$ ($I_0[\phi] = 0$) with $H_0[\phi] \neq 0$, the sharp regularity across $\mathcal{CH}^+$ is $\bigcap_{\alpha \in (0,1),\, 1 \le p < \infty} (C^{3,\alpha}_{\mathrm{loc}} \cap W^{4,p}_{\mathrm{loc}})$, with $\partial_r^4\phi = -576 M^{-4} H_0[\phi]\log((M - r)/M) + O(1)$ and no $C^{3,1}_{\mathrm{loc}}$, $W^{4,\infty}_{\mathrm{loc}}$, $C^4_{\mathrm{loc}}$, or $W^{5,1}_{\mathrm{loc}}$ extension across any point of $\mathcal{CH}^+$. When $24 H_0[\phi] - 36 I_0[\phi] = 0$, $\phi$ extends in $C^4_{\mathrm{loc}}$.
4. **Proposition 4 (Exact formal nonlinear scaling expansion through fourth order).** Explicit $O(H_0^2)$ metric profiles $(X_2, W_2, X_3, W_3)$ and $O(H_0^3)$ scalar profiles $(P_3^{\mathrm{NL}}, P_4^{\mathrm{NL}})$ solve the EMSF equations through $p^3$ (metric) and $p^4$ (scalar), match the exact static $O(H_0^2 t^{-4})$ exterior solution, and cancel all $\mathcal{CH}^+$ logarithmic terms through $k + m \le 3$ in the metric perturbation and $k + m \le 4$ in $\phi_{\mathrm{NL}}$ except $\beta_{4,1}^{\mathrm{NL}} w^4 \log(1/w)$.

**What remains open (Conjecture 1).** Theorems 2–3 and Proposition 4 predict the sharp generic nonlinear metric class $\bigcap_{\alpha \in (0,1),\, 1 \le p < \infty} (C^{4,\alpha}_{\mathrm{loc}} \cap W^{5,p}_{\mathrm{loc}}) \setminus (C^{4,1}_{\mathrm{loc}} \cup W^{6,1}_{\mathrm{loc}})$. The rigorous fourth-order nonlinear exterior and interior remainder estimate (including controlling $\beta_{4,1}^{\mathrm{NL}}$ and higher-order nonlinearities) is **not** proved here, leaving the unconditional nonlinear gap between $C^{2,1/12}_{\mathrm{loc}}$ and the conjectured $C^{4,\alpha}_{\mathrm{loc}} \cap W^{5,p}_{\mathrm{loc}} \setminus C^{4,1}_{\mathrm{loc}}$ threshold open.

## Method

- **Theorem 2:** Uniform tangential Grönwall bounds in double-null gauge, Gaussian null coordinate $\tilde{V}(u, v) = -\int_v^\infty \Omega^2(u, v')\,dv'$, differential-algebra closure of $\mathcal{A}_m$ and $\mathcal{A}_m^{\mathrm{lin}}$, Hestenes–Whitney reflection, and (for inextendibility) geodesic crossing in a convex normal ball with a parallel-transported frame, $\mathrm{Ric}(L, L) = 2(L\phi)^2$, and $W^{4,1}(\mathbb{R}^4)$ Sobolev bootstrapping of the Christoffel transformation law.
- **Theorem 1:** Characteristic Duhamel decomposition against the anchored ERN background using [1, Theorem 5.11] and [6, Propositions 8.6 and 8.12] to decay $T\psi$ on $u = v + v^{1/2}$, Hölder interpolation of $v^2\partial_v\phi|_{\mathcal{H}^+}$, interior Hölder propagation on top of [3, Theorem 5.1], and Theorem 2(a)(3) (plus [1, Proposition 3.3] for non-unique EMSF extensions).
- **Theorem 3:** Four-fold time inversion reducing arbitrary data to two explicit seeds $\Psi_H, \Psi_I$, their $T$-derivatives, and $T^4\tilde{\psi}$; horizontal-ray Volterra contraction in $S_{3\pi/4}$ for the 1D resolvent through $s^4$; Hankel inversion and real-$s \downarrow 0^+$ Laplace matching for the horizon jets; an exact $(q, w)$ interior ansatz $Q_1, \dots, Q_4^{\mathrm{reg}} + \Lambda w^4 \log(1/w)$ with $C^4$ Grönwall remainder control and propagation in $(u, w)$ to $u_{\mathrm{end}}$.
- **Proposition 4:** Exact matched formal scaling profiles in $(p, \zeta = qv + 1)$ and far-region Bondi-mass cancellation.

## Files

- `README.md` — this overview and reproduction instructions.
- `proof.md` — complete statements, proofs of Theorems 1–3 and Proposition 4, discussion of the open gap, and references.
- `verify.py` — standalone offline exact-arithmetic verifier (Python 3.10+ standard library `fractions.Fraction` only; zero floats, zero `assert`s; 648 checks).
- `check_output.txt` — verbatim stdout of `verify.py` (6 lines, byte-identical across `-W error -I -B` and `-I -B -O`).
- `log.md` — chronological work log (prior-art checks, exploratory dead ends, non-proof-critical numerical sanity checks, and verification runs).
- `issue_draft.md` — draft submission issue (with placeholders for submitter-supplied fields and unchecked consent boxes).

## Reproduction

Run in a clean directory containing `verify.py` (Python 3.10 or newer; no third-party packages or network access required):

```bash
python3 -W error -I -B verify.py > out.txt
python3 -I -B -O verify.py > out_opt.txt
cmp out.txt out_opt.txt
cmp out.txt check_output.txt
```

Expected final line: `ALL CHECKS PASSED (648 exact checks)` (runtime about 1 second on Python 3.13.18, exit code 0, empty stderr).

## Sources

Theorem 1 depends on the unrefereed defining preprint [1] together with published [3] and [6] ("unconditional" means no additional unproved decay hypothesis is assumed); Theorem 2 and Proposition 4 are self-contained, and Theorem 3 relies only on published [6].

- [1] Y. Angelopoulos, C. Kehle, R. Unger, unrefereed preprint, arXiv:2603.10378v1 (2026), https://arxiv.org/abs/2603.10378
- [2] Y. Angelopoulos, C. Kehle, R. Unger, *Forum Math. Pi* 14 (2026), e3, arXiv:2410.16234v2, https://arxiv.org/abs/2410.16234
- [3] D. Gajic, J. Luk, *Pure Appl. Anal.* 1 (2019), 263–326, arXiv:1709.09137v2, https://arxiv.org/abs/1709.09137
- [4] D. Gajic, *Comm. Math. Phys.* 353 (2017), 717–770, arXiv:1509.06568v1, https://arxiv.org/abs/1509.06568
- [5] D. Gajic, *Ann. Henri Poincaré* 18 (2017), 4005–4081, arXiv:1512.08953v1, https://arxiv.org/abs/1512.08953
- [6] Y. Angelopoulos, S. Aretakis, D. Gajic, *Adv. Math.* 375 (2020), 107363, arXiv:1807.03802v2, https://arxiv.org/abs/1807.03802
- [7] Y. Angelopoulos, S. Aretakis, D. Gajic, *J. Hyperbolic Differ. Equ.* 16 (2019), 1–34, arXiv:1712.09977v2, https://arxiv.org/abs/1712.09977
- [8] K. Murata, H. S. Reall, N. Tanahashi, *Class. Quantum Grav.* 30 (2013), 235007, arXiv:1307.6800v1, https://arxiv.org/abs/1307.6800
