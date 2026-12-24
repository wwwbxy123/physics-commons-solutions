# PC-90738 (partial result): Positive twist stiffness, bounded susceptibility, and a one-sided $T^4$ free-energy bound

This package gives a self-contained rigorous **partial result** for [Physics Commons issue #5735 (PC-90738)](https://github.com/OpenRSI-Foundation/physics-commons/issues/5735), on the three-dimensional nearest-neighbour quantum Heisenberg antiferromagnet on $\Lambda_L = (\mathbb{Z}/L\mathbb{Z})^3$ ($L \ge 4$ even, $N = L^3$, $J = \hbar = k_B = 1$).

## Results

For **every** spin $S \in \{\frac12, 1, \frac32, 2, \dots\}$ (covering both the Task range $S \ge 1$ and $S = \frac12$ from Milestone 5(a)), writing $\rho_L(S) = \frac{3}{2N}\partial_\theta^2 E_L(\theta, 0)|_{\theta=0}$ (derivative at fixed $L$), $X_S(h) = 2(e_0(S, 0) - e_0(S, h))/h^2$ ($L \to \infty$ at fixed $h > 0$), $|e_0| = -e_0(S, 0)$, and $\widetilde R_S = \frac{|e_0|}{3} - J_+\sqrt{|e_0|/2}$ with $J_+ = \int_{0 < \gamma(k) < 1} \gamma(k)\sqrt{(1+\gamma(k))/(1-\gamma(k))}\,dk/(2\pi)^3 < \frac{19}{50}$:

- **Theorem 1** (limits along even $L \to \infty$):
  $$
  0 < S\Bigl(S - \frac{7}{15}\Bigr) < \widetilde R_S \le \liminf_{L\to\infty} \rho_L(S) \le \limsup_{L\to\infty} \rho_L(S) \le \frac{|e_0|}{3} \le S^2 + \frac{S}{6},
  $$
  $$
  0 < \frac{S - 7/15}{12(S+1)} < \frac{\widetilde R_S}{12 S(S+1)} \le \liminf_{h\downarrow 0} X_S(h) \le \limsup_{h\downarrow 0} X_S(h) \le \frac{1}{12}.
  $$
  Both lower and upper limits reproduce the classical large-$S$ leading values ($S^2 + O(S)$ and $\frac{1}{12} + O(1/S)$). At $S = 1/2$ the explicit lower bounds are $1/60$ and $1/540$; at $S = 1$ they are $8/15$ and $1/45$. (The upper bound $\limsup \rho_L \le |e_0|/3$ is already noted in #5735.)
- **Theorem 2**: For every $\beta > 0$ with $\beta S \ge 1$,
  $$
  f(S, \beta) - e_0(S, 0) \le -\frac{10^{-36}}{\beta^4 S^3}.
  $$
  (The constant $10^{-36}$ is unoptimized.)

**What is not proved.** No complete milestone or full resolution of the Task is claimed. Existence of the limits $\rho_s(S)$ and $\chi_\perp(S)$, a matching lower bound $f(S, \beta) - e_0(S, 0) \ge -A_2 \beta^{-4}$, and the exact asymptotic coefficient $-\pi^2/(45 c(S)^3)$ (including the large-$S$ constant of Milestone 2) remain open.

## Method

Reflection positivity with $4 \times 4$ orthogonal Trotter link matrices gives quantum Gaussian domination simultaneously with orthogonal link rotations $R_e \in O(3)$ and real link shifts $v_e \in \mathbb{R}^3$. At fixed $L$, the Marshall ground-state transform yields a phase-only trial vector $\psi(\theta)$ whose energy excess above $E_0$ is at most $\frac12 \theta^2 E_0''$ for all real $\theta$ while preserving $\langle H_z \rangle = E_0/3$. At $\theta = N^{-3/4}$, smoothing to $e^{-H}\psi(\theta)/\|e^{-H}\psi(\theta)\|$ and combining a state-dependent infrared inequality, a $\gamma$-symmetric double-commutator identity, and the transverse-energy sum rule preserves macroscopic transverse staggered order for all $S \ge 1/2$; two-component Gaussian localization then converts the twisted zero-mode Gaussian domination bound into a lower bound on $E_0''/N$. The susceptibility bounds follow from the checkerboard mode and from staggered canting of $n_1^p(I + n_1/\sqrt{r_L})\Omega$. The free-energy upper bound applies independent random binary rotations of angle $(\sqrt{S}\ell)^{-1}$ on disjoint cubes of side $\ell \asymp \beta S$ and bounds the mixture's von Neumann entropy via commuting local quadratic measurements and a self-contained projective Holevo bound.

## Files and reproduction

- `PROOF.md`: complete self-contained proof (taking only the existence of $e_0(S, h)$ and $f(S, \beta)$ as given in #5735), plus relation to earlier work and references.
- `verify.py`: exact integer/rational verification script (Python standard library only, zero floating-point arithmetic, zero `assert` statements). Part A certifies the 100-term exact rational sum $S_{100} + 7/1188 < 19/50$ (giving $J_+ < 19/50$), its supporting polynomial identities, and every explicit rational inequality in Theorems 1 and 2. Part B runs supplementary exact $\mathbb{Q}$ / $\mathbb{Q}[i]$ consistency checks of the algebraic identities on small finite systems (not premises of the proof).
- `check_output.txt`: exact stdout of `verify.py` under the command below.
- `log.md`: dated UTC work log, including abandoned/superseded routes.

Run with Python 3.10 or later (tested on Python 3.13.18; takes under 1 second):

```bash
python3 -W error -I -B -O verify.py
```

The script exits with status 0, empty stderr, and final line `VERIFIED`. Running without `-O` produces byte-identical output.

## Sources

1. Physics Commons, PC-90738, [issue #5735](https://github.com/OpenRSI-Foundation/physics-commons/issues/5735).
2. C. P. Hofmann, *Antiferromagnets at Low Temperatures*, AIP Conf. Proc. 1361, 257–261 (2011), [arXiv:1101.2919v1](https://arxiv.org/abs/1101.2919v1), p. 4, Eq. (6).
3. A. W. Sandvik, *Computational Studies of Quantum Spin Systems*, AIP Conf. Proc. 1297, 135–338 (2010), [arXiv:1101.3281v1](https://arxiv.org/abs/1101.3281v1), Section 3.5.1 (Eq. (83)) and p. 159.
4. M. Correggi, A. Giuliani, and R. Seiringer, *Validity of the spin-wave approximation for the free energy of the Heisenberg ferromagnet*, Commun. Math. Phys. 339, 279–307 (2015), [arXiv:1312.7873v2](https://arxiv.org/abs/1312.7873v2), Section 2, Theorem 2.1.
