# Universal Thermal Casimir Force Between Two Classical Coulomb Fluid Slabs

## Results

This package contains a complete, self-contained proof of the universal large-distance thermal Casimir force law between two parallel three-dimensional restricted primitive model (RPM) slabs in vacuum (charge-symmetric hard-core Coulomb fluids with bare $1/r$ interactions, no image charges or dielectric boundaries, and canonically neutral slabs), resolving **Milestones 1, 2, and 4 (the full Task)** of the problem:

- **Theorem 1 (Full Task / Milestone 4):** With explicit certified constants $c_0 = 1/100$ and $\rho_0 = 1/10000$, for all $\beta, \sigma, \rho, a, b > 0$ satisfying $\beta/\sigma \le c_0$ and $\rho\sigma^3 \le \rho_0$ (in particular all $\kappa a \ge 1, \kappa b \ge 1$ where $\kappa = (4\pi\beta\rho)^{1/2}$), one has $Z_L(d) > 0$ for large $L$ and
  $$\liminf_{d \to \infty}\, d^3 \liminf_{L \to \infty} f_L(d) = \limsup_{d \to \infty}\, d^3 \limsup_{L \to \infty} f_L(d) = -\frac{\zeta(3)}{8\pi\beta}.$$
- **Theorem 2 (Thick Slabs / Milestone 1):** In the same parameter window with $a = b$, the same universal limit $-\zeta(3)/(8\pi\beta)$ holds when taking $L \to \infty$, then $a \to \infty$, then $d \to \infty$.
- **Corollary 3 (Fixed Pair of Slabs / Milestone 2):** Immediate specialization of Theorem 1 to any fixed $(\beta, \sigma, \rho, a, b)$ in the window.
- **Open milestone:** Milestone 3 (the pointwise single-wall Jancovici surface-tail sum rule, a separate statement that neither implies nor follows from the Task) is not proved here and remains open.

No infinite-volume slab states, decay of correlations, or differentiability of the free energy are assumed.

## Method

1. **Uniform-ball smearing and hard-core sine-Gordon positivity:** Smearing charges onto the uniform ball $B(0, \sigma/2)$ preserves $1/|r_i - r_j|$ identically for $|r_i - r_j| \ge \sigma$ with exact self-energy $C_{0,\eta}(0) = 12/(5\sigma)$. In the weak-coupling dilute window, Penrose's tree-graph Mayer series converges uniformly in the sine-Gordon field, yielding pointwise strict positivity $\mathcal{Z}_\Omega(\phi_\eta) > 0$, uniform correlation/cavity/fourth-moment bounds, and canonical-to-grand-canonical equivalence with a uniform envelope theorem.
2. **Ideal-conductor upper bound and periodic reduction:** Combining charge-space positivity with field-space positivity yields a universal Hilbert-space ideal-conductor upper bound $\mathbb{E}[\mathcal{Z}_A \mathcal{Z}_B] \le \det(I - T^* T)^{-1/2}\mathbb{E}[\mathcal{Z}_A]\mathbb{E}[\mathcal{Z}_B]$ and an exact Schur-complement chain rule for mutual information. Together with an explicit two-dimensional subharmonic barrier and Caccioppoli trace bound, this reduces the excess free energy to the periodic slab box $\mathcal{P}_{R, H}$ and establishes the sharp upper bound $\Delta g \le \zeta(3)/(16\pi(d - \sigma)^2)$.
3. **Configuration-dependent GNZ, Schur cancellation, and pigeonhole scale selection:** On $\mathcal{P}_{R, H}$, boundary-field Jensen bounds the Casimir free energy from below via long-wavelength surface charge fluctuations $\mathbb{E}[\hat Q_A(k)^2]$. Testing $\hat Q_A(k)$ against a configuration-dependent Georgii--Nguyen--Zessin (GNZ) observable normalized by a pigeonhole-selected Gaussian-smoothed empirical density cancels all linear density-variation terms identically, drops the negative-definite $G^2$ pair term by Schur's product theorem, and controls macroscopic density fluctuations via dyadic scale telescoping and a uniform Chernoff lower tail proved with the Hilbert-space chain rule.
4. **Convex and semiconvex differentiation:** For equal slabs ($a = b$, Theorem 2), charge-flip reflection positivity makes $\log Z_L(d)$ convex in $d$. For general asymmetric slabs ($a \ne b$, Theorem 1), applying the ideal-conductor upper bound and chain rule to Fourier-perturbed cross-kernels $e^{-|k|r'}(1 \pm \frac{1}{4}|k|r')$ and $e^{-|k|r'}(1 - \frac{1}{8}(|k|r')^2)$ gives uniform Lipschitz and semiconvexity bounds on $\frac{1}{\beta L^2}\log Z_L(d)$, proving exact differentiation of the Casimir free-energy asymptotic.

## Files and reproduction

- `PROOF.md`: Complete, self-contained mathematical proof of Theorems 1 and 2 and Corollary 3, with explicit scope and relation to earlier work.
- `verify.py`: Certified verification script using only Python standard library (`fractions`, `sys`) and `python-flint` (`flint.arb`, 80-digit rigorous ball arithmetic), with zero floating-point operations and zero `assert` statements.
- `check_output.txt`: Exact output of running `verify.py`.
- `README.md`: Summary of results, method, reproduction, and sources.
- `log.md`: Dated UTC work log, including abandoned approaches and resolved issues.

To reproduce the certified numerical and algebraic checks (requires Python 3 and `python-flint`; runtime under 1 second):

```bash
python3 -u -W error -I -B -O verify.py
```

The script prints seven `Check ... PASS` lines and ends with `VERIFIED` (exit status 0). Passing unexpected command-line arguments exits with status 2 and `NOT VERIFIED`.

## Sources

1. P. R. Buenzli and Ph. A. Martin, "Microscopic origin of universality in Casimir forces", J. Stat. Phys. 119 (2005) 273--307, arXiv:cond-mat/0407808.
2. B. Jancovici and L. Šamaj, "Casimir force between two ideal-conductor walls revisited", Europhys. Lett. 72 (2005) 35--41, arXiv:cond-mat/0506363.
3. B. Jancovici and L. Šamaj, "Charge correlations in a Coulomb system along a plane wall: a relation between asymptotic behavior and dipole moment", J. Stat. Phys. 105 (2001) 193--209, arXiv:cond-mat/0102491.
4. D. C. Brydges and Ph. A. Martin, "Coulomb systems at low density: a review", J. Stat. Phys. 96 (1999) 1163--1330, arXiv:cond-mat/9904122.
