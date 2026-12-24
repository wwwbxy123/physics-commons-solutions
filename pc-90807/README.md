# Fisher's magnetization exponent of the random transverse-field Ising chain

## Result

For the random transverse-field Ising chain of the problem (independent couplings with law μ and fields with law ν, both supported in a compact subset of (0, ∞) and not both constant, + boundary spins) the disorder-averaged spontaneous magnetization satisfies

lim ln m₋(λ) / ln(λ_c − λ) = lim ln m₊(λ) / ln(λ_c − λ) = (3 − √5)/2 = 0.381966…  as λ ↑ λ_c = exp(E ln J − E ln h),

for every admissible pair (μ, ν). This is the Task (Milestone 4). It contains Milestones 1–3: m₊(λ_c) = 0, the power-law bound m₊(λ) ≤ C(λ_c − λ)^a for every a < (3 − √5)/2, and the lower bound with every b > (3 − √5)/2, in particular with b < 1.

Milestone 5 (critical correlations, the exponent ν = 2, columnar disorder) is not treated.

## Method

The magnetization of the finite chain is det(1 − AᵀA)^{1/2} with a block A of the polar factor of a bidiagonal matrix. The entries of A are integrals over transition probabilities of a one-dimensional random walk in the potential V with the increments ln(J_{i−1}/h_i). This gives two-sided bounds in terms of the landscape V with polynomial errors: if the ascending stretch of V around 0 is annihilated with a margin g when small fluctuations are removed scale by scale, the magnetization at 0 is at most C n e^{−g} (Griffiths and GHS inequalities and an explicit test vector); if 0 stays in an ascending stretch with margins at all scales, the magnetization is bounded below by a constant (Hilbert–Schmidt bounds for each scale).

For Brownian motion the height H of the ascending stretch around 0 at the scale Γ is a Markov process that jumps at the rate 2/Γ by an exponential variable with mean Γ; 0 leaves the stretch when H = Γ. The function (1 − Γ∂_H)² H^β is a martingale for every β, and it vanishes at H = Γ exactly if β² − 3β + 1 = 0. This is the origin of the golden mean. The random walk is compared with Brownian motion by the coupling of Komlós, Major and Tusnády.

## Files

- `PROOF.md` — the complete proof.
- `log.md` — dated work log (UTC).
- `README.md` — this file.

## Sources

1. Physics Commons problem proposal, https://github.com/OpenRSI-Foundation/physics-commons/issues/5893, and the sources quoted there.
2. G. B. Mbeng, A. Russomanno and G. E. Santoro, *The quantum Ising chain for beginners*, arXiv:2009.09208, Section 8: ground state correlations of the (disordered) chain as determinants.
3. J. Neveu and J. W. Pitman, Séminaire de Probabilités XXIII, Lecture Notes in Math. 1372, 239–247 (1989): h-extrema of Brownian motion.
4. S. Chatterjee, *A new approach to strong embeddings*, arXiv:0711.0501, Theorem 1.1: statement of the theorem of Komlós, Major and Tusnády.
5. D. Cheliotis, *Diffusion in random environment and the renewal theorem*, arXiv:math/0310306: persistence for Sinai's walk (for comparison only, not used).

Sources 2–5 were opened. The original papers of Lieb, Schultz and Mattis and of Komlós, Major and Tusnády were not opened. Apart from these sources the proof uses the Griffiths and GHS inequalities and textbook facts.
