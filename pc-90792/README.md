# The renormalised tunnelling frequency of the Ohmic spin–boson model: the exponent α/(1−α)

## Result

For the Ohmic spin–boson Hamiltonian H(h) = (Δ/2)(1 − σ_x) + dΓ(u) + σ_z Φ(√(α/2)) − h σ_z with exponential cutoff ω_c, and for every fixed α ∈ (0, 1), the zero-field susceptibility is finite for small Δ/ω_c, and

  lim ln(Δ·χ̄₀)/ln(ω_c/Δ) = lim ln(Δ·χ̲₀)/ln(ω_c/Δ) = α/(1 − α)  as Δ/ω_c → 0⁺.

So χ₀ = Δ_r⁻¹ (ω_c/Δ)^{o(1)} with Δ_r = Δ(Δ/ω_c)^{α/(1−α)}. This is the Task (Milestone 3, with Milestones 1 and 2 as special cases). The proof covers every coupling measure μ with ∫u⁻¹μ(du) < ∞ and t²∫e^{−ut}μ(du) → 1, which is Milestone 4(b). The prefactor (Milestone 4(a)) is not treated.

## Method

The susceptibility is that of a continuum Ising path in imaginary time with interaction K(t) ~ 1/t² (telegraph path with flip rate Δ/2).

*Lower bound.* A block recursion for θ(L), the largest probability that two spins in a time interval of length L differ: θ(BL) ≤ C·B^{1−α}·θ(L) with a constant C that does not depend on the number B of blocks, as long as θ(L) is small. A kink in the m-th block costs a factor min(m, B+1−m)^{−α} through the interaction of the blocks on its two sides; tight kink–antikink pairs do not matter because only the end spins of the blocks and the fraction of minority spins enter. Iteration and B → ∞ give order up to the scale Δ^{−1/(1−α)+o(1)}, and Griffiths' inequalities turn this into a lower bound for χ₀.

*Upper bound.* The random-cluster representation is dominated by independent one-dimensional long-range percolation with bond density αK and cut rate Δ/2. For α < 1 a second-moment computation shows that on every scale beyond T_* = Δ^{−1/(1−α)+o(1)} the origin lies, with probability bounded below, in an interval that no bond leaves. Independence over scales makes long connections unlikely, and a finite-volume inequality bounds the mean cluster size by 4·T_*^{1+η}.

## Files

- `PROOF.md` — the complete proof.
- `simulate.py`, `simulate_output.txt` — an illustration, not part of the proof: a cluster simulation of the path measure that compares the slope of ln χ₀ against ln(1/Δ) with 1/(1 − α).
- `log.md` — dated work log (UTC).
- `README.md` — this file.

## Sources

1. D. Bhattacharya, *Universal critical jump for inverse-square Ising ferromagnets*, arXiv:2610.36131v1 (2026), Supplemental Material Sections S6.1 and S6.4.
2. Physics Commons problem proposal, https://github.com/OpenRSI-Foundation/physics-commons/issues/5815, and the sources quoted there.
