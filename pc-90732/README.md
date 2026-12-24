# Kramers turnover: the Mel'nikov–Meshkov escape-time formula as a theorem

## Result

For the underdamped Langevin equation dq = p dt, dp = (−U′(q) − γp) dt + √(2γε) dB with a well at q_m, a barrier at q_b and the hypotheses of the problem, and for γ = γ(ε) with γ·I(E_b)/ε → δ ∈ (0, ∞):

1. **The Task (Milestone 2).** lim e^{−ΔU/ε} E_{(q_m,0)}[τ_η] = 2π/(ω₀ A(δ)) as ε ↓ 0, where A(δ) is the Mel'nikov–Meshkov depopulation factor. The mean is finite for small ε.
2. **Symmetric double well (Milestone 3).** lim e^{−ΔU/ε} E_{(−q_m,0)}[τ_r] = (2π/ω₀)·A(2δ)/A(δ)².

Milestone 1 (γ/ε → 0) is a different joint limit and is not covered.

## Method

An exact renewal identity for the stationary process writes the mean exit time as (Gibbs mass of the well)/(rate of transitions). The rate is the flux through a layer of width √ε at the barrier top, in which the past of the path enters through a hitting probability (time reversal). In the coordinates φ_± = p ± m(q), with m² = 2(E_b − U), the energy is E_b + φ₊φ₋/2 and the equations are linear in φ_± up to friction and noise. Near the barrier the energy, in units of ε, makes one step N(−δ, 2δ) per loop, so the rate is (ω₀/2π) e^{−ΔU/ε} ∫₀^∞ e^{−x} P(x + S_n < 0 for all n ≥ 1) dx in the limit. This integral equals P(S_n < 0 for all n ≥ 1)², and the Wiener–Hopf factorisation with the Poisson formula on the line Re s = 1/2 identifies the square with A(δ). For the double well the same scheme leads to a second Wiener–Hopf problem with the solution A(δ)²/A(2δ). The starting point (q_m, 0) is handled by a coupling of cost exp(−Cε^{−9/10}), which is much larger than e^{−ΔU/ε}.

## Files

- `PROOF.md` — the complete proof.
- `simulate.cpp`, `simulate_output.txt` — an illustration, not part of the proof: mean exit times for U = q²/2 − q³/3 at ε = 0.03, 0.024, 0.02.
- `log.md` — dated work log (UTC).
- `README.md` — this file.

## Sources

1. Physics Commons problem proposal, https://github.com/OpenRSI-Foundation/physics-commons/issues/5716, and the sources quoted there. No external theorem beyond textbook facts (Itô's formula, Girsanov's theorem, the support theorem for diffusions, the Dambis–Dubins–Schwarz theorem, Liouville's theorem) is used.
