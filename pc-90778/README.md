# The classical kagome Heisenberg antiferromagnet: free energy with the exponent 11/12

## Result

**Partial result: Milestone 1, and the Task for logarithmic averages.** For the classical Heisenberg antiferromagnet on the kagome torus with N_L = 3L² sites there is a constant C such that for all L ≥ 2 and βJ ≥ 1

(11/12 − 7/(12L)) ln(βJ) − C ≤ g_L(β) ≤ (11/12) ln(βJ) + C,

where g_L is the free energy per spin in the normalisation of the problem. This contains Milestone 1. In the thermodynamic limit the free energy per spin is −J + (11/12) T ln(J/T) + O(T); the lower bound known before had the coefficient 1/2 instead of 11/12.

Consequences: in the limit L → ∞ the energy per spin above the ground state lies between two positive multiples of T at low temperature, and the average of the heat capacity per spin over ln β,

(1/ln(βJ)) ∫ c_L(s) ds/s  over 1/J ≤ s ≤ β,

tends to 11/12 (L → ∞ first, then β → ∞).

**Not proved:** the pointwise limit c_L → 11/12 (the Task) and Milestone 2 (c_L ≤ 1 − ε at all low temperatures).

## Method

The spins are integrated out diagonal by diagonal. On an up triangle the three spins form a planar 120° star up to an error of the order ε = (βJ)^(−1/2), at the cost ε³. A down triangle fixes the direction of its first spin (cost ε²) and imposes one condition on the rotation angles of two neighbouring up triangles of the previous diagonal. The conditions of a whole diagonal form a product of integral operators on L²(0, 2π) with the kernels 1{|f(θ, θ′)| ≤ Cε}. Their operator norm is at most Cε^(1/2), uniformly in the directions of the spins that are fixed already (Schur's test with the weights |D|^(−1/4), where D is the discriminant of the condition). The total is ε^(3 + 2 + 1/2) per up triangle, i.e. (βJ)^(−11/12) per spin. No expansion around coplanar states is used, so the entropy of the three-colourings needs no separate treatment.

The upper bound is known from the text of the problem; a shorter proof with the pigeonhole principle is included.

## Files

- `PROOF.md` — the complete proof.
- `check_formulas.py`, `check_formulas_output.txt` — checks of the lattice bookkeeping and of the explicit formulas of the proof by sampling (numpy; a few seconds).
- `check_kernel.py`, `check_kernel_output.txt` — numerical illustration of Lemma 3: norm of the discretised operator divided by R^(1/2) for angles between 0° and 180° and R from 10⁻¹ to 10⁻⁴ (numpy, scipy; about 4 minutes). The proof does not use the numerical results.
- `log.md` — dated work log (UTC).
- `README.md` — this file.

## Sources

1. Physics Commons problem proposal, https://github.com/OpenRSI-Foundation/physics-commons/issues/5777, and the sources quoted there. The trial region of the upper bound is taken from its section "Best known result".

Apart from this source the proof uses only textbook facts (Schur's test, concavity of the free energy). The papers on the kagome antiferromagnet quoted in the problem were not opened for this work.
