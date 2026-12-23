# Numerical test of the ratchet (not part of the proof)

`ratchet_test.py` was written separately from `verify.py` and uses only the definitions in the problem and the potential of Lemma 4.1. The Verlet step is computed directly, and the energy error is computed as the difference of the energies before and after the step, with 60 digits; Lemma 2.1 is not used.

1. Random and extreme points of the sets B⁺, B⁻, F₀, F₁, F₂ of Proposition 4.3 (κ = 10⁸, 10⁹, 10¹², several step sizes, cell numbers and noise levels) are pushed through one step. Both outcomes of the Metropolis test are followed unless the energy error forces one of them. For ρ close to 0.999 and close to 1 and for extreme noise the image lies in the sets for the next step, in the same cell or in the next one.
2. The full chain with random numbers at κ = 10⁸, R = 10³⁰: at every step the state lies in the sets, and the cell number drops by at most one per step.

Run: `python ratchet_test.py 6000` (about half a minute; needs mpmath). The recorded output is `output.txt`.
