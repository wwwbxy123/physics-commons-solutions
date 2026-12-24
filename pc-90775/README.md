# Logarithmic half-life of the driven delta atom

This is a proposed proof of Milestone 1 of the Keldysh exponent problem. It treats the one-dimensional attractive point interaction, with the length-gauge initial-state survival probability, for every fixed positive Keldysh parameter. It makes no claim for the three-dimensional Coulomb problem or for a prefactor.

Read [PROOF.md](PROOF.md) for the mathematical argument. The proof uses the propagator specified in the question and standard Hilbert space analysis. It does not use ionization-rate formulas, a resonance hypothesis, or a choice of parameters avoiding thresholds.

[verify.py](verify.py) checks selected algebraic identities and auxiliary numerical values with the Python standard library. Run `python -I -B -W error verify.py` or `python -I -B -O -W error verify.py` from this directory. Expected output is in [check_output.txt](check_output.txt). These are supplementary checks; they do not certify the operator estimates or the theorem. [log.md](log.md) describes the derivation and the parts requiring analytic review.
