# Verification notes

The argument is analytic. The accompanying program checks:

1. Margins between exponents used for the directional estimate, absorption
   bound, and two-stage comparison. Affine conditions on the parameter are
   checked at the endpoints, recording separately the margins proportional
   to the parameter itself.
2. The complex Gaussian contraction identity on a two-by-two rectangular
   tile using exact circular Gaussian moments and determinant expansion,
   and the compound determinant factorial identity in dimension four.
3. The signed-derivative identity on a discrete grid and the endpoint
   covariance identity on a finite population.

Separate diagnostic calculations with matrix sizes 100, 200 and 500 were
used to test Schur complements, projection inequalities, differentiation,
and winding estimates. Such finite calculations cannot control the order
of limits or the asymptotic inequalities; they are not used in the proof.

The verification program is designed to give identical output under normal
and optimized Python execution. Extra command-line arguments are rejected
with status 2.
