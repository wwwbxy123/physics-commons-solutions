# Construction and verification record

1. Started from the similarity equations and branch estimates in the problem. Reflected the left half to use the same outward equations on both sides. Replaced the profile by its reciprocal to remove a denominator.
2. Used exploratory floating-point shooting to locate the six parameters: two at the stagnation point and two limiting values per tail. Refined the center by solving the linearized matching equations. These computations only suggested decimal constants; the verifier recomputes its enclosures from those constants without trusting the exploratory solver.
3. Bounded the central Taylor residual on a complex disk and the rescaled far-field residual on a half-line. The two contraction arguments supply uniform corrections. In particular, the far-field polynomials are finite approximants rather than an assumption of convergent asymptotic expansions.
4. Integrated on fixed meshes with whole-step interval enclosures, Taylor remainders and affine propagation. Used a verified inequality for the continuous six-dimensional matching map, then enclosed the minimum on the central disk and bounded the profile away from smaller values elsewhere.
5. Reproduction checks: run the independent script in isolated Python, both normally and with optimization, compare the two standard outputs to `check_output.txt` and require empty standard error. The negative invocation with an extra argument must return 2. The tested arithmetic package is `python-flint` 0.9.0.

Only the profile existence milestone is addressed. No computation of the free-boundary dynamics is used.

Observed results: both isolated runs matched the transcript byte for byte with empty standard error, and the invalid invocation exited with status 2. As a separate development check, differentiating the Taylor recurrence directly gave intervals overlapping those of the variational recurrence for all nine entries at each of three test starts. Only the rigorous enclosures in `verify.py` enter the proof.
