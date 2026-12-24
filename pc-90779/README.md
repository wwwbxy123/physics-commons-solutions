# Intermediate spectral compressibility for the periodic Gaussian power-law band model

This is a proposed analytic solution to **Milestone 2** of problem 90779.
It treats the complex Hermitian ensemble (symmetry index 2) of the question,
with unit diagonal variance and the exact periodic variance kernel.

For each fixed $0<d\le1/40$, the result is

$$
1-C_d b^{1-d} \le \chi^-_2(b) \le \chi^+_2(b) \le 1-c_d b^{1+3d/4}
$$

for all sufficiently small positive $b$. The constants are independent of
matrix size and window length. In particular both compressibilities are
strictly between zero and one, and the deficit has logarithmic exponent one.
These bounds do not determine the coefficient
of the small-bandwidth deficit, prove equality of the two limits, or answer
the question at large bandwidth.

## Reading order

The proof is in PROOF.md. A and B set up the geometry and spectral
averaging. C and D prove the fractional-moment bound. G, H and P give the
small-block variance deficit. S, W, E and I bound the changes in a variance
when joining two blocks. J performs the bisection and returns to the sharp
window and finite-size unfolding of the question. All inequalities specific
to this model are derived in the text.

## Reproducibility

Run `python3 -I -B -W error verify.py` using standard Python 3.11 or later.
The script uses integer and rational arithmetic and requires no packages or
network access. Its deterministic output is in check_output.txt. The script
checks selected exponent comparisons and finite algebraic identities. It is
not a proof checker for the analytic estimates. The proof does not depend
on simulation or on any machine calculation.
