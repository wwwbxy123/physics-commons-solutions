# Computation log

The submission is a certificate proof, not an assumption about optimisation accuracy. The floating-point search was assisted by AI. Only the stored witnesses and the exact checks are needed for replay.

1. Read the 6-by-6 formulation and the reference implementation at `wjw12/openrsi-hubbard-2rdm-sdp-bounds`, commit `ce0de61f4802b8a126476f9f86c2db2a4699b95f`. Ran its malformed-input tests and independently rechecked its two 6-by-6 PQG intervals. Compared every coefficient in all 90 blocks against the explicit contraction formulas in `model.py`, after eliminating the auxiliary one-body and constant coordinates. The integer differences were all zero. Also compared the rational energy coefficients at both hoppings.
2. Profiled the reference primal-dual method on the 4-by-4 case. Dense Schur matrix construction dominated. Instead, used a predictor-corrector interior-point search, with matrix-free conjugate gradients for the Newton equations. Split large blocks by signed reflections fixing their total momentum. In the search there were 135 blocks with combined dimension 27010. Approximated large-block contributions to the preconditioner using a diagonal part and a few large modes of the inverse primal matrices and dual slacks. Tested this and the compact dual correction on the solved 4-by-4 problem before accepting any 6-by-6 bounds.
3. Started both searches from the uniform fixed-number point with diagonal dual matrices. Stopped after 22 steps for zero and 21 for negative diagonal hopping. The final floating primal values per site before mixing were approximately -0.790305603 and -0.790893664. The linear solves were inexact: these iterates were **not** certificates. Mixed the primal points with weight $8\times10^{-7}$ of the uniform point, then rounded each entry to the nearest multiple of $2^{-40}$.
4. For each hopping, retained dual eigenvalues above $0.0003$ and parameterised the multipliers as Gram matrices. There were 43 factor columns in total. Performed three weighted linearised least-squares corrections of the factor entries and trace multiplier to match the objective coefficients. The weighting on each factor correction used the corresponding primal block plus $0.0005 I$. Undid the reflection decomposition, rounded factors to 32 fractional bits, and rounded the trace multiplier downward to 40 fractional bits. This is why the witnesses are small despite the 1297-dimensional blocks.
5. For the variational calculation, searched spin-singlet, zero-momentum projections starting from antiferromagnetic orbitals. Optimised the orbitals of two determinants and their relative coefficients by L-BFGS with overlap derivatives. Floating Gauss-Legendre evaluation was only used for this search. Rounded the final orthonormal orbitals and coefficients after scaling by $2^{16}$ and $2^{24}$, respectively. Tested the exact kernel for a single unprojected determinant against `check_upper.py` on both reference cases, and integrated all monomials up to degree 16 with the rational quadrature. The normalised energies in this submission use only the exact projected calculation.
6. Re-expanded the packed files to standard NPZ. The two files were byte-identical to the inputs used with the unmodified original checker. Ran `verify.py` independently in isolated Python, normally and with `-O`, with warnings treated as errors. Both runs gave identical output. An extra argument was rejected with exit status 2. Versions: Python 3.13.18, NumPy 2.5.5, SciPy 1.18.1, python-flint 0.9.0.

## Reference check identifiers

SHA-256 for the two original source files, and for the expanded witnesses using the software versions above:

```text
68ceae97177cec996bca768cb44914240141094bd46911307d1740c9c342a987  check.py
ed2d6abc4ed4632ed29eb4af25ab82cc5fdf6f5546d7592fa7dcbf83464cbaa2  sdp.py
febb1c1fae830b83a4459e2153e62d55325b4ed29389c6b1abacda32d79ee503  expanded/zero.npz
79de277fec749178ca3d0f2aefbc91a478f98e3305836b73806ce0de954e2907  expanded/negative.npz
```
