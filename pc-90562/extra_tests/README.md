# Additional tests

These three programs were written separately from `verify.py`. They use ordinary high-precision or floating-point arithmetic and are not part of the proof.

- `einstein_tensor.py` — equations (E1)–(E6) of `PROOF.md` and the four vanishing components are compared with the Einstein tensor computed from the 4×4 metric (Christoffel symbols), for random polynomial functions. Requires SymPy; about 3 minutes.
- `approximate_solution.py` — all ten components of G_ab − 8π T_ab for the approximate solution of `certificate.json`, at eight points in the matter, in the ergoregion and in vacuum. G_ab comes from difference quotients of the 4×4 metric, T_ab from a direct integration of f over the momenta. Requires mpmath; about 2 minutes. Largest deviation: 8.75·10⁻¹¹.
- `inverse_norm.py` — the linearised operator of Section 5 with another discretisation. Norm of the scaled bordered matrix inverse: 17.674 (certified bound 17.6736 for an approximate inverse at a lower truncation; 17.6735 is obtained with N = 24). Norm of J⁻¹(·, 0): 15.084 (certified bound 51.77). Largest second derivative of the nonlinearity among the directions tested: 103 (certified bound 1161). Requires NumPy and SciPy; about 1 minute.

The recorded output is `output.txt`.
