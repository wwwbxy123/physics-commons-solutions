# PC-90800: certificates for the 6-by-6 Hubbard lattice

Questions A and C are answered. Question B is narrowed but undecided. See `PROOF.md` for the intervals.

## Verification

Run from this directory with Python 3, NumPy, SciPy, and python-flint:

```sh
python -I -B -W error verify.py
```

This takes several minutes on a CPU. No network, solver or external data files are needed. The program checks both PQGT intervals and both variational energies, then uses the PQG intervals given in the question for C. All acceptance decisions use integers and rational numbers. Floating-point Cholesky supplies candidates only. See `PROOF.md` for the inequalities and `check_output.txt` for the checked values.

* `zero.npz`, `negative.npz`: compact certificates at $t'=0,-1/5$ respectively. F and y use 40 fractional bits. Each of the other 90 arrays is a rectangular factor with 32 fractional bits; an array with zero columns stands for a zero multiplier.
* `zero.json`, `negative.json`: orbital matrices and integer weights of the projected states defined in `PROOF.md`.
* `model.py`: independent contraction formulas. `exact.py`: primal and dual arithmetic. `upper.py`: projected determinant kernels.

## Recheck using the materials

The reference formulation, coordinate convention, full NPZ specification, original checks and PQG certificates are by Jiewen Wang (`wjw12`), [pinned materials](https://github.com/wjw12/openrsi-hubbard-2rdm-sdp-bounds/tree/ce0de61f4802b8a126476f9f86c2db2a4699b95f). Their source is not bundled. To recheck the rounded full matrices independently, set `REF` to a checkout of that revision, and choose a fresh output directory `expanded` (allow 400 MB for the two uncompressed files):

```sh
python -I -B -W error materialize.py expanded
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -B "$REF/check.py" expanded/zero.npz
python -B "$REF/check.py" expanded/negative.npz
python -B "$REF/check.py" "$REF/certificates/6x6_N32_tp0_PQG.npz"
python -B "$REF/check.py" "$REF/certificates/6x6_N32_tp-0.2_PQG.npz"
```

The full matrices use signed 64-bit integers in units of $2^{-40}$. The original checker uses a different dual residual repair and can therefore give a different lower endpoint. Look for `width_within_tolerance: true` in addition to checking successful exit. The projected states are not single determinants, so their check is separate.

The original checker outputs for the two expanded witnesses are in `reference_output.txt`.
