# PC-90832: Antinodal self-energy at 200 K

For the four-site copper impurity with twelve bath levels, doping label $p=0.15$ and fixed chemical potential:

| Quantity | Estimate | Numerical error estimate | Target |
|---|---:|---:|---:|
| $s_0$ | 0.378475 eV | ±0.006815 eV (1.801%) | 3% |
| $s_1$ | 0.635753 eV | ±0.003869 eV (0.609%) | 3% |
| $R=s_0/s_1$ | 0.595318 | ±0.011819 | 0.02 |
| $\langle N\rangle$ | 19.357282 | ±0.003375 | 0.02 |

The 200 K ratio is **between 0.50 and 0.70**. Heating this finite impurity alone reduces the ratio from about 0.798 for the ground state evaluated at the same frequencies. This calculation does not determine what happens with a continuous bath.

The uncertainty estimates combine a one-sided bound on omitted weight under independent spherical sampling, worst-case propagation through the Green's-function inverse, Krylov residuals, empirical first-pass sensitivity and joint trace statistics. These are numerical error estimates, not guaranteed simultaneous confidence intervals. `PROOF.md` derives the formulas, gives the partition function by electron number and distinguishes the auxiliary spectral and temperature estimates from the 200 K result.

## Verify

Use a C++17 compiler (`g++` with OpenMP), Python 3.10 or later, NumPy 2 or later, SciPy and python-flint. From this directory:

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -I -B -W error verify.py
```

The program accepts no arguments and ends in `VERIFIED` on success. It compiles the solvers in a temporary directory (set `TMPDIR` to a writable directory if needed), runs both required tests live, and reads the stored raw chains for the expensive 16-orbital thermal sum. `check_output.txt` is a record of standard output on the tested platform. Different compilers or processors can change roundoff. `log.md` gives build versions, timing and provenance. There are no network calls or large eigenvector files needed for this check.

## Recompute

```sh
OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -I -B reproduce_p015.py ./repro_data
```

Use an empty, separate output directory with space for many GB of intermediate eigenvectors. Full generation is a multi-hour CPU calculation, unlike verification. The driver compiles `ed_solver.cpp` and `realspace_check.cpp`, surveys number and spin sectors, computes the low spectrum, locks converged prefixes for two difficult doublets and performs the dynamical Lanczos solves. It then generates the traces and independent checks. Re-running skips existing completed outputs; remove a partially written sector and its vector file before restarting. `build/` and `vecs/` in that output are intermediates. For analysis of a regenerated run, copy the scripts and C++ files to a new directory and put the generated inputs and outputs there in `data/` with the layout below. Do not mix sectors from different builds: restart decisions can change with floating-point rounding.

## Data layout

- `data/model.json` and `data/small_0.15_1.json`: unmodified upstream parameters and exact eight-orbital references.
- `data/p015_survey/`, `data/p015_prod/`, `data/p015_highsz/`: 125 survey, 40 production and 140 higher-spin blocks. A production block replaces the corresponding survey block. The FTLM draws here are the **pilot** used to fix the 58 selected sectors, not estimates of the omitted weight.
- `data/buffer/`: added dynamical chains for all seven deflated states above 150 meV. `data/fresh/`: separate evaluation of all 207 nonselected sectors and five additional spin sectors. `second_stage.py` fixes the design, seeds and cutoff rules before these draws.
- `data/p015_ltlm/`: 58 original LTLM blocks. `data/tight/` **replaces**, rather than augments, 11 of them in the main estimate. `data/control/` holds eight paired default-accuracy EOM checks. `uncertainty.py` contains trace-limit inversion, Radau quadrature and covariance checks.
- `data/realspace/`: independent real-space checks at 12 and 16 orbitals. `data/checks/`: the two same-seed FTLM reorthogonalization runs. `data/test1_ltlm.txt`: saved auxiliary hybrid benchmark, not the deterministic live Test (1). Step 8 of the driver regenerates both the reorthogonalization pair and this table via `hybrid8.py` (three explicit states per block where available, six random draws, 200/400/800 K).

## Attribution

Jiewen Wang (`wjw12`), Physics Commons [issue #6870](https://github.com/OpenRSI-Foundation/physics-commons/issues/6870), [pinned model and benchmark](https://github.com/wjw12/openrsi-pseudogap-pole-200k/tree/0439cbc5cc723e19439538856ab20f2d2cfd8507). The two unmodified upstream data files are included under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) per the issue confirmation. The code here was written from scratch. See `PROOF.md` for related work and `log.md` for input digests.
