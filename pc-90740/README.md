# PC-90740: two atoms per cell

The result is **Milestone 1**, including the equality case. It is not a
solution for arbitrary numbers of atoms per cell or for all finite point
sets. The argument is in `PROOF.md`. The numerical parts are finite
certificates, not searches for a better structure.

## Reproduction

Use Python 3 with NumPy and python-flint, and a GNU C++ compiler on PATH
as `g++` supporting C++17 and signed `__int128`. Run from a writable
local directory permitting temporary compilation and execution:

```sh
python3 -I -B -W error verify.py
```

No command-line arguments are accepted. The checker makes no network
requests and needs no input files. It builds the two short C++ programs
embedded in the Python source in temporary directories and removes them
on exit. Allow several minutes of CPU time. A run is successful only with
exit code zero and the final success line. `check_output.txt` records the
output for comparison; it is not used as input. No checks rely on Python
assertions or on compiler optimizations.

The six-coordinate cover requires IEEE 754 binary64, ordinary round-to-
nearest scalar arithmetic, gradual underflow and a correctly rounded
square root. Its compiler flags disable fast math and contraction; do not
substitute unsafe floating-point optimizations. The small-gap cover uses
integer arithmetic after a short table is generated with Arb. All infinite
series used for comparisons have explicit tail bounds in the proof.

## Where to start

The two steps between layers are unrelated a priori. The plane coordinates
at the beginning and the conclusion at the end of `PROOF.md` describe how
the argument fits together. The support, Fourier and compactness checks
are independent of the two box covers. `verify.py` contains their named
functions and both covers; there are no external tables or stored trees.

The recorded check used x86-64 Linux, Python 3.13.18, NumPy 2.5.5,
python-flint 0.9.0 and GNU C++ 15.2.0. The `-I` flag requires dependencies
installed in the interpreter environment, for example in a virtual
environment, rather than via a user-site or `PYTHONPATH` override.
