# Nodal stiffness error at 45 degrees

This partial answer proves C at 45 degrees over the full stated domain of positive temperatures and tunneling strengths. See `PROOF.md` for the analytic argument and a specification of the numerical certificate. A at either angle and the nontrivial 40-degree cases of B and C remain open here.

To reproduce, use Linux on x86-64 with IEEE extended precision `long double`, GCC supporting C++17, and Python 3 with `python-flint` 0.9.0 installed. From a writable working directory that allows execution of temporary binaries, run:

```text
python -I -B -W error verify.py
```

If running outside this directory, supply the path to `verify.py`. The driver uses Arb for the complex-domain checks and grid inputs, builds `grid.cc` in a temporary directory under the working directory, checks the real grid, and evaluates the final weighted sums with integers. No network or external model data are needed. Compare stdout with `check_output.txt`. The stored output is not an input to verification. Unsupported command-line arguments return status 2.
