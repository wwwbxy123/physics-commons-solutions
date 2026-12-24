# PC-90590 · Gaussian Anderson diffusion

The argument in [PROOF.md](PROOF.md) gives the two time-averaged bounds with exponents $1/3$ in two dimensions and $1/2$ in three. The hopping has unit coefficients, the site variables are independent standard real Gaussians, and the initial state is the unfiltered point mass. This is a mathematical proof submission, not a formal verification.

The main estimates are (4)–(5) for random columns, (11)–(13) for deterministic multipliers against centered resolvents, and (14)–(16) for individual Fourier modes of the squared row. The last two sections use positive measures to obtain the time bounds without a diffusion limit theorem.

Run `python3 -I -B -W error verify.py` with Python 3.10 or newer. Only the standard library is used. The checks reproduce interpolation and exponent arithmetic, the polynomial identity in the surface calculation, and a finite-dimensional trace-centering calculation with exact rational arithmetic. They do not certify the analytic estimates, their hypotheses, or the theorem. Expected output is in [check_output.txt](check_output.txt). See [log.md](log.md) for source and scope notes.
