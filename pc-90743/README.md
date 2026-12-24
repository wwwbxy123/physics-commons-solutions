# Critical asymptotics on the rooted Bethe lattice

`PROOF.md` contains the argument for the typical density of states, its limiting constant, and the one-sided inverse participation estimate. The external spectral inputs are listed at the start. Sections 1–2 give the real transfer operator and derivatives; Sections 3–6 treat complex boundary values; Section 7 treats the pure-point side.

`verify.py` is an optional standard-library Python 3 script. Run `python3 -I -B -W error verify.py` with no arguments and compare with `check_output.txt`. It checks finite rational examples of the transformations and bounds used in the argument. It neither simulates the infinite-volume law nor verifies the mathematical theorems.

`log.md` records the source and scope of the checks.
