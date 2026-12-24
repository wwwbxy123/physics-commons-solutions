# PC-90793: partial result

Read `PROOF.md` for the two power bounds, the precise dependence on the PC-13130 estimates and the underlying preprint, and the separate geometric theorem for well-spaced, well-covering sets. Neither square-root milestone is claimed.

Run `python3 -I -B -W error verify.py` from this directory. No dependencies beyond the standard library are needed. Compare with `check_output.txt`. The script only checks some finite rational inequalities, shell interpolation examples, and exponent arithmetic. It does not verify the proof, the asymptotic estimates or the external results. The file `log.md` records the sources and checks.
