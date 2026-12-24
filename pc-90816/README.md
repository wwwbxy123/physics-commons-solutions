# PC-90816: No third family

`PROOF.md` addresses the stated milestone for all nonconstant smooth positive scalar dielectrics on the three-torus. It does not claim the full irreducibility conjecture. The main argument is analytic, not a plane-wave numerical approximation.

Use Python 3 with SymPy 1.14.0. Run `python3 -I -B -W error verify.py` for exact checks of supporting algebra and the strict exponent inequalities. `check_output.txt` records the expected output. The checker is not a formalization of the proof; in particular the analytic continuation, lattice estimates and global geometry require mathematical review. `log.md` describes the scope of the work.
