# Weighted response tails in the pure spherical model

Read `PROOF.md` for the mathematical argument. It proves Task item 1, a sharp one-sided stochastic bound at all arities, and an equivalence between a single scalar upper bound and Milestone 2. Neither that upper bound nor the slow FDR is claimed. The proof takes the problem's finite-time convergence and CK data as given, not any long-time result from the supplied preprint.

Run `python3 -I -B -W error verify.py` with Python 3. The output should match `check_output.txt`. This small exact-rational program checks samples of the algebra, including the integrated band inequality. It does not verify the analytic limits or replace the written proof. `log.md` gives an audit guide.
