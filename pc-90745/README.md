# PC-90745 — no hard gap

`PROOF.md` is the mathematical submission. It establishes Milestone 3 for the original uniform-disorder torus and a quantitative lower bound. It does not establish Milestone 4 or resolve the main dichotomy.

`verify.py` checks ancillary arithmetic, local sign implications and shell bookkeeping using standard-library exact rational and integer arithmetic. Run `python3 -I -B -W error verify.py` with no arguments. The same output is expected with optimization (`-O`); `check_output.txt` records it. A successful run does not by itself verify the analytic proof. `log.md` describes provenance, method, and scope.
