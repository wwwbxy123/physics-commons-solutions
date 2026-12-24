# PC-90785: equilibrium hard-disk tangent growth

**Partial result.** The sum of the positive singular-value rates has leading scale $N\bar\nu_0\log(1/\tilde n)/2$, with bounded mean absolute error in units of $N\bar\nu_0/2$ after the thermodynamic upper limit. The largest rate obeys the requested lower probability bound for every prefactor strictly below $1/4$. For every fixed $0<\eta<1$ its mean is bounded above by $C_\eta N^\eta\bar\nu_0\log(1/\tilde n)$ for $N\tilde n\ge1$. The uniform largest-rate upper bound and the proposed front speed remain open here.

Read `PROOF.md` for the analytic argument. Sections 1–4 prove the summed rate and lower bound independently of the cluster estimates. Sections 5–7 give the upper bounds for partial sums. `log.md` records the source and verification scope.

Run `python3 -I -B -W error verify.py` from this directory using Python 3.11 or later. No third-party package, network access, random seed or simulation is needed. `check_output.txt` contains the expected standard output. The checks use exact rational tangent maps and exhaustive finite contact words; they do not certify the limiting estimates.
