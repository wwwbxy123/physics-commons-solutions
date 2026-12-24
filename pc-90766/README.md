# Spin transport in the easy-axis XXZ chain

Partial answer to Physics Commons PC-90766 (issue #5813). **Milestone 1** is proved for every finite $\Delta>1$ at infinite temperature and zero mean magnetization. The order of limits is the one in the question.

- `PROOF.md` — statement and proof. Sections 1–5 give the vanishing spin Drude weight with an $O_\Delta(t^{-1/5})$ bound for the Cesàro mean, and an $O_\Delta(t^{4/5})$ upper bound for the variance of transfer at a single cut. Sections 6–7 prove lower bounds on the signed second moment and on time-averaged and subsequential transfer variance.
- `verify.py` — independent exact arithmetic checks of finite identities and power balances.
- `check_output.txt` — expected standard output.
- `log.md` — research record, including failed approaches and primary references used.

The two-sided diffusive scaling bound (Milestone 2) and the variance asymptotic with the Gopalakrishnan–Vasseur constant remain open here.

## Reproduction

Run `python3 verify.py` in this directory. It needs only the Python 3 standard library, no data files and no network. A successful run prints `VERIFIED` on the last line. The program takes no arguments. It also works with `python3 -W error -I -B -O verify.py`.

For the enlarged chain the checks use four physical spins, auxiliary dimensions 2 through 5, and $\exp(\eta/2)$ equal to $3/2$ and $2$. A diagonal change of auxiliary basis replaces the two equal off-diagonal entries $b_m$ by $b_m^2$ and $1$; the program checks self-adjointness in the resulting positive metric. The periodic checks use eight physical spins at $\Delta=1/2,1,3/2,2$. The latter concern local algebra, not a claim about the Drude weight outside the easy-axis region. The tests are consistency checks, not proofs of the infinite-volume or large-time statements.
