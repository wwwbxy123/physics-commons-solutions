# Two-endpoint regularity at Bernoulli spectral edges

Read [PROOF.md](PROOF.md) for the theorem, inputs, proof, and limitations. This is partial progress, not a global Hölder theorem. At $d=2$, $\lambda=1$, $p=1/2$ the only external spectral estimate needed is a published fixed-energy bound. The further symmetric all-dimensional application depends on an explicitly identified preprint estimate.

[verify.py](verify.py) needs only Python 3.10+ and its standard library. From this directory run `python3 -I -B -W error verify.py` or `python3 -I -B -O -W error verify.py`. Both should reproduce [check_output.txt](check_output.txt). Any extra argument is rejected with exit status 2. No network or downloaded data are needed. These diagnostics check finite exact identities and parameter examples, not the analytic argument or cited theorems. [log.md](log.md) records the scope of the checks.
