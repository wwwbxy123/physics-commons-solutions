# Steady Darcy convection: Milestone 1 of PC-90762

The self-contained analytical argument is in [PROOF.md](PROOF.md). It proves a uniform $O(R/(\log R)^2)$ bound for steady states in two dimensions, a time-variation requirement for possible linear transport, and a translating-wave exclusion. The alternatives for general time dependence remain unresolved.

[verify.py](verify.py) checks auxiliary scalar algebra with exact integers and rational numbers using only the Python standard library. It is not a formal proof checker and no numerical PDE computation is used. From this directory run:

```sh
python -I -B -W error verify.py
python -I -B -W error -O verify.py
```

Both commands should exit successfully and print [check_output.txt](check_output.txt). Additional arguments to the script are rejected with status 2. See [log.md](log.md) for the scope of checks.
