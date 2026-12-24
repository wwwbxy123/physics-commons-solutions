# Existence of an Eggers similarity profile

This is a computer-assisted proof of Milestone 1, part (a), of the universal pinch-off law problem. It proves existence of a real analytic solution of the similarity equations on the whole line with both far-field limits and

$$
0.0304256713 < \min\varphi < 0.0304256714.
$$

It does not prove part (b) about the free-boundary evolution.

- `PROOF.md` gives the analytic arguments and explains each interval test.
- `verify.py` reproduces all numerical inequalities, using no input data files.
- `check_output.txt` contains the expected standard output.
- `log.md` describes how the proof was constructed and checked.

## Reproduce

Use a Python environment containing `python-flint==0.9.0`. The tested interpreter was CPython 3.13.18 on Linux. From this directory, with that interpreter on the path, run:

```sh
python -I -B -W error verify.py
```

A successful run exits with status 0 and prints the contents of `check_output.txt`. The program accepts no arguments; passing any produces status 2. It also works with `-O`. It uses one arithmetic thread and needs no network or external data. The proof relies on the stated interval arithmetic implementation, not on numerical integration by a general-purpose floating-point solver.
