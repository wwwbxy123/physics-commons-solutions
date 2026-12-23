# PC-90643: $p_c \ge 1/98 > 1/100$ for Toom's North-East-Centre rule

## Result

For the North-East-Centre (NEC) form of Toom's majority cellular automaton on $\mathbb{Z}^2 \times \mathbb{Z}$ with independent one-sided Bernoulli($p$) errors, let $X^p$ be the unique maximal trajectory, $\rho(p) = \mathbb{P}(X^p(0, 0, 0) = 1)$, and $p_c = \sup\{p \in [0, 1] : \rho(p) > 0\}$. We prove (Theorem 1 in `PROOF.md`):

- For all $p \in [0, 1/100]$: $\rho(p) \ge 989608881 / 1000000000 = 0.989608881 > 0.9896$.
- For all $p \in [0, 1/98]$: $\rho(p) \ge 197883829551 / 200000000000 = 0.989419147755 > 0.9894$.
- Consequently, $p_c \ge 1/98 > 1/100$.

This establishes the primary milestone ($p_c \ge 1/100$) of PC-90643, improving the published rigorous lower bound $1/12000$ (Swart, Szabó, and Toninelli, arXiv:2501.09660) and the earlier open, unreviewed submission #5358 ($1/613$, Denis Titov). The higher milestones $p_c \ge 0.02$ and $p_c \ge 0.04$ remain open.

## Method

Working in symmetric $\mathbb{Z}^3$ coordinates, we define increasing cluster events via finite excuse-DAGs whose non-sinks may carry errors, and slice weak components by height into connected cause graphs in the spirit of Gács's exposition of the Berman–Simon proof (arXiv:2105.05968). Two deterministic graph lemmas (a first-fork shortest path lemma and a first-fork three-terminal Steiner tree lemma, with an explicit directed 3-cycle case) extract each pole's own $e_s$-fork or force an extra disjoint/adjacent witness from its second excuse. Following a lazy-stepping three-pole spine eliminates the three-pole variable, records only net ordinary displacements between each pole's own splits, recovers the first ordinary displacements of poles 2 and 3 uniquely from their difference, and applies the van den Berg–Kesten inequality (proved self-containedly) plus $S_3$ and translation symmetry to obtain a closed monotone recursion for the one-pole probability and the positive-span two-pole profile. Two explicit rational supersolutions (12 rationals at $p = 1/100$, 34 rationals at $p = 1/98$) are certified in exact rational and upward-rounded 128-bit dyadic arithmetic, with all infinite-series tails bounded rigorously.

## Files

- `PROOF.md` — Complete, self-contained proof (Lemmas 1–14, Proposition 15, Theorem 1), explicit certificate tables, and relation to earlier work.
- `verify.py` — Standalone Python 3 standard-library verifier implementing Proposition 15 in exact `fractions.Fraction` and upward-rounded dyadic integer arithmetic (no floats in any check; safe under `-O`).
- `certificates.json` — Exact integer numerators and parameters for the two rational supersolutions `p_1_100` and `p_1_98`.
- `check_output.txt` — Verbatim output of `python3 -I -B verify.py` on the final `verify.py` and `certificates.json`.
- `test_lemmas.py` — Optional, non-proof diagnostic script (Python 3 standard library only) checking the combinatorial lemmas, CA and non-minimal excuse-DAG decompositions, explicit 3-cycles, and exact `Fraction` formal power series $z$-independence. Not part of the proof.
- `simulation_test.py`, `simulation_output.txt` — Independent test, not part of the proof (numpy, scipy): the cluster events at horizons 1–3 are simulated directly and compared with the bounds of Lemmas 11–13, evaluated with the measured quantities of the previous horizon.
- `recursion_check.py`, `recursion_output.txt` — Independent solution of the recursion of Lemmas 12–13 in floating point, not part of the proof: its limit lies below both certificates.
- `log.md` — Dated (UTC) work log, including unsuccessful and superseded approaches.

## How to run

Requires only Python 3 (standard library; no third-party packages). From this directory:

```sh
python3 -I -B verify.py
```

This finishes in about 1 second on a single core and ends with `VERIFIED` (exit code 0) or `NOT VERIFIED` (exit code 1). To check with assertions stripped and 256-bit dyadic precision:

```sh
python3 -I -B -O verify.py certificates.json 256
```

To run the optional non-proof diagnostic checks:

```sh
python3 -I -B test_lemmas.py
```

## Sources

1. J. M. Swart, R. Szabó, and C. Toninelli, *Peierls bounds from random Toom contours*, arXiv:2501.09660 (2025). https://arxiv.org/abs/2501.09660
2. J. M. Swart, R. Szabó, and C. Toninelli, *Peierls bounds from Toom contours*, arXiv:2202.10999 (2022; revised source 2026). https://arxiv.org/abs/2202.10999
3. I. Hartarsky and R. Szabó, *Subcritical bootstrap percolation via Toom contours*, arXiv:2203.16366 (2022). https://arxiv.org/abs/2203.16366
4. P. Gács, *A new version of Toom's proof*, arXiv:2105.05968 (2021). https://arxiv.org/abs/2105.05968
5. Y. Ma, PC-90643 proposal, OpenRSI-Foundation/physics-commons issue #4990 (2026-12-22). https://github.com/OpenRSI-Foundation/physics-commons/issues/4990
6. D. Titov (`DTitovAI`), open unreviewed partial-result submission ($p_c \ge 1/613$), OpenRSI-Foundation/physics-commons issue #5358 (2026-12-23), commit `a7a55557fa3948f6ab288f684a195b33cfe84cca`. https://github.com/OpenRSI-Foundation/physics-commons/issues/5358
