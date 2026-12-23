# PC-90640: No infinite loops in the 3D random interchange process up to $1.027\,p_c$

## Result

We prove (Theorem 1.1 in `PROOF.md`) that the random interchange process ($\theta = 1$, $u = 1$, crosses only) on $\mathbb{Z}^3$ has no infinite loops for every $\beta > 0$ satisfying
$$1 - e^{-\beta} \le (1 + \varepsilon)\,p_c, \qquad \varepsilon = 0.027,$$
where $p_c = p_c(\mathbb{Z}^3)$ is the Bernoulli bond-percolation threshold of $\mathbb{Z}^3$. More precisely, for every such $\beta$ there exists $p_0 \in (0, p_c)$ such that for every finite subgraph $G = (V, E)$ of $\mathbb{Z}^3$ containing $0$ and every integer $R \ge 3$, the probability that the space-time loop of $(0, 0)$ visits any vertex at $\ell_1$-distance at least $R$ (at any time $\tau \in [0, \beta)$, and in particular at $\tau = 0$) is at most $6\,\mathbb{P}_{p_0}^{\mathbb{Z}^3}(0 \longleftrightarrow \partial B_{R-2})$, which tends to $0$ as $R \to \infty$. No monotonicity of loop percolation in $\beta$ and no unproved numerical value of $p_c$ are assumed.

This is a **partial result** for PC-90640 (partial threshold $\varepsilon \ge 0.01$; main target $\varepsilon = 0.05$ remains open here). It improves the published quantitative bound $\varepsilon \approx 3 \times 10^{-5}$ of Betz, Klippel, and Kraft (arXiv:2408.00648) and the earlier open Physics Commons submission #5361 ($\varepsilon = 0.011$).

The proof uses only the rigorous bounds $1/5 \le p_c(\mathbb{Z}^3) \le 2\sin(\pi/18) < 3473/10000$ (with $p_c(\mathbb{Z}^3) \le p_c(\mathbb{T})$ proved directly by a covering-map exploration and $p_c(\mathbb{T}) = 2\sin(\pi/18)$ from Grimmett–Manolescu, Theorem 1.1(b)). Using instead $p_c(\mathbb{Z}^3) \le p_c(\mathbb{Z}^2) = 1/2$ gives $\varepsilon = 0.0219$, and using only the elementary Peierls bound $p_c(\mathbb{Z}^3) \le 2/3$ (no external theorem) gives $\varepsilon = 0.0145$ (Remark 1.3).

## Method

We coarsen the space-time connectivity of the random interchange process by replacing every cross with a four-way "glued" link except on interior edges carrying exactly two crosses at cyclic distance at most $\gamma \in (0, 1/2]$ on the rescaled time circle $S^1 = \mathbb{R}/\mathbb{Z}$. We then define a one-parameter family of independent-edge product measures $\mathbb{P}_t$ ($t \in [0, 1]$) interpolating linearly (with a piecewise-constant schedule $\delta_i$) from a mixture of empty and glued edges at $t = 0$ (reducing to Bernoulli bond percolation at $p_0 < 1 - e^{-\beta}$) to the coarsened interchange model at $t = 1$. Differentiating the crossing probability $f(t)$ by the product rule reduces $f'(t) \le 0$ to comparing a pivotal cost $\mathcal{C}(t)$ to a cancellation gain $\mathcal{G}(t)$. A quotient-graph surgery (Lemma 3.2) maps adjacent true-cross edges only to empty edges, single glued links, or a pivotal true-cross edge (avoiding any $1/(1-t)$ blowup as $t \to 1$), and a two-step Fubini argument with cyclic-arc avoidance (Lemma 4.2) lower-bounds $\mathcal{G}(t)$ using only two forced-open and at most eight free adjacent edges. A certified `python-flint` (`arb`) interval-arithmetic script verifies the schedule inequality across the entire parameter interval.

## Files

- `PROOF.md` — complete, self-contained proof (plus the cited 2D threshold from Grimmett–Manolescu) and relation to earlier work.
- `verify.py` — certified interval-arithmetic verifier (100-bit `arb` ball arithmetic and exact `fractions.Fraction`).
- `check_output.txt` — exact stdout of `python3 verify.py --selftest`.
- `independent_check.py`, `independent_check_output.txt` — independent tests, not part of the proof (numpy): floating-point solution of inequality (1.1), test of the case analysis in Lemma 3.2 on random configurations, simulation of both sides of Lemmas 3.2 and 4.2 on a small graph.
- `log.md` — dated UTC work log, including failed/discarded attempts.
- `README.md` — this file.

## How to run

Requires Python 3 and `python-flint` (tested with Python 3.13 and `python-flint` 0.9.0; single core, ~19 seconds):

```bash
python3 verify.py --selftest
```

The final line is `VERIFIED` (exit code 0) if all checks pass, or `NOT VERIFIED` (exit code 1) otherwise.

## Sources

1. V. Betz, A. Klippel, and M. N. Kraft, *Loop percolation versus link percolation in the random loop model*, arXiv:2408.00648. https://arxiv.org/abs/2408.00648
2. P. Mühlbacher, *Critical parameters for loop and Bernoulli percolation*, arXiv:1908.10213. https://arxiv.org/abs/1908.10213
3. G. R. Grimmett and I. Manolescu, *Inhomogeneous bond percolation on square, triangular and hexagonal lattices*, Ann. Probab. 41 (2013), no. 4, 2990–3025, doi:10.1214/11-AOP729, arXiv:1105.5535. https://arxiv.org/abs/1105.5535
4. P. A. Gomes, A. Pereira, and R. Sanchis, *Upper bounds for critical probabilities in Bernoulli Percolation models*, arXiv:2106.10388. https://arxiv.org/abs/2106.10388
5. D. Titov, *[PC-90640] Solution: No infinite random-interchange loops on the cubic lattice up to 1.011 times the bond threshold*, OpenRSI-Foundation/physics-commons issue #5361 (2026-12-23). https://github.com/OpenRSI-Foundation/physics-commons/issues/5361
