# PC-90640: No infinite loops in the 3D random interchange process up to $1.05\,p_c$

## Result

We prove (Theorem 1.1 in `PROOF.md`) that the random interchange process ($\theta = 1$, $u = 1$, crosses only) on $\mathbb{Z}^3$ has no infinite loops for every $\beta > 0$ satisfying
$$1 - e^{-\beta} \le (1 + \varepsilon)\,p_c, \qquad \varepsilon = \frac{1}{20} = 0.05,$$
where $p_c = p_c(\mathbb{Z}^3)$ is the Bernoulli bond-percolation threshold of $\mathbb{Z}^3$. More precisely, for every such $\beta$ there exists $p_0 \in (0, p_c)$ such that for every integer $R \ge 2005$ and every finite subgraph $G = (V, E)$ of $\mathbb{Z}^3$ containing all vertices and edges of $B_R$, the probability that the space-time loop of $(0, 0)$ visits any vertex at $\ell_1$-distance at least $R$ (at any time $\tau \in [0, \beta)$, and in particular at $\tau = 0$) is at most $4{,}016{,}018\,\mathbb{P}_{p_0}^{\mathbb{Z}^3}(0 \longleftrightarrow \partial B_{R - 2004})$, which tends to $0$ as $R \to \infty$. Consequently, for every exhaustion $(G_m)_{m \ge 1}$ of $\mathbb{Z}^3$ by finite connected subgraphs and every $v_0 \in \mathbb{Z}^3$, the $\limsup_{m \to \infty}$ (and hence $\liminf_{m \to \infty}$) of the probability that the loop of $v_0$ reaches distance $R$ (in either $d_{\mathbb{Z}^3}$ or $d_{G_m}$) tends to $0$ as $R \to \infty$. No monotonicity of loop percolation in $\beta$ and no unproved numerical value of $p_c$ are assumed.

This proves the main success target (Milestone 1, $\varepsilon = 0.05$) of PC-90640, improving the published quantitative bound $\varepsilon \approx 3 \times 10^{-5}$ of Betz, Klippel, and Kraft (arXiv:2408.00648), the accepted Physics Commons submission #5361 ($\varepsilon = 0.011$), our earlier partial submission #5440 ($\varepsilon = 0.027$, accepted), and the concurrent open submission #5598 (reporting $\varepsilon = 0.03$, in review; developed independently and not used here). Milestones 2 ($\varepsilon = 0.07$) and 3 ($\varepsilon = 0.15$) remain open.

The proof uses only the rigorous bounds $1/5 \le p_c(\mathbb{Z}^3) \le 2\sin(\pi/18) < 3473/10000$, with $p_c(\mathbb{Z}^3) \ge 1/5$ from non-backtracking walks, $p_c(\mathbb{Z}^3) \le p_c(\mathbb{T})$ proved directly by a covering-map exploration, and $p_c(\mathbb{T}) = 2\sin(\pi/18)$ from Grimmett–Manolescu, Theorem 1.1(b).

## Method

We extend the glued-and-true-cross interpolation of #5440 by keeping all two-cross interior edges as true crosses at $t = 1$ ($\gamma = 1/2$) and decoupling the interpolation: as $t$ goes from $0$ to $1$, two-link glued edges switch to true crosses at rate $\alpha = q_2$, while empty edges switch to single-link glued edges at rate $\lambda(e)\delta(t)\alpha$ with a linear ramp collar of thickness $1000$ around $0$ and $\partial B_R$. To prove $f'(t) \le 0$ for the crossing probability $f(t) = \mathbb{E}_t[h]$, we combine: (i) sub-arc cancellation gain on edges with $1$ to $6$ adjacent true-cross edges, (ii) a refined quotient-graph surgery partitioned across four gain classes and endpoint state counts $(z, o, t)$, (iii) a vertex-simple single-vertex clean-up surgery bounding dirty neighbours and bad sides, (iv) both shorter- and longer-arc direct cancellations including non-bridging neutral components (via a certified four-variable bound $c_{\mathrm{fK}}(b_c, d_u)$), (v) the disconnecting side-edge cutting gain where a true-cross edge adjacent to a pivotal open edge severs the connection ($h(0) = 1, h(T) = 0$), and (vi) a separable two-step Tonelli and AM–GM reduction over $70$ one-side states ($2{,}485$ unordered pairs) with $(s = 0, s = 1)$ pairing. All resulting inequalities are checked over $[1/5, 72933/200000]$ by `verify.py` in exact rational, `python-flint` (`arb`) ball, and exact integer matrix (`fmpz_mat`) arithmetic using the exact integer certificate in `certificate.json`.

## Files

- `PROOF.md` — complete, self-contained proof (plus the cited triangular-lattice threshold from Grimmett–Manolescu) and relation to earlier work.
- `verify.py` — certified interval-arithmetic verifier (Python standard library and `python-flint` `arb`/`fmpz_mat`; zero `assert` statements, zero floating-point literals or `float()` calls).
- `certificate.json` — exact integer/rational partition, $c_{\mathrm{fK}}$ target tables, piecewise-constant schedules $\delta_i$, and dual multipliers (dyadic scale $2^{24}$).
- `check_output.txt` — exact stdout of the verification run on the final files.
- `log.md` — dated UTC work log, including failed and discarded attempts and audit fixes.
- `README.md` — this file.

## How to run

Requires Python 3 and `python-flint` (tested with Python 3.13.18 and `python-flint` 0.9.0; `1042.52 s` wall time on 2 cores, peak RSS `139,452` KB, verifying 103 $c_{\mathrm{fK}}$ boxes and 27 leaves / 1,064 time steps with minimum certified effective $\varepsilon \ge 0.051025$ above $21/100$):

```bash
python3 -I -B -O verify.py --jobs 2 --selftest
```

The final line is `VERIFIED` (exit code 0) if all checks pass, or `NOT VERIFIED` (exit code 1) otherwise. Optional flags: `--cert PATH`, `--jobs 1|2`, `--prec BITS` (default `100`, minimum `80`), `--selftest`.

## Sources

1. V. Betz, A. Klippel, and M. N. Kraft, *Loop percolation versus link percolation in the random loop model*, arXiv:2408.00648. https://arxiv.org/abs/2408.00648
2. P. Mühlbacher, *Critical parameters for loop and Bernoulli percolation*, arXiv:1908.10213. https://arxiv.org/abs/1908.10213
3. G. R. Grimmett and I. Manolescu, *Inhomogeneous bond percolation on square, triangular and hexagonal lattices*, Ann. Probab. 41 (2013), no. 4, 2990–3025, doi:10.1214/11-AOP729, arXiv:1105.5535. https://arxiv.org/abs/1105.5535
4. P. A. Gomes, A. Pereira, and R. Sanchis, *Upper bounds for critical probabilities in Bernoulli Percolation models*, arXiv:2106.10388. https://arxiv.org/abs/2106.10388
5. D. Titov, *[PC-90640] Solution: No infinite random-interchange loops on the cubic lattice up to 1.011 times the bond threshold*, OpenRSI-Foundation/physics-commons issue #5361 (2026-12-23). https://github.com/OpenRSI-Foundation/physics-commons/issues/5361
6. *[PC-90640] Solution: no infinite loops in the 3D random interchange process up to 1.027 p_c (partial result)*, OpenRSI-Foundation/physics-commons issue #5440 (2026-12-23). https://github.com/OpenRSI-Foundation/physics-commons/issues/5440
7. F.-Y. Kuang, *[PC-90640] Solution: No infinite random-interchange loops up to 1.03 times the cubic bond threshold*, OpenRSI-Foundation/physics-commons issue #5598 (2026-12-23; issue text only, not used in the proof). https://github.com/OpenRSI-Foundation/physics-commons/issues/5598
