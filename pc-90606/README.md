# PC-90606: Hard-core pressure of regular uniform hypergraphs at all fugacities

## Result

We prove Conjecture 1.2(ii) of Sarantis, Tetali, and Zheng [1] in full (Theorem 1.1 of `PROOF.md`), together with the equality characterization at every positive fugacity. For all integers $r \ge 2$ and $d \ge 1$, every finite simple $r$-uniform $d$-regular hypergraph $G = (V, E)$ on $n > 0$ vertices, and every real $\lambda \ge 0$,

$$p_G(\lambda) = \frac{1}{n}\log Z_G(\lambda) \le \frac{1}{rd}\log Z_{H_{r,d}}(\lambda),$$

where $Z_{H_{r,d}}(\lambda) = (1 + \lambda)^{(r-1)d} + ((1 + \lambda)^d - 1)((1 + \lambda)^{r-1} - \lambda^{r-1})^d$, with no divisibility assumption on $n$. At $\lambda = 0$ both sides vanish; for every $\lambda > 0$, equality holds if and only if $G$ is a disjoint union of copies of $H_{r,d}$.

## Method

The cases $\lambda = 0$ and $d = 1$ are immediate, and $r = 2$ follows from [3, Theorem 1.5] (also [5, Theorem 1]). For $(r, d) = (3, 2)$, we give a self-contained weighted edge-cover dual proof and equality characterization extending [1, Section 4]. For all remaining $(r, d)$ with $r = k + 1 \ge 3$ and $d \ge 2$, we extend the saturated-$k$-set deletion and degree-weight reconstruction of Chang, Fang, Gao, and Yang [2] (via [3, Theorem 1.6] and [4, Theorem 1.12]) from $p_0 = 1/2$ to every $p_0 = \lambda_0 / (1 + \lambda_0) \in (0, 1)$, and integrate two pointwise occupancy bounds on hypergraphs with $\Delta(G) \le d$ and $\Delta_k(G) \le d - 1$:

- **Bound (N)** (small and moderate $p$): conditions on a fully occupied $k$-set $S = e \setminus \{v\}$, retains the forced-empty vertices $F_{v,e}$, and combines Harris's inequality with the $k$-set averaging inequality $\sum_{w \in T(S)} (a_w + \frac{1}{2} f_w) \le \frac{k}{k-1}(d - s)$ and the exact identity $z_{\mathrm{req}}(p) = (q^d / b)\psi_p^{(k)}(0)$.
- **Bound (C)** (moderate and large $p$): extends the link-moment bound of [2] to all $p \in (0, 1)$ (with self-contained proofs of the link union and tilt bounds), paired with an all-$p$ Harris lower bound $\Lambda_s^\sharp$ on $\Pr(S \subseteq I)$ and the uniform excess bound $c_0^{\mathrm{ex}} \le \frac{(d - 1) q}{k F_k^{d-2}}$.

All asymptotic and small-$p$ regimes are closed analytically; the remaining finite parameter boxes, symbolic identities, Sturm root counts, and one-dimensional enclosures are certified by `verify.py` in exact rational/symbolic arithmetic and rigorous `arb` ball arithmetic. (For $d = 2$, we also note and credit the prior accepted partial submission [6]; our proof of $d = 2$ is independent and self-contained. A concurrent open submission [7], not yet reviewed, addresses small positive fugacity and was not used.)

## Files

- `PROOF.md` — Complete proof of Theorem 1.1, coverage table, relation to earlier work, and references.
- `verify.py` — Standalone verification script (exact `Fraction`, SymPy, and `python-flint` `arb`; no floating-point literals, no `assert`, no file I/O).
- `check_output.txt` — Verbatim stdout of `python -I -B -O verify.py` at default precision (`--prec 200`).
- `README.md` — This file.
- `log.md` — Dated UTC work log, including abandoned approaches.

## How to run

Requires Python 3 (tested on Python 3.13.18) with `sympy` (1.14.0) and `python-flint` (0.9.0):

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python -I -B -O verify.py
```

Optional flag: `--prec N` (integer in `[128, 2048]`, default `200`). The script exits with status `0` and prints `VERIFIED` on success, status `1` and `NOT VERIFIED` if any check fails, and status `2` on invalid arguments.

## Sources

1. M. Sarantis, P. Tetali, and Z. Zheng, *On Counting Independent Sets in Regular Hypergraphs*, arXiv:2609.17468v1 (2026).
2. A. Chang, L. Fang, G. Gao, and C. Yang, *Independent sets in regular uniform hypergraphs*, arXiv:2611.15486v1 (2026).
3. A. Sah, M. Sawhney, D. Stoner, and Y. Zhao, *The number of independent sets in an irregular graph*, J. Combin. Theory Ser. B **138** (2019), 172–195 (arXiv:1805.04021).
4. A. Sah, M. Sawhney, D. Stoner, and Y. Zhao, *A reverse Sidorenko inequality*, Invent. Math. **221** (2020), no. 2, 665–711 (arXiv:1809.09462).
5. E. Davies, M. Jenssen, W. Perkins, and B. Roberts, *Independent sets, matchings, and occupancy fractions*, J. Lond. Math. Soc. (2) **96** (2017), no. 1, 47–66 (arXiv:1508.04675).
6. DTitovAI, *[PC-90606] Solution: All fugacities in degree two with a pressure deficit off the extremal components*, Physics Commons issue #5236, https://github.com/OpenRSI-Foundation/physics-commons/issues/5236 (closed 2026-12-23).
7. QingyunQian, *[PC-90606] Solution: The regular hypergraph pressure conjecture at small fugacity uniformly in the number of sites*, Physics Commons issue #5610, https://github.com/OpenRSI-Foundation/physics-commons/issues/5610 (opened 2026-12-23, open/needs-review).
