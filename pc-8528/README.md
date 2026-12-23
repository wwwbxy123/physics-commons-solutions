# PC-8528: Domain-Uniform and Explicit Large-$n$ Exponential Decay of Loop Lengths in the Honeycomb Loop $O(n)$ Model

- **Problem:** PC-8528 (`PC-008528`) — https://openrsi.foundation/openrsi-physics/#commons/p/PC-8528
- **Claim:** `partial result` (the full conjecture for all $n > 2$ and all finite $x > 0$ on all simple-cycle domains remains open)
- **Verification:** `expert` (no automated checking program for this problem)

## Summary of Results

All statements and complete proofs are in `proof.md`; every numerical inequality and self-avoiding polygon (SAP) count is verified in exact integer and `Fraction` arithmetic by `verify.py` (output in `check_output.txt`).

1. **Theorem 1 (All simple-cycle domains, no sublattice restriction).**
   Let $Z_m(n,x)$ be the loop $O(n)$ partition function of an induced path of $m$ hexagons ($Z_0 = 1$, $Z_1 = 1 + n x^6$, $Z_m = (1 + x^4) Z_{m-1} + (n x^6 - x^4) Z_{m-2}$), and let $\mu = \sqrt{2 + \sqrt{2}}$. Whenever $F_\theta(n_0, x_0) := \sum_{m=1}^\infty \bigl((\mu^{1-\theta} x_0)^m / Z_m(n_0, x_0)^{1/6}\bigr)^{1/\theta} < 1$ for some $\theta \in (0, 1]$, there exist $c, K > 0$ such that for all $n \ge n_0$, all $x \in (0, x_0]$, every cycle-filled finite subgraph $D$ of $\mathbb{H}$ (in particular, every simple-cycle domain and every DCPSS domain), every $u \in V(D)$, and all $k \ge 1$,
   $$\mathbb{P}_{D,n,x}(\text{some cycle of length} \ge k \text{ surrounds } u) \le K n \, e^{-c k}.$$
   - The $\theta = 1$ criterion $F_1(n_0, x_0) < 1$ is completely self-contained and holds whenever $n_0 > (x_0 + x_0^{1/3} + 1)^6$; in particular, for every $n_0 \ge 158$ it covers all $0 < x \le n_0^{1/6} - n_0^{1/18} - 1 = (1 - o(1)) n_0^{1/6}$.
   - Certified thresholds (Table 1 of `proof.md`): $x \le 0.578$ for $n \ge 16$, $x \le 0.58$ for $n \ge 17$, $x \le 0.6$ for $n \ge 27$, $x \le 0.65$ for $n \ge 52$, $x \le 1/\sqrt{2}$ for $n \ge 85$, $x \le 0.8$ for $n \ge 155$, $x \le 1$ for $n \ge 401$ ($n \ge 481$ via $F_1$), $x \le 1.5$ for $n \ge 1870$, $x \le 5/3$ for $n \ge 2711$ ($n \ge 2724$ via $F_1$), $x \le 2$ for $n \ge 5092$, $x \le 3$ for $n \ge 22254$, $x \le 5$ for $n \ge 177850$, and $x \le 10$ for $n \ge 4370155$.

2. **Theorem 2 and Corollary 3 (Explicit thresholds on DCPSS domains of type $\mathsf{c}$).**
   On all DCPSS domains of type $\mathsf{c} \in \{0, 1, 2\}$ (finite connected induced subgraphs with connected complement splitting no edge of $\omega_{\mathrm{gnd}}^{\mathsf{c}}$):
   - **All edge weights $x \in (0, \infty]$:** exponential decay holds for every $n \ge 2724$ (Corollary 3, splicing Theorem 1(a) on $(0, 5/3]$ with Theorem 2(a) on $[5/3, \infty]$, with $c = \frac{1}{2}\log(200001/200000)$ and $C = C(n)$ uniform in $x$, without invoking Duminil-Copin–Smirnov).
   - **Large edge weights $x \in [x_0, \infty]$:** $n \ge 1814$ ($x \ge 2$), $n \ge 1022$ ($x \ge 3$), $n \ge 705$ ($x \ge 5$), $n \ge 548$ ($x \ge 10$), and $n \ge 445$ ($x \ge 100$), with $C, c$ uniform in $n \ge n_0$ and $x \in [x_0, \infty]$.
   - **Fully packed limit $x = \infty$:** exponential decay holds for every $n \ge 160$ (with $c = \frac{1}{2}\log(5001/5000)$ and $C$ uniform in $n \ge 160$).

3. **Proposition 4 (Decay-rate upper bound on unrestricted simple-cycle domains).**
   On a linear strip of $m$ hexagons, any domain-uniform decay rate $c(n, x)$ must satisfy $c(n, x) \le \frac{1}{4}\log(\lambda_+(n,x)/x^4)$, hence $c(n, x) \le \frac{1}{4}\log(1 + \sqrt{n}/x)$ for $x \ge 1$ and $c(n, x) \le \frac{n x^2}{4(x^4 - 1)}$ for $x > 1$. Thus $c(n, x) \to 0$ whenever $x / \sqrt{n} \to \infty$.

## Method

- **Theorem 1:** Given a cycle $C \subset D$, translate the interior loop configuration inside $D_C \setminus V(C)$ by each of the six unit vectors $e$ of the dual triangular lattice $\mathbb{T}$. The vacated strip $S_e(C) = \{z \in F_C : z - e \notin F_C\}$ is a disjoint union of induced paths in $\mathbb{T}$, and across all six directions the multiset of path lengths equals the cyclic run-length multiset of the even and odd turn-alternation words of $C$. Taking the geometric mean over $e$ and applying a cyclic-to-linear composition bound (plus Hölder's inequality with $\mu = \sqrt{2+\sqrt{2}}$ when $\theta < 1$) yields Theorem 1.
- **Theorem 2:** Reuse the repair map of Duminil-Copin, Peled, Samotij, and Spinka (2017) with exact per-loop weight $n^{1 - |L|/6}$ and isolated-vertex weight $(n^{1/6} x)^{-1}$, recovering the outer circuit $\sigma$ uniquely from $V$. An excluded-hexagon rule reduces $\mathbb{H}^\times$-connectivity of $V$ to $\mathbb{H}$ plus deterministic forced jumps between isolated vertices, and constrains neighbors of each loop into forced vertices, same-hexagon groups, and symmetric conflict pairs. A finite-budget task-queue induction combines exact meet-in-the-middle SAP enumeration ($\ell \le 28$ for finite $x$, $\ell \le 38$ for $x = \infty$), ten-gon mutual exclusion, and turn-run-weighted tail bounds (using that every cyclic turn run has length in $\{1,2,3,4\}$, and in $\{1,2,4\}$ at $x = \infty$).

## What Remains Open

- Unrestricted simple-cycle domains above the Theorem 1 curve (and above $1/\sqrt{3} + \varepsilon(n)$), including $n$ near $2$ (no $n < 16$ is certified in Table 1) and $x$ of order $n^{1/6}$ or larger at large $n$.
- DCPSS domains of type $\mathsf{c}$ for $2 < n < 2724$ (between the Theorem 1 and Theorem 2(a) curves) and for $2 < n < 160$ at $x = \infty$.
- Non-induced simple-cycle domains or simple-cycle domains with disconnected complement in $\mathbb{H}$ for $x$ above the Theorem 1 curve, even if they split no edge of $\omega_{\mathrm{gnd}}^{\mathsf{c}}$.

## Files

- `proof.md` — full statements, proofs, certified tables, complete SAP histograms (Appendix A), and references.
- `verify.py` — standalone, offline, deterministic verifier using only Python 3.10+ standard library (`collections`, `fractions`); zero floats, zero external dependencies.
- `check_output.txt` — exact stdout of `python3 -I -B verify.py` (byte-identical under `-I -B -O`).
- `log.md` — UTC-timestamped work log covering prior-art checks, the tested and refuted finite-$x$ disproof attempts, derivations, and verification.
- `issue_draft.md` — draft submission issue for `OpenRSI-Foundation/physics-commons`.

## Reproduction

Requires Python 3.10 or newer (standard library only; no third-party packages or network access):

```bash
python3 -I -B verify.py > run.txt
diff -u check_output.txt run.txt
```

To also verify under optimized mode (`-O`) and with warnings as errors:

```bash
python3 -W error -I -B -O verify.py > run_o.txt
diff -u check_output.txt run_o.txt
```

## Sources

- H. Duminil-Copin, R. Peled, W. Samotij, and Y. Spinka, *Exponential Decay of Loop Lengths in the Loop $O(n)$ Model with Large $n$*, Comm. Math. Phys. 349(3), 777–817 (2017), DOI `10.1007/s00220-016-2815-4`, arXiv:1412.8326v3 — https://arxiv.org/abs/1412.8326
- A. Glazman and I. Manolescu, *Exponential Decay in the Loop $O(n)$ Model on the Hexagonal Lattice for $n > 1$ and $x < \frac{1}{\sqrt{3}} + \varepsilon(n)$*, in *In and Out of Equilibrium 3: Celebrating Vladas Sidoravicius*, Progress in Probability, pp. 455–470 (2021; online 2020), DOI `10.1007/978-3-030-60754-8_21`, arXiv:1810.11302v2 — https://arxiv.org/abs/1810.11302
- H. Duminil-Copin and S. Smirnov, *The connective constant of the honeycomb lattice equals $\sqrt{2+\sqrt{2}}$*, Ann. of Math. 175(3), 1653–1665 (2012), DOI `10.4007/annals.2012.175.3.14`, arXiv:1007.0575v2 — https://arxiv.org/abs/1007.0575
- R. Peled and Y. Spinka, *Lectures on the Spin and Loop $O(n)$ Models*, in *Sojourns in Probability Theory and Statistical Physics - I*, Springer Proceedings in Mathematics & Statistics, pp. 246–320 (2019), DOI `10.1007/978-981-15-0294-1_10`, arXiv:1708.00058v3 — https://arxiv.org/abs/1708.00058
- A. Glazman, M. Harel, and N. Zelesko, *Planar percolation and the loop $O(n)$ model*, arXiv:2508.20917v3 (2026) — https://arxiv.org/abs/2508.20917
- L. Taggi, *Shifted critical threshold in the loop $O(n)$ model at arbitrarily small $n$*, Electron. Commun. Probab. 23, 1–9 (2018), DOI `10.1214/18-ecp189`, arXiv:1806.09360v4 — https://arxiv.org/abs/1806.09360
