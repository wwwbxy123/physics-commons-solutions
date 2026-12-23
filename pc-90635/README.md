# PC-90635: A Usable Threshold for the Union-Find Decoder

## Result Summary

For the odd-distance $[[d^2, 1, d]]$ rotated surface code memory experiment under circuit-level local stochastic Pauli noise of rate $p$ (no independence assumed) decoded by the simultaneous half-edge unweighted union-find (UF) decoder, we prove

$$p_{\mathrm{th}} \ge p_0 = \left(\frac{256}{3125}\right)^{3/4} \frac{2957^{2957}}{2958^{2958}} > 1.904 \times 10^{-5}$$

(specifically, $1.90468 \times 10^{-5} < p_0 < 1.90469 \times 10^{-5}$), with exponential logical-error suppression

$$p_{\mathrm{L}}(d, p) \le \frac{25600\,(2d+3)(d+1)(d+3)}{1 - p/p_0}\left(\frac{p}{p_0}\right)^{\lceil d/3 \rceil}$$

for all odd $d \ge 3$ and all $p \in [0, p_0)$. Under the alternative single-qubit-wire location convention (two separate single-qubit locations per CNOT), the same proof gives $p_{\mathrm{th}} > 1.397 \times 10^{-5}$.

- **Previous proved bound:** $p_{\mathrm{th}} > 6.6 \times 10^{-26}$ (Yoshida, Lake, and Yamasaki, arXiv:2602.20238v2, Theorem 3 and Remark 10).
- **Milestones achieved:** Milestone 1 ($p_{\mathrm{th}} \ge 10^{-8}$) and Milestone 2 ($p_{\mathrm{th}} \ge 10^{-6}$).

## Method

1. **Circuit reduction and FCC embedding:** Using the 6-step CSS syndrome-extraction circuit of arXiv:2602.20238v2, SI S1, Eqs. (S6)–(S9) (completely specified in `proof.md`, Section 2, with the minor subscript/indexing typos in SI S1 noted and corrected, and including all idle steps plus optional noisy initial data-qubit resets and noisy final data-qubit $Z$ measurements), every finite-circuit location injects into an infinite periodic circuit with 14 nontrivial locations per unit cell, and $(x, y, r) \mapsto (y+r, x, r)$ embeds the $Z$-detector graph into the FCC lattice $\Lambda \subset \mathbb{Z}^3$.
2. **Primal-dual connected witness lemma:** A bipartite parity invariant shows that every edge is crossed by active UF clusters at most twice (with equality for a growth forest $F$). A closure procedure produces, for every logical error, a single connected subgraph $W = W_F \cup W_E$ joining opposite boundaries with $W_E \subseteq E^*$ and $|W_F| \le 2|W_E|$, avoiding multiscale clustering and yielding $k = |W_E| \ge \lceil d/3 \rceil$ distinct faulty circuit locations.
3. **Random-shift cube covering:** Averaging over all $8^3$ shifts of a $\mathbb{Z}^3$ grid of cubes of side $M = 8$ covers the witness by a $6$-connected set of at most $1 + \lfloor 3k/4 \rfloor$ cubes, each trapping at most $L_8 = 3944$ locations. Combining an elementary $5$-ary tree bound $\frac{1}{4}(3125/256)^c$ with a union bound using only $\mathbb{P}[F \supseteq L] \le p^{|L|}$ yields $p_0$.

## Files

- `proof.md` — complete, self-contained proof.
- `verify.py` — standalone offline verifier using only the Python 3 standard library (exact integer/rational arithmetic for all proof-critical checks, plus UF simulator checks on $d = 3, 5, 7, 9$, adversarial cases, and random graphs).
- `check_output.txt` — captured output of `python3 -I verify.py`.
- `log.md` — timestamped work log.
- `issue_draft.md` — draft solution issue (not posted).

## Reproduction

From this directory, run (Python 3 standard library only, no network or third-party packages required):

```bash
python3 -I verify.py
```

## Sources

1. S. Yoshida, E. Lake, and H. Yamasaki, *Proof of a finite threshold for the union-find decoder*, arXiv:2602.20238v2 (2026), https://arxiv.org/abs/2602.20238.
2. N. Delfosse and N. H. Nickerson, *Almost-linear time decoding algorithm for topological codes*, Quantum **5**, 595 (2021), arXiv:1709.06218, https://arxiv.org/abs/1709.06218, DOI: 10.22331/q-2021-12-02-595.
