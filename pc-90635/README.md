# PC-90635: A Usable Threshold for the Union-Find Decoder

## Result Summary

For the odd-distance $[[d^2, 1, d]]$ rotated surface code memory experiment under circuit-level local stochastic Pauli noise of rate $p$ (no independence assumed) decoded by the simultaneous half-edge unweighted union-find (UF) decoder, we prove

$$p_{\mathrm{th}} \ge p_0 = \frac{101}{100000} = 1.01 \times 10^{-3},$$

with exponential logical-error suppression

$$p_{\mathrm{L}}(d, p) \le 78\,(d+1)^4 \left(\frac{p}{p_0}\right)^{(d+1)/2}$$

for all odd $d \ge 3$ and all $p \in [0, p_0)$. Under the alternative single-qubit-wire location convention (two separate single-qubit fault locations per CNOT), the same proof gives $p_{\mathrm{th}} \ge p_0^{\mathrm{wire}} = 1/1000 = 10^{-3}$, with

$$p_{\mathrm{L}}(d, p) \le 145\,(d+1)^4 \left(\frac{p}{p_0^{\mathrm{wire}}}\right)^{(d+1)/2}$$

for all odd $d \ge 3$ and all $p \in [0, p_0^{\mathrm{wire}})$.

- **Previous published bound:** $p_{\mathrm{th}} > 6.6 \times 10^{-26}$ (Yoshida, Lake, and Yamasaki, arXiv:2602.20238v2, Theorem 3 and Remark 10).
- **Earlier submission:** Builds on our earlier submission [#5340](https://github.com/OpenRSI-Foundation/physics-commons/issues/5340) ($p_{\mathrm{th}} > 1.904 \times 10^{-5}$, Milestones 1 and 2). This submission does not use, copy, or rely on [#5334](https://github.com/OpenRSI-Foundation/physics-commons/issues/5334).
- **Milestones achieved:** All four milestones — Milestone 1 ($10^{-8}$), Milestone 2 ($10^{-6}$), Milestone 3 ($10^{-4}$), and Milestone 4 ($10^{-3}$) — on the original SI S1 circuit under both location conventions.

## Method

1. **Circuit reduction and isometric FCC embedding:** Using the 6-step CSS syndrome-extraction circuit of arXiv:2602.20238v2, SI S1, Eqs. (S6)–(S9) (completely specified in `proof.md`, Section 2, with the minor subscript/indexing typos in SI S1 noted and corrected, and including all idle steps plus optional noisy initial data-qubit resets and noisy final data-qubit $Z$ measurements, as well as the noiseless-final-round variant $R_{\max} = d - 1$), every finite-circuit location injects into an infinite periodic circuit with 14 nontrivial locations per unit cell (21 under the single-qubit-wire convention). The map $(x, y, r) \mapsto (y+r, x, r)$ embeds the $Z$-detector patch as an induced, isometric subgraph of the FCC lattice $\Lambda \subset \mathbb{Z}^3$.
2. **Steiner-free $1{:}1$ witness and minimal-tree reduction:** A bipartite parity invariant shows that every edge is crossed by active UF clusters at most twice, with equality for newly bridging full edges, and that every boundary-containing cluster has parity $0$. Growing nested boundary-separated forests on top of a path-matching $M^*$ of a reduced error forest $E_0^* \subseteq E^*$ and eliminating inactive vertices via a Voronoi partition absorbed by inactive-component degree slack yields either a direct $B_L$-to-$B_R$ path in $E^*$ or a Steiner-free tree $T_0$ with $\sum \mathrm{dist} \le \sum d_j$. Lexicographic minimization gives at least $(d+1)/2$ distinct faulty locations, strictly positive off-spine surplus, MST-depth, and degree-$2$ shortcut constraints.
3. **Exact generating-function certification:** Deduplicating paths of length $s \le 3$ by unordered location set and geodesic span (and bounding $s \ge 4$ by exact non-backtracking walks for $4 \le s \le 12$ plus a 14-functional tail), we bound the sum of all minimal witness trees via a finite-state single-vertex anchor model, first-contact shell bounds, truncated stochastic dominance (cap $S = 64$), and directed-rounding dyadic (scale $2^{80}$) supersolutions $(E^*, Z^*)$. A finite union bound using only $\mathbb{P}[F \supseteq S] \le p^{|S|}$ proves both bounds.

## Files

- `proof.md` — complete, self-contained proof.
- `verify.py` — standalone offline verifier using only the Python 3 standard library (`collections`, `fractions`, `sys`; zero floating-point arithmetic and zero `assert` statements; exact integer, rational, and $2^{80}$-scale dyadic arithmetic for all proof-critical checks, plus deterministic UF simulator checks on $d = 3, 5, 7, 9$, adversarial cases, and random graphs).
- `check_output.txt` — captured output of `python3 -I -B verify.py`.
- `log.md` — timestamped work log.
- `issue_draft.md` — draft solution issue (not posted).

## Reproduction

Requires Python 3.10 or newer (for `int.bit_count()`). No network access, external certificate files, or third-party packages are required. From this directory, run (takes roughly 4.5–5 minutes of single-core CPU time and about 120 MB of RAM on Python 3.13):

```bash
python3 -I -B verify.py
```

## Sources

1. S. Yoshida, E. Lake, and H. Yamasaki, *Proof of a finite threshold for the union-find decoder*, arXiv:2602.20238v2 (2026), https://arxiv.org/abs/2602.20238.
2. N. Delfosse and N. H. Nickerson, *Almost-linear time decoding algorithm for topological codes*, Quantum **5**, 595 (2021), arXiv:1709.06218, https://arxiv.org/abs/1709.06218, DOI: 10.22331/q-2021-12-02-595.
