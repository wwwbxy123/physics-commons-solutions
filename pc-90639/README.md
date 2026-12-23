# PC-90639: Nematic Order of Hard Rods on the Square Lattice for All $k \ge 84$

## Result Summary

This package gives a complete, self-contained proof that for **every integer $k \ge 84$**, at the explicit fugacity
$$z = \bigl(1 - e^{-2/k}\bigr) e^{2} > 0,$$
the model of non-overlapping $k \times 1$ (horizontal) and $1 \times k$ (vertical) hard rods on $\mathbb{Z}^2$ admits a nematic phase: an infinite-volume DLR Gibbs measure $\mu^+$ that is invariant under all lattice translations of $\mathbb{Z}^2$, has truncated two-point correlations decaying exponentially with distance (rate $c_k = \frac{1}{2400 k}$ for all bounded local observables), and satisfies
$$\rho_H > \frac{0.48}{k} > \frac{0.02}{k} > \rho_V.$$

This resolves **Milestones 1 and 2** of Physics Commons problem PC-90639 (every $k \ge 1000$ and every $k \ge 100$), improving the previous rigorous bound $k \ge 10^{72}$ (He, arXiv:2607.10510v1) to $k \ge 84$. (Milestones 3 and 4, namely $k \ge 20$ and $k = 7$, are not claimed in this package.)

## Method

Instead of applying a low-density Mayer cluster expansion to the single-orientation gas (which restricts earlier proofs to $zk \ll 1$), we work at $zk \approx 2 e^2 \approx 14.78$ using the exact 1D renewal representation $Z_s(n) = C e^{pn}(1 + \delta_n)$ of the width-$1$ hard-rod gas on each row:
1. **Exact 1D renewal bounds:** $u_n = e^{-pn} Z_s(n) \le \exp(e^{-s_0} + p - 1)$ for all $n \ge k$, and $|\delta_n| \le 95 \, e^{-0.4 n / k}$ for $s_0 = 2$ and all $k \ge 84$ and $n \ge k$ via an elementary Cauchy–Parseval estimate (using $2 e^{2/5} < \pi$, with no numerical root-finding or grid search).
2. **Normalized Pirogov–Sinai contour and row-bridge polymer model:** Coarse-grain into $L \times L$ blocks ($L = 720 d$, $d = \lfloor k/12 \rfloor$) with a four-state profile $\sigma_u \in \{+, -, 0, M\}$ and leftmost/bottommost anchors (so the transpose $(x, y) \mapsto (y, x)$ swaps horizontal and vertical rods for all $k$). Dividing out the exact 1D bulk, boundary, and exterior-exclusion factors cancels all asymptotic boundary losses across contour buffers. Expanding $\prod_I (1 + \delta_I)$ produces 1D horizontal row-bridges, giving volume-independent bulk polymers and boundary polymers touching $\Lambda^c$.
3. **Morphologically opened pixel-crossing Peierls bound and pinwheel automaton:** Partition $\mathbb{Z}^2$ into $d \times d$ pixels ($d = \lfloor k/12 \rfloor$, $m = 11$). No pixel can be crossed simultaneously by a horizontal and a vertical rod. Applying horizontal and vertical openings of length $m$ produces a canonical three-coloring $(\mathcal{H}, \mathcal{V}, \mathcal{E})$ satisfying $\mathcal{H} = \mathrm{open}_H(\mathcal{V}^c)$ and $\mathcal{V} = \mathrm{open}_V(\mathcal{H}^c)$, eliminating short runs and yielding a Peierls weight $e^{-J |E_{HV}| - p d^2 |\mathcal{E}|}$. Every $\ell_1$-component of $\mathcal{E}$ is a pinwheel rectangle of size at most $(m - 1) \times (m - 1)$ with alternating corner labels, restricting oriented dual loops of $\partial \mathcal{V}$ to an $8$-state segment automaton that reduces modulo $180^\circ$ rotation to a $2 \times 2$ transfer matrix $M_0$. Grouping loops bridged by $\mathcal{E}$-rectangles into $\mathcal{E}$-clusters guarantees two length-$\ge m$ pure-$(\mathcal{H}, \mathcal{V})$ extremal segments per cluster, and a single evaluation at $d = 7$ plus strict monotonicity in $d \ge 7$ closes the rooted-tree bound for all $k \ge 84$.
4. **Translation invariance, correlations, and densities:** Full $\mathbb{Z}^2$ translation invariance is proved by sandwiching a unit-shifted box with a boundary-collar restriction on vertical anchors. Exponential decay of truncated correlations follows from auxiliary binary bits and Cauchy's integral formula on a small complex bidisk (no derivative induction). Orientational symmetry breaking follows from a Jensen bound on a tilted vertical-rod indicator and a single-rod DLR lower bound on $\rho_H$.

## Files

- `proof.md` — Complete, self-contained proof (including the planar thickening lemma and the complex-weight Kotecký–Preiss cluster expansion in Appendix A).
- `verify.py` — Standalone offline verifier certifying every numerical inequality in `proof.md` in 128-bit ball arithmetic (`python-flint` `arb`) and exact rational arithmetic (`fractions.Fraction`), plus the exact $8$-state to $4$-state automaton quotient check and direct 1D renewal and tail-identity spot-checks.
- `check_output.txt` — Exact output of `python verify.py`.
- `log.md` — Timestamped work log.
- `issue_draft.md` — Draft solution issue (with identity/materials/tools/trajectory placeholders).

## Reproduction

Requires Python 3 with `python-flint` (tested with Python 3.13 and `python-flint` 0.9.0; offline, single-core, runs in under 2 seconds):

```bash
python verify.py
```

## Sources

- M. Disertori and A. Giuliani, *The nematic phase of a system of long hard rods*, Comm. Math. Phys. 323 (2013), 143–175, https://arxiv.org/abs/1112.5564
- Q. He, *Rigorous bound on the aspect ratio for the formation of a nematic phase in hard rod and hard rectangle systems on $\mathbb{Z}^2$*, arXiv:2607.10510v1 (2026), https://arxiv.org/abs/2607.10510
