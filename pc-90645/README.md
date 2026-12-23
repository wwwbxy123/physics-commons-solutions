# PC-90645: Threshold of the Sweep Decoder for the 3D Toric Code

## Result

We prove that the Sweep Decoder for the 3D toric code on the body-centred cubic (BCC) lattice triangulation of the 3-torus of linear size $L$, with sweep direction $(1, 1, 1)$, qubits on triangular faces, independent Pauli $Z$ errors of probability $p$, and perfect syndrome measurement $\sigma = \partial_2 \varepsilon$, has threshold

$$p_{\mathrm{th}} \ge \frac{29}{25000} = 1.16 \times 10^{-3}.$$

This clears **Milestone 1** ($p_{\mathrm{th}} \ge 10^{-4}$, success) and **Milestone 2** ($p_{\mathrm{th}} \ge 10^{-3}$), improving on the previous rigorous bound $p^*_{\mathrm{th}} = 1/2{,}888{,}816{,}545{,}234{,}944 \approx 3.46 \times 10^{-16}$ of Kubica and Preskill [1, Eq. (D13)] by a factor exceeding $3.35 \times 10^{12}$.

- **Rule used:** The deterministic, translation-invariant, strictly trailing-vertex *supremum-cone* Sweep Rule from [1, Appendix B]: at each trailing vertex $v$, let $c(v) = \sup \Delta_0(\sigma|_v)$ and flip $\varphi(v) = \{\{v, w, c(v)\} : \{v, w\} \in \sigma|_v,\; w \neq c(v)\}$.
- **Time cutoff:** $T_{\max} = L$ (uniform in $p$).
- **Explicit finite-size bound:** For every $p \in [0, 0.00116)$ and every $L$ with $\min(\ell_L, L) \ge 32$ (where $\ell_L$ is the shortest non-contractible closed walk length in the 3-torus quotient),
  $$\Pr(\text{fail}) \le \frac{1}{3}\, |\Delta_0(\mathcal{L}_L)| \left(\frac{p}{0.00116}\right)^{\lfloor \min(\ell_L, L)/16 \rfloor}.$$

## Method

1. **Primitive coordinates:** The linear isomorphism $\Phi(a, b, c) = (-a+b+c, a-b+c, a+b-c)$ identifies the unique Delaunay triangulation of $(2\mathbb{Z})^3 \cup (2\mathbb{Z}+1)^3$ with the Freudenthal–Kuhn triangulation of $\mathbb{Z}^3$, turning the causal order for $\vec{t} = (1, 1, 1)$ into the coordinatewise order $\preceq$.
2. **Two monotone invariants:** Under the supremum-cone rule, each trailing vertex $v$ is cleared and introduces at most one new vertex $c(v)$, so the syndrome vertex count satisfies $|V(S(\sigma))| \le |V(\sigma)|$. Simultaneously, the subadditive simplex size $r(W) = \sum_{i=1}^3 \max_{x \in W} x_i - \min_{x \in W} (x_1 + x_2 + x_3)$ strictly decreases by at least $1$ on every sweep step, and every isolated single-face error is erased in $1$ step.
3. **Merge-forest and generating-function bound:** Lifting $\varepsilon$ to the universal cover $\mathbb{Z}^3$ and merging clusters whenever their current syndromes share a vertex, any failure (either non-termination by $T_{\max} = L$ or $\varepsilon + \rho \notin \mathrm{im}\,\partial_3$) produces a connected cluster family of size in $[K_L, 2K_L - 2]$ that projects injectively onto the torus. (Triviality of finite 2-cycles in $\mathbb{Z}^3$ is proved directly via the $k = 3$ supremum-cone rule.) Because $|V(S(\sigma))|$ does not grow and each cluster's syndrome is deterministic, translation invariance and a bipartite spanning-tree encoding reduce the threshold to three elementary scalar inequalities, eliminating the $Q^{2d}$ and $O(t^3)$ volume factors of hierarchical chunk counting.

## Files

- `proof.md` — complete, self-contained proof.
- `verify.py` — standalone exact-arithmetic verifier (Python 3 standard library only; `int` and `fractions.Fraction`, zero floating-point arithmetic).
- `check_output.txt` — exact output of `verify.py`.
- `log.md` — timestamped work log.
- `issue_draft.md` — draft solution issue.

## Reproduction

Run offline from this directory with Python 3 (no third-party packages required):

```bash
python3 verify.py
```

The output should match `check_output.txt` and finish with `ALL CHECKS PASSED: p_th >= 29/25000 = 0.00116 (1.16e-3).`

## Sources

1. A. Kubica and J. Preskill, "Cellular-automaton decoders with provable thresholds for topological codes," *Phys. Rev. Lett.* **123**, 020501 (2019), doi:10.1103/PhysRevLett.123.020501, https://arxiv.org/abs/1809.10145v1.
2. D. Ponarovsky, "Local Quantum Fault Tolerance Without Expansion," preprint (2026), https://arxiv.org/abs/2610.38847v3 (related work only; not relied on in the proof).
