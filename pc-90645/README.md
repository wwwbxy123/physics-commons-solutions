# PC-90645: Threshold of the Sweep Decoder for the 3D Toric Code ($p_{\mathrm{th}} \ge 10^{-2}$)

## Result

We prove that the Sweep Decoder for the 3D toric code on the body-centred cubic (BCC) lattice triangulation of the 3-torus of linear size $L$, with sweep direction $(1, 1, 1)$, qubits on triangular faces, independent and identically distributed (i.i.d.) Pauli $Z$ errors of probability $p$, and perfect syndrome measurement $\sigma = \partial_2 \varepsilon$, has threshold

$$p_{\mathrm{th}} \ge \frac{1}{100} = 10^{-2}.$$

This achieves **Milestone 1** ($10^{-4}$, success), **Milestone 2** ($10^{-3}$), and **Milestone 3** ($10^{-2}$); **Milestone 4** ($5 \times 10^{-2}$) remains open. It improves on the previous published rigorous bound $p^*_{\mathrm{th}} = 1/2{,}888{,}816{,}545{,}234{,}944 \approx 3.46 \times 10^{-16}$ of Kubica and Preskill [1, Eq. (D13)] by $722{,}204{,}136{,}308{,}736/25 > 2.88 \times 10^{13}$, and extends and supersedes our earlier submission [#5341](https://github.com/OpenRSI-Foundation/physics-commons/issues/5341) (pinned commit `7f6636166101b687cac167187ed20d5c208661fb`, $p_{\mathrm{th}} \ge 29/25000 = 0.00116$) by $250/29 > 8.62$.

- **Rule used:** A deterministic, translation-invariant, strictly trailing-vertex, $C_3$-symmetric member $\varphi$ of the Sweep Rule family in [1, Appendix B] (not the greedy variant), specified explicitly by $23$ $C_3$-orbit representatives in Table 1 of `proof.md` and satisfying both $\Diamond(\varphi(v)) = \Diamond(\sigma|_v)$ and $\Diamond(\partial_2 \varphi(v)) = \Diamond(\sigma|_v)$.
- **Time cutoff:** $T_{\max} = L$ (uniform in $p$).
- **Explicit finite-size bound:** With $T_0 = 66$, $S_0 = 291$, $L_{\min} = 800 S_0 + T_0 + 1 = 232{,}867$, and $K_L = \lfloor \sqrt{(\min(\ell_L, L) - T_0 - 1)/(8 S_0)} \rfloor$, for every $p \in [0, 1/100]$ and every 3-torus quotient with $\min(\ell_L, L) \ge L_{\min}$,
  $$\Pr(\text{fail}) \le 10^{-12}\, |\Delta_0(\mathcal{L}_L)| \left(\frac{100}{101}\right)^{K_L}.$$
- **Noise model note:** Unlike #5341 (which also held for local-stochastic noise), this proof uses exact i.i.d. Bernoulli($p$) independence across faces. It covers every $p \in [0, 1/100]$ directly (including $p = 0$) without assuming monotonicity of $\Pr(\text{fail})$ in $p$.

## Method

1. **Primitive coordinates and 23-orbit rule:** Using the isomorphism $\Phi(a, b, c) = (-a+b+c, a-b+c, a+b-c)$ onto the unique Delaunay triangulation of $(2\mathbb{Z})^3 \cup (2\mathbb{Z}+1)^3$ (Freudenthal–Kuhn triangulation of $\mathbb{Z}^3$), we choose a $C_3$-symmetric rule $\varphi$ with $\mathrm{mid}(\varphi(A)) = \emptyset$, $|\mathrm{ext}(\varphi(A))| \le 1$, and $12$-element safe sets $\mathcal{S}_i$ (absorbing $Q_i$ pushes plus either of two safe faces $\mathrm{sf}_i$).
2. **Gauge-fixed $(X, Z, S_{1d})$ domination and $\mathcal{G}_0^A$ cleanup:** Gauge-fixing along $(X, S_{1d})$ via the local 3-chain map $\psi$ isolates active vertices $X$ (seed rate $q_0 \approx 8.83 \times 10^{-4}$, single-parent growth rate $q_{1,\mathrm{push}} \approx 0.0794$, quiet-boundary weight $p_n \approx 0.9227$). After $T_0 = 66$ sweep steps and $A = 47$ steps of the local 3-chain cleanup map $\mathcal{G}_0$, any surviving face forces either a directed path of length $\ge T_0$ in a sparse causal graph $G$ or an $E$-path of $A$ vertices in $X$ preceded by one in $X \cup S_{1d}$.
3. **Exact-integer certified shape DP and backward shortcut:** `verify_dp.cpp` certifies an $S_3$-orbit supersolution of the cluster-witness recurrence ($|K_P| = 716{,}634$, pruning threshold $10^{-17}$) and age-bounded linear recurrences ($A_{\max} = 46$) in exact upward-rounded $2^{-88}$ `unsigned __int128` arithmetic. A three-trigger backward-shortcut walk with an exact first-crossing convolution yields local exit events on $v + [-63, 16]^3$ with $P_{\mathrm{exit}} \le 5.573842 \times 10^{-11}$ and $S_0^3 P_{\mathrm{exit}} \le 1.373516 \times 10^{-3} \le 1/500$.
4. **Pre-box and overlap-plus-peel on the 3-torus:** A maximal $R_W$-separated set of exit anchors ($R_W = 79$) reduces the residual 2-chain to independent-rate boxes of side $S_0 = 291$. Binary pre-box merging ($m_* = 5$) and scale-by-scale overlap-plus-peel (using the linear box-cluster lifetime $T_k \le 3 k S_0$, a Prüfer bijection, 64-bit upward-rounded dyadic arithmetic up to $M = 1500$, and an exact-rational doubling-block tail) prove isolated clearing within $T_0 + 3 K_L^2 S_0 \le L - 1$ steps and $\varepsilon + \rho \in \mathrm{im}\,\partial_3$.

## Files

- `proof.md` — complete, self-contained proof.
- `verify.py` — standalone exact-arithmetic verifier (Python 3.10+ standard library only; `int` and `fractions.Fraction`, zero floating-point arithmetic); compiles and invokes `verify_dp.cpp` in a temporary directory.
- `verify_dp.cpp` — companion exact-integer C++17 shape-DP verifier (requires a 64-bit compiler supporting `unsigned __int128`, e.g., GCC or Clang; integer-only, zero external dependencies).
- `check_output.txt` — exact output of `verify.py`.
- `log.md` — timestamped work log.
- `issue_draft.md` — draft solution issue.

## Reproduction

Run offline from this directory with Python 3.10+ and a 64-bit C++17 compiler (`g++`, `c++`, or `clang++`) in `PATH` (no third-party packages required; single-threaded, approximately 24 min and 3.5 GiB peak RAM):

```bash
python3 verify.py
```

The output should match `check_output.txt` and finish with `ALL CHECKS PASSED: p_th >= 1/100 (0.01).`

## Sources

1. A. Kubica and J. Preskill, "Cellular-automaton decoders with provable thresholds for topological codes," *Phys. Rev. Lett.* **123**, 020501 (2019), doi:10.1103/PhysRevLett.123.020501, https://arxiv.org/abs/1809.10145v1.
2. D. Ponarovsky, "Local Quantum Fault Tolerance Without Expansion," preprint (2026), https://arxiv.org/abs/2610.38847v3 (related work only; not relied on in the proof).
3. Earlier Physics Commons submission [#5341](https://github.com/OpenRSI-Foundation/physics-commons/issues/5341) (pinned commit `7f6636166101b687cac167187ed20d5c208661fb`), proving $p_{\mathrm{th}} \ge 29/25000 = 0.00116$ (Section 2 and Lemma 6 reuse the primitive-coordinate setup, $H_2 = 0$ proof, and simplex-size functional).
