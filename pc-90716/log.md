# Work Log — PC-90716 (Issue #5695)

All timestamps are UTC. Prepared by an AI agent.

## Sources and SHA-256 Digests

- Problem statement `problem.md` (PC-90716, `OpenRSI-Foundation/physics-commons#5695`):
  - SHA-256: `fbeca309159e9148c7a626994eb870fd6d8e69d51c7e49a0b2feb5385d6dc30e`
  - Read in full at `2026-12-24T17:15Z`.
- Opened arXiv PDFs (downloaded and inspected via `pdftotext`):
  1. `https://arxiv.org/pdf/cond-mat/9803392` (`arXiv:cond-mat/9803392v1`, 31 Mar 1998; B. Schmittmann and R. K. P. Zia, *Driven Diffusive Systems: An Introduction and Recent Developments*)
     - SHA-256: `c467378eb59cd626b387829d2f821820b7cc8adb25b9d21c24bfdc5baaf7c39f`
     - Read: header, abstract, and pp. 12–13 (lines 495–560), plus targeted text searches.
  2. `https://arxiv.org/pdf/cond-mat/0312175` (`arXiv:cond-mat/0312175v1`, 8 Dec 2003; S. Caracciolo, A. Gambassi, M. Gubinelli, and A. Pelissetto, *Finite-Size Scaling in the Driven Lattice Gas*)
     - SHA-256: `9aa264d4f43f0dd5b584313183c4c4e1f6f0b01ea9db7fa4bca0d2c91efac8c8`
     - Read: abstract, Sections 1–2, plus targeted text searches.
  3. `https://arxiv.org/pdf/cond-mat/0407552` (`arXiv:cond-mat/0407552v1`, 21 Jul 2004; R. Lefevere and H. Tasaki, *High-temperature expansion for steady nonequilibrium states in driven lattice gases*)
     - SHA-256: `2efbd8c713843a874870c639bf7aac9689da950d39e0824e9150282d45a3cbf8`
     - Read: pp. 1–2 (lines 1–160).
  4. `https://arxiv.org/pdf/cond-mat/0407262` (`arXiv:cond-mat/0407262v3`, 23 Jul 2004; H. Tasaki, *A remark on the choice of stochastic transition rates in driven nonequilibrium systems*, unrefereed preprint)
     - SHA-256: `d6128853608cc49a56a13cc95494789834d168190a182c8e3bceba8c39e80cdf`
     - Read in full (297 extracted lines).
  5. `https://arxiv.org/pdf/0911.5421` (`arXiv:0911.5421v1`, 28 Nov 2009; R. K. P. Zia, *Twenty five years after KLS: A celebration of non-equilibrium statistical mechanics*)
     - SHA-256: `e5ec34ac7745aea90455156a01eafc808b61ef38f4bb58540e47b7b6b0e3941c`
     - Read in full (342 extracted lines).
- GitHub issue search (`2026-12-24T17:57Z`): `gh issue list --repo OpenRSI-Foundation/physics-commons --state all --search "90716 in:title"` returned no matching title entries (confirming no competing submissions indexed under `90716` in the title).
- Web literature search (`2026-12-24T17:16Z`): checked for 2025–2026 rigorous proofs of phase separation or zero-temperature Markov-chain-tree classifications in 2D KLS / two-temperature / randomly driven lattice gases; none found.

## Chronological Summary (2026-12-24 UTC)

- `17:15Z–17:20Z`: Read `problem.md`, performed literature search, downloaded and extracted the five arXiv PDFs listed above.
- `17:21Z–17:27Z`: Explored fixed-$\beta$, $L \to \infty$ routes and zero-temperature structure on the exact $4 \times 4$ chain ($12{,}870$ states) and row-count quotient graphs (`explore1.py`–`explore10.py`). Confirmed cost-$0$ strong connectivity of 1D TASEP fibers and giant-sea reachability from three-partial-row seeds.
- `17:30Z–17:40Z`: Solved the exact $4 \times 4$ $307$-orbit stationary distribution numerically (`explore11.py`–`explore12.py`), finding $\Delta V$ counts `{0: 4, 3: 258, 4: 12608}`. Derived and verified the exact enumeration $|\mathcal{T}_L|$ and asymptotic formula (`explore13.py`), and verified the explicit triple-peeling algorithm (`explore14.py`).
- `17:43Z–17:51Z`: Checked exact $\Delta V$ scaling on `(4, 4)` (85), `(4, 6)` (1,751), `(6, 6)` (9,331), and `(4, 8)` (38,165) (`explore15.py`); tested finite drive $E \in \{\infty, 16, 13, 12, 8\}$ on $4 \times 4$ (`explore16.py`); computed the exact rational $4 \times 4$ coefficient $1696/13$ on $B_1 \setminus \mathcal{T}_4$, tested $B_1^{\mathrm{adj}}(z)$ sink counts up to $L = 12$, and verified the $L = 18$ level-1 trap with $|K| = 4$ and $|\pi(\widehat{K})| = 8$ (`explore17.py`); verified the `reduced` minimal-$p$ sink-SCC characterization with zero false positives and zero false negatives on seven tori up to `(5, 8)` (`explore18b.py`).
- `17:57Z–18:06Z`: Checked all algebraic constants in $\mathbb{Q}(\sqrt{5})$ (catching $h''(x_*) = -10\sqrt{5}$ instead of $-5\sqrt{5}$), cross-checked the $4 \times 4$ rational $1696/13$ against the full $307$-orbit sparse solve at $\varepsilon = 10^{-4}$ (`130.4446` vs `130.4615`), checked exact Chu–Liu/Edmonds minimum spanning arborescences on $B_1^{\mathrm{adj}}(z)$ for six thick patterns up to $L = 16$ (zero mismatches), and verified all explicit integer inequalities of Theorem 3 with $C = 150$.
- `18:06Z–18:20Z`: Drafted `PROOF.md`, `verify.py`, `README.md`, and `log.md`; completed initial isolated verification and hygiene checks.
- `18:47Z–18:52Z`: Applied revision fixes addressing all substantive and minor audit items (Lemma 5.1 $a \le b$ symmetry, Lemma 6.1(3) and Lemma 6.2(2) fixed-set $Y_C$ quantifiers and multi-fiber unions, removal of the unproven equivalence parentheticals in Lemma 6.2(1), minor clarifications across Sections 1–9 and `README.md`, and `verify.py` enhancements including $L_x = 6$ in the symbol check, odd $L_x$ cases, explicit $\mathcal{G}_{\mathrm{seed}}$ reachability, explicit `(kind, delta)` orbit labeling and (29) check, and direct microscopic $2 \times 8$ and $L_y = 4$ negative controls). Re-ran isolated verification (`-I -B -W error`, normal and `-O`, both virtual-environment and system `python3`, plus `--extra` exit `2`), finishing at `18:52Z`, and updated `check_output.txt`.

## Failed Approaches and Intermediate Corrections

1. **Fixed-$\beta$, $L \to \infty$ Task via local generator identities or relative entropy (abandoned):** Periodic multi-strip profiles `1^W 0^W ...` satisfy $|\mathbb{E}[Q_\beta f]| = O(L^2 e^{-12\beta})$ for every observable $f$ of range $< W$, so finite-range Lyapunov/SDP identities cannot distinguish single strips from thick multi-strips. Relative entropy production gives only $\mathcal{D}_\perp + \mathcal{D}_\parallel = \beta \mathbb{E}[Q_\parallel H] = O(\beta L^2)$, too weak against $O(L^2)$ total entropy.
2. **Initial claim that $\mathrm{supp}(\mu_{\infty, L})$ contains only single strips (refuted):** Corrected once giant-sea reachability showed every thick configuration $z \in \mathcal{T}_L$ exits at identical cost $3 + 1 = 4$ and returns to $\mathcal{G}_{\mathrm{seed}}$, yielding $\mathrm{supp}(\mu_{\infty, L}) = \mathcal{T}_L$ for all even $L \ge 8$.
3. **Initial claim that only row-constant states are $G_0$-sinks (refuted):** Caught by $2 \times 8$ counterexample `(2, 2, 2, 1, 0, 0, 0, 1)`; replaced by the complete reduced-vector and $2^a 3^b$ oscillator classification (Lemma 5.3).
4. **Initial omission of (R3)–(R4) distance-$3$ conditions in the reduced characterization (corrected):** Caught by `(0, 1, 6, 0, 5, 6)` and `(0, 0, 3, 4, 0, 1, 4, 4)` in `explore18.py`; fixed in Definition 5.2.
5. **Initial claim that only row-constant sinks have $m_C = 2$ and that no level-1 traps exist (refuted):** Caught by the $L = 12$ size-$4$ sink `(0, 0, 11, 12, 0, 0, 12, 12, 1, 0, 12, 12)` ($m_C = 2$) and the $L = 18$ shuttling trap `(18, 18, 1, 0, 0, 18, 18, 0, 0, 17, 18, 18, 0, 0, 0, 0, 18, 18)` ($|K| = 4$, bridge states at $\Delta V = 3$); handled cleanly by Type III and $\widehat{K}_j$ (Lemmas 6.2–6.3, 8.4).
6. **Initial claim that $1 - \mu_{\beta, 6}(\mathcal{T}_6) = \Theta(e^{-12\beta})$ (refuted):** Caught by $(6, 6, 5, 0, 0, 1) \in \mathcal{S}_0^{\mathrm{adj}}(6, 6, 6, 0, 0, 0)$, which is a $G_0$-sink at $\Delta V = 2$ giving $\Theta_L(e^{-8\beta})$ for all even $L \ge 6$ (only $L_y = 4$ has $\Theta(e^{-12\beta})$); also restricted $B_1$ to $B_1^{\mathrm{adj}}(z)$ and identified the exact endpoint condition for $B_1^{\mathrm{adj}, 3}(z)$ (Lemma 6.1).
