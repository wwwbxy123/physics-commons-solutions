# Work Log — PC-90827 (issue #6391)

All timestamps are UTC on 2026-12-25. Work was carried out by an AI agent.

## Opened Sources (byte sizes and SHA-256 digests)

Every external source cited in `PROOF.md` was downloaded and inspected as extracted text (`pdftotext`). All six are **unrefereed preprints**; none is used as a black box.

| Ref | Identifier | Authors & Date | Bytes | SHA-256 |
| --- | --- | --- | --- | --- |
| [1] | arXiv:2609.23942v2 | C. Rayudu, T. Misawa, A. Zhao, J. Takahashi (2026-11-05) | 616959 | `2cc7d8824ead1c4a2f052b9e19e8e9b976358180b3a556e373c4c0c3dcc80463` |
| [2] | arXiv:2607.10765v1 | C. Rayudu, J. Takahashi (2026-07-12) | 535609 | `548680af2478a7e644dc4c76f5574ce29adc20cbe0bf1c50d9464eececc30fc5` |
| [3] | hexagon:2612.06186v1 | K. Misaki (2026-12-23) | 1230701 | `ccf4048cb3ca281969ede7656061d408371f6ea197a1d16cae7a65d7cc0ba8f9` |
| [4] | arXiv:2611.03241v1 | N. Chadha, T. Wang, P. A. Nosov, M. G. Scheer, E. Khalaf (2026-11-02) | 492639 | `2c62e0115fc4799812386722c836c225d9bb787c2784617dc2b0c5d219ea8241` |
| [5] | arXiv:2612.23527v3 | A. Mishra, A. Senthilkumar (2026-12-19) | 1502142 | `96d718e4f1a1e0acb440bd637e52137ade70700b449e716ceeecc891bec9a9a5` |
| [6] | arXiv:2601.13108v1 | S. Guo, W.-X. Chang, Y.-Z. You, Z.-X. Li (2026-01-19) | 3540825 | `03aab3915eda9af83ebdd974db6a5c4385753e2bacf9392ae52700e43df89120` |

Also read: `OpenRSI-Foundation/physics-commons#6391` problem statement and its two automated comments (`8028155665`, `8048454165`), and browsed header/structure files of the public repository `takkyu2/square-xxz-lean` (its large generated Lean certificate archive was not downloaded and is not used). No competing solution issues existed at intake or at freeze check (and none were opened).

## Chronological Log

- **2026-12-25 00:45–01:20 UTC — Intake, convention checks, and literature inspection.**
  - Read issue #6391 and checked existing issues (none matching `90827 in:title`).
  - Verified model conventions via exploratory exact diagonalization: 1-rung $\mathbf{S}_1\cdot\mathbf{S}_2$ spectrum, 2-rung effective repulsion-to-hopping ratio $0.742643, 0.749540, 0.749971$ at $J = 20, 80, 320$ (matching `0.7426, 0.7495, 0.7500`), and $J = 4$ two-leg ED on the 8-site torus ($M=1$: $E_0 = -8.525653, S = 0.059974$; $M=2$: $E_0 = -16.224392, S = 0.068554$) and $4\times 4$ torus ($M=1$: $E_0 = -8.303506, S = 0.019861$), plus $C_4$ ($M=1,\dots,4$) and $P_3$ ($M=1,\dots,3$), all showing unique PSD ground state of rank $\dim\ker\eta^-$.
  - Downloaded and inspected [3], [4], [5], [6] (and later [1], [2]).

- **2026-12-25 01:20–01:50 UTC — Assessment of full Milestone 1 and failed/abandoned attempts.**
  - *Direct spatial RP / Gaussian domination:* does not apply to $H_{L,J}$ (no direct $-\Phi_i^\dagger\Phi_j$ bond coupling; $\mu \ne 0$ breaks particle–hole symmetry).
  - *Two-copy Peierls trick of [3, Thm 5.3]:* fails for repulsive $V > 0$ (wrong-sign off-diagonal terms) and for fermions (no diamagnetic inequality for the hopping).
  - *Adapting [5, Part III] to $H_{L,J}$:* blocked by lack of $SU(2)$ symmetry mixing pairing ($X$) and density ($Z$) in the tilted-axis rotation (Theorem 19.1, Lemma 20.1, Proposition 18.2). Attempted expanding $1/\lvert u_b\rvert^2$ in polynomials/Fourier modes of $\lvert u_b\rvert^2$ to avoid $SU(2)$: degree/frequency $\sim \log R$ incurs cost $C^{bd} \gg R$; shrinking $b = (\log R)^{0.3}$ controls a single box but fails to route around bad boxes without multiplying $n$ factors of $C^{b^3}$.
  - *Adapting [3] via Lee–Yang:* after discovering the fermionic Lee–Yang property below, verified that the remaining obstacle is `Tile.Light` (in the browsed `takkyu2/square-xxz-lean` repository; corresponding to the occupation-basis Perron-positivity / Dirichlet-form step in [3]), which uses pointwise Perron positivity of the real nonnegative ground-state modulus $\lvert\psi\rvert$ in the occupation basis and its classical Dirichlet form; in $H_{L,J}$, the ground state is a non-diagonal PSD matrix on $\mathcal{F}_1$.
  - *Single-mode Hubbard-gate proof of Lee–Yang:* averaging $(n_{\hat v} - \frac{1}{2})\otimes(\overline{n_{\hat v}} - \frac{1}{2})$ over $S^2$ yields $\frac{1}{3}(\mathbf{S}\cdot\overline{\mathbf{S}} + \frac{3}{4}(n-1)\otimes(n-1))$, not pure $\mathbf{S}\cdot\overline{\mathbf{S}}$; $S^z \otimes S^z$ alone failed numerical real-stability tests. Replaced by the exact three-term decomposition below.
  - *Deducing $p_\infty'(0^+) > 0$ from Lee–Yang analyticity and $O(J^{-3})$ closeness alone:* false in general (counterexample $m_0(\sqrt{\lambda^2+\varepsilon^2}-\varepsilon)$).

- **2026-12-25 01:50–02:10 UTC — Exact three-term fermionic Lee–Yang identity and RP-grafted bath.**
  - Tested 1-rung and 2-rung exact Duhamel Hessians (after discarding noisy finite-difference checks at zero field) and 3-mode real-stability checks; found $\mathbf{S}_1\cdot\mathbf{S}_2$ passed all trials.
  - Found the exact three-term identity $\mathbf{S}_1\cdot\mathbf{S}_2 = -\frac{1}{4}\sum_{r=1}^3 (u_r v_r + v_r^\dagger u_r^\dagger)$ (Lemma 3.1) and later proved it algebraically by hand and in exact $\mathbb{Q}(\mathrm{i})$ in `verify.py`.
  - Developed the finite-patch RP-grafted bath variational bound (Lemma 4.2): $1\times 1$ gave $e_*(3/4) \le -0.618246$; $2\times 2$ easy-axis with uncoupled 1-qubit baths gave $-0.620130$; $2\times 2$ easy-axis with coupled 2-qubit face baths gave $-0.624844$ ($-0.624855$ with full parity-preserving bath); $2\times 2$ easy-plane $(3/4, 1, 1)$ with full coupled 2-qubit face baths ($298$ $D_4$-orbits, $16\times 16$ $K_{BB}$) gave $-0.625879$ (and $e_*(1) \le -0.662152$). A $2\times 3$ easy-axis test gave $-0.625858$.

- **2026-12-25 02:10–03:05 UTC — Exploratory XXZ $\Delta = 3/4$ bootstrap SDP (not closed in this package).**
  - Initial prototype SDP (177 vars, mistakenly splitting positivity and $H$-positivity by $Z$-parity, omitting $c_z \le c_x$): $e_*(3/4) \ge -0.709109$, $m_x^2$ bound $-0.044$.
  - $D_4$-reduced SDP with $Z$-parity merged (240 vars): $e_*(3/4) \ge -0.669317$, $m_x^2$ bound $-0.02429$ at $e_{\mathrm{var}} = -0.6248$ (with $c_z = 0.1355 > c_x = 0.1054$).
  - Added full $2\times 3$ RDM + Marshall inequalities and momentum-space double commutators (292 vars, level 1): $e_*(3/4) \ge -0.667805$, $m_x^2$ bound $-0.01705$ at $e_{\mathrm{var}} = -0.6255$ (pinned at $c_x = c_z = 0.1137$). (If a hypothetical $e_*(1) \ge -0.672$ were supplied, level 1 gave $-0.00356$ at $-0.6255$ and $-0.00038$ at $-0.6275$ with plain $J=1$ KLS.) Level 2 (3010 vars) gave $e_*(1) \ge -0.696244$ and $e_*(3/4) \ge -0.649901$, still pinned at $c_x = c_z = 0.1137$ (iteration 0: $-0.01652$; cancelled before finishing remaining cutting-plane rounds).
  - Dual-RDM cluster lower bounds on $e_*(1)$: $3\times 3$ gave $-0.734844$, 12-site cross gave $-0.707751$, 13-site diamond gave $-0.695561$ (insufficient to reach $-0.672$).
  - Tested coupling $A = S_{\mathrm{tot}}^+$ to weight-3 $Z$-parity-even operators $B$ in the $k = (\pi,\pi)$ double commutator: on $4\times 4$ XXZ ($c_x - c_z = 0.050364$), 8 weight-3 operators gave $0.050165$, and single $B = \sum S^+_{e_x} S^+_{e_y} S^-_0$ gave $0.02943$ (and $0.01648$ evaluated on the $4\times 4$ Heisenberg ground state). Naive single-corner $3\times 4$ cluster upper bound on $G(B)$ gave $G \le 1.7862$ (yielding only $\approx 0.0043$ for one corner). Left standalone certification of $\gamma_*(3/4) > 0$ open and stated Theorem 4(2) explicitly in terms of $\gamma_*(3/4)$.

- **2026-12-25 03:05–04:01 UTC — Self-contained proof writing, bug catches, and exact verification.**
  - Caught during proof checking of Theorem 1 that $d_m = \binom{2V}{m} - \binom{2V}{m-2}$ is *not* monotone in $m$ near $m = V$ (e.g., at $V = 16$, $d_{16} < d_{14}$); replaced the dimension comparison with $\lambda_{\max}(N_s\rvert_{W_{M,r}}) = M - 2r$, which strictly separates all $r$ for $0 \le M \le V$.
  - Caught that $r = M/2$ (even $M$) gives zero off-diagonal pairing correlation; excluded $r = M/2$ via $E_{M/2} = 0 > -\frac{3}{4} J M \ge E_{L,M}(J)$.
  - Proved the sharp XXZ magnetization-step bound $\lvert E_{L,M'}^{\mathrm{XXZ}}(\Delta) - E_{L,M}^{\mathrm{XXZ}}(\Delta)\rvert \le 2(1+\Delta)\lvert M'-M\rvert$ so the canonical defect-reset lower bound in Theorem 4(1) holds uniformly for all $0 \le M \le L^2$.
  - Exported exact integer certificates to `var_cert.json` (18 parameters scaled by $10^4$, $\lambda_{BB}$ scaled by $10^6$, 298 orbit amplitudes scaled by $10^6$) and wrote `verify.py` in pure Python stdlib exact arithmetic (`int`, `Fraction`, $\mathbb{Q}(\mathrm{i})$).
  - Verified `verify.py` in an isolated environment under both normal and `-O` modes (0 B stderr, byte-identical stdout saved to `check_output.txt`, exit status `2` on `--extra`).

- **2026-12-25 04:12 UTC — Post-review citation-precision and prose-only revision.**
  - Tightened three citation descriptions in `PROOF.md` and `log.md` (`[4]` discrete $\Delta$-grid bracketing $3/4$ without certifying $\Delta = 0.75$ specifically; attribution of `Tile.Light` to `takkyu2/square-xxz-lean` rather than `[3]`; exact evaluation of `[3]` Proposition 9.2 at $t = 1/2, K = 3/4$ giving $-0.627849$) and added six one-line clarifications in `PROOF.md` ($m_1$ bound, positive-map domination, $\lVert\varphi\rVert_2$/$C_A$ dependence, $\mathcal{E}_P$ nearest-neighbor edges, nonempty $B$, and Markov's inequality for $y_L$).
  - `verify.py`, `var_cert.json`, `check_output.txt`, and `README.md` are unchanged (byte-identical to the initial version).
