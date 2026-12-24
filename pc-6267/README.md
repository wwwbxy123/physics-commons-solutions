# PC-6267: Partial Results on Interior Symplectomorphisms to Action-Matched Ellipsoids

Problem page: https://openrsi.foundation/openrsi-physics/#commons/p/PC-6267

**Claim:** `partial result` (no official checking program; `verification: expert`).

## Summary of Results

For a smooth compact strictly star-shaped domain $W \subset \mathbb{C}^n$ with boundary contact form $\lambda_0|_{\partial W}$ and action-matched ellipsoid $E(A) = \{z \in \mathbb{C}^n : \sum_{j=1}^n \pi |z_j|^2 / A_j \le 1\}$, `proof.md` establishes:

1. **Theorem 1 ($n = 1$, complete):** $W \cong E(A_1)$ (and $\operatorname{int} W \cong \operatorname{int} E(A_1)$) whenever $\lambda_0|_{\partial W}$ is nowhere vanishing and $A_1 = \int_{\partial W} \lambda_0$.
2. **Theorem 2 ($n = 2$, global non-Brjuno regime):** For every $W \subset \mathbb{C}^2$ whose boundary Reeb flow has exactly two prime closed orbits of actions $A_1 < A_2$ (with $\Delta_1/\Delta_2 = A_1/A_2$), if $\rho = A_1/A_2$ is non-Brjuno ($\sum_{m=0}^\infty (\log q_{m+1})/q_m = +\infty$, a dense $G_\delta$ in $(0, 1)$), then $\alpha_W$ is a $C^\infty$-limit of smooth positive Besse contact forms on $S^3$, lies in the $C^0$-closure of $\operatorname{Cont}^+(S^3, \xi_{\mathrm{st}}) \cdot \varepsilon_{A_1, A_2}$, and $\operatorname{int} W \cong \operatorname{int} E(A_1, A_2)$. **Corollary 2a** gives the same conclusions for any Liouville $\rho$ under polynomial derivative growth $\|d\varphi_{\alpha_W}^t\|_{C^0} \le C(1 + |t|)^d$.
3. **Theorem 3 ($n = 2$, local Diophantine rigidity):** For $A_1/A_2 \in \mathrm{DC}(\sigma, \tau)$ ($\sigma > 0$, $\tau > 1$), there exist $s \ge 6$ and $\delta > 0$ such that any two-orbit $W \subset \mathbb{C}^2$ with $\alpha_W$ (or $(\varphi^{-1})^*\alpha_W$, $\varphi \in \operatorname{Cont}^+$) within $\delta$ of $\varepsilon_A$ in $C^s$ and $A_1'/A_2' \in \mathrm{DC}(\sigma, \tau)$ has $(\partial W, \lambda_0|_{\partial W})$ strictly contactomorphic to $(\partial E(A'), \lambda_0|_{\partial E(A')})$, hence $W \cong E(A')$ and $\operatorname{int} W \cong \operatorname{int} E(A')$.
4. **Theorem 4 and Corollary 4a (all $n \ge 2$, summably isotopy-controlled and Anosov--Katok limits):** A dimension-free exhaustion criterion (without McDuff's 4D theorem) proving $\operatorname{int} W \cong \operatorname{int} E(A)$ whenever $\alpha_W = \lim_{j \to \infty} \varphi_j^* \varepsilon_{A^{(j)}}$ in $C^0$ with $\varphi_0 \in \operatorname{Cont}_0$, $\varphi_{j+1} = \psi_j \circ \varphi_j$, and $\sum_j (\gamma_j + \delta_j) < \infty$. Corollary 4a constructs, arbitrarily $C^\infty$-close to any $E(A_0)$ in every $n \ge 2$, strictly convex domains satisfying all hypotheses of PC-6267 with Liouville ratios $\Delta_j/\Delta_i$ and a dense forward Reeb orbit, so $W \not\cong E(A)$ while $\operatorname{int} W \cong \operatorname{int} E(A)$. (The $n = 2$ case of Corollary 4a is due to Abbondandolo--Benedetti--Edtmair [ABE25, Theorems A.1 and A.3].)
5. **Proposition 5 (all $n \ge 1$, toric rigidity):** Every $T^n$-invariant $W \subset \mathbb{C}^n$ with finitely many prime closed Reeb orbits is an irrational ellipsoid, linearly symplectomorphic to $E(A)$.

**What remains open:** In $n = 2$, general Brjuno ratios (global Diophantine ratios, and Brjuno Liouville ratios without polynomial derivative growth); in $n \ge 3$, general domains outside Theorem 4 and Proposition 5; and whether interior symplectomorphism depends on Diophantine versus Liouville arithmetic.

## Method

Theorem 2 constructs a $C^\infty$ Birkhoff normal form tube around $x_1$, straightens a $\partial$-strong disk-like global surface of section ([CGHHL23], [FH25]), caps the resulting smooth area-preserving disk return map to $S^2$ with no hyperbolic periodic points, and applies [AFLXZ20, Theorem C and Lemma 3.1] to obtain near-periods $T = q A_1$ where $\|\varphi_{\alpha_W}^T - \operatorname{id}\|_{C^{k+4}}$ decays faster than any negative power of $\sup_{[-T, T]} \|\varphi_{\alpha_W}^t\|_{C^{k+4}}$. A self-contained Fourier-embedding and averaging lemma (Lemma 3.2) produces smooth Besse contact forms $\beta_k \to \alpha_W$ in $C^\infty$; Gray's stability, the classification of Besse contact $3$-spheres ([MR23], [CGM20]), and a 4D exhaustion using Gromov--McDuff ([Edt24]) and McDuff's connectedness theorem ([McD09], [McD15], [MO15]) (extending [ABE25, Theorem A.3]) yield $\operatorname{int} W \cong \operatorname{int} E(A_1, A_2)$. Theorem 3 straightens and Floquet-linearizes both prime orbits, applies [FK09, Corollary 1] to the return map on $\mathbb{T} \times [0, 1]$, flattens the conjugacy at both ends via formal jets and Borel's lemma, and builds a strict contactomorphism. Theorem 4 cuts off the $2$-homogeneous Hamiltonian of each step's homogeneous lift in nested shells.

## Files

- `proof.md` — full statements, proofs, prior-art comparison, open cases, and references.
- `verify.py` — standalone offline exact/symbolic check of algebraic, differential-form, exponent, and numerical-inequality steps (Python 3 + SymPy; does not verify cited external theorems).
- `check_output.txt` — exact stdout of `verify.py` (no official checking program exists for PC-6267).
- `log.md` — timestamped work log (prior-art searches, source checks, proof revisions, verification runs).
- `issue_draft.md` — draft submission issue for `OpenRSI-Foundation/physics-commons` (with placeholders for the submitter to fill before posting).

## Sources Used

Full bibliographic details, DOIs, and source-inspection disclosures (arXiv LaTeX vs. publisher PDF) are in Section 8.2 of `proof.md`. Key load-bearing sources (all refereed): [AFLXZ20] https://arxiv.org/abs/1509.06906v1 | [CGHHL23] https://arxiv.org/abs/2102.04970v4 | [CGM20] https://arxiv.org/abs/1901.10617v3 | [Edt24] https://arxiv.org/abs/2206.07847v2 | [FH25] https://arxiv.org/abs/2106.12512v3 | [FK09] https://doi.org/10.24033/asens.2093 | [McD09] https://arxiv.org/abs/0801.4665v3 | [McD15] https://arxiv.org/abs/1305.0230v3 | [MO15] https://arxiv.org/abs/1309.6425v2 | [MR23] https://arxiv.org/abs/2012.05389v2

Problem source and context: [CGG24] https://arxiv.org/abs/2410.13093v4 | [ABE25] https://arxiv.org/abs/2312.07363v1 | [BZ25] https://arxiv.org/abs/2301.04486v2 | [CGG26] https://arxiv.org/abs/2611.17542v1 | [CGGM26] https://arxiv.org/abs/2605.25965v1 | [Eli92] https://doi.org/10.5802/aif.1288

## Reproduction

Requires Python 3.11+ (for `-P`) with `sympy` installed (no network access). Tested with Python 3.13.18 and SymPy 1.14.0 (about 40 seconds per run, single-threaded; line 1 of `check_output.txt` prints the Python and SymPy versions):

```bash
python3 -W error -I -B verify.py
python3 -W error -I -B -O verify.py
PYTHONHASHSEED=11 python3 -W error -B -s -P -O verify.py
PYTHONHASHSEED=22 python3 -W error -B -s -P -O verify.py
```

All four commands produce output identical to `check_output.txt`.
