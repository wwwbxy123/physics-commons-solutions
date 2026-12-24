# PC-10287: Critical Coupling Threshold for Planar Wilson-Loop Surface Sums in Large-$N$ Lattice Yang–Mills

- **Problem:** PC-10287 (`PC-010287`), https://openrsi.foundation/openrsi-physics/#commons/p/PC-10287
- **Claim:** `partial result` (no official checking program; expert verification)
- **Scope:** Real coupling $\beta \in \mathbb{R}$, gauge group $U(N)$ on $\mathbb{Z}^d$ ($d \ge 2$) with action $\prod_{p \in P_\Lambda} \exp(\beta N \operatorname{Tr} Q_p)$ (both orientations in $P_\Lambda$, so $2\beta N \operatorname{Re}\operatorname{Tr} Q_p$ per unoriented plaquette), and arbitrary increasing exhaustions $\Lambda_N \uparrow \mathbb{Z}^d$ of finite subgraphs (or induced subgraphs of finite vertex subsets).

## Summary of Results

We separate three convergence thresholds for the planar surface sum $\phi_\beta(\ell) = \sum_K \phi_\beta^K(\ell)$, $\phi_\beta^K(\ell) = c(\ell, K) \beta^{|K|}$, $c(\ell, K) = \sum_{M \in \mathcal{NPM}(\ell, K)} w_\infty(M)$: (A) the ungrouped double sum ($R_A(d), \beta^*_A(d)$), (B) the iterated $K$-sum ($R_B(d), \beta^*(d) := \beta^*_B(d)$, matching the exact definition of Borga–Cao–Shogren-Knaak, arXiv:2411.11676v2, Theorem 3.4), and (C) the grouped area power series $\sum_{A \ge 0} a_A(\ell) \beta^A$ ($R_C(d), \beta^*_C(d)$). Every proof is free of unrefereed premises: the only external theorems invoked are Hiai–Petz (2000, Theorem, p. 73) and Collins–Śniady (2006, Corollary 2.4 and Proposition 2.6).

- **Theorem 1 (Self-contained fixed-$K$ MLE and Taylor coefficients, $d \ge 2$):** Re-proves the fixed-$K$ single-location master loop equation for $c(\ell, K)$ and proves $c(\ell, K) = \lim_{N \to \infty} [\boldsymbol{\beta}^K] \phi_{\Lambda, N, \boldsymbol{\beta}}(\ell)$ for arbitrary complex per-plaquette couplings on any finite $\Lambda$ containing $\ell$ and $\operatorname{supp}(K)$.
- **Theorem 2 (Explicit lower bounds, $d \ge 2$; also for $\beta_{p^{-1}} = \overline{\beta_p}$):** Via exact rational/integer certificates in `verify.py`, $b_{\mathrm{lb}}(2) = 1/12$, $\beta^*(3) \ge 53/1000$, $\beta^*(4) \ge 19/500$, $\beta^*(5) \ge 3/100$, $\beta^*(d) \ge 53/(500(d-1)) > 1/(10(d-1))$ for all $d \ge 3$, $\beta^*(d) \ge 1/(9(d-1))$ for all $d \ge 4$, $\beta^*(d) \ge 27/(200(d-1))$ for all $d \ge 10$, and $\beta^*(d) \ge 37/(250(d-1))$ for all $d \ge 100$.
- **Theorem 3 and Corollary 3.1 (Part (i), $d = 2$):** Re-proves finite truncation of $c(\ell, K)$ ($R_B(2) = R_C(2) = \infty$), gives the exact free-product Gross–Witten–Wadia limit for all $\beta \in \mathbb{R}$ and all exhaustions (including holes), and proves $\beta^*(2) = \beta^*_B(2) = \beta^*_C(2) = 1/2$, attained at $|\beta| = 1/2$ and failing for every real $|\beta| > 1/2$ along every exhaustion. For every simple loop of area $a \ge 1$ and every $|\beta| > 1/2$, $\phi_\beta(\ell) = \beta^a \ne (\operatorname{sgn}(\beta)(1 - 1/(4|\beta|)))^a$, refuting the candidate large-loop threshold $1$ of arXiv:2508.13827v2 Remark 1.19 for every length or area cutoff, while for $a \ge 2$ the formal Fourier series $f_{a, \beta}$ has exact convergence radius $\rho_a = (a-1)^{(a-1)/a}/a \to 1$ (with $\rho_2 = 1/2$).
- **Theorem 4 (Part (ii), chiral single-cube upper bound, $d \ge 3$):** Computes the exact large-$n$ chiral $a$-face sphere coefficients $c_{a, k} = \frac{a-2}{k(ak-2)}(a-1)^{k-1}\binom{ak-2}{k-1}$ ($a \ge 3$) via a Hankel–Toda identity and Lagrange inversion. On a unit $3$-cube ($a = 6$), this gives $c(p_1, K_k) = \frac{2 \cdot 5^{k-1}}{k(3k-1)}\binom{6k-2}{k-1}$ and hence $\beta^*_A(d) \le \beta^*(d) \le R_B(d) \le 5^{2/3}/6 < 1/2$ (with $5^{2/3}/6 \in (0.4873362897, 0.4873362898)$) for all $d \ge 3$. Thus $\beta^*(d) \ne 1/2$ for all $d \ge 3$.
- **Theorem 5 (Directed $3$-cube walks, $d \ge 3$):** Constructs $(d-2)(3(d-2))^{m-1}$ distinct assignments $K$ of area $4m+1$ with $|\mathcal{NPM}(p_0, K)| = 1$ and $c(p_0, K) = 1$, giving $\beta^*(d) \le R_B(d) \le (3(d-2))^{-1/4}$ (diverging at the endpoint), strictly beating $5^{2/3}/6$ for all $d \ge 8$.
- **Theorem 6 (Ungrouped double-sum radius, $d \ge 2$):** Proves $(380\sqrt{2(d-1)})^{-1} \le R_A(d) \le \min((71 - 17\sqrt{17})/8, R_B(d))$, with $(71 - 17\sqrt{17})/8 \in (0.1134005455, 0.1134005456)$. Hence $\beta^*_A(2) = R_A(2) < 1/2 = \beta^*_B(2)$, $\beta^*_A(d) \ge 37/(250(d-1))$ for $d \ge 6327$, and for every plaquette $p_0$ the double sum is at most $5244\,b$ for $0 \le b \le (380\sqrt{2(d-1)})^{-1}$.
- **Theorem 7 and Corollary 7.1 (Gibbs variational bounds and $\Theta(1/d)$ scaling, $d \ge 3$):** Using translated-cube exhaustions, proves $\beta^*_C(d) \le 1$ (failing at $\beta = 1$) for all $d \ge 3$, $\limsup_{d \to \infty} d\,\beta^*_C(d) \le c_{\mathrm{MF}} := \min_{h \ge 1/2} (1/4 + \frac{1}{2}\log(2h))/(1 - 1/(4h))^4 \in (1.6050695880, 1.6050695881)$, and for all $d \ge 834{,}633$, $\beta^*_A(d) = \beta^*_B(d) = \beta^*_C(d) \le 169/(100(d-1)) < 17/(10(d-1)) \le (380\sqrt{2(d-1)})^{-1} \le R_A(d)$. Thus $37/250 \le \liminf_{d\to\infty} d\,\beta^*_X(d) \le \limsup_{d\to\infty} d\,\beta^*_X(d) \le c_{\mathrm{MF}}$ for $X \in \{A, B, C\}$.

**Why `partial result`:** Both Part (i) and the bounds-and-decision clause of Part (ii) are proved for real $\beta$ under the exact Theorem 3.4 definition $\beta^*(d) = \beta^*_B(d)$ (and under $\beta^*_A(d)$), while the exact value of $\beta^*(d)$ for $d \ge 3$, whether $\beta^*_C(d) < 1/2$ for $3 \le d \le 834{,}632$, the exact values of $R_A(d)$ and $R_B(d)$ ($d \ge 3$) and $R_A(2)$, centered-box exhaustions in Theorem 7, and non-real $\beta$ remain open.

## Files

- `proof.md` — complete, self-contained proof, per-theorem prior-art comparison table (Section 1.3), and bibliography.
- `verify.py` — standalone offline verifier using exact `int`/`Fraction`, SymPy, and 256-bit `python-flint` `arb` ball arithmetic (no float literals, no `float()`, no `assert`).
- `check_output.txt` — exact stdout captured from running `verify.py` (1,693,463 checks passed, 0 bytes stderr).
- `log.md` — UTC-timestamped work log (literature checks, attempts, errors, fixes, and verification).
- `issue_draft.md` — draft submission issue for `OpenRSI-Foundation/physics-commons` (not posted; placeholders and unchecked consent boxes left for the submitter).

## Primary Sources

Full references (including exact URLs, DOIs, and separation of opened sources from unopened bibliographic classics) are in `proof.md` and `issue_draft.md`. The problem is defined in Borga, Cao, and Shogren-Knaak, arXiv:2411.11676v2 and arXiv:2508.13827v2 (both unrefereed, not used as premises). The only external theorem premises are Hiai and Petz, *Ann. Inst. H. Poincaré Probab. Statist.* 36(1) (2000), 71–85 (`10.1016/S0246-0203(00)00116-3`), and Collins and Śniady, *Commun. Math. Phys.* 264(3) (2006), 773–795 (`10.1007/s00220-006-1554-3`, arXiv:math-ph/0402073v1).

## Reproduction

Requires Python 3.13 (tested with 3.13.18), `sympy` (1.14.0), and `python-flint` (0.9.0). From a directory containing `verify.py` (single-threaded, offline, about 11 s, under 1.5 GiB virtual memory):

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  python3 -W error -I -B verify.py > out.txt
diff -u check_output.txt out.txt
```
