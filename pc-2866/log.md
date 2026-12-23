# Work Log — PC-2866

Date: 2026-12-23 (all times UTC).
Problem: PC-2866 (`PC-002866`), *Wandering Fatou components over an attracting base point of a regular polynomial skew product* — https://openrsi.foundation/openrsi-physics/#commons/p/PC-2866

## 1. Prior-Art and Collision Checks (2026-12-23, 21:05–22:15 UTC)

- **Physics Commons accepted contributions** — https://openrsi.foundation/openrsi-physics/data/commons_contributions.json — HTTP HEAD at `2026-12-23T21:05:20Z` returned 200, `content-length: 14508122`, `last-modified: Wed, 23 Dec 2026 19:10:39 GMT` (714 problems, 3,227 solutions, 7 revisions, 1 review, 14 activity entries). 0 matches for `\bPC-0*2866\b`, `2209.01715`, `1909.06084`, `1802.05972`, `1405.1340`, `wandering fatou`, `wandering domain`, `skew product`.
- **GitHub issues (`OpenRSI-Foundation/physics-commons`, read-only, `--state all`):** 0 matches for `"PC-2866" OR "PC-002866"`, `"2209.01715"`, `"1909.06084"`, `"1405.1340"`, `"wandering Fatou"`, and `"skew product" wandering`.
- **arXiv searches (21:07–21:28 UTC):** phrase queries `"skew product" wandering` (23), `"skew products" Fatou` (23), `"wandering domain" "skew product"` (12), `"polynomial skew product"` (25); author queries (`size=25`) for Zhuchao Ji (20), Weixiao Shen (25), Zihao Ye (25), Han Peters (25), Matthieu Astorg (16), Fabrizio Bianchi (25), Boc Thaler (14), Romain Dujardin (25), Jasmin Raissy (25), and Liz Vivas (19). Inspected abstracts of 2025–2026 candidates `2610.16583`, `2609.30067`, `2609.23834`, `2609.28279`, `2609.11075`, `2604.04881`, `2603.26202`, `2603.27686`, `2601.16311`, `2511.21324`, `2611.18917`, and `2610.19812` (plus full TeX of `2609.23834` and the skew-product section of `2609.30067`, which treats elliptic/Siegel bases with an invariant measure and explicitly notes that attracting bases are a different regime). None solves or overlaps Theorem A.
- **Other preprint/result registries (21:05–21:08 UTC):**
  - Palomar (`trust=all`, `recent.json` plus `wandering Fatou`, `wandering domain`, `skew product`): 0 relevant attracting-base skew-product entries (2 unrelated 1D Lean formalizations, 6 unrelated skew-product entries).
  - Zenodo: `wandering AND skew AND product` (0), `Fatou AND skew AND product` (0), `"PC-2866"` (0), `"2209.01715" OR "1909.06084"` (0), `wandering AND polynomial AND attracting` (1 unrelated, record 24739733).
  - LeftToSolve: `wandering Fatou` (1 unrelated, `arxiv-2102.02195`), `skew product` (29 titles checked, 0 relevant).
  - Hexagon public search: 0 works for `wandering Fatou`, `skew product`, `wandering domain`.
  - aiXiv public search: `wandering skew product` and `wandering domain attracting` returned only the September 2026 1D/elliptic hyperbolic-area cluster (`aiXiv:2609.02957`, `aiXiv:2609.02718`, `aiXiv:2609.02866`, `aiXiv:2609.02927`); no attracting-base skew-product results.
  - AIRR index snapshot and mathpreprints.org index plus live sitemap (420 URLs; checked updated entry `SGXOC.NZFHS`, unrelated, and all 10 `wandering` hits, all arithmetic dynamics): 0 relevant hits.
  - Semantic Scholar citation API returned HTTP 429 for `2209.01715`, `1909.06084`, and `1802.05972` (not bypassed); relied on arXiv, Crossref, and web searches instead.
- **Crossref metadata and `filter=updates:` checks (all returned `total-results: 0`):** `10.4171/CMH/606`, `10.1007/s12220-018-00127-6`, `10.1093/imrn/rnac004`, `10.1007/s12220-017-9811-6`, `10.1007/s00209-015-1600-y`, `10.1007/s00222-015-0637-1`, `10.4007/annals.2016.184.1.2`, `10.2307/1971308`, `10.4171/ICM2022/60`. Note: for `10.2307/1971308` (Sullivan 1985), Crossref lists issue 2 while Ji–Shen [1, ref. 24] lists issue 3; `proof.md` cites volume 122 (1985), pp. 401–418 without an issue number. An attempted fetch of the AMS publisher PDF for Bergweiler (1993, `10.1090/S0273-0979-1993-00432-4`) returned HTTP 403 and was not bypassed or cited; Milnor's `arXiv:math/9201272v1` PDF was opened instead.

## 2. Primary Sources Inspected

- Ji–Shen (2026), published PDF (40 pp., https://ems.press/content/serial-article-files/52483 — including visual inspection of pp. 301–302 for Section 6 and equation (6.2)) and `arXiv:2209.01715v2` TeX. Confirmed Section 6 is conjectural only, prints $\log \lambda$ in (1), and prints $G(c) + \sum_{i=1}^{+\infty} \lambda^i G(f_0^i(c)) / (f_0^i)'(c) \ne 0$ in (6.2).
- Ji (2020), `arXiv:1802.05972v2` TeX (Main Theorem, small-multiplier regime $0 < |\lambda| < \lambda_0(f)$).
- Ji (2023), `arXiv:1909.06084v5` TeX (Main Theorem, Definitions 2.5–2.10, Proposition 2.7, Appendix A).
- Peters–Smit (2018), `arXiv:1508.06605v1` TeX (Theorem 1, subhyperbolic fibers).
- Levin–Przytycki–Shen (2016), `arXiv:1304.6178v3` TeX (full text; context for the 1D pullback-telescoping argument).
- Milnor (1990), `arXiv:math/9201272v1` PDF (Theorems 6.1, 7.2, 13.1, 13.5, 14.4, A.6, A.7, Corollaries 7.4–7.5, Lemma 17.1).
- Abstracts and Crossref metadata only: Peters–Vivas (`arXiv:1405.1340v1`), Astorg–Buff–Dujardin–Peters–Raissy (`arXiv:1411.1188v2`), Dujardin (`arXiv:2109.04185v2`). Crossref metadata only: Sullivan (1985, `10.2307/1971308`).

## 3. Proof Development and Approaches Tested

1. **Hyperbolic-area method (not pursued):** Checked whether the 2026 hyperbolic-area argument (`2609.23834`, `2609.30067`) adapts to an attracting base. It did not carry over directly because the punctured disk has no finite $\lambda$-invariant measure and forward vertical slices sit in distinct fibers and need not be disjoint in $w$.
2. **Bicritical bouncing counterexample test (no counterexample found):** Tested trapping a 2D bidisk $B(z_0, \varepsilon |z_0|) \times B(w_0, \sigma_0)$ by bouncing between two critical points $c_1, c_2 \in J(f_0)$ and canceling the 1D offset with the $O(|z_{n_k}|)$ perturbation. Varying $z$ across the bidisk leaves a residual of size $\ge \varepsilon |\eta_k|$, forcing a shrinking scale that traps a ball around $c_1$ under a return iterate of $f_0$ in the naive regime, incompatible with $c_1 \in J(f_0)$.
3. **Unrestricted multicritical (no slow recurrence) via holomorphic motions (set aside):** Two obstructions remained: (a) controlling higher-order cancellations when $\eta_0'(0) = 0$ and the Perron series need not converge without slow recurrence, and (b) ruling out positive-area compact subsets of $J(f_0)$ folded infinitely often when $\operatorname{area}(J(f_0)) > 0$.
4. **Slowly recurrent multicritical proof — Theorem A (completed):** Combined a Puiseux lift, self-contained bulging (including explicit parabolic petals and Cesàro capture using $\zeta_k = u_k^{-\nu}$ directly), a self-contained 1D multicritical derivative bound (Theorem 3.2), DAG-weighted free-period entry (Lemma 3.4), multicritical binding (Section 4), Perron stable manifolds in the $\rho = |\lambda|^{1/2}$-weighted Banach space (Lemma 5.1), exact telescoping of $\eta_n'/D_n$ for arbitrary contact order $k \ge 1$ or $\eta_0 \equiv 0$ (Lemma 5.3), and inductive disk shadowing (Section 6).
   - *Technical fixes caught during drafting:*
     - A naive free-period factor $\kappa(\delta_0) \sim \delta_0^{Kd}$ is too weak to cancel $1/\delta_0$ from the bound period; fixed by pulling back $B(f_0^T(w_0), \delta(c_*)^{1/2})$ with DAG-weighted $\delta(c) = \delta_0^{a(c)}$ ($B_* = 3 d^{R_*}$).
     - Critical-to-critical hits during a bound period and differing weights $b(c)$ in $E_{m, l}$ were handled via $b(c) = (2 M_*)^{h(c)}$ and canceling $|w_n - c_0|$ against $c'/|w_n - c_0|$ in Theorem 4.3(2).
     - In Lemma 5.3, $|s_n'/D_n|$ is not small for $n < j_0$; fixed by using $\eta_n'$ with $\epsilon_k = 1/(100 k)$ to rule out binding failure at $n < j_0$.
     - In Theorem 4.3, accounted for the factor $3/2$ in $|w_{t_u} - c_u| < \frac{3}{2}\delta(c_u)$ ($24 R_1$ instead of $16 R_1$).
     - In Lemma 6.1, tightened the $J(f_0)$-proximity threshold from $\epsilon_0 / 4$ to $\epsilon_0 / (2M)$ so that $\operatorname{dist}(f_0^t(y), J(f_0)) < \epsilon_0$ holds at the stopping step $t$.
     - In Lemma 6.2, applied Rouché directly on the disks $B(0, 5s/8)$ (so $1/4 + 5/8 = 7/8 < 1$ strictly) and $B(u, s/(40 m))$ in the local coordinate $\phi_{c_*, j}$.
     - For $K = 0$, changed $\beta$ from $\Lambda / 3$ (non-strict $\beta(M_* + 2) = \Lambda$) to $\Lambda / 4$ with $\gamma = \Lambda / 8$ (strict $3\Lambda / 4 < \Lambda$).
     - In Section 6.2, renamed the shadowing radii to $\varrho_m$ to avoid colliding with $\delta_0$ from Lemma 6.2 and $r_0$ from Section 1.5.
     - In Proposition 2.1 Case 3, simplified capture by applying the $z = 0$ Taylor bound directly to $\zeta_k = u_k^{-\nu}$ and selecting the unique $j$ with $u_k \in S_j$ once $\operatorname{Re}\zeta_k > 0$.
     - Noted the distinction between $\operatorname{Crit}'(f_0) \cap \bigcup_c \omega(c) = \emptyset$ and semi-hyperbolicity ($c \notin \omega(c)$) when $K \ge 2$.
5. **Explicit examples (Section 7):** Constructed four rational/integer-coefficient families with parabolic fixed point at $0$: $w(w-1)^2$ (Examples 1a–1c), $w(w+1)^3$ (Examples 2a–2b), $w(w-1)^2(1+12w+4w^2)$ (Example 3, $c_1 = 1/2 \mapsto c_2 = 1 \mapsto 0$), and $w^3 + w$ (Example 4, $K = 0$, $\nu = 2$).

## 4. Verification Runs

- Standalone exact-arithmetic script `verify.py` (Python 3.13.18, `fractions.Fraction` and `int` only, zero floating-point arithmetic, zero external dependencies) run in a clean directory containing only `verify.py` with `env -i` under:
  - `python3 -W error -I -B verify.py`
  - `python3 -W error -I -B -O verify.py`
  - `python3 -W default -I -B -O verify.py`
  - `PYTHONHASHSEED=11 python3 -W error -B -s -P -O verify.py`
  - `PYTHONHASHSEED=22 python3 -W error -B -s -P -O verify.py`
- Result (`2026-12-23T23:00:49Z`): 2,676 checks passed (Suite 1: 1,489; Suite 2: 738; Suite 3: 314; Suite 4: 135), empty stderr, all five outputs byte-identical to `check_output.txt`.
- AST audit of `verify.py` (`2026-12-23T23:00:49Z`): 0 float/complex literals, 0 true-division (`ast.Div`) nodes, 0 `ast.Assert` nodes, single import `from fractions import Fraction`.
- Mutation tests (`2026-12-23T23:00:49Z`, run under `-W error -I -B -O` on scratch copies): 10/10 killed with `RuntimeError` (covering `alpha_0` denominator, `K = 0` `beta`, `tau_1`, parabolic petal `M_0`, telescoping sign, contact-series index shift, Example 1a sign, Example 2b coefficient, Example 3 quadratic coefficient, and `require()` non-bool guard).
- Pre-freeze collision re-check (`2026-12-23T23:00:49Z`–`2026-12-23T23:01:51Z`): live `commons_contributions.json` had updated (`last-modified: Wed, 23 Dec 2026 21:46:56 GMT`, `etag: "6b2c4150-dfdf11"`, 14,671,633 bytes; 715 problems, 3,283 solutions, 7 revisions, 1 review, 14 activity entries); downloaded and scanned, 0 matches for `\bPC-0*2866\b`, `2209.01715`, `1909.06084`, `1802.05972`, `1405.1340`, `wandering fatou`, `wandering domain`, and `skew product`. Read-only `gh issue list --state all` returned 0 matches for `"PC-2866" OR "PC-002866"` and `"2209.01715"`.
