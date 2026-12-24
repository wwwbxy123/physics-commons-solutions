# PC-2858: Uniqueness of the Entropy-Maximizing Measure for Birational Surface Maps

- **Problem:** PC-2858 (PC-002858) — https://openrsi.foundation/openrsi-physics/#commons/p/PC-2858
- **Claim:** `partial result`
- **Verification mode:** Expert (no official checking program for this problem)

## Summary of Results

Let $X$ be a smooth connected complex projective surface and $f : X \dashrightarrow X$ a birational self-map with first dynamical degree $\lambda = \lambda_1(f) > 1$. Set $\psi_I(x) := \log(2 + \log^+(1 / d(x, I)))$ for a finite subset $I \subset X$. All results below are proved **unconditionally** in `proof.md`, without invoking the unrefereed 2026 preprints [LZ26] (arXiv:2610.28617) or [Li26] (arXiv:2611.32875), and without Pesin theory, symbolic coding, periodic-point counting, or Yomdin's theorem.

1. **Proposition 1.1 (Reductions and adaptedness equivalence):** Every measure in $\mathcal{M}_{\max}(X, f)$ charges no proper Zariski-closed set, so $\mathcal{M}_{\max}(X, f)$ is canonically birationally invariant. If $X$ is non-rational or $f$ is birationally conjugate to a holomorphic automorphism (in particular if $I(f) = \emptyset$ or $I(f^{-1}) = \emptyset$), then $|\mathcal{M}_{\max}(X, f)| = 1$ (via [DDG10a] and [dTD12]). For every $f$-invariant $\nu$ supported on $X_0$, adaptedness for $f$ (against $I(f) \cup C(f)$), integrability of $\log^+(1/d(\cdot, I(f) \cup I(f^{-1})))$, and adaptedness for $f^{-1}$ (against $I(f^{-1}) \cup C(f^{-1})$) are equivalent.
2. **Theorem A (All Bedford–Diller maps; no spurious-point exclusion needed):** If $(X, f)$ is algebraically stable and satisfies $\sum_{j \ge 0} \lambda^{-j} \log^+(1/d(f^j(I(f^{-1})), I(f))) < \infty$ (shown in Lemma 2.6 to be equivalent to the symmetric condition for $f^{-1}$ without excluding spurious indeterminacy points), then $T^+_s \wedge T^-_r$ converges weakly to the mixing, adapted Green measure $\mu = T^+ \wedge T^-$ of entropy $\log \lambda$, and:
   - for every ergodic $f$-invariant $\nu \ne \mu$ with $\nu(X_0) = 1$ and $g \in \{f, f^{-1}\}$, the finite-scale Katok entropy satisfies $\overline{h}_\nu(g, \delta; 3/4) \le \log \lambda - \frac{\log \lambda}{100 \log\log(1/\delta)}$ for all sufficiently small $\delta > 0$;
   - $\mu$ is the unique measure in $\mathcal{M}_{\max}(X, f)$ satisfying, for either $I = I(f)$ or $I = I(f^{-1})$, $\liminf_{t \to \infty} t \, \nu(B(I, e^{-t})) = 0$ and $\int_X \psi_I^2 \, d\nu < \infty$. In particular, this includes all adapted measures (and strictly non-adapted tails such as $O(1/(t \log t))$).
   - **Corollary 1.2:** By [JR18, Theorem A], every $(X, f)$ defined over a number field admits a birationally conjugate smooth projective model $(Y, f_Y)$ to which Theorem A applies.
3. **Theorem B (Unrestricted uniqueness under one-sided uniform separation):** If $(X, f)$ is algebraically stable and either $\inf_{j \ge 0} d(f^j(I(f^{-1})), I(f)) > 0$ or $\inf_{j \ge 0} d(f^{-j}(I(f)), I(f^{-1})) > 0$, then $\mathcal{M}_{\max}(X, f) = \{\mu\}$ among **all** $f$-invariant Borel probability measures (no adaptedness or integrability assumption), and likewise on every birationally conjugate model. Moreover, every $\nu \in \mathcal{M}_{\max}(X, f)$ satisfies a stretched-exponential tail $\le C \exp(-c \sqrt{t})$ on $B(I(f), e^{-t})$ (resp. $B(I(f^{-1}), e^{-t})$), and a polynomial tail $\nu(B(I(f) \cup C(f) \cup I(f^{-1}) \cup C(f^{-1}), \rho)) \le C \rho^\alpha$ when both inequalities hold.
4. **Theorem C (Stretched-exponential avoidance):** If $d(f^j(p), I(f)) \ge \exp(-C_0 (j+1)^A)$ for all $p \in I(f^{-1})$ and $j \ge 0$ (some $C_0 > 0, A \ge 0$), then $\sup_{r, q \ge 0} \int_{B(I, e^{-t})} T^-_r \wedge T^+_q \le C_B \exp(-c_B t^\gamma)$ ($\gamma = (A+1)^{-1}$ for $I = I(f^{-1})$, $\gamma = (A+2)^{-1}$ for $I = I(f)$), and $\mu$ is the unique measure in $\mathcal{M}_{\max}(X, f)$ with $\int_X \psi_I^2 \, d\nu < \infty$ for either $I = I(f)$ or $I = I(f^{-1})$. If in addition every $p \in I(f^{-1})$ either lies in the basin of an attracting periodic orbit of $f$ in $X \setminus I(f)$ or satisfies $d(f^j(p), p) \ge \exp(-\exp(C_1 j^\theta))$ for all $j \ge 1$ (some $\theta \in (0, 1/2)$) — or the symmetric condition holds for $I(f)$ and $f^{-1}$ — then $\mathcal{M}_{\max}(X, f) = \{\mu\}$ with **no** assumption on candidate measures.
5. **Corollary 1.3 (Explicit families on $\mathbb{P}^2$):** Unrestricted uniqueness holds for all Dinh–Sibony regular birational maps of $\mathbb{P}^2$ (including Hénon-type polynomial automorphisms of $\mathbb{C}^2$); Favre's family $f_a([x:y:t]) = [y^2 : a y^2 + t^2 - xy : yt]$ for all $a \in \mathbb{C} \setminus (-2, 2)$ (including the parabolic non-separating cases $a = \pm 2$) and for $a = 2\cos(\pi\theta)$ with $\theta \in \mathbb{R} \setminus \mathbb{Q}$ outside a Hausdorff-dimension-$0$ set (where $\mathcal{I}_{f_a} = \mathcal{I}_{f_a^{-1}}$ is a full real projective line); the two-sided super-saddle map $f_{\mathrm{ss}}([x:y:t]) = [y^2 : 2yt : t^2 - xy]$ (where both indeterminacy points are periodic with eigenvalues $\{0, 2\}$ and $\{0, -2\}$); and the Diller–Guedj family $f_{i, -s e^{2\pi i \theta}, i/s}$ ($s > 1$) for odd-denominator rationals and stretched-exponentially non-Liouville irrationals.
6. **Proposition 1.4 (Non-adapted MME complement; after [DG09], [DDG11], [DDG10b]):** For the explicit Liouville parameter $\theta_* = \sum_{j=1}^\infty (2 M_j)^{-1}$ ($M_1 = 2$, $M_{k+1} = 2 M_k^2 \cdot 2^{2^{3 M_k / 2}}$), the Diller–Guedj map $f_{i, -s e^{2\pi i \theta_*}, i/s}$ ($s > 1$) has a mixing Green measure of entropy $\log 2$ that is **not** adapted. This shows the full problem cannot be resolved by proving every measure of maximal entropy is adapted.

Full uniqueness remains open for general Bedford–Diller maps violating stretched-exponential avoidance, for stretched-exponential maps with extreme self-return or mixed non-attracting periodic and recurrent indeterminacy points, and for maps violating the Bedford–Diller condition (see `proof.md`, §6).

## Method

1. **Two-sided decoupling and dyadic bootstrap (`proof.md`, §3):** Using the blow-up diagonal kernel on $X \times X$ from [DS10] dominated in both signs by a single positive $(1,1)$-kernel $W$, together with an $\mathbb{R}^4$ Newtonian bound and uniform energy estimates (Lemma 3.2), we prove exponential decoupling of products $\Phi_A \Phi_B$ of smooth $[0,1]$-valued observables with error $C_D K_\phi \lambda^{-m/2}$ independent of $|A|$ and $|B|$. Iterating on dyadic sparse sets $S_k$ of size $2^k$ and applying Gromov–Lelong gives the $c_0 / \log\log(1/\delta)$ finite-scale entropy deficit.
2. **Smooth $dd^c$ volume propagation (`proof.md`, §4):** Lemma 4.1 propagates volume bounds along iterated graphs using localized smooth quasi-potentials on good blocks and single exterior cutoffs around $I(g)$ on bad steps, avoiding box subdivision and reducing the per-visit entropy cost to $O(\log\log(1/\rho))$. Combining this with Theorem A(1) yields Theorem A(2), Theorem B (via $m$-separated visits inside $X \setminus \mathcal{I}_f$), and Theorem C (via a uniform tail bound for $T^-_r \wedge T^+_q$ and Kac-type orbit disjointness).

## Files in This Package

- `proof.md` — Complete analytical proofs, open-case discussion, and full bibliography with URLs, DOIs, and source-inspection disclosures.
- `verify.py` — Standalone offline exact-arithmetic and symbolic verifier (Python standard library + `sympy`).
- `check_output.txt` — Exact stdout/stderr from running `verify.py` (verified byte-identical across four clean-directory invocations).
- `log.md` — Timestamped (UTC) research, prior-art, and verification log.
- `issue_draft.md` — Draft submission issue for OpenRSI Physics Commons.

## What `verify.py` Checks vs. What Is Proved Analytically

`proof.md` is a purely analytical proof; `verify.py` does **not** formally certify the infinite-dimensional analysis, measure theory, or pluripotential-theoretic arguments (those are proved in `proof.md`). Instead, `verify.py` independently checks in exact integer/rational arithmetic (`int`, `fractions.Fraction`) and exact symbolic algebra (`sympy`, with no user-level floating-point literals, `float()` calls, `math` imports, `evalf` calls, or `assert` statements; note we do not assert that SymPy internals never invoke floating-point helpers):
- the exterior-algebra $dd^c$ identities (including $dd^c(du \wedge d^c u) = -(dd^c u)^2$), $\mathbb{C}^2$/$\mathbb{R}^4$ volume and Newtonian-kernel normalizations, $\log\log$-cutoff identity, and diagonal-kernel decomposition;
- the Hermitian sum-of-squares bounds, localized-potential Hessian Lagrange identity, cohomology normalization, Poisson-kernel lower bound $4/27$, and finite geometric/double-sum identities;
- exact rational Taylor bounds on $e$, the dyadic bootstrap recurrence ($a_k, m_k, L_k, N_k$, $2 N_k \le N_{k+1} \le 3 N_k$, explicit $k_0$, $S_k$ gaps and shift windows, $c_0 = \log\lambda / 100$), generating-function telescoping sum, entropy budgets, binomial Chernoff bounds, and 308,469 exhaustive instances of the Theorem B interval-counting inequality ($n \le 12$, $m \le 4$);
- the birational inverses, Jacobian determinants, base loci, orbit induction steps, disjointness factorizations, and fixed/periodic-point differentials for $f_a$, $f_{\mathrm{ss}}$, and $f_{abc}$;
- the exact values $M_1 = 2$, $M_2 = 2048$, $\log_2 M_3 = 23 + 2^{3072}$, inductive bound $3 + 4m \le 8^m$, and modular non-congruence checks for $\theta_*$ (including all $0 \le n < 2048$ on $(M_1, M_2)$).

## Reproduction

Requires Python 3 (Python 3.11+ for the `-P` flag; tested with Python 3.13.18) and `sympy` (tested with SymPy 1.14.0). Run from a directory containing `verify.py`:

```bash
python3 -W error -I -B verify.py
python3 -W error -I -B -O verify.py
PYTHONHASHSEED=11 python3 -W error -B -s -P -O verify.py
PYTHONHASHSEED=22 python3 -W error -B -s -P -O verify.py
```

All four runs exit with status `0` and produce output byte-identical to `check_output.txt` (`ALL 313181 CHECKS PASSED`).

## Key Sources

Full bibliographic details and inspection notes appear in `proof.md`, §7. Primary sources relied on in the proofs:

- [BD05] https://arxiv.org/abs/math/0310002
- [DDG10a] https://arxiv.org/abs/0803.0955
- [DDG10b] https://www.numdam.org/item/ASENS_2010_4_43_2_235_0.pdf
- [DDG11] https://arxiv.org/abs/0805.3842
- [DG09] https://arxiv.org/abs/math/0601216
- [DS05a] https://arxiv.org/abs/math/0406367
- [DS05c] https://arxiv.org/abs/math/0303271
- [DS10] https://arxiv.org/abs/0804.0860
- [dTD12] https://arxiv.org/abs/1009.5796
- [Duj06] https://arxiv.org/abs/math/0409557
- [JR18] https://arxiv.org/abs/1505.03559
