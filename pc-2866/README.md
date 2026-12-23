# PC-2866: No Wandering Fatou Components for Slowly Recurrent Multicritical Attracting Polynomial Skew Products

- **Problem:** PC-2866 (`PC-002866`), *Wandering Fatou components over an attracting base point of a regular polynomial skew product* — https://openrsi.foundation/openrsi-physics/#commons/p/PC-2866
- **Claim:** `partial result`
- **Verification mode:** `expert` (no official checking program for this problem)

## Summary of Result

Let $F(z, w) = (p(z), q(z, w))$ be a polynomial map of $\mathbb{C}^2$ of degree $d \ge 2$ extending holomorphically to $\mathbb{CP}^2$, with $p(0) = 0$ and $0 < |\lambda_{\mathrm{orig}}| < 1$ ($\lambda_{\mathrm{orig}} = p'(0)$). Let $f_0(w) = q(0, w)$, $\operatorname{Crit}'(f_0) = \operatorname{Crit}(f_0) \cap J(f_0)$, $K = \#\operatorname{Crit}'(f_0)$, and $\mathcal{B}_0 = \{z \in \mathbb{C} : p^n(z) \to 0\}$.

**Theorem A** (`proof.md`, Section 1.1) proves that if either $K = 0$, or $K \ge 1$ and every $c \in \operatorname{Crit}'(f_0)$ satisfies
$$\liminf_{n \to \infty} \frac{1}{n} \log \operatorname{dist}\bigl(f_0^n(c), \operatorname{Crit}'(f_0)\bigr) > -\alpha_0, \qquad \alpha_0 = \frac{\log(1/|\lambda_{\mathrm{orig}}|)}{256\, L\, K\, d\, A_*\, M_* (M_* + 2)\, B_{\max}},$$
(where $L \ge 1$ is any Puiseux splitting order of $\partial_w q(z, w)$ at $z = 0$, always achievable with $L \mid (d-1)!$; $M_* = d^K$; and $A_*, B_{\max} \ge 1$ are explicit weights from the critical-to-critical partial order, with $A_* = B_{\max} = 1$ when no critical point in $J(f_0)$ maps to another), then every Fatou component of $F$ (in $\mathbb{C}^2$ or $\mathbb{CP}^2$) intersecting $\mathcal{B}_0 \times \mathbb{C}$ eventually maps into a periodic bulging Fatou component of $f_0$ (possibly the basin of infinity). In particular, no wandering Fatou component occurs in $\mathcal{B}_0 \times \mathbb{C}$.

**Corollary B** covers, for every $0 < |\lambda_{\mathrm{orig}}| < 1$ and with no transversality or first-order non-degeneracy assumption on the critical curve: (1) $\operatorname{Crit}(f_0) \subset F(f_0)$; (2) subexponential slow recurrence ($\lim = 0$); (3) $\operatorname{Crit}'(f_0) \cap \bigcup_{c \in \operatorname{Crit}'(f_0)} \omega(c) = \emptyset$ (including all geometrically finite polynomials, strictly extending Peters–Smit 2018 for regular skew products); (4) all weakly regular (WR) polynomials without TCE; and (5) all polynomials with $\chi_+(c) - \chi_-(c) < (m_{\min} - 1)\alpha_0$, in particular whenever $\lim_{n \to \infty} \frac{1}{n}\log |(f_0^n)'(v(c))|$ exists in $\mathbb{R}$ (dropping positivity and absence of parabolic cycles from Ji 2023's Positive Lyapunov condition for the no-wandering conclusion).

**Scope limit:** This does not resolve PC-2866 in full. The problem remains open for non-unicritical maps (outside Ji 2020's small-multiplier regime) having at least one $c \in \operatorname{Crit}'(f_0)$ with $\liminf_{n \to \infty} \frac{1}{n}\log \operatorname{dist}(f_0^n(c), \operatorname{Crit}'(f_0)) \le -\alpha_0$, including the general (fast-recurrent) case of the catalog's bicritical Collet–Eckmann-plus-attracting entry point.

## Method

1. **Reduction and Puiseux lift (Section 1):** Monic scaling, Koenigs linearization of $p$, and a finite branched base cover $z = u^L$ splitting $\partial_w q$ into holomorphic critical branches $\gamma_1, \dots, \gamma_{d-1}$, removing any transversality requirement.
2. **Self-contained bulging (Section 2):** Explicit periodic trapping sets for $A(\infty)$, finite attracting/superattracting basins, parabolic basins (with exponential-in-$\operatorname{Re}\zeta$ horizontal width and capture, without Ueda's theorem), and Siegel disks, using Sullivan's theorem and the classification of periodic Fatou components.
3. **1D multicritical derivative bound and free periods (Section 3):** A self-contained Blaschke–Koebe and pullback-telescoping proof of a multicritical Levin–Przytycki–Shen lower bound, plus a DAG-weighted free-period entry estimate handling critical-to-critical hits.
4. **Multicritical binding (Section 4):** Two-dimensional vertical derivative lower bounds along tame orbits, including cancellation of the initial critical distance at first-entry times.
5. **Perron stable manifolds and slow approach (Section 5):** A Banach contraction constructs a holomorphic stable-manifold graph $s_j(z)$ along each $v(c)$ orbit. Expanding $\eta_0 = \psi - s_0$ handles both $\eta_0 \equiv 0$ and arbitrary finite contact order $k \ge 1$ (removing Ji–Shen's equation (6.2) and noting its one-iterate index shift in Remark 5.2). Exact telescoping of $\eta_n'/D_n$ and Borel–Cantelli yield $\alpha_2$-slow approach for almost every $w$ in almost every fiber.
6. **Disk shadowing (Section 6):** Bloch's covering bound produces a vertical disk of radius $\delta = e^{-\beta n}$ centered at $w_0 \in F(f_0)$ with $|z_0| < \delta^{M_* + 2}$; inductive free- and bound-period shadowing keeps $f_0^j(w_0)$ inside the perturbed image disk until capture by a periodic trapping set.
7. **Explicit examples (Section 7):** Four regular polynomial skew-product families (degrees 3, 4, 5, and 3) with parabolic fixed points, illustrating $\eta_0'(0) = 0$ and the index shift in Ji–Shen (6.2), non-transverse $L = 2$ tangency, $\eta_0 \equiv 0$ and $k = 3$ contact, a critical-to-critical hit ($1/2 \mapsto 1 \mapsto 0$), and $K = 0$ with $\nu = 2$.

## Files

- `proof.md` — Complete, self-contained proof of Theorem A and Corollary B, explicit examples, comparison with prior work, open remainder, and references (with exact access disclosures).
- `verify.py` — Standalone offline exact-arithmetic script (Python standard library `fractions.Fraction` and integers only; no floating-point arithmetic, no third-party dependencies). Checks parameter inequalities, explicit constants, telescoping identities, the contact-series index shift, and all algebraic claims of Examples 1–4. It is not a formalization of the analytic proof.
- `check_output.txt` — Exact stdout of `verify.py` (2,676 checks, Python 3.13.18).
- `log.md` — Work log recording prior-art and collision checks, proof attempts, dead ends, and verification runs.
- `issue_draft.md` — Draft solution issue for `OpenRSI-Foundation/physics-commons` (with placeholders left for the submitter).

## Sources Used

Full bibliographic details and access disclosures are in `proof.md`, Section 9. Key sources:
- Ji and Shen (2026), *Comment. Math. Helv.* 101(2), 265–304 — https://doi.org/10.4171/CMH/606 and https://ems.press/content/serial-article-files/52483 and https://arxiv.org/abs/2209.01715
- Ji (2020), *J. Geom. Anal.* 30(1), 124–152 — https://doi.org/10.1007/s12220-018-00127-6 and https://arxiv.org/abs/1802.05972
- Ji (2023), *IMRN* 2023(10), 8755–8799 — https://doi.org/10.1093/imrn/rnac004 and https://arxiv.org/abs/1909.06084
- Peters and Smit (2018), *J. Geom. Anal.* 28(1), 84–110 — https://doi.org/10.1007/s12220-017-9811-6 and https://arxiv.org/abs/1508.06605
- Levin, Przytycki, and Shen (2016), *Invent. Math.* 205(2), 363–382 — https://doi.org/10.1007/s00222-015-0637-1 and https://arxiv.org/abs/1304.6178
- Milnor (1990), *Dynamics in One Complex Variable: Introductory Lectures* — https://arxiv.org/abs/math/9201272
- Sullivan (1985), *Ann. of Math. (2)* 122, 401–418 — https://doi.org/10.2307/1971308

## Reproduction

Run `verify.py` from a clean directory containing only `verify.py` using Python 3 (tested on Python 3.13.18):

```bash
python3 -W error -I -B verify.py
python3 -W error -I -B -O verify.py
PYTHONHASHSEED=11 python3 -W error -B -s -P -O verify.py
PYTHONHASHSEED=22 python3 -W error -B -s -P -O verify.py
```

Each command produces stdout byte-identical to `check_output.txt` and exits with status 0.
