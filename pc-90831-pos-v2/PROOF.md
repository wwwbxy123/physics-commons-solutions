# Unified Hyperbolic Conformal-Map Resummation Rule for Eight-Site Hubbard Pair Responses (PC-90831)

## 1. Statement of the result, scope, and prior-art comparison

This package presents a revised positive solution to Physics Commons problem **PC-90831** (`OpenRSI-Foundation/physics-commons` proposal issue #6839, submission issue #7395, revision 1): a single deterministic Python procedure `train(instances) -> rule` (`rule.py`, 531 lines, 21,565 bytes, SHA-256 `a0eb8507ee291f61c105c246a764b0bcd75c34b7a5d77125e75fc841777864cf`, conforming to the upstream `transfer.py` interface). Given the exact fixed-density Taylor coefficients $c_0, \dots, c_{10}$ in powers of $U$ (with $t = 1$ along $x$), it predicts the uniform d-wave (`d`) and finite-momentum $(0, \pi)$ (`q`) pair susceptibilities at $U = 6t$ across both eight-site Hubbard clusters (`rect` and `tilt`) over the problem parameter domain $t' \in [-0.3, -0.1]$, $\beta \in [4, 8]$, $n \in [0.80, 0.95]$, and $t_y = 1$ (isotropic) or $t_y \in [0.7, 0.9]$ (anisotropic). Every continuous parameter calibrated against $U > 0$ response values is fitted by `train` exclusively from the 27 instances (`coeff` and `exact` at $U \in \{4, 6\}$ only) of the *other* cluster in `dev.json`.

### 1.1 Claimed scope and empirical status

The problem specifies an empirical cross-cluster acceptance test on new random 24-per-cluster draws from `make.py` (at least 22 of 24 for $t_y = 1$ and at least 20 of 24 for $t_y \in [0.7, 0.9]$, for both `rect -> tilt` and `tilt -> rect`, with one repeat allowed if a draw falls short by one or two instances), together with Conditions 1–3. Lemmas 1–6 prove exact mathematical properties of the conformal map, series scales, recurrences, Taylor matching, and equivariance; they do **not** prove a worst-case 20% error bound over the continuous parameter box or convergence of the infinite-order series on the Hubbard clusters. Accordingly, our pass claims are empirical, evaluated on the three official datasets and on seven 24-per-cluster `make.py` datasets opened only after freezing `rule.py` — four retrospective prior-submission held-out sets (seeds `2026`, `2027`, `31415`, `27182`), the reviewer's revision-1 seed (`81223150`), and two newly generated post-freeze blind sets (seeds `104729`, `104730`) — and final acceptance rests on the reviewer's own fresh seeds:

- **Full problem ($U = 6t$, 20% relative tolerance on both `d` and `q`):** **Claimed.** On the three official datasets, `rule.py` passes `102/102` instances (`dev.json`: `27/27` and `27/27`; `fresh.json`: `12/12` and `12/12`; `aniso.json`: `12/12` and `12/12`). Across all seven post-freeze-evaluated 24-per-cluster datasets, `rule.py` clears `14/14` clean bars on the first draw (`331/336 = 98.51%`; `d`: `331/336`, `q`: `336/336`): `188/192` (`97.92%`) on the four retrospective prior-submission held-out sets (`2026`: `24/24` & `24/24`; `31415`: `24/24` & `24/24`; `2027` aniso: `22/24` & `24/24`; `27182` aniso: `22/24` & `24/24`), `48/48` on the reviewer's revision-1 seed `81223150` (`24/24` & `24/24`, up from `19/24` `rect -> tilt` for commit `3e19fc8`), and `95/96` (`98.96%`) on the two newly generated post-freeze blind sets (`104729`: `24/24` & `24/24`; `104730` aniso: `23/24` & `24/24`). Pooled by regime, isotropic is `96/96` (`rect -> tilt`, including `32/32` at $\beta > 7$) and `96/96` (`tilt -> rect`); anisotropic is `67/72` (`93.06%`, `rect -> tilt`) and `72/72` (`tilt -> rect`).
- **Further result — 1% multiplicative Gaussian coefficient noise (100 draws, upstream `score.py` protocol, each coefficient multiplied by $1 + 0.01 x$, $x \sim \mathcal{N}(0, 1)$):** **Claimed** (under upstream `score.py`: fixed `seed = 6`, one 11-element factor vector per channel shared across instances in each draw; exact unrounded counts reported alongside `score.py`'s integer-rounded `4.0%`). On the three official datasets, `rule.py` achieves `10149/10200` (`99.50%`; every split `99.07%`–`100.00%`). Across all seven 24-per-cluster datasets, it clears `14/14` noise bars (`33068/33600 = 98.42%`, zero `NaN`s): every isotropic split achieves `23.88/24`–`24.00/24` (bar `22.00/24 = 2200/2400 = 91.67%`; including `2399/2400 = 23.99/24` on `81223150` `rect -> tilt` and `2388/2400 = 23.88/24` on `104729` `rect -> tilt`), and every anisotropic split achieves `21.31/24`–`24.00/24` (bar `20.00/24 = 2000/2400 = 83.33%`; `rect -> tilt`: `2226/2400 = 22.26/24` on `2027`, `2131/2400 = 21.31/24` on `27182`, `2328/2400 = 23.28/24` on `104730`; `tilt -> rect`: `2400/2400` on all three). A 1,000-draw independent per-instance 1%-noise cross-check (`seed = 42`) likewise clears all `14/14` bars (Section 5.3).
- **Additional diagnostic ($U = 4t$, not a separate problem target):** Passes `102/102` on the three official datasets (worst error `0.1935`) and `335/336` (`99.70%`) across the seven 24-per-cluster datasets, with the sole $U = 4t$ miss on `rand_81223150.json` `rect -> tilt` (`23/24`, `d 23, q 24`; `tilt[7]` at $t' = -0.278, \beta = 6.556, n = 0.900$, `d = +0.20451`, `q = -0.03482`).
- **Further result — unseen $U = 8t$ (`Cluster.exact(8)`):** **Not claimed.** Although `tilt -> rect` passes `72/72` across `fresh.json`, `aniso.json`, `blind_rand24.json`, and `blind_aniso24.json` (worst `0.1295`) and channel `q` passes `46/48` official and `92/96` on the retrospective held-out seeds `2026` and `2027`, channel `d` on `rect -> tilt` overshoots positively (`6/12` on `fresh.json`, `3/12` on `aniso.json`, `17/24` on `blind_rand24.json`, `14/24` on `blind_aniso24.json`; Table 5), because $p = p_0 U \rho_2(u)$ increases linearly with $U$ and over-compresses $\hat{u}$ at $U = 8t$; in particular, for $p_0 > 0$ and $\rho_2(u) > 0$, $\hat{d}(U)$ is not monotone and does not decay as $U^{-3/2}$ or to $0$ as $U \to +\infty$ (see Lemma 5(3) and Section 7).
- **Further result — 3% relative tolerance at $U = 6t$:** **Not claimed.** Median errors on `rect -> tilt` are `0.0754`–`0.0933` across the ten datasets (only `0`–`3` instances per split fall within 3%), whereas `tilt -> rect` has median errors `0.0174`–`0.0411` (reaching `19/24`, `20/24`, and `22/24` on anisotropic seeds `2027`, `27182`, and `104730`).

### 1.2 Revision-1 context and pre-freeze blind-evaluation protocol

The initial submission of issue #7395 (pinned commit `3e19fc871007633135e42c07fa78d63c35a6aad6`, `rule.py` SHA-256 `36bc0b4ad238db786287ef34cd29a9b2b2f7cc409f87c4a103175bbdd3f18909`) used the Koebe map ($s = +1$, $U = c w / (1 - w)^2$) at order 10 for `d` and the imaginary-cut map ($s = -1$) at order 2 for `q`. In the intake review of 2026-12-25T17:00:19Z (`pc-intake:revision-1`, comment `8071734976`), that rule trained on `dev.json` `rect` scored `19/24` on 24 new random `tilt` instances ($t_y = 1$, `make.py` seed `81223150`), with 1% noise average `86%` and all five misses in channel `d` (errors `20.2%` to `24.3%`, all at $\beta > 7$). That draw fell three instances short of `22/24`, so the reviewer requested either restating the claim as a partial result or improving the rule. (Comment `8062838896` also requested a contributor affiliation in the issue metadata, addressed in the submission edit; the two minor code-hygiene notes from the initial submission — checking `isfinite` on all $c_0, \dots, c_{10}$ and eliminating the discontinuity near $\gamma = 0$ — are also resolved in the revised `rule.py`.)

To prevent tuning on held-out data while addressing the failure, this revision followed a strict single-shot pre-freeze protocol (recorded with UTC timestamps in `log.md`):

1. **Design and selection strictly on the three official files:** Before opening any blind dataset, we diagnosed the Koebe rule's failure on `dev.json`, `fresh.json`, and `aniso.json` (4 diagnostic scripts) and explored candidate resummation families across 27 exploration scripts (`scan_1.py`–`scan_23.py`, `scan_24_q.py`, `scan_25.py`, `scan_25_clean.py`, `scan_25_fast.py`), all reading exclusively `dev.json`, `fresh.json`, and `aniso.json`. Prior to freezing, the only information known about any blind dataset was the public summary in issue #7395 and commit `3e19fc8` (aggregate counts on seeds `2026`, `2027`, `31415`, `27182`, the three miss coordinates on seed `2027`, and the intake comment stating `19/24` with five `d` misses of `20.2%`–`24.3%` at $\beta > 7$ on seed `81223150`); none of those JSON files was read or evaluated, and background `make.py` runs discarded per-instance stdout.
2. **Freeze before blind evaluation:** The single selected candidate `rule.py` was copied read-only (`0444`) and frozen at `2026-12-25T23:32:49Z` (SHA-256 `a0eb8507ee291f61c105c246a764b0bcd75c34b7a5d77125e75fc841777864cf`), and its digest was recorded in `log.md` at `2026-12-25T23:33:26Z`. A grep across all pre-freeze Python scripts confirmed zero references to any blind dataset path or filename and none of the newly generated blind seeds (`81223150`, `104729`, `104730`, `224737`, `224738`, `350377`, `350378`); the integer `2026` appears only as the 15-subsample RNG seed inherited from commit `3e19fc8`'s `verify.py`.
3. **Single-shot post-freeze evaluation (zero post-freeze edits, every run disclosed):** Starting at `2026-12-25T23:34:14Z`, the frozen `rule.py` was evaluated once without modification using untouched upstream `transfer.py` on three clearly distinguished groups of 24-per-cluster `make.py` datasets: (a) four *retrospective prior-submission held-out sets* from issue #7395 (seeds `2026`, `2027`, `31415`, `27182`), which were **not** newly generated for this revision but remained unopened during this revision until after the `23:32:49Z` freeze; (b) the *reviewer's revision-1 seed* `81223150` from comment `8071734976` (generation started at `21:32:04Z` with per-instance stdout discarded, completed at `2026-12-25T23:51:01Z` after the freeze, and evaluated after the freeze; also run with commit `3e19fc8` `rule.py` to reproduce the reported `19/24`); and (c) two *newly generated post-freeze blind sets* (`rand_104729.json`, `random 104729 24`; `aniso_104730.json`, `anisotropic 104730 24`), whose generation started and completed strictly after the `23:32:49Z` freeze. Every held-out and blind evaluation executed in this revision is reported in Section 5.3.

### 1.3 Prior-art comparison table

Every numbered mathematical statement in Section 3 (plus the resummation procedure itself) is listed below with one classification label and its closest prior reference. No external theorem from an unrefereed preprint is used as a premise; all six lemmas are proved from scratch using elementary complex analysis, real analysis, and algebra.

| Item | Classification | Closest prior source and locator | Relation and exact scope |
|---|---|---|---|
| Procedure `rule.py` (Section 2) | `new` | PC-90831 #6839 (`branch_map.py`, `rules.py`); #7395 commit `3e19fc8` (`rule.py`); #7193 (Theorem 1, Corollary 1) and #7206 (via `commons_contributions.json`); [SK19], pp. 3–4, Eq. (9) | Replaces the Koebe/imaginary-cut pair of `3e19fc8` with one hyperbolic map $\psi_c$, normalized exponential-inverse-square transform with dimensionless $p = p_0 U \rho_2(u)$ and cubic prefactor for `d`, inverse-susceptibility $(1 - w)^\alpha$ transform for `q`, and unweighted RMS log-error calibration; empirical positive solution on PC-90831, outside the fixed-$(s, c)$ mapped-Padé class ruled out by #7193 and #7206. |
| Lemma 1 | `restatement of known/textbook result` | Standard elementary conformal mapping, generalized binomial series, and Legendre's formula; cf. [SK19], pp. 3–4 (conformal-map continuation in Hubbard series) | Self-contained proof of the biholomorphism $\psi_c : \mathbb{D} \to \Omega_c$, $\operatorname{dist}(0, \partial\Omega_c) = c/\sqrt{2}$, conditional Maclaurin convergence on $\Omega_c$, and dyadic rationality $2^{2m} T^{(k)}_{j+2m, j} \in \mathbb{Z}$. |
| Lemma 2 | `generalization/refinement` | #7395 commit `3e19fc8`, `PROOF.md` Lemma 1(3); [SK19], pp. 3–4 (Koebe map $\xi = -4\xi_{s_1} w / (1 - w)^2$) | Strengthens the $c \to 0^+$ asymptotic Koebe convergence-disk criterion of `3e19fc8` to an exact identity valid for every $c > 0$, showing $\lvert w_c(U_b) \rvert < w_c(U_0)$ for all $c > 0$ whenever $U_0 \ge 2\rho_b^2 / (\rho_b + \operatorname{Re} U_b)$ (except $U_b = U_0 > 0$). |
| Lemma 3 | `generalization/refinement` | #7395 commit `3e19fc8`, `PROOF.md` Lemma 2; standard Parseval identity and real-analytic implicit function theorem | Extends the existence, uniqueness, $[H/\sqrt{K}, H]$ bracketing, and exact-arithmetic bisection bound (here $K = 10$, 53 steps, midpoint factor $2^{-54}$) with real-analyticity on $\mathbb{R}^K \setminus \{0\}$, the exact closed form and overflow-safe scaling of $\rho_2$, continuity at $(0, 0)$, and $\partial_{c_1} \rho_2(u_1, u_2)\rvert_{c_1 = 0} = 0$ for $a_2 \ne 0$. |
| Lemma 4 | `restatement of known/textbook result` | Standard formal-power-series logarithmic-derivative and exponential recurrences, and Mercator series | Self-contained proof of the recurrences for $a^\gamma$ and $(\exp(p u) - 1)/p$ (including $p = 0$) and the exact remainder bound $\lvert z \rvert^4 / (5(1 - \lvert z \rvert))$ for the degree-3 Taylor polynomial of $\log(1 + z)/z$. |
| Lemma 5 | `new` | #7395 commit `3e19fc8`, `PROOF.md` Lemma 4 (order-2 Taylor matching for the earlier `q` rule) | Establishes exact-arithmetic Taylor matching of the revised estimators: $\hat{d}(U) = \sum_{k=0}^9 c_k U^k + O(U^{10})$ (with $U$-dependent $p(U) = p_0 \rho_2 U$) and $\hat{q}(U) = \sum_{k=0}^{10} c_k U^k + O(U^{11})$, plus $O(U^{-2\alpha_q})$ large-$U$ asymptotic of $\hat{q}$ (decaying for $\alpha_q > 0$, when $\sum_{m=0}^{10} h_m > 0$) and the large-$U$ bound $V(U) = O(U^{11})$ and $\hat{d}(c; U_n) \to c_0$ (along $V(U_n) \ge 0$) for $\hat{d}$. |
| Lemma 6 | `generalization/refinement` | #7395 commit `3e19fc8`, `PROOF.md` Lemma 3 (equivariance of the earlier Koebe `d` rule) | Extends exact amplitude homogeneity and coupling-scale equivariance to both revised channels `d` and `q` for all $U \in \mathbb{R}$ and all $c \in \mathbb{R}^{11}$ with $c_0 > 0$ (including $(c_1, c_2) = (0, 0)$ and $U$-dependent $p$), and derives exactness of the pre-scaling in `_normalize_single`. |

---

## 2. Mathematical definition of the resummation rule

### 2.1 Shared hyperbolic conformal map and Parseval scales

For any map scale $c_{\mathrm{map}} > 0$, both channels use the single conformal map

$$\psi_{c_{\mathrm{map}}}(w) := \frac{c_{\mathrm{map}} w}{\sqrt{1 - w^2}}, \qquad \varphi_{c_{\mathrm{map}}}(U) := \frac{U}{\sqrt{U^2 + c_{\mathrm{map}}^2}},$$

which maps the open unit disk $\mathbb{D} = \{w \in \mathbb{C} : \lvert w \rvert < 1\}$ biholomorphically onto the hyperbolic domain

$$\Omega_{c_{\mathrm{map}}} := \left\{U = x + i y \in \mathbb{C} : y^2 - x^2 < \frac{c_{\mathrm{map}}^2}{2}\right\}$$

(Lemma 1). Unlike the Koebe map, whose convergence disk around $w = 0$ cannot reach $U = 6$ past the near-imaginary-axis branch points in `branch.txt` for any $c > 0$ (Lemma 2), $\Omega_{c_{\mathrm{map}}}$ contains the entire real axis and excludes every point $U_b = x_b + i y_b$ with $\lvert y_b \rvert > \lvert x_b \rvert$ whenever $c_{\mathrm{map}} \le \sqrt{2(y_b^2 - x_b^2)}$. Its boundary approaches the origin most closely at $U = \pm i c_{\mathrm{map}} / \sqrt{2}$, so $\operatorname{dist}(0, \partial\Omega_{c_{\mathrm{map}}}) = c_{\mathrm{map}} / \sqrt{2}$.

For any integer $K \ge 1$ and nonzero real vector $g = (g_1, \dots, g_K) \in \mathbb{R}^K \setminus \{0\}$, the $L_2$ Parseval radius $R_K(g) > 0$ is the unique positive root of

$$P_K(g; R) := \sum_{k=1}^{K} g_k^2 R^{2k} = 1.$$

By Parseval's identity, $R_K(g)$ is the unique radius at which the truncated series $g_K(U) = \sum_{k=1}^K g_k U^k$ has unit root-mean-square magnitude on the circle $\lvert U \rvert = R$: $\frac{1}{2\pi} \int_0^{2\pi} \lvert g_K(R e^{i\theta}) \rvert^2 \, d\theta = 1$. For $K = 2$, its reciprocal extends continuously to all of $\mathbb{R}^2$ via

$$\rho_2(g_1, g_2) := \sqrt{\frac{g_1^2 + \sqrt{g_1^4 + 4 g_2^2}}{2}},$$

with $\rho_2(0, 0) = 0$ and $\rho_2(g_1, g_2) = 1 / R_2(g_1, g_2)$ for $(g_1, g_2) \ne (0, 0)$ (Lemma 3).

### 2.2 Channel `d`

Fix the integer orders and degrees `POWER_D` $= 2$, `LOW_SCALE_ORDER_D` $= 2$, `ASYMP_DEG_D` $= 3$, `ORDER_D` $= 9$, and `SCALE_ORDER` $= 10$, and let $(p_0, f_d) \in [0, 10] \times [0.05, \sqrt{2}]$ be the two dimensionless parameters returned by `train`. Given $c = (c_0, \dots, c_{10}) \in \mathbb{R}^{11}$ with $c_0 > 0$ and $U \in \mathbb{R}$:

- If $U = 0$ or $c_1 = \dots = c_{10} = 0$, return $\hat{d}(c; U) := c_0$.
- Otherwise, set $a_k := c_k / c_0$ ($a_0 = 1$) and form the normalized Box-Cox inverse-square series (integer power $q = 2$ of $(a^{-q} - 1)/q$):

  $$u(U) := \frac{a(U)^{-2} - 1}{2} \bmod U^{11} = \sum_{k=1}^{10} u_k U^k \qquad (u_0 = 0),$$

  computed via Lemma 4(1) with $\gamma = -2$. The factor $1/2 = 1/q$ (with $q =$ `POWER_D` $= 2$) is the unit-slope Box-Cox normalization ($u\rvert_{a=1} = 0$, $du/da\rvert_{a=1} = -1$), giving $u_1 = -a_1$ and $u_2 = -a_2 + \frac{3}{2} a_1^2$.
- Compute the high-order Parseval radius $R_{10}(u) > 0$ (which tracks the singularity distance of $u$) and the inverse order-2 Parseval radius $\rho_2(u) := \rho_2(u_1, u_2) \ge 0$ (which measures the reciprocal low-order variation scale of $u$).
- Set the dimensionless compression parameter $p := p_0 U \rho_2(u)$, and compute the coefficients $g_0, \dots, g_9$ of the normalized exponential transform

  $$g_p(Z) := \sum_{m=1}^{\infty} \frac{p^{m-1}}{m!} u(Z)^m = \begin{cases} \bigl(\exp(p\, u(Z)) - 1\bigr) / p, & p \ne 0, \\ u(Z), & p = 0, \end{cases}$$

  via the division-free recurrence $g_0 = 0$ and $g_k = u_k + \frac{p}{k} \sum_{j=1}^{k-1} j u_j g_{k-j}$ ($1 \le k \le 9$). Here $p$ is held fixed with respect to the dummy expansion variable $Z$ and evaluated at $p = p_0 U \rho_2(u)$.
- Set $c_{\mathrm{map}} := f_d R_{10}(u)$, $x := U / c_{\mathrm{map}}$, $r := \sqrt{1 + x^2} = (1 - w^2)^{-1/2}$, and $w := x / r = \varphi_{c_{\mathrm{map}}}(U)$. Factor out the integer-degree-3 prefactor $r^3 = (1 + (U/c_{\mathrm{map}})^2)^{3/2} = (1 - w^2)^{-3/2}$, re-expand $(1 - w^2)^{3/2} g_p(\psi_{c_{\mathrm{map}}}(w))$ through $w^9$ using the exact matrix $T^{(3)}$ of Lemma 1(3), and form

  $$V(U) := r^3 \sum_{m=0}^{9} \left(\sum_{j=0}^{m} T^{(3)}_{m, j}\, c_{\mathrm{map}}^j g_j\right) w^m.$$

  Because $g_0 = 0$ and $r^3 w = (U / c_{\mathrm{map}})(1 + U^2 / c_{\mathrm{map}}^2)$, this is identically equivalent to factoring out the cubic polynomial $U(1 + U^2 / c_{\mathrm{map}}^2)$ from $g_p(U)$ and truncating the quotient at $w^8$.
- Invert using $\Lambda(z) := \log(1 + z)/z$ ($z > -1$, $z \ne 0$) and $\Lambda(0) := 1$: if $1 + p V(U) > 0$, set $\hat{u}(U) := V(U) \Lambda(p V(U))$; if $1 + 2 \hat{u}(U) > 0$, return

  $$\hat{d}(c; U) := \frac{c_0}{\sqrt{1 + 2 \hat{u}(U)}} > 0,$$

  and otherwise return `NaN`.

For numerical overflow safety, `_eval_d_single` first applies `_normalize_single`, rescaling $a_k \mapsto \tilde{a}_k = a_k H_a^k$ and $U \mapsto \tilde{U} = U / H_a$ with $H_a = \min_{1 \le k \le 10,\, c_k \ne 0} \lvert c_k / c_0 \rvert^{-1/k}$ (exact by Lemma 6(2)), and returns `NaN` for non-finite inputs, $c_0 \le 0$, $\log \lvert \tilde{U} \rvert \ge 500$, or $\lvert \log(\hat{d}/c_0) \rvert \ge 500$ (and returns $c_0$ when $\log \lvert \tilde{U} \rvert \le -500$).

### 2.3 Channel `q`

Fix the integer orders and degrees `POWER_Q` $= 1$, `ORDER_Q` $= 10$, and `SCALE_ORDER` $= 10$, and let $(\alpha_q, f_q) \in [0, 10] \times [0.05, \sqrt{2}]$ be the two dimensionless parameters returned by `train`. Given $c = (c_0, \dots, c_{10}) \in \mathbb{R}^{11}$ with $c_0 > 0$ and $U \in \mathbb{R}$:

- If $U = 0$ or $c_1 = \dots = c_{10} = 0$, return $\hat{q}(c; U) := c_0$.
- Otherwise, form $a_k := c_k / c_0$ ($a_0 = 1$) and the inverse susceptibility series $b(U) := a(U)^{-1} \bmod U^{11} = \sum_{j=0}^{10} b_j U^j$ (Lemma 4(1) with $\gamma = -1$).
- Compute $R_{10}(a) > 0$ and set $c_{\mathrm{map}} := f_q R_{10}(a)$, $x := U / c_{\mathrm{map}}$, $r := \sqrt{1 + x^2}$, and $w := x / r = \varphi_{c_{\mathrm{map}}}(U)$.
- Form the truncated mapped series $h(w) := (1 - w)^{\alpha_q} b(\psi_{c_{\mathrm{map}}}(w)) \bmod w^{11} = \sum_{m=0}^{10} h_m w^m$, i.e.,

  $$h_m = \sum_{\ell=0}^{m} (-1)^{m - \ell} \binom{\alpha_q}{m - \ell} \sum_{j=0}^{\ell} T^{(0)}_{\ell, j}\, c_{\mathrm{map}}^j b_j \qquad (0 \le m \le 10).$$

- Evaluate $1 - w$ without catastrophic cancellation as $1 / (r (r + x))$ for $x \ge 0$ (and $1 - w$ for $x < 0$), and set $D(U) := \sum_{m=0}^{10} h_m w^m$. If $D(U) > 0$, return

  $$\hat{q}(c; U) := \frac{c_0 (1 - w)^{\alpha_q}}{D(U)} > 0,$$

  and otherwise return `NaN` (with the same `_normalize_single` pre-scaling and `_EXP_LIMIT = 500` guards as channel `d`).

### 2.4 Deterministic RMS log-error calibration (`train`)

Given a single cluster's training instances $\{(c^{(i)}, y_i(4), y_i(6))\}_{i=1}^M$ (with $y_i(U) > 0$ for $U \in \{4, 6\}$), each channel is calibrated independently and deterministically over the same box $\Theta := [0, 10] \times [0.05, \sqrt{2}]$ by minimizing the unweighted sum of root-mean-square log errors at $U = 6$ and $U = 4$:

$$\mathcal{L}(\theta) := \sqrt{\frac{1}{M} \sum_{i=1}^{M} e_i(6; \theta)^2} + \sqrt{\frac{1}{M} \sum_{i=1}^{M} e_i(4; \theta)^2},$$

where $e_i(U; \theta) := \lvert \log(\hat{f}_i(U; \theta) / y_i(U)) \rvert$ when $\log(\hat{f}_i(U; \theta) / c^{(i)}_0)$ is finite and has magnitude strictly less than `500`, and $e_i(U; \theta) := 100$ (`_PENALTY`) otherwise. There is no noise-penalty weight or regularization hyperparameter.

To guarantee bit-exact invariance under permutations of the training list, `train` first sorts the rows lexicographically by $(c^{(i)}_0, \dots, c^{(i)}_{10}, y_i(4), y_i(6))$ and evaluates every sum of squares with exact-rounded `math.fsum`. It scans a deterministic $64 \times 64$ coarse grid ($0$ together with 63 logarithmically spaced nodes in $[10^{-3}, 10]$ for $p_0$ or $\alpha_q$; 64 uniformly spaced nodes in $[\log 0.05, \log \sqrt{2}]$ for $\log f$), then runs deterministic Nelder-Mead in $(p, \log f)$ from the lowest grid node with an explicit initial simplex and quadratic box-clamping penalty `100` (`xatol = 1e-8`, `fatol = 1e-10`, `maxiter = 500`).

---

## 3. Analytic properties and proofs

Throughout this section, $\mathbb{H}_+ := \{\zeta \in \mathbb{C} : \operatorname{Re} \zeta > 0\}$, and $\sqrt{\cdot}$ and $\zeta \mapsto \zeta^\nu$ denote the principal branches on $\mathbb{C} \setminus (-\infty, 0]$ (so $\sqrt{\zeta} \in \mathbb{H}_+$ and $\zeta^\nu = \exp(\nu \operatorname{Log} \zeta)$ with $\operatorname{Im} \operatorname{Log} \zeta \in (-\pi, \pi)$).

### Lemma 1 (Hyperbolic conformal map, boundary geometry, conditional convergence, and dyadic re-expansion matrix)

Fix $c > 0$, $\mathbb{D} = \{w \in \mathbb{C} : \lvert w \rvert < 1\}$, and $\Omega_c = \{U = x + i y \in \mathbb{C} : y^2 - x^2 < c^2 / 2\}$.

1. $\psi_c(w) = c w / \sqrt{1 - w^2}$ is holomorphic on $\mathbb{D}$ and maps $\mathbb{D}$ biholomorphically onto $\Omega_c$, with holomorphic inverse $\varphi_c(U) = U / \sqrt{U^2 + c^2}$. Moreover, $\mathbb{R} \subset \Omega_c$, $\varphi_c(\mathbb{R}) = (-1, 1)$, $\varphi_c([0, \infty)) = [0, 1)$, $\partial\Omega_c = \{x + i y \in \mathbb{C} : y^2 - x^2 = c^2 / 2\}$, and $\operatorname{dist}(0, \partial\Omega_c) = c / \sqrt{2}$, attained uniquely at $U = \pm i c / \sqrt{2}$. For $R > 0$ and $c = f R$ ($f > 0$), $\operatorname{dist}(0, \partial\Omega_c) \le R$ if and only if $f \le \sqrt{2}$.
2. A point $U_b = x_b + i y_b \in \mathbb{C}$ satisfies $U_b \notin \Omega_c$ if and only if $y_b^2 - x_b^2 \ge c^2 / 2$ (equivalently, $\lvert y_b \rvert > \lvert x_b \rvert$ and $c \le \sqrt{2(y_b^2 - x_b^2)}$; if $\lvert y_b \rvert \le \lvert x_b \rvert$, then $U_b \in \Omega_c$ for all $c > 0$). If $U_0 \in \mathbb{R}$, $r_0 \in (\lvert \varphi_c(U_0) \rvert, 1]$, and $F$ is holomorphic on $\psi_c(\{\lvert w \rvert < r_0\})$ (in particular, if $F$ is holomorphic on $\Omega_c$), then for every $k \in \mathbb{Z}$ and every $\alpha \in \mathbb{R}$, the Maclaurin series in $w$ of $(1 - w^2)^{k/2} F(\psi_c(w))$ and $(1 - w)^\alpha F(\psi_c(w))$ converge absolutely at $w = \varphi_c(U_0)$.
3. For every $k \in \mathbb{Z}$ and all integers $r, j \ge 0$, setting $T^{(k)}_{r, j} := [w^r]\, w^j (1 - w^2)^{(k - j)/2}$, we have

   $$T^{(k)}_{r, j} = \begin{cases} (-1)^m \binom{(k - j)/2}{m}, & r = j + 2 m \text{ for some integer } m \ge 0, \\ 0, & \text{otherwise.} \end{cases}$$

   For fixed $j$ and $\nu := (k - j)/2$, the nonzero-parity entries satisfy $T^{(k)}_{j, j} = 1$ and $T^{(k)}_{j + 2m, j} = T^{(k)}_{j + 2(m-1), j} (m - 1 - \nu) / m$ for $m \ge 1$. Every entry is a dyadic rational satisfying $2^{2m} T^{(k)}_{j + 2m, j} \in \mathbb{Z}$ for all $m \ge 0$.

*Proof.*
1. For $w \in \mathbb{D}$, $\operatorname{Re}(1 - w^2) \ge 1 - \lvert w \rvert^2 > 0$, so $1 - w^2 \in \mathbb{H}_+$. Hence $s := \sqrt{1 - w^2}$ is holomorphic and nonvanishing on $\mathbb{D}$ with $s \in \mathbb{H}_+$, making $\psi_c$ holomorphic on $\mathbb{D}$. Setting $U = \psi_c(w) = x + i y$ gives $U^2 = c^2 w^2 / (1 - w^2)$ and $U^2 + c^2 = c^2 / (1 - w^2)$, so $\lvert U^2 \rvert = \lvert w \rvert^2 \lvert U^2 + c^2 \rvert < \lvert U^2 + c^2 \rvert$. For any $U = x + i y \in \mathbb{C}$, writing $U^2 = A + i B$ with $A = x^2 - y^2$ and $B = 2 x y$,

   $$\lvert U^2 \rvert^2 < \lvert U^2 + c^2 \rvert^2 \iff A^2 + B^2 < (A + c^2)^2 + B^2 \iff 2 c^2 A + c^4 > 0 \iff y^2 - x^2 < \frac{c^2}{2}.$$

   Thus $\psi_c(\mathbb{D}) \subset \Omega_c$. Conversely, for $U \in \Omega_c$, $\operatorname{Re}(U^2 + c^2) = x^2 - y^2 + c^2 > c^2 / 2 > 0$, so $U^2 + c^2 \in \mathbb{H}_+$; hence $\rho := \sqrt{U^2 + c^2}$ is holomorphic and nonvanishing on $\Omega_c$ with $\rho \in \mathbb{H}_+$, making $\varphi_c$ holomorphic on $\Omega_c$, and the same equivalence gives $\lvert \varphi_c(U) \rvert^2 = \lvert U^2 \rvert / \lvert U^2 + c^2 \rvert < 1$, so $\varphi_c(\Omega_c) \subset \mathbb{D}$.

   To verify the two-sided inverse without branch ambiguity, observe that every $\zeta \in \mathbb{C} \setminus (-\infty, 0]$ has a unique square root in $\mathbb{H}_+$ (if $z \in \mathbb{H}_+$, then $-z \notin \mathbb{H}_+$). For $w \in \mathbb{D}$ and $s = \sqrt{1 - w^2} \in \mathbb{H}_+$, we have $\operatorname{Re}(c/s) = c \operatorname{Re}(s) / \lvert s \rvert^2 > 0$ and $(c/s)^2 = c^2 / (1 - w^2) = \psi_c(w)^2 + c^2$, so $\sqrt{\psi_c(w)^2 + c^2} = c/s$ and $\varphi_c(\psi_c(w)) = (c w / s) / (c / s) = w$. For $U \in \Omega_c$, $\rho = \sqrt{U^2 + c^2} \in \mathbb{H}_+$, and $w = U / \rho$, we have $\operatorname{Re}(c/\rho) = c \operatorname{Re}(\rho) / \lvert \rho \rvert^2 > 0$ and $(c/\rho)^2 = c^2 / (U^2 + c^2) = 1 - w^2$, so $\sqrt{1 - w^2} = c/\rho$ and $\psi_c(\varphi_c(U)) = c (U/\rho) / (c/\rho) = U$.

   For $U = x \in \mathbb{R}$, $0 - x^2 \le 0 < c^2/2$, so $\mathbb{R} \subset \Omega_c$; $\varphi_c(x) = x / \sqrt{x^2 + c^2}$ is continuous, strictly increasing (derivative $c^2 (x^2 + c^2)^{-3/2} > 0$), vanishes at $0$, and tends to $\pm 1$ as $x \to \pm\infty$, yielding $\varphi_c(\mathbb{R}) = (-1, 1)$ and $\varphi_c([0, \infty)) = [0, 1)$. Next, $h(x, y) := y^2 - x^2$ is continuous, so $\partial\Omega_c \subset \{h = c^2/2\}$; conversely, if $y^2 - x^2 = c^2/2$, then $\lvert y \rvert \ge c/\sqrt{2} > 0$, so for $\varepsilon \in (0, 1)$, $x + i(1 - \varepsilon) y \in \Omega_c$ and $x + i(1 + \varepsilon) y \notin \Omega_c$, giving $\partial\Omega_c = \{h = c^2/2\}$. On $\partial\Omega_c$, $\lvert x + i y \rvert^2 = x^2 + y^2 = 2 x^2 + c^2/2 \ge c^2/2$, with equality if and only if $x = 0$ and $y = \pm c/\sqrt{2}$. Hence $\operatorname{dist}(0, \partial\Omega_c) = c/\sqrt{2}$, and for $c = f R$ ($f, R > 0$), $c/\sqrt{2} \le R \iff f \le \sqrt{2}$.

2. Since $c > 0$, $U_b \notin \Omega_c \iff y_b^2 - x_b^2 \ge c^2/2$, which requires $y_b^2 - x_b^2 > 0$ (i.e., $\lvert y_b \rvert > \lvert x_b \rvert$) and is then equivalent to $c \le \sqrt{2(y_b^2 - x_b^2)}$. On $\mathbb{D}$, both $1 - w^2$ and $1 - w$ lie in $\mathbb{H}_+$, so $(1 - w^2)^{k/2}$ and $(1 - w)^\alpha$ are holomorphic on $\mathbb{D}$. If $F$ is holomorphic on $\psi_c(\{\lvert w \rvert < r_0\})$, then both $(1 - w^2)^{k/2} F(\psi_c(w))$ and $(1 - w)^\alpha F(\psi_c(w))$ are holomorphic on the open disk $\{\lvert w \rvert < r_0\}$, so their Maclaurin series have radius of convergence at least $r_0$ and converge absolutely at $w = \varphi_c(U_0)$ since $\lvert \varphi_c(U_0) \rvert < r_0$.

3. For $\lvert w \rvert < 1$, the binomial series gives $(1 - w^2)^\nu = \sum_{m=0}^\infty \binom{\nu}{m} (-w^2)^m = \sum_{m=0}^\infty (-1)^m \binom{\nu}{m} w^{2m}$. Multiplying by $w^j$ yields the stated formula for $T^{(k)}_{r, j}$. For $m = 0$, $\binom{\nu}{0} = 1$; for $m \ge 1$, $(-1)^m \binom{\nu}{m} = (-1)^{m-1} \binom{\nu}{m-1} \cdot \frac{-(\nu - (m - 1))}{m} = (-1)^{m-1} \binom{\nu}{m-1} \frac{m - 1 - \nu}{m}$. For dyadic rationality, if $m = 0$ the claim is trivial. If $k - j$ is even, then $\nu \in \mathbb{Z}$, so $\binom{\nu}{m} \in \mathbb{Z}$ (directly for $\nu \ge 0$, and via $\binom{\nu}{m} = (-1)^m \binom{m - \nu - 1}{m}$ for $\nu < 0$). If $k - j$ is odd, write $\nu = q + 1/2$ with $q \in \mathbb{Z}$; then

   $$\binom{q + 1/2}{m} = \frac{1}{2^m m!} \prod_{i=0}^{m-1} (2 q + 1 - 2 i).$$

   Every factor $2q + 1 - 2i$ is odd (hence nonzero). For any odd prime $p$ and any integer $e \ge 1$, $\gcd(2, p^e) = 1$, so the congruence $2q + 1 - 2i \equiv 0 \pmod{p^e}$ selects a single residue class $i \equiv i_0 \pmod{p^e}$; among the $m$ consecutive integers $0, \dots, m - 1$, at least $\lfloor m / p^e \rfloor$ lie in that class. Summing over $e \ge 1$ and applying Legendre's formula gives $v_p\bigl(\prod_{i=0}^{m-1} (2q + 1 - 2i)\bigr) \ge \sum_{e=1}^\infty \lfloor m / p^e \rfloor = v_p(m!)$. For $p = 2$, Legendre's formula gives $v_2(m!) = \sum_{e=1}^\infty \lfloor m / 2^e \rfloor < \sum_{e=1}^\infty m / 2^e = m$, so $v_2(2^m m!) < 2m$. Hence $2^{2m} \binom{q + 1/2}{m}$ has nonnegative $p$-adic valuation at every prime $p$, so $2^{2m} T^{(k)}_{j + 2m, j} \in \mathbb{Z}$. $\square$

### Lemma 2 (All-$c$ Koebe convergence-disk obstruction)

For $c > 0$, let $\phi_c(w) := c w / (1 - w)^2$ be the Koebe biholomorphism from $\mathbb{D}$ onto $\mathbb{C} \setminus (-\infty, -c/4]$, with inverse $w_c(U) = (\zeta - 1)/(\zeta + 1)$ where $\zeta := \sqrt{1 + 4 U / c} \in \mathbb{H}_+$. Let $U_b = x_b + i y_b \in \mathbb{C} \setminus (-\infty, 0]$, $\rho_b := \lvert U_b \rvert > 0$, and $L(U_b) := 2 \rho_b^2 / (\rho_b + x_b)$. Then for every $U_0 > 0$:

1. If $U_0 \ge L(U_b)$, then $\lvert w_c(U_b) \rvert \le w_c(U_0)$ for **every** $c > 0$, with strict inequality $\lvert w_c(U_b) \rvert < w_c(U_0)$ unless $U_b = U_0$ (i.e., $y_b = 0$ and $U_0 = \rho_b$).
2. Conversely, if $U_0 < L(U_b)$, then $\lvert w_c(U_b) \rvert > w_c(U_0)$ for all sufficiently small $c > 0$.

*Proof.* Set $\tau := c / 4 > 0$. Since $U_b \notin (-\infty, 0]$, we have $x_b > -\rho_b$ (so $s := x_b / \rho_b \in (-1, 1]$ and $L(U_b) > 0$) and $U_b \notin (-\infty, -\tau]$, so $1 + U_b / \tau \in \mathbb{C} \setminus (-\infty, 0]$ and $\zeta_b = \sqrt{1 + U_b / \tau} \in \mathbb{H}_+$. For any $\zeta \in \mathbb{H}_+$ and $w = (\zeta - 1)/(\zeta + 1) \in \mathbb{D}$,

$$\frac{1 + \lvert w \rvert^2}{1 - \lvert w \rvert^2} = \frac{\lvert \zeta + 1 \rvert^2 + \lvert \zeta - 1 \rvert^2}{\lvert \zeta + 1 \rvert^2 - \lvert \zeta - 1 \rvert^2} = \frac{\lvert \zeta \rvert^2 + 1}{2 \operatorname{Re} \zeta} > 0.$$

Writing $S(U, \tau) := \bigl((\lvert \zeta \rvert^2 + 1) / (2 \operatorname{Re} \zeta)\bigr)^2$, the map $r \mapsto \bigl((1 + r^2)/(1 - r^2)\bigr)^2$ is strictly increasing on $[0, 1)$, so comparing $\lvert w_c(U_b) \rvert$ with $w_c(U_0) \in (0, 1)$ is equivalent to comparing $S(U_b, \tau) - 1$ with $S(U_0, \tau) - 1$. Let $\delta := \lvert U_b + \tau \rvert = \sqrt{(\tau + x_b)^2 + y_b^2} > 0$. Then $\delta^2 = \tau^2 + 2 \tau x_b + \rho_b^2$, $\lvert \zeta_b \rvert^2 = \delta / \tau$, and $4 (\operatorname{Re} \zeta_b)^2 = 2(\lvert \zeta_b \rvert^2 + \operatorname{Re}(\zeta_b^2)) = 2(\delta + \tau + x_b) / \tau > 0$ (since $\operatorname{Re} \zeta_b > 0$). Hence

$$S(U_b, \tau) - 1 = \frac{(\delta + \tau)^2}{2 \tau (\delta + \tau + x_b)} - 1 = \frac{\delta^2 - \tau^2 - 2 \tau x_b}{2 \tau (\delta + \tau + x_b)} = \frac{\rho_b^2}{2 \tau (\delta + \tau + x_b)}.$$

Specializing to $U_0 > 0$ ($x = \rho = U_0$, $\delta = U_0 + \tau$) gives $S(U_0, \tau) - 1 = U_0^2 / (4 \tau (U_0 + \tau))$. Multiplying by $4 \tau > 0$, we obtain

$$\operatorname{sgn}\bigl(w_c(U_0) - \lvert w_c(U_b) \rvert\bigr) = \operatorname{sgn}\left(\frac{U_0^2}{U_0 + \tau} - \frac{2 \rho_b^2}{\delta + \tau + x_b}\right).$$

For part 2, as $\tau \to 0^+$, $\delta \to \rho_b$, so the bracketed difference tends to $U_0 - L(U_b) < 0$; hence $\lvert w_c(U_b) \rvert > w_c(U_0)$ for all sufficiently small $c > 0$.

For part 1, the function $u \mapsto u^2 / (u + \tau)$ is strictly increasing on $(0, \infty)$ (derivative $u(u + 2\tau)/(u + \tau)^2 > 0$). At $u = L := L(U_b)$, using $2 \rho_b^2 = L(\rho_b + x_b)$,

$$L^2 (\delta + \tau + x_b) - 2 \rho_b^2 (L + \tau) = L\bigl(L(\delta + \tau - \rho_b) - (\rho_b + x_b)\tau\bigr) = \frac{L}{\rho_b + x_b}\Bigl(2 \rho_b^2 \delta - \bigl(2 \rho_b^3 + ((\rho_b + x_b)^2 - 2 \rho_b^2)\tau\bigr)\Bigr).$$

Let $B := 2 \rho_b^3 + ((\rho_b + x_b)^2 - 2 \rho_b^2)\tau$. If $B \le 0$, then $2 \rho_b^2 \delta - B \ge 2 \rho_b^2 \delta > 0$ strictly (note $s = 1$ gives $B = 2\rho_b^3 + 2\rho_b^2 \tau > 0$). If $B > 0$, expanding $(2 \rho_b^2 \delta)^2 - B^2$ with $x_b = s \rho_b$ and $\delta^2 = \rho_b^2 + 2 s \rho_b \tau + \tau^2$ yields

$$4 \rho_b^4 \delta^2 - B^2 = 4 \rho_b^5 (1 - s^2) \tau + \rho_b^4 \bigl(4 - (s^2 + 2 s - 1)^2\bigr) \tau^2 = 4 \rho_b^5 (1 - s^2) \tau + \rho_b^4 (1 - s)(3 + s)(1 + s)^2 \tau^2.$$

Since $s \in (-1, 1]$ and $\tau > 0$, both terms are nonnegative, and both are strictly positive whenever $s < 1$ (i.e., $y_b \ne 0$). Thus $2 \rho_b^2 \delta \ge B$, with equality only when $s = 1$ (where $U_b = \rho_b = L$). Combining with strict monotonicity of $u^2 / (u + \tau)$ for $U_0 > L$ yields part 1. $\square$

*Remark (Application to `branch.txt` and scope caveat).* At $t' = -0.25$, $\beta = 6$, $n = 0.875$, $t_y = 1$, upstream `branch.txt` reports numerical square-root branch points of $\mu(U)$ at $U_b = 0.136340 \pm 2.020749 i$ (`rect`) and $U_b = -0.146081 \pm 1.031281 i$ (`tilt`). By Lemma 2, the Koebe threshold $L(U_b)$ is `3.7952` (`rect`) and `2.4230` (`tilt`), both strictly below $U_0 = 4$ and $U_0 = 6$; thus if a response shares that singularity, $U = 6$ (and even $U = 4$) lies strictly outside the Koebe convergence disk for every $c > 0$. By Lemma 1(2), the hyperbolic exclusion threshold $c_{\max} = \sqrt{2(y_b^2 - x_b^2)}$ is `2.8513` (`rect`) and `1.4437` (`tilt`). At the two adjacent `dev.json` grid points $t' \in \{-0.2, -0.3\}$ ($\beta = 6$, $n = 0.875$; note $t' = -0.25$ itself is not in `dev.json`), our cross-cluster channel-`d` map scales are $c_d = 2.0561, 2.2618$ (`rect`, below `2.8513`) and $c_d = 1.2939, 1.2919$ (`tilt`, below `1.4437`). By contrast, channel-`q` gives $c_q = 2.8063, 3.2868$ (`rect`) and $c_q = 1.5535, 1.5228$ (`tilt`), slightly above $c_{\max}$ at three of those four adjacent points (giving $\lvert \varphi_{c_q}(U_b) \rvert = 0.7789 < \varphi_{c_q}(6) = 0.8770$ at `rect` $c_q = 3.2868$, and $\lvert \varphi_{c_q}(U_b) \rvert = 0.8791 < 0.9681$ and $0.9094 < 0.9693$ at `tilt` $c_q = 1.5535$ and $1.5228$, while `rect` $c_q = 2.8063 < 2.8513$ excludes $U_b$). Moreover, even when $U_b \notin \Omega_{c_d}$, Lemma 1(2) is strictly conditional: we do not prove that $d$, $q$, or $u$ is free of other singularities or zeros inside $\Omega_{c_{\mathrm{map}}}$ (in particular inside the double sector $\lvert \operatorname{Im} U \rvert \le \lvert \operatorname{Re} U \rvert$, which lies in $\Omega_c$ for every $c > 0$). Thus both channels are used as finite-order resummations, not proved $N \to \infty$ convergent expansions.

### Lemma 3 ($L_2$ Parseval radius $R_K$ and inverse order-2 radius $\rho_2$)

1. Let $K \ge 1$ be an integer and $g = (g_1, \dots, g_K) \in \mathbb{R}^K \setminus \{0\}$. Set $H := \min_{1 \le k \le K,\, g_k \ne 0} \lvert g_k \rvert^{-1/k} > 0$. Then $P_K(g; R) = \sum_{k=1}^K g_k^2 R^{2k} = 1$ has a unique positive root $R_K(g)$, satisfying $H / \sqrt{K} \le R_K(g) \le H$, and $g \mapsto R_K(g)$ is real-analytic on $\mathbb{R}^K \setminus \{0\}$. Writing $s_k := \lvert g_k \rvert H^k \in [0, 1]$ and $t_* := R_K(g) / H \in [1/\sqrt{K}, 1]$, after $B \ge 0$ bisection steps on $[1/\sqrt{K}, 1]$ in exact real arithmetic for $\sum_{k=1}^K s_k^2 t^{2k} = 1$, the midpoint $\hat{t}$ satisfies

   $$\frac{\lvert \hat{t} H - R_K(g) \rvert}{R_K(g)} \le (\sqrt{K} - 1) 2^{-(B + 1)}.$$

   For $K = 10$ and $B = 53$, $(\sqrt{10} - 1) 2^{-54} < 1.21 \times 10^{-16}$.
2. Define $\rho_2(g_1, g_2) := \sqrt{\bigl(g_1^2 + \sqrt{g_1^4 + 4 g_2^2}\bigr)/2}$ on $\mathbb{R}^2$. Then $\rho_2(0, 0) = 0$, $\rho_2(g_1, g_2) = 1 / R_2(g_1, g_2)$ for all $(g_1, g_2) \ne (0, 0)$, and for $S := \max(\lvert g_1 \rvert, \sqrt{\lvert g_2 \rvert}) > 0$ with $x_1 := (\lvert g_1 \rvert / S)^2$ and $x_2 := (\sqrt{\lvert g_2 \rvert} / S)^2$, we have $x_1, x_2 \in [0, 1]$, $\rho_2(g_1, g_2) = S \sqrt{(x_1 + \sqrt{x_1^2 + 4 x_2^2})/2}$, and $S \le \rho_2(g_1, g_2) \le \sqrt{2}\, S$. The function $\rho_2$ is continuous on $\mathbb{R}^2$ and real-analytic on $\mathbb{R}^2 \setminus \{(0, 0)\}$. For $u_1 = -a_1$ and $u_2 = -a_2 + \frac{3}{2} a_1^2$ (with $a_k = c_k / c_0$, $c_0 > 0$), we have $(u_1, u_2) = (0, 0)$ if and only if $(c_1, c_2) = (0, 0)$; whenever $c_2 \ne 0$, $c_1 \mapsto \rho_2(u_1, u_2)$ is even and real-analytic near $c_1 = 0$, and $\left.\frac{\partial \rho_2(u_1, u_2)}{\partial c_1}\right\rvert_{c_1 = 0} = 0$.

*Proof.*
1. For fixed $g \in \mathbb{R}^K \setminus \{0\}$, $P_K(g; 0) = 0$, $\lim_{R \to +\infty} P_K(g; R) = +\infty$, and $\partial_R P_K(g; R) = \sum_{k=1}^K 2 k g_k^2 R^{2k - 1} > 0$ for all $R > 0$. By continuity and strict monotonicity, $P_K(g; R) = 1$ has a unique root $R_K(g) > 0$. Since $P_K$ is a polynomial and $\partial_R P_K(g; R_K(g)) > 0$ everywhere on $\mathbb{R}^K \setminus \{0\}$, the real-analytic implicit function theorem implies that $R_K$ is real-analytic on $\mathbb{R}^K \setminus \{0\}$. Choosing $k_0$ with $H = \lvert g_{k_0} \rvert^{-1/k_0}$ gives $s_{k_0} = 1$, while for every $k \in \{1, \dots, K\}$, $s_k = \lvert g_k \rvert H^k \le 1$. Thus $\sum_{k=1}^K s_k^2 \cdot 1^{2k} \ge s_{k_0}^2 = 1$, and at $t = 1/\sqrt{K}$, $\sum_{k=1}^K s_k^2 K^{-k} \le \sum_{k=1}^K K^{-1} = 1$. Since $P_K(g; t H) = \sum_{k=1}^K s_k^2 t^{2k}$, monotonicity yields $1/\sqrt{K} \le t_* \le 1$, i.e., $H/\sqrt{K} \le R_K(g) \le H$. After $B$ bisection steps starting from $[1/\sqrt{K}, 1]$ in exact real arithmetic, the bracketing interval contains $t_*$ and has length $(1 - 1/\sqrt{K}) 2^{-B}$, so $\lvert \hat{t} - t_* \rvert \le (1 - 1/\sqrt{K}) 2^{-(B+1)}$. Dividing by $t_* \ge 1/\sqrt{K}$ yields $\lvert \hat{t} H - R_K(g) \rvert / R_K(g) = \lvert \hat{t} - t_* \rvert / t_* \le (\sqrt{K} - 1) 2^{-(B+1)}$. For $K = 10$ and $B = 53$, $\sqrt{10} < 1 + 121 \cdot 2^{54} / 10^{18}$ (since $1 + 121 \cdot 2^{54} / 10^{18} > 3.179$ and $3.179^2 = 10.106041 > 10$; verified exactly in `verify.py`, where the actual value is $1.2003\ldots \times 10^{-16}$). (In IEEE-754 binary64, rounding of `log`, `exp`, and the polynomial adds a few ulps; `verify.py` checks the observed residuals directly.)

2. Clearly $\rho_2(0, 0) = 0$. For $(g_1, g_2) \ne (0, 0)$, substituting $R = 1/\rho$ ($\rho > 0$) into $g_1^2 R^2 + g_2^2 R^4 = 1$ gives $\rho^4 - g_1^2 \rho^2 - g_2^2 = 0$. Setting $y = \rho^2$, the discriminant $\Delta := g_1^4 + 4 g_2^2$ is strictly positive and $\sqrt{\Delta} \ge g_1^2$, so $(g_1^2 - \sqrt{\Delta})/2 \le 0$ and $(g_1^2 + \sqrt{\Delta})/2 > 0$ (strictly, since either $g_1 \ne 0$ or $g_2 \ne 0$). Thus the unique positive root is $\rho = \sqrt{(g_1^2 + \sqrt{\Delta})/2} = \rho_2(g_1, g_2) = 1 / R_2(g_1, g_2)$. With $S = \max(\lvert g_1 \rvert, \sqrt{\lvert g_2 \rvert}) = 1 / H > 0$, we have $x_1 = g_1^2 / S^2 \in [0, 1]$ and $x_2 = \lvert g_2 \rvert / S^2 \in [0, 1]$, so $S^2 (x_1 + \sqrt{x_1^2 + 4 x_2^2}) = g_1^2 + \sqrt{g_1^4 + 4 g_2^2}$, giving the scaled identity; inverting $H/\sqrt{2} \le R_2 \le H$ yields $S \le \rho_2 \le \sqrt{2}\, S$. Continuity on $\mathbb{R}^2$ follows from continuity of $\sqrt{\cdot}$ on $[0, \infty)$ (note $\rho_2$ is not differentiable at $(0, 0)$), and real-analyticity on $\mathbb{R}^2 \setminus \{(0, 0)\}$ follows because both $\Delta$ and $(g_1^2 + \sqrt{\Delta})/2$ are strictly positive there. Finally, $u_1 = -a_1 = 0$ and $u_2 = -a_2 + \frac{3}{2} a_1^2 = 0$ hold jointly if and only if $a_1 = a_2 = 0$, i.e., $c_1 = c_2 = 0$. When $c_2 \ne 0$, $(u_1, u_2)\rvert_{c_1 = 0} = (0, -a_2) \ne (0, 0)$, so $c_1 \mapsto \rho_2(u_1, u_2)$ is a composition of real-analytic maps near $c_1 = 0$; since $u_1^2 = a_1^2$ and $u_2 = -a_2 + \frac{3}{2} a_1^2$ are both unchanged under $c_1 \mapsto -c_1$, it is even in $c_1$, and its derivative at $c_1 = 0$ vanishes. $\square$

### Lemma 4 (Formal-series recurrences and $\log(1 + z)/z$ Taylor remainder)

1. Let $a(Z) = 1 + \sum_{k=1}^\infty a_k Z^k \in \mathbb{R}[[Z]]$ and $\gamma \in \mathbb{R}$. Then $b(Z) := a(Z)^\gamma = \sum_{k=0}^\infty b_k Z^k$ satisfies $b_0 = 1$ and $b_k = \frac{1}{k} \sum_{j=1}^k (j \gamma - (k - j)) a_j b_{k - j}$ for all $k \ge 1$.
2. Let $u(Z) = \sum_{k=1}^\infty u_k Z^k \in \mathbb{R}[[Z]]$ ($u_0 = 0$) and define $g_p(Z) := \sum_{m=1}^\infty \frac{p^{m-1}}{m!} u(Z)^m \in \mathbb{R}[p][[Z]]$. Then $g_p(Z) = \sum_{k=0}^\infty g_k(p) Z^k$ satisfies $g_0(p) = 0$ and

   $$g_k(p) = u_k + \frac{p}{k} \sum_{j=1}^{k-1} j u_j g_{k - j}(p) \qquad (k \ge 1),$$

   and each $g_k(p)$ is a polynomial in $p$ of degree at most $k - 1$ (for $k \ge 1$).
3. Let $\Lambda(z) := \log(1 + z)/z$ for $z \in (-1, \infty) \setminus \{0\}$ and $\Lambda(0) := 1$. For every $z \in (-1, 1)$,

   $$\left\lvert \Lambda(z) - \left(1 - \frac{z}{2} + \frac{z^2}{3} - \frac{z^3}{4}\right) \right\rvert \le \frac{\lvert z \rvert^4}{5 (1 - \lvert z \rvert)}.$$

   For $\lvert z \rvert < 10^{-4}$, this bound is strictly less than $\frac{1}{49995 \times 10^{12}} < 2.0003 \times 10^{-17} < 2^{-53}$.

*Proof.*
1. By definition $b(Z) = \exp(\gamma \log a(Z))$ satisfies $b_0 = 1$ and $a(Z) b'(Z) = \gamma a'(Z) b(Z)$ in $\mathbb{R}[[Z]]$. Extracting $[Z^{k-1}]$ for $k \ge 1$ gives $k b_k + \sum_{j=1}^{k-1} (k - j) a_j b_{k - j} = \sum_{j=1}^k j \gamma a_j b_{k - j}$. Moving the sum to the right (noting $(k - j) = 0$ at $j = k$) and dividing by $k$ yields the recurrence.
2. Since $u(Z) \in Z \mathbb{R}[[Z]]$, $u(Z)^m \in Z^m \mathbb{R}[[Z]]$, so only terms $1 \le m \le k$ contribute to $[Z^k] g_p(Z)$; in particular $g_0(p) = 0$ and $g_k(p) \in \mathbb{R}[p]$ has degree at most $k - 1$ for $k \ge 1$. Moreover, $1 + p g_p(Z) = \sum_{m=0}^\infty \frac{p^m}{m!} u(Z)^m = \exp(p u(Z))$. Differentiating formally with respect to $Z$ gives $g_p'(Z) = u'(Z) \sum_{m=1}^\infty \frac{p^{m-1}}{(m-1)!} u(Z)^{m-1} = u'(Z)(1 + p g_p(Z)) = u'(Z) + p u'(Z) g_p(Z)$ (valid for all $p$, including $p = 0$). Extracting $[Z^{k-1}]$ for $k \ge 1$ and using $g_0(p) = 0$ gives $k g_k(p) = k u_k + p \sum_{j=1}^{k-1} j u_j g_{k - j}(p)$; dividing by $k$ yields the recurrence.
3. For $z \in (-1, 1)$, the Mercator series $\log(1 + z) = \sum_{m=1}^\infty \frac{(-1)^{m-1}}{m} z^m$ gives $\Lambda(z) = \sum_{m=1}^\infty \frac{(-1)^{m-1}}{m} z^{m-1}$ (also at $z = 0$), converging absolutely. By the triangle inequality,

   $$\left\lvert \sum_{m=5}^{\infty} \frac{(-1)^{m-1}}{m} z^{m-1} \right\rvert \le \sum_{m=5}^{\infty} \frac{\lvert z \rvert^{m-1}}{m} \le \frac{1}{5} \sum_{m=5}^{\infty} \lvert z \rvert^{m-1} = \frac{\lvert z \rvert^4}{5 (1 - \lvert z \rvert)}.$$

   Since $t \mapsto t^4 / (5(1 - t))$ is strictly increasing on $[0, 1)$, for $\lvert z \rvert < 10^{-4}$ it is strictly less than $10^{-16} / (5 \cdot 0.9999) = 1 / (49995 \times 10^{12})$. Because $49995 \times 20003 = 1{,}000{,}049{,}985 > 10^9$ and $2^{53} = 9{,}007{,}199{,}254{,}740{,}992 < 49995 \times 10^{12}$ (indeed $20003 \times 2^{53} < 2.01 \times 10^4 \times 10^{16} < 10^{21}$), we obtain $1 / (49995 \times 10^{12}) < 2.0003 \times 10^{-17} < 2^{-53}$. $\square$

### Lemma 5 (Exact Taylor matching and large-$U$ asymptotics of $\hat{d}$ and $\hat{q}$)

Consider the exact-arithmetic estimators $\hat{d}$ and $\hat{q}$ of Sections 2.2–2.3 (using exact $\Lambda$ and without the finite-precision `_EXP_LIMIT` guard). Fix $c = (c_0, \dots, c_{10}) \in \mathbb{R}^{11}$ with $c_0 > 0$, $p_0, \alpha_q \in \mathbb{R}$, and $f_d, f_q > 0$.

1. **Channel `d` Taylor matching:** There exists $\delta_d > 0$ such that $\hat{d}(c; U)$ is defined and strictly positive for all $U \in (-\delta_d, \delta_d)$, and as $U \to 0$,

   $$\hat{d}(c; U) = \sum_{k=0}^{9} c_k U^k + O(U^{10}).$$

2. **Channel `q` Taylor matching and large-$U$ asymptotic:** There exists $\delta_q > 0$ such that $\hat{q}(c; U)$ is defined and strictly positive for all $U \in (-\delta_q, \delta_q)$, and as $U \to 0$,

   $$\hat{q}(c; U) = \sum_{k=0}^{10} c_k U^k + O(U^{11}).$$

   Moreover, when $(c_1, \dots, c_{10}) \ne 0$, for every $U \ge 0$ with $x = U / c_{\mathrm{map}}$ and $r = \sqrt{1 + x^2}$, we have $1 - \varphi_{c_{\mathrm{map}}}(U) = 1 / (r(r + x)) = c_{\mathrm{map}}^2 / (2 U^2) + O(U^{-4})$ as $U \to +\infty$. If $H_1 := \sum_{m=0}^{10} h_m > 0$, then $\hat{q}(c; U)$ is defined for all sufficiently large $U$ and satisfies $\hat{q}(c; U) = \frac{c_0}{H_1} (c_{\mathrm{map}}^2 / 2)^{\alpha_q} U^{-2\alpha_q} (1 + O(U^{-2}))$ as $U \to +\infty$.

3. **Channel `d` large-$U$ caveat:** When $(c_1, c_2) \ne (0, 0)$ and $p_0 > 0$, we have $\rho_2(u) > 0$ and $V(U) = O(U^{11})$ as $U \to +\infty$ (whereas at fixed $p$, $V(U) = O(U^3)$; here each $g_j(p(U))$ also contributes up to $O(U^{j-1})$). Consequently, along any sequence $U_n \to +\infty$ with $V(U_n) \ge 0$, $0 \le \hat{u}(U_n) = O((\log U_n) / U_n) \to 0$ and $\hat{d}(c; U_n) \to c_0$ (in particular, $\hat{d}$ neither decays to $0$ nor decays as $U^{-3/2}$ along such a sequence; and if $1 + p(U) V(U) \le 0$, $\hat{d}(c; U)$ is undefined).

*Proof.*
1. If $c_1 = \dots = c_{10} = 0$, then $\hat{d}(c; U) = c_0$ for all $U \in \mathbb{R}$ and the claim is trivial. Otherwise, let $k_0 \in \{1, \dots, 10\}$ be the smallest index with $c_{k_0} \ne 0$; by Lemma 4(1) with $\gamma = -2$, $u_1 = \dots = u_{k_0 - 1} = 0$ and $u_{k_0} = -a_{k_0} \ne 0$, so $R_{10}(u) > 0$, $c_{\mathrm{map}} = f_d R_{10}(u) > 0$, and $\rho_2 = \rho_2(u_1, u_2) \ge 0$ are fixed constants independent of $U$. Let $P(Z) := \sum_{k=0}^{10} c_k Z^k$. Choose $\delta_0 \in (0, c_{\mathrm{map}} / \sqrt{2})$ such that $P(Z) \ne 0$ on the complex disk $\{\lvert Z \rvert < \delta_0\}$ (possible since $P(0) = c_0 > 0$). Then $\tilde{u}(Z) := ((c_0 / P(Z))^2 - 1)/2$ is holomorphic on $\{\lvert Z \rvert < \delta_0\}$ with $\tilde{u}(0) = 0$ and Taylor coefficients $u_1, \dots, u_{10}$ through $Z^{10}$. Since $E(z) := \sum_{m=1}^\infty z^{m-1} / m!$ is entire, $G(Z, p) := \tilde{u}(Z) E(p \tilde{u}(Z))$ is jointly holomorphic on $\{\lvert Z \rvert < \delta_0\} \times \mathbb{C}$, with $[Z^j] G(Z, p) = g_j(p)$ for $0 \le j \le 9$ by Lemma 4(2).

   Choose $r_0 \in (0, 1)$ such that $\lvert \psi_{c_{\mathrm{map}}}(w) \rvert < \delta_0$ for $\lvert w \rvert < r_0$. Then $H(w, p) := (1 - w^2)^{3/2} G(\psi_{c_{\mathrm{map}}}(w), p)$ is jointly holomorphic on $\{\lvert w \rvert < r_0\} \times \mathbb{C}$. Because $\psi_{c_{\mathrm{map}}}(w)^j = c_{\mathrm{map}}^j w^j (1 - w^2)^{-j/2} \in w^j \mathbb{C}[[w]]$, terms $j \ge 10$ do not contribute to $[w^m] H(w, p)$ for $0 \le m \le 9$, and Lemma 1(3) gives $[w^m] H(w, p) = \sum_{j=0}^m T^{(3)}_{m, j} c_{\mathrm{map}}^j g_j(p) =: h_m(p)$. Hence $H(w, p) - \sum_{m=0}^9 h_m(p) w^m = w^{10} Q(w, p)$, where $Q$ is jointly holomorphic on $\{\lvert w \rvert < r_0\} \times \mathbb{C}$ (in particular bounded on $\{\lvert w \rvert \le r_0 / 2\} \times \{\lvert p \rvert \le 1\}$).

   Now let $U \in \mathbb{R}$ be small enough that $\lvert U \rvert < \delta_0$, $\lvert w(U) \rvert \le r_0 / 2$ (where $w(U) = \varphi_{c_{\mathrm{map}}}(U) = U / \sqrt{U^2 + c_{\mathrm{map}}^2}$, so $\lvert w(U) \rvert \le \lvert U \rvert / c_{\mathrm{map}}$), and $\lvert p(U) \rvert \le 1$ (where $p(U) := p_0 \rho_2 U$). Multiplying by $r^3 = (1 - w(U)^2)^{-3/2} = 1 + O(U^2)$ and using $\psi_{c_{\mathrm{map}}}(w(U)) = U$ yields

   $$V(U) = G(U, p(U)) - r^3 w(U)^{10} Q(w(U), p(U)) = G(U, p(U)) + O(U^{10})$$

   as $U \to 0$. Since $\tilde{u}(U) = O(U)$ and $p(U) = O(U)$, both $G(U, p(U))$ and $V(U)$ are $O(U)$, so $p(U) G(U, p(U))$ and $p(U) V(U)$ are $O(U^2)$. Define $\Phi(v, p) := v \Lambda(p v)$ on $\{(v, p) \in \mathbb{R}^2 : 1 + p v > 0\}$. Then $\Phi(G(U, p), p) = \tilde{u}(U)$ identically (for $p \ne 0$, $1 + p G(U, p) = \exp(p \tilde{u}(U))$; for $p = 0$, $G(U, 0) = \tilde{u}(U)$ and $\Lambda(0) = 1$), and $\partial_v \Phi(v, p) = 1 / (1 + p v)$ (both for $p \ne 0$ and for $p = 0$). Shrinking to $\lvert U \rvert < \delta_d$ so that $\lvert p(U) v \rvert \le 1/2$ on the segment between $G(U, p(U))$ and $V(U)$, the mean value theorem gives $\lvert \hat{u}(U) - \tilde{u}(U) \rvert \le 2 \lvert V(U) - G(U, p(U)) \rvert = O(U^{10})$. Shrinking $\delta_d > 0$ further so that $P(U) > 0$, $1 + 2 \tilde{u}(U) \ge 1/2$, and $1 + 2 \hat{u}(U) \ge 1/2$ on $(-\delta_d, \delta_d)$, the function $t \mapsto t^{-1/2}$ is Lipschitz on $[1/2, \infty)$ (derivative bounded in magnitude by $\sqrt{2}$), giving $\hat{d}(c; U) = c_0 (1 + 2 \hat{u}(U))^{-1/2} = c_0 (1 + 2 \tilde{u}(U))^{-1/2} + O(U^{10}) = P(U) + O(U^{10}) = \sum_{k=0}^9 c_k U^k + O(U^{10})$.

2. If $c_1 = \dots = c_{10} = 0$, $\hat{q}(c; U) = c_0$ identically. Otherwise $R_{10}(a) > 0$ and $c_{\mathrm{map}} = f_q R_{10}(a) > 0$. With $P(Z) = \sum_{k=0}^{10} c_k Z^k$, $\tilde{b}(Z) := c_0 / P(Z)$ is holomorphic near $0$ with $\tilde{b}(0) = 1$ and Taylor coefficients $b_0, \dots, b_{10}$ through $Z^{10}$ (Lemma 4(1)). By Lemma 1(3) and the binomial expansion of $(1 - w)^{\alpha_q}$, $(1 - w)^{\alpha_q} \tilde{b}(\psi_{c_{\mathrm{map}}}(w)) = \sum_{m=0}^{10} h_m w^m + O(w^{11})$ as $w \to 0$, with $h_0 = 1$. Substituting $w = \varphi_{c_{\mathrm{map}}}(U) = O(U)$ gives $D(U) = (1 - w)^{\alpha_q} (c_0 / P(U)) + O(U^{11}) = 1 + O(U)$. Choosing $\delta_q > 0$ so that $P(U) > 0$ and $D(U) \ge 1/2$ on $(-\delta_q, \delta_q)$, we have $\hat{q}(c; U) > 0$ and $\hat{q}(c; U) = c_0 (1 - w)^{\alpha_q} / D(U) = P(U) + O(U^{11})$ as $U \to 0$.

   For $x \ge 0$ and $r = \sqrt{1 + x^2}$, $1 - x/r = (r - x)/r = (r^2 - x^2)/(r(r + x)) = 1/(r(r + x))$. For $x \ge 1$, $r = x (1 + x^{-2})^{1/2} = x(1 + \frac{1}{2} x^{-2} + O(x^{-4}))$, so $r(r + x) = 2 x^2 (1 + \frac{3}{4} x^{-2} + O(x^{-4}))$ and $1 - w = \frac{1}{2 x^2} (1 + O(x^{-2})) = c_{\mathrm{map}}^2 / (2 U^2) + O(U^{-4})$ as $U \to +\infty$. If $H_1 = \sum_{m=0}^{10} h_m > 0$, then since $D(U) - H_1 = \sum_{m=1}^{10} h_m (w^m - 1) = O(1 - w) = O(U^{-2})$, we have $D(U) = H_1 (1 + O(U^{-2})) > 0$ for all sufficiently large $U$, and $(1 - w)^{\alpha_q} = (c_{\mathrm{map}}^2 / 2)^{\alpha_q} U^{-2\alpha_q} (1 + O(U^{-2}))$, yielding the stated asymptotic.

3. When $(c_1, c_2) \ne (0, 0)$, Lemma 3(2) gives $\rho_2(u) > 0$, so $p(U) = p_0 \rho_2(u) U > 0$ for $U > 0$. By Lemma 4(2), $g_0 = 0$ and $\lvert g_j(p(U)) \rvert = O(U^{j - 1}) = O(U^8)$ for $1 \le j \le 9$ as $U \to +\infty$. Since $\lvert w(U) \rvert < 1$ and $r^3 = (1 + (U/c_{\mathrm{map}})^2)^{3/2} = O(U^3)$, we obtain $\lvert V(U) \rvert = O(U^{11})$. Hence there exists $C > 0$ such that $1 + p(U_n) V(U_n) \le 1 + C U_n^{12}$ for all sufficiently large $n$ (with $U_n \ge 1$) along any sequence $U_n \to +\infty$ with $V(U_n) \ge 0$, so $0 \le \hat{u}(U_n) = \log(1 + p(U_n) V(U_n)) / (p_0 \rho_2(u) U_n) \le \log(1 + C U_n^{12}) / (p_0 \rho_2(u) U_n) = O((\log U_n) / U_n) \to 0$, and therefore $\hat{d}(c; U_n) = c_0 (1 + 2 \hat{u}(U_n))^{-1/2} \to c_0$. $\square$

### Lemma 6 (Exact amplitude homogeneity, coupling-scale equivariance, and normalization invariance)

Consider the exact-arithmetic estimators $\hat{d}$ and $\hat{q}$ of Sections 2.2–2.3. Fix $p_0, \alpha_q \in \mathbb{R}$ and $f_d, f_q > 0$.

1. For every $c = (c_0, \dots, c_{10}) \in \mathbb{R}^{11}$ with $c_0 > 0$, every $\eta > 0$, every $\lambda > 0$, and every $U \in \mathbb{R}$, set $c^{(\eta, \lambda)}_k := \eta \lambda^{-k} c_k$ ($0 \le k \le 10$). Then for each $\hat{f} \in \{\hat{d}, \hat{q}\}$, $\hat{f}(c^{(\eta, \lambda)}; \lambda U)$ is defined if and only if $\hat{f}(c; U)$ is defined, and whenever defined,

   $$\hat{f}\bigl(c^{(\eta, \lambda)}; \lambda U\bigr) = \eta\, \hat{f}(c; U) > 0.$$

2. In particular, when $U \ne 0$ and $(c_1, \dots, c_{10}) \ne 0$, setting $H_a := \min_{1 \le k \le 10,\, c_k \ne 0} \lvert c_k / c_0 \rvert^{-1/k} > 0$, $\tilde{a}_k := (c_k / c_0) H_a^k$, and $\tilde{U} := U / H_a$ yields $\tilde{a}_0 = 1$, $\max_{1 \le k \le 10} \lvert \tilde{a}_k \rvert = 1$, and $\hat{f}(c; U) = c_0 \hat{f}(\tilde{a}; \tilde{U})$ (with identical domain of definition).

*Proof.*
1. If $U = 0$ or $c_1 = \dots = c_{10} = 0$, then $\lambda U = 0$ or $c^{(\eta, \lambda)}_1 = \dots = c^{(\eta, \lambda)}_{10} = 0$, and both sides equal $\eta c_0 > 0$. Suppose now that $U \ne 0$ and $(c_1, \dots, c_{10}) \ne 0$. Then $a^{(\eta, \lambda)}_k = c^{(\eta, \lambda)}_k / c^{(\eta, \lambda)}_0 = \lambda^{-k} a_k$ for $0 \le k \le 10$. By induction on $k$ in Lemma 4(1) (base case $k = 0$: $1 = \lambda^0 \cdot 1$; step: $a_j b_{k-j}$ scales by $\lambda^{-j} \lambda^{-(k-j)} = \lambda^{-k}$), both $b^{(\eta, \lambda)}_k = \lambda^{-k} b_k$ and $u^{(\eta, \lambda)}_k = \lambda^{-k} u_k$ hold for all $0 \le k \le 10$. As in Lemma 5(1), both $(a_1, \dots, a_{10})$ and $(u_1, \dots, u_{10})$ are nonzero. For any nonzero $g \in \mathbb{R}^{10}$ and $g^{(\lambda)}_k = \lambda^{-k} g_k$, $P_{10}(g^{(\lambda)}; \lambda R_{10}(g)) = \sum_{k=1}^{10} \lambda^{-2k} g_k^2 \lambda^{2k} R_{10}(g)^{2k} = 1$, so uniqueness in Lemma 3(1) gives $R_{10}(g^{(\lambda)}) = \lambda R_{10}(g)$. Thus $c^{(\eta, \lambda)}_{\mathrm{map}} = \lambda c_{\mathrm{map}}$ for both channels, and $x = (\lambda U) / (\lambda c_{\mathrm{map}}) = U / c_{\mathrm{map}}$, $r = \sqrt{1 + x^2}$, $w = x/r$, and $1 - w > 0$ are all invariant.

   For channel `d`, since $\lambda > 0$, $\rho_2(\lambda^{-1} u_1, \lambda^{-2} u_2) = \sqrt{(\lambda^{-2} u_1^2 + \sqrt{\lambda^{-4} u_1^4 + 4 \lambda^{-4} u_2^2})/2} = \lambda^{-1} \rho_2(u_1, u_2)$ (including when $u_1 = u_2 = 0$). Hence $p^{(\eta, \lambda)} = p_0 (\lambda U) (\lambda^{-1} \rho_2(u)) = p_0 U \rho_2(u) = p$ is invariant. Induction on $k$ in Lemma 4(2) then gives $g^{(\eta, \lambda)}_k(p) = \lambda^{-k} g_k(p)$ for $0 \le k \le 9$. Thus every product $(c_{\mathrm{map}})^j g_j(p)$ is invariant, so $V$, $1 + p V$, $\hat{u}$, and $1 + 2 \hat{u}$ are invariant. The feasibility conditions $1 + p V > 0$ and $1 + 2 \hat{u} > 0$ therefore coincide, and multiplying $(1 + 2 \hat{u})^{-1/2} > 0$ by $c^{(\eta, \lambda)}_0 = \eta c_0$ gives $\eta \hat{d}(c; U) > 0$.

   For channel `q`, every product $(c_{\mathrm{map}})^j b_j$ is invariant, so every $h_m$ and $D(U)$ are invariant. Thus the feasibility condition $D(U) > 0$ coincides, and multiplying $(1 - w)^{\alpha_q} / D(U) > 0$ by $\eta c_0$ gives $\eta \hat{q}(c; U) > 0$.

2. Apply part 1 with $\eta = 1 / c_0 > 0$ and $\lambda = 1 / H_a > 0$, so $c^{(\eta, \lambda)}_k = (c_k / c_0) H_a^k = \tilde{a}_k$ and $\lambda U = U / H_a = \tilde{U}$. By definition of $H_a$, $\lvert \tilde{a}_k \rvert = \lvert c_k / c_0 \rvert H_a^k \le 1$ for all $1 \le k \le 10$, with equality at an index attaining the minimum. $\square$

---

## 4. Compliance audit for Conditions 1, 2, and 3

### 4.1 Condition 1 (Origin of every constant and transform in `rule.py`)

Every continuous parameter fitted against $U > 0$ response values — $(p_0, f_d)$ for channel `d` and $(\alpha_q, f_q)$ for channel `q` — is computed by `train(instances)` solely from the single training cluster passed to it.

**Structural integer orders and algebraic transforms.** All seven model integer orders and degrees are at most 10 (`ORDER_D = 9`, `ORDER_Q = 10`, `POWER_D = 2`, `ASYMP_DEG_D = 3`, `LOW_SCALE_ORDER_D = 2`, `POWER_Q = 1`, `SCALE_ORDER = 10`). They were selected by inspecting the three official datasets (`dev.json`, `fresh.json`, and `aniso.json`) only — we do not claim they were derived without inspecting those three files — and choosing orders by looking at the three data files is explicitly permitted by Condition 1. Their sensitivity under refitting is disclosed in Table 6 (Section 5.5):
- `POWER_D = 2` and `POWER_Q = 1`: integer inverse-susceptibility powers in $u = (a^{-2} - 1)/2$ and $b = a^{-1}$. Here $1/2 = 1/q$ (with $q =$ `POWER_D` $= 2$) is the unit-slope Box-Cox normalization $\phi_q(a) = (a^{-q} - 1)/q$ satisfying $\phi_q(1) = 0$ and $\phi_q'(1) = -1$ (so $u_0 = 0$ and $u_1 = -a_1$; Table 6 also reports unnormalized $u = a^{-2} - 1$ and `POWER_D` $\in \{0, 1, 2, 3\}$).
- `ASYMP_DEG_D = 3`: integer degree $3$ of the prefactor $(\sqrt{1 + (U/c_{\mathrm{map}})^2})^3 = (1 - w^2)^{-3/2}$. The half-integer $-3/2$ is not a tuned fractional exponent; the factor $1/2$ comes solely from the square root in $\psi_c(w) = c w / \sqrt{1 - w^2}$, and because $g_0 = 0$, the prefactor is identically equivalent to factoring out the cubic polynomial $U(1 + U^2 / c_{\mathrm{map}}^2)$. (For $p_0 > 0$, this prefactor does **not** yield $U^{-3/2}$ decay of $\hat{d}(U)$ as $U \to +\infty$; see Lemma 5(3).)
- `LOW_SCALE_ORDER_D = 2` and `SCALE_ORDER = 10`: integer orders of the two $L_2$ Parseval radii $R_2(u)$ and $R_{10}$ (both $\le 10$; $10$ is the full available series order).
- `ORDER_D = 9` and `ORDER_Q = 10`: integer truncation orders in $w$ (both $\le 10$). On the training data, `ORDER_D = 9` achieves the lowest `dev.json` `rect` training loss (`0.0255`) among $N \in \{6, 7, 8, 9, 10\}$, and `ORDER_Q = 10` achieves the lowest `q` training loss on both clusters among $N \in \{8, 9, 10\}$; however, refitting `d` on `dev.json` `rect` is sensitive to `ORDER_D` (falling to `60`–`63/102` at $N \in \{6, 7, 8, 10\}$) and refitting `q` at $N = 9$ drops to `81/102`, as reported in Section 5.5.
- `g_p(Z) = (exp(p u(Z)) - 1) / p`: normalized exponential deformation of $u$ with $g_p(0) = 0$, $g_p'(0) = u'(0)$, $\lim_{p \to 0} g_p = u$, and exact inverse $u = \log(1 + p g_p) / p$, containing no hardcoded numeric parameter (its single scale $p_0$ is fitted by `train`).
- Unweighted objective: equal unit weights on the two exact-value couplings $U = 4$ and $U = 6$ supplied in `dev.json`, with no noise-penalty constant.

**Exhaustive AST numeric-literal inventory.** `verify.py` parses `rule.py` and confirms that it contains exactly 26 distinct numeric AST literals (17 `float`, 9 `int`; 170 total occurrences: 86 `float` and 84 `int`). Table 1 accounts for every one of them (plus the derived `F_MAX = math.sqrt(2.0)` from $\operatorname{dist}(0, \partial\Omega_c) = c/\sqrt{2} \le R_{10}$ and the coupling-key strings `"4"` and `"6"`). The three integer literals exceeding 10 (`53`, `64`, `500`) and the floating-point control literals (`0.05` at L66 matching partial-credit item 3's `F_MIN` and at L83 as `_NM_STEP_LF`, `1e-4`, `500.0`, `100.0`, `1e-3` at L76 and L82, `1e-8`, `1e-10`, `0.1`, together with the box bounds `0.0` and `10.0`) are all non-binding numerical-precision or optimizer-discretization controls (verified in the invariance table of Section 5.1), never model orders, degrees, or $U > 0$-tuned numbers.

| AST type & literal | Count | Lines in `rule.py` | Symbol / role | Derivation / justification without $U > 0$ values |
|---|---:|---|---|---|
| `int` `0` | 26 | 93, 112, 119, 121, 161, 226, 248, 253, 330, 355, 376, 379, 392, 395, 426, 437, 482, 488, 490, 508, 510 | Array indices/axes, loop guard, `k_deg = 0` in `_M_Q` | Standard indexing and zero prefactor degree in $T^{(0)}$ ($\le 10$). |
| `int` `1` | 43 | 57, 60, 92, 102, 103, 106, 111–114, 123, 125, 136, 138, 162, 165, 166, 173, 174, 178, 199, 221, 229, 234, 247, 249, 301, 303, 310, 319, 320, 330, 356, 386, 394, 433, 437, 461, 521 | `POWER_Q = 1` (L57), slice/index offsets, `ndim = 1`, `axis = 1` | Integer inverse power $1 \le 10$ and standard indexing. |
| `int` `2` | 8 | 53, 54, 92, 95, 205, 206, 333 | `POWER_D` (L53), `LOW_SCALE_ORDER_D` (L54), even-step `2*m` (L92, 95), squaring `** 2` (L205, 206, 333) | Integer orders $\le 10$, parity of $w^2$ in $\psi_c$, $L_2$ norm and quadratic box penalty. |
| `int` `3` | 1 | 55 | `ASYMP_DEG_D` | Integer degree $3 \le 10$ of $r^3 = (\sqrt{1 + (U/c)^2})^3$. |
| `int` `9` | 1 | 56 | `ORDER_D` | Integer truncation order $9 \le 10$ for channel `d`. |
| `int` `10` | 2 | 58, 59 | `ORDER_Q` (L58), `SCALE_ORDER` (L59) | Integer orders $10 \le 10$ (full available series order). |
| `int` `53` | 1 | 72 | `_BISECT_STEPS` | IEEE-754 binary64 significand width (53 bits); gives exact-arithmetic relative error $< 1.21 \times 10^{-16}$ (Lemma 3(1)). |
| `int` `64` | 1 | 77 | `_GRID_N` | Coarse-grid nodes per axis ($2^6$); non-binding (doubling to `128` with tightened tolerances and altered simplex/grid-min shifts optima by at most `5.02e-9`). |
| `int` `500` | 1 | 80 | `_NM_MAXITER` | Nelder-Mead iteration cap; non-binding (raising to `1000` with tightened tolerances shifts optima by at most `5.02e-9`). |
| `float` `0.0` | 34 | 68, 149, 167, 171, 175, 203, 208, 220, 222, 225, 227–230, 236, 242–245, 251, 291, 316, 321, 379, 451, 482, 488, 508 | `PARAM_MIN = 0.0` (L68), zero comparisons, `u_0 = 0`, `rho_2(0,0) = 0`, dummy/safe-fill zeros | Additive identity; `PARAM_MIN` is non-binding (all optima $> 0$, verified on widened $[-10, 100]$). |
| `float` `1.0` | 24 | 91, 94, 103, 121, 148, 151, 152, 179, 189, 194, 204, 248, 278, 290, 292, 314, 316, 322, 445, 447, 452 | Multiplicative identity, `a_0 = 1`, `z > -1.0` (L148), unit Parseval RHS (L189), constant-series fallback (L194), safe-fill ones | Algebraic identity and dimensionless unit $L_2$ variation; L194 fallback is unreachable in `_eval_*_single` (handled by `_normalize_single`) and on all nonconstant training rows. |
| `float` `0.5` | 5 | 90, 151, 182, 192, 207 | `(k - j)/2` (L90), $-z/2$ in $\Lambda(z)$ (L151), bisection midpoint (L182, 192), quadratic formula `/2` (L207) | Exact mathematical constant $1/2$ from Lemmas 1, 3, and 4. |
| `float` `0.25` | 1 | 151 | $-z^3/4$ in $\Lambda(z)$ | Exact Taylor coefficient $1/4$ of $\log(1 + z)/z$ (Lemma 4(3)). |
| `float` `2.0` | 2 | 67, 207 | `F_MAX = math.sqrt(2.0)` (L67), `2.0 * x2` in `hypot(x1, 2*x2)` (L207) | L67: $\operatorname{dist}(0, \partial\Omega_c) = c/\sqrt{2} \le R_{10} \iff f \le \sqrt{2}$ (Lemma 1(1)), non-binding (widened to `20.0`). L207: $\sqrt{x_1^2 + 4 x_2^2}$ in Lemma 3(2). |
| `float` `3.0` | 1 | 151 | `1.0 / 3.0` in $\Lambda(z)$ | Exact Taylor coefficient $1/3$ of $\log(1 + z)/z$ (Lemma 4(3)). |
| `float` `4.0` | 4 | 403, 408, 457, 463 | Training coupling $U = 4$ (with dict key `"4"` at L372, 422) | Exact-value coupling supplied in `dev.json` by the problem dataset. |
| `float` `6.0` | 4 | 403, 407, 457, 462 | Training coupling $U = 6$ (with dict key `"6"` at L373, 423) | Target and exact-value coupling specified by PC-90831 and supplied in `dev.json`. |
| `float` `10.0` | 1 | 69 | `PARAM_MAX` | Upper search bracket equal to series order $10 \le 10$; non-binding (optima in `[0.057, 0.231]`, widened to `100.0`). |
| `float` `0.05` | 2 | 66, 83 | `F_MIN` (L66), `_NM_STEP_LF` (L83) | L66: lower endpoint of the $[0.05, 100]$ scale range in PC-90831 #6839 partial-credit item 3; non-binding (optima in `[0.671, 0.866]`, widened to `0.005`). L83: initial simplex step in $\log f$; non-binding (doubled to `0.1` in `verify.py`). |
| `float` `100.0` | 1 | 75 | `_PENALTY` | Infeasible-prediction barrier and box-clamp weight (also matches upper endpoint of $[0.05, 100]$); invariant over `{5.0, 100.0, 1e6}` (shift `0.0`). |
| `float` `500.0` | 1 | 74 | `_EXP_LIMIT` | IEEE-754 binary64 `exp` overflow guard ($500 < \log(\mathrm{DBL\_MAX}) \approx 709.78$); inactive on all physical inputs. |
| `float` `0.0001` (`1e-4`) | 1 | 73 | `_TAYLOR_TOL` | Switch to 4-term Taylor series for $\Lambda(z)$; exact two-sided remainder $< 2.0003 \times 10^{-17} < 2^{-53}$ (Lemma 4(3); the inline comment quotes the leading omitted term $\lvert z \rvert^4 / 5 < 2 \times 10^{-17}$). |
| `float` `0.001` (`1e-3`) | 2 | 76, 82 | `_GRID_P_MIN` (L76), `_NM_STEP_P_MIN` (L82) | Smallest positive log-grid node and minimum simplex step near $0$; non-binding (changed to `1e-5` and `1e-4` in `verify.py`). |
| `float` `0.1` | 1 | 81 | `_NM_STEP_P` | Relative initial simplex step for $p_0$ or $\alpha_q$; non-binding (changed to `0.25` in `verify.py`). |
| `float` `1e-08` | 1 | 78 | `_NM_XATOL` | Nelder-Mead parameter stopping tolerance; non-binding (tightened to `1e-10` in `verify.py`). |
| `float` `1e-10` | 1 | 79 | `_NM_FATOL` | Nelder-Mead objective stopping tolerance; non-binding (tightened to `1e-12` in `verify.py`). |

### 4.2 Condition 2 (No cluster fingerprinting)

**Cluster-independent justification of the formula.** One identical formula serves every instance for each channel. The three series-derived scales are all instances of the same $L_2$ Parseval radius $R_K$ (unit RMS variation on $\lvert U \rvert = R_K$):
- $R_{10}(u)$ (for `d`) and $R_{10}(a)$ (for `q`) estimate the high-order convergence/singularity scale of the normalized series and set the conformal-map width $c_{\mathrm{map}} = f R_{10}$.
- $\rho_2(u) = 1 / R_2(u)$ measures the reciprocal low-order variation scale of the quadratic truncation $u_1 U + u_2 U^2$, drawn from the same $L_2$ Parseval radius family as $R_{10}$. In $p = p_0 U \rho_2(u) = p_0 (U / R_2(u))$, the dimensionless leading-order coupling ratio $U / R_2(u)$ measures how far the target coupling $U$ lies past the perturbative scale at which $u$ reaches unit RMS size: when $U \ll R_2(u)$, $p \approx 0$ and $g_p \approx u$; when $U \gtrsim R_2(u)$, stronger positive $p$ tempers the cubic growth of the prefactor $(1 + (U/c_{\mathrm{map}})^2)^{3/2}$ through $\hat{u} = \log(1 + p V)/p$. Using $K = 2$ (rather than $K = 1$) captures both linear and quadratic perturbative response in one smooth, sign-independent quantity that remains well-defined whenever a general power series has a small or vanishing linear coefficient (or a sign-changing quadratic coefficient). Note that coupling-scale equivariance (Lemma 6) does **not** uniquely force the factor $U / R_2(u)$: because $u = (a^{-2} - 1)/2$ is already dimensionless, a constant $p = p_0$ (or $p_0 U / R_K(u)$ for any $K \ge 1$) is also equivariant under $U \mapsto \lambda U$. Scaling $p$ by $U / R_2(u)$ is a modeling choice within the same Parseval family that keeps $p_0$ dimensionless while turning compression off as $U / R_2(u) \to 0$ and strengthening it for larger perturbative excursions; Table 6 reports the constant-$p = p_0$ ablation alongside $K = 2, 3, 4, 10$.

**Regularity and absence of branching.** `rule.py` contains no string literal for `geom`, `tp`, `B`, `n`, `ty`, `mu`, `s`, `rect`, `tilt`, or `density_residual`, and never branches on $c_1 = 0$ or on any coefficient threshold (its only input branches are channel dispatch `d`/`q`, validity/finiteness, $c_0 \le 0$, exact $U = 0$ or identically constant series, `ck > 0` / `ck != 0` and `gk > 0` to skip $\log 0$, bisection `val > 1.0`, `scale > 0` for $\rho_2(0, 0) = 0$, $x \ge 0$ for the algebraically identical cancellation-free $1 - w$, $\lvert z \rvert < 10^{-4}$ for $\Lambda(z)$, domain-feasibility checks $z > -1$, $1 + 2\hat{u} > 0$, $D(U) > 0$, $1 - w > 0$, and `_EXP_LIMIT`). In exact arithmetic, $\hat{q}$ is real-analytic on the open feasible set $\{c_0 > 0,\, (c_1, \dots, c_{10}) \ne 0,\, D(U) > 0\}$, and $\hat{d}$ is real-analytic on $\{c_0 > 0,\, (c_1, c_2) \ne (0, 0),\, 1 + p V > 0,\, 1 + 2 \hat{u} > 0\}$ — which includes every feasible point with $c_1 = 0$ and $c_2 \ne 0$ — and extends continuously across $(c_1, c_2) = (0, 0)$ wherever $(c_3, \dots, c_{10}) \ne 0$ and $1 + 2 \hat{u} > 0$ (Lemma 3).

**Empirical overlap and $c_1$-insensitivity checks (official 102 instances: 51 `rect`, 51 `tilt`).**
- **Scale overlap:** The `rect` range of $\rho_2(u)$ is `[0.1333, 0.3880]` (median `0.1903`), which is strictly contained inside the `tilt` range `[0.0960, 0.6861]` (median `0.3374`). Thus $\rho_2(u)$ does not separate the two clusters. (Note also that $a_2(d)$ spans `[-0.4707, +0.0151]` on `tilt`, taking both signs, and $a_1(d)$ on anisotropic `tilt` spans `[-0.0875, -0.0113]`, inside `rect`'s `[-0.0982, -0.0016]`.) For $R_{10}(u)$, `rect` spans `[2.0956, 4.9523]` (median `3.2532`) and `tilt` spans `[1.2406, 2.7802]` (median `1.6870`), overlapping on `[2.0956, 2.7802]`; for $R_{10}(a_q)$, `rect` spans `[2.2235, 5.0490]` (median `3.5771`) and `tilt` spans `[1.2725, 2.8086]` (median `1.9087`), overlapping on `[2.2235, 2.8086]` (reflecting the physical singularity-scale ratio already noted in PC-90831's `branch_map.py`). Equivalently, $R_2(u)$ spans `[2.5771, 7.5018]` on `rect` inside `[1.4576, 10.4190]` on `tilt`, and the dimensionless ratio $R_{10}(u) / R_2(u)$ spans `[0.3552, 0.8669]` (median `0.6445`) on `rect`, strictly inside `[0.1642, 0.9419]` (median `0.6663`) on `tilt`.
- **$c_1$-free and higher-order scale ablations (Table 6):** At the fixed `dev.json`-fitted parameters, setting $u_1 = 0$ inside $\rho_2(u)$ (i.e., replacing $\rho_2(u_1, u_2)$ with $\sqrt{\lvert u_2 \rvert}$) shifts $\hat{d}(6)$ by at most `1.381e-3` across the 51 official `rect` instances and `4.250e-3` across the 51 official `tilt` instances (`0.0` on isotropic `dev.json` `tilt`, `4.250e-3` on `aniso.json` `tilt`); replacing $\rho_2(u)$ with $\sqrt{\lvert a_2 \rvert}$ at fixed parameters shifts $\hat{d}(6)$ by at most `5.733e-3` (`rect`) and `1.757e-2` (`tilt`). (Moreover, $\mathrm{AUROC}(\text{tilt} > \text{rect})$ for $\rho_2(u)$ is `0.7833` on `dev.json` and `0.8385` across all 102 official instances, lower than `0.9602` and `0.9758` for $1/R_{10}(u)$, while for $R_{10}(u)/R_2(u)$ it is `0.4938` on `dev.json` and `0.5167` across all 102 official instances.) Replacing $\rho_2(u)$ with the completely $c_1$-independent quantity $\sqrt{\lvert a_2 \rvert}$ and refitting changes the `rect`-fitted parameters only from `(0.0570, 0.7530)` to `(0.0576, 0.7533)` and preserves `102/102` (worst error `0.1588` vs `0.1580`). Using $\sqrt{\lvert u_2 \rvert}$ (`102/102`, worst `0.1582`), $\rho_2(a)$ (`102/102`, worst `0.1586`), $1/R_3(a)$ (`102/102`, worst `0.1973`), $1/R_3(u)$ (`101/102`, worst `0.2232`), or $1/R_4(u)$ (`99/102`, worst `0.2528`) confirms that the rule does not rely on $c_1$ vanishing on isotropic `tilt`.
- **Continuity across $c_1 = 0$:** Perturbing `coeff["d"][1]` on all 27 `dev.json` `tilt` instances to $\delta c_1 = \varepsilon c_0$ gives: at $\varepsilon = \pm 10^{-6}$, `27/27`, max relative shift in $\hat{d}$ of `6.02e-6` and in $\rho_2(u)$ of `1.09e-10` (quadratic in $\varepsilon$, matching $\partial_{c_1} \rho_2\rvert_{c_1 = 0} = 0$ in Lemma 3(2)); at $\varepsilon = -0.02$, `27/27` (max shift `0.098`); at $\varepsilon = +0.02$, `24/27` (max shift `0.156`); at $\varepsilon = -0.05$, `21/27` (max shift `0.205`); at $\varepsilon = +0.05$, `13/27` (max shift `0.792`).

### 4.3 Condition 3 (No model inversion or lookup)

`rule.py` imports only `math`, `numpy`, and `scipy.optimize` (verified by AST in `verify.py`). Both `train` and `rule` are strictly univariate per channel: `verify.py` confirms bit-identical outputs (`0.0` difference) when `mu`, `s`, the other pair channel, and all metadata fields (`geom`, `tp`, `B`, `n`, `ty`) are deleted, swapped, or poisoned with `NaN`/`1e300`. No Hamiltonian, dispersion, parameter inversion, or interacting-model solver or lookup table is present.

---

## 5. Calibration and empirical results

### 5.1 Learned parameters and global-optimality checks on `dev.json`

Training strictly on one cluster of `dev.json` (27 instances) yields closely matching, strictly interior parameters (Table 2):

| Training cluster | Channel | Fitted $(p_0 \text{ or } \alpha_q,\; f)$ | $\mathrm{RMS}_{U=6}$ | $\mathrm{RMS}_{U=4}$ | Total $\mathcal{L}$ | Widened-box 2nd basin |
|---|---|---|---|---|---|---|
| `dev.json` `rect` | `d` | `(0.057041253275, 0.752986110476)` | `0.01472554` | `0.01079886` | `0.02552441` | `90.177146` at `(54.795, 20.000)` |
| `dev.json` `rect` | `q` | `(0.230235326984, 0.852725739169)` | `0.01353652` | `0.00373120` | `0.01726771` | `0.328773` at `(1.000, 0.005)` |
| `dev.json` `tilt` | `d` | `(0.069297970064, 0.671813949319)` | `0.08499785` | `0.09696096` | `0.18195881` | none (all polished starts converged) |
| `dev.json` `tilt` | `q` | `(0.128204575616, 0.865496159717)` | `0.05517113` | `0.02787122` | `0.08304235` | `27.722434` at `(2.174, 0.023)` |

*(Displayed RMS and total-loss entries are independently rounded to 8 decimal places; "2nd basin" lists the lowest distinct polished endpoint with $\max(\lvert \Delta p \rvert, \lvert \Delta f \rvert) > 10^{-2}$ among the top 8 grid local minima plus explicit seeds `(0.19, 0.55)`, `(0.20, 0.63)` for `d` and `(0.43, 0.77)` for `q`.)*

All four optima lie strictly inside $[0, 10] \times [0.05, \sqrt{2}]$. `verify.py` confirms: (i) exact permutation invariance across 5 random shuffles (`0.0` difference); (ii) simultaneously doubling the grid to `128 x 128`, lowering `_GRID_P_MIN` to `1e-5`, tightening tolerances to `xatol = 1e-10`, `fatol = 1e-12`, `maxiter = 1000`, and changing the initial simplex steps to `(0.25, 1e-4, 0.1)` shifts all fitted parameters by at most `5.02e-9`; (iii) changing `_PENALTY` to `5.0` or `1e6` shifts all fitted parameters by `0.0`; and (iv) scanning the widened box $[-10, 100] \times [0.005, 20]$ ($76 \times 60$ grid) and polishing the top 8 grid local minima (plus explicit secondary-basin seeds) with Nelder-Mead finds no lower objective value (within `1e-9`). (Note: this is a numerical multi-start check, not an interval-arithmetic global-optimality certificate.)

Table 2b summarizes the individual and combined invariance checks over all numerical-precision, barrier, search-box, and optimizer-discretization controls (maximum parameter shift $\max \lvert \Delta \theta \rvert$ and objective shift $\max \lvert \Delta \mathcal{L} \rvert$ across all four single-cluster channel fits on `dev.json`, evaluated against the unmodified objective):

| Perturbed control (from `rule.py` default) | $\max \lvert \Delta \theta \rvert$ | $\max \lvert \Delta \mathcal{L} \rvert$ |
|---|---:|---:|
| `_BISECT_STEPS`: `53` $\to$ `64` | `0.000e+00` | `0.000e+00` |
| `_TAYLOR_TOL`: `1e-4` $\to$ `1e-5` | `0.000e+00` | `0.000e+00` |
| `_EXP_LIMIT`: `500.0` $\to$ `600.0` | `0.000e+00` | `0.000e+00` |
| `_PENALTY`: `100.0` $\to$ `5.0` or `1e6` | `0.000e+00` | `0.000e+00` |
| `_GRID_N`: `64` $\to$ `32` | `1.206e-08` | `8.327e-17` |
| `_GRID_N`: `64` $\to$ `128` | `6.189e-09` | `9.021e-17` |
| `_GRID_P_MIN`: `1e-3` $\to$ `1e-5` | `6.858e-09` | `1.110e-16` |
| `(_NM_XATOL, _NM_FATOL, _NM_MAXITER)`: `(1e-8, 1e-10, 500)` $\to$ `(1e-10, 1e-12, 1000)` | `3.013e-09` | `1.110e-16` |
| `(_NM_STEP_P, _NM_STEP_P_MIN, _NM_STEP_LF)`: `(0.1, 1e-3, 0.05)` $\to$ `(0.25, 1e-4, 0.1)` | `1.104e-08` | `1.388e-16` |
| Box `[0, 10] x [0.05, sqrt(2)]` $\to$ `[0, 100] x [0.005, 20]` (`_GRID_N = 128`) | `4.571e-09` | `4.857e-17` |
| Combined refined (`verify.py`: `128`, `1e-5`, `1e-10/1e-12/1000`, `0.25/1e-4/0.1`) | `5.023e-09` | `1.388e-16` |

### 5.2 Official datasets (`dev.json`, `fresh.json`, `aniso.json`)

Table 3 compares the revised `rule.py` against representative baselines from issue #6839 and the initial #7395 rule (commit `3e19fc8`), calibrated on one cluster of `dev.json` and evaluated on the other cluster at $U = 6t$ (20% tolerance; counts for `d` and `q` alone in parentheses).

| Method | `dev` `r->t` (/27) | `dev` `t->r` (/27) | `fresh` `r->t` (/12) | `fresh` `t->r` (/12) | `aniso` `r->t` (/12) | `aniso` `t->r` (/12) |
|---|---:|---:|---:|---:|---:|---:|
| Padé [3/4] (no cal.) | 4 (4, 26) | 26 (26, 27) | 2 (2, 12) | 12 (12, 12) | 0 (1, 2) | 12 (12, 12) |
| Median near-diag Padé | 9 (9, 23) | 18 (18, 27) | 4 (5, 9) | 10 (11, 11) | 1 (4, 3) | 9 (9, 12) |
| Quadratic [2,3,4] | 12 (12, 26) | 24 (24, 27) | 4 (4, 12) | 10 (11, 11) | 1 (1, 8) | 9 (9, 12) |
| Fitted neg.-cut map | 0 (0, 10) | 7 (7, 18) | 0 (1, 3) | 2 (2, 7) | 0 (0, 0) | 3 (3, 11) |
| Fitted constant $\times c_0$ | 0 (0, 24) | 0 (0, 25) | 0 (0, 12) | 0 (0, 12) | 0 (0, 12) | 0 (0, 12) |
| Prior #7395 (`3e19fc8`, clean) | 25 (25, 25) | 27 (27, 27) | 12 (12, 12) | 12 (12, 12) | 11 (12, 11) | 12 (12, 12) |
| Prior #7395 (`3e19fc8`, 1% noise) | 87% | 99% | 100% | 100% | 92% | 100% |
| **Revised `rule.py` (clean)** | **27 (27, 27)** | **27 (27, 27)** | **12 (12, 12)** | **12 (12, 12)** | **12 (12, 12)** | **12 (12, 12)** |
| **Revised `rule.py` (1% noise)** | **99%** | **99%** | **100%** | **100%** | **99%** | **100%** |

Detailed official statistics (exact raw 100-draw noise counts under `score.py`'s `default_rng(6)`, zero `NaN`s; verbatim `transfer.py` output is in `transfer_output.txt`):

| Split | Direction | $U = 6$ pass (`d`, `q`) | $\le 3\%$ (`d`, `q`) | Median err (`d`, `q`) | Worst err (`d`, `q`) | 1% noise raw (%, mean, `d`, `q`) | $U = 4$ pass (worst) |
|---|---|---:|---:|---:|---:|---:|---:|
| `dev.json` | `rect -> tilt` | `27/27` (`27, 27`) | `0` (`4, 6`) | `0.0928` (`0.0755, 0.0540`) | `0.1742` (`0.1580, 0.1742`) | `2675/2700` (`99.07%`, `26.75/27`, `2695`, `2680`) | `27/27` (`0.1848`) |
| `dev.json` | `tilt -> rect` | `27/27` (`27, 27`) | `12` (`20, 13`) | `0.0385` (`0.0141, 0.0356`) | `0.0876` (`0.0876, 0.0703`) | `2685/2700` (`99.44%`, `26.85/27`, `2685`, `2700`) | `27/27` (`0.0356`) |
| `fresh.json` | `rect -> tilt` | `12/12` (`12, 12`) | `1` (`5, 2`) | `0.0858` (`0.0313, 0.0699`) | `0.1436` (`0.1436, 0.1325`) | `1196/1200` (`99.67%`, `11.96/12`, `1196`, `1200`) | `12/12` (`0.1935`) |
| `fresh.json` | `tilt -> rect` | `12/12` (`12, 12`) | `4` (`12, 4`) | `0.0374` (`0.0116, 0.0374`) | `0.0668` (`0.0223, 0.0668`) | `1200/1200` (`100.00%`, `12.00/12`, `1200`, `1200`) | `12/12` (`0.0158`) |
| `aniso.json` | `rect -> tilt` | `12/12` (`12, 12`) | `1` (`3, 4`) | `0.0818` (`0.0765, 0.0457`) | `0.1390` (`0.1390, 0.1268`) | `1193/1200` (`99.42%`, `11.93/12`, `1193`, `1200`) | `12/12` (`0.0916`) |
| `aniso.json` | `tilt -> rect` | `12/12` (`12, 12`) | `11` (`12, 11`) | `0.0198` (`0.0097, 0.0149`) | `0.0389` (`0.0271, 0.0389`) | `1200/1200` (`100.00%`, `12.00/12`, `1200`, `1200`) | `12/12` (`0.0168`) |

### 5.3 Single-shot post-freeze 24-per-cluster evaluations (retrospective held-out, reviewer seed `81223150`, and new blind sets)

Table 4 reports every 24-per-cluster dataset evaluated on the frozen `rule.py`, grouped by provenance (four retrospective prior-submission held-out sets, the reviewer's revision-1 seed `81223150`, and two newly generated post-freeze blind sets). All seven JSON files are bundled, verified against `make.py`'s exact RNG parameter sequence in `verify.py`, and run through untouched upstream `transfer.py ... noise` in `transfer_output.txt`. Note that upstream `score.py` uses fixed `np.random.default_rng(6)` (`seed = 6`), shares one 11-element Gaussian factor vector per channel across all instances within each of the 100 draws, and prints `with 1% noise:` using integer-rounded `4.0%` formatting (which can mask near-threshold averages: for example, `2196/2400 = 91.50%` prints `92%` while falling below `22/24 = 91.67%`, and `1981/2400 = 82.54%` prints `83%` just like `2000/2400 = 83.33%`). Table 4 therefore reports the exact unrounded 100-draw count `hits/2400`, exact percentage, exact mean `avg/24`, and `transfer.py`'s printed `4.0%` value (bars: `2200/2400 = 22.00/24 = 91.67%` for $t_y = 1$, `2000/2400 = 20.00/24 = 83.33%` for anisotropic).

| Dataset (seed, mode, provenance) | Direction | Bar | $U = 6$ pass (`d`, `q`) | $\le 3\%$ (`d`, `q`) | Median err (`d`, `q`) | Worst err (`d`, `q`) | $\beta > 7$ (worst `d`, `q`) | 1% noise `hits/2400` (%, `avg/24`, `d`, `q`, `4.0%`) | $U = 4$ pass (worst) |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `blind_rand24.json` (`2026`, iso, retro.) | `rect -> tilt` | `22/24` | `24/24` (`24, 24`) | `2` (`11, 4`) | `0.0807` (`0.0349, 0.0757`) | `0.1567` (`0.0837, 0.1567`) | `4/4` (`0.0598, 0.1567`) | `2400/2400` (`100.00%`, `24.00/24`, `2400`, `2400`, `100%`) | `24/24` (`0.1942`) |
| `blind_rand24.json` (`2026`, iso, retro.) | `tilt -> rect` | `22/24` | `24/24` (`24, 24`) | `5` (`23, 5`) | `0.0411` (`0.0108, 0.0411`) | `0.0765` (`0.0460, 0.0765`) | `7/7` (`0.0460, 0.0765`) | `2400/2400` (`100.00%`, `24.00/24`, `2400`, `2400`, `100%`) | `24/24` (`0.0169`) |
| `ref_rand24.json` (`31415`, iso, retro.) | `rect -> tilt` | `22/24` | `24/24` (`24, 24`) | `1` (`6, 2`) | `0.0933` (`0.0560, 0.0826`) | `0.1498` (`0.1424, 0.1498`) | `11/11` (`0.1138, 0.1498`) | `2399/2400` (`99.96%`, `23.99/24`, `2399`, `2400`, `100%`) | `24/24` (`0.1997`) |
| `ref_rand24.json` (`31415`, iso, retro.) | `tilt -> rect` | `22/24` | `24/24` (`24, 24`) | `10` (`22, 11`) | `0.0322` (`0.0143, 0.0322`) | `0.0692` (`0.0326, 0.0692`) | `4/4` (`0.0326, 0.0692`) | `2400/2400` (`100.00%`, `24.00/24`, `2400`, `2400`, `100%`) | `24/24` (`0.0148`) |
| `blind_aniso24.json` (`2027`, aniso, retro.) | `rect -> tilt` | `20/24` | `22/24` (`22, 24`) | `3` (`3, 11`) | `0.0859` (`0.0689, 0.0398`) | `0.2702` (`0.2702, 0.1334`) | `3/3` (`0.0909, 0.1277`) | `2226/2400` (`92.75%`, `22.26/24`, `2226`, `2400`, `93%`) | `24/24` (`0.1333`) |
| `blind_aniso24.json` (`2027`, aniso, retro.) | `tilt -> rect` | `20/24` | `24/24` (`24, 24`) | `19` (`22, 20`) | `0.0211` (`0.0140, 0.0169`) | `0.0619` (`0.0396, 0.0619`) | `3/3` (`0.0244, 0.0374`) | `2400/2400` (`100.00%`, `24.00/24`, `2400`, `2400`, `100%`) | `24/24` (`0.0198`) |
| `ref_aniso24.json` (`27182`, aniso, retro.) | `rect -> tilt` | `20/24` | `22/24` (`22, 24`) | `1` (`3, 8`) | `0.0912` (`0.0670, 0.0394`) | `0.3379` (`0.3379, 0.1217`) | `4/6` (`0.3379, 0.0497`) | `2131/2400` (`88.79%`, `21.31/24`, `2131`, `2400`, `89%`) | `24/24` (`0.1521`) |
| `ref_aniso24.json` (`27182`, aniso, retro.) | `tilt -> rect` | `20/24` | `24/24` (`24, 24`) | `20` (`23, 21`) | `0.0206` (`0.0130, 0.0127`) | `0.0475` (`0.0356, 0.0475`) | `6/6` (`0.0356, 0.0368`) | `2400/2400` (`100.00%`, `24.00/24`, `2400`, `2400`, `100%`) | `24/24` (`0.0187`) |
| `rand_81223150.json` (`81223150`, iso, rev.-1) | `rect -> tilt` | `22/24` | `24/24` (`24, 24`) | `2` (`8, 6`) | `0.0804` (`0.0418, 0.0553`) | `0.1365` (`0.1352, 0.1365`) | `9/9` (`0.1193, 0.1365`) | `2399/2400` (`99.96%`, `23.99/24`, `2399`, `2400`, `100%`) | `23/24` (`0.2045`) |
| `rand_81223150.json` (`81223150`, iso, rev.-1) | `tilt -> rect` | `22/24` | `24/24` (`24, 24`) | `8` (`24, 8`) | `0.0358` (`0.0101, 0.0358`) | `0.0669` (`0.0257, 0.0669`) | `7/7` (`0.0231, 0.0524`) | `2400/2400` (`100.00%`, `24.00/24`, `2400`, `2400`, `100%`) | `24/24` (`0.0144`) |
| `rand_104729.json` (`104729`, iso, new blind) | `rect -> tilt` | `22/24` | `24/24` (`24, 24`) | `3` (`10, 6`) | `0.0754` (`0.0339, 0.0630`) | `0.1670` (`0.1551, 0.1670`) | `8/8` (`0.1296, 0.1670`) | `2388/2400` (`99.50%`, `23.88/24`, `2396`, `2392`, `100%`) | `24/24` (`0.1893`) |
| `rand_104729.json` (`104729`, iso, new blind) | `tilt -> rect` | `22/24` | `24/24` (`24, 24`) | `9` (`23, 9`) | `0.0342` (`0.0104, 0.0342`) | `0.0744` (`0.0338, 0.0744`) | `4/4` (`0.0338, 0.0744`) | `2397/2400` (`99.88%`, `23.97/24`, `2397`, `2400`, `100%`) | `24/24` (`0.0170`) |
| `aniso_104730.json` (`104730`, aniso, new blind) | `rect -> tilt` | `20/24` | `23/24` (`23, 24`) | `1` (`7, 6`) | `0.0766` (`0.0527, 0.0502`) | `0.2205` (`0.2205, 0.1536`) | `3/3` (`0.1223, 0.0872`) | `2328/2400` (`97.00%`, `23.28/24`, `2332`, `2396`, `97%`) | `24/24` (`0.1161`) |
| `aniso_104730.json` (`104730`, aniso, new blind) | `tilt -> rect` | `20/24` | `24/24` (`24, 24`) | `22` (`24, 22`) | `0.0174` (`0.0106, 0.0151`) | `0.0444` (`0.0270, 0.0444`) | `2/2` (`0.0153, 0.0240`) | `2400/2400` (`100.00%`, `24.00/24`, `2400`, `2400`, `100%`) | `24/24` (`0.0160`) |

*(Provenance tags: `retro.` = retrospective prior-submission held-out set from issue #7395, not newly generated for this revision, unopened in this revision until after the `2026-12-25T23:32:49Z` freeze; `rev.-1` = reviewer's revision-1 seed from comment `8071734976`, completed at `2026-12-25T23:51:01Z` after the freeze; `new blind` = newly generated post-freeze blind set, completed at `2026-12-26T02:06:43Z` and `2026-12-26T02:58:35Z`. Zero `NaN`s occurred in any clean or 100-draw 1%-noise evaluation. On the four retrospective sets, commit `3e19fc8` had scored `184/192` clean [`2026`: `24/24` & `24/24`; `31415`: `23/24` & `24/24`; `2027`: `22/24` & `23/24`; `27182`: `20/24` & `24/24`], versus `188/192` here. At $U = 4t$, the sole miss among all 336 instances is `rand_81223150.json` `tilt[7]` at $(t', \beta, n) = (-0.278, 6.556, 0.900)$ with `d = +0.20451`, `q = -0.03482`.)*

**Independent per-instance 1%-noise cross-check.** Because `score.py` shares one 11-element factor vector per channel across all 24 instances within each of its 100 draws, we also ran 1,000 draws of independent per-instance 1% Gaussian noise (`np.random.default_rng(42)`, vectorized batch path, 24,000 instance-draws per split). Every split clears its bar with results closely matching `score.py`: isotropic `rect -> tilt` gives `23993/24000` (`23.99/24`, `2026`), `23970/24000` (`23.97/24`, `31415`), `23983/24000` (`23.98/24`, `81223150`), and `23863/24000` (`23.86/24`, `104729`), totaling `95809/96000` (`99.80%`); isotropic `tilt -> rect` gives `23999`, `23999`, `23991`, and `23978` of `24000` (`95967/96000 = 99.97%`); anisotropic `rect -> tilt` gives `22176/24000` (`22.18/24`, `2027`), `21193/24000` (`21.19/24`, `27182`), and `23243/24000` (`23.24/24`, `104730`), totaling `66612/72000` (`92.52%`); and anisotropic `tilt -> rect` gives `24000/24000` on all three sets (`72000/72000 = 100.00%`).

**Reproduction of reviewer seed `81223150` and the five prior misses (Table 4b).** Running untouched `transfer.py ... noise` with commit `3e19fc8`'s `rule.py` on `rand_81223150.json` reproduces the intake review verbatim: `rect -> tilt` `19/24` (`d 19, q 24`, `<=3%`: `1`, median `0.116`, worst `0.243`, 1% noise `86%`, $\beta > 7$: `4/9`, $U = 4$: `20/24`) and `tilt -> rect` `24/24` (`<=3%`: `0`, median `0.0889`, worst `0.151`, 1% noise `99%`, $U = 4$: `24/24`). On the five `tilt` instances missed by `3e19fc8` (all $t_y = 1$, $\beta > 7$; indices within the 24 `tilt` rows), signed relative errors $\hat{f}/f_{\mathrm{exact}} - 1$ at $U = 6t$ move as follows:

| `tilt` index | $(t', \beta, n)$ | `3e19fc8` `d` err | `3e19fc8` `q` err | Revised `d` err | Revised `q` err |
|---:|---|---:|---:|---:|---:|
| `15` | `(-0.266, 7.077, 0.839)` | `+0.24300` | `-0.00792` | `+0.00960` | `-0.06913` |
| `1` | `(-0.244, 7.938, 0.845)` | `+0.24053` | `-0.02723` | `-0.00008` | `-0.10766` |
| `8` | `(-0.250, 7.776, 0.848)` | `+0.22641` | `-0.02164` | `+0.01251` | `-0.10225` |
| `12` | `(-0.300, 7.193, 0.809)` | `+0.21071` | `+0.00834` | `-0.07759` | `-0.03606` |
| `17` | `(-0.264, 7.348, 0.918)` | `-0.20198` | `-0.04273` | `+0.03856` | `-0.08331` |

**All five $U = 6t$ misses across the 336 held-out and blind instances.** Channel `q` passes `336/336` clean (and `33588/33600` under 100-draw 1% noise; channel `d` passes `331/336` clean and `33080/33600` noisy). All five clean misses occur in channel `d` on anisotropic `rect -> tilt`, all as positive overshoots inside $t_y \in [0.705, 0.776]$, $\beta \in [6.696, 7.779]$, $t' \in [-0.197, -0.151]$, $n \in [0.847, 0.932]$:
- `blind_aniso24.json` (seed `2027`) `tilt[8]`: $(t', \beta, n, t_y) = (-0.197, 6.996, 0.847, 0.705)$, `d = +0.27016`, `q = +0.09531` (commit `3e19fc8`: `err_d = 0.3457`, `err_q = 0.2034`).
- `blind_aniso24.json` (seed `2027`) `tilt[9]`: $(-0.182, 6.696, 0.856, 0.752)$, `d = +0.21944`, `q = +0.05587` (commit `3e19fc8`: `err_d = 0.2357`, `err_q = 0.1800`).
- `ref_aniso24.json` (seed `27182`) `tilt[4]`: $(-0.151, 7.779, 0.907, 0.746)$, `d = +0.33790`, `q = +0.03932`.
- `ref_aniso24.json` (seed `27182`) `tilt[1]`: $(-0.165, 7.272, 0.932, 0.718)$, `d = +0.27440`, `q = +0.03395`.
- `aniso_104730.json` (seed `104730`) `tilt[14]`: $(-0.153, 6.759, 0.878, 0.776)$, `d = +0.22045`, `q = +0.01587`.

*(On `ref_aniso24.json`, two passing instances sit near the 20% boundary — `tilt[23]` at `d = +0.19603` and `tilt[9]` at `d = +0.17748` — so its 1%-noise mean is `21.31/24`, slightly below its clean `22/24`; conversely, on `blind_aniso24.json` and `aniso_104730.json`, the borderline misses at `+0.21944` and `+0.22045` bring the 1%-noise means to `22.26/24` and `23.28/24`.)*

**Pooled binomial statistics and provenance breakdown (Table 4c).** Treating each 24-instance draw as i.i.d. from `make.py`, Table 4c gives the exact two-sided 95% Clopper-Pearson interval (`CP95`), one-sided 95% lower bound ($p_{0.05}$), and the implied probability of passing a fresh 24-instance draw on the first attempt ($p_1 = \mathbb{P}(X \ge T)$) and with the problem's single repeat when short by 1 or 2 ($p_{\mathrm{rep}} = p_1 + \mathbb{P}(X \in \{T - 2, T - 1\}) p_1$), evaluated at $\hat{p}$, $p_{0.05}$, and the two-sided lower endpoint $p_{\mathrm{lo}}$:

| Group / regime | Clean pass ($\hat{p}$) | `CP95` ($p_{0.05}$) | 1% noise (`score.py`, %, `avg/24`) | $p_1 / p_{\mathrm{rep}}$ at $\hat{p}$ | $p_1 / p_{\mathrm{rep}}$ at $p_{0.05}$ | $p_1 / p_{\mathrm{rep}}$ at $p_{\mathrm{lo}}$ |
|---|---:|---:|---:|---:|---:|---:|
| Iso `rect -> tilt` (all 4 sets, $T = 22$) | `96/96` (`100.00%`) | `[0.9623, 1.0000]` (`0.9693`) | `9586/9600` (`99.85%`, `23.965/24`) | `1.0000 / 1.0000` | `0.9637 / 0.9980` | `0.9399 / 0.9947` |
| Iso `tilt -> rect` (all 4 sets, $T = 22$) | `96/96` (`100.00%`) | `[0.9623, 1.0000]` (`0.9693`) | `9597/9600` (`99.97%`, `23.9925/24`) | `1.0000 / 1.0000` | `0.9637 / 0.9980` | `0.9399 / 0.9947` |
| Aniso `rect -> tilt` (all 3 sets, $T = 20$) | `67/72` (`93.06%`) | `[0.8453, 0.9771]` (`0.8595`) | `6685/7200` (`92.85%`, `22.28/24`) | `0.9774 / 0.9986` | `0.7590 / 0.9099` | `0.6903 / 0.8587` |
| Aniso `tilt -> rect` (all 3 sets, $T = 20$) | `72/72` (`100.00%`) | `[0.9501, 1.0000]` (`0.9592`) | `7200/7200` (`100.00%`, `24.00/24`) | `1.0000 / 1.0000` | `0.9975 / 1.0000` | `0.9941 / 0.9998` |
| Iso `rect -> tilt` (`81223150` + `104729`, $T = 22$) | `48/48` (`100.00%`) | `[0.9260, 1.0000]` (`0.9395`) | `4787/4800` (`99.73%`, `23.935/24`) | `1.0000 / 1.0000` | `0.8252 / 0.9586` | `0.7397 / 0.9110` |
| Aniso `rect -> tilt` (`104730` only, $T = 20$) | `23/24` (`95.83%`) | `[0.7888, 0.9989]` (`0.8171`) | `2328/2400` (`97.00%`, `23.28/24`) | `0.9973 / 1.0000` | `0.5459 / 0.7207` | `0.4063 / 0.5541` |
| Subtotal: 4 retrospective sets | `188/192` (`97.92%`) | `[0.9475, 0.9943]` (`0.9530`) | `18756/19200` (`97.69%`, `23.445/24`) | — | — | — |
| Subtotal: reviewer seed `81223150` | `48/48` (`100.00%`) | `[0.9260, 1.0000]` (`0.9395`) | `4799/4800` (`99.98%`, `23.995/24`) | — | — | — |
| Subtotal: 2 new post-freeze blind sets | `95/96` (`98.96%`) | `[0.9433, 0.9997]` (`0.9515`) | `9513/9600` (`99.09%`, `23.7825/24`) | — | — | — |
| Total: all 7 sets | `331/336` (`98.51%`) | `[0.9656, 0.9952]` (`0.9690`) | `33068/33600` (`98.42%`, `23.62/24`) | — | — | — |

### 5.4 Extrapolation to unseen $U = 8t$ (`Cluster.exact(8)`, not claimed)

Table 5 reports the same `dev.json`-trained `rule.py` (calibrated only on $U \in \{4, 6\}$) evaluated at $U = 8t$ on the four datasets carrying exact $U = 8$ values (`fresh.json` and `aniso.json` via `u8_fresh_aniso.json`, plus `blind_rand24.json` and `blind_aniso24.json`).

| Dataset | Direction | $U = 8$ pass (`d`, `q`) | Median err (`d`, `q`) | Worst err (`d`, `q`) | 1% noise both (%; `d` / `q` raw) |
|---|---|---:|---:|---:|---:|
| `fresh.json` (12/cluster) | `rect -> tilt` | `6/12` (`6, 12`) | `0.2115` (`0.2115, 0.0936`) | `0.4864` (`0.4864, 0.1515`) | `597/1200` (`49.75%`; `597` / `1200`) |
| `fresh.json` (12/cluster) | `tilt -> rect` | `12/12` (`12, 12`) | `0.0828` (`0.0142, 0.0828`) | `0.1210` (`0.0397, 0.1210`) | `1200/1200` (`100.00%`; `1200` / `1200`) |
| `aniso.json` (12/cluster) | `rect -> tilt` | `3/12` (`3, 10`) | `0.2895` (`0.2895, 0.0912`) | `0.4773` (`0.4773, 0.3268`) | `294/1200` (`24.50%`; `294` / `998`) |
| `aniso.json` (12/cluster) | `tilt -> rect` | `12/12` (`12, 12`) | `0.0441` (`0.0197, 0.0362`) | `0.0661` (`0.0481, 0.0661`) | `1200/1200` (`100.00%`; `1200` / `1200`) |
| `blind_rand24.json` (seed 2026) | `rect -> tilt` | `17/24` (`17, 24`) | `0.1549` (`0.1473, 0.0547`) | `0.3624` (`0.3624, 0.1550`) | `1692/2400` (`70.50%`; `1695` / `2397`) |
| `blind_rand24.json` (seed 2026) | `tilt -> rect` | `24/24` (`24, 24`) | `0.0884` (`0.0244, 0.0884`) | `0.1295` (`0.1013, 0.1295`) | `2400/2400` (`100.00%`; `2400` / `2400`) |
| `blind_aniso24.json` (seed 2027) | `rect -> tilt` | `14/24` (`14, 20`) | `0.1748` (`0.1510, 0.0817`) | `0.6030` (`0.6030, 0.2983`) | `1381/2400` (`57.54%`; `1420` / `2008`) |
| `blind_aniso24.json` (seed 2027) | `tilt -> rect` | `24/24` (`24, 24`) | `0.0477` (`0.0300, 0.0453`) | `0.1200` (`0.1098, 0.1200`) | `2400/2400` (`100.00%`; `2400` / `2400`) |

Relative to commit `3e19fc8`, channel `q` and `tilt -> rect` improve substantially at $U = 8t$ (`tilt -> rect` `72/72` vs `55/72`; channel `q` `46/48` vs `37/48` official and `92/96` vs `80/96` on retrospective held-out seeds `2026` and `2027`), whereas channel `d` on `rect -> tilt` degrades (`9/24` vs `22/24` official and `31/48` vs `42/48` on seeds `2026` and `2027`) because all channel-`d` misses are positive overshoots driven by the larger $p = p_0 U \rho_2(u)$ at $U = 8$. Full $U = 8t$ transfer is therefore not claimed.

### 5.5 Order stability, ablations, and subsample stability (official 102 instances)

**Fixed-parameter order stability.** Holding the fitted parameters fixed at their `dev.json` values (`ORDER_D = 9`, `ORDER_Q = 10`) and varying only the truncation order $N$ at $U = 6$ across all 102 official instances:
- Channel `d`: $N = 6$: `101/102` (worst `0.2081`); $N = 7$: `102/102` (`0.1973`); $N = 8$: `102/102` (`0.1912`); $N = 9$: `102/102` (`0.1580`); $N = 10$: `102/102` (`0.1648`). Unlike the prior Koebe rule (whose partial sums at orders 8 and 9 crossed zero on `dev.json` `tilt` instances `17`, `23`, and `26`), the hyperbolic partial sums remain positive and stable across $N = 6, \dots, 10$.
- Channel `q` (with minimum denominator $D(6)$ across the 102 instances): $N = 6$: `96/102` (worst `0.2712`, $\min D = 0.512$); $N = 7$: `101/102` (`0.2310`, `0.494`); $N = 8$: `100/102` (`0.2267`, `0.503`); $N = 9$: `102/102` (`0.1968`, `0.491`); $N = 10$: `102/102` (`0.1742`, `0.484`).

**Refit ablations (Table 6).** Refitting on `dev.json` (one cluster at a time, $48 \times 48$ grid plus Nelder-Mead) and scoring on all 102 official instances at $U = 6$:

| Channel & variant | `rect` fit (loss) | `tilt` fit (loss) | Pass (/102) | Worst err | `dt / ft / at / dr / fr / ar` |
|---|---|---|---:|---:|---|
| `d`, $N = 6$, $\rho_2(u)$, `rms46` | `(0.1838, 0.6422)` (`0.0381`) | `(0.0736, 0.6509)` (`0.2064`) | 63 | `0.7108` | `9 / 3 / 0 / 27 / 12 / 12` |
| `d`, $N = 7$, $\rho_2(u)$, `rms46` | `(0.2063, 0.5537)` (`0.0642`) | `(0.0654, 0.7360)` (`0.1812`) | 63 | `0.7944` | `9 / 3 / 0 / 27 / 12 / 12` |
| `d`, $N = 8$, $\rho_2(u)$, `rms46` | `(0.1923, 0.6313)` (`0.0262`) | `(0.0897, 0.9966)` (`0.1973`) | 60 | `0.7043` | `10 / 2 / 0 / 24 / 12 / 12` |
| **`d`, $N = 9$, $\rho_2(u)$, `rms46` (selected)** | `(0.0570, 0.7530)` (`0.0255`) | `(0.0693, 0.6718)` (`0.1820`) | **102** | **`0.1580`** | `27 / 12 / 12 / 27 / 12 / 12` |
| `d`, $N = 10$, $\rho_2(u)$, `rms46` | `(0.1976, 0.5383)` (`0.0296`) | `(0.0797, 0.8013)` (`0.1890`) | 62 | `0.7160` | `9 / 2 / 0 / 27 / 12 / 12` |
| `d`, $N = 9$, $\rho_2(u)$, `max46` | `(0.0771, 0.7625)` (`0.0579`) | `(0.0664, 0.7539)` (`0.3273`) | 99 | `0.2295` | `25 / 12 / 11 / 27 / 12 / 12` |
| `d`, $N = 9$, $\rho_2(u)$, `rms6` ($U = 6$ only) | `(0.0608, 0.7555)` (`0.0146`) | `(0.0605, 0.7137)` (`0.0789`) | 102 | `0.1638` | `27 / 12 / 12 / 27 / 12 / 12` |
| `d`, $N = 9$, $p_0 = 0$ fixed, `rms46` | `(0.0000, 0.7523)` (`0.0364`) | `(0.0000, 0.5843)` (`0.7500`) | 67 | `0.6537` | `8 / 4 / 4 / 27 / 12 / 12` |
| `d`, $N = 9$, $\sqrt{\lvert a_2 \rvert}$ ($c_1$-free), `rms46` | `(0.0576, 0.7533)` (`0.0260`) | `(0.0693, 0.6718)` (`0.1820`) | 102 | `0.1588` | `27 / 12 / 12 / 27 / 12 / 12` |
| `d`, $N = 9$, $\sqrt{\lvert u_2 \rvert}$, `rms46` | `(0.0572, 0.7531)` (`0.0256`) | `(0.0693, 0.6718)` (`0.1820`) | 102 | `0.1582` | `27 / 12 / 12 / 27 / 12 / 12` |
| `d`, $N = 9$, $\rho_2(a)$, `rms46` | `(0.0575, 0.7532)` (`0.0259`) | `(0.0693, 0.6718)` (`0.1820`) | 102 | `0.1586` | `27 / 12 / 12 / 27 / 12 / 12` |
| `d`, $N = 9$, $1/R_3(a)$, `rms46` | `(0.0523, 0.7507)` (`0.0260`) | `(0.0659, 0.6239)` (`0.1872`) | 102 | `0.1973` | `27 / 12 / 12 / 27 / 12 / 12` |
| `d`, $N = 9$, $1/R_3(u)$, `rms46` | `(0.0538, 0.7508)` (`0.0260`) | `(0.0659, 0.6239)` (`0.1872`) | 101 | `0.2232` | `27 / 12 / 11 / 27 / 12 / 12` |
| `d`, $N = 9$, $1/R_4(u)$, `rms46` | `(0.0527, 0.7496)` (`0.0260`) | `(0.0565, 0.5925)` (`0.1997`) | 99 | `0.2528` | `26 / 11 / 11 / 27 / 12 / 12` |
| `q`, $N = 8$, `rms46` | `(0.2326, 0.8902)` (`0.0334`) | `(0.1033, 0.8371)` (`0.0922`) | 100 | `0.2154` | `25 / 12 / 12 / 27 / 12 / 12` |
| `q`, $N = 9$, `rms46` | `(0.4342, 0.7711)` (`0.0695`) | `(0.1221, 0.8017)` (`0.0903`) | 81 | `0.3403` | `15 / 5 / 10 / 27 / 12 / 12` |
| **`q`, $N = 10$, `rms46` (selected)** | `(0.2302, 0.8527)` (`0.0173`) | `(0.1282, 0.8655)` (`0.0830`) | **102** | **`0.1742`** | `27 / 12 / 12 / 27 / 12 / 12` |
| `q`, $N = 10$, `max46` | `(0.2246, 0.8553)` (`0.0330`) | `(0.1156, 0.8975)` (`0.1611`) | 102 | `0.1692` | `27 / 12 / 12 / 27 / 12 / 12` |
| `q`, $N = 10$, `rms6` ($U = 6$ only) | `(0.2407, 0.8447)` (`0.0132`) | `(0.1332, 0.8424)` (`0.0545`) | 102 | `0.1844` | `27 / 12 / 12 / 27 / 12 / 12` |
| `q`, $N = 10$, $\alpha_q = 0$ fixed, `rms46` | `(0.0000, 1.0159)` (`0.0721`) | `(0.0000, 0.8850)` (`0.1676`) | 90 | `0.3898` | `22 / 9 / 8 / 27 / 12 / 12` |
| `d`, $N = 9$, constant $p = p_0$, `rms46` | `(0.0847, 0.7492)` (`0.0278`) | `(0.1766, 0.4663)` (`0.2110`) | 99 | `0.3080` | `24 / 12 / 12 / 27 / 12 / 12` |
| `d`, $N = 9$, $1/R_{10}(u)$, `rms46` | `(0.0434, 0.7478)` (`0.0264`) | `(0.0495, 0.5025)` (`0.2244`) | 97 | `0.3186` | `25 / 11 / 10 / 27 / 12 / 12` |
| `d`, $N = 9$, `POWER_D = 0` ($-\log a$), `rms46` | `(1.4975, 0.7995)` (`0.0510`) | `(1.5817, 0.7755)` (`0.3666`) | 85 | `0.6199` | `18 / 7 / 9 / 27 / 12 / 12` |
| `d`, $N = 9$, `POWER_D = 1`, `rms46` | `(0.4461, 0.7838)` (`0.0293`) | `(0.4138, 0.7489)` (`0.2152`) | 88 | `0.4552` | `20 / 9 / 8 / 27 / 12 / 12` |
| `d`, $N = 9$, `POWER_D = 3`, `rms46` | `(0.0005, 0.5200)` (`0.0669`) | `(0.0079, 0.8209)` (`0.2955`) | 85 | `0.3479` | `19 / 7 / 9 / 26 / 12 / 12` |
| `d`, $N = 9$, unnormalized $u = a^{-2} - 1$, `rms46` | `(0.0226, 0.8271)` (`0.0300`) | `(0.0242, 0.7465)` (`0.1875`) | 102 | `0.1940` | `27 / 12 / 12 / 27 / 12 / 12` |
| `d`, $N = 9$, `ASYMP_DEG_D = 0`, `rms46` | `(0.0000, 1.1054)` (`0.3027`) | `(0.0000, 1.2087)` (`0.8312`) | 33 | `1.8690` | `0 / 0 / 0 / 14 / 10 / 9` |
| `d`, $N = 9$, `ASYMP_DEG_D = 1`, `rms46` | `(0.0000, 0.9635)` (`0.2034`) | `(0.0006, 1.0673)` (`0.5703`) | 65 | `1.1798` | `14 / 4 / 3 / 20 / 12 / 12` |
| `d`, $N = 9$, `ASYMP_DEG_D = 2`, `rms46` | `(0.0000, 0.7634)` (`0.0830`) | `(0.0309, 0.9253)` (`0.3426`) | 81 | `0.5000` | `13 / 8 / 10 / 26 / 12 / 12` |
| `d`, $N = 9$, `ASYMP_DEG_D = 4`, `rms46` | `(0.1280, 0.7030)` (`0.1243`) | `(0.1255, 0.6817)` (`0.1940`) | 93 | `0.4534` | `23 / 11 / 10 / 25 / 12 / 12` |
| `d`, $N = 9$, `SCALE_ORDER = 6`, `rms46` | `(0.0600, 0.6318)` (`0.0308`) | `(0.0680, 0.5243)` (`0.1903`) | 99 | `0.4288` | `25 / 11 / 12 / 27 / 12 / 12` |
| `d`, $N = 9$, `SCALE_ORDER = 8`, `rms46` | `(0.0565, 0.7022)` (`0.0276`) | `(0.0686, 0.6047)` (`0.1844`) | 102 | `0.1750` | `27 / 12 / 12 / 27 / 12 / 12` |
| `d`, $N = 9$, `SCALE_ORDER = 9`, `rms46` | `(0.0624, 0.7460)` (`0.0261`) | `(0.0695, 0.6785)` (`0.1828`) | 102 | `0.1685` | `27 / 12 / 12 / 27 / 12 / 12` |

*(For the constant-$p = p_0$ row, channel `d` also scores `94/102` at $U = 4$, including `21/27` on `dev.json` `rect -> tilt`, versus `102/102` and `27/27` for $p = p_0 U \rho_2(u)$; note that `POWER_D = 2`, `ASYMP_DEG_D = 3`, `LOW_SCALE_ORDER_D = 2`, and `SCALE_ORDER = 10` each also achieve the lowest `dev.json` training loss on both clusters within their respective sweeps, while `ORDER_D = 9` achieves the lowest `dev.json` `rect` loss and `0.1820` vs `0.1812` at $N = 7$ on `tilt`.)*

In addition, during pre-freeze exploration (`scan_25.py`), adding a `0.01` first-order noise-sensitivity penalty to the training loss (as in `3e19fc8`) pushed the `rect` fit of the closely related `U / R_2(1/a)` (`R_10(1/a)`) and `1 / R_2(u)` (`R_10(u)`) variants into the same high-$p_0$, low-$f$ basin (`(0.1898, 0.516)`, `64/102`, worst `0.725`, and `(1.2506, 0.469)`, `63/102`, worst `0.790`), because `rect`'s clean training error is only `0.026` and is comparable to `0.01 * kappa`. Dropping the noise penalty simplifies the objective, eliminates a hardcoded weight, and keeps 1% noise accuracy at `99%`–`100%` on all three official files.

**Subsample stability.** Across 15 random 18-of-27 subsamples of each `dev.json` training cluster (`default_rng(2026)`), calling `train` directly yields joint (`d` and `q`) pass counts: `dev` `rect -> tilt` `26`–`27/27` (mean `26.93`), `fresh` `rect -> tilt` `12`–`12/12` (mean `12.00`), `aniso` `rect -> tilt` `11`–`12/12` (mean `11.93`), `dev` `tilt -> rect` `27`–`27/27` (mean `27.00`), `fresh` `tilt -> rect` `12`–`12/12` (mean `12.00`), and `aniso` `tilt -> rect` `12`–`12/12` (mean `12.00`) (compared with `15`–`25/27`, mean `22.60`, for channel `d` on `dev` `rect -> tilt` in commit `3e19fc8`).

---

## 6. Relation to earlier work and references

### 6.1 Accepted PC-90831 submissions and why fixed mapped Padé and Koebe fail

As recorded in the Physics Commons accepted-contributions index (`commons_contributions.json`, checked 2026-12-25T23:35Z), only two solutions are accepted for PC-90831, both Grade B certified negative results for partial-credit item 3 (fixed-$(s, c)$ Padé approximants $[p/q]$, $p + q \le 10$, in $U = c w / [(1 - w)(1 - s w)]$ over $[-1, 1] \times [0.05, 100]$ on `dev.json`), and no positive solution is accepted:
- **Issue #7193** (companion accepted negative result; summary verified in `commons_contributions.json`, Theorem 1 and Corollary 1): proves that at most `24/27` `tilt` instances pass on channel `d` (hence fewer than `25/27` jointly).
- **Issue #7206** (Qingyun Qian; summary noted in `commons_contributions.json`; issue thread and materials were not opened or consulted): sharpens the exact worse-cluster maximum to `13/27` jointly, `16/27` for `d` alone, and `17/27` for `tilt` `d` alone.

Our rule bypasses those obstructions and the $\beta > 7$ failure of the initial Koebe rule (`3e19fc8`) through three mechanisms: (1) replacing the Koebe slit-plane map with the hyperbolic map $\psi_c$, which pushes near-imaginary-axis singularities outside $\Omega_c$ when $c \le \sqrt{2(y_b^2 - x_b^2)}$ (Lemmas 1–2); (2) adaptive $L_2$ Parseval scaling $R_{10}$ and dimensionless $p = p_0 U \rho_2(u)$, giving exact amplitude and coupling-scale equivariance on both channels (Lemma 6); and (3) resumming smooth positive-oriented transforms ($g_p(u)$ with cubic prefactor $r^3$ for `d`, and $(1 - w)^{\alpha_q} (c_0 / q)$ for `q`) as polynomials in $w$ rather than Padé approximants in $w$ (note that channel `q` inverts a single mapped polynomial $D(U)$, which stays well away from zero on all official instances, $\min D(6) = 0.484$ (and `0.4545` across all 336 bundled held-out and blind instances), rather than solving a Padé linear system).

### 6.2 Relation to opened Hubbard diagrammatic literature

Three peer-reviewed papers cited in proposal #6839 were opened directly (both arXiv `/abs/` pages and PDFs, with Crossref metadata and `filter=updates:` confirming zero errata or updates for all three DOIs as of 2026-12-25; byte sizes and SHA-256 digests are in `log.md`):

- In [SK19], irreducible diagrammatic Monte Carlo reaches roughly order 10 for the 2D Hubbard self-energy and applies the Koebe map $\xi = -4 \xi_{s_1} w / (1 - w)^2$ (pp. 3–4 of `arXiv:1712.10001v4`) to map $\lvert w \rvert < 1$ onto the $\xi$-plane cut along the real axis from a negative-axis singularity $\xi_{s_1}$ to $-\infty$, followed by integral approximants (Eq. (9), p. 4; also applied directly to the original series). Here the dominant `branch.txt` singularities of $\mu(U)$ lie near the imaginary axis rather than the negative real axis, where Lemma 2 shows the Koebe map cannot place $U = 6$ inside the convergence disk for any $c > 0$; the hyperbolic map $\psi_c$ is tailored to near-imaginary-axis singularities instead.
- In [RSF20], renormalized perturbation theory introduces BCS-inspired and local-DMFT self-energy shifts (Eqs. (8)–(9), p. 3 of `arXiv:2001.09133v1`) to displace a negative-$U$ singularity associated with the attractive-Hubbard superfluid transition farther from the origin and resum the shifted series with Padé approximants (Fig. 3, p. 3; Fig. 4 and text, p. 4). By contrast, `rule.py` operates solely on the fixed-density bare-starting-point series prescribed by PC-90831.
- In [SRF22], fixed-density CDet expansions (typically orders 8–10; Sec. IV C, p. 13 of `arXiv:2110.05863v1`) are analyzed for spin and charge susceptibilities using Padé approximants, locating one pole on the negative real $U$ axis and a symmetric pair of poles at positive $\operatorname{Re} U$ via `[4, 5]` Padé approximants (Sec. III E, pp. 11–12; Figs. 15–16, p. 11). Note that singularities near the negative real axis or at positive $\operatorname{Re} U$ with $\lvert \operatorname{Im} U \rvert \le \lvert \operatorname{Re} U \rvert$ would lie inside $\Omega_c$ for every $c > 0$, reinforcing our caveat on thermodynamic-limit transfer in Section 7. None of [SK19], [RSF20], or [SRF22] tests a cross-cluster resummation rule for pair susceptibilities against exact values at $U \ge 6t$.

(The preprint `arXiv:2604.16293` mentioned in the motivation of issue #6839 was not opened, is not cited, and is not used.)

### 6.3 References

- **[SK19]** Fedor Šimkovic IV and Evgeny Kozik, "Determinant Monte Carlo for irreducible Feynman diagrams in the strongly correlated regime," *Physical Review B* **100**, 121102 (2019), DOI: `10.1103/PhysRevB.100.121102`, `arXiv:1712.10001v4` (PDF author line: `Fedor Šimkovic IV. and Evgeny Kozik`; Crossref author record omits `IV`; Crossref updates: 0).
- **[RSF20]** Riccardo Rossi, Fedor Šimkovic IV, and Michel Ferrero, "Renormalized perturbation theory at large expansion orders," *EPL (Europhysics Letters)* **132**, 11001 (2020), DOI: `10.1209/0295-5075/132/11001`, `arXiv:2001.09133v1` (Crossref author record omits `IV`; Crossref updates: 0).
- **[SRF22]** Fedor Šimkovic IV, Riccardo Rossi, and Michel Ferrero, "Two-dimensional Hubbard model at finite temperature: Weak, strong, and long correlation regimes," *Physical Review Research* **4**, 043201 (2022), DOI: `10.1103/PhysRevResearch.4.043201`, `arXiv:2110.05863v1` (arXiv v1 PDF title: "The Weak, the Strong and the Long Correlation Regimes of the Two-Dimensional Hubbard Model at Finite Temperature"; Crossref updates: 0).

---

## 7. Limitations and open questions

1. **Strong-anisotropy, low-temperature tail on `rect -> tilt`:** All five $U = 6t$ misses across the 336 held-out and blind instances lie in channel `d` on anisotropic `rect -> tilt` (`67/72 = 93.06%`, `CP95` `[0.8453, 0.9771]`, one-sided 95% lower bound `0.8595`), as positive overshoots (`+0.21944` to `+0.33790`) in the corner $t_y \in [0.705, 0.776]$, $\beta \in [6.696, 7.779]$, $t' \in [-0.197, -0.151]$, $n \in [0.847, 0.932]$. At the point estimate $\hat{p} = 67/72$, a fresh 24-instance anisotropic `rect -> tilt` draw passes $\ge 20/24$ with probability `0.9774` (`0.9986` with one repeat), whereas at the conservative one-sided 95% lower bound `0.8595` that probability is `0.7590` (`0.9099` with one repeat; `0.6903` / `0.8587` at the two-sided lower bound `0.8453`). Because `dev.json` is strictly isotropic ($t_y = 1$), this anisotropic corner remains the tightest margin on fresh reviewer draws (and at $U = 4t$, `rand_81223150.json` `rect -> tilt` has one slight miss, `23/24`, `d = +0.20451`).
2. **Order-refit sensitivity and multiple-testing disclosure:** While channel `d` is stable across $N = 7, 8, 9, 10$ (`102/102`) at the fitted `ORDER_D = 9` parameters, refitting `d` on `dev.json` `rect` at $N \in \{6, 7, 8, 10\}$ (or adding a `0.01` noise penalty) moves the `rect` optimum into a competing high-$p_0$, low-$f$ basin ($p_0 \approx 0.18$–$0.21$, $f \approx 0.54$–$0.64$) that transfers poorly to `tilt` (`60`–`63/102`), and refitting `q` at $N = 9$ drops to `81/102` (Table 6). In addition, the rule family and integer orders were chosen after 27 exploration scripts on the three official datasets (`dev.json`, `fresh.json`, `aniso.json`). Although Condition 1 permits choosing orders from the three official files, the official `102/102` score is in-sample for model selection; generalization evidence rests strictly on the post-freeze held-out and blind evaluations (Section 5.3, distinguishing the four retrospective prior-submission sets and reviewer seed `81223150` from the two newly generated post-freeze blind sets) and on the reviewer's new seeds.
3. **No worst-case error proof or infinite-order convergence proof:** Lemma 1(2) is conditional on holomorphy inside $\Omega_{c_{\mathrm{map}}}$. Singularities in the double sector $\lvert \operatorname{Im} U \rvert \le \lvert \operatorname{Re} U \rvert$ (including negative-real-axis singularities of the attractive Hubbard model and positive-$\operatorname{Re} U$ poles of the kind seen for spin and charge susceptibilities in [SRF22], Sec. III E) are never excluded from $\Omega_c$, and for channel `q`, $c_q$ slightly exceeds the `branch.txt` threshold $c_{\max}$ at three of the four adjacent `dev.json` grid points. Also, for $c_0 > 0$, `rule.py` returns `NaN` if $1 + p V \le 0$, $1 + 2 \hat{u} \le 0$, or $D(U) \le 0$ (never triggered on any clean or 100-draw 1%-noise evaluation in this package, but not ruled out for arbitrary inputs).
4. **Extrapolation to $U = 8t$ and $U \to +\infty$ (non-monotonicity of $\hat{d}$):** Because $p = p_0 U \rho_2(u)$ grows linearly with $U$, channel `d` is calibrated for intermediate coupling ($U \in [4, 6]$) and is **not** a valid $U \to +\infty$ asymptotic form: for $p_0 > 0$ and $\rho_2(u) > 0$, $\hat{d}(U)$ is not monotone, does not decay as $U^{-3/2}$, and does not tend to $0$ as $U \to +\infty$. By Lemma 5(3), $V(U) = O(U^{11})$ (combining $r^3 = O(U^3)$ with $g_j(p(U)) = O(U^{j-1})$ for $j \le 9$; at fixed $p$, $V = O(U^3)$), so along any sequence $U_n \to +\infty$ with $V(U_n) \ge 0$, $\hat{u}(U_n) = \log(1 + p(U_n) V(U_n)) / (p_0 \rho_2(u) U_n) = O((\log U_n) / U_n) \to 0$ and $\hat{d}(c; U_n) \to c_0$ (while $1 + p(U) V(U) \le 0$ returns `NaN`). On the 102 official instances sampled on $U \in [0.5, 200]$ (step `0.25`, zero `NaN`s), $\hat{d}(U)$ reaches its minimum and turns upward at $U \in [7.00, 27.00]$ (median `13.50`) on the 51 `tilt` instances (`rect -> tilt`) and at $U \in [20.00, 33.75]$ (median `29.75`) on the 51 `rect` instances (`tilt -> rect`), returning toward $c_0$ at very large $U$ (for example, at $U = 10^8$ under the cross-cluster rules, $\hat{d}/c_0 = 0.99992165$ with $p \hat{u} / \log U = 6.4728$ on `dev[0]`, and $\hat{d}/c_0 = 0.99996044$ with $p \hat{u} / \log U = 5.8131$ on `dev[27]`, exceeding `4` (the slope from $p \propto U$ and $V = O(U^3)$ alone) because $g_j(p(U))$ also grows with $U$). At $U = 8t$, it systematically overpredicts `d` on `tilt` (Table 5), so the $U = 8t$ further result is not claimed. (Also note a minor distinction between `rule.py` and exact arithmetic: `_normalize_single` returns $c_0$ for $\log \lvert U / H_a \rvert \le -500$ and `NaN` for $\log \lvert U / H_a \rvert \ge 500$, and `_log1p_over_p` uses the 4-term Taylor polynomial for $\lvert p V \rvert < 10^{-4}$ with error $< 2^{-53}$.)
5. **3% tolerance and `score.py` noise protocol:** The 3% tolerance goal is not reached on `rect -> tilt` (median error `0.0754`–`0.0933`). Furthermore, upstream `score.py` uses fixed `seed = 6`, draws one 11-element Gaussian factor vector per channel per draw (shared across instances within a draw, 100 draws, uniform 1% relative standard deviation across orders $0, \dots, 10$), and prints integer-rounded `4.0%` (hence we report exact unrounded `hits/2400` and `avg/24` throughout). In stochastic diagrammatic Monte Carlo, relative errors typically grow with order $k$; because `d` uses orders through 10 (via $R_{10}$, summing through $w^9$) and `q` sums through $w^{10}$, testing under realistic order-dependent noise and on larger clusters or the thermodynamic limit (including whether renormalized starting points as in [RSF20] are needed) remains open.
