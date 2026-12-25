# Certified Negative Result for Mapped Padé Approximants on `dev.json` (PC-90831, Partial Item 3)

## 1. Statement of the result

This document proves partial credit item 3 of Physics Commons problem PC-90831 (issue #6839 in `OpenRSI-Foundation/physics-commons`), in a slightly stronger form holding on the `tilt` cluster and the uniform d-wave channel `d` alone.

Let the parameter rectangle be

$$\mathcal{R} := [-1, 1] \times \left[\frac{1}{20}, 100\right] = \{(s, c) \in \mathbb{R}^2 : -1 \le s \le 1,\; 0.05 \le c \le 100\}.$$

For each $(s, c) \in \mathcal{R}$, define the two-parameter rational map

$$\phi_{s,c}(w) := \frac{c w}{(1 - w)(1 - s w)}.$$

By Lemma 1 below, $\phi_{s,c}$ maps $[0, 1)$ strictly increasingly and real-analytically onto $[0, \infty)$, so there is a unique $w_* = w_*(s, c) \in (0, 1)$ satisfying $\phi_{s,c}(w_*) = 6$; it equals the value at $U = 6$ of the inverse branch $w(U)$ with $w(0) = 0$ continued along $[0, 6]$.

Let `dev.json` be the pinned dataset from `wjw12/openrsi-series-resummation` at commit `fba8c37811a07e0bbe3f1b5dad46887f76405451` (73,758 bytes, SHA-256 `575152ea2ebc6d0ec0fcf93237a330c6c829f888836fab2b4febce80c7154620`). It contains 54 instances: 27 with `geom == "rect"` and 27 with `geom == "tilt"`. Index the 27 `tilt` instances by $i \in \{0, 1, \dots, 26\}$ in file order. Following the specification of partial item 3, interpret every entry of `dev.json` as an exact decimal rational, except the linear coefficient $c_1$ of channel `d` on `tilt`, which is set to $0$. For each $i \in \{0, \dots, 26\}$:

- let $c_{i,0}, c_{i,1}, \dots, c_{i,10} \in \mathbb{Q}$ be the exact decimal values of `coeff["d"]` with $c_{i,1} := 0$, and set $f_i(U) := \sum_{k=0}^{10} c_{i,k} U^k$;
- let $y_i \in \mathbb{Q}$ be the exact decimal value of `exact["6"]["d"]` (every $c_{i,0} > 0$ and every $y_i > 0$, checked in exact rational arithmetic by `verify.py`);
- set $g_{i;s,c}(w) := f_i(\phi_{s,c}(w)) \in \mathbb{R}[[w]]$.

Notice that if $\hat{f}_i(U) \in \mathbb{R}[[U]]$ is any formal power series agreeing with $f_i(U)$ through order $U^{10}$, then because $\phi_{s,c}(0) = 0$ we have $\phi_{s,c}(w)^k \in w^k \mathbb{R}[[w]] \subseteq w^{11} \mathbb{R}[[w]]$ for all $k \ge 11$, so $\hat{f}_i(\phi_{s,c}(w)) \equiv g_{i;s,c}(w) \pmod{w^{p+q+1}}$ whenever $p + q \le 10$.

For any integer $m \ge 0$, write $\mathbb{R}_{\le m}[w]$ for the real vector space of polynomials of degree at most $m$ (including the zero polynomial).

**Theorem 1.** *For every pair of integers $p, q \ge 0$ with $p + q \le 10$ (all 66 Padé types) and every $(s, c) \in \mathcal{R}$, there exist at least three distinct indices $i \in \{0, 1, \dots, 26\}$ such that no pair of polynomials $(P, Q) \in \mathbb{R}_{\le p}[w] \times (\mathbb{R}_{\le q}[w] \setminus \{0\})$ satisfies both*

$$Q(w)\, g_{i;s,c}(w) - P(w) \in w^{p+q+1}\mathbb{R}[[w]]$$

*and*

$$P(w_*(s, c)) - \lambda\, Q(w_*(s, c)) = 0 \qquad \text{for some } \lambda \in \left[\frac{4}{5} y_i,\, \frac{6}{5} y_i\right].$$

**Corollary 1 (PC-90831, partial item 3, and strengthened variants).** *Fix any integers $p, q \ge 0$ with $p + q \le 10$ and any $(s, c) \in \mathcal{R}$.*

1. *(Standard Padé linear system, as in PC-90831 and `mapped_pade.py`.)* Write $g_{i;s,c}(w) = \sum_{m=0}^{\infty} \tilde{a}_m w^m$ (with $\tilde{a}_m := 0$ for $m < 0$). For $q \ge 1$, the $[p/q]$ denominator $Q(w) = 1 + \sum_{j=1}^q \tilde{b}_j w^j$ is defined by the $q \times q$ linear system $\sum_{j=1}^q \tilde{a}_{m-j} \tilde{b}_j = -\tilde{a}_m$ ($m = p + 1, \dots, p + q$), and the numerator is $P(w) = \sum_{m=0}^p (\sum_{j=0}^{\min(m,q)} \tilde{a}_{m-j} \tilde{b}_j) w^m$ with $\tilde{b}_0 = 1$ (for $q = 0$, $Q(w) = 1$ and $P(w) = \sum_{m=0}^p \tilde{a}_m w^m$). Counting an instance as a miss when the $q \times q$ matrix is singular or when $Q(w_*) = 0$, at most $24$ of the $27$ `tilt` instances satisfy $\lvert P(w_*)/(Q(w_*) y_i) - 1 \rvert \le 1/5$.
2. *(Partial item 3.)* Because an instance counts for both responses `d` and `q` only if it counts for `d`, at most $24$ of $27$ (strictly fewer than $25$ of $27$) `tilt` instances count for both responses. Hence, when one type $[p/q]$ and one pair $(s, c) \in \mathcal{R}$ are used for both clusters and both responses, fewer than $25$ of $27$ instances count on at least one cluster (namely `tilt`). In fact, the bound $\le 24/27$ on `tilt` remains valid even if $(p, q, s, c)$ is chosen independently for `d` and `q` and independently for `tilt` and `rect`.
3. *(Degenerate and reduced Padé conventions.)* The same bound $\le 24/27$ on `tilt` channel `d` holds under the Baker convention (requiring a reduced rational function $P_{\mathrm{red}}/Q_{\mathrm{red}}$ with $Q_{\mathrm{red}}(0) \ne 0$ matching $g_{i;s,c}$ to order $w^{p+q}$) and under the Frobenius Padé-form convention (taking any nonzero pair $(P, Q) \in \mathbb{R}_{\le p}[w] \times \mathbb{R}_{\le q}[w]$ with $Q g_{i;s,c} - P \in w^{p+q+1}\mathbb{R}[[w]]$, dividing out $h = \gcd(P, Q)$—including any powers of $w$ or $w - w_*$—and evaluating $P_{\mathrm{red}}(w_*)/Q_{\mathrm{red}}(w_*)$ when $Q_{\mathrm{red}}(w_*) \ne 0$). Moreover, whenever the standard $q \times q$ matrix in part 1 is nonsingular, $P$ and $Q$ share no root, so $Q(w_*) = 0$ is always a genuine pole and never a removable $0/0$ singularity.

*Proof of Corollary 1 from Theorem 1.* For part 1, if instance $i$ counts, then the linear system has a unique solution giving $Q \in \mathbb{R}_{\le q}[w]$ with $Q(0) = 1$ (so $Q \ne 0$), $P \in \mathbb{R}_{\le p}[w]$ with $Q g_{i;s,c} - P \in w^{p+q+1}\mathbb{R}[[w]]$, $Q(w_*) \ne 0$, and $\lambda := P(w_*)/Q(w_*)$ satisfying $\lvert \lambda / y_i - 1 \rvert \le 1/5$. Since $y_i > 0$, this is equivalent to $\lambda \in [\frac{4}{5} y_i, \frac{6}{5} y_i]$, and $P(w_*) - \lambda Q(w_*) = 0$. (Note that the rescaled system in `mapped_pade.py`, using $a_m = \tilde{a}_m w_*^m$ and $b_j = \tilde{b}_j w_*^j$, is obtained by multiplying row $m$ by $w_*^m > 0$ and column $j$ by $w_*^{-j} > 0$, so it has the exact same nonsingularity, denominator value $Q(w_*) = 1 + \sum_{j=1}^q b_j$, and numerator value $P(w_*)$.) By Theorem 1, at least 3 of the 27 `tilt` instances cannot have such a pair $(P, Q)$, so at most 24 count.

Part 2 is immediate from part 1.

For part 3, suppose $(P, Q) \in \mathbb{R}_{\le p}[w] \times \mathbb{R}_{\le q}[w]$ is nonzero and satisfies $Q g_{i;s,c} - P \in w^{p+q+1}\mathbb{R}[[w]]$. We cannot have $Q = 0$, because then $-P \in w^{p+q+1}\mathbb{R}[[w]]$ with $\deg P \le p < p + q + 1$ would force $P = 0$. Write $P = h P_{\mathrm{red}}$ and $Q = h Q_{\mathrm{red}}$ with $h \in \mathbb{R}[w] \setminus \{0\}$. If $Q_{\mathrm{red}}(w_*) \ne 0$ and $\lambda := P_{\mathrm{red}}(w_*)/Q_{\mathrm{red}}(w_*) \in [\frac{4}{5} y_i, \frac{6}{5} y_i]$, then

$$P(w_*) - \lambda Q(w_*) = h(w_*)\bigl(P_{\mathrm{red}}(w_*) - \lambda Q_{\mathrm{red}}(w_*)\bigr) = 0,$$

regardless of whether $h(w_*) = 0$. Theorem 1 therefore excludes at least 3 instances. (A Baker approximant satisfies $Q_{\mathrm{red}} g_{i;s,c} - P_{\mathrm{red}} \in w^{p+q+1}\mathbb{R}[[w]]$ directly by multiplying by $Q_{\mathrm{red}}$.) Finally, in part 1 with $q \ge 1$, suppose $Q(0) = 1$, $Q g_{i;s,c} - P \in w^{p+q+1}\mathbb{R}[[w]]$, and $P(\zeta) = Q(\zeta) = 0$ for some $\zeta \in \mathbb{C}$. Since $Q(0) = 1$, $\zeta \ne 0$, so $1 - w/\zeta$ is a unit in $\mathbb{C}[[w]]$. Factoring $P(w) = (1 - w/\zeta) P_1(w)$ and $Q(w) = (1 - w/\zeta) Q_1(w)$ gives $P_1 \in \mathbb{C}_{\le p-1}[w]$ (or $P_1 = 0$ if $P = 0$), $Q_1 \in \mathbb{C}_{\le q-1}[w]$ with $Q_1(0) = 1$, and $Q_1 g_{i;s,c} - P_1 \in w^{p+q+1}\mathbb{C}[[w]]$. Since $Q(w) - Q_1(w) = -(w/\zeta) Q_1(w) \ne 0$, the coefficient vectors of $Q$ and $Q_1$ are two distinct solutions of the $q \times q$ linear system over $\mathbb{C}$, so the real $q \times q$ matrix is singular. $\square$

*(Remark on $[1/1]$.)* Because $c_{i,1} = 0$ and $\phi_{s,c}(w) = c w + O(w^2)$, we have $\tilde{a}_1 = 0$ for every `tilt` instance and every $(s, c) \in \mathcal{R}$. Thus for $[1/1]$ the $1 \times 1$ matrix $[\tilde{a}_1] = [0]$ is identically singular (0 of 27 count under part 1); our certificate nonetheless also verifies Theorem 1 directly for $[1/1]$, excluding the reduced Frobenius Padé form $P/Q = (c_{i,0} w)/w = c_{i,0}$ as well.

---

## 2. Analytic and algebraic lemmas

Throughout, we use the convention $0^0 := 1$ in polynomial and power-series formulas.

### Lemma 1 (Exact branch of $\phi_{s,c}$ and auxiliary parameters)

Let $s \in [-1, 1]$ and $c > 0$, and put $\eta := 1 - s \in [0, 2]$.

1. $\phi_{s,c}$ is holomorphic on the open unit disk $\{w \in \mathbb{C} : \lvert w \rvert < 1\}$, with power series

   $$\phi_{s,c}(w) = c \sum_{m=1}^{\infty} \left(\sum_{j=0}^{m-1} s^j\right) w^m.$$

2. On $[0, 1)$, $\phi_{s,c}(0) = 0$, $\phi'_{s,c}(w) > 0$, and $\lim_{w \to 1^-} \phi_{s,c}(w) = +\infty$. Consequently, $\phi_{s,c}$ is a strictly increasing real-analytic bijection $[0, 1) \to [0, \infty)$, its inverse branch $w(U)$ with $w(0) = 0$ is real-analytic on $[0, \infty)$, and $\phi_{s,c}(w) = 6$ has a unique solution $w_* = w_*(s, c) \in (0, 1)$ (if $s \ne 0$, the other root of $6 s w^2 - (6(1+s)+c) w + 6 = 0$ is $1/(s w_*)$, which has modulus strictly greater than $1$).
3. Put $b := 6(1 + s) + c > 0$, $d_0 := 6\eta - c$, and

   $$\Delta := 36(1 - s)^2 + 12 c (1 + s) + c^2 = b^2 - 144 s = d_0^2 + 24 c \ge c^2 > 0.$$

   Then

   $$w_* = \frac{12}{b + \sqrt{\Delta}}.$$

   In particular, this formula has no division by $s$ and holds uniformly at $s = -1$, $s = 0$ (giving $w_* = 6/(6+c)$), and $s = 1$.
4. Define $z_* := \frac{w_*}{1 - w_*} > 0$, $\xi_* := c z_* > 0$, $y_* := \eta z_* \ge 0$, and $a_2 := \xi_* z_* > 0$. Then:

   $$z_* = \frac{d_0 + \sqrt{\Delta}}{2 c} = \frac{12}{\sqrt{\Delta} - d_0}, \qquad \xi_* = \frac{d_0 + \sqrt{\Delta}}{2} = \frac{12 c}{\sqrt{\Delta} - d_0}, \qquad a_2 = 6(1 + y_*) - \xi_*.$$

   With $\kappa := 1/c > 0$ and $g := 1 - 6\eta \kappa$, we also have $g + \sqrt{g^2 + 24\kappa} > 0$, $\xi_* = \frac{12}{g + \sqrt{g^2 + 24\kappa}}$, and $z_* = \kappa \xi_*$.
5. If additionally $s < 1$ (so $\eta > 0$), set $\mu := c / \eta^2 > 0$ and $\tilde{\xi}_* := \mu y_* = \xi_* / \eta > 0$. Then

   $$\tilde{\xi}_* = 6 + \frac{6 s}{\eta + y_*}, \qquad \mu(1 + y_*) = \mu + \tilde{\xi}_*, \qquad \mu(\eta + y_*) = \frac{c}{\eta} + \tilde{\xi}_*.$$

*Proof.*
1. For $\lvert w \rvert < 1$ and $\lvert s \rvert \le 1$, both $\lvert w \rvert < 1$ and $\lvert s w \rvert < 1$, so $(1 - w)^{-1} = \sum_{a \ge 0} w^a$ and $(1 - s w)^{-1} = \sum_{j \ge 0} s^j w^j$ converge absolutely; taking their Cauchy product and multiplying by $c w$ yields the stated series.
2. For $w \in [0, 1)$, $1 - w > 0$, $1 - s w \ge 1 - w > 0$, and $1 - s w^2 \ge 1 - w^2 > 0$. Differentiating gives

   $$\phi'_{s,c}(w) = c\,\frac{(1 - w)(1 - s w) + w(1 - s w) + s w(1 - w)}{(1 - w)^2 (1 - s w)^2} = \frac{c(1 - s w^2)}{(1 - w)^2 (1 - s w)^2} > 0.$$

   Since $\phi_{s,c}(0) = 0$ and $0 < 1 - s w \le 2$ gives $\phi_{s,c}(w) \ge \frac{c w}{2(1 - w)} \to +\infty$ as $w \to 1^-$, $\phi_{s,c} : [0, 1) \to [0, \infty)$ is a strictly increasing bijection. Because $\phi_{s,c}$ is real-analytic on $(-1, 1)$ and $\phi'_{s,c}(w) = c(1 - s w^2)/((1-w)^2(1-sw)^2) > 0$ for all $w \in (-1, 1)$ (as $1 - s w^2 \ge 1 - w^2 > 0$ and $1 - s w \ge 1 - \lvert w \rvert > 0$), the real-analytic inverse function theorem gives a real-analytic inverse on an open interval containing $[0, \infty)$ with $w(0) = 0$. Hence $w_* = w(6) \in (0, 1)$ is unique. Clearing denominators in $\phi_{s,c}(w) = 6$ gives $6 s w^2 - b w + 6 = 0$; when $s \ne 0$, Vieta's formula gives the second root $w_2 = 1/(s w_*)$, and $\lvert w_2 \rvert = (\lvert s \rvert w_*)^{-1} > 1$ because $0 < \lvert s \rvert \le 1$ and $0 < w_* < 1$.
3. Expanding gives $b^2 - 144 s = 36(1+s)^2 - 144 s + 12 c(1+s) + c^2 = 36(1-s)^2 + 12 c(1+s) + c^2$ and $d_0^2 + 24 c = 36(1-s)^2 - 12 c(1-s) + c^2 + 24 c = 36(1-s)^2 + 12 c(1+s) + c^2$. Since $1 + s \ge 0$ and $c > 0$, $\Delta \ge c^2 > 0$ and $b \ge c > 0$. Put $\hat{w} := 12 / (b + \sqrt{\Delta}) > 0$. If $b > 12$, then $b + \sqrt{\Delta} > 12$; if $b \le 12$, then $\Delta - (12 - b)^2 = (b^2 - 144 s) - (144 - 24 b + b^2) = 24 b - 144(1 + s) = 24 c > 0$, so $\sqrt{\Delta} > 12 - b$ and again $b + \sqrt{\Delta} > 12$. Hence $\hat{w} \in (0, 1)$. Moreover, using $144 s = b^2 - \Delta = (b - \sqrt{\Delta})(b + \sqrt{\Delta})$,

   $$6 s \hat{w}^2 - b \hat{w} + 6 = \frac{6(b^2 - \Delta) - 12 b(b + \sqrt{\Delta}) + 6(b + \sqrt{\Delta})^2}{(b + \sqrt{\Delta})^2} = 0.$$

   Since $(1 - \hat{w})(1 - s \hat{w}) > 0$, $\phi_{s,c}(\hat{w}) = 6$, so $\hat{w} = w_*$ by uniqueness.
4. Substituting $w_* = z_*/(1 + z_*)$ gives $1 - w_* = (1 + z_*)^{-1}$ and $1 - s w_* = (1 + \eta z_*)/(1 + z_*)$, so $\phi_{s,c}(w_*) = 6$ becomes

   $$\frac{c z_*(1 + z_*)}{1 + \eta z_*} = 6 \iff c z_*^2 - d_0 z_* - 6 = 0.$$

   Because $c > 0$ and $\Delta = d_0^2 + 24 c > d_0^2$, we have $\sqrt{\Delta} > \lvert d_0 \rvert$, and the unique positive root is $z_* = (d_0 + \sqrt{\Delta})/(2c)$. Multiplying numerator and denominator by $\sqrt{\Delta} - d_0 > 0$ and using $\Delta - d_0^2 = 24 c$ yields $z_* = 12/(\sqrt{\Delta} - d_0)$. Multiplying by $c$ yields both formulas for $\xi_*$. Rewriting $c z_*(1 + z_*) = 6(1 + \eta z_*)$ as $\xi_* + \xi_* z_* = 6(1 + y_*)$ gives $a_2 = 6(1 + y_*) - \xi_*$. Finally, with $\kappa = 1/c$ and $g = 1 - 6\eta\kappa = -\kappa d_0$, we have $\sqrt{g^2 + 24\kappa} = \kappa \sqrt{d_0^2 + 24 c} = \kappa \sqrt{\Delta} > \lvert g \rvert$, so $\xi_* = \frac{12 c}{\sqrt{\Delta} - d_0} = \frac{12}{g + \sqrt{g^2 + 24\kappa}}$ and $z_* = \xi_*/c = \kappa \xi_*$.
5. When $\eta > 0$, substituting $z_* = y_*/\eta$ into $c z_*(1 + z_*) = 6(1 + \eta z_*)$ gives $\frac{c}{\eta^2} y_* (\eta + y_*) = 6(1 + y_*)$, i.e., $\tilde{\xi}_* (\eta + y_*) = 6(\eta + y_* + s)$ since $\eta + s = 1$. Dividing by $\eta + y_* > 0$ gives $\tilde{\xi}_* = 6 + \frac{6 s}{\eta + y_*}$. The remaining two identities are immediate from $\mu y_* = \tilde{\xi}_*$ and $\mu \eta = c/\eta$. $\square$

### Lemma 2 (Monotonicity and corner enclosures on parameter boxes)

Let $B = [s_0, s_1] \times [c_0, c_1]$ with $-1 \le s_0 \le s_1 \le 1$ and $0 < c_0 \le c_1$. Then for every $(s, c) \in B$:

1. $z_*(s_1, c_1) \le z_*(s, c) \le z_*(s_0, c_0)$.
2. $\min C_\xi \le \xi_*(s, c) \le \max C_\xi$, where $C_\xi := \{\xi_*(s_0, c_0), \xi_*(s_0, c_1), \xi_*(s_1, c_0), \xi_*(s_1, c_1)\}$.
3. $c_0 + \xi_*(s_1, c_0) \le c + \xi_*(s, c) \le c_1 + \xi_*(s_0, c_1)$.

*Proof.*
1. For fixed $w \in (0, 1)$, $\phi_{s,c}(w) = \frac{c w}{(1-w)(1-sw)}$ is strictly increasing in $c$ (since $w > 0$ and $(1-w)(1-sw) > 0$) and strictly increasing in $s$ (since $1 - s w > 0$ is strictly decreasing in $s$). Because $w \mapsto \phi_{s,c}(w)$ is strictly increasing on $(0, 1)$, the solution $w_*(s, c)$ of $\phi_{s,c}(w) = 6$ is strictly decreasing in $s$ (for fixed $c$) and strictly decreasing in $c$ (for fixed $s$). Since $w \mapsto w/(1 - w)$ is strictly increasing on $(0, 1)$, the same holds for $z_*(s, c)$, giving $z_*(s_1, c_1) \le z_*(s_1, c) \le z_*(s, c) \le z_*(s_0, c) \le z_*(s_0, c_0)$.
2. For fixed $c > 0$, $\xi_*(s, c) = c z_*(s, c)$ is strictly decreasing in $s$, so $\xi_*(s_1, c) \le \xi_*(s, c) \le \xi_*(s_0, c)$. Now fix any $s \in [-1, 1]$. Multiplying $c z_*^2 - d_0 z_* - 6 = 0$ by $c$ shows that $\xi_* = \xi_*(s, c)$ is the unique positive root of the convex quadratic $h(\xi) := \xi^2 + (c - 6\eta)\xi - 6 c$. Differentiating $h(\xi_*(s, c)) = 0$ with respect to $c$ gives

   $$(2\xi_* + c - 6\eta)\,\frac{\partial \xi_*}{\partial c} = 6 - \xi_*.$$

   By Lemma 1(4), $2\xi_* + c - 6\eta = \sqrt{\Delta} > 0$. Moreover, $h(0) = -6 c < 0$ and $h(6) = 36 + 6(c - 6\eta) - 6 c = 36(1 - \eta) = 36 s$. Thus: if $s > 0$, then $h(6) > 0$, so $\xi_* < 6$ and $\partial_c \xi_* > 0$; if $s = 0$, then $\xi_* = 6$ identically; if $s < 0$, then $h(6) < 0$, so $\xi_* > 6$ and $\partial_c \xi_* < 0$. In every case $c \mapsto \xi_*(s, c)$ is monotone on $[c_0, c_1]$ (even when $s_0 < 0 < s_1$, we apply this separately to the fixed endpoints $s = s_1$ and $s = s_0$). Hence $\xi_*(s_1, c) \ge \min(\xi_*(s_1, c_0), \xi_*(s_1, c_1)) \ge \min C_\xi$ and $\xi_*(s_0, c) \le \max(\xi_*(s_0, c_0), \xi_*(s_0, c_1)) \le \max C_\xi$.
3. For fixed $c$, $c + \xi_*(s, c)$ is strictly decreasing in $s$ by part 2. For fixed $s \in [-1, 1]$, Lemma 1(4) gives $c + \xi_*(s, c) = \frac{1}{2}(c + 6\eta + \sqrt{\Delta})$ with $\Delta = (6\eta - c)^2 + 24 c$. Since $\partial_c \Delta = 2(c - 6\eta + 12) = 2(6(1 + s) + c)$, we obtain

   $$\frac{\partial}{\partial c}\bigl(c + \xi_*(s, c)\bigr) = \frac{1}{2}\left(1 + \frac{6(1 + s) + c}{\sqrt{\Delta}}\right) > \frac{1}{2} > 0$$

   because $1 + s \ge 0$ and $c > 0$. Therefore $c_0 + \xi_*(s_1, c_0) \le c + \xi_*(s_1, c) \le c + \xi_*(s, c) \le c + \xi_*(s_0, c) \le c_1 + \xi_*(s_0, c_1)$. $\square$

### Lemma 3 (Reciprocal duality)

Let $f(U) = \sum_{k=0}^{10} c_k U^k$ with $c_0 \ne 0$, and let $\tilde{f}(U) = \sum_{k=0}^{10} \tilde{c}_k U^k$ be the unique polynomial of degree at most $10$ satisfying $f(U)\tilde{f}(U) - 1 \in U^{11}\mathbb{R}[U]$. Let $p, q \ge 0$ with $p + q \le 10$, let $(s, c) \in \mathcal{R}$, and let $0 < L < R$. Set $g(w) := f(\phi_{s,c}(w))$ and $\tilde{g}(w) := \tilde{f}(\phi_{s,c}(w))$. If there exists $(P, Q) \in \mathbb{R}_{\le p}[w] \times (\mathbb{R}_{\le q}[w] \setminus \{0\})$ with $Q g - P \in w^{p+q+1}\mathbb{R}[[w]]$ and $P(w_*) - \lambda Q(w_*) = 0$ for some $\lambda \in [L, R]$, then $P \ne 0$, $(Q, P) \in \mathbb{R}_{\le q}[w] \times (\mathbb{R}_{\le p}[w] \setminus \{0\})$ satisfies

$$P(w)\,\tilde{g}(w) - Q(w) \in w^{p+q+1}\mathbb{R}[[w]],$$

and $Q(w_*) - \lambda^{-1} P(w_*) = 0$ with $\lambda^{-1} \in [1/R, 1/L]$.

*Proof.* Since $\phi_{s,c}(0) = 0$ and $p + q + 1 \le 11$, substituting $U = \phi_{s,c}(w)$ into $f(U)\tilde{f}(U) - 1 \in U^{11}\mathbb{R}[U]$ yields $g \tilde{g} - 1 \in w^{p+q+1}\mathbb{R}[[w]]$. Multiplying $Q g - P \in w^{p+q+1}\mathbb{R}[[w]]$ by $-\tilde{g}$ gives $P \tilde{g} - Q = -\tilde{g}(Q g - P) + Q(g \tilde{g} - 1) \in w^{p+q+1}\mathbb{R}[[w]]$. If $P = 0$, then $-Q \in w^{p+q+1}\mathbb{R}[[w]]$, which contradicts $Q \ne 0$ and $\deg Q \le q < p + q + 1$. Since $0 < L \le \lambda \le R$, we have $\lambda^{-1} \in [1/R, 1/L]$ and $Q(w_*) - \lambda^{-1} P(w_*) = -\lambda^{-1}(P(w_*) - \lambda Q(w_*)) = 0$. $\square$

In particular, whenever $q > p$ we replace $(p, q, f_i, [L, R])$ by $(p', q', \tilde{f}_i, [1/R, 1/L])$ with $p' = q$, $q' = p$, and $[1/R, 1/L] = [\frac{5}{6 y_i}, \frac{5}{4 y_i}]$. Thus every case reduces to $p' \ge q' \ge 0$ with $p' + q' \le 10$, so $q' = \min(p, q) \le 5$ and all matrices below have size at most $6 \times 6$.

### Lemma 4 (Determinant-sign exclusion criterion)

Fix integers $p \ge q \ge 0$ with $N := p + q \le 10$, put $d := p - q \ge 0$, and let $0 < L < R$. Fix $(s, c) \in \mathcal{R}$ and $f(U) = \sum_{k=0}^{10} c_k U^k$, and set $g(w) := f(\phi_{s,c}(w))$. Let $\alpha > 0$, $\beta > 0$, $\gamma \ge 0$, $\sigma > 0$, and $u_* > 0$ satisfy

$$\frac{\alpha u_*}{\beta + \gamma u_*} = w_*(s, c).$$

Define the formal power series

$$F(u) := \sigma (\beta + \gamma u)^d\, f\!\left(\phi_{s,c}\!\left(\frac{\alpha u}{\beta + \gamma u}\right)\right) \in \mathbb{R}[[u]].$$

Let $\{\psi_0, \dots, \psi_q\}$ be a basis of $\mathbb{R}_{\le q}[u]$. For each $m \in \{0, \dots, q - 1\}$, let $\mathcal{L}_m : \mathbb{R}[[u]] \to \mathbb{R}$ be a linear functional that vanishes on every series $G \in \mathbb{R}[[u]]$ satisfying $[u^i] G = 0$ for all $i \in \{p + 1, \dots, N\}$. Define $v^{(N)}, v^{(D)} \in \mathbb{R}^{q+1}$ and $H \in \mathbb{R}^{q \times (q+1)}$ (empty when $q = 0$) by

$$v^{(N)}_j := \sum_{i=0}^{p} \bigl([u^i](\psi_j F)\bigr)\, u_*^i, \qquad v^{(D)}_j := \sigma (\beta + \gamma u_*)^d\, \psi_j(u_*), \qquad H_{m, j} := \mathcal{L}_m(\psi_j F).$$

Let $D_{\mathrm{row}} = \operatorname{diag}(\rho_0, \rho_1, \dots, \rho_q)$ and $D_{\mathrm{col}} = \operatorname{diag}(\theta_0, \dots, \theta_q)$ be real diagonal matrices with all diagonal entries nonzero (independent of $\lambda$). For $\lambda \in \mathbb{R}$, define the $(q + 1) \times (q + 1)$ matrix

$$\tilde{A}(\lambda) := D_{\mathrm{row}} \begin{pmatrix} (v^{(N)} - \lambda v^{(D)})^T \\ H \end{pmatrix} D_{\mathrm{col}}.$$

If $\det \tilde{A}(L)$ and $\det \tilde{A}(R)$ have the same strict sign (both strictly positive, or both strictly negative), then no $(P, Q) \in \mathbb{R}_{\le p}[w] \times (\mathbb{R}_{\le q}[w] \setminus \{0\})$ satisfies $Q g - P \in w^{N+1}\mathbb{R}[[w]]$ and $P(w_*) - \lambda Q(w_*) = 0$ for any $\lambda \in [L, R]$.

*Proof.* Suppose for contradiction that such $(P, Q)$ and $\lambda \in [L, R]$ exist. Define

$$\tilde{P}(u) := \sigma (\beta + \gamma u)^p P\!\left(\frac{\alpha u}{\beta + \gamma u}\right) \in \mathbb{R}_{\le p}[u], \qquad \tilde{Q}(u) := (\beta + \gamma u)^q Q\!\left(\frac{\alpha u}{\beta + \gamma u}\right) \in \mathbb{R}_{\le q}[u].$$

On $(0, \infty)$, $\beta + \gamma u > 0$ and $\frac{d}{du}\bigl(\frac{\alpha u}{\beta + \gamma u}\bigr) = \frac{\alpha \beta}{(\beta + \gamma u)^2} > 0$, so $\frac{\alpha u}{\beta + \gamma u}$ takes infinitely many distinct values. Since $Q \ne 0$ has at most $q$ roots, $\tilde{Q}$ is not the zero polynomial.

Because $\beta > 0$, $\beta + \gamma u$ is a unit in $\mathbb{R}[[u]]$, so $\frac{\alpha u}{\beta + \gamma u} \in u \mathbb{R}[[u]]$. Substituting $w = \frac{\alpha u}{\beta + \gamma u}$ into $Q(w) g(w) - P(w) \in w^{N+1}\mathbb{R}[[w]]$ and multiplying by $\sigma (\beta + \gamma u)^p$ (using $p = q + d$) gives

$$\tilde{Q}(u) F(u) - \tilde{P}(u) \in u^{N+1}\mathbb{R}[[u]].$$

Since $\deg \tilde{P} \le p$, we have $[u^i](\tilde{Q} F) = [u^i]\tilde{P}$ for $0 \le i \le p$ and $[u^i](\tilde{Q} F) = 0$ for $p + 1 \le i \le N$. Expand $\tilde{Q} = \sum_{j=0}^q x_j \psi_j$ with $x = (x_0, \dots, x_q)^T \in \mathbb{R}^{q+1} \setminus \{0\}$. By linearity:

- $(H x)_m = \mathcal{L}_m(\tilde{Q} F) = 0$ for every $0 \le m \le q - 1$;
- $(v^{(N)})^T x = \sum_{i=0}^p ([u^i]\tilde{P})\, u_*^i = \tilde{P}(u_*) = \sigma (\beta + \gamma u_*)^p P(w_*)$;
- $(v^{(D)})^T x = \sigma (\beta + \gamma u_*)^d \tilde{Q}(u_*) = \sigma (\beta + \gamma u_*)^p Q(w_*)$.

Therefore $(v^{(N)} - \lambda v^{(D)})^T x = \sigma (\beta + \gamma u_*)^p (P(w_*) - \lambda Q(w_*)) = 0$. Setting $\tilde{x} := D_{\mathrm{col}}^{-1} x \ne 0$, we obtain $\tilde{A}(\lambda) \tilde{x} = 0$, so $\det \tilde{A}(\lambda) = 0$.

On the other hand, $\lambda$ enters $\tilde{A}(\lambda)$ only in row $0$, and affinely. By multilinearity of the determinant in its rows, $\lambda \mapsto \det \tilde{A}(\lambda)$ is affine-linear, so

$$\det \tilde{A}(\lambda) = \frac{R - \lambda}{R - L} \det \tilde{A}(L) + \frac{\lambda - L}{R - L} \det \tilde{A}(R).$$

Since $L \le \lambda \le R$ and $R > L$, the coefficients $\frac{R - \lambda}{R - L}$ and $\frac{\lambda - L}{R - L}$ are nonnegative and sum to $1$. Because $\det \tilde{A}(L)$ and $\det \tilde{A}(R)$ share the same strict sign, $\det \tilde{A}(\lambda)$ also has that strict sign and is therefore nonzero, a contradiction. $\square$

*(Remark.)* Notice that the sign of $(\det D_{\mathrm{row}})(\det D_{\mathrm{col}})$ need not be tracked, because it is nonzero and identical for $\lambda = L$ and $\lambda = R$ at each fixed $(s, c)$. Nor do we need to verify that $\mathcal{L}_0, \dots, \mathcal{L}_{q-1}$ are linearly independent for soundness (though they are; otherwise $\det \tilde{A} = 0$ and the test simply refuses to certify).

### Lemma 5 (The four concrete matrix representations)

Keep $p \ge q \ge 0$, $d = p - q$, $N = p + q \le 10$, and $f(U) = \sum_{k=0}^{10} c_k U^k$. For $e \in \mathbb{Z}$ and $t \ge 0$, let $\beta_{e, t} := [u^t](1 + u)^e$, i.e., $\beta_{e, t} = \binom{e}{t}$ for $e \ge 0$ (zero when $t > e$) and $\beta_{e, t} = (-1)^t \binom{-e + t - 1}{t}$ for $e < 0$. Each of the following four families satisfies all hypotheses of Lemma 4 and yields the exact scaled matrix entries evaluated by `verify.py`:

1. **Family `W` (mode `WA`, all $(s, c) \in \mathcal{R}$).** Take $(\alpha, \beta, \gamma, \sigma, u_*) = (w_*, 1, 0, 1, 1)$, $\psi_j(t) = t^j$, $\mathcal{L}_m(G) = [t^{p+1+m}] G$, and $D_{\mathrm{row}} = D_{\mathrm{col}} = I_{q+1}$. By Lemma 1(1), $U_W(t) := \phi_{s,c}(w_* t) = \sum_{m=1}^{\infty} u_m t^m$ with $u_m = (c w_*) h_m w_*^{m-1}$, where $h_0 = 0$ and $h_m = 1 + s h_{m-1} = \sum_{j=0}^{m-1} s^j$. Let $P_{k, m} := [t^m] U_W(t)^k$ (computed by $P_{0, 0} = 1$, $P_{k, m} = \sum_{j=1}^{m-k+1} P_{k-1, m-j} u_j$ for $m \ge k$, and $P_{k, m} = 0$ for $m < k$). Then $v^{(D)}_j = 1$, $v^{(N)}_j = \sum_{k=0}^N c_k \sum_{i=k}^{p-j} P_{k, i}$, and $H_{m, j} = \sum_{k=0}^N c_k P_{k, p+1+m-j}$.

2. **Family `T` (mode `TA`, all $(s, c) \in \mathcal{R}$).** Take $(\alpha, \beta, \gamma, \sigma, u_*) = (z_*, 1, z_*, (1 + z_*)^{-d}, 1)$, $\psi_j(\tau) = \tau^j$, $\mathcal{L}_m(G) = [\tau^{p+1+m}] G$, and $D_{\mathrm{row}} = D_{\mathrm{col}} = I_{q+1}$. Since $z_*/(1 + z_*) = w_*$, we have $\sigma(1 + z_* \tau)^d = ((1 - w_*) + w_* \tau)^d$ (with $1 - w_* = (1 + z_*)^{-1}$ and $w_* = 1 - (1 - w_*)$), and

   $$U_T(\tau) := \phi_{s,c}\!\left(\frac{z_* \tau}{1 + z_* \tau}\right) = \frac{\xi_* \tau (1 + z_* \tau)}{1 + y_* \tau} = \xi_* \tau + \frac{s a_2 \tau^2}{1 + y_* \tau} = \xi_* \tau + \sum_{m=2}^{\infty} s a_2 (-y_*)^{m-2} \tau^m,$$

   because $\xi_* (z_* - y_*) = \xi_* z_* (1 - \eta) = s a_2$. Letting $\widehat{P}_{k, m} := [\tau^m]\bigl(((1 - w_*) + w_* \tau)^d U_T(\tau)^k\bigr)$ (which vanishes for $m < k$ since $U_T(0) = 0$), we get $v^{(D)}_j = 1$, $v^{(N)}_j = \sum_{k=0}^N c_k \sum_{i=k}^{p-j} \widehat{P}_{k, i}$, and $H_{m, j} = \sum_{k=0}^N c_k \widehat{P}_{k, p+1+m-j}$.

3. **Family `Z` (modes `ZA`, `ZLA`, `ZI`, `ZLI`, all $(s, c) \in \mathcal{R}$).** Take $(\alpha, \beta, \gamma, \sigma, u_*) = (1, 1, 1, 1, z_*)$, $\psi_j(z) = (c z)^j$ (a basis of $\mathbb{R}_{\le q}[z]$ since $c > 0$), and $\mathcal{L}_m(G) = [z^{p+1+m}] G$. Here

   $$U_Z(z) := \phi_{s,c}\!\left(\frac{z}{1 + z}\right) = \frac{c z (1 + z)}{1 + \eta z} = c z \left(1 + \frac{s z}{1 + \eta z}\right).$$

   Expanding $U_Z(z)^k$ by the binomial theorem and multiplying by $(1 + z)^d$, for every $0 \le \nu \le N$:

   $$[z^\nu] F(z) = \sum_{k=0}^{\nu} c_k c^k \sum_{\ell=0}^{\min(k, \nu - k)} \binom{k}{\ell} s^\ell \sum_{j=0}^{\min(\nu - k - \ell, d)} \binom{d}{j} \beta_{-\ell, \nu - k - \ell - j}\, \eta^{\nu - k - \ell - j}.$$

   (Note $\ell \le \min(k, \nu - k)$ implies $2\ell \le \nu \le N$, so $\ell \le \lfloor N/2 \rfloor$.) Take $D_{\mathrm{col}} = I_{q+1}$. For `ZA` and `ZI` (`large_c = False`), set $\rho_0 = c^d$ and $\rho_{1+m} = c^{-\max(0, p+1+m-d)}$; for `ZLA` and `ZLI` (`large_c = True`), set $\rho_0 = 1$ and $\rho_{1+m} = c^{-(p+1+m)}$. All $\rho_i > 0$ since $c > 0$. Using $z_* = \xi_*/c$, the scaled row-$0$ entries are $\rho_0 v^{(D)}_j = \xi_*^j (c + \xi_*)^d$ (if $\rho_0 = c^d$) or $\xi_*^j (1 + z_*)^d$ (if $\rho_0 = 1$), and $\rho_0 v^{(N)}_j = \sum_{i=j}^p \xi_*^i c^{j + e_0 - i} [z^{i-j}] F(z)$ (with $e_0 = d$ or $0$, respectively); the scaled constraint entries are $\rho_{1+m} H_{m, j} = \rho_{1+m} c^j [z^{p+1+m-j}] F(z)$. Combining the explicit factor $c^k$ with the scaling power of $c$ cancels powers of $c$ algebraically before interval evaluation. (In `ZLA`, every resulting exponent of $c$ is $\le 0$, so writing $c^e = \kappa^{-e}$ uses only nonnegative integer powers of $\kappa = 1/c$.)

4. **Family `Y` (modes `YA`, `YS`, parameter $r \in \{0, \dots, q\}$; requires $s < 1$, and requires $s \ne 0$ whenever $r > 0$).** Here $\eta = 1 - s > 0$ and $\mu = c/\eta^2 > 0$. Take $(\alpha, \beta, \gamma, \sigma, u_*) = (1, \eta, 1, 1, y_*)$. Check $\frac{y_*}{\eta + y_*} = \frac{z_*}{1 + z_*} = w_*$, and for $w = \frac{y}{\eta + y}$ we have $1 - w = \frac{\eta}{\eta + y}$ and $1 - s w = \frac{\eta + (1-s) y}{\eta + y} = \frac{\eta(1 + y)}{\eta + y}$, so

   $$U_Y(y) := \phi_{s,c}\!\left(\frac{y}{\eta + y}\right) = \frac{c}{\eta^2}\,\frac{y(\eta + y)}{1 + y} = \mu y \left(1 - \frac{s}{1 + y}\right).$$

   Choose the $q + 1$ polynomials

   $$\psi_j(y) := (\mu y)^j (1 + y)^r \quad (0 \le j \le q - r), \qquad \psi_{q - r + 1 + b}(y) := (1 + y)^b \quad (0 \le b \le r - 1).$$

   Since $\mu > 0$, their exact degrees are $r, r + 1, \dots, q$ and $0, 1, \dots, r - 1$, a permutation of $\{0, 1, \dots, q\}$; hence $\{\psi_0, \dots, \psi_q\}$ is a basis of $\mathbb{R}_{\le q}[y]$. Write each $\psi_{j}(y) = \mu^{z_j} y^{z_j} (1 + y)^{h_j}$ with $(z_j, h_j) = (j, r)$ for $j \le q - r$ and $(0, j - (q - r + 1))$ for $j > q - r$.

   Choose the $q$ linear functionals $\mathcal{L}_m(G) := [y^{\nu_m}]\bigl((1 + y)^{k_m} G(y)\bigr)$, where

   $$(\nu_m, k_m) := \begin{cases} (p + 1 + r + m,\; r), & 0 \le m \le q - r - 1, \\ (p + q,\; q - 1 - m), & q - r \le m \le q - 1. \end{cases}$$

   For every $0 \le m \le q - 1$, we have $p + 1 \le \nu_m - k_m \le \nu_m \le p + q$ (in the first case $\nu_m - k_m = p + 1 + m \ge p + 1$ and $\nu_m \le p + q$; in the second case $k_m = r - 1 - (m - (q - r)) \in \{0, \dots, r - 1\}$ so $\nu_m - k_m = p + 1 + m \ge p + 1$ and $\nu_m = p + q$). Thus $\mathcal{L}_m(G) = \sum_{t=0}^{k_m} \binom{k_m}{t} [y^{\nu_m - t}] G$ depends only on $[y^i] G$ for $p + 1 \le i \le p + q$.

   For any integer $K \in \{0, \dots, 2 r\}$ and $0 \le \nu \le N$, expanding $U_Y(y)^k = \mu^k y^k \sum_{\ell=0}^k \binom{k}{\ell} (-s)^\ell (1 + y)^{-\ell}$ gives the exact identity (cancelling $(1 + y)^K$ against $(1 + y)^{-\ell}$ algebraically, with $-N \le K - \ell \le 2r \le 10$):

   $$[y^\nu]\bigl((1 + y)^K F(y)\bigr) = \sum_{k=0}^{\nu} c_k \mu^k \sum_{\ell=0}^{k} (-1)^\ell \binom{k}{\ell} s^\ell \sum_{t=0}^{\min(\nu - k, d)} \binom{d}{t} \eta^{d - t}\, \beta_{K - \ell, \nu - k - t}.$$

   Set $\rho_0 := \mu^{r + d}$, $\rho_{1+m} := s^{a_m} \mu^{b_m}$ ($0 \le m \le q - 1$), and $\theta_j := s^{\hat{a}_j} \mu^{\hat{b}_j}$ ($0 \le j \le q$), with integer exponents:
   - $a_m = 0$, $b_m = -\max(0, \nu_m - d - 2 r)$ for $0 \le m \le q - r - 1$;
   - $a_m = -(k_m + r)$, $b_m = -(k_m + r)$ for $q - r \le m \le q - 1$, except $b_{q-1} = -2$ when $r = 1$;
   - $\hat{a}_j = \hat{b}_j = 0$ for $0 \le j \le q - r$, and $\hat{a}_{q-r+1+b} = \hat{b}_{q-r+1+b} = r - 1 - b$ for $0 \le b \le r - 1$.

   When $r = 0$, all $a_m$ and $\hat{a}_j$ are $0$; when $r > 0$, $s \ne 0$ by hypothesis. Since $\mu > 0$, every $\rho_i$ and $\theta_j$ is nonzero. Using $y_* = \tilde{\xi}_*/\mu$ and Lemma 1(5),

   $$\rho_0 \theta_j v^{(D)}_j = \tilde{\xi}_*^{z_j}\, (\mu + \tilde{\xi}_*)^{h_j}\, \left(\frac{c}{\eta} + \tilde{\xi}_*\right)^d s^{\hat{a}_j} \mu^{r - h_j + \hat{b}_j},$$

   $$\rho_0 \theta_j v^{(N)}_j = \sum_{i = z_j}^{p} \tilde{\xi}_*^i\, s^{\hat{a}_j} \mu^{z_j + r + d - i + \hat{b}_j} [y^{i - z_j}]\bigl((1 + y)^{h_j} F(y)\bigr),$$

   $$\rho_{1+m} \theta_j H_{m, j} = s^{a_m + \hat{a}_j} \mu^{z_j + b_m + \hat{b}_j} [y^{\nu_m - z_j}]\bigl((1 + y)^{k_m + h_j} F(y)\bigr),$$

   where $[y^\nu](\cdot) := 0$ for $\nu < 0$, and the powers $s^\ell$ and $\mu^k$ inside $[y^\nu]((1+y)^K F)$ are combined with the outer exponents as $s^{\ell + a}$ and $\mu^{k + b}$ before interval evaluation.

*Proof.* Every identity in 1–4 is verified directly by the displayed algebraic substitutions. In 1 and 2, since $p \ge q$, we have $p + 1 + m - j \ge 1 > 0$ for all $0 \le m \le q - 1$ and $0 \le j \le q$, and $[u^i](u^j F) = [u^{i-j}] F$ is summed over $i = j, \dots, p$, i.e., $i' = i - j \in \{0, \dots, p - j\}$. In 3, $\frac{1+z}{1+\eta z} = 1 + \frac{(1-\eta)z}{1+\eta z} = 1 + \frac{s z}{1+\eta z}$, and the binomial theorem applies to $U_Z(z)^k$ with $(1 + \eta z)^{-\ell} = \sum_{t \ge 0} \beta_{-\ell, t} \eta^t z^t$ and $(1 + z)^d = \sum_{j=0}^d \binom{d}{j} z^j$. In 4, $\frac{\eta + y}{1 + y} = \frac{1 + y - s}{1 + y} = 1 - \frac{s}{1 + y}$, and $(\eta + y)^d = \sum_{t=0}^d \binom{d}{t} \eta^{d-t} y^t$; multiplying $\mu^{r+d} (\eta + y_*)^d (\mu y_*)^{z_j} (1 + y_*)^{h_j}$ distributes $\mu^d$ into $(\eta + y_*)^d$, $\mu^{h_j}$ into $(1 + y_*)^{h_j}$, and leaves $\mu^{r - h_j}$. Also in 4, when $r = 0$, $s^{\ell + a} = s^\ell$ has $\ell \ge 0$, so $s = 0$ is allowed with $0^0 = 1$. $\square$

*(Why family `Y` is needed.)* When $c$ is small (near $0.05$) and $s \to 0$, $U_Z(z) = c z + s c z^2 / (1 + \eta z)$ has a pole at $z = -1/\eta$ whose residue is proportional to $s$. In `Y` coordinates, that pole sits at the fixed point $y = -1$, independent of $s$ and $c$. As $\lvert s \rvert$ increases from $0$ to $1$ at $c = 0.05$, the Padé denominator sequentially devotes $r = 0, 1, 2, \dots$ factors of $(1 + y)$ to cancelling this pole, creating sharp transition layers separated by wide flat plateaus (for $[5/5]$ at $c = 0.05$, the $r \times r$ pole block has leading scaling $s^{\sum_{a=0}^{r-1} a + \sum_{b=0}^{r-1}(b+1)} = s^{r^2}$, i.e., $s^0, s^1, s^4, s^9$, with transitions near $\lvert s \rvert \sim 10^{-14}$ and $\lvert s \rvert \sim 10^{-4}$). Multiplying by $(1 + y)^r$ and scaling out the powers of $s$ and $\mu$ analytically keeps the $(q+1) \times (q+1)$ matrix well-conditioned across multi-decade intervals of $s$ and eliminates the severe cancellation of the raw $w$-basis (where $[5/5]$ on `tilt[0]` loses roughly 99 bits at $s = 0, c = 0.05$). Note that for $r = 1$, $b_{q-1} = -2$ matches the fact that $c_{i,1} = 0$, so the $\ell = 1$ pole term begins at $k = 2$ ($\mu^2$).

### Lemma 6 (Preconditioned weighted-norm determinant-sign test)

Let $n \ge 1$, let $A, R_0 \in \mathbb{R}^{n \times n}$, and set $P := R_0 A$. Suppose there exists a vector $v = (v_1, \dots, v_n)^T \in \mathbb{R}^n$ with $v_i > 0$ for all $i$ such that

$$\sum_{j=1}^{n} \lvert P_{ij} - \delta_{ij} \rvert\, v_j < v_i \qquad \text{for all } i \in \{1, \dots, n\},$$

where $\delta_{ij}$ is the Kronecker delta. Then $\det P > 0$, both $\det R_0$ and $\det A$ are nonzero, and $\operatorname{sgn}(\det A) = \operatorname{sgn}(\det R_0)$.

*Proof.* Set $D := \operatorname{diag}(v_1, \dots, v_n)$ (invertible since every $v_i > 0$) and $E := D^{-1}(I_n - P) D$, so $E_{ij} = (\delta_{ij} - P_{ij}) v_j / v_i$. By hypothesis, the induced $\ell_\infty$ operator norm satisfies $\lVert E \rVert_\infty = \max_i \sum_j \lvert E_{ij} \rvert < 1$. For every $t \in [0, 1]$, the matrix $I_n - t E$ is invertible: if $(I_n - t E) x = 0$ for some $x \ne 0$, then $\lVert x \rVert_\infty = \lVert t E x \rVert_\infty \le t \lVert E \rVert_\infty \lVert x \rVert_\infty < \lVert x \rVert_\infty$, impossible. Hence the continuous real-valued function $t \mapsto \det(I_n - t E)$ is nonvanishing on $[0, 1]$ and equals $\det I_n = 1 > 0$ at $t = 0$. By the intermediate value theorem, $\det(I_n - E) > 0$. Since $I_n - E = D^{-1} P D$, we have $\det P = \det(I_n - E) > 0$. Finally, $(\det R_0)(\det A) = \det P > 0$ implies $\det R_0 \ne 0$, $\det A \ne 0$, and $\operatorname{sgn}(\det A) = \operatorname{sgn}(\det R_0)$. $\square$

(Taking $v = (1, \dots, 1)^T$ gives the unweighted check $\sum_j \lvert P_{ij} - \delta_{ij} \rvert < 1$. When that fails, `verify.py` uses floating-point power iteration purely as a heuristic to propose a candidate vector $v$, converts its entries to exact, finite, strictly positive Arb balls, and checks the strict inequality of Lemma 6 directly in Arb ball arithmetic.)

### Lemma 7 (Soundness of two-variable affine-ball arithmetic)

Write $\mathbb{I}\mathbb{R}$ for the set of nonempty compact real intervals (in `verify.py`, finite Arb midpoint-radius balls $[m - r, m + r]$ with $r \ge 0$). Fix a parameter box $B = [s_0, s_1] \times [c_0, c_1] \subseteq \mathcal{R}$ and a map $\varepsilon = (\varepsilon_1, \varepsilon_2) : B \to [-1, 1]^2$. Say that a triple $X = (X_0, X_1, X_2) \in (\mathbb{I}\mathbb{R})^3$ *encloses* a function $h : B \to \mathbb{R}$ (relative to $\varepsilon$) if for every $(s, c) \in B$ there exist $u_0 \in X_0, u_1 \in X_1, u_2 \in X_2$ such that $h(s, c) = u_0 + u_1 \varepsilon_1(s, c) + u_2 \varepsilon_2(s, c)$. Let $U_{-1,1}, U_{0,1} \in \mathbb{I}\mathbb{R}$ satisfy $[-1, 1] \subseteq U_{-1,1}$ and $[0, 1] \subseteq U_{0,1}$.

1. *(Interval helpers.)* For any $X \in \mathbb{I}\mathbb{R}$ with midpoint $m$ and radius $r \ge 0$, every $t \in X$ satisfies $t^2 \in X \cdot X$, and also $\lvert t \rvert \le \lvert m \rvert + r$ so $t^2 \in [0, (\lvert m \rvert + r)^2] \subseteq \operatorname{hull}(\{0\}, (\lvert m \rvert + r)^2)$. For any $a \le b$ with $a \in X_0 \in \mathbb{I}\mathbb{R}$, $b \in X_1 \in \mathbb{I}\mathbb{R}$, and $k \in \mathbb{Z}$:
   - if $k = 0$, $t^0 = 1$ for all $t \in [a, b]$;
   - if $k > 0$, $t^k$ lies in $\operatorname{hull}(X_0^k, X_1^k)$ when $k$ is odd, when $X_0 \subseteq [0, \infty)$, or when $X_1 \subseteq (-\infty, 0]$, and lies in $\operatorname{hull}(X_0^k, X_1^k, \{0\})$ in all remaining even-$k$ cases;
   - if $k < 0$ and either $X_0, X_1 \subseteq (0, \infty)$ or $X_0, X_1 \subseteq (-\infty, 0)$, then $t^k \in \operatorname{hull}(1/X_0^{-k}, 1/X_1^{-k})$ for all $t \in [a, b]$.
   (Here $X^k$ for $k > 0$ is computed by repeated interval multiplication, and $\operatorname{hull}$ is `arb.union`, which returns a closed ball containing both arguments and hence their convex hull.)
2. *(Affine-ball operations.)* Suppose $X = (X_0, X_1, X_2)$ encloses $h_1$, $Y = (Y_0, Y_1, Y_2)$ encloses $h_2$, and $K \in \mathbb{I}\mathbb{R}$ contains a function $\kappa : B \to \mathbb{R}$ (i.e., $\kappa(B) \subseteq K$). Then (with all interval operations evaluated with outward rounding):
   - $(X_0 \pm Y_0, X_1 \pm Y_1, X_2 \pm Y_2)$ encloses $h_1 \pm h_2$;
   - $(K X_0, K X_1, K X_2)$ encloses $\kappa h_1$;
   - $(X_0 Y_0 + X_1 Y_1 U_{0,1} + X_2 Y_2 U_{0,1} + (X_1 Y_2 + X_2 Y_1) U_{-1,1},\; X_0 Y_1 + X_1 Y_0,\; X_0 Y_2 + X_2 Y_0)$ encloses $h_1 h_2$;
   - $(\operatorname{sq}(X_0) + \operatorname{sq}(X_1) U_{0,1} + \operatorname{sq}(X_2) U_{0,1} + 2 X_1 X_2 U_{-1,1},\; 2 X_0 X_1,\; 2 X_0 X_2)$ encloses $h_1^2$, where $\operatorname{sq}$ is the enclosure of part 1;
   - letting $m \in \mathbb{R}$ be the exact midpoint of $X_0$, $D_0 := X_0 - m$, $T := D_0 + X_1 U_{-1,1} + X_2 U_{-1,1}$, and $X_{\mathrm{iv}} := m + T$: if $m \ne 0$ and $0 \notin X_{\mathrm{iv}}$, then $h_1$ never vanishes on $B$ and $(m^{-1} - D_0 m^{-2} + \operatorname{sq}(T) m^{-2} / X_{\mathrm{iv}},\; -X_1 m^{-2},\; -X_2 m^{-2})$ encloses $1/h_1$;
   - with the same $m, D_0, T, X_{\mathrm{iv}}$: if $m > 0$ and $X_{\mathrm{iv}} \subseteq (0, \infty)$, then $h_1 > 0$ on $B$ and $(\sqrt{m} + D_0/(2\sqrt{m}) - \operatorname{sq}(T)/(2\sqrt{m}(\sqrt{X_{\mathrm{iv}}} + \sqrt{m})^2),\; X_1/(2\sqrt{m}),\; X_2/(2\sqrt{m}))$ encloses $\sqrt{h_1}$.
3. *(Matrix preconditioning.)* Suppose $A_0, A_1, A_2 \in (\mathbb{I}\mathbb{R})^{n \times n}$ enclose a matrix-valued function $A : B \to \mathbb{R}^{n \times n}$ entrywise, and $R_0 \in \mathbb{R}^{n \times n}$ is an exact matrix. Put $P_t := R_0 A_t$ ($t = 0, 1, 2$) in interval matrix arithmetic, and $E_{ij} := \lvert (P_0)_{ij} - \delta_{ij} \rvert + \lvert (P_1)_{ij} \rvert + \lvert (P_2)_{ij} \rvert$ (where for $Z = [m - r, m + r]$, $\lvert Z \rvert := [\lvert m \rvert - r, \lvert m \rvert + r]$ contains $\lvert z \rvert$ for every $z \in Z$). If $v \in \mathbb{R}_{>0}^n$ is exact and every element of $\sum_{j=1}^n E_{ij} v_j$ is strictly less than $v_i$ for all $i$, then Lemma 6 applies to $A(s, c)$ and $R_0$ for every $(s, c) \in B$.

*Proof.*
1. Monotonicity of $t \mapsto t^k$ on $\mathbb{R}$ (odd $k > 0$), on $[0, \infty)$ and $(-\infty, 0]$ (even $k > 0$), and on $(0, \infty)$ and $(-\infty, 0)$ ($k < 0$) implies $t^k$ lies between $a^k$ and $b^k$ in all those cases; for even $k > 0$ with $a < 0 < b$, $0 \le t^k \le \max(a^k, b^k)$. Since every Arb ball is a closed interval (convex), any ball containing the endpoints contains the entire interval between them.
2. Fix $(s, c) \in B$ and put $e_1 = \varepsilon_1(s, c), e_2 = \varepsilon_2(s, c) \in [-1, 1]$, so $e_1^2, e_2^2 \in [0, 1] \subseteq U_{0,1}$ and $e_1 e_2 \in [-1, 1] \subseteq U_{-1,1}$. Addition, subtraction, scalar multiplication, multiplication, and squaring follow immediately by expanding $(u_0 + u_1 e_1 + u_2 e_2)(v_0 + v_1 e_1 + v_2 e_2)$ and using inclusion isotonicity of outward-rounded interval arithmetic. For reciprocal and square root, write $x = h_1(s, c) = u_0 + u_1 e_1 + u_2 e_2$ and $t := x - m = (u_0 - m) + u_1 e_1 + u_2 e_2 \in T$, so $x = m + t \in X_{\mathrm{iv}}$. The two claims follow from the exact algebraic identities

   $$\frac{1}{m + t} = \frac{1}{m} - \frac{t}{m^2} + \frac{t^2}{m^2 (m + t)}, \qquad \sqrt{m + t} = \sqrt{m} + \frac{t}{2\sqrt{m}} - \frac{t^2}{2\sqrt{m}\,(\sqrt{m + t} + \sqrt{m})^2},$$

   verified by putting the right-hand sides over a common denominator (for the second, $\sqrt{m+t} - \sqrt{m} - \frac{t}{2\sqrt{m}} = \frac{t}{\sqrt{m+t}+\sqrt{m}} - \frac{t}{2\sqrt{m}} = \frac{t(\sqrt{m}-\sqrt{m+t})}{2\sqrt{m}(\sqrt{m+t}+\sqrt{m})} = \frac{-t^2}{2\sqrt{m}(\sqrt{m+t}+\sqrt{m})^2}$), and substituting $t = (u_0 - m) + u_1 e_1 + u_2 e_2$ into the linear term. (In `verify.py`, `a_pow` composes `a_mul`, `a_sq`, and `a_inv`, so it is sound by induction.)
3. Fix $(s, c) \in B$ with $(e_1, e_2) = \varepsilon(s, c)$. Write $A(s, c) = M_0 + M_1 e_1 + M_2 e_2$ with $M_t \in A_t$ entrywise. Then $P(s, c) := R_0 A(s, c) = R_0 M_0 + (R_0 M_1) e_1 + (R_0 M_2) e_2$ with $p^{(t)} := R_0 M_t \in P_t$ entrywise. By the triangle inequality and $\lvert e_1 \rvert, \lvert e_2 \rvert \le 1$,

   $$\lvert P_{ij}(s, c) - \delta_{ij} \rvert \le \lvert p^{(0)}_{ij} - \delta_{ij} \rvert + \lvert p^{(1)}_{ij} \rvert + \lvert p^{(2)}_{ij} \rvert \in E_{ij}.$$

   (For $z \in [m - r, m + r]$, the reverse triangle inequality gives $\lvert \lvert z \rvert - \lvert m \rvert \rvert \le \lvert z - m \rvert \le r$, so $\lvert z \rvert \in \lvert Z \rvert$.) Multiplying by $v_j > 0$ and summing over $j$ gives $\sum_j \lvert P_{ij}(s, c) - \delta_{ij} \rvert v_j \le \sum_j (\lvert p^{(0)}_{ij} - \delta_{ij} \rvert + \lvert p^{(1)}_{ij} \rvert + \lvert p^{(2)}_{ij} \rvert) v_j < v_i$. $\square$

For a box $B = [s_0, s_1] \times [c_0, c_1]$, write $\ell_{[a, b]}(x) := \frac{2 x - (a + b)}{b - a} \in [-1, 1]$ when $a < b$ (and $0$ when $a = b$), so $x = \frac{a+b}{2} + \frac{b-a}{2} \ell_{[a, b]}(x)$. Because $\frac{a+b}{2}$ and $\frac{b-a}{2}$ are enclosed in Arb balls from the exact rational endpoints, the eight mode tags in `verify.py` use the following valid maps $\varepsilon : B \to [-1, 1]^2$:

| mode tag | family | precondition on $B$ | $\varepsilon_1(s, c)$ | $\varepsilon_2(s, c)$ |
|---|---|---|---|---|
| `WA` | `W` | none | $\ell_{[s_0, s_1]}(s)$ | $\ell_{[c_0, c_1]}(c)$ |
| `TA` | `T` | none | $\ell_{[s_0, s_1]}(s)$ | $\ell_{[c_0, c_1]}(c)$ |
| `ZA` | `Z` ($\rho_0 = c^d$) | none | $\ell_{[s_0, s_1]}(s)$ | $\ell_{[c_0, c_1]}(c)$ |
| `ZLA` | `Z` ($\rho_0 = 1$) | none | $\ell_{[s_0, s_1]}(s)$ | $\ell_{[1/c_1, 1/c_0]}(1/c)$ |
| `ZI` | `Z` ($\rho_0 = c^d$) | none | $0$ | $0$ |
| `ZLI` | `Z` ($\rho_0 = 1$) | none | $0$ | $0$ |
| `YA` ($0 \le r \le q'$) | `Y` | $s_1 < 1$; if $r > 0$, $0 \notin [s_0, s_1]$ | $\ell_{[s_0, s_1]}(s)$ | $\ell_{[c_0, c_1]}(c)$ |
| `YS` ($0 \le r \le q'$) | `Y` | $s_1 < 1$; if $r > 0$, $0 \notin [s_0, s_1]$ | $0$ | $\ell_{[c_0, c_1]}(c)$ |

In `ZI` and `ZLI`, the base enclosures of $\xi_*$, $1 + z_*$, and $c + \xi_*$ follow from Lemma 2, and powers of $s$, $\eta$, and $c$ use Lemma 7(1). In `YS`, $s$, $\eta$, $s^k$, $\eta^{-1}$, $\eta^{-2}$, and $\eta^{d-j}$ are enclosed as constant-in-$\varepsilon$ intervals via Lemma 7(1), while $c$ is affine in $\varepsilon_2$. Finally, in every mode, contracting the weight matrix $(W_0, W_1, W_2)$ with the Arb-enclosed coefficient vector $(c_0, \dots, c_N)$ and forming $N_j - \lambda D_j$ with $\lambda \in \{L, R\}$ enclosed in Arb preserves affine-ball enclosure by Lemma 7(2).

### Lemma 8 (Completeness of a binary-space-partition box cover)

Let $\mathcal{T}$ be a finite rooted binary tree whose root is labeled by $\mathcal{R} = [-1, 1] \times [1/20, 100]$, in which every internal node labeled by $[s_0, s_1] \times [c_0, c_1]$ either:
- has label `s m` with $m \in \mathbb{Q}$, $s_0 < m < s_1$, and children $[s_0, m] \times [c_0, c_1]$ and $[m, s_1] \times [c_0, c_1]$; or
- has label `c m` with $m \in \mathbb{Q}$, $c_0 < m < c_1$, and children $[s_0, s_1] \times [c_0, m]$ and $[s_0, s_1] \times [m, c_1]$.

Then the union of the closed rectangles labeling the leaves of $\mathcal{T}$ equals $\mathcal{R}$, their open interiors are pairwise disjoint, and the sum of their areas equals $(1 - (-1))(100 - 1/20) = 1999/10$.

*Proof.* Immediate by structural induction on $\mathcal{T}$, since $[a, b] = [a, m] \cup [m, b]$ with $(a, m) \cap (m, b) = \emptyset$ and $(m - a) + (b - m) = b - a$ whenever $a < m < b$. $\square$

---

## 3. Certificate, verification, and proof of Theorem 1

The file `certificate.txt` (plain ASCII, LF-only) stores 66 BSP trees in preorder, one for each pair $(p, q)$ with $p, q \ge 0$ and $p + q \le 10$. Each tree starts with a header line `T p q`, followed by internal-node lines `s m` or `c m` (exact rational `m`, formatted as an integer or `num/den` with `den > 0`) and leaf lines `L mode r i1 i2 i3`, where `i1, i2, i3` are three distinct indices in $\{0, \dots, 26\}$ naming three `tilt` instances in `dev.json`.

The standalone program `verify.py` (using only the Python 3 standard library and `python-flint` at 192-bit Arb precision, `ctx.prec = 192`) executes the following checks without trusting how `certificate.txt` was produced:

1. Checks the exact byte length (73,758) and SHA-256 of `dev.json`, parses all JSON numbers as strings (rejecting `NaN`/`Infinity`), converts them to exact rationals via `Fraction(Decimal(s))`, verifies there are 27 `rect` and 27 `tilt` entries (all `tilt` entries with `ty == 1`, 11 coefficients in `coeff["d"]`, $c_{i,0} > 0$, $y_i > 0$), replaces $c_{i,1}$ by exact $0$ (recording the largest replaced $\lvert c_{i,1} \rvert = 6.012401708447906 \times 10^{-15}$), computes each reciprocal polynomial $\tilde{f}_i$ in exact `Fraction` arithmetic, checks $f_i \tilde{f}_i \equiv 1 \pmod{U^{11}}$ and $\tilde{c}_{i,1} = 0$ in exact `Fraction` arithmetic, and encloses all coefficients and exact target endpoints $L_i, R_i$ (and $1/R_i, 1/L_i$) in 192-bit Arb balls.
2. Runs arithmetic and algebraic self-checks: verifies `HALF` is exact $1/2$, $[-1, 1] \subseteq U_{-1,1}$, $[0, 1] \subseteq U_{0,1}$, and cross-checks every mode and reciprocal duality against direct $w$-variable Frobenius determinants at five points ($s \in \{-1, -3/7, 0, 2/5, 1\}$) for `tilt[0]` across all 66 types and for a synthetic series with $c_1 \ne 0$ across 9 types (requiring finite enclosures, agreement, and at least 80 bits of relative accuracy on both sides).
3. Parses `certificate.txt` using an explicit stack in preorder, rejecting CR bytes, malformed tokens, duplicate or missing types, and trailing lines; verifies every split inequality $s_0 < m < s_1$ or $c_0 < m < c_1$ in exact `Fraction` arithmetic; and redundantly checks that the exact rational sum of leaf areas equals $1999/10$ for every one of the 66 trees.
4. For every leaf box $B = [s_0, s_1] \times [c_0, c_1]$ with `L mode r i1 i2 i3`, verifies that `i1, i2, i3` are three distinct integers in $\{0, \dots, 26\}$, verifies the mode preconditions of Lemma 5, constructs the affine-ball enclosures of $\tilde{A}(L)$ and $\tilde{A}(R)$ (using Lemma 3 when $q > p$), checks that $R_0$ and (when needed) $v$ are finite and exact (zero-radius) Arb objects, and certifies via Lemmas 6 and 7 that $\det \tilde{A}(L)$ and $\det \tilde{A}(R)$ are nonzero and share the same strict sign across all of $B$ for each of the three witnesses. (For $q' = 0$, $n = 1$, it directly verifies that the scalar enclosure of $\tilde{A}(L)$ and $\tilde{A}(R)$ are both strictly positive or both strictly negative.)

Two implementation details guard against `python-flint` 0.9.0 pitfalls: `verify.py` never calls `arb.__pow__` (which returns `nan` on `arb(0, 1) ** 2`), using repeated multiplication (`arb_ipow`) and `sq_nonneg` instead; and it never uses `==` or `!=` on `arb` balls (since `x != 0` returns `False` when `x` contains `0`), using `.is_zero()` exclusively to skip exact zero terms.

*Proof of Theorem 1.* Fix any $(p, q)$ with $p, q \ge 0$ and $p + q \le 10$, and any $(s, c) \in \mathcal{R}$. By Step 3 and Lemma 8, $(s, c)$ belongs to at least one closed leaf box $B$ of the BSP tree for $[p/q]$. Let $i_1, i_2, i_3 \in \{0, \dots, 26\}$ be the three distinct witness indices recorded on that leaf. For each $i \in \{i_1, i_2, i_3\}$, Step 4 together with Lemmas 1, 2, 5, 6, and 7 certifies that $\det \tilde{A}(L)$ and $\det \tilde{A}(R)$ have the same strict sign at $(s, c)$. By Lemma 4 (and Lemma 3 when $q > p$), no $(P, Q) \in \mathbb{R}_{\le p}[w] \times (\mathbb{R}_{\le q}[w] \setminus \{0\})$ satisfies $Q g_{i;s,c} - P \in w^{p+q+1}\mathbb{R}[[w]]$ and $P(w_*(s, c)) - \lambda Q(w_*(s, c)) = 0$ for any $\lambda \in [\frac{4}{5} y_i, \frac{6}{5} y_i]$. $\square$

### Summary of verified certificate statistics

Running `verify.py` on the final `dev.json` and `certificate.txt` (verbatim output in `check_output.txt`) passes all 3,528 algebraic self-checks and certifies all 66 Padé types:

- `certificate.txt`: 1,941,431 bytes, 164,984 lines, SHA-256 `9604708702564bad8bb9ace2260e0cb09a08efe3bd8aad9d2288cb2b185267d0`.
- Total leaf boxes across all 66 trees: **82,492** (each tree has exact rational area $1999/10$ and 3 distinct `tilt` witnesses per leaf, i.e., 247,476 certified witness-box exclusions in total).
- Maximum BSP depth: **32** (smallest tree: `[0/0]` with 1 leaf; largest tree: `[8/2]` with 8,939 leaves; `[5/5]` has 3,905 leaves, max depth 20).

Leaf counts by mode tag (note `ZLI` is supported and self-checked by `verify.py` and used 0 times in the final certificate):

| mode | leaf boxes |
|---|---:|
| `TA` | 1,565 |
| `WA` | 17,744 |
| `YA0` | 3,622 |
| `YA1` | 16,068 |
| `YA2` | 2,705 |
| `YA3` | 129 |
| `YS0` | 2,827 |
| `YS1` | 5,195 |
| `YS2` | 64 |
| `ZA` | 23,734 |
| `ZI` | 1,100 |
| `ZLA` | 7,739 |

Leaf count (and maximum BSP depth in parentheses) for each Padé type $[p/q]$ with $p + q \le 10$:

| $p \backslash q$ | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | 1 (0) | 31 (8) | 33 (8) | 39 (8) | 62 (8) | 78 (9) | 100 (9) | 138 (10) | 182 (10) | 224 (10) | 313 (11) |
| 1 | 31 (8) | 17 (8) | 90 (12) | 236 (15) | 361 (18) | 390 (13) | 587 (14) | 923 (15) | 2730 (21) | 2825 (17) | — |
| 2 | 37 (8) | 80 (12) | 144 (14) | 370 (15) | 729 (18) | 1148 (15) | 1427 (16) | 2511 (18) | 7220 (21) | — | — |
| 3 | 41 (8) | 234 (15) | 368 (14) | 925 (16) | 1157 (25) | 1911 (24) | 2031 (23) | 3096 (23) | — | — | — |
| 4 | 62 (8) | 342 (14) | 692 (15) | 1109 (16) | 1870 (21) | 1782 (19) | 2643 (17) | — | — | — | — |
| 5 | 83 (8) | 372 (13) | 1307 (17) | 1506 (17) | 2622 (16) | 3905 (20) | — | — | — | — | — |
| 6 | 115 (9) | 593 (14) | 1979 (19) | 1929 (17) | 4016 (18) | — | — | — | — | — | — |
| 7 | 167 (10) | 922 (15) | 3310 (32) | 3259 (18) | — | — | — | — | — | — | — |
| 8 | 228 (10) | 2428 (21) | 8939 (21) | — | — | — | — | — | — | — | — |
| 9 | 300 (11) | 2759 (18) | — | — | — | — | — | — | — | — | — |
| 10 | 433 (13) | — | — | — | — | — | — | — | — | — | — |

---

## 4. Scope and limitations

- **What is proved:** Partial credit item 3 of PC-90831 (and the strengthened `tilt`-only, `d`-only, and Frobenius/Baker-form statements of Theorem 1 and Corollary 1) for all 66 Padé types $[p/q]$ with $p + q \le 10$ and all $(s, c) \in [-1, 1] \times [1/20, 100]$ on `dev.json` at $U = 6$.
- **Exact-decimal input convention:** As stipulated by partial item 3, the numbers in `dev.json` are treated as exact decimals (with $c_1 = 0$ for `d` on `tilt`). This proof does not bound the numerical difference between the stored `dev.json` decimals and the exact infinite-precision Hubbard-model coefficients (which `check_dev.txt` in the problem materials checks in floating point to roughly $10^{-9}$–$10^{-7}$ on sample instances).
- **Non-sharpness of the count bound:** The certificate proves $\le 24/27$ (at least 3 misses per box), which suffices for the required $< 25/27$. It does not certify the exact supremum of the pass count over $\mathcal{R}$ (an exploratory 256-bit $11 \times 12$ grid scan on `tilt` channel `d` alone found at most $14/27$, and the proposer's floating-point $21 \times 70$ scan in `mapped_pade.txt` found at most $13/27$ on the worse cluster for `d` alone and $12/27$ for both responses).
- **What remains open:** The full PC-90831 problem, partial items 1 and 2, the noise/3%/$U=8$ extensions, parameters outside $[-1, 1] \times [1/20, 100]$, and rules that choose $(s, c)$ or $(p, q)$ as a function of each instance's series coefficients.

---

## 5. Relation to earlier work

- **PC-90831 problem statement and baseline materials:** Jiewen Wang (`wjw12`), `OpenRSI-Foundation/physics-commons` issue #6839 (`https://github.com/OpenRSI-Foundation/physics-commons/issues/6839`) and pinned repository `https://github.com/wjw12/openrsi-series-resummation/tree/fba8c37811a07e0bbe3f1b5dad46887f76405451`.
  - `mapped_pade.py` and `mapped_pade.txt` evaluate all 66 Padé types on a $21 \times 70$ floating-point grid in $[-1, 1] \times [0.05, 100]$, reporting a maximum worse-cluster count of $12/27$ for both responses (`[0/10]`, $s = -1.0$, $c = 1.895$), $13/27$ for `d` alone (`[2/6]`, $s = -0.6$, $c = 3.671$), and $26/27$ for `q` alone (`[4/3]`, $s = -0.3$, $c = 5.108$). That scan is uncertified, omits points between grid nodes (including the multi-scale boundary layers near $s = 0$ at small $c$), and skips singular matrices in IEEE-754 double precision. Our result replaces the grid scan with a rigorous, exhaustive interval-arithmetic proof of the $< 25/27$ bound over the entire continuum $\mathcal{R}$ (and in fact on `tilt` channel `d` alone).
  - `passcount.py` and `passcount_dev.txt` solve a floating-point mixed-integer program for fixed linear rules $\sum_{k=0}^{10} w_k 6^k c_k$ on `d` (with normalized weight bounds $[-50, 50]$), reporting $24/27$ on both clusters and a dual lower bound of $3.00$ misses on the worse cluster. That covers the $q = 0$ subfamily $[p/0]$ only in floating point and within the imposed weight box, whereas our certificate covers all $0 \le q \le 10$ ($p + q \le 10$) rigorously.
- **Background literature and software:** All mathematical lemmas above are proved from scratch using elementary algebra, calculus, and standard properties of Padé approximants (reciprocal duality, Möbius transformation, and determinant representation). The four background physics papers cited in issue #6839 were not opened and are not used in this proof. Certified ball arithmetic is performed with `python-flint` 0.9.0 (Arb).
